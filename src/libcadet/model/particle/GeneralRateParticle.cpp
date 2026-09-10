// SPDX-License-Identifier: AGPL-3.0-or-later
// =================================================================================
//  CADET
//
//  Copyright © 2008-present: The CADET-Core Authors
//            Please see the AUTHORS.md file.
//
//  All rights reserved. This program and the accompanying materials
//  are made available under the terms of the GNU Affero General Public
//  License v3.0 (or, at your option, any later version).
// =================================================================================

#include "model/particle/GeneralRateParticle.hpp"
#include "model/parts/ParticleDiffusionOperatorDG.hpp"
#include "model/parts/ParticleDiffusionOperatorFV.hpp"

#include "cadet/Exceptions.hpp"
#include "BindingModelFactory.hpp"
#include "ReactionModelFactory.hpp"
#include "ParamReaderHelper.hpp"
#include "ParamReaderScopes.hpp"
#include "AdUtils.hpp"
#include "SimulationTypes.hpp"
#include "model/ParameterDependence.hpp"
#include "model/parts/BindingCellKernel.hpp"
#include "SensParamUtil.hpp"
#include "ConfigurationHelper.hpp"
#include "model/BindingModel.hpp"
#include "model/ReactionModel.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <limits>

using namespace Eigen;

namespace cadet
{

namespace model
{

	/**
	 * @brief Creates a GeneralRateParticle
	 */
	GeneralRateParticle::GeneralRateParticle() : _parDiffOp(nullptr)
	{
	}

	GeneralRateParticle::~GeneralRateParticle() CADET_NOEXCEPT
	{
		delete _parDiffOp;
	}

	bool GeneralRateParticle::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, const int nComp, const int parTypeIdx, const int nParType, const int strideBulkComp)
	{
		_parTypeIdx = parTypeIdx;
		_nComp = nComp;

		std::ostringstream parTypeIdxString;
		parTypeIdxString << std::setfill('0') << std::setw(3) << std::setprecision(0) << _parTypeIdx;
		paramProvider.pushScope("particle_type_" + parTypeIdxString.str());

		// ==== Construct and configure binding model

		_binding = nullptr;
		std::string bindModelName = "NONE";
		bool bindingConfSuccess = true;

		if (paramProvider.exists("ADSORPTION_MODEL"))
			bindModelName = paramProvider.getString("ADSORPTION_MODEL");

		_binding = helper.createBindingModel(bindModelName);
		if (!_binding)
			throw InvalidParameterException("Unknown binding model " + bindModelName);

		// Bound states are kept without a binding model, so that solid phase and cross-phase reactions can act on them
		std::vector<int> nBound = paramProvider.getIntArray("NBOUND");
		if (nBound.size() != _nComp)
			throw InvalidParameterException("Field NBOUND does not contain NCOMP = " + std::to_string(_nComp) + " entries for particle type " + std::to_string(_parTypeIdx));

		// _nBound is unsigned, so a negative entry would turn into a huge number of bound states
		for (int comp = 0; comp < _nComp; ++comp)
		{
			if (nBound[comp] < 0)
				throw InvalidParameterException("Field NBOUND has to be non-negative, but entry " + std::to_string(comp) + " is " + std::to_string(nBound[comp]) + " for particle type " + std::to_string(_parTypeIdx));
		}

		if (!_nBound)
			_nBound = std::make_shared<unsigned int[]>(_nComp);
		std::copy_n(nBound.begin(), _nComp, _nBound.get());

		// ==== Construct and configure particle transport and discretization

		paramProvider.pushScope("discretization");

		const std::string parSpatialMethod = paramProvider.getString("SPATIAL_METHOD");
		if (parSpatialMethod == "DG")
			_parDiffOp = new parts::ParticleDiffusionOperatorDG();
		else if (parSpatialMethod == "FV")
			_parDiffOp = new parts::ParticleDiffusionOperatorFV();
		else
			throw InvalidParameterException("Unsupported SPATIAL_METHOD '" + parSpatialMethod + "' for GeneralRateParticle. Only 'DG' and 'FV' are supported.");

		paramProvider.popScope();

		_parDiffOp->setNBound(_nBound);

		const bool particleTransportConfigSuccess = _parDiffOp->configureModelDiscretization(paramProvider, helper, nComp, parTypeIdx, nParType, strideBulkComp);

		// ==== Configure binding model
		{
			MultiplexedScopeSelector scopeGuard(paramProvider, "adsorption", _binding->usesParamProviderInDiscretizationConfig());
			bindingConfSuccess = _binding->configureModelDiscretization(paramProvider, _nComp, _nBound.get(), _parDiffOp->offsetBoundComp());
			_bindingParDep = paramProvider.exists("BINDING_PARTYPE_DEPENDENT") ? paramProvider.getBool("BINDING_PARTYPE_DEPENDENT") : true;
		}

		// ==== Construct and configure dynamic reaction model

		_reactionParDep = true;
		bool reactionConfSuccess = true;

		_reaction.clearDynamicReactionModels();
		bool hasReaction = false;

		if (paramProvider.exists("NREAC_CROSS_PHASE"))
		{
			hasReaction = true;
			int nReac = paramProvider.getInt("NREAC_CROSS_PHASE");

			reactionConfSuccess = _reaction.configureDiscretization("cross_phase",
				nReac,
				_nComp,
				_nBound.get(),
				_parDiffOp->offsetBoundComp(),
				paramProvider,
				helper) && reactionConfSuccess;

		}
		if (paramProvider.exists("NREAC_LIQUID"))
		{
			hasReaction = true;
			int nReac = paramProvider.getInt("NREAC_LIQUID");

			reactionConfSuccess = _reaction.configureDiscretization("liquid",
				nReac,
				_nComp,
				_nBound.get(),
				_parDiffOp->offsetBoundComp(),
				paramProvider,
				helper) && reactionConfSuccess;
		}
		if (paramProvider.exists("NREAC_SOLID"))
		{
			hasReaction = true;
			int nReac = paramProvider.getInt("NREAC_SOLID");

			reactionConfSuccess = _reaction.configureDiscretization("solid",
				nReac,
				_nComp,
				_nBound.get(),
				_parDiffOp->offsetBoundComp(),
				paramProvider,
				helper) && reactionConfSuccess;

		}

		if (!hasReaction)
		{
			_reaction.empty();
		}

		paramProvider.popScope(); // particle_type_{:03}

		return particleTransportConfigSuccess && bindingConfSuccess && reactionConfSuccess;
	}

	bool GeneralRateParticle::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters, const int nParType, const unsigned int* nBoundBeforeType, const int nTotalBound, bool uoImplementsReqReactions)
	{
		std::ostringstream parTypeIdxString;
		parTypeIdxString << std::setfill('0') << std::setw(3) << std::setprecision(0) << _parTypeIdx;
		paramProvider.pushScope("particle_type_" + parTypeIdxString.str());

		// Reconfigure binding model
		bool bindingConfSuccess = true;
		if (_binding)
		{
			MultiplexedScopeSelector scopeGuard(paramProvider, "adsorption", _binding->requiresConfiguration());
			bindingConfSuccess = _binding->configure(paramProvider, unitOpIdx, ParTypeIndep);
		}

		// Reconfigure reaction model
		bool dynReactionConfSuccess = true;

		if (paramProvider.exists("NREAC_CROSS_PHASE"))
			dynReactionConfSuccess = _reaction.configure("cross_phase", _parTypeIdx, unitOpIdx, paramProvider, false) && dynReactionConfSuccess;
		if (paramProvider.exists("NREAC_LIQUID"))
		{
			dynReactionConfSuccess = _reaction.configure("liquid", _parTypeIdx, unitOpIdx, paramProvider, uoImplementsReqReactions) && dynReactionConfSuccess;
			_cMJacobianEntries.resize(static_cast<std::size_t>(_nComp) * _nComp);
		}
		if (paramProvider.exists("NREAC_SOLID"))
			dynReactionConfSuccess = _reaction.configure("solid", _parTypeIdx, unitOpIdx, paramProvider, false) && dynReactionConfSuccess;


		// Reconfigure particle transport and discretization
		const bool parTransportConfigSuccess = _parDiffOp->configure(unitOpIdx, paramProvider, parameters, nParType, nBoundBeforeType, nTotalBound, _binding->reactionQuasiStationarity());
		
		paramProvider.popScope(); // particle_type_{:03}

		return parTransportConfigSuccess && bindingConfSuccess && dynReactionConfSuccess;
	}

	bool GeneralRateParticle::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx)
	{
		return _parDiffOp->notifyDiscontinuousSectionTransition(t, secIdx);
	}

	int GeneralRateParticle::writeParticleCoordinates(double* coords) const
	{
		return _parDiffOp->writeParticleCoordinates(coords);
	}

	parts::cell::CellParameters GeneralRateParticle::makeCellResidualParams(int const* qsReaction, unsigned int const* nBound) const
	{
		return parts::cell::CellParameters
		{
			_nComp,
			nBound,
			_parDiffOp->offsetBoundComp(),
			_parDiffOp->strideBound(),
			qsReaction,
			getPorosity(),
			getPoreAccessFactor(),
			_binding,
			&_reaction
		};
	}

	int GeneralRateParticle::residual(double t, unsigned int secIdx, double const* yPar, double const* yBulk, double const* yDotPar, double* resPar, double* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithoutParamSensitivity)
	{
		if (resPar)
		{
			if (jacIt.data())
				return residualImpl<double, double, double, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
			else
				return residualImpl<double, double, double, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		}
		else if (jacIt.data())
			return residualImpl<double, double, double, true, false>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return -1;
	}
	int GeneralRateParticle::residual(double t, unsigned int secIdx, double const* yPar, double const* yBulk, double const* yDotPar, active* resPar, active* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<double, active, active, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return residualImpl<double, active, active, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
	}
	int GeneralRateParticle::residual(double t, unsigned int secIdx, active const* yPar, active const* yBulk, double const* yDotPar, active* resPar, active* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithoutParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<active, active, double, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return residualImpl<active, active, double, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
	}
	int GeneralRateParticle::residual(double t, unsigned int secIdx, active const* yPar, active const* yBulk, double const* yDotPar, active* resPar, active* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<active, active, active, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return residualImpl<active, active, active, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
	}

	void GeneralRateParticle::applyTimeDerivativeJacobianTransformation(double* result, unsigned int numParticleBlocks, double* const scratch) const
	{
		const auto& cm = _reaction.conservedMoieties("liquid");
		if (!cm.isEnabled() || (cm.numEquilibriumReactions() == 0))
			return;

		for (unsigned int particle = 0; particle < numParticleBlocks; ++particle)
		{
			double* const particleResult = result + particle * strideParBlock();
			for (int shell = 0; shell < nDiscPoints(); ++shell)
			{
				double* const localResult = particleResult + shell * stridePoint();
				std::copy_n(localResult, _nComp, scratch);
				cm.applyToDerivativeVector(localResult, scratch, _nComp);
			}
		}
	}

	template <typename StateType, typename ResidualType, typename ParamType, bool wantNonLinJac, bool wantRes>
	int GeneralRateParticle::residualImpl(double t, unsigned int secIdx, StateType const* yPar, StateType const* yBulk, double const* yDotPar, ResidualType* resPar, ResidualType* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc)
	{
		int const* const qsBinding = _binding->reactionQuasiStationarity();
		const parts::cell::CellParameters cellResParams = makeCellResidualParams(qsBinding, _nBound.get());

		linalg::BandedEigenSparseRowIterator jacBase = jacIt;

		// Handle time derivatives, binding, dynamic reactions: residualKernel computes discrete point wise,
		// so we loop over each discrete particle point
		for (unsigned int par = 0; par < nDiscPoints(); ++par)
		{
			// local pointers to current particle node, needed in residualKernel
			StateType const* local_y = yPar + par * stridePoint();
			double const* local_yDot = yDotPar ? yDotPar + par * stridePoint() : nullptr;
			ResidualType* local_res = resPar ? resPar + par * stridePoint() : nullptr;

			// r (particle) coordinate of current node (particle radius normed to 1) - needed in externally dependent adsorption kinetic
			packing.colPos.particle = relativeCoordinate(par);

			if (wantRes)
				parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, linalg::BandedEigenSparseRowIterator, wantNonLinJac, true>(
					t, secIdx, packing.colPos, local_y, local_yDot, local_res, jacIt, cellResParams, tlmAlloc
				);
			else
				parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, linalg::BandedEigenSparseRowIterator, wantNonLinJac, false, false>(
					t, secIdx, packing.colPos, local_y, local_yDot, local_res, jacIt, cellResParams, tlmAlloc
				);

			// Move rowiterator to next particle node
			jacIt += stridePoint();
		}

		// particle diffusion, including film diffusion boundary condition
		ResidualType* wantResPtr = wantRes ? resPar : nullptr;
		linalg::BandedEigenSparseRowIterator jacSafe = wantNonLinJac ? jacBase : linalg::BandedEigenSparseRowIterator{};

		// Film flux that the discretization carries over from the surface diffusion of rapid-equilibrium bound states
		BufferedArray<ResidualType> surfDiffFilmFlux = tlmAlloc.array<ResidualType>(_nComp);
		std::fill_n(static_cast<ResidualType*>(surfDiffFilmFlux), _nComp, ResidualType(0.0));

		_parDiffOp->residual(t, secIdx, yPar, yBulk, yDotPar, wantResPtr, wantRes ? static_cast<ResidualType*>(surfDiffFilmFlux) : nullptr, packing.colPos, packing.velocity, jacSafe, typename ParamSens<ParamType>::enabled());

		if (wantRes)
		{
			// film diffusion bulk eq. term
			const ParamType surfToVol = static_cast<ParamType>(surfaceToVolumeRatio());

			// Add flux to column void / bulk volume using discretized film diffusion
			for (unsigned int comp = 0; comp < _nComp; ++comp)
			{
				const ParamType discretizedFilmDiffusionFactor = static_cast<ParamType>(_parDiffOp->discretizedFilmDiffusionFactor(secIdx, comp, packing.colPos, packing.velocity));
				// FILM_DIFFUSION_DEP evaluated pointwise at this bulk point's position/velocity
				const ParamType filmDiff_comp = static_cast<ParamType>(_parDiffOp->modifiedFilmDiffusion(secIdx, comp, packing.colPos, packing.velocity));

				// A non-local bulk side operator is applied by the owning unit operation once every particle
				// has contributed, so the bare flux is handed over in that case, see bulkFilmTransfer
				const ParamType bulkWeight = packing.bulkFilm.nodeLocal() ? static_cast<ParamType>(*packing.bulkFilm.weight(packing.bulkPoint, comp)) : ParamType(1.0);

				// The weight takes the place of the plain prefactor in the product, so that the node local
				// operator reproduces the unweighted term bit for bit
				const ParamType jacCF_val = bulkWeight * surfToVol;

				// + weight * (surfaceToVolumeRatio^p_j) * d_j * (k_f * [c^b - c^p])
				resBulk[comp] += discretizedFilmDiffusionFactor * filmDiff_comp * jacCF_val * static_cast<ParamType>(packing.parTypeVolFrac) * (yBulk[comp] - yPar[(nDiscPoints() - 1) * stridePoint() + comp]);

				// + weight * (surfaceToVolumeRatio^p_j) * d_j * (surface diffusion part of the film flux)
				resBulk[comp] += jacCF_val * static_cast<ParamType>(packing.parTypeVolFrac) * surfDiffFilmFlux[comp];
			}
		}

		const auto& cm = _reaction.conservedMoieties("liquid");
		const bool hasLiquidEquilibrium = cm.isEnabled() && (cm.numEquilibriumReactions() > 0);
		if (wantRes && hasLiquidEquilibrium)
		{
			const unsigned int nMoieties = cm.numMoieties();
			BufferedArray<ResidualType> scratchBuffer = tlmAlloc.array<ResidualType>(_nComp);
			ResidualType* const scratch = static_cast<ResidualType*>(scratchBuffer);

			for (unsigned int par = 0; par < nDiscPoints(); ++par)
			{
				StateType const* const c = yPar + par * stridePoint();
				ResidualType* const localRes = resPar + par * stridePoint();
				packing.colPos.particle = relativeCoordinate(par);

				std::copy_n(localRes, _nComp, scratch);
				cm.applyToVector(localRes, scratch, _nComp);
				std::fill_n(localRes + nMoieties, _reaction.conservedMoieties("liquid").numEquilibriumReactions(), 0.0);
				unsigned int eqIdx = 0;
				for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
				{
					if (!reaction)
						continue;

					reaction->residualEquilibriumFlux(t, secIdx, packing.colPos, _nComp,
						c, localRes + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
				}
				cadet_assert(eqIdx == _reaction.conservedMoieties("liquid").numEquilibriumReactions());
			}
		}

		if (wantNonLinJac && hasLiquidEquilibrium)
		{
			const unsigned int nMoieties = cm.numMoieties();
			auto& jacobian = jacBase.matrix();
			std::size_t scratchSize = 0;
			for (unsigned int par = 0; par < nDiscPoints(); ++par)
			{
				const unsigned int rowOffset = jacBase.row() + par * stridePoint();
				scratchSize = std::max(scratchSize, cm.matrixBufferSize(jacobian, _nComp, rowOffset, 0, jacobian.cols()));
			}

			BufferedArray<Eigen::Triplet<double>> scratch =
				tlmAlloc.array<Eigen::Triplet<double>>(scratchSize);

			for (unsigned int par = 0; par < nDiscPoints(); ++par)
			{
				const unsigned int rowOffset = jacBase.row() + par * stridePoint();
				const std::size_t shellScratchSize = cm.matrixBufferSize(jacobian, _nComp, rowOffset, 0, jacobian.cols());
				cm.applyToMatrix(jacobian, _nComp, rowOffset, 0, jacobian.cols(), static_cast<Eigen::Triplet<double>*>(scratch), shellScratchSize);

				packing.colPos.particle = relativeCoordinate(par);
				linalg::BandedEigenSparseRowIterator equilibriumJacobian(jacobian, rowOffset + nMoieties);
				unsigned int eqIdx = 0;
				for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
				{
					if (!reaction)
						continue;

					reaction->analyticEquilibriumJacobian(t, secIdx, packing.colPos, _nComp,
						reinterpret_cast<double const*>(yPar + par * stridePoint()), eqIdx, nMoieties, equilibriumJacobian, tlmAlloc.manageRemainingMemory());
				}
				cadet_assert(eqIdx == _reaction.conservedMoieties("liquid").numEquilibriumReactions());
			}
		}

		return 0;
	}

	void GeneralRateParticle::setParJacPattern(std::vector<Eigen::Triplet<double>>& tripletList, const unsigned int offsetPar, const unsigned int offsetBulk, unsigned int colNode, unsigned int secIdx, const bulkFilmTransfer& bulkFilm) const
	{
		_parDiffOp->setParticleJacobianPattern(tripletList, offsetPar, offsetBulk, colNode, secIdx, bulkFilm);

		const auto& cm = _reaction.conservedMoieties("liquid");
		if (!cm.isEnabled() || (cm.numEquilibriumReactions() == 0))
			return;

		cm.addPatternToBlocks(tripletList, _nComp, offsetPar, nDiscPoints(), stridePoint(),
			0, std::numeric_limits<Eigen::Index>::max());
	}

	unsigned int GeneralRateParticle::jacobianNNZperParticle() const
	{
		const int bindingNNZ = _parDiffOp->nDiscPoints() * (_parDiffOp->strideBound() + _nComp) * (_parDiffOp->strideBound() + _nComp);
		const auto& cm = _reaction.conservedMoieties("liquid");
		const unsigned int conservedMoietyNNZ = (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			? nDiscPoints() * cm.numMoieties() * (strideParBlock() + _nComp)
			: 0u;

		return _parDiffOp->jacobianNNZperParticle() + bindingNNZ + conservedMoietyNNZ;
	}

	int GeneralRateParticle::calcParticleDiffJacobian(const int secIdx, const int colNode, const int offsetLocalCp, Eigen::SparseMatrix<double, RowMajor>& globalJac)
	{
		return _parDiffOp->calcParticleDiffJacobian(secIdx, colNode, offsetLocalCp, globalJac);
	}
	
	void GeneralRateParticle::bulkFilmTransferCoefficients(unsigned int secIdx, active const* const pointVelocity, const int nBulkPoints, active* filmDiffusion) const
	{
		// The bulk side flux carries the discretized film transfer coefficient of the particle
		// discretization, which for a finite volume particle differs from FILM_DIFFUSION itself
		for (int colNode = 0; colNode < nBulkPoints; ++colNode)
		{
			const ColumnPosition colPos{ 0.0, 0.0, 0.0 };

			for (unsigned int comp = 0; comp < _nComp; ++comp)
				filmDiffusion[colNode * _nComp + comp] = _parDiffOp->discretizedFilmDiffusionFactor(secIdx, comp, colPos, pointVelocity[colNode])
					* _parDiffOp->modifiedFilmDiffusion(secIdx, comp, colPos, pointVelocity[colNode]);
		}
	}

	int GeneralRateParticle::calcFilmDiffJacobian(unsigned int secIdx, const int offsetCp, const int offsetC, const int nBulkPoints, const int nParType, const bulkFilmTransfer& bulkFilm, const active* const parTypeVolFrac, const active* const pointVelocity, Eigen::SparseMatrix<double, RowMajor>& globalJac, bool outliersOnly)
	{
		const auto& cm = _reaction.conservedMoieties("liquid");
		const bool transformCrossDependencies = outliersOnly && cm.isEnabled() && (cm.numEquilibriumReactions() > 0);
		if (transformCrossDependencies)
		{
			for (unsigned int bulkPoint = 0; bulkPoint < nBulkPoints; ++bulkPoint)
			{
				const int bulkOffset = offsetC + bulkPoint * _nComp;
				const int particleOffset = offsetCp + bulkPoint * strideParBlock();
				for (unsigned int par = 0; par < nDiscPoints(); ++par)
				{
					const int rowOffset = particleOffset + par * stridePoint();
					for (unsigned int state = 0; state < _nComp; ++state)
					{
						for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(globalJac, rowOffset + state); it; ++it)
						{
							if ((it.col() >= bulkOffset) && (it.col() < bulkOffset + _nComp))
								it.valueRef() = 0.0;
						}
					}
				}
			}
		}

		const int success = _parDiffOp->calcFilmDiffJacobian(secIdx, offsetCp, offsetC, nBulkPoints, nParType, bulkFilm, parTypeVolFrac, pointVelocity, globalJac, outliersOnly);
		if (!transformCrossDependencies)
			return success;

		for (unsigned int bulkPoint = 0; bulkPoint < nBulkPoints; ++bulkPoint)
		{
			const int bulkOffset = offsetC + bulkPoint * _nComp;
			const int particleOffset = offsetCp + bulkPoint * strideParBlock();
			for (unsigned int par = 0; par < nDiscPoints(); ++par)
				cm.applyToMatrix(globalJac, _nComp, particleOffset + par * stridePoint(), bulkOffset, bulkOffset + _nComp, _cMJacobianEntries.data(), _cMJacobianEntries.size());
		}

		return success;
	}

	bool GeneralRateParticle::setParameter(const ParameterId& pId, double value)
	{
		return _parDiffOp->setParameter(pId, value);
	}

	bool GeneralRateParticle::setParameter(const ParameterId& pId, int value)
	{
		return _parDiffOp->setParameter(pId, value);
	}

	bool GeneralRateParticle::setParameter(const ParameterId& pId, bool value)
	{
		return _parDiffOp->setParameter(pId, value);
	}

	bool GeneralRateParticle::setSensitiveParameterValue(const std::unordered_set<active*>& sensParams, const ParameterId& pId, double value)
	{
		return _parDiffOp->setSensitiveParameterValue(sensParams, pId, value);
	}

	bool GeneralRateParticle::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
	{
		return _parDiffOp->setSensitiveParameter(sensParams, pId, adDirection, adValue);
	}

	std::unordered_map<ParameterId, double> GeneralRateParticle::getAllParameterValues(std::unordered_map<ParameterId, double>& data) const
	{
		model::getAllParameterValues(data, std::vector<IParameterStateDependence*>{_parDiffOp->getParDepSurfDiffusion()}, _parDiffOp->paramDepSurfDiffParTypeIndep());
		
		return data;
	}

	double GeneralRateParticle::getParameterDouble(const ParameterId& pId) const
	{
		double val = 0.0;

		if (model::getParameterDouble(pId, std::vector<IParameterStateDependence*>{_parDiffOp->getParDepSurfDiffusion()}, _parDiffOp->paramDepSurfDiffParTypeIndep(), val))
			return val;
		else
			return static_cast<double>(false);
	}

	bool GeneralRateParticle::hasParameter(const ParameterId& pId) const
	{
		if (model::hasParameter(pId, std::vector<IParameterStateDependence*>{_parDiffOp->getParDepSurfDiffusion()}, _parDiffOp->paramDepSurfDiffParTypeIndep()))
			return true;

		return false;
	}

	void registerGeneralRateParticleModel(std::unordered_map<std::string, std::function<model::IParticleModel* ()>>& particles)
	{
		particles[GeneralRateParticle::identifier()] = []() { return new GeneralRateParticle(); };
	}

}  // namespace model

}  // namespace cadet
