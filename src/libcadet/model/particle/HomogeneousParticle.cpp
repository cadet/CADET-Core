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

#include "model/particle/HomogeneousParticle.hpp"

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

using namespace Eigen;

namespace cadet
{

namespace model
{

	/**
	 * @brief Creates a HomogeneousParticle
	 */
	HomogeneousParticle::HomogeneousParticle() : _filmDiffusionDep(nullptr), _boundOffset(nullptr)
	{
	}

	HomogeneousParticle::~HomogeneousParticle() CADET_NOEXCEPT
	{
		delete[] _boundOffset;
		delete _filmDiffusionDep;
	}

	bool HomogeneousParticle::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, const int nComp, const int parTypeIdx, const int nParType, const int strideBulkComp)
	{
		_strideBulkComp = strideBulkComp;

		_parTypeIdx = parTypeIdx;
		_nComp = nComp;

		std::ostringstream parTypeIdxString;
		parTypeIdxString << std::setfill('0') << std::setw(3) << std::setprecision(0) << _parTypeIdx;
		paramProvider.pushScope("particle_type_" + parTypeIdxString.str());

		// Read particle geometry and default to Sphere
		_parGeomSurfToVol = _SurfVolRatioSphere;
		if (paramProvider.exists("PAR_GEOM"))
		{
			std::vector<std::string> pg = paramProvider.getStringArray("PAR_GEOM");
			if (pg.size() > 1)
				throw InvalidParameterException("Only one geometry must be specified, multiple are given for particle type " + std::to_string(_parTypeIdx));
			else

				if (pg[0] == "SPHERE")
					_parGeomSurfToVol = _SurfVolRatioSphere;
				else if (pg[0] == "CYLINDER")
					_parGeomSurfToVol = _SurfVolRatioCylinder;
				else if (pg[0] == "SLAB")
					_parGeomSurfToVol = _SurfVolRatioSlab;
				else
					throw InvalidParameterException("Unknown particle geometry type \"" + pg[0] + "\" for particle type " + std::to_string(_parTypeIdx));
		}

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

		// ==== Construct film diffusion parameter dependence (e.g. on velocity), mirrors COL_DISPERSION_DEP
		delete _filmDiffusionDep;
		_filmDiffusionDep = nullptr;
		_filmDiffusionDepTypeDep = true;
		if (paramProvider.exists("FILM_DIFFUSION_DEP"))
		{
			const std::string paramDepName = paramProvider.getString("FILM_DIFFUSION_DEP");
			_filmDiffusionDep = helper.createParameterParameterDependence(paramDepName);
			if (!_filmDiffusionDep)
				throw InvalidParameterException("Unknown parameter dependence " + paramDepName + " in FILM_DIFFUSION_DEP for particle type " + std::to_string(_parTypeIdx));
			_filmDiffusionDep->configureModelDiscretization(paramProvider);
		}

		// Precompute offsets and total number of bound states (DOFs in solid phase)
		if (!_boundOffset)
			_boundOffset = new unsigned int[_nComp];

		_boundOffset[0] = 0.0;
		_strideBound = std::accumulate(_nBound.get(), _nBound.get() + _nComp, 0u);

		for (unsigned int i = 1; i < _nComp; ++i)
		{
			_boundOffset[i] = _boundOffset[i - 1] + _nBound[i - 1];
		}

		// ==== Construct and configure binding model

		_binding = nullptr;
		std::string bindModelName = "NONE";
		bool bindingConfSuccess = true;

		if (paramProvider.exists("ADSORPTION_MODEL"))
			bindModelName = paramProvider.getString("ADSORPTION_MODEL");

		_binding = helper.createBindingModel(bindModelName);
		if (!_binding)
			throw InvalidParameterException("Unknown binding model " + bindModelName);

		{
			MultiplexedScopeSelector scopeGuard(paramProvider, "adsorption", _binding->usesParamProviderInDiscretizationConfig());
			bindingConfSuccess = _binding->configureModelDiscretization(paramProvider, _nComp, _nBound.get(), _boundOffset);
			_bindingParDep = paramProvider.exists("BINDING_PARTYPE_DEPENDENT") ? paramProvider.getBool("BINDING_PARTYPE_DEPENDENT") : true;
		}

		// ==== Construct and configure dynamic reaction model

		_reactionParDep = true;
		bool hasReaction = false;
		bool reactionConfSuccess = true;

		_reaction.clearDynamicReactionModels();

		if (paramProvider.exists("NREAC_CROSS_PHASE"))
		{
			hasReaction = true;
			int nReac = paramProvider.getInt("NREAC_CROSS_PHASE");
			reactionConfSuccess = _reaction.configureDiscretization("cross_phase",
				nReac,
				_nComp,
				_nBound.get(),
				_boundOffset,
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
				_boundOffset,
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
				_boundOffset,
				paramProvider,
				helper) && reactionConfSuccess;

		}

		if (!hasReaction)
		{
			_reaction.empty();
		}

		paramProvider.popScope(); // particle_type_{:03}

		return bindingConfSuccess && reactionConfSuccess;
	}

	bool HomogeneousParticle::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters, const int nParType, const unsigned int* nBoundBeforeType, const int nTotalBound, bool uoImplementsReqReactions)
	{
		std::ostringstream parTypeIdxString;
		parTypeIdxString << std::setfill('0') << std::setw(3) << std::setprecision(0) << _parTypeIdx;
		paramProvider.pushScope("particle_type_" + parTypeIdxString.str());

		// Read geometry parameters

		_parRadius = paramProvider.getDouble("PAR_RADIUS");
		
		_parRadiusParTypeDep =  true;
		if (paramProvider.exists("PAR_RADIUS_PARTYPE_DEPENDENT"))
			_parRadiusParTypeDep = paramProvider.getBool("PAR_RADIUS_PARTYPE_DEPENDENT");

		if (!_parRadiusParTypeDep && _parTypeIdx == 0)
			parameters[makeParamId(hashStringRuntime("PAR_RADIUS"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parRadius;
		else if (_parRadiusParTypeDep)
			parameters[makeParamId(hashStringRuntime("PAR_RADIUS"), unitOpIdx, CompIndep, _parTypeIdx, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parRadius;

		if (_parRadius <= 0.0)
			throw InvalidParameterException("Particle radius is not bigger than zero for particle type " + std::to_string(_parTypeIdx));

		_parPorosity = paramProvider.getDouble("PAR_POROSITY");

		_parPorosityParTypeDep = true;
		if (paramProvider.exists("PAR_POROSITY_PARTYPE_DEPENDENT"))
			_parPorosityParTypeDep = paramProvider.getBool("PAR_POROSITY_PARTYPE_DEPENDENT");

		if (!_parPorosityParTypeDep && _parTypeIdx == 0)
			parameters[makeParamId(hashStringRuntime("PAR_POROSITY"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parPorosity;
		else if (_parPorosityParTypeDep)
			parameters[makeParamId(hashStringRuntime("PAR_POROSITY"), unitOpIdx, CompIndep, _parTypeIdx, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parPorosity;

		if (_parPorosity <= 0.0 || _parPorosity > 1.0)
			throw InvalidParameterException("Particle porosity is not within (0, 1] for particle type " + std::to_string(_parTypeIdx));

		bool filmDiffParTypeDep = paramProvider.exists("FILM_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getBool("FILM_DIFFUSION_PARTYPE_DEPENDENT") : true;
		_filmDiffusionMode = readAndRegisterMultiplexCompSecParam(paramProvider, parameters, _filmDiffusion, "FILM_DIFFUSION", _nComp, _parTypeIdx, filmDiffParTypeDep, unitOpIdx);

		for (std::size_t i = 0; i < _filmDiffusion.size(); ++i)
		{
			if (static_cast<double>(_filmDiffusion[i]) < 0.0)
				throw InvalidParameterException("Field FILM_DIFFUSION has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(static_cast<double>(_filmDiffusion[i])) + " for particle type " + std::to_string(_parTypeIdx));
		}

		bool filmDiffDepConfSuccess = true;
		if (_filmDiffusionDep)
		{
			_filmDiffusionDepTypeDep = paramProvider.exists("FILM_DIFFUSION_DEP_PARTYPE_DEPENDENT") ? paramProvider.getBool("FILM_DIFFUSION_DEP_PARTYPE_DEPENDENT") : true;
			filmDiffDepConfSuccess = _filmDiffusionDep->configure(paramProvider, unitOpIdx, _filmDiffusionDepTypeDep ? static_cast<ParticleTypeIdx>(_parTypeIdx) : ParTypeIndep, BoundStateIndep, "FILM_DIFFUSION_DEP");
			if (!filmDiffDepConfSuccess)
				throw InvalidParameterException("Failed to configure film diffusion parameter dependency (FILM_DIFFUSION_DEP) for particle type " + std::to_string(_parTypeIdx));
		}

		checkPoreAccessibilityMultiplex(paramProvider);
		if (paramProvider.exists("PORE_ACCESSIBILITY"))
		{
			bool poreAccessParTypeDep = paramProvider.exists("PORE_ACCESSIBILITY_PARTYPE_DEPENDENT") ? paramProvider.getBool("PORE_ACCESSIBILITY_PARTYPE_DEPENDENT") : true;
			_poreAccessFactorMode = readAndRegisterMultiplexCompSecParam(paramProvider, parameters, _poreAccessFactor, "PORE_ACCESSIBILITY", _nComp, _parTypeIdx, poreAccessParTypeDep, unitOpIdx);

			for (std::size_t i = 0; i < _poreAccessFactor.size(); ++i)
			{
				const double val = static_cast<double>(_poreAccessFactor[i]);
				if (!(val > 0.0) || (val > 1.0))
					throw InvalidParameterException("Field PORE_ACCESSIBILITY has to be in (0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(val) + " for particle type " + std::to_string(_parTypeIdx));
			}
		}
		else
		{
			_poreAccessFactorMode = MultiplexMode::ComponentType;
			_poreAccessFactor = std::vector<cadet::active>(_nComp, 1.0);
		}

		//// Done in the unit operation: Register initial conditions parameters
		//registerParam1DArray(parameters, _initC, [=](bool multi, unsigned int comp) { return makeParamId(hashString("INIT_C"), unitOpIdx, comp, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep); });

		//if (__bindingParDep)
		//{
		//	for (unsigned int c = 0; c < nComp; ++c)
		//		parameters[makeParamId(hashString("INIT_CP"), unitOpIdx, c, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_initCp[c];
		//}
		//else
		//	registerParam2DArray(parameters, _initCp, [=](bool multi, unsigned int type, unsigned int comp) { return makeParamId(hashString("INIT_CP"), unitOpIdx, comp, type, BoundStateIndep, ReactionIndep, SectionIndep); }, nComp);


		//if (!_binding.empty())
		//{
		//	const unsigned int maxBoundStates = *std::max_element(_strideBound, _strideBound + _nParType);
		//	std::vector<ParameterId> initParams(maxBoundStates);

		//	if (__bindingParDep)
		//	{
		//		_binding[0]->fillBoundPhaseInitialParameters(initParams.data(), unitOpIdx, ParTypeIndep);

		//		active* const iq = _initCs.data() + _nBoundBeforeType[0];
		//		for (unsigned int i = 0; i < _strideBound[0]; ++i)
		//			parameters[initParams[i]] = iq + i;
		//	}
		//	else
		//	{
		//		for (unsigned int type = 0; type < _nParType; ++type)
		//		{
		//			_binding[type]->fillBoundPhaseInitialParameters(initParams.data(), unitOpIdx, type);

		//			active* const iq = _initCs.data() + _nBoundBeforeType[type];
		//			for (unsigned int i = 0; i < _strideBound[type]; ++i)
		//				parameters[initParams[i]] = iq + i;
		//		}
		//	}
		//}

		// Reconfigure binding model
		bool bindingConfSuccess = true;
		if (_binding)
		{
			if (_binding->requiresConfiguration())
			{
				MultiplexedScopeSelector scopeGuard(paramProvider, "adsorption", _binding->requiresConfiguration());
				bindingConfSuccess = _binding->configure(paramProvider, unitOpIdx, ParTypeIndep);
			}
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


		paramProvider.popScope(); // particle_type_{:03}

		return bindingConfSuccess && dynReactionConfSuccess && filmDiffDepConfSuccess;
	}

	bool HomogeneousParticle::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx)
	{
		return true;
	}

	int HomogeneousParticle::writeParticleCoordinates(double* coords) const
	{
		coords[0] = static_cast<double>(_parRadius) / 0.5;
		return 1;
	}

	parts::cell::CellParameters HomogeneousParticle::makeCellResidualParams(int const* qsReaction, unsigned int const* nBound) const
	{
		return parts::cell::CellParameters
		{
			_nComp,
			nBound,
			_boundOffset,
			_strideBound,
			qsReaction,
			getPorosity(),
			getPoreAccessFactor(),
			_binding,
			&_reaction
		};
	}

	int HomogeneousParticle::residual(double t, unsigned int secIdx, double const* yPar, double const* yBulk, double const* yDotPar, double* resPar, double* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithoutParamSensitivity)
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
	int HomogeneousParticle::residual(double t, unsigned int secIdx, double const* yPar, double const* yBulk, double const* yDotPar, active* resPar, active* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<double, active, active, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return residualImpl<double, active, active, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
	}
	int HomogeneousParticle::residual(double t, unsigned int secIdx, active const* yPar, active const* yBulk, double const* yDotPar, active* resPar, active* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithoutParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<active, active, double, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return residualImpl<active, active, double, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
	}
	int HomogeneousParticle::residual(double t, unsigned int secIdx, active const* yPar, active const* yBulk, double const* yDotPar, active* resPar, active* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc, WithParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<active, active, active, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
		else
			return residualImpl<active, active, active, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, resBulk, packing, jacIt, tlmAlloc);
	}

	void HomogeneousParticle::applyTimeDerivativeJacobianTransformation(double* result, unsigned int numParticleBlocks, double* const scratch) const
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
	int HomogeneousParticle::residualImpl(double t, unsigned int secIdx, StateType const* yPar, StateType const* yBulk, double const* yDotPar, ResidualType* resPar, ResidualType* resBulk, columnPackingParameters packing, linalg::BandedEigenSparseRowIterator& jacIt, LinearBufferAllocator tlmAlloc)
	{
		int const* const qsBinding = _binding->reactionQuasiStationarity();
		const parts::cell::CellParameters cellResParams = makeCellResidualParams(qsBinding, _nBound.get());

		linalg::BandedEigenSparseRowIterator jacBase = jacIt;

		// Handle time derivatives, binding, dynamic reactions

		// r (particle) coordinate of current node (particle radius normed to 1) - needed in externally dependent adsorption kinetic
		packing.colPos.particle = relativeCoordinate(0);

		if (wantRes)
			parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, linalg::BandedEigenSparseRowIterator, wantNonLinJac, true>(
				t, secIdx, packing.colPos, yPar, yDotPar ? yDotPar : nullptr, resPar ? resPar : nullptr, jacIt, cellResParams, tlmAlloc
			);
		else
			parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, linalg::BandedEigenSparseRowIterator, wantNonLinJac, false, false>(
				t, secIdx, packing.colPos, yPar, yDotPar ? yDotPar : nullptr, resPar ? resPar : nullptr, jacIt, cellResParams, tlmAlloc
			);

		const ParamType jacPF_val = -static_cast<ParamType>(surfaceToVolumeRatio()) / static_cast<ParamType>(_parPorosity);
		const ParamType surfToVol = static_cast<ParamType>(surfaceToVolumeRatio());

		// Film diffusion flux
		if (wantRes)
		{
			for (unsigned int comp = 0; comp < _nComp; ++comp)
			{
				// FILM_DIFFUSION_DEP evaluated pointwise at this bulk point's position/velocity
				const ParamType filmDiff_comp = static_cast<ParamType>(modifiedFilmDiffusion(secIdx, comp, packing.colPos, packing.velocity));

				// flux into particle
				resPar[comp] += jacPF_val / static_cast<ParamType>(_poreAccessFactor[comp]) * filmDiff_comp * (yBulk[comp * _strideBulkComp] - yPar[comp]);
				// flux into bulk
				// A non-local bulk side operator is applied by the owning unit operation once every particle
				// has contributed, so the bare flux is handed over in that case, see bulkFilmTransfer
				const ParamType bulkWeight = packing.bulkFilm.nodeLocal() ? static_cast<ParamType>(*packing.bulkFilm.weight(packing.bulkPoint, comp)) : ParamType(1.0);

				// The weight takes the place of the plain prefactor in the product, so that the node local
				// operator reproduces the unweighted term bit for bit
				const ParamType jacCF_val = bulkWeight * surfToVol;

				resBulk[comp] += jacCF_val * filmDiff_comp * static_cast<ParamType>(packing.parTypeVolFrac) * (yBulk[comp] - yPar[comp]);
			}
		}

		const auto& cm = _reaction.conservedMoieties("liquid");
		if (wantRes && cm.isEnabled() && cm.numEquilibriumReactions() > 0)
		{
			const unsigned int nMoieties = cm.numMoieties();

			BufferedArray<ResidualType> scratchBuffer = tlmAlloc.array<ResidualType>(_nComp);
			ResidualType* const scratch = static_cast<ResidualType*>(scratchBuffer);

			StateType const* const c =  yPar;
			ResidualType* const localRes = resPar;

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

		if (wantNonLinJac && cm.isEnabled() && cm.numEquilibriumReactions() > 0)
		{

			const unsigned int nMoieties = cm.numMoieties();
			auto& jacobian = jacBase.matrix();
			const std::size_t scratchSize = cm.matrixBufferSize(jacobian, _nComp, jacBase.row(), 0, jacobian.cols());
			BufferedArray<Eigen::Triplet<double>> scratch = tlmAlloc.array<Eigen::Triplet<double>>(scratchSize);

			cm.applyToMatrix(jacobian, _nComp, jacBase.row(), 0, jacobian.cols(), static_cast<Eigen::Triplet<double>*>(scratch), scratchSize);

			linalg::BandedEigenSparseRowIterator equilibriumJacobian(jacobian, jacBase.row() + nMoieties);
			unsigned int eqIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (!reaction)
					continue;

				reaction->analyticEquilibriumJacobian(t, secIdx, packing.colPos, _nComp,
					reinterpret_cast<double const*>(yPar), eqIdx, nMoieties, equilibriumJacobian, tlmAlloc.manageRemainingMemory());
			}
			cadet_assert(eqIdx == _reaction.conservedMoieties("liquid").numEquilibriumReactions());

		}

		return true;
	}

	void HomogeneousParticle::setParJacPattern(std::vector<Eigen::Triplet<double>>& tripletList, const unsigned int offsetPar, const unsigned int offsetBulk, unsigned int colNode, unsigned int secIdx, const bulkFilmTransfer& bulkFilm) const
	{
		// binding and reaction Jacobian pattern
		// add dense nComp * nBound blocks, since all solid and liquid entries can be coupled through reaction and or binding.
		for (unsigned int parState = 0; parState < _nComp + _strideBound; parState++) {
			for (unsigned int toParState = 0; toParState < _nComp + _strideBound; toParState++) {
				tripletList.push_back(Eigen::Triplet<double>(offsetPar + parState, offsetPar + toParState, 0.0));
			}
		}

		// flux Jacobian pattern
		for (unsigned int comp = 0; comp < _nComp; comp++)
		{
			tripletList.push_back(Eigen::Triplet<double>(offsetPar + comp, offsetBulk + comp, 0.0));

			// The bulk side operator may spread this flux over further discrete points, see bulkFilmTransfer
			for (int k = 0; k < bulkFilm.stencilSize; ++k)
			{
				const int rowShift = bulkFilm.offsets ? bulkFilm.offset(colNode)[k] * bulkFilm.strideBulkPoint : 0;
				tripletList.push_back(Eigen::Triplet<double>(offsetBulk + rowShift + comp, offsetPar + comp, 0.0));
			}
		}

		const auto& cm = _reaction.conservedMoieties("liquid");
		if (cm.isEnabled() && cm.numEquilibriumReactions() > 0)
			cm.addPatternToBlocks(tripletList, _nComp, offsetPar, 1, stridePoint(), offsetBulk, offsetBulk + _nComp);

	}

	unsigned int HomogeneousParticle::jacobianNNZperParticle() const
	{
		const auto& cm = _reaction.conservedMoieties("liquid");
		const unsigned int conservedMoietyEntries = (cm.isEnabled() && cm.numEquilibriumReactions() > 0) ? cm.numMoieties() * _nComp: 0u;

		return (_nComp + _strideBound) * (_nComp + _strideBound) + _nComp * 4 + conservedMoietyEntries;
	}

	int HomogeneousParticle::calcParticleDiffJacobian(const int secIdx, const int colNode, const int offsetLocalCp, Eigen::SparseMatrix<double, RowMajor>& globalJac)
	{
		return 1;
	}
	
	int HomogeneousParticle::calcFilmDiffJacobian(unsigned int secIdx, const int offsetCp, const int offsetC, const int nBulkPoints, const int nParType, const bulkFilmTransfer& bulkFilm, const active* const parTypeVolFrac, const active* const pointVelocity, Eigen::SparseMatrix<double, RowMajor>& globalJac, bool crossDepsOnly)
	{
		const double jacPF_val = -static_cast<double>(surfaceToVolumeRatio()) / static_cast<double>(_parPorosity);

		// Ordering of diffusion:
		// sec0type0comp0, sec0type0comp1, sec0type0comp2, sec0type1comp0, sec0type1comp1, sec0type1comp2,
		// sec1type0comp0, sec1type0comp1, sec1type0comp2, sec1type1comp0, sec1type1comp1, sec1type1comp2, ...
		active const* const poreAccFactor = _poreAccessFactor.data();

		linalg::BandedEigenSparseRowIterator jacC(globalJac, offsetC);
		linalg::BandedEigenSparseRowIterator jacP(globalJac, offsetCp);
		const auto& cm = _reaction.conservedMoieties("liquid");
		const bool crossDepAndEquilibriumReaction = crossDepsOnly && cm.isEnabled() && (cm.numEquilibriumReactions() > 0);

		for (unsigned int colNode = 0; colNode < nBulkPoints; colNode++, jacP += _strideBound)
		{
			const double surfToVol = static_cast<double>(surfaceToVolumeRatio());
			int const* const bulkOffset = bulkFilm.offsets ? bulkFilm.offset(colNode) : nullptr;

			const int bulkRowOffset = jacC.row();
			const int particleRowOffset = jacP.row();
			if (crossDepAndEquilibriumReaction)
			{
				// Remove values left by a previous transformed Jacobian before assembling the raw diagonal block.
				for (unsigned int state = 0; state < _nComp; ++state)
				{
					for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(globalJac, particleRowOffset + state); it; ++it)
					{
						if ((it.col() >= bulkRowOffset) && (it.col() < bulkRowOffset + _nComp))
							it.valueRef() = 0.0;
					}
				}
			}

			// FILM_DIFFUSION_DEP is evaluated pointwise at this bulk point's local velocity
			// (mass-lumped, same fidelity as FV's own midpoint-rule approximation of this term).
			// Position is a no-op for the only supported dependency (POWER_LAW), which only uses velocity.
			for (unsigned int comp = 0; comp < _nComp; comp++, ++jacC, ++jacP) {
				const double filmDiff_comp = static_cast<double>(modifiedFilmDiffusion(secIdx, comp, ColumnPosition{ 0.0, 0.0, 0.0 }, pointVelocity[colNode]));

				active const* const bulkWeight = bulkFilm.weight(colNode, comp);

				// The flux enters the bulk residual at every discrete point of the stencil, which for the
				// node local operator is this bulk point alone
				for (int k = 0; k < bulkFilm.stencilSize; ++k)
				{
					// The weight takes the place of the plain prefactor in the product, so that the node local
					// operator reproduces the unweighted term bit for bit
					const double weightedFlux = static_cast<double>(bulkWeight[k]) * surfToVol * filmDiff_comp * static_cast<double>(parTypeVolFrac[_parTypeIdx + nParType * colNode]);
					const int rowShift = bulkOffset ? bulkOffset[k] * bulkFilm.strideBulkPoint : 0;

					if (rowShift == 0)
					{
						// add Cl on Cl entries (added since already set in bulk jacobian)
						// row: already at bulk phase. already at current node and component.
						// col: already at bulk phase. already at current node and component.
						if (!crossDepsOnly)
							jacC[0] += weightedFlux;
						// add Cl on Cp entries
						// row: already at bulk phase. already at current node and component.
						// col: jump to particle phase
						jacC[jacP.row() - jacC.row()] = -weightedFlux;
					}
					else
					{
						linalg::BandedEigenSparseRowIterator jacCk(globalJac, jacC.row() + rowShift);

						if (!crossDepsOnly)
							jacCk[jacC.row() - jacCk.row()] += weightedFlux;
						jacCk[jacP.row() - jacCk.row()] = -weightedFlux;
					}
				}

				// add Cp on Cp entries
				// row: already at particle. already at current node and liquid state.
				// col: already at particle. already at current node and liquid state.
				if (!crossDepsOnly)
					jacP[0] = -jacPF_val / static_cast<double>(poreAccFactor[comp]) * filmDiff_comp;
				// add Cp on Cl entries
				// row: already at particle. already at current node and liquid state.
				// col: go to flux of current parType and adjust for offsetC. jump over previous colNodes and add component offset
				jacP[jacC.row() - jacP.row()] = jacPF_val / static_cast<double>(poreAccFactor[comp]) * filmDiff_comp;
			}

			if (crossDepAndEquilibriumReaction)
				cm.applyToMatrix(globalJac, _nComp, particleRowOffset, bulkRowOffset, bulkRowOffset + _nComp, _cMJacobianEntries.data(), _cMJacobianEntries.size());
		}

		return 1;
	}

	void HomogeneousParticle::bulkFilmTransferCoefficients(unsigned int secIdx, active const* const pointVelocity, const int nBulkPoints, active* filmDiffusion) const
	{
		// FILM_DIFFUSION_DEP is evaluated at the local velocity of each bulk point. Position is a
		// no-op for the only supported dependency (POWER_LAW), which only uses velocity.
		for (int colNode = 0; colNode < nBulkPoints; ++colNode)
			for (unsigned int comp = 0; comp < _nComp; ++comp)
				filmDiffusion[colNode * _nComp + comp] = modifiedFilmDiffusion(secIdx, comp, ColumnPosition{ 0.0, 0.0, 0.0 }, pointVelocity[colNode]);
	}

	bool HomogeneousParticle::setParameter(const ParameterId& pId, double value)
	{
		// A particle type independent ID is accepted whether these parameters are particle type dependent or not, and the
		// caller applies it to every particle type. Particle type specific IDs are found in the parameter map of the unit.
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_RADIUS"), true, _parRadius, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_POROSITY"), true, _parPorosity, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _nComp, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _nComp, _parTypeIdx, value, nullptr))
			return true;

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep && _filmDiffusionDep->hasParameter(pId))
		{
			_filmDiffusionDep->setParameter(pId, value);
			return true;
		}

		return false;
	}

	bool HomogeneousParticle::setParameter(const ParameterId& pId, int value)
	{
		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep && _filmDiffusionDep->hasParameter(pId))
		{
			_filmDiffusionDep->setParameter(pId, value);
			return true;
		}

		return false;
	}

	bool HomogeneousParticle::setParameter(const ParameterId& pId, bool value)
	{
		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep && _filmDiffusionDep->hasParameter(pId))
		{
			_filmDiffusionDep->setParameter(pId, value);
			return true;
		}

		return false;
	}

	bool HomogeneousParticle::setSensitiveParameterValue(const std::unordered_set<active*>& sensParams, const ParameterId& pId, double value)
	{
		// Particle type independent ID in both modes, see setParameter()
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_RADIUS"), true, _parRadius, _parTypeIdx, value, &sensParams))
			return true;

		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_POROSITY"), true, _parPorosity, _parTypeIdx, value, &sensParams))
			return true;

		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _nComp, _parTypeIdx, value, &sensParams))
			return true;

		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _nComp, _parTypeIdx, value, &sensParams))
			return true;

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep)
		{
			active* const param = _filmDiffusionDep->getParameter(pId);
			if (param) { param->setValue(value); return true; }
		}

		return false;
	}

	bool HomogeneousParticle::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
	{
		// Particle type independent ID in both modes, see setParameter()
		if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_RADIUS"), true, _parRadius, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_POROSITY"), true, _parPorosity, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _nComp, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _nComp, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep)
		{
			active* const param = _filmDiffusionDep->getParameter(pId);
			if (param)
			{
				LOG(Debug) << "Found parameter " << pId << " in film diffusion parameter dependence: Dir " << adDirection << " is set to " << adValue;
				param->setADValue(adDirection, adValue);
				return true;
			}
		}

		return false;
	}

	std::unordered_map<ParameterId, double> HomogeneousParticle::getAllParameterValues(std::unordered_map<ParameterId, double>& data) const
	{
		return data;
	}

	double HomogeneousParticle::getParameterDouble(const ParameterId& pId) const
	{
		return static_cast<double>(false);
	}

	bool HomogeneousParticle::hasParameter(const ParameterId& pId) const
	{
		return false;
	}

	void registerHomogeneousParticleModel(std::unordered_map<std::string, std::function<model::IParticleModel* ()>>& particles)
	{
		particles[HomogeneousParticle::identifier()] = []() { return new HomogeneousParticle(); };
	}

}  // namespace model

}  // namespace cadet
