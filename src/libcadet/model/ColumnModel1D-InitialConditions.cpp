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

#include "model/ColumnModel1D.hpp"
#include "model/BindingModel.hpp"
#include "linalg/Subset.hpp"
#include "ParamReaderHelper.hpp"
#include "AdUtils.hpp"
#include "model/parts/BindingCellKernel.hpp"
#include "SimulationTypes.hpp"
#include "SensParamUtil.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include "ParallelSupport.hpp"
#ifdef CADET_PARALLELIZE
	#include <tbb/parallel_for.h>
#endif

namespace cadet
{

namespace model
{

template <typename ConvDispOperator>
int ColumnModel1D<ConvDispOperator>::multiplexInitialConditions(const cadet::ParameterId& pId, unsigned int adDirection, double adValue)
{
	if (_singleBinding)
	{
		if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			_sensParams.insert(&_initCp[pId.component]);
			for (unsigned int t = 0; t < _disc.nParType; ++t)
				_initCp[t * _disc.nComp + pId.component].setADValue(adDirection, adValue);
		}
		else if (pId.name == hashString("INIT_CP"))
			return -1;

		if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			_sensParams.insert(&_initCs[_disc.nBoundBeforeType[0] + _disc.boundOffset[pId.component] + pId.boundState]);
			for (unsigned int t = 0; t < _disc.nParType; ++t)
				_initCs[_disc.nBoundBeforeType[t] + _disc.boundOffset[t * _disc.nComp + pId.component] + pId.boundState].setADValue(adDirection, adValue);
		}
		else if (pId.name == hashString("INIT_CS"))
			return -1;
	}
	else
	{
		if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			_sensParams.insert(&_initCp[pId.particleType * _disc.nComp + pId.component]);
			_initCp[pId.particleType * _disc.nComp + pId.component].setADValue(adDirection, adValue);
		}
		else if (pId.name == hashString("INIT_CP"))
			return -1;

		if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			_sensParams.insert(&_initCs[_disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState]);
			_initCs[_disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState].setADValue(adDirection, adValue);
		}
		else if (pId.name == hashString("INIT_CS"))
			return -1;
	}
	return 0;
}

template <typename ConvDispOperator>
int ColumnModel1D<ConvDispOperator>::multiplexInitialConditions(const cadet::ParameterId& pId, double val, bool checkSens)
{
	if (_singleBinding)
	{
		if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			if (checkSens && !contains(_sensParams, &_initCp[pId.component]))
				return -1;

			for (unsigned int t = 0; t < _disc.nParType; ++t)
				_initCp[t * _disc.nComp + pId.component].setValue(val);
		}
		else if (pId.name == hashString("INIT_CP"))
			return -1;

		if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			if (checkSens && !contains(_sensParams, &_initCs[_disc.nBoundBeforeType[0] + _disc.boundOffset[pId.component] + pId.boundState]))
				return -1;

			for (unsigned int t = 0; t < _disc.nParType; ++t)
				_initCs[_disc.nBoundBeforeType[t] + _disc.boundOffset[t * _disc.nComp + pId.component] + pId.boundState].setValue(val);
		}
		else if (pId.name == hashString("INIT_CS"))
			return -1;
	}
	else
	{
		if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			if (checkSens && !contains(_sensParams, &_initCp[pId.particleType * _disc.nComp + pId.component]))
				return -1;

			_initCp[pId.particleType * _disc.nComp + pId.component].setValue(val);
		}
		else if (pId.name == hashString("INIT_CP"))
			return -1;

		if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
		{
			if (checkSens && !contains(_sensParams, &_initCs[_disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState]))
				return -1;

			_initCs[_disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState].setValue(val);
		}
		else if (pId.name == hashString("INIT_CS"))
			return -1;
	}
	return 0;
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::applyInitialCondition(const SimulationState& simState) const
{
	Indexer idxr(_disc);

	// Check whether full state vector is available as initial condition
	if (!_initState.empty())
	{
		std::fill(simState.vecStateY, simState.vecStateY + idxr.offsetC(), 0.0);
		std::copy(_initState.data(), _initState.data() + numPureDofs(), simState.vecStateY + idxr.offsetC());

		if (!_initStateDot.empty())
		{
			std::fill(simState.vecStateYdot, simState.vecStateYdot + idxr.offsetC(), 0.0);
			std::copy(_initStateDot.data(), _initStateDot.data() + numPureDofs(), simState.vecStateYdot + idxr.offsetC());
		}
		else
			std::fill(simState.vecStateYdot, simState.vecStateYdot + numDofs(), 0.0);

		return;
	}

	double* const stateYbulk = simState.vecStateY + idxr.offsetC();

	// Loop over column nodes
	for (unsigned int point = 0; point < _disc.nPoints; ++point)
	{
		// Loop over components at node
		for (unsigned comp = 0; comp < _disc.nComp; ++comp)
			stateYbulk[point * idxr.strideColNode() + comp * idxr.strideColComp()] = static_cast<double>(_initC[comp]);
	}

	// Loop over particles
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		for (unsigned int point = 0; point < _disc.nPoints; ++point)
		{
			const unsigned int offset = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ point });

			// Loop over particle nodes
			for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
			{
				const unsigned int shellOffset = offset + shell * idxr.strideParNode(type);

				// Initialize c^p
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					simState.vecStateY[shellOffset + comp] = static_cast<double>(_initCp[comp + _disc.nComp * type]);

				// Initialize c^s
				active const* const iq = _initCs.data() + _disc.nBoundBeforeType[type];
				for (unsigned int bnd = 0; bnd < _disc.strideBound[type]; ++bnd)
					simState.vecStateY[shellOffset + idxr.strideParLiquid() + bnd] = static_cast<double>(iq[bnd]);
			}
		}
	}
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::readInitialCondition(IParameterProvider& paramProvider)
{
	_initState.clear();
	_initStateDot.clear();

	// Check if INIT_STATE is present
	if (paramProvider.exists("INIT_STATE"))
	{
		const std::vector<double> initState = paramProvider.getDoubleArray("INIT_STATE");
		_initState = std::vector<double>(initState.begin(), initState.begin() + numPureDofs());

		// Check if INIT_STATE contains the full state and its time derivative
		if (initState.size() >= 2 * numPureDofs())
			_initStateDot = std::vector<double>(initState.begin() + numPureDofs(), initState.begin() + 2 * numPureDofs());
		return;
	}

	const std::vector<double> initC = paramProvider.getDoubleArray("INIT_C");

	if (initC.size() < _disc.nComp)
		throw InvalidParameterException("INIT_C does not contain enough values for all components");

	checkNonNegativeField(initC, "INIT_C");

	ad::copyToAd(initC.data(), _initC.data(), _disc.nComp);

	// Check if INIT_CP is present, otherwise copy from INIT_C
	for (int parType = 0; parType < _disc.nParType; parType++)
	{
		paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType));

		if (paramProvider.exists("INIT_CP"))
		{
			const std::vector<double> initCp = paramProvider.getDoubleArray("INIT_CP");

			if (initCp.size() < _disc.nComp)
				throw InvalidParameterException("INIT_CP does not contain enough values for all components");

			checkNonNegativeField(initCp, "INIT_CP");

			ad::copyToAd(initCp.data(), _initCp.data() + parType * _disc.nComp, _disc.nComp);

			if (_singleBinding && parType > 0)
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					if (initCp.data()[comp] != (_initCp.data() + (parType - 1) * _disc.nComp)[comp])
						throw InvalidParameterException("Binding models were specified as particle type independent (see field BINDING_PARTYPE_DEPENDENT), but INIT_CP is different for particle type " + std::to_string(parType - 1) + " and " + std::to_string(parType));
				}
			}
		}
		else
		{
			ad::copyToAd(initC.data(), _initCp.data() + parType * _disc.nComp, _disc.nComp);
		}

		std::vector<double> initCs;
		if (paramProvider.exists("INIT_CS"))
			initCs = paramProvider.getDoubleArray("INIT_CS");

		if (initCs.empty() || (_disc.strideBound[parType] == 0))
		{
			paramProvider.popScope();
			continue;
		}

		if ((_disc.strideBound[parType] > 0) && (initCs.size() < _disc.strideBound[parType]))
			throw InvalidParameterException("INIT_CS does not contain enough values for all bound states");

		checkNonNegativeField(initCs, "INIT_CS");

		ad::copyToAd(initCs.data(), _initCs.data() + _disc.nBoundBeforeType[parType], _disc.strideBound[parType]);

		if (_singleBinding && parType > 0)
		{
			for (unsigned int bnd = 0; bnd < _disc.strideBound[parType]; ++bnd)
			{
				if (initCs.data()[bnd] != (_initCs.data() + _disc.nBoundBeforeType[parType - 1])[bnd])
					throw InvalidParameterException("Binding models were specified as particle type independent (see field BINDING_PARTYPE_DEPENDENT), but INIT_CS is different for particle type " + std::to_string(parType - 1) + " and " + std::to_string(parType));
			}
		}

		paramProvider.popScope();
	}
}

// Handles liquid equilibrium in the bulk phase.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialBulkLiquidEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	Indexer idxr(_disc);

	const auto& cm = _reaction.conservedMoieties("liquid");
	if (cm.isEnabled() && cm.numEquilibriumReactions() > 0)
	{
		const auto& L = cm.conservedMoietyMatrix();
		const unsigned int nMoieties = cm.numMoieties();
		const unsigned int nEq = cm.numEquilibriumReactions();
		const unsigned int probSize = _disc.nComp;

		if (nMoieties + nEq != probSize)
			throw InvalidParameterException("ColumnModel1D consistent initialization: Invalid equilibrium initialization size");

		linalg::DenseMatrix jacobianMatrix;
		jacobianMatrix.resize(probSize, probSize);

		for (unsigned int point = 0; point < _disc.nPoints; ++point)
		{
			LinearBufferAllocator tlmAlloc = threadLocalMem.get();
			double* const cLocal = vecStateY + idxr.offsetC() + point * idxr.strideColNode();
			const ColumnPosition colPos{ _convDispOp.relativeCoordinate(point), 0.0, 0.0 };

			BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
			double* const solution = static_cast<double*>(solutionBuffer);

			std::copy_n(cLocal, probSize, solution);

			BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(nMoieties);
			double* const conserved = static_cast<double*>(conservedBuffer);

			cm.applyToVector(conserved, cLocal, probSize);

			BufferedArray<double> baNonlinMem = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
			double* const nonlinMem = static_cast<double*>(baNonlinMem);

			std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc;
			jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
			{
				mat.setAll(0.0);
				// Upper part: Conserved moieties
				for (unsigned int m = 0; m < nMoieties; ++m)
				{
					for (unsigned int i = 0; i < probSize; ++i)
						mat.native(m, i) = L(m, i);
				}

				unsigned int eqIdx = 0;
				for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
				{
					if (!reaction)
						continue;

					reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize, x, eqIdx, nMoieties,
						mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
				}

				return eqIdx == nEq;
			};

			std::function<bool(double const* const x, double* const r)> resFunc;
			resFunc = [&](double const* const x, double* const r)
			{
				// Upper part: Conserved moieties
				cm.applyToVector(r, x, probSize);
				for (unsigned int m = 0; m < nMoieties; ++m)
					r[m] -= conserved[m];

				unsigned int eqIdx = 0;
				for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
				{
					if (!reaction)
						continue;
					reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, probSize, x, r + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
				}
				return eqIdx == nEq;
			};

			// Apply nonlinear solver
			const bool success = _nonlinearSolver->solve(
				resFunc, jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);

			// Composite solvers can report a failed intermediate method even if a
			// subsequent method has produced a valid final iterate.
			const bool validFinalIterate = success
				|| (resFunc(solution, nonlinMem) && (linalg::linfNorm(nonlinMem, probSize) <= errorTol));

			if (validFinalIterate)
				std::copy_n(solution, probSize, cLocal);
			else
				LOG(Error) << "Consistent liquid equilibrium initialization failed at axial point " << point;
		}
	}
}

// Handles particle liquid equilibrium without quasi-stationary binding.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleLiquidEquilibrium(const SimulationTime& simTime,
	double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	Indexer idxr(_disc);

	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		if (_binding[type]->hasQuasiStationaryReactions())
			continue;

		const ReactionSystem& reactionSystem = *_particles[type]->getReaction();
		const auto& particleCm = reactionSystem.conservedMoieties("liquid");
		if (!particleCm.isEnabled() || particleCm.numEquilibriumReactions() == 0)
			continue;

		const unsigned int nMoieties = particleCm.numMoieties();
		const unsigned int nEq = particleCm.numEquilibriumReactions();
		const unsigned int probSize = _disc.nComp;
		const double equilibriumTol = errorTol;

		if (nMoieties + nEq != probSize)
			throw InvalidParameterException("ColumnModel1D consistent initialization: Invalid particle equilibrium initialization size");

		linalg::DenseMatrix jacobianMatrix;
		jacobianMatrix.resize(probSize, probSize);

		for (unsigned int point = 0; point < _disc.nPoints; ++point)
		{
			const int particleOffset = idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{point});

			for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
			{
				LinearBufferAllocator tlmAlloc = threadLocalMem.get();
				double* const cLocal = vecStateY + particleOffset + shell * idxr.strideParNode(type);
				const ColumnPosition colPos{
					_convDispOp.relativeCoordinate(point), 0.0, _particles[type]->relativeCoordinate(shell)};

				BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
				double* const solution = static_cast<double*>(solutionBuffer);
				std::copy_n(cLocal, probSize, solution);

				BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(nMoieties);
				double* const conserved = static_cast<double*>(conservedBuffer);
				particleCm.applyToVector(conserved, cLocal, probSize);

				BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
				double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

				std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc;
				jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
				{
					mat.setAll(0.0);
					const auto& L = particleCm.conservedMoietyMatrix();
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
					{
						for (unsigned int comp = 0; comp < probSize; ++comp)
							mat.native(moiety, comp) = L(moiety, comp);
					}

					unsigned int eqIdx = 0;
					for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;

						reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize,
							x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
					}
					cadet_assert(eqIdx == reactionSystem.conservedMoieties("liquid").numEquilibriumReactions());
					return true;
				};

				std::function<bool(double const* const, double* const)> resFunc;
				resFunc = [&](double const* const x, double* const residual)
				{
					particleCm.applyToVector(residual, x, probSize);
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						residual[moiety] -= conserved[moiety];

					std::fill_n(residual + nMoieties, reactionSystem.conservedMoieties("liquid").numEquilibriumReactions(), 0.0);
					unsigned int eqIdx = 0;
					for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;

						reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, probSize,
							x, residual + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
					}
					cadet_assert(eqIdx == reactionSystem.conservedMoieties("liquid").numEquilibriumReactions());
					return true;
				};

				const bool success = _nonlinearSolver->solve( resFunc, jacFunc, equilibriumTol, solution, nonlinMem, jacobianMatrix, probSize);
				const bool finiteSolution = std::all_of(solution, solution + probSize, [](double const value) { return std::isfinite(value); });
				const bool validFinalIterate = finiteSolution && (success || (resFunc(solution, nonlinMem)
						&& std::all_of(nonlinMem, nonlinMem + probSize,
							[](double const value) { return std::isfinite(value); })
						&& (linalg::linfNorm(nonlinMem, probSize) <= errorTol)));

				if (validFinalIterate)
					std::copy_n(solution, probSize, cLocal);
				else
				{
					LOG(Error) << "Consistent particle liquid equilibrium initialization failed for particle type " << type << " at axial point " << point << " and shell " << shell;
				}
			}
		}
	}
}

// Handles quasi-stationary binding without particle liquid equilibrium.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem, unsigned int type)
{
	Indexer idxr(_disc);

	// Copy quasi-stationary binding mask to a local array that also includes the mobile phase
	std::vector<int> qsMask(_disc.nComp + _disc.strideBound[type], false);
	int const* const qsMaskSrc = _binding[type]->reactionQuasiStationarity();
	std::copy_n(qsMaskSrc, _disc.strideBound[type], qsMask.data() + _disc.nComp);

	// Activate mobile phase components that have at least one active bound state
	unsigned int bndStartIdx = 0;
	unsigned int numActiveComp = 0;
	for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
	{
		for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd)
		{
			if (qsMaskSrc[bndStartIdx + bnd])
			{
				++numActiveComp;
				qsMask[comp] = true;
				break;
			}
		}

		bndStartIdx += _disc.nBound[_disc.nComp * type + comp];
	}

	const linalg::ConstMaskArray mask{ qsMask.data(), static_cast<int>(_disc.nComp + _disc.strideBound[type]) };
	const int probSize = linalg::numMaskActive(mask);

#ifdef CADET_PARALLELIZE
	BENCH_SCOPE(_timerConsistentInitPar);
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t pblk)
#else
	for (unsigned int pblk = 0; pblk < _disc.nPoints; ++pblk)
#endif
	{
		LinearBufferAllocator tlmAlloc = threadLocalMem.get();

		// z coordinate (column length normed to 1) of current node - needed in externally dependent adsorption kinetic
		const double z = _convDispOp.relativeCoordinate(pblk);

		// Get workspace memory
		BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
		double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

		BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
		double* const solution = static_cast<double*>(solutionBuffer);

		BufferedArray<double> fullResidualBuffer = tlmAlloc.array<double>(mask.len);
		double* const fullResidual = static_cast<double*>(fullResidualBuffer);

		BufferedArray<double> fullXBuffer = tlmAlloc.array<double>(mask.len);
		double* const fullX = static_cast<double*>(fullXBuffer);

		BufferedArray<double> fullJacobianBuffer = tlmAlloc.array<double>(mask.len * mask.len);
		linalg::DenseMatrixView fullJacobianMatrix(static_cast<double*>(fullJacobianBuffer), nullptr, mask.len, mask.len);

		BufferedArray<double> conservedQuantsBuffer = tlmAlloc.array<double>(numActiveComp);
		double* const conservedQuants = static_cast<double*>(conservedQuantsBuffer);

		// The nonlinear solver factorizes this matrix, so it has to own its pivot array
		linalg::DenseMatrix jacobianMatrix;
		jacobianMatrix.resize(probSize, probSize);

		const parts::cell::CellParameters cellResParams = makeCellResidualParams(type, mask.mask + _disc.nComp);

		// AD directions of this particle type, see prepareADvectors()
		unsigned int parDirOffset = adJac.adDirOffset + bulkJacobianAdDirs();
		for (unsigned int t = 0; t < type; ++t)
			parDirOffset += idxr.strideParBlock(t);

		// This loop cannot be run in parallel without creating a Jacobian matrix for each thread which would increase memory usage
		const int localOffsetToParticle = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ static_cast<unsigned int>(pblk) });
		for (unsigned int node = 0; node < _disc.nParPoints[type]; ++node)
		{
			const int localOffsetInParticle = static_cast<int>(node) * idxr.strideParNode(type);

			// Get pointer to q variables in a shell of particle pblk
			double* const qShell = vecStateY + localOffsetToParticle + localOffsetInParticle + idxr.strideParLiquid();
			active* const localAdRes = adJac.adRes ? adJac.adRes + localOffsetToParticle + localOffsetInParticle : nullptr;
			active* const localAdY = adJac.adY ? adJac.adY + localOffsetToParticle + localOffsetInParticle : nullptr;

			// r (particle) coordinate of current node
			const double r = _particles[type]->relativeCoordinate(node);
			const ColumnPosition colPos{ z, 0.0, r };

			// Determine whether nonlinear solver is required
			if (!_binding[type]->preConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc))
				continue;

			// Extract initial values from current state
			linalg::selectVectorSubset(qShell - _disc.nComp, mask, solution);

			// Save values of conserved moieties
			const double epsQ = 1.0 - static_cast<double>(_particles[type]->getPorosity());
			linalg::conservedMoietiesFromPartitionedMask(mask, _disc.nBound + type * _disc.nComp, _disc.nComp, qShell - _disc.nComp, conservedQuants, static_cast<double>(_particles[type]->getPorosity()), epsQ);

			std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc;

			if (localAdY && localAdRes)
			{
				jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
				{
					// Copy over state vector to AD state vector (without changing directional values to keep seed vectors)
					// and initialize residuals with zero (also resetting directional values)
					ad::copyToAd(qShell - _disc.nComp, localAdY, mask.len);
					// @todo Check if this is necessary
					ad::resetAd(localAdRes, mask.len);

					// Prepare input vector by overwriting masked items
					linalg::applyVectorSubset(x, mask, localAdY);

					// Call residual function
					parts::cell::residualKernel<active, active, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>(
						simTime.t, simTime.secIdx, colPos, localAdY, nullptr, localAdRes, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
						);
// todo check Jacobian with AD
//#ifdef CADET_CHECK_ANALYTIC_JACOBIAN
//						std::copy_n(qShell - _disc.nComp, mask.len, fullX);
//						linalg::applyVectorSubset(x, mask, fullX);
//
//						// Compute analytic Jacobian
//						parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, true, true>(
//							simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
//							);
//
//						// Compare
//						const double diff = ad::compareDenseJacobianWithBandedAd(
//							localAdRes - localOffsetInParticle, localOffsetInParticle, adJac.adDirOffset, _jacP[type * _disc.nPoints].lowerBandwidth(),
//							_jacP[type * _disc.nPoints].lowerBandwidth(), _jacP[type * _disc.nPoints].upperBandwidth(), fullJacobianMatrix
//						);
//						LOG(Debug) << "MaxDiff: " << diff;
//#endif

					// Extract the dense cell Jacobian from the dedicated AD directions of this particle type
					for (int row = 0; row < mask.len; ++row)
					{
						for (int col = 0; col < mask.len; ++col)
							fullJacobianMatrix.native(row, col) = localAdRes[row].getADValue(parDirOffset + localOffsetInParticle + col);
					}

					// Extract Jacobian from full Jacobian
					mat.setAll(0.0);
					linalg::copyMatrixSubset(fullJacobianMatrix, mask, mask, mat);

					// Replace upper part with conservation relations
					mat.submatrixSetAll(0.0, 0, 0, numActiveComp, probSize);

					unsigned int bndIdx = _disc.nComp;
					unsigned int rIdx = 0;
					unsigned int bIdx = 0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						if (!mask.mask[comp])
						{
							bndIdx += _disc.nBound[_disc.nComp * type + comp];
							continue;
						}

						mat.native(rIdx, rIdx) = static_cast<double>(_particles[type]->getPorosity());

						for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++bndIdx)
						{
							if (mask.mask[bndIdx])
							{
								mat.native(rIdx, bIdx + numActiveComp) = epsQ;
								++bIdx;
							}
						}

						++rIdx;
					}

					return true;
				};
			}
			else
			{
				jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
				{
					// Prepare input vector by overwriting masked items
					std::copy_n(qShell - _disc.nComp, mask.len, fullX);
					linalg::applyVectorSubset(x, mask, fullX);

					// The residual kernel only adds to the Jacobian, so the scratch matrix has to be cleared
					fullJacobianMatrix.setAll(0.0);

					// Call residual function
					parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, true, true>(
						simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
						);

					// Extract Jacobian from full Jacobian
					mat.setAll(0.0);
					linalg::copyMatrixSubset(fullJacobianMatrix, mask, mask, mat);

					// Replace upper part with conservation relations
					mat.submatrixSetAll(0.0, 0, 0, numActiveComp, probSize);

					unsigned int bndIdx = _disc.nComp;
					unsigned int rIdx = 0;
					unsigned int bIdx = 0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						if (!mask.mask[comp])
						{
							bndIdx += _disc.nBound[_disc.nComp * type + comp];
							continue;
						}

						mat.native(rIdx, rIdx) = static_cast<double>(_particles[type]->getPorosity());

						for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++bndIdx)
						{
							if (mask.mask[bndIdx])
							{
								mat.native(rIdx, bIdx + numActiveComp) = epsQ;
								++bIdx;
							}
						}

						++rIdx;
					}

					return true;
				};
			}

			// Apply nonlinear solver
			_nonlinearSolver->solve(
				[&](double const* const x, double* const r)
				{
					// Prepare input vector by overwriting masked items
					std::copy_n(qShell - _disc.nComp, mask.len, fullX);
					linalg::applyVectorSubset(x, mask, fullX);

					// Call residual function
					parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>(
						simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
						);

					// Extract values from residual
					linalg::selectVectorSubset(fullResidual, mask, r);

					// Calculate residual of conserved moieties
					std::fill_n(r, numActiveComp, 0.0);
					unsigned int bndIdx = _disc.nComp;
					unsigned int rIdx = 0;
					unsigned int bIdx = 0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						if (!mask.mask[comp])
						{
							bndIdx += _disc.nBound[_disc.nComp * type + comp];
							continue;
						}

						r[rIdx] = static_cast<double>(_particles[type]->getPorosity()) * x[rIdx] - conservedQuants[rIdx];

						for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++bndIdx)
						{
							if (mask.mask[bndIdx])
							{
								r[rIdx] += epsQ * x[bIdx + numActiveComp];
								++bIdx;
							}
						}

						++rIdx;
					}

					return true;
				},
				jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);

			// Apply solution
			linalg::applyVectorSubset(solution, mask, qShell - idxr.strideParLiquid());

			// Refine / correct solution
			_binding[type]->postConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc);
		}

	} CADET_PARFOR_END;
}

// Handles the coupled particle liquid and quasi-stationary binding equilibrium.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleLiquidBindingEquilibrium( const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem, unsigned int type)
{
	Indexer idxr(_disc);
	const ReactionSystem& reactionSystem = *_particles[type]->getReaction();
	const auto& particleCm = reactionSystem.conservedMoieties("liquid");
	const unsigned int nMoieties = particleCm.numMoieties();
	const unsigned int nEq = particleCm.numEquilibriumReactions();
	const double equilibriumTol = errorTol;

	if (nMoieties + nEq != _disc.nComp)
		throw InvalidParameterException("ColumnModel1D consistent initialization: Invalid particle equilibrium initialization size");

	std::vector<int> qsMask(_disc.nComp + _disc.strideBound[type], false);
	int const* const qsMaskSrc = _binding[type]->reactionQuasiStationarity();
	std::fill_n(qsMask.data(), _disc.nComp, true);
	std::copy_n(qsMaskSrc, _disc.strideBound[type], qsMask.data() + _disc.nComp);

	const linalg::ConstMaskArray mask{ qsMask.data(), static_cast<int>(_disc.nComp + _disc.strideBound[type]) };
	const int probSize = linalg::numMaskActive(mask);

	#ifdef CADET_PARALLELIZE
		BENCH_SCOPE(_timerConsistentInitPar);
		tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t pblk)
	#else
	for (unsigned int pblk = 0; pblk < _disc.nPoints; ++pblk)
		#endif
	{
		LinearBufferAllocator tlmAlloc = threadLocalMem.get();

		linalg::DenseMatrixView fullJacobianMatrix(_globalJacDisc.valuePtr() + _globalJacDisc.outerIndexPtr()[idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ static_cast<unsigned int>(pblk) })], nullptr, mask.len, mask.len);

		const double z = _convDispOp.relativeCoordinate(pblk);

		BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
		double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

		BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
		double* const solution = static_cast<double*>(solutionBuffer);

		BufferedArray<double> fullResidualBuffer = tlmAlloc.array<double>(mask.len);
		double* const fullResidual = static_cast<double*>(fullResidualBuffer);

		BufferedArray<double> fullXBuffer = tlmAlloc.array<double>(mask.len);
		double* const fullX = static_cast<double*>(fullXBuffer);

		BufferedArray<double> jacobianMemBuffer = tlmAlloc.array<double>(probSize * probSize);
		double* const jacobianMem = static_cast<double*>(jacobianMemBuffer);

		BufferedArray<double> conservedQuantsBuffer = tlmAlloc.array<double>(nMoieties);
		double* const conservedQuants = static_cast<double*>(conservedQuantsBuffer);

		linalg::DenseMatrixView jacobianMatrix(jacobianMem, _globalJacDisc.outerIndexPtr(), probSize, probSize);
		const parts::cell::CellParameters cellResParams = makeCellResidualParams(type, mask.mask + _disc.nComp);
		const int localOffsetToParticle = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ static_cast<unsigned int>(pblk) });

		for (unsigned int node = 0; node < _disc.nParPoints[type]; ++node)
		{
			const int localOffsetInParticle = static_cast<int>(node) * idxr.strideParNode(type);
			double* const qShell = vecStateY + localOffsetToParticle + localOffsetInParticle + idxr.strideParLiquid();
			const ColumnPosition colPos{ z, 0.0, _particles[type]->relativeCoordinate(node) };

			_binding[type]->preConsistentInitialState(
				simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc);
			linalg::selectVectorSubset(qShell - _disc.nComp, mask, solution);

			const double epsP = static_cast<double>(_particles[type]->getPorosity());
			const double epsQ = 1.0 - epsP;
			double* const boundDelta = _initQsBoundDelta[type].data() + (pblk * _disc.nParPoints[type] + node) * _disc.nComp;
			unsigned int boundIdx = 0;
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const double invBetaP = epsQ
					/ (static_cast<double>(_particles[type]->getPoreAccessFactor()[comp]) * epsP);
				fullResidual[comp] = (qShell - _disc.nComp)[comp];
				boundDelta[comp] = 0.0;
				for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++boundIdx)
				{
					if (qsMaskSrc[boundIdx])
					{
						fullResidual[comp] += invBetaP * qShell[boundIdx];
						boundDelta[comp] += qShell[boundIdx];
					}
				}
			}
			particleCm.applyToVector(conservedQuants, fullResidual, _disc.nComp);

			std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc;
			jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
			{
				std::copy_n(qShell - _disc.nComp, mask.len, fullX);
				linalg::applyVectorSubset(x, mask, fullX);

				fullJacobianMatrix.setAll(0.0);
				parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, true, true>(simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc);

				mat.setAll(0.0);
				linalg::copyMatrixSubset(fullJacobianMatrix, mask, mask, mat);
				mat.submatrixSetAll(0.0, 0, 0, _disc.nComp, probSize);

				const auto& L = particleCm.conservedMoietyMatrix();
				unsigned int selectedBoundCol = _disc.nComp;
				unsigned int localBoundIdx = 0;
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						mat.native(moiety, comp) = L(moiety, comp);
					const double invBetaP = epsQ
						/ (static_cast<double>(_particles[type]->getPoreAccessFactor()[comp]) * epsP);
					for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++localBoundIdx)
					{
						if (!qsMaskSrc[localBoundIdx])
							continue;

						for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
							mat.native(moiety, selectedBoundCol) = L(moiety, comp) * invBetaP;
						++selectedBoundCol;
					}
				}

				unsigned int eqIdx = 0;
				for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
				{
					if (!reaction)
						continue;

					reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp,
						x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
				}
				cadet_assert(eqIdx == reactionSystem.conservedMoieties("liquid").numEquilibriumReactions());
				return true;
			};

			_nonlinearSolver->solve(
				[&](double const* const x, double* const residual)
				{
					std::copy_n(qShell - _disc.nComp, mask.len, fullX);
					linalg::applyVectorSubset(x, mask, fullX);

					parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>( simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc);
					linalg::selectVectorSubset(fullResidual, mask, residual);

					unsigned int selectedBoundIdx = _disc.nComp;
					unsigned int localBoundIdx = 0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						const double invBetaP = epsQ / (static_cast<double>(_particles[type]->getPoreAccessFactor()[comp]) * epsP);
						double componentTotal = x[comp];
						for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++localBoundIdx)
						{
							if (qsMaskSrc[localBoundIdx])
								componentTotal += invBetaP * x[selectedBoundIdx++];
						}
						fullResidual[comp] = componentTotal;
					}

					particleCm.applyToVector(residual, fullResidual, _disc.nComp);
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						residual[moiety] -= conservedQuants[moiety];

					std::fill_n(residual + nMoieties, reactionSystem.conservedMoieties("liquid").numEquilibriumReactions(), 0.0);
					unsigned int eqIdx = 0;
					for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;

						reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, _disc.nComp,
							x, residual + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
					}
					cadet_assert(eqIdx == reactionSystem.conservedMoieties("liquid").numEquilibriumReactions());
					return true;
				},
				jacFunc, equilibriumTol, solution, nonlinMem, jacobianMatrix, probSize);

			linalg::applyVectorSubset(solution, mask, qShell - idxr.strideParLiquid());
			_binding[type]->postConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc);

			// Retain the change in bound totals for parameter derivatives of the conservation equations.
			boundIdx = 0;
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * type + comp]; ++bnd, ++boundIdx)
				{
					if (qsMaskSrc[boundIdx])
						boundDelta[comp] -= qShell[boundIdx];
				}
			}
		}

		const bool hasBulkReaction = _reaction.hasReactions();
		setJacobianPattern(_globalJacDisc, _disc.curSection, hasBulkReaction);
	} CADET_PARFOR_END;
}

/**
 * @brief Computes consistent initial values (state variables without their time derivatives)
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
 *                 No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{y}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the state vector @f$ y @f$ is fixed). The resulting system
 *                 has a similar structure as the system Jacobian.
 *                 @f[ \begin{align}
 *                  \left[\begin{array}{c|ccc|c}
 *                     \dot{J}_0  &         &        &           &   \\
 *                     \hline
 *                                & \dot{J}_1     &        &           &   \\
 *                                &         & \ddots &           &   \\
 *                                &         &        & \dot{J}_{N_z}   &   \\
 *                     \hline
 *                        J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
 *                  \end{array}\right],
 *                 \end{align} @f]
 *                 where @f$ \dot{J}_i @f$ denotes the Jacobian with respect to @f$ \dot{y}@f$. Note that the
 *                 @f$ J_{i,f} @f$ matrices in the right column are missing.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for differential equations and 0 for algebraic equations
 *     (@f$ -\frac{\partial F}{\partial t}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the diagonal blocks are solved in parallel.</li>
 *          </ol>
 *     This function performs step 1. See consistentInitialTimeDerivative() for step 2.
 *
 * 	   This function is to be used with consistentInitialTimeDerivative(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in,out] vecStateY State vector with initial values that are to be updated for consistency
 * @param [in,out] adJac Jacobian information for AD (AD vectors for residual and state, direction offset)
 * @param [in] errorTol Error tolerance for algebraic equations
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	consistentInitialBulkLiquidEquilibrium(simTime, vecStateY, errorTol, threadLocalMem);

	consistentInitialParticleLiquidEquilibrium(simTime, vecStateY, errorTol, threadLocalMem);

	// Initialize quasi-stationary binding states with or without particle liquid equilibrium
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		if (!_binding[type]->hasQuasiStationaryReactions())
			continue;

		const auto& particleCm = _particles[type]->getReaction()->conservedMoieties("liquid");
		const bool hasParticleEquilibrium = particleCm.isEnabled() && (particleCm.numEquilibriumReactions() > 0);

		if (hasParticleEquilibrium)
		{
			consistentInitialParticleLiquidBindingEquilibrium(simTime, vecStateY, errorTol, threadLocalMem, type);
		}
		else
		{
			consistentInitialBindingEquilibrium( simTime, vecStateY, adJac, errorTol, threadLocalMem, type);
		}
	}

	// The binding equilibrium above writes plain values into the AD state vector, which resets the
	// seed vectors (see sfad::Fwd::operator=), so they have to be restored for the next AD evaluation
	if (adJac.adY)
		prepareADvectors(adJac);
}

// Handles the bulk time derivative with and without liquid equilibrium reactions.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialBulkTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem)
{
	Indexer idxr(_disc);

	const auto& cm = _reaction.conservedMoieties("liquid");
	if (cm.isEnabled() && cm.numEquilibriumReactions() > 0)
	{
		const auto& L = cm.conservedMoietyMatrix();
		const unsigned int nMoieties = cm.numMoieties();
		const unsigned int nEq = cm.numEquilibriumReactions();

		LinearBufferAllocator tlmAlloc = threadLocalMem.get();

		for (unsigned int point = 0; point < _disc.nPoints; ++point)
		{
			const int pointOffset = idxr.offsetC() + point * idxr.strideColNode();

			double const* const cLocal = vecStateY + pointOffset;
			double* const cDotLocal = vecStateYdot + pointOffset;

			const ColumnPosition colPos{ _convDispOp.relativeCoordinate(point), 0.0, 0.0 };

			// Differential rows: dF / dyDot = L
			for (unsigned int m = 0; m < nMoieties; ++m)
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					_globalJacDisc.coeffRef(pointOffset + m, pointOffset + comp) = L(m, comp);
			}

			// Algebraic rows: dg_eq / dc * cDot = -dg_eq / dt
			linalg::BandedEigenSparseRowIterator eqJac(_globalJacDisc, pointOffset + nMoieties);
			unsigned int eqIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (!reaction)
					continue;

				reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp, cLocal, eqIdx, nMoieties,
					eqJac, tlmAlloc.manageRemainingMemory());
			}

			cadet_assert(eqIdx == nEq);
			// Explicitly time-dependent equilibrium equations are not supported yet
			std::fill_n(cDotLocal + nMoieties, nEq, 0.0);
		}
	}
	else
	{
		// Bulk column block: dc/dt = rhs = residual(with dc/dt=nullptr)
		linalg::BandedEigenSparseRowIterator jacBlk(_globalJacDisc, idxr.offsetC());
		for (unsigned int blk = 0; blk < _disc.nPoints * _disc.nComp; ++blk, ++jacBlk)
			jacBlk[0] = 1.0;
	}
}

// Assembles the standard time derivative rows of a particle block.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleTimeDerivative(unsigned int type, unsigned int par)
{
	Indexer idxr(_disc);
	linalg::BandedEigenSparseRowIterator jacPar(_globalJacDisc, idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ par }));

	for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
		addTimeDerivativeToJacobianParticleShell(jacPar, idxr, 1.0, type);
}

// Assembles the liquid equilibrium time derivative rows of a particle block.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleLiquidEquilibriumTimeDerivative(
	const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot,
	util::ThreadLocalStorage& threadLocalMem, unsigned int type, unsigned int par)
{
	Indexer idxr(_disc);
	const ReactionSystem& reactionSystem = *_particles[type]->getReaction();
	const auto& particleCm = reactionSystem.conservedMoieties("liquid");
	const unsigned int nMoieties = particleCm.numMoieties();
	const unsigned int nEq = particleCm.numEquilibriumReactions();
	const double z = _convDispOp.relativeCoordinate(par);
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	linalg::BandedEigenSparseRowIterator jacPar(_globalJacDisc, idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ par }));

	for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
	{
		const int shellOffset = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ par })
			+ static_cast<int>(shell) * idxr.strideParNode(type);

		parts::cell::addConservedMoietyTimeDerivativeToJacobianParticleShell(jacPar, 1.0, static_cast<double>(_particles[type]->getPorosity()), _disc.nComp,
			_disc.nBound + _disc.nComp * type, _particles[type]->getPoreAccessFactor(), _disc.strideBound[type], _disc.boundOffset + _disc.nComp * type,
			_binding[type]->reactionQuasiStationarity(), particleCm.conservedMoietyMatrix(), nMoieties);

		double const* const cLocal = vecStateY + shellOffset;
		double* const cDotLocal = vecStateYdot + shellOffset;
		const ColumnPosition colPos{ z, 0.0, _particles[type]->relativeCoordinate(shell) };

		linalg::BandedEigenSparseRowIterator eqJac(_globalJacDisc, shellOffset + nMoieties);
		unsigned int eqIdx = 0;
		for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
		{
			if (!reaction)
				continue;

			reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp,
				cLocal, eqIdx, nMoieties, eqJac, tlmAlloc.manageRemainingMemory());
		}

		cadet_assert(eqIdx == nEq);
		// Explicitly time-dependent equilibrium equations are not supported yet.
		std::fill_n(cDotLocal + nMoieties, nEq, 0.0);
	}
}

// Replaces quasi-stationary binding rows by their time-differentiated equations.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::addInitialBindingTimeDerivativeEquilibriumRows(
	const SimulationTime& simTime, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem,
	unsigned int type, unsigned int par)
{
	Indexer idxr(_disc);
	const double z = _convDispOp.relativeCoordinate(par);
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	double* const dFluxDt = _tempState + idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ par });

	for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
	{
		const int shellOffset = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ par }) + static_cast<int>(shell) * idxr.strideParNode(type);
		linalg::BandedEigenSparseRowIterator jacSolidOrig( _globalJac, shellOffset + idxr.strideParLiquid());
		linalg::BandedEigenSparseRowIterator jacSolid(_globalJacDisc, shellOffset + idxr.strideParLiquid());

		int const* const mask = _binding[type]->reactionQuasiStationarity();
		double* const qShellDot = vecStateYdot + shellOffset + idxr.strideParLiquid();

		std::fill_n(dFluxDt, _disc.strideBound[type], 0.0);
		if (_binding[type]->dependsOnTime())
		{
			const double r = _particles[type]->relativeCoordinate(shell);
			_binding[type]->timeDerivativeQuasiStationaryFluxes(simTime.t, simTime.secIdx, ColumnPosition{ z, 0.0, r }, qShellDot - _disc.nComp, qShellDot, dFluxDt, tlmAlloc);
		}

		for (int bound = 0; bound < idxr.strideParBound(type); ++bound, ++jacSolid, ++jacSolidOrig)
		{
			if (!mask[bound])
				continue;

			jacSolid.copyRowFrom(jacSolidOrig);
			qShellDot[bound] = -dFluxDt[bound];
		}
	}
}

// Handles a particle block with quasi-stationary binding but without liquid equilibrium.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialBindingTimeDerivative(const SimulationTime& simTime, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem, unsigned int type, unsigned int par)
{
	consistentInitialParticleTimeDerivative(type, par);
	addInitialBindingTimeDerivativeEquilibriumRows(simTime, vecStateYdot, threadLocalMem, type, par);
}

// Handles the coupled particle liquid and quasi-stationary binding equilibrium time derivative.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleLiquidBindingEquilibriumTimeDerivative( const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem, unsigned int type, unsigned int par)
{
	consistentInitialParticleLiquidEquilibriumTimeDerivative(simTime, vecStateY, vecStateYdot, threadLocalMem, type, par);
	addInitialBindingTimeDerivativeEquilibriumRows(simTime, vecStateYdot, threadLocalMem, type, par);
}

/**
 * @brief Computes consistent initial time derivatives
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
 *                 No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{y}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the state vector @f$ y @f$ is fixed). The resulting system
 *                 has a similar structure as the system Jacobian.
 *                 @f[ \begin{align}
 *                  \left[\begin{array}{c|ccc|c}
 *                     \dot{J}_0  &         &        &           &   \\
 *                     \hline
 *                                & \dot{J}_1     &        &           &   \\
 *                                &         & \ddots &           &   \\
 *                                &         &        & \dot{J}_{N_z}   &   \\
 *                     \hline
 *                        J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
 *                  \end{array}\right],
 *                 \end{align} @f]
 *                 where @f$ \dot{J}_i @f$ denotes the Jacobian with respect to @f$ \dot{y}@f$. Note that the
 *                 @f$ J_{i,f} @f$ matrices in the right column are missing.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for differential equations and 0 for algebraic equations
 *     (@f$ -\frac{\partial F}{\partial t}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the diagonal blocks are solved in parallel.
 *     No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG)</li>
 *          </ol>
 *     This function performs step 2. See consistentInitialState() for step 1.
 *
 * 	   This function is to be used with consistentInitialState(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] vecStateY Consistently initialized state vector
 * @param [in,out] vecStateYdot On entry, residual without taking time derivatives into account. On exit, consistent state time derivatives.
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// Step 2: Compute the correct time derivative of the state vector

	// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

	// Rows are copied from the system Jacobian below, which requires both matrices to have the same
	// sparsity pattern. An AD Jacobian may have added entries to it, so take the pattern over here.
	_globalJacDisc = _globalJac;

	double* entries = _globalJacDisc.valuePtr();
	for (unsigned int entry = 0; entry < _globalJacDisc.nonZeros(); entry++)
		entries[entry] = 0.0;

	Eigen::Map<VectorXd> yDot(vecStateYdot, numDofs());

	// Note that the residual has not been negated, yet. We will do that now.
	for (unsigned int i = 0; i < numDofs(); ++i)
		vecStateYdot[i] = -vecStateYdot[i];

	consistentInitialBulkTimeDerivative(simTime, vecStateY, vecStateYdot, threadLocalMem);

	// Process the particle blocks
#ifdef CADET_PARALLELIZE
	BENCH_START(_timerConsistentInitPar);
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints * _disc.nParType), [&](std::size_t pblk)
#else
	for (unsigned int pblk = 0; pblk < _disc.nPoints * _disc.nParType; ++pblk)
#endif
	{
		const unsigned int type = pblk / _disc.nPoints;
		const unsigned int par = pblk % _disc.nPoints;
		const ReactionSystem& reactionSystem = *_particles[type]->getReaction();
		const auto& particleCm = reactionSystem.conservedMoieties("liquid");
		const bool hasParticleEquilibrium = particleCm.isEnabled() && (particleCm.numEquilibriumReactions() > 0);
		const bool hasBindingEquilibrium = _binding[type]->hasQuasiStationaryReactions();

		if (hasParticleEquilibrium && hasBindingEquilibrium)
		{
			consistentInitialParticleLiquidBindingEquilibriumTimeDerivative(simTime, vecStateY, vecStateYdot, threadLocalMem, type, par);
		}
		else if (hasParticleEquilibrium)
			consistentInitialParticleLiquidEquilibriumTimeDerivative(simTime, vecStateY, vecStateYdot, threadLocalMem, type, par);
		else if (hasBindingEquilibrium)
			consistentInitialBindingTimeDerivative(simTime, vecStateYdot, threadLocalMem, type, par);
		else
			consistentInitialParticleTimeDerivative(type, par);
	} CADET_PARFOR_END;

#ifdef CADET_PARALLELIZE
	BENCH_STOP(_timerConsistentInitPar);
#endif

	// Factorize
	_linearSolver->factorize(_globalJacDisc, idxr.offsetC(), numPureDofs());
	if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
	{
		LOG(Error) << "Factorize() failed";
	}

	// Solve
	_linearSolver->solve(yDot.data() + idxr.offsetC(), numPureDofs());
	if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
	{
		LOG(Error) << "Solve() failed";
	}

}


/**
 * @brief Computes approximately / partially consistent initial values (state variables without their time derivatives)
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          This function performs a relaxed consistent initialization: Only parts of the vectors are updated
 *          and, hence, consistency is not guaranteed. Since there is less work to do, it is probably faster than
 *          the standard process represented by consistentInitialState().
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 in the column
 *                 bulk and flux blocks. The resulting equations are stated below:
 *                 @f[ \begin{align}
 *                  \left[\begin{array}{c|ccc|c}
 *                     \dot{J}_0  &         &        &           &   \\
 *                     \hline
 *                        J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
 *                  \end{array}\right],
 *                 \end{align} @f]
 *                 where @f$ \dot{J}_0 @f$ denotes the bulk block Jacobian with respect to @f$ \dot{y}@f$.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for the bulk block and 0 for the flux block.
 *
 *     The linear system is solved by backsubstitution. First, the bulk block is solved.
 *     No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *          </ol>
 *     This function performs step 1. See leanConsistentInitialTimeDerivative() for step 2.
 *
 * 	   This function is to be used with leanConsistentInitialTimeDerivative(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in,out] vecStateY State vector with initial values that are to be updated for consistency
 * @param [in,out] adJac Jacobian information for AD (AD vectors for residual and state, direction offset)
 * @param [in] errorTol Error tolerance for algebraic equations
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::leanConsistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	// Step 1 below omits consistentInitialBulkLiquidEquilibrium(), so the bulk liquid equilibrium
	// equations are left unsolved. They are algebraic and hold no time derivative that
	// leanConsistentInitialTimeDerivative() could use to absorb the resulting residual, so it
	// remains in the initial state instead of being repaired in step 2.
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel1D lean consistent initialization: reactions in rapid equilibrium are not supported yet");

	for (int parType = 0; parType < _disc.nParType; parType++)
		_particles[parType]->leanConsistentInitialStateValidity();

	// Step 1: Solve algebraic equations

	// Step 1a: Compute quasi-stationary binding model state
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		if (!_binding[type]->hasQuasiStationaryReactions())
			continue;

		leanConsistentInitialBindingEquilibrium(simTime, vecStateY, threadLocalMem, type);
	}
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::leanConsistentInitialBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, util::ThreadLocalStorage& threadLocalMem, unsigned int type)
{
	Indexer idxr(_disc);

#ifdef CADET_PARALLELIZE
	BENCH_SCOPE(_timerConsistentInitPar);
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t pblk)
#else
	for (unsigned int pblk = 0; pblk < _disc.nPoints; ++pblk)
#endif
	{
		LinearBufferAllocator tlmAlloc = threadLocalMem.get();

		// z coordinate (column length normed to 1) of current node - needed in externally dependent adsorption kinetic
		const double z = _convDispOp.relativeCoordinate(pblk);

		const int localOffsetToParticle = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ static_cast<unsigned int>(pblk) });
		for (std::size_t shell = 0; shell < static_cast<std::size_t>(_disc.nParPoints[type]); ++shell)
		{
			// Get pointer to q variables in a shell of particle pblk
			const int localOffsetInParticle = static_cast<int>(shell) * idxr.strideParNode(type) + idxr.strideParLiquid();
			double* const qShell = vecStateY + localOffsetToParticle + localOffsetInParticle;
			// r (particle) coordinate of current node
			const double r = _particles[type]->relativeCoordinate(shell);
			const ColumnPosition colPos{ z, 0.0, r};

			// Perform consistent initialization that does not require a full fledged nonlinear solver (that may fail or damage the current state vector)
			if (!_binding[type]->preConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc))
				continue;
		}
	} CADET_PARFOR_END;
}

/**
 * @brief Computes approximately / partially consistent initial time derivatives
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          This function performs a relaxed consistent initialization: Only parts of the vectors are updated
 *          and, hence, consistency is not guaranteed. Since there is less work to do, it is probably faster than
 *          the standard process represented by consistentInitialTimeDerivative().
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG)</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 in the column
 *                 bulk and flux blocks. The resulting equations are stated below:
 *                 @f[ \begin{align}
 *                  \left[\begin{array}{c|ccc|c}
 *                     \dot{J}_0  &         &        &           &   \\
 *                     \hline
 *                        J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
 *                  \end{array}\right],
 *                 \end{align} @f]
 *                 where @f$ \dot{J}_0 @f$ denotes the bulk block Jacobian with respect to @f$ \dot{y}@f$.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for the bulk block and 0 for the flux block.
 *
 *     The linear system is solved by backsubstitution. First, the bulk block is solved.
 *     No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG)</li>
 *          </ol>
 *     This function performs step 2. See leanConsistentInitialState() for step 1.
 *
 * 	   This function is to be used with leanConsistentInitialState(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] t Current time point
 * @param [in] vecStateY (Lean) consistently initialized state vector
 * @param [in,out] vecStateYdot On entry, inconsistent state time derivatives. On exit, partially consistent state time derivatives.
 * @param [in] res On entry, residual without taking time derivatives into account. The data is overwritten during execution of the function.
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::leanConsistentInitialTimeDerivative(double t, double const* const vecStateY, double* const vecStateYdot, double* const res, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	// solveBulkTimeDerivativeSystem() below adds the identity to every bulk liquid row, i.e. it
	// assumes that all of them are differential. With reactions in rapid equilibrium the bulk rows
	// hold the conserved moiety combinations (dF / dyDot = L) and the algebraic equilibrium
	// equations instead, so it does not apply to the equations actually solved.
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel1D lean consistent initialization: reactions in rapid equilibrium are not supported yet");

	for (int parType = 0; parType < _disc.nParType; parType++)
		_particles[parType]->leanConsistentInitialTimeDerivativeValidity();

	leanConsistentInitialBulkTimeDerivative(t, vecStateYdot, res);
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::leanConsistentInitialBulkTimeDerivative(double t, double* const vecStateYdot, double* const res)
{
	Indexer idxr(_disc);

	// Step 2: Compute the correct time derivative of the state vector

	// Step 2a: Assemble, factorize, and solve column bulk block of linear system

	// Note that the residual is not negated as required at this point. We will fix that later.

	double* const resSlice = res + idxr.offsetC();

	// Handle bulk block
	solveBulkTimeDerivativeSystem(SimulationTime{ t, 0u }, resSlice);

	// Note that we have solved with the *positive* residual as right hand side
	// instead of the *negative* one. Fortunately, we are dealing with linear systems,
	// which means that we can just negate the solution.
	double* const yDotSlice = vecStateYdot + idxr.offsetC();
	for (unsigned int i = 0; i < _disc.nPoints * _disc.nComp; ++i)
		yDotSlice[i] = -resSlice[i];
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::initializeSensitivityStates(const std::vector<double*>& vecSensY) const
{
	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		initializeSensitivityBulkStates(vecSensY[param], param);

		// Loop over particles
		for (unsigned int type = 0; type < _disc.nParType; ++type)
			initializeSensitivityParticleStates(vecSensY[param], param, type);
	}
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::initializeSensitivityBulkStates(double* const sensY, std::size_t param) const
{
	Indexer idxr(_disc);
	double* const stateYbulk = sensY + idxr.offsetC();

	// Loop over column cells
	for (unsigned int point = 0; point < _disc.nPoints; ++point)
	{
		// Loop over components in cell
		for (unsigned comp = 0; comp < _disc.nComp; ++comp)
			stateYbulk[point * idxr.strideColNode() + comp * idxr.strideColComp()] = _initC[comp].getADValue(param);
	}
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::initializeSensitivityParticleStates(double* const sensY, std::size_t param, unsigned int type) const
{
	Indexer idxr(_disc);

	for (unsigned int point = 0; point < _disc.nPoints; ++point)
	{
		const unsigned int offset = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ point });

		// Loop over particle cells
		for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
		{
			const unsigned int shellOffset = offset + shell * idxr.strideParNode(type);
			double* const stateYparticle = sensY + shellOffset;
			double* const stateYparticleSolid = stateYparticle + idxr.strideParLiquid();

			// Initialize c^p
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				stateYparticle[comp] = _initCp[comp + type * _disc.nComp].getADValue(param);

			// Initialize c^s
			for (unsigned int bnd = 0; bnd < _disc.strideBound[type]; ++bnd)
				stateYparticleSolid[bnd] = _initCs[bnd + _disc.nBoundBeforeType[type]].getADValue(param);
		}
	}
}

// Projects bulk initial sensitivities onto the liquid-equilibrium manifold while preserving conserved moieties.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialBulkLiquidEquilibriumSensitivity(const SimulationTime& simTime,
	double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param,
	util::ThreadLocalStorage& threadLocalMem)
{
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.isEnabled() || (cm.numEquilibriumReactions() == 0))
		return;

	Indexer idxr(_disc);
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int probSize = _disc.nComp;
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	BufferedArray<double> matrixBuffer = tlmAlloc.array<double>(probSize * probSize);
	BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<lapackInt_t> pivotBuffer = tlmAlloc.array<lapackInt_t>(probSize);
	double* const rhs = static_cast<double*>(rhsBuffer);
	double* const scaleFactors = static_cast<double*>(scaleBuffer);
	linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(matrixBuffer),
		static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);

	for (unsigned int point = 0; point < _disc.nPoints; ++point)
	{
		const int pointOffset = idxr.offsetC() + point * idxr.strideColNode();
		const ColumnPosition colPos{_convDispOp.relativeCoordinate(point), 0.0, 0.0};
		jacobianMatrix.setAll(0.0);
		for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
		{
			for (unsigned int comp = 0; comp < probSize; ++comp)
				jacobianMatrix.native(moiety, comp) = cm.conservedMoietyMatrix()(moiety, comp);
		}
		unsigned int eqIdx = 0;
		for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
		{
			if (!reaction)
				continue;

			reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize,
				vecStateY + pointOffset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
		}
		cadet_assert(eqIdx == _reaction.conservedMoieties("liquid").numEquilibriumReactions());

		cm.applyToVector(rhs, vecSensY + pointOffset, probSize);
		for (unsigned int reaction = 0; reaction < cm.numEquilibriumReactions(); ++reaction)
			rhs[nMoieties + reaction] = -adRes[pointOffset + nMoieties + reaction].getADValue(param);

		jacobianMatrix.rowScaleFactors(scaleFactors);
		jacobianMatrix.scaleRows(scaleFactors);
		jacobianMatrix.factorize();
		jacobianMatrix.solve(scaleFactors, rhs);
		std::copy_n(rhs, probSize, vecSensY + pointOffset);
	}
}

// Projects particle-liquid initial sensitivities without quasi-stationary binding.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleLiquidEquilibriumSensitivity(const SimulationTime& simTime,
	double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param,
	util::ThreadLocalStorage& threadLocalMem, unsigned int type)
{
	const ReactionSystem& reactionSystem = *_particles[type]->getReaction();
	const auto& cm = reactionSystem.conservedMoieties("liquid");
	if (!cm.isEnabled() || (cm.numEquilibriumReactions() == 0))
		return;

	Indexer idxr(_disc);
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int probSize = _disc.nComp;
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	BufferedArray<double> matrixBuffer = tlmAlloc.array<double>(probSize * probSize);
	BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<lapackInt_t> pivotBuffer = tlmAlloc.array<lapackInt_t>(probSize);
	double* const rhs = static_cast<double*>(rhsBuffer);
	double* const scaleFactors = static_cast<double*>(scaleBuffer);
	linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(matrixBuffer),
		static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);

	for (unsigned int point = 0; point < _disc.nPoints; ++point)
	{
		const int particleOffset = idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{point});
		for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
		{
			const int shellOffset = particleOffset + shell * idxr.strideParNode(type);
			const ColumnPosition colPos{_convDispOp.relativeCoordinate(point), 0.0,
				_particles[type]->relativeCoordinate(shell)};
			jacobianMatrix.setAll(0.0);
			for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
			{
				for (unsigned int comp = 0; comp < probSize; ++comp)
					jacobianMatrix.native(moiety, comp) = cm.conservedMoietyMatrix()(moiety, comp);
			}
			unsigned int eqIdx = 0;
			for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
			{
				if (!reaction)
					continue;

				reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize,
					vecStateY + shellOffset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
			}
			cadet_assert(eqIdx == reactionSystem.conservedMoieties("liquid").numEquilibriumReactions());

			cm.applyToVector(rhs, vecSensY + shellOffset, probSize);
			for (unsigned int reaction = 0; reaction < cm.numEquilibriumReactions(); ++reaction)
				rhs[nMoieties + reaction] = -adRes[shellOffset + nMoieties + reaction].getADValue(param);

			jacobianMatrix.rowScaleFactors(scaleFactors);
			jacobianMatrix.scaleRows(scaleFactors);
			jacobianMatrix.factorize();
			jacobianMatrix.solve(scaleFactors, rhs);
			std::copy_n(rhs, probSize, vecSensY + shellOffset);
		}
	}
}

// Projects coupled particle-liquid and quasi-stationary binding sensitivities.
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialParticleLiquidBindingEquilibriumSensitivity(const SimulationTime& simTime,
	double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param,
	util::ThreadLocalStorage& threadLocalMem, unsigned int type)
{
	Indexer idxr(_disc);
	const ReactionSystem& reactionSystem = *_particles[type]->getReaction();
	const auto& cm = reactionSystem.conservedMoieties("liquid");
	const unsigned int nMoieties = cm.numMoieties();
	int const* const qsMask = _binding[type]->reactionQuasiStationarity();
	std::vector<int> selectedMask(_disc.nComp + _disc.strideBound[type], true);
	std::copy_n(qsMask, _disc.strideBound[type], selectedMask.data() + _disc.nComp);
	const linalg::ConstMaskArray mask{selectedMask.data(), static_cast<int>(selectedMask.size())};
	const int probSize = linalg::numMaskActive(mask);

	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	BufferedArray<double> matrixBuffer = tlmAlloc.array<double>(probSize * probSize);
	BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<double> componentTotalBuffer = tlmAlloc.array<double>(_disc.nComp);
	BufferedArray<double> fixedSensitivityBuffer = tlmAlloc.array<double>(mask.len);
	BufferedArray<lapackInt_t> pivotBuffer = tlmAlloc.array<lapackInt_t>(probSize);
	double* const rhs = static_cast<double*>(rhsBuffer);
	double* const scaleFactors = static_cast<double*>(scaleBuffer);
	double* const componentTotalSensitivity = static_cast<double*>(componentTotalBuffer);
	double* const fixedSensitivity = static_cast<double*>(fixedSensitivityBuffer);
	linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(matrixBuffer),
		static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);

	for (unsigned int point = 0; point < _disc.nPoints; ++point)
	{
		const int particleOffset = idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{point});
		for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
		{
			const int shellOffset = particleOffset + shell * idxr.strideParNode(type);
			const ColumnPosition colPos{_convDispOp.relativeCoordinate(point), 0.0,
				_particles[type]->relativeCoordinate(shell)};
			jacobianMatrix.setAll(0.0);
			linalg::copyMatrixSubset(_globalJac, mask, mask, shellOffset, shellOffset, jacobianMatrix);
			jacobianMatrix.submatrixSetAll(0.0, 0, 0, _disc.nComp, probSize);

			unsigned int selectedBoundColumn = _disc.nComp;
			unsigned int bound = 0;
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const active invBetaP = (1.0 - _particles[type]->getPorosity())
					/ (_particles[type]->getPoreAccessFactor()[comp] * _particles[type]->getPorosity());
				for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
					jacobianMatrix.native(moiety, comp) = cm.conservedMoietyMatrix()(moiety, comp);

				// Differentiate both sides of L * (c + B * q) = L * (c_initial + B * q_initial).
				const double boundDelta = _initQsBoundDelta[type][(point * _disc.nParPoints[type] + shell) * _disc.nComp + comp];
				componentTotalSensitivity[comp] = vecSensY[shellOffset + comp] + invBetaP.getADValue(param) * boundDelta;
				for (unsigned int localBound = 0; localBound < _disc.nBound[type * _disc.nComp + comp]; ++localBound, ++bound)
				{
					if (!qsMask[bound])
						continue;

					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						jacobianMatrix.native(moiety, selectedBoundColumn) = cm.conservedMoietyMatrix()(moiety, comp) * static_cast<double>(invBetaP);
					componentTotalSensitivity[comp] += static_cast<double>(invBetaP) * vecSensY[shellOffset + _disc.nComp + bound];
					++selectedBoundColumn;
				}
			}

			unsigned int eqIdx = 0;
			for (auto const* reaction : reactionSystem.getDynReactionVector("liquid"))
			{
				if (!reaction)
					continue;

				reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp,
					vecStateY + shellOffset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
			}
			cadet_assert(eqIdx == reactionSystem.conservedMoieties("liquid").numEquilibriumReactions());
			cm.applyToVector(rhs, componentTotalSensitivity, _disc.nComp);
			for (unsigned int reaction = 0; reaction < cm.numEquilibriumReactions(); ++reaction)
				rhs[nMoieties + reaction] = -adRes[shellOffset + nMoieties + reaction].getADValue(param);

			std::copy_n(vecSensY + shellOffset, mask.len, fixedSensitivity);
			linalg::fillVectorSubset(fixedSensitivity, mask, 0.0);
			unsigned int selectedRow = _disc.nComp;
			for (unsigned int localBound = 0; localBound < _disc.strideBound[type]; ++localBound)
			{
				if (!qsMask[localBound])
					continue;

				const int globalRow = shellOffset + _disc.nComp + localBound;
				double fixedContribution = 0.0;
				for (unsigned int state = 0; state < static_cast<unsigned int>(mask.len); ++state)
					fixedContribution += _globalJac.coeff(globalRow, shellOffset + state) * fixedSensitivity[state];
				rhs[selectedRow++] = -adRes[globalRow].getADValue(param) - fixedContribution;
			}

			jacobianMatrix.rowScaleFactors(scaleFactors);
			jacobianMatrix.scaleRows(scaleFactors);
			jacobianMatrix.factorize();
			jacobianMatrix.solve(scaleFactors, rhs);
			linalg::applyVectorSubset(rhs, mask, vecSensY + shellOffset);
		}
	}
}

/**
 * @brief Computes consistent initial values and time derivatives of sensitivity subsystems
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] and initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$,
 *          the sensitivity system for a parameter @f$ p @f$ reads
 *          \f[ \frac{\partial F}{\partial y}(t, y, \dot{y}) s + \frac{\partial F}{\partial \dot{y}}(t, y, \dot{y}) \dot{s} + \frac{\partial F}{\partial p}(t, y, \dot{y}) = 0. \f]
 *          The initial values of this linear DAE, @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p} @f$
 *          have to be consistent with the sensitivity DAE. This functions updates the initial sensitivity\f$ s_0 \f$ and overwrites the time
 *          derivative \f$ \dot{s}_0 \f$ such that they are consistent.
 *
 *          The process follows closely the one of consistentInitialConditions() and, in fact, is a linearized version of it.
 *          This is necessary because the initial conditions of the sensitivity system \f$ s_0 \f$ and \f$ \dot{s}_0 \f$ are
 *          related to the initial conditions \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ of the original DAE by differentiating them
 *          with respect to @f$ p @f$: @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p}. @f$
 *          <ol>
 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
 *                 No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG). Let @f$ \mathcal{I}_a @f$ be the index set of algebraic equations, then, at this point, we have
 *                 \f[ \left( \frac{\partial F}{\partial y}(t, y_0, \dot{y}_0) s + \frac{\partial F}{\partial p}(t, y_0, \dot{y}_0) \right)_{\mathcal{I}_a} = 0. \f]</li>
 *              <li>Compute the time derivatives of the sensitivity @f$ \dot{s} @f$ such that the differential equations hold.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{s}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the sensitivity vector @f$ s @f$ is fixed). The resulting system
 *                 has a similar structure as the system Jacobian.
 *                 @f[ \begin{align}
 *                  \left[\begin{array}{c|ccc|c}
 *                     \dot{J}_0  &         &        &           &   \\
 *                     \hline
 *                                & \dot{J}_1     &        &           &   \\
 *                                &         & \ddots &           &   \\
 *                                &         &        & \dot{J}_{N_z}   &   \\
 *                     \hline
 *                        J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
 *                  \end{array}\right],
 *                 \end{align} @f]
 *                 where @f$ \dot{J}_i @f$ denotes the Jacobian with respect to @f$ \dot{y}@f$. Note that the
 *                 @f$ J_{i,f} @f$ matrices in the right column are missing.
 *
 *     Let @f$ \mathcal{I}_d @f$ denote the index set of differential equations.
 *     The right hand side of the linear system is given by @f[ -\frac{\partial F}{\partial y}(t, y, \dot{y}) s - \frac{\partial F}{\partial p}(t, y, \dot{y}), @f]
 *     which is 0 for algebraic equations (@f$ -\frac{\partial^2 F}{\partial t \partial p}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the diagonal blocks are solved in parallel.
 *     No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *          </ol>
 *     This function requires the parameter sensitivities to be computed beforehand and up-to-date Jacobians.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] simState Consistent state of the simulation (state vector and its time derivative)
 * @param [in,out] vecSensY Sensitivity subsystem state vectors
 * @param [in,out] vecSensYdot Time derivative state vectors of the sensitivity subsystems to be initialized
 * @param [in] adRes Pointer to residual vector of AD datatypes with parameter sensitivities
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
	std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	// The bulk liquid equilibrium equations are algebraic, so dF / dyDot has nEq zero rows per bulk
	// node and the state sensitivity has to satisfy the linearized equilibrium constraint. Neither
	// is handled here: step 1 below only solves the quasi-stationary binding equilibria, and
	// consistentInitialSensitivityBulkTimeDerivative() in step 2 adds the identity to every bulk
	// liquid row instead of the conserved moiety matrix.
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel1D consistent sensitivity initialization: reactions in rapid equilibrium are not supported yet");

	Indexer idxr(_disc);

	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const sensY = vecSensY[param];
		double* const sensYdot = vecSensYdot[param];

		// Copy parameter derivative dF / dp from AD and negate it
		for (unsigned int i = _disc.nComp; i < numDofs(); ++i)
			sensYdot[i] = -adRes[i].getADValue(param);

		// Step 1: Solve algebraic equations
		consistentInitialBulkLiquidEquilibriumSensitivity(simTime, simState.vecStateY, sensY, adRes,
			static_cast<unsigned int>(param), threadLocalMem);

		// Compute particle liquid and binding equilibrium sensitivities
		for (unsigned int type = 0; type < _disc.nParType; ++type)
		{
			const auto& particleCm = _particles[type]->getReaction()->conservedMoieties("liquid");
			const bool hasParticleEquilibrium = particleCm.isEnabled()
				&& (particleCm.numEquilibriumReactions() > 0);
			if (hasParticleEquilibrium)
			{
				if (_binding[type]->hasQuasiStationaryReactions())
				{
					consistentInitialParticleLiquidBindingEquilibriumSensitivity(simTime, simState.vecStateY,
						sensY, adRes, static_cast<unsigned int>(param), threadLocalMem, type);
				}
				else
				{
					consistentInitialParticleLiquidEquilibriumSensitivity(simTime, simState.vecStateY,
						sensY, adRes, static_cast<unsigned int>(param), threadLocalMem, type);
				}
				continue;
			}

			if (!_binding[type]->hasQuasiStationaryReactions())
				continue;

			consistentInitialSensitivityBindingEquilibrium(sensY, sensYdot, threadLocalMem, type);
		}

		// Step 2: Compute the correct time derivative of the sensitivity vector

		// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

		// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in sensYdot
		multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, sensYdot);

		// Note that we have correctly negated the right hand side

		// Rows are copied from the system Jacobian later on, which requires both matrices to have the
		// same sparsity pattern, see consistentInitialTimeDerivative()
		_globalJacDisc = _globalJac;

		// Assemble bulk block
		double* vPtr = _globalJacDisc.valuePtr();
		for (int k = 0; k < _globalJacDisc.nonZeros(); k++) {
			vPtr[k] = 0.0;
		}
		consistentInitialBulkTimeDerivative(simTime, simState.vecStateY, sensYdot, threadLocalMem);

		// Process the particle blocks
#ifdef CADET_PARALLELIZE
		BENCH_START(_timerConsistentInitPar);
		tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints * _disc.nParType), [&](std::size_t pblk)
#else
		for (unsigned int pblk = 0; pblk < _disc.nPoints * _disc.nParType; ++pblk)
#endif
		{
			const unsigned int type = pblk / _disc.nPoints;
			const unsigned int par = pblk % _disc.nPoints;

			const auto& particleCm = _particles[type]->getReaction()->conservedMoieties("liquid");
			const bool hasParticleEquilibrium = particleCm.isEnabled()
				&& (particleCm.numEquilibriumReactions() > 0);
			const bool hasBindingEquilibrium = _binding[type]->hasQuasiStationaryReactions();

			if (hasParticleEquilibrium && hasBindingEquilibrium)
			{
				consistentInitialParticleLiquidBindingEquilibriumTimeDerivative(simTime, simState.vecStateY,
					sensYdot, threadLocalMem, type, par);
			}
			else if (hasParticleEquilibrium)
			{
				consistentInitialParticleLiquidEquilibriumTimeDerivative(simTime, simState.vecStateY,
					sensYdot, threadLocalMem, type, par);
			}
			else if (hasBindingEquilibrium)
			{
				consistentInitialBindingTimeDerivative(simTime, sensYdot, threadLocalMem, type, par);
			}
			else
			{
				consistentInitialParticleTimeDerivative(type, par);
			}

		} CADET_PARFOR_END;

		// The right hand side of the pure DOFs starts after the inlet DOFs, just as the Jacobian block below
		Eigen::Map<VectorXd> yDot(sensYdot + idxr.offsetC(), numPureDofs());

		// Factorize
		_linearSolver->factorize(_globalJacDisc, idxr.offsetC(), numPureDofs());

		if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
		{
			LOG(Error) << "Factorize() failed";
		}
		// Solve
		_linearSolver->solve(yDot.data(), numPureDofs());

		if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
		{
			LOG(Error) << "Solve() failed";
		}

#ifdef CADET_PARALLELIZE
		BENCH_STOP(_timerConsistentInitPar);
#endif
	}
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::consistentInitialSensitivityBindingEquilibrium(double* const sensY, double const* const sensYdot, util::ThreadLocalStorage& threadLocalMem, unsigned int type)
{
	Indexer idxr(_disc);

	int const* const qsMask = _binding[type]->reactionQuasiStationarity();
	const linalg::ConstMaskArray mask{ qsMask, static_cast<int>(_disc.strideBound[type]) };
	const int probSize = linalg::numMaskActive(mask);

	if (probSize == 0)
		return;

#ifdef CADET_PARALLELIZE
	BENCH_SCOPE(_timerConsistentInitPar);
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t pblk)
#else
	for (unsigned int pblk = 0; pblk < _disc.nPoints; ++pblk)
#endif
	{
		// Get workspace memory
		LinearBufferAllocator tlmAlloc = threadLocalMem.get();

		BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
		double* const rhs = static_cast<double*>(rhsBuffer);

		BufferedArray<double> rhsUnmaskedBuffer = tlmAlloc.array<double>(idxr.strideParBound(type));
		double* const rhsUnmasked = static_cast<double*>(rhsUnmaskedBuffer);

		BufferedArray<double> maskedMultiplierBuffer = tlmAlloc.array<double>(idxr.strideParNode(type));
		double* const maskedMultiplier = static_cast<double*>(maskedMultiplierBuffer);

		BufferedArray<double> scaleFactorBuffer = tlmAlloc.array<double>(probSize);
		double* const scaleFactors = static_cast<double*>(scaleFactorBuffer);

		// The matrix is factorized, so it has to own its pivot array
		linalg::DenseMatrix jacobianMatrix;
		jacobianMatrix.resize(probSize, probSize);

		for (unsigned int shell = 0; shell < _disc.nParPoints[type]; ++shell)
		{
			const int shellOffset = idxr.offsetCp(ParticleTypeIndex{ type }, ParticleIndex{ static_cast<unsigned int>(pblk) }) + static_cast<int>(shell) * idxr.strideParNode(type);
			const int qOffset = shellOffset + idxr.strideParLiquid();

			// Extract subproblem Jacobian from full Jacobian
			jacobianMatrix.setAll(0.0);
			linalg::copyMatrixSubset(_globalJac, mask, mask, qOffset, qOffset, jacobianMatrix);

			// Construct right hand side, which holds -dF / dp - dF / dy * s at this point
			linalg::selectVectorSubset(sensYdot + qOffset, mask, rhs);

			// Zero out the unknown (masked) elements, the remainder of the shell is already known
			std::copy_n(sensY + shellOffset, idxr.strideParNode(type), maskedMultiplier);
			linalg::fillVectorSubset(maskedMultiplier + _disc.nComp, mask, 0.0);

			// Subtract the contribution of the known part of the shell from the right hand side
			Eigen::Map<VectorXd> maskedMultiplier_eigen(maskedMultiplier, idxr.strideParNode(type));
			Eigen::Map<VectorXd> rhsUnmasked_eigen(rhsUnmasked, idxr.strideParBound(type));
			rhsUnmasked_eigen = _globalJac.block(qOffset, shellOffset, idxr.strideParBound(type), idxr.strideParNode(type)) * maskedMultiplier_eigen;
			linalg::vectorSubsetAdd(rhsUnmasked, mask, -1.0, 1.0, rhs);

			// Precondition
			jacobianMatrix.rowScaleFactors(scaleFactors);
			jacobianMatrix.scaleRows(scaleFactors);

			// Solve
			jacobianMatrix.factorize();
			jacobianMatrix.solve(scaleFactors, rhs);

			// Write back
			linalg::applyVectorSubset(rhs, mask, sensY + qOffset);
		}
	} CADET_PARFOR_END;
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::solveBulkTimeDerivativeSystem(const SimulationTime& simTime, double* const rhs) {

	Indexer idxr(_disc);

	// Assemble
	double* vals = _globalJacDisc.valuePtr();
	for (int entry = 0; entry < _globalJacDisc.nonZeros(); entry++)
		vals[entry] = 0.0;

	double alpha = 1.0;
	const int gapCell = idxr.strideColNode() - static_cast<int>(_disc.nComp) * idxr.strideColComp();
	linalg::BandedEigenSparseRowIterator jac(_globalJacDisc, idxr.offsetC());

	for (unsigned int point = 0; point < _disc.nPoints; ++point, jac += gapCell) {
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp, ++jac) {
			// dc_b / dt in transport equation
			jac[0] += alpha;
		}
	}

	const int bulkRows = idxr.offsetCp() - idxr.offsetC();
	_linearSolver->analyzePattern(_globalJacDisc, idxr.offsetC(), bulkRows);
	_linearSolver->factorize(_globalJacDisc, idxr.offsetC(), bulkRows);

	if (_linearSolver->info() != Success) {
		LOG(Error) << "factorization failed in sensitivity initialization";
	}

	Eigen::Map<Eigen::VectorXd> ret_vec(rhs, bulkRows);
	_linearSolver->solve(ret_vec.data(), static_cast<int>(ret_vec.size()));

	// Use the factors to solve the linear system 
	if (_linearSolver->info() != Success) {
		LOG(Error) << "solve failed in sensitivity initialization";
	}

	// reset linear solver to global Jacobian
	_linearSolver->analyzePattern(_globalJacDisc, idxr.offsetC(), numPureDofs());
}

/**
 * @brief Computes approximately / partially consistent initial values and time derivatives of sensitivity subsystems
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] and initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$,
 *          the sensitivity system for a parameter @f$ p @f$ reads
 *          \f[ \frac{\partial F}{\partial y}(t, y, \dot{y}) s + \frac{\partial F}{\partial \dot{y}}(t, y, \dot{y}) \dot{s} + \frac{\partial F}{\partial p}(t, y, \dot{y}) = 0. \f]
 *          The initial values of this linear DAE, @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p} @f$
 *          have to be consistent with the sensitivity DAE. This functions updates the initial sensitivity\f$ s_0 \f$ and overwrites the time
 *          derivative \f$ \dot{s}_0 \f$ such that they are consistent.
 *
 *          The process follows closely the one of leanConsistentInitialConditions() and, in fact, is a linearized version of it.
 *          This is necessary because the initial conditions of the sensitivity system \f$ s_0 \f$ and \f$ \dot{s}_0 \f$ are
 *          related to the initial conditions \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ of the original DAE by differentiating them
 *          with respect to @f$ p @f$: @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p}. @f$
 *          <ol>
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *              <li>Compute the time derivatives of the sensitivity @f$ \dot{s} @f$ such that the differential equations hold.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{s}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the sensitivity vector @f$ s @f$ is fixed). The resulting
 *                 equations are stated below:
 *                 @f[ \begin{align}
 *                  \left[\begin{array}{c|ccc|c}
 *                     \dot{J}_0  &         &        &           &   \\
 *                     \hline
 *                        J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
 *                  \end{array}\right],
 *                 \end{align} @f]
 *                 where @f$ \dot{J}_0 @f$ denotes the bulk block Jacobian with respect to @f$ \dot{y}@f$.
 *
 *     Let @f$ \mathcal{I}_d @f$ denote the index set of differential equations.
 *     The right hand side of the linear system is given by @f[ -\frac{\partial F}{\partial y}(t, y, \dot{y}) s - \frac{\partial F}{\partial p}(t, y, \dot{y}), @f]
 *     which is 0 for algebraic equations (@f$ -\frac{\partial^2 F}{\partial t \partial p}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the bulk block is solved.
 *     No need to solve for fluxes @f$ j_{f,i} @f$ (since they are not part of the state for DG).</li>
 *          </ol>
 *     This function requires the parameter sensitivities to be computed beforehand and up-to-date Jacobians.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] simState Consistent state of the simulation (state vector and its time derivative)
 * @param [in,out] vecSensY Sensitivity subsystem state vectors
 * @param [in,out] vecSensYdot Time derivative state vectors of the sensitivity subsystems to be initialized
 * @param [in] adRes Pointer to residual vector of AD datatypes with parameter sensitivities
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::leanConsistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
	std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	// Same as in consistentInitialSensitivity(), except that the algebraic bulk liquid rows are
	// passed to solveBulkTimeDerivativeSystem(), which adds the identity to every bulk liquid row.
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel1D lean consistent sensitivity initialization: reactions in rapid equilibrium are not supported yet");

	for (int parType = 0; parType < _disc.nParType; parType++)
		_particles[parType]->leanConsistentInitialStateValidity();

	for (std::size_t param = 0; param < vecSensY.size(); ++param)
		leanConsistentInitialSensitivityBulkTimeDerivative(simTime, simState, vecSensY[param], vecSensYdot[param], adRes, param);
}

template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::leanConsistentInitialSensitivityBulkTimeDerivative(const SimulationTime& simTime, const ConstSimulationState& simState,
	double const* const sensY, double* const sensYdot, active const* const adRes, std::size_t param)
{
	Indexer idxr(_disc);

	// Copy parameter derivative from AD to tempState and negate it
	// We need to use _tempState in order to keep sensYdot unchanged at this point
	for (int i = 0; i < idxr.offsetCp(); ++i)
		_tempState[i] = -adRes[i].getADValue(param);

	std::fill(_tempState + idxr.offsetCp(), _tempState + numDofs(), 0.0);

	// Step 2: Compute the correct time derivative of the sensitivity vector, i.e.
	// assemble, factorize, and solve linear system

	// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in _tempState
	multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, _tempState);

	// Copy relevant parts to sensYdot for use as right hand sides
	std::copy(_tempState + idxr.offsetC(), _tempState + idxr.offsetCp(), sensYdot + idxr.offsetC());

	// Handle bulk block
	solveBulkTimeDerivativeSystem(simTime, sensYdot + idxr.offsetC());
}

}  // namespace model

}  // namespace cadet
