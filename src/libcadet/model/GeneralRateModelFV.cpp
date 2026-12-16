// =============================================================================
//  CADET
//
//  Copyright © 2008-present: The CADET-Core Authors
//            Please see the AUTHORS.md file.
//
//  All rights reserved. This program and the accompanying materials
//  are made available under the terms of the GNU Public License v3.0 (or, at
//  your option, any later version) which accompanies this distribution, and
//  is available at http://www.gnu.org/licenses/gpl.html
// =============================================================================

#include "model/GeneralRateModelFV.hpp"
#include "BindingModelFactory.hpp"
#include "ReactionModelFactory.hpp"
#include "ParamReaderHelper.hpp"
#include "ParamReaderScopes.hpp"
#include "cadet/Exceptions.hpp"
#include "cadet/ExternalFunction.hpp"
#include "cadet/SolutionRecorder.hpp"
#include "ConfigurationHelper.hpp"
#include "model/BindingModel.hpp"
#include "model/ReactionModel.hpp"
#include "model/ParameterDependence.hpp"
#include "model/parts/BindingCellKernel.hpp"
#include "SimulationTypes.hpp"
#include "linalg/DenseMatrix.hpp"
#include "linalg/BandMatrix.hpp"
#include "linalg/Norms.hpp"
#include "linalg/Subset.hpp"

#include "Stencil.hpp"
#include "AdUtils.hpp"
#include "SensParamUtil.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <algorithm>
#include <functional>
#include <numeric>
#include <iterator>

#include "ParallelSupport.hpp"
#ifdef CADET_PARALLELIZE
	#include <tbb/parallel_for.h>
#endif

namespace cadet
{

namespace model
{

constexpr double SurfVolRatioSphere = 3.0;
constexpr double SurfVolRatioCylinder = 2.0;
constexpr double SurfVolRatioSlab = 1.0;

template <typename ConvDispOperator>
int schurComplementMultiplierGRM(void* userData, double const* x, double* z)
{
	GeneralRateModelFV<ConvDispOperator>* const grm = static_cast<GeneralRateModelFV<ConvDispOperator>*>(userData);
	return grm->schurComplementMatrixVector(x, z);
}


template <typename ConvDispOperator>
GeneralRateModelFV<ConvDispOperator>::GeneralRateModelFV(UnitOpIdx unitOpIdx) : UnitOperationBase(unitOpIdx),
	_hasSurfaceDiffusion(0, false),
	_jacP(nullptr), _jacPdisc(nullptr), _jacPF(nullptr), _jacFP(nullptr), _jacInlet(), _filmDiffDep(nullptr), _singleParDepSurfDiffusion(true), _hasParDepSurfDiffusion(false),
	_analyticJac(true), _jacobianAdDirs(0), _factorizeJacobian(false), _tempState(nullptr),
	_initC(0), _initCp(0), _initCs(0), _initState(0), _initStateDot(0)
{
}

template <typename ConvDispOperator>
GeneralRateModelFV<ConvDispOperator>::~GeneralRateModelFV() CADET_NOEXCEPT
{
	delete[] _tempState;

	delete[] _jacPF;
	delete[] _jacFP;

	delete[] _jacP;
	delete[] _jacPdisc;
	
	delete _filmDiffDep;
	clearParDepSurfDiffusion();
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::numDofs() const CADET_NOEXCEPT
{
	// Column bulk DOFs: nCol * nComp
	// Particle DOFs: nCol * nParType particles each having nComp (liquid phase) + sum boundStates (solid phase) DOFs
	//                in each shell; there are nParCell shells for each particle type
	// Flux DOFs: nCol * nComp * nParType (column bulk DOFs times particle types)
	// Inlet DOFs: nComp
	return _disc.nCol * (_disc.nComp * (1 + _disc.nParType)) + _disc.parTypeOffset[_disc.nParType] + _disc.nComp;
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::numPureDofs() const CADET_NOEXCEPT
{
	// Column bulk DOFs: nCol * nComp
	// Particle DOFs: nCol particles each having nComp (liquid phase) + sum boundStates (solid phase) DOFs
	//                in each shell; there are nPar shells
	// Flux DOFs: nCol * nComp * nParType (column bulk DOFs times particle types)
	return _disc.nCol * (_disc.nComp * (1 + _disc.nParType)) + _disc.parTypeOffset[_disc.nParType];
}


template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::usesAD() const CADET_NOEXCEPT
{
#ifdef CADET_CHECK_ANALYTIC_JACOBIAN
	// We always need AD if we want to check the analytical Jacobian
	return true;
#else
	// We only need AD if we are not computing the Jacobian analytically
	return !_analyticJac;
#endif
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::clearParDepSurfDiffusion()
{
	if (_singleParDepSurfDiffusion)
	{
		if (!_parDepSurfDiffusion.empty())
			delete _parDepSurfDiffusion[0];
	}
	else
	{
		for (IParameterStateDependence* pd : _parDepSurfDiffusion)
			delete pd;
	}

	_parDepSurfDiffusion.clear();
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper)
{
	// Read unit type as name to allow model configuration via GRM, LRMP. Here, the particle types are set correspondingly
	std::string unitName = paramProvider.getString("UNIT_TYPE");

	// ==== Read discretization
	const int nComp = paramProvider.getInt("NCOMP");
	if (nComp < 1)
		throw InvalidParameterException("Field NCOMP has to be at least 1, but is " + std::to_string(nComp));

	_disc.nComp = nComp;

	// _disc.nParType is unsigned, so a negative value has to be rejected before the assignment
	const int nParType = paramProvider.getInt("NPARTYPE");
	if (nParType < 1)
		throw InvalidParameterException("Number of particle types must be >= 1 for the GENERAL_RATE_MODEL with arrow-head Finite Volume discretization, but NPARTYPE is " + std::to_string(nParType));

	_disc.nParType = static_cast<unsigned int>(nParType);

	paramProvider.pushScope("discretization");
	const int nCol = paramProvider.getInt("NCOL");
	if (nCol < 1)
		throw InvalidParameterException("Field NCOL has to be at least 1, but is " + std::to_string(nCol));

	_disc.nCol = static_cast<unsigned int>(nCol);
	paramProvider.popScope();

	// Precompute offsets and total number of bound states (DOFs in solid phase)
	_disc.nBound = new unsigned int[_disc.nComp * _disc.nParType];

	for (unsigned int parType = 0; parType < _disc.nParType; parType++)
	{
		paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType));

		std::vector<int> nBound = paramProvider.getIntArray("NBOUND");
		if (nBound.size() != _disc.nComp)
			throw InvalidParameterException("Field NBOUND contains too few elements (NCOMP = " + std::to_string(_disc.nComp) + " required)");

		// _disc.nBound is unsigned, so a negative entry would turn into a huge number of bound states
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
		{
			if (nBound[comp] < 0)
				throw InvalidParameterException("Field NBOUND has to be non-negative, but entry " + std::to_string(comp) + " is " + std::to_string(nBound[comp]) + " for particle type " + std::to_string(parType));
		}

		std::copy_n(nBound.begin(), _disc.nComp, _disc.nBound + parType * _disc.nComp);

		paramProvider.popScope();
	}

	const unsigned int nTotalBound = std::accumulate(_disc.nBound, _disc.nBound + _disc.nComp * _disc.nParType, 0u);
	_disc.boundOffset = new unsigned int[_disc.nComp * _disc.nParType];
	_disc.strideBound = new unsigned int[_disc.nParType + 1];
	_disc.nBoundBeforeType = new unsigned int[_disc.nParType];
	_disc.strideBound[_disc.nParType] = nTotalBound;
	_disc.nBoundBeforeType[0] = 0;
	for (unsigned int j = 0; j < _disc.nParType; ++j)
	{
		unsigned int* const ptrOffset = _disc.boundOffset + j * _disc.nComp;
		unsigned int* const ptrBound = _disc.nBound + j * _disc.nComp;

		ptrOffset[0] = 0;
		for (unsigned int i = 1; i < _disc.nComp; ++i)
		{
			ptrOffset[i] = ptrOffset[i - 1] + ptrBound[i - 1];
		}
		_disc.strideBound[j] = ptrOffset[_disc.nComp - 1] + ptrBound[_disc.nComp - 1];

		if (j != _disc.nParType - 1)
			_disc.nBoundBeforeType[j + 1] = _disc.nBoundBeforeType[j] + _disc.strideBound[j];
	}

	// configure particles
	_disc.nParCell = new unsigned int[_disc.nParType];
	_parDiscType = std::vector<ParticleDiscretizationMode>(_disc.nParType, ParticleDiscretizationMode::Equidistant);
	// Only a particle type that prescribes its faces puts any into _parDiscVector, so where a
	// type's faces begin does not follow from its cell count, and is remembered here
	_parDiscVector.clear();
	_parDiscVectorOffset = std::vector<unsigned int>(_disc.nParType, 0);
	_parGeomSurfToVol = std::vector<double>(_disc.nParType, SurfVolRatioSphere);
	clearBindingModels();
	_binding = std::vector<IBindingModel*>(_disc.nParType, nullptr);
	bool bindingConfSuccess = true;
	bool reactionConfSuccess = true;

	for (unsigned int  parType = 0; parType < _disc.nParType; parType++)
	{
		paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType));
		paramProvider.pushScope("discretization");

		const int nCells = paramProvider.getInt("NCELLS");
		if (nCells < 1)
			throw InvalidParameterException("Field NCELLS has to be at least 1, but is " + std::to_string(nCells) + " for particle type " + std::to_string(parType));

		_disc.nParCell[parType] = static_cast<unsigned int>(nCells);

		// Read the grid the particle is discretized on, which defaults to an equidistant one
		{
			const std::string whatGrid = "for particle type " + std::to_string(parType);

			switch (readGridType(paramProvider, "", whatGrid))
			{
				case GridType::Equivolume:
					_parDiscType[parType] = ParticleDiscretizationMode::Equivolume;
					break;
				case GridType::UserDefined:
				{
					_parDiscType[parType] = ParticleDiscretizationMode::UserDefined;
					const std::vector<double> faces = readGridFaces(paramProvider, "", _disc.nParCell[parType] + 1, whatGrid);

					// The grids of the particle types that prescribe one are held one after another
					const int oldVecSize = _parDiscVector.size();
					_parDiscVectorOffset[parType] = oldVecSize;
					_parDiscVector.resize(oldVecSize + _disc.nParCell[parType] + 1);
					std::copy_n(faces.begin(), _disc.nParCell[parType] + 1, _parDiscVector.begin() + oldVecSize);
					break;
				}
				case GridType::Equidistant:
					break;
			}
		}

		// Read bulk-particle interface discretization order and default to second order
		_colParBoundaryOrder = 2;
		if (paramProvider.exists("FV_BOUNDARY_ORDER"))
		{
			_colParBoundaryOrder = paramProvider.getInt("FV_BOUNDARY_ORDER");
			if ((_colParBoundaryOrder < 1) || (_colParBoundaryOrder > 2))
				throw InvalidParameterException("Field FV_BOUNDARY_ORDER is out of valid range (1 or 2)");
		}

		paramProvider.popScope();

		// ==== Construct and configure binding model

		std::string bindModelName = "NONE";
		if (paramProvider.exists("ADSORPTION_MODEL"))
			bindModelName = paramProvider.getString("ADSORPTION_MODEL");

		if (paramProvider.exists("BINDING_PARTYPE_DEPENDENT"))
			_singleBinding = !paramProvider.getInt("BINDING_PARTYPE_DEPENDENT");
		else
			_singleBinding = _disc.nParType == 1;

		_binding[parType] = helper.createBindingModel(bindModelName);
		if (!_binding[parType])
			throw InvalidParameterException("Unknown binding model " + bindModelName);

		{
			MultiplexedScopeSelector scopeGuard(paramProvider, "adsorption", _binding[parType]->usesParamProviderInDiscretizationConfig());
			bindingConfSuccess = _binding[parType]->configureModelDiscretization(paramProvider, _disc.nComp, _disc.nBound + parType * _disc.nComp, _disc.boundOffset + parType * _disc.nComp) && bindingConfSuccess;
		}

		// ==== Construct and configure dynamic particle reaction model


		// Set particle geometry
		if (paramProvider.exists("PAR_GEOM"))
		{
			std::string geom = paramProvider.getString("PAR_GEOM");
			if (geom == "SPHERE")
				_parGeomSurfToVol[parType] = SurfVolRatioSphere;
			else if (geom == "CYLINDER")
				_parGeomSurfToVol[parType] = SurfVolRatioCylinder;
			else if (geom == "SLAB")
				_parGeomSurfToVol[parType] = SurfVolRatioSlab;
			else
				throw InvalidParameterException("Unknown particle geometry type " + geom);
		}

		paramProvider.popScope();
	}

	clearDynamicReactionModels();
	_reacParticle = std::vector<ReactionSystem*>(_disc.nParType, nullptr);
	ReactionSystem::create(_reacParticle);

	if (_disc.nParType > 0)
	{
		for (unsigned int par = 0; par < _disc.nParType; par++)
		{

			char particleScope[32];
			snprintf(particleScope, sizeof(particleScope), "particle_type_%03d", par);
			paramProvider.pushScope(particleScope); // particle_type_xxx


			if (paramProvider.exists("NREAC_CROSS_PHASE"))
			{
				int nReactions = paramProvider.getInt("NREAC_CROSS_PHASE");
				reactionConfSuccess = _reacParticle[par]->configureDiscretization("cross_phase",
					nReactions,
					_disc.nComp,
					_disc.nBound + par * _disc.nComp,
					_disc.boundOffset + par * _disc.nComp,
					paramProvider,
					helper) && reactionConfSuccess;

			}
			if (paramProvider.exists("NREAC_LIQUID"))
			{
				int nReactions = paramProvider.getInt("NREAC_LIQUID");
				reactionConfSuccess = _reacParticle[par]->configureDiscretization("liquid",
					nReactions,
					_disc.nComp,
					_disc.nBound + par * _disc.nComp,
					_disc.boundOffset + par * _disc.nComp,
					paramProvider,
					helper) && reactionConfSuccess;
			}
			if (paramProvider.exists("NREAC_SOLID"))
			{
				int nReactions = paramProvider.getInt("NREAC_SOLID");
				reactionConfSuccess = _reacParticle[par]->configureDiscretization("solid",
					nReactions,
					_disc.nComp,
					_disc.nBound + par * _disc.nComp,
					_disc.boundOffset + par * _disc.nComp,
					paramProvider,
					helper) && reactionConfSuccess;

			}
			paramProvider.popScope(); // particle_type_xxx

		}

	}
	if (paramProvider.exists("NREAC_LIQUID"))
	{
		int nReactions = paramProvider.getInt("NREAC_LIQUID");
		reactionConfSuccess = _reaction.configureDiscretization("liquid",
			nReactions,
			_disc.nComp,
			_disc.nBound,
			_disc.boundOffset,
			paramProvider,
			helper) && reactionConfSuccess;
	}
	else
	{
		_reaction.empty();
	}

	// Precompute offsets of particle type DOFs
	_disc.parTypeOffset = new unsigned int[_disc.nParType + 1];
	_disc.nParCellsBeforeType = new unsigned int[_disc.nParType + 1];
	_disc.parTypeOffset[0] = 0;
	_disc.nParCellsBeforeType[0] = 0;
	unsigned int nTotalParCells = 0;
	for (unsigned int j = 1; j < _disc.nParType + 1; ++j)
	{
		_disc.parTypeOffset[j] = _disc.parTypeOffset[j-1] + (_disc.nComp + _disc.strideBound[j-1]) * _disc.nParCell[j-1] * _disc.nCol;
		_disc.nParCellsBeforeType[j] = _disc.nParCellsBeforeType[j-1] + _disc.nParCell[j-1];
		nTotalParCells += _disc.nParCell[j-1];
	}
	_disc.nParCellsBeforeType[_disc.nParType] = nTotalParCells;

	// Configure particle discretization
	_parCellSize.resize(nTotalParCells);
	_parCenterRadius.resize(nTotalParCells);
	_parOuterSurfAreaPerVolume.resize(nTotalParCells);
	_parInnerSurfAreaPerVolume.resize(nTotalParCells);

	paramProvider.pushScope("discretization");

	// Determine whether analytic Jacobian should be used but don't set it right now.
	// We need to setup Jacobian matrices first.
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
	const bool analyticJac = paramProvider.getBool("USE_ANALYTIC_JACOBIAN");
#else
	const bool analyticJac = false;
#endif

	// Initialize and configure GMRES for solving the Schur-complement
	_gmres.initialize(_disc.nCol * _disc.nComp * _disc.nParType, paramProvider.getInt("MAX_KRYLOV"), linalg::toOrthogonalization(paramProvider.getInt("GS_TYPE")), paramProvider.getInt("MAX_RESTARTS"));
	_gmres.matrixVectorMultiplier(&schurComplementMultiplierGRM<ConvDispOperator>, this);
	_schurSafety = paramProvider.getDouble("SCHUR_SAFETY");

	// Allocate space for initial conditions
	_initC.resize(_disc.nComp);
	_initCp.resize(_disc.nComp * _disc.nParType);
	_initCs.resize(nTotalBound);

	// Determine whether surface diffusion optimization is applied (decreases Jacobian size)
	const bool optimizeParticleJacobianBandwidth = paramProvider.exists("OPTIMIZE_PAR_BANDWIDTH") ? paramProvider.getBool("OPTIMIZE_PAR_BANDWIDTH") : true;

	// Create nonlinear solver for consistent initialization
	configureNonlinearSolver(paramProvider);

	paramProvider.popScope();

	// ==== Construct and configure parameter dependencies
	paramProvider.pushScope("particle_type_000");
	clearParDepSurfDiffusion();
	bool parSurfDiffDepConfSuccess = true;
	if (paramProvider.exists("SURFACE_DIFFUSION_DEP"))
	{
		if (_disc.nParType > 1)
			LOG(Warning) << "The parameter dependence for surface diffusion (SURFACE_DIFFUSION_DEP) specified for particle type 000 will be applied to all particle types.";
		
		const std::vector<std::string> psdDepNames = paramProvider.getStringArray("SURFACE_DIFFUSION_DEP");
		if ((psdDepNames.size() == 1) || (_disc.nParType == 1))
			_singleParDepSurfDiffusion = true;

		if (!_singleParDepSurfDiffusion && (psdDepNames.size() < _disc.nParType))
			throw InvalidParameterException("Field SURFACE_DIFFUSION_DEP contains too few elements (" + std::to_string(_disc.nParType) + " required)");
		else if (_singleParDepSurfDiffusion && (psdDepNames.size() != 1))
			throw InvalidParameterException("Field SURFACE_DIFFUSION_DEP requires (only) 1 element");

		if (_singleParDepSurfDiffusion)
		{
			if ((psdDepNames[0] == "") || (psdDepNames[0] == "NONE") || (psdDepNames[0] == "DUMMY"))
			{
				_hasParDepSurfDiffusion = false;
				_singleParDepSurfDiffusion = true;
				_parDepSurfDiffusion = std::vector<IParameterStateDependence*>(_disc.nParType, nullptr);
			}
			else
			{
				IParameterStateDependence* const pd = helper.createParameterStateDependence(psdDepNames[0]);
				if (!pd)
					throw InvalidParameterException("Unknown parameter dependence " + psdDepNames[0] + "for SURFACE_DIFFUSION_DEP");

				_parDepSurfDiffusion = std::vector<IParameterStateDependence*>(_disc.nParType, pd);
				parSurfDiffDepConfSuccess = pd->configureModelDiscretization(paramProvider, _disc.nComp, _disc.nBound, _disc.boundOffset);
				_hasParDepSurfDiffusion = true;
			}
		}
		else
		{
			_parDepSurfDiffusion = std::vector<IParameterStateDependence*>(_disc.nParType, nullptr);

			for (unsigned int i = 0; i < _disc.nParType; ++i)
			{
				if ((psdDepNames[0] == "") || (psdDepNames[0] == "NONE") || (psdDepNames[0] == "DUMMY"))
					continue;

				_parDepSurfDiffusion[i] = helper.createParameterStateDependence(psdDepNames[i]);
				if (!_parDepSurfDiffusion[i])
					throw InvalidParameterException("Unknown parameter dependence " + psdDepNames[i]);

				parSurfDiffDepConfSuccess = _parDepSurfDiffusion[i]->configureModelDiscretization(paramProvider, _disc.nComp, _disc.nBound + i * _disc.nComp, _disc.boundOffset + i * _disc.nComp) && parSurfDiffDepConfSuccess;
			}

			_hasParDepSurfDiffusion = std::any_of(_parDepSurfDiffusion.cbegin(), _parDepSurfDiffusion.cend(), [](IParameterStateDependence const* pd) -> bool { return pd; });
		}
	}
	else
	{
		_hasParDepSurfDiffusion = false;
		_singleParDepSurfDiffusion = true;
		_parDepSurfDiffusion = std::vector<IParameterStateDependence*>(_disc.nParType, nullptr);
	}

	paramProvider.popScope();

	if (optimizeParticleJacobianBandwidth)
	{
		// Check whether surface diffusion is present
		_hasSurfaceDiffusion = std::vector<bool>(_disc.nParType, false);
		for (unsigned int i = 0; i < _disc.nParType; ++i)
		{
			// Assume particle surface diffusion if a parameter dependence is present
			if (_parDepSurfDiffusion[i])
			{
				_hasSurfaceDiffusion[i] = true;
				continue;
			}

			paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(i).length(), '0') + std::to_string(i));

			if (paramProvider.exists("SURFACE_DIFFUSION"))
			{
				const std::vector<double> surfDiff = paramProvider.getDoubleArray("SURFACE_DIFFUSION");

				// Check surface diffusion coefficients of this particle type
				for (unsigned int j = 0; j < surfDiff.size(); ++j)
				{
					if (surfDiff[j] != 0.0)
					{
						_hasSurfaceDiffusion[i] = true;
						break;
					}
				}
			}

			paramProvider.popScope();
		}
	}
	else
	{
		// Assume that surface diffusion is present
		_hasSurfaceDiffusion = std::vector<bool>(_disc.nParType, true);
	}

	const bool transportSuccess = _convDispOp.configureModelDiscretization(paramProvider, helper, _disc.nComp, _disc.nCol);

	// ==== Film diffusion parameter dependence
	paramProvider.pushScope("particle_type_000");
	if (paramProvider.exists("FILM_DIFFUSION_DEP"))
	{
		const std::string paramDepName = paramProvider.getString("FILM_DIFFUSION_DEP");
		_filmDiffDep = helper.createParameterParameterDependence(paramDepName);
		if (!_filmDiffDep)
			throw InvalidParameterException("Unknown parameter dependence " + paramDepName + " in FILM_DIFFUSION_DEP");
		_filmDiffDep->configureModelDiscretization(paramProvider);
	}
	else
		_filmDiffDep = helper.createParameterParameterDependence("CONSTANT_ONE");
	paramProvider.popScope();

	// ==== Construct and configure dynamic bulk reaction model

	// Allocate memory
	_tempState = new double[numDofs()];

	_jacInlet.resize(_disc.nComp);

	_jacP = new linalg::BandMatrix[_disc.nCol * _disc.nParType];
	_jacPdisc = new linalg::FactorizableBandMatrix[_disc.nCol * _disc.nParType];
	for (unsigned int j = 0; j < _disc.nParType; ++j)
	{
		linalg::BandMatrix* const ptrJac = _jacP + _disc.nCol * j;
		linalg::FactorizableBandMatrix* const ptrJacDisc = _jacPdisc + _disc.nCol * j;

		// Base case: No surface diffusion -> Need to reach same element in previous and next cell
		const unsigned int cellSize = _disc.nComp + _disc.strideBound[j];
		unsigned int lowerBandwidth = cellSize;
		unsigned int upperBandwidth = cellSize;

		if (_hasSurfaceDiffusion[j])
		{
			unsigned int const* const nBound = _disc.nBound + _disc.nComp * j;
			for (unsigned int i = 0; i < _disc.nComp; ++i)
			{
				const unsigned int offsetBound = _disc.boundOffset[j * _disc.nComp + i];

				// Surface diffusion contribution in liquid phase
				if (_parDepSurfDiffusion[j])
				{
					// Full cell before and after current cell is required
					lowerBandwidth = std::max(lowerBandwidth, cellSize + i);
					upperBandwidth = std::max(upperBandwidth, 2 * cellSize - i - 1);
				}
				else
				{
					// Only to same component in previous cell and last bound state in next cell
					lowerBandwidth = std::max(lowerBandwidth, cellSize);
					upperBandwidth = std::max(upperBandwidth, cellSize - i - 1 + _disc.nComp + offsetBound + nBound[i]);
				}
			}

			int const* const rqs = _binding[j]->reactionQuasiStationarity();
			for (unsigned int k = 0; k < _disc.strideBound[j]; ++k)
			{
				// Skip bound states without surface diffusion (i.e., rapid-equilibrium)
				if (rqs[k])
					continue;

				if (_parDepSurfDiffusion[j])
				{
					// Full cell before and after current cell is required
					lowerBandwidth = std::max(lowerBandwidth, cellSize + _disc.nComp + k);
					upperBandwidth = std::max(upperBandwidth, cellSize + _disc.strideBound[j] - k - 1);
				}
				// Else: Plain surface diffusion -> same element in previous and next cell
			}
		}

		LOG(Debug) << "Jacobian bandwidth particle type " << j << ": " << lowerBandwidth << "+1+" << upperBandwidth;

		for (unsigned int i = 0; i < _disc.nCol; ++i)
		{
			ptrJac[i].resize(_disc.nParCell[j] * cellSize, lowerBandwidth, upperBandwidth);
			ptrJacDisc[i].resize(_disc.nParCell[j] * cellSize, lowerBandwidth, upperBandwidth);
		}
	}

	_jacPF = new linalg::DoubleSparseMatrix[_disc.nCol * _disc.nParType];
	_jacFP = new linalg::DoubleSparseMatrix[_disc.nCol * _disc.nParType];
	for (unsigned int i = 0; i < _disc.nCol * _disc.nParType; ++i)
	{
		_jacPF[i].resize(_disc.nComp);
		const int type = i / _disc.nCol;

		int nonZeroFP = _disc.nComp;
		if (_hasSurfaceDiffusion[type] && _binding[type]->hasQuasiStationaryReactions() && (_disc.nParCell[type] > 1))
		{
			// Contribution of surface diffusion gradient
			nonZeroFP += 2 * _disc.strideBound[type];
			if (_parDepSurfDiffusion[type])
			{
				// Contribution of nonlinear surface diffusion coefficient
				nonZeroFP += _parDepSurfDiffusion[type]->jacobianElementsPerRowCombined() * _disc.strideBound[type];
			}
		}

		_jacFP[i].resize(nonZeroFP);
	}

	_jacCF.resize(_disc.nComp * _disc.nCol * _disc.nParType);
	_jacFC.resize(_disc.nComp * _disc.nCol * _disc.nParType);

	_discParFlux.resize(sizeof(active) * _disc.nComp);

	// Set whether analytic Jacobian is used
	useAnalyticJacobian(analyticJac);

	return transportSuccess && parSurfDiffDepConfSuccess && bindingConfSuccess && reactionConfSuccess;
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::configure(IParameterProvider& paramProvider)
{
	_parameters.clear();

	const bool transportSuccess = _convDispOp.configure(_unitOpIdx, paramProvider, _parameters);

	if (_filmDiffDep)
	{
		paramProvider.pushScope("particle_type_000");
		const bool filmDepSuccess = _filmDiffDep->configure(paramProvider, _unitOpIdx, ParTypeIndep, BoundStateIndep, "FILM_DIFFUSION_DEP");
		paramProvider.popScope();
		if (!filmDepSuccess)
			throw InvalidParameterException("Failed to configure film diffusion parameter dependency (FILM_DIFFUSION_DEP)");
	}

	// Read geometry parameters
	_colPorosity = paramProvider.getDouble("COL_POROSITY");

	_singleParRadius = true;
	_singleParPorosity = true;
	_singleParCoreRadius = true;
	_parRadius = std::vector<active>(_disc.nParType, 0.0);
	_parCoreRadius = std::vector<active>(_disc.nParType, 0.0);
	_parPorosity = std::vector<active>(_disc.nParType, 0.0);

	for (int parType = 0; parType < _disc.nParType; parType++)
	{
		paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType));

		_parRadius[parType] = paramProvider.getDouble("PAR_RADIUS");

		if (paramProvider.exists("PAR_RADIUS_PARTYPE_DEPENDENT"))
			_singleParRadius = !paramProvider.getBool("PAR_RADIUS_PARTYPE_DEPENDENT");

		if (_singleParRadius && parType == 0)
			_parameters[makeParamId(hashStringRuntime("PAR_RADIUS"), _unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parRadius[parType];
		else if (!_singleParRadius)
			_parameters[makeParamId(hashStringRuntime("PAR_RADIUS"), _unitOpIdx, CompIndep, parType, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parRadius[parType];

		if (paramProvider.exists("PAR_CORERADIUS"))
		{
			_parCoreRadius[parType] = paramProvider.getDouble("PAR_CORERADIUS");

			if (paramProvider.exists("PAR_CORERADIUS_PARTYPE_DEPENDENT"))
				_singleParCoreRadius = !paramProvider.getBool("PAR_CORERADIUS_PARTYPE_DEPENDENT");

			if (_singleParCoreRadius && parType == 0)
				_parameters[makeParamId(hashStringRuntime("PAR_CORERADIUS"), _unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parCoreRadius[parType];
			else if (!_singleParCoreRadius)
				_parameters[makeParamId(hashStringRuntime("PAR_CORERADIUS"), _unitOpIdx, CompIndep, parType, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parCoreRadius[parType];
		}
		else
			_parCoreRadius[parType] = 0.0;

		_parPorosity[parType] = paramProvider.getDouble("PAR_POROSITY");

		if (paramProvider.exists("PAR_POROSITY_PARTYPE_DEPENDENT"))
			_singleParPorosity = !paramProvider.getBool("PAR_POROSITY_PARTYPE_DEPENDENT");

		if (_singleParPorosity && parType == 0)
			_parameters[makeParamId(hashStringRuntime("PAR_POROSITY"), _unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parPorosity[parType];
		else if (!_singleParPorosity)
			_parameters[makeParamId(hashStringRuntime("PAR_POROSITY"), _unitOpIdx, CompIndep, parType, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parPorosity[parType];

		const double parRadius = static_cast<double>(_parRadius[parType]);
		if (!(parRadius > 0.0))
			throw InvalidParameterException("Field PAR_RADIUS has to be positive, but is " + std::to_string(parRadius) + " for particle type " + std::to_string(parType));

		const double parCoreRadius = static_cast<double>(_parCoreRadius[parType]);
		if ((parCoreRadius < 0.0) || (parCoreRadius >= parRadius))
			throw InvalidParameterException("Field PAR_CORERADIUS has to be in [0, PAR_RADIUS), but is " + std::to_string(parCoreRadius) + " for particle type " + std::to_string(parType));

		const double parPorosity = static_cast<double>(_parPorosity[parType]);
		if (!(parPorosity > 0.0) || (parPorosity > 1.0))
			throw InvalidParameterException("Field PAR_POROSITY has to be in (0.0, 1.0], but is " + std::to_string(parPorosity) + " for particle type " + std::to_string(parType));

		paramProvider.popScope();
	}

	// Check whether PAR_TYPE_VOLFRAC is required or not
	if ((_disc.nParType > 1) && !paramProvider.exists("PAR_TYPE_VOLFRAC"))
		throw InvalidParameterException("The required parameter \"PAR_TYPE_VOLFRAC\" was not found");

	// Let PAR_TYPE_VOLFRAC default to 1.0 for backwards compatibility
	if (paramProvider.exists("PAR_TYPE_VOLFRAC"))
	{
		readScalarParameterOrArray(_parTypeVolFrac, paramProvider, "PAR_TYPE_VOLFRAC", 1);
		if (_parTypeVolFrac.size() == _disc.nParType)
		{
			_axiallyConstantParTypeVolFrac = true;

			// Expand to all axial cells
			_parTypeVolFrac.resize(_disc.nCol * _disc.nParType, 1.0);
			for (unsigned int i = 1; i < _disc.nCol; ++i)
				std::copy(_parTypeVolFrac.begin(), _parTypeVolFrac.begin() + _disc.nParType, _parTypeVolFrac.begin() + _disc.nParType * i);
		}
		else
			_axiallyConstantParTypeVolFrac = false;
	}
	else
	{
		_parTypeVolFrac.resize(_disc.nCol, 1.0);
		_axiallyConstantParTypeVolFrac = false;
	}

	// Check whether all sizes are matched
	if (_disc.nParType != _parRadius.size())
		throw InvalidParameterException("Number of elements in field PAR_RADIUS does not match number of particle types");
	if (_disc.nParType * _disc.nCol != _parTypeVolFrac.size())
		throw InvalidParameterException("Number of elements in field PAR_TYPE_VOLFRAC does not match number of particle types times number of axial cells");
	if (_disc.nParType != _parPorosity.size())
		throw InvalidParameterException("Number of elements in field PAR_POROSITY does not match number of particle types");
	if (_disc.nParType != _parCoreRadius.size())
		throw InvalidParameterException("Number of elements in field PAR_CORERADIUS does not match number of particle types");

	// A single volume fraction is a fraction of the solid phase, so it is in [0, 1] on its own.
	// The sum below does not imply this, since it is also met by entries that cancel each other.
	for (std::size_t i = 0; i < _parTypeVolFrac.size(); ++i)
	{
		const double volFrac = static_cast<double>(_parTypeVolFrac[i]);
		if ((volFrac < 0.0) || (volFrac > 1.0))
			throw InvalidParameterException("Field PAR_TYPE_VOLFRAC has to be in [0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(volFrac));
	}

	// Check that particle volume fractions sum to 1.0
	for (unsigned int i = 0; i < _disc.nCol; ++i)
	{
		const double volFracSum = std::accumulate(_parTypeVolFrac.begin() + i * _disc.nParType, _parTypeVolFrac.begin() + (i+1) * _disc.nParType, 0.0,
			[](double a, const active& b) -> double { return a + static_cast<double>(b); });
		if (std::abs(1.0 - volFracSum) > 1e-10)
			throw InvalidParameterException("Sum of field PAR_TYPE_VOLFRAC differs from 1.0 (is " + std::to_string(volFracSum) + ") in axial cell " + std::to_string(i));
	}

	// Read vectorial parameters (which may also be section dependent; transport)
	// The particle types append to these fields, so a reconfiguration starts over
	_filmDiffusion.clear();
	_parDiffusion.clear();
	_parSurfDiffusion.clear();
	_poreAccessFactor.clear();

	for (int parType = 0; parType < _disc.nParType; parType++)
	{
		paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType));

		bool filmDiffParTypeDep = paramProvider.exists("FILM_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getInt("FILM_DIFFUSION_PARTYPE_DEPENDENT") : true;
		MultiplexMode tmpMode = parType > 0 ? _filmDiffusionMode : MultiplexMode::Independent;
		_filmDiffusionMode = readAndRegisterMultiplexCompSecParam(paramProvider, _parameters, _filmDiffusion, "FILM_DIFFUSION", _disc.nComp, parType, filmDiffParTypeDep, _unitOpIdx, _filmDiffusion.size());
		if (parType > 0 && tmpMode != _filmDiffusionMode)
			throw InvalidParameterException("Inconsistent film diffusion multiplex mode accross particle types " + std::to_string(parType - 1) + " and " + std::to_string(parType));

		bool parDiffParTypeDep = paramProvider.exists("PORE_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getInt("PORE_DIFFUSION_PARTYPE_DEPENDENT") : true;
		if (parType > 0)
			tmpMode = _parDiffusionMode;
		_parDiffusionMode = readAndRegisterMultiplexCompSecParam(paramProvider, _parameters, _parDiffusion, "PORE_DIFFUSION", _disc.nComp, parType, parDiffParTypeDep, _unitOpIdx, _parDiffusion.size());
		if (parType > 0 && tmpMode != _parDiffusionMode)
			throw InvalidParameterException("Inconsistent pore diffusion multiplex mode accross particle types " + std::to_string(parType - 1) + " and " + std::to_string(parType));

		if (paramProvider.exists("SURFACE_DIFFUSION"))
		{
			bool surfDiffParTypeDep = paramProvider.exists("SURFACE_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getInt("SURFACE_DIFFUSION_PARTYPE_DEPENDENT") : true;
			if (parType > 0)
				tmpMode = _parSurfDiffusionMode;
			_parSurfDiffusionMode = readAndRegisterMultiplexBndCompSecParam(paramProvider, _parameters, _parSurfDiffusion, "SURFACE_DIFFUSION", _disc.nComp, _disc.strideBound[parType], _disc.nBound + parType * _disc.nComp, parType, surfDiffParTypeDep, _unitOpIdx, _parSurfDiffusion.size(), _disc.nBoundBeforeType[parType]);
			if (parType > 0 && tmpMode != _parSurfDiffusionMode)
				throw InvalidParameterException("Inconsistent surface diffusion multiplex mode accross particle types " + std::to_string(parType - 1) + " and " + std::to_string(parType));
		}
		else if (parType == 0)
		{
			_parSurfDiffusionMode = MultiplexMode::Component;
			_parSurfDiffusion.resize(_disc.strideBound[_disc.nParType], 0.0);
		}

		checkPoreAccessibilityMultiplex(paramProvider);
		if (paramProvider.exists("PORE_ACCESSIBILITY"))
		{
			if (parType > 0)
				tmpMode = _poreAccessFactorMode;
			bool poreAccessParTypeDep = paramProvider.exists("PORE_ACCESSIBILITY_PARTYPE_DEPENDENT") ? paramProvider.getBool("PORE_ACCESSIBILITY_PARTYPE_DEPENDENT") : true;
			_poreAccessFactorMode = readAndRegisterMultiplexCompSecParam(paramProvider, _parameters, _poreAccessFactor, "PORE_ACCESSIBILITY", _disc.nComp, parType, poreAccessParTypeDep, _unitOpIdx, _poreAccessFactor.size());
			if (parType > 0 && tmpMode != _poreAccessFactorMode)
				throw InvalidParameterException("Inconsistent pore access factor mode accross particle types " + std::to_string(parType - 1) + " and " + std::to_string(parType));
		}
		else if (parType == 0)
		{
			_poreAccessFactorMode = MultiplexMode::ComponentType;
			_poreAccessFactor = std::vector<cadet::active>(_disc.nComp * _disc.nParType, 1.0);
		}

		paramProvider.popScope();
	}

	bool parSurfDiffDepConfSuccess = true;
	if (_hasParDepSurfDiffusion)
	{
		paramProvider.pushScope("particle_type_000");

		if (_singleParDepSurfDiffusion && _parDepSurfDiffusion[0])
		{
			parSurfDiffDepConfSuccess = _parDepSurfDiffusion[0]->configure(paramProvider, _unitOpIdx, ParTypeIndep, "SURFACE_DIFFUSION");
		}
		else if (!_singleParDepSurfDiffusion)
		{
			for (unsigned int i = 0; i < _disc.nParType; ++i)
			{
				if (!_parDepSurfDiffusion[i])
					continue;

				parSurfDiffDepConfSuccess = _parDepSurfDiffusion[i]->configure(paramProvider, _unitOpIdx, i, "SURFACE_DIFFUSION") && parSurfDiffDepConfSuccess;
			}
		}
		paramProvider.popScope();
	}

	if ((_filmDiffusion.size() < _disc.nComp * _disc.nParType) || (_filmDiffusion.size() % (_disc.nComp * _disc.nParType) != 0))
		throw InvalidParameterException("Number of elements in field FILM_DIFFUSION is not a positive multiple of NCOMP * NPARTYPE (" + std::to_string(_disc.nComp * _disc.nParType) + ")");
	if ((_parDiffusion.size() < _disc.nComp * _disc.nParType) || (_parDiffusion.size() % (_disc.nComp * _disc.nParType) != 0))
		throw InvalidParameterException("Number of elements in field PORE_DIFFUSION is not a positive multiple of NCOMP * NPARTYPE (" + std::to_string(_disc.nComp * _disc.nParType) + ")");
	if ((_parSurfDiffusion.size() < _disc.strideBound[_disc.nParType]) || ((_disc.strideBound[_disc.nParType] > 0) && (_parSurfDiffusion.size() % _disc.strideBound[_disc.nParType] != 0)))
		throw InvalidParameterException("Number of elements in field SURFACE_DIFFUSION is not a positive multiple of NTOTALBND (" + std::to_string(_disc.strideBound[_disc.nParType]) + ")");
	if (_disc.nComp * _disc.nParType != _poreAccessFactor.size())
		throw InvalidParameterException("Number of elements in field PORE_ACCESSIBILITY differs from NCOMP * NPARTYPE (" + std::to_string(_disc.nComp * _disc.nParType) + ")");

	// The multiplex readers have expanded the fields over all particle types, components, bound
	// states and sections by now, so one pass over each covers every value the user has given
	for (std::size_t i = 0; i < _filmDiffusion.size(); ++i)
	{
		if (static_cast<double>(_filmDiffusion[i]) < 0.0)
			throw InvalidParameterException("Field FILM_DIFFUSION has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(static_cast<double>(_filmDiffusion[i])));
	}
	// The documentation gives PORE_DIFFUSION as > 0, but the field is read even when
	// HAS_PORE_DIFFUSION is 0, where a zero is the natural placeholder and is used by the shipped
	// reference configurations. Only a negative coefficient is rejected here.
	for (std::size_t i = 0; i < _parDiffusion.size(); ++i)
	{
		if (static_cast<double>(_parDiffusion[i]) < 0.0)
			throw InvalidParameterException("Field PORE_DIFFUSION has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(static_cast<double>(_parDiffusion[i])));
	}
	for (std::size_t i = 0; i < _parSurfDiffusion.size(); ++i)
	{
		if (static_cast<double>(_parSurfDiffusion[i]) < 0.0)
			throw InvalidParameterException("Field SURFACE_DIFFUSION has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(static_cast<double>(_parSurfDiffusion[i])));
	}
	for (std::size_t i = 0; i < _poreAccessFactor.size(); ++i)
	{
		const double val = static_cast<double>(_poreAccessFactor[i]);
		if (!(val > 0.0) || (val > 1.0))
			throw InvalidParameterException("Field PORE_ACCESSIBILITY has to be in (0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(val));
	}

	// Add parameters to map
	_parameters[makeParamId(hashString("COL_POROSITY"), _unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_colPorosity;

	if (_axiallyConstantParTypeVolFrac)
	{
		// Register only the first nParType items
		for (unsigned int i = 0; i < _disc.nParType; ++i)
			_parameters[makeParamId(hashString("PAR_TYPE_VOLFRAC"), _unitOpIdx, CompIndep, i, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parTypeVolFrac[i];
	}
	else
		registerParam2DArray(_parameters, _parTypeVolFrac, [=, this](bool multi, unsigned cell, unsigned int type) { return makeParamId(hashString("PAR_TYPE_VOLFRAC"), _unitOpIdx, CompIndep, type, BoundStateIndep, ReactionIndep, cell); }, _disc.nParType);

	// Calculate the particle radial discretization variables (_parCellSize, _parCenterRadius, etc.)
	updateRadialDisc();

	// Register initial conditions parameters
	registerParam1DArray(_parameters, _initC, [=, this](bool multi, unsigned int comp) { return makeParamId(hashString("INIT_C"), _unitOpIdx, comp, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep); });

	if (_singleBinding)
	{
		for (unsigned int c = 0; c < _disc.nComp; ++c)
			_parameters[makeParamId(hashString("INIT_CP"), _unitOpIdx, c, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_initCp[c];
	}
	else
		registerParam2DArray(_parameters, _initCp, [=, this](bool multi, unsigned int type, unsigned int comp) { return makeParamId(hashString("INIT_CP"), _unitOpIdx, comp, type, BoundStateIndep, ReactionIndep, SectionIndep); }, _disc.nComp);


	if (!_binding.empty())
	{
		const unsigned int maxBoundStates = *std::max_element(_disc.strideBound, _disc.strideBound + _disc.nParType);
		std::vector<ParameterId> initParams(maxBoundStates);

		if (_singleBinding)
		{
			_binding[0]->fillBoundPhaseInitialParameters(initParams.data(), _unitOpIdx, ParTypeIndep);

			active* const iq = _initCs.data() + _disc.nBoundBeforeType[0];
			for (unsigned int i = 0; i < _disc.strideBound[0]; ++i)
				_parameters[initParams[i]] = iq + i;
		}
		else
		{
			for (unsigned int type = 0; type < _disc.nParType; ++type)
			{
				_binding[type]->fillBoundPhaseInitialParameters(initParams.data(), _unitOpIdx, type);

				active* const iq = _initCs.data() + _disc.nBoundBeforeType[type];
				for (unsigned int i = 0; i < _disc.strideBound[type]; ++i)
					_parameters[initParams[i]] = iq + i;
			}
		}
	}

	// Reconfigure binding model
	bool bindingConfSuccess = true;
	if (!_binding.empty())
	{
		if (_singleBinding)
		{
			if (_binding[0] && _binding[0]->requiresConfiguration())
			{
				paramProvider.pushScope("particle_type_000");
				paramProvider.pushScope("adsorption");
				bindingConfSuccess = _binding[0]->configure(paramProvider, _unitOpIdx, ParTypeIndep);
				paramProvider.popScope();
				paramProvider.popScope();
			}
		}
		else
		{
			for (unsigned int type = 0; type < _disc.nParType; ++type)
			{
				if (!_binding[type] || !_binding[type]->requiresConfiguration())
					continue;

				paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(type).length(), '0') + std::to_string(type));
				paramProvider.pushScope("adsorption");
				bindingConfSuccess = bindingConfSuccess && _binding[type]->configure(paramProvider, _unitOpIdx, type);
				paramProvider.popScope();
				paramProvider.popScope();
			}
		}
	}

	// Reconfigure reaction model
	bool dynReactionConfSuccess = true;
			if (paramProvider.exists("NREAC_LIQUID"))
				dynReactionConfSuccess = _reaction.configure("liquid", 0, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;


			for (unsigned int par = 0; par < _disc.nParType; par++)
			{
				char particleScope[32];
				snprintf(particleScope, sizeof(particleScope), "particle_type_%03d", par);

				if (paramProvider.exists(particleScope))
				{
					paramProvider.pushScope(particleScope);
					if (paramProvider.exists("NREAC_CROSS_PHASE"))
						dynReactionConfSuccess = _reacParticle[par]->configure("cross_phase", par, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;
					if (paramProvider.exists("NREAC_LIQUID"))
						dynReactionConfSuccess = _reacParticle[par]->configure("liquid", par, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;
					if (paramProvider.exists("NREAC_SOLID"))
						dynReactionConfSuccess = _reacParticle[par]->configure("solid", par, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;


			paramProvider.popScope();
		}
	}

	return transportSuccess && parSurfDiffDepConfSuccess && bindingConfSuccess && dynReactionConfSuccess;
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::threadLocalMemorySize() const CADET_NOEXCEPT
{
	LinearMemorySizer lms;

	// Memory for residualImpl()
	for (unsigned int i = 0; i < _disc.nParType; ++i)
	{
		if (_binding[i] && _binding[i]->requiresWorkspace())
			lms.fitBlock(_binding[i]->workspaceSize(_disc.nComp, _disc.strideBound[i], _disc.nBound + i * _disc.nComp));

		// Reactions in particle
		_reacParticle[i]->setWorkspaceRequirements("cross_phase",  _disc.nComp, _disc.strideBound[i], lms);
		_reacParticle[i]->setWorkspaceRequirements("liquid", _disc.nComp, _disc.strideBound[i], lms);
		_reacParticle[i]->setWorkspaceRequirements("solid",  _disc.nComp, _disc.strideBound[i], lms);
	}
	// Reactions in liquid bulk
	_reaction.setWorkspaceRequirements("liquid", _disc.nComp, 0, lms);
			

	const unsigned int maxStrideBound = *std::max_element(_disc.strideBound, _disc.strideBound + _disc.nParType);
	lms.add<active>(_disc.nComp + maxStrideBound);
	lms.add<double>((maxStrideBound + _disc.nComp) * (maxStrideBound + _disc.nComp));

	lms.commit();
	const std::size_t resImplSize = lms.bufferSize();

	// Memory for consistentInitialState()
	lms.add<double>(_nonlinearSolver->workspaceSize(_disc.nComp + maxStrideBound) * sizeof(double));
	lms.add<double>(_disc.nComp + maxStrideBound);
	lms.add<double>(_disc.nComp + maxStrideBound);
	lms.add<double>(_disc.nComp + maxStrideBound);
	lms.add<double>((_disc.nComp + maxStrideBound) * (_disc.nComp + maxStrideBound));
	lms.add<double>(_disc.nComp);

	lms.addBlock(resImplSize);
	lms.commit();

	// Memory for consistentInitialSensitivity
	lms.add<double>(_disc.nComp + maxStrideBound);
	lms.add<double>(maxStrideBound);
	lms.commit();

	return lms.bufferSize();
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::numAdDirsForJacobian() const CADET_NOEXCEPT
{
	// We need as many directions as the highest bandwidth of the diagonal blocks:
	// The bandwidth of the column block depends on the size of the WENO stencil, whereas
	// the bandwidth of the particle blocks are given by the number of components and bound states.

	// Get maximum stride of particle type blocks
	int maxStride = 0;
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		maxStride = std::max(maxStride, _jacP[type * _disc.nCol].stride());
	}

	return std::max(_convDispOp.requiredADdirs(), maxStride);
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::useAnalyticJacobian(const bool analyticJac)
{
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
	_analyticJac = analyticJac;
	if (!_analyticJac)
		_jacobianAdDirs = numAdDirsForJacobian();
	else
		_jacobianAdDirs = 0;
#else
	// If CADET_CHECK_ANALYTIC_JACOBIAN is active, we always enable AD for comparison and use it in simulation
	_analyticJac = false;
	_jacobianAdDirs = numAdDirsForJacobian();
#endif
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setSectionTimes(double const* secTimes, bool const* secContinuity, unsigned int nSections)
{
	_convDispOp.checkSectionDependentParameters(nSections, _unitOpIdx);

	// The multiplex readers have expanded the fields over all particle types by now
	checkSectionDependentField("FILM_DIFFUSION", _filmDiffusion.size(), _disc.nComp * _disc.nParType, nSections);
	checkSectionDependentField("PORE_DIFFUSION", _parDiffusion.size(), _disc.nComp * _disc.nParType, nSections);
	checkSectionDependentField("SURFACE_DIFFUSION", _parSurfDiffusion.size(), _disc.strideBound[_disc.nParType], nSections);
	checkSectionDependentField("PORE_ACCESSIBILITY", _poreAccessFactor.size(), _disc.nComp * _disc.nParType, nSections);
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx, const ConstSimulationState& simState, const AdJacobianParams& adJac)
{
	// Setup flux Jacobian blocks at the beginning of the simulation or in case of
	// section dependent film or particle diffusion coefficients
	if ((secIdx == 0) || isSectionDependent(_filmDiffusionMode) || isSectionDependent(_parDiffusionMode) || isSectionDependent(_parSurfDiffusionMode))
		assembleOffdiagJac(t, secIdx, simState.vecStateY);

	// AxialConvectionDispersionOperator updates the velocity and the flow direction
	_convDispOp.notifyDiscontinuousSectionTransition(t, secIdx, adJac);

	updateInletJacobian();
}

/**
 * @brief Rebuilds the matrix connecting the inlet DOFs to the inlet adjacent column cells
 * @details The entries of this block scale with the current interstitial velocity, so the block has
 *          to be rebuilt whenever the velocity changes: at a section transition, and, for dynamic
 *          flow rates, on every call of setFlowRates() within a section. A stale block does not only
 *          degrade the Newton matrix, it enters multiplyWithJacobian() and thereby the forward
 *          sensitivity residual directly, where the error does not cancel out.
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::updateInletJacobian() CADET_NOEXCEPT
{
	Indexer idxr(_disc);

	// Setup the matrix connecting inlet DOFs to first column cells
	_jacInlet.clear();
	const double v = _convDispOp.inletJacobianFactor();

	if (_convDispOp.forwardFlow())
	{
		// Forwards flow

		// Place entries for inlet DOF to first column cell conversion
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			_jacInlet.addElement(comp * idxr.strideColComp(), comp, -v);
	}
	else
	{
		// Backwards flow

		// Place entries for inlet DOF to last column cell conversion
		const unsigned int offset = (_disc.nCol - 1) * idxr.strideColCell();
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			_jacInlet.addElement(offset + comp * idxr.strideColComp(), comp, v);
	}
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setFlowRates(active const* in, active const* out) CADET_NOEXCEPT
{
	_convDispOp.setFlowRates(in[0], out[0], _colPorosity);

	// Dynamic flow rates change the velocity within a time section, which the inlet Jacobian
	// block scales with
	updateInletJacobian();
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::reportSolution(ISolutionRecorder& recorder, double const* const solution) const
{
	Exporter expr(_disc, *this, solution);
	recorder.beginUnitOperation(_unitOpIdx, *this, expr);
	recorder.endUnitOperation();
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::reportSolutionStructure(ISolutionRecorder& recorder) const
{
	Exporter expr(_disc, *this, nullptr);
	recorder.unitOperationStructure(_unitOpIdx, *this, expr);
}


template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::requiredADdirs() const CADET_NOEXCEPT
{
	const unsigned int numDirsBinding = maxBindingAdDirs();
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
	return numDirsBinding + _jacobianAdDirs;
#else
	// If CADET_CHECK_ANALYTIC_JACOBIAN is active, we always need the AD directions for the Jacobian
	return numDirsBinding + numAdDirsForJacobian();
#endif
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::prepareADvectors(const AdJacobianParams& adJac) const
{
	// Early out if AD is disabled
	if (!adJac.adY)
		return;

	Indexer idxr(_disc);

	// Column block
	_convDispOp.prepareADvectors(adJac);

	// Particle blocks
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		const unsigned int lowerParBandwidth = _jacP[type * _disc.nCol].lowerBandwidth();
		const unsigned int upperParBandwidth = _jacP[type * _disc.nCol].upperBandwidth();

		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			ad::prepareAdVectorSeedsForBandMatrix(adJac.adY + idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{pblk}), adJac.adDirOffset, idxr.strideParBlock(type), lowerParBandwidth, upperParBandwidth, lowerParBandwidth);
		}
	}
}

/**
 * @brief Extracts the system Jacobian from band compressed AD seed vectors
 * @param [in] adRes Residual vector of AD datatypes with band compressed seed vectors
 * @param [in] adDirOffset Number of AD directions used for non-Jacobian purposes (e.g., parameter sensitivities)
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::extractJacobianFromAD(active const* const adRes, unsigned int adDirOffset)
{
	Indexer idxr(_disc);

	// Column
	_convDispOp.extractJacobianFromAD(adRes, adDirOffset);

	// Particles
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			linalg::BandMatrix& jacMat = _jacP[_disc.nCol * type + pblk];
			ad::extractBandedJacobianFromAd(adRes + idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{pblk}), adDirOffset, jacMat.lowerBandwidth(), jacMat);
		}
	}
}

#ifdef CADET_CHECK_ANALYTIC_JACOBIAN

/**
 * @brief Compares the analytical Jacobian with a Jacobian derived by AD
 * @details The analytical Jacobian is assumed to be stored in the corresponding band matrices.
 * @param [in] adRes Residual vector of AD datatypes with band compressed seed vectors
 * @param [in] adDirOffset Number of AD directions used for non-Jacobian purposes (e.g., parameter sensitivities)
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::checkAnalyticJacobianAgainstAd(active const* const adRes, unsigned int adDirOffset) const
{
	Indexer idxr(_disc);

	LOG(Debug) << "AD dir offset: " << adDirOffset << " DiagDirCol: " << _convDispOp.jacobian().lowerBandwidth() << " DiagDirPar: " << _jacP[0].lowerBandwidth();

	// Column
	const double maxDiffCol = _convDispOp.checkAnalyticJacobianAgainstAd(adRes, adDirOffset);

	// Particles
	double maxDiffPar = 0.0;
	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			linalg::BandMatrix& jacMat = _jacP[_disc.nCol * type + pblk];
			const double localDiff = ad::compareBandedJacobianWithAd(adRes + idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{pblk}), adDirOffset, jacMat.lowerBandwidth(), jacMat);
			LOG(Debug) << "-> Par type " << type << " block " << pblk << " diff: " << localDiff;
			maxDiffPar = std::max(maxDiffPar, localDiff);
		}
	}
}

#endif

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidual);

	// Evaluate residual do not compute Jacobian or parameter sensitivities
	return residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::jacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidual);

	_factorizeJacobian = true;

	if (_analyticJac)
	{
		// Variable surface diffusion requires reassembly of flux particle Jacobians
		if (_hasParDepSurfDiffusion)
			assembleOffdiagJacFluxParticle(simTime.t, simTime.secIdx, simState.vecStateY);
		
		  return residualImpl<double, double, double, true, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
	}
	else
		return residualWithJacobian(simTime, ConstSimulationState{ simState.vecStateY, nullptr }, nullptr, adJac, threadLocalMem);
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::residualWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidual);

	// Evaluate residual, use AD for Jacobian if required but do not evaluate parameter derivatives
	return residual(simTime, simState, res, adJac, threadLocalMem, true, false);
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res,
	const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem, bool updateJacobian, bool paramSensitivity)
{
	if (updateJacobian)
	{
		_factorizeJacobian = true;

		// Variable surface diffusion requires reassembly of flux particle Jacobians
		if (_hasParDepSurfDiffusion)
			assembleOffdiagJacFluxParticle(simTime.t, simTime.secIdx, simState.vecStateY);

#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
		if (_analyticJac)
		{
			if (paramSensitivity)
			{
				const int retCode = residualImpl<double, active, active, true>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

				// Copy AD residuals to original residuals vector
				if (res)
					ad::copyFromAd(adJac.adRes, res, numDofs());

				return retCode;
			}
			else
				return residualImpl<double, double, double, true>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
		}
		else
		{
			// Compute Jacobian via AD

			// Copy over state vector to AD state vector (without changing directional values to keep seed vectors)
			// and initialize residuals with zero (also resetting directional values)
			ad::copyToAd(simState.vecStateY, adJac.adY, numDofs());
			// @todo Check if this is necessary
			ad::resetAd(adJac.adRes, numDofs());

			// Evaluate with AD enabled
			int retCode = 0;
			if (paramSensitivity)
				retCode = residualImpl<active, active, active, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);
			else
				retCode = residualImpl<active, active, double, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

			// Copy AD residuals to original residuals vector
			if (res)
				ad::copyFromAd(adJac.adRes, res, numDofs());

			// Extract Jacobian
			extractJacobianFromAD(adJac.adRes, adJac.adDirOffset);

			return retCode;
		}
#else
		// Compute Jacobian via AD

		// Copy over state vector to AD state vector (without changing directional values to keep seed vectors)
		// and initialize residuals with zero (also resetting directional values)
		ad::copyToAd(simState.vecStateY, adJac.adY, numDofs());
		// @todo Check if this is necessary
		ad::resetAd(adJac.adRes, numDofs());

		// Evaluate with AD enabled
		int retCode = 0;
		if (paramSensitivity)
			retCode = residualImpl<active, active, active, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);
		else
			retCode = residualImpl<active, active, double, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

		// Only do comparison if we have a residuals vector (which is not always the case)
		if (res)
		{
			// Evaluate with analytical Jacobian which is stored in the band matrices
			retCode = residualImpl<double, double, double, true>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);

			// Compare AD with anaytic Jacobian
			checkAnalyticJacobianAgainstAd(adJac.adRes, adJac.adDirOffset);
		}

		// Extract Jacobian
		extractJacobianFromAD(adJac.adRes, adJac.adDirOffset);

		return retCode;
#endif
	}
	else
	{
		if (paramSensitivity)
		{
			// initialize residuals with zero
			// @todo Check if this is necessary
			ad::resetAd(adJac.adRes, numDofs());

			const int retCode = residualImpl<double, active, active, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

			// Copy AD residuals to original residuals vector
			if (res)
				ad::copyFromAd(adJac.adRes, res, numDofs());

			return retCode;
		}
		else
			return residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
	}
}

template <typename ConvDispOperator>
template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes>
int GeneralRateModelFV<ConvDispOperator>::residualImpl(double t, unsigned int secIdx, StateType const* const y, double const* const yDot, ResidualType* const res, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_START(_timerResidualPar);

#ifdef CADET_PARALLELIZE
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nCol * _disc.nParType + 1), [&](std::size_t pblk)
#else
	for (unsigned int pblk = 0; pblk < _disc.nCol * _disc.nParType + 1; ++pblk)
#endif
	{
		if (cadet_unlikely(pblk == 0))
			residualBulk<StateType, ResidualType, ParamType, wantJac, wantRes>(t, secIdx, y, yDot, res, threadLocalMem);
		else
		{
			const unsigned int type = (pblk - 1) / _disc.nCol;
			const unsigned int par = (pblk - 1) % _disc.nCol;
			residualParticle<StateType, ResidualType, ParamType, wantJac, wantRes>(t, type, par, secIdx, y, yDot, res, threadLocalMem);
		}
	} CADET_PARFOR_END;

	BENCH_STOP(_timerResidualPar);

	if (!wantRes)
		return 0;

	residualFlux<StateType, ResidualType, ParamType>(t, secIdx, y, yDot, res);

	// Handle inlet DOFs, which are simply copied to res
	for (unsigned int i = 0; i < _disc.nComp; ++i)
	{
		res[i] = y[i];
	}

	return 0;
}

template <typename ConvDispOperator>
template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes>
int GeneralRateModelFV<ConvDispOperator>::residualBulk(double t, unsigned int secIdx, StateType const* yBase, double const* yDotBase, ResidualType* resBase, util::ThreadLocalStorage& threadLocalMem)
{
	if (wantRes)
		_convDispOp.residual(*this, t, secIdx, yBase, yDotBase, resBase, wantJac, typename ParamSens<ParamType>::enabled());
	else
		_convDispOp.jacobian(*this, t, secIdx, yBase, nullptr, nullptr);

	// Get offsets
	Indexer idxr(_disc);
	StateType const* y = yBase + idxr.offsetC();
	ResidualType* res = resBase + idxr.offsetC();
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();

	for (unsigned int col = 0; col < _disc.nCol; ++col, y += idxr.strideColCell(), res += idxr.strideColCell())
	{
		const ColumnPosition colPos{ (0.5 + static_cast<double>(col)) / static_cast<double>(_disc.nCol), 0.0, 0.0 };

		for (auto i = 0; i < _reaction.getDynReactionVector("liquid").size(); i++)
		{
			if (!_reaction.getDynReactionVector("liquid")[i])
				continue;

			if (wantRes)
				_reaction.getDynReactionVector("liquid")[i]->residualFluxAdd(t, secIdx, colPos, _disc.nComp, y, res, -1.0, tlmAlloc);

			if (wantJac)
			{
				// static_cast should be sufficient here, but this statement is also analyzed when wantJac = false
				_reaction.getDynReactionVector("liquid")[i]->analyticJacobianAdd(t, secIdx, colPos, _disc.nComp, reinterpret_cast<double const*>(y), -1.0, _convDispOp.jacobian().row(col * idxr.strideColCell()), tlmAlloc);
			}
		}
	}

	return 0;
}

template <typename ConvDispOperator>
template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes>
int GeneralRateModelFV<ConvDispOperator>::residualParticle(double t, unsigned int parType, unsigned int colCell, unsigned int secIdx, StateType const* yBase,
	double const* yDotBase, ResidualType* resBase, util::ThreadLocalStorage& threadLocalMem)
{

	Indexer idxr(_disc);

	// Go to the particle block of the given column cell
	StateType const* y = yBase + idxr.offsetCp(ParticleTypeIndex{parType}, ParticleIndex{colCell});
	double const* yDot = (wantRes && yDotBase) ? yDotBase + idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ colCell }) : nullptr;
	ResidualType* res = wantRes ? resBase + idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ colCell }) : nullptr;

	LinearBufferAllocator tlmAlloc = threadLocalMem.get();

	// Prepare parameter
	active const* const parDiff = getPartypeSecDependentCompSlice(_parDiffusion, _parDiffusionMode, _disc.nParType, _disc.nComp, parType, secIdx);
	active const* const parSurfDiff = getPartypeSecDependentBndSlice(_parSurfDiffusion, _parSurfDiffusionMode, _disc.nParType, _disc.strideBound, parType, secIdx);

	// Midpoint of current column cell (z coordinate) - needed in externally dependent adsorption kinetic
	const double z = _convDispOp.relativeCoordinate(colCell);

	// Reset Jacobian
	if (wantJac)
		_jacP[_disc.nCol * parType + colCell].setAll(0.0);

	// The RowIterator is always centered on the main diagonal.
	// This means that jac[0] is the main diagonal, jac[-1] is the first lower diagonal,
	// and jac[1] is the first upper diagonal. We can also access the rows from left to
	// right beginning with the last lower diagonal moving towards the main diagonal and
	// continuing to the last upper diagonal by using the native() method.
	linalg::BandMatrix::RowIterator jac = _jacP[_disc.nCol * parType + colCell].row(0);

	active const* const outerSurfPerVol = _parOuterSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];
	active const* const innerSurfPerVol = _parInnerSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];
	active const* const parCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[parType];

	int const* const qsReaction = _binding[parType]->reactionQuasiStationarity();
	const parts::cell::CellParameters cellResParams = makeCellResidualParams(parType, qsReaction);

	// Loop over particle cells
	for (unsigned int par = 0; par < _disc.nParCell[parType]; ++par)
	{
		const ColumnPosition colPos{z, 0.0, static_cast<double>(parCenterRadius[par]) / static_cast<double>(_parRadius[parType])};

		// Handle time derivatives, binding, dynamic reactions
		if (wantRes)
			parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, linalg::BandMatrix::RowIterator, wantJac, true>(
				t, secIdx, colPos, y, yDotBase ? yDot : nullptr, res, jac, cellResParams, tlmAlloc
			);
		else
			parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, linalg::BandMatrix::RowIterator, wantJac, false, false>(
				t, secIdx, colPos, y, yDotBase ? yDot : nullptr, res, jac, cellResParams, tlmAlloc
			);

		// We still need to handle transport and quasi-stationary reactions

		// Geometry
		const ParamType outerAreaPerVolume = static_cast<ParamType>(outerSurfPerVol[par]);
		const ParamType innerAreaPerVolume = static_cast<ParamType>(innerSurfPerVol[par]);

		// Mobile phase
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp, ++y, ++jac)
		{
			const unsigned int nBound = _disc.nBound[_disc.nComp * parType + comp];
			const ParamType invBetaP = (1.0 - static_cast<ParamType>(_parPorosity[parType])) / (static_cast<ParamType>(_poreAccessFactor[_disc.nComp * parType + comp]) * static_cast<ParamType>(_parPorosity[parType]));

			const ParamType dp = static_cast<ParamType>(parDiff[comp]);

			// Add flow through outer surface
			// Note that inflow boundary conditions are handled in residualFlux().
			if (cadet_likely(par != 0))
			{
				// Difference between two cell-centers
				const ParamType dr = static_cast<ParamType>(parCenterRadius[par - 1]) - static_cast<ParamType>(parCenterRadius[par]);

				// Molecular diffusion contribution
				const ResidualType gradCp = (y[-idxr.strideParShell(parType)] - y[0]) / dr;
				if (wantRes)
					*res -= outerAreaPerVolume * dp * gradCp;

				// Surface diffusion contribution for quasi-stationary bound states
				if (cadet_unlikely(_hasSurfaceDiffusion[parType]))
				{
					if (cadet_unlikely(_parDepSurfDiffusion[parType]))
					{
						const auto dhLocal = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par]);
						const auto dhForeign = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par - 1]);

						for (unsigned int i = 0; i < nBound; ++i)
						{
							// Index explanation:
							//   - comp go back to beginning of liquid phase
							//   + strideParLiquid skip over liquid phase to solid phase
							//   + offsetBoundComp jump to component comp (skips all bound states of previous components)
							//   + i go to current bound state
							const int bndIdx = idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
							const int curIdx = idxr.strideParLiquid() - comp + bndIdx;
							const ResidualType gradQ = (y[-idxr.strideParShell(parType) + curIdx] - y[curIdx]) / dr;

							// Evaluate surface diffusion coefficient and apply weighted arithmetic mean
							const ParamType baseSurfDiff = static_cast<ParamType>(parSurfDiff[bndIdx]);
							const auto localSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
								colPos,
								baseSurfDiff,
								y - static_cast<int>(comp),
								y + idxr.strideParLiquid() - comp,
								bndIdx
							);
							const auto foreignSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
								{z, 0.0, static_cast<double>(parCenterRadius[par - 1]) / static_cast<double>(_parRadius[parType])},
								baseSurfDiff,
								y - idxr.strideParShell(parType) - static_cast<int>(comp),
								y - idxr.strideParShell(parType) + idxr.strideParLiquid() - comp,
								bndIdx
							);
							const auto surfDiff = (localSurfDiff * dhLocal + foreignSurfDiff * dhForeign) / (dhLocal + dhForeign);

							if (wantRes)
								*res -= outerAreaPerVolume * surfDiff * invBetaP * gradQ;
						}

						if (wantJac)
						{
							const double localInvBetaP = static_cast<double>(invBetaP);
							const double ouApV = static_cast<double>(outerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							// Liquid phase
							jac[0] += ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
							jac[-idxr.strideParShell(parType)] += -ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j-1)

							// Solid phase
							for (unsigned int i = 0; i < nBound; ++i)
							{
								// See above for explanation of curIdx value
								const int bndIdx = idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
								const int curIdx = idxr.strideParLiquid() - comp + bndIdx;
								const double gradQ = (static_cast<double>(y[-idxr.strideParShell(parType) + curIdx]) - static_cast<double>(y[curIdx])) / ldr;
								const double baseSurfDiff = static_cast<double>(parSurfDiff[bndIdx]);
								const double localSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
									colPos,
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - static_cast<int>(comp),
									reinterpret_cast<double const*>(y) + idxr.strideParLiquid() - comp,
									bndIdx
								);
								const double foreignSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
									{z, 0.0, static_cast<double>(parCenterRadius[par - 1]) / static_cast<double>(_parRadius[parType])},
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - idxr.strideParShell(parType) - static_cast<int>(comp),
									reinterpret_cast<double const*>(y) - idxr.strideParShell(parType) + idxr.strideParLiquid() - comp,
									bndIdx
								);
								const double denom = static_cast<double>(dhLocal) + static_cast<double>(dhForeign);
								const double surfDiff = (localSurfDiff * static_cast<double>(dhLocal) + foreignSurfDiff * static_cast<double>(dhForeign)) / denom;

								jac[curIdx] += ouApV * localInvBetaP * surfDiff / ldr; // dres / dq_i^(p,j)
								jac[-idxr.strideParShell(parType) + curIdx] += -ouApV * localInvBetaP * surfDiff / ldr; // dres / dq_i^(p,j-1)
								_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
									colPos,
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - static_cast<int>(comp),
									reinterpret_cast<double const*>(y) + idxr.strideParLiquid() - comp,
									bndIdx,
									-ouApV * localInvBetaP * gradQ * static_cast<double>(dhLocal) / denom,
									curIdx,
									jac
								);
								_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
									{z, 0.0, static_cast<double>(parCenterRadius[par - 1]) / static_cast<double>(_parRadius[parType])},
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - static_cast<int>(comp) - idxr.strideParShell(parType),
									reinterpret_cast<double const*>(y) + idxr.strideParLiquid() - comp - idxr.strideParShell(parType),
									bndIdx,
									-ouApV * localInvBetaP * gradQ * static_cast<double>(dhForeign) / denom,
									curIdx - idxr.strideParShell(parType),
									jac
								);
							}
						}
					}
					else
					{
						for (unsigned int i = 0; i < nBound; ++i)
						{
							// Index explanation:
							//   - comp go back to beginning of liquid phase
							//   + strideParLiquid skip over liquid phase to solid phase
							//   + offsetBoundComp jump to component comp (skips all bound states of previous components)
							//   + i go to current bound state
							const int curIdx = idxr.strideParLiquid() - comp + idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
							const ResidualType gradQ = (y[-idxr.strideParShell(parType) + curIdx] - y[curIdx]) / dr;
							if (wantRes)
								*res -= outerAreaPerVolume * static_cast<ParamType>(parSurfDiff[idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i]) * invBetaP * gradQ;
						}

						if (wantJac)
						{
							const double localInvBetaP = static_cast<double>(invBetaP);
							const double ouApV = static_cast<double>(outerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							// Liquid phase
							jac[0] += ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
							jac[-idxr.strideParShell(parType)] += -ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j-1)

							// Solid phase
							for (unsigned int i = 0; i < nBound; ++i)
							{
								// See above for explanation of curIdx value
								const int curIdx = idxr.strideParLiquid() - comp + idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
								jac[curIdx] += ouApV * localInvBetaP * static_cast<double>(parSurfDiff[idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i]) / ldr; // dres / dq_i^(p,j)
								jac[-idxr.strideParShell(parType) + curIdx] += -ouApV * localInvBetaP * static_cast<double>(parSurfDiff[idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i]) / ldr; // dres / dq_i^(p,j-1)
							}
						}
					}
				}
				else if (wantJac)
				{
					// No surface diffusion
					// Liquid phase
//					const double localInvBetaP = static_cast<double>(invBetaP);
					const double ouApV = static_cast<double>(outerAreaPerVolume);
					const double ldr = static_cast<double>(dr);

					jac[0] += ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
					jac[-idxr.strideParShell(parType)] += -ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j-1)
				}
			}

			// Add flow through inner surface
			// Note that this term vanishes for the most inner shell due to boundary conditions
			if (cadet_likely(par != _disc.nParCell[parType] - 1))
			{
				// Difference between two cell-centers
				const ParamType dr = static_cast<ParamType>(parCenterRadius[par]) - static_cast<ParamType>(parCenterRadius[par + 1]);

				// Molecular diffusion contribution
				const ResidualType gradCp = (y[0] - y[idxr.strideParShell(parType)]) / dr;
				if (wantRes)
					*res += innerAreaPerVolume * dp * gradCp;

				// Surface diffusion contribution
				if (cadet_unlikely(_hasSurfaceDiffusion[parType]))
				{
					if (cadet_unlikely(_parDepSurfDiffusion[parType]))
					{
						const auto dhLocal = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par]);
						const auto dhForeign = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par + 1]);

						for (unsigned int i = 0; i < nBound; ++i)
						{
							// See above for explanation of curIdx value
							const int bndIdx = idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
							const int curIdx = idxr.strideParLiquid() - comp + bndIdx;
							const ResidualType gradQ = (y[curIdx] - y[idxr.strideParShell(parType) + curIdx]) / dr;

							// Evaluate surface diffusion coefficient and apply weighted arithmetic mean
							const ParamType baseSurfDiff = static_cast<ParamType>(parSurfDiff[bndIdx]);
							const auto localSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
								colPos,
								baseSurfDiff,
								y - static_cast<int>(comp),
								y + idxr.strideParLiquid() - comp,
								bndIdx
							);
							const auto foreignSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
								{z, 0.0, static_cast<double>(parCenterRadius[par + 1]) / static_cast<double>(_parRadius[parType])},
								baseSurfDiff,
								y + idxr.strideParShell(parType) - static_cast<int>(comp),
								y + idxr.strideParShell(parType) + idxr.strideParLiquid() - comp,
								bndIdx
							);
							const auto surfDiff = (localSurfDiff * dhLocal + foreignSurfDiff * dhForeign) / (dhLocal + dhForeign);

							if (wantRes)
								*res += innerAreaPerVolume * surfDiff * invBetaP * gradQ;
						}

						if (wantJac)
						{
							const double localInvBetaP = static_cast<double>(invBetaP);
							const double inApV = static_cast<double>(innerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							// Liquid phase
							jac[0] += inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
							jac[idxr.strideParShell(parType)] += -inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j+1)

							// Solid phase
							for (unsigned int i = 0; i < nBound; ++i)
							{
								// See above for explanation of curIdx value
								const int bndIdx = idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
								const int curIdx = idxr.strideParLiquid() - comp + bndIdx;
								const double gradQ = (static_cast<double>(y[curIdx]) - static_cast<double>(y[idxr.strideParShell(parType) + curIdx])) / ldr;
								const double baseSurfDiff = static_cast<double>(parSurfDiff[bndIdx]);
								const double localSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
									colPos,
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - static_cast<int>(comp),
									reinterpret_cast<double const*>(y) + idxr.strideParLiquid() - comp,
									bndIdx
								);
								const double foreignSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
									{z, 0.0, static_cast<double>(parCenterRadius[par + 1]) / static_cast<double>(_parRadius[parType])},
									baseSurfDiff,
									reinterpret_cast<double const*>(y) + idxr.strideParShell(parType) - static_cast<int>(comp),
									reinterpret_cast<double const*>(y) + idxr.strideParShell(parType) + idxr.strideParLiquid() - comp,
									bndIdx
								);
								const double denom = static_cast<double>(dhLocal) + static_cast<double>(dhForeign);
								const double lsd = (localSurfDiff * static_cast<double>(dhLocal) + foreignSurfDiff * static_cast<double>(dhForeign)) / denom;

								jac[curIdx] += inApV * localInvBetaP * lsd / ldr; // dres / dq_i^(p,j)
								jac[idxr.strideParShell(parType) + curIdx] += -inApV * localInvBetaP * lsd / ldr; // dres / dq_i^(p,j-1)
								_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
									colPos,
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - static_cast<int>(comp),
									reinterpret_cast<double const*>(y) + idxr.strideParLiquid() - comp,
									bndIdx,
									inApV * localInvBetaP * gradQ * static_cast<double>(dhLocal) / denom,
									curIdx,
									jac
								);
								_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
									{z, 0.0, static_cast<double>(parCenterRadius[par + 1]) / static_cast<double>(_parRadius[parType])},
									baseSurfDiff,
									reinterpret_cast<double const*>(y) - static_cast<int>(comp) + idxr.strideParShell(parType),
									reinterpret_cast<double const*>(y) + idxr.strideParLiquid() - comp + idxr.strideParShell(parType),
									bndIdx,
									inApV * localInvBetaP * gradQ * static_cast<double>(dhForeign) / denom,
									curIdx + idxr.strideParShell(parType),
									jac
								);
							}
						}
					}
					else
					{
						for (unsigned int i = 0; i < nBound; ++i)
						{
							// See above for explanation of curIdx value
							const unsigned int curIdx = idxr.strideParLiquid() - comp + idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
							const ResidualType gradQ = (y[curIdx] - y[idxr.strideParShell(parType) + curIdx]) / dr;
							if (wantRes)
								*res += innerAreaPerVolume * static_cast<ParamType>(parSurfDiff[idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i]) * invBetaP * gradQ;
						}

						if (wantJac)
						{
							const double localInvBetaP = static_cast<double>(invBetaP);
							const double inApV = static_cast<double>(innerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							// Liquid phase
							jac[0] += inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
							jac[idxr.strideParShell(parType)] += -inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j+1)

							// Solid phase
							for (unsigned int i = 0; i < nBound; ++i)
							{
								// See above for explanation of curIdx value
								const int curIdx = idxr.strideParLiquid() - comp + idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i;
								jac[curIdx] += inApV * localInvBetaP * static_cast<double>(parSurfDiff[idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i]) / ldr; // dres / dq_i^(p,j)
								jac[idxr.strideParShell(parType) + curIdx] += -inApV * localInvBetaP * static_cast<double>(parSurfDiff[idxr.offsetBoundComp(ParticleTypeIndex{parType}, ComponentIndex{comp}) + i]) / ldr; // dres / dq_i^(p,j-1)
							}
						}
					}
				}
				else if (wantJac)
				{
					// No surface diffusion
					// Liquid phase
//					const double localInvBetaP = static_cast<double>(invBetaP);
					const double inApV = static_cast<double>(innerAreaPerVolume);
					const double ldr = static_cast<double>(dr);

					jac[0] += inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
					jac[idxr.strideParShell(parType)] += -inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j+1)
				}
			}

			if (wantRes)
				res++;
		}

		// Solid phase
		if (cadet_unlikely(_hasSurfaceDiffusion[parType] && _binding[parType]->hasDynamicReactions()))
		{
			for (unsigned int bnd = 0; bnd < _disc.strideBound[parType]; ++bnd, ++res, ++y, ++jac)
			{
				// Skip quasi-stationary bound states
				if (qsReaction[bnd])
					continue;

				// Add flow through outer surface
				// Note that this term vanishes for the most outer shell due to boundary conditions
				if (cadet_likely(par != 0))
				{
					// Difference between two cell-centers
					const ParamType dr = static_cast<ParamType>(parCenterRadius[par - 1]) - static_cast<ParamType>(parCenterRadius[par]);

					const ResidualType gradQ = (y[-idxr.strideParShell(parType)] - y[0]) / dr;

					if (cadet_unlikely(_parDepSurfDiffusion[parType]))
					{
						const auto dhLocal = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par]);
						const auto dhForeign = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par - 1]);

						// Evaluate surface diffusion coefficient and apply weighted arithmetic mean
						const ParamType baseSurfDiff = static_cast<ParamType>(parSurfDiff[bnd]);
						const auto localSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
							colPos,
							baseSurfDiff,
							y - static_cast<int>(bnd) - idxr.strideParLiquid(),
							y - static_cast<int>(bnd),
							bnd
						);
						const auto foreignSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
							{z, 0.0, static_cast<double>(parCenterRadius[par - 1]) / static_cast<double>(_parRadius[parType])},
							baseSurfDiff,
							y - static_cast<int>(bnd) - idxr.strideParLiquid() - idxr.strideParShell(parType),
							y - static_cast<int>(bnd) - idxr.strideParShell(parType),
							bnd
						);
						const auto surfDiff = (localSurfDiff * dhLocal + foreignSurfDiff * dhForeign) / (dhLocal + dhForeign);

						if (wantRes)
							*res -= outerAreaPerVolume * surfDiff * gradQ;

						if (wantJac)
						{
							const double ouApV = static_cast<double>(outerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							const double denom = static_cast<double>(dhLocal) + static_cast<double>(dhForeign);
							const double lsd = static_cast<double>(surfDiff);

							jac[0] += ouApV * lsd / ldr; // dres / dq_i^(p,j)
							jac[-idxr.strideParShell(parType)] += -ouApV * lsd / ldr; // dres / dq_i^(p,j-1)

							_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
								colPos,
								static_cast<double>(baseSurfDiff),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd) - idxr.strideParLiquid(),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd),
								bnd,
								-ouApV * static_cast<double>(gradQ) * static_cast<double>(dhLocal) / denom,
								0,
								jac
							);
							_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
								{z, 0.0, static_cast<double>(parCenterRadius[par - 1]) / static_cast<double>(_parRadius[parType])},
								static_cast<double>(baseSurfDiff),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd) - idxr.strideParLiquid() - idxr.strideParShell(parType),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd) - idxr.strideParShell(parType),
								bnd,
								-ouApV * static_cast<double>(gradQ) * static_cast<double>(dhForeign) / denom,
								-idxr.strideParShell(parType),
								jac
							);
						}
					}
					else
					{
						if (wantRes)
							*res -= outerAreaPerVolume * static_cast<ParamType>(parSurfDiff[bnd]) * gradQ;

						if (wantJac)
						{
							const double ouApV = static_cast<double>(outerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							jac[0] += ouApV * static_cast<double>(parSurfDiff[bnd]) / ldr; // dres / dq_i^(p,j)
							jac[-idxr.strideParShell(parType)] += -ouApV * static_cast<double>(parSurfDiff[bnd]) / ldr; // dres / dq_i^(p,j-1)
						}
					}
				}

				// Add flow through inner surface
				// Note that this term vanishes for the most inner shell due to boundary conditions
				if (cadet_likely(par != _disc.nParCell[parType] - 1))
				{
					// Difference between two cell-centers
					const ParamType dr = static_cast<ParamType>(parCenterRadius[par]) - static_cast<ParamType>(parCenterRadius[par + 1]);

					const ResidualType gradQ = (y[0] - y[idxr.strideParShell(parType)]) / dr;

					if (cadet_unlikely(_parDepSurfDiffusion[parType]))
					{
						const auto dhLocal = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par]);
						const auto dhForeign = static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[parType] + par + 1]);

						// Evaluate surface diffusion coefficient and apply weighted arithmetic mean
						const ParamType baseSurfDiff = static_cast<ParamType>(parSurfDiff[bnd]);
						const auto localSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
							colPos,
							baseSurfDiff,
							y - static_cast<int>(bnd) - idxr.strideParLiquid(),
							y - static_cast<int>(bnd),
							bnd
						);
						const auto foreignSurfDiff = _parDepSurfDiffusion[parType]->combinedParameterSolid(
							{z, 0.0, static_cast<double>(parCenterRadius[par + 1]) / static_cast<double>(_parRadius[parType])},
							baseSurfDiff,
							y - static_cast<int>(bnd) - idxr.strideParLiquid() + idxr.strideParShell(parType),
							y - static_cast<int>(bnd) + idxr.strideParShell(parType),
							bnd
						);
						const auto surfDiff = (localSurfDiff * dhLocal + foreignSurfDiff * dhForeign) / (dhLocal + dhForeign);

						if (wantRes)
							*res += innerAreaPerVolume * surfDiff * gradQ;

						if (wantJac)
						{
							const double inApV = static_cast<double>(innerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							const double denom = static_cast<double>(dhLocal) + static_cast<double>(dhForeign);
							const double lsd = static_cast<double>(surfDiff);

							jac[0] += inApV * lsd / ldr; // dres / dq_i^(p,j)
							jac[idxr.strideParShell(parType)] += -inApV * lsd / ldr; // dres / dq_i^(p,j-1)

							_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
								colPos,
								static_cast<double>(baseSurfDiff),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd) - idxr.strideParLiquid(),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd),
								bnd,
								inApV * static_cast<double>(gradQ) * static_cast<double>(dhLocal) / denom,
								0,
								jac
							);
							_parDepSurfDiffusion[parType]->analyticJacobianCombinedAddSolid(
								{z, 0.0, static_cast<double>(parCenterRadius[par + 1]) / static_cast<double>(_parRadius[parType])},
								static_cast<double>(baseSurfDiff),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd) - idxr.strideParLiquid() + idxr.strideParShell(parType),
								reinterpret_cast<double const*>(y) - static_cast<int>(bnd) + idxr.strideParShell(parType),
								bnd,
								inApV * static_cast<double>(gradQ) * static_cast<double>(dhForeign) / denom,
								idxr.strideParShell(parType),
								jac
							);
						}
					}
					else
					{
						if (wantRes)
							*res += innerAreaPerVolume * static_cast<ParamType>(parSurfDiff[bnd]) * gradQ;

						if (wantJac)
						{
							const double inApV = static_cast<double>(innerAreaPerVolume);
							const double ldr = static_cast<double>(dr);

							jac[0] += inApV * static_cast<double>(parSurfDiff[bnd]) / ldr; // dres / dq_i^(p,j)
							jac[idxr.strideParShell(parType)] += -inApV * static_cast<double>(parSurfDiff[bnd]) / ldr; // dres / dq_i^(p,j-1)
						}
					}
				}
			}
		}
		else
		{
			// Advance pointers over solid phase
			if (wantRes)
				res += idxr.strideParBound(parType);
			y += idxr.strideParBound(parType);
			jac += idxr.strideParBound(parType);
		}

		// Advance yDot over particle shell
		if (yDot)
			yDot += idxr.strideParShell(parType);
	}
	return 0;
}

template <typename ConvDispOperator>
template <typename StateType, typename ResidualType, typename ParamType>
int GeneralRateModelFV<ConvDispOperator>::residualFlux(double t, unsigned int secIdx, StateType const* yBase, double const* yDotBase, ResidualType* resBase)
{
	Indexer idxr(_disc);

	const ParamType invBetaC = 1.0 / static_cast<ParamType>(_colPorosity) - 1.0;

	// Get offsets
	ResidualType* const resCol = resBase + idxr.offsetC();
	ResidualType* const resFlux = resBase + idxr.offsetJf();

	StateType const* const yCol = yBase + idxr.offsetC();
	StateType const* const yFlux = yBase + idxr.offsetJf();

	// J_f block (identity matrix), adds flux state to flux equation
	for (unsigned int i = 0; i < _disc.nComp * _disc.nCol * _disc.nParType; ++i)
		resFlux[i] = yFlux[i];

	// Discretized film diffusion kf for finite volumes
	ParamType* const kf_FV = _discParFlux.create<ParamType>(_disc.nComp);

	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		ResidualType* const resParType = resBase + idxr.offsetCp(ParticleTypeIndex{type});
		ResidualType* const resFluxType = resBase + idxr.offsetJf(ParticleTypeIndex{type});

		StateType const* const yParType = yBase + idxr.offsetCp(ParticleTypeIndex{type});
		StateType const* const yFluxType = yBase + idxr.offsetJf(ParticleTypeIndex{type});

		const ParamType epsP = static_cast<ParamType>(_parPorosity[type]);

		active const* const parDiff = getPartypeSecDependentCompSlice(_parDiffusion, _parDiffusionMode, _disc.nParType, _disc.nComp, type, secIdx);
		active const* const filmDiff = getPartypeSecDependentCompSlice(_filmDiffusion, _filmDiffusionMode, _disc.nParType, _disc.nComp, type, secIdx);

		const ParamType surfaceToVolumeRatio = _parGeomSurfToVol[type] / static_cast<ParamType>(_parRadius[type]);
		const ParamType outerAreaPerVolume = static_cast<ParamType>(_parOuterSurfAreaPerVolume[_disc.nParCellsBeforeType[type]]);

		const ParamType jacCF_val = invBetaC * surfaceToVolumeRatio;
		const ParamType jacPF_val = -outerAreaPerVolume / epsP;

		// J_{0,f} block, adds flux to column void / bulk volume equations
		for (unsigned int i = 0; i < _disc.nCol * _disc.nComp; ++i)
		{
			const unsigned int colCell = i / _disc.nComp;
			resCol[i] += jacCF_val * static_cast<ParamType>(_parTypeVolFrac[type + colCell * _disc.nParType]) * yFluxType[i];
		}

		// J_{f,0} block, adds bulk volume state c_i to flux equation
		for (unsigned int bnd = 0; bnd < _disc.nCol; ++bnd)
		{
			const double relPos = _convDispOp.relativeCoordinate(bnd);
			const ParamType curVelocity = static_cast<ParamType>(_convDispOp.currentVelocity(relPos));
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const ParamType modifier = static_cast<ParamType>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
				const ParamType filmDiffMod = static_cast<ParamType>(filmDiff[comp]) * modifier;
				ParamType kf_FV_local;
				if (cadet_likely(_colParBoundaryOrder == 2))
				{
					const ParamType absOuterShellHalfRadius = 0.5 * static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[type]]);
					kf_FV_local = 1.0 / (absOuterShellHalfRadius / epsP / static_cast<ParamType>(_poreAccessFactor[type * _disc.nComp + comp]) / static_cast<ParamType>(parDiff[comp]) + 1.0 / filmDiffMod);
				}
				else
				{
					kf_FV_local = filmDiffMod;
				}
				const unsigned int eq = bnd * idxr.strideColCell() + comp * idxr.strideColComp();
				resFluxType[eq] -= kf_FV_local * yCol[eq];
			}
		}

		// J_{p,f} block, implements bead boundary condition in outer bead shell equation
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const unsigned int eq = pblk * idxr.strideColCell() + comp * idxr.strideColComp();
				resParType[pblk * idxr.strideParBlock(type) + comp] += jacPF_val / static_cast<ParamType>(_poreAccessFactor[type * _disc.nComp + comp]) * yFluxType[eq];
			}
		}

		// J_{f,p} block, adds outer bead shell state c_{p,i} to flux equation
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			const double relPos = _convDispOp.relativeCoordinate(pblk);
			const ParamType curVelocity = static_cast<ParamType>(_convDispOp.currentVelocity(relPos));
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const ParamType modifier = static_cast<ParamType>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
				const ParamType filmDiffMod = static_cast<ParamType>(filmDiff[comp]) * modifier;
				ParamType kf_FV_local;
				if (cadet_likely(_colParBoundaryOrder == 2))
				{
					const ParamType absOuterShellHalfRadius = 0.5 * static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[type]]);
					kf_FV_local = 1.0 / (absOuterShellHalfRadius / epsP / static_cast<ParamType>(_poreAccessFactor[type * _disc.nComp + comp]) / static_cast<ParamType>(parDiff[comp]) + 1.0 / filmDiffMod);
				}
				else
				{
					kf_FV_local = filmDiffMod;
				}
				const unsigned int eq = pblk * idxr.strideColCell() + comp * idxr.strideColComp();
				resFluxType[eq] += kf_FV_local * yParType[comp + pblk * idxr.strideParBlock(type)];
			}
		}

		if (cadet_unlikely(_hasSurfaceDiffusion[type] && _binding[type]->hasQuasiStationaryReactions() && (_disc.nParCell[type] > 1)))
		{
			int const* const qsReaction = _binding[type]->reactionQuasiStationarity();

			active const* const parSurfDiff = getPartypeSecDependentBndSlice(_parSurfDiffusion, _parSurfDiffusionMode, _disc.nParType, _disc.strideBound, type, secIdx);
			active const* const parCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[type];
			const ParamType absOuterShellHalfRadius = 0.5 * static_cast<ParamType>(_parCellSize[_disc.nParCellsBeforeType[type]]);

			for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
			{
				const double relPos = _convDispOp.relativeCoordinate(pblk);
				const ParamType curVelocity = static_cast<ParamType>(_convDispOp.currentVelocity(relPos));
				const ColumnPosition colPos{relPos, 0.0, static_cast<double>(parCenterRadius[0]) / static_cast<double>(_parRadius[type])};
				const ParamType dr = static_cast<ParamType>(parCenterRadius[0]) - static_cast<ParamType>(parCenterRadius[1]);

				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					const ParamType modifier = static_cast<ParamType>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
					const ParamType filmDiffMod = static_cast<ParamType>(filmDiff[comp]) * modifier;
					kf_FV[comp] = (1.0 - static_cast<ParamType>(_parPorosity[type])) / (1.0 + epsP * static_cast<ParamType>(_poreAccessFactor[type * _disc.nComp + comp]) * static_cast<ParamType>(parDiff[comp]) / (absOuterShellHalfRadius * filmDiffMod));

					const unsigned int eq = pblk * idxr.strideColCell() + comp * idxr.strideColComp();
					const unsigned int nBound = _disc.nBound[_disc.nComp * type + comp];

					for (unsigned int i = 0; i < nBound; ++i)
					{
						const int idxBnd = idxr.offsetBoundComp(ParticleTypeIndex{type}, ComponentIndex{comp}) + i;

						// Skip quasi-stationary bound states
						if (!qsReaction[idxBnd])
							continue;

						// Evaluate surface diffusion coefficient and apply weighted arithmetic mean
						const int curIdx = pblk * idxr.strideParBlock(type) + idxr.strideParLiquid() + idxBnd;
						const auto localSurfDiff = cadet_unlikely(_parDepSurfDiffusion[type]) ? _parDepSurfDiffusion[type]->combinedParameterSolid(
							colPos,
							static_cast<ParamType>(parSurfDiff[idxBnd]),
							yParType + pblk * idxr.strideParBlock(type),
							yParType + pblk * idxr.strideParBlock(type) + idxr.strideParLiquid(),
							idxBnd
						) : static_cast<ParamType>(parSurfDiff[idxBnd]);

						const ResidualType gradQ = (yParType[curIdx] - yParType[curIdx + idxr.strideParShell(type)]) / dr;
						resFluxType[eq] -= kf_FV[comp] * localSurfDiff * gradQ;
					}
				}
			}
		}
	}

	_discParFlux.destroy<ParamType>();
	return 0;
}

template <typename ConvDispOperator>
parts::cell::CellParameters GeneralRateModelFV<ConvDispOperator>::makeCellResidualParams(unsigned int parType, int const* qsReaction) const
{
	return parts::cell::CellParameters
		{
			_disc.nComp,
			_disc.nBound + _disc.nComp * parType,
			_disc.boundOffset + _disc.nComp * parType,
			_disc.strideBound[parType],
			qsReaction,
			_parPorosity[parType],
			_poreAccessFactor.data() + _disc.nComp * parType,
			_binding[parType],
			_reacParticle[parType]
		};
}

/**
 * @brief Assembles off diagonal Jacobian blocks
 * @details Assembles the fixed blocks @f$ J_{0,f}, \dots, J_{N_p,f} @f$ and @f$ J_{f,0}, \dots, J_{f, N_p}. @f$
 *          The blocks are fixed for each section.
 * @param [in] t Current time
 * @param [in] secIdx Index of the current section
 * @param [in] vecStateY Current state vector
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::assembleOffdiagJac(double t, unsigned int secIdx, double const* vecStateY)
{
	// Clear matrices for new assembly
	_jacCF.clear();
	_jacFC.clear();
	for (unsigned int pblk = 0; pblk < _disc.nCol * _disc.nParType; ++pblk)
	{
		_jacPF[pblk].clear();
		_jacFP[pblk].clear();
	}

	// Note that the J_f block, which is the identity matrix, is treated in the linear solver

	Indexer idxr(_disc);

	const double invBetaC = 1.0 / static_cast<double>(_colPorosity) - 1.0;

	// Discretized film diffusion kf for finite volumes
	double* const kf_FV = _discParFlux.create<double>(_disc.nComp);

	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		const unsigned int typeOffset = type * _disc.nCol * _disc.nComp;
		const double epsP = static_cast<double>(_parPorosity[type]);
		
		active const* const parDiff = getPartypeSecDependentCompSlice(_parDiffusion, _parDiffusionMode, _disc.nParType, _disc.nComp, type, secIdx);
		active const* const filmDiff = getPartypeSecDependentCompSlice(_filmDiffusion, _filmDiffusionMode, _disc.nParType, _disc.nComp, type, secIdx);

		const double surfaceToVolumeRatio = _parGeomSurfToVol[type] / static_cast<double>(_parRadius[type]);
		const double outerAreaPerVolume = static_cast<double>(_parOuterSurfAreaPerVolume[_disc.nParCellsBeforeType[type]]);

		const double jacCF_val = invBetaC * surfaceToVolumeRatio;
		const double jacPF_val = -outerAreaPerVolume / epsP;

		// J_{0,f} block, adds flux to column void / bulk volume equations
		for (unsigned int eq = 0; eq < _disc.nCol * _disc.nComp; ++eq)
		{
			const unsigned int colCell = eq / _disc.nComp;

			// Main diagonal corresponds to j_{f,i} (flux) state variable
			_jacCF.addElement(eq, eq + typeOffset, jacCF_val * static_cast<double>(_parTypeVolFrac[type + colCell * _disc.nParType]));
		}

		// J_{f,0} block, adds bulk volume state c_i to flux equation
		for (unsigned int col = 0; col < _disc.nCol; ++col)
		{
			const double relPos = _convDispOp.relativeCoordinate(col);
			const double curVelocity = static_cast<double>(_convDispOp.currentVelocity(relPos));
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const double modifier = static_cast<double>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
				const double filmDiffMod = static_cast<double>(filmDiff[comp]) * modifier;
				double kf_FV_local;
				if (cadet_likely(_colParBoundaryOrder == 2))
				{
					const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_parCellSize[_disc.nParCellsBeforeType[type]]);
					kf_FV_local = 1.0 / (absOuterShellHalfRadius / epsP / static_cast<double>(_poreAccessFactor[type * _disc.nComp + comp]) / static_cast<double>(parDiff[comp]) + 1.0 / filmDiffMod);
				}
				else
				{
					kf_FV_local = filmDiffMod;
				}
				// Main diagonal corresponds to c_i state variable in each column cell
				const unsigned int eq = col * idxr.strideColCell() + comp * idxr.strideColComp();
				_jacFC.addElement(eq + typeOffset, eq, -kf_FV_local);
			}
		}

		// J_{p,f} block, implements bead boundary condition in outer bead shell equation
		linalg::DoubleSparseMatrix* const jacPFtype = _jacPF + type * _disc.nCol;
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const unsigned int eq = typeOffset + pblk * idxr.strideColCell() + comp * idxr.strideColComp();
				jacPFtype[pblk].addElement(comp, eq, jacPF_val / static_cast<double>(_poreAccessFactor[type * _disc.nComp + comp]));
			}
		}

		// J_{f,p} block, adds outer bead shell state c_{p,i} to flux equation
		linalg::DoubleSparseMatrix* const jacFPtype = _jacFP + type * _disc.nCol;
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			const double relPos = _convDispOp.relativeCoordinate(pblk);
			const double curVelocity = static_cast<double>(_convDispOp.currentVelocity(relPos));
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const double modifier = static_cast<double>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
				const double filmDiffMod = static_cast<double>(filmDiff[comp]) * modifier;
				double kf_FV_local;
				if (cadet_likely(_colParBoundaryOrder == 2))
				{
					const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_parCellSize[_disc.nParCellsBeforeType[type]]);
					kf_FV_local = 1.0 / (absOuterShellHalfRadius / epsP / static_cast<double>(_poreAccessFactor[type * _disc.nComp + comp]) / static_cast<double>(parDiff[comp]) + 1.0 / filmDiffMod);
				}
				else
				{
					kf_FV_local = filmDiffMod;
				}
				const unsigned int eq = typeOffset + pblk * idxr.strideColCell() + comp * idxr.strideColComp();
				jacFPtype[pblk].addElement(eq, comp, kf_FV_local);
			}
		}

		if (cadet_unlikely(_hasSurfaceDiffusion[type] && _binding[type]->hasQuasiStationaryReactions() && (_disc.nParCell[type] > 1)))
		{
			int const* const qsReaction = _binding[type]->reactionQuasiStationarity();

			active const* const parSurfDiff = getPartypeSecDependentBndSlice(_parSurfDiffusion, _parSurfDiffusionMode, _disc.nParType, _disc.strideBound, type, secIdx);
			active const* const parCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[type];
			const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_parCellSize[_disc.nParCellsBeforeType[type]]);

			for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
			{
				const double relPos = _convDispOp.relativeCoordinate(pblk);
				const double curVelocity = static_cast<double>(_convDispOp.currentVelocity(relPos));
				const ColumnPosition colPos{relPos, 0.0, static_cast<double>(parCenterRadius[0]) / static_cast<double>(_parRadius[type])};
				const double dr = static_cast<double>(parCenterRadius[0]) - static_cast<double>(parCenterRadius[1]);

				double const* const yCell = vecStateY + idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{pblk});

				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					const double modifier = static_cast<double>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
					const double filmDiffMod = static_cast<double>(filmDiff[comp]) * modifier;
					kf_FV[comp] = (1.0 - static_cast<double>(_parPorosity[type])) / (1.0 + epsP * static_cast<double>(_poreAccessFactor[type * _disc.nComp + comp]) * static_cast<double>(parDiff[comp]) / (absOuterShellHalfRadius * filmDiffMod));

					const unsigned int eq = typeOffset + pblk * idxr.strideColCell() + comp * idxr.strideColComp();
					const unsigned int nBound = _disc.nBound[_disc.nComp * type + comp];

					for (unsigned int i = 0; i < nBound; ++i)
					{
						const int idxBnd = idxr.offsetBoundComp(ParticleTypeIndex{type}, ComponentIndex{comp}) + i;

						// Skip quasi-stationary bound states
						if (!qsReaction[idxBnd])
							continue;

						if (cadet_unlikely(_parDepSurfDiffusion[type]))
						{
							const double localSurfDiff = _parDepSurfDiffusion[type]->combinedParameterSolid(
								colPos,
								static_cast<double>(parSurfDiff[idxBnd]),
								yCell,
								yCell + idxr.strideParLiquid(),
								idxBnd
							);

							const double v = kf_FV[comp] * localSurfDiff / dr;
							const int curIdx = idxr.strideParLiquid() + idxBnd;

							jacFPtype[pblk].addElement(eq, curIdx, -v);
							jacFPtype[pblk].addElement(eq, curIdx + idxr.strideParShell(type), v);

							const double gradQ = (yCell[curIdx] - yCell[curIdx + idxr.strideParShell(type)]) / dr;
							_parDepSurfDiffusion[type]->analyticJacobianCombinedAddSolid(
								colPos,
								static_cast<double>(parSurfDiff[idxBnd]),
								yCell,
								yCell + idxr.strideParLiquid(),
								idxBnd,
								-kf_FV[comp] * gradQ,
								0,
								eq,
								jacFPtype[pblk]
							);
						}
						else
						{
							const double v = kf_FV[comp] * static_cast<double>(parSurfDiff[idxBnd]) / dr;
							const int curIdx = idxr.strideParLiquid() + idxBnd;

							jacFPtype[pblk].addElement(eq, curIdx, -v);
							jacFPtype[pblk].addElement(eq, curIdx + idxr.strideParShell(type), v);
						}
					}
				}
			}
		}
	}

	_discParFlux.destroy<double>();
}

/**
 * @brief Assembles off diagonal Jacobian blocks
 * @details Assembles the fixed blocks @f$ J_{0,f}, \dots, J_{N_p,f} @f$ and @f$ J_{f,0}, \dots, J_{f, N_p}. @f$
 *          The blocks are fixed for each section.
 * @param [in] t Current time
 * @param [in] secIdx Index of the current section
 * @param [in] vecStateY Current state vector
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::assembleOffdiagJacFluxParticle(double t, unsigned int secIdx, double const* vecStateY)
{
	for (unsigned int pblk = 0; pblk < _disc.nCol * _disc.nParType; ++pblk)
		_jacFP[pblk].clear();

	Indexer idxr(_disc);

//	const double invBetaC = 1.0 / static_cast<double>(_colPorosity) - 1.0;

	// Discretized film diffusion kf for finite volumes
	double* const kf_FV = _discParFlux.create<double>(_disc.nComp);

	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		const unsigned int typeOffset = type * _disc.nCol * _disc.nComp;
		const double epsP = static_cast<double>(_parPorosity[type]);

		active const* const parDiff = getPartypeSecDependentCompSlice(_parDiffusion, _parDiffusionMode, _disc.nParType, _disc.nComp, type, secIdx);
		active const* const filmDiff = getPartypeSecDependentCompSlice(_filmDiffusion, _filmDiffusionMode, _disc.nParType, _disc.nComp, type, secIdx);

		// J_{f,p} block, adds outer bead shell state c_{p,i} to flux equation
		linalg::DoubleSparseMatrix* const jacFPtype = _jacFP + type * _disc.nCol;
		for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
		{
			const double relPos = _convDispOp.relativeCoordinate(pblk);
			const double curVelocity = static_cast<double>(_convDispOp.currentVelocity(relPos));
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				const double modifier = static_cast<double>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
				const double filmDiffMod = static_cast<double>(filmDiff[comp]) * modifier;
				double kf_FV_local;
				if (cadet_likely(_colParBoundaryOrder == 2))
				{
					const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_parCellSize[_disc.nParCellsBeforeType[type]]);
					kf_FV_local = 1.0 / (absOuterShellHalfRadius / epsP / static_cast<double>(_poreAccessFactor[type * _disc.nComp + comp]) / static_cast<double>(parDiff[comp]) + 1.0 / filmDiffMod);
				}
				else
				{
					kf_FV_local = filmDiffMod;
				}
				const unsigned int eq = typeOffset + pblk * idxr.strideColCell() + comp * idxr.strideColComp();
				jacFPtype[pblk].addElement(eq, comp, kf_FV_local);
			}
		}

		if (_hasSurfaceDiffusion[type] && _binding[type]->hasQuasiStationaryReactions() && (_disc.nParCell[type] > 1))
		{
			int const* const qsReaction = _binding[type]->reactionQuasiStationarity();

			active const* const parSurfDiff = getPartypeSecDependentBndSlice(_parSurfDiffusion, _parSurfDiffusionMode, _disc.nParType, _disc.strideBound, type, secIdx);
			active const* const parCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[type];
			const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_parCellSize[_disc.nParCellsBeforeType[type]]);

			for (unsigned int pblk = 0; pblk < _disc.nCol; ++pblk)
			{
				const double relPos = _convDispOp.relativeCoordinate(pblk);
				const double curVelocity = static_cast<double>(_convDispOp.currentVelocity(relPos));
				const ColumnPosition colPos{relPos, 0.0, static_cast<double>(parCenterRadius[0]) / static_cast<double>(_parRadius[type])};
				const double dr = static_cast<double>(parCenterRadius[0]) - static_cast<double>(parCenterRadius[1]);

				double const* const yCell = vecStateY + idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{pblk});

				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					const double modifier = static_cast<double>(_filmDiffDep->getValue(ColumnPosition{relPos, 0.0, 0.0}, comp, ParTypeIndep, BoundStateIndep, curVelocity));
					const double filmDiffMod = static_cast<double>(filmDiff[comp]) * modifier;
					kf_FV[comp] = (1.0 - static_cast<double>(_parPorosity[type])) / (1.0 + epsP * static_cast<double>(_poreAccessFactor[type * _disc.nComp + comp]) * static_cast<double>(parDiff[comp]) / (absOuterShellHalfRadius * filmDiffMod));
					const unsigned int eq = typeOffset + pblk * idxr.strideColCell() + comp * idxr.strideColComp();
					const unsigned int nBound = _disc.nBound[_disc.nComp * type + comp];

					for (unsigned int i = 0; i < nBound; ++i)
					{
						const int idxBnd = idxr.offsetBoundComp(ParticleTypeIndex{type}, ComponentIndex{comp}) + i;

						// Skip quasi-stationary bound states
						if (!qsReaction[idxBnd])
							continue;

						if (_parDepSurfDiffusion[type])
						{
							const double localSurfDiff = _parDepSurfDiffusion[type]->combinedParameterSolid(
								colPos,
								static_cast<double>(parSurfDiff[idxBnd]),
								yCell,
								yCell + idxr.strideParLiquid(),
								idxBnd
							);

							const double v = kf_FV[comp] * localSurfDiff / dr;
							const int curIdx = idxr.strideParLiquid() + idxBnd;

							jacFPtype[pblk].addElement(eq, curIdx, -v);
							jacFPtype[pblk].addElement(eq, curIdx + idxr.strideParShell(type), v);

							const double gradQ = (yCell[curIdx] - yCell[curIdx + idxr.strideParShell(type)]) / dr;
							_parDepSurfDiffusion[type]->analyticJacobianCombinedAddSolid(
								colPos,
								static_cast<double>(parSurfDiff[idxBnd]),
								yCell,
								yCell + idxr.strideParLiquid(),
								idxBnd,
								-kf_FV[comp] * gradQ,
								0,
								eq,
								jacFPtype[pblk]
							);
						}
						else
						{
							const double v = kf_FV[comp] * static_cast<double>(parSurfDiff[idxBnd]) / dr;
							const int curIdx = idxr.strideParLiquid() + idxBnd;

							jacFPtype[pblk].addElement(eq, curIdx, -v);
							jacFPtype[pblk].addElement(eq, curIdx + idxr.strideParShell(type), v);
						}
					}
				}
			}
		}
	}

	_discParFlux.destroy<double>();
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::residualSensFwdWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidualSens);

	// Evaluate residual for all parameters using AD in vector mode and at the same time update the
	// Jacobian (in one AD run, if analytic Jacobians are disabled)
	return residual(simTime, simState, nullptr, adJac, threadLocalMem, true, true);
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::residualSensFwdAdOnly(const SimulationTime& simTime, const ConstSimulationState& simState, active* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidualSens);

	// Evaluate residual for all parameters using AD in vector mode
	return residualImpl<double, active, active, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adRes, threadLocalMem);
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::residualSensFwdCombine(const SimulationTime& simTime, const ConstSimulationState& simState,
	const std::vector<const double*>& yS, const std::vector<const double*>& ySdot, const std::vector<double*>& resS, active const* adRes,
	double* const tmp1, double* const tmp2, double* const tmp3)
{
	BENCH_SCOPE(_timerResidualSens);

	// tmp1 stores result of (dF / dy) * s
	// tmp2 stores result of (dF / dyDot) * sDot

	for (std::size_t param = 0; param < yS.size(); ++param)
	{
		// Directional derivative (dF / dy) * s
		multiplyWithJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{nullptr, nullptr}, yS[param], 1.0, 0.0, tmp1);

		// Directional derivative (dF / dyDot) * sDot
		multiplyWithDerivativeJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{nullptr, nullptr}, ySdot[param], tmp2);

		double* const ptrResS = resS[param];

		BENCH_START(_timerResidualSensPar);

		// Complete sens residual is the sum:
		// TODO: Chunk TBB loop
#ifdef CADET_PARALLELIZE
		tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(numDofs()), [&](std::size_t i)
#else
		for (unsigned int i = 0; i < numDofs(); ++i)
#endif
		{
			ptrResS[i] = tmp1[i] + tmp2[i] + adRes[i].getADValue(param);
		} CADET_PARFOR_END;

		BENCH_STOP(_timerResidualSensPar);
	}

	return 0;
}

/**
 * @brief Multiplies the given vector with the system Jacobian (i.e., @f$ \frac{\partial F}{\partial y}\left(t, y, \dot{y}\right) @f$)
 * @details Actually, the operation @f$ z = \alpha \frac{\partial F}{\partial y} x + \beta z @f$ is performed.
 *
 *          Note that residual() or one of its cousins has to be called with the requested point @f$ (t, y, \dot{y}) @f$ once
 *          before calling multiplyWithJacobian() as this implementation ignores the given @f$ (t, y, \dot{y}) @f$.
 * @param [in] simTime Current simulation time point
 * @param [in] simState Simulation state vectors
 * @param [in] yS Vector @f$ x @f$ that is transformed by the Jacobian @f$ \frac{\partial F}{\partial y} @f$
 * @param [in] alpha Factor @f$ \alpha @f$ in front of @f$ \frac{\partial F}{\partial y} @f$
 * @param [in] beta Factor @f$ \beta @f$ in front of @f$ z @f$
 * @param [in,out] ret Vector @f$ z @f$ which stores the result of the operation
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* yS, double alpha, double beta, double* ret)
{
	Indexer idxr(_disc);

	// Handle identity matrix of inlet DOFs
	for (unsigned int i = 0; i < _disc.nComp; ++i)
	{
		ret[i] = (beta == 0.0) ? alpha * yS[i] : alpha * yS[i] + beta * ret[i];
	}

#ifdef CADET_PARALLELIZE
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nCol * _disc.nParType + 1), [&](std::size_t idx)
#else
	for (unsigned int idx = 0; idx < _disc.nCol * _disc.nParType + 1; ++idx)
#endif
	{
		if (cadet_unlikely(idx == 0))
		{
			_convDispOp.jacobian().multiplyVector(yS + idxr.offsetC(), alpha, beta, ret + idxr.offsetC());
			_jacCF.multiplyVector(yS + idxr.offsetJf(), alpha, 1.0, ret + idxr.offsetC());
		}
		else
		{
			const unsigned int pblk = idx - 1;
			const unsigned int type = pblk / _disc.nCol;
			const unsigned int par = pblk % _disc.nCol;

			const int localOffset = idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{par});
			_jacP[pblk].multiplyVector(yS + localOffset, alpha, beta, ret + localOffset);
			_jacPF[pblk].multiplyVector(yS + idxr.offsetJf(), alpha, 1.0, ret + localOffset);
		}
	} CADET_PARFOR_END;

	// Handle flux equation

	// Set fluxes(ret) = fluxes(yS)
	// This applies the identity matrix in the bottom right corner of the Jaocbian (flux equation)
	for (unsigned int i = idxr.offsetJf(); i < numDofs(); ++i)
		ret[i] = (beta == 0.0) ? alpha * yS[i] : alpha * yS[i] + beta * ret[i];

	double* const retJf = ret + idxr.offsetJf();
	_jacFC.multiplyVector(yS + idxr.offsetC(), alpha, 1.0, retJf);

	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		for (unsigned int par = 0; par < _disc.nCol; ++par)
		{
			_jacFP[type * _disc.nCol + par].multiplyVector(yS + idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{par}), alpha, 1.0, retJf);
		}
	}

	// Map inlet DOFs to the column inlet (first bulk cells)
	_jacInlet.multiplyAdd(yS, ret + idxr.offsetC(), alpha);
}

/**
 * @brief Multiplies the time derivative Jacobian @f$ \frac{\partial F}{\partial \dot{y}}\left(t, y, \dot{y}\right) @f$ with a given vector
 * @details The operation @f$ z = \frac{\partial F}{\partial \dot{y}} x @f$ is performed.
 *          The matrix-vector multiplication is performed matrix-free (i.e., no matrix is explicitly formed).
 * @param [in] simTime Current simulation time point
 * @param [in] simState Simulation state vectors
 * @param [in] sDot Vector @f$ x @f$ that is transformed by the Jacobian @f$ \frac{\partial F}{\partial \dot{y}} @f$
 * @param [out] ret Vector @f$ z @f$ which stores the result of the operation
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::multiplyWithDerivativeJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* sDot, double* ret)
{
	Indexer idxr(_disc);

#ifdef CADET_PARALLELIZE
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nCol * _disc.nParType + 1), [&](std::size_t idx)
#else
	for (unsigned int idx = 0; idx < _disc.nCol * _disc.nParType + 1; ++idx)
#endif
	{
		if (cadet_unlikely(idx == 0))
		{
			_convDispOp.multiplyWithDerivativeJacobian(simTime, sDot, ret);
		}
		else
		{
			const unsigned int idxParLoop = idx - 1;
			const unsigned int pblk = idxParLoop % _disc.nCol;
			const unsigned int type = idxParLoop / _disc.nCol;

			const double invBetaP = (1.0 / static_cast<double>(_parPorosity[type]) - 1.0);
			unsigned int const* const nBound = _disc.nBound + type * _disc.nComp;
			unsigned int const* const boundOffset = _disc.boundOffset + type * _disc.nComp;
			int const* const qsReaction = _binding[type]->reactionQuasiStationarity();

			// Particle shells
			const int offsetCpType = idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{pblk});
			for (unsigned int shell = 0; shell < _disc.nParCell[type]; ++shell)
			{
				const int offsetCpShell = offsetCpType + shell * idxr.strideParShell(type);
				double const* const mobileSdot = sDot + offsetCpShell;
				double* const mobileRet = ret + offsetCpShell;

				parts::cell::multiplyWithDerivativeJacobianKernel<true>(mobileSdot, mobileRet, _disc.nComp, nBound, boundOffset, _disc.strideBound[type], qsReaction, 1.0, invBetaP, _poreAccessFactor.data() + type * _disc.nComp);
			}
		}
	} CADET_PARFOR_END;

	// Handle fluxes (all algebraic)
	double* const dFdyDot = ret + idxr.offsetJf();
	std::fill(dFdyDot, dFdyDot + _disc.nCol * _disc.nComp * _disc.nParType, 0.0);

	// Handle inlet DOFs (all algebraic)
	std::fill_n(ret, _disc.nComp, 0.0);
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setExternalFunctions(IExternalFunction** extFuns, unsigned int size)
{
	for (IBindingModel* bm : _binding)
	{
		if (bm)
			bm->setExternalFunctions(extFuns, size);
	}
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::localOutletComponentIndex(unsigned int port) const CADET_NOEXCEPT
{
	// Inlets are duplicated so need to be accounted for
	if (_convDispOp.forwardFlow())
		// Forward Flow: outlet is last cell
		return _disc.nComp + (_disc.nCol - 1) * _disc.nComp;
	else
		// Backward flow: Outlet is first cell
		return _disc.nComp;
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::localInletComponentIndex(unsigned int port) const CADET_NOEXCEPT
{
	// Always 0 due to dedicated inlet DOFs
	return 0;
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::localOutletComponentStride(unsigned int port) const CADET_NOEXCEPT
{
	return 1;
}

template <typename ConvDispOperator>
unsigned int GeneralRateModelFV<ConvDispOperator>::localInletComponentStride(unsigned int port) const CADET_NOEXCEPT
{
	return 1;
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::expandErrorTol(double const* errorSpec, unsigned int errorSpecSize, double* expandOut)
{
	// @todo Write this function
}

/**
 * @brief Computes equidistant radial nodes in the beads
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setEquidistantRadialDisc(unsigned int parType)
{
	active* const ptrCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrOuterSurfAreaPerVolume = _parOuterSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrInnerSurfAreaPerVolume = _parInnerSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];

	const active radius = _parRadius[parType] - _parCoreRadius[parType];
	const active dr = radius / static_cast<double>(_disc.nParCell[parType]);
	std::fill(_parCellSize.data() + _disc.nParCellsBeforeType[parType], _parCellSize.data() + _disc.nParCellsBeforeType[parType] + _disc.nParCell[parType], dr);

	if (_parGeomSurfToVol[parType] == SurfVolRatioSphere)
	{
		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			const active r_out = _parRadius[parType] - static_cast<double>(cell) * dr;
			const active r_in = _parRadius[parType] - static_cast<double>(cell + 1) * dr;

			ptrCenterRadius[cell] = _parRadius[parType] - (0.5 + static_cast<double>(cell)) * dr;

			// Compute denominator -> corresponding to cell volume
			const active vol = pow(r_out, 3.0) - pow(r_in, 3.0);

			ptrOuterSurfAreaPerVolume[cell] = 3.0 * sqr(r_out) / vol;
			ptrInnerSurfAreaPerVolume[cell] = 3.0 * sqr(r_in) / vol;
		}
	}
	else if (_parGeomSurfToVol[parType] == SurfVolRatioCylinder)
	{
		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			const active r_out = _parRadius[parType] - static_cast<double>(cell) * dr;
			const active r_in = _parRadius[parType] - static_cast<double>(cell + 1) * dr;

			ptrCenterRadius[cell] = _parRadius[parType] - (0.5 + static_cast<double>(cell)) * dr;

			// Compute denominator -> corresponding to cell volume
			const active vol = sqr(r_out) - sqr(r_in);

			ptrOuterSurfAreaPerVolume[cell] = 2.0 * r_out / vol;
			ptrInnerSurfAreaPerVolume[cell] = 2.0 * r_in / vol;
		}
	}
	else if (_parGeomSurfToVol[parType] == SurfVolRatioSlab)
	{
		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			const active r_out = _parRadius[parType] - static_cast<double>(cell) * dr;
			const active r_in = _parRadius[parType] - static_cast<double>(cell + 1) * dr;

			ptrCenterRadius[cell] = _parRadius[parType] - (0.5 + static_cast<double>(cell)) * dr;

			// Compute denominator -> corresponding to cell volume
			const active vol = r_out - r_in;

			ptrOuterSurfAreaPerVolume[cell] = 1.0 / vol;
			ptrInnerSurfAreaPerVolume[cell] = 1.0 / vol;
		}
	}
}

/**
 * @brief Computes the radial nodes in the beads in such a way that all shells have the same volume
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setEquivolumeRadialDisc(unsigned int parType)
{
	active* const ptrCellSize = _parCellSize.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrOuterSurfAreaPerVolume = _parOuterSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrInnerSurfAreaPerVolume = _parInnerSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];

	if (_parGeomSurfToVol[parType] == SurfVolRatioSphere)
	{
		active r_out = _parRadius[parType];
		active r_in = _parCoreRadius[parType];
		const active volumePerShell = (pow(_parRadius[parType], 3.0) - pow(_parCoreRadius[parType], 3.0)) / static_cast<double>(_disc.nParCell[parType]);

		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			if (cell != (_disc.nParCell[parType] - 1))
				r_in = pow(pow(r_out, 3.0) - volumePerShell, (1.0 / 3.0));
			else
				r_in = _parCoreRadius[parType];

			ptrCellSize[cell] = r_out - r_in;
			ptrCenterRadius[cell] = (r_out + r_in) * 0.5;

			ptrOuterSurfAreaPerVolume[cell] = 3.0 * sqr(r_out) / volumePerShell;
			ptrInnerSurfAreaPerVolume[cell] = 3.0 * sqr(r_in) / volumePerShell;

			// For the next cell: r_out == r_in of the current cell
			r_out = r_in;
		}
	}
	else if (_parGeomSurfToVol[parType] == SurfVolRatioCylinder)
	{
		active r_out = _parRadius[parType];
		active r_in = _parCoreRadius[parType];
		const active volumePerShell = (sqr(_parRadius[parType]) - sqr(_parCoreRadius[parType])) / static_cast<double>(_disc.nParCell[parType]);

		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			if (cell != (_disc.nParCell[parType] - 1))
				r_in = sqrt(sqr(r_out) - volumePerShell);
			else
				r_in = _parCoreRadius[parType];

			ptrCellSize[cell] = r_out - r_in;
			ptrCenterRadius[cell] = (r_out + r_in) * 0.5;

			ptrOuterSurfAreaPerVolume[cell] = 2.0 * r_out / volumePerShell;
			ptrInnerSurfAreaPerVolume[cell] = 2.0 * r_in / volumePerShell;

			// For the next cell: r_out == r_in of the current cell
			r_out = r_in;
		}
	}
	else if (_parGeomSurfToVol[parType] == SurfVolRatioSlab)
	{
		active r_out = _parRadius[parType];
		active r_in = _parCoreRadius[parType];
		const active volumePerShell = (_parRadius[parType] - _parCoreRadius[parType]) / static_cast<double>(_disc.nParCell[parType]);

		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			if (cell != (_disc.nParCell[parType] - 1))
				r_in = r_out - volumePerShell;
			else
				r_in = _parCoreRadius[parType];

			ptrCellSize[cell] = r_out - r_in;
			ptrCenterRadius[cell] = (r_out + r_in) * 0.5;

			ptrOuterSurfAreaPerVolume[cell] = 1.0 / volumePerShell;
			ptrInnerSurfAreaPerVolume[cell] = 1.0 / volumePerShell;

			// For the next cell: r_out == r_in of the current cell
			r_out = r_in;
		}
	}
}

/**
 * @brief Computes all helper quantities for radial bead discretization from given radial cell boundaries
 * @details Calculates surface areas per volume for every shell and the radial shell centers.
 */
template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setUserdefinedRadialDisc(unsigned int parType)
{
	active* const ptrCellSize = _parCellSize.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrCenterRadius = _parCenterRadius.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrOuterSurfAreaPerVolume = _parOuterSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];
	active* const ptrInnerSurfAreaPerVolume = _parInnerSurfAreaPerVolume.data() + _disc.nParCellsBeforeType[parType];

	// Care for the right ordering and include 0.0 / 1.0 if not already in the vector.
	std::vector<active> orderedInterfaces = std::vector<active>(_parDiscVector.begin() + _parDiscVectorOffset[parType],
		_parDiscVector.begin() + _parDiscVectorOffset[parType] + _disc.nParCell[parType] + 1);

	// Sort in descending order
	std::sort(orderedInterfaces.begin(), orderedInterfaces.end(), std::greater<active>());

	// Force first and last element to be 1.0 and 0.0, respectively
	orderedInterfaces[0] = 1.0;
	orderedInterfaces.back() = 0.0;

	// Map [0, 1] -> [core radius, particle radius] via linear interpolation
	for (unsigned int cell = 0; cell <= _disc.nParCell[parType]; ++cell)
		orderedInterfaces[cell] = static_cast<double>(orderedInterfaces[cell]) * (_parRadius[parType] - _parCoreRadius[parType]) + _parCoreRadius[parType];

	if (_parGeomSurfToVol[parType] == SurfVolRatioSphere)
	{
		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			ptrCellSize[cell] = orderedInterfaces[cell] - orderedInterfaces[cell + 1];
			ptrCenterRadius[cell] = (orderedInterfaces[cell] + orderedInterfaces[cell + 1]) * 0.5;

			// Compute denominator -> corresponding to cell volume
			const active vol = pow(orderedInterfaces[cell], 3.0) - pow(orderedInterfaces[cell + 1], 3.0);

			ptrOuterSurfAreaPerVolume[cell] = 3.0 * sqr(orderedInterfaces[cell]) / vol;
			ptrInnerSurfAreaPerVolume[cell] = 3.0 * sqr(orderedInterfaces[cell + 1]) / vol;
		}
	}
	else if (_parGeomSurfToVol[parType] == SurfVolRatioCylinder)
	{
		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			ptrCellSize[cell] = orderedInterfaces[cell] - orderedInterfaces[cell + 1];
			ptrCenterRadius[cell] = (orderedInterfaces[cell] + orderedInterfaces[cell + 1]) * 0.5;

			// Compute denominator -> corresponding to cell volume
			const active vol = sqr(orderedInterfaces[cell]) - sqr(orderedInterfaces[cell + 1]);

			ptrOuterSurfAreaPerVolume[cell] = 2.0 * orderedInterfaces[cell] / vol;
			ptrInnerSurfAreaPerVolume[cell] = 2.0 * orderedInterfaces[cell + 1] / vol;
		}
	}
	else if (_parGeomSurfToVol[parType] == SurfVolRatioSlab)
	{
		for (unsigned int cell = 0; cell < _disc.nParCell[parType]; ++cell)
		{
			ptrCellSize[cell] = orderedInterfaces[cell] - orderedInterfaces[cell + 1];
			ptrCenterRadius[cell] = (orderedInterfaces[cell] + orderedInterfaces[cell + 1]) * 0.5;

			// Compute denominator -> corresponding to cell volume
			const active vol = orderedInterfaces[cell] - orderedInterfaces[cell + 1];

			ptrOuterSurfAreaPerVolume[cell] = 1.0 / vol;
			ptrInnerSurfAreaPerVolume[cell] = 1.0 / vol;
		}
	}
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::updateRadialDisc()
{
	for (unsigned int i = 0; i < _disc.nParType; ++i)
	{
		if (_parDiscType[i] == ParticleDiscretizationMode::Equidistant)
			setEquidistantRadialDisc(i);
		else if (_parDiscType[i] == ParticleDiscretizationMode::Equivolume)
			setEquivolumeRadialDisc(i);
		else if (_parDiscType[i] == ParticleDiscretizationMode::UserDefined)
			setUserdefinedRadialDisc(i);
	}
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::setParameter(const ParameterId& pId, double value)
{
	if (pId.unitOperation == _unitOpIdx)
	{
		for (int parType = 0; parType < _disc.nParType; parType++)
		{
			if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _disc.nComp, parType, value, nullptr, (_poreAccessFactor.size() / _disc.nParType) * parType))
				return true;
			if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _disc.nComp, parType, value, nullptr, (_filmDiffusion.size() / _disc.nParType) * parType))
				return true;
			if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_DIFFUSION"), _parDiffusionMode, _parDiffusion, _disc.nComp, parType, value, nullptr, (_parDiffusion.size() / _disc.nParType) * parType))
				return true;
			if (singleTypeMultiplexBndCompTypeSecParameterValue(pId, hashString("SURFACE_DIFFUSION"), _parSurfDiffusionMode, _parSurfDiffusion, _disc.nComp, _disc.strideBound[parType], _disc.boundOffset + parType * _disc.nComp, parType, value, nullptr, (_parSurfDiffusion.size() / _disc.nParType) * parType))
				return true;
			if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_RADIUS"), _singleParRadius, _parRadius[parType], parType, value, nullptr))
				return true;
			if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_CORERADIUS"), _singleParCoreRadius, _parCoreRadius[parType], parType, value, nullptr))
				return true;
			if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_POROSITY"), _singleParPorosity, _parPorosity[parType], parType, value, nullptr))
				return true;
		}

		const int mpIc = multiplexInitialConditions(pId, value, false);
		if (mpIc > 0)
			return true;
		else if (mpIc < 0)
			return false;

		// Intercept changes to PAR_TYPE_VOLFRAC when not specified per axial cell (but once globally)
		if (_axiallyConstantParTypeVolFrac && (pId.name == hashString("PAR_TYPE_VOLFRAC")))
		{
			if ((pId.section != SectionIndep) || (pId.component != CompIndep) || (pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep))
				return false;
			if (pId.particleType >= _disc.nParType)
				return false;

			for (unsigned int i = 0; i < _disc.nCol; ++i)
				_parTypeVolFrac[i * _disc.nParType + pId.particleType].setValue(value);

			return true;
		}

		if (model::setParameter(pId, value, _parDepSurfDiffusion, _singleParDepSurfDiffusion))
			return true;

		if (_convDispOp.setParameter(pId, value))
			return true;

		if (_filmDiffDep)
		{
			if (_filmDiffDep->hasParameter(pId))
			{
				_filmDiffDep->setParameter(pId, value);
				return true;
			}
		}

		if (model::setParameter(pId, value, _reaction.getDynReactionVector("liquid"), true))
			return true;
	}

	const bool result = UnitOperationBase::setParameter(pId, value);

	// Check whether particle radius or core radius has changed and update radial discretization if necessary
	if (result && ((pId.name == hashString("PAR_RADIUS")) || (pId.name == hashString("PAR_CORERADIUS"))))
		updateRadialDisc();

	return result;
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::setParameter(const ParameterId& pId, int value)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return false;

	if (model::setParameter(pId, value, _parDepSurfDiffusion, _singleParDepSurfDiffusion))
		return true;

	if (pId.unitOperation == _unitOpIdx)
	{
		if (model::setParameter(pId, value, _reaction.getDynReactionVector("liquid"), true))
			return true;
	}

	return UnitOperationBase::setParameter(pId, value);
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::setParameter(const ParameterId& pId, bool value)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return false;

	if (model::setParameter(pId, value, _parDepSurfDiffusion, _singleParDepSurfDiffusion))
		return true;

	if (pId.unitOperation == _unitOpIdx)
	{
		if (model::setParameter(pId, value, _reaction.getDynReactionVector("liquid"), true))
			return true;
	}

	return UnitOperationBase::setParameter(pId, value);
}

template <typename ConvDispOperator>
void GeneralRateModelFV<ConvDispOperator>::setSensitiveParameterValue(const ParameterId& pId, double value)
{
	if (pId.unitOperation == _unitOpIdx)
	{
		for (int parType = 0; parType < _disc.nParType; parType++)
		{
			if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _disc.nComp, parType, value, &_sensParams, (_poreAccessFactor.size() / _disc.nParType) * parType))
				return;
			if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _disc.nComp, parType, value, &_sensParams, (_filmDiffusion.size() / _disc.nParType) * parType))
				return;
			if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_DIFFUSION"), _parDiffusionMode, _parDiffusion, _disc.nComp, parType, value, &_sensParams, (_parDiffusion.size() / _disc.nParType) * parType))
				return;
			if (singleTypeMultiplexBndCompTypeSecParameterValue(pId, hashString("SURFACE_DIFFUSION"), _parSurfDiffusionMode, _parSurfDiffusion, _disc.nComp, _disc.strideBound[parType], _disc.boundOffset + parType * _disc.nComp, parType, value, &_sensParams, (_parSurfDiffusion.size() / _disc.nParType) * parType))
				return;
			if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_RADIUS"), _singleParRadius, _parRadius[parType], parType, value, &_sensParams))
				return;
			if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_CORERADIUS"), _singleParCoreRadius, _parCoreRadius[parType], parType, value, &_sensParams))
				return;
			if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_POROSITY"), _singleParPorosity, _parPorosity[parType], parType, value, &_sensParams))
				return;
		}

		// Intercept changes to PAR_TYPE_VOLFRAC when not specified per axial cell (but once globally)
		if (_axiallyConstantParTypeVolFrac && (pId.name == hashString("PAR_TYPE_VOLFRAC")))
		{
			if ((pId.section != SectionIndep) || (pId.component != CompIndep) || (pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep))
				return;
			if (pId.particleType >= _disc.nParType)
				return;

			if (!contains(_sensParams, &_parTypeVolFrac[pId.particleType]))
				return;

			for (unsigned int i = 0; i < _disc.nCol; ++i)
				_parTypeVolFrac[i * _disc.nParType + pId.particleType].setValue(value);

			return;
		}

		if (model::setSensitiveParameterValue(pId, value, _sensParams, _parDepSurfDiffusion, _singleParDepSurfDiffusion))
			return;

		if (_convDispOp.setSensitiveParameterValue(_sensParams, pId, value))
			return;

		if (_filmDiffDep)
		{
			active* const param = _filmDiffDep->getParameter(pId);
			if (param)
			{
				param->setValue(value);
				return;
			}
		}

		if (model::setSensitiveParameterValue(pId, value, _sensParams, _reaction.getDynReactionVector("liquid"), false))
			return;
	}

	UnitOperationBase::setSensitiveParameterValue(pId, value);

	// Check whether particle radius or core radius has changed and update radial discretization if necessary
	if ((pId.name == hashString("PAR_RADIUS")) || (pId.name == hashString("PAR_CORERADIUS")))
		updateRadialDisc();
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue)
{
	if (pId.unitOperation == _unitOpIdx)
	{
		for (int parType = 0; parType < _disc.nParType; parType++)
		{
			if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _disc.nComp, parType, adDirection, adValue, _sensParams, (_poreAccessFactor.size() / _disc.nParType) * parType))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _disc.nComp, parType, adDirection, adValue, _sensParams, (_filmDiffusion.size() / _disc.nParType) * parType))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("PORE_DIFFUSION"), _parDiffusionMode, _parDiffusion, _disc.nComp, parType, adDirection, adValue, _sensParams, (_parDiffusion.size() / _disc.nParType) * parType))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			if (singleTypeMultiplexBndCompTypeSecParameterAD(pId, hashString("SURFACE_DIFFUSION"), _parSurfDiffusionMode, _parSurfDiffusion, _disc.nComp, _disc.strideBound[parType], _disc.boundOffset + parType * _disc.nComp, parType, adDirection, adValue, _sensParams, (_parSurfDiffusion.size() / _disc.nParType) * parType))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_RADIUS"), _singleParRadius, _parRadius[parType], parType, adDirection, adValue, _sensParams))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_CORERADIUS"), _singleParCoreRadius, _parCoreRadius[parType], parType, adDirection, adValue, _sensParams))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_POROSITY"), _singleParPorosity, _parPorosity[parType], parType, adDirection, adValue, _sensParams))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}
		}

		const int mpIc = multiplexInitialConditions(pId, adDirection, adValue);
		if (mpIc > 0)
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}
		else if (mpIc < 0)
			return false;

		// Intercept changes to PAR_TYPE_VOLFRAC when not specified per axial cell (but once globally)
		if (_axiallyConstantParTypeVolFrac && (pId.name == hashString("PAR_TYPE_VOLFRAC")))
		{
			if ((pId.section != SectionIndep) || (pId.component != CompIndep) || (pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep))
				return false;
			if (pId.particleType >= _disc.nParType)
				return false;

			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;

			// Register parameter and set AD seed / direction
			_sensParams.insert(&_parTypeVolFrac[pId.particleType]);
			for (unsigned int i = 0; i < _disc.nCol; ++i)
				_parTypeVolFrac[i * _disc.nParType + pId.particleType].setADValue(adDirection, adValue);

			return true;
		}

		if (model::setSensitiveParameter(pId, adDirection, adValue, _sensParams, _parDepSurfDiffusion, _singleParDepSurfDiffusion))
		{
			LOG(Debug) << "Found parameter " << pId << " in surface diffusion parameter dependence: Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (_convDispOp.setSensitiveParameter(_sensParams, pId, adDirection, adValue))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (_filmDiffDep)
		{
			active* const param = _filmDiffDep->getParameter(pId);
			if (param)
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				param->setADValue(adDirection, adValue);
				return true;
			}
		}

		if (model::setSensitiveParameter(pId, adDirection, adValue, _sensParams, _reaction.getDynReactionVector("liquid"), false))
		{
			LOG(Debug) << "Found parameter " << pId << " in DynamicBulkReactionModel: Dir " << adDirection << " is set to " << adValue;
			return true;
		}
	}

	const bool result = UnitOperationBase::setSensitiveParameter(pId, adDirection, adValue);

	// Check whether particle radius or core radius has been set active and update radial discretization if necessary
	// Note that we need to recompute the radial discretization variables (_parCellSize, _parCenterRadius, _parOuterSurfAreaPerVolume, _parInnerSurfAreaPerVolume)
	// because their gradient has changed (although their nominal value has not changed).
	if ((pId.name == hashString("PAR_RADIUS")) || (pId.name == hashString("PAR_CORERADIUS")))
		updateRadialDisc();

	return result;
}

template <typename ConvDispOperator>
std::unordered_map<ParameterId, double> GeneralRateModelFV<ConvDispOperator>::getAllParameterValues() const
{
	std::unordered_map<ParameterId, double> data = UnitOperationBase::getAllParameterValues();
	model::getAllParameterValues(data, _parDepSurfDiffusion, _singleParDepSurfDiffusion);

	return data;
}

template <typename ConvDispOperator>
double GeneralRateModelFV<ConvDispOperator>::getParameterDouble(const ParameterId& pId) const
{
	double val = 0.0;
	if (model::getParameterDouble(pId, _parDepSurfDiffusion, _singleParDepSurfDiffusion, val))
		return val;

	// Not found
	return UnitOperationBase::getParameterDouble(pId);
}

template <typename ConvDispOperator>
bool GeneralRateModelFV<ConvDispOperator>::hasParameter(const ParameterId& pId) const
{
	if (model::hasParameter(pId, _parDepSurfDiffusion, _singleParDepSurfDiffusion))
		return true;

	return UnitOperationBase::hasParameter(pId);
}


template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeMobilePhase(double* buffer) const
{
	const int blockSize = numMobilePhaseDofs();
	std::copy_n(_idx.c(_data), blockSize, buffer);
	return blockSize;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeSolidPhase(double* buffer) const
{
	int numWritten = 0;
	for (unsigned int i = 0; i < _disc.nParType; ++i)
	{
		const int n = writeSolidPhase(i, buffer);
		buffer += n;
		numWritten += n;
	}
	return numWritten;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeParticleMobilePhase(double* buffer) const
{
	int numWritten = 0;
	for (unsigned int i = 0; i < _disc.nParType; ++i)
	{
		const int n = writeParticleMobilePhase(i, buffer);
		buffer += n;
		numWritten += n;
	}
	return numWritten;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeSolidPhase(unsigned int parType, double* buffer) const
{
	cadet_assert(parType < _disc.nParType);

	const unsigned int stride = _disc.nComp + _disc.strideBound[parType];
	double const* ptr = _data + _idx.offsetCp(ParticleTypeIndex{parType}) + _disc.nComp;
	for (unsigned int i = 0; i < _disc.nCol; ++i)
	{
		for (unsigned int j = 0; j < _disc.nParCell[parType]; ++j)
		{
			std::copy_n(ptr, _disc.strideBound[parType], buffer);
			buffer += _disc.strideBound[parType];
			ptr += stride;
		}
	}
	return _disc.nCol * _disc.nParCell[parType] * _disc.strideBound[parType];
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeParticleMobilePhase(unsigned int parType, double* buffer) const
{
	cadet_assert(parType < _disc.nParType);

	const unsigned int stride = _disc.nComp + _disc.strideBound[parType];
	double const* ptr = _data + _idx.offsetCp(ParticleTypeIndex{parType});
	for (unsigned int i = 0; i < _disc.nCol; ++i)
	{
		for (unsigned int j = 0; j < _disc.nParCell[parType]; ++j)
		{
			std::copy_n(ptr, _disc.nComp, buffer);
			buffer += _disc.nComp;
			ptr += stride;
		}
	}
	return _disc.nCol * _disc.nParCell[parType] * _disc.nComp;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeParticleFlux(double* buffer) const
{
	const int blockSize = numParticleFluxDofs();
	std::copy_n(_idx.jf(_data), blockSize, buffer);
	return blockSize;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeParticleFlux(unsigned int parType, double* buffer) const
{
	const unsigned int blockSize = _disc.nComp * _disc.nCol;
	std::copy_n(_idx.jf(_data) + blockSize * parType, blockSize, buffer);
	return blockSize;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeInlet(unsigned int port, double* buffer) const
{
	cadet_assert(port == 0);
	std::copy_n(_data, _disc.nComp, buffer);
	return _disc.nComp;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeInlet(double* buffer) const
{
	std::copy_n(_data, _disc.nComp, buffer);
	return _disc.nComp;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeOutlet(unsigned int port, double* buffer) const
{
	cadet_assert(port == 0);

	if (_model._convDispOp.forwardFlow())
		std::copy_n(&_idx.c(_data, _disc.nCol - 1, 0), _disc.nComp, buffer);
	else
		std::copy_n(&_idx.c(_data, 0, 0), _disc.nComp, buffer);

	return _disc.nComp;
}

template <typename ConvDispOperator>
int GeneralRateModelFV<ConvDispOperator>::Exporter::writeOutlet(double* buffer) const
{
	if (_model._convDispOp.forwardFlow())
		std::copy_n(&_idx.c(_data, _disc.nCol - 1, 0), _disc.nComp, buffer);
	else
		std::copy_n(&_idx.c(_data, 0, 0), _disc.nComp, buffer);

	return _disc.nComp;
}

}  // namespace model

}  // namespace cadet

#include "model/GeneralRateModelFV-InitialConditions.cpp"
#include "model/GeneralRateModelFV-LinearSolver.cpp"

namespace cadet
{

namespace model
{

// Template instantiations
template class GeneralRateModelFV<parts::AxialConvectionDispersionOperatorFV>;
template class GeneralRateModelFV<parts::RadialConvectionDispersionOperatorFV>;
template class GeneralRateModelFV<parts::FrustumConvectionDispersionOperatorFV>;

IUnitOperation* createAxialGRMFV(UnitOpIdx uoId)
{
	typedef GeneralRateModelFV<parts::AxialConvectionDispersionOperatorFV> AxialGRM;

	return new AxialGRM(uoId);
}

IUnitOperation* createRadialGRMFV(UnitOpIdx uoId)
{
	typedef GeneralRateModelFV<parts::RadialConvectionDispersionOperatorFV> RadialGRM;

	return new RadialGRM(uoId);
}

IUnitOperation* createFrustumGRMFV(UnitOpIdx uoId)
{
	typedef GeneralRateModelFV<parts::FrustumConvectionDispersionOperatorFV> FrustumGRM;

	return new FrustumGRM(uoId);
}

}  // namespace model

}  // namespace cadet
