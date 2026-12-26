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

#include "model/LumpedRateModelWithoutPores.hpp"
#include "BindingModelFactory.hpp"
#include "ParamReaderHelper.hpp"
#include "cadet/Exceptions.hpp"
#include "cadet/ExternalFunction.hpp"
#include "cadet/SolutionRecorder.hpp"
#include "ConfigurationHelper.hpp"
#include "model/BindingModel.hpp"
#include "SimulationTypes.hpp"
#include "linalg/DenseMatrix.hpp"
#include "linalg/Norms.hpp"
#include "linalg/Subset.hpp"
#include "model/parts/BindingCellKernel.hpp"

#include "AdUtils.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <algorithm>
#include <functional>

#include "ParallelSupport.hpp"
#ifdef CADET_PARALLELIZE
#include <tbb/parallel_for.h>
#endif

#define EIGEN_USE_MKL_ALL

using namespace Eigen;

namespace cadet
{

	namespace model
	{

		template <typename ConvDispOperator>
		LumpedRateModelWithoutPores<ConvDispOperator>::LumpedRateModelWithoutPores(UnitOpIdx unitOpIdx) : UnitOperationBase(unitOpIdx),
			_bandedSolver(false), _porosityStride(0), _analyticJac(true), _jacobianAdDirs(0), _factorizeJacobian(false), _checkJacobianPattern(true), _tempState(nullptr), _initC(0),
			_initCs(0), _initState(0), _initStateDot(0)
		{
			// Multiple particle types are not supported
			_singleBinding = true;
			_singleDynReaction = true;
		}

		template <typename ConvDispOperator>
		LumpedRateModelWithoutPores<ConvDispOperator>::~LumpedRateModelWithoutPores() CADET_NOEXCEPT
		{
			delete[] _tempState;

			delete _linearSolver;
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::numDofs() const CADET_NOEXCEPT
		{
			// Column bulk DOFs: nElem * nNodes * nComp mobile phase and nElem * nNodes * (sum boundStates) solid phase
			// Inlet DOFs: nComp
			return _disc.nPoints * (_disc.nComp + _disc.strideBound) + _disc.nComp;
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::numPureDofs() const CADET_NOEXCEPT
		{
			// Column bulk DOFs: nElem * nNodes * nComp mobile phase and nElem * nNodes * (sum boundStates) solid phase
			return _disc.nPoints * (_disc.nComp + _disc.strideBound);
		}


		template <typename ConvDispOperator>
		bool LumpedRateModelWithoutPores<ConvDispOperator>::usesAD() const CADET_NOEXCEPT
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
		bool LumpedRateModelWithoutPores<ConvDispOperator>::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper)
		{
			const bool firstConfigCall = _tempState == nullptr; // used to not multiply allocate memory

			// Read discretization
			const int nComp = paramProvider.getInt("NCOMP");
			if (nComp < 1)
				throw InvalidParameterException("Field NCOMP has to be at least 1, but is " + std::to_string(nComp));

			_disc.nComp = nComp;

			const int nPartype = paramProvider.getInt("NPARTYPE");
			if (nPartype != 1)
				throw InvalidParameterException("Number of particle types must be 1 for LUMPED_RATE_MODEL_WITHOUT_PORES, i.e. particles without film diffusion");

			paramProvider.pushScope("particle_type_000");

			if (paramProvider.getBool("HAS_FILM_DIFFUSION"))
				throw InvalidParameterException("HAS_FILM_DIFFUSION must be false for LUMPED_RATE_MODEL_WITHOUT_PORES");
			if (paramProvider.exists("HAS_PORE_DIFFUSION") ? paramProvider.getBool("HAS_PORE_DIFFUSION") : false)
				throw InvalidParameterException("HAS_PORE_DIFFUSION must be false for LUMPED_RATE_MODEL_WITHOUT_PORES");
			if (paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false)
				throw InvalidParameterException("HAS_SURFACE_DIFFUSION must be false for LUMPED_RATE_MODEL_WITHOUT_PORES");

			std::vector<int> nBound;
			nBound = paramProvider.getIntArray("NBOUND");
			if (nBound.size() < _disc.nComp)
				throw InvalidParameterException("Field NBOUND contains too few elements (NCOMP = " + std::to_string(_disc.nComp) + " required)");

			// _disc.nBound is unsigned, so a negative entry would turn into a huge number of bound states
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				if (nBound[comp] < 0)
					throw InvalidParameterException("Field NBOUND has to be non-negative, but entry " + std::to_string(comp) + " is " + std::to_string(nBound[comp]));
			}

			if (firstConfigCall)
				_disc.nBound = new unsigned int[_disc.nComp];
			std::copy_n(nBound.begin(), _disc.nComp, _disc.nBound);

			paramProvider.popScope();

			paramProvider.pushScope("discretization");

			const std::string linearSolverName = paramProvider.exists("LINEAR_SOLVER") ? paramProvider.getString("LINEAR_SOLVER") : "Band";

			_bandedSolver = (linearSolverName == "Band");

			if (firstConfigCall)
				_linearSolver = cadet::linalg::setLinearSolver(_bandedSolver ? "SparseLU" : linearSolverName);

			// A finite volume cell is a single node, which is all that separates the two
			// discretizations here: everything below this point is expressed in discrete points.
			const std::string spatialMethod = paramProvider.exists("SPATIAL_METHOD") ? paramProvider.getString("SPATIAL_METHOD") : "DG";

			if (spatialMethod == "DG")
			{
				// The counts below are unsigned, so a negative value read from the input has to be
				// rejected before the assignment, where it would turn into a huge number of nodes
				// or elements. POLYDEG was also read outside of the branch that needs it, which
				// fails whenever the field is absent and the default is meant to apply.
				if (paramProvider.exists("POLYDEG"))
				{
					const int polyDeg = paramProvider.getInt("POLYDEG");
					if (polyDeg < 1)
						throw InvalidParameterException("Polynomial degree (POLYDEG) must be at least 1, but is " + std::to_string(polyDeg));

					_disc.polyDeg = static_cast<unsigned int>(polyDeg);
				}
				else
					_disc.polyDeg = 4u; // default value

				if (_disc.polyDeg < 3)
					LOG(Warning) << "Polynomial degree > 2 in bulk discretization (cf. POLYDEG) is always recommended for performance reasons.";

				_disc.nNodes = _disc.polyDeg + 1;

				if (paramProvider.exists("NELEM"))
				{
					const int nElem = paramProvider.getInt("NELEM");
					if (nElem < 1)
						throw InvalidParameterException("Field NELEM has to be at least 1, but is " + std::to_string(nElem));

					_disc.nElem = static_cast<unsigned int>(nElem);
				}
				else if (paramProvider.exists("NCOL"))
				{
					const int nCol = paramProvider.getInt("NCOL");
					if (nCol < 1)
						throw InvalidParameterException("Field NCOL has to be at least 1, but is " + std::to_string(nCol));

					_disc.nElem = std::max(1u, static_cast<unsigned int>(nCol) / _disc.nNodes); // number of elements is rounded down
				}
				else
					throw InvalidParameterException("Specify field NELEM (or NCOL)");
			}
			else if (spatialMethod == "FV")
			{
				_disc.polyDeg = 0u;
				_disc.nNodes = 1u;

				const int nCol = paramProvider.getInt("NCOL");
				if (nCol < 1)
					throw InvalidParameterException("Field NCOL has to be at least 1, but is " + std::to_string(nCol));

				_disc.nElem = static_cast<unsigned int>(nCol);
			}
			else
				throw InvalidParameterException("Unknown spatial discretization method " + spatialMethod);

			if (_disc.nElem < 1)
				throw InvalidParameterException("Number of column elements must be at least 1!");

			_disc.nPoints = _disc.nNodes * _disc.nElem;

			// Precompute offsets and total number of bound states (DOFs in solid phase)
			if (firstConfigCall)
				_disc.boundOffset = new unsigned int[_disc.nComp];
			_disc.boundOffset[0] = 0;
			for (unsigned int i = 1; i < _disc.nComp; ++i)
			{
				_disc.boundOffset[i] = _disc.boundOffset[i - 1] + _disc.nBound[i - 1];
			}
			_disc.strideBound = _disc.boundOffset[_disc.nComp - 1] + _disc.nBound[_disc.nComp - 1];

			// Determine whether analytic Jacobian should be used but don't set it right now.
			// We need to setup Jacobian matrices first.
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
			const bool analyticJac = paramProvider.getBool("USE_ANALYTIC_JACOBIAN");
#else
			const bool analyticJac = false;
#endif

			// Allocate space for initial conditions
			_initC.resize(_disc.nElem * _disc.nNodes * _disc.nComp);
			_initCs.resize(_disc.nElem * _disc.nNodes * _disc.strideBound);

			// Create nonlinear solver for consistent initialization
			configureNonlinearSolver(paramProvider);

			paramProvider.popScope();

			const unsigned int strideNode = _disc.nComp + _disc.strideBound;
			const bool transportSuccess = _convDispOp.configureModelDiscretization(paramProvider, helper, _disc.nComp, _disc.nElem, _disc.polyDeg, strideNode);

			_disc.curSection = -1;

			// Allocate memory
			Indexer idxr(_disc);

			const unsigned int nPureDofs = (_disc.nComp + _disc.strideBound) * _disc.nPoints;

			if (!_bandedSolver)
			{
				_jac.resize(nPureDofs, nPureDofs);
				_jacDisc.resize(nPureDofs, nPureDofs);
			}
			else
			{
				// Flow reversal swaps the two bandwidths, which leaves the number of diagonals
				// unchanged, so the Jacobian is allocated with the partition of forward flow.
				// The factorization fills the lower band up to the upper bandwidth, so the
				// discretized Jacobian reserves the wider of the two on both sides and takes the
				// partition of forward flow within that allocation.
				// Binding couples states within a node and stays inside the transport bandwidth.
				const unsigned int lb = _convDispOp.jacobianLowerBandwidth();
				const unsigned int ub = _convDispOp.jacobianUpperBandwidth();
				const unsigned int halfBandwidth = std::max(lb, ub);
				_jacBand.resize(nPureDofs, lb, ub);
				_jacDiscBand.resize(nPureDofs, halfBandwidth, halfBandwidth);
				_jacDiscBand.repartition(lb, ub);
			}

			const std::size_t algebraicStride = _disc.nComp + _disc.strideBound;
			_algebraicJac.resize(static_cast<std::size_t>(_disc.nPoints) * algebraicStride * algebraicStride);
			_algebraicJacPivots.resize(static_cast<std::size_t>(_disc.nPoints) * algebraicStride);
			// jacobian pattern is set and analyzed after reactions are configured

			// Set whether analytic Jacobian is used
			useAnalyticJacobian(analyticJac);

			// ==== Construct and configure binding model

			clearBindingModels();
			_binding.push_back(nullptr);

			paramProvider.pushScope("particle_type_000");

			if (paramProvider.exists("ADSORPTION_MODEL"))
				_binding[0] = helper.createBindingModel(paramProvider.getString("ADSORPTION_MODEL"));
			else
				_binding[0] = helper.createBindingModel("NONE");

			if (!_binding[0])
				throw InvalidParameterException("Unknown binding model " + paramProvider.getString("ADSORPTION_MODEL"));

			bool bindingConfSuccess = true;
			if (_binding[0]->usesParamProviderInDiscretizationConfig())
				paramProvider.pushScope("adsorption");

			bindingConfSuccess = _binding[0]->configureModelDiscretization(paramProvider, _disc.nComp, _disc.nBound, _disc.boundOffset);

			if (_binding[0]->usesParamProviderInDiscretizationConfig())
				paramProvider.popScope();

			paramProvider.popScope();

			// ==== Construct and configure dynamic reaction model
			bool reactionConfSuccess = true;
			_reaction.clearDynamicReactionModels();

			bool hasReactions = false;
			if (paramProvider.exists("NREAC_LIQUID"))
			{
				hasReactions = true;
				int nReactions = paramProvider.getInt("NREAC_LIQUID");
				reactionConfSuccess = _reaction.configureDiscretization("liquid",
					nReactions,
					_disc.nComp,
					_disc.nBound,
					_disc.boundOffset,
					paramProvider,
					helper) && reactionConfSuccess;
			}

			if (paramProvider.exists("particle_type_000"))
			{
				paramProvider.pushScope("particle_type_000");

				if (paramProvider.exists("NREAC_CROSS_PHASE"))
				{
					hasReactions = true;
					int nReactions = paramProvider.getInt("NREAC_CROSS_PHASE");
					reactionConfSuccess = _reaction.configureDiscretization("cross_phase",
						nReactions,
						_disc.nComp,
						_disc.nBound,
						_disc.boundOffset,
						paramProvider,
						helper) && reactionConfSuccess;
				}
				if (paramProvider.exists("NREAC_SOLID"))
				{
					hasReactions = true;
					int nReactions = paramProvider.getInt("NREAC_SOLID");
					reactionConfSuccess = _reaction.configureDiscretization("solid",
						nReactions,
						_disc.nComp,
						_disc.nBound,
						_disc.boundOffset,
						paramProvider,
						helper) && reactionConfSuccess;
				}

					paramProvider.popScope();
			}
			if (!hasReactions)
			{
				_reaction.empty();
			}

			// Setup the memory for tempState based on state vector
			if (firstConfigCall)
				_tempState = new double[numDofs()];

			return transportSuccess && bindingConfSuccess && reactionConfSuccess;
		}

		template <typename ConvDispOperator>
		bool LumpedRateModelWithoutPores<ConvDispOperator>::configure(IParameterProvider& paramProvider)
		{
			_parameters.clear();

			// Read geometry parameters
			//
			// TOTAL_POROSITY is either a single value, or one value per axial node. The latter describes a
			// packing density that varies along the flow path, which the transport operator sees only
			// through the flow through area w = eps_t * A, computed from its own geometric area once it has
			// been handed the profile. The flow rate must then not be divided by the porosity a second
			// time, which is why setFlowRates() hands the transport operator a porosity of one in that case.
			//
			// This has to happen before the transport operator is configured, since configure() assembles
			// the geometry dependent operators, which a profile is baked into.
			readScalarParameterOrArray(_totalPorosity, paramProvider, "TOTAL_POROSITY", 1);

			// A single value is held once and read by every node, see totalPorosity(). The stride
			// between the values of two nodes is what distinguishes the two cases.
			_porosityStride = (_totalPorosity.size() == 1) ? 0u : 1u;
			_unitPorosity = 1.0;

			if (!axiallyConstantTotalPorosity() && (_totalPorosity.size() != _disc.nPoints))
			{
				throw InvalidParameterException("Field TOTAL_POROSITY must have either 1 or " + std::to_string(_disc.nPoints) +
					" entries (one per discrete bulk point), but has " + std::to_string(_totalPorosity.size()));
			}

			for (unsigned int i = 0; i < _totalPorosity.size(); ++i)
			{
				const double eps = static_cast<double>(_totalPorosity[i]);
				if (!(eps > 0.0) || (eps > 1.0))
					throw InvalidParameterException("Field TOTAL_POROSITY must be in (0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(eps));
			}

			// The profile is handed over as a pointer into _totalPorosity, so that a parameter update is
			// picked up at the next section transition, when the operators are reassembled. Operators that
			// cannot represent a varying weight report this here; the model builder already routes a
			// varying porosity to one that can, so this is the second line of defence.
			if (!_convDispOp.setPorosityProfile(_totalPorosity.data(), static_cast<unsigned int>(_totalPorosity.size())))
				throw InvalidParameterException("The transport operator of unit " + std::to_string(_unitOpIdx) + " does not support an axially varying TOTAL_POROSITY");

			_convDispOp.configure(_unitOpIdx, paramProvider, _parameters);

			// Add parameters to map
			if (axiallyConstantTotalPorosity())
				_parameters[makeParamId(hashString("TOTAL_POROSITY"), _unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_totalPorosity[0];
			else
			{
				// A nodal TOTAL_POROSITY is registered so that its values can be updated, but it does not
				// support parameter sensitivities: the transport operator folds the porosity into its area
				// weight, which is a plain double, so the derivative of the transport term with respect to
				// the porosity is lost and only the solid phase source would contribute. Sensitivities are
				// therefore only correct for a single TOTAL_POROSITY, which reaches the operator as an
				// active through the interstitial velocity, see setFlowRates().
				registerParam1DArray(_parameters, _totalPorosity, [=, this](bool multi, unsigned int node) { return makeParamId(hashString("TOTAL_POROSITY"), _unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, node); });
			}

			// Register initial conditions parameters
			for (unsigned int i = 0; i < _disc.nComp; ++i)
				_parameters[makeParamId(hashString("INIT_C"), _unitOpIdx, i, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = _initC.data() + i;

			if (_binding[0])
			{
				std::vector<ParameterId> initParams(_disc.strideBound);
				_binding[0]->fillBoundPhaseInitialParameters(initParams.data(), _unitOpIdx, cadet::ParTypeIndep);

				for (unsigned int i = 0; i < _disc.strideBound; ++i)
					_parameters[initParams[i]] = _initCs.data() + i;
			}

			// Reconfigure binding model
			paramProvider.pushScope("particle_type_000");

			bool bindingConfSuccess = true;
			if (_binding[0] && paramProvider.exists("adsorption") && _binding[0]->requiresConfiguration())
			{
				paramProvider.pushScope("adsorption");
				bindingConfSuccess = _binding[0]->configure(paramProvider, _unitOpIdx, cadet::ParTypeIndep);
				paramProvider.popScope();
			}

			// Reconfigure dynamic reaction model
			bool dynReactionConfSuccess = true;
			bool hasReaction = false;
			if (paramProvider.exists("NREAC_CROSS_PHASE"))
			{
				dynReactionConfSuccess = _reaction.configure("cross_phase", 0, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;
				hasReaction = true;
			}
			if (paramProvider.exists("NREAC_SOLID"))
			{
				dynReactionConfSuccess = _reaction.configure("solid", 0, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;
				hasReaction = true;

			}

			paramProvider.popScope();// particle_type_000

			if (paramProvider.exists("NREAC_LIQUID"))
			{
				dynReactionConfSuccess = _reaction.configure("liquid", 0, _unitOpIdx, paramProvider, true) && dynReactionConfSuccess;
				hasReaction = true;
			}

			_cMVectorEntries.resize(_disc.nComp);
			useAnalyticJacobian(_analyticJac);

			// Band storage is dense within its bandwidth and needs no pattern
			if (!_bandedSolver)
			{
				setPattern(_jac, true, hasReaction);
				setPattern(_jacDisc, true, hasReaction);

				// the solver repetitively solves the linear system with a static pattern of the jacobian (set above).
				// The goal of analyzePattern() is to reorder the nonzero elements of the matrix, such that the factorization step creates less fill-in
				_linearSolver->analyzePattern(_jacDisc, 0, static_cast<int>(_jacDisc.rows()));
			}
			else
			{
				// The conserved moiety rows mix the liquid rows of a node, which widens the band on both
				// sides. The reactions are only known here, so the two band matrices that
				// configureModelDiscretization() sized for transport and binding alone are resized.
				const unsigned int ext = conservedMoietyBandwidthExtension();
				const unsigned int lb = _convDispOp.jacobianLowerBandwidth() + ext;
				const unsigned int ub = _convDispOp.jacobianUpperBandwidth() + ext;
				const unsigned int halfBandwidth = std::max(lb, ub);
				_jacBand.resize(numPureDofs(), lb, ub);
				_jacDiscBand.resize(numPureDofs(), halfBandwidth, halfBandwidth);
				_jacDiscBand.repartition(lb, ub);
			}

			resizeConservedMoietyJacobianBuffer();

			return bindingConfSuccess && dynReactionConfSuccess;
		}

		/**
		 * @brief Sizes the buffer that holds the Jacobian entries of one node's liquid rows
		 * @details The conserved moiety transform reads a node's liquid rows into this buffer before it
		 *          writes the mixed rows back, so the buffer has to hold the widest of these rows. How
		 *          many entries a row has depends on the Jacobian storage and, for the sparse one, on
		 *          the pattern, which the flow direction mirrors. It is therefore sized again whenever
		 *          the pattern is rebuilt.
		 */
		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::resizeConservedMoietyJacobianBuffer()
		{
			const auto& cm = _reaction.conservedMoieties("liquid");

			_cMJacobianEntries.clear();
			if (!cm.hasRapidEquilibrium())
				return;

			Indexer idxr(_disc);
			std::size_t maxEntries = 0;
			for (unsigned int point = 0; point < _disc.nPoints; ++point)
			{
				const int pointOffset = point * idxr.strideColNode();
				maxEntries = std::max(maxEntries, cm.matrixBufferSize(jacobian(), _disc.nComp, pointOffset, 0, jacobian().cols()));
			}

			_cMJacobianEntries.resize(maxEntries);
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::threadLocalMemorySize() const CADET_NOEXCEPT
		{
			LinearMemorySizer lms;

			// Memory for parts::cell::residualKernel = residualImpl()
			if (_binding[0] && _binding[0]->requiresWorkspace())
				lms.addBlock(_binding[0]->workspaceSize(_disc.nComp, _disc.strideBound, _disc.nBound));

			_reaction.setWorkspaceRequirements("cross_phase", _disc.nComp, _disc.strideBound, lms);
			_reaction.setWorkspaceRequirements("solid", _disc.nComp, _disc.strideBound, lms);
			_reaction.setWorkspaceRequirements("liquid", _disc.nComp, _disc.strideBound, lms);

			// Conserved moiety transform in residualImpl()
			lms.add<active>(_disc.nComp);

			lms.commit();
			const std::size_t resKernelSize = lms.bufferSize();

			// Memory for consistentInitialSensitivity()
			lms.add<double>(_disc.strideBound);
			lms.add<double>(_disc.strideBound);

			lms.commit();

			// Memory for consistentInitialState()
			const unsigned int maxProblemSize = _disc.nComp + _disc.strideBound;
			lms.add<double>(_nonlinearSolver->workspaceSize(maxProblemSize));
			lms.add<double>(maxProblemSize);
			lms.add<double>(maxProblemSize);
			lms.add<double>(maxProblemSize);
			lms.add<double>(maxProblemSize * maxProblemSize);
			lms.add<double>(maxProblemSize * maxProblemSize);
			lms.add<double>(_disc.nComp);
			lms.add<lapackInt_t>(maxProblemSize);
			lms.addBlock(_binding[0]->workspaceSize(_disc.nComp, _disc.strideBound, _disc.nBound));
			lms.addBlock(resKernelSize);

			lms.commit();

			return lms.bufferSize();
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::conservedMoietyBandwidthExtension() const CADET_NOEXCEPT
		{
			const auto& cm = _reaction.conservedMoieties("liquid");
			return (cm.isEnabled() && (cm.numEquilibriumReactions() > 0) && (_disc.nComp > 0)) ? _disc.nComp - 1 : 0;
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::useAnalyticJacobian(const bool analyticJac)
		{
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
			_analyticJac = analyticJac;
			if (!_analyticJac)
				_jacobianAdDirs = _convDispOp.requiredADdirs() + 2u * conservedMoietyBandwidthExtension();
			else
				_jacobianAdDirs = 0;
#else
			_analyticJac = false;
			_jacobianAdDirs = _convDispOp.requiredADdirs() + 2u * conservedMoietyBandwidthExtension();
#endif
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx, const ConstSimulationState& simState, const AdJacobianParams& adJac)
		{
			Indexer idxr(_disc);

			// ConvectionDispersionOperator tells us whether flow direction has changed
			const bool flowDirectionChanged = _convDispOp.notifyDiscontinuousSectionTransition(t, secIdx, _jacInlet);

			// The reconstruction stencil mirrors with the flow direction, which swaps the two
			// bandwidths of the transport Jacobian and moves its pattern. The pattern is therefore
			// rebuilt for the section that is about to be computed, after the operator has been
			// told about it, and the sparse solver analyzes the pattern it will be handed.
			if (!_bandedSolver)
			{
				setPattern(_jac, true, _reaction.hasReactions());
				setPattern(_jacDisc, true, _reaction.hasReactions());
				_linearSolver->analyzePattern(_jacDisc, 0, static_cast<int>(_jacDisc.rows()));
				resizeConservedMoietyJacobianBuffer();
			}

			// The pattern has just been rebuilt, so the next Jacobian assembly is checked against it
			_checkJacobianPattern = true;

			// (re)compute DG Jaconian blocks
			updateSection(secIdx);

			if (!flowDirectionChanged && (secIdx != 0))
				return;

			// The operator reports the bandwidths of forward flow, which the reversed flow swaps.
			// Factorizing the true partition instead of the wider symmetric one it was allocated
			// with saves work in every band LU, see configureModelDiscretization().
			if (_bandedSolver)
			{
				const unsigned int ext = conservedMoietyBandwidthExtension();
				const unsigned int lb = _convDispOp.jacobianLowerBandwidth() + ext;
				const unsigned int ub = _convDispOp.jacobianUpperBandwidth() + ext;
				if (_convDispOp.forwardFlow())
				{
					_jacBand.repartition(lb, ub);
					_jacDiscBand.repartition(lb, ub);
				}
				else
				{
					_jacBand.repartition(ub, lb);
					_jacDiscBand.repartition(ub, lb);
				}

				// Repartitioning keeps the memory and only moves the main diagonal within it, so every
				// value it holds now belongs to a different column. The assembly from AD writes the
				// entries of the new partition but leaves the rest of the band alone, which would read
				// the old values back at their shifted positions.
				_jacBand.setAll(0.0);
				_jacDiscBand.setAll(0.0);

				// A row at the top or the bottom of the matrix is clipped by the lower or the upper
				// band, so the swapped partition can leave a different number of entries behind
				resizeConservedMoietyJacobianBuffer();
			}

			prepareADvectors(adJac);
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::setFlowRates(active const* in, active const* out) CADET_NOEXCEPT
		{
			// An axially varying porosity is already part of the operator's area weight, see configure()
			_convDispOp.setFlowRates(in[0], out[0], axiallyConstantTotalPorosity() ? _totalPorosity[0] : _unitPorosity);
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::reportSolution(ISolutionRecorder& recorder, double const* const solution) const
		{
			Exporter expr(_disc, *this, solution);
			recorder.beginUnitOperation(_unitOpIdx, *this, expr);
			recorder.endUnitOperation();
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::reportSolutionStructure(ISolutionRecorder& recorder) const
		{
			Exporter expr(_disc, *this, nullptr);
			recorder.unitOperationStructure(_unitOpIdx, *this, expr);
		}


		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::requiredADdirs() const CADET_NOEXCEPT
		{
			const unsigned int numDirsBinding = maxBindingAdDirs();
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
			return numDirsBinding + _jacobianAdDirs;
#else
			return numDirsBinding + _jacobianAdDirs;
#endif
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::prepareADvectors(const AdJacobianParams& adJac) const
		{
			// Early out if AD Jacobian is disabled
			if (!adJac.adY)
				return;

			Indexer idxr(_disc);
			// @todo use more efficient seed vectors. currently, we treat the jacobian as banded, but the pattern is actually more sparse when multiple components are considered
			// (note that active type directions are limited)
			// We have different jacobian structure for exact integration and collocation DG scheme, i.e. we need different seed vectors
			// collocation DG: 2 * N_n * (N_c + N_q) + 1 = total bandwidth (main diagonal entries maximally depend on the next and last N_n liquid phase entries of same component)
			//    ex. int. DG: 4 * N_n * (N_c + N_q) + 1 = total bandwidth (main diagonal entries maximally depend on the next and last 2*N_n liquid phase entries of same component)
			// The operator reports the bandwidths of forward flow, which the reversed flow swaps
			const int lowerBandwidth = (_convDispOp.forwardFlow() ? _convDispOp.jacobianLowerBandwidth() : _convDispOp.jacobianUpperBandwidth()) + conservedMoietyBandwidthExtension();
			const int upperBandwidth = (_convDispOp.forwardFlow() ? _convDispOp.jacobianUpperBandwidth() : _convDispOp.jacobianLowerBandwidth()) + conservedMoietyBandwidthExtension();

			ad::prepareAdVectorSeedsForBandMatrix(adJac.adY + _disc.nComp, adJac.adDirOffset, numPureDofs(), lowerBandwidth, upperBandwidth, lowerBandwidth);
		}

		/**
		 * @brief Extracts the system Jacobian from band compressed AD seed vectors
		 * @param [in] adRes Residual vector of AD datatypes with band compressed seed vectors
		 * @param [in] adDirOffset Number of AD directions used for non-Jacobian purposes (e.g., parameter sensitivities)
		 */
		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::extractJacobianFromAD(active const* const adRes, unsigned int adDirOffset)
		{
			Indexer idxr(_disc);

			const active* const adVec = adRes + idxr.offsetC();
			// The operator reports the bandwidths of forward flow, which the reversed flow swaps
			const int lowerBandwidth = (_convDispOp.forwardFlow() ? _convDispOp.jacobianLowerBandwidth() : _convDispOp.jacobianUpperBandwidth()) + conservedMoietyBandwidthExtension();
			const int upperBandwidth = (_convDispOp.forwardFlow() ? _convDispOp.jacobianUpperBandwidth() : _convDispOp.jacobianLowerBandwidth()) + conservedMoietyBandwidthExtension();

			int diagDir = lowerBandwidth;
			const int nRows = numPureDofs();
			const int colOffset = 0;

			ad::extractBandedBlockEigenJacobianFromAd(adVec, adDirOffset, diagDir, lowerBandwidth, upperBandwidth, colOffset, nRows, jacobian());

		}

#ifdef CADET_CHECK_ANALYTIC_JACOBIAN

		/**
		 * @brief Compares the analytical Jacobian with a Jacobian derived by AD
		 * @details The analytical Jacobian is assumed to be stored in the corresponding band matrices.
		 * @param [in] adRes Residual vector of AD datatypes with band compressed seed vectors
		 * @param [in] adDirOffset Number of AD directions used for non-Jacobian purposes (e.g., parameter sensitivities)
		 */
		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::checkAnalyticJacobianAgainstAd(active const* const adRes, unsigned int adDirOffset)
		{
			Indexer idxr(_disc);

			// The operator reports the bandwidths of forward flow, which the reversed flow swaps
			const int lowerBandwidth = (_convDispOp.forwardFlow() ? _convDispOp.jacobianLowerBandwidth() : _convDispOp.jacobianUpperBandwidth()) + conservedMoietyBandwidthExtension();
			const int upperBandwidth = (_convDispOp.forwardFlow() ? _convDispOp.jacobianUpperBandwidth() : _convDispOp.jacobianLowerBandwidth()) + conservedMoietyBandwidthExtension();
			const int stride = lowerBandwidth + 1 + upperBandwidth;

			const double maxDiff = ad::compareBandedEigenJacobianWithAd(adRes + idxr.offsetC(), adDirOffset, lowerBandwidth, lowerBandwidth, upperBandwidth, 0, numPureDofs(), jacobian(), 0);

			if (maxDiff > 1e-6)
				int jojo = 0;

			LOG(Debug) << "AD dir offset: " << adDirOffset << " DiagBlockSize: " << stride << " MaxDiff: " << maxDiff;
		}

#endif
		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::jacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerResidual);

			_factorizeJacobian = true;

			if (_analyticJac)
				return residualImpl<double, double, double, true, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
			else
				return residualWithJacobian(simTime, ConstSimulationState{ simState.vecStateY, nullptr }, nullptr, adJac, threadLocalMem);
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerResidual);

			// Evaluate residual do not compute Jacobian or parameter sensitivities
			return residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::residualWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerResidual);

			//FDjac = calcFDJacobian(static_cast<const double*>(simState.vecStateY), static_cast<const double*>(simState.vecStateYdot), simTime, threadLocalMem, 2.0); // debug code

			// Evaluate residual, use AD for Jacobian if required but do not evaluate parameter derivatives
			return residual(simTime, simState, res, adJac, threadLocalMem, true, false);
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res,
			const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem, bool updateJacobian, bool paramSensitivity)
		{
			if (updateJacobian)
			{
				_factorizeJacobian = true;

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
		int LumpedRateModelWithoutPores<ConvDispOperator>::residualImpl(double t, unsigned int secIdx, StateType const* const y_, double const* const yDot_, ResidualType* const res_, util::ThreadLocalStorage& threadLocalMem)
		{
			Indexer idxr(_disc);

			linalg::JacobianMatrixView jac = jacobian();

			if constexpr (wantRes && wantJac && std::is_same_v<StateType, double>)
			{
				// Without modified Newton the Jacobian is rebuilt on every residual evaluation, so
				// both come from a single sweep of the transport stencil where the operator offers one
				Eigen::Map<Eigen::Vector<ResidualType, Dynamic>> resi(res_, numDofs());
				resi.setZero();
				jac.setZero();
				_convDispOp.residualWithTransportJacobian(*this, t, secIdx, y_, yDot_, res_, jac, _jacInlet, 0);
			}
			else
			{
				if (wantRes)
				{
					Eigen::Map<Eigen::Vector<ResidualType, Dynamic>> resi(res_, numDofs());
					resi.setZero();
					_convDispOp.residual(*this, t, secIdx, y_, yDot_, res_, typename cadet::ParamSens<ParamType>::enabled());
				}
				if (wantJac)
				{
					jac.setZero();
					_convDispOp.calcTransportJacobian(*this, t, secIdx, jac, _jacInlet, 0, y_);
				}
			}

			if (wantJac)
			{
				// Band storage is dense within its bandwidth and holds no pattern that could be missed
				if (cadet_unlikely(_checkJacobianPattern && !_bandedSolver))
				{
					_checkJacobianPattern = false;
					linalg::checkJacobianPattern<false>(_jac, "analytic transport Jacobian", _unitOpIdx);
				}
			}

			/* Compute binding, reaction residual */

			if (_bandedSolver)
				residualBindingImpl<StateType, ResidualType, ParamType, wantJac, wantRes>(t, secIdx, y_, yDot_, res_, _jacBand, threadLocalMem);
			else
				residualBindingImpl<StateType, ResidualType, ParamType, wantJac, wantRes>(t, secIdx, y_, yDot_, res_, jac, threadLocalMem);

			const auto& cm = _reaction.conservedMoieties("liquid");
			if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			{
				const unsigned int nMoieties = cm.numMoieties();
				const unsigned int nEq = cm.numEquilibriumReactions();

				if (wantRes)
				{
					for (unsigned int point = 0; point < _disc.nPoints; ++point)
					{
						LinearBufferAllocator tlmAlloc = threadLocalMem.get();
						BufferedArray<ResidualType> oldResBuffer = tlmAlloc.array<ResidualType>(_disc.nComp);
						ResidualType* const oldRes = static_cast<ResidualType*>(oldResBuffer);
						const int pointOffset = idxr.offsetC() + point * idxr.strideColNode();
						ResidualType* const resC = res_ + pointOffset;
						std::copy_n(resC, _disc.nComp, oldRes);
						cm.applyToVector(resC, oldRes, _disc.nComp);
						ResidualType* const eqRes = resC + nMoieties;
						std::fill_n(eqRes, nEq, ResidualType{0.0});
						unsigned int eqIdx = 0;
						for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
						{
							if (!reaction)
								continue;
							reaction->residualEquilibriumFlux(t, secIdx, ColumnPosition{_convDispOp.relativeCoordinate(point), 0.0, 0.0}, _disc.nComp, y_ + pointOffset, eqRes, eqIdx, tlmAlloc.manageRemainingMemory());
						}
						cadet_assert(eqIdx == nEq);
					}
				}

				if (wantJac)
				{
					for (unsigned int point = 0; point < _disc.nPoints; ++point)
					{
						LinearBufferAllocator tlmAlloc = threadLocalMem.get();
						const int pointOffset = point * idxr.strideColNode();
						cm.applyToMatrix(jac, _disc.nComp, pointOffset, 0, jac.cols(), _cMJacobianEntries.data(), _cMJacobianEntries.size());
						for (unsigned int reaction = 0; reaction < nEq; ++reaction)
							jac.visitRow(pointOffset + nMoieties + reaction, 0, jac.cols(), [](Eigen::Index, double& value) { value = 0.0; });
						linalg::BandedEigenSparseRowIterator eqJac(jac, pointOffset + nMoieties);
						unsigned int eqIdx = 0;
						for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
						{
							if (!reaction)
								continue;
							reaction->analyticEquilibriumJacobian(t, secIdx, ColumnPosition{_convDispOp.relativeCoordinate(point), 0.0, 0.0}, _disc.nComp, reinterpret_cast<double const*>(y_ + idxr.offsetC() + point * idxr.strideColNode()), eqIdx, nMoieties, eqJac, tlmAlloc.manageRemainingMemory());
						}
						cadet_assert(eqIdx == nEq);
					}
				}
			}

			// Handle inlet DOFs, which are simply copied to res
			if (wantRes)
			{
				for (unsigned int i = 0; i < _disc.nComp; ++i)
					res_[i] = y_[i];
			}

			return 0;
		}

		template <typename ConvDispOperator>
		template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes, typename MatrixType>
		void LumpedRateModelWithoutPores<ConvDispOperator>::residualBindingImpl(double t, unsigned int secIdx, StateType const* const y_, double const* const yDot_, ResidualType* const res_, MatrixType& mat, util::ThreadLocalStorage& threadLocalMem)
		{
			Indexer idxr(_disc);

#ifdef CADET_PARALLELIZE
			tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t blk)
#else
			for (unsigned int blk = 0; blk < _disc.nPoints; ++blk)
#endif
			{
				auto jacIt = jacobianRow(mat, blk * idxr.strideColNode());
				StateType const* const localY = y_ + idxr.offsetC() + idxr.strideColNode() * blk;

				const parts::cell::CellParameters cellResParams
				{
					_disc.nComp,
					_disc.nBound,
					_disc.boundOffset,
					_disc.strideBound,
					_binding[0]->reactionQuasiStationarity(),
					totalPorosity(blk),
					nullptr,
					_binding[0],
					&_reaction
				};

				// Relative position of current node - needed in externally dependent adsorption kinetic
				double z = _convDispOp.relativeCoordinate(blk);
				if (wantRes)
				{
					ResidualType* const localRes = res_ + idxr.offsetC() + idxr.strideColNode() * blk;
					double const* const localYdot = yDot_ ? yDot_ + idxr.offsetC() + idxr.strideColNode() * blk : nullptr;
					parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, decltype(jacIt), wantJac, false>(
						t, secIdx, ColumnPosition{ z, 0.0, 0.0 }, localY, localYdot, localRes, jacIt, cellResParams, threadLocalMem.get()
					);
				}
				else
				{
					parts::cell::residualKernel<StateType, ResidualType, ParamType, parts::cell::CellParameters, decltype(jacIt), wantJac, false, false>(
						t, secIdx, ColumnPosition{ z, 0.0, 0.0 }, localY, nullptr, nullptr, jacIt, cellResParams, threadLocalMem.get()
					);
				}
			} CADET_PARFOR_END;
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::residualSensFwdWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerResidualSens);

			// Evaluate residual for all parameters using AD in vector mode and at the same time update the
			// Jacobian (in one AD run, if analytic Jacobians are disabled)
			return residual(simTime, simState, nullptr, adJac, threadLocalMem, true, true);
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::residualSensFwdAdOnly(const SimulationTime& simTime, const ConstSimulationState& simState, active* const adRes, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerResidualSens);

			// Evaluate residual for all parameters using AD in vector mode
			return residualImpl<double, active, active, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adRes, threadLocalMem);
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::residualSensFwdCombine(const SimulationTime& simTime, const ConstSimulationState& simState,
			const std::vector<const double*>& yS, const std::vector<const double*>& ySdot, const std::vector<double*>& resS, active const* adRes,
			double* const tmp1, double* const tmp2, double* const tmp3)
		{
			BENCH_SCOPE(_timerResidualSens);

			// tmp1 stores result of (dF / dy) * s
			// tmp2 stores result of (dF / dyDot) * sDot

			for (std::size_t param = 0; param < yS.size(); ++param)
			{
				// Directional derivative (dF / dy) * s
				multiplyWithJacobian(SimulationTime{ 0.0, 0u }, ConstSimulationState{ nullptr, nullptr }, yS[param], 1.0, 0.0, tmp1);

				// Directional derivative (dF / dyDot) * sDot
				multiplyWithDerivativeJacobian(SimulationTime{ 0.0, 0u }, ConstSimulationState{ nullptr, nullptr }, ySdot[param], tmp2);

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
		void LumpedRateModelWithoutPores<ConvDispOperator>::multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* yS, double alpha, double beta, double* ret)
		{
			Indexer idxr(_disc);

			// Handle identity matrix of inlet DOFs
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				ret[comp] = (beta == 0.0) ? alpha * yS[comp] : alpha * yS[comp] + beta * ret[comp];
			}

			// Main Jacobian
			if (_bandedSolver)
			{
				_jacBand.multiplyVector(yS + idxr.offsetC(), alpha, beta, ret + idxr.offsetC());
			}
			else
			{
				Eigen::Map<Eigen::VectorXd> ret_vec(ret + idxr.offsetC(), numPureDofs());
				Eigen::Map<const Eigen::VectorXd> yS_vec(yS + idxr.offsetC(), numPureDofs());
				if (beta == 0.0)
					ret_vec = alpha * _jac * yS_vec;
				else
					ret_vec = alpha * _jac * yS_vec + beta * ret_vec;
			}

			// Map inlet DOFs to the column inlet (first bulk cells)
			// Inlet at z = 0 for forward flow, at z = L for backward flow. The inlet block holds the
			// dependence of the inlet adjacent discrete points on the inlet DOFs, so under backward
			// flow it ends at the last point rather than starting at the first. How many points it
			// covers depends on the transport operator: the collocation DG operator upwinds into a
			// single node, the variable cross section operator into a whole element.
			const unsigned int offInlet = _convDispOp.forwardFlow() ? 0u : (_disc.nPoints - static_cast<unsigned int>(_jacInlet.rows())) * idxr.strideColNode();

			const auto& cm = _reaction.conservedMoieties("liquid");
			if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			{
				const auto& L = cm.conservedMoietyMatrix();
				for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
				{
					double inletDirection = 0.0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						inletDirection += L(moiety, comp) * yS[comp];
					for (unsigned int node = 0; node < static_cast<unsigned int>(_jacInlet.rows()); ++node)
						ret[idxr.offsetC() + offInlet + moiety * idxr.strideColComp() + node * idxr.strideColNode()] += alpha * _jacInlet(node, 0) * inletDirection;
				}
			}
			else
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					for (unsigned int node = 0; node < static_cast<unsigned int>(_jacInlet.rows()); ++node)
						ret[idxr.offsetC() + offInlet + comp * idxr.strideColComp() + node * idxr.strideColNode()] += alpha * _jacInlet(node, 0) * yS[comp];
				}
			}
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::multiplyWithDerivativeJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* sDot, double* ret)
		{
			Indexer idxr(_disc);

			_convDispOp.multiplyWithDerivativeJacobian(simTime, sDot, ret);

			for (unsigned int node = 0; node < _disc.nPoints; ++node)
			{
				const unsigned int localOffset = idxr.offsetC() + node * idxr.strideColNode();
				double const* const localSdot = sDot + localOffset;
				double* const localRet = ret + localOffset;

				parts::cell::multiplyWithDerivativeJacobianKernel<false>(localSdot, localRet, _disc.nComp, _disc.nBound, _disc.boundOffset, _disc.strideBound, _binding[0]->reactionQuasiStationarity(), 1.0, invBeta(node));
			}

			const auto& cm = _reaction.conservedMoieties("liquid");
			if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			{
				double* const buffer = _cMVectorEntries.data();
				for (unsigned int point = 0; point < _disc.nPoints; ++point)
				{
					double* const localRet = ret + idxr.offsetC() + point * idxr.strideColNode();
					std::copy_n(localRet, _disc.nComp, buffer);
					cm.applyToDerivativeVector(localRet, buffer, _disc.nComp);
				}
			}

			// Handle inlet DOFs (all algebraic)
			std::fill_n(ret, _disc.nComp, 0.0);
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::setExternalFunctions(IExternalFunction** extFuns, unsigned int size)
		{
			if (_binding[0])
				_binding[0]->setExternalFunctions(extFuns, size);
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::localOutletComponentIndex(unsigned int port) const CADET_NOEXCEPT
		{
			// Inlets are duplicated so need to be accounted for
			if (static_cast<double>(_convDispOp.forwardFlow()))
				// Forward Flow: outlet is last cell
				return _disc.nComp + (_disc.nPoints - 1) * (_disc.nComp + _disc.strideBound);
			else
				// Backward flow: Outlet is first cell
				return _disc.nComp;
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::localInletComponentIndex(unsigned int port) const CADET_NOEXCEPT
		{
			return 0;
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::localOutletComponentStride(unsigned int port) const CADET_NOEXCEPT
		{
			return 1;
		}

		template <typename ConvDispOperator>
		unsigned int LumpedRateModelWithoutPores<ConvDispOperator>::localInletComponentStride(unsigned int port) const CADET_NOEXCEPT
		{
			return 1;
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::expandErrorTol(double const* errorSpec, unsigned int errorSpecSize, double* expandOut)
		{
			// @todo Write this function
		}

		/**
		 * @brief Computes the solution of the linear system involving the system Jacobian
		 * @details The system \f[ \left( \frac{\partial F}{\partial y} + \alpha \frac{\partial F}{\partial \dot{y}} \right) x = b \f]
		 *          has to be solved. The right hand side \f$ b \f$ is given by @p rhs, the Jacobians are evaluated at the
		 *          point \f$(y, \dot{y})\f$ given by @p y and @p yDot. The residual @p res at this point, \f$ F(t, y, \dot{y}) \f$,
		 *          may help with this. Error weights (see IDAS guide) are given in @p weight. The solution is returned in @p rhs.
		 *
		 * @param [in] t Current time point
		 * @param [in] alpha Value of \f$ \alpha \f$ (arises from BDF time discretization)
		 * @param [in] outerTol Error tolerance for the solution of the linear system from outer Newton iteration
		 * @param [in,out] rhs On entry the right hand side of the linear equation system, on exit the solution
		 * @param [in] weight Vector with error weights
		 * @param [in] simState State of the simulation (state vector and its time derivatives) at which the Jacobian is evaluated
		 * @return @c 0 on success, @c -1 on non-recoverable error, and @c +1 on recoverable error
		 */
		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::linearSolve(double t, double alpha, double outerTol, double* const rhs, double const* const weight,
			const ConstSimulationState& simState)
		{
			BENCH_SCOPE(_timerLinearSolve);

			Indexer idxr(_disc);

			bool success = true;
			bool result = true;

			// Assemble Jacobian
			if (!_bandedSolver)
				assembleDiscretizedJacobian(alpha, idxr);

			// solve J x = rhs
			Eigen::Map<VectorXd> r(rhs, numDofs());

			// Factorize Jacobian only if required
			if (_factorizeJacobian)
			{
				if (_bandedSolver)
				{
					assembleDiscretizedJacobianBand(alpha, idxr);
					success = _jacDiscBand.factorize();
				}
				else
				{
					_linearSolver->factorize(_jacDisc, 0, static_cast<int>(_jacDisc.rows()));
					success = _linearSolver->info() == Success;
				}

				if (!success)
					LOG(Error) << "factorization failed";

				_factorizeJacobian = false;
			}

			// Use the factors to solve the linear system
			if (_bandedSolver)
			{
				result = _jacDiscBand.solve(r.data() + idxr.offsetC());
			}
			else
			{
				_linearSolver->solve(r.data() + idxr.offsetC(), numPureDofs());
				result = _linearSolver->info() == Success;
			}

			if (!result)
				LOG(Error) << "solve() failed";

			// Handle inlet DOFs:
			// Inlet at z = 0 for forward flow, at z = L for backward flow. The inlet block ends at
			// the last discrete point under backward flow, see multiplyWithJacobian().
			const unsigned int offInlet = _convDispOp.forwardFlow() ? 0u : (_disc.nPoints - static_cast<unsigned int>(_jacInlet.rows())) * idxr.strideColNode();

			const auto& cm = _reaction.conservedMoieties("liquid");
			if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			{
				const auto& L = cm.conservedMoietyMatrix();
				for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
				{
					double inletValue = 0.0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						inletValue += L(moiety, comp) * r[comp];
					for (unsigned int node = 0; node < static_cast<unsigned int>(_jacInlet.rows()); ++node)
						r[idxr.offsetC() + offInlet + moiety * idxr.strideColComp() + node * idxr.strideColNode()] -= _jacInlet(node, 0) * inletValue;
				}
			}
			else
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					for (unsigned int node = 0; node < static_cast<unsigned int>(_jacInlet.rows()); ++node)
						r[idxr.offsetC() + offInlet + comp * idxr.strideColComp() + node * idxr.strideColNode()] -= _jacInlet(node, 0) * r[comp];
				}
			}

			return (success && result) ? 0 : 1;
		}

		/**
		 * @brief Assembles the Jacobian of the time-discretized equations
		 * @details The system \f[ \left( \frac{\partial F}{\partial y} + \alpha \frac{\partial F}{\partial \dot{y}} \right) x = b \f]
		 *          has to be solved. The system Jacobian of the original equations,
		 *          \f[ \frac{\partial F}{\partial y}, \f]
		 *          is already computed (by AD or manually in residualImpl() with @c wantJac = true). This function is responsible
		 *          for adding
		 *          \f[ \alpha \frac{\partial F}{\partial \dot{y}} \f]
		 *          to the system Jacobian, which yields the Jacobian of the time-discretized equations
		 *          \f[ F\left(t, y_0, \sum_{k=0}^N \alpha_k y_k \right) = 0 \f]
		 *          when a BDF method is used. The time integrator needs to solve this equation for @f$ y_0 @f$, which requires
		 *          the solution of the linear system mentioned above (@f$ \alpha_0 = \alpha @f$ given in @p alpha).
		 *
		 * @param [in] alpha Value of \f$ \alpha \f$ (arises from BDF time discretization)
		 * @param [in] idxr Indexer
		 */
		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::assembleDiscretizedJacobian(double alpha, const Indexer& idxr)
		{
			// set to static jacobian entries
			_jacDisc = _jac;

			linalg::BandedEigenSparseRowIterator jac(_jacDisc, 0);
			const auto& cm = _reaction.conservedMoieties("liquid");
			if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			{
				for (unsigned int point = 0; point < _disc.nPoints; ++point)
				{
					const double invBetaPoint = invBeta(point);
					parts::cell::addConservedMoietyTimeDerivativeToJacobianCell(jac, alpha, static_cast<int>(_disc.nComp), _disc.nBound, _disc.boundOffset,
						_disc.strideBound, _binding[0]->reactionQuasiStationarity(), cm.conservedMoietyMatrix(), cm.numMoieties(),
						[=](int) { return invBetaPoint; });
				}
			}
			else
			{
				// add time derivative jacobian entries (dc_b / dt terms)
				// The bulk block starts at row 0 of this unit operation's Jacobian, which holds no inlet
				// DOFs. Stated explicitly because the FV operator has no default for the block offset.
				_convDispOp.addTimeDerivativeToJacobian(alpha, _jacDisc, 0u);

				// add time derivative jacobian entries (dc_s / dt terms)
				for (unsigned int point = 0; point < _disc.nPoints; ++point)
					addTimeDerivativeToJacobianNode(jac, idxr, alpha, invBeta(point));
			}
		}

		template <typename ConvDispOperator>
		template <typename MatrixType>
		void LumpedRateModelWithoutPores<ConvDispOperator>::assembleTimeDerivativeSystem(MatrixType& mat, const Indexer& idxr,
			const SimulationTime& simTime, double* const rhs, bool withFluxTimeDerivative, util::ThreadLocalStorage& threadLocalMem)
		{
			constexpr bool isBanded = std::is_same_v<MatrixType, linalg::FactorizableBandMatrix>;

			const auto& cm = _reaction.conservedMoieties("liquid");
			const bool hasLiquidEquilibrium = cm.isEnabled() && (cm.numEquilibriumReactions() > 0);

			if constexpr (isBanded)
				mat.setAll(0.0);
			else
			{
				double* const entries = mat.valuePtr();
				for (unsigned int nz = 0; nz < mat.nonZeros(); ++nz)
					entries[nz] = 0.0;
			}

			if (!hasLiquidEquilibrium)
			{
				const int gapNode = idxr.strideColNode() - static_cast<int>(_disc.nComp) * idxr.strideColComp();
				auto jac = jacobianRow(mat, 0);
				for (unsigned int i = 0; i < _disc.nPoints; ++i, jac += gapNode)
					for (unsigned int j = 0; j < _disc.nComp; ++j, ++jac)
						jac[0] += 1.0;
			}

			double* const dFluxDt = _tempState + idxr.offsetC();
			LinearBufferAllocator tlmAlloc = threadLocalMem.get();

			for (unsigned int node = 0; node < _disc.nPoints; ++node)
			{
				const int nodeRow = idxr.strideColNode() * node;
				auto jac = jacobianRow(mat, nodeRow);

				if (hasLiquidEquilibrium)
				{
					// Conserved moiety rows: L * dF / dydot
					const double invBetaNode = invBeta(node);
					parts::cell::addConservedMoietyTimeDerivativeToJacobianCell(jac, 1.0, static_cast<int>(_disc.nComp), _disc.nBound, _disc.boundOffset,
						_disc.strideBound, _binding[0]->reactionQuasiStationarity(), cm.conservedMoietyMatrix(), cm.numMoieties(),
						[=](int) { return invBetaNode; });


					// Algebraic equilibrium rows: their Jacobian is in _jac, the right hand side vanishes
					const int eqRow = nodeRow + static_cast<int>(cm.numMoieties());
					for (unsigned int eq = 0; eq < cm.numEquilibriumReactions(); ++eq)
						copyJacobianRow(mat, eqRow + static_cast<int>(eq));
					
					std::fill_n(rhs + idxr.offsetC() + eqRow, cm.numEquilibriumReactions(), 0.0);
				}
				else
					addTimeDerivativeToJacobianNode(jac, idxr, 1.0, invBeta(node));

				if (!_binding[0]->hasQuasiStationaryReactions())
					continue;

				const int solidRow = idxr.strideColNode() * node + idxr.strideColLiquid();
				linalg::BandedEigenSparseRowIterator jacSolidOrig(jacobian(), solidRow);
				auto jacSolid = jacobianRow(mat, solidRow);

				int const* const mask = _binding[0]->reactionQuasiStationarity();
				double* const qNodeDot = rhs + idxr.offsetC() + solidRow;

				if (withFluxTimeDerivative)
				{
					std::fill_n(dFluxDt, _disc.strideBound, 0.0);
					if (_binding[0]->dependsOnTime())
					{
						const double z = _convDispOp.relativeCoordinate(node);
						_binding[0]->timeDerivativeQuasiStationaryFluxes(simTime.t, simTime.secIdx, ColumnPosition{ z, 0.0, 0.0 },
							qNodeDot - _disc.nComp, qNodeDot, dFluxDt, tlmAlloc);
					}
				}

				for (unsigned int i = 0; i < _disc.strideBound; ++i, ++jacSolid, ++jacSolidOrig)
				{
					if (!mask[i])
						continue;

					if constexpr (isBanded)
						jacSolid.copyRowFrom(_jacBand.row(solidRow + static_cast<int>(i)));
					else
						jacSolid.copyRowFrom(jacSolidOrig);

					qNodeDot[i] = withFluxTimeDerivative ? -dFluxDt[i] : 0.0;
				}
			}
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::assembleDiscretizedJacobianBand(double alpha, const Indexer& idxr)
		{
			// Both matrices hold the same partition, so this is a copy of the stored band
			_jacDiscBand.copyOver(_jacBand);

			linalg::FactorizableBandMatrix::RowIterator jac = _jacDiscBand.row(0);
			const auto& cm = _reaction.conservedMoieties("liquid");
			if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
			{
				for (unsigned int point = 0; point < _disc.nPoints; ++point)
				{
					const double invBetaPoint = invBeta(point);
					parts::cell::addConservedMoietyTimeDerivativeToJacobianCell(jac, alpha, static_cast<int>(_disc.nComp), _disc.nBound, _disc.boundOffset,
						_disc.strideBound, _binding[0]->reactionQuasiStationarity(), cm.conservedMoietyMatrix(), cm.numMoieties(),
						[=](int) { return invBetaPoint; });
				}
			}
			else
			{
				_convDispOp.addTimeDerivativeToJacobian(alpha, _jacDiscBand);

				for (unsigned int j = 0; j < _disc.nPoints; ++j)
					addTimeDerivativeToJacobianNode(jac, idxr, alpha, invBeta(j));
			}
		}
		/**
		 * @brief Adds Jacobian @f$ \frac{\partial F}{\partial \dot{y}} @f$ to cell of system Jacobian
		 * @details Actually adds @f$ \alpha \frac{\partial F}{\partial \dot{y}} @f$, which is useful
		 *          for constructing the linear system in BDF time discretization.
		 * @param [in,out] jac On entry, RowIterator pointing to the beginning of a cell;
		 *                     on exit, the iterator points to the end of the cell
		 * @param [in] idxr Indexer
		 * @param [in] alpha Value of \f$ \alpha \f$ (arises from BDF time discretization)
		 * @param [in] invBeta Inverse porosity term @f$\frac{1}{\beta}@f$
		 */
		template <typename ConvDispOperator>
		template <typename RowIteratorType>
		void LumpedRateModelWithoutPores<ConvDispOperator>::addTimeDerivativeToJacobianNode(RowIteratorType& jac, const Indexer& idxr, double alpha, double invBeta) const
		{
			// Mobile phase
			for (int comp = 0; comp < static_cast<int>(_disc.nComp); ++comp, ++jac)
			{
				// dc / dt is handled by convection dispersion operator

				// Add derivative with respect to dq / dt to Jacobian
				for (int i = 0; i < static_cast<int>(_disc.nBound[comp]); ++i)
				{
					// Index explanation:
					//   -comp -> go back to beginning of liquid phase
					//   + strideColLiquid() skip to solid phase
					//   + offsetBoundComp() jump to component (skips all bound states of previous components)
					//   + i go to current bound state
					jac[idxr.strideColLiquid() - comp + idxr.offsetBoundComp(comp) + i] += alpha * invBeta;
				}
			}

			// Solid phase
			int const* const qsReaction = _binding[0]->reactionQuasiStationarity();
			for (unsigned int bnd = 0; bnd < _disc.strideBound; ++bnd, ++jac)
			{
				// Add derivative with respect to dynamic states to Jacobian
				if (qsReaction[bnd])
					continue;

				// Add derivative with respect to dq / dt to Jacobian
				jac[0] += alpha;
			}
		}


		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::applyInitialCondition(const SimulationState& simState) const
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

			// Loop over column cells
			for (unsigned int point = 0; point < _disc.nPoints; ++point)
			{
				const unsigned int localOffset = point * idxr.strideColNode();

				// Loop over components in cell
				for (unsigned comp = 0; comp < _disc.nComp; ++comp)
					stateYbulk[localOffset + comp * idxr.strideColComp()] = static_cast<double>(_initC[comp]);

				// Initialize c^s
				for (unsigned int bnd = 0; bnd < _disc.strideBound; ++bnd)
					stateYbulk[localOffset + idxr.strideColLiquid() + bnd] = static_cast<double>(_initCs[bnd]);
			}
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::readInitialCondition(IParameterProvider& paramProvider)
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
			std::vector<double> initCs;

			paramProvider.pushScope("particle_type_000");
			if (paramProvider.exists("INIT_CS"))
				initCs = paramProvider.getDoubleArray("INIT_CS");
			paramProvider.popScope();

			if (initC.size() < _disc.nComp)
				throw InvalidParameterException("INIT_C does not contain enough values for all components");

			if ((_disc.strideBound > 0) && (initCs.size() < _disc.strideBound))
				throw InvalidParameterException("INIT_CS does not contain enough values for all bound states");

			checkNonNegativeField(initC, "INIT_C");
			checkNonNegativeField(initCs, "INIT_CS");

			ad::copyToAd(initC.data(), _initC.data(), _disc.nComp);
			if (!initCs.empty())
				ad::copyToAd(initCs.data(), _initCs.data(), _disc.strideBound);
		}

		/**
		 * @brief Computes consistent initial values (state variables without their time derivatives)
		 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
		 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
		 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
		 *
		 *          The process works in two steps:
		 *          <ol>
		 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).</li>
		 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0.
		 *                 However, because of the algebraic equations, we need additional conditions to fully determine
		 *                 @f$ \dot{y}@f$. By differentiating the algebraic equations with respect to time, we get the
		 *                 missing linear equations (recall that the state vector @f$ y @f$ is fixed).
		 *
		 *     The right hand side of the linear system is given by the negative residual without contribution
		 *     of @f$ \dot{y} @f$ for differential equations and 0 for algebraic equations
		 *     (@f$ -\frac{\partial F}{\partial t}@f$, to be more precise).</li>
		 *          </ol>
		 *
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialLiquidEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem)
		{
			const auto& cm = _reaction.conservedMoieties("liquid");
			if (!cm.isEnabled() || (cm.numEquilibriumReactions() == 0))
				return;

			Indexer idxr(_disc);
			const auto& L = cm.conservedMoietyMatrix();
			const unsigned int nMoieties = cm.numMoieties();
			const unsigned int nEq = cm.numEquilibriumReactions();
			const unsigned int probSize = _disc.nComp;
			if (nMoieties + nEq != probSize)
				throw InvalidParameterException("LumpedRateModelWithoutPores consistent initialization: Invalid liquid equilibrium initialization size");

			linalg::DenseMatrix jacobianMatrix;
			jacobianMatrix.resize(probSize, probSize);
			for (unsigned int point = 0; point < _disc.nPoints; ++point)
			{
				LinearBufferAllocator tlmAlloc = threadLocalMem.get();
				double* const cLocal = vecStateY + idxr.offsetC() + point * idxr.strideColNode();
				const ColumnPosition colPos{_convDispOp.relativeCoordinate(point), 0.0, 0.0};
				BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
				double* const solution = static_cast<double*>(solutionBuffer);
				std::copy_n(cLocal, probSize, solution);
				BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(nMoieties);
				double* const conserved = static_cast<double*>(conservedBuffer);
				cm.applyToVector(conserved, cLocal, probSize);
				BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
				double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

				std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
				{
					mat.setAll(0.0);
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
					{
						for (unsigned int comp = 0; comp < probSize; ++comp)
							mat.native(moiety, comp) = L(moiety, comp);
					}
					unsigned int eqIdx = 0;
					for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;
						reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize, x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
					}
					return eqIdx == nEq;
				};

				std::function<bool(double const* const, double* const)> resFunc = [&](double const* const x, double* const residual)
				{
					cm.applyToVector(residual, x, probSize);
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						residual[moiety] -= conserved[moiety];
					unsigned int eqIdx = 0;
					for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;
						reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, probSize, x, residual + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
					}
					return eqIdx == nEq;
				};

				const bool success = _nonlinearSolver->solve(resFunc, jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);
				const bool validFinalIterate = success || (resFunc(solution, nonlinMem) && (linalg::linfNorm(nonlinMem, probSize) <= errorTol));
				if (validFinalIterate)
					std::copy_n(solution, probSize, cLocal);
				else
					LOG(Error) << "Consistent liquid equilibrium initialization failed at axial point " << point;
			}
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem)
		{
			Indexer idxr(_disc);
			
			// Step 1: Solve algebraic equations
			// Copy quasi-stationary binding mask to a local array that also includes the mobile phase
			std::vector<int> qsMask(_disc.nComp + _disc.strideBound, false);
			int const* const qsMaskSrc = _binding[0]->reactionQuasiStationarity();
			std::copy_n(qsMaskSrc, _disc.strideBound, qsMask.data() + _disc.nComp);

			// Activate mobile phase components that have at least one active bound state
			unsigned int bndStartIdx = 0;
			unsigned int numActiveComp = 0;
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
			{
				for (unsigned int bnd = 0; bnd < _disc.nBound[comp]; ++bnd)
				{
					if (qsMaskSrc[bndStartIdx + bnd])
					{
						++numActiveComp;
						qsMask[comp] = true;
						break;
					}
				}

				bndStartIdx += _disc.nBound[comp];
			}

			const linalg::ConstMaskArray mask{ qsMask.data(), static_cast<int>(_disc.nComp + _disc.strideBound) };
			const int probSize = linalg::numMaskActive(mask);

			//Problem capturing variables here
#ifdef CADET_PARALLELIZE
			BENCH_SCOPE(_timerConsistentInitPar);
			tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t point)
#else
			for (unsigned int point = 0; point < _disc.nPoints; point++)
#endif
			{
				LinearBufferAllocator tlmAlloc = threadLocalMem.get();
				linalg::DenseMatrixView fullJacobianMatrix(_algebraicJac.data() + point * mask.len * mask.len, nullptr, mask.len, mask.len);

				// Relative position of current node - needed in externally dependent adsorption kinetic
				const double z = _convDispOp.relativeCoordinate(point);

				// Get workspace memory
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

				BufferedArray<double> conservedQuantsBuffer = tlmAlloc.array<double>(numActiveComp);
				double* const conservedQuants = static_cast<double*>(conservedQuantsBuffer);

				linalg::DenseMatrixView jacobianMatrix(jacobianMem, _algebraicJacPivots.data() + point * mask.len, probSize, probSize);
				const parts::cell::CellParameters cellResParams
				{
					_disc.nComp,
					_disc.nBound,
					_disc.boundOffset,
					_disc.strideBound,
					_binding[0]->reactionQuasiStationarity(),
					totalPorosity(point),
					nullptr,
					_binding[0],
					nullptr
				};

				const int localOffsetToCell = idxr.offsetC() + point * idxr.strideColNode();
				const int localOffsetInCell = idxr.strideColLiquid();

				// Get pointer to q variables in cell
				double* const qShell = vecStateY + localOffsetToCell + localOffsetInCell;
//				active* const localAdRes = adJac.adRes ? adJac.adRes + localOffsetToCell : nullptr;
//				active* const localAdY = adJac.adY ? adJac.adY + localOffsetToCell : nullptr;

				const ColumnPosition colPos{ z, 0.0, 0.0 };

				// Determine whether nonlinear solver is required
				if (!_binding[0]->preConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - localOffsetInCell, tlmAlloc))
					CADET_PAR_CONTINUE;

				// Extract initial values from current state
				linalg::selectVectorSubset(qShell - _disc.nComp, mask, solution);

				// Save values of conserved moieties
				const double pointPorosity = static_cast<double>(totalPorosity(point));
				const double epsQ = 1.0 - pointPorosity;
				linalg::conservedMoietiesFromPartitionedMask(mask, _disc.nBound, _disc.nComp, qShell - _disc.nComp, conservedQuants, pointPorosity, epsQ);

				std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc;

				jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
				{
					// Prepare input vector by overwriting masked items
					std::copy_n(qShell - _disc.nComp, mask.len, fullX);
					linalg::applyVectorSubset(x, mask, fullX);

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
							bndIdx += _disc.nBound[comp];
							continue;
						}

						mat.native(rIdx, rIdx) = pointPorosity;

						for (unsigned int bnd = 0; bnd < _disc.nBound[comp]; ++bnd, ++bndIdx)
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

				// Apply nonlinear solver
				_nonlinearSolver->solve(
					[&](double const* const x, double* const r)
					{
						// Prepare input vector by overwriting masked items
						std::copy_n(qShell - _disc.nComp, mask.len, fullX);
						linalg::applyVectorSubset(x, mask, fullX);

						// Call residual function. A binding model that reports the point as one it cannot
						// evaluate is passed on, so that the solver shortens its step instead of carrying a
						// residual that is not a number into the next iterate.
						if (parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>(
							simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
							) != 0)
							return false;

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
								bndIdx += _disc.nBound[comp];
								continue;
							}

							r[rIdx] = pointPorosity * x[rIdx] - conservedQuants[rIdx];

							for (unsigned int bnd = 0; bnd < _disc.nBound[comp]; ++bnd, ++bndIdx)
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
				linalg::applyVectorSubset(solution, mask, qShell - idxr.strideColLiquid());

				// Refine / correct solution
				_binding[0]->postConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideColLiquid(), tlmAlloc);
			} CADET_PARFOR_END;
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialLiquidBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem)
		{
			Indexer idxr(_disc);
			const auto& cm = _reaction.conservedMoieties("liquid");
			const unsigned int nMoieties = cm.numMoieties();
			const unsigned int nEq = cm.numEquilibriumReactions();
			if (nMoieties + nEq != _disc.nComp)
				throw InvalidParameterException("LumpedRateModelWithoutPores consistent initialization: Invalid liquid equilibrium initialization size");

			std::vector<int> selectedMask(_disc.nComp + _disc.strideBound, true);
			int const* const qsMask = _binding[0]->reactionQuasiStationarity();
			std::copy_n(qsMask, _disc.strideBound, selectedMask.data() + _disc.nComp);
			const linalg::ConstMaskArray mask{selectedMask.data(), static_cast<int>(selectedMask.size())};
			const int probSize = linalg::numMaskActive(mask);

			for (unsigned int point = 0; point < _disc.nPoints; ++point)
			{
				LinearBufferAllocator tlmAlloc = threadLocalMem.get();
				const int pointOffset = idxr.offsetC() + point * idxr.strideColNode();
				double* const cLocal = vecStateY + pointOffset;
				double* const qLocal = cLocal + _disc.nComp;
				const ColumnPosition colPos{_convDispOp.relativeCoordinate(point), 0.0, 0.0};
				_binding[0]->preConsistentInitialState(simTime.t, simTime.secIdx, colPos, qLocal, cLocal, tlmAlloc);

				BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
				BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
				BufferedArray<double> fullResidualBuffer = tlmAlloc.array<double>(mask.len);
				BufferedArray<double> fullXBuffer = tlmAlloc.array<double>(mask.len);
				BufferedArray<double> jacobianBuffer = tlmAlloc.array<double>(probSize * probSize);
				BufferedArray<double> fullJacobianBuffer = tlmAlloc.array<double>(mask.len * mask.len);
				BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(nMoieties);
				BufferedArray<lapackInt_t> pivotBuffer = tlmAlloc.array<lapackInt_t>(probSize);
				double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);
				double* const solution = static_cast<double*>(solutionBuffer);
				double* const fullResidual = static_cast<double*>(fullResidualBuffer);
				double* const fullX = static_cast<double*>(fullXBuffer);
				double* const conserved = static_cast<double*>(conservedBuffer);
				linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(jacobianBuffer), static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);
				linalg::DenseMatrixView fullJacobianMatrix(static_cast<double*>(fullJacobianBuffer), nullptr, mask.len, mask.len);
				linalg::selectVectorSubset(cLocal, mask, solution);

				const double invBeta = this->invBeta(point);
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					fullResidual[comp] = cLocal[comp];
					for (unsigned int bound = 0; bound < _disc.nBound[comp]; ++bound)
					{
						const unsigned int boundIndex = _disc.boundOffset[comp] + bound;
						if (qsMask[boundIndex])
							fullResidual[comp] += invBeta * qLocal[boundIndex];
					}
				}
				cm.applyToVector(conserved, fullResidual, _disc.nComp);

				const parts::cell::CellParameters cellResParams{_disc.nComp, _disc.nBound, _disc.boundOffset, _disc.strideBound, qsMask, totalPorosity(point), nullptr, _binding[0], nullptr};
				std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
				{
					std::copy_n(cLocal, mask.len, fullX);
					linalg::applyVectorSubset(x, mask, fullX);
					fullJacobianMatrix.setAll(0.0);
					parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, true, true>(simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc);
					mat.setAll(0.0);
					linalg::copyMatrixSubset(fullJacobianMatrix, mask, mask, mat);
					mat.submatrixSetAll(0.0, 0, 0, _disc.nComp, probSize);
					unsigned int selectedBoundColumn = _disc.nComp;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
							mat.native(moiety, comp) = cm.conservedMoietyMatrix()(moiety, comp);
						for (unsigned int bound = 0; bound < _disc.nBound[comp]; ++bound)
						{
							const unsigned int boundIndex = _disc.boundOffset[comp] + bound;
							if (!qsMask[boundIndex])
								continue;
							for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
								mat.native(moiety, selectedBoundColumn) = cm.conservedMoietyMatrix()(moiety, comp) * invBeta;
							++selectedBoundColumn;
						}
					}
					unsigned int eqIdx = 0;
					for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;
						reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp, x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
					}
					return eqIdx == nEq;
				};

				std::function<bool(double const* const, double* const)> resFunc = [&](double const* const x, double* const residual)
				{
					std::copy_n(cLocal, mask.len, fullX);
					linalg::applyVectorSubset(x, mask, fullX);
					parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>(simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc);
					linalg::selectVectorSubset(fullResidual, mask, residual);
					unsigned int selectedBound = _disc.nComp;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						fullResidual[comp] = x[comp];
						for (unsigned int bound = 0; bound < _disc.nBound[comp]; ++bound)
						{
							const unsigned int boundIndex = _disc.boundOffset[comp] + bound;
							if (qsMask[boundIndex])
								fullResidual[comp] += invBeta * x[selectedBound++];
						}
					}
					cm.applyToVector(residual, fullResidual, _disc.nComp);
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						residual[moiety] -= conserved[moiety];
					std::fill_n(residual + nMoieties, nEq, 0.0);
					unsigned int eqIdx = 0;
					for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
					{
						if (!reaction)
							continue;
						reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, _disc.nComp, x, residual + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
					}
					return eqIdx == nEq;
				};

				const bool success = _nonlinearSolver->solve(resFunc, jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);
				const bool validFinalIterate = success || (resFunc(solution, nonlinMem) && (linalg::linfNorm(nonlinMem, probSize) <= errorTol));
				if (validFinalIterate)
					linalg::applyVectorSubset(solution, mask, cLocal);
				else
					LOG(Error) << "Consistent coupled liquid and binding equilibrium initialization failed at axial point " << point;
				_binding[0]->postConsistentInitialState(simTime.t, simTime.secIdx, colPos, qLocal, cLocal, tlmAlloc);
			}
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerConsistentInit);
			const auto& cm = _reaction.conservedMoieties("liquid");
			const bool hasLiquidEquilibrium = cm.isEnabled() && (cm.numEquilibriumReactions() > 0);
			const bool hasBindingEquilibrium = _binding[0]->hasQuasiStationaryReactions();
			if (hasLiquidEquilibrium && hasBindingEquilibrium)
				consistentInitialLiquidBindingEquilibrium(simTime, vecStateY, errorTol, threadLocalMem);
			else if (hasLiquidEquilibrium)
				consistentInitialLiquidEquilibrium(simTime, vecStateY, errorTol, threadLocalMem);
			else if (hasBindingEquilibrium)
				consistentInitialBindingEquilibrium(simTime, vecStateY, errorTol, threadLocalMem);
		}

		/**
		 * @brief Computes consistent initial time derivatives
		 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
		 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
		 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
		 *
		 *          The process works in two steps:
		 *          <ol>
		 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).</li>
		 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0.
		 *                 However, because of the algebraic equations, we need additional conditions to fully determine
		 *                 @f$ \dot{y}@f$. By differentiating the algebraic equations with respect to time, we get the
		 *                 missing linear equations (recall that the state vector @f$ y @f$ is fixed).
		 *
		 *     The right hand side of the linear system is given by the negative residual without contribution
		 *     of @f$ \dot{y} @f$ for differential equations and 0 for algebraic equations
		 *     (@f$ -\frac{\partial F}{\partial t}@f$, to be more precise).</li>
		 *          </ol>
		 *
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerConsistentInit);

			Indexer idxr(_disc);

			// Step 2: Compute the correct time derivative of the state vector

			// Note that the residual has not been negated, yet. We will do that now.
			for (unsigned int i = 0; i < numDofs(); ++i)
				vecStateYdot[i] = -vecStateYdot[i];

			Eigen::Map<VectorXd> yp(vecStateYdot + idxr.offsetC(), numPureDofs());

			if (_bandedSolver)
			{
				assembleTimeDerivativeSystem(_jacDiscBand, idxr, simTime, vecStateYdot, true, threadLocalMem);

				if (!_jacDiscBand.factorize())
					LOG(Error) << "factorization failed in consistent initialization";

				if (!_jacDiscBand.solve(yp.data()))
					LOG(Error) << "Solve failed in consistent initialization";
			}
			else
			{
				assembleTimeDerivativeSystem(_jacDisc, idxr, simTime, vecStateYdot, true, threadLocalMem);

				_linearSolver->factorize(_jacDisc, 0, static_cast<int>(_jacDisc.rows()));

				if (_linearSolver->info() != Success) {
					LOG(Error) << "factorization failed in consistent initialization";
				}

				_linearSolver->solve(yp.data(), static_cast<int>(yp.size()));

				if (_linearSolver->info() != Success) {
					LOG(Error) << "Solve failed in consistent initialization";
				}

				// reset jacobian pattern
				setPattern(_jacDisc, true,_reaction.hasReactions());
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
		 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).</li>
		 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 for the
		 *              mobile phase variables.</li>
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::leanConsistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
		{
			// Step 1 keeps the state as it is, which leaves the liquid equilibrium equations unsolved.
			// They are algebraic and hold no time derivative that leanConsistentInitialTimeDerivative()
			// could use to absorb the resulting residual, so it would remain in the initial state
			// instead of being repaired in step 2.
			if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
				throw InvalidParameterException("LumpedRateModelWithoutPores lean consistent initialization: reactions in rapid equilibrium are not supported yet");
		}

		/**
		 * @brief Computes approximately / partially consistent initial time derivatives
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
		 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).</li>
		 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 for the
		 *              mobile phase variables.</li>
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::leanConsistentInitialTimeDerivative(double t, double const* const vecStateY, double* const vecStateYdot, double* const res, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerConsistentInit);

			Indexer idxr(_disc);

			// Step 2: Compute the correct time derivative of the state vector (only mobile phase DOFs)

			for (unsigned int node = 0; node < _disc.nPoints; ++node)
			{
				// Offset to current cell's c and q variables
				const unsigned int localOffset = idxr.offsetC() + node * idxr.strideColNode();
				const unsigned int localOffsetQ = localOffset + idxr.strideColLiquid();

				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					// dq_{i,j} / dt is assumed to be fixed, so bring it on the right hand side
					for (unsigned int i = 0; i < _disc.nBound[comp]; ++i)
					{
						res[localOffset + comp] += invBeta(node) * vecStateYdot[localOffsetQ + _disc.boundOffset[comp] + i];
					}

					vecStateYdot[localOffset + comp] = -res[localOffset + comp];
				}
			}
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::initializeSensitivityStates(const std::vector<double*>& vecSensY) const
		{
			Indexer idxr(_disc);
			for (std::size_t param = 0; param < vecSensY.size(); ++param)
			{
				double* const stateYbulk = vecSensY[param] + idxr.offsetC();

				// Loop over column cells
				for (unsigned int node = 0; node < _disc.nPoints; ++node)
				{
					const unsigned int localOffset = node * idxr.strideColNode();

					// Loop over components in cell
					for (unsigned comp = 0; comp < _disc.nComp; ++comp)
						stateYbulk[localOffset + comp * idxr.strideColComp()] = _initC[comp].getADValue(param);

					// Initialize c^s
					for (unsigned int bnd = 0; bnd < _disc.strideBound; ++bnd)
						stateYbulk[localOffset + idxr.strideColLiquid() + bnd] = _initCs[bnd].getADValue(param);
				}
			}
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialLiquidEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem)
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
			linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(matrixBuffer), static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);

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
					reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize, vecStateY + pointOffset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
				}
				cadet_assert(eqIdx == cm.numEquilibriumReactions());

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

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialLiquidBindingEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem)
		{
			Indexer idxr(_disc);
			const auto& cm = _reaction.conservedMoieties("liquid");
			const unsigned int nMoieties = cm.numMoieties();
			int const* const qsMask = _binding[0]->reactionQuasiStationarity();
			std::vector<int> selectedMask(_disc.nComp + _disc.strideBound, true);
			std::copy_n(qsMask, _disc.strideBound, selectedMask.data() + _disc.nComp);
			const linalg::ConstMaskArray mask{selectedMask.data(), static_cast<int>(selectedMask.size())};
			const int probSize = linalg::numMaskActive(mask);
			LinearBufferAllocator tlmAlloc = threadLocalMem.get();
			BufferedArray<double> matrixBuffer = tlmAlloc.array<double>(probSize * probSize);
			BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
			BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(probSize);
			BufferedArray<double> componentTotalBuffer = tlmAlloc.array<double>(_disc.nComp);
			BufferedArray<double> fixedSensitivityBuffer = tlmAlloc.array<double>(mask.len);
			BufferedArray<double> initialStateBuffer = tlmAlloc.array<double>(mask.len);
			BufferedArray<lapackInt_t> pivotBuffer = tlmAlloc.array<lapackInt_t>(probSize);
			double* const rhs = static_cast<double*>(rhsBuffer);
			double* const scaleFactors = static_cast<double*>(scaleBuffer);
			double* const componentTotalSensitivity = static_cast<double*>(componentTotalBuffer);
			double* const fixedSensitivity = static_cast<double*>(fixedSensitivityBuffer);
			double* const initialState = static_cast<double*>(initialStateBuffer);
			linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(matrixBuffer), static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);
			linalg::JacobianMatrixView jac = jacobian();

			for (unsigned int point = 0; point < _disc.nPoints; ++point)
			{
				const int stateOffset = idxr.offsetC() + point * idxr.strideColNode();
				const int jacOffset = point * idxr.strideColNode();
				const ColumnPosition colPos{_convDispOp.relativeCoordinate(point), 0.0, 0.0};
				if (!_initState.empty())
					std::copy_n(_initState.data() + point * idxr.strideColNode(), mask.len, initialState);
				else
				{
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						initialState[comp] = static_cast<double>(_initC[comp]);
					for (unsigned int bound = 0; bound < _disc.strideBound; ++bound)
						initialState[_disc.nComp + bound] = static_cast<double>(_initCs[bound]);
				}
				// Recover the bound state used before coupled initialization without storing a per-node delta.
				_binding[0]->preConsistentInitialState(simTime.t, simTime.secIdx, colPos, initialState + _disc.nComp, initialState, tlmAlloc.manageRemainingMemory());
				jacobianMatrix.setAll(0.0);
				linalg::copyMatrixSubset(jac, mask, mask, jacOffset, jacOffset, jacobianMatrix);
				jacobianMatrix.submatrixSetAll(0.0, 0, 0, _disc.nComp, probSize);

				const active invBeta = 1.0 / totalPorosity(point) - 1.0;
				unsigned int selectedBoundColumn = _disc.nComp;
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
						jacobianMatrix.native(moiety, comp) = cm.conservedMoietyMatrix()(moiety, comp);
					componentTotalSensitivity[comp] = vecSensY[stateOffset + comp];
					for (unsigned int bound = 0; bound < _disc.nBound[comp]; ++bound)
					{
						const unsigned int boundIndex = _disc.boundOffset[comp] + bound;
						if (!qsMask[boundIndex])
							continue;
						for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
							jacobianMatrix.native(moiety, selectedBoundColumn) = cm.conservedMoietyMatrix()(moiety, comp) * static_cast<double>(invBeta);
						componentTotalSensitivity[comp] += invBeta.getADValue(param) * (initialState[_disc.nComp + boundIndex] - vecStateY[stateOffset + _disc.nComp + boundIndex]);
						componentTotalSensitivity[comp] += static_cast<double>(invBeta) * vecSensY[stateOffset + _disc.nComp + boundIndex];
						++selectedBoundColumn;
					}
				}

				unsigned int eqIdx = 0;
				for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
				{
					if (!reaction)
						continue;
					reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp, vecStateY + stateOffset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
				}
				cadet_assert(eqIdx == cm.numEquilibriumReactions());
				cm.applyToVector(rhs, componentTotalSensitivity, _disc.nComp);
				for (unsigned int reaction = 0; reaction < cm.numEquilibriumReactions(); ++reaction)
					rhs[nMoieties + reaction] = -adRes[stateOffset + nMoieties + reaction].getADValue(param);

				std::copy_n(vecSensY + stateOffset, mask.len, fixedSensitivity);
				linalg::fillVectorSubset(fixedSensitivity, mask, 0.0);
				unsigned int selectedRow = _disc.nComp;
				for (unsigned int bound = 0; bound < _disc.strideBound; ++bound)
				{
					if (!qsMask[bound])
						continue;
					const int globalRow = jacOffset + _disc.nComp + bound;
					double fixedContribution = 0.0;
					for (unsigned int state = 0; state < static_cast<unsigned int>(mask.len); ++state)
						fixedContribution += jac.coeff(globalRow, jacOffset + state) * fixedSensitivity[state];
					rhs[selectedRow++] = -adRes[stateOffset + _disc.nComp + bound].getADValue(param) - fixedContribution;
				}

				jacobianMatrix.rowScaleFactors(scaleFactors);
				jacobianMatrix.scaleRows(scaleFactors);
				jacobianMatrix.factorize();
				jacobianMatrix.solve(scaleFactors, rhs);
				linalg::applyVectorSubset(rhs, mask, vecSensY + stateOffset);
			}
		}

		/**
		 * @brief Computes consistent initial values and time derivatives of sensitivity subsystems
		 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] and initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$,
		 *          the sensitivity system for a parameter @f$ p @f$ reads
		 *          \f[ \frac{\partial F}{\partial y}(t, y, \dot{y}) s + \frac{\partial F}{\partial \dot{y}}(t, y, \dot{y}) \dot{s} + \frac{\partial F}{\partial p}(t, y, \dot{y}) = 0. \f]
		 *          The initial values of this linear DAE, @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p} @f$
		 *          have to be consistent with the sensitivity DAE. This function updates the initial sensitivity\f$ s_0 \f$ and overwrites the time
		 *          derivative \f$ \dot{s}_0 \f$ such that they are consistent.
		 *
		 *          The process follows closely the one of consistentInitialConditions() and, in fact, is a linearized version of it.
		 *          This is necessary because the initial conditions of the sensitivity system \f$ s_0 \f$ and \f$ \dot{s}_0 \f$ are
		 *          related to the initial conditions \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ of the original DAE by differentiating them
		 *          with respect to @f$ p @f$: @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p}. @f$
		 *          <ol>
		 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
		 *                 Let @f$ \mathcal{I}_a @f$ be the index set of algebraic equations, then, at this point, we have
		 *                 \f[ \left( \frac{\partial F}{\partial y}(t, y_0, \dot{y}_0) s + \frac{\partial F}{\partial p}(t, y_0, \dot{y}_0) \right)_{\mathcal{I}_a} = 0. \f]</li>
		 *              <li>Compute the time derivatives of the sensitivity @f$ \dot{s} @f$ such that the differential equations hold.
		 *                 However, because of the algebraic equations, we need additional conditions to fully determine
		 *                 @f$ \dot{s}@f$. By differentiating the algebraic equations with respect to time, we get the
		 *                 missing linear equations (recall that the sensitivity vector @f$ s @f$ is fixed).
		 *
		 *     Let @f$ \mathcal{I}_d @f$ denote the index set of differential equations.
		 *     The right hand side of the linear system is given by @f[ -\frac{\partial F}{\partial y}(t, y, \dot{y}) s - \frac{\partial F}{\partial p}(t, y, \dot{y}), @f]
		 *     which is 0 for algebraic equations (@f$ -\frac{\partial^2 F}{\partial t \partial p}@f$, to be more precise).</li>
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::consistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
			std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerConsistentInit);

			Indexer idxr(_disc);

			for (std::size_t param = 0; param < vecSensY.size(); ++param)
			{
				double* const sensY = vecSensY[param];
				double* const sensYdot = vecSensYdot[param];
		
				// Copy parameter derivative dF / dp from AD and negate it
				for (unsigned int i = _disc.nComp; i < numDofs(); ++i)
					sensYdot[i] = -adRes[i].getADValue(param);
		
				// Step 1: Solve algebraic equations
				const auto& cm = _reaction.conservedMoieties("liquid");
				const bool hasLiquidEquilibrium = cm.isEnabled() && (cm.numEquilibriumReactions() > 0);
				const bool hasBindingEquilibrium = _binding[0]->hasQuasiStationaryReactions();
				if (hasLiquidEquilibrium)
				{
					if (hasBindingEquilibrium)
						consistentInitialLiquidBindingEquilibriumSensitivity(simTime, simState.vecStateY, sensY, adRes, static_cast<unsigned int>(param), threadLocalMem);
					else
						consistentInitialLiquidEquilibriumSensitivity(simTime, simState.vecStateY, sensY, adRes, static_cast<unsigned int>(param), threadLocalMem);
				}
				else if (hasBindingEquilibrium)
				{
					int const* const qsMask = _binding[0]->reactionQuasiStationarity();
					const linalg::ConstMaskArray mask{qsMask, static_cast<int>(_disc.strideBound)};
					const int probSize = linalg::numMaskActive(mask);
		
		#ifdef CADET_PARALLELIZE
					BENCH_SCOPE(_timerConsistentInitPar);
					tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nPoints), [&](std::size_t node)
		#else
					for (unsigned int node = 0; node < _disc.nPoints; ++node)
		#endif
					{
						const unsigned int jacRowOffset = idxr.strideColNode() * node + static_cast<unsigned int>(idxr.strideColLiquid());
						const int localQOffset = idxr.offsetC() + node * idxr.strideColNode() + idxr.strideColLiquid();
		
						const std::size_t algebraicStride = _disc.nComp + _disc.strideBound;
						linalg::DenseMatrixView jacobianMatrix(_algebraicJac.data() + node * algebraicStride * algebraicStride, _algebraicJacPivots.data() + node * algebraicStride, probSize, probSize);

						// Get workspace memory
						LinearBufferAllocator tlmAlloc = threadLocalMem.get();
		
						BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
						double* const rhs = static_cast<double*>(rhsBuffer);
		
						BufferedArray<double> rhsUnmaskedBuffer = tlmAlloc.array<double>(_disc.strideBound);
						double* const rhsUnmasked = static_cast<double*>(rhsUnmaskedBuffer);
		
						double* const maskedMultiplier = _tempState + idxr.offsetC() + node * idxr.strideColNode();
		
						// Extract subproblem Jacobian from full Jacobian
						jacobianMatrix.setAll(0.0);
						linalg::copyMatrixSubset(jacobian(), mask, mask, jacRowOffset, jacRowOffset, jacobianMatrix);
		
						// Construct right hand side: rhs = -dF / dp |\mathcal{I}_a
						linalg::selectVectorSubset(sensYdot + localQOffset, mask, rhs);
		
						// Zero out masked elements: maskedMultiplier|\mathcal{I}_d = s_0, maskedMultiplier|\mathcal{I}_a = 0.0
						std::copy_n(sensY + localQOffset - idxr.strideColLiquid(), idxr.strideColNode(), maskedMultiplier);
						linalg::fillVectorSubset(maskedMultiplier + _disc.nComp, mask, 0.0);
		
						// Assemble right hand side: rhs += {dF/dy * maskedMultiplier}|\mathcal{I}_a
						// The solid rows of this node are multiplied with its own liquid and solid
						// states, read through the view so that either storage serves them
						linalg::JacobianMatrixView jac = jacobian();
						const int colOffset = static_cast<int>(jacRowOffset) - static_cast<int>(_disc.nComp);

						for (int i = 0; i < static_cast<int>(_disc.strideBound); ++i)
						{
							double sum = 0.0;
							for (int j = 0; j < idxr.strideColNode(); ++j)
								sum += jac.coeff(static_cast<int>(jacRowOffset) + i, colOffset + j) * maskedMultiplier[j];

							rhsUnmasked[i] = sum;
						}

						linalg::vectorSubsetAdd(rhsUnmasked, mask, -1.0, 1.0, rhs);
		
						// Precondition
						double* const scaleFactors = _tempState + idxr.offsetC() + node * idxr.strideColNode();
						jacobianMatrix.rowScaleFactors(scaleFactors);
						jacobianMatrix.scaleRows(scaleFactors);
		
						// Solve _jac|\mathcal{I}_a x = rhs
						jacobianMatrix.factorize();
						jacobianMatrix.solve(scaleFactors, rhs);
		
						// Write back
						linalg::applyVectorSubset(rhs, mask, sensY + localQOffset);
					} CADET_PARFOR_END;
				}
		
				// Step 2: Compute the correct time derivative of the state vector
		
				// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in sensYdot
				multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, sensYdot);
		
				// Note that we have correctly negated the right hand side
				// The right hand side of an algebraic row is
				// -\frac{\partial^2 res(t, y, \dot{y})}{\partial p \partial t}, which vanishes unless
				// the residual depends on time explicitly
				// @todo This is wrong if external functions are used. Take that into account!
				Map<VectorXd> sensYdot_vec(sensYdot + idxr.offsetC(), numPureDofs());

				if (_bandedSolver)
				{
					assembleTimeDerivativeSystem(_jacDiscBand, idxr, simTime, sensYdot, false, threadLocalMem);

					if (!_jacDiscBand.factorize())
						LOG(Error) << "factorization failed in sensitivity initialization";

					if (!_jacDiscBand.solve(sensYdot_vec.data()))
						LOG(Error) << "solve failed in sensitivity initialization";
				}
				else
				{
					setPattern(_jacDisc, true, _reaction.hasReactions());
					assembleTimeDerivativeSystem(_jacDisc, idxr, simTime, sensYdot, false, threadLocalMem);

					_linearSolver->factorize(_jacDisc, 0, static_cast<int>(_jacDisc.rows()));

					if (_linearSolver->info() != Success) {
						LOG(Error) << "factorization failed in sensitivity initialization";
					}

					_linearSolver->solve(sensYdot_vec.data(), static_cast<int>(sensYdot_vec.size()));

					if (_linearSolver->info() != Success) {
						LOG(Error) << "solve failed in sensitivity initialization";
					}
				}
			}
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
		 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).</li>
		 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 for the
		 *              mobile phase variables.</li>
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
		void LumpedRateModelWithoutPores<ConvDispOperator>::leanConsistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
			std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
		{
			BENCH_SCOPE(_timerConsistentInit);

			Indexer idxr(_disc);

			for (std::size_t param = 0; param < vecSensY.size(); ++param)
			{
				double* const sensY = vecSensY[param];
				double* const sensYdot = vecSensYdot[param];

				// Copy parameter derivative from AD to tempState and negate it
				for (unsigned int node = 0; node < _disc.nPoints; ++node)
				{
					const unsigned int localOffset = idxr.offsetC() + node * idxr.strideColNode();
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						_tempState[localOffset + comp] = -adRes[localOffset + comp].getADValue(param);
					}
				}

				// Step 2: Compute the correct time derivative of the state vector

				// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in _tempState
				multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, _tempState);

				for (unsigned int node = 0; node < _disc.nPoints; ++node)
				{
					// Offset to current cell's c and q variables
					const unsigned int localOffset = idxr.offsetC() + node * idxr.strideColNode();
					const unsigned int localOffsetQ = localOffset + idxr.strideColLiquid();

					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					{
						// dq_{i,j} / dt is assumed to be fixed, so bring it on the right hand side
						for (unsigned int i = 0; i < _disc.nBound[comp]; ++i)
						{
							_tempState[localOffset + comp] -= invBeta(node) * sensYdot[localOffsetQ + _disc.boundOffset[comp] + i];
						}

						sensYdot[localOffset + comp] = _tempState[localOffset + comp];
					}
				}
			}
		}

		template <typename ConvDispOperator>
		bool LumpedRateModelWithoutPores<ConvDispOperator>::setParameter(const ParameterId& pId, double value)
		{
			if (_convDispOp.setParameter(pId, value))
				return true;

			return UnitOperationBase::setParameter(pId, value);
		}

		template <typename ConvDispOperator>
		void LumpedRateModelWithoutPores<ConvDispOperator>::setSensitiveParameterValue(const ParameterId& pId, double value)
		{
			if (_convDispOp.setSensitiveParameterValue(_sensParams, pId, value))
				return;

			UnitOperationBase::setSensitiveParameterValue(pId, value);
		}

		template <typename ConvDispOperator>
		bool LumpedRateModelWithoutPores<ConvDispOperator>::setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue)
		{
			if (_convDispOp.setSensitiveParameter(_sensParams, pId, adDirection, adValue))
			{
				LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
				return true;
			}

			return UnitOperationBase::setSensitiveParameter(pId, adDirection, adValue);
		}


		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeMobilePhase(double* buffer) const
		{
			const int stride = _idx.strideColNode();
			double const* ptr = _data + _idx.offsetC();
			for (unsigned int i = 0; i < _disc.nPoints; ++i)
			{
				std::copy_n(ptr, _disc.nComp, buffer);
				buffer += _disc.nComp;
				ptr += stride;
			}
			return _disc.nPoints * _disc.nComp;
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeSolidPhase(double* buffer) const
		{
			const int stride = _idx.strideColNode();
			double const* ptr = _data + _idx.offsetC() + _idx.strideColLiquid();
			for (unsigned int i = 0; i < _disc.nPoints; ++i)
			{
				std::copy_n(ptr, _disc.strideBound, buffer);
				buffer += _disc.strideBound;
				ptr += stride;
			}
			return _disc.nPoints * _disc.strideBound;
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeSolidPhase(unsigned int parType, double* buffer) const
		{
			cadet_assert(parType == 0);
			return writeSolidPhase(buffer);
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeInlet(unsigned int port, double* buffer) const
		{
			cadet_assert(port == 0);
			std::copy_n(_data, _disc.nComp, buffer);
			return _disc.nComp;
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeInlet(double* buffer) const
		{
			std::copy_n(_data, _disc.nComp, buffer);
			return _disc.nComp;
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeOutlet(unsigned int port, double* buffer) const
		{
			cadet_assert(port == 0);

			if (_model._convDispOp.forwardFlow())
				std::copy_n(&_idx.c(_data, _disc.nPoints - 1, 0), _disc.nComp, buffer);
			else
				std::copy_n(&_idx.c(_data, 0, 0), _disc.nComp, buffer);

			return _disc.nComp;
		}

		template <typename ConvDispOperator>
		int LumpedRateModelWithoutPores<ConvDispOperator>::Exporter::writeOutlet(double* buffer) const
		{
			if (_model._convDispOp.forwardFlow())
				std::copy_n(&_idx.c(_data, _disc.nPoints - 1, 0), _disc.nComp, buffer);
			else
				std::copy_n(&_idx.c(_data, 0, 0), _disc.nComp, buffer);

			return _disc.nComp;
		}

		// Template instantiations
		template class LumpedRateModelWithoutPores<parts::AxialConvectionDispersionOperatorBaseCollocationDG>;
		template class LumpedRateModelWithoutPores<parts::VariableCrossSectionConvectionDispersionOperatorBaseDG>;
		template class LumpedRateModelWithoutPores<parts::AxialConvectionDispersionOperatorBaseFV>;
		template class LumpedRateModelWithoutPores<parts::RadialConvectionDispersionOperatorBaseFV>;
		template class LumpedRateModelWithoutPores<parts::FrustumConvectionDispersionOperatorBaseFV>;

		IUnitOperation* createAxialLRMDG(UnitOpIdx uoId)
		{
			typedef LumpedRateModelWithoutPores<parts::AxialConvectionDispersionOperatorBaseCollocationDG> AxialLRM;
			return new AxialLRM(uoId);
		}

		IUnitOperation* createVariableCrossSectionLRMDG(UnitOpIdx uoId)
		{
			typedef LumpedRateModelWithoutPores<parts::VariableCrossSectionConvectionDispersionOperatorBaseDG> VariableCrossSectionLRM;
			return new VariableCrossSectionLRM(uoId);
		}

		IUnitOperation* createAxialLRMFVsparse(UnitOpIdx uoId)
		{
			typedef LumpedRateModelWithoutPores<parts::AxialConvectionDispersionOperatorBaseFV> AxialLRMFVsparse;
			return new AxialLRMFVsparse(uoId);
		}

		IUnitOperation* createRadialLRMFVsparse(UnitOpIdx uoId)
		{
			typedef LumpedRateModelWithoutPores<parts::RadialConvectionDispersionOperatorBaseFV> RadialLRMFVsparse;
			return new RadialLRMFVsparse(uoId);
		}

		IUnitOperation* createFrustumLRMFVsparse(UnitOpIdx uoId)
		{
			typedef LumpedRateModelWithoutPores<parts::FrustumConvectionDispersionOperatorBaseFV> FrustumLRMFVsparse;
			return new FrustumLRMFVsparse(uoId);
		}

	}  // namespace model

}  // namespace cadet
