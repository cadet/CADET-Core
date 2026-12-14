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

/**
 * @file
 * Defines the lumped rate model without pores (LRM) using a Discontinous Galerkin (DG) scheme.
 */

#ifndef LIBCADET_LumpedRateModelWithoutPores_HPP_
#define LIBCADET_LumpedRateModelWithoutPores_HPP_

#include "BindingModel.hpp"
#include "ParallelSupport.hpp"

#include "UnitOperationBase.hpp"
#include "cadet/SolutionExporter.hpp"
#include "model/parts/ConvectionDispersionOperatorDG.hpp"
#include "model/parts/ConvectionDispersionOperatorFV.hpp"
#include "model/particle/ParticleModel.hpp"
#include "model/reaction/ReactionSystem.hpp"
#include "AutoDiff.hpp"
#include "linalg/SparseMatrix.hpp"
#include "linalg/BandMatrix.hpp"
#include "linalg/SparseJacobianPattern.hpp"
#include "linalg/BandedEigenSparseRowIterator.hpp"
#include "linalg/EigenSolverWrapper.hpp"
#include "linalg/Gmres.hpp"
#include "Memory.hpp"
#include "model/ModelUtils.hpp"

#include <array>
#include <vector>

#include "Benchmark.hpp"
#include <Eigen/Dense>
#include <Eigen/Sparse>

using namespace Eigen;

namespace
{
	template <typename Operator>
	struct LumpedRateModelWithoutPoresName { };

	template <>
	struct LumpedRateModelWithoutPoresName<cadet::model::parts::AxialConvectionDispersionOperatorBaseCollocationDG>
	{
		static const char* identifier() CADET_NOEXCEPT { return "LUMPED_RATE_MODEL_WITHOUT_PORES_COLLOCATIONDG"; }
	};

	template <>
	struct LumpedRateModelWithoutPoresName<cadet::model::parts::VariableCrossSectionConvectionDispersionOperatorBaseDG>
	{
		static const char* identifier() CADET_NOEXCEPT { return "LUMPED_RATE_MODEL_WITHOUT_PORES_DG"; }
	};

	template <>
	struct LumpedRateModelWithoutPoresName<cadet::model::parts::AxialConvectionDispersionOperatorBaseFV>
	{
		static const char* identifier() CADET_NOEXCEPT { return "LUMPED_RATE_MODEL_WITHOUT_PORES_FV_SPARSE"; }
	};

	template <>
	struct LumpedRateModelWithoutPoresName<cadet::model::parts::RadialConvectionDispersionOperatorBaseFV>
	{
		static const char* identifier() CADET_NOEXCEPT { return "RADIAL_LUMPED_RATE_MODEL_WITHOUT_PORES_FV_SPARSE"; }
	};

	template <>
	struct LumpedRateModelWithoutPoresName<cadet::model::parts::FrustumConvectionDispersionOperatorBaseFV>
	{
		static const char* identifier() CADET_NOEXCEPT { return "FRUSTUM_LUMPED_RATE_MODEL_WITHOUT_PORES_FV_SPARSE"; }
	};
}

namespace cadet
{

	namespace model
	{

		/**
		* @brief Lumped rate model of liquid column chromatography without pores
		* @details See @cite Guiochon2006, @cite Gu1995, @cite Felinger2004
		*
		* @f[\begin{align}
				\frac{\partial c_i}{\partial t} + \frac{1 - \varepsilon_t}{\varepsilon_t} \frac{\partial q_{i}}{\partial t} &= - u \frac{\partial c_i}{\partial z} + D_{\text{ax},i} \frac{\partial^2 c_i}{\partial z^2} \\
				a \frac{\partial q_i}{\partial t} &= f_{\text{iso}}(c, q)
			\end{align} @f]
		* Danckwerts boundary conditions (see @cite Danckwerts1953)
			@f[ \begin{align}
				u c_{\text{in},i}(t) &= u c_i(t,0) - D_{\text{ax},i} \frac{\partial c_i}{\partial z}(t,0) \\
				\frac{\partial c_i}{\partial z}(t,L) &= 0
			\end{align} @f]
		* Methods are described in @cite Breuer2023 (DGSEM discretization), @cite Puttmann2013 @cite Puttmann2016 (forward sensitivities, AD, band compression)
		*/
		template <typename ConvDispOperator = parts::AxialConvectionDispersionOperatorBaseCollocationDG>
		class LumpedRateModelWithoutPores : public UnitOperationBase
		{
		public:

			LumpedRateModelWithoutPores(UnitOpIdx unitOpIdx);
			virtual ~LumpedRateModelWithoutPores() CADET_NOEXCEPT;

			virtual unsigned int numDofs() const CADET_NOEXCEPT;
			virtual unsigned int numPureDofs() const CADET_NOEXCEPT;
			virtual bool usesAD() const CADET_NOEXCEPT;
			virtual unsigned int requiredADdirs() const CADET_NOEXCEPT;

			virtual UnitOpIdx unitOperationId() const CADET_NOEXCEPT { return _unitOpIdx; }
			virtual unsigned int numComponents() const CADET_NOEXCEPT { return _disc.nComp; }
			virtual void setFlowRates(active const* in, active const* out) CADET_NOEXCEPT;
			virtual unsigned int numInletPorts() const CADET_NOEXCEPT { return 1; }
			virtual unsigned int numOutletPorts() const CADET_NOEXCEPT { return 1; }
			virtual bool canAccumulate() const CADET_NOEXCEPT { return false; }

			static const char* identifier() { return LumpedRateModelWithoutPoresName<ConvDispOperator>::identifier(); }
			virtual const char* unitOperationName() const CADET_NOEXCEPT { return identifier(); }

			virtual bool configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper);
			virtual bool configure(IParameterProvider& paramProvider);
			virtual void notifyDiscontinuousSectionTransition(double t, unsigned int secIdx, const ConstSimulationState& simState, const AdJacobianParams& adJac);

			virtual void useAnalyticJacobian(const bool analyticJac);

			virtual void reportSolution(ISolutionRecorder& recorder, double const* const solution) const;
			virtual void reportSolutionStructure(ISolutionRecorder& recorder) const;

			virtual int residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, util::ThreadLocalStorage& threadLocalMem);
			
			virtual int jacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem);
			virtual int residualWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem);
			virtual int residualSensFwdAdOnly(const SimulationTime& simTime, const ConstSimulationState& simState, active* const adRes, util::ThreadLocalStorage& threadLocalMem);
			virtual int residualSensFwdWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem);

			virtual int residualSensFwdCombine(const SimulationTime& simTime, const ConstSimulationState& simState,
				const std::vector<const double*>& yS, const std::vector<const double*>& ySdot, const std::vector<double*>& resS, active const* adRes,
				double* const tmp1, double* const tmp2, double* const tmp3);

			virtual int linearSolve(double t, double alpha, double tol, double* const rhs, double const* const weight,
				const ConstSimulationState& simState);

			virtual void prepareADvectors(const AdJacobianParams& adJac) const;

			virtual void applyInitialCondition(const SimulationState& simState) const;
			virtual void readInitialCondition(IParameterProvider& paramProvider);

			virtual void consistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem);
			virtual void consistentInitialTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem);

			virtual void initializeSensitivityStates(const std::vector<double*>& vecSensY) const;
			virtual void consistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
				std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem);

			virtual void leanConsistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem);
			virtual void leanConsistentInitialTimeDerivative(double t, double const* const vecStateY, double* const vecStateYdot, double* const res, util::ThreadLocalStorage& threadLocalMem);

			virtual void leanConsistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
				std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem);

			virtual bool hasInlet() const CADET_NOEXCEPT { return true; }
			virtual bool hasOutlet() const CADET_NOEXCEPT { return true; }

			virtual unsigned int localOutletComponentIndex(unsigned int port) const CADET_NOEXCEPT;
			virtual unsigned int localOutletComponentStride(unsigned int port) const CADET_NOEXCEPT;
			virtual unsigned int localInletComponentIndex(unsigned int port) const CADET_NOEXCEPT;
			virtual unsigned int localInletComponentStride(unsigned int port) const CADET_NOEXCEPT;

			virtual void setExternalFunctions(IExternalFunction** extFuns, unsigned int size);
			virtual void setSectionTimes(double const* secTimes, bool const* secContinuity, unsigned int nSections) { _convDispOp.checkSectionDependentParameters(nSections, _unitOpIdx); }

			virtual void expandErrorTol(double const* errorSpec, unsigned int errorSpecSize, double* expandOut);

			virtual void multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* stateDirection, double alpha, double beta, double* ret);
			virtual void multiplyWithDerivativeJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* sDot, double* ret);

			inline void multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* stateDirection, double* ret)
			{
				multiplyWithJacobian(simTime, simState, stateDirection, 1.0, 0.0, ret);
			}

			virtual bool setParameter(const ParameterId& pId, double value);
			virtual bool setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue);
			virtual void setSensitiveParameterValue(const ParameterId& id, double value);

			virtual unsigned int threadLocalMemorySize() const CADET_NOEXCEPT;


#ifdef CADET_BENCHMARK_MODE
			virtual std::vector<double> benchmarkTimings() const
			{
				return std::vector<double>({
					static_cast<double>(numDofs()),
					_timerResidual.totalElapsedTime(),
					_timerResidualPar.totalElapsedTime(),
					_timerResidualSens.totalElapsedTime(),
					_timerResidualSensPar.totalElapsedTime(),
					_timerConsistentInit.totalElapsedTime(),
					_timerConsistentInitPar.totalElapsedTime(),
					_timerLinearSolve.totalElapsedTime()
					});
			}

			virtual char const* const* benchmarkDescriptions() const
			{
				static const char* const desc[] = {
					"DOFs",
					"Residual",
					"ResidualPar",
					"ResidualSens",
					"ResidualSensPar",
					"ConsistentInit",
					"ConsistentInitPar",
					"LinearSolve"
				};
				return desc;
			}
#endif

		protected:

			class Indexer;

			int residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem, bool updateJacobian, bool paramSensitivity);

			template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes = true>
			int residualImpl(double t, unsigned int secIdx, StateType const* const y, double const* const yDot, ResidualType* const res, util::ThreadLocalStorage& threadLocalMem);

			/**
			 * @brief Computes the binding and reaction residual and Jacobian of every node
			 * @details The Jacobian entries are written through the row iterator @p mat offers, so that
			 *          band storage is addressed by its own iterator instead of the one resolving a
			 *          sparsity pattern.
			 */
			template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes, typename MatrixType>
			void residualBindingImpl(double t, unsigned int secIdx, StateType const* const y, double const* const yDot, ResidualType* const res, MatrixType& mat, util::ThreadLocalStorage& threadLocalMem);

			void extractJacobianFromAD(active const* const adRes, unsigned int adDirOffset);

			void assembleDiscretizedJacobian(double alpha, const Indexer& idxr);
			void assembleDiscretizedJacobianBand(double alpha, const Indexer& idxr);

			static linalg::BandedEigenSparseRowIterator jacobianRow(linalg::JacobianMatrixView mat, int row) { return linalg::BandedEigenSparseRowIterator(mat, row); }
			static linalg::BandMatrix::RowIterator jacobianRow(linalg::BandMatrix& mat, int row) { return mat.row(row); }
			static linalg::FactorizableBandMatrix::RowIterator jacobianRow(linalg::FactorizableBandMatrix& mat, int row) { return mat.row(row); }

			/**
			 * @brief Returns the Jacobian in the storage the configured linear solver works on
			 * @details The band factorization takes the Jacobian as a band matrix, every other solver as a
			 *          sparse one. Which of the two is assembled is decided here, once, so that the code
			 *          writing the entries does not have to name a storage.
			 */
			inline linalg::JacobianMatrixView jacobian() CADET_NOEXCEPT
			{
				if (_bandedSolver)
					return linalg::JacobianMatrixView(_jacBand);

				return linalg::JacobianMatrixView(_jac);
			}

			/**
			 * @brief Overwrites a row of the time derivative system with the corresponding row of the static Jacobian
			 * @details Called for the algebraic equilibrium rows, which carry no time derivative, so that the
			 *          time derivative system holds the same row the residual Jacobian does.
			 */
			void copyJacobianRow(Eigen::SparseMatrix<double, RowMajor>& mat, int row)
			{
				// Both matrices are set up with the same pattern, see setPattern()
				linalg::BandedEigenSparseRowIterator dst(mat, row);
				const linalg::BandedEigenSparseRowIterator src(_jac, row);
				dst.copyRowFrom(src);
			}
			void copyJacobianRow(linalg::FactorizableBandMatrix& mat, int row)
			{
				// Both matrices hold the same partition, see configure(). The destination was zeroed by
				// assembleTimeDerivativeSystem(), so the wider allocation keeps no stale entries.
				linalg::FactorizableBandMatrix::RowIterator dst = mat.row(row);
				dst.copyRowFrom(_jacBand.row(row));
			}

			template <typename MatrixType>
			void assembleTimeDerivativeSystem(MatrixType& mat, const Indexer& idxr, const SimulationTime& simTime,
				double* const rhs, bool withFluxTimeDerivative, util::ThreadLocalStorage& threadLocalMem);
			template <typename RowIteratorType>
			void addTimeDerivativeToJacobianNode(RowIteratorType& jac, const Indexer& idxr, double alpha, double invBetaP) const;
			unsigned int conservedMoietyBandwidthExtension() const CADET_NOEXCEPT;
			void resizeConservedMoietyJacobianBuffer();

			void consistentInitialLiquidEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem);
			void consistentInitialBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem);
			void consistentInitialLiquidBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem);
			void consistentInitialLiquidEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem);
			void consistentInitialLiquidBindingEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem);

#ifdef CADET_CHECK_ANALYTIC_JACOBIAN
			void checkAnalyticJacobianAgainstAd(active const* const adRes, unsigned int adDirOffset);
#endif

			class Discretization
			{
			public:
				unsigned int nComp; //!< Number of components
				unsigned int nElem; //!< Number of column cells
				unsigned int polyDeg; //!< polynomial degree
				unsigned int nNodes; //!< Number of nodes per cell
				unsigned int nPoints; //!< Number of discrete Points

				unsigned int* nBound; //!< Array with number of bound states for each component
				unsigned int* boundOffset; //!< Array with offset to the first bound state of each component in the solid phase
				unsigned int strideBound; //!< Total number of bound states

				int curSection; //!< current section index
			
				~Discretization() // make sure this memory is freed correctly
				{
					delete[] nBound;
					delete[] boundOffset;
				}
			};

			Discretization _disc; //!< Discretization info

		//	IExternalFunction* _extFun; //!< External function (owned by library user)

			// used as auxiliary supplier 
			ConvDispOperator _convDispOp; //!< Convection dispersion operator for interstitial volume transport

			cadet::linalg::EigenSolverBase* _linearSolver; //!< Linear solver

			Eigen::SparseMatrix<double, RowMajor> _jac; //!< Jacobian, only used when _bandedSolver is not set
			Eigen::SparseMatrix<double, RowMajor> _jacDisc; //!< Jacobian with time derivatives from BDF method, only used when _bandedSolver is not set
			Eigen::MatrixXd _jacInlet; //!< Jacobian inlet DOF block matrix connects inlet DOFs to first bulk cells
			//MatrixXd FDjac; // test purpose FD Jacobian

			bool _bandedSolver; //!< Determines whether the Jacobian is stored and factorized as a band matrix instead of a sparse one
			linalg::BandMatrix _jacBand; //!< Jacobian in band storage, only used when _bandedSolver is set
			linalg::FactorizableBandMatrix _jacDiscBand; //!< Discretized Jacobian in band storage, only used when _bandedSolver is set

			std::vector<double> _algebraicJac; //!< Per node dense Jacobian of the algebraic subsystem solved during consistent initialization
			std::vector<int> _algebraicJacPivots; //!< Pivot storage belonging to _algebraicJac

			std::vector<active> _totalPorosity; //!< Total porosity \f$ \varepsilon_t \f$, either a single value or one per axial node
			unsigned int _porosityStride; //!< Distance between the porosity of two adjacent axial nodes, zero for a single value
			active _unitPorosity; //!< Constant 1.0, handed to the transport operator in place of the porosity for an axially varying TOTAL_POROSITY, see configure()

			/**
			 * @brief Determines whether the total porosity is homogeneous across the axial coordinate
			 */
			inline bool axiallyConstantTotalPorosity() const CADET_NOEXCEPT { return _porosityStride == 0; }

			/**
			 * @brief Returns the total porosity at the given discrete bulk point
			 * @details A single value is held once rather than copied to every node, which the stride
			 *          folds away here, so that the callers below index uniformly.
			 * @param [in] node Zero-based global discrete bulk point (node) index
			 */
			inline const active& totalPorosity(unsigned int node) const CADET_NOEXCEPT { return _totalPorosity[node * _porosityStride]; }

			/**
			 * @brief Returns the solid phase prefactor \f$ \left(1 - \varepsilon_t\right) / \varepsilon_t \f$ at a point
			 * @details The solid source is evaluated at the discrete points, i.e. by LGL collocation of the element
			 *          integral that weights it with the solid cross section area \f$ A (1 - \varepsilon_t) \f$,
			 *          whereas the time derivative carries the flow through area \f$ \varepsilon_t A \f$. That is
			 *          the same inexact integration the surrounding DG scheme uses, and it is exact whenever the
			 *          porosity is constant on an element, which includes every column with a scalar TOTAL_POROSITY.
			 * @param [in] node Zero-based global discrete bulk point (node) index
			 */
			inline double invBeta(unsigned int node) const CADET_NOEXCEPT { return 1.0 / static_cast<double>(_totalPorosity[node * _porosityStride]) - 1.0; }

			ReactionSystem _reaction;

			bool _analyticJac; //!< Determines whether AD or analytic Jacobians are used
			unsigned int _jacobianAdDirs; //!< Number of AD seed vectors required for Jacobian computation
			bool _factorizeJacobian; //!< Determines whether the Jacobian needs to be factorized
			bool _checkJacobianPattern; //!< Determines whether the next Jacobian assembly is checked against the sparsity pattern
			double* _tempState; //!< Temporary storage with the size of the state vector or larger if binding models require it

			std::vector<active> _initC; //!< Liquid phase initial conditions
			std::vector<active> _initCs; //!< Solid phase initial conditions
			std::vector<double> _initState; //!< Initial conditions for state vector if given
			std::vector<double> _initStateDot; //!< Initial conditions for time derivative
			std::vector<Eigen::Triplet<double>> _cMJacobianEntries; //!< Reusable buffer for in-place Jacobian transformations
			std::vector<double> _cMVectorEntries; //!< Reusable buffer for conserved-moiety vector transformations

			BENCH_TIMER(_timerResidual)
				BENCH_TIMER(_timerResidualPar)
				BENCH_TIMER(_timerResidualSens)
				BENCH_TIMER(_timerResidualSensPar)
				BENCH_TIMER(_timerConsistentInit)
				BENCH_TIMER(_timerConsistentInitPar)
				BENCH_TIMER(_timerLinearSolve)

				class Indexer
			{
			public:
				Indexer(const Discretization& disc) : _disc(disc) { }

				// Strides
				inline int strideColNode() const CADET_NOEXCEPT { return static_cast<int>(_disc.nComp + _disc.strideBound); }
				inline int strideColCell() const CADET_NOEXCEPT { return static_cast<int>(_disc.nNodes * strideColNode()); }
				inline int strideColComp() const CADET_NOEXCEPT { return 1; }

				inline int strideColLiquid() const CADET_NOEXCEPT { return static_cast<int>(_disc.nComp); }
				inline int strideColBound() const CADET_NOEXCEPT { return static_cast<int>(_disc.strideBound); }

				// Offsets
				inline int offsetC() const CADET_NOEXCEPT { return _disc.nComp; }
				inline int offsetBoundComp(unsigned int comp) const CADET_NOEXCEPT { return _disc.boundOffset[comp]; }

				// Return pointer to first element of state variable in state vector
				template <typename real_t> inline real_t* c(real_t* const data) const { return data + offsetC(); }
				template <typename real_t> inline real_t const* c(real_t const* const data) const { return data + offsetC(); }

				template <typename real_t> inline real_t* q(real_t* const data) const { return data + offsetC() + strideColLiquid(); }
				template <typename real_t> inline real_t const* q(real_t const* const data) const { return data + offsetC() + strideColLiquid(); }

				// Return specific variable in state vector
				template <typename real_t> inline real_t& c(real_t* const data, unsigned int node, unsigned int comp) const { return data[offsetC() + comp * strideColComp() + node * strideColNode()]; }
				template <typename real_t> inline const real_t& c(real_t const* const data, unsigned int node, unsigned int comp) const { return data[offsetC() + comp * strideColComp() + node * strideColNode()]; }

			protected:
				const Discretization& _disc;
			};

			class Exporter : public ISolutionExporter
			{
			public:

				Exporter(const Discretization& disc, const LumpedRateModelWithoutPores& model, double const* data) : _disc(disc), _idx(disc), _model(model), _data(data) { }
				Exporter(const Discretization&& disc, const LumpedRateModelWithoutPores& model, double const* data) = delete;

				virtual bool hasParticleFlux() const CADET_NOEXCEPT { return false; }
				virtual bool hasParticleMobilePhase() const CADET_NOEXCEPT { return false; }
				virtual bool hasSolidPhase() const CADET_NOEXCEPT { return _disc.strideBound > 0; }
				virtual bool hasVolume() const CADET_NOEXCEPT { return false; }
				virtual bool isParticleLumped(unsigned int parType) const CADET_NOEXCEPT { return true; }
				virtual bool hasPrimaryExtent() const CADET_NOEXCEPT { return true; }
				virtual bool discHasSmoothnessIndicator() const CADET_NOEXCEPT { return _model._convDispOp.hasSmoothnessIndicator(); }

				virtual unsigned int numComponents() const CADET_NOEXCEPT { return _disc.nComp; }
				virtual unsigned int numPrimaryCoordinates() const CADET_NOEXCEPT { return _disc.nPoints; }
				virtual unsigned int numSecondaryCoordinates() const CADET_NOEXCEPT { return 0; }
				virtual unsigned int numInletPorts() const CADET_NOEXCEPT { return 1; }
				virtual unsigned int numOutletPorts() const CADET_NOEXCEPT { return 1; }
				virtual unsigned int numParticleTypes() const CADET_NOEXCEPT { return 1; }
				virtual unsigned int numParticleShells(unsigned int parType) const CADET_NOEXCEPT { return 0; }
				virtual unsigned int numBoundStates(unsigned int parType) const CADET_NOEXCEPT { return _disc.strideBound; }
				virtual unsigned int numBoundStates(unsigned int parType, unsigned int comp) const CADET_NOEXCEPT { return _disc.nBound[comp]; }
				virtual unsigned int numMobilePhaseDofs() const CADET_NOEXCEPT { return _disc.nComp * _disc.nPoints; }
				virtual unsigned int numParticleMobilePhaseDofs(unsigned int parType) const CADET_NOEXCEPT { return 0; }
				virtual unsigned int numParticleMobilePhaseDofs() const CADET_NOEXCEPT { return 0; }
				virtual unsigned int numSolidPhaseDofs(unsigned int parType) const CADET_NOEXCEPT { return _disc.strideBound * _disc.nPoints; }
				virtual unsigned int numSolidPhaseDofs() const CADET_NOEXCEPT { return _disc.strideBound * _disc.nPoints; }
				virtual unsigned int numParticleFluxDofs() const CADET_NOEXCEPT { return 0u; }
				virtual unsigned int numVolumeDofs() const CADET_NOEXCEPT { return 0; }

				virtual int writeMobilePhase(double* buffer) const;
				virtual int writeSolidPhase(double* buffer) const;
				virtual int writeParticleMobilePhase(double* buffer) const { return 0; }
				virtual int writeSolidPhase(unsigned int parType, double* buffer) const;
				virtual int writeParticleMobilePhase(unsigned int parType, double* buffer) const { return 0; }
				virtual int writeParticleFlux(double* buffer) const { return 0; }
				virtual int writeParticleFlux(unsigned int parType, double* buffer) const { return 0; }
				virtual int writeVolume(double* buffer) const { return 0; }
				virtual int writeInlet(unsigned int port, double* buffer) const;
				virtual int writeInlet(double* buffer) const;
				virtual int writeOutlet(unsigned int port, double* buffer) const;
				virtual int writeOutlet(double* buffer) const;
				virtual int writeSmoothnessIndicator(double* buffer) const { return _model._convDispOp.writeSmoothnessIndicator(buffer); }
				/**
				* @brief calculates, writes the physical axial/column coordinates of the DG or FV discretization
				* @details double interface nodes for DG, single interface nodes for FV with nNodes == 1
				 */
				virtual int writePrimaryCoordinates(double* coords) const { return _model._convDispOp.writeCoordinates(coords); }


				virtual int writeSecondaryCoordinates(double* coords) const { return 0; }
				virtual int writeParticleCoordinates(unsigned int parType, double* coords) const { return 0; }

			protected:
				const Discretization& _disc;
				const Indexer _idx;
				const LumpedRateModelWithoutPores& _model;
				double const* const _data;
			};

			/**
			 * @brief sets the current section index and section dependend velocity, dispersion
			 */
			void updateSection(int secIdx) {

				if (_disc.curSection != secIdx) {
					_disc.curSection = secIdx;
				}
			}

			// ==========================================================================================================================================================  //
			// ========================================						DG Jacobian							=========================================================  //
			// ==========================================================================================================================================================  //

			typedef Eigen::Triplet<double> T;

			/**
			 * @brief sets the sparsity pattern of the static Jacobian
			 * @details DG ConvDisp pattern and isotherm pattern. Independent of the isotherm,
				all liquid and solid entries at a discrete point are set.
			 * @param [in] stateDer bool if state derivative pattern should be added (for _jacDisc)
			 */
			void setPattern(Eigen::SparseMatrix<double, RowMajor>& mat, bool stateDer, bool has_reaction) {

				std::vector<T> tripletList;

				unsigned int isotherm_entries = _disc.nPoints * _disc.strideBound * (_disc.strideBound + _disc.nComp);
				unsigned int reaction_entries = has_reaction ? _disc.nPoints * _disc.nComp * (_disc.strideBound + _disc.nComp) : 0;

				tripletList.reserve(_convDispOp.nJacEntries(false) + isotherm_entries + reaction_entries);

				_convDispOp.convDispJacPattern(tripletList);

				bindingAndReactionPattern(tripletList, has_reaction);

				const auto& cm = _reaction.conservedMoieties("liquid");
				if (cm.isEnabled() && (cm.numEquilibriumReactions() > 0))
					cm.addPatternToBlocks(tripletList, _disc.nComp, 0, _disc.nPoints, Indexer(_disc).strideColNode(), 0, mat.cols());

				if (stateDer)
					stateDerPattern(tripletList); // only adds [ d convDisp / d q_t ] because main diagonal is already included !

				mat.setFromTriplets(tripletList.begin(), tripletList.end());

			}

			/**
			 * @brief computes the convection dispersion part of the state derivative pattern of the jacobian.
			 * @details the main also diagonal belongs to the state derivative pattern but is not set here, so it should be set previously.
			 */
			void stateDerPattern(std::vector<T>& tripletList) {

				Indexer idxr(_disc);
				unsigned int offC = 0; // inlet DOFs not included in Jacobian

				for (unsigned int point = 0; point < _disc.nPoints; point++) {
					for (unsigned int comp = 0; comp < _disc.nComp; comp++) {
						if (_disc.nBound[comp]) // either one or null
							// row:    jump over inlet, go node and comp strides to find all liquid states
							// column: jump over inlet and liquid states, add component offset and go node strides to find corresponding solid states
							tripletList.push_back(T(offC + point * idxr.strideColNode() + comp * idxr.strideColComp(),
								offC + idxr.strideColLiquid() + idxr.offsetBoundComp(comp) + point * idxr.strideColNode(),
								0.0));
					}
				}

			}
			/**
			* @brief sets the sparsity pattern of the isotherm and reaction Jacobian
			* @details Independent of the isotherm, all liquid and solid entries (so all entries, the isotherm could theoretically depend on) at a discrete point are set.
			*/
			void bindingAndReactionPattern(std::vector<T>& tripletList, bool has_reaction) {

				Indexer idxr(_disc);
				int offC = 0; // inlet DOFs not included in Jacobian

				// isotherm pattern: loop over all discrete points and solid states and add all liquid plus solid entries at that solid state at that discrete point
				for (unsigned int point = 0; point < _disc.nPoints; point++) {
					for (unsigned int solid = 0; solid < _disc.strideBound; solid++) {
						for (unsigned int conc = 0; conc < _disc.nComp + _disc.strideBound; conc++) {
							// row:		  jump over inlet and previous discrete points, liquid concentration and add the offset of the current bound state
							// column:    jump over inlet and previous discrete points. add entries for all liquid and bound concentrations (conc)
							tripletList.push_back(T(offC + idxr.strideColNode() * point + idxr.strideColLiquid() + solid,
								offC + idxr.strideColNode() * point + conc,
								0.0));
						}
					}
				}

				// reaction pattern: loop over all discrete points and liquid states and add all liquid plus solid entries at that liquid state at that discrete point
				if (has_reaction) {
					for (unsigned int point = 0; point < _disc.nPoints; point++) {
						for (unsigned int liquid = 0; liquid < _disc.nComp; liquid++) {
							for (unsigned int conc = 0; conc < _disc.nComp + _disc.strideBound; conc++) {
								// row:		  jump over inlet and previous discrete points, liquid concentration and add the offset of the current bound state
								// column:    jump over inlet and previous discrete points. add entries for all liquid and bound concentrations (conc)
								tripletList.push_back(T(offC + idxr.strideColNode() * point + liquid,
									offC + idxr.strideColNode() * point + conc,
									0.0));
							}
						}
					}
				}
			}
			/**
			* @brief computes the jacobian via finite differences (testing purpose)
			*/
			MatrixXd calcFDJacobian(const double* y_, const double* yDot_, const SimulationTime simTime, util::ThreadLocalStorage& threadLocalMem, double alpha) {

				////// create solution vectors
				Eigen::Map<const VectorXd> hmpf(y_, numDofs());
				VectorXd y = hmpf;
				VectorXd yDot;
				if (yDot_) {
					Eigen::Map<const VectorXd> hmpf2(yDot_, numDofs());
					yDot = hmpf2;

					//// set to LWE initial conditions
					//Indexer idxr(_disc);
					//for(unsigned int blk=0;blk<_disc.nPoints;blk++){
					//	y[idxr.offsetC() + blk * idxr.strideColNode()] = 50.0;
					//	y[idxr.offsetC() + blk * idxr.strideColNode() + idxr.strideColLiquid()] = 1200.0;
					//}
					//yDot.setZero();
				}
				else {
					return MatrixXd::Zero(numDofs(), numDofs());
				}
				//VectorXd y = VectorXd::Zero(numDofs());
				//VectorXd yDot = VectorXd::Zero(numDofs());

				VectorXd res = VectorXd::Zero(numDofs());
				const double* yPtr = &y[0];
				const double* yDotPtr = &yDot[0];
				double* resPtr = &res[0];
				// create FD jacobian
				MatrixXd Jacobian = MatrixXd::Zero(numDofs(), numDofs());
				// set FD step
				double epsilon = 0.01;

				residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, yPtr, yDotPtr, resPtr, threadLocalMem);

				for (int col = 0; col < Jacobian.cols(); col++) {
					Jacobian.col(col) = -(1.0 + alpha) * res;
				}
				/*	 Residual(y+h)	*/
				// state DOFs
				for (int dof = 0; dof < Jacobian.cols(); dof++) {
					y[dof] += epsilon;
					residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, yPtr, yDotPtr, resPtr, threadLocalMem);
					y[dof] -= epsilon;
					Jacobian.col(dof) += res;
				}

				// state derivative Jacobian
				for (int dof = 0; dof < Jacobian.cols(); dof++) {
					yDot[dof] += epsilon;
					residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, yPtr, yDotPtr, resPtr, threadLocalMem);
					yDot[dof] -= epsilon;
					Jacobian.col(dof) += alpha * res;
				}

				////*	exterminate numerical noise	and divide by epsilon*/
				for (int i = 0; i < Jacobian.rows(); i++) {
					for (int j = 0; j < Jacobian.cols(); j++) {
						if (std::abs(Jacobian(i, j)) < 1e-10) Jacobian(i, j) = 0.0;
					}
				}
				Jacobian /= epsilon;

				return Jacobian;
			}

		};

		IUnitOperation* createAxialLRMDG(UnitOpIdx uoId);
		IUnitOperation* createVariableCrossSectionLRMDG(UnitOpIdx uoId);
		IUnitOperation* createAxialLRMFVsparse(UnitOpIdx uoId);
		IUnitOperation* createRadialLRMFVsparse(UnitOpIdx uoId);
		IUnitOperation* createFrustumLRMFVsparse(UnitOpIdx uoId);

	} // namespace model
} // namespace cadet

#endif  // LIBCADET_LumpedRateModelWithoutPores_HPP_
