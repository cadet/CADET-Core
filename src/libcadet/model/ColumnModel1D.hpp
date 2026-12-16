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

/**
 * @file 
 * Defines the one-dimensional column unit
 */

#ifndef LIBCADET_COLUMNMODEL1D_HPP_
#define LIBCADET_COLUMNMODEL1D_HPP_

#include "model/UnitOperationBase.hpp"
#include "model/particle/ParticleModel.hpp"
#include "model/reaction/ReactionSystem.hpp"
#include "cadet/StrongTypes.hpp"
#include "cadet/SolutionExporter.hpp"
#include "model/parts/ConvectionDispersionOperatorDG.hpp"
#include "model/parts/ConvectionDispersionOperatorFV.hpp"
#include "AutoDiff.hpp"
#include "linalg/BandedEigenSparseRowIterator.hpp"
#include "linalg/BandMatrix.hpp"
#include "linalg/SparseJacobianPattern.hpp"
#include "linalg/DenseMatrix.hpp"
#include "linalg/EigenSolverWrapper.hpp"
#include "Memory.hpp"
#include "model/ModelUtils.hpp"
#include "ParameterMultiplexing.hpp"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <array>
#include <vector>

#include "Benchmark.hpp"

using namespace Eigen;

namespace
{
	template <typename Operator>
	struct ColumnModel1DName { };

	template <>
	struct ColumnModel1DName<cadet::model::parts::AxialConvectionDispersionOperatorBaseCollocationDG>
	{
		static const char* identifier() CADET_NOEXCEPT { return "AXIAL_COLUMN_MODEL_1D_COLLOCATION_DG"; }
	};

	template <>
	struct ColumnModel1DName<cadet::model::parts::VariableCrossSectionConvectionDispersionOperatorBaseDG>
	{
		static const char* identifier() CADET_NOEXCEPT { return "VARIABLE_CROSS_SECTION_COLUMN_MODEL_1D_DG"; }
	};

	template <>
	struct ColumnModel1DName<cadet::model::parts::AxialConvectionDispersionOperatorBaseFV>
	{
		static const char* identifier() CADET_NOEXCEPT { return "AXIAL_COLUMN_MODEL_1D_FV"; }
	};

	template <>
	struct ColumnModel1DName<cadet::model::parts::RadialConvectionDispersionOperatorBaseFV>
	{
		static const char* identifier() CADET_NOEXCEPT { return "RADIAL_COLUMN_MODEL_1D_FV"; }
	};

	template <>
	struct ColumnModel1DName<cadet::model::parts::FrustumConvectionDispersionOperatorBaseFV>
	{
		static const char* identifier() CADET_NOEXCEPT { return "FRUSTUM_COLUMN_MODEL_1D_FV"; }
	};
}

namespace cadet
{

namespace model
{

namespace parts
{
	namespace cell
	{
		struct CellParameters;
	}
}

class IDynamicReactionModel;
class IParameterStateDependence;

/**
 * @brief General rate model of liquid column chromatography
 * @details See @cite Guiochon2006, @cite Gu1995, @cite Felinger2004
 *
 * @f[\begin{align}
	\frac{\partial c_i}{\partial t} &= - u \frac{\partial c_i}{\partial z} + D_{\text{ax},i} \frac{\partial^2 c_i}{\partial z^2} - \frac{1 - \varepsilon_c}{\varepsilon_c} \frac{3}{r_p} j_{f,i} \\
	\frac{\partial c_{p,i}}{\partial t} + \frac{1 - \varepsilon_p}{\varepsilon_p} \frac{\partial q_{i}}{\partial t} &= D_{p,i} \left( \frac{\partial^2 c_{p,i}}{\partial r^2} + \frac{2}{r} \frac{\partial c_{p,i}}{\partial r} \right) + D_{s,i} \frac{1 - \varepsilon_p}{\varepsilon_p} \left( \frac{\partial^2 q_{i}}{\partial r^2} + \frac{2}{r} \frac{\partial q_{i}}{\partial r} \right) \\
	a \frac{\partial q_i}{\partial t} &= f_{\text{iso}}(c_p, q)
\end{align} @f]
@f[ \begin{align}
	j_{f,i} = k_{f,i} \left( c_i - c_{p,i} \left(\cdot, \cdot, r_p\right)\right)
\end{align} @f]
 * Danckwerts boundary conditions (see @cite Danckwerts1953)
@f[ \begin{align}
u c_{\text{in},i}(t) &= u c_i(t,0) - D_{\text{ax},i} \frac{\partial c_i}{\partial z}(t,0) \\
\frac{\partial c_i}{\partial z}(t,L) &= 0 \\
\varepsilon_p D_{p,i} \frac{\partial c_{p,i}}{\partial r}(\cdot, \cdot, r_p) + (1-\varepsilon_p) D_{s,i} \frac{\partial q_{i}}{\partial r}(\cdot, \cdot, r_p) &= j_{f,i} \\
\frac{\partial c_{p,i}}{\partial r}(\cdot, \cdot, 0) &= 0
\end{align} @f]
 * Methods are described in @cite Breuer2023 (DGSEM discretization), @cite Puttmann2013 @cite Puttmann2016 (forward sensitivities, AD, band compression)
 */
template <typename ConvDispOperator = parts::AxialConvectionDispersionOperatorBaseCollocationDG>
class ColumnModel1D : public UnitOperationBase
{
public:

	ColumnModel1D(UnitOpIdx unitOpIdx);
	virtual ~ColumnModel1D() CADET_NOEXCEPT;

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

	static const char* identifier() { return ColumnModel1DName<ConvDispOperator>::identifier(); }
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

	void solveBulkTimeDerivativeSystem(const SimulationTime& simTime, double* const rhs);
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
	virtual void setSectionTimes(double const* secTimes, bool const* secContinuity, unsigned int nSections)
	{
		_convDispOp.checkSectionDependentParameters(nSections, _unitOpIdx);

		for (IParticleModel* particle : _particles)
			particle->checkSectionDependentParameters(nSections);
	}

	virtual void expandErrorTol(double const* errorSpec, unsigned int errorSpecSize, double* expandOut);

	virtual void multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* yS, double alpha, double beta, double* ret);
	virtual void multiplyWithDerivativeJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* sDot, double* ret);

	inline void multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* yS, double* ret)
	{
		multiplyWithJacobian(simTime, simState, yS, 1.0, 0.0, ret);
	}

	virtual bool setParameter(const ParameterId& pId, double value);
	virtual bool setParameter(const ParameterId& pId, int value);
	virtual bool setParameter(const ParameterId& pId, bool value);
	virtual bool setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue);
	virtual void setSensitiveParameterValue(const ParameterId& id, double value);

	virtual std::unordered_map<ParameterId, double> getAllParameterValues() const;
	virtual double getParameterDouble(const ParameterId& pId) const;
	virtual bool hasParameter(const ParameterId& pId) const;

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
			_timerJacobianPar.totalElapsedTime(),
			_timerConsistentInit.totalElapsedTime(),
			_timerConsistentInitPar.totalElapsedTime(),
			_timerLinearSolve.totalElapsedTime(),
			_timerFactorize.totalElapsedTime(),
			_timerFactorizePar.totalElapsedTime(),
			_timerMatVec.totalElapsedTime(),
			_timerGmres.totalElapsedTime()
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
			"JacobianPar",
			"ConsistentInit",
			"ConsistentInitPar",
			"LinearSolve",
			"Factorize",
			"FactorizePar",
			"MatVec",
			"Gmres"
		};
		return desc;
	}
#endif

protected:

	class Indexer;

	int residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem, bool updateJacobian, bool paramSensitivity);

	template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes = true>
	int residualImpl(double t, unsigned int secIdx, StateType const* const y, double const* const yDot, ResidualType* const res, util::ThreadLocalStorage& threadLocalMem);

	template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes = true, bool convDispResDone = false>
	int residualBulk(double t, unsigned int secIdx, StateType const* y, double const* yDot, ResidualType* res, util::ThreadLocalStorage& threadLocalMem);

	template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes = true>
	int residualParticle(double t, unsigned int parType, unsigned int colCell, unsigned int secIdx, StateType const* y, double const* yDot, ResidualType* res, util::ThreadLocalStorage& threadLocalMem);

	template <typename StateType, typename ResidualType, typename ParamType>
	int residualFlux(double t, unsigned int secIdx, StateType const* y, double const* yDot, ResidualType* res);

	void extractJacobianFromAD(active const* const adRes, unsigned int adDirOffset);

	void assembleDiscretizedGlobalJacobian(double alpha, Indexer idxr);

	void setupBlockSolver(const Indexer& idxr);
	void updateBlockFootprints(const Indexer& idxr);
	void updateBulkBandwidths(const Indexer& idxr);
	bool blockFactorize(const Indexer& idxr);
	bool blockSolve(double* const rhs, const Indexer& idxr);
	bool particleBlockFactorize(int blk);
	bool particleBlockSolve(int blk, double* const rhs);
	void scatterCondensedEntry(int blk, int row, int col, double val);

	void setEquidistantRadialDisc(unsigned int parType);
	void setEquivolumeRadialDisc(unsigned int parType);
	void setUserdefinedRadialDisc(unsigned int parType);
	void updateRadialDisc();

	void addTimeDerivativeToJacobianParticleShell(linalg::BandedEigenSparseRowIterator& jac, const Indexer& idxr, double alpha, unsigned int parType);

	unsigned int bulkJacobianLowerBandwidth() const CADET_NOEXCEPT;
	unsigned int bulkJacobianUpperBandwidth() const CADET_NOEXCEPT;
	unsigned int bulkJacobianAdDirs() const CADET_NOEXCEPT;
	unsigned int numAdDirsForJacobian() const CADET_NOEXCEPT;

	int multiplexInitialConditions(const cadet::ParameterId& pId, unsigned int adDirection, double adValue);
	int multiplexInitialConditions(const cadet::ParameterId& pId, double val, bool checkSens);
	void consistentInitialBulkLiquidEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem);
	void consistentInitialParticleLiquidEquilibrium(const SimulationTime& simTime, double* const vecStateY,
		double errorTol, util::ThreadLocalStorage& threadLocalMem);
	void consistentInitialBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem, unsigned int type);
	void consistentInitialParticleLiquidBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY,
		double errorTol, util::ThreadLocalStorage& threadLocalMem, unsigned int parType);
	void consistentInitialBulkTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem);
	void consistentInitialParticleTimeDerivative(unsigned int parType, unsigned int par);
	void consistentInitialParticleLiquidEquilibriumTimeDerivative(const SimulationTime& simTime, double const* vecStateY,
		double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem, unsigned int parType, unsigned int par);
	void consistentInitialBindingTimeDerivative(const SimulationTime& simTime, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem, unsigned int type, unsigned int par);
	void consistentInitialParticleLiquidBindingEquilibriumTimeDerivative(const SimulationTime& simTime,
		double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem,
		unsigned int parType, unsigned int par);
	void addInitialBindingTimeDerivativeEquilibriumRows(const SimulationTime& simTime, double* const vecStateYdot,
		util::ThreadLocalStorage& threadLocalMem, unsigned int parType, unsigned int par);
	void consistentInitialBulkLiquidEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY,
		double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem);
	void consistentInitialParticleLiquidEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY,
		double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem,
		unsigned int parType);
	void consistentInitialParticleLiquidBindingEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY,
		double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem,
		unsigned int parType);
	void initializeSensitivityBulkStates(double* const sensY, std::size_t param) const;
	void initializeSensitivityParticleStates(double* const sensY, std::size_t param, unsigned int type) const;
	void consistentInitialSensitivityBindingEquilibrium(double* const sensY, double const* const sensYdot, util::ThreadLocalStorage& threadLocalMem, unsigned int type);
	void leanConsistentInitialBindingEquilibrium(const SimulationTime& simTime, double* const vecStateY, util::ThreadLocalStorage& threadLocalMem, unsigned int type);
	void leanConsistentInitialBulkTimeDerivative(double t, double* const vecStateYdot, double* const res);
	void leanConsistentInitialSensitivityBulkTimeDerivative(const SimulationTime& simTime, const ConstSimulationState& simState,
		double const* const sensY, double* const sensYdot, active const* const adRes, std::size_t param);

	parts::cell::CellParameters makeCellResidualParams(unsigned int parType, int const* qsReaction) const;

	void resizeConservedMoietyJacobianBuffer();

#ifdef CADET_CHECK_ANALYTIC_JACOBIAN
	void checkAnalyticJacobianAgainstAd(active const* const adRes, unsigned int adDirOffset) const;
#endif

	struct Discretization
	{
		unsigned int nComp; //!< Number of components
		unsigned int nElem; //!< Number of DG elements
		unsigned int polyDeg; //!< polynomial degree of column elements
		unsigned int nNodes; //!< Number of nodes per column cell
		unsigned int nPoints; //!< Number of discrete column Points
		unsigned int nParType; //!< Number of particle types
		unsigned int* nParPoints; //!< Array with number of discrete points for each particle type
		unsigned int* parTypeOffset; //!< Array with offsets (in particle block) to particle type, additional last element contains total number of particle DOFs
		unsigned int* nBound; //!< Array with number of bound states for each component and particle type (particle type major ordering)
		unsigned int* boundOffset; //!< Array with offset to the first bound state of each component in the solid phase (particle type major ordering)
		unsigned int* strideBound; //!< Total number of bound states for each particle type, additional last element contains total number of bound states for all types
		unsigned int* nBoundBeforeType; //!< Array with number of bound states before a particle type (cumulative sum of strideBound)

		// parameter
		int curSection; //!< current time section index

		Discretization() : nParPoints(nullptr), parTypeOffset(nullptr), boundOffset(nullptr),
			strideBound(nullptr), nBoundBeforeType(nullptr)
		{
		}

		~Discretization() // make sure this memory is freed correctly
		{
			delete[] nParPoints;
			delete[] parTypeOffset;
			delete[] boundOffset;
			delete[] strideBound;
			delete[] nBoundBeforeType;
		}
	};

	Discretization _disc; //!< Discretization info
//	IExternalFunction* _extFun; //!< External function (owned by library user)

	std::vector<IParticleModel*> _particles; //!< Particle dispersion operator

	ConvDispOperator _convDispOp; //!< Convection dispersion operator base for interstitial volume transport
	ReactionSystem _reaction; //!< Reaction system for bulk phase

	std::vector<Eigen::Triplet<double>> _cMJacobianEntries; //!< Reusable scratch for in-place Jacobian transformations

	cadet::linalg::EigenSolverBase* _linearSolver; //!< Linear solver

	Eigen::SparseMatrix<double, RowMajor> _globalJac; //!< static part of global Jacobian
	Eigen::SparseMatrix<double, RowMajor> _globalJacDisc; //!< global Jacobian with time derivative from BDF method
	//MatrixXd FDJac; // test purpose FD Jacobian

	Eigen::MatrixXd _jacInlet; //!< Jacobian inlet DOF block matrix connects inlet DOFs to first bulk cells

	std::vector<active> _colPorosity; //!< Column porosity (external porosity) \f$ \varepsilon_c \f$ at each axial node, always holds nPoints entries
	std::vector<active> _invBetaC; //!< Bulk side prefactor \f$ \left(1 - \varepsilon_c\right) / \varepsilon_c \f$ of the film transfer term at each axial node, used by the node local operator
	std::vector<std::vector<active>> _filmTransferWeights; //!< Weights of a non-local bulk side film transfer operator, one array per particle type, empty for a node local operator
	std::vector<int> _filmTransferOffsets; //!< Offsets of a non-local bulk side film transfer operator, shared by all particle types
	std::vector<bulkFilmTransfer> _bulkFilmTransfer; //!< Bulk side film transfer operator of each particle type, see updateFilmTransferOperator()
	std::vector<double> _filmFluxBulk; //!< Scratch for the nodal film transfer flux of the particle types with a non-local bulk side operator
	std::vector<active> _filmFluxBulkAd; //!< Same as _filmFluxBulk for residuals carrying parameter sensitivities
	active _unitPorosity; //!< Constant 1.0, handed to the transport operator in place of the porosity for an axially varying COL_POROSITY, see configure()
	std::vector<active> _parTypeVolFrac; //!< Volume fraction of each particle type

	bool _axiallyConstantColPorosity; //!< Determines whether COL_POROSITY was given as a single value instead of one value per axial node
	bool _axiallyConstantParTypeVolFrac; //!< Determines whether particle type volume fraction is homogeneous across axial coordinate
	bool _analyticJac; //!< Determines whether AD or analytic Jacobians are used
	unsigned int _jacobianAdDirs; //!< Number of AD seed vectors required for Jacobian computation

	bool _factorizeJacobian; //!< Determines whether the Jacobian needs to be factorized
	bool _checkJacobianPattern; //!< Determines whether the next Jacobian assembly is checked against the sparsity pattern
	double* _tempState; //!< Temporary storage with the size of the state vector or larger if binding models require it

	//! @brief Block elimination of the particle states, selected by LINEAR_SOLVER = Band
	//! @details Particles of different axial nodes never couple, and film transfer ties a particle
	//!          block to a contiguous range of bulk degrees of freedom around the node it sits at.
	//!          That range is the node itself wherever the mass matrix is diagonal, and the whole
	//!          element where it is not, so it is measured from the sparsity pattern rather than
	//!          assumed, see updateBlockFootprints(). Eliminating the particle blocks therefore
	//!          alters the bulk Jacobian only within those ranges, which leaves it banded, so the
	//!          whole system is solved by small banded factorizations instead of one sparse
	//!          factorization over all degrees of freedom.
	//! @brief Factorization used for a single particle block
	//! @details A particle block is banded, but how much the band buys over a dense factorization
	//!          depends on the particle discretization. A homogeneous particle has a single point
	//!          and is dense already, and a coarsely resolved one is banded only nominally, since
	//!          the pivoting storage of a banded factorization is wider than the block itself.
	enum class ParticleBlockMethod : int
	{
		Banded, //!< Banded factorization at the measured bandwidth
		Dense //!< Dense factorization of the whole block
	};

	bool _blockSolver; //!< Determines whether the particle blocks are eliminated instead of factorizing the global Jacobian
	int _bulkBandwidth; //!< Half bandwidth the bulk Jacobian is allocated with, only used when _blockSolver is set
	int _bulkLowerBandwidth; //!< Lower bandwidth of the bulk Jacobian in the current section, only used when _blockSolver is set
	int _bulkUpperBandwidth; //!< Upper bandwidth of the bulk Jacobian in the current section, only used when _blockSolver is set
	std::vector<int> _parBandwidth; //!< Half bandwidth of each particle block, only used when _blockSolver is set
	std::vector<int> _blkBegin; //!< First pure DOF of each particle block
	std::vector<int> _blkSize; //!< Number of DOFs of each particle block
	std::vector<int> _blkNode; //!< Axial node each particle block belongs to
	std::vector<int> _blkBulkBegin; //!< First bulk DOF each particle block couples to
	std::vector<int> _blkBulkSize; //!< Number of bulk DOFs each particle block couples to
	std::vector<int> _blkOwner; //!< Particle block owning each pure DOF, @c -1 for the bulk
	std::vector<ParticleBlockMethod> _blkMethod; //!< Factorization chosen for each particle block
	std::vector<int> _blkNodeStride; //!< Number of DOFs per discrete particle point of each block
	std::vector<int> _blkKeepStride; //!< Number of DOFs per discrete particle point that survive the condensation
	std::vector<int> _blkLocalStride; //!< Number of DOFs per discrete particle point that are condensed out, @c 0 if none
	std::vector<std::vector<int>> _blkKeepIndex; //!< Index of each point DOF after condensation, @c -1 if condensed out
	std::vector<std::vector<int>> _blkLocalIndex; //!< Index of each condensed point DOF, @c -1 if kept
	std::vector<std::vector<linalg::DenseMatrix>> _blkLocalJac; //!< Jacobian of the condensed DOFs at each point of each block
	std::vector<Eigen::MatrixXd> _blkLocalToKeep; //!< Inverse of the condensed DOFs applied to their coupling into the kept DOFs
	std::vector<Eigen::MatrixXd> _blkKeepToLocal; //!< Coupling of the kept DOFs into the condensed DOFs
	linalg::FactorizableBandMatrix _schurBulk; //!< Bulk Jacobian after elimination of the particle blocks
	std::vector<linalg::FactorizableBandMatrix> _blkJac; //!< Discretized Jacobian of each banded particle block
	std::vector<linalg::DenseMatrix> _blkJacDense; //!< Discretized Jacobian of each dense particle block
	std::vector<Eigen::MatrixXd> _blkToBulk; //!< Particle block to bulk coupling of each block
	std::vector<Eigen::MatrixXd> _bulkToBlk; //!< Bulk to particle block coupling of each block
	std::vector<Eigen::MatrixXd> _blkSchurFactor; //!< Particle block inverse applied to its bulk coupling
	std::vector<double> _blkScratch; //!< Scratch holding one particle block right hand side
	std::vector<double> _blkKeepScratch; //!< Scratch holding the kept right hand side of one particle block
	std::vector<double> _blkLocalScratch; //!< Scratch holding the condensed right hand side of one particle block

	std::vector<active> _initC; //!< Liquid bulk phase initial conditions
	std::vector<active> _initCp; //!< Liquid particle phase initial conditions
	std::vector<active> _initCs; //!< Solid phase initial conditions
	std::vector<std::vector<double>> _initQsBoundDelta; //!< Initial minus consistent quasi-stationary bound totals per particle type, node, and component
	std::vector<double> _initState; //!< Initial conditions for state vector if given
	std::vector<double> _initStateDot; //!< Initial conditions for time derivative

	BENCH_TIMER(_timerResidual)
	BENCH_TIMER(_timerResidualPar)
	BENCH_TIMER(_timerResidualSens)
	BENCH_TIMER(_timerResidualSensPar)
	BENCH_TIMER(_timerJacobianPar)
	BENCH_TIMER(_timerConsistentInit)
	BENCH_TIMER(_timerConsistentInitPar)
	BENCH_TIMER(_timerLinearSolve)
	BENCH_TIMER(_timerFactorize)
	BENCH_TIMER(_timerFactorizePar)
	BENCH_TIMER(_timerMatVec)
	BENCH_TIMER(_timerGmres)

	class Indexer
	{
	public:
		Indexer(const Discretization& disc) : _disc(disc) { }

		// Strides
		inline int strideColNode() const CADET_NOEXCEPT { return static_cast<int>(_disc.nComp); }
		inline int strideColCell() const CADET_NOEXCEPT { return static_cast<int>(_disc.nNodes * strideColNode()); }
		inline int strideColComp() const CADET_NOEXCEPT { return 1; }

		inline int strideParComp() const CADET_NOEXCEPT { return 1; }
		inline int strideParLiquid() const CADET_NOEXCEPT { return static_cast<int>(_disc.nComp); }
		inline int strideParBound(int parType) const CADET_NOEXCEPT { return static_cast<int>(_disc.strideBound[parType]); }
		inline int strideParNode(int parType) const CADET_NOEXCEPT { return strideParLiquid() + strideParBound(parType); }
		inline int strideParBlock(int parType) const CADET_NOEXCEPT { return static_cast<int>(_disc.nParPoints[parType]) * strideParNode(parType); }

		// Offsets
		inline int offsetC() const CADET_NOEXCEPT { return _disc.nComp; }
		inline int offsetCp() const CADET_NOEXCEPT { return strideColNode() * _disc.nPoints + offsetC(); }
		inline int offsetCp(ParticleTypeIndex pti) const CADET_NOEXCEPT { return offsetCp() + _disc.parTypeOffset[pti.value]; }
		inline int offsetCp(ParticleTypeIndex pti, ParticleIndex pi) const CADET_NOEXCEPT { return offsetCp(pti) + strideParBlock(pti.value) * pi.value; }
		inline int offsetBoundComp(ParticleTypeIndex pti, ComponentIndex comp) const CADET_NOEXCEPT { return _disc.boundOffset[pti.value * _disc.nComp + comp.value]; }

		// Return pointer to first element of state variable in state vector
		template <typename real_t> inline real_t* c(real_t* const data) const { return data + offsetC(); }
		template <typename real_t> inline real_t const* c(real_t const* const data) const { return data + offsetC(); }

		template <typename real_t> inline real_t* cp(real_t* const data) const { return data + offsetCp(); }
		template <typename real_t> inline real_t const* cp(real_t const* const data) const { return data + offsetCp(); }

		template <typename real_t> inline real_t* q(real_t* const data) const { return data + offsetCp() + strideParLiquid(); }
		template <typename real_t> inline real_t const* q(real_t const* const data) const { return data + offsetCp() + strideParLiquid(); }

		// Return specific variable in state vector
		template <typename real_t> inline real_t& c(real_t* const data, unsigned int point, unsigned int comp) const { return data[offsetC() + comp + point * strideColNode()]; }
		template <typename real_t> inline const real_t& c(real_t const* const data, unsigned int point, unsigned int comp) const { return data[offsetC() + comp + point * strideColNode()]; }

	protected:
		const Discretization& _disc;
	};

	class Exporter : public ISolutionExporter
	{
	public:

		Exporter(const Discretization& disc, const ColumnModel1D<ConvDispOperator>& model, double const* data) : _disc(disc), _idx(disc), _model(model), _data(data) { }
		Exporter(const Discretization&& disc, const ColumnModel1D<ConvDispOperator>& model, double const* data) = delete;

		virtual bool hasParticleFlux() const CADET_NOEXCEPT { return false; }
		virtual bool hasParticleMobilePhase() const CADET_NOEXCEPT { return true; }
		virtual bool hasSolidPhase() const CADET_NOEXCEPT { return _disc.strideBound[_disc.nParType] > 0; }
		virtual bool hasVolume() const CADET_NOEXCEPT { return false; }
		virtual bool isParticleLumped(unsigned int parType) const CADET_NOEXCEPT { return _model._particles[parType]->isParticleLumped(); }
		virtual bool hasPrimaryExtent() const CADET_NOEXCEPT { return true; }
		virtual bool discHasSmoothnessIndicator() const CADET_NOEXCEPT { return _model._convDispOp.hasSmoothnessIndicator(); }

		virtual unsigned int numComponents() const CADET_NOEXCEPT { return _disc.nComp; }
		virtual unsigned int numPrimaryCoordinates() const CADET_NOEXCEPT { return _disc.nPoints; }
		virtual unsigned int numSecondaryCoordinates() const CADET_NOEXCEPT { return 0; }
		virtual unsigned int numInletPorts() const CADET_NOEXCEPT { return 1; }
		virtual unsigned int numOutletPorts() const CADET_NOEXCEPT { return 1; }
		virtual unsigned int numParticleTypes() const CADET_NOEXCEPT { return _disc.nParType; }
		virtual unsigned int numParticleShells(unsigned int parType) const CADET_NOEXCEPT { return _disc.nParPoints[parType]; }
		virtual unsigned int numBoundStates(unsigned int parType) const CADET_NOEXCEPT { return _disc.strideBound[parType]; }
		virtual unsigned int numBoundStates(unsigned int parType, unsigned int comp) const CADET_NOEXCEPT { return _disc.nBound[parType * _disc.nComp + comp]; }
		virtual unsigned int numMobilePhaseDofs() const CADET_NOEXCEPT { return _disc.nComp * _disc.nPoints; }
		virtual unsigned int numParticleMobilePhaseDofs() const CADET_NOEXCEPT
		{
			unsigned int nDofPerParType = 0;
			for (unsigned int i = 0; i < _disc.nParType; ++i)
				nDofPerParType += _disc.nParPoints[i];
			return _disc.nPoints * nDofPerParType * _disc.nComp;
		}
		virtual unsigned int numParticleMobilePhaseDofs(unsigned int parType) const CADET_NOEXCEPT { return _disc.nPoints * _disc.nParPoints[parType] * _disc.nComp; }
		virtual unsigned int numSolidPhaseDofs() const CADET_NOEXCEPT
		{
			unsigned int nDofPerParType = 0;
			for (unsigned int i = 0; i < _disc.nParType; ++i)
				nDofPerParType += _disc.nParPoints[i] * _disc.strideBound[i];
			return _disc.nPoints * nDofPerParType;
		}
		virtual unsigned int numSolidPhaseDofs(unsigned int parType) const CADET_NOEXCEPT { return _disc.nPoints * _disc.nParPoints[parType] * _disc.strideBound[parType]; }
		virtual unsigned int numParticleFluxDofs() const CADET_NOEXCEPT { return 0; }
		virtual unsigned int numVolumeDofs() const CADET_NOEXCEPT { return 0; }

		virtual int writeMobilePhase(double* buffer) const;
		virtual int writeSolidPhase(double* buffer) const;
		virtual int writeParticleMobilePhase(double* buffer) const;
		virtual int writeSolidPhase(unsigned int parType, double* buffer) const;
		virtual int writeParticleMobilePhase(unsigned int parType, double* buffer) const;
		virtual int writeParticleFlux(double* buffer) const;
		virtual int writeParticleFlux(unsigned int parType, double* buffer) const;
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
		/**
		* @brief calculates, writes the physical radial/particle coordinates of the DG discretization with double! interface nodes
		*/
		virtual int writeParticleCoordinates(unsigned int parType, double* coords) const
		{
			return _model._particles[parType]->writeParticleCoordinates(coords);
		}

	protected:
		const Discretization& _disc;
		const Indexer _idx;
		const ColumnModel1D<ConvDispOperator>& _model;
		double const* const _data;
	};

	typedef Eigen::Triplet<double> T;

	/**
	 * @brief Recomputes the bulk side operator of the film transfer term of every particle type
	 * @details The unit operation owns COL_POROSITY and the particle models own the film transfer
	 *          coefficient, while the shape of the operator is a property of the bulk discretization.
	 *          This gathers the first two and lets the transport operator assemble the result, which
	 *          the particle models then apply without having to interpret it. Must be called whenever
	 *          the porosity, the film transfer coefficient or the transport operator changes.
	 */
	void updateFilmTransferOperator(unsigned int secIdx);

	/**
	 * @brief Sets the node local bulk side operator of the film transfer term from the current porosity
	 * @details This is all that can be set up before the particle models and the transport operator are
	 *          configured, and it is what every discretization and geometry but a smoothly varying cross
	 *          section is restricted to anyway.
	 */
	inline void updateFilmTransferPrefactor()
	{
		Indexer idxr(_disc);

		for (unsigned int i = 0; i < _disc.nPoints; ++i)
			_invBetaC[i] = 1.0 / _colPorosity[i] - 1.0;

		const bulkFilmTransfer nodeLocal{ _invBetaC.data(), nullptr, 1, 1, 0, idxr.strideColNode() };
		std::fill(_bulkFilmTransfer.begin(), _bulkFilmTransfer.end(), nodeLocal);
	}

	//!< Scratch for the nodal film transfer flux, selected by the residual type
	inline double* filmFluxBuffer(double*) CADET_NOEXCEPT { return _filmFluxBulk.data(); }
	inline active* filmFluxBuffer(active*) CADET_NOEXCEPT { return _filmFluxBulkAd.data(); }


	void setJacobianPattern(SparseMatrix<double, RowMajor>& globalJ, unsigned int secIdx, bool hasBulkReaction)
	{
		Indexer idxr(_disc);
		std::vector<T> tripletList;

		int bulkEntries = _convDispOp.nJacEntries(false);
		if (hasBulkReaction)
			bulkEntries += _disc.nPoints * _disc.nComp * _disc.nComp; // add nComp entries for every component at each discrete bulk point

		// particle
		int isothermNNZ = 0;
		int particleEntries = 0;
		for (int type = 0; type < _disc.nParType; type++)
		{
			isothermNNZ = (idxr.strideParNode(type)) * _disc.nParPoints[type] * _disc.strideBound[type]; // every bound sate might depend on every bound and liquid state
			particleEntries += _disc.nPoints * _particles[type]->jacobianNNZperParticle() + isothermNNZ;

			// bulk rows that a non-local film transfer operator adds
			particleEntries += _disc.nPoints * _disc.nComp * (_bulkFilmTransfer[type].stencilSize - 1);
		}

		tripletList.reserve(bulkEntries + particleEntries);

		unsigned int bulkOffset = idxr.offsetC();
		_convDispOp.convDispJacPattern(tripletList, bulkOffset);

		// bulk reaction jacobian
		if (hasBulkReaction)
		{
			for (unsigned int colNode = 0; colNode < _disc.nPoints; colNode++)
			{
				for (unsigned int comp = 0; comp < _disc.nComp; comp++)
				{
					for (unsigned int toComp = 0; toComp < _disc.nComp; toComp++)
					{
						tripletList.push_back(T(idxr.offsetC() + colNode * idxr.strideColNode() + comp * idxr.strideColComp(),
							idxr.offsetC() + colNode * idxr.strideColNode() + toComp * idxr.strideColComp(),
							0.0));
					}
				}
			}
		}

		// particle jacobian (including film diffusion, isotherm, reaction and time derivative)
		for (int colNode = 0; colNode < _disc.nPoints; colNode++)
		{
			for (int type = 0; type < _disc.nParType; type++)
			{
				_particles[type]->setParJacPattern(tripletList, idxr.offsetCp(ParticleTypeIndex{static_cast<unsigned int>(type)}, ParticleIndex{static_cast<unsigned int>(colNode)}), idxr.offsetC() + colNode * idxr.strideColNode(), colNode, secIdx, _bulkFilmTransfer[type]);
			}
		}

		const auto& cm = _reaction.conservedMoieties("liquid");
		if (cm.isEnabled() && cm.numEquilibriumReactions() > 0)
			cm.addPatternToBlocks(tripletList, _disc.nComp, idxr.offsetC(), _disc.nPoints, idxr.strideColNode(), 0, globalJ.cols());

		globalJ.setFromTriplets(tripletList.begin(), tripletList.end());
	}

	/**
	 * @brief Assembles the transport Jacobian, optionally emitting the bulk residual along with it
	 * @details With @p fuseBulkResidual the convection dispersion operator produces its residual in the
	 *          same sweep that assembles its Jacobian, and the caller skips the separate evaluation.
	 *          The remaining blocks are assembled afterwards either way, since the film transfer and
	 *          reaction Jacobians add into the bulk rows that the operator assigns.
	 */
	template <bool fuseBulkResidual, typename StateType, typename ResidualType>
	int calcTransportJacobian(const double t, const unsigned int secIdx, const StateType* const y, double const* const yDot, ResidualType* const res)
	{
		Indexer idxr(_disc);
		// inlet and bulk jacobian
		if constexpr (fuseBulkResidual)
			_convDispOp.residualWithTransportJacobian(*this, t, secIdx, y, yDot, res, _globalJac, _jacInlet, idxr.offsetC());
		else
			_convDispOp.calcTransportJacobian(*this, t, secIdx, _globalJac, _jacInlet, idxr.offsetC(), y);

		// particle transport jacobian
		for (int colNode = 0; colNode < _disc.nPoints; colNode++)
		{
			for (int parType = 0; parType < _disc.nParType; parType++)
			{
				_particles[parType]->calcParticleDiffJacobian(secIdx, colNode, idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ static_cast<unsigned int>(colNode) }), _globalJac);
			}
		}

		std::vector<active> pointVelocities(_disc.nPoints);
		for (unsigned int pt = 0; pt < _disc.nPoints; ++pt)
			pointVelocities[pt] = _convDispOp.currentVelocity(_convDispOp.relativeCoordinate(pt));

		for (unsigned int parType = 0; parType < _disc.nParType; parType++)
		{
			_particles[parType]->calcFilmDiffJacobian(secIdx, idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }), idxr.offsetC(), _disc.nPoints, _disc.nParType, _bulkFilmTransfer[parType], &_parTypeVolFrac[0], &pointVelocities[0], _globalJac);
		}

		return _globalJac.isCompressed(); // check if the jacobian estimation fits the pattern
	}

	/**
	 * @brief computes the jacobian via finite differences (testing purpose)
	 */
	MatrixXd calcFDJacobian(const double* y_, const double* yDot_, const SimulationTime simTime, util::ThreadLocalStorage& threadLocalMem, double alpha) {

		// create solution vectors
		Eigen::Map<const VectorXd> hmpf(y_, numDofs());
		VectorXd y = hmpf;
		VectorXd yDot;
		if (yDot_)
		{
			Eigen::Map<const VectorXd> hmpf2(yDot_, numDofs());
			yDot = hmpf2;
		}
		else
			return MatrixXd::Zero(numDofs(), numDofs());

		VectorXd res = VectorXd::Zero(numDofs());
		const double* yPtr = &y[0];
		const double* yDotPtr = &yDot[0];
		double* resPtr = &res[0];
		// create FD jacobian
		MatrixXd Jacobian = MatrixXd::Zero(numDofs(), numDofs());
		// set FD step
		double epsilon = 0.01;

		residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, yPtr, yDotPtr, resPtr, threadLocalMem);

		for (int col = 0; col < Jacobian.cols(); col++)
		{
			Jacobian.col(col) = -(1.0 + alpha) * res;
		}
		/*	 Residual(y+h)	*/
		// state DOFs
		for (int dof = 0; dof < Jacobian.cols(); dof++)
		{
			y[dof] += epsilon;
			residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, yPtr, yDotPtr, resPtr, threadLocalMem);
			y[dof] -= epsilon;
			Jacobian.col(dof) += res;
		}

		// state derivative Jacobian
		for (int dof = 0; dof < Jacobian.cols(); dof++)
		{
			yDot[dof] += epsilon;
			residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, yPtr, yDotPtr, resPtr, threadLocalMem);
			yDot[dof] -= epsilon;
			Jacobian.col(dof) += alpha * res;
		}

		///*	exterminate numerical noise	 */
		//for (int i = 0; i < Jacobian.rows(); i++) {
		//	for (int j = 0; j < Jacobian.cols(); j++) {
		//		if (std::abs(Jacobian(i, j)) < 1e-10) Jacobian(i, j) = 0.0;
		//	}
		//}
		Jacobian /= epsilon;

		return Jacobian;
	}

};

extern template class ColumnModel1D<parts::AxialConvectionDispersionOperatorBaseCollocationDG>;
extern template class ColumnModel1D<parts::VariableCrossSectionConvectionDispersionOperatorBaseDG>;
extern template class ColumnModel1D<parts::AxialConvectionDispersionOperatorBaseFV>;
extern template class ColumnModel1D<parts::RadialConvectionDispersionOperatorBaseFV>;
extern template class ColumnModel1D<parts::FrustumConvectionDispersionOperatorBaseFV>;

IUnitOperation* createAxialCol1DDG(UnitOpIdx uoId);
IUnitOperation* createVariableCrossSectionCol1DDG(UnitOpIdx uoId);
IUnitOperation* createAxialCol1DFV(UnitOpIdx uoId);
IUnitOperation* createRadialCol1DFV(UnitOpIdx uoId);
IUnitOperation* createFrustumCol1DFV(UnitOpIdx uoId);

} // namespace model
} // namespace cadet

#endif  // LIBCADET_COLUMNMODEL1D_HPP_
