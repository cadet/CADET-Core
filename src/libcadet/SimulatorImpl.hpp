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
 * Simulator implementation.
 */

#ifndef LIBCADET_SIMULATOR_IMPL_HPP_
#define LIBCADET_SIMULATOR_IMPL_HPP_

#include <vector>
#include <unordered_map>

#include "SundialsVector.hpp"

#include "cadet/Simulator.hpp"
#include "AutoDiff.hpp"
#include "SlicedVector.hpp"
#include "common/Timer.hpp"

namespace cadet
{

int residualDaeWrapper(double t, N_Vector y, N_Vector yDot, N_Vector res, void* userData);

int linearSolverSolve(SUNLinearSolver ls, SUNMatrix, N_Vector x, N_Vector b, double tol);
int linearSolverSetScalingVectors(SUNLinearSolver ls, N_Vector weight, N_Vector);

int residualSensWrapper(int ns, double t, N_Vector y, N_Vector yDot, N_Vector res, 
		N_Vector* yS, N_Vector* ySDot, N_Vector* resS,
		void *userData, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3);

//int weightWrapper(N_Vector y, N_Vector ewt, void *user_data);

class ISimulatableModel;

/**
 * @brief Provides functionality to simulate a model using a time integrator
 * @details This class is responsible for managing the time integration process 
 *          and holds all memory associated with that (e.g., state vectors).
 */
class Simulator : public ISimulator
{
public:

	Simulator(unsigned int solver = 0);

	virtual ~Simulator() CADET_NOEXCEPT;

	virtual std::unordered_map<ParameterId, double> getAllParameterValues() const;
	virtual bool hasParameter(const ParameterId& pId) const;
	virtual void setSensitiveParameter(const ParameterId& id);
	virtual void setSensitiveParameter(const ParameterId& id, double absTolS);
	virtual void clearSensParams();
	virtual unsigned int numSensParams() const CADET_NOEXCEPT;
	virtual void setSensitiveParameterValue(const ParameterId& id, double value);
	virtual void setSensitiveParameterValue(unsigned int idx, double value);
	virtual void setSensitiveParameterFactors(unsigned int idx, double const* factors);
	virtual void setSensitiveParameter(ParameterId const* ids, double const* diffFactors, unsigned int numParams, double absTolS);
	virtual void setSensitiveParameter(ParameterId const* ids, unsigned int numParams, double absTolS);
	virtual void setParameterValue(const ParameterId& id, double value);

	virtual void setSolutionTimes(const std::vector<double>& solutionTimes);
	virtual const std::vector<double>& getSolutionTimes() const;
	virtual void setSolutionTimesUnitState(const std::vector<double>& solutionTimesUnitState);
	virtual const std::vector<double>& getSolutionTimesUnitState() const;
	virtual void setSectionTimes(const std::vector<double>& sectionTimes);
	virtual void setSectionTimes(const std::vector<double>& sectionTimes, const std::vector<bool>& sectionContinuity);

	virtual void initializeModel(IModelSystem& model);

	virtual void setLinearSolver(unsigned int solver);
	virtual void setIDALinearSolver();

	virtual void applyInitialCondition();
	virtual void setInitialCondition(IParameterProvider& paramProvider);
	virtual void applyInitialCondition(double const* const initState);
	virtual void applyInitialCondition(double const* const initState, double const* const initStateDot);
	virtual void applyInitialConditionFwdSensitivities(double const * const* const initSens, double const * const* const initSensDot);
	virtual void skipConsistentInitialization();
	virtual void setConsistentInitialization(ConsistentInitialization ci);
	virtual void setConsistentInitializationSens(ConsistentInitialization ci);

	virtual void initializeFwdSensitivities();
	virtual void initializeFwdSensitivities(double const * const* const initSens, double const * const* const initSensDot);

	virtual void setSolutionRecorder(ISolutionRecorder* recorder);

	virtual void integrate();

	virtual double const* getLastSolution(unsigned int& len) const;
	virtual double const* getLastSolutionDerivative(unsigned int& len) const;

	virtual std::vector<double const*> getLastSensitivities(unsigned int& len) const;
	virtual std::vector<double const*> getLastSensitivityDerivatives(unsigned int& len) const;

	virtual void configure(IParameterProvider& paramProvider);
	virtual void reconfigure(IParameterProvider& paramProvider);
	virtual void configureTimeIntegrator(double relTol, double absTol, double initStepSize, unsigned int maxSteps, double maxStepSize);
	virtual void configureTimeIntegrator(double relTol, double absTol, const std::vector<double>& initStepSizes, unsigned int maxSteps, double maxStepSize);
	virtual void setSensitivityErrorTolerance(double relTol, double const* absTol);

	virtual void setRelativeErrorTolerance(double relTol);
	virtual void setAbsoluteErrorTolerance(double absTol);
	virtual void setAbsoluteErrorTolerance(const std::vector<double>& absTol);
	virtual void setAlgebraicErrorTolerance(double algTol) CADET_NOEXCEPT { _algTol = algTol; }
	virtual void setInitialStepSize(double stepSize);
	virtual void setInitialStepSize(const std::vector<double>& stepSize);
	virtual void setMaximumSteps(unsigned int maxSteps);
	virtual void setMaximumStepSize(double maxStepSize);
	virtual void setRelativeErrorToleranceSens(double relTol);
	virtual void setSensitivityErrorControl(bool enabled);
	virtual void setMaxNewtonIteration(unsigned int nIter);
	virtual void setMaxErrorTestFails(unsigned int nFails);
	virtual void setMaxConvergenceFails(unsigned int nFails);
	virtual void setMaxSensNewtonIteration(unsigned int nIter);

	virtual bool reconfigureModel(IParameterProvider& paramProvider);
	virtual bool reconfigureModel(IParameterProvider& paramProvider, unsigned int unitOpIdx);

	virtual IModelSystem* model() CADET_NOEXCEPT;
	virtual IModelSystem const* model() const CADET_NOEXCEPT;

	virtual unsigned int numDofs() const CADET_NOEXCEPT;
	virtual void setNumThreads(unsigned int nThreads) CADET_NOEXCEPT;

	virtual double lastSimulationDuration() const CADET_NOEXCEPT { return _lastIntTime; }
	virtual double totalSimulationDuration() const CADET_NOEXCEPT { return _timerIntegration.totalElapsedTime(); }

	virtual void setNotificationCallback(INotificationCallback* nc) CADET_NOEXCEPT;
	virtual bool stoppedByNotificationCallback() CADET_NOEXCEPT { return _stoppedByCallback; }

protected:

	/**
	 * @brief Clears memory used for time integration of a model
	 */
	void clearModel() CADET_NOEXCEPT;

	/**
	 * @brief Writes the solution at time point t
	 * @param [in] t Current time point
	 * @param [in] writeUnitState If @c true, internal unit state (bulk, particle, etc.) is written in addition to inlet/outlet
	 */
	void writeSolution(double t, bool writeUnitState = true);

	/**
	 * @brief Computes the index of the next section from the given time @p t
	 * @details Returns the lowest index @c i with @f$ t_i \geq t @f$, where 
	 *          @f$ t_i @f$ is an element of @c _sectionTimes.
	 * @param [in] t Current time
	 * @param [in] startIdx Index of the first section the search should begin with
	 * @return Index of the next section corresponding to time @p t
	 */
	unsigned int getNextSection(double t, unsigned int startIdx) const;

	/**
	 * @brief Computes the index of the current section from the given time @p t
	 * @details Returns the lowest index @c i with @f$ t_i \leq t \leq t_{i+1} @f$,
	 *          where @f$ t_i @f$ is an element of @c _sectionTimes.
	 *          Whereas getNextSection() returns the index of the next section,
	 *          this function stays within the current section due to the second
	 *          inequality condition.
	 * @param [in] t Current time
	 * @return Index of the current section corresponding to time @p t
	 */
	unsigned int getCurrentSection(double t) const;

	/**
	 * @brief Enables or disables sensitivities in IDAS and allocates space for sensitivity state vectors
	 * @param [in] nSens Number of sensitivities
	 */
	void preFwdSensInit(unsigned int nSens);

	/**
	 * @brief Releases the sensitivity state vectors with the count they were allocated with
	 */
	void destroyFwdSensVectors() CADET_NOEXCEPT;

	/**
	 * @brief Sets up IDAS for computing sensitivities
	 * @details Main objective is handing the initial values of the sensitivity subsystems over to IDAS
	 * 
	 * @param [in] nSens Number of sensitivities
	 */
	void postFwdSensInit(unsigned int nSens);

	/**
	 * @brief Returns the number of AD directions that are assigned to a parameter sensitivity
	 * @return Total number of AD directions used for parameter sensitivities
	 */
	inline unsigned int numSensitivityAdDirections() const { return _sensitiveParams.slices(); }

	/**
	 * @brief Checks the initial step sizes against the section times
	 * @details One step size for the whole simulation or one for each section is expected. Both
	 *          are set independently of each other, so this is checked when the integration starts.
	 */
	void checkInitStepSize() const;

	/**
	 * @brief Sets the SECTION_TIMES parameter sensitive that matches the given parameter @p id
	 * @param [in] id Parameter Id of the sensitive parameter
	 * @param [in] adDirection AD direction assigned to this parameter
	 * @param [in,out] adValue On entry value of the derivative in the given direction, on exit the (possibly corrected) value
	 * @return @c true if the given parameter matches a SECTION_TIMES parameter, otherwise @c false
	 */
	bool setSectionTimesSensitive(const ParameterId& id, unsigned int adDirection, double adValue);

	/**
	 * @brief Sets all AD directions for sensitive parameters again
	 * @details This is necessary if the underlying active datatypes have been changed.
	 */
	void resetSensParams();

	/**
	 * @brief Updates the error tolerances in IDAS
	 * @details Sets the absolute and relative error tolerances in IDAS. If the absolute error
	 *          tolerances are given as vector / array, a model is required to expand the
	 *          error specification or fill in missing DOFs. If a model is not present, nothing
	 *          happens (i.e., the errors are not updated within IDAS). If IDAS has not been
	 *          initialized yet, nothing happens.
	 */
	void updateMainErrorTolerances();

	/**
	 * @brief Prepares the simulator for step-by-step integration
	 * @details Performs all initialization steps normally done in integrate(),
	 *          but stops before the actual time integration loop.
	 */
	virtual void prepareIntegrator();

	/**
	 * @brief Performs one integration step until target time
	 * @param [in] tEnd Target time
	 * @param [out] tReached Actually reached time
	 * @return 0 on success, negative error code otherwise
	 */
	virtual int integrateStep(double tEnd, double& tReached);

	/**
	 * @brief Reinitializes the integrator at the given time
	 * @param [in] currentTime Current simulation time
	 * @return 0 on success, negative error code otherwise
	 */
	virtual int reinitialize(double currentTime) override;

	friend int ::cadet::residualDaeWrapper(double t, N_Vector y, N_Vector yDot, N_Vector res, void* userData);

	friend int ::cadet::linearSolverSolve(SUNLinearSolver ls, SUNMatrix, N_Vector x, N_Vector b, double tol);
	friend int ::cadet::linearSolverSetScalingVectors(SUNLinearSolver ls, N_Vector weight, N_Vector);

//	friend int ::cadet::weightWrapper(N_Vector y, N_Vector ewt, void *user_data);

	friend int ::cadet::residualSensWrapper(int ns, double t, N_Vector y, N_Vector yDot, N_Vector res, 
			N_Vector* yS, N_Vector* ySDot, N_Vector* resS,
			void *userData, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3);

	ISimulatableModel* _model; //!< Simulated model, not owned by the Simulator

	ISolutionRecorder* _solRecorder;

	void* _idaMemBlock; //!< IDAS internal memory


	/**
	 * @brief Determines whether the transition from section i to section i+1 is continuous.
	 * @details The solver will be reset only at discontinuous transitions. The i-th element 
	 *          corresponds to the transition from _sectionTimes[i+1] to _sectionTimes[i+2]. 
	 *          Therefore size = nsec - 1.
	 */
	std::vector<bool> _sectionContinuity;

	std::vector<double> _solutionTimes; //!< Contains the time transformed user specified times for writing solutions to the output
	std::vector<double> _solutionTimesUnitState; //!< Subset of _solutionTimes at which internal unit state (bulk, particle, etc.) is written

	N_Vector _vecStateY; //!< IDAS state vector	
	N_Vector _vecStateYdot; //!< IDAS state vector time derivative
	N_Vector* _vecFwdYs; //!< IDAS sensitivities vector	
	N_Vector* _vecFwdYsDot; //!< IDAS sensitivities vector time derivative
	unsigned int _numFwdSensVecs; //!< Number of vectors in _vecFwdYs and _vecFwdYsDot, which can differ from the current number of sensitive parameters
	util::SlicedVector<ParameterId> _sensitiveParams; //!< Stores (fused) sensitive parameters
	std::vector<double> _sensitiveParamsFactor; //!< Stores the factors of the linear sensitive parameter combinations
	std::vector<active> _sectionTimes; //!< Stores the AD variables used for SECTION_TIMES parameter derivatives
	
	double _relTolS; //!< Relative tolerance for forward sensitivity systems in the time integration
	std::vector<double> _absTolS; //!< Absolute tolerances for forward sensitivity systems in the time integration

	std::vector<double> _absTol; //!< Absolute tolerance for the original system in the time integration
	double _relTol; //!< Relative tolerance for the original system in the time integration
	double _algTol; //!< Tolerance for the solution of algebraic equations in the consistent initialization
	std::vector<double> _initStepSize; //!< Initial step size for the time integrator
	unsigned int _maxSteps; //!< Maximum number of time integration steps
	double _maxStepSize; //!< Maximum time step size
	unsigned int _nThreads; //!< Maximum number of threads CADET is allowed to use 0, disables maximum setting

	bool _modifiedNewton; //!< Determines whether modified or full Newton method is used

	bool _sensErrorTestEnabled; //!< Determines whether forward sensitivity systems participate in the local time integration error test
	unsigned int _maxNewtonIter; //!< Maximum number of Newton iterations for original DAE system
	unsigned int _maxErrorTestFail; //!< Maximum number of local time integration error test failures
	unsigned int _maxConvTestFail; //!< Maximum number of Newton iteration failures
	unsigned int _maxBDFOrder; //!< Maximum order of the variable-order BDF formula
	unsigned int _maxNewtonIterSens; //!< Maximum number of Newton iterations for forward sensitivity systems

	SectionIdx _curSec; //!< Index of the current section
	long int _idasStatsOffset[4]; //!< IDAS counters (steps, residual calls, linear setups, error test failures) of the preceding sections, which IDAReInit resets
	long int _nLinSolverSetups; //!< Number of times the Jacobian was recomputed and refactorized, counted here because IDAS cannot: CADET attaches a matrix-free linear solver with no preconditioner, so idaLsInitialize() sets ida_lsetup to NULL and IDAS never increments its own counter

	bool _skipConsistencyStateY; //!< Flag that determines whether the consistent initialization is skipped
	bool _skipConsistencySensitivity; //!< Flag that determines whether the consistent initialization of the sensitivity systems is skipped

	ConsistentInitialization _consistentInitMode; //!< Mode that determines consistent initialization behavior
	ConsistentInitialization _consistentInitModeSens; //!< Mode that determines consistent initialization behavior of the sensitivity systems

	active* _vecADres; //!< Vector of AD datatypes for holding the residual
	active* _vecADy; //!< Vector of AD datatypes for holding the state vector

	Timer _timerIntegration; //!< Timer measuring the duration of the call to integrate()
	double _lastIntTime; //!< Last simulation duration

	INotificationCallback* _notification; //!< Callback handler for notifications
	bool _stoppedByCallback; //!< Flag that is set to @c true if the simulation was stopped by the notification callback
	SUNLinearSolver _linearSolver; //!< Sunlinearsolver object.
	N_Vector _linearSolverWeight; //!< Weight vector.
	SUNContext _sunctx; //!< Idas suncontext object
	unsigned int _linSolverType; //!< which linear solver to Use
	double _nonLinCoeff; //!< Idas nonlinearsolver coefficient
	double _alpha; //!< Idas inverse stepsize
};

} // namespace cadet

#endif  // LIBCADET_SIMULATOR_IMPL_HPP_
