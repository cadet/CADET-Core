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

#include "model/MultiChannelTransportModel.hpp"
#include "ParamReaderHelper.hpp"
#include "AdUtils.hpp"
#include "SimulationTypes.hpp"
#include "SensParamUtil.hpp"
#include "linalg/DenseMatrix.hpp"
#include "linalg/Norms.hpp"
#include "ParallelSupport.hpp"

#include <algorithm>

#include "LoggingUtils.hpp"
#include "Logging.hpp"

namespace cadet
{

namespace model
{

int MultiChannelTransportModel::multiplexInitialConditions(const cadet::ParameterId& pId, unsigned int adDirection, double adValue)
{
	if (pId.name == hashString("INIT_C") && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep))
	{
		if ((pId.reaction == ReactionIndep) && _singleRadiusInitC)
		{
			_sensParams.insert(&_initC[pId.component]);
			for (unsigned int r = 0; r < _disc.nChannel; ++r)
				_initC[r * _disc.nComp + pId.component].setADValue(adDirection, adValue);

			return 1;
		}
		else if ((pId.reaction != ReactionIndep) && !_singleRadiusInitC)
		{
			_sensParams.insert(&_initC[pId.reaction * _disc.nComp + pId.component]);
			_initC[pId.reaction * _disc.nComp + pId.component].setADValue(adDirection, adValue);
			return 1;
		}

		return -1;
	}
	else if (pId.name == hashString("INIT_C"))
		return -1;

	return 0;
}

int MultiChannelTransportModel::multiplexInitialConditions(const cadet::ParameterId& pId, double val, bool checkSens)
{
	if (pId.name == hashString("INIT_C") && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep))
	{
		if ((pId.reaction == ReactionIndep) && _singleRadiusInitC)
		{
			if (checkSens && !contains(_sensParams, &_initC[pId.component]))
				return -1;

			for (unsigned int r = 0; r < _disc.nChannel; ++r)
				_initC[r * _disc.nComp + pId.component].setValue(val);

			return 1;
		}
		else if ((pId.reaction != ReactionIndep) && !_singleRadiusInitC)
		{
			if (checkSens && !contains(_sensParams, &_initC[pId.reaction * _disc.nComp + pId.component]))
				return -1;

			_initC[pId.reaction * _disc.nComp + pId.component].setValue(val);
			return 1;
		}
		else
			return -1;
	}

	return 0;
}

void MultiChannelTransportModel::applyInitialCondition(const SimulationState& simState) const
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

	// Loop over axial cells
	for (unsigned int col = 0; col < _disc.nCol; ++col)
	{
		// Loop over radial cells
		for (unsigned int rad = 0; rad < _disc.nChannel; ++rad)
		{
			// Loop over components in cell
			for (unsigned comp = 0; comp < _disc.nComp; ++comp)
				stateYbulk[col * idxr.strideColAxialCell() + rad * idxr.strideChannelCell() + comp * idxr.strideColComp()] = static_cast<double>(_initC[comp + rad * _disc.nComp]);
		}
	}
}

void MultiChannelTransportModel::readInitialCondition(IParameterProvider& paramProvider)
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
	_singleRadiusInitC = (initC.size() < _disc.nComp * _disc.nChannel);

	if (((initC.size() < _disc.nComp) && _singleRadiusInitC) || ((initC.size() < _disc.nComp * _disc.nChannel) && !_singleRadiusInitC))
		throw InvalidParameterException("INIT_C does not contain enough values for all components (and radial zones)");

	checkNonNegativeField(initC, "INIT_C");

	if (!_singleRadiusInitC)
		ad::copyToAd(initC.data(), _initC.data(), _disc.nComp * _disc.nChannel);
	else
	{
		for (unsigned int r = 0; r < _disc.nChannel; ++r)
			ad::copyToAd(initC.data(), _initC.data() + r * _disc.nComp, _disc.nComp);
	}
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
 *                 Once all @f$ c_i @f$, @f$ c_{p,i} @f$, and @f$ q_i^{(j)} @f$ have been computed, solve for the
 *                 fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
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
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     diagonal blocks.</li>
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
void MultiChannelTransportModel::consistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	// Step 1: Solve rapid-equilibrium reactions in the bulk liquid, keeping the conserved moieties of each block
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.hasRapidEquilibrium())
		return;

	Indexer idxr(_disc);
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();
	const unsigned int probSize = _disc.nComp;

	// The nonlinear solver factorizes this matrix, so it has to own its pivot array
	linalg::DenseMatrix jacobianMatrix;
	jacobianMatrix.resize(probSize, probSize);

	for (unsigned int colCell = 0; colCell < _disc.nCol * _disc.nChannel; ++colCell)
	{
		LinearBufferAllocator tlmAlloc = threadLocalMem.get();
		double* const cLocal = vecStateY + idxr.offsetC() + colCell * idxr.strideChannelCell();
		const unsigned int axialCell = colCell / _disc.nChannel;
		const unsigned int channelCell = colCell % _disc.nChannel;
		const double z = (0.5 + static_cast<double>(axialCell)) / static_cast<double>(_disc.nCol);
		const ColumnPosition colPos{z, static_cast<double>(channelCell), 0.0};

		BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
		double* const solution = static_cast<double*>(solutionBuffer);
		std::copy_n(cLocal, probSize, solution);

		BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(probSize);
		double* const conserved = static_cast<double*>(conservedBuffer);
		cm.applyToVector(conserved, cLocal, probSize);

		BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
		double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

		std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
		{
			mat.setAll(0.0);

			// Upper part: conserved moieties
			for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
			{
				for (unsigned int comp = 0; comp < probSize; ++comp)
					mat.native(moiety, comp) = L(moiety, comp);
			}

			// Lower part: equilibrium equations
			unsigned int eqIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (reaction)
					reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize, x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
			}

			return eqIdx == nEq;
		};

		std::function<bool(double const* const, double* const)> resFunc = [&](double const* const x, double* const r)
		{
			// Upper part: conserved moieties
			cm.applyToVector(r, x, probSize);
			for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
				r[moiety] -= conserved[moiety];

			// Lower part: equilibrium equations
			unsigned int eqIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (reaction)
					reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, probSize, x, r + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
			}

			return eqIdx == nEq;
		};

		const bool success = _nonlinearSolver->solve(resFunc, jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);

		// Composite solvers can report a failed intermediate method even if a
		// subsequent method has produced a valid final iterate.
		const bool validFinalIterate = success
			|| (resFunc(solution, nonlinMem) && (linalg::linfNorm(nonlinMem, probSize) <= errorTol));

		if (validFinalIterate)
			std::copy_n(solution, probSize, cLocal);
		else
			LOG(Error) << "Consistent liquid equilibrium initialization failed at bulk cell " << colCell;
	}
}

/**
 * @brief Solves the time derivative system of the bulk blocks with rapid-equilibrium reactions
 * @details The time derivative Jacobian of a block contains the conserved moiety matrix @f$ L @f$ in its moiety rows.
 *          The algebraic equilibrium rows are differentiated with respect to time, which yields
 *          @f$ \frac{\partial g}{\partial c} \dot{c} = 0 @f$. Nothing is done without rapid-equilibrium reactions,
 *          since the time derivative Jacobian is the identity matrix then.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] vecStateY State vector at which the equilibrium Jacobian is evaluated
 * @param [in,out] rhs On entry, right hand side (full state vector including inlet DOFs). On exit, solution of the system.
 * @param [in] threadLocalMem Thread local memory
 */
void MultiChannelTransportModel::solveBulkTimeDerivativeSystem(const SimulationTime& simTime, double const* vecStateY, double* const rhs, util::ThreadLocalStorage& threadLocalMem)
{
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.hasRapidEquilibrium())
		return;

	Indexer idxr(_disc);
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();

	linalg::DenseMatrix jacobianMatrix;
	jacobianMatrix.resize(_disc.nComp, _disc.nComp);

	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(_disc.nComp);
	double* const scaleFactors = static_cast<double*>(scaleBuffer);

	for (unsigned int colCell = 0; colCell < _disc.nCol * _disc.nChannel; ++colCell)
	{
		const unsigned int offset = idxr.offsetC() + colCell * idxr.strideChannelCell();
		const unsigned int axialCell = colCell / _disc.nChannel;
		const unsigned int channelCell = colCell % _disc.nChannel;
		const double z = (0.5 + static_cast<double>(axialCell)) / static_cast<double>(_disc.nCol);
		const ColumnPosition colPos{z, static_cast<double>(channelCell), 0.0};

		jacobianMatrix.setAll(0.0);

		// Moiety rows: dF / dyDot = L
		for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
		{
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				jacobianMatrix.native(moiety, comp) = L(moiety, comp);
		}

		// Equilibrium rows: dg / dc * cDot = -dg / dt, explicitly time-dependent equilibrium equations are not supported yet
		unsigned int eqIdx = 0;
		for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
		{
			if (reaction)
				reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp, vecStateY + offset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
		}
		cadet_assert(eqIdx == nEq);
		std::fill_n(rhs + offset + nMoieties, nEq, 0.0);

		jacobianMatrix.rowScaleFactors(scaleFactors);
		jacobianMatrix.scaleRows(scaleFactors);
		if (!jacobianMatrix.factorize() || !jacobianMatrix.solve(scaleFactors, rhs + offset))
			LOG(Error) << "Solving the time derivative system failed at bulk cell " << colCell;
	}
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
 *                 Once all @f$ c_i @f$, @f$ c_{p,i} @f$, and @f$ q_i^{(j)} @f$ have been computed, solve for the
 *                 fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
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
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     diagonal blocks.</li>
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
void MultiChannelTransportModel::consistentInitialTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// Step 2: Compute the correct time derivative of the state vector

	// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

	// Note that the residual has not been negated, yet. We will do that now.
	for (unsigned int i = idxr.offsetC(); i < numDofs(); ++i)
		vecStateYdot[i] = -vecStateYdot[i];

	// Handle bulk column block
	_convDispOp.solveTimeDerivativeSystem(simTime, vecStateYdot + idxr.offsetC());
	solveBulkTimeDerivativeSystem(simTime, vecStateY, vecStateYdot, threadLocalMem);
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
 *                 Only solve for the fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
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
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     bulk block and the unchanged particle block time derivative vectors.</li>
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
void MultiChannelTransportModel::leanConsistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("MultiChannelTransportModel lean consistent initialization: reactions in rapid equilibrium are not supported yet");

	consistentInitialState(simTime, vecStateY, adJac, errorTol, threadLocalMem);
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
 *                 Only solve for the fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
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
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     bulk block and the unchanged particle block time derivative vectors.</li>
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
void MultiChannelTransportModel::leanConsistentInitialTimeDerivative(double t, double const* const vecStateY, double* const vecStateYdot, double* const res, util::ThreadLocalStorage& threadLocalMem)
{
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("MultiChannelTransportModel lean consistent initialization: reactions in rapid equilibrium are not supported yet");

	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// Step 2: Compute the correct time derivative of the state vector

	// Step 2a: Assemble, factorize, and solve column bulk block of linear system

	// Note that the residual is not negated as required at this point. We will fix that later.

	double* const resSlice = res + idxr.offsetC();

	// Handle bulk block
	_convDispOp.solveTimeDerivativeSystem(SimulationTime{t, 0u}, resSlice);

	// Note that we have solved with the *positive* residual as right hand side
	// instead of the *negative* one. Fortunately, we are dealing with linear systems,
	// which means that we can just negate the solution.
	double* const yDotSlice = vecStateYdot + idxr.offsetC();
	for (unsigned int i = 0; i < _disc.nCol * _disc.nChannel * _disc.nComp; ++i)
		yDotSlice[i] = -resSlice[i];
}

void MultiChannelTransportModel::initializeSensitivityStates(const std::vector<double*>& vecSensY) const
{
	Indexer idxr(_disc);
	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const stateYbulk = vecSensY[param] + idxr.offsetC();

		// Loop over axial cells
		for (unsigned int col = 0; col < _disc.nCol; ++col)
		{
			// Loop over radial cells
			for (unsigned int rad = 0; rad < _disc.nChannel; ++rad)
			{
				// Loop over components in cell
				for (unsigned comp = 0; comp < _disc.nComp; ++comp)
					stateYbulk[col * idxr.strideColAxialCell() + rad * idxr.strideChannelCell() + comp * idxr.strideColComp()] = _initC[comp + rad * _disc.nComp].getADValue(param);
			}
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
 *                 Once all @f$ c_i @f$, @f$ c_{p,i} @f$, and @f$ q_i^{(j)} @f$ have been computed, solve for the
 *                 fluxes @f$ j_{f,i} @f$. Let @f$ \mathcal{I}_a @f$ be the index set of algebraic equations, then, at this point, we have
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
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     diagonal blocks.</li>
 *          </ol>
 *     This function requires the parameter sensitivities to be computed beforehand and up-to-date Jacobians.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] simState Consistent state of the simulation (state vector and its time derivative)
 * @param [in,out] vecSensY Sensitivity subsystem state vectors
 * @param [in,out] vecSensYdot Time derivative state vectors of the sensitivity subsystems to be initialized
 * @param [in] adRes Pointer to residual vector of AD datatypes with parameter sensitivities
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
void MultiChannelTransportModel::consistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
	std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	const auto& cm = _reaction.conservedMoieties("liquid");
	linalg::DenseMatrix jacobianMatrix;
	if (cm.hasRapidEquilibrium())
		jacobianMatrix.resize(_disc.nComp, _disc.nComp);

	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const sensY = vecSensY[param];
		double* const sensYdot = vecSensYdot[param];

		// Copy parameter derivative dF / dp from AD and negate it
		for (unsigned int i = _disc.nComp * _disc.nChannel; i < numDofs(); ++i)
			sensYdot[i] = -adRes[i].getADValue(param);

		// Step 1: Solve algebraic equations

		// Project the bulk sensitivities onto the linearized rapid-equilibrium reactions: keep the conserved moieties L s
		// of each block and solve dg / dc * s = -dg / dp
		if (cm.hasRapidEquilibrium())
		{
			const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
			const unsigned int nMoieties = cm.numMoieties();
			const unsigned int nEq = cm.numEquilibriumReactions();

			LinearBufferAllocator tlmAlloc = threadLocalMem.get();
			BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(_disc.nComp);
			BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(_disc.nComp);
			double* const rhs = static_cast<double*>(rhsBuffer);
			double* const scaleFactors = static_cast<double*>(scaleBuffer);

			for (unsigned int colCell = 0; colCell < _disc.nCol * _disc.nChannel; ++colCell)
			{
				const unsigned int offset = idxr.offsetC() + colCell * idxr.strideChannelCell();
				const unsigned int axialCell = colCell / _disc.nChannel;
				const unsigned int channelCell = colCell % _disc.nChannel;
				const double z = (0.5 + static_cast<double>(axialCell)) / static_cast<double>(_disc.nCol);
				const ColumnPosition colPos{z, static_cast<double>(channelCell), 0.0};

				// Upper part: conserved moieties, lower part: linearized equilibrium equations
				jacobianMatrix.setAll(0.0);
				for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
				{
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						jacobianMatrix.native(moiety, comp) = L(moiety, comp);
				}

				unsigned int eqIdx = 0;
				for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
				{
					if (reaction)
						reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp, simState.vecStateY + offset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
				}
				cadet_assert(eqIdx == nEq);

				// The equilibrium rows of the (transformed) residual hold dg / dp
				cm.applyToVector(rhs, sensY + offset, _disc.nComp);
				for (unsigned int eq = 0; eq < nEq; ++eq)
					rhs[nMoieties + eq] = -adRes[offset + nMoieties + eq].getADValue(param);

				jacobianMatrix.rowScaleFactors(scaleFactors);
				jacobianMatrix.scaleRows(scaleFactors);
				if (!jacobianMatrix.factorize() || !jacobianMatrix.solve(scaleFactors, rhs))
					LOG(Error) << "Consistent liquid equilibrium sensitivity initialization failed at bulk cell " << colCell;

				std::copy_n(rhs, _disc.nComp, sensY + offset);
			}
		}

		// Step 2: Compute the correct time derivative of the state vector

		// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

		// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in sensYdot
		multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, sensYdot);

		// Note that we have correctly negated the right hand side

		// Handle bulk block
		_convDispOp.solveTimeDerivativeSystem(simTime, sensYdot + idxr.offsetC());
		solveBulkTimeDerivativeSystem(simTime, simState.vecStateY, sensYdot, threadLocalMem);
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
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 Only solve for the fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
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
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     bulk block and the unchanged particle block time derivative vectors.</li>
 *          </ol>
 *     This function requires the parameter sensitivities to be computed beforehand and up-to-date Jacobians.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] simState Consistent state of the simulation (state vector and its time derivative)
 * @param [in,out] vecSensY Sensitivity subsystem state vectors
 * @param [in,out] vecSensYdot Time derivative state vectors of the sensitivity subsystems to be initialized
 * @param [in] adRes Pointer to residual vector of AD datatypes with parameter sensitivities
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
void MultiChannelTransportModel::leanConsistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
	std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("MultiChannelTransportModel lean consistent sensitivity initialization: reactions in rapid equilibrium are not supported yet");

	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const sensY = vecSensY[param];
		double* const sensYdot = vecSensYdot[param];

		// Copy parameter derivative from AD to tempState and negate it
		// We need to use _tempState in order to keep sensYdot unchanged at this point
		for (unsigned int i = 0; i < numDofs(); ++i)
			_tempState[i] = -adRes[i].getADValue(param);

		// Step 2: Compute the correct time derivative of the state vector

		// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

		// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in _tempState
		multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, _tempState);

		// Copy relevant parts to sensYdot for use as right hand sides
		std::copy(_tempState + idxr.offsetC(), _tempState + numDofs(), sensYdot + idxr.offsetC());

		// Handle bulk block
		_convDispOp.solveTimeDerivativeSystem(simTime, sensYdot + idxr.offsetC());
	}
}

}  // namespace model

}  // namespace cadet
