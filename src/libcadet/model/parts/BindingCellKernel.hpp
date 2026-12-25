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
 * Implements the kernel of a particle cell with mobile and solid phase.
 */

#ifndef LIBCADET_BINDINGCELLKERNEL_HPP_
#define LIBCADET_BINDINGCELLKERNEL_HPP_

#include "AutoDiff.hpp"
#include "model/BindingModel.hpp"
#include "model/ReactionModel.hpp"
#include "model/reaction/ReactionSystem.hpp"
#include "SimulationTypes.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

namespace cadet
{

namespace model
{

namespace parts
{

namespace cell
{

	namespace
	{
		template <typename KernelParamsType>
		int bindingFlux(double t, unsigned int secIdx, const ColumnPosition& colPos, active const* y, active* res, const KernelParamsType& params, LinearBufferAllocator buffer, WithParamSensitivity)
		{
			return params.binding->flux(t, secIdx, colPos, y, y - params.nComp, res, buffer, WithParamSensitivity());
		}

		template <typename KernelParamsType>
		int bindingFlux(double t, unsigned int secIdx, const ColumnPosition& colPos, active const* y, active* res, const KernelParamsType& params, LinearBufferAllocator buffer, WithoutParamSensitivity)
		{
			return params.binding->flux(t, secIdx, colPos, y, y - params.nComp, res, buffer, WithoutParamSensitivity());
		}

		template <typename KernelParamsType>
		int bindingFlux(double t, unsigned int secIdx, const ColumnPosition& colPos, double const* y, active* res, const KernelParamsType& params, LinearBufferAllocator buffer, WithParamSensitivity)
		{
			return params.binding->flux(t, secIdx, colPos, y, y - params.nComp, res, buffer);
		}

		template <typename KernelParamsType>
		int bindingFlux(double t, unsigned int secIdx, const ColumnPosition& colPos, double const* y, double* res, const KernelParamsType& params, LinearBufferAllocator buffer, WithoutParamSensitivity)
		{
			return params.binding->flux(t, secIdx, colPos, y, y - params.nComp, res, buffer);
		}
	}

	struct CellParameters
	{
		unsigned int nComp;
		unsigned int const* nBound;
		unsigned int const* boundOffset;
		unsigned int nTotalBound;
		int const* qsReaction;
		const active& porosity;
		active const* poreAccessFactor;
		IBindingModel* binding;
		const ReactionSystem* reaction;
	};

	template <typename StateType, typename ResidualType, typename ParamType, typename KernelParamsType, typename RowIteratorType, bool wantJac, bool handleMobilePhaseDerivative, bool wantRes = true>
	int residualKernel(double t, unsigned int secIdx, const ColumnPosition& colPos, StateType const* y,
		double const* yDot, ResidualType* res, RowIteratorType jacBase, const KernelParamsType& params, LinearBufferAllocator buffer)
	{
		// Mobile phase
		if (handleMobilePhaseDerivative && wantRes)
			std::fill(res, res + params.nComp, 0.0);

		std::vector<ParamType> invBetaP(params.nComp);
		for (unsigned int comp = 0; comp < params.nComp; ++comp)
		{
			invBetaP[comp] = (1.0 - static_cast<ParamType>(params.porosity)) /
				(params.poreAccessFactor ? static_cast<ParamType>(params.poreAccessFactor[comp]) * static_cast<ParamType>(params.porosity) : static_cast<ParamType>(params.porosity));
		}

		// Add time derivatives
		if (yDot && wantRes)
		{
			for (unsigned int comp = 0; comp < params.nComp; ++comp, ++res, ++y)
			{
				// Ultimately, we need dc_{p,comp} / dt + 1 / beta_p * [ sum_i  dq_comp^i / dt ]
				// where the bound states in the brackets are the quasi-stationary states only.
				// Compute the sum in the brackets first, then divide by beta_p and add dc_p / dt

				// Sum dq_comp^1 / dt + dq_comp^2 / dt + ... + dq_comp^{N_comp} / dt
				double dqSum = 0.0;
				for (unsigned int i = 0; i < params.nBound[comp]; ++i)
				{
					// Index explanation:
					//   + nComp skip to solid phase
					//   + boundOffset[comp] jump to component (skips all bound states of previous components)
					//   + i go to current bound state
					dqSum += yDot[params.nComp + params.boundOffset[comp] + i];
				}

				// Divide by beta_p and add dcp_i / dt
				if (handleMobilePhaseDerivative)
					*res = (yDot[comp] + invBetaP[comp] * dqSum);
				else
					*res += invBetaP[comp] * dqSum;
			}
		}
		else
		{
			// Move pointers to solid phase
			if (wantRes)
				res += params.nComp;
			y += params.nComp;
		}

		// Solid phase

		// Binding
		int bindingStatus = 0;
		if (wantRes)
			bindingStatus = bindingFlux(t, secIdx, colPos, y, res, params, buffer, typename ParamSens<ParamType>::enabled());

		if (wantJac)
		{
			// static_cast should be sufficient here, but this statement is also analyzed when wantJac = false
			params.binding->analyticJacobian(t, secIdx, colPos, reinterpret_cast<double const*>(y), params.nComp, jacBase + params.nComp, buffer);
		}

		if (params.binding->hasDynamicReactions() && yDot && wantRes)
		{
			unsigned int idx = 0;
			for (unsigned int comp = 0; comp < params.nComp; ++comp)
			{
				for (unsigned int state = 0; state < params.nBound[comp]; ++state, ++idx)
				{
					// Skip quasi-stationary fluxes
					if (params.qsReaction[idx])
						continue;

					// Add time derivative to solid phase
					res[idx] += yDot[params.nComp + idx];
				}
			}
		}

		// Move pointers back to liquid phase
		if (wantRes)
			res -= params.nComp;
		y -= params.nComp;

		// dim for reactions
		const unsigned int numReacCrossPhase =
			(params.reaction)
			? params.reaction->getDynReactionVector("cross_phase").size()
			: 0;

		if (numReacCrossPhase > 0)
		{
			// Cross phase reaction
			for (unsigned int reac = 0; reac < numReacCrossPhase; ++reac)
			{
				if (!params.reaction->getDynReactionVector("cross_phase")[ reac])
					continue;

				if (wantRes)
				{
					BufferedArray<ResidualType> fluxSolid = buffer.template array<ResidualType>(params.nTotalBound);

					std::fill_n(static_cast<ResidualType*>(fluxSolid), params.nTotalBound, 0.0);
						params.reaction->getDynReactionVector("cross_phase")[reac]->residualCombinedAdd(t, secIdx, colPos, y, y + params.nComp, res, static_cast<ResidualType*>(fluxSolid), -1.0, buffer);

					unsigned int idx = 0;
					for (unsigned int comp = 0; comp < params.nComp; ++comp)
					{
						for (unsigned int bnd = 0; bnd < params.nBound[comp]; ++bnd, ++idx)
						{
							// Add reaction term to mobile phase
								res[static_cast<int>(comp)] += static_cast<typename DoubleActiveDemoter<ParamType, ResidualType>::type>(invBetaP[comp])* fluxSolid[idx];

							if (!params.qsReaction[idx])
							{
								// Add reaction term to solid phase
									res[idx + params.nComp] += fluxSolid[idx];
								}
							}
						}

					if (wantJac)
					{
						const int cellSize = static_cast<int>(params.nComp + params.nTotalBound);
						BufferedArray<double> fluxSolidJacobian = buffer.template array<double>(static_cast<std::size_t>(cellSize) * cellSize);
						linalg::DenseMatrixView dmv(static_cast<double*>(fluxSolidJacobian), nullptr, cellSize, cellSize);
						dmv.setAll(0.0);

						// static_cast should be sufficient here, but this statement is also analyzed when wantJac = false
							params.reaction->getDynReactionVector("cross_phase")[ reac]->analyticJacobianCombinedAdd(t, secIdx, colPos, reinterpret_cast<double const*>(y), reinterpret_cast<double const*>(y + params.nComp), -1.0, jacBase, dmv.row(params.nComp), buffer);

						unsigned int idx2 = 0;
						for (unsigned int comp = 0; comp < params.nComp; ++comp)
						{
							for (unsigned int bnd = 0; bnd < params.nBound[comp]; ++bnd, ++idx2)
							{
									// Add Jacobian row to mobile  	inline void addArray(double const* row, int startDiag, int length, double factor)
									(jacBase + comp).addArray(dmv.rowPtr(params.nComp + idx2), -static_cast<int>(comp), dmv.columns(), static_cast<double>(invBetaP[comp]));

								if (!params.qsReaction[idx2])
								{
									// Add Jacobian row to solid phase
									(jacBase + params.nComp + idx2).addArray(dmv.rowPtr(params.nComp + idx2), -static_cast<int>(params.nComp + idx2), dmv.columns(), 1.0);
								}
							}
						}
					}
				}
			}
		}
		const unsigned int numReacLiquid =
		(params.reaction)
		? params.reaction->getDynReactionVector("liquid").size()
		: 0;

		if (numReacLiquid > 0)
		{
			// Pore reactions
			for (unsigned int reac = 0; reac < numReacLiquid; ++reac)
			{
				if (!params.reaction->getDynReactionVector("liquid")[reac])
					continue;

				if (wantRes)
				{
					params.reaction->getDynReactionVector("liquid")[reac]->residualFluxAdd(t, secIdx, colPos, params.nComp, y, res, -1.0, buffer);

					if (wantJac)
					{
						params.reaction->getDynReactionVector("liquid")[reac]->analyticJacobianAdd(t, secIdx, colPos, params.nComp, reinterpret_cast<double const*>(y), -1.0, jacBase, buffer);
					}
				}
			}
		}

		const unsigned int numReacSolid =
		(params.reaction)
		? params.reaction->getDynReactionVector("solid").size()
		: 0;

		if(numReacSolid > 0)
		{
			// Solid reaction
			for (unsigned int reac = 0; reac < numReacSolid; ++reac)
			{
				if (!params.reaction->getDynReactionVector("solid")[reac])
					continue;

				if (wantRes)
				{

					BufferedArray<ResidualType> fluxSolid = buffer.template array<ResidualType>(params.nTotalBound);
					std::fill_n(static_cast<ResidualType*>(fluxSolid), params.nTotalBound, 0.0);
					params.reaction->getDynReactionVector("solid")[reac]->residualFluxAdd(t, secIdx, colPos, params.nTotalBound, y + params.nComp, static_cast<ResidualType*>(fluxSolid), -1.0, buffer);//todo params.strideBound[parType] 
					unsigned int idx = 0;
					for (unsigned int comp = 0; comp < params.nComp; ++comp)
					{
						for (unsigned int bnd = 0; bnd < params.nBound[comp]; ++bnd, ++idx)
						{
							res[static_cast<int>(comp)] += static_cast<typename DoubleActiveDemoter<ParamType, ResidualType>::type>(invBetaP[comp])* fluxSolid[idx];

							if (!params.qsReaction[idx])
							{
								// Add reaction term to solid phase
								res[idx + params.nComp] += fluxSolid[idx];
							}
						}
					}

					if (wantJac)
					{
						BufferedArray<double> fluxSolidJacobian = buffer.template array<double>(params.nTotalBound * (params.nTotalBound + params.nComp));
						linalg::DenseMatrixView dmv(static_cast<double*>(fluxSolidJacobian), nullptr, params.nTotalBound, params.nTotalBound + params.nComp);
						dmv.setAll(0.0);

					// static_cast should be sufficient here, but this statement is also analyzed when wantJac = false
						params.reaction->getDynReactionVector("solid")[reac]->analyticJacobianAdd(t, secIdx, colPos, params.nTotalBound, reinterpret_cast<double const*>(y + params.nComp), -1.0, dmv.row(0, params.nComp), buffer);

						unsigned int idx2 = 0;
						for (unsigned int comp = 0; comp < params.nComp; ++comp)
						{
							for (unsigned int bnd = 0; bnd < params.nBound[comp]; ++bnd, ++idx2)
							{
								(jacBase + comp).addArray(dmv.rowPtr(idx2), -static_cast<int>(comp), dmv.columns(), static_cast<double>(invBetaP[comp]));

								if (!params.qsReaction[idx2])
								{
									// Add Jacobian row to solid phase
									(jacBase + params.nComp + idx2).addArray(dmv.rowPtr(idx2), -static_cast<int>(params.nComp + idx2), dmv.columns(), 1.0);
								}
							}
						}
					}
				}
			}
		}

		return bindingStatus;
	}

	/**
		* @brief Executes multiplication of particle shell Jacobian wrt. to state variable
		* @details [long description]
		* @param [in] mobileSdot Vector @f$ s @f$ the Jacobian is multiplied with
		* @param [out] mobileRes Resulting vector @f$ \alpha Js @f$
		* @param [in] nComp Number of components
		* @param [in] nBoundPerComp Array with number of bound states for each component
		* @param [in] boundOffset Array with offset to bound states of each component
		* @param [in] nTotalBound Total number of bound states (of all components)
		* @param [in] qsReaction Array that indicates whether a reaction is quasi-stationary
		* @param [in] factor Factor @f$ \alpha @f$
		* @param [in] qsFactor Factor of the @f$ \mathrm{d}q / \mathrm{d}t @f$ terms added to the mobile phase (only for quasi-stationary bound states)
		* @param [in] poreAccessFactor Array with pore access factors, or @c nullptr if the phase has no pore
		*             accessibility. The @f$ \mathrm{d}q / \mathrm{d}t @f$ term of a component is divided by its
		*             factor, matching the @f$ \beta_p^{-1} @f$ of the residual.
		*/
	template <bool handleMobilePhaseDerivative>
	inline void multiplyWithDerivativeJacobianKernel(double const* const mobileSdot, double* const mobileRes, unsigned int nComp,
		unsigned int const* const nBoundPerComp, unsigned int const* const boundOffset, const unsigned int nTotalBound,
		int const* const qsReaction, double factor, double qsFactor, active const* const poreAccessFactor = nullptr)
	{
		// Mobile phase
		for (unsigned int comp = 0; comp < nComp; ++comp)
		{
			// Add derivative with respect to dc_p / dt to Jacobian
			if (handleMobilePhaseDerivative)
				mobileRes[comp] = factor * mobileSdot[comp];

			const double compQsFactor = poreAccessFactor
				? qsFactor / static_cast<double>(poreAccessFactor[comp])
				: qsFactor;

			// Add derivative with respect to quasi-stationary dq / dt to Jacobian
			for (unsigned int i = 0; i < nBoundPerComp[comp]; ++i)
			{
				// Index explanation:
				//   nComp -> skip mobile phase
				//   + boundOffset[comp] skip bound states of all previous components
				//   + i go to current bound state
				mobileRes[comp] += compQsFactor * mobileSdot[nComp + boundOffset[comp] + i];
			}
		}

		// Solid phase
		double const* const solidSdot = mobileSdot + nComp;
		double* const solidRet = mobileRes + nComp;

		for (unsigned int bnd = 0; bnd < nTotalBound; ++bnd)
		{
			// Add derivative with respect to dynamic states to Jacobian
			if (qsReaction[bnd])
				solidRet[bnd] = 0.0;
			else
				solidRet[bnd] = factor * solidSdot[bnd];
		}
	}

	/**
		* @brief Adds Jacobian @f$ \frac{\partial F}{\partial \dot{y}} @f$ to bead rows of system Jacobian
		* @details Actually adds @f$ \alpha \frac{\partial F}{\partial \dot{y}} @f$, which is useful
		*          for constructing the linear system in BDF time discretization.
		* @param [in,out] jac On entry, RowIterator of the particle block pointing to the beginning of a bead shell;
		*                     on exit, the iterator points to the end of the bead shell
		* @param [in] alpha Value of \f$ \alpha \f$ (arises from BDF time discretization)
		* @param [in] porosity Particle porosity
		* @param [in] nComp Number of components
		* @param [in] nBoundPerComp Array with number of bound states for each component
		* @param [in] poreAccessFactor Array with pore access factors
		* @param [in] nTotalBound Total number of bound states
		* @param [in] offsetBoundComp Array with offsets to bound states of each component
		* @param [in] qsReaction Array that indicates whether a reaction is quasi-stationary
		*/
	template <typename rowIter_t, bool handleMobilePhaseDerivative>
	void addTimeDerivativeToJacobianParticleShell(rowIter_t& jac, double alpha, double porosity, int nComp, unsigned int const* const nBoundPerComp,
		active const* const poreAccessFactor, const unsigned int nTotalBound, unsigned int const* const offsetBoundComp, int const* const qsReaction)
	{
		// Mobile phase
		for (int comp = 0; comp < nComp; ++comp, ++jac)
		{
			// Add derivative with respect to dc_p / dt to Jacobian
			if (handleMobilePhaseDerivative)
				jac[0] += alpha;

			const double invBetaP = (1.0 - porosity) / (static_cast<double>(poreAccessFactor[comp]) * porosity);

			// Add derivative with respect to dq / dt to Jacobian
			for (int i = 0; i < static_cast<int>(nBoundPerComp[comp]); ++i)
			{
				const int idxBoundState = offsetBoundComp[comp] + i;

				// Index explanation:
				//   -comp -> go back to beginning of liquid phase
				//   + nComp skip to solid phase
				//   + idxBoundState go to current bound state
				jac[nComp - comp + idxBoundState] += alpha * invBetaP;
			}
		}

		// Solid phase
		for (unsigned int bnd = 0; bnd < nTotalBound; ++bnd, ++jac)
		{
			// Add derivative with respect to dynamic states to Jacobian
			if (qsReaction[bnd])
				continue;

			// Add derivative with respect to dq / dt to Jacobian
			jac[0] += alpha;
		}
	}

	/**
	 * @brief Adds L * Jacobian @f$  L \frac{\partial F}{\partial \dot{y}} @f$ to the conserved moiety rows of a cell
	 * @details The cell holds the liquid states followed by the bound states. The untransformed liquid row of
	 *          component @c comp depends on its own time derivative with factor 1 and on each of its bound states
	 *          with factor @p boundFactor(comp). The first @p nMoieties liquid rows hold the conserved moieties,
	 *          the following algebraic equilibrium rows have no time derivative. Non quasi-stationary bound
	 *          states keep their own mass entry.
	 * @param [in,out] jac Row iterator pointing to the first liquid row of the cell, advanced past the cell
	 * @param [in] alpha Factor in front of @f$ \frac{\partial F}{\partial \dot{y}} @f$
	 * @param [in] nComp Number of components
	 * @param [in] nBoundPerComp Number of bound states of each component
	 * @param [in] offsetBoundComp Offset of the first bound state of each component in the solid phase
	 * @param [in] nTotalBound Total number of bound states
	 * @param [in] qsReaction Quasi-stationarity flag of each bound state
	 * @param [in] conservedMoieties Conserved moiety matrix @f$ L @f$
	 * @param [in] nMoieties Number of conserved moieties
	 * @param [in] boundFactor Callable @c double(int comp) returning the factor of the bound states of @c comp
	 */
	template <typename rowIter_t, typename matrix_t, typename BoundFactor>
	void addConservedMoietyTimeDerivativeToJacobianCell(rowIter_t& jac, double alpha, int nComp, unsigned int const* const nBoundPerComp,
		unsigned int const* const offsetBoundComp, const unsigned int nTotalBound, int const* const qsReaction, const matrix_t& conservedMoieties, unsigned int nMoieties, BoundFactor&& boundFactor)
	{
		for (unsigned int m = 0; m < nMoieties; ++m, ++jac)
		{
			for (int comp = 0; comp < nComp; ++comp)
			{
				// for comp without boundstate dF/ddoty = L
				const double factor = alpha * static_cast<double>(conservedMoieties(m, comp));
				jac[comp - static_cast<int>(m)] += factor;

				const double boundCompFactor = factor * boundFactor(comp);
				for (unsigned int i = 0; i < nBoundPerComp[comp]; ++i)
				{
					const int idxBoundState = static_cast<int>(offsetBoundComp[comp] + i);
					jac[nComp + idxBoundState - static_cast<int>(m)] += boundCompFactor;
				}
			}
		}

		// Skip algebraic equilibrium rows
		jac += nComp - static_cast<int>(nMoieties);

		// Solid-phase mass entries are not transformed
		for (unsigned int bnd = 0; bnd < nTotalBound; ++bnd, ++jac)
		{
			if (!qsReaction[bnd])
				jac[0] += alpha;
		}
	}

	// Adds L * Jacobian @f$  L \frac{\partial F}{\partial \dot{y}} @f$ to particle liquid rows of system Jacobian
	template <typename rowIter_t, typename matrix_t>
	void addConservedMoietyTimeDerivativeToJacobianParticleShell(rowIter_t& jac, double alpha, double porosity, int nComp,unsigned int const* const nBoundPerComp, active const* const poreAccessFactor, const unsigned int nTotalBound,
		unsigned int const* const offsetBoundComp, int const* const qsReaction, const matrix_t& conservedMoieties, unsigned int nMoieties)
	{
		addConservedMoietyTimeDerivativeToJacobianCell(jac, alpha, nComp, nBoundPerComp, offsetBoundComp, nTotalBound, qsReaction, conservedMoieties, nMoieties,
			[=](int comp) { return (1.0 - porosity) / (static_cast<double>(poreAccessFactor[comp]) * porosity); });
	}

} // namespace cell
} // namespace parts
} // namespace model
} // namespace cadet

#endif  // LIBCADET_BINDINGCELLKERNEL_HPP_
