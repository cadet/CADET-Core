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
 * Solves the rapid-equilibrium reactions of a liquid phase for consistent initialization.
 */

#ifndef LIBCADET_CONSERVEDMOIETYINITIALIZATION_HPP_
#define LIBCADET_CONSERVEDMOIETYINITIALIZATION_HPP_

#include "model/reaction/ConservedMoieties.hpp"
#include "model/ReactionModel.hpp"
#include "nonlin/Solver.hpp"
#include "linalg/DenseMatrix.hpp"
#include "linalg/Norms.hpp"
#include "Memory.hpp"
#include "SimulationTypes.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

namespace cadet
{

namespace model
{

/**
 * @brief Solves the rapid-equilibrium reactions of a liquid phase at one point
 * @details Replaces the concentrations @p c by the ones that keep their conserved moieties
 *          @f$ L c @f$ and satisfy the equilibrium equations. The upper rows of the nonlinear
 *          problem hold the conserved moieties, the lower rows the equilibrium equations.
 *
 *          The caller owns the loop over its points, so that it can report which point failed,
 *          and the Jacobian matrix, so that it is allocated once rather than once per point.
 *
 *          An iterate that is not finite is rejected, so that @p c is left untouched instead of
 *          carrying a NaN into the simulation.
 * @param [in] cm Conserved moieties of the liquid phase, which must hold rapid-equilibrium reactions
 * @param [in] reactions Reaction models of the liquid phase
 * @param [in] nonlinearSolver Solver for the nonlinear equilibrium problem
 * @param [in,out] jacobianMatrix Matrix of size @p nComp x @p nComp that the solver factorizes
 * @param [in] t Current time point
 * @param [in] secIdx Index of the current section
 * @param [in] colPos Position of the point the concentrations belong to
 * @param [in,out] c Liquid phase concentrations of the point, which are updated for consistency
 * @param [in] nComp Number of components
 * @param [in] errorTol Error tolerance for the equilibrium equations
 * @param [in] tlmAlloc Memory for the solve
 * @return @c true if the equilibrium was solved, otherwise @c false
 */
inline bool solveLiquidRapidEquilibrium(const ConservedMoieties& cm, const std::vector<IDynamicReactionModel*>& reactions,
	nonlin::Solver& nonlinearSolver, linalg::DenseMatrix& jacobianMatrix, double t, unsigned int secIdx,
	const ColumnPosition& colPos, double* const c, unsigned int nComp, double errorTol, LinearBufferAllocator tlmAlloc)
{
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();

	cadet_assert(nMoieties + nEq == nComp);

	BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(nComp);
	double* const solution = static_cast<double*>(solutionBuffer);
	std::copy_n(c, nComp, solution);

	BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(nMoieties);
	double* const conserved = static_cast<double*>(conservedBuffer);
	cm.applyToVector(conserved, c, nComp);

	BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(nonlinearSolver.workspaceSize(nComp));
	double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

	std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
	{
		mat.setAll(0.0);

		// Upper part: conserved moieties
		for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
		{
			for (unsigned int comp = 0; comp < nComp; ++comp)
				mat.native(moiety, comp) = L(moiety, comp);
		}

		// Lower part: equilibrium equations
		unsigned int eqIdx = 0;
		for (auto const* reaction : reactions)
		{
			if (!reaction)
				continue;

			reaction->analyticEquilibriumJacobian(t, secIdx, colPos, nComp, x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
		}

		return eqIdx == nEq;
	};

	std::function<bool(double const* const, double* const)> resFunc = [&](double const* const x, double* const r)
	{
		// Upper part: conserved moieties
		cm.applyToVector(r, x, nComp);
		for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
			r[moiety] -= conserved[moiety];

		// Lower part: equilibrium equations
		unsigned int eqIdx = 0;
		for (auto const* reaction : reactions)
		{
			if (!reaction)
				continue;

			reaction->residualEquilibriumFlux(t, secIdx, colPos, nComp, x, r + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
		}

		return eqIdx == nEq;
	};

	const bool success = nonlinearSolver.solve(resFunc, jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, nComp);

	const auto isFinite = [](double const value) { return std::isfinite(value); };

	// Composite solvers can report a failed intermediate method even if a
	// subsequent method has produced a valid final iterate.
	const bool validFinalIterate = std::all_of(solution, solution + nComp, isFinite)
		&& (success || (resFunc(solution, nonlinMem) && std::all_of(nonlinMem, nonlinMem + nComp, isFinite)
			&& (linalg::linfNorm(nonlinMem, nComp) <= errorTol)));

	if (validFinalIterate)
		std::copy_n(solution, nComp, c);

	return validFinalIterate;
}

} // namespace model

} // namespace cadet

#endif  // LIBCADET_CONSERVEDMOIETYINITIALIZATION_HPP_
