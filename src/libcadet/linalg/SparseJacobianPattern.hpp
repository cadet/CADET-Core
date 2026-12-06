// =============================================================================
//  CADET
//
//  Copyright © The CADET Authors
//            Please see the CONTRIBUTING.md file.
//
//  All rights reserved. This program and the accompanying materials
//  are made available under the terms of the GNU Public License v3.0 (or, at
//  your option, any later version) which accompanies this distribution, and
//  is available at http://www.gnu.org/licenses/gpl.html
// =============================================================================

/**
 * @file
 * Checks that an assembled Jacobian stayed inside the sparsity pattern it was given.
 */

#ifndef LIBCADET_SPARSEJACOBIANPATTERN_HPP_
#define LIBCADET_SPARSEJACOBIANPATTERN_HPP_

#include "cadet/Exceptions.hpp"

#include <Eigen/Sparse>

#include <string>

namespace cadet
{

namespace linalg
{

/**
 * @brief Checks that an assembled Jacobian stayed inside its sparsity pattern
 * @details Writing to a position that the pattern does not hold makes Eigen insert it, which
 *          leaves the matrix uncompressed. The assembly is then not only slower than it should
 *          be, since every such write reallocates: the pattern that the sparse solver analyzed no
 *          longer describes the matrix it factorizes, so the linear system is solved with a stale
 *          ordering and the Newton iteration converges badly or not at all.
 *
 *          A mismatch is a programming error, not a numerical condition, so it is reported by
 *          throwing rather than by a log message that the simulation continues past. The pattern
 *          only changes with the discretization and the flow direction, which makes one check per
 *          section enough; checking it per residual costs a test in the hot path and, when it does
 *          fail, buries the run in identical messages.
 *
 * @param [in] jac Assembled Jacobian
 * @param [in] what Name of the assembly that wrote the Jacobian
 * @param [in] unitOpIdx Index of the unit operation the Jacobian belongs to
 */
template<bool warnOnly>
inline void checkJacobianPattern(const Eigen::SparseMatrix<double, Eigen::RowMajor>& jac, const char* what, unsigned int unitOpIdx)
{
	if (jac.isCompressed())
		return;

	if (warnOnly)
		LOG(Error) << "Jacobian pattern did not fit the Jacobian assembly";
	else
	{
		throw IntegrationException("The " + std::string(what) + " of unit " + std::to_string(unitOpIdx)
			+ " wrote outside its sparsity pattern, which now holds " + std::to_string(jac.nonZeros())
			+ " entries. The pattern has to cover every entry the assembly writes, for either flow direction.");
	}
}

} // namespace linalg

} // namespace cadet

#endif  // LIBCADET_SPARSEJACOBIANPATTERN_HPP_
