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
 * Defines a non-owning view of a Jacobian that is stored either sparsely or as a band matrix
 */

#ifndef LIBCADET_JACOBIANMATRIXVIEW_HPP_
#define LIBCADET_JACOBIANMATRIXVIEW_HPP_

#include <Eigen/Sparse>

#include <algorithm>

#include "linalg/BandMatrix.hpp"
#include "cadet/cadetCompilerInfo.hpp"
#include "common/CompilerSpecific.hpp"

namespace cadet
{

namespace linalg
{

/**
 * @brief Non-owning view of a Jacobian in either sparse or band storage
 * @details Which storage a unit operation assembles its Jacobian in follows from the linear solver
 *          it was configured with, while the code that writes the entries is the same either way.
 *          This view carries the storage so that an interface does not have to name it, and it
 *          converts implicitly from both, so that a caller passes its matrix as it always did.
 *
 *          The entries themselves are reached through BandedEigenSparseRowIterator, which resolves
 *          the storage once per row rather than once per entry.
 */
class JacobianMatrixView
{
public:
	typedef Eigen::SparseMatrix<double, Eigen::RowMajor> SparseMatrix;

	JacobianMatrixView() CADET_NOEXCEPT : _sparse(nullptr), _band(nullptr) { }
	JacobianMatrixView(SparseMatrix& mat) CADET_NOEXCEPT : _sparse(&mat), _band(nullptr) { }
	JacobianMatrixView(BandMatrix& mat) CADET_NOEXCEPT : _sparse(nullptr), _band(&mat) { }

	inline bool isBanded() const CADET_NOEXCEPT { return _band; }
	inline bool valid() const CADET_NOEXCEPT { return _sparse || _band; }

	inline SparseMatrix* sparse() const CADET_NOEXCEPT { return _sparse; }
	inline BandMatrix* band() const CADET_NOEXCEPT { return _band; }

	inline int rows() const CADET_NOEXCEPT { return _band ? _band->rows() : static_cast<int>(_sparse->rows()); }
	inline int cols() const CADET_NOEXCEPT { return _band ? _band->rows() : static_cast<int>(_sparse->cols()); }

	/**
	 * @brief Accesses the entry at the given position
	 * @details A sparse matrix inserts the entry if its pattern does not hold it yet, which breaks
	 *          the compressed storage. A band matrix holds every position inside its bandwidth.
	 */
	inline double& coeffRef(int row, int col)
	{
		if (_band)
			return (*_band)(row, col - row);

		return _sparse->coeffRef(row, col);
	}

	/**
	 * @brief Reads the entry at the given position without inserting it
	 */
	inline double coeff(int row, int col) const
	{
		if (_band)
		{
			const int diagonal = col - row;
			if ((diagonal < -_band->lowerBandwidth()) || (diagonal > _band->upperBandwidth()))
				return 0.0;

			return (*_band)(row, diagonal);
		}

		return _sparse->coeff(row, col);
	}

	/**
	 * @brief Visits the entries of a row whose column lies in [@p firstColumn, @p lastColumn)
	 * @details @p f is called with the column index and a reference to the value, so that a caller
	 *          reads and overwrites a row without naming the storage. Band storage holds every
	 *          position inside its bandwidth, so an entry it visits may be zero where a sparsity
	 *          pattern would have left the column out altogether.
	 */
	template <typename Func>
	inline void visitRow(int row, Eigen::Index firstColumn, Eigen::Index lastColumn, Func&& f)
	{
		if (_band)
		{
			double* const values = _band->rowPtr(row);
			const Eigen::Index bandBegin = static_cast<Eigen::Index>(row) - _band->lowerBandwidth();
			const Eigen::Index begin = std::max(firstColumn, std::max<Eigen::Index>(bandBegin, 0));
			const Eigen::Index end = std::min(lastColumn, std::min<Eigen::Index>(bandBegin + _band->stride(), cols()));

			for (Eigen::Index col = begin; col < end; ++col)
				f(col, values[col - bandBegin]);

			return;
		}

		for (SparseMatrix::InnerIterator it(*_sparse, row); it; ++it)
		{
			if ((it.col() >= firstColumn) && (it.col() < lastColumn))
				f(it.col(), it.valueRef());
		}
	}

	/**
	 * @brief Determines whether the storage is still in its compressed form
	 * @details Band storage is dense within its bandwidth and never reallocates, so it answers the
	 *          question a sparse matrix answers after an assembly that may have inserted entries.
	 */
	inline bool isCompressed() const { return _band ? true : _sparse->isCompressed(); }

	/**
	 * @brief Sets every entry to zero
	 */
	inline void setZero()
	{
		if (_band)
			_band->setAll(0.0);
		else
			_sparse->coeffs().setZero();
	}

protected:

	SparseMatrix* _sparse; //!< Sparse storage, or @c nullptr for band storage
	BandMatrix* _band; //!< Band storage, or @c nullptr for sparse storage
};

} // namespace linalg

} // namespace cadet

#endif  // LIBCADET_JACOBIANMATRIXVIEW_HPP_
