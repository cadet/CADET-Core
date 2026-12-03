/**
 * @file
 * Defines RowIterator for Eigen lib compressed sparse matrix
 */

#ifndef LIBCADET_BANDEDEIGENSPARSEROWITERATOR_HPP_
#define LIBCADET_BANDEDEIGENSPARSEROWITERATOR_HPP_

#include <vector>
#include <ostream>
#include <algorithm>
#include <Eigen/Sparse>
#include <Eigen/Dense>

#include "SparseSolverInterface.hpp"
#include "linalg/JacobianMatrixView.hpp"
#include "cadet/cadetCompilerInfo.hpp"
#include "common/CompilerSpecific.hpp"

namespace cadet
{

namespace linalg
{


class BandedEigenSparseRowIterator
{
public:
	/**
	 * @brief Creates a ConstBandedSparseRowIterator pointing nowhere
	 */
	BandedEigenSparseRowIterator() : _matrix(), _values(nullptr), _colIdx(nullptr), _firstCol(0), _diagOffset(0), _row(-1), _numNonZero(0), _size(0) { }

	/**
	 * @brief Creates a BandedSparseRowIterator of the given matrix row
	 * @details The matrix may be stored sparsely or as a band matrix, see JacobianMatrixView. The
	 *          storage is resolved whenever the iterator changes row, so that the accessors below
	 *          reach the entries of either the same way.
	 * @param [in] mat Matrix
	 * @param [in] row Index of the row
	 */
	BandedEigenSparseRowIterator(JacobianMatrixView mat, int row)
		: _matrix(mat), _values(nullptr), _colIdx(nullptr), _firstCol(0), _diagOffset(0), _row(row),
		_numNonZero(0), _size(mat.rows())
	{
		// A row outside the matrix is admissible, see operator+=(). updateOnRowChange() gives it an
		// empty view instead of reading the outer index array out of bounds.
		updateOnRowChange();
	}

	~BandedEigenSparseRowIterator() CADET_NOEXCEPT { }

	// Default copy and assignment semantics
	BandedEigenSparseRowIterator(const BandedEigenSparseRowIterator& cpy) = default;
	BandedEigenSparseRowIterator& operator=(const BandedEigenSparseRowIterator& cpy) = default;

	BandedEigenSparseRowIterator(BandedEigenSparseRowIterator&& cpy) CADET_NOEXCEPT = default;
#ifdef COMPILER_SUPPORT_NOEXCEPT_DEFAULTED_MOVE
	BandedSparseRowIterator& operator=(BandedSparseRowIterator&& cpy) CADET_NOEXCEPT = default;
#else
	BandedEigenSparseRowIterator& operator=(BandedEigenSparseRowIterator&& cpy) = default;
#endif

	/**
	 * @brief Sets all matrix elements in the row to the given value
	 * @param [in] val Value all matrix elements in the row are set to
	 */
	inline void setAll(double val)
	{
		std::fill(_values, _values + _numNonZero, val);
	}

	/**
	 * @brief Copies a row of another iterator to the row of this iterator
	 * @details Assumes the same sparsity pattern of source and destination row.
	 * @param [in] it Iterator pointing to a row of a matrix
	 */
	template <typename OtherIterator_t>
	inline void copyRowFrom(const OtherIterator_t& it)
	{
		cadet_assert(_numNonZero == it.numNonZeros());
		std::copy(it.data(), it.data() + _numNonZero, _values);
	}

	/**
	* @brief Adds the given array to the current row
	* @details Performs the operation @f$ y = y + \alpha x @f$, where @f$ x @f$ may only be a
	*          subset of the current row the iterator points to. The start of the subset is
	*          given by @p startDiag. The subset has to fully fit into the matrix row.
	* @param [in] row Pointer to array @f$ x @f$ that is added to the given row @f$ y @f$
	* @param [in] startDiag Index of the diagonal at which the row is added
	* @param [in] length Length of the array
	* @param [in] factor Factor @f$ \alpha @f$
	*/
	inline void addArray(double const* row, int startDiag, int length, double factor)
	{
		// A run of consecutive columns that fits into the current row is added contiguously, which
		// is the shape of every band row, see holdsOffset().
		const int offset = startDiag + _diagOffset;
		if (cadet_likely(!_colIdx && (offset >= 0) && (offset + length <= _numNonZero)))
		{
			double* const dest = _values + offset;
			for (int i = 0; i < length; ++i)
				dest[i] += factor * row[i];

			return;
		}

		for (int i = 0; i < length; ++i)
		{
			if (double* const pos = find(_row + startDiag + i))
				*pos += factor * row[i];
		}
	}

	/**
	 * @brief Accesses an element in the current row where the main diagonal is centered (index @c 0)
	 * @details The @p diagonal determines the element in a row. A negative index indicates a lower diagonal,
	 *          while a positive index indicates an upper diagonal. If @p diagonal is @c 0, then the main
	 *          diagonal is retrieved.
	 *
	 * @param [in] diagonal Index of the diagonal
	 *
	 * @return Matrix element at the given position
	 */
	inline double& centered(int diagonal)
	{
		cadet_assert((_row + diagonal >= 0) && (_row + diagonal < _size));
		cadet_assert((_row >= 0) && (_row < _size));

		// The offset of the main diagonal is kept with the row, so that this neither reloads the
		// row index nor the first column.
		const int offset = diagonal + _diagOffset;
		if (cadet_likely(holdsOffset(offset, _row + diagonal)))
			return _values[offset];

		return outOfPattern(_row + diagonal);
	}

	inline double centered(int diagonal) const { return native(_row + diagonal); }

	/**
	 * @brief Accesses an element in the current row where the lowest diagonal is indexed by @c 0
	 * @param [in] col Index of the column
	 * @return Matrix element at the given position
	 */
	inline double& native(int col)
	{
		cadet_assert((col >= 0) && (col < _size));
		cadet_assert((_row >= 0) && (_row < _size));

		const int offset = col - _firstCol;
		if (cadet_likely(holdsOffset(offset, col)))
			return _values[offset];

		return outOfPattern(col);
	}

	inline double native(sparse_int_t col) const
	{
		cadet_assert((col >= 0) && (col < _size));

		if (double const* const pos = find(col))
			return *pos;

		// We don't have it
		return 0.0;
	}

	inline double& operator()(int diagonal) { return centered(diagonal); }
	inline double operator()(int diagonal) const { return centered(diagonal); }

	inline double& operator[](int diagonal) { return centered(diagonal); }
	inline double operator[](int diagonal) const { return centered(diagonal); }

	inline BandedEigenSparseRowIterator& operator++() CADET_NOEXCEPT
	{
		shiftRow(1);
		return *this;
	}

	inline BandedEigenSparseRowIterator& operator--() CADET_NOEXCEPT
	{
		shiftRow(-1);
		return *this;
	}

	inline BandedEigenSparseRowIterator& operator+=(int idx) CADET_NOEXCEPT
	{
		shiftRow(idx);
		return *this;
	}

	inline BandedEigenSparseRowIterator& operator-=(int idx) CADET_NOEXCEPT
	{
		shiftRow(-idx);
		return *this;
	}

	inline BandedEigenSparseRowIterator operator+(int op) const CADET_NOEXCEPT
	{
		BandedEigenSparseRowIterator it(*this);
		it.shiftRow(op);
		return it;
	}

	inline friend BandedEigenSparseRowIterator operator+(int op, const BandedEigenSparseRowIterator& it) CADET_NOEXCEPT
	{
		BandedEigenSparseRowIterator ret(it);
		ret.shiftRow(op);
		return ret;
	}

	inline BandedEigenSparseRowIterator operator-(int op) const CADET_NOEXCEPT
	{
		BandedEigenSparseRowIterator it(*this);
		it.shiftRow(-op);
		return it;
	}

	inline friend BandedEigenSparseRowIterator operator-(int op, const BandedEigenSparseRowIterator& it) CADET_NOEXCEPT
	{
		return BandedEigenSparseRowIterator(it._matrix, op - it.row());
	}

	/**
	 * @brief Returns the underlying matrix this iterator is pointing into
	 * @return Matrix this iterator is pointing into
	 */
	inline JacobianMatrixView matrix() const CADET_NOEXCEPT { return _matrix; }

	/**
	 * @brief Returns the index of the current row
	 * @return Index of the current row
	 */
	inline int row() const CADET_NOEXCEPT { return _row; }

	/**
	 * @brief Returns the number of non-zero entries in this row
	 * @return Number of non-zero entries in this row
	 */
	inline int numNonZeros() const { return _numNonZero; }

	/**
	 * @brief Returns an array of the matrix entries in this row
	 * @return Array with matrix entries in this row
	 */
	inline double* data() { return _values; }
	inline double const* data() const { return _values; }

protected:

	/**
	 * @brief Determines whether the given offset into the current row addresses the given column
	 * @details A row whose column indices are consecutive is addressed directly. Band storage is of
	 *          that shape by construction, and so are the band pattern of a transport row and the
	 *          single node a bound state couples to, so this resolves nearly every access of a
	 *          Jacobian assembly. Where the column indices are listed, the comparison validates the
	 *          guess. A row that holds no entries, which includes every row outside the matrix,
	 *          see updateOnRowChange(), rejects every offset.
	 * @param [in] offset Offset of the entry into the current row
	 * @param [in] col Index of the column the offset is expected to address
	 */
	inline bool holdsOffset(int offset, int col) const CADET_NOEXCEPT
	{
		return (static_cast<unsigned int>(offset) < static_cast<unsigned int>(_numNonZero)) && (!_colIdx || (_colIdx[offset] == col));
	}

	/**
	 * @brief Searches the listed column indices of the current row for the given column
	 * @param [in] col Index of the column
	 * @return Pointer to the entry, or @c nullptr where the row does not list that column
	 */
	inline double* search(int col) const
	{
		if (!_colIdx)
			return nullptr;

		// Binary search
		int left = 0;
		int right = _numNonZero - 1;
		while (left <= right)
		{
			const int mid = (left + right) / 2;
			if (_colIdx[mid] == col)
				return _values + mid;
			if (_colIdx[mid] < col)
				left = mid + 1;
			else
				right = mid - 1;
		}

		return nullptr;
	}

	/**
	 * @brief Locates the entry of the given column in the current row
	 * @param [in] col Index of the column
	 * @return Pointer to the entry, or @c nullptr where the row does not hold that column
	 */
	inline double* find(int col) const
	{
		const int offset = col - _firstCol;
		if (cadet_likely(holdsOffset(offset, col)))
			return _values + offset;

		return search(col);
	}

	/**
	 * @brief Resolves an access that the consecutive guess did not answer
	 * @details An iterator may be moved outside the matrix on purpose and moved back, see
	 *          operator+=(). Such a row holds no entries, so a write arrives here and is discarded
	 *          rather than inserted at an invalid position, which coeffRef() below would do out of
	 *          bounds.
	 * @param [in] col Index of the column
	 * @return Reference to the entry, or to the sink where the row does not hold that column
	 */
	double& outOfPattern(int col)
	{
		if (double* const pos = search(col))
			return *pos;

		// Band storage holds every position inside its bandwidth, so only a sparsity pattern can be
		// missing the column. It is inserted, which leaves the compressed storage behind.
		if (_colIdx)
		{
			_matrix.coeffRef(_row, col) = 0.0;
			updateOnRowChange();

			if (double* const pos = find(col))
				return *pos;
		}

		// We don't have it
		double& sink = dummy();
		sink = 0.0;
		return sink;
	}

	/**
	 * @brief Returns the sink an access outside the sparsity pattern is written to
	 * @details Shared per thread rather than held by the iterator, so that the iterator carries no
	 *          mutable state of its own and stays cheap to copy into the kernels taking it by value.
	 */
	static double& dummy() CADET_NOEXCEPT
	{
		static thread_local double sink = 0.0;
		return sink;
	}

	/**
	 * @brief Moves the iterator by the given number of rows
	 * @details Band storage lays the rows out contiguously with a constant stride, and the column
	 *          indices of a band row are consecutive, so a row change is pointer arithmetic that
	 *          leaves the offset of the main diagonal untouched. Any other row is resolved, see
	 *          updateOnRowChange().
	 * @param [in] op Number of rows to move by
	 */
	inline void shiftRow(int op) CADET_NOEXCEPT
	{
		if (cadet_likely((_numNonZero > 0) && !_colIdx))
		{
			const int newRow = _row + op;
			if (cadet_likely((newRow >= 0) && (newRow < _size)))
			{
				_values += op * _numNonZero;
				_firstCol += op;
				_row = newRow;
				return;
			}
		}

		_row += op;
		updateOnRowChange();
	}

	inline void updateOnRowChange()
	{
		// A row outside the matrix holds no entries. The iterator still tracks its index, so that it
		// can be moved back into the matrix, see operator+=().
		if ((_row < 0) || (_row >= _size))
		{
			_values = nullptr;
			_colIdx = nullptr;
			_firstCol = 0;
			_diagOffset = _row;
			_numNonZero = 0;
			return;
		}

		if (BandMatrix* const band = _matrix.band())
		{
			// A band row is a contiguous run of entries whose columns start at the lowest diagonal.
			// Leaving _colIdx empty marks that shape, which native() then addresses directly.
			_values = band->rowPtr(_row);
			_colIdx = nullptr;
			_firstCol = _row - band->lowerBandwidth();
			_diagOffset = band->lowerBandwidth();
			_numNonZero = band->stride();
			return;
		}

		JacobianMatrixView::SparseMatrix& mat = *_matrix.sparse();
		_values = valuesOfRow(mat, _row);
		_colIdx = columnIndicesOfRow(mat, _row);
		_numNonZero = getInnerNumberOfNonZeros(mat, _row);
		_firstCol = (_numNonZero > 0) ? _colIdx[0] : 0;
		_diagOffset = _row - _firstCol;
	}

	inline double* valuesOfRow(Eigen::SparseMatrix<double, 0x1>& mat, int row) {
		return mat.valuePtr() + mat.outerIndexPtr()[row];
	}

	inline const int* columnIndicesOfRow(Eigen::SparseMatrix<double, 0x1>& mat, int row) {
		return mat.innerIndexPtr() + mat.outerIndexPtr()[row];
	}

	inline int getInnerNumberOfNonZeros(Eigen::SparseMatrix<double, 0x1>& mat, int row) {
		return mat.outerIndexPtr()[row + 1] - mat.outerIndexPtr()[row];
	}

	JacobianMatrixView _matrix; //<! Sparse or band storage of the matrix (should be square)
	double* _values; //<! values of current row
	int const* _colIdx; //<! column indices of entries in current row, empty where they are consecutive
	int _firstCol; //<! column index of the first entry in current row
	int _diagOffset; //<! offset of the main diagonal into the current row, i.e. _row - _firstCol
	int _row; //<! index of current row
	int _numNonZero; //<! number of non-zeros in current row
	int _size; //<! size (number of rows) of matrix
};

} // namespace linalg

} // namespace cadet

#endif  // LIBCADET_BANDEDEIGENSPARSEROWITERATOR_HPP_