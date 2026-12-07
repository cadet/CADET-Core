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

#include "model/ColumnModel1D.hpp"
#include "cadet/Exceptions.hpp"
#include "model/BindingModel.hpp"
#include "model/parts/BindingCellKernel.hpp"
#include "AdUtils.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include "ParallelSupport.hpp"

#ifdef CADET_PARALLELIZE
	#include <tbb/parallel_for.h>
	#include <tbb/flow_graph.h>

	typedef tbb::flow::continue_node< tbb::flow::continue_msg > node_t;
	typedef const tbb::flow::continue_msg & msg_t;
#endif

namespace cadet
{

namespace model
{

/**
 * @brief Computes the solution of the linear system involving the system Jacobian
 * @details The system \f[ \left( \frac{\partial F}{\partial y} + \alpha \frac{\partial F}{\partial \dot{y}} \right) x = b \f]
 *          has to be solved. The right hand side \f$ b \f$ is given by @p rhs, the Jacobians are evaluated at the
 *          point \f$(y, \dot{y})\f$ given by @p y and @p yDot. The residual @p res at this point, \f$ F(t, y, \dot{y}) \f$,
 *          may help with this. Error weights (see IDAS guide) are given in @p weight. The solution is returned in @p rhs.
 *
 *          The full Jacobian @f$ J = \left( \frac{\partial F}{\partial y} + \alpha \frac{\partial F}{\partial \dot{y}} \right) @f$ is given by
 *          @f[ \begin{align}
				J =
				\left[\begin{array}{c|ccc|c}
					 J_0 & & & & J_{0,f} \\
					\hline
					 & J_1 & & & J_{1,f} \\
					 & & \ddots & & \vdots \\
					 & & & J_{N_z} & J_{N_z,f} \\
					\hline
					 J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & J_f
				\end{array}\right].
			\end{align} @f]
 *          By decomposing the Jacobian @f$ J @f$ into @f$ J = LU @f$, we get
 *          @f[ \begin{align}
				L &= \left[\begin{array}{c|ccc|c}
					  J_0     &         &        &           &   \\
					\hline
							  & J_1     &        &           &   \\
							  &         & \ddots &           &   \\
							  &         &        & J_{N_z}   &   \\
					\hline
					  J_{f,0} & J_{f,1} & \dots & J_{f,N_z} & I
				\end{array}\right], \\
				U &= \left[\begin{array}{c|ccc|c}
					  I &   &        &   & J_0^{-1} \, J_{0,f}       \\
					\hline
						& I &        &   & J_1^{-1} \, J_{1,f}       \\
						&   & \ddots &   & \vdots                    \\
						&   &        & I & J_{N_z}^{-1} \, J_{N_z,f} \\
					\hline
						&   &        &   & S
				\end{array}\right].
			\end{align} @f]
 *          Here, the Schur-complement @f$ S @f$ is given by
 *          @f[ \begin{align}
				S = J_f - J_{f,0} \, J_0^{-1} \, J_{0,f} - \sum_{p=1}^{N_z}{J_{f,p} \, J_p^{-1} \, J_{p,f}}.
			\end{align} @f]
 *          Note that @f$ J_f = I @f$ is the identity matrix and that the off-diagonal blocks @f$ J_{i,f} @f$
 *          and @f$ J_{f,i} @f$ for @f$ i = 0, \dots, N_{z} @f$ are sparse.
 *
 *          Exploiting the decomposition, the solution procedure @f$ x = J^{-1}b = \left( LU \right)^{-1}b = U^{-1} L^{-1} b @f$
 *          works as follows:
 *              -# Factorize the diagonal blocks @f$ J_0, \dots, J_{N_z} @f$
 *              -# Solve @f$ y = L^{-1} b @f$ by forward substitution. This is accomplished by first solving the diagonal
 *                 blocks independently, that is,
 *                 @f[ y_i = J_{i}^{-1} b_i. @f]
 *                 Then, calculate the flux-part @f$ y_f @f$ by substituting in the already calculated solutions @f$ y_i @f$:
 *                 @f[ y_f = b_f - \sum_{i=0}^{N_z} J_{f,i} y_i. @f]
 *              -# Solve the Schur-complement @f$ S x_f = y_f @f$ using an iterative method that only requires
 *                 matrix-vector products. The already inverted diagonal blocks @f$ J_i^{-1} @f$ come in handy here.
 *              -# Solve the rest of the @f$ U x = y @f$ system by backward substitution. To be more precise, compute
 *                 @f[ x_i = y_i - J_i^{-1} J_{i,f} y_f. @f]
 *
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
int ColumnModel1D<ConvDispOperator>::linearSolve(double t, double alpha, double outerTol, double* const rhs, double const* const weight,
	const ConstSimulationState& simState)
{
	BENCH_SCOPE(_timerLinearSolve);

	Indexer idxr(_disc);

	Eigen::Map<VectorXd> r(rhs, numDofs()); // map rhs to Eigen object

	// ==== Step 1: Factorize diagonal Jacobian blocks

	// Factorize partial Jacobians only if required

	if (_factorizeJacobian)
	{

		// Assemble and factorize discretized bulk Jacobian
		assembleDiscretizedGlobalJacobian(alpha, idxr);

		if (_blockSolver)
		{
			if (cadet_unlikely(!blockFactorize(idxr)))
			{
				LOG(Error) << "Factorize() failed";
				return 1;
			}
		}
		else
		{
			_linearSolver->factorize(_globalJacDisc, idxr.offsetC(), numPureDofs());

			if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
			{
				LOG(Error) << "Factorize() failed";
				return 1;
			}
		}

		// Do not factorize again at next call without changed Jacobians
		_factorizeJacobian = false;
	}

	// ==== Step 1.5: Solve J c_uo = b_uo - A * c_in = b_uo - A*b_in

	// Handle inlet DOFs:
	// Inlet at z = 0 for forward flow, at z = L for backward flow. The inlet block ends at the last
	// discrete point under backward flow; how many points it covers depends on the transport
	// operator, see ColumnModel1D::multiplyWithJacobian().
	const unsigned int offInlet = _convDispOp.forwardFlow() ? 0u : (_disc.nPoints - static_cast<unsigned int>(_jacInlet.rows())) * idxr.strideColNode();

	const auto& cm = _reaction.conservedMoieties("liquid");
	if (cm.hasRapidEquilibrium())
	{
		const auto& L = cm.conservedMoietyMatrix();
        for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
        {
            double inletValue = 0.0;
            for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
                inletValue += L(moiety, comp) * r[comp];

            for (int node = 0; node < static_cast<int>(_jacInlet.rows()); ++node)
            {
                r[idxr.offsetC() + offInlet + moiety * idxr.strideColComp() + node * idxr.strideColNode()] -= _jacInlet(node, 0) * inletValue;
            }
        }

	}
	else
	{
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
		{
			for (int node = 0; node < static_cast<int>(_jacInlet.rows()); ++node)
			{
				r[idxr.offsetC() + offInlet + comp * idxr.strideColComp() + node * idxr.strideColNode()] -= _jacInlet(node, 0) * r[comp];
			}
		}
	}

	// ==== Step 2: Solve system of pure DOFs
	// The result is stored in rhs (in-place solution)

	if (_blockSolver)
	{
		if (cadet_unlikely(!blockSolve(r.data() + idxr.offsetC(), idxr)))
		{
			LOG(Error) << "Solve() failed";
			return 1;
		}
	}
	else
	{
		_linearSolver->solve(r.data() + idxr.offsetC(), numPureDofs());

		if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
		{
			LOG(Error) << "Solve() failed";
			return 1;
		}
	}

	// The full solution is now stored in rhs
	return 0;
}

/**
 * @brief Measures the bulk degrees of freedom each particle block couples to
 * @details Film transfer enters the bulk equation through the inverse mass matrix of the
 *          discretization. Where that is diagonal the coupling stays at the node the particle sits
 *          at, but a variable coefficient leaves a full elemental mass matrix, which spreads it
 *          over every node of the element. The range is therefore taken from the sparsity pattern
 *          instead of assumed, in both directions, since the two couplings are transposes of one
 *          another only in structure, not necessarily in extent. Requires _blkOwner, so it runs
 *          after the block ownership is known.
 * @param [in] idxr Indexer
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::updateBlockFootprints(const Indexer& idxr)
{
	const int nPureDofs = static_cast<int>(numPureDofs());
	const int nBlocks = static_cast<int>(_blkBegin.size());

	std::vector<int> lo(nBlocks, std::numeric_limits<int>::max());
	std::vector<int> hi(nBlocks, std::numeric_limits<int>::min());

	for (int row = 0; row < nPureDofs; ++row)
	{
		const int rowBlk = _blkOwner[row];

		for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJac, row + idxr.offsetC()); it; ++it)
		{
			const int col = static_cast<int>(it.col()) - idxr.offsetC();
			if ((col < 0) || (col >= nPureDofs))
				continue;

			const int colBlk = _blkOwner[col];

			// A bulk row reaching into a block, or a block row reaching into the bulk
			if ((rowBlk < 0) && (colBlk >= 0))
			{
				lo[colBlk] = std::min(lo[colBlk], row);
				hi[colBlk] = std::max(hi[colBlk], row);
			}
			else if ((rowBlk >= 0) && (colBlk < 0))
			{
				lo[rowBlk] = std::min(lo[rowBlk], col);
				hi[rowBlk] = std::max(hi[rowBlk], col);
			}
		}
	}

	_blkBulkBegin.assign(nBlocks, 0);
	_blkBulkSize.assign(nBlocks, 0);

	for (int blk = 0; blk < nBlocks; ++blk)
	{
		if (lo[blk] > hi[blk])
		{
			// A block without film transfer is eliminated on its own and leaves the bulk untouched
			_blkBulkBegin[blk] = _blkNode[blk] * idxr.strideColNode();
			continue;
		}

		_blkBulkBegin[blk] = lo[blk];
		_blkBulkSize[blk] = hi[blk] - lo[blk] + 1;

		// The footprint indexes the bulk right hand side directly in blockSolve(), so a block
		// reaching past the bulk block would be written outside of it
		if (hi[blk] >= static_cast<int>(_disc.nPoints) * idxr.strideColNode())
			throw InvalidParameterException("Particle block " + std::to_string(blk) + " couples to degrees of freedom outside the bulk block");
	}
}

/**
 * @brief Measures the lower and upper bandwidth of the bulk block in the current sparsity pattern
 * @details The reconstruction stencil mirrors with the flow direction, which swaps the two bandwidths
 *          of the bulk block. Since the band factorization costs @f$ n l (l + u) @f$, the partition
 *          follows the pattern that is about to be factorized instead of covering both cases with the
 *          wider bandwidth on either side. Requires _blkOwner, so it runs after setupBlockSolver().
 * @param [in] idxr Indexer
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::updateBulkBandwidths(const Indexer& idxr)
{
	const int nPureDofs = static_cast<int>(numPureDofs());

	_bulkLowerBandwidth = 0;
	_bulkUpperBandwidth = 0;

	for (int row = 0; row < nPureDofs; ++row)
	{
		if (_blkOwner[row] >= 0)
			continue;

		for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJac, row + idxr.offsetC()); it; ++it)
		{
			const int col = static_cast<int>(it.col()) - idxr.offsetC();
			if ((col < 0) || (col >= nPureDofs) || (_blkOwner[col] >= 0))
				continue;

			_bulkLowerBandwidth = std::max(_bulkLowerBandwidth, row - col);
			_bulkUpperBandwidth = std::max(_bulkUpperBandwidth, col - row);
		}
	}

	// Eliminating a block fills its whole footprint, which the band has to hold even where the
	// bulk pattern itself is narrower, see updateBlockFootprints()
	int fill = 0;
	for (int size : _blkBulkSize)
		fill = std::max(fill, size - 1);

	_bulkLowerBandwidth = std::max(_bulkLowerBandwidth, fill);
	_bulkUpperBandwidth = std::max(_bulkUpperBandwidth, fill);
}

/**
 * @brief Prepares the block elimination of the particle states
 * @details Determines which pure DOF belongs to which particle block and how wide the bulk and
 *          particle blocks are, and allocates the matrices the elimination works on. Called once
 *          the discretization is known, since none of this changes during a simulation.
 * @param [in] idxr Indexer
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::setupBlockSolver(const Indexer& idxr)
{
	const int nPureDofs = static_cast<int>(numPureDofs());
	const int nBulk = static_cast<int>(_disc.nPoints) * idxr.strideColNode();

	_blkBegin.clear();
	_blkSize.clear();
	_blkNode.clear();
	_blkNodeStride.clear();

	for (unsigned int type = 0; type < _disc.nParType; ++type)
	{
		for (unsigned int node = 0; node < _disc.nPoints; ++node)
		{
			_blkBegin.push_back(idxr.offsetCp(ParticleTypeIndex{type}, ParticleIndex{node}) - idxr.offsetC());
			_blkSize.push_back(idxr.strideParBlock(type));
			_blkNode.push_back(static_cast<int>(node));
			_blkNodeStride.push_back(idxr.strideParNode(type));
		}
	}

	const int nBlocks = static_cast<int>(_blkBegin.size());

	_blkOwner.assign(nPureDofs, -1);
	for (int blk = 0; blk < nBlocks; ++blk)
	{
		for (int i = 0; i < _blkSize[blk]; ++i)
			_blkOwner[_blkBegin[blk] + i] = blk;
	}

	// The bandwidths follow from the sparsity pattern. A particle block keeps its own bandwidth, since
	// particle types may differ in resolution and binding and the factorization cost grows quadratically
	// in the bandwidth. Only the bulk block changes during a simulation, see updateBulkBandwidths().
	_parBandwidth.assign(nBlocks, 0);
	int maxBlockSize = 0;

	for (int row = 0; row < nPureDofs; ++row)
	{
		const int rowBlk = _blkOwner[row];
		if (rowBlk < 0)
			continue;

		for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJac, row + idxr.offsetC()); it; ++it)
		{
			const int col = static_cast<int>(it.col()) - idxr.offsetC();
			if ((col < 0) || (col >= nPureDofs))
				continue;

			if (_blkOwner[col] == rowBlk)
				_parBandwidth[rowBlk] = std::max(_parBandwidth[rowBlk], std::abs(col - row));
		}
	}

	for (int blk = 0; blk < nBlocks; ++blk)
		maxBlockSize = std::max(maxBlockSize, _blkSize[blk]);

	// Reserve the wider of the two bandwidths on both sides so that the partition can be switched
	// when the flow reverses, then take the partition of the pattern that is in place now
	updateBlockFootprints(idxr);
	updateBulkBandwidths(idxr);
	_bulkBandwidth = std::max(_bulkLowerBandwidth, _bulkUpperBandwidth);
	_schurBulk.resize(nBulk, _bulkBandwidth, _bulkBandwidth);
	_schurBulk.repartition(_bulkLowerBandwidth, _bulkUpperBandwidth);

	_blkMethod.resize(nBlocks);
	_blkJac.resize(nBlocks);
	_blkJacDense.resize(nBlocks);
	_blkToBulk.resize(nBlocks);
	_bulkToBlk.resize(nBlocks);
	_blkSchurFactor.resize(nBlocks);

	_blkKeepStride.assign(nBlocks, 0);
	_blkLocalStride.assign(nBlocks, 0);
	_blkKeepIndex.assign(nBlocks, std::vector<int>());
	_blkLocalIndex.assign(nBlocks, std::vector<int>());
	_blkLocalJac.assign(nBlocks, std::vector<linalg::DenseMatrix>());
	_blkLocalToKeep.assign(nBlocks, Eigen::MatrixXd());
	_blkKeepToLocal.assign(nBlocks, Eigen::MatrixXd());

	const int nLiquid = idxr.strideParLiquid();

	for (int blk = 0; blk < nBlocks; ++blk)
	{
		const int size = _blkSize[blk];
		const int stride = _blkNodeStride[blk];
		const int nPoints = size / stride;
		const int begin = _blkBegin[blk];

		// A bound state without a spatial operator couples only within its own discrete point, so it
		// can be eliminated point by point before the block is factorized. Whether that holds depends
		// on surface diffusion and is visible in the sparsity pattern, which decides it per state.
		std::vector<int> keepIndex(stride, -1);
		std::vector<int> localIndex(stride, -1);
		std::vector<char> pointLocal(stride, 0);

		for (int pos = nLiquid; pos < stride; ++pos)
			pointLocal[pos] = 1;

		for (int i = 0; i < size; ++i)
		{
			const int rowPoint = i / stride;
			const int rowPos = i % stride;

			for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJac, begin + i + idxr.offsetC()); it; ++it)
			{
				const int col = static_cast<int>(it.col()) - idxr.offsetC();
				const int local = col - begin;

				if ((col < 0) || (col >= nPureDofs) || (_blkOwner[col] != blk))
				{
					// Reaching out of the block prevents a point local elimination of this row
					if (rowPos >= nLiquid)
						pointLocal[rowPos] = 0;

					continue;
				}

				if (local / stride == rowPoint)
					continue;

				if (rowPos >= nLiquid)
					pointLocal[rowPos] = 0;

				const int colPos = local % stride;
				if (colPos >= nLiquid)
					pointLocal[colPos] = 0;
			}
		}

		int keepStride = 0;
		int localStride = 0;
		for (int pos = 0; pos < stride; ++pos)
		{
			if (pointLocal[pos])
				localIndex[pos] = localStride++;
			else
				keepIndex[pos] = keepStride++;
		}

		// The elimination fills the point diagonal block of the kept DOFs, which lies inside the band
		// of the remaining system, so the reduced bandwidth follows from the pattern of the kept rows
		int keepBandwidth = std::max(keepStride - 1, 0);
		if (localStride > 0)
		{
			for (int i = 0; i < size; ++i)
			{
				const int rowPos = i % stride;
				if (keepIndex[rowPos] < 0)
					continue;

				const int redRow = (i / stride) * keepStride + keepIndex[rowPos];

				for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJac, begin + i + idxr.offsetC()); it; ++it)
				{
					const int col = static_cast<int>(it.col()) - idxr.offsetC();
					if ((col < 0) || (col >= nPureDofs) || (_blkOwner[col] != blk))
						continue;

					const int local = col - begin;
					const int colPos = local % stride;
					if (keepIndex[colPos] < 0)
						continue;

					const int redCol = (local / stride) * keepStride + keepIndex[colPos];
					keepBandwidth = std::max(keepBandwidth, std::abs(redCol - redRow));
				}
			}
		}

		// Estimated work of one factorization and one solve. A banded factorization takes about
		// 2 p b^2 and its solve 4 p b, a dense one 2/3 p^3 and its solve 2 p^2.
		auto bandedCost = [](double p, double b) { return 2.0 * p * b * b + 4.0 * p * b; };
		auto denseCost = [](double p) { return 2.0 / 3.0 * p * p * p + 2.0 * p * p; };

		const double plain = std::min(bandedCost(size, _parBandwidth[blk]), denseCost(size));

		double condensed = std::numeric_limits<double>::infinity();
		if (localStride > 0)
		{
			const double s = localStride;
			const double k = keepStride;
			const double reduced = std::min(bandedCost(nPoints * keepStride, keepBandwidth), denseCost(nPoints * keepStride));
			condensed = reduced + nPoints * (2.0 / 3.0 * s * s * s + 2.0 * s * s * k + 2.0 * k * k * s + 2.0 * s * s + 4.0 * k * s);
		}

		// The estimates count arithmetic only, while the condensation also splits one factorization
		// into one per discrete point and doubles the number of solves. That overhead is not worth
		// modelling, so the elimination has to promise a substantial gain rather than any gain at
		// all. A particle without spatial resolution lands here: its block has no band to shrink,
		// so eliminating its bound states only rearranges the same work.
		const bool useCondensation = (2.0 * condensed < plain);

		const int facSize = useCondensation ? nPoints * keepStride : size;
		const int facBandwidth = useCondensation ? keepBandwidth : _parBandwidth[blk];

		if (useCondensation)
		{
			_blkKeepStride[blk] = keepStride;
			_blkLocalStride[blk] = localStride;
			_blkKeepIndex[blk] = keepIndex;
			_blkLocalIndex[blk] = localIndex;

			_blkLocalJac[blk].resize(nPoints);
			for (int point = 0; point < nPoints; ++point)
				_blkLocalJac[blk][point].resize(localStride, localStride);

			_blkLocalToKeep[blk].setZero(nPoints * localStride, keepStride);
			_blkKeepToLocal[blk].setZero(nPoints * keepStride, localStride);
		}
		else
		{
			_blkKeepStride[blk] = stride;
			_blkLocalStride[blk] = 0;
		}

		if (denseCost(facSize) < bandedCost(facSize, facBandwidth))
		{
			_blkMethod[blk] = ParticleBlockMethod::Dense;
			_blkJacDense[blk].resize(facSize, facSize);
		}
		else
		{
			_blkMethod[blk] = ParticleBlockMethod::Banded;
			_blkJac[blk].resize(facSize, facBandwidth, facBandwidth);
		}

		_blkToBulk[blk].setZero(_blkBulkSize[blk], _blkSize[blk]);
		_bulkToBlk[blk].setZero(_blkSize[blk], _blkBulkSize[blk]);
		_blkSchurFactor[blk].setZero(_blkSize[blk], _blkBulkSize[blk]);
	}

	_blkScratch.resize(maxBlockSize);
	_blkKeepScratch.resize(maxBlockSize);
	_blkLocalScratch.resize(maxBlockSize);
}

/**
 * @brief Eliminates the particle blocks and factorizes the remaining bulk system
 * @details Splits the assembled Jacobian into the bulk block, one block per particle, and the
 *          film transfer couplings between them. Each particle block is factorized on its own and
 *          applied to its coupling, and the resulting Schur complement is subtracted from the bulk
 *          block before that is factorized. A coupling reaches only the bulk degrees of freedom of
 *          its own footprint, so the Schur complement changes the bulk Jacobian only inside those
 *          and the bulk stays banded, see updateBlockFootprints().
 * @param [in] idxr Indexer
 * @return @c true if all factorizations succeeded, otherwise @c false
 */
template <typename ConvDispOperator>
bool ColumnModel1D<ConvDispOperator>::blockFactorize(const Indexer& idxr)
{
	const int nPureDofs = static_cast<int>(numPureDofs());
	const int nBlocks = static_cast<int>(_blkBegin.size());
	const int strideNode = idxr.strideColNode();

	_schurBulk.setAll(0.0);
	for (int blk = 0; blk < nBlocks; ++blk)
	{
		if (_blkMethod[blk] == ParticleBlockMethod::Dense)
			_blkJacDense[blk].setAll(0.0);
		else
			_blkJac[blk].setAll(0.0);

		if (_blkLocalStride[blk] > 0)
		{
			for (linalg::DenseMatrix& mat : _blkLocalJac[blk])
				mat.setAll(0.0);

			_blkLocalToKeep[blk].setZero();
			_blkKeepToLocal[blk].setZero();
		}

		_blkToBulk[blk].setZero();
		_bulkToBlk[blk].setZero();
	}

	const int nBulk = static_cast<int>(_disc.nPoints) * strideNode;

	for (int row = 0; row < nBulk; ++row)
	{
		for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJacDisc, row + idxr.offsetC()); it; ++it)
		{
			const int col = static_cast<int>(it.col()) - idxr.offsetC();
			if ((col < 0) || (col >= nPureDofs))
				continue;

			const int colBlk = _blkOwner[col];
			const double val = it.value();

			if (colBlk < 0)
				_schurBulk.row(row)[col - row] = val;
			else
				_blkToBulk[colBlk](row - _blkBulkBegin[colBlk], col - _blkBegin[colBlk]) = val;
		}
	}

	// The rows of a block are contiguous, so the block and the method it is factorized with are
	// known before its entries are walked
	for (int blk = 0; blk < nBlocks; ++blk)
	{
		const int begin = _blkBegin[blk];
		const int nodeBase = _blkBulkBegin[blk];
		const bool condensed = _blkLocalStride[blk] > 0;
		const bool dense = _blkMethod[blk] == ParticleBlockMethod::Dense;

		for (int i = 0; i < _blkSize[blk]; ++i)
		{
			const int row = begin + i;

			for (Eigen::SparseMatrix<double, RowMajor>::InnerIterator it(_globalJacDisc, row + idxr.offsetC()); it; ++it)
			{
				const int col = static_cast<int>(it.col()) - idxr.offsetC();
				if ((col < 0) || (col >= nPureDofs))
					continue;

				const double val = it.value();

				if (_blkOwner[col] < 0)
					_bulkToBlk[blk](i, col - nodeBase) = val;
				else if (condensed)
					scatterCondensedEntry(blk, i, col - begin, val);
				else if (dense)
					_blkJacDense[blk].native(i, col - begin) = val;
				else
					_blkJac[blk].row(i)[col - row] = val;
			}
		}
	}

	for (int blk = 0; blk < nBlocks; ++blk)
	{
		if (cadet_unlikely(!particleBlockFactorize(blk)))
			return false;

		// _blkSchurFactor = J_p^{-1} J_{p,bulk}, reused by the back substitution in blockSolve()
		const int footprint = _blkBulkSize[blk];

		for (int comp = 0; comp < footprint; ++comp)
		{
			for (int i = 0; i < _blkSize[blk]; ++i)
				_blkScratch[i] = _bulkToBlk[blk](i, comp);

			if (cadet_unlikely(!particleBlockSolve(blk, _blkScratch.data())))
				return false;

			for (int i = 0; i < _blkSize[blk]; ++i)
				_blkSchurFactor[blk](i, comp) = _blkScratch[i];
		}

		if (footprint == 0)
			continue;

		const Eigen::MatrixXd update = _blkToBulk[blk] * _blkSchurFactor[blk];
		const int base = _blkBulkBegin[blk];

		for (int row = 0; row < footprint; ++row)
		{
			for (int col = 0; col < footprint; ++col)
				_schurBulk.row(base + row)[col - row] -= update(row, col);
		}
	}

	return _schurBulk.factorize();
}

/**
 * @brief Routes one entry of a condensed particle block to the matrix that holds it
 * @details The point local DOFs are eliminated before the block is factorized, so the block splits
 *          into the kept system, the point local systems and the couplings between them. Couplings
 *          only occur within a discrete point, which is what made the elimination possible.
 * @param [in] blk Index of the particle block
 * @param [in] row Row within the particle block
 * @param [in] col Column within the particle block
 * @param [in] val Value of the entry
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::scatterCondensedEntry(int blk, int row, int col, double val)
{
	const int stride = _blkNodeStride[blk];
	const int keepStride = _blkKeepStride[blk];
	const int localStride = _blkLocalStride[blk];
	std::vector<int> const& keepIndex = _blkKeepIndex[blk];
	std::vector<int> const& localIndex = _blkLocalIndex[blk];

	const int point = row / stride;
	const int rowPos = row % stride;
	const int colPos = col % stride;

	if (keepIndex[rowPos] >= 0)
	{
		if (keepIndex[colPos] >= 0)
		{
			const int redRow = point * keepStride + keepIndex[rowPos];
			const int redCol = (col / stride) * keepStride + keepIndex[colPos];

			if (_blkMethod[blk] == ParticleBlockMethod::Dense)
				_blkJacDense[blk].native(redRow, redCol) = val;
			else
				_blkJac[blk].row(redRow)[redCol - redRow] = val;
		}
		else
			_blkKeepToLocal[blk](point * keepStride + keepIndex[rowPos], localIndex[colPos]) = val;
	}
	else if (keepIndex[colPos] >= 0)
		_blkLocalToKeep[blk](point * localStride + localIndex[rowPos], keepIndex[colPos]) = val;
	else
		_blkLocalJac[blk][point].native(localIndex[rowPos], localIndex[colPos]) = val;
}

/**
 * @brief Factorizes a single particle block with the method chosen for it
 * @details Point local DOFs, if any, are eliminated first. Their coupling into the kept DOFs stays
 *          within a discrete point, so the elimination only fills the point diagonal blocks of the
 *          kept system and leaves its band untouched.
 * @param [in] blk Index of the particle block
 * @return @c true if the factorization succeeded, otherwise @c false
 */
template <typename ConvDispOperator>
bool ColumnModel1D<ConvDispOperator>::particleBlockFactorize(int blk)
{
	const int localStride = _blkLocalStride[blk];

	if (localStride > 0)
	{
		const int keepStride = _blkKeepStride[blk];
		const int nPoints = _blkSize[blk] / _blkNodeStride[blk];

		for (int point = 0; point < nPoints; ++point)
		{
			linalg::DenseMatrix& localJac = _blkLocalJac[blk][point];
			if (cadet_unlikely(!localJac.factorize()))
				return false;

			// _blkLocalToKeep = J_ll^{-1} J_lk, overwriting the coupling it was assembled from
			for (int col = 0; col < keepStride; ++col)
			{
				for (int i = 0; i < localStride; ++i)
					_blkLocalScratch[i] = _blkLocalToKeep[blk](point * localStride + i, col);

				if (cadet_unlikely(!localJac.solve(_blkLocalScratch.data())))
					return false;

				for (int i = 0; i < localStride; ++i)
					_blkLocalToKeep[blk](point * localStride + i, col) = _blkLocalScratch[i];
			}

			const Eigen::MatrixXd update = _blkKeepToLocal[blk].block(point * keepStride, 0, keepStride, localStride)
				* _blkLocalToKeep[blk].block(point * localStride, 0, localStride, keepStride);

			const int base = point * keepStride;
			if (_blkMethod[blk] == ParticleBlockMethod::Dense)
			{
				for (int row = 0; row < keepStride; ++row)
				{
					for (int col = 0; col < keepStride; ++col)
						_blkJacDense[blk].native(base + row, base + col) -= update(row, col);
				}
			}
			else
			{
				for (int row = 0; row < keepStride; ++row)
				{
					for (int col = 0; col < keepStride; ++col)
						_blkJac[blk].row(base + row)[col - row] -= update(row, col);
				}
			}
		}
	}

	if (_blkMethod[blk] == ParticleBlockMethod::Dense)
		return _blkJacDense[blk].factorize();

	return _blkJac[blk].factorize();
}

/**
 * @brief Solves a single particle block using the factors prepared by particleBlockFactorize()
 * @param [in] blk Index of the particle block
 * @param [in,out] rhs On entry the right hand side of the block, on exit its solution
 * @return @c true if the solve succeeded, otherwise @c false
 */
template <typename ConvDispOperator>
bool ColumnModel1D<ConvDispOperator>::particleBlockSolve(int blk, double* const rhs)
{
	const int localStride = _blkLocalStride[blk];

	if (localStride == 0)
	{
		if (_blkMethod[blk] == ParticleBlockMethod::Dense)
			return _blkJacDense[blk].solve(rhs);

		return _blkJac[blk].solve(rhs);
	}

	const int stride = _blkNodeStride[blk];
	const int keepStride = _blkKeepStride[blk];
	const int nPoints = _blkSize[blk] / stride;
	std::vector<int> const& keepIndex = _blkKeepIndex[blk];
	std::vector<int> const& localIndex = _blkLocalIndex[blk];

	// Split the right hand side and carry the point local DOFs over to the kept system
	for (int point = 0; point < nPoints; ++point)
	{
		double const* const pointRhs = rhs + point * stride;
		double* const localRhs = _blkLocalScratch.data() + point * localStride;
		double* const keepRhs = _blkKeepScratch.data() + point * keepStride;

		for (int pos = 0; pos < stride; ++pos)
		{
			if (keepIndex[pos] >= 0)
				keepRhs[keepIndex[pos]] = pointRhs[pos];
			else
				localRhs[localIndex[pos]] = pointRhs[pos];
		}

		if (cadet_unlikely(!_blkLocalJac[blk][point].solve(localRhs)))
			return false;

		for (int row = 0; row < keepStride; ++row)
		{
			double sum = 0.0;
			for (int i = 0; i < localStride; ++i)
				sum += _blkKeepToLocal[blk](point * keepStride + row, i) * localRhs[i];

			keepRhs[row] -= sum;
		}
	}

	if (_blkMethod[blk] == ParticleBlockMethod::Dense)
	{
		if (cadet_unlikely(!_blkJacDense[blk].solve(_blkKeepScratch.data())))
			return false;
	}
	else if (cadet_unlikely(!_blkJac[blk].solve(_blkKeepScratch.data())))
		return false;

	// Back substitution of the point local DOFs
	for (int point = 0; point < nPoints; ++point)
	{
		double* const pointRhs = rhs + point * stride;
		double const* const localSol = _blkLocalScratch.data() + point * localStride;
		double const* const keepSol = _blkKeepScratch.data() + point * keepStride;

		for (int pos = 0; pos < stride; ++pos)
		{
			if (keepIndex[pos] >= 0)
			{
				pointRhs[pos] = keepSol[keepIndex[pos]];
				continue;
			}

			const int i = localIndex[pos];
			double sum = 0.0;
			for (int col = 0; col < keepStride; ++col)
				sum += _blkLocalToKeep[blk](point * localStride + i, col) * keepSol[col];

			pointRhs[pos] = localSol[i] - sum;
		}
	}

	return true;
}

/**
 * @brief Solves the system using the factors prepared by blockFactorize()
 * @param [in,out] rhs On entry the right hand side of the pure DOFs, on exit their solution
 * @param [in] idxr Indexer
 * @return @c true if all solves succeeded, otherwise @c false
 */
template <typename ConvDispOperator>
bool ColumnModel1D<ConvDispOperator>::blockSolve(double* const rhs, const Indexer& idxr)
{
	const int nBlocks = static_cast<int>(_blkBegin.size());

	// Forward substitution: take the particle contributions over to the bulk right hand side
	for (int blk = 0; blk < nBlocks; ++blk)
	{
		double* const blkRhs = rhs + _blkBegin[blk];

		if (cadet_unlikely(!particleBlockSolve(blk, blkRhs)))
			return false;

		double* const bulkRhs = rhs + _blkBulkBegin[blk];
		for (int row = 0; row < _blkBulkSize[blk]; ++row)
		{
			double sum = 0.0;
			for (int i = 0; i < _blkSize[blk]; ++i)
				sum += _blkToBulk[blk](row, i) * blkRhs[i];

			bulkRhs[row] -= sum;
		}
	}

	if (cadet_unlikely(!_schurBulk.solve(rhs)))
		return false;

	// Back substitution: the bulk solution corrects the particle states
	for (int blk = 0; blk < nBlocks; ++blk)
	{
		double* const blkRhs = rhs + _blkBegin[blk];
		double const* const bulkSol = rhs + _blkBulkBegin[blk];

		for (int i = 0; i < _blkSize[blk]; ++i)
		{
			double sum = 0.0;
			for (int comp = 0; comp < _blkBulkSize[blk]; ++comp)
				sum += _blkSchurFactor[blk](i, comp) * bulkSol[comp];

			blkRhs[i] -= sum;
		}
	}

	return true;
}

/**
 * @brief Assembles bulk Jacobian @f$ J_i @f$ (@f$ i > 0 @f$) of the time-discretized equations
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
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::assembleDiscretizedGlobalJacobian(double alpha, Indexer idxr) {

	/* add static (per section) jacobian without inlet */
	_globalJacDisc = _globalJac;

	// Add time derivatives to particle shells
	for (unsigned int parType = 0; parType < _disc.nParType; parType++) {
		const auto& particleCm = _particles[parType]->getReaction()->conservedMoieties("liquid");
		const bool hasParticleEquilibrium = particleCm.isEnabled() && (particleCm.numEquilibriumReactions() > 0);

		for (unsigned int colNode = 0; colNode < _disc.nPoints; colNode++) {

			linalg::BandedEigenSparseRowIterator jac(_globalJacDisc, idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ colNode }));

			for (unsigned int shell = 0; shell < _disc.nParPoints[parType]; ++shell)
			{
				if (hasParticleEquilibrium)
				{
					parts::cell::addConservedMoietyTimeDerivativeToJacobianParticleShell(jac, alpha, static_cast<double>(_particles[parType]->getPorosity()), _disc.nComp,
						_disc.nBound + _disc.nComp * parType, _particles[parType]->getPoreAccessFactor(), _disc.strideBound[parType], _disc.boundOffset + _disc.nComp * parType,
						_binding[parType]->reactionQuasiStationarity(), particleCm.conservedMoietyMatrix(), particleCm.numMoieties());
				}
				else
				{
					addTimeDerivativeToJacobianParticleShell(jac, idxr, alpha, parType);
				}
			}
		}
	}

	const auto& cm = _reaction.conservedMoieties("liquid");
	if (cm.hasRapidEquilibrium())
	{
		const auto& L = cm.conservedMoietyMatrix();
		const unsigned int nMoieties = cm.numMoieties();
		for (unsigned int point = 0; point < _disc.nPoints; ++point)
		{
			const int pointOffset = idxr.offsetC() + point * idxr.strideColNode();

			for (unsigned int m = 0; m < nMoieties; ++m)
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					_globalJacDisc.coeffRef(pointOffset + m, pointOffset + comp) += alpha * L(m, comp);
			}
			// No mass-matrix entries for equilibrium rows
		}
	}
	else
	{
		// Add the remaining bulk time derivatives to global Jacobian
		linalg::BandedEigenSparseRowIterator jac(_globalJacDisc, idxr.offsetC());
		for (int i = jac.row(); i < idxr.offsetCp(); ++i, ++jac)
			jac[0] += alpha;
	}
}

/**
 * @brief Adds Jacobian @f$ \frac{\partial F}{\partial \dot{y}} @f$ to bead rows of system Jacobian
 * @details Actually adds @f$ \alpha \frac{\partial F}{\partial \dot{y}} @f$, which is useful
 *          for constructing the linear system in BDF time discretization.
 * @param [in,out] jac On entry, RowIterator of the particle block pointing to the beginning of a bead shell;
 *                     on exit, the iterator points to the end of the bead shell
 * @param [in] idxr Indexer
 * @param [in] alpha Value of \f$ \alpha \f$ (arises from BDF time discretization)
 * @param [in] parType Index of the particle type
 */
template <typename ConvDispOperator>
void ColumnModel1D<ConvDispOperator>::addTimeDerivativeToJacobianParticleShell(linalg::BandedEigenSparseRowIterator& jac, const Indexer& idxr, double alpha, unsigned int parType)
{
	parts::cell::addTimeDerivativeToJacobianParticleShell<linalg::BandedEigenSparseRowIterator, true>(jac, alpha, static_cast<double>(_particles[parType]->getPorosity()), _disc.nComp, _disc.nBound + _disc.nComp * parType,
		_particles[parType]->getPoreAccessFactor(), _disc.strideBound[parType], _disc.boundOffset + _disc.nComp * parType, _binding[parType]->reactionQuasiStationarity());
}

}  // namespace model

}  // namespace cadet
