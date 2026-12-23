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
 * Verifies spatial discretizations against manufactured solutions.
 * @details A manufactured solution is an analytic function that is turned into an exact
 *          solution of the model by adding the source term it leaves in the equations. It
 *          gives a discretization an error that can be measured on any grid, and thus an
 *          experimental order of convergence, without a reference simulation.
 *
 *          These tests drive the kernel of a transport operator directly, bypassing the
 *          unit operation and the simulator, and integrate it in time with
 *          cadet::test::TimeIntegrator.
 */

#include <catch.hpp>

#include "TimeIntegrator.hpp"

#include "AutoDiff.hpp"
#include "HighResKoren.hpp"
#include "Memory.hpp"
#include "ParameterDependenceFactory.hpp"
#include "Weno.hpp"
#include "linalg/BandMatrix.hpp"
#include "model/ParameterDependence.hpp"
#include "model/parts/RadialConvectionDispersionKernelFV.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace
{

constexpr double Pi = 3.14159265358979323846;

/**
 * @brief Manufactured solution of the radial convection dispersion equation
 * @details The radial transport operator discretizes
 *          @f[ \frac{\partial c}{\partial t} + \frac{1}{r} \frac{\partial}{\partial r} \left( u c \right)
 *              - \frac{1}{r} \frac{\partial}{\partial r} \left( r D_{\text{rad}} \frac{\partial c}{\partial r} \right) = 0 @f]
 *          on @f$ \left[ r_{\text{in}}, r_{\text{out}} \right] @f$, where @f$ u / r @f$ is the
 *          interstitial velocity. Prescribing
 *          @f[ c^\ast(r, t) = c_0 + \cos(k r) f(t), \qquad k = \frac{4 \pi}{r_{\text{out}}},
 *              \qquad f(t) = t \exp\left( -\frac{(t - 5)^2}{8} \right) @f]
 *          makes the left hand side equal to a known source term @f$ q(r, t) @f$, which the model
 *          subtracts from its residual. Then @f$ c^\ast @f$ solves the model exactly and the
 *          deviation of a simulation from it is purely the discretization error.
 *
 *          Two properties tie @f$ c^\ast @f$ to the boundary conditions of the scheme:
 *           - @f$ k \, r_{\text{out}} = 4 \pi @f$, so @f$ \partial_r c^\ast(r_{\text{out}}, t) = 0 @f$,
 *             which is the outflow condition that the operator imposes in its last cell.
 *           - the inlet concentration is a degree of freedom of the model rather than part of the
 *             solution, so the inflow condition only prescribes it, see inlet().
 *
 *          The scheme carries cell averages with respect to the measure @f$ r \, \mathrm{d}r @f$,
 *          and it divides every cell balance by @f$ \int_{r_L}^{r_R} r \, \mathrm{d}r @f$. The
 *          quantities below are therefore returned as exact cell integrals divided by that same
 *          measure, not as point values, which keeps them free of a quadrature error of their own.
 */
class RadialManufacturedSolution
{
public:

	/**
	 * @param [in] rIn Inner radius
	 * @param [in] rOut Outer radius
	 * @param [in] u Radial flow rate coefficient, the interstitial velocity is @f$ u / r @f$
	 * @param [in] dRad Radial dispersion coefficient
	 */
	RadialManufacturedSolution(double rIn, double rOut, double u, double dRad) CADET_NOEXCEPT
		: _rIn(rIn), _u(u), _dRad(dRad), _waveNumber(4.0 * Pi / rOut)
	{
	}

	/**
	 * @brief Returns the manufactured solution @f$ c^\ast(r, t) @f$
	 */
	double concentration(double r, double t) const CADET_NOEXCEPT
	{
		return Baseline + std::cos(_waveNumber * r) * amplitude(t);
	}

	/**
	 * @brief Returns the average of @f$ c^\ast(\cdot, t) @f$ over a cell
	 * @details This is the quantity a finite volume cell of the scheme carries.
	 */
	double cellAverage(double left, double right, double t) const CADET_NOEXCEPT
	{
		return Baseline + amplitude(t) * cosineMoment(left, right) / measure(left, right);
	}

	/**
	 * @brief Returns the inlet concentration that reproduces the inflow of @f$ c^\ast @f$
	 * @details The scheme transports @f$ u \, c_{\text{in}} @f$ across the inner boundary and adds no
	 *          dispersive flux there, while the total flux of the manufactured solution is
	 *          @f$ u \, c^\ast - D_{\text{rad}} \, r \, \partial_r c^\ast @f$. Equating the two
	 *          determines the inlet concentration, in the same way as a Danckwerts condition does.
	 */
	double inlet(double t) const CADET_NOEXCEPT
	{
		return Baseline + amplitude(t) * inletShape();
	}

	/**
	 * @brief Returns the time derivative of inlet()
	 */
	double inletTimeDerivative(double t) const CADET_NOEXCEPT
	{
		return amplitudeDot(t) * inletShape();
	}

	/**
	 * @brief Returns the average of the source term @f$ q(\cdot, t) @f$ over a cell
	 * @details Integrating @f$ q @f$ against @f$ r \, \mathrm{d}r @f$ turns the two divergence terms
	 *          into the flux difference over the cell faces,
	 *          @f[ \int_{r_L}^{r_R} q \, r \, \mathrm{d}r = \int_{r_L}^{r_R} \partial_t c^\ast \, r \, \mathrm{d}r
	 *              + \left[ u \, c^\ast - D_{\text{rad}} \, r \, \partial_r c^\ast \right]_{r_L}^{r_R}. @f]
	 */
	double sourceCellAverage(double left, double right, double t) const CADET_NOEXCEPT
	{
		const double cosLeft = std::cos(_waveNumber * left);
		const double cosRight = std::cos(_waveNumber * right);
		const double sinLeft = std::sin(_waveNumber * left);
		const double sinRight = std::sin(_waveNumber * right);

		const double flux = _u * (cosRight - cosLeft) + _dRad * _waveNumber * (right * sinRight - left * sinLeft);

		return (amplitudeDot(t) * cosineMoment(left, right) + amplitude(t) * flux) / measure(left, right);
	}

protected:

	static constexpr double Baseline = 2.0; //!< Constant offset @f$ c_0 @f$ of the manufactured solution

	/**
	 * @brief Returns the time dependent amplitude @f$ f(t) @f$
	 * @details The factor @f$ t @f$ makes the initial condition constant in space, so that the
	 *          simulation starts from a state that every grid represents exactly.
	 */
	static double amplitude(double t) CADET_NOEXCEPT
	{
		return t * std::exp(-0.125 * (t - 5.0) * (t - 5.0));
	}

	/**
	 * @brief Returns @f$ f'(t) @f$
	 */
	static double amplitudeDot(double t) CADET_NOEXCEPT
	{
		return (1.0 - 0.25 * t * (t - 5.0)) * std::exp(-0.125 * (t - 5.0) * (t - 5.0));
	}

	/**
	 * @brief Returns @f$ \int_{r_L}^{r_R} r \, \mathrm{d}r @f$
	 * @details This is the measure of a cell in radial coordinates. On the equidistant grid used
	 *          here it agrees with the product of cell center and cell size that the operator
	 *          divides its cell balance by.
	 */
	static double measure(double left, double right) CADET_NOEXCEPT
	{
		return 0.5 * (right * right - left * left);
	}

	/**
	 * @brief Returns @f$ \int_{r_L}^{r_R} \cos(k r) \, r \, \mathrm{d}r @f$
	 */
	double cosineMoment(double left, double right) const CADET_NOEXCEPT
	{
		const auto antiderivative = [this](double r)
		{
			return r * std::sin(_waveNumber * r) / _waveNumber + std::cos(_waveNumber * r) / (_waveNumber * _waveNumber);
		};

		return antiderivative(right) - antiderivative(left);
	}

	/**
	 * @brief Returns the factor that multiplies @f$ f(t) @f$ in inlet()
	 */
	double inletShape() const CADET_NOEXCEPT
	{
		return std::cos(_waveNumber * _rIn) + _dRad * _rIn * _waveNumber / _u * std::sin(_waveNumber * _rIn);
	}

	double _rIn; //!< Inner radius
	double _u; //!< Radial flow rate coefficient
	double _dRad; //!< Radial dispersion coefficient
	double _waveNumber; //!< Wave number @f$ k @f$ of the spatial profile
};


inline void configureReconstruction(cadet::Weno& weno, int order)
{
	weno.order(order);
	weno.boundaryTreatment(cadet::Weno::BoundaryTreatment::ReduceOrder);
	weno.epsilon(1e-10);
}

inline void configureReconstruction(cadet::HighResolutionKoren& koren, int order)
{
	koren.order(order);
	koren.epsilon(1e-10);
}


/**
 * @brief Radial convection dispersion model driven by a manufactured solution
 * @details Wraps the finite volume kernel of the radial transport operator in the interface that
 *          cadet::test::TimeIntegrator expects. The state vector holds the inlet concentrations
 *          followed by the bulk cells, exactly as a unit operation lays them out.
 *
 *          The model tracks the maximum deviation from the manufactured solution over all cells and
 *          all times a solution was written at, which is the error that maxError() reports.
 */
template <typename Reconstruction_t>
class RadialFlowModel : public cadet::test::IDiffEqModel
{
public:

	RadialFlowModel(int nComp, int nCol, int reconstrOrder)
		: _nComp(nComp), _nCol(nCol), _params{}, _stencilMemory(sizeof(cadet::active) * Reconstruction_t::maxStencilSize()),
		  _reconstrDerivatives(Reconstruction_t::maxStencilSize(), 0.0), _radDispersion(nComp, DispersionCoefficient),
		  _solution(InnerRadius, OuterRadius, flowRateCoefficient(), DispersionCoefficient), _maxError(0.0)
	{
		const int nPureDof = _nCol * _nComp;
		_jacDisc.resize(nPureDof, 2 * _nComp, 2 * _nComp);
		_jac.resize(nPureDof, 2 * _nComp, 2 * _nComp);

		equidistantCells(InnerRadius, OuterRadius, _nCol);
		configureReconstruction(_reconstr, reconstrOrder);

		cadet::ParameterDependenceFactory paramDepFactory;
		_parDep.reset(paramDepFactory.createParameterDependence("CONSTANT_ONE"));

		_params.u = flowRateCoefficient();
		_params.d_rad = _radDispersion.data();
		_params.cellCenters = _cellCenters.data();
		_params.cellSizes = _cellSizes.data();
		_params.cellBounds = _cellBounds.data();
		_params.reconstructionDerivatives = _reconstrDerivatives.data();
		_params.reconstruction = &_reconstr;
		_params.stencilMemory = &_stencilMemory;
		_params.strideCell = _nComp;
		_params.nComp = _nComp;
		_params.nCol = _nCol;
		_params.offsetToInlet = 0;
		_params.offsetToBulk = _nComp;
		_params.parDep = _parDep.get();
		_params.gridEquidistant = true;
		_params.cellFaces = nullptr;
	}

	virtual ~RadialFlowModel() CADET_NOEXCEPT { }

	int numPureDofs() const CADET_NOEXCEPT { return _nComp * _nCol; }
	virtual int numDofs() const CADET_NOEXCEPT { return _nComp * (_nCol + 1); }

	virtual void applyInitialCondition(double* vecStateY, double* vecStateYdot) const
	{
		std::fill_n(vecStateY, numDofs(), 0.0);
		std::fill_n(vecStateYdot, numDofs(), 0.0);
	}

	virtual void notifyDiscontinuousSectionTransition(double t, int secIdx, double* vecStateY, double* vecStateYdot)
	{
		// The inlet is an algebraic degree of freedom that follows the manufactured solution
		for (int comp = 0; comp < _nComp; ++comp)
		{
			vecStateY[comp] = _solution.inlet(t);
			vecStateYdot[comp] = _solution.inletTimeDerivative(t);
		}

		if (secIdx == 0)
		{
			// The bulk starts out from the exact cell averages of the manufactured solution
			double* const bulk = vecStateY + _nComp;
			for (int i = 0; i < _nCol; ++i)
			{
				const double average = _solution.cellAverage(cellBound(i), cellBound(i + 1), t);
				for (int comp = 0; comp < _nComp; ++comp)
					bulk[_nComp * i + comp] = average;
			}
		}

		// Consistent time derivatives of the bulk: a residual evaluated without a time derivative
		// returns the negative of the one that makes it vanish
		std::vector<double> res(numDofs(), 0.0);
		residual(t, secIdx, vecStateY, nullptr, res.data());

		for (int i = 0; i < numPureDofs(); ++i)
			vecStateYdot[_nComp + i] = -res[_nComp + i];
	}

	virtual int residual(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res)
	{
		return residualWithJacobian(time, secIdx, vecStateY, vecStateYdot, res);
	}

	virtual int residualWithJacobian(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res)
	{
		_jac.setAll(0.0);

		// Inlet block: c_i - c_in(t) = 0
		for (int comp = 0; comp < _nComp; ++comp)
			res[comp] = vecStateY[comp] - _solution.inlet(time);

		const int ret = cadet::model::parts::convdisp::residualKernelRadial<double, double, double, Reconstruction_t, cadet::linalg::BandMatrix::RowIterator, true>(
			cadet::SimulationTime{time, static_cast<unsigned int>(secIdx)},
			vecStateY, vecStateYdot, res, _jac.row(0), _params
		);

		// Subtract the source term that makes the manufactured solution exact
		double* const resBulk = res + _nComp;
		for (int i = 0; i < _nCol; ++i)
		{
			const double source = _solution.sourceCellAverage(cellBound(i), cellBound(i + 1), time);
			for (int comp = 0; comp < _nComp; ++comp)
				resBulk[_nComp * i + comp] -= source;
		}

		return ret;
	}

	virtual double residualNorm(double time, int secIdx, double const* vecStateY, double const* vecStateYdot)
	{
		return 0.0;
	}

	virtual int linearSolve(double t, double alpha, double tol, double* rhs, double const* weight,
		double const* vecStateY, double const* vecStateYdot)
	{
		_jacDisc.copyOver(_jac);

		// Add time derivative to the main diagonal
		cadet::linalg::FactorizableBandMatrix::RowIterator jac = _jacDisc.row(0);
		for (int i = 0; i < numPureDofs(); ++i, ++jac)
			jac[0] += alpha;

		if (!_jacDisc.factorize())
			return 1;

		// The inlet DOFs solve themselves, their coupling into the bulk moves to the right hand side:
		// A * inlet + J * x = rhs  =>  J * x = rhs - A * inlet
		const int idxInletCell = (_params.u >= 0.0) ? 0 : _nCol - 1;
		const double factor = _params.u / (static_cast<double>(_cellCenters[idxInletCell]) * static_cast<double>(_cellSizes[idxInletCell]));
		double* const rhsBulkInlet = rhs + _nComp * (idxInletCell + 1);
		for (int comp = 0; comp < _nComp; ++comp)
			rhsBulkInlet[comp] += factor * rhs[comp];

		if (!_jacDisc.solve(rhs + _nComp))
			return 1;

		return 0;
	}

	virtual void saveSolution(double t, double const* vecStateY, double const* vecStateYdot)
	{
		double const* const bulk = vecStateY + _nComp;
		for (int i = 0; i < _nCol; ++i)
		{
			const double exact = _solution.cellAverage(cellBound(i), cellBound(i + 1), t);
			for (int comp = 0; comp < _nComp; ++comp)
				_maxError = std::max(_maxError, std::abs(bulk[_nComp * i + comp] - exact));
		}
	}

	/**
	 * @brief Returns the largest deviation from the manufactured solution seen so far
	 */
	double maxError() const CADET_NOEXCEPT { return _maxError; }

protected:

	static constexpr double InnerRadius = 1.0;
	static constexpr double OuterRadius = 4.0;
	static constexpr double ColumnLength = 0.1;
	static constexpr double VolumetricFlowRate = 8e-1;
	static constexpr double DispersionCoefficient = 1e-5;

	/**
	 * @brief Returns the flow rate coefficient @f$ u @f$ belonging to the volumetric flow rate
	 * @details The interstitial velocity of a radial column at radius @f$ r @f$ is @f$ u / r @f$,
	 *          where @f$ u = Q / (2 \pi L) @f$ follows from the flow through area @f$ 2 \pi r L @f$.
	 */
	static double flowRateCoefficient() CADET_NOEXCEPT
	{
		return VolumetricFlowRate / (2.0 * Pi * ColumnLength);
	}

	double cellBound(int idx) const CADET_NOEXCEPT { return static_cast<double>(_cellBounds[idx]); }

	void equidistantCells(double inner, double outer, int nCol)
	{
		const double dr = (outer - inner) / nCol;

		_cellCenters = std::vector<cadet::active>(nCol, 0.0);
		_cellSizes = std::vector<cadet::active>(nCol, dr);
		_cellBounds = std::vector<cadet::active>(nCol + 1, 0.0);

		for (int i = 0; i < nCol; ++i)
		{
			_cellCenters[i] = inner + (i + 0.5) * dr;
			_cellBounds[i] = inner + i * dr;
		}
		_cellBounds[nCol] = outer;
	}

	int _nComp;
	int _nCol;

	cadet::model::parts::convdisp::RadialFlowParameters<double, Reconstruction_t> _params;
	cadet::linalg::BandMatrix _jac;
	cadet::linalg::FactorizableBandMatrix _jacDisc;

	Reconstruction_t _reconstr;
	cadet::ArrayPool _stencilMemory;
	std::vector<double> _reconstrDerivatives;
	std::unique_ptr<cadet::model::IParameterParameterDependence> _parDep;

	std::vector<cadet::active> _radDispersion;
	std::vector<cadet::active> _cellCenters;
	std::vector<cadet::active> _cellSizes;
	std::vector<cadet::active> _cellBounds;

	RadialManufacturedSolution _solution;
	double _maxError;
};


/**
 * @brief Simulates the radial kernel on a given grid and returns its error
 * @param [in] reconstrOrder Order of the reconstruction scheme
 * @param [in] nCol Number of bulk cells
 * @return Maximum deviation of the cell averages from the manufactured solution
 */
template <typename Reconstruction_t>
double manufacturedSolutionError(int reconstrOrder, int nCol)
{
	const double tEnd = 10.0;
	const int nSolutionTimes = 11;

	std::vector<double> solutionTimes(nSolutionTimes, 0.0);
	for (int i = 0; i < nSolutionTimes; ++i)
		solutionTimes[i] = tEnd * i / (nSolutionTimes - 1);

	RadialFlowModel<Reconstruction_t> model(1, nCol, reconstrOrder);

	cadet::test::TimeIntegrator sim;

	// The time integration is tightened well below the spatial error, so that the measured error
	// is the one of the discretization in space
	sim.configureTimeIntegrator(1e-10, 1e-12, 1e-6, 100000, 0.0);
	sim.setSectionTimes({0.0, tEnd});
	sim.setSolutionTimes(solutionTimes);
	sim.initializeModel(model);
	sim.integrate();

	return model.maxError();
}

/**
 * @brief Checks that refining the grid reduces the error at the expected rate
 * @param [in] name Name of the section
 * @param [in] reconstrOrder Order of the reconstruction scheme
 * @param [in] expectedOrder Lower bound on the observed order of convergence
 */
template <typename Reconstruction_t>
void testOrderOfConvergence(const std::string& name, int reconstrOrder, double expectedOrder)
{
	SECTION(name)
	{
		std::vector<double> error;
		for (int nCol : { 100, 200, 400 })
			error.push_back(manufacturedSolutionError<Reconstruction_t>(reconstrOrder, nCol));

		// Observed order of convergence between the two finest grids
		const double eoc = std::log(error[1] / error[2]) / std::log(2.0);

		CAPTURE(error[0]);
		CAPTURE(error[1]);
		CAPTURE(error[2]);
		CAPTURE(eoc);

		CHECK(error[1] < error[0]);
		CHECK(error[2] < error[1]);
		CHECK(eoc > expectedOrder);
	}
}

} // namespace


TEST_CASE("Radial flow FV kernel converges to a manufactured solution", "[RadialKernel],[Manufactured],[Simulation],[CI]")
{
	// WENO of order r reconstructs the cell face values to order 2r-1 in the interior, Koren to
	// order 2. Two ingredients hold the scheme at second order no matter how high that is: the
	// reconstruction drops to first order in the cells at the two boundaries, and the dispersive
	// flux is a central difference of cell averages. Only the first order variant is slower.
	testOrderOfConvergence<cadet::Weno>("WENO order 1", 1, 0.9);
	testOrderOfConvergence<cadet::Weno>("WENO order 2", 2, 1.8);
	testOrderOfConvergence<cadet::Weno>("WENO order 3", 3, 1.8);
	testOrderOfConvergence<cadet::HighResolutionKoren>("Koren", 2, 1.8);
}
