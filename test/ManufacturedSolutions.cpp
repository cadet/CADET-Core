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
 * @details A manufactured solution is an analytic function that is turned into an exact solution of
 *          the model by adding the source term it leaves in the equations. It gives a discretization
 *          an error that can be measured on any grid, and thus an experimental order of convergence,
 *          without a reference simulation.
 *
 *          These tests drive the transport operator of a unit operation directly, bypassing the unit
 *          operation and the simulator, and integrate it in time with cadet::test::TimeIntegrator.
 */

#include <catch.hpp>

// Specializes std::hash<ParameterId>, which has to be known before the first container that uses it
#include "ParamIdUtil.hpp"

#include "TimeIntegrator.hpp"
#include "Dummies.hpp"

#include "AutoDiff.hpp"
#include "HighResKoren.hpp"
#include "Memory.hpp"
#include "ParameterDependenceFactory.hpp"
#include "Weno.hpp"
#include "common/JsonParameterProvider.hpp"
#include "linalg/BandMatrix.hpp"
#include "linalg/EigenSolverWrapper.hpp"
#include "model/ParameterDependence.hpp"
#include "model/parts/ConvectionDispersionOperatorDG.hpp"
#include "model/parts/FrustumConvectionDispersionKernelFV.hpp"
#include "model/parts/RadialConvectionDispersionKernelFV.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

constexpr double Pi = 3.14159265358979323846;

/**
 * @brief Manufactured solution of a one-dimensional convection dispersion equation
 * @details Every geometry CADET discretizes in one dimension writes its bulk balance as
 *          @f[ w(x) \frac{\partial c}{\partial t} + \frac{\partial}{\partial x} \left( Q c \right)
 *              - \frac{\partial}{\partial x}\left( w(x) D \frac{\partial c}{\partial x} \right) = 0, @f]
 *          where @f$ x @f$ is the transport coordinate, @f$ Q @f$ the volumetric flow rate and
 *          @f$ w @f$ the flow through area. The geometries differ in @f$ w @f$ alone: it is
 *          @f$ 2 \pi H r @f$ for a cylinder shell in radial flow and @f$ \pi R(x)^2 @f$ for a
 *          conical frustum. Dividing the balance by the constant factor of @f$ w @f$ leaves the
 *          reduced area @f$ a @f$ of area() and the velocity coefficient @f$ u @f$, so that the
 *          flux reads @f$ u c - D a \partial_x c @f$ for every geometry.
 *
 *          Prescribing
 *          @f[ c^\ast(x, t) = c_0 + \cos(k x + \varphi) f(t), \qquad
 *              f(t) = t \exp\left( -\frac{(t - 5)^2}{8} \right) @f]
 *          makes the left hand side equal to a known source term, which the models below subtract
 *          from their residual. Then @f$ c^\ast @f$ solves the discretized model up to its
 *          discretization error, and nothing else.
 *
 *          The wave number and the phase are chosen per geometry so that
 *          @f$ \partial_x c^\ast = 0 @f$ at the outlet, which is the outflow condition every scheme
 *          here imposes, and @f$ \partial_x c^\ast \neq 0 @f$ at the inlet, so that the dispersive
 *          part of the inflow condition is exercised, see inlet(). The outflow condition leaves no
 *          choice about the first of the two, which is why it is the inlet end alone that shows
 *          what a reduced reconstruction at a column end costs.
 */
class ManufacturedSolution
{
public:

	/**
	 * @param [in] inlet Transport coordinate of the inlet
	 * @param [in] outlet Transport coordinate of the outlet
	 * @param [in] velocityCoefficient Volumetric flow rate divided by the constant factor of the flow through area
	 * @param [in] dispersion Dispersion coefficient
	 * @param [in] waveNumber Wave number @f$ k @f$ of the spatial profile
	 * @param [in] phase Phase @f$ \varphi @f$ of the spatial profile
	 */
	ManufacturedSolution(double inlet, double outlet, double velocityCoefficient, double dispersion, double waveNumber, double phase) CADET_NOEXCEPT
		: _inlet(inlet), _outlet(outlet), _u(velocityCoefficient), _dispersion(dispersion), _waveNumber(waveNumber), _phase(phase)
	{
	}

	virtual ~ManufacturedSolution() CADET_NOEXCEPT { }

	double inletCoordinate() const CADET_NOEXCEPT { return _inlet; }
	double outletCoordinate() const CADET_NOEXCEPT { return _outlet; }
	double velocityCoefficient() const CADET_NOEXCEPT { return _u; }
	double dispersion() const CADET_NOEXCEPT { return _dispersion; }

	/**
	 * @brief Returns the manufactured solution @f$ c^\ast(x, t) @f$
	 */
	double value(double x, double t) const CADET_NOEXCEPT
	{
		return Baseline + std::cos(angle(x)) * amplitude(t);
	}

	/**
	 * @brief Returns the average of @f$ c^\ast(\cdot, t) @f$ over a cell
	 * @details This is the quantity a finite volume cell of the scheme carries: the average with
	 *          respect to the flow through area, which is the measure its cell balance is divided by.
	 */
	double cellAverage(double left, double right, double t) const CADET_NOEXCEPT
	{
		return Baseline + amplitude(t) * cosineAreaMoment(left, right) / areaMoment(left, right);
	}

	/**
	 * @brief Returns the inlet concentration that reproduces the inflow of @f$ c^\ast @f$
	 * @details The schemes transport @f$ Q c_{\text{in}} @f$ across the inlet face and add no
	 *          dispersive flux there, while the total flux of the manufactured solution is
	 *          @f$ Q c^\ast - w D \partial_x c^\ast @f$. Equating the two determines the inlet
	 *          concentration, in the same way as a Danckwerts condition does.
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
	 * @brief Returns the source term @f$ q(x, t) @f$ that makes @f$ c^\ast @f$ exact
	 * @details Given per unit of flow through area, i.e. in the form in which a scheme that carries
	 *          point values adds it to its residual.
	 */
	double source(double x, double t) const CADET_NOEXCEPT
	{
		const double sine = std::sin(angle(x));
		const double cosine = std::cos(angle(x));

		// Derivative of the flux u c* - D a(x) dc*/dx with respect to x, divided by f(t)
		const double fluxDerivative = -_u * _waveNumber * sine
			+ _dispersion * _waveNumber * (areaDerivative(x) * sine + _waveNumber * area(x) * cosine);

		return cosine * amplitudeDot(t) + amplitude(t) * fluxDerivative / area(x);
	}

	/**
	 * @brief Returns the average of the source term @f$ q(\cdot, t) @f$ over a cell
	 * @details Integrating @f$ q @f$ against the flow through area turns the two divergence terms
	 *          into the flux difference over the cell faces,
	 *          @f[ \int_{x_L}^{x_R} q \, a \, \mathrm{d}x = \int_{x_L}^{x_R} \partial_t c^\ast \, a \, \mathrm{d}x
	 *              + \left[ u \, c^\ast - D \, a \, \partial_x c^\ast \right]_{x_L}^{x_R}, @f]
	 *          which is what a finite volume scheme adds to the cell it belongs to.
	 */
	double sourceCellAverage(double left, double right, double t) const CADET_NOEXCEPT
	{
		return (amplitudeDot(t) * cosineAreaMoment(left, right) + amplitude(t) * (faceFlux(right) - faceFlux(left)))
			/ areaMoment(left, right);
	}

protected:

	static constexpr double Baseline = 2.0; //!< Constant offset @f$ c_0 @f$ of the manufactured solution

	/**
	 * @brief Returns the reduced flow through area @f$ a(x) @f$
	 * @details The flow through area divided by the constant factor that the volumetric flow rate
	 *          was divided by to give the velocity coefficient.
	 */
	virtual double area(double x) const CADET_NOEXCEPT = 0;

	/**
	 * @brief Returns @f$ a'(x) @f$
	 */
	virtual double areaDerivative(double x) const CADET_NOEXCEPT = 0;

	/**
	 * @brief Returns @f$ \int_{x_L}^{x_R} a(x) \, \mathrm{d}x @f$
	 */
	virtual double areaMoment(double left, double right) const CADET_NOEXCEPT = 0;

	/**
	 * @brief Returns @f$ \int_{x_L}^{x_R} \cos(k x + \varphi) \, a(x) \, \mathrm{d}x @f$
	 */
	virtual double cosineAreaMoment(double left, double right) const CADET_NOEXCEPT = 0;

	double angle(double x) const CADET_NOEXCEPT { return _waveNumber * x + _phase; }
	double waveNumber() const CADET_NOEXCEPT { return _waveNumber; }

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
	 * @brief Returns the total flux of @f$ c^\ast @f$ through a face, divided by @f$ f(t) @f$
	 * @details The constant offset of @f$ c^\ast @f$ cancels in the flux difference over a cell and
	 *          is left out, which is also what makes inletShape() the shape of the inlet alone.
	 */
	double faceFlux(double x) const CADET_NOEXCEPT
	{
		return _u * std::cos(angle(x)) + _dispersion * _waveNumber * area(x) * std::sin(angle(x));
	}

	/**
	 * @brief Returns the factor that multiplies @f$ f(t) @f$ in inlet()
	 */
	double inletShape() const CADET_NOEXCEPT
	{
		return faceFlux(_inlet) / _u;
	}

	double _inlet; //!< Transport coordinate of the inlet
	double _outlet; //!< Transport coordinate of the outlet
	double _u; //!< Velocity coefficient
	double _dispersion; //!< Dispersion coefficient
	double _waveNumber; //!< Wave number @f$ k @f$ of the spatial profile
	double _phase; //!< Phase @f$ \varphi @f$ of the spatial profile
};


/**
 * @brief Manufactured solution for a cylinder shell in radial flow
 * @details The transport coordinate is the radius and the flow through area is @f$ 2 \pi H r @f$,
 *          so the reduced area is the radius itself and the velocity coefficient is
 *          @f$ Q / (2 \pi H) @f$.
 */
class RadialManufacturedSolution : public ManufacturedSolution
{
public:

	RadialManufacturedSolution(double innerRadius, double outerRadius, double velocityCoefficient, double dispersion) CADET_NOEXCEPT
		: ManufacturedSolution(innerRadius, outerRadius, velocityCoefficient, dispersion,
			// Three half waves over the outer radius: the gradient vanishes there, and the inner
			// radius is not a multiple of half a wave, so it does not vanish at the inlet
			3.0 * Pi / outerRadius, 0.0)
	{
	}

protected:

	double area(double x) const CADET_NOEXCEPT override { return x; }
	double areaDerivative(double x) const CADET_NOEXCEPT override { return 1.0; }

	double areaMoment(double left, double right) const CADET_NOEXCEPT override
	{
		return 0.5 * (right * right - left * left);
	}

	double cosineAreaMoment(double left, double right) const CADET_NOEXCEPT override
	{
		// \int r cos(k r) dr = r sin(k r) / k + cos(k r) / k^2
		const auto antiderivative = [this](double x)
		{
			return x * std::sin(angle(x)) / waveNumber() + std::cos(angle(x)) / (waveNumber() * waveNumber());
		};

		return antiderivative(right) - antiderivative(left);
	}
};


/**
 * @brief Manufactured solution for a conical frustum in axial flow
 * @details The transport coordinate runs along the flow path and the flow through area is
 *          @f$ \pi R(x)^2 @f$ with a radius that is linear in @f$ x @f$, so the reduced area is
 *          @f$ R(x)^2 @f$ and the velocity coefficient is @f$ Q / \pi @f$.
 */
class FrustumManufacturedSolution : public ManufacturedSolution
{
public:

	/**
	 * @param [in] length Length of the frustum
	 * @param [in] radiusInlet Radius at the inlet, which is the large end
	 * @param [in] radiusOutlet Radius at the outlet, which is the small end
	 */
	FrustumManufacturedSolution(double length, double radiusInlet, double radiusOutlet, double velocityCoefficient, double dispersion) CADET_NOEXCEPT
		: ManufacturedSolution(0.0, length, velocityCoefficient, dispersion,
			// The inlet sits at x = 0, where the gradient of an unshifted cosine would vanish, so
			// the profile is shifted by an eighth of a wave. The wave number then follows from the
			// requirement that the gradient vanishes at the outlet
			(3.0 * Pi - 0.25 * Pi) / length, 0.25 * Pi),
		  _radiusInlet(radiusInlet), _slope((radiusOutlet - radiusInlet) / length)
	{
	}

protected:

	double radius(double x) const CADET_NOEXCEPT { return _radiusInlet + _slope * x; }

	double area(double x) const CADET_NOEXCEPT override { return radius(x) * radius(x); }
	double areaDerivative(double x) const CADET_NOEXCEPT override { return 2.0 * _slope * radius(x); }

	double areaMoment(double left, double right) const CADET_NOEXCEPT override
	{
		// \int R(x)^2 dx over a cell is the volume of the frustum it spans, divided by pi
		const double rLeft = radius(left);
		const double rRight = radius(right);

		return (right - left) * (rLeft * rLeft + rLeft * rRight + rRight * rRight) / 3.0;
	}

	double cosineAreaMoment(double left, double right) const CADET_NOEXCEPT override
	{
		// \int R(x)^2 cos(k x + p) dx = sin(k x + p) (R^2 - 2 R'^2 / k^2) / k + 2 R' R cos(k x + p) / k^2
		const double k = waveNumber();
		const auto antiderivative = [&](double x)
		{
			return std::sin(angle(x)) * (area(x) - 2.0 * _slope * _slope / (k * k)) / k
				+ 2.0 * _slope * radius(x) * std::cos(angle(x)) / (k * k);
		};

		return antiderivative(right) - antiderivative(left);
	}

	double _radiusInlet; //!< Radius at the inlet
	double _slope; //!< Slope @f$ R'(x) @f$ of the radius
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
 * @brief Precomputes the coefficients the frustum kernel reconstructs its face values with
 * @details The degrees of freedom of the kernel are averages weighted with the cross section area
 *          @f$ \pi R(x)^2 @f$, and WENO reconstructs the face values from exactly those averages.
 * @param [in] radiusInlet Radius at the inlet, the constant coefficient of @f$ R @f$
 * @param [in] slope Slope of the radius, the linear coefficient of @f$ R @f$
 * @param [in] faces Coordinates of the cell faces
 */
inline void prepareGeometryExactReconstruction(cadet::Weno& weno, double radiusInlet, double slope, const std::vector<double>& faces)
{
	weno.prepareGeometryExactCoefficients(radiusInlet, slope, 2, faces);
}

inline void prepareGeometryExactReconstruction(cadet::HighResolutionKoren&, double, double, const std::vector<double>&)
{
}


/**
 * @brief Errors of one run against the manufactured solution
 * @details A reconstruction whose stencil does not fit next to a column end falls back to a lower
 *          order there, which costs the cells at that end one order. Reporting those cells apart
 *          from the rest lets a test bound the order of the scheme and the order of its boundary
 *          closure separately, instead of bounding their sum by whichever is lower.
 */
struct SolutionError
{
	double overall; //!< Over every degree of freedom
	double interior; //!< Over the degrees of freedom away from the two column ends
};


/**
 * @brief Model driven by a manufactured solution
 * @details Wraps a transport operator in the interface that cadet::test::TimeIntegrator expects.
 *          The state vector holds the inlet concentrations followed by the bulk degrees of freedom,
 *          exactly as a unit operation lays them out.
 *
 *          The model tracks the maximum deviation from the manufactured solution over all bulk
 *          degrees of freedom and all times a solution was written at, which maxError() reports.
 */
class ManufacturedSolutionModel : public cadet::test::IDiffEqModel
{
public:

	ManufacturedSolutionModel(int nComp, const ManufacturedSolution& solution) CADET_NOEXCEPT
		: _nComp(nComp), _solution(solution), _maxError(0.0), _interiorMaxError(0.0)
	{
	}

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
			// The bulk starts out from the manufactured solution
			double* const bulk = vecStateY + _nComp;
			for (int i = 0; i < numBulkDofs(); ++i)
			{
				const double exact = exactBulkValue(i, t);
				for (int comp = 0; comp < _nComp; ++comp)
					bulk[_nComp * i + comp] = exact;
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

	virtual double residualNorm(double time, int secIdx, double const* vecStateY, double const* vecStateYdot)
	{
		return 0.0;
	}

	virtual void saveSolution(double t, double const* vecStateY, double const* vecStateYdot)
	{
		double const* const bulk = vecStateY + _nComp;
		const int margin = boundaryMargin();

		for (int i = 0; i < numBulkDofs(); ++i)
		{
			const double exact = exactBulkValue(i, t);
			const bool interior = (i >= margin) && (i < numBulkDofs() - margin);

			for (int comp = 0; comp < _nComp; ++comp)
			{
				const double error = std::abs(bulk[_nComp * i + comp] - exact);

				_maxError = std::max(_maxError, error);
				if (interior)
					_interiorMaxError = std::max(_interiorMaxError, error);
			}
		}
	}

	/**
	 * @brief Returns the largest deviations from the manufactured solution seen so far
	 */
	SolutionError error() const CADET_NOEXCEPT { return SolutionError{_maxError, _interiorMaxError}; }

protected:

	int numPureDofs() const CADET_NOEXCEPT { return numDofs() - _nComp; }
	int numBulkDofs() const CADET_NOEXCEPT { return numPureDofs() / _nComp; }

	/**
	 * @brief Returns how many degrees of freedom at each column end the interior error leaves out
	 */
	virtual int boundaryMargin() const CADET_NOEXCEPT { return 0; }

	/**
	 * @brief Returns the manufactured solution at the given bulk degree of freedom
	 * @details Point value or cell average, whichever the scheme carries.
	 */
	virtual double exactBulkValue(int idx, double t) const CADET_NOEXCEPT = 0;

	int _nComp;
	const ManufacturedSolution& _solution;
	double _maxError;
	double _interiorMaxError;
};


/**
 * @brief Finite volume model driven by a manufactured solution
 * @details Shares everything the radial and the frustum kernel have in common: the band Jacobian
 *          that the kernels fill, its factorization, the equidistant grid and the cell averages the
 *          cells carry. A derived class contributes the kernel call and the geometry it needs.
 */
template <typename Reconstruction_t>
class FiniteVolumeModel : public ManufacturedSolutionModel
{
public:

	FiniteVolumeModel(int nComp, int nCol, int reconstrOrder, const ManufacturedSolution& solution)
		: ManufacturedSolutionModel(nComp, solution), _nCol(nCol),
		  _stencilMemory(sizeof(cadet::active) * Reconstruction_t::maxStencilSize()),
		  _reconstrDerivatives(Reconstruction_t::maxStencilSize(), 0.0),
		  _dispersion(nComp, solution.dispersion())
	{
		configureReconstruction(_reconstr, reconstrOrder);

		// The reconstruction of the face between two cells shifts its stencil by one cell, and the
		// dispersive flux needs a sub and a super diagonal of its own
		const int lowerBand = static_cast<int>(std::max(_reconstr.lowerBandwidth() + 1u, 1u)) * nComp;
		const int upperBand = static_cast<int>(std::max(_reconstr.upperBandwidth(), 1u)) * nComp;

		_jacDisc.resize(nCol * nComp, lowerBand, upperBand);
		_jac.resize(nCol * nComp, lowerBand, upperBand);

		cadet::ParameterDependenceFactory paramDepFactory;
		_parDep.reset(paramDepFactory.createParameterDependence("CONSTANT_ONE"));

		equidistantCells(solution.inletCoordinate(), solution.outletCoordinate(), nCol);
	}

	virtual int numDofs() const CADET_NOEXCEPT { return _nComp * (_nCol + 1); }

	virtual int residualWithJacobian(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res)
	{
		_jac.setAll(0.0);

		// Inlet block: c_i - c_in(t) = 0
		for (int comp = 0; comp < _nComp; ++comp)
			res[comp] = vecStateY[comp] - _solution.inlet(time);

		const int ret = kernelResidual(time, secIdx, vecStateY, vecStateYdot, res);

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

		// The inlet DOFs solve themselves, their coupling into the first bulk cell moves to the
		// right hand side: A * inlet + J * x = rhs  =>  J * x = rhs - A * inlet
		double* const rhsInletCell = rhs + _nComp * (inletCellIndex() + 1);
		for (int comp = 0; comp < _nComp; ++comp)
			rhsInletCell[comp] += inletConvectionCoefficient() * rhs[comp];

		if (!_jacDisc.solve(rhs + _nComp))
			return 1;

		return 0;
	}

protected:

	/**
	 * @brief Evaluates the kernel of the transport operator and fills the band Jacobian
	 */
	virtual int kernelResidual(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res) = 0;

	/**
	 * @brief Returns the coefficient the inlet concentration enters its bulk cell with
	 */
	virtual double inletConvectionCoefficient() const CADET_NOEXCEPT = 0;

	/**
	 * @brief Returns the index of the cell the inlet feeds
	 */
	int inletCellIndex() const CADET_NOEXCEPT { return (_solution.velocityCoefficient() >= 0.0) ? 0 : _nCol - 1; }

	/**
	 * @brief Returns the cells at each column end that the interior error leaves out
	 * @details A reconstruction of order @f$ r @f$ reads the cells @f$ i-r+1 @f$ to @f$ i+r-1 @f$ to
	 *          find the face downwind of cell @f$ i @f$, so the cells closest to each end fall back
	 *          to a lower order, and the error they carry reaches a few of their neighbours. How far
	 *          it reaches grows with the stencil, which is why a tenth of the column is left out
	 *          rather than a count of cells that each scheme would have to agree on.
	 */
	virtual int boundaryMargin() const CADET_NOEXCEPT { return std::max(_nCol / 10, static_cast<int>(_reconstr.order())); }

	virtual double exactBulkValue(int idx, double t) const CADET_NOEXCEPT
	{
		return _solution.cellAverage(cellBound(idx), cellBound(idx + 1), t);
	}

	double cellBound(int idx) const CADET_NOEXCEPT { return static_cast<double>(_cellBounds[idx]); }

	void equidistantCells(double inlet, double outlet, int nCol)
	{
		const double dx = (outlet - inlet) / nCol;

		_cellCenters = std::vector<cadet::active>(nCol, 0.0);
		_cellSizes = std::vector<cadet::active>(nCol, dx);
		_cellBounds = std::vector<cadet::active>(nCol + 1, 0.0);

		for (int i = 0; i < nCol; ++i)
		{
			_cellCenters[i] = inlet + (i + 0.5) * dx;
			_cellBounds[i] = inlet + i * dx;
		}
		_cellBounds[nCol] = outlet;
	}

	int _nCol;

	cadet::linalg::BandMatrix _jac;
	cadet::linalg::FactorizableBandMatrix _jacDisc;

	Reconstruction_t _reconstr;
	cadet::ArrayPool _stencilMemory;
	std::vector<double> _reconstrDerivatives;
	std::unique_ptr<cadet::model::IParameterParameterDependence> _parDep;

	std::vector<cadet::active> _dispersion;
	std::vector<cadet::active> _cellCenters;
	std::vector<cadet::active> _cellSizes;
	std::vector<cadet::active> _cellBounds;
};


/**
 * @brief Finite volume model of a cylinder shell in radial flow
 */
template <typename Reconstruction_t>
class RadialFiniteVolumeModel : public FiniteVolumeModel<Reconstruction_t>
{
public:

	typedef FiniteVolumeModel<Reconstruction_t> Base;

	RadialFiniteVolumeModel(int nComp, int nCol, int reconstrOrder, const ManufacturedSolution& solution)
		: Base(nComp, nCol, reconstrOrder, solution), _params{}
	{
		_params.u = solution.velocityCoefficient();
		_params.d_rad = this->_dispersion.data();
		_params.cellCenters = this->_cellCenters.data();
		_params.cellSizes = this->_cellSizes.data();
		_params.cellBounds = this->_cellBounds.data();
		_params.reconstructionDerivatives = this->_reconstrDerivatives.data();
		_params.reconstruction = &this->_reconstr;
		_params.stencilMemory = &this->_stencilMemory;
		_params.strideCell = nComp;
		_params.nComp = nComp;
		_params.nCol = nCol;
		_params.offsetToInlet = 0;
		_params.offsetToBulk = nComp;
		_params.parDep = this->_parDep.get();
		_params.gridEquidistant = true;
		_params.cellFaces = nullptr;
	}

protected:

	virtual int kernelResidual(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res)
	{
		return cadet::model::parts::convdisp::residualKernelRadial<double, double, double, Reconstruction_t, cadet::linalg::BandMatrix::RowIterator, true>(
			cadet::SimulationTime{time, static_cast<unsigned int>(secIdx)}, vecStateY, vecStateYdot, res, this->_jac.row(0), _params);
	}

	virtual double inletConvectionCoefficient() const CADET_NOEXCEPT
	{
		const int cell = this->inletCellIndex();
		return _params.u / (static_cast<double>(this->_cellCenters[cell]) * static_cast<double>(this->_cellSizes[cell]));
	}

	cadet::model::parts::convdisp::RadialFlowParameters<double, Reconstruction_t> _params;
};


/**
 * @brief Finite volume model of a conical frustum in axial flow
 */
template <typename Reconstruction_t>
class FrustumFiniteVolumeModel : public FiniteVolumeModel<Reconstruction_t>
{
public:

	typedef FiniteVolumeModel<Reconstruction_t> Base;

	FrustumFiniteVolumeModel(int nComp, int nCol, int reconstrOrder, const ManufacturedSolution& solution, double radiusInlet, double radiusOutlet)
		: Base(nComp, nCol, reconstrOrder, solution), _params{}
	{
		const double length = solution.outletCoordinate() - solution.inletCoordinate();
		const double slope = (radiusOutlet - radiusInlet) / length;

		std::vector<double> faces(nCol + 1, 0.0);
		std::vector<double> faceRadius(nCol + 1, 0.0);
		for (int i = 0; i <= nCol; ++i)
		{
			faces[i] = this->cellBound(i);
			faceRadius[i] = radiusInlet + slope * faces[i];
		}

		_faceRadiusSq = std::vector<cadet::active>(nCol + 1, 0.0);
		for (int i = 0; i <= nCol; ++i)
			_faceRadiusSq[i] = faceRadius[i] * faceRadius[i];

		// The volume of the frustum a cell spans, which is the measure the kernel divides its cell
		// balance by
		_cellVolume = std::vector<cadet::active>(nCol, 0.0);
		for (int i = 0; i < nCol; ++i)
		{
			const double left = faceRadius[i];
			const double right = faceRadius[i + 1];
			_cellVolume[i] = Pi * (faces[i + 1] - faces[i]) * (left * left + left * right + right * right) / 3.0;
		}

		prepareGeometryExactReconstruction(this->_reconstr, radiusInlet, slope, faces);

		_params.u = solution.velocityCoefficient();
		_params.colLength = length;
		_params.disp = this->_dispersion.data();
		_params.cellCenters = this->_cellCenters.data();
		_params.cellFaces = this->_cellBounds.data();
		_params.cellFaceRadiusSq = _faceRadiusSq.data();
		_params.cellVolume = _cellVolume.data();
		_params.reconstructionDerivatives = this->_reconstrDerivatives.data();
		_params.reconstruction = &this->_reconstr;
		_params.stencilMemory = &this->_stencilMemory;
		_params.strideCell = nComp;
		_params.nComp = nComp;
		_params.nCol = nCol;
		_params.offsetToInlet = 0;
		_params.offsetToBulk = nComp;
		_params.parDep = this->_parDep.get();
		_params.gridEquidistant = true;
		_params.gridFaces = nullptr;
	}

protected:

	virtual int kernelResidual(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res)
	{
		return cadet::model::parts::convdisp::residualKernelFrustum<double, double, double, Reconstruction_t, cadet::linalg::BandMatrix::RowIterator, true>(
			cadet::SimulationTime{time, static_cast<unsigned int>(secIdx)}, vecStateY, vecStateYdot, res, this->_jac.row(0), _params);
	}

	virtual double inletConvectionCoefficient() const CADET_NOEXCEPT
	{
		return Pi * _params.u / static_cast<double>(_cellVolume[this->inletCellIndex()]);
	}

	std::vector<cadet::active> _faceRadiusSq;
	std::vector<cadet::active> _cellVolume;
	cadet::model::parts::convdisp::FrustumFlowParameters<double, Reconstruction_t> _params;
};


/**
 * @brief Creates the parameter dependencies a transport operator asks for while it is configured
 */
class ParameterDependenceConfigHelper : public DummyConfigHelper
{
public:

	virtual cadet::model::IParameterParameterDependence* createParameterParameterDependence(const std::string& name) const
	{
		cadet::ParameterDependenceFactory factory;
		return factory.createParameterDependence(name);
	}

	virtual bool isValidParameterParameterDependence(const std::string& name) const { return true; }
};


/**
 * @brief Discontinuous Galerkin model driven by a manufactured solution
 * @details Drives the transport operator that every one-dimensional geometry with a varying cross
 *          section shares. It is configured from a parameter provider, so the geometry enters as the
 *          JSON that a unit operation would be given, see radialDgSetting() and frustumDgSetting().
 *
 *          Its degrees of freedom are point values at the interpolation nodes, which is why it is
 *          the pointwise source term of the manufactured solution that it subtracts.
 */
class DgModel : public ManufacturedSolutionModel
{
public:

	/**
	 * @param [in] setting JSON the transport operator is configured from
	 * @param [in] volumetricFlowRate Flow rate that belongs to the velocity coefficient of @p solution
	 */
	DgModel(int nComp, int polyDeg, int nElem, const ManufacturedSolution& solution, const std::string& setting, double volumetricFlowRate)
		: ManufacturedSolutionModel(nComp, solution), _nPoints((polyDeg + 1) * nElem),
		  _linearSolver(cadet::linalg::setLinearSolver("SparseLU"))
	{
		cadet::JsonParameterProvider jpp(setting);
		const ParameterDependenceConfigHelper helper;
		std::unordered_map<cadet::ParameterId, cadet::active*> parameters;

		_operator.configureModelDiscretization(jpp, helper, nComp, nElem, polyDeg, nComp);
		_operator.configure(0, jpp, parameters);
		_operator.setFlowRates(volumetricFlowRate, volumetricFlowRate, 1.0);

		// The operator places its interpolation nodes on a coordinate that starts at zero, while the
		// manufactured solution lives on the transport coordinate of the geometry
		_coordinates.resize(_nPoints);
		_operator.writeCoordinates(_coordinates.data());
		for (double& x : _coordinates)
			x += solution.inletCoordinate();

		std::vector<Eigen::Triplet<double>> tripletList;
		tripletList.reserve(_operator.nJacEntries(true));
		_operator.convDispJacPattern(tripletList, nComp);

		_jac.resize(numDofs(), numDofs());
		_jac.setFromTriplets(tripletList.begin(), tripletList.end());
		_jac.makeCompressed();
		_jacDisc = _jac;

		_linearSolver->analyzePattern(_jacDisc, nComp, numPureDofs());
	}

	virtual int numDofs() const CADET_NOEXCEPT { return _nComp * (_nPoints + 1); }

	virtual void notifyDiscontinuousSectionTransition(double t, int secIdx, double* vecStateY, double* vecStateYdot)
	{
		_operator.notifyDiscontinuousSectionTransition(t, static_cast<unsigned int>(secIdx), _jacInlet);
		ManufacturedSolutionModel::notifyDiscontinuousSectionTransition(t, secIdx, vecStateY, vecStateYdot);
	}

	virtual int residualWithJacobian(double time, int secIdx, double const* vecStateY, double const* vecStateYdot, double* res)
	{
		// Inlet block: c_i - c_in(t) = 0
		for (int comp = 0; comp < _nComp; ++comp)
			res[comp] = vecStateY[comp] - _solution.inlet(time);

		const int ret = _operator.residual(_dummyModel, time, static_cast<unsigned int>(secIdx), vecStateY, vecStateYdot, res, cadet::WithoutParamSensitivity{});

		_jac.coeffs().setZero();
		_operator.calcTransportJacobian(_dummyModel, time, static_cast<unsigned int>(secIdx), _jac, _jacInlet, _nComp, vecStateY);

		// Subtract the source term that makes the manufactured solution exact
		double* const resBulk = res + _nComp;
		for (int i = 0; i < _nPoints; ++i)
		{
			const double source = _solution.source(_coordinates[i], time);
			for (int comp = 0; comp < _nComp; ++comp)
				resBulk[_nComp * i + comp] -= source;
		}

		return ret;
	}

	virtual int linearSolve(double t, double alpha, double tol, double* rhs, double const* weight,
		double const* vecStateY, double const* vecStateYdot)
	{
		_jacDisc = _jac;
		_operator.addTimeDerivativeToJacobian(alpha, _jacDisc, _nComp);

		_linearSolver->factorize(_jacDisc, _nComp, numPureDofs());
		if (_linearSolver->info() != Eigen::Success)
			return 1;

		// The inlet DOFs solve themselves, their coupling into the bulk moves to the right hand side.
		// It reaches the nodes of the element the inlet feeds, which is the first one under forward
		// flow and the last one otherwise.
		const int nInletRows = static_cast<int>(_jacInlet.rows());
		const int offInlet = _operator.forwardFlow() ? 0 : (_nPoints - nInletRows) * _nComp;

		for (int comp = 0; comp < _nComp; ++comp)
		{
			for (int node = 0; node < nInletRows; ++node)
				rhs[_nComp + offInlet + node * _nComp + comp] -= _jacInlet(node, 0) * rhs[comp];
		}

		_linearSolver->solve(rhs + _nComp, numPureDofs());
		if (_linearSolver->info() != Eigen::Success)
			return 1;

		return 0;
	}

protected:

	virtual double exactBulkValue(int idx, double t) const CADET_NOEXCEPT
	{
		return _solution.value(_coordinates[idx], t);
	}

	int _nPoints;
	std::vector<double> _coordinates;

	DummyModel _dummyModel;
	cadet::model::parts::VariableCrossSectionConvectionDispersionOperatorBaseDG _operator;

	Eigen::SparseMatrix<double, Eigen::RowMajor> _jac;
	Eigen::SparseMatrix<double, Eigen::RowMajor> _jacDisc;
	Eigen::MatrixXd _jacInlet;
	std::unique_ptr<cadet::linalg::EigenSolverBase> _linearSolver;
};


/**
 * @brief Integrates a model over the test interval and returns its error
 */
SolutionError manufacturedSolutionError(ManufacturedSolutionModel& model)
{
	const double tEnd = 10.0;
	const int nSolutionTimes = 11;

	std::vector<double> solutionTimes(nSolutionTimes, 0.0);
	for (int i = 0; i < nSolutionTimes; ++i)
		solutionTimes[i] = tEnd * i / (nSolutionTimes - 1);

	cadet::test::TimeIntegrator sim;

	// The time integration is tightened well below the spatial error, so that the measured error is
	// the one of the discretization in space
	sim.configureTimeIntegrator(1e-10, 1e-12, 1e-6, 100000, 0.0);
	sim.setSectionTimes({0.0, tEnd});
	sim.setSolutionTimes(solutionTimes);
	sim.initializeModel(model);
	sim.integrate();

	return model.error();
}

/**
 * @brief Returns the order of convergence observed between the two finest of three grids
 */
double observedOrder(const std::vector<double>& error)
{
	return std::log(error[1] / error[2]) / std::log(2.0);
}

/**
 * @brief Checks that refining the grid reduces the error at the expected rate
 * @param [in] name Name of the section
 * @param [in] errorOf Error of the discretization on a grid of the given size
 * @param [in] resolution Sizes of three grids, each twice as fine as the one before
 * @param [in] expectedOrder Lower bound on the observed order of convergence
 */
void testOrderOfConvergence(const std::string& name, const std::function<double(int)>& errorOf, const std::vector<int>& resolution, double expectedOrder)
{
	SECTION(name)
	{
		std::vector<double> error;
		for (int n : resolution)
			error.push_back(errorOf(n));

		const double eoc = observedOrder(error);

		CAPTURE(error[0]);
		CAPTURE(error[1]);
		CAPTURE(error[2]);
		CAPTURE(eoc);

		CHECK(error[1] < error[0]);
		CHECK(error[2] < error[1]);
		CHECK(eoc > expectedOrder);
	}
}

/**
 * @brief Checks the order of a finite volume scheme and the order of its boundary closure
 * @details Away from the column ends the scheme converges at its own order, which @p expectedOrder
 *          bounds. The reconstruction at the ends falls back to a lower order, which costs those
 *          cells one order and leaves the error over all cells first order, see boundaryMargin().
 * @param [in] name Name of the section
 * @param [in] errorOf Errors of the discretization on a grid of the given size
 * @param [in] resolution Sizes of three grids, each twice as fine as the one before
 * @param [in] expectedOrder Lower bound on the observed order of convergence away from the ends
 */
void testFiniteVolumeOrder(const std::string& name, const std::function<SolutionError(int)>& errorOf, const std::vector<int>& resolution, double expectedOrder)
{
	SECTION(name)
	{
		std::vector<double> overall;
		std::vector<double> interior;
		for (int n : resolution)
		{
			const SolutionError error = errorOf(n);
			overall.push_back(error.overall);
			interior.push_back(error.interior);
		}

		const double eocInterior = observedOrder(interior);
		const double eocOverall = observedOrder(overall);

		CAPTURE(interior[0]);
		CAPTURE(interior[1]);
		CAPTURE(interior[2]);
		CAPTURE(eocInterior);
		CAPTURE(overall[0]);
		CAPTURE(overall[1]);
		CAPTURE(overall[2]);
		CAPTURE(eocOverall);

		CHECK(interior[2] < interior[1]);
		CHECK(overall[2] < overall[1]);
		CHECK(eocInterior > expectedOrder);
		CHECK(eocOverall > 0.9);
	}
}


/* ===================================================================================
 *   Settings
 * =================================================================================== */

const double CylinderHeight = 0.1;
const double InnerRadius = 1.0;
const double OuterRadius = 4.0;

const double FrustumLength = 3.0;
const double FrustumRadiusInlet = 2.0;
const double FrustumRadiusOutlet = 1.0;

//! Volumetric flow rate divided by the constant factor of the flow through area
const double VelocityCoefficient = 1.2732395447351628;

//! Large enough for the dispersive flux to leave a trace the discretization error does not hide
const double Dispersion = 1e-2;

const RadialManufacturedSolution& radialSolution()
{
	static const RadialManufacturedSolution solution(InnerRadius, OuterRadius, VelocityCoefficient, Dispersion);
	return solution;
}

const FrustumManufacturedSolution& frustumSolution()
{
	static const FrustumManufacturedSolution solution(FrustumLength, FrustumRadiusInlet, FrustumRadiusOutlet, VelocityCoefficient, Dispersion);
	return solution;
}

/**
 * @brief Returns the DG setting of the radial geometry
 * @details The default flow direction of a radial column runs from the outer to the inner radius,
 *          and the setting reverses it so that both discretizations are fed at the inner radius.
 */
std::string radialDgSetting()
{
	return R"json({
		"GEOMETRY": "CYLINDER_ANNULUS",
		"CROSS_SECTION_AREA_OUTER": )json" + std::to_string(2.0 * Pi * CylinderHeight * OuterRadius) + R"json(,
		"CYLINDER_HEIGHT": )json" + std::to_string(CylinderHeight) + R"json(,
		"BED_LENGTH": )json" + std::to_string(OuterRadius - InnerRadius) + R"json(,
		"COL_DISPERSION": )json" + std::to_string(Dispersion) + R"json(,
		"FLOW_DIRECTION": -1.0,
		"discretization": {}
	})json";
}

std::string frustumDgSetting()
{
	return R"json({
		"GEOMETRY": "CONICAL_FRUSTUM",
		"CROSS_SECTION_AREA_LARGE_END": )json" + std::to_string(Pi * FrustumRadiusInlet * FrustumRadiusInlet) + R"json(,
		"CROSS_SECTION_AREA_SMALL_END": )json" + std::to_string(Pi * FrustumRadiusOutlet * FrustumRadiusOutlet) + R"json(,
		"BED_LENGTH": )json" + std::to_string(FrustumLength) + R"json(,
		"COL_DISPERSION": )json" + std::to_string(Dispersion) + R"json(,
		"FLOW_DIRECTION": 1.0,
		"discretization": {}
	})json";
}

/**
 * @brief Returns the errors of a finite volume discretization of the radial geometry
 */
template <typename Reconstruction_t>
SolutionError radialFiniteVolumeError(int reconstrOrder, int nCol)
{
	RadialFiniteVolumeModel<Reconstruction_t> model(1, nCol, reconstrOrder, radialSolution());
	return manufacturedSolutionError(model);
}

/**
 * @brief Returns the errors of a finite volume discretization of the frustum geometry
 */
template <typename Reconstruction_t>
SolutionError frustumFiniteVolumeError(int reconstrOrder, int nCol)
{
	FrustumFiniteVolumeModel<Reconstruction_t> model(1, nCol, reconstrOrder, frustumSolution(), FrustumRadiusInlet, FrustumRadiusOutlet);
	return manufacturedSolutionError(model);
}

/**
 * @brief Runs the reconstruction schemes of a finite volume kernel through testFiniteVolumeOrder()
 * @details WENO of order r reconstructs the cell face values to order 2r-1, Koren to order 2. The
 *          dispersive flux is a central difference of cell averages, which holds the scheme at
 *          second order no matter how high that is. Only the first order variant is slower.
 */
void testFiniteVolumeOrders(SolutionError (*wenoError)(int, int), SolutionError (*korenError)(int, int))
{
	const std::vector<int> resolution = { 100, 200, 400 };

	testFiniteVolumeOrder("WENO order 1", [=](int nCol) { return wenoError(1, nCol); }, resolution, 0.9);
	testFiniteVolumeOrder("WENO order 2", [=](int nCol) { return wenoError(2, nCol); }, resolution, 1.8);
	testFiniteVolumeOrder("WENO order 3", [=](int nCol) { return wenoError(3, nCol); }, resolution, 1.8);
	testFiniteVolumeOrder("Koren", [=](int nCol) { return korenError(2, nCol); }, resolution, 1.8);
}

} // namespace


TEST_CASE("Radial flow FV kernel converges to a manufactured solution", "[RadialKernel],[Manufactured],[FV],[Simulation],[CI]")
{
	testFiniteVolumeOrders(&radialFiniteVolumeError<cadet::Weno>, &radialFiniteVolumeError<cadet::HighResolutionKoren>);
}

TEST_CASE("Radial flow DG operator converges to a manufactured solution", "[RadialKernel],[Manufactured],[DG],[Simulation],[CI]")
{
	// A DG discretization of polynomial degree P is of order P + 1 and reaches it in the dispersive
	// term as well, where the finite volume scheme is held at second order. Its elements need no
	// stencil beyond their neighbours, so the order holds up to the column ends and the error over
	// all nodes is bounded directly. The observed rate is 5.3
	const auto errorOf = [](int nElem)
		{
			DgModel model(1, 4, nElem, radialSolution(), radialDgSetting(), 2.0 * Pi * CylinderHeight * VelocityCoefficient);
			return manufacturedSolutionError(model).overall;
		};

	testOrderOfConvergence("P = 4", errorOf, { 4, 8, 16 }, 4.5);
}

TEST_CASE("Frustum FV kernel converges to a manufactured solution", "[FrustumKernel],[Manufactured],[FV],[Simulation],[CI]")
{
	testFiniteVolumeOrders(&frustumFiniteVolumeError<cadet::Weno>, &frustumFiniteVolumeError<cadet::HighResolutionKoren>);
}

TEST_CASE("Frustum DG operator converges to a manufactured solution", "[FrustumKernel],[Manufactured],[DG],[Simulation],[CI]")
{
	const auto errorOf = [](int nElem)
		{
			DgModel model(1, 4, nElem, frustumSolution(), frustumDgSetting(), Pi * VelocityCoefficient);
			return manufacturedSolutionError(model).overall;
		};

	testOrderOfConvergence("P = 4", errorOf, { 4, 8, 16 }, 4.5);
}

