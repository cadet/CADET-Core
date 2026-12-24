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

#include "model/parts/ConvectionDispersionOperatorDG.hpp"
#include "cadet/Exceptions.hpp"

#include "ParamReaderHelper.hpp"
#include "AdUtils.hpp"
#include "SimulationTypes.hpp"
#include "model/ParameterDependence.hpp"
#include "SensParamUtil.hpp"
#include "ConfigurationHelper.hpp"
#include "ParamReaderHelper.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <cstring>

namespace cadet
{

namespace model
{

namespace parts
{

namespace
{
	/**
	 * @brief Checks the entries of COL_DISPERSION against its documented range
	 * @details A negative dispersion coefficient turns the diffusion term into a backward heat
	 *          equation, which is ill-posed, so it is rejected rather than integrated.
	 * @param [in] colDispersion Values read from the field
	 */
	inline void checkColDispersion(const std::vector<active>& colDispersion)
	{
		for (std::size_t i = 0; i < colDispersion.size(); ++i)
		{
			const double val = static_cast<double>(colDispersion[i]);
			if (val < 0.0)
				throw InvalidParameterException("Field COL_DISPERSION has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(val));
		}
	}
}

/**
 * @brief Creates an AxialConvectionDispersionOperatorBaseCollocationDG
 */
AxialConvectionDispersionOperatorBaseCollocationDG::AxialConvectionDispersionOperatorBaseCollocationDG() :
	_DGjacAxDispBlocks(nullptr), _auxState(nullptr), _subsState(nullptr), _curDir(1.0), _dispersionDep(nullptr)
{
}

AxialConvectionDispersionOperatorBaseCollocationDG::~AxialConvectionDispersionOperatorBaseCollocationDG() CADET_NOEXCEPT
{
	if (_dispersionDep)
		delete _dispersionDep;

	delete[] _DGjacAxDispBlocks;
	delete[] _auxState;
	delete[] _subsState;
}

/**
 * @brief Reads parameters and allocates memory
 * @details Has to be called once before the operator is used.
 * @param [in] paramProvider Parameter provider for reading parameters
 * @param [in] helper Configures parameter dependencies
 * @param [in] nComp Number of components
 * @param [in] nElem Number of axial elements
 * @param [in] polyDeg Polynomial degree of DG approach
 * @param [in] strideNode node stride in state vector
 * @return @c true if configuration went fine, @c false otherwise
 */
bool AxialConvectionDispersionOperatorBaseCollocationDG::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, unsigned int nComp, unsigned int nElem, unsigned int polyDeg, unsigned int strideNode)
{
	const bool firstConfigCall = _auxState == nullptr; // used to not multiply allocate memory

	_nComp = nComp;
	_nElem = nElem;
	_polyDeg = polyDeg;
	_nNodes = _polyDeg + 1u;
	_nPoints = _nNodes * _nElem;
	_strideNode = strideNode;
	_strideElem = _nNodes * strideNode;

	/* Allocate space for DG discretization operations */
	_nodes.resize(_nNodes);
	_nodes.setZero();
	_invWeights.resize(_nNodes);
	_invWeights.setZero();
	_polyDerM.resize(_nNodes, _nNodes);
	_polyDerM.setZero();

	if (firstConfigCall)
		_auxState = new active[_nPoints];
	if (firstConfigCall)
		_subsState = new active[_nPoints];
	for (int i = 0; i < _nPoints; i++) {
		_auxState[i] = 0.0;
		_subsState[i] = 0.0;
	}
	_boundary.setZero();
	_surfaceFlux.resize(_nElem + 1u);
	_surfaceFlux.setZero();

	_newStaticJac = true;

	dgtoolbox::lglNodesWeights(_polyDeg, _nodes, _invWeights, true);
	_polyDerM = dgtoolbox::derivativeMatrix(_polyDeg, _nodes);

	if (paramProvider.exists("COL_DISPERSION_DEP"))
	{
		const std::string paramDepName = paramProvider.getString("COL_DISPERSION_DEP");
		_dispersionDep = helper.createParameterParameterDependence(paramDepName);
		if (!_dispersionDep)
			throw InvalidParameterException("Unknown parameter dependence " + paramDepName + " in COL_DISPERSION_DEP");

		_dispersionDep->configureModelDiscretization(paramProvider);
	}
	else
		_dispersionDep = helper.createParameterParameterDependence("CONSTANT_ONE");

	// The elements of a DG discretization are of equal extent. The cross section area of a
	// cylinder is constant, so elements of equal volume are elements of equal extent and
	// EQUIVOLUME asks for that same grid; anything else would have to be built.
	paramProvider.pushScope("discretization");
	const GridType gridType = readGridType(paramProvider, "", "for the column bulk");
	paramProvider.popScope();

	if (gridType == GridType::UserDefined)
		rejectUnimplementedGrid(gridType, "", "for a DG discretized column bulk");

	return true;
}

/**
 * @brief Reads model parameters
 * @details Only reads parameters that do not affect model structure (e.g., discretization).
 * @param [in] unitOpIdx Unit operation id of the owning unit operation model
 * @param [in] paramProvider Parameter provider for reading parameters
 * @param [out] parameters Map in which local parameters are inserted
 * @return @c true if configuration went fine, @c false otherwise
 */
bool AxialConvectionDispersionOperatorBaseCollocationDG::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters)
{
	const bool firstConfigCall = _DGjacAxDispBlocks == nullptr; // used to not multiply allocate memory

	// Read geometry parameters
	_bedLength = paramProvider.getDouble("BED_LENGTH");
	if (!(_bedLength > 0.0))
		throw InvalidParameterException("Field BED_LENGTH has to be positive, but is " + std::to_string(static_cast<double>(_bedLength)));

	/* compute dispersion jacobian blocks(without parameters except element spacing, i.e. static entries) */
	// we only need unique dispersion blocks, which are given by elements 1, 2, nElem for inexact integration DG and by elements 1, 2, 3, nElem-1, nElem for eaxct integration DG
	// note that convection jacobian block is computed in notifyDiscontinuousSectionTransition() since this block needs to be recomputed when flow direction changes
	if (firstConfigCall)
		_DGjacAxDispBlocks = new Eigen::MatrixXd[std::min(_nElem, 3u)];
	_DGjacAxDispBlocks[0] = DGjacobianDispBlock(1);
	if (_nElem > 1)
		_DGjacAxDispBlocks[1] = DGjacobianDispBlock(2);
	if (_nElem > 2)
		_DGjacAxDispBlocks[2] = DGjacobianDispBlock(_nElem);

	_crossSection = paramProvider.getDouble("CROSS_SECTION_AREA");
	if (!(_crossSection > 0.0))
		throw InvalidParameterException("Field CROSS_SECTION_AREA has to be positive, but is " + std::to_string(static_cast<double>(_crossSection)));

	// Read section dependent parameters (transport)
	_dir.clear();
	_dir = readFlowDirection(paramProvider, unitOpIdx);

	readScalarParameterOrArray(_colDispersion, paramProvider, "COL_DISPERSION", 1);
	checkColDispersion(_colDispersion);

	// The values are expanded over the components below, so the given length is kept for the mode check
	_dispersionGivenLength = _colDispersion.size();
	_dispersionMultiplexGiven = paramProvider.exists("COL_DISPERSION_MULTIPLEX");
	if (_dispersionMultiplexGiven)
	{
		const int mode = paramProvider.getInt("COL_DISPERSION_MULTIPLEX");
		if ((mode < 0) || (mode > 3))
			throw InvalidParameterException("Field COL_DISPERSION_MULTIPLEX has to be in {0, 1, 2, 3}, but is " + std::to_string(mode));

		if (mode == 0)
			// Comp-indep, sec-indep
			_dispersionCompIndep = true;
		else if (mode == 1)
			// Comp-dep, sec-indep
			_dispersionCompIndep = false;
		else if (mode == 2)
			// Comp-indep, sec-dep
			_dispersionCompIndep = true;
		else if (mode == 3)
			// Comp-dep, sec-dep
			_dispersionCompIndep = false;

		if (!_dispersionCompIndep && (_colDispersion.size() % _nComp != 0))
			throw InvalidParameterException("Number of elements in field COL_DISPERSION is not a positive multiple of NCOMP (" + std::to_string(_nComp) + ")");
		if ((mode == 0) && (_colDispersion.size() != 1))
			throw InvalidParameterException("Number of elements in field COL_DISPERSION inconsistent with COL_DISPERSION_MULTIPLEX (should be 1)");
		if ((mode == 1) && (_colDispersion.size() != _nComp))
			throw InvalidParameterException("Number of elements in field COL_DISPERSION inconsistent with COL_DISPERSION_MULTIPLEX (should be " + std::to_string(_nComp) + ")");
	}
	else
	{
		// Infer component dependence of COL_DISPERSION:
		//   size not divisible by NCOMP, or only one component -> component independent
		_dispersionCompIndep = (_nComp == 1) || ((_colDispersion.size() % _nComp) != 0);
	}

	// Expand _colDispersion to make it component dependent
	if (_dispersionCompIndep)
	{
		std::vector<active> expanded(_colDispersion.size() * _nComp);
		for (std::size_t i = 0; i < _colDispersion.size(); ++i)
			std::fill(expanded.begin() + i * _nComp, expanded.begin() + (i + 1) * _nComp, _colDispersion[i]);

		_colDispersion = std::move(expanded);
	}

	if (_dispersionDep)
	{
		if (!_dispersionDep->configure(paramProvider, unitOpIdx, ParTypeIndep, BoundStateIndep, "COL_DISPERSION_DEP"))
			throw InvalidParameterException("Failed to configure dispersion parameter dependency (COL_DISPERSION_DEP)");
	}

	// Add parameters to map
	if (_dispersionCompIndep)
	{
		if (_colDispersion.size() > _nComp)
		{
			// Register only the first item in each section
			for (std::size_t i = 0; i < _colDispersion.size() / _nComp; ++i)
				parameters[makeParamId(hashString("COL_DISPERSION"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, i)] = &_colDispersion[i * _nComp];
		}
		else
		{
			// We have only one parameter
			parameters[makeParamId(hashString("COL_DISPERSION"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_colDispersion[0];
		}
	}

	// With a single component the component-dependent id addresses the same values,
	// so it is registered as well and both spellings keep working
	if (!_dispersionCompIndep || (_nComp == 1))
		registerParam2DArray(parameters, _colDispersion, [=](bool multi, unsigned int sec, unsigned int comp) { return makeParamId(hashString("COL_DISPERSION"), unitOpIdx, comp, ParTypeIndep, BoundStateIndep, ReactionIndep, multi ? sec : SectionIndep); }, _nComp);

	parameters[makeParamId(hashString("VELOCITY"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_curVelocity;
	parameters[makeParamId(hashString("BED_LENGTH"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_bedLength;
	parameters[makeParamId(hashString("CROSS_SECTION_AREA"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_crossSection;

	return true;
}

double AxialConvectionDispersionOperatorBaseCollocationDG::effectiveDispersion(const int secIdx, const int comp) const CADET_NOEXCEPT
{
	const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);
	if (!_dispersionDep)
		return baseDispersion;

	return baseDispersion * _dispersionDep->getValue(ColumnPosition{ 0.0, 0.0, 0.0 }, comp, ParTypeIndep, BoundStateIndep, static_cast<double>(_curVelocity));
}

/**
 * @brief Notifies the operator that a discontinuous section transition is in progress
 * @details In addition to changing flow direction internally, if necessary, the function returns whether
 *          the flow direction has changed.
 * @param [in] t Current time point
 * @param [in] secIdx Index of the new section that is about to be integrated
 * @return @c true if flow direction has changed, otherwise @c false
 */
/**
 * @brief Checks the parameters that are given per section against the number of sections
 * @param [in] nSections Number of sections
 * @param [in] unitOpIdx Index of the owning unit operation
 */
void AxialConvectionDispersionOperatorBaseCollocationDG::checkSectionDependentParameters(unsigned int nSections, UnitOpIdx unitOpIdx) const
{
	checkSectionDependentField("COL_DISPERSION", _colDispersion.size(), _nComp, nSections);
	checkAmbiguousMultiplexField("COL_DISPERSION", _dispersionGivenLength, _dispersionMultiplexGiven, {{"component", _nComp}, {"section", nSections}});
	validateFlowDirectionSections(_dir, 1u, nSections, unitOpIdx);
}

bool AxialConvectionDispersionOperatorBaseCollocationDG::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx, MatrixXd& jacInlet)
{
	_curSection = secIdx;
	_newStaticJac = true;

	// setFlowRates() was called before, applying the flow direction _curDir of the previous section.
	// Correct the sign if the new section flows the other way, and remember the new direction so that
	// the setFlowRates() calls of this section (dynamic flow rates) sign the velocity correctly.
	const double curDir = sectionFlowDirection(_dir, secIdx);
	const bool changedDirection = secIdx > 0 ? (sectionFlowDirection(_dir, secIdx - 1) * curDir < 0) : false;
	if (_curDir * curDir < 0.0)
		_curVelocity *= -1.0;

	_curDir = curDir;

	 // recompute convection jacobian block, which depends on flow direction
	_DGjacAxConvBlock = DGjacobianConvBlock();

	if (jacInlet.size() == 0) // initialize inlet Jacobian if not already done
		jacInlet = Eigen::MatrixXd::Zero(1, 1);

	if (_curVelocity >= 0.0) // forward flow upwind convection
		jacInlet(0, 0) = static_cast<double>(_curVelocity) * _DGjacAxConvBlock(0, 0); // only first node depends on inlet concentration
	else // backward flow upwind convection
		jacInlet(0, 0) = static_cast<double>(_curVelocity) * _DGjacAxConvBlock(_DGjacAxConvBlock.rows() - 1, _DGjacAxConvBlock.cols() - 1); // only last node depends on inlet concentration

	return changedDirection;
}

/**
 * @brief Sets the flow rates for the current time section
 * @details The flow rates may change due to valve switches.
 * @param [in] in Total volumetric inlet flow rate
 * @param [in] out Total volumetric outlet flow rate
 * @param [in] colPorosity Porosity used for computing interstitial velocity from volumetric flow rate
 */
void AxialConvectionDispersionOperatorBaseCollocationDG::setFlowRates(const active& in, const active& out, const active& colPorosity) CADET_NOEXCEPT
{
	// Dynamic flow rates call this within a time section, so the flow direction of the current
	// section has to be applied here. It is set by notifyDiscontinuousSectionTransition().
	_curVelocity = _curDir * in / (_crossSection * colPorosity);
}

/**
 * @brief Computes the residual of the transport equations
 * @param [in] model Model that owns the operator
 * @param [in] t Current time point
 * @param [in] secIdx Index of the current section
 * @param [in] y Pointer to unit operation's state vector
 * @param [in] yDot Pointer to unit operation's time derivative state vector
 * @param [out] res Pointer to unit operation's residual vector
 * @param [in] jac Matrix that holds the Jacobian
 * @return @c 0 on success, @c -1 on non-recoverable error, and @c +1 on recoverable error
 */
int AxialConvectionDispersionOperatorBaseCollocationDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, double* res, Eigen::SparseMatrix<double, Eigen::RowMajor>& jac)
{
	//// Reset Jacobian but keep pattern
	//double* val = jac.valuePtr();
	//for (unsigned int entry = 0; entry < jac.nonZeros(); val++)
	//	val[0] = 0.0;

	linalg::BandedEigenSparseRowIterator jacIt(jac, 0);

	return residualImpl<double, double, double, linalg::BandedEigenSparseRowIterator, true>(model, t, secIdx, y, yDot, res, jacIt);
}

int AxialConvectionDispersionOperatorBaseCollocationDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, double* res, WithoutParamSensitivity)
{
	return residualImpl<double, double, double, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

int AxialConvectionDispersionOperatorBaseCollocationDG::residual(const IModel& model, double t, unsigned int secIdx, active const* y, double const* yDot, active* res, WithoutParamSensitivity)
{
	return residualImpl<active, active, double, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

int AxialConvectionDispersionOperatorBaseCollocationDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, active* res, Eigen::SparseMatrix<double, Eigen::RowMajor>& jac)
{
	// todo include jacobian in convDisp operator
	//// Reset Jacobian but keep pattern
	//double* val = jac.valuePtr();
	//for (unsigned int entry = 0; entry < jac.nonZeros(); val++)
	//	val[0] = 0.0;

	linalg::BandedEigenSparseRowIterator jacIt(jac, 0);

	return residualImpl<double, active, active, linalg::BandedEigenSparseRowIterator, true>(model, t, secIdx, y, yDot, res, jacIt);
}

int AxialConvectionDispersionOperatorBaseCollocationDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, active* res, WithParamSensitivity)
{
	return residualImpl<double, active, active, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

int AxialConvectionDispersionOperatorBaseCollocationDG::residual(const IModel& model, double t, unsigned int secIdx, active const* y, double const* yDot, active* res, WithParamSensitivity)
{
	return residualImpl<active, active, active, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

template <typename StateType, typename ResidualType, typename ParamType, typename RowIteratorType, bool wantJac>
int AxialConvectionDispersionOperatorBaseCollocationDG::residualImpl(const IModel& model, double t, unsigned int secIdx, StateType const* y, double const* yDot, ResidualType* res, RowIteratorType jacBegin)
{
	for (unsigned int comp = 0; comp < _nComp; comp++) {

		// create Eigen objects
		Eigen::Map<const Vector<StateType, Dynamic>, 0, InnerStride<Dynamic>> _C(y + offsetC() + comp, _nPoints, InnerStride<Dynamic>(_strideNode));
		Eigen::Map<Vector<ResidualType, Dynamic>, 0, InnerStride<Dynamic>> _resC(res + offsetC() + comp, _nPoints, InnerStride<Dynamic>(_strideNode));
		Eigen::Map<Vector<ResidualType, Dynamic>, 0, InnerStride<>> _h(reinterpret_cast<ResidualType*>(_subsState), _nPoints, InnerStride<>(1));
		Eigen::Map<Vector<StateType, Dynamic>, 0, InnerStride<>> _g(reinterpret_cast<StateType*>(_auxState), _nPoints, InnerStride<>(1));

		// Add time derivative to bulk residual
		if (yDot)
		{
			Eigen::Map<const VectorXd, 0, InnerStride<Dynamic>> _Cdot(yDot + offsetC() + comp, _nPoints, InnerStride<Dynamic>(_strideNode));
			_resC = _Cdot.template cast<ResidualType>();
		}
		else
			_resC.setZero();

		const ParamType u = static_cast<ParamType>(_curVelocity);
		// Apply the (velocity dependent) COL_DISPERSION_DEP factor. This geometry has a constant
		// cross section and hence a constant interstitial velocity, so the resulting coefficient is
		// still constant along the column and can be evaluated once per component. Without a
		// dependence configured, _dispersionDep is CONSTANT_ONE and this is a no-op.
		const ParamType d_ax = static_cast<ParamType>(getSectionDependentSlice(_colDispersion, _nComp, secIdx)[comp])
			* _dispersionDep->getValue(ColumnPosition{ 0.0, 0.0, 0.0 }, comp, ParTypeIndep, BoundStateIndep, u);

		// ===================================//
		// reset cache                        //
		// ===================================//

		_h.setZero();
		_g.setZero();
		_boundary[0] = y[comp]; // copy inlet DOFs to ghost node

		// ======================================//
		// solve auxiliary system g = d c / d x  //
		// ======================================//

		 // DG volume integral in strong form
		volumeIntegral<StateType, StateType>(_C, _g);

		// calculate numerical flux values c*
		InterfaceFluxAuxiliary<StateType>(y + offsetC() + comp, _strideNode, _strideElem);

		// DG surface integral in strong form
		surfaceIntegral<StateType, StateType>(y + offsetC() + comp, &_g[0], _strideNode, _strideElem, 1u, _nNodes);

		// ======================================//
		// solve main equation RHS  d h / d x    //
		// ======================================//

		// calculate the substitute h(g(c), c) and apply inverse mapping jacobian (reference space)
		const ParamType invMapping = 2.0 / static_cast<ParamType>(deltaZ());
		_h = invMapping * (-u * _C + d_ax * (-invMapping) * _g).template cast<ResidualType>();

		// DG volume integral in strong form
		volumeIntegral<ResidualType, ResidualType>(_h, _resC);

		// update boundary values for auxiliary variable g (solid wall)
		calcBoundaryValues<StateType>();

		// calculate numerical flux values h*
		InterfaceFlux<StateType, ParamType>(y + offsetC() + comp, d_ax);

		// DG surface integral in strong form
		surfaceIntegral<ResidualType, ResidualType>(&_h[0], res + offsetC() + comp,
			1u, _nNodes, _strideNode, _strideElem);
	}

	return 0;
}
/**
* @brief analytically calculates the (static) state jacobian
* @return 1 if jacobain estimation fits the predefined pattern of the jacobian, 0 if not.
*/
template <typename StateType>
int AxialConvectionDispersionOperatorBaseCollocationDG::calcTransportJacobian(const IModel&, double t, unsigned int secIdx, linalg::JacobianMatrixView jacobian, Eigen::MatrixXd& jacInlet, const int bulkOffset, const StateType* const y)
{
	calcConvDispCollocationDGSEMJacobian(jacobian, jacInlet, bulkOffset);

	return jacobian.isCompressed();
}

int AxialConvectionDispersionOperatorBaseCollocationDG::calcTransportJacobian(const IModel& model, double t, unsigned int secIdx, linalg::JacobianMatrixView jacobian, Eigen::MatrixXd& jacInlet, int bulkOffset, double const* y)
{
	return calcTransportJacobian<double>(model, t, secIdx, jacobian, jacInlet, bulkOffset, y);
}

int AxialConvectionDispersionOperatorBaseCollocationDG::calcTransportJacobian(const IModel& model, double t, unsigned int secIdx, linalg::JacobianMatrixView jacobian, Eigen::MatrixXd& jacInlet, int bulkOffset, active const* y)
{
	return calcTransportJacobian<active>(model, t, secIdx, jacobian, jacInlet, bulkOffset, y);
}

/**
 * @brief calculates the number of entris for the DG convection dispersion jacobian
 * @note only dispersion entries are relevant for jacobian NNZ as the convection entries are a subset of these
 */
unsigned int AxialConvectionDispersionOperatorBaseCollocationDG::nJacEntries(bool pureNNZ) const CADET_NOEXCEPT
{
	if (pureNNZ)
		return _nComp * (_nElem * _nNodes * _nNodes + 8u * _nNodes); // dispersion entries
	
	return _nComp * _nNodes * _nNodes + 1u // convection entries
		+ _nComp * (_nElem * _nNodes * _nNodes + 8u * _nNodes); // dispersion entries
}
void model::parts::AxialConvectionDispersionOperatorBaseCollocationDG::convDispJacPattern(std::vector<T>& tripletList, const int bulkOffset) const
{
	ConvDispCollocationPattern(tripletList, bulkOffset);
}
/**
 * @brief Multiplies the time derivative Jacobian @f$ \frac{\partial F}{\partial \dot{y}}\left(t, y, \dot{y}\right) @f$ with a given vector
 * @details The operation @f$ z = \frac{\partial F}{\partial \dot{y}} x @f$ is performed.
 *          The matrix-vector multiplication is performed matrix-free (i.e., no matrix is explicitly formed).
 *          
 *          Note that this function only performs multiplication with the Jacobian of the (axial) transport equations.
 *          The input vectors are assumed to point to the beginning (including inlet DOFs) of the respective unit operation's arrays.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] sDot Vector @f$ x @f$ that is transformed by the Jacobian @f$ \frac{\partial F}{\partial \dot{y}} @f$
 * @param [out] ret Vector @f$ z @f$ which stores the result of the operation
 */
void AxialConvectionDispersionOperatorBaseCollocationDG::multiplyWithDerivativeJacobian(const SimulationTime& simTime, double const* sDot, double* ret) const
{
	double* localRet = ret + offsetC();
	double const* localSdot = sDot + offsetC();
	const int gapelement = strideColNode() - static_cast<int>(_nComp) * strideColComp();

	for (unsigned int i = 0; i < _nPoints; ++i, localRet += gapelement, localSdot += gapelement)
	{
		for (unsigned int j = 0; j < _nComp; ++j, ++localRet, ++localSdot)
		{
			*localRet = (*localSdot);
		}
	}
}

/**
 * @brief Adds the derivatives with respect to @f$ \dot{y} @f$ of @f$ F(t, y, \dot{y}) @f$ to the Jacobian
 * @details This functions computes 
 *          @f[ \begin{align*} \text{_jacCdisc} = \text{_jacCdisc} + \alpha \frac{\partial F}{\partial \dot{y}}. \end{align*} @f]
 *          The factor @f$ \alpha @f$ is useful when constructing the linear system in the time integration process.
 * @param [in] alpha Factor in front of @f$ \frac{\partial F}{\partial \dot{y}} @f$
 */
void AxialConvectionDispersionOperatorBaseCollocationDG::addTimeDerivativeToJacobian(double alpha, Eigen::SparseMatrix<double, Eigen::RowMajor>& jacDisc, unsigned int blockOffset) const
{
	addTimeDerivativeToJacobianImpl(alpha, linalg::BandedEigenSparseRowIterator(jacDisc, blockOffset));
}

void AxialConvectionDispersionOperatorBaseCollocationDG::addTimeDerivativeToJacobian(double alpha, linalg::FactorizableBandMatrix& jacDisc) const
{
	addTimeDerivativeToJacobianImpl(alpha, jacDisc.row(0));
}

unsigned int AxialConvectionDispersionOperatorBaseCollocationDG::jacobianLowerBandwidth() const CADET_NOEXCEPT
{
	// @todo use more efficient seed vectors. currently, we treat the jacobian as banded, but the pattern is actually more sparse when multiple components are considered
	// (note that active type directions are limited)
	// We have a specific jacobian structure for the collocation DG scheme:
	// 2 * N_n * (N_c + N_q) + 1 = total bandwidth (main diagonal entries maximally depend on the next and last N_n liquid phase entries of same component)
	return _nNodes * strideColNode();
}

unsigned int AxialConvectionDispersionOperatorBaseCollocationDG::jacobianUpperBandwidth() const CADET_NOEXCEPT
{
	return jacobianLowerBandwidth();
}

bool AxialConvectionDispersionOperatorBaseCollocationDG::setParameter(const ParameterId& pId, double value)
{
	// Check if parameter is in parameter dependence of column dispersion coefficient
	if (_dispersionDep)
	{
		if (_dispersionDep->hasParameter(pId))
		{
			_dispersionDep->setParameter(pId, value);
			return true;
		}
	}

	// We only need to do something if COL_DISPERSION is component independent
	if (!_dispersionCompIndep)
		return false;

	if ((pId.name != hashString("COL_DISPERSION")) || (pId.component != CompIndep) || (pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep) || (pId.particleType != ParTypeIndep))
		return false;

	if (_colDispersion.size() > _nComp)
	{
		// Section dependent
		if (pId.section == SectionIndep)
			return false;

		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[pId.section * _nComp + i].setValue(value);
	}
	else
	{
		// Section independent
		if (pId.section != SectionIndep)
			return false;

		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[i].setValue(value);
	}

	return true;
}

bool AxialConvectionDispersionOperatorBaseCollocationDG::setSensitiveParameterValue(const std::unordered_set<active*>& sensParams, const ParameterId& pId, double value)
{
	// Check if parameter is in parameter dependence of column dispersion coefficient
	if (_dispersionDep)
	{
		active* const param = _dispersionDep->getParameter(pId);
		if (param)
		{
			param->setValue(value);
			return true;
		}
	}

	// We only need to do something if COL_DISPERSION is component independent
	if (!_dispersionCompIndep)
		return false;

	if ((pId.name != hashString("COL_DISPERSION")) || (pId.component != CompIndep) || (pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep) || (pId.particleType != ParTypeIndep))
		return false;

	if (_colDispersion.size() > _nComp)
	{
		// Section dependent
		if (pId.section == SectionIndep)
			return false;

		if (!contains(sensParams, &_colDispersion[pId.section * _nComp]))
			return false;

		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[pId.section * _nComp + i].setValue(value);
	}
	else
	{
		// Section independent
		if (pId.section != SectionIndep)
			return false;

		if (!contains(sensParams, &_colDispersion[0]))
			return false;

		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[i].setValue(value);
	}

	return true;
}

bool AxialConvectionDispersionOperatorBaseCollocationDG::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
{
	// Check if parameter is in parameter dependence of column dispersion coefficient
	if (_dispersionDep)
	{
		active* const param = _dispersionDep->getParameter(pId);
		if (param)
		{
			param->setADValue(adDirection, adValue);
			return true;
		}
	}

	// We only need to do something if COL_DISPERSION is component independent
	if (!_dispersionCompIndep)
		return false;

	if ((pId.name != hashString("COL_DISPERSION")) || (pId.component != CompIndep) || (pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep) || (pId.particleType != ParTypeIndep))
		return false;

	if (_colDispersion.size() > _nComp)
	{
		// Section dependent
		if (pId.section == SectionIndep)
			return false;

		sensParams.insert(&_colDispersion[pId.section * _nComp]);
		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[pId.section * _nComp + i].setADValue(adDirection, adValue);
	}
	else
	{
		// Section independent
		if (pId.section != SectionIndep)
			return false;

		sensParams.insert(&_colDispersion[0]);
		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[i].setADValue(adDirection, adValue);
	}

	return true;
}

VariableCrossSectionConvectionDispersionOperatorBaseDG::VariableCrossSectionConvectionDispersionOperatorBaseDG()
	: _colPorosityProfile(nullptr), _axiallyConstantPorosity(true), _auxState(nullptr), _subsState(nullptr),
	// configure() builds the operators before a flow rate is set, i.e. with a flow rate of zero
	_operatorQOverEps(0.0), _curFwdFlow(true), _curSection(0), _dispersionDep(nullptr)
{
}

VariableCrossSectionConvectionDispersionOperatorBaseDG::~VariableCrossSectionConvectionDispersionOperatorBaseDG() CADET_NOEXCEPT
{
	if (_dispersionDep)
		delete _dispersionDep;
	delete[] _auxState;
	delete[] _subsState;
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, unsigned int nComp, unsigned int nElem, unsigned int polyDeg, unsigned int strideNode)
{
	const bool firstConfigCall = (_auxState == nullptr);

	_nComp = nComp;
	_nElem = nElem;
	_polyDeg = polyDeg;
	_nNodes = _polyDeg + 1u;
	_nPoints = _nNodes * _nElem;
	_strideNode = strideNode;
	_strideElem = _nNodes * strideNode;

	// Read frustum geometry parameters
	_geometryType = geometryTypeFromString(paramProvider.getString("GEOMETRY"));
	_flowFraction = 1.0;

	switch (_geometryType)
	{
	case GeometryType::AxialFlowCylinder:
	{
		const double crossSection = paramProvider.getDouble("CROSS_SECTION_AREA");
		const double pi = 3.14159265358979323846;
		_radiusXStart = std::sqrt(crossSection / pi);
		_radiusXEnd = _radiusXStart;
		_bedLength = paramProvider.getDouble("BED_LENGTH");
		_colHeight = _bedLength;

		if (!(crossSection > 0.0 && static_cast<double>(_bedLength) > 0.0))
			throw InvalidParameterException("Geometry parameters for CYLINDER must satisfy CROSS_SECTION_AREA > 0.0, BED_LENGTH > 0.0");

		break;
	}
	case GeometryType::RadialFlowCylinderShell:
	{
		if (paramProvider.getString("GEOMETRY") == "CYLINDER_ANNULUS_WEDGE")
		{
			_flowFraction = paramProvider.getDouble("WEDGE_FRACTION");
			if (!(_flowFraction > 0.0) || (_flowFraction > 1.0))
				throw InvalidParameterException("Field WEDGE_FRACTION has to be in (0.0, 1.0], but is " + std::to_string(_flowFraction));
		}

		const double areaOuter = paramProvider.getDouble("CROSS_SECTION_AREA_OUTER");
		_colHeight = paramProvider.getDouble("CYLINDER_HEIGHT");
		_bedLength = paramProvider.getDouble("BED_LENGTH");
		// A = 2 pi r h => r = A / (2 pi h)
		const double pi = 3.14159265358979323846;
		_radiusXEnd = areaOuter / (2.0 * pi * _colHeight);
		_radiusXStart = _radiusXEnd - _bedLength;

		if (paramProvider.exists("CROSS_SECTION_AREA_INNER")) // check this field for user convenience
		{
			const double areaInner = paramProvider.getDouble("CROSS_SECTION_AREA_INNER");
			const double areaInnerDerived = 2.0 * pi * static_cast<double>(_radiusXStart) * static_cast<double>(_colHeight);
			if (std::abs(areaInner - areaInnerDerived) > 1e-12 * std::max(1.0, std::abs(areaInnerDerived)))
				throw InvalidParameterException("For radial flow cylinder shell, CROSS_SECTION_AREA_INNER must equal the area derived from CROSS_SECTION_AREA_OUTER, CYLINDER_HEIGHT, and BED_LENGTH");
		}

		if (!(static_cast<double>(_radiusXStart) > 0.0 && static_cast<double>(_radiusXEnd) >= static_cast<double>(_radiusXStart) && static_cast<double>(_colHeight) > 0.0))
			throw InvalidParameterException("Geometry parameters for CYLINDER_ANNULUS must satisfy CROSS_SECTION_AREA_OUTER > 0.0, CYLINDER_HEIGHT > 0.0, 0 < BED_LENGTH < outer radius, i.e. a positive inner radius");

		break;
	}
	case GeometryType::AxialFlowFrustum:
	{
		const double areaLarge = paramProvider.getDouble("CROSS_SECTION_AREA_LARGE_END");
		const double areaSmall = paramProvider.getDouble("CROSS_SECTION_AREA_SMALL_END");
		const double pi = 3.14159265358979323846;
		// A = pi r^2 => r = sqrt(A / pi)
		_radiusXStart = sqrt(areaLarge / pi);
		_radiusXEnd = sqrt(areaSmall / pi);
		_bedLength = paramProvider.getDouble("BED_LENGTH");
		_colHeight = _bedLength;

		if (!(static_cast<double>(_radiusXStart) > 0.0 &&
			static_cast<double>(_radiusXStart) >= static_cast<double>(_radiusXEnd) &&
			static_cast<double>(_bedLength) > 0.0))
			throw InvalidParameterException("Geometry parameters for CONICAL_FRUSTUM must satisfy 0 < CROSS_SECTION_AREA_SMALL_END <= CROSS_SECTION_AREA_LARGE_END, BED_LENGTH > 0.0");

		break;
	}
	case GeometryType::SmoothlyVaryingCrossSection:
	{
		_bedLength = paramProvider.getDouble("BED_LENGTH");
		_colHeight = _bedLength;

		if (!(static_cast<double>(_bedLength) > 0.0))
			throw InvalidParameterException("Geometry parameters for USER_DEFINED must satisfy BED_LENGTH > 0.0");

		_userCrossSectionArea = paramProvider.getDoubleArray("CROSS_SECTIONAL_AREA_AT_NODES");

		if (_userCrossSectionArea.size() != _nPoints)
			throw InvalidParameterException("Field CROSS_SECTIONAL_AREA_AT_NODES must have " + std::to_string(_nPoints) +
				" entries (one per DG node, i.e. (POLYDEG + 1) * NELEM, with the element interface nodes listed twice), but has " +
				std::to_string(_userCrossSectionArea.size()));

		for (std::size_t i = 0; i < _userCrossSectionArea.size(); ++i)
		{
			if (!(_userCrossSectionArea[i] > 0.0))
				throw InvalidParameterException("Field CROSS_SECTIONAL_AREA_AT_NODES must be strictly positive, but entry " +
					std::to_string(i) + " is " + std::to_string(_userCrossSectionArea[i]));
		}

		// The two node values that share an element interface must agree: the dispersive
		// interface flux A * D * g^* would be two-valued otherwise, which breaks conservation.
		// A smoothly varying cross section is continuous, so this only rejects inconsistent input.
		for (unsigned int elem = 1; elem < _nElem; ++elem)
		{
			const double left = _userCrossSectionArea[elem * _nNodes - 1u];
			const double right = _userCrossSectionArea[elem * _nNodes];
			if (std::abs(left - right) > 1e-10 * std::max(1.0, std::abs(left)))
				throw InvalidParameterException("Field CROSS_SECTIONAL_AREA_AT_NODES must be continuous at the element interfaces, but the two entries at the interface between element " +
					std::to_string(elem - 1u) + " and " + std::to_string(elem) + " are " + std::to_string(left) + " and " + std::to_string(right));
		}

		// Equivalent radii of the end areas, only used for the COL_RADIUS_* parameter registration
		const double pi = 3.14159265358979323846;
		_radiusXStart = std::sqrt(_userCrossSectionArea[0] / pi);
		_radiusXEnd = std::sqrt(_userCrossSectionArea[_nPoints - 1u] / pi);

		break;
	}
	default:
		throw InvalidParameterException("Unsupported geometry type " + paramProvider.getString("GEOMETRY"));
		break;
	}

	_deltaX = static_cast<double>(_bedLength) / static_cast<double>(_nElem);

	// Allocate DG matrices
	_nodes.resize(_nNodes);
	_nodes.setZero();
	_invWeights.resize(_nNodes);
	_invWeights.setZero();
	_polyDerM.resize(_nNodes, _nNodes);
	_polyDerM.setZero();
	_M00.resize(_nNodes, _nNodes);
	_M00.setZero();

	if (firstConfigCall)
	{
		_auxState = new active[_nPoints];
		_subsState = new active[_nPoints];
	}
	for (unsigned int i = 0; i < _nPoints; i++) {
		_auxState[i] = 0.0;
		_subsState[i] = 0.0;
	}

	_surfaceFluxC.resize(_nElem + 1u);
	_surfaceFluxC.setZero();
	_surfaceFluxG.resize(_nElem + 1u);
	_surfaceFluxG.setZero();

	_newStaticJac = true;

	// LGL nodes and DG operators (except geometry dependent ones)
	dgtoolbox::lglNodesWeights(_polyDeg, _nodes, _invWeights, /*invertWeights=*/true);
	_polyDerM = dgtoolbox::derivativeMatrix(_polyDeg, _nodes);
	_M00 = dgtoolbox::mMatrix(_polyDeg, _nodes, 0.0, 0.0);
	_invM00 = _M00.inverse();

	// Dispersion parameter dependence (optional)
	if (paramProvider.exists("COL_DISPERSION_DEP"))
	{
		const std::string paramDepName = paramProvider.getString("COL_DISPERSION_DEP");
		_dispersionDep = helper.createParameterParameterDependence(paramDepName);
		if (!_dispersionDep)
			throw InvalidParameterException("Unknown parameter dependence " + paramDepName + " in COL_DISPERSION_DEP");
		_dispersionDep->configureModelDiscretization(paramProvider);
	}
	else
		_dispersionDep = helper.createParameterParameterDependence("CONSTANT_ONE");

	_variableDispersion = std::strcmp(_dispersionDep->name(), "CONSTANT_ONE") != 0;
	if (_variableDispersion)
	{
		if (!paramProvider.exists("DISPERSION_SPATIAL_DEPENDENCE_POLYDEG"))
			throw InvalidParameterException("Missing DISPERSION_SPATIAL_DEPENDENCE_POLYDEG parameter for variable dispersion, see COL_DISPERSION_DEP");

		_axDispQuadDeg = paramProvider.getInt("DISPERSION_SPATIAL_DEPENDENCE_POLYDEG");
	}
	else _axDispQuadDeg = 0;

	// Wherever the weight of the operators is the nodal interpolant of the flow through area, the
	// element integrals are evaluated by Gauss quadrature and the degree of that weight decides
	// how many quadrature nodes it takes, see computeOperatorsNodalArea(). The interpolant itself
	// is of degree POLYDEG, which is what the default integrates exactly, but the film transfer
	// operator additionally weights with 1 / eps_c(x), which no polynomial rule integrates
	// exactly. For a smooth profile the default already reaches that integral to round-off, so
	// raising the degree is an escape hatch for a profile that is hard to integrate, not a knob
	// that routinely pays off.
	_flowAreaQuadDeg = _polyDeg;
	if (paramProvider.exists("FLOW_AREA_QUADRATURE_POLYDEG"))
	{
		const int quadDeg = paramProvider.getInt("FLOW_AREA_QUADRATURE_POLYDEG");
		if (quadDeg < static_cast<int>(_polyDeg))
			throw InvalidParameterException("Field FLOW_AREA_QUADRATURE_POLYDEG must be at least POLYDEG = " + std::to_string(_polyDeg) +
				", since the flow through area is represented by a polynomial of that degree, but is " + std::to_string(quadDeg));

		_flowAreaQuadDeg = static_cast<unsigned int>(quadDeg);
	}

	// The elements of a DG discretization are of equal extent. The cross section area of a
	// cylinder is constant, so elements of equal volume are elements of equal extent and
	// EQUIVOLUME asks for that same grid; anything else would have to be built.
	paramProvider.pushScope("discretization");
	const GridType gridType = readGridType(paramProvider, "", "for the column bulk");
	paramProvider.popScope();

	if ((gridType == GridType::UserDefined) || ((gridType == GridType::Equivolume) && (_geometryType != GeometryType::AxialFlowCylinder)))
		rejectUnimplementedGrid(gridType, "", "for a DG discretized column bulk");

	// Allocate per-cell Jacobian blocks
	_DGjacDispBlocks.resize(_nComp);
	for (auto& comps : _DGjacDispBlocks)
		comps.resize(_nElem);
	_DGjacConvBlocks.resize(_nElem);

	return true;
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters)
{
	readScalarParameterOrArray(_colDispersion, paramProvider, "COL_DISPERSION", 1);
	checkColDispersion(_colDispersion);

	_flowDirection = readFlowDirection(paramProvider, unitOpIdx);
	_curFwdFlow = internalForwardFlow(_flowDirection[0]);

	// The values are expanded over the components below, so the given length is kept for the mode check
	_dispersionGivenLength = _colDispersion.size();
	_dispersionMultiplexGiven = paramProvider.exists("COL_DISPERSION_MULTIPLEX");
	if (_dispersionMultiplexGiven)
	{
		const int mode = paramProvider.getInt("COL_DISPERSION_MULTIPLEX");
		if ((mode < 0) || (mode > 3))
			throw InvalidParameterException("Field COL_DISPERSION_MULTIPLEX has to be in {0, 1, 2, 3}, but is " + std::to_string(mode));

		if (mode == 0 || mode == 2)
			_dispersionCompIndep = true;
		else
			_dispersionCompIndep = false;

		if (!_dispersionCompIndep && (_colDispersion.size() % _nComp != 0))
			throw InvalidParameterException("Number of elements in field COL_DISPERSION is not a positive multiple of NCOMP (" + std::to_string(_nComp) + ")");
	}
	else
	{
		_dispersionCompIndep = (_nComp == 1) || ((_colDispersion.size() % _nComp) != 0);
	}

	if (_dispersionCompIndep)
	{
		std::vector<active> expanded(_colDispersion.size() * _nComp);
		for (std::size_t i = 0; i < _colDispersion.size(); ++i)
			std::fill(expanded.begin() + i * _nComp, expanded.begin() + (i + 1) * _nComp, _colDispersion[i]);
		_colDispersion = std::move(expanded);
	}

	if (_dispersionDep)
	{
		if (!_dispersionDep->configure(paramProvider, unitOpIdx, ParTypeIndep, BoundStateIndep, "COL_DISPERSION_DEP"))
			throw InvalidParameterException("Failed to configure dispersion parameter dependency (COL_DISPERSION_DEP)");
	}

	// Register parameters
	if (_dispersionCompIndep)
	{
		if (_colDispersion.size() > _nComp)
		{
			for (std::size_t i = 0; i < _colDispersion.size() / _nComp; ++i)
				parameters[makeParamId(hashString("COL_DISPERSION"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, static_cast<int>(i))] = &_colDispersion[i * _nComp];
		}
		else
		{
			parameters[makeParamId(hashString("COL_DISPERSION"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_colDispersion[0];
		}
	}

	// With a single component the component-dependent id addresses the same values,
	// so it is registered as well and both spellings keep working
	if (!_dispersionCompIndep || (_nComp == 1))
		registerParam2DArray(parameters, _colDispersion, [=](bool multi, unsigned int sec, unsigned int comp) {
		return makeParamId(hashString("COL_DISPERSION"), unitOpIdx, comp, ParTypeIndep, BoundStateIndep, ReactionIndep, multi ? static_cast<int>(sec) : SectionIndep);
			}, _nComp);

	parameters[makeParamId(hashString("BED_LENGTH"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_bedLength;
	// Which end of the transport coordinate carries the smaller radius is geometry
	// specific: the frustum places the large end at x = 0, whereas the radius of the
	// radial cylinder shell grows from the inner radius at x = 0 to the outer radius.
	if (_geometryType == GeometryType::AxialFlowFrustum)
	{
		parameters[makeParamId(hashString("COL_RADIUS_LARGE_END"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_radiusXStart;
		parameters[makeParamId(hashString("COL_RADIUS_SMALL_END"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_radiusXEnd;
	}
	else
	{
		parameters[makeParamId(hashString("COL_RADIUS_SMALL_END"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_radiusXStart;
		parameters[makeParamId(hashString("COL_RADIUS_LARGE_END"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_radiusXEnd;
	}

	// Geometry dependent operators
	computeGeometry();
	computeOperators(0);

	return true;
}

/**
 * @brief Checks the parameters that are given per section against the number of sections
 * @param [in] nSections Number of sections
 * @param [in] unitOpIdx Index of the owning unit operation
 */
void VariableCrossSectionConvectionDispersionOperatorBaseDG::checkSectionDependentParameters(unsigned int nSections, UnitOpIdx unitOpIdx) const
{
	checkSectionDependentField("COL_DISPERSION", _colDispersion.size(), _nComp, nSections);
	checkAmbiguousMultiplexField("COL_DISPERSION", _dispersionGivenLength, _dispersionMultiplexGiven, {{"component", _nComp}, {"section", nSections}});
	validateFlowDirectionSections(_flowDirection, 1u, nSections, unitOpIdx);
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx, Eigen::MatrixXd& jacInlet)
{
	_curSection = secIdx;
	_newStaticJac = true;

	const bool prevFwdFlow = _curFwdFlow;
	_curFwdFlow = internalForwardFlow(sectionFlowDirection(_flowDirection, secIdx));
	const bool changedDirection = secIdx > 0 ? (internalForwardFlow(sectionFlowDirection(_flowDirection, secIdx - 1)) != _curFwdFlow) : false;

	// setFlowRates() is called before this and signed _QOverEps with the flow direction of the
	// previous section, so the sign has to be corrected if the new section flows the other way.
	// The setFlowRates() calls of this section (dynamic flow rates) then sign it correctly.
	if (_curFwdFlow != prevFwdFlow)
		_QOverEps = -_QOverEps;

	// Some model parameters are baked into the DG operators but may be updated at section transitions
	computeOperators(secIdx);

	// Recompute Jacobian blocks
	for (unsigned int elem = 0; elem < _nElem; elem++)
	{
		_DGjacConvBlocks[elem] = DGjacobianConvBlock(elem);
		for (unsigned int comp = 0; comp < _nComp; comp++)
			_DGjacDispBlocks[comp][elem] = DGjacobianDispBlock(elem, comp);
	}

	_operatorQOverEps = static_cast<double>(_QOverEps);

	if (_curFwdFlow)
		jacInlet = _DGjacConvBlocks[0].col(0);
	else
		jacInlet = _DGjacConvBlocks[_nElem - 1].col(_DGjacConvBlocks[_nElem - 1].cols() - 1);

	return changedDirection;
}

/**
 * @brief Rebuilds everything the current flow rate is baked into, if it has changed
 * @details The convection Jacobian blocks scale with the flow rate, and a dispersion that depends
 *          on the local velocity (COL_DISPERSION_DEP) additionally reaches the operators that the
 *          residual is built from. A dynamic flow rate changes the flow rate within a time section,
 *          so neither may be rebuilt at section transitions alone. Comparing against the flow rate
 *          the cached quantities were built with keeps this free for a flow rate that is constant
 *          over the section, which is the usual case: nothing is recomputed unless it changed.
 */
void VariableCrossSectionConvectionDispersionOperatorBaseDG::updateVelocityDependentOperators()
{
	if (static_cast<double>(_QOverEps) == _operatorQOverEps)
		return;

	_operatorQOverEps = static_cast<double>(_QOverEps);

	// A constant dispersion does not see the velocity, so the operators and the dispersion blocks
	// built from them stay valid
	if (_variableDispersion)
	{
		computeOperators(_curSection);

		for (unsigned int elem = 0; elem < _nElem; elem++)
		{
			for (unsigned int comp = 0; comp < _nComp; comp++)
				_DGjacDispBlocks[comp][elem] = DGjacobianDispBlock(elem, comp);
		}
	}

	for (unsigned int elem = 0; elem < _nElem; elem++)
		_DGjacConvBlocks[elem] = DGjacobianConvBlock(elem);
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::setFlowRates(const active& in, const active& out, const active& colPorosity) CADET_NOEXCEPT
{
	// For an axially varying porosity the weight of the operators already is the flow through area
	// eps_c(x) A(x), see computeFlowArea(), so the unit operation hands a porosity of one down here
	// and the flow rate is not divided by the porosity a second time.
	_flowRate = in;
	_QOverEps = _curFwdFlow ? _flowRate / colPorosity / _flowFraction : -_flowRate / colPorosity / _flowFraction;
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::setPorosityProfile(active const* porosity, unsigned int nPoints)
{
	_colPorosityProfile = porosity;
	_axiallyConstantPorosity = (porosity == nullptr) || (nPoints <= 1u);

	if (_axiallyConstantPorosity)
		return true;

	if (nPoints != _nPoints)
		throw InvalidParameterException("An axially varying bulk porosity must have one entry per discrete bulk point, i.e. " + std::to_string(_nPoints) +
			" ((POLYDEG + 1) * NELEM, with the element interface nodes listed twice), but has " + std::to_string(nPoints));

	// A packing density that varies along the flow path is still continuous, just as the cross
	// section area it is multiplied with. Rejecting a jump at an element interface catches an
	// inconsistent profile, which would make the dispersive interface flux w D g^* two-valued and
	// thereby break conservation.
	for (unsigned int elem = 1; elem < _nElem; ++elem)
	{
		const double left = static_cast<double>(porosity[elem * _nNodes - 1u]);
		const double right = static_cast<double>(porosity[elem * _nNodes]);
		if (std::abs(left - right) > 1e-10 * std::max(1.0, std::abs(left)))
			throw InvalidParameterException("An axially varying bulk porosity must be continuous at the element interfaces, but the two entries at the interface between element " +
				std::to_string(elem - 1u) + " and " + std::to_string(elem) + " are " + std::to_string(left) + " and " + std::to_string(right));
	}

	return true;
}

unsigned int VariableCrossSectionConvectionDispersionOperatorBaseDG::jacobianLowerBandwidth() const CADET_NOEXCEPT
{
	return 2 * _nNodes * strideColNode();
}

unsigned int VariableCrossSectionConvectionDispersionOperatorBaseDG::jacobianUpperBandwidth() const CADET_NOEXCEPT
{
	return jacobianLowerBandwidth();
}

unsigned int VariableCrossSectionConvectionDispersionOperatorBaseDG::nJacEntries(bool pureNNZ) const CADET_NOEXCEPT
{
	// Upper bound of the entries inserted by convDispJacPattern: every interpolation
	// node couples to the 3 * nNodes + 2 nodes of the dispersion stencil, within its
	// own component. Nodes close to a column end couple to fewer.
	const unsigned int bulkEntries = _nComp * _nPoints * (3u * _nNodes + 2u);

	if (pureNNZ)
		return bulkEntries;

	return _nComp * _nNodes * _nNodes + _nNodes + bulkEntries;
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::convDispJacPattern(
	std::vector<T>& tripletList, const int bulkOffset) const
{
	// The dispersion blocks are nNodes x (3 * nNodes + 2) and are written at the node
	// offset j - nNodes - 1 - i, see calcConvDispDGSEMJacobian, so a node couples to
	// the nodes of its own element, of both neighbouring elements and to one node
	// beyond those. The convection blocks are contained in that stencil. Neither term
	// couples the components, which is what keeps this pattern considerably sparser
	// than the band spanned by jacobianLowerBandwidth and jacobianUpperBandwidth.
	const int strideNode = strideColNode();
	const int nNodes = static_cast<int>(_nNodes);
	const int nPoints = static_cast<int>(_nPoints);

	for (int point = 0; point < nPoints; ++point)
	{
		const int node = point % nNodes;

		for (int j = 0; j < 3 * nNodes + 2; ++j)
		{
			// The stencil of the boundary elements reaches outside the column
			const int neighbour = point + j - nNodes - 1 - node;
			if (neighbour < 0 || neighbour >= nPoints)
				continue;

			for (int comp = 0; comp < static_cast<int>(_nComp); ++comp)
				tripletList.push_back(T(bulkOffset + point * strideNode + comp,
					bulkOffset + neighbour * strideNode + comp, 0.0));
		}
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::multiplyWithDerivativeJacobian(const SimulationTime& simTime, double const* sDot, double* ret) const
{
	double const* localSdot = sDot + offsetC();
	double* localRet = ret + offsetC();
	const int gapElem = strideColNode() - static_cast<int>(_nComp) * strideColComp();

	for (unsigned int i = 0; i < _nPoints; ++i, localRet += gapElem, localSdot += gapElem)
		for (unsigned int j = 0; j < _nComp; ++j, ++localRet, ++localSdot)
			*localRet = *localSdot;
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::addTimeDerivativeToJacobian(double alpha, Eigen::SparseMatrix<double, Eigen::RowMajor>& jacDisc, unsigned int blockOffset) const
{
	addTimeDerivativeToJacobianImpl(alpha, linalg::BandedEigenSparseRowIterator(jacDisc, blockOffset));
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::addTimeDerivativeToJacobian(double alpha, linalg::FactorizableBandMatrix& jacDisc) const
{
	addTimeDerivativeToJacobianImpl(alpha, jacDisc.row(0));
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeGeometry()
{
	switch (_geometryType)
	{
	case GeometryType::AxialFlowCylinder:
		computeGeometryAxial();
		break;
	case GeometryType::RadialFlowCylinderShell:
		computeGeometryRadial();
		break;
	case GeometryType::AxialFlowFrustum:
		computeGeometryFrustum();
		break;
	case GeometryType::SmoothlyVaryingCrossSection:
		computeGeometrySmoothlyVarying();
		break;
	default:
		break;
	}

	computeFlowArea();
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeFlowArea()
{
	// The DG operators are weighted with the flow through area w(x) = eps_c(x) A(x), which is the
	// weight the bulk mass balance is formulated with. A constant porosity cancels from every
	// ratio the operators are built from, so it is left out here and carried by _QOverEps instead,
	// see setFlowRates(), which keeps the operators of a constant porosity bit for bit identical.
	_flowArea = _crossSectionArea;

	if (_axiallyConstantPorosity)
		return;

	for (unsigned int i = 0; i < _nPoints; ++i)
		_flowArea[i] *= static_cast<double>(_colPorosityProfile[i]);
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeOperators(const unsigned int secIdx)
{
	if (nodalWeight())
	{
		// eps_c(x) A(x) is not the closed-form polynomial that the analytic mass matrices of the
		// cylinder, the cylinder shell and the frustum are derived from, so a varying porosity
		// needs the general nodal quadrature assembly for every geometry, just as a prescribed
		// cross section does. The profile is owned by the unit operation and its values may have
		// changed since the last section transition, e.g. through a parameter update.
		if (!_axiallyConstantPorosity)
			computeFlowArea();

		computeOperatorsNodalArea(secIdx);
		return;
	}

	switch (_geometryType)
	{
	case GeometryType::AxialFlowCylinder:
		computeOperatorsAxial();
		break;
	case GeometryType::RadialFlowCylinderShell:
		computeOperatorsRadial(secIdx);
		break;
	case GeometryType::AxialFlowFrustum:
		computeOperatorsFrustum(secIdx);
		break;
	default:
		break;
	}
}

active VariableCrossSectionConvectionDispersionOperatorBaseDG::currentVelocity(double pos) const CADET_NOEXCEPT
{
	const double pi = 3.14159265358979323846;

	// Wherever the weight is only known through its nodal values -- the user prescribed area, or
	// any geometry combined with a porosity profile -- it is evaluated by locating the element
	// that contains the given position and interpolating there. The remaining geometries evaluate
	// their analytic area exactly.
	if (!_axiallyConstantPorosity || _geometryType == GeometryType::SmoothlyVaryingCrossSection)
	{
		const double dx = static_cast<double>(_deltaX);
		const double x = std::min(std::max(pos, 0.0), 1.0) * static_cast<double>(_bedLength);
		const unsigned int elem = std::min(static_cast<unsigned int>(x / dx), _nElem - 1u);
		const double xi = 2.0 * (x - elem * dx) / dx - 1.0;
		return _QOverEps / interpolatedFlowArea(elem, xi);
	}

	switch (_geometryType)
	{
	case GeometryType::RadialFlowCylinderShell:
	{
		const active radius = pos * (_radiusXEnd - _radiusXStart) + _radiusXStart;
		return _QOverEps / (2.0 * pi * _colHeight * radius);
	}
	case GeometryType::AxialFlowFrustum:
	{
		const active radius = pos * (_radiusXEnd - _radiusXStart) + _radiusXStart;
		return _QOverEps / (pi * radius * radius);
	}
	case GeometryType::AxialFlowCylinder:
	default:
		return _QOverEps / (pi * _radiusXStart * _radiusXStart);
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeGeometryAxial()
{
	_crossSectionArea.resize(_nPoints);
	const double pi = 3.14159265358979323846;
	const double radius = static_cast<double>(_radiusXStart);

	for (int elem = 0; elem < _nElem; ++elem)
	{
		for (int node = 0; node < _nNodes; ++node)
		{
			_crossSectionArea[elem * _nNodes + node] = pi * radius * radius;
		}
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeOperatorsAxial()
{
	const double pi = 3.14159265358979323846;
	const double radius = static_cast<double>(_radiusXStart);
	const double A = pi * radius * radius;   // constant cross-sectional area
	const Eigen::MatrixXd M_A = A * _M00;    // area-weighted mass matrix

	_invMM_A.resize(_nElem);
	_invMM_A_times_ST_AD.resize(_nComp);
	for (auto& comps : _invMM_A_times_ST_AD)
		comps.resize(_nElem);
	_invMM_A_times_DT_timesM00.resize(_nElem);
	_dispAtInterfaces.resize(_nComp);
	for (auto& v : _dispAtInterfaces)
		v.assign(_nElem + 1, 0.0);

	const double localVelocity = static_cast<double>(currentVelocity(0.0));
	std::vector<double> effectiveDispersion(_nComp);
	for (int comp = 0; comp < _nComp; comp++)
	{
		const double baseDispersion = static_cast<double>(_colDispersion[comp]);
		effectiveDispersion[comp] = _variableDispersion
			? baseDispersion * static_cast<double>(_dispersionDep->getValue(ColumnPosition{ 0.0, 0.0, 0.0 },
				comp, ParTypeIndep, BoundStateIndep, localVelocity))
			: baseDispersion;
	}

	for (unsigned int elem = 0; elem < _nElem; ++elem)
	{
		_invMM_A[elem] = M_A.inverse();  // = (1/A) * M00^{-1}

		for (int comp = 0; comp < _nComp; comp++)
		{
			// (M^A)^{-1} * D^T * d * M^A = M00^{-1} * D^T * d * M00
			_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose()
				* effectiveDispersion[comp] * M_A;
		}
		// (M^A)^{-1} * D^T * M00 = (1/A) * M00^{-1} * D^T * M00
		_invMM_A_times_DT_timesM00[elem] = _invMM_A[elem] * _polyDerM.transpose() * _M00;
	}

	// Surface (interface) dispersion, consistent with the (constant, but
	// possibly dependency-scaled) volume term above.
	for (int comp = 0; comp < _nComp; comp++)
	{
		for (unsigned int iface = 0; iface <= _nElem; iface++)
			_dispAtInterfaces[comp][iface] = effectiveDispersion[comp];
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeGeometryRadial()
{
	const double cylinderHeight = static_cast<double>(_colHeight);
	const double drho = static_cast<double>(_deltaX);
	const double rhoInner = static_cast<double>(_radiusXStart);
	const double pi = 3.14159265358979323846;

	_crossSectionArea.resize(_nPoints);

	for (int elem = 0; elem < _nElem; ++elem)
	{
		for (int node = 0; node < _nNodes; ++node)
		{
			const double rho = rhoInner + elem * drho + 0.5 * drho * (1.0 + _nodes[node]);

			_crossSectionArea[elem * _nNodes + node] = 2.0 * pi * rho * cylinderHeight;
		}
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeOperatorsRadial(const unsigned int secIdx)
{
	const double pi = 3.14159265358979323846;
	Eigen::MatrixXd M01 = dgtoolbox::mMatrix(_polyDeg, _nodes, 0.0, 1.0);

	_invMM_A.resize(_nElem);
	_invMM_A_times_ST_AD.resize(_nComp);
	for (auto& comps : _invMM_A_times_ST_AD)
		comps.resize(_nElem);
	_invMM_A_times_DT_timesM00.resize(_nElem);
	_dispAtInterfaces.resize(_nComp);
	for (auto& v : _dispAtInterfaces)
		v.assign(_nElem + 1, 0.0);

	// The geometric factor A(x) = 2 pi H x is linear in x, so it contributes one to the degree of the integrand.
	const int radialGeomFactorDegree = 1;
	// Number of nodes for exact gauss quadrature of the integral with dispersion weight and
	// geometric factor. Gauss quadrature with n nodes is exact up to degree 2n - 1, so
	// n = ceil((degree + 1) / 2) with degree = _axDispQuadDeg + radialGeomFactorDegree + 2 * _polyDeg.
	const int nQuadNodes = (_axDispQuadDeg + radialGeomFactorDegree + 2 * _polyDeg + 2) / 2; // note: integer division rounds down, so +2 instead of +1
	// geometric weight factors as ( \sum_n (1 - \xi)^n \alpha_n + \sum_m (1 + \xi)^m \beta_m + gamma) = A(x^e(\xi)) = A((\xi + 1) \DeltaX_i / 2 + x_i)
	// with A = 2 * \pi *  H * [ (\xi + 1) \DeltaX_i / 2 + x_i ]
	const std::vector<double> alpha = { };
	std::vector<double> beta = { 0.0 };

	for (unsigned int elem = 0; elem < _nElem; ++elem)
	{
		const double x_L = static_cast<double>(_radiusXStart) + elem * static_cast<double>(_deltaX);
		beta[0] = 2.0 * pi * static_cast<double>(_colHeight) * static_cast<double>(_deltaX) / 2.0;
		const double gamma = 2.0 * pi * static_cast<double>(_colHeight) * x_L;

		// M^A = 2 pi H (x_i M^(0,0) + \frac{\Delta x_i}{2} M^(0,1))
		const Eigen::MatrixXd M_A = 2.0 * pi * static_cast<double>(_colHeight) * (x_L * _M00 + 0.5 * static_cast<double>(_deltaX) * M01);
		_invMM_A[elem] = M_A.inverse();

		for (int comp = 0; comp < _nComp; comp++)
		{
			const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);

			if (!_variableDispersion) // we can compute the integral exactly
			{
				// Matrix product (M^A)^-1 * D^T * \tilde{S}^(AD) = (M^A)^-1 * D^T * \tilde{M}^(AD)
				_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose() * baseDispersion * M_A;
			}
			else
			{
				// Evaluate dispersion at each quadrature node
				Eigen::VectorXd dispAtQNodes(nQuadNodes);
				Eigen::VectorXd quadNodes = Eigen::VectorXd::Zero(nQuadNodes);
				Eigen::VectorXd quadWeights = Eigen::VectorXd::Zero(nQuadNodes);
				dgtoolbox::lgNodesWeights(nQuadNodes - 1, quadNodes, quadWeights, false);

				for (unsigned int node = 0; node < nQuadNodes; ++node)
				{
					const double physicalPos = x_L + 0.5 * static_cast<double>(_deltaX) * (1.0 + quadNodes[node]);
					// Normalize position to [0, 1] for parameter dependence evaluation
					const double relPos = physicalPos / static_cast<double>(_bedLength);

					// Evaluate D(rho) = baseDispersion * dependence_factor(v(rho)). The
					const double localArea = 2.0 * pi * static_cast<double>(_colHeight) * physicalPos;
					const double localVelocity = static_cast<double>(_QOverEps) / localArea;
					dispAtQNodes[node] = baseDispersion * _dispersionDep->getValue(ColumnPosition{ relPos, 0.0, 0.0 },
						comp, ParTypeIndep, BoundStateIndep, localVelocity);
				}

				// \tilde{M}^(AD)_{i,j} = \int_{-1}^1 \ell_i(\xi) \frac{\partial \ell_j(\xi)}{\partial \xi} w(\xi) d\xi
				Eigen::MatrixXd gaussMM_AD = dgtoolbox::weightedQuadMassMatrix(
					_nodes,
					dispAtQNodes,
					alpha,
					beta,
					gamma,
					quadNodes,
					quadWeights);

				// Matrix product (M^A)^-1 * D^T * \tilde{S}^(AD) = (M^A)^-1 * D^T * \tilde{M}^(AD)
				_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose() * gaussMM_AD;
			}
		}
		// Matrix product (M^A)^-1 D^T * M00
		_invMM_A_times_DT_timesM00[elem] = _invMM_A[elem] * _polyDerM.transpose() * _M00;
	}

	// Evaluate the (possibly position-dependent) dispersion exactly at each
	// of the _nElem+1 element interfaces, for consistent use in the DG
	// surface/interface flux terms (surfaceIntegralMainImpl,
	// DGjacobianDispBlock). These must represent the SAME local physics as
	// the position-dependent volume-term dispersion above (an interface's
	// physical position is shared by its two neighbouring elements), not the
	// raw constant COL_DISPERSION value.
	for (int comp = 0; comp < _nComp; comp++)
	{
		const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);
		for (unsigned int iface = 0; iface <= _nElem; iface++)
		{
			const double physicalPos = static_cast<double>(_radiusXStart) + iface * static_cast<double>(_deltaX);
			if (!_variableDispersion)
			{
				_dispAtInterfaces[comp][iface] = baseDispersion;
				continue;
			}
			const double relPos = physicalPos / static_cast<double>(_bedLength);
			const double localArea = 2.0 * pi * static_cast<double>(_colHeight) * physicalPos;
			const double localVelocity = static_cast<double>(_QOverEps) / localArea;
			_dispAtInterfaces[comp][iface] = baseDispersion * _dispersionDep->getValue(ColumnPosition{ relPos, 0.0, 0.0 },
				comp, ParTypeIndep, BoundStateIndep, localVelocity);
		}
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeGeometryFrustum()
{
	const double H = static_cast<double>(_bedLength);
	const double r0 = static_cast<double>(_radiusXStart);
	const double rH = static_cast<double>(_radiusXEnd);
	const double dx = static_cast<double>(_deltaX);
	const double pi = 3.14159265358979323846;

	_crossSectionArea.resize(_nPoints);

	for (int elem = 0; elem < _nElem; ++elem)
	{
		for (int node = 0; node < _nNodes; ++node)
		{
			const double x = elem * dx + 0.5 * dx * (1.0 + _nodes[node]);
			const double r = r0 + (x / H) * (rH - r0);

			_crossSectionArea[elem * _nNodes + node] = pi * r * r;
		}
	}
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeOperatorsFrustum(const unsigned int secIdx)
{
	const double pi = 3.14159265358979323846;
	const double H = static_cast<double>(_bedLength);
	const double dx = static_cast<double>(_deltaX);
	const double r0 = static_cast<double>(_radiusXStart);
	const double rH = static_cast<double>(_radiusXEnd);
	const double rDiff = rH - r0;

	Eigen::MatrixXd M01 = dgtoolbox::mMatrix(_polyDeg, _nodes, 0.0, 1.0);
	Eigen::MatrixXd M02 = dgtoolbox::mMatrix(_polyDeg, _nodes, 0.0, 2.0);

	_invMM_A.resize(_nElem);
	_invMM_A_times_ST_AD.resize(_nComp);
	for (auto& comps : _invMM_A_times_ST_AD)
		comps.resize(_nElem);
	_invMM_A_times_DT_timesM00.resize(_nElem);
	_dispAtInterfaces.resize(_nComp);
	for (auto& v : _dispAtInterfaces)
		v.assign(_nElem + 1, 0.0);

	const int frustumGeomFactorDegree = 2; // we have r(x)^2 = (r0 + x/H * (rH - r0))^2, which is a polynomial of degree 2 in x
	// Number of nodes for exact gauss quadrature of the integral with dispersion weight and
	// geometric factor. Gauss quadrature with n nodes is exact up to degree 2n - 1, so
	// n = ceil((degree + 1) / 2) with degree = _axDispQuadDeg + frustumGeomFactorDegree + 2 * _polyDeg.
	const int nQuadNodes = (_axDispQuadDeg + frustumGeomFactorDegree + 2 * _polyDeg + 2) / 2; // note: integer division rounds down, so +2 instead of +1
	// geometric weight factors as ( \sum_n (1 - \xi)^n \alpha_n + \sum_m (1 + \xi)^m \beta_m + gamma) = A(x^e(\xi)) = A((\xi + 1) \DeltaX_i / 2 + x_i)
	// with A = \pi r(x)^2 and r(x) = r_0 + \frac{x}{H} \left( r_{L^\mathrm{b}} - r_0 \right)
	const std::vector<double> alpha = { };
	std::vector<double> beta = { 0.0, 0.0 };

	for (unsigned int elem = 0; elem < _nElem; ++elem)
	{
		const double x_L = elem * dx;
		const double beta1 = pi * (r0 * rDiff * dx / H + rDiff * rDiff / H / H * x_L * dx);
		const double beta2 = pi * (rDiff * rDiff / H / H * dx * dx / 2.0 / 2.0);
		beta[0] = beta1; beta[1] = beta2;
		const double gamma = pi * (r0 * r0 + 2.0 * r0 * x_L / H * rDiff + x_L * x_L / H / H * rDiff * rDiff);

		Eigen::MatrixXd M_A = gamma * _M00;
		M_A += beta1 * M01;
		M_A += beta2 * M02;
		_invMM_A[elem] = M_A.inverse();

		for (int comp = 0; comp < _nComp; comp++)
		{
			const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);

			if (!_variableDispersion)
			{
				// we can compute the integral exactly
				Eigen::MatrixXd gaussMM_AD = baseDispersion * M_A;
				// Matrix product (M^A)^-1 * D^T * \tilde{S}^(AD) = (M^A)^-1 * D^T * \tilde{M}^(AD)
				_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose() * gaussMM_AD;
			}
			else
			{
				// Evaluate dispersion at each quadrature node
				Eigen::VectorXd dispAtQNodes(nQuadNodes);
				Eigen::VectorXd quadNodes = Eigen::VectorXd::Zero(nQuadNodes);
				Eigen::VectorXd quadWeights = Eigen::VectorXd::Zero(nQuadNodes);
				dgtoolbox::lgNodesWeights(nQuadNodes - 1, quadNodes, quadWeights, false);

				for (unsigned int node = 0; node < nQuadNodes; ++node)
				{
					const double physicalPos = x_L + 0.5 * dx * (1.0 + quadNodes[node]);
					// Normalize position to [0, 1] for parameter dependence evaluation
					const double relPos = physicalPos / H;

					// Evaluate D(x) = baseDispersion * dependence_factor(v(x)) -- see the
					const double localRadius = r0 + (physicalPos / H) * rDiff;
					const double localArea = pi * localRadius * localRadius;
					const double localVelocity = static_cast<double>(_QOverEps) / localArea;
					dispAtQNodes[node] = baseDispersion * _dispersionDep->getValue(ColumnPosition{ relPos, 0.0, 0.0 },
						comp, ParTypeIndep, BoundStateIndep, localVelocity);
				}

				// \tilde{M}^(AD)_{i,j} = \int_{-1}^1 \ell_i(\xi) \frac{\partial \ell_j(\xi)}{\partial \xi} w(\xi) d\xi
				Eigen::MatrixXd gaussMM_AD = dgtoolbox::weightedQuadMassMatrix(
					_nodes,
					dispAtQNodes,
					alpha,
					beta,
					gamma,
					quadNodes,
					quadWeights);

				// Matrix product (M^A)^-1 * D^T * \tilde{S}^(AD) = (M^A)^-1 * D^T * \tilde{M}^(AD)
				_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose() * gaussMM_AD;
			}
		}
		// Matrix product (M^A)^-1 D^T * M00
		_invMM_A_times_DT_timesM00[elem] = _invMM_A[elem] * _polyDerM.transpose() * _M00;
	}

	// Evaluate the (possibly position-dependent) dispersion exactly at each
	// of the _nElem+1 element interfaces, for consistent use in the DG
	// surface/interface flux terms (surfaceIntegralMainImpl,
	// DGjacobianDispBlock) -- see the analogous comment in
	// computeOperatorsRadial().
	for (int comp = 0; comp < _nComp; comp++)
	{
		const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);
		for (unsigned int iface = 0; iface <= _nElem; iface++)
		{
			const double physicalPos = iface * dx;
			if (!_variableDispersion)
			{
				_dispAtInterfaces[comp][iface] = baseDispersion;
				continue;
			}
			const double relPos = physicalPos / H;
			const double localRadius = r0 + (physicalPos / H) * rDiff;
			const double localArea = pi * localRadius * localRadius;
			const double localVelocity = static_cast<double>(_QOverEps) / localArea;
			_dispAtInterfaces[comp][iface] = baseDispersion * _dispersionDep->getValue(ColumnPosition{ relPos, 0.0, 0.0 },
				comp, ParTypeIndep, BoundStateIndep, localVelocity);
		}
	}
}

double VariableCrossSectionConvectionDispersionOperatorBaseDG::interpolatedFlowArea(const unsigned int elem, const double xi) const
{
	double area = 0.0;

	for (unsigned int j = 0; j < _nNodes; ++j)
	{
		double lagrangeBasis = 1.0;
		for (unsigned int m = 0; m < _nNodes; ++m)
		{
			if (m == j)
				continue;
			lagrangeBasis *= (xi - _nodes[m]) / (_nodes[j] - _nodes[m]);
		}
		area += lagrangeBasis * _flowArea[elem * _nNodes + j];
	}

	return area;
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeGeometrySmoothlyVarying()
{
	// The user prescribes the area at every DG node, i.e. exactly the degrees of freedom
	// of the nodal representation used everywhere else in this operator
	_crossSectionArea = _userCrossSectionArea;
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::computeOperatorsNodalArea(const unsigned int secIdx)
{
	const double H = static_cast<double>(_bedLength);
	const double dx = static_cast<double>(_deltaX);

	_invMM_A.resize(_nElem);
	_invMM_A_times_ST_AD.resize(_nComp);
	for (auto& comps : _invMM_A_times_ST_AD)
		comps.resize(_nElem);
	_invMM_A_times_DT_timesM00.resize(_nElem);
	_dispAtInterfaces.resize(_nComp);
	for (auto& v : _dispAtInterfaces)
		v.assign(_nElem + 1, 0.0);

	// The flow through area eps_c(x) A(x) is represented by its nodal Lagrange interpolant, i.e.
	// by a polynomial of degree _polyDeg per element, so the geometric factor contributes
	// _polyDeg to the degree of the integrand, which is what _flowAreaQuadDeg defaults to. Note
	// that for a porosity profile on an analytic geometry this interpolates a product whose area
	// factor the other routines evaluate exactly, so a frustum needs POLYDEG >= 2 to represent
	// its own area without an additional error.
	const int geomFactorDegree = _flowAreaQuadDeg;
	// Number of nodes for exact gauss quadrature of the integral with dispersion weight and
	// geometric factor. Gauss quadrature with n nodes is exact up to degree 2n - 1, so
	// n = ceil((degree + 1) / 2) with degree = _axDispQuadDeg + geomFactorDegree + 2 * _polyDeg.
	const int nQuadNodes = (_axDispQuadDeg + geomFactorDegree + 2 * _polyDeg + 2) / 2; // note: integer division rounds down, so +2 instead of +1

	Eigen::VectorXd quadNodes = Eigen::VectorXd::Zero(nQuadNodes);
	Eigen::VectorXd quadWeights = Eigen::VectorXd::Zero(nQuadNodes);
	dgtoolbox::lgNodesWeights(nQuadNodes - 1, quadNodes, quadWeights, false);

	// Unlike the analytic geometries, the weight is not available in the closed polynomial form
	// ( \sum_n (1 - \xi)^n \alpha_n + \sum_m (1 + \xi)^m \beta_m + gamma ) expected by
	// weightedQuadMassMatrix. It is instead passed in through the values at the quadrature
	// nodes, which leaves the geometric weight of that routine at one.
	const std::vector<double> alpha = { };
	const std::vector<double> beta = { };
	const double gamma = 1.0;

	Eigen::VectorXd areaAtQNodes(nQuadNodes);

	for (unsigned int elem = 0; elem < _nElem; ++elem)
	{
		const double x_L = elem * dx;

		for (int node = 0; node < nQuadNodes; ++node)
			areaAtQNodes[node] = interpolatedFlowArea(elem, quadNodes[node]);

		// M^A_{i,j} = \int_{-1}^1 \ell_i(\xi) \ell_j(\xi) A(x^e(\xi)) d\xi
		const Eigen::MatrixXd M_A = dgtoolbox::weightedQuadMassMatrix(
			_nodes,
			areaAtQNodes,
			alpha,
			beta,
			gamma,
			quadNodes,
			quadWeights);
		_invMM_A[elem] = M_A.inverse();

		for (int comp = 0; comp < _nComp; comp++)
		{
			const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);

			if (!_variableDispersion)
			{
				// the dispersion is constant, so the area weighted mass matrix already is the integral
				Eigen::MatrixXd gaussMM_AD = baseDispersion * M_A;
				// Matrix product (M^A)^-1 * D^T * \tilde{S}^(AD) = (M^A)^-1 * D^T * \tilde{M}^(AD)
				_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose() * gaussMM_AD;
			}
			else
			{
				// Evaluate the product of area and dispersion at each quadrature node
				Eigen::VectorXd areaTimesDispAtQNodes(nQuadNodes);

				for (int node = 0; node < nQuadNodes; ++node)
				{
					const double physicalPos = x_L + 0.5 * dx * (1.0 + quadNodes[node]);
					// Normalize position to [0, 1] for parameter dependence evaluation
					const double relPos = physicalPos / H;

					// Evaluate D(x) = baseDispersion * dependence_factor(v(x)) -- see the
					// analogous comment in computeOperatorsRadial().
					const double localVelocity = static_cast<double>(_QOverEps) / areaAtQNodes[node];
					areaTimesDispAtQNodes[node] = areaAtQNodes[node] * baseDispersion
						* _dispersionDep->getValue(ColumnPosition{ relPos, 0.0, 0.0 },
							comp, ParTypeIndep, BoundStateIndep, localVelocity);
				}

				// \tilde{M}^(AD)_{i,j} = \int_{-1}^1 \ell_i(\xi) \ell_j(\xi) A(x^e(\xi)) D(x^e(\xi)) d\xi
				Eigen::MatrixXd gaussMM_AD = dgtoolbox::weightedQuadMassMatrix(
					_nodes,
					areaTimesDispAtQNodes,
					alpha,
					beta,
					gamma,
					quadNodes,
					quadWeights);

				// Matrix product (M^A)^-1 * D^T * \tilde{S}^(AD) = (M^A)^-1 * D^T * \tilde{M}^(AD)
				_invMM_A_times_ST_AD[comp][elem] = _invMM_A[elem] * _polyDerM.transpose() * gaussMM_AD;
			}
		}
		// Matrix product (M^A)^-1 D^T * M00
		_invMM_A_times_DT_timesM00[elem] = _invMM_A[elem] * _polyDerM.transpose() * _M00;
	}

	// Evaluate the (possibly position-dependent) dispersion exactly at each
	// of the _nElem+1 element interfaces, for consistent use in the DG
	// surface/interface flux terms (surfaceIntegralMainImpl,
	// DGjacobianDispBlock) -- see the analogous comment in
	// computeOperatorsRadial().
	for (int comp = 0; comp < _nComp; comp++)
	{
		const double baseDispersion = static_cast<double>(currentDispersion(secIdx)[comp]);
		for (unsigned int iface = 0; iface <= _nElem; iface++)
		{
			if (!_variableDispersion)
			{
				_dispAtInterfaces[comp][iface] = baseDispersion;
				continue;
			}
			const double physicalPos = iface * dx;
			const double relPos = physicalPos / H;
			// The weight is continuous across the interfaces (checked when reading
			// CROSS_SECTIONAL_AREA_AT_NODES and the porosity profile, see setPorosityProfile),
			// so either of the two node values may be used
			const double localArea = (iface < _nElem) ? _flowArea[iface * _nNodes] : _flowArea[_nPoints - 1u];
			const double localVelocity = static_cast<double>(_QOverEps) / localArea;
			_dispAtInterfaces[comp][iface] = baseDispersion * _dispersionDep->getValue(ColumnPosition{ relPos, 0.0, 0.0 },
				comp, ParTypeIndep, BoundStateIndep, localVelocity);
		}
	}
}

// ============================================================================
//  Jacobian block helpers
// ============================================================================

int VariableCrossSectionConvectionDispersionOperatorBaseDG::filmTransferStencilSize() const CADET_NOEXCEPT
{
	// The source is spread over the element exactly where the weight of the operators is the
	// nodal interpolant of eps_c(x) A(x), i.e. for a prescribed cross section and for a porosity
	// that varies along the column, whatever the geometry contributes to A(x). Only then is the
	// mass matrix the term is divided by built from the same representation of the weight that
	// the operator below integrates, which is what makes it collapse back onto the scalar
	// prefactor for a constant porosity and film transfer coefficient.
	// The weighted mass matrices are only available once the operators of the first section have
	// been set up, before which the node local prefactor is all the caller can be given
	return (nodalWeight() && _invMM_A.size() == _nElem) ? static_cast<int>(_nNodes) : 1;
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::assembleFilmTransferOperator(active const* const colPorosity, active const* const filmDiffusion, const unsigned int nComp, active* weights, int* offsets) const
{
	// A porosity and a film transfer coefficient that are constant on every element leave the
	// source proportional to the mass matrix, so that the node local prefactor is exact. That is
	// the case for every column whose COL_POROSITY is a single value and whose film transfer
	// coefficient does not depend on the velocity, and it is kept bit for bit identical here.
	bool varies = false;
	for (unsigned int elem = 0; elem < _nElem && !varies; ++elem)
	{
		for (unsigned int j = 1; j < _nNodes && !varies; ++j)
		{
			if (static_cast<double>(colPorosity[elem * _nNodes + j]) != static_cast<double>(colPorosity[elem * _nNodes]))
				varies = true;

			for (unsigned int comp = 0; comp < nComp && !varies; ++comp)
			{
				if (static_cast<double>(filmDiffusion[(elem * _nNodes + j) * nComp + comp]) != static_cast<double>(filmDiffusion[elem * _nNodes * nComp + comp]))
					varies = true;
			}
		}
	}

	if (!varies)
		return false;

	// Over-integration of the same degree as the area weighted operators of the transport term,
	// see computeOperatorsNodalArea(). The integrand carries an additional factor 1 / eps_c(x),
	// which is not a polynomial, so unlike there the rule is never exact. The error it leaves is
	// at round-off for a smooth profile, which is what FLOW_AREA_QUADRATURE_POLYDEG is there to
	// reduce for one that is not.
	const int nQuadNodes = (_axDispQuadDeg + _flowAreaQuadDeg + 2 * _polyDeg + 2) / 2;
	Eigen::VectorXd quadNodes = Eigen::VectorXd::Zero(nQuadNodes);
	Eigen::VectorXd quadWeights = Eigen::VectorXd::Zero(nQuadNodes);
	dgtoolbox::lgNodesWeights(nQuadNodes - 1, quadNodes, quadWeights, false);

	// The porosity and the film transfer coefficient are interpolated in the same polynomial space
	// as the cross section area and the solution
	Eigen::MatrixXd basisAtQuad(_nNodes, nQuadNodes);
	for (unsigned int i = 0; i < _nNodes; ++i)
		basisAtQuad.row(i) = dgtoolbox::evalLagrangeBasis(i, _nodes, quadNodes);

	// The flux at a node reaches every node of its element, and no node beyond it
	for (unsigned int elem = 0; elem < _nElem; ++elem)
		for (unsigned int j = 0; j < _nNodes; ++j)
			for (unsigned int i = 0; i < _nNodes; ++i)
				offsets[(elem * _nNodes + j) * _nNodes + i] = static_cast<int>(i) - static_cast<int>(j);

	std::vector<active> geometryAtQuad(nQuadNodes);
	std::vector<active> weightAtQuad(nQuadNodes);
	std::vector<active> weightedMM(static_cast<std::size_t>(_nNodes) * _nNodes);

	for (unsigned int elem = 0; elem < _nElem; ++elem)
	{
		// The source carries the weight A^eps (1 - eps) / eps = A (1 - eps), the solid cross section
		// area, whereas the time derivative carries A^eps. Only their quotient is needed, so the
		// element Jacobian cancels and is left out of both.
		for (int k = 0; k < nQuadNodes; ++k)
		{
			active porosity = 0.0;
			for (unsigned int m = 0; m < _nNodes; ++m)
				porosity += basisAtQuad(m, k) * colPorosity[elem * _nNodes + m];

			geometryAtQuad[k] = interpolatedFlowArea(elem, quadNodes[k]) * (1.0 / porosity - 1.0) * quadWeights[k];
		}

		for (unsigned int comp = 0; comp < nComp; ++comp)
		{
			for (int k = 0; k < nQuadNodes; ++k)
			{
				active filmDiff = 0.0;
				for (unsigned int m = 0; m < _nNodes; ++m)
					filmDiff += basisAtQuad(m, k) * filmDiffusion[(elem * _nNodes + m) * nComp + comp];

				weightAtQuad[k] = geometryAtQuad[k] * filmDiff;
			}

			for (unsigned int i = 0; i < _nNodes; ++i)
			{
				for (unsigned int j = 0; j < _nNodes; ++j)
				{
					active entry = 0.0;
					for (int k = 0; k < nQuadNodes; ++k)
						entry += basisAtQuad(i, k) * basisAtQuad(j, k) * weightAtQuad[k];

					weightedMM[i * _nNodes + j] = entry;
				}
			}

			for (unsigned int j = 0; j < _nNodes; ++j)
			{
				// The weights are applied to the film transfer flux, which already carries the nodal film
				// transfer coefficient, so it is divided out here. A coefficient of zero means that there
				// is no flux at this node to spread in the first place.
				const active& nodalFilmDiff = filmDiffusion[(elem * _nNodes + j) * nComp + comp];
				const bool hasFlux = static_cast<double>(nodalFilmDiff) != 0.0;
				active* const dest = weights + ((static_cast<std::size_t>(elem) * _nNodes + j) * nComp + comp) * _nNodes;

				for (unsigned int i = 0; i < _nNodes; ++i)
				{
					active entry = 0.0;

					if (hasFlux)
					{
						for (unsigned int m = 0; m < _nNodes; ++m)
							entry += _invMM_A[elem](i, m) * weightedMM[m * _nNodes + j];

						entry = entry * (1.0 / nodalFilmDiff);
					}

					dest[i] = entry;
				}
			}
		}
	}

	return true;
}

Eigen::MatrixXd VariableCrossSectionConvectionDispersionOperatorBaseDG::getGBlock(unsigned int elemIdx)
{
	// Identical to radial getGBlockRadial — auxiliary equation uses standard M^{(0,0)} inverse.
	// g = (2/deltaX) * [D*c + M^{-1} * B * (c* - c)]
	Eigen::MatrixXd gBlock = Eigen::MatrixXd::Zero(_nNodes, _nNodes + 2);
	const double deltaX = static_cast<double>(_deltaX);

	gBlock.block(0, 1, _nNodes, _nNodes) = _polyDerM;

	if (elemIdx > 0 && elemIdx < _nElem - 1)
	{
		gBlock.block(0, 0, _nNodes, 1) -= 0.5 * _invM00.col(0);
		gBlock.block(0, 1, _nNodes, 1) += 0.5 * _invM00.col(0);
		gBlock.block(0, _nNodes, _nNodes, 1) -= 0.5 * _invM00.col(_nNodes - 1);
		gBlock.block(0, _nNodes + 1, _nNodes, 1) += 0.5 * _invM00.col(_nNodes - 1);
	}
	else if (elemIdx == 0)
	{
		if (_nElem == 1)
			return gBlock * 2.0 / deltaX;
		gBlock.block(0, _nNodes, _nNodes, 1) -= 0.5 * _invM00.col(_nNodes - 1);
		gBlock.block(0, _nNodes + 1, _nNodes, 1) += 0.5 * _invM00.col(_nNodes - 1);
	}
	else // last cell
	{
		gBlock.block(0, 0, _nNodes, 1) -= 0.5 * _invM00.col(0);
		gBlock.block(0, 1, _nNodes, 1) += 0.5 * _invM00.col(0);
	}

	return gBlock * (2.0 / deltaX);
}

Eigen::MatrixXd VariableCrossSectionConvectionDispersionOperatorBaseDG::DGjacobianConvBlock(unsigned int elemIdx)
{
	const double invHalfDeltaX = 2.0 / static_cast<double>(_deltaX);
	const double QOverEps = static_cast<double>(_QOverEps);

	Eigen::MatrixXd convBlock = Eigen::MatrixXd::Zero(_nNodes, _nNodes + 1);

	if (_curFwdFlow)
	{
		convBlock.block(0, 1, _nNodes, _nNodes) -= QOverEps * _invMM_A_times_DT_timesM00[elemIdx];

		convBlock.block(0, 0, _nNodes, 1) = -QOverEps * _invMM_A[elemIdx].col(0);

		convBlock.block(0, _nNodes, _nNodes, 1) += QOverEps * _invMM_A[elemIdx].col(_nNodes - 1);
	}
	else // backward flow
	{
		convBlock.block(0, 0, _nNodes, _nNodes) -= QOverEps * _invMM_A_times_DT_timesM00[elemIdx];

		convBlock.block(0, 0, _nNodes, 1) -= QOverEps * _invMM_A[elemIdx].col(0);

		convBlock.block(0, _nNodes, _nNodes, 1) = QOverEps * _invMM_A[elemIdx].col(_nNodes - 1);
	}

	return invHalfDeltaX * convBlock;
}

Eigen::MatrixXd VariableCrossSectionConvectionDispersionOperatorBaseDG::DGjacobianDispBlock(unsigned int elemIdx, unsigned int comp)
{
	const double invHalfDeltaX = 2.0 / static_cast<double>(_deltaX);

	Eigen::MatrixXd dispBlock = Eigen::MatrixXd::Zero(_nNodes, 3 * _nNodes + 2);
	Eigen::MatrixXd G_curr = getGBlock(elemIdx);

	// Volume: invMA * S_g * G_curr
	dispBlock.block(0, _nNodes, _nNodes, _nNodes + 2) = invHalfDeltaX * (_invMM_A_times_ST_AD[comp][elemIdx] * G_curr);

	const double Aleft = _flowArea[elemIdx * _nNodes];
	const double Aright = _flowArea[(elemIdx + 1) * _nNodes - 1];
	// dispersion evaluated exactly at each interface (matches the
	// position-dependent volume-term dispersion, see _dispAtInterfaces), so
	// this analytic Jacobian stays consistent with surfaceIntegralMainImpl's
	// residual (which uses the same table)
	const double dLeft = _dispAtInterfaces[comp][elemIdx];
	const double dRight = _dispAtInterfaces[comp][elemIdx + 1];

	// Left surface
	if (elemIdx > 0)
	{
		Eigen::MatrixXd G_prev = getGBlock(elemIdx - 1);
		dispBlock.block(0, 0, _nNodes, _nNodes + 2) +=
			invHalfDeltaX * 0.5 * Aleft * dLeft * _invMM_A[elemIdx].col(0) * G_prev.row(_nNodes - 1);
		dispBlock.block(0, _nNodes, _nNodes, _nNodes + 2) +=
			invHalfDeltaX * 0.5 * Aleft * dLeft * _invMM_A[elemIdx].col(0) * G_curr.row(0);
	}

	// Right surface
	if (elemIdx < _nElem - 1)
	{
		Eigen::MatrixXd G_next = getGBlock(elemIdx + 1);
		dispBlock.block(0, _nNodes, _nNodes, _nNodes + 2) -=
			invHalfDeltaX * 0.5 * Aright * dRight * _invMM_A[elemIdx].col(_nNodes - 1) * G_curr.row(_nNodes - 1);
		dispBlock.block(0, 2 * _nNodes, _nNodes, _nNodes + 2) -=
			invHalfDeltaX * 0.5 * Aright * dRight * _invMM_A[elemIdx].col(_nNodes - 1) * G_next.row(0);
	}

	return dispBlock;
}

void VariableCrossSectionConvectionDispersionOperatorBaseDG::calcConvDispDGSEMJacobian(linalg::JacobianMatrixView jacobian, Eigen::MatrixXd& jacInlet, const int offC)
{
	// The blocks assembled below are baked with the flow rate, which a dynamic flow rate changes
	// within a time section
	updateVelocityDependentOperators();

	const int strideNode = strideColNode();
	const int strideElem = strideColElement();
	const int strideColBound = strideNode - static_cast<int>(_nComp);

	/*======================================================*/
	/*         Dispersion Jacobian                          */
	/*======================================================*/

	for (unsigned int elem = 0; elem < _nElem; elem++)
	{
		linalg::BandedEigenSparseRowIterator elemJac(jacobian, offC + elem * strideElem);

		for (unsigned int i = 0; i < _nNodes; i++, elemJac += strideColBound)
		{
			for (unsigned int comp = 0; comp < _nComp; comp++, ++elemJac)
			{
				for (unsigned int j = 0; j < 3 * _nNodes + 2; j++)
				{
					const int relOffset = static_cast<int>(j) - static_cast<int>(_nNodes) - 1 - static_cast<int>(i);

					// The stencil of the boundary elements reaches outside the column,
					// where the block is zero but the entry does not exist
					const int point = static_cast<int>(elem * _nNodes + i) + relOffset;
					if (point < 0 || point >= static_cast<int>(_nPoints))
						continue;

					elemJac[relOffset * strideNode] = _DGjacDispBlocks[comp][elem](i, j);
				}
			}
		}
	}

	/*======================================================*/
	/*         Convection Jacobian                          */
	/*======================================================*/

	linalg::BandedEigenSparseRowIterator jacConv(jacobian, offC);

	if (_curFwdFlow)
	{
		jacInlet = _DGjacConvBlocks[0].col(0);

		for (unsigned int i = 0; i < _nNodes; i++, jacConv += strideColBound)
		{
			for (unsigned int comp = 0; comp < _nComp; comp++, ++jacConv)
			{
				for (unsigned int j = 1; j <= _nNodes; j++)
				{
					const int nodeOffset = static_cast<int>(j - 1) - static_cast<int>(i);
					jacConv[nodeOffset * strideNode] += _DGjacConvBlocks[0](i, j);
				}
			}
		}

		for (unsigned int elem = 1; elem < _nElem; elem++)
		{
			for (unsigned int i = 0; i < _nNodes; i++, jacConv += strideColBound)
			{
				for (unsigned int comp = 0; comp < _nComp; comp++, ++jacConv)
				{
					for (unsigned int j = 0; j < static_cast<unsigned int>(_DGjacConvBlocks[elem].cols()); j++)
					{
						const int nodeOffset = static_cast<int>(j) - 1 - static_cast<int>(i);
						jacConv[nodeOffset * strideNode] += _DGjacConvBlocks[elem](i, j);
					}
				}
			}
		}
	}
	else // backward flow
	{
		for (unsigned int elem = 0; elem < _nElem - 1; elem++)
		{
			for (unsigned int i = 0; i < _nNodes; i++, jacConv += strideColBound)
			{
				for (unsigned int comp = 0; comp < _nComp; comp++, ++jacConv)
				{
					for (unsigned int j = 0; j < static_cast<unsigned int>(_DGjacConvBlocks[elem].cols()); j++)
					{
						const int nodeOffset = static_cast<int>(j) - static_cast<int>(i);
						jacConv[nodeOffset * strideNode] += _DGjacConvBlocks[elem](i, j);
					}
				}
			}
		}

		jacInlet = _DGjacConvBlocks[_nElem - 1].col(_DGjacConvBlocks[_nElem - 1].cols() - 1);

		for (unsigned int i = 0; i < _nNodes; i++, jacConv += strideColBound)
		{
			for (unsigned int comp = 0; comp < _nComp; comp++, ++jacConv)
			{
				for (unsigned int j = 0; j < _nNodes; j++)
				{
					const int nodeOffset = static_cast<int>(j) - static_cast<int>(i);
					jacConv[nodeOffset * strideNode] += _DGjacConvBlocks[_nElem - 1](i, j);
				}
			}
		}
	}

	_newStaticJac = false;
}

// ============================================================================
//  calcTransportJacobian
// ============================================================================

template <typename StateType>
int VariableCrossSectionConvectionDispersionOperatorBaseDG::calcTransportJacobian(const IModel&, double t, unsigned int secIdx, linalg::JacobianMatrixView jacobian, Eigen::MatrixXd& jacInlet, const int bulkOffset, const StateType* const /*y*/)
{
	calcConvDispDGSEMJacobian(jacobian, jacInlet, bulkOffset);
	return jacobian.isCompressed();
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::calcTransportJacobian(
	const IModel& model, double t, unsigned int secIdx,
	linalg::JacobianMatrixView jacobian,
	Eigen::MatrixXd& jacInlet, int bulkOffset, double const* y)
{
	return calcTransportJacobian<double>(model, t, secIdx, jacobian, jacInlet, bulkOffset, y);
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::calcTransportJacobian(
	const IModel& model, double t, unsigned int secIdx,
	linalg::JacobianMatrixView jacobian,
	Eigen::MatrixXd& jacInlet, int bulkOffset, active const* y)
{
	return calcTransportJacobian<active>(model, t, secIdx, jacobian, jacInlet, bulkOffset, y);
}

// ============================================================================
//  residual overloads
// ============================================================================

int VariableCrossSectionConvectionDispersionOperatorBaseDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, double* res, Eigen::SparseMatrix<double, Eigen::RowMajor>& jac)
{
	return residualImpl<double, double, double, linalg::BandedEigenSparseRowIterator, true>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator(jac, offsetC()));
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, active* res, Eigen::SparseMatrix<double, Eigen::RowMajor>& jac)
{
	return residualImpl<double, active, active, linalg::BandedEigenSparseRowIterator, true>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator(jac, offsetC()));
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, double* res, WithoutParamSensitivity)
{
	return residualImpl<double, double, double, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, active* res, WithParamSensitivity)
{
	return residualImpl<double, active, active, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::residual(const IModel& model, double t, unsigned int secIdx, active const* y, double const* yDot, active* res, WithParamSensitivity)
{
	return residualImpl<active, active, active, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

int VariableCrossSectionConvectionDispersionOperatorBaseDG::residual(const IModel& model, double t, unsigned int secIdx, active const* y, double const* yDot, active* res, WithoutParamSensitivity)
{
	return residualImpl<active, active, active, linalg::BandedEigenSparseRowIterator, false>(model, t, secIdx, y, yDot, res, linalg::BandedEigenSparseRowIterator());
}

template <typename StateType, typename ResidualType, typename ParamType, typename RowIteratorType, bool wantJac>
int VariableCrossSectionConvectionDispersionOperatorBaseDG::residualImpl(const IModel& model, double t, unsigned int secIdx, StateType const* y, double const* yDot, ResidualType* res, RowIteratorType /*jacBegin*/)
{
	// A velocity dependent dispersion is baked into the operators used below, so they have to
	// follow a flow rate that changes within a time section
	updateVelocityDependentOperators();

	for (unsigned int comp = 0; comp < _nComp; comp++)
	{
		StateType const* yBulk = y + offsetC() + comp;
		ResidualType* resBulk = res + offsetC() + comp;

		// Initialise residual with dc/dt
		if (yDot)
		{
			for (unsigned int i = 0; i < _nPoints; i++)
				resBulk[i * _strideNode] = static_cast<ResidualType>(yDot[offsetC() + comp + i * _strideNode]);
		}
		else
		{
			for (unsigned int i = 0; i < _nPoints; i++)
				resBulk[i * _strideNode] = ResidualType(0.0);
		}

		// Copy over inlet ghost node
		_inletC = y[comp];

		// ----------------------------------------------------------------
		// Step 1: auxiliary variable g = (2/deltaX) * dc/dx
		// ----------------------------------------------------------------

		StateType* g = reinterpret_cast<StateType*>(_auxState);
		int strideNode_g = 1u;
		int strideElem_g = _nNodes;

		for (int i = 0; i < _nPoints; i++)
			g[i] = StateType(0.0);

		Eigen::Map<const Vector<StateType, Dynamic>, 0, InnerStride<Dynamic>> yMap(yBulk, _nPoints, InnerStride<Dynamic>(_strideNode));
		Eigen::Map<Vector<StateType, Dynamic>, 0, InnerStride<>> gMap(g, _nPoints, InnerStride<>(strideNode_g));

		// g = - D c
		volumeIntegralAuxImpl<StateType, StateType>(yMap, gMap);

		// c^{*,d} = 0.5 (c^- + c^+)
		InterfaceFluxAuxiliaryImpl<StateType>(yBulk, _strideNode, _strideElem);

		// g = - D c - M^{(0,0),-1} * B * [c - c*]
		surfaceIntegralAuxImpl<StateType, StateType>(yBulk, g, _strideNode, _strideElem, strideNode_g, strideElem_g);

		// g = 2/dx_i * (- D c - M^{(0,0),-1} * B * [c - c*])
		gMap *= static_cast<StateType>(2.0 / _deltaX);

		// ----------------------------------------------------------------
		// Step 2: numerical fluxes c^{*,a} and g^{*,d}
		// ----------------------------------------------------------------

		// c^{*,a} = c^-, g^{*,d} = 0.5 (g^- + g^+)
		computeNumericalFluxes<StateType>(yBulk);

		// ----------------------------------------------------------------
		// Step 3: main equation volume and surface integrals
		// ----------------------------------------------------------------

		surfaceIntegralMainImpl<StateType, ResidualType>(resBulk, comp);

		volumeIntegralMainImpl<StateType, ResidualType>(yBulk, resBulk, g, comp);
	}

	return 0;
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::setParameter(const ParameterId& pId, double value)
{
	if (_dispersionDep && _dispersionDep->hasParameter(pId))
	{
		_dispersionDep->setParameter(pId, value);
		return true;
	}

	if (!_dispersionCompIndep)
		return false;

	if ((pId.name != hashString("COL_DISPERSION")) || (pId.component != CompIndep) ||
		(pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep) ||
		(pId.particleType != ParTypeIndep))
		return false;

	if (_colDispersion.size() > _nComp)
	{
		if (pId.section == SectionIndep) return false;
		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[pId.section * _nComp + i].setValue(value);
	}
	else
	{
		if (pId.section != SectionIndep) return false;
		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[i].setValue(value);
	}
	return true;
}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::setSensitiveParameterValue(const std::unordered_set<active*>& sensParams, const ParameterId& pId, double value)
{
	if (_dispersionDep)
	{
		active* const param = _dispersionDep->getParameter(pId);
		if (param) { param->setValue(value); return true; }
				}

	if (!_dispersionCompIndep)
		return false;

	if ((pId.name != hashString("COL_DISPERSION")) || (pId.component != CompIndep) ||
		(pId.boundState != BoundStateIndep) || (pId.reaction != ReactionIndep) ||
		(pId.particleType != ParTypeIndep))
		return false;

	if (_colDispersion.size() > _nComp)
	{
		if (pId.section == SectionIndep) return false;
		if (!contains(sensParams, &_colDispersion[pId.section * _nComp])) return false;
		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[pId.section * _nComp + i].setValue(value);
	}
	else
	{
		if (pId.section != SectionIndep) return false;
		if (!contains(sensParams, &_colDispersion[0])) return false;
		for (unsigned int i = 0; i < _nComp; ++i)
			_colDispersion[i].setValue(value);
		}
	return true;
	}

bool VariableCrossSectionConvectionDispersionOperatorBaseDG::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
{
	// Geometry and axial dispersion enter this operator through its DG operator matrices, which are
	// assembled once in double precision. Seeding one of these parameters would yield a sensitivity
	// that silently ignores every contribution carried by those matrices. Building the matrices in
	// the active type instead is not implemented.
	const auto rejectIfNamed = [&](const char* pName, const char* workaround)
		{
			if (pId.name != hashStringRuntime(pName))
				return;

			throw InvalidParameterException(std::string("Sensitivities for ") + pName +
				" are not available for this configuration. " + workaround);
		};

	if (_geometryType == GeometryType::AxialFlowCylinder)
	{
		const char* const useCollocationOrFV = "Use collocation DG (USE_COLLOCATION_DG = 1) or the FV discretization, which support this sensitivity.";

		rejectIfNamed("COL_DISPERSION", useCollocationOrFV);
		rejectIfNamed("BED_LENGTH", useCollocationOrFV);
		rejectIfNamed("COL_RADIUS_SMALL_END", "Use collocation DG (USE_COLLOCATION_DG = 1) or the FV discretization, which support this sensitivity.");
		rejectIfNamed("COL_RADIUS_LARGE_END", "Use collocation DG (USE_COLLOCATION_DG = 1) or the FV discretization, which support this sensitivity.");
	}
	else
	{
		rejectIfNamed("COL_DISPERSION", "Use the FV discretization.");
		rejectIfNamed("BED_LENGTH", "Use the FV discretization, which rebuilds its cell geometry when the bed length changes. An equidistant grid is required for that; a GRID_FACES grid cannot follow the bed length and rejects this sensitivity as well.");
		rejectIfNamed("COL_RADIUS_SMALL_END", "Approximate this sensitivity with finite differences, no implemented spatial discretization supports this sensitivity.");
		rejectIfNamed("COL_RADIUS_LARGE_END", "Approximate this sensitivity with finite differences, no implemented spatial discretization supports this sensitivity.");
	}

	return false;
}

template int AxialConvectionDispersionOperatorBaseCollocationDG::calcTransportJacobian<double>(const IModel&, double t, unsigned int secIdx, linalg::JacobianMatrixView, Eigen::MatrixXd&, const int, const double* const);
template int AxialConvectionDispersionOperatorBaseCollocationDG::calcTransportJacobian<active>(const IModel&, double t, unsigned int secIdx, linalg::JacobianMatrixView, Eigen::MatrixXd&, const int, const active* const);
template int VariableCrossSectionConvectionDispersionOperatorBaseDG::calcTransportJacobian<double>(const IModel&, double, unsigned int, linalg::JacobianMatrixView, Eigen::MatrixXd&, const int, const double* const);
template int VariableCrossSectionConvectionDispersionOperatorBaseDG::calcTransportJacobian<active>(const IModel&, double, unsigned int, linalg::JacobianMatrixView, Eigen::MatrixXd&, const int, const active* const);

}  // namespace parts

}  // namespace model

}  // namespace cadet
