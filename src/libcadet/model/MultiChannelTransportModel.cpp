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
#include "ExchangeModelFactory.hpp"
#include "ParamReaderHelper.hpp"
#include "ParamReaderScopes.hpp"
#include "cadet/Exceptions.hpp"
#include "cadet/ExternalFunction.hpp"
#include "cadet/SolutionRecorder.hpp"
#include "ConfigurationHelper.hpp"
#include "model/ReactionModel.hpp"
#include "model/ExchangeModel.hpp"
#include "SimulationTypes.hpp"

#include "Stencil.hpp"
#include "Weno.hpp"
#include "AdUtils.hpp"
#include "SensParamUtil.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <algorithm>
#include <functional>
#include <numeric>

#include "ParallelSupport.hpp"
#ifdef CADET_PARALLELIZE
	#include <tbb/parallel_for.h>
#endif

namespace
{

cadet::model::MultiplexMode readAndRegisterMultiplexParam(cadet::IParameterProvider& paramProvider, std::unordered_map<cadet::ParameterId, cadet::active*>& parameters, std::vector<cadet::active>& values, const std::string& name, unsigned int nAxial, unsigned int nChannel, unsigned int nParType, cadet::UnitOpIdx uoi)
{
	cadet::model::MultiplexMode mode = cadet::model::MultiplexMode::Independent;
	readScalarParameterOrArray(values, paramProvider, name, 1);
	if (paramProvider.exists(name + "_MULTIPLEX"))
	{
		const int modeConfig = paramProvider.getInt(name + "_MULTIPLEX");
		if (modeConfig == 0)
		{
			mode = cadet::model::MultiplexMode::Independent;
			if (values.size() != nParType)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nParType) + ")");
		}
		else if (modeConfig == 1)
		{
			mode = cadet::model::MultiplexMode::Radial;
			if (values.size() != nChannel * nParType)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nChannel * nParType) + ")");
		}
		else if (modeConfig == 2)
		{
			mode = cadet::model::MultiplexMode::Axial;
			if (values.size() != nAxial * nParType)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nAxial * nParType) + ")");
		}
		else if (modeConfig == 3)
		{
			mode = cadet::model::MultiplexMode::AxialRadial;
			if (values.size() != nAxial * nChannel * nParType)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nAxial * nChannel * nParType) + ")");
		}
		else
			throw cadet::InvalidParameterException("Unsupported multiplex mode of field " + name + "_MULTIPLEX, must be in {0, 1, 2, 3} but is " + std::to_string(modeConfig));
	}
	else
	{
		if (values.size() == nParType)
			mode = cadet::model::MultiplexMode::Independent;
		else if (values.size() == nChannel * nParType)
			mode = cadet::model::MultiplexMode::Radial;
		else if (values.size() == nAxial * nParType)
			mode = cadet::model::MultiplexMode::Axial;
		else if (values.size() == nChannel * nAxial * nParType)
			mode = cadet::model::MultiplexMode::AxialRadial;
		else
			throw cadet::InvalidParameterException("Could not infer multiplex mode of field " + name + ", set " + name + "_MULTIPLEX or change number of elements");
	}

	const cadet::StringHash nameHash = cadet::hashStringRuntime(name);
	switch (mode)
	{
		case cadet::model::MultiplexMode::Independent:
			{
				std::vector<cadet::active> p(nAxial * nChannel * nParType);
				for (unsigned int s = 0; s < nAxial * nChannel; ++s)
					std::copy(values.begin(), values.end(), p.begin() + s * nParType);

				values = std::move(p);

				for (unsigned int s = 0; s < nParType; ++s)
					parameters[cadet::makeParamId(nameHash, uoi, cadet::CompIndep, s, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep)] = &values[s];
			}
			break;
		case cadet::model::MultiplexMode::Radial:
			{
				std::vector<cadet::active> p(nAxial * nChannel * nParType);
				for (unsigned int s = 0; s < nAxial; ++s)
					std::copy(values.begin(), values.end(), p.begin() + s * nParType * nChannel);

				values = std::move(p);

				for (unsigned int s = 0; s < nChannel; ++s)
				{
					for (unsigned int i = 0; i < nParType; ++i)
						parameters[cadet::makeParamId(nameHash, uoi, cadet::CompIndep, i, cadet::BoundStateIndep, s, cadet::SectionIndep)] = &values[s * nParType + i];
				}
			}
			break;
		case cadet::model::MultiplexMode::Axial:
			{
				std::vector<cadet::active> p(nAxial * nChannel * nParType);
				for (unsigned int i = 0; i < nAxial; ++i)
				{
					for (unsigned int j = 0; j < nChannel; ++j)
						std::copy(values.begin() + i * nParType, values.begin() + (i+1) * nParType, p.begin() + i * nChannel * nParType + j * nParType);
				}

				values = std::move(p);

				for (unsigned int s = 0; s < nAxial; ++s)
				{
					for (unsigned int i = 0; i < nParType; ++i)
						parameters[cadet::makeParamId(nameHash, uoi, cadet::CompIndep, i, cadet::BoundStateIndep, cadet::ReactionIndep, s)] = &values[s * nParType * nChannel + i];
				}
			}
			break;
		case cadet::model::MultiplexMode::AxialRadial:
			cadet::registerParam3DArray(parameters, values, [=](bool multi, unsigned int ax, unsigned int rad, unsigned int pt) { return cadet::makeParamId(nameHash, uoi, cadet::CompIndep, pt, cadet::BoundStateIndep, rad, ax); }, nParType, nChannel);
			break;
		case cadet::model::MultiplexMode::RadialSection:
		case cadet::model::MultiplexMode::Component:
		case cadet::model::MultiplexMode::ComponentRadial:
		case cadet::model::MultiplexMode::ComponentRadialSection:
		case cadet::model::MultiplexMode::ComponentSection:
		case cadet::model::MultiplexMode::Section:
		case cadet::model::MultiplexMode::Type:
		case cadet::model::MultiplexMode::ComponentType:
		case cadet::model::MultiplexMode::ComponentSectionType:
			cadet_assert(false);
			break;
	}

	return mode;
}

bool multiplexParameterValue(const cadet::ParameterId& pId, cadet::StringHash nameHash, cadet::model::MultiplexMode mode, std::vector<cadet::active>& data, unsigned int nAxial, unsigned int nChannel, unsigned int nParType, double value, std::unordered_set<cadet::active*> const* sensParams)
{
	if (pId.name != nameHash)
		return false;

	switch (mode)
	{
		case cadet::model::MultiplexMode::Independent:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.particleType]))
					return false;

				for (unsigned int i = 0; i < nAxial * nChannel; ++i)
					data[i * nParType + pId.particleType].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::Radial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction == cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.reaction * nParType + pId.particleType]))
					return false;

				for (unsigned int i = 0; i < nAxial; ++i)
					data[i * nChannel * nParType + pId.reaction * nParType + pId.particleType].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::Axial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.section * nParType * nChannel + pId.particleType]))
					return false;

				for (unsigned int i = 0; i < nChannel; ++i)
					data[pId.section * nParType * nChannel + i * nParType + pId.particleType].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::AxialRadial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction == cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.section * nParType * nChannel + pId.reaction * nParType + pId.particleType]))
					return false;

				data[pId.section * nParType * nChannel + pId.reaction * nParType + pId.particleType].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::RadialSection:
		case cadet::model::MultiplexMode::Component:
		case cadet::model::MultiplexMode::ComponentRadial:
		case cadet::model::MultiplexMode::ComponentRadialSection:
		case cadet::model::MultiplexMode::ComponentSection:
		case cadet::model::MultiplexMode::Section:
		case cadet::model::MultiplexMode::Type:
		case cadet::model::MultiplexMode::ComponentType:
		case cadet::model::MultiplexMode::ComponentSectionType:
			cadet_assert(false);
			break;
	}

	return false;
}

bool multiplexParameterAD(const cadet::ParameterId& pId, cadet::StringHash nameHash, cadet::model::MultiplexMode mode, std::vector<cadet::active>& data, unsigned int nAxial, unsigned int nChannel, unsigned int nParType, unsigned int adDirection, double adValue, std::unordered_set<cadet::active*>& sensParams)
{
	if (pId.name != nameHash)
		return false;

	switch (mode)
	{
		case cadet::model::MultiplexMode::Independent:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.particleType]);

				for (unsigned int i = 0; i < nAxial * nChannel; ++i)
					data[i * nParType + pId.particleType].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::Radial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction == cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.reaction * nParType + pId.particleType]);

				for (unsigned int i = 0; i < nAxial; ++i)
					data[i * nChannel * nParType + pId.reaction * nParType + pId.particleType].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::Axial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.section * nParType * nChannel + pId.particleType]);

				for (unsigned int i = 0; i < nChannel; ++i)
					data[pId.section * nParType * nChannel + i * nParType + pId.particleType].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::AxialRadial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction == cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.section * nParType * nChannel + pId.reaction * nParType + pId.particleType]);
				data[pId.section * nParType * nChannel + pId.reaction * nParType + pId.particleType].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::RadialSection:
		case cadet::model::MultiplexMode::Component:
		case cadet::model::MultiplexMode::ComponentRadial:
		case cadet::model::MultiplexMode::ComponentRadialSection:
		case cadet::model::MultiplexMode::ComponentSection:
		case cadet::model::MultiplexMode::Section:
		case cadet::model::MultiplexMode::Type:
		case cadet::model::MultiplexMode::ComponentType:
		case cadet::model::MultiplexMode::ComponentSectionType:
			cadet_assert(false);
			break;
	}

	return false;
}


}  // namespace


namespace cadet
{

namespace model
{

MultiChannelTransportModel::MultiChannelTransportModel(UnitOpIdx unitOpIdx) : UnitOperationBase(unitOpIdx),
	_jacInlet(),
	_analyticJac(true), _jacobianAdDirs(0), _curSecIdx(0), _factorizeJacobian(false), _tempState(nullptr),
	_initC(0), _singleRadiusInitC(true), _initState(0), _initStateDot(0)
{
}

MultiChannelTransportModel::~MultiChannelTransportModel() CADET_NOEXCEPT
{
	delete[] _tempState;
	_reaction.clearDynamicReactionModels();
}

unsigned int MultiChannelTransportModel::numDofs() const CADET_NOEXCEPT
{
	// Column bulk DOFs: nCol * nComp * nChannel
	// Inlet DOFs: nComp * nChannel
	return _disc.nCol * _disc.nChannel * _disc.nComp + _disc.nComp * _disc.nChannel;
}

unsigned int MultiChannelTransportModel::numPureDofs() const CADET_NOEXCEPT
{
	// Column bulk DOFs: nCol * nComp * nChannel
	return _disc.nCol * _disc.nChannel * _disc.nComp;
}


bool MultiChannelTransportModel::usesAD() const CADET_NOEXCEPT
{
#ifdef CADET_CHECK_ANALYTIC_JACOBIAN
	// We always need AD if we want to check the analytical Jacobian
	return true;
#else
	// We only need AD if we are not computing the Jacobian analytically
	return !_analyticJac;
#endif
}

bool MultiChannelTransportModel::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper)
{
	// ==== Read discretization
	const int nComp = paramProvider.getInt("NCOMP");
	if (nComp < 1)
		throw InvalidParameterException("Field NCOMP has to be at least 1, but is " + std::to_string(nComp));

	// _disc.nChannel is unsigned, so a negative value has to be rejected before the assignment
	const int nChannel = paramProvider.getInt("NCHANNEL");
	if (nChannel < 1)
		throw InvalidParameterException("NCHANNEL must be > 0, but is " + std::to_string(nChannel));

	_disc.nComp = static_cast<unsigned int>(nComp);
	_disc.nChannel = static_cast<unsigned int>(nChannel);

	paramProvider.pushScope("discretization");

	const int nCol = paramProvider.getInt("NCOL");
	if (nCol < 1)
		throw InvalidParameterException("Field NCOL has to be at least 1, but is " + std::to_string(nCol));

	_disc.nCol = static_cast<unsigned int>(nCol);

	// Determine whether analytic Jacobian should be used but don't set it right now.
	// We need to setup Jacobian matrices first.
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
	const bool analyticJac = paramProvider.getBool("USE_ANALYTIC_JACOBIAN");
#else
	const bool analyticJac = false;
#endif

	// Allocate space for initial conditions
	_initC.resize(_disc.nComp * _disc.nChannel);

	// Create nonlinear solver for consistent initialization
	configureNonlinearSolver(paramProvider);

	paramProvider.popScope();

	// Allocate memory
	Indexer idxr(_disc);

	_jacInlet.resize(_disc.nComp * _disc.nChannel);

	// Set whether analytic Jacobian is used
	useAnalyticJacobian(analyticJac);

	// ==== Construct and configure dynamic reaction model
	bool reactionConfSuccess = true;
	
	_reaction.clearDynamicReactionModels();
	if (paramProvider.exists("NREAC_LIQUID"))
	{
		int nReactions = paramProvider.getInt("NREAC_LIQUID");
		reactionConfSuccess = _reaction.configureDiscretization("liquid",
			nReactions,
			_disc.nComp,
			nullptr,
			nullptr,
			paramProvider,
			helper) && reactionConfSuccess;
	}
	else
	{
		_reaction.empty();
	}

	
	clearExchangeModels();

	_exchange.push_back(nullptr);

	if (paramProvider.exists("EXCHANGE_MODEL"))
		_exchange[0] = helper.createExchangeModel(paramProvider.getString("EXCHANGE_MODEL"));

	if (!_exchange[0])
		_exchange[0] = helper.createExchangeModel("LINEAR");

	bool exchangeConfSuccess = true;
	exchangeConfSuccess = _exchange[0]->configureModelDiscretization(paramProvider, _disc.nComp, _disc.nChannel, _disc.nCol);

	const bool transportSuccess = _convDispOp.configureModelDiscretization(paramProvider, helper, _disc.nComp, _disc.nCol, _disc.nChannel, reactionConfSuccess);
	_convDispOp.setConservedMoieties(&_reaction.conservedMoieties("liquid"));

	// Setup the memory for tempState based on state vector
	_tempState = new double[numDofs()];

	return transportSuccess && reactionConfSuccess && exchangeConfSuccess;
}

bool MultiChannelTransportModel::configure(IParameterProvider& paramProvider)
{
	_parameters.clear();

	bool dynReactionConfSuccess = true;
	
	if (paramProvider.exists("NREAC_LIQUID"))
		dynReactionConfSuccess = _reaction.configure("liquid", 0, _unitOpIdx, paramProvider, false) && dynReactionConfSuccess;

	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		_jacInlet.resize(_disc.nComp * _disc.nComp * _disc.nChannel);

	const bool transportSuccess = _convDispOp.configure(_unitOpIdx, paramProvider, _parameters);

	// Add parameters to map

	// Register initial conditions parameters
	registerParam1DArray(_parameters, _initC, [=, this](bool multi, unsigned int comp) { return makeParamId(hashString("INIT_C"), _unitOpIdx, comp, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep); });
	if (_disc.nChannel > 1)
		registerParam2DArray(_parameters, _initC, [=, this](bool multi, unsigned int rad, unsigned int comp) { return makeParamId(hashString("INIT_C"), _unitOpIdx, comp, ParTypeIndep, BoundStateIndep, rad, SectionIndep); }, _disc.nComp);

	// Reconfigure exchange model
	bool exchangeConfSuccess = true;
	exchangeConfSuccess = _exchange[0]->configure( paramProvider, _unitOpIdx, _parameters);

	return transportSuccess && dynReactionConfSuccess && exchangeConfSuccess;
}


unsigned int MultiChannelTransportModel::threadLocalMemorySize() const CADET_NOEXCEPT
{
	LinearMemorySizer lms;

	// Memory for residualImpl()
	for (auto i = 0; i < _reaction.getDynReactionVector("liquid").size(); i++)
	{
		if (_reaction.getDynReactionVector("liquid")[i] && _reaction.getDynReactionVector("liquid")[i]->requiresWorkspace())
			lms.fitBlock(_reaction.getDynReactionVector("liquid")[i]->workspaceSize(_disc.nComp, 0, nullptr));
	}
	// conserved moiety
	lms.add<active>(_disc.nComp);
	lms.add<double>(_disc.nComp);
	lms.commit();
	const std::size_t resImplSize = lms.bufferSize();

	// Memory for consistentInitialState()
	lms.add<double>(_nonlinearSolver->workspaceSize(_disc.nComp));
	lms.add<double>(_disc.nComp);
	lms.add<double>(_disc.nComp);
	lms.addBlock(resImplSize);
	lms.commit();

	// Memory for consistentInitialSensitivity()
	lms.add<double>(_disc.nComp); // rhs
	lms.add<double>(_disc.nComp); // scaleFactors
	lms.addBlock(resImplSize);
	lms.commit();

	return lms.bufferSize();
}

unsigned int MultiChannelTransportModel::numAdDirsForJacobian() const CADET_NOEXCEPT
{
	return _convDispOp.numAdDirsForJacobian();
}

void MultiChannelTransportModel::useAnalyticJacobian(const bool analyticJac)
{
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
	_analyticJac = analyticJac;
	if (!_analyticJac)
		_jacobianAdDirs = numAdDirsForJacobian();
	else
		_jacobianAdDirs = 0;
#else
	// If CADET_CHECK_ANALYTIC_JACOBIAN is active, we always enable AD for comparison and use it in simulation
	_analyticJac = false;
	_jacobianAdDirs = numAdDirsForJacobian();
#endif
}

void MultiChannelTransportModel::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx, const ConstSimulationState& simState, const AdJacobianParams& adJac)
{
	_curSecIdx = secIdx;

	// ConvectionDispersionOperator updates the velocities and the flow directions
	_convDispOp.notifyDiscontinuousSectionTransition(t, secIdx);

	updateInletJacobian();
}

/**
 * @brief Rebuilds the matrix connecting the inlet DOFs to the inlet adjacent channel cells
 * @details The entries of this block scale with the current interstitial velocity, so the block has
 *          to be rebuilt whenever the velocity changes: at a section transition, and, for dynamic
 *          flow rates, on every call of setFlowRates() within a section. A stale block does not only
 *          degrade the Newton matrix, it enters multiplyWithJacobian() and thereby the forward
 *          sensitivity residual directly, where the error does not cancel out.
 */
void MultiChannelTransportModel::updateInletJacobian() CADET_NOEXCEPT
{
	Indexer idxr(_disc);

	// Setup the matrix connecting inlet DOFs to first column cells
	_jacInlet.clear();

	// With conserved moieties, the inlet enters the moiety rows of the first (forward flow) or last (backward flow) cell
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (cm.hasRapidEquilibrium())
	{
		const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
		for (unsigned int rad = 0; rad < _disc.nChannel; ++rad)
		{
			const double f = _convDispOp.inletFactor(_curSecIdx, rad);
			const unsigned int offset = (_convDispOp.currentVelocity(rad) >= 0.0) ? 0 : (_disc.nCol - 1) * idxr.strideColAxialCell();

			for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				{
					if (L(moiety, comp) != 0.0)
						_jacInlet.addElement(offset + moiety * idxr.strideColComp() + rad * idxr.strideChannelCell(), comp, L(moiety, comp) * f);
				}
			}
		}
		return;
	}

	for (unsigned int rad = 0; rad < _disc.nChannel; ++rad)
	{
		const double f = _convDispOp.inletFactor(_curSecIdx, rad);
		if (_convDispOp.currentVelocity(rad) >= 0.0)
		{
			// Forwards flow

			// Place entries for inlet DOF to first axial cell conversion
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				_jacInlet.addElement(comp * idxr.strideColComp() + rad * idxr.strideChannelCell(), comp, f);
		}
		else
		{
			// Backwards flow

			// Place entries for inlet DOF to last column cell conversion
			const unsigned int offset = (_disc.nCol - 1) * idxr.strideColAxialCell();
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
				_jacInlet.addElement(offset + comp * idxr.strideColComp() + rad * idxr.strideChannelCell(), comp, f);
		}
	}
}

void MultiChannelTransportModel::setFlowRates(active const* in, active const* out) CADET_NOEXCEPT
{
	_convDispOp.setFlowRates(in, out);

	// Dynamic flow rates change the velocities within a time section, which the inlet Jacobian
	// block scales with
	updateInletJacobian();
}

void MultiChannelTransportModel::reportSolution(ISolutionRecorder& recorder, double const* const solution) const
{
	Exporter expr(_disc, *this, solution);
	recorder.beginUnitOperation(_unitOpIdx, *this, expr);
	recorder.endUnitOperation();
}

void MultiChannelTransportModel::reportSolutionStructure(ISolutionRecorder& recorder) const
{
	Exporter expr(_disc, *this, nullptr);
	recorder.unitOperationStructure(_unitOpIdx, *this, expr);
}


unsigned int MultiChannelTransportModel::requiredADdirs() const CADET_NOEXCEPT
{
#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
	return _jacobianAdDirs;
#else
	// If CADET_CHECK_ANALYTIC_JACOBIAN is active, we always need the AD directions for the Jacobian
	return numAdDirsForJacobian();
#endif
}

void MultiChannelTransportModel::prepareADvectors(const AdJacobianParams& adJac) const
{
	// Early out if AD is disabled
	if (!adJac.adY)
		return;

	Indexer idxr(_disc);

	_convDispOp.prepareADvectors(adJac);
}

/**
 * @brief Extracts the system Jacobian from band compressed AD seed vectors
 * @param [in] adRes Residual vector of AD datatypes with band compressed seed vectors
 * @param [in] adDirOffset Number of AD directions used for non-Jacobian purposes (e.g., parameter sensitivities)
 */
void MultiChannelTransportModel::extractJacobianFromAD(active const* const adRes, unsigned int adDirOffset)
{
	_convDispOp.extractJacobianFromAD(adRes + _disc.nComp * _disc.nChannel, adDirOffset);
}

#ifdef CADET_CHECK_ANALYTIC_JACOBIAN

/**
 * @brief Compares the analytical Jacobian with a Jacobian derived by AD
 * @details The analytical Jacobian is assumed to be stored in the corresponding band matrices.
 * @param [in] adRes Residual vector of AD datatypes with band compressed seed vectors
 * @param [in] adDirOffset Number of AD directions used for non-Jacobian purposes (e.g., parameter sensitivities)
 */
void MultiChannelTransportModel::checkAnalyticJacobianAgainstAd(active const* const adRes, unsigned int adDirOffset) const
{
}

#endif

int MultiChannelTransportModel::residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidual);

	// Evaluate residual do not compute Jacobian or parameter sensitivities
	return residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
}
int MultiChannelTransportModel::jacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidual);

	_factorizeJacobian = true;

	if (_analyticJac)
		return residual(simTime, simState, res, adJac, threadLocalMem, true, false);
	else
		return residualWithJacobian(simTime, ConstSimulationState{ simState.vecStateY, nullptr }, nullptr, adJac, threadLocalMem);
}

int MultiChannelTransportModel::residualWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidual);

	// Evaluate residual, use AD for Jacobian if required but do not evaluate parameter derivatives
	return residual(simTime, simState, res, adJac, threadLocalMem, true, false);
}

int MultiChannelTransportModel::residual(const SimulationTime& simTime, const ConstSimulationState& simState, double* const res,
	const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem, bool updateJacobian, bool paramSensitivity)
{
	if (updateJacobian)
	{
		_factorizeJacobian = true;

#ifndef CADET_CHECK_ANALYTIC_JACOBIAN
		if (_analyticJac)
		{
			if (paramSensitivity)
			{
				const int retCode = residualImpl<double, active, active, true>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

				// Copy AD residuals to original residuals vector
				if (res)
					ad::copyFromAd(adJac.adRes, res, numDofs());

				return retCode;
			}
			else
				return residualImpl<double, double, double, true>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
		}
		else
		{
			// Compute Jacobian via AD

			// Copy over state vector to AD state vector (without changing directional values to keep seed vectors)
			// and initialize residuals with zero (also resetting directional values)
			ad::copyToAd(simState.vecStateY, adJac.adY, numDofs());
			// @todo Check if this is necessary
			ad::resetAd(adJac.adRes, numDofs());

			// Evaluate with AD enabled
			int retCode = 0;
			if (paramSensitivity)
				retCode = residualImpl<active, active, active, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);
			else
				retCode = residualImpl<active, active, double, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

			// Copy AD residuals to original residuals vector
			if (res)
				ad::copyFromAd(adJac.adRes, res, numDofs());

			// Extract Jacobian
			extractJacobianFromAD(adJac.adRes, adJac.adDirOffset);

			return retCode;
		}
#else
		// Compute Jacobian via AD

		// Copy over state vector to AD state vector (without changing directional values to keep seed vectors)
		// and initialize residuals with zero (also resetting directional values)
		ad::copyToAd(simState.vecStateY, adJac.adY, numDofs());
		// @todo Check if this is necessary
		ad::resetAd(adJac.adRes, numDofs());

		// Evaluate with AD enabled
		int retCode = 0;
		if (paramSensitivity)
			retCode = residualImpl<active, active, active, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);
		else
			retCode = residualImpl<active, active, double, false>(simTime.t, simTime.secIdx, adJac.adY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

		// Only do comparison if we have a residuals vector (which is not always the case)
		if (res)
		{
			// Evaluate with analytical Jacobian which is stored in the band matrices
			retCode = residualImpl<double, double, double, true>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);

			// Compare AD with anaytic Jacobian
			checkAnalyticJacobianAgainstAd(adJac.adRes, adJac.adDirOffset);
		}

		// Extract Jacobian
		extractJacobianFromAD(adJac.adRes, adJac.adDirOffset);

		return retCode;
#endif
	}
	else
	{
		if (paramSensitivity)
		{
			// initialize residuals with zero
			// @todo Check if this is necessary
			ad::resetAd(adJac.adRes, numDofs());

			const int retCode = residualImpl<double, active, active, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adJac.adRes, threadLocalMem);

			// Copy AD residuals to original residuals vector
			if (res)
				ad::copyFromAd(adJac.adRes, res, numDofs());

			return retCode;
		}
		else
			return residualImpl<double, double, double, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, res, threadLocalMem);
	}
}

template <typename StateType, typename ResidualType, typename ParamType, bool wantJac>
int MultiChannelTransportModel::residualImpl(double t, unsigned int secIdx, StateType const* const y, double const* const yDot, ResidualType* const res, util::ThreadLocalStorage& threadLocalMem)
{
	// Handle inlet DOFs, which are simply copied to res
	for (unsigned int i = 0; i < _disc.nComp * _disc.nChannel; ++i)
	{
		res[i] = y[i];
	}

	_convDispOp.residual(*this, t, secIdx, y, yDot, res, wantJac, typename ParamSens<ParamType>::enabled());
	
	linalg::BandedSparseRowIterator jacbegin = _convDispOp.getJacRowIterator(0);
	if (_disc.nChannel >= 1) {
		_exchange[0]->residual(y, res, typename ParamSens<ParamType>::enabled(), wantJac, jacbegin);
	}
	

	if (!_reaction.getDynReactionVector("liquid")[0])
		return 0;

	// Get offsets
	Indexer idxr(_disc);
	StateType const* yC = y + idxr.offsetC();
	ResidualType* resC = res + idxr.offsetC();
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();

	for (unsigned int colCell = 0; colCell < _disc.nCol * _disc.nChannel; ++colCell, yC += idxr.strideChannelCell(), resC += idxr.strideChannelCell())
	{
		const unsigned int axialCell = colCell / _disc.nChannel;
		const unsigned int channelCell = colCell % _disc.nChannel;
		const double z = (0.5 + static_cast<double>(axialCell)) / static_cast<double>(_disc.nCol);

		const ColumnPosition colPos{z, static_cast<double>(channelCell), 0.0};

		for (auto i = 0; i < _reaction.getDynReactionVector("liquid").size(); i++)
		{
			if (_reaction.getDynReactionVector("liquid")[i] && (_reaction.getDynReactionVector("liquid")[i]->numReactions() > 0))
			{
				_reaction.getDynReactionVector("liquid")[i]->residualFluxAdd(t, secIdx, colPos, _disc.nComp, yC, resC, -1.0, tlmAlloc);

				if (wantJac)
				{
					// static_cast should be sufficient here, but this statement is also analyzed when wantJac = false
					_reaction.getDynReactionVector("liquid")[i]->analyticJacobianAdd(t, secIdx, colPos, _disc.nComp, reinterpret_cast<double const*>(yC), -1.0, _convDispOp.jacobian().row(colCell * idxr.strideChannelCell()), tlmAlloc);
				}
			}
		}
	}

	// Transform the bulk rows of each block to conserved moieties and equilibrium equations
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.hasRapidEquilibrium())
		return 0;

	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	BufferedArray<ResidualType> oldRes = tlmAlloc.array<ResidualType>(_disc.nComp);
	BufferedArray<double> oldJac = tlmAlloc.array<double>(_disc.nComp);
	linalg::CompressedSparseMatrix& jac = _convDispOp.jacobian();

	for (unsigned int colCell = 0; colCell < _disc.nCol * _disc.nChannel; ++colCell)
	{
		const unsigned int axialCell = colCell / _disc.nChannel;
		const unsigned int channelCell = colCell % _disc.nChannel;
		const double z = (0.5 + static_cast<double>(axialCell)) / static_cast<double>(_disc.nCol);
		const ColumnPosition colPos{z, static_cast<double>(channelCell), 0.0};

		// The Jacobian does not contain the inlet DOFs, whereas the state vector does
		const unsigned int jacOffset = colCell * idxr.strideChannelCell();
		StateType const* const yCell = y + idxr.offsetC() + jacOffset;
		ResidualType* const resCell = res + idxr.offsetC() + jacOffset;

		std::copy_n(resCell, _disc.nComp, static_cast<ResidualType*>(oldRes));
		cm.applyToVector(resCell, static_cast<ResidualType*>(oldRes), _disc.nComp);

		ResidualType* const eqRes = resCell + nMoieties;
		std::fill_n(eqRes, nEq, 0.0);

		unsigned int eqIdx = 0;
		for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
		{
			if (reaction)
				reaction->residualEquilibriumFlux(t, secIdx, colPos, _disc.nComp, yCell, eqRes, eqIdx, tlmAlloc.manageRemainingMemory());
		}
		cadet_assert(eqIdx == nEq);

		if (wantJac)
		{
			// All rows of a block share their columns (see setSparsityPattern()), so the rows are combined entry by entry
			const linalg::sparse_int_t nnz = jac.numNonZerosInRow(jacOffset);
			for (unsigned int comp = 1; comp < _disc.nComp; ++comp)
				cadet_assert(jac.numNonZerosInRow(jacOffset + comp) == nnz);

			for (linalg::sparse_int_t entry = 0; entry < nnz; ++entry)
			{
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					oldJac[comp] = jac.valuesOfRow(jacOffset + comp)[entry];

				for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
				{
					double& value = jac.valuesOfRow(jacOffset + moiety)[entry];
					value = 0.0;
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						value += L(moiety, comp) * oldJac[comp];
				}

				for (unsigned int eq = 0; eq < nEq; ++eq)
					jac.valuesOfRow(jacOffset + nMoieties + eq)[entry] = 0.0;
			}

			unsigned int eqJacIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (reaction)
					reaction->analyticEquilibriumJacobian(t, secIdx, colPos, _disc.nComp, reinterpret_cast<double const*>(yCell), eqJacIdx, nMoieties, jac.row(jacOffset + nMoieties), tlmAlloc.manageRemainingMemory());
			}
			cadet_assert(eqJacIdx == nEq);
		}
	}

	return 0;
}

int MultiChannelTransportModel::residualSensFwdWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, const AdJacobianParams& adJac, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidualSens);

	// Evaluate residual for all parameters using AD in vector mode and at the same time update the
	// Jacobian (in one AD run, if analytic Jacobians are disabled)
	return residual(simTime, simState, nullptr, adJac, threadLocalMem, true, true);
}

int MultiChannelTransportModel::residualSensFwdAdOnly(const SimulationTime& simTime, const ConstSimulationState& simState, active* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerResidualSens);

	// Evaluate residual for all parameters using AD in vector mode
	return residualImpl<double, active, active, false>(simTime.t, simTime.secIdx, simState.vecStateY, simState.vecStateYdot, adRes, threadLocalMem);
}

int MultiChannelTransportModel::residualSensFwdCombine(const SimulationTime& simTime, const ConstSimulationState& simState,
	const std::vector<const double*>& yS, const std::vector<const double*>& ySdot, const std::vector<double*>& resS, active const* adRes,
	double* const tmp1, double* const tmp2, double* const tmp3)
{
	BENCH_SCOPE(_timerResidualSens);

	// tmp1 stores result of (dF / dy) * s
	// tmp2 stores result of (dF / dyDot) * sDot

	const SimulationTime cst{simTime.t, simTime.secIdx};
	const ConstSimulationState css{nullptr, nullptr};
	for (std::size_t param = 0; param < yS.size(); ++param)
	{

		// Directional derivative (dF / dy) * s
		multiplyWithJacobian(cst, css, yS[param], 1.0, 0.0, tmp1);

		// Directional derivative (dF / dyDot) * sDot
		multiplyWithDerivativeJacobian(cst, css, ySdot[param], tmp2);

		double* const ptrResS = resS[param];

		BENCH_START(_timerResidualSensPar);

		// Complete sens residual is the sum:
		// TODO: Chunk TBB loop
#ifdef CADET_PARALLELIZE
		tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(numDofs()), [&](std::size_t i)
#else
		for (unsigned int i = 0; i < numDofs(); ++i)
#endif
		{
			ptrResS[i] = tmp1[i] + tmp2[i] + adRes[i].getADValue(param);
		} CADET_PARFOR_END;

		BENCH_STOP(_timerResidualSensPar);
	}

	return 0;
}

/**
 * @brief Multiplies the given vector with the system Jacobian (i.e., @f$ \frac{\partial F}{\partial y}\left(t, y, \dot{y}\right) @f$)
 * @details Actually, the operation @f$ z = \alpha \frac{\partial F}{\partial y} x + \beta z @f$ is performed.
 *
 *          Note that residual() or one of its cousins has to be called with the requested point @f$ (t, y, \dot{y}) @f$ once
 *          before calling multiplyWithJacobian() as this implementation ignores the given @f$ (t, y, \dot{y}) @f$.
 * @param [in] simTime Current simulation time point
 * @param [in] simState Simulation state vectors
 * @param [in] yS Vector @f$ x @f$ that is transformed by the Jacobian @f$ \frac{\partial F}{\partial y} @f$
 * @param [in] alpha Factor @f$ \alpha @f$ in front of @f$ \frac{\partial F}{\partial y} @f$
 * @param [in] beta Factor @f$ \beta @f$ in front of @f$ z @f$
 * @param [in,out] ret Vector @f$ z @f$ which stores the result of the operation
 */
void MultiChannelTransportModel::multiplyWithJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* yS, double alpha, double beta, double* ret)
{
	Indexer idxr(_disc);

	// Handle identity matrix of inlet DOFs
	for (unsigned int i = 0; i < _disc.nComp * _disc.nChannel; ++i)
	{
		ret[i] = (beta == 0.0) ? alpha * yS[i] : alpha * yS[i] + beta * ret[i];
	}

	_convDispOp.jacobian().multiplyVector(yS + idxr.offsetC(), alpha, beta, ret + idxr.offsetC());

	// Map inlet DOFs to the column inlet (first bulk cells)
	_jacInlet.multiplyAdd(yS, ret + idxr.offsetC(), alpha);
}

/**
 * @brief Multiplies the time derivative Jacobian @f$ \frac{\partial F}{\partial \dot{y}}\left(t, y, \dot{y}\right) @f$ with a given vector
 * @details The operation @f$ z = \frac{\partial F}{\partial \dot{y}} x @f$ is performed.
 *          The matrix-vector multiplication is performed matrix-free (i.e., no matrix is explicitly formed).
 * @param [in] simTime Current simulation time point
 * @param [in] simState Simulation state vectors
 * @param [in] sDot Vector @f$ x @f$ that is transformed by the Jacobian @f$ \frac{\partial F}{\partial \dot{y}} @f$
 * @param [out] ret Vector @f$ z @f$ which stores the result of the operation
 */
void MultiChannelTransportModel::multiplyWithDerivativeJacobian(const SimulationTime& simTime, const ConstSimulationState& simState, double const* sDot, double* ret)
{
	_convDispOp.multiplyWithDerivativeJacobian(simTime, sDot, ret);

	// Handle inlet DOFs (all algebraic)
	std::fill_n(ret, _disc.nComp * _disc.nChannel, 0.0);
}

void MultiChannelTransportModel::setExternalFunctions(IExternalFunction** extFuns, unsigned int size)
{
	// TODO: Add exchange here
}

unsigned int MultiChannelTransportModel::localOutletComponentIndex(unsigned int port) const CADET_NOEXCEPT
{
	// Inlets are duplicated so need to be accounted for
	if (static_cast<double>(_convDispOp.currentVelocity(port)) >= 0.0)
		// Forward Flow: outlet is last cell
		return _disc.nComp * _disc.nChannel + (_disc.nCol - 1) * _disc.nComp * _disc.nChannel + port * _disc.nComp;
	else
		// Backward flow: Outlet is first cell
		return _disc.nComp * _disc.nChannel + _disc.nComp * port;
}

unsigned int MultiChannelTransportModel::localInletComponentIndex(unsigned int port) const CADET_NOEXCEPT
{
	// Always 0 due to dedicated inlet DOFs
	return _disc.nComp * port;
}

unsigned int MultiChannelTransportModel::localOutletComponentStride(unsigned int port) const CADET_NOEXCEPT
{
	return 1;
}

unsigned int MultiChannelTransportModel::localInletComponentStride(unsigned int port) const CADET_NOEXCEPT
{
	return 1;
}

void MultiChannelTransportModel::expandErrorTol(double const* errorSpec, unsigned int errorSpecSize, double* expandOut)
{
	// @todo Write this function
}

bool MultiChannelTransportModel::setParameter(const ParameterId& pId, double value)
{
	if (pId.unitOperation == _unitOpIdx)
	{
		const int mpIc = multiplexInitialConditions(pId, value, false);
		if (mpIc > 0)
			return true;
		else if (mpIc < 0)
			return false;

		if (_convDispOp.setParameter(pId, value))
			return true;
	}

	return UnitOperationBase::setParameter(pId, value);
}

void MultiChannelTransportModel::setSensitiveParameterValue(const ParameterId& pId, double value)
{
	if (pId.unitOperation == _unitOpIdx)
	{
		if (multiplexInitialConditions(pId, value, true) != 0)
			return;

		if (_convDispOp.setSensitiveParameterValue(_sensParams, pId, value))
			return;
	}

	UnitOperationBase::setSensitiveParameterValue(pId, value);
}

bool MultiChannelTransportModel::setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue)
{
	if (pId.unitOperation == _unitOpIdx)
	{
		const int mpIc = multiplexInitialConditions(pId, adDirection, adValue);
		if (mpIc > 0)
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}
		else if (mpIc < 0)
			return false;

		if (_convDispOp.setSensitiveParameter(_sensParams, pId, adDirection, adValue))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}
	}

	return UnitOperationBase::setSensitiveParameter(pId, adDirection, adValue);
}


int MultiChannelTransportModel::Exporter::writeMobilePhase(double* buffer) const
{
	const int blockSize = numMobilePhaseDofs();
	std::copy_n(_idx.c(_data), blockSize, buffer);
	return blockSize;
}

int MultiChannelTransportModel::Exporter::writeInlet(unsigned int port, double* buffer) const
{
	cadet_assert(port < _disc.nChannel);
	std::copy_n(_data + port * _disc.nComp, _disc.nComp, buffer);
	return _disc.nComp;
}

int MultiChannelTransportModel::Exporter::writeInlet(double* buffer) const
{
	std::copy_n(_data, _disc.nComp * _disc.nChannel, buffer);
	return _disc.nComp * _disc.nChannel;
}

int MultiChannelTransportModel::Exporter::writeOutlet(unsigned int port, double* buffer) const
{
	cadet_assert(port < _disc.nChannel);

	if (_model._convDispOp.currentVelocity(port) >= 0)
		std::copy_n(&_idx.c(_data, _disc.nCol - 1, port, 0), _disc.nComp, buffer);
	else
		std::copy_n(&_idx.c(_data, 0, port, 0), _disc.nComp, buffer);

	return _disc.nComp;
}

int MultiChannelTransportModel::Exporter::writeOutlet(double* buffer) const
{
	for (unsigned int i = 0; i < _disc.nChannel; ++i)
	{
		writeOutlet(i, buffer);
		buffer += _disc.nComp;
	}
	return _disc.nComp * _disc.nChannel;
}

void registerMultiChannelTransportModel(std::unordered_map<std::string, std::function<IUnitOperation* (UnitOpIdx, IParameterProvider&)>>& models)
{
	models[MultiChannelTransportModel::identifier()] = [](UnitOpIdx uoId, IParameterProvider&) { return new MultiChannelTransportModel(uoId); };
	models["MCT"] = [](UnitOpIdx uoId, IParameterProvider&) { return new MultiChannelTransportModel(uoId); };
}

}  // namespace model

}  // namespace cadet
