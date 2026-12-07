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

#include "model/UnitOperationBase.hpp"
#include "model/BindingModel.hpp"
#include "model/ExchangeModel.hpp"
#include "model/ReactionModel.hpp"
#include "SimulationTypes.hpp"

#include "SensParamUtil.hpp"
#include "ModelUtils.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <cstring>
#include <iterator>
#include <limits>

namespace cadet
{

namespace model
{

UnitOperationBase::UnitOperationBase(UnitOpIdx unitOpIdx) : _unitOpIdx(unitOpIdx), _binding(0, nullptr), _singleBinding(false),
	 _singleDynReaction(false), _nonlinearSolver(nullptr)
{
}

UnitOperationBase::~UnitOperationBase() CADET_NOEXCEPT
{
	clearBindingModels();
	clearDynamicReactionModels();

	delete _nonlinearSolver;
}

const char* UnitOperationBase::gprOrAnnBindingName() const CADET_NOEXCEPT
{
	for (const IBindingModel* binding : _binding)
	{
		if (!binding)
			continue;

		const char* name = binding->name();
		if ((std::strcmp(name, "GAUSSIAN_PROCESS_REGRESSION") == 0) ||
			(std::strcmp(name, "EXT_GAUSSIAN_PROCESS_REGRESSION") == 0) ||
			(std::strcmp(name, "NEURAL_NETWORK") == 0) ||
			(std::strcmp(name, "EXT_NEURAL_NETWORK") == 0))
			return name;
	}

	return nullptr;
}

unsigned int UnitOperationBase::maxBindingAdDirs() const CADET_NOEXCEPT
{
	if (_singleBinding)
	{
		if (!_binding.empty())
			return _binding[0]->requiredADdirs();
		else
			return 0;
	}

	unsigned int dirs = 0;
	for (IBindingModel* bm : _binding)
		dirs = std::max(dirs, bm->requiredADdirs());
	return dirs;
}

void UnitOperationBase::clearBindingModels() CADET_NOEXCEPT
{
	if (_singleBinding)
	{
		if (!_binding.empty())
			delete _binding[0];
	}
	else
	{
		for (IBindingModel* bm : _binding)
			delete bm;
	}

	_binding.clear();
}

void UnitOperationBase::clearExchangeModels() CADET_NOEXCEPT
{
	
	for (IExchangeModel* bm : _exchange){
			delete bm;
	}

	_exchange.clear();
}

void UnitOperationBase::clearDynamicReactionModels() CADET_NOEXCEPT
{
    if (_singleDynReaction)
    {
        if (!_reacParticle.empty() && _reacParticle[0])
            delete _reacParticle[0];
    }
    else
    {
        for (ReactionSystem* rs : _reacParticle)
        {
            if (rs)
            {
                rs->clearDynamicReactionModels();
                delete rs;
            }
        }
    }
    _reacParticle.clear();
}

std::unordered_map<ParameterId, double> UnitOperationBase::getAllParameterValues() const
{
	std::unordered_map<ParameterId, double> data;
	std::transform(_parameters.begin(), _parameters.end(), std::inserter(data, data.end()),
	               [](const std::pair<const ParameterId, active*>& p) { return std::make_pair(p.first, static_cast<double>(*p.second)); });

	model::getAllParameterValues(data, _binding, _singleBinding);
	
    for (ReactionSystem* rs : _reacParticle)
    {
        if (rs)
            rs->getAllParameterValues(data);
    }

	return data;
}

double UnitOperationBase::getParameterDouble(const ParameterId& pId) const
{
	// Check our own parameters
	const paramMap_t::const_iterator paramHandle = _parameters.find(pId);
	if (paramHandle != _parameters.end())
		return static_cast<double>(*paramHandle->second);

	double val = std::numeric_limits<double>::quiet_NaN();
	if (model::getParameterDouble(pId, _binding, _singleBinding, val))
		return val;
    
	for (ReactionSystem* rs : _reacParticle)
    {
        if (!rs)
            continue;
        double rsVal = rs->getParameterDouble(pId);
        if (!std::isnan(rsVal))
            return rsVal;
    }

	// Not found
	return std::numeric_limits<double>::quiet_NaN();
}

bool UnitOperationBase::hasParameter(const ParameterId& pId) const
{
    if (_parameters.find(pId) != _parameters.end())
        return true;

    if (model::hasParameter(pId, _binding, _singleBinding))
        return true;
    
    for (ReactionSystem* rs : _reacParticle)
    {
        if (!rs)
            continue;
        if (rs->hasParameter(pId))
            return true;
    }
    
    return false;
}

bool UnitOperationBase::setParameter(const ParameterId& pId, int value)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return false;

	if (model::setParameter(pId, value, _binding, _singleBinding))
		return true;
    for (ReactionSystem* rs : _reacParticle)
    {
        if (rs && rs->setParameter(pId, value))
            return true;
    }

	return false;
}

bool UnitOperationBase::setParameter(const ParameterId& pId, double value)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return false;

	paramMap_t::iterator paramHandle = _parameters.find(pId);
	if (paramHandle != _parameters.end())
	{
		paramHandle->second->setValue(value);
		return true;
	}

	if (model::setParameter(pId, value, _binding, _singleBinding))
		return true;
    for (ReactionSystem* rs : _reacParticle)
    {
        if (rs && rs->setParameter(pId, value))
            return true;
    }

	return false;
}

bool UnitOperationBase::setParameter(const ParameterId& pId, bool value)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return false;

	if (model::setParameter(pId, value, _binding, _singleBinding))
		return true;
    for (ReactionSystem* rs : _reacParticle)
    {
        if (rs && rs->setParameter(pId, value))
            return true;
    }

	return false;
}

void UnitOperationBase::setSensitiveParameterValue(const ParameterId& pId, double value)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return;

	// Check our own model parameters
	paramMap_t::iterator paramHandle = _parameters.find(pId);
	if ((paramHandle != _parameters.end()) && contains(_sensParams, paramHandle->second))
	{
		paramHandle->second->setValue(value);
		return;
	}

	if (model::setSensitiveParameterValue(pId, value, _sensParams, _binding, _singleBinding))
		return;
    for (ReactionSystem* rs : _reacParticle)
    {
        if (rs && rs->setSensitiveParameterValue(pId, value, _sensParams))
            return;
    }
}

bool UnitOperationBase::setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue)
{
	if ((pId.unitOperation != _unitOpIdx) && (pId.unitOperation != UnitOpIndep))
		return false;

	// Check own model parameters
	paramMap_t::iterator paramHandle = _parameters.find(pId);
	if (paramHandle != _parameters.end())
	{
		LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;

		// Register parameter and set AD seed / direction
		_sensParams.insert(paramHandle->second);
		paramHandle->second->setADValue(adDirection, adValue);
		return true;
	}

	if (model::setSensitiveParameter(pId, adDirection, adValue, _sensParams, _binding, _singleBinding))
	{
		LOG(Debug) << "Found parameter " << pId << " in AdsorptionModel: Dir " << adDirection << " is set to " << adValue;
		return true;
	}
    for (ReactionSystem* rs : _reacParticle)
    {
        if (rs && rs->setSensitiveParameter(pId, adDirection, adValue, _sensParams))
        {
            LOG(Debug) << "Found parameter " << pId << " in DynamicReactionModel: Dir " << adDirection << " is set to " << adValue;
            return true;
        }
    }

	return false;
}

void UnitOperationBase::clearSensParams()
{
	// Remove AD directions from parameters
	for (auto sp : _sensParams)
		sp->setADValue(0.0);

	_sensParams.clear();
}

unsigned int UnitOperationBase::numSensParams() const
{
	return _sensParams.size();
}

void UnitOperationBase::configureNonlinearSolver(IParameterProvider& paramProvider)
{
	if (paramProvider.exists("consistency_solver"))
	{
		paramProvider.pushScope("consistency_solver");

		const std::string nonlinName = paramProvider.getString("SOLVER_NAME");
		_nonlinearSolver = nonlin::createSolver(nonlinName);
		_nonlinearSolver->configure(paramProvider);

		paramProvider.popScope();
	}
	else
	{
		// Use default solver with default settings
		_nonlinearSolver = nonlin::createSolver("");
	}
}

void UnitOperationBase::configureNonlinearSolver()
{
	// Use default solver with default settings
	_nonlinearSolver = nonlin::createSolver("");
}

int UnitOperationBase::residualSensFwdCombine(const SimulationTime& simTime, const ConstSimulationState& simState,
	const std::vector<const double*>& yS, const std::vector<const double*>& ySdot, const std::vector<double*>& resS, active const* adRes,
	double* const tmp1, double* const tmp2, double* const tmp3)
{
	for (std::size_t param = 0; param < yS.size(); ++param)
	{
		// tmp1 stores result of (dF / dy) * s
		// tmp2 stores result of (dF / dyDot) * sDot

		// Directional derivative (dF / dy) * s
		multiplyWithJacobian(simTime, simState, yS[param], 1.0, 0.0, tmp1);

		// Directional derivative (dF / dyDot) * sDot
		multiplyWithDerivativeJacobian(simTime, simState, ySdot[param], tmp2);

		// Complete sens residual is the sum:
		double* const ptrResS = resS[param];
		for (unsigned int i = 0; i < numDofs(); ++i)
		{
			ptrResS[i] = tmp1[i] + tmp2[i] + adRes[i].getADValue(param);
		}
	}
	return 0;
}

}  // namespace model

}  // namespace cadet
