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

#include "model/parts/ParticleDiffusionOperatorBase.hpp"
#include "model/ParameterDependence.hpp"
#include "ConfigurationHelper.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

namespace cadet
{

namespace model
{

namespace parts
{

namespace
{
	/**
	 * @brief Checks every entry of a particle transport coefficient field against its documented range
	 * @details The multiplex readers hand back the expanded field, so one pass over it covers every
	 *          component, bound state and section the user has given a value for.
	 * @param [in] values Values read from the field
	 * @param [in] field Name of the field
	 * @param [in] parTypeIdx Index of the particle type the field belongs to
	 * @param [in] strictlyPositive Whether zero is excluded from the admissible range
	 */
	inline void checkTransportCoefficients(const std::vector<active>& values, const char* field, int parTypeIdx, bool strictlyPositive)
	{
		for (std::size_t i = 0; i < values.size(); ++i)
		{
			const double val = static_cast<double>(values[i]);
			if ((val < 0.0) || (strictlyPositive && !(val > 0.0)))
				throw InvalidParameterException(std::string("Field ") + field + " has to be " + (strictlyPositive ? "positive" : "non-negative")
					+ ", but entry " + std::to_string(i) + " is " + std::to_string(val) + " for particle type " + std::to_string(parTypeIdx));
		}
	}
}

	ParticleDiffusionOperatorBase::ParticleDiffusionOperatorBase() : _filmDiffusionDep(nullptr), _parDepSurfDiffusion(nullptr), _reqBinding(nullptr), _boundOffset(nullptr)
	{
	}

	ParticleDiffusionOperatorBase::~ParticleDiffusionOperatorBase() CADET_NOEXCEPT
	{
		delete[] _boundOffset;
		delete[] _parDepSurfDiffusion;
		delete _filmDiffusionDep;
	}
	
	bool ParticleDiffusionOperatorBase::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, const int nComp, const int parTypeIdx, const int nParType, const int strideBulkComp)
	{
		_strideBulkComp = strideBulkComp;

		_parTypeIdx = parTypeIdx;
		_nComp = nComp;

		// Read particle geometry and default to Sphere
		_parGeomSurfToVol = _SurfVolRatioSphere;
		if (paramProvider.exists("PAR_GEOM"))
		{
			std::vector<std::string> pg = paramProvider.getStringArray("PAR_GEOM");
			if (pg.size() > 1)
				throw InvalidParameterException("Only one geometry must be specified, multiple are given for particle type " + std::to_string(_parTypeIdx));
			else

				if (pg[0] == "SPHERE")
					_parGeomSurfToVol = _SurfVolRatioSphere;
				else if (pg[0] == "CYLINDER")
					_parGeomSurfToVol = _SurfVolRatioCylinder;
				else if (pg[0] == "SLAB")
					_parGeomSurfToVol = _SurfVolRatioSlab;
				else
					throw InvalidParameterException("Unknown particle geometry type \"" + pg[0] + "\" for particle type " + std::to_string(_parTypeIdx));
		}

		// Precompute offsets and total number of bound states (DOFs in solid phase)
		if (!_boundOffset)
			_boundOffset = new unsigned int[_nComp];

		_boundOffset[0] = 0.0;
		_strideBound = std::accumulate(_nBound.get(), _nBound.get() + _nComp, 0u);

		for (unsigned int i = 1; i < _nComp; ++i)
		{
			_boundOffset[i] = _boundOffset[i - 1] + _nBound[i - 1];
		}

		// ==== Construct and configure parameter dependencies

		delete _parDepSurfDiffusion;
		_hasParDepSurfDiffusion = false;
		_paramDepSurfDiffTypeDep =  false;
		_parDepSurfDiffusion = nullptr;

		// ==== Construct film diffusion parameter dependence (e.g. on velocity), mirrors COL_DISPERSION_DEP
		delete _filmDiffusionDep;
		_filmDiffusionDep = nullptr;
		_filmDiffusionDepTypeDep = true;
		if (paramProvider.exists("FILM_DIFFUSION_DEP"))
		{
			const std::string paramDepName = paramProvider.getString("FILM_DIFFUSION_DEP");
			_filmDiffusionDep = helper.createParameterParameterDependence(paramDepName);
			if (!_filmDiffusionDep)
				throw InvalidParameterException("Unknown parameter dependence " + paramDepName + " in FILM_DIFFUSION_DEP for particle type " + std::to_string(_parTypeIdx));
			_filmDiffusionDep->configureModelDiscretization(paramProvider);
		}

		_hasSurfaceDiffusion = paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false;

		if (_hasSurfaceDiffusion)
		{
			// parameter dependence for surface diffusion not implemented yet
			if (paramProvider.exists("SURFACE_DIFFUSION_DEP"))
				throw InvalidParameterException("Parameter dependence SURFACE_DIFFUSION_DEP not implemented here. See documentation for available implementations.");

			const std::vector<double> surfDiff = paramProvider.getDoubleArray("SURFACE_DIFFUSION");
			// Assume particle surface diffusion if a parameter dependence is present
			if (_parDepSurfDiffusion)
			{
				_hasSurfaceDiffusion = true;
			}
			else
			{
				double const* const lsd = surfDiff.data();

				// Check surface diffusion coefficients
				for (unsigned int j = 0; j < _strideBound; ++j)
				{
					if (lsd[j] != 0.0)
					{
						_hasSurfaceDiffusion = true;
						break;
					}
				}
			}
		}

		return true;
	}

	bool ParticleDiffusionOperatorBase::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters, const int nParType, const unsigned int* nBoundBeforeType, const int nTotalBound, const int* reqBinding)
	{
		_reqBinding = reqBinding;
		// reqBinding belongs to this particle type's binding model and holds _strideBound entries, whereas
		// nTotalBound counts the bound states of all particle types
		_hasDynamicReactions = reqBinding ? std::any_of(reqBinding, reqBinding + _strideBound, [](int r) { return r == 0; }) : false;
		_hasReqReactions = reqBinding ? std::any_of(reqBinding, reqBinding + _strideBound, [](int r) { return r != 0; }) : false;

		// Read geometry parameters
		_parRadius = paramProvider.getDouble("PAR_RADIUS");

		_parRadiusParTypeDep = true;
		if (paramProvider.exists("PAR_RADIUS_PARTYPE_DEPENDENT"))
			_parRadiusParTypeDep = paramProvider.getBool("PAR_RADIUS_PARTYPE_DEPENDENT");

		if (!_parRadiusParTypeDep && _parTypeIdx == 0)
			parameters[makeParamId(hashStringRuntime("PAR_RADIUS"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parRadius;
		else if (_parRadiusParTypeDep)
			parameters[makeParamId(hashStringRuntime("PAR_RADIUS"), unitOpIdx, CompIndep, _parTypeIdx, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parRadius;

		if (_parRadius <= 0.0)
			throw InvalidParameterException("Particle radius is not bigger than zero for particle type " + std::to_string(_parTypeIdx));

		_parPorosity = paramProvider.getDouble("PAR_POROSITY");

		_parPorosityParTypeDep = true;
		if (paramProvider.exists("PAR_POROSITY_PARTYPE_DEPENDENT"))
			_parPorosityParTypeDep = paramProvider.getBool("PAR_POROSITY_PARTYPE_DEPENDENT");

		if (!_parPorosityParTypeDep && _parTypeIdx == 0)
			parameters[makeParamId(hashStringRuntime("PAR_POROSITY"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parPorosity;
		else if (_parPorosityParTypeDep)
			parameters[makeParamId(hashStringRuntime("PAR_POROSITY"), unitOpIdx, CompIndep, _parTypeIdx, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parPorosity;

		if (_parPorosity <= 0.0 || _parPorosity > 1.0)
			throw InvalidParameterException("Particle porosity is not within (0, 1] for particle type " + std::to_string(_parTypeIdx));

		if (paramProvider.exists("PAR_CORERADIUS"))
		{
			_parCoreRadius = paramProvider.getDouble("PAR_CORERADIUS");

			_parCoreRadiusParTypeDep = true;
			if (paramProvider.exists("PAR_CORERADIUS_PARTYPE_DEPENDENT"))
				_parCoreRadiusParTypeDep = paramProvider.getBool("PAR_CORERADIUS_PARTYPE_DEPENDENT");

			if (!_parCoreRadiusParTypeDep && _parTypeIdx == 0)
				parameters[makeParamId(hashStringRuntime("PAR_CORERADIUS"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parCoreRadius;
			else if (_parCoreRadiusParTypeDep)
				parameters[makeParamId(hashStringRuntime("PAR_CORERADIUS"), unitOpIdx, CompIndep, _parTypeIdx, BoundStateIndep, ReactionIndep, SectionIndep)] = &_parCoreRadius;

			if (_parCoreRadius < 0.0 || _parCoreRadius >= _parRadius)
				throw InvalidParameterException("Particle core radius is not within [0, PAR_RADIUS) for particle type " + std::to_string(_parTypeIdx));

		}
		else
		{
			_parCoreRadiusParTypeDep = true;
			_parCoreRadius = 0.0;
		}

		bool filmDiffParTypeDep = paramProvider.exists("FILM_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getBool("FILM_DIFFUSION_PARTYPE_DEPENDENT") : true;
		_filmDiffusionMode = readAndRegisterMultiplexCompSecParam(paramProvider, parameters, _filmDiffusion, "FILM_DIFFUSION", _nComp, _parTypeIdx, filmDiffParTypeDep, unitOpIdx);
		checkTransportCoefficients(_filmDiffusion, "FILM_DIFFUSION", _parTypeIdx, false);

		bool filmDiffDepConfSuccess = true;
		if (_filmDiffusionDep)
		{
			_filmDiffusionDepTypeDep = paramProvider.exists("FILM_DIFFUSION_DEP_PARTYPE_DEPENDENT") ? paramProvider.getBool("FILM_DIFFUSION_DEP_PARTYPE_DEPENDENT") : true;
			filmDiffDepConfSuccess = _filmDiffusionDep->configure(paramProvider, unitOpIdx, _filmDiffusionDepTypeDep ? static_cast<ParticleTypeIdx>(_parTypeIdx) : ParTypeIndep, BoundStateIndep, "FILM_DIFFUSION_DEP");
			if (!filmDiffDepConfSuccess)
				throw InvalidParameterException("Failed to configure film diffusion parameter dependency (FILM_DIFFUSION_DEP) for particle type " + std::to_string(_parTypeIdx));
		}

		checkPoreAccessibilityMultiplex(paramProvider);
		if (paramProvider.exists("PORE_ACCESSIBILITY"))
		{
			bool poreAccessParTypeDep = paramProvider.exists("PORE_ACCESSIBILITY_PARTYPE_DEPENDENT") ? paramProvider.getBool("PORE_ACCESSIBILITY_PARTYPE_DEPENDENT") : true;
			_poreAccessFactorMode = readAndRegisterMultiplexCompSecParam(paramProvider, parameters, _poreAccessFactor, "PORE_ACCESSIBILITY", _nComp, _parTypeIdx, poreAccessParTypeDep, unitOpIdx);

			// A pore accessibility factor of zero would divide by zero in _invBetaP below
			for (std::size_t i = 0; i < _poreAccessFactor.size(); ++i)
			{
				const double val = static_cast<double>(_poreAccessFactor[i]);
				if (!(val > 0.0) || (val > 1.0))
					throw InvalidParameterException("Field PORE_ACCESSIBILITY has to be in (0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(val) + " for particle type " + std::to_string(_parTypeIdx));
			}
		}
		else
		{
			_poreAccessFactorMode = MultiplexMode::ComponentType;
			_poreAccessFactor = std::vector<cadet::active>(_nComp, 1.0);
		}

		_invBetaP.resize(_nComp);
		updateInvBetaP();

		bool parDiffParTypeDep = paramProvider.exists("PORE_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getBool("PORE_DIFFUSION_PARTYPE_DEPENDENT") : true;
		_parDiffusionMode = readAndRegisterMultiplexCompSecParam(paramProvider, parameters, _parDiffusion, "PORE_DIFFUSION", _nComp, _parTypeIdx, parDiffParTypeDep, unitOpIdx);
		// The documentation gives PORE_DIFFUSION as > 0, but the field is read even when
		// HAS_PORE_DIFFUSION is 0, where a zero is the natural placeholder and is used by the
		// shipped reference configurations. Only a negative coefficient is rejected here.
		checkTransportCoefficients(_parDiffusion, "PORE_DIFFUSION", _parTypeIdx, false);

		if (paramProvider.exists("SURFACE_DIFFUSION") && _hasSurfaceDiffusion)
		{
			bool parSurfDiffParTypeDep = paramProvider.exists("SURFACE_DIFFUSION_PARTYPE_DEPENDENT") ? paramProvider.getBool("SURFACE_DIFFUSION_PARTYPE_DEPENDENT") : true;
			_parSurfDiffusionMode = readAndRegisterMultiplexBndCompSecParam(paramProvider, parameters, _parSurfDiffusion, "SURFACE_DIFFUSION", _nComp, _strideBound, _nBound.get(), _parTypeIdx, parSurfDiffParTypeDep, unitOpIdx);
			checkTransportCoefficients(_parSurfDiffusion, "SURFACE_DIFFUSION", _parTypeIdx, false);
		}
		else
		{
			_parSurfDiffusionMode = MultiplexMode::Component;
			_parSurfDiffusion.resize(_strideBound, 0.0);
		}

		bool parSurfDiffDepConfSuccess = true;
		if (_hasParDepSurfDiffusion)
		{
			if (!_paramDepSurfDiffTypeDep && _parDepSurfDiffusion)
			{
				parSurfDiffDepConfSuccess = _parDepSurfDiffusion->configure(paramProvider, unitOpIdx, ParTypeIndep, "SURFACE_DIFFUSION");
			}
			else if (_paramDepSurfDiffTypeDep && _parDepSurfDiffusion)
			{
				parSurfDiffDepConfSuccess = _parDepSurfDiffusion->configure(paramProvider, unitOpIdx, _parTypeIdx, "SURFACE_DIFFUSION") && parSurfDiffDepConfSuccess;
			}
		}

		return parSurfDiffDepConfSuccess && filmDiffDepConfSuccess;
	}

	void ParticleDiffusionOperatorBase::checkSectionDependentParameters(unsigned int nSections) const
	{
		checkSectionDependentField("FILM_DIFFUSION", _filmDiffusion.size(), _nComp, nSections);
		checkSectionDependentField("PORE_DIFFUSION", _parDiffusion.size(), _nComp, nSections);
		checkSectionDependentField("SURFACE_DIFFUSION", _parSurfDiffusion.size(), _strideBound, nSections);
		checkSectionDependentField("PORE_ACCESSIBILITY", _poreAccessFactor.size(), _nComp, nSections);
	}

	bool ParticleDiffusionOperatorBase::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx)
	{
		updateInvBetaP();
		return true;
	}

	void ParticleDiffusionOperatorBase::updateInvBetaP()
	{
		for (int comp = 0; comp < _nComp; comp++)
			_invBetaP[comp] = (1.0 - _parPorosity) / (_poreAccessFactor[comp] * _parPorosity);
	}

	bool ParticleDiffusionOperatorBase::setParameter(const ParameterId& pId, double value)
	{
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_DIFFUSION"), _parDiffusionMode, _parDiffusion, _nComp, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexBndCompTypeSecParameterValue(pId, hashString("SURFACE_DIFFUSION"), _parSurfDiffusionMode, _parSurfDiffusion, _nComp, _strideBound, _boundOffset, _parTypeIdx, value, nullptr))
			return true;

		// A particle type independent ID is accepted whether these parameters are particle type dependent or not, and the
		// caller applies it to every particle type. Particle type specific IDs are found in the parameter map of the unit.
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_RADIUS"), true, _parRadius, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_CORERADIUS"), true, _parCoreRadius, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_POROSITY"), true, _parPorosity, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _nComp, _parTypeIdx, value, nullptr))
			return true;
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _nComp, _parTypeIdx, value, nullptr))
			return true;

		if (!_paramDepSurfDiffTypeDep || pId.particleType == _parTypeIdx)
			if (_parDepSurfDiffusion && _parDepSurfDiffusion->setParameter(pId, value))
				return true;

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep && _filmDiffusionDep->hasParameter(pId))
		{
			_filmDiffusionDep->setParameter(pId, value);
			return true;
		}

		return false;
	}

	bool ParticleDiffusionOperatorBase::setParameter(const ParameterId& pId, int value)
	{
		if (!_paramDepSurfDiffTypeDep || pId.particleType == _parTypeIdx)
			if (_parDepSurfDiffusion && _parDepSurfDiffusion->setParameter(pId, value))
				return true;

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep && _filmDiffusionDep->hasParameter(pId))
		{
			_filmDiffusionDep->setParameter(pId, value);
			return true;
		}

		return false;
	}

	bool ParticleDiffusionOperatorBase::setParameter(const ParameterId& pId, bool value)
	{
		if (!_paramDepSurfDiffTypeDep || pId.particleType == _parTypeIdx)
			if (_parDepSurfDiffusion && _parDepSurfDiffusion->setParameter(pId, value))
				return true;

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep && _filmDiffusionDep->hasParameter(pId))
		{
			_filmDiffusionDep->setParameter(pId, value);
			return true;
		}

		return false;
	}

	bool ParticleDiffusionOperatorBase::setSensitiveParameterValue(const std::unordered_set<active*>& sensParams, const ParameterId& pId, double value)
	{
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_DIFFUSION"), _parDiffusionMode, _parDiffusion, _nComp, _parTypeIdx, value, &sensParams))
			return true;
		if (singleTypeMultiplexBndCompTypeSecParameterValue(pId, hashString("SURFACE_DIFFUSION"), _parSurfDiffusionMode, _parSurfDiffusion, _nComp, _strideBound, _boundOffset, _parTypeIdx, value, &sensParams))
			return true;

		// Particle type independent ID in both modes, see setParameter()
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_RADIUS"), true, _parRadius, _parTypeIdx, value, &sensParams))
			return true;
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_CORERADIUS"), true, _parCoreRadius, _parTypeIdx, value, &sensParams))
			return true;
		if (singleTypeMultiplexTypeParameterValue(pId, hashString("PAR_POROSITY"), true, _parPorosity, _parTypeIdx, value, &sensParams))
			return true;

		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _nComp, _parTypeIdx, value, &sensParams))
			return true;
		if (singleTypeMultiplexCompTypeSecParameterValue(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _nComp, _parTypeIdx, value, &sensParams))
			return true;

		if (model::setSensitiveParameterValue(pId, value, sensParams, std::vector< IParameterStateDependence*>(1, _parDepSurfDiffusion), _paramDepSurfDiffTypeDep))
			return true;

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep)
		{
			active* const param = _filmDiffusionDep->getParameter(pId);
			if (param) { param->setValue(value); return true; }
		}

		return false;
	}

	bool ParticleDiffusionOperatorBase::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
	{
		if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("PORE_DIFFUSION"), _parDiffusionMode, _parDiffusion, _nComp, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexBndCompTypeSecParameterAD(pId, hashString("SURFACE_DIFFUSION"), _parSurfDiffusionMode, _parSurfDiffusion, _nComp, _strideBound, _boundOffset, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (model::setSensitiveParameter(pId, adDirection, adValue, sensParams, std::vector< IParameterStateDependence*>(1, _parDepSurfDiffusion), _paramDepSurfDiffTypeDep))
		{
			LOG(Debug) << "Found parameter " << pId << " in surface diffusion parameter dependence: Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if ((!_filmDiffusionDepTypeDep || pId.particleType == _parTypeIdx) && _filmDiffusionDep)
		{
			active* const param = _filmDiffusionDep->getParameter(pId);
			if (param)
			{
				LOG(Debug) << "Found parameter " << pId << " in film diffusion parameter dependence: Dir " << adDirection << " is set to " << adValue;
				param->setADValue(adDirection, adValue);
				return true;
			}
		}

		// Particle type independent ID in both modes, see setParameter()
		if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_RADIUS"), true, _parRadius, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_CORERADIUS"), true, _parCoreRadius, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexTypeParameterAD(pId, hashString("PAR_POROSITY"), true, _parPorosity, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("PORE_ACCESSIBILITY"), _poreAccessFactorMode, _poreAccessFactor, _nComp, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		if (singleTypeMultiplexCompTypeSecParameterAD(pId, hashString("FILM_DIFFUSION"), _filmDiffusionMode, _filmDiffusion, _nComp, _parTypeIdx, adDirection, adValue, sensParams))
		{
			LOG(Debug) << "Found parameter " << pId << ": Dir " << adDirection << " is set to " << adValue;
			return true;
		}

		return false;
	}


} // namespace parts
} // namespace model
} // namespace cadet
