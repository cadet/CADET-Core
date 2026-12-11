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

#include "model/ColumnModel2D.hpp"
#include "model/BindingModel.hpp"
#include "linalg/DenseMatrix.hpp"
#include "linalg/Norms.hpp"
#include "linalg/Subset.hpp"
#include "ParamReaderHelper.hpp"
#include "AdUtils.hpp"
#include "model/parts/BindingCellKernel.hpp"
#include "SimulationTypes.hpp"
#include "SensParamUtil.hpp"

#include <algorithm>
#include <functional>

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include "ParallelSupport.hpp"
#ifdef CADET_PARALLELIZE
#include <tbb/parallel_for.h>
#endif

namespace cadet
{

namespace model
{

int ColumnModel2D::multiplexInitialConditions(const cadet::ParameterId& pId, unsigned int adDirection, double adValue)
{
	if (pId.name == hashString("INIT_C") && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep))
	{
		if ((pId.reaction == ReactionIndep) && _singleRadiusInitC)
		{
			_sensParams.insert(&_initC[pId.component]);
			for (unsigned int r = 0; r < _disc.radNElem; ++r)
				_initC[r * _disc.nComp + pId.component].setADValue(adDirection, adValue);

			return 1;
		}
		else if ((pId.reaction != ReactionIndep) && !_singleRadiusInitC)
		{
			_sensParams.insert(&_initC[pId.reaction * _disc.nComp + pId.component]);
			_initC[pId.reaction * _disc.nComp + pId.component].setADValue(adDirection, adValue);
			return 1;
		}

		return -1;
	}
	else if (pId.name == hashString("INIT_C"))
		return -1;

	if (_singleBinding)
	{
		if (_singleRadiusInitCp)
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				_sensParams.insert(&_initCp[pId.component]);
				for (unsigned int r = 0; r < _disc.radNElem; ++r)
				{
					for (unsigned int t = 0; t < _disc.nParType; ++t)
						_initCp[r * _disc.nComp * _disc.nParType + t * _disc.nComp + pId.component].setADValue(adDirection, adValue);
				}
				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				_sensParams.insert(&_initCp[pId.reaction * _disc.nComp * _disc.nParType + pId.component]);
				for (unsigned int t = 0; t < _disc.nParType; ++t)
					_initCp[pId.reaction * _disc.nComp * _disc.nParType + t * _disc.nComp + pId.component].setADValue(adDirection, adValue);

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}

		if (_singleRadiusInitCs)
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				_sensParams.insert(&_initCs[_disc.nBoundBeforeType[0] + _disc.boundOffset[pId.component] + pId.boundState]);
				for (unsigned int r = 0; r < _disc.radNElem; ++r)
				{
					for (unsigned int t = 0; t < _disc.nParType; ++t)
						_initCs[r * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[t] + _disc.boundOffset[t * _disc.nComp + pId.component] + pId.boundState].setADValue(adDirection, adValue);
				}
				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				_sensParams.insert(&_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[0] + _disc.boundOffset[pId.component] + pId.boundState]);
				for (unsigned int t = 0; t < _disc.nParType; ++t)
					_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[t] + _disc.boundOffset[t * _disc.nComp + pId.component] + pId.boundState].setADValue(adDirection, adValue);

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
	}
	else
	{
		if (_singleRadiusInitCp)
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				_sensParams.insert(&_initCp[pId.particleType * _disc.nComp + pId.component]);
				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					_initCp[r * _disc.nComp * _disc.nParType + pId.particleType * _disc.nComp + pId.component].setADValue(adDirection, adValue);

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				_sensParams.insert(&_initCp[pId.reaction * _disc.nComp * _disc.nParType + pId.particleType * _disc.nComp + pId.component]);
				_initCp[pId.reaction * _disc.nComp * _disc.nParType + pId.particleType * _disc.nComp + pId.component].setADValue(adDirection, adValue);

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}

		if (_singleRadiusInitCs)
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				_sensParams.insert(&_initCs[_disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState]);
				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					_initCs[r * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState].setADValue(adDirection, adValue);

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				_sensParams.insert(&_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState]);
				_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState].setADValue(adDirection, adValue);

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
	}
	return 0;
}

int ColumnModel2D::multiplexInitialConditions(const cadet::ParameterId& pId, double val, bool checkSens)
{
	if (pId.name == hashString("INIT_C") && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep))
	{
		if ((pId.reaction == ReactionIndep) && _singleRadiusInitC)
		{
			if (checkSens && !contains(_sensParams, &_initC[pId.component]))
				return -1;

			for (unsigned int r = 0; r < _disc.radNElem; ++r)
				_initC[r * _disc.nComp + pId.component].setValue(val);

			return 1;
		}
		else if ((pId.reaction != ReactionIndep) && !_singleRadiusInitC)
		{
			if (checkSens && !contains(_sensParams, &_initC[pId.reaction * _disc.nComp + pId.component]))
				return -1;

			_initC[pId.reaction * _disc.nComp + pId.component].setValue(val);
			return 1;
		}
		else
			return -1;
	}

	if (_singleBinding)
	{
		if (_singleRadiusInitCp)
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCp[pId.component]))
					return -1;

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
				{
					for (unsigned int t = 0; t < _disc.nParType; ++t)
						_initCp[r * _disc.nComp * _disc.nParType + t * _disc.nComp + pId.component].setValue(val);
				}

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCp[pId.reaction * _disc.nComp * _disc.nParType + pId.component]))
					return -1;

				for (unsigned int t = 0; t < _disc.nParType; ++t)
					_initCp[pId.reaction * _disc.nComp * _disc.nParType + t * _disc.nComp + pId.component].setValue(val);

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}

		if (_singleRadiusInitCs)
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCs[_disc.nBoundBeforeType[0] + _disc.boundOffset[pId.component] + pId.boundState]))
					return -1;

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
				{
					for (unsigned int t = 0; t < _disc.nParType; ++t)
						_initCs[r * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[t] + _disc.boundOffset[t * _disc.nComp + pId.component] + pId.boundState].setValue(val);
				}

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType == ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[0] + _disc.boundOffset[pId.component] + pId.boundState]))
					return -1;

				for (unsigned int t = 0; t < _disc.nParType; ++t)
					_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[t] + _disc.boundOffset[t * _disc.nComp + pId.component] + pId.boundState].setValue(val);

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
	}
	else
	{
		if (_singleRadiusInitCp)
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCp[pId.particleType * _disc.nComp + pId.component]))
					return -1;

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					_initCp[r * _disc.nComp * _disc.nParType + pId.particleType * _disc.nComp + pId.component].setValue(val);

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CP")) && (pId.section == SectionIndep) && (pId.boundState == BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCp[pId.reaction * _disc.nComp * _disc.nParType + pId.particleType * _disc.nComp + pId.component]))
					return -1;

				_initCp[pId.reaction * _disc.nComp * _disc.nParType + pId.particleType * _disc.nComp + pId.component].setValue(val);

				return 1;
			}
			else if (pId.name == hashString("INIT_CP"))
				return -1;
		}

		if (_singleRadiusInitCs)
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction == ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCs[_disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState]))
					return -1;

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					_initCs[r * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState].setValue(val);

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
		else
		{
			if ((pId.name == hashString("INIT_CS")) && (pId.section == SectionIndep) && (pId.boundState != BoundStateIndep) && (pId.particleType != ParTypeIndep) && (pId.component != CompIndep) && (pId.reaction != ReactionIndep))
			{
				if (checkSens && !contains(_sensParams, &_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState]))
					return -1;

				_initCs[pId.reaction * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[pId.particleType] + _disc.boundOffset[pId.particleType * _disc.nComp + pId.component] + pId.boundState].setValue(val);

				return 1;
			}
			else if (pId.name == hashString("INIT_CS"))
				return -1;
		}
	}
	return 0;
}

void ColumnModel2D::applyInitialCondition(const SimulationState& simState) const
{
	Indexer idxr(_disc);

	// Check whether full state vector is available as initial condition
	if (!_initState.empty())
	{
		std::fill(simState.vecStateY, simState.vecStateY + idxr.offsetC(), 0.0);
		std::copy(_initState.data(), _initState.data() + numPureDofs(), simState.vecStateY + idxr.offsetC());

		if (!_initStateDot.empty())
		{
			std::fill(simState.vecStateYdot, simState.vecStateYdot + idxr.offsetC(), 0.0);
			std::copy(_initStateDot.data(), _initStateDot.data() + numPureDofs(), simState.vecStateYdot + idxr.offsetC());
		}
		else
			std::fill(simState.vecStateYdot, simState.vecStateYdot + numDofs(), 0.0);

		return;
	}

	double* const stateYbulk = simState.vecStateY + idxr.offsetC();

	// Loop over axial cells
	for (unsigned int col = 0; col < _disc.axNPoints; ++col)
	{
		// Loop over radial cells
		for (unsigned int radZone = 0; radZone < _disc.radNElem; ++radZone)
		{
			// Loop over components in cell
			for (unsigned comp = 0; comp < _disc.nComp; ++comp)
			{
				for (unsigned radNode = 0; radNode < _disc.radNNodes; ++radNode)
					stateYbulk[col * idxr.strideColAxialNode() + radZone * idxr.strideColRadialZone() + radNode * idxr.strideColRadialNode() + comp * idxr.strideColComp()] = static_cast<double>(_initC[comp + radZone * _disc.nComp]);
			}
		}
	}

	// Loop over particles
	for (unsigned int parType = 0; parType < _disc.nParType; ++parType)
	{
		for (unsigned int blk = 0; blk < _disc.nBulkPoints; ++blk)
		{
			const unsigned int radZone = floor((blk % _disc.radNPoints) / _disc.radNNodes);
			const unsigned int offset = idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ blk });

			// Loop over particle nodes
			for (unsigned int shell = 0; shell < _disc.nParPoints[parType]; ++shell)
			{
				const unsigned int shellOffset = offset + shell * idxr.strideParNode(parType);

				// Initialize c^p
				for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
					simState.vecStateY[shellOffset + comp] = static_cast<double>(_initCp[comp + _disc.nComp * parType + radZone * _disc.nComp * _disc.nParType]);

				// Initialize c^s
				active const* const iq = _initCs.data() + radZone * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[parType];
				for (unsigned int bnd = 0; bnd < _disc.strideBound[parType]; ++bnd)
					simState.vecStateY[shellOffset + idxr.strideParLiquid() + bnd] = static_cast<double>(iq[bnd]);
			}
		}
	}
}

void ColumnModel2D::readInitialCondition(IParameterProvider& paramProvider)
{
	_initState.clear();
	_initStateDot.clear();

	// Check if INIT_STATE is present
	if (paramProvider.exists("INIT_STATE"))
	{
		const std::vector<double> initState = paramProvider.getDoubleArray("INIT_STATE");
		_initState = std::vector<double>(initState.begin(), initState.begin() + numPureDofs());

		// Check if INIT_STATE contains the full state and its time derivative
		if (initState.size() >= 2 * numPureDofs())
			_initStateDot = std::vector<double>(initState.begin() + numPureDofs(), initState.begin() + 2 * numPureDofs());
		return;
	}

	const std::vector<double> initC = paramProvider.getDoubleArray("INIT_C");
	_singleRadiusInitC = (_disc.radNElem == 1) || (initC.size() == _disc.nComp);

	if (((initC.size() < _disc.nComp) && _singleRadiusInitC) || ((initC.size() < _disc.nComp * _disc.radNElem) && !_singleRadiusInitC))
		throw InvalidParameterException("INIT_C does not contain enough values for all components (and radial zones)");

	checkNonNegativeField(initC, "INIT_C");

	if (!_singleRadiusInitC)
		ad::copyToAd(initC.data(), _initC.data(), _disc.nComp * _disc.radNElem);
	else
	{
		for (unsigned int r = 0; r < _disc.radNElem; ++r)
			ad::copyToAd(initC.data(), _initC.data() + r * _disc.nComp, _disc.nComp);
	}

	// Check if INIT_CP is present, otherwise copy from INIT_C
	for (int parType = 0; parType < _disc.nParType; parType++)
	{
		paramProvider.pushScope("particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType));

		if (paramProvider.exists("INIT_CP"))
		{
			const std::vector<double> initCp = paramProvider.getDoubleArray("INIT_CP");

			_singleRadiusInitCp = (_disc.radNElem == 1) || (initCp.size() == _disc.nComp);

			if (
				initCp.size() < _disc.nComp
				|| ((initCp.size() < _disc.nComp * _disc.radNElem) && !_singleRadiusInitCp)
				)
				throw InvalidParameterException("INIT_CP does not contain enough values for all components");

			checkNonNegativeField(initCp, "INIT_CP");

			if (!_singleRadiusInitCp)
			{
				if (_singleBinding && parType > 0)
				{
					for (int entry = 0; entry < _disc.strideBound[0] * _disc.radNElem; entry++)
					{
						if (initC.data()[entry] != _initCp.data()[_disc.nBoundBeforeType[parType - 1] + entry])
							throw InvalidParameterException("INIT_CP is not the same across particle types but BINDING_PARTYPE_DEPENDENT is False");
					}
				}

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					ad::copyToAd(initCp.data() + r * _disc.nComp, _initCp.data() + parType * _disc.nComp + r * _disc.nParType * _disc.nComp, _disc.nComp);
			}
			else
			{
				if (_singleBinding && parType > 0)
				{
					for (int entry = 0; entry < _disc.strideBound[0]; entry++)
					{
						if (initC.data()[entry] != _initCp.data()[_disc.nBoundBeforeType[parType - 1] + entry])
							throw InvalidParameterException("INIT_CP is not the same across particle types but BINDING_PARTYPE_DEPENDENT is False");
					}
				}

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					ad::copyToAd(initCp.data(), _initCp.data() + parType * _disc.nComp + r * _disc.nParType * _disc.nComp, _disc.nComp);
			}
		}
		else
		{
			_singleRadiusInitCp = _singleRadiusInitC;

			if (!_singleRadiusInitCp)
			{
				if (_singleBinding && parType > 0)
				{
					for (int entry = 0; entry < _disc.strideBound[0] * _disc.radNElem; entry++)
					{
						if (initC.data()[entry] != _initCp.data()[_disc.nBoundBeforeType[parType - 1] + entry])
							throw InvalidParameterException("INIT_CP is not the same across particle types but BINDING_PARTYPE_DEPENDENT is False");
					}
				}

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					ad::copyToAd(initC.data() + r * _disc.nComp, _initCp.data() + parType * _disc.nComp + r * _disc.nComp * _disc.nParType, _disc.nComp);
			}
			else
			{
				if (_singleBinding && parType > 0)
				{
					for (int entry = 0; entry < _disc.strideBound[0]; entry++)
					{
						if (initC.data()[entry] != _initCp.data()[_disc.nBoundBeforeType[parType - 1] + entry])
							throw InvalidParameterException("INIT_CP is not the same across particle types but BINDING_PARTYPE_DEPENDENT is False");
					}
				}

				for (unsigned int r = 0; r < _disc.radNElem; ++r)
					ad::copyToAd(initC.data(), _initCp.data() + parType * _disc.nComp + r * _disc.nComp * _disc.nParType, _disc.nComp);
			}
		}

		std::vector<double> initCs;
		if (paramProvider.exists("INIT_CS"))
		{
			initCs = paramProvider.getDoubleArray("INIT_CS");
			_singleRadiusInitCs = (_disc.radNElem == 1) || (initCs.size() == _disc.strideBound[parType]);
		}

		paramProvider.popScope();

		if (initCs.empty())
			return;
		if (_disc.strideBound[parType] == 0)
			continue;

		if (initCs.size() < _disc.strideBound[parType]
			|| (!_singleRadiusInitCs && initCs.size() < _disc.strideBound[parType] * _disc.radNElem)
			)
			throw InvalidParameterException("INIT_CS does not contain enough values for all bound states");

		checkNonNegativeField(initCs, "INIT_CS");

		if (!_singleRadiusInitCs)
		{
			if (_singleBinding && parType > 0)
			{
				for (int entry = 0; entry < _disc.strideBound[0] * _disc.radNElem; entry++)
				{
					if (initCs.data()[entry] != _initCs.data()[_disc.nBoundBeforeType[parType - 1] + entry])
						throw InvalidParameterException("INIT_CS is not the same across particle types but BINDING_PARTYPE_DEPENDENT is False");
				}
			}

			for (unsigned int r = 0; r < _disc.radNElem; ++r)
				ad::copyToAd(initCs.data() + r * _disc.strideBound[0], _initCs.data() + _disc.nBoundBeforeType[parType] + r * _disc.strideBound[_disc.nParType], _disc.strideBound[parType]);
		}
		else
		{
			if (_singleBinding && parType > 0)
			{
				for (int entry = 0; entry < _disc.strideBound[0] * _disc.radNElem; entry++)
				{
					if (initCs.data()[entry] != _initCs.data()[_disc.nBoundBeforeType[parType - 1] + entry])
						throw InvalidParameterException("INIT_CS is not the same across particle types but BINDING_PARTYPE_DEPENDENT is False");
				}
			}

			for (unsigned int r = 0; r < _disc.radNElem; ++r)
				ad::copyToAd(initCs.data(), _initCs.data() + _disc.nBoundBeforeType[parType] + r * _disc.strideBound[_disc.nParType], _disc.strideBound[parType]);
		}
	}
}

/**
 * @brief Solves the rapid-equilibrium reactions of the bulk liquid at every bulk point
 * @details Keeps the conserved moieties @f$ L c @f$ of the initial state and solves the equilibrium
 *          equations for the bulk concentrations. Nothing is done without rapid-equilibrium reactions.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in,out] vecStateY State vector with initial values that are to be updated for consistency
 * @param [in] errorTol Error tolerance for algebraic equations
 * @param [in] threadLocalMem Thread local memory
 */
void ColumnModel2D::consistentInitialBulkLiquidEquilibrium(const SimulationTime& simTime, double* const vecStateY, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.hasRapidEquilibrium())
		return;

	Indexer idxr(_disc);
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();
	const unsigned int probSize = _disc.nComp;

	if (nMoieties + nEq != probSize)
		throw InvalidParameterException("ColumnModel2D consistent initialization: Invalid equilibrium initialization size");

	// The nonlinear solver factorizes this matrix, so it has to own its pivot array
	linalg::DenseMatrix jacobianMatrix;
	jacobianMatrix.resize(probSize, probSize);

	for (unsigned int point = 0; point < _disc.nBulkPoints; ++point)
	{
		LinearBufferAllocator tlmAlloc = threadLocalMem.get();
		double* const cLocal = vecStateY + idxr.offsetC() + point * idxr.strideColRadialNode();
		const ColumnPosition colPos{ _convDispOp.relativeAxialCoordinate(point / _disc.radNPoints), _convDispOp.relativeRadialCoordinate(point % _disc.radNPoints), 0.0 };

		BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
		double* const solution = static_cast<double*>(solutionBuffer);
		std::copy_n(cLocal, probSize, solution);

		BufferedArray<double> conservedBuffer = tlmAlloc.array<double>(nMoieties);
		double* const conserved = static_cast<double*>(conservedBuffer);
		cm.applyToVector(conserved, cLocal, probSize);

		BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
		double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

		std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
		{
			mat.setAll(0.0);

			// Upper part: conserved moieties
			for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
			{
				for (unsigned int comp = 0; comp < probSize; ++comp)
					mat.native(moiety, comp) = L(moiety, comp);
			}

			// Lower part: equilibrium equations
			unsigned int eqIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (!reaction)
					continue;

				reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize, x, eqIdx, nMoieties, mat.row(nMoieties), tlmAlloc.manageRemainingMemory());
			}

			return eqIdx == nEq;
		};

		std::function<bool(double const* const, double* const)> resFunc = [&](double const* const x, double* const r)
		{
			// Upper part: conserved moieties
			cm.applyToVector(r, x, probSize);
			for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
				r[moiety] -= conserved[moiety];

			// Lower part: equilibrium equations
			unsigned int eqIdx = 0;
			for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
			{
				if (!reaction)
					continue;

				reaction->residualEquilibriumFlux(simTime.t, simTime.secIdx, colPos, probSize, x, r + nMoieties, eqIdx, tlmAlloc.manageRemainingMemory());
			}

			return eqIdx == nEq;
		};

		const bool success = _nonlinearSolver->solve(resFunc, jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);

		// Composite solvers can report a failed intermediate method even if a
		// subsequent method has produced a valid final iterate.
		const bool validFinalIterate = success
			|| (resFunc(solution, nonlinMem) && (linalg::linfNorm(nonlinMem, probSize) <= errorTol));

		if (validFinalIterate)
			std::copy_n(solution, probSize, cLocal);
		else
			LOG(Error) << "Consistent liquid equilibrium initialization failed at bulk point " << point;
	}
}

/**
 * @brief Assembles the bulk rows of the time derivative system of the consistent initialization
 * @details Without rapid-equilibrium reactions, the bulk rows hold the identity. With them, the moiety
 *          rows hold @f$ L @f$ and the algebraic equilibrium rows hold their Jacobian with right hand
 *          side 0, since the equilibrium equations do not depend on time explicitly.
 *          The bulk entries of @c _globalJacDisc have to be zero on entry.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] vecStateY Consistently initialized state vector
 * @param [in,out] vecStateYdot Right hand side of the time derivative system, whose equilibrium rows are set
 * @param [in] threadLocalMem Thread local memory
 */
void ColumnModel2D::consistentInitialBulkTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem)
{
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.hasRapidEquilibrium())
	{
		_convDispOp.addTimeDerivativeToJacobian(1.0, _globalJacDisc);
		return;
	}

	Indexer idxr(_disc);
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();
	LinearBufferAllocator tlmAlloc = threadLocalMem.get();

	// Differential rows: dF / dyDot = L
	addBulkConservedMoietyTimeDerivative(1.0, _globalJacDisc);

	for (unsigned int point = 0; point < _disc.nBulkPoints; ++point)
	{
		// The Jacobian does not contain the inlet DOFs, whereas the state vector does
		const int jacOffset = point * idxr.strideColRadialNode();
		const int pointOffset = idxr.offsetC() + jacOffset;
		const ColumnPosition colPos{ _convDispOp.relativeAxialCoordinate(point / _disc.radNPoints), _convDispOp.relativeRadialCoordinate(point % _disc.radNPoints), 0.0 };

		// Algebraic rows: dg_eq / dc * cDot = -dg_eq / dt
		linalg::BandedEigenSparseRowIterator eqJac(_globalJacDisc, jacOffset + nMoieties);
		unsigned int eqIdx = 0;
		for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
		{
			if (!reaction)
				continue;

			reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, _disc.nComp, vecStateY + pointOffset, eqIdx, nMoieties, eqJac, tlmAlloc.manageRemainingMemory());
		}

		cadet_assert(eqIdx == nEq);

		// Explicitly time-dependent equilibrium equations are not supported yet
		std::fill_n(vecStateYdot + pointOffset + nMoieties, nEq, 0.0);
	}
}

/**
 * @brief Projects the bulk initial sensitivities onto the linearized rapid-equilibrium reactions
 * @details Keeps the conserved moieties @f$ L s @f$ of the initial sensitivity and solves the linearized
 *          equilibrium equations @f$ \frac{\partial g}{\partial c} s = -\frac{\partial g}{\partial p} @f$
 *          for the bulk sensitivities at every bulk point. Nothing is done without rapid-equilibrium reactions.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] vecStateY Consistently initialized state vector
 * @param [in,out] vecSensY Sensitivity state vector of parameter @p param
 * @param [in] adRes Residual vector of AD datatypes with parameter sensitivities
 * @param [in] param Index of the parameter (AD direction) of the sensitivity
 * @param [in] threadLocalMem Thread local memory
 */
void ColumnModel2D::consistentInitialBulkLiquidEquilibriumSensitivity(const SimulationTime& simTime, double const* vecStateY, double* const vecSensY, active const* adRes, unsigned int param, util::ThreadLocalStorage& threadLocalMem)
{
	const auto& cm = _reaction.conservedMoieties("liquid");
	if (!cm.hasRapidEquilibrium())
		return;

	Indexer idxr(_disc);
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	const unsigned int nMoieties = cm.numMoieties();
	const unsigned int nEq = cm.numEquilibriumReactions();
	const unsigned int probSize = _disc.nComp;

	LinearBufferAllocator tlmAlloc = threadLocalMem.get();
	BufferedArray<double> matrixBuffer = tlmAlloc.array<double>(probSize * probSize);
	BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<double> scaleBuffer = tlmAlloc.array<double>(probSize);
	BufferedArray<lapackInt_t> pivotBuffer = tlmAlloc.array<lapackInt_t>(probSize);
	double* const rhs = static_cast<double*>(rhsBuffer);
	double* const scaleFactors = static_cast<double*>(scaleBuffer);
	linalg::DenseMatrixView jacobianMatrix(static_cast<double*>(matrixBuffer), static_cast<lapackInt_t*>(pivotBuffer), probSize, probSize);

	for (unsigned int point = 0; point < _disc.nBulkPoints; ++point)
	{
		const int pointOffset = idxr.offsetC() + point * idxr.strideColRadialNode();
		const ColumnPosition colPos{ _convDispOp.relativeAxialCoordinate(point / _disc.radNPoints), _convDispOp.relativeRadialCoordinate(point % _disc.radNPoints), 0.0 };

		// Upper part: conserved moieties, lower part: linearized equilibrium equations
		jacobianMatrix.setAll(0.0);
		for (unsigned int moiety = 0; moiety < nMoieties; ++moiety)
		{
			for (unsigned int comp = 0; comp < probSize; ++comp)
				jacobianMatrix.native(moiety, comp) = L(moiety, comp);
		}

		unsigned int eqIdx = 0;
		for (auto const* reaction : _reaction.getDynReactionVector("liquid"))
		{
			if (!reaction)
				continue;

			reaction->analyticEquilibriumJacobian(simTime.t, simTime.secIdx, colPos, probSize, vecStateY + pointOffset, eqIdx, nMoieties, jacobianMatrix.row(nMoieties), tlmAlloc.manageRemainingMemory());
		}

		cadet_assert(eqIdx == nEq);

		// The moieties of the initial sensitivity are kept, the equilibrium rows of the (transformed)
		// residual hold dg / dp
		cm.applyToVector(rhs, vecSensY + pointOffset, probSize);
		for (unsigned int eq = 0; eq < nEq; ++eq)
			rhs[nMoieties + eq] = -adRes[pointOffset + nMoieties + eq].getADValue(param);

		jacobianMatrix.rowScaleFactors(scaleFactors);
		jacobianMatrix.scaleRows(scaleFactors);
		jacobianMatrix.factorize();
		jacobianMatrix.solve(scaleFactors, rhs);

		std::copy_n(rhs, probSize, vecSensY + pointOffset);
	}
}

/**
 * @brief Computes consistent initial values (state variables without their time derivatives)
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
 *                 Once all @f$ c_i @f$, @f$ c_{p,i} @f$, and @f$ q_i^{(j)} @f$ have been computed, solve for the
 *                 fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{y}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the state vector @f$ y @f$ is fixed). The resulting system
 *                 has a similar structure as the system Jacobian.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for differential equations and 0 for algebraic equations
 *     (@f$ -\frac{\partial F}{\partial t}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the diagonal blocks are solved in parallel.
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     diagonal blocks.</li>
 *          </ol>
 *     This function performs step 1. See consistentInitialTimeDerivative() for step 2.
 *
 * 	   This function is to be used with consistentInitialTimeDerivative(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in,out] vecStateY State vector with initial values that are to be updated for consistency
 * @param [in,out] adJac Jacobian information for AD (AD vectors for residual and state, direction offset)
 * @param [in] errorTol Error tolerance for algebraic equations
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
void ColumnModel2D::consistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// Step 1: Solve algebraic equations

	// Step 1a: Solve rapid-equilibrium reactions in the bulk liquid
	consistentInitialBulkLiquidEquilibrium(simTime, vecStateY, errorTol, threadLocalMem);

	// Step 1b: Compute quasi-stationary binding model state
	for (unsigned int parType = 0; parType < _disc.nParType; ++parType)
	{
		if (!_binding[parType]->hasQuasiStationaryReactions())
			continue;

		// Copy quasi-stationary binding mask to a local array that also includes the mobile phase
		std::vector<int> qsMask(_disc.nComp + _disc.strideBound[parType], false);
		int const* const qsMaskSrc = _binding[parType]->reactionQuasiStationarity();
		std::copy_n(qsMaskSrc, _disc.strideBound[parType], qsMask.data() + _disc.nComp);

		// Activate mobile phase components that have at least one active bound state
		unsigned int bndStartIdx = 0;
		unsigned int numActiveComp = 0;
		for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
		{
			for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * parType + comp]; ++bnd)
			{
				if (qsMaskSrc[bndStartIdx + bnd])
				{
					++numActiveComp;
					qsMask[comp] = true;
					break;
				}
			}

			bndStartIdx += _disc.nBound[_disc.nComp * parType + comp];
		}

		const linalg::ConstMaskArray mask{ qsMask.data(), static_cast<int>(_disc.nComp + _disc.strideBound[parType]) };
		const int probSize = linalg::numMaskActive(mask);

		// AD directions of this particle type, see prepareADvectors()
		const unsigned int parDirOffset = adJac.adDirOffset + particleJacobianAdDirOffset(parType);

#ifdef CADET_PARALLELIZE
		tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nBulkPoints), [&](std::size_t pblk)
#else
		for (unsigned int pblk = 0; pblk < _disc.nBulkPoints; ++pblk)
#endif
		{
			LinearBufferAllocator tlmAlloc = threadLocalMem.get();

			// z and r coordinates (column length/radius normed to 1) of current node - needed in externally dependent adsorption kinetic
			const int axNodeIdx = std::floor(pblk / _disc.radNPoints);
			const int radNodeIdx = pblk % _disc.radNPoints;
			const double z = _convDispOp.relativeAxialCoordinate(axNodeIdx);
			const double r = _convDispOp.relativeRadialCoordinate(radNodeIdx);

			// Get workspace memory
			BufferedArray<double> nonlinMemBuffer = tlmAlloc.array<double>(_nonlinearSolver->workspaceSize(probSize));
			double* const nonlinMem = static_cast<double*>(nonlinMemBuffer);

			BufferedArray<double> solutionBuffer = tlmAlloc.array<double>(probSize);
			double* const solution = static_cast<double*>(solutionBuffer);

			BufferedArray<double> fullResidualBuffer = tlmAlloc.array<double>(mask.len);
			double* const fullResidual = static_cast<double*>(fullResidualBuffer);

			BufferedArray<double> fullXBuffer = tlmAlloc.array<double>(mask.len);
			double* const fullX = static_cast<double*>(fullXBuffer);

			BufferedArray<double> fullJacobianBuffer = tlmAlloc.array<double>(mask.len * mask.len);
			linalg::DenseMatrixView fullJacobianMatrix(static_cast<double*>(fullJacobianBuffer), nullptr, mask.len, mask.len);

			// The nonlinear solver factorizes this matrix, so it has to own its pivot array
			linalg::DenseMatrix jacobianMatrix;
			jacobianMatrix.resize(probSize, probSize);

			BufferedArray<double> conservedQuantsBuffer = tlmAlloc.array<double>(numActiveComp);
			double* const conservedQuants = static_cast<double*>(conservedQuantsBuffer);

			const parts::cell::CellParameters cellResParams
			{
				_disc.nComp,
				_disc.nBound + _disc.nComp * parType,
				_disc.boundOffset + _disc.nComp * parType,
				_disc.strideBound[parType],
				_binding[parType]->reactionQuasiStationarity(),
				_particles[parType]->getPorosity(),
				_particles[parType]->getPoreAccessFactor(),
				_binding[parType],
				nullptr
			};

			const int localOffsetToParticle = idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ static_cast<unsigned int>(pblk) });

			for (std::size_t shell = 0; shell < static_cast<std::size_t>(_disc.nParPoints[parType]); ++shell)
			{
				const int localOffsetInParticle = static_cast<int>(shell) * idxr.strideParNode(parType);

				// Get pointer to q variables in a shell of particle pblk
				double* const qShell = vecStateY + localOffsetToParticle + localOffsetInParticle + idxr.strideParLiquid();
				active* const localAdRes = adJac.adRes ? adJac.adRes + localOffsetToParticle + localOffsetInParticle : nullptr;
				active* const localAdY = adJac.adY ? adJac.adY + localOffsetToParticle + localOffsetInParticle : nullptr;

				const ColumnPosition colPos{ z, r, static_cast<double>(_particles[parType]->relativeCoordinate(shell)) };

				// Determine whether nonlinear solver is required
				if (!_binding[parType]->preConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc))
					CADET_PAR_CONTINUE;

				// Extract initial values from current state
				linalg::selectVectorSubset(qShell - _disc.nComp, mask, solution);

				// Save values of conserved moieties
				const double epsQ = 1.0 - static_cast<double>(_particles[parType]->getPorosity());
				linalg::conservedMoietiesFromPartitionedMask(mask, _disc.nBound + parType * _disc.nComp, _disc.nComp, qShell - _disc.nComp, conservedQuants, static_cast<double>(_particles[parType]->getPorosity()), epsQ);

				std::function<bool(double const* const, linalg::detail::DenseMatrixBase&)> jacFunc;
				if (localAdY && localAdRes)
				{
					jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
						{
							// Copy over state vector to AD state vector (without changing directional values to keep seed vectors)
							// and initialize residuals with zero (also resetting directional values)
							ad::copyToAd(qShell - _disc.nComp, localAdY, mask.len);
							// @todo Check if this is necessary
							ad::resetAd(localAdRes, mask.len);

							// Prepare input vector by overwriting masked items
							linalg::applyVectorSubset(x, mask, localAdY);

							// Call residual function
							parts::cell::residualKernel<active, active, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>(
								simTime.t, simTime.secIdx, colPos, localAdY, nullptr, localAdRes, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
							);

							// Extract the dense cell Jacobian from the dedicated AD directions of this particle type
							for (int row = 0; row < mask.len; ++row)
							{
								for (int col = 0; col < mask.len; ++col)
									fullJacobianMatrix.native(row, col) = localAdRes[row].getADValue(parDirOffset + localOffsetInParticle + col);
							}

							// Extract Jacobian from full Jacobian
							mat.setAll(0.0);
							linalg::copyMatrixSubset(fullJacobianMatrix, mask, mask, mat);

							// Replace upper part with conservation relations
							mat.submatrixSetAll(0.0, 0, 0, numActiveComp, probSize);

							unsigned int bndIdx = _disc.nComp;
							unsigned int rIdx = 0;
							unsigned int bIdx = 0;
							for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
							{
								if (!mask.mask[comp])
								{
									bndIdx += _disc.nBound[_disc.nComp * parType + comp];
									continue;
								}

								mat.native(rIdx, rIdx) = static_cast<double>(_particles[parType]->getPorosity());

								for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * parType + comp]; ++bnd, ++bndIdx)
								{
									if (mask.mask[bndIdx])
									{
										mat.native(rIdx, bIdx + numActiveComp) = epsQ;
										++bIdx;
									}
								}

								++rIdx;
							}

							return true;
						};
				}
				else
				{
					jacFunc = [&](double const* const x, linalg::detail::DenseMatrixBase& mat)
						{
							// Prepare input vector by overwriting masked items
							std::copy_n(qShell - _disc.nComp, mask.len, fullX);
							linalg::applyVectorSubset(x, mask, fullX);

							// Call residual function
							fullJacobianMatrix.setAll(0.0);
							parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, true, true>(
								simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
							);

							// Extract Jacobian from full Jacobian
							mat.setAll(0.0);
							linalg::copyMatrixSubset(fullJacobianMatrix, mask, mask, mat);

							// Replace upper part with conservation relations
							mat.submatrixSetAll(0.0, 0, 0, numActiveComp, probSize);

							unsigned int bndIdx = _disc.nComp;
							unsigned int rIdx = 0;
							unsigned int bIdx = 0;
							for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
							{
								if (!mask.mask[comp])
								{
									bndIdx += _disc.nBound[_disc.nComp * parType + comp];
									continue;
								}

								mat.native(rIdx, rIdx) = static_cast<double>(_particles[parType]->getPorosity());

								for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * parType + comp]; ++bnd, ++bndIdx)
								{
									if (mask.mask[bndIdx])
									{
										mat.native(rIdx, bIdx + numActiveComp) = epsQ;
										++bIdx;
									}
								}

								++rIdx;
							}

							return true;
						};
				}

				// Apply nonlinear solver
				_nonlinearSolver->solve(
					[&](double const* const x, double* const r)
					{
						// Prepare input vector by overwriting masked items
						std::copy_n(qShell - _disc.nComp, mask.len, fullX);
						linalg::applyVectorSubset(x, mask, fullX);

						// Call residual function
						parts::cell::residualKernel<double, double, double, parts::cell::CellParameters, linalg::DenseBandedRowIterator, false, true>(
							simTime.t, simTime.secIdx, colPos, fullX, nullptr, fullResidual, fullJacobianMatrix.row(0), cellResParams, tlmAlloc
						);

						// Extract values from residual
						linalg::selectVectorSubset(fullResidual, mask, r);

						// Calculate residual of conserved moieties
						std::fill_n(r, numActiveComp, 0.0);
						unsigned int bndIdx = _disc.nComp;
						unsigned int rIdx = 0;
						unsigned int bIdx = 0;
						for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						{
							if (!mask.mask[comp])
							{
								bndIdx += _disc.nBound[_disc.nComp * parType + comp];
								continue;
							}

							r[rIdx] = static_cast<double>(_particles[parType]->getPorosity()) * x[rIdx] - conservedQuants[rIdx];

							for (unsigned int bnd = 0; bnd < _disc.nBound[_disc.nComp * parType + comp]; ++bnd, ++bndIdx)
							{
								if (mask.mask[bndIdx])
								{
									r[rIdx] += epsQ * x[bIdx + numActiveComp];
									++bIdx;
								}
							}

							++rIdx;
						}

						return true;
					},
					jacFunc, errorTol, solution, nonlinMem, jacobianMatrix, probSize);

				// Apply solution
				linalg::applyVectorSubset(solution, mask, qShell - idxr.strideParLiquid());

				// Refine / correct solution
				_binding[parType]->postConsistentInitialState(simTime.t, simTime.secIdx, colPos, qShell, qShell - idxr.strideParLiquid(), tlmAlloc);
			}
		} CADET_PARFOR_END;
	}

	// reset jacobian pattern //@todo can this be avoided?
	bool hasBulkReactions = _reaction.hasReactions();
	setJacobianPattern(_globalJacDisc, simTime.secIdx, hasBulkReactions);
}

/**
 * @brief Computes consistent initial time derivatives
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
 *                 Once all @f$ c_i @f$, @f$ c_{p,i} @f$, and @f$ q_i^{(j)} @f$ have been computed, solve for the
 *                 fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{y}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the state vector @f$ y @f$ is fixed). The resulting system
 *                 has a similar structure as the system Jacobian.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for differential equations and 0 for algebraic equations
 *     (@f$ -\frac{\partial F}{\partial t}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the diagonal blocks are solved in parallel.
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     diagonal blocks.</li>
 *          </ol>
 *     This function performs step 2. See consistentInitialState() for step 1.
 *
 * 	   This function is to be used with consistentInitialState(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] vecStateY Consistently initialized state vector
 * @param [in,out] vecStateYdot On entry, residual without taking time derivatives into account. On exit, consistent state time derivatives.
 */
void ColumnModel2D::consistentInitialTimeDerivative(const SimulationTime& simTime, double const* vecStateY, double* const vecStateYdot, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// Step 2: Compute the correct time derivative of the state vector

	// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

	// Note that the residual has not been negated, yet. We will do that now.
	for (unsigned int i = 0; i < numDofs(); ++i)
		vecStateYdot[i] = -vecStateYdot[i];

	std::fill_n(_globalJacDisc.valuePtr(), _globalJacDisc.nonZeros(), 0.0);

	// Handle bulk column block
	consistentInitialBulkTimeDerivative(simTime, vecStateY, vecStateYdot, threadLocalMem);

	// Process the particle blocks
#ifdef CADET_PARALLELIZE
	tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nParType), [&](std::size_t parType)
#else
	for (unsigned int parType = 0; parType < _disc.nParType; ++parType)
#endif
	{
		for (unsigned int blk = 0; blk < _disc.axNPoints * _disc.radNPoints; ++blk)
		{
			// Midpoint of current column cell (z, rho coordinate) - needed in externally dependent adsorption kinetic
			const unsigned int axialNode = blk / _disc.radNPoints;
			const unsigned int radialNode = blk % _disc.radNPoints;

			const double z = static_cast<double>(_convDispOp.relativeAxialCoordinate(axialNode)) * static_cast<double>(_convDispOp.columnLength());
			const double r = static_cast<double>(_convDispOp.relativeRadialCoordinate(radialNode)) * static_cast<double>(_convDispOp.columnRadius());

			linalg::BandedEigenSparseRowIterator jac(_globalJacDisc, idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ blk }) - idxr.offsetC());

			LinearBufferAllocator tlmAlloc = threadLocalMem.get();

			double* const dFluxDt = _tempState + idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ blk });


			for (unsigned int j = 0; j < _disc.nParPoints[parType]; ++j)
			{

				addTimeDerivativeToJacobianParticleShell(jac, idxr, 1.0, parType); // Mobile and solid phase equations (advances jac accordingly)

				// Iterator jac has already been advanced to next shell

				if (!_binding[parType]->hasQuasiStationaryReactions())
					continue;

				// Get iterators to beginning of solid phase
				const unsigned int offSetParSolidPoint = idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ blk }) - idxr.offsetC() + j * idxr.strideParNode(parType) + static_cast<unsigned int>(idxr.strideParLiquid());
				linalg::BandedEigenSparseRowIterator jacSolidOrig(_globalJac, offSetParSolidPoint);
				linalg::BandedEigenSparseRowIterator jacSolid(_globalJacDisc, offSetParSolidPoint);

				int const* const mask = _binding[parType]->reactionQuasiStationarity();
				double* const qShellDot = vecStateYdot + idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ blk }) + idxr.strideParLiquid();

				// Obtain derivative of fluxes wrt. time
				std::fill_n(dFluxDt, _disc.strideBound[parType], 0.0);
				if (_binding[parType]->dependsOnTime())
				{
					_binding[parType]->timeDerivativeQuasiStationaryFluxes(simTime.t, simTime.secIdx,
						ColumnPosition{ z, r, static_cast<double>(_particles[parType]->relativeCoordinate(j)) },
						qShellDot - _disc.nComp, qShellDot, dFluxDt, tlmAlloc);
				}

				// Copy row from original Jacobian and set right hand side
				for (int i = 0; i < idxr.strideParBound(parType); ++i, ++jacSolid, ++jacSolidOrig)
				{
					if (!mask[i])
						continue;

					jacSolid.copyRowFrom(jacSolidOrig);
					qShellDot[i] = -dFluxDt[i];
				}
			}
		}

	} CADET_PARFOR_END;

	_linearSolver->factorize(_globalJacDisc, 0, static_cast<int>(_globalJacDisc.rows()));

	if (cadet_unlikely(_linearSolver->info() != Eigen::Success)) {
		LOG(Error) << "Factorize() failed";
	}

	Eigen::Map<Eigen::VectorXd> yDot(vecStateYdot + idxr.offsetC(), numPureDofs());

	_linearSolver->solve(yDot.data(), static_cast<int>(yDot.size()));

	if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
	{
		LOG(Error) << "Solve() failed";
	}
}

/**
 * @brief Computes approximately / partially consistent initial values (state variables without their time derivatives)
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          This function performs a relaxed consistent initialization: Only parts of the vectors are updated
 *          and, hence, consistency is not guaranteed. Since there is less work to do, it is probably faster than
 *          the standard process represented by consistentInitialState().
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 Only solve for the fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 in the column
 *                 bulk and flux blocks.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for the bulk block and 0 for the flux block.
 *
 *     The linear system is solved by backsubstitution. First, the bulk block is solved.
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     bulk block and the unchanged particle block time derivative vectors.</li>
 *          </ol>
 *     This function performs step 1. See leanConsistentInitialTimeDerivative() for step 2.
 *
 * 	   This function is to be used with leanConsistentInitialTimeDerivative(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in,out] vecStateY State vector with initial values that are to be updated for consistency
 * @param [in,out] adJac Jacobian information for AD (AD vectors for residual and state, direction offset)
 * @param [in] errorTol Error tolerance for algebraic equations
 */
void ColumnModel2D::leanConsistentInitialState(const SimulationTime& simTime, double* const vecStateY, const AdJacobianParams& adJac, double errorTol, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// The lean initialization does not solve the bulk liquid equilibrium equations. They are algebraic
	// and hold no time derivative that leanConsistentInitialTimeDerivative() could use to absorb the
	// resulting residual, so it would remain in the initial state.
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel2D lean consistent initialization: reactions in rapid equilibrium are not supported yet");

	// Step 1: Nothing to do here as there are no flux state variables
}

/**
 * @brief Computes approximately / partially consistent initial time derivatives
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] the initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ have
 *          to be consistent. This functions updates the initial state \f$ y_0 \f$ and overwrites the time
 *          derivative \f$ \dot{y}_0 \f$ such that they are consistent.
 *
 *          This function performs a relaxed consistent initialization: Only parts of the vectors are updated
 *          and, hence, consistency is not guaranteed. Since there is less work to do, it is probably faster than
 *          the standard process represented by consistentInitialTimeDerivative().
 *
 *          The process works in two steps:
 *          <ol>
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 Only solve for the fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
 *              <li>Compute the time derivatives of the state @f$ \dot{y} @f$ such that the residual is 0 in the column
 *                 bulk and flux blocks.
 *
 *     The right hand side of the linear system is given by the negative residual without contribution
 *     of @f$ \dot{y} @f$ for the bulk block and 0 for the flux block.
 *
 *     The linear system is solved by backsubstitution. First, the bulk block is solved.
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     bulk block and the unchanged particle block time derivative vectors.</li>
 *          </ol>
 *     This function performs step 2. See leanConsistentInitialState() for step 1.
 *
 * 	   This function is to be used with leanConsistentInitialState(). Do not mix normal and lean
 *     consistent initialization!
 *
 * @param [in] t Current time point
 * @param [in] vecStateY (Lean) consistently initialized state vector
 * @param [in,out] vecStateYdot On entry, inconsistent state time derivatives. On exit, partially consistent state time derivatives.
 * @param [in] res On entry, residual without taking time derivatives into account. The data is overwritten during execution of the function.
 */
void ColumnModel2D::leanConsistentInitialTimeDerivative(double t, double const* const vecStateY, double* const vecStateYdot, double* const res, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// The bulk block below is treated as identity, i.e., all bulk rows are assumed to be differential.
	// With rapid-equilibrium reactions, the bulk rows hold the conserved moieties (dF / dyDot = L) and
	// the algebraic equilibrium equations instead.
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel2D lean consistent initialization: reactions in rapid equilibrium are not supported yet");

	// Step 2: Compute the correct time derivative of the state vector

	// Step 2a: Assemble, factorize, and solve column bulk block of linear system

	// Note that the residual is not negated as required at this point. We will fix that later.

	double* const resSlice = res + idxr.offsetC();

	// Nothing to do for the bulk block (Identity block)

	// Note that we have solved with the *positive* residual as right hand side
	// instead of the *negative* one. Fortunately, we are dealing with linear systems,
	// which means that we can just negate the solution.
	double* const yDotSlice = vecStateYdot + idxr.offsetC();
	for (unsigned int i = 0; i < _disc.axNPoints * _disc.radNPoints * _disc.nComp; ++i)
		yDotSlice[i] = -resSlice[i];
}

void ColumnModel2D::initializeSensitivityStates(const std::vector<double*>& vecSensY) const
{
	Indexer idxr(_disc);
	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const stateYbulk = vecSensY[param] + idxr.offsetC();

		// Loop over axial nodes
		for (unsigned int col = 0; col < _disc.axNPoints; ++col)
		{
			// Loop over radial elements
			for (unsigned int radZone = 0; radZone < _disc.radNElem; ++radZone)
			{
				// Loop over components in cell
				for (unsigned comp = 0; comp < _disc.nComp; ++comp)
				{
					for (unsigned radNode = 0; radNode < _disc.radNNodes; ++radNode)
						stateYbulk[col * idxr.strideColAxialNode() + radZone * idxr.strideColRadialZone() + radNode * idxr.strideColRadialNode() + comp * idxr.strideColComp()] = _initC[comp + radZone * _disc.nComp].getADValue(param);
				}
			}
		}

		// Loop over particles
		for (unsigned int parType = 0; parType < _disc.nParType; ++parType)
		{
			for (unsigned int blk = 0; blk < _disc.nBulkPoints; ++blk)
			{
				const unsigned int radZone = floor((blk % _disc.radNPoints) / _disc.radNNodes);
				const unsigned int offset = idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ blk });

				// Loop over particle nodes
				for (unsigned int shell = 0; shell < _disc.nParPoints[parType]; ++shell)
				{
					const unsigned int shellOffset = offset + shell * idxr.strideParNode(parType);
					double* const stateYparticle = vecSensY[param] + shellOffset;
					double* const stateYparticleSolid = stateYparticle + idxr.strideParLiquid();

					// Initialize c^p
					for (unsigned int comp = 0; comp < _disc.nComp; ++comp)
						stateYparticle[comp] = _initCp[comp + _disc.nComp * parType + radZone * _disc.nComp * _disc.nParType].getADValue(param);

					// Initialize c^s
					active const* const iq = _initCs.data() + radZone * _disc.strideBound[_disc.nParType] + _disc.nBoundBeforeType[parType];
					for (unsigned int bnd = 0; bnd < _disc.strideBound[parType]; ++bnd)
						stateYparticleSolid[bnd] = iq[bnd].getADValue(param);
				}
			}
		}
	}
}

/**
 * @brief Computes consistent initial values and time derivatives of sensitivity subsystems
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] and initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$,
 *          the sensitivity system for a parameter @f$ p @f$ reads
 *          \f[ \frac{\partial F}{\partial y}(t, y, \dot{y}) s + \frac{\partial F}{\partial \dot{y}}(t, y, \dot{y}) \dot{s} + \frac{\partial F}{\partial p}(t, y, \dot{y}) = 0. \f]
 *          The initial values of this linear DAE, @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p} @f$
 *          have to be consistent with the sensitivity DAE. This functions updates the initial sensitivity\f$ s_0 \f$ and overwrites the time
 *          derivative \f$ \dot{s}_0 \f$ such that they are consistent.
 *
 *          The process follows closely the one of consistentInitialConditions() and, in fact, is a linearized version of it.
 *          This is necessary because the initial conditions of the sensitivity system \f$ s_0 \f$ and \f$ \dot{s}_0 \f$ are
 *          related to the initial conditions \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ of the original DAE by differentiating them
 *          with respect to @f$ p @f$: @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p}. @f$
 *          <ol>
 *              <li>Solve all algebraic equations in the model (e.g., quasi-stationary isotherms, reaction equilibria).
 *                 Once all @f$ c_i @f$, @f$ c_{p,i} @f$, and @f$ q_i^{(j)} @f$ have been computed, solve for the
 *                 fluxes @f$ j_{f,i} @f$. Let @f$ \mathcal{I}_a @f$ be the index set of algebraic equations, then, at this point, we have
 *                 \f[ \left( \frac{\partial F}{\partial y}(t, y_0, \dot{y}_0) s + \frac{\partial F}{\partial p}(t, y_0, \dot{y}_0) \right)_{\mathcal{I}_a} = 0. \f]</li>
 *              <li>Compute the time derivatives of the sensitivity @f$ \dot{s} @f$ such that the differential equations hold.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{s}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the sensitivity vector @f$ s @f$ is fixed). The resulting system
 *                 has a similar structure as the system Jacobian.
 *
 *     Let @f$ \mathcal{I}_d @f$ denote the index set of differential equations.
 *     The right hand side of the linear system is given by @f[ -\frac{\partial F}{\partial y}(t, y, \dot{y}) s - \frac{\partial F}{\partial p}(t, y, \dot{y}), @f]
 *     which is 0 for algebraic equations (@f$ -\frac{\partial^2 F}{\partial t \partial p}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the diagonal blocks are solved in parallel.
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     diagonal blocks.</li>
 *          </ol>
 *     This function requires the parameter sensitivities to be computed beforehand and up-to-date Jacobians.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] simState Consistent state of the simulation (state vector and its time derivative)
 * @param [in,out] vecSensY Sensitivity subsystem state vectors
 * @param [in,out] vecSensYdot Time derivative state vectors of the sensitivity subsystems to be initialized
 * @param [in] adRes Pointer to residual vector of AD datatypes with parameter sensitivities
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
void ColumnModel2D::consistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
	std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const sensY = vecSensY[param];
		double* const sensYdot = vecSensYdot[param];

		// Copy parameter derivative dF / dp from AD and negate it
		for (unsigned int i = _disc.nComp * _disc.radNPoints; i < numDofs(); ++i)
			sensYdot[i] = -adRes[i].getADValue(param);

		// Step 1: Solve algebraic equations

		// Step 1a: Project bulk sensitivities onto the linearized rapid-equilibrium reactions
		consistentInitialBulkLiquidEquilibriumSensitivity(simTime, simState.vecStateY, sensY, adRes, static_cast<unsigned int>(param), threadLocalMem);

		// Step 1b: Compute quasi-stationary binding model state
		for (unsigned int parType = 0; parType < _disc.nParType; ++parType)
		{
			if (!_binding[parType]->hasQuasiStationaryReactions())
				continue;

			int const* const qsMask = _binding[parType]->reactionQuasiStationarity();
			const linalg::ConstMaskArray mask{ qsMask, static_cast<int>(_disc.strideBound[parType]) };
			const int probSize = linalg::numMaskActive(mask);

			if (probSize == 0)
				continue;

			for (unsigned int pblk = 0; pblk < _disc.axNPoints * _disc.radNPoints; ++pblk)
			{
				// Get workspace memory
				LinearBufferAllocator tlmAlloc = threadLocalMem.get();

				BufferedArray<double> rhsBuffer = tlmAlloc.array<double>(probSize);
				double* const rhs = static_cast<double*>(rhsBuffer);

				BufferedArray<double> rhsUnmaskedBuffer = tlmAlloc.array<double>(idxr.strideParBound(parType));
				double* const rhsUnmasked = static_cast<double*>(rhsUnmaskedBuffer);

				BufferedArray<double> maskedMultiplierBuffer = tlmAlloc.array<double>(idxr.strideParNode(parType));
				double* const maskedMultiplier = static_cast<double*>(maskedMultiplierBuffer);

				BufferedArray<double> scaleFactorBuffer = tlmAlloc.array<double>(probSize);
				double* const scaleFactors = static_cast<double*>(scaleFactorBuffer);

				// The matrix is factorized, so it has to own its pivot array
				linalg::DenseMatrix jacobianMatrix;
				jacobianMatrix.resize(probSize, probSize);

				for (unsigned int shell = 0; shell < _disc.nParPoints[parType]; ++shell)
				{
					// The Jacobian does not contain the inlet DOFs, whereas the state vector does
					const int shellOffset = idxr.offsetCp(ParticleTypeIndex{ parType }, ParticleIndex{ static_cast<unsigned int>(pblk) }) + static_cast<int>(shell) * idxr.strideParNode(parType);
					const int qOffset = shellOffset + idxr.strideParLiquid();
					const int jacShellOffset = shellOffset - idxr.offsetC();
					const int jacQOffset = qOffset - idxr.offsetC();

					// Extract subproblem Jacobian from full Jacobian
					jacobianMatrix.setAll(0.0);
					linalg::copyMatrixSubset(_globalJac, mask, mask, jacQOffset, jacQOffset, jacobianMatrix);

					// Construct right hand side, which holds -dF / dp - dF / dy * s at this point
					linalg::selectVectorSubset(sensYdot + qOffset, mask, rhs);

					// Zero out the unknown (masked) elements, the remainder of the shell is already known
					std::copy_n(sensY + shellOffset, idxr.strideParNode(parType), maskedMultiplier);
					linalg::fillVectorSubset(maskedMultiplier + _disc.nComp, mask, 0.0);

					// Subtract the contribution of the known part of the shell from the right hand side
					Eigen::Map<Eigen::VectorXd> maskedMultiplier_eigen(maskedMultiplier, idxr.strideParNode(parType));
					Eigen::Map<Eigen::VectorXd> rhsUnmasked_eigen(rhsUnmasked, idxr.strideParBound(parType));
					rhsUnmasked_eigen = _globalJac.block(jacQOffset, jacShellOffset, idxr.strideParBound(parType), idxr.strideParNode(parType)) * maskedMultiplier_eigen;
					linalg::vectorSubsetAdd(rhsUnmasked, mask, -1.0, 1.0, rhs);

					// Precondition
					jacobianMatrix.rowScaleFactors(scaleFactors);
					jacobianMatrix.scaleRows(scaleFactors);

					// Solve
					jacobianMatrix.factorize();
					jacobianMatrix.solve(scaleFactors, rhs);

					// Write back
					linalg::applyVectorSubset(rhs, mask, sensY + qOffset);
				}
			}
		}

		// Step 2: Compute the correct time derivative of the state vector

		// Step 2a: Assemble, factorize, and solve diagonal blocks of linear system

		// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in sensYdot
		multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, sensYdot);

		// Note that we have correctly negated the right hand side

		// Assemble bulk block
		std::fill_n(_globalJacDisc.valuePtr(), _globalJacDisc.nonZeros(), 0.0);
		consistentInitialBulkTimeDerivative(simTime, simState.vecStateY, sensYdot, threadLocalMem);

		// Process the particle blocks
#ifdef CADET_PARALLELIZE
		tbb::parallel_for(std::size_t(0), static_cast<std::size_t>(_disc.nParType), [&](std::size_t parType)
#else
		for (unsigned int parType = 0; parType < _disc.nParType; ++parType)
#endif
		{
			for (unsigned int pblk = 0; pblk < _disc.nBulkPoints; ++pblk)
			{
				// Assemble
				linalg::BandedEigenSparseRowIterator jacPar(_globalJacDisc, idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ pblk }) - idxr.offsetC());

				// Mobile and solid phase
				for (unsigned int j = 0; j < _disc.nParPoints[parType]; ++j)
				{
					// Time derivative for mobile and solid phase equations (advances jac accordingly)
					addTimeDerivativeToJacobianParticleShell(jacPar, idxr, 1.0, parType);

					// Iterator jac has already been advanced to next shell

					// Overwrite rows corresponding to algebraic equations with the Jacobian and set right hand side to 0
					if (_binding[parType]->hasQuasiStationaryReactions())
					{
						// Get iterators to beginning of solid phase
						const int offSetParSolidPoint = idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ pblk }) - idxr.offsetC() + j * idxr.strideParNode(parType) + idxr.strideParLiquid();
						linalg::BandedEigenSparseRowIterator jacSolidOrig(_globalJac, offSetParSolidPoint);
						linalg::BandedEigenSparseRowIterator jacSolid(_globalJacDisc, offSetParSolidPoint);

						int const* const mask = _binding[parType]->reactionQuasiStationarity();
						double* const qShellDot = sensYdot + idxr.offsetCp(ParticleTypeIndex{ static_cast<unsigned int>(parType) }, ParticleIndex{ pblk }) + idxr.strideParLiquid();

						// Copy row from original Jacobian and set right hand side
						for (int i = 0; i < idxr.strideParBound(parType); ++i, ++jacSolid, ++jacSolidOrig)
						{
							if (!mask[i])
								continue;

							jacSolid.copyRowFrom(jacSolidOrig);

							// Right hand side is -\frac{\partial^2 res(t, y, \dot{y})}{\partial p \partial t}
							// If the residual is not explicitly depending on time, this expression is 0
							// @todo This is wrong if external functions are used. Take that into account!
							qShellDot[i] = 0.0;
						}
					}
				}
			}

		} CADET_PARFOR_END;

		// The right hand side of the pure DOFs starts after the inlet DOFs, just as the Jacobian block below
		Eigen::Map<Eigen::VectorXd> yDot(sensYdot + idxr.offsetC(), numPureDofs());

		// Factorize
		_linearSolver->factorize(_globalJacDisc, 0, static_cast<int>(_globalJacDisc.rows()));

		if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
		{
			LOG(Error) << "Factorize() failed";
		}
		// Solve
		_linearSolver->solve(yDot.data(), numPureDofs());

		if (cadet_unlikely(_linearSolver->info() != Eigen::Success))
		{
			LOG(Error) << "Solve() failed";
		}

		// TODO: Right hand side for fluxes should be -d^2res/(dp dy) * \dot{y}
		// If parameters depend on time, then it should be
		// -d^2res/(dp dy) * \dot{y} - d^2res/(dt dy) * s - d^2res/(dp dt)
	}
}

/**
 * @brief Computes approximately / partially consistent initial values and time derivatives of sensitivity subsystems
 * @details Given the DAE \f[ F(t, y, \dot{y}) = 0, \f] and initial values \f$ y_0 \f$ and \f$ \dot{y}_0 \f$,
 *          the sensitivity system for a parameter @f$ p @f$ reads
 *          \f[ \frac{\partial F}{\partial y}(t, y, \dot{y}) s + \frac{\partial F}{\partial \dot{y}}(t, y, \dot{y}) \dot{s} + \frac{\partial F}{\partial p}(t, y, \dot{y}) = 0. \f]
 *          The initial values of this linear DAE, @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p} @f$
 *          have to be consistent with the sensitivity DAE. This functions updates the initial sensitivity\f$ s_0 \f$ and overwrites the time
 *          derivative \f$ \dot{s}_0 \f$ such that they are consistent.
 *
 *          The process follows closely the one of leanConsistentInitialConditions() and, in fact, is a linearized version of it.
 *          This is necessary because the initial conditions of the sensitivity system \f$ s_0 \f$ and \f$ \dot{s}_0 \f$ are
 *          related to the initial conditions \f$ y_0 \f$ and \f$ \dot{y}_0 \f$ of the original DAE by differentiating them
 *          with respect to @f$ p @f$: @f$ s_0 = \frac{\partial y_0}{\partial p} @f$ and @f$ \dot{s}_0 = \frac{\partial \dot{y}_0}{\partial p}. @f$
 *          <ol>
 *              <li>Keep state and time derivative vectors as they are (i.e., do not solve algebraic equations).
 *                 Only solve for the fluxes @f$ j_{f,i} @f$ (only linear equations).</li>
 *              <li>Compute the time derivatives of the sensitivity @f$ \dot{s} @f$ such that the differential equations hold.
 *                 However, because of the algebraic equations, we need additional conditions to fully determine
 *                 @f$ \dot{s}@f$. By differentiating the algebraic equations with respect to time, we get the
 *                 missing linear equations (recall that the sensitivity vector @f$ s @f$ is fixed).
 *
 *     Let @f$ \mathcal{I}_d @f$ denote the index set of differential equations.
 *     The right hand side of the linear system is given by @f[ -\frac{\partial F}{\partial y}(t, y, \dot{y}) s - \frac{\partial F}{\partial p}(t, y, \dot{y}), @f]
 *     which is 0 for algebraic equations (@f$ -\frac{\partial^2 F}{\partial t \partial p}@f$, to be more precise).
 *
 *     The linear system is solved by backsubstitution. First, the bulk block is solved.
 *     Then, the equations for the fluxes @f$ j_f @f$ are solved by substituting in the solution of the
 *     bulk block and the unchanged particle block time derivative vectors.</li>
 *          </ol>
 *     This function requires the parameter sensitivities to be computed beforehand and up-to-date Jacobians.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in] simState Consistent state of the simulation (state vector and its time derivative)
 * @param [in,out] vecSensY Sensitivity subsystem state vectors
 * @param [in,out] vecSensYdot Time derivative state vectors of the sensitivity subsystems to be initialized
 * @param [in] adRes Pointer to residual vector of AD datatypes with parameter sensitivities
 * @todo Decrease amount of allocated memory by partially using temporary vectors (state and Schur complement)
 */
void ColumnModel2D::leanConsistentInitialSensitivity(const SimulationTime& simTime, const ConstSimulationState& simState,
	std::vector<double*>& vecSensY, std::vector<double*>& vecSensYdot, active const* const adRes, util::ThreadLocalStorage& threadLocalMem)
{
	BENCH_SCOPE(_timerConsistentInit);

	Indexer idxr(_disc);

	// Same as in consistentInitialSensitivity(), except that the bulk block below is treated as
	// identity, which does not hold for the conserved moiety and equilibrium rows
	if (_reaction.conservedMoieties("liquid").hasRapidEquilibrium())
		throw InvalidParameterException("ColumnModel2D lean consistent sensitivity initialization: reactions in rapid equilibrium are not supported yet");

	for (std::size_t param = 0; param < vecSensY.size(); ++param)
	{
		double* const sensY = vecSensY[param];
		double* const sensYdot = vecSensYdot[param];

		// Copy parameter derivative from AD to tempState and negate it
		// We need to use _tempState in order to keep sensYdot unchanged at this point
		for (int i = 0; i < idxr.offsetCp(); ++i)
			_tempState[i] = -adRes[i].getADValue(param);

		// Compute the correct time derivative of the state vector, i.e.
		// assemble, factorize, and solve diagonal blocks of linear system

		// Compute right hand side by adding -dF / dy * s = -J * s to -dF / dp which is already stored in _tempState
		multiplyWithJacobian(simTime, simState, sensY, -1.0, 1.0, _tempState);

		// Copy relevant parts to sensYdot for use as right hand sides
		std::copy(_tempState + idxr.offsetC(), _tempState + idxr.offsetCp(), sensYdot + idxr.offsetC());

		// Handle bulk block
		// Assemble
		double* vals = _globalJacDisc.valuePtr();
		for (int entry = 0; entry < _globalJacDisc.nonZeros(); entry++)
			vals[entry] = 0.0;

		double alpha = 1.0;
		const int gapCell = idxr.strideColRadialNode() - static_cast<int>(_disc.nComp) * idxr.strideColComp();
		linalg::BandedEigenSparseRowIterator jac(_globalJacDisc, 0);

		for (unsigned int point = 0; point < _disc.nBulkPoints; ++point, jac += gapCell) {
			for (unsigned int comp = 0; comp < _disc.nComp; ++comp, ++jac) {
				// dc_b / dt in transport equation
				jac[0] += alpha;
			}
		}

		const int bulkRows = idxr.offsetCp() - idxr.offsetC();
		_linearSolver->analyzePattern(_globalJacDisc, 0, bulkRows);
		_linearSolver->factorize(_globalJacDisc, 0, bulkRows);

		if (_linearSolver->info() != Eigen::Success) {
			LOG(Error) << "factorization failed in sensitivity initialization";
		}

		Eigen::Map<Eigen::VectorXd> ret_vec(sensYdot + idxr.offsetC(), bulkRows);
		_linearSolver->solve(ret_vec.data(), static_cast<int>(ret_vec.size()));

		// Use the factors to solve the linear system 
		if (_linearSolver->info() != Eigen::Success) {
			LOG(Error) << "solve failed in sensitivity initialization";
		}

		// reset linear solver to global Jacobian
		_linearSolver->analyzePattern(_globalJacDisc, 0, static_cast<int>(_globalJacDisc.rows()));
	}
}

}  // namespace model

}  // namespace cadet
