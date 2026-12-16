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

#include "model/parts/TwoDimensionalConvectionDispersionOperatorFV.hpp"
#include "cadet/Exceptions.hpp"

#include "Stencil.hpp"
#include "Weno.hpp"
#include "HighResKoren.hpp"
#include "ParamReaderHelper.hpp"
#include "AdUtils.hpp"
#include "SensParamUtil.hpp"
#include "SimulationTypes.hpp"
#include "linalg/CompressedSparseMatrix.hpp"
#include "model/parts/AxialConvectionDispersionKernelFV.hpp"
#include "model/ParameterDependence.hpp"
#include "ConfigurationHelper.hpp"


#ifdef SUPERLU_FOUND
	#include "linalg/SuperLUSparseMatrix.hpp"
#endif
#ifdef UMFPACK_FOUND
	#include "linalg/UMFPackSparseMatrix.hpp"
#endif

#include "linalg/BandMatrix.hpp"
#include "linalg/Gmres.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <algorithm>

namespace
{

cadet::model::MultiplexMode readAndRegisterMultiplexParam(cadet::IParameterProvider& paramProvider, std::unordered_map<cadet::ParameterId, cadet::active*>& parameters, std::vector<cadet::active>& values, const std::string& name, unsigned int nComp, unsigned int nRad, cadet::UnitOpIdx uoi)
{
	cadet::model::MultiplexMode mode = cadet::model::MultiplexMode::Independent;
	readParameterMatrix(values, paramProvider, name, nComp * nRad, 1);
	unsigned int nSec = 1;
	if (paramProvider.exists(name + "_MULTIPLEX"))
	{
		const int modeConfig = paramProvider.getInt(name + "_MULTIPLEX");
		if (modeConfig == 0)
		{
			mode = cadet::model::MultiplexMode::Independent;
			if (values.size() > 1)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be 1)");
		}
		else if (modeConfig == 1)
		{
			mode = cadet::model::MultiplexMode::Radial;
			if (values.size() != nRad)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nRad) + ")");
		}
		else if (modeConfig == 2)
		{
			mode = cadet::model::MultiplexMode::Component;
			if (values.size() != nComp)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nComp) + ")");
		}
		else if (modeConfig == 3)
		{
			mode = cadet::model::MultiplexMode::ComponentRadial;
			if (values.size() != nComp * nRad)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " inconsistent with " + name + "_MULTIPLEX (should be " + std::to_string(nComp * nRad) + ")");
		}
		else if (modeConfig == 4)
		{
			mode = cadet::model::MultiplexMode::Section;
			nSec = values.size();
		}
		else if (modeConfig == 5)
		{
			mode = cadet::model::MultiplexMode::RadialSection;
			if (values.size() % nRad != 0)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " is not a positive multiple of RADIAL_NCOL (" + std::to_string(nRad) + ")");

			nSec = values.size() / nRad;
		}
		else if (modeConfig == 6)
		{
			mode = cadet::model::MultiplexMode::ComponentSection;
			if (values.size() % nComp != 0)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " is not a positive multiple of NCOMP (" + std::to_string(nComp) + ")");

			nSec = values.size() / nComp;
		}
		else if (modeConfig == 7)
		{
			mode = cadet::model::MultiplexMode::ComponentRadialSection;
			if (values.size() % (nComp * nRad) != 0)
				throw cadet::InvalidParameterException("Number of elements in field " + name + " is not a positive multiple of NCOMP * RADIAL_NCOL (" + std::to_string(nComp * nRad) + ")");

			nSec = values.size() / (nComp * nRad);
		}
	}
	else
	{
		if (values.size() == 1)
			mode = cadet::model::MultiplexMode::Independent;
		else if (values.size() == nComp)
			mode = cadet::model::MultiplexMode::Component;
		else if (values.size() == nRad)
			mode = cadet::model::MultiplexMode::Radial;
		else if (values.size() == nRad * nComp)
			mode = cadet::model::MultiplexMode::ComponentRadial;
		else if (values.size() % nComp == 0)
		{
			mode = cadet::model::MultiplexMode::ComponentSection;
			nSec = values.size() / nComp;
		}
		else if (values.size() % nRad == 0)
		{
			mode = cadet::model::MultiplexMode::RadialSection;
			nSec = values.size() / nRad;
		}
		else if (values.size() % (nRad * nComp) == 0)
		{
			mode = cadet::model::MultiplexMode::ComponentRadialSection;
			nSec = values.size() / (nComp * nRad);
		}
		else
			throw cadet::InvalidParameterException("Could not infer multiplex mode of field " + name + ", set " + name + "_MULTIPLEX or change number of elements");

		// Do not infer cadet::model::MultiplexMode::Section in case of no matches (might hide specification errors)
	}

	const cadet::StringHash nameHash = cadet::hashStringRuntime(name);
	switch (mode)
	{
	case cadet::model::MultiplexMode::Independent: // nSec = 1
	case cadet::model::MultiplexMode::Section:
	{
		std::vector<cadet::active> p(nComp * nRad * nSec);
		for (unsigned int s = 0; s < nSec; ++s)
			std::fill(p.begin() + s * nRad * nComp, p.begin() + (s + 1) * nRad * nComp, values[s]);

		values = std::move(p);

		for (unsigned int s = 0; s < nSec; ++s)
			parameters[cadet::makeParamId(nameHash, uoi, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, (mode == cadet::model::MultiplexMode::Independent) ? cadet::SectionIndep : s)] = &values[s * nRad * nComp];
	}
	break;
	case cadet::model::MultiplexMode::Component: // nSec = 1
	case cadet::model::MultiplexMode::ComponentSection:
	{
		std::vector<cadet::active> p(nComp * nRad * nSec);
		for (unsigned int s = 0; s < nSec; ++s)
		{
			for (unsigned int r = 0; r < nRad; ++r)
				std::copy(values.begin() + s * nComp, values.begin() + (s + 1) * nComp, p.begin() + r * nComp + s * nComp * nRad);
		}

		values = std::move(p);

		for (unsigned int s = 0; s < nSec; ++s)
		{
			for (unsigned int i = 0; i < nComp; ++i)
				parameters[cadet::makeParamId(nameHash, uoi, i, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, (mode == cadet::model::MultiplexMode::Component) ? cadet::SectionIndep : s)] = &values[s * nRad * nComp + i];
		}
	}
	break;
	case cadet::model::MultiplexMode::Radial: // nSec = 1
	case cadet::model::MultiplexMode::RadialSection:
	{
		std::vector<cadet::active> p(nComp * nRad * nSec);
		for (unsigned int idx = 0; idx < nRad * nSec; ++idx)
			std::fill(p.begin() + idx * nComp, p.begin() + (idx + 1) * nComp, values[idx]);

		values = std::move(p);

		for (unsigned int s = 0; s < nSec; ++s)
		{
			for (unsigned int r = 0; r < nRad; ++r)
				parameters[cadet::makeParamId(nameHash, uoi, cadet::CompIndep, r, cadet::BoundStateIndep, cadet::ReactionIndep, (mode == cadet::model::MultiplexMode::Radial) ? cadet::SectionIndep : s)] = &values[s * nRad * nComp + r * nComp];
		}
	}
	break;
	case cadet::model::MultiplexMode::ComponentRadial: // nSec = 1
	case cadet::model::MultiplexMode::ComponentRadialSection:
		cadet::registerParam3DArray(parameters, values, [=](bool multi, unsigned int sec, unsigned int compartment, unsigned int comp) { return cadet::makeParamId(nameHash, uoi, comp, compartment, cadet::BoundStateIndep, cadet::ReactionIndep, multi ? sec : cadet::SectionIndep); }, nComp, nRad);
		break;
	case cadet::model::MultiplexMode::Axial:
	case cadet::model::MultiplexMode::AxialRadial:
	case cadet::model::MultiplexMode::Type:
	case cadet::model::MultiplexMode::ComponentType:
	case cadet::model::MultiplexMode::ComponentSectionType:
		cadet_assert(false);
		break;
	}

	return mode;
}

bool multiplexParameterValue(const cadet::ParameterId& pId, cadet::StringHash nameHash, cadet::model::MultiplexMode mode, std::vector<cadet::active>& data, unsigned int nComp, unsigned int nRad, double value, std::unordered_set<cadet::active*> const* sensParams)
{
	if (pId.name != nameHash)
		return false;

	switch (mode)
	{
		case cadet::model::MultiplexMode::Independent:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[0]))
					return false;

				for (std::size_t i = 0; i < data.size(); ++i)
					data[i].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::Section:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.section * nComp * nRad]))
					return false;

				for (unsigned int i = 0; i < nComp * nRad; ++i)
					data[i + pId.section * nComp * nRad].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::Component:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.component]))
					return false;

				for (unsigned int i = 0; i < nRad; ++i)
					data[i * nComp + pId.component].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::ComponentSection:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.component + pId.section * nComp * nRad]))
					return false;

				for (unsigned int i = 0; i < nRad; ++i)
					data[i * nComp + pId.component + pId.section * nComp * nRad].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::Radial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.particleType * nComp]))
					return false;

				for (unsigned int i = 0; i < nComp; ++i)
					data[i + pId.particleType * nComp].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::RadialSection:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.particleType * nComp + pId.section * nComp * nRad]))
					return false;

				for (unsigned int i = 0; i < nComp; ++i)
					data[i + pId.particleType * nComp + pId.section * nComp * nRad].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::ComponentRadial:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.component + pId.particleType * nComp]))
					return false;

				data[pId.component + pId.particleType * nComp].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::ComponentRadialSection:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				if (sensParams && !cadet::contains(*sensParams, &data[pId.component + pId.particleType * nComp + pId.section * nComp * nRad]))
					return false;

				data[pId.component + pId.particleType * nComp + pId.section * nComp * nRad].setValue(value);

				return true;
			}
		case cadet::model::MultiplexMode::Axial:
		case cadet::model::MultiplexMode::AxialRadial:
		case cadet::model::MultiplexMode::Type:
		case cadet::model::MultiplexMode::ComponentType:
		case cadet::model::MultiplexMode::ComponentSectionType:
			cadet_assert(false);
			break;
	}

	return false;
}

bool multiplexParameterAD(const cadet::ParameterId& pId, cadet::StringHash nameHash, cadet::model::MultiplexMode mode, std::vector<cadet::active>& data, unsigned int nComp, unsigned int nRad, unsigned int adDirection, double adValue, std::unordered_set<cadet::active*>& sensParams)
{
	if (pId.name != nameHash)
		return false;

	switch (mode)
	{
		case cadet::model::MultiplexMode::Independent:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				sensParams.insert(&data[0]);

				for (std::size_t i = 0; i < data.size(); ++i)
					data[i].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::Section:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.section * nComp * nRad]);

				for (unsigned int i = 0; i < nComp * nRad; ++i)
					data[i + pId.section * nComp * nRad].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::Component:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.component]);

				for (unsigned int i = 0; i < nRad; ++i)
					data[i * nComp + pId.component].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::ComponentSection:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType != cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.component + pId.section * nComp * nRad]);

				for (unsigned int i = 0; i < nRad; ++i)
					data[i * nComp + pId.component + pId.section * nComp * nRad].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::Radial:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.particleType * nComp]);

				for (unsigned int i = 0; i < nComp; ++i)
					data[i + pId.particleType * nComp].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::RadialSection:
			{
				if ((pId.component != cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.particleType * nComp + pId.section * nComp * nRad]);

				for (unsigned int i = 0; i < nComp; ++i)
					data[i + pId.particleType * nComp + pId.section * nComp * nRad].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::ComponentRadial:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section != cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.component + pId.particleType * nComp]);

				data[pId.component + pId.particleType * nComp].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::ComponentRadialSection:
			{
				if ((pId.component == cadet::CompIndep) || (pId.particleType == cadet::ParTypeIndep) || (pId.boundState != cadet::BoundStateIndep)
					|| (pId.reaction != cadet::ReactionIndep) || (pId.section == cadet::SectionIndep))
					return false;

				sensParams.insert(&data[pId.component + pId.particleType * nComp + pId.section * nComp * nRad]);

				data[pId.component + pId.particleType * nComp + pId.section * nComp * nRad].setADValue(adDirection, adValue);

				return true;
			}
		case cadet::model::MultiplexMode::Axial:
		case cadet::model::MultiplexMode::AxialRadial:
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

namespace parts
{

class TwoDimensionalConvectionDispersionOperatorFV::LinearSolver
{
public:

	virtual ~LinearSolver() CADET_NOEXCEPT { }

	virtual bool initialize(IParameterProvider& paramProvider, unsigned int nComp, unsigned int nCol, unsigned int nRad, unsigned int lowerBw, unsigned int upperBw) = 0;
	virtual void setSparsityPattern(const cadet::linalg::SparsityPattern& pattern) = 0;
	virtual void assembleDiscretizedJacobian(double alpha) = 0;
	virtual bool factorize() = 0;
	virtual bool solveDiscretizedJacobian(double* rhs, double const* weight, double const* init, double outerTol) const = 0;
};

int schurComplementMultiplier2DCDO(void* userData, double const* x, double* z);

class TwoDimensionalConvectionDispersionOperatorFV::GmresSolver : public TwoDimensionalConvectionDispersionOperatorFV::LinearSolver
{
public:

	GmresSolver(linalg::CompressedSparseMatrix const* jacC) : _jacC(jacC) { }
	virtual ~GmresSolver() CADET_NOEXCEPT { }

	virtual bool initialize(IParameterProvider& paramProvider, unsigned int nComp, unsigned int nCol, unsigned int nRad, unsigned int lowerBw, unsigned int upperBw)
	{
		_gmres.initialize(nCol * nComp * nRad, 0, linalg::toOrthogonalization(1), 0);
		_gmres.matrixVectorMultiplier(&schurComplementMultiplier2DCDO, this);
		_cache.resize(nCol * nComp * nRad, 0.0);

		return true;
	}

	virtual void setSparsityPattern(const linalg::SparsityPattern& pattern) { }

	virtual void assembleDiscretizedJacobian(double alpha)
	{
		_alpha = alpha;
	}

	virtual bool factorize() { return true; }

	virtual bool solveDiscretizedJacobian(double* rhs, double const* weight, double const* init, double outerTol) const 
	{
		if (init)
			std::copy(init, init + _cache.size(), _cache.begin());

		const int gmresResult = _gmres.solve(0.05 * outerTol * std::sqrt(_jacC->rows()), weight, rhs, _cache.data());
		std::copy(_cache.begin(), _cache.end(), rhs);

		return gmresResult == 0;
	}

protected:
	linalg::CompressedSparseMatrix const* const _jacC;
	double _alpha;
	mutable linalg::Gmres _gmres; //!< GMRES algorithm for the Schur-complement in linearSolve()
	mutable std::vector<double> _cache; //!< GMRES cache for result

	int schurComplementMatrixVector(double const* x, double* z) const
	{
		std::fill(z, z + _jacC->rows(), _alpha);
		_jacC->multiplyVector(x, 1.0, 1.0, z);
		return 0;
	}

	// Wrapper for calling the corresponding function in this class
	friend int schurComplementMultiplier2DCDO(void* userData, double const* x, double* z);
};

int schurComplementMultiplier2DCDO(void* userData, double const* x, double* z)
{
	TwoDimensionalConvectionDispersionOperatorFV::GmresSolver* const cdo = static_cast<TwoDimensionalConvectionDispersionOperatorFV::GmresSolver*>(userData);
	return cdo->schurComplementMatrixVector(x, z);
}

#if defined(UMFPACK_FOUND) || defined(SUPERLU_FOUND) 

	template <typename sparse_t>
	class TwoDimensionalConvectionDispersionOperatorFV::SparseDirectSolver : public TwoDimensionalConvectionDispersionOperatorFV::LinearSolver
	{
	public:

		SparseDirectSolver(linalg::CompressedSparseMatrix const* jacC) : _jacC(jacC) { }
		virtual ~SparseDirectSolver() CADET_NOEXCEPT { }

		virtual bool initialize(IParameterProvider& paramProvider, unsigned int nComp, unsigned int nCol, unsigned int nRad, unsigned int lowerBw, unsigned int upperBw)
		{
			return true;
		}

		virtual void setSparsityPattern(const linalg::SparsityPattern& pattern)
		{
			_jacCdisc.assignPattern(pattern);
			_jacCdisc.prepare();
		}

		virtual void assembleDiscretizedJacobian(double alpha)
		{
			// Copy normal matrix over to factorizable matrix
			_jacCdisc.copyFromSamePattern(*_jacC);

			for (int i = 0; i < _jacC->rows(); ++i)
				_jacCdisc.centered(i, 0) += alpha;
		}

		virtual bool factorize()
		{
			return _jacCdisc.factorize();
		}

		virtual bool solveDiscretizedJacobian(double* rhs, double const* weight, double const* init, double outerTol) const 
		{
			return _jacCdisc.solve(rhs);
		}

	protected:
		linalg::CompressedSparseMatrix const* const _jacC;
		sparse_t _jacCdisc;
	};

#endif

class TwoDimensionalConvectionDispersionOperatorFV::DenseDirectSolver : public TwoDimensionalConvectionDispersionOperatorFV::LinearSolver
{
public:

	DenseDirectSolver(linalg::CompressedSparseMatrix const* jacC) : _jacC(jacC) { }
	virtual ~DenseDirectSolver() CADET_NOEXCEPT { }

	virtual bool initialize(IParameterProvider& paramProvider, unsigned int nComp, unsigned int nCol, unsigned int nRad, unsigned int lowerBw, unsigned int upperBw)
	{
		// Note that we have to increase the lower bandwidth by 1 because the reconstruction stencil is applied to the
		// right cell face (lower + 1 + upper) and to the left cell face (shift the stencil by -1 because influx of cell i
		// is outflux of cell i-1)
		// We also have to make sure that there's at least one sub and super diagonal for the dispersion term
		const unsigned int lb = std::max(lowerBw + 1u, 1u) * nComp * nRad;

		// We have to make sure that there's at least one sub and super diagonal for the dispersion term
		const unsigned int ub = std::max(upperBw, 1u) * nComp * nRad;

		// When flow direction is changed, the bandwidths of the Jacobian swap.
		// Hence, we have to reserve memory such that the swapped Jacobian can fit into the matrix.
		const unsigned int mb = std::max(lb, ub);

		// Allocate matrices such that bandwidths can be switched (backwards flow support)
		_jacCdisc.resize(nCol * nComp * nRad, mb, mb);
		return true;
	}

	virtual void setSparsityPattern(const linalg::SparsityPattern& pattern) { }

	virtual void assembleDiscretizedJacobian(double alpha)
	{
		// Copy normal matrix over to factorizable matrix
		_jacCdisc.setAll(0.0);

		linalg::FactorizableBandMatrix::RowIterator jac = _jacCdisc.row(0);
		for (int i = 0; i < _jacC->rows(); ++i, ++jac)
		{
			linalg::sparse_int_t const* const colIdx = _jacC->columnIndicesOfRow(i);
			double const* const vals = _jacC->valuesOfRow(i);
			const int nnz = _jacC->numNonZerosInRow(i);

			// Copy row from sparse matrix to banded matrix
			for (int c = 0; c < nnz; ++c)
			{
				const linalg::sparse_int_t diag = colIdx[c] - i;
				jac[diag] = vals[c];
			}

			// Add time derivative			
			jac[0] += alpha;
		}
	}

	virtual bool factorize()
	{
		return _jacCdisc.factorize();
	}

	virtual bool solveDiscretizedJacobian(double* rhs, double const* weight, double const* init, double outerTol) const 
	{
		return _jacCdisc.solve(rhs);
	}

protected:
	linalg::CompressedSparseMatrix const* const _jacC;
	linalg::FactorizableBandMatrix _jacCdisc;
};


/**
 * @brief Creates a TwoDimensionalConvectionDispersionOperatorFV
 */
TwoDimensionalConvectionDispersionOperatorFV::TwoDimensionalConvectionDispersionOperatorFV() : _gridEquidistant(true), _colPorosities(0), _dir(0), _stencilMemory(0),
	_reconstrDerivatives(nullptr), _weno(nullptr), _koren(nullptr), _linearSolver(nullptr), _dispersionDep(nullptr)
{
}

TwoDimensionalConvectionDispersionOperatorFV::~TwoDimensionalConvectionDispersionOperatorFV() CADET_NOEXCEPT
{
	delete[] _reconstrDerivatives;
	delete _weno;
	delete _koren;
	delete _linearSolver;
	delete _dispersionDep;
}

/**
 * @brief Reads parameters and allocates memory
 * @details Has to be called once before the operator is used.
 * @param [in] paramProvider Parameter provider for reading parameters
 * @param [in] nComp Number of components
 * @param [in] nCol Number of axial cells
 * @param [in] dynamicReactions Determines whether the sparsity pattern accounts for dynamic reactions
 * @return @c true if configuration went fine, @c false otherwise
 */
bool TwoDimensionalConvectionDispersionOperatorFV::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, unsigned int nComp, unsigned int nCol, unsigned int nRad, bool dynamicReactions)
{
	_nComp = nComp;
	_nCol = nCol;
	_nRad = nRad;
	_hasDynamicReactions = dynamicReactions;
	_colLength = paramProvider.getDouble("BED_LENGTH");

	// TODO: Add support for parameter dependent dispersion
	_dispersionDep = helper.createParameterParameterDependence("CONSTANT_ONE");

	paramProvider.pushScope("discretization");

	const std::string recType = paramProvider.exists("RECONSTRUCTION") ? paramProvider.getString("RECONSTRUCTION") : "WENO";

	// The cross section area of a cylinder is constant, so cells of equal volume are cells of
	// equal extent and EQUIVOLUME asks for the equidistant grid
	if (readGridType(paramProvider, "AXIAL_", "for the column bulk") == GridType::UserDefined)
	{
		const std::vector<double> faces = readGridFaces(paramProvider, "AXIAL_", _nCol + 1, "for the column bulk");

		if (faces.size() < 5)
			throw InvalidParameterException("Field AXIAL_GRID_FACES must have at least 5 entries, which is what the WENO35 reconstruction needs at the first and last cell");

		// The faces say how the column is divided; the bed length says how far it reaches
		_axialEdges.resize(_nCol + 1);
		for (unsigned int i = 0; i <= _nCol; ++i)
			_axialEdges[i] = faces[i] * _colLength;

		// Check if grid is equidistant
		const double firstWidth = static_cast<double>(_axialEdges[1] - _axialEdges[0]);
		const double widthTol = 1e-10 * std::max(1.0, std::abs(firstWidth));
		_gridEquidistant = true;

		double prevWidth = firstWidth;
		double dxMax = prevWidth;
		double dxMin = prevWidth;
		double rMax = 0.0;

		for (unsigned int i = 1; i < _nCol; ++i)
		{
			const double curWidth = static_cast<double>(_axialEdges[i + 1] - _axialEdges[i]);

			dxMin = std::min(dxMin, curWidth);
			dxMax = std::max(dxMax, curWidth);

			if (std::abs(curWidth - firstWidth) > widthTol)
				_gridEquidistant = false;

			const double r = std::max(curWidth / prevWidth, prevWidth / curWidth);
			rMax = std::max(rMax, r);

			prevWidth = curWidth;
		}

		if (rMax > 3.0)
		{
			LOG(Warning) << "AXIAL_GRID_FACES contains strongly stretched neighboring cells (max ratio = "
				<< rMax << "). Reconstruction on highly stretched grids may lose accuracy or stability.";
		}

		const double sizeRatio = dxMax / dxMin;
		if (sizeRatio > 1e6)
		{
			LOG(Warning) << "AXIAL_GRID_FACES contains cells spanning a very large size range (max/min ratio = "
				<< sizeRatio << "). This may lead to stiff ODE systems and slow or unstable time integration.";
		}
	}
	else
	{
		_gridEquidistant = true;
		const double h = static_cast<double>(_colLength) / static_cast<double>(_nCol);
		_axialEdges.resize(_nCol + 1);
		for (int i = 0; i <= _nCol; ++i)
			_axialEdges[i] = i * h;
	}

	if (recType == "WENO")
	{
		paramProvider.pushScope("weno");

		_weno = new Weno();
		_weno->order(paramProvider.getInt("WENO_ORDER"));
		_weno->boundaryTreatment(paramProvider.getInt("BOUNDARY_MODEL"));
		_weno->epsilon(paramProvider.getDouble("WENO_EPS"));

		paramProvider.popScope();

		_reconstrDerivatives = new double[Weno::maxStencilSize()];
		_stencilMemory.resize(sizeof(active) * Weno::maxStencilSize());
	}
	else if (recType == "KOREN")
	{
		paramProvider.pushScope("koren");

		_koren = new HighResolutionKoren();
		_koren->epsilon(paramProvider.getDouble("KOREN_EPS"));

		paramProvider.popScope();

		_reconstrDerivatives = new double[HighResolutionKoren::maxStencilSize()];
		_stencilMemory.resize(sizeof(active) * HighResolutionKoren::maxStencilSize());
	}
	else
	{
		throw InvalidParameterException("Unknown reconstruction type " + recType + " in field RECONSTRUCTION");
	}

	// Read solver settings
	if (paramProvider.exists("LINEAR_SOLVER_BULK"))
	{
		const std::string sol = paramProvider.getString("LINEAR_SOLVER_BULK");
		if (sol == "DENSE")
			_linearSolver = new DenseDirectSolver(&_jacC);
		else if (sol == "GMRES")
			_linearSolver = new GmresSolver(&_jacC);
#ifdef UMFPACK_FOUND
		else if (sol == "UMFPACK")
			_linearSolver = new SparseDirectSolver<linalg::UMFPackSparseMatrix>(&_jacC);
#endif
#ifdef SUPERLU_FOUND
		else if (sol == "SUPERLU")
			_linearSolver = new SparseDirectSolver<linalg::SuperLUSparseMatrix>(&_jacC);
#endif
		else
			throw InvalidParameterException("Unknown linear solver " + sol + " in field LINEAR_SOLVER_BULK");
	}

	// Default to sparse solver if available (preferably UMFPACK), fall back to dense
	if (!_linearSolver)
	{
#if defined(UMFPACK_FOUND)
		_linearSolver = new SparseDirectSolver<linalg::UMFPackSparseMatrix>(&_jacC);
#elif defined(SUPERLU_FOUND)
		_linearSolver = new SparseDirectSolver<linalg::SuperLUSparseMatrix>(&_jacC);
#else		
		_linearSolver = new DenseDirectSolver(&_jacC);
#endif
//		LOG(Info) << "Default to dense banded linear solver due to invalid or missing LINEAR_SOLVER_BULK setting";
	}

	paramProvider.popScope();

	_radialEdges.resize(nRad + 1);
	_radialCenters.resize(nRad);
//	_radialCentroids.resize(nRad);
	_crossSections.resize(nRad);
	_curVelocity.resize(nRad);

	setSparsityPattern();

	const unsigned int lowerBw = _weno ? _weno->lowerBandwidth() : _koren->lowerBandwidth();
	const unsigned int upperBw = _weno ? _weno->upperBandwidth() : _koren->upperBandwidth();
	return _linearSolver->initialize(paramProvider, nComp, nCol, nRad, lowerBw, upperBw);
}

/**
 * @brief Reads model parameters
 * @details Only reads parameters that do not affect model structure (e.g., discretization).
 * @param [in] unitOpIdx Unit operation id of the owning unit operation model
 * @param [in] paramProvider Parameter provider for reading parameters
 * @param [out] parameters Map in which local parameters are inserted
 * @return @c true if configuration went fine, @c false otherwise
 */
bool TwoDimensionalConvectionDispersionOperatorFV::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters)
{
	// Read geometry parameters. The column is described by its cross section area, as every other
	// column unit is. The radius is what the radial discretization is laid out on, so it is
	// derived here once: A = pi r^2.
	const double crossSection = paramProvider.getDouble("CROSS_SECTION_AREA");
	if (!(crossSection > 0.0))
		throw InvalidParameterException("Field CROSS_SECTION_AREA has to be positive, but is " + std::to_string(crossSection));

	const double pi = 3.1415926535897932384626434;
	_colRadius = std::sqrt(crossSection / pi);

	// A column without particles has nothing for the bulk liquid to flow around, so its porosity
	// is one. Stating it is optional there, but stating anything else contradicts NPARTYPE.
	const bool withoutParticles = !paramProvider.exists("NPARTYPE") || (paramProvider.getInt("NPARTYPE") == 0);

	if (withoutParticles && !paramProvider.exists("COL_POROSITY"))
		_colPorosities = std::vector<active>(1, active(1.0));
	else
		readScalarParameterOrArray(_colPorosities, paramProvider, "COL_POROSITY", 1);

	if ((_colPorosities.size() != 1) && (_colPorosities.size() != _nRad))
		throw InvalidParameterException("Number of elements in field COL_POROSITY is neither 1 nor RADIAL_NCOL (" + std::to_string(_nRad) + ")");

	for (std::size_t i = 0; i < _colPorosities.size(); ++i)
	{
		const double eps = static_cast<double>(_colPorosities[i]);
		if (!(eps > 0.0) || (eps > 1.0))
			throw InvalidParameterException("Field COL_POROSITY must be in (0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(eps));

		if (withoutParticles && (eps != 1.0))
			throw InvalidParameterException("Field COL_POROSITY must be 1.0 for a column without particles (NPARTYPE = 0), but entry " + std::to_string(i) + " is " + std::to_string(eps));
	}

	// TOTAL_POROSITY says the same of a column whose particles are lumped into the bulk liquid.
	// This unit does not read it, but a value that contradicts NPARTYPE = 0 is a statement all
	// the same, and one the user means, so it is refused rather than ignored
	if (withoutParticles)
		rejectPorosityWithoutParticles(paramProvider, "TOTAL_POROSITY");

	_singlePorosity = (_colPorosities.size() == 1);
	if (_singlePorosity)
		_colPorosities = std::vector<active>(_nRad, _colPorosities[0]);

	// Both directions of the bulk state their grid the same way, with the direction as a prefix.
	// The axial one is laid out in configureModelDiscretization, where the cell faces belong.
	paramProvider.pushScope("discretization");

	switch (readGridType(paramProvider, "RADIAL_", "for the column bulk"))
	{
		case GridType::Equivolume:
			_radialDiscretizationMode = RadialDiscretizationMode::Equivolume;
			break;
		case GridType::UserDefined:
		{
			_radialDiscretizationMode = RadialDiscretizationMode::UserDefined;

			// The faces say how the radius is divided; 0 is the center and 1 the column radius
			const std::vector<double> faces = readGridFaces(paramProvider, "RADIAL_", _nRad + 1, "for the column bulk");

			_radialEdges.resize(_nRad + 1);
			for (unsigned int i = 0; i < _nRad + 1; ++i)
				_radialEdges[i] = faces[i] * _colRadius;

			registerParam1DArray(parameters, _radialEdges, [=](bool multi, unsigned int i) { return makeParamId(hashString("RADIAL_GRID_FACES"), unitOpIdx, CompIndep, i, BoundStateIndep, ReactionIndep, SectionIndep); });
			break;
		}
		case GridType::Equidistant:
			_radialDiscretizationMode = RadialDiscretizationMode::Equidistant;
			break;
	}

	paramProvider.popScope();

	updateRadialDisc();

	// Read section dependent parameters (transport)

	// The interstitial velocity follows from the volumetric flow rate the network delivers and the
	// flow through area of the radial zone, see setFlowRates(). What does not follow from a flow
	// rate, which is a magnitude, is the direction, which FLOW_DIRECTION states: one value for the
	// whole unit, one per radial zone, or one per radial zone and section.
	_flowDirection = readFlowDirection(paramProvider, unitOpIdx);

	if ((_flowDirection.size() != 1) && (_flowDirection.size() % _nRad != 0))
		throw InvalidParameterException("Number of elements in field FLOW_DIRECTION is neither 1 nor a positive multiple of RADIAL_NCOL (" + std::to_string(_nRad) + ")");

	if (_flowDirection.size() == 1)
		_flowDirection = std::vector<double>(_nRad, _flowDirection[0]);

	_dir = std::vector<int>(_nRad, 1);
	for (unsigned int i = 0; i < _nRad; ++i)
		_dir[i] = (_flowDirection[i] > 0.0) ? 1 : -1;

	// The reader expands the values over all axes, so the given lengths are kept for the mode check
	_axialDispersionGivenLength = paramProvider.numElements("COL_DISPERSION_AXIAL");
	_radialDispersionGivenLength = paramProvider.numElements("COL_DISPERSION_RADIAL");
	_axialDispersionMultiplexGiven = paramProvider.exists("COL_DISPERSION_AXIAL_MULTIPLEX");
	_radialDispersionMultiplexGiven = paramProvider.exists("COL_DISPERSION_RADIAL_MULTIPLEX");

	_axialDispersionMode = readAndRegisterMultiplexParam(paramProvider, parameters, _axialDispersion, "COL_DISPERSION_AXIAL", _nComp, _nRad, unitOpIdx);
	_radialDispersionMode = readAndRegisterMultiplexParam(paramProvider, parameters, _radialDispersion, "COL_DISPERSION_RADIAL", _nComp, _nRad, unitOpIdx);

	// A negative dispersion coefficient turns the diffusion term into a backward heat equation,
	// which is ill-posed, so it is rejected rather than integrated
	for (std::size_t i = 0; i < _axialDispersion.size(); ++i)
	{
		if (static_cast<double>(_axialDispersion[i]) < 0.0)
			throw InvalidParameterException("Field COL_DISPERSION_AXIAL has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(static_cast<double>(_axialDispersion[i])));
	}
	for (std::size_t i = 0; i < _radialDispersion.size(); ++i)
	{
		if (static_cast<double>(_radialDispersion[i]) < 0.0)
			throw InvalidParameterException("Field COL_DISPERSION_RADIAL has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(static_cast<double>(_radialDispersion[i])));
	}

	// Add parameters to map
	parameters[makeParamId(hashString("BED_LENGTH"), unitOpIdx, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep)] = &_colLength;
	registerParam1DArray(parameters, _colPorosities, [=](bool multi, unsigned int i) { return makeParamId(hashString("COL_POROSITY"), unitOpIdx, CompIndep, multi ? i : ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep); });

	return true;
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
void TwoDimensionalConvectionDispersionOperatorFV::checkSectionDependentParameters(unsigned int nSections, UnitOpIdx unitOpIdx) const
{
	checkSectionDependentField("COL_DISPERSION_AXIAL", _axialDispersion.size(), _nRad * _nComp, nSections);
	checkSectionDependentField("COL_DISPERSION_RADIAL", _radialDispersion.size(), _nRad * _nComp, nSections);
	checkAmbiguousMultiplexField("COL_DISPERSION_AXIAL", _axialDispersionGivenLength, _axialDispersionMultiplexGiven,
		{{"component", _nComp}, {"radial zone", _nRad}, {"section", nSections}});
	checkAmbiguousMultiplexField("COL_DISPERSION_RADIAL", _radialDispersionGivenLength, _radialDispersionMultiplexGiven,
		{{"component", _nComp}, {"radial zone", _nRad}, {"section", nSections}});
	validateFlowDirectionSections(_flowDirection, _nRad, nSections, unitOpIdx);
}

bool TwoDimensionalConvectionDispersionOperatorFV::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx)
{
	bool hasChanged = false;

	{
		// _curVelocity has already been set to the network flow rate in setFlowRates(), which is a
		// magnitude; the direction of the flow is given by FLOW_DIRECTION
		double const* const dirNew = sectionFlowDirection(_flowDirection, _nRad, secIdx);

		for (unsigned int i = 0; i < _nRad; ++i)
		{
			const int newDir = (dirNew[i] > 0.0) ? 1 : -1;
			if (_dir[i] * newDir < 0)
			{
				hasChanged = true;
				_curVelocity[i] *= -1;
			}
			_dir[i] = newDir;
		}
	}

	// Change the sparsity pattern if necessary
	if ((secIdx == 0) || hasChanged)
		setSparsityPattern();

	return hasChanged || (secIdx == 0);
}

/**
 * @brief Sets the flow rates for the current time section
 * @details The flow rates may change due to valve switches.
 * @param [in] compartment Index of the compartment
 * @param [in] in Total volumetric inlet flow rate
 * @param [in] out Total volumetric outlet flow rate
 */
void TwoDimensionalConvectionDispersionOperatorFV::setFlowRates(int compartment, const active& in, const active& out) CADET_NOEXCEPT
{
	_curVelocity[compartment] = _dir[compartment] * in / (_crossSections[compartment] * _colPorosities[compartment]);
}

void TwoDimensionalConvectionDispersionOperatorFV::setFlowRates(active const* in, active const* out) CADET_NOEXCEPT
{
	// As in the single compartment overload above, the flow direction of the current time section
	// has to be applied here: dynamic flow rates call this within a time section, after
	// notifyDiscontinuousSectionTransition() has set _dir.
	for (unsigned int compartment = 0; compartment < _nRad; ++compartment)
		_curVelocity[compartment] = _dir[compartment] * in[compartment] / (_crossSections[compartment] * _colPorosities[compartment]);
}

double TwoDimensionalConvectionDispersionOperatorFV::inletFactor(unsigned int idxSec, int idxRad) const CADET_NOEXCEPT
{
	const double h = static_cast<double>(_colLength) / static_cast<double>(_nCol);
	return -std::abs(static_cast<double>(_curVelocity[idxRad])) / h;
}

const active& TwoDimensionalConvectionDispersionOperatorFV::axialDispersion(unsigned int idxSec, int idxRad, int idxComp) const CADET_NOEXCEPT
{
	return *(getSectionDependentSlice(_axialDispersion, _nRad * _nComp, idxSec) + idxRad * _nComp + idxComp);
}

const active& TwoDimensionalConvectionDispersionOperatorFV::radialDispersion(unsigned int idxSec, int idxRad, int idxComp) const CADET_NOEXCEPT
{
	return *(getSectionDependentSlice(_radialDispersion, _nRad * _nComp, idxSec) + idxRad * _nComp + idxComp);
}

/**
 * @brief Computes the residual of the transport equations
 * @param [in] t Current time point
 * @param [in] secIdx Index of the current section
 * @param [in] y Pointer to unit operation's state vector
 * @param [in] yDot Pointer to unit operation's time derivative state vector
 * @param [out] res Pointer to unit operation's residual vector
 * @param [in] wantJac Determines whether the Jacobian is computed or not
 * @return @c 0 on success, @c -1 on non-recoverable error, and @c +1 on recoverable error
 */
int TwoDimensionalConvectionDispersionOperatorFV::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, double* res, bool wantJac, WithoutParamSensitivity)
{
	if (wantJac)
		return residualImpl<double, double, double, true>(model, t, secIdx, y, yDot, res);
	else
		return residualImpl<double, double, double, false>(model, t, secIdx, y, yDot, res);
}

int TwoDimensionalConvectionDispersionOperatorFV::residual(const IModel& model, double t, unsigned int secIdx, active const* y, double const* yDot, active* res, bool wantJac, WithoutParamSensitivity)
{
	if (wantJac)
		return residualImpl<active, active, double, true>(model, t, secIdx, y, yDot, res);
	else
		return residualImpl<active, active, double, false>(model, t, secIdx, y, yDot, res);
}

int TwoDimensionalConvectionDispersionOperatorFV::residual(const IModel& model, double t, unsigned int secIdx, double const* y, double const* yDot, active* res, bool wantJac, WithParamSensitivity)
{
	if (wantJac)
		return residualImpl<double, active, active, true>(model, t, secIdx, y, yDot, res);
	else
		return residualImpl<double, active, active, false>(model, t, secIdx, y, yDot, res);
}

int TwoDimensionalConvectionDispersionOperatorFV::residual(const IModel& model, double t, unsigned int secIdx, active const* y, double const* yDot, active* res, bool wantJac, WithParamSensitivity)
{
	if (wantJac)
		return residualImpl<active, active, active, true>(model, t, secIdx, y, yDot, res);
	else
		return residualImpl<active, active, active, false>(model, t, secIdx, y, yDot, res);
}

template <typename StateType, typename ResidualType, typename ParamType, bool wantJac>
int TwoDimensionalConvectionDispersionOperatorFV::residualImpl(const IModel& model, double t, unsigned int secIdx, StateType const* y, double const* yDot, ResidualType* res)
{
	if (wantJac)
	{
		// Reset Jacobian
		_jacC.setAll(0.0);
	}

	// Handle convection, axial dispersion
	const ParamType h = static_cast<ParamType>(_colLength) / static_cast<double>(_nCol);
	for (unsigned int i = 0; i < _nRad; ++i)
	{
		active const* const d_c = getSectionDependentSlice(_axialDispersion, _nRad * _nComp, secIdx) + i * _nComp;
		const std::vector<active>* const cellFacesPtr = _axialEdges.empty() ? nullptr : &_axialEdges;

		if (_weno)
		{
			convdisp::AxialFlowParameters<ParamType, Weno> fp{
				static_cast<ParamType>(_curVelocity[i]),
				d_c,
				h,
				_reconstrDerivatives,
				_weno,
				&_stencilMemory,
				static_cast<int>(_nComp * _nRad),  // Stride between two cells
				_nComp,
				_nCol,
				_nComp * i,                        // Offset to the first component of the inlet DOFs in the local state vector
				_nComp * (_nRad + i),              // Offset to the first component of the first bulk cell in the local state vector
				_dispersionDep,
				_gridEquidistant,
				cellFacesPtr
			};

			if (wantJac)
				convdisp::residualKernelAxial<StateType, ResidualType, ParamType, Weno, linalg::BandedSparseRowIterator, true>(SimulationTime{t, secIdx}, y, yDot, res, _jacC.row(i * _nComp), fp);
			else
				convdisp::residualKernelAxial<StateType, ResidualType, ParamType, Weno, linalg::BandedSparseRowIterator, false>(SimulationTime{t, secIdx}, y, yDot, res, _jacC.row(i * _nComp), fp);
		}
		else if (_koren)
		{
			convdisp::AxialFlowParameters<ParamType, HighResolutionKoren> fp{
				static_cast<ParamType>(_curVelocity[i]),
				d_c,
				h,
				_reconstrDerivatives,
				_koren,
				&_stencilMemory,
				static_cast<int>(_nComp * _nRad),  // Stride between two cells
				_nComp,
				_nCol,
				_nComp * i,                        // Offset to the first component of the inlet DOFs in the local state vector
				_nComp * (_nRad + i),              // Offset to the first component of the first bulk cell in the local state vector
				_dispersionDep,
				_gridEquidistant,
				cellFacesPtr
			};

			if (wantJac)
				convdisp::residualKernelAxial<StateType, ResidualType, ParamType, HighResolutionKoren, linalg::BandedSparseRowIterator, true>(SimulationTime{t, secIdx}, y, yDot, res, _jacC.row(i * _nComp), fp);
			else
				convdisp::residualKernelAxial<StateType, ResidualType, ParamType, HighResolutionKoren, linalg::BandedSparseRowIterator, false>(SimulationTime{t, secIdx}, y, yDot, res, _jacC.row(i * _nComp), fp);
		}
	}

	// Handle radial dispersion
	if (cadet_unlikely(_nRad <= 1))
		return 0;

	active const* const d_rho = getSectionDependentSlice(_radialDispersion, _nRad * _nComp, secIdx);
	const unsigned int offsetC = _nRad * _nComp;
	for (unsigned int col = 0; col < _nCol; ++col)
	{
		const unsigned int offsetColBlock = col * _nRad * _nComp;
		ResidualType* const resColBlock = res + offsetC + offsetColBlock;
		StateType const* const yColBlock = y + offsetC + offsetColBlock;

		for (unsigned int rad = 0; rad < _nRad; ++rad)
		{
			const unsigned int offsetToRadBlock = rad * _nComp;
			const unsigned int offsetColRadBlock = offsetColBlock + offsetToRadBlock;
			ResidualType* const resColRadBlock = resColBlock + offsetToRadBlock;
			StateType const* const yColRadBlock = yColBlock + offsetToRadBlock;

			active const* const localD_rho = d_rho + rad * _nComp;
			const ParamType invEps = 1.0 / static_cast<ParamType>(_colPorosities[rad]);
			const ParamType deltaRho = static_cast<ParamType>(_radialEdges[rad+1]) - static_cast<ParamType>(_radialEdges[rad]);
			const ParamType rho = static_cast<ParamType>(_radialCenters[rad]);
//			const ParamType rhoCentroid = static_cast<ParamType>(_radialCentroids[rad]);

			for (unsigned int comp = 0; comp < _nComp; ++comp)
			{
				const unsigned int offsetCur = offsetColRadBlock + comp;
				ResidualType* const resCur = resColRadBlock + comp;
				StateType const* const yCur = yColRadBlock + comp;
				const ParamType curFluxCoeff = static_cast<ParamType>(_colPorosities[rad]) * static_cast<ParamType>(localD_rho[comp]);

				if (cadet_unlikely(curFluxCoeff <= 0.0))
					continue;

				if (cadet_likely(rad > 0))
				{
					// Flow from inner cell
					const ParamType centerDiffRho = rho - static_cast<ParamType>(_radialCenters[rad-1]);
//					const ParamType centerDiffRho = rhoCentroid - static_cast<ParamType>(_radialCentroids[rad-1]);
					const ParamType innerFluxCoeff = static_cast<ParamType>(_colPorosities[rad-1]) * static_cast<ParamType>(localD_rho[-static_cast<int>(_nComp) + static_cast<int>(comp)]);

					if (cadet_likely(innerFluxCoeff > 0.0))
					{
//						const ParamType fluxCoeff = (centerDiffRho * curFluxCoeff * innerFluxCoeff) / (curFluxCoeff * (static_cast<ParamType>(_radialEdges[rad]) - static_cast<ParamType>(_radialCentroids[rad-1])) + innerFluxCoeff * (rhoCentroid - static_cast<ParamType>(_radialEdges[rad])));
						const ParamType fluxCoeff = (centerDiffRho * curFluxCoeff * innerFluxCoeff) / (curFluxCoeff * (static_cast<ParamType>(_radialEdges[rad]) - static_cast<ParamType>(_radialCenters[rad-1])) + innerFluxCoeff * (rho - static_cast<ParamType>(_radialEdges[rad])));
//						const ParamType fluxCoeff = static_cast<ParamType>(_colPorosities[0]) * static_cast<ParamType>(d_rho[0]);
						const ParamType finalFactor = invEps * (static_cast<ParamType>(_radialEdges[rad]) * fluxCoeff / centerDiffRho) / (rho * deltaRho);

						*resCur += finalFactor * (yCur[0] - yCur[-static_cast<int>(_nComp)]);
						if (wantJac)
						{
							_jacC.centered(offsetCur, 0) += static_cast<double>(finalFactor);
							_jacC.centered(offsetCur, -static_cast<int>(_nComp)) -= static_cast<double>(finalFactor);
						}
					}
				}

				if (cadet_likely(rad < _nRad - 1))
				{
					// Flow from outer cell
					const ParamType centerDiffRho = static_cast<ParamType>(_radialCenters[rad+1]) - rho;
//					const ParamType centerDiffRho = static_cast<ParamType>(_radialCentroids[rad+1]) - rhoCentroid;
					const ParamType outerFluxCoeff = static_cast<ParamType>(_colPorosities[rad+1]) * static_cast<ParamType>(localD_rho[_nComp + comp]);

					if (cadet_likely(outerFluxCoeff > 0.0))
					{
//						const ParamType fluxCoeff = (centerDiffRho * curFluxCoeff * outerFluxCoeff) / (curFluxCoeff * (static_cast<ParamType>(_radialCentroids[rad+1] - static_cast<ParamType>(_radialEdges[rad+1]))) + outerFluxCoeff * (static_cast<ParamType>(_radialEdges[rad+1]) - rhoCentroid));
						const ParamType fluxCoeff = (centerDiffRho * curFluxCoeff * outerFluxCoeff) / (curFluxCoeff * (static_cast<ParamType>(_radialCenters[rad+1] - static_cast<ParamType>(_radialEdges[rad+1]))) + outerFluxCoeff * (static_cast<ParamType>(_radialEdges[rad+1]) - rho));
//						const ParamType fluxCoeff = static_cast<ParamType>(_colPorosities[0]) * static_cast<ParamType>(d_rho[0]);
						const ParamType finalFactor = invEps * (static_cast<ParamType>(_radialEdges[rad+1]) * fluxCoeff / centerDiffRho) / (rho * deltaRho);

						*resCur += finalFactor * (yCur[0] - yCur[_nComp]);
						if (wantJac)
						{
							_jacC.centered(offsetCur, 0) += static_cast<double>(finalFactor);
							_jacC.centered(offsetCur, _nComp) -= static_cast<double>(finalFactor);
						}
					}
				}
			}
		}
	}

	return 0;
}

void TwoDimensionalConvectionDispersionOperatorFV::setSparsityPattern()
{
	// Note that we have to increase the lower non-zeros by 1 because the WENO stencil is applied to the
	// right cell face (lower + 1 + upper) and to the left cell face (shift the stencil by -1 because influx of cell i
	// is outflux of cell i-1)
	// We also have to make sure that there's at least one sub and super diagonal for the dispersion term
	const unsigned int lowerBw = _weno ? _weno->lowerBandwidth() : _koren->lowerBandwidth();
	const unsigned int upperBw = _weno ? _weno->upperBandwidth() : _koren->upperBandwidth();
	const unsigned int lowerNonZeros = std::max(lowerBw + 1u, 1u);
	const unsigned int upperNonZeros = std::max(upperBw, 1u);
	// Total number of non-zeros per row is reconstruction stencil (lowerNonZeros + 1u + upperNonZeros) + radial dispersion (2)
	cadet::linalg::SparsityPattern pattern(_nComp * _nCol * _nRad, lowerNonZeros + 1u + upperNonZeros + 2u);

	// Handle convection, axial dispersion
	for (unsigned int i = 0; i < _nRad; ++i)
	{
		if (_weno)
			cadet::model::parts::convdisp::sparsityPatternAxial(pattern.row(i * _nComp), _nComp, _nCol, _nComp * _nRad, static_cast<double>(_curVelocity[i]), *_weno);
		else
			cadet::model::parts::convdisp::sparsityPatternAxial(pattern.row(i * _nComp), _nComp, _nCol, _nComp * _nRad, static_cast<double>(_curVelocity[i]), *_koren);
	}

	// Handle radial dispersion
	if (_nRad > 1)
	{
		for (unsigned int col = 0; col < _nCol; ++col)
		{
			const unsigned int idxColBlock = col * _nRad * _nComp;

			// First and last cell have only one term
			for (unsigned int comp = 0; comp < _nComp; ++comp)
			{
				// Radial cell 1
				pattern.add(idxColBlock + comp, idxColBlock + comp + _nComp);

				// Radial cell nRad - 1
				pattern.add(idxColBlock + (_nRad - 1) * _nComp + comp, idxColBlock + comp + (_nRad - 2) * _nComp);
			}

			// Middle cells have two terms
			for (unsigned int rad = 1; rad < _nRad - 1; ++rad)
			{
				const unsigned int idxColRadBlock = idxColBlock + rad * _nComp;
				for (unsigned int comp = 0; comp < _nComp; ++comp)
				{
					const unsigned int idxCur = idxColRadBlock + comp;
					pattern.add(idxCur, idxCur + _nComp);
					pattern.add(idxCur, idxCur - _nComp);
				}
			}
		}
	}

	// Add space for dynamic reactions
	if (_hasDynamicReactions)
	{
		// Add nComp x nComp diagonal blocks (everything can react with everything)
		for (unsigned int col = 0; col < _nCol; ++col)
		{
			const unsigned int idxColBlock = col * _nRad * _nComp;

			for (unsigned int rad = 0; rad < _nRad; ++rad)
			{
				const unsigned int idxColRadBlock = idxColBlock + rad * _nComp;

				for (unsigned int comp = 0; comp < _nComp; ++comp)
				{
					const unsigned int idxCur = idxColRadBlock + comp;
					for (unsigned int comp2 = 0; comp2 < _nComp; ++comp2)
						pattern.add(idxCur, idxColRadBlock + comp2);
				}
			}
		}
	}

	_jacC.assignPattern(pattern);
	_linearSolver->setSparsityPattern(pattern);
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
void TwoDimensionalConvectionDispersionOperatorFV::multiplyWithDerivativeJacobian(const SimulationTime& simTime, double const* sDot, double* ret) const
{
	double* localRet = ret + _nComp * _nRad;
	double const* localSdot = sDot + _nComp * _nRad;
	for (unsigned int i = 0; i < _nCol * _nComp * _nRad; ++i)
		localRet[i] = localSdot[i];
}

/**
 * @brief Assembles the axial transport Jacobian @f$ J_0 @f$ of the time-discretized equations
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
void TwoDimensionalConvectionDispersionOperatorFV::assembleDiscretizedJacobian(double alpha)
{
	_linearSolver->assembleDiscretizedJacobian(alpha);
}

/**
 * @brief Assembles and factorizes the time discretized Jacobian
 * @details See assembleDiscretizedJacobian() for assembly of the time discretized Jacobian.
 * @param [in] alpha Factor in front of @f$ \frac{\partial F}{\partial \dot{y}} @f$
 * @return @c true if factorization went fine, otherwise @c false
 */
bool TwoDimensionalConvectionDispersionOperatorFV::assembleAndFactorizeDiscretizedJacobian(double alpha)
{
	assembleDiscretizedJacobian(alpha);
	return _linearSolver->factorize();
}

/**
 * @brief Solves a (previously factorized) equation system
 * @details The (time discretized) Jacobian matrix has to be factorized before calling this function.
 *          Note that the given right hand side vector @p rhs is not shifted by the inlet DOFs. That
 *          is, it is assumed to point directly to the first axial DOF.
 * 
 * @param [in,out] rhs On entry, right hand side of the equation system. On exit, solution of the system.
 * @return @c true if the system was solved correctly, otherwise @c false
 */
bool TwoDimensionalConvectionDispersionOperatorFV::solveDiscretizedJacobian(double* rhs, double const* weight, double const* init, double outerTol) const
{
	return _linearSolver->solveDiscretizedJacobian(rhs, weight, init, outerTol);
}

/**
 * @brief Solves a system with the time derivative Jacobian and given right hand side
 * @details Note that the given right hand side vector @p rhs is not shifted by the inlet DOFs. That
 *          is, it is assumed to point directly to the first axial DOF.
 * @param [in] simTime Simulation time information (time point, section index, pre-factor of time derivatives)
 * @param [in,out] rhs On entry, right hand side. On exit, solution of the system.
 * @return @c true if the system was solved correctly, @c false otherwise
 */
bool TwoDimensionalConvectionDispersionOperatorFV::solveTimeDerivativeSystem(const SimulationTime& simTime, double* const rhs)
{
	return true;
}

void TwoDimensionalConvectionDispersionOperatorFV::setEquidistantRadialDisc()
{
	const active h = _colRadius / _nRad;
	const double pi = 3.1415926535897932384626434;

	_radialEdges[0] = 0.0;
	for (unsigned int r = 0; r < _nRad; ++r)
	{
		// Set last edge to _colRadius for exact geometry
		if (r == _nRad - 1)
			_radialEdges[r+1] = _colRadius;
		else
			_radialEdges[r+1] = h * (r + 1);

		_crossSections[r] = pi * (_radialEdges[r+1] * _radialEdges[r+1] - _radialEdges[r] * _radialEdges[r]);
		_radialCenters[r] = 0.5 * (_radialEdges[r+1] + _radialEdges[r]);
//		_radialCentroids[r] = 2.0 / 3.0 * ( _radialEdges[r+1] * _radialEdges[r+1] / (_radialEdges[r+1] + _radialEdges[r]) + _radialEdges[r]);
	}
}

void TwoDimensionalConvectionDispersionOperatorFV::setEquivolumeRadialDisc()
{
	const active volPerCompartment = _colRadius * _colRadius / _nRad;
	const double pi = 3.1415926535897932384626434;

	_radialEdges[0] = 0.0;
	for (unsigned int r = 0; r < _nRad; ++r)
	{
		// Set last edge to _colRadius for exact geometry
		if (r == _nRad - 1)
			_radialEdges[r+1] = _colRadius;
		else
			_radialEdges[r+1] = sqrt(volPerCompartment + _radialEdges[r] * _radialEdges[r]);

		_crossSections[r] = pi * volPerCompartment;
		_radialCenters[r] = 0.5 * (_radialEdges[r+1] + _radialEdges[r]);
//		_radialCentroids[r] = 2.0 / 3.0 * ( _radialEdges[r+1] * _radialEdges[r+1] / (_radialEdges[r+1] + _radialEdges[r]) + _radialEdges[r]);
	}
}

void TwoDimensionalConvectionDispersionOperatorFV::setUserdefinedRadialDisc()
{
	const double pi = 3.1415926535897932384626434;
	for (unsigned int r = 0; r < _nRad; ++r)
	{
		_crossSections[r] = pi * (_radialEdges[r+1] * _radialEdges[r+1] - _radialEdges[r] * _radialEdges[r]);
		_radialCenters[r] = 0.5 * (_radialEdges[r+1] + _radialEdges[r]);
//		_radialCentroids[r] = 2.0 / 3.0 * ( _radialEdges[r+1] * _radialEdges[r+1] / (_radialEdges[r+1] + _radialEdges[r]) + _radialEdges[r]);
	}
}

void TwoDimensionalConvectionDispersionOperatorFV::updateRadialDisc()
{
	if (_radialDiscretizationMode == RadialDiscretizationMode::Equidistant)
		setEquidistantRadialDisc();
	else if (_radialDiscretizationMode == RadialDiscretizationMode::Equivolume)
		setEquivolumeRadialDisc();
	else if (_radialDiscretizationMode == RadialDiscretizationMode::UserDefined)
		setUserdefinedRadialDisc();
}

bool TwoDimensionalConvectionDispersionOperatorFV::setParameter(const ParameterId& pId, double value)
{
	if (_singlePorosity && (pId.name == hashString("COL_POROSITY")) && (pId.component == CompIndep) && (pId.boundState == BoundStateIndep)
		&& (pId.reaction == ReactionIndep) && (pId.section == SectionIndep) && (pId.particleType == ParTypeIndep))
	{
		for (unsigned int i = 0; i < _nRad; ++i)
			_colPorosities[i].setValue(value);
		return true;
	}

	const bool ad = multiplexParameterValue(pId, hashString("COL_DISPERSION_AXIAL"), _axialDispersionMode, _axialDispersion, _nComp, _nRad, value, nullptr);
	if (ad)
		return true;

	const bool adr = multiplexParameterValue(pId, hashString("COL_DISPERSION_RADIAL"), _radialDispersionMode, _radialDispersion, _nComp, _nRad, value, nullptr);
	if (adr)
		return true;

	return false;
}

bool TwoDimensionalConvectionDispersionOperatorFV::setSensitiveParameterValue(const std::unordered_set<active*>& sensParams, const ParameterId& pId, double value)
{
	if (_singlePorosity && (pId.name == hashString("COL_POROSITY")) && (pId.component == CompIndep) && (pId.boundState == BoundStateIndep)
		&& (pId.reaction == ReactionIndep) && (pId.section == SectionIndep) && (pId.particleType == ParTypeIndep))
	{
		if (contains(sensParams, &_colPorosities[0]))
		{
			for (unsigned int i = 0; i < _nRad; ++i)
				_colPorosities[i].setValue(value);
			return true;
		}
	}

	const bool ad = multiplexParameterValue(pId, hashString("COL_DISPERSION_AXIAL"), _axialDispersionMode, _axialDispersion, _nComp, _nRad, value, &sensParams);
	if (ad)
		return true;

	const bool adr = multiplexParameterValue(pId, hashString("COL_DISPERSION_RADIAL"), _radialDispersionMode, _radialDispersion, _nComp, _nRad, value, &sensParams);
	if (adr)
		return true;

	return false;
}

bool TwoDimensionalConvectionDispersionOperatorFV::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
{
	if (_singlePorosity && (pId.name == hashString("COL_POROSITY")) && (pId.component == CompIndep) && (pId.boundState == BoundStateIndep)
		&& (pId.reaction == ReactionIndep) && (pId.section == SectionIndep) && (pId.particleType == ParTypeIndep))
	{
		sensParams.insert(&_colPorosities[0]);
		for (unsigned int i = 0; i < _nRad; ++i)
			_colPorosities[i].setADValue(adDirection, adValue);

		return true;
	}

	const bool ad = multiplexParameterAD(pId, hashString("COL_DISPERSION_AXIAL"), _axialDispersionMode, _axialDispersion, _nComp, _nRad, adDirection, adValue, sensParams);
	if (ad)
		return true;

	const bool adr = multiplexParameterAD(pId, hashString("COL_DISPERSION_RADIAL"), _radialDispersionMode, _radialDispersion, _nComp, _nRad, adDirection, adValue, sensParams);
	if (adr)
		return true;

	return false;
}

}  // namespace parts

}  // namespace model

}  // namespace cadet
