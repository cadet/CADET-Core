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

/**
 * @file 
 * Provides helper functions for handling parameters
 */

#ifndef LIBCADET_PARAMREADERHELPER_HPP_
#define LIBCADET_PARAMREADERHELPER_HPP_

#include "cadet/ParameterId.hpp"
#include "cadet/ParameterProvider.hpp"
#include "cadet/Exceptions.hpp"
#include "model/ParameterMultiplexing.hpp"
#include "common/CompilerSpecific.hpp"

#include <string>
#include <unordered_map>
#include <vector>
#include <numeric>
#include <cmath>
#include <algorithm>
#include <initializer_list>

namespace cadet
{
	/**
	 * @brief Checks every entry of a field that is documented as non-negative
	 * @param [in] values Values read from the field
	 * @param [in] dataSet Name of the field, used in the error message
	 */
	inline void checkNonNegativeField(const std::vector<double>& values, const std::string& dataSet)
	{
		for (std::size_t i = 0; i < values.size(); ++i)
		{
			if (values[i] < 0.0)
				throw InvalidParameterException("Field " + dataSet + " has to be non-negative, but entry " + std::to_string(i) + " is " + std::to_string(values[i]));
		}
	}

	/**
	 * @brief Checks a possibly section dependent field against the number of sections
	 * @details A section dependent field holds either the values of a single section, which are then
	 *          used in every section, or the values of all sections. Any other length describes
	 *          different sections than the ones that are simulated. The number of sections is not
	 *          known while the model is configured, so this check is made once it is.
	 *          An empty field is not used by the model and is left to the model to reject.
	 *
	 * @param [in] dataSet Name of the field, used in the error message
	 * @param [in] nValues Number of values the field holds
	 * @param [in] nElements Number of values of a single section
	 * @param [in] nSections Number of sections
	 * @throws InvalidParameterException if the field holds neither one nor @p nSections sections
	 */
	inline void checkSectionDependentField(const std::string& dataSet, std::size_t nValues, std::size_t nElements, unsigned int nSections)
	{
		if ((nValues == 0) || (nValues == nElements) || (nValues == nElements * nSections))
			return;

		throw InvalidParameterException("Field " + dataSet + " has " + std::to_string(nValues) + " elements, but "
			+ std::to_string(nElements) + " (one section) or " + std::to_string(nElements * nSections) + " ("
			+ std::to_string(nSections) + " sections) are required");
	}

	/**
	 * @brief An axis a multiplexed field may vary over
	 */
	struct MultiplexAxis
	{
		char const* name; //!< Name of the axis, used in the error message
		std::size_t extent; //!< Number of values the field holds when it varies over this axis
	};

	/**
	 * @brief Checks a field whose multiplex mode is inferred from its length
	 * @details A multiplexed field varies over a subset of its axes, and its length is the product of
	 *          their extents. Two such subsets can share a length, for instance one value per component
	 *          and one value per section when there are as many sections as components. The length does
	 *          not say which one the user means, so the mode is asked for.
	 *
	 *          Subsets that differ only in axes of extent one hold the same values in the same order,
	 *          so they are not told apart.
	 *
	 * @param [in] dataSet Name of the field, used in the error message
	 * @param [in] nValues Number of values the field holds, as the user has given them
	 * @param [in] modeGiven Determines whether the user has given the multiplex mode of the field
	 * @param [in] fixedAxis Axis the field varies over in every mode
	 * @param [in] axes Axes the field may vary over
	 */
	inline void checkAmbiguousMultiplexField(const std::string& dataSet, std::size_t nValues, bool modeGiven, const MultiplexAxis& fixedAxis, std::initializer_list<MultiplexAxis> axes)
	{
		if (modeGiven || (nValues == 0) || (fixedAxis.extent == 0))
			return;

		const std::vector<MultiplexAxis> axis(axes);
		std::vector<std::size_t> foundModes;
		std::vector<std::string> description;

		for (std::size_t mode = 0; mode < (static_cast<std::size_t>(1) << axis.size()); ++mode)
		{
			std::size_t length = fixedAxis.extent;
			std::size_t effectiveMode = 0;
			std::string variesOver = (fixedAxis.extent > 1) ? std::string(fixedAxis.name) : std::string();

			for (std::size_t i = 0; i < axis.size(); ++i)
			{
				if (!(mode & (static_cast<std::size_t>(1) << i)))
					continue;

				length *= axis[i].extent;

				// An axis that holds a single point does not tell two modes apart
				if (axis[i].extent > 1)
				{
					effectiveMode |= static_cast<std::size_t>(1) << i;
					variesOver += (variesOver.empty() ? "" : " and ") + std::string(axis[i].name);
				}
			}

			if ((length != nValues) || (std::find(foundModes.begin(), foundModes.end(), effectiveMode) != foundModes.end()))
				continue;

			foundModes.push_back(effectiveMode);
			description.push_back(variesOver.empty() ? std::string("a single value") : "one value per " + variesOver);
		}

		if (description.size() < 2)
			return;

		std::string modes = description[0];
		for (std::size_t i = 1; i < description.size(); ++i)
			modes += " as well as " + description[i];

		throw InvalidParameterException("Field " + dataSet + " has " + std::to_string(nValues) + " elements, which is "
			+ modes + ", so set " + dataSet + "_MULTIPLEX");
	}

	/**
	 * @brief Checks a field whose multiplex mode is inferred from its length
	 * @details Checks a field that holds a single value for a point of every axis
	 *
	 * @param [in] dataSet Name of the field, used in the error message
	 * @param [in] nValues Number of values the field holds, as the user has given them
	 * @param [in] modeGiven Determines whether the user has given the multiplex mode of the field
	 * @param [in] axes Axes the field may vary over
	 */
	inline void checkAmbiguousMultiplexField(const std::string& dataSet, std::size_t nValues, bool modeGiven, std::initializer_list<MultiplexAxis> axes)
	{
		checkAmbiguousMultiplexField(dataSet, nValues, modeGiven, MultiplexAxis{"value", 1}, axes);
	}

	/**
	 * @brief Reads a scalar, possibly vectorial, parameter into a vector
	 * @details This function automatically detects if the parameter is vectorial.
	 *          If the user always wants a vectorial result, the single scalar value is
	 *          replicated to reach the requested array size.
	 * 
	 * @param [in] dest Destination vector in which the data is saved
	 * @param [in] paramProvider Parameter provider from which is read
	 * @param [in] dataSet Name of the dataset
	 * @param [in] nExpand How often a single scalar parameter is replicated (@c 1 if scalars should remain scalar)
	 * @return @c true if a scalar value was read, or @c false if an actual array (more than 1 element) was read
	 * @tparam ValType Type of the parameter, such as @c active or @c double
	 */
	template <typename ValType>
	inline bool readScalarParameterOrArray(std::vector<ValType>& dest, IParameterProvider& paramProvider, const std::string& dataSet, unsigned int nExpand)
	{
		dest.clear();
		if (paramProvider.isArray(dataSet))
		{
			// Copy all values from provider to destination
			const std::vector<double> vals = paramProvider.getDoubleArray(dataSet);
			dest.resize(vals.size());
			for (std::size_t i = 0; i < vals.size(); ++i)
				dest[i] = vals[i];

			return vals.size() == 1;
		}
		else
		{
			// Only scalar value in provider, expand to given size
			const double val = paramProvider.getDouble(dataSet);
			dest.resize(nExpand);
			for (unsigned int i = 0; i < nExpand; ++i)
				dest[i] = val;

			return true;
		}
	}

	
	/**
	 * @brief Reads a vector valued parameter, that may also be a matrix
	 * @details It is automatically detected if the parameter is matrixoid or vectorial.
	 *          If the user always wants a matrixoid result, the vectorial parameter
	 *          is replicated to reach the requested size. The ordering is
	 *          vec0rep0, vec1rep0, vec2rep0, vec0rep1, vec1rep1, vec2rep1, etc.
	 * 
	 * @param [in] dest Destination vector in which the data is saved
	 * @param [in] paramProvider Parameter provider from which is read
	 * @param [in] dataSet Name of the dataset
	 * @param [in] nExpect Expected number of elements in the vectorial parameter
	 * @param [in] nExpand How often the vectorial parameter is replicated (@c 1 if vectorials should remain vectorial)
	 * @tparam ValType Type of the parameter, such as @c active or @c double
	 */
	template <typename ValType>
	inline void readParameterMatrix(std::vector<ValType>& dest, IParameterProvider& paramProvider, const std::string& dataSet, unsigned int nExpect, unsigned int nExpand)
	{
		dest.clear();
		const std::vector<double> vals = paramProvider.getDoubleArray(dataSet);

		if (vals.size() == nExpect)
		{
			// Read expected number of values, so copy them
			dest.resize(nExpect);
			for (unsigned int i = 0; i < nExpect; ++i)
				dest[i] = vals[i];
		}
		else
		{
			// We copy the read values nExpand times
			dest.resize(vals.size() * nExpand);
			for (unsigned int j = 0; j < nExpand; ++j)
			{
				for (std::size_t i = 0; i < vals.size(); ++i)
					dest[i + j * vals.size()] = vals[i];
			}
		}
	}


	/**
	 * @brief Reads a parameter that depends on components and bound states available in a state-major matrix
	 * @details The ordering is expected to be state-major, that is, for a 3 component and 2 bound state parameter
	 *          the parameters @f$p_{\text{State},\text{Comp}} @f$ are stored like this:
	 *          @f[ \begin{pmatrix} p_{11} & p_{12} & p_{13} \\ p_{21} & p_{22} & p_{23} \\ p_{31} & p_{32} & p_{33}
	 *              \Leftrightarrow \left( p_{11}, p_{12}, p_{13}, p_{21}, \dots, p_{23} \right). @f]
	 *          The rows of the matrix which contain the parameters for all components of one specific bound state are
	 *          appended to one another to form a long array.
	 * 
	 * @param [in] dest Destination vector in which the data is saved
	 * @param [in] paramProvider Parameter provider from which is read
	 * @param [in] dataSet Name of the dataset
	 * @param [in] nComp Number of required components
	 * @param [in] nStates Number of required bound states
	 * @tparam SliceContainer_t Type of the slice container, such as @c cadet::util::SlicedVector
	 * @tparam ValType Type of the parameter, such as @c active or @c double
	 */
	template <typename SliceContainer_t, typename ValType>
	inline void readBoundStateDependentParameter(SliceContainer_t& dest, IParameterProvider& paramProvider, const std::string& dataSet, unsigned int nComp, unsigned int nStates)
	{
		dest.clear();
		const std::vector<double> vals = paramProvider.getDoubleArray(dataSet);

		if (vals.size() != nComp * nStates)
			throw InvalidParameterException("Field " + dataSet + " has " + std::to_string(vals.size()) + " elements, but "
				+ std::to_string(nComp * nStates) + " are required");

		for (unsigned int i = 0; i < nStates; ++i)
		{
			dest.pushBackSlice(nComp);
			ValType* const destCur = dest[i];
			for (unsigned int j = 0; j < nComp; ++j)
				destCur[j] = vals[i * nComp + j];
		}
	}


	/**
	 * @brief Reads a parameter that depends on components and bound states available in a component-major matrix
	 * @details The ordering is expected to be component-major, that is, for a 3 component and 2 bound state parameter
	 *          the parameters @f$p_{\text{State},\text{Comp}} @f$ are stored like this:
	 *          @f[ \begin{pmatrix} p_{11} & p_{12} & p_{13} \\ p_{21} & p_{22} & p_{23} \\ p_{31} & p_{32} & p_{33}
	 *              \Leftrightarrow \left( p_{11}, p_{21}, p_{12}, p_{22}, \dots, p_{23} \right). @f]
	 *          The rows of the matrix which contain the parameters for all components of one specific bound state are
	 *          appended to one another to form a long array.
	 * 
	 * @param [in] dest Destination vector in which the data is saved
	 * @param [in] paramProvider Parameter provider from which is read
	 * @param [in] dataSet Name of the dataset
	 * @param [in] nComp Number of required components
	 * @param [in] nStates Array with number of bound states for each component
	 * @tparam SliceContainer_t Type of the slice container, such as @c cadet::util::SlicedVector
	 * @tparam ValType Type of the parameter, such as @c active or @c double
	 */
	template <typename SliceContainer_t, typename ValType>
	inline void readBoundStateDependentParameter(SliceContainer_t& dest, IParameterProvider& paramProvider, const std::string& dataSet, unsigned int nComp, unsigned int const* const nStates)
	{
		dest.clear();
		const std::vector<double> vals = paramProvider.getDoubleArray(dataSet);

		const unsigned int nTotalStates = std::accumulate(nStates, nStates + nComp, 0u);
		if (vals.size() != nTotalStates)
			throw InvalidParameterException("Field " + dataSet + " has " + std::to_string(vals.size()) + " elements, but "
				+ std::to_string(nTotalStates) + " are required");

		unsigned int curIdx = 0;
		for (unsigned int i = 0; i < nComp; ++i)
		{
			dest.pushBackSlice(nStates[i]);
			ValType* const destCur = dest[i];
			for (unsigned int j = 0; j < nStates[i]; ++j, ++curIdx)
				destCur[j] = vals[curIdx];
		}
	}


	/**
	 * @brief Reads a matrix valued parameter that depends on components and bound states available in a component-row-major 3D array
	 * @details The ordering is expected to be component-row-major, that is, for a 3 component and 2 bound state matrix valued parameter
	 *          the parameters @f$p_{\text{Comp},\text{State},\text{State}} @f$ are stored like this:
	 *          @f[ p_{i,\cdot,\cdot} = \begin{pmatrix} p_{i,1,1} & p_{i,1,2} \\ p_{i,2,1} & p_{i,2,2} \end{pmatrix} 
	 *              \Leftrightarrow \left( p_{111}, p_{112}, p_{121}, p_{122}, p_{211}, p_{212}, p_{221}, p_{222}, \dots, p_{322} \right). @f]
	 *          The parameters are stored in the same ordering as they are read.
	 * 
	 * @param [in] dest Destination vector in which the data is saved
	 * @param [in] paramProvider Parameter provider from which is read
	 * @param [in] dataSet Name of the dataset
	 * @param [in] nComp Number of required components
	 * @param [in] nStates Array with number of bound states for each component
	 * @tparam SliceContainer_t Type of the slice container, such as @c cadet::util::SlicedVector
	 * @tparam ValType Type of the parameter, such as @c active or @c double
	 */
	template <typename SliceContainer_t, typename ValType>
	inline void readMatrixValuedBoundStateDependentParameter(SliceContainer_t& dest, IParameterProvider& paramProvider, const std::string& dataSet, unsigned int nComp, unsigned int const* const nStates)
	{
		dest.clear();
		const std::vector<double> vals = paramProvider.getDoubleArray(dataSet);

		unsigned int nTotalStates = 0;
		for (unsigned int i = 0; i < nComp; ++i)
			nTotalStates += nStates[i] * nStates[i];

		if (vals.size() != nTotalStates)
			throw InvalidParameterException("Field " + dataSet + " has " + std::to_string(vals.size()) + " elements, but "
				+ std::to_string(nTotalStates) + " are required");

		unsigned int curIdx = 0;
		for (unsigned int i = 0; i < nComp; ++i)
		{
			const unsigned int curSize = nStates[i] * nStates[i];
			dest.pushBackSlice(curSize);
			ValType* const destCur = dest[i];
			for (unsigned int j = 0; j < curSize; ++j, ++curIdx)
				destCur[j] = vals[curIdx];
		}
	}

	/**
	 * @brief Selects an array of possible section dependent vectorial parameters from a list
	 * @details The parameters may be section dependent, but do not have to. The function is given
	 *          a vector with all parameter values for all indices (vectorial parameter) and sections 
	 *          (if section dependent). The vector contains only @p nElements elements if the
	 *          parameter is not section dependent. Otherwise, it should contain as much elements
	 *          as @c nSec * nElements. The correct element array is selected according to the index of
	 *          the current section and the section dependency of the parameter.
	 * 
	 * @param [in] data Vector with all parameter values
	 * @param [in] nElements Number of elements of the vectorial parameter (without taking section dependency into account)
	 * @param [in] secIdx Index of the current section
	 * @return Pointer to the first element of the correct vectorial parameter array
	 */
	template <typename T>
	inline T const* getSectionDependentSlice(const std::vector<T>& data, unsigned int nElements, unsigned int secIdx)
	{
		if (cadet_likely(data.size() == nElements))
			return data.data();

		// A parameter that the model does not use is left empty
		if (data.empty())
			return data.data();

		// A length that covers neither one section nor all of them is rejected at configuration by
		// checkSectionDependentField(), which knows the field name and the number of sections. Callers
		// of this function are noexcept, so a length that slipped through must not throw here.
		cadet_assert((nElements > 0) && ((data.size() % nElements) == 0));
		cadet_assert(data.size() >= nElements * (secIdx + 1));

		if (cadet_unlikely(data.size() < nElements * (secIdx + 1)))
			return data.data();

		return data.data() + nElements * secIdx;
	}

	/**
	 * @brief Selects an array of component dependent vectorial parameters from a list with potential further dependencies
	 * @param [in] data Vector with all parameter values in parType-section-component major order
	 * @param [in] mode multiplex mode of parameter
	 * @param [in] nParType number of particle types
	 * @param [in] nComp number of components
	 * @param [in] parTypeIdx Index of the current particle type
	 * @param [in] secIdx Index of the current section
	 * @return Pointer to the first element of the correct vectorial parameter array
	 */
	template <typename T>
	inline T const* getPartypeSecDependentCompSlice(const std::vector<T>& data, model::MultiplexMode mode, unsigned int nParType, unsigned int nComp, unsigned int parTypeIdx, unsigned int secIdx)
	{
		switch (mode)
		{
		case model::MultiplexMode::Component:
			return data.data();
			break;
		case model::MultiplexMode::ComponentType:
			return data.data() + parTypeIdx * nComp;
			break;
		case model::MultiplexMode::ComponentSection:
		{
			// The values are stored for every particle type, even though they are the same for all of them
			const unsigned int nSec = data.size() / nComp / nParType;
			cadet_assert(secIdx < nSec);
			return data.data() + ((secIdx < nSec) ? secIdx : 0) * nComp;
		}
			break;
		case model::MultiplexMode::ComponentSectionType:
		{
			const unsigned int nSec = data.size() / nComp / nParType;
			cadet_assert(secIdx < nSec);
			return data.data() + parTypeIdx * nSec * nComp + ((secIdx < nSec) ? secIdx : 0) * nComp;
		}
			break;
		case model::MultiplexMode::RadialSection:
		case model::MultiplexMode::Independent:
		case model::MultiplexMode::ComponentRadial:
		case model::MultiplexMode::ComponentRadialSection:
		case model::MultiplexMode::Axial:
		case model::MultiplexMode::Section:
		case model::MultiplexMode::Type:
		case model::MultiplexMode::Radial:
		case model::MultiplexMode::AxialRadial:
			cadet_assert(false);
			break;
		}
		cadet_assert(false);
		return nullptr;
	}

	/**
	 * @brief Selects an array of bound state dependent vectorial parameters from a list with potential further dependencies
	 * @param [in] data Vector with all parameter values in parType-section-bnd major order
	 * @param [in] mode multiplex mode of parameter
	 * @param [in] nParType number of particle types
	 * @param [in] nBnd number of components per particle type
	 * @param [in] parTypeIdx Index of the current particle type
	 * @param [in] secIdx Index of the current section
	 * @return Pointer to the first element of the correct vectorial parameter array
	 */
	template <typename T>
	inline T const* getPartypeSecDependentBndSlice(const std::vector<T>& data, model::MultiplexMode mode, unsigned int nParType, unsigned int* nBnd, unsigned int parTypeIdx, unsigned int secIdx)
	{
		switch (mode)
		{
		case model::MultiplexMode::Component:
			return data.data();
			break;
		case model::MultiplexMode::ComponentType:
			return data.data() + std::accumulate(nBnd, nBnd + parTypeIdx, 0);
			break;
		case model::MultiplexMode::ComponentSection:
		{
			const unsigned int nBoundTotal = std::accumulate(nBnd, nBnd + nParType, 0);
			const unsigned int nSec = data.size() / nBoundTotal;
			cadet_assert(secIdx < nSec);
			return data.data() + ((secIdx < nSec) ? secIdx : 0) * nBoundTotal;
		}
			break;
		case model::MultiplexMode::ComponentSectionType:
		{
			const unsigned int nBoundBeforeType = std::accumulate(nBnd, nBnd + parTypeIdx, 0);
			const unsigned int nSec = data.size() / std::accumulate(nBnd, nBnd + nParType, 0);
			cadet_assert(secIdx < nSec);
			return data.data() + nBoundBeforeType * nSec + ((secIdx < nSec) ? secIdx : 0) * nBnd[parTypeIdx];
		}
		break;
		case model::MultiplexMode::RadialSection:
		case model::MultiplexMode::Independent:
		case model::MultiplexMode::ComponentRadial:
		case model::MultiplexMode::ComponentRadialSection:
		case model::MultiplexMode::Axial:
		case model::MultiplexMode::Section:
		case model::MultiplexMode::Type:
		case model::MultiplexMode::Radial:
		case model::MultiplexMode::AxialRadial:
			cadet_assert(false);
			break;
		}
		cadet_assert(false);
		return nullptr;
	}

	/**
	 * @brief Selects a possibly section dependent scalar parameter from a list of parameters
	 * @details The parameter may be section dependent, but does not have to. The function is given
	 *          a vector with all parameter values. The vector contains only one element if the
	 *          parameter is not section dependent. Otherwise, it should contain as much elements
	 *          as there are sections. The correct element is selected according to the index of
	 *          the current section and the section dependency of the parameter.
	 * 
	 * @param [in] data Vector with all parameter values (for every section, or just one)
	 * @param [in] secIdx Index of the current section
	 * @return The correct scalar parameter
	 */
	template <typename T>
	inline const T& getSectionDependentScalar(const std::vector<T>& data, unsigned int secIdx)
	{
		if (cadet_unlikely(data.size() > 1))
		{
			cadet_assert(secIdx < data.size());
			return data[(secIdx < data.size()) ? secIdx : 0];
		}
		else
		{
			cadet_assert(!data.empty());

			return data[0];
		}
	}


	/**
	 * @brief Registers a 1D parameter array
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Array with parameters to be registered
	 * @param [in] size Number of elements in the array
	 * @param [in] pic Callable that returns a ParameterId based on whether there is more than one item in the array and the array index
	 */
	template <class ParamIdCreator>
	inline void registerParam1DArray(std::unordered_map<ParameterId, active*>& map, active* params, unsigned int size, ParamIdCreator&& pic)
	{
		const bool multi = size > 1;
		for (unsigned int i = 0; i < size; ++i)
		{
			map[pic(multi, i)] = params + i;
		}
	}


	/**
	 * @brief Registers a 1D parameter array
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered
	 * @param [in] pic Callable that returns a ParameterId based on whether there is more than one item in the array and the array index
	 */
	template <class ParamIdCreator>
	inline void registerParam1DArray(std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, ParamIdCreator&& pic)
	{
		registerParam1DArray(map, params.data(), params.size(), std::forward<ParamIdCreator>(pic));
	}


	/**
	 * @brief Registers a sliced 1D parameter array
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Sliced vector with parameters to be registered
	 * @param [in] pic Callable that returns a ParameterId based on slice index and item index within slice
	 */
	template <typename SliceContainer_t, class ParamIdCreator>
	inline void registerParam1DNonUniform(std::unordered_map<ParameterId, active*>& map, SliceContainer_t& params, ParamIdCreator pic)
	{
		const unsigned int numSlices = params.slices();
		for (unsigned int s = 0; s < numSlices; ++s)
		{
			active* const slice = params[s];
			for (unsigned int i = 0; i < params.sliceSize(s); ++i)
			{
				map[pic(numSlices > 1, s, i)] = slice + i;
			}
		}
	}


	/**
	 * @brief Registers a 2D parameter array
	 * @details The linearized array is processed sequentially. For each linear index, the corresponding outer and inner index
	 *          is computed. For a row-major storage, this corresponds to row and column index, respectively. In this case,
	 *          the @p innerSize is the number of columns. The callable @p pic is used to construct a ParameterId based on
	 *          whether there are multiple outer indices (e.g., more than one row), the outer index, and the inner index.
	 * 
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Linearized array with parameters to be registered
	 * @param [in] size Number of elements in the array
	 * @param [in] pic Callable that returns a ParameterId based on whether more than one outer index is present, the outer index, and the inner index
	 * @param [in] innerSize Size of the inner dimension
	 */
	template <class ParamIdCreator>
	inline void registerParam2DArray(std::unordered_map<ParameterId, active*>& map, active* params, unsigned int size, ParamIdCreator&& pic, unsigned int innerSize)
	{
		const bool multiOuter = size > innerSize;
		for (unsigned int i = 0; i < size; ++i)
		{
			const unsigned int idxOuter = i / innerSize;
			const unsigned int idxInner = i % innerSize;
			map[pic(multiOuter, idxOuter, idxInner)] = params + i;
		}
	}


	/**
	 * @brief Registers a 2D parameter array
	 * @details The linearized array is processed sequentially. For each linear index, the corresponding outer and inner index
	 *          is computed. For a row-major storage, this corresponds to row and column index, respectively. In this case,
	 *          the @p innerSize is the number of columns. The callable @p pic is used to construct a ParameterId based on
	 *          whether there are multiple outer indices (e.g., more than one row), the outer index, and the inner index.
	 * 
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Linearized vector with parameters to be registered
	 * @param [in] pic Callable that returns a ParameterId based on whether more than one outer index is present, the outer index, and the inner index
	 * @param [in] innerSize Size of the inner dimension
	 */
	template <class ParamIdCreator>
	inline void registerParam2DArray(std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, ParamIdCreator&& pic, unsigned int innerSize)
	{
		registerParam2DArray(map, params.data(), params.size(), std::forward<ParamIdCreator>(pic), innerSize);
	}


	/**
	 * @brief Registers a sliced 2D parameter array
	 * @details The linearized array is processed sequentially. For each linear index, the corresponding outer, slice index,
	 *          and item index in slice is computed. For a row-major storage, this corresponds to row, column slice, and 
	 *          slice item index, respectively. In this case, the sizes of the column slices are given by @p innerSizes.
	 *          The callable @p pic is used to construct a ParameterId based on whether there are multiple outer indices
	 *          (e.g., more than one row), the outer index, the inner slice index, and the item index in the slice.
	 * 
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Linearized vector with parameters to be registered
	 * @param [in] pic Callable that returns a ParameterId based on whether more than one outer index is present, outer index, inner slice index, item index within slice
	 * @param [in] innerSizes Array with sizes of the inner slices
	 * @param [in] numSizes Number of slices, number of elements in @p innerSlices
	 */
	template <class ParamIdCreator>
	inline void registerParam2DNonUniformArray(std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, ParamIdCreator pic, unsigned int const* innerSizes, unsigned int numSizes)
	{
		const bool multiOuter = params.size() > std::accumulate(innerSizes, innerSizes + numSizes, 0u);
		unsigned int idx = 0;
		unsigned int idxOuter = 0;
		while (idx < params.size())
		{
			for (unsigned int i = 0; i < numSizes; ++i)
			{
				for (unsigned j = 0; j < innerSizes[i]; ++j, ++idx)
				{
					map[pic(multiOuter, idxOuter, i, j)] = &params[idx];
				}
			}
			++idxOuter;
		}
	}


	/**
	 * @brief Registers a 3D parameter array
	 * @details The linearized array is processed sequentially. For each linear index, the corresponding outer, mid, and inner index
	 *          is computed. For a page-row-major storage, this corresponds to page, row, and column index, respectively. In this case,
	 *          the @p innerSize is the number of columns and @p midSize is the number of rows. The callable @p pic is used to
	 *          construct a ParameterId based on whether there are multiple outer indices (e.g., more than one page), the outer index,
	 *          the mid index, and the inner index.
	 * 
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Linearized array with parameters to be registered
	 * @param [in] size Number of elements in the array
	 * @param [in] pic Callable that returns a ParameterId based on whether more than one outer index is present, outer index, mid index, and inner index
	 * @param [in] innerSize Size of the inner dimension
	 * @param [in] midSize Size of the mid dimension
	 */
	template <class ParamIdCreator>
	inline void registerParam3DArray(std::unordered_map<ParameterId, active*>& map, active* params, unsigned int size, ParamIdCreator&& pic, unsigned int innerSize, unsigned int midSize)
	{
		const bool multiOuter = size > innerSize * midSize;
		for (unsigned int i = 0; i < size; ++i)
		{
			const unsigned int idxOuter = i / (innerSize * midSize);
			const unsigned int idxRem = i % (innerSize * midSize);
			const unsigned int idxMid = idxRem / innerSize;
			const unsigned int idxInner = idxRem % innerSize;
			map[pic(multiOuter, idxOuter, idxMid, idxInner)] = params + i;
		}
	}


	/**
	 * @brief Registers a 3D parameter array
	 * @details The linearized array is processed sequentially. For each linear index, the corresponding outer, mid, and inner index
	 *          is computed. For a page-row-major storage, this corresponds to page, row, and column index, respectively. In this case,
	 *          the @p innerSize is the number of columns and @p midSize is the number of rows. The callable @p pic is used to
	 *          construct a ParameterId based on whether there are multiple outer indices (e.g., more than one page), the outer index,
	 *          the mid index, and the inner index.
	 * 
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Linearized vector with parameters to be registered
	 * @param [in] pic Callable that returns a ParameterId based on whether more than one outer index is present, outer index, mid index, and inner index
	 * @param [in] innerSize Size of the inner dimension
	 * @param [in] midSize Size of the mid dimension
	 */
	template <class ParamIdCreator>
	inline void registerParam3DArray(std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, ParamIdCreator&& pic, unsigned int innerSize, unsigned int midSize)
	{
		registerParam3DArray(map, params.data(), params.size(), std::forward<ParamIdCreator>(pic), innerSize, midSize);
	}


	/**
	 * @brief Registers a sliced 3D parameter array
	 * @details The linearized array is processed sequentially. For each linear index, the corresponding outer, mid, slice index,
	 *          and item index in slice is computed. For a page-row-major storage, this corresponds to page, row, column slice, and 
	 *          slice item index, respectively. In this case, the sizes of the column slices are given by @p innerSizes and
	 *          @p midSize is the number of rows. The callable @p pic is used to construct a ParameterId based on whether there are
	 *          multiple outer indices (e.g., more than one page), the outer index, the mid index, the inner slice index, and the
	 *          item index in the slice.
	 * 
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Linearized vector with parameters to be registered
	 * @param [in] pic Callable that returns a ParameterId based on whether more than one outer index is present, outer index, mid index, inner slice index, item index within slice
	 * @param [in] innerSizes Array with sizes of the inner slices
	 * @param [in] numSizes Number of slices, number of elements in @p innerSlices
	 * @param [in] midSize Size of the mid dimension
	 */
	template <class ParamIdCreator>
	inline void registerParam3DNonUniformArray(std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, ParamIdCreator pic, unsigned int const* innerSizes, unsigned int numSizes, unsigned int midSize)
	{
		const bool multiOuter = params.size() > std::accumulate(innerSizes, innerSizes + numSizes, 0u) * midSize;
		unsigned int idx = 0;
		unsigned int idxOuter = 0;
		while (idx < params.size())
		{
			for (unsigned int k = 0; k < midSize; ++k)
			{
				for (unsigned int i = 0; i < numSizes; ++i)
				{
					for (unsigned j = 0; j < innerSizes[i]; ++j, ++idx)
					{
						map[pic(multiOuter, idxOuter, k, i, j)] = &params[idx];
					}
				}
			}
			++idxOuter;
		}
	}


	/**
	 * @brief Registers scalar parameters that may be section dependent
	 * 
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered (only 1 if not section dependent)
	 * @param [in] unitOpIdx Index of the unit operation
	 */
	inline void registerScalarSectionDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType)
	{
		registerParam1DArray(map, params, [=](bool multi, unsigned int sec) { return makeParamId(nameHash, unitOpIdx, CompIndep, parType, BoundStateIndep, ReactionIndep, multi ? sec : SectionIndep); });
	}


	/**
	 * @brief Registers scalar parameters that may be bound phase dependent
	 * 
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered (only 1 if not bound state dependent)
	 * @param [in] unitOpIdx Index of the unit operation
	 */
	inline void registerScalarBoundStateDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType)
	{
		registerParam1DArray(map, params, [=](bool multi, unsigned int bnd) { return makeParamId(nameHash, unitOpIdx, CompIndep, parType, bnd, ReactionIndep, SectionIndep); });
	}


	/**
	 * @brief Registers vector parameters (component dependent)
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered
	 * @param [in] unitOpIdx Index of the unit operation
	 */
	inline void registerComponentDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType)
	{
		registerParam1DArray(map, params, [=](bool multi, unsigned int comp) { return makeParamId(nameHash, unitOpIdx, comp, parType, BoundStateIndep, ReactionIndep, SectionIndep); });
	}


	/**
	 * @brief Registers vector parameters (component dependent) that may be section dependent
	 * @details The ordering is section-major, that is comp0sec0, comp1sec0, comp2sec0, comp0sec1, comp1sec1, comp2sec1, ...
	 *          The number of components is given in @p compStride.
	 *
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered
	 * @param [in] unitOpIdx Index of the unit operation
	 * @param [in] compStride Distance between two parameters with consecutive sections
	 */
	inline void registerComponentSectionDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType, unsigned int compStride)
	{
		registerParam2DArray(map, params, [=](bool multi, unsigned int sec, unsigned int comp) { return makeParamId(nameHash, unitOpIdx, comp, parType, BoundStateIndep, ReactionIndep, multi ? sec : SectionIndep); }, compStride);
	}


	/**
	 * @brief Registers vector parameters (component dependent) that are also dependent on the bound phase
	 * @details The ordering is state-major, that is comp0state0, comp1state0, comp2state0, comp0state1, comp1state1, comp2state1, ...
	 *          The number of components is given in @p compStride.
	 *
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered
	 * @param [in] unitOpIdx Index of the unit operation
	 * @param [in] compStride Distance between two parameters with consecutive bound phases
	 */
	inline void registerComponentBoundStateDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType, unsigned int compStride)
	{
		registerParam2DArray(map, params, [=](bool multi, unsigned int bnd, unsigned int comp) { return makeParamId(nameHash, unitOpIdx, comp, parType, bnd, ReactionIndep, SectionIndep); }, compStride);
	}


	/**
	 * @brief Registers vector parameters (component dependent) that are also dependent on the bound phase
	 * @details The ordering is state-major, that is comp0state0, comp1state0, comp2state0, comp0state1, comp1state1, comp2state1, ...
	 *          It is assumed that only one bound state is present.
	 *
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Vector with parameters to be registered
	 * @param [in] unitOpIdx Index of the unit operation
	 */
	inline void registerComponentBoundStateDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, std::vector<active>& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType)
	{
		registerComponentBoundStateDependentParam(nameHash, map, params, unitOpIdx, parType, params.size());
	}


	/**
	 * @brief Registers parameters that depend on component and bound state stored in state-major ordering
	 * @details The ordering is state-major, that is comp0state0, comp1state0, comp2state0, comp0state1, comp1state1, comp2state1, ...
	 *
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Sliced vector with parameters to be registered (each slice corresponds to one bound state and contains all components)
	 * @param [in] unitOpIdx Index of the unit operation
	 * @tparam SliceContainer_t Type of the slice container, such as @c cadet::util::SlicedVector
	 */
	template <typename SliceContainer_t>
	inline void registerComponentBoundStateDependentParam(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, SliceContainer_t& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType)
	{
		registerParam1DNonUniform(map, params, [=](bool multi, unsigned int state, unsigned int comp) { return makeParamId(nameHash, unitOpIdx, comp, parType, state, ReactionIndep, SectionIndep); });
	}


	/**
	 * @brief Registers parameters that depend on component and bound state stored in component-major ordering
	 * @details The ordering is component-major, that is comp0state0, comp0state1, comp1state0, comp1state1, comp2state0, comp2state1, ...
	 *
	 * @param [in] nameHash Hashed name of the parameter
	 * @param [in,out] map Map to which the parameters are added
	 * @param [in] params Sliced vector with parameters to be registered (each slice corresponds to one component and contains all bound states)
	 * @param [in] unitOpIdx Index of the unit operation
	 * @tparam SliceContainer_t Type of the slice container, such as @c cadet::util::SlicedVector
	 */
	template <typename SliceContainer_t>
	inline void registerComponentBoundStateDependentParamCompMajor(const StringHash nameHash, std::unordered_map<ParameterId, active*>& map, SliceContainer_t& params, UnitOpIdx unitOpIdx, ParticleTypeIdx parType)
	{
		registerParam1DNonUniform(map, params, [=](bool multi, unsigned int comp, unsigned int state) { return makeParamId(nameHash, unitOpIdx, comp, parType, state, ReactionIndep, SectionIndep); });
	}

	/**
	 * @brief Reads the FLOW_DIRECTION field of a unit operation that has a flow direction
	 * @details The field states the direction the flow runs in, independently of the volumetric
	 *          flow rate, which is a magnitude and must not be negative. It takes @c 1 for the
	 *          default direction of the unit and @c -1 for the reverse one; which way the default
	 *          points is a property of the geometry and is documented with it. A single value
	 *          applies to every section and, where the unit has several of them, to every channel
	 *          or radial zone.
	 *
	 * @param [in] paramProvider Parameter provider, scoped to the unit operation
	 * @param [in] unitOpIdx Index of the unit operation, for the error message
	 * @return One direction per entry of the field, each @c 1.0 or @c -1.0
	 */
	inline std::vector<double> readFlowDirection(IParameterProvider& paramProvider, UnitOpIdx unitOpIdx)
	{
		const std::vector<double> input = paramProvider.getDoubleArray("FLOW_DIRECTION");

		if (input.empty())
			throw InvalidParameterException("Field FLOW_DIRECTION of unit " + std::to_string(unitOpIdx) + " must not be empty");

		std::vector<double> direction;
		direction.reserve(input.size());

		for (std::size_t i = 0; i < input.size(); ++i)
		{
			if ((input[i] != 1.0) && (input[i] != -1.0))
				throw InvalidParameterException("Field FLOW_DIRECTION only takes 1 and -1, but entry " + std::to_string(i) + " of unit " + std::to_string(unitOpIdx) + " is " + std::to_string(input[i]));

			direction.push_back(input[i]);
		}

		return direction;
	}

	/**
	 * @brief Checks the length of a flow direction against the number of sections
	 * @details FLOW_DIRECTION is either one block for all sections or one block per section. Which
	 *          sections a simulation stops at is not known when the unit operation is configured,
	 *          so an array that covers only some of them is caught here, as soon as the number of
	 *          sections is known, rather than wherever the first lookup beyond it happens to fall.
	 *
	 * @param [in] direction Flow direction as read by readFlowDirection()
	 * @param [in] nElements Entries of one block, one per radial zone or channel
	 * @param [in] nSections Number of sections
	 * @param [in] unitOpIdx Index of the unit operation the field belongs to
	 */
	inline void validateFlowDirectionSections(const std::vector<double>& direction, unsigned int nElements, unsigned int nSections, UnitOpIdx unitOpIdx)
	{
		if ((direction.size() == nElements) || (direction.size() == nElements * nSections))
			return;

		throw InvalidParameterException("Field FLOW_DIRECTION of unit " + std::to_string(unitOpIdx) + " has " + std::to_string(direction.size()) + " entries, which is neither one block of " + std::to_string(nElements) + " for all " + std::to_string(nSections) + " sections nor one block per section");
	}

	/**
	 * @brief Selects the flow direction of one section
	 * @details FLOW_DIRECTION is either one block for all sections or one block per section, which
	 *          validateFlowDirectionSections() has checked at configuration.
	 *
	 * @param [in] direction Flow direction as read by readFlowDirection()
	 * @param [in] nElements Entries of one block, one per radial zone or channel
	 * @param [in] secIdx Index of the current section
	 * @return Pointer to the first entry of the block that applies
	 */
	inline double const* sectionFlowDirection(const std::vector<double>& direction, unsigned int nElements, unsigned int secIdx)
	{
		if (direction.size() == nElements)
			return direction.data();

		const unsigned int nSec = static_cast<unsigned int>(direction.size()) / nElements;

		cadet_assert(secIdx < nSec);

		return direction.data() + nElements * ((secIdx < nSec) ? secIdx : 0);
	}

	/**
	 * @brief Selects the flow direction of one section
	 * @details For a unit whose flow direction is a single number, see the overload above.
	 */
	inline double sectionFlowDirection(const std::vector<double>& direction, unsigned int secIdx)
	{
		return sectionFlowDirection(direction, 1u, secIdx)[0];
	}

	/**
	 * @brief Refuses a porosity that contradicts a unit operation without particles
	 * @details A unit operation without particles has nothing for the bulk liquid to flow around,
	 *          so every porosity it states is one. A unit reads the field it uses itself; this is
	 *          for the one it does not, which would otherwise be ignored without a word.
	 *
	 * @param [in] paramProvider Parameter provider, scoped to the unit operation
	 * @param [in] field Name of the porosity field
	 */
	inline void rejectPorosityWithoutParticles(IParameterProvider& paramProvider, const std::string& field)
	{
		if (!paramProvider.exists(field))
			return;

		std::vector<double> porosity;
		readScalarParameterOrArray(porosity, paramProvider, field, 1);

		for (std::size_t i = 0; i < porosity.size(); ++i)
		{
			if (porosity[i] != 1.0)
				throw InvalidParameterException("Field " + field + " must be 1.0 without particles (NPARTYPE = 0), but entry " + std::to_string(i) + " is " + std::to_string(porosity[i]));
		}
	}

/**
 * @brief Grid a discretized direction is laid out on
 */
enum class GridType : int
{
	Equidistant, //!< Cells or elements of equal extent
	Equivolume, //!< Cells or elements of equal volume
	UserDefined //!< Faces prescribed by GRID_FACES
};

/**
 * @brief Reads the grid type of one discretized direction
 * @details Every direction that is discretized states its grid the same way: DISC_TYPE, carrying
 *          the direction's prefix where a unit operation has more than one of them, takes
 *          EQUIDISTANT, which is the default, EQUIVOLUME, or USER_DEFINED, in which case
 *          GRID_FACES holds the faces. Whether a direction can be laid out a given way is for the
 *          caller to decide, since that depends on its geometry.
 *
 * @param [in] paramProvider Parameter provider, scoped to the discretization group
 * @param [in] prefix Prefix of the field, empty where the unit has a single discretized direction
 * @param [in] what What the grid belongs to, for the error message
 * @return The grid type the field names
 */
inline GridType readGridType(IParameterProvider& paramProvider, const std::string& prefix, const std::string& what)
{
	const std::string field = prefix + "DISC_TYPE";
	const std::string type = paramProvider.exists(field) ? paramProvider.getString(field) : "EQUIDISTANT";

	if (type == "USER_DEFINED")
		return GridType::UserDefined;

	// Faces that nothing asks for would be read by no one, and a grid silently laid out
	// against what the input says is worse than an input that is refused
	if (paramProvider.exists(prefix + "GRID_FACES"))
		throw InvalidParameterException("Field " + prefix + "GRID_FACES was given " + what + ", which asks for " + field + " = USER_DEFINED, but " + field + " is " + type);

	if (type == "EQUIDISTANT")
		return GridType::Equidistant;
	if (type == "EQUIVOLUME")
		return GridType::Equivolume;

	throw InvalidParameterException("Unknown " + field + " \"" + type + "\" " + what + ", allowed values are EQUIDISTANT, EQUIVOLUME and USER_DEFINED");
}

/**
 * @brief Rejects a grid the caller does not implement
 * @details A grid that is well defined but not implemented is a missing feature, not a mistake in
 *          the input, so it is reported as one.
 *
 * @param [in] type Grid type the input asked for
 * @param [in] prefix Prefix of the field, empty where the unit has a single discretized direction
 * @param [in] what What the grid belongs to, for the error message
 */
inline void rejectUnimplementedGrid(GridType type, const std::string& prefix, const std::string& what)
{
	const std::string name = (type == GridType::Equivolume) ? "EQUIVOLUME" : "USER_DEFINED";
	throw InvalidParameterException(prefix + "DISC_TYPE = " + name + " is not yet supported " + what + ", please open a feature request");
}

/**
 * @brief Reads the faces of a user defined grid
 * @details The faces are given in the normalized interval [0, 1], so that they say how the
 *          direction is divided without repeating how far it reaches. Where that is a length,
 *          0 is its start and 1 its end; where it is a radius, 0 is the inner and 1 the outer one.
 *
 * @param [in] paramProvider Parameter provider, scoped to the discretization group
 * @param [in] prefix Prefix of the field, empty where the unit has a single discretized direction
 * @param [in] nFaces Number of faces the direction has, one more than its cells or elements
 * @param [in] what What the grid belongs to, for the error message
 * @return The faces, ascending from 0 to 1
 */
inline std::vector<double> readGridFaces(IParameterProvider& paramProvider, const std::string& prefix, unsigned int nFaces, const std::string& what)
{
	const std::string field = prefix + "GRID_FACES";

	if (!paramProvider.exists(field))
		throw InvalidParameterException("Field " + field + " is required " + what + ", because " + prefix + "DISC_TYPE is USER_DEFINED");

	const std::vector<double> faces = paramProvider.getDoubleArray(field);

	if (faces.size() != nFaces)
		throw InvalidParameterException("Field " + field + " must have " + std::to_string(nFaces) + " entries " + what + ", but has " + std::to_string(faces.size()));

	if (std::abs(faces.front()) > 1e-14)
		throw InvalidParameterException("Field " + field + " is given in the normalized interval [0, 1] " + what + ", so its first entry must be 0, but is " + std::to_string(faces.front()));

	if (std::abs(faces.back() - 1.0) > 1e-14)
		throw InvalidParameterException("Field " + field + " is given in the normalized interval [0, 1] " + what + ", so its last entry must be 1, but is " + std::to_string(faces.back()));

	for (std::size_t i = 1; i < faces.size(); ++i)
	{
		if (faces[i] <= faces[i - 1])
			throw InvalidParameterException("Field " + field + " must be strictly increasing " + what + ", but entry " + std::to_string(i) + " is not greater than the one before it");
	}

	return faces;
}

} // namespace cadet

#endif  // LIBCADET_PARAMREADERHELPER_HPP_
