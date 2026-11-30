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

#include "model/parts/ParticleDiffusionOperatorFV.hpp"
#include "cadet/Exceptions.hpp"
#include "ParamReaderHelper.hpp"
#include "ParamReaderScopes.hpp"
#include "AdUtils.hpp"
#include "SimulationTypes.hpp"
#include "model/ParameterDependence.hpp"
#include "SensParamUtil.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>

using namespace Eigen;

namespace cadet
{

namespace model
{

namespace parts
{
	/**
	 * @brief Creates a ParticleDiffusionOperatorFV
	 */
	ParticleDiffusionOperatorFV::ParticleDiffusionOperatorFV()
	{
	}

	ParticleDiffusionOperatorFV::~ParticleDiffusionOperatorFV() CADET_NOEXCEPT
	{
	}

	bool ParticleDiffusionOperatorFV::configureModelDiscretization(IParameterProvider& paramProvider, const IConfigHelper& helper, const int nComp, const int parTypeIdx, const int nParType, const int strideBulkComp)
	{
		const bool baseConfigSuccess = ParticleDiffusionOperatorBase::configureModelDiscretization(paramProvider, helper, nComp, parTypeIdx, nParType, strideBulkComp);

		paramProvider.pushScope("discretization");

		_nParPoints = paramProvider.getInt("NCELLS");
		if (_nParPoints < 1)
			throw InvalidParameterException("Field NCELLS in discretization of particle type " + std::to_string(_parTypeIdx) + " must be > 0 but is " + std::to_string(_nParPoints));
		// Default boundary order handling to second order
		_boundaryOrderFV = 2;
		if (paramProvider.exists("FV_BOUNDARY_ORDER"))
		{
			_boundaryOrderFV = paramProvider.getInt("FV_BOUNDARY_ORDER");
			if ((_boundaryOrderFV < 1) || (_boundaryOrderFV > 2))
				throw InvalidParameterException("Field FV_BOUNDARY_ORDER is out of valid range (1 or 2)");
		}

		// Configure particle discretization
		_parCenterRadius.resize(_nParPoints);
		_parOuterSurfAreaPerVolume.resize(_nParPoints);
		_parInnerSurfAreaPerVolume.resize(_nParPoints);

		// Read particle discretization mode and default to "EQUIDISTANT"
		_parDiscMode = ParticleDiscretizationMode::Equidistant;
		std::string pdt = paramProvider.exists("PAR_DISC_TYPE") ? paramProvider.getString("PAR_DISC_TYPE") : "EQUIDISTANT";

		if (pdt == "EQUIVOLUME")
			_parDiscMode = ParticleDiscretizationMode::Equivolume;
		else if (pdt == "USER_DEFINED")
		{
			_parDiscMode = ParticleDiscretizationMode::UserDefined;
			_parDiscVector = paramProvider.getDoubleArray("PAR_DISC_VECTOR");
			if (_parDiscVector.size() < _nParPoints + 1)
				throw InvalidParameterException("Field PAR_DISC_VECTOR contains too few elements (" + std::to_string(_nParPoints + 1) + " required)");

			for (std::size_t i = 0; i < _parDiscVector.size(); ++i)
			{
				if ((_parDiscVector[i] < 0.0) || (_parDiscVector[i] > 1.0))
					throw InvalidParameterException("Field PAR_DISC_VECTOR has to be in [0.0, 1.0], but entry " + std::to_string(i) + " is " + std::to_string(_parDiscVector[i]) + " for particle type " + std::to_string(_parTypeIdx));
			}
		}
		else if (pdt != "EQUIDISTANT")
			throw InvalidParameterException("Unknown PAR_DISC_TYPE \"" + pdt + "\" for particle type " + std::to_string(_parTypeIdx) + ", allowed values are EQUIDISTANT, EQUIVOLUME and USER_DEFINED");

		paramProvider.popScope(); // discretization

		return baseConfigSuccess;
	}

	bool ParticleDiffusionOperatorFV::configure(UnitOpIdx unitOpIdx, IParameterProvider& paramProvider, std::unordered_map<ParameterId, active*>& parameters, const int nParType, const unsigned int* nBoundBeforeType, const int nTotalBound, const int* reqBinding)
	{
		const bool baseConfigSuccess = ParticleDiffusionOperatorBase::configure(unitOpIdx, paramProvider, parameters, nParType, nBoundBeforeType, nTotalBound, reqBinding);

		// Compute particle metrics
		_deltaR.resize(_nParPoints);
		updateRadialDisc();

		return baseConfigSuccess;
	}

	/**
	 * @brief Computes equidistant radial nodes in the beads
	 */
	void ParticleDiffusionOperatorFV::setEquidistantRadialDisc()
	{
		active* const ptrCenterRadius = _parCenterRadius.data();
		active* const ptrOuterSurfAreaPerVolume = _parOuterSurfAreaPerVolume.data();
		active* const ptrInnerSurfAreaPerVolume = _parInnerSurfAreaPerVolume.data();

		const active radius = _parRadius - _parCoreRadius;
		const active dr = radius / static_cast<double>(_nParPoints);
		std::fill(_deltaR.data(), _deltaR.data() + _nParPoints, dr);

		if (_parGeomSurfToVol == _SurfVolRatioSphere)
		{
			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				const active r_out = _parCoreRadius + static_cast<double>(cell + 1) * dr;
				const active r_in = _parCoreRadius + static_cast<double>(cell) * dr;

				ptrCenterRadius[cell] = _parCoreRadius + (0.5 + static_cast<double>(cell)) * dr;

				// Compute denominator -> corresponding to cell volume
				const active vol = pow(r_out, 3.0) - pow(r_in, 3.0);

				ptrOuterSurfAreaPerVolume[cell] = 3.0 * sqr(r_out) / vol;
				ptrInnerSurfAreaPerVolume[cell] = 3.0 * sqr(r_in) / vol;
			}
		}
		else if (_parGeomSurfToVol == _SurfVolRatioCylinder)
		{
			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				const active r_out = _parCoreRadius + static_cast<double>(cell + 1) * dr;
				const active r_in = _parCoreRadius + static_cast<double>(cell) * dr;

				ptrCenterRadius[cell] = _parCoreRadius + (0.5 + static_cast<double>(cell)) * dr;

				// Compute denominator -> corresponding to cell volume
				const active vol = sqr(r_out) - sqr(r_in);

                ptrOuterSurfAreaPerVolume[cell] = 2.0 * r_out / vol;
				ptrInnerSurfAreaPerVolume[cell] = 2.0 * r_in / vol;
			}
		}
		else if (_parGeomSurfToVol == _SurfVolRatioSlab)
		{
			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				const active r_out = _parCoreRadius + static_cast<double>(cell + 1) * dr;
				const active r_in = _parCoreRadius + static_cast<double>(cell) * dr;

				ptrCenterRadius[cell] = _parCoreRadius + (0.5 + static_cast<double>(cell)) * dr;

				// Compute denominator -> corresponding to cell volume
				const active vol = r_out - r_in;

				ptrOuterSurfAreaPerVolume[cell] = 1.0 / vol;
				ptrInnerSurfAreaPerVolume[cell] = 1.0 / vol;
			}
		}
	}

	/**
	 * @brief Computes the radial nodes in the beads in such a way that all shells have the same volume
	 */
	void ParticleDiffusionOperatorFV::setEquivolumeRadialDisc()
	{
		active* const ptrCellSize = _deltaR.data();
		active* const ptrCenterRadius = _parCenterRadius.data();
		active* const ptrOuterSurfAreaPerVolume = _parOuterSurfAreaPerVolume.data();
		active* const ptrInnerSurfAreaPerVolume = _parInnerSurfAreaPerVolume.data();

		if (_parGeomSurfToVol == _SurfVolRatioSphere)
		{
			active r_out = _parRadius;
			active r_in = _parCoreRadius;
			const active volumePerShell = (pow(_parRadius, 3.0) - pow(_parCoreRadius, 3.0)) / static_cast<double>(_nParPoints);

			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				if (cell != _nParPoints - 1)
					r_out = pow(volumePerShell + pow(r_in, 3.0), (1.0 / 3.0));
				else
					r_out = _parRadius;

				ptrCellSize[cell] = r_out - r_in;
				ptrCenterRadius[cell] = (r_out + r_in) * 0.5;

				ptrOuterSurfAreaPerVolume[cell] = 3.0 * sqr(r_out) / volumePerShell;
				ptrInnerSurfAreaPerVolume[cell] = 3.0 * sqr(r_in) / volumePerShell;

				// For the next cell: r_in == r_out of the current cell
				r_in = r_out;
			}
		}
		else if (_parGeomSurfToVol == _SurfVolRatioCylinder)
		{
			active r_out = _parRadius;
			active r_in = _parCoreRadius;
			const active volumePerShell = (sqr(_parRadius) - sqr(_parCoreRadius)) / static_cast<double>(_nParPoints);

			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				if (cell != _nParPoints - 1)
					r_out = sqrt(volumePerShell + sqr(r_in));
				else
					r_out = _parRadius;

				ptrCellSize[cell] = r_out - r_in;
				ptrCenterRadius[cell] = (r_out + r_in) * 0.5;

				ptrOuterSurfAreaPerVolume[cell] = 2.0 * r_out / volumePerShell;
				ptrInnerSurfAreaPerVolume[cell] = 2.0 * r_in / volumePerShell;

				// For the next cell: r_in == r_out of the current cell
				r_in = r_out;
			}
		}
		else if (_parGeomSurfToVol == _SurfVolRatioSlab)
		{
			active r_out = _parRadius;
			active r_in = _parCoreRadius;
			const active volumePerShell = (_parRadius - _parCoreRadius) / static_cast<double>(_nParPoints);

			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				if (cell != _nParPoints - 1)
					r_out = volumePerShell + r_in;
				else
					r_out = _parRadius;

				ptrCellSize[cell] = r_out - r_in;
				ptrCenterRadius[cell] = (r_out + r_in) * 0.5;

				ptrOuterSurfAreaPerVolume[cell] = 1.0 / volumePerShell;
				ptrInnerSurfAreaPerVolume[cell] = 1.0 / volumePerShell;

				// For the next cell: r_in == r_out of the current cell
				r_in = r_out;
			}
		}
	}

	/**
	 * @brief Computes all helper quantities for radial bead discretization from given radial cell boundaries
	 * @details Calculates surface areas per volume for every shell and the radial shell centers.
	 */
	void ParticleDiffusionOperatorFV::setUserdefinedRadialDisc()
	{
		active* const ptrCellSize = _deltaR.data();
		active* const ptrCenterRadius = _parCenterRadius.data();
		active* const ptrOuterSurfAreaPerVolume = _parOuterSurfAreaPerVolume.data();
		active* const ptrInnerSurfAreaPerVolume = _parInnerSurfAreaPerVolume.data();

		// Care for the right ordering and include 0.0 / 1.0 if not already in the vector.
		std::vector<active> orderedInterfaces = std::vector<active>(_parDiscVector.begin(), _parDiscVector.begin() + _nParPoints + 1);

		// Sort in ascending order
		std::sort(orderedInterfaces.begin(), orderedInterfaces.end(), std::less<active>());

		// Force first and last element to be 1.0 and 0.0, respectively
		orderedInterfaces[0] = 0.0;
		orderedInterfaces.back() = 1.0;

		// Map [0, 1] -> [core radius, particle radius] via linear interpolation
		for (int cell = 0; cell <= _nParPoints; ++cell)
			orderedInterfaces[cell] = static_cast<double>(orderedInterfaces[cell]) * (_parRadius - _parCoreRadius) + _parCoreRadius;

		if (_parGeomSurfToVol == _SurfVolRatioSphere)
		{
			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				ptrCellSize[cell] = orderedInterfaces[cell + 1] - orderedInterfaces[cell];
				ptrCenterRadius[cell] = (orderedInterfaces[cell + 1] + orderedInterfaces[cell]) * 0.5;

				// Compute denominator -> corresponding to cell volume
				const active vol = pow(orderedInterfaces[cell + 1], 3.0) - pow(orderedInterfaces[cell], 3.0);

				ptrOuterSurfAreaPerVolume[cell] = 3.0 * sqr(orderedInterfaces[cell + 1]) / vol;
				ptrInnerSurfAreaPerVolume[cell] = 3.0 * sqr(orderedInterfaces[cell]) / vol;
			}
		}
		else if (_parGeomSurfToVol == _SurfVolRatioCylinder)
		{
			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				ptrCellSize[cell] = orderedInterfaces[cell + 1] - orderedInterfaces[cell];
				ptrCenterRadius[cell] = (orderedInterfaces[cell + 1] + orderedInterfaces[cell]) * 0.5;

				// Compute denominator -> corresponding to cell volume
				const active vol = sqr(orderedInterfaces[cell + 1]) - sqr(orderedInterfaces[cell]);

				ptrOuterSurfAreaPerVolume[cell] = 2.0 * orderedInterfaces[cell + 1] / vol;
				ptrInnerSurfAreaPerVolume[cell] = 2.0 * orderedInterfaces[cell] / vol;
			}
		}
		else if (_parGeomSurfToVol == _SurfVolRatioSlab)
		{
			for (int cell = 0; cell < _nParPoints; ++cell)
			{
				ptrCellSize[cell] = orderedInterfaces[cell + 1] - orderedInterfaces[cell];
				ptrCenterRadius[cell] = (orderedInterfaces[cell + 1] + orderedInterfaces[cell]) * 0.5;

				// Compute denominator -> corresponding to cell volume
				const active vol = orderedInterfaces[cell + 1] - orderedInterfaces[cell];

				ptrOuterSurfAreaPerVolume[cell] = 1.0 / vol;
				ptrInnerSurfAreaPerVolume[cell] = 1.0 / vol;
			}
		}
	}

	void ParticleDiffusionOperatorFV::updateRadialDisc()
	{
		if (_parDiscMode == ParticleDiscretizationMode::Equidistant)
			setEquidistantRadialDisc();
		else if (_parDiscMode == ParticleDiscretizationMode::Equivolume)
			setEquivolumeRadialDisc();
		else if (_parDiscMode == ParticleDiscretizationMode::UserDefined)
			setUserdefinedRadialDisc();
	}

	bool ParticleDiffusionOperatorFV::notifyDiscontinuousSectionTransition(double t, unsigned int secIdx)
	{
		return ParticleDiffusionOperatorBase::notifyDiscontinuousSectionTransition(t, secIdx);
	}
	/**
	 * @brief calculates the physical radial/particle coordinates of the DG discretization with double! interface nodes
	 */
	int ParticleDiffusionOperatorFV::writeParticleCoordinates(double* coords) const
	{
		active const* const pcr = _parCenterRadius.data();
		for (int i = 0; i < _nParPoints; ++i)
			coords[i] = static_cast<double>(pcr[i]);
		return _nParPoints;
	}

	int ParticleDiffusionOperatorFV::residual(double t, unsigned int secIdx, double const* yPar, double const* yBulk, double const* yDotPar, double* resPar, double* surfDiffFilmFlux, const ColumnPosition& colPos, const active& velocity, linalg::BandedEigenSparseRowIterator& jacIt, WithoutParamSensitivity)
	{
		if (resPar)
		{
			if (jacIt.data())
				return residualImpl<double, double, double, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
			else
				return residualImpl<double, double, double, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
		}
		else if (jacIt.data())
			return residualImpl<double, double, double, true, false>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
		else
			return -1;
	}
	int ParticleDiffusionOperatorFV::residual(double t, unsigned int secIdx, double const* yPar, double const* yBulk, double const* yDotPar, active* resPar, active* surfDiffFilmFlux, const ColumnPosition& colPos, const active& velocity, linalg::BandedEigenSparseRowIterator& jacIt, WithParamSensitivity)
	{
		 if (jacIt.data())
			return residualImpl<double, active, active, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
		else
			 return residualImpl<double, active, active, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
	}
	int ParticleDiffusionOperatorFV::residual(double t, unsigned int secIdx, active const* yPar, active const* yBulk, double const* yDotPar, active* resPar, active* surfDiffFilmFlux, const ColumnPosition& colPos, const active& velocity, linalg::BandedEigenSparseRowIterator& jacIt, WithoutParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<active, active, double, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
		else
			return residualImpl<active, active, double, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
	}
	int ParticleDiffusionOperatorFV::residual(double t, unsigned int secIdx, active const* yPar, active const* yBulk, double const* yDotPar, active* resPar, active* surfDiffFilmFlux, const ColumnPosition& colPos, const active& velocity, linalg::BandedEigenSparseRowIterator& jacIt, WithParamSensitivity)
	{
		if (jacIt.data())
			return residualImpl<active, active, active, true, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
		else
			return residualImpl<active, active, active, false, true>(t, secIdx, yPar, yBulk, yDotPar, resPar, surfDiffFilmFlux, colPos, velocity, jacIt);
	}

	template <typename StateType, typename ResidualType, typename ParamType, bool wantJac, bool wantRes>
	int ParticleDiffusionOperatorFV::residualImpl(double t, unsigned int secIdx, StateType const* yPar, StateType const* yBulk, double const* yDotPar, ResidualType* resPar, ResidualType* surfDiffFilmFlux, const ColumnPosition& colPos, const active& velocity, linalg::BandedEigenSparseRowIterator& jacBase)
	{
		// Add the solid entries of the transport jacobian that get overwritten by the binding kernel.
		// These entries only exist for the combination of dynamic reactions with surface diffusion
		// To get the full Jacobian, calcParticleDiffJacobian() must be called
		if (wantJac && _hasDynamicReactions && _hasSurfaceDiffusion)
			addSolidDiagonalFVentries(secIdx, jacBase, _reqBinding);

		if (!wantRes)
			return 0;

		active const* const parDiff = getSectionDependentSlice(_parDiffusion, _nComp, secIdx);
		active const* const parSurfDiff = getSectionDependentSlice(_parSurfDiffusion, _strideBound, secIdx);

		// get temporary pointer to move through for particle diffusion
		StateType const* y = yPar;
		ResidualType* res = resPar;

		active const* const outerSurfPerVol = _parOuterSurfAreaPerVolume.data();
		active const* const innerSurfPerVol = _parInnerSurfAreaPerVolume.data();
		active const* const parCenterRadius = _parCenterRadius.data();

		// Loop over particle cells
		for (int par = 0; par < _nParPoints; ++par)
		{
			// Geometry
			const ParamType outerAreaPerVolume = static_cast<ParamType>(outerSurfPerVol[par]);
			const ParamType innerAreaPerVolume = static_cast<ParamType>(innerSurfPerVol[par]);

			// Mobile phase
			for (int comp = 0; comp < _nComp; ++comp, ++y)
			{
				const unsigned int nBound = _nBound[comp];
				const ParamType invBetaP = (1.0 - static_cast<ParamType>(_parPorosity)) / (static_cast<ParamType>(_poreAccessFactor[comp]) * static_cast<ParamType>(_parPorosity));

				const ParamType dp = static_cast<ParamType>(parDiff[comp]);

				// Add flow through outer surface
				// Note that inflow boundary conditions are handled in residualFlux().
				if (cadet_likely(par != _nParPoints - 1))
				{
					// Difference between two cell-centers
					const ParamType dr = static_cast<ParamType>(parCenterRadius[par + 1]) - static_cast<ParamType>(parCenterRadius[par]);

					// Molecular diffusion contribution
					const ResidualType gradCp = (y[strideParPoint()] - y[0]) / dr;
					
					*res -= outerAreaPerVolume * dp * gradCp;

					// Surface diffusion contribution
					if (cadet_unlikely(_hasSurfaceDiffusion))
					{
						for (int bnd = 0; bnd < nBound; ++bnd)
						{
							// Index explanation:
							//   - comp go back to beginning of liquid phase
							//   + strideParLiquid skip over liquid phase to solid phase
							//   + offsetBoundComp jump to component comp (skips all bound states of previous components)
							//   + i go to current bound state
							const int curIdx = strideParLiquid() - comp + offsetBoundComp()[comp] + bnd;
							const ResidualType gradQ = (y[strideParPoint() + curIdx] - y[curIdx]) / dr;
							
							*res -= outerAreaPerVolume * static_cast<ParamType>(parSurfDiff[_boundOffset[comp] + bnd]) * invBetaP * gradQ;
						}
					}
				}

				// Add flow through inner surface
				// Note that this term vanishes for the most inner shell due to boundary conditions
				if (cadet_likely(par != 0))
				{
					// Difference between two cell-centers
					const ParamType dr = static_cast<ParamType>(parCenterRadius[par]) - static_cast<ParamType>(parCenterRadius[par - 1]);

					// Molecular diffusion contribution
					const ResidualType gradCp = (y[0] - y[-strideParPoint()]) / dr;
					
					*res += innerAreaPerVolume * dp * gradCp;

					// Surface diffusion contribution
					if (cadet_unlikely(_hasSurfaceDiffusion))
					{
						for (int bnd = 0; bnd < nBound; ++bnd)
						{
							// See above for explanation of curIdx value
							const int curIdx = strideParLiquid() - comp + offsetBoundComp()[comp] + bnd;
							const ResidualType gradQ = (y[curIdx] - y[-strideParPoint() + curIdx]) / dr;
							
							*res += innerAreaPerVolume * static_cast<ParamType>(parSurfDiff[_boundOffset[comp] + bnd]) * invBetaP * gradQ;
						}
					}
				}

				res++;
			}

			// Solid phase contribution for quasi-stationary bound states
			if (cadet_unlikely(_hasSurfaceDiffusion && _hasDynamicReactions))
			{
				for (int bnd = 0; bnd < _strideBound; ++bnd, ++res, ++y)
				{
					// Skip quasi-stationary bound states
					if (_reqBinding[bnd])
						continue;

					// Add flow through outer surface
					// Note that this term vanishes for the most outer shell due to boundary conditions
					if (cadet_likely(par != _nParPoints - 1))
					{
						// Difference between two cell-centers
						const ParamType dr = static_cast<ParamType>(parCenterRadius[par + 1]) - static_cast<ParamType>(parCenterRadius[par]);

						const ResidualType gradQ = (y[strideParPoint()] - y[0]) / dr;

						*res -= outerAreaPerVolume * static_cast<ParamType>(parSurfDiff[bnd]) * gradQ;
						}

					// Add flow through inner surface
					// Note that this term vanishes for the most inner shell due to boundary conditions
					if (cadet_likely(par != 0))
					{
						// Difference between two cell-centers
						const ParamType dr = static_cast<ParamType>(parCenterRadius[par]) - static_cast<ParamType>(parCenterRadius[par - 1]);

						const ResidualType gradQ = (y[0] - y[-strideParPoint()]) / dr;

						*res += innerAreaPerVolume * static_cast<ParamType>(parSurfDiff[bnd]) * gradQ;
					}
				}
			}
			else
			{
				// Advance pointers over solid phase
				res += _strideBound;
				y += _strideBound;
			}
		}

		/* Film diffusion */
		// note that bulk equation part is treated outside this operator; here we only handle the particle equation film diffusion

		const ParamType epsP = static_cast<ParamType>(_parPorosity);
		const ParamType outerAreaPerVolume = static_cast<ParamType>(_parOuterSurfAreaPerVolume[_nParPoints - 1]);
		const ParamType jacPF_val = -outerAreaPerVolume / epsP;
		const ParamType absOuterShellHalfRadius = 0.5 * static_cast<ParamType>(_deltaR[_nParPoints - 1]);

		// bead boundary condition in outer bead shell equation
		for (int comp = 0; comp < _nComp; ++comp)
		{
			const ParamType filmDiff_comp = static_cast<ParamType>(modifiedFilmDiffusion(secIdx, comp, colPos, velocity));

			// Discretized film diffusion kf for finite volumes (per component)
			ParamType kf_FV = 1.0;
			if (cadet_likely(_boundaryOrderFV == 2))
				kf_FV = 1.0 / (absOuterShellHalfRadius * filmDiff_comp / epsP / static_cast<ParamType>(_poreAccessFactor[comp]) / static_cast<ParamType>(parDiff[comp]) + 1.0);

			ResidualType flux = kf_FV * filmDiff_comp * (yBulk[comp * strideBulkComp()] - yPar[(_nParPoints - 1) * strideParPoint() + comp]);
			resPar[(_nParPoints - 1) * strideParPoint() + comp] += jacPF_val / static_cast<ParamType>(_poreAccessFactor[comp]) * flux;
		}

		// Add surface diffusion contribution separately
		if (cadet_unlikely(_hasSurfaceDiffusion && _hasReqReactions && (_nParPoints > 1)))
		{
			active const* const parSurfDiff = getSectionDependentSlice(_parSurfDiffusion, _strideBound, secIdx);
			active const* const parCenterRadius = _parCenterRadius.data();

			const ParamType dr = static_cast<ParamType>(parCenterRadius[_nParPoints - 1]) - static_cast<ParamType>(parCenterRadius[_nParPoints - 2]);

			for (int comp = 0; comp < _nComp; ++comp)
			{
				// Recalculate kf_FV for surface diffusion (per component); use the same
				// FILM_DIFFUSION_DEP-modified value as the boundary condition above.
				const ParamType filmDiff_comp = static_cast<ParamType>(modifiedFilmDiffusion(secIdx, comp, colPos, velocity));
				const ParamType kf_FV = (1.0 - static_cast<ParamType>(_parPorosity)) / (1.0 + epsP * static_cast<ParamType>(_poreAccessFactor[comp]) * static_cast<ParamType>(parDiff[comp]) / (absOuterShellHalfRadius * filmDiff_comp));

				const unsigned int nBound = _nBound[comp];
				ResidualType surfFlux = 0.0;

				for (int bnd = 0; bnd < nBound; ++bnd)
				{
					const int idxBnd = offsetBoundComp()[comp] + bnd;
					if (!_reqBinding[idxBnd])
						continue;

					const int curIdx = strideParLiquid() + idxBnd;
					const ResidualType gradQ = (yPar[(_nParPoints - 1) * strideParPoint() + curIdx] - yPar[(_nParPoints - 2) * strideParPoint() + curIdx]) / dr;
					surfFlux += kf_FV * static_cast<ParamType>(parSurfDiff[idxBnd]) * gradQ;
				}

				resPar[(_nParPoints - 1) * strideParPoint() + comp] += jacPF_val / static_cast<ParamType>(_poreAccessFactor[comp]) * surfFlux;

				// The same flux leaves the bulk phase, so it is handed to the owning particle model,
				// which adds it to the bulk equation with the prefactor of the film transfer term
				if (surfDiffFilmFlux)
					surfDiffFilmFlux[comp] += surfFlux;
			}
		}

		return 0;
	}

	// ==========================================================================================================================================================  //
	// ========================================						FV particle Jacobian							=============================================  //
	// ==========================================================================================================================================================  //
	
	/**
	 * @brief calculates the bandwidth of the banded particle Jaocbian structure and returns an approximate (>=) number of Jaocbian entries
	 */
	int ParticleDiffusionOperatorFV::particleJacobianBandwidth(unsigned int& lowerBandwidth, unsigned int& upperBandwidth) const
	{
		// Base case: No surface diffusion -> Need to reach same element in previous and next cell
		const unsigned int cellSize = _nComp + _strideBound;
		lowerBandwidth = 2 * cellSize;
		upperBandwidth = 2 * cellSize;

		return _nParPoints * strideParPoint() * (lowerBandwidth + 1 + upperBandwidth);
	}

	/**
	 * @brief calculates the particle dispersion jacobian Pattern, including entries for the dependence of particle entries on bulk entries through film diffusion boundary condition
	 * @details Does NOT add film diffusion entries for the dependence of bulk conc. on particle conc.
	*/
	void ParticleDiffusionOperatorFV::setParticleJacobianPattern(std::vector<ParticleDiffusionOperatorFV::T>& tripletList, unsigned int offsetPar, unsigned int offsetBulk, unsigned int colNode, unsigned int secIdx, const bulkFilmTransfer& bulkFilm)
	{
		/* particle binding and diffusion entries */
		
		unsigned int lowerBandwidth = 0;
		unsigned int upperBandwidth = 0;
		particleJacobianBandwidth(lowerBandwidth, upperBandwidth);

		for (int parEntry = 0; parEntry < strideParBlock(); parEntry++)
		{
			const int localOffset = offsetPar + parEntry;

			for (int band = 0; band < lowerBandwidth + strideParPoint() + upperBandwidth; band++)
			{
				if (offsetPar > localOffset - lowerBandwidth + band || localOffset - lowerBandwidth + band >= offsetPar + strideParBlock()) // stay within particle block
					continue;

				tripletList.push_back(T(localOffset, localOffset - lowerBandwidth + band, 0.0));
			}
		}

		/* film diffusion entries */
		
		for (int comp = 0; comp < _nComp; comp++)
		{
			// cb on cp dependence through source term
			// The bulk side operator may spread this flux over further discrete points, see bulkFilmTransfer
			for (int k = 0; k < bulkFilm.stencilSize; ++k)
			{
				const int rowShift = bulkFilm.offsets ? bulkFilm.offset(colNode)[k] * bulkFilm.strideBulkPoint : 0;
				tripletList.push_back(Eigen::Triplet<double>(offsetBulk + rowShift + comp, offsetPar + strideParBlock() - strideParPoint() + comp, 0.0));
			}

			// cp on cb dependence through BC
			// row: add particle offset to current parType and particle, go to last cell and current cell and add component offset
			// col: add flux offset to current component, jump over previous cells and components
			tripletList.push_back(T(offsetPar + (_nParPoints - 1) * strideParPoint() + comp * strideParComp(),
				offsetBulk + comp,
				0.0));

			// cb on cs dependence through the surface diffusion part of the film flux, see calcFilmDiffJacobian().
			// The coefficient may be zero in some sections, so the pattern follows the structure of the term
			if (cadet_unlikely(_hasSurfaceDiffusion && _hasReqReactions && (_nParPoints > 1)))
			{
				for (int bnd = 0; bnd < _nBound[comp]; ++bnd)
				{
					const int idxBnd = offsetBoundComp()[comp] + bnd;
					if (!_reqBinding[idxBnd])
						continue;

					const int outerIdx = offsetPar + strideParBlock() - strideParPoint() + strideParLiquid() + idxBnd;

					for (int k = 0; k < bulkFilm.stencilSize; ++k)
					{
						const int rowShift = bulkFilm.offsets ? bulkFilm.offset(colNode)[k] * bulkFilm.strideBulkPoint : 0;
						tripletList.push_back(T(offsetBulk + rowShift + comp, outerIdx, 0.0));
						tripletList.push_back(T(offsetBulk + rowShift + comp, outerIdx - strideParPoint(), 0.0));
					}
				}
			}
		}
	}

	unsigned int ParticleDiffusionOperatorFV::jacobianNNZperParticle() const
	{
		// The bulk equation also sees the bound states of the two outer shells once the surface diffusion of
		// rapid-equilibrium bound states carries part of the film flux, see setParticleJacobianPattern()
		const int filmDiffNNZ = 2 * _nComp * (1 + 2) + 2 * _strideBound;

		return filmDiffNNZ + strideParPoint() * 3; // FV stencil: 3
	}
	/**
	 * @brief adds jacobian entries which have been overwritten by the binding kernel (only use for surface diffusion combined with kinetic binding)
	 * @details only adds the entries d RHS_i / d c^s_i, which lie on the diagonal
	 */
	int ParticleDiffusionOperatorFV::addSolidDiagonalFVentries(const int secIdx, linalg::BandedEigenSparseRowIterator& jacBase, const int* const reqBinding)
	{
		active const* const parSurfDiff = getSectionDependentSlice(_parSurfDiffusion, _strideBound, secIdx);

		// Get jacobian iterator at first solid entry of first particle of current type
		linalg::BandedEigenSparseRowIterator jac = jacBase + strideParLiquid();

		// Temporary pointers for geometry
		active const* const outerSurfPerVol = _parOuterSurfAreaPerVolume.data();
		active const* const innerSurfPerVol = _parInnerSurfAreaPerVolume.data();
		active const* const parCenterRadius = _parCenterRadius.data();

		// Loop over particle cells
		for (int par = 0; par < _nParPoints; ++par)
		{
			const double outerAreaPerVolume = static_cast<double>(outerSurfPerVol[par]);
			const double innerAreaPerVolume = static_cast<double>(innerSurfPerVol[par]);

			// Loop over solid states in this particle shell
			for (int bnd = 0; bnd < _strideBound; ++bnd, ++jac)
			{
				// Skip quasi-stationary bound states
				if (reqBinding[bnd])
					continue;

				// Add flow through outer surface
				// Note that this term vanishes for the most outer shell due to boundary conditions
				if (cadet_likely(par != _nParPoints - 1))
				{
					const double dr = static_cast<double>(parCenterRadius[par + 1]) - static_cast<double>(parCenterRadius[par]);
					jac[0] += outerAreaPerVolume * static_cast<double>(parSurfDiff[bnd]) / dr; // dres / dq_i^(p,j)
				}

				// Add flow through inner surface
				// Note that this term vanishes for the most inner shell due to boundary conditions
				if (cadet_likely(par != 0))
				{
					const double dr = static_cast<double>(parCenterRadius[par]) - static_cast<double>(parCenterRadius[par - 1]);
					jac[0] += innerAreaPerVolume * static_cast<double>(parSurfDiff[bnd]) / dr; // dres / dq_i^(p,j)
				}
			}

			// Move from first liquid row of next particle to its first solid row
			if (par != _nParPoints - 1)
				jac += strideParLiquid();
		}

		return 1;
	}
	/**
	 * @brief adds the analytically calculated static (per section) particle diffusion Jacobian
	 * @return 1 if jacobain calculation fits the predefined pattern of the jacobian, 0 if not.
	 */
	int ParticleDiffusionOperatorFV::calcParticleDiffJacobian(const int secIdx, const int colNode, const int offsetLocalCp, Eigen::SparseMatrix<double, RowMajor>& globalJac)
	{
		// Prepare parameters
		const active* const parDiff = getSectionDependentSlice(_parDiffusion, _nComp, secIdx);
		const active* const  parSurfDiff = getSectionDependentSlice(_parSurfDiffusion, _strideBound, secIdx);

		linalg::BandedEigenSparseRowIterator jacIt(globalJac, offsetLocalCp); // row iterator starting at first cell, first component

		// get temporary pointer to move through for particle diffusion
		active const* const outerSurfPerVol = _parOuterSurfAreaPerVolume.data();
		active const* const innerSurfPerVol = _parInnerSurfAreaPerVolume.data();
		active const* const parCenterRadius = _parCenterRadius.data();

		// Loop over particle cells
		for (int par = 0; par < _nParPoints; ++par)
		{
			// Geometry
			const double outerAreaPerVolume = static_cast<double>(outerSurfPerVol[par]);
			const double innerAreaPerVolume = static_cast<double>(innerSurfPerVol[par]);

			// Mobile phase
			for (int comp = 0; comp < _nComp; ++comp, ++jacIt)
			{
				const unsigned int nBound = _nBound[comp];

				//// Jacobian was reset to zero before this function call
				//jacIt[0] = 0.0;
				//if (cadet_likely(par != _nParPoints - 1))
				//	jacIt[strideParPoint()] = 0.0;
				//if (cadet_likely(par != 0))
				//	jacIt[-strideParPoint()] = 0.0;

				//if (cadet_unlikely(_hasSurfaceDiffusion))
				//{
				//	for (int bnd = 0; bnd < nBound; ++bnd)
				//	{
				//		// curIdx: go back to beginning of liquid, jump over liquid, jump to current bound state
				//		const int curIdx = strideParLiquid() - comp + offsetBoundComp()[comp] + bnd;

				//		jacIt[curIdx] = 0.0;
				//		if (cadet_likely(par != _nParPoints - 1))
				//			jacIt[strideParPoint() + curIdx] = 0.0;
				//		if (cadet_likely(par != 0))
				//			jacIt[-strideParPoint() + curIdx] = 0.0;
				//	}
				//}

				const double invBetaP = (1.0 - static_cast<double>(_parPorosity)) / (static_cast<double>(_poreAccessFactor[comp]) * static_cast<double>(_parPorosity));
				const double dp = static_cast<double>(parDiff[comp]);

				// Add flow through outer surface
				// Note that inflow boundary conditions are handled in residualFlux().
				if (cadet_likely(par != _nParPoints - 1))
				{
					const double ouApV = static_cast<double>(outerAreaPerVolume);
					const double dr = static_cast<double>(parCenterRadius[par + 1]) - static_cast<double>(parCenterRadius[par]);
					const double ldr = static_cast<double>(dr);

					// Liquid phase
					jacIt[0] += ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
					jacIt[strideParPoint()] += -ouApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j+1)

					// Solid phase
					if (cadet_unlikely(_hasSurfaceDiffusion))
					{
						const double localInvBetaP = static_cast<double>(invBetaP);

						// Solid phase
						for (int bnd = 0; bnd < nBound; ++bnd)
						{
							// See above for explanation of curIdx value
							const int curIdx = strideParLiquid() - comp + offsetBoundComp()[comp] + bnd;
							jacIt[curIdx] += ouApV * localInvBetaP * static_cast<double>(parSurfDiff[_boundOffset[comp] + bnd]) / ldr; // dres / dq_i^(p,j)
							jacIt[strideParPoint() + curIdx] += -ouApV * localInvBetaP * static_cast<double>(parSurfDiff[_boundOffset[comp] + bnd]) / ldr; // dres / dq_i^(p,j-1)
						}
					}
				}

				// Add flow through inner surface
				// Note that this term vanishes for the most inner shell due to boundary conditions
				if (cadet_likely(par != 0))
				{
					// Difference between two cell-centers
					const double dr = static_cast<double>(parCenterRadius[par]) - static_cast<double>(parCenterRadius[par - 1]);

					// Liquid phase
					const double inApV = static_cast<double>(innerAreaPerVolume);
					const double ldr = static_cast<double>(dr);

					jacIt[0] += inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j)
					jacIt[-strideParPoint()] += -inApV * static_cast<double>(dp) / ldr; // dres / dc_p,i^(p,j-1)

					// Solid phase
					if (cadet_unlikely(_hasSurfaceDiffusion))
					{
						const double localInvBetaP = static_cast<double>(invBetaP);

						for (unsigned int bnd = 0; bnd < nBound; ++bnd)
						{
							// See above for explanation of curIdx value
							const int curIdx = strideParLiquid() - comp + offsetBoundComp()[comp] + bnd;
							jacIt[curIdx] += inApV * localInvBetaP * static_cast<double>(parSurfDiff[_boundOffset[comp] + bnd]) / ldr; // dres / dq_i^(p,j)
							jacIt[-strideParPoint() + curIdx] += -inApV * localInvBetaP * static_cast<double>(parSurfDiff[_boundOffset[comp] + bnd]) / ldr; // dres / dq_i^(p,j-1)
						}
					}
				}
			}

			// Solid phase
			// The diagonal entries dres / dq_i^(p,j) are added by addSolidDiagonalFVentries() after the binding model has
			// written its rows, so that they are counted once whether or not the binding model overwrites them
			if (cadet_unlikely(_hasSurfaceDiffusion && _hasDynamicReactions))
			{
				for (int bnd = 0; bnd < _strideBound; ++bnd, ++jacIt)
				{
					// Skip quasi-stationary bound states
					if (_reqBinding[bnd])
						continue;

					// Add flow through outer surface
					// Note that this term vanishes for the most outer shell due to boundary conditions
					if (cadet_likely(par != _nParPoints - 1))
					{
						// Difference between two cell-centers
						const double dr = static_cast<double>(parCenterRadius[par + 1]) - static_cast<double>(parCenterRadius[par]);
						const double ouApV = static_cast<double>(outerAreaPerVolume);
						const double ldr = static_cast<double>(dr);

						jacIt[strideParPoint()] += -ouApV * static_cast<double>(parSurfDiff[bnd]) / ldr; // dres / dq_i^(p,j-1)
					}

					// Add flow through inner surface
					// Note that this term vanishes for the most inner shell due to boundary conditions
					if (cadet_likely(par != 0))
					{
						// Difference between two cell-centers
						const double dr = static_cast<double>(parCenterRadius[par]) - static_cast<double>(parCenterRadius[par - 1]);
						const double inApV = static_cast<double>(innerAreaPerVolume);
						const double ldr = static_cast<double>(dr);

						jacIt[-strideParPoint()] += -inApV * static_cast<double>(parSurfDiff[bnd]) / ldr; // dres / dq_i^(p,j-1)
					}
				}
			}
			else
			{
				// Advance over solid phase
				jacIt += _strideBound;
			}
		}

		return 1;
	}

	int ParticleDiffusionOperatorFV::calcFilmDiffJacobian(unsigned int secIdx, const int offsetCp, const int offsetC, const int nBulkPoints, const int nParType, const bulkFilmTransfer& bulkFilm, const active* const parTypeVolFrac, const active* const pointVelocity, Eigen::SparseMatrix<double, RowMajor>& globalJac, bool outliersOnly)
	{
		// Ordering of diffusion:
		// sec0type0comp0, sec0type0comp1, sec0type0comp2, sec0type1comp0, sec0type1comp1, sec0type1comp2,
		// sec1type0comp0, sec1type0comp1, sec1type0comp2, sec1type1comp0, sec1type1comp1, sec1type1comp2, ...
		active const* const parDiff = getSectionDependentSlice(_parDiffusion, _nComp, secIdx);
		const double epsP = static_cast<double>(_parPorosity);
		const double outerAreaPerVolume = static_cast<double>(_parOuterSurfAreaPerVolume[_nParPoints - 1]);
		const double jacPF_val = -outerAreaPerVolume / epsP;

		linalg::BandedEigenSparseRowIterator jacCl(globalJac, offsetC);
		linalg::BandedEigenSparseRowIterator jacCp(globalJac, offsetCp + (_nParPoints - 1) * strideParPoint()); // iterator at the outer particle boundary

		for (int blk = 0; blk < nBulkPoints; blk++)
		{
			// An axially varying COL_POROSITY is rejected for the FV discretization, so the bulk side
			// operator is always node local here.
			int const* const bulkOffset = bulkFilm.offsets ? bulkFilm.offset(blk) : nullptr;

			// FILM_DIFFUSION_DEP is evaluated pointwise at this bulk point's local velocity
			// (mass-lumped, same fidelity as FV's own midpoint-rule approximation of this term).
			// Position is a no-op for the only supported dependency (POWER_LAW), which only uses velocity.
			for (int comp = 0; comp < _nComp; comp++, ++jacCp, ++jacCl) {
				const active filmDiff_comp = modifiedFilmDiffusion(secIdx, comp, ColumnPosition{ 0.0, 0.0, 0.0 }, pointVelocity[blk]);

				// Discretized film diffusion kf for finite volumes (per component)
				double kf_FV = 0.0;
				if (cadet_likely(_boundaryOrderFV == 2))
				{
					const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_deltaR[_nParPoints - 1]);
					kf_FV = 1.0 / (absOuterShellHalfRadius / epsP / static_cast<double>(_poreAccessFactor[comp]) / static_cast<double>(parDiff[comp]) + 1.0 / static_cast<double>(filmDiff_comp));
				}
				else
				{
					kf_FV = static_cast<double>(filmDiff_comp);
				}

				active const* const bulkWeight = bulkFilm.weight(blk, comp);

				for (int k = 0; k < bulkFilm.stencilSize; ++k)
				{
					// The weight takes the place of the plain prefactor in the product, so that the node local
					// operator reproduces the unweighted term bit for bit
					const double weightedFlux = kf_FV * static_cast<double>(bulkWeight[k])
						* _parGeomSurfToVol / static_cast<double>(_parRadius)
						* static_cast<double>(parTypeVolFrac[_parTypeIdx + blk * nParType]);
					const int rowShift = bulkOffset ? bulkOffset[k] * bulkFilm.strideBulkPoint : 0;

					if (rowShift == 0)
					{
						// Cb on Cb entries (added since these entries are also touched by bulk jacobian)
						if (!outliersOnly)
							jacCl[0] += weightedFlux;
						// Cb on Cp entries
						jacCl[jacCp.row() - jacCl.row()] = -weightedFlux;
					}
					else
					{
						linalg::BandedEigenSparseRowIterator jacClk(globalJac, jacCl.row() + rowShift);

						if (!outliersOnly)
							jacClk[jacCl.row() - jacClk.row()] += weightedFlux;
						jacClk[jacCp.row() - jacClk.row()] = -weightedFlux;
					}
				}

				// Cp on Cb entry
				jacCp[jacCl.row() - jacCp.row()] = kf_FV * jacPF_val / static_cast<double>(_poreAccessFactor[comp]);

				// Cp on Cp entry
				if (!outliersOnly)
					jacCp[0] -= kf_FV * jacPF_val / static_cast<double>(_poreAccessFactor[comp]);

				// Cp on Cs and Cb on Cs entries
				if (cadet_unlikely(_hasSurfaceDiffusion && _hasReqReactions && (_nParPoints > 1)))
				{
					// Ordering of particle surface diffusion:
					// bnd0comp0, bnd1comp0, bnd0comp1, bnd1comp1, bnd0comp2, bnd1comp2
					active const* const parSurfDiff = getSectionDependentSlice(_parSurfDiffusion, _strideBound, secIdx);
					active const* const parCenterRadius = _parCenterRadius.data();
					const double absOuterShellHalfRadius = 0.5 * static_cast<double>(_deltaR[_nParPoints - 1]);

					kf_FV = (1.0 - static_cast<double>(_parPorosity)) / (1.0 + epsP * static_cast<double>(_poreAccessFactor[comp]) * static_cast<double>(parDiff[comp]) / (absOuterShellHalfRadius * static_cast<double>(filmDiff_comp)));

					const double dr = static_cast<double>(parCenterRadius[_nParPoints - 1]) - static_cast<double>(parCenterRadius[_nParPoints - 2]);

					for (int i = 0; i < _nBound[comp]; ++i)
					{
						const int idxBnd = offsetBoundComp()[comp] + i;

						// Skip quasi-stationary bound states
						if (!_reqBinding[idxBnd])
							continue;

						const double surfFlux = kf_FV * static_cast<double>(parSurfDiff[idxBnd]) / dr;
						const double v = surfFlux * jacPF_val / static_cast<double>(_poreAccessFactor[comp]);
						const int curIdx = strideParLiquid() - comp + idxBnd;

						// Cp on Cs entries
						// The residual adds jacPF_val / poreAccessFactor * kf_FV * parSurfDiff * (q^(p,j) - q^(p,j-1)) / dr
						// to the outer shell liquid equation, see residualImpl(), so the derivative with respect to the
						// outer bound state carries the sign of v and the one of the next inner bound state the opposite
						//
						// Both of these entries lie inside the particle block, which the AD Jacobian reads from its
						// own dedicated directions, so they must not be added on top of it, see outliersOnly.
						if (!outliersOnly)
						{
							jacCp[curIdx] += v;
							jacCp[curIdx - strideParPoint()] -= v;
						}

						// Cb on Cs entries
						// The very same flux leaves the bulk phase, see residualImpl() and the particle model, and
						// these entries lie outside the particle block, so they are written in either case
						for (int k = 0; k < bulkFilm.stencilSize; ++k)
						{
							const double w = surfFlux * static_cast<double>(bulkWeight[k])
								* _parGeomSurfToVol / static_cast<double>(_parRadius)
								* static_cast<double>(parTypeVolFrac[_parTypeIdx + blk * nParType]);
							const int rowShift = bulkOffset ? bulkOffset[k] * bulkFilm.strideBulkPoint : 0;

							linalg::BandedEigenSparseRowIterator jacClk(globalJac, jacCl.row() + rowShift);
							jacClk[jacCp.row() + curIdx - jacClk.row()] = w;
							jacClk[jacCp.row() + curIdx - strideParPoint() - jacClk.row()] = -w;
						}
					}
				}
			}

			if (blk < nBulkPoints - 1) // go to last cell of next particle block
				jacCp += _strideBound + (_nParPoints - 1) * strideParPoint();
		}

		return 1;
	}

	bool ParticleDiffusionOperatorFV::setSensitiveParameter(std::unordered_set<active*>& sensParams, const ParameterId& pId, unsigned int adDirection, double adValue)
	{
		return ParticleDiffusionOperatorBase::setSensitiveParameter(sensParams, pId, adDirection, adValue);
	}

}  // namespace parts

}  // namespace model

}  // namespace cadet
