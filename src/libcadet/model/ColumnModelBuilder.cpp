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
 
 #include "model/particle/ParticleModel.hpp"
#include "model/ColumnModel1D.hpp"
#include "model/StirredTankModel.hpp"
#ifdef ENABLE_2D_MODELS
	#include "model/ColumnModel2D.hpp"
	#include "model/GeneralRateModel2DFV.hpp"
#endif
#include "model/LumpedRateModelWithoutPores.hpp"
#include "model/LumpedRateModelWithPoresFV.hpp"
#include "model/GeneralRateModelFV.hpp"
#include "CompileTimeConfig.hpp"
#include "LoggingUtils.hpp"
#include "Logging.hpp"


namespace cadet
{
namespace model
{

#ifdef ENABLE_2D_MODELS
	IUnitOperation* select2DColumnUnitOperation(UnitOpIdx uoId, IParameterProvider& paramProvider)
	{
		// The two dimensional bulk is resolved on a cylinder alone, but the field is stated so that
		// every column unit carries the same geometry description
		const std::string colGeometry = paramProvider.getString("GEOMETRY");
		if (colGeometry != "CYLINDER")
			throw InvalidParameterException("Column geometry " + colGeometry + " is not available for SPATIAL_RESOLUTION_BULK = 2D, which only supports CYLINDER, but was specified for unit " + std::to_string(uoId));

		paramProvider.pushScope("discretization");
		const std::string discName = paramProvider.getString("SPATIAL_METHOD");
		paramProvider.popScope(); // discretization

		if (discName == "DG")
			return new ColumnModel2D(uoId);
		else if (discName == "FV")
		{
			paramProvider.pushScope("particle_type_000");
			const bool filmDiffusion = paramProvider.getBool("HAS_FILM_DIFFUSION");
			const bool poreDiffusion = paramProvider.exists("HAS_PORE_DIFFUSION") ? paramProvider.getBool("HAS_PORE_DIFFUSION") : false;
			const bool surfaceDiffusion = paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false;
			paramProvider.popScope();

			const std::string particleType = ParticleModel(filmDiffusion, poreDiffusion, surfaceDiffusion).getParticleTransportType();

			if (particleType == "GENERAL_RATE_PARTICLE")
				return new GeneralRateModel2DFV(uoId);
			else
				LOG(Error) << "This particle Type (check HAS_FILM_DIFFUSION, HAS_PORE_DIFFUSION, HAS_SURFACE_DIFFUSION) is not implemented for FV discretization of the bulk phase, but was specified as such for unit " << uoId;
		}
		else
			LOG(Error) << "Unknown bulk discretization type " << discName << " for unit " << uoId;

		return nullptr;
	}
#endif

	/**
	 * @brief Determines whether the bulk porosity varies along the column
	 * @details The porosity -- COL_POROSITY, or TOTAL_POROSITY for the lumped rate model without
	 *          pores -- may be given as a single value or as a profile with one entry per discrete
	 *          bulk point. A profile turns the weight of the transport operator from the geometric
	 *          cross section area A(x) into the flow through area eps(x) A(x), which none of the
	 *          operators with a baked-in analytic weight can represent. It is therefore routed to
	 *          the variable coefficient operator, independently of GEOMETRY: the bulk porosity may
	 *          vary for every geometry, not only for the user prescribed cross section, which used
	 *          to be the only way to express it.
	 */
	bool hasAxiallyVaryingColumnPorosity(IParameterProvider& paramProvider)
	{
		for (const std::string field : { "COL_POROSITY", "TOTAL_POROSITY" })
		{
			if (paramProvider.exists(field) && paramProvider.isArray(field) && (paramProvider.numElements(field) > 1))
				return true;
		}

		return false;
	}

	/*
	 * @brief Selects the stirred tank unit operation and rejects particle type combinations it cannot hold
	 * @details One unit operation covers the well mixed vessel with and without particles. Particles in rapid
	 *		   equilibrium with the bulk liquid have no liquid phase of their own, which gives the tank a
	 *		   different state layout, so they must not be mixed with particle types that have pores.
	 */
	IUnitOperation* buildStirredTankUnitOperation(UnitOpIdx uoId, IParameterProvider& paramProvider, bool requireConstantVolume)
	{
		const int nParType = paramProvider.exists("NPARTYPE") ? paramProvider.getInt("NPARTYPE") : 0;

		if (nParType < 0)
			throw InvalidParameterException("Number of particle types must be >= 0 for unit " + std::to_string(uoId));

		if (nParType == 0)
			return new StirredTankModel(uoId, requireConstantVolume);

		// Determine the particle transport type of every particle type
		bool anyEquilibrium = false;
		bool allEquilibrium = true;

		for (int parType = 0; parType < nParType; ++parType)
		{
			const std::string parGroup = "particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType);

			if (!paramProvider.exists(parGroup))
				throw InvalidParameterException("Group " + parGroup + " is missing for unit " + std::to_string(uoId));

			paramProvider.pushScope(parGroup);

			// The field that decides between rapid equilibrium and a particle liquid phase changes the
			// state layout of the whole unit operation, so it is stated rather than defaulted
			if (!paramProvider.exists("HAS_FILM_DIFFUSION"))
				throw InvalidParameterException("The required parameter \"HAS_FILM_DIFFUSION\" was not found in particle type " + std::to_string(parType) + " of unit " + std::to_string(uoId));

			const bool filmDiffusion = paramProvider.getBool("HAS_FILM_DIFFUSION");
			const bool poreDiffusion = paramProvider.exists("HAS_PORE_DIFFUSION") ? paramProvider.getBool("HAS_PORE_DIFFUSION") : false;
			const bool surfaceDiffusion = paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false;

			paramProvider.popScope(); // particle_type_xxx

			const bool isEquilibrium = ParticleModel(filmDiffusion, poreDiffusion, surfaceDiffusion).getParticleTransportType() == "LIQUID_EQUILIBRIUM_PARTICLE";

			anyEquilibrium = anyEquilibrium || isEquilibrium;
			allEquilibrium = allEquilibrium && isEquilibrium;
		}

		if (anyEquilibrium && !allEquilibrium)
			throw InvalidParameterException("Particle types in rapid equilibrium with the bulk liquid must not be mixed with other particle types in unit " + std::to_string(uoId));

		return new StirredTankModel(uoId, requireConstantVolume);
	}

	/*
	 * @brief Selects the well mixed vessel that UNIT_TYPE = STIRRED_TANK asks for
	 */
	IUnitOperation* selectStirredTankUnitOperation(UnitOpIdx uoId, IParameterProvider& paramProvider)
	{
		return buildStirredTankUnitOperation(uoId, paramProvider, false);
	}

	/*
	 * @brief Checks that every particle type matches the particle model the unit type names
	 * @details GENERAL_RATE_MODEL, LUMPED_RATE_MODEL_WITH_PORES and LUMPED_RATE_MODEL_WITHOUT_PORES
	 *		   are shorthands for a one dimensional COLUMN that carries one particular particle model.
	 *		   The particle model itself is described by the HAS_FILM_DIFFUSION, HAS_PORE_DIFFUSION and
	 *		   HAS_SURFACE_DIFFUSION flags of each particle type, so the name is a statement about
	 *		   those flags that is checked here rather than a second way of setting them.
	 */
	void checkParticleModelOfModelName(UnitOpIdx uoId, IParameterProvider& paramProvider, const std::string& uoType)
	{
		std::string expected;
		if (uoType == "GENERAL_RATE_MODEL")
			expected = "GENERAL_RATE_PARTICLE";
		else if (uoType == "LUMPED_RATE_MODEL_WITH_PORES")
			expected = "HOMOGENEOUS_PARTICLE";
		else if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
			expected = "LIQUID_EQUILIBRIUM_PARTICLE";
		else
			return;

		const int nParType = paramProvider.getInt("NPARTYPE");

		for (int parType = 0; parType < nParType; ++parType)
		{
			const std::string parGroup = "particle_type_" + std::string(3 - std::to_string(parType).length(), '0') + std::to_string(parType);

			if (!paramProvider.exists(parGroup))
				throw InvalidParameterException("Unit type was specified as " + uoType + ", but group " + parGroup + " is missing for unit " + std::to_string(uoId));

			paramProvider.pushScope(parGroup);

			// The flags default to the particle model the name asks for, so a particle type that
			// states none of them is consistent with any of the three names
			const bool filmDiffusion = paramProvider.exists("HAS_FILM_DIFFUSION") ? paramProvider.getBool("HAS_FILM_DIFFUSION") : (expected != "LIQUID_EQUILIBRIUM_PARTICLE");
			const bool poreDiffusion = paramProvider.exists("HAS_PORE_DIFFUSION") ? paramProvider.getBool("HAS_PORE_DIFFUSION") : (expected == "GENERAL_RATE_PARTICLE");
			const bool surfaceDiffusion = paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false;

			paramProvider.popScope(); // particle_type_xxx

			const std::string particleType = ParticleModel(filmDiffusion, poreDiffusion, surfaceDiffusion).getParticleTransportType();

			if (particleType != expected)
				throw InvalidParameterException("Unit type was specified as " + uoType + ", which requires " + expected + ", but particle type " + std::to_string(parType) + " of unit " + std::to_string(uoId) + " is a " + particleType + " (check HAS_FILM_DIFFUSION, HAS_PORE_DIFFUSION and HAS_SURFACE_DIFFUSION)");
		}
	}

	/*
	 * @brief Selects the appropriate column unit operation based on the given parameters
	 * @details We have different unit operation types based on: numerical discretization, particle model, column geometry and spatial resolution of the column.
	 *		   We have a total of 3 different column geometries (axial, radial, frustum) and 2 different bulk discretization methods (FV, DG) and 3 different particle models (EPM, LRMP, GRM).
	 *		   Some combinations yield the same unit operation due to various generalizations.
	 */
	IUnitOperation* selectColumnUnitOperation(UnitOpIdx uoId, IParameterProvider& paramProvider)
	{
		std::string uoType = paramProvider.getString("UNIT_TYPE");

		// The spatial resolution of the bulk is a property of the generic column. The three model
		// names are shorthands for a one dimensional column whose particle model they additionally
		// check, so they do not carry the field.
		std::string resolution = "1D";

		if (uoType == "COLUMN")
		{
			if (paramProvider.exists("SPATIAL_RESOLUTION_BULK"))
				resolution = paramProvider.getString("SPATIAL_RESOLUTION_BULK");
		}
		else if (paramProvider.exists("SPATIAL_RESOLUTION_BULK"))
			throw InvalidParameterException("Field SPATIAL_RESOLUTION_BULK is only available for UNIT_TYPE = COLUMN, but was specified for unit " + std::to_string(uoId) + " of type " + uoType);

		if (resolution == "0D")
		{
			// A bulk without spatial resolution is a well mixed vessel. Its volume follows from the
			// column geometry rather than from the net flow rate, so the variable volume vessel is
			// out of reach here and STIRRED_TANK is the unit type that offers it.
			return buildStirredTankUnitOperation(uoId, paramProvider, true);
		}

		if (resolution == "3D")
			throw InvalidParameterException("SPATIAL_RESOLUTION_BULK = 3D is not implemented, but was specified for unit " + std::to_string(uoId));

		if (!(resolution == "1D" || resolution == "2D"))
			throw InvalidParameterException("Unknown SPATIAL_RESOLUTION_BULK " + resolution + " for unit " + std::to_string(uoId) + " (known values are 0D, 1D, 2D)");

		if (resolution == "2D")
		{
#ifdef ENABLE_2D_MODELS
			return select2DColumnUnitOperation(uoId, paramProvider);
#else
			throw InvalidParameterException("SPATIAL_RESOLUTION_BULK = 2D was specified for unit " + std::to_string(uoId) + ", but this build of CADET was configured without the two dimensional models");
#endif
		}

		IUnitOperation* model = nullptr;

		std::string colGeometry = paramProvider.getString("GEOMETRY");

		if (!(colGeometry == "CYLINDER" || colGeometry == "CYLINDER_ANNULUS" || colGeometry == "CYLINDER_ANNULUS_WEDGE" || colGeometry == "CONICAL_FRUSTUM" || colGeometry == "USER_DEFINED"))
		{
			throw InvalidParameterException("Unsupported column geometry " + colGeometry + " was specified for unit " + std::to_string(uoId));
		}

		// The wedge is a cylinder annulus that spans only a fraction of the full circle, see
		// WEDGE_FRACTION. The same unit operations serve both, so the selection below only
		// distinguishes the annulus.
		if (colGeometry == "CYLINDER_ANNULUS_WEDGE")
			colGeometry = "CYLINDER_ANNULUS";

		// Has to be read before the discretization scope is entered, since COL_POROSITY lives in
		// the unit scope
		const bool varyingPorosity = hasAxiallyVaryingColumnPorosity(paramProvider);

		// The dedicated arrow-head FV unit operations (LRM, LRMP, GRM) discretize the particles with FV as well, i.e.
		// they cannot represent a particle discretization that differs from the bulk one. Determine the particle
		// discretization of general rate particles up front, so that a mixed bulk/particle discretization is routed
		// to the modular ColumnModel1D, which combines any bulk with any particle discretization.
		// Only general rate particles are spatially resolved, all other particle models ignore SPATIAL_METHOD.
		// A column whose particles hold no transport at all is solved by the unified unit operation
		// alone, so the arrow head optimization has nothing left to select for it, see below.
		bool withoutParticleTransport = (paramProvider.getInt("NPARTYPE") < 1) || (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES");

		std::string parDiscName = "FV";
		if (paramProvider.getInt("NPARTYPE") > 0 && paramProvider.exists("particle_type_000"))
		{
			paramProvider.pushScope("particle_type_000");

			const bool filmDiffusion = paramProvider.exists("HAS_FILM_DIFFUSION") ? paramProvider.getBool("HAS_FILM_DIFFUSION") : true;
			const bool poreDiffusion = paramProvider.exists("HAS_PORE_DIFFUSION") ? paramProvider.getBool("HAS_PORE_DIFFUSION") : false;
			const bool surfaceDiffusion = paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false;
			const bool generalRateParticle = (filmDiffusion && (poreDiffusion || surfaceDiffusion)) || uoType == "GENERAL_RATE_MODEL";

			if (!generalRateParticle && ParticleModel(filmDiffusion, poreDiffusion, surfaceDiffusion).getParticleTransportType() == "LIQUID_EQUILIBRIUM_PARTICLE")
				withoutParticleTransport = true;

			if (generalRateParticle && paramProvider.exists("discretization"))
			{
				paramProvider.pushScope("discretization");

				if (paramProvider.exists("SPATIAL_METHOD"))
					parDiscName = paramProvider.getString("SPATIAL_METHOD");

				paramProvider.popScope(); // discretization
			}

			paramProvider.popScope(); // particle_type_000
		}

		paramProvider.pushScope("discretization");
		
		const std::string discName = paramProvider.getString("SPATIAL_METHOD");

		// The smoothly varying cross section is prescribed at the DG nodes and thus has no FV counterpart
		if (colGeometry == "USER_DEFINED" && discName != "DG")
		{
			throw InvalidParameterException("Column geometry USER_DEFINED is only available for DG discretization but " + discName + " was specified for unit " + std::to_string(uoId));
		}

		// Like the user prescribed cross section, a varying porosity is given at the DG nodes and
		// only the variable coefficient DG operator can represent it
		if (varyingPorosity && discName != "DG")
		{
			throw InvalidParameterException("An axially varying bulk porosity is only available for DG discretization but " + discName + " was specified for unit " + std::to_string(uoId));
		}

		// ARROW_HEAD_OPTIMIZATION defaults to true for FV bulk and FV particle discretization, preserving the
		// existing block-structured (arrow-head) Jacobian solver in the dedicated FV unit operation classes.
		// Set it to false to route FV through ColumnModel1D (global sparse solver).
		// A column without particle transport has no dedicated unit operation left to select, so the field
		// is ignored there rather than rejected, which keeps an input file written for either route valid.
		const bool arrowHeadOpt = !withoutParticleTransport
			&& (paramProvider.exists("FV_ARROW_HEAD_OPTIMIZATION")
				? paramProvider.getBool("FV_ARROW_HEAD_OPTIMIZATION")
				: (discName == "FV" && parDiscName == "FV"));

		if (arrowHeadOpt && discName != "FV")
		{
			throw InvalidParameterException("FV_ARROW_HEAD_OPTIMIZATION is only available for FV discretization but " + discName + " was specifiedfor unit " + std::to_string(uoId));
		}

		if (arrowHeadOpt && parDiscName != "FV")
		{
			throw InvalidParameterException("FV_ARROW_HEAD_OPTIMIZATION requires FV discretization of the particles but " + parDiscName + " was specified for unit " + std::to_string(uoId));
		}

		bool axialCollocationDG = (colGeometry == "CYLINDER");
		if (discName == "DG")
		{
			// collocation DG default for axial flow, not implemented for other geometries
			if (paramProvider.exists("USE_COLLOCATION_DG"))
				axialCollocationDG = paramProvider.exists("USE_COLLOCATION_DG") ? paramProvider.getBool("USE_COLLOCATION_DG") : colGeometry == "CYLINDER";

			if (colGeometry != "CYLINDER" && axialCollocationDG)
			{
				throw InvalidParameterException("USE_COLLOCATION_DG is only available for CYLINDER geometry but " + colGeometry + " was specified for unit " + std::to_string(uoId));
			}

			// The collocation operator bakes a constant coefficient into its operators and has no
			// place to put a porosity profile, so a varying porosity routes to the variable
			// coefficient operator even for the axial flow cylinder, which is the geometry the
			// collocation operator is the default for.
			if (varyingPorosity)
			{
				if (paramProvider.exists("USE_COLLOCATION_DG") && paramProvider.getBool("USE_COLLOCATION_DG"))
					throw InvalidParameterException("USE_COLLOCATION_DG is not available for an axially varying bulk porosity, which was specified for unit " + std::to_string(uoId));

				axialCollocationDG = false;
			}
		}

		paramProvider.popScope(); // discretization

		if (uoType == "COLUMN")
		{
			if (paramProvider.getInt("NPARTYPE") > 0)
			{
				paramProvider.pushScope("particle_type_000");

				bool filmDiffusion = true;

				if (paramProvider.exists("HAS_FILM_DIFFUSION"))
					filmDiffusion = paramProvider.getBool("HAS_FILM_DIFFUSION");

				const bool poreDiffusion = paramProvider.exists("HAS_PORE_DIFFUSION") ? paramProvider.getBool("HAS_PORE_DIFFUSION") : false;
				const bool surfaceDiffusion = paramProvider.exists("HAS_SURFACE_DIFFUSION") ? paramProvider.getBool("HAS_SURFACE_DIFFUSION") : false;

				const std::string particleType = ParticleModel(filmDiffusion, poreDiffusion, surfaceDiffusion).getParticleTransportType();

				if (particleType == "LIQUID_EQUILIBRIUM_PARTICLE")
				{
					if (discName == "DG")
						model = axialCollocationDG ? createAxialLRMDG(uoId) : createVariableCrossSectionLRMDG(uoId);
					else if (discName == "FV")
					{
						if (colGeometry == "CYLINDER")
							model = createAxialLRMFVsparse(uoId);
						else if (colGeometry == "CYLINDER_ANNULUS")
							model = createRadialLRMFVsparse(uoId);
						else if (colGeometry == "CONICAL_FRUSTUM")
							model = createFrustumLRMFVsparse(uoId);
					}
					else
						LOG(Error) << "Unknown bulk discretization type " << discName << " for unit " << uoId;
				}
				else if (discName == "FV" && arrowHeadOpt)
				{
					if (particleType == "HOMOGENEOUS_PARTICLE")
					{
						if (colGeometry == "CYLINDER")
							model = createAxialLRMPFV(uoId);
						else if (colGeometry == "CYLINDER_ANNULUS")
							model = createRadialLRMPFV(uoId);
						else if (colGeometry == "CONICAL_FRUSTUM")
							model = createFrustumLRMPFV(uoId);
					}
					else if (particleType == "GENERAL_RATE_PARTICLE")
					{
						if (!arrowHeadOpt)
							LOG(Info) << "FV_ARROW_HEAD_OPTIMIZATION is set to false for a general rate model unit operation, probably resulting in a less efficient computation, we recommend using the arrow head optimization for the combination of FV and GRM";
						if (colGeometry == "CYLINDER")
							model = createAxialGRMFV(uoId);
						else if (colGeometry == "CYLINDER_ANNULUS")
							model = createRadialGRMFV(uoId);
						else if (colGeometry == "CONICAL_FRUSTUM")
							model = createFrustumGRMFV(uoId);
					}
				}
				else if (discName == "FV" && !arrowHeadOpt)
				{
					if (colGeometry == "CYLINDER")
						model = createAxialCol1DFV(uoId);
					else if (colGeometry == "CYLINDER_ANNULUS")
						model = createRadialCol1DFV(uoId);
					else if (colGeometry == "CONICAL_FRUSTUM")
						model = createFrustumCol1DFV(uoId);
				}
				else if (discName == "DG")
					model = axialCollocationDG ? createAxialCol1DDG(uoId) : createVariableCrossSectionCol1DDG(uoId);

				paramProvider.popScope();
			}
			else if (discName == "DG")
			{
				model = axialCollocationDG ? createAxialCol1DDG(uoId) : createVariableCrossSectionCol1DDG(uoId);
			}
			else if (discName == "FV")
			{
				if (colGeometry == "CYLINDER")
					model = createAxialCol1DFV(uoId);
				else if (colGeometry == "CYLINDER_ANNULUS")
					model = createRadialCol1DFV(uoId);
				else if (colGeometry == "CONICAL_FRUSTUM")
					model = createFrustumCol1DFV(uoId);
			}
			else
			{
				throw InvalidParameterException("Unknown bulk discretization type " + discName + " for unit " + std::to_string(uoId));
			}
		}
		else // the model names, which are a one dimensional COLUMN whose particle model they fix
		{
			if (paramProvider.getInt("NPARTYPE") < 1)
				throw InvalidParameterException("NPARTYPE must be at least 1 for unit operation " + uoType);

			checkParticleModelOfModelName(uoId, paramProvider, uoType);

			if (discName == "DG")
			{
				if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
					model = axialCollocationDG ? createAxialLRMDG(uoId) : createVariableCrossSectionLRMDG(uoId);
				else if (uoType == "LUMPED_RATE_MODEL_WITH_PORES" || uoType == "GENERAL_RATE_MODEL")
					model = axialCollocationDG ? createAxialCol1DDG(uoId) : createVariableCrossSectionCol1DDG(uoId);
			}
			else if (discName == "FV")
			{
				if(colGeometry == "CYLINDER")
				{
					if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
						model = createAxialLRMFVsparse(uoId);
					else if (uoType == "LUMPED_RATE_MODEL_WITH_PORES")
						model = arrowHeadOpt ? createAxialLRMPFV(uoId) : createAxialCol1DFV(uoId);
					else if (uoType == "GENERAL_RATE_MODEL")
						model = arrowHeadOpt ? createAxialGRMFV(uoId) : createAxialCol1DFV(uoId);
				}
				else if(colGeometry == "CYLINDER_ANNULUS")
				{
					if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
						model = createRadialLRMFVsparse(uoId);
					else if (uoType == "LUMPED_RATE_MODEL_WITH_PORES")
						model = arrowHeadOpt ? createRadialLRMPFV(uoId) : createRadialCol1DFV(uoId);
					else if (uoType == "GENERAL_RATE_MODEL")
						model = arrowHeadOpt ? createRadialGRMFV(uoId) : createRadialCol1DFV(uoId);
				}
				else if(colGeometry == "CONICAL_FRUSTUM")
				{
					if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
						model = createFrustumLRMFVsparse(uoId);
					else if (uoType == "LUMPED_RATE_MODEL_WITH_PORES")
						model = arrowHeadOpt ? createFrustumLRMPFV(uoId) : createFrustumCol1DFV(uoId);
					else if (uoType == "GENERAL_RATE_MODEL")
						model = arrowHeadOpt ? createFrustumGRMFV(uoId) : createFrustumCol1DFV(uoId);
				}
			}
			else
				LOG(Error) << "Unknown bulk discretization type " << discName << " for unit " << uoId;
		}

		return model;
	}

	void registerColumnModel(std::unordered_map<std::string, std::function<IUnitOperation* (UnitOpIdx, IParameterProvider&)>>& models)
	{
		// The interface names a unit operation by what it models, not by the class that ends up
		// solving it: which of the specialized classes serves a column follows from its geometry,
		// its discretization and its particle model, see selectColumnUnitOperation(). The
		// identifier() of those classes is their name in log messages, not an input value.
		models["STIRRED_TANK"] = selectStirredTankUnitOperation;

		models["COLUMN"] = selectColumnUnitOperation;

		// Shorthands for a one dimensional COLUMN that additionally check the particle model
		models["GENERAL_RATE_MODEL"] = selectColumnUnitOperation;
		models["LUMPED_RATE_MODEL_WITH_PORES"] = selectColumnUnitOperation;
		models["LUMPED_RATE_MODEL_WITHOUT_PORES"] = selectColumnUnitOperation;
	}

}  // namespace model

}  // namespace cadet