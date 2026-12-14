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

#include <json.hpp>
#include <string>
#include <cmath>

#include "common/JsonParameterProvider.hpp"

using json = nlohmann::json;

void getSpatialMethods(const std::string& spatialMethod, std::string& bulkMethod, std::string& parMethod)
{
	if (spatialMethod.size() == 2) {
		// Only one method specified, use for both
		if (spatialMethod == "DG" || spatialMethod == "FV") {
			bulkMethod = spatialMethod;
			parMethod = spatialMethod;
		}
		else
			throw std::invalid_argument("Unknown spatial method: " + spatialMethod);
	}
	else if (spatialMethod.size() == 4)
	{
		std::string bulkCandidate = spatialMethod.substr(0, 2);
		std::string parCandidate = spatialMethod.substr(2, 2);

		if ((bulkCandidate == "DG" || bulkCandidate == "FV") &&
			(parCandidate == "DG" || parCandidate == "FV")) {
			bulkMethod = bulkCandidate;
			parMethod = parCandidate;
		}
		else
			throw std::invalid_argument("Unknown spatial method: " + spatialMethod);
	}
	else
		throw std::invalid_argument("Invalid spatial method length: " + spatialMethod);
}

// Whether a test uoType tag such as COLUMN_MODEL_2D_GRM asks for a two dimensional bulk
bool isTwoDimensionalBulk(const std::string& uoType)
{
	return (uoType.find("_2D") != std::string::npos) || (uoType.find("2D_") != std::string::npos);
}

// The field that states how many cells the bulk holds along the flow path. A two dimensional
// bulk names the direction of each of its counts, a one dimensional one has only the one
const char* axialCellCount(const std::string& uoType)
{
	return isTwoDimensionalBulk(uoType) ? "AXIAL_NCOL" : "NCOL";
}

// Derives the UNIT_TYPE string from a test uoType tag such as RADIAL_COLUMN_MODEL_1D_GRM.
// The tags carry the geometry and the particle model, which the interface states through
// GEOMETRY and the particle group, so most of them map onto the generic column.
std::string columnUnitType(const std::string& uoType)
{
	if (uoType == "MULTI_CHANNEL_TRANSPORT")
		return "MULTICHANNEL";

	// The model names are shorthands for a one dimensional column, so a two dimensional bulk is
	// always the generic column
	if ((uoType.find("COLUMN_MODEL_") != std::string::npos) || isTwoDimensionalBulk(uoType))
		return "COLUMN";

	std::string type = uoType;
	if (type.compare(0, 7, "RADIAL_") == 0)
		type = type.substr(7);
	else if (type.compare(0, 8, "FRUSTUM_") == 0)
		type = type.substr(8);

	return type;
}

// Writes the unit type and, for a two dimensional bulk, the spatial resolution that goes with it
void setColumnUnitType(json& config, const std::string& uoType)
{
	config["UNIT_TYPE"] = columnUnitType(uoType);

	if (isTwoDimensionalBulk(uoType))
		config["SPATIAL_RESOLUTION_BULK"] = "2D";
}

json createColumnWithSMAJson(const std::string& uoType, const std::string& spatialMethod)
{
	std::string bulkMethod;
	std::string parMethod;
	getSpatialMethods(spatialMethod, bulkMethod, parMethod);

	json config;
	json particle;

	setColumnUnitType(config, uoType);
	config["NCOMP"] = 4;
	config["NPARTYPE"] = 1;
	if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
	{
		config["COL_DISPERSION_RADIAL"] = 1e-6;
		config["COL_DISPERSION_AXIAL"] = 5.75e-8;
	}
	else
		config["COL_DISPERSION"] = 5.75e-8;
	particle["FILM_DIFFUSION"] = { 6.9e-6, 6.9e-6, 6.9e-6, 6.9e-6 };
	particle["PORE_DIFFUSION"] = { 7e-10, 6.07e-11, 6.07e-11, 6.07e-11 };
	particle["SURFACE_DIFFUSION"] = { 0.0, 0.0, 0.0, 0.0 };
	particle["PAR_RADIUS"] = 4.5e-5;
	particle["PAR_POROSITY"] = 0.75;

	if (uoType == "MULTI_CHANNEL_TRANSPORT")
		config["NCHANNEL"] = 1;

	// Geometry
	// v = 5.75e-4, Q = 6.683738370512285e-8, eps = 0.37
	// -> A = Q / (v * eps) = 3.125e-4
	const double inletA = 0.000314159265358;
	const double pi = 3.14159265358979323846;
	if (uoType.substr(0, 6) == "RADIAL")
	{
		const double height = inletA / 2.0 / pi / 0.024; // assuming an outer radius of 0.024m, we get H = A / 2 / pi / r ~ 0.00208333
		config["GEOMETRY"] = "CYLINDER_ANNULUS";
		config["CYLINDER_HEIGHT"] = height;
		config["CROSS_SECTION_AREA_OUTER"] = inletA;
		config["CROSS_SECTION_AREA_INNER"] = height * 2.0 * pi * (0.024 - 0.014); // optional and only used to double-check the geometry
	}
	else if (uoType.substr(0, 7) == "FRUSTUM")
	{
		config["GEOMETRY"] = "CONICAL_FRUSTUM";
		config["CROSS_SECTION_AREA_LARGE_END"] = inletA;
		config["CROSS_SECTION_AREA_SMALL_END"] = inletA * 0.75;
	}
	else
	{
		config["GEOMETRY"] = "CYLINDER";
		config["CROSS_SECTION_AREA"] = inletA;
	}
	config["BED_LENGTH"] = 0.014;
	config["FLOW_DIRECTION"] = 1;
	config["COL_POROSITY"] = 0.37;
	config["TOTAL_POROSITY"] = 0.37 + (1.0 - 0.37) * 0.75;

	if (uoType == "MULTI_CHANNEL_TRANSPORT")
	{
		config["CHANNEL_CROSS_SECTION_AREAS"] = { 1.0 };
		// Channel exchange
		config["EXCHANGE_MATRIX"] = { 0.0 };
	}

	// Initial conditions
	config["INIT_C"] = { 50.0, 0.0, 0.0, 0.0 };
	particle["INIT_CP"] = {50.0, 0.0, 0.0, 0.0};
	particle["INIT_CS"] = {1.2e3, 0.0, 0.0, 0.0};

	// Adsorption
	particle["ADSORPTION_MODEL"] = std::string("STERIC_MASS_ACTION");
	particle["NBOUND"] = { 1, 1, 1, 1 };
	{
		json ads;
		ads["IS_KINETIC"] = 1;
		ads["SMA_LAMBDA"] = 1.2e3;
		ads["SMA_KA"] = {0.0, 35.5, 1.59, 7.7};
		ads["SMA_KD"] = {0.0, 1000.0, 1000.0, 1000.0};
		ads["SMA_NU"] = {0.0, 4.7, 5.29, 3.7};
		ads["SMA_SIGMA"] = {0.0, 11.83, 10.6, 10.0};
		particle["adsorption"] = ads;
	}

	// Discretization
	{
		json disc;
		json discPar;
		disc["SPATIAL_METHOD"] = bulkMethod;
		discPar["SPATIAL_METHOD"] = parMethod;

		if (bulkMethod == "FV")
		{
			disc[axialCellCount(uoType)] = 16;
			disc["MAX_KRYLOV"] = 0;
			disc["GS_TYPE"] = 1;
			disc["MAX_RESTARTS"] = 10;
			disc["SCHUR_SAFETY"] = 1e-8;
			{
				json weno;
				weno["WENO_ORDER"] = 3;
				weno["BOUNDARY_MODEL"] = 0;
				weno["WENO_EPS"] = 1e-10;
				disc["weno"] = weno;
			}

			if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
			{
				disc[axialCellCount(uoType)] = 8;
				disc["RADIAL_NCOL"] = 3;
				discPar["NCELLS"] = 3;
				disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";
			}
		}
		else if (bulkMethod == "DG")
		{
			if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
			{
				disc["AXIAL_POLYDEG"] = 2;
				disc["AXIAL_NELEM"] = 2;
				disc["RADIAL_POLYDEG"] = 2;
				disc["RADIAL_NELEM"] = 1;
				discPar["PAR_POLYDEG"] = 1;
				discPar["PAR_NELEM"] = 1;
				disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";
			}
			else
			{
				disc["USE_COLLOCATION_DG"] = 0;
				disc["POLYDEG"] = 4;
				disc["NELEM"] = 2;
			}
		}
		if (parMethod == "DG")
		{
			discPar["PAR_POLYDEG"] = 3;
			discPar["PAR_NELEM"] = 1;
		}
		else if (parMethod == "FV" && discPar.find("NCELLS") == discPar.end())
		{
			// The 2D model sets its own number of particle cells above
			discPar["NCELLS"] = 4;
		}

		if (uoType == "MULTI_CHANNEL_TRANSPORT")
		{
			disc[axialCellCount(uoType)] = 16;
		}

		discPar["DISC_TYPE"] = std::string("EQUIDISTANT");

		disc["USE_ANALYTIC_JACOBIAN"] = true;

		particle["INIT_CS"] = { 1.2e3, 0.0, 0.0, 0.0 };
		if (uoType.find("GRM") != std::string::npos || uoType.find("GENERAL_RATE_MODEL") != std::string::npos)
		{
			particle["HAS_FILM_DIFFUSION"] = true;
			particle["HAS_PORE_DIFFUSION"] = true;
			particle["HAS_SURFACE_DIFFUSION"] = true;
		}
		else if (uoType.find("LRMP") != std::string::npos || uoType.find("WITH_PORES") != std::string::npos)
			particle["HAS_FILM_DIFFUSION"] = true;
		else
			particle["HAS_FILM_DIFFUSION"] = false;

		particle["discretization"] = discPar;
		config["particle_type_000"] = particle;

		config["discretization"] = disc;
	}

	return config;

/*
	return R"json({
	"UNIT_TYPE": "GENERAL_RATE_MODEL",
	"NCOMP": 4,
	"VELOCITY": 5.75e-4,
	"COL_DISPERSION": 5.75e-8,
	"FILM_DIFFUSION": [6.9e-6, 6.9e-6, 6.9e-6, 6.9e-6],
	"PORE_DIFFUSION": [7e-10, 6.07e-11, 6.07e-11, 6.07e-11],
	"SURFACE_DIFFUSION": [0.0, 0.0, 0.0, 0.0],
	"BED_LENGTH": 0.014,
	"PAR_RADIUS": 4.5e-5,
	"COL_POROSITY": 0.37,
	"PAR_POROSITY": 0.75,
	"TOTAL_POROSITY": 0.8425,
	"INIT_C": [50.0, 0.0, 0.0, 0.0],
	"INIT_CS": [1.2e3, 0.0, 0.0, 0.0],
	"ADSORPTION_MODEL": "STERIC_MASS_ACTION",
	"NBOUND": [1, 1, 1, 1],
	"adsorption":
	{
		"IS_KINETIC": 1,
		"SMA_LAMBDA": 1.2e3,
		"SMA_KA": [0.0, 35.5, 1.59, 7.7],
		"SMA_KD": [0.0, 1000.0, 1000.0, 1000.0],
		"SMA_NU": [0.0, 4.7, 5.29, 3.7],
		"SMA_SIGMA": [0.0, 11.83, 10.6, 10.0]
	},
	"discretization":
	{
		"NCOL": 16,
		"NCELLS": 4,
		"DISC_TYPE": "EQUIDISTANT",
		"USE_ANALYTIC_JACOBIAN": true,
		"MAX_KRYLOV": 0,
		"GS_TYPE": 1,
		"MAX_RESTARTS": 10,
		"SCHUR_SAFETY": 1e-8,
		"weno":
		{
			"WENO_ORDER": 3,
			"BOUNDARY_MODEL": 0,
			"WENO_EPS": 1e-10
		}
	}
	})json";
*/
}

cadet::JsonParameterProvider createColumnWithSMA(const std::string& uoType, const std::string& spatialMethod)
{
	return cadet::JsonParameterProvider(createColumnWithSMAJson(uoType, spatialMethod));
}

json createColumn2ParType1GeneralRate1HomoParticleBothWithTwoCompLinearJson(const std::string& uoType, const std::string& spatialMethod)
{
	std::string bulkMethod;
	std::string parMethod;
	getSpatialMethods(spatialMethod, bulkMethod, parMethod);

	json config;
	setColumnUnitType(config, uoType);
	config["NCOMP"] = 2;
	config["NPARTYPE"] = 2;
	config["PAR_TYPE_VOLFRAC"] = { 0.6, 0.4 };
	if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
	{
		config["COL_DISPERSION_RADIAL"] = 1e-6;
		config["COL_DISPERSION_AXIAL"] = 5.75e-8;
	}
	else
		config["COL_DISPERSION"] = 5.75e-8;

	if (uoType == "MULTI_CHANNEL_TRANSPORT")
		config["NCHANNEL"] = 3;

	// Geometry
	const double pi = 3.14159265358979323846;
	if (uoType.substr(0, 6) == "RADIAL")
	{
		config["GEOMETRY"] = "CYLINDER_ANNULUS";
		const double flowRate = 5.75e-4 * (pi * 0.01 * 0.01) * 0.37;
		// A = 2.0 * pi * H * r_outer = flowRate / (v*eps) -> H = flowRate / (v*eps) / (2 pi r_outer)
		const double radCylinderHeight = flowRate / (5.75e-4 * 0.37) / (2.0 * pi * 0.024);
		config["CYLINDER_HEIGHT"] = radCylinderHeight;
		config["CROSS_SECTION_AREA_OUTER"] = 2.0 * pi * 0.024 * radCylinderHeight;
		config["CROSS_SECTION_AREA_INNER"] = 2.0 * pi * 0.01 * radCylinderHeight;
	}
	else if (uoType.substr(0, 7) == "FRUSTUM")
	{
		config["GEOMETRY"] = "CONICAL_FRUSTUM";
		config["CROSS_SECTION_AREA_LARGE_END"] = pi * 0.01 * 0.01;
		config["CROSS_SECTION_AREA_SMALL_END"] = pi * 0.005 * 0.005;
	}
	else
	{
		config["GEOMETRY"] = "CYLINDER";
		config["CROSS_SECTION_AREA"] = pi * 0.01 * 0.01;
	}
	config["BED_LENGTH"] = 0.014;
	config["FLOW_DIRECTION"] = 1;
	config["COL_POROSITY"] = 0.37;
	config["TOTAL_POROSITY"] = 0.37 + (1.0 - 0.37) * (0.6 * 0.75 + 0.4 * 0.5);

	// Initial condition bulk
	config["INIT_C"] = { 1.0, 2.0 };

	// Particle
	json particle;
	// Both particle types are emitted from this object and have one bound state per component, so
	// this gives each of them two values
	particle["INIT_CS"] = { 5.0, 6.0 };
	particle["PAR_RADIUS"] = 4.5e-5;
	particle["PAR_POROSITY"] = 0.75;
	particle["FILM_DIFFUSION"] = { 6.9e-6, 6.9e-6 };
	particle["PORE_DIFFUSION"] = { 7e-10, 6.07e-11 };
	particle["SURFACE_DIFFUSION"] = { 1e-10, 1e-10 };
	particle["ADSORPTION_MODEL"] = std::string("LINEAR");
	particle["NBOUND"] = { 1, 1 };
	{
		json ads;
		ads["IS_KINETIC"] = 1;
		ads["LIN_KA"] = { 12.3, 35.5 };
		ads["LIN_KD"] = { 45.0, 20.0 };
		particle["adsorption"] = ads;
	}

	// Discretization
	{
		json disc;
		disc["SPATIAL_METHOD"] = bulkMethod;

		if (bulkMethod == "FV")
		{
			disc[axialCellCount(uoType)] = 15;

			disc["MAX_KRYLOV"] = 0;
			disc["GS_TYPE"] = 1;
			disc["MAX_RESTARTS"] = 10;
			disc["SCHUR_SAFETY"] = 1e-8;
			{
				json weno;
				weno["WENO_ORDER"] = 3;
				weno["BOUNDARY_MODEL"] = 0;
				weno["WENO_EPS"] = 1e-10;
				disc["weno"] = weno;
			}
		}
		else if (bulkMethod == "DG")
		{
			disc["USE_COLLOCATION_DG"] = 0;
			disc["POLYDEG"] = 4;
			disc["NELEM"] = 2;
		}

		if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
		{
			disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";

			if (bulkMethod == "DG")
			{
				disc["AXIAL_POLYDEG"] = 4;
				disc["AXIAL_NELEM"] = 2;
				disc["RADIAL_POLYDEG"] = 2;
				disc["RADIAL_NELEM"] = 1;
			}
			else if (bulkMethod == "FV")
			{
				disc[axialCellCount(uoType)] = 8;
				disc["RADIAL_NCOL"] = 3;
			}
		}

		json parDisc;
		parDisc["SPATIAL_METHOD"] = parMethod;
		parDisc["DISC_TYPE"] = std::string("EQUIDISTANT");
		if (bulkMethod == "DG")
		{
			parDisc["PAR_POLYDEG"] = 3;
			parDisc["PAR_NELEM"] = 1;
		}
		else
			parDisc["NCELLS"] = 3;

		if (uoType == "MULTI_CHANNEL_TRANSPORT")
			disc[axialCellCount(uoType)] = 8;

		disc["USE_ANALYTIC_JACOBIAN"] = true;

		particle["discretization"] = parDisc;
		config["discretization"] = disc;
	}

	particle["HAS_FILM_DIFFUSION"] = true;
	particle["HAS_PORE_DIFFUSION"] = true;
	particle["HAS_SURFACE_DIFFUSION"] = true;
	config["particle_type_000"] = particle;
	particle["HAS_PORE_DIFFUSION"] = false;
	particle["HAS_SURFACE_DIFFUSION"] = false;
	particle["PAR_POROSITY"] = 0.5;
	config["particle_type_001"] = particle;

	return config;
}

json createColumnWithTwoCompLinearJson(const std::string& uoType, const std::string& spatialMethod)
{
	std::string bulkMethod;
	std::string parMethod;
	getSpatialMethods(spatialMethod, bulkMethod, parMethod);

	json config;
	json particle;
	setColumnUnitType(config, uoType);
	config["NCOMP"] = 2;
	config["NPARTYPE"] = 1;
	if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
	{
		config["COL_DISPERSION_RADIAL"] = 1e-6;
		config["COL_DISPERSION_AXIAL"] = 5.75e-8;
	}
	else
		config["COL_DISPERSION"] = 5.75e-8;
	particle["FILM_DIFFUSION"] = { 6.9e-6, 6.9e-6 };
	particle["PORE_DIFFUSION"] = { 7e-10, 6.07e-11 };
	particle["SURFACE_DIFFUSION"] = { 1e-10, 5e-11 };

	if (uoType == "MULTI_CHANNEL_TRANSPORT")
		config["NCHANNEL"] = 3;

	// Geometry
	const double pi = 3.14159265358979323846;
	if (uoType.substr(0, 6) == "RADIAL")
	{
		config["GEOMETRY"] = "CYLINDER_ANNULUS";
		const double flowRate = 5.75e-4 * (pi * 0.01 * 0.01) * 0.37;
		// A = 2.0 * pi * H * r_outer = flowRate / (v*eps) -> H = flowRate / (v*eps) / (2 pi r_outer)
		const double radCylinderHeight = flowRate / (5.75e-4 * 0.37) / (2.0 * pi * 0.024);
		config["CYLINDER_HEIGHT"] = radCylinderHeight;
		config["CROSS_SECTION_AREA_OUTER"] = 2.0 * pi * 0.024 * radCylinderHeight;
		config["CROSS_SECTION_AREA_INNER"] = 2.0 * pi * 0.01 * radCylinderHeight; // optional, only used for check
	}
	else if (uoType.substr(0, 7) == "FRUSTUM")
	{
		config["GEOMETRY"] = "CONICAL_FRUSTUM";
		config["CROSS_SECTION_AREA_LARGE_END"] = pi * 0.01 * 0.01;
		config["CROSS_SECTION_AREA_SMALL_END"] = pi * 0.005 * 0.005;
	}
	else
	{
		config["GEOMETRY"] = "CYLINDER";
		config["CROSS_SECTION_AREA"] = pi * 0.01 * 0.01;
	}
	config["BED_LENGTH"] = 0.014;
	config["FLOW_DIRECTION"] = 1;
	particle["PAR_RADIUS"] = 4.5e-5;
	config["COL_POROSITY"] = 0.37;
	particle["PAR_POROSITY"] = 0.75;
	config["TOTAL_POROSITY"] = 0.37 + (1.0 - 0.37) * 0.75;

	if (uoType == "MULTI_CHANNEL_TRANSPORT")
	{
		config["CHANNEL_CROSS_SECTION_AREAS"] = { 1.0, 1.0, 1.0 };
		// Channel exchange
		config["EXCHANGE_MATRIX"] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
	}

	// Initial conditions
	config["INIT_C"] = { 1.0, 2.0 };
	particle["INIT_CS"] = { 5.0, 6.0 };

	// Adsorption
	particle["ADSORPTION_MODEL"] = std::string("LINEAR");
	particle["NBOUND"] = { 1, 1 };
	{
		json ads;
		ads["IS_KINETIC"] = 1;
		ads["LIN_KA"] = { 12.3, 35.5 };
		ads["LIN_KD"] = { 45.0, 20.0 };
		particle["adsorption"] = ads;
	}

	// Discretization
	{
		json disc;
		json parDisc;
		disc["SPATIAL_METHOD"] = bulkMethod;
		parDisc["SPATIAL_METHOD"] = parMethod;

		if (bulkMethod == "FV")
		{
			disc[axialCellCount(uoType)] = 15;

			disc["MAX_KRYLOV"] = 0;
			disc["GS_TYPE"] = 1;
			disc["MAX_RESTARTS"] = 10;
			disc["SCHUR_SAFETY"] = 1e-8;
			{
				json weno;
				weno["WENO_ORDER"] = 3;
				weno["BOUNDARY_MODEL"] = 0;
				weno["WENO_EPS"] = 1e-10;
				disc["weno"] = weno;
			}
		}
		else if (bulkMethod == "DG")
		{
			disc["USE_COLLOCATION_DG"] = 0;
			disc["POLYDEG"] = 3;
			disc["NELEM"] = 1;
		}
		if (parMethod == "FV")
		{
			parDisc["NCELLS"] = 5;
		}
		else if (parMethod == "DG")
		{
			parDisc["PAR_POLYDEG"] = 3;
			parDisc["PAR_NELEM"] = 1;
		}

		if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
		{
			disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";

			if (bulkMethod == "DG")
			{
				disc["AXIAL_POLYDEG"] = 4;
				disc["AXIAL_NELEM"] = 2;
				disc["RADIAL_POLYDEG"] = 2;
				disc["RADIAL_NELEM"] = 1;
			}
			else if (bulkMethod == "FV")
			{
				disc[axialCellCount(uoType)] = 8;
				disc["RADIAL_NCOL"] = 3;
				parDisc["NCELLS"] = 3;
			}
		}

		if (uoType == "MULTI_CHANNEL_TRANSPORT")
			disc[axialCellCount(uoType)] = 8;

		parDisc["DISC_TYPE"] = std::string("EQUIDISTANT");

		disc["USE_ANALYTIC_JACOBIAN"] = true;

		particle["discretization"] = parDisc;
		config["discretization"] = disc;
	}

	particle["INIT_CS"] = { 5.0, 6.0 };
	if (uoType.find("GRM") != std::string::npos || uoType.find("GENERAL_RATE_MODEL") != std::string::npos)
	{
		particle["HAS_FILM_DIFFUSION"] = true;
		particle["HAS_PORE_DIFFUSION"] = true;
		particle["HAS_SURFACE_DIFFUSION"] = true;
	}
	else if (uoType.find("LRMP") != std::string::npos || uoType.find("WITH_PORES") != std::string::npos)
		particle["HAS_FILM_DIFFUSION"] = true;
	else
		particle["HAS_FILM_DIFFUSION"] = false;

	config["particle_type_000"] = particle;

	return config;
}

cadet::JsonParameterProvider createColumnWithTwoCompLinearBinding(const std::string& uoType, const std::string& spatialMethod)
{
	return cadet::JsonParameterProvider(createColumnWithTwoCompLinearJson(uoType, spatialMethod));
}

json createColumnWithTwoCompBiLangmuirJson(const std::string& uoType, const std::string& spatialMethod)
{
	// The same column as createColumnWithTwoCompLinearJson(), with a binding model that gives every
	// component two bound states. A multi site binding model walks the rows of its Jacobian by
	// overshooting its block and stepping back, see BiLangmuirBinding::jacobianImpl(), which the
	// single bound state models used elsewhere in these tests never do.
	json config = createColumnWithTwoCompLinearJson(uoType, spatialMethod);

	json& particle = config["particle_type_000"];
	particle["ADSORPTION_MODEL"] = std::string("MULTI_COMPONENT_BILANGMUIR");
	particle["NBOUND"] = { 2, 2 };
	particle["INIT_CS"] = { 5.0, 6.0, 7.0, 8.0 };
	// Surface diffusion is given per bound state, of which there are now four
	particle["SURFACE_DIFFUSION"] = { 1e-10, 5e-11, 8e-11, 4e-11 };

	// State major ordering, that is, all components of the first binding site come first
	json ads;
	ads["IS_KINETIC"] = 1;
	ads["MCBL_KA"] = { 12.3, 35.5, 11.1, 31.5 };
	ads["MCBL_KD"] = { 45.0, 20.0, 40.0, 25.0 };
	ads["MCBL_QMAX"] = { 10.0, 12.0, 9.0, 11.0 };
	particle["adsorption"] = ads;

	return config;
}

cadet::JsonParameterProvider createColumnWithTwoCompBiLangmuirBinding(const std::string& uoType, const std::string& spatialMethod)
{
	return cadet::JsonParameterProvider(createColumnWithTwoCompBiLangmuirJson(uoType, spatialMethod));
}

json createLWEJson(const std::string& uoType, const std::string& spatialMethod)
{
	json config;
	// Model
	{
		json model;
		model["NUNITS"] = 2;
		model["unit_000"] = createColumnWithSMAJson(uoType, spatialMethod);

		// Inlet - unit 001
		{
			json inlet;

			inlet["UNIT_TYPE"] = std::string("INLET");
			inlet["INLET_TYPE"] = std::string("PIECEWISE_CUBIC_POLY");
			inlet["NCOMP"] = 4;

			{
				json sec;

				sec["CONST_COEFF"] = {50.0, 1.0, 1.0, 1.0};
				sec["LIN_COEFF"] = {0.0, 0.0, 0.0, 0.0};
				sec["QUAD_COEFF"] = {0.0, 0.0, 0.0, 0.0};
				sec["CUBE_COEFF"] = {0.0, 0.0, 0.0, 0.0};

				inlet["sec_000"] = sec;
			}

			{
				json sec;

				sec["CONST_COEFF"] = {50.0, 0.0, 0.0, 0.0};
				sec["LIN_COEFF"] = {0.0, 0.0, 0.0, 0.0};
				sec["QUAD_COEFF"] = {0.0, 0.0, 0.0, 0.0};
				sec["CUBE_COEFF"] = {0.0, 0.0, 0.0, 0.0};

				inlet["sec_001"] = sec;
			}

			{
				json sec;

				sec["CONST_COEFF"] = {100.0, 0.0, 0.0, 0.0};
				sec["LIN_COEFF"] = {0.2, 0.0, 0.0, 0.0};
				sec["QUAD_COEFF"] = {0.0, 0.0, 0.0, 0.0};
				sec["CUBE_COEFF"] = {0.0, 0.0, 0.0, 0.0};

				inlet["sec_002"] = sec;
			}

			model["unit_001"] = inlet;
		}

		// Valve switches
		{
			json con;
			con["NSWITCHES"] = 1;
			con["CONNECTIONS_INCLUDE_PORTS"] = true;

			{
				json sw;

				// This switch occurs at beginning of section 0 (initial configuration)
				sw["SECTION"] = 0;

				if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
				{
					if (uoType.find("GRM") && !uoType.find("DG"))
					{
						// Connection list is 3x7 since we have 1 connection between
						// the two unit operations with 3 ports (and we need to have 7 columns)
						sw["CONNECTIONS"] = { 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 7.42637597e-09,
											  1.0, 0.0, 0.0, 1.0, -1.0, -1.0, 2.22791279e-08,
											  1.0, 0.0, 0.0, 2.0, -1.0, -1.0, 3.71318798e-08 };
						// Connections: From unit operation 1 port 0
						//              to unit operation 0 port 0,
						//              connect component -1 (i.e., all components)
						//              to component -1 (i.e., all components) with
						//              volumetric flow rate 7.42637597e-09 m^3/s
					}
					else // DG unit -> needs different flow rates for constant velocity
					{
						// Connection list is 3x7 since we have 1 connection between
						// the two unit operations with 3 ports (and we need to have 7 columns)
						sw["CONNECTIONS"] = { 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 2.2743276399659853E-10,
											  1.0, 0.0, 0.0, 1.0, -1.0, -1.0, 5.458386335918363E-9,
											  1.0, 0.0, 0.0, 2.0, -1.0, -1.0, 2.5017604039625835E-9 };
						// Connections: From unit operation 1 port 0
						//              to unit operation 0 port 0,
						//              connect component -1 (i.e., all components)
						//              to component -1 (i.e., all components) with
						//              volumetric flow rate 7.42637597e-09 m^3/s
					}
				}
				else
				{
					// Connection list is 1x7 since we have 1 connection between
					// the two unit operations (and we need to have 7 columns)
					sw["CONNECTIONS"] = {1.0, 0.0, -1.0, -1.0, -1.0, -1.0, 6.683738370512285e-8};
					// Connections: From unit operation 1 port -1 (i.e., all ports)
					//              to unit operation 0 port -1 (i.e., all ports),
					//              connect component -1 (i.e., all components)
					//              to component -1 (i.e., all components) with
					//              volumetric flow rate 6.683738370512285e-8 m^3/s
				}

				con["switch_000"] = sw;
			}
			model["connections"] = con;
		}

		// Solver settings
		{
			json solver;

			solver["MAX_KRYLOV"] = 0;
			solver["GS_TYPE"] = 1;
			solver["MAX_RESTARTS"] = 10;
			solver["SCHUR_SAFETY"] = 1e-8;
			model["solver"] = solver;
		}

		config["model"] = model;
	}

	// Return
	{
		json ret;
		ret["WRITE_SOLUTION_TIMES"] = true;

		json grm;
		grm["WRITE_SOLUTION_BULK"] = false;
		grm["WRITE_SOLUTION_PARTICLE"] = false;
		grm["WRITE_SOLUTION_FLUX"] = false;
		grm["WRITE_SOLUTION_INLET"] = true;
		grm["WRITE_SOLUTION_OUTLET"] = true;

		ret["unit_000"] = grm;
		config["return"] = ret;
	}

	// Solver
	{
		json solver;

		{
			std::vector<double> solTimes;

			if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
			{
				// Lumped rate model without pores has less rate limiting
				// Thus, a shorter simulation time suffices
				solTimes.reserve(1101);
				for (double t = 0.0; t <= 1100.0; t += 1.0)
					solTimes.push_back(t);
			}
			else
			{
				solTimes.reserve(1501);
				for (double t = 0.0; t <= 1500.0; t += 1.0)
					solTimes.push_back(t);
			}

			solver["USER_SOLUTION_TIMES"] = solTimes;
		}

		solver["NTHREADS"] = 1;

		// Sections
		{
			json sec;

			sec["NSEC"] = 3;
			if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
				sec["SECTION_TIMES"] = {0.0, 10.0, 90.0, 1100.0};
			else
				sec["SECTION_TIMES"] = {0.0, 10.0, 90.0, 1500.0};
			sec["SECTION_CONTINUITY"] = {false, false};

			solver["sections"] = sec;
		}

		// Time integrator
		{
			json ti;

			ti["ABSTOL"] = 1e-8;
			ti["RELTOL"] = 1e-6;
			ti["ALGTOL"] = 1e-12;
			ti["INIT_STEP_SIZE"] = 1e-6;
			ti["MAX_STEPS"] = 10000;
			ti["MAX_STEP_SIZE"] = 0.0;
			ti["RELTOL_SENS"] = 1e-6;
			ti["ERRORTEST_SENS"] = true;
			ti["MAX_NEWTON_ITER"] = 4;
			ti["MAX_ERRTEST_FAIL"] = 10;
			ti["MAX_CONVTEST_FAIL"] = 10;
			ti["MAX_NEWTON_ITER_SENS"] = 4;
			ti["CONSISTENT_INIT_MODE"] = 1;
			ti["CONSISTENT_INIT_MODE_SENS"] = 1;

			solver["time_integrator"] = ti;
		}

		config["solver"] = solver;
	}
	return config;
}

cadet::JsonParameterProvider createLWE(const std::string& uoType, const std::string& spatialMethod)
{
	return cadet::JsonParameterProvider(createLWEJson(uoType, spatialMethod));
}

cadet::JsonParameterProvider createPulseInjectionColumn(const std::string& uoType, const std::string& spatialMethod, bool dynamicBinding)
{
	std::string bulkMethod;
	std::string parMethod;
	getSpatialMethods(spatialMethod, bulkMethod, parMethod);

	json config;
	// Model
	{
		json model;
		model["NUNITS"] = 2;

		// GRM - unit 000
		{
			json grm;
			json particle;
			setColumnUnitType(grm, uoType);
			grm["NCOMP"] = 1;
			grm["NPARTYPE"] = 1;
			if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
			{
				grm["COL_DISPERSION_RADIAL"] = 1e-6;
				grm["COL_DISPERSION_AXIAL"] = 5.75e-8;
			}
			else
				grm["COL_DISPERSION"] = 5.75e-8;
			particle["FILM_DIFFUSION"] = { 6.9e-6 };
			particle["PORE_DIFFUSION"] = { 7e-10 };
			particle["SURFACE_DIFFUSION"] = { 0.0 };

			if (uoType == "MULTI_CHANNEL_TRANSPORT")
				grm["NCHANNEL"] = 3;

			// Geometry
			const double pi = 3.14159265358979323846;
			if (uoType.substr(0, 6) == "RADIAL")
			{
				grm["GEOMETRY"] = "CYLINDER_ANNULUS";
				// Historically v(r) = VELOCITY_COEFF / r, i.e. Q / (2*pi*H*eps) = VELOCITY_COEFF, so
				// H = Q / (2*pi*eps*VELOCITY_COEFF); A(r) = 2*pi*r*H for r_inner = 0.001, r_outer = 0.004.
				const double radCylinderHeight = 1.0 / (2.0 * pi * 0.37 * 5.75e-4);
				grm["CYLINDER_HEIGHT"] = radCylinderHeight;
				grm["CROSS_SECTION_AREA_INNER"] = 2.0 * pi * 0.001 * radCylinderHeight; // optional, only used for check
				grm["CROSS_SECTION_AREA_OUTER"] = 2.0 * pi * 0.004 * radCylinderHeight;
				grm["BED_LENGTH"] = 0.003;
			}
			else if (uoType.substr(0, 7) == "FRUSTUM")
			{
				grm["GEOMETRY"] = "CONICAL_FRUSTUM";
				grm["BED_LENGTH"] = 0.01;
				grm["CROSS_SECTION_AREA_SMALL_END"] = pi * 0.001 * 0.001;
				grm["CROSS_SECTION_AREA_LARGE_END"] = pi * 0.004 * 0.004;
			}
			else
			{
				grm["GEOMETRY"] = "CYLINDER";
				grm["BED_LENGTH"] = 0.014;
				// A = Q / (v*eps) = 1.0 / (5.75e-4 * 0.37) = 4700.3525264395
				const double crossSectionArea = 1.0 / (5.75e-4 * 0.37);
				grm["CROSS_SECTION_AREA"] = crossSectionArea;
			}
			grm["FLOW_DIRECTION"] = 1;
			particle["PAR_RADIUS"] = 4.5e-5;
			particle["PAR_CORERADIUS"] = 0.0;
			grm["COL_POROSITY"] = 0.37;
			particle["PAR_POROSITY"] = 0.75;
			grm["TOTAL_POROSITY"] = 0.37 + (1.0 - 0.37) * 0.75;
			if (uoType == "MULTI_CHANNEL_TRANSPORT")
			{
				grm["CHANNEL_CROSS_SECTION_AREAS"] = { 1.0, 1.0, 1.0 };
				// Channel exchange
				grm["EXCHANGE_MATRIX"] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
			}

			// Initial conditions
			grm["INIT_C"] = { 0.0 };
			particle["INIT_CS"] = { 0.0 };

			// Adsorption
			{
				particle["ADSORPTION_MODEL"] = std::string("LINEAR");
				particle["NBOUND"] = { 1 };

				json ads;
				ads["IS_KINETIC"] = (dynamicBinding ? 1 : 0);
				ads["LIN_KA"] = { 35.5 };
				ads["LIN_KD"] = { 1000.0 };
				particle["adsorption"] = ads;
			}

			// Discretization
			{
				json disc;
				json parDisc;
				disc["SPATIAL_METHOD"] = bulkMethod;
				parDisc["SPATIAL_METHOD"] = parMethod;

				if (bulkMethod == "FV")
				{
					if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
					{
						disc["RADIAL_NCOL"] = 3;
						disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";
					}

					disc[axialCellCount(uoType)] = 10;
					parDisc["NCELLS"] = 4;
					parDisc["SPATIAL_METHOD"] = parMethod;

					disc["MAX_KRYLOV"] = 0;
					disc["GS_TYPE"] = 1;
					disc["MAX_RESTARTS"] = 10;
					disc["SCHUR_SAFETY"] = 1e-8;
					{
						json weno;
						weno["WENO_ORDER"] = 3;
						weno["BOUNDARY_MODEL"] = 0;
						weno["WENO_EPS"] = 1e-10;
						disc["weno"] = weno;
					}
				}
				else if (bulkMethod == "DG")
				{
					if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
					{
						disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";
						disc["AXIAL_POLYDEG"] = 3;
						disc["AXIAL_NELEM"] = 2;
						disc["RADIAL_POLYDEG"] = 2;
						disc["RADIAL_NELEM"] = 1;
					}
					else
					{
						disc["USE_COLLOCATION_DG"] = 0;
						disc["POLYDEG"] = 3;
						disc["NELEM"] = 2;
					}
					parDisc["PAR_POLYDEG"] = 3;
					parDisc["PAR_NELEM"] = 1;
				}

				parDisc["DISC_TYPE"] = std::string("EQUIDISTANT");
				disc["USE_ANALYTIC_JACOBIAN"] = true;
				particle["discretization"] = parDisc;
				grm["discretization"] = disc;
			}

			particle["INIT_CS"] = { 0.0 };
			if (uoType.find("GRM") != std::string::npos || uoType.find("GENERAL_RATE_MODEL") != std::string::npos)
			{
				particle["HAS_FILM_DIFFUSION"] = true;
				particle["HAS_PORE_DIFFUSION"] = true;
				particle["HAS_SURFACE_DIFFUSION"] = true;
			}
			else if (uoType.find("LRMP") != std::string::npos || uoType.find("WITH_PORES") != std::string::npos)
				particle["HAS_FILM_DIFFUSION"] = true;
			else
				particle["HAS_FILM_DIFFUSION"] = false;
			grm["particle_type_000"] = particle;
			model["unit_000"] = grm;
		}

		// Inlet - unit 001
		{
			json inlet;

			inlet["UNIT_TYPE"] = std::string("INLET");
			inlet["INLET_TYPE"] = std::string("PIECEWISE_CUBIC_POLY");
			inlet["NCOMP"] = 1;

			{
				json sec;

				sec["CONST_COEFF"] = {1.0};
				sec["LIN_COEFF"] = {0.0};
				sec["QUAD_COEFF"] = {0.0};
				sec["CUBE_COEFF"] = {0.0};

				inlet["sec_000"] = sec;
			}

			{
				json sec;

				sec["CONST_COEFF"] = {0.0};
				sec["LIN_COEFF"] = {0.0};
				sec["QUAD_COEFF"] = {0.0};
				sec["CUBE_COEFF"] = {0.0};

				inlet["sec_001"] = sec;
			}

			model["unit_001"] = inlet;
		}

		// Valve switches
		{
			json con;
			con["NSWITCHES"] = 1;
			con["CONNECTIONS_INCLUDE_PORTS"] = true;

			{
				json sw;

				// This switch occurs at beginning of section 0 (initial configuration)
				sw["SECTION"] = 0;

				if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
				{
					// Connection list is 3x7 since we have 1 connection between
					// the two unit operations with 3 ports (and we need to have 7 columns)

					// Flow rates depend on the spatial method, since nodal/cell cross sections are different
					if (bulkMethod == "FV")
					{
						sw["CONNECTIONS"] = { 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 7.42637597e-09,
											 1.0, 0.0, 0.0, 1.0, -1.0, -1.0, 2.22791279e-08,
											 1.0, 0.0, 0.0, 2.0, -1.0, -1.0, 3.71318798e-08 };
					}
					else if (bulkMethod == "DG")
					{
						sw["CONNECTIONS"] = { 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 2.2743276399659853e-10,
											  1.0, 0.0, 0.0, 1.0, -1.0, -1.0, 5.458386335918363e-09,
											  1.0, 0.0, 0.0, 2.0, -1.0, -1.0, 2.5017604039625835e-09 };
					}
					// Connections: From unit operation 1 port 0
					//              to unit operation 0 port 0,
					//              connect component -1 (i.e., all components)
					//              to component -1 (i.e., all components) with
					//              volumetric flow rate 7.42637597e-09 m^3/s
				}
				else
				{
					// Connection list is 1x7 since we have 1 connection between
					// the two unit operations (and we need to have 7 columns)
					sw["CONNECTIONS"] = {1.0, 0.0, -1.0, -1.0, -1.0, -1.0, 1.0};
					// Connections: From unit operation 1 port -1 (i.e., all ports)
					//              to unit operation 0 port -1 (i.e., all ports),
					//              connect component -1 (i.e., all components)
					//              to component -1 (i.e., all components) with
					//              volumetric flow rate 1.0 m^3/s
				}

				con["switch_000"] = sw;
			}
			model["connections"] = con;
		}

		// Solver settings
		{
			json solver;

			solver["MAX_KRYLOV"] = 0;
			solver["GS_TYPE"] = 1;
			solver["MAX_RESTARTS"] = 10;
			solver["SCHUR_SAFETY"] = 1e-8;
			model["solver"] = solver;
		}

		config["model"] = model;
	}

	// Return
	{
		json ret;
		ret["WRITE_SOLUTION_TIMES"] = true;

		json grm;
		grm["WRITE_SOLUTION_BULK"] = false;
		grm["WRITE_SOLUTION_PARTICLE"] = false;
		grm["WRITE_SOLUTION_FLUX"] = false;
		grm["WRITE_SOLUTION_INLET"] = true;
		grm["WRITE_SOLUTION_OUTLET"] = true;

		ret["unit_000"] = grm;
		config["return"] = ret;
	}

	// Solver
	{
		json solver;

		{
			std::vector<double> solTimes;
			solTimes.reserve(151);
			for (double t = 0.0; t <= 150.0; t += 1.0)
				solTimes.push_back(t);

			solver["USER_SOLUTION_TIMES"] = solTimes;
		}

		solver["NTHREADS"] = 1;

		// Sections
		{
			json sec;

			sec["NSEC"] = 2;
			sec["SECTION_TIMES"] = {0.0, 10.0, 150.0};
			sec["SECTION_CONTINUITY"] = {false, false};

			solver["sections"] = sec;
		}

		// Time integrator
		{
			json ti;

			ti["ABSTOL"] = 1e-8;
			ti["RELTOL"] = 1e-6;
			ti["ALGTOL"] = 1e-12;
			ti["INIT_STEP_SIZE"] = 1e-6;
			ti["MAX_STEPS"] = 10000;
			ti["MAX_STEP_SIZE"] = 0.0;
			ti["RELTOL_SENS"] = 1e-6;
			ti["ERRORTEST_SENS"] = true;
			ti["MAX_NEWTON_ITER"] = 4;
			ti["MAX_ERRTEST_FAIL"] = 10;
			ti["MAX_CONVTEST_FAIL"] = 10;
			ti["MAX_NEWTON_ITER_SENS"] = 4;
			ti["CONSISTENT_INIT_MODE"] = 1;
			ti["CONSISTENT_INIT_MODE_SENS"] = 1;

			solver["time_integrator"] = ti;
		}

		config["solver"] = solver;
	}
	return cadet::JsonParameterProvider(config);
}

json createLinearBenchmarkColumnJson(bool dynamicBinding, bool nonBinding, const std::string& uoType, const std::string& spatialMethod)
{
	std::string bulkMethod;
	std::string parMethod;
	getSpatialMethods(spatialMethod, bulkMethod, parMethod);

	json grm;
	json particle;
	setColumnUnitType(grm, uoType);
	grm["NCOMP"] = 1;
	grm["NPARTYPE"] = 1;
	if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
	{
		grm["COL_DISPERSION_RADIAL"] = 1e-6;
		grm["COL_DISPERSION_AXIAL"] = 0.002 / (100.0 * 100.0 * 60.0);
	}
	else
		grm["COL_DISPERSION"] = 0.002 / (100.0 * 100.0 * 60.0);
	particle["FILM_DIFFUSION"] = { 0.01 / (100.0 * 60.0) };
	particle["PORE_DIFFUSION"] = { 3.003e-6 };
	particle["SURFACE_DIFFUSION"] = { 0.0 };
	if (uoType == "MULTI_CHANNEL_TRANSPORT")
		grm["NCHANNEL"] = 3;

	// Geometry
	const double pi = 3.141592653589793235923;
	if (uoType.substr(0, 6) == "RADIAL")
	{
		grm["GEOMETRY"] = "CYLINDER_ANNULUS";
		// Historically v(r) = VELOCITY_COEFF / r, i.e. Q / (2*pi*H*eps) = VELOCITY_COEFF, so
		// H = Q / (2*pi*eps*VELOCITY_COEFF); A(r) = 2*pi*r*H for r_inner = 0.001, r_outer = 0.004.
		const double radCylinderHeight = 1.0 / (2.0 * pi * 0.4 * 5.75e-4);
		grm["CYLINDER_HEIGHT"] = radCylinderHeight;
		grm["CROSS_SECTION_AREA_INNER"] = 2.0 * pi * 0.001 * radCylinderHeight; // optional, only used for check
		grm["CROSS_SECTION_AREA_OUTER"] = 2.0 * pi * 0.004 * radCylinderHeight;
		grm["BED_LENGTH"] = 0.003;
	}
	else if (uoType.substr(0, 7) == "FRUSTUM")
	{
		grm["GEOMETRY"] = "CONICAL_FRUSTUM";
		grm["BED_LENGTH"] = 0.017;
		grm["CROSS_SECTION_AREA_LARGE_END"] = 4347.826086956522;
		grm["CROSS_SECTION_AREA_SMALL_END"] = 0.75 * 4347.826086956522;
	}
	else
	{
		grm["GEOMETRY"] = "CYLINDER";
		grm["BED_LENGTH"] = 0.017;
		// LumpedRateModelWithoutPores uses TOTAL_POROSITY (not COL_POROSITY) as the
		// porosity for interstitial velocity whenever NPARTYPE > 0 (which it is here),
		// so its CROSS_SECTION_AREA must be derived from TOTAL_POROSITY instead of
		// COL_POROSITY to reproduce the same historical velocity.
		if (uoType == "LUMPED_RATE_MODEL_WITHOUT_PORES")
			// A = Q / (v*eps) = 1.0 / ((0.5 / (100.0 * 60.0)) * (0.4 + (1.0 - 0.4) * 0.333)) = 20006.6688896299
			grm["CROSS_SECTION_AREA"] = 20006.6688896299;
		else
			// A = Q / (v*eps) = 1.0 / ((0.5 / (100.0 * 60.0)) * 0.4) = 30000.0
			grm["CROSS_SECTION_AREA"] = 30000.0;
	}
	grm["FLOW_DIRECTION"] = { 1 };
	particle["PAR_RADIUS"] = 4e-5;
	grm["COL_POROSITY"] = 0.4;
	particle["PAR_POROSITY"] = 0.333;
	grm["TOTAL_POROSITY"] = 0.4 + (1.0 - 0.4) * 0.333;

	if (uoType == "MULTI_CHANNEL_TRANSPORT")
	{
		grm["CHANNEL_CROSS_SECTION_AREAS"] = { 1.0, 1.0, 1.0 };
		// Channel exchange
		grm["EXCHANGE_MATRIX"] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
	}

	// Initial conditions
	grm["INIT_C"] = { 0.0 };

	// Adsorption
	particle["ADSORPTION_MODEL"] = nonBinding ? std::string("NONE") : std::string("LINEAR");
	if (nonBinding)
		particle["NBOUND"] = { 0 };
	else
		particle["NBOUND"] = { 1 };
	json ads;
	ads["IS_KINETIC"] = (dynamicBinding ? 1 : 0);
	ads["LIN_KA"] = { 2.5 };
	ads["LIN_KD"] = { 1.0 };
	particle["adsorption"] = ads;

	// Discretization
	{
		const bool model2D = uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos;
		json disc;
		json parDisc;
		disc["SPATIAL_METHOD"] = bulkMethod;
		parDisc["SPATIAL_METHOD"] = parMethod;
		if (model2D)
			disc["RADIAL_DISC_TYPE"] = "EQUIDISTANT";

		if (bulkMethod == "FV")
		{
			disc[axialCellCount(uoType)] = 512;
			if (model2D)
				disc["RADIAL_NCOL"] = 3;

			disc["MAX_KRYLOV"] = 0;
			disc["GS_TYPE"] = 1;
			disc["MAX_RESTARTS"] = 10;
			disc["SCHUR_SAFETY"] = 1e-8;
			{
				json weno;
				weno["WENO_ORDER"] = 3;
				weno["BOUNDARY_MODEL"] = 0;
				weno["WENO_EPS"] = 1e-10;
				disc["weno"] = weno;
			}
		}
		else if (bulkMethod == "DG")
		{
			if (model2D)
			{
				disc["AXIAL_POLYDEG"] = 1;
				disc["AXIAL_NELEM"] = 1;
				disc["RADIAL_POLYDEG"] = 2;
				disc["RADIAL_NELEM"] = 1;
			}
			else
			{
				disc["USE_COLLOCATION_DG"] = 0;
				disc["POLYDEG"] = 5;
				disc["NELEM"] = 15;
			}
		}
		if (parMethod == "DG")
		{
			parDisc["PAR_POLYDEG"] = 3;
			parDisc["PAR_NELEM"] = 1;
		}
		else if (parMethod == "FV")
		{
			parDisc["NCELLS"] = 4;
		}

		parDisc["DISC_TYPE"] = std::string("EQUIDISTANT");

		disc["USE_ANALYTIC_JACOBIAN"] = true;

		particle["INIT_CS"] = { 0.0 };
		if (uoType.find("GRM") != std::string::npos || uoType.find("GENERAL_RATE_MODEL") != std::string::npos)
		{
			particle["HAS_FILM_DIFFUSION"] = true;
			particle["HAS_PORE_DIFFUSION"] = true;
			particle["HAS_SURFACE_DIFFUSION"] = true;
		}
		else if (uoType.find("LRMP") != std::string::npos || uoType.find("WITH_PORES") != std::string::npos)
			particle["HAS_FILM_DIFFUSION"] = true;
		else
			particle["HAS_FILM_DIFFUSION"] = false;
		particle["discretization"] = parDisc;
		grm["particle_type_000"] = particle;
		grm["discretization"] = disc;
	}

	return grm;
}

cadet::JsonParameterProvider createColumnLinearBenchmark(bool dynamicBinding, bool nonBinding, const std::string& uoType, const std::string& spatialMethod)
{
	return cadet::JsonParameterProvider(createLinearBenchmarkColumnJson(dynamicBinding, nonBinding, uoType, spatialMethod));
}

cadet::JsonParameterProvider createLinearBenchmark(bool dynamicBinding, bool nonBinding, const std::string& uoType, const std::string& spatialMethod)
{
	std::string bulkMethod;
	std::string parMethod;
	getSpatialMethods(spatialMethod, bulkMethod, parMethod);

	json config;
	// Model
	{
		json model;
		model["NUNITS"] = 2;

		// GRM - unit 000
		model["unit_000"] = createLinearBenchmarkColumnJson(dynamicBinding, nonBinding, uoType, spatialMethod);

		// Inlet - unit 001
		{
			json inlet;

			inlet["UNIT_TYPE"] = std::string("INLET");
			inlet["INLET_TYPE"] = std::string("PIECEWISE_CUBIC_POLY");
			inlet["NCOMP"] = 1;

			{
				json sec;

				sec["CONST_COEFF"] = {1.0};
				sec["LIN_COEFF"] = {0.0};
				sec["QUAD_COEFF"] = {0.0};
				sec["CUBE_COEFF"] = {0.0};

				inlet["sec_000"] = sec;
			}

			{
				json sec;

				sec["CONST_COEFF"] = {0.0};
				sec["LIN_COEFF"] = {0.0};
				sec["QUAD_COEFF"] = {0.0};
				sec["CUBE_COEFF"] = {0.0};

				inlet["sec_001"] = sec;
			}

			model["unit_001"] = inlet;
		}

		// Valve switches
		{
			json con;
			con["NSWITCHES"] = 1;
			con["CONNECTIONS_INCLUDE_PORTS"] = true;

			{
				json sw;

				// This switch occurs at beginning of section 0 (initial configuration)
				sw["SECTION"] = 0;

				if (uoType.find("_2D") != std::string::npos || uoType.find("2D_") != std::string::npos)
				{
					// Connection list is 3x7 since we have 1 connection between
					// the two unit operations with 3 ports (and we need to have 7 columns)

				// Flow rates depend on the spatial method, since nodal/cell cross sections are different
				if (bulkMethod == "FV")
				{
					sw["CONNECTIONS"] = { 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 1.16355283e-09,
					                      1.0, 0.0, 0.0, 1.0, -1.0, -1.0, 3.49065850e-09,
					                      1.0, 0.0, 0.0, 2.0, -1.0, -1.0, 5.81776417e-09 };
				}
				else if (bulkMethod == "DG")
				{
					sw["CONNECTIONS"] = { 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 3.563380556155088e-11,
										  1.0, 0.0, 0.0, 1.0, -1.0, -1.0, 8.552113334772209e-10,
										  1.0, 0.0, 0.0, 2.0, -1.0, -1.0, 3.919718611770596e-10 };
				}
					// Connections: From unit operation 1 port 0
					//              to unit operation 0 port 0,
					//              connect component -1 (i.e., all components)
					//              to component -1 (i.e., all components) with
					//              volumetric flow rate 1.16355283e-09 m^3/s
				}
				else
				{
					// Connection list is 1x7 since we have 1 connection between
					// the two unit operations (and we need to have 7 columns)
					sw["CONNECTIONS"] = {1.0, 0.0, -1.0, -1.0, -1.0, -1.0, 1.0};
					// Connections: From unit operation 1 port -1 (i.e., all ports)
					//              to unit operation 0 port -1 (i.e., all ports),
					//              connect component -1 (i.e., all components)
					//              to component -1 (i.e., all components) with
					//              volumetric flow rate 1.0 m^3/s
				}

				con["switch_000"] = sw;
			}
			model["connections"] = con;
		}

		// Solver settings
		{
			json solver;

			solver["MAX_KRYLOV"] = 0;
			solver["GS_TYPE"] = 1;
			solver["MAX_RESTARTS"] = 10;
			solver["SCHUR_SAFETY"] = 1e-8;
			model["solver"] = solver;
		}

		config["model"] = model;
	}

	// Return
	{
		json ret;
		ret["WRITE_SOLUTION_TIMES"] = true;

		json grm;
		grm["WRITE_SOLUTION_BULK"] = false;
		grm["WRITE_SOLUTION_PARTICLE"] = false;
		grm["WRITE_SOLUTION_FLUX"] = false;
		grm["WRITE_SOLUTION_INLET"] = true;
		grm["WRITE_SOLUTION_OUTLET"] = true;

		ret["unit_000"] = grm;
		config["return"] = ret;
	}

	// Solver
	{
		json solver;

		{
			std::vector<double> solTimes;
			if (nonBinding)
			{
				solTimes.reserve(2501);
				for (double t = 0.0; t <= 2500.0; t += 1.0)
					solTimes.push_back(t);
			}
			else
			{
				solTimes.reserve(3001);
				for (double t = 0.0; t <= 100.0 * 60.0; t += 2.0)
					solTimes.push_back(t);
			}

			solver["USER_SOLUTION_TIMES"] = solTimes;
		}

		solver["NTHREADS"] = 1;

		// Sections
		{
			json sec;

			sec["NSEC"] = 2;
			if (nonBinding)
				sec["SECTION_TIMES"] = {0.0, 20.0 * 60.0, 2500.0};
			else
				sec["SECTION_TIMES"] = {0.0, 20.0 * 60.0, 100.0 * 60.0};
			sec["SECTION_CONTINUITY"] = {false, false};

			solver["sections"] = sec;
		}

		// Time integrator
		{
			json ti;

			ti["ABSTOL"] = 1e-8;
			ti["RELTOL"] = 1e-6;
			ti["ALGTOL"] = 1e-12;
			ti["INIT_STEP_SIZE"] = 1e-6;
			ti["MAX_STEPS"] = 10000;
			ti["MAX_STEP_SIZE"] = 0.0;
			ti["RELTOL_SENS"] = 1e-6;
			ti["ERRORTEST_SENS"] = true;
			ti["MAX_NEWTON_ITER"] = 4;
			ti["MAX_ERRTEST_FAIL"] = 10;
			ti["MAX_CONVTEST_FAIL"] = 10;
			ti["MAX_NEWTON_ITER_SENS"] = 4;
			ti["CONSISTENT_INIT_MODE"] = 1;
			ti["CONSISTENT_INIT_MODE_SENS"] = 1;

			solver["time_integrator"] = ti;
		}

		config["solver"] = solver;
	}
	return cadet::JsonParameterProvider(config);
}

json createCSTRJson(unsigned int nComp)
{
	json config;
	config["UNIT_TYPE"] = std::string("STIRRED_TANK");
	config["NCOMP"] = static_cast<int>(nComp);
	config["INIT_LIQUID_VOLUME"] = 1.0;
	config["INIT_C"] = std::vector<double>(nComp, 0.0);
	config["FLOWRATE_FILTER"] = { 0.0 };
	config["CONST_SOLID_VOLUME"] = 0.0;
	return config;
}

cadet::JsonParameterProvider createCSTR(unsigned int nComp)
{
	return cadet::JsonParameterProvider(createCSTRJson(nComp));
}

/**
 * @brief Creates a model system with a single well mixed unit operation between an inlet and an outlet
 * @param [in] unit Configuration of the well mixed unit operation, which becomes unit_000
 * @param [in] nComp Number of components
 * @param [in] nSec Number of time sections
 * @param [in] endTime Simulation end time
 * @param [in] interval Interval between two user solution times
 */
json createStirredTankBenchmarkJson(const json& unit, unsigned int nComp, unsigned int nSec, double endTime, double interval)
{
	std::ostringstream ss;

	json config;
	// Model
	{
		json model;
		model["NUNITS"] = 3;

		// Well mixed vessel - unit 000
		model["unit_000"] = unit;

		// Inlet - unit 001
		{
			json inlet;

			inlet["UNIT_TYPE"] = std::string("INLET");
			inlet["INLET_TYPE"] = std::string("PIECEWISE_CUBIC_POLY");
			inlet["NCOMP"] = static_cast<int>(nComp);

			for (unsigned int i = 0; i < nSec; ++i)
			{
				json sec;

				sec["CONST_COEFF"] = std::vector<double>(nComp, 0.0);
				sec["LIN_COEFF"] = std::vector<double>(nComp, 0.0);
				sec["QUAD_COEFF"] = std::vector<double>(nComp, 0.0);
				sec["CUBE_COEFF"] = std::vector<double>(nComp, 0.0);

				ss << "sec_" << std::setfill('0') << std::setw(3) << i;
				inlet[ss.str()] = sec;
				ss.str("");
			}

			model["unit_001"] = inlet;
		}

		// Outlet - unit 002
		{
			json outlet;

			outlet["UNIT_TYPE"] = std::string("OUTLET");
			outlet["NCOMP"] = static_cast<int>(nComp);

			model["unit_002"] = outlet;
		}
		// Valve switches
		{
			json con;
			con["NSWITCHES"] = nSec;
			con["CONNECTIONS_INCLUDE_PORTS"] = true;

			for (unsigned int i = 0; i < nSec; ++i)
			{
				json sw;

				// This switch occurs at beginning of section 0 (initial configuration)
				sw["SECTION"] = static_cast<int>(i);

				// Connection list is 2x7 since we have 2 connection between
				// the three unit operations (and we need to have 7 columns)
				sw["CONNECTIONS"] = { 1.0, 0.0, -1.0, -1.0, -1.0, -1.0, 1.0,
									 0.0, 2.0, -1.0, -1.0, -1.0, -1.0, 1.0 };
				// Connections: From unit operation 1 port -1 (i.e., all ports)
				//              to unit operation 0 port -1 (i.e., all ports),
				//              connect component -1 (i.e., all components)
				//              to component -1 (i.e., all components) with
				//              volumetric flow rate 1.0 m^3/s
				//              From unit operation 0 port -1 (i.e., all ports)
				//              to unit operation 2 port -1 (i.e., all ports),
				//              connect component -1 (i.e., all components)
				//              to component -1 (i.e., all components) with
				//              volumetric flow rate 1.0 m^3/s

				ss << "switch_" << std::setfill('0') << std::setw(3) << i;
				con[ss.str()] = sw;
				ss.str("");
			}
			model["connections"] = con;
		}

		// Solver settings
		{
			json solver;

			solver["MAX_KRYLOV"] = 0;
			solver["GS_TYPE"] = 1;
			solver["MAX_RESTARTS"] = 10;
			solver["SCHUR_SAFETY"] = 1e-8;
			model["solver"] = solver;
		}

		config["model"] = model;
	}

	// Return
	{
		json ret;
		ret["WRITE_SOLUTION_TIMES"] = true;

		json cstr;
		cstr["WRITE_SOLUTION_BULK"] = false;
		cstr["WRITE_SOLUTION_SOLID"] = true;
		cstr["WRITE_SOLUTION_FLUX"] = false;
		cstr["WRITE_SOLUTION_INLET"] = true;
		cstr["WRITE_SOLUTION_OUTLET"] = true;
		cstr["WRITE_SOLUTION_VOLUME"] = true;

		ret["unit_000"] = cstr;
		config["return"] = ret;
	}

	// Solver
	{
		json solver;

		{
			std::vector<double> solTimes;
			solTimes.reserve(static_cast<int>(endTime / interval) + 1);
			for (double t = 0.0; t <= endTime; t += interval)
				solTimes.push_back(t);

			solver["USER_SOLUTION_TIMES"] = solTimes;
		}

		solver["NTHREADS"] = 1;

		// Sections
		{
			json sec;

			sec["NSEC"] = nSec;
			sec["SECTION_TIMES"] = std::vector<double>(nSec + 1, 0.0);

			solver["sections"] = sec;
		}

		// Time integrator
		{
			json ti;

			ti["ABSTOL"] = 1e-12;
			ti["RELTOL"] = 1e-12;
			ti["ALGTOL"] = 1e-12;
			ti["INIT_STEP_SIZE"] = 1e-6;
			ti["MAX_STEPS"] = 10000;
			ti["MAX_STEP_SIZE"] = 0.0;
			ti["RELTOL_SENS"] = 1e-6;
			ti["ERRORTEST_SENS"] = true;
			ti["MAX_NEWTON_ITER"] = 4;
			ti["MAX_ERRTEST_FAIL"] = 10;
			ti["MAX_CONVTEST_FAIL"] = 10;
			ti["MAX_NEWTON_ITER_SENS"] = 4;
			ti["CONSISTENT_INIT_MODE"] = 1;
			ti["CONSISTENT_INIT_MODE_SENS"] = 1;

			solver["time_integrator"] = ti;
		}

		config["solver"] = solver;
	}
	return config;
}

cadet::JsonParameterProvider createCSTRBenchmark(unsigned int nSec, double endTime, double interval)
{
	return cadet::JsonParameterProvider(createStirredTankBenchmarkJson(createCSTRJson(1), 1, nSec, endTime, interval));
}

json createFiniteBathJson(const std::string& particleType, const std::string& parMethod, bool binding)
{
	json config;
	config["UNIT_TYPE"] = std::string("STIRRED_TANK");
	config["NCOMP"] = 2;
	config["NPARTYPE"] = 1;

	config["LIQUID_VOLUME"] = 1e-3;
	config["COL_POROSITY"] = 0.37;

	config["INIT_C"] = { 1.0, 2.0 };

	// Particle type
	{
		json particle;

		particle["HAS_FILM_DIFFUSION"] = true;
		particle["FILM_DIFFUSION"] = { 6.9e-6, 6.9e-6 };
		particle["PAR_GEOM"] = std::string("SPHERE");
		particle["PAR_RADIUS"] = 4.5e-5;
		particle["PAR_POROSITY"] = 0.75;

		if (particleType == "GENERAL_RATE_PARTICLE")
		{
			particle["HAS_PORE_DIFFUSION"] = true;
			particle["HAS_SURFACE_DIFFUSION"] = true;
			particle["PORE_DIFFUSION"] = { 7e-10, 6.07e-11 };
			particle["SURFACE_DIFFUSION"] = { 1e-10, 5e-11 };

			json parDisc;
			parDisc["SPATIAL_METHOD"] = parMethod;
			parDisc["DISC_TYPE"] = std::string("EQUIDISTANT");

			if (parMethod == "FV")
				parDisc["NCELLS"] = 4;
			else
			{
				parDisc["PAR_POLYDEG"] = 3;
				parDisc["PAR_NELEM"] = 1;
			}

			particle["discretization"] = parDisc;
		}

		particle["INIT_CP"] = { 0.5, 0.7 };

		if (binding)
		{
			particle["ADSORPTION_MODEL"] = std::string("LINEAR");
			particle["NBOUND"] = { 1, 1 };
			particle["INIT_CS"] = { 5.0, 6.0 };

			json ads;
			ads["IS_KINETIC"] = 1;
			ads["LIN_KA"] = { 12.3, 35.5 };
			ads["LIN_KD"] = { 45.0, 20.0 };
			particle["adsorption"] = ads;
		}
		else
		{
			particle["ADSORPTION_MODEL"] = std::string("NONE");
			particle["NBOUND"] = { 0, 0 };
		}

		config["particle_type_000"] = particle;
	}

	// Discretization
	{
		json disc;
		disc["USE_ANALYTIC_JACOBIAN"] = true;
		config["discretization"] = disc;
	}

	return config;
}

cadet::JsonParameterProvider createFiniteBath(const std::string& particleType, const std::string& parMethod, bool binding)
{
	return cadet::JsonParameterProvider(createFiniteBathJson(particleType, parMethod, binding));
}

cadet::JsonParameterProvider createFiniteBathBenchmark(const std::string& particleType, const std::string& parMethod, bool binding, unsigned int nSec, double endTime, double interval)
{
	return cadet::JsonParameterProvider(createStirredTankBenchmarkJson(createFiniteBathJson(particleType, parMethod, binding), 2, nSec, endTime, interval));
}
