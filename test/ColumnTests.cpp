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

#include <catch.hpp>
#include "Approx.hpp"
#include "cadet/cadet.hpp"

#define CADET_LOGGING_DISABLE
#include "Logging.hpp"

#include "ColumnTests.hpp"
#include "Utils.hpp"
#include "SimHelper.hpp"
#include "ModelBuilderImpl.hpp"
#include "common/Driver.hpp"
#include "Weno.hpp"
#include "linalg/Norms.hpp"
#include "SimulationTypes.hpp"
#include "ParallelSupport.hpp"

#include "JsonTestModels.hpp"
#include "JacobianHelper.hpp"
#include "UnitOperationTests.hpp"
#include "LoggingUtils.hpp"
#include "../include/io/hdf5/HDF5Reader.hpp"
#include "../include/io/hdf5/HDF5Writer.hpp"
#include "common/ParameterProviderImpl.hpp"

#include <cmath>
#include <functional>
#include <cstdint>
#include <cstdio>

/**
 * @brief Returns the absolute path to the test/ folder of the project
 * @details Absolute path to the test/ folder of the project without trailing slash
 * @return Absolute path to the test/ folder
 */
const char* getTestDirectory();

namespace
{
	/**
	 * @brief Creates a runnable column model
	 * @details Creates a column model and configures it using the given IParameterProvider @p jpp.
	 * @param [in] mb ModelBuilder
	 * @param [in] jpp Configuration of the model
	 * @return Runnable column model
	 */
	inline cadet::IUnitOperation* createAndConfigureUnit(cadet::IModelBuilder& mb, cadet::JsonParameterProvider& jpp)
	{
		// Create a unit
		cadet::IModel* const iUnit = mb.createUnitOperation(jpp, 0);
		REQUIRE(nullptr != iUnit);

		cadet::IUnitOperation* const unit = reinterpret_cast<cadet::IUnitOperation*>(iUnit);

		// Configure
		cadet::ModelBuilder& temp = *reinterpret_cast<cadet::ModelBuilder*>(&mb);
		REQUIRE(unit->configureModelDiscretization(jpp, temp));
		REQUIRE(unit->configure(jpp));

		// Do some checks
		const unsigned int nComp = jpp.getInt("NCOMP");
		REQUIRE(unit->numComponents() == nComp);

		return unit;
	}
	/**
	 * @brief Creates a runnable column model with given discretization parameters
	 * @details Creates a column model and configures it using the given IParameterProvider @p jpp.
	 * @param [in] mb ModelBuilder
	 * @param [in] jpp Configuration of the model
	 * @param [in] disc discretization parameters
	 * @return Runnable column model
	 */
	inline cadet::IUnitOperation* createAndConfigureUnit(cadet::IModelBuilder& mb, cadet::JsonParameterProvider& jpp, cadet::test::column::DiscParams& disc)
	{
		// Set discretization parameters
		disc.setDisc(jpp);
		return createAndConfigureUnit(mb, jpp);
	}

	class FluxOffsetExtractionRecorder : public cadet::ISolutionRecorder
	{
	public:
		FluxOffsetExtractionRecorder() : _fluxOffset(0) { }
		virtual void clear() { }
		virtual void prepare(unsigned int numDofs, unsigned int numSens, unsigned int numTimesteps) { }
		virtual void notifyIntegrationStart(unsigned int numDofs, unsigned int numSens, unsigned int numTimesteps) { }
		virtual void beginTimestep(double t, bool writeUnitState = true) { }
		virtual void integratorMetaData(const cadet::IDASMeta& idasMeta) {}
		virtual void beginUnitOperation(cadet::UnitOpIdx idx, const cadet::IModel& model, const cadet::ISolutionExporter& exporter) { }
		virtual void endUnitOperation() { }
		virtual void endTimestep() { }
		virtual void beginSolution() { }
		virtual void endSolution() { }
		virtual void beginSolutionDerivative() { }
		virtual void endSolutionDerivative() { }
		virtual void beginSensitivity(const cadet::ParameterId& pId, unsigned int sensIdx) { }
		virtual void endSensitivity(const cadet::ParameterId& pId, unsigned int sensIdx) { }
		virtual void beginSensitivityDerivative(const cadet::ParameterId& pId, unsigned int sensIdx) { }
		virtual void endSensitivityDerivative(const cadet::ParameterId& pId, unsigned int sensIdx) { }

		virtual void unitOperationStructure(cadet::UnitOpIdx idx, const cadet::IModel& model, const cadet::ISolutionExporter& exporter)
		{
			_fluxOffset = exporter.numComponents() * exporter.numInletPorts() + exporter.numMobilePhaseDofs();

			const unsigned int nParType = exporter.numParticleTypes();
			for (unsigned int i = 0; i < nParType; ++i)
				_fluxOffset += exporter.numParticleMobilePhaseDofs(i) + exporter.numSolidPhaseDofs(i);

			// Make sure this is correct
			const unsigned int nFluxes = exporter.numComponents() * exporter.numPrimaryCoordinates() * nParType * std::max(exporter.numSecondaryCoordinates(), 1u);
			REQUIRE(reinterpret_cast<cadet::IUnitOperation const*>(&model)->numDofs() - nFluxes == _fluxOffset);
		}

		inline unsigned int fluxOffset() const CADET_NOEXCEPT { return _fluxOffset; }
		protected:
			unsigned int _fluxOffset;
	};

	// The sections of a column state vector, as the model itself reports them. A model without a
	// particle mobile phase stores the solid phase alongside the bulk, node by node, so there the
	// bulk and particle sections are one contiguous block.
	struct ColumnStateLayout
	{
		unsigned int nComp = 0;
		unsigned int strideBound = 0;
		unsigned int inletDofs = 0;
		unsigned int bulkDofs = 0;
		unsigned int particleDofs = 0;
		unsigned int totalDofs = 0;
		bool lumpedSolidPhase = false;
	};

	class StateLayoutRecorder : public FluxOffsetExtractionRecorder
	{
	public:
		virtual void unitOperationStructure(cadet::UnitOpIdx idx, const cadet::IModel& model, const cadet::ISolutionExporter& exporter)
		{
			_layout.nComp = exporter.numComponents();
			_layout.strideBound = exporter.numBoundStates(0);
			_layout.inletDofs = exporter.numComponents() * exporter.numInletPorts();
			_layout.bulkDofs = exporter.numMobilePhaseDofs();
			_layout.particleDofs = exporter.numParticleMobilePhaseDofs() + exporter.numSolidPhaseDofs();
			_layout.totalDofs = reinterpret_cast<cadet::IUnitOperation const*>(&model)->numDofs();
			_layout.lumpedSolidPhase = !exporter.hasParticleMobilePhase();
		}

		inline const ColumnStateLayout& layout() const CADET_NOEXCEPT { return _layout; }
	protected:
		ColumnStateLayout _layout;
	};
}

namespace cadet
{

namespace test
{

namespace column
{
	/**
	 * @brief Reads reference chromatograms from a test data file
	 * @details The file format is as follows:
	 *          Number of data points (uint32)
	 *          Time points (array of doubles)
	 *          Chromatogram for dynamic binding (array of doubles)
	 *          Chromatogram for quasi-stationary binding (array of doubles)
	 */
	class ReferenceDataReader
	{
	public:
		ReferenceDataReader(const char* fileName) : _f(nullptr)
		{
			_f = std::fopen(fileName, "rb");
			(void) !std::fread(&_numElements, 4, 1, _f);
		}

		~ReferenceDataReader()
		{
			std::fclose(_f);
		}

		std::vector<double> time()
		{
			std::vector<double> v(_numElements, 0.0);
			std::fseek(_f, 4, SEEK_SET);
			(void) !std::fread(v.data(), 8, _numElements, _f);
			return v;
		}

		std::vector<double> analyticDynamic()
		{
			std::vector<double> v(_numElements, 0.0);
			std::fseek(_f, 4 + _numElements * 8, SEEK_SET);
			(void) !std::fread(v.data(), 8, _numElements, _f);
			return v;
		}

		std::vector<double> analyticQuasiStationary()
		{
			std::vector<double> v(_numElements, 0.0);
			std::fseek(_f, 4 + 2 * _numElements * 8, SEEK_SET);
			(void) !std::fread(v.data(), 8, _numElements, _f);
			return v;
		}

	private:
		std::FILE* _f;
		uint32_t _numElements;
	};

	void setNumAxialCells(cadet::JsonParameterProvider& jpp, unsigned int nCol, std::string unitID)
	{
		int level = 0;

		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_"+ unitID))
		{
			jpp.pushScope("unit_" + unitID);
			++level;
		}

		jpp.pushScope("discretization");

		// A two dimensional bulk takes its axial count under the direction it belongs to
		jpp.set(jpp.exists("AXIAL_NCOL") ? "AXIAL_NCOL" : "NCOL", static_cast<int>(nCol));

		jpp.popScope();
	
		for (int l = 0; l < level; ++l)
			jpp.popScope();
	}

	void setDG(cadet::JsonParameterProvider& jpp, std::string basis, unsigned int polyDeg, unsigned int nCol)
	{
		int level = 0;

		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_000"))
		{
			jpp.pushScope("unit_000");
			++level;
		}

		jpp.pushScope("discretization");

		// Set discretization parameters
		jpp.set("NCOL", static_cast<int>(nCol));
		jpp.set("NNODES", static_cast<int>(polyDeg + 1));
		jpp.set("POLYNOMIAL_BASIS", basis);

		jpp.popScope();

		for (int l = 0; l < level; ++l)
			jpp.popScope();
	}

	void setNumRadCells(cadet::JsonParameterProvider& jpp, unsigned int nRad, std::string unitID, const bool mctModel = false)
	{
		int level = 0;

		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_" + unitID))
		{
			jpp.pushScope("unit_" + unitID);
			++level;
		}

		jpp.pushScope("discretization");

		if (mctModel)
		{
			jpp.popScope();
			jpp.set("NCHANNEL", static_cast<int>(nRad));
			jpp.pushScope("discretization");
		}
		else
			jpp.set("RADIAL_NCOL", static_cast<int>(nRad));

		jpp.popScope();

		for (int l = 0; l < level; ++l)
			jpp.popScope();
	}

	void setWenoOrder(cadet::JsonParameterProvider& jpp, int order)
	{
		int level = 0;

		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_000"))
		{
			jpp.pushScope("unit_000");
			++level;
		}

		jpp.pushScope("discretization");
		jpp.pushScope("weno");

		jpp.set("WENO_ORDER", order);

		jpp.popScope();
		jpp.popScope();

		for (int l = 0; l < level; ++l)
			jpp.popScope();
	}

	/**
	 * @brief Translates particle discretization types read from a reference file to valid DISC_TYPE values
	 * @details Older reference files store EQUIDISTANT_PAR, which CADET-Core never recognized and which was hence
	 *          simulated with the default EQUIDISTANT discretization. Unknown values are rejected by now. The
	 *          field was called PAR_DISC_TYPE when those files were written.
	 * @param [in] parDiscTypes PAR_DISC_TYPE values of the reference file
	 * @return Valid DISC_TYPE values
	 */
	std::vector<std::string> validParDiscTypes(std::vector<std::string> parDiscTypes)
	{
		for (std::string& pdt : parDiscTypes)
		{
			if (pdt == "EQUIDISTANT_PAR")
				pdt = "EQUIDISTANT";
		}
		return parDiscTypes;
	}

	void setNumericalMethod(cadet::IParameterProvider& pp, nlohmann::json& setupJson, const std::string unitID, const bool copy = false)
	{
		// copy over numerical methods from reference file. Note that we leave out spatial and time step resolution parameters
		pp.pushScope("model");
		pp.pushScope("solver");
		nlohmann::json solver = setupJson["model"]["solver"];
		solver["GS_TYPE"] = pp.getInt("GS_TYPE");
		solver["MAX_KRYLOV"] = pp.getInt("MAX_KRYLOV");
		solver["MAX_RESTARTS"] = pp.getInt("MAX_RESTARTS");
		solver["SCHUR_SAFETY"] = pp.getDouble("SCHUR_SAFETY");
		setupJson["model"]["solver"] = solver;
		pp.popScope();

		pp.pushScope("unit_" + unitID);

		if (pp.getString("UNIT_TYPE") != "OUTLET")
		{
			// new interface for generalized 1D unit but reference file is with old unit.
			// A two dimensional bulk is a COLUMN as well, so the resolution decides, not the name.
			const nlohmann::json& setupUnitJson = setupJson["model"]["unit_" + unitID];
			const bool setupIsOneDimensionalColumn = (setupUnitJson["UNIT_TYPE"] == "COLUMN")
				&& ((setupUnitJson.find("SPATIAL_RESOLUTION_BULK") == setupUnitJson.end()) || (setupUnitJson["SPATIAL_RESOLUTION_BULK"] == "1D"));

			if (setupIsOneDimensionalColumn && pp.getString("UNIT_TYPE") != "COLUMN")
			{
				// The number of particle types is the one the setup prescribes, not the one of the
				// reference file. Writing a particle group back creates it, so a column without
				// particles would be handed one that contradicts its own NPARTYPE.
				nlohmann::json& setupUnit = setupJson["model"]["unit_" + unitID];
				const int nParType = (setupUnit.find("NPARTYPE") != setupUnit.end()) ? setupUnit["NPARTYPE"].get<int>()
					: (pp.exists("NPARTYPE") ? pp.getInt("NPARTYPE") : 1);

				pp.pushScope("discretization");

				for (int parType = 0; parType < nParType; parType++)
				{
					std::ostringstream parTypeIdxString;
					parTypeIdxString << std::setfill('0') << std::setw(3) << std::setprecision(0) << parType;

					nlohmann::json discPar = setupJson["model"]["unit_" + unitID]["particle_type_" + parTypeIdxString.str()]["discretization"];

					if (pp.exists("PAR_DISC_TYPE"))
						discPar["DISC_TYPE"] = validParDiscTypes(pp.getStringArray("PAR_DISC_TYPE"))[pp.getStringArray("PAR_DISC_TYPE").size() == 1 ? 0 : parType];

					setupJson["model"]["unit_" + unitID]["particle_type_" + parTypeIdxString.str()]["discretization"] = discPar;
				}

				nlohmann::json discretization = setupJson["model"]["unit_" + unitID]["discretization"];
				discretization["USE_ANALYTIC_JACOBIAN"] = 1;

				if (pp.exists("RECONSTRUCTION"))
					discretization["RECONSTRUCTION"] = pp.getString("RECONSTRUCTION");
				if (pp.exists("GS_TYPE"))
					discretization["GS_TYPE"] = pp.getInt("GS_TYPE");
				if (pp.exists("MAX_KRYLOV"))
					discretization["MAX_KRYLOV"] = pp.getInt("MAX_KRYLOV");
				if (pp.exists("MAX_RESTARTS"))
					discretization["MAX_RESTARTS"] = pp.getInt("MAX_RESTARTS");
				if (pp.exists("SCHUR_SAFETY"))
					discretization["SCHUR_SAFETY"] = pp.getDouble("SCHUR_SAFETY");
				if (pp.exists("weno"))
				{
					pp.pushScope("weno");
					nlohmann::json weno;
					weno["WENO_ORDER"] = pp.getInt("WENO_ORDER");
					weno["WENO_EPS"] = pp.getDouble("WENO_EPS");
					weno["BOUNDARY_MODEL"] = pp.getInt("BOUNDARY_MODEL");
					discretization["weno"] = weno;
					pp.popScope();
				}
				setupJson["model"]["unit_" + unitID]["discretization"] = discretization;
				pp.popScope();
			}
			else
			{
				// Check for units that dont have a spatial discretization. The reference files
				// predate the interface update, so the stirred tank is recognized under the name
				// it carried then as well.
				const std::string refUnitType = pp.getString("UNIT_TYPE");
				if ((refUnitType != "STIRRED_TANK") && (refUnitType != "CSTR"))
				{
					pp.pushScope("discretization");
					nlohmann::json discretization = setupJson["model"]["unit_" + unitID]["discretization"];
					discretization["USE_ANALYTIC_JACOBIAN"] = 1;

					if (pp.exists("NBOUND"))
						discretization["NBOUND"] = pp.getIntArray("NBOUND"); // note: in the future this might be included somewhere else in the setup as its part of the model
					if (pp.exists("RECONSTRUCTION"))
						discretization["RECONSTRUCTION"] = pp.getString("RECONSTRUCTION");
					if (pp.exists("GS_TYPE"))
						discretization["GS_TYPE"] = pp.getInt("GS_TYPE");
					if (pp.exists("MAX_KRYLOV"))
						discretization["MAX_KRYLOV"] = pp.getInt("MAX_KRYLOV");
					if (pp.exists("MAX_RESTARTS"))
						discretization["MAX_RESTARTS"] = pp.getInt("MAX_RESTARTS");
					if (pp.exists("SCHUR_SAFETY"))
						discretization["SCHUR_SAFETY"] = pp.getDouble("SCHUR_SAFETY");
					if (pp.exists("PAR_GEOM")) // note: in the future this might be included somewhere else in the setup as its part of the model
						discretization["PAR_GEOM"] = pp.getStringArray("PAR_GEOM");
					if (pp.exists("weno"))
					{
						pp.pushScope("weno");
						nlohmann::json weno;
						weno["WENO_ORDER"] = pp.getInt("WENO_ORDER");
						weno["WENO_EPS"] = pp.getDouble("WENO_EPS");
						weno["BOUNDARY_MODEL"] = pp.getInt("BOUNDARY_MODEL");
						discretization["weno"] = weno;
						pp.popScope();
					}
					setupJson["model"]["unit_" + unitID]["discretization"] = discretization;
					pp.popScope();
				}
			}
		}

		pp.popScope(); // unit scope
		pp.popScope(); // model scope

		pp.pushScope("solver");
		if (pp.exists("CONSISTENT_INIT_MODE"))
			setupJson["solver"]["CONSISTENT_INIT_MODE"] = pp.getInt("CONSISTENT_INIT_MODE");
		if (pp.exists("CONSISTENT_INIT_MODE_SENS"))
			setupJson["solver"]["CONSISTENT_INIT_MODE_SENS"] = pp.getInt("CONSISTENT_INIT_MODE_SENS");
		//setupJson["solver"]["NTHREADS"] = pp.getInt("NTHREADS");
		nlohmann::json timeIntegrator;
		pp.pushScope("time_integrator");
		timeIntegrator["ABSTOL"] = copy ? pp.getDouble("ABSTOL") : 1e-8;
		timeIntegrator["ALGTOL"] = copy ? pp.getDouble("ALGTOL") : 1e-8;
		timeIntegrator["RELTOL"] = copy ? pp.getDouble("RELTOL") : 1e-6;
		timeIntegrator["INIT_STEP_SIZE"] = copy ? pp.getDouble("INIT_STEP_SIZE") : 1e-10;
		timeIntegrator["MAX_STEPS"] = copy ? pp.getInt("MAX_STEPS") : 1000000;
		if(pp.exists("USE_MODIFIED_NEWTON") && copy)
			timeIntegrator["USE_MODIFIED_NEWTON"] = pp.getBool("USE_MODIFIED_NEWTON");
		pp.popScope();
		setupJson["solver"]["time_integrator"] = timeIntegrator;
		pp.popScope();
	}

	int copySensitivities(cadet::IParameterProvider& pp, nlohmann::json& setupJson, const std::string unitID)
	{
		// copy over sensitivity settings
		if (!pp.exists("sensitivity"))
			return 0;

		pp.pushScope("sensitivity");
		nlohmann::json sens;
		sens["NSENS"] = pp.getInt("NSENS");
		sens["SENS_METHOD"] = pp.getString("SENS_METHOD");

		for (int sensID = 0; true; sensID++)
		{
			std::string sensParam = std::to_string(sensID);
			sensParam = "param_" + std::string(3 - sensParam.length(), '0') + sensParam;
			if (!pp.exists(sensParam))
				break;
			pp.pushScope(sensParam);
			nlohmann::json sens_param;
			sens_param["SENS_NAME"] = pp.getString("SENS_NAME");
			if (sens_param["SENS_NAME"] == "PAR_DIFFUSION")
				sens_param["SENS_NAME"] = "PORE_DIFFUSION";
			else if (sens_param["SENS_NAME"] == "PAR_SURFDIFFUSION")
				sens_param["SENS_NAME"] = "SURFACE_DIFFUSION";
			sens_param["SENS_COMP"] = pp.getInt("SENS_COMP");
			sens_param["SENS_BOUNDPHASE"] = pp.getInt("SENS_BOUNDPHASE");
			sens_param["SENS_PARTYPE"] = pp.getInt("SENS_PARTYPE");
			sens_param["SENS_REACTION"] = pp.getInt("SENS_REACTION");
			sens_param["SENS_SECTION"] = pp.getInt("SENS_SECTION");
			sens_param["SENS_UNIT"] = pp.getInt("SENS_UNIT");
			sens[sensParam] = sens_param;
			pp.popScope();
		}

		pp.popScope();
		setupJson["sensitivity"] = sens;

		return sens["NSENS"];
	}

	void copyMultiplexData(cadet::IParameterProvider& pp, nlohmann::json& setupJson, const std::string unitID)
	{
		pp.pushScope("model");
		pp.pushScope("unit_"+unitID);

		if (pp.exists("COL_DISPERSION_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["COL_DISPERSION_MULTIPLEX"] = pp.getInt("COL_DISPERSION_MULTIPLEX");

		if (pp.exists("FILM_DIFFUSION_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["FILM_DIFFUSION_MULTIPLEX"] = pp.getInt("FILM_DIFFUSION_MULTIPLEX");

		if (pp.exists("ADSORPTION_MODEL_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["ADSORPTION_MODEL_MULTIPLEX"] = pp.getInt("ADSORPTION_MODEL_MULTIPLEX");

		if (pp.exists("PORE_DIFFUSION_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["PORE_DIFFUSION_MULTIPLEX"] = pp.getInt("PORE_DIFFUSION_MULTIPLEX");

		if (pp.exists("SURFACE_DIFFUSION_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["SURFACE_DIFFUSION_MULTIPLEX"] = pp.getInt("SURFACE_DIFFUSION_MULTIPLEX");

		if (pp.exists("PORE_ACCESSIBILITY_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["PORE_ACCESSIBILITY_MULTIPLEX"] = pp.getInt("PORE_ACCESSIBILITY_MULTIPLEX");

		if (pp.exists("REACTION_MODEL_PARTICLES_MULTIPLEX"))
			setupJson["model"]["unit_" + unitID]["REACTION_MODEL_PARTICLES_MULTIPLEX"] = pp.getInt("REACTION_MODEL_PARTICLES_MULTIPLEX");

		pp.popScope();
		pp.popScope();
	}

	void copyReturnData(cadet::IParameterProvider& pp, nlohmann::json& setupJson, const std::string unitID)
	{
		// copy over return settings
		pp.pushScope("return");

		nlohmann::json ret;
		{
			pp.pushScope("unit_" + unitID);
			nlohmann::json ret_unit;

			if (pp.exists("WRITE_COORDINATES"))
				ret_unit["WRITE_COORDINATES"] = pp.getInt("WRITE_COORDINATES");

			if (pp.exists("WRITE_SOLUTION_BULK"))
				ret_unit["WRITE_SOLUTION_BULK"] = pp.getInt("WRITE_SOLUTION_BULK");

			if (pp.exists("WRITE_SOLUTION_OUTLET"))
				ret_unit["WRITE_SOLUTION_OUTLET"] = pp.getInt("WRITE_SOLUTION_OUTLET");

			if (pp.exists("WRITE_SOLUTION_LAST"))
				ret_unit["WRITE_SOLUTION_LAST"] = pp.getInt("WRITE_SOLUTION_LAST");

			if (pp.exists("WRITE_SENS_BULK"))
				ret_unit["WRITE_SENS_BULK"] = pp.getInt("WRITE_SENS_BULK");

			if (pp.exists("WRITE_SENS_OUTLET"))
				ret_unit["WRITE_SENS_OUTLET"] = pp.getInt("WRITE_SENS_OUTLET");

			if (pp.exists("WRITE_SENS_LAST"))
				ret_unit["WRITE_SENS_LAST"] = pp.getInt("WRITE_SENS_LAST");

			if (pp.exists("WRITE_SOLUTION_FLUX"))
				ret_unit["WRITE_SOLUTION_FLUX"] = pp.getInt("WRITE_SOLUTION_FLUX");

			if (pp.exists("WRITE_SOLUTION_INLET"))
				ret_unit["WRITE_SOLUTION_INLET"] = pp.getInt("WRITE_SOLUTION_INLET");

			if (pp.exists("WRITE_SOLUTION_PARTICLE"))
				ret_unit["WRITE_SOLUTION_PARTICLE"] = pp.getInt("WRITE_SOLUTION_PARTICLE");

			if (pp.exists("WRITE_SOLUTION_SOLID"))
				ret_unit["WRITE_SOLUTION_SOLID"] = pp.getInt("WRITE_SOLUTION_SOLID");

			if (pp.exists("WRITE_SOLUTION_VOLUME"))
				ret_unit["WRITE_SOLUTION_VOLUME"] = pp.getInt("WRITE_SOLUTION_VOLUME");

			ret["unit_" + unitID] = ret_unit;
			pp.popScope();
		}

		if (pp.exists("SPLIT_COMPONENTS_DATA"))
			ret["SPLIT_COMPONENTS_DATA"] = pp.getInt("SPLIT_COMPONENTS_DATA");
		if (pp.exists("SPLIT_PORTS_DATA"))
			ret["SPLIT_PORTS_DATA"] = pp.getInt("SPLIT_PORTS_DATA");
		if (pp.exists("WRITE_SOLUTION_TIMES"))
			ret["WRITE_SOLUTION_TIMES"] = pp.getInt("WRITE_SOLUTION_TIMES");
		pp.popScope();
		setupJson["return"] = ret;
	}

	void reverseFlow(cadet::JsonParameterProvider& jpp)
	{
		int level = 0;

		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_000"))
		{
			jpp.pushScope("unit_000");
			++level;
		}

		jpp.set("FLOW_DIRECTION", -jpp.getDouble("FLOW_DIRECTION"));

		for (int l = 0; l < level; ++l)
			jpp.popScope();
	}

	void setFlowDirection(cadet::JsonParameterProvider& jpp, bool forward)
	{
		int level = 0;

		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_000"))
		{
			jpp.pushScope("unit_000");
			++level;
		}

		jpp.set("FLOW_DIRECTION", forward ? 1.0 : -1.0);

		for (int l = 0; l < level; ++l)
			jpp.popScope();
	}

	unsigned int fluxOffsetOfColumnUnitOp(cadet::IUnitOperation* unit)
	{
		// Obtain offset to fluxes
		FluxOffsetExtractionRecorder foer;
		unit->reportSolutionStructure(foer);
		return foer.fluxOffset();
	}

	void testForwardBackward(cadet::JsonParameterProvider jpp, double absTol, double relTol)
	{
		// Forward flow
		cadet::Driver drvFwd;
		drvFwd.configure(jpp);
		drvFwd.run();

		// Backward flow
		reverseFlow(jpp);
		cadet::Driver drvBwd;
		drvBwd.configure(jpp);
		drvBwd.run();

		cadet::InternalStorageUnitOpRecorder const* const fwdData = drvFwd.solution()->unitOperation(0);
		cadet::InternalStorageUnitOpRecorder const* const bwdData = drvBwd.solution()->unitOperation(0);

		double const* fwdInlet = fwdData->inlet();
		double const* fwdOutlet = fwdData->outlet();
		double const* bwdInlet = bwdData->inlet();
		double const* bwdOutlet = bwdData->outlet();

		const unsigned int nComp = fwdData->numComponents();
		for (unsigned int i = 0; i < fwdData->numDataPoints() * fwdData->numInletPorts() * nComp; ++i, ++fwdInlet, ++fwdOutlet, ++bwdInlet, ++bwdOutlet)
		{
			// Forward flow inlet = backward flow outlet
			CAPTURE(i);
			CHECK((*fwdInlet) == makeApprox(*bwdInlet, relTol, absTol));

			// Forward flow outlet = backward flow inlet
			CAPTURE(i);
			CHECK((*fwdOutlet) == makeApprox(*bwdOutlet, relTol, absTol));
		}
	}

	void testEqualResults(cadet::JsonParameterProvider jpp1, cadet::JsonParameterProvider jpp2, double absTol, double relTol, int unitID)
	{
		cadet::Driver drv1;
		drv1.configure(jpp1);
		drv1.run();

		cadet::Driver drv2;
		drv2.configure(jpp2);
		drv2.run();

		cadet::InternalStorageUnitOpRecorder const* const test1Data = drv1.solution()->unitOperation(unitID);
		cadet::InternalStorageUnitOpRecorder const* const test2Data = drv2.solution()->unitOperation(unitID);

		double const* test1Inlet = test1Data->inlet();
		double const* test1Outlet = test1Data->outlet();
		double const* test2Inlet = test2Data->inlet();
		double const* test2Outlet = test2Data->outlet();

		const unsigned int nComp = test1Data->numComponents();
		for (unsigned int i = 0; i < test1Data->numDataPoints() * test1Data->numInletPorts() * nComp; ++i, ++test1Inlet, ++test1Outlet, ++test2Inlet, ++test2Outlet)
		{
			// Forward flow inlet = backward flow outlet
			CAPTURE(i);
			CHECK((*test1Inlet) == makeApprox(*test2Inlet, relTol, absTol));

			// Forward flow outlet = backward flow inlet
			CAPTURE(i);
			CHECK((*test1Outlet) == makeApprox(*test2Outlet, relTol, absTol));
		}
	}

	void testForwardBackward(const char* uoType, FVParams disc, double absTol, double relTol)
	{
		SECTION("Forward vs backward flow (WENO=" + std::to_string(disc.getWenoOrder()) + ")")
		{
			// Use Load-Wash-Elution test case
			cadet::JsonParameterProvider jpp = createLWE(uoType, "FV");
			disc.setDisc(jpp);

			testForwardBackward(jpp, absTol, relTol);
		}
	}

	void testForwardBackward(const char* uoType, DGParams disc, double absTol, double relTol)
	{
		SECTION("Forward vs backward flow (DG integration mode " + std::to_string(disc.getIntegrationMode()) + ")")
		{
			// Use Load-Wash-Elution test case
			cadet::JsonParameterProvider jpp = createLWE(uoType, "DG");
			disc.setDisc(jpp);

			if (static_cast<std::string>(uoType).substr(0, 7) == "FRUSTUM")
			{
				jpp.pushScope("model");
				jpp.pushScope("unit_000");
				jpp.set("CROSS_SECTION_AREA_SMALL_END", jpp.getDouble("CROSS_SECTION_AREA_LARGE_END"));
				jpp.popScope();
				jpp.popScope();
			}
			else if (static_cast<std::string>(uoType).substr(0, 6) == "RADIAL")
			{
				// Forward and backward flow only match when the cross-sectional area is (nearly)
				// constant along the flow path. The default LWE geometry yields different results
				// for fowd and bwd flow, so we override the geometry here.
				jpp.pushScope("model");
				jpp.pushScope("unit_000");
				const double pi = 3.14159265358979323846;
				const double bedLength = 0.01; // same radial extent as the default geometry
				const double rInner = 1000.0; // large compared to bedLength -> area varies only slightly
				const double rOuter = rInner + bedLength;
				const double area = jpp.getDouble("CROSS_SECTION_AREA_OUTER"); // keep the same area/velocity scale as the default geometry
				const double height = area / (2.0 * pi * rInner);
				jpp.set("CYLINDER_HEIGHT", height);
				jpp.set("BED_LENGTH", bedLength);
				jpp.set("CROSS_SECTION_AREA_INNER", 2.0 * pi * rInner * height); // optional, only used as a double-check
				jpp.set("CROSS_SECTION_AREA_OUTER", 2.0 * pi * rOuter * height);
				jpp.popScope();
				jpp.popScope();
			}

			testForwardBackward(jpp, absTol, relTol);
		}
	}

	void testAnalyticBenchmark(cadet::JsonParameterProvider jpp, const char* refFileRelPath, bool forwardFlow, bool dynamicBinding, double absTol, double relTol)
	{
		if (!forwardFlow)
			reverseFlow(jpp);

		// Run simulation
		cadet::Driver drv;
		drv.configure(jpp);
		drv.run();

		// Read reference data from test file
		const std::string refFile = std::string(getTestDirectory()) + std::string(refFileRelPath);
		ReferenceDataReader rd(refFile.c_str());
		const std::vector<double> time = rd.time();
		const std::vector<double> ref = (dynamicBinding ? rd.analyticDynamic() : rd.analyticQuasiStationary());

		// Get data from simulation
		cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
		double const* outlet = simData->outlet();

		// Compare
		for (unsigned int i = 0; i < simData->numDataPoints() * simData->numComponents() * simData->numInletPorts(); ++i, ++outlet)
		{
			// Note that the simulation only saves the chromatogram at multiples of 2 (i.e., 0s, 2s, 4s, ...)
			// whereas the reference solution is given at every second (0s, 1s, 2s, 3s, ...)
			// Thus, we only take the even indices of the reference array
			CAPTURE(time[2 * i]);
			CHECK((*outlet) == makeApprox(ref[2 * i], relTol, absTol));
		}
	}

	void testAnalyticBenchmark(const char* uoType, const char* refFileRelPath, bool forwardFlow, bool dynamicBinding, DiscParams& disc, const std::string method, double absTol, double relTol)
	{
		const std::string fwdStr = (forwardFlow ? "forward" : "backward");
		SECTION(method + ": Analytic " + fwdStr + " flow with " + (dynamicBinding ? "dynamic" : "quasi-stationary") + " binding")
		{
			// Setup simulation
			cadet::JsonParameterProvider jpp = createLinearBenchmark(dynamicBinding, false, uoType, method);
			disc.setDisc(jpp);

			testAnalyticBenchmark(jpp, refFileRelPath, forwardFlow, dynamicBinding, absTol, relTol);
		}
	}

	void testAnalyticBenchmark(const char* uoType, const char* refFileRelPath, bool forwardFlow, bool dynamicBinding, FVParams& disc, double absTol, double relTol)
	{
		testAnalyticBenchmark(uoType, refFileRelPath, forwardFlow, dynamicBinding, disc, "FV", absTol, relTol);
	}

	void testAnalyticBenchmark(const char* uoType, const char* refFileRelPath, bool forwardFlow, bool dynamicBinding, DGParams& disc, double absTol, double relTol)
	{
		testAnalyticBenchmark(uoType, refFileRelPath, forwardFlow, dynamicBinding, disc, "DG", absTol, relTol);
	}

	void testAnalyticNonBindingBenchmark(const char* uoType, const char* refFileRelPath, bool forwardFlow, DiscParams& disc, const std::string method, double absTol, double relTol)
	{
		const std::string fwdStr = (forwardFlow ? "forward" : "backward");
		SECTION(method + ": Analytic " + fwdStr + " flow")
		{
			// Setup simulation
			cadet::JsonParameterProvider jpp = createLinearBenchmark(true, true, uoType, method);
			disc.setDisc(jpp);

			if (!forwardFlow)
				reverseFlow(jpp);

			// Run simulation
			cadet::Driver drv;
			drv.configure(jpp);
			drv.run();

			// Read reference data from test file
			const std::string refFile = std::string(getTestDirectory()) + std::string(refFileRelPath);
			ReferenceDataReader rd(refFile.c_str());
			const std::vector<double> time = rd.time();
			const std::vector<double> ref = rd.analyticDynamic();

			// Get data from simulation
			cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
			double const* outlet = simData->outlet();

			// Compare
			for (unsigned int i = 0; i < simData->numDataPoints() * simData->numComponents() * simData->numInletPorts(); ++i, ++outlet)
			{
				CAPTURE(time[i]);
				CHECK((*outlet) == makeApprox(ref[i], relTol, absTol));
			}
		}
	}

	void testAnalyticNonBindingBenchmark(const char* uoType, const char* refFileRelPath, bool forwardFlow, FVParams& disc, double absTol, double relTol)
	{
		testAnalyticNonBindingBenchmark(uoType, refFileRelPath, forwardFlow, disc, "FV", absTol, relTol);
	}

	void testAnalyticNonBindingBenchmark(const char* uoType, const char* refFileRelPath, bool forwardFlow, DGParams& disc, double absTol, double relTol)
	{
		testAnalyticNonBindingBenchmark(uoType, refFileRelPath, forwardFlow, disc, "DG", absTol, relTol);
	}
	////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	/**
	 * @brief Determines a flow rate that gives the configured column a representative velocity
	 * @details The flow through area of the column test models spans several orders of magnitude:
	 *          the load-wash-elution models use the area of a 1 cm column, whereas the linear
	 *          benchmark models carry a large area so that a flow rate of one reproduces the
	 *          velocity they were originally set up with. A single flow rate would therefore run
	 *          one of them far below the dispersive transport, which is why the flow rate is
	 *          derived from the geometry at hand instead.
	 * @param [in] jpp Unit operation configuration
	 * @return Volumetric flow rate, or a non-positive value if the geometry could not be read
	 */
	double representativeFlowRate(cadet::JsonParameterProvider& jpp)
	{
		const double velocity = 5.75e-4; //!< Interstitial velocity to aim for

		int level = 0;
		if (jpp.exists("model"))
		{
			jpp.pushScope("model");
			++level;
		}
		if (jpp.exists("unit_000"))
		{
			jpp.pushScope("unit_000");
			++level;
		}

		// The inlet of the radial flow cylinder shell is its outer shell, the inlet of the frustum
		// is its large end
		double area = -1.0;
		for (const std::string field : { "CROSS_SECTION_AREA", "CROSS_SECTION_AREA_OUTER", "CROSS_SECTION_AREA_LARGE_END" })
		{
			if (jpp.exists(field) && !jpp.isArray(field))
			{
				area = jpp.getDouble(field);
				break;
			}
		}

		// The lumped rate model without pores runs its transport on the total porosity, every
		// other column on the interstitial one. The two only differ by a factor here, which does
		// not matter for putting the convection term on a scale that the transport actually sees.
		double porosity = 1.0;
		for (const std::string field : { "COL_POROSITY", "TOTAL_POROSITY" })
		{
			if (jpp.exists(field) && !jpp.isArray(field))
			{
				porosity = jpp.getDouble(field);
				break;
			}
		}

		for (int l = 0; l < level; ++l)
			jpp.popScope();

		return (area > 0.0) ? velocity * area * porosity : -1.0;
	}

	/**
	 * @brief Imposes a flow rate on a column unit operation under test
	 * @details The interstitial velocity of a column unit operation is only ever set through
	 *          setFlowRates(); there is no VELOCITY field in the unit operation configuration any
	 *          more. A unit operation test that imposes no flow rate therefore runs at zero
	 *          velocity and never exercises the convection term, which is why one is imposed here
	 *          whenever the caller does not prescribe it. Unit operations with more than one inlet
	 *          port (the 2D models and the multi channel transport model) need one flow rate per
	 *          port and are left to their caller.
	 * @param [in,out] unit Unit operation to impose the flow rate on
	 * @param [in] jpp Configuration of @p unit, used to derive a flow rate if none is given
	 * @param [in] flowRate Flow rate prescribed by the caller, one entry per inlet port, or empty
	 */
	void imposeFlowRate(cadet::IUnitOperation* unit, cadet::JsonParameterProvider& jpp, const std::vector<double>& flowRate)
	{
		std::vector<double> rates = flowRate;
		if (rates.empty())
		{
			const double derived = representativeFlowRate(jpp);
			if ((unit->numInletPorts() != 1u) || (derived <= 0.0))
				return;

			rates.push_back(derived);
		}

		// setFlowRates() reads one entry per inlet port. A caller may hand over more than that:
		// test2DColumnJacobian() reads the flow rates of the reference file once and then runs the
		// same unit with fewer radial elements, and hence fewer ports, than the file prescribes.
		REQUIRE(rates.size() >= unit->numInletPorts());

		// The actives are created here and not by the caller so that they are fresh after the
		// number of AD directions has been set, which keeps all of their gradient slots zero
		std::vector<cadet::active> adRates(rates.size());
		for (std::size_t i = 0; i < rates.size(); ++i)
			adRates[i] = rates[i];

		unit->setFlowRates(adRates.data(), adRates.data());
	}

	void testJacobianAD(cadet::JsonParameterProvider& jpp, const double absTolFDpattern, const double absTolAD, const std::vector<double> flowRate)
	{
		cadet::ad::setDirections(cadet::ad::getMaxDirections()); // AD directions needed in createAndConfigureUnit but requiredADdirs not known before configureModelDiscretization (which is called in configureUnit)

		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		cadet::IUnitOperation* const unitAna = unitoperation::createAndConfigureUnit(jpp, *mb);
		cadet::IUnitOperation* const unitAD = unitoperation::createAndConfigureUnit(jpp, *mb);
		unitAD->useAnalyticJacobian(false);

		// Enable AD
		REQUIRE(unitAD->requiredADdirs() <= cadet::ad::getMaxDirections());

		// An active zeroes its gradient only over the currently set number of AD directions, and the count is
		// raised to the maximum again below, so allocate these before lowering it.
		cadet::active* adRes = new cadet::active[unitAD->numDofs()];
		cadet::active* adY = new cadet::active[unitAD->numDofs()];

		cadet::ad::setDirections(unitAD->requiredADdirs());

		// Obtain memory for state, Jacobian multiply direction, Jacobian column
		std::vector<double> y(unitAD->numDofs(), 0.0);
		std::vector<double> jacDir(unitAD->numDofs(), 0.0);
		std::vector<double> jacCol1(unitAD->numDofs(), 0.0);
		std::vector<double> jacCol2(unitAD->numDofs(), 0.0);

		// Fill state vector with some values
		util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unitAna->numDofs());
		// util::populate(y.data(), [](unsigned int idx) { return 1.0; }, unitAna->numDofs());

		// Setup matrices
		const AdJacobianParams noAdParams{ nullptr, nullptr, 0u };
		const AdJacobianParams adParams{ adRes, adY, 0u };
		unitAD->prepareADvectors(adParams);

		cadet::ad::setDirections(cadet::ad::getMaxDirections());

		// Set velocity from flow rates after setDirections, see imposeFlowRate()
		imposeFlowRate(unitAna, jpp, flowRate);
		imposeFlowRate(unitAD, jpp, flowRate);

		const ConstSimulationState simState{y.data(), nullptr};
		unitAna->notifyDiscontinuousSectionTransition(0.0, 0u, simState, noAdParams);
		unitAD->notifyDiscontinuousSectionTransition(0.0, 0u, simState, adParams);

		// Compute state Jacobian
		const SimulationTime simTime{0.0, 0u};
		cadet::util::ThreadLocalStorage tls;
		tls.resize(unitAna->threadLocalMemorySize());

		unitAna->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
		unitAD->residualWithJacobian(simTime, simState, jacDir.data(), adParams, tls);
		std::fill(jacDir.begin(), jacDir.end(), 0.0);

		// Compare Jacobians
		if (absTolFDpattern < 1E+10)
		{
			cadet::test::checkJacobianPatternFD(unitAna, unitAD, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, absTolFDpattern);
			cadet::test::checkJacobianPatternFD(unitAna, unitAna, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, absTolFDpattern);
		}
		cadet::test::compareJacobian(unitAna, unitAD, nullptr, nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), absTolAD);
//				cadet::test::compareJacobianFD(unitAna, unitAD, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data());

		delete[] adRes;
		delete[] adY;
		mb->destroyUnitOperation(unitAna);
		mb->destroyUnitOperation(unitAD);
		destroyModelBuilder(mb);
	}

	void testJacobianFD(cadet::JsonParameterProvider& jpp, const double h, const double absTol, const double relTol, const active* flowRate)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		cadet::IUnitOperation* const unit = unitoperation::createAndConfigureUnit(jpp, *mb);

		// Obtain memory for state, Jacobian multiply direction, Jacobian column
		std::vector<double> y(unit->numDofs(), 0.0);
		std::vector<double> jacDir(unit->numDofs(), 0.0);
		std::vector<double> jacCol1(unit->numDofs(), 0.0);
		std::vector<double> jacCol2(unit->numDofs(), 0.0);

		// Fill state vector with some values
		util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unit->numDofs());

		// Setup matrices
		const AdJacobianParams noAdParams{nullptr, nullptr, 0u};

		if (flowRate) //  for 2D units, velocity needs to be determined from flow rates
			unit->setFlowRates(flowRate, flowRate);
		else
			imposeFlowRate(unit, jpp, {});

		const ConstSimulationState simState{y.data(), nullptr};
		unit->notifyDiscontinuousSectionTransition(0.0, 0u, simState, noAdParams);

		// Compute state Jacobian
		const SimulationTime simTime{0.0, 0u};
		cadet::util::ThreadLocalStorage tls;
		tls.resize(unit->threadLocalMemorySize());

		unit->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
		std::fill(jacDir.begin(), jacDir.end(), 0.0);

		cadet::test::compareJacobianFD(unit, unit, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, h, absTol, relTol);

		mb->destroyUnitOperation(unit);
		destroyModelBuilder(mb);
	}

	void testJacobianDynamicFlowRate(cadet::JsonParameterProvider& jpp, const double flowRateFactor, const std::vector<double>& flowRate)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		// unitDyn enters the time section with the section flow rate and is set to the changed flow
		// rate afterwards, unitRef enters the time section with the changed flow rate right away
		cadet::IUnitOperation* const unitDyn = unitoperation::createAndConfigureUnit(jpp, *mb);
		cadet::IUnitOperation* const unitRef = unitoperation::createAndConfigureUnit(jpp, *mb);

		// Obtain memory for state, Jacobian multiply direction, Jacobian column
		std::vector<double> y(unitDyn->numDofs(), 0.0);
		std::vector<double> jacDir(unitDyn->numDofs(), 0.0);
		std::vector<double> jacCol1(unitDyn->numDofs(), 0.0);
		std::vector<double> jacCol2(unitDyn->numDofs(), 0.0);

		// Fill state vector with some values
		util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unitDyn->numDofs());

		const AdJacobianParams noAdParams{nullptr, nullptr, 0u};
		const ConstSimulationState simState{y.data(), nullptr};

		// The flow rate of the section, either the one given or the one imposeFlowRate() derives
		std::vector<double> sectionFlowRate = flowRate;
		if (sectionFlowRate.empty())
		{
			REQUIRE(unitDyn->numInletPorts() == 1u);
			sectionFlowRate.push_back(representativeFlowRate(jpp));
			REQUIRE(sectionFlowRate[0] > 0.0);
		}

		std::vector<double> changedFlowRate(sectionFlowRate.size());
		for (std::size_t i = 0; i < sectionFlowRate.size(); ++i)
			changedFlowRate[i] = sectionFlowRate[i] * flowRateFactor;

		// Enter the time section, in the order ModelSystem uses
		imposeFlowRate(unitDyn, jpp, sectionFlowRate);
		unitDyn->notifyDiscontinuousSectionTransition(0.0, 0u, simState, noAdParams);

		// A dynamic flow rate changes the velocity within the time section: setFlowRates() is called
		// again before the residual, without a section transition in between
		imposeFlowRate(unitDyn, jpp, changedFlowRate);

		imposeFlowRate(unitRef, jpp, changedFlowRate);
		unitRef->notifyDiscontinuousSectionTransition(0.0, 0u, simState, noAdParams);

		// Compute state Jacobians
		const SimulationTime simTime{0.0, 0u};
		cadet::util::ThreadLocalStorage tls;
		tls.resize(unitDyn->threadLocalMemorySize());

		unitDyn->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
		unitRef->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
		std::fill(jacDir.begin(), jacDir.end(), 0.0);

		cadet::test::compareJacobian(unitDyn, unitRef, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data());

		mb->destroyUnitOperation(unitDyn);
		mb->destroyUnitOperation(unitRef);
		destroyModelBuilder(mb);
	}

	void testJacobianForwardBackward(cadet::JsonParameterProvider& jpp, const double absTolFDpattern)
	{
		// Enable AD
		cadet::ad::setDirections(cadet::ad::getMaxDirections()); // AD directions needed in createAndConfigureUnit but requiredADdirs not know before configureModelDiscretization (which is called in configureUnit)

		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		// Use some test case parameters
//		const unsigned int nComp = jpp.getInt("NCOMP");

		cadet::IUnitOperation* const unitAna = unitoperation::createAndConfigureUnit(jpp, *mb);
		cadet::IUnitOperation* const unitAD = unitoperation::createAndConfigureUnit(jpp, *mb);
		unitAD->useAnalyticJacobian(false);

		// Seeding writes one AD direction per required direction. An active only has room for
		// getMaxDirections() of them, so without this check the seeding below runs off the end of its
		// gradient array. Simulations get the same check from the Simulator.
		REQUIRE(unitAD->requiredADdirs() <= cadet::ad::getMaxDirections());

		cadet::active* adRes = new cadet::active[unitAD->numDofs()];
		cadet::active* adY = new cadet::active[unitAD->numDofs()];

		// Obtain memory for state, Jacobian multiply direction, Jacobian column
		std::vector<double> y(unitAD->numDofs(), 0.0);
		std::vector<double> jacDir(unitAD->numDofs(), 0.0);
		std::vector<double> jacCol1(unitAD->numDofs(), 0.0);
		std::vector<double> jacCol2(unitAD->numDofs(), 0.0);

		// Fill state vector with some values
		util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unitAna->numDofs());
//			util::populate(y.data(), [](unsigned int idx) { return 1.0; }, unitAna->numDofs());

		// Setup matrices
		const AdJacobianParams noAdParams{nullptr, nullptr, 0u};
		const AdJacobianParams adParams{adRes, adY, 0u};
		unitAD->prepareADvectors(adParams);

		imposeFlowRate(unitAna, jpp, {});
		imposeFlowRate(unitAD, jpp, {});

		unitAna->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noAdParams);
		unitAD->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, adParams);

		SECTION("Forward then backward flow (nonzero state)")
		{
			// Compute state Jacobian
			const SimulationTime simTime{0.0, 0u};
			const ConstSimulationState simState{y.data(), nullptr};
			cadet::util::ThreadLocalStorage tls;
			tls.resize(unitAna->threadLocalMemorySize());

			unitAna->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
			unitAD->residualWithJacobian(simTime, simState, jacDir.data(), adParams, tls);
			std::fill(jacDir.begin(), jacDir.end(), 0.0);

			// Compare Jacobians
			cadet::test::checkJacobianPatternFD(unitAna, unitAD, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, absTolFDpattern);
			cadet::test::checkJacobianPatternFD(unitAna, unitAna, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, absTolFDpattern);
			cadet::test::compareJacobian(unitAna, unitAD, nullptr, nullptr, jacDir.data(), jacCol1.data(), jacCol2.data());
//				cadet::test::compareJacobianFD(unitAna, unitAD, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data());

				reverseFlow(jpp);
				REQUIRE(unitAna->configure(jpp));
				REQUIRE(unitAD->configure(jpp));

			// Setup
			unitAna->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noAdParams);
			unitAD->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, adParams);

			// Compute state Jacobian
			unitAna->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
			unitAD->residualWithJacobian(simTime, simState, jacDir.data(), adParams, tls);
			std::fill(jacDir.begin(), jacDir.end(), 0.0);

			// Compare Jacobians
			cadet::test::checkJacobianPatternFD(unitAna, unitAD, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, absTolFDpattern);
			cadet::test::checkJacobianPatternFD(unitAna, unitAna, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, absTolFDpattern);
//				cadet::test::compareJacobianFD(unitAD, unitAna, y.data(), jacDir.data(), nullptr, jacCol1.data(), jacCol2.data());
//				cadet::test::compareJacobianFD(unitAna, unitAD, y.data(), jacDir.data(), nullptr, jacCol1.data(), jacCol2.data());
			cadet::test::compareJacobian(unitAna, unitAD, nullptr, nullptr, jacDir.data(), jacCol1.data(), jacCol2.data());
		}

		delete[] adRes;
		delete[] adY;
		mb->destroyUnitOperation(unitAna);
		mb->destroyUnitOperation(unitAD);
		
		destroyModelBuilder(mb);
	}

	void testJacobianForwardBackward(const char* uoType, FVParams disc, const double absTolFDpattern)
	{
		SECTION("Forward vs backward flow Jacobian (WENO=" + std::to_string(disc.getWenoOrder()) + ")")
		{
			// Use Load-Wash-Elution test case
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "FV");
			disc.setDisc(jpp);

			testJacobianForwardBackward(jpp, absTolFDpattern);
		}
	}

	void testJacobianForwardBackward(const char* uoType, DGParams disc, const double absTolFDpattern)
	{
		SECTION("Forward vs backward flow Jacobian (DG integration mode " + std::to_string(disc.getIntegrationMode()) + ")")
		{
			// Use Load-Wash-Elution test case
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "DG");
			disc.setDisc(jpp);

			testJacobianForwardBackward(jpp, absTolFDpattern);
		}
	}

	void testJacobianWenoForwardBackwardFD(const std::string& uoType, const std::string& spatialMethod, int wenoOrder, double h, double absTol, double relTol)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		SECTION("Forward vs backward flow Jacobian (WENO=" + std::to_string(wenoOrder) + ")")
		{
			// Use some test case parameters
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
//			const unsigned int nComp = jpp.getInt("NCOMP");

			FVParams disc;
			disc.setBulkDiscParam("WENO_ORDER", static_cast<int>(wenoOrder));
			cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp, disc);

			// Obtain memory for state, Jacobian multiply direction, Jacobian column
			std::vector<double> y(unit->numDofs(), 0.0);
			std::vector<double> jacDir(unit->numDofs(), 0.0);
			std::vector<double> jacCol1(unit->numDofs(), 0.0);
			std::vector<double> jacCol2(unit->numDofs(), 0.0);

			// Fill state vector with some values
			util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unit->numDofs());
//			util::populate(y.data(), [](unsigned int idx) { return 1.0; }, unit->numDofs());

			// Setup matrices
			const AdJacobianParams noAdParams{nullptr, nullptr, 0u};
			imposeFlowRate(unit, jpp, {});
			unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noAdParams);

			SECTION("Forward then backward flow (nonzero state)")
			{
				// Compute state Jacobian
				const SimulationTime simTime{0.0, 0u};
				const ConstSimulationState simState{y.data(), nullptr};
				cadet::util::ThreadLocalStorage tls;
				tls.resize(unit->threadLocalMemorySize());

				unit->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
				std::fill(jacDir.begin(), jacDir.end(), 0.0);

				// Compare Jacobians
				cadet::test::checkJacobianPatternFD(unit, unit, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls);
				cadet::test::compareJacobianFD(unit, unit, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, h, absTol, relTol);

				reverseFlow(jpp);
				REQUIRE(unit->configure(jpp));

				// Setup
				unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noAdParams);

				// Compute state Jacobian
				unit->residualWithJacobian(simTime, simState, jacDir.data(), noAdParams, tls);
				std::fill(jacDir.begin(), jacDir.end(), 0.0);

				// Compare Jacobians
				cadet::test::checkJacobianPatternFD(unit, unit, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls);
				cadet::test::compareJacobianFD(unit, unit, y.data(), nullptr, jacDir.data(), jacCol1.data(), jacCol2.data(), tls, h, absTol, relTol);
			}

			mb->destroyUnitOperation(unit);
		}
		destroyModelBuilder(mb);
	}

	void testTimeDerivativeJacobianFD(const std::string& uoType, const std::string& spatialMethod, double h, double absTol, double relTol)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
		testTimeDerivativeJacobianFD(jpp, h, absTol, relTol);
	}

	void testTimeDerivativeJacobianFD(cadet::JsonParameterProvider& jpp, double h, double absTol, double relTol)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int bindMode = 0; bindMode < 2; ++bindMode)
		{
			const bool isKinetic = bindMode;
			SECTION(isKinetic ? "Kinetic binding" : "Quasi-stationary binding")
			{
				cadet::test::setBindingMode(jpp, isKinetic);

				cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

				cadet::util::ThreadLocalStorage tls;
				tls.resize(unit->threadLocalMemorySize());

				// Obtain memory for state, Jacobian multiply direction, Jacobian column
				const unsigned int nDof = unit->numDofs();
				std::vector<double> y(nDof, 0.0);
				std::vector<double> yDot(nDof, 0.0);
				std::vector<double> jacDir(nDof, 0.0);
				std::vector<double> jacCol1(nDof, 0.0);
				std::vector<double> jacCol2(nDof, 0.0);

				// Fill state vectors with some values
				util::populate(y.data(), [=](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, nDof);
				util::populate(yDot.data(), [=](unsigned int idx) {
					return std::abs(std::sin((idx + nDof) * 0.13)) + 1e-4;
				}, nDof);

				// Setup matrices
				unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, AdJacobianParams{nullptr, nullptr, 0u});

				// Compare Jacobians
				cadet::test::compareTimeDerivativeJacobianFD(unit, unit, y.data(), yDot.data(), jacDir.data(), jacCol1.data(), jacCol2.data(), tls, h, absTol, relTol);

				mb->destroyUnitOperation(unit);
			}
		}

		destroyModelBuilder(mb);
	}

	void testArrowHeadJacobianFD(const std::string& uoType, double h, double absTol, double relTol)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "FV");
		testArrowHeadJacobianFD(jpp, h, absTol, relTol);
	}

	void testArrowHeadJacobianFD(const std::string& uoType, bool dynamicBinding, double h, double absTol, double relTol)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "FV");
		setBindingMode(jpp, dynamicBinding);
		testArrowHeadJacobianFD(jpp, h, absTol, relTol);
	}

	void testArrowHeadJacobianFDVariableParSurfDiff(const std::string& uoType, double h, double absTol, double relTol)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "FV");
		setBindingMode(jpp, false);
		{
			auto ms = util::makeOptionalGroupScope(jpp, "model");
			auto us = util::makeOptionalGroupScope(jpp, "unit_000");
			auto ps = util::makeOptionalGroupScope(jpp, "particle_type_000");

			jpp.set("SURFACE_DIFFUSION_DEP", "LIQUID_SALT_EXPONENTIAL");
			jpp.set("SURFACE_DIFFUSION_EXPFACTOR", std::vector<double>{ 0.8, 1.6 });
			jpp.set("SURFACE_DIFFUSION_EXPARGMULT", std::vector<double>{ 1.3, 2.1 });
		}

		testArrowHeadJacobianFD(jpp, h, absTol, relTol);
	}

	void testJacobianADVariableParSurfDiff(const std::string& uoType, const std::string& spatialMethod, bool dynamicBinding)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
		setBindingMode(jpp, dynamicBinding);
		{
			auto ms = util::makeOptionalGroupScope(jpp, "model");
			auto us = util::makeOptionalGroupScope(jpp, "unit_000");
			auto ps = util::makeOptionalGroupScope(jpp, "particle_type_000");

			jpp.set("SURFACE_DIFFUSION_DEP", "LIQUID_SALT_EXPONENTIAL");
			jpp.set("SURFACE_DIFFUSION_EXPFACTOR", std::vector<double>{ 0.8, 1.6 });
			jpp.set("SURFACE_DIFFUSION_EXPARGMULT", std::vector<double>{ 1.3, 2.1 });
		}

		testJacobianAD(jpp, 1e-14);
	}

	void testJacobianADVariableFilmDiff(const std::string& uoType, const std::string& spatialMethod, bool dynamicBinding)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
		setBindingMode(jpp, dynamicBinding);
		{
			auto ms = util::makeOptionalGroupScope(jpp, "model");
			auto us = util::makeOptionalGroupScope(jpp, "unit_000");

			// VELOCITY_COEFF is no longer a JSON input field (velocity is now derived from
			// CROSS_SECTION_AREA*). Deliberately chosen well away from the model's actual
			// interstitial velocity (unlike the historical 5.75e-4, which happened to coincide
			// with it): this is what exposes a residual/Jacobian (or bulk/particle) inconsistency
			// in the FILM_DIFFUSION_DEP evaluation, since a calibration point that coincides with
			// the actual velocity makes the dependence numerically a no-op and would silently hide
			// such a bug (as it previously did for the bulk<->particle mismatch fixed alongside
			// this test change; see GeneralRateParticle/ParticleDiffusionOperator{FV,DG}).
			const double velocityCoeff = 5.75e-4 * 4.0;

			auto ps = util::makeOptionalGroupScope(jpp, "particle_type_000");

			const double filmDiff = jpp.getDoubleArray("FILM_DIFFUSION")[0];
			const double fdDepExp = 1.0 / 3.0;
			const double fdDepBase = filmDiff / std::pow(velocityCoeff, fdDepExp);

			jpp.set("FILM_DIFFUSION_DEP_BASE", fdDepBase);
			jpp.set("FILM_DIFFUSION_DEP_EXPONENT", fdDepExp);
			jpp.set("FILM_DIFFUSION_DEP_ABS", true);
		}

		testJacobianAD(jpp, 1e-14);
	}

	void testJacobianADVariableColDispersionVanDeemter(const std::string& uoType, const std::string& spatialMethod, bool dynamicBinding)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
		setBindingMode(jpp, dynamicBinding);
		{
			auto ms = util::makeOptionalGroupScope(jpp, "model");
			auto us = util::makeOptionalGroupScope(jpp, "unit_000");

			// A, B, C chosen to give an O(1) dependence factor H(v)*v/2 at this test
			// model's representative velocity scale (~5.75e-4, see testJacobianADVariableFilmDiff
			// above), so the resulting effective dispersion stays well-conditioned; the exact
			// values are otherwise arbitrary for a Jacobian-correctness check.
			jpp.set("COL_DISPERSION_DEP", "VAN_DEEMTER");
			jpp.set("COL_DISPERSION_DEP_A", 100.0);
			jpp.set("COL_DISPERSION_DEP_B", 0.5);
			jpp.set("COL_DISPERSION_DEP_C", 100000.0);

			if (spatialMethod == "DG")
			{
				// Required quadrature degree for the variable-dispersion integral whenever
				// COL_DISPERSION_DEP is set with DG bulk discretization; matches the POLYDEG
				// set for the bulk discretization by createColumnWithTwoCompLinearJson() above.
				jpp.set("DISPERSION_SPATIAL_DEPENDENCE_POLYDEG", 3);
			}
		}

		testJacobianAD(jpp, 1e-14);
	}

	void testJacobianADVariableColDispersionPowerLaw(const std::string& uoType, const std::string& spatialMethod, bool dynamicBinding, bool useCollocationDG)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
		setBindingMode(jpp, dynamicBinding);
		{
			auto ms = util::makeOptionalGroupScope(jpp, "model");
			auto us = util::makeOptionalGroupScope(jpp, "unit_000");

			if (useCollocationDG)
			{
				auto ds = util::makeOptionalGroupScope(jpp, "discretization");
				jpp.set("USE_COLLOCATION_DG", 1);
			}

			// D(x) = COL_DISPERSION * |v(x)|, i.e. COL_DISPERSION acts as a dispersivity. Note that
			// this dependence vanishes identically at zero velocity, so a nonzero flow rate has to be
			// imposed below for this test to exercise anything at all.
			// Rescale COL_DISPERSION by the representative interstitial velocity of this test model
			// (see createColumnWithTwoCompLinearJson(): all three geometries are dimensioned for
			// v ~ 5.75e-4 at the flow rate imposed below), so that the resulting effective dispersion
			// stays at the same magnitude as the constant-dispersion default and hence contributes to
			// the Jacobian at the same magnitude instead of being swamped by the other blocks.
			const double baseDispersion = jpp.getDouble("COL_DISPERSION");
			jpp.set("COL_DISPERSION", baseDispersion / 5.75e-4);
			jpp.set("COL_DISPERSION_DEP", "POWER_LAW");
			jpp.set("COL_DISPERSION_DEP_BASE", 1.0);
			jpp.set("COL_DISPERSION_DEP_EXPONENT", 1.0);

			if (spatialMethod == "DG")
			{
				// Required quadrature degree for the variable-dispersion integral whenever
				// COL_DISPERSION_DEP is set with DG bulk discretization; matches the POLYDEG
				// set for the bulk discretization by createColumnWithTwoCompLinearJson() above.
				jpp.set("DISPERSION_SPATIAL_DEPENDENCE_POLYDEG", 3);
			}
		}

		// Impose the flow rate the test models' geometry was dimensioned for (see
		// createColumnWithTwoCompLinearJson()), so that the interstitial velocity -- and hence the
		// velocity dependent dispersion coefficient -- is nonzero and, for the radial and frustum
		// geometries, actually varies over the column (by a factor of ~4 here).
		const double pi = 3.14159265358979323846;
		const double flowRate = 5.75e-4 * (pi * 0.01 * 0.01) * 0.37;

		testJacobianAD(jpp, 1e-14, std::numeric_limits<float>::epsilon() * 100.0, { flowRate });
	}

	void testArrowHeadJacobianFD(cadet::JsonParameterProvider& jpp, double h, double absTol, double relTol)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		cadet::IUnitOperation* const unitAna = unitoperation::createAndConfigureUnit(jpp, *mb);
		cadet::IUnitOperation* const unitFD = unitoperation::createAndConfigureUnit(jpp, *mb);

		cadet::util::ThreadLocalStorage tls;
		tls.resize(unitAna->threadLocalMemorySize());

		// Obtain offset to fluxes
		const unsigned int fluxOffset = fluxOffsetOfColumnUnitOp(unitFD);

		// Obtain memory for state, Jacobian multiply direction, Jacobian column
		std::vector<double> y(unitFD->numDofs(), 0.0);
		std::vector<double> jacDir(unitFD->numDofs(), 0.0);
		std::vector<double> jacCol1(unitFD->numDofs(), 0.0);
		std::vector<double> jacCol2(unitFD->numDofs(), 0.0);

		// Fill state vector with some values
		util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unitAna->numDofs());
//		util::populate(y.data(), [](unsigned int idx) { return 1.0; }, unitAna->numDofs());

		// Setup matrices
		const AdJacobianParams noParams{nullptr, nullptr, 0u};
		imposeFlowRate(unitAna, jpp, {});
		imposeFlowRate(unitFD, jpp, {});
		unitAna->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noParams);
		unitFD->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noParams);

		// Compute state Jacobian
		unitAna->residualWithJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), nullptr}, jacDir.data(), noParams, tls);
		unitFD->residualWithJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), nullptr}, jacDir.data(), noParams, tls);
		std::fill(jacDir.begin(), jacDir.end(), 0.0);

		// Compare Jacobians
		cadet::test::compareJacobianArrowHeadFD(
			[=, &tls](double const* lDir, double* res) -> void { unitFD->residual(SimulationTime{0.0, 0u}, ConstSimulationState{lDir, nullptr}, res, tls); }, 
			[&](double const* lDir, double* res) -> void { unitAna->multiplyWithJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), nullptr}, lDir, 1.0, 0.0, res); }, 
			y.data(), jacDir.data(), jacCol1.data(), jacCol2.data(), unitFD->numDofs(), fluxOffset, h, absTol, relTol);

		mb->destroyUnitOperation(unitAna);
		mb->destroyUnitOperation(unitFD);
		destroyModelBuilder(mb);
	}

	void testFwdSensJacobians(cadet::JsonParameterProvider jpp, double h, double absTol, double relTol, const bool hasBinding, const std::vector<std::string>& sensParamNames)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int bindMode = 0; bindMode < static_cast<int>(hasBinding) + 1; ++bindMode)
		{
			const bool isKinetic = bindMode;
			SECTION(hasBinding ? "No binding" : (isKinetic ? "Kinetic binding" : "Quasi-stationary binding"))
			{
				if (hasBinding)
					cadet::test::setBindingMode(jpp, isKinetic);
				cadet::ad::setDirections(cadet::ad::getMaxDirections()); // AD directions already needed in createAndConfigureUnit
				cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

				// Enable AD
				cadet::active* adRes = new cadet::active[unit->numDofs()];
				const AdJacobianParams adParams{adRes, nullptr, 0};
				unit->prepareADvectors(adParams);

				// Add a parameter sensitivity. Different unit operations expose different parameters
				// (e.g. not every geometry supports COL_DISPERSION sensitivities, and MultiChannelTransportModel
				// has no porosity at all), so sensParamNames lets each caller pick a parameter that
				// actually exists on its unit operation; the first matching name is used.
				bool dispSens = false;
				for (const std::string& sensParamName : sensParamNames)
				{
					dispSens = unit->setSensitiveParameter(makeParamId(hashStringRuntime(sensParamName), 0, CompIndep, ParTypeIndep, BoundStateIndep, ReactionIndep, SectionIndep), 0, 1.0);
					if (dispSens)
						break;
				}
				REQUIRE(dispSens);

				// Obtain memory for state, Jacobian multiply direction, Jacobian column
				const unsigned int nDof = unit->numDofs();
				const std::vector<double> zeros(nDof, 0.0);
				const std::vector<double> ones(nDof, 1.0);
				std::vector<double> y(nDof, 0.0);
				std::vector<double> yDot(nDof, 0.0);
				std::vector<double> jacDir(nDof, 0.0);
				std::vector<double> jacCol1(nDof, 0.0);
				std::vector<double> jacCol2(nDof, 0.0);
				std::vector<double> temp1(nDof, 0.0);
				std::vector<double> temp2(nDof, 0.0);
				std::vector<double> temp3(nDof, 0.0);

				std::vector<const double*> yS(1, zeros.data());
				std::vector<const double*> ySdot(1, zeros.data());
				std::vector<double*> resS(1, nullptr);

				cadet::util::ThreadLocalStorage tls;
				tls.resize(unit->threadLocalMemorySize());

				// Fill state vector with some values
				util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, nDof);
				util::populate(yDot.data(), [=](unsigned int idx) { return std::abs(std::sin((idx + nDof) * 0.13)) + 1e-4; }, nDof);

				// Setup matrices
				unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);

				// Calculate Jacobian
				unit->residualWithJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), yDot.data()}, jacDir.data(), adParams, tls);

				// Calculate parameter derivative
				unit->residualSensFwdAdOnly(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), yDot.data()}, adRes, tls);

				// Check state Jacobian
				cadet::test::compareJacobianFD(
					[&](double const* lDir, double* res) -> void {
						yS[0] = lDir;
						resS[0] = res;
						unit->residualSensFwdCombine(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), yDot.data()}, yS, ySdot, resS, adRes, temp1.data(), temp2.data(), temp3.data());
					}, 
					[&](double const* lDir, double* res) -> void { unit->multiplyWithJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), yDot.data()}, lDir, 1.0, 0.0, res); }, 
					zeros.data(), jacDir.data(), jacCol1.data(), jacCol2.data(), nDof, h, absTol, relTol);

				// Reset evaluation point
				yS[0] = zeros.data();
				ySdot[0] = zeros.data();

				// Check time derivative Jacobian
				cadet::test::compareJacobianFD(
					[&](double const* lDir, double* res) -> void {
						ySdot[0] = lDir;
						resS[0] = res;
						unit->residualSensFwdCombine(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), yDot.data()}, yS, ySdot, resS, adRes, temp1.data(), temp2.data(), temp3.data());
					}, 
					[&](double const* lDir, double* res) -> void { unit->multiplyWithDerivativeJacobian(SimulationTime{0.0, 0u}, ConstSimulationState{y.data(), yDot.data()}, lDir, res); }, 
					zeros.data(), jacDir.data(), jacCol1.data(), jacCol2.data(), nDof, h, absTol, relTol);

				delete[] adRes;
				mb->destroyUnitOperation(unit);
			}
		}

		destroyModelBuilder(mb);
	}

	// Exact integration DG does not provide a sensitivity with respect to the dispersion
	// coefficient and refers to collocation DG or FV instead, so the model is built with the
	// variant that supports every parameter under test.
	namespace
	{
		cadet::JsonParameterProvider createSensitivityLWE(const std::string& uoType, const std::string& spatialMethod)
		{
			cadet::JsonParameterProvider jpp = createLWE(uoType, spatialMethod);

			if (spatialMethod == "DG")
			{
				jpp.pushScope("model");
				jpp.pushScope("unit_000");
				jpp.pushScope("discretization");
				jpp.set("USE_COLLOCATION_DG", 1);
				jpp.popScope();
				jpp.popScope();
				jpp.popScope();
			}

			return jpp;
		}
	}

	void testFwdSensSolutionFD(const std::string& uoType, const std::string& spatialMethod, bool disableSensErrorTest, double const* fdStepSize, double const* absTols, double const* relTols, double const* passRates, double integratorAbsTol, double integratorRelTol)
	{
		// A two dimensional bulk names its dispersion per direction
		char const* const dispersionField = isTwoDimensionalBulk(uoType) ? "COL_DISPERSION_AXIAL" : "COL_DISPERSION";

		// A connection names its ports in the parameter id. A one dimensional column has a single
		// port, which is addressed by the port independent id, a two dimensional one has one per
		// radial zone and registers each pair separately.
		const cadet::ParameterId connectionParam = isTwoDimensionalBulk(uoType)
			? cadet::makeParamId("CONNECTION", cadet::UnitOpIndep, 0, 0, 1, 0, 0)
			: cadet::makeParamId("CONNECTION", cadet::UnitOpIndep, cadet::CompIndep, cadet::ParTypeIndep, 1, 0, 0);

		const std::vector<cadet::ParameterId> params = {
			cadet::makeParamId(dispersionField, 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep),
			cadet::makeParamId("CONST_COEFF", 1, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, 0),
			cadet::makeParamId("SMA_KA", 0, 1, cadet::ParTypeIndep, 0, cadet::ReactionIndep, cadet::SectionIndep),
			connectionParam,
		};
		const std::vector<const char*> paramNames = {dispersionField, "CONST_COEFF", "SMA_KA", "CONNECTION"};
		const double absTolSens[] = {1e-12, 1e-6, 1e-6, 1e-6};

		for (int bindMode = 0; bindMode < 2; ++bindMode)
		{
			const bool isKinetic = bindMode;
			for (std::size_t n = 0; n < params.size(); ++n)
			{
				SECTION("Parameter " + std::string(paramNames[n]) + (isKinetic ? " Kinetic binding" : " Quasi-stationary binding"))
				{
					const double absTol = absTols[n];
					const double relTol = relTols[n];
					const double passRate = passRates[n];
					const cadet::ParameterId& curParam = params[n];
					const double h = fdStepSize[n];

					// Setup simulation including forward sensitivities
					cadet::JsonParameterProvider jppAna = createSensitivityLWE(uoType, spatialMethod);
					cadet::test::setBindingMode(jppAna, isKinetic);
					cadet::test::column::setFlowDirection(jppAna, false);
					// The reference is a difference of two simulated outlets, so it carries information
					// only above the error the time integrator is allowed to make
					cadet::test::setTimeIntegratorTolerances(jppAna, integratorAbsTol, integratorRelTol);
					cadet::test::addSensitivity(jppAna, paramNames[n], curParam, absTolSens[n]);
					cadet::test::returnSensitivities(jppAna, 0);
					if (disableSensErrorTest)
						cadet::test::disableSensitivityErrorTest(jppAna);

					// Run simulation
					cadet::Driver drv;
					drv.configure(jppAna);
					REQUIRE(drv.simulator()->numSensParams() == 1);
					drv.run();

					// Setup FD simulation
					cadet::JsonParameterProvider jppFD = createSensitivityLWE(uoType, spatialMethod);
					cadet::test::setBindingMode(jppFD, isKinetic);
					cadet::test::setTimeIntegratorTolerances(jppFD, integratorAbsTol, integratorRelTol);
					cadet::test::column::setFlowDirection(jppFD, false);

					// Configure FD simulation
					cadet::Driver drvLeft;
					drvLeft.configure(jppFD);
					
					// Extract parameter values
					const double baseVal = drvLeft.simulator()->model()->getParameterDouble(curParam);
					REQUIRE(!std::isnan(baseVal));

					// Run left FD point
					drvLeft.simulator()->setParameterValue(curParam, baseVal * (1.0 - h));
					drvLeft.run();

					// Configure and run right FD simulation
					cadet::Driver drvRight;
					drvRight.configure(jppFD);
					drvRight.simulator()->setParameterValue(curParam, baseVal * (1.0 + h));
					drvRight.run();

					// Get data from simulation
					cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
					const unsigned int nComp = simData->numComponents();
					const unsigned int nPorts = simData->numInletPorts();
					const unsigned int nDataPoints = simData->numDataPoints() * nComp * nPorts;
					double const* const time = drv.solution()->time();
					double const* outlet = simData->sensOutlet(0);
					double const* outletL = drvLeft.solution()->unitOperation(0)->outlet();
					double const* outletR = drvRight.solution()->unitOperation(0)->outlet();

					// Compare
					const double actStepSize = 2.0 * h * baseVal;
					unsigned int numPassed = 0;
					for (unsigned int i = 0; i < nDataPoints; ++i, ++outlet, ++outletL, ++outletR)
					{
//						const double cmpVal = *outlet;
						const double fdVal = ((*outletR) - (*outletL)) / actStepSize;
						const unsigned int comp = (i % (nComp * nPorts)) % nComp;
						const unsigned int port = (i % (nComp * nPorts)) / nComp;
						const unsigned int timeIdx = i / (nComp * nPorts);

						INFO("Time " << time[timeIdx] << " Port " << port << " Component " << comp << " time point idx " << timeIdx);
						CHECK(fdVal == makeApprox(*outlet, relTol, absTol));

						// The same criterion the CHECK above applies: a point counts when it agrees
						// absolutely or relatively, so that points carrying no signal are not counted as
						// failures for disagreeing relatively at the level of the difference quotient
						const double diff = std::abs(*outlet - fdVal);
						if ((diff <= absTol) || (diff <= relTol * std::abs(*outlet)))
							++numPassed;
					}

					const double ratio = static_cast<double>(numPassed) / static_cast<double>(nDataPoints);
					CAPTURE(ratio);
					CHECK(ratio >= passRate);
				}
			}
		}
	}

	void testFwdSensSolutionForwardBackward(const std::string& uoType, const std::string& spatialMethod, double const* absTols, double const* relTols, double const* passRates)
	{
		// A two dimensional bulk names its dispersion per direction
		char const* const dispersionField = isTwoDimensionalBulk(uoType) ? "COL_DISPERSION_AXIAL" : "COL_DISPERSION";

		// A connection names its ports in the parameter id. A one dimensional column has a single
		// port, which is addressed by the port independent id, a two dimensional one has one per
		// radial zone and registers each pair separately.
		const cadet::ParameterId connectionParam = isTwoDimensionalBulk(uoType)
			? cadet::makeParamId("CONNECTION", cadet::UnitOpIndep, 0, 0, 1, 0, 0)
			: cadet::makeParamId("CONNECTION", cadet::UnitOpIndep, cadet::CompIndep, cadet::ParTypeIndep, 1, 0, 0);

		const std::vector<cadet::ParameterId> params = {
			cadet::makeParamId(dispersionField, 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep),
			cadet::makeParamId("CONST_COEFF", 1, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, 0),
			cadet::makeParamId("SMA_KA", 0, 1, cadet::ParTypeIndep, 0, cadet::ReactionIndep, cadet::SectionIndep),
			connectionParam,
		};
		const std::vector<const char*> paramNames = {dispersionField, "CONST_COEFF", "SMA_KA", "CONNECTION"};
		const double absTolSens[] = {1e-12, 1e-6, 1e-6, 1e-6};

		for (int bindMode = 0; bindMode < 2; ++bindMode)
		{
			const bool isKinetic = bindMode;
			for (std::size_t n = 0; n < params.size(); ++n)
			{
				SECTION("Parameter " + std::string(paramNames[n]) + (isKinetic ? " Kinetic binding" : " Quasi-stationary binding"))
				{
					const double absTol = absTols[n];
					const double relTol = relTols[n];
					const double passRate = passRates[n];
					const cadet::ParameterId& curParam = params[n];

					// Setup simulation including forward sensitivities
					cadet::JsonParameterProvider jpp = createSensitivityLWE(uoType, spatialMethod);
					cadet::test::setBindingMode(jpp, isKinetic);
					cadet::test::column::setFlowDirection(jpp, true);
					cadet::test::addSensitivity(jpp, paramNames[n], curParam, absTolSens[n]);
					cadet::test::returnSensitivities(jpp, 0, true);
					cadet::test::disableSensitivityErrorTest(jpp);

					// Run simulation
					cadet::Driver drvFwd;
					drvFwd.configure(jpp);
					drvFwd.run();

					// Run simulation with reversed flow
					reverseFlow(jpp);
					cadet::Driver drvBwd;
					drvBwd.configure(jpp);
					drvBwd.run();

					// Get data from simulation
					cadet::InternalStorageUnitOpRecorder const* const fwdData = drvFwd.solution()->unitOperation(0);
					cadet::InternalStorageUnitOpRecorder const* const bwdData = drvBwd.solution()->unitOperation(0);

					const unsigned int nComp = fwdData->numComponents();
					const unsigned int nPorts = fwdData->numInletPorts();
					const unsigned int nDataPoints = fwdData->numDataPoints() * nComp * nPorts;
					double const* const time = drvFwd.solution()->time();
					double const* fwdOutlet = fwdData->sensOutlet(0);
					double const* bwdOutlet = bwdData->sensOutlet(0);

					// Compare
					unsigned int numPassed = 0;
					for (unsigned int i = 0; i < nDataPoints; ++i, ++fwdOutlet, ++bwdOutlet)
					{
						const unsigned int comp = (i % (nComp * nPorts)) % nComp;
						const unsigned int port = (i % (nComp * nPorts)) / nComp;
						const unsigned int timeIdx = i / (nComp * nPorts);

						INFO("Time " << time[timeIdx] << " Port " << port << " Component " << comp << " time point idx " << timeIdx);
						CHECK(*bwdOutlet == makeApprox(*fwdOutlet, relTol, absTol));

						// The same criterion the CHECK above applies: a point counts when it agrees
						// absolutely or relatively, so that points carrying no signal are not counted as
						// failures for disagreeing relatively at the level of the integration error
						const double diff = std::abs(*bwdOutlet - *fwdOutlet);
						if ((diff <= absTol) || (diff <= relTol * std::abs(*fwdOutlet)))
							++numPassed;
					}

					const double ratio = static_cast<double>(numPassed) / static_cast<double>(nDataPoints);
					CAPTURE(ratio);
					CHECK(ratio >= passRate);
				}
			}
		}
	}

	void testConsistentInitializationLinearBinding(const std::string& uoType, const std::string& spatialMethod, double consTol, double absTol, const int reqBnd, const int useAD)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int bindingMode = 0; bindingMode < 2; ++bindingMode)
		{
			if ((bindingMode == 0 && reqBnd == 1) || (bindingMode == 1 && reqBnd == 0))
				continue;
			const bool isKinetic = (bindingMode == 0);
			for (int adMode = 0; adMode < 2; ++adMode)
			{
				if ((adMode == 0 && useAD == 1) || (adMode == 1 && useAD == 0))
					continue;
				const bool adEnabled = (adMode > 0);
				SECTION(std::string(isKinetic ? " Kinetic binding" : " Quasi-stationary binding") + " with AD " + (adEnabled ? "enabled" : "disabled"))
				{
					// Use some test case parameters
					cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
					cadet::test::setBindingMode(jpp, isKinetic);
					if (adEnabled)
						cadet::ad::setDirections(cadet::ad::getMaxDirections());
					cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

					// Fill state vector with given initial values
					std::vector<double> y(unit->numDofs(), 0.0);
					util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unit->numDofs());

					unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), consTol, absTol);

					mb->destroyUnitOperation(unit);
				}
			}
		}
		destroyModelBuilder(mb);
	}

	void testConsistentInitializationNonBindingComponent(const std::string& uoType, const std::string& spatialMethod, double consTol, double absTol, const int useAD)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int adMode = 0; adMode < 2; ++adMode)
		{
			if ((adMode == 0 && useAD == 1) || (adMode == 1 && useAD == 0))
				continue;
			const bool adEnabled = (adMode > 0);
			SECTION(std::string("Non-binding component with AD ") + (adEnabled ? "enabled" : "disabled"))
			{
				cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
				cadet::test::setBindingMode(jpp, false);
				{
					auto ms = util::makeOptionalGroupScope(jpp, "model");
					auto us = util::makeOptionalGroupScope(jpp, "unit_000");
					auto ps = util::makeOptionalGroupScope(jpp, "particle_type_000");

					jpp.set("NBOUND", std::vector<int>{ 0, 1 });
					jpp.set("INIT_CS", std::vector<double>{ 6.0 });
					jpp.set("SURFACE_DIFFUSION", std::vector<double>{ 5e-11 });

					jpp.pushScope("adsorption");
					jpp.set("LIN_KA", std::vector<double>{ 0.0, 35.5 });
					jpp.set("LIN_KD", std::vector<double>{ 1.0, 1.0 });
					jpp.popScope();
				}

				if (adEnabled)
					cadet::ad::setDirections(cadet::ad::getMaxDirections());
				cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

				std::vector<double> y(unit->numDofs(), 0.0);
				util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unit->numDofs());

				unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), consTol, absTol);

				mb->destroyUnitOperation(unit);
			}
		}
		destroyModelBuilder(mb);
	}

	// Builds a state vector for the steric mass action test from the layout the model reports.
	// The bulk carries an arbitrary smooth profile, every particle cell the same pair of states
	// close to the isotherm, so that the initialization starts near but not at equilibrium.
	std::vector<double> createSMAInitialState(cadet::IUnitOperation* const unit, bool quasiStationary)
	{
		StateLayoutRecorder slr;
		unit->reportSolutionStructure(slr);
		const ColumnStateLayout& l = slr.layout();

		REQUIRE(l.nComp == 4);
		REQUIRE(l.strideBound == 4);

		double bindingCell[] = {1.2, 2.0, 1.0, 1.5, 840.0, 63.0, 3.0, 3.0,
			1.0, 1.8, 1.5, 1.6, 840.0, 63.0, 6.0, 3.0};

		// A column that lumps its solid phase with the bulk weighs the two by the porosity of the
		// whole bed rather than that of a particle, and the same bound concentrations then leave the
		// equilibrium within a per cent of the ionic capacity of the resin. The window of states the
		// isotherm is defined on is that narrow there, so a quasi-stationary binding, which has to be
		// solved for that equilibrium, is given a lighter loading that puts it back inside the
		// capacity. A kinetic binding keeps the loading it was given, since it is not solved for the
		// equilibrium and a lighter one would only raise the free ligand concentration that its
		// fluxes are a high power of.
		if (l.lumpedSolidPhase && quasiStationary)
		{
			for (unsigned int cell = 0; cell < 2; ++cell)
			{
				for (unsigned int bnd = 1; bnd < 4; ++bnd)
					bindingCell[cell * 8 + 4 + bnd] *= 0.25;
			}
		}
		const auto smooth = [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; };

		std::vector<double> y(l.totalDofs, 0.0);
		const unsigned int cellStart = l.lumpedSolidPhase ? l.inletDofs : l.inletDofs + l.bulkDofs;
		const unsigned int cellDofs = l.lumpedSolidPhase ? l.bulkDofs + l.particleDofs : l.particleDofs;
		REQUIRE(cellStart + cellDofs <= l.totalDofs);

		cadet::test::util::populate(y.data(), smooth, cellStart);
		for (unsigned int i = 0; i < cellDofs; ++i)
			y[cellStart + i] = bindingCell[i % (sizeof(bindingCell) / sizeof(double))];
		cadet::test::util::populate(y.data() + cellStart + cellDofs, smooth, l.totalDofs - cellStart - cellDofs);

		return y;
	}

	void scaleSMAAdsorptionRates(cadet::JsonParameterProvider& jpp, double factor)
	{
		auto ms = util::makeOptionalGroupScope(jpp, "model");
		auto us = util::makeOptionalGroupScope(jpp, "unit_000");
		auto ps = util::makeOptionalGroupScope(jpp, "particle_type_000");
		auto as = util::makeOptionalGroupScope(jpp, "adsorption");

		std::vector<double> ka = jpp.getDoubleArray("SMA_KA");
		for (std::size_t i = 1; i < ka.size(); ++i)
			ka[i] *= factor;
		jpp.set("SMA_KA", ka);
	}

	// Splits every binding component of a steric mass action column into two identical bound
	// states. Both states adsorb and desorb with the parameters of the original one, so a pair
	// takes up what one state does at twice the adsorption rate, and the column is equivalent to
	// the single state one the caller builds beside it.
	void setMultiStateSMABinding(cadet::JsonParameterProvider& jpp)
	{
		auto ms = util::makeOptionalGroupScope(jpp, "model");
		auto us = util::makeOptionalGroupScope(jpp, "unit_000");
		auto ps = util::makeOptionalGroupScope(jpp, "particle_type_000");

		const std::vector<double> initCs = jpp.getDoubleArray("INIT_CS");

		jpp.set("NBOUND", std::vector<int>{1, 2, 2, 2});
		jpp.set("ADSORPTION_MODEL", std::string("MULTISTATE_STERIC_MASS_ACTION"));
		jpp.set("INIT_CS", std::vector<double>{initCs[0],
			initCs[1] * 0.5, initCs[1] * 0.5,
			initCs[2] * 0.5, initCs[2] * 0.5,
			initCs[3] * 0.5, initCs[3] * 0.5});

		if (jpp.exists("SURFACE_DIFFUSION"))
			jpp.set("SURFACE_DIFFUSION", std::vector<double>(7, 0.0));

		jpp.pushScope("adsorption");

		const std::vector<double> ka = jpp.getDoubleArray("SMA_KA");
		const std::vector<double> kd = jpp.getDoubleArray("SMA_KD");
		const std::vector<double> nu = jpp.getDoubleArray("SMA_NU");
		const std::vector<double> sigma = jpp.getDoubleArray("SMA_SIGMA");
		const double lambda = jpp.getDouble("SMA_LAMBDA");

		const auto perState = [&](const std::vector<double>& v)
		{
			return std::vector<double>{v[0], v[1], v[1], v[2], v[2], v[3], v[3]};
		};

		jpp.set("MSSMA_LAMBDA", lambda);
		jpp.set("MSSMA_KA", perState(ka));
		jpp.set("MSSMA_KD", perState(kd));
		jpp.set("MSSMA_NU", perState(nu));
		jpp.set("MSSMA_SIGMA", perState(sigma));
		// Conversion rates in component row major order: one entry for the salt, a two by two block
		// for each split component. Equal states exchange nothing, whatever the rate, so the states
		// stay equal and the pair keeps behaving like the state it was split from.
		jpp.set("MSSMA_RATES", std::vector<double>{0.0,
			0.0, 0.7, 0.7, 0.0,
			0.0, 0.7, 0.7, 0.0,
			0.0, 0.7, 0.7, 0.0});

		jpp.popScope();
	}

	void testConsistentInitializationSMABinding(const std::string& uoType, const std::string& spatialMethod, double consTol, double absTol, const int reqBnd, const int useAD, char const* const consistencySolver)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int bindingMode = 0; bindingMode < 2; ++bindingMode)
		{
			if ((bindingMode == 0 && reqBnd == 1) || (bindingMode == 1 && reqBnd == 0))
				continue;
			const bool isKinetic = (bindingMode == 0);
			for (int adMode = 0; adMode < 2; ++adMode)
			{
				if ((adMode == 0 && useAD == 1) || (adMode == 1 && useAD == 0))
					continue;
				const bool adEnabled = (adMode > 0);
				SECTION(std::string(isKinetic ? " Kinetic binding" : " Quasi-stationary binding") + " with AD " + (adEnabled ? "enabled" : "disabled"))
				{
					// Use some test case parameters
					cadet::JsonParameterProvider jpp = createColumnWithSMA(uoType, spatialMethod);
					cadet::test::setBindingMode(jpp, isKinetic);
					if (consistencySolver)
						cadet::test::setConsistencySolver(jpp, consistencySolver);
					if (adEnabled)
						cadet::ad::setDirections(cadet::ad::getMaxDirections());
					cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

					std::vector<double> y = createSMAInitialState(unit, !isKinetic);

					unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), consTol, absTol);

					mb->destroyUnitOperation(unit);
				}
			}
		}
		destroyModelBuilder(mb);
	}

	void testConsistentInitializationSensitivity(const std::string& uoType, const std::string& spatialMethod, double const* const y, double const* const yDot, bool linearBinding, double absTol, const int reqBnd, const int useAD)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int bindingMode = 0; bindingMode < 2; ++bindingMode)
		{
			if ((bindingMode == 0 && reqBnd == 1) || (bindingMode == 1 && reqBnd == 0))
				continue;
			const bool isKinetic = (bindingMode == 0);
			for (int adMode = 0; adMode < 2; ++adMode)
			{
				if ((adMode == 0 && useAD == 1) || (adMode == 1 && useAD == 0))
					continue;
				const bool adEnabled = (adMode > 0);
				SECTION(std::string(isKinetic ? " Kinetic binding" : " Quasi-stationary binding") + " with AD " + (adEnabled ? "enabled" : "disabled"))
				{
					// Use some test case parameters
					cadet::JsonParameterProvider jpp = linearBinding ? createColumnWithTwoCompLinearBinding(uoType, spatialMethod) : createColumnWithSMA(uoType, spatialMethod);
					cadet::test::setBindingMode(jpp, isKinetic);
					if (adEnabled)
						cadet::ad::setDirections(cadet::ad::getMaxDirections()); // needed in configure() of DG unit operations
					cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

					unit->setSensitiveParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0);
					if (linearBinding)
						unit->setSensitiveParameter(cadet::makeParamId("LIN_KA", 0, 0, cadet::ParTypeIndep, 0, cadet::ReactionIndep, cadet::SectionIndep), 1, 1.0);
					else
						unit->setSensitiveParameter(cadet::makeParamId("SMA_NU", 0, 1, cadet::ParTypeIndep, 0, cadet::ReactionIndep, cadet::SectionIndep), 1, 1.0);

					const auto trySeed = [unit](const char* name)
					{
						return unit->setSensitiveParameter(cadet::makeParamId(name, 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 2, 1.0);
					};

					if (spatialMethod.substr(0, 2) == "DG")
					{
						if (!trySeed("COL_POROSITY"))
							REQUIRE(trySeed("TOTAL_POROSITY"));
					}
					else
						REQUIRE(trySeed("BED_LENGTH"));

					REQUIRE(unit->numSensParams() == 3);
					unitoperation::testConsistentInitializationSensitivity(unit, adEnabled, y, yDot, absTol);

					mb->destroyUnitOperation(unit);
				}
			}
		}
		destroyModelBuilder(mb);
	}

	void testInitialConditionSensitivities(cadet::JsonParameterProvider& jpp)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		cadet::ad::setDirections(cadet::ad::getMaxDirections()); // needed in configure() of DG unit operations
		cadet::IUnitOperation* const unit = unitoperation::createAndConfigureUnit(jpp, *mb);

		// The multiplex handlers of the initial conditions run on their default until the unit has read
		// its initial condition, so only a unit that has done so shows whether they agree with the
		// parameters that registerParameters() has registered
		unit->readInitialCondition(jpp);

		// Whether the particle initial conditions are addressed per particle type or for all of them at
		// once follows BINDING_PARTYPE_DEPENDENT, so either identifier is legitimate and one of the two
		// has to be accepted
		unsigned int dir = 0;
		const auto seed = [&](const char* const name, unsigned int boundState)
		{
			CAPTURE(name);
			const bool anyType = unit->setSensitiveParameter(cadet::makeParamId(name, 0, 0, cadet::ParTypeIndep, boundState, cadet::ReactionIndep, cadet::SectionIndep), dir, 1.0);
			if (!anyType)
				REQUIRE(unit->setSensitiveParameter(cadet::makeParamId(name, 0, 0, 0, boundState, cadet::ReactionIndep, cadet::SectionIndep), dir, 1.0));
			++dir;
		};

		REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), dir, 1.0));
		++dir;
		seed("INIT_CP", cadet::BoundStateIndep);
		seed("INIT_CS", 0);

		REQUIRE(unit->numSensParams() == dir);

		mb->destroyUnitOperation(unit);
		destroyModelBuilder(mb);
	}

	void testInletDofJacobian(const std::string& uoType, const std::string& spatialMethod)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		for (int adMode = 0; adMode < 2; ++adMode)
		{
			const bool adEnabled = (adMode > 0);
			SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
			{
				// Use some test case parameters
				cadet::JsonParameterProvider jpp = createColumnWithSMA(uoType, spatialMethod);
				if (adEnabled)
					cadet::ad::setDirections(cadet::ad::getMaxDirections());
				cadet::IUnitOperation* const unit = createAndConfigureUnit(*mb, jpp);

				unitoperation::testInletDofJacobian(unit, adEnabled);

				mb->destroyUnitOperation(unit);
			}
		}
		destroyModelBuilder(mb);
	}

	JsonParameterProvider getReferenceFile(const std::string& modelFileRelPath)
	{
		const std::string setupFile = std::string(getTestDirectory()) + modelFileRelPath;
		JsonParameterProvider pp_setup(JsonParameterProvider::fromFile(setupFile));
		return pp_setup;
	}

	void testReferenceBenchmark(const std::string& modelFileRelPath, const std::string& refFileRelPath, const std::string& unitID, const std::vector<double> absTol, const std::vector<double> relTol, const DiscParams& disc, const bool compareSens, const int simDataStride, const int outletDataStride, const int outletDataOffset)
	{
		const int unitOpID = std::stoi(unitID);

		// read json model setup file
		const std::string setupFile = std::string(getTestDirectory()) + modelFileRelPath;
		JsonParameterProvider pp_setup(JsonParameterProvider::fromFile(setupFile));

		// adjust numerical parameters
		nlohmann::json* setupJson = pp_setup.data();

		// copy over some numerical parameters from reference file, e.g. consistent initialization
		cadet::io::HDF5Reader rd;
		const std::string refFile = std::string(getTestDirectory()) + refFileRelPath;
		rd.openFile(refFile, "r");
		ParameterProviderImpl<cadet::io::HDF5Reader> pp_ref(rd);
		setNumericalMethod(pp_ref, *setupJson, unitID, true);
		pp_ref.popScope();

		// copy solution times
		pp_ref.pushScope("input");
		pp_ref.pushScope("solver");
		setupJson[0]["solver"]["USER_SOLUTION_TIMES"] = pp_ref.getDoubleArray("USER_SOLUTION_TIMES");
		pp_ref.popScope();

		// copy multiplex data, only for old interface. needs to be set for new particle interface with sensitivities anyways and is not overwritten by this here
		copyMultiplexData(pp_ref, *setupJson, unitID);

		// copy return data
		copyReturnData(pp_ref, *setupJson, unitID);

		// copy sensitivity setup
		int nSens = 0;
		if (pp_ref.exists("sensitivity") && compareSens)
			nSens = copySensitivities(pp_ref, *setupJson, unitID);

		pp_ref.popScope();
		rd.closeFile();

		// set remaining spatial numerical parameters
		disc.setDisc(pp_setup, unitID);

		// run simulation
		Driver drv;
		drv.configure(pp_setup);
		drv.run();

		// get simulation result
		InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(unitOpID);
		double const* sim_outlet = simData->outlet();

		// read h5 reference data
		rd.openFile(refFile, "r");

		// get outlet and sensitivity reference
		pp_ref.pushScope("output");
		pp_ref.pushScope("solution");
		pp_ref.pushScope("unit_" + unitID);
		std::vector<double> ref_outlet;
		if (pp_ref.exists("SOLUTION_OUTLET"))
			ref_outlet = pp_ref.getDoubleArray("SOLUTION_OUTLET");
		else
			ref_outlet = pp_ref.getDoubleArray("SOLUTION_OUTLET_PORT_000");
		pp_ref.popScope();
		pp_ref.popScope();

		// compare the simulation results with the reference data
		for (unsigned int i = 0; i < ref_outlet.size() / outletDataStride; ++i)
			CHECK((sim_outlet[i * simDataStride * outletDataStride + outletDataOffset]) == cadet::test::makeApprox(ref_outlet[i * outletDataStride + outletDataOffset], relTol[0], absTol[0]));

		if (pp_ref.exists("sensitivity") && compareSens)
		{
			if (nSens != absTol.size() - 1 || nSens != relTol.size() - 1)
				throw std::out_of_range("Faulty sensitivity reference test setup: Size of abstol or reltol is not equal to NSENS + 1");

			pp_ref.pushScope("sensitivity");

			unsigned int sensID = 0;
			std::string sensParam = std::to_string(sensID);
			sensParam = "param_" + std::string(3 - sensParam.length(), '0') + sensParam;

			while (pp_ref.exists(sensParam))
			{
				CAPTURE(sensParam);
				pp_ref.pushScope(sensParam);
				pp_ref.pushScope("unit_" + unitID);
				const std::vector<double> ref_sens = pp_ref.getDoubleArray("SENS_OUTLET");
				pp_ref.popScope();
				pp_ref.popScope();

				double const* sim_sens = simData->sensOutlet(sensID);

				for (unsigned int i = 0; i < ref_sens.size(); ++i)
					CHECK((sim_sens[i]) == cadet::test::makeApprox(ref_sens[i], relTol[sensID + 1], absTol[sensID + 1]));

				sensID++;
				sensParam = std::to_string(sensID);
				sensParam = "param_" + std::string(3 - sensParam.length(), '0') + sensParam;
			}
		}
		rd.closeFile();
	}

	void testForeignReferenceBenchmark(const std::string& configFileRelPath, const std::string& refFileRelPath, const std::string& unitID, const double absTol, const double relTol, const int compIdx)
	{
		const int unitOpID = std::stoi(unitID);

		// read json model setup file
		const std::string setupFile = std::string(getTestDirectory()) + configFileRelPath;
		JsonParameterProvider pp_setup(JsonParameterProvider::fromFile(setupFile));

		// adjust numerical parameters
//		nlohmann::json* setupJson = pp_setup.data();

		// run simulation
		Driver drv;
		drv.configure(pp_setup);
		drv.run();

		// get simulation result
		InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(unitOpID);
		double const* sim_outlet = simData->outlet();

		// read h5 reference data
		cadet::io::HDF5Reader rd;
		const std::string refFile = std::string(getTestDirectory()) + refFileRelPath;
		rd.openFile(refFile, "r");
		ParameterProviderImpl<cadet::io::HDF5Reader> pp_ref(rd);
		pp_ref.popScope();
		pp_ref.pushScope("output");
		pp_ref.pushScope("solution");
		const std::vector<double> ref_outlet = pp_ref.getDoubleArray("SOLUTION_OUTLET");

		// check if only one specific component is considered in the reference solution and set stride and offset accordingly
		const unsigned int compStride = (compIdx == -1) ? 1 : simData->numComponents();
		sim_outlet += (compIdx == -1) ? 0 : compIdx;

		// compare the simulation results with the reference data
		for (unsigned int i = 0, j = 0; j < ref_outlet.size(); i += compStride, j += 1)
			CHECK((sim_outlet[i]) == cadet::test::makeApprox(ref_outlet[j], relTol, absTol));

		rd.closeFile();
	}

	void testOutputSplitComponentsData(const std::string& uoType, const std::string& spatialMethod)
	{
		cadet::JsonParameterProvider pp = createLWE(uoType, spatialMethod);
		nlohmann::json& setupJson = *pp.data();

		setupJson["solver"]["USER_SOLUTION_TIMES"] = { 0.0, 10.0, 20.0 };

		// A forward sensitivity is required so that the SENS and SENSDOT output fields are produced
		cadet::test::addSensitivity(pp, "COL_POROSITY", cadet::makeParamId("COL_POROSITY", 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 1e-6);

		// Model structure
		const std::size_t nComp = setupJson["model"]["unit_000"]["NCOMP"].get<std::size_t>();
		const std::size_t nCol = setupJson["model"]["unit_000"]["discretization"]["NCOL"].get<std::size_t>();
		const std::size_t nPar = setupJson["model"]["unit_000"]["particle_type_000"]["discretization"]["NCELLS"].get<std::size_t>();
		const auto& nbArr = setupJson["model"]["unit_000"]["particle_type_000"]["NBOUND"];
		std::vector<unsigned int> nBoundPerComp(nComp);
		std::size_t totalBound = 0;
		for (std::size_t c = 0; c < nComp; ++c)
		{
			nBoundPerComp[c] = nbArr[c].get<unsigned int>();
			totalBound += nBoundPerComp[c];
		}
		const std::size_t nTime = 3;

		// Enable every output field from the return data interface, except volume (does not exist
		// for this model) and the last state (component splitting does not apply to it)
		const char* const cats[] = { "SOLUTION", "SOLDOT", "SENS", "SENSDOT" };
		const char* const flds[] = { "INLET", "OUTLET", "BULK", "PARTICLE", "SOLID", "FLUX" };
		for (const char* const cat : cats)
			for (const char* const fld : flds)
				setupJson["return"]["unit_000"][std::string("WRITE_") + cat + "_" + fld] = true;
		setupJson["return"]["unit_000"]["WRITE_COORDINATES"] = true;
		setupJson["return"]["WRITE_SOLUTION_TIMES"] = true;

		auto pad3 = [](unsigned int v)
		{
			std::ostringstream o;
			o << std::setfill('0') << std::setw(3) << v;
			return o.str();
		};

		auto checkField = [](cadet::io::HDF5Reader& rd, const std::string& name, const std::vector<std::size_t>& expected)
		{
			INFO("dataset: " << name);
			if (!rd.exists(name))
			{
				CHECK(rd.exists(name));
				return;
			}
			CHECK(rd.tensorDimensions(name) == expected);
		};

		// Checks the six output fields of one data category (e.g. SOLUTION) in component-split layout
		auto checkSplit = [&](cadet::io::HDF5Reader& rd, const std::string& p)
		{
			for (unsigned int c = 0; c < nComp; ++c)
			{
				const std::string cs = pad3(c);
				checkField(rd, p + "_INLET_COMP_" + cs, { nTime });
				checkField(rd, p + "_OUTLET_COMP_" + cs, { nTime });
				checkField(rd, p + "_BULK_COMP_" + cs, { nTime, nCol });
				checkField(rd, p + "_PARTICLE_COMP_" + cs, { nTime, nCol, nPar });
				checkField(rd, p + "_FLUX_COMP_" + cs, { nTime, std::size_t(1), nCol });
				for (unsigned int b = 0; b < nBoundPerComp[c]; ++b)
					checkField(rd, p + "_SOLID_COMP_" + cs + "_BND_" + pad3(b), { nTime, nCol, nPar });
			}

			CHECK_FALSE(rd.exists(p + "_INLET"));
			CHECK_FALSE(rd.exists(p + "_OUTLET"));
			CHECK_FALSE(rd.exists(p + "_BULK"));
			CHECK_FALSE(rd.exists(p + "_PARTICLE"));
			CHECK_FALSE(rd.exists(p + "_SOLID"));
			CHECK_FALSE(rd.exists(p + "_FLUX"));
		};

		// Checks the six output fields of one data category in joint (non-split) layout
		auto checkJoint = [&](cadet::io::HDF5Reader& rd, const std::string& p)
		{
			checkField(rd, p + "_INLET", { nTime, nComp });
			checkField(rd, p + "_OUTLET", { nTime, nComp });
			checkField(rd, p + "_BULK", { nTime, nCol, nComp });
			checkField(rd, p + "_PARTICLE", { nTime, nCol, nPar, nComp });
			checkField(rd, p + "_SOLID", { nTime, nCol, nPar, totalBound });
			checkField(rd, p + "_FLUX", { nTime, std::size_t(1), nCol, nComp });

			CHECK_FALSE(rd.exists(p + "_INLET_COMP_000"));
			CHECK_FALSE(rd.exists(p + "_OUTLET_COMP_000"));
			CHECK_FALSE(rd.exists(p + "_BULK_COMP_000"));
			CHECK_FALSE(rd.exists(p + "_PARTICLE_COMP_000"));
			CHECK_FALSE(rd.exists(p + "_SOLID_COMP_000_BND_000"));
			CHECK_FALSE(rd.exists(p + "_FLUX_COMP_000"));
		};

		auto runOnce = [&](bool split)
		{
			INFO("SPLIT_COMPONENTS_DATA = " << (split ? "true" : "false"));

			setupJson["return"]["SPLIT_COMPONENTS_DATA"] = split;

			cadet::Driver drv;
			drv.configure(pp);
			drv.run();

			const std::string outFile = std::string(getTestDirectory()) + "/data/tmp_split_comp_" + (split ? "true" : "false") + ".h5";
			{
				cadet::io::HDF5Writer writer;
				writer.openFile(outFile, "co");
				drv.write(writer);
				writer.closeFile();
			}

			cadet::io::HDF5Reader rd;
			rd.openFile(outFile, "r");
			rd.pushGroup("output");

			// Coordinates are geometry information and not affected by component splitting
			rd.pushGroup("coordinates");
			rd.pushGroup("unit_000");
			checkField(rd, "AXIAL_COORDINATES", { nCol });
			checkField(rd, "PARTICLE_COORDINATES_000", { nPar });
			rd.popGroup();
			rd.popGroup();

			// Solution and its time derivative
			rd.pushGroup("solution");
			rd.pushGroup("unit_000");
			if (split)
			{
				checkSplit(rd, "SOLUTION");
				checkSplit(rd, "SOLDOT");
			}
			else
			{
				checkJoint(rd, "SOLUTION");
				checkJoint(rd, "SOLDOT");
			}
			rd.popGroup();
			rd.popGroup();

			// Sensitivities and their time derivatives
			rd.pushGroup("sensitivity");
			rd.pushGroup("param_000");
			rd.pushGroup("unit_000");
			if (split)
			{
				checkSplit(rd, "SENS");
				checkSplit(rd, "SENSDOT");
			}
			else
			{
				checkJoint(rd, "SENS");
				checkJoint(rd, "SENSDOT");
			}
			rd.popGroup();
			rd.popGroup();
			rd.popGroup();

			rd.closeFile();
			std::remove(outFile.c_str());
		};

		runOnce(true);
		runOnce(false);
	}

	void testOutputIDASMetaData(const std::string& uoType, const std::string& spatialMethod)
	{
		cadet::JsonParameterProvider pp = createLWE(uoType, spatialMethod);
		nlohmann::json& setupJson = *pp.data();

		setupJson["return"]["WRITE_IDAS_META"] = 1;

		cadet::Driver drv;
		drv.configure(pp);
		drv.run();

		const std::string outFile = std::string(getTestDirectory()) + "/data/tmp_idasMeta.h5";
		{
			cadet::io::HDF5Writer writer;
			writer.openFile(outFile, "co");
			drv.write(writer);
			writer.closeFile();
		}

		cadet::io::HDF5Reader rd;
		rd.openFile(outFile, "r");

		rd.pushGroup("meta");
		CHECK(rd.exists("idas"));

		if (rd.exists("idas"))
		{
			rd.pushGroup("idas");
			CHECK(rd.exists("IDAS_NTIMESTEPS"));
			CHECK(rd.exists("IDAS_NEXT_BDF_ORDER"));
			CHECK(rd.exists("IDAS_NEXT_STEP_SIZE"));
			CHECK(rd.exists("IDAS_NEXT_TIME_POINT"));
			CHECK(rd.exists("IDAS_KUMULATIVE_NTIMESTEPS"));
			CHECK(rd.exists("IDAS_N_RESIDUAL_CALLS"));
			CHECK(rd.exists("IDAS_N_LINSOLVER_SETUP_CALLS"));
			CHECK(rd.exists("IDAS_N_LOCAL_ERROR_TEST_FAILURES"));
			CHECK(rd.exists("IDAS_BDF_ORDER"));
			CHECK(rd.exists("IDAS_FIRST_INTEGRATION_STEP_SIZE"));
			CHECK(rd.exists("IDAS_INTEGRATION_STEP_SIZE"));

			// The counters are totals over all sections (IDAS is reinitialized at section transitions)
			const std::vector<int> cumSteps = rd.vector<int>("IDAS_KUMULATIVE_NTIMESTEPS");
			CHECK(std::is_sorted(cumSteps.begin(), cumSteps.end()));
			CHECK(rd.scalar<int>("IDAS_NTIMESTEPS") == cumSteps.back());

			// IDAS cannot count the linear solver setups for us: CADET attaches a matrix-free linear
			// solver without a preconditioner, so idaLsInitialize() sets ida_lsetup to NULL,
			// idaNlsLSetup() is never called and ida_nsetups stays zero for the whole integration.
			// The counter used to report that zero. CADET now counts its own Jacobian factorizations,
			// so the sequence has to be nondecreasing and has to actually grow.
			const std::vector<int> cumSetups = rd.vector<int>("IDAS_N_LINSOLVER_SETUP_CALLS");
			CHECK(std::is_sorted(cumSetups.begin(), cumSetups.end()));
			CHECK(cumSetups.back() > 0);

			// Every setup belongs to a linear solve, and every linear solve evaluates the residual,
			// so the setups can never outnumber the residual calls
			const std::vector<int> cumRes = rd.vector<int>("IDAS_N_RESIDUAL_CALLS");
			CHECK(std::is_sorted(cumRes.begin(), cumRes.end()));
			CHECK(cumSetups.back() <= cumRes.back());

			rd.popGroup();
		}

		rd.popGroup();

		// The HDF5Reader destructor does not close the file, so the handle would be leaked
		rd.closeFile();
	}

	void testOutputUnitStateTimes(const std::string& uoType, const std::string& spatialMethod)
	{
		cadet::JsonParameterProvider pp = createLWE(uoType, spatialMethod);
		nlohmann::json& setupJson = *pp.data();

		// Use 5 solution times, with only 2 of them as unit-state times
		const std::vector<double> solTimes = { 0.0, 100.0, 200.0, 300.0, 400.0 };
		const std::vector<double> unitStateTimes = { 0.0, 200.0 };
		setupJson["solver"]["USER_SOLUTION_TIMES"] = solTimes;
		setupJson["solver"]["USER_SOLUTION_TIMES_UNIT_STATE"] = unitStateTimes;

		// Enable outlet and bulk writing
		setupJson["return"]["unit_000"]["WRITE_SOLUTION_OUTLET"] = true;
		setupJson["return"]["unit_000"]["WRITE_SOLUTION_BULK"] = true;
		setupJson["return"]["WRITE_SOLUTION_TIMES"] = true;

		cadet::Driver drv;
		drv.configure(pp);
		drv.run();

		const cadet::InternalStorageUnitOpRecorder* const rec = drv.solution()->unitOperation(0);
		REQUIRE(rec != nullptr);

		// Total time points (outlet) should match all solution times
		CHECK(rec->numDataPoints() == solTimes.size());
		// Unit-state time points (bulk) should match the subset
		CHECK(rec->numDataPointsUnitState() == unitStateTimes.size());

		// Solution time vectors
		CHECK(drv.solution()->numDataPoints() == solTimes.size());
		CHECK(drv.solution()->numDataPointsUnitState() == unitStateTimes.size());

		CHECK(rec->outlet() != nullptr);
		CHECK(rec->bulk() != nullptr);
	}

} // namespace column
} // namespace test
} // namespace cadet
