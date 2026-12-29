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

#include "ModelBuilderImpl.hpp"
#include "JsonTestModels.hpp"
#include "SimHelper.hpp"
#include "ParticleHelper.hpp"
#include "common/Driver.hpp"
#include "model/UnitOperation.hpp"
#include "SimulationTypes.hpp"

#include <cmath>
#include <functional>
#include <vector>
#include <algorithm>
#include <iomanip>
#include <iterator>
#include <sstream>

inline void setFlowRateFilter(cadet::JsonParameterProvider& jpp, double filter)
{
	jpp.pushScope("model");
	jpp.pushScope("unit_000");

	jpp.set("FLOWRATE_FILTER", filter);

	jpp.popScope();
	jpp.popScope();
}

/**
 * @brief Replaces the variable volume parameterization of a CSTR by an equivalent constant volume one
 * @param [in,out] jpp Parameter provider of the full model
 * @param [in] liquidVolume Constant liquid volume
 * @param [in] solidVolume Solid volume that the total porosity has to reproduce
 */
inline void setConstantVolume(cadet::JsonParameterProvider& jpp, double liquidVolume, double solidVolume)
{
	jpp.pushScope("model");
	jpp.pushScope("unit_000");

	jpp.remove("INIT_LIQUID_VOLUME");
	jpp.remove("CONST_SOLID_VOLUME");

	jpp.set("LIQUID_VOLUME", liquidVolume);
	jpp.set("TOTAL_POROSITY", liquidVolume / (liquidVolume + solidVolume));

	jpp.popScope();
	jpp.popScope();
}

/**
 * @brief Turns the flow rates of a switch into polynomials in time
 * @details Rewrites the CONNECTIONS matrix into the ten column form that carries the linear,
 *          quadratic and cubic coefficients next to the constant one.
 * @param [in,out] jpp ParameterProvider
 * @param [in] secIdx Switch index
 * @param [in] in Linear, quadratic and cubic coefficient of the inlet flow rate
 * @param [in] out Linear, quadratic and cubic coefficient of the outlet flow rate
 */
inline void setFlowRateCoefficients(cadet::JsonParameterProvider& jpp, unsigned int secIdx, const std::vector<double>& in, const std::vector<double>& out)
{
	REQUIRE(in.size() == 3);
	REQUIRE(out.size() == 3);

	jpp.pushScope("model");
	jpp.pushScope("connections");
	jpp.set("CONNECTIONS_INCLUDE_DYNAMIC_FLOW", 1);
	jpp.pushScope("switch_" + std::string(3 - std::to_string(secIdx).length(), '0') + std::to_string(secIdx));

	const std::vector<double> con = jpp.getDoubleArray("CONNECTIONS");
	REQUIRE(con.size() == 14);

	std::vector<double> dynCon;
	dynCon.reserve(20);
	for (unsigned int row = 0; row < 2; ++row)
	{
		dynCon.insert(dynCon.end(), con.begin() + 7 * row, con.begin() + 7 * row + 7);
		dynCon.insert(dynCon.end(), (row == 0) ? in.begin() : out.begin(), (row == 0) ? in.end() : out.end());
	}

	jpp.set("CONNECTIONS", dynCon);

	jpp.popScope();
	jpp.popScope();
	jpp.popScope();
}

/**
 * @brief Creates a CSTR with one bound state that is fed and drawn at the same flow rate
 * @details The volumes are given by the variable volume parameterization, which in this
 *          setting describes a tank of constant volume.
 * @return Runnable model
 */
inline cadet::JsonParameterProvider createConstantVolumeTestCase()
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::addBoundStates(jpp, {1}, 2.0);
	cadet::test::addLinearBindingModel(jpp, true, {0.1}, {10.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {0.0}, 1.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);

	return jpp;
}

/**
 * @brief Runs a simulation and returns the outlet concentration of the first component
 */
inline std::vector<double> runAndCollectOutlet(cadet::JsonParameterProvider& jpp)
{
	cadet::Driver drv;
	drv.configure(jpp);
	drv.run();

	cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
	double const* const outlet = simData->outlet();

	return std::vector<double>(outlet, outlet + simData->numDataPoints());
}

inline cadet::JsonParameterProvider createMultiParticleTypesTestCase()
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setNumberOfComponents(jpp, 0, 2);
	cadet::test::setNumberOfComponents(jpp, 1, 2);
	cadet::test::setNumberOfComponents(jpp, 2, 2);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::addBoundStates(jpp, {1, 1}, 1.0);
	cadet::test::addLinearBindingModel(jpp, true, {0.1, 0.2}, {1.0, 0.9});
	cadet::test::setInitialConditions(jpp, {1.0, 2.0}, {3.0, 4.0}, 6.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 0, 1, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);

	return jpp;
}

inline void runSim(cadet::JsonParameterProvider& jpp, std::function<double(double)> solC, std::function<double(double)> solV)
{
	// Run simulation
	cadet::Driver drv;
	drv.configure(jpp);
	drv.run();

	// Get data from simulation
	cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
	double const* outlet = simData->outlet();
	double const* volume = simData->volume();
	double const* time = drv.solution()->time();

	// Compare
	for (unsigned int i = 0; i < simData->numDataPoints(); ++i, ++outlet, ++volume, ++time)
	{
		// Compare with relative error 1e-6 and absolute error 4e-5
		CAPTURE(*time);
		CHECK((*outlet) == cadet::test::makeApprox(solC(*time), 1e-6, 4e-5));
		CHECK((*volume) == cadet::test::makeApprox(solV(*time), 1e-6, 4e-5));
	}
}

inline void runSim(cadet::JsonParameterProvider& jpp, std::function<double(double)> solC, std::function<double(double)> solQ, std::function<double(double)> solV, double absTol = 4e-5, double relTol = 1e-6)
{
	// Run simulation
	cadet::Driver drv;
	drv.configure(jpp);
	drv.run();

	// Get data from simulation
	cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
	double const* outlet = simData->outlet();
	double const* volume = simData->volume();
	double const* solid = simData->solid();
	double const* time = drv.solution()->time();

	// Compare
	for (unsigned int i = 0; i < simData->numDataPoints(); ++i, ++outlet, ++volume, ++solid, ++time)
	{
		CAPTURE(*time);
		CHECK((*outlet) == cadet::test::makeApprox(solC(*time), relTol, absTol));
		CHECK((*volume) == cadet::test::makeApprox(solV(*time), relTol, absTol));
		CHECK((*solid) == cadet::test::makeApprox(solQ(*time), relTol, absTol));
	}
}

inline void runSensSim(cadet::JsonParameterProvider& jpp, std::function<double(double)> solC, std::function<double(double)> solV, double absTol = 1e-5, double relTol = 1e-8)
{
	// Run simulation
	cadet::Driver drv;
	drv.configure(jpp);
	drv.run();

	REQUIRE(drv.simulator()->numSensParams() == 1);

	// Get data from simulation
	cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
	double const* outlet = simData->sensOutlet(0);
	double const* volume = simData->sensVolume(0);
	double const* time = drv.solution()->time();

	// Compare
	for (unsigned int i = 0; i < simData->numDataPoints(); ++i, ++outlet, ++volume, ++time)
	{
		CAPTURE(*time);
		CHECK((*outlet) == cadet::test::makeApprox(solC(*time), relTol, absTol));
		CHECK((*volume) == cadet::test::makeApprox(solV(*time), relTol, absTol));
	}
}

TEST_CASE("CSTR vs analytic solution (V constant) w/o binding model", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 119.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 100.0, 119.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 1, 0, 1.0, -1.0 / 90.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 2, 0, 0.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 1.0, 0.5, 0.5);
	cadet::test::setFlowRates(jpp, 1, 1.0, 0.5, 0.5);
	cadet::test::setFlowRates(jpp, 2, 1.0, 0.5, 0.5);

	const double temp = 10.0 * (9.0 + 2.0 * std::sqrt(std::exp(1.0)));
	const double temp2 = 2.0 / 9.0 * (-9.0 - 2.0 * std::sqrt(std::exp(1.0)) + 2 * std::exp(5));
	runSim(jpp, [=](double t) {
			if (t <= 10.0)
				return -2.0 * std::expm1(-t / 20.0);
			else if (t <= 100.0)
				return (120.0 - temp * std::exp(-t / 20.0) - t)  / 45.0;
			else
				return std::exp(-5.0 - (t - 100.0) / 20.0) * temp2;
		}, 
		[](double t) {
			return 10.0;
	});
}

TEST_CASE("CSTR vs analytic solution (V increasing) w/o binding model", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::setInitialConditions(jpp, {1.0}, {}, 10.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 2.0, 1.0, 0.5);

	runSim(jpp, [=](double t) {
			return 4.0 * (6000.0 + t * (1200.0 + t * (60.0 + t))) / (3.0 * std::pow(20.0 + t, 3.0));
		}, 
		[](double t) {
			return 10.0 + 0.5 * t;
	});
}

TEST_CASE("CSTR vs analytic solution (V decreasing) w/o binding model", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::setInitialConditions(jpp, {1.0}, {}, 10.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 1.5, 1.5, 0.5);

	runSim(jpp, [=](double t) {
			return 1.0 + t * (1.0 / 20.0 - t / 800.0);
		}, 
		[](double t) {
			return 10.0 - 0.5 * t;
	});
}

TEST_CASE("CSTR vs analytic solution (V growing from zero) w/o binding model", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	// An empty tank has an algebraic bulk balance, which fixes the liquid phase at
	//   c = c_in F_in / (F_in - F_filter).
	// INIT_C states that value already: the system solves its coupling degrees of freedom from the
	// outlet of every unit operation before the unit operations initialize themselves, assuming
	// those outlets are dynamic, which the outlet of an empty tank is not. A tank that is corrected
	// here therefore leaves the connections behind, and the time integration fails to start.
	cadet::test::setInitialConditions(jpp, {2.0 / 1.5}, {}, 0.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 2.0, 0.5, 0.5);

	// A constant feed keeps the balance satisfied at that value for the whole filling, so it is
	// also the solution.
	runSim(jpp, [](double t) {
			return 2.0 / 1.5;
		},
		[](double t) {
			return t;
	});
}

TEST_CASE("CSTR vs analytic solution (V constant) with dynamic linear binding", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::addBoundStates(jpp, {1}, 1.0);
	cadet::test::setInitialConditions(jpp, {0.0}, {0.0}, 1.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);
	cadet::test::addLinearBindingModel(jpp, true, {0.1}, {10.0});

	const double sqrt2501 = std::sqrt(2501.0);
	runSim(jpp, [=](double t) {
			return 1.0 - std::exp(-5.1 * t) * (2501.0 * std::cosh(sqrt2501 * t / 10.0) + 50.0 * sqrt2501 * std::sinh(sqrt2501 * t / 10.0)) / 2501.0;
		}, 
		[=](double t) {
			return 0.01 - std::exp(-5.1 * t) * (2501.0 * std::cosh(sqrt2501 * t / 10.0) + 51.0 * sqrt2501 * std::sinh(sqrt2501 * t / 10.0)) / 250100.0;
		}, 
		[](double t) {
			return 1.0;
	});
}

TEST_CASE("CSTR vs analytic solution (V constant) with quasi-stationary linear binding", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::addBoundStates(jpp, {1}, 1.0);
	cadet::test::setInitialConditions(jpp, {0.0}, {0.0}, 1.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);
	cadet::test::addLinearBindingModel(jpp, false, {0.1}, {10.0});

//	const double sqrt2501 = std::sqrt(2501.0);
	runSim(jpp, [=](double t) {  
			return -std::expm1(-10.0 / 101.0 * t);
		}, 
		[=](double t) {
			return -std::expm1(-10.0 / 101.0 * t) * 0.01;
		}, 
		[](double t) {
			return 1.0;
	});
}

TEST_CASE("CSTR filter flowrate sensitivity vs analytic solution (V constant) w/o binding model", "[CSTR],[Simulation],[AD],[Sensitivity],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 119.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 100.0, 119.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 1, 0, 1.0, -1.0 / 90.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 2, 0, 0.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 1.0, 0.5, 0.5);
	cadet::test::setFlowRates(jpp, 1, 1.0, 0.5, 0.5);
	cadet::test::setFlowRates(jpp, 2, 1.0, 0.5, 0.5);
	setFlowRateFilter(jpp, 0.5);
	cadet::test::addSensitivity(jpp, "FLOWRATE_FILTER", cadet::makeParamId("FLOWRATE_FILTER", 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 1e-6);
	cadet::test::returnSensitivities(jpp, 0);

	const double sqrtE = std::sqrt(std::exp(1.0));
	runSensSim(jpp, [=](double t) {
			if (t <= 10.0)
				return 4.0 + 1.0/200.0 * std::exp(-t / 20.0) * (-800.0 + (-40.0 + t) * t);
			else if (t <= 100.0)
				return -160.0 * (-80.0 + t) / 1800.0 + std::exp(-t / 20.0) * (-4.0 + (9.0 * (-40.0 + t) * t + 2 * sqrtE * (-1700.0 + (-40.0 + t) * t)) / 1800.0);
			else
				return std::exp(-t / 20.0) * (-4.0 + (9.0 * (-40.0 + t) * t + std::exp(5.0) * (8800.0 - 2.0 * (-40.0 + t) * t) + 2.0 * sqrtE * (-1700.0 + (-40.0 + t) * t)) / 1800.0);
		}, 
		[](double t) {
			return -t;
	});
}

TEST_CASE("CSTR LIN_COEFF sensitivity vs analytic solution (V constant) w/o binding model", "[CSTR],[Simulation],[AD],[Sensitivity],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 1.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 1.0, 0.5, 0.5);
	cadet::test::addSensitivity(jpp, "LIN_COEFF", cadet::makeParamId("LIN_COEFF", 1, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, 0), 1e-6);
	cadet::test::returnSensitivities(jpp, 0);

	runSensSim(jpp, [=](double t) { return 2.0 * (20.0 * std::expm1(-t / 20.0) + t); }, [](double t) { return 0.0; }, 2e-5, 6e-7);
}

TEST_CASE("CSTR initial volume sensitivity vs analytic solution (V constant) w/o binding model", "[CSTR],[Simulation],[Sensitivity],[CI]")
{
	const double V = 5.0;

	cadet::JsonParameterProvider jpp = createCSTRBenchmark(2, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 50.0, 100.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, V);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 1, 0, 0.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 1.0, 1.0, 0.0);
	cadet::test::addSensitivity(jpp, "INIT_LIQUID_VOLUME", cadet::makeParamId("INIT_LIQUID_VOLUME", 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 1e-6);
	cadet::test::returnSensitivities(jpp, 0);

	const double invV2 = 1.0 / (V * V);
	const double e50overV = std::exp(50.0 / V);
	runSensSim(jpp, [=](double t) {
			if (t <= 50.0)
				return -std::exp(-t / V) * t * invV2;
			else
				return std::exp(-t / V) * invV2 * (e50overV * (t - 50.0) - t);
		}, 
		[](double t) {
			return 1.0;
	});
}

/**
 * @brief Adds a mass action law reaction group with a single irreversible reaction to the tank
 * @param [in,out] jpp ParameterProvider of the full model
 * @param [in] group Index of the reaction group within the liquid phase
 * @param [in] stoichiometry Stoichiometric coefficients of the reaction, one per component
 * @param [in] kFwd Forward rate constant
 */
inline void addLiquidMassActionLawGroup(cadet::JsonParameterProvider& jpp, unsigned int group, const std::vector<double>& stoichiometry, double kFwd)
{
	std::ostringstream ss;
	ss << "liquid_reaction_" << std::setfill('0') << std::setw(3) << group;

	jpp.pushScope("model");
	jpp.pushScope("unit_000");

	jpp.set("NREAC_LIQUID", static_cast<int>(group) + 1);
	jpp.addScope(ss.str());
	jpp.pushScope(ss.str());

	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{kFwd});
	jpp.set("MAL_KBWD", std::vector<double>{0.0});
	jpp.set("MAL_STOICHIOMETRY", stoichiometry);

	jpp.popScope();
	jpp.popScope();
	jpp.popScope();
}

/**
 * @brief Creates a batch tank of four components that holds one mole of A and one of C
 * @details The tank neither takes in nor gives off anything, so a first order reaction A -> B of
 *          rate kA leaves A(t) = exp(-kA t) behind, and likewise for C.
 * @return Model without reactions, ready for addLiquidMassActionLawGroup()
 */
inline cadet::JsonParameterProvider createReactingBatchTank()
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 1.0, 0.1);

	for (cadet::UnitOpIdx unit = 0; unit < 3; ++unit)
		cadet::test::setNumberOfComponents(jpp, unit, 4);

	cadet::test::setSectionTimes(jpp, {0.0, 1.0});
	cadet::test::setInitialConditions(jpp, {1.0, 0.0, 1.0, 0.0}, {}, 1.0);

	// Sizes the inlet coefficients to four components, all of which stay zero
	for (unsigned int comp = 0; comp < 4; ++comp)
		cadet::test::setInletProfile(jpp, 0, comp, 0.0, 0.0, 0.0, 0.0);

	cadet::test::setFlowRates(jpp, 0, 0.0, 0.0, 0.0);

	return jpp;
}

/**
 * @brief Creates a batch tank holding two independent irreversible first order reactions
 * @details The reactions A -> B and C -> D sit in separate mass action law groups, so both call
 *          their rate MAL_KFWD of reaction 0 and only the group index tells them apart.
 * @param [in] kA Rate constant of A -> B, the reaction of group 0
 * @param [in] kC Rate constant of C -> D, the reaction of group 1
 * @return Runnable model
 */
inline cadet::JsonParameterProvider createTwoReactionGroupTestCase(double kA, double kC)
{
	cadet::JsonParameterProvider jpp = createReactingBatchTank();

	addLiquidMassActionLawGroup(jpp, 0, {-1.0, 1.0, 0.0, 0.0}, kA);
	addLiquidMassActionLawGroup(jpp, 1, {0.0, 0.0, -1.0, 1.0}, kC);

	return jpp;
}

/**
 * @brief Checks the sensitivity of a batch tank with respect to the rate of one of its reactions
 * @details The rate of one reaction only moves the two components of that reaction, with the
 *          educt losing what the product gains.
 * @param [in,out] jpp Model carrying exactly one sensitivity
 * @param [in] educt Index of the component consumed by the reaction the rate belongs to
 * @param [in] k Value of the rate
 */
inline void runReactionGroupSensSim(cadet::JsonParameterProvider& jpp, unsigned int educt, double k)
{
	cadet::Driver drv;
	drv.configure(jpp);
	drv.run();

	REQUIRE(drv.simulator()->numSensParams() == 1);

	cadet::InternalStorageUnitOpRecorder const* const simData = drv.solution()->unitOperation(0);
	double const* sens = simData->sensOutlet(0);
	double const* time = drv.solution()->time();

	for (unsigned int i = 0; i < simData->numDataPoints(); ++i, sens += 4, ++time)
	{
		CAPTURE(*time);
		CAPTURE(educt);

		const double dEduct = -(*time) * std::exp(-k * (*time));

		CHECK(sens[educt] == cadet::test::makeApprox(dEduct, 1e-6, 1e-8));
		CHECK(sens[educt + 1] == cadet::test::makeApprox(-dEduct, 1e-6, 1e-8));
		CHECK(sens[2 - educt] == cadet::test::makeApprox(0.0, 1e-6, 1e-8));
		CHECK(sens[3 - educt] == cadet::test::makeApprox(0.0, 1e-6, 1e-8));
	}
}

TEST_CASE("CSTR mass action law sensitivity addresses the reaction group by SENS_SECTION", "[CSTR],[Simulation],[AD],[Sensitivity],[ReactionModel],[MassActionLaw],[CI]")
{
	const double kA = 1.0;
	const double kC = 2.0;

	// Index of the reaction group whose rate is made sensitive, and the rate it holds
	const unsigned int group = GENERATE(0u, 1u);
	const double k = (group == 0) ? kA : kC;

	cadet::JsonParameterProvider jpp = createTwoReactionGroupTestCase(kA, kC);
	cadet::test::addSensitivity(jpp, "MAL_KFWD", cadet::makeParamId("MAL_KFWD", 0, cadet::CompIndep, 0, cadet::BoundStateIndep, 0, group), 1e-10);
	cadet::test::returnSensitivities(jpp, 0);

	runReactionGroupSensSim(jpp, 2 * group, k);
}

TEST_CASE("CSTR mass action law sensitivity takes the only reaction group without SENS_SECTION", "[CSTR],[Simulation],[AD],[Sensitivity],[ReactionModel],[MassActionLaw],[CI]")
{
	const double kA = 1.0;

	cadet::JsonParameterProvider jpp = createReactingBatchTank();
	addLiquidMassActionLawGroup(jpp, 0, {-1.0, 1.0, 0.0, 0.0}, kA);
	cadet::test::addSensitivity(jpp, "MAL_KFWD", cadet::makeParamId("MAL_KFWD", 0, cadet::CompIndep, 0, cadet::BoundStateIndep, 0, cadet::SectionIndep), 1e-10);
	cadet::test::returnSensitivities(jpp, 0);

	runReactionGroupSensSim(jpp, 0, kA);
}

TEST_CASE("CSTR rejects a mass action law sensitivity that leaves the reaction group open", "[CSTR],[Simulation],[AD],[Sensitivity],[ReactionModel],[MassActionLaw],[CI]")
{
	cadet::JsonParameterProvider jpp = createTwoReactionGroupTestCase(1.0, 2.0);
	cadet::test::addSensitivity(jpp, "MAL_KFWD", cadet::makeParamId("MAL_KFWD", 0, cadet::CompIndep, 0, cadet::BoundStateIndep, 0, cadet::SectionIndep), 1e-10);
	cadet::test::returnSensitivities(jpp, 0);

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("reaction groups"));
}

TEST_CASE("CSTR initial condition read and apply correctly", "[CSTR],[InitialConditions],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::addBoundStates(jpp, {1}, 1.0);
	cadet::test::setInitialConditions(jpp, {1.0}, {2.0}, 3.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);
	cadet::test::addLinearBindingModel(jpp, true, {0.1}, {10.0});

	// Create and configure model
	cadet::Driver drv;
	drv.configure(jpp);

	// Fetch CSTR unit operation model
	cadet::IUnitOperation* const uo = reinterpret_cast<cadet::IUnitOperation*>(drv.model()->getUnitOperationModel(0));
	std::vector<double> vecStateY(uo->numDofs(), 0.0);
	std::vector<double> vecStateYdot(uo->numDofs(), 0.0);

	// Apply initial conditions to state vector
	uo->applyInitialCondition(cadet::SimulationState{vecStateY.data(), vecStateYdot.data()});
	CHECK(vecStateY[0] == 0.0);
	CHECK(vecStateY[1] == 1.0);
	CHECK(vecStateY[2] == 2.0);
	CHECK(vecStateY[3] == 3.0);
	CHECK(vecStateYdot[0] == 0.0);
	CHECK(vecStateYdot[1] == 0.0);
	CHECK(vecStateYdot[2] == 0.0);
	CHECK(vecStateYdot[3] == 0.0);

	// Check precedence of INIT_STATE if present
	cadet::JsonParameterProvider jppState("{}");
	jppState.set("INIT_STATE", std::vector<double>{-1.0, -2.0, -3.0});
	jppState.set("INIT_C", 4.0);
	jppState.set("INIT_LIQUID_VOLUME", 6.0);

	jppState.addScope("particle_type_000");
	jppState.pushScope("particle_type_000");
	jppState.set("INIT_CS", 5.0);
	jppState.popScope();
	std::fill(vecStateY.begin(), vecStateY.end(), 0.0);
	std::fill(vecStateYdot.begin(), vecStateYdot.end(), 0.0);

	uo->readInitialCondition(jppState);
	uo->applyInitialCondition(cadet::SimulationState{vecStateY.data(), vecStateYdot.data()});

	CHECK(vecStateY[0] == 0.0);
	CHECK(vecStateY[1] == -1.0);
	CHECK(vecStateY[2] == -2.0);
	CHECK(vecStateY[3] == -3.0);
	CHECK(vecStateYdot[0] == 0.0);
	CHECK(vecStateYdot[1] == 0.0);
	CHECK(vecStateYdot[2] == 0.0);
	CHECK(vecStateYdot[3] == 0.0);

	// Check whether we revert to single values if INIT_STATE is misssing
	jppState.remove("INIT_STATE");
	std::fill(vecStateY.begin(), vecStateY.end(), 0.0);
	std::fill(vecStateYdot.begin(), vecStateYdot.end(), 0.0);

	uo->readInitialCondition(jppState);
	uo->applyInitialCondition(cadet::SimulationState{vecStateY.data(), vecStateYdot.data()});

	CHECK(vecStateY[0] == 0.0);
	CHECK(vecStateY[1] == 4.0);
	CHECK(vecStateY[2] == 5.0);
	CHECK(vecStateY[3] == 6.0);
	CHECK(vecStateYdot[0] == 0.0);
	CHECK(vecStateYdot[1] == 0.0);
	CHECK(vecStateYdot[2] == 0.0);
	CHECK(vecStateYdot[3] == 0.0);

	// Check whether state and time derivative are set if INIT_STATE has correct size
	jppState.set("INIT_STATE", std::vector<double>{-5.0, -6.0, -7.0, -8.0, -9.0, -10.0, -11.0});
	std::fill(vecStateY.begin(), vecStateY.end(), 0.0);
	std::fill(vecStateYdot.begin(), vecStateYdot.end(), 0.0);

	uo->readInitialCondition(jppState);
	uo->applyInitialCondition(cadet::SimulationState{vecStateY.data(), vecStateYdot.data()});

	CHECK(vecStateY[0] == 0.0);
	CHECK(vecStateY[1] == -5.0);
	CHECK(vecStateY[2] == -6.0);
	CHECK(vecStateY[3] == -7.0);
	CHECK(vecStateYdot[0] == 0.0);
	CHECK(vecStateYdot[1] == -8.0);
	CHECK(vecStateYdot[2] == -9.0);
	CHECK(vecStateYdot[3] == -10.0);
}

TEST_CASE("CSTR initial condition behave like standard parameters", "[CSTR],[InitialConditions],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setNumberOfComponents(jpp, 0, 2);
	cadet::test::setNumberOfComponents(jpp, 1, 2);
	cadet::test::setNumberOfComponents(jpp, 2, 2);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::addBoundStates(jpp, {1, 2}, 1.0);
	cadet::test::addDummyBindingModel(jpp);
	cadet::test::setInitialConditions(jpp, {1.0, 2.0}, {3.0, 4.0, 5.0}, 6.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setInletProfile(jpp, 0, 1, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);

	// Create and configure model
	cadet::Driver drv;
	drv.configure(jpp);

	// Fetch CSTR unit operation model
	cadet::IUnitOperation* const uo = reinterpret_cast<cadet::IUnitOperation*>(drv.model()->getUnitOperationModel(0));
	std::vector<double> vecStateY(uo->numDofs(), 0.0);
	std::vector<double> vecStateYdot(uo->numDofs(), 0.0);

	// Apply initial conditions to state vector
	uo->applyInitialCondition(cadet::SimulationState{vecStateY.data(), vecStateYdot.data()});
	CHECK(vecStateY[0] == 0.0);
	CHECK(vecStateY[1] == 0.0);
	CHECK(vecStateY[2] == 1.0);
	CHECK(vecStateY[3] == 2.0);
	CHECK(vecStateY[4] == 3.0);
	CHECK(vecStateY[5] == 4.0);
	CHECK(vecStateY[6] == 5.0);
	CHECK(vecStateY[7] == 6.0);

	// Get parameter values
	CHECK(uo->getParameterDouble(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep)) == 1.0);
	CHECK(uo->getParameterDouble(cadet::makeParamId("INIT_C", 0, 1, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep)) == 2.0);
	CHECK(uo->getParameterDouble(cadet::makeParamId("INIT_CS", 0, 0, 0, 0, cadet::ReactionIndep, cadet::SectionIndep)) == 3.0);
	CHECK(uo->getParameterDouble(cadet::makeParamId("INIT_CS", 0, 1, 0, 0, cadet::ReactionIndep, cadet::SectionIndep)) == 4.0);
	CHECK(uo->getParameterDouble(cadet::makeParamId("INIT_CS", 0, 1, 0, 1, cadet::ReactionIndep, cadet::SectionIndep)) == 5.0);
	CHECK(uo->getParameterDouble(cadet::makeParamId("INIT_LIQUID_VOLUME", 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep)) == 6.0);

	// Set parameter values
	uo->setParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), -1.0);
	uo->setParameter(cadet::makeParamId("INIT_C", 0, 1, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), -2.0);
	uo->setParameter(cadet::makeParamId("INIT_CS", 0, 0, 0, 0, cadet::ReactionIndep, cadet::SectionIndep), -3.0);
	uo->setParameter(cadet::makeParamId("INIT_CS", 0, 1, 0, 0, cadet::ReactionIndep, cadet::SectionIndep), -4.0);
	uo->setParameter(cadet::makeParamId("INIT_CS", 0, 1, 0, 1, cadet::ReactionIndep, cadet::SectionIndep), -5.0);
	uo->setParameter(cadet::makeParamId("INIT_LIQUID_VOLUME", 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), -6.0);

	// Apply initial conditions to state vector
	std::fill(vecStateY.begin(), vecStateY.end(), 0.0);
	std::fill(vecStateYdot.begin(), vecStateYdot.end(), 0.0);
	uo->applyInitialCondition(cadet::SimulationState{vecStateY.data(), vecStateYdot.data()});

	CHECK(vecStateY[0] == 0.0);
	CHECK(vecStateY[1] == 0.0);
	CHECK(vecStateY[2] == -1.0);
	CHECK(vecStateY[3] == -2.0);
	CHECK(vecStateY[4] == -3.0);
	CHECK(vecStateY[5] == -4.0);
	CHECK(vecStateY[6] == -5.0);
	CHECK(vecStateY[7] == -6.0);
}

TEST_CASE("CSTR one vs two identical particle types match", "[CSTR],[Simulation],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createMultiParticleTypesTestCase();
	cadet::test::particle::testOneVsTwoIdenticalParticleTypes(jpp, 2e-8, 5e-5);
}

TEST_CASE("CSTR separate identical particle types match", "[CSTR],[Simulation],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createMultiParticleTypesTestCase();
	cadet::test::particle::testSeparateIdenticalParticleTypes(jpp, 1e-14, 1e-15);
}

TEST_CASE("CSTR linear binding single particle matches particle distribution", "[CSTR],[Simulation],[ParticleType],[fails]") // todo fix
{
	cadet::JsonParameterProvider jpp = createMultiParticleTypesTestCase();
	cadet::test::particle::testLinearMixedParticleTypes(jpp, 5e-8, 5e-5);
}

TEST_CASE("CSTR constant volume matches equivalent variable volume", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jppVariable = createConstantVolumeTestCase();
	cadet::JsonParameterProvider jppConstant = createConstantVolumeTestCase();
	setConstantVolume(jppConstant, 1.0, 2.0);

	const std::vector<double> outletVariable = runAndCollectOutlet(jppVariable);
	const std::vector<double> outletConstant = runAndCollectOutlet(jppConstant);

	REQUIRE(outletVariable.size() == outletConstant.size());
	REQUIRE(outletVariable.size() > 0);

	for (std::size_t i = 0; i < outletVariable.size(); ++i)
	{
		CAPTURE(i);
		CHECK(outletConstant[i] == cadet::test::makeApprox(outletVariable[i], 1e-10, 1e-14));
	}
}

TEST_CASE("CSTR rejects mixed volume parameterizations", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createConstantVolumeTestCase();

	jpp.pushScope("model");
	jpp.pushScope("unit_000");
	jpp.set("LIQUID_VOLUME", 1.0);
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("must not be combined"));
}

TEST_CASE("CSTR constant volume rejects unbalanced flow rates", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createConstantVolumeTestCase();
	setConstantVolume(jpp, 1.0, 2.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.05, 0.0);

	cadet::Driver drv;
	drv.configure(jpp);
	REQUIRE_THROWS_WITH(drv.run(), Catch::Contains("do not cancel"));
}

TEST_CASE("CSTR rejects solution times past the last section", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 100.0});
	cadet::test::setInitialConditions(jpp, {1.0}, {}, 10.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 1.0, 1.0, 0.0);

	jpp.pushScope("solver");
	jpp.set("USER_SOLUTION_TIMES", std::vector<double>{0.0, 50.0, 100.0, 150.0});
	jpp.popScope();

	cadet::Driver drv;
	drv.configure(jpp);
	REQUIRE_THROWS_WITH(drv.run(), Catch::Contains("exceeds last entry of SECTION_TIMES"));
}

TEST_CASE("CSTR rejects a section dependent flow rate filter with too few entries", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("model");
	jpp.pushScope("unit_000");
	jpp.set("FLOWRATE_FILTER", std::vector<double>{0.0, 0.0});
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("Field FLOWRATE_FILTER has 2 elements, but 1 (one section) or 3 (3 sections) are required"));
}

TEST_CASE("CSTR rejects initial step sizes with too few entries", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("solver");
	jpp.pushScope("time_integrator");
	jpp.set("INIT_STEP_SIZE", std::vector<double>{1e-6, 1e-6});
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	drv.configure(jpp);
	REQUIRE_THROWS_WITH(drv.run(), Catch::Contains("INIT_STEP_SIZE has 2 entries, but there are 3 sections"));
}

TEST_CASE("CSTR rejects initial step sizes with too many entries", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("solver");
	jpp.pushScope("time_integrator");
	jpp.set("INIT_STEP_SIZE", std::vector<double>{1e-6, 1e-6, 1e-6, 1e-6});
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	drv.configure(jpp);
	REQUIRE_THROWS_WITH(drv.run(), Catch::Contains("INIT_STEP_SIZE has 4 entries, but there are 3 sections"));
}

TEST_CASE("CSTR rejects section continuity with too few entries", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("solver");
	jpp.pushScope("sections");
	jpp.set("SECTION_CONTINUITY", std::vector<int>{0});
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("SECTION_CONTINUITY has 1 entries, but there are 2 section transitions"));
}

TEST_CASE("CSTR rejects section continuity with too many entries", "[CSTR],[Simulation],[CI]")
{
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("solver");
	jpp.pushScope("sections");
	jpp.set("SECTION_CONTINUITY", std::vector<int>{0, 0, 0});
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("SECTION_CONTINUITY has 3 entries, but there are 2 section transitions"));
}

TEST_CASE("CSTR rejects an inlet coefficient with too many entries", "[CSTR],[Simulation],[CI]")
{
	// One component, but the constant coefficient of the first section is given for two
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("model");
	jpp.pushScope("unit_001");
	jpp.pushScope("sec_000");
	jpp.set("CONST_COEFF", std::vector<double>{1.0, 1.0});
	jpp.popScope();
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("Field CONST_COEFF of section 0 has 2 elements instead of one per component (1)"));
}

TEST_CASE("CSTR rejects a connection switch past the last section", "[CSTR],[Simulation],[CI]")
{
	// Three sections, but the last switch starts at section five
	cadet::JsonParameterProvider jpp = createCSTRBenchmark(3, 30.0, 1.0);
	cadet::test::setSectionTimes(jpp, {0.0, 10.0, 20.0, 30.0});
	cadet::test::setInitialConditions(jpp, {0.0}, {}, 10.0);
	for (int sec = 0; sec < 3; ++sec)
	{
		cadet::test::setInletProfile(jpp, sec, 0, 1.0, 0.0, 0.0, 0.0);
		cadet::test::setFlowRates(jpp, sec, 1.0, 1.0, 0.0);
	}

	jpp.pushScope("model");
	jpp.pushScope("connections");
	jpp.pushScope("switch_002");
	jpp.set("SECTION", 5);
	jpp.popScope();
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("Field SECTION of switch 2 is 5, but the simulation has 3 sections"));
}

TEST_CASE("CSTR constant volume rejects flow rates that only cancel where the section begins", "[CSTR],[Simulation],[CI]")
{
	// An inlet of 0.1 + 0.2 t against an outlet of 0.1 cancels where the section begins and runs
	// apart from there, filling the vessel whose volume LIQUID_VOLUME prescribes
	cadet::JsonParameterProvider jpp = createConstantVolumeTestCase();
	setConstantVolume(jpp, 1.0, 2.0);
	setFlowRateCoefficients(jpp, 0, { 0.2, 0.0, 0.0 }, { 0.0, 0.0, 0.0 });

	cadet::Driver drv;
	drv.configure(jpp);
	REQUIRE_THROWS_WITH(drv.run(), Catch::Contains("linear coefficients") && Catch::Contains("do not cancel"));
}

TEST_CASE("CSTR constant volume takes flow rates that cancel throughout the section", "[CSTR],[Simulation],[CI]")
{
	// Inlet and outlet of 0.1 + 0.2 t cancel at every time of the section, which is what the
	// prescribed volume asks for
	cadet::JsonParameterProvider jpp = createConstantVolumeTestCase();
	setConstantVolume(jpp, 1.0, 2.0);
	setFlowRateCoefficients(jpp, 0, { 0.2, 0.0, 0.0 }, { 0.2, 0.0, 0.0 });

	cadet::Driver drv;
	drv.configure(jpp);
	REQUIRE_NOTHROW(drv.run());
}

TEST_CASE("CSTR constant volume weighs each flow rate coefficient against its own magnitude", "[CSTR],[Simulation],[CI]")
{
	// Every coefficient carries its own unit, so a net that is small next to a volumetric flow
	// rate says nothing about one that is small next to the coefficients of its own degree. The
	// vessel below holds 10 microlitres and is fed at a microlitre per second; each of the three
	// coefficients doubles its volume over the 200 seconds of the section
	const std::vector<std::vector<double>> inCoefficients = { { 5e-13, 0.0, 0.0 }, { 0.0, 3.75e-15, 0.0 }, { 0.0, 0.0, 2.5e-17 } };
	const std::vector<std::string> degree = { "linear", "quadratic", "cubic" };

	for (unsigned int i = 0; i < inCoefficients.size(); ++i)
	{
		INFO("Degree " << degree[i]);

		const auto smallVessel = [&]()
			{
				cadet::JsonParameterProvider jpp = createConstantVolumeTestCase();
				cadet::test::setSectionTimes(jpp, { 0.0, 200.0 });
				setConstantVolume(jpp, 1e-8, 2e-8);
				cadet::test::setFlowRates(jpp, 0, 1e-9, 1e-9, 0.0);
				return jpp;
			};

		// The inlet alone carries the coefficient, so the two run apart
		cadet::JsonParameterProvider jppUnbalanced = smallVessel();
		setFlowRateCoefficients(jppUnbalanced, 0, inCoefficients[i], { 0.0, 0.0, 0.0 });

		cadet::Driver drvUnbalanced;
		drvUnbalanced.configure(jppUnbalanced);
		REQUIRE_THROWS_WITH(drvUnbalanced.run(), Catch::Contains(degree[i] + " coefficients") && Catch::Contains("do not cancel"));

		// The same coefficient on both of them cancels at every time of the section
		cadet::JsonParameterProvider jppBalanced = smallVessel();
		setFlowRateCoefficients(jppBalanced, 0, inCoefficients[i], inCoefficients[i]);

		cadet::Driver drvBalanced;
		drvBalanced.configure(jppBalanced);
		REQUIRE_NOTHROW(drvBalanced.run());
	}
}

TEST_CASE("Well mixed units without particles reject a porosity they would otherwise ignore", "[CSTR],[Column_1D],[Simulation],[CI]")
{
	// A vessel without particles holds no solid for the porosity to account for, so every porosity
	// it states is one. Which of the two fields it reads depends on its particles, and with none
	// of them it reads COL_POROSITY, which used to leave a TOTAL_POROSITY ignored without a word
	for (const std::string resolution : { "0D", "" })
	{
		for (const std::string field : { "COL_POROSITY", "TOTAL_POROSITY" })
		{
			INFO("Unit " << (resolution.empty() ? "STIRRED_TANK" : "COLUMN " + resolution) << ", field " << field);

			cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
			cadet::test::setSectionTimes(jpp, { 0.0, 100.0 });
			cadet::test::setInitialConditions(jpp, { 0.0 }, {}, 1.0);
			cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
			cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);

			jpp.pushScope("model");
			jpp.pushScope("unit_000");
			jpp.remove("INIT_LIQUID_VOLUME");
			jpp.remove("CONST_SOLID_VOLUME");
			jpp.remove("FLOWRATE_FILTER");
			jpp.set("LIQUID_VOLUME", 1.0);
			jpp.set("NPARTYPE", 0);
			jpp.set(field, 0.37);

			if (!resolution.empty())
			{
				jpp.set("UNIT_TYPE", std::string("COLUMN"));
				jpp.set("SPATIAL_RESOLUTION_BULK", resolution);
			}

			jpp.popScope();
			jpp.popScope();

			cadet::Driver drv;
			REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("Field " + field + " must be 1.0") && Catch::Contains("without particles (NPARTYPE = 0)"));
		}
	}

	// A vessel whose volume follows the net flow rate states its solid volume outright and reads
	// no porosity at all, which used to leave a TOTAL_POROSITY ignored there as well
	INFO("Unit STIRRED_TANK of variable volume, field TOTAL_POROSITY");

	cadet::JsonParameterProvider jpp = createCSTRBenchmark(1, 100.0, 1.0);
	cadet::test::setSectionTimes(jpp, { 0.0, 100.0 });
	cadet::test::setInitialConditions(jpp, { 0.0 }, {}, 1.0);
	cadet::test::setInletProfile(jpp, 0, 0, 1.0, 0.0, 0.0, 0.0);
	cadet::test::setFlowRates(jpp, 0, 0.1, 0.1, 0.0);

	jpp.pushScope("model");
	jpp.pushScope("unit_000");
	jpp.set("NPARTYPE", 0);
	jpp.set("TOTAL_POROSITY", 0.37);
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("Field TOTAL_POROSITY must be 1.0") && Catch::Contains("without particles (NPARTYPE = 0)"));
}

TEST_CASE("Column_0D rejects a filter flow rate", "[CSTR],[Column_1D],[Simulation],[CI]")
{
	// Liquid drawn without components is what a vessel does, not a column: all of what flows into
	// a column flows out of it again, whatever its spatial resolution
	cadet::JsonParameterProvider jpp = createConstantVolumeTestCase();
	setConstantVolume(jpp, 1.0, 2.0);

	jpp.pushScope("model");
	jpp.pushScope("unit_000");
	jpp.set("UNIT_TYPE", std::string("COLUMN"));
	jpp.set("SPATIAL_RESOLUTION_BULK", std::string("0D"));
	jpp.set("FLOWRATE_FILTER", std::vector<double>{ 0.0 });
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("FLOWRATE_FILTER is not available for a column"));
}
