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

#include "ColumnTests.hpp"
#include "ParticleHelper.hpp"
#include "ReactionModelTests.hpp"
#include "Weno.hpp"
#include "Utils.hpp"
#include "JsonTestModels.hpp"
#include "SimHelper.hpp"
#include "JacobianHelper.hpp"
#include "cadet/ModelBuilder.hpp"
#include "ModelBuilderImpl.hpp"
#include "cadet/FactoryFuncs.hpp"
#include "ParallelSupport.hpp"
#include "Approx.hpp"
#include "UnitOperationTests.hpp"
#include "cadet/cadet.hpp"
#include "model/UnitOperation.hpp"
#include "common/Driver.hpp"
#include "SimulationTypes.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

TEST_CASE("GRM2D LWE forward vs backward flow", "[GRM2D],[FV],[Simulation],[CI]")
{
	cadet::test::column::FVParams disc;

	// Test all WENO orders
	for (unsigned int i = 1; i <= cadet::Weno::maxOrder(); ++i)
	{
		disc.setBulkDiscParam("WENO_ORDER", static_cast<int>(i));
		cadet::test::column::testForwardBackward("COLUMN_MODEL_2D_GRM", disc, 1e-9, 2e-4);
	}
}

TEST_CASE("GRM2D Jacobian forward vs backward flow", "[GRM2D],[FV],[UnitOp],[Residual],[Jacobian],[CI]")
{
	// Test all WENO orders
	for (unsigned int i = 1; i <= cadet::Weno::maxOrder(); ++i)
		cadet::test::column::testJacobianWenoForwardBackwardFD("COLUMN_MODEL_2D_GRM", "FV", i, 1e-5, 0.0, 1e-3);
}

TEST_CASE("GRM2D numerical reference test for a three zone linear binding GRM with surface diffusion", "[GRM2D],[FV],[Simulation],[Reference],[Analytical],[CI]")
{
	const std::string& modelFilePath = std::string("/data/model_2DGRMsd3Zone_dynLin_1Comp_benchmark1.json");
	const std::string refFilePath = std::string("/data/ref_2DGRMsd3Zone_dynLin_1Comp_benchmark1_FV_axZ16radZ12parZ12.h5");
	const std::vector<double> absTol = { 1E-12 };
	const std::vector<double> relTol = { 1E-12 };

	cadet::test::column::FVParams disc(16, 12, 3, 12);
	const int simDataStride = 12; // number of radial ports

	cadet::test::column::testReferenceBenchmark(modelFilePath, refFilePath, "000", absTol, relTol, disc, true, simDataStride);
}

TEST_CASE("GRM2D analytical reference test for a three zone linear binding GRM with surface diffusion", "[GRM2D],[FV],[Simulation],[Reference],[Analytical],[CI]")
{
	const std::string& modelFilePath = std::string("/data/model_2DGRMsd3Zone_dynLin_1Comp_benchmark1.json");
	const std::string refFilePath = std::string("/data/refAna_2DGRMsd3Zone_dynLin_1Comp_radZ3_benchmark1.h5");
	const std::vector<double> absTol = { 1E-3 };
	const std::vector<double> relTol = { 5E-1 };

	cadet::test::column::FVParams disc(64, 12, 3, 12);
	const int simDataStride = 12; // number of radial ports

	cadet::test::column::testReferenceBenchmark(modelFilePath, refFilePath, "000", absTol, relTol, disc, true, simDataStride);
}

TEST_CASE("GRM2D time derivative Jacobian vs FD", "[GRM2D],[FV],[UnitOp],[Residual],[Jacobian],[FDtestGRM2D],[CI]")
{
	cadet::test::column::testTimeDerivativeJacobianFD("COLUMN_MODEL_2D_GRM", "FV", 1e-6, 0.0, 9e-4);
}

TEST_CASE("GRM2D rapid-equilibrium binding flux Jacobian vs FD", "[GRM2D],[FV],[UnitOp],[Residual],[Jacobian],[FDtestGRM2D],[CI]")
{
	cadet::test::column::testArrowHeadJacobianFD("COLUMN_MODEL_2D_GRM", false, 1e-6, 5e-7);
}

TEST_CASE("GRM2D dynamic binding flux Jacobian vs FD", "[GRM2D],[FV],[UnitOp],[Residual],[Jacobian],[FDtestGRM2D],[CI]")
{
	cadet::test::column::testArrowHeadJacobianFD("COLUMN_MODEL_2D_GRM", true, 1e-6, 2e-9);
}

TEST_CASE("GRM2D Jacobian follows a dynamic flow rate", "[GRM2D],[FV],[UnitOp],[Jacobian],[Inlet],[CI]")
{
	// The flow rate the geometry of the test model is dimensioned for, spread over its three radial
	// zones, see createColumnWithTwoCompLinearJson()
	const double pi = 3.14159265358979323846;
	const double flowRate = 5.75e-4 * (pi * 0.01 * 0.01) * 0.37 / 3.0;

	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", "FV");

	cadet::test::column::testJacobianDynamicFlowRate(jpp, 3.0, { flowRate, flowRate, flowRate });
}

TEST_CASE("GRM2D sensitivity Jacobians", "[GRM2D],[FV],[UnitOp],[Sensitivity],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", "FV");

	cadet::test::column::testFwdSensJacobians(jpp, 1e-4, 6e-7);
}

TEST_CASE("GRM2D initial condition sensitivities with a single radial zone", "[GRM2D],[FV],[UnitOp],[Sensitivity],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", "FV");

	jpp.pushScope("discretization");
	jpp.set("RADIAL_NCOL", 1);
	jpp.popScope();

	cadet::test::column::testInitialConditionSensitivities(jpp);
}

TEST_CASE("GRM2D forward sensitivity vs FD", "[GRM2D],[FV],[Sensitivity],[Simulation],[CI]")
{
	// Relative error is checked first, we use high absolute error for letting
	// some points that are far off pass the error test, too. This is required
	// due to errors in finite differences.
	const double fdStepSize[] = {5e-5, 1e-4, 1e-4, 1e-3};
	const double absTols[] = {3e5, 2e-3, 2e-4, 5e1};
	// The connection is compared against a difference quotient of two whole simulations, so what it
	// agrees to is set by the integration error of those runs rather than by the sensitivity, and
	// that error is not the same on every platform: the comparison that stays within 1e-4 for one
	// toolchain reaches 1.3e-4 for another.
	const double relTols[] = {5e-3, 7e-2, 8e-2, 5e-4};
	const double passRatio[] = {0.95, 0.9, 0.91, 0.83};
	cadet::test::column::testFwdSensSolutionFD("COLUMN_MODEL_2D_GRM", "FV", false, fdStepSize, absTols, relTols, passRatio);
}

// The tolerances are the largest deviation the two runs show, with a margin of ten. A
// sensitivity of a small magnitude is resolved to an absolute error rather than a relative one,
// which is why the absolute tolerances do not scale with the peak of their parameter.
//
// What the dispersion entry compares is bounded by the integration error of the two runs rather
// than by the sensitivity, and that error is not the same everywhere the tests run: the deviation
// that measures 1.7e-9 relatively in one environment measures 1.0e-8 in another, on the same
// sources and the same compiler. Its tolerance covers the larger of the two with the same margin,
// which still binds the two runs an order below the relative tolerance of 1e-6 each is integrated
// to.
TEST_CASE("GRM2D forward sensitivity forward vs backward flow", "[GRM2D],[FV],[Sensitivity],[Simulation],[CI]")
{
	const double absTols[] = {4e-5, 3.5e-8, 3.7e-8, 5e-1};
	const double relTols[] = {1e-7, 1.2e-3, 5.5e-2, 5e-10};
	const double passRatio[] = {0.99, 0.95, 0.98, 0.98};
	cadet::test::column::testFwdSensSolutionForwardBackward("COLUMN_MODEL_2D_GRM", "FV", absTols, relTols, passRatio);
}

TEST_CASE("GRM2D consistent initialization with linear binding", "[GRM2D],[FV],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationLinearBinding("COLUMN_MODEL_2D_GRM", "FV", 1e-12, 1e-12);
}

TEST_CASE("GRM2D consistent initialization with a non-binding component", "[GRM2D],[FV],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationNonBindingComponent("COLUMN_MODEL_2D_GRM", "FV", 1e-12, 1e-12, 0);
}

TEST_CASE("GRM2D consistent initialization with SMA binding", "[GRM2D],[FV],[ConsistentInit],[CI]")
{
	std::vector<double> y(4 * 3 + 4 * 8 * 3 + 8 * 3 * 3 * (4 + 4) + 4 * 8 * 3, 0.0);
// Optimal values:
//	const double bindingCell[] = {1.2, 2.0, 1.0, 1.5, 858.034, 66.7896, 3.53273, 2.53153, 
//		1.0, 1.8, 1.5, 1.6, 856.173, 64.457, 5.73227, 2.85286};
	const double bindingCell[] = {1.2, 2.0, 1.0, 1.5, 840.0, 63.0, 3.0, 3.0, 
		1.0, 1.8, 1.5, 1.6, 840.0, 63.0, 6.0, 3.0};
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, 4 * 3 + 4 * 8 * 3);
	cadet::test::util::repeat(y.data() + 4 * 3 + 4 * 8 * 3, bindingCell, 16, 3 * 8 * 3 / 2);
	cadet::test::util::populate(y.data() + 4 * 3 + 4 * 8 * 3 + 8 * 3 * 3 * (4 + 4), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, 4 * 8 * 3);

	cadet::test::column::testConsistentInitializationSMABinding("COLUMN_MODEL_2D_GRM", "FV", y.data(), 1e-14, 5e-4, -1, -1, "PTC");
}

TEST_CASE("GRM2D consistent sensitivity initialization with linear binding", "[GRM2D],[FV],[ConsistentInit],[Sensitivity],[CI]")
{
	// Fill state vector with given initial values
	const unsigned int numDofs = 2 * 3 + 2 * 8 * 3 + 8 * 3 * 3 * (2 + 2) + 2 * 8 * 3;
	std::vector<double> y(numDofs, 0.0);
	std::vector<double> yDot(numDofs, 0.0);
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, numDofs);
	cadet::test::util::populate(yDot.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.9)) + 1e-4; }, numDofs);

	cadet::test::column::testConsistentInitializationSensitivity("COLUMN_MODEL_2D_GRM", "FV", y.data(), yDot.data(), true, 1e-14);
}

TEST_CASE("GRM2D consistent sensitivity initialization with SMA binding", "[GRM2D],[FV],[ConsistentInit],[Sensitivity],[CI]")
{
	// Fill state vector with given initial values
	const unsigned int numDofs = 4 * 3 + 4 * 8 * 3 + 8 * 3 * 3 * (4 + 4) + 4 * 8 * 3;
	std::vector<double> y(numDofs, 0.0);
	std::vector<double> yDot(numDofs, 0.0);

	const double bindingCell[] = {1.0, 1.8, 1.5, 1.6, 840.0, 63.0, 6.0, 3.0};
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, 4 * 3 + 4 * 8 * 3);
	cadet::test::util::repeat(y.data() + 4 * 3 + 4 * 8 * 3, bindingCell, 8, 3 * 8 * 3);
	cadet::test::util::populate(y.data() + 4 * 3 + 4 * 8 * 3 + 8 * 3 * 3 * (4 + 4), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, 4 * 8 * 3);

	cadet::test::util::populate(yDot.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.9)) + 1e-4; }, numDofs);

	cadet::test::column::testConsistentInitializationSensitivity("COLUMN_MODEL_2D_GRM", "FV", y.data(), yDot.data(), false, 1e-9);
}

TEST_CASE("GRM2D inlet DOF Jacobian", "[GRM2D],[FV],[UnitOp],[Jacobian],[Inlet],[CI]")
{
	cadet::test::column::testInletDofJacobian("COLUMN_MODEL_2D_GRM", "FV");
}

TEST_CASE("GRM2D LWE one vs two identical particle types match", "[GRM2D],[FV],[Simulation],[ParticleType],[CI]")
{
	cadet::test::particle::testOneVsTwoIdenticalParticleTypes("COLUMN_MODEL_2D_GRM", "FV", 1e-7, 5e-5);
}

TEST_CASE("GRM2D LWE separate identical particle types match", "[GRM2D],[FV],[Simulation],[ParticleType],[CI]")
{
	cadet::test::particle::testSeparateIdenticalParticleTypes("COLUMN_MODEL_2D_GRM", "FV", 1e-15, 1e-15);
}

TEST_CASE("GRM2D linear binding single particle matches particle distribution", "[GRM2D],[FV],[Simulation],[ParticleType],[CI]")
{
	cadet::test::particle::testLinearMixedParticleTypes("COLUMN_MODEL_2D_GRM", "FV", 5e-8, 5e-5);
}

// Automatic differentiation supplies the particle blocks of the Jacobian, the bulk transport
// block is assembled analytically either way. A model that forgets the latter in AD mode still
// integrates, but solves with a bulk block of zeros and silently returns a different answer.
TEST_CASE("GRM2D LWE matches with an AD Jacobian", "[GRM2D],[Simulation],[AD],[CI]")
{
	const std::string spatialMethod = GENERATE(std::string("FV"), std::string("DG"));
	DYNAMIC_SECTION("Spatial method " << spatialMethod)
	{
		const auto outletOf = [&](bool analyticJac)
		{
			cadet::JsonParameterProvider jpp = createLWE("COLUMN_MODEL_2D_GRM", spatialMethod);
			// The two runs are compared against each other, so the integration error has to stay
			// well below the difference a wrong Jacobian makes
			cadet::test::setTimeIntegratorTolerances(jpp, 1e-12, 1e-10);
			jpp.pushScope("model");
			jpp.pushScope("unit_000");
			jpp.pushScope("discretization");
			jpp.set("USE_ANALYTIC_JACOBIAN", analyticJac);
			jpp.popScope();
			jpp.popScope();
			jpp.popScope();

			cadet::Driver drv;
			drv.configure(jpp);
			drv.run();

			cadet::InternalStorageUnitOpRecorder const* const rec = drv.solution()->unitOperation(0);
			double const* const out = rec->outlet();
			return std::vector<double>(out, out + rec->numDataPoints() * rec->numComponents() * rec->numOutletPorts());
		};

		const std::vector<double> analytic = outletOf(true);
		const std::vector<double> ad = outletOf(false);
		REQUIRE(analytic.size() == ad.size());
		REQUIRE(analytic.size() > 0);

		for (std::size_t i = 0; i < analytic.size(); ++i)
			CHECK(analytic[i] == cadet::test::makeApprox(ad[i], 1e-4, 1e-10));
	}
}
TEST_CASE("GRM2D multiple particle types Jacobian analytic vs AD", "[GRM2D],[FV],[Jacobian],[AD],[ParticleType],[CI]")
{
	cadet::test::particle::testJacobianMixedParticleTypes("COLUMN_MODEL_2D_GRM", "FV");
}

TEST_CASE("GRM2D multiple particle types time derivative Jacobian vs FD", "[GRM2D],[FV],[UnitOp],[Residual],[Jacobian],[ParticleType],[FDtestGRM2D],[CI]")
{
	cadet::test::particle::testTimeDerivativeJacobianMixedParticleTypesFD("COLUMN_MODEL_2D_GRM", "FV", 1e-6, 0.0, 5e-3);
}

TEST_CASE("GRM2D linear binding single particle matches spatially dependent particle distribution", "[GRM2D],[FV],[Simulation],[ParticleType],[CI]")
{
	cadet::test::particle::testLinearSpatiallyMixedParticleTypes("COLUMN_MODEL_2D_GRM", "FV", 5e-8, 5e-5);
}

TEST_CASE("GRM2D multiple spatially dependent particle types flux Jacobian vs FD", "[GRM2D],[FV],[UnitOp],[Residual],[Jacobian],[ParticleType],[FDtestGRM2D],[CI]")
{
	cadet::test::particle::testArrowHeadJacobianSpatiallyMixedParticleTypes("COLUMN_MODEL_2D_GRM", 1e-6, 1e-7, 1e-5);
}

TEST_CASE("GRM2D dynamic reactions time derivative Jacobian vs FD bulk", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("COLUMN_MODEL_2D_GRM", "FV", true, false, false, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D dynamic reactions time derivative Jacobian vs FD particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("COLUMN_MODEL_2D_GRM", "FV", false, true, false, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D dynamic reactions time derivative Jacobian vs FD modified particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("COLUMN_MODEL_2D_GRM", "FV", false, true, true, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D dynamic reactions time derivative Jacobian vs FD bulk and particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("COLUMN_MODEL_2D_GRM", "FV", true, true, false, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D dynamic reactions time derivative Jacobian vs FD bulk and modified particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("COLUMN_MODEL_2D_GRM", "FV", true, true, true, 1e-5, 1e-14, 8e-4);
}

inline cadet::JsonParameterProvider createColumnWithTwoCompLinearBindingThreeParticleTypesGRM2D()
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", "FV");

	const double parVolFrac[] = {0.3, 0.6, 0.1};
	const double parFactor[] = {0.9, 0.8};
	cadet::test::particle::extendModelToManyParticleTypes(jpp, 3, parFactor, parVolFrac);

	return jpp;
}

TEST_CASE("GRM2D multi particle types dynamic reactions time derivative Jacobian vs FD bulk", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBindingThreeParticleTypesGRM2D();
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD(jpp, true, false, false, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D multi particle types dynamic reactions time derivative Jacobian vs FD particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBindingThreeParticleTypesGRM2D();
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD(jpp, false, true, false, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D multi particle types dynamic reactions time derivative Jacobian vs FD modified particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBindingThreeParticleTypesGRM2D();
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD(jpp, false, true, true, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D multi particle types dynamic reactions time derivative Jacobian vs FD bulk and particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBindingThreeParticleTypesGRM2D();
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD(jpp, true, true, false, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D multi particle types dynamic reactions time derivative Jacobian vs FD bulk and modified particle", "[GRM2D],[FV],[Jacobian],[Residual],[ReactionModel],[ParticleType],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBindingThreeParticleTypesGRM2D();
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD(jpp, true, true, true, 1e-5, 1e-14, 8e-4);
}

TEST_CASE("GRM2D with 1 radial zone matches GRM", "[GRM],[GRM2D],[FV],[UnitOp],[Jacobian],[CI]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	// Create a unit
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "FV");
	// VELOCITY is no longer a JSON input field (1D models derive it from CROSS_SECTION_AREA); this
	// is only used below to synthesize a matching flow rate for both units via setFlowRates(), so
	// the historical literal value (what used to be set directly as VELOCITY) is used here.
	const double velocity = 5.75e-4;
	const double colPorosity = jpp.getDouble("COL_POROSITY");
	const double crossSectionArea = jpp.getDouble("CROSS_SECTION_AREA");

	jpp.set("COL_DISPERSION_RADIAL", 0.0);

	jpp.pushScope("discretization");
	jpp.set("SPATIAL_SCHEME", "FV");
	// One config serves both units, so the axial count is there under the name each of them
	// takes it under: the 1D unit reads NCOL, the 2D unit the direction it belongs to
	jpp.set("AXIAL_NCOL", jpp.getInt("NCOL"));
	jpp.set("RADIAL_NCOL", 1);
	jpp.set("RADIAL_DISC_TYPE", "EQUIDISTANT");
	jpp.set("LINEAR_SOLVER_BULK", "DENSE");
	jpp.popScope();

	jpp.set("UNIT_TYPE", "GENERAL_RATE_MODEL");
	cadet::IModel* const iUnitGrm = mb->createUnitOperation(jpp, 0);
	jpp.set("UNIT_TYPE", "COLUMN");
	jpp.set("SPATIAL_RESOLUTION_BULK", "2D");
	const double colDispAx = jpp.getDouble("COL_DISPERSION");
	jpp.set("COL_DISPERSION_AXIAL", colDispAx);
	cadet::IModel* const iUnitGrm2d = mb->createUnitOperation(jpp, 0);
	REQUIRE(nullptr != iUnitGrm);
	REQUIRE(nullptr != iUnitGrm2d);

	cadet::IUnitOperation* const grm = reinterpret_cast<cadet::IUnitOperation*>(iUnitGrm);
	cadet::IUnitOperation* const grm2d = reinterpret_cast<cadet::IUnitOperation*>(iUnitGrm2d);

	// Set WENO order
	const int wenoOrder = 3;
	cadet::test::column::setWenoOrder(jpp, wenoOrder);

	// Configure
	cadet::ModelBuilder& temp = *reinterpret_cast<cadet::ModelBuilder*>(mb);
	REQUIRE(grm->configureModelDiscretization(jpp, temp));
	REQUIRE(grm->configure(jpp));
	REQUIRE(grm2d->configureModelDiscretization(jpp, temp));
	REQUIRE(grm2d->configure(jpp));

	REQUIRE(grm2d->numDofs() == grm->numDofs());

	const cadet::active flowIn[] = {velocity * colPorosity * crossSectionArea};
	const cadet::active flowOut[] = {velocity * colPorosity * crossSectionArea};
	grm->setFlowRates(flowIn, flowOut);
	grm2d->setFlowRates(flowIn, flowOut);

	// Obtain memory for state, Jacobian multiply direction, Jacobian column
	const unsigned int nDof = grm->numDofs();
	std::vector<double> y(nDof, 0.0);
	std::vector<double> yDot(nDof, 0.0);
	std::vector<double> jacDir(nDof, 0.0);
	std::vector<double> jacCol1(nDof, 0.0);
	std::vector<double> jacCol2(nDof, 0.0);
	cadet::util::ThreadLocalStorage tls;
	tls.resize(std::max(grm2d->threadLocalMemorySize(), grm->threadLocalMemorySize()));

	// Fill state vectors with some values
	cadet::test::util::populate(y.data(), [=](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, nDof);
	cadet::test::util::populate(yDot.data(), [=](unsigned int idx) { return std::abs(std::sin((idx + nDof) * 0.13)) + 1e-4; }, nDof);

	// Setup matrices
	const cadet::AdJacobianParams noAdParams{nullptr, nullptr, 0u};
	grm->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, noAdParams);
	grm2d->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, noAdParams);

	// Compute Jacobian
	const cadet::SimulationTime simTime{0.0, 0u};
	const cadet::ConstSimulationState simState{y.data(), yDot.data()};
	grm->residualWithJacobian(simTime, simState, jacCol1.data(), noAdParams, tls);
	grm2d->residualWithJacobian(simTime, simState, jacCol2.data(), noAdParams, tls);

	for (unsigned int i = 0; i < nDof; ++i)
	{
		CAPTURE(i);
		CHECK(jacCol1[i] == jacCol2[i]);
	}

	// Compare Jacobian
	cadet::test::compareJacobian(grm, grm2d, y.data(), yDot.data(), jacDir.data(), jacCol1.data(), jacCol2.data(), 0.0, 1e-15);

	// Compare Jacobian solutions
	cadet::test::util::populate(jacCol1.data(), [=](unsigned int idx) { return std::abs(std::sin((idx + 2 * nDof) * 0.17)) + 1e-4; }, nDof);
	std::copy(jacCol1.begin(), jacCol1.end(), jacCol2.begin());
	std::fill(jacDir.begin(), jacDir.end(), 1.0);

	REQUIRE(grm->linearSolve(0.0, 1.0, 0.33, jacCol1.data(), jacDir.data(), simState) == 0);
	REQUIRE(grm2d->linearSolve(0.0, 1.0, 0.33, jacCol2.data(), jacDir.data(), simState) == 0);

	for (unsigned int i = 0; i < nDof; ++i)
	{
		CAPTURE(i);
		CHECK(jacCol1[i] == cadet::test::makeApprox(jacCol2[i], 1e-12, 1e-15));
	}

	mb->destroyUnitOperation(iUnitGrm2d);
	mb->destroyUnitOperation(iUnitGrm);
	cadet::destroyModelBuilder(mb);
}

namespace
{
	/**
	 * @brief Sets geometry, core radius and radial discretization of the first particle type of a unit operation
	 */
	void setParticleGeometry2D(cadet::JsonParameterProvider& jpp, const std::string& geom, double relCoreRadius, const std::string& discType, const std::vector<double>& relInterfaces)
	{
		jpp.pushScope("particle_type_000");
		jpp.set("PAR_GEOM", geom);
		jpp.set("PAR_CORERADIUS", relCoreRadius * jpp.getDouble("PAR_RADIUS"));
		jpp.pushScope("discretization");
		jpp.set("DISC_TYPE", discType);
		if (discType == "USER_DEFINED")
			jpp.set("GRID_FACES", relInterfaces);
		jpp.popScope();
		jpp.popScope();
	}

	/**
	 * @brief Evaluates the residual of a unit operation at a fixed sample state whose entries from @p zeroFrom on are zero
	 */
	std::vector<double> residualAtSampleState2D(cadet::JsonParameterProvider& jpp, unsigned int& nDof, unsigned int zeroFrom)
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
		nDof = unit->numDofs();
		std::vector<double> y(nDof, 0.0);
		std::vector<double> res(nDof, 0.0);
		cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, nDof);
		std::fill(y.begin() + std::min(zeroFrom, nDof), y.end(), 0.0);

		cadet::util::ThreadLocalStorage tls;
		tls.resize(unit->threadLocalMemorySize());
		const cadet::AdJacobianParams noParams{ nullptr, nullptr, 0u };
		unit->notifyDiscontinuousSectionTransition(0.0, 0u, { y.data(), nullptr }, noParams);
		unit->residual(cadet::SimulationTime{ 0.0, 0u }, cadet::ConstSimulationState{ y.data(), nullptr }, res.data(), tls);

		mb->destroyUnitOperation(unit);
		cadet::destroyModelBuilder(mb);
		return res;
	}
}

TEST_CASE("2D column units apply the particle geometry", "[GRM2D],[FV],[DG2D],[UnitOp],[Residual],[CI]")
{
	const std::vector<std::string> geometries = { "SPHERE", "CYLINDER", "SLAB" };

	// The residual has to depend on PAR_GEOM
	for (const std::string spatialMethod : { "FV", "DG" })
	{
		std::vector<std::vector<double>> res;
		for (const std::string& geom : geometries)
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", spatialMethod);
			setParticleGeometry2D(jpp, geom, 0.0, "EQUIDISTANT", {});
			unsigned int nDof = 0;
			res.push_back(residualAtSampleState2D(jpp, nDof, std::numeric_limits<unsigned int>::max()));
		}

		for (std::size_t a = 0; a < res.size(); ++a)
		{
			for (std::size_t b = a + 1; b < res.size(); ++b)
			{
				double maxDiff = 0.0;
				double maxAbs = 0.0;
				for (std::size_t i = 0; i < res[a].size(); ++i)
				{
					maxDiff = std::max(maxDiff, std::abs(res[a][i] - res[b][i]));
					maxAbs = std::max(maxAbs, std::abs(res[a][i]));
				}

				INFO("Spatial method " << spatialMethod << ", " << geometries[a] << " vs " << geometries[b]);
				CHECK(maxDiff > 1e-3 * maxAbs);
			}
		}
	}

	// Without film diffusion, surface diffusion and binding, every particle of the FV discretized 2D GRM is closed and
	// the residuals of its liquid phase weighted with the true cell volumes of the configured geometry sum to zero
	const double parPorosity = 0.75;
	const unsigned int nComp = 2;
	const unsigned int strideParShell = nComp + 2; // two bound states
	for (std::size_t g = 0; g < geometries.size(); ++g)
	{
		const double geomExponent = 3.0 - static_cast<double>(g);
		for (const double relCoreRadius : { 0.0, 0.3 })
		{
			for (const std::string discType : { "EQUIDISTANT", "EQUIVOLUME", "USER_DEFINED" })
			{
				INFO("Geometry " << geometries[g] << ", PAR_CORERADIUS / PAR_RADIUS " << relCoreRadius << ", DISC_TYPE " << discType);

				cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", "FV");
				jpp.pushScope("discretization");
				const unsigned int nCol = jpp.getInt("AXIAL_NCOL");
				const unsigned int nRad = jpp.getInt("RADIAL_NCOL");
				jpp.popScope();
				jpp.pushScope("particle_type_000");
				const double parRadius = jpp.getDouble("PAR_RADIUS");
				jpp.set("FILM_DIFFUSION", std::vector<double>(nComp, 0.0));
				jpp.set("HAS_SURFACE_DIFFUSION", false);
				jpp.set("SURFACE_DIFFUSION", std::vector<double>(nComp, 0.0));
				jpp.pushScope("discretization");
				const unsigned int nCells = jpp.getInt("NCELLS");
				jpp.popScope();
				jpp.pushScope("adsorption");
				jpp.set("LIN_KA", std::vector<double>(nComp, 0.0));
				jpp.set("LIN_KD", std::vector<double>(nComp, 0.0));
				jpp.popScope();
				jpp.popScope();

				// Relative interfaces from the core to the particle surface
				std::vector<double> relInterfaces(nCells + 1);
				for (unsigned int k = 0; k <= nCells; ++k)
					relInterfaces[k] = std::sqrt(static_cast<double>(k) / nCells);
				setParticleGeometry2D(jpp, geometries[g], relCoreRadius, discType, relInterfaces);

				// Absolute interfaces from the core to the particle surface
				const double coreRadius = relCoreRadius * parRadius;
				std::vector<double> interfaces(nCells + 1);
				for (unsigned int k = 0; k <= nCells; ++k)
				{
					if (discType == "EQUIVOLUME")
						interfaces[k] = std::pow(std::pow(coreRadius, geomExponent) + static_cast<double>(k) / nCells * (std::pow(parRadius, geomExponent) - std::pow(coreRadius, geomExponent)), 1.0 / geomExponent);
					else if (discType == "USER_DEFINED")
						interfaces[k] = coreRadius + relInterfaces[k] * (parRadius - coreRadius);
					else
						interfaces[k] = coreRadius + static_cast<double>(k) / nCells * (parRadius - coreRadius);
				}

				// State layout: inlet, bulk, particles (cells ordered from the surface to the core), fluxes (set to zero)
				const unsigned int offsetCp = nComp * nRad + nComp * nCol * nRad;
				const unsigned int offsetJf = offsetCp + nCol * nRad * nCells * strideParShell;
				unsigned int nDof = 0;
				const std::vector<double> res = residualAtSampleState2D(jpp, nDof, offsetJf);
				REQUIRE(nDof == offsetJf + nComp * nCol * nRad);

				double maxRelError = 0.0;
				for (unsigned int particle = 0; particle < nCol * nRad; ++particle)
				{
					for (unsigned int comp = 0; comp < nComp; ++comp)
					{
						double massRate = 0.0;
						double scale = 0.0;
						for (unsigned int cell = 0; cell < nCells; ++cell)
						{
							const double cellVolume = (std::pow(interfaces[nCells - cell], geomExponent) - std::pow(interfaces[nCells - cell - 1], geomExponent)) / geomExponent;
							const double r = res[offsetCp + (particle * nCells + cell) * strideParShell + comp];
							massRate -= parPorosity * cellVolume * r;
							scale += parPorosity * std::abs(cellVolume * r);
						}
						maxRelError = std::max(maxRelError, std::abs(massRate) / scale);
					}
				}

				CAPTURE(maxRelError);
				CHECK(maxRelError <= 1e-12);
			}
		}
	}
}

const char* getTestDirectory();

TEST_CASE("GRM2D rejects a section dependent film diffusion with too few sections", "[GRM2D],[FV],[Simulation],[CI]")
{
	// Three sections, but film diffusion is only given for two of them
	cadet::JsonParameterProvider jpp(cadet::JsonParameterProvider::fromFile(std::string(getTestDirectory()) + "/data/model_2DGRMsd3Zone_dynLin_1Comp_benchmark1.json"));
	nlohmann::json& config = *jpp.data();
	config["solver"]["sections"]["NSEC"] = 3;
	config["solver"]["sections"]["SECTION_TIMES"] = {0.0, 10.0, 20.0, 30.0};
	config["solver"]["sections"]["SECTION_CONTINUITY"] = {0, 0};
	config["solver"]["USER_SOLUTION_TIMES"] = {0.0, 10.0, 20.0, 30.0};
	config["model"]["unit_000"]["discretization"]["AXIAL_NCOL"] = 4;
	config["model"]["unit_000"]["particle_type_000"]["discretization"]["NCELLS"] = 2;
	config["model"]["unit_000"]["particle_type_000"]["FILM_DIFFUSION"] = {6.9e-6, 6.9e-6};

	cadet::Driver drv;
	REQUIRE_THROWS_WITH(drv.configure(jpp), Catch::Contains("Field FILM_DIFFUSION has 2 elements, but 1 (one section) or 3 (3 sections) are required"));
}

// A radially resolved unit stores its initial conditions per radial zone. The radius independent
// id must therefore address the first zone only, not the whole array, or it spells components and
// particle types the model does not have and a sensitivity of one of them reads out of bounds.
// Parameters such as CONNECTION and COL_POROSITY put ports and radial zones in these two fields
// by design, so the check is limited to the initial conditions.
TEST_CASE("GRM2D registers no initial condition outside the model dimensions", "[GRM2D],[Parameter],[CI]")
{
	const std::string spatialMethod = GENERATE(std::string("FV"), std::string("DG"));
	cadet::JsonParameterProvider jpp = createLWE("COLUMN_MODEL_2D_GRM", spatialMethod);

	jpp.pushScope("model");
	jpp.pushScope("unit_000");
	const unsigned int nComp = static_cast<unsigned int>(jpp.getInt("NCOMP"));
	const unsigned int nParType = jpp.exists("NPARTYPE") ? static_cast<unsigned int>(jpp.getInt("NPARTYPE")) : 1u;
	jpp.popScope();
	jpp.popScope();

	cadet::Driver drv;
	drv.configure(jpp);

	const std::unordered_map<cadet::ParameterId, double> params = drv.simulator()->getAllParameterValues();
	REQUIRE(!params.empty());

	const cadet::StringHash initC = cadet::hashStringRuntime("INIT_C");
	const cadet::StringHash initCp = cadet::hashStringRuntime("INIT_CP");

	unsigned int nChecked = 0;
	for (const std::pair<const cadet::ParameterId, double>& p : params)
	{
		if ((p.first.name != initC) && (p.first.name != initCp))
			continue;

		++nChecked;
		CHECK(p.first.component < nComp);
		if (p.first.particleType != cadet::ParTypeIndep)
			CHECK(p.first.particleType < nParType);
	}
	CHECK(nChecked > 0);
}
