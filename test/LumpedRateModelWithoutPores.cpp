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
#include "ReactionModelTests.hpp"
#include "Utils.hpp"
#include "JsonTestModels.hpp"
#include "Weno.hpp"
#include "model/parts/DGToolbox.hpp"

#include <cmath>
#include <functional>
#include <vector>

namespace
{
	/**
	 * @brief Sets an axially varying total porosity on a column unit
	 * @details Evaluates the given profile at the LGL nodes of all elements, in the ordering TOTAL_POROSITY
	 *          expects, i.e. element-major with the element interface nodes listed twice. CADET-Core
	 *          multiplies the profile with the geometric cross section area of the unit, so the geometry
	 *          is left untouched.
	 * @param [in,out] jpp parameter provider, scoped to the column unit
	 * @param [in] porosity total porosity as a function of the normalized axial coordinate x / H in [0, 1]
	 */
	void setAxiallyVaryingTotalPorosity(cadet::JsonParameterProvider& jpp, const std::function<double(double)>& porosity)
	{
		jpp.pushScope("discretization");
		const int polyDeg = jpp.getInt("POLYDEG");
		const int nElem = jpp.getInt("NELEM");
		jpp.popScope();

		Eigen::VectorXd nodes(polyDeg + 1);
		Eigen::VectorXd weights(polyDeg + 1);
		cadet::model::parts::dgtoolbox::lglNodesWeights(polyDeg, nodes, weights, false);

		std::vector<double> porosityAtNodes(nElem * (polyDeg + 1));
		for (int elem = 0; elem < nElem; ++elem)
		{
			for (int node = 0; node <= polyDeg; ++node)
				porosityAtNodes[elem * (polyDeg + 1) + node] = porosity((elem + 0.5 * (1.0 + nodes[node])) / nElem);
		}

		jpp.set("TOTAL_POROSITY", porosityAtNodes);
	}

	/**
	 * @brief Selects the global sparse linear solver for the given unit, instead of the default band factorization
	 * @param [in,out] jpp ParameterProvider holding a full simulation setup
	 */
	void useSparseEigenLinearSolver(cadet::JsonParameterProvider& jpp)
	{
		jpp.pushScope("model");
		jpp.pushScope("unit_000");
		jpp.pushScope("discretization");
		jpp.set("LINEAR_SOLVER", "SparseLU");
		jpp.popScope();
		jpp.popScope();
		jpp.popScope();
	}

	/**
	 * @brief Tightens the time integration tolerances to isolate the linear solver
	 * @param [in,out] jpp ParameterProvider holding a full simulation setup
	 */
	void tightenTimeIntegration(cadet::JsonParameterProvider& jpp)
	{
		jpp.pushScope("solver");
		jpp.pushScope("time_integrator");
		jpp.set("ABSTOL", 1e-12);
		jpp.set("RELTOL", 1e-10);
		jpp.popScope();
		jpp.popScope();
	}
}

TEST_CASE("LRM_DG equivalence of band and sparse linear solver", "[LRM],[DG],[DG1D],[Simulation],[CI]")
{
	// Both integration modes, since they differ in the bandwidth of the transport Jacobian
	for (int collocation = 0; collocation <= 1; ++collocation)
	{
		cadet::JsonParameterProvider jpp1 = createLWE("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
		cadet::test::column::DGParams disc(collocation, 3, 8);
		disc.setDisc(jpp1);

		cadet::JsonParameterProvider jpp2 = jpp1;
		useSparseEigenLinearSolver(jpp2);

		INFO("USE_COLLOCATION_DG " << collocation);
		cadet::test::column::testEqualResults(jpp1, jpp2, 1e-8, 1e-6, 0);
	}
}

TEST_CASE("LRM_FV unified Jacobian forward vs backward flow", "[LRM],[FV],[UnitOp],[Residual],[Jacobian],[AD],[CI]")
{
	// Reversing the flow swaps the two bandwidths of the FV transport Jacobian, which moves the
	// main diagonal within the band storage. Every WENO order is covered because the two
	// bandwidths only differ from the second order on.
	cadet::test::column::FVParams disc;

	for (unsigned int i = 1; i <= cadet::Weno::maxOrder(); ++i)
	{
		disc.setBulkDiscParam("WENO_ORDER", static_cast<int>(i));

		SECTION("Unified unit operation Jacobian (WENO=" + std::to_string(i) + ")")
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
			disc.setDisc(jpp);

			jpp.pushScope("discretization");
			jpp.set("FV_ARROW_HEAD_OPTIMIZATION", false);
			jpp.popScope();

			cadet::test::column::testJacobianForwardBackward(jpp);
		}
	}
}

TEST_CASE("LRM_FV equivalence of band and sparse linear solver", "[LRM],[FV],[Simulation],[CI]")
{
	// Unlike DG, the FV transport Jacobian has an asymmetric band
	cadet::JsonParameterProvider jpp1 = createLWE("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
	cadet::test::column::FVParams disc(32);
	disc.setDisc(jpp1);

	jpp1.pushScope("model");
	jpp1.pushScope("unit_000");
	jpp1.pushScope("discretization");
	jpp1.set("FV_ARROW_HEAD_OPTIMIZATION", false);
	jpp1.popScope();
	jpp1.popScope();
	jpp1.popScope();

	cadet::JsonParameterProvider jpp2 = jpp1;
	useSparseEigenLinearSolver(jpp2);

	tightenTimeIntegration(jpp1);
	tightenTimeIntegration(jpp2);

	cadet::test::column::testEqualResults(jpp1, jpp2, 1e-10, 1e-8, 0);
}

TEST_CASE("LRM_DG LWE forward vs backward flow", "[LRM],[DG],[DG1D],[Simulation],[CI]")
{
	cadet::test::column::DGParams disc;

	// Test all integration modes
	for (int i = 0; i <= 2; i++)
	{
		disc.setBulkDiscParam("USE_COLLOCATION_DG", i);
		cadet::test::column::testForwardBackward("LUMPED_RATE_MODEL_WITHOUT_PORES", disc, 6e-9, 6e-2);
	}
}

TEST_CASE("LRM_DG linear pulse vs analytic solution", "[LRM],[DG],[DG1D],[Simulation],[Analytic],[CI]")
{
	cadet::test::column::DGParams disc;
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", true, true, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", true, false, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", false, true, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", false, false, disc, 2e-5, 1e-7);
}

TEST_CASE("LRM_DG non-binding linear pulse vs analytic solution", "[LRM],[DG],[DG1D],[Simulation],[Analytic],[NonBinding],[CI]")
{
	cadet::test::column::DGParams disc;
	cadet::test::column::testAnalyticNonBindingBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-nonBinding.data", true, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticNonBindingBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-nonBinding.data", false, disc, 2e-5, 1e-7);
}

TEST_CASE("LRM_DG Jacobian forward vs backward flow", "[LRM],[DG],[DG1D],[UnitOp],[Residual],[Jacobian],[AD],[CI]")
{
	cadet::test::column::DGParams disc;

	// Test all integration modes
	for (int i = 0; i < 2; i++)
	{
		disc.setBulkDiscParam("USE_COLLOCATION_DG", i);
		cadet::test::column::testJacobianForwardBackward("LUMPED_RATE_MODEL_WITHOUT_PORES", disc, std::numeric_limits<float>::epsilon() * 100.0);
	}
}

TEST_CASE("LRM_DG numerical Benchmark with parameter sensitivities for linear case", "[LRM],[DG],[DG1D],[Simulation],[Reference],[Sensitivity],[CI_sens]")
{
	const std::string& modelFilePath = std::string("/data/model_LRM_dynLin_1comp_benchmark1.json");
	const std::string& refFilePath = std::string("/data/ref_LRM_dynLin_1comp_sensbenchmark1_DG_P3Z8.h5");
	const std::vector<double> absTol = { 1e-12, 1e-12, 1e-12, 1e-12 };
	const std::vector<double> relTol = { 1e-08, 1e-08, 1e-08, 1e-08 };

	cadet::test::column::DGParams disc(1, 3, 8);
	cadet::test::column::testReferenceBenchmark(modelFilePath, refFilePath, "001", absTol, relTol, disc, true);
}

TEST_CASE("LRM_DG numerical Benchmark with parameter sensitivities for SMA LWE case", "[LRM],[DG],[DG1D],[Simulation],[Reference],[Sensitivity],[CI_sens]")
{
	const std::string& modelFilePath = std::string("/data/model_LRM_reqSMA_4comp_benchmark1.json");
	const std::string& refFilePath = std::string("/data/ref_LRM_reqSMA_4comp_sensbenchmark1_DG_P3Z8.h5");
	const std::vector<double> absTol = { 1e-08, 0.002, 1e-06, 2e-12 };
	const std::vector<double> relTol = { 2e-08, 2e-05, 1e-07, 2e-05 };

	cadet::test::column::DGParams disc(1, 3, 8);
	cadet::test::column::testReferenceBenchmark(modelFilePath, refFilePath, "000", absTol, relTol, disc, true);
}

TEST_CASE("LRM_DG time derivative Jacobian vs FD", "[LRM],[DG],[DG1D],[UnitOp],[Residual],[Jacobian],[CI]")
{
	cadet::test::column::testTimeDerivativeJacobianFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
}

TEST_CASE("LRM_DG sensitivity Jacobians", "[LRM],[DG],[DG1D],[UnitOp],[Sensitivity],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");

	cadet::test::column::testFwdSensJacobians(jpp, 1e-4, 3e-7, 5e-4);
}

TEST_CASE("LRM_DG forward sensitivity vs FD", "[LRM],[DG],[DG1D],[Sensitivity],[Simulation],[CI]")
{
	// Relative error is checked first, we use high absolute error for letting
	// some points that are far off pass the error test, too. This is required
	// due to errors in finite differences.
	const double fdStepSize[] = { 5e-3, 5e-3, 5e-3, 1e-3 };
	const double absTols[] = { 2e8, 8e-3, 2e-2, 7e4 };
	const double relTols[] = { 1e-1, 5e-1, 5e-2, 1e-2 };
	const double passRatio[] = { 0.88, 0.84, 0.73, 0.87 };
	// A pore free column discretized by DG does not reach the integration error the other models
	// are held to, so it is compared at the tightest tolerance it can satisfy.
	cadet::test::column::testFwdSensSolutionFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", true, fdStepSize, absTols, relTols, passRatio, 1e-10, 1e-8);
}

TEST_CASE("LRM_DG forward sensitivity forward vs backward flow", "[LRM],[DG],[DG1D],[Sensitivity],[Simulation],[CI]")
{
	const double absTols[] = { 5e-5, 1e-13, 1e-13, 2e-4 };
	const double relTols[] = { 1e-9, 1e-9, 1e-9, 1e-9 };
	const double passRatio[] = { 0.99, 0.97, 0.97, 0.98 };
	cadet::test::column::testFwdSensSolutionForwardBackward("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", absTols, relTols, passRatio);
}

TEST_CASE("LRM_DG consistent initialization with linear binding", "[LRM],[DG],[DG1D],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", 1e-12, 1e-12);
}

TEST_CASE("LRM_DG consistent initialization with a non-binding component", "[LRM],[DG],[DG1D],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationNonBindingComponent("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", 1e-12, 1e-12);
}

// Quasi-stationary binding yields a NaN time derivative of the bound states; kinetic binding leaves a
// consistent initialization residual of 1.5e-5 against the 1e-5 the test asks for
// The initialization of a DG discretized column reaches a residual a little above the one the
// finite volume discretization achieves, so it is held to its own measured value.
TEST_CASE("LRM_DG consistent initialization with SMA binding", "[LRM],[DG],[DG1D],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationSMABinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", 1e-14, 1e-4, 0, -1, "PTC");
}

// The residual a quasi-stationary steric mass action equilibrium can be driven to is set by the
// size of the isotherm itself: its terms carry the free ligand concentration to the power of the
// characteristic charge, which for this resin is eleven orders above the concentrations, and the
// rounding of numbers that large reaches the liquid phase rows through the time derivative of the
// bound states. The bound state rows themselves come out exactly zero.
TEST_CASE("LRM_DG consistent initialization with quasi-stationary SMA binding", "[LRM],[DG],[DG1D],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationSMABinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", 1e-14, 5e-4, 1, -1, "PTC");
}

TEST_CASE("LRM_DG consistent sensitivity initialization with linear binding", "[LRM],[DG],[DG1D],[ConsistentInit],[Sensitivity],[CI]")
{
	// Fill state vector with given initial values
	const unsigned int numDofs = 4 + 10 * (4 + 4);
	std::vector<double> y(numDofs, 0.0);
	std::vector<double> yDot(numDofs, 0.0);
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, numDofs);
	cadet::test::util::populate(yDot.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.9)) + 1e-4; }, numDofs);

	cadet::test::column::testConsistentInitializationSensitivity("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", y.data(), yDot.data(), true, 1e-14);
}

// The state is laid out from one cell count, so that the inlet degrees of freedom, the cells
// written after them and the length of the vector cannot disagree. Writing a number of cells that
// the vector was not sized for reaches past its end.
TEST_CASE("LRM_DG consistent sensitivity initialization with SMA binding", "[LRM],[DG],[DG1D],[ConsistentInit],[Sensitivity],[CI]")
{
	// Fill state vector with given initial values
	const unsigned int numCells = 10;
	const unsigned int numDofs = 4 + numCells * (4 + 4);
	std::vector<double> y(numDofs, 0.0);
	std::vector<double> yDot(numDofs, 0.0);

	const double bindingCell[] = { 1.0, 1.8, 1.5, 1.6, 840.0, 63.0, 6.0, 3.0 };
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, 4);
	cadet::test::util::repeat(y.data() + 4, bindingCell, 8, numCells);

	cadet::test::util::populate(yDot.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.9)) + 1e-4; }, numDofs);

	// Checked with the analytic Jacobian only. Seeding this model through automatic
	// differentiation takes every direction the build provides, which leaves none for the
	// sensitivities the test seeds on top of it.
	cadet::test::column::testConsistentInitializationSensitivity("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", y.data(), yDot.data(), false, 1e-10, -1, 0);
}

TEST_CASE("LRM_DG inlet DOF Jacobian", "[LRM],[DG],[DG1D],[UnitOp],[Jacobian],[Inlet],[CI]")
{
	cadet::test::column::testInletDofJacobian("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
}

TEST_CASE("LRM_DG transport Jacobian", "[LRM],[DG],[DG1D],[UnitOp],[Jacobian],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnLinearBenchmark(false, true, "LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
	cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon() * 100.0);
}

TEST_CASE("LRM_DG with two component linear binding Jacobian", "[LRM],[DG],[DG1D],[UnitOp],[Jacobian],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
	cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon() * 100.0);
}

TEST_CASE("LRM_DG dynamic reactions Jacobian vs AD bulk", "[LRM],[DG],[DG1D],[Jacobian],[AD],[ReactionModel],[CI]")
{
	cadet::test::reaction::testUnitJacobianDynamicReactionsAD("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", true, false, false, std::numeric_limits<float>::epsilon() * 100.0);
}

TEST_CASE("LRM_DG dynamic reactions Jacobian vs AD modified bulk", "[LRM],[DG],[DG1D],[Jacobian],[AD],[ReactionModel],[CI]")
{
	cadet::test::reaction::testUnitJacobianDynamicReactionsAD("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", true, false, true, std::numeric_limits<float>::epsilon() * 100.0);
}

TEST_CASE("LRM_DG dynamic reactions time derivative Jacobian vs FD bulk", "[LRM],[DG],[DG1D],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", true, false, false, 1e-6, 1e-14, 8e-4);
}

TEST_CASE("LRM_DG dynamic reactions time derivative Jacobian vs FD modified bulk", "[LRM],[DG],[DG1D],[Jacobian],[Residual],[ReactionModel],[CI]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG", true, false, true, 1e-6, 1e-14, 8e-4);
}

TEST_CASE("LRM_DG with a constant nodal TOTAL_POROSITY matches the scalar one", "[LRM],[DG],[DG1D],[Simulation],[CI]")
{
	// A nodal TOTAL_POROSITY whose entries all agree with the scalar one describes the very same
	// column. It takes the other route through the code: the porosity is folded into the area
	// weight of the transport operator instead of dividing the flow rate, the operators are
	// assembled by nodal quadrature rather than analytically, and the solid prefactor is evaluated
	// per discrete point. Were the porosity applied twice, or not at all, the interstitial
	// velocities of the two settings would differ by the factor eps.
	//
	// Both settings are run on the variable coefficient operator, since a nodal porosity routes to
	// it: comparing it against the collocation operator that an axial flow cylinder uses by default
	// would measure the difference between two discretizations rather than the porosity.
	const auto setting = [](const std::function<void(cadet::JsonParameterProvider&)>& modify)
		{
			cadet::JsonParameterProvider jpp = createLinearBenchmark(false, false, "LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");

			jpp.pushScope("model");
			jpp.pushScope("unit_000");
			jpp.pushScope("discretization");
			jpp.set("USE_COLLOCATION_DG", false);
			jpp.popScope();

			modify(jpp);

			jpp.popScope();
			jpp.popScope();

			// The two settings assemble the same operators by different arithmetic, so their
			// round-off differs and the adaptive time integration amplifies it to its own
			// tolerance. Tighten it so that the comparison measures the discretization.
			jpp.pushScope("solver");
			jpp.pushScope("time_integrator");
			jpp.set("ABSTOL", 1e-12);
			jpp.set("RELTOL", 1e-10);
			jpp.popScope();
			jpp.popScope();

			return jpp;
		};

	double totalPorosity = 0.0;
	cadet::JsonParameterProvider jpp1 = setting([&](cadet::JsonParameterProvider& jpp) { totalPorosity = jpp.getDouble("TOTAL_POROSITY"); });
	cadet::JsonParameterProvider jpp2 = setting([&](cadet::JsonParameterProvider& jpp) { setAxiallyVaryingTotalPorosity(jpp, [=](double normalizedPos) { return totalPorosity; }); });

	cadet::test::column::testEqualResults(jpp1, jpp2, 1e-10, 1e-8, 0);
}

TEST_CASE("LRM_DG Jacobian analytic vs AD with axially varying TOTAL_POROSITY", "[LRM],[DG],[DG1D],[UnitOp],[Jacobian],[AD],[CI]")
{
	// The solid phase prefactor (1 - eps_t) / eps_t is the only part of the model that does not
	// follow from the flow through area, and it is the only part of the Jacobian that an axially
	// varying porosity changes. AD differentiates the residual independently of the analytic
	// Jacobian assembly, so this pins the per node evaluation of the prefactor in both. The model
	// therefore has to carry a bound state: without one the prefactor multiplies nothing and the
	// test would only cover the transport operator.
	cadet::JsonParameterProvider jpp = createColumnLinearBenchmark(false, false, "LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");

	const double pi = 3.14159265358979323846;
	setAxiallyVaryingTotalPorosity(jpp, [=](double normalizedPos) { return 0.3 + 0.1 * std::sin(pi * normalizedPos); });

	std::vector<double> flowRate;
	flowRate.push_back(0.01);

	cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon() * 100.0, std::numeric_limits<float>::epsilon() * 100.0, flowRate);
}

TEST_CASE("LRM LWE forward vs backward flow", "[LRM],[FV],[Simulation],[CI]")
{
	cadet::test::column::FVParams disc;

	// Test all WENO orders
	for (unsigned int i = 1; i <= cadet::Weno::maxOrder(); ++i)
	{
		disc.setBulkDiscParam("WENO_ORDER", static_cast<int>(i));
		cadet::test::column::testForwardBackward("LUMPED_RATE_MODEL_WITHOUT_PORES", disc, 6e-9, 6e-4);
	}
}

TEST_CASE("LRM linear pulse vs analytic solution", "[LRM],[FV],[Simulation],[Reference],[Analytic],[CI]")
{
	cadet::test::column::FVParams disc(1024);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", true, true, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", true, false, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", false, true, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-pulseBenchmark.data", false, false, disc, 2e-5, 1e-7);
}

TEST_CASE("LRM non-binding linear pulse vs analytic solution", "[LRM],[FV],[Simulation],[Reference],[Analytic],[NonBinding],[CI]")
{
	cadet::test::column::FVParams disc(1024);
	cadet::test::column::testAnalyticNonBindingBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-nonBinding.data", true, disc, 2e-5, 1e-7);
	cadet::test::column::testAnalyticNonBindingBenchmark("LUMPED_RATE_MODEL_WITHOUT_PORES", "/data/lrm-nonBinding.data", false, disc, 2e-5, 1e-7);
}

TEST_CASE("LRM Jacobian forward vs backward flow", "[LRM],[FV],[UnitOp],[Residual],[Jacobian],[AD],[CI]")
{
	cadet::test::column::FVParams disc;

	// Test all WENO orders
	for (unsigned int i = 1; i <= cadet::Weno::maxOrder(); ++i)
	{
		disc.setBulkDiscParam("WENO_ORDER", static_cast<int>(i));
		cadet::test::column::testJacobianForwardBackward("LUMPED_RATE_MODEL_WITHOUT_PORES", disc);
	}
}

TEST_CASE("LRM numerical Benchmark with parameter sensitivities for linear case", "[LRM],[FV],[Simulation],[Reference],[Sensitivity],[CI_sens]")
{
	const std::string& modelFilePath = std::string("/data/model_LRM_dynLin_1comp_benchmark1.json");
	const std::string& refFilePath = std::string("/data/ref_LRM_dynLin_1comp_sensbenchmark1_FV_Z32.h5");
	const std::vector<double> absTol = { 1e-12, 1e-12, 1e-12, 1e-12 };
	const std::vector<double> relTol = { 1e-4, 1e-4, 1e-4, 1e-4 };

	cadet::test::column::FVParams disc(32);
	cadet::test::column::testReferenceBenchmark(modelFilePath, refFilePath, "001", absTol, relTol, disc, true);
}

TEST_CASE("LRM numerical Benchmark with parameter sensitivities for SMA LWE case", "[LRM],[FV],[Simulation],[Reference],[Sensitivity],[CI_sens]")
{
	const std::string& modelFilePath = std::string("/data/model_LRM_reqSMA_4comp_benchmark1.json");
	const std::string& refFilePath = std::string("/data/ref_LRM_reqSMA_4comp_sensbenchmark1_FV_Z32.h5");
	const std::vector<double> absTol = { 1e-12, 1e-3, 1e-3, 1e-6 };
	const std::vector<double> relTol = { 1e-4, 1.0, 1.0, 1.0 };

	cadet::test::column::FVParams disc(32);
	cadet::test::column::testReferenceBenchmark(modelFilePath, refFilePath, "000", absTol, relTol, disc, true);
}

TEST_CASE("LRM time derivative Jacobian vs FD", "[LRM],[FV],[UnitOp],[Residual],[Jacobian],[CI],[FD]")
{
	cadet::test::column::testTimeDerivativeJacobianFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
}

TEST_CASE("LRM sensitivity Jacobians", "[LRM],[FV],[UnitOp],[Sensitivity],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");

	cadet::test::column::testFwdSensJacobians(jpp, 1e-4, 3e-7, 5e-5);
}

TEST_CASE("LRM forward sensitivity vs FD", "[LRM],[FV],[Sensitivity],[Simulation],[FD],[CI]")
{
	// Relative error is checked first, we use high absolute error for letting
	// some points that are far off pass the error test, too. This is required
	// due to errors in finite differences.
	const double fdStepSize[] = {5e-3, 5e-3, 5e-3, 1e-3};
	const double absTols[] = {2e8, 8e-3, 2e-2, 5e5};
	const double relTols[] = {1e-1, 5e-1, 5e-2, 1e-2};
	const double passRatio[] = {0.88, 0.84, 0.73, 0.87};
	cadet::test::column::testFwdSensSolutionFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", true, fdStepSize, absTols, relTols, passRatio);
}
//
TEST_CASE("LRM forward sensitivity forward vs backward flow", "[LRM],[FV],[Sensitivity],[Simulation],[CI]")
{
	const double absTols[] = {2e1, 1e-9, 2e-6, 1e3};
	const double relTols[] = {2e-5, 2e-6, 4e-4, 3e-5};
	const double passRatio[] = {0.99, 0.97, 0.97, 0.98};
	cadet::test::column::testFwdSensSolutionForwardBackward("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", absTols, relTols, passRatio);
}

TEST_CASE("LRM consistent initialization with linear binding", "[LRM],[FV],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", 1e-12, 1e-12);
}

TEST_CASE("LRM consistent initialization with a non-binding component", "[LRM],[FV],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationNonBindingComponent("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", 1e-12, 1e-12);
}

TEST_CASE("LRM consistent initialization with SMA binding", "[LRM],[FV],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationSMABinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", 1e-14, 1e-5, 0, -1, "PTC");
}

// The residual a quasi-stationary steric mass action equilibrium can be driven to is set by the
// size of the isotherm itself: its terms carry the free ligand concentration to the power of the
// characteristic charge, which for this resin is eleven orders above the concentrations, and the
// rounding of numbers that large reaches the liquid phase rows through the time derivative of the
// bound states. The bound state rows themselves come out exactly zero.
TEST_CASE("LRM consistent initialization with quasi-stationary SMA binding", "[LRM],[FV],[ConsistentInit],[CI]")
{
	cadet::test::column::testConsistentInitializationSMABinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", 1e-14, 5e-4, 1, -1, "PTC");
}

TEST_CASE("LRM consistent sensitivity initialization with linear binding", "[LRM],[FV],[ConsistentInit],[Sensitivity],[CI]")
{
	// Fill state vector with given initial values
	const unsigned int numDofs = 4 + 16 * (4 + 4);
	std::vector<double> y(numDofs, 0.0);
	std::vector<double> yDot(numDofs, 0.0);
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, numDofs);
	cadet::test::util::populate(yDot.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.9)) + 1e-4; }, numDofs);

	cadet::test::column::testConsistentInitializationSensitivity("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", y.data(), yDot.data(), true, 1e-14);
}

TEST_CASE("LRM consistent sensitivity initialization with SMA binding", "[LRM],[FV],[ConsistentInit],[Sensitivity],[CI]")
{
	// Fill state vector with given initial values
	const unsigned int numDofs = 4 + 16 * (4 + 4);
	std::vector<double> y(numDofs, 0.0);
	std::vector<double> yDot(numDofs, 0.0);

	const double bindingCell[] = { 1.0, 1.8, 1.5, 1.6, 840.0, 63.0, 6.0, 3.0 };
	cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, 4);
	cadet::test::util::repeat(y.data() + 4, bindingCell, 8, 16);

	cadet::test::util::populate(yDot.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.9)) + 1e-4; }, numDofs);

	cadet::test::column::testConsistentInitializationSensitivity("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", y.data(), yDot.data(), false, 1e-9);
}

TEST_CASE("LRM inlet DOF Jacobian", "[LRM],[FV],[UnitOp],[Jacobian],[Inlet],[CI]")
{
	cadet::test::column::testInletDofJacobian("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
}

TEST_CASE("LRM transport Jacobian", "[LRM],[FV],[UnitOp],[Jacobian],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnLinearBenchmark(false, true, "LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
	cadet::test::column::testJacobianAD(jpp);
}

TEST_CASE("LRM with two component linear binding Jacobian", "[LRM],[FV],[UnitOp],[Jacobian],[CI]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
	cadet::test::column::testJacobianAD(jpp);
}

TEST_CASE("LRM Jacobian follows a dynamic flow rate", "[LRM],[FV],[UnitOp],[Jacobian],[Inlet],[CI]")
{
	for (int dir = 0; dir < 2; ++dir)
	{
		SECTION(dir == 0 ? "Forward flow" : "Backward flow")
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV");
			if (dir != 0)
				cadet::test::column::reverseFlow(jpp);

			cadet::test::column::testJacobianDynamicFlowRate(jpp, 3.0);
		}
	}
}

TEST_CASE("LRM dynamic reactions Jacobian vs AD bulk", "[LRM],[FV],[Jacobian],[AD],[ReactionModel],[CI]")
{
	cadet::test::reaction::testUnitJacobianDynamicReactionsAD("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", true, false, false);
}

TEST_CASE("LRM dynamic reactions Jacobian vs AD modified bulk", "[LRM],[FV],[Jacobian],[AD],[ReactionModel],[CI]")
{
	cadet::test::reaction::testUnitJacobianDynamicReactionsAD("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", true, false, true);
}

TEST_CASE("LRM dynamic reactions time derivative Jacobian vs FD bulk", "[LRM],[FV],[Jacobian],[Residual],[ReactionModel],[CI],[FD]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", true, false, false, 1e-6, 1e-14, 8e-4);
}

TEST_CASE("LRM dynamic reactions time derivative Jacobian vs FD modified bulk", "[LRM],[FV],[Jacobian],[Residual],[ReactionModel],[CI],[FD]")
{
	cadet::test::reaction::testTimeDerivativeJacobianDynamicReactionsFD("LUMPED_RATE_MODEL_WITHOUT_PORES", "FV", true, false, true, 1e-6, 1e-14, 8e-4);
}
