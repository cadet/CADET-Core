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

#include <catch.hpp>
#include "cadet/cadet.hpp"

#include "Approx.hpp"

#define CADET_LOGGING_DISABLE
#include "Logging.hpp"

#include "ColumnTests.hpp"
#include "cadet/Exceptions.hpp"
#include "JsonTestModels.hpp"
#include "ModelBuilderImpl.hpp"
#include "ParallelSupport.hpp"
#include "ReactionModelFactory.hpp"
#include "SimHelper.hpp"
#include "SimulationTypes.hpp"
#include "UnitOperationTests.hpp"
#include "Utils.hpp"
#include "common/Driver.hpp"
#include "linalg/Norms.hpp"
#include "JacobianHelper.hpp"
#include "model/StirredTankModel.hpp"
#include "model/UnitOperation.hpp"
#include "model/reaction/ConservedMoieties.hpp"

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

cadet::model::StirredTankModel* createAndConfigureCSTR(cadet::IModelBuilder& mb, cadet::JsonParameterProvider& jpp);
void checkJacobianAD(double flowRateIn, double flowRateOut, double flowRateFilter, std::function<void(cadet::JsonParameterProvider&, unsigned int)> modelRefiner);

namespace cadet
{
namespace test
{
namespace reaction
{
	Eigen::MatrixXd conservedMoietiesFromMassActionLaw(unsigned int nComp, const char* config)
	{
		std::vector<unsigned int> nBound(nComp, 0);
		std::vector<unsigned int> boundOffset(nComp, 0);

		cadet::JsonParameterProvider jpp(config);
		cadet::ReactionModelFactory rmf;
		std::unique_ptr<cadet::model::IDynamicReactionModel> model(rmf.createDynamic("MASS_ACTION_LAW"));
		REQUIRE(model);
		REQUIRE(model->configureModelDiscretization(jpp, nComp, nBound.data(), boundOffset.data()));
		REQUIRE(model->configure(jpp, 0, 0));

		const unsigned int nReactions = model->numReactions();
		Eigen::MatrixXd stoichiometry(nComp, nReactions);
		std::vector<bool> eqReactionFlags(nReactions);

		for (unsigned int r = 0; r < nReactions; ++r)
		{
			eqReactionFlags[r] = model->isInEquilibrium(r);
			for (unsigned int c = 0; c < nComp; ++c)
				stoichiometry(c, r) = model->getStoichiometry(c, r);
		}

		cadet::model::ConservedMoieties cm;
		REQUIRE(cm.configure(nComp, eqReactionFlags, stoichiometry, 1e-14));

		return cm.conservedMoietyMatrix();
	}

	void checkNullSpace(const Eigen::MatrixXd& left, const Eigen::MatrixXd& right)
	{
		const double nullspaceTol = 1e-12;
		const Eigen::MatrixXd product = left * right;

		for (Eigen::Index r = 0; r < product.rows(); ++r)
		{
			for (Eigen::Index c = 0; c < product.cols(); ++c)
				CHECK(std::abs(product(r, c)) <= nullspaceTol);
		}
	}
} // namespace reaction
} // namespace test
} // namespace cadet

namespace
{
	// Adds a rapid-equilibrium A <-> B reaction with equilibrium constant two to the liquid phase of
	// the scope the provider currently points at.
	void addRapidEquilibriumLiquidReaction(cadet::JsonParameterProvider& jpp, bool kinetic = false, double kFwd = 2.0, double kBwd = 1.0)
	{
		jpp.set("NREAC_LIQUID", 1);
		jpp.addScope("liquid_reaction_000");
		jpp.pushScope("liquid_reaction_000");
		jpp.set("TYPE", "MASS_ACTION_LAW");
		jpp.set("MAL_KFWD", std::vector<double>{kFwd});
		jpp.set("MAL_KBWD", std::vector<double>{kBwd});
		jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
		jpp.set("IS_KINETIC", std::vector<int>{kinetic ? 1 : 0});
		jpp.popScope();
	}

	// A fully finite volume model defaults to the arrow head optimization, which routes it to the
	// dedicated unit operation classes instead of ColumnModel1D. The transformation only lives in the
	// latter, so the finite volume sections of these tests have to turn the optimization off.
	void useColumnModel1DForFV(cadet::JsonParameterProvider& jpp, const std::string& spatialMethod)
	{
		if (spatialMethod != "FV")
			return;

		jpp.pushScope("discretization");
		jpp.set("FV_ARROW_HEAD_OPTIMIZATION", false);
		jpp.popScope();
	}
}

TEST_CASE("MassActionLaw conserved moieties nullspace", "[MassActionLaw],[ReactionModel],[ConservedMoieties],[CI]")
{
	SECTION("A <-> B")
	{
		const Eigen::MatrixXd L = cadet::test::reaction::conservedMoietiesFromMassActionLaw(2,
			R"json({
				"MAL_KFWD": [1.0],
				"MAL_KBWD": [2.0],
				"MAL_STOICHIOMETRY": [-1.0,
				                       1.0],
				"IS_KINETIC": [0]
			})json");

		Eigen::MatrixXd S(2, 1);
		S << -1.0, 1.0;

		REQUIRE(L.rows() == 1);
		REQUIRE(L.cols() == 2);
		cadet::test::reaction::checkNullSpace(L, S);
	}

	SECTION("A + B <-> C")
	{
		const Eigen::MatrixXd L = cadet::test::reaction::conservedMoietiesFromMassActionLaw(3,
			R"json({
				"MAL_KFWD": [1.0],
				"MAL_KBWD": [2.0],
				"MAL_STOICHIOMETRY": [-1.0,
				                      -1.0,
				                       1.0],
				"IS_KINETIC": [0]
			})json");

		Eigen::MatrixXd S(3, 1);
		S << -1.0, -1.0, 1.0;

		REQUIRE(L.rows() == 2);
		REQUIRE(L.cols() == 3);
		cadet::test::reaction::checkNullSpace(L, S);
		
	}
	SECTION("A + B <-> C (eq) and A <-> B (kin)")
	{
		const Eigen::MatrixXd L = cadet::test::reaction::conservedMoietiesFromMassActionLaw(3,
			R"json({
				"MAL_KFWD": [1.0,1.0],
				"MAL_KBWD": [2.0,2.0],
				"MAL_STOICHIOMETRY": [-1.0,-1.0,
				                      -1.0, 1.0,
				                       1.0, 0.0],
				"IS_KINETIC": [0,1]
			})json");

		Eigen::MatrixXd S(3, 1);
		S << -1.0, -1.0, 1.0;

		REQUIRE(L.rows() == 2);
		REQUIRE(L.cols() == 3);
		cadet::test::reaction::checkNullSpace(L, S);

	}

	SECTION("No equilibrium MAL reaction")
	{
		const Eigen::MatrixXd L = cadet::test::reaction::conservedMoietiesFromMassActionLaw(3,
			R"json({
				"MAL_KFWD": [1.0],
				"MAL_KBWD": [2.0],
				"MAL_STOICHIOMETRY": [-1.0,
				                      -1.0,
				                       1.0],
				"IS_KINETIC": [1]
			})json");

 		Eigen::MatrixXd expected;
		expected = Eigen::MatrixXd::Identity(3, 3);
		
		const double tol = 1e-12;

		REQUIRE(L.rows() == expected.rows());
		REQUIRE(L.cols() == expected.cols());

		for (Eigen::Index r = 0; r < L.rows(); ++r)
		{
			for (Eigen::Index c = 0; c < L.cols(); ++c)
				CHECK(std::abs(L(r, c) - expected(r, c)) <= tol);
		}
	}
}

TEST_CASE("Conserved moiety transformations", "[ReactionModel],[ConservedMoieties],[CI]")
{
	constexpr double tol = 1e-12;

	Eigen::MatrixXd stoichiometry(3, 1);
	stoichiometry << -1.0, -1.0, 1.0;
	const std::vector<bool> equilibriumReactionFlags{true};

	cadet::model::ConservedMoieties cm;
	REQUIRE(cm.configure(3, equilibriumReactionFlags, stoichiometry, 1e-14));
	REQUIRE(cm.numMoieties() == 2);
	REQUIRE(cm.numEquilibriumReactions() == 1);

	const double source[] = {1.0, 2.0, 4.0};
	double expected[2] = {0.0, 0.0};
	const Eigen::MatrixXd& L = cm.conservedMoietyMatrix();
	for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
	{
		for (unsigned int state = 0; state < 3; ++state)
			expected[moiety] += L(moiety, state) * source[state];
	}

	SECTION("Vector")
	{
		double result[2];
		cm.applyToVector(result, source, 3);
		CHECK(std::abs(result[0] - expected[0]) <= tol);
		CHECK(std::abs(result[1] - expected[1]) <= tol);

	}

	SECTION("Derivative vector")
	{
		double result[3];
		cm.applyToDerivativeVector(result, source, 3);
		CHECK(std::abs(result[0] - expected[0]) <= tol);
		CHECK(std::abs(result[1] - expected[1]) <= tol);
		CHECK(result[2] == 0.0);
	}

	SECTION("Sparse matrix and pattern")
	{
		std::vector<Eigen::Triplet<double>> entries;
		entries.emplace_back(0, 0, 9.0);
		entries.emplace_back(1, 0, 1.0);
		entries.emplace_back(1, 3, 2.0);
		entries.emplace_back(2, 1, 3.0);
		entries.emplace_back(3, 2, 4.0);
		const Eigen::MatrixXd original = (Eigen::MatrixXd(3, 4) <<
			1.0, 0.0, 0.0, 2.0,
			0.0, 3.0, 0.0, 0.0,
			0.0, 0.0, 4.0, 0.0).finished();

		cm.addPatternToBlocks(entries, 3, 1, 1, 3, 0, 4);
		Eigen::SparseMatrix<double, Eigen::RowMajor> matrix(5, 4);
		matrix.setFromTriplets(entries.begin(), entries.end());

		const std::size_t bufferSize = cm.matrixBufferSize(matrix, 3, 1, 0, matrix.cols());
		std::vector<Eigen::Triplet<double>> buffer(bufferSize);
		CHECK(bufferSize > 0);
		cm.applyToMatrix(matrix, 3, 1, 0, matrix.cols(), buffer.data(), buffer.size());

		for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
		{
			for (unsigned int column = 0; column < 4; ++column)
			{
				double transformed = 0.0;
				for (unsigned int state = 0; state < 3; ++state)
					transformed += L(moiety, state) * original(state, column);
				CHECK(std::abs(matrix.coeff(1 + moiety, column) - transformed) <= tol);
			}
		}
		CHECK(matrix.coeff(0, 0) == 9.0);
	}

	SECTION("Repeated sparse pattern")
	{
		std::vector<Eigen::Triplet<double>> entries;
		entries.emplace_back(1, 0, 1.0);
		entries.emplace_back(5, 3, 2.0);
		cm.addPatternToBlocks(entries, 3, 1, 2, 4, 0, 4);

		for (unsigned int moiety = 0; moiety < cm.numMoieties(); ++moiety)
		{
			bool firstBlockEntryFound = false;
			bool secondBlockEntryFound = false;
			for (const auto& entry : entries)
			{
				firstBlockEntryFound = firstBlockEntryFound || ((entry.row() == 1 + moiety) && (entry.col() == 0));
				secondBlockEntryFound = secondBlockEntryFound || ((entry.row() == 5 + moiety) && (entry.col() == 3));
			}
			CHECK(firstBlockEntryFound);
			CHECK(secondBlockEntryFound);
		}
	}
}

TEST_CASE("CSTR liquid equilibrium MAL consistent initialization", "[CSTR],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (int adMode = 0; adMode < 2; ++adMode)
	{
		const bool adEnabled = (adMode > 0);
		SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
		{
			cadet::JsonParameterProvider jpp = createCSTR(2);
	
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{false ? 1 : 0});
			jpp.popScope();

			cadet::model::StirredTankModel* const cstr = createAndConfigureCSTR(*mb, jpp);
			cstr->setFlowRates(0.0, 0.0);
			
			std::vector<double> y(cstr->numDofs(), 0.0);
			y[2] = 2.7;
			y[3] = 0.3;
			y[4] = 1.0;

			cadet::test::unitoperation::testConsistentInitialization(cstr, adEnabled, y.data(), 1e-14, 1e-12);

			CHECK(y[2] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
			CHECK(y[3] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
			CHECK((y[2] + y[3]) == cadet::test::makeApprox(3.0, 1e-12, 1e-12));

			mb->destroyUnitOperation(cstr);
		}
	}

	destroyModelBuilder(mb);
}

TEST_CASE("CSTR liquid equilibrium MAL Jacobian vs AD", "[CSTR],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[CI],[ConservedMoieties]")
{
	checkJacobianAD(1.0, 1.0, 0.0, [](cadet::JsonParameterProvider& jpp, unsigned int nComp) {
		
		jpp.set("NREAC_LIQUID", 1);
		jpp.addScope("liquid_reaction_000");
		jpp.pushScope("liquid_reaction_000");
		jpp.set("TYPE", "MASS_ACTION_LAW");
		jpp.set("MAL_KFWD", std::vector<double>{2.0});
		jpp.set("MAL_KBWD", std::vector<double>{1.0});
		jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
		jpp.set("IS_KINETIC", std::vector<int>{false ? 1 : 0});
		jpp.popScope();

	});
}

TEST_CASE("CSTR kinetic and equilibrium MAL share liquid equilibrium", "[CSTR],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	cadet::JsonParameterProvider eqJpp = createCSTR(2);
	
	eqJpp.set("NREAC_LIQUID", 1);
	eqJpp.addScope("liquid_reaction_000");
	eqJpp.pushScope("liquid_reaction_000");
	eqJpp.set("TYPE", "MASS_ACTION_LAW");
	eqJpp.set("MAL_KFWD", std::vector<double>{2.0});
	eqJpp.set("MAL_KBWD", std::vector<double>{1.0});
	eqJpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	eqJpp.set("IS_KINETIC", std::vector<int>{false ? 1 : 0});
	eqJpp.popScope();

	cadet::model::StirredTankModel* const eqCstr = createAndConfigureCSTR(*mb, eqJpp);
	eqCstr->setFlowRates(0.0, 0.0);
	
	std::vector<double> yEq(eqCstr->numDofs(), 0.0);
	yEq[2] = 2.7;
	yEq[3] = 0.3;
	yEq[4] = 1.0;
	cadet::test::unitoperation::testConsistentInitialization(eqCstr, false, yEq.data(), 1e-14, 1e-12);
	
	cadet::JsonParameterProvider kinjpp = createCSTR(2);
	
	kinjpp.set("NREAC_LIQUID", 1);
	kinjpp.addScope("liquid_reaction_000");
	kinjpp.pushScope("liquid_reaction_000");
	kinjpp.set("TYPE", "MASS_ACTION_LAW");
	kinjpp.set("MAL_KFWD", std::vector<double>{2.0});
	kinjpp.set("MAL_KBWD", std::vector<double>{1.0});
	kinjpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	kinjpp.set("IS_KINETIC", std::vector<int>{true ? 1 : 0});
	kinjpp.popScope();

	cadet::model::StirredTankModel* const kinCstr = createAndConfigureCSTR(*mb, kinjpp);
	kinCstr->setFlowRates(0.0, 0.0);

	// Use the equilibrium model's consistently initialized state
	std::vector<double> yKin = yEq;
	yKin[2] = 1.0;
	yKin[3] = 2.0;
	
	std::vector<double> res(kinCstr->numDofs(), 0.0);
	cadet::util::ThreadLocalStorage tls;
	tls.resize(kinCstr->threadLocalMemorySize());

	kinCstr->notifyDiscontinuousSectionTransition(0.0, 0u, {yKin.data(), nullptr}, cadet::AdJacobianParams{nullptr, nullptr, 0u});
	kinCstr->residual(cadet::SimulationTime{0.0, 0u}, cadet::ConstSimulationState{yKin.data(), nullptr}, res.data(), tls);

	CHECK(yKin[2] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
	CHECK(yKin[3] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
	
	for (double val : res)
		CHECK(std::abs(val) <= 1e-12);
	
	mb->destroyUnitOperation(eqCstr);
	mb->destroyUnitOperation(kinCstr);
	destroyModelBuilder(mb);
}

TEST_CASE("1D column liquid equilibrium MAL consistent initialization", "[Column_1D],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (int adMode = 0; adMode < 2; ++adMode)
	{
		const bool adEnabled = (adMode > 0);
		SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
		{
			const bool kinetic = false;
			const bool withParticles = false;
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", "DG");
			if (!withParticles)
			{
				// Keep the initialization tests focused on the liquid bulk phase. A column
				// without particles holds nothing but bulk liquid, so both porosities are one.
				jpp.set("NPARTYPE", 0);
				jpp.set("COL_POROSITY", 1.0);
				jpp.set("TOTAL_POROSITY", 1.0);
				jpp.remove("particle_type_000");
			}
			jpp.set("INIT_C", std::vector<double>{2.7, 0.3});

			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{kinetic ? 1 : 0});
			jpp.popScope();

			cadet::IUnitOperation* const unit =cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);

			std::vector<double> y(unit->numDofs(), 0.0);
			y[0] = 1.0;
			y[1] = 2.0;
			// set column bulk state
			const unsigned int nComp = unit->numComponents();
			const unsigned int bulkOffset = nComp * unit->numInletPorts();
			const unsigned int inletDofs = unit->numComponents() * unit->numInletPorts();
			const unsigned columnBulkPoints =  (unit->numDofs() - inletDofs) / nComp;
			
			for (unsigned int point = 0; point < columnBulkPoints; ++point)
			{
				y[bulkOffset + point * nComp] = 2.7;
				y[bulkOffset + point * nComp + 1] = 0.3;
			}

			cadet::test::unitoperation::testConsistentInitialization(
				unit, adEnabled, y.data(), 1e-14, 1e-11);
			
			for (unsigned int point = 0; point < columnBulkPoints; ++point)
			{
				const double* const c = y.data() + bulkOffset + point * nComp;
				CHECK(c[0] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
				CHECK(c[1] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
				CHECK((c[0] + c[1]) == cadet::test::makeApprox(3.0, 1e-12, 1e-12));
			}

			mb->destroyUnitOperation(unit);
		}
	}

	destroyModelBuilder(mb);
}

TEST_CASE("LRM DG liquid equilibrium MAL consistent initialization", "[LRM],[DG],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (int adMode = 0; adMode < 2; ++adMode)
	{
		const bool adEnabled = adMode > 0;
		SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
			jpp.set("INIT_C", std::vector<double>{2.7, 0.3});
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{0});
			jpp.popScope();

			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			std::vector<double> y(unit->numDofs(), 0.0);
			y[0] = 1.0;
			y[1] = 2.0;
			const unsigned int nComp = unit->numComponents();
			const unsigned int pointStride = 2 * nComp;
			const unsigned int nPoints = (unit->numDofs() - nComp) / pointStride;
			for (unsigned int point = 0; point < nPoints; ++point)
			{
				y[nComp + point * pointStride] = 2.7;
				y[nComp + point * pointStride + 1] = 0.3;
			}

			cadet::test::unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), 1e-14, 1e-11);
			for (unsigned int point = 0; point < nPoints; ++point)
			{
				const double* const c = y.data() + nComp + point * pointStride;
				CHECK(c[0] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
				CHECK(c[1] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
				CHECK((c[0] + c[1]) == cadet::test::makeApprox(3.0, 1e-12, 1e-12));
			}

			mb->destroyUnitOperation(unit);
		}
	}

	destroyModelBuilder(mb);
}

TEST_CASE("LRM DG kinetic and equilibrium MAL share liquid equilibrium", "[LRM],[DG],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
	jpp.set("INIT_C", std::vector<double>{2.7, 0.3});
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();

	cadet::IUnitOperation* const eqUnit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
	const unsigned int nComp = eqUnit->numComponents();
	const unsigned int inletDofs = nComp * eqUnit->numInletPorts();
	const unsigned int pointStride = 2 * nComp;
	REQUIRE((eqUnit->numDofs() - inletDofs) % pointStride == 0);
	const unsigned int nPoints = (eqUnit->numDofs() - inletDofs) / pointStride;
	std::vector<double> yEq(eqUnit->numDofs(), 0.0);
	yEq[0] = 1.0;
	yEq[1] = 2.0;
	for (unsigned int point = 0; point < nPoints; ++point)
	{
		const unsigned int offset = inletDofs + point * pointStride;
		yEq[offset] = 2.7;
		yEq[offset + 1] = 0.3;
		yEq[offset + nComp] = 12.3 / 45.0;
		yEq[offset + nComp + 1] = 2.0 * 35.5 / 20.0;
	}
	cadet::test::unitoperation::testConsistentInitialization(eqUnit, false, yEq.data(), 1e-14, 1e-11);

	jpp.pushScope("liquid_reaction_000");
	jpp.set("IS_KINETIC", std::vector<int>{1});
	jpp.popScope();
	cadet::IUnitOperation* const kinUnit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
	REQUIRE(kinUnit->numDofs() == eqUnit->numDofs());

	std::vector<double> yKin = yEq;
	std::vector<double> residual(kinUnit->numDofs(), 0.0);
	cadet::util::ThreadLocalStorage tls;
	tls.resize(kinUnit->threadLocalMemorySize());
	const cadet::AdJacobianParams noAdParams{nullptr, nullptr, 0u};
	kinUnit->notifyDiscontinuousSectionTransition(0.0, 0u, {yKin.data(), nullptr}, noAdParams);
	kinUnit->residual(cadet::SimulationTime{0.0, 0u}, cadet::ConstSimulationState{yKin.data(), nullptr}, residual.data(), tls);
	for (unsigned int point = 0; point < nPoints; ++point)
	{
		const double* const c = yKin.data() + inletDofs + point * pointStride;
		CHECK(c[0] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
		CHECK(c[1] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
	}
	for (unsigned int dof = inletDofs; dof < residual.size(); ++dof)
		CHECK(std::abs(residual[dof]) <= 1e-11);

	mb->destroyUnitOperation(eqUnit);
	mb->destroyUnitOperation(kinUnit);
	destroyModelBuilder(mb);
}

TEST_CASE("LRM DG liquid equilibrium MAL Jacobians", "[LRM],[DG],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[FD],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();

	SECTION("State Jacobian")
	{
		cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon() * 100.0);
	}
	SECTION("Time derivative Jacobian")
	{
		cadet::test::unitoperation::testTimeDerivativeJacobianFD(jpp, 1e-6, 0.0, std::numeric_limits<float>::epsilon() * 100.0);
	}
}

TEST_CASE("LRM DG liquid equilibrium MAL initial concentration sensitivity", "[LRM],[DG],[MassActionLaw],[ReactionModel],[Sensitivity],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
	jpp.set("INIT_C", std::vector<double>{2.7, 0.3});
	jpp.set("TOTAL_POROSITY", 0.75);
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();

	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);
	cadet::ad::setDirections(cadet::ad::getMaxDirections());
	cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
	REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0));
	REQUIRE(unit->numSensParams() == 1);

	const unsigned int nDofs = unit->numDofs();
	const unsigned int nComp = unit->numComponents();
	const unsigned int pointStride = 2 * nComp;
	const unsigned int nPoints = (nDofs - nComp) / pointStride;
	std::vector<double> y(nDofs, 0.0);
	std::vector<double> yDot(nDofs, 0.0);
	std::vector<cadet::active> adRes(nDofs);
	const cadet::AdJacobianParams adParams{adRes.data(), nullptr, 1u};
	unit->prepareADvectors(adParams);
	unit->readInitialCondition(jpp);
	unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});
	cadet::util::ThreadLocalStorage tls;
	tls.resize(unit->threadLocalMemorySize());
	const cadet::SimulationTime simTime{0.0, 0u};
	unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);
	unit->consistentInitialState(simTime, y.data(), adParams, 1e-14, tls);
	unit->residualWithJacobian(simTime, {y.data(), nullptr}, yDot.data(), adParams, tls);
	unit->consistentInitialTimeDerivative(simTime, y.data(), yDot.data(), tls);
	unit->residualSensFwdWithJacobian(simTime, {y.data(), yDot.data()}, adParams, tls);

	std::vector<double> sensY(nDofs, 0.0);
	std::vector<double> sensYdot(nDofs, 0.0);
	std::vector<double*> sensYPtr{sensY.data()};
	std::vector<double*> sensYdotPtr{sensYdot.data()};
	unit->initializeSensitivityStates(sensYPtr);
	unit->consistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls);
	for (unsigned int point = 0; point < nPoints; ++point)
	{
		const unsigned int pointOffset = nComp + point * pointStride;
		CHECK(sensY[pointOffset] == cadet::test::makeApprox(1.0 / 3.0, 1e-11, 1e-11));
		CHECK(sensY[pointOffset + 1] == cadet::test::makeApprox(2.0 / 3.0, 1e-11, 1e-11));
	}

	std::vector<double> sensRes(nDofs, 0.0);
	std::vector<const double*> sensYConst{sensY.data()};
	std::vector<const double*> sensYdotConst{sensYdot.data()};
	std::vector<double*> sensResPtr{sensRes.data()};
	std::vector<double> tmp1(nDofs, 0.0);
	std::vector<double> tmp2(nDofs, 0.0);
	std::vector<double> tmp3(nDofs, 0.0);
	unit->residualSensFwdAdOnly(simTime, {y.data(), yDot.data()}, adRes.data(), tls);
	unit->residualSensFwdCombine(simTime, {y.data(), yDot.data()}, sensYConst, sensYdotConst, sensResPtr, adRes.data(), tmp1.data(), tmp2.data(), tmp3.data());
	CHECK(cadet::linalg::linfNorm(sensRes.data() + nComp, nDofs - nComp) <= 1e-10);

	mb->destroyUnitOperation(unit);
	destroyModelBuilder(mb);
}

TEST_CASE("LRM DG liquid equilibrium MAL coupled binding initialization", "[LRM],[DG],[MassActionLaw],[ReactionModel],[Binding],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
	jpp.set("INIT_C", std::vector<double>{2.7, 0.3});
	jpp.set("TOTAL_POROSITY", 0.75);
	jpp.pushScope("particle_type_000");
	jpp.set("INIT_CS", std::vector<double>{0.4, 0.6});
	jpp.pushScope("adsorption");
	jpp.set("IS_KINETIC", 0);
	jpp.popScope();
	jpp.popScope();
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();

	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);
	cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
	std::vector<double> y(unit->numDofs(), 0.0);
	std::vector<double> yDot(unit->numDofs(), 0.0);
	unit->readInitialCondition(jpp);
	unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

	const unsigned int nComp = unit->numComponents();
	const unsigned int inletDofs = nComp * unit->numInletPorts();
	const unsigned int pointStride = 2 * nComp;
	REQUIRE((unit->numDofs() - inletDofs) % pointStride == 0);
	const unsigned int nPoints = (unit->numDofs() - inletDofs) / pointStride;
	const double invBeta = 1.0 / 0.75 - 1.0;
	const double initialConservedMass = 2.7 + 0.3 + invBeta * (0.4 + 0.6);
	cadet::test::unitoperation::testConsistentInitialization(unit, false, y.data(), 1e-14, 1e-10);
	for (unsigned int point = 0; point < nPoints; ++point)
	{
		double const* const c = y.data() + inletDofs + point * pointStride;
		double const* const q = c + nComp;
		CHECK(c[1] == cadet::test::makeApprox(2.0 * c[0], 1e-11, 1e-11));
		CHECK(q[0] == cadet::test::makeApprox((12.3 / 45.0) * c[0], 1e-11, 1e-11));
		CHECK(q[1] == cadet::test::makeApprox((35.5 / 20.0) * c[1], 1e-11, 1e-11));
		CHECK((c[0] + c[1] + invBeta * (q[0] + q[1])) == cadet::test::makeApprox(initialConservedMass, 1e-11, 1e-11));
	}

	REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("TOTAL_POROSITY", 0, cadet::CompIndep, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0));
	cadet::util::ThreadLocalStorage tls;
	tls.resize(unit->threadLocalMemorySize());
	const cadet::SimulationTime simTime{0.0, 0u};
	const cadet::AdJacobianParams adParams{nullptr, nullptr, 1u};
	unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);
	unit->residualWithJacobian(simTime, {y.data(), nullptr}, yDot.data(), adParams, tls);
	unit->consistentInitialTimeDerivative(simTime, y.data(), yDot.data(), tls);
	cadet::test::unitoperation::testConsistentInitializationSensitivity(unit, false, y.data(), yDot.data(), 1e-9);

	mb->destroyUnitOperation(unit);
	destroyModelBuilder(mb);
}

TEST_CASE("LRM DG liquid equilibrium MAL coupled binding sparse vs banded Jacobian", "[LRM],[DG],[MassActionLaw],[ReactionModel],[Binding],[ConsistentInit],[Jacobian],[CI],[ConservedMoieties]")
{
	// Runs the conserved moiety reformulation through the sparse and the banded solver.
	struct Result
	{
		std::vector<double> y;
		std::vector<double> yDot;
		std::vector<double> linSol;
	};

	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	const auto run = [&](bool banded) -> Result
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("LUMPED_RATE_MODEL_WITHOUT_PORES", "DG");
		jpp.set("INIT_C", std::vector<double>{2.7, 0.3});
		jpp.set("TOTAL_POROSITY", 0.75);
		jpp.pushScope("particle_type_000");
		jpp.set("INIT_CS", std::vector<double>{0.4, 0.6});
		jpp.pushScope("adsorption");
		jpp.set("IS_KINETIC", 0);
		jpp.popScope();
		jpp.popScope();
		jpp.set("NREAC_LIQUID", 1);
		jpp.addScope("liquid_reaction_000");
		jpp.pushScope("liquid_reaction_000");
		jpp.set("TYPE", "MASS_ACTION_LAW");
		jpp.set("MAL_KFWD", std::vector<double>{2.0});
		jpp.set("MAL_KBWD", std::vector<double>{1.0});
		jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
		jpp.set("IS_KINETIC", std::vector<int>{0});
		jpp.popScope();
		jpp.pushScope("discretization");
		jpp.set("LINEAR_SOLVER", banded ? "Band" : "SparseLU");
		jpp.popScope();

		cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
		const unsigned int nDofs = unit->numDofs();
		Result result{std::vector<double>(nDofs, 0.0), std::vector<double>(nDofs, 0.0), std::vector<double>(nDofs, 0.0)};
		unit->readInitialCondition(jpp);
		unit->applyInitialCondition(cadet::SimulationState{result.y.data(), result.yDot.data()});

		cadet::util::ThreadLocalStorage tls;
		tls.resize(unit->threadLocalMemorySize());
		const cadet::SimulationTime simTime{0.0, 0u};
		const cadet::AdJacobianParams adParams{nullptr, nullptr, 0u};
		unit->useAnalyticJacobian(true);
		unit->notifyDiscontinuousSectionTransition(0.0, 0u, {result.y.data(), result.yDot.data()}, adParams);

		// Consistent initialization: state, then time derivative with an up-to-date Jacobian
		unit->consistentInitialState(simTime, result.y.data(), adParams, 1e-14, tls);
		unit->residualWithJacobian(simTime, {result.y.data(), nullptr}, result.yDot.data(), adParams, tls);
		unit->consistentInitialTimeDerivative(simTime, result.y.data(), result.yDot.data(), tls);

		// Solve the BDF system (dF/dy + alpha * dF/dydot) x = rhs at the consistent state
		std::vector<double> res(nDofs, 0.0);
		unit->residualWithJacobian(simTime, {result.y.data(), result.yDot.data()}, res.data(), adParams, tls);
		for (unsigned int i = 0; i < nDofs; ++i)
			result.linSol[i] = 1.0 + 0.01 * static_cast<double>(i % 17);
		const std::vector<double> weight(nDofs, 1.0);
		REQUIRE(unit->linearSolve(0.0, 2.5, 1e-12, result.linSol.data(), weight.data(), {result.y.data(), result.yDot.data()}) == 0);

		mb->destroyUnitOperation(unit);
		return result;
	};

	const Result sparse = run(false);
	const Result banded = run(true);
	REQUIRE(sparse.y.size() == banded.y.size());

	for (std::size_t i = 0; i < sparse.y.size(); ++i)
	{
		CAPTURE(i);
		CHECK(banded.y[i] == cadet::test::makeApprox(sparse.y[i], 1e-12, 1e-12));
		CHECK(banded.yDot[i] == cadet::test::makeApprox(sparse.yDot[i], 1e-10, 1e-10));
		CHECK(banded.linSol[i] == cadet::test::makeApprox(sparse.linSol[i], 1e-10, 1e-10));
	}

	destroyModelBuilder(mb);
}

TEST_CASE("1D column particle liquid and binding equilibrium consistent initialization", "[Column_1D],[MassActionLaw],[ReactionModel],[ConsistentInit],[Binding],[Particle],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (int adMode = 0; adMode < 2; ++adMode)
	{
		const bool adEnabled = (adMode > 0);
		SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", "DG");
			jpp.pushScope("particle_type_000");
			jpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
			jpp.set("INIT_CS", std::vector<double>{0.4, 0.6});
			jpp.set("PORE_ACCESSIBILITY", std::vector<double>{0.5, 0.8});
			jpp.pushScope("adsorption");
			jpp.set("IS_KINETIC", 0);
			jpp.popScope();
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{0});
			jpp.popScope();
			jpp.popScope();

			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			std::vector<double> y(unit->numDofs(), 0.0);
			std::vector<double> yDot(unit->numDofs(), 0.0);
			unit->readInitialCondition(jpp);
			unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

			const unsigned int nComp = unit->numComponents();
			const unsigned int inletDofs = nComp * unit->numInletPorts();
			const unsigned int nBound = 2;
			const unsigned int strideParticle = nComp + nBound;
			const unsigned int dofsPerPoint = nComp + strideParticle;
			REQUIRE((unit->numDofs() - inletDofs) % dofsPerPoint == 0);
			const unsigned int nPoints = (unit->numDofs() - inletDofs) / dofsPerPoint;
			const unsigned int particleOffset = inletDofs + nPoints * nComp;
			const double invBetaP0 = 0.25 / (0.5 * 0.75);
			const double invBetaP1 = 0.25 / (0.8 * 0.75);
			const double initialConservedMass = 2.7 + 0.3 + invBetaP0 * 0.4 + invBetaP1 * 0.6;

			cadet::test::unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), 1e-14, 1e-10);

			for (unsigned int point = 0; point < nPoints; ++point)
			{
				double const* const cp = y.data() + particleOffset + point * strideParticle;
				double const* const q = cp + nComp;
				CHECK(cp[1] == cadet::test::makeApprox(2.0 * cp[0], 1e-11, 1e-11));
				CHECK(q[0] == cadet::test::makeApprox((12.3 / 45.0) * cp[0], 1e-11, 1e-11));
				CHECK(q[1] == cadet::test::makeApprox((35.5 / 20.0) * cp[1], 1e-11, 1e-11));
				CHECK((cp[0] + cp[1] + invBetaP0 * q[0] + invBetaP1 * q[1])
					== cadet::test::makeApprox(initialConservedMass, 1e-11, 1e-11));
			}

			mb->destroyUnitOperation(unit);
		}
	}

	destroyModelBuilder(mb);
}

TEST_CASE("1D column general rate particle liquid and binding equilibrium consistent initialization", "[Column_1D],[MassActionLaw],[ReactionModel],[ConsistentInit],[Binding],[Particle],[GRM],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (int adMode = 0; adMode < 2; ++adMode)
	{
		const bool adEnabled = (adMode > 0);
		SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
			jpp.pushScope("particle_type_000");
			jpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
			jpp.set("INIT_CS", std::vector<double>{0.4, 0.6});
			jpp.set("PORE_ACCESSIBILITY", std::vector<double>{0.5, 0.8});
			jpp.pushScope("adsorption");
			jpp.set("IS_KINETIC", 0);
			jpp.popScope();
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{0});
			jpp.popScope();
			jpp.popScope();

			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			std::vector<double> y(unit->numDofs(), 0.0);
			std::vector<double> yDot(unit->numDofs(), 0.0);
			unit->readInitialCondition(jpp);
			unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

			const unsigned int nComp = unit->numComponents();
			const unsigned int inletDofs = nComp * unit->numInletPorts();
			const unsigned int nBound = 2;
			const unsigned int nParticlePoints = 4;
			const unsigned int strideParticlePoint = nComp + nBound;
			const unsigned int dofsPerColumnPoint = nComp + nParticlePoints * strideParticlePoint;
			REQUIRE((unit->numDofs() - inletDofs) % dofsPerColumnPoint == 0);
			const unsigned int nColumnPoints = (unit->numDofs() - inletDofs) / dofsPerColumnPoint;
			const unsigned int particleOffset = inletDofs + nColumnPoints * nComp;
			const double invBetaP0 = 0.25 / (0.5 * 0.75);
			const double invBetaP1 = 0.25 / (0.8 * 0.75);
			const double initialConservedMass = 2.7 + 0.3 + invBetaP0 * 0.4 + invBetaP1 * 0.6;

			cadet::test::unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), 1e-14, 1e-10);

			for (unsigned int columnPoint = 0; columnPoint < nColumnPoints; ++columnPoint)
			{
				for (unsigned int particlePoint = 0; particlePoint < nParticlePoints; ++particlePoint)
				{
					double const* const cp = y.data() + particleOffset
						+ (columnPoint * nParticlePoints + particlePoint) * strideParticlePoint;
					double const* const q = cp + nComp;
					CHECK(cp[1] == cadet::test::makeApprox(2.0 * cp[0], 1e-11, 1e-11));
					CHECK(q[0] == cadet::test::makeApprox((12.3 / 45.0) * cp[0], 1e-11, 1e-11));
					CHECK(q[1] == cadet::test::makeApprox((35.5 / 20.0) * cp[1], 1e-11, 1e-11));
					CHECK((cp[0] + cp[1] + invBetaP0 * q[0] + invBetaP1 * q[1])
						== cadet::test::makeApprox(initialConservedMass, 1e-11, 1e-11));
				}
			}

			mb->destroyUnitOperation(unit);
		}
	}

	destroyModelBuilder(mb);
}

TEST_CASE("1D column general rate particle liquid equilibrium MAL consistent initialization", "[Column_1D],[MassActionLaw],[ReactionModel],[ConsistentInit],[Particle],[GRM],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (int adMode = 0; adMode < 2; ++adMode)
	{
		const bool adEnabled = (adMode > 0);
		SECTION(std::string("AD ") + (adEnabled ? "enabled" : "disabled"))
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
			jpp.pushScope("particle_type_000");
			jpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{0});
			jpp.popScope();
			jpp.popScope();

			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			std::vector<double> y(unit->numDofs(), 0.0);
			std::vector<double> yDot(unit->numDofs(), 0.0);
			unit->readInitialCondition(jpp);
			unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

			const unsigned int nComp = unit->numComponents();
			const unsigned int inletDofs = nComp * unit->numInletPorts();
			const unsigned int nBound = 2;
			const unsigned int nParticlePoints = 4;
			const unsigned int strideParticlePoint = nComp + nBound;
			const unsigned int dofsPerColumnPoint = nComp + nParticlePoints * strideParticlePoint;
			REQUIRE((unit->numDofs() - inletDofs) % dofsPerColumnPoint == 0);
			const unsigned int nColumnPoints = (unit->numDofs() - inletDofs) / dofsPerColumnPoint;
			const unsigned int particleOffset = inletDofs + nColumnPoints * nComp;

			cadet::test::unitoperation::testConsistentInitialization(unit, adEnabled, y.data(), 1e-14, 1e-10);

			for (unsigned int columnPoint = 0; columnPoint < nColumnPoints; ++columnPoint)
			{
				for (unsigned int particlePoint = 0; particlePoint < nParticlePoints; ++particlePoint)
				{
					double const* const cp = y.data() + particleOffset
						+ (columnPoint * nParticlePoints + particlePoint) * strideParticlePoint;
					CHECK(cp[0] == cadet::test::makeApprox(1.0, 1e-11, 1e-11));
					CHECK(cp[1] == cadet::test::makeApprox(2.0, 1e-11, 1e-11));
					CHECK((cp[0] + cp[1]) == cadet::test::makeApprox(3.0, 1e-11, 1e-11));
				}
			}

			mb->destroyUnitOperation(unit);
		}
	}

	destroyModelBuilder(mb);
}

TEST_CASE("1D column particle liquid equilibrium MAL Jacobian vs AD", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[Particle],[CI],[ConservedMoieties]")
{
	for (const std::string& spatialMethod : {std::string("DG"), std::string("FV")})
	{
		SECTION(spatialMethod)
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", spatialMethod);
			useColumnModel1DForFV(jpp, spatialMethod);
			jpp.pushScope("particle_type_000");
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{0});
			jpp.popScope();
			jpp.popScope();

			cadet::test::column::testJacobianAD(
				jpp, std::numeric_limits<float>::epsilon() * 100.0);
		}
	}
}

TEST_CASE("1D column general rate particle liquid equilibrium MAL Jacobian vs AD", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[Particle],[GRM],[CI],[ConservedMoieties]")
{
	for (const std::string& spatialMethod : {std::string("DG"), std::string("DGFV"), std::string("FV")})
	{
		SECTION(spatialMethod)
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", spatialMethod);
			useColumnModel1DForFV(jpp, spatialMethod);
			jpp.pushScope("particle_type_000");
			jpp.set("NREAC_LIQUID", 1);
			jpp.addScope("liquid_reaction_000");
			jpp.pushScope("liquid_reaction_000");
			jpp.set("TYPE", "MASS_ACTION_LAW");
			jpp.set("MAL_KFWD", std::vector<double>{2.0});
			jpp.set("MAL_KBWD", std::vector<double>{1.0});
			jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
			jpp.set("IS_KINETIC", std::vector<int>{0});
			jpp.popScope();
			jpp.popScope();

			cadet::test::column::testJacobianAD(
				jpp, std::numeric_limits<float>::epsilon() * 100.0);
		}
	}
}

TEST_CASE("1D column general rate particle liquid equilibrium MAL time derivative Jacobian vs FD", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[FD],[Particle],[GRM],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
	jpp.pushScope("particle_type_000");
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();
	jpp.popScope();

	cadet::test::unitoperation::testTimeDerivativeJacobianFD(jpp, 1e-6, 0.0, 9e-4);
}

// The coupled particle liquid and quasi-stationary binding equilibrium replaces the liquid rows of a
// particle node while the binding rows are algebraic, which neither the pure equilibrium nor the pure
// binding Jacobian tests reach.
TEST_CASE("1D column particle liquid equilibrium with quasi-stationary binding Jacobian vs AD", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[Binding],[Particle],[CI],[ConservedMoieties]")
{
	for (const std::string& uoType : {std::string("COLUMN_MODEL_1D_LRMP"), std::string("COLUMN_MODEL_1D_GRM")})
	{
		for (const std::string& spatialMethod : {std::string("DG"), std::string("FV")})
		{
			SECTION(uoType + " " + spatialMethod)
			{
				cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, spatialMethod);
				useColumnModel1DForFV(jpp, spatialMethod);
				jpp.pushScope("particle_type_000");
				jpp.set("PORE_ACCESSIBILITY", std::vector<double>{0.5, 0.8});
				jpp.pushScope("adsorption");
				jpp.set("IS_KINETIC", 0);
				jpp.popScope();
				addRapidEquilibriumLiquidReaction(jpp);
				jpp.popScope();

				cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon() * 100.0);
			}
		}
	}
}

TEST_CASE("1D column particle liquid equilibrium with quasi-stationary binding time derivative Jacobian vs FD", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[FD],[Binding],[Particle],[CI],[ConservedMoieties]")
{
	for (const std::string& uoType : {std::string("COLUMN_MODEL_1D_LRMP"), std::string("COLUMN_MODEL_1D_GRM")})
	{
		SECTION(uoType)
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "DG");
			jpp.pushScope("particle_type_000");
			jpp.set("PORE_ACCESSIBILITY", std::vector<double>{0.5, 0.8});
			jpp.pushScope("adsorption");
			jpp.set("IS_KINETIC", 0);
			jpp.popScope();
			addRapidEquilibriumLiquidReaction(jpp);
			jpp.popScope();

			cadet::test::unitoperation::testTimeDerivativeJacobianFD(jpp, 1e-6, 0.0, 9e-4);
		}
	}
}

// Everything the transformation does is indexed per particle type, from the Jacobian pattern to the
// consistent initialization, so a second type with its own geometry and its own reaction is covered
// here rather than relying on the single type case.
TEST_CASE("1D column particle liquid equilibrium with two particle types", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[ConsistentInit],[Particle],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp(createColumn2ParType1GeneralRate1HomoParticleBothWithTwoCompLinearJson("COLUMN_MODEL_1D", "DG"));
	for (const char* particleScope : {"particle_type_000", "particle_type_001"})
	{
		jpp.pushScope(particleScope);
		jpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
		addRapidEquilibriumLiquidReaction(jpp);
		jpp.popScope();
	}

	SECTION("Jacobian vs AD")
	{
		cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon() * 100.0);
	}

	SECTION("Consistent initialization")
	{
		cadet::IModelBuilder* const mb = cadet::createModelBuilder();
		REQUIRE(nullptr != mb);

		cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
		std::vector<double> y(unit->numDofs(), 0.0);
		std::vector<double> yDot(unit->numDofs(), 0.0);
		unit->readInitialCondition(jpp);
		unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

		const unsigned int nComp = unit->numComponents();
		const unsigned int inletDofs = nComp * unit->numInletPorts();
		const unsigned int nBound = 2;
		// The first type is a general rate particle with four nodes, the second a homogeneous one
		const unsigned int strideParticlePoint = nComp + nBound;
		const unsigned int dofsPerColumnPoint = nComp + 5 * strideParticlePoint;
		REQUIRE((unit->numDofs() - inletDofs) % dofsPerColumnPoint == 0);
		const unsigned int nColumnPoints = (unit->numDofs() - inletDofs) / dofsPerColumnPoint;
		const unsigned int particleOffset = inletDofs + nColumnPoints * nComp;

		cadet::test::unitoperation::testConsistentInitialization(unit, false, y.data(), 1e-14, 1e-10);

		for (unsigned int node = 0; node < nColumnPoints * 5; ++node)
		{
			double const* const cp = y.data() + particleOffset + node * strideParticlePoint;
			CHECK(cp[0] == cadet::test::makeApprox(1.0, 1e-11, 1e-11));
			CHECK(cp[1] == cadet::test::makeApprox(2.0, 1e-11, 1e-11));
		}

		mb->destroyUnitOperation(unit);
		destroyModelBuilder(mb);
	}
}

// The reformulation replaces the particle liquid balance, so a unit operation that does not carry it
// has to refuse the reaction rather than solve a system the reaction never enters. The 2D column has
// its own test case below.
TEST_CASE("Legacy unit operations reject a rapid-equilibrium particle liquid reaction", "[MassActionLaw],[ReactionModel],[Particle],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	for (const std::string& uoType : {std::string("LUMPED_RATE_MODEL_WITH_PORES"), std::string("GENERAL_RATE_MODEL")})
	{
		SECTION(uoType)
		{
			cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding(uoType, "FV");
			jpp.pushScope("particle_type_000");
			addRapidEquilibriumLiquidReaction(jpp);
			jpp.popScope();

			REQUIRE_THROWS_AS(cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb), cadet::InvalidParameterException);
		}
	}

	SECTION("CSTR particle")
	{
		cadet::JsonParameterProvider jpp = createFiniteBath("GENERAL_RATE_PARTICLE", "DG", true);
		jpp.pushScope("particle_type_000");
		addRapidEquilibriumLiquidReaction(jpp);
		jpp.popScope();

		REQUIRE_THROWS_AS(cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb), cadet::InvalidParameterException);
	}

	destroyModelBuilder(mb);
}

TEST_CASE("1D column liquid equilibrium MAL initial concentration sensitivities", "[Column_1D],[MassActionLaw],[ReactionModel],[Sensitivity],[Particle],[GRM],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
	jpp.set("INIT_C", std::vector<double>{2.7, 0.3});
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();
	jpp.pushScope("particle_type_000");
	jpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();
	jpp.popScope();

	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);
	cadet::ad::setDirections(cadet::ad::getMaxDirections());
	cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
	REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep,
		cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0));
	REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_CP", 0, 0, 0,
		cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 1, 1.0));
	REQUIRE(unit->numSensParams() == 2);

	const unsigned int nDofs = unit->numDofs();
	std::vector<double> y(nDofs, 0.0);
	std::vector<double> yDot(nDofs, 0.0);
	std::vector<cadet::active> adRes(nDofs);
	const cadet::AdJacobianParams adParams{adRes.data(), nullptr, 2u};
	unit->prepareADvectors(adParams);
	unit->readInitialCondition(jpp);
	unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});
	cadet::util::ThreadLocalStorage tls;
	tls.resize(unit->threadLocalMemorySize());
	const cadet::SimulationTime simTime{0.0, 0u};
	unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);
	unit->consistentInitialState(simTime, y.data(), adParams, 1e-14, tls);
	unit->residualWithJacobian(simTime, {y.data(), nullptr}, yDot.data(), adParams, tls);
	unit->consistentInitialTimeDerivative(simTime, y.data(), yDot.data(), tls);
	unit->residualSensFwdWithJacobian(simTime, {y.data(), yDot.data()}, adParams, tls);

	std::vector<std::vector<double>> sensY(2, std::vector<double>(nDofs, 0.0));
	std::vector<std::vector<double>> sensYdot(2, std::vector<double>(nDofs, 0.0));
	std::vector<double*> sensYPtr{sensY[0].data(), sensY[1].data()};
	std::vector<double*> sensYdotPtr{sensYdot[0].data(), sensYdot[1].data()};
	unit->initializeSensitivityStates(sensYPtr);
	unit->consistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls);

	const unsigned int nComp = unit->numComponents();
	const unsigned int inletDofs = nComp * unit->numInletPorts();
	const unsigned int nParticlePoints = 4;
	const unsigned int strideParticlePoint = 4;
	const unsigned int dofsPerColumnPoint = nComp + nParticlePoints * strideParticlePoint;
	const unsigned int nColumnPoints = (nDofs - inletDofs) / dofsPerColumnPoint;
	const unsigned int particleOffset = inletDofs + nColumnPoints * nComp;
	for (unsigned int point = 0; point < nColumnPoints; ++point)
	{
		CHECK(sensY[0][inletDofs + point * nComp] == cadet::test::makeApprox(1.0 / 3.0, 1e-11, 1e-11));
		CHECK(sensY[0][inletDofs + point * nComp + 1] == cadet::test::makeApprox(2.0 / 3.0, 1e-11, 1e-11));
		for (unsigned int shell = 0; shell < nParticlePoints; ++shell)
		{
			const unsigned int shellOffset = particleOffset + (point * nParticlePoints + shell) * strideParticlePoint;
			CHECK(sensY[1][shellOffset] == cadet::test::makeApprox(1.0 / 3.0, 1e-11, 1e-11));
			CHECK(sensY[1][shellOffset + 1] == cadet::test::makeApprox(2.0 / 3.0, 1e-11, 1e-11));
		}
	}

	std::vector<std::vector<double>> sensRes(2, std::vector<double>(nDofs, 0.0));
	std::vector<const double*> sensYConst{sensY[0].data(), sensY[1].data()};
	std::vector<const double*> sensYdotConst{sensYdot[0].data(), sensYdot[1].data()};
	std::vector<double*> sensResPtr{sensRes[0].data(), sensRes[1].data()};
	std::vector<double> tmp1(nDofs, 0.0);
	std::vector<double> tmp2(nDofs, 0.0);
	std::vector<double> tmp3(nDofs, 0.0);
	unit->residualSensFwdAdOnly(simTime, {y.data(), yDot.data()}, adRes.data(), tls);
	unit->residualSensFwdCombine(simTime, {y.data(), yDot.data()}, sensYConst, sensYdotConst,
		sensResPtr, adRes.data(), tmp1.data(), tmp2.data(), tmp3.data());
	for (unsigned int param = 0; param < 2; ++param)
		CHECK(cadet::linalg::linfNorm(sensRes[param].data() + inletDofs, nDofs - inletDofs) <= 1e-10);

	mb->destroyUnitOperation(unit);
	destroyModelBuilder(mb);
}

TEST_CASE("1D column coupled particle liquid and binding equilibrium initial sensitivities", "[Column_1D],[MassActionLaw],[ReactionModel],[Sensitivity],[Particle],[GRM],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
	cadet::test::setBindingMode(jpp, false);
	jpp.pushScope("particle_type_000");
	jpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();
	jpp.popScope();

	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);
	cadet::ad::setDirections(cadet::ad::getMaxDirections());
	cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
	REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_CP", 0, 0, 0,
		cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0));

	const unsigned int nDofs = unit->numDofs();
	std::vector<double> y(nDofs, 0.0);
	std::vector<double> yDot(nDofs, 0.0);
	std::vector<cadet::active> adRes(nDofs);
	const cadet::AdJacobianParams adParams{adRes.data(), nullptr, 1u};
	unit->prepareADvectors(adParams);
	unit->readInitialCondition(jpp);
	unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});
	cadet::util::ThreadLocalStorage tls;
	tls.resize(unit->threadLocalMemorySize());
	const cadet::SimulationTime simTime{0.0, 0u};
	unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);
	unit->consistentInitialState(simTime, y.data(), adParams, 1e-14, tls);
	unit->residualWithJacobian(simTime, {y.data(), nullptr}, yDot.data(), adParams, tls);
	unit->consistentInitialTimeDerivative(simTime, y.data(), yDot.data(), tls);
	unit->residualSensFwdWithJacobian(simTime, {y.data(), yDot.data()}, adParams, tls);

	std::vector<double> sensY(nDofs, 0.0);
	std::vector<double> sensYdot(nDofs, 0.0);
	std::vector<double*> sensYPtr{sensY.data()};
	std::vector<double*> sensYdotPtr{sensYdot.data()};
	unit->initializeSensitivityStates(sensYPtr);
	unit->consistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls);

	const unsigned int nComp = unit->numComponents();
	const unsigned int inletDofs = nComp * unit->numInletPorts();
	const unsigned int nParticlePoints = 4;
	const unsigned int strideParticlePoint = 4;
	const unsigned int dofsPerColumnPoint = nComp + nParticlePoints * strideParticlePoint;
	const unsigned int nColumnPoints = (nDofs - inletDofs) / dofsPerColumnPoint;
	const unsigned int particleOffset = inletDofs + nColumnPoints * nComp;
	const double invBetaP = (1.0 - 0.75) / 0.75;
	for (unsigned int point = 0; point < nColumnPoints; ++point)
	{
		for (unsigned int shell = 0; shell < nParticlePoints; ++shell)
		{
			const unsigned int shellOffset = particleOffset + (point * nParticlePoints + shell) * strideParticlePoint;
			CHECK(sensY[shellOffset + 1] == cadet::test::makeApprox(2.0 * sensY[shellOffset], 1e-11, 1e-11));
			CHECK(sensY[shellOffset + 2] == cadet::test::makeApprox(12.3 / 45.0 * sensY[shellOffset], 1e-11, 1e-11));
			CHECK(sensY[shellOffset + 3] == cadet::test::makeApprox(35.5 / 20.0 * sensY[shellOffset + 1], 1e-11, 1e-11));
			const double conservedSensitivity = sensY[shellOffset] + sensY[shellOffset + 1]
				+ invBetaP * (sensY[shellOffset + 2] + sensY[shellOffset + 3]);
			CHECK(conservedSensitivity == cadet::test::makeApprox(1.0, 1e-11, 1e-11));
		}
	}

	std::vector<double> sensRes(nDofs, 0.0);
	std::vector<const double*> sensYConst{sensY.data()};
	std::vector<const double*> sensYdotConst{sensYdot.data()};
	std::vector<double*> sensResPtr{sensRes.data()};
	std::vector<double> tmp1(nDofs, 0.0);
	std::vector<double> tmp2(nDofs, 0.0);
	std::vector<double> tmp3(nDofs, 0.0);
	unit->residualSensFwdAdOnly(simTime, {y.data(), yDot.data()}, adRes.data(), tls);
	unit->residualSensFwdCombine(simTime, {y.data(), yDot.data()}, sensYConst, sensYdotConst,
		sensResPtr, adRes.data(), tmp1.data(), tmp2.data(), tmp3.data());
	CHECK(cadet::linalg::linfNorm(sensRes.data() + inletDofs, nDofs - inletDofs) <= 1e-10);

	mb->destroyUnitOperation(unit);
	destroyModelBuilder(mb);
}

TEST_CASE("1D column liquid equilibrium MAL outlet sensitivity with respect to initial concentration", "[Column_1D],[MassActionLaw],[ReactionModel],[Sensitivity],[Particle],[GRM],[Simulation],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider unitJpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
	unitJpp.set("INIT_C", std::vector<double>{2.7, 0.3});
	unitJpp.set("NREAC_LIQUID", 1);
	unitJpp.addScope("liquid_reaction_000");
	unitJpp.pushScope("liquid_reaction_000");
	unitJpp.set("TYPE", "MASS_ACTION_LAW");
	unitJpp.set("MAL_KFWD", std::vector<double>{2.0});
	unitJpp.set("MAL_KBWD", std::vector<double>{1.0});
	unitJpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	unitJpp.set("IS_KINETIC", std::vector<int>{0});
	unitJpp.popScope();
	unitJpp.pushScope("particle_type_000");
	unitJpp.set("INIT_CP", std::vector<double>{2.7, 0.3});
	unitJpp.set("NREAC_LIQUID", 1);
	unitJpp.addScope("liquid_reaction_000");
	unitJpp.pushScope("liquid_reaction_000");
	unitJpp.set("TYPE", "MASS_ACTION_LAW");
	unitJpp.set("MAL_KFWD", std::vector<double>{2.0});
	unitJpp.set("MAL_KBWD", std::vector<double>{1.0});
	unitJpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	unitJpp.set("IS_KINETIC", std::vector<int>{0});
	unitJpp.popScope();
	unitJpp.popScope();

	cadet::JsonParameterProvider baseJpp = createLWE("COLUMN_MODEL_1D_GRM", "DG");
	nlohmann::json& root = *baseJpp.data();
	root["model"]["unit_000"] = *unitJpp.data();
	nlohmann::json& inlet = root["model"]["unit_001"];
	inlet["NCOMP"] = 2;
	for (const char* section : {"sec_000", "sec_001", "sec_002"})
	{
		inlet[section]["CONST_COEFF"] = {1.0, 2.0};
		inlet[section]["LIN_COEFF"] = {0.0, 0.0};
		inlet[section]["QUAD_COEFF"] = {0.0, 0.0};
		inlet[section]["CUBE_COEFF"] = {0.0, 0.0};
	}

	cadet::JsonParameterProvider sensitivityJpp = baseJpp;
	const cadet::ParameterId initC = cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep,cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep);
	cadet::test::addSensitivity(sensitivityJpp, "INIT_C", initC, 1e-10);
	cadet::test::returnSensitivities(sensitivityJpp, 0);
	cadet::Driver sensitivityDriver;
	sensitivityDriver.configure(sensitivityJpp);
	sensitivityDriver.run();

	const double step = 1e-5;
	cadet::Driver leftDriver;
	leftDriver.configure(baseJpp);
	const double initialValue = leftDriver.simulator()->model()->getParameterDouble(initC);
	REQUIRE(!std::isnan(initialValue));
	leftDriver.simulator()->setParameterValue(initC, initialValue - step);
	leftDriver.simulator()->applyInitialCondition();
	leftDriver.run();
	cadet::Driver rightDriver;
	rightDriver.configure(baseJpp);
	rightDriver.simulator()->setParameterValue(initC, initialValue + step);
	rightDriver.simulator()->applyInitialCondition();
	rightDriver.run();

	cadet::InternalStorageUnitOpRecorder const* const sensitivityData = sensitivityDriver.solution()->unitOperation(0);
	double const* sensitivity = sensitivityData->sensOutlet(0);
	double const* left = leftDriver.solution()->unitOperation(0)->outlet();
	double const* right = rightDriver.solution()->unitOperation(0)->outlet();
	const unsigned int numValues = sensitivityData->numDataPoints() * sensitivityData->numComponents()
		* sensitivityData->numOutletPorts();
	// The two points come from integrations of their own, run to ABSTOL = 1e-8, and dividing
	// their difference by 2 * step scales what is left of that error up by 5e4, which sets how
	// closely a finite difference of this step size can be met at all
	for (unsigned int value = 0; value < numValues; ++value)
	{
		const double finiteDifference = (right[value] - left[value]) / (2.0 * step);
		CHECK(sensitivity[value] == cadet::test::makeApprox(finiteDifference, 2e-4, 5e-6));
	}
}

// A rapid-equilibrium reaction is the limit of a kinetic one with large rate constants. Comparing the
// two over a whole time integration covers the transformed residual, Jacobian and time derivative
// together, which the state-wise tests above only reach one at a time.
TEST_CASE("1D column particle rapid equilibrium matches fast kinetics", "[Column_1D],[MassActionLaw],[ReactionModel],[Particle],[GRM],[Simulation],[CI],[ConservedMoieties]")
{
	const auto buildSystem = [](bool kinetic)
	{
		cadet::JsonParameterProvider unitJpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_GRM", "DG");
		unitJpp.set("INIT_C", std::vector<double>{1.0, 2.0});
		unitJpp.pushScope("particle_type_000");
		unitJpp.set("INIT_CP", std::vector<double>{1.0, 2.0});
		if (kinetic)
			addRapidEquilibriumLiquidReaction(unitJpp, true, 2.0e3, 1.0e3);
		else
			addRapidEquilibriumLiquidReaction(unitJpp);
		unitJpp.popScope();

		cadet::JsonParameterProvider jpp = createLWE("COLUMN_MODEL_1D_GRM", "DG");
		nlohmann::json& root = *jpp.data();
		root["model"]["unit_000"] = *unitJpp.data();
		nlohmann::json& inlet = root["model"]["unit_001"];
		inlet["NCOMP"] = 2;
		for (const char* section : {"sec_000", "sec_001", "sec_002"})
		{
			// Feed away from equilibrium, so that the reaction drives the particle liquid phase
			inlet[section]["CONST_COEFF"] = { 3.0, 0.0 };
			inlet[section]["LIN_COEFF"] = { 0.0, 0.0 };
			inlet[section]["QUAD_COEFF"] = { 0.0, 0.0 };
			inlet[section]["CUBE_COEFF"] = { 0.0, 0.0 };
		}

		return jpp;
	};

	cadet::test::column::testEqualResults(buildSystem(false), buildSystem(true), 1e-6, 1e-3, 0);
}

TEST_CASE("1D liquid equilibrium MAL Jacobian vs AD", "[Column_1D],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[CI],[ConservedMoieties]")
{
	SECTION("Without particles")
	{
		const bool kinetic = false;
		const bool withParticles = false;
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", "DG");
		if (!withParticles)
		{
			// Keep the initialization tests focused on the liquid bulk phase. A column
			// without particles holds nothing but bulk liquid, so both porosities are one.
			jpp.set("NPARTYPE", 0);
			jpp.set("COL_POROSITY", 1.0);
			jpp.set("TOTAL_POROSITY", 1.0);
			jpp.remove("particle_type_000");
		}
		jpp.set("INIT_C", std::vector<double>{2.7, 0.3});

		jpp.set("NREAC_LIQUID", 1);
		jpp.addScope("liquid_reaction_000");
		jpp.pushScope("liquid_reaction_000");
		jpp.set("TYPE", "MASS_ACTION_LAW");
		jpp.set("MAL_KFWD", std::vector<double>{2.0});
		jpp.set("MAL_KBWD", std::vector<double>{1.0});
		jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
		jpp.set("IS_KINETIC", std::vector<int>{kinetic ? 1 : 0});
		jpp.popScope();

		cadet::test::column::testJacobianAD(
			jpp, std::numeric_limits<float>::epsilon() * 100.0);
	}

	SECTION("With bulk-to-particle film coupling")
	{
		const bool kinetic = false;
		const bool withParticles = true;
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", "DG");
		if (!withParticles)
		{
			// Keep the initialization tests focused on the liquid bulk phase. A column
			// without particles holds nothing but bulk liquid, so both porosities are one.
			jpp.set("NPARTYPE", 0);
			jpp.set("COL_POROSITY", 1.0);
			jpp.set("TOTAL_POROSITY", 1.0);
			jpp.remove("particle_type_000");
		}
		jpp.set("INIT_C", std::vector<double>{2.7, 0.3});

		jpp.set("NREAC_LIQUID", 1);
		jpp.addScope("liquid_reaction_000");
		jpp.pushScope("liquid_reaction_000");
		jpp.set("TYPE", "MASS_ACTION_LAW");
		jpp.set("MAL_KFWD", std::vector<double>{2.0});
		jpp.set("MAL_KBWD", std::vector<double>{1.0});
		jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
		jpp.set("IS_KINETIC", std::vector<int>{kinetic ? 1 : 0});
		jpp.popScope();
		cadet::test::column::testJacobianAD(
			jpp, std::numeric_limits<float>::epsilon() * 100.0);
	}
}

TEST_CASE("1D kinetic and equilibrium MAL share liquid equilibrium", "[Column_1D],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	bool kinetic = false;
	bool withParticles = false;
	
	cadet::JsonParameterProvider eqJpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", "DG");
	if (!withParticles)
	{
		// Keep the initialization tests focused on the liquid bulk phase. A column
		// without particles holds nothing but bulk liquid, so both porosities are one.
		eqJpp.set("NPARTYPE", 0);
		eqJpp.set("COL_POROSITY", 1.0);
		eqJpp.set("TOTAL_POROSITY", 1.0);
		eqJpp.remove("particle_type_000");
	}
	eqJpp.set("INIT_C", std::vector<double>{2.7, 0.3});

	eqJpp.set("NREAC_LIQUID", 1);
	eqJpp.addScope("liquid_reaction_000");
	eqJpp.pushScope("liquid_reaction_000");
	eqJpp.set("TYPE", "MASS_ACTION_LAW");
	eqJpp.set("MAL_KFWD", std::vector<double>{2.0});
	eqJpp.set("MAL_KBWD", std::vector<double>{1.0});
	eqJpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	eqJpp.set("IS_KINETIC", std::vector<int>{kinetic ? 1 : 0});
	eqJpp.popScope();

	cadet::IUnitOperation* const eqUnit =
		cadet::test::unitoperation::createAndConfigureUnit(eqJpp, *mb);

	std::vector<double> yEq(eqUnit->numDofs(), 0.0);

	// set column bulk state
	const unsigned int nComp = eqUnit->numComponents();
	const unsigned int bulkOffset = nComp * eqUnit->numInletPorts();
	const unsigned int inletDofs = eqUnit->numComponents() * eqUnit->numInletPorts();
	const unsigned columnBulkPoints =  (eqUnit->numDofs() - inletDofs) / nComp;
	for (unsigned int point = 0; point < columnBulkPoints; ++point)
	{
		yEq[bulkOffset + point * nComp] = 2.7;
		yEq[bulkOffset + point * nComp + 1] = 0.3;
	}
	cadet::test::unitoperation::testConsistentInitialization(eqUnit, false, yEq.data(), 1e-14, 1e-11);

	kinetic = true;
	withParticles = false;
	cadet::JsonParameterProvider kinJpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_1D_LRMP", "DG");
	if (!withParticles)
	{
		// Keep the initialization tests focused on the liquid bulk phase. A column
		// without particles holds nothing but bulk liquid, so both porosities are one.
		kinJpp.set("NPARTYPE", 0);
		kinJpp.set("COL_POROSITY", 1.0);
		kinJpp.set("TOTAL_POROSITY", 1.0);
		kinJpp.remove("particle_type_000");
	}
	kinJpp.set("INIT_C", std::vector<double>{2.7, 0.3});

	kinJpp.set("NREAC_LIQUID", 1);
	kinJpp.addScope("liquid_reaction_000");
	kinJpp.pushScope("liquid_reaction_000");
	kinJpp.set("TYPE", "MASS_ACTION_LAW");
	kinJpp.set("MAL_KFWD", std::vector<double>{2.0});
	kinJpp.set("MAL_KBWD", std::vector<double>{1.0});
	kinJpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	kinJpp.set("IS_KINETIC", std::vector<int>{kinetic ? 1 : 0});
	kinJpp.popScope();

	cadet::IUnitOperation* const kinUnit =
		cadet::test::unitoperation::createAndConfigureUnit(kinJpp, *mb);
	REQUIRE(kinUnit->numDofs() == eqUnit->numDofs());

	// Use the equilibrium model's consistently initialized state
	std::vector<double> yKin = yEq;
	yKin[0] = 1.0;
	yKin[1] = 2.0;

	std::vector<double> residual(kinUnit->numDofs(), 0.0);
	cadet::util::ThreadLocalStorage tls;
	tls.resize(kinUnit->threadLocalMemorySize());

	const cadet::AdJacobianParams noAdParams{nullptr, nullptr, 0u};
	kinUnit->notifyDiscontinuousSectionTransition(
		0.0, 0u, {yKin.data(), nullptr}, noAdParams);
	kinUnit->residual(
		cadet::SimulationTime{0.0, 0u},
		cadet::ConstSimulationState{yKin.data(), nullptr},
		residual.data(), tls);

	const unsigned int eqnComp = kinUnit->numComponents();
	const unsigned int eqbulkOffset = nComp * kinUnit->numInletPorts();
	const unsigned int eqinletDofs = kinUnit->numComponents() * kinUnit->numInletPorts();
	const unsigned int eqcolumnBulkPoints =  (kinUnit->numDofs() - eqinletDofs) / eqnComp;

	for (unsigned int point = 0; point < eqcolumnBulkPoints; ++point)
	{
		const double* const c = yKin.data() + eqbulkOffset + point * nComp;
		CHECK(c[0] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
		CHECK(c[1] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
	}

	for (unsigned int dof = eqbulkOffset; dof < residual.size(); ++dof)
		CHECK(std::abs(residual[dof]) <= 1e-11);

	mb->destroyUnitOperation(eqUnit);
	mb->destroyUnitOperation(kinUnit);
	destroyModelBuilder(mb);
}

TEST_CASE("2D column rejects a rapid-equilibrium particle liquid reaction", "[Column_2D],[MassActionLaw],[ReactionModel],[Particle],[CI],[ConservedMoieties]")
{
	cadet::IModelBuilder* const mb = cadet::createModelBuilder();
	REQUIRE(nullptr != mb);

	// The 2D column does not apply the conserved moiety transform to its particle rows, so it has to
	// refuse the reaction instead of dropping it from the residual without replacement
	cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_GRM", "DG");
	jpp.pushScope("particle_type_000");
	jpp.set("NREAC_LIQUID", 1);
	jpp.addScope("liquid_reaction_000");
	jpp.pushScope("liquid_reaction_000");
	jpp.set("TYPE", "MASS_ACTION_LAW");
	jpp.set("MAL_KFWD", std::vector<double>{2.0});
	jpp.set("MAL_KBWD", std::vector<double>{1.0});
	jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
	jpp.set("IS_KINETIC", std::vector<int>{0});
	jpp.popScope();
	jpp.popScope();

	REQUIRE_THROWS_AS(cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb), cadet::InvalidParameterException);

	destroyModelBuilder(mb);
}

namespace
{
	/**
	 * @brief Creates a 2D column (LRMP) with the reaction A <-> B in rapid equilibrium in the bulk liquid
	 * @details The equilibrium of the mass action law reads c_B = 2 c_A, so the conserved moiety
	 *          c_A + c_B = 3 of INIT_C = (2.7, 0.3) is split into c = (1, 2).
	 *          Without film coupling the particle is still there and still binds, it just
	 *          exchanges nothing with the bulk, which leaves the bulk reaction on its own
	 *          while the column keeps the porosity a column without particles could not have.
	 */
	cadet::JsonParameterProvider create2DColumnWithBulkLiquidEquilibrium(bool withFilmCoupling)
	{
		cadet::JsonParameterProvider jpp = createColumnWithTwoCompLinearBinding("COLUMN_MODEL_2D_LRMP", "DG");
		if (!withFilmCoupling)
		{
			jpp.pushScope("particle_type_000");
			jpp.set("FILM_DIFFUSION", std::vector<double>{0.0, 0.0});
			jpp.popScope();
		}
		jpp.set("INIT_C", std::vector<double>{2.7, 0.3});

		jpp.set("NREAC_LIQUID", 1);
		jpp.addScope("liquid_reaction_000");
		jpp.pushScope("liquid_reaction_000");
		jpp.set("TYPE", "MASS_ACTION_LAW");
		jpp.set("MAL_KFWD", std::vector<double>{2.0});
		jpp.set("MAL_KBWD", std::vector<double>{1.0});
		jpp.set("MAL_STOICHIOMETRY", std::vector<double>{-1.0, 1.0});
		jpp.set("IS_KINETIC", std::vector<int>{0});
		jpp.popScope();
		return jpp;
	}

	const std::vector<double> flowRates2D{2.2743276399659853E-10, 5.458386335918363E-9, 2.5017604039625835E-9};
}

TEST_CASE("2D column liquid equilibrium MAL Jacobian vs AD", "[Column_2D],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[CI],[ConservedMoieties]")
{
	for (int withFilmCoupling = 0; withFilmCoupling < 2; ++withFilmCoupling)
	{
		SECTION(withFilmCoupling ? "With bulk-to-particle film coupling" : "Without bulk-to-particle film coupling")
		{
			cadet::JsonParameterProvider jpp = create2DColumnWithBulkLiquidEquilibrium(withFilmCoupling);
			cadet::test::column::testJacobianAD(jpp, 1e10, std::numeric_limits<float>::epsilon() * 100.0, flowRates2D);
		}
	}
}

TEST_CASE("2D column liquid equilibrium MAL time derivative Jacobian vs FD", "[Column_2D],[MassActionLaw],[ReactionModel],[Jacobian],[FD],[CI],[ConservedMoieties]")
{
	for (int withFilmCoupling = 0; withFilmCoupling < 2; ++withFilmCoupling)
	{
		SECTION(withFilmCoupling ? "With bulk-to-particle film coupling" : "Without bulk-to-particle film coupling")
		{
			cadet::JsonParameterProvider jpp = create2DColumnWithBulkLiquidEquilibrium(withFilmCoupling);
			cadet::test::unitoperation::testTimeDerivativeJacobianFD(jpp, 1e-6, 0.0, 9e-4);
		}
	}
}

TEST_CASE("2D column liquid equilibrium MAL consistent initialization", "[Column_2D],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	for (int withFilmCoupling = 0; withFilmCoupling < 2; ++withFilmCoupling)
	{
		for (int adMode = 0; adMode < 2; ++adMode)
		{
			SECTION(std::string(withFilmCoupling ? "With bulk-to-particle film coupling" : "Without bulk-to-particle film coupling") + ", AD " + (adMode ? "enabled" : "disabled"))
			{
				cadet::JsonParameterProvider jpp = create2DColumnWithBulkLiquidEquilibrium(withFilmCoupling);
				cadet::IModelBuilder* const mb = cadet::createModelBuilder();
				REQUIRE(nullptr != mb);
				cadet::ad::setDirections(cadet::ad::getMaxDirections());
				cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
				std::vector<cadet::active> adRates(flowRates2D.begin(), flowRates2D.end());
				unit->setFlowRates(adRates.data(), adRates.data());

				const unsigned int nComp = unit->numComponents();
				const unsigned int inletDofs = nComp * unit->numInletPorts();
				jpp.pushScope("discretization");
				const unsigned int nBulkPoints = (jpp.getInt("AXIAL_POLYDEG") + 1) * jpp.getInt("AXIAL_NELEM") * (jpp.getInt("RADIAL_POLYDEG") + 1) * jpp.getInt("RADIAL_NELEM");
				jpp.popScope();

				std::vector<double> y(unit->numDofs(), 0.0);
				cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unit->numDofs());
				for (unsigned int point = 0; point < nBulkPoints; ++point)
				{
					y[inletDofs + point * nComp] = 2.7;
					y[inletDofs + point * nComp + 1] = 0.3;
				}

				cadet::test::unitoperation::testConsistentInitialization(unit, adMode > 0, y.data(), 1e-14, 1e-10);

				for (unsigned int point = 0; point < nBulkPoints; ++point)
				{
					CHECK(y[inletDofs + point * nComp] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
					CHECK(y[inletDofs + point * nComp + 1] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
				}

				mb->destroyUnitOperation(unit);
				destroyModelBuilder(mb);
			}
		}
	}
}

TEST_CASE("2D column liquid equilibrium MAL initial concentration sensitivity", "[Column_2D],[MassActionLaw],[ReactionModel],[Sensitivity],[ConsistentInit],[CI],[ConservedMoieties]")
{
	for (int withFilmCoupling = 0; withFilmCoupling < 2; ++withFilmCoupling)
	{
		SECTION(withFilmCoupling ? "With bulk-to-particle film coupling" : "Without bulk-to-particle film coupling")
		{
			cadet::JsonParameterProvider jpp = create2DColumnWithBulkLiquidEquilibrium(withFilmCoupling);
			cadet::IModelBuilder* const mb = cadet::createModelBuilder();
			REQUIRE(nullptr != mb);
			cadet::ad::setDirections(cadet::ad::getMaxDirections());
			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0));
			REQUIRE(unit->numSensParams() == 1);
			std::vector<cadet::active> adRates(flowRates2D.begin(), flowRates2D.end());
			unit->setFlowRates(adRates.data(), adRates.data());

			const unsigned int nDofs = unit->numDofs();
			std::vector<double> y(nDofs, 0.0);
			std::vector<double> yDot(nDofs, 0.0);
			std::vector<cadet::active> adRes(nDofs);
			const cadet::AdJacobianParams adParams{adRes.data(), nullptr, 1u};
			unit->prepareADvectors(adParams);
			unit->readInitialCondition(jpp);
			unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

			cadet::util::ThreadLocalStorage tls;
			tls.resize(unit->threadLocalMemorySize());
			const cadet::SimulationTime simTime{0.0, 0u};
			unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);
			unit->consistentInitialState(simTime, y.data(), adParams, 1e-14, tls);
			unit->residualWithJacobian(simTime, {y.data(), nullptr}, yDot.data(), adParams, tls);
			unit->consistentInitialTimeDerivative(simTime, y.data(), yDot.data(), tls);
			unit->residualSensFwdWithJacobian(simTime, {y.data(), yDot.data()}, adParams, tls);

			std::vector<double> sensY(nDofs, 0.0);
			std::vector<double> sensYdot(nDofs, 0.0);
			std::vector<double*> sensYPtr{sensY.data()};
			std::vector<double*> sensYdotPtr{sensYdot.data()};
			unit->initializeSensitivityStates(sensYPtr);
			unit->consistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls);

			// Raising INIT_C of the first component raises the conserved moiety by one, which the
			// equilibrium c_B = 2 c_A splits into (1/3, 2/3)
			const unsigned int nComp = unit->numComponents();
			const unsigned int inletDofs = nComp * unit->numInletPorts();
			jpp.pushScope("discretization");
			const unsigned int nBulkPoints = (jpp.getInt("AXIAL_POLYDEG") + 1) * jpp.getInt("AXIAL_NELEM") * (jpp.getInt("RADIAL_POLYDEG") + 1) * jpp.getInt("RADIAL_NELEM");
			jpp.popScope();
			for (unsigned int point = 0; point < nBulkPoints; ++point)
			{
				CHECK(y[inletDofs + point * nComp] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
				CHECK(sensY[inletDofs + point * nComp] == cadet::test::makeApprox(1.0 / 3.0, 1e-11, 1e-11));
				CHECK(sensY[inletDofs + point * nComp + 1] == cadet::test::makeApprox(2.0 / 3.0, 1e-11, 1e-11));
			}

			// The initialized sensitivities have to satisfy the sensitivity system
			std::vector<double> sensRes(nDofs, 0.0);
			std::vector<const double*> sensYConst{sensY.data()};
			std::vector<const double*> sensYdotConst{sensYdot.data()};
			std::vector<double*> sensResPtr{sensRes.data()};
			std::vector<double> tmp1(nDofs, 0.0);
			std::vector<double> tmp2(nDofs, 0.0);
			std::vector<double> tmp3(nDofs, 0.0);
			unit->residualSensFwdAdOnly(simTime, {y.data(), yDot.data()}, adRes.data(), tls);
			unit->residualSensFwdCombine(simTime, {y.data(), yDot.data()}, sensYConst, sensYdotConst, sensResPtr, adRes.data(), tmp1.data(), tmp2.data(), tmp3.data());
			CHECK(cadet::linalg::linfNorm(sensRes.data() + inletDofs, nDofs - inletDofs) <= 1e-10);

			CHECK_THROWS_AS(unit->leanConsistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls), cadet::InvalidParameterException);

			mb->destroyUnitOperation(unit);
			destroyModelBuilder(mb);
		}
	}
}

TEST_CASE("2D column liquid equilibrium MAL repeated analytic Jacobian", "[Column_2D],[MassActionLaw],[ReactionModel],[Jacobian],[CI],[ConservedMoieties]")
{
	for (int withFilmCoupling = 0; withFilmCoupling < 2; ++withFilmCoupling)
	{
		SECTION(withFilmCoupling ? "With bulk-to-particle film coupling" : "Without bulk-to-particle film coupling")
		{
			cadet::JsonParameterProvider jpp = create2DColumnWithBulkLiquidEquilibrium(withFilmCoupling);
			cadet::IModelBuilder* const mb = cadet::createModelBuilder();
			REQUIRE(nullptr != mb);
			cadet::ad::setDirections(cadet::ad::getMaxDirections());
			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			std::vector<cadet::active> adRates(flowRates2D.begin(), flowRates2D.end());
			unit->setFlowRates(adRates.data(), adRates.data());

			const unsigned int nDofs = unit->numDofs();
			std::vector<double> y(nDofs, 0.0);
			cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, nDofs);

			cadet::util::ThreadLocalStorage tls;
			tls.resize(unit->threadLocalMemorySize());
			const cadet::SimulationTime simTime{0.0, 0u};
			const cadet::ConstSimulationState simState{y.data(), nullptr};
			const cadet::AdJacobianParams noAdParams{nullptr, nullptr, 0u};
			unit->notifyDiscontinuousSectionTransition(0.0, 0u, simState, noAdParams);

			// The inlet DOFs reach the first bulk points through the inlet Jacobian block
			std::vector<double> dir(nDofs, 0.0);
			const unsigned int inletDofs = unit->numComponents() * unit->numInletPorts();
			cadet::test::util::populate(dir.data(), [](unsigned int idx) { return std::cos(idx * 0.17) + 1.5; }, inletDofs);

			std::vector<double> firstJacDir(nDofs, 0.0);
			std::vector<double> secondJacDir(nDofs, 0.0);
			std::vector<double> res(nDofs, 0.0);

			unit->residualWithJacobian(simTime, simState, res.data(), noAdParams, tls);
			unit->multiplyWithJacobian(simTime, simState, dir.data(), 1.0, 0.0, firstJacDir.data());

			// The Jacobian at a given state does not depend on how often it has been computed
			unit->residualWithJacobian(simTime, simState, res.data(), noAdParams, tls);
			unit->multiplyWithJacobian(simTime, simState, dir.data(), 1.0, 0.0, secondJacDir.data());

			for (unsigned int dof = 0; dof < nDofs; ++dof)
				CHECK(secondJacDir[dof] == cadet::test::makeApprox(firstJacDir[dof], 1e-14, 1e-14));

			mb->destroyUnitOperation(unit);
			destroyModelBuilder(mb);
		}
	}
}

namespace
{
	/**
	 * @brief Creates an MCT with the reaction A <-> B in rapid equilibrium in the bulk liquid
	 * @details The equilibrium of the mass action law reads c_B = 2 c_A, so the conserved moiety
	 *          c_A + c_B = 3 of INIT_C = (2.7, 0.3) is split into c = (1, 2).
	 *          With two channels, the second channel flows backwards if @p opposingFlow is set.
	 */
	cadet::JsonParameterProvider createMCTWithBulkLiquidEquilibrium(unsigned int nChannel, bool opposingFlow, const std::string& linearSolver = "")
	{
		nlohmann::json config;
		config["UNIT_TYPE"] = "MULTICHANNEL";
		config["NCOMP"] = 2;
		config["COL_DISPERSION"] = 1e-4;
		config["NCHANNEL"] = nChannel;
		config["BED_LENGTH"] = 1.0;
		config["INIT_C"] = {2.7, 0.3};

		if (nChannel == 1)
		{
			config["EXCHANGE_MATRIX"] = {0.0, 0.0};
			config["CHANNEL_CROSS_SECTION_AREAS"] = {1.0};
			config["FLOW_DIRECTION"] = {opposingFlow ? -1.0 : 1.0};
		}
		else
		{
			config["EXCHANGE_MATRIX"] = {0.0, 0.0, 0.01, 0.02, 0.03, 0.01, 0.0, 0.0};
			config["CHANNEL_CROSS_SECTION_AREAS"] = {1.0, 1.0};
			config["FLOW_DIRECTION"] = {1.0, opposingFlow ? -1.0 : 1.0};
		}

		nlohmann::json disc;
		disc["NCOL"] = 8;
		disc["USE_ANALYTIC_JACOBIAN"] = true;
		if (!linearSolver.empty())
			disc["LINEAR_SOLVER_BULK"] = linearSolver;
		disc["weno"]["WENO_ORDER"] = 3;
		disc["weno"]["BOUNDARY_MODEL"] = 0;
		disc["weno"]["WENO_EPS"] = 1e-10;
		config["discretization"] = disc;

		config["NREAC_LIQUID"] = 1;
		config["liquid_reaction_000"]["TYPE"] = "MASS_ACTION_LAW";
		config["liquid_reaction_000"]["MAL_KFWD"] = {2.0};
		config["liquid_reaction_000"]["MAL_KBWD"] = {1.0};
		config["liquid_reaction_000"]["MAL_STOICHIOMETRY"] = {-1.0, 1.0};
		config["liquid_reaction_000"]["IS_KINETIC"] = {0};

		return cadet::JsonParameterProvider(config);
	}
}

TEST_CASE("MCT liquid equilibrium MAL Jacobian vs AD", "[MCT],[MassActionLaw],[ReactionModel],[Jacobian],[AD],[CI],[ConservedMoieties]")
{
	for (int opposingFlow = 0; opposingFlow < 2; ++opposingFlow)
	{
		SECTION(opposingFlow ? "Opposing flow" : "Forward flow")
		{
			cadet::JsonParameterProvider jpp = createMCTWithBulkLiquidEquilibrium(2, opposingFlow);
			cadet::test::column::testJacobianAD(jpp, std::numeric_limits<float>::epsilon(), std::numeric_limits<float>::epsilon() * 100.0, {1.0, 1.0});
		}
	}
}

TEST_CASE("MCT liquid equilibrium MAL Jacobian vs FD", "[MCT],[MassActionLaw],[ReactionModel],[Jacobian],[FD],[Inlet],[CI],[ConservedMoieties]")
{
	for (int opposingFlow = 0; opposingFlow < 2; ++opposingFlow)
	{
		SECTION(opposingFlow ? "Opposing flow" : "Forward flow")
		{
			cadet::JsonParameterProvider jpp = createMCTWithBulkLiquidEquilibrium(2, opposingFlow);
			cadet::IModelBuilder* const mb = cadet::createModelBuilder();
			REQUIRE(nullptr != mb);
			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			std::vector<cadet::active> rates(unit->numInletPorts(), 1.0);
			unit->setFlowRates(rates.data(), rates.data());

			const unsigned int nDofs = unit->numDofs();
			std::vector<double> y(nDofs, 0.0);
			std::vector<double> res(nDofs, 0.0);
			std::vector<double> dir(nDofs, 0.0);
			std::vector<double> colA(nDofs, 0.0);
			std::vector<double> colB(nDofs, 0.0);
			cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, nDofs);

			cadet::util::ThreadLocalStorage tls;
			tls.resize(unit->threadLocalMemorySize());
			const cadet::AdJacobianParams noAdParams{nullptr, nullptr, 0u};
			const cadet::SimulationTime simTime{0.0, 0u};
			unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), nullptr}, noAdParams);
			unit->residualWithJacobian(simTime, {y.data(), nullptr}, res.data(), noAdParams, tls);

			cadet::test::compareJacobianFD(
				[&](double const* lDir, double* lRes) { unit->residual(simTime, {lDir, nullptr}, lRes, tls); },
				[&](double const* lDir, double* lRes) { unit->multiplyWithJacobian(simTime, {y.data(), nullptr}, lDir, 1.0, 0.0, lRes); },
				y.data(), dir.data(), colA.data(), colB.data(), nDofs, 1e-6, 1e-7, 1e-5);

			mb->destroyUnitOperation(unit);
			destroyModelBuilder(mb);
		}
	}
}

TEST_CASE("MCT liquid equilibrium MAL time derivative Jacobian vs FD", "[MCT],[MassActionLaw],[ReactionModel],[Jacobian],[FD],[CI],[ConservedMoieties]")
{
	cadet::JsonParameterProvider jpp = createMCTWithBulkLiquidEquilibrium(2, true);
	cadet::test::unitoperation::testTimeDerivativeJacobianFD(jpp, 1e-6, 0.0, 1e-3);
}

TEST_CASE("MCT liquid equilibrium MAL consistent initialization", "[MCT],[MassActionLaw],[ReactionModel],[ConsistentInit],[CI],[ConservedMoieties]")
{
	for (int opposingFlow = 0; opposingFlow < 2; ++opposingFlow)
	{
		for (int adMode = 0; adMode < 2; ++adMode)
		{
			SECTION(std::string(opposingFlow ? "Opposing flow" : "Forward flow") + ", AD " + (adMode ? "enabled" : "disabled"))
			{
				cadet::JsonParameterProvider jpp = createMCTWithBulkLiquidEquilibrium(2, opposingFlow);
				cadet::IModelBuilder* const mb = cadet::createModelBuilder();
				REQUIRE(nullptr != mb);
				cadet::ad::setDirections(cadet::ad::getMaxDirections());
				cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
				std::vector<cadet::active> rates(unit->numInletPorts(), 1.0);
				unit->setFlowRates(rates.data(), rates.data());

				const unsigned int nComp = unit->numComponents();
				const unsigned int inletDofs = unit->numDofs() - unit->numPureDofs();
				const unsigned int nBlocks = unit->numPureDofs() / nComp;

				std::vector<double> y(unit->numDofs(), 0.0);
				cadet::test::util::populate(y.data(), [](unsigned int idx) { return std::abs(std::sin(idx * 0.13)) + 1e-4; }, unit->numDofs());
				for (unsigned int block = 0; block < nBlocks; ++block)
				{
					y[inletDofs + block * nComp] = 2.7;
					y[inletDofs + block * nComp + 1] = 0.3;
				}

				cadet::test::unitoperation::testConsistentInitialization(unit, adMode > 0, y.data(), 1e-14, 1e-10);

				for (unsigned int block = 0; block < nBlocks; ++block)
				{
					CHECK(y[inletDofs + block * nComp] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
					CHECK(y[inletDofs + block * nComp + 1] == cadet::test::makeApprox(2.0, 1e-12, 1e-12));
				}

				mb->destroyUnitOperation(unit);
				destroyModelBuilder(mb);
			}
		}
	}
}

TEST_CASE("MCT liquid equilibrium MAL initial concentration sensitivity", "[MCT],[MassActionLaw],[ReactionModel],[Sensitivity],[ConsistentInit],[CI],[ConservedMoieties]")
{
	for (int opposingFlow = 0; opposingFlow < 2; ++opposingFlow)
	{
		SECTION(opposingFlow ? "Opposing flow" : "Forward flow")
		{
			cadet::JsonParameterProvider jpp = createMCTWithBulkLiquidEquilibrium(2, opposingFlow);
			cadet::IModelBuilder* const mb = cadet::createModelBuilder();
			REQUIRE(nullptr != mb);
			cadet::ad::setDirections(cadet::ad::getMaxDirections());
			cadet::IUnitOperation* const unit = cadet::test::unitoperation::createAndConfigureUnit(jpp, *mb);
			REQUIRE(unit->setSensitiveParameter(cadet::makeParamId("INIT_C", 0, 0, cadet::ParTypeIndep, cadet::BoundStateIndep, cadet::ReactionIndep, cadet::SectionIndep), 0, 1.0));
			REQUIRE(unit->numSensParams() == 1);
			std::vector<cadet::active> rates(unit->numInletPorts(), 1.0);
			unit->setFlowRates(rates.data(), rates.data());

			const unsigned int nDofs = unit->numDofs();
			std::vector<double> y(nDofs, 0.0);
			std::vector<double> yDot(nDofs, 0.0);
			std::vector<cadet::active> adRes(nDofs);
			const cadet::AdJacobianParams adParams{adRes.data(), nullptr, 1u};
			unit->prepareADvectors(adParams);
			unit->readInitialCondition(jpp);
			unit->applyInitialCondition(cadet::SimulationState{y.data(), yDot.data()});

			cadet::util::ThreadLocalStorage tls;
			tls.resize(unit->threadLocalMemorySize());
			const cadet::SimulationTime simTime{0.0, 0u};
			unit->notifyDiscontinuousSectionTransition(0.0, 0u, {y.data(), yDot.data()}, adParams);
			unit->consistentInitialState(simTime, y.data(), adParams, 1e-14, tls);
			unit->residualWithJacobian(simTime, {y.data(), nullptr}, yDot.data(), adParams, tls);
			unit->consistentInitialTimeDerivative(simTime, y.data(), yDot.data(), tls);
			unit->residualSensFwdWithJacobian(simTime, {y.data(), yDot.data()}, adParams, tls);

			std::vector<double> sensY(nDofs, 0.0);
			std::vector<double> sensYdot(nDofs, 0.0);
			std::vector<double*> sensYPtr{sensY.data()};
			std::vector<double*> sensYdotPtr{sensYdot.data()};
			unit->initializeSensitivityStates(sensYPtr);
			unit->consistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls);

			// Raising INIT_C of the first component raises the conserved moiety by one, which the
			// equilibrium c_B = 2 c_A splits into (1/3, 2/3)
			const unsigned int nComp = unit->numComponents();
			const unsigned int inletDofs = nDofs - unit->numPureDofs();
			for (unsigned int block = 0; block < unit->numPureDofs() / nComp; ++block)
			{
				CHECK(y[inletDofs + block * nComp] == cadet::test::makeApprox(1.0, 1e-12, 1e-12));
				CHECK(sensY[inletDofs + block * nComp] == cadet::test::makeApprox(1.0 / 3.0, 1e-11, 1e-11));
				CHECK(sensY[inletDofs + block * nComp + 1] == cadet::test::makeApprox(2.0 / 3.0, 1e-11, 1e-11));
			}

			// The initialized sensitivities have to satisfy the sensitivity system
			std::vector<double> sensRes(nDofs, 0.0);
			std::vector<const double*> sensYConst{sensY.data()};
			std::vector<const double*> sensYdotConst{sensYdot.data()};
			std::vector<double*> sensResPtr{sensRes.data()};
			std::vector<double> tmp1(nDofs, 0.0);
			std::vector<double> tmp2(nDofs, 0.0);
			std::vector<double> tmp3(nDofs, 0.0);
			unit->residualSensFwdAdOnly(simTime, {y.data(), yDot.data()}, adRes.data(), tls);
			unit->residualSensFwdCombine(simTime, {y.data(), yDot.data()}, sensYConst, sensYdotConst, sensResPtr, adRes.data(), tmp1.data(), tmp2.data(), tmp3.data());
			CHECK(cadet::linalg::linfNorm(sensRes.data() + inletDofs, nDofs - inletDofs) <= 1e-10);

			CHECK_THROWS_AS(unit->leanConsistentInitialSensitivity(simTime, {y.data(), yDot.data()}, sensYPtr, sensYdotPtr, adRes.data(), tls), cadet::InvalidParameterException);

			mb->destroyUnitOperation(unit);
			destroyModelBuilder(mb);
		}
	}
}
