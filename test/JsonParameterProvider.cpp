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

#include <string>
#include <utility>

#include "common/JsonParameterProvider.hpp"

namespace
{
	const char* const nestedDocument = R"json({ "outer": { "inner": { "VALUE": 1.0 } } })json";
}

TEST_CASE("JsonParameterProvider copy is independent of its source", "[JsonParameterProvider],[CI]")
{
	cadet::JsonParameterProvider src(nestedDocument);
	src.pushScope("outer");
	src.pushScope("inner");

	cadet::JsonParameterProvider cpy(src);

	// The open scopes of the copy have to point into its own document, or both providers write
	// into the document of the source and neither of them reads what it has written
	cpy.set("VALUE", 2.0);

	CHECK(cpy.getDouble("VALUE") == 2.0);
	CHECK(src.getDouble("VALUE") == 1.0);

	cadet::JsonParameterProvider assigned(nestedDocument);
	assigned = src;
	assigned.set("VALUE", 3.0);

	CHECK(assigned.getDouble("VALUE") == 3.0);
	CHECK(src.getDouble("VALUE") == 1.0);
}

TEST_CASE("JsonParameterProvider copy outlives its source", "[JsonParameterProvider],[CI]")
{
	cadet::JsonParameterProvider* src = new cadet::JsonParameterProvider(nestedDocument);
	src->pushScope("outer");
	src->pushScope("inner");

	cadet::JsonParameterProvider cpy(*src);

	delete src;

	CHECK(cpy.getDouble("VALUE") == 1.0);
}

TEST_CASE("JsonParameterProvider move keeps the open scopes", "[JsonParameterProvider],[CI]")
{
	cadet::JsonParameterProvider src(nestedDocument);
	src.pushScope("outer");
	src.pushScope("inner");

	cadet::JsonParameterProvider moved(std::move(src));
	CHECK(moved.getDouble("VALUE") == 1.0);

	cadet::JsonParameterProvider other(nestedDocument);
	other.pushScope("outer");

	cadet::JsonParameterProvider assigned(nestedDocument);
	assigned = std::move(other);

	CHECK(assigned.exists("inner"));
}
