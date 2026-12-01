// Copyright 2010-2025 Google LLC
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include <cstdint>
#include <string>
#include <vector>

#include "google/protobuf/text_format.h"
#include "gtest/gtest.h"
#include "ortools/sat/continuous_presolve.h"
#include "ortools/sat/cp_model.pb.h"

namespace operations_research::sat {
namespace {

CpModelProto ParseLookup(const std::string& text) {
  CpModelProto model;
  EXPECT_TRUE(google::protobuf::TextFormat::ParseFromString(text, &model));
  return model;
}

std::vector<double> LookupRealBounds(const CpModelProto& model, int var) {
  const auto& b = model.variables(var).real_domain().intervals();
  return {b.begin(), b.end()};
}

TEST(ContinuousLookupTest, PositiveTableKeepsIndividualSupportsInBothFormats) {
  for (const std::string args :
       {"vars: [0,1]", "exprs { vars:0 coeffs:1 } exprs { vars:1 coeffs:1 }"}) {
    const auto input = ParseLookup(
        "variables { real_domain { intervals: [-1,3] } } variables { "
        "domain:[2,2] }"
        "constraints { table { " +
        args + " values: [0,2, 1,2, 2,3] } }");
    const auto result = PresolveContinuousCpModel(input);
    ASSERT_TRUE(result.ok()) << result.status();
    ASSERT_FALSE(result->infeasible);
    EXPECT_EQ(LookupRealBounds(result->model, 0),
              (std::vector<double>{0, 0, 1, 1}));
    EXPECT_EQ(input.constraints(0).SerializeAsString(),
              result->model.constraints(0).SerializeAsString());
  }
}

TEST(ContinuousLookupTest, TableTracksRepeatedColumnsAndAffineImages) {
  auto input = ParseLookup(R"pb(
    variables { real_domain { intervals: [ 0, 4 ] } }
    constraints {
      table {
        exprs { vars: 0 coeffs: 2 offset: 1 }
        exprs { vars: 0 coeffs: 2 offset: 1 }
        values: [ 2, 3, 4, 4 ]
      }
    }
  )pb");
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(LookupRealBounds(result->model, 0),
            (std::vector<double>{1.5, 1.5}));
  input.mutable_constraints(0)->mutable_table()->set_values(3, 5);
  const auto contradiction = PresolveContinuousCpModel(input);
  ASSERT_TRUE(contradiction.ok()) << contradiction.status();
  EXPECT_TRUE(contradiction->infeasible);
}

TEST(ContinuousLookupTest, NegativeTableOnlyCutsRepresentablePointComponents) {
  const std::string head = R"pb(
    variables { real_domain { intervals: [ 1, 1, 2, 4 ] } }
    constraints {
      table {
        negated: true
        vars: [ 0, 0 ]
        values: [ 1, 1, 3, 3 ]
      }
    }
  )pb";
  auto model = ParseLookup(head);
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(LookupRealBounds(result->model, 0), (std::vector<double>{2, 4}));
  model.mutable_variables(0)->mutable_real_domain()->clear_intervals();
  model.mutable_variables(0)->mutable_real_domain()->add_intervals(3);
  model.mutable_variables(0)->mutable_real_domain()->add_intervals(3);
  const auto contradiction = PresolveContinuousCpModel(model);
  ASSERT_TRUE(contradiction.ok()) << contradiction.status();
  EXPECT_TRUE(contradiction->infeasible);
}

TEST(ContinuousLookupTest, LargeIntegerLabelIsNotARealSingletonAtRoundedValue) {
  auto model = ParseLookup(R"pb(
    variables {
      real_domain { intervals: [ 9007199254740992, 9007199254740992 ] }
    }
    constraints {
      table {
        vars: [ 0 ]
        values: [ 9007199254740993 ]
      }
    }
  )pb");
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  EXPECT_TRUE(result->infeasible);
  model.mutable_constraints(0)->mutable_table()->set_negated(true);
  const auto forbids_other = PresolveContinuousCpModel(model);
  ASSERT_TRUE(forbids_other.ok()) << forbids_other.status();
  EXPECT_FALSE(forbids_other->infeasible);
}

TEST(ContinuousLookupTest, ElementRemovesUnsupportedIndexAndChannelsBack) {
  for (const std::string args :
       {"index:0 target:1 vars:[2,3]",
        "linear_index { vars:0 coeffs:1 } linear_target {vars:1 coeffs:1} "
        "exprs {vars:2 coeffs:1} exprs {vars:3 coeffs:1}"}) {
    const auto model = ParseLookup(
        "variables {domain:[0,2]} variables {real_domain "
        "{intervals:[1.25,1.5]}} "
        "variables {real_domain {intervals:[0,1]}} variables {real_domain "
        "{intervals:[1,3]}} "
        "constraints {element {" +
        args + "}}");
    const auto result = PresolveContinuousCpModel(model);
    ASSERT_TRUE(result.ok()) << result.status();
    ASSERT_FALSE(result->infeasible);
    ASSERT_EQ(result->model.variables(0).domain_size(), 2);
    EXPECT_EQ(result->model.variables(0).domain(0), 1);
    EXPECT_EQ(result->model.variables(0).domain(1), 1);
    EXPECT_EQ(LookupRealBounds(result->model, 3),
              (std::vector<double>{1.25, 1.5}));
  }
}

TEST(ContinuousLookupTest, AllDifferentRemovesSingletonsAndDetectsAliases) {
  auto model = ParseLookup(R"pb(
    variables { real_domain { intervals: [ 0, 0, 1, 1 ] } }
    variables { domain: [ 1, 1 ] }
    constraints {
      all_diff {
        exprs { vars: 0 coeffs: 1 }
        exprs { vars: 1 coeffs: 1 }
      }
    }
  )pb");
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(LookupRealBounds(result->model, 0), (std::vector<double>{0, 0}));
  model.mutable_constraints(0)->mutable_all_diff()->mutable_exprs(1)->set_vars(
      0, 0);
  const auto contradiction = PresolveContinuousCpModel(model);
  ASSERT_TRUE(contradiction.ok()) << contradiction.status();
  EXPECT_TRUE(contradiction->infeasible);
}

TEST(ContinuousLookupTest,
     NonRepresentableIntegerPointRemainsInsideRealInterval) {
  auto input = ParseLookup(R"pb(
    variables {
      real_domain { intervals: [ 9007199254740992, 9007199254740994 ] }
    }
    constraints {
      table {
        vars: [ 0 ]
        values: [ 9007199254740993 ]
      }
    }
  )pb");
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(LookupRealBounds(result->model, 0),
            (std::vector<double>{0x1p53, 0x1p53 + 2}));
  EXPECT_EQ(result->model.constraints(0).table().values(0),
            (int64_t{1} << 53) + 1);
}

}  // namespace
}  // namespace operations_research::sat
