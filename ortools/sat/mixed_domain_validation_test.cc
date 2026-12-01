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

#include <string>

#include "gtest/gtest.h"
#include "ortools/base/parse_test_proto.h"
#include "ortools/sat/cp_model.pb.h"
#include "ortools/sat/cp_model_checker.h"
#include "ortools/sat/cp_model_utils.h"
#include "ortools/sat/sat_parameters.pb.h"

namespace operations_research::sat {
namespace {

using ::google::protobuf::contrib::parse_proto::ParseTestProto;

// x and y are continuous and z is an integer Boolean; refer to their actual
// proto indices to exercise mixed position validation, including negative lits.
CpModelProto ModelWith(const std::string& fields) {
  return ParseTestProto(std::string(R"pb(
                          variables {
                            name: "x"
                            real_domain { intervals: [ 0.25, 2 ] }
                          }
                          variables {
                            name: "y"
                            real_domain { intervals: [ -1, 2 ] }
                          }
                          variables {
                            name: "z"
                            domain: [ 0, 1 ]
                          }
                        )pb") +
                        fields);
}

TEST(MixedDomainValidationTest, NumericConstraintsAndGuardKeepOriginalIds) {
  for (const char* row :
       {"all_diff { exprs {vars: 0 coeffs: 1} exprs {vars: 2 coeffs: 1} }",
        "element { index: 2 target: 0 vars: [1,2] }",
        "element { linear_index {vars: 2 coeffs: 1} linear_target {vars: 1 "
        "coeffs: 1} exprs {vars: 0 coeffs: 1} }",
        "int_prod { target {vars: 0 coeffs: 1} exprs {vars: 1 coeffs: 2} exprs "
        "{offset: 3} }",
        "table { vars: [0,2] values: [1,0] negated: true }",
        "table { exprs {vars: 0 coeffs: 1} values: [1] }",
        "reservoir { max_level: 2 time_exprs {vars: 1 coeffs: 1} level_changes "
        "{vars: 0 coeffs: 1} active_literals: 2 }",
        "routes { tails: [0,1] heads: [1,0] literals: [2,2] dimensions {exprs "
        "{vars: 0 coeffs: 1} exprs {offset: 0}} }"}) {
    SCOPED_TRACE(row);
    const auto model = ModelWith(
        std::string("constraints { enforcement_literal: -3 ") + row + " }");
    const auto wire = model.SerializeAsString();
    EXPECT_TRUE(HasContinuousDomain(model));
    EXPECT_EQ(ValidateMixedCpModel(model), "");
    EXPECT_EQ(model.SerializeAsString(), wire);
    EXPECT_EQ(ValidateCpModel(model), "");
  }
}

TEST(MixedDomainValidationTest,
     PublicValidationAndSearchInputRespectVariableRoles) {
  const auto model = ModelWith(
      "constraints {linear { vars: [0,2] coeffs: [1,1] "
      "real_domain {intervals: [0.5,0.5]} }}");
  SatParameters params;
  EXPECT_EQ(ValidateCpModel(model), "");
  EXPECT_FALSE(ValidateInputCpModel(params, model).empty());
  params.set_stop_after_presolve(true);
  EXPECT_EQ(ValidateInputCpModel(params, model), "");
  auto invalid = model;
  invalid.mutable_constraints(0)->add_enforcement_literal(0);
  EXPECT_FALSE(ValidateCpModel(invalid).empty());
  EXPECT_FALSE(ValidateInputCpModel(params, invalid).empty());
}

TEST(MixedDomainValidationTest,
     PresolveInputUsesTheCallersFloatingObjectiveLimit) {
  const auto model = ModelWith(
      "floating_point_objective { vars: [0,2] "
      "coeffs: [-3.5,1.5] }");
  SatParameters params;
  params.set_stop_after_presolve(true);
  EXPECT_EQ(ValidateCpModel(model), "");
  params.set_mip_max_valid_magnitude(3.0);
  EXPECT_NE(ValidateInputCpModel(params, model).find("mip_max_valid_magnitude"),
            std::string::npos);
  params.set_mip_max_valid_magnitude(3.5);
  EXPECT_EQ(ValidateInputCpModel(params, model), "");
}

TEST(MixedDomainValidationTest, PostsolveValidationKeepsIntegerRowChecks) {
  CpModelProto model = ParseTestProto(R"pb(
    variables { domain: [ 0, 1 ] }
    constraints {
      linear {
        vars: 0
        coeffs: 1
        domain: [ 0, 9223372036854775807 ]
      }
    }
  )pb");
  EXPECT_EQ(ValidateCpModel(model), "");
  EXPECT_FALSE(ValidateCpModel(model, /*after_presolve=*/true).empty());
  auto* real = model.add_variables()->mutable_real_domain();
  real->add_intervals(0.25);
  real->add_intervals(0.75);
  EXPECT_EQ(ValidateCpModel(model), "");
  EXPECT_FALSE(ValidateCpModel(model, /*after_presolve=*/true).empty());
}

TEST(MixedDomainValidationTest, SchedulingKeepsOriginalIntervalReferences) {
  const auto model = ModelWith(R"pb(
    constraints {
      interval {
        start { vars: 1 coeffs: 1 }
        end { vars: 0 coeffs: 1 }
        size { vars: 0 coeffs: 1 }
      }
    }
    constraints { no_overlap { intervals: 0 } }
    constraints { no_overlap_2d { x_intervals: 0 y_intervals: 0 } }
    constraints {
      cumulative {
        intervals: 0
        capacity { vars: 1 coeffs: 1 }
        demands { vars: 0 coeffs: 1 }
      }
    }
  )pb");
  EXPECT_EQ(ValidateMixedCpModel(model), "");
  auto invalid = model;
  invalid.mutable_constraints(1)->mutable_no_overlap()->set_intervals(0, 2);
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
  invalid = model;
  invalid.mutable_constraints(3)
      ->mutable_cumulative()
      ->mutable_demands(0)
      ->set_vars(0, 1);
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
  invalid = model;
  invalid.mutable_constraints(0)->mutable_interval()->clear_size();
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
}

TEST(MixedDomainValidationTest,
     SchedulingNonnegativityUsesExactInt64Coefficient) {
  auto model = ModelWith(R"pb(
    constraints {
      interval {
        start {}
        end {}
        size { vars: 0 coeffs: 9007199254740993 offset: -9007199254740993 }
      }
    }
  )pb");
  auto* bounds =
      model.mutable_variables(0)->mutable_real_domain()->mutable_intervals();
  bounds->Set(0, 1.0);
  EXPECT_EQ(ValidateMixedCpModel(model), "");
  model.mutable_constraints(0)->mutable_interval()->mutable_size()->set_offset(
      -9007199254740994);
  EXPECT_FALSE(ValidateMixedCpModel(model).empty());
  model.mutable_constraints(0)->add_enforcement_literal(2);
  EXPECT_EQ(ValidateMixedCpModel(model), "");
}

TEST(MixedDomainValidationTest, DiscretePositionsRejectContinuousVariables) {
  for (const char* row :
       {"bool_and { literals:0 }", "bool_xor { literals:-1 }",
        "at_most_one {literals:0}", "exactly_one {literals:0}",
        "int_div { target {vars:0 coeffs:1} exprs {offset:4} exprs {offset:2} "
        "}",
        "int_mod { target {} exprs {vars:1 coeffs:1} exprs {offset:2} }",
        "automaton {vars:0 final_states:0}", "inverse {f_direct:0 f_inverse:1}",
        "element {index:0 target:1 vars:2}",
        "element {linear_index {vars:1 coeffs:1} linear_target {} exprs {} }",
        "circuit {tails:0 heads:0 literals:0}", "reservoir {active_literals:0}",
        "enforcement_literal:-1 linear {vars:1 coeffs:1 "
        "real_domain{intervals:[0,1]}}",
        "all_diff {exprs {vars:[0,9] coeffs:[1,1]}}",
        "routes {tails:0 heads:0 literals:2 dimensions {exprs {vars:99 "
        "coeffs:1}}}"}) {
    SCOPED_TRACE(row);
    const auto model = ModelWith(std::string("constraints {") + row + "}");
    EXPECT_FALSE(ValidateMixedCpModel(model).empty());
  }
}

TEST(MixedDomainValidationTest, ObjectivesHintsAndStrategiesArePreserved) {
  const auto model = ModelWith(R"pb(
    floating_point_objective {
      vars: [ 0, 2 ]
      coeffs: [ 1.5, -2.0 ]
      offset: 0.25
      maximize: true
    }
    solution_hint { vars: 2 values: 1 real_vars: 0 real_values: 0.75 }
    search_strategy {
      exprs { vars: 1 coeffs: 1 }
      domain_reduction_strategy: SELECT_LOWER_HALF
    }
    assumptions: -3
    symmetry {
      permutations {
        support: [ 0, 1 ]
        cycle_sizes: 2
      }
      orbitopes {
        num_rows: 1
        num_cols: 2
        entries: [ 0, 1 ]
      }
    }
  )pb");
  const auto bytes = model.SerializeAsString();
  EXPECT_EQ(ValidateMixedCpModel(model), "");
  EXPECT_EQ(model.SerializeAsString(), bytes);
  auto invalid = model;
  invalid.mutable_solution_hint()->set_real_vars(0, 2);
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
  invalid = model;
  invalid.mutable_symmetry()->mutable_permutations(0)->set_support(1, 2);
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
  invalid = model;
  invalid.mutable_objective()->add_vars(0);
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
  invalid = model;
  invalid.set_assumptions(0, 0);
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
}

TEST(MixedDomainValidationTest,
     RealHintsTriggerMixedDispatchWithoutAnyRealVariable) {
  const CpModelProto invalid = ParseTestProto(R"pb(
    variables { domain: [ 0, 1 ] }
    solution_hint { real_vars: 0 real_values: 0.5 }
  )pb");
  EXPECT_TRUE(HasContinuousDomain(invalid));
  EXPECT_FALSE(ValidateMixedCpModel(invalid).empty());
  EXPECT_FALSE(ValidateCpModel(invalid).empty());
}

TEST(MixedDomainValidationTest,
     IntegerCoefficientsInARealObjectiveRemainExact) {
  auto model =
      ModelWith("objective {vars:0 coeffs:9007199254740993 scaling_factor:-1}");
  EXPECT_EQ(ValidateMixedCpModel(model), "");
  model.mutable_objective()->add_domain(0);
  model.mutable_objective()->add_domain(5);
  EXPECT_FALSE(ValidateMixedCpModel(model).empty());
}

}  // namespace
}  // namespace operations_research::sat
