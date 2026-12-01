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

#include "ortools/sat/continuous_presolve.h"

#include <algorithm>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <utility>
#include <vector>

#include "gtest/gtest.h"
#include "ortools/sat/cp_model.pb.h"
#include "ortools/sat/cp_model_checker.h"

namespace operations_research::sat {
namespace {

int AddReal(CpModelProto* model, std::initializer_list<double> intervals) {
  auto* domain = model->add_variables()->mutable_real_domain();
  for (const double endpoint : intervals) domain->add_intervals(endpoint);
  return model->variables_size() - 1;
}

int AddInteger(CpModelProto* model, int64_t lb, int64_t ub) {
  auto* var = model->add_variables();
  var->add_domain(lb);
  var->add_domain(ub);
  return model->variables_size() - 1;
}

LinearConstraintProto* AddLinear(
    CpModelProto* model, std::initializer_list<std::pair<int, int64_t>> terms) {
  auto* row = model->add_constraints()->mutable_linear();
  for (const auto& [var, coeff] : terms) {
    row->add_vars(var);
    row->add_coeffs(coeff);
  }
  return row;
}

void SetRealBounds(LinearConstraintProto* row, double lb, double ub) {
  row->mutable_real_domain()->add_intervals(lb);
  row->mutable_real_domain()->add_intervals(ub);
}

void AddMaximum(CpModelProto* model, int target, int x, int y) {
  auto* maximum = model->add_constraints()->mutable_lin_max();
  maximum->mutable_target()->add_vars(target);
  maximum->mutable_target()->add_coeffs(1);
  for (const int var : {x, y}) {
    auto* arg = maximum->add_exprs();
    arg->add_vars(var);
    arg->add_coeffs(1);
  }
}

std::vector<double> RealBounds(const CpModelProto& model, int var) {
  const auto& intervals = model.variables(var).real_domain().intervals();
  return {intervals.begin(), intervals.end()};
}

template <typename Endpoints, typename Number>
bool Contains(const Endpoints& intervals, Number value) {
  for (int i = 0; i + 1 < intervals.size(); i += 2) {
    if (intervals[i] <= value && value <= intervals[i + 1]) return true;
  }
  return false;
}

template <typename Endpoints>
bool IsSubsetOf(const Endpoints& reduced, const Endpoints& original) {
  int j = 0;
  for (int i = 0; i + 1 < reduced.size(); i += 2) {
    while (j < original.size() && original[j + 1] < reduced[i]) j += 2;
    if (j == original.size() || reduced[i] < original[j] ||
        reduced[i + 1] > original[j + 1]) {
      return false;
    }
  }
  return true;
}

// As long as the residual constraints are retained, equivalence follows from
// preserving all feasible assignments and never widening any variable domain.
void ExpectRowsRetained(const CpModelProto& before, const CpModelProto& after) {
  ASSERT_EQ(after.constraints_size(), before.constraints_size());
  for (int i = 0; i < before.constraints_size(); ++i) {
    EXPECT_EQ(after.constraints(i).SerializeAsString(),
              before.constraints(i).SerializeAsString());
  }
}

TEST(ContinuousPresolveTest, ProjectsUnscaledObjectiveActivityAndRetainsHoles) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 10});
  const int z = AddInteger(&input, 1, 1);
  const int y = AddReal(&input, {0, 10});
  SetRealBounds(AddLinear(&input, {{x, 1}, {y, -1}}), 0, 0);
  auto* obj = input.mutable_objective();
  obj->add_vars(x);
  obj->add_coeffs(2);
  obj->add_vars(z);
  obj->add_coeffs(1);
  for (double endpoint : {2.0, 2.0, 6.0, 6.0}) {
    obj->mutable_real_domain()->add_intervals(endpoint);
  }
  obj->set_scaling_factor(-3);
  obj->set_offset(100);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x),
            (std::vector<double>{0.5, 0.5, 2.5, 2.5}));
  EXPECT_EQ(RealBounds(result->model, y), (std::vector<double>{0.5, 2.5}));
  ExpectRowsRetained(input, result->model);
  EXPECT_EQ(result->model.objective().SerializeAsString(),
            obj->SerializeAsString());
}

TEST(ContinuousPresolveTest, RevisitsObjectiveAfterRowContractsAVariable) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 1});
  const int y = AddReal(&input, {0, 1});
  SetRealBounds(AddLinear(&input, {{y, 1}}), 0.5, 0.5);
  auto* obj = input.mutable_objective();
  for (const int v : {x, y}) {
    obj->add_vars(v);
    obj->add_coeffs(1);
  }
  obj->mutable_real_domain()->add_intervals(1.25);
  obj->mutable_real_domain()->add_intervals(1.25);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x), (std::vector<double>{0.75, 0.75}));
}

TEST(ContinuousPresolveTest, RealObjectiveDomainAloneRoutesAnIntegerVariable) {
  CpModelProto input;
  const int x = AddInteger(&input, 0, 9);
  auto* obj = input.mutable_objective();
  obj->add_vars(x);
  obj->add_coeffs(1);
  obj->mutable_real_domain()->add_intervals(0.5);
  obj->mutable_real_domain()->add_intervals(2.5);
  EXPECT_TRUE(ValidateCpModel(input).empty());
  EXPECT_TRUE(ValidateMixedCpModel(input).empty());
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  const auto& reduced = result->model.variables(x).domain();
  ASSERT_EQ(reduced.size(), 2);
  EXPECT_EQ(reduced[0], 1);
  EXPECT_EQ(reduced[1], 2);
  obj->add_domain(1);
  obj->add_domain(2);
  EXPECT_FALSE(ValidateMixedCpModel(input).empty());
  obj->clear_domain();
  obj->set_integer_before_offset(1);
  EXPECT_FALSE(ValidateMixedCpModel(input).empty());
  obj->clear_integer_before_offset();
  obj->mutable_real_domain()->add_intervals(3.0);
  EXPECT_FALSE(ValidateMixedCpModel(input).empty());
}

TEST(ContinuousPresolveTest, EmptyObjectiveDomainDiffersFromAbsentDomain) {
  CpModelProto input;
  auto* obj = input.mutable_objective();
  obj->set_offset(4);
  obj->mutable_real_domain();
  EXPECT_TRUE(ValidateMixedCpModel(input).empty());
  const auto impossible = PresolveContinuousCpModel(input);
  ASSERT_TRUE(impossible.ok()) << impossible.status();
  EXPECT_TRUE(impossible->infeasible);
  obj->clear_real_domain();
  const auto unrestricted = PresolveContinuousCpModel(input);
  ASSERT_TRUE(unrestricted.ok()) << unrestricted.status();
  EXPECT_FALSE(unrestricted->infeasible);
  obj->mutable_real_domain()->add_intervals(4);
  obj->mutable_real_domain()->add_intervals(4);
  const auto shifted = PresolveContinuousCpModel(input);
  ASSERT_TRUE(shifted.ok()) << shifted.status();
  EXPECT_TRUE(shifted->infeasible);
}

TEST(ContinuousPresolveTest, SameEqualityDistinguishesRealAndInteger) {
  CpModelProto input;
  int x = AddReal(&input, {0, 1});
  SetRealBounds(AddLinear(&input, {{x, 2}}), 1, 1);
  const auto real_result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(real_result.ok()) << real_result.status();
  ASSERT_FALSE(real_result->infeasible);
  EXPECT_EQ(RealBounds(real_result->model, x), (std::vector<double>{0.5, 0.5}));

  CpModelProto integer_input;
  x = AddInteger(&integer_input, 0, 1);
  auto* row = AddLinear(&integer_input, {{x, 2}});
  row->add_domain(1);
  row->add_domain(1);
  const auto integer_result = PresolveContinuousCpModel(integer_input);
  ASSERT_TRUE(integer_result.ok()) << integer_result.status();
  EXPECT_TRUE(integer_result->infeasible);
  EXPECT_TRUE(ValidateCpModel(integer_input).empty());
}

TEST(ContinuousPresolveTest, MixedRowPropagatesBackToTheRealVariable) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 1});
  const int z = AddInteger(&input, 0, 3);
  SetRealBounds(AddLinear(&input, {{x, 1}, {z, 1}}), 2.5, 2.5);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x), (std::vector<double>{0.5, 0.5}));
  const auto& integers = result->model.variables(z).domain();
  ASSERT_EQ(integers.size(), 2);
  EXPECT_EQ(integers[0], 2);
  EXPECT_EQ(integers[1], 2);
}

TEST(ContinuousPresolveTest, IntersectsTheOriginalUnion) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 1, 2, 3});
  SetRealBounds(AddLinear(&input, {{x, 1}}), 0.5, 2.5);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x),
            (std::vector<double>{0.5, 1, 2, 2.5}));

  SetRealBounds(AddLinear(&input, {{x, 1}}), 1.5, 1.5);
  const auto contradiction = PresolveContinuousCpModel(input);
  ASSERT_TRUE(contradiction.ok()) << contradiction.status();
  EXPECT_TRUE(contradiction->infeasible);
}

TEST(ContinuousPresolveTest, ProjectsHolesAndUnboundedEndsFromRealRow) {
  const double inf = std::numeric_limits<double>::infinity();
  CpModelProto input;
  const int x = AddReal(&input, {-inf, inf});
  auto* rhs = AddLinear(&input, {{x, 2}})->mutable_real_domain();
  for (const double bound : {-inf, -3.0, 5.0, inf}) rhs->add_intervals(bound);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x),
            (std::vector<double>{-inf, -1.5, 2.5, inf}));
}

TEST(ContinuousPresolveTest, NonDyadicRootRemainsEnclosedWithEqualityPresent) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 1});
  SetRealBounds(AddLinear(&input, {{x, 3}}), 1, 1);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  const auto bounds = RealBounds(result->model, x);
  ASSERT_EQ(bounds.size(), 2);
  // The adjacent binary64 numbers bracketing 1/3, written exactly in hex.
  EXPECT_LE(bounds[0], 0x1.5555555555555p-2);
  EXPECT_GE(bounds[1], 0x1.5555555555556p-2);
  EXPECT_GT(bounds[0], 0.25);
  EXPECT_LT(bounds[1], 0.5);
  ExpectRowsRetained(input, result->model);
}

TEST(ContinuousPresolveTest, PreservesFeasibilityBeyondExactDoubleIntegers) {
  CpModelProto input;
  const int64_t base = int64_t{1} << 53;
  const int x = AddReal(&input, {0, 2});
  const int z = AddInteger(&input, base + 1, base + 1);
  // z is not exactly representable by a double. The exact solution is x=1.
  const double rhs = -static_cast<double>(base);
  SetRealBounds(AddLinear(&input, {{x, 1}, {z, -1}}), rhs, rhs);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_TRUE(
      Contains(result->model.variables(x).real_domain().intervals(), 1.0));
  const auto& integers = result->model.variables(z).domain();
  ASSERT_EQ(integers.size(), 2);
  EXPECT_EQ(integers[0], base + 1);
  EXPECT_EQ(integers[1], base + 1);
}

TEST(ContinuousPresolveTest, MaximumPropagatesAcrossItsArgumentsAndTarget) {
  CpModelProto input;
  const int x = AddReal(&input, {-2, 2});
  const int y = AddReal(&input, {0.75, 1});
  const int t = AddReal(&input, {-1, 1.5});
  AddMaximum(&input, t, x, y);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, t), (std::vector<double>{0.75, 1.5}));
  EXPECT_EQ(RealBounds(result->model, x), (std::vector<double>{-2, 1.5}));
}

TEST(ContinuousPresolveTest, MaximumPropagatesToUniqueAttainingExpression) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 9});
  const int y = AddInteger(&input, 0, 2);
  const int t = AddReal(&input, {3, 4});
  AddMaximum(&input, t, x, y);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x), (std::vector<double>{3, 4}));
}

TEST(ContinuousPresolveTest, UnknownEnforcementLeavesBothBranchesPossible) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 1});
  const int b = AddInteger(&input, 0, 1);
  SetRealBounds(AddLinear(&input, {{x, 1}}), 0.5, 0.5);
  input.mutable_constraints(0)->add_enforcement_literal(b);
  const auto result = PresolveContinuousCpModel(input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x), (std::vector<double>{0, 1}));
  const auto& integers = result->model.variables(b).domain();
  ASSERT_EQ(integers.size(), 2);
  EXPECT_EQ(integers[0], 0);
  EXPECT_EQ(integers[1], 1);
  ExpectRowsRetained(input, result->model);
}

TEST(ContinuousPresolveTest, FailsClosedAtIntegerAndLiteralBoundaries) {
  CpModelProto model;
  const int x = AddReal(&model, {0, 1});
  SetRealBounds(AddLinear(&model, {{x, 1}}), 0, 1);
  EXPECT_TRUE(ValidateCpModel(model).empty());
  model.add_constraints()->mutable_bool_or()->add_literals(x);
  EXPECT_FALSE(PresolveContinuousCpModel(model).ok());
}

TEST(ContinuousPresolveTest, IntegerAutomatonCoexistsWithMixedRows) {
  CpModelProto model;
  const int x = AddReal(&model, {0, 1});
  const int b = AddInteger(&model, 0, 1);
  auto* automaton = model.add_constraints()->mutable_automaton();
  automaton->set_starting_state(0);
  automaton->add_final_states(1);
  automaton->add_transition_tail(0);
  automaton->add_transition_head(1);
  automaton->add_transition_label(1);
  auto* label = automaton->add_exprs();
  label->add_vars(b);
  label->add_coeffs(1);
  SetRealBounds(AddLinear(&model, {{x, 1}, {b, 1}}), 1.5, 1.5);
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(RealBounds(result->model, x), (std::vector<double>{0.5, 0.5}));
  ExpectRowsRetained(model, result->model);

  model.mutable_constraints(0)->mutable_automaton()->mutable_exprs(0)->set_vars(
      0, x);
  EXPECT_FALSE(PresolveContinuousCpModel(model).ok());
}

TEST(ContinuousPresolveTest, InvalidDomainEncodingIsReportedAsInvalidInput) {
  for (const auto& bounds : {
           std::vector<double>{2.0, 1.0},
           std::vector<double>{0.5},
           std::vector<double>{0.0, std::numeric_limits<double>::quiet_NaN()},
       }) {
    CpModelProto input;
    auto* domain = input.add_variables()->mutable_real_domain();
    for (const double bound : bounds) domain->add_intervals(bound);
    EXPECT_FALSE(PresolveContinuousCpModel(input).ok());
  }
}

TEST(ContinuousPresolveTest, ChecksRealRowsAndExpressionsBeforePropagation) {
  CpModelProto input;
  const int x = AddReal(&input, {0, 1});
  const int t = AddInteger(&input, 0, 1);
  AddMaximum(&input, t, x, t);
  input.mutable_constraints(0)
      ->mutable_lin_max()
      ->mutable_exprs(0)
      ->clear_coeffs();
  EXPECT_FALSE(PresolveContinuousCpModel(input).ok());

  CpModelProto integer_input;
  const int z = AddInteger(&integer_input, 0, 1);
  SetRealBounds(AddLinear(&integer_input, {{z, 1}}), 0.5, 1.0);
  EXPECT_TRUE(ValidateCpModel(integer_input).empty());
  const auto result = PresolveContinuousCpModel(integer_input);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  const auto& values = result->model.variables(z).domain();
  ASSERT_EQ(values.size(), 2);
  EXPECT_EQ(values[0], 1);
  EXPECT_EQ(values[1], 1);
}

// For each integer z, a*x+b*z=r forces one dyadic x and t=max(x,z).
// Enumerating z therefore checks all real solutions of each generated model.
// No discretization of a free continuous variable or solver is used.
TEST(ContinuousPresolveTest, GeneratedMixedModelsPreserveEverySolution) {
  int feasible_models = 0;
  int infeasible_models = 0;
  for (const int a : {-2, -1, 1, 2}) {
    for (const int b : {-1, 1}) {
      for (int twice_rhs = -12; twice_rhs <= 12; ++twice_rhs) {
        CpModelProto input;
        const int x = AddReal(&input, {-2, -0.5, 0.25, 2});
        const int z = AddInteger(&input, -2, 2);
        const int t = AddReal(&input, {-0.5, 1.5});
        const double rhs = twice_rhs / 2.0;
        SetRealBounds(AddLinear(&input, {{x, a}, {z, b}}), rhs, rhs);
        AddMaximum(&input, t, x, z);
        SCOPED_TRACE(input.DebugString());
        const auto result = PresolveContinuousCpModel(input);
        ASSERT_TRUE(result.ok()) << result.status();
        bool feasible = false;
        for (int z_value = -2; z_value <= 2; ++z_value) {
          const double x_value = (rhs - b * z_value) / a;
          const double t_value =
              std::max(x_value, static_cast<double>(z_value));
          if (!Contains(input.variables(x).real_domain().intervals(),
                        x_value) ||
              !Contains(input.variables(t).real_domain().intervals(),
                        t_value)) {
            continue;
          }
          feasible = true;
          ASSERT_FALSE(result->infeasible);
          EXPECT_TRUE(Contains(
              result->model.variables(x).real_domain().intervals(), x_value));
          EXPECT_TRUE(Contains(result->model.variables(z).domain(), z_value));
          EXPECT_TRUE(Contains(
              result->model.variables(t).real_domain().intervals(), t_value));
        }
        if (feasible) {
          ++feasible_models;
        } else {
          ++infeasible_models;
        }
        if (!result->infeasible) {
          ExpectRowsRetained(input, result->model);
          for (const int var : {x, t}) {
            EXPECT_TRUE(IsSubsetOf(
                result->model.variables(var).real_domain().intervals(),
                input.variables(var).real_domain().intervals()));
          }
          EXPECT_TRUE(IsSubsetOf(result->model.variables(z).domain(),
                                 input.variables(z).domain()));
        }
      }
    }
  }
  EXPECT_EQ(feasible_models, 126);
  EXPECT_EQ(infeasible_models, 74);
}

}  // namespace
}  // namespace operations_research::sat
