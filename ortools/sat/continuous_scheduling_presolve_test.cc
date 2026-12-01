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

#include <utility>

#include "gtest/gtest.h"
#include "ortools/sat/continuous_presolve.h"
#include "ortools/sat/cp_model.pb.h"

namespace operations_research::sat {
namespace {

int RealVar(CpModelProto& model, double lower, double upper) {
  auto* bounds = model.add_variables()->mutable_real_domain();
  bounds->add_intervals(lower);
  bounds->add_intervals(upper);
  return model.variables_size() - 1;
}

LinearExpressionProto Var(int v) {
  LinearExpressionProto expr;
  expr.add_vars(v);
  expr.add_coeffs(1);
  return expr;
}

LinearExpressionProto Constant(int value) {
  LinearExpressionProto expr;
  expr.set_offset(value);
  return expr;
}

int Interval(CpModelProto& model, LinearExpressionProto start,
             LinearExpressionProto duration, LinearExpressionProto end) {
  auto* interval = model.add_constraints()->mutable_interval();
  *interval->mutable_start() = std::move(start);
  *interval->mutable_size() = std::move(duration);
  *interval->mutable_end() = std::move(end);
  return model.constraints_size() - 1;
}

TEST(ContinuousSchedulingPresolveTest, ContractsAllThreeIntervalFields) {
  CpModelProto model;
  const int first = RealVar(model, 0.25, 1);
  const int length = RealVar(model, 1.5, 3);
  const int last = RealVar(model, 0.0, 2.5);
  Interval(model, Var(first), Var(length), Var(last));
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(result->model.variables(length).real_domain().intervals(1), 2.25);
  EXPECT_EQ(result->model.variables(last).real_domain().intervals(0), 1.75);
}

TEST(ContinuousSchedulingPresolveTest, UnknownPresenceGuardsBothTaskAndGlobal) {
  CpModelProto model;
  auto* literal = model.add_variables();
  literal->add_domain(0);
  literal->add_domain(1);
  const int first = RealVar(model, 0.5, 0.5);
  const int last = RealVar(model, 1, 1);
  const int a = Interval(model, Constant(0), Constant(2), Constant(2));
  const int b = Interval(model, Var(first), Constant(1), Var(last));
  model.mutable_constraints(b)->add_enforcement_literal(0);
  auto* disjunctive = model.add_constraints()->mutable_no_overlap();
  disjunctive->add_intervals(a);
  disjunctive->add_intervals(b);
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  EXPECT_FALSE(result->infeasible);
  EXPECT_EQ(result->model.variables(last).real_domain().intervals(0), 1);
}

TEST(ContinuousSchedulingPresolveTest, UniquePrecedenceInNoOverlap) {
  CpModelProto model;
  const int start = RealVar(model, 0.5, 5);
  const int end = RealVar(model, 1.5, 6);
  const int a = Interval(model, Constant(0), Constant(2), Constant(2));
  const int b = Interval(model, Var(start), Constant(1), Var(end));
  auto* disjunctive = model.add_constraints()->mutable_no_overlap();
  disjunctive->add_intervals(a);
  disjunctive->add_intervals(b);
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(result->model.variables(start).real_domain().intervals(0), 2);
  EXPECT_EQ(result->model.variables(end).real_domain().intervals(0), 3);
}

TEST(ContinuousSchedulingPresolveTest, ZeroAreaPointInsideVersusAtEdge) {
  CpModelProto model;
  const int point = RealVar(model, 0.5, 0.5);
  const int full = Interval(model, Constant(0), Constant(1), Constant(1));
  const int dot = Interval(model, Var(point), Constant(0), Var(point));
  auto* rect = model.add_constraints()->mutable_no_overlap_2d();
  rect->add_x_intervals(full);
  rect->add_x_intervals(dot);
  rect->add_y_intervals(full);
  rect->add_y_intervals(dot);
  const auto inside = PresolveContinuousCpModel(model);
  ASSERT_TRUE(inside.ok()) << inside.status();
  ASSERT_TRUE(inside->infeasible);
  auto* d = model.mutable_variables(point)->mutable_real_domain();
  d->set_intervals(0, 1);
  d->set_intervals(1, 1);
  const auto edge = PresolveContinuousCpModel(model);
  ASSERT_TRUE(edge.ok()) << edge.status();
  EXPECT_FALSE(edge->infeasible);
}

TEST(ContinuousSchedulingPresolveTest, CompulsoryCapacityAndSharedEndpoints) {
  CpModelProto model;
  const int capacity = RealVar(model, 0, 20);
  const int demand = RealVar(model, 1.5, 2.0);
  const int end = RealVar(model, 1.5, 1.5);
  const int a = Interval(model, Constant(0), Var(end), Var(end));
  const int b = Interval(model, Constant(1), Constant(1), Constant(2));
  const int touching = Interval(model, Constant(2), Constant(1), Constant(3));
  const int empty = Interval(model, Var(end), Constant(0), Var(end));
  auto* cumulative = model.add_constraints()->mutable_cumulative();
  *cumulative->mutable_capacity() = Var(capacity);
  for (const int i : {a, b, touching, empty}) cumulative->add_intervals(i);
  *cumulative->add_demands() = Var(demand);
  *cumulative->add_demands() = Constant(2);
  *cumulative->add_demands() = Constant(3);
  *cumulative->add_demands() = Constant(99);
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(result->model.variables(capacity).real_domain().intervals(0), 3.5);
  model.mutable_variables(capacity)->mutable_real_domain()->set_intervals(1, 3);
  const auto overloaded = PresolveContinuousCpModel(model);
  ASSERT_TRUE(overloaded.ok()) << overloaded.status();
  EXPECT_TRUE(overloaded->infeasible);
}

TEST(ContinuousSchedulingPresolveTest, OptionalAxisCanRemoveRectangle) {
  CpModelProto model;
  auto* present = model.add_variables();
  present->add_domain(0);
  present->add_domain(1);
  const int half = RealVar(model, 0.5, 0.5);
  const int unit = Interval(model, Constant(0), Constant(1), Constant(1));
  const int dot_x = Interval(model, Var(half), Constant(0), Var(half));
  const int dot_y = Interval(model, Var(half), Constant(0), Var(half));
  model.mutable_constraints(dot_y)->add_enforcement_literal(0);
  auto* boxes = model.add_constraints()->mutable_no_overlap_2d();
  boxes->add_x_intervals(unit);
  boxes->add_y_intervals(unit);
  boxes->add_x_intervals(dot_x);
  boxes->add_y_intervals(dot_y);
  const auto optional = PresolveContinuousCpModel(model);
  ASSERT_TRUE(optional.ok()) << optional.status();
  EXPECT_FALSE(optional->infeasible);
  model.mutable_variables(0)->set_domain(0, 1);
  const auto required = PresolveContinuousCpModel(model);
  ASSERT_TRUE(required.ok()) << required.status();
  EXPECT_TRUE(required->infeasible);
}

TEST(ContinuousSchedulingPresolveTest, EmptyCumulativeStillConstrainsCapacity) {
  CpModelProto model;
  const int cap = RealVar(model, -0.5, 0.5);
  auto* cumulative = model.add_constraints()->mutable_cumulative();
  *cumulative->mutable_capacity() = Var(cap);
  const auto result = PresolveContinuousCpModel(model);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(result->model.variables(cap).real_domain().intervals(0), 0.0);
  model.mutable_variables(cap)->mutable_real_domain()->set_intervals(1, -0.25);
  const auto impossible = PresolveContinuousCpModel(model);
  ASSERT_TRUE(impossible.ok()) << impossible.status();
  EXPECT_TRUE(impossible->infeasible);
}

}  // namespace
}  // namespace operations_research::sat
