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

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "gtest/gtest.h"
#include "ortools/sat/continuous_presolve.h"

namespace operations_research::sat {
namespace {

int Real(CpModelProto& m, double lo, double hi) {
  auto* d = m.add_variables()->mutable_real_domain();
  d->add_intervals(lo);
  d->add_intervals(hi);
  return m.variables_size() - 1;
}

int Bool(CpModelProto& m) {
  auto* d = m.add_variables();
  d->add_domain(0);
  d->add_domain(1);
  return m.variables_size() - 1;
}

LinearExpressionProto Var(int v) {
  LinearExpressionProto e;
  e.add_vars(v);
  e.add_coeffs(1);
  return e;
}

LinearExpressionProto Constant(int64_t v) {
  LinearExpressionProto e;
  e.set_offset(v);
  return e;
}

void ProductEquation(CpModelProto& m, int x, int y, LinearExpressionProto t) {
  auto* p = m.add_constraints()->mutable_int_prod();
  *p->mutable_target() = t;
  *p->add_exprs() = Var(x);
  *p->add_exprs() = Var(y);
}

std::vector<double> Reduced(const CpModelProto& m, int i) {
  const auto& values = m.variables(i).real_domain().intervals();
  return {values.begin(), values.end()};
}

TEST(ContinuousGlobalPresolve, InverseProductProducesTwoRays) {
  CpModelProto m;
  const int x = Real(m, -10, 10);
  const int y = Real(m, -2, 2);
  ProductEquation(m, x, y, Constant(3));
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  const auto bounds = Reduced(result->model, x);
  ASSERT_EQ(bounds.size(), 4);
  EXPECT_EQ(bounds[0], -10.0);
  EXPECT_EQ(bounds[1], -1.5);
  EXPECT_EQ(bounds[2], 1.5);
  EXPECT_EQ(bounds[3], 10.0);
}

TEST(ContinuousGlobalPresolve, ZeroFactorDoesNotRestrictOtherFactor) {
  CpModelProto m;
  const double inf = std::numeric_limits<double>::infinity();
  const int x = Real(m, -inf, inf);
  const int y = Real(m, 0, 0);
  const int t = Real(m, -1, 1);
  ProductEquation(m, x, y, Var(t));
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(Reduced(result->model, x), (std::vector<double>{-inf, inf}));
  EXPECT_EQ(Reduced(result->model, t), (std::vector<double>{0, 0}));
}

TEST(ContinuousGlobalPresolve,
     SquareContractsBothSignsAndRejectsNegativeResult) {
  CpModelProto m;
  const int x = Real(m, -10, 10);
  ProductEquation(m, x, x, Constant(4));
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(Reduced(result->model, x), (std::vector<double>{-2, -2, 2, 2}));
  m.mutable_constraints(0)->mutable_int_prod()->mutable_target()->set_offset(
      -1);
  const auto contradiction = PresolveContinuousCpModel(m);
  ASSERT_TRUE(contradiction.ok()) << contradiction.status();
  EXPECT_TRUE(contradiction->infeasible);
}

TEST(ContinuousGlobalPresolve, EmptyProductIsOne) {
  CpModelProto m;
  const int t = Real(m, 0, 2);
  *m.add_constraints()->mutable_int_prod()->mutable_target() = Var(t);
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(Reduced(result->model, t), (std::vector<double>{1, 1}));
}

void Event(ReservoirConstraintProto* r, LinearExpressionProto time,
           LinearExpressionProto change) {
  *r->add_time_exprs() = time;
  *r->add_level_changes() = change;
}

TEST(ContinuousGlobalPresolve, ReservoirSimultaneousOppositeChanges) {
  CpModelProto m;
  const int time = Real(m, 0.125, 0.125);
  auto* r = m.add_constraints()->mutable_reservoir();
  Event(r, Var(time), Constant(-2));
  Event(r, Var(time), Constant(2));
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  *r->mutable_time_exprs(1) = Constant(1);
  const auto contradiction = PresolveContinuousCpModel(m);
  ASSERT_TRUE(contradiction.ok()) << contradiction.status();
  EXPECT_TRUE(contradiction->infeasible);
}

TEST(ContinuousGlobalPresolve, ReservoirOrderAndRequiredChange) {
  CpModelProto m;
  const int later = Real(m, -2, 8);
  const int change = Real(m, 0.2, 4);
  auto* r = m.add_constraints()->mutable_reservoir();
  r->set_max_level(4);
  Event(r, Var(later), Constant(-2));
  Event(r, Constant(3), Var(change));
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  EXPECT_EQ(Reduced(result->model, later), (std::vector<double>{3, 8}));
  EXPECT_EQ(Reduced(result->model, change), (std::vector<double>{2, 4}));
}

TEST(ContinuousGlobalPresolve, ReservoirCanDisableNegativeLiteral) {
  CpModelProto m;
  const int time = Real(m, 0, 1);
  const int b = Bool(m);
  auto* r = m.add_constraints()->mutable_reservoir();
  Event(r, Var(time), Constant(-1));
  r->add_active_literals(-b - 1);
  const auto result = PresolveContinuousCpModel(m);
  ASSERT_TRUE(result.ok()) << result.status();
  ASSERT_FALSE(result->infeasible);
  ASSERT_EQ(result->model.variables(b).domain_size(), 2);
  EXPECT_EQ(result->model.variables(b).domain(0), 1);
  EXPECT_EQ(result->model.variables(b).domain(1), 1);
}

TEST(ContinuousGlobalPresolve, CardinalityGuardActivatesMixedRow) {
  CpModelProto m;
  const int b = Bool(m);
  const int x = Real(m, 0, 1);
  auto* first = m.add_constraints();
  first->add_enforcement_literal(b);
  auto* linear = first->mutable_linear();
  linear->add_vars(x);
  linear->add_coeffs(2);
  linear->mutable_real_domain()->add_intervals(1);
  linear->mutable_real_domain()->add_intervals(1);
  auto* last = m.add_constraints()->mutable_bool_or();
  last->add_literals(b);
  last->add_literals(b);
  const auto r = PresolveContinuousCpModel(m);
  ASSERT_TRUE(r.ok()) << r.status();
  ASSERT_FALSE(r->infeasible);
  EXPECT_EQ(Reduced(r->model, x), (std::vector<double>{0.5, 0.5}));
}

TEST(ContinuousGlobalPresolve, RepeatedAndComplementaryXorAndCardinality) {
  CpModelProto m;
  const int b = Bool(m);
  const int c = Bool(m);
  const int d = Bool(m);
  Real(m, 0, 1);
  auto* xor_args = m.add_constraints()->mutable_bool_xor();
  for (const int lit : {b, b, c, -d - 1, d}) xor_args->add_literals(lit);
  auto* args = m.add_constraints()->mutable_at_most_one();
  for (const int lit : {b, -b - 1, d}) args->add_literals(lit);
  const auto r = PresolveContinuousCpModel(m);
  ASSERT_TRUE(r.ok()) << r.status();
  ASSERT_FALSE(r->infeasible);
  EXPECT_EQ(r->model.variables(b).domain(1), 1);
  EXPECT_EQ(r->model.variables(c).domain(1), 0);
  EXPECT_EQ(r->model.variables(d).domain(1), 0);
}

bool Retains(const CpModelProto& m, int var, double value) {
  const auto& d = m.variables(var);
  if (d.has_real_domain()) {
    const auto& b = d.real_domain().intervals();
    for (int i = 0; i < b.size(); i += 2)
      if (b[i] <= value && value <= b[i + 1]) return true;
  } else {
    for (int i = 0; i < d.domain_size(); i += 2)
      if (d.domain(i) <= value && value <= d.domain(i + 1)) return true;
  }
  return false;
}

TEST(ContinuousGlobalPresolve, ProductPreservesQuarterGridWitnesses) {
  int witnesses = 0;
  for (const bool square : {false, true}) {
    for (int rhs = -10; rhs <= 10; ++rhs) {
      CpModelProto m;
      const int x = Real(m, -1.5, 1);
      const int y = square ? x : Real(m, -1, 1.5);
      const int t = Real(m, rhs / 8.0, (rhs + 1) / 8.0);
      ProductEquation(m, x, y, Var(t));
      const auto r = PresolveContinuousCpModel(m);
      ASSERT_TRUE(r.ok()) << r.status();
      for (int a = -6; a <= 4; ++a) {
        for (int b = (square ? a : -4); b <= (square ? a : 6); ++b) {
          // a/4 * b/4 lies in [rhs/8, (rhs + 1)/8].
          if (a * b < 2 * rhs || a * b > 2 * (rhs + 1)) continue;
          ++witnesses;
          ASSERT_FALSE(r->infeasible);
          EXPECT_TRUE(Retains(r->model, x, a / 4.0));
          EXPECT_TRUE(Retains(r->model, y, b / 4.0));
          EXPECT_TRUE(Retains(r->model, t, a * b / 16.0));
        }
      }
    }
  }
  EXPECT_GT(witnesses, 100);
}

TEST(ContinuousGlobalPresolve, ReservoirPreservesHalfGridWitnesses) {
  int witnesses = 0;
  for (int min_level : {-1, 0}) {
    for (int max_level : {0, 1}) {
      for (int delta : {-3, -2, -1, 1, 2, 3}) {
        CpModelProto m;
        const int t = Real(m, 0, 1);
        const int d = Real(m, -1.5, 1.5);
        const int b = Bool(m);
        const int fixed_time = Real(m, 0.5, 0.5);
        const int fixed_delta = Real(m, 0.5 * delta, 0.5 * delta);
        auto* r = m.add_constraints()->mutable_reservoir();
        r->set_min_level(min_level);
        r->set_max_level(max_level);
        Event(r, Var(t), Var(d));
        Event(r, Var(fixed_time), Var(fixed_delta));
        r->add_active_literals(b);
        r->add_active_literals(-b - 1);
        // Add an always-active event at the same time as the second.
        const int fixed_one = Bool(m);
        m.mutable_variables(fixed_one)->set_domain(0, 1);
        r->add_active_literals(fixed_one);
        Event(r, Var(fixed_time), Constant(1));
        const auto result = PresolveContinuousCpModel(m);
        ASSERT_TRUE(result.ok()) << result.status();
        for (int time = 0; time <= 2; ++time) {
          for (int amount = -3; amount <= 3; ++amount) {
            for (int active = 0; active <= 1; ++active) {
              bool feasible = true;
              for (int tick = 0; tick <= 2; ++tick) {
                const int level = (tick >= time && active ? amount : 0) +
                                  (tick >= 1 ? 2 + (!active ? delta : 0) : 0);
                if (level < 2 * min_level || level > 2 * max_level)
                  feasible = false;
              }
              if (!feasible) continue;
              ++witnesses;
              ASSERT_FALSE(result->infeasible);
              EXPECT_TRUE(Retains(result->model, t, 0.5 * time));
              EXPECT_TRUE(Retains(result->model, d, 0.5 * amount));
              EXPECT_TRUE(Retains(result->model, b, active));
            }
          }
        }
      }
    }
  }
  EXPECT_GT(witnesses, 100);
}

}  // namespace
}  // namespace operations_research::sat
