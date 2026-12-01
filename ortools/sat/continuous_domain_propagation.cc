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

#include "ortools/sat/continuous_domain_propagation.h"

#include <algorithm>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "absl/types/span.h"
#include "ortools/sat/cp_model_utils.h"
#include "ortools/util/sorted_interval_list.h"

namespace operations_research::sat {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
using Bounds = ClosedRealInterval;

Bounds EncloseInteger(int64_t value) { return Bounds::FromInteger(value); }
Bounds Add(Bounds a, Bounds b) { return a.AdditionWith(b); }
Bounds Subtract(Bounds a, Bounds b) {
  return a.AdditionWith({-b.end, -b.start});
}
Bounds Scale(Bounds x, int64_t coefficient, bool divide) {
  return x.ScaledBy(coefficient, divide);
}
Bounds Hull(const Domain& domain) { return domain.BoundsHull(); }

std::vector<Bounds> EncloseIntervals(const Domain& domain) {
  const Domain real = domain.RealRelaxation();
  const auto intervals = real.RealIntervals();
  return {intervals.begin(), intervals.end()};
}

Domain Restriction(const Domain& original, absl::Span<const Bounds> allowed) {
  Domain projected = Domain::FromRealIntervals(allowed);
  return original.IsReal() ? std::move(projected)
                           : projected.IntegerProjection();
}

// Both LinearConstraintProto and LinearExpressionProto have vars/coeffs.
// Repeated occurrences of the same variable are safe: relaxing their equality
// can only widen an activity interval.
template <typename Expression>
Bounds Term(const Expression& expr, int i, const std::vector<Domain>& domains) {
  return Scale(Hull(domains[expr.vars(i)]), expr.coeffs(i), /*divide=*/false);
}

Bounds Activity(const LinearExpressionProto& expr,
                const std::vector<Domain>& domains) {
  Bounds sum = EncloseInteger(expr.offset());
  for (int i = 0; i < expr.vars_size(); ++i) {
    sum = Add(sum, Term(expr, i, domains));
  }
  return sum;
}

// Projects a union of allowed activity intervals onto each variable, using
// prefix/suffix sums to exclude one term without subtracting infinite bounds.
template <typename Expression>
bool Propagate(const Expression& expr, int64_t offset,
               absl::Span<const Bounds> allowed, std::vector<Domain>& domains,
               std::vector<int>& changed) {
  std::vector<Bounds> prefix;
  prefix.reserve(expr.vars_size() + 1);
  prefix.push_back(EncloseInteger(offset));
  for (int i = 0; i < expr.vars_size(); ++i) {
    prefix.push_back(Add(prefix.back(), Term(expr, i, domains)));
  }
  const Bounds activity = prefix.back();
  if (std::none_of(allowed.begin(), allowed.end(), [&](Bounds rhs) {
        return activity.start <= rhs.end && rhs.start <= activity.end;
      })) {
    return false;
  }

  Bounds suffix = {0, 0};
  std::vector<Bounds> pieces;
  pieces.reserve(allowed.size());
  for (int i = expr.vars_size() - 1; i >= 0; --i) {
    const int64_t coeff = expr.coeffs(i);
    if (coeff == 0) continue;
    const Bounds rest = Add(prefix[i], suffix);
    Domain& current = domains[expr.vars(i)];
    const Bounds hull = Hull(current);
    pieces.clear();
    for (const Bounds rhs : allowed) {
      const Bounds projection = Scale(Subtract(rhs, rest), coeff, true);
      // Infinities denote unbounded sides, never isolated real values. Bound
      // finite overflow outward before passing a piece to the domain API.
      constexpr double max_finite = std::numeric_limits<double>::max();
      const double lo =
          std::max(hull.start, std::min(projection.start, max_finite));
      const double hi =
          std::min(hull.end, std::max(projection.end, -max_finite));
      if (lo <= hi) pieces.push_back({lo, hi});
    }
    Domain next = current.IntersectionWith(Restriction(current, pieces));
    if (next.IsEmpty()) return false;
    if (next != current) {
      current = std::move(next);
      changed.push_back(expr.vars(i));
    }
    suffix = Add(suffix, Term(expr, i, domains));
  }
  return true;
}

bool PropagateMaximum(const LinearArgumentProto& max,
                      std::vector<Domain>& domains, std::vector<int>& changed) {
  if (max.exprs().empty()) return false;
  Bounds bounds = {-kInf, -kInf};
  for (const auto& expr : max.exprs()) {
    const Bounds activity = Activity(expr, domains);
    bounds.start = std::max(bounds.start, activity.start);
    bounds.end = std::max(bounds.end, activity.end);
  }
  if (!Propagate(max.target(), max.target().offset(), {bounds}, domains,
                 changed)) {
    return false;
  }
  const Bounds target = Activity(max.target(), domains);
  // If only one argument can reach the target lower bound, it realizes
  // the maximum and must itself reach that bound.
  int possible_maxima = 0;
  int last_candidate = -1;
  for (int i = 0; i < max.exprs_size(); ++i) {
    if (Activity(max.exprs(i), domains).end >= target.start) {
      ++possible_maxima;
      last_candidate = i;
    }
  }
  if (possible_maxima == 0) return false;
  for (int i = 0; i < max.exprs_size(); ++i) {
    const auto& expr = max.exprs(i);
    const bool realizes_max = possible_maxima == 1 && i == last_candidate;
    const Bounds allowed = {realizes_max ? target.start : -kInf, target.end};
    if (!Propagate(expr, expr.offset(), {allowed}, domains, changed)) {
      return false;
    }
  }
  return true;
}

// A conditional constraint can restrict its variables unconditionally when
// every enforcement literal is already true.
bool Active(const ConstraintProto& ct, const std::vector<Domain>& domains) {
  for (const int lit : ct.enforcement_literal()) {
    const Domain& domain = domains[PositiveRef(lit)];
    if (!domain.IsFixed() || domain.Min() != (lit >= 0 ? 1 : 0)) return false;
  }
  return true;
}

// x^2 = t. IEEE square root is correctly rounded; keep an extra endpoint if
// the outward square of the candidate cannot certify its direction.
double SqrtBound(double value, bool upper) {
  if (value == 0 || std::isinf(value)) return value;
  const double root = std::sqrt(value);
  const Bounds point = {root, root};
  const Bounds square = point.ProductWith(point);
  if (upper ? square.start >= value : square.end <= value) return root;
  return std::nextafter(root, upper ? kInf : 0.0);
}

bool PropagateProduct(const LinearArgumentProto& product,
                      std::vector<Domain>& domains, std::vector<int>& changed) {
  const auto& target = product.target();
  const int n = product.exprs_size();
  if (n == 2 && LinearExpressionProtosAreExactlyEqual(product.exprs(0),
                                                      product.exprs(1))) {
    const auto& x = product.exprs(0);
    const Domain square =
        Domain::FromRealIntervals({Activity(x, domains)}).SquareSuperset();
    if (!Propagate(target, target.offset(), square.RealIntervals(), domains,
                   changed))
      return false;
    const Bounds t = Activity(target, domains);
    if (t.end < 0) return false;
    const double hi = SqrtBound(t.end, true);
    const double lo = SqrtBound(std::max(0.0, t.start), false);
    return Propagate(x, x.offset(), {{-hi, -lo}, {lo, hi}}, domains, changed);
  }

  // An empty product equals one. Prefix/suffix products never divide by a
  // previously accumulated product, so zero and unbounded factors are safe.
  std::vector<Bounds> prefix;
  prefix.reserve(n + 1);
  prefix.push_back({1, 1});
  for (const auto& x : product.exprs()) {
    prefix.push_back(prefix.back().ProductWith(Activity(x, domains)));
  }
  if (!Propagate(target, target.offset(), {prefix.back()}, domains, changed))
    return false;
  const Bounds t = Activity(target, domains);
  Bounds suffix{1, 1};
  for (int i = n - 1; i >= 0; --i) {
    const Bounds other = prefix[i].ProductWith(suffix);
    const auto& factor = product.exprs(i);
    if (other.start > 0 || other.end < 0) {
      if (!Propagate(factor, factor.offset(), {t.QuotientBy(other)}, domains,
                     changed))
        return false;
    } else if (t.start > 0 || t.end < 0) {
      // A zero factor is impossible, hence solve separately on either side of
      // zero. E.g. 1 = x*y with y in [-1,1] gives x <= -1 or x >= 1.
      const Domain possible = Domain::FromRealIntervals({t}).DivisionBySuperset(
          Domain::FromRealIntervals({other}));
      if (!Propagate(factor, factor.offset(), possible.RealIntervals(), domains,
                     changed))
        return false;
    }
    suffix = suffix.ProductWith(Activity(factor, domains));
  }
  return true;
}

bool ReservoirBoundsOverlap(Bounds a, Bounds b) {
  return a.start <= b.end && b.start <= a.end;
}

struct ReservoirEvent {
  int index;
  bool mandatory;
  Bounds time;
  Bounds amount;

  Bounds OptionalAmount() const {
    return {std::min(0.0, amount.start), std::max(0.0, amount.end)};
  }

  Bounds FinalAmount() const { return mandatory ? amount : OptionalAmount(); }
};

// Check the reachable level enclosure at every distinct earliest/latest event
// time. A mandatory event contributes its entire change once its latest time
// has passed. Before then it may contribute zero. Events at one instant are
// simultaneous: check only after applying the entire batch.
bool ReservoirLevelsOverlap(const std::vector<ReservoirEvent>& events,
                            Bounds level) {
  struct Boundary {
    double time;
    bool latest;
    int event;
    auto operator<=>(const Boundary&) const = default;
  };
  const int n = events.size();
  std::vector<Boundary> bounds;
  bounds.reserve(2 * static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    bounds.push_back({events[i].time.start, false, i});
    bounds.push_back({events[i].time.end, true, i});
  }
  std::sort(bounds.begin(), bounds.end());

  // Store sums in a tree to avoid subtracting infinite bounds on removal.
  std::vector<Bounds> sums(2 * static_cast<size_t>(n), {0, 0});
  for (size_t i = 0; i < bounds.size();) {
    const double time = bounds[i].time;
    do {
      const auto boundary = bounds[i++];
      const auto& event = events[boundary.event];
      size_t node = static_cast<size_t>(n) + boundary.event;
      sums[node] =
          boundary.latest ? event.FinalAmount() : event.OptionalAmount();
      while (node > 1) {
        node /= 2;
        sums[node] = Add(sums[node * 2], sums[node * 2 + 1]);
      }
    } while (i < bounds.size() && bounds[i].time == time);
    if (!ReservoirBoundsOverlap(sums[1], level)) return false;
  }
  return true;
}

bool FixMixedLiteral(int lit, bool present, std::vector<Domain>& domains,
                     std::vector<int>& changed) {
  Domain& current = domains[PositiveRef(lit)];
  const int64_t value = (lit >= 0) == present;
  if (!current.Contains(value)) return false;
  if (!current.IsFixed()) {
    current = Domain(value);
    changed.push_back(PositiveRef(lit));
  }
  return true;
}

bool PropagateReservoir(const ReservoirConstraintProto& reservoir,
                        std::vector<Domain>& domains,
                        std::vector<int>& changed) {
  const Bounds level{EncloseInteger(reservoir.min_level()).start,
                     EncloseInteger(reservoir.max_level()).end};
  std::vector<ReservoirEvent> events;
  for (int i = 0; i < reservoir.time_exprs_size(); ++i) {
    bool mandatory = true;
    if (!reservoir.active_literals().empty()) {
      const int lit = reservoir.active_literals(i);
      const Domain& d = domains[PositiveRef(lit)];
      if (d.IsFixed() && d.Min() != (lit >= 0)) continue;
      mandatory = d.IsFixed();
    }
    events.push_back({i, mandatory, Activity(reservoir.time_exprs(i), domains),
                      Activity(reservoir.level_changes(i), domains)});
  }
  if (!ReservoirLevelsOverlap(events, level)) return false;

  // In the final reservoir level every mandatory event participates,
  // regardless of its time. Project the allowed total onto each change.
  std::vector<Bounds> prefix;
  prefix.reserve(events.size() + 1);
  prefix.push_back({0, 0});
  for (const auto& event : events)
    prefix.push_back(Add(prefix.back(), event.FinalAmount()));
  Bounds suffix{0, 0};
  for (int i = static_cast<int>(events.size()) - 1; i >= 0; --i) {
    const auto& e = events[i];
    const Bounds permitted = Subtract(level, Add(prefix[i], suffix));
    const bool can_be_present = ReservoirBoundsOverlap(e.amount, permitted);
    const bool can_be_absent =
        !e.mandatory && permitted.start <= 0 && permitted.end >= 0;
    if (!can_be_present && !can_be_absent) return false;
    if (!e.mandatory && can_be_present != can_be_absent &&
        !FixMixedLiteral(reservoir.active_literals(e.index), can_be_present,
                         domains, changed)) {
      return false;
    }
    if (!can_be_absent) {
      const auto& amount = reservoir.level_changes(e.index);
      if (!Propagate(amount, amount.offset(), {permitted}, domains, changed))
        return false;
    }
    suffix = Add(suffix, e.FinalAmount());
  }

  // With two mandatory events, if one of them on its own would violate the
  // level limits it can only occur at or after the other one (ties allowed).
  if (events.size() == 2 && events[0].mandatory && events[1].mandatory) {
    for (int i = 0; i < 2; ++i) {
      if (ReservoirBoundsOverlap(events[i].amount, level)) continue;
      const auto& later = reservoir.time_exprs(events[i].index);
      const auto& earlier = reservoir.time_exprs(events[1 - i].index);
      if (!Propagate(later, later.offset(),
                     {{Activity(earlier, domains).start, kInf}}, domains,
                     changed) ||
          !Propagate(earlier, earlier.offset(),
                     {{-kInf, Activity(later, domains).end}}, domains,
                     changed)) {
        return false;
      }
    }
  }
  return true;
}

// Group occurrences by underlying variable. Its contribution to the number
// of true literals is the number of negative occurrences at zero, and the
// number of positive occurrences at one. This handles x,x and x,!x exactly.
bool PropagateBoolean(const ConstraintProto& ct, std::vector<Domain>& domains,
                      std::vector<int>& changed) {
  const BoolArgumentProto* args;
  int64_t lower = 0;
  int64_t upper = 1;
  switch (ct.constraint_case()) {
    case ConstraintProto::kBoolAnd:
      for (const int lit : ct.bool_and().literals()) {
        if (!FixMixedLiteral(lit, true, domains, changed)) return false;
      }
      return true;
    case ConstraintProto::kBoolOr:
      args = &ct.bool_or();
      lower = 1;
      upper = args->literals_size();
      break;
    case ConstraintProto::kExactlyOne:
      args = &ct.exactly_one();
      lower = 1;
      break;
    case ConstraintProto::kAtMostOne:
      args = &ct.at_most_one();
      break;
    default:
      args = &ct.bool_xor();
      break;
  }
  struct Count {
    int var;
    int zeros = 0;
    int ones = 0;
  };
  std::vector<int> literals(args->literals().begin(), args->literals().end());
  std::sort(literals.begin(), literals.end(),
            [](int a, int b) { return PositiveRef(a) < PositiveRef(b); });
  std::vector<Count> counts;
  for (const int lit : literals) {
    const int var = PositiveRef(lit);
    if (counts.empty() || counts.back().var != var) counts.push_back({var});
    if (lit < 0) {
      ++counts.back().zeros;
    } else {
      ++counts.back().ones;
    }
  }
  int64_t sum_min = 0, sum_max = 0;
  int free_parities = 0, remaining_var = -1;
  bool even_at_zero = false;
  int known_parity = 0;
  for (const Count& c : counts) {
    const Domain& d = domains[c.var];
    if (d.IsFixed()) {
      const int contribution = d.Min() ? c.ones : c.zeros;
      sum_min += contribution;
      sum_max += contribution;
      known_parity ^= contribution & 1;
    } else {
      sum_min += std::min(c.zeros, c.ones);
      sum_max += std::max(c.zeros, c.ones);
      if ((c.ones & 1) == (c.zeros & 1)) {
        known_parity ^= c.zeros & 1;
      } else {
        ++free_parities;
        remaining_var = c.var;
        even_at_zero = (c.zeros & 1) == 0;
      }
    }
  }
  if (ct.has_bool_xor()) {
    if (free_parities == 0) return known_parity == 1;
    if (free_parities > 1) return true;
    const bool set_true = (known_parity == 0) == even_at_zero;
    return FixMixedLiteral(remaining_var, set_true, domains, changed);
  }
  if (sum_min > upper || sum_max < lower) return false;
  for (const Count& c : counts) {
    if (domains[c.var].IsFixed()) continue;
    const int64_t others_min = sum_min - std::min(c.zeros, c.ones);
    const int64_t others_max = sum_max - std::max(c.zeros, c.ones);
    const auto fits = [&](int x) {
      return others_min + x <= upper && others_max + x >= lower;
    };
    const bool zero_ok = fits(c.zeros);
    const bool one_ok = fits(c.ones);
    if (!zero_ok && !one_ok) return false;
    if (zero_ok != one_ok && !FixMixedLiteral(c.var, one_ok, domains, changed))
      return false;
  }
  return true;
}

// Family implementations share the expression projection and domain arithmetic.
#include "ortools/sat/continuous_lookup_presolve.inc"
#include "ortools/sat/continuous_scheduling_presolve.inc"

}  // namespace

bool PropagateObjectiveDomain(const CpObjectiveProto& objective,
                              std::vector<Domain>& domains,
                              std::vector<int>& changed) {
  return Propagate(objective, 0,
                   EncloseIntervals(ReadDomainFromProto(objective)), domains,
                   changed);
}

bool PropagateContinuousConstraint(const CpModelProto& model, int c,
                                   std::vector<Domain>& domains,
                                   std::vector<int>& changed) {
  const auto& ct = model.constraints(c);
  if (!Active(ct, domains)) return true;
  switch (ct.constraint_case()) {
    case ConstraintProto::kBoolOr:
    case ConstraintProto::kBoolAnd:
    case ConstraintProto::kExactlyOne:
    case ConstraintProto::kAtMostOne:
    case ConstraintProto::kBoolXor:
      return PropagateBoolean(ct, domains, changed);
    case ConstraintProto::kLinear:
      return Propagate(ct.linear(), 0,
                       EncloseIntervals(ReadDomainFromProto(ct.linear())),
                       domains, changed);
    case ConstraintProto::kLinMax:
      return PropagateMaximum(ct.lin_max(), domains, changed);
    case ConstraintProto::kIntProd:
      return PropagateProduct(ct.int_prod(), domains, changed);
    case ConstraintProto::kInterval:
    case ConstraintProto::kNoOverlap:
    case ConstraintProto::kNoOverlap2D:
    case ConstraintProto::kCumulative:
      return PropagateScheduling(ct, model, domains, changed);
    case ConstraintProto::kElement:
    case ConstraintProto::kAllDiff:
    case ConstraintProto::kTable:
      return PropagateLookup(ct, domains, changed);
    case ConstraintProto::kReservoir:
      return PropagateReservoir(ct.reservoir(), domains, changed);
    default:
      return true;
  }
}

}  // namespace operations_research::sat
