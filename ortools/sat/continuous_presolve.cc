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
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "absl/status/status.h"
#include "absl/types/span.h"
#include "ortools/sat/cp_model_checker.h"
#include "ortools/sat/cp_model_utils.h"
#include "ortools/util/sorted_interval_list.h"

namespace operations_research::sat {
namespace {

static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);
constexpr double kInf = std::numeric_limits<double>::infinity();
using Bounds = ClosedRealInterval;

// Outward-rounded arithmetic for binary64 endpoints. Every coefficient is an
// integer. It may need TWO doubles to enclose it above 2^53.
Bounds EncloseInteger(int64_t value) {
  const double d = static_cast<double>(value);
  if (d >= 0x1p63) return {std::nextafter(d, -kInf), d};
  const int64_t rounded = static_cast<int64_t>(d);
  if (rounded < value) return {d, std::nextafter(d, kInf)};
  if (rounded > value) return {std::nextafter(d, -kInf), d};
  return {d, d};
}

// Finite operands whose result overflows have a finite bound on one side.
double BoundOverflow(double result, bool upper) {
  return std::nextafter(result, upper ? kInf : -kInf);
}

double AddBound(double a, double b, bool upper) {
  const double s = a + b;
  if (!std::isfinite(a) || !std::isfinite(b)) {
    if (std::isnan(s)) return upper ? kInf : -kInf;
    return s;
  }
  if (!std::isfinite(s)) return BoundOverflow(s, upper);
  // FastTwoSum recovers the exact rounding error for round-to-nearest and
  // |a| >= |b|. The residual is representable even with gradual underflow.
  if (std::abs(a) < std::abs(b)) std::swap(a, b);
  const double error = b - (s - a);
  if (upper ? error > 0 : error < 0) {
    return std::nextafter(s, upper ? kInf : -kInf);
  }
  return s;
}

bool SupportsOutwardRounding() {
#if !defined(FLT_EVAL_METHOD) ||                      \
    (FLT_EVAL_METHOD != 0 && FLT_EVAL_METHOD != 1) || \
    defined(__FAST_MATH__) || defined(_M_FP_FAST) ||  \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  // x87 extended intermediates and reassociation can both lose the stored
  // binary64 rounding residual, even when the thread rounds to nearest.
  return false;
#else
  // Volatile inputs exercise this thread's underflow modes and the compiled
  // addition, including compilers with individual reassociation flags.
  volatile double min_normal = std::numeric_limits<double>::min();
  volatile double min_subnormal = std::numeric_limits<double>::denorm_min();
  volatile double one = 1.0;
  volatile double small = 0x1p-54;
  return std::fegetround() == FE_TONEAREST && min_normal * 0.5 > 0.0 &&
         min_subnormal * 0x1p52 == min_normal &&
         AddBound(one, small, true) == std::nextafter(1.0, kInf) &&
         AddBound(-one, -small, false) == std::nextafter(-1.0, -kInf);
#endif
}

Bounds Add(Bounds a, Bounds b) {
  return {AddBound(a.start, b.start, false), AddBound(a.end, b.end, true)};
}

Bounds Subtract(Bounds a, Bounds b) { return Add(a, {-b.end, -b.start}); }

// c is a finite, nonzero integral double (possibly an enclosure endpoint of
// an int64). For finite operands FMA gives the sign of the exact residual:
// an integer times a binary64 and the numerator are multiples of denorm_min,
// so a nonzero residual cannot disappear to zero through underflow.
double ScaleBound(double x, double c, bool divide, bool upper) {
  const double result = divide ? x / c : x * c;
  if (!std::isfinite(x)) return result;
  if (!std::isfinite(result)) return BoundOverflow(result, upper);
  double error;
  if (divide) {
    error = std::fma(-result, c, x);
    if (c < 0) error = -error;
  } else {
    error = std::fma(x, c, -result);
  }
  if (upper ? error > 0 : error < 0) {
    return std::nextafter(result, upper ? kInf : -kInf);
  }
  return result;
}

Bounds Scale(Bounds x, int64_t coefficient, bool divide) {
  if (coefficient == 0) return {0, 0};  // Zero terms are never inverted.
  const Bounds c = EncloseInteger(coefficient);
  if (coefficient < 0) std::swap(x.start, x.end);
  // For either sign of x the extrema occur at the coefficient endpoints.
  const double lo = ScaleBound(x.start, c.start, divide, false);
  const double hi = ScaleBound(x.end, c.start, divide, true);
  if (c.start == c.end) return {lo, hi};
  return {std::min(lo, ScaleBound(x.start, c.end, divide, false)),
          std::max(hi, ScaleBound(x.end, c.end, divide, true))};
}

Bounds Hull(const Domain& domain) {
  if (domain.IsReal()) return {domain.RealMin(), domain.RealMax()};
  return {EncloseInteger(domain.Min()).start, EncloseInteger(domain.Max()).end};
}

std::vector<Bounds> EncloseIntervals(const Domain& domain) {
  if (domain.IsReal()) {
    const auto intervals = domain.RealIntervals();
    return {intervals.begin(), intervals.end()};
  }
  std::vector<Bounds> result;
  for (const ClosedInterval i : domain) {
    result.push_back(
        {EncloseInteger(i.start).start, EncloseInteger(i.end).end});
  }
  return result;
}

// Project a relaxed real activity onto the variable's original universe.
// Compare against 2^63 BEFORE converting to avoid out-of-range casts.
Domain Restriction(const Domain& original, absl::Span<const Bounds> allowed) {
  if (original.IsReal()) return Domain::FromRealIntervals(allowed);
  std::vector<ClosedInterval> pieces;
  for (const Bounds i : allowed) {
    if (i.start >= 0x1p63 || i.end < -0x1p63) continue;
    const int64_t lo = i.start <= -0x1p63
                           ? std::numeric_limits<int64_t>::min()
                           : static_cast<int64_t>(std::ceil(i.start));
    const int64_t hi = i.end >= 0x1p63
                           ? std::numeric_limits<int64_t>::max()
                           : static_cast<int64_t>(std::floor(i.end));
    if (lo <= hi) pieces.emplace_back(lo, hi);
  }
  return Domain::FromIntervals(pieces);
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
               bool& changed) {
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
      changed = true;
    }
    suffix = Add(suffix, Term(expr, i, domains));
  }
  return true;
}

bool PropagateMaximum(const LinearArgumentProto& max,
                      std::vector<Domain>& domains, bool& changed) {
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

}  // namespace

absl::StatusOr<ContinuousPresolveResult> PresolveContinuousCpModel(
    const CpModelProto& input, int max_rounds) {
  if (max_rounds <= 0) {
    return absl::InvalidArgumentError("max_rounds must be positive");
  }
  if (!SupportsOutwardRounding()) {
    return absl::FailedPreconditionError(
        "presolve requires binary64 evaluation of double intermediates, "
        "round-to-nearest, gradual underflow, and rounding-safe arithmetic");
  }
  const std::string error = ValidateMixedCpModel(input);
  if (!error.empty()) return absl::InvalidArgumentError(error);
  ContinuousPresolveResult result{input};
  std::vector<Domain> domains;
  domains.reserve(input.variables_size());
  for (const auto& variable : input.variables()) {
    domains.push_back(ReadDomainFromProto(variable));
  }
  for (int pass = 0; pass < max_rounds; ++pass) {
    bool changed = false;
    for (const auto& ct : input.constraints()) {
      if (!Active(ct, domains)) continue;
      bool ok = true;
      if (ct.has_linear()) {
        const auto allowed = EncloseIntervals(ReadDomainFromProto(ct.linear()));
        ok = Propagate(ct.linear(), 0, allowed, domains, changed);
      } else if (ct.has_lin_max()) {
        ok = PropagateMaximum(ct.lin_max(), domains, changed);
      }
      if (!ok) {
        result.infeasible = true;
        return result;
      }
    }
    if (!changed) break;
  }
  for (int i = 0; i < domains.size(); ++i) {
    FillDomainInProto(domains[i], result.model.mutable_variables(i));
  }
  return result;
}

}  // namespace operations_research::sat
