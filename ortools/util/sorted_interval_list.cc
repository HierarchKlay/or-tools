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

#include "ortools/util/sorted_interval_list.h"

#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "absl/container/inlined_vector.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/numeric/int128.h"
#include "absl/strings/str_format.h"
#include "absl/types/span.h"
#include "ortools/base/types.h"
#include "ortools/util/full_precision_inequalities.h"
#include "ortools/util/saturated_arithmetic.h"

namespace operations_research {

std::string ClosedInterval::DebugString() const {
  if (start == end) return absl::StrFormat("[%d]", start);
  return absl::StrFormat("[%d,%d]", start, end);
}

bool IntervalsAreSortedAndNonAdjacent(
    absl::Span<const ClosedInterval> intervals) {
  for (int i = 1; i < intervals.size(); ++i) {
    const ClosedInterval& prev = intervals[i - 1];
    const ClosedInterval& curr = intervals[i];
    if (prev.start > prev.end) return false;
    // First test make sure that prev.end + 1 will not overflow.
    if (prev.end == kint64max || prev.end + 1 >= curr.start) {
      return false;
    }
  }
  return intervals.empty() ? true
                           : intervals.back().start <= intervals.back().end;
}

namespace {

template <class Intervals>
std::string IntervalsAsString(const Intervals& intervals) {
  std::string result;
  for (ClosedInterval interval : intervals) {
    result += interval.DebugString();
  }
  if (result.empty()) result = "[]";
  return result;
}

void SortAndRemoveInvalidIntervals(
    absl::InlinedVector<ClosedInterval, 1>* intervals) {
  intervals->erase(std::remove_if(intervals->begin(), intervals->end(),
                                  [](const ClosedInterval& interval) {
                                    return interval.start > interval.end;
                                  }),
                   intervals->end());
  std::sort(intervals->begin(), intervals->end());
}

// Transforms a sorted list of intervals in a sorted DISJOINT list for which
// IntervalsAreSortedAndNonAdjacent() would return true.
void UnionOfSortedIntervals(absl::InlinedVector<ClosedInterval, 1>* intervals) {
  DCHECK(std::is_sorted(intervals->begin(), intervals->end()));
  const int size = intervals->size();
  if (size == 0) return;

  int new_size = 1;
  for (int i = 1; i < size; ++i) {
    const ClosedInterval& current = (*intervals)[i];
    const int64_t end = (*intervals)[new_size - 1].end;
    if (end == kint64max || current.start <= end + 1) {
      (*intervals)[new_size - 1].end = std::max(current.end, end);
      continue;
    }
    (*intervals)[new_size++] = current;
  }
  intervals->resize(new_size);

  // This is important for InlinedVector in the case the result is a single
  // intervals.
  intervals->shrink_to_fit();
  DCHECK(IntervalsAreSortedAndNonAdjacent(*intervals));
}

}  // namespace

// TODO(user): Use MathUtil::CeilOfRatio / FloorOfRatio instead.
namespace {
int64_t CeilRatio(int64_t value, int64_t positive_coeff) {
  DCHECK_GT(positive_coeff, 0);
  const int64_t result = value / positive_coeff;
  const int64_t adjust = static_cast<int64_t>(result * positive_coeff < value);
  return result + adjust;
}

int64_t FloorRatio(int64_t value, int64_t positive_coeff) {
  DCHECK_GT(positive_coeff, 0);
  const int64_t result = value / positive_coeff;
  const int64_t adjust = static_cast<int64_t>(result * positive_coeff > value);
  return result - adjust;
}
}  // namespace

std::ostream& operator<<(std::ostream& out, const ClosedInterval& interval) {
  return out << interval.DebugString();
}

std::ostream& operator<<(std::ostream& out,
                         const std::vector<ClosedInterval>& intervals) {
  return out << IntervalsAsString(intervals);
}

std::ostream& operator<<(std::ostream& out, const Domain& domain) {
  return out << domain.ToString();
}

Domain::Domain(int64_t value) : data_(IntegerIntervalList{{value, value}}) {}

// NOTE(user): We spare significant time if we use an initializer here, because
// InlineVector<1> is able to recognize the fast path or "exactly one element".
// I was unable to obtain the same performance with any other recipe, I always
// had at least 1 more cycle. See BM_SingleIntervalDomainConstructor.
// Since the constructor takes very few cycles (most likely less than 10),
// that's quite significant.
namespace {
inline ClosedInterval UncheckedClosedInterval(int64_t s, int64_t e) {
  ClosedInterval i;
  i.start = s;
  i.end = e;
  return i;
}
}  // namespace

Domain::Domain(int64_t left, int64_t right)
    : data_(IntegerIntervalList{UncheckedClosedInterval(left, right)}) {
  if (left > right) IntegerIntervals().clear();
}

Domain Domain::AllValues() { return Domain(kint64min, kint64max); }

namespace {
static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);
constexpr double kInf = std::numeric_limits<double>::infinity();
using Bounds = ClosedRealInterval;

// Outward-rounded arithmetic for binary64 endpoints. Every coefficient is an
// integer. It may need TWO doubles to enclose it above 2^53.
Bounds EncloseInteger(int64_t value) {
  const auto [lo, hi] = Int64DoubleBounds(value);
  return {lo, hi};
}

// Exact residual of a finite rounded sum (FastTwoSum).
double SumError(double a, double b, double sum) {
  if (std::abs(a) < std::abs(b)) std::swap(a, b);
  return b - (sum - a);
}

double AddBound(double a, double b, bool upper) {
  if (std::isinf(a) && b == -a) return upper ? kInf : -kInf;
  const auto bounds = SumBounds(a, b);
  return upper ? bounds.second : bounds.first;
}

bool CanRoundOutwards() {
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

Bounds Scale(Bounds x, int64_t coefficient, bool divide) {
  if (coefficient == 0) return {0, 0};
  if (coefficient < 0) std::swap(x.start, x.end);
  if (!divide) {
    return {ProdBounds(x.start, coefficient).first,
            ProdBounds(x.end, coefficient).second};
  }
  const Bounds c = EncloseInteger(coefficient);
  const double lo = ExactQuotientLb(x.start, c.start);
  const double hi = ExactQuotientUb(x.end, c.start);
  if (c.start == c.end) return {lo, hi};
  return {std::min(lo, ExactQuotientLb(x.start, c.end)),
          std::max(hi, ExactQuotientUb(x.end, c.end))};
}

double RealProductBound(double a, double b, bool divide, bool upper) {
  if (a == 0 || (!divide && b == 0)) return 0;
  if (divide && std::isinf(b)) return 0;
  const auto bounds = divide ? QuotientBounds(a, b) : ProdBounds(a, b);
  return upper ? bounds.second : bounds.first;
}

Bounds ProductBounds(Bounds a, Bounds b, bool divide) {
  Bounds result = {kInf, -kInf};
  for (const double x : {a.start, a.end}) {
    for (const double y : {b.start, b.end}) {
      // The simultaneous limit inf/inf does not supply an extremum. The
      // remaining corners give the range over all finite points.
      if (divide && std::isinf(x) && std::isinf(y)) continue;
      result.start =
          std::min(result.start, RealProductBound(x, y, divide, false));
      result.end = std::max(result.end, RealProductBound(x, y, divide, true));
    }
  }
  return result;
}
}  // namespace

bool ClosedRealInterval::SupportsOutwardRounding() {
  return CanRoundOutwards();
}

ClosedRealInterval ClosedRealInterval::FromInteger(int64_t value) {
  return EncloseInteger(value);
}

ClosedRealInterval ClosedRealInterval::AdditionWith(
    ClosedRealInterval other) const {
  return Add(*this, other);
}

ClosedRealInterval ClosedRealInterval::ScaledBy(int64_t coefficient,
                                                bool divide) const {
  CHECK(!divide || coefficient != 0);
  return Scale(*this, coefficient, divide);
}

ClosedRealInterval ClosedRealInterval::ProductWith(
    ClosedRealInterval other) const {
  return ProductBounds(*this, other, false);
}

ClosedRealInterval ClosedRealInterval::QuotientBy(
    ClosedRealInterval other) const {
  CHECK(other.end < 0 || other.start > 0);
  return ProductBounds(*this, other, true);
}

bool ClosedRealInterval::IsValid() const {
  constexpr double infinity = std::numeric_limits<double>::infinity();
  return start <= end && start != infinity && end != -infinity;
}

Domain Domain::FromRealIntervals(absl::Span<const ClosedRealInterval> input) {
  Domain result;
  auto& intervals =
      result.data_.emplace<RealIntervalList>(input.begin(), input.end());
  for (const auto& interval : intervals) CHECK(interval.IsValid());
  std::sort(intervals.begin(), intervals.end(),
            [](const auto& a, const auto& b) { return a.start < b.start; });
  std::size_t count = 0;
  for (const ClosedRealInterval interval : intervals) {
    if (count > 0 && interval.start <= intervals[count - 1].end) {
      intervals[count - 1].end =
          std::max(intervals[count - 1].end, interval.end);
    } else {
      intervals[count++] = interval;
    }
  }
  intervals.resize(count);
  return result;
}

Domain Domain::AllReals() {
  constexpr double infinity = std::numeric_limits<double>::infinity();
  return FromRealIntervals({{-infinity, infinity}});
}

absl::Span<const ClosedRealInterval> Domain::RealIntervals() const {
  CHECK(IsReal()) << "This operation requires a real domain";
  return std::get<RealIntervalList>(data_);
}

double Domain::RealMin() const {
  const auto intervals = RealIntervals();
  CHECK(!intervals.empty());
  return intervals.front().start;
}

double Domain::RealMax() const {
  const auto intervals = RealIntervals();
  CHECK(!intervals.empty());
  return intervals.back().end;
}

bool Domain::ContainsReal(double value) const {
  if (!std::isfinite(value)) return false;
  if (!IsReal()) {
    return value >= -0x1p63 && value < 0x1p63 && std::trunc(value) == value &&
           Contains(static_cast<int64_t>(value));
  }
  const auto intervals = RealIntervals();
  const auto it = std::lower_bound(intervals.begin(), intervals.end(), value,
                                   [](const ClosedRealInterval& interval,
                                      double v) { return interval.end < v; });
  return it != intervals.end() && it->start <= value;
}

double Domain::RealFixedValue() const {
  CHECK(IsFixed());
  return RealMin();
}

std::optional<double> Domain::RealValueAtOrAfter(double value) const {
  CHECK(std::isfinite(value));
  for (const auto i : RealIntervals()) {
    if (i.end >= value) return std::max(i.start, value);
  }
  return std::nullopt;
}

std::optional<double> Domain::RealValueAtOrBefore(double value) const {
  CHECK(std::isfinite(value));
  const auto pieces = RealIntervals();
  for (auto it = pieces.rbegin(); it != pieces.rend(); ++it) {
    if (it->start <= value) return std::min(it->end, value);
  }
  return std::nullopt;
}

double Domain::ClosestRealValue(double value) const {
  CHECK(!IsEmpty());
  const auto lower = RealValueAtOrBefore(value);
  const auto upper = RealValueAtOrAfter(value);
  if (!lower.has_value()) return *upper;
  if (!upper.has_value() || *lower == *upper) return *lower;
  CHECK(ClosedRealInterval::SupportsOutwardRounding());
  const double dl = value - *lower;
  const double du = *upper - value;
  if (dl != du) return dl < du ? *lower : *upper;
  // The exact distances cannot *both* exceed the largest finite double.
  return SumError(value, -*lower, dl) < SumError(*upper, -value, du) ? *lower
                                                                     : *upper;
}

std::optional<double> Domain::UniqueRealValueNotIn(const Domain& other) const {
  CHECK(IsReal());
  std::optional<double> point;
  for (const auto i : RealIntervals()) {
    if (i.start != i.end) {
      // Removing a closed set from a nondegenerate interval never leaves an
      // isolated point. A discrete other likewise cannot cover that interval.
      if (!other.IsReal() || !FromRealIntervals({i}).IsIncludedIn(other))
        return std::nullopt;
    } else if (!other.ContainsReal(i.start)) {
      if (point.has_value()) return std::nullopt;
      point = i.start;
    }
  }
  return point;
}

ClosedRealInterval Domain::BoundsHull() const {
  CHECK(!IsEmpty());
  if (IsReal()) return {RealMin(), RealMax()};
  return {EncloseInteger(Min()).start, EncloseInteger(Max()).end};
}

Domain Domain::RealRelaxation() const {
  if (IsReal()) return *this;
  RealIntervalList pieces;
  for (const ClosedInterval i : IntegerIntervals()) {
    pieces.push_back(
        {EncloseInteger(i.start).start, EncloseInteger(i.end).end});
  }
  return FromRealIntervals(pieces);
}

Domain Domain::IntegerProjection() const {
  if (!IsReal()) return *this;
  IntegerIntervalList pieces;
  for (const auto i : RealIntervals()) {
    if (i.start >= 0x1p63 || i.end < -0x1p63) continue;
    const int64_t lo = i.start <= -0x1p63
                           ? kint64min
                           : static_cast<int64_t>(std::ceil(i.start));
    const int64_t hi =
        i.end >= 0x1p63 ? kint64max : static_cast<int64_t>(std::floor(i.end));
    if (lo <= hi) pieces.emplace_back(lo, hi);
  }
  return FromIntervals(pieces);
}

Domain Domain::LowerOrEqual(int64_t value) { return Domain(kint64min, value); }

Domain Domain::GreaterOrEqual(int64_t value) {
  return Domain(value, kint64max);
}

Domain Domain::FromValues(std::vector<int64_t> values) {
  std::sort(values.begin(), values.end());
  Domain result;
  auto& output = result.IntegerIntervals();
  for (const int64_t v : values) {
    if (output.empty() || v > output.back().end + 1) {
      output.push_back({v, v});
    } else {
      output.back().end = v;
    }
    if (output.back().end == kint64max) {
      break;
    }
  }
  return result;
}

Domain Domain::FromIntervals(absl::Span<const ClosedInterval> intervals) {
  Domain result;
  auto& output = result.IntegerIntervals();
  output.assign(intervals.begin(), intervals.end());
  SortAndRemoveInvalidIntervals(&output);
  UnionOfSortedIntervals(&output);
  return result;
}

Domain Domain::FromFlatSpanOfIntervals(
    absl::Span<const int64_t> flat_intervals) {
  DCHECK(flat_intervals.size() % 2 == 0) << flat_intervals.size();
  Domain result;
  auto& output = result.IntegerIntervals();
  output.reserve(flat_intervals.size() / 2);
  for (int i = 0; i < flat_intervals.size(); i += 2) {
    output.push_back({flat_intervals[i], flat_intervals[i + 1]});
  }
  SortAndRemoveInvalidIntervals(&output);
  UnionOfSortedIntervals(&output);
  return result;
}

Domain Domain::FromFlatIntervals(const std::vector<int64_t>& flat_intervals) {
  return FromFlatSpanOfIntervals(absl::MakeSpan(flat_intervals));
}

Domain Domain::FromVectorIntervals(
    const std::vector<std::vector<int64_t>>& intervals) {
  Domain result;
  auto& output = result.IntegerIntervals();
  for (const std::vector<int64_t>& interval : intervals) {
    if (interval.size() == 1) {
      output.push_back({interval[0], interval[0]});
    } else {
      DCHECK_EQ(interval.size(), 2);
      output.push_back({interval[0], interval[1]});
    }
  }
  SortAndRemoveInvalidIntervals(&output);
  UnionOfSortedIntervals(&output);
  return result;
}

bool Domain::IsEmpty() const { return NumIntervals() == 0; }

bool Domain::IsFixed() const {
  if (IsReal()) {
    const auto intervals = RealIntervals();
    return intervals.size() == 1 && intervals[0].start == intervals[0].end;
  }
  return Min() == Max();
}

int64_t Domain::Size() const {
  if (IsReal()) {
    for (const auto i : RealIntervals())
      if (i.start != i.end) return kint64max;
    return RealIntervals().size();
  }
  const auto& intervals = IntegerIntervals();
  int64_t size = 0;
  for (const ClosedInterval interval : intervals) {
    size = operations_research::CapAdd(
        size, operations_research::CapSub(interval.end, interval.start));
  }
  // Because the intervals are closed on both side above, with miss 1 per
  // interval.
  size = operations_research::CapAdd(size, intervals.size());
  return size;
}

int64_t Domain::Min() const {
  DCHECK(!IsEmpty());
  return IntegerIntervals().front().start;
}

int64_t Domain::Max() const {
  DCHECK(!IsEmpty());
  return IntegerIntervals().back().end;
}

int64_t Domain::SmallestValue() const {
  DCHECK(!IsEmpty());
  int64_t result = Min();
  for (const ClosedInterval interval : IntegerIntervals()) {
    if (interval.start <= 0 && interval.end >= 0) return 0;
    for (const int64_t b : {interval.start, interval.end}) {
      if (b > 0 && b <= std::abs(result)) result = b;
      if (b < 0 && -b < std::abs(result)) result = b;
    }
  }
  return result;
}

Domain Domain::PartAroundZero() const {
  if (IsReal()) {
    for (const auto piece : RealIntervals()) {
      if (piece.start <= 0 && piece.end >= 0) return FromRealIntervals({piece});
    }
    return FromRealIntervals({});
  }
  for (const ClosedInterval interval : IntegerIntervals()) {
    if (interval.start <= 0 && interval.end >= 0) {
      return Domain(interval.start, interval.end);
    }
  }
  return Domain();
}

// TODO(user): Use std::upper_bound() like in ValueAtOrBefore() ?
int64_t Domain::ClosestValue(int64_t wanted) const {
  const auto& intervals = IntegerIntervals();
  DCHECK(!IsEmpty());
  if (wanted <= intervals[0].start) {
    return intervals[0].start;
  }
  int64_t best_point;
  int64_t best_distance;
  for (const ClosedInterval interval : intervals) {
    if (interval.start <= wanted && wanted <= interval.end) {
      return wanted;
    } else if (interval.start >= wanted) {
      return CapSub(interval.start, wanted) <= best_distance ? interval.start
                                                             : best_point;
    } else {
      best_point = interval.end;
      best_distance = CapSub(wanted, interval.end);
    }
  }
  return best_point;
}

int64_t Domain::ValueAtOrBefore(int64_t input) const {
  const auto& intervals = IntegerIntervals();
  // Because we only compare by start and there is no duplicate starts, this
  // should be the next interval after the one that has a chance to contains
  // value.
  auto it = std::upper_bound(intervals.begin(), intervals.end(),
                             ClosedInterval(input, input));
  if (it == intervals.begin()) return input;
  --it;
  return input <= it->end ? input : it->end;
}

int64_t Domain::ValueAtOrAfter(int64_t input) const {
  const auto& intervals = IntegerIntervals();
  // Because we only compare by start and there is no duplicate starts, this
  // should be the next interval after the one that has a chance to contains
  // value.
  auto it = std::upper_bound(intervals.begin(), intervals.end(),
                             ClosedInterval(input, input));
  if (it == intervals.end()) return input;
  const int64_t candidate = it->start;
  if (it == intervals.begin()) return candidate;
  --it;
  return input <= it->end ? input : candidate;
}

int64_t Domain::FixedValue() const {
  DCHECK(IsFixed());
  return IntegerIntervals().front().start;
}

bool Domain::Contains(int64_t value) const {
  if (IsReal()) {
    const auto point = EncloseInteger(value);
    // When the integer lies strictly between adjacent doubles, an interval
    // with binary64 endpoints contains it iff it contains both endpoints.
    for (const auto interval : RealIntervals()) {
      if (interval.start > point.start) break;
      if (interval.end >= point.end) return true;
    }
    return false;
  }
  const auto& intervals = IntegerIntervals();
  // Because we only compare by start and there is no duplicate starts, this
  // should be the next interval after the one that has a chance to contains
  // value.
  auto it = std::upper_bound(intervals.begin(), intervals.end(),
                             ClosedInterval(value, value));
  if (it == intervals.begin()) return false;
  --it;
  return value <= it->end;
}

// TODO(user): Deal with overflow.
int64_t Domain::Distance(int64_t value) const {
  int64_t min_distance = kint64max;
  for (const ClosedInterval interval : IntegerIntervals()) {
    if (value >= interval.start && value <= interval.end) return 0;
    if (interval.start > value) {
      min_distance = std::min(min_distance, interval.start - value);
      break;
    } else {
      min_distance = value - interval.end;
    }
  }
  return min_distance;
}

namespace {
template <typename Intervals>
bool IncludedIntervals(const Intervals& a, const Intervals& b) {
  std::size_t j = 0;
  for (const auto& interval : a) {
    while (j < b.size() && b[j].end < interval.end) ++j;
    if (j == b.size() || b[j].start > interval.start) return false;
  }
  return true;
}

template <typename Intervals, typename Callback>
bool VisitIntersections(const Intervals& a, const Intervals& b,
                        Callback visit) {
  std::size_t i = 0;
  std::size_t j = 0;
  while (i < a.size() && j < b.size()) {
    const auto start = std::max(a[i].start, b[j].start);
    const auto end = std::min(a[i].end, b[j].end);
    if (start <= end && visit(start, end)) return true;
    if (a[i].end <= b[j].end) {
      ++i;
    } else {
      ++j;
    }
  }
  return false;
}
}  // namespace

bool Domain::IsIncludedIn(const Domain& domain) const {
  if (IsReal() != domain.IsReal()) {
    if (!IsReal()) return IsIncludedIn(domain.IntegerProjection());
    for (const auto i : RealIntervals()) {
      if (i.start != i.end || !domain.ContainsReal(i.start)) return false;
    }
    return true;
  }
  if (IsReal())
    return IncludedIntervals(RealIntervals(), domain.RealIntervals());
  return IncludedIntervals(IntegerIntervals(), domain.IntegerIntervals());
}

bool Domain::OverlapsWith(const Domain& domain) const {
  if (IsReal() != domain.IsReal()) {
    return IsReal() ? IntegerProjection().OverlapsWith(domain)
                    : OverlapsWith(domain.IntegerProjection());
  }
  const auto stop = [](auto, auto) { return true; };
  if (IsReal())
    return VisitIntersections(RealIntervals(), domain.RealIntervals(), stop);
  return VisitIntersections(absl::MakeConstSpan(IntegerIntervals()),
                            absl::MakeConstSpan(domain.IntegerIntervals()),
                            stop);
}

std::optional<Domain> Domain::TryComplement() const {
  if (!IsReal()) return Complement();
  if (IsEmpty()) return AllReals();
  if (*this == AllReals()) return FromRealIntervals({});
  return std::nullopt;
}

Domain Domain::ClosureOfComplement() const {
  if (!IsReal()) return Complement();
  RealIntervalList pieces;
  double left = -kInf;
  for (const auto i : RealIntervals()) {
    if (left < i.start) pieces.push_back({left, i.start});
    left = i.end;
  }
  if (left < kInf) pieces.push_back({left, kInf});
  return FromRealIntervals(pieces);
}

Domain Domain::Complement() const {
  if (IsReal()) {
    const auto exact = TryComplement();
    CHECK(exact.has_value()) << "Real complement needs open endpoints";
    return *exact;
  }
  Domain result;
  auto& output = result.IntegerIntervals();
  int64_t next_start = kint64min;
  output.reserve(IntegerIntervals().size() + 1);
  for (const ClosedInterval& interval : IntegerIntervals()) {
    if (interval.start != kint64min) {
      output.push_back({next_start, interval.start - 1});
    }
    if (interval.end == kint64max) return result;
    next_start = interval.end + 1;
  }
  output.push_back({next_start, kint64max});
  DCHECK(IntervalsAreSortedAndNonAdjacent(output));
  return result;
}

Domain Domain::Negation() const {
  Domain result = *this;
  result.NegateInPlace();
  return result;
}

void Domain::NegateInPlace() {
  if (IsReal()) {
    auto& intervals = std::get<RealIntervalList>(data_);
    std::reverse(intervals.begin(), intervals.end());
    for (auto& interval : intervals)
      interval = {-interval.end, -interval.start};
    return;
  }
  auto& intervals = IntegerIntervals();
  if (intervals.empty()) return;
  std::reverse(intervals.begin(), intervals.end());
  if (intervals.back().end == kint64min) {
    // corner-case
    intervals.pop_back();
  }
  for (ClosedInterval& ref : intervals) {
    std::swap(ref.start, ref.end);
    ref.start = ref.start == kint64min ? kint64max : -ref.start;
    ref.end = ref.end == kint64min ? kint64max : -ref.end;
  }
  DCHECK(IntervalsAreSortedAndNonAdjacent(intervals));
}

Domain Domain::IntersectionWith(const Domain& domain) const {
  if (IsReal() != domain.IsReal()) {
    return IsReal() ? IntegerProjection().IntersectionWith(domain)
                    : IntersectionWith(domain.IntegerProjection());
  }
  if (!IsReal() && NumIntervals() == 1 && domain.NumIntervals() == 1) {
    const auto& a = IntegerIntervals().front();
    const auto& b = domain.IntegerIntervals().front();
    return Domain(std::max(a.start, b.start), std::min(a.end, b.end));
  }
  Domain result;
  if (IsReal()) {
    auto& output = result.data_.emplace<RealIntervalList>();
    VisitIntersections(RealIntervals(), domain.RealIntervals(),
                       [&](double left, double right) {
                         output.push_back({left, right});
                         return false;
                       });
  } else {
    auto& output = result.IntegerIntervals();
    VisitIntersections(absl::MakeConstSpan(IntegerIntervals()),
                       absl::MakeConstSpan(domain.IntegerIntervals()),
                       [&](int64_t left, int64_t right) {
                         output.push_back({left, right});
                         return false;
                       });
  }
  return result;
}

std::optional<int64_t> Domain::UniqueValueNotIn(const Domain& other) const {
  if (!IsReal() && other.IsReal())
    return UniqueValueNotIn(other.IntegerProjection());
  std::optional<int64_t> result;
  int i = 0;
  const auto& to_exclude = other.IntegerIntervals();
  for (auto [start, end] : IntegerIntervals()) {
    while (start <= end) {
      // find the first interval with to_exclude[i].end >= start.
      while (i < to_exclude.size() && to_exclude[i].end < start) ++i;
      if (i < to_exclude.size()) {
        DCHECK_GE(to_exclude[i].end, start);
        if (to_exclude[i].start <= start) {
          if (to_exclude[i].end == kint64max) return result;
          start = to_exclude[i].end + 1;
          continue;
        }
        // Notice that if end > start, there will be no overflow here.
        if (end == start || to_exclude[i].start == start + 1) {
          if (result != std::nullopt) return std::nullopt;
          result = start;
          if (to_exclude[i].end == kint64max) return result;
          start = to_exclude[i].end + 1;
          continue;
        }
        return std::nullopt;
      } else if (end == start) {
        if (result != std::nullopt) return std::nullopt;
        result = start;
        break;  // Next interval.
      } else {
        return std::nullopt;
      }
    }
  }
  return result;
}

std::optional<Domain> Domain::TryUnionWith(const Domain& domain,
                                           int max_new_intervals) const {
  if (IsReal() == domain.IsReal()) return UnionWith(domain);
  const Domain& real = IsReal() ? *this : domain;
  const Domain& integers = IsReal() ? domain : *this;
  const Domain uncovered =
      integers.IntersectionWith(real.IntegerProjection().Complement());
  if (uncovered.Size() > max_new_intervals) return std::nullopt;
  if (uncovered.IsEmpty()) return real;

  // Every uncovered integer is a separate component, even when consecutive
  // integers or their binary64 encodings are adjacent. Merge the two sorted
  // sequences without filling the real gaps between singletons.
  Domain result = FromRealIntervals({});
  auto& output = std::get<RealIntervalList>(result.data_);
  const auto pieces = real.RealIntervals();
  auto it = pieces.begin();
  for (const int64_t value : uncovered.Values()) {
    const auto point = EncloseInteger(value);
    if (point.start != point.end) return std::nullopt;
    while (it != pieces.end() && it->end < point.start) output.push_back(*it++);
    output.push_back(point);
  }
  output.insert(output.end(), it, pieces.end());
  return result;
}

Domain Domain::UnionWith(const Domain& domain) const {
  if (IsReal() != domain.IsReal()) {
    auto exact = TryUnionWith(domain);
    CHECK(exact.has_value()) << "Mixed union needs representable singletons "
                                "within the interval budget; use TryUnionWith";
    return *std::move(exact);
  }
  if (IsReal()) {
    const auto a = RealIntervals();
    const auto b = domain.RealIntervals();
    RealIntervalList intervals(a.begin(), a.end());
    intervals.insert(intervals.end(), b.begin(), b.end());
    return FromRealIntervals(intervals);
  }
  Domain result;
  auto& output = result.IntegerIntervals();
  const auto& a = IntegerIntervals();
  const auto& b = domain.IntegerIntervals();
  output.resize(a.size() + b.size());
  std::merge(a.begin(), a.end(), b.begin(), b.end(), output.begin());
  UnionOfSortedIntervals(&output);
  return result;
}

// TODO(user): Use a better algorithm.
Domain Domain::AdditionWith(const Domain& domain) const {
  if (IsReal() || domain.IsReal()) {
    if (!IsReal()) return RealRelaxation().AdditionWith(domain);
    if (!domain.IsReal()) return AdditionWith(domain.RealRelaxation());
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    RealIntervalList pieces;
    for (const auto a : RealIntervals()) {
      for (const auto b : domain.RealIntervals())
        pieces.push_back(a.AdditionWith(b));
    }
    return FromRealIntervals(pieces);
  }
  Domain result;
  auto& output = result.IntegerIntervals();

  const auto& a = IntegerIntervals();
  const auto& b = domain.IntegerIntervals();
  output.reserve(a.size() * b.size());
  for (const ClosedInterval& i : a) {
    for (const ClosedInterval& j : b) {
      if (i.start > 0 && j.start > 0) {
        if (AddOverflows(i.start, j.start)) continue;  // empty.
        output.push_back({i.start + j.start, CapAdd(i.end, j.end)});
      } else if (i.end < 0 && j.end < 0) {
        if (AddOverflows(i.end, j.end)) continue;  // empty.
        output.push_back({CapAdd(i.start, j.start), i.end + j.end});
      } else {
        output.push_back({CapAdd(i.start, j.start), CapAdd(i.end, j.end)});
      }
    }
  }

  // The sort is not needed if one of the list is of size 1.
  if (a.size() > 1 && b.size() > 1) {
    std::sort(output.begin(), output.end());
  }
  UnionOfSortedIntervals(&output);
  return result;
}

Domain Domain::RelaxIfTooComplex() const {
  if (IsReal() && NumIntervals() > kDomainComplexityLimit)
    return FromRealIntervals({BoundsHull()});
  if (NumIntervals() > kDomainComplexityLimit) {
    return Domain(Min(), Max());
  } else {
    return *this;
  }
}

Domain Domain::MultiplicationBy(int64_t coeff, bool* exact) const {
  if (IsReal()) {
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    if (exact != nullptr) *exact = true;
    RealIntervalList pieces;
    for (const auto i : RealIntervals()) {
      pieces.push_back(i.ScaledBy(coeff, false));
      if (exact == nullptr) continue;
      for (const double x : {i.start, i.end}) {
        const auto endpoint = Scale({x, x}, coeff, false);
        if (endpoint.start != endpoint.end) *exact = false;
      }
    }
    return FromRealIntervals(pieces);
  }
  const auto& intervals = IntegerIntervals();
  if (exact != nullptr) *exact = true;
  if (intervals.empty()) return {};
  if (coeff == 0) return Domain(0);

  const int64_t abs_coeff = std::abs(coeff);
  const int64_t size_if_non_trivial = abs_coeff > 1 ? Size() : 0;
  if (size_if_non_trivial > kDomainComplexityLimit) {
    if (exact != nullptr) *exact = false;
    return ContinuousMultiplicationBy(coeff);
  }

  Domain result;
  auto& output = result.IntegerIntervals();
  if (abs_coeff > 1) {
    const int64_t max_value = kint64max / abs_coeff;
    const int64_t min_value = kint64min / abs_coeff;
    output.reserve(size_if_non_trivial);
    for (const ClosedInterval& i : intervals) {
      for (int64_t v = i.start;; ++v) {
        // We ignore anything that overflow.
        if (v >= min_value && v <= max_value) {
          // Because abs_coeff > 1, all new values are disjoint.
          const int64_t new_value = v * abs_coeff;
          output.push_back({new_value, new_value});
        }

        // This is to avoid doing ++v when v is kint64max!
        if (v == i.end) break;
      }
    }
  } else {
    result = *this;
  }
  if (coeff < 0) result.NegateInPlace();
  return result;
}

Domain Domain::ContinuousMultiplicationBy(int64_t coeff) const {
  if (IsReal()) return MultiplicationBy(coeff);
  Domain result = *this;
  auto& output = result.IntegerIntervals();
  if (coeff < 0) {
    std::reverse(output.begin(), output.end());
    for (ClosedInterval& i : output) {
      const int64_t new_start = CapProd(i.end, coeff);
      i.end = CapProd(i.start, coeff);
      i.start = new_start;
    }
  } else {
    for (ClosedInterval& i : output) {
      i.start = CapProd(i.start, coeff);
      i.end = CapProd(i.end, coeff);
    }
  }
  UnionOfSortedIntervals(&output);
  return result;
}

Domain Domain::ContinuousMultiplicationBy(const Domain& domain) const {
  if (IsReal() || domain.IsReal()) {
    if (!IsReal()) return RealRelaxation().ContinuousMultiplicationBy(domain);
    if (!domain.IsReal())
      return ContinuousMultiplicationBy(domain.RealRelaxation());
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    RealIntervalList pieces;
    for (const auto a : RealIntervals()) {
      for (const auto b : domain.RealIntervals())
        pieces.push_back(a.ProductWith(b));
    }
    return FromRealIntervals(pieces);
  }
  Domain result;
  auto& output = result.IntegerIntervals();
  const auto& rhs = domain.IntegerIntervals();
  for (const ClosedInterval& i : IntegerIntervals()) {
    for (const ClosedInterval& j : rhs) {
      ClosedInterval new_interval;
      const int64_t a = CapProd(i.start, j.start);
      const int64_t b = CapProd(i.end, j.end);
      const int64_t c = CapProd(i.start, j.end);
      const int64_t d = CapProd(i.end, j.start);
      new_interval.start = std::min({a, b, c, d});
      new_interval.end = std::max({a, b, c, d});
      output.push_back(new_interval);
    }
  }
  std::sort(output.begin(), output.end());
  UnionOfSortedIntervals(&output);
  return result;
}

Domain Domain::DivisionBy(int64_t coeff) const {
  CHECK_NE(coeff, 0);
  if (IsReal()) {
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    RealIntervalList pieces;
    for (const auto i : RealIntervals())
      pieces.push_back(i.ScaledBy(coeff, true));
    return FromRealIntervals(pieces);
  }
  Domain result = *this;
  auto& output = result.IntegerIntervals();
  const int64_t abs_coeff = std::abs(coeff);
  for (ClosedInterval& i : output) {
    i.start = i.start / abs_coeff;
    i.end = i.end / abs_coeff;
  }
  UnionOfSortedIntervals(&output);
  if (coeff < 0) result.NegateInPlace();
  return result;
}

Domain Domain::InverseMultiplicationBy(const int64_t coeff) const {
  if (IsReal()) {
    if (coeff != 0) return DivisionBy(coeff);
    return Contains(0) ? AllReals() : FromRealIntervals({});
  }
  if (coeff == 0) {
    return Contains(0) ? Domain::AllValues() : Domain();
  }
  Domain result = *this;
  auto& output = result.IntegerIntervals();
  int new_size = 0;
  const int64_t abs_coeff = std::abs(coeff);
  for (const ClosedInterval& i : output) {
    const int64_t start = CeilRatio(i.start, abs_coeff);
    const int64_t end = FloorRatio(i.end, abs_coeff);
    if (start > end) continue;
    if (new_size > 0 && start == output[new_size - 1].end + 1) {
      output[new_size - 1].end = end;
    } else {
      output[new_size++] = {start, end};
    }
  }
  output.resize(new_size);
  output.shrink_to_fit();
  DCHECK(IntervalsAreSortedAndNonAdjacent(output));
  if (coeff < 0) result.NegateInPlace();
  return result;
}

namespace {
Domain ModuloHelper(int64_t min, int64_t max, const Domain& modulo) {
  DCHECK_GT(min, 0);
  DCHECK_GT(modulo.Min(), 0);
  const int64_t max_mod = modulo.Max() - 1;

  // The min/max are exact if the modulo is fixed. Note that we could return the
  // exact domain with a potential hole but we currently don't.
  if (modulo.Min() == modulo.Max()) {
    const int64_t size = max - min;
    const int64_t v1 = min % modulo.Max();
    if (v1 + size > max_mod) return Domain(0, max_mod);
    return Domain(v1, v1 + size);
  }

  // TODO(user): This is a superset.
  return Domain(0, std::min(max, max_mod));
}
}  // namespace

Domain Domain::PositiveModuloBySuperset(const Domain& modulo) const {
  CHECK(!IsReal());
  CHECK(!modulo.IsReal());
  if (IsEmpty()) return Domain();
  CHECK_GT(modulo.Min(), 0);
  const int64_t max_mod = modulo.Max() - 1;
  if (Max() >= 0 && Min() <= 0) {
    return Domain(std::max(Min(), -max_mod), std::min(Max(), max_mod));
  }
  if (Min() > 0) {
    return ModuloHelper(Min(), Max(), modulo);
  }
  DCHECK_LT(Max(), 0);
  return ModuloHelper(-Max(), -Min(), modulo).Negation();
}

Domain Domain::DivisionBySuperset(const Domain& divisor) const {
  if (IsReal() || divisor.IsReal()) {
    if (!IsReal()) return RealRelaxation().DivisionBySuperset(divisor);
    if (!divisor.IsReal()) return DivisionBySuperset(divisor.RealRelaxation());
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    RealIntervalList pieces;
    for (const auto a : RealIntervals()) {
      for (const auto b : divisor.RealIntervals()) {
        if (b.end < 0 || b.start > 0) {
          pieces.push_back(a.QuotientBy(b));
          continue;
        }
        // Exclude zero itself but include the one-sided limits of 1/b.
        if (b.start < 0) {
          pieces.push_back(a.ProductWith(
              {-kInf, RealProductBound(1.0, b.start, true, true)}));
        }
        if (b.end > 0) {
          pieces.push_back(
              a.ProductWith({RealProductBound(1.0, b.end, true, false), kInf}));
        }
      }
    }
    return FromRealIntervals(pieces);
  }
  if (IsEmpty() || divisor.IsEmpty()) return Domain();
  // The division takes its extreme values either on the extreme values of the
  // dividend and the extreme values of the divisor or the closest the divisor
  // can be to zero.
  const auto positive_superset = [](int64_t lmin, int64_t lmax, int64_t rmin,
                                    int64_t rmax) {
    DCHECK_GT(rmin, 0);
    DCHECK_LE(rmin, rmax);
    return Domain(std::min(lmin / rmax, lmin / rmin),
                  std::max(lmax / rmin, lmax / rmax));
  };
  const auto negative_superset = [](int64_t lmin, int64_t lmax, int64_t rmin,
                                    int64_t rmax) {
    DCHECK_LT(rmax, 0);
    DCHECK_LE(rmin, rmax);
    const auto safe_div = [](int64_t a, int64_t b) {
      return (a == kint64min && b == -1) ? kint64max : a / b;
    };
    return Domain(std::min(safe_div(lmax, rmin), safe_div(lmax, rmax)),
                  std::max(safe_div(lmin, rmax), safe_div(lmin, rmin)));
  };
  if (divisor.Min() == 0 && divisor.Max() == 0) {
    return Domain();
  }
  if (divisor.Min() >= 0) {
    return positive_superset(Min(), Max(), std::max(divisor.Min(), int64_t{1}),
                             divisor.Max());
  }
  if (divisor.Max() <= 0) {
    return negative_superset(Min(), Max(), divisor.Min(),
                             std::min(divisor.Max(), int64_t{-1}));
  }
  return negative_superset(Min(), Max(), divisor.Min(),
                           divisor.ValueAtOrBefore(-1))
      .UnionWith(positive_superset(Min(), Max(), divisor.ValueAtOrAfter(1),
                                   divisor.Max()));
}

Domain Domain::SquareSuperset() const {
  if (IsReal()) {
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    RealIntervalList pieces;
    for (auto i : RealIntervals()) {
      const auto [lo, hi] = std::minmax({std::abs(i.start), std::abs(i.end)});
      const double m = (i.start <= 0 && i.end >= 0) ? 0 : lo;
      pieces.push_back({RealProductBound(m, m, false, false),
                        RealProductBound(hi, hi, false, true)});
    }
    return FromRealIntervals(pieces);
  }
  if (IsEmpty()) return Domain();
  const Domain abs_domain =
      IntersectionWith({0, kint64max})
          .UnionWith(Negation().IntersectionWith({0, kint64max}));
  if (abs_domain.Size() >= kDomainComplexityLimit) {
    Domain result;
    auto& output = result.IntegerIntervals();
    output.reserve(abs_domain.NumIntervals());
    for (const auto& interval : abs_domain) {
      output.push_back(ClosedInterval(CapProd(interval.start, interval.start),
                                      CapProd(interval.end, interval.end)));
    }
    UnionOfSortedIntervals(&output);
    return result;
  } else {
    std::vector<int64_t> values;
    values.reserve(abs_domain.Size());
    for (const int64_t value : abs_domain.Values()) {
      values.push_back(CapProd(value, value));
    }
    return Domain::FromValues(std::move(values));
  }
}

namespace {
// Implementation of QuadraticSuperset() for a single interval.
ClosedInterval EvaluateQuadraticProdInterval(int64_t a, int64_t b, int64_t c,
                                             int64_t d, int64_t variable_min,
                                             int64_t variable_max) {
  // We have (a*x + b)(c*x + d) = a*c*x*x + (a*d + b*c)*x + b*d
  // The minimum or maximum is at x = -(a*d + b*c)/(2*a*c)
  //
  // The minimum and maximum of the expression happens when x is one of the
  // following:
  // - variable_min;
  // - variable_max;
  // - the closest domain value lower or equal to the parabola extreme;
  // - the closest domain value higher than the parabola extreme.

  const absl::int128 nominator =
      -absl::int128{a} * absl::int128{d} - absl::int128{b} * absl::int128{c};
  const absl::int128 denominator = absl::int128{a} * absl::int128{c};
  const absl::int128 evaluated_minimum_point = (nominator / denominator) / 2;

  const auto& evaluate = [&a, &b, &c, &d](const int64_t x) {
    return CapProd(CapAdd(CapProd(a, x), b), CapAdd(CapProd(c, x), d));
  };

  const int64_t at_min_x = evaluate(variable_min);
  const int64_t at_max_x = evaluate(variable_max);
  int64_t min_var = std::min(at_min_x, at_max_x);
  int64_t max_var = std::max(at_min_x, at_max_x);

  const int64_t point_at_minimum_64 =
      static_cast<int64_t>(evaluated_minimum_point);
  const int rounder = ((nominator > 0) == (denominator > 0) ? 1 : -1);

  if (point_at_minimum_64 >= variable_min &&
      point_at_minimum_64 <= variable_max) {
    const int64_t point1 = evaluate(point_at_minimum_64);
    min_var = std::min(min_var, point1);
    max_var = std::max(max_var, point1);
  }

  const int64_t point2_x = point_at_minimum_64 + rounder;
  if (point2_x >= variable_min && point2_x <= variable_max) {
    const int64_t point2 = evaluate(point2_x);
    min_var = std::min(min_var, point2);
    max_var = std::max(max_var, point2);
  }

  return ClosedInterval(min_var, max_var);
}
}  // namespace

Domain Domain::QuadraticSuperset(int64_t a, int64_t b, int64_t c,
                                 int64_t d) const {
  if (IsReal()) {
    CHECK(ClosedRealInterval::SupportsOutwardRounding());
    RealIntervalList pieces;
    for (const auto x : RealIntervals()) {
      const auto left = x.ScaledBy(a, false).AdditionWith(EncloseInteger(b));
      const auto right = x.ScaledBy(c, false).AdditionWith(EncloseInteger(d));
      pieces.push_back(left.ProductWith(right));
    }
    return FromRealIntervals(pieces);
  }
  if (IsEmpty()) return Domain();

  if (Size() < kDomainComplexityLimit) {
    std::vector<int64_t> values;
    values.reserve(Size());
    for (const int64_t value : Values()) {
      values.push_back(  //
          CapProd(       //
              CapAdd(CapProd(a, value), b), CapAdd(CapProd(c, value), d)));
    }
    return Domain::FromValues(std::move(values));
  }

  if (a == 0) {
    return MultiplicationBy(CapProd(c, b)).AdditionWith(Domain(CapProd(d, b)));
  }
  if (c == 0) {
    return MultiplicationBy(CapProd(a, d)).AdditionWith(Domain(CapProd(d, b)));
  }

  Domain result;
  auto& output = result.IntegerIntervals();
  output.reserve(NumIntervals());
  for (const auto& interval : IntegerIntervals()) {
    output.push_back(EvaluateQuadraticProdInterval(a, b, c, d, interval.start,
                                                   interval.end));
  }
  std::sort(output.begin(), output.end());
  UnionOfSortedIntervals(&output);
  return result;
}

// It is a bit difficult to see, but this code is doing the same thing as
// for all interval in this.UnionWith(implied_domain.Complement())):
//  - Take the two extreme points (min and max) in interval \inter implied.
//  - Append to result [min, max] if these points exists.
Domain Domain::SimplifyUsingImpliedDomain(const Domain& implied_domain) const {
  if (IsReal() || implied_domain.IsReal()) {
    if (!IsReal())
      return SimplifyUsingImpliedDomain(implied_domain.IntegerProjection());
    // Keep a real row when all implied values happen to be integral. The
    // discrete implied values might not be representable as binary64 points.
    if (!implied_domain.IsReal()) return *this;
    const Domain inter = IntersectionWith(implied_domain);
    RealIntervalList pieces;
    size_t j = 0;
    for (const auto i : inter.RealIntervals()) {
      if (!pieces.empty()) {
        const double prev = pieces.back().end;
        const auto implied = implied_domain.RealIntervals();
        while (j < implied.size() && implied[j].end <= prev) ++j;
        // No implied point lies in the open gap (prev,i.start).
        if (j == implied.size() || implied[j].start >= i.start) {
          pieces.back().end = i.end;
          continue;
        }
      }
      pieces.push_back(i);
    }
    return FromRealIntervals(pieces);
  }
  const auto& implied_intervals = implied_domain.IntegerIntervals();
  Domain result;
  auto& output = result.IntegerIntervals();
  if (implied_domain.IsEmpty()) return result;

  int i = 0;
  int64_t min_point;
  int64_t max_point;
  bool started = false;
  for (const ClosedInterval interval : IntegerIntervals()) {
    // We only "close" the new result interval if it cannot be extended by
    // implied_domain.Complement(). The only extension possible look like:
    // interval_:    ...]   [....
    // implied :   ...]       [...  i  ...]
    if (started && implied_intervals[i].start < interval.start) {
      output.push_back({min_point, max_point});
      started = false;
    }

    // Find the two extreme points in interval \inter implied_domain.
    // Always stop the loop at the first interval with and end strictly greater
    // that interval.end.
    for (; i < implied_intervals.size(); ++i) {
      const ClosedInterval current = implied_intervals[i];
      if (current.end >= interval.start && current.start <= interval.end) {
        // Current and interval have a non-empty intersection.
        const int64_t inter_max = std::min(interval.end, current.end);
        if (!started) {
          started = true;
          min_point = std::max(interval.start, current.start);
          max_point = inter_max;
        } else {
          // No need to update the min_point here, and the new inter_max must
          // necessarily be > old one.
          DCHECK_GE(inter_max, max_point);
          max_point = inter_max;
        }
      }
      if (current.end > interval.end) break;
    }
    if (i == implied_intervals.size()) break;
  }
  if (started) {
    output.push_back({min_point, max_point});
  }
  DCHECK(IntervalsAreSortedAndNonAdjacent(output));
  return result;
}

std::vector<int64_t> Domain::FlattenedIntervals() const {
  std::vector<int64_t> result;
  for (const ClosedInterval& interval : IntegerIntervals()) {
    result.push_back(interval.start);
    result.push_back(interval.end);
  }
  return result;
}

bool Domain::operator<(const Domain& other) const {
  if (IsReal() != other.IsReal()) return !IsReal();
  if (IsReal()) {
    const auto a = RealIntervals();
    const auto b = other.RealIntervals();
    return std::lexicographical_compare(
        a.begin(), a.end(), b.begin(), b.end(),
        [](const auto& x, const auto& y) {
          return x.start < y.start || (x.start == y.start && x.end < y.end);
        });
  }
  const auto& d1 = IntegerIntervals();
  const auto& d2 = other.IntegerIntervals();
  const int common_size = std::min(d1.size(), d2.size());
  for (int i = 0; i < common_size; ++i) {
    const ClosedInterval& i1 = d1[i];
    const ClosedInterval& i2 = d2[i];
    if (i1.start < i2.start) return true;
    if (i1.start > i2.start) return false;
    if (i1.end < i2.end) return true;
    if (i1.end > i2.end) return false;
  }
  return d1.size() < d2.size();
}

std::string Domain::ToString() const {
  if (!IsReal()) return IntervalsAsString(IntegerIntervals());
  std::string out = "R";
  if (IsEmpty()) return out + "[]";
  for (const auto interval : RealIntervals()) {
    out += absl::StrFormat("[%.17g,%.17g]", interval.start, interval.end);
  }
  return out;
}

int64_t SumOfKMinValueInDomain(const Domain& domain, int k) {
  int64_t current_sum = 0.0;
  int current_index = 0;
  for (const ClosedInterval interval : domain) {
    if (current_index >= k) break;
    for (int v(interval.start); v <= interval.end; ++v) {
      if (current_index >= k) break;
      current_index++;
      current_sum += v;
    }
  }
  return current_sum;
}

int64_t SumOfKMaxValueInDomain(const Domain& domain, int k) {
  return -SumOfKMinValueInDomain(domain.Negation(), k);
}

SortedDisjointIntervalList::SortedDisjointIntervalList() {}

SortedDisjointIntervalList::SortedDisjointIntervalList(
    const std::vector<int64_t>& starts, const std::vector<int64_t>& ends) {
  InsertIntervals(starts, ends);
}

SortedDisjointIntervalList::SortedDisjointIntervalList(
    const std::vector<int>& starts, const std::vector<int>& ends) {
  InsertIntervals(starts, ends);
}

SortedDisjointIntervalList::SortedDisjointIntervalList(
    const std::vector<ClosedInterval>& intervals) {
  for (ClosedInterval interval : intervals) {
    InsertInterval(interval.start, interval.end);
  }
}

SortedDisjointIntervalList
SortedDisjointIntervalList::BuildComplementOnInterval(int64_t start,
                                                      int64_t end) const {
  SortedDisjointIntervalList interval_list;
  if (start > end) return interval_list;
  int64_t next_start = start;
  for (auto it = FirstIntervalGreaterOrEqual(start); it != this->end(); ++it) {
    const ClosedInterval& interval = *it;
    if (interval.start > end) break;
    if (next_start < interval.start) {
      interval_list.InsertInterval(next_start, interval.start - 1);
    }
    if (interval.end >= end) {
      return interval_list;
    }
    next_start = interval.end + 1;
  }
  if (next_start <= end) {
    interval_list.InsertInterval(next_start, end);
  }
  return interval_list;
}

SortedDisjointIntervalList::Iterator SortedDisjointIntervalList::InsertInterval(
    int64_t start, int64_t end) {
  // start > end could mean an empty interval, but we prefer to LOG(DFATAL)
  // anyway. Really, the user should never give us that.
  if (start > end) {
    LOG(DFATAL) << "Invalid interval: " << ClosedInterval({start, end});
    return intervals_.end();
  }

  auto result = intervals_.insert({start, end});
  if (!result.second) return result.first;  // Duplicate: exit immediately.

  // TODO(user): tune the algorithm below if it proves to be a bottleneck.
  // For example, one could try to avoid an insertion if it's not needed
  // (when the interval merges with a single existing interval or is fully
  // contained by one).

  // Iterate over the previous iterators whose end is after (or almost at) our
  // start. After this, "it1" will point to the first interval that needs to be
  // merged with the current interval (possibly pointing to the current interval
  // itself, if no "earlier" interval should be merged).
  auto it1 = result.first;
  if (start == kint64min) {  // Catch underflows
    it1 = intervals_.begin();
  } else {
    const int64_t before_start = start - 1;
    while (it1 != intervals_.begin()) {
      auto prev_it = it1;
      --prev_it;
      if (prev_it->end < before_start) break;
      it1 = prev_it;
    }
  }

  // Ditto, on the other side: "it2" will point to the interval *after* the last
  // one that should be merged with the current interval.
  auto it2 = result.first;
  if (end == kint64max) {
    it2 = intervals_.end();
  } else {
    const int64_t after_end = end + 1;
    do {
      ++it2;
    } while (it2 != intervals_.end() && it2->start <= after_end);
  }

  // [it1..it2) is the range (inclusive on it1, exclusive on it2) of intervals
  // that should be merged together. We'll set it3 = it2-1 and erase [it1..it3)
  // and set *it3 to the merged interval.
  auto it3 = it2;
  it3--;
  if (it1 == it3) return it3;  // Nothing was merged.
  const int64_t new_start = std::min(it1->start, start);
  const int64_t new_end = std::max(it3->end, end);
  auto it = intervals_.erase(it1, it3);
  // NOTE(user): set iterators point to *const* values. Which is expected,
  // because if one alters a set element's value, then it collapses the set
  // property! But in this very special case, we know that we can just overwrite
  // it->start, so we do it.
  const_cast<ClosedInterval*>(&(*it))->start = new_start;
  const_cast<ClosedInterval*>(&(*it))->end = new_end;
  return it;
}

template <class T>
void SortedDisjointIntervalList::InsertAll(const std::vector<T>& starts,
                                           const std::vector<T>& ends) {
  CHECK_EQ(starts.size(), ends.size());
  for (int i = 0; i < starts.size(); ++i) InsertInterval(starts[i], ends[i]);
}

void SortedDisjointIntervalList::InsertIntervals(
    const std::vector<int64_t>& starts, const std::vector<int64_t>& ends) {
  InsertAll(starts, ends);
}

void SortedDisjointIntervalList::InsertIntervals(const std::vector<int>& starts,
                                                 const std::vector<int>& ends) {
  // TODO(user): treat kint32min and kint32max as their kint64 variants.
  InsertAll(starts, ends);
}

SortedDisjointIntervalList::Iterator
SortedDisjointIntervalList::FirstIntervalGreaterOrEqual(int64_t value) const {
  const auto it = intervals_.upper_bound({value, kint64max});
  if (it == begin()) return it;
  auto it_prev = it;
  it_prev--;
  DCHECK_LE(it_prev->start, value);
  return it_prev->end >= value ? it_prev : it;
}

SortedDisjointIntervalList::Iterator
SortedDisjointIntervalList::LastIntervalLessOrEqual(int64_t value) const {
  const auto it = intervals_.upper_bound({value, kint64max});
  if (it == begin()) return end();
  auto it_prev = it;
  it_prev--;
  return it_prev;
}

std::string SortedDisjointIntervalList::DebugString() const {
  std::string str;
  for (const ClosedInterval& interval : intervals_) {
    str += interval.DebugString();
  }
  return str;
}

}  // namespace operations_research
