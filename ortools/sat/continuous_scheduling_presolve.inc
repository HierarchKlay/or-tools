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

// Included inside the continuous presolver's anonymous namespace so that each
// scheduling rule uses the same outward-rounded affine activity and projection.

bool RestrictScheduleExpr(const LinearExpressionProto& expr, Bounds limits,
                          std::vector<Domain>& domains,
                          std::vector<int>& changed) {
  return limits.start <= limits.end &&
         Propagate(expr, expr.offset(), {limits}, domains, changed);
}

bool PropagatePerformedInterval(const IntervalConstraintProto& interval,
                                std::vector<Domain>& domains,
                                std::vector<int>& changed) {
  if (!RestrictScheduleExpr(interval.size(), {0, kInf}, domains, changed)) {
    return false;
  }
  const Bounds duration = Activity(interval.size(), domains);
  if (!RestrictScheduleExpr(interval.end(),
                            Add(Activity(interval.start(), domains), duration),
                            domains, changed)) {
    return false;
  }
  const Bounds end = Activity(interval.end(), domains);
  if (!RestrictScheduleExpr(interval.start(), Subtract(end, duration), domains,
                            changed)) {
    return false;
  }
  return RestrictScheduleExpr(
      interval.size(), Subtract(end, Activity(interval.start(), domains)),
      domains, changed);
}

struct ScheduleOrder {
  const IntervalConstraintProto& before;
  const IntervalConstraintProto& after;
};

// At least one of the given weak precedences must hold. Equality is feasible
// even for an interval of length zero: two boxes can meet at a boundary.
bool PropagateScheduleOrders(absl::Span<const ScheduleOrder> orders,
                             std::vector<Domain>& domains,
                             std::vector<int>& changed) {
  const ScheduleOrder* candidate = nullptr;
  for (const ScheduleOrder& order : orders) {
    const Bounds end = Activity(order.before.end(), domains);
    const Bounds start = Activity(order.after.start(), domains);
    if (end.end <= start.start) return true;
    if (end.start > start.end) continue;
    if (candidate != nullptr) return true;
    candidate = &order;
  }
  if (candidate == nullptr) return false;
  const auto& end = candidate->before.end();
  const auto& start = candidate->after.start();
  return RestrictScheduleExpr(end, {-kInf, Activity(start, domains).end},
                              domains, changed) &&
         RestrictScheduleExpr(start, {Activity(end, domains).start, kInf},
                              domains, changed);
}

bool PropagateDisjunctiveSchedule(const ConstraintProto& ct,
                                  const CpModelProto& model,
                                  std::vector<Domain>& domains,
                                  std::vector<int>& changed) {
  // A rectangle participates only if both of its intervals are performed.
  const bool two_dimensional = ct.has_no_overlap_2d();
  const auto& xs = two_dimensional ? ct.no_overlap_2d().x_intervals()
                                   : ct.no_overlap().intervals();
  const auto& ys = ct.no_overlap_2d().y_intervals();
  struct Window {
    double earliest_start;
    double latest_end;
    int index;
  };
  std::vector<Window> present;
  for (int i = 0; i < xs.size(); ++i) {
    if (Active(model.constraints(xs[i]), domains) &&
        (!two_dimensional || Active(model.constraints(ys[i]), domains))) {
      const auto& x = model.constraints(xs[i]).interval();
      present.push_back({Activity(x.start(), domains).start,
                         Activity(x.end(), domains).end, i});
    }
  }
  // Disjoint time windows already satisfy a precedence on this axis. Cached
  // bounds remain conservative as the pairwise rules subsequently tighten them.
  std::sort(
      present.begin(), present.end(), [](const Window& a, const Window& b) {
        return a.earliest_start < b.earliest_start ||
               (a.earliest_start == b.earliest_start && a.index < b.index);
      });
  for (int a = 0; a < present.size(); ++a) {
    const int i = present[a].index;
    const auto& xi = model.constraints(xs[i]).interval();
    for (int b = a + 1; b < present.size(); ++b) {
      if (present[a].latest_end <= present[b].earliest_start) break;
      const int j = present[b].index;
      const auto& xj = model.constraints(xs[j]).interval();
      if (two_dimensional) {
        const auto& yi = model.constraints(ys[i]).interval();
        const auto& yj = model.constraints(ys[j]).interval();
        if (!PropagateScheduleOrders({{xi, xj}, {xj, xi}, {yi, yj}, {yj, yi}},
                                     domains, changed)) {
          return false;
        }
      } else if (!PropagateScheduleOrders({{xi, xj}, {xj, xi}}, domains,
                                          changed)) {
        return false;
      }
    }
  }
  return true;
}

bool PropagateCumulativeSchedule(const CumulativeConstraintProto& ct,
                                 const CpModelProto& model,
                                 std::vector<Domain>& domains,
                                 std::vector<int>& changed) {
  // Cumulative requires nonnegative capacity even when it has no tasks.
  const Bounds capacity = Activity(ct.capacity(), domains);
  double required = 0;
  std::vector<std::pair<double, double>> events;
  for (int i = 0; i < ct.intervals_size(); ++i) {
    const auto& presence = model.constraints(ct.intervals(i));
    if (!Active(presence, domains)) continue;
    const auto& task = presence.interval();
    const double latest_start = Activity(task.start(), domains).end;
    const double earliest_end = Activity(task.end(), domains).start;
    const bool has_mandatory_part = latest_start < earliest_end;
    // For a possibly empty task whose mandatory part is empty, capacity may be
    // lower than its demand: the solution may choose duration zero.
    if (!has_mandatory_part && Activity(task.size(), domains).start <= 0) {
      continue;
    }
    const auto& demand = ct.demands(i);
    if (!RestrictScheduleExpr(demand, {0, capacity.end}, domains, changed)) {
      return false;
    }
    const double min_demand = std::max(0.0, Activity(demand, domains).start);
    required = std::max(required, min_demand);
    if (has_mandatory_part && min_demand > 0) {
      events.emplace_back(latest_start, min_demand);
      events.emplace_back(earliest_end, -min_demand);
    }
  }

  // Only the compulsory half-open parts contribute to this profile. At a
  // shared endpoint take departures before arrivals; compare capacity only
  // after all events there. Each delta is an exact binary64 number. Summing
  // them downward preserves a lower bound even when processing departures.
  std::sort(events.begin(), events.end());
  Bounds load = {0, 0};
  for (std::size_t i = 0; i < events.size();) {
    const double time = events[i].first;
    do {
      const double delta = events[i++].second;
      load = Add(load, {delta, delta});
    } while (i < events.size() && events[i].first == time);
    required = std::max(required, load.start);
  }
  return RestrictScheduleExpr(ct.capacity(), {required, kInf}, domains,
                              changed);
}

bool PropagateScheduling(const ConstraintProto& ct, const CpModelProto& model,
                         std::vector<Domain>& domains,
                         std::vector<int>& changed) {
  if (ct.has_interval()) {
    return PropagatePerformedInterval(ct.interval(), domains, changed);
  }
  if (ct.has_cumulative()) {
    return PropagateCumulativeSchedule(ct.cumulative(), model, domains,
                                       changed);
  }
  return PropagateDisjunctiveSchedule(ct, model, domains, changed);
}
