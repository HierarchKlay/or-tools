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

LinearExpressionProto LookupVariable(int var) {
  LinearExpressionProto expr;
  expr.add_vars(var);
  expr.add_coeffs(1);
  return expr;
}

bool IsLookupVariable(const LinearExpressionProto& expr) {
  return expr.vars_size() == 1 && expr.coeffs(0) == 1 && expr.offset() == 0;
}

// Constants and variable references retain their integer endpoints and holes.
// Other affine expressions use an outward activity enclosure.
Domain LookupValues(const LinearExpressionProto& expr,
                    const std::vector<Domain>& domains) {
  if (expr.vars().empty()) return Domain(expr.offset());
  if (IsLookupVariable(expr)) return domains[expr.vars(0)];
  return Domain::FromRealIntervals({Activity(expr, domains)});
}

bool RestrictLookup(const LinearExpressionProto& expr, const Domain& allowed,
                    std::vector<Domain>& domains, std::vector<int>& changed) {
  if (allowed.IsEmpty()) return false;
  if (expr.vars().empty()) return allowed.Contains(expr.offset());
  if (!IsLookupVariable(expr)) {
    return Propagate(expr, expr.offset(), EncloseIntervals(allowed), domains,
                     changed);
  }
  Domain& current = domains[expr.vars(0)];
  Domain next = current.IntersectionWith(allowed);
  if (next.IsEmpty()) return false;
  if (current.IsReal() && !next.IsReal()) {
    // Some integer singleton supports have no exact binary64 representation.
    // Enclose them, intersect again to preserve holes, and retain the row.
    next = current.IntersectionWith(next.RealRelaxation());
  }
  if (next != current) {
    current = std::move(next);
    changed.push_back(expr.vars(0));
  }
  return true;
}

// A forbidden point inside a nondegenerate real interval requires an open
// endpoint. Keep that piece and the residual constraint; only prune point
// components that are provably equal to the forbidden value.
bool ExcludeLookupPoint(const LinearExpressionProto& expr, const Domain& point,
                        std::vector<Domain>& domains,
                        std::vector<int>& changed) {
  const Domain values = LookupValues(expr, domains);
  if (!values.OverlapsWith(point)) return true;
  if (values.IsFixed()) return false;
  if (!values.IsReal()) {
    const Domain forbidden = point.IntegerProjection();
    return RestrictLookup(expr, forbidden.Complement(), domains, changed);
  }
  std::vector<Bounds> pieces;
  for (const Bounds i : values.RealIntervals()) {
    if (i.start != i.end || !point.ContainsReal(i.start)) pieces.push_back(i);
  }
  if (pieces.size() == values.RealIntervals().size()) return true;
  return RestrictLookup(expr, Domain::FromRealIntervals(pieces), domains,
                        changed);
}

// Identical expressions must take the same value, including when they are
// not fixed. Structurally different aliased expressions remain constrained
// by the retained row.
template <typename Expressions>
std::vector<int> LookupRepresentatives(const Expressions& exprs) {
  std::vector<std::pair<std::string, int>> ordered;
  for (int i = 0; i < exprs.size(); ++i)
    ordered.emplace_back(exprs[i].SerializeAsString(), i);
  std::sort(ordered.begin(), ordered.end());
  std::vector<int> reps(exprs.size());
  for (int i = 0; i < ordered.size(); ++i) {
    const auto& [key, column] = ordered[i];
    reps[column] = i != 0 && ordered[i - 1].first == key
                       ? reps[ordered[i - 1].second]
                       : column;
  }
  return reps;
}

bool PropagateLookupAllDiff(const AllDifferentConstraintProto& arg,
                            std::vector<Domain>& domains,
                            std::vector<int>& changed) {
  const auto reps = LookupRepresentatives(arg.exprs());
  std::vector<int64_t> integers;
  std::vector<Bounds> reals;
  std::vector<int> unfixed;
  for (int i = 0; i < arg.exprs_size(); ++i) {
    if (reps[i] != i) return false;
    const Domain values = LookupValues(arg.exprs(i), domains);
    if (!values.IsFixed()) {
      unfixed.push_back(i);
    } else if (values.IsReal()) {
      reals.push_back(values.BoundsHull());
    } else {
      integers.push_back(values.FixedValue());
    }
  }
  if (integers.empty() && reals.empty()) return true;
  const int64_t num_integer_points = integers.size();
  const Domain fixed_ints = Domain::FromValues(std::move(integers));
  const Domain fixed_reals = Domain::FromRealIntervals(reals);
  if (fixed_ints.Size() != num_integer_points ||
      fixed_reals.NumIntervals() != reals.size() ||
      fixed_ints.OverlapsWith(fixed_reals))
    return false;
  const Domain integer_allowed =
      fixed_ints.UnionWith(fixed_reals.IntegerProjection()).Complement();
  for (const int i : unfixed) {
    const auto& expr = arg.exprs(i);
    const Domain values = LookupValues(expr, domains);
    if (!values.IsReal()) {
      if (!RestrictLookup(expr, integer_allowed, domains, changed))
        return false;
    } else {
      std::vector<Bounds> pieces;
      for (const Bounds piece : values.RealIntervals()) {
        if (piece.start == piece.end &&
            (fixed_reals.ContainsReal(piece.start) ||
             fixed_ints.ContainsReal(piece.start)))
          continue;
        pieces.push_back(piece);
      }
      if (pieces.size() != values.RealIntervals().size() &&
          !RestrictLookup(expr, Domain::FromRealIntervals(pieces), domains,
                          changed))
        return false;
    }
  }
  return true;
}

bool PropagateLookupElement(const ElementConstraintProto& arg,
                            std::vector<Domain>& domains,
                            std::vector<int>& changed) {
  const bool legacy = !arg.vars().empty();
  const auto index = legacy ? LookupVariable(arg.index()) : arg.linear_index();
  const auto target =
      legacy ? LookupVariable(arg.target()) : arg.linear_target();
  const int size = legacy ? arg.vars_size() : arg.exprs_size();
  const Domain indices = LookupValues(index, domains);
  const Domain targets = LookupValues(target, domains);
  std::vector<int64_t> supported_indices;
  std::vector<Bounds> real_pieces;
  std::vector<ClosedInterval> integer_pieces;
  for (int i = 0; i < size; ++i) {
    if (!indices.Contains(i)) continue;
    const auto value = legacy ? LookupVariable(arg.vars(i)) : arg.exprs(i);
    const Domain common =
        targets.IntersectionWith(LookupValues(value, domains));
    if (common.IsEmpty()) continue;
    supported_indices.push_back(i);
    if (targets.IsReal()) {
      const auto pieces = EncloseIntervals(common);
      real_pieces.insert(real_pieces.end(), pieces.begin(), pieces.end());
    } else {
      integer_pieces.insert(integer_pieces.end(), common.begin(), common.end());
    }
  }
  if (supported_indices.empty()) return false;
  const int only = supported_indices.size() == 1 ? supported_indices[0] : -1;
  if (!RestrictLookup(index, Domain::FromValues(std::move(supported_indices)),
                      domains, changed))
    return false;
  const Domain allowed = targets.IsReal()
                             ? Domain::FromRealIntervals(real_pieces)
                             : Domain::FromIntervals(integer_pieces);
  if (!RestrictLookup(target, allowed, domains, changed)) return false;
  if (only >= 0) {
    const auto value =
        legacy ? LookupVariable(arg.vars(only)) : arg.exprs(only);
    return RestrictLookup(value, LookupValues(target, domains), domains,
                          changed);
  }
  return true;
}

bool PropagateLookupTable(const TableConstraintProto& table,
                          std::vector<Domain>& domains,
                          std::vector<int>& changed) {
  const bool legacy = !table.vars().empty();
  const int width = legacy ? table.vars_size() : table.exprs_size();
  if (width == 0) return true;  // CP proto defines the empty scope as true.
  std::vector<LinearExpressionProto> exprs;
  std::vector<Domain> values;
  for (int i = 0; i < width; ++i) {
    exprs.push_back(legacy ? LookupVariable(table.vars(i)) : table.exprs(i));
    values.push_back(LookupValues(exprs.back(), domains));
  }
  const auto reps = LookupRepresentatives(exprs);
  std::vector<std::vector<int64_t>> supports(width);
  bool found = false;
  for (int start = 0; start < table.values_size(); start += width) {
    bool viable = true;
    int undecided = 0;
    int last = -1;
    for (int i = 0; i < width; ++i) {
      const int64_t label = table.values(start + i);
      if (label != table.values(start + reps[i]) ||
          !values[i].Contains(label)) {
        viable = false;
        break;
      }
      if (i == reps[i] && !values[i].IsFixed()) {
        ++undecided;
        last = i;
      }
    }
    if (!viable) continue;
    found = true;
    if (table.negated()) {
      if (undecided == 0) return false;
      if (undecided == 1 &&
          !ExcludeLookupPoint(exprs[last], Domain(table.values(start + last)),
                              domains, changed))
        return false;
    } else {
      for (int i = 0; i < width; ++i) {
        if (i == reps[i]) supports[i].push_back(table.values(start + i));
      }
    }
  }
  if (table.negated()) return true;
  if (!found) return false;
  for (int i = 0; i < width; ++i) {
    if (i != reps[i]) continue;
    // The tuples name individual integers, even in a real-valued column.
    // Turning {0,1} into the real interval [0,1] would fill the whole gap.
    Domain permitted;
    if (values[i].IsReal()) {
      std::vector<Bounds> points;
      for (const int64_t label : supports[i])
        points.push_back(EncloseInteger(label));
      permitted = Domain::FromRealIntervals(points);
    } else {
      permitted = Domain::FromValues(std::move(supports[i]));
    }
    if (!RestrictLookup(exprs[i], permitted, domains, changed)) return false;
  }
  return true;
}

bool PropagateLookup(const ConstraintProto& ct, std::vector<Domain>& domains,
                     std::vector<int>& changed) {
  switch (ct.constraint_case()) {
    case ConstraintProto::kElement:
      return PropagateLookupElement(ct.element(), domains, changed);
    case ConstraintProto::kAllDiff:
      return PropagateLookupAllDiff(ct.all_diff(), domains, changed);
    case ConstraintProto::kTable:
      return PropagateLookupTable(ct.table(), domains, changed);
    default:
      return true;
  }
}
