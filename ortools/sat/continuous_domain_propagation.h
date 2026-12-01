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

#ifndef ORTOOLS_SAT_CONTINUOUS_DOMAIN_PROPAGATION_H_
#define ORTOOLS_SAT_CONTINUOUS_DOMAIN_PROPAGATION_H_

#include <vector>

#include "ortools/sat/cp_model.pb.h"
#include "ortools/util/sorted_interval_list.h"

namespace operations_research::sat {

// One propagation pass on a validated constraint in a mixed model. The domain
// vector uses model variable indices and contains no empty domains. Callers
// must have checked ClosedRealInterval::SupportsOutwardRounding(). Returns
// false on a proven contradiction and appends each strictly contracted variable
// to changed.
bool PropagateContinuousConstraint(const CpModelProto& model, int c,
                                   std::vector<Domain>& domains,
                                   std::vector<int>& changed);

// Projects the raw objective activity, excluding its display offset and scale.
// Requires a present real domain or a nonempty integer domain. The same
// change-tracking and validation contract as above applies.
bool PropagateObjectiveDomain(const CpObjectiveProto& objective,
                              std::vector<Domain>& domains,
                              std::vector<int>& changed);

}  // namespace operations_research::sat

#endif  // ORTOOLS_SAT_CONTINUOUS_DOMAIN_PROPAGATION_H_
