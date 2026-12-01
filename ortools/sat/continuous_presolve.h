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

#ifndef ORTOOLS_SAT_CONTINUOUS_PRESOLVE_H_
#define ORTOOLS_SAT_CONTINUOUS_PRESOLVE_H_

#include "absl/status/statusor.h"
#include "ortools/sat/cp_model.pb.h"

namespace operations_research::sat {

struct ContinuousPresolveResult {
  CpModelProto model;
  // False means that no contradiction was proved.
  bool infeasible = false;
};

// Contracts integer and real variable domains of a validated mixed model.
// Propagates active linear and lin_max constraints, keeping every constraint
// and variable index. Mixed input currently supports satisfaction models.
// Returns InvalidArgument for unsupported input schemas or invalid bounds. Uses
// at most max_rounds passes; stopping early is safe even when bounds have not
// reached a fixed point. No search is performed. When infeasible is true, model
// is the original input.
absl::StatusOr<ContinuousPresolveResult> PresolveContinuousCpModel(
    const CpModelProto& input, int max_rounds = 16);

}  // namespace operations_research::sat

#endif  // ORTOOLS_SAT_CONTINUOUS_PRESOLVE_H_
