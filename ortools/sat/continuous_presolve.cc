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

#include <string>
#include <vector>

#include "absl/status/status.h"
#include "ortools/sat/cp_model_checker.h"
#include "ortools/sat/cp_model_presolve.h"
#include "ortools/sat/model.h"
#include "ortools/sat/presolve_context.h"
#include "ortools/sat/sat_parameters.pb.h"
#include "ortools/util/sorted_interval_list.h"

namespace operations_research::sat {

absl::StatusOr<ContinuousPresolveResult> PresolveContinuousCpModel(
    const CpModelProto& input, int max_rounds) {
  if (max_rounds <= 0) {
    return absl::InvalidArgumentError("max_rounds must be positive");
  }
  if (!ClosedRealInterval::SupportsOutwardRounding()) {
    return absl::FailedPreconditionError(
        "presolve requires binary64 evaluation of double intermediates, "
        "round-to-nearest, gradual underflow, and rounding-safe arithmetic");
  }
  const std::string error = ValidateMixedCpModel(input);
  if (!error.empty()) return absl::InvalidArgumentError(error);
  ContinuousPresolveResult result{input};
  Model model;
  model.GetOrCreate<SatParameters>()->set_max_presolve_iterations(max_rounds);
  CpModelProto mapping;
  std::vector<int> indices;
  PresolveContext context(&model, &result.model, &mapping);
  // This API retains constraints and IDs even for all-integer input.
  context.UseDomainPropagationWithIdentityMapping();
  const CpSolverStatus status = PresolveCpModel(&context, &indices);
  if (status == CpSolverStatus::INFEASIBLE) {
    result.infeasible = true;
  } else if (status != CpSolverStatus::UNKNOWN) {
    return absl::InternalError("unexpected status from mixed presolve");
  }
  return result;
}

}  // namespace operations_research::sat
