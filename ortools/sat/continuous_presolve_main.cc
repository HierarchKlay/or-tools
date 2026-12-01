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

#include <iostream>
#include <string>

#include "google/protobuf/io/zero_copy_stream_impl.h"
#include "google/protobuf/text_format.h"
#include "ortools/sat/continuous_presolve.h"
#include "ortools/sat/cp_model.pb.h"

// Reads a text-format CpModelProto on stdin. An empty stdout on error keeps
// redirected model files from being mistaken for successful presolve results.
int main() {
  operations_research::sat::CpModelProto input;
  google::protobuf::io::IstreamInputStream stream(&std::cin);
  if (!google::protobuf::TextFormat::Parse(&stream, &input) || std::cin.bad()) {
    std::cerr << "Invalid CpModelProto text on stdin.\n";
    return 2;
  }
  const auto result =
      operations_research::sat::PresolveContinuousCpModel(input);
  if (!result.ok()) {
    std::cerr << result.status() << '\n';
    return 2;
  }
  if (result->infeasible) {
    std::cerr << "INFEASIBLE\n";
    return 3;
  }
  std::string output;
  if (!google::protobuf::TextFormat::PrintToString(result->model, &output)) {
    std::cerr << "Could not serialize the presolved model.\n";
    return 1;
  }
  std::cout << output << std::flush;
  return std::cout.good() ? 0 : 1;
}
