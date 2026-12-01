#!/usr/bin/env bash
# Run the integer differential, original C++ tests and mixed-domain oracles.
set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo "Usage: bash check.sh ORIGINAL_SOURCE ORIGINAL_BUILD CANDIDATE_BUILD" >&2
  exit 2
fi
root=$(cd "$(dirname "$0")/../.." && pwd)
original=$(cd "$1" && pwd)
mkdir -p "$2" "$3"
original_build=$(cd "$2" && pwd)
candidate_build=$(cd "$3" && pwd)
if [[ "$original" == "$root" || "$original_build" == "$candidate_build" ]]; then
  echo "Use separate checkouts and build directories for the two revisions." >&2
  exit 2
fi
jobs=${CMAKE_BUILD_PARALLEL_LEVEL:-3}
options=(-G Ninja -DBUILD_DEPS=ON -DBUILD_TESTING=ON -DBUILD_MATH_OPT=ON
         -DBUILD_SAMPLES=OFF -DBUILD_EXAMPLES=OFF -DBUILD_FLATZINC=OFF
         -DUSE_COINOR=OFF -DUSE_HIGHS=OFF -DUSE_PDLP=OFF -DUSE_SCIP=OFF
         -DUSE_XPRESS=OFF "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE:-Release}")
cmake -S "$original" -B "$original_build" "${options[@]}"
cmake --build "$original_build" --parallel "$jobs" --target sat_runner
cmake -S "$root" -B "$candidate_build" "${options[@]}"
cmake --build "$candidate_build" --parallel "$jobs" --target sat_runner \
  continuous_presolve sat_continuous_presolve_test util_sorted_interval_list_test \
  sat_cp_model_checker_test sat_cp_model_copy_test sat_cp_constraint_presolve_test \
  sat_cp_model_presolve_test
ctest --test-dir "$candidate_build" --output-on-failure --no-tests=error \
  -R '^cxx_(util_sorted_interval_list|sat_(cp_model_checker|cp_model_copy|cp_constraint_presolve|continuous_presolve))_test$'
# Upstream disables this test in CTest. Invoke the actual binary.
"$candidate_build/bin/sat_cp_model_presolve_test"
scripts="$root/tools/continuous_presolve"
python3 "$scripts/compare_integer_models.py" --source-root "$original" \
  --baseline "$original_build/bin/sat_runner" --candidate "$candidate_build/bin/sat_runner"
python3 "$scripts/check_real_arithmetic.py" --tool "$candidate_build/bin/continuous_presolve"
"$candidate_build/bin/continuous_presolve" < "$scripts/mixed_max.textproto"
# Verify the mixed schema cannot enter the standard integer search.
response="$candidate_build/mixed-model-integer-response.txt"
"$candidate_build/bin/sat_runner" --input="$scripts/mixed_max.textproto" --output="$response"
grep -qx 'status: MODEL_INVALID' "$response"
