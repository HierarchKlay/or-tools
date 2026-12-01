#!/usr/bin/env bash
# Run the integer differential, original C++ tests and mixed-domain oracles.
set -euo pipefail
if [[ $# -lt 3 || $# -gt 4 ]]; then
  echo "Usage: bash check.sh ORIGINAL_SOURCE ORIGINAL_BUILD CANDIDATE_BUILD [sat|native]" >&2
  exit 2
fi
case "${4:-sat}" in
  sat) suites='^cxx_(sat|util)_.*_test$' ;;
  native) suites='^cxx_' ;;
  *) echo "Unknown native test scope: $4" >&2; exit 2 ;;
esac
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
ctest --test-dir "$candidate_build" --show-only=json-v1 -R "$suites" \
  > "$candidate_build/selected-ctest.json"
# The CMake test helper registers "cxx_<target>". The packing fixture has a
# different test and executable name because it supplies a data-file argument.
targets=$(python3 - "$candidate_build/selected-ctest.json" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as registry:
    suites = json.load(registry)["tests"]
fixtures = {"cxx_packing_vector_bin_packing": "vector_bin_packing"}
names = [fixtures.get(s["name"], s["name"][4:]) for s in suites
         if not any(p["name"] == "DISABLED" and p["value"] for p in s.get("properties", []))]
if not names:
    sys.exit("No enabled CTest suites found in requested scope.")
print("\n".join(names))
PY
)
test_targets=()
while IFS= read -r target; do test_targets+=("$target"); done <<< "$targets"
cmake --build "$candidate_build" --parallel "$jobs" --target sat_runner \
  continuous_presolve sat_cp_model_presolve_test "${test_targets[@]}"
ctest --test-dir "$candidate_build" --output-on-failure --no-tests=error \
  --parallel "${CTEST_PARALLEL_LEVEL:-2}" -R "$suites"
# Upstream disables this test in CTest. Invoke the actual binary.
(cd "$root" && "$candidate_build/bin/sat_cp_model_presolve_test")
scripts="$root/tools/continuous_presolve"
python3 "$scripts/compare_integer_models.py" --source-root "$original" \
  --baseline "$original_build/bin/sat_runner" --candidate "$candidate_build/bin/sat_runner"
python3 "$scripts/check_real_arithmetic.py" --tool "$candidate_build/bin/continuous_presolve"
python3 "$scripts/check_public_witnesses.py" --runner "$candidate_build/bin/sat_runner" \
  --presolver "$candidate_build/bin/continuous_presolve"
"$candidate_build/bin/continuous_presolve" < "$scripts/mixed_max.textproto"
# Verify the mixed schema cannot enter the standard integer search.
response="$candidate_build/mixed-model-integer-response.txt"
"$candidate_build/bin/sat_runner" --input="$scripts/mixed_max.textproto" --output="$response"
grep -qx 'status: MODEL_INVALID' "$response"
