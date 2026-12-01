#!/usr/bin/env python3
"""Compare two real sat_runner builds on textprotos from the legacy C++ tests.

Run directly with --baseline and --candidate. For sequential builds, record a
snapshot with --baseline and --write-baseline, then use --read-baseline and
--candidate. Use the same pinned --source-root for both runs.
"""

import argparse
import difflib
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


# Each named test begins by parsing its input model as a raw textproto literal.
# The tuple records the expected status and objective; None denotes feasibility.
CASES = {
    "cp_model_presolve_test.cc": {
        "BoolAndWithDuplicate": ("OPTIMAL", None),
        "LinearConstraintWithGcd": ("OPTIMAL", None),
        "LinearConstraintWithGcdInfeasible": ("INFEASIBLE", None),
        "FixedAllDifferent": ("OPTIMAL", None),
        "CanonicalBinaryVarAndTable": ("OPTIMAL", None),
        "ReduceDomainsInAutomaton": ("OPTIMAL", None),
        "TriviallyUnsatCumulative": ("INFEASIBLE", None),
        "IntProdWithAffineRelation": ("OPTIMAL", 0),
        "ConversionToBoolOr": ("OPTIMAL", 1),
        "ExpandMinimizeObjectiveWithLimitingLinearEquation": ("OPTIMAL", -15),
        "InnerObjectiveLowerBound": ("OPTIMAL", 8),
    },
    "cp_model_checker_test.cc": {"LinMax": ("OPTIMAL", None)},
}
PARAMS = "num_workers:1 random_seed:1 fill_tightened_domains_in_response:true"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load_models(source_root):
    models = {}
    for filename, cases in CASES.items():
        source = (source_root / "ortools" / "sat" / filename).read_text()
        for name in cases:
            pattern = (
                rf"\bTEST\(\w+,\s*{name}\)\s*\{{\s*const\s+CpModelProto\s+\w+"
                r'\s*=\s*ParseTestProto\(R"pb\((.*?)\)pb"\);'
            )
            matches = re.findall(pattern, source, re.DOTALL)
            if len(matches) != 1:
                raise ValueError(f"Expected one initial model in {filename}/{name}")
            models[name] = (matches[0], *cases[name])
    return models


def run_models(runner, models, timeout):
    results = {}
    for name, (model, status, optimum) in models.items():
        with tempfile.TemporaryDirectory(prefix=f"sat-{name}-") as scratch:
            work = Path(scratch)
            (work / "input.pb.txt").write_text(model)
            args = [
                str(runner),
                "--input=input.pb.txt",
                "--output=response.txt",
                f"--params={PARAMS}",
                "--cp_model_dump_models=true",
                "--cp_model_dump_prefix=dump-",
            ]
            process = subprocess.run(
                args, cwd=work, capture_output=True, text=True, timeout=timeout
            )
            # sat_runner uses SAT competition exit codes even for CpModelProto.
            expected_code = 20 if status == "INFEASIBLE" else 10
            if process.returncode != expected_code:
                raise ValueError(
                    f"{runner}: {name} returned {process.returncode}, expected "
                    f"{expected_code}\n{process.stderr[-3000:]}"
                )
            response = (work / "response.txt").read_text()
            fields = dict(re.findall(r"^(\w+): (\S+)$", response, re.MULTILINE))
            if fields.get("status") != status:
                raise ValueError(f"{runner}: {name} expected {status}\n{response}")
            # In proto3, absent scalar objective and best bound both mean zero.
            if optimum is not None and any(
                float(fields.get(field, 0)) != optimum
                for field in ("objective_value", "best_objective_bound")
            ):
                raise ValueError(f"{runner}: {name} expected optimum {optimum}\n{response}")
            row = {
                "input_sha256": digest(model.encode()),
                "status": status,
                "optimum": optimum,
                "tightened_variables": re.findall(
                    r"^tightened_variables \{.*?^\}", response, re.MULTILINE | re.DOTALL
                ),
            }
            # An early proof of infeasibility need not produce either model.
            for kind in ("presolved_model", "mapping_model"):
                dump = work / f"dump-{kind}.pb.txt"
                if dump.exists():
                    row[kind] = digest(dump.read_bytes())
                elif status == "OPTIMAL":
                    raise ValueError(f"{runner}: {name} did not write {dump.name}")
            results[name] = row
    return results


def as_json(results):
    return json.dumps(results, indent=2, sort_keys=True) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    reference = parser.add_mutually_exclusive_group(required=True)
    reference.add_argument("--baseline", type=Path, help="pinned base sat_runner executable")
    reference.add_argument("--read-baseline", type=Path, help="previous reference snapshot")
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--candidate", type=Path, help="candidate sat_runner executable")
    target.add_argument("--write-baseline", type=Path, help="record reference results as JSON")
    parser.add_argument("--source-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--timeout", type=int, default=60, help="seconds per case and runner")
    args = parser.parse_args()
    if args.read_baseline and args.write_baseline:
        parser.error("--write-baseline requires --baseline")
    if args.baseline and args.candidate and args.baseline.samefile(args.candidate):
        parser.error("baseline and candidate must be different builds")
    models = load_models(args.source_root)
    if args.baseline:
        reference_results = run_models(args.baseline.resolve(), models, args.timeout)
    else:
        reference_results = json.loads(args.read_baseline.read_text())
    if args.write_baseline:
        args.write_baseline.write_text(as_json(reference_results))
        print(f"Recorded {len(models)} legacy cases in {args.write_baseline}")
        return 0
    results = run_models(args.candidate.resolve(), models, args.timeout)
    if results != reference_results:
        sys.stderr.writelines(difflib.unified_diff(
            as_json(reference_results).splitlines(keepends=True),
            as_json(results).splitlines(keepends=True),
            fromfile="baseline", tofile="candidate",
        ))
        return 1
    print(f"Matched {len(models)} legacy integer cases, including presolved and mapping models.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.TimeoutExpired) as error:
        sys.exit(str(error))
