"""Cross-check public CP-SAT presolve and residual models on exact mixed witnesses."""

import argparse
from fractions import Fraction
import math
from pathlib import Path
import random
import re
import subprocess
import tempfile


def affine(var, coefficient=1):
    return f"vars: {var} coeffs: {coefficient}"


def make_case(numerator, denominator, choose):
    """Two adjacent unit jobs; the reservoir never dips below zero."""
    x = Fraction(numerator, denominator)
    start = x + 1
    # ID order matters to both response.tightened_variables and stored models.
    witnesses = {
        "x": x,
        "choose": choose,
        "square": x * x,
        "maximum": max(x, choose),
        "selected": x * x if choose else x,
        "middle": start,
        "capacity": Fraction(1, 2),
        "present": 1,
        "lattice": 2**53 + 1,
    }
    variables = [
        'name: "x" real_domain { intervals: [0, 1, 2, 3] }',
        'name: "choose" domain: [0, 1]',
        'name: "square" real_domain { intervals: [-5, 10] }',
        'name: "maximum" real_domain { intervals: [-4, 4] }',
        'name: "selected" real_domain { intervals: [-4, 10] }',
        'name: "middle" real_domain { intervals: [0, 6] }',
        'name: "capacity" real_domain { intervals: [0.5, 0.5] }',
        'name: "present" domain: [1, 1]',
        f'name: "lattice" domain: [{2**53}, {2**53+2}]',
    ]
    rows = [
        f'linear {{ vars: 0 coeffs: {denominator} real_domain {{ intervals: [{numerator}, {numerator}] }} }}',
        f'linear {{ vars: 1 coeffs: 1 domain: [{choose}, {choose}] }}',
        f'int_prod {{ target {{ {affine(2)} }} exprs {{ {affine(0)} }} exprs {{ {affine(0)} }} }}',
        f'lin_max {{ target {{ {affine(3)} }} exprs {{ {affine(0)} }} exprs {{ {affine(1)} }} }}',
        f'element {{ linear_target {{ {affine(4)} }} linear_index {{ {affine(1)} }} '
        f'exprs {{ {affine(0)} }} exprs {{ {affine(2)} }} }}',
        f'interval {{ start {{ {affine(0)} }} size {{ offset: 1 }} end {{ {affine(5)} }} }}',
        f'enforcement_literal: 7 interval {{ start {{ {affine(5)} }} size {{ offset: 1 }} '
        f'end {{ {affine(0)} offset: 2 }} }}',
        'no_overlap { intervals: [5, 6] }',
        f'cumulative {{ intervals: [5, 6] demands {{ {affine(6)} }} demands {{ {affine(6)} }} '
        f'capacity {{ {affine(6)} }} }}',
        # +1 and -1 at the boundary must be batched. The level is always zero.
        f'reservoir {{ min_level: 0 max_level: 0 time_exprs {{ {affine(5)} }} '
        f'time_exprs {{ {affine(0)} offset: 1 }} level_changes {{ offset: 1 }} '
        'level_changes { offset: -1 } }',
        f'linear {{ vars: [8, 7] coeffs: [1, {-2**53-1}] domain: [0, 0] }}',
    ]
    parts = ['name: "exact_witness"']
    parts.extend(f"variables {{ {var} }}" for var in variables)
    parts.extend(f'constraints {{ name: "r{i}" {row} }}' for i, row in enumerate(rows))
    parts += [
        "floating_point_objective { vars: [0, 1] coeffs: [0.25, -1.5] maximize: true }",
        "solution_hint { vars: 7 values: 1 real_vars: 6 real_values: 0.5 }",
        "assumptions: 7",
    ]
    return "\n".join(parts), witnesses, len(rows)


def fields(text, key):
    """Top-level message contents in the standard protobuf TextFormat printer."""
    return re.findall(rf"^{key} \{{\n(.*?)^\}}$", text, re.MULTILINE | re.DOTALL)


def message_name(row):
    match = re.search(r'^  name: "(\w+)"$', row, re.MULTILINE)
    if not match:
        raise ValueError(f"missing expected name in {row}")
    return match[1]


def domains(text, key, witnesses):
    result = {}
    for row in fields(text, key):
        name = message_name(row)
        if name not in witnesses:
            raise ValueError(f"unexpected {key}.{name}")
        is_real = "real_domain {" in row
        field = "intervals" if is_real else "domain"
        raw = re.findall(rf"^\s+{field}: (\S+)$", row, re.MULTILINE)
        if not raw or len(raw) % 2:
            raise ValueError(f"{key}.{name}: malformed endpoint list {raw}")
        # Interpret decimal text exactly as the displayed binary64, not as a
        # rational decimal; large integer literals never pass through float.
        values = [float(v) if is_real else int(v) for v in raw]
        exact = [Fraction(v) if math.isfinite(v) else v for v in values]
        pieces = list(zip(exact[::2], exact[1::2]))
        if not any(lo <= witnesses[name] <= hi for lo, hi in pieces):
            raise ValueError(f"{key}.{name}: lost witness {witnesses[name]} in {pieces}")
        if name in result:
            raise ValueError(f"{key}.{name}: duplicate")
        result[name] = pieces
    if list(result) != list(witnesses):
        raise ValueError(f"{key}: IDs changed or output missing: {list(result)}")
    return result


def run_public(runner, work, model, extra=""):
    in_file, out_file = work / "input.pb.txt", work / "response.txt"
    in_file.write_text(model)
    out_file.unlink(missing_ok=True)
    params = ("num_workers:1 stop_after_presolve:true fill_tightened_domains_in_response:true "
              "ignore_names:false")
    cmd = [runner, f"--input={in_file}", f"--output={out_file}", f"--params={params} {extra}"]
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=30)
    if proc.returncode not in (0, 20) or not out_file.exists():
        raise ValueError(f"sat_runner failed with {proc.returncode}: {proc.stderr[-1200:]}")
    response = out_file.read_text()
    match = re.search(r"^status: (\w+)$", response, re.MULTILINE)
    # UNKNOWN is proto3 enum value zero and may be absent in text format.
    return match[1] if match else "UNKNOWN", response


def check_case(runner, presolver, work, fit, controls):
    model, witness, row_count = fit
    result = subprocess.run([presolver], input=model, capture_output=True, text=True, timeout=30)
    if result.returncode:
        raise ValueError(f"standalone presolve failed ({result.returncode}): {result.stderr}")
    reduced = domains(result.stdout, "variables", witness)
    names = [message_name(row) for row in fields(result.stdout, "constraints")]
    if names != [f"r{i}" for i in range(row_count)]:
        raise ValueError("residual constraint IDs or names changed")
    objective = fields(result.stdout, "floating_point_objective")
    hint = fields(result.stdout, "solution_hint")
    if (len(objective) != 1 or objective[0].split() !=
            "vars: 0 vars: 1 coeffs: 0.25 coeffs: -1.5 maximize: true".split()
            or len(hint) != 1 or hint[0].split() !=
            "vars: 7 values: 1 real_vars: 6 real_values: 0.5".split()
            or not re.search(r"^assumptions: 7$", result.stdout, re.MULTILINE)):
        raise ValueError("residual changed objective, hint, or assumptions")

    status, response = run_public(runner, work, model, "max_presolve_iterations:16")
    if status != "UNKNOWN":
        raise ValueError(f"feasible model returned {status}: {response}")
    public = domains(response, "tightened_variables", witness)
    if public != reduced:
        raise ValueError(f"native and standalone domains disagree: {public} vs {reduced}")
    for name in ("x", "choose", "square", "maximum", "selected", "middle"):
        bounds = public[name]
        if len(bounds) != 1 or bounds[0][1] - bounds[0][0] > Fraction(1, 10**12):
            raise ValueError(f"native presolve did not propagate {name}: {bounds}")
    if controls:
        for limits in ("max_time_in_seconds:0", "cp_model_presolve:false"):
            status, response = run_public(runner, work, model, limits)
            if status != "UNKNOWN":
                raise ValueError(f"limited presolve returned {status}")
            unchanged = domains(response, "tightened_variables", witness)
            if unchanged["x"] != [(0, 1), (2, 3)]:
                raise ValueError(f"expected untouched real variable with {limits}")
        # The same source model, with a false unconditional real row.
        impossible = model + "\nconstraints { linear { vars: 0 coeffs: 0 real_domain { intervals: [1, 1] } } }"
        status, response = run_public(runner, work, impossible)
        if status != "INFEASIBLE":
            raise ValueError(f"expected contradiction, got {response}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runner", type=Path, required=True)
    parser.add_argument("--presolver", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=261201)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    with tempfile.TemporaryDirectory(prefix="cp-witness-") as scratch:
        for i in range(24):
            den = rng.choice([3, 5, 7, 11])
            num = (2 * den if i % 2 else 0) + rng.randrange(1, den)
            fit = make_case(num, den, (i // 2) % 2)
            try:
                check_case(args.runner.resolve(), args.presolver.resolve(), Path(scratch), fit, i == 0)
            except (ValueError, subprocess.TimeoutExpired) as error:
                raise SystemExit(f"seed={args.seed} case={i}: {error}\n{fit[0]}") from error
    print(f"Verified 24 mixed native/standalone witness cases, seed={args.seed}.")


if __name__ == "__main__":
    main()
