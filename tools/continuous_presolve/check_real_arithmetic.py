"""Generate unary CpModelProtos and verify their presolved bounds with Fraction."""

import argparse
import math
from pathlib import Path
import random
import re
import struct
import subprocess
import sys
from fractions import Fraction


def make_cases(seed, count):
    # Integers in the proto are exact, including coefficients beyond 2**53.
    yield "half", 2, 1.0
    yield "third", 3, 1.0
    yield "smallest_subnormal", -3, math.ulp(0.0)
    yield "max_double", -1, sys.float_info.max
    yield "rounded_coefficient", 2**53 + 1, float(2**53)
    yield "min_int64", -(2**63), 1.0
    rng = random.Random(seed)
    for i in range(count):
        while True:
            rhs = struct.unpack(">d", rng.getrandbits(64).to_bytes(8, "big"))[0]
            if math.isfinite(rhs):
                break
        coeff = rng.randint(-(2**63), 2**63 - 1) or 1
        yield f"random_{i:04d}", coeff, rhs


def model_text(name, coeff, rhs):
    return (
        f'name: "{name}"\n'
        'variables { name: "x" real_domain { intervals: [-inf, inf] } }\n'
        'constraints { linear { vars: 0 '
        f'coeffs: {coeff} real_domain {{ intervals: [{rhs!r}, {rhs!r}] }}'
        ' } }\n'
    )


def verify(tool, model, coeff, rhs):
    result = subprocess.run(
        [tool], input=model, text=True, capture_output=True, timeout=30
    )
    if result.returncode:
        raise ValueError(f"exit {result.returncode}: {result.stderr.strip()}")
    # TextFormat prints the single variable before the constraints. Only read
    # bounds from its named submessage, never the similarly named row RHS.
    var = re.search(r'\bvariables\s*\{\s*name:\s*"x"\s*real_domain\s*\{([^{}]*)\}',
                    result.stdout)
    if not var:
        raise ValueError("missing variable or real domain")
    bounds = [float(v) for v in re.findall(r'\bintervals:\s*([^\s}]+)', var[1])]
    if len(bounds) != 2 or not all(math.isfinite(v) for v in bounds):
        raise ValueError(f"expected one finite interval, got {bounds}")
    root = Fraction.from_float(rhs) / coeff
    lo, hi = map(Fraction.from_float, bounds)
    if not lo <= root <= hi:
        raise ValueError(f"{bounds} excludes the exact root {root}")
    # For small coefficients the endpoints used by the contractor are exact.
    # Requiring adjacent doubles prevents a vacuous [-inf,inf] pass.
    if abs(coeff) <= 2**53 and bounds[0] != bounds[1]:
        if math.nextafter(bounds[0], math.inf) != bounds[1]:
            raise ValueError(f"excess interval width {bounds}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, help="continuous_presolve executable")
    parser.add_argument("--emit-dir", type=Path, help="also write individual textprotos")
    parser.add_argument("--seed", type=int, default=20261201)
    parser.add_argument("--random-cases", type=int, default=100)
    args = parser.parse_args()
    if (not args.tool and not args.emit_dir) or args.random_cases < 0:
        parser.error("choose --tool or --emit-dir and a nonnegative case count")
    if args.emit_dir:
        args.emit_dir.mkdir(parents=True, exist_ok=True)
    for name, coeff, rhs in make_cases(args.seed, args.random_cases):
        case = model_text(name, coeff, rhs)
        if args.emit_dir:
            (args.emit_dir / f"{name}.textproto").write_text(case, encoding="utf-8")
        if args.tool:
            try:
                verify(args.tool.resolve(), case, coeff, rhs)
            except (ValueError, subprocess.TimeoutExpired) as error:
                sys.exit(f"{name} (seed {args.seed}): {error}\n{case}")
    action = "verified" if args.tool else "generated"
    print(f"{action} {6 + args.random_cases} real arithmetic cases, seed={args.seed}")


if __name__ == "__main__":
    main()
