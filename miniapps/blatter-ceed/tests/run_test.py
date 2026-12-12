#!/usr/bin/env python3
"""Test driver of the Blatter mini-app (used by CTest; see CMakeLists.txt).

  run_test.py [common options] solve CASE [-- solver options]
  run_test.py [common options] pair  CASE [-- solver options]
  run_test.py [common options] rate  COARSE FINE [-- solver options]
  run_test.py [common options] iterations CASE [-- solver options]

solve: run a case and compare the solution to the one computed by PISM itself (stored
       in reference/CASE.npz). If the case has an exact solution, also compare the
       error to the error of PISM's solution.

pair:  run a case with "-assembly native" and "-assembly ceed" using the same solver
       options. Solutions have to agree and iteration counts have to be the same.

rate:  run two cases (two grid resolutions) of a verification test and check the
       convergence rate, estimated the same way as in PISM's test/blatter_verification.py.

iterations: run a case using given solver options (tolerances included) and check that
       the number of KSP iterations does not exceed --max-ksp, a number recorded on a
       CPU plus some slack. The other tests compare the two assembly paths to each
       other, so they cannot detect a preconditioner that is weaker than it should be
       on some hardware (a GPU).

Needs NumPy only.
"""

import argparse
import math
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from compare import load  # noqa: E402

# tight tolerances: we compare solutions of the discrete problem, so it has to be solved
# "exactly"
TIGHT = ["-bp_snes_rtol", "1e-10", "-bp_snes_stol", "0", "-bp_snes_atol", "1e-30", "-bp_snes_max_it", "200"]


class Result:
    "Output of one run of the mini-app"

    def __init__(self, stdout, solution, shape):
        self.stdout = stdout

        m = re.search(r"Blatter solver: (\w+)\. SNES: (\d+), KSP: (\d+)", stdout)
        if m is None:
            raise RuntimeError("cannot find the solver report in the output")
        self.reason, self.snes, self.ksp = m.group(1), int(m.group(2)), int(m.group(3))

        m = re.search(r"errors \(max norm\): u: (\S+) m/s, v: (\S+) m/s", stdout)
        self.errors = None if m is None else (float(m.group(1)), float(m.group(2)))

        self.solution = load(solution, shape)


def read_options(filename):
    "Read an options file (one '-name value' per line)."
    result = {}
    with open(filename) as f:
        for line in f:
            words = line.split()
            if words:
                result[words[0]] = words[1] if len(words) > 1 else ""
    return result


def run(args, case, options, tight=True):
    "Run the mini-app, return a Result."
    opts_file = os.path.join(args.reference, case + ".opts")
    grid = read_options(opts_file)
    shape = tuple(int(grid[k]) for k in ("-My", "-Mx", "-Mz")) + (2,)

    with tempfile.TemporaryDirectory() as tmp:
        output = os.path.join(tmp, "solution.bin")
        cmd = []
        if args.mpiexec:
            cmd += [args.mpiexec, args.np_flag, str(args.np)]
        cmd += [args.exe, "-options_file", opts_file]
        cmd += (TIGHT if tight else []) + list(options) + ["-o", output]

        print("+ " + " ".join(cmd), flush=True)
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        print(p.stdout, flush=True)
        if p.returncode != 0:
            print("FAILED: exit status {}".format(p.returncode))
            sys.exit(1)

        return Result(p.stdout, output, shape)


def difference(a, b):
    "Maximum difference relative to the maximum magnitude of b"
    return np.abs(a - b).max() / np.abs(b).max()


def check(ok, message):
    print("{}: {}".format(message, "ok" if ok else "FAILED"), flush=True)
    return ok


def solve(args, options):
    case = args.cases[0]
    result = run(args, case, options)
    reference = np.load(os.path.join(args.reference, case + ".npz"))

    ok = check(result.reason.startswith("CONVERGED"), "solver: {}".format(result.reason))

    d = difference(result.solution, np.stack([reference["u"], reference["v"]], axis=-1))
    ok &= check(d <= args.tolerance,
                "max |solution - PISM| / max |PISM| = {:.3e} (tolerance {:.1e})".format(d, args.tolerance))

    # errors (relative to the exact solution) of PISM's solution
    if result.errors is not None:
        for name, mine, pism in zip("uv", result.errors, reference["errors"]):
            d = abs(mine - pism) / pism
            ok &= check(d <= args.error_tolerance,
                        "error ({}): {:.10e}, PISM: {:.10e}, relative difference {:.3e} (tolerance {:.1e})".format(
                            name, mine, pism, d, args.error_tolerance))
    return ok


def pair(args, options):
    case = args.cases[0]
    native = run(args, case, ["-assembly", "native"] + options)
    ceed = run(args, case, ["-assembly", "ceed"] + options)

    ok = check(native.reason.startswith("CONVERGED"), "native solver: {}".format(native.reason))
    ok &= check(ceed.reason.startswith("CONVERGED"), "libCEED solver: {}".format(ceed.reason))

    ok &= check(native.snes == ceed.snes, "SNES iterations: native {}, libCEED {}".format(native.snes, ceed.snes))
    ok &= check(abs(native.ksp - ceed.ksp) <= args.ksp_slack,
                "KSP iterations: native {}, libCEED {} (allowed difference: {})".format(
                    native.ksp, ceed.ksp, args.ksp_slack))

    d = difference(ceed.solution, native.solution)
    ok &= check(d <= args.tolerance,
                "max |libCEED - native| / max |native| = {:.3e} (tolerance {:.1e})".format(d, args.tolerance))
    return ok


def rate(args, options):
    coarse, fine = args.cases
    N, errors = [], []
    for case in (coarse, fine):
        result = run(args, case, options)
        if not check(result.reason.startswith("CONVERGED"), "solver: {}".format(result.reason)):
            return False
        errors.append(result.errors)
        N.append(read_options(os.path.join(args.reference, case + ".opts")))

    # the grid dimension that was refined
    changed = [k for k in ("-Mx", "-Mz") if N[0][k] != N[1][k]]
    n0, n1 = (float(n[changed[0]]) for n in N)

    ok = True
    for k, name in enumerate("uv"):
        e0, e1 = errors[0][k], errors[1][k]
        # skip components that are zero up to round-off
        if e0 < 1e-16:
            continue
        r = math.log(e0 / e1) / math.log(n1 / n0)
        ok &= check(r >= args.min_rate,
                    "convergence rate ({}): {:.3f} (errors {:.4e}, {:.4e}; {} = {:.0f}, {:.0f}; required: {})".format(
                        name, r, e0, e1, changed[0][1:], n0, n1, args.min_rate))
    return ok


def iterations(args, options):
    if args.max_ksp is None:
        raise RuntimeError("iterations: --max-ksp is required")
    result = run(args, args.cases[0], options, tight=False)

    ok = check(result.reason.startswith("CONVERGED"), "solver: {}".format(result.reason))
    ok &= check(result.ksp <= args.max_ksp,
                "KSP iterations: {} (allowed: {}), SNES iterations: {}".format(
                    result.ksp, args.max_ksp, result.snes))
    return ok


if __name__ == "__main__":
    argv = sys.argv[1:]
    options = []
    if "--" in argv:
        k = argv.index("--")
        argv, options = argv[:k], argv[k + 1:]

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--exe", required=True, help="the mini-app executable")
    parser.add_argument("--reference", required=True, help="directory containing reference data")
    parser.add_argument("--mpiexec", default="", help="mpiexec (run without it if empty)")
    parser.add_argument("--np-flag", default="-n")
    parser.add_argument("--np", type=int, default=1, help="number of MPI processes")
    parser.add_argument("--tolerance", type=float, default=1e-6, help="tolerance for solutions")
    parser.add_argument("--error-tolerance", type=float, default=1e-3, help="tolerance for errors (solve)")
    parser.add_argument("--ksp-slack", type=int, default=0, help="allowed difference of KSP iteration counts (pair)")
    parser.add_argument("--min-rate", type=float, default=2.0, help="required convergence rate (rate)")
    parser.add_argument("--max-ksp", type=int, default=None, help="allowed number of KSP iterations (iterations)")
    parser.add_argument("command", choices=["solve", "pair", "rate", "iterations"])
    parser.add_argument("cases", nargs="+")
    args = parser.parse_args(argv)

    success = {"solve": solve, "pair": pair, "rate": rate, "iterations": iterations}[args.command](args, options)
    sys.exit(0 if success else 1)
