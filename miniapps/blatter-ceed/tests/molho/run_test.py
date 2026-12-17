#!/usr/bin/env python3
"""Test driver of the MOLHO solver (used by CTest; see CMakeLists.txt).

  run_test.py [common options] pair OPTIONS_FILE [-- solver options]
  run_test.py [common options] rate OPTIONS_FILE [-- solver options]
  run_test.py [common options] smoothers OPTIONS_FILE [-- solver options]
  run_test.py [common options] block_sizes OPTIONS_FILE [-- solver options]
  run_test.py [common options] matrix_free OPTIONS_FILE [-- solver options]
  run_test.py [common options] rock OPTIONS_FILE [-- solver options]
  run_test.py [common options] shelf OPTIONS_FILE [-- solver options]

pair:  run a case with "-assembly native" and "-assembly ceed" using the same solver
       options. Solutions have to agree and iteration counts have to be the same.

rate:  solve a problem with a known solution on the grid described by the options file
       and on the grid with half the grid spacing, then check the convergence rate.

smoothers: run a case using PETSc's point-block Jacobi ("pbjacobi") and the one implemented
       here ("pbjacobi_spmv", the default) as multigrid smoothers. These are two
       implementations of the same preconditioner, so solutions have to agree and iteration
       counts have to be the same.

block_sizes: geometric multigrid with an interpolation that lost its block size (as it
       does with GPU matrices on one rank; forced using -discard_level_block_sizes), and
       coarse operators with it. With the work-around (-fix_level_block_sizes, on by
       default) the solver has to behave as if nothing happened; without it, it has to
       need more iterations (or this test cannot see the problem).

matrix_free: geometric multigrid with operators of coarse levels computed on coarse grids
       (-molho_pc_mg_galerkin none), four ways: assembled matrices (native), assembled
       matrices (libCEED), and matrix-free except on the coarsest level (libCEED,
       -mg_matrix_free) with either way to get the diagonal blocks of the smoother
       (-mg_probe_blocks). These are the same preconditioner up to round-off, so solutions
       have to agree and iteration counts have to be the same. With --galerkin-ksp-slack N:
       also run multigrid with Galerkin coarse operators (a different preconditioner) and
       require that the others need at most N more KSP iterations. (At an ice margin
       coarse operators computed from averaged inputs can be much worse than Galerkin
       ones: this is what averaging the "spring" coefficient of thin ice prevents.)

rock:  "rock cannot push ice". The options file describes a dome with a nunatak that
       stands above the ice (-dome_nunatak_height). The solution must not depend on how
       high the nunatak is: run it as it is and twice as high, solutions have to agree
       and iteration counts have to be the same. Without the clip of the driving stress
       (-rock_clip -1) the two solutions have to differ (or this test cannot see the
       problem).

shelf: an unconfined ice shelf of uniform thickness (-problem marine, the strip; the
       grid and the positions of the grounding line and of the calving front are read
       from the options file). Between the grounding line and the front the strain rate
       has to be the one of Weertman's formula, which the solver prints. This checks the
       surface elevation of floating ice, the force on the calving front (which comes
       from the driving stress of the element at the front) and that floating ice has
       no basal drag. The water drag changes the strain rate: use a small one.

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

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
from compare import read_petsc_vec  # noqa: E402

# tight tolerances: we compare solutions of the discrete problem, so it has to be solved
# "exactly"
SECONDS_PER_YEAR = 3.15569259747e7

TIGHT = ["-molho_snes_rtol", "1e-10", "-molho_snes_stol", "0", "-molho_snes_atol", "1e-30",
         "-molho_snes_max_it", "300"]


class Result:
    "Output of one run"

    def __init__(self, stdout, solution):
        m = re.search(r"MOLHO solver: (\w+)\. SNES: (\d+), KSP: (\d+)", stdout)
        if m is None:
            raise RuntimeError("cannot find the solver report in the output")
        self.reason, self.snes, self.ksp = m.group(1), int(m.group(2)), int(m.group(3))

        m = re.search(r"errors \(max norm\): depth-averaged: (\S+) m/s, deformational: (\S+) m/s", stdout)
        self.errors = None if m is None else (float(m.group(1)), float(m.group(2)))

        self.stdout = stdout

        # natural ordering: (My, Mx, 4); the shape does not matter here
        self.solution = read_petsc_vec(solution)


def read_options(filename):
    "Read an options file (one '-name value' per line)."
    result = {}
    with open(filename) as f:
        for line in f:
            words = line.split()
            if words:
                result[words[0]] = words[1] if len(words) > 1 else ""
    return result


def run(args, options):
    "Run the solver, return a Result."
    with tempfile.TemporaryDirectory() as tmp:
        output = os.path.join(tmp, "solution.bin")
        cmd = []
        if args.mpiexec:
            cmd += [args.mpiexec, args.np_flag, str(args.np)]
        cmd += [args.exe, "-options_file", args.options_file] + TIGHT + list(options) + ["-o", output]

        print("+ " + " ".join(cmd), flush=True)
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        print(p.stdout, flush=True)
        if p.returncode != 0:
            print("FAILED: exit status {}".format(p.returncode))
            sys.exit(1)

        return Result(p.stdout, output)


def check(ok, message):
    print("{}: {}".format(message, "ok" if ok else "FAILED"), flush=True)
    return ok


def pair(args, options):
    native = run(args, ["-assembly", "native"] + options)
    ceed = run(args, ["-assembly", "ceed"] + options)

    ok = check(native.reason.startswith("CONVERGED"), "native solver: {}".format(native.reason))
    ok &= check(ceed.reason.startswith("CONVERGED"), "libCEED solver: {}".format(ceed.reason))

    ok &= check(native.snes == ceed.snes, "SNES iterations: native {}, libCEED {}".format(native.snes, ceed.snes))
    ok &= check(abs(native.ksp - ceed.ksp) <= args.ksp_slack,
                "KSP iterations: native {}, libCEED {} (allowed difference: {})".format(
                    native.ksp, ceed.ksp, args.ksp_slack))

    d = np.abs(ceed.solution - native.solution).max() / np.abs(native.solution).max()
    ok &= check(d <= args.tolerance,
                "max |libCEED - native| / max |native| = {:.3e} (tolerance {:.1e})".format(d, args.tolerance))
    return ok


def smoothers(args, options):
    petsc = run(args, options + ["-molho_mg_levels_pc_type", "pbjacobi"])
    spmv = run(args, options + ["-molho_mg_levels_pc_type", "pbjacobi_spmv"])

    ok = check(petsc.reason.startswith("CONVERGED"), "pbjacobi: {}".format(petsc.reason))
    ok &= check(spmv.reason.startswith("CONVERGED"), "pbjacobi_spmv: {}".format(spmv.reason))

    ok &= check(petsc.snes == spmv.snes,
                "SNES iterations: pbjacobi {}, pbjacobi_spmv {}".format(petsc.snes, spmv.snes))
    ok &= check(abs(petsc.ksp - spmv.ksp) <= args.ksp_slack,
                "KSP iterations: pbjacobi {}, pbjacobi_spmv {} (allowed difference: {})".format(
                    petsc.ksp, spmv.ksp, args.ksp_slack))

    d = np.abs(spmv.solution - petsc.solution).max() / np.abs(petsc.solution).max()
    ok &= check(d <= args.tolerance,
                "max |pbjacobi_spmv - pbjacobi| / max |pbjacobi| = {:.3e} (tolerance {:.1e})".format(
                    d, args.tolerance))
    return ok


def block_sizes(args, options):
    plain = run(args, options)
    fixed = run(args, options + ["-discard_level_block_sizes"])
    broken = run(args, options + ["-discard_level_block_sizes", "-fix_level_block_sizes", "0"])

    ok = check(plain.reason.startswith("CONVERGED"), "plain: {}".format(plain.reason))
    ok &= check(fixed.reason.startswith("CONVERGED"), "block sizes discarded and restored: {}".format(fixed.reason))

    ok &= check(plain.snes == fixed.snes,
                "SNES iterations: plain {}, restored {}".format(plain.snes, fixed.snes))
    ok &= check(abs(plain.ksp - fixed.ksp) <= args.ksp_slack,
                "KSP iterations: plain {}, restored {} (allowed difference: {})".format(
                    plain.ksp, fixed.ksp, args.ksp_slack))

    d = np.abs(fixed.solution - plain.solution).max() / np.abs(plain.solution).max()
    ok &= check(d <= args.tolerance,
                "max |restored - plain| / max |plain| = {:.3e} (tolerance {:.1e})".format(d, args.tolerance))

    ok &= check(broken.ksp > plain.ksp + args.ksp_slack,
                "KSP iterations without the work-around: {} (has to exceed {})".format(
                    broken.ksp, plain.ksp + args.ksp_slack))
    return ok


def matrix_free(args, options):
    runs = [("native, assembled", run(args, ["-assembly", "native", "-molho_pc_mg_galerkin", "none"] + options)),
            ("libCEED, assembled", run(args, ["-assembly", "ceed", "-molho_pc_mg_galerkin", "none"] + options)),
            ("libCEED, matrix-free", run(args, ["-assembly", "ceed", "-mg_matrix_free"] + options)),
            ("libCEED, matrix-free, assembled block diagonal",
             run(args, ["-assembly", "ceed", "-mg_matrix_free", "-mg_probe_blocks", "0"] + options))]

    ok = True
    for name, r in runs:
        ok &= check(r.reason.startswith("CONVERGED"), "{}: {}".format(name, r.reason))

    reference_name, reference = runs[0]
    for name, r in runs[1:]:
        ok &= check(reference.snes == r.snes,
                    "SNES iterations: {} {}, {} {}".format(reference_name, reference.snes, name, r.snes))
        ok &= check(abs(reference.ksp - r.ksp) <= args.ksp_slack,
                    "KSP iterations: {} {}, {} {} (allowed difference: {})".format(
                        reference_name, reference.ksp, name, r.ksp, args.ksp_slack))
        d = np.abs(r.solution - reference.solution).max() / np.abs(reference.solution).max()
        ok &= check(d <= args.tolerance,
                    "max |{} - {}| / max = {:.3e} (tolerance {:.1e})".format(name, reference_name, d, args.tolerance))

    if args.galerkin_ksp_slack >= 0:
        galerkin = run(args, ["-assembly", "native", "-molho_pc_mg_galerkin", "both"] + options)
        ok &= check(galerkin.reason.startswith("CONVERGED"), "native, Galerkin: {}".format(galerkin.reason))
        for name, r in runs:
            ok &= check(r.ksp <= galerkin.ksp + args.galerkin_ksp_slack,
                        "KSP iterations: {} {}, Galerkin {} (allowed excess: {})".format(
                            name, r.ksp, galerkin.ksp, args.galerkin_ksp_slack))
    return ok


def rock(args, options):
    height = float(read_options(args.options_file)["-dome_nunatak_height"])
    higher = ["-dome_nunatak_height", str(2 * height)]

    low = run(args, options)
    high = run(args, options + higher)
    low_unclipped = run(args, options + ["-rock_clip", "-1"])
    high_unclipped = run(args, options + higher + ["-rock_clip", "-1"])

    ok = check(low.reason.startswith("CONVERGED"), "nunatak {} m: {}".format(height, low.reason))
    ok &= check(high.reason.startswith("CONVERGED"), "nunatak {} m: {}".format(2 * height, high.reason))

    ok &= check(low.snes == high.snes, "SNES iterations: {}, {}".format(low.snes, high.snes))
    ok &= check(abs(low.ksp - high.ksp) <= args.ksp_slack,
                "KSP iterations: {}, {} (allowed difference: {})".format(low.ksp, high.ksp, args.ksp_slack))

    d = np.abs(high.solution - low.solution).max() / np.abs(low.solution).max()
    ok &= check(d <= args.tolerance,
                "max |higher - lower| / max |lower| = {:.3e} (tolerance {:.1e})".format(d, args.tolerance))

    d = np.abs(high_unclipped.solution - low_unclipped.solution).max() / np.abs(low_unclipped.solution).max()
    ok &= check(d > 1e-3, "without the clip: max |higher - lower| / max |lower| = {:.3e} (has to exceed 1e-3)".format(d))
    return ok


def shelf(args, options):
    o = read_options(args.options_file)
    Mx, My, dx = int(o["-Mx"]), int(o["-My"]), float(o["-dx"])
    # nodes of the grounding line and of the front (the center is at the node Mx / 2)
    i_g = Mx // 2 + int(round(float(o["-marine_grounding_line"]) / dx))
    i_f = Mx // 2 + int(round(float(o["-marine_front"]) / dx))

    r = run(args, options)
    ok = check(r.reason.startswith("CONVERGED"), "solver: {}".format(r.reason))

    m = re.search(r"unconfined ice shelf: strain rate (\S+) 1/year", r.stdout)
    ok &= check(m is not None, "the solver reports the strain rate of an unconfined ice shelf")
    if m is None:
        return False
    exact = float(m.group(1)) / SECONDS_PER_YEAR

    U = r.solution.reshape(My, Mx, 4)
    u, v = U[:, :, 0], U[:, :, 1]

    ok &= check(i_f - i_g >= 4, "the shelf has {} elements (at least 4)".format(i_f - i_g))

    # all rows, both shelves (the one to the left of the center is the mirror image)
    right = np.diff(u[:, i_g:i_f + 1], axis=1) / dx
    left = np.diff(u[:, Mx - i_f:Mx - i_g + 1], axis=1) / dx
    d = max(np.abs(right / exact - 1).max(), np.abs(left / exact - 1).max())
    ok &= check(d <= args.tolerance,
                "strain rate of the shelf: exact {:.6e} 1/year, max relative difference {:.3e} (tolerance {:.1e})".format(
                    exact * SECONDS_PER_YEAR, d, args.tolerance))

    d = np.abs(v).max() / np.abs(u).max()
    ok &= check(d <= 1e-9, "max |v| / max |u| = {:.3e} (has to be below 1e-9)".format(d))

    speed = np.abs(u[:, i_f]).min() * SECONDS_PER_YEAR
    ok &= check(speed > 10, "speed at the front: {:.1f} m/year (more than 10)".format(speed))
    return ok


def rate(args, options):
    grid = read_options(args.options_file)
    Mx, My, dx, dy = int(grid["-Mx"]), int(grid["-My"]), float(grid["-dx"]), float(grid["-dy"])

    errors = []
    for k in (1, 2):
        refined = ["-Mx", str(k * Mx), "-My", str(k * My), "-dx", repr(dx / k), "-dy", repr(dy / k)]
        result = run(args, options + refined)
        if not check(result.reason.startswith("CONVERGED"), "solver: {}".format(result.reason)):
            return False
        if result.errors is None:
            return check(False, "the problem has an exact solution")
        errors.append(result.errors)

    ok = True
    checked = 0
    for k, name in enumerate(["depth-averaged", "deformational"]):
        e0, e1 = errors[0][k], errors[1][k]
        # zero if a field is prescribed (-ssa)
        if e0 == 0.0 and e1 == 0.0:
            continue
        r = math.log(e0 / e1) / math.log(2.0)
        checked += 1
        ok &= check(r >= args.min_rate,
                    "convergence rate ({}): {:.3f} (errors {:.4e}, {:.4e}; Mx = {}, {}; required: {})".format(
                        name, r, e0, e1, Mx, 2 * Mx, args.min_rate))
    ok &= check(checked > 0, "at least one field has a non-zero error")
    return ok


if __name__ == "__main__":
    argv = sys.argv[1:]
    options = []
    if "--" in argv:
        k = argv.index("--")
        argv, options = argv[:k], argv[k + 1:]

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--exe", required=True, help="the molho executable")
    parser.add_argument("--mpiexec", default="", help="mpiexec (run without it if empty)")
    parser.add_argument("--np-flag", default="-n")
    parser.add_argument("--np", type=int, default=1, help="number of MPI processes")
    parser.add_argument("--tolerance", type=float, default=1e-9, help="tolerance for solutions (pair, rock, ...)")
    parser.add_argument("--ksp-slack", type=int, default=0, help="allowed difference of KSP iteration counts (pair, smoothers, block_sizes)")
    parser.add_argument("--min-rate", type=float, default=1.9, help="required convergence rate (rate)")
    parser.add_argument("--galerkin-ksp-slack", type=int, default=-1,
                        help="matrix_free: also compare KSP iteration counts to multigrid with Galerkin coarse "
                        "operators, allowing this many more (default: no comparison)")
    parser.add_argument("command", choices=["pair", "rate", "smoothers", "block_sizes", "matrix_free", "rock", "shelf"])
    parser.add_argument("options_file")
    args = parser.parse_args(argv)

    commands = {"pair": pair, "rate": rate, "smoothers": smoothers, "block_sizes": block_sizes,
                "matrix_free": matrix_free, "rock": rock, "shelf": shelf}
    success = commands[args.command](args, options)
    sys.exit(0 if success else 1)
