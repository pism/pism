#!/usr/bin/env python3
"""Compare MOLHO to Blatter (and to the SSA) using ISMIP-HOM experiments A-D.

Usage: molho-vs-blatter.py BUILD_DIR [--lengths 5 10 20 40 80 160] [--experiments a b c d]
                                     [--Mz 17] [--np 1] [--mpiexec mpiexec] [--keep DIR]
                                     [-- options for all runs]

Runs the two solvers of the mini-app (BUILD_DIR/blatter and BUILD_DIR/molho, and molho
again with -ssa) on the same horizontal grid and prints, for each experiment and domain
length L, the maximum surface speed of each model and the difference of surface
velocities relative to Blatter:

    max:  max |u_model - u_Blatter| / max |u_Blatter|
    mean: mean |u_model - u_Blatter| / mean |u_Blatter|

The surface velocity of MOLHO is U + U_d / (n + 1); Blatter's is the top level of the
grid. Blatter runs use Mz vertical levels (the standard setup of PISM's ISMIP-HOM
example uses 5, which is not enough to resolve the vertical profile of the velocity).

Note: in experiments A and B the bed is "frozen". The MOLHO solver limits basal
resistance to 1e8 Pa a/m (see -beta_max), which allows about 1e-3 m/year of sliding. The
SSA has no vertical shear, so it cannot say anything about A and B: its numbers are
included to show that.

Needs NumPy only.
"""

import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import read_petsc_vec  # noqa: E402

seconds_per_year = 31556925.9747  # as in src/blatter.hh


def read_options(filename):
    "Read an options file (one '-name value' per line)."
    result = {}
    with open(filename) as f:
        for line in f:
            words = line.split()
            if words:
                result[words[0]] = words[1] if len(words) > 1 else ""
    return result


def run(args, exe, options, output, log):
    cmd = []
    if args.np > 1:
        cmd += [args.mpiexec, "-n", str(args.np)]
    cmd += [exe] + options + ["-o", output]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    with open(log, "w") as f:
        f.write("+ " + " ".join(cmd) + "\n" + p.stdout)
    if p.returncode != 0 or "CONVERGED" not in p.stdout:
        print(p.stdout)
        raise RuntimeError("{} failed (exit status {}); see {}".format(os.path.basename(exe), p.returncode, log))


def speed(u):
    "u: (..., 2)"
    return np.hypot(u[..., 0], u[..., 1])


def differences(u, reference):
    d = speed(u - reference)
    return d.max() / speed(reference).max(), d.mean() / speed(reference).mean()


if __name__ == "__main__":
    argv, extra = sys.argv[1:], []
    if "--" in argv:
        k = argv.index("--")
        argv, extra = argv[:k], argv[k + 1:]

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("build_dir")
    parser.add_argument("--lengths", type=float, nargs="+", default=[5, 10, 20, 40, 80, 160], help="km")
    parser.add_argument("--experiments", nargs="+", default=["a", "b", "c", "d"])
    parser.add_argument("--Mz", type=int, default=17, help="vertical levels of the Blatter solver (4^k + 1)")
    parser.add_argument("--np", type=int, default=1)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--keep", default=None, help="keep solutions and logs in this directory")
    args = parser.parse_args(argv)

    here = os.path.dirname(os.path.abspath(__file__))
    reference = os.path.join(here, "..", "tests", "reference")

    # Mz = 4^(levels - 1) + 1
    levels = 1
    while 4 ** (levels - 1) + 1 < args.Mz:
        levels += 1
    if 4 ** (levels - 1) + 1 != args.Mz:
        sys.exit("--Mz has to be 2, 5, 17, 65, ...")

    tight = ["_snes_rtol", "1e-8", "_snes_max_it", "200", "_ksp_rtol", "1e-8"]
    blatter_solver = ["-bp" + o if o.startswith("_") else o for o in tight] + [
        "-bp_pc_type", "mg", "-bp_pc_mg_galerkin", "both", "-bp_pc_mg_levels", str(levels),
        "-bp_mg_levels_ksp_type", "richardson", "-bp_mg_levels_pc_type", "sor",
        "-bp_mg_coarse_ksp_type", "preonly", "-bp_mg_coarse_pc_type", "redundant"]
    molho_solver = ["-molho" + o if o.startswith("_") else o for o in tight]

    tmp = None
    if args.keep is None:
        tmp = tempfile.TemporaryDirectory()
        work = tmp.name
    else:
        work = args.keep
        os.makedirs(work, exist_ok=True)

    print("Surface velocity, ISMIP-HOM; Blatter: Mz = {}; differences are relative to Blatter".format(args.Mz))
    print()
    print("{:>4} {:>6} | {:>10} {:>10} {:>10} | {:>9} {:>9} | {:>9} {:>9}".format(
        "exp", "L, km", "Blatter", "MOLHO", "SSA", "MOLHO max", "mean", "SSA max", "mean"))
    print("{:>4} {:>6} | {:>32} | {:>19} | {:>19}".format("", "", "max surface speed, m/year", "", ""))

    for experiment in args.experiments:
        opts_file = os.path.join(reference, "ismip-hom-{}-010.opts".format(experiment))
        opts = read_options(opts_file)
        Mx, My, n = int(opts["-Mx"]), int(opts["-My"]), float(opts["-glen_n"])
        if "-glen_n" in extra:
            n = float(extra[extra.index("-glen_n") + 1])

        for L in args.lengths:
            name = "{}-{:03.0f}".format(experiment, L)
            grid = ["-options_file", opts_file, "-L", repr(L * 1e3),
                    "-dx", repr(L * 1e3 / Mx), "-dy", repr(L * 1e3 / My)] + extra

            files = {m: os.path.join(work, "{}-{}.bin".format(m, name)) for m in ("blatter", "molho", "ssa")}
            logs = {m: os.path.join(work, "{}-{}.log".format(m, name)) for m in files}

            run(args, os.path.join(args.build_dir, "blatter"),
                grid + ["-Mz", str(args.Mz), "-coarsening_factor", "4"] + blatter_solver,
                files["blatter"], logs["blatter"])
            run(args, os.path.join(args.build_dir, "molho"), grid + molho_solver, files["molho"], logs["molho"])
            run(args, os.path.join(args.build_dir, "molho"), grid + molho_solver + ["-ssa"],
                files["ssa"], logs["ssa"])

            blatter = read_petsc_vec(files["blatter"]).reshape((My, Mx, args.Mz, 2))
            surface = {"blatter": blatter[:, :, -1, :]}
            for m in ("molho", "ssa"):
                q = read_petsc_vec(files[m]).reshape((My, Mx, 4))
                surface[m] = q[:, :, 0:2] + q[:, :, 2:4] / (n + 1.0)

            d_molho = differences(surface["molho"], surface["blatter"])
            d_ssa = differences(surface["ssa"], surface["blatter"])

            print("{:>4} {:>6.0f} | {:>10.4f} {:>10.4f} {:>10.4f} | {:>9.4f} {:>9.4f} | {:>9.4f} {:>9.4f}".format(
                experiment.upper(), L,
                *[speed(surface[m]).max() * seconds_per_year for m in ("blatter", "molho", "ssa")],
                *d_molho, *d_ssa), flush=True)
        print()
