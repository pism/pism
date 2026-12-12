#!/usr/bin/env python3
"""Generate reference solutions for the Blatter mini-app using PISM itself.

Runs ISMIP-HOM A-D, the five Blatter verification tests and a synthetic marine ice sheet
through PISM's Python bindings (re-using the setup code in test/blatter_verification.py), with tight solver
tolerances, and saves for each case

  <case>.npz   u, v on the solver's (My, Mx, Mz) grid, PISM's error norm(s)
  <case>.opts  mini-app command-line options reproducing the same setup

Usage (from an environment with PISM's Python bindings):

  PYTHONPATH=<pism-build>/site-packages PETSC_OPTIONS="-config <pism-build>/pism_config.nc" \
      python make_reference.py <pism-source-dir> <output-dir> [marine]

("marine": only the synthetic marine ice sheet.)
"""
import os
import sys

import numpy as np

import PISM
import PISM.util

pism_src, out_dir = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(pism_src, "test"))

import blatter_verification as bv  # noqa: E402 (sets a few configuration parameters)

ctx = bv.ctx
config = bv.config
opt = PISM.PETSc.Options()

# Tight nonlinear solver tolerances: references should be converged well below the
# discretization error. (Residual norms stagnate at a relative size of about 1e-12 in some
# cases, e.g. ISMIP-HOM D, so 1e-12 is not reachable in general.)
tight = {"-bp_snes_rtol": "1e-10", "-bp_snes_stol": "0", "-bp_snes_atol": "1e-30",
         "-bp_snes_max_it": "200", "-bp_ksp_rtol": "1e-10"}

captured = {}


def capture(name):
    "Wrap a PISM solver class so that we can get to the model created inside a test."
    original = getattr(PISM, name)

    def wrapper(*args):
        model = original(*args)
        captured["model"] = model
        captured["Mz"] = int(args[1])
        captured["coarsening_factor"] = int(args[2])
        return model

    wrapper.original = original
    setattr(PISM, name, wrapper)


def release(name):
    setattr(PISM, name, getattr(PISM, name).original)


def sliding_options():
    if config.get_flag("basal_resistance.pseudo_plastic.enabled"):
        law = "pseudo_plastic"
    elif config.get_flag("basal_resistance.regularized_coulomb.enabled"):
        law = "regularized_coulomb"
    else:
        law = "plastic"
    return {"-sliding_law": law,
            "-sliding_q": config.get_number("basal_resistance.pseudo_plastic.q"),
            "-sliding_u_threshold": config.get_number("basal_resistance.pseudo_plastic.u_threshold",
                                                      "m second-1"),
            "-sliding_reg": config.get_number("basal_resistance.plastic.regularization",
                                              "m second-1"),
            "-sliding_scale_factor": config.get_number("basal_resistance.pseudo_plastic.sliding_scale_factor")}


def save(case, problem, errors, extra=None):
    "Save the solution held by the captured model and the matching mini-app options."
    model = captured["model"]
    grid = model.grid()

    u = model.velocity_u_sigma().to_numpy()
    v = model.velocity_v_sigma().to_numpy()

    schoof_len = config.get_number("flow_law.Schoof_regularizing_length", "m")
    schoof_vel = config.get_number("flow_law.Schoof_regularizing_velocity", "m second-1")

    P = grid.periodicity()

    options = {"-problem": problem,
               "-Mx": grid.Mx(), "-My": grid.My(), "-Mz": captured["Mz"],
               "-dx": grid.dx(), "-dy": grid.dy(),
               "-x_min": grid.x0() - grid.Lx(), "-y_min": grid.y0() - grid.Ly(),
               "-coarsening_factor": captured["coarsening_factor"],
               "-rho_ice": config.get_number("constants.ice.density"),
               "-rho_water": config.get_number("constants.sea_water.density"),
               "-g": config.get_number("constants.standard_gravity"),
               "-glen_n": config.get_number("stress_balance.blatter.Glen_exponent"),
               "-softness": config.get_number("flow_law.isothermal_Glen.ice_softness"),
               "-viscosity_eps": (schoof_vel / schoof_len)**2,
               "-enhancement": config.get_number("stress_balance.blatter.enhancement_factor"),
               "-H_min": config.get_number("stress_balance.ice_free_thickness_standard")}
    options.update(sliding_options())
    if extra:
        options.update(extra)

    os.makedirs(out_dir, exist_ok=True)

    np.savez_compressed(os.path.join(out_dir, case + ".npz"),
                        u=u, v=v, errors=np.atleast_1d(np.array(errors, dtype=float)),
                        x=np.array(grid.x()), y=np.array(grid.y()),
                        periodicity=int(P))

    with open(os.path.join(out_dir, case + ".opts"), "w") as f:
        # one option per line: this is a PETSc options file (use with -options_file)
        for k, v in options.items():
            f.write("{} {}\n".format(k, repr(v) if isinstance(v, float) else v))

    print("== {}: shape {} max|u| = {:.6e} m/s, errors = {}".format(case, u.shape, np.abs(u).max(), errors),
          flush=True)


def with_tight_tolerances(test, body, overrides=None):
    "Run body() between a test's setUp() and tearDown() with tight solver tolerances."
    options = dict(tight)
    if overrides:
        options.update(overrides)
    test.setUp()
    for k, v in options.items():
        opt.setValue(k, v)
    try:
        body()
    finally:
        for k in options:
            opt.delValue(k)
        test.tearDown()


def verification_tests():
    # XY
    capture("BlatterTestXY")
    t = bv.TestXY()
    for N in [11, 21]:
        with_tight_tolerances(t, lambda: save("xy-{}".format(N), "xy", t.error_norm(N)))
    release("BlatterTestXY")

    # XZ
    capture("BlatterTestXZ")
    t = bv.TestXZ()
    for N, mg in [(11, 1), (21, 2)]:
        with_tight_tolerances(t, lambda: save("xz-{}".format(N), "xz", t.error_norm(N, mg)))
    release("BlatterTestXZ")

    # XZ-CFBC
    capture("BlatterTestCFBC")
    t = bv.TestCFBC()
    for N in [11, 21]:
        with_tight_tolerances(t, lambda: save("cfbc-{}".format(N), "cfbc", t.error_norm(N)))
    release("BlatterTestCFBC")

    # XZ van der Veen
    capture("BlatterTestvanderVeen")
    t = bv.TestXZvanderVeen()
    for Mx in [41, 81]:
        # the residual norm of this test stagnates near 1e-12 (round-off), so a relative
        # tolerance of 1e-12 cannot be reached and the line search fails
        with_tight_tolerances(t, lambda: save("vanderveen-{}".format(Mx), "vanderveen", t.error_norm(Mx)),
                              overrides={"-bp_snes_rtol": "1e-9"})
    release("BlatterTestvanderVeen")

    # XZ Halfar
    capture("BlatterTestHalfar")
    t = bv.TestXZHalfar()
    F = 2
    for levels in [5, 6]:
        Mz = F**(levels - 1) + 1

        def body():
            grid = t.grid_center(51)
            save("halfar-{}".format(Mz), "halfar", t.error_norm(grid, Mz, levels, F))
        with_tight_tolerances(t, body)
    release("BlatterTestHalfar")


def ismip_hom(test, L, M):
    "ISMIP-HOM experiments, set up as in examples/ismip-hom/abcd/run-ismiphom.py"
    seconds_per_year = PISM.util.convert(1.0, "year", "second")

    def surface(x, y):
        alpha = 0.5 if test in "AB" else 0.1
        return -x * np.tan(alpha * np.pi / 180.0)

    def bed(x, y):
        omega = 2 * np.pi / L
        if test == "A":
            return surface(x, y) - 1000.0 + 500.0 * np.sin(omega * x) * np.sin(omega * y)
        if test == "B":
            return surface(x, y) - 1000.0 + 500.0 * np.sin(omega * x)
        return surface(x, y) - 1000.0

    def tauc(x, y):
        omega = 2 * np.pi / L
        if test in "AB":
            return 1e16
        if test == "C":
            return 1000.0 + 1000.0 * np.sin(omega * x) * np.sin(omega * y)
        return 1000.0 + 1000.0 * np.sin(omega * x)

    saved = PISM.config_from_options(ctx.com, ctx.unit_system)
    saved.import_from(config)

    config.set_flag("basal_resistance.pseudo_plastic.enabled", True)
    config.set_number("basal_resistance.pseudo_plastic.q", 1.0)
    config.set_number("basal_resistance.pseudo_plastic.u_threshold",
                      PISM.util.convert(1.0, "m / s", "m / year"))
    config.set_string("stress_balance.blatter.flow_law", "isothermal_glen")
    config.set_number("stress_balance.blatter.Glen_exponent", 3.0)
    config.set_number("flow_law.isothermal_Glen.ice_softness",
                      PISM.util.convert(1e-16, "Pa-3 year-1", "Pa-3 s-1"))
    config.set_number("constants.ice.density", 910.0)
    config.set_number("constants.standard_gravity", 9.81)

    options = {"-bp_pc_type": "mg", "-bp_pc_mg_levels": "2", "-bp_mg_coarse_pc_type": "lu",
               "-bp_ksp_type": "gmres"}
    options.update(tight)
    for k, v in options.items():
        opt.setValue(k, v)

    try:
        P = PISM.GridParameters(config)
        P.Lx = L / 2.0
        P.Ly = L / 2.0
        P.x0 = L / 2.0
        P.y0 = L / 2.0
        P.periodicity = PISM.XY_PERIODIC
        P.z = PISM.DoubleVector(np.linspace(0, 2000, 201))
        P.Mx = M
        P.My = 3 if test in "BD" else M
        P.ownership_ranges_from_options(config, ctx.size)

        grid = PISM.Grid(ctx.ctx, P)
        geometry = PISM.Geometry(grid)
        enthalpy = PISM.Array3D(grid, "enthalpy", PISM.WITHOUT_GHOSTS, grid.z())
        enthalpy.set(0.0)
        yield_stress = PISM.Scalar(grid, "tauc")

        with PISM.vec.Access([yield_stress, geometry.ice_thickness, geometry.bed_elevation]):
            for (i, j) in grid.points():
                x = grid.x(i)
                y = grid.y(j)
                yield_stress[i, j] = tauc(x, y) * seconds_per_year
                geometry.ice_thickness[i, j] = surface(x, y) - bed(x, y)
                geometry.bed_elevation[i, j] = bed(x, y)

        geometry.sea_level_elevation.copy_from(geometry.bed_elevation)
        geometry.sea_level_elevation.shift(-100.0)
        geometry.ensure_consistency(0.0)

        Mz = 5
        coarsening_factor = 4
        model = PISM.BlatterISMIPHOM(grid, Mz, coarsening_factor,
                                     {"A": PISM.HOM_A, "B": PISM.HOM_B,
                                      "C": PISM.HOM_C, "D": PISM.HOM_D}[test])
        captured["model"] = model
        captured["Mz"] = Mz
        captured["coarsening_factor"] = coarsening_factor

        model.init()

        inputs = PISM.StressBalanceInputs()
        inputs.geometry = geometry
        inputs.basal_yield_stress = yield_stress
        inputs.enthalpy = enthalpy

        model.update(inputs, True)

        # PISM samples tauc at grid.x(i), grid.y(j) (cell centers for the default grid
        # registration) while the solver places node (i, j) at (x_min + i*dx, y_min + j*dy).
        offset_x = (grid.x(0) - (grid.x0() - grid.Lx())) / grid.dx()
        offset_y = (grid.y(0) - (grid.y0() - grid.Ly())) / grid.dy()

        save("ismip-hom-{}-{:03d}".format(test.lower(), int(L / 1e3)),
             "ismip_hom_" + test.lower(), [],
             extra={"-L": L, "-tauc_offset_x": offset_x, "-tauc_offset_y": offset_y})
    finally:
        for k in options:
            opt.delValue(k)
        config.import_from(saved)


def marine(M):
    """A synthetic marine ice sheet with a grounding line and a calving front (see the
    class Marine in src/problems.cc), solved by PISM's Blatter solver as it is used in
    real-geometry runs. This is the only case that uses PISM's 100-point quadrature at
    grounding lines (sliding) and on partially submerged faces (ocean pressure).
    """
    saved = PISM.config_from_options(ctx.com, ctx.unit_system)
    saved.import_from(config)

    config.set_flag("basal_resistance.pseudo_plastic.enabled", True)
    config.set_number("basal_resistance.pseudo_plastic.q", 0.25)
    config.set_number("basal_resistance.pseudo_plastic.u_threshold", 100.0)
    config.set_string("stress_balance.blatter.flow_law", "isothermal_glen")
    config.set_number("stress_balance.blatter.Glen_exponent", 3.0)
    config.set_number("flow_law.isothermal_Glen.ice_softness",
                      PISM.util.convert(1e-16, "Pa-3 year-1", "Pa-3 s-1"))
    config.set_number("constants.ice.density", 910.0)
    config.set_number("constants.sea_water.density", 1028.0)
    # blatter_verification.py sets this to zero; ice-free columns need PISM's default
    config.set_number("stress_balance.ice_free_thickness_standard", 10.0)
    config.set_number("constants.standard_gravity", 9.81)

    options = {"-bp_pc_type": "mg", "-bp_pc_mg_levels": "2", "-bp_mg_coarse_pc_type": "lu",
               "-bp_ksp_type": "gmres"}
    options.update(tight)
    for k, v in options.items():
        opt.setValue(k, v)

    try:
        dx = 1e3
        P = PISM.GridParameters(config)
        P.Lx = M * dx / 2.0
        P.Ly = M * dx / 2.0
        P.x0 = P.Lx
        P.y0 = P.Ly
        P.periodicity = PISM.Y_PERIODIC
        P.z = PISM.DoubleVector(np.linspace(0, 2000, 201))
        P.Mx = M
        P.My = M
        P.ownership_ranges_from_options(config, ctx.size)

        grid = PISM.Grid(ctx.ctx, P)
        geometry = PISM.Geometry(grid)
        enthalpy = PISM.Array3D(grid, "enthalpy", PISM.WITHOUT_GHOSTS, grid.z())
        enthalpy.set(0.0)
        yield_stress = PISM.Scalar(grid, "tauc")
        yield_stress.set(1e5)

        # The mini-app places the node (i, j) at (x_min + i * dx, y_min + j * dy) and
        # defines the geometry in terms of distances from (x_min, y_min).
        Lx = (grid.Mx() - 1) * grid.dx()
        Ly = grid.My() * grid.dy()

        def bed(x, y):
            return 300.0 - 1000.0 * (x / Lx) + 50.0 * np.cos(2.0 * np.pi * y / Ly)

        def thickness(x, y):
            xi = x / Lx
            front = 0.75 + 0.075 * np.sin(2.0 * np.pi * y / Ly)
            if xi < 0.1 or xi > front:
                return 0.0
            if xi < 0.3:
                return 900.0 * (xi - 0.1) / 0.2
            return max(300.0, 900.0 - 2000.0 * (xi - 0.3))

        with PISM.vec.Access([geometry.ice_thickness, geometry.bed_elevation]):
            for (i, j) in grid.points():
                x = i * grid.dx()
                y = j * grid.dy()
                geometry.ice_thickness[i, j] = thickness(x, y)
                geometry.bed_elevation[i, j] = bed(x, y)

        geometry.sea_level_elevation.set(0.0)
        geometry.ensure_consistency(0.0)

        Mz = 5
        coarsening_factor = 2
        model = PISM.Blatter(grid, Mz, coarsening_factor)
        captured["model"] = model
        captured["Mz"] = Mz
        captured["coarsening_factor"] = coarsening_factor

        model.init()

        inputs = PISM.StressBalanceInputs()
        inputs.geometry = geometry
        inputs.basal_yield_stress = yield_stress
        inputs.enthalpy = enthalpy

        model.update(inputs, True)

        save("marine-{}".format(M), "marine", [], extra={"-tauc": 1e5})
    finally:
        for k in options:
            opt.delValue(k)
        config.import_from(saved)


if __name__ == "__main__":
    if len(sys.argv) > 3 and sys.argv[3] == "marine":
        # only the marine case
        marine(41)
        sys.exit(0)

    verification_tests()
    marine(41)
    for test in "ABCD":
        ismip_hom(test, 10e3, 41)
        ismip_hom(test, 80e3, 41)
