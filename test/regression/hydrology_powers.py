#!/usr/bin/env python3
"""Check special cases used to avoid calling pow() in hydrology::Routing.

Routing::compute_conductivity() and Routing::compute_R_gradient() use sqrt(sqrt(x)) instead
of pow() for the default powers (alpha = 1.25, beta = 1.5) and skip pow() if alpha = 1.
Perturbing a power by a tiny amount selects the general code path (pow()), so results of the
two runs have to match closely.
"""

from unittest import TestCase

import numpy as np

import PISM

ctx = PISM.Context()
ctx.log.set_threshold(1)

ALPHA = "hydrology.thickness_power_in_flux"
BETA = "hydrology.gradient_power_in_flux"

# big enough to select the general case, small enough to have a negligible effect
EPS = 1e-13


class HydrologyPowers(TestCase):
    def setUp(self):
        self.config = {k: ctx.config.get_number(k) for k in (ALPHA, BETA)}

        L = 50e3
        M = 31
        self.grid = PISM.Grid.Shallow(ctx.ctx, L, L, 0, 0, M, M,
                                      PISM.CELL_CENTER, PISM.NOT_PERIODIC)
        grid = self.grid

        # an ice dome surrounded by ice-free land: includes areas with zero water thickness
        self.geometry = PISM.Geometry(grid)
        bed = self.geometry.bed_elevation
        H = self.geometry.ice_thickness
        with PISM.vec.Access(nocomm=[bed, H]):
            for (i, j) in grid.points():
                x, y = grid.x(i) / L, grid.y(j) / L
                bed[i, j] = 100.0 + 50.0 * np.sin(3 * x) * np.cos(2 * y)
                H[i, j] = 1500.0 * max(1.0 - (x**2 + y**2) / 0.8**2, 0.0)**0.5
        self.geometry.sea_level_elevation.set(0.0)
        self.geometry.ensure_consistency(0.0)

        self.zero = self.constant("zero", 0.0)
        self.W0 = self.constant("W0", 0.01)
        self.P0 = self.constant("P0", 1e6)
        self.melt = self.constant("melt", 1e-5)       # kg m-2 s-1
        self.speed = self.constant("speed", 1e-6)     # m s-1

    def tearDown(self):
        for k, v in self.config.items():
            ctx.config.set_number(k, v)

    def constant(self, name, value):
        result = PISM.Scalar(self.grid, name)
        result.set(value)
        return result

    def run_model(self, Model, alpha, beta):
        ctx.config.set_number(ALPHA, alpha)
        ctx.config.set_number(BETA, beta)

        model = Model(self.grid)
        model.init(self.zero, self.W0, self.P0)

        inputs = PISM.HydrologyInputs()
        inputs.no_model_mask = None
        inputs.geometry = self.geometry
        inputs.basal_melt_rate = self.melt
        inputs.ice_sliding_speed = self.speed
        inputs.surface_input_rate = self.zero

        model.update(0, 5 * 86400.0, inputs)

        return (model.subglacial_water_thickness().to_numpy(),
                model.flux().to_numpy())

    def compare(self, Model, alpha, beta):
        special = self.run_model(Model, alpha, beta)
        general = self.run_model(Model, alpha + EPS, beta + EPS)

        for a, b in zip(special, general):
            self.assertTrue(np.all(np.isfinite(a)))
            self.assertGreater(np.max(np.abs(a)), 0.0)
            np.testing.assert_allclose(a, b, rtol=0, atol=1e-9 * np.max(np.abs(b)))

    def test_routing_default_powers(self):
        "Routing: alpha = 5/4, beta = 3/2"
        self.compare(PISM.RoutingHydrology, 1.25, 1.5)

    def test_routing_linear(self):
        "Routing: alpha = 1, beta = 3/2"
        self.compare(PISM.RoutingHydrology, 1.0, 1.5)

    def test_distributed_default_powers(self):
        "Distributed: alpha = 5/4, beta = 3/2"
        self.compare(PISM.DistributedHydrology, 1.25, 1.5)
