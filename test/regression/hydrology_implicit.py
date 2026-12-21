#!/usr/bin/env python3
"""Check the semi-implicit time stepping in hydrology::Routing.

Compares it to the explicit scheme and checks that it conserves water and keeps the water
thickness non-negative, including when it takes steps far beyond the explicit stability
limit.
"""

from unittest import TestCase

import numpy as np

import PISM

ctx = PISM.Context()
ctx.log.set_threshold(1)

ENABLED = "hydrology.routing.implicit.enabled"
FACTOR = "hydrology.routing.implicit.time_step_factor"


class HydrologyImplicit(TestCase):
    def setUp(self):
        self.enabled = ctx.config.get_flag(ENABLED)
        self.factor = ctx.config.get_number(FACTOR)

        L = 50e3
        M = 61
        self.grid = PISM.Grid.Shallow(ctx.ctx, L, L, 0, 0, M, M,
                                      PISM.CELL_CENTER, PISM.NOT_PERIODIC)
        grid = self.grid

        # an ice dome surrounded by ice-free land, with a strong localized water source
        self.geometry = PISM.Geometry(grid)
        bed = self.geometry.bed_elevation
        H = self.geometry.ice_thickness
        self.melt = PISM.Scalar(grid, "melt")
        with PISM.vec.Access(nocomm=[bed, H, self.melt]):
            for (i, j) in grid.points():
                x, y = grid.x(i) / L, grid.y(j) / L
                bed[i, j] = 100.0 + 50.0 * np.sin(3 * x) * np.cos(2 * y)
                H[i, j] = 1500.0 * max(1.0 - (x**2 + y**2) / 0.8**2, 0.0)**0.5
                self.melt[i, j] = 1e-5 + 1e-2 * np.exp(-((x - 0.3)**2 + (y + 0.2)**2) / 0.1**2)
        self.geometry.sea_level_elevation.set(0.0)
        self.geometry.ensure_consistency(0.0)

        self.zero = self.constant("zero", 0.0)
        self.W0 = self.constant("W0", 0.01)
        self.P0 = self.constant("P0", 1e6)

    def tearDown(self):
        ctx.config.set_flag(ENABLED, self.enabled)
        ctx.config.set_number(FACTOR, self.factor)

    def constant(self, name, value):
        result = PISM.Scalar(self.grid, name)
        result.set(value)
        return result

    def run_model(self, implicit, factor=1.0):
        ctx.config.set_flag(ENABLED, implicit)
        ctx.config.set_number(FACTOR, factor)

        model = PISM.RoutingHydrology(self.grid)
        model.init(self.zero, self.W0, self.P0)

        inputs = PISM.HydrologyInputs()
        inputs.no_model_mask = None
        inputs.geometry = self.geometry
        inputs.basal_melt_rate = self.melt
        inputs.ice_sliding_speed = self.zero
        inputs.surface_input_rate = self.zero

        dt = 86400.0
        flow = 0.0
        total_input = 0.0
        for k in range(5):
            model.update(k * dt, dt, inputs)
            flow += model.mass_change_due_to_lateral_flow().to_numpy().sum()
            total_input += model.mass_change_due_to_input().to_numpy().sum()

        return (model.subglacial_water_thickness().to_numpy().copy(), flow / total_input)

    def test_implicit(self):
        "Routing: semi-implicit time stepping"
        W_explicit, _ = self.run_model(False)

        self.assertGreater(W_explicit.max(), 0.1)

        # (time step factor, allowed relative difference in the L1 norm)
        for factor, tolerance in [(1.0, 0.02), (10.0, 0.05), (1e6, 0.2)]:
            W, net_flow = self.run_model(True, factor)

            self.assertTrue(np.all(np.isfinite(W)))
            # non-negative
            self.assertGreaterEqual(W.min(), 0.0)
            # lateral flow redistributes water without creating or destroying it (up to the
            # tolerance of the linear solver)
            self.assertLess(abs(net_flow), 1e-6)
            # close to the result of the explicit scheme
            difference = np.abs(W - W_explicit).sum() / np.abs(W_explicit).sum()
            self.assertLess(difference, tolerance, f"time step factor {factor}")
