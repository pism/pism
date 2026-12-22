#!/usr/bin/env python3
"""Check the time-averaged water flux reported by hydrology::Routing and
hydrology::Distributed.

The flux during each hydrology sub-step has to be weighted by the length of that
sub-step. In particular, the flux should not be zero if a model takes one sub-step, and
splitting a short update into several sub-steps should not change it much.
"""

from unittest import TestCase

import numpy as np

import PISM

ctx = PISM.Context()
ctx.log.set_threshold(1)

DT_MAX = "hydrology.maximum_time_step"


class HydrologyFlux(TestCase):
    def setUp(self):
        self.dt_max = ctx.config.get_number(DT_MAX)

        L = 50e3
        M = 31
        self.grid = PISM.Grid.Shallow(ctx.ctx, L, L, 0, 0, M, M,
                                      PISM.CELL_CENTER, PISM.NOT_PERIODIC)
        grid = self.grid

        # an ice dome surrounded by ice-free land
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

    def tearDown(self):
        ctx.config.set_number(DT_MAX, self.dt_max)

    def constant(self, name, value):
        result = PISM.Scalar(self.grid, name)
        result.set(value)
        return result

    def flux(self, Model, dt, N):
        "Run for `dt` seconds using `N` equal sub-steps; return the average flux."
        # the units of this parameter are "365 days"
        ctx.config.set_number(DT_MAX, (dt / N) / (365 * 86400.0))

        model = Model(self.grid)
        model.init(self.zero, self.W0, self.P0)

        inputs = PISM.HydrologyInputs()
        inputs.no_model_mask = None
        inputs.geometry = self.geometry
        inputs.basal_melt_rate = self.zero
        inputs.ice_sliding_speed = self.zero
        inputs.surface_input_rate = self.zero

        model.update(0, dt, inputs)

        return model.flux().to_numpy().copy()

    def check(self, Model):
        # short enough to be allowed by stability criteria and to keep changes in the
        # flux during this time small
        dt = 600.0

        Q_1 = self.flux(Model, dt, 1)
        Q_4 = self.flux(Model, dt, 4)

        scale = np.max(np.abs(Q_4))

        self.assertGreater(scale, 0.0)
        self.assertGreater(np.max(np.abs(Q_1)), 0.0)

        np.testing.assert_allclose(Q_1, Q_4, rtol=0, atol=0.02 * scale)

    def test_routing(self):
        "Routing: time-averaged flux"
        self.check(PISM.RoutingHydrology)

    def test_distributed(self):
        "Distributed: time-averaged flux"
        self.check(PISM.DistributedHydrology)
