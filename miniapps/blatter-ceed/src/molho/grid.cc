/* Copyright (C) 2026 PISM Authors
 *
 * This file is part of PISM.
 *
 * PISM is free software; you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation; either version 3 of the License, or (at your option) any later
 * version.
 *
 * PISM is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License
 * along with PISM; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
 */

/* MOLHO: the grid, input fields and prescribed degrees of freedom. */

#include <cmath>

#include "molho/molho.hh"

MolhoContext molho_physics(const Config &config) {
  MolhoContext result;
  const double n = config.glen_n;

  result.physics = config.physics();
  // The residual is divided by this: with stresses measured in meters of ice, as in GLIDE.
  result.physics.scaling = config.rho_ice * config.g;

  const double S_1 = (n + 2.0) * (n + 2.0) / (2.0 * n + 1.0);
  const double c   = (2.0 * n + 1.0) / std::pow(n + 2.0, 2.0 * n / (n + 1.0));

  result.kappa1 = 1.0 / (2.0 * n + 3.0);
  result.kappa2 = c * S_1 / 4.0;

  return result;
}

PetscErrorCode molho_setup_grid(MolhoApp *app, const char *prefix) {
  PetscFunctionBeginUser;

  const Config &c = app->config;

  DMBoundaryType bx = app->problem->x_periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE,
                 by = app->problem->y_periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE;
  PetscInt       dof = sizeof(MolhoField) / sizeof(PetscScalar), stencil_width = 1;

  PetscCall(DMDACreate2d(app->comm, bx, by, DMDA_STENCIL_BOX, c.Mx, c.My, PETSC_DECIDE, PETSC_DECIDE, dof,
                         stencil_width, NULL, NULL, &app->da));
  PetscCall(DMSetOptionsPrefix(app->da, prefix));
  PetscCall(DMSetFromOptions(app->da));
  PetscCall(DMSetUp(app->da));
  PetscCall(DMDASetFieldName(app->da, 0, "u"));
  PetscCall(DMDASetFieldName(app->da, 1, "v"));
  PetscCall(DMDASetFieldName(app->da, 2, "u_d"));
  PetscCall(DMDASetFieldName(app->da, 3, "v_d"));

  // input fields: the same grid and domain decomposition
  PetscCall(DMDACreateCompatibleDMDA(app->da, sizeof(MolhoParameters) / sizeof(PetscScalar), &app->da_p));
  PetscCall(DMSetUp(app->da_p));
  PetscCall(DMCreateLocalVector(app->da_p, &app->P_local));

  PetscCall(DMCreateGlobalVector(app->da, &app->mask));
  PetscCall(VecDuplicate(app->mask, &app->not_mask));
  PetscCall(VecDuplicate(app->mask, &app->bc));
  PetscCall(DMCreateLocalVector(app->da, &app->mask_local));
  PetscCall(VecDuplicate(app->mask_local, &app->bc_local));

  PetscCall(PetscPrintf(app->comm, "MOLHO grid: %d x %d nodes, %d unknowns\n", (int)c.Mx, (int)c.My,
                        (int)(c.Mx * c.My * dof)));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_destroy_grid(MolhoApp *app) {
  PetscFunctionBeginUser;
  PetscCall(VecDestroy(&app->mask));
  PetscCall(VecDestroy(&app->not_mask));
  PetscCall(VecDestroy(&app->bc));
  PetscCall(VecDestroy(&app->mask_local));
  PetscCall(VecDestroy(&app->bc_local));
  PetscCall(VecDestroy(&app->P_local));
  PetscCall(DMDestroy(&app->da_p));
  PetscCall(DMDestroy(&app->da));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Set input fields at all nodes (ghosts included) and the vectors describing prescribed
 * degrees of freedom.
 */
PetscErrorCode molho_init_parameters(MolhoApp *app) {
  PetscFunctionBeginUser;

  const Config &c = app->config;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da_p, &info));

  PetscReal H_min = PETSC_MAX_REAL, global_H_min = 0.0;
  PetscReal maxima[2] = { 0.0, 0.0 }, global_maxima[2] = { 0.0, 0.0 }; // thickness, hardness
  {
    MolhoParameters **P;
    PetscCall(DMDAVecGetArray(app->da_p, app->P_local, &P));
    for (PetscInt j = info.gys; j < info.gys + info.gym; j++) {
      for (PetscInt i = info.gxs; i < info.gxs + info.gxm; i++) {
        app->problem->parameters(c.x_min + i * c.dx, c.y_min + j * c.dy, P[j][i]);
        H_min = std::min(H_min, (PetscReal)P[j][i].thickness);
        maxima[0] = std::max(maxima[0], (PetscReal)P[j][i].thickness);
        maxima[1] = std::max(maxima[1], (PetscReal)P[j][i].hardness);
      }
    }
    PetscCall(DMDAVecRestoreArray(app->da_p, app->P_local, &P));
  }
  PetscCallMPI(MPI_Allreduce(&H_min, &global_H_min, 1, MPIU_REAL, MPIU_MIN, app->comm));
  PetscCallMPI(MPI_Allreduce(maxima, global_maxima, 2, MPIU_REAL, MPIU_MAX, app->comm));

  // Ice margins (ice-free nodes, calving fronts) are not implemented: all elements have
  // to be "icy".
  PetscCheck(global_H_min > 0.0 and global_H_min >= c.H_min, app->comm, PETSC_ERR_SUP,
             "ice thickness has to be positive and at least H_min = %g m everywhere (the minimum is %g m): "
             "ice margins are not implemented",
             (double)c.H_min, (double)global_H_min);

  // prescribed degrees of freedom
  PetscCall(VecSet(app->mask, 1.0));
  PetscCall(VecSet(app->bc, 0.0));
  if (app->ssa) {
    PetscCall(VecStrideSet(app->mask, 2, 0.0));
    PetscCall(VecStrideSet(app->mask, 3, 0.0));
  }
  PetscCall(VecSet(app->not_mask, 1.0));
  PetscCall(VecAXPY(app->not_mask, -1.0, app->mask));

  // The size of a diagonal entry of the Jacobian: (viscosity) * (thickness) / (scaling),
  // using the viscosity at a typical strain rate (1e-10 1/s, about 0.003 1/year).
  {
    CeedScalar eta = 0.0, deta = 0.0;
    blatter_viscosity(&app->physics.physics, global_maxima[1], 1e-20, &eta, &deta);
    app->prescribed_scale = eta * global_maxima[0] / app->physics.physics.scaling;
  }

  PetscCall(DMGlobalToLocal(app->da, app->mask, INSERT_VALUES, app->mask_local));
  PetscCall(DMGlobalToLocal(app->da, app->bc, INSERT_VALUES, app->bc_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}
