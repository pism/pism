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

#include <petsc/private/dmimpl.h> /* needed to replace DMCreateInterpolation() of a DMDA */

#include "molho/molho.hh"

MolhoContext molho_physics(const Config &config, double H_reg, double spring_strain_rate) {
  MolhoContext result;
  const double n = config.glen_n;

  result.physics = config.physics();
  // The residual is divided by this: with stresses measured in meters of ice, as in GLIDE.
  result.physics.scaling = config.rho_ice * config.g;

  const double S_1 = (n + 2.0) * (n + 2.0) / (2.0 * n + 1.0);
  const double c   = (2.0 * n + 1.0) / std::pow(n + 2.0, 2.0 * n / (n + 1.0));

  result.kappa1 = 1.0 / (2.0 * n + 3.0);
  result.kappa2 = c * S_1 / 4.0;

  // thin ice: see molho-common.h
  result.H_reg2 = H_reg * H_reg;
  result.spring = 0.0;
  // set by the driver (-water_drag)
  result.water_drag = 0.0;
  if (H_reg > 0.0) {
    // the viscosity at a fixed strain rate, divided by the ice hardness
    CeedScalar eta = 0.0, deta = 0.0;
    blatter_viscosity(&result.physics, 1.0, spring_strain_rate * spring_strain_rate, &eta, &deta);
    result.spring = eta;
  }

  return result;
}

/* DMCreateInterpolation() of a DMDA, replaced by molho_create_interpolation() */
static PetscErrorCode (*da_create_interpolation)(DM, DM, Mat *, Vec *) = NULL;

/*!
 * Create the interpolation from the `coarse` to the `fine` grid and make sure it has the
 * block size of the grid (the number of unknowns at a node).
 *
 * Geometric multigrid (PCMG) computes Galerkin coarse operators as products P^T A P, and
 * the product gets its block size from the interpolation P. With GPU matrices PETSc
 * 3.26.2 converts P from MAIJ to AIJCUSPARSE, and on one rank the result has block size
 * 1. Coarse operators have block size 1 then, point-block Jacobi smoothers on coarse
 * levels turn into Jacobi smoothers and algebraic multigrid (GAMG) on the coarsest level
 * treats the unknowns at a node as unrelated.
 *
 * Setting the block size here, before PCMG uses P, corrects all of that at the source.
 * (The Blatter solver corrects block sizes of coarse operators after the preconditioner
 * was set up and rebuilds what depends on them, see block_sizes.cc. Rebuilding GAMG that
 * way made cuSPARSE hang in MatPtAP() for small MOLHO problems on a GPU.)
 *
 * Options:
 *   -fix_level_block_sizes <bool>      default: true
 *   -discard_level_block_sizes <bool>  for testing on CPUs, where block sizes are right:
 *                                      convert P to AIJ and set its block size to 1
 *                                      first, as PETSc does on a GPU (default: false)
 */
static PetscErrorCode molho_create_interpolation(DM coarse, DM fine, Mat *P, Vec *scale) {
  PetscFunctionBeginUser;
  PetscCall(da_create_interpolation(coarse, fine, P, scale));

  PetscInt dof = 1;
  PetscCall(DMDAGetInfo(fine, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &dof, NULL, NULL, NULL, NULL,
                        NULL));

  PetscBool fix = PETSC_TRUE, discard = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-fix_level_block_sizes", &fix, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-discard_level_block_sizes", &discard, NULL));

  if (discard) {
    PetscBool   is_maij = PETSC_FALSE;
    PetscMPIInt size    = 1;
    PetscCall(PetscObjectTypeCompareAny((PetscObject)*P, &is_maij, MATSEQMAIJ, MATMPIMAIJ, ""));
    if (is_maij) {
      PetscCallMPI(MPI_Comm_size(PetscObjectComm((PetscObject)*P), &size));
      PetscCall(MatConvert(*P, size == 1 ? MATSEQAIJ : MATMPIAIJ, MAT_INPLACE_MATRIX, P));
    }
    PetscCall(MatSetBlockSizes(*P, 1, 1));
  }

  if (fix) {
    PetscInt row_bs = 1, column_bs = 1;
    PetscCall(MatGetBlockSizes(*P, &row_bs, &column_bs));
    if (row_bs != dof or column_bs != dof) {
      PetscCall(MatSetBlockSizes(*P, dof, dof));
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Make DMCreateInterpolation(da, ...) call molho_create_interpolation(). */
static PetscErrorCode replace_interpolation(DM da) {
  PetscFunctionBeginUser;
  if (da->ops->createinterpolation != molho_create_interpolation) {
    PetscCheck(da->ops->createinterpolation, PetscObjectComm((PetscObject)da), PETSC_ERR_SUP,
               "this DM cannot create an interpolation");
    PetscCheck(da_create_interpolation == NULL or
                   da_create_interpolation == da->ops->createinterpolation,
               PetscObjectComm((PetscObject)da), PETSC_ERR_PLIB,
               "unexpected implementation of DMCreateInterpolation()");
    da_create_interpolation      = da->ops->createinterpolation;
    da->ops->createinterpolation = molho_create_interpolation;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Called by PETSc's multigrid machinery when it creates a `coarse` grid: PCMG asks the
 * coarse grid for the interpolation, and a new grid does not inherit the replacement.
 */
static PetscErrorCode molho_coarsening_hook(DM fine, DM coarse, void *ctx) {
  PetscFunctionBeginUser;
  PetscCall(replace_interpolation(coarse));
  PetscCall(molho_setup_coarse_dm((MolhoApp *)ctx, fine, coarse));
  PetscCall(DMCoarsenHookAdd(coarse, molho_coarsening_hook, NULL, ctx));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create vectors for input fields and prescribed degrees of freedom on the grid `app->da`. */
PetscErrorCode molho_create_fields(MolhoApp *app) {
  PetscFunctionBeginUser;
  // input fields: the same grid and domain decomposition
  PetscCall(DMDACreateCompatibleDMDA(app->da, sizeof(MolhoParameters) / sizeof(PetscScalar), &app->da_p));
  PetscCall(DMSetUp(app->da_p));
  PetscCall(DMCreateLocalVector(app->da_p, &app->P_local));

  PetscCall(DMCreateGlobalVector(app->da, &app->mask));
  PetscCall(VecDuplicate(app->mask, &app->not_mask));
  PetscCall(VecDuplicate(app->mask, &app->bc));
  PetscCall(DMCreateLocalVector(app->da, &app->mask_local));
  PetscCall(VecDuplicate(app->mask_local, &app->bc_local));
  PetscFunctionReturn(PETSC_SUCCESS);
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

  // geometric multigrid: interpolation matrices with the right block size
  PetscCall(replace_interpolation(app->da));
  PetscCall(DMCoarsenHookAdd(app->da, molho_coarsening_hook, NULL, app));

  PetscCall(molho_create_fields(app));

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

namespace {
//! GLIDE's clip: zero for e <= 0, e^2 / (2 d) for 0 < e < d, e - d / 2 beyond.
double clip(double e, double d) {
  if (e <= 0.0) {
    return 0.0;
  }
  if (e < d) {
    return 0.5 * e * e / d;
  }
  return e - 0.5 * d;
}
} // namespace

bool molho_rock_clip(double scale, const double surface[4], const double thickness[4], const int i_offset[4],
                     const int j_offset[4], double cx[4], double cy[4]) {
  for (int k = 0; k < 4; ++k) {
    cx[k] = 0.0;
    cy[k] = 0.0;
  }
  if (scale < 0.0) {
    return false;
  }

  bool result = false;
  // edges from the node a to the node b
  for (int a = 0; a < 4; ++a) {
    for (int b = 0; b < 4; ++b) {
      const bool along_x = (i_offset[a] == 0 and i_offset[b] == 1 and j_offset[a] == j_offset[b]),
                 along_y = (j_offset[a] == 0 and j_offset[b] == 1 and i_offset[a] == i_offset[b]);
      if (not(along_x or along_y)) {
        continue;
      }
      const double c = (clip((surface[b] - thickness[b]) - surface[a], scale) -
                        clip((surface[a] - thickness[a]) - surface[b], scale));
      if (c != 0.0) {
        (along_x ? cx : cy)[b] = c;
        result                 = true;
      }
    }
  }
  return result;
}

void molho_flotation(double r, double sea_level, double p_exponent, MolhoParameters &p) {
  const double H = p.thickness, depth = sea_level - p.bed;

  p.surface = std::max(p.bed + H, sea_level + (1.0 - r) * H);

  // The thickness is limited from below here, so that bare ground at the water line
  // counts as grounded (GLIDE's FLOTATION_H_MIN).
  const double H_f = std::max(H, 1e-3), xi = std::min(std::max((r * H_f - depth) / (r * H_f), 0.0), 1.0);

  // xi^p; zero for xi = 0 whatever p is (pow(0, 0) is 1)
  p.tauc *= (xi > 0.0) ? std::pow(xi, p_exponent) : 0.0;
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

  // thickness, yield stress
  PetscReal minima[2] = { PETSC_MAX_REAL, PETSC_MAX_REAL }, global_minima[2] = { 0.0, 0.0 };
  PetscReal maxima[2] = { 0.0, 0.0 }, global_maxima[2] = { 0.0, 0.0 }; // thickness, hardness
  PetscInt  ice_free = 0, global_ice_free = 0, clipped = 0, global_clipped = 0;
  // owned nodes: floating ice, open water, grounded ice with a reduced yield stress, and
  // nodes that nothing holds without the water drag (no ice and no yield stress)
  PetscInt     marine[4] = { 0, 0, 0, 0 }, global_marine[4] = { 0, 0, 0, 0 };
  const double r         = c.rho_ice / c.rho_water;
  {
    MolhoParameters **P;
    PetscCall(DMDAVecGetArray(app->da_p, app->P_local, &P));
    for (PetscInt j = info.gys; j < info.gys + info.gym; j++) {
      for (PetscInt i = info.gxs; i < info.gxs + info.gxm; i++) {
        app->problem->parameters(c.x_min + i * c.dx, c.y_min + j * c.dy, P[j][i]);
        const bool owned = (i >= info.xs and i < info.xs + info.xm and j >= info.ys and j < info.ys + info.ym);
        if (app->marine) {
          const double tauc = P[j][i].tauc, H = P[j][i].thickness;
          const bool   afloat = (r * H < app->sea_level - P[j][i].bed);
          molho_flotation(r, app->sea_level, app->flotation_p, P[j][i]);
          if (owned) {
            marine[0] += (afloat and H > 0.0) ? 1 : 0;
            marine[1] += (afloat and H <= 0.0) ? 1 : 0;
            marine[2] += (not afloat and H > 0.0 and P[j][i].tauc < tauc) ? 1 : 0;
          }
        }
        if (owned and P[j][i].thickness <= 0.0 and P[j][i].tauc <= 0.0) {
          marine[3] += 1;
        }
        {
          CeedScalar D = 0.0, sigma = 0.0;
          molho_thin_ice(&app->physics, P[j][i].thickness, P[j][i].hardness, &D, &sigma);
          P[j][i].spring = sigma;
        }
        minima[0] = std::min(minima[0], (PetscReal)P[j][i].thickness);
        minima[1] = std::min(minima[1], (PetscReal)P[j][i].tauc);
        if (P[j][i].thickness <= 0.0 and i >= info.xs and i < info.xs + info.xm and j >= info.ys and
            j < info.ys + info.ym) {
          ice_free += 1;
        }
        maxima[0] = std::max(maxima[0], (PetscReal)P[j][i].thickness);
        maxima[1] = std::max(maxima[1], (PetscReal)P[j][i].hardness);
      }
    }
    // "rock cannot push ice": count the elements (each on the rank that owns its lower
    // left node) in which the driving stress is clipped
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        if (i + 1 >= info.gxs + info.gxm or j + 1 >= info.gys + info.gym) {
          continue;
        }
        const int    i_offset[4] = { 0, 1, 0, 1 }, j_offset[4] = { 0, 0, 1, 1 };
        double       s[4], H[4], cx[4], cy[4];
        for (int k = 0; k < 4; ++k) {
          s[k] = P[j + j_offset[k]][i + i_offset[k]].surface;
          H[k] = P[j + j_offset[k]][i + i_offset[k]].thickness;
        }
        if (molho_rock_clip(app->rock_clip, s, H, i_offset, j_offset, cx, cy)) {
          clipped += 1;
        }
      }
    }
    PetscCall(DMDAVecRestoreArray(app->da_p, app->P_local, &P));
  }
  PetscCallMPI(MPI_Allreduce(&clipped, &global_clipped, 1, MPIU_INT, MPI_SUM, app->comm));
  if (global_clipped > 0) {
    PetscCall(PetscPrintf(app->comm,
                          "rock cannot push ice: the driving stress is clipped in %" PetscInt_FMT
                          " elements (-rock_clip %g m)\n",
                          global_clipped, app->rock_clip));
  }
  PetscCallMPI(MPI_Allreduce(minima, global_minima, 2, MPIU_REAL, MPIU_MIN, app->comm));
  PetscCallMPI(MPI_Allreduce(maxima, global_maxima, 2, MPIU_REAL, MPIU_MAX, app->comm));
  PetscCallMPI(MPI_Allreduce(&ice_free, &global_ice_free, 1, MPIU_INT, MPI_SUM, app->comm));
  PetscCallMPI(MPI_Allreduce(marine, global_marine, 4, MPIU_INT, MPI_SUM, app->comm));

  if (app->marine) {
    PetscCall(PetscPrintf(app->comm,
                          "sea level %g m: %" PetscInt_FMT " nodes with floating ice, %" PetscInt_FMT
                          " with open water, %" PetscInt_FMT " with grounded ice and a reduced yield stress "
                          "(-flotation_p %g); water drag %g Pa a/m\n",
                          app->sea_level, global_marine[0], global_marine[1], global_marine[2], app->flotation_p,
                          (double)(app->physics.water_drag / seconds_per_year)));
  }

  if (app->physics.H_reg2 > 0.0) {
    // Thin-ice regularization: the equations are used on the whole grid. Where there is
    // no ice the only resistance to the depth-averaged velocity is the one of the bed, so
    // it has to be there.
    PetscCheck(global_minima[0] >= 0.0, app->comm, PETSC_ERR_ARG_OUTOFRANGE,
               "ice thickness cannot be negative (the minimum is %g m)", (double)global_minima[0]);
    PetscCheck(global_marine[3] == 0 or app->physics.water_drag > 0.0, app->comm, PETSC_ERR_ARG_OUTOFRANGE,
               "%" PetscInt_FMT " ice-free nodes have no basal yield stress (open water?): nothing holds the "
               "velocity there. Set -water_drag (Pa a/m; GLIDE's default corresponds to 0.09)",
               global_marine[3]);
    PetscCall(PetscPrintf(app->comm, "thin-ice regularization: H_reg = %g m, %" PetscInt_FMT " ice-free nodes\n",
                          (double)std::sqrt(app->physics.H_reg2), global_ice_free));
  } else {
    // Without it the thickness has to be positive: the equations contain 1 / H.
    PetscCheck(global_minima[0] > 0.0 and global_minima[0] >= c.H_min, app->comm, PETSC_ERR_SUP,
               "ice thickness has to be positive and at least H_min = %g m everywhere (the minimum is %g m): "
               "set -H_reg to solve problems with ice margins",
               (double)c.H_min, (double)global_minima[0]);
  }

  // The size of a diagonal entry of the Jacobian: (viscosity) * (thickness) / (scaling),
  // using the viscosity at a typical strain rate (1e-10 1/s, about 0.003 1/year).
  {
    CeedScalar eta = 0.0, deta = 0.0;
    blatter_viscosity(&app->physics.physics, global_maxima[1], 1e-20, &eta, &deta);
    app->prescribed_scale = eta * global_maxima[0] / app->physics.physics.scaling;
  }

  PetscCall(molho_init_masks(app));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Set the vectors describing prescribed degrees of freedom. */
PetscErrorCode molho_init_masks(MolhoApp *app) {
  PetscFunctionBeginUser;
  PetscCall(VecSet(app->mask, 1.0));
  PetscCall(VecSet(app->bc, 0.0));
  if (app->ssa) {
    PetscCall(VecStrideSet(app->mask, 2, 0.0));
    PetscCall(VecStrideSet(app->mask, 3, 0.0));
  }
  PetscCall(VecSet(app->not_mask, 1.0));
  PetscCall(VecAXPY(app->not_mask, -1.0, app->mask));

  PetscCall(DMGlobalToLocal(app->da, app->mask, INSERT_VALUES, app->mask_local));
  PetscCall(DMGlobalToLocal(app->da, app->bc, INSERT_VALUES, app->bc_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}
