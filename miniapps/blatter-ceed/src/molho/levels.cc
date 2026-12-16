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

/* MOLHO: coarse levels of geometric multigrid.
 *
 * With Galerkin coarse operators (-molho_pc_mg_galerkin both) PETSc computes the operator
 * of a coarse level as a matrix product, and nothing here is used. Without them
 * (-molho_pc_mg_galerkin none) PETSc asks for the Jacobian on each coarse grid,
 * linearized at the solution restricted to that grid. This file provides what is needed
 * to compute it:
 *
 * - a context (MolhoApp) for each coarse grid, with inputs (ice thickness, hardness, yield
 *   stress) restricted from the next finer grid, and
 * - the matrix PETSc gets from DMCreateMatrix() for a coarse grid: with libCEED either a
 *   matrix that uses libCEED's sparsity pattern or a matrix-free operator.
 *
 * Inputs are *restricted*, not recomputed: a model has them on its own grid only. (GLIDE
 * does the same and reports that recomputing flags on coarse grids hurts convergence.)
 */

#include <petsc/private/dmimpl.h> /* needed to replace DMCreateMatrix() of a DMDA */

#include "molho/molho.hh"

/* DMCreateMatrix() of a DMDA, replaced by molho_create_matrix() on coarse grids */
static PetscErrorCode (*da_create_matrix)(DM, Mat *) = NULL;

/*!
 * Restrict input fields from the grid of `fine` to the grid of `coarse`: weighted
 * averages (the transpose of the bilinear interpolation, scaled so that constants are
 * preserved) or values at the nodes the two grids share (`inject`).
 */
static PetscErrorCode restrict_inputs(MolhoApp *fine, MolhoApp *coarse, bool inject) {
  PetscFunctionBeginUser;
  Vec F, C;
  PetscCall(DMCreateGlobalVector(fine->da_p, &F));
  PetscCall(DMCreateGlobalVector(coarse->da_p, &C));
  // Copy values at owned nodes. (DMLocalToGlobal() with INSERT_VALUES does not support
  // periodic grids on one rank.)
  {
    DMDALocalInfo  info;
    PetscScalar ***local, ***global;
    PetscCall(DMDAGetLocalInfo(fine->da_p, &info));
    PetscCall(DMDAVecGetArrayDOFRead(fine->da_p, fine->P_local, &local));
    PetscCall(DMDAVecGetArrayDOFWrite(fine->da_p, F, &global));
    for (PetscInt j = info.ys; j < info.ys + info.ym; ++j) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; ++i) {
        for (PetscInt k = 0; k < info.dof; ++k) {
          global[j][i][k] = local[j][i][k];
        }
      }
    }
    PetscCall(DMDAVecRestoreArrayDOFRead(fine->da_p, fine->P_local, &local));
    PetscCall(DMDAVecRestoreArrayDOFWrite(fine->da_p, F, &global));
  }

  if (inject) {
    Mat injection;
    PetscCall(DMCreateInjection(coarse->da_p, fine->da_p, &injection));
    PetscCall(MatRestrict(injection, F, C));
    PetscCall(MatDestroy(&injection));
  } else {
    Mat interpolation;
    Vec scale;
    PetscCall(DMCreateInterpolation(coarse->da_p, fine->da_p, &interpolation, &scale));
    PetscCall(MatRestrict(interpolation, F, C));
    PetscCall(VecPointwiseMult(C, C, scale));
    PetscCall(MatDestroy(&interpolation));
    PetscCall(VecDestroy(&scale));
  }

  PetscCall(DMGlobalToLocal(coarse->da_p, C, INSERT_VALUES, coarse->P_local));
  PetscCall(VecDestroy(&F));
  PetscCall(VecDestroy(&C));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode destroy_level(MolhoApp *level) {
  PetscFunctionBeginUser;
  PetscCall(molho_ceed_destroy(level));
  PetscCall(molho_destroy_grid(level));
  delete level;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_destroy_levels(MolhoApp *app) {
  PetscFunctionBeginUser;
  for (auto &l : app->coarse) {
    PetscCall(destroy_level(l.second));
  }
  app->coarse.clear();
  app->finer.clear();
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_level(MolhoApp *app, DM da, MolhoApp **result) {
  PetscFunctionBeginUser;
  PetscCheck(app->fine == nullptr, app->comm, PETSC_ERR_ARG_WRONG, "expected the context of the finest grid");

  if (da == app->da) {
    *result = app;
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  PetscInt level = 0;
  PetscCall(DMGetCoarsenLevel(da, &level));
  PetscCheck(level > 0, app->comm, PETSC_ERR_ARG_WRONG, "expected a grid created by coarsening");

  auto found = app->coarse.find(level);
  if (found != app->coarse.end()) {
    if (found->second->da == da) {
      *result = found->second;
      PetscFunctionReturn(PETSC_SUCCESS);
    }
    // a different grid (a new preconditioner): start over
    PetscCall(destroy_level(found->second));
    app->coarse.erase(found);
  }

  // inputs come from the next finer grid
  MolhoApp *parent = nullptr;
  {
    auto finer = app->finer.find(da);
    PetscCheck(finer != app->finer.end(), app->comm, PETSC_ERR_PLIB, "level %d: cannot find the next finer grid",
               (int)level);
    PetscCall(molho_level(app, finer->second, &parent));
  }

  MolhoApp *l      = new MolhoApp;
  l->comm          = app->comm;
  l->config        = parent->config;
  l->physics       = app->physics;
  l->use_picard    = app->use_picard;
  l->ssa           = app->ssa;
  l->ceed_assembly = app->ceed_assembly;
  l->probe_blocks  = app->probe_blocks;
  l->fine          = app;
  l->level         = level;
  l->da            = da;
  PetscCall(PetscObjectReference((PetscObject)da));
  app->coarse[level] = l;

  // the grid: the same domain, fewer nodes
  {
    PetscInt       Mx, My;
    DMBoundaryType bx, by;
    PetscCall(DMDAGetInfo(da, NULL, &Mx, &My, NULL, NULL, NULL, NULL, NULL, NULL, &bx, &by, NULL, NULL));
    const Config &p = parent->config;
    l->config.Mx    = Mx;
    l->config.My    = My;
    l->config.dx    = (bx == DM_BOUNDARY_PERIODIC) ? p.dx * p.Mx / Mx : p.dx * (p.Mx - 1) / (Mx - 1);
    l->config.dy    = (by == DM_BOUNDARY_PERIODIC) ? p.dy * p.My / My : p.dy * (p.My - 1) / (My - 1);
  }

  PetscCall(molho_create_fields(l));
  PetscCall(restrict_inputs(parent, l, app->inject_inputs));
  l->prescribed_scale = app->prescribed_scale;
  PetscCall(molho_init_masks(l));

  // libCEED operators if the finest grid has them (libCEED assembly or -verify)
  if (app->ceed != nullptr) {
    PetscCall(molho_ceed_setup_level(l));
  }

  *result = l;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * DMCreateMatrix() for a coarse grid. PETSc calls this when it sets up a level of
 * geometric multigrid without Galerkin coarse operators.
 *
 * - native assembly: the matrix a DMDA creates, with the sparsity pattern of the grid;
 * - libCEED: a matrix with libCEED's sparsity pattern, or (-mg_matrix_free, all levels
 *   except for the coarsest) a matrix-free operator.
 */
static PetscErrorCode molho_create_matrix(DM da, Mat *J) {
  PetscFunctionBeginUser;
  MolhoApp *app = nullptr;
  PetscCall(DMGetApplicationContext(da, &app));

  if (app == nullptr or app->ceed == nullptr or not app->ceed_assembly) {
    PetscCall(da_create_matrix(da, J));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  MolhoApp *level = nullptr;
  PetscCall(molho_level(app, da, &level));

  // the coarsest grid is the one that was not coarsened
  DM coarser = NULL;
  PetscCall(DMGetCoarseDM(da, &coarser));

  if (app->mg_matrix_free and coarser != NULL) {
    PetscCall(molho_ceed_create_shell(level, J));
  } else {
    PetscCall(molho_ceed_create_assembled(level, J));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_setup_coarse_dm(MolhoApp *app, DM fine, DM coarse) {
  PetscFunctionBeginUser;
  app->finer[coarse] = fine;
  // vectors of the same type as on the finest grid (GPU or not)
  {
    VecType type;
    PetscCall(DMGetVecType(app->da, &type));
    PetscCall(DMSetVecType(coarse, type));
  }
  PetscCall(DMSetApplicationContext(coarse, app));

  // DMCoarsen() copies this function pointer from the finer grid: it is either the
  // original or molho_create_matrix()
  if (coarse->ops->creatematrix != molho_create_matrix) {
    PetscCheck(da_create_matrix == NULL or da_create_matrix == coarse->ops->creatematrix,
               PetscObjectComm((PetscObject)coarse), PETSC_ERR_PLIB, "unexpected implementation of DMCreateMatrix()");
    da_create_matrix          = coarse->ops->creatematrix;
    coarse->ops->creatematrix = molho_create_matrix;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! The matrix a DMDA creates for the grid `da` (with DMSetMatrixPreallocateSkip(): without
 *  a sparsity pattern), whether DMCreateMatrix() was replaced for this grid or not. */
PetscErrorCode molho_da_create_matrix(DM da, Mat *J) {
  PetscFunctionBeginUser;
  if (da->ops->creatematrix == molho_create_matrix) {
    PetscCall(da_create_matrix(da, J));
    PetscCall(MatSetDM(*J, da));
  } else {
    PetscCall(DMCreateMatrix(da, J));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
