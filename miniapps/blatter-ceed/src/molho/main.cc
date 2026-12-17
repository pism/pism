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

static const char help[] =
    "Standalone MOLHO stress balance solver: a depth-integrated, shear-resolving model with\n"
    "two 2D velocity fields (the form used by GLIDE), discretized with Q1 elements.\n\n"
    "Runs ISMIP-HOM experiments A-D, an inclined slab, a manufactured solution and a dome\n"
    "with an ice margin (needs -H_reg) using either\n"
    "element loops (-assembly native) or libCEED operators (-assembly ceed).\n\n"
    "Options:\n"
    "  -problem <name>     ismip_hom_{a,b,c,d}, slab, manufactured, dome\n"
    "  -assembly <type>    native (default) or ceed\n"
    "  -ceed <resource>    libCEED resource, e.g. /cpu/self or /gpu/cuda (default: /cpu/self)\n"
    "  -jacobian_mf        (ceed) apply the Jacobian matrix-free; the assembled matrix is used\n"
    "                      to build the preconditioner\n"
    "  -mg_matrix_free     (ceed, with -molho_pc_type mg) no assembled Jacobian except on the\n"
    "                      coarsest level: Jacobians are applied matrix-free, smoothers get\n"
    "                      diagonal blocks from libCEED, operators of coarse levels are\n"
    "                      computed on coarse grids (-molho_pc_mg_galerkin none)\n"
    "  -mg_probe_blocks <b>  smoothers of matrix-free levels: get diagonal blocks from 16\n"
    "                      applications of the Jacobian and invert and apply them with libCEED\n"
    "                      (default: true; false: libCEED assembles the block diagonal, the\n"
    "                      host inverts it)\n"
    "  -coarse_inputs <t>  how coarse grids get ice thickness, hardness and yield stress from\n"
    "                      the next finer grid: average (default) or injection\n"
    "  -picard             use the Picard linearization instead of Newton's method\n"
    "  -ssa                set the deformational velocity to zero: this is the SSA\n"
    "  -H_reg <value>      thin-ice regularization, m (default: 0, i.e. none): with it the\n"
    "                      equations are used on the whole grid and ice thickness can be zero\n"
    "                      (ice margins); 1/H^2 is replaced by 1/(H^2 + H_reg^2)\n"
    "  -H_reg_strain_rate <value>  the strain rate (1/year) used to compute the viscosity of\n"
    "                      the \"spring\" that holds the deformational velocity where ice is\n"
    "                      thinner than H_reg (default: 1e-3)\n"
    "  -sea_level <value>  sea level elevation, m: ice floats where it is thin enough, ice-free\n"
    "                      ground below it is open water (default: no ocean; problems with\n"
    "                      an ocean use 0)\n"
    "  -flotation_p <value>  the basal yield stress is multiplied by xi^p, where xi is the\n"
    "                      effective pressure of a bed connected to the ocean over the weight\n"
    "                      of the ice (default: 1; 0: no reduction under grounded ice)\n"
    "  -water_drag <value> a linear drag added to the basal resistance everywhere, Pa a/m\n"
    "                      (default: 0; needed with open water; GLIDE's default is 0.09)\n"
    "  -rock_clip <value>  \"rock cannot push ice\": where the base of the ice (or bare rock) at\n"
    "                      a node is above the ice surface at a neighbor, the part above does\n"
    "                      not count in the driving stress; the value is the width of the\n"
    "                      transition, m (default: 20, GLIDE's value; negative: no clip)\n"
    "  -beta_max <value>   (ISMIP-HOM) upper limit of the basal resistance, Pa a/m (default: 1e8)\n"
    "  -verify             compare native and libCEED residuals and Jacobians at a random state\n"
    "  -verify_only        stop after -verify (no solve)\n"
    "  -verify_levels <n>  with -verify: check Jacobians on n - 1 coarser grids, too\n"
    "  -fix_level_block_sizes <b>  set block sizes of coarse-level operators of PCMG (default:\n"
    "                      true; works around a PETSc issue with GPU matrices)\n"
    "  -solves <n>         solve n times, each time from a zero initial guess, and report the\n"
    "                      time of each solve; -log_view lists solves after the first one as\n"
    "                      separate stages (for timing without one-time setup costs)\n"
    "  -max_error <value>  fail if the error relative to the exact solution exceeds this\n"
    "  -o <file>           save the solution (PETSc binary Vec, natural ordering: My x Mx x 4)\n"
    "  -molho_...          solver options\n"
    "Grid and physical parameters are the ones of the Blatter mini-app (see\n"
    "config_from_options() in grid.cc); -Mz and -coarsening_factor are ignored.\n\n";

#include <cmath>
#include <cstring>
#include <stdexcept>

#include <petscviewer.h>

#include "molho/molho.hh"

namespace {

/*! Evaluate the native residual outside of SNES. */
PetscErrorCode native_residual(MolhoApp *app, Vec X, Vec F) {
  PetscFunctionBeginUser;
  DMDALocalInfo info;
  Vec           X_local;

  PetscCall(DMDAGetLocalInfo(app->da, &info));
  PetscCall(DMGetLocalVector(app->da, &X_local));
  PetscCall(DMGlobalToLocal(app->da, X, INSERT_VALUES, X_local));

  const MolhoField **x;
  MolhoField       **f;
  PetscCall(DMDAVecGetArrayRead(app->da, X_local, &x));
  PetscCall(DMDAVecGetArray(app->da, F, &f));
  PetscCall(molho_native_function(&info, x, f, app));
  PetscCall(DMDAVecRestoreArray(app->da, F, &f));
  PetscCall(DMDAVecRestoreArrayRead(app->da, X_local, &x));
  PetscCall(DMRestoreLocalVector(app->da, &X_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Assemble the native Jacobian outside of SNES. */
PetscErrorCode native_matrix(MolhoApp *app, Vec X, Mat J) {
  PetscFunctionBeginUser;
  DMDALocalInfo info;
  Vec           X_local;

  PetscCall(DMDAGetLocalInfo(app->da, &info));
  PetscCall(DMGetLocalVector(app->da, &X_local));
  PetscCall(DMGlobalToLocal(app->da, X, INSERT_VALUES, X_local));

  const MolhoField **x;
  PetscCall(DMDAVecGetArrayRead(app->da, X_local, &x));
  PetscCall(molho_native_jacobian(&info, x, J, J, app));
  PetscCall(DMDAVecRestoreArrayRead(app->da, X_local, &x));
  PetscCall(DMRestoreLocalVector(app->da, &X_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Compare libCEED operators to the native code: residuals and Jacobians (Newton and
 * Picard; assembled and matrix-free) evaluated at the same state, and each Jacobian to
 * finite differences of its residual. (See verify_operators() in main.cc.)
 */
PetscErrorCode verify_operators(MolhoApp *app, PetscReal tolerance, PetscBool *success) {
  PetscFunctionBeginUser;

  // A state to linearize at: a random perturbation of a uniform flow.
  PetscReal scale = 100.0 / seconds_per_year;
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-verify_scale", &scale, NULL));

  Vec free = app->mask, prescribed = app->not_mask;

  Vec X, dX, F_native, F_ceed, Y1, Y2, work;
  PetscCall(DMCreateGlobalVector(app->da, &X));
  PetscCall(VecDuplicate(X, &work));
  PetscCall(VecDuplicate(X, &dX));
  PetscCall(VecDuplicate(X, &F_native));
  PetscCall(VecDuplicate(X, &F_ceed));
  PetscCall(VecDuplicate(X, &Y1));
  PetscCall(VecDuplicate(X, &Y2));

  PetscRandom random;
  PetscCall(PetscRandomCreate(app->comm, &random));
  PetscCall(PetscRandomSetInterval(random, -1.0, 1.0));
  PetscCall(PetscRandomSetSeed(random, 2026));
  PetscCall(PetscRandomSeed(random));
  PetscCall(VecSetRandom(X, random));
  PetscCall(VecShift(X, 1.5));
  PetscCall(VecScale(X, scale));
  PetscCall(VecSetRandom(dX, random));
  PetscCall(VecScale(dX, scale));
  PetscCall(PetscRandomDestroy(&random));

  *success = PETSC_TRUE;
  // finite differences are less accurate than comparisons of two implementations
  const PetscReal fd_tolerance = 1e-6;
  auto report = [&](const char *what, PetscReal value, PetscReal tol) {
    bool ok = value <= tol; // false for NaN
    if (not ok) {
      *success = PETSC_FALSE;
    }
    return PetscPrintf(app->comm, "verify: %-50s %10.3e %s\n", what, (double)value, ok ? "ok" : "FAILED");
  };

  // residuals
  {
    PetscReal difference;
    PetscCall(native_residual(app, X, F_native));
    PetscCall(molho_ceed_function(NULL, X, F_ceed, app));
    PetscCall(VecCopy(F_ceed, Y1));
    PetscCall(vector_difference(Y1, F_native, free, work, &difference));
    PetscCall(report("residual, |ceed - native| / |native|", difference, tolerance));
    PetscCall(vector_difference(F_ceed, F_native, prescribed, work, &difference));
    PetscCall(report("residual at prescribed nodes", difference, tolerance));
  }

  // Jacobians
  bool use_picard = app->use_picard;
  for (int picard = 0; picard < 2; ++picard) {
    app->use_picard = (picard == 1);

    Mat J_native, A_ceed, J_ceed;
    PetscCall(DMCreateMatrix(app->da, &J_native));
    PetscCall(native_matrix(app, X, J_native));

    PetscCall(molho_ceed_create_matrices(app, PETSC_TRUE, &A_ceed, &J_ceed));
    PetscCall(molho_ceed_jacobian(NULL, X, A_ceed, J_ceed, app));

    PetscReal difference;
    PetscCall(matrix_difference(J_native, J_ceed, free, &difference));
    PetscCall(report(picard ? "Picard matrix, |ceed - native| / |native|" : "Jacobian, |ceed - native| / |native|",
                     difference, tolerance));
    PetscCall(matrix_difference(J_native, J_ceed, prescribed, &difference));
    PetscCall(report(picard ? "Picard matrix at prescribed nodes" : "Jacobian at prescribed nodes", difference,
                     tolerance));

    // symmetry: the equations come from a functional
    if (picard == 0) {
      Mat       T, S;
      PetscReal norm, norm_J;
      PetscCall(MatTranspose(J_native, MAT_INITIAL_MATRIX, &T));
      PetscCall(MatAXPY(T, -1.0, J_native, DIFFERENT_NONZERO_PATTERN));
      PetscCall(MatDiagonalScale(T, free, NULL));
      PetscCall(MatNorm(T, NORM_FROBENIUS, &norm));
      PetscCall(MatDuplicate(J_native, MAT_COPY_VALUES, &S));
      PetscCall(MatDiagonalScale(S, free, NULL));
      PetscCall(MatNorm(S, NORM_FROBENIUS, &norm_J));
      PetscCall(MatDestroy(&T));
      PetscCall(MatDestroy(&S));
      PetscCall(report("Jacobian, |J - J^T| / |J|", norm / norm_J, tolerance));
    }

    // matrix-free action versus the assembled matrix
    {
      PetscCall(MatMult(A_ceed, dX, Y1));
      PetscCall(MatMult(J_ceed, dX, Y2));
      PetscCall(VecCopy(Y1, F_ceed));
      PetscCall(vector_difference(F_ceed, Y2, free, work, &difference));
      PetscCall(report(picard ? "Picard matrix, |matrix-free - assembled|" : "Jacobian, |matrix-free - assembled|",
                       difference, tolerance));
      PetscCall(vector_difference(Y1, Y2, prescribed, work, &difference));
      PetscCall(report(picard ? "Picard matrix, matrix-free at prescribed nodes" :
                                "Jacobian, matrix-free at prescribed nodes",
                       difference, tolerance));
    }

    // consistency of the residual and its Jacobian: a centered finite difference of the
    // residual in a random direction
    if (picard == 0) {
      const PetscReal h = 1e-6;
      for (int ceed = 0; ceed < 2; ++ceed) {
        PetscCall(VecWAXPY(work, h, dX, X));
        PetscCall(ceed ? molho_ceed_function(NULL, work, Y1, app) : native_residual(app, work, Y1));
        PetscCall(VecWAXPY(work, -h, dX, X));
        PetscCall(ceed ? molho_ceed_function(NULL, work, Y2, app) : native_residual(app, work, Y2));
        PetscCall(VecAXPY(Y1, -1.0, Y2));
        PetscCall(VecScale(Y1, 1.0 / (2.0 * h)));
        PetscCall(MatMult(ceed ? J_ceed : J_native, dX, Y2));
        PetscCall(vector_difference(Y1, Y2, free, work, &difference));
        PetscCall(report(ceed ? "Jacobian vs finite differences (ceed)" : "Jacobian vs finite differences (native)",
                         difference, fd_tolerance));
      }
    }

    PetscCall(MatDestroy(&J_native));
    PetscCall(MatDestroy(&A_ceed));
    PetscCall(MatDestroy(&J_ceed));
  }
  app->use_picard = use_picard;

  PetscCall(VecDestroy(&X));
  PetscCall(VecDestroy(&work));
  PetscCall(VecDestroy(&dX));
  PetscCall(VecDestroy(&F_native));
  PetscCall(VecDestroy(&F_ceed));
  PetscCall(VecDestroy(&Y1));
  PetscCall(VecDestroy(&Y2));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Compare Jacobians on the grid of `level` (the finest one or a coarse level of geometric
 * multigrid): libCEED versus native, matrix-free versus assembled, and the diagonal blocks
 * computed by libCEED (used by smoothers of matrix-free levels) versus the ones of the
 * assembled matrix.
 */
PetscErrorCode verify_level(MolhoApp *level, PetscReal tolerance, PetscBool *success) {
  PetscFunctionBeginUser;

  PetscReal scale = 100.0 / seconds_per_year;
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-verify_scale", &scale, NULL));

  Vec X, dX, Y1, Y2, work;
  PetscCall(DMCreateGlobalVector(level->da, &X));
  PetscCall(VecDuplicate(X, &dX));
  PetscCall(VecDuplicate(X, &Y1));
  PetscCall(VecDuplicate(X, &Y2));
  PetscCall(VecDuplicate(X, &work));

  PetscRandom random;
  PetscCall(PetscRandomCreate(level->comm, &random));
  PetscCall(PetscRandomSetInterval(random, -1.0, 1.0));
  PetscCall(PetscRandomSetSeed(random, 2026 + level->level));
  PetscCall(PetscRandomSeed(random));
  PetscCall(VecSetRandom(X, random));
  PetscCall(VecShift(X, 1.5));
  PetscCall(VecScale(X, scale));
  PetscCall(VecSetRandom(dX, random));
  PetscCall(VecScale(dX, scale));
  PetscCall(PetscRandomDestroy(&random));

  auto report = [&](const char *what, PetscReal value) {
    bool ok = value <= tolerance; // false for NaN
    if (not ok) {
      *success = PETSC_FALSE;
    }
    char text[128];
    snprintf(text, sizeof(text), "level %d (%d x %d): %s", (int)level->level, (int)level->config.Mx,
             (int)level->config.My, what);
    return PetscPrintf(level->comm, "verify: %-50s %10.3e %s\n", text, (double)value, ok ? "ok" : "FAILED");
  };

  Mat J_native, J_ceed, A_ceed;
  PetscCall(molho_da_create_matrix(level->da, &J_native));
  PetscCall(native_matrix(level, X, J_native));
  PetscCall(molho_ceed_create_assembled(level, &J_ceed));
  PetscCall(molho_ceed_create_shell(level, &A_ceed));
  PetscCall(molho_ceed_jacobian(NULL, X, A_ceed, J_ceed, level));

  PetscReal difference;
  PetscCall(matrix_difference(J_native, J_ceed, level->mask, &difference));
  PetscCall(report("Jacobian, ceed - native", difference));
  PetscCall(matrix_difference(J_native, J_ceed, level->not_mask, &difference));
  PetscCall(report("at prescribed nodes", difference));

  PetscCall(MatMult(A_ceed, dX, Y1));
  PetscCall(MatMult(J_ceed, dX, Y2));
  PetscCall(VecCopy(Y1, work));
  PetscCall(VecAXPY(work, -1.0, Y2));
  {
    PetscReal norm, norm_2;
    PetscCall(VecNorm(work, NORM_2, &norm));
    PetscCall(VecNorm(Y2, NORM_2, &norm_2));
    PetscCall(report("matrix-free - assembled", norm_2 > 0.0 ? norm / norm_2 : norm));
  }

  // diagonal blocks
  {
    const PetscInt     bs = 4;
    Vec                blocks;
    const PetscScalar *b;
    PetscInt           start, end;
    PetscReal          local[2] = { 0.0, 0.0 }, global[2] = { 0.0, 0.0 }; // largest difference and value
    PetscCall(molho_ceed_diagonal_blocks(level, &blocks));
    PetscCall(VecGetArrayRead(blocks, &b));
    PetscCall(MatGetOwnershipRange(J_ceed, &start, &end));
    for (PetscInt first = start; first < end; first += bs) {
      const PetscInt rows[bs] = { first, first + 1, first + 2, first + 3 };
      PetscScalar    values[bs * bs];
      PetscCall(MatGetValues(J_ceed, bs, rows, bs, rows, values));
      for (PetscInt k = 0; k < bs * bs; ++k) {
        local[0] = PetscMax(local[0], PetscAbsScalar(values[k] - b[(first - start) * bs + k]));
        local[1] = PetscMax(local[1], PetscAbsScalar(values[k]));
      }
    }
    PetscCall(VecRestoreArrayRead(blocks, &b));
    PetscCallMPI(MPI_Allreduce(local, global, 2, MPIU_REAL, MPIU_MAX, level->comm));
    PetscCall(report("diagonal blocks, ceed - assembled", global[1] > 0.0 ? global[0] / global[1] : global[0]));
  }

  // The smoother (point-block Jacobi) of the matrix-free operator, with diagonal blocks
  // from libCEED's assembly or from applications of the operator, versus the one built
  // from the assembled matrix.
  {
    const bool probe_blocks = level->probe_blocks;
    PC         assembled;
    PetscCall(PCCreate(level->comm, &assembled));
    PetscCall(PCSetType(assembled, "pbjacobi_spmv"));
    PetscCall(PCSetOperators(assembled, J_ceed, J_ceed));
    PetscCall(PCSetUp(assembled));
    PetscCall(PCApply(assembled, dX, Y2));
    PetscCall(PCDestroy(&assembled));

    for (int probe = 0; probe < 2; ++probe) {
      PC        pc;
      PetscReal norm, norm_2;
      level->probe_blocks = (probe == 1);
      PetscCall(PCCreate(level->comm, &pc));
      PetscCall(PCSetType(pc, "pbjacobi_spmv"));
      PetscCall(PCSetOperators(pc, A_ceed, A_ceed));
      PetscCall(PCSetUp(pc));
      PetscCall(PCApply(pc, dX, Y1));
      PetscCall(PCDestroy(&pc));

      PetscCall(VecAXPY(Y1, -1.0, Y2));
      PetscCall(VecNorm(Y1, NORM_2, &norm));
      PetscCall(VecNorm(Y2, NORM_2, &norm_2));
      // inverses of blocks: errors grow with their condition numbers (a frozen bed)
      const PetscReal error = norm_2 > 0.0 ? norm / norm_2 : norm;
      PetscCall(report(probe ? "smoother, probed - assembled" : "smoother, ceed blocks - assembled",
                       error * tolerance / PetscMax(tolerance, 1e-8)));
    }
    level->probe_blocks = probe_blocks;
  }

  PetscCall(MatDestroy(&J_native));
  PetscCall(MatDestroy(&J_ceed));
  PetscCall(MatDestroy(&A_ceed));
  PetscCall(VecDestroy(&X));
  PetscCall(VecDestroy(&dX));
  PetscCall(VecDestroy(&Y1));
  PetscCall(VecDestroy(&Y2));
  PetscCall(VecDestroy(&work));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Run verify_level() on the finest grid and `n_levels - 1` grids created by coarsening. */
PetscErrorCode verify_levels(MolhoApp *app, PetscInt n_levels, PetscReal tolerance, PetscBool *success) {
  PetscFunctionBeginUser;
  DM da = app->da;
  PetscCall(PetscObjectReference((PetscObject)da));
  for (PetscInt k = 0; k < n_levels; ++k) {
    MolhoApp *level;
    PetscCall(molho_level(app, da, &level));
    PetscCall(verify_level(level, tolerance, success));

    if (k + 1 < n_levels) {
      DM coarse;
      PetscCall(DMCoarsen(da, MPI_COMM_NULL, &coarse));
      PetscCall(DMDestroy(&da));
      da = coarse;
    }
  }
  PetscCall(DMDestroy(&da));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Report the size of the solution and (if available) the error. */
PetscErrorCode report_solution(MolhoApp *app, Vec X, PetscReal max_error, PetscBool *success) {
  PetscFunctionBeginUser;

  const Config &c = app->config;
  const double  n = c.glen_n;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));

  const MolhoField **x;
  PetscCall(DMDAVecGetArrayRead(app->da, X, &x));

  // maximum speeds: depth-averaged, deformational, surface, basal; maximum errors of the
  // depth-averaged and of the deformational velocity; the same two for the exact solution
  enum { MEAN = 0, DEFORMATIONAL, SURFACE, BASE, ERROR_MEAN, ERROR_DEFORMATIONAL, EXACT_MEAN, EXACT_DEFORMATIONAL, N };
  PetscReal local[N] = {}, global[N];
  for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
    for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
      const MolhoField &q = x[j][i];

      local[MEAN]          = std::max(local[MEAN], std::hypot(q.u, q.v));
      local[DEFORMATIONAL] = std::max(local[DEFORMATIONAL], std::hypot(q.ud, q.vd));
      local[SURFACE]       = std::max(local[SURFACE], std::hypot(q.u + q.ud / (n + 1.0), q.v + q.vd / (n + 1.0)));
      local[BASE]          = std::max(local[BASE], std::hypot(q.u - q.ud, q.v - q.vd));

      if (app->problem->has_exact and app->problem->in_error_norm(c.x_min + i * c.dx, c.y_min + j * c.dy)) {
        double e[4];
        app->problem->exact(c.x_min + i * c.dx, c.y_min + j * c.dy, e);

        local[ERROR_MEAN] = std::max(local[ERROR_MEAN], std::max(std::fabs(q.u - e[0]), std::fabs(q.v - e[1])));
        local[ERROR_DEFORMATIONAL] =
            std::max(local[ERROR_DEFORMATIONAL], std::max(std::fabs(q.ud - e[2]), std::fabs(q.vd - e[3])));
        local[EXACT_MEAN]          = std::max(local[EXACT_MEAN], std::max(std::fabs(e[0]), std::fabs(e[1])));
        local[EXACT_DEFORMATIONAL] = std::max(local[EXACT_DEFORMATIONAL], std::max(std::fabs(e[2]), std::fabs(e[3])));
      }
    }
  }
  PetscCall(DMDAVecRestoreArrayRead(app->da, X, &x));

  PetscCallMPI(MPI_Allreduce(local, global, N, MPIU_REAL, MPIU_MAX, app->comm));

  PetscCall(PetscPrintf(app->comm,
                        "max speed (m/year): depth-averaged %1.10e, deformational %1.10e, surface %1.10e, base %1.10e\n",
                        (double)(global[MEAN] * seconds_per_year), (double)(global[DEFORMATIONAL] * seconds_per_year),
                        (double)(global[SURFACE] * seconds_per_year), (double)(global[BASE] * seconds_per_year)));
  if (app->problem->has_exact) {
    PetscReal relative[2] = { global[ERROR_MEAN] / global[EXACT_MEAN],
                              app->ssa ? 0.0 : global[ERROR_DEFORMATIONAL] / global[EXACT_DEFORMATIONAL] };
    PetscCall(PetscPrintf(app->comm, "compared to %s\n", app->problem->exact_description.c_str()));
    PetscCall(PetscPrintf(app->comm, "errors (max norm): depth-averaged: %1.16e m/s, deformational: %1.16e m/s\n",
                          (double)global[ERROR_MEAN], (double)global[ERROR_DEFORMATIONAL]));
    PetscCall(PetscPrintf(app->comm, "relative errors: depth-averaged: %1.3e, deformational: %1.3e\n",
                          (double)relative[0], (double)relative[1]));
    if (max_error > 0.0) {
      bool ok = relative[0] <= max_error and relative[1] <= max_error; // false for NaN
      PetscCall(PetscPrintf(app->comm, "relative errors do not exceed %1.3e: %s\n", (double)max_error,
                            ok ? "ok" : "FAILED"));
      if (not ok) {
        *success = PETSC_FALSE;
      }
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Save the solution to a file using the "natural" ordering: an array with the shape
 *  (My, Mx, 4).
 */
PetscErrorCode save_solution(MolhoApp *app, Vec X, const char *filename) {
  PetscFunctionBeginUser;
  Vec         natural;
  PetscViewer viewer;
  PetscCall(DMDACreateNaturalVector(app->da, &natural));
  PetscCall(DMDAGlobalToNaturalBegin(app->da, X, INSERT_VALUES, natural));
  PetscCall(DMDAGlobalToNaturalEnd(app->da, X, INSERT_VALUES, natural));
  PetscCall(PetscViewerBinaryOpen(app->comm, filename, FILE_MODE_WRITE, &viewer));
  PetscCall(VecView(natural, viewer));
  PetscCall(PetscViewerDestroy(&viewer));
  PetscCall(VecDestroy(&natural));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode run(PetscBool *success) {
  PetscFunctionBeginUser;

  const char *prefix = "molho_";

  MolhoApp app;
  app.comm = PETSC_COMM_WORLD;

  char problem_name[256] = "ismip_hom_a", assembly[64] = "native", resource[PETSC_MAX_PATH_LEN] = "/cpu/self",
       output[PETSC_MAX_PATH_LEN] = "";
  PetscBool matrix_free = PETSC_FALSE, picard = PETSC_FALSE, ssa = PETSC_FALSE, verify = PETSC_FALSE,
            verify_only = PETSC_FALSE, save = PETSC_FALSE, mg_matrix_free = PETSC_FALSE, probe_blocks = PETSC_TRUE;
  PetscReal verify_tolerance = 1e-10, max_error = 0.0, H_reg = 0.0, spring_strain_rate = 1e-3, rock_clip = 20.0;
  PetscReal sea_level = 0.0, flotation_p = 1.0, water_drag = 0.0;
  PetscBool sea_level_set = PETSC_FALSE;
  PetscInt  n_verify_levels = 1, n_solves = 1;
  char      coarse_inputs[64] = "average";

  PetscCall(register_pbjacobi_spmv());

  PetscCall(config_from_options(app.config));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-problem", problem_name, sizeof(problem_name), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-assembly", assembly, sizeof(assembly), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-ceed", resource, sizeof(resource), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-o", output, sizeof(output), &save));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-jacobian_mf", &matrix_free, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-mg_matrix_free", &mg_matrix_free, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-mg_probe_blocks", &probe_blocks, NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-coarse_inputs", coarse_inputs, sizeof(coarse_inputs), NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-verify_levels", &n_verify_levels, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-solves", &n_solves, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-picard", &picard, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-ssa", &ssa, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-verify", &verify, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-verify_only", &verify_only, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-verify_tolerance", &verify_tolerance, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-max_error", &max_error, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-H_reg", &H_reg, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-H_reg_strain_rate", &spring_strain_rate, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-rock_clip", &rock_clip, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-sea_level", &sea_level, &sea_level_set));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-flotation_p", &flotation_p, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-water_drag", &water_drag, NULL));

  if (verify_only) {
    verify = PETSC_TRUE;
  }

  bool use_ceed = (strcmp(assembly, "ceed") == 0);
  PetscCheck(use_ceed or strcmp(assembly, "native") == 0, app.comm, PETSC_ERR_ARG_WRONG,
             "invalid -assembly %s (expected native or ceed)", assembly);

  PetscCheck(strcmp(coarse_inputs, "average") == 0 or strcmp(coarse_inputs, "injection") == 0, app.comm,
             PETSC_ERR_ARG_WRONG, "invalid -coarse_inputs %s (expected average or injection)", coarse_inputs);
  PetscCheck(use_ceed or not mg_matrix_free, app.comm, PETSC_ERR_ARG_WRONG, "-mg_matrix_free needs -assembly ceed");

  PetscCheck(H_reg >= 0.0, app.comm, PETSC_ERR_ARG_OUTOFRANGE, "-H_reg cannot be negative");
  // the "spring" uses the viscosity at this strain rate
  PetscCheck(H_reg == 0.0 or spring_strain_rate > 0.0 or app.config.viscosity_eps > 0.0, app.comm,
             PETSC_ERR_ARG_WRONG, "-H_reg needs a positive -H_reg_strain_rate or a positive -viscosity_eps");

  PetscCheck(water_drag >= 0.0 and flotation_p >= 0.0, app.comm, PETSC_ERR_ARG_OUTOFRANGE,
             "-water_drag and -flotation_p cannot be negative");

  app.physics            = molho_physics(app.config, H_reg, spring_strain_rate / seconds_per_year);
  app.physics.water_drag = water_drag * seconds_per_year; // Pa s / m
  app.sea_level          = sea_level;
  app.flotation_p        = flotation_p;
  app.rock_clip      = rock_clip;
  app.use_picard     = (picard == PETSC_TRUE);
  app.ssa            = (ssa == PETSC_TRUE);
  app.ceed_assembly  = use_ceed;
  app.mg_matrix_free = (mg_matrix_free == PETSC_TRUE);
  app.inject_inputs  = (strcmp(coarse_inputs, "injection") == 0);
  app.probe_blocks   = (probe_blocks == PETSC_TRUE);
  try {
    app.problem = molho_create_problem(problem_name, app.config, app.physics, app.ssa);
  } catch (std::exception &e) {
    SETERRQ(app.comm, PETSC_ERR_ARG_WRONG, "%s", e.what());
  }

  app.marine = (sea_level_set == PETSC_TRUE or app.problem->marine);

  PetscCall(PetscPrintf(app.comm, "MOLHO mini-app: %s, %s assembly%s\n", app.problem->name().c_str(), assembly,
                        app.ssa ? ", SSA (no deformational velocity)" : ""));

  PetscCall(molho_setup_grid(&app, prefix));
  PetscCall(molho_init_parameters(&app));

  *success = PETSC_TRUE;

  if (use_ceed or verify) {
    PetscCall(molho_ceed_setup(&app, resource));
    PetscCall(molho_ceed_report(&app));
  }

  if (verify) {
    PetscCall(verify_operators(&app, verify_tolerance, success));
    PetscCall(verify_levels(&app, n_verify_levels, verify_tolerance, success));
  }

  if (not verify_only) {
    Vec  X;
    SNES snes;
    Mat  A = NULL, J = NULL;

    PetscCall(DMCreateGlobalVector(app.da, &X));
    PetscCall(VecSet(X, 0.0));

    PetscCall(SNESCreate(app.comm, &snes));
    PetscCall(SNESSetOptionsPrefix(snes, prefix));
    PetscCall(SNESSetDM(snes, app.da));

    if (use_ceed) {
      PetscCall(molho_ceed_create_matrices(&app, matrix_free, &A, &J));
      PetscCall(SNESSetFunction(snes, NULL, molho_ceed_function, &app));
      PetscCall(SNESSetJacobian(snes, A, J, molho_ceed_jacobian, &app));
    } else {
      PetscCall(DMDASNESSetFunctionLocal(app.da, INSERT_VALUES, (DMDASNESFunctionFn *)molho_native_function, &app));
      PetscCall(DMDASNESSetJacobianLocal(app.da, (DMDASNESJacobianFn *)molho_native_jacobian, &app));
    }

    // Defaults: algebraic multigrid. There is no vertical direction to coarsen in, so
    // the whole problem looks like the coarsest level of the Blatter solver's multigrid.
    //
    // Smoothers use point-block Jacobi (4x4 blocks) instead of Jacobi: basal resistance
    // couples the two velocities at a node through beta * (U - U_d), and with a strong bed
    // this coupling dominates the matrix. (ISMIP-HOM A: 72 instead of 5732 KSP iterations.)
    //
    // This is "pbjacobi_spmv" (pbjacobi.cc) and not PETSc's "pbjacobi": the latter fails
    // with GPU matrices on more than one rank (PETSc 3.26.2).
    //
    // Geometric multigrid (-molho_pc_type mg) uses Galerkin coarse operators by default.
    // These operators would lose their block size with GPU matrices on one rank (PETSc
    // 3.26.2), which would turn point-block Jacobi into Jacobi on coarse levels: see
    // molho_create_interpolation() in grid.cc. With -molho_pc_mg_galerkin none Jacobians
    // are computed on coarse grids instead (levels.cc); -mg_matrix_free needs this.
    {
      KSP ksp;
      PC  pc;
      PetscCall(SNESGetKSP(snes, &ksp));
      PetscCall(KSPGetPC(ksp, &pc));
      PetscCall(PCSetType(pc, PCGAMG));

      char      pc_type[64] = "";
      PetscBool set         = PETSC_FALSE;
      PetscCall(PetscOptionsGetString(NULL, prefix, "-pc_type", pc_type, sizeof(pc_type), NULL));
      PetscCall(PetscOptionsHasName(NULL, prefix, "-pc_mg_galerkin", &set));
      if (strcmp(pc_type, "mg") == 0 and not set) {
        PetscCall(PetscOptionsSetValue(NULL, "-molho_pc_mg_galerkin", app.mg_matrix_free ? "none" : "both"));
      }
      if (app.mg_matrix_free) {
        char      galerkin[64] = "none";
        PetscInt  levels       = 1;
        PetscCall(PetscOptionsGetString(NULL, prefix, "-pc_mg_galerkin", galerkin, sizeof(galerkin), NULL));
        PetscCall(PetscOptionsGetInt(NULL, prefix, "-pc_mg_levels", &levels, NULL));
        PetscCheck(strcmp(pc_type, "mg") == 0 and levels > 1 and strcmp(galerkin, "none") == 0, app.comm,
                   PETSC_ERR_ARG_WRONG,
                   "-mg_matrix_free needs -molho_pc_type mg with at least 2 levels (-molho_pc_mg_levels) and "
                   "-molho_pc_mg_galerkin none");
      }
      PetscCall(PetscOptionsHasName(NULL, prefix, "-mg_levels_pc_type", &set));
      if (not set) {
        PetscCall(PetscOptionsSetValue(NULL, "-molho_mg_levels_pc_type", "pbjacobi_spmv"));
      }
    }
    PetscCall(SNESSetFromOptions(snes));

    // The first solve includes one-time costs: sparsity patterns, multigrid levels,
    // compilation of GPU kernels. Later solves (-solves) repeat it from the same initial
    // guess with everything in place, each in its own stage of -log_view.
    for (PetscInt k = 0; k < PetscMax(n_solves, 1); ++k) {
      PetscLogStage stage = 0;
      if (k > 0) {
        char name[32];
        PetscCall(PetscSNPrintf(name, sizeof(name), "solve %d", (int)(k + 1)));
        PetscCall(PetscLogStageRegister(name, &stage));
        PetscCall(PetscLogStagePush(stage));
        PetscCall(VecSet(X, 0.0));
      }

      const double start = MPI_Wtime();
      PetscCall(SNESSolve(snes, NULL, X));
      const double elapsed = MPI_Wtime() - start;

      if (k > 0) {
        PetscCall(PetscLogStagePop());
      }

      SNESConvergedReason reason;
      PetscInt            snes_it, ksp_it;
      PetscCall(SNESGetConvergedReason(snes, &reason));
      PetscCall(SNESGetIterationNumber(snes, &snes_it));
      PetscCall(SNESGetLinearSolveIterations(snes, &ksp_it));

      PetscCall(PetscPrintf(app.comm, "MOLHO solver: %s. SNES: %d, KSP: %d\n", SNESConvergedReasons[reason],
                            (int)snes_it, (int)ksp_it));
      if (n_solves > 1) {
        PetscCall(PetscPrintf(app.comm, "solve %d: %.3f s\n", (int)(k + 1), elapsed));
      }
      if (reason <= 0) {
        *success = PETSC_FALSE;
      }
    }

    PetscCall(report_solution(&app, X, max_error, success));

    if (save) {
      PetscCall(save_solution(&app, X, output));
    }

    PetscCall(SNESDestroy(&snes));
    PetscCall(MatDestroy(&A));
    PetscCall(MatDestroy(&J));
    PetscCall(VecDestroy(&X));
  }

  PetscCall(molho_destroy_levels(&app));
  PetscCall(molho_ceed_destroy(&app));
  PetscCall(molho_destroy_grid(&app));
  PetscFunctionReturn(PETSC_SUCCESS);
}

} // end of the anonymous namespace

int main(int argc, char **argv) {
  PetscBool success = PETSC_FALSE;

  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCall(run(&success));
  PetscCall(PetscFinalize());

  return success ? 0 : 1;
}
