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
    "Standalone Blatter-Pattyn stress balance solver (PISM's Blatter solver without PISM).\n\n"
    "Runs ISMIP-HOM experiments A-D and PISM's Blatter verification tests using either the\n"
    "element loops lifted from PISM (-assembly native) or libCEED operators (-assembly ceed).\n\n"
    "Options:\n"
    "  -problem <name>     ismip_hom_{a,b,c,d}, xy, xz, cfbc, halfar, vanderveen, marine\n"
    "  -assembly <type>    native (default) or ceed\n"
    "  -ceed <resource>    libCEED resource, e.g. /cpu/self or /gpu/cuda (default: /cpu/self)\n"
    "  -jacobian_mf        (ceed) apply the Jacobian matrix-free; the assembled matrix is used\n"
    "                      to build the preconditioner\n"
    "  -coo_sync_host <b>  (ceed) copy Jacobian values from the GPU to the host after\n"
    "                      assembly (default: true for sequential GPU matrices)\n"
    "  -coo_sync_host_once <b>  (ceed) ... after the first assembly only (default: true)\n"
    "  -picard             use the Picard linearization instead of Newton's method\n"
    "  -verify             compare native and libCEED residuals and Jacobians at a random state\n"
    "  -verify_only        stop after -verify (no solve)\n"
    "  -benchmark <N>      time N residual and N Jacobian evaluations instead of solving\n"
    "  -time_steps <N>     emulate N time steps: repeat the setup (libCEED objects, matrices,\n"
    "                      solver) and the solve N times and report where the time goes\n"
    "  -keep_matrix        with -time_steps: keep the Jacobian matrix if its sparsity pattern\n"
    "                      (lists of elements and faces, prescribed nodes) did not change\n"
    "  -fixed_matrix       create the Jacobian matrix once, with the sparsity pattern of the\n"
    "                      whole grid (ice-free elements included)\n"
    "  -keep_solver        with -time_steps: keep the solver (SNES, KSP, PC), as PISM does\n"
    "  -verify_coarse      with -assembly ceed and -bp_pc_mg_galerkin none: compare Jacobians\n"
    "                      assembled on coarse multigrid levels to native ones\n"
    "  -fix_level_block_sizes <b>  set block sizes of coarse-level operators of PCMG (default:\n"
    "                      true; works around a PETSc issue with GPU matrices)\n"
    "  -o <file>           save the solution (PETSc binary Vec, natural ordering)\n"
    "  -bp_...             solver options (the same prefix as in PISM)\n"
    "See config_from_options() in grid.cc for grid and physical parameters.\n\n";

#include <cmath>
#include <cstring>
#include <stdexcept>

#include <petscviewer.h>

#include "blatter.hh"

/*! Evaluate the native residual outside of SNES. */
static PetscErrorCode native_residual(BlatterApp *app, Vec X, Vec F) {
  PetscFunctionBeginUser;
  DMDALocalInfo info;
  Vec           X_local;

  PetscCall(DMDAGetLocalInfo(app->da, &info));
  PetscCall(DMGetLocalVector(app->da, &X_local));
  PetscCall(DMGlobalToLocal(app->da, X, INSERT_VALUES, X_local));

  const Vector2d ***x;
  Vector2d       ***f;
  PetscCall(DMDAVecGetArrayRead(app->da, X_local, &x));
  PetscCall(DMDAVecGetArray(app->da, F, &f));
  PetscCall(native_function(&info, x, f, app));
  PetscCall(DMDAVecRestoreArray(app->da, F, &f));
  PetscCall(DMDAVecRestoreArrayRead(app->da, X_local, &x));
  PetscCall(DMRestoreLocalVector(app->da, &X_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Assemble the native Jacobian outside of SNES. */
static PetscErrorCode native_matrix(BlatterApp *app, Vec X, Mat J) {
  PetscFunctionBeginUser;
  DMDALocalInfo info;
  Vec           X_local;

  PetscCall(DMDAGetLocalInfo(app->da, &info));
  PetscCall(DMGetLocalVector(app->da, &X_local));
  PetscCall(DMGlobalToLocal(app->da, X, INSERT_VALUES, X_local));

  const Vector2d ***x;
  PetscCall(DMDAVecGetArrayRead(app->da, X_local, &x));
  PetscCall(native_jacobian(&info, x, J, J, app));
  PetscCall(DMDAVecRestoreArrayRead(app->da, X_local, &x));
  PetscCall(DMRestoreLocalVector(app->da, &X_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Relative difference of two matrices in the Frobenius norm, using rows selected by
 *  `rows` (a vector of zeros and ones).
 *
 * Rows corresponding to prescribed degrees of freedom contain ones on the diagonal; they
 * are excluded so that they cannot hide differences in "interesting" rows, which are
 * many orders of magnitude smaller because of the scaling of the equations.
 */
static PetscErrorCode matrix_difference(Mat A, Mat B, Vec rows, PetscReal *result) {
  PetscFunctionBeginUser;
  Mat       D, A_rows;
  PetscReal norm_A, norm_D;
  PetscCall(MatDuplicate(A, MAT_COPY_VALUES, &D));
  PetscCall(MatSetOption(D, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_FALSE));
  PetscCall(MatAXPY(D, -1.0, B, DIFFERENT_NONZERO_PATTERN));
  PetscCall(MatDiagonalScale(D, rows, NULL));
  PetscCall(MatNorm(D, NORM_FROBENIUS, &norm_D));
  PetscCall(MatDuplicate(A, MAT_COPY_VALUES, &A_rows));
  PetscCall(MatDiagonalScale(A_rows, rows, NULL));
  PetscCall(MatNorm(A_rows, NORM_FROBENIUS, &norm_A));
  PetscCall(MatDestroy(&D));
  PetscCall(MatDestroy(&A_rows));
  *result = norm_A > 0.0 ? norm_D / norm_A : norm_D;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Relative difference of two vectors using entries selected by `rows`. Modifies `a`. */
static PetscErrorCode vector_difference(Vec a, Vec b, Vec rows, Vec work, PetscReal *result) {
  PetscFunctionBeginUser;
  PetscReal norm, difference;
  PetscCall(VecPointwiseMult(work, b, rows));
  PetscCall(VecNorm(work, NORM_2, &norm));
  PetscCall(VecAXPY(a, -1.0, b));
  PetscCall(VecPointwiseMult(a, a, rows));
  PetscCall(VecNorm(a, NORM_2, &difference));
  *result = norm > 0.0 ? difference / norm : difference;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Compare the libCEED port to the native code at the operator level: residuals and
 * Jacobians (Newton and Picard; assembled and matrix-free) evaluated at the same state.
 */
/*! Discard and rebuild the preconditioner used on the coarsest level of PCMG `pc`. */
static PetscErrorCode rebuild_coarse_solver(PC pc) {
  PetscFunctionBeginUser;
  KSP coarse;
  PC  coarse_pc;
  Mat A, P;
  PetscCall(PCMGGetCoarseSolve(pc, &coarse));
  PetscCall(KSPGetPC(coarse, &coarse_pc));
  // PCReset() releases operators: keep them
  PetscCall(KSPGetOperators(coarse, &A, &P));
  PetscCall(PetscObjectReference((PetscObject)A));
  PetscCall(PetscObjectReference((PetscObject)P));
  PetscCall(PCReset(coarse_pc));
  PetscCall(KSPSetOperators(coarse, A, P));
  PetscCall(MatDestroy(&A));
  PetscCall(MatDestroy(&P));
  PetscCall(KSPSetUp(coarse));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Make sure that coarse-level operators of the multigrid preconditioner have the block
 * size of the fine-level one (2: u and v).
 *
 * PCMG computes Galerkin coarse operators as products P^T A P. With PETSc 3.26.2 and
 * `seqaijcusparse` matrices the interpolation P (converted from MAIJ) has block size 1,
 * and so do the products. Algebraic multigrid (GAMG) on the coarsest level then treats u
 * and v as unrelated unknowns and builds a much weaker preconditioner (4 to 12 times more
 * iterations in ISMIP-HOM C).
 *
 * This is a KSP "pre-solve" callback. It sets up the preconditioner, corrects block
 * sizes and, if the coarsest operator was changed, rebuilds its preconditioner. Coarse
 * operators are re-used by PCMG, so this happens once.
 */
static PetscErrorCode fix_level_block_sizes(KSP ksp, Vec /*b*/, Vec /*x*/, void * /*ctx*/) {
  PetscFunctionBeginUser;

  PC        pc;
  PetscBool is_mg = PETSC_FALSE;
  PetscCall(KSPGetPC(ksp, &pc));
  PetscCall(PetscObjectTypeCompare((PetscObject)pc, PCMG, &is_mg));
  if (not is_mg) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  // creates coarse-level operators
  PetscCall(KSPSetUp(ksp));

  Mat      A, P;
  PetscInt bs = 1, levels = 0;
  PetscCall(KSPGetOperators(ksp, &A, &P));
  PetscCall(MatGetBlockSize(P, &bs));
  PetscCall(PCMGGetLevels(pc, &levels));

  PetscBool fix = PETSC_TRUE;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-fix_level_block_sizes", &fix, NULL));
  if (not fix) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  bool coarsest_changed = false;
  for (PetscInt l = 0; l < levels - 1; ++l) {
    KSP      smoother;
    Mat      Al, Pl;
    PetscInt level_bs = 1;
    PetscCall(PCMGGetSmoother(pc, l, &smoother));
    PetscCall(KSPGetOperators(smoother, &Al, &Pl));
    PetscCall(MatGetBlockSize(Pl, &level_bs));
    if (level_bs != bs) {
      PetscCall(MatSetBlockSize(Pl, bs));
      if (Al != Pl) {
        PetscCall(MatSetBlockSize(Al, bs));
      }
      if (l == 0) {
        coarsest_changed = true;
      }
    }
  }

  if (coarsest_changed) {
    PetscCall(rebuild_coarse_solver(pc));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Time `N` evaluations of the residual and of the Jacobian (the path selected by
 * -assembly) at a random perturbation of a uniform flow.
 *
 * The first evaluation of each is timed separately: on GPUs it includes just-in-time
 * compilation of QFunctions. GPU kernels run asynchronously, so each timed section ends
 * with an operation that needs its results on the host (a norm).
 */
static PetscErrorCode benchmark_operators(BlatterApp *app, SNES snes, PetscInt N) {
  PetscFunctionBeginUser;

  Mat A, J;
  PetscCall(SNESSetUp(snes));
  PetscCall(SNESGetJacobian(snes, &A, &J, NULL, NULL));

  Vec X, F;
  PetscCall(DMCreateGlobalVector(app->da, &X));
  PetscCall(VecDuplicate(X, &F));
  {
    PetscRandom random;
    PetscCall(PetscRandomCreate(app->comm, &random));
    PetscCall(PetscRandomSetInterval(random, -1.0, 1.0));
    PetscCall(PetscRandomSetSeed(random, 2026));
    PetscCall(PetscRandomSeed(random));
    PetscCall(VecSetRandom(X, random));
    PetscCall(VecShift(X, 1.5));
    PetscCall(VecScale(X, 100.0 / seconds_per_year));
    PetscCall(PetscRandomDestroy(&random));
  }

  PetscReal      norm;
  PetscLogDouble t[5];

  PetscCall(PetscTime(&t[0]));
  PetscCall(SNESComputeFunction(snes, X, F));
  PetscCall(VecNorm(F, NORM_2, &norm));
  PetscCall(PetscTime(&t[1]));
  PetscCall(SNESComputeJacobian(snes, X, A, J));
  PetscCall(MatMult(J, X, F));
  PetscCall(VecNorm(F, NORM_2, &norm));
  PetscCall(PetscTime(&t[2]));

  for (PetscInt k = 0; k < N; ++k) {
    PetscCall(SNESComputeFunction(snes, X, F));
  }
  PetscCall(VecNorm(F, NORM_2, &norm));
  PetscCall(PetscTime(&t[3]));

  for (PetscInt k = 0; k < N; ++k) {
    PetscCall(SNESComputeJacobian(snes, X, A, J));
  }
  PetscCall(MatMult(J, X, F));
  PetscCall(VecNorm(F, NORM_2, &norm));
  PetscCall(PetscTime(&t[4]));

  PetscCall(PetscPrintf(app->comm, "benchmark: residual: first call %8.3f s, then %10.3f ms per call (%d calls)\n",
                        (double)(t[1] - t[0]), (double)(1e3 * (t[3] - t[2]) / N), (int)N));
  PetscCall(PetscPrintf(app->comm, "benchmark: Jacobian: first call %8.3f s, then %10.3f ms per call (%d calls)\n",
                        (double)(t[2] - t[1]), (double)(1e3 * (t[4] - t[3]) / N), (int)N));

  PetscCall(VecDestroy(&X));
  PetscCall(VecDestroy(&F));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode verify_operators(BlatterApp *app, PetscReal tolerance, PetscBool *success) {
  PetscFunctionBeginUser;

  // A state to linearize at: a random perturbation of a uniform flow. The scale is
  // adjustable since "typical" velocities differ by orders of magnitude between tests.
  PetscReal scale = 100.0 / seconds_per_year;
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-verify_scale", &scale, NULL));

  // Free and prescribed degrees of freedom are compared separately: equations at free
  // nodes are scaled (see Config::physics()) and so are many orders of magnitude smaller
  // than the trivial equations at prescribed nodes.
  Vec free, prescribed;
  PetscCall(ceed_get_masks(app, &free, &prescribed));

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
    PetscCall(ceed_function(NULL, X, F_ceed, app));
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

    PetscCall(ceed_create_matrices(app, PETSC_TRUE, &A_ceed, &J_ceed));
    PetscCall(ceed_jacobian(NULL, X, A_ceed, J_ceed, app));

    PetscReal difference;
    PetscCall(matrix_difference(J_native, J_ceed, free, &difference));
    PetscCall(report(picard ? "Picard matrix, |ceed - native| / |native|" :
                              "Jacobian, |ceed - native| / |native|",
                     difference, tolerance));
    PetscCall(matrix_difference(J_native, J_ceed, prescribed, &difference));
    PetscCall(report(picard ? "Picard matrix at prescribed nodes" : "Jacobian at prescribed nodes", difference,
                     tolerance));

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

    // Consistency of the residual and its Jacobian: compare the action of the Jacobian
    // to a centered finite difference of the residual in a random direction.
    //
    // (PETSc's -snes_test_jacobian is not useful here: its perturbations are too big
    // for velocities in m/s.)
    if (picard == 0) {
      const PetscReal h = 1e-6;
      for (int ceed = 0; ceed < 2; ++ceed) {
        PetscCall(VecWAXPY(work, h, dX, X));
        PetscCall(ceed ? ceed_function(NULL, work, Y1, app) : native_residual(app, work, Y1));
        PetscCall(VecWAXPY(work, -h, dX, X));
        PetscCall(ceed ? ceed_function(NULL, work, Y2, app) : native_residual(app, work, Y2));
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

/*! Report the size of the solution and (if available) the error. */
static PetscErrorCode report_solution(BlatterApp *app, Vec X) {
  PetscFunctionBeginUser;

  const Config &c = app->config;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));
  info = grid_transpose(info);

  Parameters     **P;
  const Vector2d ***x;
  PetscCall(DMDAVecGetArrayRead(app->da2, app->P_local, &P));
  PetscCall(DMDAVecGetArrayRead(app->da, X, &x));

  // max |u|, max |v|, max |u - u_exact|, max |v - v_exact|
  PetscReal local[4] = { 0.0, 0.0, 0.0, 0.0 }, global[4];
  for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
    for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
      for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
        Vector2d u = x[j][i][k]; // STORAGE_ORDER

        local[0] = std::max(local[0], std::fabs(u.u));
        local[1] = std::max(local[1], std::fabs(u.v));

        if (app->problem->has_exact) {
          double xx = c.x_min + i * c.dx, yy = c.y_min + j * c.dy,
                 zz = grid_z(P[j][i].bed, P[j][i].thickness, info.mz, k);
          Vector2d exact = app->problem->exact(xx, yy, zz);

          local[2] = std::max(local[2], std::fabs(u.u - exact.u));
          local[3] = std::max(local[3], std::fabs(u.v - exact.v));
        }
      }
    }
  }
  PetscCall(DMDAVecRestoreArrayRead(app->da, X, &x));
  PetscCall(DMDAVecRestoreArrayRead(app->da2, app->P_local, &P));

  PetscCallMPI(MPI_Allreduce(local, global, 4, MPIU_REAL, MPIU_MAX, app->comm));

  PetscCall(PetscPrintf(app->comm, "max |u| = %1.16e m/s, max |v| = %1.16e m/s\n", (double)global[0],
                        (double)global[1]));
  if (app->problem->has_exact) {
    PetscCall(PetscPrintf(app->comm, "errors (max norm): u: %1.16e m/s, v: %1.16e m/s\n", (double)global[2],
                          (double)global[3]));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Save the solution to a file using the "natural" ordering.
 *
 * The result can be read as an array with the shape (My, Mx, Mz, 2).
 */
static PetscErrorCode save_solution(BlatterApp *app, Vec X, const char *filename) {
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

static PetscErrorCode run(PetscBool *success) {
  PetscFunctionBeginUser;

  const char *prefix = "bp_";

  BlatterApp app;
  app.comm = PETSC_COMM_WORLD;

  char problem_name[256] = "ismip_hom_a", assembly[64] = "native", resource[PETSC_MAX_PATH_LEN] = "/cpu/self",
       output[PETSC_MAX_PATH_LEN] = "";
  PetscBool matrix_free = PETSC_FALSE, picard = PETSC_FALSE, verify = PETSC_FALSE, verify_only = PETSC_FALSE,
            save = PETSC_FALSE;
  PetscReal verify_tolerance = 1e-10;
  PetscInt  benchmark        = 0, time_steps = 1;

  PetscCall(config_from_options(app.config));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-problem", problem_name, sizeof(problem_name), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-assembly", assembly, sizeof(assembly), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-ceed", resource, sizeof(resource), NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-o", output, sizeof(output), &save));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-jacobian_mf", &matrix_free, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-picard", &picard, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-verify", &verify, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-verify_only", &verify_only, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-verify_tolerance", &verify_tolerance, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-benchmark", &benchmark, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-time_steps", &time_steps, NULL));
  PetscBool keep_solver = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-keep_solver", &keep_solver, NULL));

  if (verify_only) {
    verify = PETSC_TRUE;
  }

  bool use_ceed = (strcmp(assembly, "ceed") == 0);
  PetscCheck(use_ceed or strcmp(assembly, "native") == 0, app.comm, PETSC_ERR_ARG_WRONG,
             "invalid -assembly %s (expected native or ceed)", assembly);

  try {
    app.problem = create_problem(problem_name, app.config);
  } catch (std::exception &e) {
    SETERRQ(app.comm, PETSC_ERR_ARG_WRONG, "%s", e.what());
  }
  app.physics    = app.config.physics();
  app.use_picard = (picard == PETSC_TRUE);

  PetscCall(PetscPrintf(app.comm, "Blatter mini-app: %s, %s assembly\n", app.problem->name().c_str(), assembly));

  PetscCall(blatter_setup_grid(&app, prefix));
  PetscCall(blatter_init_parameters(&app));
  PetscCall(blatter_init_hardness(&app));

  // shows up in the output of -log_view: this is what PISM would do every time step
  PetscLogEvent setup_event;
  PetscCall(PetscLogEventRegister("BlatterCeedSetup", DM_CLASSID, &setup_event));

  *success = PETSC_TRUE;

  // With -time_steps N everything a port inside PISM would have to redo when the geometry
  // changes is done N times: libCEED restrictions, quadrature data, operators and the
  // load vector, the sparsity pattern, the matrix, the solver. The geometry does not
  // change and each solve starts from zero velocity, so all the steps do the same work;
  // the first one also pays one-time costs (initialization of a GPU, compilation of
  // kernels if the backend caches them).
  // -keep_solver: these survive a time step
  Vec  X    = NULL;
  SNES snes = NULL;
  Mat  A = NULL, J = NULL;

  for (PetscInt step = 0; step < time_steps; ++step) {
  // wall clock time: start, after the libCEED setup, after creating matrices and the
  // solver, after the first residual, after the first Jacobian, after the solve;
  // `t_matrix`: creating the matrix, including MatSetPreallocationCOO()
  PetscLogDouble t[6] = { 0, 0, 0, 0, 0, 0 }, t_matrix = 0, t_again[2] = { 0, 0 }, t_solve = 0;
  PetscCall(PetscTime(&t[0]));

  if (use_ceed or verify) {
    PetscCall(PetscLogEventBegin(setup_event, 0, 0, 0, 0));
    PetscCall(ceed_setup(&app, resource));
    PetscCall(PetscLogEventEnd(setup_event, 0, 0, 0, 0));
    if (step == 0) {
      PetscCall(ceed_report(&app));
    }
  }
  PetscCall(PetscTime(&t[1]));

  if (verify and step == 0) {
    PetscCall(verify_operators(&app, verify_tolerance, success));
    PetscCall(PetscTime(&t[1]));
  }

  if (not verify_only) {
    if (X == NULL) {
      PetscCall(DMCreateGlobalVector(app.da, &X));
    }
    PetscCall(VecSet(X, 0.0));

    Mat A_new = NULL, J_new = NULL;
    if (use_ceed) {
      PetscLogDouble t0, t1;
      PetscCall(PetscTime(&t0));
      PetscCall(ceed_create_matrices(&app, matrix_free, &A_new, &J_new));
      PetscCall(PetscTime(&t1));
      t_matrix = t1 - t0;
    }

    // -keep_solver: the solver of the previous step is kept if its matrix was kept, too.
    // Its preconditioner is set up already.
    //
    // A solver cannot be kept if the matrix is a different object: PCMG keeps using
    // the matrix it has on its finest level (for smoothing and for Galerkin coarse
    // operators) if it is not the one given to the solver. Nothing fails: the
    // preconditioner is frozen and iteration counts go up.
    const bool solver_kept = snes != NULL and (not use_ceed or J_new == J);

    if (snes != NULL and not solver_kept) {
      PetscCall(SNESDestroy(&snes));
      PetscCall(MatDestroy(&A));
      PetscCall(MatDestroy(&J));
    }

    if (solver_kept) {
      // a matrix-free operator refers to `app`, so the one we have remains valid
      PetscCall(MatDestroy(&A_new));
      PetscCall(MatDestroy(&J_new));
    } else {
      PetscCall(SNESCreate(app.comm, &snes));
      PetscCall(SNESSetOptionsPrefix(snes, prefix));
      PetscCall(SNESSetDM(snes, app.da));

      if (use_ceed) {
        A = A_new;
        J = J_new;
        PetscCall(SNESSetFunction(snes, NULL, ceed_function, &app));
        PetscCall(SNESSetJacobian(snes, A, J, ceed_jacobian, &app));

        // Coarse grid operators of the multigrid preconditioner are Galerkin products
        // unless told otherwise. With "-bp_pc_mg_galerkin none" PETSc calls
        // ceed_jacobian() for each coarse grid, as PISM does: see ceed_level().
        char      pc_type[64] = "";
        PetscBool set         = PETSC_FALSE;
        PetscCall(PetscOptionsGetString(NULL, prefix, "-pc_type", pc_type, sizeof(pc_type), NULL));
        PetscCall(PetscOptionsHasName(NULL, prefix, "-pc_mg_galerkin", &set));
        if (strcmp(pc_type, "mg") == 0 and not set) {
          PetscCall(PetscOptionsSetValue(NULL, "-bp_pc_mg_galerkin", "both"));
        }
      } else {
        PetscCall(DMDASNESSetFunctionLocal(app.da, INSERT_VALUES, (DMDASNESFunctionFn *)native_function, &app));
        PetscCall(DMDASNESSetJacobianLocal(app.da, (DMDASNESJacobianFn *)native_jacobian, &app));
      }

      KSP ksp;
      PetscCall(SNESSetFromOptions(snes));
      PetscCall(SNESGetKSP(snes, &ksp));
      PetscCall(KSPSetPreSolve(ksp, fix_level_block_sizes, NULL));
    }

    // A preconditioner that is set up already re-uses its Galerkin products
    // (MAT_REUSE_MATRIX), which do not need the copy of the Jacobian on the host: see
    // ceed_jacobian().
    if (use_ceed and solver_kept) {
      PetscCall(ceed_skip_host_sync(&app, J));
    }

    PetscCall(PetscTime(&t[2]));
    t[3] = t[2];
    t[4] = t[2];

    if (benchmark > 0) {
      PetscCall(benchmark_operators(&app, snes, benchmark));
    } else {
      if (time_steps > 1) {
        // The first evaluations of the residual and of the Jacobian after a setup, timed
        // separately: this is where a backend compiles kernels of new operators. Each
        // timed section ends with an operation that needs its results on the host.
        Vec       F;
        Mat       A_snes, J_snes;
        PetscReal norm;
        PetscCall(VecDuplicate(X, &F));
        PetscCall(SNESSetUp(snes));
        PetscCall(SNESGetJacobian(snes, &A_snes, &J_snes, NULL, NULL));
        PetscCall(PetscTime(&t[2]));

        PetscCall(SNESComputeFunction(snes, X, F));
        PetscCall(VecNorm(F, NORM_2, &norm));
        PetscCall(PetscTime(&t[3]));

        PetscCall(SNESComputeJacobian(snes, X, A_snes, J_snes));
        PetscCall(MatMult(J_snes, F, X));
        PetscCall(VecNorm(X, NORM_2, &norm));
        PetscCall(VecSet(X, 0.0));
        PetscCall(PetscTime(&t[4]));

        // the same again, to compare: a time step does not need this
        {
          PetscLogDouble t1;
          PetscCall(SNESComputeFunction(snes, X, F));
          PetscCall(VecNorm(F, NORM_2, &norm));
          PetscCall(PetscTime(&t1));
          t_again[0] = t1 - t[4];

          PetscCall(SNESComputeJacobian(snes, X, A_snes, J_snes));
          PetscCall(MatMult(J_snes, F, X));
          PetscCall(VecNorm(X, NORM_2, &norm));
          PetscCall(VecSet(X, 0.0));
          PetscCall(PetscTime(&t_solve));
          t_again[1] = t_solve - t1;
        }
        PetscCall(VecDestroy(&F));

        // The matrix was assembled already, but the solver has not used it yet: see
        // ceed_jacobian().
        if (use_ceed and not solver_kept) {
          PetscCall(ceed_sync_next_assembly(&app));
        }
      }
      PetscCall(PetscTime(&t_solve));

      PetscCall(SNESSolve(snes, NULL, X));

      SNESConvergedReason reason;
      PetscInt            snes_it, ksp_it;
      PetscCall(SNESGetConvergedReason(snes, &reason));
      PetscCall(SNESGetIterationNumber(snes, &snes_it));
      PetscCall(SNESGetLinearSolveIterations(snes, &ksp_it));

      PetscCall(PetscPrintf(app.comm, "Blatter solver: %s. SNES: %d, KSP: %d\n", SNESConvergedReasons[reason],
                            (int)snes_it, (int)ksp_it));
      if (reason <= 0 or app.coarse_check_failed) {
        *success = PETSC_FALSE;
      }

      PetscCall(report_solution(&app, X));

      if (save and step + 1 == time_steps) {
        PetscCall(save_solution(&app, X, output));
      }
    }
    PetscCall(PetscTime(&t[5]));

    if (time_steps > 1 and benchmark == 0) {
      PetscCall(PetscPrintf(app.comm, "time step %d of %d: %.3f s\n", (int)(step + 1), (int)time_steps,
                            (double)(t[5] - t[0])));
      if (use_ceed) {
        PetscCall(ceed_report_setup_times(&app));
      }
      PetscCall(PetscPrintf(app.comm,
                            "  matrix (COO)   %8.3f s\n"
                            "  solver objects %8.3f s\n"
                            "  first residual %8.3f s\n"
                            "  first Jacobian %8.3f s\n"
                            "  (again: residual %.3f s, Jacobian %.3f s)\n"
                            "  solve          %8.3f s\n",
                            (double)t_matrix, (double)(t[2] - t[1] - t_matrix), (double)(t[3] - t[2]),
                            (double)(t[4] - t[3]), (double)t_again[0], (double)t_again[1],
                            (double)(t[5] - t_solve)));
    }

    if (not keep_solver or step + 1 == time_steps) {
      PetscCall(SNESDestroy(&snes));
      PetscCall(MatDestroy(&A));
      PetscCall(MatDestroy(&J));
      PetscCall(VecDestroy(&X));
    }
  }

  if (app.ceed != nullptr) {
    PetscCall(ceed_destroy(&app, step + 1 < time_steps));
  }
  } // end of the loop over time steps
  PetscCall(blatter_destroy_grid(&app));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv) {
  PetscBool success = PETSC_FALSE;

  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCall(run(&success));
  PetscCall(PetscFinalize());

  return success ? 0 : 1;
}
