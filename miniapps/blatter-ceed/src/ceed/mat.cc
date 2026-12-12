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

/* The libCEED port of the Blatter solver: the Jacobian.
 *
 * The linearized operator J = M dA(M x + b) M + (I - M) (see ceed_function() for the
 * notation) is available in two forms:
 *
 * - matrix-free: a MATSHELL applying the libCEED operator,
 *
 * - assembled: libCEED computes element matrices at quadrature points on the device,
 *   PETSc assembles them using the COO interface (MatSetPreallocationCOO(),
 *   MatSetValuesCOO()), which also runs on GPUs.
 */

#include <cstring>

#include "ceed/internal.hh"

namespace {

/*! Matrix-free action of the Jacobian. */
PetscErrorCode ceed_mult(Mat A, Vec dX, Vec Y) {
  PetscFunctionBeginUser;

  BlatterApp *app;
  PetscCall(MatShellGetContext(A, &app));
  CeedData *d = app->ceed;

  PetscCall(DMGlobalToLocal(app->da, dX, INSERT_VALUES, d->X_local));
  PetscCall(VecPointwiseMult(d->X_local, d->X_local, d->mask_local));

  if (d->op_jacobian != nullptr) {
    PetscCall(ceed_apply(d, d->op_jacobian, d->X_local, d->Y_local));
    d->jacobian_applied = true;
  } else {
    PetscCall(VecZeroEntries(d->Y_local));
  }

  PetscCall(VecZeroEntries(Y));
  PetscCall(DMLocalToGlobal(app->da, d->Y_local, ADD_VALUES, Y));
  PetscCall(VecPointwiseMult(Y, Y, d->mask));

  // prescribed nodes
  PetscCall(VecPointwiseMult(d->work, dX, d->not_mask));
  PetscCall(VecAXPY(Y, 1.0, d->work));

  PetscFunctionReturn(PETSC_SUCCESS);
}

} // end of the anonymous namespace

static std::map<PetscInt, KeptMatrix> kept_matrices;

KeptMatrix &kept_matrix(PetscInt level) {
  return kept_matrices[level];
}

PetscErrorCode kept_matrices_destroy() {
  PetscFunctionBeginUser;
  for (auto &k : kept_matrices) {
    PetscCall(MatDestroy(&k.second.J));
  }
  kept_matrices.clear();
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Create matrices used by the libCEED path: `J` is the assembled Jacobian, `A` is either
 * a matrix-free operator (if `matrix_free` is set) or another reference to `J`.
 */
PetscErrorCode ceed_create_matrices(BlatterApp *app, PetscBool matrix_free, Mat *A, Mat *J) {
  PetscFunctionBeginUser;
  CeedData   *d    = app->ceed;
  KeptMatrix &kept = kept_matrix(0);

  // DMCreateMatrix() gives us the right type (-bp_dm_mat_type), sizes and parallel layout;
  // the sparsity pattern comes from libCEED.
  if (d->pattern_kept) {
    // -keep_matrix: the matrix created for the previous setup has the same pattern
    *J = kept.J;
    PetscCall(PetscObjectReference((PetscObject)*J));
  } else {
    PetscCall(DMSetMatrixPreallocateSkip(app->da, PETSC_TRUE));
    PetscCall(DMCreateMatrix(app->da, J));
    PetscCall(DMSetMatrixPreallocateSkip(app->da, PETSC_FALSE));
    {
      // MatSetPreallocationCOO() is allowed to modify its arguments
      std::vector<PetscInt> coo_i = d->coo_i, coo_j = d->coo_j;
      PetscCall(MatSetPreallocationCOO(*J, d->coo_size, coo_i.data(), coo_j.data()));
    }
    PetscCall(MatSetOption(*J, MAT_SYMMETRIC, PETSC_TRUE));

    PetscBool keep = PETSC_FALSE;
    PetscCall(PetscOptionsGetBool(NULL, NULL, "-keep_matrix", &keep, NULL));
    if (keep or d->fixed) {
      PetscCall(MatDestroy(&kept.J));
      kept.J = *J;
      PetscCall(PetscObjectReference((PetscObject)*J));
      kept.signature     = d->pattern_signature;
      kept.coo_ceed_size = d->coo_ceed_size;
      kept.coo_size      = d->coo_size;
    }
  }

  if (matrix_free) {
    Vec      X;
    PetscInt n, N;
    VecType  vec_type;
    PetscCall(DMGetGlobalVector(app->da, &X));
    PetscCall(VecGetLocalSize(X, &n));
    PetscCall(VecGetSize(X, &N));
    PetscCall(VecGetType(X, &vec_type));

    PetscCall(MatCreateShell(app->comm, n, n, N, N, app, A));
    PetscCall(MatShellSetOperation(*A, MATOP_MULT, (void (*)(void))ceed_mult));
    PetscCall(MatShellSetVecType(*A, vec_type));
    PetscCall(MatSetDM(*A, app->da));
    PetscCall(DMRestoreGlobalVector(app->da, &X));
  } else {
    PetscCall(PetscObjectReference((PetscObject)*J));
    *A = *J;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ceed_skip_host_sync(BlatterApp *app, Mat J) {
  PetscFunctionBeginUser;
  if (app->ceed != nullptr) {
    PetscCall(PetscObjectGetId((PetscObject)J, &app->ceed->synced_matrix));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ceed_sync_next_assembly(BlatterApp *app) {
  PetscFunctionBeginUser;
  if (app->ceed != nullptr) {
    app->ceed->synced_matrix = 0;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode assemble_jacobian(BlatterApp *app, Vec X, Mat A, Mat J);
static PetscErrorCode check_coarse_jacobian(BlatterApp *app, DM da, CeedData *d, Vec X, Mat J);

/*!
 * Linearize the residual at `X`: updates the state used by the matrix-free operator and
 * assembles `J`.
 */
PetscErrorCode ceed_jacobian(SNES snes, Vec X, Mat A, Mat J, void *ctx) {
  PetscFunctionBeginUser;

  BlatterApp *app = (BlatterApp *)ctx;

  // A coarse level of the multigrid preconditioner (see ceed_level()): `snes` refers to
  // the grid of that level, `X` is the solution restricted to it.
  DM da = app->da;
  if (snes != NULL) {
    PetscCall(SNESGetDM(snes, &da));
  }
  if (da != app->da) {
    CeedData *level;
    PetscCall(ceed_level(app, da, J, &level));
    {
      LevelScope scope(app, da, level);
      PetscCall(assemble_jacobian(app, X, A, J));
    }
    PetscCall(check_coarse_jacobian(app, da, level, X, J));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  PetscCall(assemble_jacobian(app, X, A, J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * -verify_coarse: compare the Jacobian assembled by libCEED on a coarse level to the one
 * assembled by the native code, applying both to a random vector.
 */
static PetscErrorCode check_coarse_jacobian(BlatterApp *app, DM da, CeedData *d, Vec X, Mat J) {
  PetscFunctionBeginUser;

  PetscBool   check = PETSC_FALSE;
  PetscReal   tol   = 1e-10;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-verify_coarse", &check, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-verify_tolerance", &tol, NULL));
  if (not check) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  Mat N;
  PetscCall(DMSetMatrixPreallocateSkip(da, PETSC_FALSE));
  PetscCall(DMCreateMatrix(da, &N));
  PetscCall(DMSetMatrixPreallocateSkip(da, PETSC_TRUE));
  {
    DMDALocalInfo info;
    Vec           X_local;
    PetscCall(DMDAGetLocalInfo(da, &info));
    PetscCall(DMGetLocalVector(da, &X_local));
    PetscCall(DMGlobalToLocal(da, X, INSERT_VALUES, X_local));
    const Vector2d ***x;
    PetscCall(DMDAVecGetArrayRead(da, X_local, &x));
    PetscCall(native_jacobian(&info, x, N, N, app));
    PetscCall(DMDAVecRestoreArrayRead(da, X_local, &x));
    PetscCall(DMRestoreLocalVector(da, &X_local));
  }

  Vec dX, Y1, Y2;
  PetscCall(DMGetGlobalVector(da, &dX));
  PetscCall(DMGetGlobalVector(da, &Y1));
  PetscCall(DMGetGlobalVector(da, &Y2));
  PetscCall(VecSetRandom(dX, NULL));
  PetscCall(MatMult(J, dX, Y1));
  PetscCall(MatMult(N, dX, Y2));

  // free and prescribed degrees of freedom separately: see verify_operators() in main.cc
  PetscReal difference[2] = { 0, 0 };
  int       n             = 0;
  for (Vec mask : { d->mask, d->not_mask }) {
    PetscReal norm;
    PetscCall(VecWAXPY(d->work, -1.0, Y2, Y1));
    PetscCall(VecPointwiseMult(d->work, d->work, mask));
    PetscCall(VecNorm(d->work, NORM_2, &difference[n]));
    PetscCall(VecPointwiseMult(d->work, Y2, mask));
    PetscCall(VecNorm(d->work, NORM_2, &norm));
    if (norm > 0) {
      difference[n] /= norm;
    }
    ++n;
  }
  bool ok = difference[0] <= tol and difference[1] <= tol; // false for NaN
  if (not ok) {
    app->coarse_check_failed = true;
  }
  PetscCall(PetscPrintf(app->comm,
                        "verify: coarse level %d Jacobian, |ceed - native| / |native| %10.3e, at prescribed nodes "
                        "%10.3e %s\n",
                        (int)d->level, (double)difference[0], (double)difference[1], ok ? "ok" : "FAILED"));

  PetscCall(DMRestoreGlobalVector(da, &dX));
  PetscCall(DMRestoreGlobalVector(da, &Y1));
  PetscCall(DMRestoreGlobalVector(da, &Y2));
  PetscCall(MatDestroy(&N));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Assemble the Jacobian for the grid `app->da` using `app->ceed`. */
static PetscErrorCode assemble_jacobian(BlatterApp *app, Vec X, Mat A, Mat J) {
  PetscFunctionBeginUser;

  CeedData *d    = app->ceed;
  Ceed      ceed = d->ceed;

  // copy the current state (with boundary conditions applied) to the vector used as a
  // passive input of Jacobian operators
  {
    PetscMemType       mem_type;
    const PetscScalar *x;
    PetscCall(ceed_apply_bc(app, X, d->X_local));
    PetscCall(VecGetArrayReadAndMemType(d->X_local, &x, &mem_type));
    PetscCallCeed(ceed, CeedVectorSetArray(d->state, ceed_mem_type(mem_type), CEED_COPY_VALUES, (CeedScalar *)x));
    PetscCall(VecRestoreArrayReadAndMemType(d->X_local, &x));
  }

  // assemble on the device if the matrix lives there
  CeedMemType mem_type = CEED_MEM_HOST;
  {
    MatType mat_type;
    PetscCall(MatGetType(J, &mat_type));
    if (strstr(mat_type, "cusparse") != nullptr or strstr(mat_type, "kokkos") != nullptr or
        strstr(mat_type, "hipsparse") != nullptr) {
      mem_type = CEED_MEM_DEVICE;
    }
  }

  if (d->op_jacobian != nullptr) {
    // Work around a bug in libCEED 1.1.2 (/gpu/cuda/ref): assembly uses the storage of
    // active inputs at quadrature points to feed unit vectors to QFunctions, but zeroes
    // it only the first time. Applying the operator writes to the same storage, so an
    // assembly following an application starts with leftover data and gives wrong
    // values. Applying the operator to zero clears it. (`X_local` is not needed any
    // more: the state was copied above.)
    if (d->jacobian_applied) {
      PetscCall(VecZeroEntries(d->X_local));
      PetscCall(ceed_apply(d, d->op_jacobian, d->X_local, d->Y_local));
      d->jacobian_applied = false;
    }

    double newton = app->use_picard ? 0.0 : 1.0;
    PetscCallCeed(ceed, CeedOperatorSetContextDouble(d->op_jacobian, d->newton_label, &newton));

    // sets all values (including the "tail" corresponding to prescribed nodes) to zero,
    // then computes entries of element matrices
    PetscCallCeed(ceed, CeedOperatorLinearAssemble(d->op_jacobian, d->coo_values));
    if (not d->fixed) {
      // set the diagonal at prescribed nodes
      PetscCallCeed(ceed, CeedVectorAXPY(d->coo_values, 1.0, d->coo_ones));
    }
  } else if (not d->fixed) {
    PetscCallCeed(ceed, CeedVectorCopy(d->coo_ones, d->coo_values));
  }

  // -fixed_matrix: move values to their places in the pattern of the whole grid (see
  // setup_coo_fixed())
  if (d->fixed) {
    PetscCallCeed(ceed, CeedVectorSetValue(d->coo_full, 0.0));
    if (d->scatter != nullptr) {
      if (d->coo_factor != nullptr) {
        PetscCallCeed(ceed, CeedVectorPointwiseMult(d->coo_values, d->coo_values, d->coo_factor));
      }
      PetscCallCeed(ceed, CeedElemRestrictionApply(d->gather, CEED_NOTRANSPOSE, d->coo_values, d->coo_blocks,
                                                   CEED_REQUEST_IMMEDIATE));
      PetscCallCeed(ceed, CeedElemRestrictionApply(d->scatter, CEED_TRANSPOSE, d->coo_blocks, d->coo_full,
                                                   CEED_REQUEST_IMMEDIATE));
    }
    PetscCallCeed(ceed, CeedElemRestrictionApply(d->diag_scatter, CEED_TRANSPOSE, d->diag_values, d->coo_full,
                                                 CEED_REQUEST_IMMEDIATE));
  }

  {
    CeedVector        source = d->fixed ? d->coo_full : d->coo_values;
    const CeedScalar *values;
    PetscCallCeed(ceed, CeedVectorGetArrayRead(source, mem_type, &values));
    PetscCall(MatSetValuesCOO(J, values, INSERT_VALUES));
    PetscCallCeed(ceed, CeedVectorRestoreArrayRead(source, &values));
  }

  // MatSetValuesCOO() of GPU matrix types updates values on the device only. With a
  // sequential matrix (PETSc 3.26.2, seqaijcusparse) the first MatPtAP() then returns a
  // zero matrix, as if it used the host copy (see upstream/petsc-2-ptap-after-coo.md), so
  // the first Galerkin coarse operators of PCMG are zero. Asking for read access to the
  // host arrays copies values back, so that the host and device copies agree.
  //
  // This is the default for sequential GPU matrices; -coo_sync_host overrides it.
  //
  // Only the first product (MAT_INITIAL_MATRIX) is wrong; later ones (MAT_REUSE_MATRIX)
  // are right. So values are copied after the first assembly of a matrix only (the host
  // copy is out of date after that, which is the normal state of a GPU matrix), unless
  // -coo_sync_host_once is set to false.
  //
  // This relies on the first product following the first assembly. Code that assembles a
  // matrix before the solver uses it has to call ceed_sync_next_assembly().
  {
    PetscBool seq = PETSC_FALSE, mpi = PETSC_FALSE;
    PetscCall(PetscObjectBaseTypeCompare((PetscObject)J, MATSEQAIJ, &seq));
    PetscCall(PetscObjectBaseTypeCompare((PetscObject)J, MATMPIAIJ, &mpi));

    PetscBool sync = (mem_type == CEED_MEM_DEVICE and seq) ? PETSC_TRUE : PETSC_FALSE;
    PetscBool once = PETSC_TRUE;
    PetscCall(PetscOptionsGetBool(NULL, NULL, "-coo_sync_host", &sync, NULL));
    PetscCall(PetscOptionsGetBool(NULL, NULL, "-coo_sync_host_once", &once, NULL));
    if (sync and once) {
      PetscObjectId id = 0;
      PetscCall(PetscObjectGetId((PetscObject)J, &id));
      if (id == d->synced_matrix) {
        sync = PETSC_FALSE;
      }
      d->synced_matrix = id;
    }
    if (sync) {
      Mat blocks[2] = {J, NULL};
      if (mpi) {
        PetscCall(MatMPIAIJGetSeqAIJ(J, &blocks[0], &blocks[1], NULL));
      }
      for (Mat B : blocks) {
        if ((seq or mpi) and B != NULL) {
          const PetscScalar *a;
          PetscCall(MatSeqAIJGetArrayRead(B, &a));
          PetscCall(MatSeqAIJRestoreArrayRead(B, &a));
        }
      }
    }
  }

  if (A != J) {
    PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
