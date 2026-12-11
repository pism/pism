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

/*!
 * Create matrices used by the libCEED path: `J` is the assembled Jacobian, `A` is either
 * a matrix-free operator (if `matrix_free` is set) or another reference to `J`.
 */
PetscErrorCode ceed_create_matrices(BlatterApp *app, PetscBool matrix_free, Mat *A, Mat *J) {
  PetscFunctionBeginUser;
  CeedData *d = app->ceed;

  // DMCreateMatrix() gives us the right type (-dm_mat_type), sizes and parallel layout;
  // the sparsity pattern comes from libCEED.
  PetscCall(DMSetMatrixPreallocateSkip(app->da, PETSC_TRUE));
  PetscCall(DMCreateMatrix(app->da, J));
  PetscCall(DMSetMatrixPreallocateSkip(app->da, PETSC_FALSE));
  {
    // MatSetPreallocationCOO() is allowed to modify its arguments
    std::vector<PetscInt> coo_i = d->coo_i, coo_j = d->coo_j;
    PetscCall(MatSetPreallocationCOO(*J, d->coo_size, coo_i.data(), coo_j.data()));
  }
  PetscCall(MatSetOption(*J, MAT_SYMMETRIC, PETSC_TRUE));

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

/*!
 * Linearize the residual at `X`: updates the state used by the matrix-free operator and
 * assembles `J`.
 */
PetscErrorCode ceed_jacobian(SNES snes, Vec X, Mat A, Mat J, void *ctx) {
  (void)snes;
  PetscFunctionBeginUser;

  BlatterApp *app  = (BlatterApp *)ctx;
  CeedData   *d    = app->ceed;
  Ceed        ceed = d->ceed;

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
    double newton = app->use_picard ? 0.0 : 1.0;
    PetscCallCeed(ceed, CeedOperatorSetContextDouble(d->op_jacobian, d->newton_label, &newton));

    // sets all values (including the "tail" corresponding to prescribed nodes) to zero,
    // then computes entries of element matrices
    PetscCallCeed(ceed, CeedOperatorLinearAssemble(d->op_jacobian, d->coo_values));
    // set the diagonal at prescribed nodes
    PetscCallCeed(ceed, CeedVectorAXPY(d->coo_values, 1.0, d->coo_ones));
  } else {
    PetscCallCeed(ceed, CeedVectorCopy(d->coo_ones, d->coo_values));
  }

  {
    const CeedScalar *values;
    PetscCallCeed(ceed, CeedVectorGetArrayRead(d->coo_values, mem_type, &values));
    PetscCall(MatSetValuesCOO(J, values, INSERT_VALUES));
    PetscCallCeed(ceed, CeedVectorRestoreArrayRead(d->coo_values, &values));
  }

  if (A != J) {
    PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
