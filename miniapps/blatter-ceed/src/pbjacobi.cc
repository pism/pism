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

/* Point-block Jacobi applied as a sparse matrix-vector product: the PC type
 * "pbjacobi_spmv".
 *
 * The same preconditioner as PETSc's PCPBJACOBI: the inverse of the block diagonal of a
 * matrix with the block size bs. The inverses of the bs x bs diagonal blocks are computed
 * on the host and stored in a block-diagonal matrix of the same type as the operator, so
 * applying the preconditioner is a MatMult() and runs wherever MatMult() does (a GPU, for
 * MATAIJCUSPARSE).
 *
 * Why: PCPBJACOBI of PETSc 3.26.2 cannot be used with MATMPIAIJCUSPARSE on more than one
 * rank. The sequential "diagonal block" of such a matrix has the block size 1 instead of
 * bs, and the setup of PCPBJACOBI copies bs times more data to the GPU than there is: it
 * crashes or uses garbage (see upstream/petsc-4-pbjacobi-mpiaijcusparse.md). The code
 * below takes the block size from the parallel matrix and nothing else from PCPBJACOBI.
 */

#include <vector>

#include <petsc/private/pcimpl.h> /* needed to implement a PC type */

#include "blatter.hh"

namespace {

struct BlockJacobi {
  //! the inverse of the block diagonal
  Mat      D;
  PetscInt bs;
};

/*! Replace the n x n matrix `A` (row-major) by its inverse. Gauss-Jordan elimination with
 *  partial pivoting. Returns false if the matrix is singular.
 */
bool invert(PetscInt n, PetscScalar *A, PetscScalar *work) {
  // work: the n x 2n augmented matrix [A | I]
  const PetscInt w = 2 * n;
  for (PetscInt i = 0; i < n; ++i) {
    for (PetscInt j = 0; j < n; ++j) {
      work[i * w + j]     = A[i * n + j];
      work[i * w + n + j] = (i == j) ? 1.0 : 0.0;
    }
  }

  for (PetscInt c = 0; c < n; ++c) {
    PetscInt p = c;
    for (PetscInt i = c + 1; i < n; ++i) {
      if (PetscAbsScalar(work[i * w + c]) > PetscAbsScalar(work[p * w + c])) {
        p = i;
      }
    }
    if (work[p * w + c] == 0.0) {
      return false;
    }
    if (p != c) {
      for (PetscInt j = 0; j < w; ++j) {
        std::swap(work[c * w + j], work[p * w + j]);
      }
    }

    const PetscScalar pivot = 1.0 / work[c * w + c];
    for (PetscInt j = 0; j < w; ++j) {
      work[c * w + j] *= pivot;
    }
    for (PetscInt i = 0; i < n; ++i) {
      const PetscScalar f = work[i * w + c];
      if (i != c and f != 0.0) {
        for (PetscInt j = 0; j < w; ++j) {
          work[i * w + j] -= f * work[c * w + j];
        }
      }
    }
  }

  for (PetscInt i = 0; i < n; ++i) {
    for (PetscInt j = 0; j < n; ++j) {
      A[i * n + j] = work[i * w + n + j];
    }
  }
  return true;
}

PetscErrorCode setup(PC pc) {
  PetscFunctionBegin;
  BlockJacobi *jac = (BlockJacobi *)pc->data;
  Mat          P   = pc->pmat;
  MPI_Comm     comm;
  PetscCall(PetscObjectGetComm((PetscObject)pc, &comm));

  // sizes and the block size of the *parallel* matrix
  PetscInt bs, n, N, row_start;
  PetscCall(MatGetBlockSize(P, &bs));
  PetscCall(MatGetLocalSize(P, &n, NULL));
  PetscCall(MatGetSize(P, &N, NULL));
  PetscCall(MatGetOwnershipRange(P, &row_start, NULL));
  PetscCheck(n % bs == 0 and row_start % bs == 0, comm, PETSC_ERR_ARG_SIZ,
             "the local size %d and the first local row %d have to be divisible by the block size %d", (int)n,
             (int)row_start, (int)bs);

  // the part of the matrix that couples unknowns owned by this rank, in the CSR format
  Mat                local;
  PetscBool          is_aij = PETSC_FALSE, done = PETSC_FALSE;
  PetscInt           m      = 0;
  const PetscInt    *ia = NULL, *ja = NULL;
  const PetscScalar *a = NULL;
  PetscCall(MatGetDiagonalBlock(P, &local));
  PetscCall(PetscObjectBaseTypeCompare((PetscObject)local, MATSEQAIJ, &is_aij));
  PetscCheck(is_aij, comm, PETSC_ERR_SUP, "pbjacobi_spmv needs an AIJ matrix");
  PetscCall(MatGetRowIJ(local, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja, &done));
  PetscCheck(done and m == n, comm, PETSC_ERR_PLIB, "cannot get the CSR structure of the local part of the matrix");
  // this copies values to the host if they are on a GPU
  PetscCall(MatSeqAIJGetArrayRead(local, &a));

  const PetscInt           n_blocks = n / bs;
  std::vector<PetscScalar> blocks((size_t)n_blocks * bs * bs, 0.0), work((size_t)2 * bs * bs);
  for (PetscInt r = 0; r < n; ++r) {
    const PetscInt b = r / bs;
    for (PetscInt k = ia[r]; k < ia[r + 1]; ++k) {
      const PetscInt c = ja[k];
      if (c / bs == b) {
        blocks[(size_t)b * bs * bs + (r % bs) * bs + (c % bs)] = a[k];
      }
    }
  }
  PetscCall(MatSeqAIJRestoreArrayRead(local, &a));
  PetscCall(MatRestoreRowIJ(local, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja, &done));

  for (PetscInt b = 0; b < n_blocks; ++b) {
    PetscCheck(invert(bs, &blocks[(size_t)b * bs * bs], work.data()), PETSC_COMM_SELF, PETSC_ERR_MAT_LU_ZRPVT,
               "singular diagonal block %d (block size %d)", (int)b, (int)bs);
  }

  // a new matrix is needed if this is the first setup or if the size changed
  if (jac->D != NULL) {
    PetscInt n_old;
    PetscCall(MatGetLocalSize(jac->D, &n_old, NULL));
    if (n_old != n or jac->bs != bs) {
      PetscCall(MatDestroy(&jac->D));
    }
  }
  if (jac->D == NULL) {
    MatType type;
    PetscCall(MatGetType(P, &type));
    PetscCall(MatCreate(comm, &jac->D));
    PetscCall(MatSetSizes(jac->D, n, n, N, N));
    PetscCall(MatSetType(jac->D, type));
    PetscCall(MatSeqAIJSetPreallocation(jac->D, bs, NULL));
    PetscCall(MatMPIAIJSetPreallocation(jac->D, bs, NULL, 0, NULL));
    jac->bs = bs;
  }

  std::vector<PetscInt> indices(bs);
  for (PetscInt b = 0; b < n_blocks; ++b) {
    for (PetscInt i = 0; i < bs; ++i) {
      indices[i] = row_start + b * bs + i;
    }
    PetscCall(MatSetValues(jac->D, bs, indices.data(), bs, indices.data(), &blocks[(size_t)b * bs * bs],
                           INSERT_VALUES));
  }
  PetscCall(MatAssemblyBegin(jac->D, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(jac->D, MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode apply(PC pc, Vec x, Vec y) {
  PetscFunctionBegin;
  PetscCall(MatMult(((BlockJacobi *)pc->data)->D, x, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode apply_transpose(PC pc, Vec x, Vec y) {
  PetscFunctionBegin;
  PetscCall(MatMultTranspose(((BlockJacobi *)pc->data)->D, x, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode reset(PC pc) {
  PetscFunctionBegin;
  PetscCall(MatDestroy(&((BlockJacobi *)pc->data)->D));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode destroy(PC pc) {
  PetscFunctionBegin;
  PetscCall(reset(pc));
  PetscCall(PetscFree(pc->data));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode view(PC pc, PetscViewer viewer) {
  PetscFunctionBegin;
  BlockJacobi *jac   = (BlockJacobi *)pc->data;
  PetscBool    ascii = PETSC_FALSE;
  PetscCall(PetscObjectTypeCompare((PetscObject)viewer, PETSCVIEWERASCII, &ascii));
  if (ascii) {
    MatType type = "not set up";
    if (jac->D != NULL) {
      PetscCall(MatGetType(jac->D, &type));
    }
    PetscCall(PetscViewerASCIIPrintf(viewer, "  point-block size %d, applied as a matrix-vector product (%s)\n",
                                     (int)jac->bs, type));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode create(PC pc) {
  PetscFunctionBegin;
  BlockJacobi *jac;
  PetscCall(PetscNew(&jac));
  jac->D   = NULL;
  jac->bs  = 0;
  pc->data = jac;

  pc->ops->setup          = setup;
  pc->ops->apply          = apply;
  pc->ops->applytranspose = apply_transpose;
  pc->ops->reset          = reset;
  pc->ops->destroy        = destroy;
  pc->ops->view           = view;
  PetscFunctionReturn(PETSC_SUCCESS);
}

} // end of the anonymous namespace

PetscErrorCode register_pbjacobi_spmv() {
  PetscFunctionBeginUser;
  PetscCall(PCRegister("pbjacobi_spmv", create));
  PetscFunctionReturn(PETSC_SUCCESS);
}
