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
 *
 * The setup runs on one host core per rank at every Newton step and on every multigrid
 * level, so it has to be cheap (on a GPU it was half of the time of a MOLHO solve, see
 * PORTING_NOTES.md, section 7.6):
 * - the positions of the entries of diagonal blocks in the CSR arrays of the operator are
 *   found once and kept for as long as the operator keeps its sparsity pattern,
 * - the inverses are written to the array of values of the block-diagonal matrix (one
 *   MatSetValues() call per block only when this matrix is created),
 * - block sizes up to 4 use an inverse with loop bounds known to the compiler.
 * The event "PBJacobiSpMVSetUp" of -log_view shows its cost.
 *
 * Matrices that are not assembled (matrix-free operators) can provide their diagonal
 * blocks themselves (PBJACOBI_SPMV_GET_BLOCKS in blatter.hh) or do all the work
 * (PBJACOBI_SPMV_SETUP, PBJACOBI_SPMV_APPLY); this preconditioner then is the place where
 * PETSc finds it.
 */

#include <algorithm>
#include <cstring>
#include <vector>

#include <petsc/private/pcimpl.h> /* needed to implement a PC type */

#include "blatter.hh"

namespace {

PetscLogEvent setup_event = 0;

struct BlockJacobi {
  //! the inverse of the block diagonal
  Mat      D  = NULL;
  PetscInt bs = 0;

  //! set if the operator applies the preconditioner itself (PBJACOBI_SPMV_APPLY); then
  //! nothing else here is used
  PBJacobiApply matrix_apply = NULL;

  //! For each entry of each diagonal block (row-major, block after block): its position in
  //! the CSR array of values of the local part of the operator, or -1 if it is not stored.
  std::vector<PetscInt> positions;
  //! `positions` is valid for this operator...
  PetscObjectId operator_id = 0;
  //! ...with this sparsity pattern
  PetscObjectState nonzero_state = 0;
  //! the number of rows `positions` was computed for
  PetscInt n = 0;

  //! diagonal blocks and then their inverses (kept to avoid allocating it in each setup)
  std::vector<PetscScalar> blocks;
};

#if defined(__GNUC__)
#define ALWAYS_INLINE inline __attribute__((always_inline))
#else
#define ALWAYS_INLINE inline
#endif

/*! Replace the n x n matrix `A` (row-major) by its inverse. Gauss-Jordan elimination with
 *  partial pivoting. `work` has to have room for 2 n^2 numbers. Returns false if the
 *  matrix is singular.
 */
ALWAYS_INLINE bool invert(const PetscInt n, PetscScalar *A, PetscScalar *work) {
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

/*! Invert `n_blocks` matrices of the size N x N stored one after another. The same
 *  operations as invert(), with loop bounds known at compile time. Returns the index of the
 *  first singular matrix or -1.
 */
template <int N>
PetscInt invert_all(PetscInt n_blocks, PetscScalar *blocks) {
  PetscScalar work[2 * N * N];
  for (PetscInt b = 0; b < n_blocks; ++b) {
    if (not invert(N, blocks + (size_t)b * N * N, work)) {
      return b;
    }
  }
  return -1;
}

/*! Invert `n_blocks` matrices of the size bs x bs stored one after another. Returns the
 *  index of the first singular matrix or -1.
 */
PetscInt invert_all(PetscInt bs, PetscInt n_blocks, PetscScalar *blocks) {
  switch (bs) {
  case 1:
    return invert_all<1>(n_blocks, blocks);
  case 2:
    return invert_all<2>(n_blocks, blocks);
  case 3:
    return invert_all<3>(n_blocks, blocks);
  case 4:
    return invert_all<4>(n_blocks, blocks);
  default: {
    std::vector<PetscScalar> work((size_t)2 * bs * bs);
    for (PetscInt b = 0; b < n_blocks; ++b) {
      if (not invert(bs, blocks + (size_t)b * bs * bs, work.data())) {
        return b;
      }
    }
    return -1;
  }
  }
}

/*! Find the entries of the diagonal blocks of the size bs x bs in the CSR structure
 *  (`ia`, `ja`) of a matrix with `n` rows.
 */
void find_diagonal_blocks(PetscInt n, PetscInt bs, const PetscInt *ia, const PetscInt *ja,
                          std::vector<PetscInt> &positions) {
  positions.assign((size_t)n * bs, -1);
  for (PetscInt first = 0; first < n; first += bs) {
    // rows and columns [first, first + bs) make up a block
    for (PetscInt r = first; r < first + bs; ++r) {
      PetscInt *row = &positions[(size_t)r * bs];
      for (PetscInt k = ia[r]; k < ia[r + 1]; ++k) {
        const PetscInt c = ja[k] - first;
        if (c >= 0 and c < bs) {
          row[c] = k;
        }
      }
    }
  }
}

PetscErrorCode setup(PC pc) {
  PetscFunctionBegin;
  BlockJacobi *jac = (BlockJacobi *)pc->data;
  Mat          P   = pc->pmat;
  MPI_Comm     comm;
  PetscCall(PetscObjectGetComm((PetscObject)pc, &comm));
  PetscCall(PetscLogEventBegin(setup_event, pc, P, 0, 0));

  // sizes and the block size of the *parallel* matrix
  PetscInt bs, n, N, row_start;
  PetscCall(MatGetBlockSize(P, &bs));
  PetscCall(MatGetLocalSize(P, &n, NULL));
  PetscCall(MatGetSize(P, &N, NULL));
  PetscCall(MatGetOwnershipRange(P, &row_start, NULL));
  PetscCheck(n % bs == 0 and row_start % bs == 0, comm, PETSC_ERR_ARG_SIZ,
             "the local size %d and the first local row %d have to be divisible by the block size %d", (int)n,
             (int)row_start, (int)bs);

  // an operator that implements point-block Jacobi itself
  {
    PBJacobiSetUp matrix_setup = NULL;
    PBJacobiApply matrix_apply = NULL;
    PetscCall(PetscObjectQueryFunction((PetscObject)P, PBJACOBI_SPMV_SETUP, &matrix_setup));
    PetscCall(PetscObjectQueryFunction((PetscObject)P, PBJACOBI_SPMV_APPLY, &matrix_apply));
    jac->matrix_apply = NULL;
    if (matrix_setup != NULL and matrix_apply != NULL) {
      PetscBool done = PETSC_FALSE;
      PetscCall(matrix_setup(P, &done));
      if (done) {
        PetscCall(MatDestroy(&jac->D));
        jac->matrix_apply = matrix_apply;
        jac->bs           = bs;
        PetscCall(PetscLogEventEnd(setup_event, pc, P, 0, 0));
        PetscFunctionReturn(PETSC_SUCCESS);
      }
    }
  }

  const PetscInt n_blocks = n / bs;
  const size_t   size     = (size_t)n * bs;
  jac->blocks.resize(size);

  // the type of the matrix used to apply the preconditioner
  MatType type;
  PetscCall(MatGetType(P, &type));

  PBJacobiGetBlocks get_blocks = NULL;
  PetscCall(PetscObjectQueryFunction((PetscObject)P, PBJACOBI_SPMV_GET_BLOCKS, &get_blocks));

  if (get_blocks != NULL) {
    // the matrix knows its diagonal blocks (a matrix-free operator)
    Vec                blocks;
    PetscInt           length;
    const PetscScalar *b;
    PetscCall(get_blocks(P, &blocks, &type));
    PetscCall(VecGetLocalSize(blocks, &length));
    PetscCheck((size_t)length == size, comm, PETSC_ERR_ARG_SIZ, "expected %d values of diagonal blocks, got %d",
               (int)size, (int)length);
    // this copies values to the host if they are on a GPU
    PetscCall(VecGetArrayRead(blocks, &b));
    std::memcpy(jac->blocks.data(), b, size * sizeof(PetscScalar));
    PetscCall(VecRestoreArrayRead(blocks, &b));
  } else {
    // the part of the matrix that couples unknowns owned by this rank
    Mat       local;
    PetscBool is_aij = PETSC_FALSE;
    PetscCall(MatGetDiagonalBlock(P, &local));
    PetscCall(PetscObjectBaseTypeCompare((PetscObject)local, MATSEQAIJ, &is_aij));
    PetscCheck(is_aij, comm, PETSC_ERR_SUP, "pbjacobi_spmv needs an AIJ matrix");

    // Where are the entries of diagonal blocks? Look again only if this is a different
    // matrix or if its sparsity pattern changed.
    {
      PetscObjectId    id;
      PetscObjectState state;
      PetscCall(PetscObjectGetId((PetscObject)P, &id));
      PetscCall(MatGetNonzeroState(P, &state));
      if (jac->positions.empty() or jac->operator_id != id or jac->nonzero_state != state or jac->n != n or
          jac->bs != bs) {
        PetscBool       done = PETSC_FALSE;
        PetscInt        m    = 0;
        const PetscInt *ia = NULL, *ja = NULL;
        PetscCall(MatGetRowIJ(local, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja, &done));
        PetscCheck(done and m == n, comm, PETSC_ERR_PLIB,
                   "cannot get the CSR structure of the local part of the matrix");
        find_diagonal_blocks(n, bs, ia, ja, jac->positions);
        PetscCall(MatRestoreRowIJ(local, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja, &done));
        jac->operator_id   = id;
        jac->nonzero_state = state;
        jac->n             = n;
      }
    }

    // copy the diagonal blocks
    PetscScalar       *blocks    = jac->blocks.data();
    const PetscInt    *positions = jac->positions.data();
    const PetscScalar *a         = NULL;
    // this copies values to the host if they are on a GPU
    PetscCall(MatSeqAIJGetArrayRead(local, &a));
    for (size_t k = 0; k < size; ++k) {
      blocks[k] = positions[k] >= 0 ? a[positions[k]] : 0.0;
    }
    PetscCall(MatSeqAIJRestoreArrayRead(local, &a));
  }

  {
    const PetscInt singular = invert_all(bs, n_blocks, jac->blocks.data());
    PetscCheck(singular < 0, PETSC_COMM_SELF, PETSC_ERR_MAT_LU_ZRPVT, "singular diagonal block %d (block size %d)",
               (int)singular, (int)bs);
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
    PetscCall(MatCreate(comm, &jac->D));
    PetscCall(MatSetSizes(jac->D, n, n, N, N));
    PetscCall(MatSetType(jac->D, type));
    PetscCall(MatSeqAIJSetPreallocation(jac->D, bs, NULL));
    PetscCall(MatMPIAIJSetPreallocation(jac->D, bs, NULL, 0, NULL));
    jac->bs = bs;

    // All bs x bs entries of each block are stored, zeros included (MatSetValues() of AIJ
    // matrices keeps zeros unless MAT_IGNORE_ZERO_ENTRIES is set): the code below relies on
    // this.
    std::vector<PetscInt> indices(bs);
    for (PetscInt b = 0; b < n_blocks; ++b) {
      for (PetscInt i = 0; i < bs; ++i) {
        indices[i] = row_start + b * bs + i;
      }
      PetscCall(MatSetValues(jac->D, bs, indices.data(), bs, indices.data(), &jac->blocks[(size_t)b * bs * bs],
                             INSERT_VALUES));
    }
    PetscCall(MatAssemblyBegin(jac->D, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(jac->D, MAT_FINAL_ASSEMBLY));
  } else {
    // The matrix exists: row r of its local part stores the bs entries of row r of a
    // block with increasing column indices, so its array of values is `blocks`.
    Mat             D_local;
    PetscBool       done = PETSC_FALSE;
    PetscInt        m    = 0;
    const PetscInt *ia = NULL, *ja = NULL;
    PetscScalar    *d = NULL;
    PetscCall(MatGetDiagonalBlock(jac->D, &D_local));
    PetscCall(MatGetRowIJ(D_local, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja, &done));
    PetscCheck(done and m == n and (size_t)ia[n] == size, comm, PETSC_ERR_PLIB,
               "the block-diagonal matrix does not have %d entries in each row", (int)bs);
    PetscCall(MatRestoreRowIJ(D_local, 0, PETSC_FALSE, PETSC_FALSE, &m, &ia, &ja, &done));
    // for a GPU matrix this marks values on the host as the current ones
    PetscCall(MatSeqAIJGetArrayWrite(D_local, &d));
    std::memcpy(d, jac->blocks.data(), size * sizeof(PetscScalar));
    PetscCall(MatSeqAIJRestoreArrayWrite(D_local, &d));
    PetscCall(PetscObjectStateIncrease((PetscObject)jac->D));
  }
  PetscCall(PetscLogEventEnd(setup_event, pc, P, 0, 0));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode apply(PC pc, Vec x, Vec y) {
  PetscFunctionBegin;
  BlockJacobi *jac = (BlockJacobi *)pc->data;
  if (jac->matrix_apply != NULL) {
    PetscCall(jac->matrix_apply(pc->pmat, x, y));
  } else {
    PetscCall(MatMult(jac->D, x, y));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode apply_transpose(PC pc, Vec x, Vec y) {
  PetscFunctionBegin;
  BlockJacobi *jac = (BlockJacobi *)pc->data;
  PetscCheck(jac->matrix_apply == NULL, PetscObjectComm((PetscObject)pc), PETSC_ERR_SUP,
             "the transpose is not available if the operator applies the preconditioner itself");
  PetscCall(MatMultTranspose(jac->D, x, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode reset(PC pc) {
  PetscFunctionBegin;
  BlockJacobi *jac = (BlockJacobi *)pc->data;
  PetscCall(MatDestroy(&jac->D));
  jac->matrix_apply = NULL;
  // release the memory, too
  std::vector<PetscInt>().swap(jac->positions);
  std::vector<PetscScalar>().swap(jac->blocks);
  jac->operator_id   = 0;
  jac->nonzero_state = 0;
  jac->n             = 0;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode destroy(PC pc) {
  PetscFunctionBegin;
  PetscCall(reset(pc));
  delete (BlockJacobi *)pc->data;
  pc->data = NULL;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode view(PC pc, PetscViewer viewer) {
  PetscFunctionBegin;
  BlockJacobi *jac   = (BlockJacobi *)pc->data;
  PetscBool    ascii = PETSC_FALSE;
  PetscCall(PetscObjectTypeCompare((PetscObject)viewer, PETSCVIEWERASCII, &ascii));
  if (ascii) {
    if (jac->matrix_apply != NULL) {
      PetscCall(PetscViewerASCIIPrintf(viewer, "  point-block size %d, applied by the operator\n", (int)jac->bs));
    } else {
      MatType type = "not set up";
      if (jac->D != NULL) {
        PetscCall(MatGetType(jac->D, &type));
      }
      PetscCall(PetscViewerASCIIPrintf(viewer, "  point-block size %d, applied as a matrix-vector product (%s)\n",
                                       (int)jac->bs, type));
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode create(PC pc) {
  PetscFunctionBegin;
  pc->data = new BlockJacobi;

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
  PetscCall(PetscLogEventRegister("PBJacobiSpMVSetUp", PC_CLASSID, &setup_event));
  PetscFunctionReturn(PETSC_SUCCESS);
}
