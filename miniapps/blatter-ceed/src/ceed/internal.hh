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

#ifndef BLATTER_CEED_INTERNAL_HH
#define BLATTER_CEED_INTERNAL_HH

#include <map>
#include <vector>

#include <ceed.h>

#include "blatter.hh"

/*! Call a libCEED function and convert its error into a PETSc error. */
#define PetscCallCeed(ceed, ...)                                               \
  do {                                                                         \
    int ceed_ierr_ = __VA_ARGS__;                                              \
    if (ceed_ierr_ != CEED_ERROR_SUCCESS) {                                    \
      const char *ceed_message_ = NULL;                                        \
      CeedGetErrorMessage(ceed, &ceed_message_);                               \
      SETERRQ(PETSC_COMM_SELF, PETSC_ERR_LIB, "libCEED: %s", ceed_message_);  \
    }                                                                          \
  } while (0)

/*! libCEED objects and the PETSc vectors used to apply them. */
struct CeedData {
  Ceed ceed = nullptr;

  /*! @name Multigrid levels (see ceed_level())
   *
   * `level` is the number of times the grid of this object was coarsened (0: the grid of
   * the solver). Data of coarser grids are created when the Jacobian is first assembled
   * there, belong to the finest level, and contain what the Jacobian needs
   * (`jacobian_only`). `target` is the matrix the Jacobian is assembled into (levels > 0:
   * it belongs to the multigrid preconditioner).
   */
  ///@{
  PetscInt                       level         = 0;
  bool                           jacobian_only = false;
  Mat                            target        = nullptr;
  std::map<PetscInt, CeedData *> coarse;
  //! wall clock time spent setting up coarse levels
  double coarse_setup_time = 0.0;
  ///@}

  //! number of nodes in a local (ghosted) vector
  PetscInt n_nodes = 0;

  //! numbers of elements and faces owned by this rank
  PetscInt n_elements = 0, n_basal = 0, n_top = 0, n_lateral = 0;
  //! faces that use the 10x10 quadrature (not counted above)
  PetscInt n_basal_margin = 0, n_lateral_margin = 0;

  /*! Wall clock time (seconds) spent in parts of ceed_setup(). On GPUs kernels run
   *  asynchronously, so a part may include work started by the previous one; the total
   *  is right.
   */
  enum SetupPart { SETUP_BC = 0, SETUP_LISTS, SETUP_GEOMETRY, SETUP_VOLUME, SETUP_BASAL, SETUP_LOADS, SETUP_COO, SETUP_N };
  double setup_time[SETUP_N] = { 0, 0, 0, 0, 0, 0, 0 };

  //! parameters of pointwise physics
  CeedQFunctionContext context = nullptr;

  //! residual: volume + basal sliding (null if this rank owns no elements)
  CeedOperator op_residual = nullptr;
  //! linearization of the residual at `state`
  CeedOperator op_jacobian = nullptr;
  //! context field used to switch between Newton and Picard linearizations
  CeedContextFieldLabel newton_label = nullptr;
  //! true if `op_jacobian` was applied since it was last assembled (see ceed_jacobian())
  bool jacobian_applied = false;
  // id of the last matrix whose host copy was updated (see -coo_sync_host_once)
  PetscObjectId synced_matrix = 0;

  //! wrappers of PETSc local vectors (input and output of an operator)
  CeedVector x = nullptr, y = nullptr;
  //! the state the Jacobian is linearized at (a local vector with boundary conditions applied)
  CeedVector state = nullptr;

  //! PETSc work vectors
  Vec X_local = nullptr, Y_local = nullptr, work = nullptr;

  /*! @name Dirichlet boundary conditions and ice-free nodes
   *
   * `mask` is 1 at "free" nodes and 0 at nodes where the solution is prescribed,
   * `not_mask` is its complement, `bc` contains prescribed values (zero at free nodes).
   */
  ///@{
  Vec mask = nullptr, not_mask = nullptr, bc = nullptr;
  Vec mask_local = nullptr, bc_local = nullptr;
  ///@}

  //! the part of the residual that does not depend on the solution (global)
  Vec load = nullptr;

  /*! @name Jacobian assembly in the COO format */
  ///@{
  //! number of entries produced by libCEED and the total (includes the diagonal at prescribed nodes)
  PetscCount            coo_ceed_size = 0, coo_size = 0;
  std::vector<PetscInt> coo_i, coo_j;
  //! identifies the sparsity pattern: a hash of element lists and of the set of
  //! prescribed nodes (see -keep_matrix)
  PetscInt64 pattern_signature = 0;
  //! true if the matrix created by the previous ceed_setup() has the same pattern and
  //! is used again
  bool pattern_kept = false;
  //! values; `coo_ones` is zero except for ones on the diagonal at prescribed nodes
  CeedVector coo_values = nullptr, coo_ones = nullptr;

  /*! @name -fixed_matrix: a matrix with the pattern of the whole grid (see setup_coo_fixed()) */
  ///@{
  bool fixed = false;
  //! values in the layout of the fixed pattern
  CeedVector coo_full = nullptr;
  //! the diagonal: 1 at prescribed nodes, 0 elsewhere
  CeedVector diag_values = nullptr;
  //! zeros in rows and columns of prescribed nodes that belong to elements (if there are any)
  CeedVector coo_factor = nullptr;
  //! from values computed by libCEED (`gather`, then `scatter`) and from the diagonal
  //! (`diag_scatter`) to the fixed pattern; `coo_blocks` is the vector in between
  CeedElemRestriction gather = nullptr, scatter = nullptr, diag_scatter = nullptr;
  CeedVector          coo_blocks = nullptr;
  ///@}
  ///@}
};

/*! What -keep_matrix keeps from one ceed_setup() to the next: the assembled Jacobian and
 *  what identifies its sparsity pattern.
 *
 * The COO pattern (the list of entries libCEED computes, in the order it computes them)
 * is determined by the lists of elements and faces in operators and by the set of
 * prescribed nodes. If these did not change since the previous setup, then
 * CeedOperatorLinearAssembleSymbolic(), DMCreateMatrix() and MatSetPreallocationCOO() can
 * be skipped.
 */
struct KeptMatrix {
  Mat        J             = nullptr;
  PetscInt64 signature     = 0;
  PetscCount coo_ceed_size = 0, coo_size = 0;
};
//! the matrix kept for a multigrid level (0: the finest)
KeptMatrix &kept_matrix(PetscInt level);
//! forget kept matrices
PetscErrorCode kept_matrices_destroy();

inline CeedMemType ceed_mem_type(PetscMemType mem_type) {
  return PetscMemTypeDevice(mem_type) ? CEED_MEM_DEVICE : CEED_MEM_HOST;
}

/* setup.cc */
PetscErrorCode ceed_init(const char *resource, Ceed *ceed);
PetscErrorCode ceed_apply(CeedData *data, CeedOperator op, Vec X_local, Vec Y_local);
PetscErrorCode ceed_apply_bc(BlatterApp *app, Vec X, Vec X_local);
/*! Get libCEED data for the grid `da` of a multigrid level, creating them if necessary.
 *  `J` is the matrix the Jacobian is going to be assembled into. */
PetscErrorCode ceed_level(BlatterApp *app, DM da, Mat J, CeedData **result);

/*! Makes `app` refer to the grid and the data of a multigrid level while in scope. */
class LevelScope {
public:
  LevelScope(BlatterApp *app, DM da, CeedData *data) : m_app(app), m_da(app->da), m_data(app->ceed) {
    app->da   = da;
    app->ceed = data;
  }
  ~LevelScope() {
    m_app->da   = m_da;
    m_app->ceed = m_data;
  }

private:
  BlatterApp *m_app;
  DM          m_da;
  CeedData   *m_data;
};

#endif /* BLATTER_CEED_INTERNAL_HH */
