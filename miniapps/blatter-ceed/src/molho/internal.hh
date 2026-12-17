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

/* MOLHO: libCEED objects and the table of QFunctions. */

#ifndef MOLHO_INTERNAL_HH
#define MOLHO_INTERNAL_HH

#include <vector>

#include <ceed.h>

#include "ceed/qfunctions.h"

#ifndef MOLHO_QDATA_SIZE
#define MOLHO_QDATA_SIZE 10 /* see ceed/qfunctions/molho.h */
#endif
#include "molho/molho.hh"

extern "C" {
extern const BlatterQFunction molho_qf_setup, molho_qf_coordinates, molho_qf_residual, molho_qf_jacobian,
    molho_qf_driving_stress, molho_qf_rock_clip, molho_qf_source, molho_qf_invert_blocks, molho_qf_apply_blocks;
}

/*! libCEED objects and the PETSc vectors used to apply them (see CeedData in ceed/internal.hh). */
struct MolhoCeed {
  Ceed ceed = nullptr;

  //! number of nodes in a local (ghosted) vector
  PetscInt n_nodes = 0;
  //! number of elements owned by this rank
  PetscInt n_elements = 0;

  //! parameters of pointwise physics
  CeedQFunctionContext context = nullptr;

  //! the residual (null if this rank owns no elements) and its linearization at `state`
  CeedOperator op_residual = nullptr, op_jacobian = nullptr;
  //! context field used to switch between Newton and Picard linearizations
  CeedContextFieldLabel newton_label = nullptr;
  //! true if `op_jacobian` was applied since it was last assembled
  bool jacobian_applied = false;

  //! wrappers of PETSc local vectors (input and output of an operator)
  CeedVector x = nullptr, y = nullptr;
  //! the state the Jacobian is linearized at (a local vector with prescribed values)
  CeedVector state = nullptr;

  //! PETSc work vectors
  Vec X_local = nullptr, Y_local = nullptr, work = nullptr;

  //! the part of the residual that does not depend on the solution (global)
  Vec load = nullptr;

  /*! @name Jacobian assembly in the COO format */
  ///@{
  //! number of entries produced by libCEED and the total (includes the diagonal at
  //! prescribed degrees of freedom)
  PetscCount            coo_ceed_size = 0, coo_size = 0;
  std::vector<PetscInt> coo_i, coo_j;
  //! values; `coo_ones` is zero except for the diagonal at prescribed degrees of freedom
  //! (MolhoApp::prescribed_scale)
  CeedVector coo_values = nullptr, coo_ones = nullptr;
  //! true if the sparsity pattern was computed (it is needed by assembled matrices only)
  bool coo_ready = false;
  ///@}

  /*! @name Diagonal blocks of the Jacobian (matrix-free levels, see
   *  molho_ceed_diagonal_blocks())
   */
  ///@{
  //! a grid with 16 values per node
  DM da_b = nullptr;
  //! blocks: a local vector (written by libCEED) and a global one
  Vec B_local = nullptr, B = nullptr;
  //! prescribed degrees of freedom: blocks are multiplied by `B_mask`, then `B_ones` is added
  Vec B_mask = nullptr, B_ones = nullptr;
  //! wrapper of `B_local`
  CeedVector blocks = nullptr;
  ///@}

  /*! @name Point-block Jacobi without a matrix and without the host (matrix-free levels,
   *  see molho_ceed_smoother_setup())
   *
   * Diagonal blocks come from 16 applications of the Jacobian to "coloured" vectors;
   * libCEED operators with one "element" per node invert the blocks and multiply by them.
   */
  ///@{
  //! true if set up; `probing_available` is false if the grid cannot be coloured
  bool probing_ready = false, probing_available = false;
  //! local vectors: 1 at nodes of one of 4 colours; 1 in one of 4 components
  Vec color[4] = {}, component[4] = {};
  //! local work vector
  Vec Z_local = nullptr;
  //! global vectors: columns of diagonal blocks; prescribed degrees of freedom (columns
  //! are multiplied by `Z_mask`, then `Z_ones` is added)
  Vec Z[4] = {}, Z_mask[4] = {}, Z_ones[4] = {};
  //! wrappers of `Z`; inverses of diagonal blocks; wrappers of arguments of the
  //! preconditioner
  CeedVector z[4] = {}, inverse = nullptr, gx = nullptr, gy = nullptr;
  CeedOperator op_invert = nullptr, op_apply_blocks = nullptr;
  ///@}
};

#endif /* MOLHO_INTERNAL_HH */
