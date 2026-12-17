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

/* MOLHO: libCEED operators.
 *
 * The same design as the Blatter port (ceed/setup.cc, ceed/mat.cc), reduced to what a 2D
 * problem on a fixed set of elements needs (ice margins are handled by solving on the
 * whole grid, see molho-common.h): one element restriction (Q1 quadrilaterals), one
 * residual operator and its linearization, a load vector (the driving stress or the source
 * term of a manufactured solution), and the Jacobian assembled in the COO format.
 *
 * All L-vectors use the numbering of nodes of a DMDA local (ghosted) vector.
 *
 * Coarse levels of geometric multigrid (levels.cc) have their own MolhoApp and MolhoCeed
 * with the Jacobian operator only. A Jacobian is either assembled or applied matrix-free;
 * in the second case smoothers get its diagonal blocks from libCEED
 * (molho_ceed_diagonal_blocks()), so no matrix is needed.
 */

#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "ceed/internal.hh"
#include "molho/internal.hh"

namespace {

/*! Layout of the "geometry" L-vector: nodal coordinates and nodal inputs. */
enum GeometryField { G_X = 0, G_Y, G_SURFACE, G_THICKNESS, G_HARDNESS, G_TAUC, G_SPRING, G_SIZE };

/*! Number of quadrature points in an element: 2x2 Gauss, as in PISM's SSAFEM. */
const CeedInt Q_element = 4;

PetscErrorCode create_restriction(Ceed ceed, const std::vector<CeedInt> &nodes, CeedInt n_comp, CeedInt dofs_per_node,
                                  CeedInt first, PetscInt n_nodes, CeedElemRestriction *result) {
  PetscFunctionBeginUser;
  std::vector<CeedInt> offsets(nodes.size());
  for (size_t k = 0; k < nodes.size(); ++k) {
    offsets[k] = nodes[k] * dofs_per_node + first;
  }
  PetscCallCeed(ceed, CeedElemRestrictionCreate(ceed, (CeedInt)(nodes.size() / 4), 4, n_comp, 1,
                                                (CeedSize)n_nodes * dofs_per_node, CEED_MEM_HOST, CEED_COPY_VALUES,
                                                offsets.data(), result));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Restriction for data at quadrature points: the value of the component c at the point q
 *  of the element e is at (e * Q + q) * n_comp + c.
 */
PetscErrorCode create_strided_restriction(Ceed ceed, CeedInt n_elements, CeedInt n_comp, CeedElemRestriction *result) {
  PetscFunctionBeginUser;
  const CeedInt strides[3] = { n_comp, 1, Q_element * n_comp };
  PetscCallCeed(ceed, CeedElemRestrictionCreateStrided(ceed, n_elements, Q_element, n_comp,
                                                       (CeedSize)n_elements * Q_element * n_comp, strides, result));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode create_qfunction(Ceed ceed, const BlatterQFunction &f, CeedQFunctionContext context,
                                CeedQFunction *result) {
  PetscFunctionBeginUser;
  PetscCallCeed(ceed, CeedQFunctionCreateInterior(ceed, 1, f.function, f.source, result));
  if (context != nullptr) {
    PetscCallCeed(ceed, CeedQFunctionSetContext(*result, context));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Nodes of elements owned by this rank: an element belongs to the rank that owns its
 *  "lower left" node. Nodes are listed in the tensor-product order used by libCEED.
 */
PetscErrorCode create_element_list(MolhoApp *app, std::vector<CeedInt> &result) {
  PetscFunctionBeginUser;
  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));

  auto node = [&info](PetscInt i, PetscInt j) { return (CeedInt)((j - info.gys) * info.gxm + (i - info.gxs)); };

  result.clear();
  for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
    for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
      // no element to the right of (above) the last node in a non-periodic direction
      if (i + 1 >= info.gxs + info.gxm or j + 1 >= info.gys + info.gym) {
        continue;
      }
      result.push_back(node(i, j));
      result.push_back(node(i + 1, j));
      result.push_back(node(i, j + 1));
      result.push_back(node(i + 1, j + 1));
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create the L-vector with nodal coordinates and nodal inputs. */
PetscErrorCode create_geometry(MolhoApp *app, CeedVector *result) {
  PetscFunctionBeginUser;
  MolhoCeed    *d = app->ceed;
  const Config &c = app->config;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));

  PetscCallCeed(d->ceed, CeedVectorCreate(d->ceed, (CeedSize)d->n_nodes * G_SIZE, result));

  MolhoParameters **P;
  CeedScalar       *g;
  PetscCall(DMDAVecGetArray(app->da_p, app->P_local, &P));
  PetscCallCeed(d->ceed, CeedVectorGetArrayWrite(*result, CEED_MEM_HOST, &g));
  for (PetscInt j = info.gys; j < info.gys + info.gym; j++) {
    for (PetscInt i = info.gxs; i < info.gxs + info.gxm; i++) {
      CeedScalar *node = g + G_SIZE * ((j - info.gys) * info.gxm + (i - info.gxs));

      node[G_X]         = c.x_min + i * c.dx;
      node[G_Y]         = c.y_min + j * c.dy;
      node[G_SURFACE]   = P[j][i].surface;
      node[G_THICKNESS] = P[j][i].thickness;
      node[G_HARDNESS]  = P[j][i].hardness;
      node[G_TAUC]      = P[j][i].tauc;
      node[G_SPRING]    = P[j][i].spring;
    }
  }
  PetscCallCeed(d->ceed, CeedVectorRestoreArray(*result, &g));
  PetscCall(DMDAVecRestoreArray(app->da_p, app->P_local, &P));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create the residual operator, its linearization and the load vector. On coarse levels
 *  (`load` is null): the linearization only.
 */
PetscErrorCode setup_operators(MolhoApp *app, const std::vector<CeedInt> &elements, CeedVector geometry,
                               CeedVector load) {
  PetscFunctionBeginUser;

  MolhoCeed *d    = app->ceed;
  Ceed       ceed = d->ceed;
  CeedInt    n    = (CeedInt)(elements.size() / 4);

  const bool jacobian_only = (load == nullptr);

  CeedElemRestriction restr_u, restr_x, restr_s, restr_fields, restr_qdata;
  CeedBasis           basis_u, basis_x, basis_s, basis_fields;
  CeedVector          qdata;

  PetscCall(create_restriction(ceed, elements, 4, 4, 0, d->n_nodes, &restr_u));
  PetscCall(create_restriction(ceed, elements, 2, G_SIZE, G_X, d->n_nodes, &restr_x));
  PetscCall(create_restriction(ceed, elements, 1, G_SIZE, G_SURFACE, d->n_nodes, &restr_s));
  PetscCall(create_restriction(ceed, elements, 4, G_SIZE, G_THICKNESS, d->n_nodes, &restr_fields));
  PetscCall(create_strided_restriction(ceed, n, MOLHO_QDATA_SIZE, &restr_qdata));

  // Q1 elements with the 2x2 Gaussian quadrature
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 2, 4, 2, 2, CEED_GAUSS, &basis_u));
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 2, 2, 2, 2, CEED_GAUSS, &basis_x));
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 2, 1, 2, 2, CEED_GAUSS, &basis_s));
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 2, 4, 2, 2, CEED_GAUSS, &basis_fields));

  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_element * MOLHO_QDATA_SIZE, &qdata));

  // quadrature data
  {
    CeedQFunction qf;
    CeedOperator  op;
    PetscCall(create_qfunction(ceed, molho_qf_setup, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "dx", 2 * 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "weight", 1, CEED_EVAL_WEIGHT));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "fields", 4, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "qdata", MOLHO_QDATA_SIZE, CEED_EVAL_NONE));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "dx", restr_x, basis_x, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "weight", CEED_ELEMRESTRICTION_NONE, basis_x, CEED_VECTOR_NONE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "fields", restr_fields, basis_fields, geometry));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApply(op, geometry, qdata, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // residual
  if (not jacobian_only) {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, molho_qf_residual, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "u", 4, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "du", 4 * 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", MOLHO_QDATA_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 4, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "dv", 4 * 2, CEED_EVAL_GRAD));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &d->op_residual));
    PetscCallCeed(ceed, CeedOperatorSetName(d->op_residual, "MOLHO residual"));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_residual, "u", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_residual, "du", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_residual, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_residual, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_residual, "dv", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // Jacobian: the current state is a passive input
  {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, molho_qf_jacobian, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "du", 4, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "ddu", 4 * 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "u", 4, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "gu", 4 * 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", MOLHO_QDATA_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "dv", 4, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "ddv", 4 * 2, CEED_EVAL_GRAD));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &d->op_jacobian));
    PetscCallCeed(ceed, CeedOperatorSetName(d->op_jacobian, "MOLHO Jacobian"));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "du", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "ddu", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "u", restr_u, basis_u, d->state));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "gu", restr_u, basis_u, d->state));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "dv", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_jacobian, "ddv", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));

    PetscCallCeed(ceed, CeedOperatorGetContextFieldLabel(d->op_jacobian, "newton", &d->newton_label));
  }

  // load: the driving stress
  if (not jacobian_only) {
    CeedQFunction qf;
    CeedOperator  op;
    PetscCall(create_qfunction(ceed, molho_qf_driving_stress, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "ds", 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", MOLHO_QDATA_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 4, CEED_EVAL_INTERP));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "ds", restr_s, basis_s, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApplyAdd(op, geometry, load, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // load: "rock cannot push ice", a correction of the driving stress (molho_rock_clip()).
  // The corrections of an element are its own (two components at each of its four
  // nodes), so they are in a vector with a strided restriction: a field that is not
  // continuous across elements. They are computed on the host, once per geometry.
  if (not jacobian_only and app->rock_clip >= 0.0) {
    std::vector<CeedScalar> c((size_t)n * 4 * 2, 0.0);
    bool                    clipped = false;
    {
      // the order of nodes in create_element_list()
      const int         i_offset[4] = { 0, 1, 0, 1 }, j_offset[4] = { 0, 0, 1, 1 };
      const CeedScalar *g;
      PetscCallCeed(ceed, CeedVectorGetArrayRead(geometry, CEED_MEM_HOST, &g));
      for (CeedInt e = 0; e < n; ++e) {
        double s[4], H[4], cx[4], cy[4];
        for (int k = 0; k < 4; ++k) {
          const CeedScalar *node = g + (size_t)G_SIZE * elements[4 * e + k];
          s[k]                   = node[G_SURFACE];
          H[k]                   = node[G_THICKNESS];
        }
        if (molho_rock_clip(app->rock_clip, s, H, i_offset, j_offset, cx, cy)) {
          clipped = true;
          for (int k = 0; k < 4; ++k) {
            c[(4 * e + k) * 2 + 0] = cx[k];
            c[(4 * e + k) * 2 + 1] = cy[k];
          }
        }
      }
      PetscCallCeed(ceed, CeedVectorRestoreArrayRead(geometry, &g));
    }

    if (clipped) {
      CeedVector          corrections;
      CeedElemRestriction restr_c;
      CeedQFunction       qf;
      CeedOperator        op;

      // 4 nodes per element, as many as it has quadrature points
      PetscCall(create_strided_restriction(ceed, n, 2, &restr_c));
      PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)c.size(), &corrections));
      PetscCallCeed(ceed, CeedVectorSetArray(corrections, CEED_MEM_HOST, CEED_COPY_VALUES, c.data()));

      PetscCall(create_qfunction(ceed, molho_qf_rock_clip, d->context, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "dc", 2 * 2, CEED_EVAL_GRAD));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", MOLHO_QDATA_SIZE, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 4, CEED_EVAL_INTERP));

      PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "dc", restr_c, basis_x, CEED_VECTOR_ACTIVE));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));

      PetscCallCeed(ceed, CeedOperatorApplyAdd(op, corrections, load, CEED_REQUEST_IMMEDIATE));

      PetscCallCeed(ceed, CeedOperatorDestroy(&op));
      PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
      PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_c));
      PetscCallCeed(ceed, CeedVectorDestroy(&corrections));
    }
  }

  // load: the source term of a manufactured solution, evaluated at quadrature points on
  // the host and passed to libCEED as data
  if (not jacobian_only and app->problem->has_source) {
    CeedElemRestriction restr_xq, restr_F;
    CeedVector          xq, F;

    PetscCall(create_strided_restriction(ceed, n, 2, &restr_xq));
    PetscCall(create_strided_restriction(ceed, n, 4, &restr_F));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_element * 2, &xq));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_element * 4, &F));

    // coordinates of quadrature points
    {
      CeedQFunction qf;
      CeedOperator  op;
      PetscCall(create_qfunction(ceed, molho_qf_coordinates, nullptr, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "x", 2, CEED_EVAL_INTERP));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "xq", 2, CEED_EVAL_NONE));

      PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "x", restr_x, basis_x, CEED_VECTOR_ACTIVE));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "xq", restr_xq, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

      PetscCallCeed(ceed, CeedOperatorApply(op, geometry, xq, CEED_REQUEST_IMMEDIATE));

      PetscCallCeed(ceed, CeedOperatorDestroy(&op));
      PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
    }

    {
      const CeedScalar *x;
      CeedScalar       *f;
      PetscCallCeed(ceed, CeedVectorGetArrayRead(xq, CEED_MEM_HOST, &x));
      PetscCallCeed(ceed, CeedVectorGetArrayWrite(F, CEED_MEM_HOST, &f));
      for (CeedSize p = 0; p < (CeedSize)n * Q_element; ++p) {
        app->problem->source(x[2 * p + 0], x[2 * p + 1], f + 4 * p);
      }
      PetscCallCeed(ceed, CeedVectorRestoreArray(F, &f));
      PetscCallCeed(ceed, CeedVectorRestoreArrayRead(xq, &x));
    }

    {
      CeedQFunction qf;
      CeedOperator  op;
      PetscCall(create_qfunction(ceed, molho_qf_source, nullptr, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "F", 4, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", MOLHO_QDATA_SIZE, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 4, CEED_EVAL_INTERP));

      PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "F", restr_F, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));

      PetscCallCeed(ceed, CeedOperatorApplyAdd(op, F, load, CEED_REQUEST_IMMEDIATE));

      PetscCallCeed(ceed, CeedOperatorDestroy(&op));
      PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
    }

    PetscCallCeed(ceed, CeedVectorDestroy(&xq));
    PetscCallCeed(ceed, CeedVectorDestroy(&F));
    PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_xq));
    PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_F));
  }

  // operators keep references to everything they need
  PetscCallCeed(ceed, CeedVectorDestroy(&qdata));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_u));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_x));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_s));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_fields));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_u));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_x));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_s));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_fields));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_qdata));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Compute the sparsity pattern of the Jacobian in the COO format (see setup_coo() in
 *  ceed/setup.cc): entries of element matrices, without rows and columns of prescribed
 *  degrees of freedom, followed by the diagonal at prescribed degrees of freedom.
 */
PetscErrorCode setup_coo(MolhoApp *app) {
  PetscFunctionBeginUser;

  MolhoCeed *d    = app->ceed;
  Ceed       ceed = d->ceed;

  if (d->coo_ready) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  d->coo_ready = true;

  ISLocalToGlobalMapping ltog;
  PetscCall(DMGetLocalToGlobalMapping(app->da, &ltog));

  const PetscScalar *mask;
  PetscCall(VecGetArrayRead(app->mask_local, &mask));

  if (d->op_jacobian != nullptr) {
    CeedSize n_entries = 0;
    CeedInt *rows = nullptr, *cols = nullptr;
    PetscCallCeed(ceed, CeedOperatorLinearAssembleSymbolic(d->op_jacobian, &n_entries, &rows, &cols));

    d->coo_ceed_size = (PetscCount)n_entries;
    d->coo_i.resize(n_entries);
    d->coo_j.resize(n_entries);

    for (CeedSize k = 0; k < n_entries; ++k) {
      d->coo_i[k] = rows[k];
      d->coo_j[k] = cols[k];
    }
    PetscCall(ISLocalToGlobalMappingApply(ltog, (PetscInt)n_entries, d->coo_i.data(), d->coo_i.data()));
    PetscCall(ISLocalToGlobalMappingApply(ltog, (PetscInt)n_entries, d->coo_j.data(), d->coo_j.data()));

    for (CeedSize k = 0; k < n_entries; ++k) {
      if (mask[rows[k]] == 0.0 or mask[cols[k]] == 0.0) {
        d->coo_i[k] = -1;
        d->coo_j[k] = -1;
      }
    }

    free(rows);
    free(cols);
  }

  // the diagonal at prescribed degrees of freedom owned by this rank
  {
    DMDALocalInfo info;
    PetscCall(DMDAGetLocalInfo(app->da, &info));

    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        for (PetscInt c = 0; c < 4; ++c) {
          PetscInt local = 4 * ((j - info.gys) * info.gxm + (i - info.gxs)) + c;
          if (mask[local] == 0.0) {
            PetscInt global;
            PetscCall(ISLocalToGlobalMappingApply(ltog, 1, &local, &global));
            d->coo_i.push_back(global);
            d->coo_j.push_back(global);
          }
        }
      }
    }
  }
  PetscCall(VecRestoreArrayRead(app->mask_local, &mask));

  d->coo_size = (PetscCount)d->coo_i.size();

  // CeedVector does not allow zero length
  CeedSize length = std::max((CeedSize)d->coo_size, (CeedSize)1);
  PetscCallCeed(ceed, CeedVectorCreate(ceed, length, &d->coo_values));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, length, &d->coo_ones));
  {
    CeedScalar *ones;
    PetscCallCeed(ceed, CeedVectorSetValue(d->coo_ones, 0.0));
    PetscCallCeed(ceed, CeedVectorGetArray(d->coo_ones, CEED_MEM_HOST, &ones));
    for (PetscCount k = d->coo_ceed_size; k < d->coo_size; ++k) {
      ones[k] = app->prescribed_scale;
    }
    PetscCallCeed(ceed, CeedVectorRestoreArray(d->coo_ones, &ones));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Apply a libCEED operator to a PETSc local vector. Vectors can be on a GPU. */
PetscErrorCode apply(MolhoCeed *d, CeedOperator op, Vec X_local, Vec Y_local) {
  PetscFunctionBeginUser;
  PetscMemType       x_mem_type, y_mem_type;
  const PetscScalar *x;
  PetscScalar       *y;

  PetscCall(VecGetArrayReadAndMemType(X_local, &x, &x_mem_type));
  PetscCall(VecGetArrayWriteAndMemType(Y_local, &y, &y_mem_type));

  PetscCallCeed(d->ceed, CeedVectorSetArray(d->x, ceed_mem_type(x_mem_type), CEED_USE_POINTER, (CeedScalar *)x));
  PetscCallCeed(d->ceed, CeedVectorSetArray(d->y, ceed_mem_type(y_mem_type), CEED_USE_POINTER, y));

  PetscCallCeed(d->ceed, CeedOperatorApply(op, d->x, d->y, CEED_REQUEST_IMMEDIATE));

  PetscCallCeed(d->ceed, CeedVectorTakeArray(d->x, ceed_mem_type(x_mem_type), NULL));
  PetscCallCeed(d->ceed, CeedVectorTakeArray(d->y, ceed_mem_type(y_mem_type), NULL));

  PetscCall(VecRestoreArrayReadAndMemType(X_local, &x));
  PetscCall(VecRestoreArrayWriteAndMemType(Y_local, &y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create a local vector from a global one, replacing prescribed values. */
PetscErrorCode apply_bc(MolhoApp *app, Vec X, Vec X_local) {
  PetscFunctionBeginUser;
  PetscCall(DMGlobalToLocal(app->da, X, INSERT_VALUES, X_local));
  PetscCall(VecPointwiseMult(X_local, X_local, app->mask_local));
  PetscCall(VecAXPY(X_local, 1.0, app->bc_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Matrix-free action of the Jacobian. */
PetscErrorCode mult(Mat A, Vec dX, Vec Y) {
  PetscFunctionBeginUser;

  MolhoApp *app;
  PetscCall(MatShellGetContext(A, &app));
  MolhoCeed *d = app->ceed;

  PetscCall(DMGlobalToLocal(app->da, dX, INSERT_VALUES, d->X_local));
  PetscCall(VecPointwiseMult(d->X_local, d->X_local, app->mask_local));

  if (d->op_jacobian != nullptr) {
    PetscCall(apply(d, d->op_jacobian, d->X_local, d->Y_local));
    d->jacobian_applied = true;
  } else {
    PetscCall(VecZeroEntries(d->Y_local));
  }

  PetscCall(VecZeroEntries(Y));
  PetscCall(DMLocalToGlobal(app->da, d->Y_local, ADD_VALUES, Y));
  PetscCall(VecPointwiseMult(Y, Y, app->mask));

  // prescribed degrees of freedom
  PetscCall(VecPointwiseMult(d->work, dX, app->not_mask));
  PetscCall(VecAXPY(Y, app->prescribed_scale, d->work));

  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Gives the preconditioner "pbjacobi_spmv" diagonal blocks of a matrix-free Jacobian. */
PetscErrorCode get_blocks(Mat A, Vec *blocks, MatType *type) {
  PetscFunctionBeginUser;
  MolhoApp *app;
  PetscCall(MatShellGetContext(A, &app));
  PetscCall(molho_ceed_diagonal_blocks(app, blocks));
  // the type of an assembled Jacobian on this grid (-molho_dm_mat_type)
  PetscCall(DMGetMatType(app->da, type));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Point-block Jacobi provided by a matrix-free Jacobian (see PBJACOBI_SPMV_SETUP). */
PetscErrorCode smoother_setup(Mat A, PetscBool *done) {
  PetscFunctionBeginUser;
  MolhoApp *app;
  PetscCall(MatShellGetContext(A, &app));
  PetscCall(molho_ceed_smoother_setup(app, done));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode smoother_apply(Mat A, Vec x, Vec y) {
  PetscFunctionBeginUser;
  MolhoApp *app;
  PetscCall(MatShellGetContext(A, &app));
  PetscCall(molho_ceed_smoother_apply(app, x, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Create what molho_ceed_smoother_setup() needs: "colours" of nodes, masks for prescribed
 * degrees of freedom and operators that invert and apply diagonal blocks.
 *
 * Nodes (i, j) get the colour (i mod 2) + 2 (j mod 2), so the four nodes of an element
 * have four different colours. A periodic direction needs an even number of nodes for
 * that (always true for a grid that can be coarsened).
 */
PetscErrorCode setup_probing(MolhoApp *app) {
  PetscFunctionBeginUser;
  MolhoCeed *d    = app->ceed;
  Ceed       ceed = d->ceed;

  d->probing_ready = true;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));

  d->probing_available = not((info.bx == DM_BOUNDARY_PERIODIC and info.mx % 2 != 0) or
                             (info.by == DM_BOUNDARY_PERIODIC and info.my % 2 != 0));
  if (not d->probing_available) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  const PetscInt n_owned = info.xm * info.ym;

  PetscCall(DMCreateLocalVector(app->da, &d->Z_local));
  for (int k = 0; k < 4; ++k) {
    PetscCall(VecDuplicate(d->Z_local, &d->color[k]));
    PetscCall(VecDuplicate(d->Z_local, &d->component[k]));
    PetscCall(DMCreateGlobalVector(app->da, &d->Z[k]));
    PetscCall(VecDuplicate(d->Z[k], &d->Z_mask[k]));
    PetscCall(VecDuplicate(d->Z[k], &d->Z_ones[k]));
  }

  // colours and components: local vectors, including ghosts
  for (int k = 0; k < 4; ++k) {
    PetscScalar ***color, ***component;
    PetscCall(DMDAVecGetArrayDOFWrite(app->da, d->color[k], &color));
    PetscCall(DMDAVecGetArrayDOFWrite(app->da, d->component[k], &component));
    for (PetscInt j = info.gys; j < info.gys + info.gym; ++j) {
      for (PetscInt i = info.gxs; i < info.gxs + info.gxm; ++i) {
        // ghosts of periodic grids have indices -1 and M
        const int c = (int)(((i % 2) + 2) % 2 + 2 * (((j % 2) + 2) % 2));
        for (int r = 0; r < 4; ++r) {
          color[j][i][r]     = (c == k) ? 1.0 : 0.0;
          component[j][i][r] = (r == k) ? 1.0 : 0.0;
        }
      }
    }
    PetscCall(DMDAVecRestoreArrayDOFWrite(app->da, d->color[k], &color));
    PetscCall(DMDAVecRestoreArrayDOFWrite(app->da, d->component[k], &component));
  }

  // prescribed degrees of freedom: the entry (r, c) of a block is multiplied by
  // mask(r) * mask(c); diagonal entries of prescribed ones are set to the scaling factor
  {
    const PetscScalar *mask;
    PetscCall(VecGetArrayRead(app->mask, &mask));
    for (int c = 0; c < 4; ++c) {
      PetscScalar *z_mask, *z_ones;
      PetscCall(VecGetArrayWrite(d->Z_mask[c], &z_mask));
      PetscCall(VecGetArrayWrite(d->Z_ones[c], &z_ones));
      for (PetscInt node = 0; node < n_owned; ++node) {
        for (int r = 0; r < 4; ++r) {
          const PetscScalar m_r = mask[node * 4 + r], m_c = mask[node * 4 + c];
          z_mask[node * 4 + r] = m_r * m_c;
          z_ones[node * 4 + r] = (r == c) ? app->prescribed_scale * (1.0 - m_r) : 0.0;
        }
      }
      PetscCall(VecRestoreArrayWrite(d->Z_mask[c], &z_mask));
      PetscCall(VecRestoreArrayWrite(d->Z_ones[c], &z_ones));
    }
    PetscCall(VecRestoreArrayRead(app->mask, &mask));
  }

  if (n_owned == 0) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  // Operators acting on arrays of *global* vectors: one "element" with one node and one
  // "quadrature point" per node owned by this rank.
  const CeedSize size_4 = (CeedSize)4 * n_owned, size_16 = (CeedSize)16 * n_owned;
  for (int k = 0; k < 4; ++k) {
    PetscCallCeed(ceed, CeedVectorCreate(ceed, size_4, &d->z[k]));
  }
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size_4, &d->gx));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size_4, &d->gy));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size_16, &d->inverse));
  PetscCallCeed(ceed, CeedVectorSetValue(d->inverse, 0.0));

  CeedElemRestriction restr_4, restr_16;
  {
    const CeedInt strides_4[3] = { 4, 1, 4 }, strides_16[3] = { 16, 1, 16 };
    PetscCallCeed(ceed, CeedElemRestrictionCreateStrided(ceed, (CeedInt)n_owned, 1, 4, size_4, strides_4, &restr_4));
    PetscCallCeed(ceed,
                  CeedElemRestrictionCreateStrided(ceed, (CeedInt)n_owned, 1, 16, size_16, strides_16, &restr_16));
  }

  {
    const char   *names[4] = { "c0", "c1", "c2", "c3" };
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, molho_qf_invert_blocks, nullptr, &qf));
    for (int k = 0; k < 4; ++k) {
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, names[k], 4, CEED_EVAL_NONE));
    }
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "inverse", 16, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &d->op_invert));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_invert, names[0], restr_4, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));
    for (int k = 1; k < 4; ++k) {
      PetscCallCeed(ceed, CeedOperatorSetField(d->op_invert, names[k], restr_4, CEED_BASIS_NONE, d->z[k]));
    }
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_invert, "inverse", restr_16, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, molho_qf_apply_blocks, nullptr, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "x", 4, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "blocks", 16, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "y", 4, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &d->op_apply_blocks));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_apply_blocks, "x", restr_4, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_apply_blocks, "blocks", restr_16, CEED_BASIS_NONE, d->inverse));
    PetscCallCeed(ceed, CeedOperatorSetField(d->op_apply_blocks, "y", restr_4, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_4));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_16));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create libCEED objects for the grid of `app` using the Ceed `ceed`. */
PetscErrorCode setup(MolhoApp *app, Ceed ceed, bool jacobian_only);

} // end of the anonymous namespace

PetscErrorCode molho_ceed_setup(MolhoApp *app, const char *resource) {
  PetscFunctionBeginUser;
  Ceed ceed;
  PetscCall(ceed_init(resource, &ceed));
  PetscCall(setup(app, ceed, false));
  CeedDestroy(&ceed);
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_ceed_setup_level(MolhoApp *app) {
  PetscFunctionBeginUser;
  PetscCheck(app->fine != nullptr and app->fine->ceed != nullptr, app->comm, PETSC_ERR_ARG_WRONG,
             "expected a coarse level of a problem that uses libCEED");
  PetscCall(setup(app, app->fine->ceed->ceed, true));
  PetscFunctionReturn(PETSC_SUCCESS);
}

namespace {

PetscErrorCode setup(MolhoApp *app, Ceed parent, bool jacobian_only) {
  PetscFunctionBeginUser;

  MolhoCeed *d = new MolhoCeed;
  app->ceed    = d;

  PetscCallCeed(parent, CeedReferenceCopy(parent, &d->ceed));
  Ceed ceed = d->ceed;

  {
    DMDALocalInfo info;
    PetscCall(DMDAGetLocalInfo(app->da, &info));
    d->n_nodes = info.gxm * info.gym;
  }

  // parameters of pointwise physics
  {
    const size_t newton = offsetof(MolhoContext, physics) + offsetof(BlatterContext, newton);
    PetscCallCeed(ceed, CeedQFunctionContextCreate(ceed, &d->context));
    PetscCallCeed(ceed, CeedQFunctionContextSetData(d->context, CEED_MEM_HOST, CEED_COPY_VALUES, sizeof(MolhoContext),
                                                    &app->physics));
    PetscCallCeed(ceed, CeedQFunctionContextRegisterDouble(d->context, "newton", newton, 1,
                                                           "1: Newton linearization, 0: Picard"));
  }

  PetscCall(DMCreateLocalVector(app->da, &d->X_local));
  PetscCall(VecDuplicate(d->X_local, &d->Y_local));
  PetscCall(DMCreateGlobalVector(app->da, &d->work));
  PetscCall(VecDuplicate(d->work, &d->load));

  CeedSize size = (CeedSize)4 * d->n_nodes;
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &d->x));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &d->y));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &d->state));
  PetscCallCeed(ceed, CeedVectorSetValue(d->state, 0.0));

  std::vector<CeedInt> elements;
  PetscCall(create_element_list(app, elements));
  d->n_elements = elements.size() / 4;

  CeedVector geometry, load = nullptr;
  PetscCall(create_geometry(app, &geometry));
  if (not jacobian_only) {
    PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &load));
    PetscCallCeed(ceed, CeedVectorSetValue(load, 0.0));
  }

  if (d->n_elements > 0) {
    PetscCall(setup_operators(app, elements, geometry, load));
  }

  // convert the load vector to a PETSc global vector
  if (not jacobian_only) {
    const CeedScalar *from;
    PetscScalar      *to;
    PetscCallCeed(ceed, CeedVectorGetArrayRead(load, CEED_MEM_HOST, &from));
    PetscCall(VecGetArrayWrite(d->Y_local, &to));
    for (CeedSize k = 0; k < size; ++k) {
      to[k] = from[k];
    }
    PetscCall(VecRestoreArrayWrite(d->Y_local, &to));
    PetscCallCeed(ceed, CeedVectorRestoreArrayRead(load, &from));

    PetscCall(VecZeroEntries(d->load));
    PetscCall(DMLocalToGlobal(app->da, d->Y_local, ADD_VALUES, d->load));
  }

  PetscCallCeed(ceed, CeedVectorDestroy(&geometry));
  PetscCallCeed(ceed, CeedVectorDestroy(&load));
  PetscFunctionReturn(PETSC_SUCCESS);
}

} // end of the anonymous namespace

PetscErrorCode molho_ceed_destroy(MolhoApp *app) {
  PetscFunctionBeginUser;
  MolhoCeed *d = app->ceed;
  if (d == nullptr) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  PetscCall(VecDestroy(&d->X_local));
  PetscCall(VecDestroy(&d->Y_local));
  PetscCall(VecDestroy(&d->work));
  PetscCall(VecDestroy(&d->load));
  PetscCall(VecDestroy(&d->B_local));
  PetscCall(VecDestroy(&d->B));
  PetscCall(VecDestroy(&d->B_mask));
  PetscCall(VecDestroy(&d->B_ones));
  PetscCall(DMDestroy(&d->da_b));
  PetscCall(VecDestroy(&d->Z_local));
  for (int k = 0; k < 4; ++k) {
    PetscCall(VecDestroy(&d->color[k]));
    PetscCall(VecDestroy(&d->component[k]));
    PetscCall(VecDestroy(&d->Z[k]));
    PetscCall(VecDestroy(&d->Z_mask[k]));
    PetscCall(VecDestroy(&d->Z_ones[k]));
    CeedVectorDestroy(&d->z[k]);
  }
  CeedVectorDestroy(&d->inverse);
  CeedVectorDestroy(&d->gx);
  CeedVectorDestroy(&d->gy);
  CeedOperatorDestroy(&d->op_invert);
  CeedOperatorDestroy(&d->op_apply_blocks);

  CeedVectorDestroy(&d->blocks);
  CeedVectorDestroy(&d->x);
  CeedVectorDestroy(&d->y);
  CeedVectorDestroy(&d->state);
  CeedVectorDestroy(&d->coo_values);
  CeedVectorDestroy(&d->coo_ones);
  CeedOperatorDestroy(&d->op_residual);
  CeedOperatorDestroy(&d->op_jacobian);
  CeedQFunctionContextDestroy(&d->context);
  CeedDestroy(&d->ceed);

  delete d;
  app->ceed = nullptr;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_ceed_report(MolhoApp *app) {
  PetscFunctionBeginUser;
  MolhoCeed  *d = app->ceed;
  const char *resource;
  PetscCallCeed(d->ceed, CeedGetResource(d->ceed, &resource));

  PetscInt local = d->n_elements, global = 0;
  PetscCallMPI(MPI_Allreduce(&local, &global, 1, MPIU_INT, MPI_SUM, app->comm));
  PetscCall(PetscPrintf(app->comm, "libCEED: %s, %d elements\n", resource, (int)global));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Compute the residual using libCEED.
 *
 *   F = M (A(M x + b) + L) + s (I - M) (x - b)
 *
 * where A is the libCEED operator, L is the load vector, M is the mask (zero at
 * prescribed degrees of freedom), b contains prescribed values and s is a scaling factor
 * (MolhoApp::prescribed_scale).
 */
PetscErrorCode molho_ceed_function(SNES snes, Vec X, Vec F, void *ctx) {
  PetscFunctionBeginUser;

  MolhoApp  *app = (MolhoApp *)ctx;
  MolhoCeed *d   = app->ceed;

  if (snes != NULL) {
    DM da;
    PetscCall(SNESGetDM(snes, &da));
    if (da != app->da) {
      // A coarse grid of geometric multigrid: PETSc evaluates the residual before it asks
      // for the Jacobian (KSPComputeOperators_SNES()) and ignores the result. Jacobians
      // here do not depend on that, so there is nothing to compute.
      PetscCall(VecZeroEntries(F));
      PetscFunctionReturn(PETSC_SUCCESS);
    }
  }

  PetscCall(apply_bc(app, X, d->X_local));

  if (d->op_residual != nullptr) {
    PetscCall(apply(d, d->op_residual, d->X_local, d->Y_local));
  } else {
    PetscCall(VecZeroEntries(d->Y_local));
  }

  PetscCall(VecZeroEntries(F));
  PetscCall(DMLocalToGlobal(app->da, d->Y_local, ADD_VALUES, F));
  PetscCall(VecAXPY(F, 1.0, d->load));
  PetscCall(VecPointwiseMult(F, F, app->mask));

  // prescribed degrees of freedom
  PetscCall(VecWAXPY(d->work, -1.0, app->bc, X));
  PetscCall(VecPointwiseMult(d->work, d->work, app->not_mask));
  PetscCall(VecAXPY(F, app->prescribed_scale, d->work));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_ceed_create_assembled(MolhoApp *app, Mat *J) {
  PetscFunctionBeginUser;
  MolhoCeed *d = app->ceed;

  PetscCall(setup_coo(app));

  // The DMDA gives us the right type (-molho_dm_mat_type), sizes and parallel layout; the
  // sparsity pattern comes from libCEED.
  PetscCall(DMSetMatrixPreallocateSkip(app->da, PETSC_TRUE));
  PetscCall(molho_da_create_matrix(app->da, J));
  PetscCall(DMSetMatrixPreallocateSkip(app->da, PETSC_FALSE));
  {
    // MatSetPreallocationCOO() is allowed to modify its arguments
    std::vector<PetscInt> coo_i = d->coo_i, coo_j = d->coo_j;
    PetscCall(MatSetPreallocationCOO(*J, d->coo_size, coo_i.data(), coo_j.data()));
  }
  PetscCall(MatSetOption(*J, MAT_SYMMETRIC, PETSC_TRUE));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode molho_ceed_create_shell(MolhoApp *app, Mat *A) {
  PetscFunctionBeginUser;
  Vec      X;
  PetscInt n, N;
  VecType  vec_type;
  PetscCall(DMGetGlobalVector(app->da, &X));
  PetscCall(VecGetLocalSize(X, &n));
  PetscCall(VecGetSize(X, &N));
  PetscCall(VecGetType(X, &vec_type));
  PetscCall(DMRestoreGlobalVector(app->da, &X));

  PetscCall(MatCreateShell(app->comm, n, n, N, N, app, A));
  PetscCall(MatShellSetOperation(*A, MATOP_MULT, (void (*)(void))mult));
  PetscCall(MatShellSetVecType(*A, vec_type));
  PetscCall(MatSetDM(*A, app->da));
  // four unknowns per node: used by smoothers (point-block Jacobi)
  PetscCall(MatSetBlockSize(*A, 4));
  PetscCall(MatSetOption(*A, MAT_SYMMETRIC, PETSC_TRUE));
  PetscCall(PetscObjectComposeFunction((PetscObject)*A, PBJACOBI_SPMV_GET_BLOCKS, get_blocks));
  PetscCall(PetscObjectComposeFunction((PetscObject)*A, PBJACOBI_SPMV_SETUP, smoother_setup));
  PetscCall(PetscObjectComposeFunction((PetscObject)*A, PBJACOBI_SPMV_APPLY, smoother_apply));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Create matrices used by the libCEED path on the finest grid. `J` is the matrix used to
 * build the preconditioner: the assembled Jacobian, or (-mg_matrix_free) a matrix-free
 * operator. `A` is either a matrix-free operator (if `matrix_free` is set) or another
 * reference to `J`.
 */
PetscErrorCode molho_ceed_create_matrices(MolhoApp *app, PetscBool matrix_free, Mat *A, Mat *J) {
  PetscFunctionBeginUser;

  if (app->mg_matrix_free) {
    PetscCall(molho_ceed_create_shell(app, J));
  } else {
    PetscCall(molho_ceed_create_assembled(app, J));
  }

  if (matrix_free and not app->mg_matrix_free) {
    PetscCall(molho_ceed_create_shell(app, A));
  } else {
    PetscCall(PetscObjectReference((PetscObject)*J));
    *A = *J;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Diagonal blocks of the Jacobian linearized at the current state (set by
 * molho_ceed_jacobian()), assembled by libCEED: no matrix is needed.
 *
 * With M the mask (zero at prescribed degrees of freedom) and s the scaling factor
 * (MolhoApp::prescribed_scale) the operator is M J M + s (I - M), see mult(); the same is
 * done to each block.
 */
PetscErrorCode molho_ceed_diagonal_blocks(MolhoApp *app, Vec *result) {
  PetscFunctionBeginUser;
  MolhoCeed *d    = app->ceed;
  Ceed       ceed = d->ceed;

  const PetscInt bs = 4, bs2 = bs * bs;

  if (d->da_b == nullptr) {
    VecType type;
    PetscCall(DMGetVecType(app->da, &type));
    PetscCall(DMDACreateCompatibleDMDA(app->da, bs2, &d->da_b));
    PetscCall(DMSetVecType(d->da_b, type));
    PetscCall(DMSetUp(d->da_b));
    PetscCall(DMCreateLocalVector(d->da_b, &d->B_local));
    PetscCall(DMCreateGlobalVector(d->da_b, &d->B));
    PetscCall(VecDuplicate(d->B, &d->B_mask));
    PetscCall(VecDuplicate(d->B, &d->B_ones));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)bs2 * d->n_nodes, &d->blocks));

    // prescribed degrees of freedom
    const PetscScalar *mask;
    PetscScalar       *b_mask, *b_ones;
    PetscInt           n;
    PetscCall(VecGetLocalSize(app->mask, &n));
    PetscCall(VecGetArrayRead(app->mask, &mask));
    PetscCall(VecGetArrayWrite(d->B_mask, &b_mask));
    PetscCall(VecGetArrayWrite(d->B_ones, &b_ones));
    for (PetscInt node = 0; node < n / bs; ++node) {
      for (PetscInt i = 0; i < bs; ++i) {
        for (PetscInt j = 0; j < bs; ++j) {
          const PetscScalar m_i = mask[node * bs + i], m_j = mask[node * bs + j];
          b_mask[node * bs2 + i * bs + j] = m_i * m_j;
          b_ones[node * bs2 + i * bs + j] = (i == j) ? app->prescribed_scale * (1.0 - m_i) : 0.0;
        }
      }
    }
    PetscCall(VecRestoreArrayRead(app->mask, &mask));
    PetscCall(VecRestoreArrayWrite(d->B_mask, &b_mask));
    PetscCall(VecRestoreArrayWrite(d->B_ones, &b_ones));
  }

  if (d->op_jacobian != nullptr) {
    // see the comment about leftover data in molho_ceed_jacobian()
    if (d->jacobian_applied) {
      PetscCall(VecZeroEntries(d->X_local));
      PetscCall(apply(d, d->op_jacobian, d->X_local, d->Y_local));
      d->jacobian_applied = false;
    }

    // libCEED writes to the array of the local vector (on a GPU if the vector is there)
    PetscMemType mem_type;
    PetscScalar *b;
    PetscCall(VecGetArrayWriteAndMemType(d->B_local, &b, &mem_type));
    PetscCallCeed(ceed, CeedVectorSetArray(d->blocks, ceed_mem_type(mem_type), CEED_USE_POINTER, b));
    PetscCallCeed(ceed, CeedOperatorLinearAssemblePointBlockDiagonal(d->op_jacobian, d->blocks,
                                                                     CEED_REQUEST_IMMEDIATE));
    PetscCallCeed(ceed, CeedVectorTakeArray(d->blocks, ceed_mem_type(mem_type), NULL));
    PetscCall(VecRestoreArrayWriteAndMemType(d->B_local, &b));
  } else {
    PetscCall(VecZeroEntries(d->B_local));
  }

  // add contributions of elements owned by other ranks
  PetscCall(VecZeroEntries(d->B));
  PetscCall(DMLocalToGlobal(d->da_b, d->B_local, ADD_VALUES, d->B));

  PetscCall(VecPointwiseMult(d->B, d->B, d->B_mask));
  PetscCall(VecAXPY(d->B, 1.0, d->B_ones));

  *result = d->B;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Point-block Jacobi for the Jacobian linearized at the current state (set by
 * molho_ceed_jacobian()) without a matrix and without work on the host.
 *
 * The four nodes of an element have four different colours (see setup_probing()), so the
 * Jacobian applied to a vector that is 1 in the component c at all nodes of one colour
 * (and 0 elsewhere) gives, at the nodes of that colour, the column c of their diagonal
 * blocks. 16 applications (4 colours, 4 components) give all blocks; libCEED's assembly of
 * the block diagonal costs about as much as a third of an assembly of the whole matrix.
 *
 * Prescribed degrees of freedom are treated as in mult(): with the mask M and the scaling
 * factor s the operator is M J M + s (I - M).
 */
PetscErrorCode molho_ceed_smoother_setup(MolhoApp *app, PetscBool *done) {
  PetscFunctionBeginUser;
  MolhoCeed *d    = app->ceed;
  Ceed       ceed = d->ceed;

  *done = PETSC_FALSE;
  if (not app->probe_blocks) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  if (not d->probing_ready) {
    PetscCall(setup_probing(app));
  }
  if (not d->probing_available) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  // columns of diagonal blocks
  for (int c = 0; c < 4; ++c) {
    PetscCall(VecZeroEntries(d->Z_local));
    if (d->op_jacobian != nullptr) {
      for (int k = 0; k < 4; ++k) {
        PetscCall(VecPointwiseMult(d->X_local, d->color[k], d->component[c]));
        PetscCall(apply(d, d->op_jacobian, d->X_local, d->Y_local));
        PetscCall(VecPointwiseMult(d->Y_local, d->Y_local, d->color[k]));
        PetscCall(VecAXPY(d->Z_local, 1.0, d->Y_local));
      }
      d->jacobian_applied = true;
    }
    // add contributions of elements owned by other ranks
    PetscCall(VecZeroEntries(d->Z[c]));
    PetscCall(DMLocalToGlobal(app->da, d->Z_local, ADD_VALUES, d->Z[c]));
    PetscCall(VecPointwiseMult(d->Z[c], d->Z[c], d->Z_mask[c]));
    PetscCall(VecAXPY(d->Z[c], 1.0, d->Z_ones[c]));
  }

  // invert
  if (d->op_invert != nullptr) {
    PetscMemType       mem_type[4];
    const PetscScalar *z[4];
    for (int k = 0; k < 4; ++k) {
      PetscCall(VecGetArrayReadAndMemType(d->Z[k], &z[k], &mem_type[k]));
      PetscCallCeed(ceed, CeedVectorSetArray(d->z[k], ceed_mem_type(mem_type[k]), CEED_USE_POINTER, (CeedScalar *)z[k]));
    }
    PetscCallCeed(ceed, CeedOperatorApply(d->op_invert, d->z[0], d->inverse, CEED_REQUEST_IMMEDIATE));
    for (int k = 0; k < 4; ++k) {
      PetscCallCeed(ceed, CeedVectorTakeArray(d->z[k], ceed_mem_type(mem_type[k]), NULL));
      PetscCall(VecRestoreArrayReadAndMemType(d->Z[k], &z[k]));
    }

    // a singular block
    CeedScalar norm = 0.0;
    PetscCallCeed(ceed, CeedVectorNorm(d->inverse, CEED_NORM_1, &norm));
    PetscCheck(not PetscIsInfOrNanReal(norm), PETSC_COMM_SELF, PETSC_ERR_MAT_LU_ZRPVT,
               "a singular diagonal block of the Jacobian (level %d)", (int)app->level);
  }

  *done = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Multiply by the inverse of the block diagonal computed by molho_ceed_smoother_setup(). */
PetscErrorCode molho_ceed_smoother_apply(MolhoApp *app, Vec X, Vec Y) {
  PetscFunctionBeginUser;
  MolhoCeed *d = app->ceed;

  if (d->op_apply_blocks == nullptr) {
    // no nodes on this rank
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  PetscMemType       x_mem_type, y_mem_type;
  const PetscScalar *x;
  PetscScalar       *y;

  PetscCall(VecGetArrayReadAndMemType(X, &x, &x_mem_type));
  PetscCall(VecGetArrayWriteAndMemType(Y, &y, &y_mem_type));

  PetscCallCeed(d->ceed, CeedVectorSetArray(d->gx, ceed_mem_type(x_mem_type), CEED_USE_POINTER, (CeedScalar *)x));
  PetscCallCeed(d->ceed, CeedVectorSetArray(d->gy, ceed_mem_type(y_mem_type), CEED_USE_POINTER, y));

  PetscCallCeed(d->ceed, CeedOperatorApply(d->op_apply_blocks, d->gx, d->gy, CEED_REQUEST_IMMEDIATE));

  PetscCallCeed(d->ceed, CeedVectorTakeArray(d->gx, ceed_mem_type(x_mem_type), NULL));
  PetscCallCeed(d->ceed, CeedVectorTakeArray(d->gy, ceed_mem_type(y_mem_type), NULL));

  PetscCall(VecRestoreArrayReadAndMemType(X, &x));
  PetscCall(VecRestoreArrayWriteAndMemType(Y, &y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Linearize the residual at `X`: updates the state used by the matrix-free operator and
 * assembles `J` (unless it is a matrix-free operator). See assemble_jacobian() in
 * ceed/mat.cc for the reasons behind the two workarounds used here.
 *
 * `ctx` is the context of the finest grid or of a coarse level; `snes` (if not null)
 * refers to the grid the Jacobian is needed on: PETSc calls this for coarse grids of
 * geometric multigrid, with the solution restricted to that grid (see levels.cc).
 */
PetscErrorCode molho_ceed_jacobian(SNES snes, Vec X, Mat A, Mat J, void *ctx) {
  PetscFunctionBeginUser;

  MolhoApp *app = (MolhoApp *)ctx;

  if (snes != NULL) {
    DM da;
    PetscCall(SNESGetDM(snes, &da));
    if (da != app->da) {
      PetscCall(molho_level(app->fine != nullptr ? app->fine : app, da, &app));
    }
  }

  MolhoCeed *d    = app->ceed;
  Ceed       ceed = d->ceed;

  // copy the current state (with prescribed values) to the vector used as a passive
  // input of the Jacobian operator
  {
    PetscMemType       mem_type;
    const PetscScalar *x;
    PetscCall(apply_bc(app, X, d->X_local));
    PetscCall(VecGetArrayReadAndMemType(d->X_local, &x, &mem_type));
    PetscCallCeed(ceed, CeedVectorSetArray(d->state, ceed_mem_type(mem_type), CEED_COPY_VALUES, (CeedScalar *)x));
    PetscCall(VecRestoreArrayReadAndMemType(d->X_local, &x));
  }

  if (d->op_jacobian != nullptr) {
    double newton = app->use_picard ? 0.0 : 1.0;
    PetscCallCeed(ceed, CeedOperatorSetContextDouble(d->op_jacobian, d->newton_label, &newton));
  }

  // a matrix-free operator: nothing to assemble
  {
    PetscBool shell = PETSC_FALSE;
    PetscCall(PetscObjectTypeCompare((PetscObject)J, MATSHELL, &shell));
    if (shell) {
      PetscCall(MatAssemblyBegin(J, MAT_FINAL_ASSEMBLY));
      PetscCall(MatAssemblyEnd(J, MAT_FINAL_ASSEMBLY));
      if (A != J) {
        PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
        PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
      }
      PetscFunctionReturn(PETSC_SUCCESS);
    }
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
    // libCEED 1.1.2 (/gpu/cuda/ref): an assembly following an application of the operator
    // starts with leftover data; applying the operator to zero clears it
    if (d->jacobian_applied) {
      PetscCall(VecZeroEntries(d->X_local));
      PetscCall(apply(d, d->op_jacobian, d->X_local, d->Y_local));
      d->jacobian_applied = false;
    }

    PetscCallCeed(ceed, CeedOperatorLinearAssemble(d->op_jacobian, d->coo_values));
    // the diagonal at prescribed degrees of freedom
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

  // PETSc 3.26.2, sequential GPU matrices: the first matrix product after
  // MatSetValuesCOO() uses the (stale) host copy, so copy values back to the host
  {
    PetscBool seq = PETSC_FALSE;
    PetscCall(PetscObjectBaseTypeCompare((PetscObject)J, MATSEQAIJ, &seq));
    PetscBool sync = (mem_type == CEED_MEM_DEVICE and seq) ? PETSC_TRUE : PETSC_FALSE;
    PetscCall(PetscOptionsGetBool(NULL, NULL, "-coo_sync_host", &sync, NULL));
    if (sync and seq) {
      const PetscScalar *a;
      PetscCall(MatSeqAIJGetArrayRead(J, &a));
      PetscCall(MatSeqAIJRestoreArrayRead(J, &a));
    }
  }

  if (A != J) {
    PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
