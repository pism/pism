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

/* The libCEED port of the Blatter solver: setup and residual evaluation.
 *
 * The two ingredients (see PORTING_NOTES.md):
 *
 * 1. Element restrictions: lists of node indices of hexahedral elements and of their
 *    quadrilateral faces, built from the DMDA (see ElementLists below). All L-vectors use
 *    the numbering of nodes of a DMDA *local* (ghosted) vector.
 *
 * 2. QFunctions (qfunctions/[a-z]*.h): the physics at quadrature points.
 *
 * Everything here runs once per geometry, on the host. The solve itself uses the
 * operators created here: ceed_function() below and ceed_jacobian() in mat.cc.
 */

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <string>

#include <petscdevice.h>

#include "ceed/internal.hh"
#include "ceed/qfunctions.h"
#include "native/internal.hh"

namespace {

/*! Layout of the "geometry" L-vector: nodal coordinates and nodal inputs. */
enum GeometryField { G_X = 0, G_Y, G_Z, G_SURFACE, G_TAUC, G_FLOATATION, G_SEA_LEVEL, G_HARDNESS, G_SIZE };

/*! Number of quadrature points in an element: 2x2x2 Gauss, as in PISM. */
const CeedInt Q_volume = 8;

/*! Quadratures on faces, as in PISM (number of points in one direction):
 *
 * - the 2x2 Gaussian quadrature,
 * - the 10x10 "midpoint" rule (equally-spaced points, equal weights) used where the
 *   integrand is discontinuous: on bottom faces of elements containing the grounding line
 *   (basal sliding) and on lateral faces crossing the sea level (ocean pressure).
 */
const CeedInt Q1d_gauss = 2, Q1d_margin = 10;

enum LoadType { LOAD_SURFACE, LOAD_BASE, LOAD_LATERAL, LOAD_OCEAN_PRESSURE };

/*! Lists of nodes of elements and faces owned by this rank.
 *
 * An element is owned by the rank that owns its "lower left" column of nodes; this is a
 * non-overlapping partition, so contributions of all ranks are added together by
 * DMLocalToGlobal(..., ADD_VALUES, ...).
 *
 * Nodes are listed in the tensor-product order used by libCEED (the first reference
 * coordinate changes fastest), *not* in PISM's counter-clockwise order.
 */
struct ElementLists {
  //! 8 nodes per element
  std::vector<CeedInt> volume;
  //! 4 nodes per face
  std::vector<CeedInt> basal, top, lateral;
  //! faces that need the 10x10 quadrature: bottom faces of elements containing the
  //! grounding line and partially submerged lateral faces (not included in the lists above)
  std::vector<CeedInt> basal_margin, lateral_margin;
  //! elements in `volume` and columns of faces in `basal` and `basal_margin` in the
  //! numbering of all the elements (columns) of the grid owned by this rank: see
  //! setup_coo_fixed()
  std::vector<CeedInt> volume_id, basal_id, basal_margin_id;
};

//! number of values in a block computed by libCEED, as seen by setup_coo_fixed()
const CeedInt coo_chunk = 64;

/*! Entry `l` of the matrix of an element with `P` nodes, in the order used by libCEED
 *  (CeedOperatorLinearAssembleSymbolic()): `l = ((c_in * 2 + c_out) * P + i) * P + j` is
 *  the derivative of the component `c_out` of the residual at the node `i` with respect
 *  to the component `c_in` of the solution at the node `j`.
 *
 * Returns the row and the column as indices into a local vector.
 */
inline void element_entry(const CeedInt *nodes, int P, int l, PetscInt *row, PetscInt *column) {
  int j = l % P, i = (l / P) % P, c_out = (l / (P * P)) % 2, c_in = l / (2 * P * P);
  *row    = 2 * nodes[i] + c_out;
  *column = 2 * nodes[j] + c_in;
}

/*! Basis for Q1 quadrilateral faces with `Q1d` x `Q1d` quadrature points: the Gaussian
 *  quadrature if `Q1d` is 2, the midpoint rule (fem::Q1QuadratureN in PISM) otherwise.
 *
 * Nodes are at -1 and 1 in both cases, in this order.
 */
PetscErrorCode create_face_basis(Ceed ceed, CeedInt n_comp, CeedInt Q1d, CeedBasis *result) {
  PetscFunctionBeginUser;
  if (Q1d == Q1d_gauss) {
    PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 2, n_comp, 2, Q1d, CEED_GAUSS, result));
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  std::vector<CeedScalar> interp(Q1d * 2), grad(Q1d * 2), xi(Q1d), w(Q1d);
  for (CeedInt q = 0; q < Q1d; ++q) {
    xi[q] = -1.0 + (2.0 / Q1d) * (q + 0.5);
    w[q]  = 2.0 / Q1d;

    interp[q * 2 + 0] = 0.5 * (1.0 - xi[q]);
    interp[q * 2 + 1] = 0.5 * (1.0 + xi[q]);
    grad[q * 2 + 0]   = -0.5;
    grad[q * 2 + 1]   = 0.5;
  }
  PetscCallCeed(ceed, CeedBasisCreateTensorH1(ceed, 2, n_comp, 2, Q1d, interp.data(), grad.data(), xi.data(), w.data(),
                                              result));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Element restriction for a field stored in an L-vector with `dofs_per_node` values per
 *  node: uses `n_comp` components starting from `first`.
 */
PetscErrorCode create_restriction(Ceed ceed, const std::vector<CeedInt> &nodes, CeedInt element_size, CeedInt n_comp,
                                  CeedInt dofs_per_node, CeedInt first, PetscInt n_nodes, CeedElemRestriction *result) {
  PetscFunctionBeginUser;
  std::vector<CeedInt> offsets(nodes.size());
  for (size_t k = 0; k < nodes.size(); ++k) {
    offsets[k] = nodes[k] * dofs_per_node + first;
  }
  PetscCallCeed(ceed, CeedElemRestrictionCreate(ceed, (CeedInt)(nodes.size() / element_size), element_size, n_comp, 1,
                                                (CeedSize)n_nodes * dofs_per_node, CEED_MEM_HOST, CEED_COPY_VALUES,
                                                offsets.data(), result));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Restriction for data at quadrature points. Values at a point are contiguous: the
 *  value of the component c at the point q of the element e is at (e * Q + q) * n_comp + c.
 */
PetscErrorCode create_strided_restriction(Ceed ceed, CeedInt n_elements, CeedInt Q, CeedInt n_comp,
                                          CeedElemRestriction *result) {
  PetscFunctionBeginUser;
  const CeedInt strides[3] = { n_comp, 1, Q * n_comp };
  PetscCallCeed(ceed, CeedElemRestrictionCreateStrided(ceed, n_elements, Q, n_comp, (CeedSize)n_elements * Q * n_comp,
                                                       strides, result));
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

/*! Build lists of elements and faces. This is the "ElemRestriction" part of the port: a
 *  translation of the loops in Blatter::compute_residual().
 */
PetscErrorCode create_element_lists(BlatterApp *app, ElementLists &result) {
  using namespace native;

  PetscFunctionBeginUser;

  const Config  &c       = app->config;
  const Problem &problem = *app->problem;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));
  info = grid_transpose(info);

  // index of a node in a DMDA local vector (STORAGE_ORDER)
  auto node = [&info](int i, int j, int k) {
    return (CeedInt)(((j - info.gys) * info.gxm + (i - info.gxs)) * info.gzm + (k - info.gzs));
  };

  // used to look up nodal values of 2D parameters the same way the native code does it
  fem::Q1Element3 element(info, fem::Q13DQuadrature8(), c.dx, c.dy, c.x_min, c.y_min);

  Parameters **P;
  PetscCall(DMDAVecGetArrayRead(app->da2, app->P_local, &P));

  int    node_type[Nk];
  double bottom_elevation[Nk], ice_thickness[Nk], surface_elevation[Nk], sea_level[Nk], floatation[Nk], z[Nk];

  const bool loads = not app->ceed->jacobian_only;

  bool need_basal   = problem.sliding or (problem.has_base_load and loads),
       need_top     = problem.has_surface_load and loads,
       need_lateral = (problem.ocean_pressure or problem.has_lateral_load) and loads;

  // loop over elements owned by this rank
  for (int j = info.ys; j < info.ys + info.ym; j++) {
    for (int i = info.xs; i < info.xs + info.xm; i++) {

      // skip if this element does not exist (the last column of nodes in a non-periodic
      // direction)
      if (i + 1 > info.gxs + info.gxm - 1 or j + 1 > info.gys + info.gym - 1) {
        continue;
      }

      nodal_parameter_values(element, P, i, j, node_type, bottom_elevation, ice_thickness, surface_elevation,
                             sea_level);

      // skip ice-free (exterior) elements
      if (exterior_element(node_type)) {
        continue;
      }

      // the number of this column of elements among all the columns owned by this rank
      const CeedInt column = (CeedInt)((j - info.ys) * info.xm + (i - info.xs));

      for (int k = 0; k < info.mz - 1; k++) {

        for (int c3 = 0; c3 < 2; ++c3) {
          for (int b = 0; b < 2; ++b) {
            for (int a = 0; a < 2; ++a) {
              result.volume.push_back(node(i + a, j + b, k + c3));
            }
          }
        }
        result.volume_id.push_back(column * (CeedInt)(info.mz - 1) + k);

        for (int n = 0; n < Nk; ++n) {
          auto I = element.local_to_global(i, j, k, n);
          z[n]   = grid_z(bottom_elevation[n], ice_thickness[n], info.mz, I.k);
        }

        // basal boundary
        if (k == 0 and need_basal) {
          for (int n = 0; n < Nk; ++n) {
            auto I        = element.local_to_global(i, j, k, n);
            floatation[n] = P[I.j][I.i].floatation;
          }

          // PISM uses more quadrature points in elements containing the grounding line
          bool  margin = grounding_line(floatation);
          auto &list   = margin ? result.basal_margin : result.basal;

          for (int b = 0; b < 2; ++b) {
            for (int a = 0; a < 2; ++a) {
              list.push_back(node(i + a, j + b, k));
            }
          }
          (margin ? result.basal_margin_id : result.basal_id).push_back(column);
        }

        // lateral boundary (see fem::q13d::incident_nodes for the order of faces)
        //
        // The order of nodes is chosen so that the cross product of tangent vectors is an
        // *outward* normal.
        if (need_lateral) {
          for (int f = 0; f < 4; ++f) {
            if (not problem.marine_boundary(f, node_type, bottom_elevation, sea_level)) {
              continue;
            }

            // PISM uses more quadrature points on partially submerged faces
            auto &list = partially_submerged_face(f, z, sea_level) ? result.lateral_margin : result.lateral;

            for (int b = 0; b < 2; ++b) {
              for (int a = 0; a < 2; ++a) {
                switch (f) {
                case fem::q13d::FACE_LEFT: // tangents: z, y
                  list.push_back(node(i, j + b, k + a));
                  break;
                case fem::q13d::FACE_RIGHT: // tangents: y, z
                  list.push_back(node(i + 1, j + a, k + b));
                  break;
                case fem::q13d::FACE_FRONT: // tangents: x, z
                  list.push_back(node(i + a, j, k + b));
                  break;
                default: // FACE_BACK; tangents: z, x
                  list.push_back(node(i + b, j + 1, k + a));
                }
              }
            }
          }
        }

        // top boundary
        if (k == info.mz - 2 and need_top) {
          for (int b = 0; b < 2; ++b) {
            for (int a = 0; a < 2; ++a) {
              result.top.push_back(node(i + a, j + b, k + 1));
            }
          }
        }
      } // end of the loop over k
    }
  }

  PetscCall(DMDAVecRestoreArrayRead(app->da2, app->P_local, &P));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create the L-vector with nodal coordinates and nodal inputs. */
PetscErrorCode create_geometry(BlatterApp *app, CeedVector *result) {
  PetscFunctionBeginUser;

  const Config &c    = app->config;
  Ceed          ceed = app->ceed->ceed;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));
  info = grid_transpose(info);

  PetscInt n_nodes = info.gxm * info.gym * info.gzm;

  CeedScalar *g;
  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n_nodes * G_SIZE, result));
  PetscCallCeed(ceed, CeedVectorGetArrayWrite(*result, CEED_MEM_HOST, &g));

  Parameters **P;
  PetscCall(DMDAVecGetArrayRead(app->da2, app->P_local, &P));
  {
    Hardness       hardness(app->da);
    PetscScalar ***B = hardness.array();

    PetscInt n = 0;
    for (PetscInt j = info.gys; j < info.gys + info.gym; j++) {
      for (PetscInt i = info.gxs; i < info.gxs + info.gxm; i++) {
        for (PetscInt k = info.gzs; k < info.gzs + info.gzm; k++) { // STORAGE_ORDER
          const Parameters &p = P[j][i];

          g[n * G_SIZE + G_X]          = c.x_min + i * c.dx;
          g[n * G_SIZE + G_Y]          = c.y_min + j * c.dy;
          g[n * G_SIZE + G_Z]          = grid_z(p.bed, p.thickness, info.mz, k);
          g[n * G_SIZE + G_SURFACE]    = p.bed + p.thickness;
          g[n * G_SIZE + G_TAUC]       = p.tauc;
          g[n * G_SIZE + G_FLOATATION] = p.floatation;
          g[n * G_SIZE + G_SEA_LEVEL]  = p.sea_level;
          g[n * G_SIZE + G_HARDNESS]   = B[j][i][k];
          ++n;
        }
      }
    }
  }
  PetscCall(DMDAVecRestoreArrayRead(app->da2, app->P_local, &P));
  PetscCallCeed(ceed, CeedVectorRestoreArray(*result, &g));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create volume operators: the residual, its linearization, and the volume part of the
 *  load vector (the driving stress or the forcing term of a manufactured solution).
 */
PetscErrorCode setup_volume(BlatterApp *app, const ElementLists &lists, CeedVector geometry, CeedVector load,
                            CeedOperator *op_residual, CeedOperator *op_jacobian) {
  PetscFunctionBeginUser;

  CeedData *d    = app->ceed;
  Ceed      ceed = d->ceed;
  CeedInt   n    = (CeedInt)(lists.volume.size() / 8);

  CeedElemRestriction restr_u, restr_x, restr_s, restr_B, restr_qdata;
  CeedBasis           basis_u, basis_x, basis_1;
  CeedVector          qdata;

  PetscCall(create_restriction(ceed, lists.volume, 8, 2, 2, 0, d->n_nodes, &restr_u));
  PetscCall(create_restriction(ceed, lists.volume, 8, 3, G_SIZE, G_X, d->n_nodes, &restr_x));
  PetscCall(create_restriction(ceed, lists.volume, 8, 1, G_SIZE, G_SURFACE, d->n_nodes, &restr_s));
  PetscCall(create_restriction(ceed, lists.volume, 8, 1, G_SIZE, G_HARDNESS, d->n_nodes, &restr_B));
  PetscCall(create_strided_restriction(ceed, n, Q_volume, BLATTER_QDATA_VOLUME_SIZE, &restr_qdata));

  // Q1 elements with the 2x2x2 Gaussian quadrature
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 3, 2, 2, 2, CEED_GAUSS, &basis_u));
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 3, 3, 2, 2, CEED_GAUSS, &basis_x));
  PetscCallCeed(ceed, CeedBasisCreateTensorH1Lagrange(ceed, 3, 1, 2, 2, CEED_GAUSS, &basis_1));

  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_volume * BLATTER_QDATA_VOLUME_SIZE, &qdata));

  // quadrature data
  {
    CeedQFunction qf;
    CeedOperator  op;
    PetscCall(create_qfunction(ceed, blatter_qf_setup_volume, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "dx", 3 * 3, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "weight", 1, CEED_EVAL_WEIGHT));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "B", 1, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "qdata", BLATTER_QDATA_VOLUME_SIZE, CEED_EVAL_NONE));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "dx", restr_x, basis_x, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "weight", CEED_ELEMRESTRICTION_NONE, basis_x, CEED_VECTOR_NONE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "B", restr_B, basis_1, geometry));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApply(op, geometry, qdata, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // residual
  {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, blatter_qf_residual, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "du", 2 * 3, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_VOLUME_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "dv", 2 * 3, CEED_EVAL_GRAD));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, op_residual));
    PetscCallCeed(ceed, CeedOperatorSetName(*op_residual, "volume residual"));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_residual, "du", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_residual, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_residual, "dv", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // Jacobian: the current state is a passive input
  {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, blatter_qf_jacobian, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "ddu", 2 * 3, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "du", 2 * 3, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_VOLUME_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "ddv", 2 * 3, CEED_EVAL_GRAD));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, op_jacobian));
    PetscCallCeed(ceed, CeedOperatorSetName(*op_jacobian, "volume Jacobian"));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "ddu", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "du", restr_u, basis_u, d->state));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "ddv", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // load
  if (d->jacobian_only) {
    // nothing to do
  } else if (app->problem->driving_stress) {
    CeedQFunction qf;
    CeedOperator  op;
    PetscCall(create_qfunction(ceed, blatter_qf_driving_stress, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "ds", 3, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_VOLUME_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 2, CEED_EVAL_INTERP));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "ds", restr_s, basis_1, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApplyAdd(op, geometry, load, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  } else {
    // Manufactured solutions: evaluate the forcing term at quadrature points on the
    // host and pass it to libCEED as data.
    CeedElemRestriction restr_xq, restr_F;
    CeedVector          xq, F;

    PetscCall(create_strided_restriction(ceed, n, Q_volume, 3, &restr_xq));
    PetscCall(create_strided_restriction(ceed, n, Q_volume, 2, &restr_F));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_volume * 3, &xq));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_volume * 2, &F));

    // coordinates of quadrature points
    {
      CeedQFunction qf;
      CeedOperator  op;
      PetscCall(create_qfunction(ceed, blatter_qf_coordinates, nullptr, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "x", 3, CEED_EVAL_INTERP));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "xq", 3, CEED_EVAL_NONE));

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
      for (CeedSize p = 0; p < (CeedSize)n * Q_volume; ++p) {
        Vector2d value = app->problem->volume_source(x[3 * p + 0], x[3 * p + 1], x[3 * p + 2]);
        f[2 * p + 0]   = value.u;
        f[2 * p + 1]   = value.v;
      }
      PetscCallCeed(ceed, CeedVectorRestoreArray(F, &f));
      PetscCallCeed(ceed, CeedVectorRestoreArrayRead(xq, &x));
    }

    {
      CeedQFunction qf;
      CeedOperator  op;
      PetscCall(create_qfunction(ceed, blatter_qf_load, nullptr, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "F", 2, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_VOLUME_SIZE, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 2, CEED_EVAL_INTERP));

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
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_1));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_u));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_x));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_s));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_B));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_qdata));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create basal sliding operators for a set of faces: the residual and its linearization.
 *
 * `Q1d` selects the quadrature (see create_face_basis()). The QFunctions are the same for
 * both: the floatation criterion is evaluated at quadrature points.
 */
PetscErrorCode setup_basal(BlatterApp *app, const std::vector<CeedInt> &faces, CeedInt Q1d, CeedVector geometry,
                           CeedOperator *op_residual, CeedOperator *op_jacobian) {
  PetscFunctionBeginUser;

  CeedData     *d      = app->ceed;
  Ceed          ceed   = d->ceed;
  CeedInt       n      = (CeedInt)(faces.size() / 4);
  const CeedInt Q_face = Q1d * Q1d;
  const char   *suffix = Q1d == Q1d_gauss ? "" : " (grounding line)";

  CeedElemRestriction restr_u, restr_x, restr_tf, restr_qdata;
  CeedBasis           basis_u, basis_x, basis_tf;
  CeedVector          qdata;

  PetscCall(create_restriction(ceed, faces, 4, 2, 2, 0, d->n_nodes, &restr_u));
  PetscCall(create_restriction(ceed, faces, 4, 3, G_SIZE, G_X, d->n_nodes, &restr_x));
  // tauc and the floatation function are next to each other in the geometry vector
  PetscCall(create_restriction(ceed, faces, 4, 2, G_SIZE, G_TAUC, d->n_nodes, &restr_tf));
  PetscCall(create_strided_restriction(ceed, n, Q_face, BLATTER_QDATA_BASAL_SIZE, &restr_qdata));

  // Q1 quadrilaterals
  PetscCall(create_face_basis(ceed, 2, Q1d, &basis_u));
  PetscCall(create_face_basis(ceed, 3, Q1d, &basis_x));
  PetscCall(create_face_basis(ceed, 2, Q1d, &basis_tf));

  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_face * BLATTER_QDATA_BASAL_SIZE, &qdata));

  // quadrature data
  {
    CeedQFunction qf;
    CeedOperator  op;
    PetscCall(create_qfunction(ceed, blatter_qf_setup_basal, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "dx", 3 * 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "weight", 1, CEED_EVAL_WEIGHT));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "tauc_f", 2, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "qdata", BLATTER_QDATA_BASAL_SIZE, CEED_EVAL_NONE));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "dx", restr_x, basis_x, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "weight", CEED_ELEMRESTRICTION_NONE, basis_x, CEED_VECTOR_NONE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "tauc_f", restr_tf, basis_tf, geometry));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApply(op, geometry, qdata, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // residual
  {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, blatter_qf_basal_residual, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "u", 2, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_BASAL_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 2, CEED_EVAL_INTERP));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, op_residual));
    PetscCallCeed(ceed, CeedOperatorSetName(*op_residual, (std::string("basal residual") + suffix).c_str()));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_residual, "u", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_residual, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_residual, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  // Jacobian
  {
    CeedQFunction qf;
    PetscCall(create_qfunction(ceed, blatter_qf_basal_jacobian, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "du", 2, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "u", 2, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_BASAL_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "dv", 2, CEED_EVAL_INTERP));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, op_jacobian));
    PetscCallCeed(ceed, CeedOperatorSetName(*op_jacobian, (std::string("basal Jacobian") + suffix).c_str()));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "du", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "u", restr_u, basis_u, d->state));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(*op_jacobian, "dv", restr_u, basis_u, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  PetscCallCeed(ceed, CeedVectorDestroy(&qdata));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_u));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_x));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_tf));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_u));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_x));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_tf));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_qdata));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Add a Neumann term integrated over a set of faces to the load vector. `Q1d` selects the
 *  quadrature (see create_face_basis()).
 */
PetscErrorCode add_face_load(BlatterApp *app, const std::vector<CeedInt> &faces, CeedInt Q1d, LoadType type,
                             CeedVector geometry, CeedVector load) {
  PetscFunctionBeginUser;

  CeedData     *d      = app->ceed;
  Ceed          ceed   = d->ceed;
  CeedInt       n      = (CeedInt)(faces.size() / 4);
  const CeedInt Q_face = Q1d * Q1d;

  if (n == 0) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  CeedElemRestriction restr_u, restr_x, restr_qdata;
  CeedBasis           basis_u, basis_x;
  CeedVector          qdata;

  PetscCall(create_restriction(ceed, faces, 4, 2, 2, 0, d->n_nodes, &restr_u));
  PetscCall(create_restriction(ceed, faces, 4, 3, G_SIZE, G_X, d->n_nodes, &restr_x));
  PetscCall(create_strided_restriction(ceed, n, Q_face, BLATTER_QDATA_FACE_SIZE, &restr_qdata));

  PetscCall(create_face_basis(ceed, 2, Q1d, &basis_u));
  PetscCall(create_face_basis(ceed, 3, Q1d, &basis_x));

  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_face * BLATTER_QDATA_FACE_SIZE, &qdata));

  // quadrature data: weights and normals
  {
    CeedQFunction qf;
    CeedOperator  op;
    PetscCall(create_qfunction(ceed, blatter_qf_setup_face, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "dx", 3 * 2, CEED_EVAL_GRAD));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "weight", 1, CEED_EVAL_WEIGHT));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "qdata", BLATTER_QDATA_FACE_SIZE, CEED_EVAL_NONE));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "dx", restr_x, basis_x, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "weight", CEED_ELEMRESTRICTION_NONE, basis_x, CEED_VECTOR_NONE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApply(op, geometry, qdata, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
  }

  if (type == LOAD_OCEAN_PRESSURE) {
    // "real" physics: a QFunction
    CeedElemRestriction restr_s, restr_sea_level;
    CeedBasis           basis_1;
    CeedQFunction       qf;
    CeedOperator        op;

    PetscCall(create_restriction(ceed, faces, 4, 1, G_SIZE, G_SURFACE, d->n_nodes, &restr_s));
    PetscCall(create_restriction(ceed, faces, 4, 1, G_SIZE, G_SEA_LEVEL, d->n_nodes, &restr_sea_level));
    PetscCall(create_face_basis(ceed, 1, Q1d, &basis_1));

    PetscCall(create_qfunction(ceed, blatter_qf_ocean_pressure, d->context, &qf));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "x", 3, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_FACE_SIZE, CEED_EVAL_NONE));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "s", 1, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "sea_level", 1, CEED_EVAL_INTERP));
    PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 2, CEED_EVAL_INTERP));

    PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "x", restr_x, basis_x, CEED_VECTOR_ACTIVE));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "qdata", restr_qdata, CEED_BASIS_NONE, qdata));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "s", restr_s, basis_1, geometry));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "sea_level", restr_sea_level, basis_1, geometry));
    PetscCallCeed(ceed, CeedOperatorSetField(op, "v", restr_u, basis_u, CEED_VECTOR_ACTIVE));

    PetscCallCeed(ceed, CeedOperatorApplyAdd(op, geometry, load, CEED_REQUEST_IMMEDIATE));

    PetscCallCeed(ceed, CeedOperatorDestroy(&op));
    PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
    PetscCallCeed(ceed, CeedBasisDestroy(&basis_1));
    PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_s));
    PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_sea_level));
  } else {
    // Manufactured solutions: evaluate the load at quadrature points on the host.
    CeedElemRestriction restr_xq, restr_F;
    CeedVector          xq, F;

    PetscCall(create_strided_restriction(ceed, n, Q_face, 3, &restr_xq));
    PetscCall(create_strided_restriction(ceed, n, Q_face, 2, &restr_F));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_face * 3, &xq));
    PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n * Q_face * 2, &F));

    // coordinates of quadrature points
    {
      CeedQFunction qf;
      CeedOperator  op;
      PetscCall(create_qfunction(ceed, blatter_qf_coordinates, nullptr, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "x", 3, CEED_EVAL_INTERP));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "xq", 3, CEED_EVAL_NONE));

      PetscCallCeed(ceed, CeedOperatorCreate(ceed, qf, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "x", restr_x, basis_x, CEED_VECTOR_ACTIVE));
      PetscCallCeed(ceed, CeedOperatorSetField(op, "xq", restr_xq, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE));

      PetscCallCeed(ceed, CeedOperatorApply(op, geometry, xq, CEED_REQUEST_IMMEDIATE));

      PetscCallCeed(ceed, CeedOperatorDestroy(&op));
      PetscCallCeed(ceed, CeedQFunctionDestroy(&qf));
    }

    // Signs follow PISM: R += W * psi * F for the lateral term, R -= W * psi * F for
    // top and bottom surfaces.
    {
      const Problem    &problem = *app->problem;
      const CeedScalar *x, *q;
      CeedScalar       *f;
      PetscCallCeed(ceed, CeedVectorGetArrayRead(xq, CEED_MEM_HOST, &x));
      PetscCallCeed(ceed, CeedVectorGetArrayRead(qdata, CEED_MEM_HOST, &q));
      PetscCallCeed(ceed, CeedVectorGetArrayWrite(F, CEED_MEM_HOST, &f));
      for (CeedSize p = 0; p < (CeedSize)n * Q_face; ++p) {
        const double xx = x[3 * p + 0], yy = x[3 * p + 1], zz = x[3 * p + 2];
        Vector2d     value;
        switch (type) {
        case LOAD_SURFACE:
          value = -1.0 * problem.surface_load(xx, yy, zz);
          break;
        case LOAD_BASE:
          value = -1.0 * problem.base_load(xx, yy, zz);
          break;
        default:
          value = problem.lateral_load(xx, yy, zz, q[BLATTER_QDATA_FACE_SIZE * p + 1],
                                       q[BLATTER_QDATA_FACE_SIZE * p + 2]);
        }
        f[2 * p + 0] = value.u;
        f[2 * p + 1] = value.v;
      }
      PetscCallCeed(ceed, CeedVectorRestoreArray(F, &f));
      PetscCallCeed(ceed, CeedVectorRestoreArrayRead(qdata, &q));
      PetscCallCeed(ceed, CeedVectorRestoreArrayRead(xq, &x));
    }

    {
      CeedQFunction qf;
      CeedOperator  op;
      PetscCall(create_qfunction(ceed, blatter_qf_load, nullptr, &qf));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "F", 2, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddInput(qf, "qdata", BLATTER_QDATA_FACE_SIZE, CEED_EVAL_NONE));
      PetscCallCeed(ceed, CeedQFunctionAddOutput(qf, "v", 2, CEED_EVAL_INTERP));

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

  PetscCallCeed(ceed, CeedVectorDestroy(&qdata));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_u));
  PetscCallCeed(ceed, CeedBasisDestroy(&basis_x));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_u));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_x));
  PetscCallCeed(ceed, CeedElemRestrictionDestroy(&restr_qdata));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create vectors describing Dirichlet boundary conditions and ice-free nodes. */
PetscErrorCode setup_boundary_conditions(BlatterApp *app) {
  PetscFunctionBeginUser;

  const Config &c = app->config;
  CeedData     *d = app->ceed;

  PetscCall(DMCreateGlobalVector(app->da, &d->mask));
  PetscCall(VecDuplicate(d->mask, &d->not_mask));
  PetscCall(VecDuplicate(d->mask, &d->bc));
  PetscCall(VecDuplicate(d->mask, &d->load));
  PetscCall(VecDuplicate(d->mask, &d->work));
  PetscCall(DMCreateLocalVector(app->da, &d->mask_local));
  PetscCall(VecDuplicate(d->mask_local, &d->bc_local));
  PetscCall(VecDuplicate(d->mask_local, &d->X_local));
  PetscCall(VecDuplicate(d->mask_local, &d->Y_local));

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));
  info = grid_transpose(info);

  Parameters **P;
  Vector2d  ***mask, ***bc;
  PetscCall(DMDAVecGetArrayRead(app->da2, app->P_local, &P));
  PetscCall(DMDAVecGetArray(app->da, d->mask, &mask));
  PetscCall(DMDAVecGetArray(app->da, d->bc, &bc));
  for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
    for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
      for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
        mask[j][i][k] = 1.0; // STORAGE_ORDER
        bc[j][i][k]   = 0.0;

        if ((int)P[j][i].node_type == NODE_EXTERIOR) {
          // ice-free: zero velocity
          mask[j][i][k] = 0.0;
        } else if (app->problem->dirichlet_node(i, j, k)) {
          double xx = c.x_min + i * c.dx, yy = c.y_min + j * c.dy,
                 zz = grid_z(P[j][i].bed, P[j][i].thickness, info.mz, k);

          mask[j][i][k] = 0.0;
          bc[j][i][k]   = app->problem->u_bc(xx, yy, zz);
        }
      }
    }
  }
  PetscCall(DMDAVecRestoreArray(app->da, d->bc, &bc));
  PetscCall(DMDAVecRestoreArray(app->da, d->mask, &mask));
  PetscCall(DMDAVecRestoreArrayRead(app->da2, app->P_local, &P));

  PetscCall(VecSet(d->not_mask, 1.0));
  PetscCall(VecAXPY(d->not_mask, -1.0, d->mask));

  PetscCall(DMGlobalToLocal(app->da, d->mask, INSERT_VALUES, d->mask_local));
  PetscCall(DMGlobalToLocal(app->da, d->bc, INSERT_VALUES, d->bc_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Compute the sparsity pattern of the Jacobian in the COO format.
 *
 * libCEED provides row and column indices of entries of all element matrices using the
 * numbering of the L-vector (here: a DMDA local vector). We map them to PETSc's global
 * numbering, drop rows and columns of prescribed nodes (PETSc ignores entries with
 * negative indices) and append one diagonal entry for each prescribed degree of freedom.
 */
PetscErrorCode setup_coo(BlatterApp *app) {
  PetscFunctionBeginUser;

  CeedData *d    = app->ceed;
  Ceed      ceed = d->ceed;

  ISLocalToGlobalMapping ltog;
  PetscCall(DMGetLocalToGlobalMapping(app->da, &ltog));

  const PetscScalar *mask;
  PetscCall(VecGetArrayRead(d->mask_local, &mask));

  if (d->pattern_kept) {
    // -keep_matrix: the pattern is the one of the matrix we have already. Entries are
    // needed to create a matrix, so there is nothing to compute.
    d->coo_ceed_size = kept_matrix(d->level).coo_ceed_size;
  } else if (d->op_jacobian != nullptr) {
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

  // the diagonal at prescribed nodes owned by this rank
  if (not d->pattern_kept) {
    DMDALocalInfo info;
    PetscCall(DMDAGetLocalInfo(app->da, &info));
    info = grid_transpose(info);

    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
          for (PetscInt c = 0; c < 2; ++c) {
            // STORAGE_ORDER
            PetscInt local = 2 * (((j - info.gys) * info.gxm + (i - info.gxs)) * info.gzm + (k - info.gzs)) + c;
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
  }
  PetscCall(VecRestoreArrayRead(d->mask_local, &mask));

  d->coo_size = d->pattern_kept ? kept_matrix(d->level).coo_size : (PetscCount)d->coo_i.size();

  // CeedVector does not allow zero length
  CeedSize length = std::max((CeedSize)d->coo_size, (CeedSize)1);
  PetscCallCeed(ceed, CeedVectorCreate(ceed, length, &d->coo_values));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, length, &d->coo_ones));
  {
    CeedScalar *ones;
    PetscCallCeed(ceed, CeedVectorSetValue(d->coo_ones, 0.0));
    PetscCallCeed(ceed, CeedVectorGetArray(d->coo_ones, CEED_MEM_HOST, &ones));
    for (PetscCount k = d->coo_ceed_size; k < d->coo_size; ++k) {
      ones[k] = 1.0;
    }
    PetscCallCeed(ceed, CeedVectorRestoreArray(d->coo_ones, &ones));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

//! the Ceed object kept by ceed_destroy(app, true)
/*!
 * -fixed_matrix: a Jacobian matrix that does not depend on the geometry.
 *
 * The matrix is created once, with the COO pattern containing
 *
 * - the matrix of every element of the grid owned by this rank (icy or not), as 4 blocks
 *   of 64 values (`coo_chunk`): one for each pair of components,
 *
 * - if there is sliding, the matrix of the bottom face of every column of elements (one
 *   block of 64 values),
 *
 * - the diagonal,
 *
 * each in the order libCEED uses for the matrix of an element (element_entry()).
 *
 * libCEED computes blocks for elements and faces that are in the operators now, one
 * after another: all the elements, then faces using the Gaussian quadrature, then faces
 * using the 100-point quadrature. Two element restrictions with one "node" and 64
 * "components" per block move them to their places in the fixed pattern (on the device):
 * a strided one ("gather": values computed by libCEED -> blocks) and one with one offset
 * per block ("scatter", transposed: blocks -> the fixed pattern). Blocks of ice-free
 * elements stay zero. The only things re-computed when the geometry changes are one
 * offset per block and the diagonal.
 *
 * Why two restrictions: the layout of a vector of blocks (an "E-vector") is up to the
 * backend. CPU backends store a block contiguously, which is the layout of the values
 * libCEED computes, but CUDA backends order by component first. Layouts of the vectors
 * on the other side of a restriction are defined by its strides or offsets.
 *
 * Prescribed nodes cannot be removed by dropping entries, as in setup_coo(): if some of
 * them belong to elements, values computed by libCEED are multiplied by a vector that
 * is zero in their rows and columns.
 *
 * Collective. Sets d->coo_size, d->coo_ceed_size and, if the matrix has to be created,
 * d->coo_i and d->coo_j.
 */
PetscErrorCode setup_coo_fixed(BlatterApp *app, const ElementLists &lists) {
  PetscFunctionBeginUser;

  CeedData      *d       = app->ceed;
  Ceed           ceed    = d->ceed;
  const Problem &problem = *app->problem;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da, &info));
  info = grid_transpose(info);

  // index of a node in a DMDA local vector (STORAGE_ORDER)
  auto node = [&info](PetscInt i, PetscInt j, PetscInt k) {
    return (CeedInt)(((j - info.gys) * info.gxm + (i - info.gxs)) * info.gzm + (k - info.gzs));
  };

  const PetscInt n_columns = info.xm * info.ym, n_elements = n_columns * (info.mz - 1),
                 n_chunks = 4 * n_elements + (problem.sliding ? n_columns : 0),
                 n_diag   = 2 * info.xm * info.ym * info.zm;
  const PetscCount size = (PetscCount)coo_chunk * n_chunks + n_diag;

  // libCEED uses 32-bit integers for offsets
  PetscCheck(size < (PetscCount)PETSC_INT32_MAX, PETSC_COMM_SELF, PETSC_ERR_SUP,
             "-fixed_matrix: too many elements owned by one rank (%" PetscInt_FMT ")", n_elements);

  // where blocks computed by libCEED go
  std::vector<CeedInt> offsets;
  if (d->op_jacobian != nullptr) {
    offsets.reserve(4 * lists.volume_id.size() + lists.basal_id.size() + lists.basal_margin_id.size());
    for (CeedInt e : lists.volume_id) {
      for (CeedInt c = 0; c < 4; ++c) {
        offsets.push_back(coo_chunk * (4 * e + c));
      }
    }
    if (problem.sliding) {
      for (const std::vector<CeedInt> *ids : { &lists.basal_id, &lists.basal_margin_id }) {
        for (CeedInt column : *ids) {
          offsets.push_back(coo_chunk * (4 * (CeedInt)n_elements + column));
        }
      }
    }
  }
  d->coo_ceed_size = (PetscCount)coo_chunk * offsets.size();
  d->coo_size      = size;

  const PetscScalar *mask;
  PetscCall(VecGetArrayRead(d->mask_local, &mask));

  // the fixed pattern, in local indices (-1: no such entry)
  if (not d->pattern_kept) {
    d->coo_i.assign(size, -1);
    d->coo_j.assign(size, -1);

    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        // skip if this column of elements does not exist (see create_element_lists())
        if (i + 1 > info.gxs + info.gxm - 1 or j + 1 > info.gys + info.gym - 1) {
          continue;
        }
        const PetscInt column = (j - info.ys) * info.xm + (i - info.xs);

        for (PetscInt k = 0; k < info.mz - 1; k++) {
          CeedInt nodes[8];
          for (int c3 = 0, n = 0; c3 < 2; ++c3) {
            for (int b = 0; b < 2; ++b) {
              for (int a = 0; a < 2; ++a) {
                nodes[n++] = node(i + a, j + b, k + c3);
              }
            }
          }
          const PetscCount start = (PetscCount)coo_chunk * 4 * (column * (info.mz - 1) + k);
          for (int l = 0; l < 4 * coo_chunk; ++l) {
            element_entry(nodes, 8, l, &d->coo_i[start + l], &d->coo_j[start + l]);
          }
        }

        if (problem.sliding) {
          CeedInt nodes[4];
          for (int b = 0, n = 0; b < 2; ++b) {
            for (int a = 0; a < 2; ++a) {
              nodes[n++] = node(i + a, j + b, 0);
            }
          }
          const PetscCount start = (PetscCount)coo_chunk * (4 * n_elements + column);
          for (int l = 0; l < coo_chunk; ++l) {
            element_entry(nodes, 4, l, &d->coo_i[start + l], &d->coo_j[start + l]);
          }
        }
      }
    }

    // check that libCEED computes entries in the order assumed here
    if (d->op_jacobian != nullptr) {
      CeedSize n_entries = 0;
      CeedInt *rows = nullptr, *cols = nullptr;
      PetscCallCeed(ceed, CeedOperatorLinearAssembleSymbolic(d->op_jacobian, &n_entries, &rows, &cols));
      PetscCheck((PetscCount)n_entries == d->coo_ceed_size, PETSC_COMM_SELF, PETSC_ERR_PLIB,
                 "-fixed_matrix: expected %" PetscCount_FMT " entries, libCEED computes %" PetscCount_FMT,
                 d->coo_ceed_size, (PetscCount)n_entries);
      for (CeedSize k = 0; k < n_entries; ++k) {
        PetscCount slot = (PetscCount)offsets[k / coo_chunk] + (PetscCount)(k % coo_chunk);
        PetscCheck(rows[k] == d->coo_i[slot] and cols[k] == d->coo_j[slot], PETSC_COMM_SELF, PETSC_ERR_PLIB,
                   "-fixed_matrix: libCEED computes entries of element matrices in an unexpected order");
      }
      free(rows);
      free(cols);
    }
  }

  // the diagonal: one entry per unknown owned by this rank, 1 at prescribed nodes
  std::vector<CeedInt>    diag_offsets(n_diag);
  std::vector<CeedScalar> diag(n_diag);
  {
    PetscInt n = 0;
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        for (PetscInt k = info.zs; k < info.zs + info.zm; k++) {
          for (PetscInt c = 0; c < 2; ++c, ++n) {
            PetscInt local  = 2 * node(i, j, k) + c;
            diag_offsets[n] = (CeedInt)(coo_chunk * n_chunks + n);
            diag[n]         = mask[local] == 0.0 ? 1.0 : 0.0;
            if (not d->pattern_kept) {
              d->coo_i[(PetscCount)coo_chunk * n_chunks + n] = local;
              d->coo_j[(PetscCount)coo_chunk * n_chunks + n] = local;
            }
          }
        }
      }
    }
  }

  if (not d->pattern_kept) {
    // negative indices are not changed
    ISLocalToGlobalMapping ltog;
    PetscCall(DMGetLocalToGlobalMapping(app->da, &ltog));
    PetscCall(ISLocalToGlobalMappingApply(ltog, (PetscInt)size, d->coo_i.data(), d->coo_i.data()));
    PetscCall(ISLocalToGlobalMappingApply(ltog, (PetscInt)size, d->coo_j.data(), d->coo_j.data()));
  }

  // CeedVector does not allow zero length
  PetscCallCeed(ceed, CeedVectorCreate(ceed, std::max((CeedSize)d->coo_ceed_size, (CeedSize)1), &d->coo_values));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)size, &d->coo_full));

  PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)n_diag, &d->diag_values));
  PetscCallCeed(ceed, CeedVectorSetArray(d->diag_values, CEED_MEM_HOST, CEED_COPY_VALUES, diag.data()));
  PetscCallCeed(ceed, CeedElemRestrictionCreate(ceed, (CeedInt)n_diag, 1, 1, 1, (CeedSize)size, CEED_MEM_HOST,
                                                CEED_COPY_VALUES, diag_offsets.data(), &d->diag_scatter));

  if (not offsets.empty()) {
    PetscCallCeed(ceed, CeedElemRestrictionCreate(ceed, (CeedInt)offsets.size(), 1, coo_chunk, 1, (CeedSize)size,
                                                  CEED_MEM_HOST, CEED_COPY_VALUES, offsets.data(), &d->scatter));
    // the value `c` of the block `b` is at `c + 64 b`
    const CeedInt strides[3] = { 1, 1, coo_chunk };
    PetscCallCeed(ceed, CeedElemRestrictionCreateStrided(ceed, (CeedInt)offsets.size(), 1, coo_chunk,
                                                         (CeedSize)d->coo_ceed_size, strides, &d->gather));
    PetscCallCeed(ceed, CeedElemRestrictionCreateVector(d->scatter, NULL, &d->coo_blocks));

    // are there prescribed nodes in elements?
    bool prescribed = false;
    for (CeedInt n : lists.volume) {
      if (mask[2 * n] == 0.0 or mask[2 * n + 1] == 0.0) {
        prescribed = true;
        break;
      }
    }

    if (prescribed) {
      std::vector<CeedScalar> factor(d->coo_ceed_size);
      PetscCount              k = 0;
      PetscInt                row, column;
      for (size_t e = 0; e < lists.volume_id.size(); ++e) {
        for (int l = 0; l < 4 * coo_chunk; ++l) {
          element_entry(&lists.volume[8 * e], 8, l, &row, &column);
          factor[k++] = mask[row] * mask[column];
        }
      }
      if (problem.sliding) {
        for (const std::vector<CeedInt> *faces : { &lists.basal, &lists.basal_margin }) {
          for (size_t f = 0; f < faces->size() / 4; ++f) {
            for (int l = 0; l < coo_chunk; ++l) {
              element_entry(&(*faces)[4 * f], 4, l, &row, &column);
              factor[k++] = mask[row] * mask[column];
            }
          }
        }
      }
      PetscCallCeed(ceed, CeedVectorCreate(ceed, (CeedSize)d->coo_ceed_size, &d->coo_factor));
      PetscCallCeed(ceed, CeedVectorSetArray(d->coo_factor, CEED_MEM_HOST, CEED_COPY_VALUES, factor.data()));
    }
  }
  PetscCall(VecRestoreArrayRead(d->mask_local, &mask));

  PetscFunctionReturn(PETSC_SUCCESS);
}

Ceed saved_ceed = nullptr;

/*! Add `n` bytes to a hash (FNV-1a). */
PetscInt64 hash_bytes(PetscInt64 hash, const void *data, size_t n) {
  const unsigned char *bytes = (const unsigned char *)data;
  uint64_t             h     = (uint64_t)hash;
  for (size_t k = 0; k < n; ++k) {
    h ^= bytes[k];
    h *= 1099511628211ULL;
  }
  return (PetscInt64)h;
}

/*! A hash of everything that determines the COO pattern of the Jacobian: lists of
 *  elements and faces and the set of prescribed nodes.
 *
 * Sets `d->pattern_signature` and `d->pattern_kept` (collective: all ranks have to have
 * the pattern they had before).
 */
PetscErrorCode check_pattern(BlatterApp *app, const ElementLists &lists) {
  PetscFunctionBeginUser;
  CeedData *d = app->ceed;

  PetscInt64 hash = (PetscInt64)1469598103934665603ULL;
  for (const std::vector<CeedInt> *list :
       { &lists.volume, &lists.basal, &lists.top, &lists.lateral, &lists.basal_margin, &lists.lateral_margin }) {
    size_t n = list->size();
    hash     = hash_bytes(hash, &n, sizeof(n));
    hash     = hash_bytes(hash, list->data(), n * sizeof(CeedInt));
  }
  {
    const PetscScalar *mask;
    PetscInt           n;
    PetscCall(VecGetLocalSize(d->mask_local, &n));
    PetscCall(VecGetArrayRead(d->mask_local, &mask));
    hash = hash_bytes(hash, mask, (size_t)n * sizeof(PetscScalar));
    PetscCall(VecRestoreArrayRead(d->mask_local, &mask));
  }
  d->pattern_signature = hash;

  PetscBool keep = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-keep_matrix", &keep, NULL));

  // On coarse levels the matrix belongs to the multigrid preconditioner: what was kept is
  // of use only if this is the same matrix.
  const KeptMatrix &kept = kept_matrix(d->level);
  const bool        have = kept.J != nullptr and (d->target == nullptr or d->target == kept.J);

  PetscMPIInt same = (keep and have and kept.signature == hash) ? 1 : 0, all_same = 0;
  PetscCallMPI(MPI_Allreduce(&same, &all_same, 1, MPI_INT, MPI_LAND, app->comm));
  d->pattern_kept = all_same != 0;

  // -fixed_matrix: the pattern does not depend on element lists
  PetscBool fixed = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-fixed_matrix", &fixed, NULL));
  d->fixed = fixed == PETSC_TRUE;
  if (d->fixed) {
    d->pattern_kept = have;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

//! time since `*t`; resets `*t`
double elapsed(PetscLogDouble *t) {
  PetscLogDouble now;
  PetscTime(&now);
  double result = (double)(now - *t);
  *t            = now;
  return result;
}

} // end of the anonymous namespace

/*! Apply a libCEED operator to a PETSc local vector. Vectors can be on a GPU. */
PetscErrorCode ceed_apply(CeedData *d, CeedOperator op, Vec X_local, Vec Y_local) {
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

/*! Create a local vector from a global one, replacing values at prescribed nodes with
 *  boundary values.
 */
PetscErrorCode ceed_apply_bc(BlatterApp *app, Vec X, Vec X_local) {
  PetscFunctionBeginUser;
  PetscCall(DMGlobalToLocal(app->da, X, INSERT_VALUES, X_local));
  PetscCall(VecPointwiseMult(X_local, X_local, app->ceed->mask_local));
  PetscCall(VecAXPY(X_local, 1.0, app->ceed->bc_local));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Compute the residual using libCEED.
 *
 *   F = M (A(M x + b) + L) + (I - M) (x - b)
 *
 * where A is the libCEED operator, L is the load vector, M is the mask (zero at
 * prescribed nodes) and b contains boundary values.
 */
PetscErrorCode ceed_function(SNES snes, Vec X, Vec F, void *ctx) {
  PetscFunctionBeginUser;

  BlatterApp *app = (BlatterApp *)ctx;
  CeedData   *d   = app->ceed;

  // PETSc evaluates the residual on a coarse grid before it asks for the Jacobian there
  // ("ComputeFunction is always called before ComputeJacobian": KSPComputeOperators_SNES())
  // and does not use the result. ceed_jacobian() does not need this call.
  if (snes != NULL) {
    DM da;
    PetscCall(SNESGetDM(snes, &da));
    if (da != app->da) {
      PetscCall(VecZeroEntries(F));
      PetscFunctionReturn(PETSC_SUCCESS);
    }
  }

  PetscCall(ceed_apply_bc(app, X, d->X_local));

  if (d->op_residual != nullptr) {
    PetscCall(ceed_apply(d, d->op_residual, d->X_local, d->Y_local));
  } else {
    PetscCall(VecZeroEntries(d->Y_local));
  }

  PetscCall(VecZeroEntries(F));
  PetscCall(DMLocalToGlobal(app->da, d->Y_local, ADD_VALUES, F));
  PetscCall(VecAXPY(F, 1.0, d->load));
  PetscCall(VecPointwiseMult(F, F, d->mask));

  // prescribed nodes
  PetscCall(VecWAXPY(d->work, -1.0, d->bc, X));
  PetscCall(VecPointwiseMult(d->work, d->work, d->not_mask));
  PetscCall(VecAXPY(F, 1.0, d->work));

  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * The GPU PETSc uses on this rank (PETSc's default: the rank modulo the number of GPUs;
 * see -device_select_cuda), or -1 if PETSc does not use a GPU.
 */
static PetscErrorCode petsc_gpu_id(PetscInt *id) {
  PetscFunctionBeginUser;
  PetscDeviceContext context;
  PetscDevice        device;
  PetscDeviceType    type;

  *id = -1;
  PetscCall(PetscDeviceContextGetCurrentContext(&context));
  PetscCall(PetscDeviceContextGetDevice(context, &device));
  PetscCall(PetscDeviceGetType(device, &type));
  if (type != PETSC_DEVICE_HOST) {
    PetscCall(PetscDeviceGetDeviceId(device, id));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

static bool is_gpu_resource(const std::string &resource) {
  return resource.rfind("/gpu", 0) == 0;
}

/*! Initialize libCEED using the GPU PETSc uses on this rank (if `resource` is a GPU one). */
PetscErrorCode ceed_init(const char *resource, Ceed *ceed) {
  PetscFunctionBeginUser;

  PetscCheck(sizeof(CeedScalar) == sizeof(PetscScalar), PETSC_COMM_WORLD, PETSC_ERR_SUP,
             "CeedScalar and PetscScalar have to be the same type");

  // With several GPUs each rank has to use the same GPU in libCEED and in PETSc:
  // libCEED uses device 0 unless told otherwise.
  std::string r = resource;
  if (is_gpu_resource(r) and r.find("device_id") == std::string::npos) {
    PetscInt id = -1;
    PetscCall(petsc_gpu_id(&id));
    if (id >= 0) {
      r += ":device_id=" + std::to_string(id);
    }
  }
  PetscCheck(CeedInit(r.c_str(), ceed) == CEED_ERROR_SUCCESS, PETSC_COMM_SELF, PETSC_ERR_LIB,
             "failed to initialize libCEED with the resource %s", r.c_str());
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode setup_data(BlatterApp *app);
static PetscErrorCode destroy_data(CeedData *d);

PetscErrorCode ceed_setup(BlatterApp *app, const char *resource) {
  PetscFunctionBeginUser;

  CeedData *d = new CeedData;
  app->ceed   = d;
  {
    PetscInt level = 0;
    PetscCall(DMGetCoarsenLevel(app->da, &level));
    PetscCheck(level == 0, app->comm, PETSC_ERR_ARG_WRONG, "ceed_setup() has to be used with the finest grid");
  }

  if (saved_ceed != nullptr) {
    d->ceed    = saved_ceed;
    saved_ceed = nullptr;
  } else {
    PetscCall(ceed_init(resource, &d->ceed));
  }

  PetscCall(setup_data(app));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Create everything in `app->ceed` except for the Ceed object, for the grid `app->da`. */
static PetscErrorCode setup_data(BlatterApp *app) {
  PetscFunctionBeginUser;
  CeedData *d    = app->ceed;
  Ceed      ceed = d->ceed;

  PetscLogDouble t;
  PetscCall(PetscTime(&t));

  {
    DMDALocalInfo info;
    PetscCall(DMDAGetLocalInfo(app->da, &info));
    d->n_nodes = info.gxm * info.gym * info.gzm;
  }

  // parameters of pointwise physics
  {
    PetscCallCeed(ceed, CeedQFunctionContextCreate(ceed, &d->context));
    PetscCallCeed(ceed, CeedQFunctionContextSetData(d->context, CEED_MEM_HOST, CEED_COPY_VALUES, sizeof(BlatterContext),
                                                    &app->physics));
    PetscCallCeed(ceed, CeedQFunctionContextRegisterDouble(d->context, "newton", offsetof(BlatterContext, newton), 1,
                                                           "1: Newton linearization, 0: Picard"));
    PetscCallCeed(ceed, CeedQFunctionContextRegisterDouble(d->context, "viscosity_eps",
                                                           offsetof(BlatterContext, viscosity_eps), 1,
                                                           "viscosity regularization"));
  }

  PetscCall(setup_boundary_conditions(app));
  d->setup_time[CeedData::SETUP_BC] = elapsed(&t);

  CeedSize size = (CeedSize)2 * d->n_nodes;
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &d->x));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &d->y));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &d->state));
  PetscCallCeed(ceed, CeedVectorSetValue(d->state, 0.0));

  ElementLists lists;
  PetscCall(create_element_lists(app, lists));
  PetscCall(check_pattern(app, lists));

  d->n_elements = lists.volume.size() / 8;
  d->n_basal    = lists.basal.size() / 4;
  d->n_top      = lists.top.size() / 4;
  d->n_lateral  = lists.lateral.size() / 4;

  d->n_basal_margin   = lists.basal_margin.size() / 4;
  d->n_lateral_margin = lists.lateral_margin.size() / 4;
  d->setup_time[CeedData::SETUP_LISTS] = elapsed(&t);

  // face lists and the quadratures used with them
  struct FaceSet {
    const std::vector<CeedInt> *faces;
    CeedInt                     Q1d;
  };
  const FaceSet basal[2]   = { { &lists.basal, Q1d_gauss }, { &lists.basal_margin, Q1d_margin } },
                lateral[2] = { { &lists.lateral, Q1d_gauss }, { &lists.lateral_margin, Q1d_margin } };

  CeedVector geometry, load;
  PetscCall(create_geometry(app, &geometry));
  PetscCallCeed(ceed, CeedVectorCreate(ceed, size, &load));
  PetscCallCeed(ceed, CeedVectorSetValue(load, 0.0));
  d->setup_time[CeedData::SETUP_GEOMETRY] = elapsed(&t);

  if (d->n_elements > 0) {
    const Problem &problem = *app->problem;

    CeedOperator volume_residual, volume_jacobian;
    PetscCall(setup_volume(app, lists, geometry, load, &volume_residual, &volume_jacobian));

    PetscCallCeed(ceed, CeedOperatorCreateComposite(ceed, &d->op_residual));
    PetscCallCeed(ceed, CeedOperatorCreateComposite(ceed, &d->op_jacobian));
    PetscCallCeed(ceed, CeedOperatorCompositeAddSub(d->op_residual, volume_residual));
    PetscCallCeed(ceed, CeedOperatorCompositeAddSub(d->op_jacobian, volume_jacobian));
    PetscCallCeed(ceed, CeedOperatorDestroy(&volume_residual));
    PetscCallCeed(ceed, CeedOperatorDestroy(&volume_jacobian));
    d->setup_time[CeedData::SETUP_VOLUME] = elapsed(&t);

    for (const auto &set : basal) {
      if (problem.sliding and not set.faces->empty()) {
        CeedOperator basal_residual, basal_jacobian;
        PetscCall(setup_basal(app, *set.faces, set.Q1d, geometry, &basal_residual, &basal_jacobian));
        PetscCallCeed(ceed, CeedOperatorCompositeAddSub(d->op_residual, basal_residual));
        PetscCallCeed(ceed, CeedOperatorCompositeAddSub(d->op_jacobian, basal_jacobian));
        PetscCallCeed(ceed, CeedOperatorDestroy(&basal_residual));
        PetscCallCeed(ceed, CeedOperatorDestroy(&basal_jacobian));
      }
    }

    PetscCallCeed(ceed, CeedOperatorGetContextFieldLabel(d->op_jacobian, "newton", &d->newton_label));
    d->setup_time[CeedData::SETUP_BASAL] = elapsed(&t);

    // Neumann terms
    if (d->jacobian_only) {
      // nothing to do
    } else {
    if (problem.has_base_load) {
      for (const auto &set : basal) {
        PetscCall(add_face_load(app, *set.faces, set.Q1d, LOAD_BASE, geometry, load));
      }
    }
    if (problem.has_surface_load) {
      PetscCall(add_face_load(app, lists.top, Q1d_gauss, LOAD_SURFACE, geometry, load));
    }
    if (problem.ocean_pressure) {
      for (const auto &set : lateral) {
        PetscCall(add_face_load(app, *set.faces, set.Q1d, LOAD_OCEAN_PRESSURE, geometry, load));
      }
    }
    if (problem.has_lateral_load) {
      for (const auto &set : lateral) {
        PetscCall(add_face_load(app, *set.faces, set.Q1d, LOAD_LATERAL, geometry, load));
      }
    }
    } // end of "if (not d->jacobian_only)"
  }

  // convert the load vector to a PETSc global vector
  if (not d->jacobian_only) {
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
  d->setup_time[CeedData::SETUP_LOADS] = elapsed(&t);

  if (d->fixed) {
    PetscCall(setup_coo_fixed(app, lists));
  } else {
    PetscCall(setup_coo(app));
  }
  d->setup_time[CeedData::SETUP_COO] = elapsed(&t);

  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * libCEED data of a coarse level of the multigrid preconditioner.
 *
 * PETSc calls the Jacobian callback of SNES for the grid of each level if coarse
 * operators are not Galerkin products (-bp_pc_mg_galerkin none), with the solution
 * restricted to that grid: see KSPComputeOperators_SNES() in PETSc. This is how PISM gets
 * its coarse operators. The first such call for a level creates what the Jacobian needs
 * there: the same objects as on the finest grid, built by the same code from the 2D
 * inputs, the number of vertical levels of this grid and the ice hardness restricted to
 * it (blatter_restriction_hook() in grid.cc), and the sparsity pattern of `J`.
 *
 * Coarse-level data are destroyed with the data of the finest level (ceed_destroy()), so
 * they follow changes of the geometry.
 */
PetscErrorCode ceed_level(BlatterApp *app, DM da, Mat J, CeedData **result) {
  PetscFunctionBeginUser;
  CeedData *fine = app->ceed;

  PetscInt level = 0;
  PetscCall(DMGetCoarsenLevel(da, &level));
  PetscCheck(level > 0, app->comm, PETSC_ERR_ARG_WRONG, "expected the grid of a coarse level");

  auto found = fine->coarse.find(level);
  if (found != fine->coarse.end() and found->second->target == J) {
    *result = found->second;
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  PetscLogDouble t;
  PetscCall(PetscTime(&t));

  // a different matrix (a new preconditioner): start over
  if (found != fine->coarse.end()) {
    PetscCall(destroy_data(found->second));
    CeedDestroy(&found->second->ceed);
    delete found->second;
    fine->coarse.erase(found);
  }

  CeedData *d      = new CeedData;
  d->level         = level;
  d->jacobian_only = true;
  d->target        = J;
  PetscCallCeed(fine->ceed, CeedReferenceCopy(fine->ceed, &d->ceed));
  fine->coarse[level] = d;

  {
    LevelScope scope(app, da, d);
    PetscCall(setup_data(app));
  }

  KeptMatrix &kept = kept_matrix(level);
  if (not d->pattern_kept) {
    // MatSetPreallocationCOO() is allowed to modify its arguments, which are not needed
    // after this
    PetscCall(MatSetPreallocationCOO(J, d->coo_size, d->coo_i.data(), d->coo_j.data()));
    PetscCall(MatSetOption(J, MAT_SYMMETRIC, PETSC_TRUE));

    PetscBool keep = PETSC_FALSE;
    PetscCall(PetscOptionsGetBool(NULL, NULL, "-keep_matrix", &keep, NULL));
    PetscCall(MatDestroy(&kept.J));
    if (keep or d->fixed) {
      kept.J = J;
      PetscCall(PetscObjectReference((PetscObject)J));
      kept.signature     = d->pattern_signature;
      kept.coo_ceed_size = d->coo_ceed_size;
      kept.coo_size      = d->coo_size;
    }
  } else {
    // this matrix was assembled (and used in matrix products) before: see the comment
    // about copying values to the host in ceed_jacobian()
    PetscCall(PetscObjectGetId((PetscObject)J, &d->synced_matrix));
  }
  // not needed any more
  std::vector<PetscInt>().swap(d->coo_i);
  std::vector<PetscInt>().swap(d->coo_j);

  fine->coarse_setup_time += elapsed(&t);

  *result = d;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ceed_report(BlatterApp *app) {
  PetscFunctionBeginUser;
  CeedData *d = app->ceed;

  const char *resource;
  PetscCallCeed(d->ceed, CeedGetResource(d->ceed, &resource));

  PetscInt local[6] = { d->n_elements, d->n_basal, d->n_top, d->n_lateral, d->n_basal_margin, d->n_lateral_margin },
           global[6];
  PetscCallMPI(MPI_Allreduce(local, global, 6, MPIU_INT, MPI_SUM, app->comm));

  PetscCall(PetscPrintf(app->comm,
                        "libCEED: resource %s, %d elements, faces in face operators: %d basal, %d top, %d lateral\n",
                        resource, (int)global[0], (int)global[1], (int)global[2], (int)global[3]));
  if (is_gpu_resource(resource)) {
    PetscInt    id = -1, ids[2], minmax[2];
    PetscMPIInt size;
    PetscCall(petsc_gpu_id(&id));
    ids[0] = -id;
    ids[1] = id;
    PetscCallMPI(MPI_Allreduce(ids, minmax, 2, MPIU_INT, MPI_MAX, app->comm));
    PetscCallMPI(MPI_Comm_size(app->comm, &size));
    PetscCall(PetscPrintf(app->comm, "libCEED: %d MPI rank(s) using GPUs %d to %d (the resource above is the one of rank 0)\n",
                          (int)size, (int)-minmax[0], (int)minmax[1]));
  }
  if (global[4] + global[5] > 0) {
    PetscCall(PetscPrintf(app->comm,
                          "libCEED: faces using the %d-point quadrature: %d basal (grounding line), %d lateral "
                          "(partially submerged)\n",
                          (int)(Q1d_margin * Q1d_margin), (int)global[4], (int)global[5]));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ceed_get_masks(BlatterApp *app, Vec *free, Vec *prescribed) {
  PetscFunctionBeginUser;
  *free       = app->ceed->mask;
  *prescribed = app->ceed->not_mask;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ceed_report_setup_times(BlatterApp *app) {
  PetscFunctionBeginUser;
  const double *t     = app->ceed->setup_time;
  double        total = 0.0;
  for (int k = 0; k < CeedData::SETUP_N; ++k) {
    total += t[k];
  }
  PetscCall(PetscPrintf(app->comm,
                        "  libCEED setup %8.3f s: boundary conditions %.3f, element lists %.3f, geometry vector %.3f,\n"
                        "                             volume operators %.3f, basal operators %.3f, loads %.3f, COO pattern %.3f\n",
                        total, t[CeedData::SETUP_BC], t[CeedData::SETUP_LISTS], t[CeedData::SETUP_GEOMETRY],
                        t[CeedData::SETUP_VOLUME], t[CeedData::SETUP_BASAL], t[CeedData::SETUP_LOADS],
                        t[CeedData::SETUP_COO]));
  if (not app->ceed->coarse.empty()) {
    PetscCall(PetscPrintf(app->comm, "  (libCEED setup of %d coarse level(s), a part of the solve: %.3f s)\n",
                          (int)app->ceed->coarse.size(), app->ceed->coarse_setup_time));
  }
  if (app->ceed->pattern_kept) {
    PetscCall(PetscPrintf(app->comm, app->ceed->fixed ? "  (the matrix has the pattern of the whole grid: kept it)\n" :
                                                       "  (the sparsity pattern did not change: kept the matrix)\n"));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Destroy everything in `d` except for the Ceed object, including data of coarse levels. */
static PetscErrorCode destroy_data(CeedData *d) {
  PetscFunctionBeginUser;

  for (auto &level : d->coarse) {
    PetscCall(destroy_data(level.second));
    CeedDestroy(&level.second->ceed);
    delete level.second;
  }
  d->coarse.clear();

  PetscCall(VecDestroy(&d->X_local));
  PetscCall(VecDestroy(&d->Y_local));
  PetscCall(VecDestroy(&d->work));
  PetscCall(VecDestroy(&d->mask));
  PetscCall(VecDestroy(&d->not_mask));
  PetscCall(VecDestroy(&d->bc));
  PetscCall(VecDestroy(&d->mask_local));
  PetscCall(VecDestroy(&d->bc_local));
  PetscCall(VecDestroy(&d->load));

  CeedVectorDestroy(&d->coo_values);
  CeedVectorDestroy(&d->coo_ones);
  CeedVectorDestroy(&d->coo_full);
  CeedVectorDestroy(&d->diag_values);
  CeedVectorDestroy(&d->coo_factor);
  CeedVectorDestroy(&d->coo_blocks);
  CeedElemRestrictionDestroy(&d->gather);
  CeedElemRestrictionDestroy(&d->scatter);
  CeedElemRestrictionDestroy(&d->diag_scatter);
  CeedVectorDestroy(&d->x);
  CeedVectorDestroy(&d->y);
  CeedVectorDestroy(&d->state);
  CeedOperatorDestroy(&d->op_residual);
  CeedOperatorDestroy(&d->op_jacobian);
  CeedQFunctionContextDestroy(&d->context);
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ceed_destroy(BlatterApp *app, bool keep_ceed) {
  PetscFunctionBeginUser;
  CeedData *d = app->ceed;

  PetscCall(destroy_data(d));
  if (not keep_ceed) {
    // see -keep_matrix
    PetscCall(kept_matrices_destroy());
  }
  if (keep_ceed) {
    saved_ceed = d->ceed;
  } else {
    CeedDestroy(&d->ceed);
  }

  delete d;
  app->ceed = nullptr;
  PetscFunctionReturn(PETSC_SUCCESS);
}
