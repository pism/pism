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

/* QFunctions of the MOLHO stress balance (see molho-common.h for the equations).
 *
 * Quadrature data (MOLHO_QDATA_SIZE values per quadrature point):
 *
 *   0      W = (quadrature weight) * det(J) / scaling
 *   1..4   dXdx[d][c] = d(xi_d) / d(x_c): 1: xi_0, x; 2: xi_0, y; 3: xi_1, x; 4: xi_1, y
 *   5      ice thickness H
 *   6      ice hardness B
 *   7      basal yield stress tauc
 *   8      D = 1 / (H^2 + H_reg^2)  (thin ice, see molho-common.h)
 *   9      the spring coefficient sigma
 */

#ifndef BLATTER_QFUNCTIONS_MOLHO_H
#define BLATTER_QFUNCTIONS_MOLHO_H

#include "molho-common.h"

#ifndef MOLHO_QDATA_SIZE
#define MOLHO_QDATA_SIZE 10
#endif

/* Values and gradients of the four components at the quadrature point i. */
CEED_QFUNCTION_HELPER void molho_point(CeedInt Q, const CeedScalar(*u)[CEED_Q_VLA], const CeedScalar(*du)[4][CEED_Q_VLA],
                                       const CeedScalar(*qdata)[CEED_Q_VLA], CeedInt i, CeedScalar q[4], CeedScalar G[4][2]) {
  for (CeedInt c = 0; c < 4; c++) {
    q[c] = u[c][i];
    for (CeedInt k = 0; k < 2; k++) {
      G[c][k] = du[0][c][i] * qdata[1 + k][i] + du[1][c][i] * qdata[3 + k][i];
    }
  }
}

/* Multiply f and F by the weight (and F by the transpose of dXdx) and store in the output. */
CEED_QFUNCTION_HELPER void molho_store(CeedInt Q, const CeedScalar f[4], const CeedScalar F[4][2], const CeedScalar(*qdata)[CEED_Q_VLA],
                                       CeedInt i, CeedScalar(*v)[CEED_Q_VLA], CeedScalar(*dv)[4][CEED_Q_VLA]) {
  const CeedScalar W = qdata[0][i];

  for (CeedInt c = 0; c < 4; c++) {
    v[c][i] = W * f[c];
    for (CeedInt d = 0; d < 2; d++) {
      dv[d][c][i] = W * (qdata[1 + 2 * d][i] * F[c][0] + qdata[2 + 2 * d][i] * F[c][1]);
    }
  }
}

/* Quadrature data.
 *
 * Inputs: "dx" (gradient of nodal coordinates, 2 components), "weight", "fields" (ice
 * thickness, ice hardness, basal yield stress, the spring coefficient). Output: "qdata".
 */
CEED_QFUNCTION(MolhoSetup)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const MolhoContext *context         = (const MolhoContext *)ctx;
  const CeedScalar(*J)[2][CEED_Q_VLA] = (const CeedScalar(*)[2][CEED_Q_VLA])in[0];
  const CeedScalar *w                 = in[1];
  const CeedScalar(*fields)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  CeedScalar(*qdata)[CEED_Q_VLA]        = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    /* M[c][d] = d(x_c) / d(xi_d) */
    const CeedScalar M[2][2] = {
        {J[0][0][i], J[1][0][i]},
        {J[0][1][i], J[1][1][i]}
    };
    const CeedScalar det = M[0][0] * M[1][1] - M[0][1] * M[1][0];

    qdata[0][i] = w[i] * det / context->physics.scaling;

    qdata[1][i] = M[1][1] / det;
    qdata[2][i] = -M[0][1] / det;
    qdata[3][i] = -M[1][0] / det;
    qdata[4][i] = M[0][0] / det;

    qdata[5][i] = fields[0][i];
    qdata[6][i] = fields[1][i];
    qdata[7][i] = fields[2][i];

    qdata[8][i] = 1.0 / (fields[0][i] * fields[0][i] + context->H_reg2);
    qdata[9][i] = fields[3][i];
  }
  return CEED_ERROR_SUCCESS;
}

/* Coordinates of quadrature points. Input: "x" (2 components). Output: "xq". */
CEED_QFUNCTION(MolhoCoordinates)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const CeedScalar(*x)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  CeedScalar(*xq)[CEED_Q_VLA]      = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    xq[0][i] = x[0][i];
    xq[1][i] = x[1][i];
  }
  return CEED_ERROR_SUCCESS;
}

/* The residual. Inputs: "u", "du" (values and gradients of the 4 unknowns), "qdata".
 * Outputs: "v", "dv".
 */
CEED_QFUNCTION(MolhoResidual)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const MolhoContext *context          = (const MolhoContext *)ctx;
  const CeedScalar(*u)[CEED_Q_VLA]     = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*du)[4][CEED_Q_VLA] = (const CeedScalar(*)[4][CEED_Q_VLA])in[1];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];
  CeedScalar(*dv)[4][CEED_Q_VLA]       = (CeedScalar(*)[4][CEED_Q_VLA])out[1];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    CeedScalar q[4], G[4][2], f[4], F[4][2];

    molho_point(Q, u, du, qdata, i, q, G);
    molho_residual(context, q, G, qdata[5][i], qdata[6][i], qdata[7][i], qdata[8][i], qdata[9][i], f, F);
    molho_store(Q, f, F, qdata, i, v, dv);
  }
  return CEED_ERROR_SUCCESS;
}

/* Linearization of the residual. Inputs: "du", "ddu" (values and gradients of the
 * increment), "u", "gu" (values and gradients at the current state), "qdata". Outputs: "dv",
 * "ddv".
 */
CEED_QFUNCTION(MolhoJacobian)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const MolhoContext *context           = (const MolhoContext *)ctx;
  const CeedScalar(*du)[CEED_Q_VLA]     = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*ddu)[4][CEED_Q_VLA] = (const CeedScalar(*)[4][CEED_Q_VLA])in[1];
  const CeedScalar(*u)[CEED_Q_VLA]      = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  const CeedScalar(*gu)[4][CEED_Q_VLA]  = (const CeedScalar(*)[4][CEED_Q_VLA])in[3];
  const CeedScalar(*qdata)[CEED_Q_VLA]  = (const CeedScalar(*)[CEED_Q_VLA])in[4];
  CeedScalar(*dv)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];
  CeedScalar(*ddv)[4][CEED_Q_VLA]       = (CeedScalar(*)[4][CEED_Q_VLA])out[1];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    CeedScalar q[4], G[4][2], dq[4], dG[4][2], df[4], dF[4][2];

    molho_point(Q, u, gu, qdata, i, q, G);
    molho_point(Q, du, ddu, qdata, i, dq, dG);
    molho_jacobian(context, q, G, dq, dG, qdata[5][i], qdata[6][i], qdata[7][i], qdata[8][i], qdata[9][i], df, dF);
    molho_store(Q, df, dF, qdata, i, dv, ddv);
  }
  return CEED_ERROR_SUCCESS;
}

/* The driving stress (a part of the load vector). Inputs: "ds" (gradient of the surface
 * elevation), "qdata". Output: "v".
 */
CEED_QFUNCTION(MolhoDrivingStress)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const MolhoContext *context          = (const MolhoContext *)ctx;
  const CeedScalar(*ds)[CEED_Q_VLA]    = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    const CeedScalar s_x = ds[0][i] * qdata[1][i] + ds[1][i] * qdata[3][i], s_y = ds[0][i] * qdata[2][i] + ds[1][i] * qdata[4][i];
    const CeedScalar C = qdata[0][i] * context->physics.rho_ice_g * qdata[5][i];

    v[0][i] = C * s_x;
    v[1][i] = C * s_y;
    v[2][i] = 0.0;
    v[3][i] = 0.0;
  }
  return CEED_ERROR_SUCCESS;
}

/* "Rock cannot push ice": a correction of the driving stress (a part of the load vector;
 * see molho_rock_clip() in molho.hh). Inputs: "dc" (derivatives of a field with two
 * components and four values per element that are not shared with other elements: the
 * corrections of the differences of the surface elevation along x and along y), "qdata".
 * Output: "v".
 */
CEED_QFUNCTION(MolhoRockClip)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const MolhoContext *context          = (const MolhoContext *)ctx;
  const CeedScalar(*dc)[2][CEED_Q_VLA] = (const CeedScalar(*)[2][CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    const CeedScalar c_x = dc[0][0][i] * qdata[1][i] + dc[1][0][i] * qdata[3][i],
                     c_y = dc[0][1][i] * qdata[2][i] + dc[1][1][i] * qdata[4][i];
    const CeedScalar C   = qdata[0][i] * context->physics.rho_ice_g * qdata[5][i];

    v[0][i] = -C * c_x;
    v[1][i] = -C * c_y;
    v[2][i] = 0.0;
    v[3][i] = 0.0;
  }
  return CEED_ERROR_SUCCESS;
}

/* A source term given at quadrature points: the right hand side of the equations, so it
 * enters the residual with the minus sign. Inputs: "F" (4 components), "qdata". Output: "v".
 */
CEED_QFUNCTION(MolhoSource)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const CeedScalar(*F)[CEED_Q_VLA]     = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    for (CeedInt c = 0; c < 4; c++) {
      v[c][i] = -qdata[0][i] * F[c][i];
    }
  }
  return CEED_ERROR_SUCCESS;
}

/* Invert 4 x 4 blocks, one per node (the block diagonal of the Jacobian). Inputs: "c0",
 * "c1", "c2", "c3": columns of blocks, i.e. the component r of "c2" is the entry (r, 2).
 * Output: "inverse", 16 components, row-major.
 *
 * Gauss-Jordan elimination with partial pivoting. A singular block gives values that are
 * not finite: the caller checks.
 */
CEED_QFUNCTION(MolhoInvertBlocks)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const CeedScalar(*c0)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*c1)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  const CeedScalar(*c2)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  const CeedScalar(*c3)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[3];
  CeedScalar(*inverse)[CEED_Q_VLA]  = (CeedScalar(*)[CEED_Q_VLA])out[0];

  /* no CeedPragmaSIMD: the pivot search does not vectorize */
  for (CeedInt i = 0; i < Q; i++) {
    CeedScalar A[4][8];

    for (CeedInt r = 0; r < 4; r++) {
      A[r][0] = c0[r][i];
      A[r][1] = c1[r][i];
      A[r][2] = c2[r][i];
      A[r][3] = c3[r][i];
      for (CeedInt k = 0; k < 4; k++) {
        A[r][4 + k] = (r == k) ? 1.0 : 0.0;
      }
    }

    for (CeedInt p = 0; p < 4; p++) {
      CeedInt    pivot = p;
      CeedScalar big   = fabs(A[p][p]);
      for (CeedInt r = p + 1; r < 4; r++) {
        if (fabs(A[r][p]) > big) {
          big   = fabs(A[r][p]);
          pivot = r;
        }
      }
      if (pivot != p) {
        for (CeedInt k = 0; k < 8; k++) {
          const CeedScalar t = A[p][k];
          A[p][k]            = A[pivot][k];
          A[pivot][k]        = t;
        }
      }
      {
        const CeedScalar s = 1.0 / A[p][p];
        for (CeedInt k = 0; k < 8; k++) {
          A[p][k] *= s;
        }
      }
      for (CeedInt r = 0; r < 4; r++) {
        if (r != p) {
          const CeedScalar f = A[r][p];
          for (CeedInt k = 0; k < 8; k++) {
            A[r][k] -= f * A[p][k];
          }
        }
      }
    }

    for (CeedInt r = 0; r < 4; r++) {
      for (CeedInt k = 0; k < 4; k++) {
        inverse[4 * r + k][i] = A[r][4 + k];
      }
    }
  }
  return CEED_ERROR_SUCCESS;
}

/* Multiply by 4 x 4 blocks, one per node. Inputs: "x" (4 components), "blocks" (16
 * components, row-major). Output: "y".
 */
CEED_QFUNCTION(MolhoApplyBlocks)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const CeedScalar(*x)[CEED_Q_VLA]      = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*blocks)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*y)[CEED_Q_VLA]            = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    for (CeedInt r = 0; r < 4; r++) {
      y[r][i] = blocks[4 * r][i] * x[0][i] + blocks[4 * r + 1][i] * x[1][i] + blocks[4 * r + 2][i] * x[2][i] +
                blocks[4 * r + 3][i] * x[3][i];
    }
  }
  return CEED_ERROR_SUCCESS;
}

#endif /* BLATTER_QFUNCTIONS_MOLHO_H */
