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

/* Setup QFunctions: compute quadrature data from nodal coordinates and nodal inputs.
 *
 * These replace fem::Q1Element3::reset() and fem::Q1Element3Face::reset() in PISM.
 *
 * Volume quadrature data (BLATTER_QDATA_VOLUME_SIZE values per quadrature point):
 *
 *   0      W = (quadrature weight) * det(J) / scaling
 *   1..9   dXdx[d][c] = d(xi_d) / d(x_c), the inverse of the Jacobian of the map from the
 *          reference element
 *   10     ice hardness B
 *
 * Face quadrature data (BLATTER_QDATA_FACE_SIZE values):
 *
 *   0      W = (quadrature weight) * |n| / scaling, where n is the cross product of tangent vectors
 *   1..3   unit normal
 *
 * Basal quadrature data (BLATTER_QDATA_BASAL_SIZE values):
 *
 *   0      W (see above)
 *   1      basal yield stress tauc
 *   2      floatation function (ice is grounded if it is non-positive)
 */

#ifndef BLATTER_QFUNCTIONS_SETUP_H
#define BLATTER_QFUNCTIONS_SETUP_H

#include "common.h"

#ifndef BLATTER_QDATA_VOLUME_SIZE
#define BLATTER_QDATA_VOLUME_SIZE 11
#define BLATTER_QDATA_FACE_SIZE 4
#define BLATTER_QDATA_BASAL_SIZE 3
#endif

/* Inputs: "dx" (gradient of nodal coordinates, 3 components), "weight", "B" (ice hardness).
 * Output: "qdata".
 */
CEED_QFUNCTION(SetupVolume)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context       = (const BlatterContext *)ctx;
  const CeedScalar(*J)[3][CEED_Q_VLA] = (const CeedScalar(*)[3][CEED_Q_VLA])in[0];
  const CeedScalar *w                 = in[1];
  const CeedScalar *B                 = in[2];
  CeedScalar(*qdata)[CEED_Q_VLA]      = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    /* M[c][d] = d(x_c) / d(xi_d) */
    const CeedScalar M[3][3] = {
        {J[0][0][i], J[1][0][i], J[2][0][i]},
        {J[0][1][i], J[1][1][i], J[2][1][i]},
        {J[0][2][i], J[1][2][i], J[2][2][i]}
    };
    const CeedScalar det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
                            M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]));

    qdata[0][i] = w[i] * det / context->scaling;

    qdata[1][i] = (M[1][1] * M[2][2] - M[1][2] * M[2][1]) / det;
    qdata[2][i] = (M[0][2] * M[2][1] - M[0][1] * M[2][2]) / det;
    qdata[3][i] = (M[0][1] * M[1][2] - M[0][2] * M[1][1]) / det;

    qdata[4][i] = (M[1][2] * M[2][0] - M[1][0] * M[2][2]) / det;
    qdata[5][i] = (M[0][0] * M[2][2] - M[0][2] * M[2][0]) / det;
    qdata[6][i] = (M[0][2] * M[1][0] - M[0][0] * M[1][2]) / det;

    qdata[7][i] = (M[1][0] * M[2][1] - M[1][1] * M[2][0]) / det;
    qdata[8][i] = (M[0][1] * M[2][0] - M[0][0] * M[2][1]) / det;
    qdata[9][i] = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) / det;

    qdata[10][i] = B[i];
  }
  return CEED_ERROR_SUCCESS;
}

/* Weight and unit normal of a face. The normal is the cross product of the tangent vectors
 * d(x)/d(xi_0) and d(x)/d(xi_1); the order of face nodes determines its direction.
 */
CEED_QFUNCTION_HELPER void blatter_face_geometry(CeedInt Q, const CeedScalar(*J)[3][CEED_Q_VLA], CeedInt i, CeedScalar *magnitude,
                                                 CeedScalar normal[3]) {
  const CeedScalar t0[3] = {J[0][0][i], J[0][1][i], J[0][2][i]}, t1[3] = {J[1][0][i], J[1][1][i], J[1][2][i]};

  normal[0] = t0[1] * t1[2] - t0[2] * t1[1];
  normal[1] = t0[2] * t1[0] - t0[0] * t1[2];
  normal[2] = t0[0] * t1[1] - t0[1] * t1[0];

  *magnitude = sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);

  normal[0] /= *magnitude;
  normal[1] /= *magnitude;
  normal[2] /= *magnitude;
}

/* Inputs: "dx" (gradient of nodal coordinates on a face, 3 components), "weight".
 * Output: "qdata".
 */
CEED_QFUNCTION(SetupFace)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context       = (const BlatterContext *)ctx;
  const CeedScalar(*J)[3][CEED_Q_VLA] = (const CeedScalar(*)[3][CEED_Q_VLA])in[0];
  const CeedScalar *w                 = in[1];
  CeedScalar(*qdata)[CEED_Q_VLA]      = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    CeedScalar magnitude, normal[3];

    blatter_face_geometry(Q, J, i, &magnitude, normal);

    qdata[0][i] = w[i] * magnitude / context->scaling;
    qdata[1][i] = normal[0];
    qdata[2][i] = normal[1];
    qdata[3][i] = normal[2];
  }
  return CEED_ERROR_SUCCESS;
}

/* Inputs: "dx" (gradient of nodal coordinates on a face), "weight", "tauc_f" (basal yield
 * stress and the floatation function).
 * Output: "qdata".
 */
CEED_QFUNCTION(SetupBasal)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context       = (const BlatterContext *)ctx;
  const CeedScalar(*J)[3][CEED_Q_VLA] = (const CeedScalar(*)[3][CEED_Q_VLA])in[0];
  const CeedScalar *w                 = in[1];
  const CeedScalar(*tf)[CEED_Q_VLA]   = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  CeedScalar(*qdata)[CEED_Q_VLA]      = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    CeedScalar magnitude, normal[3];

    blatter_face_geometry(Q, J, i, &magnitude, normal);

    qdata[0][i] = w[i] * magnitude / context->scaling;
    qdata[1][i] = tf[0][i];
    qdata[2][i] = tf[1][i];
  }
  return CEED_ERROR_SUCCESS;
}

/* Coordinates of quadrature points (used to evaluate forcing terms of manufactured
 * solutions on the host).
 *
 * Input: "x" (nodal coordinates, interpolated). Output: "xq".
 */
CEED_QFUNCTION(Coordinates)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const CeedScalar(*x)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  CeedScalar(*xq)[CEED_Q_VLA]      = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    xq[0][i] = x[0][i];
    xq[1][i] = x[1][i];
    xq[2][i] = x[2][i];
  }
  return CEED_ERROR_SUCCESS;
}

#endif /* BLATTER_QFUNCTIONS_SETUP_H */
