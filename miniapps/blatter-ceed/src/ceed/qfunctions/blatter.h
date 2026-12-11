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

/* The Blatter-Pattyn stress balance: residual and its linearization.
 *
 * Direct ports of Blatter::residual_f(), Blatter::jacobian_f(), Blatter::residual_basal()
 * and Blatter::jacobian_basal() in PISM. Loops over test (and trial) functions are gone:
 * a QFunction returns the "flux" at a quadrature point and libCEED applies the transpose
 * of the basis.
 */

#ifndef BLATTER_QFUNCTIONS_BLATTER_H
#define BLATTER_QFUNCTIONS_BLATTER_H

#include "common.h"

/* Compute partial derivatives of u and v with respect to x, y, z using reference
 * gradients and the inverse of the Jacobian of the coordinate map.
 *
 * Output: G[c][k] is the derivative of component c (0: u, 1: v) in the direction k.
 */
CEED_QFUNCTION_HELPER void blatter_gradient(CeedInt Q, const CeedScalar(*du)[2][CEED_Q_VLA], const CeedScalar(*qdata)[CEED_Q_VLA],
                                            CeedInt i, CeedScalar G[2][3]) {
  for (CeedInt c = 0; c < 2; c++) {
    for (CeedInt k = 0; k < 3; k++) {
      G[c][k] = du[0][c][i] * qdata[1 + k][i] + du[1][c][i] * qdata[4 + k][i] + du[2][c][i] * qdata[7 + k][i];
    }
  }
}

/* Multiply fluxes F[c][k] by the weight and the transpose of dXdx and store in the output. */
CEED_QFUNCTION_HELPER void blatter_store_flux(CeedInt Q, const CeedScalar F[2][3], const CeedScalar(*qdata)[CEED_Q_VLA], CeedInt i,
                                              CeedScalar(*dv)[2][CEED_Q_VLA]) {
  const CeedScalar W = qdata[0][i];

  for (CeedInt c = 0; c < 2; c++) {
    for (CeedInt d = 0; d < 3; d++) {
      dv[d][c][i] = W * (qdata[1 + 3 * d][i] * F[c][0] + qdata[2 + 3 * d][i] * F[c][1] + qdata[3 + 3 * d][i] * F[c][2]);
    }
  }
}

/* Volume residual.
 *
 * Inputs: "du" (gradient of the velocity), "qdata". Output: "dv".
 */
CEED_QFUNCTION(Residual)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context        = (const BlatterContext *)ctx;
  const CeedScalar(*du)[2][CEED_Q_VLA] = (const CeedScalar(*)[2][CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*dv)[2][CEED_Q_VLA]       = (CeedScalar(*)[2][CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    CeedScalar G[2][3], eta, deta;

    blatter_gradient(Q, du, qdata, i, G);

    const CeedScalar ux = G[0][0], uy = G[0][1], uz = G[0][2], vx = G[1][0], vy = G[1][1], vz = G[1][2];

    blatter_viscosity(context, qdata[10][i], blatter_gamma(ux, uy, uz, vx, vy, vz), &eta, &deta);

    const CeedScalar F[2][3] = {
        {eta * (4.0 * ux + 2.0 * vy), eta * (uy + vx),             eta * uz},
        {eta * (uy + vx),             eta * (2.0 * ux + 4.0 * vy), eta * vz}
    };

    blatter_store_flux(Q, F, qdata, i, dv);
  }
  return CEED_ERROR_SUCCESS;
}

/* Linearization of the volume residual (Newton or Picard, depending on context->newton).
 *
 * Inputs: "ddu" (gradient of the increment), "du" (gradient of the velocity at the current
 * state), "qdata". Output: "ddv".
 */
CEED_QFUNCTION(Jacobian)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context         = (const BlatterContext *)ctx;
  const CeedScalar(*ddu)[2][CEED_Q_VLA] = (const CeedScalar(*)[2][CEED_Q_VLA])in[0];
  const CeedScalar(*du)[2][CEED_Q_VLA]  = (const CeedScalar(*)[2][CEED_Q_VLA])in[1];
  const CeedScalar(*qdata)[CEED_Q_VLA]  = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  CeedScalar(*ddv)[2][CEED_Q_VLA]       = (CeedScalar(*)[2][CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    CeedScalar G[2][3], dG[2][3], eta, deta;

    blatter_gradient(Q, du, qdata, i, G);
    blatter_gradient(Q, ddu, qdata, i, dG);

    const CeedScalar ux = G[0][0], uy = G[0][1], uz = G[0][2], vx = G[1][0], vy = G[1][1], vz = G[1][2];
    const CeedScalar dux = dG[0][0], duy = dG[0][1], duz = dG[0][2], dvx = dG[1][0], dvy = dG[1][1], dvz = dG[1][2];

    blatter_viscosity(context, qdata[10][i], blatter_gamma(ux, uy, uz, vx, vy, vz), &eta, &deta);

    /* variation of gamma */
    const CeedScalar dgamma = ((2.0 * ux + vy) * dux + (2.0 * vy + ux) * dvy + 0.5 * (uy + vx) * (duy + dvx) + 0.5 * uz * duz + 0.5 * vz * dvz);
    /* variation of the viscosity */
    const CeedScalar d_eta = context->newton * deta * dgamma;

    const CeedScalar F[2][3] = {
        {eta * (4.0 * dux + 2.0 * dvy) + d_eta * (4.0 * ux + 2.0 * vy), eta * (duy + dvx) + d_eta * (uy + vx),                         eta * duz + d_eta * uz},
        {eta * (duy + dvx) + d_eta * (uy + vx),                         eta * (2.0 * dux + 4.0 * dvy) + d_eta * (2.0 * ux + 4.0 * vy), eta * dvz + d_eta * vz}
    };

    blatter_store_flux(Q, F, qdata, i, ddv);
  }
  return CEED_ERROR_SUCCESS;
}

/* Basal sliding.
 *
 * Inputs: "u" (velocity), "qdata" (basal quadrature data). Output: "v".
 */
CEED_QFUNCTION(BasalResidual)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context        = (const BlatterContext *)ctx;
  const CeedScalar(*u)[CEED_Q_VLA]     = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    const CeedScalar W = qdata[0][i], tauc = qdata[1][i], floatation = qdata[2][i];
    CeedScalar       beta = 0.0, dbeta = 0.0;

    if (floatation <= 0.0) {
      blatter_sliding(context, tauc, u[0][i], u[1][i], &beta, &dbeta);
    }

    v[0][i] = W * beta * u[0][i];
    v[1][i] = W * beta * u[1][i];
  }
  return CEED_ERROR_SUCCESS;
}

/* Linearization of the basal sliding term.
 *
 * Inputs: "du" (increment), "u" (velocity at the current state), "qdata". Output: "dv".
 */
CEED_QFUNCTION(BasalJacobian)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context        = (const BlatterContext *)ctx;
  const CeedScalar(*du)[CEED_Q_VLA]    = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*u)[CEED_Q_VLA]     = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[2];
  CeedScalar(*dv)[CEED_Q_VLA]          = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    const CeedScalar W = qdata[0][i], tauc = qdata[1][i], floatation = qdata[2][i];
    CeedScalar       beta = 0.0, dbeta = 0.0;

    if (floatation <= 0.0) {
      blatter_sliding(context, tauc, u[0][i], u[1][i], &beta, &dbeta);
    }

    const CeedScalar u_du = u[0][i] * du[0][i] + u[1][i] * du[1][i];

    dv[0][i] = W * (beta * du[0][i] + dbeta * u_du * u[0][i]);
    dv[1][i] = W * (beta * du[1][i] + dbeta * u_du * u[1][i]);
  }
  return CEED_ERROR_SUCCESS;
}

#endif /* BLATTER_QFUNCTIONS_BLATTER_H */
