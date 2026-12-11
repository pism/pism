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

/* Terms of the residual that do not depend on the solution: driving stress, ocean
 * pressure at marine ice margins, forcing terms of manufactured solutions.
 *
 * These are applied once (per geometry) and stored in a "load" vector.
 *
 * Ports of Blatter::residual_source_term() and Blatter::residual_lateral() in PISM.
 */

#ifndef BLATTER_QFUNCTIONS_LOADS_H
#define BLATTER_QFUNCTIONS_LOADS_H

#include "common.h"

/* Driving stress: F = rho g grad(s).
 *
 * Inputs: "ds" (gradient of the surface elevation), "qdata" (volume). Output: "v".
 */
CEED_QFUNCTION(DrivingStress)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context        = (const BlatterContext *)ctx;
  const CeedScalar(*ds)[CEED_Q_VLA]    = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    const CeedScalar W   = qdata[0][i];
    const CeedScalar s_x = ds[0][i] * qdata[1][i] + ds[1][i] * qdata[4][i] + ds[2][i] * qdata[7][i];
    const CeedScalar s_y = ds[0][i] * qdata[2][i] + ds[1][i] * qdata[5][i] + ds[2][i] * qdata[8][i];

    v[0][i] = W * context->rho_ice_g * s_x;
    v[1][i] = W * context->rho_ice_g * s_y;
  }
  return CEED_ERROR_SUCCESS;
}

/* Difference between the cryostatic pressure of the ice and the pressure of the ocean at
 * a vertical ice face.
 *
 * Inputs: "x" (coordinates), "qdata" (face), "s" (surface elevation), "sea_level".
 * Output: "v".
 */
CEED_QFUNCTION(OceanPressure)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const BlatterContext *context        = (const BlatterContext *)ctx;
  const CeedScalar(*x)[CEED_Q_VLA]     = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar(*qdata)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[1];
  const CeedScalar *s                  = in[2];
  const CeedScalar *sea_level          = in[3];
  CeedScalar(*v)[CEED_Q_VLA]           = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    const CeedScalar W = qdata[0][i], z = x[2][i];

    const CeedScalar ice_depth = s[i] - z, p_ice = context->rho_ice_g * ice_depth;
    const CeedScalar water_depth = sea_level[i] - z > 0.0 ? sea_level[i] - z : 0.0, p_ocean = context->rho_ocean_g * water_depth;

    v[0][i] = -W * (p_ice - p_ocean) * qdata[1][i];
    v[1][i] = -W * (p_ice - p_ocean) * qdata[2][i];
  }
  return CEED_ERROR_SUCCESS;
}

/* A load given by its values at quadrature points.
 *
 * Inputs: "F" (2 components), "qdata" (volume or face; uses the weight only). Output: "v".
 */
CEED_QFUNCTION(Load)(void *ctx, CeedInt Q, const CeedScalar *const *in, CeedScalar *const *out) {
  const CeedScalar(*F)[CEED_Q_VLA] = (const CeedScalar(*)[CEED_Q_VLA])in[0];
  const CeedScalar *W              = in[1];
  CeedScalar(*v)[CEED_Q_VLA]       = (CeedScalar(*)[CEED_Q_VLA])out[0];

  CeedPragmaSIMD for (CeedInt i = 0; i < Q; i++) {
    v[0][i] = W[i] * F[0][i];
    v[1][i] = W[i] * F[1][i];
  }
  return CEED_ERROR_SUCCESS;
}

#endif /* BLATTER_QFUNCTIONS_LOADS_H */
