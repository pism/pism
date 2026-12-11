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

/* Pointwise physics of the Blatter-Pattyn stress balance.
 *
 * Plain C, no dependencies other than the context struct below, no virtual calls. These
 * helpers are used both by the libCEED QFunctions (CPU and GPU) and by the "native"
 * element loops lifted from PISM, so there is exactly one copy of each formula.
 *
 * PISM equivalents:
 *
 * - blatter_viscosity():  rheology::FlowLaw::effective_viscosity()
 * - blatter_sliding():    IceBasalResistance{Plastic,PseudoPlastic,Regularized}Law::drag_with_derivative()
 */

#ifndef BLATTER_QFUNCTIONS_COMMON_H
#define BLATTER_QFUNCTIONS_COMMON_H

#include <ceed/types.h>
#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

/* Sliding laws (values of BlatterContext::sliding_law) */
#define BLATTER_SLIDING_PLASTIC 0
#define BLATTER_SLIDING_PSEUDO_PLASTIC 1
#define BLATTER_SLIDING_REGULARIZED_COULOMB 2

/* Parameters needed at quadrature points.
 *
 * All fields are CeedScalar so that they can be registered with (and changed through)
 * the CeedQFunctionContext. The sliding law selector is stored as a CeedScalar, too.
 */
typedef struct {
  CeedScalar viscosity_power;     /* (1 - n) / (2 n), where n is the Glen exponent */
  CeedScalar viscosity_eps;       /* regularization: (Schoof velocity / Schoof length)^2 */
  CeedScalar E_viscosity;         /* E^(-1/n), where E is the flow enhancement factor */
  CeedScalar newton;              /* 1: Newton linearization, 0: Picard */
  CeedScalar rho_ice_g;           /* ice density times g */
  CeedScalar rho_ocean_g;         /* sea water density times g */
  CeedScalar scaling;             /* residual scaling (rho_ice * g * hardness) */
  CeedScalar sliding_law;         /* one of BLATTER_SLIDING_* */
  CeedScalar sliding_q;           /* pseudo-plastic exponent q */
  CeedScalar sliding_u_threshold; /* threshold velocity, m / s */
  CeedScalar sliding_reg2;        /* square of the plastic regularization velocity, (m / s)^2 */
  CeedScalar sliding_Aq;          /* (sliding scale factor)^q or 1 if the factor is not positive */
} BlatterContext;

/* Second invariant-like quantity gamma (the square of the effective strain rate). */
CEED_QFUNCTION_HELPER CeedScalar blatter_gamma(CeedScalar ux, CeedScalar uy, CeedScalar uz, CeedScalar vx, CeedScalar vy, CeedScalar vz) {
  return ux * ux + vy * vy + ux * vy + 0.25 * ((uy + vx) * (uy + vx) + uz * uz + vz * vz);
}

/* Effective viscosity eta and its derivative with respect to gamma.
 *
 * B is the ice hardness.
 */
CEED_QFUNCTION_HELPER void blatter_viscosity(const BlatterContext *ctx, CeedScalar B, CeedScalar gamma, CeedScalar *eta, CeedScalar *deta) {
  const CeedScalar nu = 0.5 * B * pow(ctx->viscosity_eps + gamma, ctx->viscosity_power);

  *eta  = ctx->E_viscosity * nu;
  *deta = ctx->E_viscosity * ctx->viscosity_power * nu / (ctx->viscosity_eps + gamma);
}

/* Basal drag coefficient beta (tau_b = - beta * u) and its derivative with respect to |u|^2.
 */
CEED_QFUNCTION_HELPER void blatter_sliding(const BlatterContext *ctx, CeedScalar tauc, CeedScalar u, CeedScalar v, CeedScalar *beta,
                                           CeedScalar *dbeta) {
  const CeedScalar magreg2 = ctx->sliding_reg2 + u * u + v * v;
  const CeedScalar q       = ctx->sliding_q;
  const int        law     = (int)ctx->sliding_law;

  if (law == BLATTER_SLIDING_PSEUDO_PLASTIC) {
    *beta  = (tauc / ctx->sliding_Aq) * pow(magreg2, 0.5 * (q - 1.0)) * pow(ctx->sliding_u_threshold, -q);
    *dbeta = (q - 1.0) * (*beta) / magreg2;
  } else if (law == BLATTER_SLIDING_REGULARIZED_COULOMB) {
    const CeedScalar mag = sqrt(magreg2);

    *beta  = (tauc / ctx->sliding_Aq) * pow(mag, q - 1.0) * pow(mag + ctx->sliding_u_threshold, -q);
    *dbeta = ((q - 1.0) / magreg2 - q / (mag * (mag + ctx->sliding_u_threshold))) * (*beta);
  } else {
    *beta  = tauc / sqrt(magreg2);
    *dbeta = -(*beta) / magreg2;
  }
}

#endif /* BLATTER_QFUNCTIONS_COMMON_H */
