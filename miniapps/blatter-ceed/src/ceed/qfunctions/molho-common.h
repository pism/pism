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

/* The MOLHO ("mono-layer higher-order") stress balance, in the form used by GLIDE
 * (https://github.com/glide-ism/glide): pointwise physics.
 *
 * Plain C without variable-length array types, so this header can be used from C++ (the
 * "native" assembly) as well as from QFunctions (molho.h).
 *
 * The horizontal velocity has a fixed vertical profile with two unknown 2D fields, the
 * depth-averaged velocity U = (u, v) and the "deformational" velocity U_d = (u_d, v_d):
 *
 *   u(x, y, zeta) = U + U_d * phi(zeta),  phi(zeta) = (1 - (n + 2) zeta^(n + 1)) / (n + 1),
 *
 * where zeta is 0 at the surface and 1 at the base and n is the Glen exponent. So the
 * basal velocity is U - U_d and the surface velocity is U + U_d / (n + 1).
 *
 * The equations are the Euler-Lagrange equations of one functional (the Blatter-Pattyn
 * functional restricted to this profile, with one viscosity per column and without terms
 * coming from the slope of the vertical coordinate). In the weak form, for all test
 * functions psi,
 *
 *   int eta H (D(U) : grad psi) + (beta U_b + rho g H grad s) psi                   = 0,
 *   int kappa_1 eta H (D(U_d) : grad psi) + (4 kappa_2 eta / H) U_d psi - beta U_b psi = 0,
 *
 * where D(U) is the SSA "membrane" operator, written here for the x component:
 *
 *   D(U) : grad psi = (4 u_x + 2 v_y) psi_x + (u_y + v_x) psi_y.
 *
 * The first equation with U_d = 0 is the SSA. The viscosity uses the depth-averaged
 * squared effective strain rate
 *
 *   E^2 = M(U) + kappa_1 M(U_d) + kappa_2 |U_d|^2 / H^2,
 *   M(U) = u_x^2 + v_y^2 + u_x v_y + (u_y + v_x)^2 / 4,
 *   eta  = (B / 2) (E^2 + eps)^((1 - n) / (2 n)).
 *
 * Constants: kappa_1 = 1 / (2 n + 3) is the average of phi^2; kappa_2 = c S_1 / 4, where
 * S_1 = (n + 2)^2 / (2 n + 1) is the average of (d phi / d zeta)^2 and
 * c = (2 n + 1) / (n + 2)^(2 n / (n + 1)) makes the no-slip (SIA) limit exact.
 *
 * Signs and factors follow the Blatter QFunctions (blatter.h), so the viscosity, the ice
 * hardness B and the sliding laws are the ones used there.
 *
 * Thin ice (ice margins, ice-free areas), following GLIDE. The equations are used on the
 * whole grid, whatever the thickness, so 1 / H^2 is replaced by
 *
 *   D = 1 / (H^2 + H_reg^2)
 *
 * in E^2, and (as the functional requires then) eta / H by eta H D in the second
 * equation. That alone would leave U_d without any resistance where H = 0, so a "spring"
 * is added to the functional, (1/2) 4 kappa_2 sigma |U_d|^2, with
 *
 *   sigma = eta_0 (H_eff - H) D,  H_eff = sqrt(H^2 + H_reg^2),
 *
 * where eta_0 = (B / 2) (e_0^2 + eps)^((1 - n) / (2 n)) is the viscosity at a fixed strain
 * rate e_0: a number, not a function of the solution. The coefficient of U_d in the second
 * equation is 4 kappa_2 (eta H D + sigma): about eta_0 / H_reg for H = 0, eta / H for
 * H >> H_reg. With H_reg = 0 all of this is the form above.
 *
 * sigma is computed at nodes and interpolated (H, B and the basal yield stress are
 * interpolated, too, but D is computed from the interpolated H). This is for multigrid
 * with operators computed on coarse grids: there sigma is the average of sigma on the
 * finer grid, not sigma of the average thickness. At a margin these differ by orders of
 * magnitude: sigma is large at an ice-free node and about zero for the average of zero
 * and a kilometer.
 *
 * Compared to eta / H the spring is (eta_0 / eta) H_reg^2 / (2 H^2) for thick ice, and
 * the velocity changes by n times that. GLIDE uses the viscosity at zero strain rate, i.e.
 * e_0 = 0 with its eps (1e-6, the square of 1e-3 1/year). PISM's eps is 1e-12 1/year^2,
 * the viscosity at zero strain rate is 100 times larger, and that spring slows down ice
 * 2.5 km thick by a quarter (H_reg = 25 m). Hence e_0: 1e-3 1/year by default.
 *
 * Floating ice and open water, following GLIDE, need nothing new in the equations except
 * for the "water drag": a small linear drag added to the basal resistance everywhere,
 * beta + beta_w, which is all that holds the velocity where there is no ice and no bed
 * to slide on. The rest is in the inputs (molho_flotation() in molho.hh): the surface
 * elevation of floating ice and of open water, and a basal yield stress that goes to
 * zero at the grounding line. The pressure of the water on a calving front needs no
 * boundary term: with the surface elevation of open water equal to the sea level the
 * driving stress of the element at the front, integrated, is the force
 * rho g (1 - rho / rho_w) H^2 / 2 of the usual boundary condition.
 */

#ifndef BLATTER_QFUNCTIONS_MOLHO_COMMON_H
#define BLATTER_QFUNCTIONS_MOLHO_COMMON_H

#include "common.h"

/* Parameters needed at quadrature points. All fields are CeedScalar (see BlatterContext). */
typedef struct {
  BlatterContext physics; /* flow law, sliding law, scaling */
  CeedScalar     kappa1;  /* 1 / (2 n + 3) */
  CeedScalar     kappa2;  /* c S_1 / 4 */
  CeedScalar     H_reg2;  /* thin ice: H_reg^2 */
  CeedScalar     spring;  /* thin ice: eta_0 / B (zero if H_reg is zero) */
  CeedScalar     water_drag; /* linear drag added to the basal resistance, Pa s / m */
} MolhoContext;

/* Basal resistance beta (tau_b = beta U_b) and its derivative with respect to |U_b|^2 / 2
 * (see blatter_sliding()): the sliding law plus the water drag.
 */
CEED_QFUNCTION_HELPER void molho_sliding(const MolhoContext *ctx, CeedScalar tauc, CeedScalar ub, CeedScalar vb, CeedScalar *beta,
                                         CeedScalar *dbeta) {
  blatter_sliding(&ctx->physics, tauc, ub, vb, beta, dbeta);
  *beta += ctx->water_drag;
}

/* Thin ice: D = 1 / (H^2 + H_reg^2) and the spring coefficient sigma (at a node).
 *
 * H_eff - H is computed as H_reg^2 / (H_eff + H): no cancellation for H >> H_reg.
 */
CEED_QFUNCTION_HELPER void molho_thin_ice(const MolhoContext *ctx, CeedScalar H, CeedScalar B, CeedScalar *D, CeedScalar *sigma) {
  const CeedScalar den = H * H + ctx->H_reg2;

  *D     = 1.0 / den;
  *sigma = ctx->spring * B * ctx->H_reg2 / ((sqrt(den) + H) * den);
}

/* M(U): the membrane part of the squared effective strain rate. */
CEED_QFUNCTION_HELPER CeedScalar molho_M(CeedScalar ux, CeedScalar uy, CeedScalar vx, CeedScalar vy) {
  return ux * ux + vy * vy + ux * vy + 0.25 * (uy + vx) * (uy + vx);
}

/* Variation of M(U) in the direction dU. */
CEED_QFUNCTION_HELPER CeedScalar molho_dM(CeedScalar ux, CeedScalar uy, CeedScalar vx, CeedScalar vy, CeedScalar dux, CeedScalar duy,
                                          CeedScalar dvx, CeedScalar dvy) {
  return (2.0 * ux + vy) * dux + (2.0 * vy + ux) * dvy + 0.5 * (uy + vx) * (duy + dvx);
}

/* Depth-averaged squared effective strain rate.
 *
 * q = (u, v, u_d, v_d), G[c][k] is the derivative of q[c] in the direction k, D is
 * 1 / (H^2 + H_reg^2).
 */
CEED_QFUNCTION_HELPER CeedScalar molho_E2(const MolhoContext *ctx, const CeedScalar q[4], const CeedScalar G[4][2], CeedScalar D) {
  return (molho_M(G[0][0], G[0][1], G[1][0], G[1][1]) + ctx->kappa1 * molho_M(G[2][0], G[2][1], G[3][0], G[3][1]) +
          ctx->kappa2 * (q[2] * q[2] + q[3] * q[3]) * D);
}

/* The residual at a point: f[c] multiplies the test function of the component c, F[c][k]
 * multiplies its derivative in the direction k. The driving stress is not included (it
 * does not depend on the solution). D and sigma: see molho_thin_ice().
 */
CEED_QFUNCTION_HELPER void molho_residual(const MolhoContext *ctx, const CeedScalar q[4], const CeedScalar G[4][2], CeedScalar H,
                                          CeedScalar B, CeedScalar tauc, CeedScalar D, CeedScalar sigma, CeedScalar f[4],
                                          CeedScalar F[4][2]) {
  const CeedScalar ub = q[0] - q[2], vb = q[1] - q[3];
  CeedScalar       eta, deta, beta, dbeta;

  blatter_viscosity(&ctx->physics, B, molho_E2(ctx, q, G, D), &eta, &deta);
  molho_sliding(ctx, tauc, ub, vb, &beta, &dbeta);

  const CeedScalar eH = eta * H, k1eH = ctx->kappa1 * eta * H, shear = 4.0 * ctx->kappa2 * (eta * H * D + sigma);

  F[0][0] = eH * (4.0 * G[0][0] + 2.0 * G[1][1]);
  F[0][1] = eH * (G[0][1] + G[1][0]);
  F[1][0] = eH * (G[0][1] + G[1][0]);
  F[1][1] = eH * (2.0 * G[0][0] + 4.0 * G[1][1]);

  F[2][0] = k1eH * (4.0 * G[2][0] + 2.0 * G[3][1]);
  F[2][1] = k1eH * (G[2][1] + G[3][0]);
  F[3][0] = k1eH * (G[2][1] + G[3][0]);
  F[3][1] = k1eH * (2.0 * G[2][0] + 4.0 * G[3][1]);

  f[0] = beta * ub;
  f[1] = beta * vb;
  f[2] = shear * q[2] - beta * ub;
  f[3] = shear * q[3] - beta * vb;
}

/* Linearization of molho_residual() at (q, G) in the direction (dq, dG): Newton if
 * ctx->physics.newton is 1, Picard (viscosity and basal resistance are frozen) if it is 0.
 */
CEED_QFUNCTION_HELPER void molho_jacobian(const MolhoContext *ctx, const CeedScalar q[4], const CeedScalar G[4][2],
                                          const CeedScalar dq[4], const CeedScalar dG[4][2], CeedScalar H, CeedScalar B,
                                          CeedScalar tauc, CeedScalar D, CeedScalar sigma, CeedScalar df[4],
                                          CeedScalar dF[4][2]) {
  const CeedScalar newton = ctx->physics.newton, k1 = ctx->kappa1, k2 = ctx->kappa2;
  const CeedScalar ub = q[0] - q[2], vb = q[1] - q[3], dub = dq[0] - dq[2], dvb = dq[1] - dq[3];
  CeedScalar       eta, deta, beta, dbeta;

  blatter_viscosity(&ctx->physics, B, molho_E2(ctx, q, G, D), &eta, &deta);
  molho_sliding(ctx, tauc, ub, vb, &beta, &dbeta);

  /* variations of E^2 and of the viscosity */
  const CeedScalar dE2 = (molho_dM(G[0][0], G[0][1], G[1][0], G[1][1], dG[0][0], dG[0][1], dG[1][0], dG[1][1]) +
                          k1 * molho_dM(G[2][0], G[2][1], G[3][0], G[3][1], dG[2][0], dG[2][1], dG[3][0], dG[3][1]) +
                          2.0 * k2 * (q[2] * dq[2] + q[3] * dq[3]) * D);
  const CeedScalar d_eta = newton * deta * dE2;

  for (CeedInt m = 0; m < 2; m++) {
    /* m = 0: depth-averaged velocity, m = 1: deformational velocity */
    const CeedInt    a = 2 * m, b = 2 * m + 1;
    const CeedScalar C = (m == 0 ? 1.0 : k1) * H;

    dF[a][0] = C * (eta * (4.0 * dG[a][0] + 2.0 * dG[b][1]) + d_eta * (4.0 * G[a][0] + 2.0 * G[b][1]));
    dF[a][1] = C * (eta * (dG[a][1] + dG[b][0]) + d_eta * (G[a][1] + G[b][0]));
    dF[b][0] = dF[a][1];
    dF[b][1] = C * (eta * (2.0 * dG[a][0] + 4.0 * dG[b][1]) + d_eta * (2.0 * G[a][0] + 4.0 * G[b][1]));
  }

  /* variation of the basal shear stress (see BasalJacobian in blatter.h) */
  const CeedScalar u_du = ub * dub + vb * dvb;
  const CeedScalar dtx = beta * dub + newton * dbeta * u_du * ub, dty = beta * dvb + newton * dbeta * u_du * vb;

  const CeedScalar shear = 4.0 * k2 * (eta * H * D + sigma), d_shear = 4.0 * k2 * d_eta * H * D;

  df[0] = dtx;
  df[1] = dty;
  df[2] = shear * dq[2] + d_shear * q[2] - dtx;
  df[3] = shear * dq[3] + d_shear * q[3] - dty;
}

#endif /* BLATTER_QFUNCTIONS_MOLHO_COMMON_H */
