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

/* MOLHO: "native" assembly of the residual and the Jacobian, written the way PISM's
 * SSAFEM does it (loops over elements, quadrature points, test and trial functions).
 *
 * This is the reference the libCEED operators are compared to. It shares the viscosity
 * and the sliding laws with the QFunctions (ceed/qfunctions/common.h) and nothing else:
 * the weak form is written out here, term by term.
 */

#include <cmath>

#include "molho/molho.hh"

namespace {

/*! Q1 quadrilateral element on a rectangular grid with the 2x2 Gaussian quadrature
 *  (fem::Q1Element2 with fem::Q1Quadrature4 in PISM).
 *
 * Nodes are listed counter-clockwise starting from the "lower left" one.
 */
struct Element {
  static const int n_chi = 4, n_pts = 4;
  //! offsets of nodes
  const int i_offset[4] = { 0, 1, 1, 0 }, j_offset[4] = { 0, 0, 1, 1 };
  //! values and derivatives of shape functions at quadrature points: [point][node]
  double val[4][4], dx[4][4], dy[4][4];
  //! quadrature weight times the determinant of the Jacobian of the map from the reference element
  double weight;

  Element(double delta_x, double delta_y) {
    const double xi_node[4] = { -1.0, 1.0, 1.0, -1.0 }, eta_node[4] = { -1.0, -1.0, 1.0, 1.0 };
    const double g = 1.0 / std::sqrt(3.0), xi_q[4] = { -g, g, g, -g }, eta_q[4] = { -g, -g, g, g };

    for (int q = 0; q < n_pts; ++q) {
      for (int k = 0; k < n_chi; ++k) {
        val[q][k] = 0.25 * (1.0 + xi_q[q] * xi_node[k]) * (1.0 + eta_q[q] * eta_node[k]);
        dx[q][k]  = 0.25 * xi_node[k] * (1.0 + eta_q[q] * eta_node[k]) * (2.0 / delta_x);
        dy[q][k]  = 0.25 * eta_node[k] * (1.0 + xi_q[q] * xi_node[k]) * (2.0 / delta_y);
      }
    }
    weight = 0.25 * delta_x * delta_y;
  }
};

/*! Values at a quadrature point. */
struct Point {
  //! unknowns and their derivatives
  double u, v, ud, vd, u_x, u_y, v_x, v_y, ud_x, ud_y, vd_x, vd_y;
  //! inputs
  double H, B, tauc, s_x, s_y, x, y;
  //! thin ice: 1 / (H^2 + H_reg^2) (replaces 1 / H^2) and the "spring" coefficient
  double D, sigma;
  //! derived: the squared effective strain rate, the viscosity and the basal resistance
  //! with their derivatives, basal velocity
  double E2, eta, deta, beta, dbeta, ub, vb;
};

/*! Gather nodal values of an element, replacing prescribed values. */
void nodal_values(const Element &E, PetscInt i, PetscInt j, const MolhoField **x, const MolhoField **mask,
                  const MolhoField **bc, MolhoParameters **P, double X[4][4], double M[4][4], MolhoParameters p[4]) {
  for (int k = 0; k < Element::n_chi; ++k) {
    const PetscInt I = i + E.i_offset[k], J = j + E.j_offset[k];

    const PetscScalar *x_node = &x[J][I].u, *mask_node = &mask[J][I].u, *bc_node = &bc[J][I].u;
    for (int c = 0; c < 4; ++c) {
      M[k][c] = mask_node[c];
      X[k][c] = mask_node[c] * x_node[c] + bc_node[c];
    }
    p[k] = P[J][I];
  }
}

Point evaluate(const MolhoApp &app, const Element &E, int q, PetscInt i, PetscInt j, const double X[4][4],
               const MolhoParameters p[4]) {
  const MolhoContext &ctx = app.physics;

  Point r = {};
  for (int k = 0; k < Element::n_chi; ++k) {
    const double psi = E.val[q][k], psi_x = E.dx[q][k], psi_y = E.dy[q][k];

    r.u += psi * X[k][0];
    r.v += psi * X[k][1];
    r.ud += psi * X[k][2];
    r.vd += psi * X[k][3];

    r.u_x += psi_x * X[k][0];
    r.u_y += psi_y * X[k][0];
    r.v_x += psi_x * X[k][1];
    r.v_y += psi_y * X[k][1];
    r.ud_x += psi_x * X[k][2];
    r.ud_y += psi_y * X[k][2];
    r.vd_x += psi_x * X[k][3];
    r.vd_y += psi_y * X[k][3];

    r.H += psi * p[k].thickness;
    r.B += psi * p[k].hardness;
    r.tauc += psi * p[k].tauc;
    r.sigma += psi * p[k].spring;
    r.s_x += psi_x * p[k].surface;
    r.s_y += psi_y * p[k].surface;

    r.x += psi * (app.config.x_min + (i + E.i_offset[k]) * app.config.dx);
    r.y += psi * (app.config.y_min + (j + E.j_offset[k]) * app.config.dy);
  }

  // Thin ice (see molho-common.h): the resistance to U_d is 4 kappa_2 (eta H D + sigma)
  // instead of 4 kappa_2 eta / H. (sigma is interpolated from nodes, see above.)
  r.D = 1.0 / (r.H * r.H + ctx.H_reg2);

  r.E2 = (molho_M(r.u_x, r.u_y, r.v_x, r.v_y) + ctx.kappa1 * molho_M(r.ud_x, r.ud_y, r.vd_x, r.vd_y) +
          ctx.kappa2 * (r.ud * r.ud + r.vd * r.vd) * r.D);
  blatter_viscosity(&ctx.physics, r.B, r.E2, &r.eta, &r.deta);

  r.ub = r.u - r.ud;
  r.vb = r.v - r.vd;
  blatter_sliding(&ctx.physics, r.tauc, r.ub, r.vb, &r.beta, &r.dbeta);

  return r;
}

} // end of the anonymous namespace

PetscErrorCode molho_native_function(DMDALocalInfo *info, const MolhoField **x, MolhoField **f, MolhoApp *app) {
  PetscFunctionBeginUser;
  if (info->da != app->da) {
    // A coarse grid of geometric multigrid: PETSc evaluates the residual before it asks
    // for the Jacobian (KSPComputeOperators_SNES()) and ignores the result. Jacobians
    // here do not depend on that, so there is nothing to compute.
    for (PetscInt j = info->ys; j < info->ys + info->ym; j++) {
      for (PetscInt i = info->xs; i < info->xs + info->xm; i++) {
        f[j][i] = MolhoField{};
      }
    }
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  const MolhoContext &ctx     = app->physics;
  const double        scaling = ctx.physics.scaling, rho_g = ctx.physics.rho_ice_g, k1 = ctx.kappa1, k2 = ctx.kappa2;

  const Element E(app->config.dx, app->config.dy);

  const MolhoField **mask, **bc;
  MolhoParameters  **P;
  PetscCall(DMDAVecGetArrayRead(app->da, app->mask_local, &mask));
  PetscCall(DMDAVecGetArrayRead(app->da, app->bc_local, &bc));
  PetscCall(DMDAVecGetArray(app->da_p, app->P_local, &P));

  for (PetscInt j = info->ys; j < info->ys + info->ym; j++) {
    for (PetscInt i = info->xs; i < info->xs + info->xm; i++) {
      f[j][i].u = f[j][i].v = f[j][i].ud = f[j][i].vd = 0.0;
    }
  }

  // loop over all the elements that have at least one owned node
  for (PetscInt j = info->gys; j < info->gys + info->gym - 1; j++) {
    for (PetscInt i = info->gxs; i < info->gxs + info->gxm - 1; i++) {
      double          X[4][4], M[4][4], R[4][4] = {};
      MolhoParameters p[4];
      nodal_values(E, i, j, x, mask, bc, P, X, M, p);

      // "rock cannot push ice": a correction of the surface gradient (see molho_rock_clip())
      double cx[4], cy[4];
      bool   clipped = false;
      {
        double s[4], H[4];
        for (int k = 0; k < Element::n_chi; ++k) {
          s[k] = p[k].surface;
          H[k] = p[k].thickness;
        }
        clipped = molho_rock_clip(app->rock_clip, s, H, E.i_offset, E.j_offset, cx, cy);
      }

      for (int q = 0; q < Element::n_pts; ++q) {
        Point        r = evaluate(*app, E, q, i, j, X, p);
        const double W = E.weight / scaling, eH = r.eta * r.H, shear = 4.0 * k2 * (r.eta * r.H * r.D + r.sigma);

        if (clipped) {
          for (int k = 0; k < Element::n_chi; ++k) {
            r.s_x -= E.dx[q][k] * cx[k];
            r.s_y -= E.dy[q][k] * cy[k];
          }
        }

        double source[4] = { 0.0, 0.0, 0.0, 0.0 };
        if (app->problem->has_source) {
          app->problem->source(r.x, r.y, source);
        }

        for (int k = 0; k < Element::n_chi; ++k) {
          const double psi = E.val[q][k], psi_x = E.dx[q][k], psi_y = E.dy[q][k];

          // depth-averaged velocity: membrane stresses, basal drag, driving stress
          R[k][0] += W * (eH * ((4.0 * r.u_x + 2.0 * r.v_y) * psi_x + (r.u_y + r.v_x) * psi_y) +
                          (r.beta * r.ub + rho_g * r.H * r.s_x - source[0]) * psi);
          R[k][1] += W * (eH * ((r.u_y + r.v_x) * psi_x + (2.0 * r.u_x + 4.0 * r.v_y) * psi_y) +
                          (r.beta * r.vb + rho_g * r.H * r.s_y - source[1]) * psi);

          // deformational velocity: membrane stresses, vertical shear, basal drag
          R[k][2] += W * (k1 * eH * ((4.0 * r.ud_x + 2.0 * r.vd_y) * psi_x + (r.ud_y + r.vd_x) * psi_y) +
                          (shear * r.ud - r.beta * r.ub - source[2]) * psi);
          R[k][3] += W * (k1 * eH * ((r.ud_y + r.vd_x) * psi_x + (2.0 * r.ud_x + 4.0 * r.vd_y) * psi_y) +
                          (shear * r.vd - r.beta * r.vb - source[3]) * psi);
        }
      }

      // add contributions to owned nodes
      for (int k = 0; k < Element::n_chi; ++k) {
        const PetscInt I = i + E.i_offset[k], J = j + E.j_offset[k];
        if (I >= info->xs and I < info->xs + info->xm and J >= info->ys and J < info->ys + info->ym) {
          PetscScalar *f_node = &f[J][I].u;
          for (int c = 0; c < 4; ++c) {
            f_node[c] += M[k][c] * R[k][c];
          }
        }
      }
    }
  }

  // prescribed degrees of freedom
  for (PetscInt j = info->ys; j < info->ys + info->ym; j++) {
    for (PetscInt i = info->xs; i < info->xs + info->xm; i++) {
      const PetscScalar *x_node = &x[j][i].u, *mask_node = &mask[j][i].u, *bc_node = &bc[j][i].u;
      PetscScalar       *f_node = &f[j][i].u;
      for (int c = 0; c < 4; ++c) {
        if (mask_node[c] == 0.0) {
          f_node[c] = app->prescribed_scale * (x_node[c] - bc_node[c]);
        }
      }
    }
  }

  PetscCall(DMDAVecRestoreArrayRead(app->da, app->mask_local, &mask));
  PetscCall(DMDAVecRestoreArrayRead(app->da, app->bc_local, &bc));
  PetscCall(DMDAVecRestoreArray(app->da_p, app->P_local, &P));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! `app`: the context of the finest grid or of a coarse level; `info` describes the grid
 *  the Jacobian is needed on (PETSc calls this for coarse grids of geometric multigrid,
 *  see levels.cc).
 */
PetscErrorCode molho_native_jacobian(DMDALocalInfo *info, const MolhoField **x, Mat A, Mat J, MolhoApp *app) {
  PetscFunctionBeginUser;
  if (info->da != app->da) {
    PetscCall(molho_level(app->fine != nullptr ? app->fine : app, info->da, &app));
  }

  const MolhoContext &ctx     = app->physics;
  const double        scaling = ctx.physics.scaling, k1 = ctx.kappa1, k2 = ctx.kappa2;
  const double        newton  = app->use_picard ? 0.0 : 1.0;

  const Element E(app->config.dx, app->config.dy);

  const MolhoField **mask, **bc;
  MolhoParameters  **P;
  PetscCall(DMDAVecGetArrayRead(app->da, app->mask_local, &mask));
  PetscCall(DMDAVecGetArrayRead(app->da, app->bc_local, &bc));
  PetscCall(DMDAVecGetArray(app->da_p, app->P_local, &P));

  PetscCall(MatZeroEntries(J));

  // index of a degree of freedom in a local (ghosted) vector
  auto local_index = [info](PetscInt I, PetscInt J_, int c) {
    return (PetscInt)(4 * ((J_ - info->gys) * info->gxm + (I - info->gxs)) + c);
  };

  for (PetscInt j = info->gys; j < info->gys + info->gym - 1; j++) {
    for (PetscInt i = info->gxs; i < info->gxs + info->gxm - 1; i++) {
      double          X[4][4], M[4][4];
      MolhoParameters p[4];
      nodal_values(E, i, j, x, mask, bc, P, X, M, p);

      // K[k][c][l][d]: derivative of the component c of the residual at the node k with
      // respect to the component d of the solution at the node l
      PetscScalar K[4][4][4][4] = {};

      for (int q = 0; q < Element::n_pts; ++q) {
        const Point  r = evaluate(*app, E, q, i, j, X, p);
        const double W = E.weight / scaling, eH = r.eta * r.H, shear = 4.0 * k2 * (r.eta * r.H * r.D + r.sigma);

        for (int l = 0; l < Element::n_chi; ++l) {
          const double phi = E.val[q][l], phi_x = E.dx[q][l], phi_y = E.dy[q][l];

          for (int d = 0; d < 4; ++d) {
            // the increment: the shape function `l` in the component `d`
            const bool mean = (d < 2), x_dir = (d % 2 == 0);
            // derivatives of the incremented velocity (u, v) or (ud, vd)
            const double du = x_dir ? phi : 0.0, dv = x_dir ? 0.0 : phi, du_x = x_dir ? phi_x : 0.0,
                         du_y = x_dir ? phi_y : 0.0, dv_x = x_dir ? 0.0 : phi_x, dv_y = x_dir ? 0.0 : phi_y;

            // variation of the squared effective strain rate
            double dE2 = 0.0;
            if (mean) {
              dE2 = (2.0 * r.u_x + r.v_y) * du_x + (2.0 * r.v_y + r.u_x) * dv_y + 0.5 * (r.u_y + r.v_x) * (du_y + dv_x);
            } else {
              dE2 = k1 * ((2.0 * r.ud_x + r.vd_y) * du_x + (2.0 * r.vd_y + r.ud_x) * dv_y +
                          0.5 * (r.ud_y + r.vd_x) * (du_y + dv_x)) +
                    2.0 * k2 * (r.ud * du + r.vd * dv) * r.D;
            }
            const double d_eta = newton * r.deta * dE2, d_eH = d_eta * r.H, d_shear = 4.0 * k2 * d_eta * r.H * r.D;

            // variation of the basal shear stress: the basal velocity is (u - ud, v - vd)
            const double sign = mean ? 1.0 : -1.0, u_du = sign * (r.ub * du + r.vb * dv);
            const double dtx = sign * r.beta * du + newton * r.dbeta * u_du * r.ub,
                         dty = sign * r.beta * dv + newton * r.dbeta * u_du * r.vb;

            for (int k = 0; k < Element::n_chi; ++k) {
              const double psi = E.val[q][k], psi_x = E.dx[q][k], psi_y = E.dy[q][k];

              // the viscosity changes: all the membrane and shear terms change with it
              K[k][0][l][d] += W * (d_eH * ((4.0 * r.u_x + 2.0 * r.v_y) * psi_x + (r.u_y + r.v_x) * psi_y) + dtx * psi);
              K[k][1][l][d] += W * (d_eH * ((r.u_y + r.v_x) * psi_x + (2.0 * r.u_x + 4.0 * r.v_y) * psi_y) + dty * psi);
              K[k][2][l][d] += W * (k1 * d_eH * ((4.0 * r.ud_x + 2.0 * r.vd_y) * psi_x + (r.ud_y + r.vd_x) * psi_y) +
                                    (d_shear * r.ud - dtx) * psi);
              K[k][3][l][d] += W * (k1 * d_eH * ((r.ud_y + r.vd_x) * psi_x + (2.0 * r.ud_x + 4.0 * r.vd_y) * psi_y) +
                                    (d_shear * r.vd - dty) * psi);

              // the velocity changes
              if (mean) {
                K[k][0][l][d] += W * eH * ((4.0 * du_x + 2.0 * dv_y) * psi_x + (du_y + dv_x) * psi_y);
                K[k][1][l][d] += W * eH * ((du_y + dv_x) * psi_x + (2.0 * du_x + 4.0 * dv_y) * psi_y);
              } else {
                K[k][2][l][d] += W * (k1 * eH * ((4.0 * du_x + 2.0 * dv_y) * psi_x + (du_y + dv_x) * psi_y) + shear * du * psi);
                K[k][3][l][d] += W * (k1 * eH * ((du_y + dv_x) * psi_x + (2.0 * du_x + 4.0 * dv_y) * psi_y) + shear * dv * psi);
              }
            }
          }
        }
      }

      // rows of owned free degrees of freedom, columns of free degrees of freedom
      PetscInt rows[16], columns[16];
      for (int k = 0; k < Element::n_chi; ++k) {
        const PetscInt I = i + E.i_offset[k], J_ = j + E.j_offset[k];
        const bool owned = (I >= info->xs and I < info->xs + info->xm and J_ >= info->ys and J_ < info->ys + info->ym);
        for (int c = 0; c < 4; ++c) {
          const bool free = (M[k][c] != 0.0);
          rows[4 * k + c]    = (owned and free) ? local_index(I, J_, c) : -1;
          columns[4 * k + c] = free ? local_index(I, J_, c) : -1;
        }
      }
      PetscCall(MatSetValuesLocal(J, 16, rows, 16, columns, &K[0][0][0][0], ADD_VALUES));
    }
  }

  // the diagonal at prescribed degrees of freedom
  for (PetscInt j = info->ys; j < info->ys + info->ym; j++) {
    for (PetscInt i = info->xs; i < info->xs + info->xm; i++) {
      const PetscScalar *mask_node = &mask[j][i].u;
      for (int c = 0; c < 4; ++c) {
        if (mask_node[c] == 0.0) {
          const PetscInt    row = local_index(i, j, c);
          const PetscScalar diagonal = app->prescribed_scale;
          PetscCall(MatSetValuesLocal(J, 1, &row, 1, &row, &diagonal, ADD_VALUES));
        }
      }
    }
  }

  PetscCall(DMDAVecRestoreArrayRead(app->da, app->mask_local, &mask));
  PetscCall(DMDAVecRestoreArrayRead(app->da, app->bc_local, &bc));
  PetscCall(DMDAVecRestoreArray(app->da_p, app->P_local, &P));

  PetscCall(MatAssemblyBegin(J, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(J, MAT_FINAL_ASSEMBLY));
  if (A != J) {
    PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
