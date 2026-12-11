/* Copyright (C) 2020, 2021, 2022, 2023, 2026 PISM Authors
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

/* Jacobian assembly: pism/stressbalance/blatter/jacobian.cc with PISM dependencies
 * removed.
 */

#include <cassert>
#include <cstring>

#include "blatter.hh"
#include "native/internal.hh"

namespace native {

/*!
 * Computes the Jacobian contribution of the "main" part of the Blatter system.
 */
static void jacobian_f(const BlatterApp &app, Work &work, const fem::Q1Element3 &element, const Vector2d *u_nodal,
                       const double *B_nodal, double K[2 * Nk][2 * Nk]) {

  Vector2d *u = work.v[0], *u_x = work.v[1], *u_y = work.v[2], *u_z = work.v[3];

  double *B = work.s[0];

  element.evaluate(u_nodal, u, u_x, u_y, u_z);
  element.evaluate(B_nodal, B);

  // loop over all quadrature points
  for (unsigned int q = 0; q < element.n_pts(); ++q) {
    auto W = element.weight(q) / app.physics.scaling;

    double ux = u_x[q].u, uy = u_y[q].u, uz = u_z[q].u, vx = u_x[q].v, vy = u_y[q].v, vz = u_z[q].v;

    double gamma = blatter_gamma(ux, uy, uz, vx, vy, vz);

    double eta, deta;
    blatter_viscosity(&app.physics, B[q], gamma, &eta, &deta);

    // loop over test functions
    for (int t = 0; t < Nk; ++t) {
      auto psi = element.chi(q, t);

      // loop over trial functions
      for (int s = t; s < Nk; ++s) {
        auto phi = element.chi(q, s);

        // partial derivatives of gamma with respect to u_s and v_s
        double gamma_u = 2.0 * ux * phi.dx + vy * phi.dx + 0.5 * phi.dy * (uy + vx) + 0.5 * uz * phi.dz,
               gamma_v = 2.0 * vy * phi.dy + ux * phi.dy + 0.5 * phi.dx * (uy + vx) + 0.5 * vz * phi.dz;

        // partial derivatives of eta with respect to u_s and v_s
        double eta_u = deta * gamma_u, eta_v = deta * gamma_v;

        // "viscous" parts of the residual
        double F_u = (psi.dx * (4.0 * ux + 2.0 * vy) + psi.dy * (uy + vx) + psi.dz * uz),
               F_v = (psi.dx * (uy + vx) + psi.dy * (4.0 * vy + 2.0 * ux) + psi.dz * vz);

        // partial derivatives of F_u and F_v with respect to u_s and v_s
        double F_uu = 4.0 * psi.dx * phi.dx + psi.dy * phi.dy + psi.dz * phi.dz,
               F_uv = 2.0 * psi.dx * phi.dy + psi.dy * phi.dx;
        double F_vu = 2.0 * psi.dy * phi.dx + psi.dx * phi.dy,
               F_vv = 4.0 * psi.dy * phi.dy + psi.dx * phi.dx + psi.dz * phi.dz;

        if (app.use_picard) {
          K[t * 2 + 0][s * 2 + 0] += W * eta * F_uu;
          K[t * 2 + 0][s * 2 + 1] += W * eta * F_uv;
          K[t * 2 + 1][s * 2 + 0] += W * eta * F_vu;
          K[t * 2 + 1][s * 2 + 1] += W * eta * F_vv;
        } else {
          K[t * 2 + 0][s * 2 + 0] += W * (eta * F_uu + eta_u * F_u);
          K[t * 2 + 0][s * 2 + 1] += W * (eta * F_uv + eta_v * F_u);
          K[t * 2 + 1][s * 2 + 0] += W * (eta * F_vu + eta_u * F_v);
          K[t * 2 + 1][s * 2 + 1] += W * (eta * F_vv + eta_v * F_v);
        }
      }
    }
  } // end of the loop over q
}

/*!
 * Compute the Jacobian contribution of the basal boundary condition.
 *
 * This method implements basal sliding.
 */
static void jacobian_basal(const BlatterApp &app, Work &work, const fem::Q1Element3Face &face,
                           const double *tauc_nodal, const double *f_nodal, const Vector2d *u_nodal,
                           double K[2 * Nk][2 * Nk]) {
  if (not app.problem->sliding) {
    return;
  }

  Vector2d *u = work.v[0];

  double *tauc = work.s[0], *floatation = work.s[1];

  face.evaluate(u_nodal, u);
  face.evaluate(tauc_nodal, tauc);
  face.evaluate(f_nodal, floatation);

  for (unsigned int q = 0; q < face.n_pts(); ++q) {
    auto W = face.weight(q) / app.physics.scaling;

    bool   grounded = floatation[q] <= 0.0;
    double beta = 0.0, dbeta = 0.0;
    if (grounded) {
      blatter_sliding(&app.physics, tauc[q], u[q].u, u[q].v, &beta, &dbeta);
    }

    // loop over all test functions
    for (int t = 0; t < Nk; ++t) {
      auto psi = face.chi(q, t);
      for (int s = 0; s < Nk; ++s) {
        auto phi = face.chi(q, s);

        double p = psi * phi;

        K[t * 2 + 0][s * 2 + 0] += W * p * (beta + dbeta * u[q].u * u[q].u);
        K[t * 2 + 0][s * 2 + 1] += W * p * dbeta * u[q].u * u[q].v;
        K[t * 2 + 1][s * 2 + 0] += W * p * dbeta * u[q].v * u[q].u;
        K[t * 2 + 1][s * 2 + 1] += W * p * (beta + dbeta * u[q].v * u[q].v);
      }
    }
  }
}

/*!
 * Set the Jacobian to identity at Dirichlet nodes.
 */
static PetscErrorCode jacobian_dirichlet(const BlatterApp &app, const DMDALocalInfo &info, Parameters **P, Mat J) {
  PetscFunctionBeginUser;

  // take care of Dirichlet nodes (both explicit and grid points outside the domain)
  //
  // here we loop over all the *owned* nodes
  for (int j = info.ys; j < info.ys + info.ym; j++) {
    for (int i = info.xs; i < info.xs + info.xm; i++) {
      for (int k = info.zs; k < info.zs + info.zm; k++) {
        if ((int)P[j][i].node_type == NODE_EXTERIOR or app.problem->dirichlet_node(i, j, k)) {

          double identity[4] = { 1.0, 0, 0, 1.0 };

          MatStencil row;
          row.i = k; // STORAGE_ORDER
          row.j = i; // STORAGE_ORDER
          row.k = j; // STORAGE_ORDER
          row.c = 0;
          PetscCall(MatSetValuesBlockedStencil(J, 1, &row, 1, &row, identity, ADD_VALUES));
        }
      }
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

} // end of namespace native

/*!
 * Compute the Jacobian matrix.
 */
PetscErrorCode native_jacobian(DMDALocalInfo *petsc_info, const Vector2d ***X, Mat A, Mat J, BlatterApp *app) {
  using namespace native;

  PetscFunctionBeginUser;

  auto info = grid_transpose(*petsc_info);

  // Zero out the Jacobian in preparation for updating it.
  PetscCall(MatZeroEntries(J));

  // Stencil width of 1 is not very important, but if info.sw > 1 will lead to more
  // redundant computation (we would be looping over elements that don't contribute to
  // any owned nodes).
  assert(info.sw == 1);

  const Config  &c       = app->config;
  const Problem &problem = *app->problem;

  // horizontal grid spacing is the same on all multigrid levels
  double x_min = c.x_min, y_min = c.y_min, dx = c.dx, dy = c.dy;

  fem::Q1Element3 element(info, fem::Q13DQuadrature8(), dx, dy, x_min, y_min);

  fem::Q1Element3Face face4(dx, dy, fem::Q1Quadrature4()), face100(dx, dy, fem::Q1QuadratureN(10));

  auto work = std::unique_ptr<Work>(new Work);

  // scalar quantities
  double z[Nk];
  double floatation[Nk], bottom_elevation[Nk], ice_thickness[Nk];
  double B_nodal[Nk], basal_yield_stress[Nk];
  int    node_type[Nk];

  // 2D vector quantities
  Vector2d velocity[Nk];

  // note: we use info.da below because ice hardness is on the grid corresponding to the
  // current multigrid level
  Hardness hardness(info.da);

  Parameters **P;
  PetscCall(DMDAVecGetArrayRead(app->da2, app->P_local, &P));

  // loop over all the elements that have at least one owned node
  for (int j = info.gys; j < info.gys + info.gym - 1; j++) {
    for (int i = info.gxs; i < info.gxs + info.gxm - 1; i++) {

      // Initialize 2D geometric info at element nodes
      nodal_parameter_values(element, P, i, j, node_type, bottom_elevation, ice_thickness, NULL, NULL);

      // skip ice-free (exterior) columns
      if (exterior_element(node_type)) {
        continue;
      }

      // loop over elements in a column
      for (int k = info.gzs; k < info.gzs + info.gzm - 1; k++) {

        // Element-local Jacobian matrix (there are Nk vector valued degrees of freedom
        // per element, for a total of Nk*Nk = 64 entries in the local Jacobian.
        double K[2 * Nk][2 * Nk];
        memset(K, 0, sizeof(K));

        // Compute z coordinates of the nodes of this element
        for (int n = 0; n < Nk; ++n) {
          auto I = element.local_to_global(i, j, k, n);
          z[n]   = grid_z(bottom_elevation[n], ice_thickness[n], info.mz, I.k);
        }

        // Compute values of chi, chi_x, chi_y, chi_z and quadrature weights at quadrature
        // points on this physical element
        element.reset(i, j, k, z);

        // Get nodal values of ice velocity.
        {
          element.nodal_values(X, velocity);

          // Don't contribute to Dirichlet nodes
          for (int n = 0; n < Nk; ++n) {
            auto I = element.local_to_global(n);
            if (problem.dirichlet_node(I.i, I.j, I.k)) {
              element.mark_row_invalid(n);
              element.mark_col_invalid(n);
              velocity[n] = problem.u_bc(element.x(n), element.y(n), element.z(n));
            }
          }
        }

        // Get nodal values of ice hardness.
        element.nodal_values((PetscScalar const *const *const *)hardness.array(), B_nodal);

        // compute the local contribution
        jacobian_f(*app, *work, element, velocity, B_nodal, K);

        // basal boundary
        if (k == 0) {
          for (int n = 0; n < Nk; ++n) {
            auto I = element.local_to_global(n);

            basal_yield_stress[n] = P[I.j][I.i].tauc;
            floatation[n]         = P[I.j][I.i].floatation;
          }

          // use an N*N-point equally-spaced quadrature at grounding lines
          fem::Q1Element3Face *face = grounding_line(floatation) ? &face100 : &face4;
          face->reset(fem::q13d::FACE_BOTTOM, z);

          jacobian_basal(*app, *work, *face, basal_yield_stress, floatation, velocity, K);
        }

        // fill the lower-triangular part of the element Jacobian using the fact that J is
        // symmetric
        for (int t = 0; t < Nk; ++t) {
          for (int s = 0; s < t; ++s) {
            K[t * 2 + 0][s * 2 + 0] = K[s * 2 + 0][t * 2 + 0];
            K[t * 2 + 1][s * 2 + 0] = K[s * 2 + 0][t * 2 + 1];
            K[t * 2 + 0][s * 2 + 1] = K[s * 2 + 1][t * 2 + 0];
            K[t * 2 + 1][s * 2 + 1] = K[s * 2 + 1][t * 2 + 1];
          }
        }

        PetscCall(element.add_contribution(&K[0][0], J));
      } // end of the loop over k
    } // end of the loop over i
  } // end of the loop over j

  PetscCall(jacobian_dirichlet(*app, info, P, J));

  PetscCall(DMDAVecRestoreArrayRead(app->da2, app->P_local, &P));

  PetscCall(MatAssemblyBegin(J, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(J, MAT_FINAL_ASSEMBLY));
  if (A != J) {
    PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  }

  PetscCall(MatSetOption(J, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_TRUE));
  PetscCall(MatSetOption(J, MAT_SYMMETRIC, PETSC_TRUE));

  PetscFunctionReturn(PETSC_SUCCESS);
}
