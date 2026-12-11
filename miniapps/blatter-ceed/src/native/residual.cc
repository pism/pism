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

/* Residual evaluation: pism/stressbalance/blatter/residual.cc with PISM dependencies
 * removed. Virtual methods overridden by PISM's verification tests are replaced by calls
 * to pointwise functions of the Problem class.
 */

#include <cassert>

#include "blatter.hh"
#include "native/internal.hh"

namespace native {

static const Vector2d u_exterior = { 0.0, 0.0 };

/*! Compute coordinates of quadrature points of an element. */
static void coordinates(const fem::Q1Element3 &element, double *x, double *y, double *z) {
  double x_nodal[Nk], y_nodal[Nk], z_nodal[Nk];
  for (int n = 0; n < Nk; ++n) {
    x_nodal[n] = element.x(n);
    y_nodal[n] = element.y(n);
    z_nodal[n] = element.z(n);
  }
  element.evaluate(x_nodal, x);
  element.evaluate(y_nodal, y);
  element.evaluate(z_nodal, z);
}

/*! Compute coordinates of quadrature points of a face of an element. */
static void coordinates(const fem::Q1Element3 &element, const fem::Q1Element3Face &face, double *x, double *y,
                        double *z) {
  double x_nodal[Nk], y_nodal[Nk], z_nodal[Nk];
  for (int n = 0; n < Nk; ++n) {
    x_nodal[n] = element.x(n);
    y_nodal[n] = element.y(n);
    z_nodal[n] = element.z(n);
  }
  face.evaluate(x_nodal, x);
  face.evaluate(y_nodal, y);
  face.evaluate(z_nodal, z);
}

/*!
 * Computes the residual contribution of the "main" part of the Blatter system.
 */
static void residual_f(const BlatterApp &app, Work &work, const fem::Q1Element3 &element, const Vector2d *u_nodal,
                       const double *B_nodal, Vector2d *residual) {

  Vector2d *u = work.v[0], *u_x = work.v[1], *u_y = work.v[2], *u_z = work.v[3];

  double *B = work.s[0];

  // evaluate u and its partial derivatives at quadrature points
  element.evaluate(u_nodal, u, u_x, u_y, u_z);

  // evaluate B (ice hardness) at quadrature points
  element.evaluate(B_nodal, B);

  // loop over all quadrature points
  for (unsigned int q = 0; q < element.n_pts(); ++q) {
    auto W = element.weight(q) / app.physics.scaling;

    double ux = u_x[q].u, uy = u_y[q].u, uz = u_z[q].u, vx = u_x[q].v, vy = u_y[q].v, vz = u_z[q].v;

    double gamma = blatter_gamma(ux, uy, uz, vx, vy, vz);

    double eta, deta;
    blatter_viscosity(&app.physics, B[q], gamma, &eta, &deta);

    // loop over all test functions
    for (int t = 0; t < Nk; ++t) {
      const auto &psi = element.chi(q, t);

      residual[t].u += W * (eta * (psi.dx * (4.0 * ux + 2.0 * vy) + psi.dy * (uy + vx) + psi.dz * uz));
      residual[t].v += W * (eta * (psi.dx * (uy + vx) + psi.dy * (2.0 * ux + 4.0 * vy) + psi.dz * vz));
    }
  }
}

/*!
 * Computes the residual contribution of the "source term": the driving stress
 *
 * F = rho g grad(s)
 *
 * or the forcing term of a manufactured solution.
 */
static void residual_source_term(const BlatterApp &app, Work &work, const fem::Q1Element3 &element,
                                 const double *surface, Vector2d *residual) {

  if (app.problem->driving_stress) {
    double *s = work.s[2], *s_x = work.s[0], *s_y = work.s[1], *s_z = work.s[3];

    element.evaluate(surface, s, s_x, s_y, s_z);

    for (unsigned int q = 0; q < element.n_pts(); ++q) {
      auto W = element.weight(q) / app.physics.scaling;

      auto F = app.physics.rho_ice_g * Vector2d(s_x[q], s_y[q]);

      for (int t = 0; t < Nk; ++t) {
        const auto &psi = element.chi(q, t);

        residual[t] += W * psi.val * F;
      }
    }
  } else {
    double *x = work.s[0], *y = work.s[1], *z = work.s[2];

    coordinates(element, x, y, z);

    for (unsigned int q = 0; q < element.n_pts(); ++q) {
      auto W = element.weight(q) / app.physics.scaling;

      auto F = app.problem->volume_source(x[q], y[q], z[q]);

      for (int t = 0; t < Nk; ++t) {
        const auto &psi = element.chi(q, t);

        residual[t] += W * psi.val * F;
      }
    }
  }
}

/*!
 * Computes the residual contribution of the basal boundary condition.
 *
 * This takes care of basal sliding and of the bottom-surface forcing of manufactured
 * solutions.
 */
static void residual_basal(const BlatterApp &app, Work &work, const fem::Q1Element3 &element,
                           const fem::Q1Element3Face &face, const double *tauc_nodal, const double *f_nodal,
                           const Vector2d *u_nodal, Vector2d *residual) {

  if (app.problem->sliding) {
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

        residual[t] += W * psi * beta * u[q];
      }
    }
  }

  if (app.problem->has_base_load) {
    double *x = work.s[0], *y = work.s[1], *z = work.s[2];

    coordinates(element, face, x, y, z);

    for (unsigned int q = 0; q < face.n_pts(); ++q) {
      auto W = face.weight(q) / app.physics.scaling;
      auto F = app.problem->base_load(x[q], y[q], z[q]);

      for (int t = 0; t < Nk; ++t) {
        auto psi = face.chi(q, t);

        residual[t] += -W * psi * F;
      }
    }
  }
}

/*!
 * Top surface contribution to the residual.
 *
 * This is used by manufactured solutions only: normally the top surface is stress-free.
 */
static void residual_surface(const BlatterApp &app, Work &work, const fem::Q1Element3 &element,
                             const fem::Q1Element3Face &face, Vector2d *residual) {
  if (not app.problem->has_surface_load) {
    return;
  }

  double *x = work.s[0], *y = work.s[1], *z = work.s[2];

  coordinates(element, face, x, y, z);

  for (unsigned int q = 0; q < face.n_pts(); ++q) {
    auto W = face.weight(q) / app.physics.scaling;
    auto F = app.problem->surface_load(x[q], y[q], z[q]);

    for (int t = 0; t < Nk; ++t) {
      auto psi = face.chi(q, t);

      residual[t] += -W * psi * F;
    }
  }
}

/*! Computes the residual contribution of lateral boundary conditions.
 *
 * This takes care of the "calving front" stress boundary conditions and of the lateral
 * forcing of manufactured solutions.
 */
static void residual_lateral(const BlatterApp &app, Work &work, const fem::Q1Element3 &element,
                             const fem::Q1Element3Face &face, const double *surface_nodal, const double *z_nodal,
                             const double *sl_nodal, Vector2d *residual) {

  if (app.problem->ocean_pressure) {
    double *z = work.s[0], *s = work.s[1], *sea_level = work.s[2];

    // compute physical coordinates of quadrature points on this face
    face.evaluate(surface_nodal, s);
    face.evaluate(z_nodal, z);
    face.evaluate(sl_nodal, sea_level);

    // loop over all quadrature points
    for (unsigned int q = 0; q < face.n_pts(); ++q) {
      auto     W  = face.weight(q) / app.physics.scaling;
      auto     N3 = face.normal(q);
      Vector2d N  = { N3.x, N3.y };

      double ice_depth = s[q] - z[q], p_ice = app.physics.rho_ice_g * ice_depth,
             water_depth = std::max(sea_level[q] - z[q], 0.0), p_ocean = app.physics.rho_ocean_g * water_depth;

      // loop over all test functions
      for (int t = 0; t < Nk; ++t) {
        auto psi = face.chi(q, t);

        residual[t] += -W * psi * (p_ice - p_ocean) * N;
      }
    }
  }

  if (app.problem->has_lateral_load) {
    double *x = work.s[0], *y = work.s[1], *z = work.s[2];

    coordinates(element, face, x, y, z);

    for (unsigned int q = 0; q < face.n_pts(); ++q) {
      auto W = face.weight(q) / app.physics.scaling;
      auto N = face.normal(q);
      auto F = app.problem->lateral_load(x[q], y[q], z[q], N.x, N.y);

      for (int t = 0; t < Nk; ++t) {
        auto psi = face.chi(q, t);

        residual[t] += W * psi * F;
      }
    }
  }
}

/*! Set the residual at Dirichlet locations
 *
 * Compute the residual at Dirichlet locations and reset the residual to zero elsewhere.
 */
static void residual_dirichlet(const BlatterApp &app, const DMDALocalInfo &info, Parameters **P,
                               const Vector2d ***x, Vector2d ***R) {

  const Config &c = app.config;

  double x_min = c.x_min, y_min = c.y_min, dx = c.dx, dy = c.dy;

  // Compute the residual at Dirichlet BC nodes and reset the residual to zero elsewhere.
  //
  // here we loop over all the *owned* nodes
  for (int j = info.ys; j < info.ys + info.ym; j++) {
    for (int i = info.xs; i < info.xs + info.xm; i++) {
      // Dirichlet nodes
      if ((int)P[j][i].node_type == NODE_EXTERIOR) {
        for (int k = info.zs; k < info.zs + info.zm; k++) {
          R[j][i][k] = x[j][i][k] - u_exterior; // STORAGE_ORDER
        }
        continue;
      }

      for (int k = info.zs; k < info.zs + info.zm; k++) {
        // reset to zero
        R[j][i][k] = 0.0; // STORAGE_ORDER

        if (app.problem->dirichlet_node(i, j, k)) {
          double xx = x_min + i * dx, yy = y_min + j * dy, b = P[j][i].bed, H = P[j][i].thickness,
                 zz = grid_z(b, H, info.mz, k);
          Vector2d U_bc = app.problem->u_bc(xx, yy, zz);

          R[j][i][k] = x[j][i][k] - U_bc; // STORAGE_ORDER
        }
      }
    }
  }
}

} // end of namespace native

/*!
 * Computes the residual.
 */
PetscErrorCode native_function(DMDALocalInfo *petsc_info, const Vector2d ***X, Vector2d ***R, BlatterApp *app) {
  using namespace native;

  PetscFunctionBeginUser;
  auto info = grid_transpose(*petsc_info);

  // Stencil width of 1 is not very important, but if info.sw > 1 will lead to more
  // redundant computation (we would be looping over elements that don't contribute to
  // any owned nodes).
  assert(info.sw == 1);

  const Config  &c       = app->config;
  const Problem &problem = *app->problem;

  // horizontal grid spacing is the same on all multigrid levels
  double x_min = c.x_min, y_min = c.y_min, dx = c.dx, dy = c.dy;

  fem::Q1Element3 element(info, fem::Q13DQuadrature8(), dx, dy, x_min, y_min);

  // 4-point Gaussian quadrature and the 100-point quadrature for grounding lines and
  // partially-submerged faces
  fem::Q1Element3Face face4(dx, dy, fem::Q1Quadrature4()), face100(dx, dy, fem::Q1QuadratureN(10));

  assert(element.n_pts() <= Nq_max);

  auto work = std::unique_ptr<Work>(new Work);

  // scalar quantities
  double z[Nk];
  double floatation[Nk], sea_level[Nk], bottom_elevation[Nk], ice_thickness[Nk], surface_elevation[Nk];
  double B[Nk], basal_yield_stress[Nk];
  int    node_type[Nk];

  // 2D vector quantities
  Vector2d velocity[Nk], R_nodal[Nk];

  // note: we use info.da below because ice hardness is on the grid corresponding to the
  // current multigrid level
  Hardness ice_hardness(info.da);

  // grid points in an element (ghosted) -- 2D parameters are the same on all levels
  Parameters **P;
  PetscCall(DMDAVecGetArrayRead(app->da2, app->P_local, &P));

  // Compute the residual at Dirichlet nodes and set it to zero elsewhere.
  residual_dirichlet(*app, info, P, X, R);

  // loop over all the elements that have at least one owned node
  for (int j = info.gys; j < info.gys + info.gym - 1; j++) {
    for (int i = info.gxs; i < info.gxs + info.gxm - 1; i++) {

      // Initialize 2D geometric info at element nodes
      nodal_parameter_values(element, P, i, j, node_type, bottom_elevation, ice_thickness, surface_elevation,
                             sea_level);

      // skip ice-free (exterior) elements
      if (exterior_element(node_type)) {
        continue;
      }

      // loop over elements in a column
      for (int k = info.gzs; k < info.gzs + info.gzm - 1; k++) {

        // Reset element residual to zero in preparation.
        for (int n = 0; n < Nk; ++n) {
          R_nodal[n] = 0.0;
        }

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

          // Take care of Dirichlet BC: don't contribute to Dirichlet nodes and set nodal
          // values of the current iterate to Dirichlet BC values.
          for (int n = 0; n < Nk; ++n) {
            auto I = element.local_to_global(n);
            if (problem.dirichlet_node(I.i, I.j, I.k)) {
              element.mark_row_invalid(n);
              velocity[n] = problem.u_bc(element.x(n), element.y(n), element.z(n));
            }
          }
        }

        // Get nodal values of ice hardness.
        element.nodal_values((PetscScalar const *const *const *)ice_hardness.array(), B);

        // "main" part of the residual
        residual_f(*app, *work, element, velocity, B, R_nodal);

        // the "source term", i.e. the driving stress
        residual_source_term(*app, *work, element, surface_elevation, R_nodal);

        // basal boundary
        if (k == 0) {
          for (int n = 0; n < Nk; ++n) {
            auto I = element.local_to_global(n);

            basal_yield_stress[n] = P[I.j][I.i].tauc;
            floatation[n]         = P[I.j][I.i].floatation;
          }

          // use an N*N-point equally-spaced quadrature at grounding lines
          fem::Q1Element3Face *face = grounding_line(floatation) ? &face100 : &face4;
          // face 4 is the bottom face in fem::q13d::incident_nodes
          face->reset(fem::q13d::FACE_BOTTOM, z);

          residual_basal(*app, *work, element, *face, basal_yield_stress, floatation, velocity, R_nodal);
        }

        // lateral boundary
        // loop over all vertical faces (see fem::q13d::incident_nodes for the order)
        for (int f = 0; f < 4; ++f) {
          if (problem.marine_boundary(f, node_type, bottom_elevation, sea_level)) {
            // use an N*N-point equally-spaced quadrature for partially-submerged faces
            fem::Q1Element3Face *face = (partially_submerged_face(f, z, sea_level) ? &face100 : &face4);
            face->reset(f, z);

            residual_lateral(*app, *work, element, *face, surface_elevation, z, sea_level, R_nodal);
          }
        } // end of the loop over element faces

        // top boundary (verification tests only)
        if (k == info.mz - 2) {
          face4.reset(fem::q13d::FACE_TOP, z);

          residual_surface(*app, *work, element, face4, R_nodal);
        }

        element.add_contribution(R_nodal, R);
      } // end of the loop over k
    } // end of the loop over i
  } // end of the loop over j

  PetscCall(DMDAVecRestoreArrayRead(app->da2, app->P_local, &P));
  PetscFunctionReturn(PETSC_SUCCESS);
}
