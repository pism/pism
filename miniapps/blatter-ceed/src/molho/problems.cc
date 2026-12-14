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

/* MOLHO problem definitions:
 *
 * - ISMIP-HOM experiments A-D, using the inputs of the Blatter mini-app,
 * - an inclined slab (the solution is known in closed form),
 * - a manufactured solution.
 */

#include <cmath>
#include <sstream>
#include <stdexcept>

#include "molho/molho.hh"

namespace {

/*!
 * ISMIP-HOM experiments A-D: the same bed, thickness and basal resistance as in the
 * Blatter mini-app (see ISMIPHOM in problems.cc).
 *
 * Experiments A and B emulate a no-slip bed using a very large basal resistance
 * (1e16 Pa a/m). That is too large here: the basal velocity is the *difference* of two
 * unknowns, u_b = u - u_d, and with velocities of 1e-6 m/s its round-off error
 * (1e-22 m/s) times 1e16 Pa a/m is a few times 1e-4 of the driving stress. So the
 * resistance is limited to `beta_max` (1e8 Pa a/m by default: sliding of about
 * 1e-3 m/year).
 */
class MolhoISMIPHOM : public MolhoProblem {
public:
  MolhoISMIPHOM(const std::string &name, const Config &config, const MolhoContext &physics) : m_config(config) {
    m_problem = create_problem(name, config);

    x_periodic = m_problem->x_periodic;
    y_periodic = m_problem->y_periodic;

    PetscReal beta_max = 1e8; // Pa a/m
    PetscOptionsGetReal(NULL, NULL, "-beta_max", &beta_max, NULL);
    // linear sliding: beta = tauc / u_threshold
    m_beta_max = beta_max;
    m_tauc_max = beta_max * seconds_per_year * physics.physics.sliding_u_threshold;
    m_limited  = m_problem->tauc(0.0, 0.0) > m_tauc_max;
  }

  std::string name() const {
    std::ostringstream result;
    result << m_problem->name();
    if (m_limited) {
      result << " (basal resistance limited to " << m_beta_max << " Pa a/m)";
    }
    return result.str();
  }

  void parameters(double x, double y, MolhoParameters &p) const {
    Parameters P;
    P.bed        = m_problem->bed(x, y);
    P.thickness  = m_problem->thickness(x, y);
    P.node_type  = NODE_INTERIOR;
    P.tauc       = m_problem->tauc(x, y);
    P.sea_level  = m_problem->sea_level(x, y);
    P.floatation = -1.0;
    m_problem->adjust_parameters(x, y, P);

    p.bed       = P.bed;
    p.thickness = P.thickness;
    p.surface   = P.bed + P.thickness;
    p.tauc      = std::min((double)P.tauc, m_tauc_max);
    p.hardness  = m_config.hardness();
  }

private:
  Config                   m_config;
  std::unique_ptr<Problem> m_problem;
  double                   m_beta_max, m_tauc_max;
  bool                     m_limited;
};

/*!
 * An inclined slab of uniform thickness, periodic in both directions.
 *
 * Membrane stresses vanish, so with a linear sliding law (pseudo-plastic, q = 1)
 *
 *   u_b = tau_d / beta,  u_d = 2 A tau_d^n H / (n + 2),  tau_d = rho g H tan(slope),
 *
 * which is the SIA: the depth-averaged velocity is u_b + u_d. This is exact if the
 * viscosity regularization is zero. Note that this formula uses neither kappa_1 nor
 * kappa_2.
 *
 * Options: -slab_slope (degrees), -slab_thickness (m), -slab_beta (Pa a/m).
 */
class MolhoSlab : public MolhoProblem {
public:
  MolhoSlab(const Config &config, const MolhoContext &physics, bool ssa) : m_config(config), m_ssa(ssa) {
    PetscReal slope = 0.5, H = 1000.0, beta = 1000.0;
    PetscOptionsGetReal(NULL, NULL, "-slab_slope", &slope, NULL);
    PetscOptionsGetReal(NULL, NULL, "-slab_thickness", &H, NULL);
    PetscOptionsGetReal(NULL, NULL, "-slab_beta", &beta, NULL);

    m_tan  = std::tan(slope * M_PI / 180.0);
    m_H    = H;
    m_beta = beta * seconds_per_year; // Pa s / m
    m_tauc = m_beta * physics.physics.sliding_u_threshold;

    has_exact = (config.sliding_law == BLATTER_SLIDING_PSEUDO_PLASTIC and config.sliding_q == 1.0);
  }

  std::string name() const {
    return "inclined slab";
  }

  void parameters(double x, double y, MolhoParameters &p) const {
    (void)y;
    p.surface   = -x * m_tan;
    p.thickness = m_H;
    p.bed       = p.surface - m_H;
    p.tauc      = m_tauc;
    p.hardness  = m_config.hardness();
  }

  void exact(double x, double y, double *result) const {
    (void)x;
    (void)y;
    const double n = m_config.glen_n, tau_d = m_config.rho_ice * m_config.g * m_H * m_tan,
                 A = m_config.softness * m_config.enhancement;

    // SSA: no vertical shear
    const double u_b = tau_d / m_beta, u_d = m_ssa ? 0.0 : 2.0 * A * std::pow(tau_d, n) * m_H / (n + 2.0);

    result[0] = u_b + u_d;
    result[1] = 0.0;
    result[2] = u_d;
    result[3] = 0.0;
  }

private:
  bool m_ssa;
  Config m_config;
  double m_tan, m_H, m_beta, m_tauc;
};

/*! A number and its derivatives with respect to x and y (forward-mode differentiation). */
struct Dual {
  double v, x, y;
  Dual(double value = 0.0, double dx = 0.0, double dy = 0.0) : v(value), x(dx), y(dy) {
  }
};

Dual operator+(const Dual &a, const Dual &b) {
  return { a.v + b.v, a.x + b.x, a.y + b.y };
}
Dual operator-(const Dual &a, const Dual &b) {
  return { a.v - b.v, a.x - b.x, a.y - b.y };
}
Dual operator*(const Dual &a, const Dual &b) {
  return { a.v * b.v, a.x * b.v + a.v * b.x, a.y * b.v + a.v * b.y };
}
Dual operator/(const Dual &a, const Dual &b) {
  double r = a.v / b.v;
  return { r, (a.x - r * b.x) / b.v, (a.y - r * b.y) / b.v };
}
Dual sin(const Dual &a) {
  return { std::sin(a.v), std::cos(a.v) * a.x, std::cos(a.v) * a.y };
}
Dual cos(const Dual &a) {
  return { std::cos(a.v), -std::sin(a.v) * a.x, -std::sin(a.v) * a.y };
}
Dual pow(const Dual &a, double p) {
  double r = std::pow(a.v, p), d = p * r / a.v;
  return { r, d * a.x, d * a.y };
}

/*!
 * A manufactured solution: smooth periodic velocity fields, ice thickness and basal yield
 * stress on a flat surface (no driving stress). The source term that makes these fields a
 * solution is computed from the equations in the strong form,
 *
 *   -div(F_c) + f_c = source_c,
 *
 * using forward-mode differentiation of the fluxes F_c (written here, independently of
 * the code used by the solver). Needs the pseudo-plastic sliding law.
 *
 * The phase shift in v ensures that the strain rates of the depth-averaged velocity do not
 * vanish at the same point for any aspect ratio of the domain. (Without it the viscosity
 * has sharp peaks if the deformational velocity is zero, i.e. with -ssa, and the error
 * decays slower than h^2 on grids one can afford.)
 */
class MolhoManufactured : public MolhoProblem {
public:
  MolhoManufactured(const Config &config, const MolhoContext &physics, bool ssa)
      : m_config(config), m_physics(physics) {
    has_exact  = true;
    has_source = true;

    if (config.sliding_law != BLATTER_SLIDING_PSEUDO_PLASTIC) {
      throw std::runtime_error("the manufactured solution needs '-sliding_law pseudo_plastic'");
    }

    m_kx = 2.0 * M_PI / (config.Mx * config.dx);
    m_ky = 2.0 * M_PI / (config.My * config.dy);
    m_U0 = 100.0 / seconds_per_year;
    // SSA: the deformational velocity is zero, so this is a manufactured solution of the SSA
    m_U1 = ssa ? 0.0 : 50.0 / seconds_per_year;

    // check hand-written derivatives of the solution
    for (int k = 0; k < 5; ++k) {
      State s = state(config.x_min + 0.37 * k * config.Mx * config.dx, config.y_min + 0.23 * k * config.My * config.dy);
      for (int c = 0; c < 4; ++c) {
        double scale = m_U0 * m_kx;
        if (std::fabs(s.q[c].x - s.G[c][0].v) > 1e-12 * scale or std::fabs(s.q[c].y - s.G[c][1].v) > 1e-12 * scale) {
          throw std::runtime_error("manufactured solution: inconsistent derivatives");
        }
      }
    }
  }

  std::string name() const {
    return "manufactured solution";
  }

  void parameters(double x, double y, MolhoParameters &p) const {
    State s     = state(x, y);
    p.surface   = 0.0;
    p.thickness = s.H.v;
    p.bed       = -s.H.v;
    p.tauc      = s.tauc.v;
    p.hardness  = m_config.hardness();
  }

  void exact(double x, double y, double *result) const {
    State s = state(x, y);
    for (int c = 0; c < 4; ++c) {
      result[c] = s.q[c].v;
    }
  }

  void source(double x, double y, double *result) const {
    const BlatterContext &p  = m_physics.physics;
    const double          k1 = m_physics.kappa1, k2 = m_physics.kappa2, B = m_config.hardness();

    const State s = state(x, y);
    const Dual *q = s.q, H = s.H;
    const Dual(*G)[2] = s.G;

    const Dual E2  = M(G[0][0], G[0][1], G[1][0], G[1][1]) + Dual(k1) * M(G[2][0], G[2][1], G[3][0], G[3][1]) +
                     Dual(k2) * (q[2] * q[2] + q[3] * q[3]) / (H * H);
    const Dual eta = Dual(p.E_viscosity * 0.5 * B) * pow(Dual(p.viscosity_eps) + E2, p.viscosity_power);

    const Dual ub = q[0] - q[2], vb = q[1] - q[3];
    const Dual beta = (s.tauc * Dual(std::pow(p.sliding_u_threshold, -p.sliding_q) / p.sliding_Aq) *
                       pow(Dual(p.sliding_reg2) + ub * ub + vb * vb, 0.5 * (p.sliding_q - 1.0)));

    const Dual eH = eta * H, k1eH = Dual(k1) * eH, shear = Dual(4.0 * k2) * eta / H;

    const Dual F[4][2] = { { eH * (Dual(4.0) * G[0][0] + Dual(2.0) * G[1][1]), eH * (G[0][1] + G[1][0]) },
                           { eH * (G[0][1] + G[1][0]), eH * (Dual(2.0) * G[0][0] + Dual(4.0) * G[1][1]) },
                           { k1eH * (Dual(4.0) * G[2][0] + Dual(2.0) * G[3][1]), k1eH * (G[2][1] + G[3][0]) },
                           { k1eH * (G[2][1] + G[3][0]), k1eH * (Dual(2.0) * G[2][0] + Dual(4.0) * G[3][1]) } };
    const Dual f[4]    = { beta * ub, beta * vb, shear * q[2] - beta * ub, shear * q[3] - beta * vb };

    for (int c = 0; c < 4; ++c) {
      result[c] = -(F[c][0].x + F[c][1].y) + f[c].v;
    }
  }

private:
  /*! The solution, its gradient (as functions of x and y) and input fields at a point. */
  struct State {
    Dual q[4], G[4][2], H, tauc;
  };

  static Dual M(const Dual &ux, const Dual &uy, const Dual &vx, const Dual &vy) {
    return ux * ux + vy * vy + ux * vy + Dual(0.25) * (uy + vx) * (uy + vx);
  }

  State state(double x_, double y_) const {
    const Dual x(m_kx * (x_ - m_config.x_min), m_kx, 0.0), y(m_ky * (y_ - m_config.y_min), 0.0, m_ky);
    const Dual U0(m_U0), U1(m_U1), kx(m_kx), ky(m_ky), two(2.0), shift(M_PI / 4.0);

    State s;
    s.q[0] = U0 * (Dual(1.0) + Dual(0.5) * sin(x) * cos(y));
    s.q[1] = Dual(-1.0) * U0 * Dual(0.3) * sin(x) * sin(y + shift);
    s.q[2] = U1 * (Dual(1.0) + Dual(0.4) * cos(x) * cos(y));
    s.q[3] = U1 * Dual(0.2) * sin(x) * sin(two * y);

    s.G[0][0] = U0 * Dual(0.5) * kx * cos(x) * cos(y);
    s.G[0][1] = Dual(-1.0) * U0 * Dual(0.5) * ky * sin(x) * sin(y);
    s.G[1][0] = Dual(-1.0) * U0 * Dual(0.3) * kx * cos(x) * sin(y + shift);
    s.G[1][1] = Dual(-1.0) * U0 * Dual(0.3) * ky * sin(x) * cos(y + shift);
    s.G[2][0] = Dual(-1.0) * U1 * Dual(0.4) * kx * sin(x) * cos(y);
    s.G[2][1] = Dual(-1.0) * U1 * Dual(0.4) * ky * cos(x) * sin(y);
    s.G[3][0] = U1 * Dual(0.2) * kx * cos(x) * sin(two * y);
    s.G[3][1] = U1 * Dual(0.2) * two * ky * sin(x) * cos(two * y);

    s.H    = Dual(1000.0) * (Dual(1.0) + Dual(0.2) * sin(x) * sin(y));
    s.tauc = Dual(1e5) * (Dual(1.0) + Dual(0.5) * cos(x));
    return s;
  }

  Config       m_config;
  MolhoContext m_physics;
  double       m_kx, m_ky, m_U0, m_U1;
};

} // end of the anonymous namespace

std::unique_ptr<MolhoProblem> molho_create_problem(const std::string &name, const Config &config,
                                                   const MolhoContext &physics, bool ssa) {
  if (name.rfind("ismip_hom_", 0) == 0) {
    return std::unique_ptr<MolhoProblem>(new MolhoISMIPHOM(name, config, physics));
  }
  if (name == "slab") {
    return std::unique_ptr<MolhoProblem>(new MolhoSlab(config, physics, ssa));
  }
  if (name == "manufactured") {
    return std::unique_ptr<MolhoProblem>(new MolhoManufactured(config, physics, ssa));
  }
  throw std::runtime_error("unknown problem '" + name + "' (expected ismip_hom_{a,b,c,d}, slab or manufactured)");
}
