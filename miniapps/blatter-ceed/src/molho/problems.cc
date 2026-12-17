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
 * - a manufactured solution,
 * - a dome with an ice margin and ice-free ground around it.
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
Dual sqrt(const Dual &a) {
  double r = std::sqrt(a.v);
  return { r, 0.5 * a.x / r, 0.5 * a.y / r };
}

/*!
 * A manufactured solution: smooth periodic velocity fields, ice thickness and basal yield
 * stress on a flat surface (no driving stress). The source term that makes these fields a
 * solution is computed from the equations in the strong form,
 *
 *   -div(F_c) + f_c = source_c,
 *
 * using forward-mode differentiation of the fluxes F_c (written here, independently of
 * the code used by the solver). Needs the pseudo-plastic sliding law. With -H_reg the
 * equations include the thin-ice terms (the thickness is 800 to 1200 m here, so they
 * matter if H_reg is that large).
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

    // thin ice: H_eff^2 = H^2 + H_reg^2 replaces H^2, and a "spring" pins U_d where H is
    // small compared to H_reg
    const Dual H_eff2 = H * H + Dual(m_physics.H_reg2), H_eff = sqrt(H_eff2);
    const Dual sigma  = Dual(m_physics.spring * B) * (H_eff - H) / H_eff2;

    const Dual E2  = M(G[0][0], G[0][1], G[1][0], G[1][1]) + Dual(k1) * M(G[2][0], G[2][1], G[3][0], G[3][1]) +
                     Dual(k2) * (q[2] * q[2] + q[3] * q[3]) / H_eff2;
    const Dual eta = Dual(p.E_viscosity * 0.5 * B) * pow(Dual(p.viscosity_eps) + E2, p.viscosity_power);

    const Dual ub = q[0] - q[2], vb = q[1] - q[3];
    const Dual beta = (s.tauc * Dual(std::pow(p.sliding_u_threshold, -p.sliding_q) / p.sliding_Aq) *
                       pow(Dual(p.sliding_reg2) + ub * ub + vb * vb, 0.5 * (p.sliding_q - 1.0)));

    const Dual eH = eta * H, k1eH = Dual(k1) * eH, shear = Dual(4.0 * k2) * (eta * H / H_eff2 + sigma);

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

/*!
 * A dome of ice on a flat bed with ice-free ground around it: a problem with an ice
 * margin. Not periodic; needs the thin-ice regularization (-H_reg).
 *
 * The surface elevation is s = H_0 (1 - (r / R)^p)^q for r < R and zero elsewhere, where
 * r is the distance from the center of the domain.
 *
 * - "bueler" (the default): p = (n + 1) / n, q = n / (2 n + 2), the steady state of the
 *   isothermal SIA with uniform accumulation. The margin is a cliff on a grid (the slope
 *   is infinite at r = R) and the SIA velocity is unbounded there.
 * - "parabola": p = 2, q = 1. The thickness goes to zero linearly.
 *
 * The basal resistance is uniform, including the ice-free ground.
 *
 * There is no exact solution. exact() is the SIA with sliding (see MolhoSlab), which
 * MOLHO approaches where membrane stresses are small: away from the divide and from the
 * margin, if the dome is much wider than it is thick. It is compared to the solution
 * where 0.25 R < r < 0.75 R.
 *
 * A nunatak (-dome_nunatak_height above zero): within a disc the bed is at this elevation
 * instead of zero, a pillar with vertical walls. The ice on it is what remains of the
 * dome above the bed, but at least -dome_nunatak_ice: bare rock by default if the
 * pillar is higher than the dome. The disc is at the distance -dome_nunatak_position
 * (a fraction of R) from the center, 30 degrees from the x axis, so that its walls are
 * not aligned with the grid. This is a test of "rock cannot push ice" (-rock_clip); the
 * comparison to the SIA is switched off. With -dome_nunatak_flush the bed in the disc is
 * at the surface of the dome instead: bare rock that does not stand above the ice, which
 * is what a nunatak of any height should act like.
 *
 * Options: -dome_shape (bueler, parabola), -dome_radius (m; default: 3/8 of the smaller
 * side of the domain), -dome_thickness (H_0, m), -dome_beta (Pa a/m),
 * -dome_nunatak_height (m; default: 0, no nunatak), -dome_nunatak_radius (m; default:
 * R / 8), -dome_nunatak_position (default: 0.5), -dome_nunatak_ice (m; default: 0),
 * -dome_nunatak_flush.
 */
class MolhoDome : public MolhoProblem {
public:
  MolhoDome(const Config &config, const MolhoContext &physics, bool ssa) : m_config(config), m_ssa(ssa) {
    x_periodic = false;
    y_periodic = false;

    const double Lx = (config.Mx - 1) * config.dx, Ly = (config.My - 1) * config.dy;
    m_xc = config.x_min + 0.5 * Lx;
    m_yc = config.y_min + 0.5 * Ly;

    PetscReal R = 0.375 * std::min(Lx, Ly), H0 = 1000.0, beta = 1000.0;
    char      shape[64] = "bueler";
    PetscOptionsGetReal(NULL, NULL, "-dome_radius", &R, NULL);
    PetscOptionsGetReal(NULL, NULL, "-dome_thickness", &H0, NULL);
    PetscOptionsGetReal(NULL, NULL, "-dome_beta", &beta, NULL);
    PetscOptionsGetString(NULL, NULL, "-dome_shape", shape, sizeof(shape), NULL);

    const double n = config.glen_n;
    m_shape = shape;
    if (m_shape == "bueler") {
      m_p = (n + 1.0) / n;
      m_q = n / (2.0 * n + 2.0);
    } else if (m_shape == "parabola") {
      m_p = 2.0;
      m_q = 1.0;
    } else {
      throw std::runtime_error("invalid -dome_shape " + m_shape + " (expected bueler or parabola)");
    }
    if (not(R > 0.0 and H0 > 0.0 and beta > 0.0)) {
      throw std::runtime_error("-dome_radius, -dome_thickness and -dome_beta have to be positive");
    }

    m_R    = R;
    m_H0   = H0;
    m_beta = beta * seconds_per_year; // Pa s / m
    m_tauc = m_beta * physics.physics.sliding_u_threshold;

    PetscReal height = 0.0, radius = R / 8.0, position = 0.5, ice = 0.0;
    PetscOptionsGetReal(NULL, NULL, "-dome_nunatak_height", &height, NULL);
    PetscOptionsGetReal(NULL, NULL, "-dome_nunatak_radius", &radius, NULL);
    PetscOptionsGetReal(NULL, NULL, "-dome_nunatak_position", &position, NULL);
    PetscOptionsGetReal(NULL, NULL, "-dome_nunatak_ice", &ice, NULL);
    PetscBool flush = PETSC_FALSE;
    PetscOptionsGetBool(NULL, NULL, "-dome_nunatak_flush", &flush, NULL);
    m_nunatak_flush = (flush == PETSC_TRUE);
    if (not(height >= 0.0 and radius > 0.0 and ice >= 0.0)) {
      throw std::runtime_error("-dome_nunatak_height and -dome_nunatak_ice cannot be negative, "
                               "-dome_nunatak_radius has to be positive");
    }
    m_nunatak_height = height;
    m_nunatak_radius = radius;
    m_nunatak_ice    = ice;
    m_xn             = m_xc + position * R * std::cos(M_PI / 6.0);
    m_yn             = m_yc + position * R * std::sin(M_PI / 6.0);

    has_exact = (config.sliding_law == BLATTER_SLIDING_PSEUDO_PLASTIC and config.sliding_q == 1.0 and
                 not nunatak());
    exact_description = "the SIA where 0.25 R < r < 0.75 R (not an exact solution)";
  }

  std::string name() const {
    std::ostringstream result;
    result << "dome (" << m_shape << "), radius " << m_R / 1e3 << " km, thickness " << m_H0 << " m, basal resistance "
           << m_beta / seconds_per_year << " Pa a/m";
    if (m_nunatak_flush) {
      result << "; a nunatak flush with the surface of the dome, radius " << m_nunatak_radius / 1e3 << " km";
    } else if (nunatak()) {
      result << "; a nunatak " << m_nunatak_height << " m high, radius " << m_nunatak_radius / 1e3 << " km, with "
             << m_nunatak_ice << " m of ice on it";
    }
    return result.str();
  }

  void parameters(double x, double y, MolhoParameters &p) const {
    double H, dH;
    profile(std::hypot(x - m_xc, y - m_yc), H, dH);

    p.bed = 0.0;
    if (nunatak() and std::hypot(x - m_xn, y - m_yn) < m_nunatak_radius) {
      if (m_nunatak_flush) {
        p.bed = H;
        H     = 0.0;
      } else {
        p.bed = m_nunatak_height;
        H     = std::max(H - m_nunatak_height, m_nunatak_ice);
      }
    }
    p.thickness = H;
    p.surface   = p.bed + H;
    p.tauc      = m_tauc;
    p.hardness  = m_config.hardness();
  }

  bool in_error_norm(double x, double y) const {
    const double r = std::hypot(x - m_xc, y - m_yc);
    return r > 0.25 * m_R and r < 0.75 * m_R;
  }

  void exact(double x, double y, double *result) const {
    const double r = std::hypot(x - m_xc, y - m_yc);
    double       H, dH;
    profile(r, H, dH);

    result[0] = result[1] = result[2] = result[3] = 0.0;
    if (not(H > 0.0 and r > 0.0)) {
      return;
    }

    const double n = m_config.glen_n, tau_d = m_config.rho_ice * m_config.g * H * std::fabs(dH),
                 A = m_config.softness * m_config.enhancement;

    const double u_b = tau_d / m_beta, u_d = m_ssa ? 0.0 : 2.0 * A * std::pow(tau_d, n) * H / (n + 2.0);

    // down the slope: away from the center
    const double ex = (x - m_xc) / r, ey = (y - m_yc) / r;
    result[0] = (u_b + u_d) * ex;
    result[1] = (u_b + u_d) * ey;
    result[2] = u_d * ex;
    result[3] = u_d * ey;
  }

private:
  bool nunatak() const {
    return m_nunatak_flush or m_nunatak_height > 0.0;
  }

  //! thickness and its derivative with respect to r
  void profile(double r, double &H, double &dH) const {
    H  = 0.0;
    dH = 0.0;
    if (r < m_R) {
      const double t = std::pow(r / m_R, m_p), w = 1.0 - t;
      H = m_H0 * std::pow(w, m_q);
      if (r > 0.0) {
        dH = -m_H0 * m_q * std::pow(w, m_q - 1.0) * m_p * t / r;
      }
    }
  }

  Config      m_config;
  bool        m_ssa;
  std::string m_shape;
  double      m_xc, m_yc, m_R, m_H0, m_beta, m_tauc, m_p, m_q;
  double      m_nunatak_height, m_nunatak_radius, m_nunatak_ice, m_xn, m_yn;
  bool        m_nunatak_flush;
};

/*!
 * A marine ice sheet: a slab of ice of uniform thickness H on a bed that slopes down
 * from the center of the domain, so that the ice is grounded in the middle and afloat
 * beyond the grounding line; it ends at a cliff (the calving front) and the rest of the
 * domain is open water. Periodic in both directions (the ocean wraps around), so it
 * needs the thin-ice regularization (-H_reg) and the water drag (-water_drag).
 *
 * With d the distance from the center, the bed is at
 *
 *   b(d) = b_0 - (b_0 + r H) d / d_g,  r = rho_ice / rho_water,
 *
 * so that the ice is at flotation at d = d_g (sea level 0).
 *
 * Shapes: `strip` (d = |x - x_c|: nothing depends on y) and `disc` (d is the distance
 * from the center: a grounding line and a calving front that are not aligned with the
 * grid).
 *
 * The strip has an exact result. An ice shelf of uniform thickness has a level surface,
 * so without the water drag the membrane stress in it is the force on the calving
 * front, 2 B H |u_x|^(1/n) = rho g (1 - r) H^2 / 2, i.e. the strain rate is
 *
 *   u_x = (rho g (1 - r) H / (4 B))^n
 *
 * everywhere between the grounding line and the front (Weertman's formula for an
 * unconfined ice shelf), whatever the grounded ice does. The deformational velocity is
 * zero there. The discrete solution has this property, too, because Q1 functions
 * contain linear velocity fields and the force on the front is integrated exactly.
 * name() reports the number.
 *
 * Options: -marine_shape (strip, disc), -marine_thickness (m), -marine_grounding_line and
 * -marine_front (d_g and the distance of the front from the center, m; defaults: 5/16
 * and 7/16 of the smaller side of the domain), -marine_bed (b_0, m), -marine_beta (Pa a/m).
 */
class MolhoMarine : public MolhoProblem {
public:
  MolhoMarine(const Config &config, const MolhoContext &physics) : m_config(config) {
    marine = true;

    m_Lx = config.Mx * config.dx;
    m_Ly = config.My * config.dy;
    m_xc = config.x_min + 0.5 * m_Lx;
    m_yc = config.y_min + 0.5 * m_Ly;

    char shape[64] = "strip";
    PetscOptionsGetString(NULL, NULL, "-marine_shape", shape, sizeof(shape), NULL);
    m_shape = shape;
    if (m_shape != "strip" and m_shape != "disc") {
      throw std::runtime_error("invalid -marine_shape " + m_shape + " (expected strip or disc)");
    }

    const double L = (m_shape == "strip") ? m_Lx : std::min(m_Lx, m_Ly);
    PetscReal    H = 300.0, grounding_line = 0.3125 * L, front = 0.4375 * L, bed = 100.0, beta = 1000.0;
    PetscOptionsGetReal(NULL, NULL, "-marine_thickness", &H, NULL);
    PetscOptionsGetReal(NULL, NULL, "-marine_grounding_line", &grounding_line, NULL);
    PetscOptionsGetReal(NULL, NULL, "-marine_front", &front, NULL);
    PetscOptionsGetReal(NULL, NULL, "-marine_bed", &bed, NULL);
    PetscOptionsGetReal(NULL, NULL, "-marine_beta", &beta, NULL);

    if (not(H > 0.0 and grounding_line > 0.0 and front >= grounding_line and front < 0.5 * L)) {
      throw std::runtime_error("marine: need a positive thickness and 0 < grounding line <= front < half of the domain");
    }

    m_H     = H;
    m_dg    = grounding_line;
    m_front = front;
    m_b0    = bed;
    m_r     = config.rho_ice / config.rho_water;
    m_beta  = beta * seconds_per_year; // Pa s / m
    m_tauc  = m_beta * physics.physics.sliding_u_threshold;
  }

  std::string name() const {
    const double n      = m_config.glen_n,
                 stress = m_config.rho_ice * m_config.g * (1.0 - m_r) * m_H / (4.0 * m_config.hardness());
    char         rate[64];
    snprintf(rate, sizeof(rate), "%1.10e", std::pow(stress, n) * seconds_per_year);

    std::ostringstream result;
    result << "marine ice sheet (" << m_shape << "), thickness " << m_H << " m, grounding line at " << m_dg / 1e3
           << " km, calving front at " << m_front / 1e3 << " km from the center; unconfined ice shelf: strain rate "
           << rate << " 1/year";
    return result.str();
  }

  void parameters(double x, double y, MolhoParameters &p) const {
    const double d = distance(x, y);

    p.bed       = m_b0 - (m_b0 + m_r * m_H) * d / m_dg;
    // half a millimeter: a front that is meant to be at a node is at that node
    p.thickness = (d <= m_front + 5e-4) ? m_H : 0.0;
    // replaced by molho_flotation()
    p.surface  = p.bed + p.thickness;
    p.tauc     = m_tauc;
    p.hardness = m_config.hardness();
  }

private:
  //! distance from the center of the nearest periodic image
  double distance(double x, double y) const {
    const double X = std::remainder(x - m_xc, m_Lx), Y = std::remainder(y - m_yc, m_Ly);
    return (m_shape == "strip") ? std::fabs(X) : std::hypot(X, Y);
  }

  Config      m_config;
  std::string m_shape;
  double      m_Lx, m_Ly, m_xc, m_yc, m_H, m_dg, m_front, m_b0, m_r, m_beta, m_tauc;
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
  if (name == "dome") {
    return std::unique_ptr<MolhoProblem>(new MolhoDome(config, physics, ssa));
  }
  if (name == "marine") {
    return std::unique_ptr<MolhoProblem>(new MolhoMarine(config, physics));
  }
  throw std::runtime_error("unknown problem '" + name +
                           "' (expected ismip_hom_{a,b,c,d}, slab, manufactured, dome or marine)");
}
