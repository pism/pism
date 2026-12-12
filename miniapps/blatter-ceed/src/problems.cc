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

/* Problem definitions: ISMIP-HOM experiments A-D, the Blatter verification tests and a
 * synthetic marine ice sheet.
 *
 * PISM sources: pism/stressbalance/blatter/ismip-hom/BlatterISMIPHOM.cc,
 * pism/stressbalance/blatter/verification/BlatterTest*.cc, with the input fields from
 * examples/ismip-hom/abcd/run-ismiphom.py and test/blatter_verification.py.
 */

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "blatter.hh"
#include "manufactured_solutions.hh"
#include "native/element.hh"

using namespace pism;

/*!
 * Return true if the current vertical face is a part of the marine ice margin.
 *
 * A face is a part of the marine ice margin if all its nodes are "boundary" nodes and at
 * least one of them is below sea level.
 */
bool Problem::marine_boundary(int face, const int *node_type, const double *ice_bottom,
                              const double *sea_level) const {
  const auto *nodes = fem::q13d::incident_nodes[face];

  // number of nodes per face
  int N = 4;

  // exclude faces that contain nodes that are not a part of the boundary
  for (int n = 0; n < N; ++n) {
    if (not(node_type[nodes[n]] == NODE_BOUNDARY)) {
      return false;
    }
  }

  // This face is a part of the lateral boundary. Now we need to check if ice_bottom is
  // below sea level at any of its nodes.
  for (int n = 0; n < N; ++n) {
    if (ice_bottom[nodes[n]] < sea_level[nodes[n]]) {
      return true;
    }
  }

  return false;
}

/*!
 * ISMIP-HOM experiments A, B, C, D.
 *
 * The domain is the square [0, L] * [0, L], periodic in both directions. Bed and surface
 * elevations are evaluated analytically at nodes (the surface slopes in the x direction,
 * so it is not periodic), while the basal yield stress is sampled the way PISM's driver
 * script does it (at cell centers of PISM's 2D grid, i.e. half a grid cell away from the
 * nodes).
 */
class ISMIPHOM : public Problem {
public:
  ISMIPHOM(const Config &config, char test) : Problem(config), m_test(test) {
    x_periodic = true;
    y_periodic = true;

    PetscReal L = config.Mx * config.dx, offset_x = 0.5, offset_y = 0.5;
    PetscOptionsGetReal(NULL, NULL, "-L", &L, NULL);
    PetscOptionsGetReal(NULL, NULL, "-tauc_offset_x", &offset_x, NULL);
    PetscOptionsGetReal(NULL, NULL, "-tauc_offset_y", &offset_y, NULL);

    m_L        = L;
    m_offset_x = offset_x * config.dx;
    m_offset_y = offset_y * config.dy;
  }

  std::string name() const {
    return std::string("ISMIP-HOM experiment ") + m_test;
  }

  double surface(double x, double y) const {
    (void)y;
    double alpha = (m_test == 'A' or m_test == 'B' ? 0.5 : 0.1) * (M_PI / 180.0);
    return -x * tan(alpha);
  }

  double bottom(double x, double y) const {
    double omega = 2 * M_PI / m_L;
    switch (m_test) {
    case 'A':
      return surface(x, y) - 1000.0 + 500.0 * sin(omega * x) * sin(omega * y);
    case 'B':
      return surface(x, y) - 1000.0 + 500.0 * sin(omega * x);
    default:
      return surface(x, y) - 1000.0;
    }
  }

  // inputs sampled at cell centers
  double bed(double x, double y) const {
    return bottom(x + m_offset_x, y + m_offset_y);
  }
  double thickness(double x, double y) const {
    return surface(x + m_offset_x, y + m_offset_y) - bottom(x + m_offset_x, y + m_offset_y);
  }
  // ensure that the whole domain is grounded
  double sea_level(double x, double y) const {
    return bed(x, y) - 100.0;
  }
  // tauc is the basal resistance coefficient beta (linear sliding): Pa s / m
  double tauc(double x, double y) const {
    double omega = 2 * M_PI / m_L;
    x += m_offset_x;
    y += m_offset_y;
    switch (m_test) {
    case 'A':
    case 'B':
      return 1e16 * seconds_per_year;
    case 'C':
      return (1000.0 + 1000.0 * sin(omega * x) * sin(omega * y)) * seconds_per_year;
    default:
      return (1000.0 + 1000.0 * sin(omega * x)) * seconds_per_year;
    }
  }

  void adjust_parameters(double x, double y, Parameters &p) const {
    p.node_type = NODE_INTERIOR;
    p.bed       = bottom(x, y);
    p.thickness = surface(x, y) - bottom(x, y);
    p.sea_level = p.bed - 1.0;
  }

private:
  char   m_test;
  double m_L, m_offset_x, m_offset_y;
};

/*!
 * Test XY: constant ice thickness, no variation in the z direction, Dirichlet BC on all
 * lateral boundaries (Tezaur et al, 2015, section 4.1).
 */
class TestXY : public Problem {
public:
  TestXY(const Config &config) : Problem(config) {
    driving_stress = false;
    has_exact      = true;
    m_B            = config.hardness();
  }
  std::string name() const {
    return "verification test XY";
  }
  double bed(double, double) const {
    return 0.0;
  }
  double thickness(double, double) const {
    return 1.0;
  }
  bool marine_boundary(int, const int *, const double *, const double *) const {
    return false;
  }
  bool dirichlet_node(int i, int j, int) const {
    return (i == 0 or i == m_config.Mx - 1 or j == 0 or j == m_config.My - 1);
  }
  Vector2d u_bc(double x, double y, double) const {
    return blatter_xy_exact(x, y);
  }
  Vector2d volume_source(double x, double y, double) const {
    return blatter_xy_source(x, y, m_B);
  }

private:
  double m_B;
};

/*!
 * Test XZ: no variation in the y direction, constant thickness, basal sliding, Dirichlet
 * BC at x = +-Lx (Tezaur et al, 2015, section 4.2).
 */
class TestXZ : public Problem {
public:
  TestXZ(const Config &config) : Problem(config) {
    y_periodic       = true;
    driving_stress   = false;
    has_surface_load = true;
    has_base_load    = true;
    has_exact        = true;

    m_A     = config.softness;
    m_alpha = 4e-8;
    m_s0    = 2000.0;
    m_H0    = 1000.0;
    m_beta  = 1e3 * seconds_per_year; // 1 kPa year / m
    m_rho   = config.rho_ice;
    m_g     = config.g;
  }
  std::string name() const {
    return "verification test XZ";
  }
  double bed(double x, double) const {
    return m_s0 - m_H0 - m_alpha * x * x;
  }
  double thickness(double, double) const {
    return m_H0;
  }
  double tauc(double, double) const {
    return m_beta;
  }
  double sea_level(double x, double y) const {
    return bed(x, y) - 1.0;
  }
  bool marine_boundary(int, const int *, const double *, const double *) const {
    return false;
  }
  bool dirichlet_node(int i, int, int) const {
    return (i == 0 or i == m_config.Mx - 1);
  }
  Vector2d u_bc(double x, double, double z) const {
    return blatter_xz_exact(x, z, m_A, m_rho, m_g, m_s0, m_alpha, m_H0, m_beta);
  }
  Vector2d volume_source(double x, double, double z) const {
    return blatter_xz_source(x, z, m_A, m_rho, m_g, m_s0, m_alpha, m_H0, m_beta);
  }
  Vector2d surface_load(double x, double, double z) const {
    return blatter_xz_source_surface(x, z, m_A, m_rho, m_g, m_s0, m_alpha, m_H0, m_beta);
  }
  Vector2d base_load(double x, double, double z) const {
    return blatter_xz_source_bed(x, z, m_A, m_rho, m_g, m_s0, m_alpha, m_H0, m_beta);
  }

private:
  double m_A, m_alpha, m_s0, m_H0, m_beta, m_rho, m_g;
};

/*!
 * Test XZ-CFBC: constant viscosity (n = 1), no variation in the y direction, Dirichlet BC
 * at x = 0, the calving front (ocean pressure) boundary condition at x = L.
 */
class TestCFBC : public Problem {
public:
  TestCFBC(const Config &config) : Problem(config) {
    y_periodic       = true;
    driving_stress   = false;
    sliding          = false;
    has_surface_load = true;
    has_base_load    = true;
    has_exact        = true;

    m_B     = config.hardness();
    m_g     = config.g;
    m_rho_i = config.rho_ice;
    m_rho_w = config.rho_water;
    m_L     = (config.Mx - 1) * config.dx;
    m_H     = 1e3;

    if (config.glen_n != 1.0) {
      throw std::runtime_error("the CFBC test requires -glen_n 1");
    }
  }
  std::string name() const {
    return "verification test XZ-CFBC";
  }
  double bed(double, double) const {
    return -m_H;
  }
  double thickness(double, double) const {
    return m_H;
  }
  void adjust_parameters(double x, double y, Parameters &p) const {
    p.bed        = bed(x, y);
    p.floatation = 0.0;
  }
  bool dirichlet_node(int i, int, int) const {
    return i == 0;
  }
  Vector2d u_bc(double x, double, double z) const {
    return blatter_xz_cfbc_exact(x, z, m_B, m_L, m_rho_i, m_rho_w, m_g);
  }
  Vector2d volume_source(double x, double, double z) const {
    return blatter_xz_cfbc_source(x, z, m_L, m_rho_i, m_rho_w, m_g);
  }
  Vector2d surface_load(double x, double, double) const {
    return blatter_xz_cfbc_surface(x, m_L, m_rho_i, m_rho_w, m_g);
  }
  Vector2d base_load(double x, double, double) const {
    return blatter_xz_cfbc_base(x, m_L, m_rho_i, m_rho_w, m_g);
  }

private:
  double m_B, m_g, m_rho_i, m_rho_w, m_L, m_H;
};

/*!
 * Test XZ-Halfar: the Halfar dome as a manufactured solution, no variation in the y
 * direction, no sliding, Dirichlet BC at both ends of the domain in the x direction.
 */
class TestHalfar : public Problem {
public:
  TestHalfar(const Config &config) : Problem(config) {
    y_periodic       = true;
    driving_stress   = false;
    sliding          = false;
    ocean_pressure   = false;
    has_surface_load = true;
    has_base_load    = true;
    has_lateral_load = true;
    has_exact        = true;

    m_B   = config.hardness();
    m_R0  = 750e3;
    m_H0  = 3600.0;
    m_rho = config.rho_ice;
    m_g   = config.g;
  }
  std::string name() const {
    return "verification test XZ-Halfar";
  }
  double bed(double, double) const {
    return 0.0;
  }
  double thickness(double x, double) const {
    if (fabs(x) >= m_R0) {
      return 0.0;
    }
    return m_H0 * pow(1.0 - pow(fabs(x) / m_R0, 4.0 / 3.0), 3.0 / 7.0);
  }
  bool dirichlet_node(int i, int, int) const {
    return i == 0 or i == m_config.Mx - 1;
  }
  Vector2d u_bc(double x, double, double z) const {
    return blatter_xz_halfar_exact(x, z, m_H0, m_R0, m_rho, m_g, m_B);
  }
  Vector2d volume_source(double x, double, double z) const {
    return blatter_xz_halfar_source(x, z, m_H0, m_R0, m_rho, m_g, m_B);
  }
  Vector2d surface_load(double x, double, double) const {
    return blatter_xz_halfar_source_surface(x, m_H0, m_R0, m_rho, m_g, m_B);
  }
  Vector2d base_load(double x, double, double) const {
    return blatter_xz_halfar_source_base(x, m_H0, m_R0, m_rho, m_g, m_B);
  }
  Vector2d lateral_load(double x, double, double z, double nx, double ny) const {
    double F = 0.0;
    if (x > 0.0) {
      F = blatter_xz_halfar_source_lateral(x, z, m_H0, m_R0, m_rho, m_g, m_B).u;
    }
    return { F * nx, F * ny };
  }

private:
  double m_B, m_R0, m_H0, m_rho, m_g;
};

/*!
 * Test XZ van der Veen: the van der Veen ice shelf profile as a manufactured solution
 * ("sliding" with a prescribed basal resistance, stress BC at the lateral boundary).
 */
class TestvanderVeen : public Problem {
public:
  TestvanderVeen(const Config &config) : Problem(config) {
    y_periodic       = true;
    ocean_pressure   = false;
    has_surface_load = true;
    has_lateral_load = true;
    has_exact        = true;

    m_B       = config.hardness();
    m_H0      = 600.0;
    m_V0      = 300.0 / seconds_per_year;
    m_rho_ice = config.rho_ice;
    m_alpha   = 1.0 - m_rho_ice / config.rho_water;
    m_g       = config.g;
    m_Q0      = m_H0 * m_V0;
  }
  std::string name() const {
    return "verification test XZ van der Veen";
  }
  double thickness(double x, double) const {
    return blatter_xz_vanderveen_thickness(x, m_alpha, m_H0, m_Q0, m_rho_ice, m_g, m_B);
  }
  double bed(double x, double y) const {
    return (m_alpha - 1.0) * thickness(x, y);
  }
  double tauc(double x, double) const {
    return blatter_xz_vanderveen_beta(x, m_alpha, m_H0, m_Q0, m_rho_ice, m_g, m_B);
  }
  double sea_level(double, double) const {
    return -100.0;
  }
  bool dirichlet_node(int i, int, int) const {
    return i == 0;
  }
  bool marine_boundary(int face, const int *node_type, const double *, const double *) const {
    const auto *nodes = fem::q13d::incident_nodes[face];
    for (int n = 0; n < 4; ++n) {
      if (not(node_type[nodes[n]] == NODE_BOUNDARY)) {
        return false;
      }
    }
    return true;
  }
  Vector2d u_bc(double x, double, double) const {
    return blatter_xz_vanderveen_exact(x, m_alpha, m_H0, m_Q0, m_rho_ice, m_g, m_B);
  }
  Vector2d surface_load(double x, double, double) const {
    return blatter_xz_vanderveen_source_surface(x, m_alpha, m_H0, m_Q0, m_rho_ice, m_g, m_B);
  }
  // Note: the direction of the normal is hard-wired in the manufactured solution.
  Vector2d lateral_load(double x, double, double, double, double) const {
    return -1.0 * blatter_xz_vanderveen_source_lateral(x, m_alpha, m_H0, m_Q0, m_rho_ice, m_g, m_B);
  }

private:
  double m_B, m_H0, m_V0, m_Q0, m_rho_ice, m_alpha, m_g;
};

/*!
 * A synthetic marine ice sheet (not one of PISM's tests; no exact solution): an ice margin
 * on land, grounded ice, an ice shelf and open water, with a grounding line and a calving
 * front that are not aligned with the grid. Periodic in the y direction; no Dirichlet
 * nodes, so PISM's Blatter solver can run it as is (see scripts/make_reference.py).
 *
 * This is the only problem here that has what real geometries have: elements containing
 * the grounding line (basal sliding) and partially submerged faces at the calving front
 * (ocean pressure), i.e. the two places where PISM uses its 100-point quadrature.
 *
 * Lengths are relative to the size of the domain, measured from (x_min, y_min). With
 * the default 40 km: the ice margin is 4 km, the grounding line 23 to 25 km and the
 * calving front 27 to 33 km from x_min.
 */
class Marine : public Problem {
public:
  Marine(const Config &config) : Problem(config) {
    y_periodic = true;

    m_Lx = (config.Mx - 1) * config.dx;
    m_Ly = config.My * config.dy;

    PetscReal tauc = 1e5;
    PetscOptionsGetReal(NULL, NULL, "-tauc", &tauc, NULL);
    m_tauc = tauc;
  }
  std::string name() const {
    return "synthetic marine ice sheet";
  }
  double bed(double x, double y) const {
    double xi = (x - m_config.x_min) / m_Lx, eta = (y - m_config.y_min) / m_Ly;
    return 300.0 - 1000.0 * xi + 50.0 * cos(2.0 * M_PI * eta);
  }
  double thickness(double x, double y) const {
    double xi = (x - m_config.x_min) / m_Lx, eta = (y - m_config.y_min) / m_Ly;

    double front = 0.75 + 0.075 * sin(2.0 * M_PI * eta);
    if (xi < 0.1 or xi > front) {
      return 0.0;
    }
    if (xi < 0.3) {
      return 900.0 * (xi - 0.1) / 0.2;
    }
    return std::max(300.0, 900.0 - 2000.0 * (xi - 0.3));
  }
  double tauc(double, double) const {
    return m_tauc;
  }

private:
  double m_Lx, m_Ly, m_tauc;
};

std::unique_ptr<Problem> create_problem(const std::string &name, const Config &config) {
  if (name == "ismip_hom_a") {
    return std::unique_ptr<Problem>(new ISMIPHOM(config, 'A'));
  }
  if (name == "ismip_hom_b") {
    return std::unique_ptr<Problem>(new ISMIPHOM(config, 'B'));
  }
  if (name == "ismip_hom_c") {
    return std::unique_ptr<Problem>(new ISMIPHOM(config, 'C'));
  }
  if (name == "ismip_hom_d") {
    return std::unique_ptr<Problem>(new ISMIPHOM(config, 'D'));
  }
  if (name == "xy") {
    return std::unique_ptr<Problem>(new TestXY(config));
  }
  if (name == "xz") {
    return std::unique_ptr<Problem>(new TestXZ(config));
  }
  if (name == "cfbc") {
    return std::unique_ptr<Problem>(new TestCFBC(config));
  }
  if (name == "halfar") {
    return std::unique_ptr<Problem>(new TestHalfar(config));
  }
  if (name == "vanderveen") {
    return std::unique_ptr<Problem>(new TestvanderVeen(config));
  }
  if (name == "marine") {
    return std::unique_ptr<Problem>(new Marine(config));
  }
  throw std::runtime_error("unknown problem: " + name);
}
