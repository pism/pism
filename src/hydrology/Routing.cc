// Copyright (C) 2012-2023, 2025, 2026 PISM Authors
//
// This file is part of PISM.
//
// PISM is free software; you can redistribute it and/or modify it under the
// terms of the GNU General Public License as published by the Free Software
// Foundation; either version 3 of the License, or (at your option) any later
// version.
//
// PISM is distributed in the hope that it will be useful, but WITHOUT ANY
// WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
// FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details.
//
// You should have received a copy of the GNU General Public License
// along with PISM; if not, write to the Free Software
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

#include <cassert>
#include <cmath>
#include <limits>

#include "Hydrology.hh"
#include "pism/hydrology/Routing.hh"
#include "pism/util/array/CellType.hh"

#include "pism/util/error_handling.hh"

#include "pism/util/pism_utilities.hh"
#include "pism/geometry/Geometry.hh"
#include "pism/util/Profiling.hh"
#include "pism/util/Context.hh"
#include "pism/util/Logger.hh"
#include "pism/util/io/IO_Flags.hh"
#include "pism/util/petscwrappers/DM.hh"
#include "pism/util/petscwrappers/Vec.hh"

namespace pism {
namespace hydrology {

namespace diagnostics {

//! \brief Reports the pressure of the transportable water in the subglacial layer.
class BasalWaterPressure : public Diag<Routing>
{
public:
  BasalWaterPressure(const Routing *m)
    : Diag<Routing>(m) {
    m_vars = { { m_sys, "bwp", *m_grid } };
    m_vars[0].long_name("pressure of transportable water in subglacial layer").units("Pa");
  }

protected:
  virtual std::shared_ptr<array::Array> compute_impl(const Geometry &/*geometry*/) const {
    auto result = allocate<array::Scalar>("bwp");

    result->copy_from(model->subglacial_water_pressure());

    return result;
  }
};


//! \brief Reports the pressure of the transportable water in the subglacial layer as a
//! fraction of the overburden pressure.
class RelativeBasalWaterPressure : public Diag<Routing>
{
public:
  RelativeBasalWaterPressure(const Routing *m)
    : Diag<Routing>(m) {
    m_vars = { { m_sys, "bwprel", *m_grid } };
    m_vars[0]
        .long_name(
            "pressure of transportable water in subglacial layer as fraction of the overburden pressure")
        .units("1");
    m_vars[0]["_FillValue"] = { fill_value() };
  }

protected:
  virtual std::shared_ptr<array::Array> compute_impl(const Geometry &/*geometry*/) const {
    double fill = fill_value();

    auto result = allocate<array::Scalar>("bwprel");

    const array::Scalar
      &P  = model->subglacial_water_pressure(),
      &Po = model->overburden_pressure();

    array::AccessScope list{result.get(), &Po, &P};
    for (auto p : m_grid->points()) {
      const int i = p.i(), j = p.j();

      if (Po(i,j) > 0.0) {
        (*result)(i,j) = P(i, j) / Po(i,j);
      } else {
        (*result)(i,j) = fill;
      }
    }

    return result;
  }
};


//! \brief Reports the effective pressure of the transportable water in the subglacial
//! layer, that is, the overburden pressure minus the pressure.
class EffectiveBasalWaterPressure : public Diag<Routing>
{
public:
  EffectiveBasalWaterPressure(const Routing *m)
    : Diag<Routing>(m) {
    m_vars = { { m_sys, "effbwp", *m_grid } };
    m_vars[0]
        .long_name("effective pressure of transportable water in subglacial layer"
                   " (overburden pressure minus water pressure)")
        .units("Pa");
  }

protected:
  virtual std::shared_ptr<array::Array> compute_impl(const Geometry &/*geometry*/) const {

    auto result = allocate<array::Scalar>("effbwp");

    const array::Scalar
      &P  = model->subglacial_water_pressure(),
      &Po = model->overburden_pressure();

    array::AccessScope list{&Po, &P, result.get()};

    for (auto p : m_grid->points()) {
      const int i = p.i(), j = p.j();

      (*result)(i, j) = Po(i, j) - P(i, j);
    }

    return result;
  }
};


//! @brief Diagnostically reports the staggered-grid components of the velocity of the
//! water in the subglacial layer.
class BasalWaterVelocity : public Diag<Routing>
{
public:
  BasalWaterVelocity(const Routing *m)
    : Diag<Routing>(m) {
    m_vars = { { m_sys, "bwatvel[0]", *m_grid }, { m_sys, "bwatvel[1]", *m_grid } };
    m_vars[0].long_name("velocity of water in subglacial layer, i-offset").units("m s^-1");
    m_vars[1].long_name("velocity of water in subglacial layer, j-offset").units("m s^-1");
  }
protected:
  virtual std::shared_ptr<array::Array> compute_impl(const Geometry &/*geometry*/) const {
    auto result = allocate<array::Staggered>("bwatvel");

    result->copy_from(model->velocity_staggered());

    return result;
  }
};

} // end of namespace diagnostics

Routing::Routing(std::shared_ptr<const Grid> grid)
  : Hydrology(grid),
    m_Qstag(grid, "advection_flux"),
    m_Qstag_average(grid, "cumulative_advection_flux"),
    m_Vstag(grid, "water_velocity"),
    m_Wstag(grid, "W_staggered"),
    m_Kstag(grid, "K_staggered"),
    m_conductivity_factor(grid, "hydrology_conductivity_factor"),
    m_R_gradient(grid, "hydrology_R_gradient"),
    m_Wnew(grid, "W_new"),
    m_Wtillnew(grid, "Wtill_new"),
    m_R(grid, "potential_workspace"), /* box stencil used */
    m_dx(grid->dx()),
    m_dy(grid->dy()),
    m_bottom_surface(grid, "ice_bottom_surface_elevation"),
    m_rhs(grid, "hydrology_implicit_rhs") {

  m_rg = (m_config->get_number("constants.fresh_water.density") *
          m_config->get_number("constants.standard_gravity"));

  m_Qstag.metadata(0)
      .long_name("cell face-centered (staggered) components of advective subglacial water flux")
      .units("m^2 s^-1");

  m_Qstag_average.metadata(0)
      .long_name("average (over time) advection flux on the staggered grid")
      .units("m^2 s^-1");

  m_Vstag.metadata(0)
      .long_name(
          "cell face-centered (staggered) components of water velocity in subglacial water layer")
      .units("m s^-1");

  // auxiliary variables which NEED ghosts
  m_Wstag.metadata(0)
      .long_name("cell face-centered (staggered) values of water layer thickness")
      .units("m");
  m_Wstag.metadata()["valid_min"] = { 0.0 };

  m_Kstag.metadata(0)
      .long_name("cell face-centered (staggered) values of nonlinear conductivity");
  m_Kstag.metadata()["valid_min"] = { 0.0 };

  m_conductivity_factor.metadata(0)
      .long_name("potential-gradient factor |grad R|^(beta-2) of the subglacial water conductivity");

  m_R_gradient.metadata(0)
      .long_name("face-normal gradient of the simplified hydraulic potential R = P + rho_w g b");

  m_R.metadata(0)
      .long_name("work space for modeled subglacial water hydraulic potential")
      .units("Pa");

  // temporaries during update; do not need ghosts
  m_Wnew.metadata(0)
      .long_name("new thickness of transportable subglacial water layer during update")
      .units("m");
  m_Wnew.metadata()["valid_min"] = { 0.0 };

  m_Wtillnew.metadata(0)
      .long_name("new thickness of till (subglacial) water layer during update")
      .units("m");
  m_Wtillnew.metadata()["valid_min"] = { 0.0 };

  {
    double alpha = m_config->get_number("hydrology.thickness_power_in_flux");
    if (alpha < 1.0) {
      throw RuntimeError::formatted(PISM_ERROR_LOCATION,
                                    "alpha = %f < 1 which is not allowed", alpha);
    }

    if (m_config->get_number("hydrology.tillwat_max") < 0.0) {
      throw RuntimeError(PISM_ERROR_LOCATION,
                         "hydrology::Routing: hydrology.tillwat_max is negative.\n"
                         "This is not allowed.");
    }
  }
}

void Routing::initialization_message() const {
  m_log->message(2,
                 "* Initializing the routing subglacial hydrology model ...\n");

  if (m_config->get_flag("hydrology.routing.include_floating_ice")) {
    m_log->message(2, "  ... routing subglacial water under grounded and floating ice.\n");
  } else {
    m_log->message(2, "  ... routing subglacial water under grounded ice only.\n");
  }
}

void Routing::restart_impl(const File &input_file, int record) {
  Hydrology::restart_impl(input_file, record);

  m_W.read(input_file, record);

  regrid("Hydrology", m_W);
}

void Routing::bootstrap_impl(const File &input_file,
                             const array::Scalar &ice_thickness) {
  Hydrology::bootstrap_impl(input_file, ice_thickness);

  double bwat_default = m_config->get_number("bootstrapping.defaults.bwat");
  m_W.regrid(input_file, io::Default(bwat_default));

  regrid("Hydrology", m_W);
}

void Routing::init_impl(const array::Scalar &W_till,
                              const array::Scalar &W,
                              const array::Scalar &P) {
  Hydrology::init_impl(W_till, W, P);

  m_W.copy_from(W);
}

std::set<VariableMetadata> Routing::state_impl() const {
  return pism::combine(Hydrology::state_impl(), array::metadata({ &m_W }));
}

void Routing::write_state_impl(const OutputFile &output) const {
  Hydrology::write_state_impl(output);
  m_W.write(output);
}

//! Returns the (trivial) overburden pressure as the pressure of the transportable water,
//! because this is the model.
const array::Scalar& Routing::subglacial_water_pressure() const {
  return m_Pover;
}

const array::Staggered& Routing::velocity_staggered() const {
  return m_Vstag;
}


//! Average the regular grid water thickness to values at the center of cell edges.
/*! Uses mask values to avoid averaging using water thickness values from
  either ice-free or floating areas. */
void Routing::water_thickness_staggered(const array::Scalar &W,
                                        const array::CellType1 &mask,
                                        array::Staggered &result) {

  bool include_floating = m_config->get_flag("hydrology.routing.include_floating_ice");

  array::AccessScope list{ &mask, &W, &result };

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    if (include_floating) {
      // east
      if (mask.icy(i, j)) {
        result(i, j, 0) = mask.icy(i + 1, j) ? 0.5 * (W(i, j) + W(i + 1, j)) : W(i, j);
      } else {
        result(i, j, 0) = mask.icy(i + 1, j) ? W(i + 1, j) : 0.0;
      }
      // north
      if (mask.icy(i, j)) {
        result(i, j, 1) = mask.icy(i, j + 1) ? 0.5 * (W(i, j) + W(i, j + 1)) : W(i, j);
      } else {
        result(i, j, 1) = mask.icy(i, j + 1) ? W(i, j + 1) : 0.0;
      }
    } else {
      // east
      if (mask.grounded_ice(i, j)) {
        result(i, j, 0) = mask.grounded_ice(i + 1, j) ? 0.5 * (W(i, j) + W(i + 1, j)) : W(i, j);
      } else {
        result(i, j, 0) = mask.grounded_ice(i + 1, j) ? W(i + 1, j) : 0.0;
      }
      // north
      if (mask.grounded_ice(i, j)) {
        result(i, j, 1) = mask.grounded_ice(i, j + 1) ? 0.5 * (W(i, j) + W(i, j + 1)) : W(i, j);
      } else {
        result(i, j, 1) = mask.grounded_ice(i, j + 1) ? W(i, j + 1) : 0.0;
      }
    }
  }

  result.update_ghosts();
}


//! Compute the parts of the conductivity and velocity that depend only on the hydraulic
//! potential R = P + rho_w g b.
/*!
  Fills two edge-centered (staggered) fields:

  - `conductivity_factor` = \f$|\nabla R|^{\beta-2}\f$ (regularized), the potential-dependent
    part of the nonlinear conductivity \f$K = k W^{\alpha-1} |\nabla R|^{\beta-2}\f$;
  - `R_gradient` = the face-normal components of \f$\nabla R\f$, used in
    \f$\mathbf{V} = -K \nabla R\f$.

  \f$|\nabla R|^2\f$ is computed on the staggered grid using a Mahaffy-like scheme, which
  requires `m_R` to be defined on a box stencil of width 1.

  In hydrology::Routing the pressure P is the (fixed) overburden pressure, so R and both of
  these fields are constant during the internal time-stepping loop and can be computed once
  (before the loop). In hydrology::Distributed P evolves, so they are recomputed every step.
*/
void Routing::compute_R_gradient(const array::Scalar &pressure,
                                 const array::Scalar &bed_elevation,
                                 array::Staggered &conductivity_factor,
                                 array::Staggered &R_gradient) const {
  const double
    beta    = m_config->get_number("hydrology.gradient_power_in_flux"),
    betapow = (beta - 2.0) / 2.0;

  // R  <-- P + rhow g b
  pressure.add(m_rg, bed_elevation, m_R);  // yes, it updates ghosts

  array::AccessScope list{ &m_R, &conductivity_factor, &R_gradient };

  // We regularize the negative power |grad R|^{beta-2} by adding eps because a large head
  // gradient might be 10^7 Pa per 10^4 m or 10^3 Pa/m.
  const double eps = beta < 2.0 ? 1.0 : 0.0;

  // Avoid calling pow() in the default case (beta = 3/2): x^{-1/4} = 1 / sqrt(sqrt(x)). This
  // matters in hydrology::Distributed, which calls this method every sub-step.
  const bool default_beta = (beta == 1.5);
  auto factor = [=](double grad_squared) {
    double x = grad_squared + eps * eps;
    return default_beta ? 1.0 / sqrt(sqrt(x)) : pow(x, betapow);
  };

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    // Face-normal components of grad R (used by compute_velocity()).
    R_gradient(i, j, 0) = (m_R(i + 1, j) - m_R(i, j)) / m_dx;  // east
    R_gradient(i, j, 1) = (m_R(i, j + 1) - m_R(i, j)) / m_dy;  // north

    if (beta != 2.0) {
      // |grad R|^2 (Mahaffy-like scheme), then raised to (beta - 2) / 2.
      double dRdx, dRdy;

      dRdx = (m_R(i + 1, j) - m_R(i, j)) / m_dx;
      dRdy = (m_R(i + 1, j + 1) + m_R(i, j + 1) - m_R(i + 1, j - 1) - m_R(i, j - 1)) / (4.0 * m_dy);
      conductivity_factor(i, j, 0) = factor(dRdx * dRdx + dRdy * dRdy);

      dRdx = (m_R(i + 1, j + 1) + m_R(i + 1, j) - m_R(i - 1, j + 1) - m_R(i - 1, j)) / (4.0 * m_dx);
      dRdy = (m_R(i, j + 1) - m_R(i, j)) / m_dy;
      conductivity_factor(i, j, 1) = factor(dRdx * dRdx + dRdy * dRdy);
    } else {
      // beta == 2: |grad R|^{beta-2} = 1
      conductivity_factor(i, j, 0) = 1.0;
      conductivity_factor(i, j, 1) = 1.0;
    }
  }
}

//! Compute the nonlinear conductivity at the center of cell edges.
/*!
  Computes \f$K = k W^{\alpha-1} |\nabla R|^{\beta-2}\f$ on the staggered grid, where the
  potential-dependent factor \f$|\nabla R|^{\beta-2}\f$ is precomputed by
  compute_R_gradient() and passed in as `conductivity_factor`.

  Also returns the maximum over all staggered points of \f$K W\f$.
*/
void Routing::compute_conductivity(const array::Staggered &W,
                                   const array::Staggered &conductivity_factor,
                                   array::Staggered &result,
                                   double &KW_max) const {
  const double
    k     = m_config->get_number("hydrology.hydraulic_conductivity"),
    alpha = m_config->get_number("hydrology.thickness_power_in_flux");

  // Computes W^{alpha-1}, avoiding expensive pow() calls for common values of alpha: this is
  // evaluated at every staggered grid point during every sub-step. Note that x^{1/4} =
  // sqrt(sqrt(x)).
  const bool
    default_alpha = (alpha == 1.25),
    linear        = (alpha == 1.0);
  auto W_power = [=](double w) {
    return default_alpha ? sqrt(sqrt(w)) : (linear ? 1.0 : pow(w, alpha - 1.0));
  };

  array::AccessScope list({ &result, &W, &conductivity_factor });

  // use local variables to avoid accessing memory more than necessary
  double KW_max_local = 0.0;

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    for (int o = 0; o < 2; ++o) {
      const double
        w = W(i, j, o),
        K = k * W_power(w) * conductivity_factor(i, j, o);

      result(i, j, o) = K;

      KW_max_local = std::max(KW_max_local, K * w);
    }
  }

  KW_max = GlobalMax(m_grid->com, KW_max_local);

  result.update_ghosts();
}


//! Compute the wall melt rate which comes from (turbulent) dissipation of flow energy.
/*!
  This code fills `result` with
  \f[ \frac{m_{wall}}{\rho_w} = - \frac{1}{L \rho_w} \mathbf{q} \cdot \nabla \psi = \left(\frac{k}{L \rho_w}\right) W^\alpha |\nabla R|^\beta \f]
  where \f$R = P+\rho_w g b\f$.

  Note that conductivity_staggered() computes the related quantity
  \f$K = k W^{\alpha-1} |\nabla R|^{\beta-2}\f$ on the staggered grid, but
  contriving to reuse that code would be inefficient because of the
  staggered-versus-regular change.

  At the current state of the code, this is a diagnostic calculation only.
*/
void wall_melt(const Routing &model,
               const array::Scalar &bed_elevation,
               array::Scalar &result) {

  auto grid = result.grid();

  auto config = grid->ctx()->config();

  const double
    k     = config->get_number("hydrology.hydraulic_conductivity"),
    L     = config->get_number("constants.fresh_water.latent_heat_of_fusion"),
    alpha = config->get_number("hydrology.thickness_power_in_flux"),
    beta  = config->get_number("hydrology.gradient_power_in_flux"),
    g     = config->get_number("constants.standard_gravity"),
    rhow  = config->get_number("constants.fresh_water.density"),
    rg    = rhow * g,
    CC    = k / (L * rhow);

  // FIXME:  could be scaled with overall factor hydrology_coefficient_wall_melt ?
  if (alpha < 1.0) {
    throw RuntimeError::formatted(PISM_ERROR_LOCATION,
                                  "alpha = %f < 1 which is not allowed", alpha);
  }

  array::Scalar1 R(grid, "R");

  // R  <-- P + rhow g b
  model.subglacial_water_pressure().add(rg, bed_elevation, R);
  // yes, it updates ghosts

  array::Scalar1 W(grid, "W");
  W.copy_from(model.subglacial_water_thickness());

  array::AccessScope list{&R, &W, &result};

  double dx = grid->dx();
  double dy = grid->dy();

  for (auto p : grid->points()) {
    const int i = p.i(), j = p.j();
    double dRdx, dRdy;

    if (W(i, j) > 0.0) {
      dRdx = 0.0;
      if (W(i + 1, j) > 0.0) {
        dRdx = (R(i + 1, j) - R(i, j)) / (2.0 * dx);
      }
      if (W(i - 1, j) > 0.0) {
        dRdx += (R(i, j) - R(i - 1, j)) / (2.0 * dx);
      }
      dRdy = 0.0;
      if (W(i, j + 1) > 0.0) {
        dRdy = (R(i, j + 1) - R(i, j)) / (2.0 * dy);
      }
      if (W(i, j - 1) > 0.0) {
        dRdy += (R(i, j) - R(i, j - 1)) / (2.0 * dy);
      }
      result(i, j) = CC * pow(W(i, j), alpha) * pow(dRdx * dRdx + dRdy * dRdy, beta/2.0);
    } else {
      result(i, j) = 0.0;
    }
  }
}

//! Compute the hydraulic potential.
/*!
  Computes \f$\psi = P + \rho_w g (b + W)\f$.
*/
void hydraulic_potential(const array::Scalar &W,
                         const array::Scalar &P,
                         const array::Scalar &sea_level,
                         const array::Scalar &bed,
                         const array::Scalar &ice_thickness,
                         array::Scalar &result) {

  auto grid = result.grid();

  auto config = grid->ctx()->config();

  double
    ice_density       = config->get_number("constants.ice.density"),
    sea_water_density = config->get_number("constants.sea_water.density"),
    C                 = ice_density / sea_water_density,
    rg                = (config->get_number("constants.fresh_water.density") *
                         config->get_number("constants.standard_gravity"));

  array::AccessScope list{&P, &W, &sea_level, &ice_thickness, &bed, &result};

  for (auto p : grid->points()) {
    const int i = p.i(), j = p.j();

    double b = std::max(bed(i, j), sea_level(i, j) - C * ice_thickness(i, j));

    result(i, j) = P(i, j) + rg * (b + W(i, j));
  }
}


//! Get the advection velocity V at the center of cell edges.
/*!
  Computes the advection velocity @f$\mathbf{V}@f$ on the staggered
  (edge-centered) grid.  If V = (u, v) in components then we have
  <code> result(i, j, 0) = u(i+1/2, j) </code> and
  <code> result(i, j, 1) = v(i, j+1/2) </code>

  The advection velocity is given by the formula

  @f[ \mathbf{V} = - K \left(\nabla P + \rho_w g \nabla b\right) @f]

  where @f$\mathbf{V}@f$ is the water velocity, @f$P@f$ is the water
  pressure, and @f$b@f$ is the bedrock elevation.

  If the corresponding staggered grid value of the water thickness is zero then that
  component of V is set to zero. This does not change the flux value (which would be zero
  anyway) but it does provide the correct max velocity in the CFL calculation. We assume
  bed has valid ghosts.
*/
void Routing::compute_velocity(const array::Staggered &W,
                               const array::Staggered &R_gradient,
                               const array::Staggered &K,
                               const array::Scalar1 *no_model_mask,
                               array::Staggered &result) const {
  // V = -K grad R, where grad R = grad(P + rho_w g b) is precomputed (compute_R_gradient()).
  array::AccessScope list{&R_gradient, &W, &K, &result};

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    // If the staggered water thickness is zero we set that component of V to zero. This
    // does not change the (zero) flux but gives the correct max velocity for the CFL limit.
    result(i, j, 0) = (W(i, j, 0) > 0.0) ? -K(i, j, 0) * R_gradient(i, j, 0) : 0.0;
    result(i, j, 1) = (W(i, j, 1) > 0.0) ? -K(i, j, 1) * R_gradient(i, j, 1) : 0.0;
  }

  if (no_model_mask) {
    list.add(*no_model_mask);

    for (auto p : m_grid->points()) {
      const int i = p.i(), j = p.j();

      auto M = no_model_mask->star(i, j);

      if (M.c or M.e) {
        result(i, j, 0) = 0.0;
      }

      if (M.c or M.n) {
        result(i, j, 1) = 0.0;
      }
    }
  }
}


//! Compute Q = V W at edge-centers (staggered grid) by first-order upwinding.
/*!
  The field W must have valid ghost values, but V does not need them.

  FIXME:  This could be re-implemented using the Koren (1993) flux-limiter.
*/
void Routing::advective_fluxes(const array::Staggered &V,
                               const array::Scalar &W,
                               array::Staggered &result) const {
  array::AccessScope list{&W, &V, &result};

  assert(W.stencil_width() >= 1);

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    result(i, j, 0) = V(i, j, 0) * (V(i, j, 0) >= 0.0 ? W(i, j) :  W(i + 1, j));
    result(i, j, 1) = V(i, j, 1) * (V(i, j, 1) >= 0.0 ? W(i, j) :  W(i, j + 1));
  }

  result.update_ghosts();
}

/*!
 * See equation (51) in Bueler and van Pelt.
 */
double Routing::max_timestep_W_diff(double KW_max) const {
  if (KW_max > 0.0) {
    double D_max  = m_rg * KW_max;
    double result = 1.0 / (m_dx * m_dx) + 1.0 / (m_dy * m_dy);
    return 0.25 / (D_max * result);
  }
  return std::numeric_limits<double>::infinity();
}

/*!
 * See equation (50) in Bueler and van Pelt.
 */
double Routing::max_timestep_W_cfl() const {
  // V could be zero if P is constant and bed is flat
  auto tmp = absmax(m_Vstag);

  // add a safety margin
  double alpha = 0.95;
  double eps = 1e-6;

  return alpha * 0.5 / (tmp[0]/m_dx + tmp[1]/m_dy + eps);
}


//! The computation of Wtillnew, called by update().
/*!
  Does a step of the trivial integration
  \f[ \frac{\partial W_{till}}{\partial t} = \frac{m}{\rho_w} - C\f]

  where \f$C=\f$`hydrology_tillwat_decay_rate`.  Enforces bounds
  \f$0 \le W_{till} \le W_{till}^{max}\f$ where the upper bound is
  `hydrology_tillwat_max`.  Here \f$m/\rho_w\f$ is `total_input`.

  Compare hydrology::NullTransport::update_impl().

  The current code is not quite "code duplication" because the code here:

  1. computes `Wtill_new` instead of updating `Wtill` in place;
  2. uses time steps determined by the rest of the hydrology::Routing model;
  3. does not check mask because the enforce_bounds() call addresses that.

  Otherwise this is the same physical model with the same configurable parameters.
*/
void Routing::update_Wtill(double dt,
                           const array::Scalar &Wtill,
                           const array::Scalar &surface_input_rate,
                           const array::Scalar &basal_melt_rate,
                           array::Scalar &Wtill_new) {
  const double
    tillwat_max = m_config->get_number("hydrology.tillwat_max"),
    C           = m_config->get_number("hydrology.tillwat_decay_rate", "m / second");

  array::AccessScope list{&Wtill, &Wtill_new, &basal_melt_rate};

  bool add_surface_input = m_config->get_flag("hydrology.add_water_input_to_till_storage");
  if (add_surface_input) {
    list.add(surface_input_rate);
  }

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    double input_rate = basal_melt_rate(i, j);
    if (add_surface_input) {
      input_rate += surface_input_rate(i, j);
    }

    Wtill_new(i, j) = clip(Wtill(i, j) + dt * (input_rate - C),
                           0.0, tillwat_max);
  }
}

void Routing::W_change_due_to_flow(double dt,
                                   const array::Scalar1    &W,
                                   const array::Staggered1 &Wstag,
                                   const array::Staggered1 &K,
                                   const array::Staggered1 &Q,
                                   array::Scalar &result) {
  const double
    wux = 1.0 / (m_dx * m_dx),
    wuy = 1.0 / (m_dy * m_dy);

  array::AccessScope list{&W, &Wstag, &K, &Q, &result};

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    auto q = Q.star(i, j);
    const double divQ = (q.e - q.w) / m_dx + (q.n - q.s) / m_dy;

    auto k  = K.star(i, j);
    auto ws = Wstag.star(i, j);

    const double
      De = m_rg * k.e * ws.e,
      Dw = m_rg * k.w * ws.w,
      Dn = m_rg * k.n * ws.n,
      Ds = m_rg * k.s * ws.s;

    auto w = W.star(i, j);
    const double diffW = (wux * (De * (w.e - w.c) - Dw * (w.c - w.w)) +
                          wuy * (Dn * (w.n - w.c) - Ds * (w.c - w.s)));

    result(i, j) = dt * (- divQ + diffW);
  }
}


//! The computation of Wnew, called by update().
void Routing::update_W(double dt,
                       const array::Scalar     &surface_input_rate,
                       const array::Scalar     &basal_melt_rate,
                       const array::Scalar1    &W,
                       const array::Staggered1 &Wstag,
                       const array::Scalar     &Wtill,
                       const array::Scalar     &Wtill_new,
                       const array::Staggered1 &K,
                       const array::Staggered1 &Q,
                       array::Scalar &W_new) {

  W_change_due_to_flow(dt, W, Wstag, K, Q, m_flow_change_incremental);

  array::AccessScope list{&W, &Wtill, &Wtill_new, &surface_input_rate,
                               &basal_melt_rate, &m_flow_change_incremental, &W_new};

  for (auto p : m_grid->points()) {
    const int i = p.i(), j = p.j();

    double input_rate = surface_input_rate(i, j) + basal_melt_rate(i, j);

    double Wtill_change = Wtill_new(i, j) - Wtill(i, j);
    W_new(i, j) = (W(i, j) + (dt * input_rate - Wtill_change) + m_flow_change_incremental(i, j));
  }

  m_flow_change.add(1.0, m_flow_change_incremental);
  m_input_change.add(dt, surface_input_rate);
  m_input_change.add(dt, basal_melt_rate);
}

//! Perform a semi-implicit (backward Euler) step of the water thickness equation.
/*!
  Solves

  \f[ \frac{W^{n+1} - W^n}{\Delta t} = - \nabla \cdot \left( \mathbf{V} W^{n+1} - D \nabla W^{n+1} \right) + \text{input} \f]

  where the velocity \f$\mathbf{V} = -K \nabla R\f$ and the diffusivity \f$D = \rho_w g K
  W\f$ are *lagged*, i.e. evaluated using \f$W^n\f$. This makes the problem linear in
  \f$W^{n+1}\f$: one KSP solve per step.

  The spatial discretization is the same as in the explicit scheme (first-order upwinding
  for the advective part, centered differences for the diffusive one) and is written in
  the flux form, so this step conserves water. The matrix is an M-matrix for *all* time
  step lengths, so \f$W^{n+1}\f$ is non-negative if the right hand side is.

  "Sinks" are cells where enforce_bounds() resets W to zero (ice-free, ocean, and "no
  model" areas). Fluxes through cell faces next to a sink are computed treating the water
  thickness in the sink as zero (this is what the explicit scheme does: W is reset to zero
  there at the end of each step). A sink collects water entering it; this amount is then
  removed and reported by enforce_bounds().

  Returns the number of KSP iterations.
*/
int Routing::implicit_W_step(double dt,
                             const array::CellType1  &cell_type,
                             const array::Scalar1    *no_model_mask,
                             const array::Scalar     &surface_input_rate,
                             const array::Scalar     &basal_melt_rate,
                             const array::Scalar1    &W,
                             const array::Staggered1 &Wstag,
                             const array::Scalar     &Wtill,
                             const array::Scalar     &Wtill_new,
                             const array::Staggered1 &K,
                             const array::Staggered1 &V,
                             array::Scalar           &W_new) {
  PetscErrorCode ierr;

  if (m_ksp.get() == nullptr) {
    auto da = W.dm();           // stencil width 1

    ierr = DMSetMatType(*da, MATAIJ);
    PISM_CHK(ierr, "DMSetMatType");

    ierr = DMCreateMatrix(*da, m_A.rawptr());
    PISM_CHK(ierr, "DMCreateMatrix");

    // Each process sets its own rows only: this allows PETSc to skip the communication
    // looking for entries set by other processes during each matrix assembly.
    ierr = MatSetOption(m_A, MAT_NO_OFF_PROC_ENTRIES, PETSC_TRUE);
    PISM_CHK(ierr, "MatSetOption");

    ierr = KSPCreate(m_grid->com, m_ksp.rawptr());
    PISM_CHK(ierr, "KSPCreate");

    ierr = KSPSetOptionsPrefix(m_ksp, "hydrology_");
    PISM_CHK(ierr, "KSPSetOptionsPrefix");

    // the matrix is not symmetric (upwinding)
    ierr = KSPSetType(m_ksp, KSPBCGS);
    PISM_CHK(ierr, "KSPSetType");

    ierr = KSPSetTolerances(m_ksp, 1e-10, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
    PISM_CHK(ierr, "KSPSetTolerances");

    ierr = KSPSetInitialGuessNonzero(m_ksp, PETSC_TRUE);
    PISM_CHK(ierr, "KSPSetInitialGuessNonzero");

    ierr = KSPSetFromOptions(m_ksp);
    PISM_CHK(ierr, "KSPSetFromOptions");
  }

  const bool
    include_floating = m_config->get_flag("hydrology.routing.include_floating_ice"),
    periodic_x = (m_grid->periodicity() & grid::X_PERIODIC) != 0,
    periodic_y = (m_grid->periodicity() & grid::Y_PERIODIC) != 0;

  const int
    Mx = m_grid->Mx(),
    My = m_grid->My();

  const double
    cx = dt / m_dx,
    cy = dt / m_dy;

  // Corner and width of the local sub-domain *with* ghosts: used to compute local indices
  // of rows and columns, i.e. indices into a "local" (ghosted) vector.
  PetscInt gxs = 0, gys = 0, gxm = 0;
  ierr = DMDAGetGhostCorners(*W.dm(), &gxs, &gys, NULL, &gxm, NULL, NULL);
  PISM_CHK(ierr, "DMDAGetGhostCorners");

  // Assemble the matrix and the right hand side. Note: this block ensures that we are
  // done modifying m_rhs and W_new before the KSPSolve() call below.
  profiling().begin("routing_W_implicit.assembly");
  {
  array::AccessScope list{&cell_type, &W, &Wstag, &Wtill, &Wtill_new, &K, &V,
                          &surface_input_rate, &basal_melt_rate, &m_rhs, &W_new};
  if (no_model_mask != nullptr) {
    list.add(*no_model_mask);
  }

  // cells where enforce_bounds() resets the water thickness to zero
  auto sink = [&](int i, int j) {
    bool modeled = include_floating ? cell_type.icy(i, j) : cell_type.grounded_ice(i, j);
    return (not modeled) or (no_model_mask != nullptr and (*no_model_mask)(i, j) > 0.5);
  };

  ParallelSection loop(m_grid->com);
  try {
    for (auto p : m_grid->points()) {
      const int i = p.i(), j = p.j();

      auto v  = V.star(i, j);
      auto k  = K.star(i, j);
      auto ws = Wstag.star(i, j);

      // is there a neighbor in this direction?
      const bool
        has_e = periodic_x or i < Mx - 1,
        has_w = periodic_x or i > 0,
        has_n = periodic_y or j < My - 1,
        has_s = periodic_y or j > 0;

      // velocity and D / (grid spacing) at cell faces; no flux through the edges of the
      // domain
      const double
        Ve = has_e ? v.e : 0.0,
        Vw = has_w ? v.w : 0.0,
        Vn = has_n ? v.n : 0.0,
        Vs = has_s ? v.s : 0.0,
        De = has_e ? m_rg * k.e * ws.e / m_dx : 0.0,
        Dw = has_w ? m_rg * k.w * ws.w / m_dx : 0.0,
        Dn = has_n ? m_rg * k.n * ws.n / m_dy : 0.0,
        Ds = has_s ? m_rg * k.s * ws.s / m_dy : 0.0;

      const bool sink_c = sink(i, j);

      // The flux through the east face of the cell (i,j) is
      //
      // max(Ve, 0) * W(i,j) + min(Ve, 0) * W(i+1,j) - De * (W(i+1,j) - W(i,j))
      //
      // (and similarly for other faces), with W = 0 in sinks.
      double diagonal = 1.0;
      if (not sink_c) {
        diagonal += (cx * (std::max(Ve, 0.0) + De - std::min(Vw, 0.0) + Dw) +
                     cy * (std::max(Vn, 0.0) + Dn - std::min(Vs, 0.0) + Ds));
      }

      // Use local indices to avoid the cost of converting grid indices to matrix rows
      // and columns for each entry (compare MatSetValuesStencil()).
      const PetscInt row = (j - gys) * gxm + (i - gxs);
      PetscInt col[5];
      double values[5];
      int n = 0;

      auto add = [&](int I, int J, double value) {
        col[n] = (J - gys) * gxm + (I - gxs);
        values[n] = value;
        ++n;
      };

      add(i, j, diagonal);
      if (has_e) {
        add(i + 1, j, sink(i + 1, j) ? 0.0 : cx * (std::min(Ve, 0.0) - De));
      }
      if (has_w) {
        add(i - 1, j, sink(i - 1, j) ? 0.0 : cx * (-std::max(Vw, 0.0) - Dw));
      }
      if (has_n) {
        add(i, j + 1, sink(i, j + 1) ? 0.0 : cy * (std::min(Vn, 0.0) - Dn));
      }
      if (has_s) {
        add(i, j - 1, sink(i, j - 1) ? 0.0 : cy * (-std::max(Vs, 0.0) - Ds));
      }

      ierr = MatSetValuesLocal(m_A, 1, &row, n, col, values, INSERT_VALUES);
      PISM_CHK(ierr, "MatSetValuesLocal");

      const double
        input_rate   = surface_input_rate(i, j) + basal_melt_rate(i, j),
        Wtill_change = Wtill_new(i, j) - Wtill(i, j);

      m_rhs(i, j) = W(i, j) + (dt * input_rate - Wtill_change);
      // initial guess
      W_new(i, j) = W(i, j);
    }
  } catch (...) {
    loop.failed();
  }
  loop.check();
  }

  ierr = MatAssemblyBegin(m_A, MAT_FINAL_ASSEMBLY);
  PISM_CHK(ierr, "MatAssemblyBegin");
  ierr = MatAssemblyEnd(m_A, MAT_FINAL_ASSEMBLY);
  PISM_CHK(ierr, "MatAssemblyEnd");

  // The sparsity pattern is the same in all sub-steps: tell PETSc not to look for new
  // non-zero locations after the first assembly.
  ierr = MatSetOption(m_A, MAT_NEW_NONZERO_LOCATIONS, PETSC_FALSE);
  PISM_CHK(ierr, "MatSetOption");
  profiling().end("routing_W_implicit.assembly");

  ierr = KSPSetOperators(m_ksp, m_A, m_A);
  PISM_CHK(ierr, "KSPSetOperators");

  profiling().begin("routing_W_implicit.solve");
  ierr = KSPSolve(m_ksp, m_rhs.vec(), W_new.vec());
  PISM_CHK(ierr, "KSPSolve");
  profiling().end("routing_W_implicit.solve");

  KSPConvergedReason reason;
  ierr = KSPGetConvergedReason(m_ksp, &reason);
  PISM_CHK(ierr, "KSPGetConvergedReason");

  if (reason < 0) {
    throw RuntimeError::formatted(PISM_ERROR_LOCATION,
                                  "hydrology: KSP iteration failed: %s",
                                  KSPConvergedReasons[reason]);
  }

  PetscInt iterations = 0;
  ierr = KSPGetIterationNumber(m_ksp, &iterations);
  PISM_CHK(ierr, "KSPGetIterationNumber");

  // accounting (compare update_W())
  {
    array::AccessScope list{&W_new, &m_rhs, &m_flow_change_incremental};

    for (auto p : m_grid->points()) {
      const int i = p.i(), j = p.j();
      m_flow_change_incremental(i, j) = W_new(i, j) - m_rhs(i, j);
    }
  }

  m_flow_change.add(1.0, m_flow_change_incremental);
  m_input_change.add(dt, surface_input_rate);
  m_input_change.add(dt, basal_melt_rate);

  return static_cast<int>(iterations);
}

//! Update the model state variables W and Wtill by applying the subglacial hydrology model equations.
/*!
  Runs the hydrology model from time t to time t + dt.  Here [t, dt]
  is generally on the order of months to years.  This hydrology model will take its
  own shorter time steps, perhaps hours to weeks.

  To update W = `bwat` we call update_W(), and to update Wtill = `tillwat` we
  call update_Wtill().
*/
void Routing::update_impl(double t, double dt, const Inputs& inputs) {

  ice_bottom_surface(*inputs.geometry, m_bottom_surface);

  double
    ht  = t,
    hdt = 0.0;

  const double
    t_final     = t + dt,
    dt_max      = m_config->get_number("hydrology.maximum_time_step", "seconds"),
    tillwat_max = m_config->get_number("hydrology.tillwat_max");

  // semi-implicit time stepping: steps are `implicit_factor` times longer than the ones
  // allowed by stability of the explicit scheme
  const bool implicit = m_config->get_flag("hydrology.routing.implicit.enabled");
  const double implicit_factor =
      m_config->get_number("hydrology.routing.implicit.time_step_factor");
  int ksp_iterations = 0;

  m_Qstag_average.set(0.0);

  // make sure W has valid ghosts before starting hydrology steps
  m_W.update_ghosts();

  // The hydraulic potential R = P + rho_w g b does not change during the sub-stepping loop
  // (P is the overburden pressure and the bed is fixed), so the potential-dependent parts
  // of the conductivity and velocity can be computed once, here.
  compute_R_gradient(subglacial_water_pressure(), m_bottom_surface,
                     m_conductivity_factor, m_R_gradient);

  unsigned int step_counter = 0;
  for (; ht < t_final; ht += hdt) {
    step_counter++;

#if (Pism_DEBUG==1)
    double huge_number = 1e6;
    check_bounds(m_W, huge_number);
    check_bounds(m_Wtill, tillwat_max);
#endif

    // updates ghosts of m_Wstag
    water_thickness_staggered(m_W,
                              inputs.geometry->cell_type,
                              m_Wstag);

    double maxKW = 0.0;
    // updates ghosts of m_Kstag
    profiling().begin("routing_conductivity");
    compute_conductivity(m_Wstag,
                         m_conductivity_factor,
                         m_Kstag, maxKW);
    profiling().end("routing_conductivity");

    // ghosts of m_Vstag are not updated
    profiling().begin("routing_velocity");
    compute_velocity(m_Wstag,
                     m_R_gradient,
                     m_Kstag,
                     inputs.no_model_mask,
                     m_Vstag);
    profiling().end("routing_velocity");

    // to get Q, W needs valid ghosts (ghosts of m_Vstag are not used)
    // updates ghosts of m_Qstag
    if (not implicit) {
      profiling().begin("routing_flux");
      advective_fluxes(m_Vstag, m_W, m_Qstag);
      profiling().end("routing_flux");

      m_Qstag_average.add(hdt, m_Qstag);
    }

    {
      const double
        dt_cfl    = max_timestep_W_cfl(),
        dt_diff_w = max_timestep_W_diff(maxKW),
        factor    = implicit ? implicit_factor : 1.0;

      hdt = std::min(t_final - ht, dt_max);
      hdt = std::min(hdt, factor * dt_cfl);
      hdt = std::min(hdt, factor * dt_diff_w);
    }

    m_log->message(3, "  hydrology step %05d, dt = %f s\n", step_counter, hdt);

    // update Wtillnew from Wtill and input_rate
    {
      profiling().begin("routing_Wtill");
      update_Wtill(hdt,
                   m_Wtill,
                   m_surface_input_rate,
                   m_basal_melt_rate,
                   m_Wtillnew);
      // remove water in ice-free areas and account for changes
      enforce_bounds(inputs.geometry->cell_type,
                     inputs.no_model_mask,
                     0.0,           // do not limit maximum thickness
                     tillwat_max,   // till water thickness under the ocean
                     m_Wtillnew,
                     m_grounded_margin_change,
                     m_grounding_line_change,
                     m_conservation_error_change,
                     m_no_model_mask_change);
      profiling().end("routing_Wtill");
    }

    // update Wnew from W, Wtill, Wtillnew, Wstag, Q, input_rate
    // uses ghosts of m_W, m_Wstag, m_Qstag, m_Kstag
    if (implicit) {
      profiling().begin("routing_W_implicit");
      m_Vstag.update_ghosts();
      ksp_iterations += implicit_W_step(hdt,
                                        inputs.geometry->cell_type,
                                        inputs.no_model_mask,
                                        m_surface_input_rate,
                                        m_basal_melt_rate,
                                        m_W, m_Wstag,
                                        m_Wtill, m_Wtillnew,
                                        m_Kstag, m_Vstag,
                                        m_Wnew);
      // remove water in ice-free areas and account for changes
      enforce_bounds(inputs.geometry->cell_type,
                     inputs.no_model_mask,
                     0.0,        // do not limit maximum thickness
                     0.0,        // transportable water thickness under the ocean
                     m_Wnew,
                     m_grounded_margin_change,
                     m_grounding_line_change,
                     m_conservation_error_change,
                     m_no_model_mask_change);

      // transfer new into old (updates ghosts of m_W)
      m_W.copy_from(m_Wnew);

      // advective flux during this step (diagnostic)
      advective_fluxes(m_Vstag, m_W, m_Qstag);
      m_Qstag_average.add(hdt, m_Qstag);
      profiling().end("routing_W_implicit");
    } else {
      profiling().begin("routing_W");
      update_W(hdt,
               m_surface_input_rate,
               m_basal_melt_rate,
               m_W, m_Wstag,
               m_Wtill, m_Wtillnew,
               m_Kstag, m_Qstag,
               m_Wnew);
      // remove water in ice-free areas and account for changes
      enforce_bounds(inputs.geometry->cell_type,
                     inputs.no_model_mask,
                     0.0,        // do not limit maximum thickness
                     0.0,        // transportable water thickness under the ocean
                     m_Wnew,
                     m_grounded_margin_change,
                     m_grounding_line_change,
                     m_conservation_error_change,
                     m_no_model_mask_change);

      // transfer new into old (updates ghosts of m_W)
      m_W.copy_from(m_Wnew);
      profiling().end("routing_W");
    }

    // m_Wtill has no ghosts
    m_Wtill.copy_from(m_Wtillnew);
  } // end of the time-stepping loop

  staggered_to_regular(inputs.geometry->cell_type, m_Qstag_average,
                       m_config->get_flag("hydrology.routing.include_floating_ice"),
                       m_Q);
  m_Q.scale(1.0 / dt);

  m_log->message(2,
                 "  took %d hydrology sub-steps with average dt = %.6f years (%.3f s or %.3f hours)\n",
                 step_counter,
                 units::convert(m_sys, dt / step_counter, "seconds", "years"),
                 dt / step_counter,
                 (dt / step_counter) / 3600.0);
  if (implicit) {
    m_log->message(2, "  semi-implicit hydrology: %d KSP iterations (%.1f per sub-step)\n",
                   ksp_iterations, static_cast<double>(ksp_iterations) / step_counter);
  }
}

std::map<std::string, Diagnostic::Ptr> Routing::spatial_diagnostics_impl() const {
  using namespace diagnostics;

  DiagnosticList result = {
    {"bwatvel",             Diagnostic::Ptr(new BasalWaterVelocity(this))},
    {"bwp",                 Diagnostic::Ptr(new BasalWaterPressure(this))},
    {"bwprel",              Diagnostic::Ptr(new RelativeBasalWaterPressure(this))},
    {"effbwp",              Diagnostic::Ptr(new EffectiveBasalWaterPressure(this))},
  };
  return combine(result, Hydrology::spatial_diagnostics_impl());
}

std::map<std::string, TSDiagnostic::Ptr> Routing::scalar_diagnostics_impl() const {
  std::map<std::string, TSDiagnostic::Ptr> result = {
    // FIXME: add mass-conservation diagnostics
  };
  return result;
}

} // end of namespace hydrology
} // end of namespace pism
