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

/* The MOLHO stress balance (see ceed/qfunctions/molho-common.h for the equations): a 2D problem
 * with four unknowns per node, discretized using Q1 quadrilateral elements like PISM's
 * SSAFEM.
 */

#ifndef MOLHO_MINIAPP_HH
#define MOLHO_MINIAPP_HH

#include <map>
#include <memory>
#include <string>

#include "blatter.hh"
#include "ceed/qfunctions/molho-common.h"

/*! Unknowns at a node: depth-averaged velocity (u, v) and deformational velocity (ud, vd). */
struct MolhoField {
  PetscScalar u, v, ud, vd;
};

/*! Inputs at a node. */
struct MolhoParameters {
  PetscScalar bed;       //!< elevation of the bottom surface of the ice
  PetscScalar thickness; //!< ice thickness
  PetscScalar surface;   //!< elevation of the top surface of the ice
  PetscScalar tauc;      //!< basal yield stress
  PetscScalar hardness;  //!< depth-averaged ice hardness
  //! The "spring" coefficient of the thin-ice regularization (see molho-common.h). Set by
  //! molho_init_parameters() from the thickness and the hardness at this node; coarse
  //! grids of multigrid get it by averaging, like the other fields.
  PetscScalar spring;
};

/*! Problem definition: inputs, forcing, exact solution (if there is one). */
class MolhoProblem {
public:
  virtual ~MolhoProblem() = default;

  virtual std::string name() const = 0;

  bool x_periodic = true, y_periodic = true;
  //! true if this problem has floating ice or open water: molho_flotation() is used with
  //! the sea level at zero even without -sea_level
  bool marine = false;
  //! true if exact() is implemented
  bool has_exact = false;
  //! true if source() is implemented
  bool has_source = false;

  /*! Inputs at a node. Called for all nodes including ghosts, with *unwrapped*
   *  coordinates (i.e. x may be outside of the domain in periodic directions). */
  virtual void parameters(double x, double y, MolhoParameters &p) const = 0;

  //! (u, v, ud, vd)
  virtual void exact(double x, double y, double *result) const {
    (void)x;
    (void)y;
    result[0] = result[1] = result[2] = result[3] = 0.0;
  }

  //! The right hand side of the four equations (manufactured solutions).
  virtual void source(double x, double y, double *result) const {
    (void)x;
    (void)y;
    result[0] = result[1] = result[2] = result[3] = 0.0;
  }

  //! What exact() is (for reports).
  std::string exact_description = "the exact solution";

  //! true if the node at (x, y) is used to compute errors
  virtual bool in_error_norm(double x, double y) const {
    (void)x;
    (void)y;
    return true;
  }
};

/*! `physics`: parameters as used by the solver (after adjustments made by the driver).
 *  `ssa`: the deformational velocity is set to zero (affects exact solutions).
 */
std::unique_ptr<MolhoProblem> molho_create_problem(const std::string &name, const Config &config,
                                                   const MolhoContext &physics, bool ssa);

struct MolhoCeed;

/*! Application context. */
struct MolhoApp {
  MPI_Comm                      comm = MPI_COMM_NULL;
  Config                        config;
  MolhoContext                  physics;
  std::unique_ptr<MolhoProblem> problem;

  //! 2D DMDA, 4 degrees of freedom per node (MolhoField)
  DM da = nullptr;
  //! 2D DMDA for MolhoParameters
  DM da_p = nullptr;
  //! MolhoParameters, including ghosts
  Vec P_local = nullptr;

  /*! @name Prescribed degrees of freedom
   *
   * `mask` is 1 at "free" degrees of freedom and 0 where the solution is prescribed,
   * `not_mask` is its complement, `bc` contains prescribed values (zero elsewhere). The
   * only use so far is -ssa, which sets the deformational velocity to zero.
   *
   * The equation at a prescribed degree of freedom is `prescribed_scale * (x - bc) = 0`.
   * The factor is the size of a typical diagonal entry of the Jacobian: with 1 instead the
   * diagonal spans 16 orders of magnitude and eigenvalue estimates used by multigrid
   * smoothers (Chebyshev) are wrong because of round-off.
   */
  ///@{
  Vec mask = nullptr, not_mask = nullptr, bc = nullptr;
  Vec mask_local = nullptr, bc_local = nullptr;
  double prescribed_scale = 1.0;
  ///@}

  //! "Rock cannot push ice": the width (m) of the transition of the clip of the driving
  //! stress, see molho_rock_clip() (-rock_clip; negative: no clip)
  double rock_clip = 20.0;

  //! Floating ice and open water: use molho_flotation() (-sea_level, or a problem that
  //! asks for it)
  bool marine = false;
  //! sea level elevation, m (-sea_level)
  double sea_level = 0.0;
  //! the basal yield stress is multiplied by (flotation fraction)^p (-flotation_p)
  double flotation_p = 1.0;

  //! Use the Picard linearization instead of Newton
  bool use_picard = false;
  //! SSA: the deformational velocity is zero
  bool ssa = false;

  //! libCEED objects (null if the native assembly is used)
  MolhoCeed *ceed = nullptr;
  //! true if libCEED is used to assemble or apply Jacobians (false: used by -verify only)
  bool ceed_assembly = false;

  /*! @name Multigrid levels (levels.cc)
   *
   * Geometric multigrid without Galerkin coarse operators (-molho_pc_mg_galerkin none)
   * asks for the Jacobian on coarse grids. Each coarse grid gets its own context with
   * `da`, inputs (`P_local`: restricted from the next finer grid), masks and libCEED
   * operators, so the code computing Jacobians is the same on all levels. Residuals are
   * computed on the finest grid only.
   */
  ///@{
  //! the context of the finest grid (null if this is the finest grid)
  MolhoApp *fine = nullptr;
  //! the number of times the grid was coarsened (0: the finest)
  PetscInt level = 0;
  //! coarse levels (the finest grid owns all of them)
  std::map<PetscInt, MolhoApp *> coarse;
  //! the grid each coarse grid was created from (recorded by the coarsening hook; plain
  //! pointers: used only when a level is created, right after its grid)
  std::map<DM, DM> finer;
  //! Apply Jacobians matrix-free on all levels except for the coarsest (-mg_matrix_free)
  bool mg_matrix_free = false;
  //! Restrict inputs to coarse grids by injection instead of averaging (-coarse_inputs)
  bool inject_inputs = false;
  //! Smoothers of matrix-free levels: get diagonal blocks by applying the Jacobian to
  //! "coloured" vectors and keep them on the device (-mg_probe_blocks; false: libCEED
  //! assembles the block diagonal and the host inverts it)
  bool probe_blocks = true;
  ///@}
};

/*! `H_reg`: the thickness scale of the thin-ice regularization, m (zero: none);
 *  `spring_strain_rate`: the strain rate (1/s) the viscosity of its "spring" is computed at. */
MolhoContext molho_physics(const Config &config, double H_reg, double spring_strain_rate);

/*!
 * "Rock cannot push ice": the correction of the driving stress in one element.
 *
 * The driving stress is rho g H grad(s), and next to rock that stands above the ice (a
 * nunatak, a fjord wall) the surface elevation `s` of the ice-free node is the one of
 * the rock. Its difference from the surface of the ice says nothing about the ice, but it
 * is large, and it would push the ice away from the rock.
 *
 * This is GLIDE's rule (glide/cuda/stress.cu, "Driving Stress"), which is stated for the
 * two cells next to a facet of a staggered grid, applied to the four edges of a Q1
 * element. The gradient of a Q1 function is made of its differences along the edges:
 *
 *   ds/dx = ((1 - eta) (s_10 - s_00) + eta (s_11 - s_01)) / dx  (and the same for y).
 *
 * In the difference along the edge from the node a to the node b the surface elevations
 * are replaced by
 *
 *   s_a - clip(base_a - s_b)  and  s_b - clip(base_b - s_a),  base = s - H,
 *
 * i.e. the part of a column's base that stands above the other column's surface does not
 * count: only the ice standing *on* a terrace drives the ice next to it, and bare rock
 * does not drive it at all. clip(e) is zero for e <= 0, e^2 / (2 d) for 0 < e < d and
 * e - d / 2 beyond (`scale` is d, in m): one-sided, so it changes nothing unless a base
 * is above a surface, and with a continuous derivative.
 *
 * `i_offset`, `j_offset` (0 or 1) give the positions of the four nodes. On return the
 * effective differences are (s_b - s_a) - c[b], where b is the node of an edge with the
 * offset 1: `cx` for the edges along x (zero at nodes with `i_offset` 0), `cy` for the
 * ones along y. So with Q1 basis functions psi_k
 *
 *   ds/dx = sum_k (d psi_k / dx) (s_k - cx_k),  ds/dy = sum_k (d psi_k / dy) (s_k - cy_k).
 *
 * Returns false if nothing is clipped (then `cx` and `cy` are zero), always if `scale`
 * is negative.
 */
bool molho_rock_clip(double scale, const double surface[4], const double thickness[4], const int i_offset[4],
                     const int j_offset[4], double cx[4], double cy[4]);

/*!
 * Floating ice and open water: adjust the inputs at a node. This is GLIDE's treatment
 * (its README, "Grounded and floating ice"; glide/cuda/common.cu).
 *
 * `p.bed` is the elevation of the bedrock (or sea floor) and `p.thickness` the ice
 * thickness. With r = rho_ice / rho_water and the water depth d = sea level - bed
 * everything follows from the "flotation excess" z = r H - d: the ice is grounded if
 * z > 0 and afloat if z < 0.
 *
 * - `p.surface` becomes max(bed + H, sea level + (1 - r) H): the surface of grounded
 *   ice, of floating ice and (H = 0) of bare ground or open water. The two are equal at
 *   flotation. (GLIDE blends them with a logistic function of z because it
 *   differentiates with respect to H; the thickness is an input here.)
 * - `p.tauc` is multiplied by xi^p, where xi = z / (r H) limited to [0, 1] is the
 *   "flotation fraction" (the effective pressure N = rho_w g z over the weight of the
 *   ice): 1 on land above sea level, 0 for floating ice and open water, in between
 *   under grounded ice below sea level. p = 1 assumes that the bed is connected to the
 *   ocean everywhere; p -> 0 confines the reduction to the grounding line (p = 0: xi^p
 *   is 1 for grounded ice, 0 otherwise).
 *
 * After this `p.bed` is still the bedrock: the base of the ice is surface - thickness.
 *
 * Nodal values are interpolated, so in the element containing the grounding line the
 * yield stress goes to zero linearly. Coarse grids of multigrid get these fields by
 * averaging, like GLIDE, which restricts its flags instead of recomputing them.
 */
void molho_flotation(double rho_ice_over_rho_water, double sea_level, double p_exponent, MolhoParameters &p);

/* grid.cc */
PetscErrorCode molho_setup_grid(MolhoApp *app, const char *prefix);
PetscErrorCode molho_create_fields(MolhoApp *app);
PetscErrorCode molho_init_parameters(MolhoApp *app);
PetscErrorCode molho_init_masks(MolhoApp *app);
PetscErrorCode molho_destroy_grid(MolhoApp *app);

/* levels.cc: multigrid levels */
/*! Get the context for the grid `da` (`app` itself for the finest grid), creating it if
 *  necessary. `app` is the context of the finest grid. */
PetscErrorCode molho_level(MolhoApp *app, DM da, MolhoApp **result);
/*! Prepare a grid created by coarsening (called by a DM "coarsen hook"). */
PetscErrorCode molho_setup_coarse_dm(MolhoApp *app, DM fine, DM coarse);
PetscErrorCode molho_destroy_levels(MolhoApp *app);
/*! The matrix a DMDA creates for `da`, even where DMCreateMatrix() was replaced. */
PetscErrorCode molho_da_create_matrix(DM da, Mat *J);

/* native.cc: element loops */
PetscErrorCode molho_native_function(DMDALocalInfo *info, const MolhoField **x, MolhoField **f, MolhoApp *app);
PetscErrorCode molho_native_jacobian(DMDALocalInfo *info, const MolhoField **x, Mat A, Mat J, MolhoApp *app);

/* ceed.cc: libCEED operators */
PetscErrorCode molho_ceed_setup(MolhoApp *app, const char *resource);
PetscErrorCode molho_ceed_destroy(MolhoApp *app);
PetscErrorCode molho_ceed_report(MolhoApp *app);
PetscErrorCode molho_ceed_function(SNES snes, Vec X, Vec F, void *ctx);
PetscErrorCode molho_ceed_jacobian(SNES snes, Vec X, Mat A, Mat J, void *ctx);
PetscErrorCode molho_ceed_create_matrices(MolhoApp *app, PetscBool matrix_free, Mat *A, Mat *J);
/*! libCEED objects of a coarse level `app`, sharing the Ceed of the finest one. */
PetscErrorCode molho_ceed_setup_level(MolhoApp *app);
/*! The Jacobian of the grid of `app` as a matrix assembled by libCEED or as a matrix-free
 *  operator. */
PetscErrorCode molho_ceed_create_assembled(MolhoApp *app, Mat *J);
PetscErrorCode molho_ceed_create_shell(MolhoApp *app, Mat *A);
/*! Diagonal blocks (4 x 4, one per node, row-major) of the Jacobian linearized at the
 *  current state, as a global vector with 16 values per node owned by `app`. */
PetscErrorCode molho_ceed_diagonal_blocks(MolhoApp *app, Vec *result);
/*! Point-block Jacobi for the Jacobian linearized at the current state, without a matrix:
 *  setup (`done` is false if this is not available for the grid of `app`) and
 *  application. */
PetscErrorCode molho_ceed_smoother_setup(MolhoApp *app, PetscBool *done);
PetscErrorCode molho_ceed_smoother_apply(MolhoApp *app, Vec x, Vec y);

#endif /* MOLHO_MINIAPP_HH */
