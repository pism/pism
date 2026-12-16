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

#ifndef BLATTER_MINIAPP_HH
#define BLATTER_MINIAPP_HH

#include <memory>
#include <string>

#include <petscdmda.h>
#include <petscsnes.h>

#include "Vector2d.hh"
#include "ceed/qfunctions/common.h"

using pism::Vector2d;

/* Node types, as in pism/util/node_types.hh */
enum NodeType { NODE_INTERIOR = -1, NODE_BOUNDARY = 0, NODE_EXTERIOR = 1 };

/* PISM's (udunits) number of seconds in a year */
const double seconds_per_year = 31556925.9747;

/*! 2D input fields of the solver (Blatter::Parameters in PISM) */
struct Parameters {
  PetscScalar bed;        //!< elevation of the bottom surface of the ice
  PetscScalar thickness;  //!< ice thickness
  PetscScalar node_type;  //!< NodeType
  PetscScalar tauc;       //!< basal yield stress
  PetscScalar sea_level;  //!< sea level elevation
  PetscScalar floatation; //!< floatation function: positive where floating
};

/*! Grid and physical parameters.
 *
 * This replaces pism::Config and pism::Grid.
 */
struct Config {
  // grid
  PetscInt  Mx = 41, My = 41, Mz = 5, coarsening_factor = 2;
  PetscReal dx = 1e3, dy = 1e3, x_min = 0.0, y_min = 0.0;

  // constants
  PetscReal rho_ice = 910.0, rho_water = 1028.0, g = 9.81;

  // flow law
  PetscReal glen_n        = 3.0;
  PetscReal softness      = 3.1689e-24; // Pa-3 s-1
  PetscReal viscosity_eps = 1.0041778044611885e-27; // (1 m/year / 1000 km)^2
  PetscReal enhancement   = 1.0;

  // minimum thickness of "icy" grid cells
  PetscReal H_min = 10.0;

  // sliding
  PetscInt  sliding_law          = BLATTER_SLIDING_PLASTIC;
  PetscReal sliding_q            = 0.25;
  PetscReal sliding_u_threshold  = 100.0 / seconds_per_year;
  PetscReal sliding_reg          = 0.01 / seconds_per_year;
  PetscReal sliding_scale_factor = -1.0;

  //! ice hardness (isothermal ice)
  double hardness() const;

  //! parameters used by pointwise physics kernels
  BlatterContext physics() const;
};

PetscErrorCode config_from_options(Config &config);

/*! Problem definition: geometry, boundary conditions, forcing.
 *
 * In PISM these are virtual methods of the Blatter class overridden by BlatterISMIPHOM
 * and BlatterTest*. Here they are *pointwise* functions used on the host only: setup code
 * evaluates them at nodes and quadrature points and passes the results to the element
 * loops (native) or to QFunctions as data (libCEED).
 *
 * Signs of the load terms follow PISM's residual:
 *
 *   volume:  R += W * psi * volume_source()
 *   top:     R -= W * psi * surface_load()
 *   bottom:  R -= W * psi * base_load()
 *   lateral: R += W * psi * lateral_load()
 */
class Problem {
public:
  Problem(const Config &config) : m_config(config) {
  }
  virtual ~Problem() = default;

  virtual std::string name() const = 0;

  // periodicity
  bool x_periodic = false, y_periodic = false;

  //! if false, use volume_source() instead of the driving stress
  bool driving_stress = true;
  //! basal sliding
  bool sliding = true;
  //! apply the ocean pressure difference at marine ice margins
  bool ocean_pressure = true;
  //! extra Neumann terms
  bool has_surface_load = false, has_base_load = false, has_lateral_load = false;
  //! true if exact() is implemented
  bool has_exact = false;

  /*! @name Inputs, as a PISM run would provide them */
  ///@{
  virtual double bed(double x, double y) const       = 0;
  virtual double thickness(double x, double y) const = 0;
  virtual double tauc(double x, double y) const {
    (void)x;
    (void)y;
    return 0.0;
  }
  virtual double sea_level(double x, double y) const {
    (void)x;
    (void)y;
    return 0.0;
  }
  ///@}

  /*! Override solver parameters computed from the inputs.
   *
   * Called for all nodes including ghosts, with *unwrapped* coordinates (i.e. x may be
   * outside of the domain in periodic directions).
   */
  virtual void adjust_parameters(double x, double y, Parameters &p) const {
    (void)x;
    (void)y;
    (void)p;
  }

  virtual bool dirichlet_node(int i, int j, int k) const {
    (void)i;
    (void)j;
    (void)k;
    return false;
  }

  virtual Vector2d u_bc(double x, double y, double z) const {
    (void)x;
    (void)y;
    (void)z;
    return { 0.0, 0.0 };
  }

  virtual Vector2d exact(double x, double y, double z) const {
    return u_bc(x, y, z);
  }

  /*! Return true if a lateral face of an element is a part of the marine ice margin.
   *
   * Arguments are values at the 8 nodes of the element (PISM's node order).
   */
  virtual bool marine_boundary(int face, const int *node_type, const double *ice_bottom,
                               const double *sea_level) const;

  virtual Vector2d volume_source(double x, double y, double z) const {
    (void)x;
    (void)y;
    (void)z;
    return { 0.0, 0.0 };
  }
  virtual Vector2d surface_load(double x, double y, double z) const {
    (void)x;
    (void)y;
    (void)z;
    return { 0.0, 0.0 };
  }
  virtual Vector2d base_load(double x, double y, double z) const {
    (void)x;
    (void)y;
    (void)z;
    return { 0.0, 0.0 };
  }
  //! (nx, ny) is the outward normal
  virtual Vector2d lateral_load(double x, double y, double z, double nx, double ny) const {
    (void)x;
    (void)y;
    (void)z;
    (void)nx;
    (void)ny;
    return { 0.0, 0.0 };
  }

protected:
  Config m_config;
};

std::unique_ptr<Problem> create_problem(const std::string &name, const Config &config);

struct CeedData;

/*! Application context. */
struct BlatterApp {
  MPI_Comm                 comm = MPI_COMM_NULL;
  Config                   config;
  BlatterContext           physics;
  std::unique_ptr<Problem> problem;

  //! 3D DMDA (2 degrees of freedom per node), with PISM's storage order (see grid.cc)
  DM da = nullptr;
  //! 2D DMDA for Parameters
  DM da2 = nullptr;
  //! Parameters, including ghosts
  Vec P_local = nullptr;

  //! Use the Picard linearization instead of Newton
  bool use_picard = false;

  //! libCEED objects (null if the native assembly is used)
  CeedData *ceed = nullptr;

  //! set by -verify_coarse (see ceed_jacobian())
  bool coarse_check_failed = false;
};

/* grid.cc */
double         grid_z(double b, double H, int Mz, int k);
DMDALocalInfo  grid_transpose(const DMDALocalInfo &input);
PetscErrorCode blatter_setup_grid(BlatterApp *app, const char *prefix);
PetscErrorCode blatter_init_parameters(BlatterApp *app);
PetscErrorCode blatter_init_hardness(BlatterApp *app);
PetscErrorCode blatter_destroy_grid(BlatterApp *app);

/*! Access to the ice hardness on the grid corresponding to a given 3D DM (any multigrid
 *  level), with ghosts. (DataAccess<double***>(da, 3, GHOSTED) in PISM.)
 */
class Hardness {
public:
  Hardness(DM da);
  ~Hardness();
  //! array indexed as [j][i][k]
  PetscScalar ***array() {
    return m_array;
  }
  Vec local() {
    return m_local;
  }

private:
  DM             m_da3;
  Vec            m_local;
  PetscScalar ***m_array;
};

/* pbjacobi.cc */
//! Register the PC type "pbjacobi_spmv": point-block Jacobi applied as a matrix-vector
//! product (PCPBJACOBI of PETSc 3.26.2 fails with MATMPIAIJCUSPARSE on several ranks).
PetscErrorCode register_pbjacobi_spmv();
/*! The name of the function a matrix can provide (PetscObjectComposeFunction()) to give
 *  the preconditioner "pbjacobi_spmv" its diagonal blocks, for matrices that are not
 *  assembled: see PBJacobiGetBlocks. */
#define PBJACOBI_SPMV_GET_BLOCKS "PBJacobiSpMVGetBlocks_C"
/*! `blocks`: a vector with bs * bs values per block (row-major), owned by the matrix;
 *  `type`: the type of the matrix used to apply the preconditioner. */
typedef PetscErrorCode (*PBJacobiGetBlocks)(Mat A, Vec *blocks, MatType *type);
/*! Names of functions a matrix can provide to implement point-block Jacobi itself (for
 *  example on a GPU, without a matrix of inverted blocks). The setup is called each time
 *  the preconditioner is set up; if it sets `done` to false the preconditioner asks for
 *  blocks instead (PBJACOBI_SPMV_GET_BLOCKS). */
#define PBJACOBI_SPMV_SETUP "PBJacobiSpMVSetUp_C"
#define PBJACOBI_SPMV_APPLY "PBJacobiSpMVApply_C"
typedef PetscErrorCode (*PBJacobiSetUp)(Mat A, PetscBool *done);
typedef PetscErrorCode (*PBJacobiApply)(Mat A, Vec x, Vec y);

/* block_sizes.cc */
//! KSP "pre-solve" callback: give coarse-level operators of PCMG the block size of the
//! fine-level one (PETSc 3.26.2 loses it with GPU matrices on one rank). Smoothers on
//! corrected levels are rebuilt if `ctx` is not NULL.
PetscErrorCode fix_level_block_sizes(KSP ksp, Vec b, Vec x, void *ctx);

/* compare.cc */
//! Relative difference of two matrices (Frobenius norm) using rows selected by `rows`.
PetscErrorCode matrix_difference(Mat A, Mat B, Vec rows, PetscReal *result);
//! Relative difference of two vectors using entries selected by `rows`. Modifies `a`.
PetscErrorCode vector_difference(Vec a, Vec b, Vec rows, Vec work, PetscReal *result);

/* native/residual.cc, native/jacobian.cc: element loops lifted from PISM */
PetscErrorCode native_function(DMDALocalInfo *info, const Vector2d ***x, Vector2d ***f, BlatterApp *app);
PetscErrorCode native_jacobian(DMDALocalInfo *info, const Vector2d ***x, Mat A, Mat J, BlatterApp *app);

/* ceed/setup.cc, ceed/mat.cc: the libCEED port */
PetscErrorCode ceed_setup(BlatterApp *app, const char *resource);
//! `keep_ceed`: keep the Ceed object (the connection to a backend) for the next ceed_setup()
PetscErrorCode ceed_destroy(BlatterApp *app, bool keep_ceed = false);
//! print times spent in parts of ceed_setup()
PetscErrorCode ceed_report_setup_times(BlatterApp *app);
/*! Copy values of the Jacobian to the host after its next assembly (see ceed_jacobian()). */
PetscErrorCode ceed_sync_next_assembly(BlatterApp *app);
/*! Do not copy values of `J` to the host after its next assembly (see ceed_jacobian()). */
PetscErrorCode ceed_skip_host_sync(BlatterApp *app, Mat J);
PetscErrorCode ceed_function(SNES snes, Vec X, Vec F, void *ctx);
PetscErrorCode ceed_jacobian(SNES snes, Vec X, Mat A, Mat J, void *ctx);
PetscErrorCode ceed_create_matrices(BlatterApp *app, PetscBool matrix_free, Mat *A, Mat *J);
PetscErrorCode ceed_report(BlatterApp *app);
//! vectors of zeros and ones selecting free and prescribed degrees of freedom (borrowed references)
PetscErrorCode ceed_get_masks(BlatterApp *app, Vec *free, Vec *prescribed);

#endif /* BLATTER_MINIAPP_HH */
