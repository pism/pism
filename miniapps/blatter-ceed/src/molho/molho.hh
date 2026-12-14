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
};

/*! Problem definition: inputs, forcing, exact solution (if there is one). */
class MolhoProblem {
public:
  virtual ~MolhoProblem() = default;

  virtual std::string name() const = 0;

  bool x_periodic = true, y_periodic = true;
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

  //! Use the Picard linearization instead of Newton
  bool use_picard = false;
  //! SSA: the deformational velocity is zero
  bool ssa = false;

  //! libCEED objects (null if the native assembly is used)
  MolhoCeed *ceed = nullptr;
};

MolhoContext molho_physics(const Config &config);

/* grid.cc */
PetscErrorCode molho_setup_grid(MolhoApp *app, const char *prefix);
PetscErrorCode molho_init_parameters(MolhoApp *app);
PetscErrorCode molho_destroy_grid(MolhoApp *app);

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

#endif /* MOLHO_MINIAPP_HH */
