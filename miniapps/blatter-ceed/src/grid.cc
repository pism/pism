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

/* Grid setup and input fields: parts of pism/stressbalance/blatter/Blatter.cc and
 * pism/stressbalance/blatter/util/grid_hierarchy.cc with PISM dependencies removed.
 */

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

#include "blatter.hh"

double Config::hardness() const {
  return std::pow(softness, -1.0 / glen_n);
}

BlatterContext Config::physics() const {
  BlatterContext result;

  result.viscosity_power     = (1.0 - glen_n) / (2.0 * glen_n);
  result.viscosity_eps       = viscosity_eps;
  result.E_viscosity         = std::pow(enhancement, -1.0 / glen_n);
  result.newton              = 1.0;
  result.rho_ice_g           = rho_ice * g;
  result.rho_ocean_g         = rho_water * g;
  result.scaling             = rho_ice * g * hardness();
  result.sliding_law         = sliding_law;
  result.sliding_q           = sliding_q;
  result.sliding_u_threshold = sliding_u_threshold;
  result.sliding_reg2        = sliding_reg * sliding_reg;
  result.sliding_Aq          = sliding_scale_factor > 0.0 ? std::pow(sliding_scale_factor, sliding_q) : 1.0;

  return result;
}

PetscErrorCode config_from_options(Config &c) {
  PetscFunctionBeginUser;

  const char *laws[] = { "plastic", "pseudo_plastic", "regularized_coulomb" };
  PetscInt    law    = c.sliding_law;

  PetscOptionsBegin(PETSC_COMM_WORLD, "", "Blatter mini-app: grid and physical parameters", "");
  PetscCall(PetscOptionsInt("-Mx", "number of nodes in the x direction", "", c.Mx, &c.Mx, NULL));
  PetscCall(PetscOptionsInt("-My", "number of nodes in the y direction", "", c.My, &c.My, NULL));
  PetscCall(PetscOptionsInt("-Mz", "number of nodes in the z direction", "", c.Mz, &c.Mz, NULL));
  PetscCall(PetscOptionsInt("-coarsening_factor", "vertical coarsening factor", "", c.coarsening_factor,
                            &c.coarsening_factor, NULL));
  PetscCall(PetscOptionsReal("-dx", "grid spacing, x direction (m)", "", c.dx, &c.dx, NULL));
  PetscCall(PetscOptionsReal("-dy", "grid spacing, y direction (m)", "", c.dy, &c.dy, NULL));
  PetscCall(PetscOptionsReal("-x_min", "x coordinate of the first node", "", c.x_min, &c.x_min, NULL));
  PetscCall(PetscOptionsReal("-y_min", "y coordinate of the first node", "", c.y_min, &c.y_min, NULL));
  PetscCall(PetscOptionsReal("-rho_ice", "ice density", "", c.rho_ice, &c.rho_ice, NULL));
  PetscCall(PetscOptionsReal("-rho_water", "sea water density", "", c.rho_water, &c.rho_water, NULL));
  PetscCall(PetscOptionsReal("-g", "acceleration due to gravity", "", c.g, &c.g, NULL));
  PetscCall(PetscOptionsReal("-glen_n", "Glen exponent", "", c.glen_n, &c.glen_n, NULL));
  PetscCall(PetscOptionsReal("-softness", "ice softness (Pa-n s-1)", "", c.softness, &c.softness, NULL));
  PetscCall(PetscOptionsReal("-viscosity_eps", "viscosity regularization (s-2)", "", c.viscosity_eps,
                             &c.viscosity_eps, NULL));
  PetscCall(PetscOptionsReal("-enhancement", "flow enhancement factor", "", c.enhancement, &c.enhancement, NULL));
  PetscCall(PetscOptionsReal("-H_min", "minimum ice thickness of icy nodes (m)", "", c.H_min, &c.H_min, NULL));
  PetscCall(PetscOptionsEList("-sliding_law", "sliding law", "", laws, 3, laws[law], &law, NULL));
  PetscCall(PetscOptionsReal("-sliding_q", "pseudo-plastic exponent", "", c.sliding_q, &c.sliding_q, NULL));
  PetscCall(PetscOptionsReal("-sliding_u_threshold", "threshold velocity (m/s)", "", c.sliding_u_threshold,
                             &c.sliding_u_threshold, NULL));
  PetscCall(PetscOptionsReal("-sliding_reg", "plastic regularization velocity (m/s)", "", c.sliding_reg,
                             &c.sliding_reg, NULL));
  PetscCall(PetscOptionsReal("-sliding_scale_factor", "sliding scale factor", "", c.sliding_scale_factor,
                             &c.sliding_scale_factor, NULL));
  PetscOptionsEnd();

  c.sliding_law = law;

  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * z coordinates of the nodes
 *
 * @param[in] b surface elevation of the bottom of the domain
 * @param[in] H domain thickness
 * @param[in] Mz number of grid points in each vertical column
 * @param[in] k node index in the z direction
 */
double grid_z(double b, double H, int Mz, int k) {
  return b + H * k / (Mz - 1.0);
}

/* Transpose DMDALocalInfo structure to map from PETSc's ordering to PISM's order needed
   to ensure that vertical columns are stored contiguously in RAM.

   Map from PETSc to PISM order:

   | PETSc | PISM |
   |-------+------|
   | x     | z    |
   | y     | x    |
   | z     | y    |

   Assuming that i, j, k indexes correspond to x, y, and z PETSc's indexing order is
   [k][j][i]. After this transpose we have to use [j][i][k].

   All the lines changed to implement this transpose are marked with STORAGE_ORDER: that
   way you can use grep to find them.
 */
DMDALocalInfo grid_transpose(const DMDALocalInfo &input) {
  DMDALocalInfo result = input;

  result.mx = input.my;
  result.my = input.mz;
  result.mz = input.mx;

  result.xs = input.ys;
  result.ys = input.zs;
  result.zs = input.xs;

  result.xm = input.ym;
  result.ym = input.zm;
  result.zm = input.xm;

  result.gxs = input.gys;
  result.gys = input.gzs;
  result.gzs = input.gxs;

  result.gxm = input.gym;
  result.gym = input.gzm;
  result.gzm = input.gxm;

  result.bx = input.by;
  result.by = input.bz;
  result.bz = input.bx;

  return result;
}

/* Set up storage for 3D data inputs (DMDAs and Vecs) */
static PetscErrorCode setup_level(DM dm, int mg_levels) {
  PetscFunctionBeginUser;
  // Create a 3D DMDA and a global Vec, then stash them in dm.
  {
    DM       da;
    Vec      parameters;
    PetscInt dof = 1;

    PetscCall(DMDACreateCompatibleDMDA(dm, dof, &da));
    PetscCall(DMSetUp(da));
    PetscCall(DMCreateGlobalVector(da, &parameters));

    PetscCall(PetscObjectCompose((PetscObject)dm, "3D_DM", (PetscObject)da));
    PetscCall(PetscObjectCompose((PetscObject)dm, "3D_DM_data", (PetscObject)parameters));

    PetscCall(DMDestroy(&da));
    PetscCall(VecDestroy(&parameters));
  }

  // get refinement level
  PetscInt level = 0;
  PetscCall(DMGetCoarsenLevel(dm, &level));

  // report
  {
    DMDALocalInfo info;
    PetscCall(DMDAGetLocalInfo(dm, &info));
    info = grid_transpose(info);

    PetscCall(PetscPrintf(PetscObjectComm((PetscObject)dm), "Blatter grid level %d: %3d x %3d x %3d (%8d) nodes\n",
                          (mg_levels - 1) - (int)level, (int)info.mx, (int)info.my, (int)info.mz,
                          (int)(info.mx * info.my * info.mz)));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Create the restriction matrix.
 *
 * The result of this call is attached to `dm_fine` under `dm_name`.
 *
 * @param[in] fine DM corresponding to the fine grid
 * @param[in] coarse DM corresponding to the coarse grid
 * @param[in] dm_name name of the DM for 2D or 3D parameters
 */
static PetscErrorCode create_restriction(DM fine, DM coarse, const char *dm_name) {
  PetscFunctionBeginUser;
  DM  da_fine, da_coarse;
  Mat mat;
  Vec scale;

  std::string prefix = dm_name, mat_name = prefix + "_restriction", vec_name = prefix + "_scaling";

  /* Get the DM for parameters from the fine grid DM */
  PetscCall(PetscObjectQuery((PetscObject)fine, dm_name, (PetscObject *)&da_fine));
  PetscCheck(da_fine, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "No %s composed with given DMDA", dm_name);

  /* Get the DM for parameters from the coarse grid DM */
  PetscCall(PetscObjectQuery((PetscObject)coarse, dm_name, (PetscObject *)&da_coarse));
  PetscCheck(da_coarse, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "No %s composed with given DMDA", dm_name);

  /* call DMCreateInterpolation */
  PetscCall(DMCreateInterpolation(da_coarse, da_fine, &mat, &scale));

  /* attach to the fine grid DM */
  PetscCall(PetscObjectCompose((PetscObject)fine, vec_name.c_str(), (PetscObject)scale));
  PetscCall(VecDestroy(&scale));

  PetscCall(PetscObjectCompose((PetscObject)fine, mat_name.c_str(), (PetscObject)mat));
  PetscCall(MatDestroy(&mat));

  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Restrict model parameters from the `fine` grid onto the `coarse` grid.
 *
 * This function uses the restriction matrix created in coarsening_hook().
 */
static PetscErrorCode restrict_data(DM fine, DM coarse, const char *dm_name) {
  PetscFunctionBeginUser;
  Vec X_fine, X_coarse, scaling;
  DM  da_fine, da_coarse;
  Mat mat;

  std::string prefix = dm_name, mat_name = prefix + "_restriction", scaling_name = prefix + "_scaling",
              vec_name = prefix + "_data";

  /* get the restriction matrix from the fine grid DM */
  PetscCall(PetscObjectQuery((PetscObject)fine, mat_name.c_str(), (PetscObject *)&mat));
  PetscCheck(mat, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the restriction matrix");

  /* get the scaling vector from the fine grid DM */
  PetscCall(PetscObjectQuery((PetscObject)fine, scaling_name.c_str(), (PetscObject *)&scaling));
  PetscCheck(scaling, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the scaling vector");

  /* get the DMDA on the fine grid */
  PetscCall(PetscObjectQuery((PetscObject)fine, dm_name, (PetscObject *)&da_fine));
  PetscCheck(da_fine, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the fine grid DM");

  /* get the storage vector on the fine grid */
  PetscCall(PetscObjectQuery((PetscObject)fine, vec_name.c_str(), (PetscObject *)&X_fine));
  PetscCheck(X_fine, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the fine grid Vec");

  /* get the DMDA on the coarse grid */
  PetscCall(PetscObjectQuery((PetscObject)coarse, dm_name, (PetscObject *)&da_coarse));
  PetscCheck(da_coarse, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the coarse grid DM");

  /* get the storage vector on the coarse grid */
  PetscCall(PetscObjectQuery((PetscObject)coarse, vec_name.c_str(), (PetscObject *)&X_coarse));
  PetscCheck(X_coarse, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the coarse grid Vec");

  PetscCall(MatRestrict(mat, X_fine, X_coarse));
  PetscCall(VecPointwiseMult(X_coarse, X_coarse, scaling));

  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Restrict 3D data from a fine grid to a coarse grid. Called by PETSc's multigrid machinery. */
static PetscErrorCode blatter_restriction_hook(DM fine, Mat mrestrict, Vec rscale, Mat inject, DM coarse,
                                               void *ctx) {
  (void)mrestrict;
  (void)rscale;
  (void)inject;
  (void)ctx;
  PetscFunctionBeginUser;
  PetscCall(restrict_data(fine, coarse, "3D_DM"));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode blatter_coarsening_hook(DM dm_fine, DM dm_coarse, void *ctx) {
  PetscFunctionBeginUser;

  PetscInt mg_levels = 1;
  {
    const char *prefix;
    PetscCall(DMGetOptionsPrefix(dm_fine, &prefix));
    PetscCall(PetscOptionsGetInt(NULL, prefix, "-pc_mg_levels", &mg_levels, NULL));
  }

  PetscCall(setup_level(dm_coarse, mg_levels));
  PetscCall(DMCoarsenHookAdd(dm_coarse, blatter_coarsening_hook, blatter_restriction_hook, ctx));

  // libCEED assembly: the sparsity pattern of a coarse-level matrix is set by
  // ceed_level(), so DMCreateMatrix() (called by PETSc) does not have to compute one
  {
    char assembly[64] = "";
    PetscCall(PetscOptionsGetString(NULL, NULL, "-assembly", assembly, sizeof(assembly), NULL));
    if (strcmp(assembly, "ceed") == 0) {
      PetscCall(DMSetMatrixPreallocateSkip(dm_coarse, PETSC_TRUE));
    }
  }

  // 3D
  PetscCall(create_restriction(dm_fine, dm_coarse, "3D_DM"));

  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Allocate the 3D DMDA used by the solver (Blatter::setup() in PISM) and the 2D DMDA for
 * input fields.
 */
PetscErrorCode blatter_setup_grid(BlatterApp *app, const char *prefix) {
  PetscFunctionBeginUser;

  const Config &c = app->config;

  PetscInt mg_levels = 1;
  PetscCall(PetscOptionsGetInt(NULL, prefix, "-pc_mg_levels", &mg_levels, NULL));

  // Check compatibility of Mz, mg_levels, and the coarsening_factor and stop if they are
  // not compatible.
  {
    PetscInt cf = c.coarsening_factor, M = mg_levels, mz = c.Mz;
    while (M > 1) {
      PetscCheck(((mz - 1) / cf) * cf == mz - 1, app->comm, PETSC_ERR_ARG_INCOMP,
                 "Mz = %d, coarsening_factor = %d and '-%spc_mg_levels %d' are not compatible: "
                 "Mz has to be equal to A * C^(N - 1) + 1 for some positive integer A",
                 (int)c.Mz, (int)cf, prefix, (int)mg_levels);
      mz = (mz - 1) / cf + 1;
      M -= 1;
    }
  }

  // DM
  //
  // Note: in the PISM-PETSc terminology this is a regular grid in the xyz space where
  // the z coordinate is replaced by the "sigma" coordinate: columns of nodes are vertical.
  {
    PetscInt       dof = 2, stencil_width = 1;
    DMBoundaryType bx = app->problem->x_periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE,
                   by = app->problem->y_periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE, bz = DM_BOUNDARY_NONE;

    PetscCall(DMDACreate3d(app->comm, bz, bx, by, // STORAGE_ORDER
                           DMDA_STENCIL_BOX, c.Mz, c.Mx, c.My, // STORAGE_ORDER
                           1, PETSC_DECIDE, PETSC_DECIDE, // STORAGE_ORDER
                           dof, stencil_width, NULL, NULL, NULL, &app->da));

    PetscCall(DMSetOptionsPrefix(app->da, prefix));

    // semi-coarsening: coarsen in the vertical direction only
    PetscCall(DMDASetRefinementFactor(app->da, c.coarsening_factor, 1, 1)); // STORAGE_ORDER

    PetscCall(DMSetFromOptions(app->da));
    PetscCall(DMSetUp(app->da));

    // set up 3D parameter storage
    PetscCall(setup_level(app->da, mg_levels));

    // tell PETSc how to coarsen this grid and how to restrict data to a coarser grid
    PetscCall(DMCoarsenHookAdd(app->da, blatter_coarsening_hook, blatter_restriction_hook, NULL));

    // 2D grid for input fields, with the same domain decomposition
    {
      PetscInt        mx, my;
      const PetscInt *lx, *ly;
      PetscCall(DMDAGetInfo(app->da, NULL, NULL, NULL, NULL, NULL, &mx, &my, NULL, NULL, NULL, NULL, NULL, NULL));
      PetscCall(DMDAGetOwnershipRanges(app->da, NULL, &lx, &ly)); // STORAGE_ORDER

      PetscCall(DMDACreate2d(app->comm, bx, by, DMDA_STENCIL_BOX, c.Mx, c.My, mx, my,
                             sizeof(Parameters) / sizeof(PetscScalar), stencil_width, lx, ly, &app->da2));
      PetscCall(DMSetUp(app->da2));
      PetscCall(DMCreateLocalVector(app->da2, &app->P_local));
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode blatter_destroy_grid(BlatterApp *app) {
  PetscFunctionBeginUser;
  PetscCall(VecDestroy(&app->P_local));
  PetscCall(DMDestroy(&app->da2));
  PetscCall(DMDestroy(&app->da));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Set 2D parameters on the finest grid (Blatter::init_2d_parameters() and
 * Blatter::compute_node_type() in PISM).
 */
PetscErrorCode blatter_init_parameters(BlatterApp *app) {
  PetscFunctionBeginUser;

  const Config  &c       = app->config;
  const Problem &problem = *app->problem;

  const double alpha = c.rho_ice / c.rho_water;

  DMDALocalInfo info;
  PetscCall(DMDAGetLocalInfo(app->da2, &info));

  Vec P_global;
  PetscCall(DMGetGlobalVector(app->da2, &P_global));

  Parameters **P;
  PetscCall(DMDAVecGetArray(app->da2, P_global, &P));
  for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
    for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
      const double x = c.x_min + i * c.dx, y = c.y_min + j * c.dy;

      const double b = problem.bed(x, y), H = problem.thickness(x, y), sea_level = problem.sea_level(x, y);

      double b_grounded = b, b_floating = sea_level - alpha * H, s_grounded = b + H,
             s_floating = sea_level + (1.0 - alpha) * H;

      P[j][i].tauc       = problem.tauc(x, y);
      P[j][i].thickness  = H;
      P[j][i].sea_level  = sea_level;
      P[j][i].bed        = std::max(b_grounded, b_floating);
      P[j][i].node_type  = NODE_EXTERIOR;
      P[j][i].floatation = s_floating - s_grounded;
    }
  }
  PetscCall(DMDAVecRestoreArray(app->da2, P_global, &P));

  PetscCall(DMGlobalToLocal(app->da2, P_global, INSERT_VALUES, app->P_local));

  // Compute node types using ice thickness:
  //
  // A node is "interior" if all four elements it belongs to are "icy", "exterior" if none
  // of them are, and "boundary" otherwise. An element is "icy" if ice thickness at all its
  // nodes is at least H_min.
  {
    std::vector<int> count(info.gxm * info.gym, 0);
    auto index = [&info](PetscInt i, PetscInt j) { return (j - info.gys) * info.gxm + (i - info.gxs); };

    const int i_offset[] = { 0, 1, 1, 0 }, j_offset[] = { 0, 0, 1, 1 };

    Parameters **P_ghosted;
    PetscCall(DMDAVecGetArray(app->da2, app->P_local, &P_ghosted));

    // loop over all the elements with at least one owned node
    for (PetscInt j = info.gys; j < info.gys + info.gym - 1; j++) {
      for (PetscInt i = info.gxs; i < info.gxs + info.gxm - 1; i++) {
        bool interior = true;
        for (int k = 0; k < 4; ++k) {
          if (P_ghosted[j + j_offset[k]][i + i_offset[k]].thickness < c.H_min) {
            interior = false;
            break;
          }
        }

        for (int k = 0; k < 4; ++k) {
          count[index(i + i_offset[k], j + j_offset[k])] += static_cast<int>(interior);
        }
      }
    }
    PetscCall(DMDAVecRestoreArray(app->da2, app->P_local, &P_ghosted));

    PetscCall(DMDAVecGetArray(app->da2, P_global, &P));
    for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
      for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
        switch (count[index(i, j)]) {
        case 4:
          P[j][i].node_type = NODE_INTERIOR;
          break;
        case 0:
          P[j][i].node_type = NODE_EXTERIOR;
          break;
        default:
          P[j][i].node_type = NODE_BOUNDARY;
        }
      }
    }
    PetscCall(DMDAVecRestoreArray(app->da2, P_global, &P));
  }

  PetscCall(DMGlobalToLocal(app->da2, P_global, INSERT_VALUES, app->P_local));
  PetscCall(DMRestoreGlobalVector(app->da2, &P_global));

  // Problem-specific adjustments (Blatter::nodal_parameter_values() and
  // Blatter::init_2d_parameters() overrides in PISM)
  {
    Parameters **P_ghosted;
    PetscCall(DMDAVecGetArray(app->da2, app->P_local, &P_ghosted));
    for (PetscInt j = info.gys; j < info.gys + info.gym; j++) {
      for (PetscInt i = info.gxs; i < info.gxs + info.gxm; i++) {
        problem.adjust_parameters(c.x_min + i * c.dx, c.y_min + j * c.dy, P_ghosted[j][i]);
      }
    }
    PetscCall(DMDAVecRestoreArray(app->da2, app->P_local, &P_ghosted));
  }

  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Set 3D parameters on the finest grid: ice hardness. (Blatter::init_ice_hardness() in
 * PISM; the mini-app is limited to isothermal ice.)
 */
PetscErrorCode blatter_init_hardness(BlatterApp *app) {
  PetscFunctionBeginUser;
  Vec data;
  PetscCall(PetscObjectQuery((PetscObject)app->da, "3D_DM_data", (PetscObject *)&data));
  PetscCheck(data, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the 3D data Vec");
  PetscCall(VecSet(data, app->config.hardness()));
  PetscFunctionReturn(PETSC_SUCCESS);
}

Hardness::Hardness(DM da) : m_da3(nullptr), m_local(nullptr), m_array(nullptr) {
  Vec            global = nullptr;
  PetscErrorCode ierr   = PetscObjectQuery((PetscObject)da, "3D_DM", (PetscObject *)&m_da3);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
  ierr = PetscObjectQuery((PetscObject)da, "3D_DM_data", (PetscObject *)&global);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
  if (m_da3 == nullptr or global == nullptr) {
    SETERRABORT(PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Failed to get the 3D data DM and Vec");
  }

  ierr = DMGetLocalVector(m_da3, &m_local);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
  ierr = DMGlobalToLocal(m_da3, global, INSERT_VALUES, m_local);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
  ierr = DMDAVecGetArray(m_da3, m_local, &m_array);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
}

Hardness::~Hardness() {
  PetscErrorCode ierr = DMDAVecRestoreArray(m_da3, m_local, &m_array);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
  ierr = DMRestoreLocalVector(m_da3, &m_local);
  CHKERRABORT(PETSC_COMM_SELF, ierr);
}
