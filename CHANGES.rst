.. default-role:: literal

Changes since v2.3.0
====================

- Increase the maximum length of the string used to save configuration parameters to
  output files (the `pism_config` variable) from 32768 to 65536 characters. Runs with many
  long file names stopped with "JSON string length exceeds 32768".
- Speed up the initialization of asynchronous output (`-output.asynchronous`) in runs
  using `-bed_deformation.model lc`. The extended grid of this model (16 times more points
  than the model grid by default) is now defined as a "cloud" of points instead of a grid
  with cells; this takes about 3 times less time and about half the memory in the output
  writer. Fields on the model grid are not affected. Also fix `pism_ismip7_writer`, which
  failed when asked to write a field on a grid without projection information.
- Fix the Blatter stress balance (`-stress_balance blatter`) in the regional mode
  (`-regional`). Previously the Blatter mesh followed `grid.periodicity` (`xy` by
  default), so elements "wrapped around" the domain and connected the "no model" strips
  at opposite edges, producing a huge spurious driving stress (and ice velocity) in the
  strip wherever the surface elevation differs between the two edges. The regional
  inputs were also ignored: the driving stress in the strip followed the evolving
  surface instead of the stored one (so `regional.zero_gradient` had no effect),
  `vel_bc_mask`/`u_bc`/`v_bc` were not applied (with `stress_balance.ssa.dirichlet_bc`),
  and grounded ice reaching a domain edge below sea level was treated as a calving
  front. In the regional mode the Blatter solver now uses a non-periodic mesh, uses the
  stored geometry (`thkstore`, `usurfstore`) at strip nodes when computing the driving
  stress (with `regional.zero_gradient` no element touching the strip contributes a
  driving stress, as in `SIAFD_Regional`), prescribes the (depth-independent) velocity
  at Dirichlet locations, and applies no lateral stress boundary condition on element
  faces at domain edges, as in `SSAFD`.
- Fix the `tauc` written to output files in the regional mode: it was the yield stress
  *without* the `regional.no_model_yield_stress` modification in the "no model" strip
  (the modified field was written second and skipped by the output writer, which
  writes each variable once per time record). The yield stress used by the model was
  correct; only the output (and so restarts that read `tauc`) was affected.
- Python bindings: SWIG now searches the source tree before other include directories,
  so PISM headers installed in the same prefix as PETSc (e.g. a conda environment) no
  longer shadow the ones being built.
- Add the `plume` ocean model (`-ocean plume`): PICOP's buoyant-plume melt rate
  parameterization, including the subglacial-discharge extension, driven by ambient
  ocean temperature and salinity read from a file (`ocean.plume.file`) at every floating
  cell instead of by the PICO box model. Set `ocean.plume.temperature_as_thermal_forcing`
  to read thermal forcing; the plume is then driven by exactly the thermal forcing in the
  file rather than by a basin average of it. The plume code lives in a `PlumeModel` base
  class (`Plume.{hh,cc}`, `PlumePhysics.{hh,cc}`) that both `Plume` and `Picop` derive
  from; PICOP results are unchanged.
- The plume's along-flow transports (grounding-line elevation, discharge tracers) start
  from the previous solution on floating cells (`ocean.plume.transport_warm_start`,
  default yes) instead of re-propagating from the grounding line at every ocean update,
  which took ~90 sweeps per update on Greenland's long shelves for a field that hardly
  changed. The converged fields are the same to within the iteration tolerance.
- **Breaking:** the plume parameters and diagnostics are shared by `plume` and `picop`
  and are now named after the plume: every `ocean.picop.*` parameter is `ocean.plume.*`
  (`ocean.plume.melt_rate_parameter`, `ocean.plume.power_beta`, ...; the command-line
  options `-picop_*` are `-plume_*`), and the diagnostics `picop_*` are `plume_*`
  (`plume_basal_melt_rate`, `plume_discharge_flux`, ...). `ocean.picop.file` is gone:
  PICOP reads its forcing through PICO (`ocean.pico.file`).
- Add `output.clip_grounding_line_flux` (default no). When set, the diagnostics
  `grounding_line_flux` (`ligroundf` with `output.ISMIP`) and
  `ice_mass_transport_across_grounding_line` count only ice leaving the grounded area:
  positive contributions are set to zero at every time step, before the average over the
  reporting interval, so ice moving back onto grounded cells cannot offset the outflow.
  The scalar `grounding_line_flux` time series is unchanged.
- Add two more 2D diagnostics:
  `tendency_of_ice_mass_due_to_basal_mass_flux_{grounded,floating}`. These are
  equivalent to `basal_mass_flux_{grounded,floating}`, but in `Gt/year` instead of
  `kg/(m^2 year)`.

- Fix two latent bugs in FEM code (`src/util/fem/Element.cc`): the `z` component of the
  dot product used to compute derivatives of shape functions, and the sign of `x` and `y`
  components of normals to top and bottom faces of 3D `Q1` elements
  (`fem::Q1Element3Face::normal()`). Neither affects model results: the former was used
  by 2D elements only and PISM uses normals to lateral faces only.
- Add `stress_balance.ssa.fem.dirichlet_scale` (default 1e9, unchanged), the scaling of the
  identity blocks `SSAFEM` puts into the Jacobian at Dirichlet nodes and, when
  `stress_balance.calving_front_stress_bc` is set, at ice-free nodes. This was previously
  reachable only through the command-line option `-ssa_fe_dirichlet_scale` (still accepted),
  so it was not recorded in output files and could not be set from a configuration file.
  Lower it if an incomplete-factorization preconditioner fails on a domain with many
  ice-free nodes (`DIVERGED_PC_FAILED` / `SUBPC_ERROR`); the Blatter solver uses 1 for the
  same purpose.
- **Breaking:** the SSAFEM solver now uses the `ssafem_` PETSc option prefix, and the SSA
  inversion's adjoint solver uses `inv_adj_` (matching the Blatter inverse solver). Both
  previously read *unprefixed* options, so they shared one namespace and could not be
  configured independently -- a global `-ksp_rtol`, for instance, would loosen the adjoint
  solve that sets the accuracy of the inversion's gradient. Configure them with
  `-ssafem_ksp_*`, `-ssafem_pc_*`, `-ssafem_snes_*` and `-inv_adj_ksp_*`, `-inv_adj_pc_*`.
  Scripts passing bare `-ksp_*`/`-pc_*`/`-snes_*` to an SSAFEM run have to be updated:
  those options are now silently ignored (run with `-options_left` to catch this).

- Fix `pismi -remove_sia`, which failed with "Variable 'uvelsurf' ... contains values
  matching the _FillValue attribute". `uvelsurf` and `vvelsurf` are diagnostics and carry
  `_FillValue` over ice-free cells by construction, which `Array.regrid()` rejects. `pismi`
  now reads these fields (and `u_ssa`/`v_ssa`) through `File.read_variable()` and masks the
  missing cells itself: the SIA correction is skipped where the surface velocity is absent,
  leaving the observations there untouched. Note that this path does not interpolate, so
  the file has to be on the model grid; `pismi` stops with an explicit message if it is not.

- Add `ocean.th.temperature_as_thermal_forcing` (default `no`), the `ocean th` counterpart of
  `ocean.pico.temperature_as_thermal_forcing`. When `yes`, the input `theta_ocean` field is
  interpreted as ocean thermal forcing (temperature above the freezing point) instead of
  potential temperature, and converted to potential temperature by adding the pressure- and
  salinity-dependent freezing point. The freezing point uses the coefficients for potential
  temperature (`b` in `HollandJenkins1999`), consistent with the three-equation system that
  consumes it. Thermal forcing is a temperature *difference*, so it has to be supplied in
  `degree_Celsius`.
- Fix missing CF grid mapping metadata in files written by Python scripts (`pismi.py`,
  `ssa_forward.py`, and others). `Array.write(filename)` now defines the grid mapping
  variable (if the grid has projection information) and adds the `grid_mapping` attribute
  to spatial variables, matching output written by `pism` itself. This makes inversion
  output georeferenced, so tools like GDAL, `rioxarray`, and QGIS pick up the projection.
- Add `ocean.picop.power_beta` (default 2). It sets the exponent on the thermal forcing
  `(T_a - T_f)` in the PICOP ambient melt function (`Pelle2019`, eqn. 10). The default 2 is the
  Antarctic plume value; `Cai2017` find approximately 1.2 for Petermann. Lowering it weakens the
  melt sensitivity to ocean warming (changing it from 2 alters the effective units of
  `ocean.picop.melt_rate_parameter`, which may then need re-tuning).
- Add `ocean.picop.power_alpha` (default 1/3). It sets the plume-velocity exponent applied to
  the buoyancy-and-geometry group `G2 (g q_sg delta_rho)` in the PICOP subglacial-discharge
  melt rate (`Pelle2023`, eqns. 13-14). The default reproduces the published parameterization.
- Fix `hydrology.surface_input_from_runoff` with the `ismip7` surface model. `ISMIP7` stored
  `runoff()` as a rate (`kg m-2 s-1`) instead of an amount (`kg m-2`, the `SurfaceModel`
  convention). `IceModel` divides `runoff()` by the time step to recover a rate for the
  hydrology input, so the surface runoff reaching the subglacial hydrology was too small by a
  factor of the time step (and the `surface_runoff_flux`/`_rate` diagnostics were wrong). The
  subglacial water flux (and hence PICOP discharge) now responds to seasonal runoff as expected.
- Add `ocean.picop.discharge_method` (keyword, default `along_flow`) controlling how the PICOP
  subglacial-discharge plume `q_sg(x,y)` is distributed onto floating cells. `along_flow` (the
  new default) transports the discharge downstream along the ice flow (semi-Lagrangian), with
  quadratic decay over 5L' measured in along-flow path distance. `isotropic` restores the
  previous behavior: a disk of radius 5L' around each grounding-line outflow. `downstream_gate`
  paints that disk only onto cells downstream of the outflow (positive dot product of the
  outflow-to-cell vector with the local ice-flow direction). The default change (`isotropic`
  to `along_flow`) removes spurious fresh-water melt along the lateral margins of ice shelves;
  pass `-ocean.picop.discharge_method isotropic` to reproduce earlier PICOP results.
- Add `ocean.picop.add_fresh_water_melt` (default `no`). When `yes`, the PICOP sub-shelf melt
  rate includes the subglacial-discharge (fresh water plume) melt contribution; when `no`, it
  uses the ambient (PICO-style) contribution only. This lets the fresh-water plume melt be
  toggled on and off without editing the code.
- Add `stress_balance.blatter.grounding_line_quadrature_order` (default 10). It sets the order
  N of the N-by-N quadrature used on Blatter basal faces at grounding lines and on
  partially-submerged marine faces (where the basal drag / lateral stress is discontinuous
  within a cell). Lowering it (e.g. to 6) reduces the cost of the Blatter Jacobian and residual
  assembly at the ice-sheet margin, at the price of a coarser sub-grid grounding-line integral;
  the maximum is 10. Also hoist a loop-invariant term out of the Blatter Jacobian assembly
  inner loop (no change in results).
- Fix a crash and a parallel deadlock in the `steady` hydrology emptying solver. The explicit
  upwind emptying iteration is monotone only up to roundoff and its fixed-speed CFL estimate,
  so it can undershoot slightly negative; the old code aborted with `W(i, j) = ... < 0`. Since
  water thickness cannot be negative, such undershoots are now clamped to zero. This also
  removes a parallel hang: the abort was a per-rank `throw` (only the rank owning the cell hit
  it), which left the other ranks deadlocked at the next ghost exchange. Runoff-driven `steady`
  runs on multiple ranks previously crashed or hung as a result.
- The `steady` subglacial hydrology model now works with `hydrology.surface_input_from_runoff`
  (previously it required `hydrology.surface_input.file`). When the water input comes from the
  surface model (runoff), the steady-state flux is re-solved every
  `hydrology.steady.flux_update_interval` using the input rate time-averaged over that
  interval (runoff is strongly seasonal, so a snapshot would misrepresent the period).
  File-driven behavior is unchanged.
- Change the default `hydrology.steady.flux_update_interval` from one year to one month, so
  seasonal (runoff-driven) input is resolved by default. Runs relying on the old yearly
  cadence should set it explicitly.
- Clamp the ISMIP7 surface elevation lapse-rate correction. The elevation change
  `h - h_ref` used in `SMB = SMB_ref + dSMBdz (h - h_ref)` (and the analogous temperature
  and runoff corrections) is now limited to +/- `surface.ismip7.elevation_change_max`
  (default 400 m). This prevents an elevation-SMB feedback runaway on spurious isolated ice
  columns (e.g. a `part_grid` spike on a coastal bedrock high), where the unbounded linear
  extrapolation up the accumulation gradient grew a single cell until it exceeded `Lz`.
- Speed up the `routing` subglacial hydrology model. The parts of the conductivity and
  water velocity that depend only on the hydraulic potential `R = P + rho_w g b` (which is
  constant during the internal sub-stepping loop, since the pressure equals the overburden
  pressure) are now computed once per step instead of every sub-step. This roughly halves
  the time spent computing conductivity and removes two ghost communications per sub-step,
  with no change in results. (The `distributed` model, where the pressure evolves, is
  unaffected.)
- Avoid `pow()` calls when computing the conductivity in `routing` and `distributed`
  subglacial hydrology models if `hydrology.thickness_power_in_flux` is 1.25 (the default)
  or 1 and if `hydrology.gradient_power_in_flux` is 1.5 (the default). Results change at the
  level of rounding errors.
- Add an experimental semi-implicit time stepping scheme to the `routing` subglacial
  hydrology model (backward Euler with lagged conductivity; one linear solve per sub-step).
  Set `hydrology.routing.implicit.enabled` to use it;
  `hydrology.routing.implicit.time_step_factor` sets the sub-step length relative to the
  stability limit of the explicit scheme. Use `-hydrology_ksp_...` options to control the
  linear solver. See the manual section about the `routing` model for details.
- Fix PICOP subglacial discharge at coarse resolution. When the discharge governing length
  scale `5L'` (Pelle et al. 2023) is smaller than the grid spacing, the plume no longer
  reached any floating cell center and `picop_discharge_flux`/`picop_fresh_water_melt_rate`
  were zero everywhere. The full discharge flux is now deposited in the outflow's nearest
  floating cell(s) in that (sub-grid) case; resolved plumes keep the quadratic decay.
- Add `ocean.pico.temperature_as_thermal_forcing` (default `no`). When set to `yes`, PICO
  interprets the input `theta_ocean` field as ocean thermal forcing (temperature above the
  in-situ freezing point) and converts it to potential temperature, so ISMIP-style
  thermal-forcing datasets can be used with PICO/PICOP directly.
- Added PICOP (PICO + Plume) from Pelle et al (2019). Use `-ocean.models picop`.
- Fix a segfault when using the PICOP ocean model (`-ocean.models picop`): subglacial
  hydrology was not passed to the ocean model, so PICOP dereferenced an uninitialized
  `Inputs::hydrology` pointer when reading subglacial discharge. The `ocean::Inputs` fields
  now default to `nullptr` so a missing input is caught rather than causing undefined behavior.

- Add the ability to scale ice melt in `-surface pdd` and `-surface debm_simple` using a
  multiplicative factor representing the influence of a surface debris layer. To read this
  spatially-variable (but time-independent) factor from a file, set
  `surface.debris.ice_melt_scaling.file` to the name of the file containing
  `ice_melt_scaling_factor` (units: "1"). To read in `debris_thickness` (meters) and
  convert to the melt scaling factor using the equation (14) from Verhaegen and Huybrechts
  (2026), set `surface.debris.thickness.file`.

  Y. Verhaegen and P. Huybrechts, “Coupling Debris Transport to 3D Higher‐Order Ice Flow
  Dynamics to Model the Behavior and Climate Change Response of Debris‐Covered Glaciers,”
  Journal of Geophysical Research: Earth Surface, vol. 131, no. 5, May 2026, doi:
  10.1029/2025jf008748.

- Add three new calving mechanisms for ice cliff calving: `cliff_calving_shear` (calving
  parameterization based on shear failure of ice cliffs), `cliff_calving_tensile` (calving
  parameterization based on tensile failure of ice cliffs), and `linear_calving` (linear
  calving parameterization with linear dependence on cliff height). Use `-calving
  cliff_calving_shear`, `-calving cliff_calving_tensile`, or `-calving linear_calving` to
  enable these mechanisms. See the manual for details.

- Update the oldest supported PETSc version from 3.15 to 3.22. (PISM's code probably still
  works with PETSc 3.15 and newer, but testing with PETSc older than 3.22 requires Python
  older than 3.13 (Ubuntu 26.10 has Python 3.14).)

- With serial NetCDF output (`output.format` `netcdf3` or `netcdf4_serial`), a failure to
  read or write a variable now stops the run with an error message that names the
  variable and the file. Previously such a failure on rank 0 could leave the other ranks
  waiting forever, so the run hung without printing an error.

- Add configuration parameter `time.ignore_input_file` to simplify initialization when an
  input file contains time information incompatible with current modeling choices (e.g.
  uses a different calendar).
- Add a `terrain_shaded` insolation model to the `debm_simple` surface model; enable it by
  setting `surface.debm_simple.insolation_model` to `terrain_shaded`. This replaces the
  computation of the insolation-driven melt.

  Terrain horizon altitude angle and surface normal vector are computed using modeled ice
  surface elevation. The horizon altitude computation is controlled by parameters with the
  prefix `terrain_shaded_insolation.horizon.*`. To reduce computational cost it is
  recomputed every `terrain_shaded_insolation.update_interval` (default 10 years).

  Insolation reaching the surface is split into a direct-beam component (terrain-shaded)
  and an isotropic diffuse component reduced by the sky-view factor (slope-corrected
  Dozier & Frew, 1990); the diffuse share is `terrain_shaded_insolation.diffuse_fraction`.
  Setting it to zero reduces the model to pure direct beam.

  The `insolation` (daily-mean insolation reaching the surface (rate), in `W m-2`),
  `horizon`, and `sky_view_factor` diagnostics are available; `sky_view_factor` only when
  `terrain_shaded_insolation.diffuse_fraction` is positive. `horizon` uses its own
  dimension `azimuth` (radians, clockwise from north) with
  `terrain_shaded_insolation.horizon.n_directions` levels.
- Add an `ismip7` surface model that uses the gradients but not the anomalies, and adds
  runoff. It is exposed to Python as `PISM.SurfaceISMIP7`.
- `inverse.design.variable` accepts the pairs `tauc_hardav` and `hardav_tauc`: `pismi` then
  alternates between the two design variables in that order for `inverse.alternating_cycles`
  cycles (a pair always runs at least one), stopping early below
  `inverse.alternating_misfit_tol`. The four values `tauc`, `hardav`, `tauc_hardav` and
  `hardav_tauc` are thus interchangeable choices of one parameter, e.g. for an ensemble that
  samples the inversion strategy; the cycle count and the tolerance are ignored for a single
  variable. Alternation is no longer requested by a positive `inverse.alternating_cycles`
  alone: name the pair.
- Implement the Blatter hardness inversion (`pismi -stress_balance.model blatter
  -inverse.design.variable hardav`, short option `-inv_design`): `IP_BlatterHardavForwardProblem`
  now provides the volume design Jacobian (and
  its column-integrated transpose) for the vertically-averaged ice hardness, exploiting the
  linearity of the effective viscosity in `B`; the hardness is passed to the Blatter solver
  through `Inputs::averaged_hardness`. The design-variable-agnostic parts of the Blatter
  inverse forward problems (forward solve, surface extraction, adjoint solve) were moved
  to a shared base class `IP_BlatterForwardProblem`; the state Jacobian is now
  re-assembled at the converged solution before adjoint solves, and a failed forward
  solve during the minimization is reported to TAO instead of aborting the run. Added
  the missing configuration parameters `inverse.design.param_hardav_{scale,eps}` and
  `inverse.design.param_trunc_hardav0` (needed by any `hardav` inversion, SSA included),
  `examples/inverse/blatter_inverse_checks.py` (adjoint and finite-difference gradient
  checks) and a `-design hardav` mode in `examples/inverse/ismiphom_twin.py`.
- Make Blatter inversions robust to adjoint solver failures: the `approximate` adjoint
  now reuses the forward solver's multigrid KSP (the standalone GMRES + Jacobi solve
  could stall after hundreds of iterations on large 3D systems), a failed `exact` or
  `incomplete` adjoint solve falls back to it, and `pismi` recovers the last accepted
  iterate and writes the phase's results if TAO fails anyway.
- Add the configuration parameter `inverse.design.variable` (`tauc` or `hardav`, short
  option `-inv_design`) selecting the design variable of a `pismi` inversion.
- Wire up `inverse.alternating_cycles` in `pismi`: alternate `tauc` and `hardav`
  inversions (Blatter only) in one invocation, handing results between phases through the
  output file (`tauc`, `hardav`, `zeta_inv_<var>`, `hardav_prior`, per-phase iteration
  histories) with early stopping controlled by `inverse.alternating_misfit_tol` and
  restart support via `-inv_restart`. The Blatter `tauc` forward problem uses a `hardav`
  field as column-constant hardness when one is available.
- Add `stress_balance.averaged_hardness.enabled` (`-use_averaged_hardness`): forward runs
  with the Blatter stress balance use the prescribed vertically-averaged hardness `hardav`
  (e.g. from a `pismi` hardness or alternating inversion) instead of the enthalpy-derived
  hardness. `hardav` becomes a model state variable (read on restart, regriddable with
  `-input.regrid.vars hardav`, written to output); the `hardav` diagnostic reports it.
- Skip the units conversion when reading a variable whose units string in the file is
  identical to the internal one, and when reporting ranges with identical `units` and
  `output_units`. This makes it possible to read back fields whose units are not valid
  UDUNITS expressions, such as the ice hardness `hardav` ("Pa s^(1/n)").
- Re-run SWIG when a wrapped C++ header changes (`USE_SWIG_DEPENDENCIES`). Previously the
  generated Python bindings depended on the `.i` files only, so header edits could leave a
  stale `PISM.cpp` module in the build tree (e.g. Blatter-based classes wrapped as abstract,
  with no constructor).
- Make `pismi` abort the whole MPI job (via `MPI_Abort()`) when it hits a fatal error,
  instead of letting the exception unwind into the collective `MPI_Finalize()` called by
  petsc4py at interpreter shutdown. Previously a failure such as a missing `input.file`
  could deadlock the run under some MPI implementations, so a batch job kept its nodes
  until the wall-clock limit. The traceback is now printed once, by rank 0.
- Allow the Blatter stress balance to restart from SSA velocities: if `uvel_sigma` and
  `vvel_sigma` are not present in the input file but `u_ssa` and `v_ssa` are, use the
  (vertically constant) SSA velocity as a depth-independent initial guess.
- Allow the Blatter stress balance to use `uvel_sigma` and `vvel_sigma` from
  `-input.regrid.file` as a warm-start initial guess when bootstrapping (e.g. when moving
  to a finer grid). Previously these fields were silently ignored by the regrid loop and
  the Blatter solver always started from zero on bootstrap.
- Allow regridding 3D fields whose vertical coordinate is dimensionless (e.g. Blatter's
  `z_sigma`). `InputGridInfo` previously hard-coded "meters" for any Z dimension and
  failed with "cannot convert '1' to 'meters'" when reading sigma-coordinate fields.
- Fix `util/pism_plot_profiling` so it no longer fails with a `KeyError` on PETSc
  `-log_view` output that references events not declared in the file's preamble (e.g.
  `PetscBarrier`, `MatMult MF`). The file is now executed with auto-vivifying dictionaries
  instead of imported as a module.
- Install a `pismi` executable from a CMake build so the inverse modeling driver can be run
  as `pismi ...` regardless of whether PISM was installed via CMake or `pip install .`
  (previously a CMake install required `python -m PISM.pismi ...`).
- Fix a bug in the code implementing `energy.model` "none": it failed to preserve enthalpy
  set during initialization.
- Update PnetCDF version to 1.14.1 to support GCC 15 and newer.
- Add an Ubuntu-based container with MPICH (for testing)
- Split `docker/ubuntu-intel-oneapi` into `docker/pism` and `docker/pism/base` to avoid
  re-building all prerequisites every time we update the PISM container.
- Add support for regridding from tiny grids, i.e. grids too small to be distributed
  across `N` MPI processes (assuming that PISM was started using `mpiexec -n N pism ...`).
- Add `pism_ismip7_writer`: an asynchronous writer that splits "spatial" output files,
  writing one variable per file as requested by ISMIP7 and automatically interpolating
  onto an ISMIP7-Greenland grid.
- Add a top-level `pyproject.toml` so PISM can be built and installed via
  `pip install --no-build-isolation .` using scikit-build-core. This installs the
  `pism` CLI, `libpism`, and the `PISM` Python package into the active
  Python environment. The standalone `cmake -B build && cmake --install build` flow
  continues to work unchanged. `petsc4py`, `mpi4py`, NetCDF, FFTW, GSL, and PETSc must
  be available on the host before invoking pip; build isolation is disabled because
  `petsc4py` cannot be built from sdist without `PETSC_DIR`/`PETSC_ARCH` set.
- Fix a macOS import failure in the Python bindings ("initialization of `_cpp` did
  not return an extension module"). The SWIG extension is now linked against
  CMake's `Python3::Module` target instead of `${Python3_LIBRARIES}`, so it no longer
  links `libpython` directly. On macOS, both the interpreter and `libpython` contain
  `_PyRuntime`; under two-level namespaces, an extension bound to `libpython`
  resolved to the uninitialized copy and failed at import time.
- Scope the Clang-only `-fstandalone-debug` flag to C++ compilations only, so a
  mixed C/C++ toolchain (e.g., conda's GCC for C with Clang for C++) no longer
  fails to build C sources such as `calcalcs.c`.
- Caveat: pip's wheel-build path runs cmake --install into the staging area and
  then throws the staging away. The pism_config.nc and other configure-time files stay
  in the wheel-tag build dir, so most tests should still run — but tests that
  reference the install prefix (or hardcoded staging paths from the discarded
  CMAKE_INSTALL_PREFIX) may misbehave. If you want a clean ctest run that mirrors
  a developer build rather than a wheel build, do a separate plain-CMake configure
  into a fresh dir::

     cmake -S . -B build-dev -DPism_BUILD_PYTHON_BINDINGS=ON
     cmake --build build-dev -j
     ctest --test-dir build-dev

- To add CMake build options, pass --config-settings repeatedly::
    pip install --no-build-isolation . \
    -C cmake.define.Pism_USE_PROJ=ON \
    -C cmake.define.Pism_USE_YAC=ON

- Add a Huber-loss option for the inversion misfit functional, selectable with
  `-inv_state_func huber`. It penalizes velocity residuals quadratically below a
  threshold (`inverse.huber.delta`, default 100 m/year) and linearly above it, so
  isolated outliers in the observed velocity cannot dominate the descent direction.
  Implemented as `IPHuberMisfit2V` and wired into the TAO Tikhonov inversion path
  (`tikhonov_lmvm`, `tikhonov_blmvm`); it is not compatible with the Gauss-Newton
  SSA solver, which requires an inner-product functional.

- Remove the `siple` inverse-problems library and the SSA inversion methods that
  depended on it. `inverse.stress_balance.method` (`-inv_method`) no longer accepts
  `sd`, `nlcg`, or `ign`; use one of the Tikhonov methods (`tikhonov_lmvm`,
  `tikhonov_cg`, `tikhonov_blmvm`, `tikhonov_lcl`, `tikhonov_gn`) instead. The
  `site-packages/siple` tree, `PISM.invert.ssa_siple`, `PISM.invert.sipletools`, and the
  `Python:inversion:nlcg` regression test are gone, along with the options
  `-inv_monitor_adjoint`, `-inv_morozov_scale`, `-inv_ls_verbose`, and `-ign_theta`,
  which only applied to those methods.

- Fix processing of reference dates in time units of time-dependent inputs (climate
  forcing, etc). Before this change PISM incorrectly computed time offsets between times
  in an input file and PISM's internal time *if* PISM's calendar is different from the
  calendar in an input file. This resulted in a "shift" in time between intended time of a
  forcing and effective of a forcing.

- Fix `issue 594`_: `pism_async_writer` and `pism_ismip7_writer` hanging when the
  `netCDF4` package is built with parallel I/O support.

Changes from 2.3.0 to 2.3.1
===========================

- Fix a bug in `-energy none`: previous versions failed to preserve enthalpy set during
  initialization. Note: this bug did not affect runs using the `isothermal_glen` flow law.
- Fix one of regression tests for PICO (failed if PISM is built without PROJ).
- Improve the code initializing PETSc.
- Update the YAC version in the build script to 3.15.0.
- Attempt to fix tagging of Docker images uploaded to the GitHub Container Registry.

Changes since v2.2.3
====================

- Rename configuration parameters and command-line options related to reporting
  diagnostics (see `issue 509`_).

  Configuration parameters

  - Everything with the prefix `output.extra.` -> `output.spatial.`
  - Everything with the prefix `output.timeseries.` -> `output.scalar.`,
    except `output.timeseries.filename` -> `output.scalar.file`
  - `time_stepping.hit_extra_times` -> `time_stepping.hit_spatial_times`
  - `time_stepping.hit_ts_times` -> `time_stepping.hit_scalar_times`
  - `output.ISMIP6_extra_variables` -> `ISMIP6_spatial_variables`
  - `output.ISMIP6_ts_variables` -> `output.ISMIP6_scalar_variables`

  Command-line options:

  - `-extra_(append|file|times|vars|stop_missing|split)` ->
    `-spatial_(append|file|times|vars|stop_missing|split)`
  - `-ts_(append|file|times|vars)` -> `-scalar_(append|file|times|vars)`
  - `-extra_force_output_times` -> `-spatial_force_output_times`

  Using an old command-line option will make PISM stop with an error message.

- Implement asynchronous output to "snapshot" files and "spatial diagnostic" files
  (`-save_file ...` and `-spatial_file ...`). Requires PISM built with YAC and Python
  packages `netCDF4`, `yac` (Python bindings for YAC), `mpi4py` and NumPy.
- Implemented a more efficient algorithm for the solution of the Eikonal equation in PICO.
- Add the ability to read in inputs (e.g. climate forcing) on `longitude,latitude` grids,
  including rotated pole (`rlon,rlat`) grids.
- Automatically build and upload Docker containers for each new PISM release to the GitHub
  Container Registry (uses Intel's oneAPI compilers and Intel MPI; see
  `ghcr.io/pism/pism`).
- Remove dependency on the Python package `nose` because it is old and unmaintained. Now
  we use Python's built-in `unittest` to set up Python-based regression tests.
- Spatially-variable diagnostic `diffusivity`: at a grid point (`i,j`) report
  `max(D(i,j,0), D(i, j, 1))`, i.e. maximum over staggered grid locations just to the east
  and just to the north of the grid point (`i,j`). Previous versions averaged the SIA
  diffusivity from all adjacent icy locations, which makes it impossible to see the value
  of the maximum SIA diffusivity used to choose the time step length.
- Add configuration parameter `output.experiment_id`: if set to a string, PISM adds an
  extra dimension (length 1) to output files. This makes it possible to open several
  output files (e.g. different ensemble members) at once using `xarray`'s
  `xarray.open_mfdataset()`. (Note: this feature needs further testing to ensure that
  PISM's way of doing this is compatible with other tools. Implementation details are
  likely to change in the near future.)
- Save the JSON string encoding PISM's configuration parameters to the `pism_config`
  variable in output files. This makes it easier to look up configuration parameter values
  in output files opened using `xarray.open_mfdataset()`.
- Write run info (`wall_clock_time`, `step_counter`, `model_years_per_processor_hour`) to
  time-dependent variables instead of using attributes of the `run_stats` variable.
- Fix a bug in the steady state hydrology model: we need to save the time of the last
  update of the estimate of the water flux Q to a time-dependent variable.
- Fix `issue 568`_ (crash when reading isochrone deposition times)
- Fix `issue 569`_ (improper handling of calving front B.C. at domain boundaries)
- Require CMake 3.20 or newer.
- Require PETSc 3.15 or newer.
- Require NetCDF 4.7 or newer instead of 4.4 or newer.
- Require YAC 3.14.0 or newer.


Changes since v2.2.0
====================

- Fixed a minor bug: EISMINT II simplified geometry experiments should use the "cold"
  (temperature-based) energy conservation model. In PISM 2.2.0 the EISMINT II default of
  `energy.model` was mistakenly set to "none", i.e. isothermal mode without energy
  conservation.

  To get correct behavior with PISM 2.2.0 run `pism -energy cold -eisII ...` instead of
  `pism -eisII ...`.


Changes since v2.1
==================

- Rename the `pismr` executable to `pism`.
- Remove the `pismv` executable. Use `pism -test X` to run a verification test `X`.
- Use `pkg-config` to look for all the dependencies that support it.
- Add the CMake flag `Pism_PKG_CONFIG_STATIC` to tell CMake to use the `--static` flag
  when using `pkg-config`. See `issue 529`_.
- Add `VERSION` to ensure that tarballs with PISM's sources (e.g. archived by Zenodo)
  contain appropriate version info.
- Update some examples in `examples/marine`.
- Fix an bug reported by Ken Mankoff: scripts in `examples/antarctica/` required PISM
  built with PROJ.
- Add a section about citing PISM to the manual; remove redundant and possibly
  inconsistent recommendations elsewhere in PISM's docs.
- Add a section about publishing PISM results to the manual. This section covers archiving
  the code, model inputs and outputs, etc.
- Add the configuration parameter `energy.model` (choices: `none`, `cold`, `enthalpy`);
  remove `energy.enabled` and `energy.temperature_based`.
- All bed deformation models use the load averaged over the duration of the (usually long)
  bed deformation time step (see `issue 525`_). This requires saving the time integral of
  the load since the last bed deformation update (variable `bed_def_load_accumulator` and
  the time of the last update `time_bed_deformation`) as a part of the model state and
  reading them when re-starting the model. Rename `bed_deformation.lc.update_interval` to
  `bed_deformation.update_interval` since now *all* bed deformation models use this
  parameter. Add a new diagnostic variable: `bed_def_load`, the load used during the last
  bed deformation update.
- Replace the serial connected component labeling algorithm with a parallel version (see
  `pull request 547`_ for details). This should improve strong scaling of the ocean model
  PICO and (less noticeably) of some other PISM components.
- Require CMake 3.16 or newer.
- Support the current PETSc version (3.22).
- Update the oldest supported PETSc version from 3.7 to 3.11. (PISM's code still works
  with PETSc 3.7 and newer, but testing with PETSc older than 3.11 requires Python 2.7.x,
  which is no longer supported.)
- Refactor the SSAFD solver, adding the ability to use PETSc's infrastructure to manage
  Picard iterations (and even use Newton iterations with a finite difference approximation
  of the Jacobian computed using coloring). Unfortunately this approach appears to be more
  fragile than the old one, so the default solver implementation remains the same. On the
  plus side, we get the ability to compute and save the SSAFD residual, which may help one
  analyze the quality of a velocity approximation produced by the SSAFD solver.
- Create a Debian (Ubuntu) PISM package. This work required a number of changes to follow
  best practices when installing software in a standard location. For example: all
  executables and scripts installed in the `bin` sub-directory of PISM's installation
  location start with "`pism_`" to make it easier to recognize ones that belong to PISM,
  especially when using a `.deb` package to install it.
- Add a configuration flag `stress_balance.ssa.fd.upstream_surface_slope_approximation`.
  If "yes" (the default), use the first order "upstream" (more accurately: "uphill")
  biased FD approximation. This reduces oscillations of velocity approximations produced
  by SSAFD in areas where the surface slope is large (e.g. near the grounding line).
- Add a new diagnostic quantity: `ice_mass_transport_across_grounding_line` (in
  `Gt/year`). This quantity is similar to the 2D `grounding_line_flux`, but designed to be
  easily comparable to `tendency_of_ice_mass_due_to_discharge` and similar.
- Use "kelvin" (lowercase "k") in all temperature units and implement other similar
  changes to make PISM output files compatible with conventions used by `xarray`.
- Add flexible re-projection and interpolation (including conservative interpolation)
  using YAC_. This work makes it possible to set up a PISM simulation using a grid in one
  projection and read inputs from NetCDF files that use *different* grids and projections
  (with some limitations). This should reduce the amount of pre-processing needed to use
  bed topography data sets (such as BedMachine), regional climate model outputs, etc.
- Improve support for coordinate reference system specification following Climate and
  Forecasting conventions.
- Add the configuration parameter `grid.file` and remove options `-x_range`, `-y_range`
  and `-refinement_factor`. The parameter `grid.file` specifies the *grid definition file*
  used to set the coordinate reference system plus default domain and grid sizes. See the
  manual for details.
- Add configuration parameters `grid.dx` and `grid.dy` (command line options `-dx` and
  `-dy`). These parameters allow users to set the domain size and location (using the
  input file, `grid.file` or `grid.Lx` and `grid.Ly`) and then select the grid resolution
  to use on this domain. Note that `grid.dx` and `grid.dy` are in meters, but PISM will
  automatically convert to meters from units specified using command line options, e.g.
  `-dx 5km`. Domain half widths `Lx` and `Ly` are re-computed to ensure that PISM uses
  exactly the requested grid resolution (this may slightly reduce the domain size compared
  to `Lx` and `Ly` provided by the user).
- Remove support for NCAR's ParallelIO library since (as far as we know) no one uses it.
- Fix a bug (reported by Isabel Schwermer) in the insolation parameterization used by the
  "paleo" mode of dEBM-simple (1: the old code used the wrong perihelion longitude
  definition; 2: the solar declination formula contained a typo).

Changes since v2.0.7
====================

- Implement the diurnal energy balance model dEBM-simple (see M. Zeitz, R. Reese, J.
  Beckmann, U. Krebs-Kanzow, and R. Winkelmann, "Impact of the melt-albedo feedback on the
  future evolution of the Greenland Ice Sheet with PISM-dEBM-simple," The Cryosphere, vol.
  15, no. 12, pp. 5739-5764, Dec. 2021, doi: 10.5194/tc-15-5739-2021.)
- Implement the isochronal layer tracing scheme (see A. Born and A. Robinson, "Modeling
  the Greenland englacial stratigraphy," The Cryosphere, vol. 15, no. 9, pp. 4539-4556,
  2021, doi: 10.5194/tc-15-4539-2021.)
- Support 2D precipitation offsets in `-atmosphere ...,delta_P`. If the input file set
  using `atmosphere.delta_P.file` contains a scalar time series `delta_P`, use that as a
  time-dependent constant-in-space forcing. If the input file contains a 2D variable
  `delta_P`, use that as a time-and-space-dependent forcing.
- Support 2D air temperature offsets in `-atmosphere ...,delta_T`. If the input file set
  using `atmosphere.delta_T.file` contains a scalar time series `delta_T`, use that as a
  time-dependent constant-in-space forcing. If the input file contains a 2D variable
  `delta_T`, use that as a time-and-space-dependent forcing.
- Refactor utility classes used to store 2D and 3D arrays.
- Fix documentation of `...till_effective_fraction_overburden`.
- Use `realpath()` to resolve relative file names. Now configuration parameters ending in
  `.file`, when saved to output files and in PISM output to `stdout`, contain *absolute*
  file names. This will make it easier to reproduce runs based on an output file.
- Support checkpointing the HTCondor way (see commit 3740c41df).
- Use `-list_diagnostics all` to print the list of all diagnostics, `-list_diagnostics
  spatial` for 2D and 3D variables, and `-list_diagnostics scalar` for scalar time series.
- Support piecewise-constant temporal interpolation of near-surface air temperatures in
  `-atmosphere given`: set `atmosphere.given.air_temperature_interpolation` to
  `piecewise_constant`.
- Extrapolate sliding velocities computed by the SSAFD solver to improve the initial guess
  used when the ice front advances (set
  :config:`stress_balance.ssa.fd.extrapolate_at_margins` to `false` to disable).
- Fix a bug reported by Christian Rodehacke: calving mechanisms should not remove ice at
  ice fronts adjacent to isolated patches of ice-free water (see issue #521).
- Implement UNO2, UNO3 and a couple of related transport methods (not used, but available
  for future use; see J.-G. Li, "Upstream Nonoscillatory Advection Schemes," Monthly
  Weather Review, vol. 136, no. 12, pp. 4709-4729, Dec. 2008, doi:
  10.1175/2008mwr2451.1.).
- Add diagnostics `tendency_of_ice_{amount,mass}_due_to_frontal_melt` and
  `tendency_of_ice_{amount,mass}_due_to_forced_retreat`. Rename diagnostic
  `max_sliding_vel` to `max_horizontal_vel`.
- Generate `pism.pc` and `pismicebin.pc` for use with `pkg-config`. This will make it
  easier to use PISM as a library (to couple to a GCM, for example).
- PISM's build system uses `pkg-config` to look for some of the required libraries.
- Add the ability to use ocean model components implemented in Python.
- Add CITATION.cff to properly acknowledge all contributions and to make it easier to cite
  PISM.

Changes since v1.2
==================

- The three-equation ocean model `-ocean th` uses constant salinity (see
  `constants.sea_water.salinity`) if `salinity_ocean` is not present in the forcing file.
- `fill_missing_petsc.py` uses homogeneous Neumann BC at domain boundaries.
- Support 2D precipitation scaling in `-atmosphere ...,frac_P`. If the input file set
  using `atmosphere.frac_P.file` contains a scalar time series `frac_P`, use that as a
  time-dependent constant-in-space forcing. If the input file contains a 2D variable
  `frac_P`, use that as a time-and-space-dependent forcing.
- Add a new `output.format` value: `netcdf4_serial` and `output.compression_level`. Use
  `-o_format netcdf4_serial -output.compression_level N` (`N` between 1 and 9) to write
  compressed NetCDF from rank 0.
- Support writing compressed NetCDF in parallel with NetCDF 4.7.4 or newer and HDF5 1.10.3
  or newer. Set `output.compression_level` to enable compression.
- Stop with an error message if some values of a variable read from a file match the
  `_FillValue` attribute (PISM expects input files to contain data at all grid points
  within the domain).
- Add optional arguments `time_units` and `calendar` to `PISM.util.prepare_output()` in
  the Python bindings.
- Add surface elevation smoothing to the orographic precipitation model. High-frequency
  modes in the surface elevation that can develop in runs with evolving ice geometry
  (consider grounded ice margins) may cause oscillations in the computed precipitation
  field (probably due to the Gibbs phenomenon). These oscillations may result in an even
  rougher topography, triggering a feedback loop polluting model results. Set
  `atmosphere.orographic_precipitation.smoothing_standard_deviation` (in meters)
  to smooth the ice surface elevation to reduce this effect.
- Add `sea_level.constant.value`. This sets the default sea level elevation used with
  `-sea_level constant`.
- Remove `ocean.always_grounded`. Set `sea_level.constant.value` to a large negative value
  to ensure that all ice is grounded.
- Remove `ocean.melange_back_pressure_fraction`: it is no longer needed.
- Add a new ocean modifier: `-ocean ...,delta_MBP`. This component reads scalar
  time-dependent melange pressure offsets (units: Pa) and uses them in the calving front
  boundary condition for the SSA.
- The new `-bed_def given` class reads in a prescribed bed deformation history from a file
  (e.g. from a solid-Earth model) relative to a (high-resolution) reference topography,
  indicated by configuration parameter `bed_deformation.given.file` and
  `bed_deformation.given.reference_file`, respectively.
- Implemented regularized Coulomb sliding as in Zoet & Iverson, 2020, A slip law for
  glaciers on deformable beds, equation 3.
- Implement a FEM solver for the first order approximation of the Stokes equations due to
  Blatter (1995). This solver supports multigrid preconditioners (see Brown et al 2013)
  and includes 5 verification test based on manufactured solutions.
- Implement experiments A,B,C,D,E from the ISMIP-HOM intercomparison.
- Adjust PICO ocean input average across covered basins, in which the ice shelf has
  in fact a connection to the ocean. Large ice shelves, that cover across two basins,
  that do not share an ocean boundary, are split into two separate ice shelf instances
- Implement scaling of calving rates using a time-dependent factor. Set
  `calving.rate_scaling.file` to the name of the file containing `frac_calving_rate`
  (units: "1").
- Add the new command-line option `-refinement_factor N`. Use this to select a regional
  modeling domain using `-x_range ... -y_range ...`, then use a grid that is `N` times
  finer.
- Fix a bug in the code managing time step restrictions (this affected the last time step
  of runs using `-skip` and runs with `-skip` in which `-max_dt` is active).
- Add support for automatic unit conversion in command-line options. If an option argument
  is a number PISM assumes that it uses PISM's internal units. If it is a number followed
  by a units string recognized by UDUNITS it is automatically converter to PISM's internal
  units. For example, the following are equivalent: `-Lz 1000`, `-Lz 1000m`, `-Lz 1km`.
- Command-line options `-y`, `-ys`, `-ye`, `-max_dt` and corresponding configuration
  parameters use units of `365 days` instead of `years`. The latter has the meaning of the
  mean tropical year, i.e. the constant used to convert from `1/s` to `1/year`. Use `-y
  1000years`, etc to reproduce the old behavior.
- Add a new parameter: `time_stepping.resolution`. PISM rounds time step lengths *down* to
  a multiple of this number (default: 1 second). This reduces the influence of rounding
  errors on time step lengths. See `issue 407`_.
- Remove the `pisms` executable. Run `pismr -eisII X` to run EISMINT-II test `X`.
- Ice thickness threshold read in from `calving.thickness_calving.file` can be both space-
  and time-dependent.
- Now PISM stops with an error message if time-dependent forcing data read from a file do
  not span the whole length of a simulation. Set `input.forcing.time_extrapolation` to
  "true" to disable this check.
- Remove the configuration parameter `input.forcing.evaluations_per_year`. Now
  the code evaluates *exact* values of time averages of time-dependent forcing inputs.
- Major improvement in the handling of time-dependent forcing. A file containing periodic
  forcing has to contain *exactly* one period. The start and the length of the period are
  derived from time bounds read from this file. This makes it easier to use periodic
  forcing and adds supports for arbitrary period lengths. See the manual section about
  time-dependent inputs.
- All time-dependent forcing files have to contain time bounds.
- Now PISM always respects the reference date in input files.
- Rename NetCDF variables `bc_mask` to `vel_bc_mask` and `u_ssa_bc` and `v_ssa_bc` to
  `u_bc` and `v_bc`.
- Add a new NetCDF variable `thk_bc_mask` prescribing locations where the ice thickness is
  kept fixed. This mask is combined with `vel_bc_mask`: we keep ice thickness fixed at all
  the locations where the sliding (usually SSA) velocity is fixed.
- Implement the fracture density growth parameterization due to Borstad et al
  (equation 4 in http://doi.org/10.1002/2015GL067365). Code contributed by T. Albrecht).
- Assume that in the "ocean" areas the till at the base is saturated with water, i.e. the
  till water amount is equal to `hydrology.tillwat_max`. This change should improve
  grounding line movement and make the basal yield stress modification turned on with
  `basal_yield_stress.slippery_grounding_lines` unnecessary.
- Fix the approximation of the driving stress at floating ice margins. (This fix was
  contributed by Ronja Reese and Torsten Albrecht.)
- Implement a mechanism for "optimizing" the till friction angle used by the Mohr-Coulomb
  yield stress model. The implementation is based on the code contributed by T. Albrecht.
- Add `atmosphere.elevation_change.precipitation.temp_lapse_rate` to the `-atmosphere
  ...,elevation_change` modifier. Now this parameter is used to compute the temperature
  change `dT` used to scale precipitation by a factor `exp(C * dT)` with `C =
  atmosphere.precip_exponential_factor_for_temperature`. We need a separate temperature
  lapse rate parameter to be able to use this modifier with atmosphere models that include
  an elevation-dependent near-surface air temperature parameterizations, e.g. `-atmosphere
  pik,elevation_change`.
- Improve the approximation of the grounding line flux (scalar and 2D diagnostics
  `grounding_line_flux`): the flux *through* the grounding line should be zero if its
  direction is parallel to the grounding line. Unfortunately this is impossible to achieve
  for an arbitrary grounding line shape if the grounding line is approximated by a mask on
  a uniform grid (as in PISM). This change improves the approximation for some
  combinations of grounding line shapes and grid resolutions. (This issue was reported by
  Ronja Reese.)

Changes from v1.2.1 to v1.2.2
=============================

- Use `time.time()` instead of `time.clock()` in `examples/python/ssa_forward.py`
  (contributed by Moritz Kreuzer).
- von Mises calving is applied at both floating and grounded ice fronts.
- Update the list of Debian (Ubuntu) packages in the installation manual.
- Use "python3" instead of "python" in all Python scripts. This is needed
  to support Ubuntu 20.04, for example.
- Support Clang 10.0 and GCC 9.3.
- Formally require PROJ 6.0 or newer. PISM v1.2 required PROJ 5.0 or later, but it turns
  out that there are significant differences between PROJ 5.x and 6.x that make supporting
  both version too complicated.
- Fix `issue 462`_ (asymmetric `gl_mask` even though ice geometry is symmetric).
- Update the minimal NetCDF version required by PISM (4.4 instead of 4.1).

Changes from v1.2 to v1.2.1
===========================

- Use better notation for different lapse rates in the manual.
- Fix bugs in the fracture density code and a related scrips.
- Fix the orographic precipitation model.
- Continue after warning about missing "units" in an input file
- Stop if `-ocean_kill_file` is set.
- Update all scripts that used `-ocean_kill_file` and use `-front_retreat_file` instead.
- Improve regression tests.
- Remove some old or unused code.
- Fix #454 (PICO initialization fails with dummy values).
- Use high yield stress in all ice-free areas (see #456).
- Set stress_balance.ssa.fd.max_speed to about the speed of light. See #455. The default
  value of this parameter should be high enough to disable this mechanism.

Changes from v1.1 to v1.2
=========================

Front retreat
^^^^^^^^^^^^^

- Implement the ISMIP6 front retreat parameterization. Reads a time-dependent ice extent
  mask (variable name: `land_ice_area_fraction_retreat`) from a file specified using the
  configuration parameter `geometry.front_retreat.prescribed.file`. This mechanism
  replaces the old "`ocean_kill`" calving code.
- Rename configuration parameters controlling front retreat because they are not
  calving-specific (`calving.front_retreat.use_cfl` to `geometry.front_retreat.use_cfl`
  and `calving.front_retreat.wrap_around` to `geometry.front_retreat.wrap_around`).
  Corresponding command-line options are renamed to `-front_retreat_cfl` and
  `-front_retreat_wrap_around`.
- Implement 3 frontal melt models: constant in time and space (`constant`), reading
  frontal melt from a file (`given`), and using time- and space-dependent thermal ocean
  forcing and modeled subglacial water flux in an implementation of the frontal melt
  parameterization in Rignot et al 2016 (`routing`).
- Now PISM combines retreat rates due to calving (eigen-calving and von Mises calving) and
  a frontal melt parameterizations before using these to update ice geometry. This
  simplifies and fixes the implementation of `geometry.front_retreat.use_cfl`.
- Add a configuration parameter `frontal_melt.include_floating_ice`: `true` means "apply
  computed frontal melt rates at *both* grounded and floating ice margins", `false` means
  "apply computed frontal melt rates at grounded margins only."

Subglacial hydrology
^^^^^^^^^^^^^^^^^^^^

- Add a new subglacial hydrology model `steady`. It adds an approximation of the
  subglacial water flux to the `null` model. This approximation uses the assumption that
  the subglacial water system instantaneously reaches the steady state after a change in
  the water input rate from the surface or a change in ice geometry. At high grid
  resolutions (~1km and higher) this is likely to be cheaper than using the `routing`
  model to obtain the flux needed by the frontal melt parameterization (above). Note that
  *this is a different model* and so when switching to it *re-tuning of the frontal melt
  parameterization will be necessary*.
- Variable `water_input_rate` containing water input rate for hydrology models (see
  `hydrology.surface_input.file`) uses units of "kg m-2 s-1" instead of "m s-1".
- Rename `hydrology.surface_input_file` to `hydrology.surface_input.file`. Also, add
  `hydrology.surface_input.period` and `hydrology.surface_input.reference_year` to support
  periodic water input rates.
- Add the ability to pass surface runoff modeled by PISM to a subglacial hydrology model
  (see `hydrology.surface_input_from_runoff`).
- Add a configuration parameter `hydrology.routing.include_floating_ice` to allow routing
  of subglacial water under floating ice. This may be appropriate when an outlet glacier
  has a small floating tongue. This also produces an extension of
  `subglacial_water_flux_mag` to floating areas, which is needed to model frontal melt
  using the `routing` model (see above).
- Add a configuration parameter `hydrology.add_water_input_to_till_storage`
  (default: yes). If "yes", surface water input is added to till storage which (if it
  overflows) then contributes to the amount of transportable subglacial water. If "no",
  surface water input directly contributes to the amount of transportable water, bypassing
  till storage. Basal melt rate always contributes to the amount of water stored in the
  till.

Surface, atmosphere, ocean forcing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Use linear interpolation in time for 2D time-dependent forcings that are interpreted as
  "snapshots" of a quantity. For example: ice surface temperature is interpreted as a
  snapshot while climatic mass balance is interpreted as a time-average over a specified
  interval. (Flux forcing fields such as the SMB are interpreted as piecewise-constant in
  time to simplify mass and flux accounting.) In particular, this change ensures that the
  2D sea level forcing results in a smoothly changing sea level.
- Fix units of the precipitation lapse rate (`(kg m-2/year)/km` instead of `(m/year)/km`).
- PISM uses configuration parameters to select surface, atmosphere, ocean, sea level, and
  frontal melt models. See `surface.models`, `atmosphere.models`, `ocean.models`,
  `sea_level.models`, and `frontal_melt.models`.
- Implement orographic precipitation following Smith and Barstad, *A linear theory of
  orographic precipitation*, 2004.
- Add regression tests for most of PISM's `surface`, `atmosphere`, `ocean`, and
  `sea_level` components.
- Rename `ocean.constant.melange_back_pressure_fraction` to
  `ocean.melange_back_pressure_fraction` and document its interaction with `-ocean
  ...,frac_MBP`.
- Rename `-atmosphere paleo_precip` to `precip_scaling`. Precipitation scaling using air
  temperature offsets is useful in other contexts, not just paleo-climate runs.
- Rename `-atmosphere lapse_rate` to `elevation_change`. This modifier includes
  adjustments that depend on the change in surface elevation but are *not* lapse rates.
- Rename `atmosphere.elevation_change.precipitation_lapse_rate` to
  `atmosphere.elevation_change.precipitation.lapse_rate` ("." instead of "_").
- Add `atmosphere.elevation_change.precipitation.method` (option `-precip_adjustment`).

  Set it to "scale" to use scaling with `exp(C * dT)`, where

  `C = atmosphere.precip_exponential_factor_for_temperature`

  and `dT` is computed using provided reference surface elevation and
  `atmosphere.elevation_change.temperature_lapse_rate`.

  Set it to "shift" to use `atmosphere.elevation_change.precipitation.lapse_rate` instead.
- Rename `-surface lapse_rate` to `-surface elevation_change`: now this modifier includes
  an adjustment that is not a lapse rate. Also, rename all related configuration
  parameters.
- Add a configuration parameter `surface.elevation_change.smb.method`: "scale" to use the
  exponential factor (see `surface.elevation_change.smb.exp_factor`); "shift" to use the
  lapse rate (see `surface.elevation_change.smb.lapse_rate`).
- Add `surface.elevation_change.smb.exp_factor`:

  `SMB = SMB_input * exp(C * dT),`

  where `C = surface.elevation_change.smb.exp_factor` and `dT` is the change in surface
  temperature computed using `surface.elevation_change.temperature_lapse_rate`.

Calving
^^^^^^^

- Add configuration parameters `calving.vonmises_calving.use_custom_flow_law`,
  `calving.vonmises_calving.flow_law`, and `calving.vonmises_calving.Glen_exponent`. This
  makes it possible to use a different flow law (and so a different Glen exponent) in the
  stress balance model and the tensile von Mises stress computation.

Energy balance
^^^^^^^^^^^^^^

- Switch to an unconditionally-stable method for the approximation of the heat equation in
  columns of the bedrock thermal layer (backward Euler time discretization instead of
  explicit time stepping).
- Add a configuration parameter `energy.bedrock_thermal.file`. Use this to specify a
  separate file containing the geothermal flux field (`bheatflx`). Leave it empty to read
  `bheatflx` from the input file (`-i` and `input.file`).

Bed deformation
^^^^^^^^^^^^^^^

- Fix the implementation of the elastic part of the Lingle-Clark bed deformation model.
  See `issue 424`_. To update this model we need to compute the discrete convolution of
  the current load with the load response matrix (the discrete equivalent of computing the
  convolution of the load with the Green's function).

  The load response matrix itself is approximated using quadrature and a one-dimensional
  interpolant for the tabulated Green's function.

  The old code used a "naive" implementation of the discrete convolution which was *both*
  slow and broken. The new implementation uses FFT to compute the discrete convolution,
  making it faster and (surprisingly) easier to implement.

  PISM now includes a regression test covering this. Unfortunately we don't have an exact
  solution to compare to, so the best we can do is this: a) compare PISM's FFT-based
  convolution to `scipy.signal.fftconvolve()` and b) compare PISM's load response matrix
  to an independent implementation using `scipy.integrate.dblquad()` (instead of
  `adapt_integrate()` by Steven G. Johnson).
- The configuration parameter `bed_deformation.lc.elastic_model` is set to "on" by
  default. This means that now `-bed_def lc` enables *both* the elastic and the viscous
  part of the Lingle-Clark model. In previous PISM versions `-bed_def lc` turned on the
  viscous part of the model and an extra command-line option (`-bed_def_lc_elastic_model`)
  was required to turn on the elastic part.
- Rename `bed_deformation.update_interval` to `bed_deformation.lc.update_interval` and fix
  its interpretation: before this change both bed deformation models (point-wise isostasy
  and the Lingle-Clark model) updated *not more often than* every
  `bed_deformation.update_interval` years. This lead to issues with stopped and re-started
  simulations (see `issue 422`_). Now the point-wise isostasy model is updated every time
  step (its computational cost is negligible) and the Lingle-Clark model is updated
  *exactly* every `bed_deformation.lc.update_interval` years, limiting PISM's time step
  length.

Regional modeling
^^^^^^^^^^^^^^^^^

- Improve handling of domain edges in regional simulations.
- Fix PISM's `-regional` runs: disable ice flow, surface mass balance, and basal mass
  balance effects on ice geometry in "no model" areas.

Stress balance
^^^^^^^^^^^^^^

- Improve PISM's handling of ice margins at locations where an icy cell is next to an
  ice-free cell that has surface elevation exceeding the surface elevation of ice (valley
  glaciers, fjords, nunataks). Here we have to use one-sided finite differences to avoid
  the influence of the surface elevation at ice-free locations on the estimate of the
  driving stress. In the SSAFD code we also prescribe drag along the margin (see
  `basal_resistance.beta_lateral_margin`) and a stress boundary condition assuming that at
  these locations ice is in hydrostatic equilibrium with the rock next to it. In other
  words, this boundary condition is the same as the calving front BC, but with a zero
  pressure difference.
- Rename command-line options `-ssa_rtol` to `-ssafd_picard_rtol` and `-ssa_maxi` to
  `-ssafd_picard_maxi` to make it clear that they control Picard iterations.

Basal strength
^^^^^^^^^^^^^^

- Add the ability to use space- and time-dependent `delta` (minimum effective pressure on
  till as a fraction of overburden pressure) in the Mohr-Coulomb basal yield stress
  parameterization.
- Yield stress models can be time-dependent.
- Implement "regional" versions of all yield stress models (both Mohr-Coulomb and
  constant). Previous versions did not support constant yield stress in regional model
  configurations.

Diagnostics
^^^^^^^^^^^

- Add configuration parameters `output.ISMIP6` (follow ISMIP6 conventions),
  `output.use_MKS` (save output variables in MKS units), `output.ISMIP6_extra_variables`
  (list of fields to report when `-extra_vars ismip6` is given), and
  `output.ISMIP6_ts_variables` (list of scalar time series to report when `-ts_vars
  ismip6` is given). When `output.ISMIP6` is set PISM saves spatially-variable diagnostics
  at the beginning of the run (if requested).
- Bug fix: ensure that land ice area fraction (diagnostic variable `sftgif`) never
  exceeds 1.
- Add the `hydraulic_potential` diagnostic to `routing` and `distributed` subglacial
  hydrology models.
- Fix an unreported bug in the computation of the `flux` diagnostic. This bug affected
  PISM's diagnostic variables `flux`, `velbar`, `velbar_mag`, and `vonmises_stress` (which
  uses `velbar`).

  It did *not* affect ice dynamics.
- Implement 2D and scalar grounding line flux diagnostics `grounding_line_flux`. See
  `issue 300`_.
- Rename `ocean_pressure_difference` to `ice_margin_pressure_difference`.

Input and output
^^^^^^^^^^^^^^^^

- Add a configuration flag `output.extra.stop_missing` (default: yes). Set this flag to
  "no" to make PISM warn about `-extra_vars` diagnostics that are requested but not
  available instead of stopping with an error message.
- Remove `output.variable_order`. Now PISM always uses `y,x,z` in output files.
- Allow using NCAR's ParallelIO library to write output files. If ParallelIO is compiled
  with parallel NetCDF-4 and PnetCDF libraries, this adds four new choices for
  `output.format`: `pio_pnetcdf` (parallel, using the CDF5 version of the NetCDF format),
  `pio_netcdf4p` (parallel, using the HDF5-based NetCDF format), `pio_netcdf4c` (serial,
  HDF5-based compressed NetCDF-4 format), `pio_netcdf` (serial).
- Fix `issue 327`_: now PISM uses mid-points of reporting intervals when saving to the
  `-extra_file`. This makes PISM's output files easier to process using CDO.

Other
^^^^^

- Provide better error messages when trying to read in a 2D field but the input file
  contains a 3D variable (or trying to read a 3D field but the input contains a 2D
  variable).
- Provide better error messages when trying to allocate more than 10000 records of a
  forcing field.
- PISM supports CMake 3.1 again (v1.1 required CMake 3.13 for no good reason).
- Use `pism/pism_config.hh` and `pism_config.cc` that are generated by CMake to include
  build information in the binary. This should take care of `issue 405`_.
- PISM uses the new (v5.x) PROJ API, so PROJ 5.0 or later is required to compute
  longitude-latitude grid coordinates and cell bounds. (Tested using PROJ v5.2.0 and
  v6.1.1.)
- Add contributing guidelines to the User's Manual.

Changes from v1.1.3 to v1.1.4
=============================

- PISM can be built with PROJ v6. (We define `ACCEPT_USE_OF_DEPRECATED_PROJ_API_H`. This
  workaround will break once PROJ drops the deprecated API completely. See `issue 409`_.)
- Fix a minor bug in the `routing` hydrology model (improper indexing in the code
  computing hydraulic conductivity).

Changes from v1.1.2 to v1.1.3
=============================

- Minor fixes of PISM's documentation.
- Fix an unreported bug in the computation of the `flux` diagnostic. This bug affected
  PISM's diagnostic variables `flux`, `velbar`, `velbar_mag`, and `vonmises_stress` (which
  uses `velbar`).

  It did *not* affect ice dynamics.

Changes from v1.1.1 to v1.1.2
=============================

- Fix an unreported bug in `-surface ...,forcing`: PISM was ignoring the time step
  restriction associated with this mechanism; large `surface.force_to_thickness.alpha`
  could lead to uncontrolled growth of ice thickness.
- Update the `-atmosphere pik` temperature parameterization for compatibility with paleo
  simulations by Albrecht et al.
- Switch to an unconditionally-stable method for the approximation of the heat equation in
  columns of the bedrock thermal layer (backward Euler time discretization instead of
  explicit time stepping).

Changes from v1.1 to v1.1.1
===========================

- PISM supports CMake 3.1 again (v1.1 required CMake 3.13 for no good reason).
- Fix PISM's `-regional` runs: disable ice flow, surface mass balance, and basal mass
  balance effects on ice geometry in "no model" areas.

Changes from v1.0 to v1.1
=========================

- PISM no longer attempts to use projection information to compute cell areas. This change
  was prompted by better mass accounting: it is now clear that using numerical methods
  designed for a uniform grid forces us to treat cells are equal in area. We may address
  this issue later but do not have the resources to work on this topic in the near future.
  Please use an equal-area projection for your simulations if distortions caused by
  working in a projected coordinate system are a concern.
- Add 5 more parameterizations of near-surface air temperature to `-atmosphere pik`.
- PISM stops with an error message if the name of a parameter in a `-config_override` file
  does not match any of the known PISM parameters.
- Fix `issue 375`_ (could not use `-config_override` to control the
  bed-elevation-dependent parameterization of the till friction angle).
- PISM stops with an error message if the diffusivity of the SIA flow exceeds a given
  threshold (see `stress_balance.sia.max_diffusivity`). Extremely high SIA diffusivities
  often mean that the setup is not "shallow enough"; in a situation like this it might
  make sense to re-evaluate model parameters before proceeding. (A short "smoothing" run
  might be helpful, too, if high diffusivities occur at the beginning of a simulation
  using ice thickness or bed topography not computed by PISM.)
- The SIA stress balance model limits computed diffusivity at
  `stress_balance.sia.max_diffusivity` if
  `stress_balance.sia.limit_diffusivity` is set. This makes it
  possible to speed up simulations in which high diffusivities at a
  few isolated grid points force PISM to take very short time steps.
  *This implies sacrificing accuracy at these grid points. Use with
  caution!*
- The SSAFD solver limits ice speed at a threshold specified by
  `stress_balance.ssa.fd.max_speed`. This may be useful when the computed sliding speed is
  abnormally high at a few isolated grid points, reducing the length of time steps PISM
  can take. Capping ice speed makes it possible to ignore troublesome locations and speed
  up some simulations. The default (500 km/year) is set high enough to deactivate this
  mechanism.
- Discard requested snapshot times that are outside of the modeled time interval. (This
  keeps PISM from overwriting a snapshot file written by one of the previous runs in a
  re-started simulation.)
- Add a new configuration parameter `stress_balance.sia.bed_smoother.theta_min` for the
  bed roughness parameterization in the SIA stress balance model.
- Added PICO, the *Potsdam Ice-shelf Cavity mOdel* (https://doi.org/10.5194/tc-2017-70).
  Use `-ocean pico` to enable and see the documentation of PISM's `ocean models`_ in the User's
  Manual for details.
- Added `-ocean ...,anomaly`, an ocean model *modifier* that reads spatially-variable
  sub-shelf mass flux anomalies from an input file.
- Exclude ice shelves from the ocean load provided to bed deformation models. See `issue
  363`_.
- Revert the change from v0.7 to v1.0 in the handling of energy conservation near ice
  margins. PISM v0.7 and earlier ignored horizontal advection and strain heating terms in
  the energy balance equation at grid points with neighbors below a given threshold ice
  thickness. PISM v1.0 eliminated this adjustment at ice margins. This version restores
  it, with the following additions.

  Set `energy.margin_ice_thickness_limit` to control
  the thickness limit used to trigger the special marginal treatment. Set parameters

  - `energy.margin_exclude_horizontal_advection`,
  - `energy.margin_exclude_vertical_advection`, and
  - `energy.margin_exclude_strain_heating`

  to control individual parts of this modification.

  The underlying issue is that the gradient of the ice thickness is discontinuous at
  grounded ice margins, and so its finite-difference approximation used by PISM is of poor
  quality. (The same applies to the gradient of the top surface elevation.) Errors in
  these approximations propagate to other quantities computed by PISM, notably the ice
  velocity and the strain heating. The poor quality of approximation of *these* quantities
  is the main reason for excluding them from the energy-balance computation.

  Preliminary tests show that excluding the strain heating term near ice margins is the
  most important modification.
- Fix `issue 400`_ (`viscous_bed_displacement` should not use the `coordinates`
  attribute).
- Support older (< 1.7) OpenMPI versions.
- Add a work-around needed to use old-ish NetCDF (4.0 - 4.1) with OpenMPI.
- Fix `issue 222`_ (`-part_grid` residual redistribution code used to lose mass in
  parallel runs).
- Add `geometry.part_grid.max_iterations` and increase it to 10.
- Fix a bug in `pismr -regional` (stored surface elevation was not initialized correctly)
- PDD model: add scalar diagnostics

  - `surface_accumulation_rate`,
  - `surface_melt_rate`,
  - `surface_runoff_rate`.

  See `issue 394`_. Also, rename `saccum`, `smelt`, `srunoff` to
  `surface_accumulation_flux`, `surface_melt_flux`, `surface_runoff_flux`
  respectively. Now PDD's climatic mass balance can be compared to the effective climatic
  mass balance: use `surface_accumulation_flux - surface_runoff_flux`.

  To save all these, use `-extra_vars` shortcuts `pdd_fluxes` and `pdd_rates`.
- PDD model: replace command-line options `-pdd_rand`, `-pdd_rand_repeatable` with one
  configuration parameter: `surface.pdd.method` (select from `expectation_integral`,
  `repeatable_random_process`, `random_process`).
- Fix `issue 74`_. (Now `basal_mass_flux_floating` is zero with the `float_kill`
  calving mechanism, i.e. when `ice_area_glacierized_floating` is zero.)
- Refactor hydrology models, adding proper mass accounting.
- Implement 2D diagnostics quantities needed for mass conservation accounting in hydrology
  models:

  - `tendency_of_subglacial_water_mass`,
  - `tendency_of_subglacial_water_mass_due_to_input`,
  - `tendency_of_subglacial_water_mass_due_to_flow`,
  - `tendency_of_subglacial_water_mass_due_to_conservation_error`,
  - `tendency_of_subglacial_water_mass_at_grounded_margins`,
  - `tendency_of_subglacial_water_mass_at_grounding_line`, and
  - `tendency_of_subglacial_water_mass_at_domain_boundary`.

  Use the shortcut `hydrology_fluxes` to save all these in an "extra file."
- Add `hydrology.surface_input_file`: `IceModel` can read in time-dependent 2D water
  input rates for subglacial hydrology models.
- Implement a proper generalization to 2D of the 1D parameterization of the grounding line
  position. (This code interprets ice thickness, bed elevation, and sea level as
  piecewise-linear functions on a specially-designed triangular mesh refining the regular
  grid used by PISM.)
- Support 2D (spatially-variable) sea level elevation everywhere in PISM, including 2D sea
  level forcing. (Use `-sea_level constant,delta_sl_2d` and search for
  `ocean.delta_sl_2d.file` and related configuration parameters.)
- Split sea level forcing from the ocean model so that the sea level is available when
  sub-shelf melt parameterizations are initialized. Use `-sea_level constant,delta_sl`
  instead of `-ocean constant,delta_SL`.
- Decouple calving law parameterization from ocean models and the stress balance code.
- Add regression tests for all ocean models.
- Fix `issue 402`_: ensure reproducibility of `-bed_def lc` results.
- Clean up PISM's ocean, surface, and atmosphere model code, making it easier to test and
  debug.
- Make it easier to use scalar and 2D time-dependent forcing fields.
- Add configuration parameters `input.file` and `input.bootstrap`, corresponding to
  command-line options `-i` and `-bootstrap`.
- Add notes documenting the implementation of the calving front boundary condition to the
  manual.
- Make it easier to "balance the books":

  #. rename scalar diagnostics so that they match 2D diagnostics and
  #. report fluxes in `Gt/year` instead of `kg/year`.
- Update the Debian/Ubuntu section of the installation manual.
- Move the documentation of the BOMBPROOF numerical scheme for energy conservation from
  the source code browser into the manual.
- Add an experimental implementation of a parameterization of cryo-hydrologic warming
  based on *Cryo-hydrologic warming: A potential mechanism for rapid thermal response of
  ice sheets* by Phillips et al, 2010.)

Changes from v0.7 to v1.0
=========================

This document lists notable changes from PISM v0.7 to v1.0.

Summary
-------

- New mass transport code makes it easier to "balance the books".
- PISM's grids are no longer transposed ( ``(y,x)`` versus ``(x,y)`` ).
- Adds an optimized implementation of the GPBLD flow law for the Glen n=3 case.
- Adds von Mises calving (see Morlighem et al, *Modeling of Store Gletscher's calving
  dynamics, West Greenland, in response to ocean thermal forcing*, 2016)
- Adds more diagnostic quantities (127 spatially-variable fields and 38 scalar variables
  in total)
- Better code, `better documentation`_, more regression and verification tests.

Please run ``git log v0.7..v1.0`` for the full list.

See files in the ``doc/`` sub-directory for changes from v0.6 to v0.7, etc.

Installation
------------

- Remove ``Pism_BUILD_TYPE`` and use ``CMAKE_BUILD_TYPE`` instead.

Prerequisites
^^^^^^^^^^^^^

- Require CMake 3.1 and compilers supporting C++11.

- Require PETSc built with ``PetscScalar`` as ``double``. Stop if ``PetscScalar`` is
  ``complex``. See `issue 237`_.

- Drop Subversion support. Please use Git to download PISM source code.

- PETSc < 3.5 is not supported; use PETSc 3.5 and newer (PETSc 3.6.0 is not supported due
  to a bug).

Library and directory structure
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Install PISM headers in ``include/pism``, skipping 3rd party headers and empty
  directories (see `issue 166`_.)

- Link all of PISM into one single library.

- Install all Python scripts in ``util/``. Fixes `issue 346`_.

- Fix the directory structure created by ``make install``.

Other
^^^^^

- Remove all ``simpleXXX`` executables. See `issue 343`_. Use Python wrappers to access exact
  solutions used in PISM's verification tests.

- Remove ``pismo`` (use ``pismr -regional``).

Documentation
-------------

- Migrate documentation to Sphinx_.

- New PISM support e-mail address: uaf-pism@alaska.edu instead of help@pism-docs.org.

Computational domain and grid
-----------------------------

- Add options ``-x_range``, ``-y_range``, which specify domain extent in the `x` and `y`
  direction during bootstrapping. These can be used to extract a subset of a grid for a
  regional run.

- De-couple grid periodicity from grid registration and add the ``grid.registration``
  parameter. This changes the interpretation of ``-Lx`` and ``-Ly`` during bootstrapping.
  See `issue 347`_.

- Support EPSG:26710, EPSG:3413, and EPSG:3031. When an input file contains the global
  attribute ``proj4`` containing the string "``+init=epsg:XXXX``" where ``XXXX`` is one of
  these codes PISM will create a CF-conforming ``mapping`` variable with projection
  parameters corresponding to the selected mapping. See `issue 350`_.

- Write PROJ.4 parameters to ``mapping:proj4_params`` (for CDO).

Ice rheology
------------

- Add ``gpbld3``, the ``n==3`` optimized flow law.

  This is an optimized (vectorized_) implementation of the
  Glen-Paterson-Budd-Lliboutry-Duval flow law with the fixed Glen exponent of 3.

  On modern (2011 and on) CPUs this flow law implementation is almost 4 times faster than
  the default one. This significantly reduces the cost of high-resolution runs.

  The implementation uses ``exp()`` from VDT_, a vectorized math library developed at CERN.
  To reduce the number of external dependencies a copy of VDT (v0.3.6) is included in
  PISM's source tree.

Stress balance
--------------

- SSAFD KSP solver: use the initial residual norm.

  This prevents the SSAFD solver from failing when the solver has no work to do.

- Make the SSAFD solver a little more robust by replacing zero diagonal matrix entries
  with large beta, effectively "disabling" sliding at these locations. See `issue 349`_.

- Remove ``SIA_Sliding``, EISMINT II tests G and H, verification test E.

- Add ``stress_balance.vertical_velocity_approximation``. I.e. (optionally) use
  first-order upwinding to compute u_x and v_y in the vertical velocity computation.

- Add enhancement factors for interglacial periods (See Ralf Greve, *Application of a
  polythermal three-dimensional ice sheet model to the Greenland ice sheet: Response
  to steady-state and transient climate scenarios*, 1997.)

  Use the following configuration parameters to control this:

  - ``stress_balance.sia.enhancement_factor_interglacial``
  - ``stress_balance.ssa.enhancement_factor_interglacial``
  - ``time.eemian_start``
  - ``time.eemian_end``
  - ``time.holocene_start``

Geometry and mass transport
---------------------------

- Completely redesign and re-implement the mass transport code. The new code is
  well-isolated and extensible, designed to make "balancing the books" easier, and can be
  tested in isolation. See also `issue 201`_.

- Add the class ``Geometry`` that can be used to provide geometry information to PISM's
  sub-models. This improves interfaces of PISM's sub-models, reducing undesirable "tight"
  coupling.

- Option ``-part_grid`` implies ``-part_redist``.

Calving
-------

- Generalize eigen-calving code and add von Mises calving.

- Implement calving front retreat due to frontal melting.

- Rename ``-cfl_eigen_calving`` to ``-calving_cfl``.

- Make it possible to disable ``float_kill`` near grounding lines. See
  ``-float_kill_calve_near_grounding_line``.

- Add option ``-float_kill_margin_only``. See `issue 340`_.

- Allow using spatially-variable calving at thickness thresholds.

- Add ``-calving_wrap_around`` for synthetic geometry setups.

Energy conservation
-------------------

- ``BedThermalUnit`` ensures that computed bedrock temperatures exceed
  zero kelvin. See `issue 313`_.

- PISM no longer ignores horizontal enthalpy advection and strain
  heating near ice margins. See `issue 292`_.

- Following a re-interpretation of Aschwanden et al, *An enthalpy formulation for glaciers
  and ice sheets*, 2012 we require that dH/dp=0.

  Assuming that specific heat capacities of ice and water do not depend on temperature,
  this gives

  ``L(p) = (T_m(p) - T_m(p_air)) (c_w - c_i) + L_0``, where

  .. csv-table::

     ``T_m``   , melting temperature
     ``c_w``   , specific heat capacity of water
     ``c_i``   , specific heat capacity of ice
     ``L_0``   , latent heat of fusion at air pressure
     ``p_air`` , air (atmospheric) pressure

  Note that this form of the latent heat of fusion ``L(p)`` also follows from Kirchhoff's
  law of thermochemistry. See ``EnthalpyConverter::L(T_pm)`` for details. See `issue
  334`_.

- To allow for better code optimization, ``EnthalpyConverter`` no longer uses virtual
  methods. ``ColdEnthalpyConverter`` used in temperature-based verification tests sets ice
  melting temperature to 1e6 kelvin to ensure that all ice is considered "cold."
  ``varcEnthalpyConverter``, which implemented linear-in-temperature specific heat
  capacity of ice, is removed.

- Code solving the enthalpy equation within an ice column supports both Dirichlet and
  Neumann boundary conditions at the top surface.

  Only the Dirichlet condition is used in modeling runs; Neumann B.C. code is there to
  simplify testing.

- Documented the discretization of the enthalpy column system. Added simple verification
  tests for the enthalpy solver within an ice column (pure advection and pure diffusion
  with different boundary conditions).

- To simplify model initialization and testing energy balance models are isolated. The
  rest of PISM uses the interface class ``EnergyModel``. The old "cold mode"
  temperature-based energy balance model is in ``TemperatureModel``. The enthalpy-based
  model is in ``EnthalpyModel``.

Input and output
----------------

- Remove the HDF5-based parallel I/O code.

- Remove ``-o_format quilt`` and ``pismmerge``.

- Implement reading string attributes from NetCDF-4 files.

- Add detailed I/O (writing) reporting with ``-verbose 3``.

- Add ``pism::StringLogger``, a logger that prints to a string.

- Add an option ``-profile`` to write detailed profiling information.

- Add ice thickness thresholds for reporting and stress balance.

  This makes it easier to track changes corresponding to "glacierized" areas while
  excluding the seasonal cover.

  See ``output.ice_free_thickness_standard`` and
  ``stress_balance.ice_free_thickness_standard``.

- Write run statistics to extra and time-series files. (See `issue 324`_, `issue 330`_.)

- New option: ``-save_force_output_times``.

- Avoid re-writing metadata that does not change during the run.

Diagnostics
^^^^^^^^^^^

- Add numerous new diagnostic quantities, including sets of diagnostics needed to "balance
  the books" when accounting for mass changes (conservation).

- Add scalar diagnostics using the new (higher) thickness threshold used to determine if a
  cell ice "ice-free". These diagnostics have the "``_glacierized``" suffix and can be
  interpreted as tracking changes in glacierized areas (ignoring the seasonal cover).

- Rates of change reported by PISM are *mean* rates of change over reporting intervals
  computed using finite differences.

- Better feedback on missing (or renamed) diagnostics. If a requested diagnostic is not
  available PISM will stop with an error message listing available diagnostics.

Bed deformation
---------------

- Add a new command-line option: ``-uplift_file``. Use it to specify the name of a file
  containing the variable ``dbdt`` to use when initializing the Lingle-Clark bed
  deformation model. See `issue 390`_.

- Add ``-topg_delta_file topg_delta.nc.``

  With this option PISM tries to read "topg_delta" from a specified file and sets bed
  topography at the beginning of a run to

  .. code::

     bed_elevation = topg + topg_delta.

  Here ``topg`` is read from an input file (``-i``), ``topg_delta`` -- from
  ``topg_delta.nc``.

- Lingle-Clark bed deformation model: save the viscous bed displacement on the extended
  grid so that stopping and re-starting the model does not affect results. This also makes
  it possible to refine computational grids in runs using the model. See `issue 370`_.

- Bed deformation models can be used and tested in isolation (see `issue 181`_).

Subglacial hydrology
--------------------

- Re-implement lateral till water diffusion as in Bueler and Brown, 2009.

Climate forcing
---------------

- Apply lapse rate corrections throughout the domain.

  Previously it was used in icy areas only.

- Remove old PDD code.

- ``-atmosphere``: use "``kg m-2 second-1``" precipitation units.

- Add ``ocean_frac_SMB``, a modifier scaling shelf-base mass flux

- Atmosphere and ocean modifiers save "effective" fields.

- Add an option and config. parameter ``surface.force_to_thickness.start_time`` to allow
  delaying the nudging effect.

Bug fixes
---------

(This is an incomplete list.)

- Fix `issue 328`_ (diagnostic computation of ``wvelsurf``).

- Fix a bug in ``pism::ocean::Constant`` (``-shelf_base_melt_rate`` was ignored).

- Fix `issue 351`_ (duplicate history in -extra_files).

- Fix a bug in the code implementing ``-save_file`` with ``-save_split`` (see `issue 325`_).

- Fix `issue 323`_ (fix EISMINT II settings so v0.7 conforms).

- Fix `issue 321`_: Sea level affects margin stress B.C. in the "dry simulation" mode.

- Fix interpolation weights and add a test. See `issue 326`_.

Miscellaneous
-------------

- Undo the "fundamental transpose": now PISM uses the (y,x) order in files and memory.

  This simplifies pre-processing of input files and post-processing and analysis of
  modeling results.

- Allow extrapolation during regridding to simplify restarting in runs where ice thickness
  exceeded the height of the computational domain *and* to extend the domain in
  continental ice sheet simulations. See `issue 302`_.

- Save the model state if the ice thickness exceeds the height of the computational
  domain.

- The age model was moved to ``AgeModel``.

- Add the ability to add "hooks" to ``RuntimeError``.

  Added to allow custom actions (such as printing a traceback) when an error is detected.

- Improve PISM's version information

  - Add committer's name and date to the version string.
  - ``pismr -version`` prints versions of

    - PISM
    - PETSc (including configuration options)
    - MPI
    - NetCDF
    - FFTW
    - GSL
    - PROJ.4
    - SWIG (if Python bindings are enabled)

- Add support for coverage testing using ``lcov``.

  Set ``Pism_CODE_COVERAGE`` to enable, use ``make coverage_report`` to generate a report and
  and ``make coverage_reset`` to reset coverage data.

- Add ``.clang-format`` to the top level directory

  ``clang-format`` makes it much easier to use consistent code formatting throughout. To
  re-format a file, commit it to the repository, then run

  ``clang-format -i filename.cc``

  (Here ``-i`` tells clang-format to edit files "in place." Note that editing in place
  is safe because you added it to the repository.)

- Re-organize configuration parameters: all parameters have new names that reflect their
  places within the model hierarchy.

- Improve processing of boolean command-line options

  .. code::

     -foo yes
     -foo on
     -foo true
     -foo True
     -foo (no argument)

  set the boolean flag to "true."

  .. code::

     -foo no
     -foo false
     -foo False
     -no_foo (for backward compatibility)

  set the flag to "false."

- Add numerous regression tests.

.. _Sphinx: http://pism.io/docs
.. _better documentation: Sphinx_
.. _vectorized: https://en.wikipedia.org/wiki/Automatic_vectorization
.. _VDT: https://github.com/dpiparo/vdt

.. _issue 74:  https://github.com/pism/pism/issues/74
.. _issue 166: https://github.com/pism/pism/issues/166
.. _issue 181: https://github.com/pism/pism/issues/181
.. _issue 201: https://github.com/pism/pism/issues/201
.. _issue 222: https://github.com/pism/pism/issues/222
.. _issue 237: https://github.com/pism/pism/issues/237
.. _issue 292: https://github.com/pism/pism/issues/292
.. _issue 300: https://github.com/pism/pism/issues/300
.. _issue 302: https://github.com/pism/pism/issues/302
.. _issue 313: https://github.com/pism/pism/issues/313
.. _issue 321: https://github.com/pism/pism/issues/321
.. _issue 323: https://github.com/pism/pism/issues/323
.. _issue 324: https://github.com/pism/pism/issues/324
.. _issue 325: https://github.com/pism/pism/issues/325
.. _issue 326: https://github.com/pism/pism/issues/326
.. _issue 327: https://github.com/pism/pism/issues/327
.. _issue 328: https://github.com/pism/pism/issues/328
.. _issue 330: https://github.com/pism/pism/issues/330
.. _issue 334: https://github.com/pism/pism/issues/334
.. _issue 340: https://github.com/pism/pism/issues/340
.. _issue 343: https://github.com/pism/pism/issues/343
.. _issue 346: https://github.com/pism/pism/issues/346
.. _issue 347: https://github.com/pism/pism/issues/347
.. _issue 349: https://github.com/pism/pism/issues/349
.. _issue 350: https://github.com/pism/pism/issues/350
.. _issue 351: https://github.com/pism/pism/issues/351
.. _issue 370: https://github.com/pism/pism/issues/370
.. _issue 375: https://github.com/pism/pism/issues/375
.. _issue 390: https://github.com/pism/pism/issues/390
.. _issue 394: https://github.com/pism/pism/issues/394
.. _issue 400: https://github.com/pism/pism/issues/400
.. _issue 402: https://github.com/pism/pism/issues/402
.. _issue 363: https://github.com/pism/pism/issues/363
.. _issue 409: https://github.com/pism/pism/issues/409
.. _issue 405: https://github.com/pism/pism/issues/405
.. _issue 422: https://github.com/pism/pism/issues/422
.. _issue 424: https://github.com/pism/pism/issues/424
.. _issue 462: https://github.com/pism/pism/issues/462
.. _issue 407: https://github.com/pism/pism/issues/407
.. _issue 506: https://github.com/pism/pism/issues/506
.. _issue 512: https://github.com/pism/pism/issues/512
.. _issue 525: https://github.com/pism/pism/issues/525
.. _issue 529: https://github.com/pism/pism/issues/529
.. _issue 568: https://github.com/pism/pism/issues/568
.. _issue 569: https://github.com/pism/pism/issues/569
.. _issue 509: https://github.com/pism/pism/issues/509
.. _issue 594: https://github.com/pism/pism/issues/594
.. _ocean models: http://www.pism.io/docs/climate_forcing/ocean.html
.. _pull request 547: https://github.com/pism/pism/pull/547
.. _YAC: https://dkrz-sw.gitlab-pages.dkrz.de/yac/index.html
..
   Local Variables:
   fill-column: 90
   End:
