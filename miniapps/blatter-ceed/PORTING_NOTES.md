# Porting PISM's Blatter solver to libCEED: notes from the mini-app

These notes record what it took to move the residual and Jacobian of PISM's Blatter-Pattyn
solver (`src/stressbalance/blatter/`) to libCEED in a standalone setting, what a port
*inside* PISM would need on top of that, and what was measured on CPUs and GPUs. Section 7
is about a second solver in the same framework (MOLHO). Read [README.md](README.md) first.

This is the short version. The long one, with every measurement and the way each problem
was tracked down, is this file at commit `78c6fd400`:
`git show 78c6fd400:miniapps/blatter-ceed/PORTING_NOTES.md`.

Machines: the "laptop" (Apple M-series, macOS, MPICH), the "workstation" (8 cores used,
one NVIDIA RTX 3090 with 24 GB) and a "chinook" GPU node (48 cores, up to 8 NVIDIA L40S
with 46 GB each). PETSc 3.26.2 (conda-forge, CUDA builds on the GPU machines), libCEED
1.1.2. Almost all timings are single runs: for orientation only.

## 1. Status

Done and tested on CPUs (backends `/cpu/self/{ref,opt}/{serial,blocked}`; 1, 2 and 4
ranks):

| Check | Result |
|---|---|
| Native path versus PISM, all 19 reference cases (ISMIP-HOM A-D at L = 10 and 80 km; XY, XZ, CFBC, Halfar, van der Veen at two resolutions each; a synthetic marine ice sheet) | velocities agree to 1e-10 or better (relative, max norm; most cases 1e-13 to 1e-15) |
| Errors of verification tests (versus exact solutions) | equal to PISM's; convergence rates >= 2 |
| libCEED versus native: residual at a random state | 1e-14 or better |
| libCEED versus native: assembled Jacobian (Newton and Picard) | 1e-14 or better (Frobenius norm) |
| libCEED matrix-free Jacobian versus assembled | 1e-15 |
| Jacobian versus centered finite differences of the residual (both paths) | 1e-9 or better |
| All three sliding laws with q = 0.25 | same as above |
| libCEED versus native: solutions, same solver options | 1e-9 or better; the same number of SNES iterations |

All of this is in `ctest`: 634 tests (443 of the Blatter solver, 191 of MOLHO), all
passing on the laptop.

On GPUs (`/gpu/cuda/gen` and `/gpu/cuda/ref`, `cuda` vectors, `aijcusparse` matrices):
the Blatter suite configured for the two CUDA backends passes (287 tests, including the
marine case with its 100-point quadrature), with the same operator-level agreement as on
CPUs. The MOLHO suite passed when it was last run there (92 tests, then the 18 tests of
multigrid levels, the 23 tests of ice margins and the 12 tests of section 7.9); the 22
tests of section 7.10 have not run on a GPU.

The main results:

- No QFunction had to change for GPUs. The driver needed workarounds for seven problems
  in libCEED (2) and PETSc (5): section 9.
- A Blatter solve on one RTX 3090 is 5 to 9 times cheaper than on 8 cores of the same
  machine, once the smoother runs on the GPU and the matrix and the solver are kept
  between time steps (section 6.3).
- Memory is what limits a GPU. Blatter: one L40S holds a 400 x 400 x 10 grid with coarse
  operators assembled on coarse grids; 800 x 800 x 10 on four cards is 3.2 times faster
  than on 48 cores (section 6.4).
- MOLHO with matrix-free multigrid: 800 x 800 nodes in 2.5 s and 3.7 GB on one L40S,
  1.5 times faster than the 48 cores and with 7.5 times less memory than Galerkin coarse
  operators (section 7.6).

## 2. How the pieces map

| PISM | Mini-app, native | Mini-app, libCEED |
|---|---|---|
| `Blatter::setup()`, `util/grid_hierarchy.cc`: 3D DMDA, dof = 2, z is the first PETSc direction ("STORAGE_ORDER"), vertical semi-coarsening | `grid.cc` | the same DMDA; an L-vector is a DMDA local vector |
| `fem::Q1Element3`, `Q13DQuadrature8`: Q1 hexahedra, 2x2x2 Gauss, columns | `native/element.cc` | `CeedBasisCreateTensorH1Lagrange(dim=3, P=2, Q=2, CEED_GAUSS)`; `SetupVolume` QFunction computes `w det(J) / scaling` and the inverse Jacobian |
| `fem::Q1Element3Face`, `Q1Quadrature4`: faces, 2x2 Gauss | `native/element.cc` | 2D tensor basis; `SetupFace`/`SetupBasal` QFunctions (weight = norm of the cross product of tangents; normal) |
| `Blatter::residual_f()`, `jacobian_f()` | `native/residual.cc`, `jacobian.cc` | `Residual`, `Jacobian` QFunctions |
| `FlowLaw::effective_viscosity()` | `blatter_viscosity()` in `qfunctions/common.h` | the same function |
| `Blatter::residual_basal()`, `jacobian_basal()`, `IceBasalResistance*Law` | loops + `blatter_sliding()` in `common.h` | `BasalResidual`, `BasalJacobian` QFunctions on bottom faces; the same `blatter_sliding()` |
| `Blatter::residual_source_term()` (driving stress) | loop | `DrivingStress` QFunction, applied once into a load vector |
| `Blatter::residual_lateral()` (ocean pressure) | loop | `OceanPressure` QFunction on marine-margin faces, applied once into the load vector |
| `residual_dirichlet()`, `jacobian_dirichlet()`, `mark_row_invalid()`, ice-free columns | loops | mask and boundary-value vectors (vector operations only); COO entries with negative indices |
| virtual hooks overridden by `BlatterISMIPHOM`, `BlatterTest*` | `Problem` (point functions) | nodal data + loads evaluated at quadrature points during setup |
| coarse levels: rediscretization using restricted geometry and hardness | the same | Galerkin coarse operators, or the same rediscretization (section 6.4) |

## 3. The two ingredients

### 3.1 Element restrictions (`ceed/setup.cc`, `create_element_lists()`)

- **L-vector = DMDA local vector.** The index of the node `(i, j, k)` is
  `((j - gys) * gxm + (i - gxs)) * gzm + (k - gzs)` using *transposed* DMDA info
  (`grid_transpose()`), i.e. z varies fastest. Degrees of freedom are interlaced:
  `offsets = 2 * node`, `comp_stride = 1`.
- **Ownership.** PISM loops over all elements touching owned nodes and discards rows of
  nodes it does not own. For libCEED each element has to appear exactly once globally: it
  belongs to the rank owning its lower-left column of nodes. `DMLocalToGlobal(ADD_VALUES)`
  then sums contributions across ranks. This needs a stencil width of 1 (PISM's).
- **Node order within an element.** libCEED's tensor bases want lexicographic order;
  PISM's `Q1Element3` uses counter-clockwise order in each layer. Getting this wrong
  silently swaps basis functions; the operator-level comparison (`-verify`) catches it.
- **Ice-free elements are not in the list.** No `if (exterior_element(...))` in kernels.
  The price: the list depends on the geometry, so restrictions and everything built from
  them change when the ice extent does.
- **Faces are separate operators** over lists of 4 nodes: bottom faces (sliding), top
  faces, lateral faces at the marine margin, selected on the host by PISM's predicates
  (`marine_boundary()`, node types). Face nodes are ordered so that the cross product of
  tangents is the outward normal.
- **Nodal inputs use the same node lists.** Coordinates, surface elevation, `tauc`, the
  floatation function, sea level and ice hardness live in one "geometry" L-vector with 8
  values per node. The vertical coordinate is *data* (`z = bed + H * k / (Mz - 1)`):
  QFunctions know nothing about sigma coordinates or columns.

### 3.2 QFunctions (`ceed/qfunctions/*.h`)

Eleven small functions, under 300 lines of C, each a transcription of the body of the
innermost loop of the corresponding PISM method. What changed relative to PISM:

- **No loops over test and trial functions.** A QFunction returns the "flux" at a
  quadrature point; libCEED applies the transpose of the basis. The Jacobian is the
  *action* of the linearization on an increment (the current state is a second, passive
  input), not a 16x16 element matrix.
- **No virtual calls.** Everything a kernel needs is in `BlatterContext` (12 numbers) or
  comes in as data at quadrature points. The flow law: `FlowLaw::effective_viscosity()`
  is one formula for all flow laws (they differ in how *hardness* depends on enthalpy and
  pressure), and hardness is a nodal field. The sliding law: three formulas selected by
  an integer. Newton versus Picard: a factor (0 or 1) multiplying the terms with the
  derivative of the viscosity.
- **Context fields are registered** (`newton`, `viscosity_eps`), so they can be changed
  without rebuilding operators. PISM's parameter continuation would use this.
- **The native path uses the same helper functions** (`blatter_viscosity()`,
  `blatter_sliding()`): one copy of the physics, and a small demonstration of the
  "pointwise kernel" layer of the FEM unification proposal.

## 4. Things that needed care

1. **Solution-independent terms go into a load vector.** Driving stress, ocean pressure
   and manufactured sources are applied once during setup: `F(u) = A(u) + load`. Signs
   follow PISM: volume and lateral terms are added, top and bottom Neumann terms are
   subtracted.
2. **Dirichlet and ice-free nodes are handled with vectors, not in kernels.** With a mask
   `M` (0 at prescribed nodes) and boundary values `b`: residual
   `F = M (A(M x + b) + load) + (I - M)(x - b)`, Jacobian `J = M A'(M x + b) M + (I - M)`.
   This reproduces PISM's rows exactly and runs on a GPU without changes. In the
   assembled matrix, entries in eliminated rows and columns get the index -1 (ignored by
   `MatSetPreallocationCOO()`), and one diagonal entry per prescribed degree of freedom
   is appended.
3. **Jacobian assembly.** `CeedOperatorLinearAssembleSymbolic()` gives rows and columns in
   L-vector numbering; `ISLocalToGlobalMappingApply()` converts them once; then every
   Newton step is `CeedOperatorLinearAssemble()` + `MatSetValuesCOO()`. A composite
   operator (volume + basal, with different quadratures) is assembled in one call.
4. **Quadrature at grounding lines and partially submerged faces.** PISM switches to a
   10x10 midpoint rule where the integrand is discontinuous. Here that is a second basal
   and a second lateral sub-operator over just those faces, with a basis that has the
   same nodes and the 10x10 rule (`create_face_basis()`); QFunctions are the same for
   both rules. The lists are built on the host with PISM's predicates. Test case
   `marine-41` (a synthetic marine ice sheet solved by PISM's `Blatter` class; 45
   grounding-line faces, 51 partially submerged ones) covers it: both paths reproduce
   PISM to 1e-14, and with the 2x2 rule on these faces the residual is off by 6e-3.
5. **QFunctions are C99, the driver is C++.** QFunction headers use variable-length
   array types and cannot be included in C++. `ceed/qfunctions.c` compiles them as C and
   exports a table of `(function pointer, "file:name")` pairs; formulas shared with C++
   code live in headers without QFunctions (`common.h`, `molho-common.h`).
6. **Source files are needed at run time on GPUs.** GPU backends compile QFunctions
   just-in-time from the path recorded by `CEED_QFUNCTION()`. An installed PISM would
   have to install these headers and register their location (`CeedAddJitSourceRoot()`).
7. **Strided restrictions for quadrature data** use explicit strides, not
   `CEED_STRIDES_BACKEND`: some of this data is read or written on the host, and the
   backend's own layout is not specified.
8. **`-snes_test_jacobian` is not informative for this problem**: velocities are in m/s
   (about 1e-6), so PETSc's finite-difference steps are far outside the range where the
   residual is close to linear. `-verify` has a finite-difference check with a suitable
   step.
9. **Comparisons have to exclude Dirichlet rows.** Equations are scaled by
   `rho g / softness^(1/n)` (about 6e11), so rows of free nodes are many orders of
   magnitude smaller than the rows `x - u_bc`. Free and prescribed rows are compared
   separately.
10. **Two latent defects in `src/util/fem/Element.cc`** were found while lifting the
    element code (`dot()` added its z terms instead of multiplying them; the top/bottom
    face normal had the wrong sign in x and y). Neither affected Blatter results; both
    are fixed in PISM's `dev` branch (pull request 603).

### 4.1 On GPUs

- **The CUDA toolkit must not be newer than the driver, anywhere.** Code compiled by a
  newer toolkit is rejected at run time (`cudaErrorUnsupportedPtxVersion`). This happened
  with conda-forge's PETSc (fix: pin `cuda-version`) and with libCEED's precompiled
  kernels (fix: build with `CUDA_TARGETS` set to the architecture of the GPU;
  `scripts/gpu-build.sh`).
- **Options.** `-bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse` (the prefix is
  `molho_` for MOLHO). PETSc refuses an MPI library that is not GPU-aware unless
  `-use_gpu_aware_mpi 0` is set; conda-forge's Open MPI 5 is GPU-aware once
  `OMPI_MCA_opal_cuda_support=true` is exported. Linking with conda compilers needs
  `-Wl,--allow-shlib-undefined` (`CMakeLists.txt` adds it on Linux).
- **One rank per GPU.** With 2 and 4 ranks sharing the RTX 3090 a solve was 4 to 8 times
  slower than with one. With several GPUs each rank has to use the same card in libCEED
  and PETSc: PETSc uses the rank modulo the number of GPUs, and the mini-app appends
  `:device_id=` to the libCEED resource accordingly.
- **SOR and LU run on the host.** A solver for GPUs needs a different smoother
  (section 6.2) and an algebraic multigrid coarse solver.
- **A GAMG setup can hang** in `cusparseSpGEMM_compute()` (PETSc issue #2018, section 9).
  `export MALLOC_PERTURB_=255` avoids it (with Open MPI: `mpiexec -x MALLOC_PERTURB_`).
  A run that hangs like this survives `timeout` and the time limit of `ctest`: `mpiexec`
  is killed, the process stays and keeps a core and its GPU memory, and every later run
  on the node is slower (tests took 70 to 100 s instead of 5; this looked like a slow
  node for hours). Check with `ps -u $USER -o pid,ppid,pcpu,psr,etime,comm --sort=-pcpu`
  and `nvidia-smi --query-compute-apps=pid,used_memory --format=csv`; to try a run that
  may hang use `mpiexec -n 1 timeout -s KILL 240 ./molho ...`.

## 5. What a port inside PISM needs

1. **Kernels:** `qfunctions/*.h` can be used as they are. PISM's own loops could call the
   same helpers (as the native path does here) so that there is one copy of the physics.
2. **Setup in `Blatter`:** the equivalent of `ceed_setup()` called from
   `Blatter::update_impl()` after `init_2d_parameters()` and `init_ice_hardness()`.
   Its inputs are what PISM has at that point: the 2D `Parameters` array and the 3D
   hardness array. Re-creating libCEED objects every time step costs 1 to 2% of a solve
   on CPUs and 0.4 to 0.8 s on a GPU (more with multigrid levels); keeping operators
   while the lists of elements are unchanged was not implemented.
3. **The matrix:** create it once, with the sparsity pattern of all elements of the grid
   (`-fixed_matrix`, what PISM does now with the DMDA stencil). On a GPU creating the
   matrix takes longer than a solve (section 6.3).
4. **The solver:** keep it between time steps, as PISM does. If the matrix object is
   replaced, the solver has to be reset, too (section 6.3).
5. **Callbacks:** `ceed_function()` and `ceed_jacobian()` replace
   `Blatter::function_callback()` and `jacobian_callback()` (plain `SNESSetFunction()` /
   `SNESSetJacobian()` instead of the DMDA-local versions).
6. **Margin quadrature** is ported (item 4 of section 4). The lists of grounding-line and
   partially submerged faces are a part of the per-time-step setup.
7. **Solver logic around SNES** can stay: `Blatter::parameter_continuation()` and the
   retry logic in `update_impl()` only need `CeedOperatorSetContextDouble()` for
   `viscosity_eps`.
8. **A preconditioner for GPUs:** Chebyshev/Jacobi smoothing (4 iterations) instead of
   SOR, coarse operators assembled on coarse grids (PISM's default; needs libCEED objects
   for each level), GAMG on the coarsest level, and the workarounds of section 9.
9. **Not covered:** the inverse/adjoint code, the `eta` transform (off by default),
   ISMIP-HOM E and other setups reading input files.

## 6. Performance of the Blatter solver

### 6.1 Assembly

ISMIP-HOM C geometry, no solve. Laptop, 100 x 100 x 17, 4 ranks: residual 38 ms (native)
and 41 ms (libCEED), Jacobian 250 and 310 ms. Workstation, 200 x 200 x 17 (640,000
elements), 8 ranks, sharing the one GPU in the GPU columns:

| | native, 8 cores | libCEED `/cpu/self/opt/blocked`, 8 cores | `/gpu/cuda/gen` | `/gpu/cuda/ref` |
|---|---|---|---|---|
| residual evaluation | 107 ms | 79 ms | 6.9 ms | 14 ms |
| Jacobian assembly | 540 ms | 1218 ms | 119 ms | 140 ms |

- The GPU evaluates the residual about 15 times and assembles the Jacobian about 4.5
  times faster than PISM's loops on 8 cores (30 times faster than one core). Just-in-time
  compilation adds less than a second to the first evaluations.
- On CPUs libCEED costs about the same as PISM's loops on the laptop and twice as much
  at the larger size (not investigated; it stores all element matrices, 1.3 GB, before
  passing them to PETSc). It computes all 256 entries of an element matrix; PISM computes
  the upper triangle.
- Setting up libCEED operators is cheap. Analyzing the COO pattern
  (`MatSetPreallocationCOO()`) costs as much as three Jacobian assemblies on a CPU.

### 6.2 The smoother

PISM's solver for real geometries (FGMRES; 3 levels of multigrid with vertical
semi-coarsening, Mz = 10; GMRES + GAMG on the coarsest level; SNES and KSP rtol 1e-3,
Eisenstat-Walker), ISMIP-HOM C on 200 x 200 x 10 nodes, Galerkin coarse operators,
libCEED assembly, workstation. Only the smoother varies:

| | SNES / KSP iterations | `SNESSolve` |
|---|---|---|
| 8 cores, Richardson/SOR (production) | 10 / 57 | 24.4 s |
| 8 cores, Chebyshev/Jacobi, 4 iterations | 10 / 77 | 32.0 s |
| GPU, SOR (on one host core) | 11 / 58 | 24.0 s |
| GPU, Chebyshev/Jacobi, 2 iterations | 11 / 121 | 5.1 s |
| GPU, Chebyshev/Jacobi, 4 iterations | 11 / 81 | 4.9 s |

- With Chebyshev/Jacobi the whole linear solve runs on the GPU and the nonlinear solve is
  5 times faster than production on 8 cores. Of the 4.9 s: 11 Jacobian assemblies 1.4 s,
  12 preconditioner setups 2.0 s (GAMG 0.8 s), linear solves 1.4 s, residuals 0.08 s.
- Iteration counts are the CPU's only with the block-size workaround (`petsc-1`,
  section 9): without it, 906 instead of 81 KSP iterations.
- One V-cycle of GAMG on the coarsest level instead of GMRES + GAMG to rtol 1e-2 makes
  linear solves 15 to 35% cheaper with the same or fewer iterations.

Does Chebyshev/Jacobi hold up on real geometries? Checked with PISM as it is, on CPUs
(only iteration counts matter): a glacier in Alaska (500 m grid, 13,500 icy columns, 9
solves) and Greenland (10 km, 15,900 icy columns, 85 solves after a restart from an
SIA+SSA state). KSP iterations summed over all solves but the first:

| | glacier, 8 solves | Greenland, 84 solves |
|---|---|---|
| Richardson/SOR | 77 | 2412 |
| Chebyshev/Jacobi, 4 iterations | 83 | 3613 |
| Chebyshev/Jacobi, 2 iterations | 116 | 7041 |

- The number of Newton steps does not depend on the smoother, and no solve needed PISM's
  retry logic. Four iterations of Chebyshev/Jacobi need 1.1 to 1.5 times the linear
  iterations of SOR; two iterations need 1.5 to 2.9 times and are not attractive.
- Caveats: almost no floating ice in either case, so ice shelves remain untested; 10 km
  is coarse.

### 6.3 A time step

In PISM the geometry changes every time step. `-time_steps N` repeats everything that
depends on the geometry and the solve (from zero velocity) N times. On the RTX 3090, one
rank, 200 x 200 x 10 nodes, a step that re-creates everything takes 13.0 s: libCEED setup
1.8 s (of which the sparsity pattern 1.4 s), creation of the matrix 6.6 s (on the host),
solve 4.2 s. Time of the third step:

| | ISMIP-HOM C | marine ice sheet |
|---|---|---|
| matrix re-created | 12.97 s | 8.68 s |
| `-keep_matrix` | 5.34 s | 3.56 s |
| `-keep_matrix -keep_solver` | 4.11 s | 2.61 s |
| `-fixed_matrix` | 5.09 s | 3.95 s |
| `-fixed_matrix -keep_solver` | 3.89 s | 2.79 s |

(Marine: with `-bp_mg_coarse_pc_gamg_agg_nsmooths 0`, see `petsc-3` in section 9.
Iteration counts are the same in all rows.)

- **Not re-creating the matrix is the most important optimization of a GPU port**, ahead
  of anything in the solver. On one CPU core `MatSetPreallocationCOO()` is 13 to 18% of a
  solve from zero.
- `-keep_matrix` keeps the matrix while a hash of the lists of elements, faces and
  prescribed nodes is unchanged. That is the best case; in a model run the lists change.
- `-fixed_matrix` creates the matrix once with the pattern of *all* elements of the grid.
  libCEED still computes blocks for the current elements only; two element restrictions
  move them to their places on the device (`setup_coo_fixed()`). Two, because the layout
  of the vector between them is up to the backend (a block is contiguous with CPU
  backends and ordered by component with CUDA ones); the order in which libCEED stores
  element matrices is not documented, so the code checks it against
  `CeedOperatorLinearAssembleSymbolic()`. The price: explicit zeros for ice-free
  elements, which the solver works on (marine: the solve takes 1.69 instead of 1.31 s).
  32-bit offsets limit one rank to about 8 million elements.
- `-keep_solver` keeps the SNES, as PISM does: the symbolic parts of Galerkin products
  are re-used, worth 1 s per step on the GPU and 0.1 s on a CPU core.
- **A kept solver must not be given a different matrix object.** PCMG keeps using the
  matrix it has on its finest level; nothing fails, the preconditioner is frozen at the
  last Jacobian of the previous step (marine: 98 instead of 36 KSP iterations). So
  `-keep_solver` keeps the solver only while the matrix is kept.
- What is left of a step besides the solve: 0.4 to 0.8 s of libCEED setup and 0.2 s for
  the first Jacobian. Re-creating operators with the same QFunctions does not cost
  seconds of re-compilation.

Three emulated time steps on the workstation, every run keeping its matrix and solver
(`scripts/cpu-gpu-compare.sh`; ISMIP-HOM C, 200 x 200 x 10; third step):

| | SNES / KSP | a step | speed-up |
|---|---|---|---|
| PISM's assembly, 8 cores, SOR, re-discretized coarse operators (PISM's defaults) | 11 / 72 | 21.0 s | 1 |
| PISM's assembly, 8 cores, SOR, Galerkin coarse operators | 10 / 57 | 16.8 s | 1.3 |
| libCEED, 8 cores, SOR | 10 / 57 | 22.3 s | 0.9 |
| libCEED, GPU, Chebyshev/Jacobi, 4 iterations | 11 / 81 | 3.8 s | 5.4 |
| libCEED, GPU, Chebyshev/Jacobi, 2 iterations, one V-cycle of GAMG | 10 / 108 | 3.3 s | 6.4 |

- With the tolerances of PISM's first solve (KSP rtol 1e-5, no Eisenstat-Walker) the GPU
  rows are 7.7 and 9.4 times cheaper than the first row (53.5 s): tighter linear solves
  favor the GPU.
- The first step on the GPU takes 13 s, of which about 10 s are one-time costs
  (initialization of CUDA, compilation, creation of the matrix, symbolic products).
- Caveats: "PISM's assembly" is the native path of this mini-app; ISMIP-HOM C has no
  margins; solves start from zero velocity; one GPU is compared to 8 cores of the same
  workstation.

### 6.4 Memory, coarse operators and several GPUs

One L40S, ISMIP-HOM C, Chebyshev/Jacobi x 4, `-fixed_matrix -keep_solver`; peak of
`nvidia-smi`'s `memory.used`, third time step. "Coarse grids" is
`-bp_pc_mg_galerkin none`: coarse operators assembled by libCEED on the coarse grids.

| grid | Galerkin: step, peak | coarse grids: step, peak |
|---|---|---|
| 200 x 200 x 10 | 2.9 s, 13.3 GB | 4.5 s, 9.6 GB |
| 300 x 300 x 10 | 6.2 s, 29.2 GB | 8.5 s, 20.8 GB |
| 400 x 400 x 10 | out of memory | 15.5 s, 36.8 GB |
| 300 x 300 x 10, 1 km spacing | 3.43 s, 28.9 GB | 4.64 s, 20.3 GB |

- **Matrix products are half of the memory.** PETSc computes `MatPtAP()` of GPU
  matrices as two cuSPARSE products and keeps their work buffers, which are ten times the
  size of the Galerkin operators they produce (`-info :mat` prints them). About 37 KB
  per element with Galerkin products, 27 KB without. PETSc offers no other algorithm
  here.
- **How assembly on coarse grids works.** Without Galerkin products PCMG calls the
  Jacobian callback of the SNES with the DM of each coarse level and the solution
  restricted to it (this is how PISM's `Blatter::jacobian_callback()` is called).
  `ceed_level()` creates libCEED objects for such a grid the first time it sees it, with
  the code used for the finest grid. PETSc also evaluates the *residual* on each coarse
  grid first and discards it; `ceed_function()` returns at once there (PISM computes
  these residuals). Each Jacobian assembled on a coarse level equals the native one to
  1e-12 (`-verify_coarse`), and iteration counts are the native path's (one case
  differs by one).
- **Cost.** At 1 km spacing the iteration counts are the same (10 / 12 and 10 / 13) and a
  step costs 1.2 s more: 0.7 s to re-create the libCEED objects of the coarse levels
  (avoidable) and 0.8 s for 20 coarse assemblies, less what the products cost. In the
  first three rows the domain is 10 km wide whatever the grid, so coarse elements are
  100 m wide and 1000 m thick and the coarse solver needs more iterations: an artifact of
  the test.
- **Two cards, one rank each.** With Galerkin products `MatPtAP()` fails at 300 x 300
  (`petsc-5`, section 9). With coarse grids it works: 4.10 s per step instead of 4.64 s,
  11.0 + 10.6 GB. The second card buys capacity, not speed.
- **Largest runs** (chinook, 1 km spacing, coarse grids, second of two steps, solves from
  zero with SNES rtol 1e-6 and KSP rtol 1e-5):

  | | SNES / KSP | solve | GPU memory |
  |---|---|---|---|
  | 400 x 400 x 10: 48 cores (native, SOR, Galerkin) | 10 / 38 | 8.0 s | |
  | 1 card | 10 / 52 | 7.6 s | 35.9 GB |
  | 2 cards | 10 / 51 | 6.2 s | 19.0 + 18.5 GB |
  | 800 x 800 x 10: 48 cores | 10 / 36 | 29.1 s | |
  | 4 cards | 10 / 54 | 9.1 s | 36 to 38 GB each |
  | 1120 x 1120 x 10 (25 million unknowns): 8 cards | 10 / 54 | 9.3 s | 36 to 39 GB each |

  A card holds a 400 x 400 x 10 part of the grid. At that load a solve takes 7.6, 9.1 and
  9.3 s on 1, 4 and 8 cards; four cards are 3.2 times faster than the 48 cores. The first
  step is long: 47 s on one card (23 s to create the matrix), 68 s on eight.
- **Matrix-free products on the finest level** (`-jacobian_mf`, 300 x 300 x 10): linear
  solves are 1.4 times slower (`KSPSolve` 7.67 instead of 5.49 s in three steps), about
  what the assembly of the finest Jacobian costs. So the matrix-free multigrid of
  section 7.6 would buy the Blatter solver memory (an estimate: roughly 12 KB per
  element instead of 27), not time. It was not ported.

### 6.5 Benchmarking pitfalls

- **PISM's first solve is a different problem.** If the initial guess is zero PISM turns
  Eisenstat-Walker off and solves linear systems to 1e-5 whatever `-bp_ksp_rtol` says:
  42.5 s instead of 17 s for the case of section 6.3. With these tolerances
  (`TOL="-bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-5"`) the native path reproduces PISM's
  iteration counts and time. Neither is a time step of a run, which starts from the
  previous velocity.
- **Cold starts with Eisenstat-Walker stall on some rank counts**: 400 x 400 x 10 takes
  10 Newton steps on 1 rank, 17 on 2, 14 on 4, 10 on 8, with PISM's assembly on CPUs,
  too. With KSP rtol 1e-5 the counts do not depend on the number of ranks. Use the
  tolerances above for cold-start benchmarks on several ranks or GPUs.
- **Keep the aspect ratio of elements** when refining (`-L` with `-dx`, `-dy`): see the
  table in section 6.4.
- **Separate one-time costs**: use `-time_steps 3` (Blatter) or `-solves 3` (MOLHO) and
  read the later ones. On a shared node host-side timings of identical work differed
  by a factor of 2.5; sums of device-side events in `-log_view` were stable.

## 7. MOLHO: a depth-integrated model in the same framework

`molho` (sources in `src/molho/`, QFunctions in `src/ceed/qfunctions/molho*.h`) solves the
"mono-layer higher-order" stress balance in the form used by
[GLIDE](https://github.com/glide-ism/glide). It implements GLIDE's equations with PISM's
kind of discretization; it is not a port of GLIDE's code (finite differences on a
staggered grid, single precision CUDA kernels, nonlinear multigrid coupled to mass
continuity, no periodic boundaries).

### 7.1 The model

The horizontal velocity has a fixed vertical profile and two unknown 2D fields:

    u(x, y, zeta) = U + U_d phi(zeta),  phi = (1 - (n + 2) zeta^(n + 1)) / (n + 1),

where `zeta` is 0 at the surface and 1 at the base, `U` is the depth-averaged velocity
and `U_d` the "deformational" one. The basal velocity is `U_b = U - U_d`, the surface
velocity `U + U_d / (n + 1)`. In the weak form (`D(U)` is the SSA membrane operator,
`eta` is one viscosity per column):

    int eta H D(U) : grad(psi) + (beta U_b + rho g H grad(s)) psi                     = 0
    int kappa_1 eta H D(U_d) : grad(psi) + (4 kappa_2 eta / H) U_d psi - beta U_b psi = 0

    eta = (B / 2) (E^2 + eps)^((1 - n) / (2 n)),
    E^2 = M(U) + kappa_1 M(U_d) + kappa_2 |U_d|^2 / H^2,
    M(U) = u_x^2 + v_y^2 + u_x v_y + (u_y + v_x)^2 / 4.

`kappa_1 = 1 / (2 n + 3)` is the average of `phi^2`; `kappa_2 = c S_1 / 4` with
`S_1 = (n + 2)^2 / (2 n + 1)` (the average of `(d phi / d zeta)^2`) and
`c = (2 n + 1) / (n + 2)^(2 n / (n + 1))`.

- The first equation is the SSA with the basal velocity `U - U_d`; with `U_d = 0` it is
  the SSA (`-ssa`).
- These are the Euler-Lagrange equations of a functional, so the Jacobian is symmetric.
- `c` makes the limit of no membrane stresses exact: on an inclined slab the solution is
  the SIA (`u_d = 2 A tau_d^n H / (n + 2)`), for any `n`.
- GLIDE's README writes the reaction term as `2 kappa_2 (eta / H) U_d`. Its code and the
  SIA limit both need `4 kappa_2`, which is what is implemented. (Not reported to GLIDE.)

### 7.2 Implementation

- A 2D `DMDA` with 4 unknowns per node (`u`, `v`, `u_d`, `v_d`), Q1 quadrilaterals, 2x2
  Gaussian quadrature (as in SSAFEM). `blatter_viscosity()` and `blatter_sliding()` are
  shared with the Blatter solver.
- Fluxes and their linearization are written twice: in `qfunctions/molho-common.h` for
  the QFunctions and term by term in the native element loops (`native.cc`). A comparison
  of the two paths checks these formulas, too.
- libCEED: one restriction, one operator. The residual QFunction has two active inputs
  and two active outputs on the same field (`CEED_EVAL_INTERP` and `CEED_EVAL_GRAD`);
  `CeedOperatorLinearAssemble()` handles the mix on all backends.
- No Dirichlet boundaries. The mask vectors of the Blatter port are used by `-ssa`, which
  pins `U_d = 0`.

### 7.3 Verification

| Check | Result |
|---|---|
| libCEED versus native: residual, Jacobian (Newton and Picard), matrix-free versus assembled; 1, 2, 4 ranks; all four CPU backends; three sliding laws; with and without `-ssa` | `1e-10` relative or better (typically `2e-15`) |
| Jacobian versus centered finite differences of the residual (both paths) | `2e-10` |
| Symmetry of the Jacobian | `3e-17` |
| Inclined slab: the solution is `u_b = tau_d / beta` plus the SIA | relative error `5e-9` (the viscosity regularization) |
| Inclined slab, `-ssa`: `u = tau_d / beta` | `2e-16` |
| Manufactured solution (periodic, variable thickness and yield stress, pseudo-plastic `q = 0.5`), 16x16 to 128x128 | second order: errors of `U` from `9.5e-3` to `1.5e-4`, similar for `U_d` and for `-ssa` |
| libCEED versus native solutions, same solver options (LU, GAMG, geometric multigrid, matrix-free Jacobian, Picard) | `1e-9` or better; the same number of SNES iterations |

The source term of the manufactured solution is computed from the strong form using
forward-mode differentiation of fluxes written independently of the solver's code. Its
strain rates must not vanish anywhere, or the error decays slower than `h^2`.

### 7.4 MOLHO and the SSA versus Blatter

`scripts/molho-vs-blatter.py` solves the ISMIP-HOM experiments with all three models on
the same 41x41 horizontal grid (Blatter: 17 levels) and prints the full table. Maximum
difference of surface velocities relative to Blatter (`max |u - u_Blatter| / max
|u_Blatter|`), by domain length:

| Experiment | model | 5 km | 20 km | 80 km | 160 km |
|---|---|---|---|---|---|
| A (frozen bed) | MOLHO | 85% | 50% | 21% | 11% |
| B (frozen bed) | MOLHO | 160% | 43% | 15% | 8.2% |
| C (sliding) | MOLHO | 0.4% | 1.4% | 0.9% | 0.6% |
| | SSA | 2.6% | 4.5% | 3.1% | 2.1% |
| D (sliding) | MOLHO | 0.8% | 1.9% | 0.9% | 0.6% |
| | SSA | 4.2% | 6.9% | 3.6% | 2.2% |

- **Sliding beds:** MOLHO is within 2% of Blatter at all wavelengths, 3 to 6 times closer
  than the SSA.
- **Frozen beds:** MOLHO is far off at short wavelengths and still 8 to 11% off at
  160 km, erring towards the SIA. (The SSA has no vertical shear and gives zero.)
- The second item comes from the *viscosity*, not from the vertical profile: with a
  linear rheology the differences are 30% and 47% at 5 km and 0.2% at 160 km. A likely
  explanation (not tested): one viscosity per column, computed from a depth-averaged
  strain rate dominated by shear, makes the whole column soft, so membrane stresses
  carried by the stiff upper part of the real column are underestimated.
- The linear case also checks this implementation against an independent one: MOLHO with
  `n = 1` has to converge to Blatter as `H / L` goes to zero, and it does.

No comparison to GLIDE's own output was made.

### 7.5 Things that needed care

1. **The basal velocity is a difference of two unknowns.** With "no slip" written as
   `beta = 1e16` Pa a/m (PISM's ISMIP-HOM A and B) round-off errors in `beta (U - U_d)`
   stop Newton's method. `molho` limits `beta` (`-beta_max`, `1e8` Pa a/m by default) and
   says so in its output. Unknowns `(U_b, U_d)` would avoid this; GLIDE's choice was kept
   so that equations can be compared term by term.
2. **Smoothers have to treat the unknowns at a node together.** With a strong bed the
   coupling `beta (U - U_d)` dominates the matrix: GAMG with Chebyshev/Jacobi smoothing
   needs 5732 KSP iterations for ISMIP-HOM A at 80 km, with point-block Jacobi 72.
3. **The scale of equations at prescribed degrees of freedom.** With `-ssa` half of the
   unknowns are pinned. Ones on the diagonal next to entries of about `1e16` spoiled the
   eigenvalue estimates of the Chebyshev smoother, and linear solves took thousands of
   iterations. The equations are `s (x - b) = 0` with a typical stiffness `s`
   (`MolhoApp::prescribed_scale`).

### 7.6 Preconditioners, and what GPUs needed

The default is GMRES with GAMG. `-molho_pc_type mg` is geometric multigrid on the finest
levels with GAMG on the coarsest; it takes fewer iterations and less memory.

- **The smoother** is `pbjacobi_spmv` (`src/pbjacobi.cc`): point-block Jacobi that
  stores the inverse 4 x 4 blocks as a block-diagonal matrix of the type of the Jacobian
  and applies it with `MatMult()`, so it runs wherever the matrix does. PETSc's
  `pbjacobi` fails with GPU matrices on several ranks (`petsc-4`, section 9): 11 of 86
  tests failed with it. On CPUs the two give the same iteration counts. Its setup runs
  on the host (event `PBJacobiSpMVSetUp`): 0.96 s of a 4.09 s solve at 800 x 800 on one
  card, after an optimization that cut it from 3.0 s.
- **Block sizes.** On one GPU rank PETSc's interpolation loses its block size and
  Galerkin coarse operators with it (`petsc-1`): 161 instead of 69 KSP iterations.
  `molho_create_interpolation()` sets the block size of the interpolation, and the
  products inherit it. The Blatter solver's workaround (set block sizes after the setup,
  rebuild GAMG) hung for small problems here (PETSc issue #2018).
- **Memory.** With GAMG on the finest level one L40S needs 27.0 GB for 500 x 500 nodes
  (1 million unknowns), all of it work buffers of GAMG's matrix products, and
  1000 x 1000 does not fit. With geometric multigrid and Galerkin products: 11.8 GB, and
  2.80 s instead of 3.67 s. On two cards the Galerkin products fail at 800 x 800
  (`petsc-5`).

**Multigrid without matrix products.** GLIDE never assembles a matrix: it applies its
operator on each grid and averages coefficients onto coarse grids. Two variants of that
exist here (`src/molho/levels.cc`):

- `-molho_pc_mg_galerkin none`: Jacobians assembled on all levels (both assembly paths);
- `-mg_matrix_free` (libCEED): a matrix on the coarsest level only, for GAMG. On the
  other levels libCEED applies the Jacobian, and the smoother gets its diagonal blocks
  without a matrix.

How it works:

- PETSc asks for the operator of a coarse level by calling the Jacobian callback of the
  SNES with the coarse grid and the restricted solution. Each coarse grid gets its own
  context (`MolhoApp`: grid, inputs, masks, libCEED operators), so the code computing
  Jacobians is the same on all levels. A coarsening hook replaces `DMCreateMatrix()` of
  coarse grids: it returns a matrix with libCEED's sparsity pattern or a matrix-free
  operator.
- Inputs (thickness, hardness, yield stress) are restricted from the next finer grid by
  weighted averages (or injection, `-coarse_inputs injection`).
- The smoother of a matrix-free level: nodes get the colour `(i mod 2) + 2 (j mod 2)`, so
  the four nodes of an element have four colours, and 16 applications of the Jacobian (4
  colours, 4 components) give all diagonal blocks. Two libCEED operators with one node
  per "element" invert the blocks (Gauss-Jordan in a QFunction) and multiply by them: no
  matrix, nothing on the host. (`-mg_probe_blocks 0` uses
  `CeedOperatorLinearAssemblePointBlockDiagonal()` and inverts on the host instead; it
  is slower and needs twice the memory.)

Checks: on each of three levels the Jacobian assembled by libCEED equals the native one
to `2e-15`, the matrix-free product equals the assembled one to `3e-16`, and the smoother
equals the one built from the matrix to `5e-12` (`molho.levels.*`). Native assembled,
libCEED assembled and matrix-free are one preconditioner: the same iteration counts and
solutions (`molho.matrix_free.*`). Against Galerkin coarse operators the iteration counts
agree to within 1 (ISMIP-HOM A and C, 160 x 160, 1 and 6 ranks).

One L40S unless noted, ISMIP-HOM C, 800 x 800 nodes at 1 km spacing (2.56 million
unknowns), 4 levels, `-solves 3`; times of the second solve:

| | SNES / KSP | first solve | solve | linear solves | PC setup | Jacobians | GPU memory |
|---|---|---|---|---|---|---|---|
| Galerkin | 7 / 61 | 4.11 s (+ 5.69 s) | 3.17 s | 0.96 s | 1.40 s | 0.77 s | 27.5 GB |
| matrix-free, `-mg_probe_blocks 0` | 7 / 60 | 6.79 s | 3.26 s | 1.53 s | 1.69 s | 0.02 s | 7.7 GB |
| matrix-free (the default) | 7 / 60 | 8.59 s | 2.53 s | 1.51 s | 0.97 s | 0.02 s | 3.7 GB |
| 2 cards, matrix-free | 7 / 63 | 3.46 s | 1.68 s | 0.99 s | 0.67 s | 0.01 s | 2.6 + 2.2 GB |

(5.69 s: `MatSetPreallocationCOO()` of the Jacobian, before the first solve.)

- Matrix-free multigrid is 1.25 times faster than Galerkin coarse operators and needs 7.5
  times less memory. Linear solves are 1.6 times slower (a product by libCEED against one
  by cuSPARSE); the setup and the Jacobians more than make up for it.
- The first solve takes 6 s longer than a later one: creation of the levels and the
  first use of each operator (each level compiles its own kernels).
- Assembling on all levels is the slowest variant on a GPU (8.6 s for a single solve
  where Galerkin took 4.1 s): Galerkin products are cheap there compared to assembling
  and inserting coarse matrices.
- On CPUs matrix-free multigrid saves memory, not time: half the memory and 2 to 2.5
  times the time (a matrix-free product of Q1 elements costs about 5 assembled ones).
  Assembling on all levels costs the same as Galerkin products.
- Not done: storing the linearization at quadrature points once per Newton step instead
  of recomputing it in every product; sharing compiled kernels between levels.

### 7.7 Cost

ISMIP-HOM C at 1 km spacing, solves from zero, SNES rtol 1e-6, KSP rtol 1e-5.

- Laptop, 6 ranks, native assembly, 400 x 400: Blatter (10 levels, production solver)
  33.8 s, MOLHO 3.4 s (geometric multigrid + GAMG) to 4.0 s (GAMG). MOLHO is 8 to 10
  times cheaper: 5 times fewer unknowns, fewer Newton steps, a cheaper Jacobian.
  Maximum surface speeds: 483.0 (Blatter) and 484.5 m/year (MOLHO).
- As for Blatter, libCEED's CPU assembly is slower than the native loops (9 Jacobians
  of a 400 x 400 run: 1.56 against 0.82 s) and the cost is in the linear solver.
- chinook, 800 x 800 (Blatter: the second time step, section 6.4; MOLHO on GPUs: the
  second solve, section 7.6):

  | | SNES / KSP | solve | GPU memory |
  |---|---|---|---|
  | Blatter (x 10 levels), 48 cores | 10 / 36 | 29.1 s | |
  | Blatter, 4 cards | 10 / 54 | 9.1 s | 36 to 38 GB each |
  | MOLHO, 48 cores (native, Galerkin) | 7 / 65 | 3.74 s | |
  | MOLHO, 1 card, Galerkin | 7 / 61 | 3.17 s | 27.5 GB |
  | MOLHO, 1 card, matrix-free | 7 / 60 | 2.53 s | 3.7 GB |
  | MOLHO, 2 cards, matrix-free | 7 / 63 | 1.68 s | 2.6 + 2.2 GB |

  MOLHO is 7 to 8 times cheaper than Blatter on the 48 cores. For MOLHO one card is
  1.5 times faster than the 48 cores at this size, and two cards are 2.2 times faster.

### 7.8 Ice margins: the whole grid and a thin-ice regularization

GLIDE's way, chosen over PISM's (ice-free nodes dropped, a boundary condition at the
front) because of GPUs: the equations are solved at all nodes, ice-free ground included,
so the set of elements never changes and libCEED operators, sparsity patterns and
multigrid levels survive a moving margin. Options: `-H_reg` (m), `-H_reg_strain_rate`
(1/year).

What changes in the equations (header of `qfunctions/molho-common.h`; formulas from
GLIDE's `stress.cu` and `viscosity.cu`):

- `1 / H^2` becomes `D = 1 / (H^2 + H_reg^2)` in the effective strain rate, and
  `eta / H` becomes `eta H D` in the equation of `U_d`: the pair the functional needs,
  so the Jacobian stays symmetric.
- With that alone nothing resists `U_d` where `H = 0`. A "spring" is added: the
  coefficient of `U_d` is `4 kappa_2 (eta H D + sigma)` with
  `sigma = eta_0 (H_eff - H) D`, `H_eff = sqrt(H^2 + H_reg^2)`, where `eta_0` is a
  viscosity that does not depend on the solution.
- Nothing else: the driving stress `rho g H grad(s)` needs no boundary condition at a
  margin on land, membrane stresses vanish with `H`, and on bare ground the equation of
  `U` is `beta U_b = 0`. So the yield stress has to be positive at ice-free nodes
  (checked).

The test problem (`-problem dome`, `tests/molho/dome.opts`): a dome on a flat bed in a
square domain that is not periodic, by default the steady state of the isothermal SIA,
whose margin is a cliff (about 800 m of ice next to none on a 5 km grid). `H_0` = 3000 m,
`R` = 240 km, a uniform basal resistance, 56% of the nodes ice-free. There is no
exact solution; MOLHO is compared to the SIA with sliding where `0.25 R < r < 0.75 R`.

Checks (laptop; 25 tests, `molho.*dome*` and `molho.*thin_ice*`):

- Operators: all the checks of section 7.3 and of multigrid levels pass on the dome
  (1.7e-15 for Jacobians), on 1 to 4 ranks. The code for grids that are not periodic had
  never run before.
- The manufactured solution with `-H_reg 1000`: second order (rates 2.00 and 2.01).
- The dome is within 0.5 to 0.8% of the SIA on grids from 65 to 1025 nodes per side
  (`H_reg` = 25 m); basal velocities agree to 0.3%. The difference is the spring: 0.08%
  with `H_reg` = 10 m, 3.3% with 50 m, 12% with 100 m.
- Newton converges in 8 iterations on all these grids, and with `-ssa`, a frozen bed,
  `q = 0.25` and the regularized Coulomb law (7 to 12).

Two things needed care.

**The spring is 100 times too stiff with PISM's viscosity regularization.** GLIDE uses the
viscosity at zero strain rate for `eta_0`, and its regularization corresponds to a strain
rate of 1e-3 1/year (my reading of its examples); PISM's is 1e-6 1/year, which with
`n = 3` makes `eta_0` 100 times larger. The dome was then 43% slower than the SIA. So the
strain rate that defines `eta_0` is a parameter of its own (`-H_reg_strain_rate`, 1e-3
1/year by default: GLIDE's behaviour). The spring decays slowly with thickness: with the
defaults the ice is 0.5% slower where it is 2.2 km thick and 2.6% slower where it is
1.3 km thick. Thinner ice was not looked at: for a glacier a few hundred meters thick
`H_reg` or the strain rate has to be chosen with that in mind.

**Coarse grids must not recompute the spring from the averaged thickness.** At the cliff
the average of zero and 800 m is 400 m, the spring of 400 m of ice is next to nothing,
and the spring of the ice-free node is lost: multigrid with operators computed on coarse
grids needed three times the iterations of Galerkin coarse operators (119 instead of 40).
Fix: `sigma` is a nodal input field, computed from the thickness on the finest grid,
*averaged* onto coarse grids and interpolated to quadrature points. KSP iterations
(tolerances 1e-6 / 1e-5) after the fix:

| | 129 x 129 | 257 x 257 | 513 x 513 | 1025 x 1025 |
|---|---|---|---|---|
| Galerkin | 40 | 39 | 34 | 52 |
| coarse grids, assembled | 40 | 39 | 37 | 52 |
| matrix-free | 40 | 39 | 37 | 52 |

A test compares the counts to Galerkin's (`run_test.py matrix_free
--galerkin-ksp-slack`).

On GPUs (chinook, L40S, `/gpu/cuda/gen`): the 23 margin tests of the GPU build pass. The
dome on 769 x 769 nodes (2.4 million unknowns, 833 m spacing), 4 levels, `-solves 3`,
times of the second solve (the third agrees to 0.004 s):

| | SNES / KSP | first solve | solve | linear solves | PC setup | Jacobians | GPU memory |
|---|---|---|---|---|---|---|---|
| 1 card, Galerkin | 8 / 40 | 4.30 s (+ 8.64 s) | 2.87 s | 0.62 s | 1.41 s | 0.80 s | 25.5 GB |
| 1 card, matrix-free | 8 / 40 | 4.85 s | 2.01 s | 0.97 s | 0.99 s | 0.02 s | 3.5 GB |
| 2 cards, matrix-free | 8 / 40 | 4.67 s | 1.35 s | 0.61 s | 0.71 s | 0.01 s | 2.5 + 2.0 GB |

(8.64 s: `MatSetPreallocationCOO()` of the Jacobian.) The same iteration counts in all
three, as on CPUs; matrix-free multigrid is 1.4 times faster than Galerkin coarse
operators and needs 7 times less memory, as without a margin (section 7.6). The
difference from the SIA is 0.77% (`U`) and 0.80% (`U_d`), equal in all three runs to 9
digits.

Limits:

- Floating ice, calving fronts and open water: section 7.10.
- A plastic bed weaker than the driving stress under the whole dome has no solution the
  solver finds (Newton diverges with a direct solver, too): nothing holds the dome.
- At the edge of a domain that is not periodic the natural boundary condition applies.
  Not tested with ice at the edge.

### 7.9 Rock cannot push ice

On the whole grid the surface elevation of an ice-free node is the one of the rock. Next
to rock that stands above the ice (a nunatak, a fjord wall) the driving stress
`rho g H grad(s)` then contains the height of the rock and pushes the ice away from it,
harder on a finer grid. (PISM's finite element solvers leave out elements with ice-free
nodes, so they never see it.) GLIDE's remedy (`stress.cu`): at the facet between two
cells, the part of a cell's base that stands above the other cell's surface is removed
from its surface, `s_eff = s - clip(base - s_other)`. The clip is zero unless a base is
above a surface and has a continuous derivative (`e^2 / (2 d)` up to `d` = 20 m,
`e - d / 2` beyond).

Here (`molho_rock_clip()` in `grid.cc`; `-rock_clip d`, on by default with GLIDE's `d`):

- The gradient of a Q1 function is made of its differences along the four edges of an
  element, so GLIDE's rule for a pair of cells is applied to the pair of nodes of each
  edge. Nothing else is needed: no list of margin elements, no node types.
- It is a correction of the load vector that is exactly zero where nothing is clipped:
  every earlier test gives the result it gave before. The Jacobian does not change.
- libCEED: the corrections belong to an element (two values at each of its four nodes),
  so they are a field with a strided restriction, i.e. one that is not continuous across
  elements, evaluated with the usual basis. They are computed on the host, once per
  geometry.

The test (`tests/molho/nunatak.opts`): the dome with a pillar of rock, 30 km in radius,
that stands 1500 m or more above the ice around it. Largest basal speed (m/year) within
75 km of its center:

| | 65 x 65 (10 km) | 129 x 129 (5 km) |
|---|---|---|
| rock flush with the ice surface, no clip (what a nunatak should act like) | 22.2 | 27.7 |
| pillar 4000 m or 8000 m high, clip | 22.6 | 27.9 |
| pillar 4000 m high, no clip | 255 | 479 |
| pillar 8000 m high, no clip | 899 | 1801 |

- With the clip the solution does not depend on the height of the pillar (2e-15) and is
  within 1.1% of the one with flush rock (depth-averaged velocity near the pillar).
- 200 m of ice on top of the pillar (a base above the surface of the ice next to it):
  independent of the height, too. Without the clip: 14,000 to 120,000 m/year.
- Multigrid is not affected: 40 KSP iterations with Galerkin coarse operators, operators
  on coarse grids and matrix-free levels (129 x 129), as without the pillar.
- 14 tests (`molho.*nunatak*`), among them one that solves with two heights and requires
  equal solutions with the clip and different ones without. The 12 of them that the
  GPU build has pass on chinook (L40S, both CUDA backends).

Limits:

- Ice on a terrace drives the element next to it with the mean thickness of that
  element (GLIDE's `H_avg H_upper / dx`), so at such a cliff the result depends on the
  grid, as it does at the cliff of the dome's margin: with 200 m of ice on the pillar
  the ice next to it moves at 771 m/year on the 10 km grid and at 1297 on the 5 km one.
- Tested with this pillar only: no real topography, no fjord.
- GLIDE needs the continuous derivative because it solves for the thickness, too.
  Nothing here differentiates with respect to the thickness.

### 7.10 Floating ice, the grounding line and open water

GLIDE's treatment, and it needs almost no code (`molho_flotation()` in `grid.cc`, one
line in the sliding law). With `r = rho_i / rho_w` and the water depth `d`, the
"flotation excess" `z = r H - d` decides everything, at nodes:

- Surface elevation: `max(bed + H, sea level + (1 - r) H)`, for grounded ice, floating
  ice, bare ground and open water (`H = 0`: the sea level). GLIDE blends the two with a
  logistic function because it differentiates with respect to `H`; here `H` is an input.
- Basal yield stress: multiplied by `xi^p`, `xi = z / (r H)` limited to [0, 1]
  (`-flotation_p`, default 1). Zero for floating ice; in the element with the grounding
  line it goes to zero linearly.
- Water drag (`-water_drag`, Pa a/m): a linear drag added to the basal resistance
  everywhere. It is all that holds the velocity in open water, so the solver asks for it.
- The calving front needs no boundary condition and no list of front faces: the driving
  stress of the element between the last ice node and the first water node, integrated,
  is `rho g (1 - r) H^2 / 2`, the force of the usual condition.
- Options: `-sea_level` (any problem), or `-problem marine`, which has an ocean.
- Coarse grids get these inputs by averaging, as before (GLIDE restricts its flags, too).

Checks (`tests/molho/marine.opts`: a slab 300 m thick on a bed sloping down from the
center of a periodic domain, grounded up to 100 km, afloat up to the front at 140 km,
open water beyond; as a strip and as a disc):

- An unconfined shelf of uniform thickness has the strain rate
  `(rho g (1 - r) H / (4 B))^n` everywhere (Weertman). The SSA (`-ssa`) reproduces it
  to 5e-6 with a water drag of 1e-6 Pa a/m, and the difference is proportional to the
  drag: floating surface, front force and zero drag are right. With the deformational
  velocity: 2e-4 (it is not zero at the grounding line and stiffens the ice near it).
- Speed at the grounding line (strip, m/year) at 10, 5, 2.5, 1.25 and 0.625 km:
  400, 497, 506, 509, 509 with `-flotation_p 1`. With `-flotation_p 0` (full drag up to
  the grounding line): 77, 84, 82, 72, 61, i.e. not converged; this is the known
  sensitivity to an abrupt change of the drag, and `p = 1` hides it by construction.
- 22 tests (`molho.*marine*`, `molho.verify.dome.sea_level`): operators on 1 to 4
  ranks, all CPU backends, coarse levels; the shelf's strain rate; libCEED versus native;
  matrix-free multigrid. Not run on a GPU yet (nothing new for a GPU: one more number
  in the context).

What to know before using it:

- **The water drag is not small on a shelf.** Strain rate of the test's shelf (40 km
  long, about 2000 m/year) relative to Weertman's, at the grounding line and at the
  front: 0.96 and 0.99 with 0.009 Pa a/m; 0.73 and 0.95 with 0.09 (GLIDE's default,
  `1e-5` in its units); 0.16 and 0.77 with 0.9 (its Greenland examples). GLIDE applies
  it everywhere; applying it only where there is no ice would avoid this, at the price
  of a field instead of a number.
- **Multigrid: coarse operators computed on coarse grids lose on a shelf.** The disc,
  KSP iterations of 8 Newton steps at 64, 128 and 256 nodes per side: Galerkin 57, 74,
  74; rediscretized or matrix-free 83, 104, 129. Without the shelf (front at the
  grounding line, 128): 49. Not investigated; the averaged inputs at the front are the
  first suspect, as at the land margin (section 7.8), which the spring fixed.
- Velocities at open-water nodes mean nothing: only the water drag acts there, a mass
  matrix, and the values oscillate from node to node. They do not affect the ice.
- No sub-grid grounding line position beyond the linear interpolation of the yield
  stress, no buttressing test, no comparison to PISM's SSA on a marine problem.

### 7.11 Not done

- Dirichlet boundaries, real geometries.
- A comparison of `-ssa` to PISM's SSAFEM on the same problem.
- A comparison to GLIDE's output.

## 8. Open questions

- Whether the GPU solver setup holds up for real geometries with ice shelves, and from
  warm starts (all GPU runs here are ISMIP-HOM from zero velocity).
- Why libCEED's CPU assembly is slower than PISM's loops at larger sizes.
- Whether PETSc `main` still has the problems of section 9 (not checked), and whether the
  two that were not searched for are known (`petsc-4`, `petsc-5`).
- Licensing: files lifted from PISM carry its GPL-3 headers. libCEED is BSD-2. Sharing
  this directory with libCEED developers as it is works; contributing parts of it to
  libCEED (e.g. as an example) would need the PISM authors to relicense those files.

## 9. Reports for PETSc and libCEED

No pull request or merge request was opened for either library, and no fix was written:
what exists are **drafts of seven bug reports** in `upstream/`, with standalone
reproducers. **None was submitted.** (The only fix that went upstream anywhere is PISM's
own pull request 603, item 10 of section 4.) libCEED uses GitHub issues, PETSc GitLab
issues. All were seen with PETSc 3.26.2 and libCEED 1.1.2.

**`libceed-1-unchecked-kernel-launches.md`** (libCEED, `/gpu/cuda/ref`; not reported; no
reproducer possible without a mismatched toolkit).
The wrappers of the precompiled vector kernels launch a kernel and return success without
checking `cudaGetLastError()`, so when the kernels could not be loaded
`CeedOperatorLinearAssemble()` returned a matrix of zeros and no error. The draft
suggests checking after each launch; here libCEED is built with `CUDA_TARGETS`, which
avoids the failed launches.

**`libceed-2-assembly-after-apply.md`** (libCEED, `/gpu/cuda/ref`; the CPU version was
issue #1947, fixed by #1948; reproducer `libceed-assemble-after-apply.c`).
QFunction assembly assumes that the buffers of active inputs are zero, but
`CeedOperatorApplyAdd_Cuda()` writes to them, so an assembly that follows an application
of the same operator is wrong (5e-7 relative here). The draft suggests clearing the
buffers at the start of each assembly, as #1948 did for CPUs; `ceed_jacobian()` applies
the operator to a zero vector first.

**`petsc-1-galerkin-block-size.md`** (PETSc, `seqaijcusparse`; not reported; related
merge requests !8098, !8143; reproducer `petsc-coo-galerkin.c`).
`MatConvert_SeqMAIJ_SeqAIJ()` does not set block sizes, so on one GPU rank the
interpolation of a DMDA with several unknowns per node, and every Galerkin coarse
operator, has block size 1, and GAMG treats the unknowns of a node as unrelated (906
instead of 77 KSP iterations, no error). The draft names a one-line fix
(`MatSetBlockSizes()` in that function); here block sizes are set by hand
(`fix_level_block_sizes()` for Blatter, `molho_create_interpolation()` for MOLHO).

**`petsc-2-ptap-after-coo.md`** (PETSc, `seqaijcusparse`; possibly the same as PETSc
issue #2018: read that first; reproducer `petsc-coo-galerkin.c`).
The first `MatPtAP()` (`MAT_INITIAL_MATRIX`) returns a matrix of zeros if the values of
`A` exist on the GPU only, i.e. after `MatSetValuesCOO()` or if `A` is a product itself,
so the first multigrid preconditioner of a solve has zero coarse operators. Here the
Jacobian is copied to the host once after the first assembly (`-coo_sync_host_once`).

**`petsc-3-axpy-compressed-row.md`** (PETSc, `seqaijcusparse`; not reported; reproducer
`petsc-axpy-compressed-row.c`).
`MatAXPY()` with `SUBSET_NONZERO_PATTERN` passes the full number of rows to cuSPARSE
together with the row offsets of a matrix in compressed row storage, and reads out of
bounds (`cudaErrorIllegalAddress` in the setup of GAMG) when most rows are empty, as the
rows of ice-free nodes are. The draft suggests full row offsets or a fall-back to the CPU
routine; here the marine case runs with `-bp_mg_coarse_pc_gamg_agg_nsmooths 0`.

**`petsc-4-pbjacobi-mpiaijcusparse.md`** (PETSc, `mpiaijcusparse`; tracker not searched
yet; reproducer `petsc-pbjacobi-block-size.c`).
The sequential diagonal block of a parallel GPU matrix has block size 1, and
`PCSetUp_PBJacobi_CUDA()` takes the inverse blocks from it but the block size from the
parallel matrix, so it reads past the end of the array: a crash or a wrong
preconditioner on two or more GPU ranks. Here MOLHO uses its own point-block Jacobi
(`pbjacobi_spmv`).

**`petsc-5-ptap-two-gpus.md`** (PETSc, `mpiaijcusparse`; tracker not searched yet;
reproducer `petsc-ptap-two-gpus.c`).
`MatPtAP()` on two ranks with one GPU each fails with
`CUSPARSE_STATUS_INSUFFICIENT_RESOURCES` in `MatProductSymbolic_MPIAIJBACKEND()` at
300 x 300 x 10 while most of the GPU memory is free; the cause is not known. Here it is
avoided by not computing Galerkin products (operators assembled on coarse grids,
matrix-free multigrid).

Already reported by others: **PETSc issue #2018** ("CUDA: deadlock in
`cusparseSpGEMM_compute` from `MatProductSymbolic_ABC_Basic`", open when read on
2026-12-14). In the symbolic phase of `MatPtAP()` host values of an intermediate product
are allocated, never set and copied to the GPU, and cuSPARSE never returns if they hold
certain bit patterns. It explains the hangs in GAMG setups seen here (they go away with
`MALLOC_PERTURB_=255`, section 4.1); a comment for that issue is not drafted, and
`upstream/petsc-gamg-rebuild.c` does not reproduce the hang.
