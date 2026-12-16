# Porting PISM's Blatter solver to libCEED: notes from the mini-app

These notes record what it took to move the residual and Jacobian of PISM's Blatter-Pattyn
solver (`src/stressbalance/blatter/`) to libCEED in a standalone setting, and what a port
*inside* PISM would need on top of that. Read [README.md](README.md) first.

## 1. Status

Done and tested on CPUs (macOS/arm64, PETSc 3.26.2, MPICH, libCEED 1.1.2; backends
`/cpu/self/{ref,opt}/{serial,blocked}`; 1, 2 and 4 MPI ranks):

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
| libCEED solutions versus PISM | same as the native path |

All of this is in `ctest`: 443 tests of the Blatter solver (and 108 of the MOLHO solver,
section 7), all passing. (On a heavily loaded machine a few
parallel tests timed out or ended with an MPICH error in `MPI_Finalize` after printing
correct results; they pass when rerun.)

Done and tested on a GPU (Linux, NVIDIA RTX 3090, driver 580.196 supporting CUDA 13.0;
PETSc 3.26.2 from conda-forge, build `cuda13_real`, with `cuda-version` pinned to 13.0;
MPICH, not GPU-aware; libCEED 1.1.2 built from source; backends `/gpu/cuda/gen` and
`/gpu/cuda/ref`; PETSc vectors of type `cuda`, matrices of type `aijcusparse`; 1, 2 and
4 ranks sharing the one GPU):

- the same test suite, configured for the two CUDA backends: 287 tests, all passing
  (including the 22 tests of the marine case, i.e. the 100-point quadrature).
  Operator-level agreement with the native (CPU) code is the same as on CPUs: residuals
  and Jacobians to 1e-14 or better, matrix-free versus assembled to 1e-15;
- no changes to QFunctions were needed. The driver code needed three workarounds, one
  for libCEED and two for PETSc (section 4.1).

Timings of residual and Jacobian evaluations on the GPU are in section 6.2. A solver
setup that runs on the GPU (the production setup with Chebyshev/Jacobi instead of SOR
smoothing) is in section 6.3. The tests themselves use SOR and LU, which PETSc runs on
the CPU.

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
| coarse levels: rediscretization using restricted geometry and hardness | the same | Galerkin coarse operators (`-bp_pc_mg_galerkin both`) |

## 3. The two ingredients

### 3.1 Element restrictions (`ceed/setup.cc`, `create_element_lists()`)

- **L-vector = DMDA local vector.** The index of the node `(i, j, k)` is
  `((j - gys) * gxm + (i - gxs)) * gzm + (k - gzs)` using *transposed* DMDA info
  (`grid_transpose()`), i.e. z varies fastest, then x, then y. Degrees of freedom are
  interlaced: `offsets = 2 * node`, `comp_stride = 1`.
- **Ownership.** PISM loops over all elements touching owned nodes and discards rows of
  nodes it does not own. For libCEED each element has to appear exactly once globally: an
  element belongs to the rank owning its lower-left column of nodes `(i, j)`. Then
  `DMLocalToGlobal(ADD_VALUES)` sums contributions across ranks. This needs a stencil
  width of 1, which is what PISM uses.
- **Node order within an element.** libCEED's tensor bases want lexicographic order (the
  first reference coordinate varies fastest), PISM's `Q1Element3` uses counter-clockwise
  order in each horizontal layer. Getting this wrong silently swaps basis functions; the
  operator-level comparison (`-verify`) catches it immediately.
- **Ice-free elements are simply not in the list.** No `if (exterior_element(...))` in the
  kernels. The price: the list depends on geometry, so in PISM restrictions (and
  everything built from them) have to be rebuilt whenever the ice extent changes, i.e.
  potentially every time step. Building them is a loop over 2D columns on the host.
- **Faces are separate operators** over lists of 4 nodes: bottom faces (sliding), top
  faces, lateral faces at the marine margin. The order of face nodes is chosen so that
  the cross product of tangents is the outward normal. PISM's predicates
  (`marine_boundary()`, node types) select faces on the host.
- **Nodal inputs use the same node lists.** Coordinates, surface elevation, `tauc`, the
  floatation function, sea level and ice hardness live in one "geometry" L-vector with 8
  values per node; a field is selected by `offsets = 8 * node + first_component`.
  In particular the vertical coordinate is *data* (`z = bed + H * k / (Mz - 1)`): the
  QFunctions know nothing about sigma coordinates or columns.

### 3.2 QFunctions (`ceed/qfunctions/*.h`)

Eleven small functions, under 300 lines of C, each a direct transcription of the body of
the innermost loop of the corresponding PISM method. What changed relative to PISM:

- **No loops over test and trial functions.** A QFunction returns the "flux" at a
  quadrature point; libCEED applies the transpose of the basis. The Jacobian is the
  *action* of the linearization on an increment (with the current state as a second,
  passive input), not a 16x16 element matrix. PISM assembles the upper triangle of the
  element matrix and symmetrizes; here symmetry is a property of the formula.
- **No virtual calls.** Everything a kernel needs is in `BlatterContext`
  (`qfunctions/common.h`, 12 numbers) or comes in as data at quadrature points:
  - the flow law: PISM calls `FlowLaw::effective_viscosity()`, which is one formula for
    all flow laws (they differ in how *hardness* depends on enthalpy and pressure).
    Hardness is a nodal field interpolated to quadrature points, exactly as in PISM, so
    no flow-law object is needed in a kernel;
  - the sliding law: three formulas selected by an integer in the context (an `if` in the
    kernel; fine on GPUs);
  - Newton versus Picard: a factor (0 or 1) in the context multiplying the terms
    containing the derivative of the viscosity.
- **Context fields are registered** (`newton`, `viscosity_eps`), so they can be changed
  without rebuilding operators. PISM's parameter continuation (decreasing the viscosity
  regularization) would use this.
- **The same helper functions are used by the native path.** `blatter_viscosity()` and
  `blatter_sliding()` are compiled into both, which is why the two paths agree to
  round-off, and a small demonstration of what the "pointwise kernel" layer of the FEM
  unification proposal would look like.

## 4. Things that needed care

1. **Solution-independent terms go into a load vector.** Driving stress, ocean pressure
   and all manufactured sources do not depend on the velocity, so they are applied once
   during setup: `F(u) = A(u) + load`. This removes them from the nonlinear iteration
   (and from the GPU). Signs follow PISM: volume and lateral terms are added, top and
   bottom Neumann terms are subtracted.
2. **Dirichlet and ice-free nodes are handled with vectors, not in kernels.**
   With a mask `M` (0 at prescribed nodes) and boundary values `b`:
   residual `F = M (A(M x + b) + load) + (I - M)(x - b)`,
   Jacobian `J = M A'(M x + b) M + (I - M)`. This reproduces PISM's rows (`x - u_bc`,
   unit diagonal, eliminated columns) exactly and runs on a GPU without changes. In the
   assembled matrix, entries in eliminated rows and columns get the index -1 (ignored by
   `MatSetPreallocationCOO()`); one diagonal entry per prescribed degree of freedom is
   appended to the COO list.
3. **Jacobian assembly.** `CeedOperatorLinearAssembleSymbolic()` gives rows and columns in
   L-vector numbering; `ISLocalToGlobalMappingApply()` converts them to PETSc's global
   numbering once; then every Newton step is `CeedOperatorLinearAssemble()` +
   `MatSetValuesCOO()`. A composite operator (volume + basal) is assembled in one call.
   Off-process entries are fine (the COO interface communicates them).
4. **Quadrature at grounding lines and partially submerged faces.** PISM switches from
   the 2x2 Gaussian quadrature to a 10x10 midpoint rule where the integrand is
   discontinuous: on bottom faces of elements containing the grounding line (basal
   sliding stops where ice floats) and on lateral faces crossing sea level (the ocean
   pressure). In a real geometry this is every grounding-line cell and one face in every
   column at a calving front. In libCEED this is a second basal and a second lateral
   sub-operator over just those faces, with a basis that has the same nodes and the
   10x10 rule (`CeedBasisCreateTensorH1()` with custom quadrature points and weights;
   `create_face_basis()` in `ceed/setup.cc`). Restrictions select the faces; the lists
   are built on the host using PISM's own predicates (`grounding_line()`,
   `partially_submerged_face()`). QFunctions are the same for both rules: they evaluate
   the floatation criterion and the water depth at quadrature points. A composite
   operator with sub-operators that use different quadratures is assembled in one call,
   as before.

   None of PISM's Blatter tests exercises this with real physics (the van der Veen test
   has partially submerged faces, but its lateral load is a manufactured one), so the
   test case `marine-41` was added: a synthetic marine ice sheet with an ice margin on
   land, a grounding line and a calving front that are not aligned with the grid, solved
   by PISM's `Blatter` class as it is used in real runs. On a 41 x 41 x 5 grid it has 45
   grounding-line faces and 51 partially submerged faces. Both assembly paths reproduce
   PISM's solution to 1e-14 (relative), and the libCEED residual and Jacobian agree with
   the native ones to 4e-15. With the 2x2 Gaussian rule on these faces the residual is
   off by 6e-3 and the Jacobian by 1e-3, so the tests would notice.
5. **Multigrid.** PISM rediscretizes on coarse levels. For libCEED this would mean
   operators (restrictions, quadrature data) on every level. Galerkin coarse operators
   need nothing from libCEED (only the vertical interpolation PISM already provides) and
   are already used as a run-time option in PISM runs. Iteration counts in
   the tests are similar or lower with Galerkin coarse operators (e.g. ISMIP-HOM A,
   L = 10 km, 41x41x5, two levels: 137 KSP iterations versus 165 with rediscretization
   for a relative tolerance of 1e-10). Galerkin products need the *assembled* fine-level
   matrix, which is one more reason to assemble rather than go matrix-free for Q1
   elements.
6. **QFunctions are C99, the driver is C++.** QFunction headers use variable-length array
   types to reshape their arguments and so cannot be included in a C++ translation
   unit. `ceed/qfunctions.c` compiles them as C and exports a table of
   `(function pointer, "file:name")` pairs. Helper functions with array arguments need
   the number of quadrature points `Q` as an argument (`CEED_Q_VLA` expands to `Q`).
7. **Source files are needed at run time on GPUs.** GPU backends compile QFunctions
   just-in-time from the path recorded by `CEED_QFUNCTION()` (`__FILE__`). An installed
   PISM would have to install QFunction headers and register their location
   (`CeedAddJitSourceRoot()`).
8. **Strided restrictions for quadrature data** use explicit strides (all components of
   a point are contiguous) rather than `CEED_STRIDES_BACKEND`: some of this data is read
   or written on the host (coordinates of quadrature points, face normals, manufactured
   loads), and the backend's own layout is not specified.
9. **`-snes_test_jacobian` is not informative for this problem** (for either path: both
   report the same "error" of order one). Velocities are in m/s (about 1e-6) and
   strain rates are tiny, so PETSc's finite-difference perturbations are far outside the
   range where the residual is close to linear. `-verify` contains a finite-difference
   check with an appropriate step instead.
10. **Comparisons have to exclude Dirichlet rows.** Equations are scaled by
    `rho g / softness^(1/n)` (about 6e11), so rows of free nodes are many orders of
    magnitude smaller than the "trivial" rows `x - u_bc` and unit diagonals. A norm over
    all rows hides everything interesting (the first version of `-verify` reported
    agreement to 1e-20). Free and prescribed rows are now compared separately.
11. **Two latent defects in `src/util/fem/Element.cc`** were found while lifting the
    element code (`dot()` added instead of multiplying its z terms; the top/bottom face
    normal had the wrong sign in x and y). Neither affected Blatter results, both are
    fixed in PISM's `dev` branch (pull request 603), and the lifted code here has the
    corrected versions.
12. **Marine-margin faces at Dirichlet boundaries.** In the CFBC test PISM's
    `marine_boundary()` flags faces at *both* ends of the domain; contributions of faces
    at the Dirichlet end land in rows that are overwritten. The libCEED path does the
    same (the mask removes them). Harmless, but it means "number of lateral faces" is
    not "length of the calving front".

### 4.1 Found on the GPU

13. **The CUDA toolkit must not be newer than the driver, anywhere.** The driver here
    supports CUDA 13.0. Code compiled by a newer toolkit and recompiled by the driver at
    run time is rejected with `cudaErrorUnsupportedPtxVersion` (222). This happened
    twice: with conda-forge's PETSc, whose CUDA libraries default to the newest 13.x
    (fix: pin `cuda-version=13.0`), and with libCEED's own precompiled kernels built by a
    CUDA 13.2 `nvcc` (next item).
14. **libCEED, `/gpu/cuda/ref`: failed kernel launches are not detected** (to report
    upstream). The wrappers in `backends/cuda-ref/kernels/cuda-ref-vector.cu`
    (`CeedDeviceSetValue_Cuda()` etc.) launch kernels and return 0 without checking
    `cudaGetLastError()`. When these kernels could not be loaded (item 13),
    `CeedOperatorLinearAssemble()` returned a Jacobian that was zero at free nodes
    without any error; the error surfaced later in PETSc's `MatSetValuesCOO()`, which
    does check. Building libCEED with `CUDA_TARGETS=sm_86` (the architecture of the GPU;
    `nvcc` targets an older one by default) avoids run-time recompilation of these
    kernels. `scripts/gpu-build.sh` does this.
15. **libCEED, `/gpu/cuda/ref`: assembly after an application of the same operator is
    wrong** (to report upstream). `CeedOperatorLinearAssembleQFunctionCore_Cuda()` feeds
    unit vectors to the QFunction through views of the storage of active inputs at
    quadrature points (`impl->q_vecs_in[]`). This storage is zeroed during the first
    assembly only; in later ones each step sets one component to 1 and resets the
    previous one, assuming that the rest is zero. `CeedOperatorApplyAdd_Cuda()` writes
    the active input to the same storage, so an assembly that follows an application
    (matrix-free Jacobian plus an assembled preconditioner) uses polluted inputs if an
    active input has more than two components. Here: a relative error of 5e-7 in the
    assembled matrix after an application to a vector of size 3e-6. `/gpu/cuda/gen` and
    CPU backends are not affected. Workaround in `ceed_jacobian()`: if the operator was
    applied since the last assembly, apply it to a zero vector first.
16. **PETSc 3.26.2, `seqaijcusparse`: the first `MatPtAP()` returns a zero matrix if the
    matrix was filled using `MatSetValuesCOO()`** (to report upstream; possibly PETSc
    issue #2018). PCMG computes Galerkin coarse operators using `MatPtAP()`. The first
    product (`MAT_INITIAL_MATRIX`) behaves as if it used the host copy of the matrix,
    which `MatSetValuesCOO()` does not update; it makes no difference whether the values
    passed to it are in host or in device memory. Later products (`MAT_REUSE_MATRIX`)
    are right, and so is the matrix itself. So the first multigrid preconditioner of a
    solve has zero coarse operators: in the mini-app, on one rank, the first linear
    solve took many more iterations (119 instead of 20 KSP iterations in one test) or
    did not converge, with SOR and with Chebyshev/Jacobi smoothing. Matrices filled by
    `MatSetValues()` (the native path) and `mpiaijcusparse` matrices were not affected.
    Workaround in `ceed_jacobian()`: request read access to host arrays after the first
    `MatSetValuesCOO()`, which copies values from the GPU (default for sequential GPU
    matrices; `-coo_sync_host`, `-coo_sync_host_once`). A standalone reproducer is in
    `upstream/`. (An earlier
    version of these notes blamed the diagonal used by Jacobi and SOR. That was a guess
    and it was wrong.)
17. **PETSc 3.26.2, `seqaijcusparse`: the interpolation matrix of a DMDA with more than
    one degree of freedom loses its block size, and Galerkin coarse operators with it**
    (to report upstream). On CPUs the interpolation is a MAIJ matrix with block size 2.
    With GPU matrices `MatCreateMAIJ()` converts it to `seqaijcusparse` using
    `MatConvert_SeqMAIJ_SeqAIJ()`, which does not set block sizes (the parallel version
    does), so `P` and `P^T A P` have block size 1. GAMG on the coarsest level then
    treats u and v as unrelated unknowns and builds a hierarchy with half the rows: 179
    instead of 43 KSP iterations in ISMIP-HOM C on a 100 x 100 x 10 grid, 906 instead of
    77 on 200 x 200 x 10. Removing the block size on a CPU reproduces these numbers
    exactly. Nothing fails, so tests comparing the two assembly paths cannot see this;
    the `iterations.*` tests were added to catch it. Workaround: a KSP pre-solve
    callback (`fix_level_block_sizes()` in `main.cc`) that sets block sizes of coarse
    operators and rebuilds the coarse solver once. PISM itself would need the same on a
    GPU. A standalone reproducer is in `upstream/`.
18. **Smaller things.** The options are `-bp_dm_vec_type cuda -bp_dm_mat_type
    aijcusparse` (the DM has the prefix `bp_`). PETSc refuses to run with an MPI
    library that is not GPU-aware unless `-use_gpu_aware_mpi 0` is set. Linking with
    conda compilers needs `-Wl,--allow-shlib-undefined`: `libceed.so` needs the driver's
    `libcuda.so.1`, which is outside of conda's sysroot (`CMakeLists.txt` adds this on
    Linux).

## 5. What a port inside PISM needs

In rough order:

1. **Kernels:** `qfunctions/*.h` can be used as they are. PISM's own loops could call the
   same `blatter_viscosity()`/`blatter_sliding()` helpers (as the native path does here)
   so that there is one copy of the physics.
2. **Setup in `Blatter`:** the equivalent of `ceed_setup()` called from
   `Blatter::update_impl()` after `init_2d_parameters()` and `init_ice_hardness()`, i.e.
   every time step. Inputs are exactly what PISM already has at that point: the 2D
   `Parameters` array (bed, thickness, node type, `tauc`, sea level, floatation) and the
   3D hardness array. The cost of re-creating restrictions, quadrature data and operators
   every time step (in particular on GPUs) has to be measured. If it matters: keep
   operators while the set of icy elements is unchanged and update only the geometry
   vector and quadrature data.
3. **Callbacks:** `ceed_function()` and `ceed_jacobian()` replace
   `Blatter::function_callback()` and `jacobian_callback()` (plain `SNESSetFunction()` /
   `SNESSetJacobian()` instead of the DMDA-local versions).
4. **Margin quadrature** (item 4 above): ported. The lists of grounding-line and
   partially submerged faces change with the geometry, i.e. are a part of the per-time-step
   setup of item 2.
5. **Solver logic around SNES** is untouched by the port and can stay:
   `Blatter::parameter_continuation()` and the retry logic in `update_impl()` only need
   `CeedOperatorSetContextDouble()` for `viscosity_eps`.
6. **A GPU-capable preconditioner.** PISM's default smoother (SOR) does not run on GPUs.
   Candidates: Chebyshev/Jacobi smoothing with the existing vertical semi-coarsening and
   Galerkin products computed on the device, an algebraic multigrid coarse solver.
   Deliberately not explored here.
7. **Other consumers of the element code** are not covered: the inverse/adjoint code,
   the `eta` transform (off by default), ISMIP-HOM E and other setups reading input
   files.

## 6. Performance (for orientation only)

### 6.1 CPU (laptop)

ISMIP-HOM C geometry on a 100 x 100 x 17 grid (160,000 elements, 340,000 unknowns),
4 MPI ranks on a laptop (Apple M-series) that was busy with other work, so treat these as
rough:

| | native | libCEED `/cpu/self/opt/blocked` |
|---|---|---|
| residual evaluation | 38 ms | 41 ms |
| Jacobian assembly | 250 ms | 310 ms (of which `MatSetValuesCOO()`: 55 ms) |
| Newton iterations / KSP iterations (multigrid, Galerkin) | 12 / 24 | 12 / 24 |
| setup of libCEED operators (restrictions, quadrature data, load vector) | - | 0.13 s |
| `MatSetPreallocationCOO()` | - | 0.8 s |

Observations:

- On CPUs the libCEED path costs about the same as PISM's loops. That is the expected
  outcome for Q1 elements; the point of the port is that the same code runs on GPUs.
- libCEED computes all 256 entries of each element matrix; PISM computes the upper
  triangle and symmetrizes.
- Setup of libCEED operators is cheap. Analyzing the COO sparsity pattern is not: it
  costs as much as three Jacobian assemblies. In PISM the pattern changes only when the
  set of icy elements does, so it should be re-created only then.
- The other backends (`opt/serial`, `ref/serial`, `ref/blocked`) give the same results
  and are somewhat slower.

### 6.2 GPU (workstation with an RTX 3090)

ISMIP-HOM C geometry on a 200 x 200 x 17 grid (640,000 elements, 1.36 million unknowns),
measured by `scripts/bench.sh` (`-benchmark 10`: the average of 10 evaluations after one
warm-up evaluation; no solve). 8 MPI ranks; in the GPU columns they share the one GPU
and PETSc uses `cuda` vectors and `aijcusparse` matrices:

| | native, 8 cores | libCEED `/cpu/self/opt/blocked`, 8 cores | libCEED `/gpu/cuda/gen` | libCEED `/gpu/cuda/ref` |
|---|---|---|---|---|
| residual evaluation | 107 ms | 79 ms | 6.9 ms | 14 ms |
| Jacobian assembly | 540 ms | 1218 ms | 119 ms | 140 ms |
| first residual evaluation | 0.11 s | 0.12 s | 0.34 s | 0.04 s |
| first Jacobian assembly | 0.60 s | 1.24 s | 0.96 s | 0.39 s |

Jacobian assembly on one rank (from PETSc's `SNESJacobianEval` event in an earlier
version of the script): native 3.8 s, libCEED on the CPU 7.0 s, `/gpu/cuda/gen` 0.12 s.

Observations:

- Compared to PISM's loops on 8 cores, the GPU evaluates the residual about 15 times
  faster and assembles the Jacobian about 4.5 times faster (`/gpu/cuda/gen`). Compared
  to one core the Jacobian is about 30 times faster.
- Assembly on the GPU takes the same time with 1 and with 8 ranks: it is limited by the
  GPU. What dominates it (libCEED's assembly of element matrices, `MatSetValuesCOO()`,
  the transfer of values to the host on one rank) was not measured.
- The first evaluations on the GPU include just-in-time compilation of QFunctions
  (less than a second here).
- On this machine and at this size assembly by libCEED on the CPU is about two times
  slower than PISM's loops (on the laptop, with a problem 4 times smaller, it was about
  the same). The reason was not investigated. Assembly stores all element matrices
  (640,000 x 256 values, 1.3 GB) before passing them to PETSc, so memory traffic is a
  candidate.
- A multigrid setup with a 200 x 200 x 5 coarse grid ran out of GPU memory (24 GB) in
  PETSc's LU factorization of the coarse operator: the coarse solver needs attention
  before larger problems are solved on a GPU.

### 6.3 A solver on the GPU

`scripts/solve-bench.sh`: ISMIP-HOM C on a 200 x 200 x 10 grid (360,000 elements,
800,000 unknowns) with the solver setup of real-geometry runs of PISM (Mz = 10,
coarsening factor 3; FGMRES; 3 levels of multigrid with vertical semi-coarsening and
Galerkin coarse operators; GMRES + GAMG on the coarsest level, rtol 1e-2, at most 50
iterations; SNES and KSP rtol 1e-3; Eisenstat-Walker version 3), libCEED assembly. The
only thing varied is the smoother: Richardson/SOR (production; PETSc runs SOR on the
CPU) or Chebyshev/Jacobi (runs on the GPU).

| | SNES / KSP iterations | run time | `SNESSolve` |
|---|---|---|---|
| 8 cores, SOR (the production setup) | 10 / 57 | 26.0 s | 24.4 s |
| 8 cores, Chebyshev/Jacobi, 4 iterations | 10 / 77 | 33.6 s | 32.0 s |
| GPU, SOR | 11 / 58 | 32.7 s | 24.0 s |
| GPU, Chebyshev/Jacobi, 2 iterations | 11 / 121 | 13.8 s | 5.1 s |
| GPU, Chebyshev/Jacobi, 4 iterations | 11 / 81 | 13.7 s | 4.9 s |

(1 CPU core, SOR: 10 / 55; Chebyshev/Jacobi, 4 iterations: 10 / 77.)

- With Chebyshev/Jacobi smoothing every part of the linear solve runs on the GPU
  (`-log_view`: 100% of flops, a few MB of transfers), and the nonlinear solve is about
  5 times faster than the production setup on 8 cores. Iteration counts are the ones
  seen on CPUs, but only with the workaround of item 17 in section 4.1: without it the
  GPU needed 906 instead of 81 KSP iterations.
- Where the 4.9 s go: 11 Jacobian assemblies 1.4 s, 12 preconditioner setups 2.0 s (of
  which GAMG 0.8 s), linear solves 1.4 s, 18 residual evaluations 0.08 s.
- What still moves between the GPU and the CPU: 3.6 GB of Jacobian values copied to the
  host (the workaround of item 16) and 2.2 GB during preconditioner setup. Without the
  copy (`-coo_sync_host 0`) the first linear solve does not converge in 10000
  iterations.
- These numbers were measured with a copy after each of the 11 assemblies. Copying
  after the first one only is enough (now the default; `-coo_sync_host_once`): same
  iteration counts (11 / 81), 0.3 GB instead of 3.6 GB, and in a pair of runs done one
  after the other 11 Jacobian assemblies took 0.9 s instead of 1.9 s and `SNESSolve`
  4.4 s instead of 5.6 s (0.2 s of that difference is in residual evaluations and has
  nothing to do with the copy).
- The remaining 9 s of the run are one-time costs: initialization of CUDA, setup of
  libCEED operators, just-in-time compilation, `MatSetPreallocationCOO()`.
- SOR with matrices on the GPU makes no sense: 20 of 24 s are spent in `MatSOR` on one
  core.
- On CPUs Chebyshev/Jacobi is slower than SOR, as in earlier benchmarks of PISM.
- ISMIP-HOM has no grounding line, no ice margin and constant thickness: this says
  nothing yet about real geometries. A first data point on CPUs: the production setup
  solves the synthetic marine ice sheet (`CASE=marine-41`, 101 x 101 x 10 nodes) in 19
  SNES / 19 KSP iterations with SOR and in 14 / 20 with 4 iterations of
  Chebyshev/Jacobi. Not run on a GPU yet.

The solver setup of `examples/ismip-hom/abcd` (`SETUP=ismip-hom`: GMRES; 2 levels of
multigrid, Mz = 5, coarsening factor 4; one V-cycle of GAMG on the coarsest level;
PETSc's default smoother, 2 iterations of Chebyshev/SOR; PETSc's default tolerances,
1e-8 for SNES and 1e-5 for KSP), same problem on a 200 x 200 x 5 grid:

| | SNES / KSP iterations | run time | `SNESSolve` |
|---|---|---|---|
| 8 cores, Chebyshev/SOR (as in the example) | 9 / 116 | 20.2 s | 19.4 s |
| 8 cores, Chebyshev/Jacobi, 2 iterations | 14 / 320 | 29.8 s | 29.1 s |
| 8 cores, Chebyshev/Jacobi, 4 iterations | 10 / 212 | 27.0 s | 26.3 s |
| GPU, Chebyshev/Jacobi, 2 iterations | 14 / 319 | 9.1 s | 4.6 s |
| GPU, Chebyshev/Jacobi, 4 iterations | 10 / 210 | 7.6 s | 3.4 s |

- Iteration counts on the GPU are the ones seen on 8 cores. With 4 iterations of
  Chebyshev/Jacobi the nonlinear solve on the GPU is 5.8 times faster than the setup of
  the example on 8 cores (and 7.8 times faster than the same solver on 8 cores).
- Where the 3.4 s go: linear solves 1.5 s, 11 preconditioner setups 1.2 s (of which GAMG
  0.75 s), 10 Jacobian assemblies 0.64 s, 15 residual evaluations 0.06 s.
- With 2 iterations of Chebyshev/Jacobi Newton's method needs 14 instead of 9 or 10
  steps, on CPUs and on the GPU (not looked into).

The two setups on the same grid (200 x 200 x 10, 3 levels, coarsening factor 3) and with
the same tolerances (production), on the GPU. The setup of the example needs FGMRES
here: with GMRES and these tolerances linear solves stop after one iteration and the
line search fails.

| | SNES / KSP iterations | `SNESSolve` | `KSPSolve` |
|---|---|---|---|
| production, Chebyshev/Jacobi, 2 iterations | 11 / 121 | 5.1 s | 1.5 s |
| production, Chebyshev/Jacobi, 4 iterations | 11 / 81 | 4.9 s | 1.4 s |
| ISMIP-HOM example + FGMRES, Chebyshev/Jacobi, 2 iterations | 10 / 108 | 4.3 s | 1.0 s |
| ISMIP-HOM example + FGMRES, Chebyshev/Jacobi, 4 iterations | 11 / 81 | 4.7 s | 1.2 s |

- One V-cycle of GAMG on the coarsest level is enough: linear solves are 15 to 35%
  cheaper than with GMRES + GAMG to rtol 1e-2, with the same or a lower number of
  iterations. At these tolerances this matters little, because Jacobian assembly (1.3 to
  1.4 s) and preconditioner setup (1.9 to 2.0 s) take most of the time and are the same
  in both setups.
- On one CPU core (laptop, 100 x 100 x 5 and 100 x 100 x 10 grids) the setup of the
  example is 20 to 50% faster than the production one with PETSc's default tolerances
  and Chebyshev/Jacobi smoothing; with production tolerances the two take the same
  time.
- On the GPU the preconditioner setup is now the largest part of a solve with loose
  tolerances. It is repeated for every Jacobian.

### 6.4 What a time step would cost besides the solve

In PISM the geometry changes every time step, so the libCEED objects have to be rebuilt
(or updated) before every solve. `-time_steps N` (`STEPS=N scripts/solve-bench.sh ...`)
emulates this: it repeats everything that depends on the geometry (restrictions,
quadrature data, operators, the load vector, the sparsity pattern, the matrix, the
solver) and the solve N times, keeping only the grid and the `Ceed` object. The geometry
does not change and each solve starts from zero velocity, so every step does the same
work; the first one also pays one-time costs.

On one CPU core (laptop), 100 x 100 x 10 nodes, production solver setup with 4 iterations
of Chebyshev/Jacobi, second step:

| | ISMIP-HOM C | marine ice sheet |
|---|---|---|
| libCEED setup | 0.15 s | 0.10 s |
| of which: sparsity pattern (`CeedOperatorLinearAssembleSymbolic()` and index mapping) | 0.10 s | 0.07 s |
| of which: volume operators and quadrature data | 0.05 s | 0.03 s |
| matrix: `DMCreateMatrix()` + `MatSetPreallocationCOO()` | 1.41 s | 0.91 s |
| first residual, first Jacobian after the setup | 0.04 s, 0.53 s | 0.03 s, 0.34 s |
| the solve (from zero velocity) | 10.7 s (10 Newton steps) | 5.0 s (8 Newton steps) |

- Rebuilding libCEED objects is cheap on CPUs: 1 to 2% of a solve, less than one
  Jacobian assembly.
- `MatSetPreallocationCOO()` is not: 13 to 18% of a solve started from zero, and more
  relative to a solve started from the previous velocity, as PISM does. It depends only
  on the set of icy elements and prescribed nodes, so a port should keep the matrix
  while that set is unchanged.
- The first residual and Jacobian evaluations after a setup cost the same as later ones
  on CPUs.

On the GPU (RTX 3090, `/gpu/cuda/gen`, one rank), ISMIP-HOM C, 200 x 200 x 10 nodes, same
solver setup; all three steps took the same time (12.9 s) and the same number of
iterations (SNES 11, KSP 81):

| | time |
|---|---|
| libCEED setup | 1.8 s |
| of which: sparsity pattern | 1.4 s |
| of which: volume and basal operators, quadrature data | 0.3 s |
| matrix: `DMCreateMatrix()` + `MatSetPreallocationCOO()` | 6.55 s |
| first residual, first Jacobian after the setup | 0.04 s, 0.32 s |
| second residual, second Jacobian | 0.003 s, 0.06 s |
| the solve (from zero velocity) | 4.2 s |

- **The setup takes twice as long as the solve** (8.4 s versus 4.2 s), and three quarters
  of it is the creation of the matrix, which runs on the host. Not re-creating the
  matrix (see below) is the most important optimization of a GPU port, ahead of
  anything in the solver.
- New operators cost about 0.04 s (residual) and 0.25 s (Jacobian) at their first use,
  in every step. The second number includes the copy of the Jacobian to the host (about
  0.1 s, item 16 of section 5). So libCEED does not spend seconds re-compiling kernels
  for operators that are re-created with the same QFunctions.
- This measurement needed a correction of the workaround for item 16: the copy to the
  host has to follow the assembly that precedes the first `MatPtAP()`. With an earlier
  assembly copied and a second one (with the same values) not, the first linear solve
  did not converge. See `ceed_sync_next_assembly()`.
**Keeping the matrix.** The COO pattern (the list of entries libCEED computes, in its
order) is determined by the lists of elements and faces in the operators and by the set
of prescribed nodes. `-keep_matrix` compares a hash of these to the one of the previous
setup and, if they agree, keeps the matrix and skips
`CeedOperatorLinearAssembleSymbolic()`, `DMCreateMatrix()` and
`MatSetPreallocationCOO()`. On the GPU, 200 x 200 x 10 nodes, time per step (steps 2 and
3; iteration counts do not change):

| | ISMIP-HOM C | marine (`-bp_mg_coarse_pc_gamg_agg_nsmooths 0`) |
|---|---|---|
| matrix re-created | 13.0 s (libCEED setup 1.8 s, matrix 6.6 s, solve 4.15 s) | 8.7 s (1.9 s, 4.25 s, 2.2 s) |
| `-keep_matrix` | 5.3 s (libCEED setup 0.75 s, matrix 0 s, solve 4.14 s) | 3.5 s |

- A step is 2.4 to 2.5 times faster, and the solve is now about 80% of it. (On one CPU
  core, 100 x 100 x 10 nodes: 13.4 s -> 11.9 s and 6.75 s -> 5.77 s.)
- This is the best case: the geometry does not change in this test, so every step after
  the first one keeps the matrix. In a model run a change of the ice-covered area or a
  face moving between the lists for the two quadratures (grounding line, calving front)
  changes the pattern as defined here, although most of the matrix stays the same.
**A matrix that does not depend on the geometry.** `-fixed_matrix` creates the matrix
once, with the COO pattern of *all* the elements of the grid (and of all the bottom
faces, and the diagonal), as PISM does now using the stencil of the DMDA. libCEED still
computes blocks for the current elements only; two element restrictions with one "node"
and 64 "components" per block move them to their places in the fixed list of entries, on
the device (`setup_coo_fixed()`). What is re-computed when the geometry changes is one
offset per block and the diagonal. Details:

- Two restrictions (a strided one, then the transpose of one with offsets) and not one,
  because the layout of the vector between them is up to the backend: a block is
  contiguous with CPU backends and spread out (ordered by component) with CUDA backends.

- libCEED computes the matrix of an element as a contiguous block, ordered by the
  component of the solution, the component of the residual, the row node, the column
  node; sub-operators of a composite operator follow one another. This is not
  documented, so the code checks it against `CeedOperatorLinearAssembleSymbolic()` when
  it creates the matrix.
- Prescribed nodes cannot be removed by dropping entries any more. If elements contain
  such nodes (the verification tests; not ISMIP-HOM or the marine case), values are
  multiplied by a vector of zeros and ones first.
- libCEED's offsets are 32-bit integers: 64 values per block limit one rank to about 8
  million elements. (The values libCEED assembles are indexed the same way, so this
  limit is not new.)
- Jacobians agree with the native ones to round-off in all the test cases
  (`verify.fixed-matrix.*`).

**Keeping the solver.** `-keep_solver` keeps the SNES (and its KSP and PC) from one step
to the next, as PISM does. Then the preconditioner re-uses the symbolic parts of the
Galerkin products, and the copy of the Jacobian to the host (item 16 of section 5) is
not needed after the first step.

- **A kept solver must not be given a different matrix object.** PCMG keeps using the
  matrix it has on its finest level, for smoothing and for Galerkin coarse operators, if
  that is not the matrix of the solver ("If user did not provide fine grid operators OR
  operator was not updated since last global KSPSetOperators()" in `PCSetUp_MG()`).
  Nothing fails: the preconditioner is frozen at the last Jacobian of the previous
  step. In the marine test the first linear solve of the next step took 27 iterations
  instead of 4, 98 instead of 36 in the whole solve. So a port that re-creates the
  matrix when the pattern changes has to re-create (or reset) the solver, too; here
  `-keep_solver` keeps the solver only while the matrix is kept.

On one CPU core, 100 x 100 x 10 nodes, time per step (the third step; iteration counts
are the same in all cases):

| | ISMIP-HOM C | marine |
|---|---|---|
| matrix re-created | 9.95 s | 4.95 s |
| `-keep_matrix` | 8.78 s | 4.26 s |
| `-keep_matrix -keep_solver` | 8.70 s | 4.23 s |
| `-fixed_matrix` | 9.11 s | 5.15 s |
| `-fixed_matrix -keep_solver` | 8.96 s | 5.04 s |

- The fixed matrix has a price: it stores zeros for ice-free elements (a third of the
  grid in the marine case), and the solver (matrix products for coarse operators, GAMG,
  smoothers) works on them: the solve takes 4.5 s instead of 3.7 s. This is what PISM's
  matrix looks like now. With no ice-free elements (ISMIP-HOM C) the scatter costs 0.02 s
  per Jacobian.
- Keeping the solver saves about 0.1 s per step on a CPU.

On the GPU (one rank, 200 x 200 x 10 nodes, the third step; marine with
`-bp_mg_coarse_pc_gamg_agg_nsmooths 0`):

| | ISMIP-HOM C | marine |
|---|---|---|
| matrix re-created | 12.97 s | 8.68 s |
| `-keep_matrix` | 5.34 s | 3.56 s |
| `-keep_matrix -keep_solver` | 4.11 s | 2.61 s |
| `-fixed_matrix` | 5.09 s | 3.95 s |
| `-fixed_matrix -keep_solver` | 3.89 s | 2.79 s |

Iteration counts are the same in all rows (SNES 11, KSP 81 and SNES 8, KSP 14).

- Keeping the solver is worth much more on the GPU: the solve takes 3.1 s instead of
  4.2 s (ISMIP-HOM C) and 1.3 s instead of 2.2 s (marine), because the symbolic parts of
  the Galerkin products are not repeated. Together with a kept matrix a step is 3.1 to
  3.3 times cheaper than it was.
- The fixed matrix costs nothing if there are no ice-free elements (ISMIP-HOM C: it is
  even slightly faster, 0.18 s instead of 0.26 s for a Jacobian and less setup, which I
  did not look into). In the marine case its explicit zeros make the solve slower, as on
  a CPU: 1.69 s instead of 1.31 s with a kept solver. It is still 3.1 times cheaper than
  re-creating the matrix, and it does not depend on the geometry staying the same.
- What is left of a step that is not the solve: 0.4 s (ISMIP-HOM C) and 0.8 s (marine)
  of libCEED setup (operators and quadrature data are still re-created) and about 0.2 s
  for the first Jacobian.
- The first version of `-fixed_matrix` scattered blocks using one restriction and
  produced a wrong matrix with CUDA backends (see the layout of element vectors above):
  the solve did not converge. Jacobians were compared to the native ones on CPU backends
  only before that. With the fix they agree to round-off (2e-15 to 5e-15) on the GPU,
  too: checked with `/gpu/cuda/gen` for ISMIP-HOM C, the marine case and XZ (which has
  prescribed nodes in elements). `verify.fixed-matrix.*` tests cover this, and
  `/gpu/cuda/ref`, when the suite runs on a GPU.

- The marine case does not run on one rank on the GPU with this solver setup:
  `PCSetUp_GAMG()` on the coarsest level fails with `cudaErrorIllegalAddress` in
  `MatAXPY_SeqAIJCUSPARSE()`, called from `PCGAMGOptimizeProlongator_AGG()`
  (`MatAYPX(tMat, alpha, Prol, SUBSET_NONZERO_PATTERN)`), with and without
  `-time_steps` and with and without the block size workaround of item 17. It runs
  (SNES 8, KSP 14, the same as on a CPU) with `-bp_mg_coarse_pc_gamg_agg_nsmooths 0`,
  with `-bp_mg_coarse_pc_type lu`, and on two ranks (`mpiaijcusparse`).
  Cause (PETSc; confirmed on the GPU by `upstream/petsc-axpy-compressed-row.c`): the
  `SUBSET_NONZERO_PATTERN` branch of `MatAXPY_SeqAIJCUSPARSE()` passes the full number of rows to cuSPARSE
  together with the row offsets of the device matrices, which cover only the non-empty
  rows if a matrix uses compressed row storage (60% or more of its rows are empty).
  `-info :mat` on a CPU shows such a matrix in the marine case and none in ISMIP-HOM
  C: 28492 of 32464 rows are empty in a prolongator of GAMG. These are the rows of
  ice-free nodes (identity rows of the Jacobian), which GAMG carries to its second
  level as unknowns that are not coupled to anything.

### 6.5 A GPU-aware MPI and more than one rank on one GPU

conda-forge's Open MPI (5.0) is built with CUDA support, and there is a CUDA build of
PETSc for it, so a second environment is all it takes (`README.md`). It has to be
switched on (`export OMPI_MCA_opal_cuda_support=true`); PETSc then runs without
`-use_gpu_aware_mpi 0`. On one rank the times are the same as with MPICH.

More ranks sharing the one GPU (RTX 3090; no MPS), 200 x 200 x 10 nodes, production solver
setup with 4 iterations of Chebyshev/Jacobi; `SNESSolve`, with `KSPSolve` and `PCSetUp` in
parentheses:

| ranks | ISMIP-HOM C | marine (`-bp_mg_coarse_pc_gamg_agg_nsmooths 0`) |
|---|---|---|
| 1 | 4.4 s (1.4, 2.0), SNES 11, KSP 81 | 2.5 s (0.4, 1.4), SNES 8, KSP 14 |
| 2 | 16.2 s (8.0, 6.2), SNES 10, KSP 77 | 11.2 s (6.1, 4.4), SNES 8, KSP 14 |
| 4 | 23.5 s (16.2, 5.2), SNES 10, KSP 77 | 19.0 s (12.7, 4.3), SNES 8, KSP 14 |

- **More than one rank per GPU makes the solve 4 to 8 times slower**, in the Krylov
  iterations (processes take turns on the GPU) and in the setup of the preconditioner
  (products of parallel matrices). Use one rank per GPU; a GPU-aware MPI matters on
  machines with several GPUs, which we did not have.
- The whole run on one rank takes 13.2 s (ISMIP-HOM C) and 8.9 s (marine), i.e. 2 and 2.6
  times the solve: the setup of section 6.4 again.

### 6.6 A time step on 8 cores and on the GPU

`scripts/cpu-gpu-compare.sh`: ISMIP-HOM C, 200 x 200 x 10 nodes, three emulated time
steps on the workstation with the RTX 3090; every run keeps its matrix and its solver
(`-keep_solver`; `-fixed_matrix` in libCEED runs). The solver is the production setup;
rows differ in the assembly, in the smoother and (the last row) in the coarse solver.
Times of a step are the ones of the third step; the first one includes one-time costs.

| | SNES / KSP | first step | a step | of which solve | speed-up |
|---|---|---|---|---|---|
| PISM's assembly, 8 cores, SOR, re-discretized coarse operators (PISM's defaults) | 11 / 72 | 21.3 s | 21.0 s | 20.2 s | 1 |
| PISM's assembly, 8 cores, SOR, Galerkin coarse operators | 10 / 57 | 17.3 s | 16.8 s | 16.0 s | 1.3 |
| libCEED, 8 cores, SOR | 10 / 57 | 24.1 s | 22.3 s | 20.5 s | 0.9 |
| libCEED, GPU, Chebyshev/Jacobi, 4 iterations | 11 / 81 | 13.4 s | 3.8 s | 3.2 s | 5.4 |
| libCEED, GPU, Chebyshev/Jacobi, 2 iterations, one V-cycle of GAMG on the coarsest level | 10 / 108 | 12.9 s | 3.3 s | 2.6 s | 6.4 |

- A time step on the GPU is 5.4 to 6.4 times cheaper than with PISM's defaults on 8
  cores, and 4.4 to 5.1 times cheaper than PISM run with Galerkin coarse operators (the
  option used in production runs).
- The first step on the GPU costs 13 s, of which about 10 s are one-time costs
  (initialization of CUDA, just-in-time compilation, creation of the matrix, the first
  symbolic matrix products). This is paid once per run.
- libCEED on CPUs is slower than PISM's loops here (22.3 s and 16.8 s with the same
  solver and the same iteration counts). Section 6.2 has the likely reason: on this
  machine Jacobian assembly by libCEED on CPUs is two times slower than PISM's loops.
  Not confirmed with `-log_view` for these runs.
- PISM itself (`examples/ismip-hom/benchmark/ismiphom_solve.py`, same problem, same
  options, 8 cores of the same machine) needs 42.5 s and 9 Newton steps for its solve,
  not 17 s. This is not overhead: if the initial guess is zero (the first solve of a
  run) PISM turns the Eisenstat-Walker method off and solves linear systems to
  `stress_balance.blatter.relative_convergence` (1e-5), whatever `-bp_ksp_rtol` says
  (`Blatter::update_impl()`). `MatSOR` and `MatMult` cost the same per call in both
  programs; PISM calls them 3.3 and 4 times more often. With these tolerances
  (`TOL="-bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-5"`) the native path reproduces PISM: on a
  100 x 100 x 10 grid and 4 cores of the laptop both need 9 Newton steps and 116 linear
  iterations (the same number in every Newton step), 10.0 s and 10.3 s. With
  Eisenstat-Walker: 10 and 35.
- So the table above is about solves from a zero initial guess with the tolerances PISM
  uses in later time steps. Neither that nor PISM's first solve is a time step of a
  run, which starts from the previous velocity.

The same comparison with the tolerances of PISM's first solve
(`TOL="-bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-5"`, no Eisenstat-Walker):

| | SNES / KSP | first step | a step | of which solve | speed-up |
|---|---|---|---|---|---|
| PISM's assembly, 8 cores, SOR, re-discretized coarse operators (PISM's defaults) | 9 / 230 | 53.9 s | 53.5 s | 52.8 s | 1 |
| PISM's assembly, 8 cores, SOR, Galerkin coarse operators | 9 / 189 | 43.4 s | 42.9 s | 42.1 s | 1.2 |
| libCEED, 8 cores, SOR | 9 / 189 | 49.9 s | 48.1 s | 46.3 s | 1.1 |
| libCEED, GPU, Chebyshev/Jacobi, 4 iterations | 9 / 240 | 16.6 s | 7.0 s | 6.3 s | 7.7 |
| libCEED, GPU, Chebyshev/Jacobi, 2 iterations, one V-cycle of GAMG on the coarsest level | 9 / 386 | 15.3 s | 5.7 s | 5.0 s | 9.4 |

- The second row is PISM's own first solve: 43.4 s here, 42.5 s and 43.8 s measured with
  PISM.
- Tighter linear solves favor the GPU: more of the time is spent in linear iterations,
  which are the part that is fastest there. A step is 7.7 to 9.4 times cheaper than
  with PISM's defaults on 8 cores, 6.1 to 7.5 times cheaper than with Galerkin coarse
  operators. Including one-time costs, the first step is 2.6 to 2.8 times cheaper than
  PISM's first solve.
- Caveats: "PISM's assembly" is the native path of this mini-app, not PISM; ISMIP-HOM C
  has no margins, no grounding line and no ice-free areas; one GPU is compared to 8
  cores of the same workstation, not to a node of a cluster.

### 6.7 The GPU-capable smoother on a real geometry (PISM, CPUs)

The speed-up on GPUs depends on replacing SOR by Chebyshev/Jacobi smoothing. Whether that
holds up outside ISMIP-HOM can be checked with PISM as it is, on CPUs: only iteration
counts matter. A glacier in Alaska (RGI2000-v7.0-C-01-04374, the setup of
`examples/inverse/bench_blatter_forward.sh`: 500 m grid, 306 x 228 columns of which
13,500 are icy, Mz = 10, `gpbld` flow law, pseudo-plastic sliding with q = 0.75, the
`eta` transform, bootstrapped from a 100 m data set; uniform climate instead of ERA5),
three model months, 9 Blatter solves. The solver is the one of section 6.3 (FGMRES; 3
levels with Galerkin coarse operators; GMRES + GAMG on the coarsest level; SNES and KSP
rtol 1e-3, Eisenstat-Walker), varying the smoother only:

| | first solve (SNES / KSP) | 8 later solves | retries |
|---|---|---|---|
| Richardson/SOR | 11 / 70 | 77 / 77 | 0 |
| Chebyshev/Jacobi, 4 iterations | 11 / 90 | 71 / 83 | 0 |
| Chebyshev/Jacobi, 2 iterations | 11 / 133 | 69 / 116 | 0 |

- The first solve starts from zero and uses PISM's tolerances for that case (no
  Eisenstat-Walker, KSP rtol 1e-5): 1.3 and 1.9 times more linear iterations than with
  SOR. On ISMIP-HOM C the first number was 1.4 (section 6.3).
- Later solves start from the previous velocity: about one linear iteration per Newton
  step with SOR and with 4 iterations of Chebyshev/Jacobi (83 instead of 77 in 8 solves),
  1.5 times more with 2 iterations.
- No solve needed PISM's retry logic. The number of icy columns grew from 13,527 to
  13,662 during the run, so the solves are not repetitions of one another.
- Caveats: one glacier, no floating ice; the maximum sliding speed is about 15 km/year
  (a bootstrapped state with default till parameters), so this is not a tuned run; 2
  MPI ranks.

The same test on Greenland (SeaRISE data, 10 km grid, 151 x 281 columns of which 15,900
are icy; Mz = 10): restart from the end of a 100-year SIA+SSA run made by
`examples/std-greenland/spinup.sh` (`g10km_hy_100a.nc`, pseudo-plastic sliding with
q = 0.25), switch to the Blatter solver with the same physics options, 2 model years,
85 solves, 4 MPI ranks, re-discretized coarse operators (PISM's default), tolerances as
above:

| | first solve (SNES / KSP) | 84 later solves | KSP per Newton step | retries | wall time |
|---|---|---|---|---|---|
| Richardson/SOR | 17 / 23 | 588 / 2412 | 4.1 | 0 | 728 s |
| Chebyshev/Jacobi, 4 iterations | 15 / 28 | 589 / 3613 | 6.1 | 0 | 964 s |
| Chebyshev/Jacobi, 2 iterations | 17 / 74 | 587 / 7041 | 12.0 | 0 | 2286 s |

- The number of Newton steps does not depend on the smoother; no solve needed the retry
  logic. Chebyshev/Jacobi x 4 needs 1.5 times the linear iterations of SOR (1.1 on the
  glacier), Chebyshev/Jacobi x 2 needs 2.9 times (1.5 on the glacier). So the 2-iteration
  variant, the fastest one on ISMIP-HOM C on a GPU, is not attractive here.
- The first solve is not a cold start: PISM uses the SSA velocity in the input file as
  the initial guess, so Eisenstat-Walker stays on.
- Later solves are harder than on the glacier: 3 to 20 Newton steps (7 on average) and
  4 linear iterations per Newton step with SOR, instead of about 1.
- Caveats: this state has marine-terminating margins but almost no floating ice (5
  floating cells), so ice shelves remain untested; 10 km is coarse; one rank count.

### 6.8 Memory on the GPU

One NVIDIA L40S (46 GB), ISMIP-HOM C, one rank, the "production" solver with
Chebyshev/Jacobi (4 iterations), `-fixed_matrix -keep_solver`; peak of `nvidia-smi`'s
`memory.used`, sampled once per second:

| grid | elements | peak | time step 2 |
|---|---|---|---|
| 200 x 200 x 10 | 360,000 | 13.3 GB | 2.9 s |
| 300 x 300 x 10 | 810,000 | 29.2 GB | 6.2 s |
| 400 x 400 x 10 | 1,440,000 | out of memory | |

- About 35 KB per element, so one such card holds about 1.28 million elements.
- The peak is not a spike: memory stays at this level during the solve and in later time
  steps. At 300 x 300 with `-keep_matrix` (peak 27.5 GB, i.e. the fixed pattern costs
  1.7 GB): about 2.8 GB while the matrix is created, about 9.6 GB around the first
  Jacobian assembly, 27.5 GB two seconds later, once the preconditioner is set up. It
  drops by 5.5 GB between time steps, while the libCEED objects are re-created. So
  roughly 5.5 GB are libCEED's, 4 GB the matrix and its COO maps, and 18 GB (two thirds)
  the preconditioner: the Galerkin coarse operators and GAMG.
- 400 x 400 fails in `PCSetUp_GAMG()` (`MatAXPY()` in `MatCreateGraph_Simple_AIJ()`), a
  small allocation made after the Galerkin products.
- PETSc 3.26.2 computes `MatPtAP()` of `aijcusparse` matrices as two cuSPARSE products
  (`A P`, then `P^T (A P)`, `MatProductSymbolic_ABC_Basic()`), with cuSPARSE's default
  SpGEMM algorithm, and keeps both work buffers of each product (`mmBuffer`,
  `mmBuffer2` in `aijcusparse.cu`) to re-use them in later numeric products. `-info :mat`
  prints their sizes ("Buffer sizes for type ...").
- These buffers are half of the peak. At 200 x 200 x 10 (peak 13.0 GiB; fine matrix
  800,000 rows and 40.3 million entries, i.e. 0.45 GiB):

  | product | result | buffers |
  |---|---|---|
  | `A P`, finest level | 800,000 x 320,000, 31.7 million entries | 2.43 GiB |
  | `P^T (A P)` | 320,000 x 320,000, 14.4 million | 1.48 GiB |
  | `A P`, middle level | 320,000 x 160,000, 11.5 million | 0.85 GiB |
  | `P^T (A P)` | 160,000 x 160,000, 5.8 million | 0.52 GiB |
  | GAMG on the coarsest level (5 products) | | 1.6 GiB |

  5.3 GiB for the two Galerkin operators (15 KB per element, ten times the size of the
  matrices they produce) and 1.6 GiB for GAMG: 6.9 GiB of 13.0.
- The log also shows a second GAMG hierarchy on the same matrix (160,000 -> 3,024 -> 469
  -> 41 next to 160,000 -> 6,056 -> 950; 0.8 GiB of buffers): presumably GAMG is set up
  twice in the first solve, before and after the block-size work-around of section 4.1.
  Not confirmed; it would cost time in the first solve only.
- Consequences. Tuning will not remove this: PETSc offers no other SpGEMM algorithm here,
  and computing the products on the CPU (`-matptap_backend_cpu`) puts a one-core product
  into every Newton step. Coarse operators assembled from the coarse grids (what PISM
  does) need no products; the estimate is about 25 KB per element instead of 37, i.e.
  1.45 times more elements per card (17 KB less for the products, 5 KB more for libCEED
  data and COO maps of the coarse levels). Applying the finest level matrix-free
  (Chebyshev/Jacobi needs the diagonal only) would remove the fine matrix, its COO maps
  and the element matrices as well: roughly 12 KB per element, not tested.
- Several GPUs: each rank has to use the same GPU in libCEED and PETSc. PETSc uses the
  rank modulo the number of GPUs; the mini-app now appends `:device_id=` to the libCEED
  resource accordingly (`ceed_setup()`), unless the resource has one.
- Two L40S, one rank each (`-use_gpu_aware_mpi 0`): the operator checks pass
  (`-verify_only`); 100 x 100 x 10 and 200 x 200 x 10 solve (200: SNES 10, KSP 77, 3.1 s
  per time step; one card: 11 / 81, 2.9 s, so no gain in time at this size). 300 x 300
  and 400 x 400 fail in the first `MatPtAP()` of `PCSetUp_MG()`:
  `CUSPARSE_STATUS_INSUFFICIENT_RESOURCES` in
  `MatProductSymbolic_SeqAIJCUSPARSE_SeqAIJCUSPARSE()` called by
  `MatProductSymbolic_MPIAIJBACKEND()` (`mpiaij.c:7419`, the product
  `P_loc^T (A_off P_oth)`; the second `cusparseSpGEMM_compute()`, `aijcusparse.cu:2217`),
  on both ranks, with 11 GB or less of 46 GB in use on each card. Not understood.
  `-matptap_backend_pothbind` is accepted and does not help. A draft of a report is in
  `upstream/` (`petsc-5`), with a reproducer (one `MatPtAP()` of a constant-coefficient
  matrix with this sparsity pattern) that fails in the same way: 2 ranks at 300 x 300
  fail, 1 rank at 300 x 300 and 2 ranks at 200 x 200 work.
- So Galerkin coarse operators computed by PETSc on GPUs limit this solver twice: memory
  on one card, a failure on several. Coarse operators assembled from the coarse grids
  avoid both.
- A process that hangs keeps its GPU memory: after interrupting a run check
  `nvidia-smi --query-compute-apps=pid,used_memory --format=csv`, and `ps` for
  processes that survived (section 7.8). (A run with `-info :mat`
  hung in the GAMG setup once; not reproduced. Probably uninitialized memory in PETSc's
  `MatPtAP()`: section 7.8.)
- Creating the matrix (`MatSetPreallocationCOO()`) takes 12 s at 300 x 300, on the host:
  a one-time cost with `-fixed_matrix`.

### 6.9 Coarse operators assembled on coarse grids

`-bp_pc_mg_galerkin none` with `-assembly ceed`: no Galerkin products. This is PISM's
default on CPUs and needs nothing new from PETSc:

- With a DM attached to SNES and no Galerkin products, PCMG asks for the operator of each
  coarse level through `KSPComputeOperators_SNES()`, which calls the Jacobian callback
  of SNES with the DM of that level (`SNESGetDM()`), the solution restricted to it and
  a matrix created by `DMCreateMatrix()`. PISM's `Blatter::jacobian_callback()` is
  called this way; `ceed_jacobian()` is, too.
- `ceed_level()` creates libCEED objects for such a grid the first time it sees it: the
  same code as for the finest grid (`setup_data()`), with the number of vertical levels
  of that grid, the ice hardness restricted to it by the existing restriction hook and
  the same 2D inputs. Coarse levels get the Jacobian operators only (no loads). The
  sparsity pattern is set on the matrix PCMG created (`MatSetPreallocationCOO()`;
  `DMSetMatrixPreallocateSkip()` on coarse DMs avoids computing one that is thrown away).
- Coarse-level data are destroyed with the data of the finest level, i.e. when the
  geometry changes. `-keep_matrix` and `-fixed_matrix` apply to each level: a coarse
  matrix belongs to the preconditioner and is kept with it (`-keep_solver`).
- PETSc evaluates the *residual* on each coarse grid before asking for the Jacobian
  ("ComputeFunction is always called before ComputeJacobian") and discards it.
  `ceed_function()` returns zero right away for a coarse grid. PISM computes these
  residuals: one per coarse level per Newton step, on CPUs, too.
- The block size of coarse matrices comes from the DM, so the work-around of section 4.1
  (`fix_level_block_sizes`) has nothing to do.
- Checks (`-verify_coarse`): each Jacobian assembled on a coarse level is compared to
  the one `native_jacobian()` assembles there, applying both to a random vector. On
  CPUs they agree to 1e-12 or better on both coarse levels of the 3-level setup
  (ISMIP-HOM C and marine-41, 1 and 2 ranks, with and without `-keep_matrix` or
  `-fixed_matrix`), and the solves take the same number of iterations as the native
  path with re-discretized coarse operators (ISMIP-HOM C, 40 x 40 x 10, 2 ranks: SNES 10,
  KSP 22; marine-41, 1 rank: 8 / 15). Tests: `pair.*.mg-coarse.*`,
  `solve.*.mg-coarse` (35 tests).
- One difference: marine-41 on 2 ranks takes 9 / 16 instead of 8 / 15 unless
  `-fixed_matrix` is used (then it is 8 / 15 and the solution agrees with the native
  path to 14 digits). Presumably GAMG aggregates differently if ice-free entries are
  missing from the coarsest matrix. Not confirmed.
- Cost on one CPU core (ISMIP-HOM C, 100 x 100 x 10, Chebyshev/Jacobi x 4,
  `-fixed_matrix -keep_solver`, third time step): 12.5 s and KSP 43 with Galerkin
  operators, 14.2 s and KSP 48 with operators assembled on coarse grids. (Section 6.6:
  Galerkin operators are worth 20% with PISM's assembly.)
- One L40S (section 6.8: the same runs with Galerkin operators), `-fixed_matrix
  -keep_solver`, Chebyshev/Jacobi x 4, third time step; all `mg-coarse` tests pass there:

  | grid | | SNES / KSP | time step | peak memory |
  |---|---|---|---|---|
  | 200 x 200 x 10 | Galerkin | 11 / 81 | 2.9 s | 13.3 GB |
  | | coarse grids | 10 / 96 | 4.5 s | 9.6 GB |
  | 300 x 300 x 10 | Galerkin | 11 / 118 | 6.2 s | 29.2 GB |
  | | coarse grids | 11 / 153 | 8.5 s | 20.8 GB |
  | 400 x 400 x 10 | Galerkin | out of memory | | |
  | | coarse grids | 11 / 205 | 15.5 s | 36.8 GB |

  Memory: 27 KB per element instead of 37 (estimated: 25), so 1.4 times more elements
  per card. Time: 35 to 55% more per step; linear iterations: 20 to 30% more (12% on a
  CPU at 100 x 100).
- Where the time goes at 200 x 200 x 10 on the L40S (`-log_view`, sums over 3 steps,
  Galerkin -> coarse grids): `KSPSolve` 3.2 -> 5.0 s, `PCSetUp` (which now contains the
  assembly on coarse grids) 2.5 -> 10.0 s, of which more than 3 s is the setup of
  coarse levels in the first step; `MatPtAPNumeric` 0.44 -> 0.06 s. `MatMult` calls per
  application of the preconditioner: 50 -> 89, i.e. the solve on the coarsest level
  does about twice the work.
- The extra iterations come from the test, not from the method. `solve-bench.sh` keeps
  the domain 10 km wide, so at 100 x 100 elements are 100 m wide and 1000 m thick on the
  coarsest level. One CPU core, 100 x 100 x 10: outer KSP 43 -> 48, mean number of
  iterations of the solve on the coarsest level 1.7 -> 2.9. With 1 km spacing
  (`EXTRA="-L 100000 -dx 1000 -dy 1000"`, the aspect ratio of an ice sheet run): KSP 13
  and 13, coarsest level 3.8 and 3.8, `KSPSolve` 0.58 and 0.60 s. What remains is the
  setup: `PCSetUp` 1.9 -> 3.5 s on the CPU core.
- The same on one L40S, 300 x 300 x 10 with 1 km spacing (`-L 300000 -dx 1000 -dy 1000`),
  third time step:

  | | SNES / KSP | time step | solve | peak memory |
  |---|---|---|---|---|
  | Galerkin | 10 / 12 | 3.43 s | 2.43 s | 28.9 GB |
  | coarse grids | 10 / 13 | 4.64 s | 3.62 s | 20.3 GB |

  `KSPSolve` (3 steps): 1.32 and 1.45 s. The 1.2 s per step are setup (estimates from
  `-log_view` sums over 3 steps):
  - +0.73 s: libCEED objects of the two coarse levels, re-created in every step (0.70 s
    at 200 x 200, 0.73 s at 300 x 300: does not depend on the size, so presumably the
    compilation of kernels). Avoidable if operators are kept while the lists of elements
    do not change; the same applies to 0.55 s of the finest level.
  - +0.8 s: 20 assemblies on coarse grids, about 0.04 s each (the finest: about 0.09 s).
  - -0.26 s: Galerkin products (`MatPtAPNumeric` 0.86 -> 0.10 s in 3 steps).
  - -0.24 s: `PCSetUp_GAMG+` 1.52 -> 0.80 s in 3 steps (section 6.8: GAMG appeared to be
    set up twice with Galerkin operators).
  The first step takes 6.6 s longer (25.6 instead of 19.0 s): 7.5 s to set up the coarse
  levels the first time (sparsity patterns of two more matrices, computed on the host).
- Two L40S, 2 ranks, 1 km spacing, `-fixed_matrix -keep_solver`, third time step. No
  failures: the product that failed in section 6.8 (`mpiaij.c:7419`) is not computed.

  | grid | SNES / KSP | time step | peak memory (card 0, card 1) |
  |---|---|---|---|
  | 300 x 300 x 10 | 10 / 13 | 4.10 s (one card: 4.64 s) | 11.0 and 10.6 GB (one card: 20.3 GB) |
  | 400 x 400 x 10 | 17 / 20 | 8.03 s | 18.8 and 18.4 GB |

  Memory splits evenly, 26 KB per element in total. The second card buys capacity, not
  speed (12% at 300 x 300).
- 400 x 400 x 10 on one card: SNES 10 / KSP 11, 6.53 s per step, i.e. two ranks need 17
  Newton steps where one needs 10 and are slower in total (0.41 instead of 0.52 s per
  Newton step). This is a property of the solver options, not of libCEED or GPUs: PISM's
  assembly on CPU cores gives exactly the same counts (1 rank: 10 / 11, 2 ranks:
  17 / 20). With 2 ranks the residual norm stalls near 6e-3 for 7 steps (steps 10 to
  16), each with a linear solve that stops after 1 or 2 iterations (Eisenstat-Walker
  tolerances).
- The stall is an artifact of the benchmark: a solve from zero velocity with the
  tolerances PISM uses for later time steps. PISM's assembly, CPU cores, 400 x 400 x 10,
  1 km spacing (SNES / KSP):

  | | 1 rank | 2 ranks | 4 ranks | 8 ranks |
  |---|---|---|---|---|
  | Eisenstat-Walker, Chebyshev/Jacobi x 4 | 10 / 11 | 17 / 20 | 14 / 17 | 10 / 12 |
  | Eisenstat-Walker, SOR | 10 / 11 | 17 / 20 | | |
  | Eisenstat-Walker, SNES rtol 1e-6 | 11 / 15 | 16 / 21 | | |
  | KSP rtol 1e-8 | | 9 / 75 | | |
  | KSP rtol 1e-5 (PISM's first solve) | 9 / 45 | 9 / 44 | 9 / 45 | |

  During the stall each linear solve reduces the linear residual 4 to 17 times in 1 or
  2 iterations and the full Newton step is accepted, but the nonlinear residual drops
  by a few percent only; the step that ends it is a half step chosen by the line
  search. One rank does not stall even with a tighter SNES tolerance; accurate linear
  solves remove the stall; the smoother does not matter. With the tolerances PISM uses
  when the initial guess is zero the counts do not depend on the number of ranks. So:
  use `TOL="-bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-5"` for cold-start benchmarks on several
  ranks or GPUs. Whether Eisenstat-Walker stalls like this from a *warm* start on some
  rank counts is not known (it did not on a glacier with 2 ranks, section 6.7).

### 6.10 Matrix-free products on the finest level (a check before porting section 7.9)

`-jacobian_mf` with geometric multigrid makes every product on the finest level
matrix-free, not only the ones of the outer Krylov method: PCMG smooths with the operator
of the SNES (a matrix-free one here) and builds the Jacobi preconditioner of the smoother
from the assembled matrix. So two runs that differ in this option only show what
matrix-free products on the finest level cost in a solve. One L40S, 300 x 300 x 10 with
1 km spacing, `-bp_pc_mg_galerkin none -fixed_matrix -keep_solver`, Chebyshev/Jacobi x 4,
SNES rtol 1e-6, KSP rtol 1e-5, three time steps (10 / 49 iterations each, 20772 products
in total with either option):

| sums over 3 steps | assembled | `-jacobian_mf` |
|---|---|---|
| `KSPSolve` | 5.49 s | 7.67 s |
| `MatMult` | 4.69 s | 7.39 s |
| `PCApply` | 5.22 s | 7.16 s |

- Linear solves are 1.4 times slower: 0.7 s more per time step. If about 1500 of the
  products are on the finest level (9 per application of the preconditioner), a
  matrix-free product costs about 1.8 ms more than one by cuSPARSE (1.8 million rows,
  97 million entries); MOLHO: 1.6 times the time of an assembled product (section 7.9).
- What matrix-free levels would save per step is of the same size: the assembly of the
  finest Jacobian (about 0.09 s each, 10 per step, section 6.9) and its insertion. So for
  Blatter the expected gain is memory (and the creation of the matrix in the first
  step), with the time per step about unchanged; for MOLHO the setup dominated and the
  time improved, too.
- Times of whole steps of these two runs are not usable: `SNESJacobianEval` took 41.8 s
  in one run and 16.4 s in the other for the same 96 assemblies, and steps of one run
  took 15.2 and 24.6 s. Something else was using the host (no process of ours: `ps`
  showed none right after).

## 7. MOLHO: a depth-integrated model in the same framework

`molho` (sources in `src/molho/`, QFunctions in `src/ceed/qfunctions/molho*.h`) solves the
"mono-layer higher-order" stress balance in the form used by
[GLIDE](https://github.com/glide-ism/glide). It was added to see what a model whose PDE
resembles the SSA looks like next to the Blatter port. It is an implementation of GLIDE's
equations with PISM's kind of discretization, not a port of GLIDE's code: GLIDE uses
finite differences on a staggered grid, single precision CUDA kernels, a nonlinear
multigrid solver coupled to the mass continuity equation, and no periodic boundaries.

### 7.1 The model

The horizontal velocity has a fixed vertical profile and two unknown 2D fields:

    u(x, y, zeta) = U + U_d phi(zeta),  phi = (1 - (n + 2) zeta^(n + 1)) / (n + 1),

where `zeta` is 0 at the surface and 1 at the base, `U` is the depth-averaged velocity
and `U_d` is the "deformational" one. The basal velocity is `U_b = U - U_d` and the surface
velocity is `U + U_d / (n + 1)`. In the weak form (signs and factors as in PISM's SSAFEM
and Blatter code; `D(U)` is the SSA membrane operator, `eta` is one viscosity per column):

    int eta H D(U) : grad(psi) + (beta U_b + rho g H grad(s)) psi                     = 0
    int kappa_1 eta H D(U_d) : grad(psi) + (4 kappa_2 eta / H) U_d psi - beta U_b psi = 0

    eta = (B / 2) (E^2 + eps)^((1 - n) / (2 n)),
    E^2 = M(U) + kappa_1 M(U_d) + kappa_2 |U_d|^2 / H^2,
    M(U) = u_x^2 + v_y^2 + u_x v_y + (u_y + v_x)^2 / 4.

`kappa_1 = 1 / (2 n + 3)` is the average of `phi^2`; `kappa_2 = c S_1 / 4`, where
`S_1 = (n + 2)^2 / (2 n + 1)` is the average of `(d phi / d zeta)^2` and
`c = (2 n + 1) / (n + 2)^(2 n / (n + 1))`.

- The first equation is the SSA with the basal velocity `U - U_d`. With `U_d = 0` it is
  the SSA (`-ssa`).
- These are the Euler-Lagrange equations of a functional, so the Jacobian is symmetric.
  With a constant viscosity and `c = 1` they are the Galerkin projection of the Blatter
  weak form onto velocities of this shape (without terms coming from slopes of the
  vertical coordinate).
- `c` makes the limit of no membrane stresses exact: the solution on an inclined slab is
  the SIA (`u_d = 2 A tau_d^n H / (n + 2)`), for any `n`.
- GLIDE's README writes the reaction term of the second equation as
  `2 kappa_2 (eta / H) U_d`. Its code and the SIA limit both need `4 kappa_2` with the
  viscosity defined as above; this is what is implemented here. (Not reported to GLIDE.)

### 7.2 Implementation

- A 2D `DMDA` with 4 unknowns per node (`u`, `v`, `u_d`, `v_d`), Q1 quadrilaterals, 2x2
  Gaussian quadrature (as in SSAFEM). `blatter_viscosity()` and `blatter_sliding()`
  (`qfunctions/common.h`) are shared with the Blatter solver.
- Fluxes and their linearization are written twice: `molho_residual()` and
  `molho_jacobian()` in `qfunctions/molho-common.h` for the QFunctions (`molho.h`), and
  term by term in the native element loops (`native.cc`), which share only the
  viscosity, the sliding laws and `M(U)` with them. So a comparison of the two paths
  checks these formulas, too; they are also checked by finite differences of the
  residual, by the symmetry of the Jacobian and by the two exact solutions below.
  (An earlier version of this item said the formulas were shared. They are not.)
- libCEED: one restriction, one operator. The residual QFunction has two active inputs
  and two active outputs on the same field (`CEED_EVAL_INTERP` for the terms multiplying
  `psi`, `CEED_EVAL_GRAD` for the ones multiplying `grad(psi)`); the Blatter port needed
  only one of them per operator. `CeedOperatorLinearAssemble()` handles the mix (all four
  CPU backends).
- The driving stress and the source term of the manufactured solution do not depend on the
  solution: applied once into a load vector, as in the Blatter port.
- No Dirichlet boundaries. The mask vectors used by the Blatter port for prescribed
  degrees of freedom are there, used by `-ssa` (which pins `U_d = 0`). Ice margins:
  section 7.10 (added later; everything up to there is about periodic problems without
  margins).
- Total: about 2700 lines (comments included) for the driver, both assembly paths and
  three test problems.

### 7.3 Verification

All of this is in `ctest` (`ctest -R molho`: 108 tests, 15 seconds). These are results
on CPUs; see section 7.8 for GPUs.

| Check | Result |
|---|---|
| libCEED versus native: residual, Jacobian (Newton and Picard), matrix-free versus assembled; 1, 2, 4 ranks; all four CPU backends; three sliding laws; with and without `-ssa` | `1e-10` relative or better (typically `2e-15`) |
| Jacobian versus centered finite differences of the residual (both paths) | `2e-10` |
| Symmetry of the Jacobian | `3e-17` |
| Inclined slab: the solution is `u_b = tau_d / beta` plus the SIA | relative error `5e-9` (the viscosity regularization) |
| Inclined slab, `-ssa`: `u = tau_d / beta` | `2e-16` |
| Manufactured solution, grids from 16x16 to 128x128 | second order: see below |
| libCEED versus native solutions, same solver options (LU, GAMG, geometric multigrid, matrix-free Jacobian, Picard) | `1e-9` or better; the same number of SNES iterations |

The manufactured solution: smooth periodic velocities, ice thickness (800 to 1200 m) and
yield stress, a flat surface, pseudo-plastic sliding with `q = 0.5`. The source term is
computed from the strong form using forward-mode differentiation of fluxes written
independently of the solver's code. Relative errors in the maximum norm:

| Grid | `U` | `U_d` | `U`, `-ssa` |
|---|---|---|---|
| 16 x 16   | 9.54e-3 | 1.01e-2 | 1.20e-2 |
| 32 x 32   | 2.41e-3 | 2.47e-3 | 3.02e-3 |
| 64 x 64   | 6.03e-4 | 6.12e-4 | 7.55e-4 |
| 128 x 128 | 1.51e-4 | 1.53e-4 | 1.89e-4 |

With `-ssa` this is a manufactured solution of the SSA. (Its strain rates must not vanish
anywhere: where they do the SSA viscosity has a sharp peak limited only by the
regularization, and the error decays slower than `h^2` on grids of this size. The first
version of this solution had such points.)

### 7.4 MOLHO and the SSA versus Blatter

`scripts/molho-vs-blatter.py` solves the ISMIP-HOM experiments with all three models on
the same 41x41 horizontal grid (Blatter: 17 vertical levels) and compares surface
velocities. Differences are relative to Blatter: `max |u - u_Blatter| / max |u_Blatter|`
and the same with means.

| Exp. | L, km | Blatter, m/year | MOLHO, m/year | SSA, m/year | MOLHO: max | mean | SSA: max | mean |
|---|---|---|---|---|---|---|---|---|
| A |   5 |  15.28 |  28.26 | 0.00 | 85%   | 63%   | 100% | 100% |
| A |  10 |  24.57 |  39.10 | 0.00 | 59%   | 29%   | 100% | 100% |
| A |  20 |  40.46 |  60.69 | 0.00 | 50%   | 19%   | 100% | 100% |
| A |  40 |  64.84 |  87.71 | 0.00 | 35%   | 12%   | 100% | 100% |
| A |  80 |  88.44 | 107.03 | 0.00 | 21%   | 6.5%  | 100% | 100% |
| A | 160 | 104.33 | 115.67 | 0.00 | 11%   | 3.0%  | 100% | 100% |
| B |   5 |  10.81 |  28.15 | 0.00 | 160%  | 126%  | 100% | 100% |
| B |  10 |  23.51 |  42.61 | 0.00 | 81%   | 53%   | 100% | 100% |
| B |  20 |  47.43 |  67.60 | 0.00 | 43%   | 23%   | 100% | 100% |
| B |  40 |  73.88 |  92.88 | 0.00 | 26%   | 12%   | 100% | 100% |
| B |  80 |  94.75 | 109.40 | 0.00 | 15%   | 7.2%  | 100% | 100% |
| B | 160 | 107.68 | 116.51 | 0.00 | 8.2%  | 3.7%  | 100% | 100% |
| C |   5 |  16.00 |  15.97 |  15.60 | 0.4% | 0.3% | 2.6% | 2.6% |
| C |  10 |  16.37 |  16.46 |  15.80 | 1.0% | 0.4% | 3.5% | 3.3% |
| C |  20 |  18.80 |  19.07 |  17.96 | 1.4% | 0.9% | 4.5% | 4.1% |
| C |  40 |  28.61 |  28.99 |  27.56 | 1.3% | 0.8% | 4.3% | 4.1% |
| C |  80 |  59.59 |  60.12 |  58.13 | 0.9% | 0.7% | 3.1% | 3.6% |
| C | 160 | 138.98 | 139.75 | 136.81 | 0.6% | 0.5% | 2.1% | 2.9% |
| D |   5 |  16.27 |  16.15 |  15.60 | 0.8% | 0.7% | 4.2% | 4.2% |
| D |  10 |  16.78 |  16.86 |  15.89 | 1.0% | 0.5% | 5.6% | 5.5% |
| D |  20 |  20.72 |  21.11 |  19.49 | 1.9% | 1.3% | 6.9% | 6.5% |
| D |  40 |  40.46 |  41.06 |  38.79 | 1.5% | 1.2% | 5.4% | 5.9% |
| D |  80 |  94.76 |  95.64 |  92.24 | 0.9% | 0.9% | 3.6% | 4.4% |
| D | 160 | 225.97 | 227.29 | 222.19 | 0.6% | 0.6% | 2.2% | 3.0% |

(The three speed columns are maxima of the surface speed. A and B: basal resistance is
limited to `1e8` Pa a/m, see 7.5; the SSA has no vertical shear, so with a frozen bed it
has nothing to say.)

- **Sliding beds (C, D):** MOLHO is within 2% of Blatter at all wavelengths, 3 to 6 times
  closer than the SSA.
- **Frozen beds (A, B):** MOLHO is far off at short wavelengths and still 8 to 11% off (in
  the maximum norm) at 160 km. It errs towards the SIA: at `L = 160` km the SIA gives 120
  m/year at the thickest point of A, MOLHO 116, Blatter 104.
- The second item comes from the *viscosity*, not from the vertical profile. With a linear
  rheology (`-- -glen_n 1 -softness 1e-13`), where the viscosity is a constant, the same
  comparison gives differences that drop by a factor of 3 with each doubling of `L`
  (above 20 km) and are 50 times smaller at 160 km:

  | Exp. | 5 km | 10 km | 20 km | 40 km | 80 km | 160 km |
  |---|---|---|---|---|---|---|
  | A, MOLHO: max | 30% | 15% | 5.7% | 1.8% | 0.6% | 0.2% |
  | B, MOLHO: max | 47% | 18% | 5.5% | 1.6% | 0.5% | 0.2% |

  A likely explanation (not tested): with `n = 3` and a frozen bed the real viscosity is
  low near the bed, where shear is concentrated, and high near the surface, and membrane
  stresses are carried by the stiff upper part of the column. One viscosity per column,
  computed from a depth-averaged strain rate that is dominated by shear, makes the whole
  column soft, so membrane stresses are underestimated. (As far as I remember, the MOLHO
  of Dias dos Santos et al., 2022, in ISSM keeps a depth-dependent viscosity and
  integrates it numerically. This was neither checked against the paper nor tried here.)
- The linear case is also a check of this implementation against an independent one:
  MOLHO with `n = 1` has to converge to Blatter as `H / L` goes to zero, and it does.

No comparison to GLIDE's own output was made: it needs a CUDA GPU and none of its results
are published in its repository.

### 7.5 Things that needed care

1. **The basal velocity is a difference of two unknowns.** With PISM's setup of ISMIP-HOM
   A and B ("no slip" as `beta = 1e16` Pa a/m) round-off errors in `beta (U - U_d)` are
   about `3e-4` of the driving stress and Newton's method cannot converge. `molho` limits
   `beta` (`-beta_max`, `1e8` Pa a/m by default, i.e. `1e-3` m/year of sliding) and says so
   in its first line of output. Using `(U_b, U_d)` as unknowns would avoid this (and would
   make a Dirichlet condition `U_b = 0` possible); GLIDE's choice was kept so that
   equations can be compared term by term.
   The same effect sets a floor for the residual norm with a stuck plastic bed: about
   `3e-10` of the initial norm in ISMIP-HOM C with a yield stress above the driving stress.
2. **Smoothers have to treat the unknowns at a node together.** `beta (U - U_d)` couples
   the two fields at each node, and with a strong bed this coupling dominates the matrix.
   GAMG with its default Chebyshev/Jacobi smoother needs 5732 KSP iterations (8 Newton
   steps, `ksp_rtol = 1e-10`) for ISMIP-HOM A at 80 km; with point-block Jacobi it
   needs 72. SOR works, too (71), but does not run on GPUs. The default is
   `-molho_mg_levels_pc_type pbjacobi_spmv`: point-block Jacobi implemented in
   `src/pbjacobi.cc`, because PETSc's (`pbjacobi`) fails with GPU matrices on several
   ranks (section 7.8).
3. **The scale of equations at prescribed degrees of freedom.** With `-ssa` half of the
   unknowns are pinned. Writing those equations as `x - b = 0` puts ones on the diagonal
   of a matrix whose other diagonal entries are about `1e16` (at zero velocity, with the
   residual scaled by `rho g`). The matrix is still symmetric positive definite and LU
   does not care, but eigenvalue estimates of the Chebyshev smoother were off by a factor
   of 4 (9.5 instead of 2.4 on the finest level; presumably round-off in the Krylov
   iteration used to compute them) and linear solves took thousands of iterations or
   failed. The equations are now `s (x - b) = 0` with `s` set to
   a typical stiffness (`MolhoApp::prescribed_scale`). The Blatter port has the same
   ones on the diagonal at Dirichlet nodes and did not show this problem in any of its
   tests; its residual is scaled differently, but the sizes of its matrix entries were
   not compared to these.
4. **C99 array types in QFunction headers.** `const CeedScalar (*u)[CEED_Q_VLA]` does not
   compile as C++, so formulas shared with the native C++ code have to live in a header
   without QFunctions (`molho-common.h`), as `common.h` does for the Blatter solver.

### 7.6 Cost, for orientation

ISMIP-HOM C on a 400x400 grid (640000 unknowns), 6 MPI ranks on the laptop of section
6.1, zero initial guess, `-molho_snes_rtol 1e-6`, default solver (GMRES, GAMG): 9 Newton
steps and 147 KSP iterations with either assembly path.

| | native | libCEED (`/cpu/self/opt/blocked`) |
|---|---|---|
| total, s | 5.8 | 7.0 |
| 9 Jacobians, s | 0.82 | 1.56 |
| 12 residuals, s | 0.07 | 0.11 |
| preconditioner setup, s | 1.4 | 1.4 |
| linear solves (without the setup), s | 3.4 | 3.4 |

As for the Blatter solver, the cost is in the linear solver, not in the assembly, and
libCEED's CPU assembly is slower than hand-written loops.

MOLHO versus Blatter, the same problem on the same machine: ISMIP-HOM C at 1 km spacing
(`-L 200000` and `-L 400000`), zero initial guess, SNES rtol 1e-6, KSP rtol 1e-5, native
assembly, 6 ranks on the laptop, one run each. Blatter: 10 levels, the production solver
(3 levels of multigrid, SOR, Galerkin coarse operators, GAMG on the coarsest level).

| | SNES / KSP | nonlinear solve | Jacobians | preconditioner setup | linear solves |
|---|---|---|---|---|---|
| 200 x 200: Blatter (x 10 levels) | 10 / 41 | 9.0 s | 2.7 s | 1.3 s | 4.3 s |
| MOLHO, GAMG | 7 / 87 | 1.1 s | 0.16 s | 0.37 s | 0.54 s |
| MOLHO, geometric multigrid + GAMG | 7 / 68 | 0.96 s | 0.16 s | 0.31 s | 0.45 s |
| 400 x 400: Blatter (x 10 levels) | 10 / 38 | 33.8 s | 10.7 s | 5.1 s | 15.5 s |
| MOLHO, GAMG | 7 / 91 | 4.0 s | 0.63 s | 1.2 s | 2.1 s |
| MOLHO, geometric multigrid + GAMG | 7 / 68 | 3.4 s | 0.63 s | 0.98 s | 1.7 s |

MOLHO is 8 to 10 times cheaper (5 times fewer unknowns, fewer Newton steps, a cheaper
Jacobian). Maximum surface speeds: 483.0 m/year (Blatter) and 484.5 (MOLHO) at 400 x 400.

The same problem at 300 x 300 on one L40S (libCEED `/gpu/cuda/gen`, GPU matrices; Blatter
with Chebyshev/Jacobi x 4 smoothing, MOLHO with geometric multigrid + GAMG), next to the
6 laptop ranks. Different machines, one run each, memory not recorded:

| 300 x 300 | SNES / KSP | nonlinear solve | linear solves |
|---|---|---|---|
| Blatter, 6 ranks (SOR) | 10 / 39 | 19.4 s | 9.0 s |
| Blatter, 6 ranks (Chebyshev/Jacobi x 4) | 10 / 39 | 20.1 s | 7.8 s |
| Blatter, GPU | 10 / 39 | 6.2 s | 1.5 s |
| MOLHO, 6 ranks | 7 / 67 | 2.0 s | 0.98 s |
| MOLHO, GPU | 7 / 71 | 1.9 s | 0.18 s |

On the GPU MOLHO is 3.2 times cheaper than Blatter, not 10: its linear solves take a
tenth of the solve, and what remains (preconditioner setup with parts on the host,
assembly, transfers) does not shrink with the problem. For the same reason the GPU buys
a factor of 3 for Blatter and nothing for MOLHO at this size (at 500 x 500: 2.8 s on the
GPU, 8.0 s on 8 cores of that node, section 7.8). The Blatter GPU run takes 20 s in
total: the other 14 s are one-time costs (section 6.6).

The same problem at 400 x 400 and 800 x 800 (`-L 800000`) on a chinook GPU node (n152:
48 cores, 2 L40S), 2026-12-14. Blatter: the solve of the second of two emulated time
steps (`-keep_solver`; on GPUs `-fixed_matrix` and operators assembled on coarse grids,
on CPUs Galerkin operators). MOLHO: one cold start, geometric multigrid (3 levels at
400, 4 at 800) + GAMG. GPU runs: 1 rank per card, `-use_gpu_aware_mpi 0`,
`-log_view_gpu_time`. One run each. (The run on 4 cards: a later session.)

| | SNES / KSP | nonlinear solve | linear solves | preconditioner setup | GPU memory |
|---|---|---|---|---|---|
| 400 x 400: Blatter, 48 ranks (native, SOR) | 10 / 38 | 8.0 s | 3.7 s | 1.0 s | |
| Blatter, 1 GPU (Chebyshev/Jacobi x 4) | 10 / 52 | 7.6 s | 3.1 s | | 35.9 GB |
| Blatter, 2 GPUs | 10 / 51 | 6.2 s | 2.2 s | | 19.0 + 18.5 GB |
| MOLHO, 48 ranks (native) | 7 / 72 | 1.08 s | 0.61 s | 0.23 s | |
| MOLHO, 1 GPU | 7 / 67 | 2.49 s | 0.36 s | 1.12 s | 7.8 GB |
| MOLHO, 2 GPUs | 7 / 71 | 2.27 s | 0.36 s | 1.69 s | 4.8 + 4.4 GB |
| 800 x 800: Blatter, 48 ranks | 10 / 36 | 29.1 s | 16.3 s | 2.9 s | |
| Blatter, 4 GPUs | 10 / 54 | 9.1 s | 4.1 s | | 37.6 + 36.4 + 36.4 + 36.4 GB |
| MOLHO, 48 ranks | 7 / 65 | 3.74 s | 2.16 s | 0.79 s | |
| MOLHO, 1 GPU | 7 / 61 | 6.13 s | 0.97 s | 4.14 s | 27.5 GB |
| MOLHO, 1 GPU, cheaper smoother setup (below) | 7 / 61 | 4.09 s | 0.97 s | 2.10 s | |
| MOLHO, 2 GPUs | fails | | | | |
| MOLHO, 4 GPUs | 7 / 62 | 3.16 s | 0.47 s | 2.33 s | 9.0 + 7.7 + 7.7 + 7.7 GB |
| MOLHO, 8 GPUs (no `-log_view`) | 7 / 60 | | | | 7.2 + 7 x 4.2 GB |
| 1120 x 1120: Blatter, 8 GPUs | 10 / 54 | 9.3 s | 4.1 s | | 38.6 + 7 x 35.6 GB |

(Blatter: linear solves and setup are half of the total of both steps; on GPUs the
setup includes the coarse Jacobians and is not comparable.)

- Blatter at 400 x 400: one card is as fast as the 48 cores, two cards are 1.3 times
  faster. At 800 x 800 (12.8 million unknowns) four cards are 3.2 times faster than the
  48 cores; a card holds a 400 x 400 part of the grid in both cases (36 GB), and the
  solve takes 9.1 s on four cards against 7.6 s on one for a quarter of the problem.
  The nodes have 8 cards: 1120 x 1120 x 10 (25 million unknowns, 157 000 columns per
  card) takes 9.3 s on all of them, so 7.6, 9.1 and 9.3 s on 1, 4 and 8 cards at about
  the same load per card. No run on CPUs at this size (29.1 s x 1.96 = 57 s if it
  scales with the grid). The first card needs 3 GB more than the others: 1200 x 1200
  would need 44 of 46 GB there. The first step takes 47 s on one card (23 s to create
  the matrix, 20 s for a solve that creates the coarse matrices), 32 s on two
  (400 x 400), 58 s on four (800 x 800) and 68 s on eight (1120 x 1120).
- MOLHO: the 48 cores are 2.3 times (400) and 1.6 times (800) faster than one card. The
  linear solves are faster on the card (0.97 against 2.16 s at 800), the preconditioner
  setup is 5 times slower (4.1 against 0.8 s) and grows with the grid. 3.0 of the
  4.1 s are the setup of our smoother `pbjacobi_spmv` (`src/pbjacobi.cc`), measured
  with `-log_view :file:ascii_flamegraph` (the self time of `PCSetUp;KSPSetUp;PCSetUp`;
  it has no event of its own). It runs on one host core per rank, 7 times on each of 3
  levels: it scans all nonzero entries of the matrix for the diagonal blocks, inverts
  them and inserts them into a matrix block by block with `MatSetValues()`. On CPUs
  the same work is shared by the ranks and does not show. Plain Jacobi needs no such
  setup and the same number of iterations here (sliding bed), but 1214 instead of 26
  with the strong bed of ISMIP-HOM A (160 x 160, 6 ranks), so it is no replacement.
  Since then the setup looks for the entries of diagonal blocks only when the
  sparsity pattern changes, writes the inverses to the array of values of its matrix
  and inverts blocks with loops of fixed length; `PBJacobiSpMVSetUp` in `-log_view`
  shows its cost. On one laptop core at 800 x 800: 0.74 s instead of 1.8 s (21 calls),
  the same iterations and speeds; a repeated setup of the finest level takes 16 ms
  instead of 55 ms at 400 x 400. On one L40S at 800 x 800: 0.96 s instead of 3.0 s,
  so the solve takes 4.09 s instead of 6.13 s (48 cores: 3.74 s); all 92 MOLHO tests
  of the GPU build pass. What is left is bound by memory (reading 16 of 144 entries
  per block) and would need threads to shrink. The solve is now 2.1 s of setup (0.96 s
  of it this smoother), 0.97 s of linear solves and 0.94 s of Jacobians (0.24 s of
  that to copy values to the host, the workaround for `petsc-2`).
  The rest of the setup: `MatPtAP` 0.34 s, copies from the GPU 0.10 s, interpolation
  0.14 s, eigenvalue estimates 0.3 s. `MatSetPreallocationCOO()` takes 5.7 s once,
  outside the solve. Four cards (3.2 s) are 1.2 times faster than the 48 cores and
  1.9 times faster than one card; three quarters of the solve are setup.
- MOLHO is 7 to 8 times cheaper than Blatter on the 48 cores, 3 times on one card.
- MOLHO on two cards works at 400 x 400 and fails at 800 x 800 in the first `MatPtAP()`
  of `PCSetUp_MG()` with `CUSPARSE_STATUS_INSUFFICIENT_RESOURCES`
  (`MatProductSymbolic_MPIAIJBACKEND()`, `mpiaij.c:7419`) with 3.9 and 11.2 of 46 GB in
  use: the failure of `petsc-5` (section 6), now with 4 unknowns per node. On four
  cards 800 x 800 works.

### 7.7 Not done

- Grids beyond about a million unknowns on one GPU (section 7.8).
- Dirichlet boundaries, real geometries. Ice margins: on land only (section 7.10); no
  floating ice, no calving fronts.
- A comparison of `-ssa` to PISM's SSAFEM on the same problem. (The SSA mode is checked by
  the slab and by the manufactured solution.)

### 7.8 On GPUs

Two NVIDIA L40S, PETSc 3.26.2 with CUDA, libCEED `/gpu/cuda/gen` and `/gpu/cuda/ref`,
`-molho_dm_vec_type cuda -molho_dm_mat_type aijcusparse` (2026-12-14; the 86 tests that
existed then, with PETSc's `pbjacobi` as the default smoother): **75 of 86 pass**.

- All operator checks pass (1, 2 and 4 ranks, both backends), i.e. libCEED's assembly
  with interpolated values and gradients of the same field in one operator works on
  GPUs. All solves on 1 rank pass: LU, GAMG, geometric multigrid, matrix-free, Picard,
  the three sliding laws, convergence rates.
- 11 tests fail, all of them solves on 2 ranks with multigrid and point-block Jacobi
  smoothing: segmentation faults (5), linear solves that do not converge or need more
  iterations (72 with native assembly, 111 with libCEED's, for the same matrix), wrong
  solutions.
- With plain Jacobi smoothing the 2-rank solve is right (5158 KSP iterations for
  ISMIP-HOM A at 80 km, as on CPUs), and so is the default solver with CPU matrices on
  the same machine (72). `-molho_pc_type pbjacobi` alone crashes in
  `PCSetUp_PBJacobi_CUDA()` (`cudaMemcpy()`).
- Cause (PETSc): the sequential diagonal block of an MPIAIJCUSPARSE matrix has block
  size 1 (`-ksp_view` with `-molho_pc_type bjacobi -molho_sub_pc_type pbjacobi` prints
  "point-block size 1" and a `seqaijcusparse` matrix without `bs=4`). The setup of
  PCPBJACOBI takes the inverse blocks from that matrix (reciprocals of diagonal entries,
  one per row) and the block size from the parallel matrix (4), and copies four times
  more values to the GPU than there are. A draft of a report and a reproducer are in
  `upstream/` (`petsc-4`); the reproducer shows the crash on the GPU, and that the
  block size is missing right after `DMCreateMatrix()`.
- Remedy: `pbjacobi_spmv` (`src/pbjacobi.cc`), a PC that takes the block size from the
  parallel matrix, inverts the diagonal blocks on the host (once per Jacobian) and
  stores the result as a block-diagonal matrix of the type of the Jacobian. Applying it
  is a matrix-vector product, so it runs wherever the matrix type does. On CPUs it
  reproduces PETSc's `pbjacobi`: the same iteration counts as the only preconditioner
  (227 on 1, 2 and 4 ranks for ISMIP-HOM A at 80 km) and as the smoother of GAMG (72),
  solutions equal to round-off (4 `molho.smoothers.*` tests, 1 rank).
  GAMG's coarse levels are covered, too: the smoother is used on all levels, and
  PETSc's would meet the same block size problem there.
- With this smoother as the default **all 90 tests pass on the GPUs** (same machine and
  build options, 2026-12-14; 357 s), including the 11 that failed and the 4 comparisons
  of the two smoothers on 1 rank.
- One measurement: ISMIP-HOM C, 500 x 500 nodes at 1 km spacing (1 million unknowns),
  zero initial guess, `-molho_snes_rtol 1e-6`, default solver. One L40S with libCEED
  `/gpu/cuda/gen` versus 8 cores of the same node with native assembly; one run each.

  | | 1 GPU | 8 cores |
  |---|---|---|
  | Newton steps / KSP iterations | 7 / 91 | 7 / 94 |
  | nonlinear solve, s | 3.67 | 8.04 |
  | linear solves (without the setup), s | 0.60 | 5.06 |
  | preconditioner setup (7 times), s | 1.98 | 1.95 |
  | 7 Jacobians, s | 0.86 | 0.85 |
  | 9 residuals, s | 0.21 | 0.12 |

  The linear solves are 8 times faster on the GPU; the preconditioner setup (GAMG, with
  its Galerkin products re-computed in each Newton step and parts of its setup on the
  host) is not faster at all and is more than half of the solve now. Creating the
  matrix (`MatSetPreallocationCOO()`, on the host) takes another 2.3 s, once.
  Maximum speeds of the two solutions agree to 4e-10 (relative).
  A caveat about the CPU run: one rank spent 3.4 s waiting for messages
  (`VecScatterEnd`, 24 times the minimum over ranks), so its linear solve time may
  overstate what 8 cores need (process binding was not checked).
- Memory: the peak of `nvidia-smi`'s `memory.used` (sampled once per second during a
  7 s run, so possibly too low) was 27.0 GB for this run, i.e. 27 KB per unknown or
  108 KB per element. The Blatter solver with geometric multigrid needed 35 KB per
  element, i.e. about 16 KB per unknown (section 6.8; 800,000 unknowns in 360,000
  elements), so this is 1.7 times more per unknown. Not broken down; GAMG's Galerkin
  products on all levels are the first suspect.
- Where the memory goes (`-info :mat`): the work buffers of the 15 matrix products of
  GAMG's setup add up to 26.9 GiB, i.e. all of it; 21.6 GiB belong to the three products
  that create the first coarse level from the fine matrix (prolongator smoothing `A P`:
  4.7 GiB; `A P`: 11.2 GiB; `P^T (A P)`: 5.6 GiB). The matrices of the hierarchy are
  small (operator complexity 1.14).
- Geometric multigrid on the two finest levels and GAMG below
  (`-molho_pc_type mg -molho_pc_mg_levels 3 -molho_mg_coarse_pc_type gamg`; Galerkin
  products with bilinear interpolation, GAMG sees a 125 x 125 grid) needs less than
  half the memory and is faster, once coarse operators have the right block size:

  | 500 x 500, one L40S | SNES / KSP | `SNESSolve` | peak GPU memory |
  |---|---|---|---|
  | GAMG (the default) | 7 / 91 | 3.67 s | 27.0 GB |
  | geometric + GAMG, coarse operators with block size 1 | 7 / 189 | 3.42 s | 10.8 GB |
  | geometric + GAMG, block sizes corrected after the setup | 7 / 71 | 2.80 s | 11.8 GB |

  (CPUs: 72 KSP iterations.) Galerkin products lose their block size on one GPU rank
  (section 4.1): GAMG then treats the four unknowns of a node as unrelated, and
  point-block Jacobi on coarse levels is Jacobi.
- The third row used the Blatter solver's work-around (`fix_level_block_sizes()` in
  `src/block_sizes.cc`: set block sizes after the preconditioner was set up, then
  discard and rebuild GAMG on the coarsest level; for MOLHO also the smoothers). **This
  hangs for small problems on a GPU**: ISMIP-HOM A and C on 80 x 80 nodes (coarsest
  grid 20 x 20, 1600 unknowns), one rank, never return from `cusparseSpGEMM_compute()`
  in the `MatPtAP()` of `PCGAMGCreateLevel_GAMG()` that creates the first level of the
  rebuilt GAMG (stack traces 50 s apart are the same; `-info :mat` shows the two
  products before it complete). What was checked: it runs without the work-around
  (161 KSP iterations), with `-molho_mg_coarse_pc_gamg_agg_nsmooths 0` (71), and GAMG
  built once on a 20 x 20 grid with 4 x 4 blocks runs (72);
  `-molho_mg_coarse_pc_gamg_coarse_eq_limit 200` does not help; two ranks are not
  affected. (The Blatter solver once hung in a GAMG setup on a GPU, too, and that could
  not be reproduced: section 6.8.)
- The cause is memory that is used without being set, on the host: with glibc's
  `MALLOC_PERTURB_` set (255: new memory is zero; 85: new memory is 0xAA bytes) the same
  binary and options converge (8 SNES, 71 KSP iterations; twice), without it they hang
  after `0 SNES Function norm` (twice, 240 s limit; all on one L40S, in one loop). This
  is the mechanism of PETSc issue #2018 ("CUDA: deadlock in `cusparseSpGEMM_compute`
  from `MatProductSymbolic_ABC_Basic`", opened 2026-12-01, open on 2026-12-14; comments
  not read), which has our stack: in the symbolic phase of `MatPtAP()` the host values
  of the intermediate product `A P` are allocated, never set, and copied to the GPU for
  the second product, and cuSPARSE never returns if they contain a NaN with all bits
  set (for example two adjacent `PetscInt` -1 in a freed index array: a guess). It also explains why only a GAMG built a second
  time hangs: glibc gets large blocks from the kernel (zeros) the first time and
  re-uses freed ones, with their contents, later. That the place is the one named in
  the issue was not checked (it needs a PETSc built with the fix proposed there).
  Consequences:
  - Any GAMG setup with SEQAIJCUSPARSE matrices can hang, in principle, depending on
    what the memory it gets held before: the Blatter solver (which still rebuilds GAMG,
    `fix_level_block_sizes()`), `molho`, and each Newton step, because GAMG's Galerkin
    products are computed anew then. Seen twice in this work: the case above
    (always) and the Blatter run of section 6.8 (once).
  - `export MALLOC_PERTURB_=255` avoids it (with Open MPI: `mpiexec -x MALLOC_PERTURB_`).
    Its cost (every block is filled when allocated and when freed) was not measured:
    these runs took 115 s because they shared a core with left-over processes (below).
  - **A run that hangs like this survives `timeout`** (and the time limit of `ctest`):
    `mpiexec` is killed, the process stays, with parent 1, spinning on the core it was
    bound to. Open MPI binds every one-rank run to the same core, so each left-over
    process slows down all later runs on the node: after four of them a program that
    only calls `MPI_Init()` took 90 s instead of 3 (14 ms per `sched_yield()` in
    `strace -c -w`), and tests took 70 to 100 s instead of 5. This looked like a slow
    node or file system for hours. Check with
    `ps -u $USER -o pid,ppid,pcpu,psr,etime,comm --sort=-pcpu | head` and remove them
    with `pkill -9 -x molho`; to try a run that may hang use
    `mpiexec -n 1 timeout -s KILL 240 ./molho ...`, which kills the program itself.
  - `upstream/petsc-gamg-rebuild.c`, a PETSc-only program doing the same steps with its
    own matrix, does not hang, also with heap memory filled with 0xFF bytes beforehand
    (`-poison_heap`): there is no small reproducer.
- `molho` therefore sets the block size where it is lost: it replaces
  `DMCreateInterpolation()` of its grids (`molho_create_interpolation()` in
  `src/molho/grid.cc`) and sets the block size of the interpolation `P`.
  `MatProductSymbolic()` gives `P^T A P` the block size of `P`, so coarse operators are
  right from the start and nothing is rebuilt. Checked on CPUs by converting `P` to AIJ
  with block size 1, which is what PETSc does on a GPU (`-discard_level_block_sizes`;
  ISMIP-HOM A on 1 and 2 ranks: 69 KSP iterations, 69 with block sizes discarded and
  restored, 161 without the correction, the same count as on the GPU; 2
  `molho.block_sizes.*` tests). On the GPU (L40S, 1 and 2 ranks) these two tests give
  the same counts, 69 / 69 / 161, in 14 and 18 s, and the 80 x 80 ISMIP-HOM C run that
  hung completes with the CPU's result (7 SNES, 123 KSP iterations, maximum speeds
  equal to all 11 digits printed): no hang. All 92 MOLHO tests of the GPU build pass
  with this version (2026-12-14). The 500 x 500 run of the table was not repeated
  with it.
- 1000 x 1000 nodes (4 million unknowns) do not fit on one card (46 GB): out of memory
  in the first Galerkin product of GAMG (`MatPtAP()` in `PCGAMGCreateLevel_GAMG()`),
  i.e. the work buffers of section 6.8 again. Scaling the 500 x 500 peak gives about
  1.7 million unknowns (650 x 650 nodes) for one card.

### 7.9 Multigrid without matrix products: operators on coarse grids, matrix-free levels

GLIDE (the code this MOLHO form comes from) never assembles a matrix: it applies its
operator on each grid of a multigrid hierarchy and gets coefficients of coarse grids by
averaging the ones of the next finer grid. The geometric multigrid variant here
(`-molho_pc_type mg`) did the opposite: one assembled Jacobian and Galerkin products
`P^T A P` for all coarse levels. On GPUs that is where the memory goes, where the setup
time goes (section 7.6) and where `MatPtAP()` fails (`petsc-5`). Two alternatives now
exist; both compute operators of coarse levels on coarse grids
(`-molho_pc_mg_galerkin none`, `src/molho/levels.cc`):

- **assembled on all levels** (`-molho_pc_mg_galerkin none`, both assembly paths): no
  matrix products except inside GAMG on the coarsest level;
- **matrix-free** (`-mg_matrix_free`, libCEED): a matrix on the coarsest level only (for
  GAMG). On the other levels the Jacobian is applied by libCEED (the operator of
  `-jacobian_mf`), and the point-block Jacobi smoother gets its 4 x 4 diagonal blocks from
  `CeedOperatorLinearAssemblePointBlockDiagonal()` or (the default, see below) from 16
  applications of the operator.

How it works:

- PETSc asks for the operator of a coarse level by calling the Jacobian callback of the
  SNES with the coarse grid and the solution restricted to it
  (`KSPComputeOperators_SNES()`). Each coarse grid gets its own context (`MolhoApp`: grid,
  inputs, masks, libCEED operators), created the first time it is needed, so the code
  computing Jacobians is the same on all levels.
- Inputs (thickness, hardness, yield stress) are restricted from the next finer grid:
  weighted averages (the transpose of the bilinear interpolation, scaled to preserve
  constants; the default) or injection (`-coarse_inputs injection`). They are not
  recomputed from a formula: a model has them on its own grid only.
- PETSc gets the matrix of a level from `DMCreateMatrix()`. The coarsening hook replaces
  this function of coarse grids: it returns a matrix with libCEED's sparsity pattern or a
  matrix-free operator. A coarse grid does not know the grid it was created from, so the
  hook records that, too.
- PETSc evaluates the residual on a coarse grid before it asks for the Jacobian and
  ignores the result. Jacobians here do not need that call, so it does nothing on coarse
  grids.
- A matrix-free operator provides the smoother through functions attached to the matrix
  (`blatter.hh`); `pbjacobi_spmv` is where PETSc finds it. Two ways:
  - `-mg_probe_blocks 0`, `PBJACOBI_SPMV_GET_BLOCKS`: libCEED assembles the block diagonal
    into a vector with 16 values per node (on the GPU if vectors are there); contributions
    of elements owned by other ranks are added, prescribed degrees of freedom are handled
    as in the operator, and `pbjacobi_spmv` inverts the blocks on the host and applies
    them as a matrix, as for assembled operators.
  - the default, `PBJACOBI_SPMV_SETUP` and `PBJACOBI_SPMV_APPLY`: nodes `(i, j)` get the
    colour `(i mod 2) + 2 (j mod 2)`, so the four nodes of an element have four colours.
    The Jacobian applied to a vector that is 1 in the component `c` at the nodes of one
    colour gives the column `c` of the diagonal blocks of these nodes: 16 applications
    (4 colours, 4 components) give all blocks. Two libCEED operators with one "element"
    of one node per grid node, acting on the arrays of global vectors, invert the blocks
    (Gauss-Jordan with partial pivoting in a QFunction) and multiply by them. No matrix,
    no sparsity pattern, nothing on the host. (A periodic direction needs an even number
    of nodes, which a grid that has a coarser one always has; otherwise the first way is
    used.)
- The sparsity pattern of libCEED (`CeedOperatorLinearAssembleSymbolic()`) is now computed
  only for levels that have a matrix.

Checks (laptop):

- `-verify -verify_levels 3`: on each of three levels the Jacobian assembled by libCEED
  equals the native one to `2e-15`, the matrix-free product equals the assembled one to
  `3e-16`, and libCEED's diagonal blocks equal the ones of the assembled matrix to
  `9e-16` (1 and 3 ranks, with `-ssa`, both ways to restrict inputs; tests
  `molho.levels.*`). The smoother of the matrix-free operator applied to a vector equals
  the one built from the assembled matrix to `5e-12` with either way to get the blocks
  (the frozen bed of experiment A: the blocks are badly conditioned).
- The three variants of "operators on coarse grids" (native assembled, libCEED assembled,
  matrix-free) are one preconditioner: same iteration counts and solutions (tests
  `molho.matrix_free.*`).
- Against Galerkin coarse operators, ISMIP-HOM at 1 km spacing, 160 x 160, 3 levels, GAMG
  on the coarsest, SNES rtol 1e-6, KSP rtol 1e-5 (SNES / KSP iterations):

  | | Galerkin | on coarse grids, assembled | matrix-free |
  |---|---|---|---|
  | A, 1 rank | 7 / 33 | 7 / 33 | 7 / 33 |
  | A, 6 ranks | 7 / 33 | 7 / 33 | 7 / 33 |
  | C, 1 rank | 7 / 62 | 7 / 63 | 7 / 63 |
  | C, 6 ranks | 7 / 62 | 7 / 61 | 7 / 61 |

  Maximum speeds agree to 9 digits. Coarse operators from averaged inputs are as good as
  Galerkin products here (periodic, no margins).
- No memory leaks (`-malloc_dump`); all 573 tests pass.

Cost on CPUs: ISMIP-HOM C at 1 km spacing, 4 levels, GAMG on the coarsest, libCEED
`/cpu/self/opt/blocked`, the laptop of section 6.1 (times in seconds; memory: the sum of
the largest resident sizes of all ranks):

| | SNES / KSP | solve | linear solves | PC setup | Jacobians | memory |
|---|---|---|---|---|---|---|
| 400 x 400, 6 ranks: Galerkin | 7 / 62 | 3.9 | 1.6 | 0.9 | 1.2 | 4.6 GB |
| on coarse grids, assembled | 7 / 58 | 3.9 | 1.5 | 1.1 | 1.6 | 4.9 GB |
| matrix-free | 7 / 58 | 7.5 | 4.8 | 2.5 | 0.03 | 2.3 GB |
| 800 x 800, 6 ranks: Galerkin | 7 / 61 | 15.0 | 6.2 | 3.5 | 5.0 | 17.4 GB |
| on coarse grids, assembled | 7 / 58 | 15.3 | 5.9 | 4.2 | 6.4 | 18.8 GB |
| matrix-free | 7 / 58 | 29.9 | 19.5 | 9.7 | 0.10 | 8.4 GB |
| 800 x 800, 1 rank: Galerkin | 7 / 61 | 62.0 | 19.7 | 13.9 | 26.6 | 14.8 GB |
| matrix-free | 7 / 60 | 155.6 | 103.1 | 49.2 | 0.42 | 8.0 GB |

- Assembling on coarse grids costs the same as Galerkin products on CPUs (the Jacobians
  of coarse levels replace the products) and needs no `MatPtAP()` outside of GAMG.
- Matrix-free: half the memory and twice (6 ranks) to 2.5 times (1 rank) the time. A
  matrix-free product costs about 5 times an assembled one: Q1 elements are the worst
  case for matrix-free methods on CPUs (36 nonzeros per row is little, and the kernel
  re-interpolates the state and re-evaluates the viscosity and the sliding law at each
  quadrature point in every product). Half of the setup is the block diagonal from
  libCEED (4.6 of 9.7 s; 21 calls), which costs a third of a full assembly; the rest is
  mostly the eigenvalue estimates of the Chebyshev smoothers (matrix-free products
  again).
- So on CPUs this is a way to save memory, not time.
- The table uses libCEED's block diagonal (`-mg_probe_blocks 0`). With blocks from 16
  applications of the operator (the default) the 800 x 800 run on 6 ranks takes 31.2 s
  (the smoother setup 6.3 instead of 4.6 s: 16 slow products) and 3.9 GB instead of
  8.4 GB: libCEED's assembly keeps the linearized QFunction, 144 values per quadrature
  point.

On GPUs (chinook, L40S cards, section 7.6; `/gpu/cuda/gen`, 800 x 800, 4 levels; the
18 tests `molho.levels.*` and `molho.matrix_free.*` pass there), with libCEED's block
diagonal inverted on the host (the first version):

| | SNES / KSP | solve | linear solves | PC setup | Jacobians | GPU memory |
|---|---|---|---|---|---|---|
| 1 card: Galerkin | 7 / 61 | 4.08 s | 0.98 s | 2.08 s | 0.94 s | 28.0 GB |
| on coarse grids, assembled | 7 / 60 | 8.56 s | 0.96 s | 6.58 s | 2.35 s | 14.5 GB |
| matrix-free | 7 / 60 | 5.34 s | 1.54 s | 3.71 s | 0.11 s | 8.1 GB |
| 2 cards: Galerkin | fails (`petsc-5`) | | | | | |
| on coarse grids, assembled | 7 / 63 | 5.59 s | 0.69 s | 4.42 s | 0.81 s | 8.2 + 7.4 GB |
| matrix-free | 7 / 63 | 4.06 s | 1.03 s | 2.97 s | 0.10 s | 5.0 + 4.2 GB |

- Matrix-free on one card: 3.4 times less memory than Galerkin and 1.3 times the time.
  It also has no `MatSetPreallocationCOO()` of the Jacobian (5.7 s once, outside of the
  solve). A product by libCEED costs 1.7 times one by cuSPARSE (3151 products: 1.71
  against 1.00 s, including the ones by the matrix of the smoother). 1.97 s of the setup
  are the smoother (libCEED's block diagonal 21 times, inverted on the host) and 0.8 s
  the creation of the levels (once).
- Both alternatives work on two cards, where Galerkin products fail. Matrix-free is the
  fastest MOLHO run at this size on up to two cards (4.06 s).
- Assembling on coarse grids is the slowest: on a GPU a Galerkin product is cheap
  (0.13 s for 42 numeric products) compared to assembling and inserting the coarse
  matrices (1.4 s), and the sparsity patterns of the coarse levels cost 3.6 s once
  (inside the setup).

With the smoother that stays on the device (16 products, inversion and application by
libCEED; the default) and `-solves 3`: the first solve contains one-time costs (sparsity
patterns, creation of levels, compilation of kernels), the second and third take the
same time to 0.01 s. The same node, 800 x 800, 4 levels; times of the second solve:

| | SNES / KSP | first solve | solve | linear solves | PC setup | smoother setup | Jacobians | GPU memory |
|---|---|---|---|---|---|---|---|---|
| 1 card: Galerkin | 7 / 61 | 4.11 s (+ 5.69 s) | 3.17 s | 0.96 s | 1.40 s | 0.74 s | 0.77 s | 27.5 GB |
| matrix-free, blocks by libCEED, host | 7 / 60 | 6.79 s | 3.26 s | 1.53 s | 1.69 s | 1.12 s | 0.02 s | 7.7 GB |
| matrix-free, the default | 7 / 60 | 8.59 s | 2.53 s | 1.51 s | 0.97 s | 0.45 s | 0.02 s | 3.7 GB |
| 2 cards: matrix-free, the default | 7 / 63 | 3.46 s | 1.68 s | 0.99 s | 0.67 s | 0.24 s | 0.01 s | 2.6 + 2.2 GB |

(5.69 s: `MatSetPreallocationCOO()` of the Jacobian, before the first solve.)

- Matrix-free multigrid with this smoother is 1.25 times faster than Galerkin coarse
  operators on one card and needs 7.5 times less memory (3.7 instead of 27.5 GB for 2.56
  million unknowns). One card is now 1.5 times faster than the 48 cores of the node
  (3.74 s, section 7.6; it was 1.6 times slower), two cards 2.2 times.
- The linear solves are 1.6 times slower than with assembled matrices (products by
  libCEED against cuSPARSE); the setup and the Jacobians more than make up for it: no
  assembly, no Galerkin products, no copy of matrix values to the host.
- The smoother setup takes 0.45 instead of 1.12 s (21 setups of 16 products each) and
  the blocks applied by libCEED cost the same as the matrix they replace (`PCApply` 1.31
  and 1.32 s). libCEED's assembly of the block diagonal held half of the memory.
- The first solve takes 6.1 s longer than a later one (Galerkin: 0.9 s plus the 5.7 s of
  the sparsity pattern): creation of the levels 2.2 s, and the first use of each operator
  (compilation of kernels: each level has its own operators) in the Jacobian (0.9 s) and
  in the smoother (1.5 s). It varied between runs (level creation: 0.8 to 6.2 s) while a
  process left over from an earlier session was holding a core and a card; with that
  process gone it was 1.5 to 2.2 s. Timings of single solves from that session are in
  the table above this one and are not comparable.
- Not done: store the linearization at quadrature points once per Newton step
  (viscosity, sliding coefficient and their derivatives) instead of recomputing it in
  every product, to make products cheaper; share compiled kernels between levels.

### 7.10 Ice margins: the whole grid and a thin-ice regularization

GLIDE's way, chosen over PISM's (ice-free nodes dropped, a boundary condition at the
front) because of GPUs: the equations are solved at all nodes, ice-free ground included,
so the set of elements never changes and libCEED operators, sparsity patterns and
multigrid levels survive a moving margin. (For the Blatter port the changing set of
elements is item 1 of section 5.) Options: `-H_reg` (m), `-H_reg_strain_rate` (1/year).

What changes in the equations (header of `qfunctions/molho-common.h`; formulas from
GLIDE's `stress.cu` and `viscosity.cu`):

- `1 / H^2` becomes `D = 1 / (H^2 + H_reg^2)` in the effective strain rate, and
  `eta / H` becomes `eta H D` in the equation of `U_d`: the pair the functional needs,
  so the Jacobian stays symmetric.
- With that alone nothing resists `U_d` where `H = 0`. A "spring" is added: the
  coefficient of `U_d` is `4 kappa_2 (eta H D + sigma)` with
  `sigma = eta_0 (H_eff - H) D`, `H_eff = sqrt(H^2 + H_reg^2)`, where `eta_0` is a
  viscosity that does not depend on the solution. About `eta_0 / H_reg` on bare ground.
- Nothing else: the driving stress `rho g H grad(s)` needs no boundary condition at a
  margin on land (integrated over the margin it is the pressure of the cliff,
  `rho g H^2 / 2`), membrane stresses vanish with `H`, and on bare ground the equation of
  `U` is `beta U_b = 0`. So the bed has to resist sliding everywhere: the yield stress
  has to be positive at ice-free nodes (checked).

The test problem (`-problem dome`, `tests/molho/dome.opts`): a dome on a flat bed in the
middle of a square domain that is not periodic, `s = H_0 (1 - (r / R)^p)^q`, zero for
`r > R`. Default: the steady state of the isothermal SIA (`p = 4/3`, `q = 3/8`), whose
margin is a cliff one grid cell wide (about 800 m of ice next to none on a 5 km grid).
`H_0` = 3000 m, `R` = 240 km, a uniform basal resistance of 1e4 Pa a/m, a third of the
nodes ice-free. There is no exact solution; MOLHO has to approach the SIA with sliding
where membrane stresses are small, and the two are compared where `0.25 R < r < 0.75 R`.

Checks (Mac, CPU):

- Operators: libCEED versus native, Jacobians versus finite differences, symmetry,
  matrix-free versus assembled, three multigrid levels, diagonal blocks and smoothers; on
  1 to 4 ranks, with `-ssa`, with injected inputs, on a 40 x 37 grid split into three
  parts: all within the tolerances used for periodic problems (1.7e-15 for Jacobians).
  The code for grids that are not periodic was there and had never run.
- The manufactured solution with `-H_reg 1000` (ice 800 to 1200 m thick, so the new terms
  are as large as the ones they replace; the source term is computed with them,
  independently of the solver's code): errors decrease at the rates 2.00 and 2.01.
- The dome versus the SIA, relative difference in the maximum norm over
  `0.25 R < r < 0.75 R`, `H_reg` = 25 m: 0.46% (65 x 65 nodes), 0.69% (129), 0.75% (257),
  0.77% (1025); basal velocities agree to 0.3%. The difference is the spring (below), not
  the margin: 0.08% with `H_reg` = 10 m.
- Solver: Newton converges in 8 iterations on all grids tried (65 to 1025 nodes per
  side), also with `-ssa` (7), a frozen bed, a plastic bed that holds (yield stress
  1 MPa), `q = 0.25` and the regularized Coulomb law (12). Picard: 37. No leaks.
- 25 tests (`molho.*dome*`, `molho.*thin_ice*`); all 598 tests pass.

Two things needed care.

**The spring is 100 times too stiff with PISM's viscosity regularization.** GLIDE uses the
viscosity at zero strain rate for `eta_0`. Its regularization is 1e-6 (a strain rate of
1e-3 1/year; it works in years, although the attribute of the field says `s^{-2}`: my
reading of its examples); PISM's is 1e-12 1/year^2, and with `n = 3` that makes `eta_0`
100 times larger. Relative to `eta / H` the spring is `(eta_0 / eta) H_reg^2 / (2 H^2)`
for thick ice: it decays slowly, and the velocity changes by `n` times that. With PISM's
regularization and `H_reg` = 25 m the dome was 43% slower than the SIA in the region
above: 23% slower where the ice is 2.5 km thick, 55% where it is 1.7 km. So the strain
rate that defines `eta_0` is a parameter of its own here (`-H_reg_strain_rate`, 1e-3
1/year by default: GLIDE's behaviour).

| difference from the SIA, 129 x 129 nodes | |
|---|---|
| `H_reg` = 5, 10, 25, 50, 100 m | 0.19%, 0.08%, 0.69%, 3.3%, 12% |
| `H_reg` = 25 m, `eta_0` at 0 (PISM's regularization), 1e-3, 1e-2, 1e-1 1/year | 43%, 0.69%, 0.05%, 0.21% |

With the defaults the ice is 0.5% slower where it is 2.2 km thick and 2.6% slower where
it is 1.3 km thick (20 km from the margin). Thinner ice than that was not looked at: on a real glacier a few hundred meters thick the same formula gives more, and
`H_reg` or the strain rate has to be chosen with that in mind.

**Coarse grids must not recompute the spring from the averaged thickness.** Multigrid
with operators computed on coarse grids (`-molho_pc_mg_galerkin none`, which
`-mg_matrix_free` needs) averages inputs onto coarse grids. At the cliff the average of
zero and 800 m is 400 m, the spring of 400 m of ice is next to nothing, and the spring of
the ice-free node (by my estimate three to four orders of magnitude above the other
entries of the matrix on a 5 km grid) is lost.
The solver needed three times the iterations of Galerkin coarse operators (119 instead
of 40 KSP iterations at 129 x 129; a dome whose thickness goes to zero linearly, or one
without a margin: no difference). Fix: `sigma` is a nodal input field, computed from
the thickness on the finest grid and *averaged* onto coarse grids like the thickness,
and interpolated to quadrature points on all levels. (`D` is still computed from the
interpolated thickness.) KSP iterations, 4 ranks, tolerances 1e-6 / 1e-5:

| | 129 x 129, 3 levels | 257 x 257, 3 levels | 513 x 513, 4 levels | 1025 x 1025, 4 levels |
|---|---|---|---|---|
| Galerkin | 40 | 39 | 34 | 52 |
| coarse grids, assembled | 40 | 39 | 37 | 52 |
| matrix-free | 40 | 39 | 37 | 52 |
| GAMG | 41 | 46 | | |

(513 and 1025: 6 ranks.) A test compares the iteration counts to Galerkin's
(`run_test.py matrix_free --galerkin-ksp-slack`).

Times on the laptop are as in section 7.9 (1025 x 1025, 6 cores: Galerkin 21.1 s,
coarse grids 20.1 s, matrix-free 56.3 s). Not run on a GPU yet; the QFunctions changed
(two more values per quadrature point, one more nodal field).

Limits:

- Land only. Floating ice and calving fronts need the water pressure and a drag for
  ice-free ocean; GLIDE has formulas for both (a flotation-excess variable, a "water
  drag"), PISM has its own, and neither is here.
- A plastic bed weaker than the driving stress under the whole dome (50 and 200 kPa were
  tried) has no solution the solver finds: Newton diverges with a direct solver, too,
  with speeds of 1e6 m/year and more. That is the problem, not the margin: nothing holds
  the dome.
- The deformational velocity at the first ice-free node is not zero (-1 m/year next to
  1200 m/year), and the depth-averaged velocity there is about 10 m/year: the node shares
  elements with icy nodes.
- At the edge of a domain that is not periodic the natural boundary condition applies
  (no membrane stress). Not tested with ice at the edge, except for one run with a dome
  larger than the domain, which converged.
- "Rock cannot push ice" (GLIDE's clip of the driving stress next to a bed higher than
  the ice surface) is not here: the dome's bed is flat.

## 8. Open questions

- On the GPU: several GPUs (section 6.5 has one GPU shared by several ranks); whether
  the solver setup of section 6.3 holds up for real geometries; why libCEED's CPU
  assembly is slower than PISM's loops at larger sizes.
- Licensing: files lifted from PISM carry its GPL-3 headers. libCEED is BSD-2. Sharing
  this directory with libCEED developers as it is works; contributing parts of it to
  libCEED (e.g. as an example) would need the PISM authors to relicense those files.
