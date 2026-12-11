# Porting PISM's Blatter solver to libCEED: notes from the mini-app

These notes record what it took to move the residual and Jacobian of PISM's Blatter-Pattyn
solver (`src/stressbalance/blatter/`) to libCEED in a standalone setting, and what a port
*inside* PISM would need on top of that. Read [README.md](README.md) first.

## 1. Status

Done and tested on CPUs (macOS/arm64, PETSc 3.26.2, MPICH, libCEED 1.1.2; backends
`/cpu/self/{ref,opt}/{serial,blocked}`; 1, 2 and 4 MPI ranks):

| Check | Result |
|---|---|
| Native path versus PISM, all 18 reference cases (ISMIP-HOM A-D at L = 10 and 80 km; XY, XZ, CFBC, Halfar, van der Veen at two resolutions each) | velocities agree to 1e-10 or better (relative, max norm; most cases 1e-13 to 1e-15) |
| Errors of verification tests (versus exact solutions) | equal to PISM's; convergence rates >= 2 |
| libCEED versus native: residual at a random state | 1e-14 or better |
| libCEED versus native: assembled Jacobian (Newton and Picard) | 1e-14 or better (Frobenius norm) |
| libCEED matrix-free Jacobian versus assembled | 1e-15 |
| Jacobian versus centered finite differences of the residual (both paths) | 1e-9 or better |
| All three sliding laws with q = 0.25 | same as above |
| libCEED versus native: solutions, same solver options | 1e-9 or better; the same number of SNES iterations |
| libCEED solutions versus PISM | same as the native path |

All of this is in `ctest`: 321 tests, all passing. (On a heavily loaded machine a few
parallel tests timed out or ended with an MPICH error in `MPI_Finalize` after printing
correct results; they pass when rerun.)

Not done: GPU runs. The code is written for them (QFunctions follow libCEED's rules for
just-in-time compilation; vectors are passed to libCEED using the memory type PETSc
reports; the Jacobian is assembled using PETSc's COO interface), but none of it has been
run on a GPU yet. `scripts/gpu-build.sh` is the (untested) recipe.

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
4. **Quadrature at grounding lines and partially submerged faces is not ported.** PISM
   switches to a 100-point rule in elements containing the grounding line (sliding) and
   on lateral faces crossing sea level (ocean pressure). The libCEED path stops with an
   error if such an element or face is present *and* the corresponding term is active.
   None of the nine test problems needs it (the van der Veen test has partially
   submerged faces, but its lateral load is a manufactured one, and there the two rules
   give the same result). A port would add a second basal and a second lateral
   sub-operator over just those faces, using a basis with the 10x10 rule
   (`CeedBasisCreateTensorH1()` with custom quadrature points and weights). The
   QFunctions would not change: they already evaluate the floatation criterion and the
   water depth at quadrature points.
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
    fixed on the branch `aaschwanden/fix-fem-dot-and-face-normals`, and the lifted code
    here has the corrected versions.
12. **Marine-margin faces at Dirichlet boundaries.** In the CFBC test PISM's
    `marine_boundary()` flags faces at *both* ends of the domain; contributions of faces
    at the Dirichlet end land in rows that are overwritten. The libCEED path does the
    same (the mask removes them). Harmless, but it means "number of lateral faces" is
    not "length of the calving front".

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
4. **Margin quadrature** (item 4 above): required for real geometries with floating ice.
   This is the main missing piece of physics.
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

## 6. Performance (CPU, for orientation only)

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

## 7. Open questions

- GPU results: which backends work, how assembly and operator application compare to the
  CPU, what the per-time-step setup costs.
- Licensing: files lifted from PISM carry its GPL-3 headers. libCEED is BSD-2. Sharing
  this directory with libCEED developers as it is works; contributing parts of it to
  libCEED (e.g. as an example) would need the PISM authors to relicense those files.
