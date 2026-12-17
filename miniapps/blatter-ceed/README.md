# Blatter mini-app: PISM's Blatter-Pattyn solver, standalone, with a libCEED port

This directory contains PISM's first-order (Blatter-Pattyn) stress balance solver isolated
from the rest of PISM. It needs MPI, PETSc and libCEED only: no `libpism`, no PISM headers,
no NetCDF.

One executable (`blatter`) contains two implementations of the residual and the Jacobian
sharing everything else (grid, problem setup, the SNES solver, error norms, output):

- `-assembly native`: element loops lifted from `src/stressbalance/blatter/` with minimal
  changes. This is "PISM's Blatter solver without PISM" and reproduces PISM itself.
- `-assembly ceed`: [libCEED](https://github.com/CEED/libCEED) operators (CPU and GPU).
  Reproduces the native path to round-off.

It runs the ISMIP-HOM experiments A, B, C, D, all five Blatter verification tests from
PISM (`test/blatter_verification.py`): XY, XZ, XZ-CFBC, XZ-Halfar, XZ-van der Veen, and a
synthetic marine ice sheet (`-problem marine`) with a grounding line, an ice shelf and a
calving front, which needs PISM's 100-point quadrature at grounding lines and on
partially submerged faces.

A second executable (`molho`) solves the MOLHO stress balance, a depth-integrated model
with two 2D velocity fields that sits between the SSA and Blatter, on the same horizontal
grid and with the same two assembly paths: see [MOLHO](#molho) below.

See [PORTING_NOTES.md](PORTING_NOTES.md) for what was learned and what a port of the solver
*inside* PISM would need.

## Building

```bash
cmake -S . -B build
cmake --build build -j
ctest --test-dir build -j 6            # all 634 tests: about 2 minutes on a 12-core laptop
ctest --test-dir build -j 6 -LE long   # skip solves of 3D problems
ctest --test-dir build -j 6 -R molho   # the MOLHO solver only (108 tests, 15 seconds)
```

PETSc (3.21 or newer, real double precision scalars) and libCEED are found using
`pkg-config`: add directories containing `PETSc.pc` and `ceed.pc` to `PKG_CONFIG_PATH` if
necessary. Tests need Python 3 with NumPy.

### With PISM's development environment

`environment-dev.yml` in the PISM repository installs libCEED using `pip`; its C library
ends up in Python's `site-packages`:

```bash
conda activate pism-dev
SP=$(python -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")
export PKG_CONFIG_PATH=$SP/libceed/lib/pkgconfig:$CONDA_PREFIX/lib/pkgconfig:$PKG_CONFIG_PATH
cmake -S . -B build && cmake --build build -j
```

### On a machine with an NVIDIA GPU

Tested setup (all 287 tests pass, with `/gpu/cuda/gen` and `/gpu/cuda/ref`):

| | |
|---|---|
| GPU, driver | RTX 3090 (compute capability 8.6), driver 580.196, which supports CUDA 13.0 |
| PETSc | 3.26.2 from conda-forge, a `cuda13_real` build, with `cuda-version` pinned to 13.0 |
| MPI | MPICH from conda-forge (not GPU-aware). Open MPI from conda-forge is GPU-aware and works, too: see below. |
| libCEED | 1.1.2 built from source with `CUDA_TARGETS=sm_86` |

What it took, step by step. Sections 4.1, 6 and 9 of `PORTING_NOTES.md` have the
details and the timings.

A second machine, a cluster node with L40S cards (compute capability 8.9, driver
610.57, CUDA 13.3): all 411 tests pass with the same PETSc from conda-forge, Open MPI
from conda-forge and libCEED built with `CUDA_TARGETS=sm_89` against the cluster's CUDA
13.3.1 module. Two things were different there: environment modules loaded by default
(a compiler, another MPI) have to be unloaded (`module purge`, then load CUDA only),
because their `CPATH` and `CMAKE_PREFIX_PATH` win over the conda environment; and it
helps to name the compilers, MPI wrappers and `pkg-config` of the conda environment
explicitly when configuring (`-DCMAKE_C_COMPILER=...`, `-DMPI_C_COMPILER=...`,
`-DPKG_CONFIG_EXECUTABLE=...`).

**1. Check what the driver supports.**

```bash
nvidia-smi                                                   # "CUDA Version" in the header
nvidia-smi --query-gpu=compute_cap --format=csv,noheader     # 8.6 -> sm_86
```

No part of the software stack may use a CUDA toolkit newer than the "CUDA Version"
reported here if its code gets recompiled by the driver at run time: the driver rejects
it with `cudaErrorUnsupportedPtxVersion` (222).

**2. Get a PETSc with CUDA.** We did not build PETSc: conda-forge has CUDA builds. PISM's
development environment (`pism-dev`) does *not* contain one.

```bash
mamba create -n blatter-gpu -c conda-forge "petsc=*=cuda13_real*" "cuda-version=13.0" \
    c-compiler cxx-compiler cmake make pkg-config python numpy
mamba activate blatter-gpu                                   # sets PETSC_DIR
grep PETSC_HAVE_CUDA $PETSC_DIR/include/petscconf.h          # has to print a line
```

- `cuda13_real*` selects a build for CUDA 13 with real scalars; `mamba search -c
  conda-forge "petsc=*=cuda*"` lists what is available.
- `cuda-version=13.0` is the pin from step 1. Without it conda installs the newest CUDA
  13.x libraries (13.5 at the time) and PETSc fails with error 222 on a driver that
  supports 13.0.
- To build PETSc from source instead, configure it with `--with-cuda=1
  --with-cuda-dir=...`. `scripts/gpu-build.sh` contains a configure command, but that
  part was not run to the end.

**3. Build libCEED with CUDA** using a CUDA toolkit installed on the machine (`CUDA_DIR`
is the directory containing `bin/nvcc`):

```bash
git clone --depth 1 -b v1.1.2 https://github.com/CEED/libCEED.git
make -C libCEED -j 8 CUDA_DIR=/usr/local/cuda CUDA_TARGETS=sm_86 OPT="-O3 -march=native"
make -C libCEED install prefix=$HOME/local/blatter-gpu/ceed CUDA_DIR=/usr/local/cuda CUDA_TARGETS=sm_86
```

`CUDA_TARGETS` (from step 1) matters: without it `nvcc` compiles libCEED's own kernels
for an older architecture, the driver recompiles them at run time, and this fails if
`nvcc` is newer than the driver (here: 13.2 versus 13.0). libCEED's `/gpu/cuda/ref`
backend does not notice the failure and assembles a Jacobian of zeros.

**4. Build the mini-app and run the tests on the GPU.**

```bash
export PKG_CONFIG_PATH=$PETSC_DIR/lib/pkgconfig:$HOME/local/blatter-gpu/ceed/lib/pkgconfig:$PKG_CONFIG_PATH
cmake -S . -B build-gpu \
  -DBLATTER_CEED_BACKENDS="/gpu/cuda/gen;/gpu/cuda/ref" \
  -DBLATTER_TEST_OPTIONS="-bp_dm_vec_type;cuda;-bp_dm_mat_type;aijcusparse;-use_gpu_aware_mpi;0"
cmake --build build-gpu -j 8
ctest --test-dir build-gpu -j 4          # 287 tests
```

`scripts/gpu-build.sh` does steps 3 and 4 (run it in the environment created in step 2):

```bash
CUDA_DIR=/usr/local/cuda PREFIX=$HOME/local/blatter-gpu scripts/gpu-build.sh
```

**A GPU-aware MPI (optional).** Not needed with one rank per GPU, and more than one rank
on one GPU is much slower (`PORTING_NOTES.md`, section 4.1). conda-forge's Open MPI is
built with CUDA support, switched off by default:

```bash
mamba create -n blatter-gpu-ompi -c conda-forge "petsc=3.26.2=cuda13_real*" "openmpi=5.*" \
    "cuda-version=13.0" c-compiler cxx-compiler cmake make pkg-config python numpy
mamba activate blatter-gpu-ompi
export OMPI_MCA_opal_cuda_support=true                       # in every new shell
ompi_info --parsable --all | grep mpi_built_with_cuda_support:value
```

Then build the mini-app as in step 4 in a different build directory (libCEED does not
use MPI and can be reused) and leave out `-use_gpu_aware_mpi 0`.

**5. Run on the GPU.** Three groups of options:

| Options | Meaning |
|---|---|
| `-assembly ceed -ceed /gpu/cuda/gen` | assemble residuals and Jacobians on the GPU (`/gpu/cuda/ref` works, too, and is slower) |
| `-bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse` | PETSc vectors and matrices on the GPU, so that the linear solver runs there. Note the prefix `bp_`: `-dm_vec_type` is ignored. |
| `-use_gpu_aware_mpi 0` | needed if MPI is not GPU-aware: PETSc aborts without it. Alternatively: `export PETSC_OPTIONS="-use_gpu_aware_mpi 0"`. |

A solver in which everything runs on the GPU: the solver setup of real-geometry runs of
PISM with Chebyshev/Jacobi instead of SOR smoothing (PETSc runs SOR on the CPU). ISMIP-HOM
C on a 200 x 200 x 10 grid:

```bash
mpiexec -n 1 ./build-gpu/blatter -options_file tests/reference/ismip-hom-c-010.opts \
  -Mx 200 -My 200 -dx 50 -dy 50 -Mz 10 -coarsening_factor 3 \
  -assembly ceed -ceed /gpu/cuda/gen \
  -bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse -use_gpu_aware_mpi 0 \
  -bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-3 -bp_snes_ksp_ew 1 -bp_snes_ksp_ew_version 3 \
  -bp_ksp_type fgmres -bp_pc_type mg -bp_pc_mg_levels 3 \
  -bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type jacobi -bp_mg_levels_ksp_max_it 4 \
  -bp_mg_coarse_ksp_type gmres -bp_mg_coarse_ksp_rtol 1e-2 -bp_mg_coarse_ksp_max_it 50 \
  -bp_mg_coarse_pc_type gamg \
  -log_view -log_view_gpu_time
```

In the output of `-log_view` the last columns of each event show how much of it ran on
the GPU ("GPU %F") and how much data was copied between the CPU and the GPU
("CpuToGpu", "GpuToCpu": count and size in MB). With SOR smoothing `MatSOR` shows 0% and
gigabytes of copies.

The mini-app contains workarounds for problems found on the GPU in libCEED and in
PETSc 3.26.2 (see `-coo_sync_host` and `-fix_level_block_sizes` below, and section 9 of
`PORTING_NOTES.md`). Without the PETSc ones a solve
with a multigrid preconditioner still converges, but takes several times more
iterations or does not converge at all.

**6. Benchmarks.**

```bash
# residual and Jacobian evaluations: native, libCEED on the CPU, libCEED on the GPU
NP=8 scripts/bench.sh build-gpu/blatter

# complete solves: iteration counts, times, PETSc's per-event timings
scripts/solve-bench.sh build-gpu/blatter 200                               # GPU, 1 rank
TARGET=cpu NP=8 scripts/solve-bench.sh build-gpu/blatter 200               # 8 cores
SETUP=ismip-hom CONFIGS="cheb2 cheb4" scripts/solve-bench.sh build-gpu/blatter 200
scripts/cpu-gpu-compare.sh build-gpu/blatter 200   # PISM's assembly and libCEED on 8 cores, libCEED on the GPU: a table
```

`solve-bench.sh` knows two solver setups (`SETUP=production`, the one of real-geometry
runs of PISM, and `SETUP=ismip-hom`, the one of `examples/ismip-hom/abcd`) and three
smoothers (`CONFIGS`: `sor`, `cheb2`, `cheb4`); see the comment at the top of the script.

**Problems we ran into:**

| Symptom | Cause and fix |
|---|---|
| `Unknown vector type: cuda` | PETSc was built without CUDA (e.g. the one in `pism-dev`, found through `PETSC_DIR` set by conda): step 2 |
| `-dm_vec_type`, `-dm_mat_type` reported as unused options | use `-bp_dm_vec_type`, `-bp_dm_mat_type` |
| link errors: `libcuda.so.1 ... not found`, undefined `cuLaunchKernel` etc. | `libceed.so` needs the driver's `libcuda.so.1`, which is outside of the sysroot of conda's linker; `CMakeLists.txt` adds `-Wl,--allow-shlib-undefined` on Linux |
| `PETSc is configured with GPU support, but your MPI is not GPU-aware` | `-use_gpu_aware_mpi 0` on the command line, in `PETSC_OPTIONS` or in `BLATTER_TEST_OPTIONS` (tests) |
| `cudaErrorUnsupportedPtxVersion` (222), e.g. in `MatSetValuesCOO()` | a CUDA toolkit newer than the driver: pin `cuda-version` (step 2) and set `CUDA_TARGETS` (step 3) |
| `-verify_only` with `/gpu/cuda/ref`: Jacobians differ by a relative 1.0 | libCEED's kernels failed to load without an error message: `CUDA_TARGETS` (step 3) |
| a run hangs in the setup of GAMG (`cusparseSpGEMM_compute()` in a stack trace) | uninitialized memory in PETSc 3.26.2's `MatPtAP()` for GPU matrices (PETSc issue #2018): `export MALLOC_PERTURB_=255` (with Open MPI: `mpiexec -x MALLOC_PERTURB_`); see `PORTING_NOTES.md`, section 4.1 |
| `cudaErrorMemoryAllocation` in a factorization | a direct (LU) coarse solver on a large grid does not fit into GPU memory: use `-bp_mg_coarse_pc_type gamg` |
| many more KSP iterations than on a CPU | see the workarounds above; `-bp_ksp_view` shows the block size (`bs=2`) of coarse-level matrices. The `iterations.*` tests check this. |

## Running

```bash
# ISMIP-HOM experiment C, L = 10 km, exactly as set up by PISM
./build/blatter -options_file tests/reference/ismip-hom-c-010.opts -assembly ceed \
    -bp_snes_monitor -bp_ksp_converged_reason

# compare libCEED and native residuals and Jacobians (no solve)
./build/blatter -options_file tests/reference/halfar-17.opts -verify_only

# save the solution and compare it to PISM's
./build/blatter -options_file tests/reference/xz-11.opts -assembly ceed \
    -bp_snes_rtol 1e-10 -bp_ksp_type preonly -bp_pc_type lu -o xz.bin
python scripts/compare.py xz.bin tests/reference/xz-11.npz
```

Options (see also `./build/blatter -help`):

| Option | Meaning |
|---|---|
| `-problem` | `ismip_hom_a` ... `ismip_hom_d`, `xy`, `xz`, `cfbc`, `halfar`, `vanderveen`, `marine` |
| `-Mx`, `-My`, `-Mz`, `-dx`, `-dy`, `-x_min`, `-y_min` | the grid (node counts, spacing in meters) |
| `-L` | ISMIP-HOM: domain size in meters |
| `-assembly` | `native` (default) or `ceed` |
| `-benchmark N` | time N residual and N Jacobian evaluations instead of solving (see `scripts/bench.sh`) |
| `-ceed` | libCEED resource, e.g. `/cpu/self/opt/blocked`, `/gpu/cuda/gen` |
| `-coo_sync_host` | (ceed) copy Jacobian values from the GPU to the host after assembly; default: on for sequential GPU matrices (works around a PETSc issue, see `PORTING_NOTES.md`) |
| `-coo_sync_host_once` | (ceed) do that after the first assembly only (enough for the workaround); default: on |
| `-fix_level_block_sizes` | set block sizes of coarse-level operators of the multigrid preconditioner; default: on (works around a PETSc issue with GPU matrices, see `PORTING_NOTES.md`) |
| `-jacobian_mf` | libCEED: apply the Jacobian matrix-free (the assembled matrix is used to build the preconditioner) |
| `-picard` | Picard linearization instead of Newton's method |
| `-time_steps N` | emulate N time steps: repeat the setup (libCEED objects, matrix, solver) and the solve, and report the time spent in each part (see `STEPS` in `scripts/solve-bench.sh`) |
| `-keep_matrix` | with `-time_steps`: keep the Jacobian matrix (and skip the computation of its sparsity pattern) if the lists of elements and faces and the set of prescribed nodes did not change |
| `-fixed_matrix` | create the Jacobian matrix once, with the sparsity pattern of the whole grid (ice-free elements included), and scatter the blocks libCEED computes into it: the matrix does not depend on the geometry |
| `-keep_solver` | with `-time_steps`: keep the solver (SNES, KSP, PC) from one step to the next, as PISM does (only while the matrix is kept: see `PORTING_NOTES.md`, section 6.3) |
| `-verify`, `-verify_only` | compare operators of the two paths at a random state |
| `-verify_coarse` | libCEED path with `-bp_pc_mg_galerkin none`: compare each Jacobian assembled on a coarse multigrid level to the native one |
| `-o file` | save the solution (PETSc binary, natural ordering, shape `(My, Mx, Mz, 2)`) |
| `-bp_...` | solver options with the same prefix as in PISM, e.g. `-bp_pc_type mg -bp_pc_mg_levels 2` |
| `-glen_n`, `-softness`, `-sliding_law`, `-sliding_q`, ... | physical parameters (PISM's defaults) |

Multigrid: as in PISM, coarse levels are coarsened in the vertical direction only, by
`-coarsening_factor`. The native path rediscretizes on coarse levels (PISM's default). The
libCEED path uses Galerkin coarse operators unless told otherwise (`-bp_pc_mg_galerkin
both`, set automatically); with `-bp_pc_mg_galerkin none` it assembles coarse operators on
the coarse grids, too (`ceed_level()` in `src/ceed/setup.cc`; `PORTING_NOTES.md`, section
6.4).

## MOLHO

`molho` solves the "mono-layer higher-order" stress balance in the form used by
[GLIDE](https://github.com/glide-ism/glide): the horizontal velocity is
`U + U_d * phi(zeta)` with a fixed vertical profile `phi` and two unknown 2D fields, the
depth-averaged velocity `U` and the "deformational" velocity `U_d` (the basal velocity is
`U - U_d`, the surface velocity is `U + U_d / (n + 1)`). The equation for `U` is the SSA
with a basal velocity of `U - U_d`; with `U_d = 0` it *is* the SSA (`-ssa`). Equations are
in the header of `src/ceed/qfunctions/molho-common.h`.

This is an implementation of GLIDE's equations, not a port of its code (GLIDE uses finite
differences on a staggered grid and CUDA kernels): Q1 elements with 2x2 Gaussian
quadrature as in PISM's SSAFEM, flow and sliding laws shared with the Blatter solver, a
2D `DMDA` with four unknowns per node.

```bash
# ISMIP-HOM experiment C, L = 10 km (the options file of the Blatter solver; -Mz is ignored)
./build/molho -options_file tests/reference/ismip-hom-c-010.opts -assembly ceed -molho_snes_monitor

# the same with the SSA
./build/molho -options_file tests/reference/ismip-hom-c-010.opts -ssa

# compare libCEED and native residuals and Jacobians (no solve)
./build/molho -options_file tests/molho/manufactured.opts -verify_only

# a dome with an ice margin on ice-free ground (65 x 65 nodes, 10 km), compared to the SIA
./build/molho -options_file tests/molho/dome.opts -assembly ceed

# MOLHO and the SSA versus Blatter: surface velocities, ISMIP-HOM A-D, L = 5 ... 160 km
python scripts/molho-vs-blatter.py build --np 4
```

| Option | Meaning |
|---|---|
| `-problem` | `ismip_hom_a` ... `ismip_hom_d`, `slab` (an inclined slab; exact solution), `manufactured` (a manufactured solution; periodic), `dome` (a dome on ice-free ground: an ice margin; not periodic; needs `-H_reg`), `marine` (grounded ice, a grounding line, an ice shelf, a calving front and open water; periodic; needs `-H_reg` and `-water_drag`) |
| `-H_reg` | thin-ice regularization, m (default: 0, none). With it the equations are used on the whole grid and the ice thickness can be zero: `1/H^2` becomes `1/(H^2 + H_reg^2)` and a "spring" holds the deformational velocity where ice is thinner than `H_reg`. This is how ice margins are handled (GLIDE's approach; GLIDE uses 10 to 25 m). It slows down thicker ice a little: with 25 m by 0.5% where the ice is 2 km thick |
| `-H_reg_strain_rate` | the strain rate (1/year) at which the viscosity of that spring is computed (default: `1e-3`, GLIDE's value; `0` uses the viscosity regularization `-viscosity_eps`, which is far too stiff with PISM's default) |
| `-sea_level` | sea level elevation, m: ice floats where it is thin enough and ice-free ground below it is open water (default: no ocean; `-problem marine` uses 0). The surface elevation and the basal yield stress at nodes are adjusted, see section 7.10 of the notes; the calving front needs no boundary condition |
| `-flotation_p` | the basal yield stress is multiplied by `xi^p`, `xi` being the effective pressure of a bed connected to the ocean over the weight of the ice (default: `1`; `0`: no reduction under grounded ice) |
| `-water_drag` | a linear drag added to the basal resistance everywhere, Pa a/m (default: `0`). Needed with open water; GLIDE's default corresponds to `0.09`, which slows down a fast ice shelf noticeably (section 7.10) |
| `-rock_clip` | "rock cannot push ice": where the base of the ice (or bare rock) at a node is above the ice surface at a neighbor, the part above does not count in the driving stress. The value is the width of the transition, m (default: `20`, GLIDE's value; negative: no clip). Changes nothing elsewhere (section 7.9 of the notes) |
| `-assembly`, `-ceed`, `-jacobian_mf`, `-picard`, `-verify`, `-verify_only` | as for `blatter` |
| `-ssa` | set the deformational velocity to zero: the SSA |
| `-mg_matrix_free` | libCEED, with `-molho_pc_type mg`: no assembled Jacobian except on the coarsest level. Jacobians are applied matrix-free, smoothers get their diagonal blocks from libCEED, operators of coarse levels are computed on coarse grids. On a GPU: 7.5 times less memory and 1.25 times faster than Galerkin coarse operators once set up; on CPUs: a quarter of the memory, twice the time (section 7.9 of the notes) |
| `-mg_probe_blocks` | smoothers of matrix-free levels: get diagonal blocks from 16 applications of the Jacobian to "coloured" vectors and invert and apply them with libCEED, all on the device (default: `true`; `false`: libCEED assembles the block diagonal and the host inverts it, which is faster on CPUs and needs twice the memory) |
| `-coarse_inputs` | how coarse grids get ice thickness, hardness and yield stress from the next finer grid: `average` (default) or `injection` |
| `-verify_levels n` | with `-verify`: check Jacobians and diagonal blocks on `n - 1` coarser grids, too |
| `-beta_max` | ISMIP-HOM: upper limit of basal resistance, Pa a/m (default: `1e8`; see below) |
| `-solves n` | solve `n` times, each time from a zero initial guess, and print the time of each solve; `-log_view` lists solves after the first as separate stages (timing without one-time costs such as sparsity patterns, multigrid levels and the compilation of GPU kernels) |
| `-max_error` | fail if the error relative to the exact solution (maximum norm) exceeds this |
| `-o file` | save the solution (PETSc binary, natural ordering, shape `(My, Mx, 4)`: `u`, `v`, `u_d`, `v_d`) |
| `-molho_...` | solver options. Default preconditioner: algebraic multigrid (GAMG) with point-block Jacobi smoothing (`-molho_mg_levels_pc_type pbjacobi_spmv`, implemented in `src/pbjacobi.cc`) |
| `-slab_slope`, `-slab_thickness`, `-slab_beta` | the slab: surface slope (degrees), thickness (m), basal resistance (Pa a/m) |
| `-dome_shape`, `-dome_radius`, `-dome_thickness`, `-dome_beta` | the dome: `bueler` (default: the SIA steady state, a cliff at the margin) or `parabola` (thickness goes to zero linearly); radius (m; default: 3/8 of the domain), thickness at the center (m), basal resistance (Pa a/m), which also covers the ice-free ground |
| `-dome_nunatak_height`, `-dome_nunatak_radius`, `-dome_nunatak_position`, `-dome_nunatak_ice`, `-dome_nunatak_flush` | a pillar of rock in the dome: the elevation of its top (m; default: 0, none), its radius (m; default: 1/8 of the dome's), the distance of its center from the dome's (a fraction of the dome's radius; default: 0.5), the thickness of ice on it (m; default: 0); with `-dome_nunatak_flush` the rock is at the surface of the dome instead (`tests/molho/nunatak.opts`) |
| `-marine_shape`, `-marine_thickness`, `-marine_grounding_line`, `-marine_front`, `-marine_bed`, `-marine_beta` | the marine ice sheet: `strip` (default; nothing depends on `y`) or `disc`; ice thickness (m); distances of the grounding line and of the calving front from the center (m); bed elevation at the center (m); basal resistance (Pa a/m) (`tests/molho/marine.opts`) |

Limits:

- Rock that stands above the ice (nunataks, valley walls) is handled by `-rock_clip`
  (section 7.9 of the notes), tested with one pillar of rock in the dome only.
- Ice margins only with `-H_reg` (section 7.8 of the notes): the equations are solved on
  the whole grid, ice-free ground and open water included, so the set of elements never
  changes and something has to resist sliding everywhere (a positive yield stress or
  `-water_drag`). Floating ice and calving fronts: `-sea_level`, section 7.10, tested
  with one idealized geometry; multigrid with operators computed on coarse grids needs
  more iterations on an ice shelf than Galerkin. No Dirichlet boundaries. At the edge of a domain that is not periodic membrane stresses are zero, so
  the ice should not reach it.
- A frozen bed is approximated: the basal velocity is the difference of two unknowns, so a
  basal resistance of `1e16` Pa a/m (ISMIP-HOM A and B as set up by PISM) puts round-off
  errors of the size of the driving stress into the residual. `-beta_max` limits it; the
  default allows about `1e-3` m/year of sliding in A and B.
- Geometric multigrid (`-molho_pc_type mg`) uses Galerkin coarse operators unless told
  otherwise. With `-molho_pc_mg_galerkin none` Jacobians are computed on coarse grids
  using inputs restricted from the finer grid (`src/molho/levels.cc`); `-mg_matrix_free`
  needs this and sets it.
- GPUs (section 7.6 of the notes): all tests pass (operator checks on 1, 2 and 4 ranks,
  solves on 1 and 2). PETSc's
  point-block Jacobi fails with GPU matrices on several ranks, which is why the default
  smoother is `pbjacobi_spmv`. One card (46 GB) is too small for 4 million unknowns.

See section 7 of [PORTING_NOTES.md](PORTING_NOTES.md) for verification results and for the
comparison to Blatter.

## Layout

```
src/
  main.cc                   options, SNES solve, -verify, error norms, output
  compare.cc                differences of vectors and matrices (used by -verify)
  pbjacobi.cc               the PC "pbjacobi_spmv": point-block Jacobi that works with GPU matrices on several ranks
  block_sizes.cc            Blatter: restores block sizes of coarse multigrid operators (-fix_level_block_sizes)
  blatter.hh                Config, Problem, declarations of everything below
  grid.cc                   DMDA setup, node types, vertical multigrid hierarchy
  problems.cc               ISMIP-HOM and the five verification tests
  manufactured_solutions.*  copied from PISM (generated by SymPy)
  native/                   PISM's element loops (element.cc is lifted from src/util/fem)
  ceed/
    setup.cc                element lists -> restrictions; bases; operators; the residual
    mat.cc                  the Jacobian: matrix-free and assembled (COO)
    qfunctions.c            compiles QFunctions (C99) and exposes them to the C++ driver
    qfunctions/common.h     viscosity and sliding laws: used by *both* paths
    qfunctions/setup.h      quadrature data: weights, inverse Jacobians, normals
    qfunctions/blatter.h    residual and Jacobian: volume and basal sliding
    qfunctions/loads.h      driving stress, ocean pressure, manufactured loads
    qfunctions/molho-common.h   MOLHO: equations, fluxes and their linearization (both paths)
    qfunctions/molho.h      MOLHO: QFunctions
  molho/
    main.cc                 options, SNES solve, -verify, error norms, output
    molho.hh                MolhoProblem, MolhoApp, declarations of everything below
    grid.cc                 2D DMDA (4 unknowns per node), nodal inputs
    levels.cc               coarse grids of geometric multigrid: inputs, matrices
    problems.cc             ISMIP-HOM (using problems.cc above), slab, manufactured solution
    native.cc               element loops (Q1 quadrilaterals, written like PISM's SSAFEM)
    ceed.cc                 libCEED: restriction, operators, residual, Jacobian (matrix-free, COO),
                            point-block Jacobi without a matrix
    qfunctions.c            compiles MOLHO QFunctions
scripts/
  make_reference.py         runs PISM (Python bindings) to create tests/reference/*
  compare.py                compares a saved solution to a reference
  gpu-build.sh              PETSc + libCEED + mini-app on a CUDA machine
  bench.sh                  time residual and Jacobian evaluations (native, libCEED on CPU and GPU)
  solve-bench.sh            complete solves with two solver setups and GPU-capable smoothers: iterations and timings
  cpu-gpu-compare.sh        time steps with PISM's assembly and libCEED on CPU cores and with libCEED on a GPU: a table
  molho-vs-blatter.py       MOLHO and the SSA versus Blatter: ISMIP-HOM A-D, a table
tests/
  CMakeLists.txt            the test matrix
  run_test.py               test driver
  reference/                PISM's solutions (.npz) and matching mini-app options (.opts)
  molho/                    MOLHO: tests (names start with "molho."), test driver, cases
```

## Reference data

`tests/reference/*.npz` were computed by PISM itself (see `scripts/make_reference.py`)
using tight solver tolerances. Each `.npz` file has a matching `.opts` file containing
options that make the mini-app solve the same discrete problem. To regenerate:

```bash
PYTHONPATH=<pism-build>/site-packages PETSC_OPTIONS="-config <pism-build>/pism_config.nc" \
    python scripts/make_reference.py <pism-source> tests/reference
```
