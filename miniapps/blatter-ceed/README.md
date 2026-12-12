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

It runs the ISMIP-HOM experiments A, B, C, D and all five Blatter verification tests from
PISM (`test/blatter_verification.py`): XY, XZ, XZ-CFBC, XZ-Halfar, XZ-van der Veen.

See [PORTING_NOTES.md](PORTING_NOTES.md) for what was learned and what a port of the solver
*inside* PISM would need.

## Building

```bash
cmake -S . -B build
cmake --build build -j
ctest --test-dir build -j 6            # all 321 tests: about 6 minutes
ctest --test-dir build -j 6 -LE long   # skip solves of 3D problems: about 4 minutes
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

Tested with an RTX 3090, PETSc 3.26.2 from conda-forge (a `cuda13_real` build) and
libCEED 1.1.2 built from source: all tests pass with `/gpu/cuda/gen` and `/gpu/cuda/ref`.
Things to get right (see section 4.1 of `PORTING_NOTES.md`):

- the CUDA toolkit must not be newer than what the driver supports (`nvidia-smi` prints
  the version): pin `cuda-version` in a conda environment accordingly;
- build libCEED for the GPU's architecture (`CUDA_TARGETS=sm_86` for an RTX 3090);
- set `-use_gpu_aware_mpi 0` if MPI is not GPU-aware.

`scripts/gpu-build.sh` builds libCEED (and PETSc, unless one with CUDA is found), then
this mini-app, then runs the test suite on the GPU:

```bash
cmake -S . -B build-gpu \
  -DBLATTER_CEED_BACKENDS="/gpu/cuda/gen;/gpu/cuda/ref" \
  -DBLATTER_TEST_OPTIONS="-bp_dm_vec_type;cuda;-bp_dm_mat_type;aijcusparse;-use_gpu_aware_mpi;0"
```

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
| `-problem` | `ismip_hom_a` ... `ismip_hom_d`, `xy`, `xz`, `cfbc`, `halfar`, `vanderveen` |
| `-Mx`, `-My`, `-Mz`, `-dx`, `-dy`, `-x_min`, `-y_min` | the grid (node counts, spacing in meters) |
| `-L` | ISMIP-HOM: domain size in meters |
| `-assembly` | `native` (default) or `ceed` |
| `-benchmark N` | time N residual and N Jacobian evaluations instead of solving (see `scripts/bench.sh`) |
| `-ceed` | libCEED resource, e.g. `/cpu/self/opt/blocked`, `/gpu/cuda/gen` |
| `-coo_sync_host` | (ceed) copy Jacobian values from the GPU to the host after each assembly; default: on for sequential GPU matrices (works around a PETSc issue, see `PORTING_NOTES.md`) |
| `-jacobian_mf` | libCEED: apply the Jacobian matrix-free (the assembled matrix is used to build the preconditioner) |
| `-picard` | Picard linearization instead of Newton's method |
| `-verify`, `-verify_only` | compare operators of the two paths at a random state |
| `-o file` | save the solution (PETSc binary, natural ordering, shape `(My, Mx, Mz, 2)`) |
| `-bp_...` | solver options with the same prefix as in PISM, e.g. `-bp_pc_type mg -bp_pc_mg_levels 2` |
| `-glen_n`, `-softness`, `-sliding_law`, `-sliding_q`, ... | physical parameters (PISM's defaults) |

Multigrid: as in PISM, coarse levels are coarsened in the vertical direction only, by
`-coarsening_factor`. The native path rediscretizes on coarse levels (PISM's default); the
libCEED path uses Galerkin coarse operators (`-bp_pc_mg_galerkin both`, set automatically).

## Layout

```
src/
  main.cc                   options, SNES solve, -verify, error norms, output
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
scripts/
  make_reference.py         runs PISM (Python bindings) to create tests/reference/*
  compare.py                compares a saved solution to a reference
  gpu-build.sh              PETSc + libCEED + mini-app on a CUDA machine
  bench.sh                  time residual and Jacobian evaluations (native, libCEED on CPU and GPU)
tests/
  CMakeLists.txt            the test matrix
  run_test.py               test driver
  reference/                PISM's solutions (.npz) and matching mini-app options (.opts)
```

## Reference data

`tests/reference/*.npz` were computed by PISM itself (see `scripts/make_reference.py`)
using tight solver tolerances. Each `.npz` file has a matching `.opts` file containing
options that make the mini-app solve the same discrete problem. To regenerate:

```bash
PYTHONPATH=<pism-build>/site-packages PETSC_OPTIONS="-config <pism-build>/pism_config.nc" \
    python scripts/make_reference.py <pism-source> tests/reference
```
