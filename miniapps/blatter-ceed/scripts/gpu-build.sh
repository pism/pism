#!/bin/bash
# Build PETSc (with CUDA), libCEED (with CUDA) and the Blatter mini-app on a Linux machine
# with an NVIDIA GPU, then run the test suite on the GPU.
#
# Status: the libCEED and mini-app parts were used on a GPU machine (with PETSc from
# conda-forge); all tests pass there. The PETSc-from-source part was not run to the end:
# expect to adjust configure options (MPI in particular).
#
# The CUDA toolkit must not be newer than what the driver supports ("CUDA Version" printed
# by nvidia-smi): otherwise expect cudaErrorUnsupportedPtxVersion (222) at run time.
#
# The easiest way to get a PETSc with CUDA is conda-forge, which has CUDA builds:
#
#   mamba create -n blatter-gpu -c conda-forge "petsc=*=cuda13_real*" "cuda-version=13.0" \
#       c-compiler cxx-compiler cmake make pkg-config python numpy
#   mamba activate blatter-gpu     # sets PETSC_DIR, which this script then uses
#
# Usage:
#
#   CUDA_DIR=/usr/local/cuda PREFIX=$HOME/local/blatter-gpu ./gpu-build.sh
#
# Requirements: C/C++ compilers, MPI (mpicc, mpicxx; ideally GPU-aware), CUDA toolkit
# (nvcc, libcudart, cuSPARSE), CMake >= 3.20, git, Python 3 with NumPy (tests).
#
# To reuse existing installations set PETSC_DIR (and PETSC_ARCH, if any) and/or CEED_DIR:
# the corresponding step is skipped. PETSc and libCEED installed by an earlier run of this
# script are reused, too.
#
# Note: activating a conda environment containing PETSc sets PETSC_DIR. This script stops
# if that PETSc was built without CUDA. Use "env -u PETSC_DIR -u PETSC_ARCH ./gpu-build.sh"
# to ignore it and build PETSc from source.

set -e
set -u
set -o pipefail

CUDA_DIR=${CUDA_DIR:-/usr/local/cuda}
PREFIX=${PREFIX:-$HOME/local/blatter-gpu}
BUILD=${BUILD:-$PREFIX/build}
N=${N:-8}

PETSC_VERSION=${PETSC_VERSION:-v3.26.2}
CEED_VERSION=${CEED_VERSION:-v1.1.2}

miniapp=$(cd "$(dirname "$0")/.." && pwd)

mkdir -p "$BUILD"

# reuse the results of an earlier run
if [ -z "${PETSC_DIR:-}" ] && [ -f "$PREFIX/petsc/lib/pkgconfig/PETSc.pc" ]; then
  PETSC_DIR=$PREFIX/petsc
  PETSC_ARCH=""
fi
if [ -z "${CEED_DIR:-}" ] && [ -f "$PREFIX/ceed/lib/pkgconfig/ceed.pc" ]; then
  CEED_DIR=$PREFIX/ceed
fi

# an existing PETSc has to support CUDA
if [ -n "${PETSC_DIR:-}" ]; then
  if ! grep -q "define PETSC_HAVE_CUDA" "$PETSC_DIR/${PETSC_ARCH:-}/include/petscconf.h"; then
    echo "ERROR: PETSc in PETSC_DIR=$PETSC_DIR was built without CUDA." >&2
    echo "Install one that was (see the top of this script) or unset PETSC_DIR to build it." >&2
    exit 1
  fi
fi

# PETSc with CUDA: Vec type "cuda", Mat type "aijcusparse"
if [ -z "${PETSC_DIR:-}" ]; then
  if [ ! -d "$BUILD/petsc" ]; then
    git clone --depth 1 -b "$PETSC_VERSION" https://gitlab.com/petsc/petsc.git "$BUILD/petsc"
  fi
  pushd "$BUILD/petsc"
  ./configure \
    --prefix="$PREFIX/petsc" \
    --with-cc=mpicc --with-cxx=mpicxx --with-fc=0 \
    --with-debugging=0 \
    --COPTFLAGS="-O3 -march=native" --CXXOPTFLAGS="-O3 -march=native" \
    --with-cuda=1 --with-cuda-dir="$CUDA_DIR" \
    --download-f2cblaslapack=1
  make -j "$N" all
  make install
  popd
  PETSC_DIR=$PREFIX/petsc
  PETSC_ARCH=""
fi

# libCEED with CUDA backends (/gpu/cuda/ref, /gpu/cuda/shared, /gpu/cuda/gen)
if [ -z "${CEED_DIR:-}" ]; then
  if [ ! -d "$BUILD/libceed" ]; then
    git clone --depth 1 -b "$CEED_VERSION" https://github.com/CEED/libCEED.git "$BUILD/libceed"
  fi
  # Compile libCEED's own CUDA kernels for this machine's GPU (e.g. 8.6 -> sm_86). By
  # default nvcc targets an older architecture, so the kernels are recompiled by the driver
  # at run time, which fails with cudaErrorUnsupportedPtxVersion (222) if the CUDA toolkit
  # is newer than the driver. libCEED does not check these kernel launches, so the error
  # shows up later, e.g. in PETSc's MatSetValuesCOO().
  if [ -z "${CUDA_TARGETS:-}" ]; then
    capability=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | sort -u | head -1)
    CUDA_TARGETS=sm_${capability/./}
  fi
  make -C "$BUILD/libceed" -j "$N" CUDA_DIR="$CUDA_DIR" CUDA_TARGETS="$CUDA_TARGETS" OPT="-O3 -march=native"
  make -C "$BUILD/libceed" install prefix="$PREFIX/ceed" CUDA_DIR="$CUDA_DIR" CUDA_TARGETS="$CUDA_TARGETS"
  CEED_DIR=$PREFIX/ceed
fi

export PKG_CONFIG_PATH=$PETSC_DIR/${PETSC_ARCH:-}/lib/pkgconfig:$CEED_DIR/lib/pkgconfig:${PKG_CONFIG_PATH:-}

# the mini-app; tests use the GPU
cmake -S "$miniapp" -B "$BUILD/blatter" \
  -DCMAKE_BUILD_TYPE=Release \
  -DBLATTER_CEED_BACKENDS="/gpu/cuda/gen;/gpu/cuda/ref" \
  -DBLATTER_TEST_OPTIONS="-bp_dm_vec_type;cuda;-bp_dm_mat_type;aijcusparse;-use_gpu_aware_mpi;0"
cmake --build "$BUILD/blatter" -j "$N"

# backends available in this build of libCEED
"$BUILD/blatter/blatter" -options_file "$miniapp/tests/reference/ismip-hom-c-010.opts" \
  -verify_only -ceed /gpu/cuda/gen -bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse -use_gpu_aware_mpi 0

ctest --test-dir "$BUILD/blatter" -j 4 --output-on-failure

cat <<EOF

To see what runs on the GPU and how long assembly takes:

  $BUILD/blatter/blatter -options_file $miniapp/tests/reference/ismip-hom-c-010.opts \\
    -Mx 200 -My 200 -dx 50 -dy 50 -Mz 17 -coarsening_factor 2 \\
    -assembly ceed -ceed /gpu/cuda/gen -bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse -use_gpu_aware_mpi 0 \\
    -bp_pc_type mg -bp_pc_mg_levels 3 -bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type jacobi \\
    -log_view -log_view_gpu_time
EOF
