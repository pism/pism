#!/bin/bash
# Build PETSc (with CUDA), libCEED (with CUDA) and the Blatter mini-app on a Linux machine
# with an NVIDIA GPU, then run the test suite on the GPU.
#
# NOT TESTED YET: written on a machine without a GPU. Expect to adjust paths and
# configure options (MPI in particular) for the target machine.
#
# Usage:
#
#   CUDA_DIR=/usr/local/cuda PREFIX=$HOME/local/blatter-gpu ./gpu-build.sh
#
# Requirements: C/C++ compilers, MPI (mpicc, mpicxx; ideally GPU-aware), CUDA toolkit
# (nvcc, libcudart, cuSPARSE), CMake >= 3.20, git, Python 3 with NumPy (tests).
#
# To reuse existing installations set PETSC_DIR (and PETSC_ARCH, if any) and/or CEED_DIR:
# the corresponding step is skipped.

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
  make -C "$BUILD/libceed" -j "$N" CUDA_DIR="$CUDA_DIR" OPT="-O3 -march=native"
  make -C "$BUILD/libceed" install prefix="$PREFIX/ceed" CUDA_DIR="$CUDA_DIR"
  CEED_DIR=$PREFIX/ceed
fi

export PKG_CONFIG_PATH=$PETSC_DIR/${PETSC_ARCH:-}/lib/pkgconfig:$CEED_DIR/lib/pkgconfig:${PKG_CONFIG_PATH:-}

# the mini-app; tests use the GPU
cmake -S "$miniapp" -B "$BUILD/blatter" \
  -DCMAKE_BUILD_TYPE=Release \
  -DBLATTER_CEED_BACKENDS="/gpu/cuda/gen;/gpu/cuda/ref" \
  -DBLATTER_TEST_OPTIONS="-dm_vec_type;cuda;-dm_mat_type;aijcusparse"
cmake --build "$BUILD/blatter" -j "$N"

# backends available in this build of libCEED
"$BUILD/blatter/blatter" -options_file "$miniapp/tests/reference/ismip-hom-c-010.opts" \
  -verify_only -ceed /gpu/cuda/gen -dm_vec_type cuda -dm_mat_type aijcusparse

ctest --test-dir "$BUILD/blatter" -j 4 --output-on-failure

cat <<EOF

To see what runs on the GPU and how long assembly takes:

  $BUILD/blatter/blatter -options_file $miniapp/tests/reference/ismip-hom-c-010.opts \\
    -Mx 200 -My 200 -dx 50 -dy 50 -Mz 17 -coarsening_factor 2 \\
    -assembly ceed -ceed /gpu/cuda/gen -dm_vec_type cuda -dm_mat_type aijcusparse \\
    -bp_pc_type mg -bp_pc_mg_levels 3 -bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type jacobi \\
    -log_view -log_view_gpu_time
EOF
