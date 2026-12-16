# Standalone build of the Blatter mini-app (executables: blatter and molho). It needs MPI,
# PETSc and libCEED only (no PISM).
#
#   cmake -S . -B build && cmake --build build && ctest --test-dir build
#
# PETSc and libCEED are found using pkg-config: add the directories containing PETSc.pc
# and ceed.pc to PKG_CONFIG_PATH if necessary. (A libCEED installed with pip puts ceed.pc
# in <site-packages>/libceed/lib/pkgconfig; see README.md.)
cmake_minimum_required(VERSION 3.20)

project(blatter-ceed LANGUAGES C CXX)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# QFunctions are C99: this is what libCEED's GPU backends compile just-in-time.
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

find_package(MPI REQUIRED COMPONENTS C CXX)
find_package(PkgConfig REQUIRED)
pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc>=3.21)
pkg_check_modules(CEED REQUIRED IMPORTED_TARGET ceed>=0.12)

# Find libraries at run time without setting (DY)LD_LIBRARY_PATH.
set(CMAKE_BUILD_RPATH ${PETSC_LIBRARY_DIRS} ${CEED_LIBRARY_DIRS})
set(CMAKE_INSTALL_RPATH ${PETSC_LIBRARY_DIRS} ${CEED_LIBRARY_DIRS})

# Everything except for the two drivers: the Blatter solver (native and libCEED assembly),
# problem definitions, and the parts shared with the MOLHO solver.
add_library(blatter_core STATIC
  src/grid.cc
  src/problems.cc
  src/manufactured_solutions.cc
  src/compare.cc
  src/pbjacobi.cc
  src/block_sizes.cc
  src/native/element.cc
  src/native/residual.cc
  src/native/jacobian.cc
  src/ceed/setup.cc
  src/ceed/mat.cc
  src/ceed/qfunctions.c
)
target_include_directories(blatter_core PUBLIC src src/ceed)
target_link_libraries(blatter_core PUBLIC PkgConfig::PETSC PkgConfig::CEED MPI::MPI_CXX MPI::MPI_C)

# The Blatter-Pattyn solver.
add_executable(blatter src/main.cc)

# The MOLHO solver: a 2D problem with four unknowns per node (see src/molho/).
add_executable(molho
  src/molho/main.cc
  src/molho/grid.cc
  src/molho/levels.cc
  src/molho/problems.cc
  src/molho/native.cc
  src/molho/ceed.cc
  src/molho/qfunctions.c
)

foreach(target blatter molho)
  target_link_libraries(${target} PRIVATE blatter_core)

  # libCEED's CUDA backends need the NVIDIA driver's libcuda.so.1. Linkers of toolchains with
  # their own sysroot (conda compilers, for example) cannot find it and then refuse to link
  # because of unresolved symbols *in libceed.so*. It is found at run time.
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(${target} PRIVATE LINKER:--allow-shlib-undefined)
  endif()
endforeach()

enable_testing()
add_subdirectory(tests)
