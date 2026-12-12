# Standalone build of the Blatter mini-app. It needs MPI, PETSc and libCEED only (no PISM).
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

add_executable(blatter
  src/main.cc
  src/grid.cc
  src/problems.cc
  src/manufactured_solutions.cc
  src/native/element.cc
  src/native/residual.cc
  src/native/jacobian.cc
  src/ceed/setup.cc
  src/ceed/mat.cc
  src/ceed/qfunctions.c
)

target_include_directories(blatter PRIVATE src src/ceed)
target_link_libraries(blatter PRIVATE PkgConfig::PETSC PkgConfig::CEED MPI::MPI_CXX MPI::MPI_C)

# libCEED's CUDA backends need the NVIDIA driver's libcuda.so.1. Linkers of toolchains with
# their own sysroot (conda compilers, for example) cannot find it and then refuse to link
# because of unresolved symbols *in libceed.so*. It is found at run time.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(blatter PRIVATE LINKER:--allow-shlib-undefined)
endif()

enable_testing()
add_subdirectory(tests)
