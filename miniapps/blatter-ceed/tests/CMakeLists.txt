# Tests of the Blatter mini-app.
#
#   ctest --test-dir build -j 6            # everything (about 2 minutes on a 12-core laptop)
#   ctest --test-dir build -j 6 -LE long   # skip solves of 3D problems
#
# Test names:
#
#   verify.*     libCEED versus native at the operator level: residuals, Jacobians (Newton
#                and Picard, assembled and matrix-free), Jacobians versus finite differences
#   solve.*      solutions versus PISM (reference/*.npz, see scripts/make_reference.py)
#   pair.*       libCEED versus native: solutions and iteration counts, same solver options
#   rate.*       convergence rates of verification tests
#   iterations.* iteration counts of a solver setup that can run on a GPU
#
# "marine" in a test name: the case that needs the 100-point quadrature at grounding lines
# and calving fronts.
#
# To run on a GPU configure with (for example)
#
#   -DBLATTER_CEED_BACKENDS="/gpu/cuda/gen;/gpu/cuda/ref"
#   -DBLATTER_TEST_OPTIONS="-bp_dm_vec_type;cuda;-bp_dm_mat_type;aijcusparse;-use_gpu_aware_mpi;0"

find_package(Python3 REQUIRED COMPONENTS Interpreter)

set(BLATTER_CEED_BACKENDS
  "/cpu/self/opt/blocked;/cpu/self/opt/serial;/cpu/self/ref/blocked;/cpu/self/ref/serial"
  CACHE STRING "libCEED backends to test (the first one is used by most tests)")
set(BLATTER_TEST_OPTIONS "" CACHE STRING "extra options for all tests (a list)")

list(GET BLATTER_CEED_BACKENDS 0 default_backend)
set(other_backends ${BLATTER_CEED_BACKENDS})
list(REMOVE_AT other_backends 0)

set(reference ${CMAKE_CURRENT_SOURCE_DIR}/reference)

set(run_test ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_test.py
  --exe $<TARGET_FILE:blatter>
  --reference ${reference}
  --mpiexec ${MPIEXEC_EXECUTABLE}
  --np-flag=${MPIEXEC_NUMPROC_FLAG})

set(cases
  ismip-hom-a-010 ismip-hom-a-080 ismip-hom-b-010 ismip-hom-b-080
  ismip-hom-c-010 ismip-hom-c-080 ismip-hom-d-010 ismip-hom-d-080
  xy-11 xy-21 xz-11 xz-21 cfbc-11 cfbc-21 halfar-17 halfar-33 vanderveen-41 vanderveen-81
  marine-41)

# marine-41 is a synthetic marine ice sheet solved by PISM's Blatter solver as it is used
# in real-geometry runs. It is the only case with elements containing the grounding line
# and with partially submerged faces at a calving front, where PISM (and both assembly
# paths here) use the 100-point quadrature.

# one case of each kind (used to keep the number of tests under control)
set(short_list ismip-hom-b-010 ismip-hom-c-010 xy-11 xz-11 cfbc-11 halfar-17 vanderveen-41 marine-41)

# the same, but replacing the 3D ISMIP-HOM C with its flow-line version (D), which is much
# cheaper to solve using a direct solver
set(short_list_lu ismip-hom-b-010 ismip-hom-d-010 xy-11 xz-11 cfbc-11 halfar-17 vanderveen-41 marine-41)

# Solvers.
#
# A direct solver: needs a parallel LU factorization (MUMPS or similar) in parallel runs,
# so it is used in serial runs only.
set(lu -bp_ksp_type preonly -bp_pc_type lu)
# "Exact" in parallel without a parallel direct solver.
set(redundant -bp_ksp_type preonly -bp_pc_type redundant)
# PISM's multigrid preconditioner (semi-coarsening in the vertical direction) with Galerkin
# coarse grid operators.
set(mg
  -bp_ksp_rtol 1e-10
  -bp_pc_type mg -bp_pc_mg_galerkin both
  -bp_mg_levels_ksp_type richardson -bp_mg_levels_pc_type sor
  -bp_mg_coarse_ksp_type preonly -bp_mg_coarse_pc_type redundant)
# added to `mg`: coarse grid operators assembled on coarse grids. -verify_coarse (libCEED
# path) compares each of them to the one assembled by the native code.
set(coarse -bp_pc_mg_galerkin none -verify_coarse)

# Multigrid levels: Mz has to be equal to A * C^(N - 1) + 1 where C is the coarsening
# factor and N is the number of levels. Sets `result` to an empty list if a case does not
# use multigrid.
function(mg_options case result)
  if(case MATCHES "^ismip-hom")
    set(${result} ${mg} -bp_pc_mg_levels 2 PARENT_SCOPE) # Mz = 5, C = 4
  elseif(case MATCHES "^halfar")
    set(${result} ${mg} -bp_pc_mg_levels 3 PARENT_SCOPE) # Mz = 17 or 33, C = 2
  elseif(case MATCHES "^xz")
    set(${result} ${mg} -coarsening_factor 2 -bp_pc_mg_levels 2 PARENT_SCOPE) # Mz = 11 or 21
  elseif(case MATCHES "^marine")
    set(${result} ${mg} -bp_pc_mg_levels 2 PARENT_SCOPE) # Mz = 5, C = 2
  else()
    # XY, van der Veen: Mz = 2. CFBC: PISM's test does not use multigrid; the problem is
    # linear and its errors are tiny (1e-12 m/s), so it needs a linear solve that is
    # accurate to round-off.
    set(${result} "" PARENT_SCOPE)
  endif()
endfunction()

function(blatter_test name np)
  # "verify:xz-11:/cpu/self/ref/serial:np2" -> "verify.xz-11.cpu-self-ref-serial.np2"
  string(REPLACE ":/" ":" name ${name})
  string(REPLACE "/" "-" name ${name})
  string(REPLACE ":" "." name ${name})
  add_test(NAME ${name} COMMAND ${ARGN} ${BLATTER_TEST_OPTIONS})
  # one thread per MPI process (threaded BLAS in direct solvers would oversubscribe cores)
  set_tests_properties(${name} PROPERTIES PROCESSORS ${np} TIMEOUT 900
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
endfunction()

# verify: compare operators
function(verify name np case)
  blatter_test(verify:${name} ${np}
    ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
    $<TARGET_FILE:blatter> -options_file ${reference}/${case}.opts -verify_only ${ARGN})
endfunction()

# solve, pair, rate: see run_test.py
function(run command name np)
  blatter_test(${command}:${name} ${np} ${run_test} --np ${np} ${command} ${ARGN})
  # Solves of 3D ISMIP-HOM experiments (A, C) take most of the time: "ctest -LE long"
  # skips them.
  if(name MATCHES "^ismip-hom-[ac]")
    string(REPLACE ":/" ":" test_name ${command}:${name})
    string(REPLACE "/" "-" test_name ${test_name})
    string(REPLACE ":" "." test_name ${test_name})
    set_tests_properties(${test_name} PROPERTIES LABELS long)
  endif()
endfunction()

### Operators

foreach(case ${cases})
  foreach(np 1 2 4)
    verify(${case}:np${np} ${np} ${case} -ceed ${default_backend})
  endforeach()
endforeach()

foreach(backend ${other_backends})
  foreach(case ${short_list})
    foreach(np 1 2)
      verify(${case}:${backend}:np${np} ${np} ${case} -ceed ${backend})
    endforeach()
  endforeach()
endforeach()

# Sliding laws. Standard test cases use "linear" sliding only (ISMIP-HOM: the
# pseudo-plastic law with q = 1). Here tauc is not physical, but that does not matter
# when comparing two implementations of the same formulas.
foreach(law plastic pseudo_plastic regularized_coulomb)
  foreach(case ismip-hom-c-010 xz-11 vanderveen-41 marine-41)
    foreach(backend ${BLATTER_CEED_BACKENDS})
      verify(${law}:${case}:${backend} 2 ${case} -ceed ${backend}
        -sliding_law ${law} -sliding_q 0.25 -sliding_u_threshold 3.17e-6)
    endforeach()
  endforeach()
endforeach()

# -fixed_matrix: a Jacobian matrix with the sparsity pattern of the whole grid, filled by
# scattering blocks computed by libCEED
foreach(case ${short_list})
  foreach(backend ${BLATTER_CEED_BACKENDS})
    verify(fixed-matrix:${case}:${backend} 2 ${case} -ceed ${backend} -fixed_matrix)
  endforeach()
endforeach()

### Solutions versus PISM

foreach(case ${cases})
  mg_options(${case} solver)

  # serial: a direct solver, except for 3D ISMIP-HOM experiments (A and C, 17000 unknowns),
  # where PETSc's LU takes about a minute per solve
  set(serial_solver ${lu})
  set(serial_solver_name lu)
  if(case MATCHES "^ismip-hom-[ac]")
    set(serial_solver ${solver})
    set(serial_solver_name mg)
  endif()
  foreach(assembly native ceed)
    run(solve ${case}:${assembly}:${serial_solver_name} 1 ${case} --
      -assembly ${assembly} -ceed ${default_backend} ${serial_solver})
  endforeach()

  # parallel: multigrid if possible
  if(NOT solver)
    set(solver ${redundant})
    set(solver_name redundant)
  else()
    set(solver_name mg)
  endif()

  foreach(np 2 4)
    foreach(assembly native ceed)
      run(solve ${case}:${assembly}:${solver_name}:np${np} ${np} ${case} --
        -assembly ${assembly} -ceed ${default_backend} ${solver})
    endforeach()
  endforeach()
endforeach()

foreach(case ${short_list_lu})
  # other backends
  foreach(backend ${other_backends})
    run(solve ${case}:ceed:${backend} 1 ${case} -- -assembly ceed -ceed ${backend} ${lu})
  endforeach()

  # matrix-free Jacobian, assembled Jacobian used to build the preconditioner
  run(solve ${case}:ceed:matrix-free 2 ${case} --
    -assembly ceed -ceed ${default_backend} -jacobian_mf
    -bp_ksp_type gmres -bp_ksp_rtol 1e-10 -bp_pc_type redundant)
endforeach()

# Time steps (the setup and the solve are repeated; the last solution is compared to PISM's)
# with a matrix and a solver that are kept from one step to the next
foreach(case ${short_list_lu})
  run(solve ${case}:ceed:fixed-matrix 2 ${case} --
    -assembly ceed -ceed ${default_backend} -time_steps 2 -fixed_matrix -keep_solver ${redundant})
  run(solve ${case}:ceed:keep-matrix 2 ${case} --
    -assembly ceed -ceed ${default_backend} -time_steps 2 -keep_matrix -keep_solver ${redundant})
endforeach()
# the same with multigrid: the preconditioner of the second step re-uses Galerkin products
foreach(case ismip-hom-d-010 marine-41)
  mg_options(${case} solver)
  foreach(matrix fixed keep)
    run(solve ${case}:ceed:${matrix}-matrix:mg 2 ${case} --
      -assembly ceed -ceed ${default_backend} -time_steps 2 -${matrix}_matrix -keep_solver ${solver})
    # coarse-level matrices belong to the preconditioner and are kept with it
    run(solve ${case}:ceed:${matrix}-matrix:mg-coarse 2 ${case} --
      -assembly ceed -ceed ${default_backend} -time_steps 2 -${matrix}_matrix -keep_solver ${solver} ${coarse})
  endforeach()
  # a new solver (and new coarse-level matrices) in each step
  run(solve ${case}:ceed:mg-coarse 2 ${case} --
    -assembly ceed -ceed ${default_backend} -time_steps 2 ${solver} ${coarse})
endforeach()

# Picard iteration: linear convergence, so it needs many iterations. Uses full steps: with
# the default (backtracking) line search it stagnates right away when started from zero
# velocity (with either assembly path).
foreach(assembly native ceed)
  run(solve ismip-hom-b-080:${assembly}:picard 1 ismip-hom-b-080 --tolerance 1e-5 --
    -assembly ${assembly} -ceed ${default_backend} -picard ${lu}
    -bp_snes_rtol 1e-8 -bp_snes_max_it 500 -bp_snes_linesearch_type basic)
endforeach()

### libCEED versus native

foreach(case ${cases})
  if(NOT case MATCHES "^ismip-hom-[ac]")
    run(pair ${case}:lu 1 ${case} --tolerance 1e-9 -- -ceed ${default_backend} ${lu})
  endif()

  mg_options(${case} solver)
  if(solver)
    foreach(np 1 2)
      # KSP iteration counts can differ: matrices are equal only up to round-off, and a
      # residual norm close to the tolerance can end up on either side of it
      run(pair ${case}:mg:np${np} ${np} ${case} --tolerance 1e-9 --ksp-slack 2 --
        -ceed ${default_backend} ${solver})
      # coarse grid operators assembled on coarse grids (what PISM does), each compared
      # to the native one
      run(pair ${case}:mg-coarse:np${np} ${np} ${case} --tolerance 1e-9 --ksp-slack 2 --
        -ceed ${default_backend} ${solver} ${coarse})
    endforeach()
  endif()
endforeach()

# Sliding laws: a solve this time. The threshold velocity is chosen to get basal
# resistance comparable to that of the ISMIP-HOM experiment D (again: not physical).
run(pair plastic 1 ismip-hom-d-010 --tolerance 1e-9 -- -ceed ${default_backend} ${lu}
  -sliding_law plastic)
run(pair pseudo_plastic 1 ismip-hom-d-010 --tolerance 1e-9 -- -ceed ${default_backend} ${lu}
  -sliding_law pseudo_plastic -sliding_q 0.25 -sliding_u_threshold 1e18)
run(pair regularized_coulomb 1 ismip-hom-d-010 --tolerance 1e-9 -- -ceed ${default_backend} ${lu}
  -sliding_law regularized_coulomb -sliding_q 0.25 -sliding_u_threshold 1e18)

### Iteration counts

# The solver setup of real-geometry runs of PISM (FGMRES, 3 levels of multigrid, GMRES +
# GAMG on the coarsest level, loose tolerances) with Chebyshev/Jacobi instead of SOR
# smoothing, so that all of it can run on a GPU (see scripts/solve-bench.sh).
#
# All the tests above pass with a preconditioner that is weaker than it should be, as
# long as it is weak for both assembly paths. This happened on a GPU: see `petsc-1` in
# section 9 of PORTING_NOTES.md. On CPUs this solve takes 18 KSP iterations (1 and 2
# ranks, both assembly paths) and 53 or more if coarse-level operators lose their block
# size.
set(gamg
  -bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-3 -bp_snes_ksp_ew 1 -bp_snes_ksp_ew_version 3
  -bp_ksp_type fgmres -bp_pc_type mg -bp_pc_mg_galerkin both
  -bp_pc_mg_levels 3 -coarsening_factor 2 # Mz = 5
  -bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type jacobi -bp_mg_levels_ksp_max_it 4
  -bp_mg_coarse_ksp_type gmres -bp_mg_coarse_ksp_rtol 1e-2 -bp_mg_coarse_ksp_max_it 50
  -bp_mg_coarse_pc_type gamg)

foreach(assembly native ceed)
  foreach(np 1 2)
    run(iterations gamg:${assembly}:np${np} ${np} ismip-hom-c-010 --max-ksp 27 --
      -assembly ${assembly} -ceed ${default_backend} ${gamg})
  endforeach()
endforeach()

### Convergence rates of verification tests

foreach(assembly native ceed)
  set(options -- -assembly ${assembly} -ceed ${default_backend} ${lu})
  run(rate xy:${assembly}         1 xy-11 xy-21 ${options})
  run(rate xz:${assembly}         1 xz-11 xz-21 ${options})
  run(rate cfbc:${assembly}       1 cfbc-11 cfbc-21 ${options})
  run(rate halfar:${assembly}     1 halfar-17 halfar-33 ${options})
  run(rate vanderveen:${assembly} 1 vanderveen-41 vanderveen-81 ${options})
endforeach()

### The MOLHO solver

add_subdirectory(molho)
