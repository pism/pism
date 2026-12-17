# Tests of the MOLHO solver (all names start with "molho.").
#
#   ctest --test-dir build -j 6 -R molho     # about half a minute
#
#   molho.verify.*  libCEED versus native at the operator level: residuals, Jacobians
#                   (Newton and Picard, assembled and matrix-free), symmetry of the
#                   Jacobian, Jacobians versus finite differences
#   molho.slab.*    an inclined slab: the solution is the SIA (the SSA with -ssa) to round-off
#   molho.rate.*    convergence rate, manufactured solution (of the SSA with -ssa)
#   molho.pair.*    libCEED versus native: solutions and iteration counts, same solver options
#   molho.smoothers.* the point-block Jacobi smoother implemented here versus PETSc's
#   molho.block_sizes.* geometric multigrid: coarse operators that lost their block size
#   molho.levels.*  libCEED versus native on coarse grids of geometric multigrid: Jacobians
#                   (assembled and matrix-free) and diagonal blocks used by smoothers
#   molho.matrix_free.* geometric multigrid with operators computed on coarse grids:
#                   assembled (native, libCEED) versus matrix-free (-mg_matrix_free)
#   molho.*dome*, molho.*thin_ice*  ice margins: a dome on ice-free ground, solved on the
#                   whole grid with the thin-ice regularization (-H_reg); see "Ice margins"
#   molho.*nunatak* "rock cannot push ice": the dome with rock that stands above the ice
#   molho.*marine*  floating ice, a grounding line, a calving front and open water
#
# Uses BLATTER_CEED_BACKENDS and BLATTER_TEST_OPTIONS (see ../CMakeLists.txt). On a GPU add
# "-molho_dm_vec_type;cuda;-molho_dm_mat_type;aijcusparse" to BLATTER_TEST_OPTIONS.

set(molho_cases ${CMAKE_CURRENT_SOURCE_DIR})

set(run_molho_test ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_test.py
  --exe $<TARGET_FILE:molho>
  --mpiexec ${MPIEXEC_EXECUTABLE}
  --np-flag=${MPIEXEC_NUMPROC_FLAG})

set(molho_lu -molho_ksp_type preonly -molho_pc_type lu)
# algebraic multigrid (the default preconditioner) with a tight tolerance
set(molho_gamg -molho_ksp_rtol 1e-10)
# geometric multigrid with Galerkin coarse operators
set(molho_mg -molho_ksp_rtol 1e-10 -molho_pc_type mg -molho_pc_mg_levels 3)

# options file of a case: ISMIP-HOM experiments use the files of the Blatter solver
function(molho_options_file case result)
  if(case MATCHES "^ismip-hom")
    set(${result} ${reference}/${case}.opts PARENT_SCOPE)
  else()
    set(${result} ${molho_cases}/${case}.opts PARENT_SCOPE)
  endif()
endfunction()

# run the solver directly: the exit status is the result
function(molho name np case)
  molho_options_file(${case} file)
  blatter_test(molho:${name} ${np}
    ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
    $<TARGET_FILE:molho> -options_file ${file} ${ARGN})
endfunction()

# pair, rate: see run_test.py
function(molho_run command name np case)
  molho_options_file(${case} file)
  blatter_test(molho:${command}:${name} ${np} ${run_molho_test} --np ${np} ${command} ${file} ${ARGN})
endfunction()

### Operators

set(molho_all ismip-hom-a-080 ismip-hom-b-010 ismip-hom-c-010 ismip-hom-d-080 slab manufactured)

foreach(case ${molho_all})
  foreach(np 1 2 4)
    molho(verify:${case}:np${np} ${np} ${case} -verify_only -ceed ${default_backend})
    # the deformational velocity is prescribed
    molho(verify:${case}:ssa:np${np} ${np} ${case} -verify_only -ceed ${default_backend} -ssa)
  endforeach()
endforeach()

foreach(backend ${other_backends})
  foreach(case ismip-hom-c-010 manufactured)
    foreach(np 1 2)
      molho(verify:${case}:${backend}:np${np} ${np} ${case} -verify_only -ceed ${backend})
    endforeach()
  endforeach()
endforeach()

# sliding laws (see the comment in ../CMakeLists.txt)
foreach(law plastic pseudo_plastic regularized_coulomb)
  foreach(backend ${BLATTER_CEED_BACKENDS})
    molho(verify:${law}:${backend} 2 ismip-hom-c-010 -verify_only -ceed ${backend}
      -sliding_law ${law} -sliding_q 0.25 -sliding_u_threshold 3.17e-6)
  endforeach()
endforeach()

### Exact solution: an inclined slab

foreach(assembly native ceed)
  foreach(np 1 2)
    molho(slab:${assembly}:np${np} ${np} slab
      -assembly ${assembly} -ceed ${default_backend} -molho_snes_rtol 1e-10 -max_error 1e-6)
    molho(slab:ssa:${assembly}:np${np} ${np} slab
      -assembly ${assembly} -ceed ${default_backend} -molho_snes_rtol 1e-10 -max_error 1e-6 -ssa)
  endforeach()
endforeach()

### Convergence rates: a manufactured solution

foreach(assembly native ceed)
  molho_run(rate ${assembly} 1 manufactured --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu})
  molho_run(rate ssa:${assembly} 1 manufactured --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu} -ssa)
endforeach()

### libCEED versus native

foreach(case ${molho_all})
  molho_run(pair ${case}:lu 1 ${case} -- -ceed ${default_backend} ${molho_lu})
  # KSP iteration counts can differ: matrices are equal only up to round-off, and a
  # residual norm close to the tolerance can end up on either side of it
  foreach(np 1 2)
    molho_run(pair ${case}:gamg:np${np} ${np} ${case} --ksp-slack 2 --
      -ceed ${default_backend} ${molho_gamg})
  endforeach()
endforeach()

foreach(backend ${other_backends})
  molho_run(pair ismip-hom-c-010:lu:${backend} 1 ismip-hom-c-010 -- -ceed ${backend} ${molho_lu})
endforeach()

# The default multigrid smoother ("pbjacobi_spmv", ../../src/pbjacobi.cc) versus PETSc's
# point-block Jacobi. One rank only: with GPU matrices PETSc's fails on several ranks
# (PETSc 3.26.2; this is why the other one exists). The frozen bed of the experiment A
# is where this smoother matters.
foreach(assembly native ceed)
  foreach(case ismip-hom-a-080 ismip-hom-c-010)
    molho_run(smoothers ${case}:${assembly} 1 ${case} --ksp-slack 2 --
      -assembly ${assembly} -ceed ${default_backend} ${molho_gamg})
  endforeach()
endforeach()

# Geometric multigrid with coarse operators that lost their block size (PETSc 3.26.2 with
# GPU matrices on one rank; forced here) and the work-around, molho_create_interpolation().
# The frozen bed of the experiment A is where block sizes matter for the smoother.
foreach(np 1 2)
  molho_run(block_sizes ismip-hom-a-080:np${np} ${np} ismip-hom-a-080 --ksp-slack 2 --
    -assembly native -Mx 80 -My 80 -dx 1000 -dy 1000 ${molho_mg} -molho_mg_coarse_pc_type gamg)
endforeach()

# the SSA
molho_run(pair ismip-hom-c-010:ssa:lu 1 ismip-hom-c-010 -- -ceed ${default_backend} ${molho_lu} -ssa)
molho_run(pair ismip-hom-c-010:ssa:gamg:np2 2 ismip-hom-c-010 --ksp-slack 2 --
  -ceed ${default_backend} ${molho_gamg} -ssa)

# matrix-free Jacobian (libCEED), assembled preconditioner
foreach(np 1 2)
  molho_run(pair ismip-hom-c-010:mf:np${np} ${np} ismip-hom-c-010 --ksp-slack 2 --
    -ceed ${default_backend} ${molho_gamg} -jacobian_mf)
endforeach()

# geometric multigrid (Galerkin coarse operators); needs a grid that can be coarsened
foreach(np 1 2)
  molho_run(pair manufactured:mg:np${np} ${np} manufactured --ksp-slack 2 --
    -ceed ${default_backend} ${molho_mg})
endforeach()

# Coarse grids of geometric multigrid (../../src/molho/levels.cc): operators on three
# levels, with inputs averaged or injected from the next finer grid. ISMIP-HOM grids need
# an even number of nodes to be coarsened (periodic).
set(molho_64 -Mx 64 -My 64 -dx 156.25 -dy 156.25)
foreach(np 1 2 3)
  molho(levels:manufactured:np${np} ${np} manufactured
    -verify_only -verify_levels 3 -ceed ${default_backend})
  molho(levels:ismip-hom-a-010:np${np} ${np} ismip-hom-a-010 ${molho_64}
    -verify_only -verify_levels 3 -ceed ${default_backend})
  molho(levels:ismip-hom-c-010:ssa:np${np} ${np} ismip-hom-c-010 ${molho_64}
    -verify_only -verify_levels 3 -ceed ${default_backend} -ssa)
endforeach()
molho(levels:ismip-hom-c-010:injection 2 ismip-hom-c-010 ${molho_64}
  -verify_only -verify_levels 3 -ceed ${default_backend} -coarse_inputs injection)
foreach(backend ${other_backends})
  molho(levels:ismip-hom-c-010:${backend} 2 ismip-hom-c-010 ${molho_64}
    -verify_only -verify_levels 3 -ceed ${backend})
endforeach()

# Geometric multigrid with operators computed on coarse grids: assembled (native and
# libCEED) and matrix-free except on the coarsest level (libCEED).
foreach(np 1 2)
  molho_run(matrix_free manufactured:np${np} ${np} manufactured --ksp-slack 2 --
    -ceed ${default_backend} ${molho_mg})
  molho_run(matrix_free ismip-hom-a-010:np${np} ${np} ismip-hom-a-010 --ksp-slack 2 --
    -ceed ${default_backend} ${molho_64} ${molho_mg} -molho_mg_coarse_pc_type gamg)
endforeach()
molho_run(matrix_free ismip-hom-c-010:ssa 2 ismip-hom-c-010 --ksp-slack 2 --
  -ceed ${default_backend} ${molho_64} ${molho_mg} -ssa)
molho_run(matrix_free ismip-hom-c-010:injection 2 ismip-hom-c-010 --ksp-slack 2 --
  -ceed ${default_backend} ${molho_64} ${molho_mg} -coarse_inputs injection)
foreach(backend ${other_backends})
  molho_run(matrix_free ismip-hom-c-010:${backend} 2 ismip-hom-c-010 --ksp-slack 2 --
    -ceed ${backend} ${molho_64} ${molho_mg})
endforeach()

### Ice margins: the thin-ice regularization (-H_reg) and a dome on ice-free ground
#
# The dome is not periodic, 56% of its nodes are ice-free and its margin is a cliff
# one grid cell wide (dome.opts: 65 x 65 nodes, so it can be coarsened twice).

# operators, including a grid with an even and an odd number of nodes that is split into
# three parts (the "colours" used to get diagonal blocks of smoothers)
foreach(np 1 2 4)
  molho(verify:dome:np${np} ${np} dome -verify_only -ceed ${default_backend})
  molho(verify:dome:ssa:np${np} ${np} dome -verify_only -ceed ${default_backend} -ssa)
endforeach()
molho(verify:dome:uneven 3 dome -verify_only -ceed ${default_backend}
  -Mx 40 -My 37 -dx 16410 -dy 17777)
foreach(backend ${other_backends})
  molho(verify:dome:${backend} 2 dome -verify_only -ceed ${backend})
endforeach()

# operators on coarse grids
foreach(np 1 2 3)
  molho(levels:dome:np${np} ${np} dome -verify_only -verify_levels 3 -ceed ${default_backend})
endforeach()
molho(levels:dome:injection 2 dome
  -verify_only -verify_levels 3 -ceed ${default_backend} -coarse_inputs injection)

# The manufactured solution with the thin-ice terms: with H_reg = 1000 m and ice 800 to
# 1200 m thick they are as large as the terms they regularize.
foreach(assembly native ceed)
  molho_run(rate thin_ice:${assembly} 1 manufactured --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu} -H_reg 1000)
endforeach()

# The dome versus the shallow ice approximation where 0.25 R < r < 0.75 R: they differ by
# 0.5% (0.25% for the SSA, which is compared to sliding alone).
foreach(assembly native ceed)
  molho(dome:sia:${assembly} 2 dome
    -assembly ${assembly} -ceed ${default_backend} -molho_snes_rtol 1e-8 -max_error 0.01)
endforeach()
molho(dome:sia:ssa 2 dome -molho_snes_rtol 1e-8 -max_error 0.005 -ssa)

# libCEED versus native
molho_run(pair dome:lu 1 dome -- -ceed ${default_backend} ${molho_lu})
foreach(np 1 2)
  molho_run(pair dome:gamg:np${np} ${np} dome --ksp-slack 2 -- -ceed ${default_backend} ${molho_gamg})
endforeach()

# Geometric multigrid with operators computed on coarse grids, assembled and matrix-free;
# they must not need more iterations than Galerkin coarse operators do (77 to 79 here;
# without the averaged "spring" coefficient it was three times as many on a finer grid).
foreach(np 1 2)
  molho_run(matrix_free dome:np${np} ${np} dome --ksp-slack 2 --galerkin-ksp-slack 10 --
    -ceed ${default_backend} ${molho_mg} -molho_mg_coarse_pc_type gamg)
endforeach()
molho_run(matrix_free dome:ssa 2 dome --ksp-slack 2 --galerkin-ksp-slack 10 --
  -ceed ${default_backend} ${molho_mg} -molho_mg_coarse_pc_type gamg -ssa)

### "Rock cannot push ice"
#
# nunatak.opts: the dome with a pillar of rock (radius 30 km) that stands 1500 m above the
# ice around it. The surface elevation of its ice-free nodes is the one of the rock, and
# without the clip of the driving stress (-rock_clip, molho_rock_clip()) the ice next to
# it slides 10 times faster than it should, more on a finer grid.

# operators: the correction of the load vector is a part of the residual
foreach(np 1 2 4)
  molho(verify:nunatak:np${np} ${np} nunatak -verify_only -ceed ${default_backend})
endforeach()
molho(verify:nunatak:uneven 3 nunatak -verify_only -ceed ${default_backend}
  -Mx 40 -My 37 -dx 16410 -dy 17777)
# 200 m of ice on top of the pillar: its base is above the surface of the ice around it
molho(verify:nunatak:ice 2 nunatak -verify_only -ceed ${default_backend} -dome_nunatak_ice 200)
foreach(backend ${other_backends})
  molho(verify:nunatak:${backend} 2 nunatak -verify_only -ceed ${backend})
endforeach()

# libCEED versus native
molho_run(pair nunatak:lu 1 nunatak -- -ceed ${default_backend} ${molho_lu})

# The solution must not depend on the height of the pillar, bare or with ice on it.
foreach(assembly native ceed)
  molho_run(rock nunatak:${assembly} 1 nunatak --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu})
  molho_run(rock nunatak:ice:${assembly} 1 nunatak --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu} -dome_nunatak_ice 200)
endforeach()

# multigrid: rock inside the ice sheet is one more margin
molho_run(matrix_free nunatak:np2 2 nunatak --ksp-slack 2 --galerkin-ksp-slack 10 --
  -ceed ${default_backend} ${molho_mg} -molho_mg_coarse_pc_type gamg)

### Floating ice and open water
#
# marine.opts: a slab of ice on a bed that slopes down from the center of a periodic
# domain: grounded ice, a grounding line, an ice shelf, a calving front and open water
# (molho_flotation(), -water_drag). The "strip" does not depend on y; the "disc" is the
# same thing with circles for the grounding line and the front.
set(marine_disc -marine_shape disc -My 64)

# operators
foreach(np 1 2 4)
  molho(verify:marine:np${np} ${np} marine -verify_only -ceed ${default_backend})
  molho(verify:marine:disc:np${np} ${np} marine -verify_only -ceed ${default_backend} ${marine_disc})
endforeach()
molho(verify:marine:disc:uneven 3 marine -verify_only -ceed ${default_backend} ${marine_disc} -My 48 -dy 6100)
molho(verify:marine:disc:levels 2 marine -verify_only -ceed ${default_backend} ${marine_disc} -verify_levels 3)
molho(verify:marine:disc:ssa 2 marine -verify_only -ceed ${default_backend} ${marine_disc} -ssa)
# other exponents of the flotation fraction, a different sea level
molho(verify:marine:disc:p 2 marine -verify_only -ceed ${default_backend} ${marine_disc}
  -flotation_p 0.3 -sea_level 20)
molho(verify:marine:disc:p0 2 marine -verify_only -ceed ${default_backend} ${marine_disc} -flotation_p 0)
foreach(backend ${other_backends})
  molho(verify:marine:disc:${backend} 2 marine -verify_only -ceed ${backend} ${marine_disc})
endforeach()
# -sea_level with a problem that has no ocean of its own: the dome in 300 m of water (its
# margin is a cliff: grounded ice next to open water, no floating ice)
molho(verify:dome:sea_level 2 dome -verify_only -ceed ${default_backend} -sea_level 300 -water_drag 0.09)

# The strain rate of an unconfined ice shelf (Weertman): exact for the SSA up to the
# water drag, which is 1e-6 Pa a/m here (it changes the strain rate by 5e-6). With the
# deformational velocity the difference is 2e-4: this velocity is not zero at the
# grounding line and stiffens the ice near it.
foreach(assembly native ceed)
  molho_run(shelf marine:ssa:${assembly} 1 marine --tolerance 2e-5 --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu} -water_drag 1e-6 -ssa)
  molho_run(shelf marine:${assembly} 2 marine --tolerance 1e-3 --
    -assembly ${assembly} -ceed ${default_backend} ${molho_lu} -water_drag 1e-6)
endforeach()

# libCEED versus native
molho_run(pair marine:disc:lu 1 marine -- -ceed ${default_backend} ${molho_lu} ${marine_disc})
molho_run(pair marine:disc:gamg 2 marine --ksp-slack 4 -- -ceed ${default_backend} ${molho_gamg} ${marine_disc})

# multigrid (Galerkin coarse operators need fewer iterations here: no comparison to them)
molho_run(matrix_free marine:disc:np2 2 marine --ksp-slack 4 --
  -ceed ${default_backend} ${molho_mg} -molho_mg_coarse_pc_type gamg ${marine_disc})

# Picard iteration (linear convergence; full steps: see ../CMakeLists.txt)
molho_run(pair ismip-hom-c-010:picard 1 ismip-hom-c-010 --tolerance 1e-7 --
  -ceed ${default_backend} ${molho_lu} -picard -molho_snes_rtol 1e-8 -molho_snes_linesearch_type basic)

# Sliding laws.
molho_run(pair regularized_coulomb 1 ismip-hom-c-010 -- -ceed ${default_backend} ${molho_lu}
  -sliding_law regularized_coulomb -sliding_q 0.25 -sliding_u_threshold 3.17e-6)
# Plastic: the yield stress is 20 kPa * (1 + sin(..) sin(..)) and the driving stress is
# about 16 kPa, so the base slides in a part of the domain and is stuck elsewhere. The
# looser tolerance: the residual norm stops decreasing at about 3e-10 of the initial one
# (round-off: the basal velocity is a difference of two unknowns).
molho_run(pair plastic 1 ismip-hom-c-010 --tolerance 1e-6 -- -ceed ${default_backend} ${molho_lu}
  -sliding_law plastic -sliding_u_threshold 6.34e-7 -molho_snes_rtol 1e-8)
