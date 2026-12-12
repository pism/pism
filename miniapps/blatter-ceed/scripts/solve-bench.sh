#!/bin/bash
# Solve a problem (ISMIP-HOM, or the synthetic marine ice sheet) with several solver
# configurations and report iteration counts, run time and where PETSc spent it
# (-log_view), to compare solvers on CPUs and GPUs.
#
# Usage:
#
#   scripts/solve-bench.sh /path/to/blatter [M [Mz]]
#
# uses an M x M x Mz grid (default: M = 100; Mz depends on SETUP). Environment variables:
#
#   CASE     reference case, i.e. a file in tests/reference (default: ismip-hom-c-010).
#            marine-41 has a grounding line, an ice shelf and a calving front.
#   SETUP    "production" (default) or "ismip-hom": see below
#   CONFIGS  smoothers (see below; default: "sor cheb2 cheb4")
#   CF       coarsening factor (default: see below)
#   LEVELS   number of multigrid levels (default: see below). Mz has to be equal to
#            A * CF^(LEVELS - 1) + 1 for some A.
#   TOL      tolerances: "production" (relative tolerances of 1e-3 for SNES and KSP,
#            Eisenstat-Walker version 3), "default" (PETSc's defaults: 1e-8 for SNES, 1e-5
#            for KSP) or a list of options (default: see below)
#   TARGET   "cpu" or "gpu" (default: gpu if nvidia-smi is found). "gpu" selects libCEED's
#            /gpu/cuda/gen and PETSc's cuda vectors and aijcusparse matrices.
#   NP       number of MPI ranks (default: 1)
#   STEPS    emulate this many time steps (-time_steps): the setup (libCEED objects,
#            matrix, solver) and the solve are repeated, and the time spent in each part
#            is reported for each step. The first step includes one-time costs.
#            EXTRA="-keep_matrix" keeps the matrix if its sparsity pattern did not change,
#            "-fixed_matrix" uses a matrix with the pattern of the whole grid,
#            "-keep_solver" keeps the solver, too.
#   EXTRA    additional options. "-bp_pc_mg_galerkin none" (libCEED) assembles coarse
#            operators on coarse grids instead of computing Galerkin products.
#   ASSEMBLY "ceed" (default) or "native" (CPU only; uses re-discretized coarse operators
#            unless EXTRA contains "-bp_pc_mg_galerkin both")
#   LOGDIR   keep complete outputs (with -log_view) in this directory
#
# Setups (all use multigrid with semi-coarsening in the vertical direction and, with
# libCEED, Galerkin coarse operators unless EXTRA says otherwise):
#
#   production  the one used in real-geometry runs of PISM: FGMRES preconditioned by 3
#               levels of multigrid (Mz = 10, coarsening factor 3: 10 -> 4 -> 2), GMRES
#               with algebraic multigrid (GAMG) on the coarsest level (rtol 1e-2, at most
#               50 iterations), "production" tolerances.
#   ismip-hom   the one in examples/ismip-hom/abcd: GMRES preconditioned by 2 levels of
#               multigrid (Mz = 5, coarsening factor 4: 5 -> 2), one V-cycle of GAMG on
#               the coarsest level, "default" tolerances. With "production" tolerances
#               it needs EXTRA="-bp_ksp_type fgmres": with GMRES linear solves stop after
#               one iteration and the line search fails.
#
# Smoothers:
#
#   sor    the smoother of the setup: Richardson/SOR (production) or Chebyshev/SOR, 2
#          iterations (ismip-hom, PETSc's default). SOR runs on the CPU.
#   cheb2  Chebyshev/Jacobi, 2 iterations: every component can run on a GPU.
#   cheb4  Chebyshev/Jacobi, 4 iterations.

set -e
set -u

exe=$1
M=${2:-100}
SETUP=${SETUP:-production}
case $SETUP in
  production) Mz=${3:-10}; CF=${CF:-3}; LEVELS=${LEVELS:-3}; TOL=${TOL:-production} ;;
  ismip-hom)  Mz=${3:-5};  CF=${CF:-4}; LEVELS=${LEVELS:-2}; TOL=${TOL:-default} ;;
  *) echo "unknown SETUP: $SETUP" >&2; exit 1 ;;
esac
case $TOL in
  production) TOL="-bp_snes_rtol 1e-3 -bp_ksp_rtol 1e-3 -bp_snes_ksp_ew 1 -bp_snes_ksp_ew_version 3" ;;
  default) TOL="" ;;
esac
NP=${NP:-1}
CASE=${CASE:-ismip-hom-c-010}
CONFIGS=${CONFIGS:-"sor cheb2 cheb4"}
EXTRA=${EXTRA:-}
STEPS=${STEPS:-1}
ASSEMBLY=${ASSEMBLY:-ceed}

if [ -z "${TARGET:-}" ]; then
  TARGET=cpu
  if command -v nvidia-smi > /dev/null; then
    TARGET=gpu
  fi
fi

dir=$(cd "$(dirname "$0")/.." && pwd)
opts=$dir/tests/reference/$CASE.opts
L=$(awk '$1 == "-L" { print $2 }' "$opts")
if [ -z "$L" ]; then
  # cases without -L (marine-41): keep the size of the domain
  L=$(awk '$1 == "-Mx" { M = $2 } $1 == "-dx" { dx = $2 } END { print M * dx }' "$opts")
fi
dx=$(awk -v L="$L" -v M="$M" 'BEGIN { printf "%.10f", L / M }')

case $TARGET in
  cpu) target="-ceed /cpu/self/opt/blocked" ;;
  gpu) target="-ceed /gpu/cuda/gen -bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse -use_gpu_aware_mpi 0 -log_view_gpu_time" ;;
  *) echo "unknown TARGET: $TARGET" >&2; exit 1 ;;
esac

mg="-bp_pc_type mg -bp_pc_mg_levels $LEVELS -coarsening_factor $CF $TOL"
case $SETUP in
  production)
    mg="$mg -bp_ksp_type fgmres"
    coarse="-bp_mg_coarse_ksp_type gmres -bp_mg_coarse_ksp_rtol 1e-2 -bp_mg_coarse_ksp_max_it 50 -bp_mg_coarse_pc_type gamg"
    sor="-bp_mg_levels_ksp_type richardson -bp_mg_levels_pc_type sor"
    ;;
  ismip-hom)
    mg="$mg -bp_ksp_type gmres"
    coarse="-bp_mg_coarse_ksp_type preonly -bp_mg_coarse_pc_type gamg"
    sor="-bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type sor -bp_mg_levels_ksp_max_it 2"
    ;;
esac

config() {
  case $1 in
    sor)  echo "$mg $coarse $sor" ;;
    cheb2) echo "$mg $coarse -bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type jacobi -bp_mg_levels_ksp_max_it 2" ;;
    cheb4) echo "$mg $coarse -bp_mg_levels_ksp_type chebyshev -bp_mg_levels_pc_type jacobi -bp_mg_levels_ksp_max_it 4" ;;
    *) echo "unknown configuration: $1" >&2; exit 1 ;;
  esac
}

if [ -n "${LOGDIR:-}" ]; then
  mkdir -p "$LOGDIR"
  logdir=$LOGDIR
else
  logdir=$(mktemp -d)
  trap 'rm -rf "$logdir"' EXIT
fi

events="SNESSolve|SNESFunctionEval|SNESJacobianEval|KSPSolve|PCSetUp|PCApply|MatMult|MatSOR|MatSolve|MatPtAPSymbolic|MatPtAPNumeric|MatSetValuesCOO|KSPGMRESOrthog|VecMDot|PCSetUp_GAMG\+"

echo "$CASE, $M x $M x $Mz nodes, setup: $SETUP, $LEVELS levels, coarsening factor $CF, $NP MPI rank(s), $TARGET"
echo "tolerances: ${TOL:-PETSc defaults}"

for c in $CONFIGS; do
  log=$logdir/$CASE-$SETUP-$c-$TARGET.log
  # shellcheck disable=SC2046,SC2086
  mpiexec -n "$NP" "$exe" -options_file "$opts" -Mx "$M" -My "$M" -dx "$dx" -dy "$dx" -Mz "$Mz" \
    -assembly "$ASSEMBLY" $target $(config "$c") -time_steps "$STEPS" $EXTRA -log_view > "$log" 2>&1 || true

  echo
  echo "== $c"
  # -a: a failed run can leave binary data in its output
  if grep -a -q "^Blatter solver" "$log"; then
    grep -a -E "^Blatter solver|^Time \(sec\):|^Option left|^time step|^  (libCEED setup|matrix \(COO\)|solver objects|first residual|first Jacobian|\(again:|\(the sparsity|\(the matrix|solve) |^ +volume operators" "$log"
    # event name, count, time and (on GPUs) the last 7 columns: GPU Mflop/s,
    # CpuToGpu count and size (MB), GpuToCpu count and size (MB), GPU %F
    grep -a -E "^($events) " "$log" | awk -v gpu="$TARGET" '{
      line = sprintf("  %-18s %6s %12s", $1, $2, $4);
      if (gpu == "gpu" && NF > 20) {
        for (k = NF - 6; k <= NF; ++k) line = line sprintf(" %9s", $k);
      }
      print line }'
  else
    # the first error and what follows it, then the end of the output
    echo "failed:"
    grep -a -v "Configure options" "$log" | awk 'tolower($0) ~ /error|abort|signal/ { found = 1 } found && n < 40 { print; n++ }'
    echo "..."
    grep -a -v "Configure options" "$log" | tail -5
  fi
done
