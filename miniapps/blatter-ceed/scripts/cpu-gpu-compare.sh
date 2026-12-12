#!/bin/bash
# How much faster is a time step on a GPU? Runs the same problem
#
#   - with PISM's assembly (`-assembly native`: PISM's element loops) and PISM's solver
#     setup on NP cores,
#   - with libCEED's assembly and the same solver on NP cores,
#   - with libCEED's assembly and a solver that runs on the GPU, on one rank,
#
# emulating STEPS time steps (see solve-bench.sh), and prints a table. All runs keep the
# matrix and the solver from one step to the next, as PISM does.
#
# Usage:
#
#   scripts/cpu-gpu-compare.sh /path/to/blatter [M]
#
# uses an M x M x 10 grid (default: M = 200) and the "production" setup of
# solve-bench.sh. Environment variables:
#
#   NP         number of cores for CPU runs (default: 8)
#   STEPS      number of time steps (default: 3); the table reports the first one, which
#              includes one-time costs, and the last one
#   CASE       see solve-bench.sh (default: ismip-hom-c-010)
#   GPU_EXTRA  additional options for GPU runs (CASE=marine-41 on one rank needs
#              "-bp_mg_coarse_pc_gamg_agg_nsmooths 0": see PORTING_NOTES.md)
#   LOGDIR     keep complete outputs in this directory
#
# Run this in the environment the executable was built in. Runs on a GPU are skipped if
# nvidia-smi is not found.

set -e
set -u

exe=$1
M=${2:-200}
NP=${NP:-8}
STEPS=${STEPS:-3}
GPU_EXTRA=${GPU_EXTRA:-}
export CASE=${CASE:-ismip-hom-c-010}
# one thread per MPI rank (a threaded BLAS would oversubscribe cores)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}

if [ "$STEPS" -lt 2 ]; then
  echo "STEPS has to be at least 2" >&2
  exit 1
fi

bench=$(cd "$(dirname "$0")" && pwd)/solve-bench.sh

if [ -n "${LOGDIR:-}" ]; then
  mkdir -p "$LOGDIR"
  logdir=$LOGDIR
else
  logdir=$(mktemp -d)
  trap 'rm -rf "$logdir"' EXIT
fi

n=0
rows=""

# run "name" target np assembly config extra-options
run() {
  local name=$1 target=$2 np=$3 assembly=$4 config=$5 extra=$6
  n=$((n + 1))
  local out=$logdir/run-$n.txt

  echo "running: $name" >&2
  TARGET=$target NP=$np ASSEMBLY=$assembly CONFIGS=$config STEPS=$STEPS EXTRA="-keep_solver $extra" \
    LOGDIR=$logdir/run-$n "$bench" "$exe" "$M" > "$out" 2>&1 || true

  local its first last solve
  its=$(awk '/^Blatter solver/ { r = $3; sub(/\./, "", r); s = $5; sub(/,/, "", s); k = $7 } END { if (r == "") print "failed"; else if (r ~ /^CONVERGED/) print s " / " k; else print r }' "$out")
  first=$(awk '/^time step 1 of/ { print $6 }' "$out")
  last=$(awk -v s="$STEPS" '$1 == "time" && $3 == s { print $6 }' "$out")
  solve=$(awk '/^  solve / { t = $2 } END { print t }' "$out")
  rows="$rows$name|$its|${first:--}|${last:--}|${solve:--}
"
  if [ "$its" = "failed" ]; then
    echo "  failed: see below" >&2
    tail -50 "$out" >&2
  fi
}

run "PISM's assembly, $NP cores, SOR (PISM's defaults)" cpu "$NP" native sor ""
run "PISM's assembly, $NP cores, SOR, Galerkin" cpu "$NP" native sor "-bp_pc_mg_galerkin both"
run "libCEED, $NP cores, SOR" cpu "$NP" ceed sor "-fixed_matrix"

if command -v nvidia-smi > /dev/null; then
  run "libCEED, GPU, Chebyshev/Jacobi x 4" gpu 1 ceed cheb4 "-fixed_matrix $GPU_EXTRA"
  run "libCEED, GPU, Chebyshev/Jacobi x 2, GAMG V-cycle" gpu 1 ceed cheb2 \
    "-fixed_matrix -bp_mg_coarse_ksp_type preonly $GPU_EXTRA"
else
  echo "nvidia-smi not found: skipping runs on a GPU" >&2
fi

echo
echo "$CASE, $M x $M x 10 nodes, $STEPS time steps; times in seconds"
echo "(speed-up: time of the last step compared to the first row)"
echo
printf '%s' "$rows" | awk -F'|' -v steps="$STEPS" '
  BEGIN {
    fmt = "%-50s  %-10s  %8s  %8s  %8s  %8s\n"
    printf fmt, "", "SNES / KSP", "step 1", "step " steps, "solve", "speed-up"
  }
  {
    if (NR == 1) base = $4
    speedup = ($4 + 0 > 0 && base + 0 > 0) ? sprintf("%.1f", base / $4) : "-"
    printf fmt, $1, $2, $3, $4, $5, speedup
  }'
