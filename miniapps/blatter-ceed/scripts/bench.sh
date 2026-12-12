#!/bin/bash
# Time residual and Jacobian evaluations (native, libCEED on the CPU, libCEED on the GPU).
#
# Usage:
#
#   scripts/bench.sh /path/to/blatter [M [Mz]]
#
# uses ISMIP-HOM C on an M x M x Mz grid (default: 200 x 200 x 17). Set NP to use more
# than one MPI rank and N to change the number of timed evaluations (default: 10). GPU
# configurations are included if nvidia-smi is found; set
# CONFIGS="native ceed-cpu ceed-gen ceed-ref" (or a subset) to choose.
#
# This runs the mini-app with -benchmark: no solve. The first evaluation is reported
# separately since it includes one-time costs (just-in-time compilation of QFunctions on
# GPUs, in particular).

set -e
set -u

exe=$1
M=${2:-200}
Mz=${3:-17}
NP=${NP:-1}
N=${N:-10}

dir=$(cd "$(dirname "$0")/.." && pwd)
dx=$(awk -v M="$M" 'BEGIN { printf "%.10f", 10000.0 / M }')

if [ -z "${CONFIGS:-}" ]; then
  CONFIGS="native ceed-cpu"
  if command -v nvidia-smi > /dev/null; then
    CONFIGS="$CONFIGS ceed-gen ceed-ref"
  fi
fi

gpu="-bp_dm_vec_type cuda -bp_dm_mat_type aijcusparse -use_gpu_aware_mpi 0"

options() {
  case $1 in
    native)   echo "-assembly native" ;;
    ceed-cpu) echo "-assembly ceed -ceed /cpu/self/opt/blocked" ;;
    ceed-gen) echo "-assembly ceed -ceed /gpu/cuda/gen $gpu" ;;
    ceed-ref) echo "-assembly ceed -ceed /gpu/cuda/ref $gpu" ;;
    *) echo "unknown configuration: $1" >&2; exit 1 ;;
  esac
}

log=$(mktemp)
trap 'rm -f "$log"' EXIT

echo "ISMIP-HOM C, $M x $M x $Mz nodes, $NP MPI rank(s), $N evaluations"

for config in $CONFIGS; do
  # shellcheck disable=SC2046
  mpiexec -n "$NP" "$exe" -options_file "$dir/tests/reference/ismip-hom-c-010.opts" \
    -Mx "$M" -My "$M" -dx "$dx" -dy "$dx" -Mz "$Mz" \
    $(options "$config") -bp_pc_type jacobi -benchmark "$N" > "$log" 2>&1 || true

  if grep -q "^benchmark:" "$log"; then
    grep "^benchmark:" "$log" | sed "s/^benchmark:/$(printf '%-9s' "$config")/"
  else
    echo "$config: failed:" >&2
    grep -v "Configure options" "$log" | tail -15 >&2
  fi
done
