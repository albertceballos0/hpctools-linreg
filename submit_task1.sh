#!/bin/bash
# Task 1 benchmark on FT3: 12 jobs (gcc/icc/icx x O0/O2/O3/Ofast).
# run_cesga.sh always builds ./linreg, so each job runs in its own copy of
# the sources (runs/<cc>_<opt>/) to avoid two jobs overwriting the binary.
# Usage (on the FT3 login node, from this folder): ./submit_task1.sh [reps]
REPS=${1:-5}
SRC=$(cd "$(dirname "$0")" && pwd)
OUT="$SRC/runs"

for cc in gcc icc icx; do
  for lvl in O0 O2 O3 Ofast; do
    d="$OUT/${cc}_${lvl}"
    mkdir -p "$d"
    cp "$SRC"/*.c "$SRC"/*.h "$SRC"/Makefile "$SRC"/run_cesga.sh "$d"/
    (cd "$d" && sbatch -J "t1-${cc}-${lvl}" run_cesga.sh "$cc" "$lvl" "$REPS")
  done
done
