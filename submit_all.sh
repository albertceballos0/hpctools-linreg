#!/bin/bash
# Task 2: only the best optimization levels (-O3 and -Ofast, both with
# -march=native) for gcc / icc / icx -> 6 jobs. Each job takes ~1 minute.
# Uso: ./submit_all.sh [reps]
REPS=${1:-5}
mkdir -p logs
for cc in gcc icc icx; do
  for lvl in O3 Ofast; do
    sbatch -J "linreg-t2-${cc}-${lvl}" -t 00:30:00 run_cesga.sh "$cc" "$lvl" "$REPS"
  done
done
