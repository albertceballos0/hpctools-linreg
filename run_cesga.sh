#!/bin/bash
#----------------------------------------------------------------------------
# run_cesga.sh
#
# Compila y ejecuta el baseline secuencial de regresion lineal (linreg) en
# el FinisTerrae III de CESGA, para uno de los compiladores/niveles de
# optimizacion exigidos por el enunciado (gcc-10.1.0, icc 2021.3.0,
# icx 2021.3.0; -O0/-O2/-O3/-Ofast).
#
# Uso:
#   sbatch run_cesga.sh [compiler] [opt_level] [reps]
#     compiler  : gcc (por defecto) | icc | icx
#     opt_level : O0 | O2 (por defecto) | O3 | Ofast
#     reps      : numero de repeticiones por configuracion (por defecto 5)
#
# No se fija --partition: con -t por debajo de 6h, SLURM asigna
# automaticamente la cola "short", que reparte los jobs sobre el pool
# homogeneo de 336 nodos Ice Lake (grupos ilk/a100/smp, todos
# 2x Intel Xeon 8352Y). Es importante NO mezclar esto con las QoS
# clk_*/epyc_* (nodos Cascade Lake / AMD EPYC): al usar -march=native,
# un binario compilado para una microarquitectura puede fallar o dar
# tiempos no comparables en otra. Compilar dentro del propio job (como se
# hace aqui) asegura que -march=native se resuelve para el nodo real que
# ejecuta, pero para que los tiempos entre configs/optimizaciones sean
# comparables hay que quedarse siempre en el pool Ice Lake por defecto.
#----------------------------------------------------------------------------
#SBATCH -J linreg-baseline
#SBATCH -o %x_%j.o
#SBATCH -e %x_%j.e
#SBATCH -c 1
#SBATCH -t 04:00:00
#SBATCH --mem-per-cpu=8G

set -euo pipefail

COMPILER=${1:-gcc}
OPT=${2:-O2}
REPS=${3:-5}

module purge
module load cesga/2020   # gcc-10.1.0, glibc 2.31 (ver memoria reference_cesga_ft3)

case "$COMPILER" in
  gcc)
    CC=gcc
    ;;
  icc)
    module load intel/2021.3.0
    CC=icc
    ;;
  icx)
    module load intel/2021.3.0
    CC=icx
    ;;
  *)
    echo "Compilador desconocido: $COMPILER (usa gcc|icc|icx)" >&2
    exit 1
    ;;
esac

echo "== Compilando con CC=$CC OPT=-$OPT =="
make clean
make CC="$CC" OPT="-$OPT"

# (N, p) del enunciado
CONFIGS=("20000 50" "50000 300" "2000 2000")
SOLVERS=("gauss" "gj")

for cfg in "${CONFIGS[@]}"; do
  read -r N P <<< "$cfg"
  for solver in "${SOLVERS[@]}"; do
    echo "== N=$N p=$P solver=$solver =="
    for rep in $(seq 1 "$REPS"); do
      echo "-- rep $rep --"
      ./linreg "$N" "$P" 42 0.5 "$solver"
    done
  done
done
