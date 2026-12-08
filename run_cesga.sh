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
# Cada job compila su PROPIO binario (bin/linreg_<cc>_<opt>) y escribe su
# PROPIO fichero de resultados (results/<cc>_<opt>.txt), de modo que se
# pueden lanzar los 12 jobs a la vez (ver submit_all.sh) sin que uno
# sobrescriba el binario de otro mientras se esta ejecutando.
#
# No se fija --partition: con -t por debajo de 6h, SLURM asigna
# automaticamente la cola "short", que reparte los jobs sobre el pool
# homogeneo de nodos Ice Lake (2x Intel Xeon 8352Y). Compilar dentro del
# propio job asegura que -march=native se resuelve para el nodo real.
#----------------------------------------------------------------------------
#SBATCH -J linreg-opt
#SBATCH -o logs/%x_%j.o
#SBATCH -e logs/%x_%j.e
#SBATCH -c 1
#SBATCH -t 04:00:00
#SBATCH --mem-per-cpu=8G

COMPILER=${1:-gcc}
OPT=${2:-O2}
REPS=${3:-5}

module purge
module load cesga/2020   # gcc-10.1.0

case "$COMPILER" in
  gcc) CC=gcc ;;
  icc) module load intel/2021.3.0; CC=icc ;;
  icx) module load intel/2021.3.0; CC=icx ;;
  *)   echo "Compilador desconocido: $COMPILER (usa gcc|icc|icx)" >&2; exit 1 ;;
esac

# set -e despues de los 'module load' (algunos scripts de Lmod no son
# compatibles con 'set -u')
set -eo pipefail

mkdir -p bin results
BIN=bin/linreg_${COMPILER}_${OPT}
OUT=results/${COMPILER}_${OPT}.txt

echo "== Compilando $BIN con CC=$CC OPT=-$OPT en $(hostname) =="
$CC --version | head -1
make -B CC="$CC" OPT="-$OPT" BIN="$BIN"

# (N, p) del enunciado
CONFIGS=("20000 50" "50000 300" "2000 2000")
SOLVERS=("gauss" "gj" "chol")

{
  echo "# compiler=$COMPILER opt=$OPT host=$(hostname) date=$(date -Is)"
  for cfg in "${CONFIGS[@]}"; do
    read -r N P <<< "$cfg"
    for solver in "${SOLVERS[@]}"; do
      for rep in $(seq 1 "$REPS"); do
        echo "-- compiler=$COMPILER opt=$OPT N=$N p=$P solver=$solver rep=$rep --"
        ./"$BIN" "$N" "$P" 42 0.5 "$solver"
      done
    done
  done
} | tee "$OUT"
