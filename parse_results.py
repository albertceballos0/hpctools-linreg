#!/usr/bin/env python3
"""Agrega results/*.txt (salida de run_cesga.sh) y genera tablas markdown
con la media (y desviacion tipica) de los tiempos de cada configuracion.

Uso:  python3 parse_results.py [results_dir] > results.md
"""
import glob
import os
import re
import statistics
import sys
from collections import defaultdict

HDR = re.compile(r"-- compiler=(\S+) opt=(\S+) N=(\d+) p=(\d+) solver=(\S+) rep=(\d+) --")
FIELDS = {
    "Time XtX:": "xtx",
    "Time Xty:": "xty",
    "Time solve:": "solve",
    "Time total:": "total",
    "Max |beta - beta_true|:": "maxerr",
    "RMS |beta - beta_true|:": "rmserr",
}
COMPILERS = ["gcc", "icc", "icx"]
LEVELS = ["O0", "O2", "O3", "Ofast"]
CONFIGS = [(20000, 50), (50000, 300), (2000, 2000)]
SOLVERS = ["gauss", "gj", "chol"]


def parse(results_dir):
    data = defaultdict(lambda: defaultdict(list))
    for path in sorted(glob.glob(os.path.join(results_dir, "*.txt"))):
        key = None
        with open(path) as fh:
            for line in fh:
                m = HDR.match(line.strip())
                if m:
                    cc, opt, n, p, solver, _ = m.groups()
                    key = (cc, opt, int(n), int(p), solver)
                    continue
                if key is None:
                    continue
                for prefix, name in FIELDS.items():
                    if line.startswith(prefix):
                        val = float(line[len(prefix):].split()[0])
                        data[key][name].append(val)
    return data


def fmt(vals):
    if not vals:
        return "—"
    mean = statistics.mean(vals)
    if len(vals) > 1:
        return f"{mean:.3f} ± {statistics.stdev(vals):.3f}"
    return f"{mean:.3f}"


def main():
    results_dir = sys.argv[1] if len(sys.argv) > 1 else "results"
    data = parse(results_dir)
    if not data:
        sys.exit(f"No hay resultados en {results_dir}/")

    for n, p in CONFIGS:
        for solver in SOLVERS:
            print(f"### Config N={n}, p={p}, solver={solver}\n")
            print("Tiempo total en segundos (media ± desv. típica)\n")
            print("| Compilador | " + " | ".join(f"-{l}" for l in LEVELS) + " |")
            print("|---|" + "---|" * len(LEVELS))
            for cc in COMPILERS:
                row = [fmt(data[(cc, l, n, p, solver)]["total"]) for l in LEVELS]
                print(f"| {cc} | " + " | ".join(row) + " |")
            print()

    print("### Desglose por kernel (media, segundos)\n")
    print("| Compilador | Opt | N | p | Solver | XtX | Xty | Solve | Total | Max err | RMS err | reps |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for cc in COMPILERS:
        for lvl in LEVELS:
            for n, p in CONFIGS:
                for solver in SOLVERS:
                    d = data.get((cc, lvl, n, p, solver))
                    if not d or not d.get("total"):
                        continue
                    m = {k: statistics.mean(v) for k, v in d.items() if v}
                    print(f"| {cc} | -{lvl} | {n} | {p} | {solver} | "
                          f"{m['xtx']:.4f} | {m['xty']:.4f} | {m['solve']:.4f} | "
                          f"{m['total']:.4f} | {m['maxerr']:.2e} | {m['rmserr']:.2e} | "
                          f"{len(d['total'])} |")


if __name__ == "__main__":
    main()
