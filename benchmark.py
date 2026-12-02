"""Two real builds: no OpenMP vs OpenMP. Same full task and file output."""

import argparse
import csv
import itertools
import math
import os
import statistics
import subprocess
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--output-root", default="benchmark_optimized")
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument(
        "--plot",
        action="store_true",
        help="Include gnuplot generation in BOTH total times",
    )
    a = p.parse_args()
    if a.threads < 1 or a.repeats < 1:
        p.error("threads/repeats must be positive")

    root = Path(__file__).resolve().parent
    os.chdir(root)
    subprocess.run(["make", "all"], check=True)

    destination = Path(a.output_root).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    samples = []

    for trial in range(a.repeats):
        # Alternate the order; never run the two applications simultaneously.
        order = ("serial", "openmp") if trial % 2 == 0 else ("openmp", "serial")
        for mode in order:
            exe = "lab1_serial" if mode == "serial" else "lab1_omp"
            out = destination / f"trial_{trial + 1}" / mode
            out.mkdir(parents=True, exist_ok=True)
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(a.threads)
            command = [str(root / exe), "--out", str(out)]
            if a.plot:
                command.append("--plot")
            with (out / "run.log").open("w") as log:
                subprocess.run(
                    command, stdout=log, stderr=subprocess.STDOUT, env=env, check=True
                )
            with (out / "timing.csv").open() as f:
                row = next(csv.DictReader(f))
            row["trial"] = trial + 1
            samples.append(row)
            print(f"Trial {trial + 1}: {row}", flush=True)

    with (destination / "all_times.csv").open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["trial", "mode", "program_seconds", "solution_for_seconds"]
        )
        writer.writeheader()
        writer.writerows(samples)

    rows: list[dict[str, str | float]] = []
    for mode in ("serial", "openmp"):
        row: dict[str, str | float] = {"mode": mode}
        for key in ("program_seconds", "solution_for_seconds"):
            row[key] = statistics.median(
                float(s[key]) for s in samples if s["mode"] == mode
            )
        rows.append(row)

    print(f"Medians of {a.repeats} runs per build:")
    with (destination / "four_times.csv").open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["mode", "program_seconds", "solution_for_seconds"]
        )
        writer.writeheader()
        writer.writerows(rows)

    print("Mode       Whole program, s     Sum of solution for blocks, s")
    for row in rows:
        print(
            f"{row['mode']:10} {float(row['program_seconds']):18.6f} "
            f"{float(row['solution_for_seconds']):29.6f}"
        )
    for key in ("program_seconds", "solution_for_seconds"):
        print(f"Speedup {key}: {float(rows[0][key]) / float(rows[1][key]):.3f}x")

    # All saved time steps and boundary nodes, not just the final vectors.
    for h in (5, 10):
        for method in ("explicit", "implicit"):
            name = f"lab1_N6_{method}_h{h}.txt"
            paths = [
                destination / f"trial_{a.repeats}" / mode / name
                for mode in ("serial", "openmp")
            ]
            maximum = 0.0
            count = 0
            with paths[0].open() as f, paths[1].open() as g:
                if next(f) != next(g):
                    raise RuntimeError("Different headers")
                for left, right in itertools.zip_longest(f, g):
                    if left is None or right is None:
                        raise RuntimeError("Different row counts")
                    x = list(map(float, left.split()))
                    y = list(map(float, right.split()))
                    if x[:3] != y[:3]:
                        raise RuntimeError("Different coordinates/time")
                    if not all(math.isfinite(t) for t in x + y):
                        raise RuntimeError("Nonfinite result")
                    maximum = max(maximum, abs(x[3] - y[3]))
                    count += 1
            print(f"{name}: {count} rows, max |serial-openmp| = {maximum:.3e} C")
            if maximum > 1e-7:
                raise RuntimeError("Numerical comparison failed")


if __name__ == "__main__":
    main()
