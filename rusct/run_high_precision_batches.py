#!/usr/bin/env python3
import argparse
import csv
import glob
import math
import os
import subprocess
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def parse_list(value):
    return [item.strip() for item in value.split(",") if item.strip()]


def run_chunk(args, chunk_index):
    chunk_dir = os.path.join(args.out_dir, f"chunk_{chunk_index:03d}")
    csv_path = os.path.join(chunk_dir, "tcount_results.csv")
    if os.path.exists(csv_path) and not args.force:
        print(f"[chunk {chunk_index}] skip existing {csv_path}", flush=True)
        return

    command = [
        "python3",
        args.sweep_script,
        "--executable",
        args.executable,
        "--samples",
        str(args.samples_per_chunk),
        "--epsilons",
        args.epsilons,
        "--seed",
        str(args.seed_start + chunk_index),
        "--workers",
        str(args.workers),
        "--timeout",
        str(args.timeout),
        "--debug-level",
        str(args.debug_level),
        "--r-search-bound",
        str(args.r_search_bound),
        "--r-random-samples",
        str(args.r_random_samples),
        "--r-delta",
        str(args.r_delta),
        "--r-max-coordinate",
        str(args.r_max_coordinate),
        "--max-sde-decompose",
        str(args.max_sde_decompose),
        "--out-dir",
        chunk_dir,
    ]
    print(f"[chunk {chunk_index}] running seed={args.seed_start + chunk_index}", flush=True)
    subprocess.run(command, check=False)


def load_rows(out_dir):
    rows = []
    for path in sorted(glob.glob(os.path.join(out_dir, "chunk_*", "tcount_results.csv"))):
        chunk = os.path.basename(os.path.dirname(path))
        with open(path, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                row["chunk"] = chunk
                row["source_csv"] = path
                rows.append(row)
    return rows


def write_combined(rows, out_dir):
    if not rows:
        return None
    path = os.path.join(out_dir, "combined_tcount_results.csv")
    fieldnames = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


def summarize_and_plot(rows, out_dir):
    means = []
    print("epsilon,success,total,mean_expected_t,mean_raw_t,mean_p", flush=True)
    for epsilon in sorted({row["epsilon"] for row in rows}, key=lambda item: float(item), reverse=True):
        group = [row for row in rows if row["epsilon"] == epsilon]
        ok = [row for row in group if row["status"] == "ok" and row.get("expected_t_count")]
        expected = [float(row["expected_t_count"]) for row in ok]
        raw = [float(row["raw_t_count"]) for row in ok if row.get("raw_t_count")]
        prob = [float(row["success_probability"]) for row in ok if row.get("success_probability")]
        if expected:
            x = math.log2(1.0 / float(epsilon))
            y = mean(expected)
            means.append((x, y, epsilon, len(ok), len(group)))
            print(
                f"{epsilon},{len(ok)},{len(group)},{y:.6g},"
                f"{mean(raw):.6g},{mean(prob):.6g}",
                flush=True,
            )
        else:
            print(f"{epsilon},0,{len(group)},,,", flush=True)

    if len(means) < 2:
        return None

    xs = np.array([item[0] for item in means], dtype=float)
    ys = np.array([item[1] for item in means], dtype=float)
    slope, intercept = np.polyfit(xs, ys, 1)
    print(f"fit_log2: expected_T = {slope:.6g} * log2(1/epsilon) + {intercept:.6g}", flush=True)
    print(f"fit_log10: expected_T = {slope / math.log10(2):.6g} * log10(1/epsilon) + {intercept:.6g}", flush=True)

    fig, ax = plt.subplots(figsize=(9, 5.6), dpi=180)
    for x, y, epsilon, ok_count, total_count in means:
        ax.scatter([x], [y], s=44, label=f"{epsilon} ({ok_count}/{total_count})")
    x_line = np.linspace(min(xs) - 1.0, max(xs) + 1.0, 200)
    ax.plot(x_line, slope * x_line + intercept, color="#b24a3b", linewidth=2.0,
            label=f"fit: y={slope:.3f}x+{intercept:.3f}")
    ax.set_xlabel("log2(1/epsilon)")
    ax.set_ylabel("Mean expected T-count")
    ax.set_title("High-precision random-angle RUS synthesis")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    path = os.path.join(out_dir, "combined_tcount_plot.png")
    fig.savefig(path)
    plt.close(fig)
    return path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default="paper_precision_more_data")
    parser.add_argument("--sweep-script", default="random_angle_tcount_sweep.py")
    parser.add_argument("--executable", default="./build-hp/rusSyn")
    parser.add_argument("--epsilons", default="1e-25,1e-30,1e-35")
    parser.add_argument("--chunks", type=int, default=3)
    parser.add_argument("--samples-per-chunk", type=int, default=10)
    parser.add_argument("--seed-start", type=int, default=50000)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=300)
    parser.add_argument("--debug-level", type=int, default=1)
    parser.add_argument("--r-search-bound", type=int, default=8)
    parser.add_argument("--r-random-samples", type=int, default=300)
    parser.add_argument("--r-delta", type=float, default=1.0)
    parser.add_argument("--r-max-coordinate", type=int, default=512)
    parser.add_argument("--max-sde-decompose", type=int, default=320)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--combine-only", action="store_true")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if not args.combine_only:
        for chunk_index in range(args.chunks):
            run_chunk(args, chunk_index)

    rows = load_rows(args.out_dir)
    combined = write_combined(rows, args.out_dir)
    plot = summarize_and_plot(rows, args.out_dir)
    if combined:
        print(f"combined_csv={combined}", flush=True)
    if plot:
        print(f"combined_plot={plot}", flush=True)


if __name__ == "__main__":
    main()
