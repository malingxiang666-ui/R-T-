#!/usr/bin/env python3
import argparse
import csv
import glob
import math
import os
from statistics import mean, stdev

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def collect_csvs(inputs):
    paths = []
    for item in inputs:
        if os.path.isdir(item):
            paths.extend(glob.glob(os.path.join(item, "**", "tcount_results.csv"), recursive=True))
            paths.extend(glob.glob(os.path.join(item, "**", "combined_tcount_results.csv"), recursive=True))
        else:
            paths.extend(glob.glob(item))
    return sorted(set(paths))


def epsilon_exponent(epsilon):
    value = float(epsilon)
    exponent = round(-math.log10(value))
    if abs(value - 10.0 ** (-exponent)) > value * 1e-8:
        return None
    return exponent


def load_rows(paths, min_exp, max_exp):
    rows = []
    seen = set()
    for path in paths:
        with open(path, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                exponent = epsilon_exponent(row["epsilon"])
                if exponent is None or exponent < min_exp or exponent > max_exp:
                    continue
                key = (
                    row.get("epsilon", ""),
                    row.get("theta", ""),
                    row.get("sample", ""),
                    row.get("qasm_file", ""),
                )
                if key in seen:
                    continue
                seen.add(key)
                row["source_csv"] = path
                row["epsilon_exponent"] = str(exponent)
                rows.append(row)
    return rows


def write_combined(rows, path):
    if not rows:
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fieldnames = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows):
    table = []
    for exponent in sorted({int(row["epsilon_exponent"]) for row in rows}):
        group = [row for row in rows if int(row["epsilon_exponent"]) == exponent]
        ok = [row for row in group if row["status"] == "ok" and row.get("expected_t_count")]
        expected = [float(row["expected_t_count"]) for row in ok]
        raw = [float(row["raw_t_count"]) for row in ok if row.get("raw_t_count")]
        prob = [float(row["success_probability"]) for row in ok if row.get("success_probability")]
        table.append({
            "epsilon": f"1e-{exponent}",
            "x_log10": exponent,
            "x_log2": exponent * math.log2(10.0),
            "success": len(ok),
            "total": len(group),
            "mean_expected_t": mean(expected) if expected else None,
            "std_expected_t": stdev(expected) if len(expected) > 1 else 0.0 if expected else None,
            "mean_raw_t": mean(raw) if raw else None,
            "mean_success_probability": mean(prob) if prob else None,
        })
    return table


def write_summary(table, path):
    fieldnames = [
        "epsilon",
        "x_log10",
        "x_log2",
        "success",
        "total",
        "mean_expected_t",
        "std_expected_t",
        "mean_raw_t",
        "mean_success_probability",
    ]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(table)


def plot(table, path):
    points = [row for row in table if row["mean_expected_t"] is not None]
    if len(points) < 2:
        return None
    xs = np.array([row["x_log10"] for row in points], dtype=float)
    ys = np.array([row["mean_expected_t"] for row in points], dtype=float)
    yerr = np.array([row["std_expected_t"] or 0.0 for row in points], dtype=float)
    slope, intercept = np.polyfit(xs, ys, 1)

    fig, ax = plt.subplots(figsize=(9.5, 5.8), dpi=180)
    labels = [f'{row["epsilon"]} ({row["success"]}/{row["total"]})' for row in points]
    ax.errorbar(xs, ys, yerr=yerr, fmt="o", capsize=3, markersize=4.5,
                color="#2d5f73", ecolor="#8fb2bf", label="this project mean +/- std")

    x_line = np.linspace(min(xs) - 0.5, max(xs) + 0.5, 300)
    ax.plot(x_line, slope * x_line + intercept, color="#b24a3b", linewidth=2.0,
            label=f"fit: {slope:.3f} log10(1/eps)+{intercept:.3f}")
    ax.plot(x_line, 3.817 * x_line + 9.2, linestyle="--", color="#555555",
            linewidth=1.6, label="paper: 3.817 log10(1/eps)+9.2")

    for x, y, label in zip(xs, ys, labels):
        ax.annotate(label, (x, y), xytext=(4, 5), textcoords="offset points", fontsize=6)

    ax.set_xlabel("log10(1/epsilon)")
    ax.set_ylabel("Expected T-count")
    ax.set_title("Paper-style random-angle RUS synthesis statistics")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return slope, intercept


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs", nargs="+")
    parser.add_argument("--out-dir", default="paper_style_combined")
    parser.add_argument("--min-exp", type=int, default=11)
    parser.add_argument("--max-exp", type=int, default=35)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    paths = collect_csvs(args.inputs)
    rows = load_rows(paths, args.min_exp, args.max_exp)
    combined_path = os.path.join(args.out_dir, "paper_style_combined_rows.csv")
    summary_path = os.path.join(args.out_dir, "paper_style_summary.csv")
    plot_path = os.path.join(args.out_dir, "paper_style_plot.png")
    write_combined(rows, combined_path)
    table = summarize(rows)
    write_summary(table, summary_path)
    fit = plot(table, plot_path)

    print("epsilon,success,total,mean_expected_t,std_expected_t")
    for row in table:
        mean_value = "" if row["mean_expected_t"] is None else f'{row["mean_expected_t"]:.6g}'
        std_value = "" if row["std_expected_t"] is None else f'{row["std_expected_t"]:.6g}'
        print(f'{row["epsilon"]},{row["success"]},{row["total"]},{mean_value},{std_value}')
    if fit:
        slope, intercept = fit
        print(f"fit_log10: expected_T = {slope:.6g} * log10(1/epsilon) + {intercept:.6g}")
        print(f"fit_log2: expected_T = {slope * math.log10(2):.6g} * log2(1/epsilon) + {intercept:.6g}")
    print(f"combined_csv={combined_path}")
    print(f"summary_csv={summary_path}")
    print(f"plot={plot_path}")


if __name__ == "__main__":
    main()
