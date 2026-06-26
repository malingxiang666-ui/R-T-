#!/usr/bin/env python3
import argparse
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_summary(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if not row.get("mean_expected_t"):
                continue
            x10 = float(row["x_log10"])
            mean_t = float(row["mean_expected_t"])
            std_t = float(row["std_expected_t"] or 0.0)
            success = int(row["success"])
            total = int(row["total"])
            rows.append({
                "epsilon": row["epsilon"],
                "x10": x10,
                "x2": float(row["x_log2"]),
                "mean_t": mean_t,
                "std_t": std_t,
                "success": success,
                "total": total,
            })
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--summary",
        default="paper_reproduction_full_paper_style/paper_style_summary.csv",
    )
    parser.add_argument(
        "--out",
        default="paper_reproduction_full_paper_style/paper_style_plot_with_paper_lines.png",
    )
    args = parser.parse_args()

    rows = load_summary(args.summary)
    if len(rows) < 2:
        raise SystemExit("Need at least two summary rows to fit/plot.")

    xs = np.array([row["x10"] for row in rows], dtype=float)
    ys = np.array([row["mean_t"] for row in rows], dtype=float)
    yerr = np.array([row["std_t"] for row in rows], dtype=float)
    slope, intercept = np.polyfit(xs, ys, 1)

    x_line = np.linspace(min(xs) - 0.5, max(xs) + 0.5, 400)

    # Paper Figure 5 text reports: 3.817 log10(1/eps)+9.2 = 1.149 log2(1/eps)+9.2.
    paper_rus = 3.817 * x_line + 9.2

    # Figure label: 3 log2(1/eps) [unitary bound].
    unitary_bound = 3.0 * (x_line * math.log2(10.0))

    # Ross/Selinger reference line used in this project. The paper plots the
    # method as a reference curve; the PDF text does not expose all point data.
    ross_selinger_ref = 3.66 * x_line + 4.0

    fig, ax = plt.subplots(figsize=(10.8, 6.4), dpi=180)

    ax.errorbar(
        xs,
        ys,
        yerr=yerr,
        fmt="o",
        markersize=4.8,
        capsize=3,
        color="#1f6f8b",
        ecolor="#9bbdca",
        linewidth=1.0,
        label="Generated RUS data: mean +/- std",
    )
    ax.plot(
        x_line,
        slope * x_line + intercept,
        color="#0b4f6c",
        linewidth=2.2,
        label=f"Generated fit: {slope:.3f} log10(1/eps) + {intercept:.2f}",
    )
    ax.plot(
        x_line,
        paper_rus,
        color="#d97904",
        linestyle="--",
        linewidth=2.2,
        label="Paper RUS fit: 3.817 log10(1/eps) + 9.2",
    )
    ax.plot(
        x_line,
        unitary_bound,
        color="#b3261e",
        linestyle=":",
        linewidth=2.4,
        label="Unitary lower bound: 3 log2(1/eps)",
    )
    ax.plot(
        x_line,
        ross_selinger_ref,
        color="#357a38",
        linestyle="-.",
        linewidth=2.0,
        label="Ross/Selinger reference",
    )

    for row in rows[::4]:
        ax.annotate(
            f'{row["epsilon"]}\n{row["success"]}/{row["total"]}',
            (row["x10"], row["mean_t"]),
            xytext=(5, -14),
            textcoords="offset points",
            fontsize=6.5,
            color="#333333",
        )

    ax.set_title("RUS Expected T-count vs Precision with Paper Reference Lines")
    ax.set_xlabel("log10(1/epsilon)")
    ax.set_ylabel("Expected T-count")
    ax.grid(True, alpha=0.25)
    ax.set_xlim(min(xs) - 0.8, max(xs) + 0.8)

    ax2 = ax.secondary_xaxis(
        "top",
        functions=(lambda x: x * math.log2(10.0), lambda x: x / math.log2(10.0)),
    )
    ax2.set_xlabel("log2(1/epsilon)")

    ax.legend(loc="upper left", fontsize=8.5)
    fig.tight_layout()

    out_dir = os.path.dirname(args.out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(args.out)
    plt.close(fig)

    print(f"output={args.out}")
    print(f"generated_fit_log10={slope:.8g},{intercept:.8g}")
    print(f"generated_fit_log2={slope * math.log10(2.0):.8g},{intercept:.8g}")


if __name__ == "__main__":
    main()
