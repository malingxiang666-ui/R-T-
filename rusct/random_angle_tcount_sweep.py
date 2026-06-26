#!/usr/bin/env python3
import argparse
import csv
import math
import os
import random
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def parse_epsilon_list(value):
    return [item.strip() for item in value.split(",") if item.strip()]


def epsilon_to_float(value):
    return float(value)


def count_qasm_gates(path):
    counts = {
        "t": 0,
        "tdg": 0,
        "h": 0,
        "cx": 0,
        "s": 0,
        "sdg": 0,
        "x": 0,
        "z": 0,
    }
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            token = line.strip().split(" ", 1)[0].rstrip(";")
            if token in counts:
                counts[token] += 1

    counts["t_count"] = counts["t"] + counts["tdg"]
    counts["gate_count"] = sum(counts[key] for key in ("t", "tdg", "h", "cx", "s", "sdg", "x", "z"))
    return counts


def parse_run_metrics(output):
    metrics = {}
    patterns = {
        "real_epsilon": r"real epsilon = ([^\s]+)",
        "best_denominator_exponent": r"Best normalized candidates:\s*\n\s*r = [^\n]*denominator exponent = ([^,\s]+)",
        "best_max_sde_abs2": r"Best normalized candidates:\s*\n\s*r = [^\n]*max_sde_abs2 = ([^,\s]+)",
        "selected_raw_t_count": r"selected_raw_t_count = ([^\s]+)",
        "selected_success_probability": r"selected_success_probability = ([^\s]+)",
        "selected_expected_t_count": r"selected_expected_t_count = ([^\s]+)",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, output)
        if match:
            metrics[key] = match.group(1)
    return metrics


def run_one(args, theta, epsilon, out_file):
    command = [
        args.executable,
        "-T",
        f"{theta:.17g}",
        "-O",
        out_file,
        "-F",
        str(args.effort),
        "-E",
        epsilon,
        "-C",
        args.criterion,
        "-D",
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
        "--z-epsilon-floor",
        str(args.z_epsilon_floor),
    ]

    try:
        completed = subprocess.run(
            command,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=args.timeout,
        )
        output = completed.stdout
        return completed.returncode, output
    except subprocess.TimeoutExpired as exc:
        output = exc.stdout or ""
        if isinstance(output, bytes):
            output = output.decode("utf-8", errors="replace")
        return 124, output


def run_task(args, epsilon, theta, sample_index, qasm_dir):
    log10_inv = math.log10(1.0 / epsilon_to_float(epsilon))
    epsilon_tag = epsilon.replace("-", "m").replace(".", "p")
    out_file = os.path.join(qasm_dir, f"eps_{epsilon_tag}_sample_{sample_index:03d}.qasm")
    return_code, output = run_one(args, theta, epsilon, out_file)
    metrics = parse_run_metrics(output)

    row = {
        "epsilon": epsilon,
        "log10_inv_epsilon": f"{log10_inv:.8g}",
        "sample": sample_index,
        "theta": f"{theta:.17g}",
        "status": "fail",
        "return_code": return_code,
        "raw_t_count": "",
        "expected_t_count": "",
        "success_probability": "",
        "t": "",
        "tdg": "",
        "h": "",
        "cx": "",
        "gate_count": "",
        "real_epsilon": metrics.get("real_epsilon", ""),
        "best_denominator_exponent": metrics.get("best_denominator_exponent", ""),
        "best_max_sde_abs2": metrics.get("best_max_sde_abs2", ""),
        "qasm_file": out_file,
    }

    if return_code == 0 and os.path.exists(out_file) and os.path.getsize(out_file) > 0:
        counts = count_qasm_gates(out_file)
        row.update({
            "raw_t_count": counts["t_count"],
            "expected_t_count": metrics.get("selected_expected_t_count", ""),
            "success_probability": metrics.get("selected_success_probability", ""),
            "t": counts["t"],
            "tdg": counts["tdg"],
            "h": counts["h"],
            "cx": counts["cx"],
            "gate_count": counts["gate_count"],
        })
        if not row["expected_t_count"] and row["success_probability"]:
            row["expected_t_count"] = float(counts["t_count"]) / float(row["success_probability"])
        row["status"] = "ok"

    return row


def write_rows(csv_path, rows):
    fieldnames = [
        "epsilon",
        "log10_inv_epsilon",
        "sample",
        "theta",
        "status",
        "return_code",
        "raw_t_count",
        "expected_t_count",
        "success_probability",
        "t",
        "tdg",
        "h",
        "cx",
        "gate_count",
        "real_epsilon",
        "best_denominator_exponent",
        "best_max_sde_abs2",
        "qasm_file",
    ]
    with open(csv_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def plot_results(rows, png_path):
    success_rows = [row for row in rows if row["status"] == "ok"]
    if not success_rows:
        return False

    epsilons = sorted({row["epsilon"] for row in success_rows}, key=epsilon_to_float, reverse=True)
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=160)

    for epsilon in epsilons:
        points = [row for row in success_rows if row["epsilon"] == epsilon]
        x = [float(row["log10_inv_epsilon"]) for row in points]
        y = [float(row["expected_t_count"]) for row in points]
        ax.scatter(x, y, alpha=0.55, s=28, label=f"{epsilon} samples")

    mean_x = []
    mean_y = []
    for epsilon in epsilons:
        points = [row for row in success_rows if row["epsilon"] == epsilon]
        mean_x.append(math.log10(1.0 / epsilon_to_float(epsilon)))
        mean_y.append(mean(float(row["expected_t_count"]) for row in points))

    ax.plot(mean_x, mean_y, color="black", linewidth=2.0, marker="o", label="mean expected T-count")

    x_min = min(mean_x)
    x_max = max(mean_x)
    x_line = np.linspace(max(0, x_min - 0.2), x_max + 0.2, 100)
    ax.plot(x_line, 3.0 * x_line / math.log10(2), linestyle="--", color="#b24a3b", label="3 log2(1/epsilon)")

    ax.set_xlabel("log10(1/epsilon)")
    ax.set_ylabel("Expected T count")
    ax.set_title("Random-angle RUS synthesis expected T count")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(png_path)
    plt.close(fig)
    return True


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", default="./build-hp/rusSyn")
    parser.add_argument("--out-dir", default="random_angle_tcount_results")
    parser.add_argument("--epsilons", default="1e-1,1e-2,1e-3")
    parser.add_argument("--samples", type=int, default=5)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--theta-min", type=float, default=0.0)
    parser.add_argument("--theta-max", type=float, default=math.pi / 2)
    parser.add_argument("--timeout", type=int, default=45)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--effort", type=int, default=1)
    parser.add_argument("--criterion", default="t-count")
    parser.add_argument("--debug-level", type=int, default=1)
    parser.add_argument("--r-search-bound", type=int, default=6)
    parser.add_argument("--r-random-samples", type=int, default=80)
    parser.add_argument("--r-delta", type=float, default=1.0)
    parser.add_argument("--r-max-coordinate", type=int, default=32)
    parser.add_argument("--max-sde-decompose", type=int, default=30)
    parser.add_argument("--z-epsilon-floor", default="1e-3")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    qasm_dir = os.path.join(args.out_dir, "qasm")
    os.makedirs(qasm_dir, exist_ok=True)

    rng = random.Random(args.seed)
    epsilons = parse_epsilon_list(args.epsilons)
    thetas = [rng.uniform(args.theta_min, args.theta_max) for _ in range(args.samples)]
    tasks = [(epsilon, theta, sample_index) for epsilon in epsilons for sample_index, theta in enumerate(thetas)]
    rows = []
    total = len(tasks)
    if args.workers <= 1:
        for done, (epsilon, theta, sample_index) in enumerate(tasks, start=1):
            print(f"[{done}/{total}] epsilon={epsilon} sample={sample_index} theta={theta:.12g}", flush=True)
            rows.append(run_task(args, epsilon, theta, sample_index, qasm_dir))
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            future_to_task = {
                executor.submit(run_task, args, epsilon, theta, sample_index, qasm_dir): (epsilon, theta, sample_index)
                for epsilon, theta, sample_index in tasks
            }
            for done, future in enumerate(as_completed(future_to_task), start=1):
                epsilon, theta, sample_index = future_to_task[future]
                print(f"[{done}/{total}] done epsilon={epsilon} sample={sample_index} theta={theta:.12g}", flush=True)
                rows.append(future.result())

        rows.sort(key=lambda row: (epsilon_to_float(row["epsilon"]), int(row["sample"])))

    csv_path = os.path.join(args.out_dir, "tcount_results.csv")
    png_path = os.path.join(args.out_dir, "tcount_plot.png")
    write_rows(csv_path, rows)
    plotted = plot_results(rows, png_path)

    ok_count = sum(1 for row in rows if row["status"] == "ok")
    print(f"successes={ok_count}/{len(rows)}")
    print(f"csv={csv_path}")
    if plotted:
        print(f"plot={png_path}")
    else:
        print("plot=not generated, no successful rows")


if __name__ == "__main__":
    main()
