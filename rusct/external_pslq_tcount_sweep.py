#!/usr/bin/env python3
import argparse
import csv
import math
import os
import random
import re
import subprocess
from math import gcd
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpmath import mp, pslq


def primitive_relation(rel):
    values = [int(v) for v in rel]
    common = 0
    for value in values:
        common = gcd(common, abs(value))
    if common > 1:
        values = [value // common for value in values]

    for value in values:
        if value != 0:
            if value < 0:
                values = [-v for v in values]
            break
    return tuple(values)


def vector_string(rel):
    return ",".join(str(v) for v in rel)


def count_qasm_gates(path):
    counts = {"t": 0, "tdg": 0, "h": 0, "cx": 0, "s": 0, "sdg": 0, "x": 0, "z": 0}
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            token = line.strip().split(" ", 1)[0].rstrip(";")
            if token in counts:
                counts[token] += 1
    counts["raw_t_count"] = counts["t"] + counts["tdg"]
    counts["gate_count"] = sum(counts.values())
    return counts


def parse_run_metrics(output):
    metrics = {}
    patterns = {
        "real_epsilon": r"real epsilon = ([^\s]+)",
        "selected_raw_t_count": r"selected_raw_t_count = ([^\s]+)",
        "selected_success_probability": r"selected_success_probability = ([^\s]+)",
        "selected_expected_t_count": r"selected_expected_t_count = ([^\s]+)",
        "selected_r": r"Selected normalization r = ([^\n]+)",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, output)
        if match:
            metrics[key] = match.group(1)
    return metrics


def pslq_candidates(theta, args):
    seen = set()
    candidates = []
    dps_values = [int(v) for v in args.pslq_dps.split(",") if v.strip()]
    tol_exponents = [int(v) for v in args.pslq_tol_exponents.split(",") if v.strip()]
    maxcoeff_values = [10 ** k for k in range(args.min_coeff_exp, args.max_coeff_exp + 1)]

    for dps in dps_values:
        mp.dps = dps
        x = [mp.sin(mp.mpf(theta) / 2 + k * mp.pi / 4) for k in range(4)]
        for tol_exp in tol_exponents:
            tol = mp.mpf(10) ** (-tol_exp)
            for maxcoeff in maxcoeff_values:
                try:
                    rel = pslq(x, tol=tol, maxcoeff=maxcoeff, maxsteps=args.pslq_maxsteps)
                except Exception:
                    continue
                if not rel:
                    continue
                rel = primitive_relation(rel)
                if rel in seen:
                    continue
                seen.add(rel)
                candidates.append(rel)
                if len(candidates) >= args.max_pslq_candidates:
                    return candidates
    return candidates


def run_candidate(args, theta, epsilon, rel, out_file):
    command = [
        args.executable,
        "-T", f"{theta:.17g}",
        "-O", out_file,
        "-F", str(args.effort),
        "-E", epsilon,
        "-C", args.criterion,
        "-D", str(args.debug_level),
        "--pslq-vector", vector_string(rel),
        "--r-search-bound", str(args.r_search_bound),
        "--r-random-samples", str(args.r_random_samples),
        "--r-delta", str(args.r_delta),
        "--r-max-coordinate", str(args.r_max_coordinate),
        "--max-sde-decompose", str(args.max_sde_decompose),
        "--z-retry-count", "1",
        "--z-epsilon-floor", str(args.z_epsilon_floor),
    ]
    try:
        completed = subprocess.run(
            command,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=args.timeout,
        )
        return completed.returncode, completed.stdout
    except subprocess.TimeoutExpired as exc:
        output = exc.stdout or ""
        if isinstance(output, bytes):
            output = output.decode("utf-8", errors="replace")
        return 124, output


def write_csv(path, rows):
    fields = [
        "epsilon", "log10_inv_epsilon", "sample", "theta", "status", "return_code",
        "pslq_vector", "pslq_candidates_tried", "raw_t_count", "expected_t_count",
        "success_probability", "real_epsilon", "selected_r", "qasm_file",
    ]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def plot(path, rows):
    ok = [row for row in rows if row["status"] == "ok" and row["expected_t_count"]]
    if not ok:
        return False
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=160)
    epsilons = sorted({row["epsilon"] for row in ok}, key=float, reverse=True)
    for eps in epsilons:
        pts = [row for row in ok if row["epsilon"] == eps]
        ax.scatter(
            [float(row["log10_inv_epsilon"]) for row in pts],
            [float(row["expected_t_count"]) for row in pts],
            s=34,
            alpha=0.65,
            label=f"{eps} ok {len(pts)}",
        )
    mx, my = [], []
    for eps in epsilons:
        pts = [row for row in ok if row["epsilon"] == eps]
        mx.append(math.log10(1 / float(eps)))
        my.append(mean(float(row["expected_t_count"]) for row in pts))
    ax.plot(mx, my, color="black", marker="o", linewidth=2, label="mean expected T")
    xs = np.linspace(min(mx) - 0.2, max(mx) + 0.2, 100)
    ax.plot(xs, 3.817 * xs + 9.2, "--", color="#2f6f9f", label="CT.pdf random-angle fit")
    ax.plot(xs, 3 * xs / math.log10(2), "--", color="#b24a3b", label="3 log2(1/epsilon)")
    ax.set_xlabel("log10(1/epsilon)")
    ax.set_ylabel("Expected T count = raw T / p")
    ax.set_title("External Python PSLQ + C++ norm/decomposition")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return True


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", default="./build-hp/rusSyn")
    parser.add_argument("--out-dir", default="external_pslq_tcount_results")
    parser.add_argument("--epsilons", default="1e-2,1e-3")
    parser.add_argument("--samples", type=int, default=3)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--theta-min", type=float, default=0.0)
    parser.add_argument("--theta-max", type=float, default=math.pi / 2)
    parser.add_argument("--timeout", type=int, default=60)
    parser.add_argument("--effort", type=int, default=1)
    parser.add_argument("--criterion", default="t-count")
    parser.add_argument("--debug-level", type=int, default=1)
    parser.add_argument("--r-search-bound", type=int, default=6)
    parser.add_argument("--r-random-samples", type=int, default=80)
    parser.add_argument("--r-delta", type=float, default=1.0)
    parser.add_argument("--r-max-coordinate", type=int, default=32)
    parser.add_argument("--max-sde-decompose", type=int, default=30)
    parser.add_argument("--z-epsilon-floor", default="0")
    parser.add_argument("--max-pslq-candidates", type=int, default=8)
    parser.add_argument("--pslq-dps", default="50,70,90")
    parser.add_argument("--pslq-tol-exponents", default="1,2,3,4,5,6,7,8,10,12")
    parser.add_argument("--pslq-maxsteps", type=int, default=20000)
    parser.add_argument("--min-coeff-exp", type=int, default=1)
    parser.add_argument("--max-coeff-exp", type=int, default=8)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    qasm_dir = os.path.join(args.out_dir, "qasm")
    os.makedirs(qasm_dir, exist_ok=True)

    rng = random.Random(args.seed)
    epsilons = [item.strip() for item in args.epsilons.split(",") if item.strip()]
    thetas = [rng.uniform(args.theta_min, args.theta_max) for _ in range(args.samples)]
    rows = []
    total = len(epsilons) * len(thetas)
    done = 0

    for epsilon in epsilons:
        for sample_index, theta in enumerate(thetas):
            done += 1
            print(f"[{done}/{total}] epsilon={epsilon} sample={sample_index} theta={theta:.12g}", flush=True)
            candidates = pslq_candidates(theta, args)
            row = {
                "epsilon": epsilon,
                "log10_inv_epsilon": f"{math.log10(1 / float(epsilon)):.8g}",
                "sample": sample_index,
                "theta": f"{theta:.17g}",
                "status": "fail",
                "return_code": "",
                "pslq_vector": "",
                "pslq_candidates_tried": 0,
                "raw_t_count": "",
                "expected_t_count": "",
                "success_probability": "",
                "real_epsilon": "",
                "selected_r": "",
                "qasm_file": "",
            }
            for candidate_index, rel in enumerate(candidates, start=1):
                out_file = os.path.join(qasm_dir, f"eps_{epsilon}_sample_{sample_index:03d}_cand_{candidate_index:02d}.qasm".replace("-", "m"))
                return_code, output = run_candidate(args, theta, epsilon, rel, out_file)
                metrics = parse_run_metrics(output)
                row.update({
                    "return_code": return_code,
                    "pslq_vector": vector_string(rel),
                    "pslq_candidates_tried": candidate_index,
                    "real_epsilon": metrics.get("real_epsilon", row["real_epsilon"]),
                    "selected_r": metrics.get("selected_r", ""),
                    "qasm_file": out_file,
                })
                if return_code == 0 and os.path.exists(out_file) and os.path.getsize(out_file) > 0:
                    counts = count_qasm_gates(out_file)
                    row.update({
                        "status": "ok",
                        "raw_t_count": counts["raw_t_count"],
                        "expected_t_count": metrics.get("selected_expected_t_count", ""),
                        "success_probability": metrics.get("selected_success_probability", ""),
                    })
                    if not row["expected_t_count"] and row["success_probability"]:
                        row["expected_t_count"] = float(row["raw_t_count"]) / float(row["success_probability"])
                    break
            rows.append(row)

    csv_path = os.path.join(args.out_dir, "tcount_results.csv")
    png_path = os.path.join(args.out_dir, "expected_tcount_plot.png")
    write_csv(csv_path, rows)
    plotted = plot(png_path, rows)
    print(f"successes={sum(1 for row in rows if row['status'] == 'ok')}/{len(rows)}")
    print(f"csv={csv_path}")
    print(f"plot={png_path if plotted else 'not generated'}")


if __name__ == "__main__":
    main()
