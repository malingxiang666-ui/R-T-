#!/usr/bin/env python3
import argparse
import math
import os
import re
import subprocess
from math import gcd

from mpmath import mp, pslq


def parse_angle(value):
    value = value.strip()
    if "pi" not in value:
        return mp.mpf(value)

    before, _, after = value.partition("pi")
    numerator = mp.mpf(before) if before not in ("", "+") else mp.mpf(1)
    if before == "-":
        numerator = mp.mpf(-1)

    if after.startswith("/"):
        denominator = mp.mpf(after[1:])
    elif after:
        denominator = mp.mpf(after)
    else:
        denominator = mp.mpf(1)

    return numerator * mp.pi / denominator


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


def parse_metrics(output):
    metrics = {}
    patterns = {
        "real_epsilon": r"real epsilon = ([^\s]+)",
        "denominator_exponent": r"denominator exponent = ([^\s]+)",
        "max_sde_abs2": r"max_sde_abs2 = ([^\s]+)",
        "is_unitary": r"is_unitary = ([^\s]+)",
        "det_power": r"det_power = ([^\s]+)",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, output)
        if match:
            metrics[key] = match.group(1)
    return metrics


def run_candidate(executable, theta_arg, epsilon, criterion, rel, out_dir, index, timeout):
    out_file = os.path.join(out_dir, f"candidate_{index:04d}.qasm")
    cmd = [
        executable,
        "-T",
        theta_arg,
        "-O",
        out_file,
        "-F",
        "1",
        "-E",
        epsilon,
        "-C",
        criterion,
        "--pslq-vector",
        vector_string(rel),
        "-D",
        "2",
    ]
    try:
        completed = subprocess.run(
            cmd,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=timeout,
        )
        output = completed.stdout
        return completed.returncode, output, out_file
    except subprocess.TimeoutExpired as exc:
        output = exc.stdout or ""
        if isinstance(output, bytes):
            output = output.decode("utf-8", errors="replace")
        return 124, output, out_file


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--theta", default="pi/32")
    parser.add_argument("--epsilon", default="1e-5")
    parser.add_argument("--criterion", default="t-count")
    parser.add_argument("--executable", default="./build-hp/rusSyn")
    parser.add_argument("--out-dir", default="pslq_search_results")
    parser.add_argument("--timeout", type=int, default=20)
    parser.add_argument("--max-candidates", type=int, default=80)
    parser.add_argument("--min-coeff-exp", type=int, default=3)
    parser.add_argument("--max-coeff-exp", type=int, default=14)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    seen = set()
    tested = 0
    successes = []

    dps_values = [50, 60, 70, 80, 100, 120]
    tol_exponents = [12, 16, 20, 24, 28, 32, 36, 40]
    maxcoeff_values = [10**k for k in range(args.min_coeff_exp, args.max_coeff_exp + 1)]

    print("theta,vector,max_coeff_digits,return_code,real_epsilon,denominator_exponent,max_sde_abs2,is_unitary,det_power,out_file")

    for dps in dps_values:
        mp.dps = dps
        theta = parse_angle(args.theta)
        x = [mp.sin(theta / 2 + k * mp.pi / 4) for k in range(4)]

        for tol_exp in tol_exponents:
            tol = mp.mpf(10) ** (-tol_exp)
            for maxcoeff in maxcoeff_values:
                if tested >= args.max_candidates:
                    break
                try:
                    rel = pslq(x, tol=tol, maxcoeff=maxcoeff, maxsteps=20000)
                except Exception:
                    continue
                if not rel:
                    continue

                rel = primitive_relation(rel)
                if rel in seen:
                    continue
                seen.add(rel)

                tested += 1
                returncode, output, out_file = run_candidate(
                    args.executable,
                    args.theta,
                    args.epsilon,
                    args.criterion,
                    rel,
                    args.out_dir,
                    tested,
                    args.timeout,
                )
                metrics = parse_metrics(output)
                max_digits = max(len(str(abs(v))) for v in rel)
                print(
                    f"{args.theta},{vector_string(rel)},{max_digits},{returncode},"
                    f"{metrics.get('real_epsilon', '')},"
                    f"{metrics.get('denominator_exponent', '')},"
                    f"{metrics.get('max_sde_abs2', '')},"
                    f"{metrics.get('is_unitary', '')},"
                    f"{metrics.get('det_power', '')},"
                    f"{out_file}",
                    flush=True,
                )

                if returncode == 0 and os.path.exists(out_file) and os.path.getsize(out_file) > 0:
                    successes.append((rel, out_file, metrics))

            if tested >= args.max_candidates:
                break
        if tested >= args.max_candidates:
            break

    if successes:
        print("\nSUCCESSFUL CANDIDATES")
        for rel, out_file, metrics in successes:
            print(vector_string(rel), out_file, metrics)
    else:
        print("\nNo successful candidate found in this search range.")


if __name__ == "__main__":
    main()
