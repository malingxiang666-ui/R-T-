#!/usr/bin/env python3
import datetime as _dt
import glob
import os
import subprocess
import sys
import time


ROOT = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = "paper_reproduction_full_1000x25"
FINAL_DIR = "paper_reproduction_full_paper_style"
LOG_PATH = os.path.join(ROOT, "auto_resume_paper_chunks.log")
PID_PATH = os.path.join(ROOT, "auto_resume_paper_chunks.pid")
TARGET_CHUNKS = 100
POLL_SECONDS = 300

EPSILONS = ",".join(f"1e-{i}" for i in range(11, 36))


def now():
    return _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(message):
    line = f"[{now()}] {message}"
    print(line, flush=True)
    with open(LOG_PATH, "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def completed_chunks():
    pattern = os.path.join(ROOT, OUT_DIR, "chunk_*", "tcount_results.csv")
    return len(glob.glob(pattern))


def process_lines():
    try:
        result = subprocess.run(
            ["ps", "-ax", "-o", "pid=,command="],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            check=False,
        )
    except Exception:
        return []
    return result.stdout.splitlines()


def active_existing_runner():
    current_pid = str(os.getpid())
    markers = [
        f"run_high_precision_batches.py --out-dir {OUT_DIR}",
        f"random_angle_tcount_sweep.py --executable ./build-hp/rusSyn",
        f"./build-hp/rusSyn",
    ]
    active = []
    for line in process_lines():
        stripped = line.strip()
        if not stripped:
            continue
        pid = stripped.split(None, 1)[0]
        if pid == current_pid:
            continue
        if "auto_resume_paper_chunks.py" in stripped:
            continue
        if any(marker in stripped for marker in markers) and OUT_DIR in stripped:
            active.append(stripped)
    return active


def run_batch_once():
    command = [
        "caffeinate",
        "-dimsu",
        "python3",
        "run_high_precision_batches.py",
        "--out-dir",
        OUT_DIR,
        "--epsilons",
        EPSILONS,
        "--chunks",
        str(TARGET_CHUNKS),
        "--samples-per-chunk",
        "10",
        "--workers",
        "2",
        "--timeout",
        "600",
    ]
    log("starting resume batch: " + " ".join(command))
    with open(os.path.join(ROOT, "auto_resume_runner_stdout.log"), "a", encoding="utf-8") as out:
        out.write(f"\n===== resume batch started {now()} =====\n")
        out.flush()
        return subprocess.run(command, cwd=ROOT, stdout=out, stderr=subprocess.STDOUT, check=False).returncode


def combine_results():
    command = [
        "python3",
        "combine_paper_style_results.py",
        OUT_DIR,
        "--out-dir",
        FINAL_DIR,
        "--min-exp",
        "11",
        "--max-exp",
        "35",
    ]
    log("combining final results: " + " ".join(command))
    with open(os.path.join(ROOT, "auto_resume_combine_stdout.log"), "a", encoding="utf-8") as out:
        out.write(f"\n===== combine started {now()} =====\n")
        out.flush()
        code = subprocess.run(command, cwd=ROOT, stdout=out, stderr=subprocess.STDOUT, check=False).returncode
    log(f"combine exit code: {code}")
    return code


def main():
    os.chdir(ROOT)
    with open(PID_PATH, "w", encoding="utf-8") as handle:
        handle.write(str(os.getpid()) + "\n")

    log("auto resume supervisor started")
    last_count = -1
    idle_cycles = 0

    while True:
        count = completed_chunks()
        if count != last_count:
            log(f"completed chunks: {count}/{TARGET_CHUNKS}")
            last_count = count
            idle_cycles = 0

        if count >= TARGET_CHUNKS:
            log("all chunks present")
            combine_results()
            log("auto resume supervisor finished")
            return 0

        active = active_existing_runner()
        if active:
            idle_cycles += 1
            if idle_cycles == 1 or idle_cycles % 3 == 0:
                log(f"existing runner detected; waiting. active_processes={len(active)}")
            time.sleep(POLL_SECONDS)
            continue

        before = completed_chunks()
        code = run_batch_once()
        after = completed_chunks()
        log(f"resume batch exit code: {code}; chunks before={before}, after={after}")
        if after <= before and after < TARGET_CHUNKS:
            log(f"no new chunk completed; sleeping {POLL_SECONDS}s before retry")
            time.sleep(POLL_SECONDS)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        log("auto resume supervisor interrupted")
        raise
