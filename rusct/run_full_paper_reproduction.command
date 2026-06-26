#!/bin/zsh
cd "$(dirname "$0")" || exit 1

EPS=$(python3 -c 'print(",".join(f"1e-{i}" for i in range(11,36)))')
LOG=paper_reproduction_full_1000x25.log

echo "Starting full paper-scale reproduction at $(date)" | tee -a "$LOG"
echo "Output directory: paper_reproduction_full_1000x25" | tee -a "$LOG"
echo "Precision grid: 1e-11 ... 1e-35" | tee -a "$LOG"
echo "Chunks: 100, samples per chunk: 10, total angles per epsilon: 1000" | tee -a "$LOG"
echo "Workers: 2, timeout per compile: 600 seconds" | tee -a "$LOG"

caffeinate -dimsu python3 run_high_precision_batches.py \
  --out-dir paper_reproduction_full_1000x25 \
  --epsilons "$EPS" \
  --chunks 100 \
  --samples-per-chunk 10 \
  --workers 2 \
  --timeout 600 \
  2>&1 | tee -a "$LOG"

echo "Finished at $(date)" | tee -a "$LOG"
