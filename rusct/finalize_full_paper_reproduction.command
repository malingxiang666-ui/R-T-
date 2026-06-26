#!/bin/zsh
cd "$(dirname "$0")" || exit 1

LOG=paper_reproduction_full_1000x25_finalize.log
RUN_PATTERN="run_high_precision_batches.py --out-dir paper_reproduction_full_1000x25"

echo "Waiting for full paper reproduction to finish at $(date)" | tee -a "$LOG"

while pgrep -f "$RUN_PATTERN" >/dev/null; do
  completed=$(find paper_reproduction_full_1000x25 -maxdepth 2 -name tcount_results.csv 2>/dev/null | wc -l | tr -d ' ')
  echo "$(date): completed chunks: ${completed}/100" | tee -a "$LOG"
  sleep 300
done

echo "Main run finished or no longer running at $(date)" | tee -a "$LOG"
echo "Combining paper-style results..." | tee -a "$LOG"

python3 combine_paper_style_results.py \
  paper_reproduction_full_1000x25 \
  --out-dir paper_reproduction_full_paper_style \
  --min-exp 11 \
  --max-exp 35 \
  2>&1 | tee -a "$LOG"

if [ -f paper_reproduction_full_paper_style/paper_style_plot.png ]; then
  open paper_reproduction_full_paper_style/paper_style_plot.png
fi

echo "Finalize finished at $(date)" | tee -a "$LOG"
