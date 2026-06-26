#!/bin/zsh
cd "$(dirname "$0")" || exit 1

echo "Starting RUS paper chunk auto-resume supervisor..."
echo "Working directory: $(pwd)"
echo "Log: auto_resume_paper_chunks.log"
echo

python3 auto_resume_paper_chunks.py

echo
echo "Supervisor exited. Press Enter to close this window."
read _
