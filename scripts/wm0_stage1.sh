#!/bin/bash
# Usage: scripts/wm0_stage1.sh uma|mace   (run inside tmux; resumable: re-running skips finished phases)
cd "$(dirname "$0")/.."
set -a; source .env; set +a
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True PYTHONDONTWRITEBYTECODE=1
.venv/bin/python research/wm0/stage1_mlip.py --potential "$1" 2>&1 | grep --line-buffered -viE 'warn|dataset_list' | tee -a run_logs/wm0_stage1_$1.log
