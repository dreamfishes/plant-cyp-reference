#!/usr/bin/env bash
# Run from the repository root. Keep previous scratch results for audit.
set -euo pipefail
mkdir -p work results/development
if [[ -e work/run ]]; then
    mv work/run "work/run.previous.$(date +%Y%m%d_%H%M%S).$$"
fi
mkdir work/run
python3 methods/benchmark/make_splits.py
python3 methods/benchmark/test_bench.py
python3 methods/benchmark/extract.py
bash methods/benchmark/workstation.sh tree >work/run/tree.log 2>&1 &
tree_pid=$!
bash not_runnable/development_run/mac.sh | tee work/run/mac.log
python3 methods/benchmark/score.py --mac-only
python3 methods/benchmark/verify.py --mac-only
wait "$tree_pid"
bash methods/benchmark/workstation.sh m4
python3 methods/benchmark/score.py
python3 methods/benchmark/verify.py
