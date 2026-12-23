#!/usr/bin/env bash
set -euo pipefail
python3 methods/benchmark/fragments.py
for method in M2 M3 M1; do
  for fold in Stu Ppa Smo Atr Osa Bdi Nnu Ath Cpa Ptr; do
    echo "$method $fold"
  done
done | xargs -n 2 -P 7 python3 methods/benchmark/search.py
