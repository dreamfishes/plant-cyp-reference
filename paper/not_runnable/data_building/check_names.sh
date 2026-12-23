#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../.."
shasum -a 256 -c data/checks/collection/SHA256SUMS
python3 -IB not_runnable/data_building/check_names.py
python3 -IB not_runnable/data_building/test_check_names.py
shasum -a 256 -c data/checks/names/SHA256SUMS
