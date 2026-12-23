#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../.."
shasum -a 256 -c data/checks/collection/SHA256SUMS
shasum -a 256 -c data/checks/names/SHA256SUMS
grep '  data/named_records/' data/checks/surveys/SHA256SUMS | shasum -a 256 -c -
python3 -IB not_runnable/data_building/screen_surveys.py
python3 -IB not_runnable/data_building/grade_surveys.py
python3 -IB not_runnable/data_building/test_surveys.py
shasum -a 256 -c data/checks/surveys/SHA256SUMS
