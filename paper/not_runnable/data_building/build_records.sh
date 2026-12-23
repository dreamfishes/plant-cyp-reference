#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 -IB rebuild_sequences/build_ref_v2.py
python3 -IB rebuild_sequences/test_build_ref.py
python3 -IB rebuild_sequences/test_build_ref_v2.py
shasum -a 256 -c data/checks/collection/SHA256SUMS
