#!/usr/bin/env bash
# Offline tests of the Python helpers in bin/ (no cluster, no data needed).
set -euo pipefail
cd "$(dirname "$0")/.."
python3 -W ignore::ResourceWarning tests/test_helpers.py
