#!/usr/bin/env bash
set -euo pipefail

python run_simulation.py "$@"
python plot.py
