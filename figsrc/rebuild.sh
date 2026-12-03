#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/src" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for step in features importance models plot; do
  .figenv/bin/python "figsrc/$step.py"
done
.figenv/bin/python src/report.py
