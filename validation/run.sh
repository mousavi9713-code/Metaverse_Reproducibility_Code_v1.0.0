#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p logs raw
Rscript point.R >logs/point.log 2>&1
python compare.py >logs/compare.log
Rscript bootstrap.R >logs/bootstrap.log 2>&1
Rscript diagnostic.R >logs/diagnostic.log 2>&1
python -B diagnostic.py >>logs/diagnostic.log 2>&1
python audit.py >logs/audit.log 2>&1
python figure_s2.py >logs/report.log 2>&1
cat logs/audit.log
