#!/bin/bash
# FORECAST_DISC2: one run, 4 threads
cd "$(dirname "$0")"; export OMP_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; P=../../../venv/bin/python
perl -e 'alarm 21600;exec @ARGV' $P run_disc_a.py d55 4 a=4 vset=-55 seed=33 > d55.log 2>&1 || echo "d55 FAILED: $(tail -n 1 d55.log)"; $P judge_disc2.py
