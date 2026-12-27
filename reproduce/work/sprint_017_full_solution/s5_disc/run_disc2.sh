#!/bin/bash
# FORECAST_DISC, restart of run_disc.sh: only the alarm (6 h) and the wait for f40 (ended) differ. d40 and d40m, 4 threads each
cd "$(dirname "$0")"; export OMP_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; P=../../../venv/bin/python
r(){ perl -e 'alarm 21600;exec @ARGV' $P run_disc.py "$@" > $1.log 2>&1 || echo "$1 FAILED: $(tail -n 1 $1.log)"; }
r d40 5 vset=-40 seed=31 & r d40m 5 vset=-40 refl=2 seed=32 & wait; $P judge_disc.py
