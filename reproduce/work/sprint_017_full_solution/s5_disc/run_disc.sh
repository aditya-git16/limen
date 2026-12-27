#!/bin/bash
# FORECAST_DISC: d40 now, d40m when the strip run f40 has ended; 4 cores each; alarm 3 h
cd "$(dirname "$0")"; export OMP_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; P=../../../venv/bin/python
r(){ perl -e 'alarm 10800;exec @ARGV' $P run_disc.py "$@" > $1.log 2>&1 || echo "$1 FAILED: $(tail -n 1 $1.log)"; }
r d40 5 vset=-40 seed=31 & (while pgrep -f "pic_refl.py f40" > /dev/null; do sleep 3; done; r d40m 5 vset=-40 refl=2 seed=32) & wait; $P judge_disc.py
