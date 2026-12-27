#!/bin/bash
# FORECAST_M: two argon runs, one core each
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for k in q2300 qn2300; do perl -e 'alarm 3000;exec @ARGV' ./cpic14 $(python3 mk.py $k) > $k.log 2>&1 & done; wait; ../../../venv/bin/python judge_m.py
