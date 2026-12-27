#!/bin/bash
# FORECAST_S2: one core, three runs in a row; alarm 600 s each
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
g(){ perl -e 'alarm 600;exec @ARGV' ../../../../venv/bin/python go.py $1 2 $2 $3 $4 $5 > $1.log 2>&1; tail -n 1 $1.log; }
g G1 .00055 81 S1 6000; g G2 .0005 82 G1 6000; g G3 .000451299 83 G2 24000; cd ..; ../../../venv/bin/python judge_s2.py
