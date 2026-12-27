#!/bin/bash
# FORECAST_F: four loops, one core each, stages in a row; alarm 700 s per stage; a loop stops at the first failure
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for k in A B C D; do ( for s in h g U m L E W; do perl -e 'alarm 700;exec @ARGV' ../../../../venv/bin/python go2.py $k $s > F_$k$s.log 2>&1 || { echo "$k$s FAILED: $(tail -n 1 F_$k$s.log)"; break; }; done ) & done; wait; cd ..; ../../../venv/bin/python judge_f.py
