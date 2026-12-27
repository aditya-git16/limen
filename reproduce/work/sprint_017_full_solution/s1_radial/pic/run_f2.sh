#!/bin/bash
# FORECAST_F2: four chains, one core each; alarm 2400 s per stage
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
c(){ k=$1; shift; for i in "$@"; do perl -e 'alarm 2400;exec @ARGV' ../../../../venv/bin/python go5.py $k $i > Y_$k$i.log 2>&1 || { echo "$k$i FAILED: $(tail -n 1 Y_$k$i.log)"; break; }; done; }
c A 0 1 2 3 4 5 6 & c D 0 1 2 3 4 5 6 7 & (c G 0 1 2 3 4 5 6 7) & (c H 0 1 2 3 4 5 6; c HW 0 1; c GW 0 1) & wait; cd ..; ../../../venv/bin/python judge_f2.py
