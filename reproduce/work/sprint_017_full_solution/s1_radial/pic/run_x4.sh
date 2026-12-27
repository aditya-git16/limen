#!/bin/bash
# FORECAST_X4: four chains, one core each; alarm 2400 s per stage
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
c(){ k=$1; shift; for i in $@; do perl -e 'alarm 2400;exec @ARGV' ../../../../venv/bin/python go4.py $k $i > X_$k$i.log 2>&1 || { echo "$k$i FAILED: $(tail -n 1 X_$k$i.log)"; break; }; done; }
c D 0 1 2 & c B 0 1 2 3 4 & c A 0 1 & c C 0 1 & wait; cd ..; ../../../venv/bin/python judge_x4.py
