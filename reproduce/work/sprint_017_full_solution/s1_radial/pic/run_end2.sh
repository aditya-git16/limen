#!/bin/bash
# FORECAST_END2: four chains, one core each
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; P=../../../../venv/bin/python
c(){ for i in $($P goe2.py $1 n); do perl -e 'alarm 1200;exec @ARGV' $P goe2.py $1 $i > E2_$1$i.log 2>&1 || { echo "$1$i FAILED: $(tail -n 1 E2_$1$i.log)"; break; }; done; }
c Sa & c Sb & c Ha & c Ba & wait; cd ..; ../../../venv/bin/python judge_end3.py
