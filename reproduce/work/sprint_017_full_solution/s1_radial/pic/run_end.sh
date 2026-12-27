#!/bin/bash
# FORECAST_END: two chains now, the third when the first two cores of s6_morales are free (limit 8 cores in all)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; P=../../../../venv/bin/python
c(){ for i in $(seq 1 $($P goe.py $1 n)); do perl -e 'alarm 1200;exec @ARGV' $P goe.py $1 $i > E_$1$i.log 2>&1 || { echo "$1$i FAILED: $(tail -n 1 E_$1$i.log)"; break; }; done; }
c H & c B & (while [ $(pgrep -x cpic14 | wc -l) -gt 1 ]; do sleep 3; done; c S) & wait; cd ..; $P judge_end.py
