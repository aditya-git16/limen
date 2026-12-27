#!/bin/bash
# FORECAST_WALLS: three chains, one core each, after strip run a3 has ended (limit 8 cores in all)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; P=../../../../venv/bin/python
while pgrep -f "pic_refl.py a3 10" > /dev/null; do sleep 5; done
c(){ for i in $($P gow.py $1 n); do perl -e 'alarm 1300;exec @ARGV' $P gow.py $1 $i > W_$1$i.log 2>&1 || { echo "$1$i FAILED: $(tail -n 1 W_$1$i.log)"; break; }; done; }
c I & c J & c K & wait; cd ..; ../../../venv/bin/python judge_walls.py
