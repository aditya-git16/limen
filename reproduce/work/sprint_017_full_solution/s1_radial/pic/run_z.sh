#!/bin/bash
# FORECAST_Z: twelve runs, one core each; two workers now, two more when the cpic14 pilots of s6_morales are done (limit 8 cores in all)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; mkdir -p claimZ
w(){ for n in ZA2 ZD2 ZG2 ZH ZA0 ZD0 ZG0 ZH0 ZA1 ZD1 ZG1 ZC; do mkdir claimZ/$n 2>/dev/null || continue; perl -e 'alarm 2400;exec @ARGV' ../../../../venv/bin/python goz.py $n > Z_$n.log 2>&1 || echo "$n FAILED: $(tail -n 1 Z_$n.log)"; done; }
w & w & (while pgrep -x cpic14 > /dev/null; do sleep 3; done; w & w & wait) & wait; cd ..; ../../../venv/bin/python judge_z.py
