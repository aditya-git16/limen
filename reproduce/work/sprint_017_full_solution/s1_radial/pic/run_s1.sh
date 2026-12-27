#!/bin/bash
# FORECAST_S1: three runs side by side, one core each; alarm 1700 s
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for a in "S1 2 .000645704 71" "S2 2 .000451299 72" "S3 2 .000260365 73"; do set -- $a; perl -e 'alarm 1700;exec @ARGV' ../../../../venv/bin/python go.py $1 $2 $3 $4 M2_C27 24000 > $1.log 2>&1 & done; wait; tail -n 2 S1.log S2.log S3.log
