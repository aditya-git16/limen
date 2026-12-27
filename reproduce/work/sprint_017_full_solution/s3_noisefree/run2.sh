#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
r(){ nice -n 19 perl -e 'alarm 200;exec @ARGV' ../../../venv/bin/python solver/r.py "$@" nu=1 q=3 rs=2 lim=180 | tee -a runs.log; }
r F1 8 from=B0 seed=1e-1; r F2 8 from=H115 seed=1e-1; r F3 8 from=H110 seed=1e-1; r F4 8 from=H110 seed=1e-2
../../../venv/bin/python judge_e2.py
