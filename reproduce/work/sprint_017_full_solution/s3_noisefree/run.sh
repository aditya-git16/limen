#!/bin/bash
# one core, in sequence; alarm on each
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
r(){ nice -n 19 perl -e 'alarm 400;exec @ARGV' ../../../venv/bin/python solver/r.py "$@" lim=380 | tee -a runs.log; }
r G115 2 tem=5 g=1.15 nu=30 dt=.1; r G110 2 tem=5 g=1.1 nu=30 dt=.1
r E1 8 from=B0 nu=1 q=3 seed=1e-2; r E2 8 from=G115 nu=1 q=3 seed=1e-2; r E3 8 from=G110 nu=1 q=3 seed=1e-2
