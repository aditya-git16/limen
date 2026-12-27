#!/bin/bash
# noise-free forecasts, uniform start, 12 us, 4 at a time; r.py continues a run that hit its time limit
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
one(){ set -- $1; perl -e 'alarm 1500;exec @ARGV' ../../../venv/bin/python solver/r.py $1 12 tem=$2 g=$3 q=$4 nu=$5 N=$6 dt=$7 seed=1e-3 lim=1400 >> fc.log 2>&1; }
export -f one; tr '\n' '\0' < pts.txt | xargs -0 -P 4 -I{} bash -c 'one "{}"'; sort -V fc.log | cut -c1-330
