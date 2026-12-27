#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
two(){ set -- $1; X=; [ $1 != B10 ] && X="NC=768 NI=480 NV=384"; perl -e 'alarm 590;exec @ARGV' ../../../venv/bin/python solver/r.py $1 12 tem=$2 g=$3 q=$4 nu=$5 N=$6 dt=$7 seed=1e-3 lim=560 $X >> fc2.log 2>&1; }
export -f two; tr '\n' '\0' < pts2.txt | xargs -0 -P 4 -I{} bash -c 'two "{}"'; sort -V fc2.log | cut -c1-320
