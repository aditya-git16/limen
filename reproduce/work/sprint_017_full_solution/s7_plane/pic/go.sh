#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
one(){ set -- $1; k=${1#A}; dx=62.5; dt=5; [ $6 = 600 ] && dx=83.3333333 && dt=6.6666667; ppc=$(python3 -c "print(round(1.92*$dx))"); for i in 1 2 3; do perl -e 'alarm 3000;exec @ARGV' ../../../../venv/bin/python r1.py $1 tem=$2 g=$3 q=$4 nu=$5 dx=$dx dt=$dt ppc=$ppc end=12 seed=$((1700+k)) lim=2700 >> go.log 2>&1; grep "^$1 " go.log | tail -1 | grep -q 't 12.0 us' && break; done; }
export -f one; tr '\n' '\0' < ../pts.txt | xargs -0 -P 4 -I{} bash -c 'one "{}"'; cd ..; ../../../venv/bin/python judge_plane.py
