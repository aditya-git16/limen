#!/bin/bash
# branch ends under finer mesh, more flights, no closed-orbit fill; one core, in sequence
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
while read -r a; do echo "== $a"; nice -n 19 perl -e 'alarm 110;exec @ARGV' ../../../venv/bin/python branch.py $a cap=75 < /dev/null | tail -7; done <<'L'
2 4 Cs=17 N=450 dr=.033
2 4 Cs=17 nv=16 nl=4 npos=4
2 4 Cs=17 fill=0
1 4 Cs=9 N=450 dr=.033
1 4 Cs=9 nv=16 nl=4 npos=4
1 4 Cs=9 fill=0
L
