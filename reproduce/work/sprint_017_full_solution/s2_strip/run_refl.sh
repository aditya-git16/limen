#!/bin/bash
# FORECAST_REFL: f40 (exit closed) and c40 (exit open) side by side, 4 threads each = 8 cores; alarm on both
cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1; R=/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/r40_end.npz; A="side=1.5 g=2 nui=4 vset=-40 seed=11 from=$R"
echo "$(date '+%m-%d %H:%M:%S') start" >> times.log
caffeinate -ims nice -n 5 perl -e 'alarm 14000;exec @ARGV' /path/to/limen/venv/bin/python pic_refl.py f40 10 scl 6 $A refl=2 > f40.log 2>&1 & 
caffeinate -ims nice -n 5 perl -e 'alarm 6000;exec @ARGV' /path/to/limen/venv/bin/python pic_refl.py c40 10 scl 2 $A refl=0 > c40.log 2>&1 &
wait; echo "$(date '+%m-%d %H:%M:%S') end" >> times.log; shasum -a 256 f40.npz c40.npz >> times.log; tail -n 2 f40.log c40.log
