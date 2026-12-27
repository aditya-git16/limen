#!/bin/bash
# FORECAST_SWITCH: a3 starts when the curved-wall chains have ended, a05 when the disc run has ended (limit 8 cores in all); 4 threads each
cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1; A="side=1.5 g=2 nui=4"
r(){ caffeinate -ims perl -e 'alarm 18000;exec @ARGV' /path/to/limen/venv/bin/python pic_refl.py "$@" > $1.log 2>&1 || echo "$1 FAILED: $(tail -n 1 $1.log)"; }
(while pgrep -f run_end3.sh > /dev/null; do sleep 5; done; r a3 10 scl 7 $A vset=-3 seed=41) &
(while pgrep -f run_disc_b.sh > /dev/null; do sleep 5; done; r a05 10 scl 7 $A vset=-0.5 seed=42) & wait; /path/to/limen/venv/bin/python judge_switch.py
