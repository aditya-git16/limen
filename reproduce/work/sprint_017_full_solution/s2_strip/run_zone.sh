#!/bin/bash
# FORECAST_ZONE: a10 and a6 side by side, 4 threads each
cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1; A="side=1.5 g=2 nui=4"
r(){ caffeinate -ims perl -e 'alarm 18000;exec @ARGV' /path/to/limen/venv/bin/python pic_refl.py "$@" > $1.log 2>&1 || echo "$1 FAILED: $(tail -n 1 $1.log)"; }
r a10 10 scl 7 $A vset=-10 seed=43 & r a6 10 scl 7 $A vset=-6 seed=44 & wait; /path/to/limen/venv/bin/python judge_zone.py
