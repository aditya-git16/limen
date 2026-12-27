#!/bin/bash
# chain.sh TAG GEO START "NU VSET PSI? ..." : continuation; each word NU:VSET:PSI(y/n)[:YIELD[:SIDE[:W]]]; the next step starts from the last state
P=../../../venv/bin/python; tag=$1; export GEO=$2; s=$3; shift 3; k=0
for q in $@; do IFS=: read nu v psi y side w <<< "$q"; k=$((k+1)); o=${tag}$k; [ "$psi" = y ] && export PSI=$s || export PSI=; export NU=$nu VSET=$v YIELD=${y:-2} SIDE=${side:-1.5}
perl -e 'alarm 90;exec @ARGV' $P solve_g.py $s ${w:-10} $o 1 ${N:-8000} tmax=${TM:-30} > logs/$o.log 2>&1; r=$(grep RESULT logs/$o.log | cut -c1-420); echo "NU $nu VSET $v PSI $psi | ${r:-$(tail -n 1 logs/$o.log)}"; case "$r" in *MET*) s=$o;; *) echo "  missed, going on only if near"; q=$(echo "$r" | sed -E "s|.*V [-0-9.]+ .([0-9.]+). N_s.*ion rms ([0-9.]+) .*|\1 \2|"); if echo "$q" | awk "{exit !(\$1<.15 && \$2<.01)}"; then s=$o; else echo "  stopped at $o"; break; fi;; esac; done
