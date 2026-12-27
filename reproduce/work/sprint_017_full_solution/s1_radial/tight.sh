export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for w in J K; do for g in std fine; do perl -e 'alarm 1500;exec @ARGV' ../../../venv/bin/python tight.py $w $g > tight_$w$g.txt 2>&1 & done; done; wait; tail -n 14 tight_*.txt
