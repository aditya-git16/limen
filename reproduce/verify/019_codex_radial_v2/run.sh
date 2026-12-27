set -euC
clang -O3 -mcpu=native radial.c -o radial
clang -O3 -mcpu=native tests.c -o tests
jobs=""
for d in 1 2; do
 for i in 1 2; do
 seed=19$((d+1))$i
 (./tests "$d" && ./tests "$d" core && ./radial "$d" "$seed") > "P$((d+1))_v2.$seed.log" 2>&1 &
 jobs="$jobs $!"
 done
done
rc=0
for j in $jobs; do wait "$j" || rc=1; done
exit "$rc"
