#!/bin/bash
# mmat place on the 2,000 1-kb pieces of P. rapae in P. napi ilPieNapi1.2, timed at each candidate
# count given (-k), each compared with blastn -task dc-megablast's best hit per piece
# (query/blastn_dcmega.out) by compare_place.py. Submit from the Lustre bench directory:
#   bq -n 8 -m 8G -t 1h -J mmat_place -- /software/team301/mmat/bench/place.sh BINARY "1 4 16"
# BINARY is a frozen copy of target/release/mmat.
set -uo pipefail
export TMPDIR=/tmp
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
Q=$H/query
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
HERE=$(cd "$(dirname "$0")" && pwd)
M=$1; KS=${2:-4}
T=${LSB_DJOB_NUMPROC:-8}
O=$H/place/${LSB_JOBID:-local}; mkdir -p $O
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; mmat $M ($($M --version))" > $O/env.txt

# timed NAME cmd... > out: one line of wall, CPU and peak memory to times.tsv (and stderr)
timed() {
  local name=$1; shift
  /usr/bin/time -v -o $O/$name.time "$@"
  local rc=$?
  local wall cpu mem
  wall=$(rg -o 'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (.*)' -r '$1' $O/$name.time)
  cpu=$(awk -F': ' '/User time|System time/ {s+=$2} END {printf "%.0f", s}' $O/$name.time)
  mem=$(awk -F': ' '/Maximum resident/ {printf "%.2f", $2/1048576}' $O/$name.time)
  echo -e "$name\texit $rc\twall $wall\tcpu_s $cpu\tmaxrss_GB $mem" | tee -a $O/times.tsv >&2
}

for k in $KS; do
  timed place.k$k $M place -e 1e-10 -k $k -t $T $Q/queries.fa $G > $O/place.k$k.tsv
  python3 -I $HERE/compare_place.py $O/place.k$k.tsv $Q/blastn_dcmega.out > $O/compare.k$k.tsv 2> $O/differences.k$k.txt
  echo "== k $k"; cat $O/compare.k$k.tsv
done
