#!/bin/bash
# mmat search against blastn -task TASK (from the environment: dc-megablast unless TASK says blastn or
# blastn-short), on one node: the 2,000 1-kb pieces of P. rapae
# (made by the scoping baselines, bench/query/queries.fa) searched in P. napi ilPieNapi1.2.
# Times mmat REPS times (reading the gzipped genome, as a user would) and blastn once (with
# makeblastdb, on the decompressed genome in node-local /tmp, as the baseline did), then compares
# the outputs with compare_search.py. Submit from the Lustre bench directory:
#   bq -n 8 -m 24G -t 2h -J mmat_search -- /software/team301/mmat/bench/search.sh BINARY [REPS] [blast]
# BINARY is a frozen copy of target/release/mmat; give 'blast' to rerun blastn (else reuse
# query/blastn_dcmega.out, or query/blastn_TASK.out for another task, and time only mmat). With REF=OTHER_BINARY in the environment, OTHER_BINARY
# is timed too, before BINARY in each round (ref.N in times.tsv), and its output compared with
# BINARY's (ref_vs_mmat in compare.tsv). MMAT_ARGS (and REF_ARGS for REF) add options to mmat search:
# MMAT_ARGS=--one-batch searches the pieces as blastn's whole-file run does, one batch, for the
# byte-for-byte comparison; by default mmat searches each piece as blastn does a file of one query.
set -uo pipefail
export TMPDIR=/tmp
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
Q=$H/query
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
HERE=$(cd "$(dirname "$0")" && pwd)
M=$1; R=${2:-3}; RUN_BLAST=${3:-}; TASK=${TASK:-dc-megablast}
T=${LSB_DJOB_NUMPROC:-8}
O=$H/search/${LSB_JOBID:-local}; mkdir -p $O
W=/tmp/mmat_search_${LSB_JOBID:-$$}; mkdir -p $W; trap 'rm -rf $W' EXIT
{
  echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T"
  echo "mmat $M ($($M --version)); blastn $($BL/blastn -version | head -1)"
} > $O/env.txt

# timed NAME cmd... > out: one line of wall, CPU and peak memory to times.tsv (and stderr; never
# stdout, which is the command's output)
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

REF=${REF:-}
for r in $(seq $R); do
  [ -n "$REF" ] && timed ref.$r $REF search --task $TASK -e 1e-10 ${REF_ARGS:-} -t $T $Q/queries.fa $G > $W/ref.out
  timed mmat.$r $M search --task $TASK -e 1e-10 ${MMAT_ARGS:-} -t $T $Q/queries.fa $G > $W/mmat.out
done
[ -n "$REF" ] && echo "ref $REF ($($REF --version))" >> $O/env.txt
B=$Q/blastn_$TASK.out
[ $TASK = dc-megablast ] && B=$Q/blastn_dcmega.out
if [ "$RUN_BLAST" = blast ]; then
  zcat $G > $W/B.fa
  timed makeblastdb $BL/makeblastdb -in $W/B.fa -dbtype nucl -out $W/Bdb > /dev/null
  cp $Q/queries.fa $W/q.fa
  timed blastn $BL/blastn -task $TASK -db $W/Bdb -query $W/q.fa -outfmt 6 -evalue 1e-10 \
    -num_threads $T > $W/blast.out
  cmp -s $W/blast.out $B && echo "blastn rerun: identical to $B" >> $O/env.txt \
    || echo "blastn rerun: DIFFERS from $B" >> $O/env.txt
  B=$W/blast.out
fi
if cmp -s $W/mmat.out $B; then
  echo -e "byte_identical\tyes" > $O/compare.tsv
else
  echo -e "byte_identical\tno" > $O/compare.tsv
  cp $W/mmat.out $O/mmat.out   # kept to look into the differences
fi
python3 -I $HERE/compare_search.py $W/mmat.out $B $Q/queries.fa >> $O/compare.tsv 2> $O/differences.txt
if [ -n "$REF" ]; then
  cmp -s $W/ref.out $W/mmat.out && echo -e "ref_vs_mmat\tidentical" >> $O/compare.tsv \
    || echo -e "ref_vs_mmat\tdiffer" >> $O/compare.tsv
fi
cat $O/compare.tsv
