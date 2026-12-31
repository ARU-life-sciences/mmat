#!/bin/bash
# Long queries against a 1.9-Gb genome: 20 Asteraceae organelle contigs of 150-451 kb (mitochondria
# and plastids of 13 species; 5.38 Mb in all) against Arctium minus (daArcMinu1.1, which holds its
# own organelles), with one task per array index. On one node, alternating: mmat search (each query
# alone, the default), blastn on each query alone, mmat --one-batch, blastn on the whole file; the
# outputs are compared byte for byte, and query by query with search_cmp.py, and time and peak RSS
# go to OUT/TASK/times.tsv.
#   cd bench/search_checks && bq -a 1-3 -n 8 -m 32G -t 24h -J srch_long -- $PWD/long.sh BINARY QUERIES OUT
set -uo pipefail
export TMPDIR=/tmp BLAST_USAGE_REPORT=false
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench/search_checks; CMP=$D/search_cmp.py
G=/lustre/scratch122/tol/data/0/e/e/e/b/e/Arctium_minus/assembly/release/daArcMinu1.1/insdc/GCA_954870635.1.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
M=$1; Q=$2; OUT=$3
TASKS=(megablast dc-megablast blastn)
TASK=${TASKS[$((${LSB_JOBINDEX:-1} - 1))]}
T=${LSB_DJOB_NUMPROC:-8}
O=$OUT/$TASK; mkdir -p "$O"; : > "$O/times.tsv"
W=/tmp/srch_long_${LSB_JOBID:-$$}_${LSB_JOBINDEX:-0}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $TASK; $(md5sum $M)" > "$O/env.txt"
timed() { local n=$1; shift; /usr/bin/time -f "$n\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" "$@"; }
zcat $G > $W/g.fa
timed makeblastdb $BL/makeblastdb -in $W/g.fa -dbtype nucl -out $W/db > /dev/null
mmft names --quiet $Q > $W/names.txt
for n in $(cat $W/names.txt); do mmft grep --quiet -p $n $Q > $W/q_$n.fa; done
blast_alone() { for n in $(cat $W/names.txt); do
  $BL/blastn -task $TASK -db $W/db -query $W/q_$n.fa -outfmt 6 -evalue 1e-10 -num_threads $T; done; }
export -f blast_alone; export W BL TASK T
timed mmat $M search --task $TASK -e 1e-10 -t $T $Q $G > $W/m.tsv
timed blastn_alone bash -c blast_alone > $W/b_alone.tsv
timed mmat_one_batch $M search --task $TASK --one-batch -e 1e-10 -t $T $Q $G > $W/m1.tsv
timed blastn $BL/blastn -task $TASK -db $W/db -query $Q -outfmt 6 -evalue 1e-10 -num_threads $T > $W/b.tsv
{ cmp -s $W/m.tsv $W/b_alone.tsv && echo "mmat = blastn, each query alone: identical ($(wc -l < $W/m.tsv) lines)" \
    || echo "mmat = blastn, each query alone: DIFFER ($(wc -l < $W/m.tsv) and $(wc -l < $W/b_alone.tsv) lines)"
  cmp -s $W/m1.tsv $W/b.tsv && echo "mmat --one-batch = blastn, whole file: identical ($(wc -l < $W/m1.tsv) lines)" \
    || echo "mmat --one-batch = blastn, whole file: DIFFER ($(wc -l < $W/m1.tsv) and $(wc -l < $W/b.tsv) lines)"
  python3 $CMP $W/m.tsv $W/b_alone.tsv $Q mmat blastn_alone --lines $O/alone_lines.tsv
  python3 $CMP $W/m1.tsv $W/b.tsv $Q mmat_one_batch blastn --lines $O/batch_lines.tsv; } > $O/gate.txt
for f in m b_alone m1 b; do zstd -q -19 -T$T $W/$f.tsv -o $O/$f.tsv.zst; done
echo done >> $O/env.txt
