#!/bin/bash
# blastn's -max_target_seqs on a database of many sequences: P. napi cut into 319,300 pieces of
# 500-1,500 letters (bench/search_checks/cut_pieces.py, seed 1), the 2,000 1-kb P. rapae queries.
# mmat (default and --one-batch) against blastn 2.16.0 at the default 500 for megablast and
# dc-megablast, and at other -max_target_seqs with megablast (and 50 with dc-megablast).
# MMAT_ARGS adds options to the default-mode runs (e.g. --batch-letters 150000).
#   cd bench/targets && bq -n 8 -m 16G -t 12h -J tgt_many -- $PWD/search_targets.sh BINARY OUT
set -uo pipefail
export TMPDIR=/tmp BLAST_USAGE_REPORT=false
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench; B=$H/targets
CMP=$H/search_checks/search_cmp.py; Q=$H/query/queries.fa
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
M=$1; O=$2; mkdir -p "$O"; : > "$O/times.tsv"; : > "$O/gate.txt"
T=${LSB_DJOB_NUMPROC:-8}
W=/tmp/tgt_many_${LSB_JOBID:-$$}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $(md5sum $M)" > "$O/env.txt"
timed() { local n=$1; shift; /usr/bin/time -f "$n\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" "$@"; }
D=$B/data
if [ ! -s $D/many.nsq ] && [ ! -s $D/many.00.nsq ]; then
  mkdir -p $D; zcat $G > $W/chrom.fa; python3 $H/search_checks/cut_pieces.py $W/chrom.fa $D/many.fa
  $BL/makeblastdb -in $D/many.fa -dbtype nucl -out $D/many > /dev/null
fi
cp $D/many.fa $W/many.fa
run() { # task mts
  local task=$1 mts=$2 x="${1}_$2"
  timed mmat_$x $M search --task $task ${MMAT_ARGS:-} -e 1e-10 -t $T --max-target-seqs $mts $Q $W/many.fa > $W/m.tsv
  timed blastn_$x $BL/blastn -task $task -db $D/many -query $Q -outfmt 6 -evalue 1e-10 -num_threads $T -max_target_seqs $mts > $W/b.tsv
  timed mmat1_$x $M search --task $task --one-batch -e 1e-10 -t $T --max-target-seqs $mts $Q $W/many.fa > $W/m1.tsv
  { for v in m m1; do cmp -s $W/$v.tsv $W/b.tsv && echo "GATE $x $v = blastn: identical ($(wc -l < $W/b.tsv) lines)" || echo "GATE $x $v = blastn: DIFFER"; done
    python3 $CMP $W/m.tsv $W/b.tsv $Q mmat blastn | head -8; } >> $O/gate.txt
}
run megablast 500; run dc-megablast 500
for mts in 1 5 50 2000; do run megablast $mts; done
run dc-megablast 50
echo done >> $O/env.txt
