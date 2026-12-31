#!/bin/bash
# Gate for the search checks (branch search-checks: BLAST's DUST, dc-megablast's approximate
# ungapped extension): the new build against main, each query alone (the default) and with
# --one-batch, on the benchmark sets; --dust-union against the default; where new and main differ,
# blastn 2.16.0 on those queries alone (and on the whole file for pieces, stored, and mixed).
# Array index -> set:task; index 11 runs the mixed set against FR997696.1 alone with blastn's task.
#   cd bench/search_checks && bq -a 1-11 -n 8 -m 16G -t 12h -J srch_gate -- $PWD/gate.sh
set -uo pipefail
export TMPDIR=/tmp BLAST_USAGE_REPORT=false
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
D=$H/search_checks; CMP=$D/search_cmp.py
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
NEW=$D/bin/mmat-sd3; OLD=$D/bin/mmat-main
COMBOS=(pieces:blastn pieces:megablast pieces:dc-megablast tiles:blastn tiles:megablast tiles:dc-megablast
  tiles:blastn-short mixed:blastn mixed:megablast mixed:dc-megablast probe:blastn)
C=${COMBOS[$((${LSB_JOBINDEX:-1} - 1))]}; SET=${C%%:*}; TASK=${C#*:}
case $SET in pieces) Q=$H/query/queries.fa ;; tiles) Q=$H/alone/tiles.fa ;; mixed|probe) Q=$H/alone/mixed.fa ;; esac
case $TASK in blastn) STORED=$H/query/blastn_blastn.out ;; megablast) STORED=$H/query/blastn_megablast.out ;;
  dc-megablast) STORED=$H/query/blastn_dcmega.out ;; *) STORED= ;; esac
T=${LSB_DJOB_NUMPROC:-8}
O=$D/gate/${SET}_$TASK; mkdir -p "$O"; : > "$O/times.tsv"
W=/tmp/srch_gate_${LSB_JOBID:-$$}_${LSB_JOBINDEX:-0}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $SET $TASK" > "$O/env.txt"
md5sum $NEW $OLD >> "$O/env.txt"
timed() { local n=$1; shift; /usr/bin/time -f "$n\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" "$@"; }
same() { cmp -s "$W/$1.tsv" "$W/$2.tsv" && echo "$3: identical ($(wc -l < "$W/$1.tsv") lines)" || echo "$3: DIFFER"; }

if [ $SET = probe ]; then
  # mixed's one extra --one-batch line with blastn's task (m085 at FR997696.1:3717166-3717273):
  # is it there against that chromosome alone?
  mmft extract --quiet $G FR997696.1 > $W/c.fa
  $BL/makeblastdb -in $W/c.fa -dbtype nucl -out $W/cdb > /dev/null
  timed blastn $BL/blastn -task $TASK -db $W/cdb -query $Q -outfmt 6 -evalue 1e-10 -num_threads $T > $W/b.tsv
  timed new1 $NEW search --task $TASK --one-batch -e 1e-10 -t $T $Q $W/c.fa > $W/n1.tsv
  timed new $NEW search --task $TASK -e 1e-10 -t $T $Q $W/c.fa > $W/n.tsv
  { same n1 b "--one-batch = blastn (whole file)"
    python3 $CMP $W/n1.tsv $W/b.tsv $Q one_batch blastn
    echo "m085 line in one_batch: $(rg -c '^m085\t.*\t3717166\t' $W/n1.tsv || echo 0)"
    echo "m085 line in blastn: $(rg -c '^m085\t.*\t3717166\t' $W/b.tsv || echo 0)"; } > $O/gate.txt
  echo done >> $O/env.txt; exit 0
fi

timed old $OLD search --task $TASK -e 1e-10 -t $T $Q $G > $W/old.tsv
timed new $NEW search --task $TASK -e 1e-10 -t $T $Q $G > $W/new.tsv
timed old1 $OLD search --task $TASK --one-batch -e 1e-10 -t $T $Q $G > $W/old1.tsv
timed new1 $NEW search --task $TASK --one-batch -e 1e-10 -t $T $Q $G > $W/new1.tsv
timed new_bd $NEW search --task $TASK --dust-union -e 1e-10 -t $T $Q $G > $W/new_bd.tsv
{ same new old "GATE new = main, each query alone"
  same new1 old1 "GATE new = main, --one-batch"
  same new_bd new "GATE --dust-union = default"; } > $O/gate.txt
python3 $CMP $W/old.tsv $W/new.tsv $Q main new --diff $O/diff_queries.txt --lines $O/main_vs_new_lines.tsv > $O/main_vs_new.txt
python3 $CMP $W/old1.tsv $W/new1.tsv $Q main_one_batch new_one_batch --diff $O/diff_queries1.txt --lines $O/main_vs_new_lines1.tsv > $O/main_vs_new1.txt
python3 $CMP $W/new.tsv $W/new_bd.tsv $Q new new_dust_union > $O/new_vs_dust_union.txt
if [ $SET = pieces ] && [ -n "$STORED" ]; then
  python3 $CMP $W/new1.tsv $STORED $Q new_one_batch blastn_batch > $O/new1_vs_blastn_batch.txt
  python3 $CMP $W/old1.tsv $STORED $Q main_one_batch blastn_batch > $O/main1_vs_blastn_batch.txt
fi
if [ $SET = mixed ] || [ -s $O/diff_queries.txt ] || [ -s $O/diff_queries1.txt ]; then
  zcat $G > $W/B.fa
  $BL/makeblastdb -in $W/B.fa -dbtype nucl -out $W/Bdb > /dev/null
fi
if [ $SET = mixed ]; then
  timed blastn_batch $BL/blastn -task $TASK -db $W/Bdb -query $Q -outfmt 6 -evalue 1e-10 -num_threads $T > $W/blast_batch.tsv
  python3 $CMP $W/new1.tsv $W/blast_batch.tsv $Q new_one_batch blastn_batch > $O/new1_vs_blastn_batch.txt
  python3 $CMP $W/old1.tsv $W/blast_batch.tsv $Q main_one_batch blastn_batch > $O/main1_vs_blastn_batch.txt
fi
# blastn on each query that changed (at most 25), alone
cat $O/diff_queries.txt $O/diff_queries1.txt 2>/dev/null | awk '!s[$0]++' | head -25 > $W/sub.txt
if [ -s $W/sub.txt ]; then
  while read -r q; do
    mmft grep --quiet -p "$q" $Q > $W/q.fa
    $BL/blastn -task $TASK -db $W/Bdb -query $W/q.fa -outfmt 6 -evalue 1e-10 -num_threads $T
  done < $W/sub.txt > $W/blast_alone.tsv
  cp $W/sub.txt $O/blast_alone_queries.txt
  python3 $CMP $W/new.tsv $W/blast_alone.tsv $Q new blastn_alone --only $W/sub.txt > $O/new_vs_blastn_alone.txt
  python3 $CMP $W/old.tsv $W/blast_alone.tsv $Q main blastn_alone --only $W/sub.txt > $O/main_vs_blastn_alone.txt
fi
echo done >> $O/env.txt
