#!/bin/bash
# mmat search against blastn -task dc-megablast on poa's plastid-to-mitochondrion transfer (MTPT) set:
# each species' plastid contigs (queries) against its mitochondrial contigs, as poa's
# build/transfer/blast.sh ran it for its setting X (E < 1e-10, -max_target_seqs 50; poa also gave
# -max_hsps 1000, which mmat has no option for and blastn's default leaves unlimited). poa scored these
# hits as 132 of 143 plastid genes found; if mmat's hits are blastn's, so is that count.
# Submit from the Lustre bench directory:
#   bq -n 8 -m 8G -t 1h -J mmat_mtpt -- /software/team301/mmat/bench/mtpt.sh BINARY
set -uo pipefail
export TMPDIR=/tmp
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
SAMPLES=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator/build/transfer/samples.tsv
BL=/software/team301/ncbi-blast-2.16.0+/bin
HERE=$(cd "$(dirname "$0")" && pwd)
M=$1
T=${LSB_DJOB_NUMPROC:-8}
O=$H/mtpt/${LSB_JOBID:-local}; mkdir -p $O
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
echo "host $(hostname); threads $T; mmat $M ($($M --version)); blastn $($BL/blastn -version | head -1)" > $O/env.txt

ms() { echo $(( ($(date +%s%N) - $1) / 1000000 )); }
echo -e "species\tblast_lines\tmmat_lines\tidentical\tblast_ms\tmmat_ms" > $O/summary.tsv
while IFS=$'\t' read -r sp mito pltd; do
  $BL/makeblastdb -in $mito -dbtype nucl -out $W/db > /dev/null
  t0=$(date +%s%N)
  $BL/blastn -task dc-megablast -query $pltd -db $W/db -evalue 1e-10 -max_target_seqs 50 -num_threads $T \
    -outfmt 6 > $O/$sp.blast.tsv
  tb=$(ms $t0); t0=$(date +%s%N)
  $M search -e 1e-10 --max-target-seqs 50 -t $T $pltd $mito > $O/$sp.mmat.tsv
  tm=$(ms $t0)
  same=no; cmp -s $O/$sp.blast.tsv $O/$sp.mmat.tsv && same=yes
  echo -e "$sp\t$(wc -l < $O/$sp.blast.tsv)\t$(wc -l < $O/$sp.mmat.tsv)\t$same\t$tb\t$tm" >> $O/summary.tsv
  if [ $same = no ]; then
    python3 -I $HERE/compare_search.py $O/$sp.mmat.tsv $O/$sp.blast.tsv $pltd > $O/$sp.compare.tsv 2> $O/$sp.differences.txt
  else
    rm -f $O/$sp.mmat.tsv
  fi
  rm -f $W/db.*
done < $SAMPLES
cat $O/summary.tsv
