#!/bin/bash
# A database of many sequences: P. napi (ilPieNapi1.2) cut into pieces of 500-1,500 letters (seed
# 1; pieces more than half N left out), about 300,000 sequences, against the same genome as its 32
# chromosomes and scaffolds; the 2,000 1-kb P. rapae queries, with megablast and dc-megablast. On
# one node, alternating: mmat search (default), blastn on the whole file, mmat --one-batch (which
# blastn's output must equal: 2,000 kb of queries is one blastn batch). Time and peak RSS go to
# OUT/times.tsv, the comparisons to OUT/gate.txt.
#   cd bench/search_checks && bq -n 8 -m 32G -t 12h -J srch_many -- $PWD/many.sh BINARY OUT
set -uo pipefail
export TMPDIR=/tmp BLAST_USAGE_REPORT=false
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
D=$H/search_checks; CMP=$D/search_cmp.py; Q=$H/query/queries.fa
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
M=$1; O=$2; mkdir -p "$O"; : > "$O/times.tsv"; : > "$O/gate.txt"
T=${LSB_DJOB_NUMPROC:-8}
W=/tmp/srch_many_${LSB_JOBID:-$$}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $(md5sum $M)" > "$O/env.txt"
timed() { local n=$1; shift; /usr/bin/time -f "$n\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" "$@"; }
zcat $G > $W/chrom.fa
python3 - $W/chrom.fa $W/many.fa <<'PY'
import sys, random
rng = random.Random(1); n = 0
with open(sys.argv[2], 'w') as out:
    seq = []
    def cut(s):
        global n
        i = 0
        while i < len(s):
            p = s[i:i + rng.randint(500, 1500)]; i += len(p)
            if p.upper().count('N') * 2 <= len(p):
                n += 1; out.write(f'>c{n}\n{p}\n')
    for l in open(sys.argv[1]):
        if l.startswith('>'):
            cut(''.join(seq)); seq = []
        else: seq.append(l.strip())
    cut(''.join(seq))
PY
echo "pieces: $(mmft len --quiet $W/many.fa | wc -l)" >> $O/env.txt
for g in chrom many; do $BL/makeblastdb -in $W/$g.fa -dbtype nucl -out $W/$g > /dev/null; done
for task in megablast dc-megablast; do
  for g in many chrom; do
    timed mmat_${task}_$g $M search --task $task -e 1e-10 -t $T $Q $W/$g.fa > $W/m.tsv
    timed blastn_${task}_$g $BL/blastn -task $task -db $W/$g -query $Q -outfmt 6 -evalue 1e-10 -num_threads $T > $W/b.tsv
    timed mmat1_${task}_$g $M search --task $task --one-batch -e 1e-10 -t $T $Q $W/$g.fa > $W/m1.tsv
    { cmp -s $W/m1.tsv $W/b.tsv && echo "$task $g: --one-batch = blastn: identical ($(wc -l < $W/b.tsv) lines)" \
        || echo "$task $g: --one-batch = blastn: DIFFER"
      python3 $CMP $W/m1.tsv $W/b.tsv $Q mmat_one_batch blastn
      python3 $CMP $W/m.tsv $W/b.tsv $Q mmat blastn; } >> $O/gate.txt
  done
done
echo done >> $O/env.txt
