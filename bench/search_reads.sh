#!/bin/bash
# Short reads with megablast: N simulated 150-bp reads from P. napi (ilPieNapi1.2; uniform start,
# either strand, 1% substitutions, seed 1; reads with an N are drawn again), searched against the
# same genome by mmat search and blastn 2.16.0 on one node, alternating, for each N given (the
# first N reads of one simulated set). Output is compared by line count and md5 (both tools write
# queries in file order); time and peak RSS go to OUT/times.tsv. The smallest N's outputs are kept.
#   cd bench/search_checks && bq -n 8 -m 32G -t 24h -J srch_reads -- $PWD/reads.sh BINARY OUT N...
set -uo pipefail
export TMPDIR=/tmp BLAST_USAGE_REPORT=false
D=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench/search_checks; CMP=$D/search_cmp.py
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
M=$1; O=$2; shift 2; NS=("$@")
T=${LSB_DJOB_NUMPROC:-8}
mkdir -p "$O"; touch "$O/times.tsv"
W=/tmp/srch_reads_${LSB_JOBID:-$$}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $(md5sum $M); N ${NS[*]}" >> "$O/env.txt"
timed() { local n=$1; shift; /usr/bin/time -f "$n\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" "$@"; }
zcat $G > $W/g.fa
$BL/makeblastdb -in $W/g.fa -dbtype nucl -out $W/db > /dev/null
MAX=$(printf '%s\n' "${NS[@]}" | sort -n | tail -1); MIN=$(printf '%s\n' "${NS[@]}" | sort -n | head -1)
python3 - $W/g.fa $MAX $W/reads.fa <<'PY'
import sys, numpy as np
path, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
seqs, cur = [], []
for l in open(path, 'rb'):
    if l.startswith(b'>'):
        if cur: seqs.append(b''.join(cur)); cur = []
    else: cur.append(l.strip().upper())
if cur: seqs.append(b''.join(cur))
g = np.frombuffer(b''.join(seqs), dtype=np.uint8)
ends = np.cumsum([len(s) for s in seqs]); starts = ends - np.array([len(s) for s in seqs])
rng = np.random.default_rng(1); L = 150
comp = np.zeros(256, dtype=np.uint8); comp[list(b'ACGTN')] = list(b'TGCAN')
base = np.frombuffer(b'ACGT', dtype=np.uint8)
with open(out, 'wb') as f:
    done = 0
    while done < n:
        k = min(200_000, n - done) * 2
        p = rng.integers(0, len(g) - L, size=k)
        ok = np.searchsorted(ends, p, side='right') == np.searchsorted(ends, p + L - 1, side='right')
        r = g[p[ok, None] + np.arange(L)]
        r = r[(r == ord('N')).sum(1) == 0][: n - done]
        flip = rng.random(len(r)) < 0.5
        r[flip] = comp[r[flip][:, ::-1]]
        sub = rng.random(r.shape) < 0.01
        r[sub] = base[rng.integers(0, 4, size=sub.sum())]
        f.write(b''.join(b'>r%d\n%s\n' % (done + i, row.tobytes()) for i, row in enumerate(r)))
        done += len(r)
PY
for n in "${NS[@]}"; do
  mmft head --quiet -n $n $W/reads.fa > $W/q.fa
  timed mmat_$n $M search --task megablast -e 1e-10 -t $T $W/q.fa $G > $W/m.tsv
  timed blastn_$n $BL/blastn -task megablast -db $W/db -query $W/q.fa -outfmt 6 -evalue 1e-10 -num_threads $T > $W/b.tsv
  echo -e "$n\tmmat\t$(wc -l < $W/m.tsv)\t$(md5sum < $W/m.tsv | cut -c1-12)\tblastn\t$(wc -l < $W/b.tsv)\t$(md5sum < $W/b.tsv | cut -c1-12)" >> $O/outputs.tsv
  if [ $n = $MIN ]; then
    python3 $CMP $W/m.tsv $W/b.tsv $W/q.fa mmat blastn --lines $O/lines_$n.tsv > $O/cmp_$n.txt
    for f in m b; do zstd -q -19 -T$T $W/$f.tsv -o $O/${f}_$n.tsv.zst; done
  fi
done
echo done >> $O/env.txt
