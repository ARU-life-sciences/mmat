#!/bin/bash
# Query batch sizes against time and memory: one build's `search --batch-letters` at each SIZE
# (default 20000000 5000000 2000000 1000000 500000), against P. napi (ilPieNapi1.2; GENOME=FILE for
# another) on one node.
# The queries are N simulated 150-bp reads of the same genome (N=100000; as search_reads.sh:
# uniform start, either strand, 1% substitutions, seed 1), searched with megablast; or, with
# QUERIES=FILE, that file with each task in TASKS (default megablast dc-megablast blastn). Time and
# peak RSS go to OUT/times.tsv, each output's lines and md5 to OUT/outputs.tsv, and OUT/gate.txt
# says for each task whether every size gave the same output (it must: queries are searched apart).
#   bq -n 8 -m 32G -t 12h -J srch_batches -- $PWD/search_batches.sh BINARY OUT [SIZE...]
set -uo pipefail
export TMPDIR=/tmp
G=${GENOME:-/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz}
M=$1; O=$2; shift 2; SIZES=("$@")
[ ${#SIZES[@]} -gt 0 ] || SIZES=(20000000 5000000 2000000 1000000 500000)
T=${LSB_DJOB_NUMPROC:-8}; N=${N:-100000}
mkdir -p "$O"; : > "$O/times.tsv"; : > "$O/outputs.tsv"; : > "$O/gate.txt"
W=/tmp/srch_batches_${LSB_JOBID:-$$}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $(md5sum $M); sizes ${SIZES[*]}" > "$O/env.txt"
timed() { local n=$1; shift; /usr/bin/time -f "$n\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" "$@"; }
if [ -n "${QUERIES:-}" ]; then
  Q=$QUERIES; TASKS=${TASKS:-megablast dc-megablast blastn}
else
  Q=$W/reads.fa; TASKS=${TASKS:-megablast}
  zcat -f $G > $W/g.fa
  python3 - $W/g.fa $N $Q <<'PY'
import sys, numpy as np
path, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
seqs, cur = [], []
for l in open(path, 'rb'):
    if l.startswith(b'>'):
        if cur: seqs.append(b''.join(cur)); cur = []
    else: cur.append(l.strip().upper())
if cur: seqs.append(b''.join(cur))
g = np.frombuffer(b''.join(seqs), dtype=np.uint8)
ends = np.cumsum([len(s) for s in seqs])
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
  rm -f $W/g.fa
fi
for task in $TASKS; do
  for b in "${SIZES[@]}"; do
    timed ${task}_$b $M search --task $task --batch-letters $b -e 1e-10 -t $T $Q $G > $W/o.tsv
    echo -e "${task}_$b\t$(wc -l < $W/o.tsv)\t$(md5sum < $W/o.tsv | cut -c1-12)" >> "$O/outputs.tsv"
  done
  n=$(rg "^${task}_" "$O/outputs.tsv" | cut -f2,3 | sort -u | wc -l)
  [ "$n" = 1 ] && v="identical at every size" || v="DIFFERENT ($n distinct outputs)"
  echo "GATE $task: $v" >> "$O/gate.txt"
done
echo done >> "$O/env.txt"
