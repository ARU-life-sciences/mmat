#!/bin/bash
# Stage 3's end-to-end gate: mmat align's PAF against FastGA 1.2's (module fastga/1.2-c1), sorted
# (FastGA's line order depends on -T, FG-12), and the wall time of each.
#
#   bash fastga_e2e.sh repro WORK MMAT
#       the small inputs of notes/fastga_code_review.md's repros (FG-05 to FG-08, FG-12, FG-13),
#       made in WORK (at most 74 characters, FG-21, and under /lustre, /nfs, /software or /data
#       for the container): FastGA at -T1 and -T2, MMAT at -t 1, 2 and 4; a line per case
#   bq -n 8 -m 12G -t 6h -J e2e -- bash fastga_e2e.sh run MMAT OUT CASE...
#       for each case (napi pieris napiself bats, as counts.sh): FastGA -v and MMAT -v at the
#       job's thread count on the same node, both on copies of the genomes in node-local temp
#       space, FastGA first; OUT/CASE.env.txt (node), OUT/CASE.{fastga,mmat}.log,
#       OUT/CASE.{fastga,mmat}.rN.time (wall seconds, peak kB, user and system seconds), OUT/CASE.cmp (-v counts side by side), the sorted PAFs gzipped only if
#       they differ, and a line in OUT/summary.txt. With ROUNDS=N, the pair runs N times in turn
#       (FastGA, mmat, FastGA, ...), each round from scratch (FastGA rebuilds its indexes), for
#       timing; the PAFs compared are the last round's.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
FG=/software/treeoflife/shpc/0.1.26/wrapper/quay.io/sanger-tol/fastga/1.2-c1/bin

# same A B: whether two PAFs hold the same lines, sorted
same() { cmp -s <(LC_ALL=C sort "$1") <(LC_ALL=C sort "$2"); }

mode=${1:-}; shift || true
case $mode in
repro)
  W=$(realpath -m "$1") M=$(realpath "$2")
  if [ ${#W} -gt 74 ]; then echo "WORK $W is ${#W} characters long; use at most 74 (FG-21)" >&2; exit 2; fi
  mkdir -p "$W"; cd "$W"
  export SINGULARITY_TMPDIR=$W
  cp "$REPO/tests/data/align/a.fa.gz" "$REPO/tests/data/align/b.fa.gz" .
  # the inputs of bench/s3/review/repro_s3.sh
  python3 -I - <<'EOF'
import random, gzip
def fasta(path, recs):
    with open(path, 'w') as f:
        for name, s in recs:
            f.write(f'>{name}\n')
            for i in range(0, len(s), 60): f.write(s[i:i+60] + '\n')
# FG-07: a 30-bp unit x 8 in 6.2 kb, plus a contig that sets the longest contig length
r = random.Random(7); rnd = lambda n: ''.join(r.choice('ACGT') for _ in range(n))
unit = rnd(30); tr = rnd(3000) + unit*8 + rnd(3000); pad = rnd(20000)
for off in (0, 16, 32, 48):
    fasta(f'tr{off}.fa', [('tr', tr), ('pad', pad + rnd(off))])
# FG-06: b.fa.gz plus a seedless poly-A contig longer than any other
b = gzip.open('b.fa.gz', 'rt').read()
for k in (1, 16, 32, 48):
    with open(f'bpa{k}.fa', 'w') as f:
        f.write(b); s = 'A'*(150000 + k); f.write('>polyA\n')
        for i in range(0, len(s), 60): f.write(s[i:i+60] + '\n')
# FG-08: 120,032 bp (= 32 mod 64): 30-bp x 8 at 2 kb, 80-bp x 3 at 20 kb, 70-bp x 3 at 100 kb (Q)
r = random.Random(31); rnd = lambda n: ''.join(r.choice('ACGT') for _ in range(n))
u30, u80, u70 = rnd(30), rnd(80), rnd(70)
p1 = rnd(2000) + u30*8; p2 = rnd(20000 - len(p1)) + u80*3; mid = rnd(100000 - 20240)
q = u70*3; filler = rnd(210); tail = rnd(120032 - 100210)
fasta('stQ.fa', [('X', p1 + p2 + mid + q + tail)])
fasta('stC.fa', [('X', p1 + p2 + mid + filler + tail)])
# FG-13: two unrelated random sequences
r = random.Random(5)
for n in ('e1', 'e2'):
    fasta(f'{n}.fa', [(n, ''.join(r.choice('ACGT') for _ in range(50000)))])
EOF
  for c in "pair a.fa.gz b.fa.gz" "selfa a.fa.gz" "bpa1 a.fa.gz bpa1.fa" "bpa16 a.fa.gz bpa16.fa" \
           "bpa32 a.fa.gz bpa32.fa" "bpa48 a.fa.gz bpa48.fa" "tr0 tr0.fa" "tr16 tr16.fa" "tr32 tr32.fa" \
           "tr48 tr48.fa" "stQ stQ.fa" "stC stC.fa" "empty e1.fa e2.fa"; do
    set -- $c; n=$1; shift
    line="$n:"
    for t in 1 2; do
      mkdir -p "$n.T$t"
      rc=0; (TMPDIR=$W/$n.T$t "$FG/FastGA" -T$t -P"$W" "$@" > "$n.T$t.paf" 2> "$n.T$t.err") || rc=$?
      line+=" FastGA -T$t $(wc -l < "$n.T$t.paf") lines (exit $rc);"
      rm -rf "$n.T$t"
    done
    same "$n.T1.paf" "$n.T2.paf" || line+=" FastGA's -T1 and -T2 DIFFER;"
    for t in 1 2 4; do
      rc=0; "$M" align -t $t -P "$W" "$@" > "$n.t$t.paf" 2> "$n.t$t.err" || rc=$?
      if [ $rc -ne 0 ]; then line+=" mmat -t $t FAILED ($rc);"
      elif same "$n.T1.paf" "$n.t$t.paf"; then line+=" mmat -t $t same;"
      else line+=" mmat -t $t DIFFERS;"; fi
    done
    echo "$line"
  done
  ;;
run)
  M=$(realpath "$1") OUT=$(realpath -m "$2"); shift 2
  mkdir -p "$OUT"
  T=${LSB_DJOB_NUMPROC:-8}
  D=/lustre/scratch122/tol/data
  for c in "$@"; do
    # array elements may run on different nodes
    echo "host $(hostname); $(lscpu | grep 'Model name' | sed 's/  */ /g'); threads $T; mmat $M ($($M --version))" > "$OUT/$c.env.txt"
    case $c in
      napiself) A=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz; B= ;;
      napi)     A=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
                B=$D/6/7/3/5/c/1/Pieris_napi/assembly/curated/ilPieNapi4.1/ilPieNapi4.1.primary.fa.gz ;;
      pieris)   A=$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz
                B=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz ;;
      bats)     A=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
                B=$D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz ;;
      *) echo "case: napi pieris napiself bats" >&2; exit 2 ;;
    esac
    # FastGA's -P must be short (FG-21): node-local temp space
    W=$(mktemp -d /tmp/fastga_e2e.XXXXXX); trap 'rm -rf "$W"' EXIT
    args=()
    for f in $A $B; do cp "$f" "$W/"; args+=("$(basename "$f")"); done
    times=""
    for r in $(seq 1 "${ROUNDS:-1}"); do
      # a fresh folder each round, so FastGA builds its genome indexes every time, as mmat does
      rm -rf "$W/r"; mkdir -p "$W/r/fg"
      for f in "${args[@]}"; do ln "$W/$f" "$W/r/$f"; done
      (cd "$W/r" && TMPDIR=$W/r/fg /usr/bin/time -f '%e %M %U %S' -o "$W/fastga.time" "$FG/FastGA" -v -T"$T" -P"$W/r/fg" \
         "${args[@]}" > "$W/fastga.paf" 2> "$W/fastga.log")
      (cd "$W/r" && TMPDIR=$W/r /usr/bin/time -f '%e %M %U %S' -o "$W/mmat.time" "$M" align -v -t "$T" -P "$W/r" \
         "${args[@]}" > "$W/mmat.paf" 2> "$W/mmat.log")
      times+=" round $r: FastGA $(cut -d' ' -f1 "$W/fastga.time") s, mmat $(cut -d' ' -f1 "$W/mmat.time") s;"
      for x in fastga mmat; do cp "$W/$x.time" "$OUT/$c.$x.r$r.time"; done
    done
    cp "$W/fastga.log" "$OUT/$c.fastga.log"; cp "$W/mmat.log" "$OUT/$c.mmat.log"
    python3 -I "$REPO/bench/compare_counts.py" "$W/fastga.log" "$W/mmat.log" > "$OUT/$c.cmp" || true
    LC_ALL=C sort -S 1G -T "$W" "$W/fastga.paf" > "$W/fastga.sorted"
    LC_ALL=C sort -S 1G -T "$W" "$W/mmat.paf" > "$W/mmat.sorted"
    if cmp -s "$W/fastga.sorted" "$W/mmat.sorted"; then
      verdict="sorted PAFs identical ($(wc -l < "$W/mmat.sorted") lines)"
    else
      verdict="sorted PAFs DIFFER: FastGA $(wc -l < "$W/fastga.sorted"), mmat $(wc -l < "$W/mmat.sorted") lines, $(comm -3 "$W/fastga.sorted" "$W/mmat.sorted" | wc -l) unshared"
      gzip -c "$W/fastga.sorted" > "$OUT/$c.fastga.paf.gz"; gzip -c "$W/mmat.sorted" > "$OUT/$c.mmat.paf.gz"
    fi
    echo "$c: $verdict; $(tail -1 "$OUT/$c.cmp");$times peak GB FastGA $(awk '{printf "%.1f", $2/1048576}' "$W/fastga.time"), mmat $(awk '{printf "%.1f", $2/1048576}' "$W/mmat.time")" \
      | tee -a "$OUT/summary.txt"
    rm -rf "$W"
  done
  ;;
*)
  sed -n '2,/^set /p' "$0" | sed '$d; s/^# \{0,1\}//'
  exit 2
  ;;
esac
