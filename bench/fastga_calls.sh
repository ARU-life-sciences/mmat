#!/bin/bash
# mmat's search along each hit (src/align/hits.rs) and removal of duplicates (dedup.rs) against
# FastGA 1.5.2's own, call by call: an instrumented FastGA (fastga_calls.patch on the v1.5.2 source,
# 7b3e108; the v1.2 version of the patch is in git before 2026-12-16)
# writes, to the file FASTGA_CALLS names, a line per hit (H: the contigs, strand, band, tube and
# blocking point) and per local alignment (C: the tube, anti-diagonal and borders it was called
# with, the end points, differences, trace length and hash it gave, whether it was kept, and
# FastGA's FG-22/FG-23 flags: 1 a read one past A, 2 a wave with no diagonals going on, 4 a
# reverse read before A); then for each contig pair and strand a line per alignment left once
# duplicates are removed (L: end points, differences, trace length and hash) and the removal's
# counts (D: before, after, dropped with the same start or end, of those FG-09's, fused, boxed
# in, FG-10). Where a fusion or FG-10 happened (or always, with FASTGA_PRE set) it also writes the
# list before removal with whole traces (P). `MMAT_CALLS=FILE mmat align --counts` writes the same
# lines but the flags and P, and compare_calls.py compares the two pair by pair. mmat runs with
# MMARGS (default --fastga 1.5.2, FastGA 1.5.2 exactly; MMARGS= gives the default, with the fixes).
#
#   bash fastga_calls.sh build FASTGA_SRC DIR
#       copies FastGA's source to DIR, applies the patch and builds FastGA and its helpers there
#   bash fastga_calls.sh fixtures DIR [WORK]
#       writes tests/data/align/fastga_calls.txt.gz: the logs of DIR's FastGA at one thread on the
#       test genomes (a with b, b with a, each with itself) and on fg08.fa.gz, which it writes too
#       (seeded: a 20,032-bp contig L and a shorter T sharing 800 bp with it, T with an 8-bp x 12
#       tandem, so T's first tube against itself lies across its main diagonal and takes the
#       path (T, L) left, FG-08), which tests/align.rs compares with;
#       FastGA works in a folder made in WORK (default $TMPDIR), whose path FastGA's -P needs
#       under 75 characters (FG-21)
#   bq -n 8 -m 16G -t 4h -J calls -- bash fastga_calls.sh run DIR MMAT OUT CASE...
#       for each case (napi pieris napiself bats, as counts.sh), DIR's FastGA -v and the frozen
#       binary MMAT on the same node, each with its call log, then the comparison: OUT/CASE.cmp
#       (totals, pairs the same, the first differing line of the first pairs that differ),
#       OUT/CASE.counts (the -v counts side by side), the FG flags, times; the logs are kept
#       gzipped (OUT/CASE.{fastga,mmat}.calls.gz) only if they differ (FastGA's, and mmat's
#       stderr, if mmat fails); FastGA's P, L and D lines of the pairs with P lines always
#       (OUT/CASE.dedup.gz), for src/align/dedup.rs's test.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
mode=${1:-}; shift || true
case $mode in
build)
  SRC=$1 DIR=$(realpath -m "$2")
  mkdir -p "$DIR"
  cp "$SRC"/*.[ch] "$SRC"/Makefile "$DIR"/
  (cd "$DIR" && patch -s -p1 < "$REPO/bench/fastga_calls.patch" && make -s FastGA ALNtoPAF FAtoGDB GIXmake GIXrm ONEview)
  echo "built $DIR/FastGA"
  ;;
fixtures)
  DIR=$(realpath "$1")
  W=$(mktemp -d "${2:-${TMPDIR:-/tmp}}/fgc.XXXXXX"); trap 'rm -rf "$W"' EXIT
  if [ ${#W} -gt 74 ]; then
    echo "FastGA's -P must be under 75 characters (FG-21): $W; give a shorter WORK" >&2; exit 2
  fi
  F=$REPO/tests/data/align
  python3 -I - "$F/fg08.fa" <<'PY'
import random, sys
r = random.Random(812)
rnd = lambda k: ''.join(r.choice('ACGT') for _ in range(k))
S = rnd(800)
L = rnd(4000) + S + rnd(20032 - 4800)
T = rnd(600) + S + rnd(700) + rnd(8) * 12 + rnd(900)
with open(sys.argv[1], 'w') as f:
    f.write(f'>L\n{L}\n>T\n{T}\n')
PY
  gzip -9nf "$F/fg08.fa"
  cp "$F/a.fa.gz" "$F/b.fa.gz" "$F/fg08.fa.gz" "$W/"
  cd "$W"
  for c in "pair a.fa.gz b.fa.gz" "swap b.fa.gz a.fa.gz" "selfa a.fa.gz" "selfb b.fa.gz" "fg08 fg08.fa.gz"; do
    set -- $c
    TMPDIR=$W FASTGA_CALLS=$W/$1.calls PATH=$DIR:$PATH FastGA -v -T1 -P"$W" "${@:2}" > /dev/null 2> "$1.err"
    echo ">$1" >> all.calls; cat "$1.calls" >> all.calls
  done
  gzip -9c all.calls > "$F/fastga_calls.txt.gz"
  echo "wrote $F/fastga_calls.txt.gz"
  ;;
run)
  DIR=$(realpath "$1") M=$(realpath "$2") OUT=$(realpath -m "$3"); shift 3
  mkdir -p "$OUT"
  T=${LSB_DJOB_NUMPROC:-8}
  D=/lustre/scratch122/tol/data
  echo "host $(hostname); $(lscpu | grep 'Model name' | sed 's/  */ /g'); threads $T; mmat $M ($($M --version))" > "$OUT/env.txt"
  for c in "$@"; do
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
    # FastGA in node-local temp space (its -P must be short, FG-21), on copies of the genomes
    W=$(mktemp -d /tmp/fastga_calls.XXXXXX); trap 'rm -rf "$W"' EXIT
    args=()
    for f in $A $B; do cp "$f" "$W/"; args+=("$(basename "$f")"); done
    s=$SECONDS
    (cd "$W" && TMPDIR=$W FASTGA_CALLS=$W/fastga.calls PATH=$DIR:$PATH FastGA -v -T"$T" -P"$W" "${args[@]}" > fastga.paf 2> fastga.log)
    fs=$((SECONDS - s)); s=$SECONDS
    mrc=0; TMPDIR=/tmp MMAT_CALLS="$W/mmat.calls" "$M" align ${MMARGS---fastga 1.5.2} --counts -t "$T" -P /tmp $A $B > "$W/mmat.out" 2> "$W/mmat.err" || mrc=$?
    ms=$((SECONDS - s))
    cp "$W/fastga.log" "$OUT/$c.fastga.log"
    if [ $mrc -ne 0 ]; then
      gzip -c "$W/fastga.calls" > "$OUT/$c.fastga.calls.gz"
      cp "$W/mmat.err" "$OUT/$c.mmat.err"
      echo "$c: FastGA ${fs} s; mmat failed (exit $mrc): $(grep -m1 -A1 panicked "$W/mmat.err" | tr '\n' ' ')" | tee -a "$OUT/summary.txt"
      rm -rf "$W"; continue
    fi
    python3 -I "$REPO/bench/compare_counts.py" "$W/fastga.log" "$W/mmat.out" > "$OUT/$c.counts" || true
    rc=0; python3 -I "$REPO/bench/compare_calls.py" "$W/fastga.calls" "$W/mmat.calls" 20 > "$OUT/$c.cmp" || rc=$?
    if [ $rc -ne 0 ]; then
      gzip -c "$W/fastga.calls" > "$OUT/$c.fastga.calls.gz"
      gzip -c "$W/mmat.calls" > "$OUT/$c.mmat.calls.gz"
    fi
    awk -F'\t' 'NR == FNR { if ($1 == "P") p[$2 "\t" $3 "\t" $4] = 1; next }
      ($1 == "P" || $1 == "L" || $1 == "D") && (($2 "\t" $3 "\t" $4) in p)' \
      "$W/fastga.calls" "$W/fastga.calls" | gzip -c > "$OUT/$c.dedup.gz"
    echo "$c: FastGA ${fs} s, mmat ${ms} s; $(tail -1 "$OUT/$c.counts"); $(sed -n 3p "$OUT/$c.cmp")" | tee -a "$OUT/summary.txt"
    rm -rf "$W"
  done
  ;;
*)
  sed -n '2,/^set /p' "$0" | sed '$d; s/^# \{0,1\}//'
  exit 2
  ;;
esac
