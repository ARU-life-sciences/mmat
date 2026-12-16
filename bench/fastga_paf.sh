#!/bin/bash
# mmat's PAF lines (src/align/paf.rs) against ALNtoPAF's on FastGA 1.5.2's own alignments: FastGA
# (built from tag v1.5.2, 7b3e108, with its Makefile in $FG; FastGA 1.2's module, fastga/1.2-c1,
# made the fixtures before 2026-12-16) keeps its .1aln (-1:), ONEview prints its records and
# ALNtoPAF their PAF lines, in the same order; each record (aread bread comp abpos aepos bbpos bepos diffs, contig
# numbers and contig coordinates, B's on its reverse complement when comp) goes on one line with
# ALNtoPAF's line for it, and mmat must write that line from the record.
#
#   bash fastga_paf.sh fixtures [WORK]
#       writes tests/data/align/fastga_paf.txt.gz (a block per case: a with b, b with a, each with
#       itself, then a with b and with itself at -f4 -c60 -s400; one thread), which
#       src/align/paf.rs's and tests/align.rs's tests read; FastGA works in a folder made in
#       WORK (default $TMPDIR), whose path FastGA's -P needs under 75 characters (FG-21)
#   bash fastga_paf.sh cigars [WORK]
#       writes tests/data/align/fastga_cigar.txt.gz, the same cases with each record's trace and
#       the lines ALNtoPAF -x, ALNtoPAF -m and ALNtoPSL write for it (see cigars() below), which
#       src/align/realign.rs's and tests/align.rs's tests read (-pafx, -pafm and -psl); the
#       genome pairs' -pafx lines are compared by bench/masks_real.sh
#   bq -n 8 -m 16G -t 2h -J paf -- bash fastga_paf.sh run TESTBIN OUT CASE...
#       for each case (napi pieris napiself bats), the same at the job's thread count
#       in node-local temp space, then TESTBIN (a frozen copy of mmat's release lib test binary,
#       `cargo test --release --lib --no-run`) checks every line: OUT/CASE.log, a line in
#       OUT/summary.txt
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
FG=${FG:?FG: a FastGA 1.5.2 build directory}
export PATH=$FG:$PATH

# lines W NAME T FILES...: FastGA's alignments of FILES with their PAF lines, to W/NAME.tsv
# (FastGA's options in FGOPTS)
lines() {
  local w=$1 name=$2 t=$3; shift 3
  (cd "$w" && TMPDIR=$w "$FG/FastGA" -T"$t" -P"$w" ${FGOPTS:-} -1:"$name.1aln" "$@" 2> "$name.err" \
     && TMPDIR=$w "$FG/ALNtoPAF" -T"$t" "$name.1aln" > "$name.paf" \
     && "$FG/ONEview" "$name.1aln" | awk -v OFS='\t' '
          $1 == "A" { if (n) print r, c, p, d; r = $2 OFS $5; p = $3 OFS $4 OFS $6 OFS $7; c = 0; d = ""; n = 1 }
          $1 == "R" { c = 1 }
          $1 == "D" { d = $2 }
          END { if (n) print r, c, p, d }' > "$name.rec")
  local nr np
  nr=$(wc -l < "$w/$name.rec"); np=$(wc -l < "$w/$name.paf")
  [ "$nr" = "$np" ] || { echo "$name: $nr records but $np PAF lines" >&2; exit 1; }
  paste "$w/$name.rec" "$w/$name.paf" > "$w/$name.tsv"
}

# cigars W NAME T FILES...: FastGA's alignments of FILES with their traces and the lines ALNtoPAF -x,
# ALNtoPAF -m and ALNtoPSL write for them, to W/NAME.tsv: per record its 9 fields (those of `lines`
# then the trace, FastGA's (differences, B bases) per 100-base interval of A as d,b,d,b,...), then
# the -pafx line (15 fields), the -pafm line (15) and the PSL line (21)
cigars() {
  local w=$1 name=$2 t=$3; shift 3
  (cd "$w" && TMPDIR=$w "$FG/FastGA" -T"$t" -P"$w" ${FGOPTS:-} -1:"$name.1aln" "$@" 2> "$name.err" \
     && TMPDIR=$w "$FG/ALNtoPAF" -x -T"$t" "$name.1aln" > "$name.pafx" \
     && TMPDIR=$w "$FG/ALNtoPAF" -m -T"$t" "$name.1aln" > "$name.pafm" \
     && TMPDIR=$w "$FG/ALNtoPSL" -T"$t" "$name.1aln" > "$name.psl" \
     && "$FG/ONEview" "$name.1aln" | awk -v OFS='\t' '
          $1 == "A" { if (n) print r, c, p, d, tr; r = $2 OFS $5; p = $3 OFS $4 OFS $6 OFS $7; c = 0; d = ""; tr = "-"; n = 1 }
          $1 == "R" { c = 1 }
          $1 == "D" { d = $2 }
          $1 == "T" { for (i = 1; i <= $2; i++) T[i] = $(i + 2) }
          $1 == "X" { tr = ""; for (i = 1; i <= $2; i++) tr = tr (i > 1 ? "," : "") $(i + 2) "," T[i] }
          END { if (n) print r, c, p, d, tr }' > "$name.rec")
  local nr f
  nr=$(wc -l < "$w/$name.rec")
  for f in pafx pafm psl; do
    [ "$nr" = "$(wc -l < "$w/$name.$f")" ] || { echo "$name: $nr records but $(wc -l < "$w/$name.$f") $f lines" >&2; exit 1; }
  done
  paste "$w/$name.rec" "$w/$name.pafx" "$w/$name.pafm" "$w/$name.psl" > "$w/$name.tsv"
}

mode=${1:-}; shift || true
case $mode in
fixtures)
  W=$(mktemp -d "${1:-${TMPDIR:-/tmp}}/fgp.XXXXXX"); trap 'rm -rf "$W"' EXIT
  if [ ${#W} -gt 74 ]; then
    echo "FastGA's -P must be under 75 characters (FG-21): $W; give a shorter WORK" >&2; exit 2
  fi
  F=$REPO/tests/data/align
  cp "$F/a.fa.gz" "$F/b.fa.gz" "$W/"
  for c in "pair a.fa.gz b.fa.gz" "swap b.fa.gz a.fa.gz" "selfa a.fa.gz" "selfb b.fa.gz" \
           "pairopts a.fa.gz b.fa.gz" "selfopts a.fa.gz"; do
    set -- $c
    n=$1; shift
    case $n in *opts) FGOPTS='-f4 -c60 -s400' ;; *) FGOPTS= ;; esac
    lines "$W" "$n" 1 "$@"
    echo ">$n" >> "$W/all"; cat "$W/$n.tsv" >> "$W/all"
  done
  gzip -9c "$W/all" > "$F/fastga_paf.txt.gz"
  echo "wrote $F/fastga_paf.txt.gz ($(grep -vc '^>' "$W/all") alignments)"
  ;;
cigars)
  W=$(mktemp -d "${1:-${TMPDIR:-/tmp}}/fgc.XXXXXX"); trap 'rm -rf "$W"' EXIT
  if [ ${#W} -gt 74 ]; then
    echo "FastGA's -P must be under 75 characters (FG-21): $W; give a shorter WORK" >&2; exit 2
  fi
  F=$REPO/tests/data/align
  cp "$F/a.fa.gz" "$F/b.fa.gz" "$W/"
  for c in "pair a.fa.gz b.fa.gz" "swap b.fa.gz a.fa.gz" "selfa a.fa.gz" "selfb b.fa.gz" \
           "pairopts a.fa.gz b.fa.gz" "selfopts a.fa.gz"; do
    set -- $c
    n=$1; shift
    case $n in *opts) FGOPTS='-f4 -c60 -s400' ;; *) FGOPTS= ;; esac
    cigars "$W" "$n" 1 "$@"
    echo ">$n" >> "$W/all"; cat "$W/$n.tsv" >> "$W/all"
  done
  gzip -9c "$W/all" > "$F/fastga_cigar.txt.gz"
  echo "wrote $F/fastga_cigar.txt.gz ($(grep -vc '^>' "$W/all") alignments)"
  ;;
run)
  TB=$(realpath "$1") OUT=$(realpath -m "$2"); shift 2
  mkdir -p "$OUT"
  T=${LSB_DJOB_NUMPROC:-8}
  D=/lustre/scratch122/tol/data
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
    W=$(mktemp -d /tmp/fastga_paf.XXXXXX); trap 'rm -rf "$W"' EXIT
    args=()
    for f in $A $B; do cp "$f" "$W/"; args+=("$(basename "$f")"); done
    lines "$W" "$c" "$T" "${args[@]}"
    gzip -1 "$W/$c.tsv"
    rc=0
    MMAT_PAF_CASE="$A ${B:--} $W/$c.tsv.gz" "$TB" --ignored --exact align::paf::tests::lines_are_alntopafs_on_genomes \
      --nocapture > "$OUT/$c.log" 2>&1 || rc=$?
    echo "$c: $(wc -l < "$W/$c.paf") PAF lines; $(grep -m1 -o '[0-9]* lines the same as ALNtoPAF.s' "$OUT/$c.log" || echo "test failed ($rc)")" \
      | tee -a "$OUT/summary.txt"
    rm -rf "$W"
  done
  ;;
*)
  sed -n '2,/^set /p' "$0" | sed '$d; s/^# \{0,1\}//'
  exit 2
  ;;
esac
