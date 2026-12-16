#!/bin/bash
# What each FastGA fix changes (notes/fastga_fixes.md): mmat's default (FastGA 1.5.2 with its bugs
# fixed) against --fastga 1.5.2 (FastGA 1.5.2 exactly) and against the default with one fix turned
# off again (MMAT_UNFIX=NN), on the test genomes or a real pair, at 8 threads.
#
#   bq -n 8 -m 16G -t 8h -J fx -- bash fixes_effect.sh OUT MMAT CASE [ARGS...]
#     CASE   test (tests/data/align: a x b, b x a, a and b each with itself), pieris, bats,
#            napiself (the genomes of masks_real.sh, copied to node-local temp space)
#     ARGS   more mmat align options for every run, e.g. -F pafx or -M
#     FIXES  the fixes to turn off one at a time (default: every one Fixes knows)
#     REPO   the mmat checkout with tests/data (default: this script's), for a copy run elsewhere
#     DIFFS  set: keep the default's sorted PAF (OUT/CASE.PAIR.fixed.paf.gz) and each run's lines that
#            differ from it (OUT/CASE.PAIR.RUN.diff.gz, `comm -3`: the run's alone, then the default's
#            after a tab), from which bench/fixes_diffs.py sorts each fix's differences into kinds
#
# One line per run in OUT/CASE.tsv: case, pair, run (fixed, exact, or -NN for the default less
# fix NN), PAF lines, lines only in this run, lines only in the default, -v's total seeds, wall s
# and peak kB. Lines are compared as sorted sets, so order alone is no difference.
set -uo pipefail
[ $# -ge 3 ] || { sed -n '2,15p' "$0" >&2; exit 2; }
O=$(realpath -m "$1") MM=$(realpath "$2") CASE=$3; shift 3
FIXES=${FIXES:-02 04 05 06 09 10 11 14 15 19 24}
D=/lustre/scratch122/tol/data
NA=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
REPO=${REPO:-$(cd "$(dirname "$0")/.." && pwd)}
export TMPDIR=/tmp
W=$(mktemp -d /tmp/fixes_effect.XXXXXX); trap 'rm -rf "$W"' EXIT
mkdir -p "$O"; OUT=$O/$CASE.tsv; : > "$OUT"
cd "$W"
case $CASE in
  test) cp "$REPO/tests/data/align/a.fa.gz" a.fa.gz; cp "$REPO/tests/data/align/b.fa.gz" b.fa.gz
        PAIRS="a:b b:a a: b:" ;;
  pieris) cp $D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz a.fa.gz
          cp $NA b.fa.gz; PAIRS="a:b" ;;
  napiself) cp $NA a.fa.gz; PAIRS="a:" ;;
  bats) cp $D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz a.fa.gz
        cp $D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz b.fa.gz
        PAIRS="a:b" ;;
  *) echo "fixes_effect.sh: CASE is test, pieris, bats or napiself" >&2; exit 2 ;;
esac
[ -s a.fa.gz ] || { echo "fixes_effect.sh: no genomes for $CASE" >&2; exit 2; }
"$MM" --version >> "$O/$CASE.version"
# run NAME PAIR [env...]: the PAF sorted in NAME.paf, the seeds and time on stdout
run() {
  local name=$1 x=${2%%:*} y=${2#*:} copy=(); shift 2
  [ "$name" = exact ] && copy=(--fastga 1.5.2)
  env "$@" /usr/bin/time -f '%e %M' -o "$name.time" "$MM" align "${copy[@]}" -t 8 -v "${ARGS[@]}" $x.fa.gz ${y:+$y.fa.gz} \
    2> "$name.err" | LC_ALL=C sort > "$name.paf"
  local rc=${PIPESTATUS[0]}
  [ "$rc" = 0 ] || { echo "fixes_effect.sh: $name $x:$y exit $rc" >&2; tail -3 "$name.err" >&2; exit 1; }
  printf '%s\t%s' "$(tr '\r' '\n' < "$name.err" | grep -m1 -o 'Total seeds = [0-9,]*' | tr -dc '0-9')" "$(tail -1 "$name.time" | tr ' ' '\t')"
}
ARGS=("$@")
for p in $PAIRS; do
  s=$(run fixed $p) || exit 1
  pp=${p/:/_}
  [ -n "${DIFFS:-}" ] && gzip -c fixed.paf > "$O/$CASE.$pp.fixed.paf.gz"
  printf '%s\t%s\tfixed\t%s\t0\t0\t%s\n' "$CASE" "$p" "$(wc -l < fixed.paf)" "$s" >> "$OUT"
  for r in exact $FIXES; do
    if [ $r = exact ]; then f=exact; s=$(run exact $p); else f=u$r; s=$(run u$r $p MMAT_UNFIX=$r); fi || exit 1
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$CASE" "$p" "${f/#u/-}" "$(wc -l < $f.paf)" \
      "$(LC_ALL=C comm -23 $f.paf fixed.paf | wc -l)" "$(LC_ALL=C comm -13 $f.paf fixed.paf | wc -l)" "$s" >> "$OUT"
    [ -n "${DIFFS:-}" ] && LC_ALL=C comm -3 $f.paf fixed.paf | gzip > "$O/$CASE.$pp.${f/#u/-}.diff.gz"
  done
done
column -t "$OUT"
