#!/bin/bash
# mmat's default (FastGA 1.5.2 with its bugs fixed) against its exact copy of FastGA 1.5.2 and
# against FastGA 1.5.2 itself, on real genome pairs (notes/fastga_fixes.md, phase 3; MODES adds
# other releases MMAT's `--fastga` takes, for builds before mmat 0.3: 1.5.1 1.2).
#
#   bq -n 16 -m 24G -t 12h -J fspeed -B '-R select[model==EPYC7713]' -- \
#       bash fixed_speed.sh OUT MMAT CASE [FORMAT]
#     CASE    pieris, bats or napiself (the genomes of masks_real.sh, copied to node-local temp space)
#     FORMAT  paf or pafx (default pafx: CIGARs, as FastGA -pafx)
#     FG      a FastGA 1.5.2 build directory (FastGA calls its own FAtoGDB, GIXmake and ALNtoPAF);
#             FG=0 leaves FastGA out
#
# On one node, 8 threads each (16 slots: on Intel nodes one build's wall times were 40% apart within
# a job): FastGA once, then the mmat modes, then the same again in reverse order. One line per
# run in OUT/CASE.tsv: run, wall s, user s, sys s, peak kB, PAF lines.
set -uo pipefail
[ $# -ge 3 ] || { sed -n '2,13p' "$0" >&2; exit 2; }
O=$(realpath -m "$1") MM=$(realpath "$2") CASE=$3 FORMAT=${4:-pafx}
FG=${FG:-}
D=/lustre/scratch122/tol/data
NA=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
export TMPDIR=/tmp
W=$(mktemp -d /tmp/fixed_speed.XXXXXX); trap 'rm -rf "$W"' EXIT
mkdir -p "$O"; OUT=$O/$CASE.tsv
cd "$W"
case $CASE in
  pieris) cp $D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz a.fa.gz
          cp $NA b.fa.gz; G="a.fa.gz b.fa.gz" ;;
  napiself) cp $NA a.fa.gz; G="a.fa.gz" ;;
  bats) cp $D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz a.fa.gz
        cp $D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz b.fa.gz
        G="a.fa.gz b.fa.gz" ;;
  *) echo "fixed_speed.sh: CASE is pieris, bats or napiself" >&2; exit 2 ;;
esac
echo -e "# $(hostname) $(lscpu | grep 'Model name' | sed 's/  */ /g') $(date) $CASE $FORMAT; mmat $MM ($("$MM" --version)); FastGA ${FG:-none}" > "$OUT"
# run NAME CMD...: timed, its output counted
run() {
  local name=$1; shift
  /usr/bin/time -f '%e\t%U\t%S\t%M' -o t.$name "$@" > out.paf 2> err.$name
  local rc=$?
  [ $rc = 0 ] || { echo "fixed_speed.sh: $name exit $rc" >&2; tail -3 err.$name >&2; }
  printf '%s\t%s\t%s\n' "$name" "$(tail -1 t.$name)" "$(wc -l < out.paf)" >> "$OUT"
  rm -f out.paf
}
mm() { local name=$1; shift; run "$name" "$MM" align "$@" -t 8 -F $FORMAT $G; }
if [ -n "$FG" ] && [ "$FG" != 0 ]; then
  [ -x "$FG/FastGA" ] || { echo "fixed_speed.sh: no FastGA in $FG" >&2; exit 2; }
  export PATH=$FG:$PATH
  run fastga152 FastGA -T8 -P"$W" -$FORMAT $G
  rm -f ./*.1gdb ./.*.bps ./*.gix ./.*.gix ./.*.post ./.*.ktab 2> /dev/null
fi
for round in 1 2; do
  modes="fixed 1.5.2 ${MODES:-}"; [ $round = 2 ] && modes="$(echo $modes | tr ' ' '\n' | tac | tr '\n' ' ')"
  for m in $modes; do
    if [ $m = fixed ]; then mm fixed; else mm "v$m" --fastga $m; fi
  done
done
column -t "$OUT"
