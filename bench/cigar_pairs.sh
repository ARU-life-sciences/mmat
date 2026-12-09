#!/bin/bash
# mmat align's -F pafx, pafm and psl against FastGA 1.2's -pafx, -pafm and -psl (module
# fastga/1.2-c1) on genome pairs, with the wall time and peak memory of each, in one job; and
# mmat's default PAF and -v counts against mmat 0.1.0's. Per case, in node-local temp space:
#
#   FastGA -v -1:x.1aln (the search), then ALNtoPAF, ALNtoPAF -x, ALNtoPAF -m and ALNtoPSL on it
#   (FastGA -pafx is the search then ALNtoPAF -x); mmat -F paf, pafx, pafm and psl (each a whole
#   run); mmat 0.1.0's -paf.
#
# Output in OUT: times.tsv (case, step, wall s, peak RSS KB, exit code), summary.txt (a line per
# case and format: lines, lines that differ once sorted), CASE.FORMAT.diff (the first lines that
# differ, `<` FastGA's, `>` mmat's), CASE.mmat.err (mmat's MMAT_TIMES report for -F pafx).
#
#   bq -n 16 -m 32G -t 6h -B '-R select[model==EPYC7713]' -J cig_bats -- \
#      bash cigar_pairs.sh MMAT MMAT_0.1.0 OUT CASE...
# with frozen binaries; CASE is napi, pieris, napiself or bats (as fastga_paf.sh).
set -uo pipefail
export TMPDIR=/tmp
MM=$(realpath "$1") BASE=$(realpath "$2") OUT=$(realpath -m "$3"); shift 3
mkdir -p "$OUT"
FG=/software/treeoflife/shpc/0.1.26/wrapper/quay.io/sanger-tol/fastga/1.2-c1/bin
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
  W=$(mktemp -d /tmp/cig.XXXXXX)
  args=()
  for f in $A $B; do cp "$f" "$W/"; args+=("$(basename "$f")"); done
  cd "$W" || exit 1
  # t STEP CMD...: CMD timed, its line in times.tsv
  t() {
    local n=$1; shift
    /usr/bin/time -f '%e %M' -o "$W/time" "$@"
    local rc=$?
    printf '%s\t%s\t%s\t%s\t%s\n' "$c" "$n" $(tail -1 "$W/time") "$rc" >> "$OUT/times.tsv"
    return $rc
  }
  t fastga_search "$FG/FastGA" -v -T"$T" -P"$W" -1:x.1aln "${args[@]}" 2> fg.v
  t alntopaf "$FG/ALNtoPAF" -T"$T" x.1aln > fg.paf
  t alntopaf_x "$FG/ALNtoPAF" -x -T"$T" x.1aln > fg.pafx
  t alntopaf_m "$FG/ALNtoPAF" -m -T"$T" x.1aln > fg.pafm
  t alntopsl "$FG/ALNtoPSL" -T"$T" x.1aln > fg.psl
  rm -f x.1aln ./*.gdb ./*.1gdb ./.*.bps ./*.gix ./.*.gix* 2> /dev/null
  t mmat_paf "$MM" align -v -t "$T" -P "$W" "${args[@]}" > mm.paf 2> mm.v
  t base_paf "$BASE" align -v -t "$T" -P "$W" "${args[@]}" > base.paf 2> base.v
  t mmat_pafx env MMAT_TIMES=1 "$MM" align -F pafx -t "$T" -P "$W" "${args[@]}" > mm.pafx 2> "$OUT/$c.mmat.err"
  t mmat_pafm "$MM" align -F pafm -t "$T" -P "$W" "${args[@]}" > mm.pafm
  t mmat_psl "$MM" align -F psl -t "$T" -P "$W" "${args[@]}" > mm.psl
  same() { cmp -s "$1" "$2" && echo same || echo DIFFERENT; }
  echo "$c: default PAF vs 0.1.0: $(same mm.paf base.paf); -v vs 0.1.0: $(same mm.v base.v)" | tee -a "$OUT/summary.txt"
  for f in paf pafx pafm psl; do
    LC_ALL=C sort fg.$f > fg.s; LC_ALL=C sort mm.$f > mm.s
    n=$(LC_ALL=C comm -3 fg.s mm.s | wc -l)
    [ "$n" -gt 0 ] && LC_ALL=C diff fg.s mm.s | head -40 > "$OUT/$c.$f.diff"
    echo "$c $f: FastGA $(wc -l < fg.$f) lines, mmat $(wc -l < mm.$f), $n differ once sorted" | tee -a "$OUT/summary.txt"
  done
  cd /tmp && rm -rf "$W"
done
