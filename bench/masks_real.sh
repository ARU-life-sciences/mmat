#!/bin/bash
# Masks and FastGA 1.5.2's -S, -l, -i on real genome pairs (pieris, bats, as speed_ab.sh; napiself
# for `ab`), on copies of the genomes in node-local temp space, at 8 threads.
#
#   bq -n 8 -m 8G -t 6h -J mfg -- bash masks_real.sh fastga OUT MMAT CASE PART      (mmat --fastga 1.5.2)
#       mmat against FastGA 1.5.2, its lines sorted, and the seed totals of -v. FG is a FastGA
#       1.5.2 build (tag v1.5.2, 7b3e108; FastGA calls its own GIXmake and ALNtoPAF, so FG goes on
#       PATH). Masks reach FastGA only through prebuilt indexes (FAtoGDB, BEDtoANO, GIXmake '#M',
#       FastGA -M a.gix b.gix), made at -T1 (fastga15_paf.sh, quirks 1 and 2). PART:
#         M      -M (lower case on both genomes); FastGA also on -T8 indexes, which differ (quirk 2)
#         bed    two BED masks on A (mmft dust; the first 20 kb of every fifth 100 kb window, with
#                N runs cut out), no lower case
#         union  -M plus both BED masks. Needs FG with quirk 4 fixed (ANO.c:661, `<` for `>`):
#                stock FastGA drops masking where 3 or more masks overlap on a contig
#         opts   -S; -l500 -i.85; -l200 -i.6; -M -S -l250 -i.8
#         v12    --fastga 1.2 against FastGA 1.2 (FG12, module fastga/1.2-c1): -S; -S -l300 -i.8
#       BED masks need ID-only FASTA headers (quirk 6), so bed and union rewrite them (mmft seq -i).
#       The windows cross no N run, as FastGA keeps a BED interval whole in the contig of its start
#       (quirk 5); mmat clips it at the gap, as GIXmake's own lower-case masks are.
#       One line per comparison in OUT/CASE.PART.tsv; times and peak kB in OUT/CASE.PART.time.
#
#   bq -n 8 -m 8G -t 3h -J mab -- bash masks_real.sh ab OUT BASE NEW CASE
#       two mmat builds on masks: -M; BED masks alone (dust on A; windows that do cross N runs on
#       B, 30 kb either side of each); all of them with -M; none; NEW's -M at 3 threads. Exit code,
#       md5, lines, wall s and peak kB of each, and whether NEW's PAF is BASE's byte for byte, in
#       OUT/CASE.ab.txt; then BASE, NEW, BASE, NEW with -M and without, MMAT_TIMES=1 (their phases).
#
# 2026-12-14, on the bats: masks as FastGA's in every part (bed with stock FastGA, union with
# quirk 4 fixed; 993,265 -M lines); `ab` of the mask bitmap against e0dc8da the same in 18 of 18,
# -M 182-194 s before and 124-128 s after (unmasked 129-140 s).
# 2026-12-16, mmat --fastga 1.5.2 against FastGA 1.5.2: the same -pafx lines and seed totals on
# pieris M (262,180 lines), pieris opts (all four) and bats M (993,265), with -T1 indexes.
set -uo pipefail
D=/lustre/scratch122/tol/data
NA=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
FG12=${FG12:-/software/treeoflife/shpc/0.1.26/wrapper/quay.io/sanger-tol/fastga/1.2-c1/bin}
MMFT=${MMFT:-mmft}; BEDTOOLS=${BEDTOOLS:-bedtools}
T=8
mode=${1:-}; shift || true
genomes() {
  case $1 in
    pieris) A=$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz; B=$NA ;;
    napiself) A=$NA; B= ;;
    bats) A=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
          B=$D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz ;;
    *) echo "case: pieris bats (napiself for ab)" >&2; exit 2 ;;
  esac
}
W=$(mktemp -d /tmp/masks_real.XXXXXX); trap 'rm -rf "$W"' EXIT
export TMPDIR=/tmp
seeds() { tr '\r' '\n' < "$1" | grep -m1 -o 'Total seeds = [0-9,]*' | tr -dc '0-9'; }
# windows G: the first 20 kb of every fifth 100 kb window of G, as BED
windows() { $MMFT windows -W 100k -b "$1" 2>/dev/null | awk -v OFS='\t' 'NR%5==0 {e=$2+20000; if (e>$3) e=$3; print $1,$2,e}'; }

case $mode in
fastga)
  O=$(realpath -m "$1") MM=$(realpath "$2") CASE=$3 PART=$4
  [ -x "${FG:-}/FastGA" ] || { echo "FG must be a FastGA 1.5.2 build" >&2; exit 2; }
  export PATH=$FG:$PATH; genomes $CASE; mkdir -p "$O"
  OUT=$O/$CASE.$PART.tsv TM=$O/$CASE.$PART.time; : > $OUT; : > $TM; cd $W
  cp $A a.fa.gz; cp $B b.fa.gz
  if [ $PART = bed ] || [ $PART = union ]; then
    for g in a b; do $MMFT seq -i -o $g.id.fa.gz $g.fa.gz 2>/dev/null && mv $g.id.fa.gz $g.fa.gz; done
  fi
  echo "# $(hostname) $(date) $CASE $PART; FastGA $FG; mmat $MM" >> $OUT
  tm() { local n=$1; shift; /usr/bin/time -f "$n	%e	%M" -a -o $TM "$@"; }
  # cmpr NAME FASTGA.paf FASTGA.v MMAT.paf MMAT.v: the same lines once sorted? and the seed totals
  cmpr() {
    LC_ALL=C sort "$2" > s1; LC_ALL=C sort "$4" > s2
    local o1 o2 r; o1=$(LC_ALL=C comm -23 s1 s2 | wc -l); o2=$(LC_ALL=C comm -13 s1 s2 | wc -l)
    [ "$o1$o2" = 00 ] && r=same || { r=DIFF; LC_ALL=C comm -23 s1 s2 | head -5 | cut -c1-300 > $O/$CASE.$1.only_fastga; LC_ALL=C comm -13 s1 s2 | head -5 | cut -c1-300 > $O/$CASE.$1.only_mmat; }
    printf '%s\t%s\t%s\t%s\tonly_fastga=%s\tonly_mmat=%s\tseeds_fastga=%s\tseeds_mmat=%s\n' "$1" "$(wc -l < s1)" "$(wc -l < s2)" $r $o1 $o2 "$(seeds $3)" "$(seeds $5)" >> $OUT
    rm -f s1 s2
  }
  gdb() { tm fatogdb FAtoGDB a.fa.gz; tm fatogdb FAtoGDB b.fa.gz; }
  # gix GENOME THREADS [MASK...]: (re)build GENOME's index with these masks
  gix() { local g=$1 t=$2; shift 2; rm -f $g.gix .$g.ktab* .$g.post*; tm "gixmake_${g}_T$t" GIXmake -T$t -P$W $g "$@"; }
  fg() { local n=$1; shift; tm "fastga_$n" FastGA -v -T$T -P$W -pafx "$@" a.gix b.gix > fg_$n.paf 2> fg_$n.v; }
  mm() { local n=$1; shift; tm "mmat_$n" $MM align --fastga 1.5.2 -v -t $T -F pafx "$@" a.fa.gz b.fa.gz > mm_$n.paf 2> mm_$n.v; }
  beds() {
    command -v "$BEDTOOLS" > /dev/null || { echo "masks_real.sh: no $BEDTOOLS (set BEDTOOLS)" >&2; exit 2; }
    $MMFT dust a.fa.gz > dust.bed 2>/dev/null
    $MMFT gaps a.fa.gz 2>/dev/null | cut -f1-3 > gaps.bed
    windows a.fa.gz > w.bed; $BEDTOOLS subtract -a w.bed -b gaps.bed > win.bed
    echo "# dust.bed $(wc -l < dust.bed) intervals, win.bed $(wc -l < win.bed) ($(wc -l < w.bed) before cutting out N runs)" >> $OUT
    BEDtoANO dust.bed a.1gdb >> $O/$CASE.$PART.log 2>&1; BEDtoANO win.bed a.1gdb >> $O/$CASE.$PART.log 2>&1
  }
  case $PART in
    M)
      gdb; gix a 1 '#a'; gix b 1 '#b'
      fg M_T1 -M; mm M -M; cmpr M_gixT1 fg_M_T1.paf fg_M_T1.v mm_M.paf mm_M.v
      gix a 8 '#a'; gix b 8 '#b'
      fg M_T8 -M; cmpr M_gixT8 fg_M_T8.paf fg_M_T8.v mm_M.paf mm_M.v ;;
    bed)
      gdb; beds; gix a 1 '#dust' '#win'; gix b 1
      fg bed -M; mm bed --mask-query dust.bed --mask-query win.bed; cmpr bed fg_bed.paf fg_bed.v mm_bed.paf mm_bed.v ;;
    union)
      gdb; beds; gix a 1 '#a' '#dust' '#win'; gix b 1 '#b'
      fg union -M; mm union -M --mask-query dust.bed --mask-query win.bed; cmpr union fg_union.paf fg_union.v mm_union.paf mm_union.v ;;
    opts)
      gdb; gix a 8; gix b 8
      fg S -S; mm S -S; cmpr S fg_S.paf fg_S.v mm_S.paf mm_S.v
      fg l500i85 -l500 -i.85; mm l500i85 -l 500 -i 0.85; cmpr l500_i85 fg_l500i85.paf fg_l500i85.v mm_l500i85.paf mm_l500i85.v
      fg l200i60 -l200 -i.6; mm l200i60 -l 200 -i 0.6; cmpr l200_i60 fg_l200i60.paf fg_l200i60.v mm_l200i60.paf mm_l200i60.v
      gix a 1 '#a'; gix b 1 '#b'
      fg MSli -M -S -l250 -i.8; mm MSli -M -S -l 250 -i 0.8; cmpr M_S_l250_i80 fg_MSli.paf fg_MSli.v mm_MSli.paf mm_MSli.v ;;
    v12)
      f12() { local n=$1; shift; tm "fastga12_$n" $FG12/FastGA -v -T$T -P$W -1:$n.1aln "$@" a.fa.gz b.fa.gz 2> fg_$n.v; tm "alntopaf12_$n" $FG12/ALNtoPAF -x -T$T $n.1aln > fg_$n.paf; }
      m12() { local n=$1; shift; tm "mmat12_$n" $MM align --fastga 1.2 -v -t $T -F pafx "$@" a.fa.gz b.fa.gz > mm_$n.paf 2> mm_$n.v; }
      f12 S -S; m12 S -S; cmpr v12_S fg_S.paf fg_S.v mm_S.paf mm_S.v
      f12 Sli -S -l300 -i.8; m12 Sli -S -l 300 -i 0.8; cmpr v12_S_l300_i80 fg_Sli.paf fg_Sli.v mm_Sli.paf mm_Sli.v ;;
    *) echo "part: M bed union opts v12" >&2; exit 2 ;;
  esac
  echo "# done $(date)" >> $OUT ;;
ab)
  O=$(realpath -m "$1") OLD=$(realpath "$2") NEW=$(realpath "$3") CASE=$4
  genomes $CASE; mkdir -p "$O"; OUT=$O/$CASE.ab.txt; : > $OUT; cd $W
  cp $A a.fa.gz; G=(a.fa.gz); [ -n "$B" ] && { cp $B b.fa.gz; G+=(b.fa.gz); }
  echo "# $(hostname) $(date) $(nproc) cpus; base $OLD $(md5sum < $OLD | cut -c1-8); new $NEW $(md5sum < $NEW | cut -c1-8)" >> $OUT
  for g in "${G[@]}"; do
    n=${g%.fa.gz}
    $MMFT dust $g > dust_$n.bed 2>/dev/null
    windows $g > win_$n.bed
    $MMFT len $g 2>/dev/null > len_$n.tsv
    $MMFT gaps $g 2>/dev/null | awk -v OFS='\t' 'NR==FNR {L[$1]=$2; next} $3-$2>=10 {s=$2-30000; if (s<0) s=0; e=$3+30000; if (e>L[$1]) e=L[$1]; print $1,s,e}' len_$n.tsv - >> win_$n.bed
    echo "# masks $n: dust $(wc -l < dust_$n.bed) intervals, win $(wc -l < win_$n.bed)" >> $OUT
  done
  t=b; [ -z "$B" ] && t=a
  declare -A C=(
    [M]="-M"
    [dust_q]="--mask-query dust_a.bed"
    [win_t]="--mask-target win_$t.bed"
    [union]="-M --mask-query dust_a.bed --mask-query win_a.bed --mask-target dust_$t.bed --mask-target win_$t.bed"
    [plain]=""
  )
  [ -z "$B" ] && { C[dust_q]="--mask dust_a.bed"; unset 'C[win_t]'; C[union]="-M --mask dust_a.bed --mask win_a.bed"; }
  run() { # NAME BIN THREADS ARGS...
    local n=$1 bin=$2 th=$3; shift 3
    /usr/bin/time -f "%e %M" -o t.$n $bin align -t $th "$@" "${G[@]}" > o.$n 2> e.$n; echo "$? $(md5sum < o.$n | cut -c1-12) $(wc -l < o.$n) $(cat t.$n)"
  }
  $NEW align -t $T "${G[@]}" > /dev/null 2>&1   # warm-up
  printf "%-8s %-4s %-40s %-40s %s\n" case thr base new same >> $OUT
  for c in M dust_q win_t union plain; do
    [ -n "${C[$c]+x}" ] || continue
    o=$(run old_$c $OLD $T ${C[$c]}); n=$(run new_$c $NEW $T ${C[$c]})
    s=no; [ "$(cut -d' ' -f1 <<< "$o")" = 0 ] && cmp -s o.old_$c o.new_$c && s=yes
    printf "%-8s %-4s %-40s %-40s %s\n" $c $T "$o" "$n" $s >> $OUT
    rm -f o.old_$c; [ $c = M ] || rm -f o.new_$c
  done
  n=$(run new_M3 $NEW 3 -M); s=no; cmp -s o.new_M o.new_M3 && s=yes
  printf "%-8s %-4s %-40s %-40s %s\n" M 3 "(new at $T threads)" "$n" $s >> $OUT
  echo "# fields: exit md5 lines wall_s peak_kB" >> $OUT; rm -f o.*
  for rep in 1 2; do for v in base new; do for m in M plain; do
    bin=$OLD; [ $v = new ] && bin=$NEW; args=(); [ $m = M ] && args=(-M)
    echo "== $v $m rep $rep" >> $OUT
    /usr/bin/time -f "total %e s, peak %M kB, user %U s, sys %S s" -o t.txt env MMAT_TIMES=1 $bin align -v -t $T "${args[@]}" "${G[@]}" > /dev/null 2> e.txt
    grep -E '^mmat: (index scan|tables and merge|chains \(|PAF)' e.txt | sed -E 's/ \(peak .*//' >> $OUT; cat t.txt >> $OUT
  done; done; done ;;
*) sed -n '2,/^set /p' "$0" | sed '$d' >&2; exit 2 ;;
esac
