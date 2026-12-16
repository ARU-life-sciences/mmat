#!/bin/bash
# mmat's FastGA 1.5 tests (tests/align.rs) against C FastGA 1.5.2 (tag v1.5.2, 7b3e108), built
# from github.com/thegenemyers/FASTGA with its Makefile in $FG. tests/data/align/fastga15.txt.gz
# was written by 1.5.2 (2026-12-15). (Until 2026-12-16 fastga151_paths.txt.gz kept the blocks
# where 1.5.1, tag v1.5.1 178afcb, differs: its -pafx/-pafm/-pafs/-pafS/-psl paths, FG-25, FG-26.)
#
#   FG=/path/to/FASTGA bash bench/fastga15_paf.sh fixtures [WORK]
#       writes tests/data/align/fastga15.txt.gz (blocks of FastGA's -v count lines and sorted
#       ALNtoPAF / ALNtoPSL lines on tests/data/align/a.fa.gz and b.fa.gz, unmasked, with -pafs /
#       -pafS cs:Z: tags, and with implicit FASTA lower-case and BED masks), which tests/align.rs
#       reads. FastGA works in a folder made in WORK (default $TMPDIR), whose path FastGA's -P
#       needs under 75 characters (FG-21).
#   FG=/path/to/FASTGA bash bench/fastga15_paf.sh counts [WORK]
#       writes tests/data/align/fastga.txt: FastGA's -v count lines on a with b, b with a and each
#       with itself at 1, 2 and 4 threads (GIXmake at as many; pairT1 ... selfbT4), and on a with
#       b and a with itself at one thread with -f4 -c60 -s400 (pairopts, selfopts), which
#       src/align/tests_fastga.rs and tests/align.rs read.
#
# FastGA must be on PATH as well when run by hand: FastGA calls its own GIXmake and ALNtoPAF.
#
# The quirks below are FG-27 to FG-32 in notes/fastga_review.md; all but 3 (FG-29, fixed in 1.5.2)
# are in 1.5.2 too. Three FastGA 1.5.1 (178afcb) command-line / GIXmake quirks that this script works around so the
# reference outputs reflect FastGA's actual index and merge algorithms:
#   1. FastGA's own front end ignores masks when given FASTA inputs: `FastGA -M a.fa.gz b.fa.gz`
#      calls `GIXmake` with no `#` argument, and `FastGA a.fa.gz '#a' ...` passes unquoted ` #%s`
#      to `system()` (FastGA.c:4771, 4815), where `/bin/sh` strips `#...` as a shell comment.
#      Masks take effect only through prebuilt indexes: `FAtoGDB`, `BEDtoANO` (for BED files),
#      `GIXmake ... '#MASK'`, then `FastGA -M a.gix [b.gix]`.
#   2. Masked `GIXmake` must run at `-T1`: at `-T > 1`, `setup_thread_with_masks` overwrites the
#      shared `MASK_ANO->masks[moff[ncntg]]` sentinel in place across threads without restoring it
#      at the end of each part (GIXmake.c:1007, 1087-1088, 1181), and after `short_GDB_fix` pads
#      `ncontig < NTHREADS` without extending `moff` (GIXmake.c:1820). At `-T1`, `lastm == nmasks`
#      is one past every real mask interval, so no interval is corrupted.
#   3. `ANOtoBED` prints scaffold names with contig-relative coordinates after `Read_ANO` has
#      subtracted `contig[c].sbeg` (ANO.c:487-488, ANOtoBED.c:138), shifting intervals after N/n
#      gaps; `GIXmake '#a'` reads `a.1ano` directly with true contig offsets (71 lines, 27,351
#      seeds), whereas feeding `ANOtoBED`'s 3-column intervals back through `BEDtoANO` gives the
#      shifted mask result (75 lines, 28,170 seeds; raw 6-column `ANOtoBED` output fails in
#      `BEDtoANO` on `# Provenance` headers and empty 4th-column label fields).
#
# Three more, found on real soft-masked genomes (rapae v napi, and V. murinus v P. auritus, with
# mmft dust plus windows as BED masks), where mmat keeps FastGA's intended masks rather than
# copying the bugs (each confirmed by mmat matching FastGA line for line once the bug is avoided):
#   4. `ANO_Union`'s `heapify` (ANO.c:661) promotes the larger child (`if (hl->beg > hr->beg)`
#      takes hl), so a union of three or more masks on one contig can take intervals out of order
#      and drop masking. With `<` there, FastGA's -M + dust + windows union = mmat's on rapae v
#      napi (251,258 lines, 118,735,162 seeds; stock FastGA 253,910 lines, 120,420,922 seeds).
#      The union fixtures below happen to be unaffected.
#   5. `Read_ANO` places each BED interval in the contig holding its start and never clips or
#      splits it (ANO.c:470-490), so the part of an interval past an N gap is not masked; mmat
#      clips intervals to every contig they cover. With the gaps cut out of the BED (bedtools
#      subtract), stock FastGA = mmat on the bats (1,108,116 lines; stock FastGA with the 38
#      windows that cross gaps: 1,108,380).
#   6. A `.1ano` made by `BEDtoANO` fails `GIXmake`'s check ("GDB structures not equivalent") when
#      the FASTA headers have descriptions after the name; give FastGA ID-only headers (mmft seq -i).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FG=${FG:?set FG to a FastGA v1.5.2 source/build directory}

for bin in FAtoGDB ANOtoBED BEDtoANO GIXmake FastGA ALNtoPAF ALNtoPSL; do
  if [ ! -x "$FG/$bin" ]; then
    echo "bench/fastga15_paf.sh: $FG/$bin not found (set FG=/path/to/FASTGA)" >&2
    exit 2
  fi
done

# Extract GIXmake's Sampled lines and FastGA's Total seeds / Total hits lines.
extract_counts() {
  tr '\r' '\n' "$@" | grep -E '^  (Sampled:|Total seeds =|Total hits over )'
}

mode=${1:-}; shift || true
case $mode in
fixtures)
  STAGE=${STAGE:-all}
  OUT=${OUT:-$REPO/tests/data/align/fastga15.txt.gz}
  W=$(mktemp -d "${1:-${TMPDIR:-/tmp}}/fg15.XXXXXX"); trap 'rm -rf "$W"' EXIT
  if [ ${#W} -gt 74 ]; then
    echo "FastGA's -P must be under 75 characters (FG-21): $W; give a shorter WORK" >&2
    exit 2
  fi
  F=$REPO/tests/data/align
  cp "$F/a.fa.gz" "$F/b.fa.gz" "$W/"
  export TMPDIR=$W

  emit() {
    local name=$1 file=$2
    echo ">$name" >> "$W/all"
    cat "$file" >> "$W/all"
  }
  emit_sorted() {
    local name=$1 file=$2
    echo ">$name" >> "$W/all"
    LC_ALL=C sort "$file" >> "$W/all"
  }

  (
    cd "$W"
    "$FG/FAtoGDB" a.fa.gz
    "$FG/FAtoGDB" b.fa.gz

    # --- 1. Unmasked FastGA 1.5.1 seeds, counts, PAF (-paf, -pafx, -pafm) and PSL ---
    "$FG/GIXmake" -v -T2 -P"$W" a.1gdb 2> gix_a_T2.err
    "$FG/GIXmake" -v -T2 -P"$W" b.1gdb 2> gix_b_T2.err

    "$FG/FastGA" -v -T2 -P"$W" -1:pair.1aln a.gix b.gix 2> pair_T2.err
    cat gix_a_T2.err gix_b_T2.err pair_T2.err | extract_counts > pair_T2.counts
    "$FG/ALNtoPAF" -T1 pair.1aln > pair.paf
    "$FG/ALNtoPAF" -x -T1 pair.1aln > pair.pafx
    "$FG/ALNtoPAF" -m -T1 pair.1aln > pair.pafm
    "$FG/ALNtoPSL" -T1 pair.1aln > pair.psl

    "$FG/FastGA" -T2 -P"$W" -1:swap.1aln b.gix a.gix 2> /dev/null
    "$FG/ALNtoPAF" -T1 swap.1aln > swap.paf

    "$FG/FastGA" -T1 -P"$W" -f4 -c60 -s400 -1:pairopts.1aln a.gix b.gix 2> /dev/null
    "$FG/ALNtoPAF" -T1 pairopts.1aln > pairopts.paf

    "$FG/FastGA" -v -T2 -P"$W" -1:selfa.1aln a.gix 2> selfa_T2.err
    cat gix_a_T2.err selfa_T2.err | extract_counts > selfa_T2.counts
    "$FG/ALNtoPAF" -T1 selfa.1aln > selfa.paf
    "$FG/ALNtoPSL" -T1 selfa.1aln > selfa.psl

    "$FG/FastGA" -v -T2 -P"$W" -1:selfb.1aln b.gix 2> selfb_T2.err
    cat gix_b_T2.err selfb_T2.err | extract_counts > selfb_T2.counts
    "$FG/ALNtoPAF" -T1 selfb.1aln > selfb.paf

    : > "$W/all"
    emit counts_pairT2 pair_T2.counts
    emit_sorted pair_paf pair.paf
    emit_sorted pair_pafx pair.pafx
    emit_sorted pair_pafm pair.pafm
    emit_sorted pair_psl pair.psl
    emit_sorted swap_paf swap.paf
    emit_sorted pairopts_paf pairopts.paf
    emit counts_selfaT2 selfa_T2.counts
    emit_sorted selfa_paf selfa.paf
    emit_sorted selfa_psl selfa.psl
    emit counts_selfbT2 selfb_T2.counts
    emit_sorted selfb_paf selfb.paf

    # --- 2. PAF cs:Z: tags (-pafs, -pafS, -pafxs, -pafmS) ---
    if [ "$STAGE" = "cs" ] || [ "$STAGE" = "all" ]; then
      "$FG/ALNtoPAF" -s -T1 pair.1aln > pair.pafs
      "$FG/ALNtoPAF" -S -T1 pair.1aln > pair.pafS
      "$FG/ALNtoPAF" -x -s -T1 pair.1aln > pair.pafxs
      "$FG/ALNtoPAF" -m -S -T1 pair.1aln > pair.pafmS
      "$FG/ALNtoPAF" -x -s -T1 swap.1aln > swap.pafxs
      "$FG/ALNtoPAF" -x -s -T1 selfa.1aln > selfa.pafxs

      emit_sorted pair_pafs pair.pafs
      emit_sorted pair_pafS pair.pafS
      emit_sorted pair_pafxs pair.pafxs
      emit_sorted pair_pafmS pair.pafmS
      emit_sorted swap_pafxs swap.pafxs
      emit_sorted selfa_pafxs selfa.pafxs
    fi

    # --- 3. Soft masking (-M implicit lower-case, BED masks, and their union) ---
    if [ "$STAGE" = "all" ]; then
      clean_gix() { rm -f a.gix b.gix .a.ktab* .b.ktab* .a.post* .b.post*; }

      printf "zA\t1000\t25000\nzA\t24000\t40000\n" > mask_a1.bed
      printf "zA\t39500\t55000\ntel\t500\t30000\n" > mask_a2.bed
      printf "zB\t2000\t35000\n" > mask_b1.bed
      "$FG/BEDtoANO" mask_a1.bed a.1gdb
      "$FG/BEDtoANO" mask_a2.bed a.1gdb
      "$FG/BEDtoANO" mask_b1.bed b.1gdb

      # 3a. Single BED on query only (overlapping intervals 1000..25000 and 24000..40000)
      clean_gix
      "$FG/GIXmake" -T1 -P"$W" a.1gdb "#mask_a1"
      "$FG/GIXmake" -T1 -P"$W" b.1gdb
      "$FG/FastGA" -v -T2 -P"$W" -M -1:mbed_a.1aln a.gix b.gix 2> mbed_a.err
      cat gix_a_T2.err gix_b_T2.err mbed_a.err | extract_counts > mbed_a.counts
      "$FG/ALNtoPAF" -T1 mbed_a.1aln > mbed_a.paf
      emit counts_mask_bed_a mbed_a.counts
      emit_sorted mask_bed_a_paf mbed_a.paf

      # 3b. Implicit FASTA lower-case (-M: a.fa.gz has a.1ano; b.fa.gz has no lower-case)
      clean_gix
      "$FG/GIXmake" -T1 -P"$W" a.1gdb "#a"
      "$FG/GIXmake" -T1 -P"$W" b.1gdb
      "$FG/FastGA" -v -T2 -P"$W" -M -1:mimp.1aln a.gix b.gix 2> mimp.err
      cat gix_a_T2.err gix_b_T2.err mimp.err | extract_counts > mimp.counts
      "$FG/ALNtoPAF" -T1 mimp.1aln > mimp.paf
      "$FG/ALNtoPAF" -x -s -T1 mimp.1aln > mimp.pafxs
      emit counts_mask_implicit mimp.counts
      emit_sorted mask_implicit_paf mimp.paf
      emit_sorted mask_implicit_pafxs mimp.pafxs

      # 3c. Multiple BED masks on both query and target (without implicit FASTA lower-case)
      clean_gix
      "$FG/GIXmake" -T1 -P"$W" a.1gdb "#mask_a1" "#mask_a2"
      "$FG/GIXmake" -T1 -P"$W" b.1gdb "#mask_b1"
      "$FG/FastGA" -T2 -P"$W" -M -1:mbeds.1aln a.gix b.gix 2> /dev/null
      "$FG/ALNtoPAF" -T1 mbeds.1aln > mbeds.paf
      emit_sorted mask_beds_paf mbeds.paf

      # 3d. Union of implicit FASTA lower-case + multiple BED masks (pairwise and self)
      clean_gix
      "$FG/GIXmake" -T1 -P"$W" a.1gdb "#a" "#mask_a1" "#mask_a2"
      "$FG/GIXmake" -T1 -P"$W" b.1gdb "#mask_b1"
      "$FG/FastGA" -v -T2 -P"$W" -M -1:munion.1aln a.gix b.gix 2> munion.err
      cat gix_a_T2.err gix_b_T2.err munion.err | extract_counts > munion.counts
      "$FG/ALNtoPAF" -T1 munion.1aln > munion.paf
      "$FG/ALNtoPAF" -x -s -T1 munion.1aln > munion.pafxs
      emit counts_mask_union munion.counts
      emit_sorted mask_union_paf munion.paf
      emit_sorted mask_union_pafxs munion.pafxs

      "$FG/FastGA" -v -T2 -P"$W" -M -1:mself.1aln a.gix 2> mself.err
      cat gix_a_T2.err mself.err | extract_counts > mself.counts
      "$FG/ALNtoPAF" -T1 mself.1aln > mself.paf
      emit counts_mask_self_union mself.counts
      emit_sorted mask_self_union_paf mself.paf

      # 3e. ANOtoBED's shifted contig-relative export, stripped to standard 3-column BED so
      #     BEDtoANO does not fail on # Provenance headers or empty 4th-column label fields
      clean_gix
      "$FG/ANOtoBED" a.1ano anotobed_raw.bed > /dev/null
      grep -v '^#' anotobed_raw.bed | cut -f1-3 > anotobed_a.bed
      "$FG/BEDtoANO" anotobed_a.bed a.1gdb
      "$FG/GIXmake" -T1 -P"$W" a.1gdb "#anotobed_a"
      "$FG/GIXmake" -T1 -P"$W" b.1gdb
      "$FG/FastGA" -v -T2 -P"$W" -M -1:manotobed.1aln a.gix b.gix 2> manotobed.err
      cat gix_a_T2.err gix_b_T2.err manotobed.err | extract_counts > manotobed.counts
      "$FG/ALNtoPAF" -T1 manotobed.1aln > manotobed.paf
      emit anotobed_a_bed anotobed_a.bed
      emit counts_mask_anotobed manotobed.counts
      emit_sorted mask_anotobed_paf manotobed.paf

      # --- 4. Seeding and alignment parameters (-S, -l, -i, and combined with -M) ---
      clean_gix
      "$FG/GIXmake" -T2 -P"$W" a.1gdb
      "$FG/GIXmake" -T2 -P"$W" b.1gdb

      "$FG/FastGA" -v -T2 -P"$W" -S -1:sym.1aln a.gix b.gix 2> sym.err
      cat gix_a_T2.err gix_b_T2.err sym.err | extract_counts > sym.counts
      "$FG/ALNtoPAF" -T1 sym.1aln > sym.paf
      emit counts_sym_pair sym.counts
      emit_sorted sym_pair_paf sym.paf

      "$FG/FastGA" -v -T2 -P"$W" -l500 -i.85 -1:li_pair.1aln a.gix b.gix 2> li_pair.err
      cat gix_a_T2.err gix_b_T2.err li_pair.err | extract_counts > li_pair.counts
      "$FG/ALNtoPAF" -x -s -T1 li_pair.1aln > li_pair.pafxs
      emit counts_li_pair li_pair.counts
      emit_sorted li_pair_pafxs li_pair.pafxs

      "$FG/FastGA" -v -T2 -P"$W" -l51 -i.55 -1:i55_l51.1aln a.gix b.gix 2> i55_l51.err
      cat gix_a_T2.err gix_b_T2.err i55_l51.err | extract_counts > i55_l51.counts
      "$FG/ALNtoPAF" -T1 i55_l51.1aln > i55_l51.paf
      emit counts_i55_l51 i55_l51.counts
      emit_sorted i55_l51_paf i55_l51.paf

      "$FG/FastGA" -v -T2 -P"$W" -l400 -i.85 -1:li_self.1aln a.gix 2> li_self.err
      cat gix_a_T2.err li_self.err | extract_counts > li_self.counts
      "$FG/ALNtoPSL" -T1 li_self.1aln > li_self.psl
      emit counts_li_self li_self.counts
      emit_sorted li_self_psl li_self.psl

      clean_gix
      "$FG/GIXmake" -T1 -P"$W" a.1gdb "#a"
      "$FG/GIXmake" -T1 -P"$W" b.1gdb
      "$FG/FastGA" -v -T2 -P"$W" -M -S -l250 -i.8 -1:msym.1aln a.gix b.gix 2> msym.err
      cat gix_a_T2.err gix_b_T2.err msym.err | extract_counts > msym.counts
      "$FG/ALNtoPAF" -x -s -T1 msym.1aln > msym.pafxs
      emit counts_msym msym.counts
      emit_sorted msym_pafxs msym.pafxs
    fi
  )

  gzip -9nc "$W/all" > "$OUT"
  echo "wrote $OUT ($(stat -c%s "$OUT") bytes, $(grep -c '^>' "$W/all") blocks)"
  ;;
counts)
  W=$(mktemp -d "${1:-${TMPDIR:-/tmp}}/fg15c.XXXXXX"); trap 'rm -rf "$W"' EXIT
  if [ ${#W} -gt 74 ]; then
    echo "FastGA's -P must be under 75 characters (FG-21): $W; give a shorter WORK" >&2
    exit 2
  fi
  F=$REPO/tests/data/align
  cp "$F/a.fa.gz" "$F/b.fa.gz" "$W/"
  export TMPDIR=$W PATH=$FG:$PATH
  (
    cd "$W"
    "$FG/FAtoGDB" a.fa.gz
    "$FG/FAtoGDB" b.fa.gz
    printf '# FastGA 1.5.2 (tag v1.5.2, 7b3e108) -v counts on a.fa.gz and b.fa.gz, by\n# bench/fastga15_paf.sh counts.\n' > all
    # one = NAME THREADS OPTIONS GENOME...: GIXmake's lines for each genome, then FastGA's
    one() {
      local name=$1 t=$2 o=$3 g x; shift 3
      g=(); for x in "$@"; do g+=("$x.gix"); done
      "$FG/FastGA" -v -T"$t" -P"$W" $o "${g[@]}" > /dev/null 2> "$name.err"
      echo ">$name" >> all
      for x in "$@"; do extract_counts < "gix_$x.err"; done >> all
      extract_counts < "$name.err" >> all
    }
    for t in 1 2 4; do
      for x in a b; do "$FG/GIXmake" -v -T"$t" -P"$W" "$x.1gdb" 2> "gix_$x.err"; done
      one "pairT$t" "$t" "" a b; one "swapT$t" "$t" "" b a; one "selfaT$t" "$t" "" a; one "selfbT$t" "$t" "" b
    done
    for x in a b; do "$FG/GIXmake" -v -T1 -P"$W" "$x.1gdb" 2> "gix_$x.err"; done
    one pairopts 1 "-f4 -c60 -s400" a b; one selfopts 1 "-f4 -c60 -s400" a
  )
  cp "$W/all" "$F/fastga.txt"
  echo "wrote $F/fastga.txt ($(grep -c '^>' "$F/fastga.txt") cases)"
  ;;
*)
  sed -n '2,30p' "$0" >&2
  exit 2
  ;;
esac
