#!/bin/bash
# mmat align's -F sam and cram against its own -F pafx on genome pairs (FastGA has no SAM), with
# the wall time and peak memory of each run, in one job. Per case, in node-local temp space:
#
#   mmat -F paf, pafx, sam --eqx, sam, sam --no-seq, cram and cram --no-seq (each a whole run);
#   samtools quickcheck on the SAM and CRAM; the CRAM read back by samtools view and mmst view;
#   samtools sort then calmd -e on the --eqx SAM; then alignsam_check.py on them all.
#
# Output in OUT: times.tsv (case, step, wall s, peak RSS KB, exit code), sizes.tsv (case,
# output, bytes), CASE.check.tsv (the checker's counts and first problems), summary.txt (a line
# per case: quickcheck, checker exit status).
#
#   MMST_TIMEOUT=1800 bq -n 8 -m 32G -t 4h -l 'samtools/1.20--h50ea8bc_0' -J as_bats -- \
#      bash alignsam_pairs.sh MMAT CHECKER OUT CASE...
# with a frozen binary; CASE is napi, pieris, napiself or bats (as cigar_pairs.sh), or
# fixtures:A.fa.gz:B.fa.gz for a pair of small files (fixtures:A.fa.gz: for one with itself).
set -uo pipefail
export TMPDIR=/tmp
MM=$(realpath "$1") CHECK=$(realpath "$2") OUT=$(realpath -m "$3"); shift 3
mkdir -p "$OUT"
T=${LSB_DJOB_NUMPROC:-8}
MMST=${MMST:-mmst}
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
    fixtures:*) IFS=: read -r _ A B <<< "$c"; A=$(realpath "$A"); [ -n "$B" ] && B=$(realpath "$B")
                c=fixtures$([ -z "$B" ] && echo _self) ;;
    *) echo "case: napi pieris napiself bats fixtures:A:B" >&2; exit 2 ;;
  esac
  W=$(mktemp -d /tmp/asam.XXXXXX)
  args=()
  for f in $A $B; do cp "$f" "$W/"; args+=("$(basename "$f")"); done
  cd "$W" || exit 1
  # the reference, B (or A with itself), plain for samtools and mmst
  zcat "${args[-1]}" > ref.fa && samtools faidx ref.fa
  # t STEP CMD...: CMD timed, its line in times.tsv
  t() {
    local n=$1; shift
    /usr/bin/time -f '%e %M' -o "$W/time" "$@"
    local rc=$?
    printf '%s\t%s\t%s\t%s\t%s\n' "$c" "$n" $(tail -1 "$W/time") "$rc" >> "$OUT/times.tsv"
    return $rc
  }
  t paf "$MM" align -t "$T" -P "$W" "${args[@]}" > x.paf
  t pafx "$MM" align -F pafx -t "$T" -P "$W" "${args[@]}" > x.pafx
  t sam_eqx "$MM" align -F sam --eqx -t "$T" -P "$W" "${args[@]}" > x.sam
  t sam "$MM" align -F sam -t "$T" -P "$W" "${args[@]}" > m.sam
  t sam_noseq "$MM" align -F sam --no-seq -t "$T" -P "$W" "${args[@]}" > n.sam
  t cram "$MM" align -F cram -t "$T" -P "$W" -o x.cram "${args[@]}"
  t cram_noseq "$MM" align -F cram --no-seq -t "$T" -P "$W" -o n.cram "${args[@]}"
  for f in x.paf x.pafx x.sam m.sam n.sam x.cram n.cram; do
    printf '%s\t%s\t%s\n' "$c" "$f" "$(stat -c %s "$f")" >> "$OUT/sizes.tsv"
  done
  qc=$(samtools quickcheck -v x.sam m.sam n.sam x.cram n.cram 2>&1 && echo ok)
  t cram_samtools samtools view -@ "$T" -T ref.fa x.cram > c1.sam
  # mmst 0.2.4 and before reload a whole reference sequence for each record of a slice over
  # several, keeping four: on these files (by query) hours for the bats, so MMST_TIMEOUT seconds
  # at most, then samtools' records stand in for its
  t cram_mmst timeout "${MMST_TIMEOUT:-0}" "$MMST" view -j "$T" -T ref.fa x.cram > c2.sam
  mm=read
  [ "$(tail -1 "$OUT/times.tsv" | cut -f5)" = 124 ] && { mm="TIMED OUT after $MMST_TIMEOUT s, not compared"; cp c1.sam c2.sam; }
  t calmd bash -c "samtools sort -@ $T -m 1G -O sam x.sam | samtools calmd -e - ref.fa > d.sam 2> d.err"
  # the CRAM without bases: as -F sam --no-seq's
  samtools view -T ref.fa n.cram > c3.sam
  grep -v '^@' n.sam | cmp -s - c3.sam && nq=same || nq=DIFFERENT
  python3 -I "$CHECK" x.pafx x.sam m.sam n.sam c1.sam c2.sam d.sam d.err ref.fa > "$OUT/$c.check.tsv"
  rc=$?
  echo "$c: $(wc -l < x.pafx) alignments; quickcheck: $qc; checker exit $rc; --no-seq CRAM vs SAM: $nq; mmst view: $mm; PAF columns 1-9 vs pafx: $(cmp -s <(cut -f1-9 x.paf) <(cut -f1-9 x.pafx) && echo same || echo DIFFERENT)" | tee -a "$OUT/summary.txt"
  cd /tmp && rm -rf "$W"
done
