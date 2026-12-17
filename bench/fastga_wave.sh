#!/bin/bash
# FastGA's local aligner (align.c's Local_Alignment; 1.5.2's, which answers the fixture's 300 cases
# as 1.2's did) on random cases from fastga_wave.py, run by FastGA's own C through fastga_wave.c:
# the oracle for mmat's src/align/wave.rs.
#
#   bash bench/fastga_wave.sh FASTGA_SRC fixture
#       writes tests/data/align/fastga_wave.fa.gz (300 cases from seed 1, lengths at 0.3)
#       and fastga_wave.tsv, which `cargo test` checks
#   bash bench/fastga_wave.sh FASTGA_SRC repro
#       FG-22, FG-23 and FG-24 on tests/data/align/fastga_wave_fg.fa: AddressSanitizer's report of
#       align.c's reads outside A and B, cases FastGA never finishes or crashes on, and FastGA's
#       answers with a base or a 4 after A's end
#   bash bench/fastga_wave.sh FASTGA_SRC speed SEED N SCALE TESTBIN [ROUNDS]
#       seconds spent aligning N cases, FastGA's C and then mmat's port, ROUNDS times (default 3)
#   bash bench/fastga_wave.sh FASTGA_SRC fuzz SEED N SCALE OUT TESTBIN
#       N cases from SEED; FastGA's answers from the driver built with FastGA's flags and from an
#       AddressSanitizer build, which names the cases where FastGA reads outside its buffers (its
#       answer there is not defined) and must agree on the rest; a case FastGA never finishes
#       or crashes on (FG-23) is stopped after a minute, or restarted after, and counted as not
#       defined too. Then TESTBIN, a frozen
#       `cargo test --release --lib --no-run` binary, runs mmat's port on them, setting apart
#       those cases and FG-23's. Appends a line to OUT/summary.tsv (seed, cases, cases outside the
#       buffers, cases hung or crashed, builds agree elsewhere, mmat result, its report) and keeps
#       the cases and outputs in OUT/fail.SEED when anything is off, or the undefined cases in
#       OUT/undefined.SEED.fa.gz. KINDS=long (say) draws only those kinds of case. Run under LSF with TMPDIR=/tmp
#       (see bench/README.md).
#
# FASTGA_SRC: FastGA v1.5.2's source (only align.c, gene_core.c and their headers are used; 1.2's
# Local_Alignment returned a Path *, so fastga_wave.c before 2026-12-16 builds against 1.2).
set -euo pipefail
SRC=$(realpath "$1")
MODE=$2
REPO=$(cd "$(dirname "$0")/.." && pwd)
W=$(mktemp -d "${TMPDIR:-/tmp}/fastga_wave.XXXXXX")
trap 'rm -rf "$W"' EXIT
# the same flags as FastGA's Makefile, so align.c is compiled as in FastGA
gcc -O3 -Wall -Wextra -Wno-unused-result -fno-strict-aliasing -I"$SRC" -o "$W/wave" \
  "$REPO/bench/fastga_wave.c" "$SRC/align.c" "$SRC/gene_core.c" -lz -lm -lpthread 2> "$W/gcc.err" ||
  { cat "$W/gcc.err" >&2; exit 1; }

# drive BIN IN OUT ERR: BIN over the cases in IN, answers to OUT and stderr to ERR; a case that
# times out (FastGA looping, FG-23) gets the answer "hung", one that crashes it "crashed", and
# BIN starts again after it
drive() {
  local bin=$1 in=$2 out=$3 err=$4 rc c what
  : > "$out"; : > "$err"; cp "$in" "$W/rest.fa"
  while true; do
    rc=0; "$bin" < "$W/rest.fa" >> "$out" 2>> "$err" || rc=$?
    if [ $rc -eq 0 ] && [ "$(tail -1 "$err")" = "fastga_wave: done" ]; then break; fi
    if [ $rc -eq 3 ]; then what=hung
    elif [ $rc -eq 0 ] || [ $rc -ge 128 ]; then what=crashed
    else echo "$bin failed (exit $rc)" >&2; exit 1; fi
    c=$(grep '^case ' "$err" | tail -1 | cut -d' ' -f2)
    printf '%s\t%s\n' "$c" "$what" >> "$out"
    awk -v n="$c" '/^>/ {split(substr($0, 2), h, ","); m = h[1]; sub(/\.b$/, "", m)
                         if (seen && m != n) on = 1; if (m == n) seen = 1} on' "$W/rest.fa" > "$W/rest2.fa"
    mv "$W/rest2.fa" "$W/rest.fa"
  done
}

case $MODE in
fixture)
  python3 -I "$REPO/bench/fastga_wave.py" 1 300 0.3 > "$W/cases.fa"
  "$W/wave" < "$W/cases.fa" 2> /dev/null > "$REPO/tests/data/align/fastga_wave.tsv"
  gzip -n -9 -c "$W/cases.fa" > "$REPO/tests/data/align/fastga_wave.fa.gz"
  echo "$(wc -l < "$REPO/tests/data/align/fastga_wave.tsv") cases written to $REPO/tests/data/align"
  ;;
fuzz)
  SEED=$3 N=$4 SCALE=$5 OUT=$(realpath "$6") TESTBIN=$(realpath "$7")
  mkdir -p "$OUT"
  gcc -O1 -g -fsanitize=address -fsanitize-recover=address -fno-omit-frame-pointer -fno-strict-aliasing \
    -I"$SRC" -o "$W/wave_asan" "$REPO/bench/fastga_wave.c" "$SRC/align.c" "$SRC/gene_core.c" -lz -lm \
    -lpthread 2> /dev/null
  python3 -I "$REPO/bench/fastga_wave.py" "$SEED" "$N" "$SCALE" ${KINDS:+"$KINDS"} > "$W/cases.fa"
  drive "$W/wave" "$W/cases.fa" "$W/fastga.tsv" "$W/fastga.err"
  # leak checking off (FastGA's work storage is never freed, and the check cuts the output
  # short); going on after an error, the driver's "case NAME" lines put each report to its case,
  # and errors leave the exit status alone (drive reads it)
  export ASAN_OPTIONS=detect_leaks=0:halt_on_error=0:exitcode=0
  drive "$W/wave_asan" "$W/cases.fa" "$W/asan.tsv" "$W/asan.err"
  # FastGA's answer is not defined where it read outside its buffers or never finished
  awk '/^case /{c = $2} /ERROR: AddressSanitizer/{print c}' "$W/asan.err" | sort -u > "$W/outside.txt"
  awk -F'\t' '$2 == "hung" || $2 == "crashed" {print $1}' "$W/fastga.tsv" "$W/asan.tsv" | sort -u > "$W/hung.txt"
  sort -u "$W/outside.txt" "$W/hung.txt" > "$W/undefined.txt"
  outside=$(wc -l < "$W/outside.txt")
  hung=$(wc -l < "$W/hung.txt")
  # the two builds must agree wherever FastGA stayed inside its buffers
  same=$(awk -F'\t' 'NR == FNR {u[$1]; next} !($1 in u)' "$W/undefined.txt" "$W/fastga.tsv" |
         cmp -s - <(awk -F'\t' 'NR == FNR {u[$1]; next} !($1 in u)' "$W/undefined.txt" "$W/asan.tsv") &&
         echo yes || echo no)
  if MMAT_WAVE_CASES="$W/cases.fa" MMAT_WAVE_EXPECTED="$W/fastga.tsv" MMAT_WAVE_UNDEFINED="$W/undefined.txt" \
     "$TESTBIN" align::wave::tests::matches_fastga_more --ignored --nocapture > "$W/test.out" 2>&1; then
    result=ok
  else
    result=FAILED
  fi
  # (on one core libtest names the test first, on the same line)
  report=$(grep -oE '[0-9]+ cases \(.*' "$W/test.out" | head -1 || true)
  cp "$W/test.out" "$OUT/test.$SEED.out"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$SEED" "$(wc -l < "$W/fastga.tsv")" "$outside" "$hung" "$same" \
    "$result" "$report" >> "$OUT/summary.tsv"
  if [ "$result" != ok ] || [ "$same" != yes ]; then
    mkdir -p "$OUT/fail.$SEED"
    gzip -c "$W/cases.fa" > "$OUT/fail.$SEED/cases.fa.gz"
    cp "$W/fastga.tsv" "$W/asan.tsv" "$W/asan.err" "$W/outside.txt" "$W/hung.txt" "$W/test.out" "$OUT/fail.$SEED/"
  elif [ "$outside" != 0 ]; then
    # the cases FastGA cannot answer, to study
    awk -v f="$W/undefined.txt" 'BEGIN {while ((getline n < f) > 0) u[n]}
         /^>/ {split(substr($0, 2), h, ","); n = h[1]; sub(/\.b$/, "", n); keep = (n in u)} keep' \
      "$W/cases.fa" | gzip -c > "$OUT/undefined.$SEED.fa.gz"
  fi
  echo "seed $SEED: $result; FastGA outside its buffers in $outside, hung or crashed in $hung; builds agree elsewhere: $same"
  ;;
repro)
  # FG-22 (fixed in FastGA 1.5) and FG-23 (notes/fastga_review.md): where align.c reads outside A, and FastGA's
  # answers with a base and with a 4 in the byte after A's closing 4
  for v in "exact -DEXACT_A" "base" "four -DSTALE=4"; do
    set -- $v
    gcc -O1 -g -fsanitize=address -fsanitize-recover=address -fno-omit-frame-pointer \
      -fno-strict-aliasing ${2:-} -I"$SRC" -o "$W/wave_$1" "$REPO/bench/fastga_wave.c" "$SRC/align.c" \
      "$SRC/gene_core.c" -lz -lm -lpthread 2> /dev/null
  done
  F=$REPO/tests/data/align/fastga_wave_fg.fa
  export ASAN_OPTIONS=detect_leaks=0:halt_on_error=0:exitcode=0 WAVE_ALARM=5
  for v in "exact:A's buffer exactly its length plus the two 4s" \
           "base:a base after A's closing 4" "four:a 4 after A's closing 4"; do
    echo "${v#*:}: answers (name, abpos, aepos, bbpos, bepos, diffs; hung after 5 s, or crashed)"
    drive "$W/wave_${v%%:*}" "$F" "$W/out" "$W/err"
    cut -f1-6 "$W/out" | sed 's/^/  /'
    echo "  and AddressSanitizer's reports:"
    awk '/^case /{c = $2} /READ of size/{sub(/ at 0x.*/, ""); r = $0} /SEGV on/{r = "crashed (SEGV)"}
         /#0 .*align.c/{sub(/.*align.c/, "align.c"); print "  " c ": " r " at " $0}
         /located .* bytes/{sub(/^0x[0-9a-f]+ /, ""); print "    " $0}' "$W/err" | uniq
  done
  ;;
speed)
  # time in the aligner alone, FastGA's C against TESTBIN's port, on the same cases, alternating
  SEED=$3 N=$4 SCALE=$5 TESTBIN=$(realpath "$6") ROUNDS=${7:-3}
  python3 -I "$REPO/bench/fastga_wave.py" "$SEED" "$N" "$SCALE" ${KINDS:+"$KINDS"} > "$W/all.fa"
  # without the cases FastGA never finishes (FG-23)
  drive "$W/wave" "$W/all.fa" "$W/all.tsv" "$W/all.err"
  awk -F'\t' '$2 == "hung" || $2 == "crashed" {print $1}' "$W/all.tsv" > "$W/hung.txt"
  awk -v f="$W/hung.txt" 'BEGIN {while ((getline n < f) > 0) u[n]}
       /^>/ {split(substr($0, 2), h, ","); n = h[1]; sub(/\.b$/, "", n); keep = !(n in u)} keep' \
    "$W/all.fa" > "$W/cases.fa"
  grep -v -P '\t(hung|crashed)$' "$W/all.tsv" > "$W/fastga.tsv" || true
  echo "# $(grep -c '^>' "$W/cases.fa" | awk '{print $1 / 2}') cases ($(wc -l < "$W/hung.txt") left out, never finished)"
  for r in $(seq "$ROUNDS"); do
    WAVE_TIME=1 "$W/wave" < "$W/cases.fa" 2>&1 > /dev/null | grep -o '[0-9.]* s in' | sed "s/ s in//; s/^/$r\tfastga\t/"
    MMAT_WAVE_CASES="$W/cases.fa" MMAT_WAVE_EXPECTED="$W/fastga.tsv" "$TESTBIN" \
      align::wave::tests::matches_fastga_more --ignored --nocapture 2>&1 |
      grep -o '([0-9.]* s aligning)' | tr -d '()' | sed "s/ s aligning//; s/^/$r\tmmat\t/" || true
  done
  ;;
*)
  echo "unknown mode: $MODE (fixture, fuzz, repro or speed)" >&2
  exit 1
  ;;
esac
