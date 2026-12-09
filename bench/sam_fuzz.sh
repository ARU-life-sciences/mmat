#!/bin/bash
# Differential fuzz of mmat search --format sam against blastn -task dc-megablast -outfmt '17 SQ SR'
# (database made with -parse_seqids, queries read with -parse_deflines): each output must equal
# blastn's byte for byte apart from the @PG line. MODE edge, repeat or chunk makes cases with
# search_fuzz.py (one sequence; see there); MODE multi with sam_fuzz.py (several named sequences,
# lower case, N and IUPAC letters, queries with no hit, cases with no hits at all), where the
# tabular output is compared too. Usage, from the Lustre bench dir:
#   bq -a 1-8 -m 2G -t 4h -J sam_fuzz -- /software/team301/mmat/bench/sam_fuzz.sh multi 25 OUT BIN...
# runs seeds (LSB_JOBINDEX-1)*25 .. +24. OUT/results.tsv gets one line per case, binary and format
# (mode, seed, binary, format, identical|differ, blastn lines, mmat lines); a case that differs is
# kept in OUT/MODE.SEED. With SEEDS="3 17" in the environment, only those seeds are run.
set -uo pipefail
[ -n "${LSB_JOBID:-}" ] && export TMPDIR=/tmp   # node-local in jobs
MODE=$1; N=$2; OUT=$3; shift 3
HERE=$(cd "$(dirname "$0")" && pwd)
BL=/software/team301/ncbi-blast-2.16.0+/bin
mkdir -p "$OUT"
i=${LSB_JOBINDEX:-1}
SEEDS=${SEEDS:-$(seq $(( (i - 1) * N )) $(( i * N - 1 )))}
W=$(mktemp -d "${TMPDIR:-/tmp}/mmat_samfuzz.XXXXXX"); trap 'rm -rf "$W"' EXIT
nopg() { grep -v '^@PG' || true; }
compare() {  # compare FORMAT BLAST_OUT MMAT_OUT BINARY
  local st
  if cmp -s "$2" "$3"; then st=identical; else st=differ; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$MODE" "$s" "$(basename "$4")" "$1" $st \
    "$(wc -l < "$2")" "$(wc -l < "$3")" >> "$OUT/results.tsv"
  if [ $st = differ ]; then
    local d="$OUT/$MODE.$s"; mkdir -p "$d"
    cp "$W/q.fa" "$d/"; [ "$MODE" = multi ] && cp "$W/g.fa" "$d/"
    cp "$2" "$d/blast.$1"; cp "$3" "$d/$(basename "$4").$1"
  fi
}
for s in $SEEDS; do
  if [ "$MODE" = multi ]; then
    python3 -I "$HERE/sam_fuzz.py" "$s" "$W" || exit 1
  else
    python3 -I "$HERE/search_fuzz.py" "$MODE" "$s" "$W" || exit 1
  fi
  $BL/makeblastdb -in "$W/g.fa" -dbtype nucl -parse_seqids -out "$W/db" > /dev/null || exit 1
  $BL/blastn -task dc-megablast -db "$W/db" -query "$W/q.fa" -parse_deflines -outfmt '17 SQ SR' \
    -num_threads 1 > "$W/blast.sam" || exit 1
  nopg < "$W/blast.sam" > "$W/blast.sam.nopg"
  if [ "$MODE" = multi ]; then
    $BL/blastn -task dc-megablast -db "$W/db" -query "$W/q.fa" -outfmt 6 -num_threads 1 > "$W/blast.tsv" || exit 1
  fi
  for b in "$@"; do
    "$b" search --format sam -t 1 "$W/q.fa" "$W/g.fa" > "$W/mmat.sam" || exit 1
    nopg < "$W/mmat.sam" > "$W/mmat.sam.nopg"
    compare sam "$W/blast.sam.nopg" "$W/mmat.sam.nopg" "$b"
    if [ "$MODE" = multi ]; then
      "$b" search -t 1 "$W/q.fa" "$W/g.fa" > "$W/mmat.tsv" || exit 1
      compare tsv "$W/blast.tsv" "$W/mmat.tsv" "$b"
    fi
  done
  rm -f "$W"/db.* "$W"/g.fa
done
