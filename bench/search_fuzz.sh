#!/bin/bash
# Differential fuzz of mmat search against blastn -task TASK (from the environment, default
# dc-megablast; also blastn, blastn-short), each with its default e-value, on cases made by
# search_fuzz.py: random genomes with mutated copies of the queries planted across mmat's
# piece edges (MODE edge; MODE repeat with tandem-repeat queries; MODE short with queries of
# 18-90 letters) or BLAST's subject chunks (MODE chunk). Every binary given is run on
# every case; each output must equal blastn's byte for byte. Usage, from the Lustre bench dir:
#   bq -a 1-8 -m 2G -t 4h -J fuzz_chunk -- /software/team301/mmat/bench/search_fuzz.sh chunk 25 OUT BIN...
# runs seeds (LSB_JOBINDEX-1)*25 .. +24 (one job: seeds 0..24). OUT/results.tsv gets one line per
# case and binary (mode, seed, binary, identical|differ, blastn lines, mmat lines, task); a case that
# differs is kept in OUT/MODE.SEED (queries, plan, both outputs; the genome comes back from the
# seed). With SEEDS="3 17" in the environment, only those seeds are run.
set -uo pipefail
[ -n "${LSB_JOBID:-}" ] && export TMPDIR=/tmp   # node-local in jobs
MODE=$1; N=$2; OUT=$3; shift 3
TASK=${TASK:-dc-megablast}
HERE=$(cd "$(dirname "$0")" && pwd)
BL=/software/team301/ncbi-blast-2.16.0+/bin
mkdir -p "$OUT"
i=${LSB_JOBINDEX:-1}
SEEDS=${SEEDS:-$(seq $(( (i - 1) * N )) $(( i * N - 1 )))}
W=$(mktemp -d "${TMPDIR:-/tmp}/mmat_fuzz.XXXXXX"); trap 'rm -rf "$W"' EXIT
for s in $SEEDS; do
  python3 -I "$HERE/search_fuzz.py" "$MODE" "$s" "$W" || exit 1
  $BL/makeblastdb -in "$W/g.fa" -dbtype nucl -out "$W/db" > /dev/null || exit 1
  $BL/blastn -task $TASK -db "$W/db" -query "$W/q.fa" -outfmt 6 -num_threads 1 > "$W/blast.out" || exit 1
  k=0
  for b in "$@"; do
    k=$((k + 1))
    "$b" search --task $TASK -t 1 "$W/q.fa" "$W/g.fa" > "$W/mmat.$k.out" || exit 1
    if cmp -s "$W/blast.out" "$W/mmat.$k.out"; then st=identical; else st=differ; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$MODE" "$s" "$(basename "$b")" $st \
      "$(wc -l < "$W/blast.out")" "$(wc -l < "$W/mmat.$k.out")" $TASK >> "$OUT/results.tsv"
    if [ $st = differ ]; then
      d="$OUT/$MODE.$s"; mkdir -p "$d"
      cp "$W/q.fa" "$W/plan.tsv" "$W/blast.out" "$d/"
      cp "$W/mmat.$k.out" "$d/$(basename "$b").out"
    fi
  done
  rm -f "$W"/db.* "$W"/g.fa
done
