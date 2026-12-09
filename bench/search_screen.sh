#!/bin/bash
# Screens search_fuzz.py cases for differences between two mmat builds, without blastn: each case
# runs OLD and NEW (search --task TASK -t 1, TASK from the environment, default dc-megablast);
# blastn is run only where they differ, to say which is right.
# NEW may be a build that reports resurrected seeds on stderr (MMAT_DEBUG_RESURRECT; lines
# starting RESURRECT), counted per case. Usage, from the Lustre bench dir:
#   bq -a 1-8 -m 2G -t 4h -J screen -- /software/team301/mmat/bench/search_screen.sh repeat 500 OUT OLD NEW
# runs seeds FIRST + (LSB_JOBINDEX-1)*N .. +N-1 (FIRST from the environment, default 0).
# OUT/screen.tsv: mode, seed, resurrected seeds, same|differ, and for a difference which build
# equals blastn (old, new, neither); a differing case is kept in OUT/MODE.SEED.
set -uo pipefail
[ -n "${LSB_JOBID:-}" ] && export TMPDIR=/tmp   # node-local in jobs
MODE=$1; N=$2; OUT=$3; OLD=$4; NEW=$5
TASK=${TASK:-dc-megablast}
HERE=$(cd "$(dirname "$0")" && pwd)
BL=/software/team301/ncbi-blast-2.16.0+/bin
mkdir -p "$OUT"
i=${LSB_JOBINDEX:-1}
FIRST=${FIRST:-0}
W=$(mktemp -d "${TMPDIR:-/tmp}/mmat_screen.XXXXXX"); trap 'rm -rf "$W"' EXIT
for s in $(seq $(( FIRST + (i - 1) * N )) $(( FIRST + i * N - 1 ))); do
  python3 -I "$HERE/search_fuzz.py" "$MODE" "$s" "$W" || exit 1
  "$OLD" search --task $TASK -t 1 "$W/q.fa" "$W/g.fa" > "$W/old.out" || exit 1
  MMAT_DEBUG_RESURRECT=1 "$NEW" search --task $TASK -t 1 "$W/q.fa" "$W/g.fa" > "$W/new.out" 2> "$W/new.err" || exit 1
  r=$(grep -c '^RESURRECT' "$W/new.err")
  if cmp -s "$W/old.out" "$W/new.out"; then
    printf '%s\t%s\t%s\tsame\t-\n' "$MODE" "$s" "$r" >> "$OUT/screen.tsv"
  else
    $BL/makeblastdb -in "$W/g.fa" -dbtype nucl -out "$W/db" > /dev/null || exit 1
    $BL/blastn -task $TASK -db "$W/db" -query "$W/q.fa" -outfmt 6 -num_threads 1 > "$W/blast.out" || exit 1
    v=neither
    cmp -s "$W/blast.out" "$W/old.out" && v=old
    cmp -s "$W/blast.out" "$W/new.out" && v=new
    printf '%s\t%s\t%s\tdiffer\t%s\n' "$MODE" "$s" "$r" $v >> "$OUT/screen.tsv"
    d="$OUT/$MODE.$s"; mkdir -p "$d"
    cp "$W/q.fa" "$W/plan.tsv" "$W/blast.out" "$W/old.out" "$W/new.out" "$W/new.err" "$d/"
    rm -f "$W"/db.*
  fi
done
