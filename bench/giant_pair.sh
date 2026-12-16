#!/bin/bash
# FG-16 at full scale: two contigs whose anti-diagonals (a + b) pass 2^31, where FastGA's 32-bit
# waves overflow (notes/fastga_code_review.md). A is LEN random bases; B is A with a substitution
# or, one time in ten, a 1-base deletion every GAP bases or so (seeded), none in the first or last
# 1000. The right answer is one alignment of the whole of A with the whole of B, with exactly the
# changes made as its differences (df:i:) and its CIGAR's X, I and D.
#
#   bq -n 8 -m 64G -t 6h -J giant -- bash giant_pair.sh OUT MMAT [OTHER_MMAT...]
#     LEN (default 1200000000) and GAP (default 500) in the environment.
#
# Each MMAT runs `align -t 8 -F pafx A.fa B.fa`, by default and with --fastga 1.5.2, on node-local
# copies. OUT/giant.tsv: run, wall s, peak kB, lines, and each line's columns 1-12 and df, with
# the CIGAR's X, I and D; OUT/expect.txt the changes made.
set -uo pipefail
[ $# -ge 2 ] || { sed -n '2,13p' "$0" >&2; exit 2; }
O=$(realpath -m "$1"); shift
LEN=${LEN:-1200000000} GAP=${GAP:-500}
export TMPDIR=/tmp
W=$(mktemp -d /tmp/giant_pair.XXXXXX); trap 'rm -rf "$W"' EXIT
mkdir -p "$O"
cd "$W"
python3 - "$LEN" "$GAP" > "$O/expect.txt" <<'EOF'
import sys
import numpy as np
n, gap = int(sys.argv[1]), int(sys.argv[2])
r = np.random.default_rng(16)
a = r.integers(0, 4, n, dtype=np.uint8)
pos = np.cumsum(r.integers(gap // 2, gap * 3 // 2, n // gap + 10))
pos = pos[(pos >= 1000) & (pos < n - 1000)]
dele = r.integers(0, 10, pos.size) == 0
b = a.copy()
sub = pos[~dele]
b[sub] = (b[sub] + r.integers(1, 4, sub.size, dtype=np.uint8)) % 4
keep = np.ones(n, dtype=bool)
keep[pos[dele]] = False
b = b[keep]
lut = np.frombuffer(b'ACGT', dtype=np.uint8)
for name, s in (('A', a), ('B', b)):
    with open(f'{name}.fa', 'wb') as f:
        f.write(f'>{name}\n'.encode())
        f.write(lut[s].tobytes())
        f.write(b'\n')
print(f'alen {n} blen {b.size} substitutions {sub.size} deletions {int(dele.sum())} '
      f'differences {pos.size} anti-diagonals {n + b.size} (2^31 = {2**31})')
EOF
cat "$O/expect.txt"
OUT=$O/giant.tsv
echo -e "run\twall_s\tpeak_kB\tlines\tpaf\tX\tI\tD" > "$OUT"
i=0
for mm in "$@"; do
  i=$((i + 1))
  for mode in fixed exact; do
    args=(); [ $mode = exact ] && args=(--fastga 1.5.2)
    name="mmat$i.$mode"
    /usr/bin/time -f '%e\t%M' -o t.txt "$(realpath "$mm")" align -t 8 -F pafx "${args[@]}" A.fa B.fa > out.paf 2> err.txt
    rc=$?
    [ $rc = 0 ] || { echo "$name: exit $rc" >&2; tail -3 err.txt >&2; }
    lines=$(wc -l < out.paf)
    if [ "$lines" = 0 ]; then
      printf '%s\t%s\t%s\t-\t-\t-\t-\n' "$name" "$(tail -1 t.txt)" 0 >> "$OUT"
    fi
    # each line: columns 1-12 and df, and the CIGAR's X, I and D
    awk -v name="$name" -v t="$(tail -1 t.txt)" -v n="$lines" 'BEGIN { FS = OFS = "\t" } {
      df = "-"; cg = ""
      for (i = 13; i <= NF; i++) { if ($i ~ /^df:i:/) df = substr($i, 6); if ($i ~ /^cg:Z:/) cg = substr($i, 6) }
      x = i_ = d = 0
      while (match(cg, /[0-9]+[=XIDM]/)) {
        op = substr(cg, RSTART + RLENGTH - 1, 1); k = substr(cg, RSTART, RLENGTH - 1) + 0
        if (op == "X") x += k; else if (op == "I") i_ += k; else if (op == "D") d += k
        cg = substr(cg, RSTART + RLENGTH)
      }
      paf = $1 " " $2 " " $3 " " $4 " " $5 " " $6 " " $7 " " $8 " " $9 " " $10 " " $11 " " $12 " df " df
      print name, t, n, paf, x, i_, d
    }' out.paf >> "$OUT"
    rm -f out.paf
  done
done
column -t -s$'\t' "$OUT"
