#!/bin/bash
# Writes tests/data/align/fastga_spec.tsv: FastGA's alignment scoring (New_Align_Spec; 1.2 and 1.5.2 agree) on a set
# of base frequencies and -i values, computed by FastGA's own align.c through bench/fastga_spec.c,
# plus the base frequencies FAtoGDB stores for the align test genomes. mmat's src/align/spec.rs
# must give the same integers and tables (its tests read the file).
#   bash bench/fastga_spec.sh FASTGA_SRC [OUT] [NRANDOM]
# FASTGA_SRC: FastGA v1.5.2's (or v1.2's) source, with FAtoGDB built in it (make FAtoGDB). Runs in seconds;
# NRANDOM (default 100) random frequency vectors are added to the fixed cases. GENOMES="x.fa.gz
# ..." adds those genomes' frequencies (by absolute path; FAtoGDB writes a quarter of a byte per
# base to TMPDIR), which `MMAT_SPEC_CASES=OUT cargo test --release --lib spec -- --ignored` checks.
set -euo pipefail
SRC=$(realpath "$1")
REPO=$(cd "$(dirname "$0")/.." && pwd)
OUT=${2:-$REPO/tests/data/align/fastga_spec.tsv}
NRANDOM=${3:-100}
W=$(mktemp -d "${TMPDIR:-/tmp}/fastga_spec.XXXXXX"); trap 'rm -rf "$W"' EXIT
# the same flags as FastGA's Makefile, so align.c's arithmetic is compiled as in FastGA
gcc -O3 -Wall -Wextra -Wno-unused-result -fno-strict-aliasing -I"$SRC" -o "$W/spec" "$REPO/bench/fastga_spec.c" \
  "$SRC/align.c" "$SRC/gene_core.c" "$SRC/GDB.c" "$SRC/ONElib.c" -lz -lm -lpthread
for g in a b; do
  cp "$REPO/tests/data/align/$g.fa.gz" "$W/"
  "$SRC/FAtoGDB" "$W/$g.fa.gz"
done
i=0
for g in ${GENOMES:-}; do
  i=$((i + 1)); mkdir -p "$W/g$i"; ln -s "$(realpath "$g")" "$W/g$i/$(basename "$g")"
  "$SRC/FAtoGDB" "$W/g$i/$(basename "$g")"
  echo "$(realpath "$g") gdb $(ls "$W/g$i"/*.1gdb)" >> "$W/genomes.txt"
done
python3 -I - "$W" "$NRANDOM" > "$W/cases.txt" <<'EOF'
import random, struct, sys
W, nrandom = sys.argv[1], int(sys.argv[2])
f32 = lambda x: struct.unpack('<I', struct.pack('<f', x))[0]
f64 = lambda x: struct.unpack('<Q', struct.pack('<d', x))[0]
# ave_corr as FastGA computes it: 1 - .3 by default, 1 - (1 - i) for -i i
corrs = [('d', 1.0 - 0.3)] + [(f'i{i}', 1.0 - (1.0 - i)) for i in
                              (0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99)]
def case(name, f, c):
    print(name, *(f'{x:08x}' for x in f), f'{f64(c):016x}')
# a, t at m/2 each and c, g at (1-m)/2 each, and the mirror: every bias bin at every -i
ms = (0.0, 0.1, 0.19, 0.2, 0.21, 0.225, 0.25, 0.275, 0.3, 0.325, 0.35, 0.375, 0.4, 0.425, 0.45,
      0.475, 0.49, 0.5)
for m in ms:
    for cn, c in corrs:
        lo, hi = f32(m / 2), f32((1 - m) / 2)
        case(f'm{m}_{cn}', (lo, hi, hi, lo), c)
        case(f'M{m}_{cn}', (hi, lo, lo, hi), c)
# a and t a few ulps either side of each bin edge (the sum is taken in f32)
for e in (0.2, 0.225, 0.275, 0.325, 0.375, 0.425, 0.475, 0.5):
    for k in range(-4, 5):
        a, t = f32(e / 2) + k, f32(e / 2)
        cg = f32((1 - e) / 2)
        case(f'edge{e}_{k:+d}', (a, cg, cg, t), corrs[0][1])
# no bases (FastGA's 0/0) and all c or g
case('nan', (0x7fc00000,) * 4, corrs[0][1])
case('zero_at', (0, f32(0.5), f32(0.5), 0), corrs[0][1])
r = random.Random(17)
for i in range(nrandom):
    x = [r.random() for _ in range(4)]
    s = sum(x)
    cn, c = r.choice(corrs)
    case(f'rand{i}_{cn}', tuple(f32(v / s) for v in x), c)
for g in 'ab':
    print(f'{g}.fa.gz gdb {W}/{g}.1gdb {f64(corrs[0][1]):016x}')
try:
    for l in open(f'{W}/genomes.txt'):
        print(l.strip(), f'{f64(corrs[0][1]):016x}')
except FileNotFoundError:
    pass
EOF
{
  echo "# FastGA 1.2's New_Align_Spec (align.c) and FAtoGDB's base frequencies, by bench/fastga_spec.sh:"
  echo "# name, f32 bits of the a c g t frequencies, f64 bits of ave_corr, ave_path, SCORE[0x7fff],"
  echo "# SCORE[0], warned (bias capped), FNV-1a 64 of SCORE and of TABLE (int16 little-endian)."
  "$W/spec" < "$W/cases.txt"
} > "$OUT"
echo "$(grep -vc '^#' "$OUT") cases written to $OUT"
