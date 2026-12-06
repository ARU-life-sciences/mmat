#!/bin/bash
# Tiny-input reproductions of FastGA 1.2's bugs FG-01..FG-04 and FG-21 (notes/fastga_review.md;
# write-up in notes/fastga_repros.md). Makes every input from fixed seeds in WORKDIR, runs FastGA's
# own binaries (module fastga/1.2-c1, a container: WORKDIR must be under /lustre, /nfs, /software or
# /data), each case in its own subdirectory, and prints the lines that show each bug. -P is WORKDIR
# itself, whose path must be at most 74 characters: past that FastGA overruns a heap buffer (FG-21).
#   bash notes/fastga_repros.sh WORKDIR [FG-01 FG-02 FG-03 FG-04 FG-21]
# Inputs: FG-01 5 kb, FG-02 2 x 1.9 kb, FG-03 3 x 0.49 Mb, FG-04 2 x 2 kb. All take ~16 s.
set -uo pipefail
W=$(realpath -m "$1"); shift
CASES=${*:-FG-01 FG-02 FG-03 FG-04 FG-21}
if [ ${#W} -gt 74 ]; then
  echo "WORKDIR $W is ${#W} characters long: FastGA overruns its command buffer past 74 (FG-21); use a shorter one" >&2
  exit 2
fi
mkdir -p "$W"
source /etc/profile.d/modules.sh
module load fastga/1.2-c1

# --- inputs ---------------------------------------------------------------------------------
python3 -I - "$W" <<'EOF'
import random, sys
W = sys.argv[1]
COMP = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(COMP)[::-1]

# GIXmake's (12,8) closed syncmers, as src/align/index.rs has them
def h4(x):
    i1, i2, i3, i4 = x >> 6, (x >> 4) & 3, (x >> 2) & 3, x & 3
    return (i1 << 6) | (((i2 + 1) & 3) << 4) | (((i3 + 2) & 3) << 2) | ((i4 + 3) & 3)
def c4(x):
    b = [x >> 6, (x >> 4) & 3, (x >> 2) & 3, x & 3]
    return ((3 - b[3]) << 6) | ((3 - b[2]) << 4) | ((3 - b[1]) << 2) | (3 - b[0])
CODE = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
def code4(s):
    v = 0
    for ch in s:
        v = v << 2 | CODE[ch]
    return v
def sval(s8):
    hi, lo = code4(s8[:4]), code4(s8[4:])
    return min(h4(hi) * 251 + h4(lo), h4(c4(hi)) * 251 + h4(c4(lo)))
def syncmer(s12):
    v = [sval(s12[d:d + 8]) for d in range(5)]
    inner = min(v[1:4])
    return v[4] <= min(v[0], inner) or v[0] <= inner

def fasta(path, name, seq):
    with open(path, 'w') as f:
        f.write(f'>{name}\n')
        for i in range(0, len(seq), 60):
            f.write(seq[i:i + 60] + '\n')

def rnd(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))

def syncmer_prefix(r, first):
    while True:
        p = first + rnd(r, 12 - len(first))
        if syncmer(p) and p != rc(p):
            return p

# FG-01: 5 kb, with one 50-base unit 12 times, so that its 40-mers are seen 12 times
r = random.Random(101)
unit = rnd(r, 50)
g = rnd(r, 3000) + ''.join(unit + rnd(r, 30) for _ in range(12)) + rnd(r, 1000)
fasta(f'{W}/fg01.fa', 'fg01', g)

# FG-02: FastGA's self merge gives a 40-mer seen once the range of 40-mers that share its longest
# shared prefix, and counts one seed for each other 40-mer in that range. The relation is one-way:
# in a family W < X < Y < Z (sort order) where W shares 15 bases with the rest, X and Y 20, and Z
# 18 with X and Y, W's range holds all four, X's and Y's just X and Y, and Z's X, Y and Z, so the
# family counts 3 + 1 + 1 + 2 = 7, an odd number (families of two or three always count evenly).
# Each genome has two such families of four 40-mers, each 40-mer the start of its own 240-base
# contig (so no reverse-strand 40-mer starts with the same 12 bases), and nothing else shares its
# first 12 bases with more than two others (inputs are drawn until so). fg02a puts the
# families at AC... and TG..., in different halves of the 40-mer order; fg02b at AA... and CC...,
# in the same half but different quarters.
from collections import Counter
def entries12(contigs):
    """the first 12 bases of every 40-mer GIXmake indexes, both strands"""
    out = []
    for seq in contigs:
        for j in range(len(seq) - 11):
            if syncmer(seq[j:j + 12]):
                if j + 40 <= len(seq):
                    out.append(seq[j:j + 12])
                if j >= 28:
                    out.append(rc(seq[j:j + 12]))
    return out

def family(r, first):
    while True:
        q = syncmer_prefix(r, first) + rnd(r, 3)
        # 12-mers at offsets 1-3 lie in the 15 shared bases: as syncmers they would make more families
        if not any(syncmer(q[k:k + 12]) for k in (1, 2, 3)):
            break
    x = q + 'C' + rnd(r, 2) + 'A' + rnd(r, 1) + 'A' + rnd(r, 19)
    y = x[:20] + 'C' + rnd(r, 19)
    z = x[:18] + 'G' + rnd(r, 21)
    w = q + 'A' + rnd(r, 24)
    assert w < x < y < z and all(len(s) == 40 for s in (w, x, y, z))
    return q[:12], [w, x, y, z]

for name, seed, firsts in (('fg02a', 202, ('AC', 'TG')), ('fg02b', 203, ('AA', 'CC'))):
    r = random.Random(seed)
    while True:
        fams = [family(r, f) for f in firsts]
        contigs = [c + rnd(r, 200) for _, f in fams for c in f]
        n = Counter(entries12(contigs))
        if {k: v for k, v in n.items() if v > 3} == {p: 4 for p, _ in fams}:
            break
    with open(f'{W}/{name}.fa', 'w') as f:
        for i, c in enumerate(contigs):
            f.write(f'>{name}_{i + 1}\n{c}\n')

# FG-03: three 12-base panels P1..P3 of 4,100 40-mers each (P then 28 random bases), all seen
# once, laid end to end in random order. FastGA's self merge loads a panel's positions into a
# 4,096-slot ring, so the 40-mer ranked 4,097th (0-based 4,096) is the first to sit past the
# wrap. In fg03 that 40-mer, C, is the 40-mer ranked before it (B) with the last base raised, so
# the two share 39 bases and C's range reaches back over the wrap; in fg03ctl C is instead the
# 40-mer ranked after it (D) with the last base lowered, so its range lies past the wrap. Both
# genomes are otherwise the same, base for base, and put the three C 40-mers side by side at
# 240,001-240,120, where three 39-base seeds of a position with itself would chain into a hit
# (117 bp; two make 78 bp, under the 85 needed). fg03two has fg03's C in P1 and P2, fg03ctl's in P3.
r = random.Random(303)
up = lambda s: s[:-1] + 'ACGT'['ACGT'.index(s[-1]) + 1]
down = lambda s: s[:-1] + 'ACGT'['ACGT'.index(s[-1]) - 1]
while True:
    panels = [syncmer_prefix(r, f) for f in ('CA', 'GT', 'TC')]
    body, cs, cs_ctl = [], [], []
    for p in panels:
        sufs = sorted(set(rnd(r, 28) for _ in range(4099)))
        bb, dd = sufs[4095], sufs[4096]
        if len(sufs) != 4099 or bb[-1] == 'T' or dd[-1] == 'A' or bb[:27] == dd[:27]:
            break
        cs.append(p + up(bb))
        cs_ctl.append(p + down(dd))
        body += [p + x for x in sufs]
    else:
        r.shuffle(body)
        seq = ''.join(body[:6000] + cs + body[6000:])
        ctl = ''.join(body[:6000] + cs_ctl + body[6000:])
        two = ''.join(body[:6000] + cs[:2] + cs_ctl[2:] + body[6000:])
        # each panel prefix only where planted, its reverse complement nowhere
        if all(x.count(p) == 4100 and x.count(rc(p)) == 0 for p in panels for x in (seq, ctl, two)):
            break
fasta(f'{W}/fg03.fa', 'fg03', seq)
fasta(f'{W}/fg03ctl.fa', 'fg03', ctl)
fasta(f'{W}/fg03two.fa', 'fg03', two)

# FG-04: a 2 kb sequence, and a copy with every A written as Y (C or T, never A)
r = random.Random(404)
s = rnd(r, 2000)
fasta(f'{W}/fg04a.fa', 'fg04a', s)
fasta(f'{W}/fg04y.fa', 'fg04y', s.replace('A', 'Y'))
EOF

# --- runs -----------------------------------------------------------------------------------
# run NAME OPTIONS FASTA...: FastGA -v in WORKDIR/NAME (a fresh copy of the inputs, -P WORKDIR,
# kept short for FG-21); the report goes to NAME/v.log, the PAF to NAME/out.paf
run() {
  local name=$1 opts=$2; shift 2
  local d=$W/$name
  rm -rf "$d"; mkdir -p "$d"
  for f in "$@"; do cp "$W/$f" "$d/"; done
  ( cd "$d" && FastGA -v $opts -P"$W" "$@" > out.paf 2> v.log ) || echo "  FastGA failed ($name)"
  tr '\r' '\n' < "$d/v.log" | grep -E '^  (Kept|Dropped):|Total (seeds|hits)' | sed 's/^/  /'
}

for c in $CASES; do
  echo "== $c"
  case $c in
    FG-01)
      echo "-f 20 (nothing seen 20 times: kept = all positions)"; run fg01_f20 "-T1 -f20" fg01.fa
      echo "-f 10 (the 12-fold unit dropped)"; run fg01_f10 "-T1 -f10" fg01.fa ;;
    FG-02)
      for g in fg02a fg02b; do
        for t in 1 2 4; do echo "$g -T$t"; run ${g}_T$t "-T$t" $g.fa | grep 'Total seeds'; done
      done ;;
    FG-03)
      echo "fg03 (C's range wraps the ring)"; run fg03 "-T1" fg03.fa | grep 'Total'
      echo "fg03two (two of the three wrap)"; run fg03two "-T1" fg03two.fa | grep 'Total'
      echo "fg03ctl (C's range does not)"; run fg03ctl "-T1" fg03ctl.fa | grep 'Total'
      echo "PAF lines in one and not the other: $(sort "$W/fg03/out.paf" | comm -3 - <(sort "$W/fg03ctl/out.paf") | wc -l)" ;;
    FG-04)
      echo "A against the copy with Y for A (PAF, then with an X-CIGAR)"
      run fg04 "-T1" fg04a.fa fg04y.fa > /dev/null; cat "$W/fg04/out.paf"
      run fg04x "-T1 -pafx" fg04a.fa fg04y.fa > /dev/null; cat "$W/fg04x/out.paf" ;;
    FG-21)
      # FG-01's genome, with -P WORKDIR and then with -P a folder 90 characters long; FastGA makes
      # the GIXmake command in a buffer of the genome path's length plus 100 bytes
      d=$W/fg21; rm -rf "$d"; mkdir -p "$d"; cp "$W/fg01.fa" "$d/"
      p=$d/$(printf 'p%.0s' $(seq $((90 - ${#d} - 1)))); mkdir -p "$p"
      for P in "$W" "$p"; do
        rm -f "$d"/fg01.1gdb "$d"/.fg01.* "$d"/fg01.gix
        ( cd "$d" && FastGA -v -T1 -P"$P" fg01.fa > out.paf 2> v.log ); rc=$?
        echo "-P of ${#P} characters: exit $rc, $(wc -l < "$d/out.paf") PAF lines"
        tr '\r' '\n' < "$d/v.log" | grep -E 'malloc|corrupt|Abort|Call to' | sed 's/^/    /' | cut -c1-120
      done ;;
  esac
done
