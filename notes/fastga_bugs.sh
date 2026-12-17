#!/bin/bash
# The examples of notes/fastga_review.md: FastGA 1.5.2's bugs that are still there, each shown on
# small inputs made here from fixed seeds (or the test genomes in tests/data/align), with the lines
# of FastGA's output that show it. Each case runs in its own folder WORKDIR/NAME on a fresh copy of
# its inputs.
#
#   bash notes/fastga_bugs.sh FASTGA WORKDIR [CASE...]
#
# FASTGA: a folder with FastGA 1.5.2's programs built (git clone https://github.com/thegenemyers/FASTGA,
# git checkout v1.5.2, make), and its source for FG-24 (which builds bench/fastga_wave.c against
# align.c). CASE: FG-02 FG-04 FG-05 FG-06 FG-07 FG-08 FG-12 FG-14 FG-18 FG-19 FG-20 FG-24 FG-27
# FG-28 FG-30 FG-31 FG-32 FG-33 FG-34 (default: all). With MMAT set to an mmat binary, FG-19 also shows what scoring
# with both genomes' base composition gives (mmat with only that fix on). All cases take about a
# minute; FG-24 needs gcc. The examples from whole genomes are made by bench/fastga_bugs_real.sh
# (FG-09, FG-10, FG-11, FG-16) and bench/masks_real.sh (FG-28, FG-30, FG-31 on real pairs).
set -uo pipefail
FG=$(realpath "$1"); W=$(realpath -m "$2"); shift 2
CASES=${*:-FG-02 FG-04 FG-05 FG-06 FG-07 FG-08 FG-12 FG-14 FG-18 FG-19 FG-20 FG-24 FG-27 FG-28 FG-30 FG-31 FG-32 FG-33 FG-34}
REPO=$(cd "$(dirname "$0")/.." && pwd)
export PATH="$FG:$PATH"
mkdir -p "$W"
cp "$REPO"/tests/data/align/{a,b}.fa.gz "$W/"

# --- inputs ---------------------------------------------------------------------------------
python3 -I - "$W" <<'EOF'
import gzip, random, sys
W = sys.argv[1]
COMP = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(COMP)[::-1]

def fasta(path, recs):
    with open(path, 'w') as f:
        for name, s in recs:
            f.write(f'>{name}\n')
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + '\n')

def rnd(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))

# FG-02: GIXmake's (12,8) closed syncmers, as src/align/index.rs has them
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
def syncmer_prefix(r, first):
    while True:
        p = first + rnd(r, 12 - len(first))
        if syncmer(p) and p != rc(p):
            return p

# FG-02: two genomes of eight 240-base contigs, each with two families of four 40-mers whose
# one-way seed count is odd (3 + 1 + 1 + 2), so a thread's halving loses one
from collections import Counter
def entries12(contigs):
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
    fasta(f'{W}/{name}.fa', [(f'{name}_{i + 1}', c) for i, c in enumerate(contigs)])

# FG-04: a 2 kb sequence, and a copy with every A written as Y (C or T, never A)
r = random.Random(404)
s = rnd(r, 2000)
fasta(f'{W}/fg04a.fa', [('fg04a', s)])
fasta(f'{W}/fg04y.fa', [('fg04y', s.replace('A', 'Y'))])

# FG-06: b.fa.gz plus a poly-C contig, the longest, which gives no seeds with a.fa.gz (FastGA
# 1.2's example had poly-A, on which GIXmake 1.5.2 crashes: FG-33)
b = gzip.open(f'{W}/b.fa.gz', 'rt').read()
for k in (1, 16, 32, 48):
    with open(f'{W}/bpc{k}.fa', 'w') as f:
        f.write(b)
    fasta(f'{W}/bpc{k}.tail', [('polyC', 'C' * (150000 + k))])
    with open(f'{W}/bpc{k}.fa', 'a') as f, open(f'{W}/bpc{k}.tail') as t:
        f.write(t.read())

# FG-33: 1,000 As; 1,000 Cs; and 50 kb of random bases followed by 17 kb or 20 kb of As
r = random.Random(33)
fasta(f'{W}/polyA.fa', [('polyA', 'A' * 1000)])
fasta(f'{W}/polyC.fa', [('polyC', 'C' * 1000)])
rand50 = rnd(r, 50000)
for n in (17, 20):
    fasta(f'{W}/rA{n}k.fa', [('r', rand50), ('polyA', 'A' * (n * 1000))])

# FG-07: a 30-base unit 8 times in 6.2 kb, and a second contig that sets the longest length
r = random.Random(7)
unit = rnd(r, 30); tr = rnd(r, 3000) + unit * 8 + rnd(r, 3000); pad = rnd(r, 20000)
for off in (0, 16, 32, 48):
    fasta(f'{W}/tr{off}.fa', [('tr', tr), ('pad', pad + rnd(r, off))])

# FG-08: one contig of 120,032 bases (32 more than a multiple of 64): a 30-base unit x 8 at 2 kb,
# an 80-base unit x 3 at 20 kb, and (stQ) a 70-base unit x 3 at 100 kb or (stC) random bases there
r = random.Random(31)
u30, u80, u70 = rnd(r, 30), rnd(r, 80), rnd(r, 70)
p1 = rnd(r, 2000) + u30 * 8; p2 = rnd(r, 20000 - len(p1)) + u80 * 3; mid = rnd(r, 100000 - 20240)
q = u70 * 3; filler = rnd(r, 210); tail = rnd(r, 120032 - 100210)
fasta(f'{W}/stQ.fa', [('X', p1 + p2 + mid + q + tail)])
fasta(f'{W}/stC.fa', [('X', p1 + p2 + mid + filler + tail)])

# FG-30: a 20 kb contig c, a copy of it (d), and three masks of one interval each on c, the
# second inside the first; their union is c 1,290-5,220 and 11,650-17,350
r = random.Random(30)
c = rnd(r, 20000)
fasta(f'{W}/g.fa', [('c', c)])
fasta(f'{W}/h.fa', [('d', c)])
for name, b, e in (('m1', 11650, 17350), ('m2', 15640, 16430), ('m3', 1290, 5220)):
    with open(f'{W}/{name}.bed', 'w') as f:
        f.write(f'c\t{b}\t{e}\n')
with open(f'{W}/union.bed', 'w') as f:
    f.write('c\t1290\t5220\nc\t11650\t17350\n')

# FG-31: a scaffold s of 3,000 bases, 100 Ns and 3,000 more, and a genome t holding 1,000 bases
# of s's second part (s 3,301-4,300); a BED interval s 2,000-4,600 crosses the gap
r = random.Random(31031)
r1, r2 = rnd(r, 3000), rnd(r, 3000)
fasta(f'{W}/s.fa', [('s', r1 + 'N' * 100 + r2)])
fasta(f'{W}/t.fa', [('t', r2[200:1200])])
with open(f'{W}/cross.bed', 'w') as f:
    f.write('s\t2000\t4600\n')
with open(f'{W}/split.bed', 'w') as f:
    f.write('s\t2000\t3000\ns\t3100\t4600\n')

# FG-32: a.fa.gz with a description after each name, as most assemblies' headers have
with open(f'{W}/adesc.fa', 'w') as f:
    for line in gzip.open(f'{W}/a.fa.gz', 'rt'):
        f.write(line.rstrip('\n') + (' some description\n' if line.startswith('>') else '\n'))
with open(f'{W}/mask.bed', 'w') as f:
    f.write('zA\t1000\t25000\n')
EOF
rm -f "$W"/bpc*.tail

# --- runs -----------------------------------------------------------------------------------
# fga NAME ARG...: FastGA ARG... in WORKDIR/NAME, on copies of the inputs it names, with -P and
# TMPDIR inside; the PAF goes to NAME/out.paf, stderr to NAME/err, the exit status to NAME/exit
fga() {
  local name=$1; shift
  local d=$W/$name
  rm -rf "$d"; mkdir -p "$d/tmp"
  for f in "$@"; do [ -f "$W/$f" ] && cp "$W/$f" "$d/"; done
  ( cd "$d" && TMPDIR=$d/tmp FastGA -P"$d/tmp" "$@" > out.paf 2> err ); echo $? > "$d/exit"
}
# the -v lines with the seed and hit totals
totals() { tr '\r' '\n' < "$W/$1/err" | grep -E 'Total (seeds|hits)' | sed 's/^ */  /'; }
seeds() { tr '\r' '\n' < "$W/$1/err" | grep -o 'Total seeds = [0-9]*' | grep -o '[0-9]*$'; }

for c in $CASES; do
  echo "== $c"
  case $c in
    FG-02)
      for g in a.fa.gz fg02a.fa fg02b.fa; do
        line="$g with itself, total seeds at -T1, -T2, -T4:"
        for t in 1 2 4; do fga fg02_${g%%.*}_T$t -v -T$t $g; line+=" $(seeds fg02_${g%%.*}_T$t)"; done
        echo "  $line"
      done ;;
    FG-04)
      echo "  fg04a.fa against fg04y.fa (every A written as Y), -pafx:"
      fga fg04 -T1 -pafx fg04a.fa fg04y.fa; sed 's/^/  /' "$W/fg04/out.paf" ;;
    FG-05)
      fga fg05p -T1 a.fa.gz b.fa.gz; fga fg05s -T1 a.fa.gz
      for d in fg05p fg05s; do
        awk -v d=$d '{split($14, x, ":"); L = $4 - $3; m = ($4 - $3 + $9 - $8) / 2;
             if (L < 100) s++; if (m < 100) ms++; if (x[3] > .3 * m) r++}
             END {printf "  %s: %d lines; A span under 100: %d, mean span under 100: %d, more than 0.3 differences per base of the mean span: %d\n", d, NR, s, ms, r}' "$W/$d/out.paf"
      done
      echo "  the shortest, and the one with most differences per base, of a.fa.gz with itself:"
      awk '{print ($4 - $3 + $9 - $8) / 2 "\t" $0}' "$W/fg05s/out.paf" | sort -g | head -1 | cut -f2- | sed 's/^/  /'
      awk '{split($14, x, ":"); print x[3] / (($4 - $3 + $9 - $8) / 2) "\t" $0}' "$W/fg05s/out.paf" | sort -gr | head -1 | cut -f2- | sed 's/^/  /' ;;
    FG-06)
      for k in 1 16 32 48; do
        fga fg06_$k -v -T2 a.fa.gz bpc$k.fa
        sort "$W/fg06_$k/out.paf" > "$W/fg06_$k/sorted.paf"
        echo "  poly-C contig of $((150000 + k)): $(seeds fg06_$k) seeds, $(tr '\r' '\n' < "$W/fg06_$k/err" | grep -o 'hits over 85bp = [0-9]*'), $(wc -l < "$W/fg06_$k/out.paf") lines, $(comm -3 "$W/fg06_1/sorted.paf" "$W/fg06_$k/sorted.paf" | wc -l) differing from the first's"
      done
      echo "  with the poly-C contig of 150,001 and not of 150,032:"
      comm -23 "$W/fg06_1/sorted.paf" "$W/fg06_32/sorted.paf" | head -3 | sed 's/^/  /'
      echo "  with 150,032 and not 150,001:"
      comm -13 "$W/fg06_1/sorted.paf" "$W/fg06_32/sorted.paf" | head -3 | sed 's/^/  /' ;;
    FG-07)
      for off in 0 16 32 48; do
        fga fg07_$off -T1 tr$off.fa
        echo "  longest contig $((20000 + off)): $(awk '$1 == "tr" && $6 == "tr" && $5 == "+" {printf "tr %s-%s / %s-%s  ", $3, $4, $8, $9}' "$W/fg07_$off/out.paf")"
      done ;;
    FG-08)
      for v in C Q; do
        fga fg08_$v -T1 st$v.fa
        echo "  st$v: $(awk '$3 >= 19000 && $3 < 21000 || $8 >= 19000 && $8 < 21000 {printf "%s %s-%s / %s-%s  ", $5, $3, $4, $8, $9}' "$W/fg08_$v/out.paf")"
      done ;;
    FG-12)
      for t in 1 2 4; do fga fg12_T$t -T$t a.fa.gz; done
      for t in 2 4; do
        cmp -s "$W/fg12_T1/out.paf" "$W/fg12_T$t/out.paf" && u=same || u=differs
        cmp -s <(sort "$W/fg12_T1/out.paf") <(sort "$W/fg12_T$t/out.paf") && s=same || s=differs
        echo "  a.fa.gz with itself, -T1 against -T$t: as written $u, sorted $s"
      done
      echo "  the first lines that differ, -T1 then -T2 (line number, then the line):"
      n=$(cmp "$W/fg12_T1/out.paf" "$W/fg12_T2/out.paf" | grep -o 'line [0-9]*' | grep -o '[0-9]*')
      if [ -n "$n" ]; then
        for t in 1 2; do sed -n "${n},$((n + 1))p" "$W/fg12_T$t/out.paf" | cut -f1-12 | sed "s/^/  -T$t $n: /"; done
      fi ;;
    FG-14)
      fga fg14 -T1 a.fa.gz
      python3 -I - "$W/fg14/out.paf" <<'EOF'
import sys
L = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
key = lambda f: (f[0], f[2], f[3], f[4], f[5], f[7], f[8], f[13])
mir = lambda f: (f[5], f[7], f[8], f[4], f[0], f[2], f[3], f[13])
keys = {key(f) for f in L}
spans = {(f[0], f[2], f[3], f[5], f[7], f[8]) for f in L}
exact = sum(mir(f) in keys for f in L)
none = [f for f in L if (f[5], f[7], f[8], f[0], f[2], f[3]) not in spans]
print(f'  {len(L)} lines; {exact} with their mirror image (query and target swapped, same strand and df);'
      f' {len(none)} with no line at the mirrored spans at all')
f = none[0]
print('  e.g. ' + '\t'.join(f[:12] + f[13:14]))
near = [g for g in L if g[0] == f[5] and g[5] == f[0] and g[4] == f[4]
        and int(g[2]) < int(f[8]) and int(g[3]) > int(f[7]) and int(g[7]) < int(f[3]) and int(g[8]) > int(f[2])]
for g in near[:2]:
    print('  where the other way round FastGA has ' + '\t'.join(g[:12] + g[13:14]))
EOF
      ;;
    FG-18)
      d=$W/fg18; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W"/{a,b}.fa.gz "$d/"
      ( cd "$d" && env PATH=/usr/bin:/bin TMPDIR=$d/tmp "$FG/FastGA" -T1 -P"$d/tmp" a.fa.gz b.fa.gz > out.paf 2> err ); rc=$?
      echo "  FastGA by its full path, its folder not on PATH: exit $rc, $(wc -l < "$d/out.paf") lines; $(tr '\n' ' ' < "$d/err" | cut -c1-200)"
      rm -f "$d"/*.1gdb "$d"/*.gix "$d"/.a.* "$d"/.b.* "$d"/*.1ano
      ( cd "$d" && TMPDIR=/nonexistent FastGA -T1 -P"$d/tmp" a.fa.gz b.fa.gz > out.paf 2> err ); rc=$?
      echo "  -P a folder that exists, TMPDIR one that does not: exit $rc, $(wc -l < "$d/out.paf") lines; $(tr '\n' ' ' < "$d/err" | cut -c1-200)" ;;
    FG-19)
      python3 -I - "$W" <<'EOF'
import gzip, sys
W = sys.argv[1]
for g in ('a', 'b'):
    n = [0, 0, 0, 0]
    for line in gzip.open(f'{W}/{g}.fa.gz', 'rt'):
        if line.startswith('>'):
            continue
        for ch in line.strip().lower():
            if ch == 'n':
                continue
            n['cgt'.find(ch) + 1] += 1     # FastGA counts letters other than a, c, g, t as a (FG-04)
    m = (n[0] + n[3]) / sum(n)
    m = min(m, 1 - m)
    print(f'  {g}.fa.gz: A+T {(n[0] + n[3]) / sum(n):.4f} of its bases; scoring bin (int)((m + .025) * 20 - 1) = {int((m + .025) * 20 - 1)}')
EOF
      fga fg19ab -T1 a.fa.gz b.fa.gz; fga fg19ba -T1 b.fa.gz a.fa.gz
      echo "  a against b: $(wc -l < "$W/fg19ab/out.paf") lines; b against a: $(wc -l < "$W/fg19ba/out.paf") lines"
      if [ -n "${MMAT:-}" ]; then
        # the other fixes off: FastGA 1.5.2 with only FG-19 fixed
        cd "$W" && "$MMAT" align --fastga 1.5.2 -t 1 b.fa.gz a.fa.gz 2> /dev/null | sort > fg19.exact.paf
        MMAT_UNFIX=02,04,05,06,14,09,10,11,15,24 "$MMAT" align -t 1 b.fa.gz a.fa.gz 2> /dev/null | sort > fg19.only.paf
        cmp -s fg19.exact.paf <(sort fg19ba/out.paf) && echo "  mmat --fastga 1.5.2 gives FastGA's b against a line for line"
        echo "  scored with both genomes' composition, b against a: $(comm -23 fg19.exact.paf fg19.only.paf | wc -l) of FastGA's lines go, $(comm -13 fg19.exact.paf fg19.only.paf | wc -l) come; e.g. FastGA's, then the new:"
        comm -23 fg19.exact.paf fg19.only.paf | head -2 | sed 's/^/  - /'
        comm -13 fg19.exact.paf fg19.only.paf | head -2 | sed 's/^/  + /'
        cd - > /dev/null
      fi ;;
    FG-20)
      fga fg20 -T0 a.fa.gz b.fa.gz
      echo "  -T0: exit $(cat "$W/fg20/exit"), $(wc -l < "$W/fg20/out.paf") lines; $(tr '\r\n' '  ' < "$W/fg20/err" | cut -c1-200)" ;;
    FG-24)
      ( cd "$REPO" && TMPDIR=$W bash bench/fastga_wave.sh "$FG" repro 2>&1 ) | grep -E '^  FG-24' | head -4 | sed 's/^/ /'
      echo "  (columns: case, A start and end, B start and end, differences; B is 200 bases)" ;;
    FG-27)
      fga fg27 -v -T1 a.fa.gz b.fa.gz; echo "  no masks: $(seeds fg27) seeds, $(wc -l < "$W/fg27/out.paf") lines"
      fga fg27M -v -T1 -M a.fa.gz b.fa.gz; echo "  -M (a.fa.gz's lower case): $(seeds fg27M) seeds, $(wc -l < "$W/fg27M/out.paf") lines"
      fga fg27h -v -T1 a.fa.gz '#a' b.fa.gz; echo "  a.fa.gz '#a' (the same mask by name): $(seeds fg27h) seeds, $(wc -l < "$W/fg27h/out.paf") lines"
      d=$W/fg27gix; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W"/{a,b}.fa.gz "$d/"
      ( cd "$d" && export TMPDIR=$d/tmp && FAtoGDB a.fa.gz && FAtoGDB b.fa.gz && GIXmake -T1 -P"$d/tmp" a.1gdb '#a' \
          && GIXmake -T1 -P"$d/tmp" b.1gdb && FastGA -v -T1 -P"$d/tmp" -M a.gix b.gix > out.paf 2> err )
      echo "  through an index made with GIXmake a.1gdb '#a', then FastGA -M a.gix b.gix: $(seeds fg27gix) seeds, $(wc -l < "$d/out.paf") lines" ;;
    FG-28)
      for t in 1 4; do
        d=$W/fg28_T$t; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W"/{a,b}.fa.gz "$d/"
        ( cd "$d" && export TMPDIR=$d/tmp && FAtoGDB a.fa.gz && FAtoGDB b.fa.gz && GIXmake -T$t -P"$d/tmp" a.1gdb '#a' \
            && GIXmake -T$t -P"$d/tmp" b.1gdb && FastGA -v -T1 -P"$d/tmp" -M a.gix b.gix > out.paf 2> err )
        echo "  GIXmake -T$t a.1gdb '#a': $(seeds fg28_T$t) seeds, $(wc -l < "$d/out.paf") lines, sorted md5 $(sort "$d/out.paf" | md5sum | cut -c1-8)"
      done ;;
    FG-30)
      for m in three union; do
        d=$W/fg30_$m; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W"/{g,h}.fa "$W"/{m1,m2,m3,union}.bed "$d/"
        if [ $m = three ]; then set -- '#m1' '#m2' '#m3'; else set -- '#union'; fi
        ( cd "$d" && export TMPDIR=$d/tmp && FAtoGDB g.fa && FAtoGDB h.fa && for b in m1 m2 m3 union; do BEDtoANO $b.bed g.1gdb; done \
            && GIXmake -T1 -P"$d/tmp" g.1gdb "$@" && GIXmake -T1 -P"$d/tmp" h.1gdb && FastGA -v -T1 -P"$d/tmp" -M g.gix h.gix > out.paf 2> err )
        echo "  GIXmake g.1gdb $*: $(seeds fg30_$m) seeds, $(wc -l < "$d/out.paf") lines"
      done
      echo "  (m1 c 11650-17350, m2 c 15640-16430, m3 c 1290-5220; union c 1290-5220 and 11650-17350)" ;;
    FG-31)
      for m in none cross split; do
        d=$W/fg31_$m; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W"/{s,t}.fa "$W"/{cross,split}.bed "$d/"
        ( cd "$d" && export TMPDIR=$d/tmp && FAtoGDB s.fa && FAtoGDB t.fa \
            && if [ $m = none ]; then GIXmake -T1 -P"$d/tmp" s.1gdb; else BEDtoANO $m.bed s.1gdb && GIXmake -T1 -P"$d/tmp" s.1gdb "#$m"; fi \
            && GIXmake -T1 -P"$d/tmp" t.1gdb && FastGA -v -T1 -P"$d/tmp" -M s.gix t.gix > out.paf 2> err )
        echo "  mask $m$( [ $m != none ] && printf ' (%s)' "$(tr '\t\n' ' ;' < "$d/$m.bed")"): $(seeds fg31_$m) seeds; $(cut -f1-12 "$d/out.paf" | tr '\t' ' ' | tr '\n' ';')"
      done ;;
    FG-32)
      for g in a adesc; do
        d=$W/fg32_$g; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W/mask.bed" "$d/"
        if [ $g = a ]; then cp "$W/a.fa.gz" "$d/"; f=a.fa.gz; else cp "$W/adesc.fa" "$d/"; f=adesc.fa; fi
        ( cd "$d" && export TMPDIR=$d/tmp && FAtoGDB $f && BEDtoANO mask.bed $g.1gdb && GIXmake -T1 -P"$d/tmp" $g.1gdb '#mask' > out 2> err ); rc=$?
        echo "  headers $( [ $g = a ] && echo '>zA' || echo '>zA some description'): BEDtoANO then GIXmake '#mask': exit $rc $(tr '\n' ' ' < "$d/err" | cut -c1-120)"
      done ;;
    FG-33)
      for g in polyA polyC rA17k rA20k; do
        d=$W/fg33_$g; rm -rf "$d"; mkdir -p "$d/tmp"; cp "$W/$g.fa" "$d/"
        ( cd "$d" && export TMPDIR=$d/tmp && FAtoGDB $g.fa && GIXmake -T1 -P"$d/tmp" $g.1gdb > out 2> err ) 2> /dev/null; rc=$?
        echo "  GIXmake -T1 $g.fa: exit $rc$( [ $rc = 139 ] && echo ' (segmentation fault)') $(tr '\r' '\n' < "$d/err" | grep -o 'Sorting part [0-9]*' | tail -1)"
      done
      echo "  (polyA, polyC: 1,000 As or Cs; rA17k, rA20k: 50 kb of random bases, then 17 or 20 kb of As)" ;;
    FG-34)
      # FastGA on a genome whose GIXmake fails (FG-33), with a stand-in GIXrm first on PATH that
      # notes how it is called
      d=$W/fg34; rm -rf "$d"; mkdir -p "$d/tmp" "$d/bin"; cp "$W/a.fa.gz" "$W/polyA.fa" "$d/"
      printf '#!/bin/sh\necho "GIXrm $*" >> %s/gixrm.log\n' "$d" > "$d/bin/GIXrm"; chmod +x "$d/bin/GIXrm"
      ( cd "$d" && PATH=$d/bin:$PATH TMPDIR=$d/tmp FastGA -T1 -P"$d/tmp" a.fa.gz polyA.fa > out.paf 2> err ); rc=$?
      echo "  FastGA a.fa.gz polyA.fa: exit $rc; $(tr '\r' '\n' < "$d/err" | grep -v '^ *$' | tail -4 | tr '\n' ' ')"
      echo "  GIXrm called: $( [ -s "$d/gixrm.log" ] && tr '\n' ' ' < "$d/gixrm.log" || echo never)"
      echo "  left in the folder: $(cd "$d" && ls -A | grep -v -e '^bin$' -e '^tmp$' -e '^err$' -e '^out.paf$' -e '\.fa' | tr '\n' ' ')" ;;
    *) echo "  no case $c" ;;
  esac
done
