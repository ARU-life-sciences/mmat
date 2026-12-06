#!/usr/bin/env python3
"""Random cases for FastGA's local aligner (Local_Alignment), for bench/fastga_wave.c and the
tests of mmat's src/align/wave.rs. The same seed gives the same cases.

  python3 fastga_wave.py SEED N [SCALE [KINDS]] > cases.fa

SCALE (default 1) multiplies every length but those of tiny cases; KINDS (comma-separated)
draws from those kinds alone instead of the usual mix.

Each case is two FASTA records with one-line sequences (fastga_wave.c gives the format): A as
stored (the reverse complement of what is aligned when ACOMP is 1) and B, a tube of diagonals
LOW..HGH on anti-diagonal ANTI to start from, the borders FastGA passes (-1, or those it passes
for a genome against itself), and genome A's base frequencies with an -i value. Kinds of case:

  hom     B a mutated copy of part of A (substitutions 0 to 40%, indels 0 to 6%, sometimes
          a stretch of unrelated sequence inside), with flanks of 0 to 2 kb, so alignments
          end inside the sequences or run to either end of either; the tube is on or near a
          point of the true alignment.
  repeat  as hom, from tandem repeats (unit 1 to 30) and low-complexity stretches.
  self    A and B the same sequence holding mutated copies of a segment, apart or in tandem
          (units of 1 to 200); the tube is on another copy's diagonal, all above or all below
          the main one, with FastGA's borders for that case.
  rand    unrelated A and B, the tube anywhere.
  tiny    sequences of 1 to 60 bases.
  wide    as hom with a tube of 100 to 9,000 diagonals (align.c enlarges its vectors past
          7,500).
  long    as hom with 20 to 60 kb in common, at most 15% substitutions and 1% short indels.

Every diagonal of the tube starts inside both sequences (or above B's start, which
Local_Alignment trims), so the waves read nothing beyond the 4s around a sequence.
"""
import random
import struct
import sys

f32 = lambda x: struct.unpack('<I', struct.pack('<f', x))[0]
f64 = lambda x: struct.unpack('<Q', struct.pack('<d', x))[0]
CORRS = [1.0 - 0.3] + [1.0 - (1.0 - i) for i in
                       (0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99)]
COMP = str.maketrans('ACGT', 'TGCA')


def rseq(r, n, at=0.5):
    w = (at / 2, (1 - at) / 2, (1 - at) / 2, at / 2)
    return ''.join(r.choices('ACGT', weights=w, k=n))


def lowcomplex(r, n):
    out = []
    while sum(map(len, out)) < n:
        unit = rseq(r, r.choice((1, 2, 3, 4, 6, 10, 17, 30)))
        out.append((unit * (r.randint(20, 400) // len(unit) + 1))[:r.randint(20, 400)])
        if r.random() < 0.3:
            out.append(rseq(r, r.randint(1, 50)))
    return ''.join(out)[:n]


def indel_len(r, longer):
    n = 1
    while r.random() < 0.5 and n < 20:
        n += 1
    if longer and r.random() < 0.05:
        n = r.randint(20, 200)
    return n


def mutate(r, s, sub, ind, longer=False):
    """A mutated copy of s, and the true alignment's columns (i in s, j in the copy)."""
    t, cols, i, j = [], [], 0, 0
    while i < len(s):
        x = r.random()
        if x < ind / 2:
            ins = rseq(r, indel_len(r, longer))
            t.append(ins)
            j += len(ins)
        elif x < ind:
            i += indel_len(r, longer)
        else:
            t.append(s[i] if r.random() >= sub else r.choice([b for b in 'ACGT' if b != s[i]]))
            cols.append((i, j))
            i += 1
            j += 1
    return ''.join(t), cols


def tube(r, alen, blen, x0, y0, wide=False):
    """A tube around (x0, y0), kept inside both sequences; None if none fits."""
    d0, anti = x0 - y0, x0 + y0 + r.choice((0, 0, 0, 1, -1, 2, -3))
    if wide:
        w1, w2 = r.randint(50, 4500), r.randint(50, 4500)
    else:
        w1 = r.choice((0, 0, 1, 2, 5, 10, 20, 31, 63, 100))
        w2 = r.choice((0, 0, 1, 2, 5, 10, 20, 31, 63, 100))
    low, hgh = d0 - w1, d0 + w2
    ok = lambda k: (anti - k) >> 1 <= blen and 0 <= ((anti - k) >> 1) + k <= alen
    while low <= hgh and not ok(low):
        low += 1
    while hgh >= low and (anti - hgh) >> 1 >= 0 and not ok(hgh):
        hgh -= 1
    if low > hgh or anti < 0 or any(not ok(k) for k in range(low, hgh + 1) if (anti - k) >> 1 >= 0):
        return None
    if (anti - low) >> 1 < 0:
        return None
    return low, hgh, anti


def homolog(r, kind, sc):
    at = r.uniform(0.25, 0.75)
    if kind == 'long':
        n = sc(r.randint(20000, 60000))
    elif kind == 'tiny':
        n = r.randint(1, 60)
    else:
        n = sc(r.choice((r.randint(50, 500), r.randint(200, 3000), r.randint(1000, 8000))))
    core = lowcomplex(r, n) if kind == 'repeat' else rseq(r, n, at)
    if kind == 'long':
        # divergence an alignment can run through for a Mb
        sub = r.choice((0, 0.01, 0.03, 0.05, 0.1, 0.15))
        ind = r.choice((0, 0.002, 0.005, 0.01))
    else:
        sub = r.choice((0, 0.01, 0.03, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4))
        ind = r.choice((0, 0, 0.002, 0.005, 0.01, 0.03, 0.06))
    copy, cols = mutate(r, core, sub, ind, longer=kind != 'long' and r.random() < 0.3)
    if kind != 'long' and r.random() < 0.15 and len(copy) > 100:
        a = r.randrange(len(copy) - 50)
        b = min(len(copy), a + r.randint(10, 300))
        copy = copy[:a] + rseq(r, b - a) + copy[b:]
    flank = lambda: 0 if r.random() < 0.25 else r.randint(1, sc(2000) if kind != 'tiny' else 30)
    fa1, fa2, fb1, fb2 = flank(), flank(), flank(), flank()
    A = rseq(r, fa1, at) + core + rseq(r, fa2, at)
    B = rseq(r, fb1, at) + copy + rseq(r, fb2, at)
    if cols and r.random() < 0.9:
        i, j = r.choice(cols)
        x0, y0 = i + fa1, j + fb1
    else:
        x0, y0 = r.randint(0, len(A)), r.randint(0, len(B))
    return A, B, x0, y0


def tandem_case(r, sc):
    """A genome against itself in a tandem repeat: copies of a unit 1 to 200 long, mutated,
    so alignments off the main diagonal grow up to it (FastGA's borders)."""
    at = r.uniform(0.25, 0.75)
    unit = rseq(r, r.choice((1, 2, 3, 5, 8, 13, 30, 60, 120, 200)), at)
    copies = r.randint(3, max(3, sc(3000) // len(unit)))
    rep, _ = mutate(r, unit * copies, r.choice((0, 0.01, 0.05, 0.1)), r.choice((0, 0.005, 0.02)))
    f1, f2 = rseq(r, r.randint(0, 300), at), rseq(r, r.randint(0, 300), at)
    s = f1 + rep + f2
    off = len(unit) * r.randint(1, 3)
    y0 = len(f1) + r.randint(0, max(0, len(rep) - off - 1))
    x0 = y0 + off
    if r.random() < 0.5:
        x0, y0 = y0, x0
    return s, s, min(x0, len(s)), min(y0, len(s))


def self_case(r, sc):
    if r.random() < 0.5:
        return tandem_case(r, sc)
    at = r.uniform(0.25, 0.75)
    seg = lowcomplex(r, sc(r.randint(100, 2000))) if r.random() < 0.3 else rseq(r, sc(r.randint(100, 3000)), at)
    parts, starts = [], []
    pos = 0
    for _ in range(r.randint(2, 4)):
        gap = rseq(r, r.choice((0, r.randint(1, 50), sc(r.randint(50, 2000)))), at)
        parts.append(gap)
        pos += len(gap)
        copy, _ = mutate(r, seg, r.choice((0, 0.02, 0.05, 0.1, 0.2)), r.choice((0, 0.005, 0.02)))
        starts.append(pos)
        parts.append(copy)
        pos += len(copy)
    parts.append(rseq(r, r.randint(0, 500), at))
    s = ''.join(parts)
    i, j = r.sample(range(len(starts)), 2)
    off = r.randint(0, len(seg) // 2)
    # A at copy i, B at copy j: diagonal starts[i] - starts[j]
    return s, s, starts[i] + off, starts[j] + off


def case(r, idx, kind, scale):
    sc = lambda n: max(1, int(n * scale))
    while True:
        if kind == 'self':
            A, B, x0, y0 = self_case(r, sc)
        elif kind == 'rand':
            n1 = r.choice((r.randint(1, 100), sc(r.randint(100, 3000))))
            n2 = r.choice((r.randint(1, 100), sc(r.randint(100, 3000))))
            A, B = rseq(r, n1), rseq(r, n2)
            x0, y0 = r.randint(0, n1), r.randint(0, n2)
        else:
            A, B, x0, y0 = homolog(r, kind, sc)
        t = tube(r, len(A), len(B), x0, y0, wide=(kind == 'wide'))
        if t is None:
            continue
        low, hgh, anti = t
        lbord = hbord = -1
        if kind == 'self':
            if low > 0:
                lbord = low - 1
            elif hgh < 0:
                hbord = -(hgh + 1)
            else:
                continue   # FastGA aligns nothing on a tube across the main diagonal
        break
    acomp = r.random() < 0.5
    if acomp:
        A = A[::-1].translate(COMP)
    m = r.choice((r.uniform(0.15, 0.85), r.uniform(0.3, 0.7)))
    fr = [m / 2 + r.uniform(-0.02, 0.02), (1 - m) / 2, (1 - m) / 2, m / 2]
    s = sum(fr)
    fr = [f32(v / s) for v in fr]
    corr = r.choice(CORRS) if r.random() < 0.5 else CORRS[0]
    head = ','.join([f'{kind}{idx}', str(int(acomp)), str(low), str(hgh), str(anti), str(lbord),
                     str(hbord)] + [f'{v:08x}' for v in fr] + [f'{f64(corr):016x}'])
    return f'>{head}\n{A}\n>{kind}{idx}.b\n{B}\n'


def main():
    seed, n = int(sys.argv[1]), int(sys.argv[2])
    scale = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    r = random.Random(seed)
    kinds = ['hom'] * 8 + ['repeat'] * 2 + ['self'] * 2 + ['rand', 'tiny', 'wide'] + ['long']
    if len(sys.argv) > 4:
        kinds = sys.argv[4].split(',')
    out = sys.stdout
    for i in range(n):
        out.write(case(r, i, r.choice(kinds), scale))


if __name__ == '__main__':
    main()
