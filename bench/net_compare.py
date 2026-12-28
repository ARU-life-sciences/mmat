#!/usr/bin/env python3
"""Checks and compares one-to-one nets (mmat net output) of the same genome pair.

Usage: net_compare.py NET_A.paf NET_B.paf R.bed [SAMPLES] [--aligned PAF]

For each net (its records tagged nt:A:K or nt:A:P): that no base of either genome is in two
records; how much of each target sequence (>= 1 Mb kept) its main query partner holds. Then, at
SAMPLES target bases drawn evenly from net A's (default 200,000), whether net B has the base too
and pairs it with the same query sequence and strand, within 10 bases of the same place (through
each record's path: cg:Z: with = and X, else cs:Z:). And how many of R.bed's bases (paftools.js call's R
lines) each net keeps; with --aligned, also of those R bases that PAF's primary alignments align
(paftools counts the target bases in an alignment's deletions as covered: on two haplotypes, mostly
insertions only the target has, which a one-to-one net should leave unpaired or pair only through a
long deletion).
"""
import bisect, random, re, sys
from collections import defaultdict

def load(path):
    recs = []
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if not any(t in ('nt:A:K', 'nt:A:P') for t in f[12:]):
            continue
        recs.append((f[5], int(f[7]), int(f[8]), f[0], int(f[2]), int(f[3]), f[4], runs_of(f[12:])))
    return recs

CS = re.compile(r'([:=*+-])(\d+|[A-Za-z]+)')
CG = re.compile(r'(\d+)([=XIDM])')

def runs_of(tags):
    """(op, length) runs from cg:Z: (=, X, I, D) or else cs:Z:."""
    for t in tags:
        if t.startswith('cg:Z:') and 'M' not in t:
            return [(o, int(n)) for n, o in CG.findall(t[5:])]
    for t in tags:
        if t.startswith('cs:Z:'):
            runs = []
            for o, a in CS.findall(t[5:]):
                op, n = {':': ('=', 0), '=': ('=', len(a)), '*': ('X', 1), '+': ('I', len(a)), '-': ('D', len(a))}[o]
                runs.append((op, int(a) if o == ':' else n))
            return runs
    raise SystemExit('a record has no path')

def steps(rec):
    """Target offsets where runs using the target begin, and the query offsets there."""
    ts, qs, kind = [], [], []
    t = q = 0
    for op, n in rec[7]:
        if op in '=XD':
            ts.append(t); qs.append(q); kind.append(op)
        if op in '=XD':
            t += n
        if op in '=XI':
            q += n
    return ts, qs, kind

def overlaps(spans):
    n = 0
    by = defaultdict(list)
    for c, s, e in spans:
        by[c].append((s, e))
    for v in by.values():
        v.sort()
        end = -1
        for s, e in v:
            if s < end:
                n += 1
            end = max(end, e)
    return n

def merged(spans):
    by = defaultdict(list)
    for c, s, e in spans:
        by[c].append((s, e))
    out = {}
    for c, v in by.items():
        v.sort()
        m = []
        for s, e in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out

def minus(a, b):
    out = {}
    for c, va in a.items():
        vb, j, m = b.get(c, []), 0, []
        for s, e in va:
            while j < len(vb) and vb[j][1] <= s:
                j += 1
            k = j
            while k < len(vb) and vb[k][0] < e:
                if vb[k][0] > s:
                    m.append([s, vb[k][0]])
                s = max(s, vb[k][1])
                k += 1
            if s < e:
                m.append([s, e])
        out[c] = m
    return out

def deletions(path):
    """Target stretches in the deletions of a PAF's primary alignments."""
    out = []
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if 'tp:A:P' not in f[12:]:
            continue
        t = int(f[7])
        for op, n in runs_of(f[12:]):
            if op == 'D':
                out.append((f[5], t, t + n))
            if op in '=XD':
                t += n
    return merged(out)

def inter(a, b):
    tot = 0
    for c, va in a.items():
        vb = b.get(c, [])
        i = j = 0
        while i < len(va) and j < len(vb):
            s, e = max(va[i][0], vb[j][0]), min(va[i][1], vb[j][1])
            if s < e:
                tot += e - s
            if va[i][1] < vb[j][1]:
                i += 1
            else:
                j += 1
    return tot

STEPS = {}

def place(rec, t):
    """The query base paired with target base t (in a deletion: the query base after it)."""
    key = id(rec)
    if key not in STEPS:
        STEPS[key] = steps(rec)
    ts, qs, kind = STEPS[key]
    off = t - rec[1]
    i = bisect.bisect_right(ts, off) - 1
    q = qs[i] + (off - ts[i] if kind[i] != 'D' else 0)
    return rec[4] + q if rec[6] == '+' else rec[5] - 1 - q

def main():
    args = sys.argv[1:]
    aligned = None
    if '--aligned' in args:
        i = args.index('--aligned')
        aligned = args[i + 1]
        del args[i:i + 2]
    sys.argv[1:] = args
    a, b, rbed = load(args[0]), load(args[1]), args[2]
    samples = int(args[3]) if len(args) > 3 else 200_000
    R = merged((l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(rbed))
    rbases = sum(e - s for v in R.values() for s, e in v)
    RA = minus(R, deletions(aligned)) if aligned else None
    rabases = sum(e - s for v in RA.values() for s, e in v) if aligned else 0
    for name, n in ((sys.argv[1], a), (sys.argv[2], b)):
        tov = overlaps((r[0], r[1], r[2]) for r in n)
        qov = overlaps((r[3], r[4], r[5]) for r in n)
        part = defaultdict(lambda: defaultdict(int))
        for r in n:
            part[r[0]][r[3]] += r[2] - r[1]
        big = {t: d for t, d in part.items() if sum(d.values()) >= 1_000_000}
        main_b = sum(max(d.values()) for d in big.values())
        all_b = sum(sum(d.values()) for d in big.values())
        T = merged((r[0], r[1], r[2]) for r in n)
        print(f"{name}: {len(n)} records; overlapping pairs: target {tov}, query {qov}; "
              f"{len(big)} target sequences with >= 1 Mb kept, {100 * main_b / all_b:.2f}% of their kept bases from their main partner; "
              f"paftools R bases kept: {inter(R, T)} of {rbases} ({100 * inter(R, T) / rbases:.2f}%)"
              + (f", of those {aligned} aligns: {inter(RA, T)} of {rabases} ({100 * inter(RA, T) / rabases:.2f}%)" if aligned else ""))
    # agreement at sampled target bases
    idx = defaultdict(list)
    for r in b:
        idx[r[0]].append(r)
    for v in idx.values():
        v.sort(key=lambda r: r[1])
    starts = {c: [r[1] for r in v] for c, v in idx.items()}
    rng = random.Random(1)
    total = sum(r[2] - r[1] for r in a)
    picks = sorted(rng.randrange(total) for _ in range(samples))
    acc, i, covered, agree = 0, 0, 0, 0
    for r in a:
        ln = r[2] - r[1]
        while i < len(picks) and picks[i] < acc + ln:
            t = r[1] + (picks[i] - acc)
            v = idx.get(r[0], [])
            j = bisect.bisect_right(starts.get(r[0], []), t) - 1
            if j >= 0 and v[j][2] > t:
                covered += 1
                o = v[j]
                if o[3] == r[3] and o[6] == r[6] and abs(place(o, t) - place(r, t)) <= 10:
                    agree += 1
            i += 1
        acc += ln
    print(f"{samples} target bases of {sys.argv[1]}: {covered} kept by {sys.argv[2]} too "
          f"({100 * covered / samples:.2f}%), {agree} of those paired alike ({100 * agree / max(1, covered):.2f}%)")

main()
