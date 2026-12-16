#!/usr/bin/env python3
"""What each fix changes, by kind: reads bench/fixes_effect.sh's DIFFS output for one case and pair
(OUT/CASE.PAIR.fixed.paf.gz and OUT/CASE.PAIR.RUN.diff.gz) and sorts every line that differs between
a run (exact, or -NN: the default with fix NN off) and the default into one kind:

  same ends       a line of the other side has the same contigs, strand and ends (its differences
                  or CIGAR differ)
  ends moved      a line of the other side overlaps it on the same contigs, strand and diagonal, by
                  half the shorter span or more in A and in B (each line paired once)
  inside          it lies within an alignment of the other side (90% of its A and B spans covered)
  mirror          a genome against itself: its mirror image (A and B swapped) is a line of the other
                  side, the default writing each alignment with its mirror (FG-14)
  cut-offs        it fails the documented cut-offs (mean span under -l, or more than 1 - i
                  differences per base of it), which the default applies (FG-05)
  new region      none of these

Lines only in the run are 'lost' by the fix, those only in the default 'gained'. Each line takes the
first kind that fits, in the order above. Of the same-ended pairs, rows 'same ends: fewer' and 'same
ends: more' count those where the default's line has fewer or more differences (df:i:) than the
run's (the rest have as many).

  fixes_diffs.py OUT CASE PAIR [-l 100] [-i 0.7] [--examples 2]
prints a TSV (run, side, kind, lines) and, with --examples, a few lines of each kind.
"""
import argparse
import collections
import glob
import gzip
import os
import sys

BUCKET = 10_000  # diagonal buckets


def parse(line):
    f = line.rstrip('\n').split('\t')
    df = next((int(x[5:]) for x in f[12:] if x.startswith('df:i:')), None)
    q, qs, qe, st, t, ts, te = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])
    return (q, t, st, qs, qe, ts, te, df)


def diag(r):
    q, t, st, qs, qe, ts, te, _ = r
    return (qs - ts) if st == '+' else (qs + te)


class Index:
    """Alignments by contigs, strand and diagonal bucket, sorted by A start."""

    def __init__(self, recs):
        self.b = collections.defaultdict(list)
        for r in recs:
            self.b[(r[0], r[1], r[2], diag(r) // BUCKET)].append(r)
        for v in self.b.values():
            v.sort(key=lambda r: r[3])

    def near(self, r):
        d = diag(r) // BUCKET
        for dd in (d - 1, d, d + 1):
            k = (r[0], r[1], r[2], dd)
            if k in self.b:
                yield from self.b[k]


def ov(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def overlaps(x, y, frac):
    """x and y overlap by frac of the shorter span, in A and in B."""
    a = ov(x[3], x[4], y[3], y[4]) >= frac * max(1, min(x[4] - x[3], y[4] - y[3]))
    b = ov(x[5], x[6], y[5], y[6]) >= frac * max(1, min(x[6] - x[5], y[6] - y[5]))
    return a and b


def inside(x, y):
    """x within y: 90% of x's spans covered by y's."""
    return (ov(x[3], x[4], y[3], y[4]) >= 0.9 * max(1, x[4] - x[3])
            and ov(x[5], x[6], y[5], y[6]) >= 0.9 * max(1, x[6] - x[5]))


def mirror(r):
    q, t, st, qs, qe, ts, te, df = r
    return (t, q, st, ts, te, qs, qe)


def classify(mine, theirs, theirs_all, self_pair, lmin, rate):
    """Kinds of the lines `mine` (only on one side) against `theirs` (only on the other) and
    `theirs_all` (the other side's whole PAF)."""
    kinds = collections.OrderedDict((k, []) for k in ('same ends', 'same ends: fewer', 'same ends: more', 'ends moved',
                                                      'inside', 'mirror', 'cut-offs', 'new region'))
    # each line paired at most once with one of the other side: same ends first
    same = collections.Counter(r[:7] for r in mine) & collections.Counter(r[:7] for r in theirs)
    left, mc = [], collections.Counter(same)
    pick = collections.defaultdict(list)
    for y in theirs:
        pick[y[:7]].append(y)
    for r in mine:
        if mc[r[:7]] > 0:
            mc[r[:7]] -= 1
            kinds['same ends'].append(r)
            o = pick[r[:7]].pop()
            if r[7] is not None and o[7] is not None and r[7] != o[7]:
                kinds['same ends: ' + ('fewer' if r[7] < o[7] else 'more')].append(r)
        else:
            left.append(r)
    free, tc = [], collections.Counter(same)
    for y in theirs:
        if tc[y[:7]] > 0:
            tc[y[:7]] -= 1
        else:
            free.append(y)
    other = Index(free)
    used = set()
    rest = []
    for r in left:
        hit = None
        for y in other.near(r):
            if id(y) not in used and overlaps(r, y, 0.5):
                hit = y
                break
        if hit is not None:
            used.add(id(hit))
            kinds['ends moved'].append(r)
        else:
            rest.append(r)
    allx = Index(theirs_all)
    mirrors = {r[:7] for r in theirs_all} if self_pair else set()
    for r in rest:
        if any(inside(r, y) for y in allx.near(r)):
            kinds['inside'].append(r)
        elif self_pair and mirror(r) in mirrors:
            kinds['mirror'].append(r)
        elif r[7] is not None and ((r[4] - r[3]) + (r[6] - r[5]) < 2 * lmin
                                   or 2 * r[7] > rate * ((r[4] - r[3]) + (r[6] - r[5]))):
            kinds['cut-offs'].append(r)
        else:
            kinds['new region'].append(r)
    return kinds


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('out')
    ap.add_argument('case')
    ap.add_argument('pair')
    ap.add_argument('-l', type=int, default=100)
    ap.add_argument('-i', type=float, default=0.7)
    ap.add_argument('--examples', type=int, default=0)
    a = ap.parse_args()
    pre = os.path.join(a.out, f'{a.case}.{a.pair}')
    with gzip.open(pre + '.fixed.paf.gz', 'rt') as f:
        fixed_lines = f.read().splitlines()
    fixed = [parse(l) for l in fixed_lines]
    self_pair = a.pair.endswith('_')
    print('run\tside\tkind\tlines')
    for d in sorted(glob.glob(pre + '.*.diff.gz')):
        run = d[len(pre) + 1:-len('.diff.gz')]
        only_run, only_fixed = [], []
        with gzip.open(d, 'rt') as f:
            for l in f:
                (only_fixed if l.startswith('\t') else only_run).append(l.lstrip('\t').rstrip('\n'))
        gone = collections.Counter(only_fixed)
        run_all = [parse(l) for l in only_run]
        for l in fixed_lines:
            if gone[l] > 0:
                gone[l] -= 1
            else:
                run_all.append(parse(l))
        r_only, f_only = [parse(l) for l in only_run], [parse(l) for l in only_fixed]
        for side, mine, theirs, theirs_all in (('lost', r_only, f_only, fixed), ('gained', f_only, r_only, run_all)):
            kinds = classify(mine, theirs, theirs_all, self_pair, a.l, 1 - a.i)
            for k, v in kinds.items():
                if v and not (side == 'lost' and k.startswith('same ends:')):
                    print(f'{run}\t{side}\t{k}\t{len(v)}')
                    for r in v[:a.examples]:
                        print(f'#\t{run}\t{side}\t{k}\t' + ' '.join(map(str, r)))
        sys.stdout.flush()


if __name__ == '__main__':
    main()
