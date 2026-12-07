#!/usr/bin/env python3
"""FG-10's effect (notes/fastga_code_review.md): FastGA's lists before its removal of duplicates
(the P lines of fastga_calls.sh's CASE.dedup.gz) through a Python port of the removal, as FastGA
does it (checked against its L lines) and with an alignment that is boxed in leaving the
comparisons, as the first pass does (fixed); prints how many lists come out as FastGA's, how the
survivors differ with the fix, and how FG-10's events split. Job 169041, on the four cases.

  python3 -I dedup_fg10.py CASE.dedup.gz...
"""
import gzip
import sys
from collections import defaultdict

T, FUZZ = 100, 10


def entwine(j, k):
    jt, kt = j[5], k[5]
    where = -1
    y2, b2 = j[2], k[2]
    jp, kp = j[0] // T, k[0] // T
    ac = kp * T
    ji, ki = 1 + 2 * (kp - jp), 1
    for i in range(1, ji, 2):
        y2 += jt[i]
    if ji == 1:
        yp = y2 + (jt[ji] * (k[0] - j[0])) // (ac + T - j[0])
    else:
        yp = y2 + (jt[ji] * (k[0] - ac)) // T
    mn = b2 - yp

    def closer(mn, i):
        if mn < 0 and mn < i:
            return 0 if i >= 0 else i
        if mn > 0 and mn > i:
            return 0 if i <= 0 else i
        return mn
    ae = min(j[1], k[1])
    ac += T
    while ac < ae:
        y2 += jt[ji]
        b2 += kt[ki]
        ji += 2
        ki += 2
        i = b2 - y2
        mn = closer(mn, i)
        if i == 0:
            where = ac
        ac += T
    ac -= T
    if ae == j[1]:
        y2 = j[3]
        b2 += (kt[ki] * (ae - ac)) // T
    else:
        b2 = k[3]
        y2 += (jt[ji] * (ae - ac)) // T
    return closer(mn, b2 - y2), where


def dedup(recs, fixed):
    """recs: [abpos, aepos, bbpos, bepos, diffs, trace]; all values >= 0 where // is used."""
    r = sorted(recs, key=lambda x: x[0])
    n = len(r)
    gone = [False] * n
    ev = defaultdict(int)
    for j in range(n - 1, -1, -1):
        o = r[j]
        for k in range(j + 1, n):
            w = r[k]
            if o[1] <= w[0]:
                break
            if gone[k]:
                continue
            if o[0] == w[0] and o[2] == w[2]:
                if o[1] == w[1] and o[3] == w[3]:
                    dw = o[4] < w[1]
                else:
                    dw = o[1] > w[1]
            elif o[1] == w[1] and o[3] == w[3]:
                dw = o[0] < w[0]
            else:
                continue
            if dw:
                gone[k] = True
            else:
                gone[j] = True
                break
    for j in range(n - 1, -1, -1):
        if gone[j]:
            continue
        o = r[j]
        for k in range(j + 1, n):
            w = r[k]
            if o[1] <= w[0]:
                break
            if gone[k]:
                continue
            if o[3] <= w[2] or o[2] >= w[3]:
                continue
            dist, at = entwine(o, w)
            if at != -1:
                if gone[j]:
                    ev['fg10 fused (both lost)'] += 1
                oc = 2 * (((at - o[0]) - 1) // T + 1)
                wc = 2 * (((at - w[0]) - 1) // T + 1)
                t = o[5][:oc] + w[5][wc:]
                o = r[j] = [o[0], w[1], o[2], w[3], sum(t[0::2]), t]
                gone[k] = True
                continue
            if dist != 0:
                if (o[1] - o[0]) + FUZZ >= w[1] - w[0]:
                    if w[1] <= o[1] + FUZZ and w[2] >= o[2] - FUZZ and w[3] <= o[3] + FUZZ:
                        if gone[j]:
                            ev['fg10 drops a later one'] += 1
                        gone[k] = True
                elif o[1] <= w[1] + FUZZ and o[2] >= w[2] - FUZZ and o[3] <= w[3] + FUZZ and o[0] >= w[0] - FUZZ:
                    if gone[j]:
                        ev['fg10 dropped again'] += 1
                    gone[j] = True
                    if fixed:
                        break
    return [x for x, g in zip(r, gone) if not g], ev


def fnv(t):
    h = 0xcbf29ce484222325
    for v in t:
        h = ((h ^ v) * 0x100000001b3) & 0xffffffffffffffff
    return f'{h:016x}'


def main(*paths):
    for path in paths:
        by = defaultdict(lambda: ([], [], None))
        pre, left, d = defaultdict(list), defaultdict(list), {}
        for line in gzip.open(path, 'rt'):
            f = line.rstrip('\n').split('\t')
            key = tuple(f[1:4])
            if f[0] == 'P':
                t = [int(x) for x in f[9].split(',') if x]
                pre[key].append([int(x) for x in f[4:9]] + [t])
            elif f[0] == 'L':
                left[key].append('\t'.join(f[4:]))
            else:
                d[key] = f
        same = bad = 0
        lost = cov = 0
        evs = defaultdict(int)
        for key, recs in pre.items():
            got, ev = dedup([list(r[:5]) + [list(r[5])] for r in recs], False)
            mine = [f'{x[0]}\t{x[1]}\t{x[2]}\t{x[3]}\t{x[4]}\t{len(x[5])}\t{fnv(x[5])}' for x in got]
            if mine == left[key]:
                same += 1
            else:
                bad += 1
            for k, v in ev.items():
                evs[k] += v
            fx, _ = dedup([list(r[:5]) + [list(r[5])] for r in recs], True)
            lost += len(fx) - len(got)
            cov += sum(x[1] - x[0] for x in fx) - sum(x[1] - x[0] for x in got)
        print(f'{path}: {same} of {same + bad} lists left as FastGA leaves them; with FG-10 fixed, '
              f'{lost:+d} alignments and {cov:+d} bases of A covered; ' + ', '.join(f'{k} {v}' for k, v in sorted(evs.items())))


if __name__ == '__main__':
    main(*sys.argv[1:])
