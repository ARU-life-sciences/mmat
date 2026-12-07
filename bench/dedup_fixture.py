#!/usr/bin/env python3
"""Writes tests/data/align/fastga_dedup.txt.gz from the CASE.dedup.gz files of
`fastga_calls.sh run`: FastGA's lists before its removal of duplicates (P lines), with what it
left (L) and its counts (D), for the contig pairs where it fused alignments or FG-10 happened.
Takes each case's pairs from the shortest list up, to at most MAX_LINES P lines per case
(default 2000), as a block `>CASE`. src/align/dedup.rs's test runs mmat's removal on them.

  python3 -I dedup_fixture.py OUT_DIR FIXTURE [MAX_LINES] CASE...
"""
import gzip
import sys
from collections import defaultdict


def pairs(path):
    by = defaultdict(list)
    for line in gzip.open(path, 'rt'):
        f = line.split('\t', 4)
        by[(f[1], f[2], f[3])].append(line)
    return by


def main(out, fixture, cap, *cases):
    cap = int(cap)
    with gzip.open(fixture, 'wt', compresslevel=9) as w:
        for c in cases:
            by = pairs(f'{out}/{c}.dedup.gz')
            # (P lines, the pair's lines), shortest first, ties by contig pair
            sized = sorted((sum(l[0] == 'P' for l in v), k, v) for k, v in by.items())
            n, kept, ev = 0, 0, [0] * 5
            w.write(f'>{c}\n')
            for size, _, v in sized:
                if n + size > cap:
                    break
                n += size
                kept += 1
                for l in v:
                    w.write(l)
                    if l[0] == 'D':
                        for i, x in enumerate(l.rstrip('\n').split('\t')[6:11]):
                            ev[i] += int(x)
            print(f'{c}: {kept} of {len(by)} pairs, {n} alignments before removal; same start or end {ev[0]} '
                  f'(FG-09 {ev[1]}), fused {ev[2]}, boxed in {ev[3]}, FG-10 {ev[4]}')


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) > 2 and a[2].isdigit():
        main(a[0], a[1], a[2], *a[3:])
    else:
        main(a[0], a[1], 2000, *a[2:])
