#!/usr/bin/env python3
"""Compare mmat search output with blastn's (both -outfmt 6), query by query.

Usage: compare_search.py MMAT.tsv BLAST.tsv QUERIES.fa [--evalue 1e-10] [--min-len 100]

Prints a TSV of measures, then the first differences. Both files must list
queries in the same order (the order of QUERIES.fa, as both tools write them).
The stage-4 gate, against blastn -task dc-megablast on the 2,000-piece set:
  found      queries with a hit of >= --min-len columns and e-value <= --evalue:
             mmat's at least 99% of blastn's
  same_best  of queries both found, the best hit (the first line) on the same
             sequence, strand, and overlapping blastn's: at least 99%
  evalue_2x  of hits with the same query, subject and coordinates, the e-value
             within a factor 2 of blastn's: reported
Reads both files once, one query at a time, so 4 million lines need little memory.
"""
import argparse
import itertools
import sys


def blocks(path, order):
    """Yields (query, [lines]) for every query in `order`, [] when it has none."""
    with open(path) as f:
        it = itertools.groupby((l.rstrip('\n') for l in f), key=lambda l: l.split('\t', 1)[0])
        cur = next(it, None)
        for q in order:
            if cur is not None and cur[0] == q:
                yield q, list(cur[1])
                cur = next(it, None)
            else:
                yield q, []
        if cur is not None:
            sys.exit(f'{path}: query {cur[0]} is not in the query file, or out of order')


def names(fasta):
    out = []
    with open(fasta) as f:
        for l in f:
            if l.startswith('>'):
                out.append(l[1:].split()[0])
    return out


def ev(s):
    return float(s)


def found(lines, emax, min_len):
    return any(int(l.split('\t')[3]) >= min_len and ev(l.split('\t')[10]) <= emax for l in lines)


def place(line):
    c = line.split('\t')
    s, e = int(c[8]), int(c[9])
    return c[1], s <= e, min(s, e), max(s, e)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mmat')
    ap.add_argument('blast')
    ap.add_argument('queries')
    ap.add_argument('--evalue', type=float, default=1e-10)
    ap.add_argument('--min-len', type=int, default=100)
    ap.add_argument('--show', type=int, default=10, help='differences to show')
    a = ap.parse_args()
    order = names(a.queries)
    n = dict(queries=len(order), lines_mmat=0, lines_blast=0, lines_identical=0, lines_only_mmat=0,
             lines_only_blast=0, queries_identical=0, found_mmat=0, found_blast=0, found_both=0,
             same_best=0, hits_matched=0, evalue_2x=0, evalue_same=0, bits_same=0)
    shown = []
    for (q, m), (_, b) in zip(blocks(a.mmat, order), blocks(a.blast, order)):
        n['lines_mmat'] += len(m)
        n['lines_blast'] += len(b)
        if m == b:
            n['queries_identical'] += 1
        sm, sb = set(m), set(b)
        n['lines_identical'] += len(sm & sb)
        n['lines_only_mmat'] += len(sm - sb)
        n['lines_only_blast'] += len(sb - sm)
        if (sm ^ sb) and len(shown) < a.show:
            shown.append((q, sorted(sm - sb)[:3], sorted(sb - sm)[:3]))
        fm, fb = found(m, a.evalue, a.min_len), found(b, a.evalue, a.min_len)
        n['found_mmat'] += fm
        n['found_blast'] += fb
        if fm and fb:
            n['found_both'] += 1
            pm, pb = place(m[0]), place(b[0])
            if pm[:2] == pb[:2] and pm[2] <= pb[3] and pb[2] <= pm[3]:
                n['same_best'] += 1
        key = lambda l: tuple(l.split('\t')[i] for i in (1, 6, 7, 8, 9))
        km = {key(l): l.split('\t') for l in m}
        for l in b:
            c = km.get(key(l))
            if c is None:
                continue
            cb = l.split('\t')
            n['hits_matched'] += 1
            em, eb = ev(c[10]), ev(cb[10])
            n['evalue_same'] += c[10] == cb[10]
            n['bits_same'] += c[11] == cb[11]
            if (em == 0 and eb == 0) or (em > 0 and eb > 0 and max(em, eb) / min(em, eb) <= 2):
                n['evalue_2x'] += 1
    for k, v in n.items():
        print(f'{k}\t{v}')
    fb = max(n['found_blast'], 1)
    print(f"found_pct_of_blast\t{100 * n['found_mmat'] / fb:.2f}")
    print(f"same_best_pct\t{100 * n['same_best'] / max(n['found_both'], 1):.2f}")
    print(f"evalue_2x_pct\t{100 * n['evalue_2x'] / max(n['hits_matched'], 1):.2f}")
    gate = n['found_mmat'] >= 0.99 * n['found_blast'] and n['same_best'] >= 0.99 * n['found_both']
    print(f'gate\t{"pass" if gate else "FAIL"}')
    for q, om, ob in shown:
        print(f'# {q}', file=sys.stderr)
        for l in om:
            print(f'#  mmat  {l}', file=sys.stderr)
        for l in ob:
            print(f'#  blast {l}', file=sys.stderr)


if __name__ == '__main__':
    main()
