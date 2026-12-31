#!/usr/bin/env python3
"""cmp.py A.tsv B.tsv QUERIES.fa NAME_A NAME_B [--only names.txt] [--diff out.txt] [--lines out.tsv]

Compares two blastn -outfmt 6 outputs query by query (in QUERIES.fa's order):
how many queries are identical, differ only in line order, or differ in their
lines; lines only in A and only in B; whether the first (best) line is the
same. --only restricts to the queries listed; --diff writes the names of the
queries that differ; --lines writes their differing lines ('<' A only, '>' B only)."""
import argparse, collections
p = argparse.ArgumentParser()
for a in ('a', 'b', 'queries', 'na', 'nb'): p.add_argument(a)
p.add_argument('--only'); p.add_argument('--diff'); p.add_argument('--lines')
o = p.parse_args()
order = [l[1:].split()[0] for l in open(o.queries) if l.startswith('>')]
if o.only:
    keep = set(l.strip() for l in open(o.only) if l.strip())
    order = [q for q in order if q in keep]
want = set(order)
def load(path):
    d = collections.defaultdict(list)
    for l in open(path):
        q = l.split('\t', 1)[0]
        if q in want: d[q].append(l.rstrip('\n'))
    return d
A, B = load(o.a), load(o.b)
same = reorder = differ = besteq = 0; only_a = only_b = 0; diffq = []; out = []
for q in order:
    a, b = A.get(q, []), B.get(q, [])
    if a == b: same += 1; continue
    ca, cb = collections.Counter(a), collections.Counter(b)
    if ca == cb: reorder += 1; diffq.append(q); continue
    differ += 1; diffq.append(q)
    oa, ob = ca - cb, cb - ca
    only_a += sum(oa.values()); only_b += sum(ob.values())
    if a[:1] == b[:1]: besteq += 1
    out += ['<\t' + l for l in a if l in oa] + ['>\t' + l for l in b if l in ob]
na, nb = sum(len(v) for v in A.values()), sum(len(v) for v in B.values())
print(f'{o.na} vs {o.nb}: {len(order)} queries; {o.na} {na:,} lines, {o.nb} {nb:,} lines')
print(f'identical {same}; same lines in another order {reorder}; different lines {differ} '
      f'(best line the same in {besteq}); lines only in {o.na} {only_a:,}, only in {o.nb} {only_b:,}')
if o.diff: open(o.diff, 'w').write(''.join(q + '\n' for q in diffq))
if o.lines: open(o.lines, 'w').write(''.join(l + '\n' for l in out[:50000]))
for l in out[:12]: print('  ' + l)
