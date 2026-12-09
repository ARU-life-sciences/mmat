#!/usr/bin/env python3
"""Makes one 'multi' case for sam_fuzz.sh: what SAM output depends on beyond the hits.

Usage: sam_fuzz.py SEED OUTDIR

A genome of 2-6 sequences (names plain, accession-like or with dots and dashes; lengths 2-60 kb;
some soft-masked stretches, the odd N run) and 3-10 queries: mutated copies of genome pieces, often
reverse-complemented, sometimes two pieces joined, with lower case, N runs and IUPAC letters
(R, Y, K, M, S, W, B, D, H, V) put in, descriptions after some names, and random queries with no
hit. One seed in eight has only random queries, so that nothing is found at all.

Writes OUTDIR/g.fa and OUTDIR/q.fa. The same SEED gives the same files.
"""
import random
import sys

COMP = str.maketrans('ACGTacgtRYKMSWBDHVNrykmswbdhvn', 'TGCAtgcaYRMKSWVHDBNyrmkswvhdbn')
NAMES = ['chr1', 'chr2', 'scaffold_12', 'ctg.7', 'X', 'Contig-3_pilon', 'OU015568.1', 'NC_000001.11',
         'HiC_scaffold_4', 'mito', 'unplaced.103', 'LR990591.1', 'tig00000012_1']


def rand_seq(rng, n):
    return ''.join(rng.choices('ACGT', k=n))


def mutate(rng, s, sub, indel):
    out = []
    for c in s:
        r = rng.random()
        if r < indel / 2:
            continue
        if r < indel:
            out.append(rand_seq(rng, rng.choice([1, 1, 2, 3, 5])))
        out.append(rng.choice('ACGT') if rng.random() < sub else c)
    return ''.join(out)


def dress(rng, s):
    """Lower case, N runs and IUPAC letters, here and there."""
    s = list(s)
    for _ in range(rng.choice([0, 1, 2])):
        a = rng.randrange(len(s))
        for i in range(a, min(len(s), a + rng.randint(5, 200))):
            s[i] = s[i].lower()
    for _ in range(rng.choice([0, 0, 1])):
        a = rng.randrange(len(s))
        for i in range(a, min(len(s), a + rng.randint(1, 30))):
            s[i] = 'N'
    for _ in range(rng.choice([0, 0, 1, 3])):
        s[rng.randrange(len(s))] = rng.choice('RYKMSWBDHV')
    return ''.join(s)


def main():
    seed, out = int(sys.argv[1]), sys.argv[2]
    rng = random.Random(seed * 7919 + 17)
    names = rng.sample(NAMES, rng.randint(2, 6))
    genome = {}
    for n in names:
        g = list(rand_seq(rng, rng.randint(2000, 60000)))
        for _ in range(rng.choice([0, 1, 3])):
            a = rng.randrange(len(g))
            for i in range(a, min(len(g), a + rng.randint(50, 2000))):
                g[i] = g[i].lower()
        if rng.random() < 0.3:
            a = rng.randrange(len(g))
            g[a:a + 100] = 'N' * len(g[a:a + 100])
        genome[n] = ''.join(g)
    with open(f'{out}/g.fa', 'w') as f:
        for n in names:
            desc = ' some description' if rng.random() < 0.5 else ''
            f.write(f'>{n}{desc}\n')
            g = genome[n]
            for i in range(0, len(g), 80):
                f.write(g[i:i + 80] + '\n')
    nothing = rng.random() < 0.125
    with open(f'{out}/q.fa', 'w') as f:
        for k in range(rng.randint(3, 10)):
            if nothing or rng.random() < 0.2:
                q = rand_seq(rng, rng.randint(100, 1500))
            else:
                parts = []
                for _ in range(1 if rng.random() < 0.7 else 2):
                    n = rng.choice(names)
                    g = genome[n].upper()
                    ln = rng.randint(150, min(2500, len(g)))
                    a = rng.randrange(0, len(g) - ln + 1)
                    p = g[a:a + ln]
                    if rng.random() < 0.5:
                        p = p[::-1].translate(COMP)
                    parts.append(mutate(rng, p, rng.choice([0.0, 0.02, 0.08, 0.15]), rng.choice([0.0, 0.01, 0.03])))
                q = rand_seq(rng, rng.randint(0, 100)).join(parts)
                q = rand_seq(rng, rng.choice([0, 0, 20, 300])) + q + rand_seq(rng, rng.choice([0, 0, 15, 200]))
            q = dress(rng, q)
            desc = ' a query description' if rng.random() < 0.3 else ''
            f.write(f'>q{k}_{seed}{desc}\n{q}\n')


if __name__ == '__main__':
    main()
