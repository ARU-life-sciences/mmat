#!/usr/bin/env python3
"""Makes one case for search_fuzz.sh: a random genome with copies of the queries planted
across the places where mmat's or BLAST's handling of a long sequence changes.

Usage: search_fuzz.py MODE SEED OUTDIR

MODE edge:  one 2.3 Mb sequence; copies across mmat's piece edges (multiples of 2^20), where
            each piece's alignments meet the next's (BLAST sees the sequence in one chunk).
MODE repeat: one 1.1 Mb sequence; queries rich in short tandem repeats (periods 4-14), so that
            alignments on nearby diagonals overlap and contain one another, with copies across the
            one piece edge.
MODE chunk: one 10.2 Mb sequence; copies across BLAST's subject chunks (5,000,000 letters
            overlapping by 100, so chunks start at multiples of 4,999,900), where BLAST starts
            its two-hit table afresh, bounds extensions and merges alignments in the overlap.
MODE short: one 1.1 Mb sequence; queries of 18-90 letters (blastn-short's), some with tandem
            repeats, with copies across the one piece edge.

Writes OUTDIR/g.fa, OUTDIR/q.fa and OUTDIR/plan.tsv (where each copy went). The queries hold
repeats of their own pieces and the copies are mutated, cut and sometimes reversed, so that
alignments overlap and contain one another. The same MODE and SEED give the same files.
"""
import random
import sys

COMP = str.maketrans('ACGT', 'TGCA')


def rand_seq(rng, n):
    return ''.join(rng.choices('ACGT', k=n))


def mutate(rng, s, sub, indel):
    out = []
    for c in s:
        r = rng.random()
        if r < indel / 2:
            continue                      # deletion
        if r < indel:
            out.append(rand_seq(rng, rng.choice([1, 1, 1, 2, 3, 5, 12])))  # insertion
        if rng.random() < sub:
            out.append(rng.choice([b for b in 'ACGT' if b != c]))
        else:
            out.append(c)
    return ''.join(out)


def query(rng):
    """A query of 150-2,500 letters, often with repeats of its own pieces."""
    n = rng.randint(150, 2500)
    q = rand_seq(rng, n)
    for _ in range(rng.choice([0, 0, 1, 2, 3])):
        a = rng.randrange(0, n - 50)
        b = min(n, a + rng.randint(30, 400))
        piece = mutate(rng, q[a:b], rng.choice([0, 0.02, 0.08]), rng.choice([0, 0.01]))
        at = rng.randrange(0, len(q))
        q = q[:at] + piece + q[at:]
    return q


def tandem_query(rng):
    """A query of unique stretches and tandem repeats of short periods."""
    parts = []
    for _ in range(rng.randint(2, 6)):
        if rng.random() < 0.5:
            parts.append(rand_seq(rng, rng.randint(20, 300)))
        else:
            unit = rand_seq(rng, rng.randint(4, 14))
            rep = unit * (rng.randint(60, 600) // len(unit) + 1)
            parts.append(mutate(rng, rep, rng.choice([0, 0.03, 0.08, 0.15]), rng.choice([0, 0.01, 0.03])))
    return ''.join(parts)


def short_query(rng):
    """A query of 18-90 letters, a third of them with a tandem repeat in it."""
    n = rng.randint(18, 90)
    if rng.random() < 1 / 3:
        unit = rand_seq(rng, rng.randint(2, 6))
        rep = (unit * (n // len(unit) + 1))[:rng.randint(8, n)]
        at = rng.randrange(0, n - len(rep) + 1)
        return rand_seq(rng, at) + rep + rand_seq(rng, n - at - len(rep))
    return rand_seq(rng, n)


def main():
    mode, seed, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    rng = random.Random(f'{mode}:{seed}')
    if mode == 'edge':
        size, edges = 2_300_000, [1 << 20, 2 << 20]
    elif mode == 'repeat':
        size, edges = 1_100_000, [1 << 20]
    elif mode == 'chunk':
        size, edges = 10_200_000, [4_999_900, 5_000_000, 9_999_800, 9_999_900]
    elif mode == 'short':
        size, edges = 1_100_000, [1 << 20]
    else:
        sys.exit('MODE: edge, repeat, chunk or short')
    g = list(rand_seq(rng, size))
    qs = []
    plan = []
    for i in range(rng.randint(6, 16)):
        q = tandem_query(rng) if mode == 'repeat' else short_query(rng) if mode == 'short' else query(rng)
        qs.append(q)
        for _ in range(rng.randint(1, 5)):
            a = rng.randrange(0, len(q) - (8 if mode == 'short' else 20))
            b = rng.choice([len(q), min(len(q), a + rng.randint(40, 1500))])
            if rng.random() < 0.3:
                a = 0
            copy = mutate(rng, q[a:b], rng.choice([0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25]),
                          rng.choice([0, 0, 0.003, 0.01, 0.03]))
            minus = rng.random() < 0.4
            if minus:
                copy = copy.translate(COMP)[::-1]
            e = rng.choice(edges)
            # the copy across the edge, or ending or starting near it
            at = e - rng.randint(-60, len(copy) + 60)
            at = max(0, min(size - len(copy), at))
            g[at:at + len(copy)] = copy
            plan.append(f'q{i}\t{a}\t{b}\t{at}\t{at + len(copy)}\t{"-" if minus else "+"}\t{e}')
    with open(f'{out}/g.fa', 'w') as f:
        f.write('>chr\n')
        s = ''.join(g)
        for k in range(0, len(s), 80):
            f.write(s[k:k + 80] + '\n')
    with open(f'{out}/q.fa', 'w') as f:
        for i, q in enumerate(qs):
            f.write(f'>q{i}\n{q}\n')
    with open(f'{out}/plan.tsv', 'w') as f:
        f.write('query\tq_from\tq_to\tg_from\tg_to\tstrand\tedge\n' + '\n'.join(plan) + '\n')


main()
