#!/usr/bin/env python3
"""Builds tests/data/align/{a,b}.fa.gz, the small genomes mmat's align tests check against FastGA's
counts, from the 3 Mb bench pairs (bench/s2/pairs, slices of ilPieNapi1.2 and ilPieNapi4.1).

a.fa.gz: zA, 150 kb of chromosome Z around a 100-N gap (its first 5 kb soft-masked, a few IUPAC
letters); tel, the first 120 kb of a chromosome (telomeric repeats, so 40-mers seen 10 times or
more); s2, 60 kb with a run of 30 lowercase n; dup, 20 kb of zA reverse-complemented (hits of a
with itself on both strands); tiny, 11 bases (too short for a k-mer). b.fa.gz: the same stretches
of ilPieNapi4.1 (zB, telB, s2B).

  python3 make_align_fixtures.py PAIRS_DIR OUT_DIR
"""
import gzip
import sys


def read(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line)
    return {k: ''.join(v) for k, v in seqs.items()}


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTNacgtnRYKMSWrykmsw', 'TGCANtgcanYRMKSWyrmksw'))


def write(path, recs):
    # gzip with a fixed mtime, so the files are the same each time
    with open(path, 'wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as f:
        for name, s in recs:
            f.write(f'>{name}\n'.encode())
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60].encode() + b'\n')


def main(pairs, out):
    ga, gb = read(f'{pairs}/gapA.fa'), read(f'{pairs}/gapB.fa')
    na, nb = read(f'{pairs}/napiA.fa'), read(f'{pairs}/napiB.fa')
    za = ga['FR997697.1:1-3000000'][750000:900000]
    za = za[:5000].lower() + za[5000:].upper()
    za = list(za)
    for i, c in [(20000, 'R'), (20013, 'Y'), (61000, 'K'), (99999, 'W'), (120500, 's')]:
        za[i] = c
    za = ''.join(za)
    s2 = ga['FR997695.1:1-1000000'][:60000]
    s2 = s2[:30000] + 'n' * 30 + s2[30030:]
    a = [('zA', za), ('tel', na[next(iter(na))][:120000]), ('s2', s2),
         ('dup', rc(za[40000:60000])), ('tiny', 'ACGTACGTACG')]
    b = [('zB', gb['SUPER_Z:1-3000000'][775000:925000]), ('telB', nb[next(iter(nb))][:120000]),
         ('s2B', gb['SUPER_2:1-1000000'][:60000])]
    write(f'{out}/a.fa.gz', a)
    write(f'{out}/b.fa.gz', b)


if __name__ == '__main__':
    main(*sys.argv[1:3])
