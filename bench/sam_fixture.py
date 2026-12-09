#!/usr/bin/env python3
"""Makes tests/data/sam (g.fa, gzipped there, and q.fa): five sequences with names that BLAST
parses differently with -parse_seqids (NC_000001.1) or not, one never hit; ten queries: mutated
copies of pieces, reverse-complemented, joined across sequences, with lower case, N runs and IUPAC
letters, descriptions, weak hits, and one with no hit. blastn.sam there is
  makeblastdb -in g.fa -dbtype nucl -parse_seqids -out db
  blastn -task dc-megablast -db db -query q.fa -parse_deflines -outfmt '17 SQ SR' > blastn.sam
with BLAST+ 2.16.0. Usage: sam_fixture.py OUTDIR
"""
import random
import sys

rng = random.Random(7)
def rs(n): return ''.join(rng.choices('ACGT', k=n))
def mut(s, p=0.08):
    o = []
    for c in s:
        r = rng.random()
        if r < 0.01: continue
        if r < 0.02: o.append(rs(rng.choice([1, 2, 4])))
        o.append(rng.choice('ACGT') if rng.random() < p else c)
    return ''.join(o)
comp = str.maketrans('ACGTRYKMBVDHSWNacgtrykmbvdhswn', 'TGCAYRMKVBHDSWNtgcayrmkvbhdswn')
names = ['zeta', 'chr_B', 'NC_000001.1', 'unhit', 'alpha']
g = {n: rs(L) for n, L in zip(names, [20000, 30000, 8000, 12000, 15000])}
out = sys.argv[1]
with open(out + '/g.fa', 'w') as f:
    for n in names: f.write('>%s some words\n%s\n' % (n, g[n]))
qs = []
src = g['chr_B'][1000:2200]; qs.append(('q1 a description', mut(src)))
src = g['zeta'][5000:6000][::-1].translate(comp); s = mut(src); s = s[:100].lower() + s[100:400] + 'NNNNNNNNNN' + s[410:600] + 'R' + s[601:700] + 'Y' + s[701:]
qs.append(('q2', s))
qs.append(('q3_nohit', rs(800)))
src = g['alpha'][100:900] + g['NC_000001.1'][2000:2700][::-1].translate(comp); s = mut(src); s = s[:300] + s[300:320].lower() + 'K' + s[321:500] + 'MSWBDHV' + s[507:]
qs.append(('q4', s))
src = g['chr_B'][20000:20500]; qs.append(('q5', mut(src, 0.0) + rs(30)))
src = g['zeta'][100:1100]; qs.append(('q6', 'nnnnn' + mut(src, 0.03) + 'acgtnnnn'))
src = g['chr_B'][8000:8160]; qs.append(('q7 weak', mut(src, 0.2)))
src = g['alpha'][5000:5300][::-1].translate(comp); qs.append(('q8', rs(40) + mut(src, 0.22) + rs(60)))
src = g['NC_000001.1'][4000:4120]; qs.append(('q9', mut(src, 0.12)))
src = g['zeta'][12000:12400]; qs.append(('q10', rs(25) + mut(src, 0.18) + rs(25)))
with open(out + '/q.fa', 'w') as f:
    for n, s in qs: f.write('>%s\n%s\n' % (n, s))
