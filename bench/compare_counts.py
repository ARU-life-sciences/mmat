"""Compare FastGA's -v counts with mmat align --counts: the stage 2 gate.

Usage: python3 -I compare_counts.py FASTGA_REPORT MMAT_REPORT
Reads the "Kept", "Dropped", "Total seeds" and "Total hits" lines (with the aln's, non-redundant
aln's and their average length) from both
(FastGA's report may have carriage returns and stray bytes), prints each
number side by side, and exits 1 if any differs.
"""
import re
import sys


def numbers(path):
    t = open(path, errors='replace').read().replace('\r', '\n')
    out = []
    for kind, m in [('kept', r'Kept:\s+(\d+) kmers,\s+(\d+)\(\s*([\d.]+)%\) positions'),
                    ('dropped', r'Dropped:\s+(\d+) kmers,\s+(\d+)\(\s*([\d.]+)%\) positions')]:
        for i, g in enumerate(re.findall(m, t)):
            genome = 'AB'[i] if i < 2 else str(i)
            out += [(f'{genome} {kind} kmers', g[0]), (f'{genome} {kind} positions', g[1]),
                    (f'{genome} {kind} %', g[2])]
    s = re.search(r'Total seeds = (\d+), ave. len = ([\d.]+), seeds per (?:genome|G1) position = ([\d.]+)', t)
    if s:
        out += [('seeds', s.group(1)), ('ave. len', s.group(2)), ('seeds per position', s.group(3))]
    h = re.search(r"Total hits over (\d+)bp = (\d+)(?:, (\d+) aln's)?"
                  r"(?:, (\d+) non-redundant aln's of ave len (\d+))?", t)
    if h:
        out += [(f'hits over {h.group(1)}bp', h.group(2))]
        if h.group(3):
            out += [("aln's", h.group(3))]
        if h.group(4):
            out += [("non-redundant aln's", h.group(4)), ('their ave len', h.group(5))]
    return dict(out)


f, m = numbers(sys.argv[1]), numbers(sys.argv[2])
keys = list(dict.fromkeys(list(f) + list(m)))
bad = 0
for k in keys:
    a, b = f.get(k, '-'), m.get(k, '-')
    bad += a != b
    print(f'{k}\t{a}\t{b}\t{"same" if a == b else "DIFFERS"}')
print(f'{len(keys) - bad} of {len(keys)} the same')
sys.exit(1 if bad else 0)
