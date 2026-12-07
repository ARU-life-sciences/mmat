#!/usr/bin/env python3
"""Writes tests/data/align/fastga.txt, FastGA 1.2's -v counts on the align test fixtures, from the
reports bench/fastga_pairs.sh kept (NAME.log): for each NAME, its Kept, Dropped, Total seeds and
Total hits lines, the last cut after the alignment count (mmat removes no duplicates yet).
mmat's `align --counts` must print exactly these lines.

The fixture runs (from bench/, with F=tests/data/align of the repo):
  for T in 1 2 4; do bq -q yesterday -n $T -m 2G -t 30 -J fx_T$T -- fastga_pairs.sh s2/fixtures/T$T.tsv \\
     module pairT$T=$F/a.fa.gz,$F/b.fa.gz swapT$T=$F/b.fa.gz,$F/a.fa.gz selfaT$T=$F/a.fa.gz selfbT$T=$F/b.fa.gz; done
  FGOPTS='-f4 -c60 -s400' bq -q yesterday -n 1 -m 2G -t 30 -J fx_opts -- fastga_pairs.sh s2/fixtures/opts.tsv \\
     module pairopts=$F/a.fa.gz,$F/b.fa.gz selfopts=$F/a.fa.gz

  python3 fastga_expected.py LOG_DIR OUT NAME...
"""
import re
import sys


def lines(path):
    t = open(path, errors='replace').read().replace('\r', '\n')
    out = [l for l in t.split('\n') if re.match(r'  (Kept|Dropped):|  Total seeds =', l)]
    hits = re.search(r"^(  Total hits over \d+bp = \d+, \d+ aln's),", t, re.M)
    if not out or not hits:
        sys.exit(f'{path}: no counts')
    return out + [hits.group(1)]


def main(logs, out, *names):
    with open(out, 'w') as f:
        f.write('# FastGA 1.2 (module fastga/1.2-c1) -v counts on a.fa.gz and b.fa.gz, by\n'
                "# bench/fastga_expected.py; the hits line is cut after the alignment count.\n")
        for n in names:
            f.write(f'>{n}\n' + '\n'.join(lines(f'{logs}/{n}.log')) + '\n')


if __name__ == '__main__':
    main(*sys.argv[1:])
