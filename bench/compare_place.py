#!/usr/bin/env python3
"""Compare mmat place output with blastn's best hit per query (-outfmt 6).

Usage: compare_place.py PLACE.tsv BLAST.tsv [--evalue 1e-10] [--min-len 100]

blastn's best hit is its first line for a query (it sorts by e-value). The
stage-4 gate, against blastn -task dc-megablast on the 2,000-piece set:
  found      the best hit has >= --min-len columns and e-value <= --evalue:
             mmat for at least 99% of the pieces blastn finds
  same_best  of pieces both find, the best on the same sequence and strand,
             overlapping blastn's: at least 99%
  evalue_2x  of those, the best's e-value within a factor 2 of blastn's
  identical  of those, the best hit with the same coordinates, e-value and
             bits as blastn's (place's best is search's first hit when its
             preliminary alignment was a candidate)
"""
import argparse
import sys


def blast_best(path):
    best = {}
    with open(path) as f:
        for l in f:
            c = l.rstrip('\n').split('\t')
            if c[0] not in best:
                s, e = int(c[8]), int(c[9])
                best[c[0]] = dict(target=c[1], plus=s <= e, start=min(s, e) - 1, end=max(s, e), length=int(c[3]),
                                  evalue=float(c[10]), ev=c[10], bits=c[11], q=(int(c[6]) - 1, int(c[7])))
    return best


def place_rows(path):
    rows = {}
    with open(path) as f:
        for l in f:
            if l.startswith('#'):
                continue
            c = l.rstrip('\n').split('\t')
            if c[2] == '*':
                rows[c[0]] = None
                continue
            rows[c[0]] = dict(target=c[5], plus=c[4] == '+', start=int(c[7]), end=int(c[8]), length=int(c[10]),
                              evalue=float(c[11]), ev=c[11], bits=c[12], q=(int(c[2]), int(c[3])), hits=int(c[13]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('place')
    ap.add_argument('blast')
    ap.add_argument('--evalue', type=float, default=1e-10)
    ap.add_argument('--min-len', type=int, default=100)
    ap.add_argument('--show', type=int, default=10)
    a = ap.parse_args()
    b, m = blast_best(a.blast), place_rows(a.place)
    found = lambda r: r is not None and r['length'] >= a.min_len and r['evalue'] <= a.evalue
    n = dict(queries=len(m), found_place=0, found_blast=0, found_both=0, same_best=0, evalue_2x=0, identical=0)
    shown = []
    for q, r in m.items():
        br = b.get(q)
        fm, fb = found(r), found(br)
        n['found_place'] += fm
        n['found_blast'] += fb
        if not (fm and fb):
            if fm != fb and len(shown) < a.show:
                shown.append((q, r, br))
            continue
        n['found_both'] += 1
        same = r['target'] == br['target'] and r['plus'] == br['plus'] and r['start'] < br['end'] and br['start'] < r['end']
        n['same_best'] += same
        if same:
            em, eb = r['evalue'], br['evalue']
            n['evalue_2x'] += (em == 0 and eb == 0) or (em > 0 and eb > 0 and max(em, eb) / min(em, eb) <= 2)
            n['identical'] += (r['start'], r['end'], r['q'], r['ev'], r['bits']) == (br['start'], br['end'], br['q'], br['ev'], br['bits'])
        elif len(shown) < a.show:
            shown.append((q, r, br))
    missing = set(b) - set(m)
    if missing:
        sys.exit(f'{len(missing)} queries blastn found are not in {a.place}')
    for k, v in n.items():
        print(f'{k}\t{v}')
    print(f"found_pct_of_blast\t{100 * n['found_place'] / max(n['found_blast'], 1):.2f}")
    print(f"same_best_pct\t{100 * n['same_best'] / max(n['found_both'], 1):.2f}")
    print(f"evalue_2x_pct\t{100 * n['evalue_2x'] / max(n['same_best'], 1):.2f}")
    print(f"identical_pct\t{100 * n['identical'] / max(n['same_best'], 1):.2f}")
    gate = n['found_place'] >= 0.99 * n['found_blast'] and n['same_best'] >= 0.99 * n['found_both']
    print(f'gate\t{"pass" if gate else "FAIL"}')
    for q, r, br in shown:
        print(f'# {q}\n#  place {r}\n#  blast {br}', file=sys.stderr)


if __name__ == '__main__':
    main()
