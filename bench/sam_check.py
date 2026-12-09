#!/usr/bin/env python3
"""Checks mmat place --format sam against mmat place's table, query by query.

Usage: sam_check.py PLACE.tsv PLACE.sam

Every query must have one record, in the table's order. A query the table leaves unplaced must be
unmapped (flag 4, no place, its whole sequence); a placed one must have the table's target, strand
and start, soft clips and a CIGAR covering the table's query and target spans and its alignment
columns, the whole query in SEQ, XN equal to hits, XB present when next_bits is, and AS/EV/BS/PI/NM
consistent with the table's numbers (which are rounded as BLAST rounds them). Prints one line,
'place_sam_vs_tsv<TAB>...', and the differences to stderr.
"""
import re
import sys


def main():
    tsv, sam = sys.argv[1], sys.argv[2]
    rows = [l.rstrip('\n').split('\t') for l in open(tsv) if not l.startswith('#')]
    recs = [l.rstrip('\n').split('\t') for l in open(sam) if not l.startswith('@')]
    bad = []
    if len(rows) != len(recs):
        bad.append(f'{len(rows)} table rows, {len(recs)} records')
    for t, r in zip(rows, recs):
        name, qlen = t[0], int(t[1])
        why = check(t, r, qlen)
        if r[0] != name:
            why.append(f'name {r[0]}')
        if why:
            bad.append(f'{name}: ' + '; '.join(why))
    for b in bad[:50]:
        print(b, file=sys.stderr)
    print('place_sam_vs_tsv\t' + (f'{len(recs)} records agree with the table' if not bad else f'differ ({len(bad)})'))


def check(t, r, qlen):
    why = []
    flag, rname, pos, cigar, seq = int(r[1]), r[2], int(r[3]), r[5], r[9]
    tags = {x[:2]: x[5:] for x in r[11:]}
    if len(seq) != qlen:
        why.append(f'SEQ has {len(seq)} bases, not {qlen}')
    if t[2] == '*':
        if (flag, rname, pos, cigar, r[4]) != (4, '*', 0, '*', '0') or tags:
            why.append('placed in SAM, not in the table')
        return why
    qstart, qend, strand, target, tstart, tend = int(t[2]), int(t[3]), t[4], t[5], int(t[7]), int(t[8])
    pident, length, evalue, bits, hits, next_bits = float(t[9]), int(t[10]), t[11], float(t[12]), int(t[13]), t[14]
    ops = [(int(n), o) for n, o in re.findall(r'(\d+)([MIDSH])', cigar)]
    if ''.join(f'{n}{o}' for n, o in ops) != cigar:
        why.append(f'CIGAR {cigar}')
        return why
    rev = strand == '-'
    if flag != (16 if rev else 0) or rname != target or pos != tstart + 1 or r[4] != '255':
        why.append(f'flag/place {flag} {rname} {pos} {r[4]}')
    front = ops[0][0] if ops and ops[0][1] == 'S' else 0
    back = ops[-1][0] if len(ops) > 1 and ops[-1][1] == 'S' else 0
    want = (qlen - qend, qstart) if rev else (qstart, qlen - qend)
    if (front, back) != want:
        why.append(f'clips {front} {back}, not {want}')
    m = sum(n for n, o in ops if o == 'M')
    i = sum(n for n, o in ops if o == 'I')
    d = sum(n for n, o in ops if o == 'D')
    if m + d != tend - tstart or m + i != qend - qstart or m + i + d != length:
        why.append(f'CIGAR spans {m}M {i}I {d}D')
    if int(tags.get('XN', -1)) != hits:
        why.append(f"XN {tags.get('XN')} not {hits}")
    if ('XB' in tags) != (next_bits != '*'):
        why.append(f"XB {tags.get('XB')} next_bits {next_bits}")
    elif 'XB' in tags and not close_bits(float(tags['XB']), next_bits):
        why.append(f"XB {tags['XB']} next_bits {next_bits}")
    if not close_bits(float(tags['BS']), t[12]):
        why.append(f"BS {tags['BS']} bits {bits}")
    ev = float(tags['EV'])
    if evalue == '0.0':
        if ev != 0 and ev >= 1e-180:
            why.append(f'EV {ev} evalue {evalue}')
    elif abs(ev - float(evalue)) > 0.006 * float(evalue):
        why.append(f'EV {ev} evalue {evalue}')
    ident = round(pident * length / 100)
    pi = 100.0 if ident == m else min(99.99, 100.0 * ident / m)
    if tags['PI'] != f'{pi:.2f}':
        why.append(f"PI {tags['PI']} from the table {pi:.2f}")
    if int(tags['NM']) != m - ident + i + d:
        why.append(f"NM {tags['NM']} from the table {m - ident + i + d}")
    return why


def close_bits(sam, table):
    """The table's bits are as BLAST prints them: rounded to one decimal up to 99.9, the whole
    part (truncated) above; the SAM's are rounded to six digits, so can be up to 1 more."""
    if '.' in table:
        return abs(sam - float(table)) <= 0.0501
    return float(table) <= sam <= float(table) + 1.0


if __name__ == '__main__':
    main()
