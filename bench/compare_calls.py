#!/usr/bin/env python3
"""Compares the call logs of FastGA's hit loop and duplicate removal (bench/fastga_calls.sh's
instrumented build, FASTGA_CALLS=FILE) and mmat's (`mmat align --calls FILE`): a line per hit (H)
and per local alignment (C), then per alignment left once duplicates are removed (L) and the
removal's counts (D), tab-separated, starting with the A contig, the B contig and the strand.
FastGA's lists before removal (P lines, where a fusion or FG-10 happened) are counted and left
out.

  python3 compare_calls.py FASTGA.calls MMAT.calls [MAX_SHOWN]

Lines are grouped by (A contig, B contig, strand), in which order is fixed (threads only change
how pairs interleave), and compared in order. FastGA's last column, its FG-22/FG-23 flags, is
counted and left out of the comparison. Prints the totals of each log, the pairs that differ with
the first differing line of each (up to MAX_SHOWN, default 10), and exits 1 if any differ."""
import sys
from collections import defaultdict


def read(path, flags):
    pairs = defaultdict(list)
    n = defaultdict(int)
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'P':
            n['P'] += 1
            continue
        if f[0] == 'D':
            for i, k in enumerate(('same', 'fg09', 'fused', 'boxed', 'fg10')):
                n[k] += int(f[6 + i])
        if flags and f[0] == 'C':
            ev = int(f.pop())
            if ev:
                n[f'flag{ev}'] += 1
        n[f[0]] += 1
        if f[0] == 'C' and f[16] == '1':
            n['kept'] += 1
        if f[0] == 'C' and f[7] == 'S':
            n['straddle'] += 1
        pairs[(int(f[1]), int(f[2]), int(f[3]))].append('\t'.join(f))
    return pairs, n


def main(fg, mm, shown=10):
    shown = int(shown)
    a, na = read(fg, True)
    b, nb = read(mm, False)
    for name, n in (('FastGA', na), ('mmat', nb)):
        print(f'{name}: {n["H"]} hits, {n["C"]} steps ({n["straddle"]} on the main diagonal), '
              f'{n["kept"]} alignments kept' + ''.join(f', {v} {k}' for k, v in sorted(n.items()) if k.startswith('flag')))
        print(f'  {n["L"]} left once duplicates are removed ({n["same"]} with the same start or end, '
              f'{n["fg09"]} of them FG-09; {n["fused"]} fused; {n["boxed"]} boxed in; {n["fg10"]} FG-10)'
              + (f'; {n["P"]} lines before removal' if n['P'] else ''))
    keys = sorted(set(a) | set(b))
    bad = [k for k in keys if a.get(k) != b.get(k)]
    print(f'{len(keys) - len(bad)} of {len(keys)} pairs the same (A contig, B contig, strand)')
    for k in bad[:shown]:
        x, y = a.get(k, []), b.get(k, [])
        i = next((i for i in range(max(len(x), len(y))) if i >= len(x) or i >= len(y) or x[i] != y[i]), None)
        print(f'pair {k}: {len(x)} lines in FastGA, {len(y)} in mmat; line {i + 1}:')
        print(f'  FastGA {x[i] if i < len(x) else "(none)"}')
        print(f'  mmat   {y[i] if i < len(y) else "(none)"}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main(*sys.argv[1:])
