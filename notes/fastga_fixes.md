# FastGA 1.5.2, with its bugs fixed

Decided with the user on 2026-12-16. `mmat align` follows FastGA 1.5.2, and by default fixes every
FastGA bug and quirk in `notes/fastga_review.md` and `notes/fastga_code_review.md` that touches its
output, the design quirks included (FG-05, FG-06, FG-07, FG-14, FG-19). `--fastga 1.5.2` keeps an
exact copy of FastGA 1.5.2, bugs and all, which the tests check against FastGA itself; each fix is a
switch that the exact mode turns off, with a regression test named after its FG number and its
effect on the fixtures and the real pairs measured and explained. The `--fastga 1.2` and `1.5.1`
modes go once the fixed version is shown to be faster (than them and than FastGA 1.5.2).

## Phases

1. **FastGA 1.5.2 exactly.** 1.5.2 changed only `Gap_Improver` for mmat's purposes (each box's
   extension mismatches counted, no snake started past the box: FG-25 and FG-26 fixed), which
   changes the paths of `-pafx`, `-pafm`, `-pafs`, `-pafS` and `-psl`; seeds and plain PAF are
   1.5.1's. Its other changes are outside what mmat copies (`check_GIX_threads`, ANOtoBED,
   BEDtoANO's score column, ALNchain, PAFtoALN) or already mmat's (a sequence's length counts its
   trailing Ns). `tests/data/align/fastga15.txt.gz` is 1.5.2's; `fastga151_paths.txt.gz` keeps
   1.5.1's differing blocks while `--fastga 1.5.1` exists.
2. **The fixes**, as `Fixes` switches, all on unless `--fastga` names a release (`MMAT_UNFIX`
   turns some off again, to measure each one's effect). In order of size:

| FG | Fix |
|---|---|
| 09 | of two alignments with the same ends keep the one with fewer differences (first found on a tie) |
| 10 | an alignment boxed in by BOX_ELIM stops being compared |
| 11 | entwine interpolates each partial trace interval by its true length |
| 05 | the documented cut-offs: after duplicates go, keep alignments whose mean span (of A's and B's) is `-l` or more, with differences at most `1 - i` of it; the mean keeps an alignment and its mirror image alike (FG-14), and A x B as B x A. FastGA's search keeps its 50-base, +5% slack, on A's span |
| 19 | the scoring's base frequencies from both genomes |
| 04 | letters other than a, c, g, t (and n) split contigs as N does |
| 02 | the self seed count halved once, not per thread |
| 06 | the offsets that keep diagonals non-negative rounded up to multiples of 64, so bands start at fixed diagonals whatever the longest contigs |
| 22, 24 | nothing is read past a contig's closing 4 (no stale bytes), and each step's tube is clipped to both contigs |
| 07, 08, 14 | a genome against itself: each pair of positions seeded once (the lower packed position first), so a contig's tubes lie on one side of its main diagonal and stay there; each alignment written with its mirror image (A and B swapped, the CIGAR's I and D swapped, reversed on the reverse strand) |
| 15 | trace values kept whole, not wrapped at 255 |
| 16 | 64-bit positions everywhere, and 64-bit waves for a contig pair whose anti-diagonals would pass 2^31 (two contigs of about 1.07 Gb); the 32-bit waves (with AVX2) for all others. In every mode, as there is no FastGA output to copy there. mmat still refuses a contig of 4 Gb or more (the 48-bit index positions and the 33-bit anti-diagonals of the seed chains), with an error |

   Fixes that need no work in mmat: FG-23 (mmat already ends a wave with no diagonals left),
   FG-26 (1.5.2's), FG-27, FG-28, FG-30 and FG-31 (mmat's masks already as FastGA means them), and
   those outside what mmat does (FG-01, FG-03, FG-12, FG-13, FG-17, FG-18, FG-20, FG-21, FG-29,
   FG-32). With FG-07, FG-08 and FG-24 fixed, no pair depends on the pairs before it, so the fixed
   mode needs neither `hits::settle` nor the buffer replay.
3. **Speed and the old modes.** Fixed against `--fastga 1.2`, `--fastga 1.5.2` and FastGA 1.5.2 on
   the real pairs (pieris, napi, napiself, bats), in one job per pair. Then the old modes go if the
   fixed version is faster, and the docs, `compat` and the CHANGELOG (0.3.0) follow.

## Checks

Exact mode: the fixtures (`bench/fastga15_paf.sh`) and the real pairs (`bench/masks_real.sh`)
line for line against FastGA 1.5.2. Each fix: a regression test, and the lines it changes on the
fixtures and the real pairs counted (fixed with and without it, `MMAT_UNFIX`), each kind
explained.
