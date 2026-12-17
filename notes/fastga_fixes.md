# FastGA 1.5.2, with its bugs fixed

Decided with the user on 2026-12-16. `mmat align` follows FastGA 1.5.2, and by default fixes every
FastGA bug and quirk in `notes/fastga_review.md` and `notes/fastga_code_review.md` that touches its
output, the design quirks included (FG-05, FG-06, FG-07, FG-14, FG-19). `--fastga 1.5.2` keeps an
exact copy of FastGA 1.5.2, bugs and all, which the tests check against FastGA itself; each fix is a
switch that the exact mode turns off, with a regression test named after its FG number and its
effect on the fixtures and the real pairs measured and explained. The `--fastga 1.2` and `1.5.1`
modes go once the fixed version is shown to be faster (than them and than FastGA 1.5.2): it was,
and they went on 2026-12-16 (phase 3).

## Phases

1. **FastGA 1.5.2 exactly.** 1.5.2 changed only `Gap_Improver` for mmat's purposes (each box's
   extension mismatches counted, no snake started past the box: FG-25 and FG-26 fixed), which
   changes the paths of `-pafx`, `-pafm`, `-pafs`, `-pafS` and `-psl`; seeds and plain PAF are
   1.5.1's. Its other changes are outside what mmat copies (`check_GIX_threads`, ANOtoBED,
   BEDtoANO's score column, ALNchain, PAFtoALN) or already mmat's (a sequence's length counts its
   trailing Ns). `tests/data/align/fastga15.txt.gz` is 1.5.2's (`fastga151_paths.txt.gz` kept
   1.5.1's differing blocks until `--fastga 1.5.1` went).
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
| 24 | each step's tube is clipped to both contigs, so nothing is read past a contig's closing 4 (no stale bytes). FG-22's read went with FastGA 1.5's start, which mmat took on 2026-12-16 |
| 07, 08, 14 | a genome against itself: each pair of positions seeded once (the lower packed position first), so a contig's tubes lie on one side of its main diagonal and stay there; each alignment written with its mirror image (A and B swapped, the CIGAR's I and D swapped, reversed on the reverse strand) |
| 15 | trace values kept whole, not wrapped at 255 |
| 16 | 64-bit positions everywhere, and 64-bit waves for a contig pair whose anti-diagonals would pass 2^31 (two contigs of about 1.07 Gb); the 32-bit waves (with AVX2) for all others. In every mode, as there is no FastGA output to copy there. mmat still refuses a contig of 4 Gb or more (the 48-bit index positions and the 33-bit anti-diagonals of the seed chains), with an error |

   Fixes that need no work in mmat: FG-23 (mmat already ends a wave with no diagonals left),
   FG-26 (1.5.2's), FG-27, FG-28, FG-30 and FG-31 (mmat's masks already as FastGA means them), and
   those outside what mmat does (FG-01, FG-03, FG-12, FG-13, FG-17, FG-18, FG-20, FG-21, FG-29,
   FG-32). With FG-07, FG-08 and FG-24 fixed, no pair depends on the pairs before it, so the fixed
   mode needs neither `hits::settle` nor the buffer replay.
3. **Speed and the old modes.** `bench/fixed_speed.sh` (jobs 721333, 721335, 721338, frozen binary
   `mmat-fixE`, one EPYC 7713 node per pair, 8 threads, `-F pafx`): FastGA 1.5.2 once, then the
   default and the exact copies of 1.5.2, 1.5.1 and 1.2, then the same in reverse order. Wall and
   user seconds (mean of the two runs) and peak memory:

| Pair | FastGA 1.5.2 | default | `--fastga 1.5.2` | `1.5.1` | `1.2` |
|---|---|---|---|---|---|
| _P. rapae_ x _P. napi_ (wall s) | 88.5 | 24.2 | 24.8 | 24.4 | 24.4 |
| (user s) | 317 | 172 | 174 | 173 | 172 |
| _P. napi_ x itself (wall s) | 100.6 | 37.0 | 40.9 | 40.4 | 50.6 |
| (user s) | 525 | 205 | 287 | 284 | 357 |
| two bats (wall s) | 403.6 | 145.2 | 142.5 | 133.0 | 142.9 |
| (user s) | 1,620 | 962 | 1,009 | 941 | 1,016 |
| peak GB (rapae, napi self, bats) | 0.71, 1.17, 3.43 | 0.83-0.89, 0.85-0.87, 3.32-3.35 | | | |

   The default is never slower beyond the runs' noise, but on the bats it is not faster than the
   1.5 copies either: two runs of one build differ by up to 11% within a job, and over eight runs
   each (jobs 713377, 721335 and 799220 twice, on three nodes) the mean user seconds were 1,158
   for the default, 1,155 and 1,141 for the exact copies of 1.5.2 and 1.5.1, and 1,233 for 1.2.
   On the butterflies all four are level. With a genome against itself the default is faster
   than every exact mode: half the seeds (FG-07)
   outweigh writing mirror images, once a mirror's path is found on its own piece of A and not
   its whole contig (commit 6cef6fe: napi with itself with `-F pafx` took 413 to 448 s before it,
   33 to 41 s after, in one job). So `--fastga 1.2` and `--fastga 1.5.1` went, with 1.2's index
   (its dropped 40-mers and their counts), its self merge and its rounded `dv:f:`; mmat 0.2.1 has
   1.2. The default is 2.7 to 3.7 times faster than FastGA 1.5.2 in wall time.

   Its waves run in 32 bits with AVX2 where a contig pair allows (src/align/wave/core.rs), and
   that is much of the speed: forced to 64 bits (`MMAT_WIDE=1`), the same PAF took 1.9 times
   the user CPU on the butterflies (310 s against 166, two runs each) and 1.5 times on napi with
   itself (308 against 200), on one EPYC 7713 (job 805289).

   On the bat's two haplotypes (mVesMur1 hap1 against hap2, `-F pafx`, 8 threads, job 812130,
   two runs each) the default took 239 and 203 s wall, 1,013 and 1,055 user s, 4.1 to 4.2 GB,
   against FastGA 1.5.2's 521 s, 1,694 s and 4.5 GB (854,765 lines against 861,957). Its chain
   phase kept only 56 to 59% of the threads busy: the memory budget (a quarter of the bases, 0.95
   GB for these 3.81 Gb) runs the biggest buckets alone. With `--memory 2G` the phase used 99% of them and the
   run took 165 and 160 s (peak 5.5 GB); with `--memory 4G` 187 and 164 s (8.0 GB); the PAF is the
   same in all. Scalar waves took 331 and 314 s. Decision (2026-12-16): the default budget stays,
   since it already takes under half of FastGA's time with less memory; README and `--help` say
   when more helps.

## Checks

Exact mode: the fixtures (`bench/fastga15_paf.sh`) and the real pairs (`bench/masks_real.sh`)
line for line against FastGA 1.5.2, and call by call (`bench/fastga_calls.sh run`): on rapae x
napi, napi with itself and the bats every hit, local alignment and removal of duplicates is FastGA
1.5.2's (3,703, 9,637 and 123,157 contig pairs, jobs 800740 and 814680), once mmat's waves start
from 1.5's initial best point (before, 43, 77 and 111 calls differed: empty local alignments one
diagonal over, and steps after them one anti-diagonal over; no PAF line changed). Each fix: a regression test, and the lines it changes on the
fixtures and the real pairs counted (fixed with and without it, `MMAT_UNFIX`), each kind
explained.

## What each fix changes (2026-12-16)

Measured with `bench/fixes_effect.sh` (`DIFFS=1`) on the final build, at 8 threads with `-v`, and
sorted into kinds with `bench/fixes_diffs.py`: lines only without the fix ("lost" by it) and only
with it ("gained"), each with a line of the other side at the same ends, overlapping it on the same
diagonal (ends moved), inside another alignment, the mirror of one, below the documented cut-offs,
or in a region the other side has nothing in. Pairs: rapae against napi (288,103 lines by default),
napi against itself (1,380,315) and the two bats (1,169,508).

FG-05 (the documented cut-offs) only removes lines: 13,608, 111,145 and 18,677, of which all but 5,
20 and 152 fail the cut-offs themselves; the others lie inside an alignment that is kept. The mean
span cuts at the edge where A's span alone would not: 100 columns spanning 100 bases of A and 99 of
B go at the default `-l 100` (mmom, 2026-12-17, for short organelle repeats). FG-06
(bands from fixed offsets) reshuffles rather than improves: on each side about as many lines are
lost as gained (15,227 and 15,204 on the butterflies, 28,883 and 29,120 on the bats), half with the
same ends and other differences, as many of those with fewer differences as with more (3,521 and
3,557), since a band boundary that moves changes which seed starts each wave; a quarter of the lines
are in regions the other banding finds nothing in, chains that reach 85 bases with one banding and
not the other. FG-09 (the alignment with fewer differences kept) swaps 9,246, 3,591 and 53,527 lines
for lines with the same ends and fewer differences (all but one on the butterflies), and adds 240,
96 and 207 alignments that FastGA's removal dropped through the one it kept. FG-10 adds 4 lines on
the bats (none elsewhere), alignments FastGA compared with one it had already boxed in; FG-11 drops
37 on the bats, 35 of them inside another alignment, fused or boxed in once the partial intervals
are measured by their true length.

FG-14 (a genome against itself searched once per pair of positions, with mirror images; FG-07 and
FG-08 with it) changes napi against itself most: 49,970 lines lost and 161,352 gained. 32,909 on
each side have the same ends and 13,354 moved ends (the wave runs from another seed); of the gained,
59,014 are the mirror images of lines both have, and 55,406 lie where FastGA finds nothing in either
orientation. Those are short and weak (median 251 bases and 0.171 differences per base, against 313
and 0.089 for all lines; 35,116 under 300 bases): with each pair of positions seeded once, a contig
pair's seeds are those of both directions of the adaptive seeding, which can differ in length, so a
weak chain reaches the 85 bases of `-c` where neither direction's seeds alone do, as FastGA's `-S`
does for two genomes. FastGA's own output against itself has 3,428 regions the default lacks.
FastGA, finding (x, y) and (y, x) apart, can also write a long alignment one way and a tight core of
it the other way; the default writes the long one and its mirror, so a filter on whole-alignment
identity loses that repeat (mmom, 2026-12-17: 2 of about 400 organelle repeats in 20 genomes). The
Phleum pratense mitochondrion (OZ273860.1, lpPhlPrat1.hap1.2) against itself, `-F pafx`: FastGA
1.5.2 has 225771-226387 against 363235-363899 (664 columns, 92.8%) and 363235-363833 against
225790-226387 (598 columns, 99.83%); the default has the first and its mirror.

FG-02 changes only the self seed count `-v` reports (211,916,132 to 211,916,133 on napi). FG-04 and
FG-19 change nothing on these pairs (no other letters; both genomes' base composition in the same
scoring bin), and change lines on the test genomes (FG-04: 14 lost, 18 gained with `a.fa.gz`
against itself; FG-19: 6 moved ends with `b.fa.gz` against `a.fa.gz`). FG-15, FG-16 and FG-24 change
nothing on any of them; their tests build the cases (`src/align/dedup.rs`, `src/align/wave.rs`,
`tests/fixes.rs`). FastGA 1.5.2 itself against the default: 35,868 and 22,342 lines on the
butterflies, 154,004 and 168,746 on napi, 96,475 and 77,895 on the bats: near the sums of the
above, not equal to them, as the fixes interact (on the butterflies 38,082 lines lost one fix at a
time, 35,868 all together).
