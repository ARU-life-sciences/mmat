# FastGA bug reproductions

Reproductions with tiny inputs for the FastGA bugs listed in `notes/fastga_review.md` (FG-01 to
FG-04, and FG-21), written so that each could go into an issue on https://github.com/thegenemyers/FASTGA.

**FastGA version tested:** module `fastga/1.2-c1` on the farm (the sanger-tol container of FastGA
v1.2), run on farm22-agentic1 on 2026-12-06. Source lines are v1.2's.

**How to run.** `bash notes/fastga_repros.sh WORKDIR [FG-01 FG-02 FG-03 FG-04 FG-21]` writes every
input into WORKDIR from fixed seeds (Python 3, standard library only), then runs each case in its
own directory `WORKDIR/NAME` on a fresh copy of its inputs, as

```bash
cd "$d" && FastGA -v OPTIONS -P"$WORKDIR" INPUT.fa [INPUT2.fa] > out.paf 2> v.log
```

and prints the lines that show the bug. The module is a container, so WORKDIR must be under
`/lustre`, `/nfs`, `/software` or `/data`, and its absolute path must be at most 74 characters
long, or FastGA overruns a buffer and aborts (FG-21); the script refuses a longer one. The full `-v` report stays in `WORKDIR/NAME/v.log` and
the PAF in `out.paf`. All the cases together take about 20 s. The inputs come to 1.5 Mb in all:
FG-03's three genomes are 0.49 Mb each and the rest are under 5 kb. The inputs are the same on
every run, and two runs from scratch printed the same lines.

**How the outputs were captured.** Each "Observed" block is verbatim from
`bash notes/fastga_repros.sh bench/s3/repros` (the `-v` lines are indented by the script), and a
second run from scratch in `bench/s3/repros/v2` printed the same lines (`bench/s3/repros/all.out`).
mmat's `align --counts` (`bench/bin/mmat-sized-1206`), which copies FG-01 to FG-03, prints the
same counts on the FG-02 and FG-03 genomes.

**Upstream check:** not done.

## Summary

| FG | bug | reproduced | input | FastGA prints | correct |
|----|-----|------------|-------|---------------|---------|
| FG-01 | GIXmake's Kept = all positions less twice the dropped ones | yes | 5 kb | Kept 3,811 (97.5%), Dropped 96 (2.5%) | 3,907 (97.6%), 96 (2.4%) |
| FG-02 | Self seed count depends on -T | yes | 2 x 1.9 kb | 14 / 13 / 13 and 19 / 19 / 18 seeds at -T1/2/4 | the same at every -T |
| FG-03 | A position is paired with itself (self comparison) | yes (hit count; PAF unchanged) | 3 x 0.49 Mb | 80 hits | 78 hits |
| FG-04 | Letters other than ACGTN read as a | yes | 2 x 2 kb | Y for every A: `df:i:0`, `cg:Z:2000=` | at least 477 differences |
| FG-21 | Heap overrun with a -P path over 74 characters | yes | 5 kb | -P of 90 characters: abort, exit 134 | 2 PAF lines, as with -P of 71 |
| FG-22 | The forward wave reads one byte past A | yes, in align.c (`bench/fastga_wave.sh repro`) | 33 + 18 bases | A[34] read (sanitizer) | A[33], the 4, never passed |
| FG-23 | A wave with no diagonals goes on from outside the matrix | yes, in align.c (as FG-22) | 24 + 81, 25 + 59, 3 + 2,978 bases | reads 7 bytes before A; reads before B and never ends; reads far from A and crashes (sanitizer) or never ends | the wave stops: (0, 0, 41, 41), (0, 0, 42, 42), (0, 0, 106, 106) |
| FG-24 | A tube starting past B's end reads what B's buffer holds after it | yes, in align.c (as FG-22); in FastGA's own runs 3 of 5,521,123 tubes start past an end | 400 + 200 bases | with B's buffer matching A for 40 bytes past its end: B 201..242 of a 200-base B | the alignment of A and B, (0, 200, 0, 200), whatever follows B |

---

## FG-01: GIXmake reports kept positions as all positions less twice the dropped ones

**Suggested title:** GIXmake -v: "Kept" positions subtract the dropped positions twice

GIXmake.c:1110 sets `npost = (x-range->off)/swide - nbase`, which is already the number of
positions kept (all positions less the `nbase` dropped). The report at GIXmake.c:1433-1436 then
takes `nbase` off again (`npost-nbase`) and divides both counts by `npost`. So for a genome with E
positions of which D are dropped, "Kept" is E − 2D, and both percentages are of E − D, the
positions kept. They add up to 100% only because of the double subtraction. The k-mer counts are
right. Suggested fix: print `npost` as kept and divide by `npost+nbase`.

Input: `fg01.fa`, 5,000 bases (seed 101): 3,000 random bases, then twelve copies of a 50-base unit
each followed by 30 random bases, then 1,000 random bases. The unit's 40-mers are seen 12 times, so
`-f10` drops them and `-f20` keeps every 40-mer.

```bash
FastGA -v -T1 -f20 -P"$WORKDIR" fg01.fa > out.paf 2> v.log    # in WORKDIR/fg01_f20
FastGA -v -T1 -f10 -P"$WORKDIR" fg01.fa > out.paf 2> v.log    # in WORKDIR/fg01_f10
```

Observed:

```
-f 20 (nothing seen 20 times: kept = all positions)
    Kept:           3886 kmers,        4003(100.0%) positions
    Dropped:           0 kmers,           0(  0.0%) positions
-f 10 (the 12-fold unit dropped)
    Kept:           3878 kmers,        3811( 97.5%) positions
    Dropped:           8 kmers,          96(  2.5%) positions
```

Expected: `-f20` drops nothing, so the genome has E = 4,003 positions. `-f10` drops 8 40-mers
seen 12 times each, so D = 96 positions. The report should show 4,003 − 96 = 3,907 kept (97.6%) and
96 dropped (2.4%). FastGA prints 3,811 = 4,003 − 2 × 96, as 3,811 / 3,907 = 97.5%, with
96 / 3,907 = 2.5%.

Reproduced: **yes** (Confirmed). Upstream: not checked.

---

## FG-02: the seed count of a genome against itself depends on the thread count

**Suggested title:** FastGA self comparison: "Total seeds" and "ave. len" change with -T

In `self_merge_thread` each 40-mer seen once gets the range of 40-mers that share its longest
shared prefix (`plen`, the longer of its LCPs with its two neighbours in sort order), and the
thread adds `freq-1` (the range less itself) to `nhits` and `(freq-1)*plen` to `tseed`
(FastGA.c:1426-1428). Each thread then halves its own totals (FastGA.c:1536-1538, `nhits/2`,
`tseed/2`), as if every seed had been counted once from each end. That holds for a 40-mer seen
c > 1 times, which adds c(c−1), but not for those seen once, because the relation is one-way.
Take four 40-mers W < X < Y < Z in one panel, where W shares 15 bases with the rest, X and Y share
20, and Z shares 18 with X and Y. W's range holds all four (3 seeds), X's and Y's only X and Y (1
each), and Z's X, Y and Z (2): 7, an odd number. Panels of two or three 40-mers always add an even
number. A thread whose total is odd loses half a seed when it halves. Threads take ranges of 8-base
prefixes, cut where the kept 40-mers divide evenly, so the loss depends on where the odd panels
fall. The -T2 cut is also a -T4 cut, so -T1, -T2 and -T4 can give at most two different counts. If
both halves are odd at -T2, each holds one odd quarter at -T4, and the loss is the same. Hence two
genomes, one for each pattern, as in the test fixtures (`a.fa.gz` 73,184 / 73,183 / 73,183;
`b.fa.gz` 59,949 / 59,949 / 59,948). Suggested fix: add up the threads' totals, then halve once.

Input: two genomes of eight 240-base contigs (seeds 202 and 203). Each holds two families of four
40-mers built as above, each 40-mer at the start of its own contig, followed by 200 random bases.
Starting the contig there means no reverse-strand 40-mer starts with the family's 12 bases. The
generator draws again until no other 12-base prefix is shared by more than three 40-mers.
`fg02a.fa` has its families at AC… and TG…, in different halves of the sort order. `fg02b.fa` has
them at AA… and CC…, in the same half but different quarters.

```bash
for t in 1 2 4; do FastGA -v -T$t -P"$WORKDIR" fg02a.fa > out.paf 2> v.log; done   # in WORKDIR/fg02a_T$t
for t in 1 2 4; do FastGA -v -T$t -P"$WORKDIR" fg02b.fa > out.paf 2> v.log; done   # in WORKDIR/fg02b_T$t
```

Observed:

```
fg02a -T1
    Total seeds = 14, ave. len = 15.6, seeds per G1 position = 0.0
fg02a -T2
    Total seeds = 13, ave. len = 16.8, seeds per G1 position = 0.0
fg02a -T4
    Total seeds = 13, ave. len = 16.8, seeds per G1 position = 0.0
fg02b -T1
    Total seeds = 19, ave. len = 15.1, seeds per G1 position = 0.0
fg02b -T2
    Total seeds = 19, ave. len = 15.1, seeds per G1 position = 0.0
fg02b -T4
    Total seeds = 18, ave. len = 15.8, seeds per G1 position = 0.0
```

Expected: the same "Total seeds" and "ave. len" at every `-T`: the one-thread figures, 14 and
15.6 for fg02a, and 19 and 15.1 for fg02b, which halve the whole count once. In fg02a the two
families fall in different threads at `-T2` and `-T4`, and each of those two threads loses half a
seed. In fg02b they share a thread at `-T2` (7 + 7 is even) and are split at `-T4`. The average length moves
too, because `tseed` is halved per thread as well. mmat gives the same six lines.

Reproduced: **yes** (Confirmed). Upstream: not checked.

---

## FG-03: with a genome against itself, a position can be paired with itself

**Suggested title:** FastGA self comparison: a position is seeded against itself when its range
wraps the position ring

`self_merge_thread` keeps the positions of the current 12-base panel in a ring of
`POST_BUF_LEN` = 4,096 slots (FastGA.c:569, 1191), which starts again at slot 0 in each panel.
When a 40-mer's range runs past the end of the ring, the first slots are copied to
`post[POST_BUF_LEN..]` (FastGA.c:1416-1423) so that the range can be read in one piece. The pair
loop skips the 40-mer's own position by comparing addresses (`if (jptr == iptr)`,
FastGA.c:1465). When that position is the copy past the end, not the original, the test misses it,
and the position is paired with itself. That makes a seed on the main diagonal, as long as the
shared prefix. These seeds are not in "Total seeds", which is worked out from the range sizes
(FastGA.c:1426), but they go on to the chainer. Suggested fix: compare positions, not addresses,
or skip the 40-mer's own index within the range.

A chain of seeds across the main diagonal of a self comparison is counted as a hit ("Total hits
over 85bp"), but it is never aligned (FastGA.c:2437-2450: an alignment is tried only if the
chain's diagonals are all above or all below 0). So here the bug shows in the hit count, and the
PAF does not change.

Input: three genomes of 492,000 bases (seed 303), the same base for base except at three 40-mers.
Each is made of three 12-base panels P1-P3 (starting CA, GT and TC) with 4,100 40-mers each: the
panel prefix and 28 random bases, each 40-mer seen once, all laid end to end in random order. The
40-mer ranked 4,097th in its panel (0-based 4,096), C, is the first to sit past the ring's wrap.
In `fg03.fa`, C is the 40-mer ranked before it (B) with the last base raised, so C shares 39
bases with B, and C's range {B, C} runs back across the wrap. In `fg03ctl.fa`, C is the 40-mer
ranked after it (D) with the last base lowered, so its range {C, D} lies past the wrap. Both put
the three panels' C side by side at 240,001-240,120. That is where three 39-base seeds of a
position with itself would chain: 117 bp on the main diagonal, against 85 needed. `fg03two.fa`
has fg03's C in P1 and P2 and fg03ctl's in P3, so only two self seeds, 78 bp, too few for a hit.

```bash
FastGA -v -T1 -P"$WORKDIR" fg03.fa > out.paf 2> v.log       # in WORKDIR/fg03; likewise fg03two, fg03ctl
sort WORKDIR/fg03/out.paf | comm -3 - <(sort WORKDIR/fg03ctl/out.paf) | wc -l
```

Observed:

```
fg03 (C's range wraps the ring)
    Total seeds = 116855, ave. len = 16.2, seeds per G1 position = 0.3
    Total hits over 85bp = 80, 97 aln's, 72 non-redundant aln's of ave len 66
fg03two (two of the three wrap)
    Total seeds = 116846, ave. len = 16.2, seeds per G1 position = 0.3
    Total hits over 85bp = 78, 97 aln's, 72 non-redundant aln's of ave len 66
fg03ctl (C's range does not)
    Total seeds = 116850, ave. len = 16.2, seeds per G1 position = 0.3
    Total hits over 85bp = 78, 97 aln's, 72 non-redundant aln's of ave len 66
PAF lines in one and not the other: 0
```

Expected: 78 hits for all three genomes. No position should be paired with itself, so nothing
lies on the main diagonal. fg03 has two more hits, and only when all three C are paired with
themselves: changing the third C alone (fg03 against fg03two) removes them, and changing the
other two (fg03two against fg03ctl) changes no hit. Why the one chain counts as two hits was not
looked into. FastGA examines each diagonal bucket together with the next one (FastGA.c:2229-2232),
so it may be found from both pairs. "Total seeds" differs by a few between the three for an
unrelated reason: B's and D's ranges change with C. mmat prints the same counts (80, 78, 78).

Not shown: whether a self seed can change an alignment. If one joins a chain of seeds just off
the diagonal (a tandem repeat, say), the chain then reaches diagonal 0 and, by FastGA.c:2437-2450,
would not be aligned. That is for stage 3.

Reproduced: **yes** (Confirmed in the hit count). Upstream: not checked.

---

## FG-04: letters other than a, c, g, t and n are read as a

**Suggested title:** FAtoGDB silently reads IUPAC codes (and any other letter) as A

FAtoGDB codes bases with the `number[]` table (GDB.c:344): A/a 0, C/c 1, G/g 2, T/t 3, N/n 4,
and every other byte 0, which is a. An R, Y, K, M, S, W, B, D, H or V, or any other letter, is
therefore stored as an a, with no message. It then seeds and aligns as one. The input uses Y
rather than R: R means A or G, so reading it as A is defensible, while Y means C or T and can
never be an A. Suggested fix: treat these letters as N (split the contig there, as at N runs, or
never let them match), or at least warn.

Input: `fg04a.fa`, 2,000 random bases (seed 404), 477 of them A; `fg04y.fa`, the same with every
A written as Y.

```bash
FastGA -v -T1 -P"$WORKDIR" fg04a.fa fg04y.fa > out.paf 2> v.log         # in WORKDIR/fg04
FastGA -v -T1 -pafx -P"$WORKDIR" fg04a.fa fg04y.fa > out.paf 2> v.log   # in WORKDIR/fg04x (= and X CIGAR)
```

Observed (no warning in `v.log`):

```
fg04a	2000	0	2000	+	fg04y	2000	0	2000	2000	2000	255	dv:f:0.0000	df:i:0
fg04a	2000	0	2000	+	fg04y	2000	0	2000	2000	2000	255	dv:f:0.0000	df:i:0	cg:Z:2000=
```

Expected: the 477 Ys cannot match As, so there should be at least 477 differences (`df:i:477`,
477 `X` in the CIGAR, 1,523 matches, not 2,000). If Y were treated as N, there would be no 2 kb
alignment at all. FastGA reports the two sequences as identical.

Reproduced: **yes** (Confirmed). Upstream: not checked.

## FG-21: FastGA overruns a heap buffer when the -P directory's path is long

**Suggested title:** FastGA crashes ("malloc(): invalid size") when the -P path is longer than about
74 characters

Before indexing a genome, FastGA builds the GIXmake command in a buffer of the genome path's
length plus 100 bytes (FastGA.c:3865 and 3891), but the command also holds the absolute -P
directory and the .1gdb path (FastGA.c:3877 and 3902). With -v, a one-digit -T, a two-digit -f and
a `.fa` genome it needs 31 + the genome's root name + the -P path's length, so a -P path over 74
characters overruns the heap. A few bytes fall in malloc's padding; past that glibc aborts at the
next allocation. Paths of that length are common on shared file systems. Suggested fix: size the
buffer from all its parts (`strlen(SORT_PATH)+strlen(tpath1)+100`), or use `asprintf`.

Input: FG-01's `fg01.fa` (5 kb), copied to `WORKDIR/fg21`, and a folder under it whose path is
exactly 90 characters long.

```bash
FastGA -v -T1 -P"$WORKDIR" fg01.fa > out.paf 2> v.log    # in WORKDIR/fg21; WORKDIR of 71 characters
FastGA -v -T1 -P"$p" fg01.fa > out.paf 2> v.log           # the same, -P of 90 characters
```

Observed:

```
-P of 71 characters: exit 0, 2 PAF lines
-P of 90 characters: exit 134, 0 PAF lines
    malloc(): invalid size (unsorted)
    /software/treeoflife/shpc/0.1.26/wrapper/quay.io/sanger-tol/fastga/1.2-c1/bin/FastGA: line 14: 170740 Aborted
```

An AddressSanitizer build of the v1.2 source (`gcc -O1 -g -fsanitize=address`), run on FG-03's
`fg03ctl.fa` with an 80-character -P, stops at the `sprintf`:

```
ERROR: AddressSanitizer: heap-buffer-overflow ... WRITE of size 118 at ... thread T0
    #3 ... in main FastGA.c:3877
... is located 0 bytes to the right of 112-byte region
allocated by thread T0 here: ... in main FastGA.c:3865
```

Expected: the same 2 PAF lines with any -P. Where glibc notices depends on the heap: with
`fg03ctl.fa`, -P paths of 81 and 82 characters ran and 83 to 92 aborted; with `fg01.fa`, 102
aborted while 142, 182 and 222 ran (overrun, unnoticed).

Reproduced: **yes** (Confirmed). Upstream: not checked.
