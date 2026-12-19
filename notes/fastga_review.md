# FastGA 1.5.2: the bugs that are still there

The bugs and quirks found in FastGA while porting it to `mmat align` that FastGA 1.5.2 still has,
each with an example run on FastGA 1.5.2 itself. FastGA 1.5.2 is the tag v1.5.2 (7b3e108, released
2026-12-14); the source the examples were built from is the tag's, file for file, and the line
numbers below are v1.5.2's.

The numbers (FG-NN) are those used since the review began on FastGA 1.2, so they have gaps. Nine
findings were fixed upstream and are no longer listed (this file's git history has them): FG-01,
FG-03 and FG-13 in 1.3, FG-21 in 1.3.1, FG-22 in 1.5, and FG-17, FG-25, FG-26 and FG-29 in 1.5.2.
FG-33 and FG-34 are new with 1.5.2.

**The examples.** `bash notes/fastga_bugs.sh FASTGA WORKDIR [FG-NN ...]` makes every small input
from fixed seeds or the test genomes (`tests/data/align/{a,b}.fa.gz`), runs FastGA 1.5.2 on it
(FASTGA: a folder with v1.5.2 built) and prints the lines quoted below. All of it takes two minutes,
and two runs on 2026-12-17 printed the same. The whole-genome examples come from
`bench/fastga_bugs_real.sh` (FG-09, FG-10, FG-11, FG-16) and `bench/masks_real.sh` (masks). The
pairs are _P. rapae_ (ilPieRapa1.1) against _P. napi_ (ilPieNapi1.2), and the two bats
(_V. murinus_ GCA_963924515.1 against _P. auritus_ GCA_963455305.1).

**Reproductions.** `notes/fastga_repros.md` has a self-contained reproduction of each, in the
format of mmkt's `notes/fastk_repros.md`, ready to paste into an issue, with each output as v1.5.2
printed it (checked 2026-12-19).

**mmat.** By default `mmat align` fixes every one of these that touches its output; `--fastga 1.5.2`
copies FastGA 1.5.2, bugs and all. `notes/fastga_fixes.md` says how each is fixed and what the fix
changes on whole genomes. Each entry below ends with mmat 0.3.0's answer on the same input.

| FG | Finding | Severity | mmat by default |
|---|---|---|---|
| 27 | `-M` and `#` masks are ignored with FASTA input | medium | applied |
| 28 | masked `GIXmake` gives another index at more than one thread | medium | the same at any `-t` |
| 30 | `ANO_Union` loses masking with three or more mask tracks | medium | the union |
| 32 | `BEDtoANO` masks are refused when headers have descriptions | medium | names are the first word |
| 05 | the documented `-l` and `-i` cut-offs are never applied | medium | applied |
| 06 | alignments depend on the length of the longest contigs | medium | fixed band offsets |
| 07 | self: chains across the main diagonal are never aligned | medium | each pair seeded once |
| 08 | self: a skipped chain takes the previous alignment's end, blocking later ones | medium | as 07 |
| 16 | 32-bit anti-diagonals: FastGA crashes once two contigs pass 2^31 bases | high, for giant chromosomes | 64-bit waves |
| 02 | the self seed count depends on `-T` | low | halved once |
| 04 | letters other than a, c, g, t and n are read as a | low | split as N |
| 09 | of two alignments with the same ends, the first found is kept | low | fewer differences kept |
| 10 | an alignment boxed in is still compared with later ones | low | compared no further |
| 11 | entwine takes partial trace intervals as 100 bases | low | true lengths |
| 12 | the order of PAF lines depends on `-T` | low | one-thread order |
| 14 | a self comparison is not symmetric | low | mirror images |
| 18 | helpers run from `$PATH`, schema files go to `$TMPDIR`, not `-P` | low | one program |
| 19 | the scoring follows genome A's base composition only | low | both genomes' |
| 20 | `-T0` crashes GIXmake; a wrong index in a file check | low | `-t 0` = default |
| 24 | tubes are not clipped to the contigs' ends | low | clipped |
| 31 | a BED interval across an N gap is masked only up to the gap | low | clipped per contig |
| 33 | `GIXmake` crashes on long poly-A runs | low | not affected |
| 34 | after a helper fails, the cleanup command is malformed | low | not affected |
| 15 | trace values over 255 would wrap | latent | kept whole |
| 23 | a wave with no diagonals left goes on | latent | stops |

---

## Masks

Found on 2026-12-14 while checking `mmat align`'s masks against FastGA 1.5.1, and rerun on 1.5.2.
FastGA takes masks only from its own `.1ano` files: `FAtoGDB`, `BEDtoANO` (or lower case),
`GIXmake '#MASK'`, then `FastGA -M` on the `.gix` files (FG-27).

### FG-27 FastGA ignores masks given with FASTA input
- Where: FastGA.c:4791-4798 and 4835-4842, the `GIXmake` command FastGA passes to `system()`.
  `-M` adds no mask argument, and a `#a` argument is appended unquoted (`" #%s"`, 4798 and 4842),
  so `/bin/sh` reads it as a comment.
- What happens: with FASTA input FastGA aligns as if unmasked, with no warning. Masks work only
  through indexes built beforehand.
- Example (`a.fa.gz` is soft-masked, b.fa.gz is not; `fastga_bugs.sh FG-27`):
  ```
  no masks: 36345 seeds, 97 lines
  -M (a.fa.gz's lower case): 36345 seeds, 97 lines
  a.fa.gz '#a' (the same mask by name): 36345 seeds, 97 lines
  through an index made with GIXmake a.1gdb '#a', then FastGA -M a.gix b.gix: 27351 seeds, 71 lines
  ```
- mmat: applies `-M` and BED masks to FASTA input. `mmat align -M a.fa.gz b.fa.gz` gives 27,347
  seeds and 69 lines; with `--fastga 1.5.2`, the masked index's 27,351 seeds and 71 lines.
- Fix: quote `'#%s'` or call `GIXmake` with `execv`, and pass `#ROOT` when `-M` comes with FASTA.

### FG-28 Masked GIXmake gives another index at more than one thread
- Where: GIXmake.c:1085-1088 (`setup_thread_with_masks`): each thread writes a sentinel into the
  shared mask array, `masks[lastm].beg = masks[lastm].end = contigs[ncntg-1].clen+1`, and restores
  it (1074) when it moves on to the next contig, but not when its part ends; GIXmake.c:1605-1625 (`short_GDB_fix`) pads
  `ncontig` to the thread count without extending `moff`.
- What happens: with `-T` over 1, one thread's sentinel can cut another's mask interval short, so
  the index, and FastGA's seeds and lines, depend on GIXmake's thread count (its default is 8).
- Example (`fastga_bugs.sh FG-28`, then `FastGA -T1 -M a.gix b.gix`):
  ```
  GIXmake -T1 a.1gdb '#a': 27351 seeds, 71 lines, sorted md5 47be97ff
  GIXmake -T4 a.1gdb '#a': 31637 seeds, 87 lines, sorted md5 bf4233dd
  ```
  On rapae against napi with `-M`: 268,974 lines and 130,505,337 seeds through `GIXmake -T8`
  indexes, 262,180 and 124,641,183 through `-T1` ones. It is a race too: `-T1` gave 27,351 seeds
  every time, but `-T4` gave 31,637 in 8 runs on one 4-core node, 32,567 on another and 31,748
  (86 lines) on a 1-core node (2026-12-17; `-T2` 28,437, `-T8` 32,567).
- mmat: masks as `GIXmake -T1` makes them, at any `-t` (27,347 seeds by default at `-t 1` and
  `-t 4`; 27,351 with `--fastga 1.5.2`).
- Fix: give each thread its own sentinel, or restore it at the end of each part.

### FG-30 ANO_Union's heap takes the wrong child, and drops masking
- Where: ANO.c:661, `heapify` in `ANO_Union`: `if (hl->beg > hr->beg)` promotes the child with the
  larger start.
- What happens: with three or more mask tracks on one contig, the union takes intervals out of
  order and loses some of them.
- Example (`fastga_bugs.sh FG-30`): a 20 kb contig c against a copy of it, with three masks of one
  interval each (m1 c 11,650-17,350; m2 c 15,640-16,430, inside m1; m3 c 1,290-5,220), or the same
  bases as one track:
  ```
  GIXmake g.1gdb #m1 #m2 #m3: 5651 seeds, 1 lines
  GIXmake g.1gdb #union: 4094 seeds, 1 lines
  ```
  With `<` in ANO.c:661, the three tracks give the union's 4,094 seeds, and did so in 30 random
  cases of three tracks with one or two intervals each (stock GIXmake differed in 23). On rapae
  against napi with `-M` plus dust and window masks, stock FastGA gives 253,910 lines and
  120,420,922 seeds; with `<`, 251,258 and 118,735,162, mmat's.
- mmat: takes the union (sorted, overlapping or touching intervals merged): 4,094 seeds.
- Fix: `if (hl->beg < hr->beg)`.

### FG-32 BEDtoANO's masks are refused when FASTA headers have descriptions
- Where: BEDtoANO.c:296-301 cuts each header at its first space in place, to look names up, and
  BEDtoANO.c:350 writes those cut headers into the `.1ano`'s skeleton; `Read_ANO` compares them
  with the genome's full headers and stops (ANO.c:284).
- What happens: BED masks cannot be used on most assemblies, whose headers have descriptions.
- Example (`fastga_bugs.sh FG-32`: `a.fa.gz` with ` some description` after each name, and the
  BED line `zA 1000 25000`):
  ```
  headers >zA: BEDtoANO then GIXmake '#mask': exit 0
  headers >zA some description: BEDtoANO then GIXmake '#mask': exit 1 GIXmake: GDB structures not equivalent
  ```
- mmat: a BED name is the header's first word; the same 34,847 seeds with either header.
- Fix: cut a copy of each header for the lookup, or write the skeleton first.

### FG-31 A BED interval that crosses an N gap is masked only up to the gap
- Where: ANO.c:460-490, `Read_ANO`: each interval goes to the contig holding its start, made
  relative to it, and is never clipped or split.
- What happens: the part of the interval beyond the gap, in the next contig, is not masked.
- Example (`fastga_bugs.sh FG-31`): a scaffold s of 3,000 bases, 100 Ns and 3,000 more, against t,
  a copy of s 3,301-4,300. Masking s 2,000-4,600 changes nothing; split at the gap it masks t's copy:
  ```
  mask none: 369 seeds; s 6100 3300 4300 + t 1000 0 1000 1000 1000 255;
  mask cross (s 2000 4600;): 369 seeds; s 6100 3300 4300 + t 1000 0 1000 1000 1000 255;
  mask split (s 2000 3000;s 3100 4600;): 0 seeds;
  ```
  On the bats with dust and window masks (38 windows across gaps; FastGA 1.5.1, whose ANO.c is
  1.5.2's): 1,108,380 lines, against mmat's 1,108,116, which FastGA also gives once the gaps are
  cut out of the BED.
- mmat: clips each interval to every contig it covers: 0 seeds and no line with `cross`.
- Fix: split intervals at contig boundaries in `Read_ANO`.

## Alignments

### FG-05 The documented -l and -i cut-offs are never applied
- Where: FastGA.c:3013-3014 (`alnMin = ALIGN_MIN - 50; alnRate = ALIGN_RATE + .05;`) and 3264-3265,
  the only length and identity test (`rlen = aepos - abpos`, A's span); defaults 4481-4482.
- What happens: FastGA keeps every alignment with an A span of 50 bases or more and differences up
  to 0.35 of that span. Nothing later applies the 100 bases and 70% that `-l` and `-i` document; the
  slack was meant for an intermediate step.
- Example (`fastga_bugs.sh FG-05`): of a.fa.gz against b.fa.gz's 97 lines, 3 have a mean span (of
  A's and B's) under 100; of a.fa.gz against itself's 501, 40 do, and 12 have more than 0.3
  differences per base of it. The shortest and the one with most differences per base:
  ```
  tel 120000 5640 5692 + s2 60000 12844 12896 48 52 255 dv:f:0.0769 df:i:7
  zA 150000 17434 17620 + zA 150000 82508 82652 133 165 255 dv:f:0.2849 df:i:64
  ```
  The second has 64 differences over spans of 186 and 144 bases: 0.34 of A's span, 0.39 of the mean.
- mmat: applies `-l` and `-i` to the mean span once duplicates are removed: 93 lines for a against
  b and 501 against itself, none with a mean span under 100 or more than 0.3 differences per base
  of it.
- Fix: apply `-l` and `-i` after the duplicates go.

### FG-06 Alignments depend on the length of the longest contig in each genome
- Where: FastGA.c:2706-2714 (`diag = BMXPOS + (ipost - jpost)`, or `MAXDAG - (ipost + jpost)` on
  the reverse strand; `band = diag >> 6`); 5054-5072 (AMXPOS and BMXPOS, the longest contigs;
  MAXDAG their sum).
- What happens: the 64-diagonal bands that seeds are chained in start where `BMXPOS + a - b` is a
  multiple of 64, so they move with the longest contig's length. Seeds then share a band pair or
  not, which changes the chains, the tubes, which chains are blocked, and the alignments, of
  contigs that have nothing to do with the longest.
- Example (`fastga_bugs.sh FG-06`): a.fa.gz against b.fa.gz plus a poly-C contig, the longest,
  which gives no seeds:
  ```
  poly-C contig of 150001: 36287 seeds, hits over 85bp = 111, 96 lines, 0 differing from the first's
  poly-C contig of 150016: 36287 seeds, hits over 85bp = 111, 97 lines, 9 differing from the first's
  poly-C contig of 150032: 36287 seeds, hits over 85bp = 112, 98 lines, 8 differing from the first's
  poly-C contig of 150048: 36287 seeds, hits over 85bp = 112, 99 lines, 9 differing from the first's
  ```
  With 150,001 and not 150,032, then with 150,032 and not 150,001 (the first pair has the same ends
  and one difference more; the band moved which seed starts the wave):
  ```
  s2 60000 37383 45878 + s2B 60000 33672 42214 8384 8518 255 dv:f:0.0130 df:i:269
  tel 120000 1782 3970 + s2B 60000 210 2385 2169 2181 255 dv:f:0.0086 df:i:24
  zA 150000 42168 42542 + zB 150000 101752 102130 354 376 255 dv:f:0.0534 df:i:44

  s2 60000 37383 45878 + s2B 60000 33672 42214 8383 8518 255 dv:f:0.0131 df:i:270
  s2 60000 5548 11132 + telB 120000 938 6527 5555 5586 255 dv:f:0.0051 df:i:62
  s2 60000 5829 11132 + telB 120000 0 5305 5267 5304 255 dv:f:0.0067 df:i:74
  ```
- mmat: rounds the offsets up to multiples of 64, so bands start at fixed diagonals: 93 lines with
  each of the four, all the same.
- Fix: anchor the bands at fixed diagonals.

### FG-07 In a self comparison, chains that touch or cross the main diagonal are never aligned
- Where: FastGA.c:3246-3257: for a contig against itself, a tube wholly above or below the main
  diagonal is aligned with a border there; one that touches or crosses it is skipped
  (`path->abpos = path->aepos = 0`).
- What happens: the rule keeps the identity diagonal out, but also drops near-diagonal repeats. A
  tandem repeat of period p puts seeds on diagonals ±p, ±2p, ...; when +p and -p fall in one band
  pair (p up to 127, depending on FG-06's boundaries) they make one chain across diagonal 0, and
  nothing is aligned.
- Example (`fastga_bugs.sh FG-07`): a contig tr with a 30-base unit 8 times at 3 kb, and a second
  contig that sets the longest length. At 20,000 the diagonal-30 alignment (212 bases) is missing
  and only the diagonal-60 one is there:
  ```
  longest contig 20000: tr 2998-3180 / 3058-3240  tr 3058-3240 / 2998-3180
  longest contig 20016: tr 2998-3210 / 3028-3240  tr 3028-3240 / 2998-3210
  longest contig 20032: tr 2998-3210 / 3028-3240  tr 3028-3240 / 2998-3210
  longest contig 20048: tr 2998-3210 / 3028-3240  tr 3028-3240 / 2998-3210
  ```
- mmat: seeds each pair of positions once (the lower position first), so tubes lie on one side of
  the main diagonal: `tr 2998-3210 / 3028-3240` and its mirror at all four lengths.
- Fix: split a crossing chain at the main diagonal and align each side.

### FG-08 A skipped self chain takes the previous alignment's end, and can block later chains
- Where: FastGA.c:3257 resets only `abpos` and `aepos` for a skipped chain (FG-07), 3309-3312 then
  takes `eant = path->aepos + path->bepos` with the `bepos` of the last alignment made, 3336-3340
  sets `alow` and `alast` from it, and 3227 (`if (ahgh > alast)`) skips the later chains of the
  band pair that end below it; `_pair` (3735) is on the stack, so before any alignment the value is
  whatever was there.
- What happens: a chain far from the skipped one, often in another part of the contig, decides
  whether chains after it in the same band pair are aligned. They are still counted as hits.
- Example (`fastga_bugs.sh FG-08`): one contig X of 120,032 bases with a 30-base unit 8 times at
  2 kb (its chains cross the main diagonal) and an 80-base unit 3 times at 20 kb, and at 100 kb
  either random bases (stC) or a 70-base unit 3 times (stQ). The 70-base repeat removes the mirror
  of the 80-base one at 20 kb, 80 kb away:
  ```
  stC: + 20000-20166 / 20080-20246  + 20080-20246 / 20000-20166
  stQ: + 20000-20166 / 20080-20246  + 20160-20246 / 20000-20086
  ```
  FastGA 1.5.2's call log (`bench/fastga_calls.sh`) shows why. Its H lines are hits (contigs,
  strand, band, the chain's diagonals and anti-diagonals, then the blocking point `alast`) and its
  C lines alignment calls (`S S`: skipped, with the path's A and B ends as left). In band pair 1875
  the skipped chain (diagonals -30 to 90) holds the B end of the last alignment made: 20,246 in
  stC, but 100,210 in stQ, from the 70-base repeat. That becomes the blocking point, so in stQ the
  next hit (diagonal 80, anti-diagonals 40,086-40,476) is never aligned:
  ```
  stC  H  0 0 0  1875 1  -30 90  4032 4524  -1
       C  0 0 0  -30 90  4160  S S  0 0 20080 20246  2 - - 0
       H  0 0 0  1875 1  80 80  40086 40476  20246
       C  0 0 0  80 80  40214  79 -1  20080 20246 20000 20166  2 6 3c75fbaa4a0e3671 1
  stQ  H  0 0 0  1875 1  -30 90  4032 4524  -1
       C  0 0 0  -30 90  4160  S S  0 0 100070 100210  0 - - 0
       H  0 0 0  1875 1  80 80  40086 40476  100210
  ```
  The line stQ gains (20160-20246 / 20000-20086, diagonal 160) is found in both; in stC it is boxed
  in by the diagonal-80 alignment and removed.
- mmat: as FG-07 (no chain crosses the diagonal, so none is skipped): stQ's two lines are stC's.
- Fix: for a skipped chain set `eant = alow`.

### FG-16 Anti-diagonals are 32-bit: FastGA crashes once two contigs add up to 2^31 bases
- Where: align_contigs passes its int64 `amid` to Local_Alignment's `int anti` (FastGA.c:3247-3260,
  align.c:1424), which hands it to the waves as `int mida` (align.c:353, 879); Path's positions are
  `int` too (align.h:92-94).
- What happens: an anti-diagonal (a + b) of 2^31 or more wraps to a negative `int`, the wave's
  diagonals and positions derail, and FastGA reads far outside its buffers and dies, writing
  nothing for the whole genome pair. Any two contigs of about 1.07 Gb or more can meet there (some
  salamander, lungfish and conifer chromosomes are larger).
- Example (`fastga_bugs_real.sh giant`; `fastga_bugs.sh` cannot make inputs this large): two random
  contigs A and B of 1.1 Gb sharing 20 kb at A and B 1,000,000,000 (anti-diagonal 2.0e9, under 2^31)
  and at 1,090,000,000 (2.18e9, past it). FastGA 1.5.2 at `-T2` (at `-T1` it dies the same way):
  ```
  FastGA 1.5.2: exit 139, Command terminated by signal 11
  430.49 s, 6941876 kB, 0 lines
    Total seeds = 891104891, ave. len = 15.0, seeds per genome position = 0.8
      Searching seeds for part 1
  ```
  Two 1.0 Gb contigs sharing 20 kb at 900,000,000 and 990,000,000 (anti-diagonals under 2^31) give
  both stretches:
  ```
  A 1000000000 900000000 900020001 + B 1000000000 900000000 900020001 20001 20001 255
  A 1000000000 989999999 990020000 + B 1000000000 989999999 990020000 20001 20001 255
  ```
  A build with `-fsanitize=address,signed-integer-overflow` names the cause on the 1.1 Gb pair:
  -2,114,967,164 is the second stretch's anti-diagonal, 2,180,000,132, wrapped:
  ```
  align.c:420:34: runtime error: signed integer overflow: -2114967164 + -2114967164 cannot be represented in type 'int'
      #0 in forward_wave align.c:420   #1 in Local_Alignment align.c:1488   #2 in align_contigs FastGA.c:3260
  ERROR: AddressSanitizer: SEGV on unknown address 0x14d59362dbf4 ... The signal is caused by a READ memory access.
      #0 in forward_wave align.c:619   #1 in Local_Alignment align.c:1488   #2 in align_contigs FastGA.c:3260
  ```
- mmat: 64-bit waves for such a pair, in every mode (there is no FastGA output to copy). On the
  1.1 Gb pair, 261 s and 10 GB:
  ```
  A 1100000000 999999997 1000020001 + B 1100000000 999999997 1000020001 20004 20004 255
  A 1100000000 1090000000 1090020001 + B 1100000000 1090000000 1090020001 20001 20001 255
  ```
- Fix: 64-bit anti-diagonals in Local_Alignment, the waves and Path, or at least a refusal (with a
  message) of contig pairs past 2^31.

### FG-02 The seed count of a genome against itself depends on the thread count
- Where: FastGA.c:1906-1907 and 2275-2276 (`parm->nhits = nhits/2; parm->tseed = tseed/2;` in
  each self merge thread).
- What happens: each thread counts every seed twice (both orders) and halves its own total,
  rounding down, so "Total seeds" loses up to one per thread and changes with `-T`.
- Example (`fastga_bugs.sh FG-02`; fg02a and fg02b are made so that each family of 40-mers adds an
  odd number of one-way seeds):
  ```
  a.fa.gz with itself, total seeds at -T1, -T2, -T4: 88088 88087 88087
  fg02a.fa with itself, total seeds at -T1, -T2, -T4: 13 13 12
  fg02b.fa with itself, total seeds at -T1, -T2, -T4: 18 18 16
  ```
- mmat: the same at every thread count (88,023, 13, 18; for a.fa.gz the other fixes change what
  is seeded). `--fastga 1.5.2` gives FastGA's counts for its `-t`.
- Fix: halve the total once.

### FG-04 Letters other than a, c, g, t and n are read as a
- Where: GDB.c:350 (the `number[]` table: A/a 0, C/c 1, G/g 2, T/t 3, N/n 4, every other byte 0).
- What happens: an IUPAC code such as R or Y, or any other letter, becomes an a: a run of them can
  seed and align as a run of a's, and alignments count them as a's.
- Example (`fastga_bugs.sh FG-04`): 2 kb against a copy with every A written as Y aligns end to end
  as identical:
  ```
  fg04a 2000 0 2000 + fg04y 2000 0 2000 2000 2000 255 dv:f:0.0000 df:i:0 cg:Z:2000=
  ```
- mmat: splits contigs at other letters as at N: no line.
- Fix: treat them as N.

### FG-09 Duplicate removal keeps the first-found copy, not the one with fewer differences
- Where: FastGA.c:3456, `if (op->diffs < wp->aepos)`, a typo for `wp->diffs`.
- What happens: of two alignments with the same ends, o's differences are compared with w's end,
  which is always larger, so w, the later one found, is dropped, whatever their differences.
- Example (`fastga_bugs_real.sh dedup`: FastGA 1.5.2 against mmat with only FG-09 fixed, whose
  other lines are FastGA's; `mmat --fastga 1.5.2` gives FastGA's 301,629 lines on rapae against
  napi and 1,188,088 on the bats, line for line). The fix swaps 9,878 of FastGA's lines on rapae
  against napi, and 54,130 on the bats, for alignments with the same ends and fewer differences
  (1 to 114 fewer, and 1 to 339), and changes 3 and 15 others. The largest on rapae against napi,
  FastGA's line then the one it dropped:
  ```
  LR990582.1 12960541 12513698 12515556 - FR997694.1 14821532 469732 471556 1657 1841 255 df:i:368
  LR990582.1 12960541 12513698 12515556 - FR997694.1 14821532 469732 471556 1714 1841 255 df:i:254
  ```
- mmat: keeps the one with fewer differences (the first found on a tie).
- Fix: `if (op->diffs <= wp->diffs)`.

### FG-10 An alignment boxed in by another is still compared with later ones
- Where: FastGA.c:3583-3584 (BOX_ELIM: `o->flags |= ELIMINATED; continue;`); the other cases that
  eliminate o break out of the loop (3461-3462, 3472-3473).
- What happens: an eliminated o can still drop a later w by BOX_ELIM, or fuse with it, in which
  case w is dropped and o, which now carries w's extent, is not written: both are lost.
- Example (`fastga_bugs_real.sh dedup`, as FG-09): with only FG-10 fixed, the bats gain 4
  alignments that FastGA 1.5.2 loses this way (rapae against napi has none):
  ```
  OZ004704.1 219009580 217891230 217891770 + OY734036.1 18896526 16862770 16863324 479 547 255 df:i:135
  OZ004709.1 172142438 39120671 39121705 + OY734029.1 176149340 43593557 43594602 927 1039 255 df:i:225
  OZ004709.1 172142438 39120676 39121383 + OY734029.1 176149340 43593898 43594617 619 713 255 df:i:188
  OZ004719.1 40762729 8084389 8087161 + OY734034.1 45597772 32359148 32362016 2432 2820 255 df:i:775
  ```
- mmat: an eliminated alignment is compared no further.
- Fix: `break` instead of `continue`.

### FG-11 entwine interpolates partial trace intervals as if they were 100 bases long
- Where: FastGA.c:2895 and 2902 (`kpath->aepos >= ac`, `jpath->aepos >= ac`, always true there, so
  their else branches are dead), in `entwine`, which decides whether two alignments cross.
- What happens: the B positions at the start and end of two paths' common A stretch are
  interpolated with integer division by 100 even over a shorter last interval. Only the crossing
  test is affected, and it gates BOX_ELIM, so it changes which alignments are boxed in.
- Example (`fastga_bugs_real.sh dedup`, as FG-09): with only FG-11 fixed, 37 of FastGA 1.5.2's
  lines on the bats go, and none come (none change on rapae against napi). FastGA writes each of
  the 37 beside an alignment that holds it within BOX_ELIM's 10-base margin (16 strictly inside):
  its interpolation takes the two paths as crossing, which exempts them from BOX_ELIM; by true
  lengths they do not cross, and the smaller is boxed in. The longest, then the alignment that
  holds it:
  ```
  OZ004717.1 50855998 49359067 49360084 + OY734033.1 59239811 56745955 56746990 917 1026 255 df:i:218
  OZ004717.1 50855998 49359016 49360064 + OY734033.1 59239811 56745955 56747024 941 1058 255 df:i:234
  ```
- mmat: interpolates each interval by its true length.
- Fix: as mmat, or the else branches as meant.

### FG-12 The order of PAF lines depends on -T
- Where: FastGA.c:3800 (`SORT_MAP` within a thread's file: A contig, abpos, B contig, strand,
  position) and 3907 (`MAPARE`, the merge of the threads' files: A contig, abpos, then the
  thread). One A contig's records can be in two threads' files.
- What happens: lines with the same A contig and start come out in thread order.
- Example (`fastga_bugs.sh FG-12`, a.fa.gz against itself; sorted, the outputs are the same):
  ```
  -T1 464: s2 60000 36944 37026 + zA 150000 1675 1757 80 82 255
  -T1 465: s2 60000 36944 37034 - tel 120000 14621 14715 89 92 255
  -T2 464: s2 60000 36944 37034 - tel 120000 14621 14715 89 92 255
  -T2 465: s2 60000 36944 37026 + zA 150000 1675 1757 80 82 255
  ```
- mmat: writes FastGA's one-thread order at any thread count (the same bytes at `-t` 1, 2, 4, 8).
- Fix: break the tie by B contig, strand and B position in `MAPARE` too.

### FG-14 A self comparison is not symmetric
- Where: the self merge and search (FastGA.c:1616-1910 and 3200-3350): each ordered pair of
  positions is chained, aligned and deduplicated on its own; trace points are taken on A only.
- What happens: both (x, y) and (y, x) are reported, but found apart, so they differ. FG-07 and
  FG-08 add to it.
- Example (`fastga_bugs.sh FG-14`, a.fa.gz against itself):
  ```
  501 lines; 372 with their mirror image (query and target swapped, same strand and df); 73 with no line at the mirrored spans at all
  e.g. zA 150000 1091 1326 + zA 150000 26235 26428 180 214 255 df:i:68
  where the other way round FastGA has zA 150000 26235 26577 + zA 150000 834 1178 335 343 255 df:i:15
  ```
- mmat: aligns each pair of positions once and writes each alignment with its mirror image: all
  501 lines have one.
- Fix: as mmat.

### FG-18 Helper programs come from $PATH, and schema files go to $TMPDIR, not -P
- Where: FastGA.c:4782-4799, 4826-4843 and 5261 run FAtoGDB, GIXmake and ALNtoPAF through
  `system()` by bare name; ONElib.c:310 and 395-397 put schema files in `$TMPDIR`, whatever `-P`
  says.
- What happens: FastGA run by its full path fails unless its folder is also on `PATH`, and with
  `TMPDIR` naming a folder that is missing or not writable it fails even with a good `-P` (unset,
  ONElib takes /tmp).
- Example (`fastga_bugs.sh FG-18`):
  ```
  FastGA by its full path, its folder not on PATH: exit 1, 0 lines; sh: 1: FAtoGDB: not found  FastGA: Call to FAtoGDB failed
  -P a folder that exists, TMPDIR one that does not: exit 255, 0 lines; FATAL ERROR: failed to make temporary file /nonexistent/OneTextSchema-n6YOGr for writing schema to - errno 2
  ```
- mmat: one program; temporary files go to `-P` (default `$TMPDIR`).
- Fix: call the helpers from FastGA's own folder, and give ONElib the `-P` folder.

### FG-19 The scoring depends on genome A's base composition only
- Where: FastGA.c:3760, `New_Align_Spec(1.-ALIGN_RATE,100,gdb1->freq,0)`.
- What happens: the A+T fraction of genome A alone picks the bias bin
  `(int)((m + .025) * 20 - 1)` that sets the wave's trimming scores, so A against B and B against
  A score differently.
- Example (`fastga_bugs.sh FG-19`, with mmat and only FG-19 fixed):
  ```
  a.fa.gz: A+T 0.6359 of its bases; scoring bin (int)((m + .025) * 20 - 1) = 6
  b.fa.gz: A+T 0.6140 of its bases; scoring bin (int)((m + .025) * 20 - 1) = 7
  scored with both genomes' composition, b against a: 6 of FastGA's lines go, 6 come; e.g. FastGA's, then the new:
  - telB 120000 43783 48750 + s2 60000 3966 8978 4777 4989 255 dv:f:0.0382 df:i:425
  - telB 120000 85540 85694 - zA 150000 129108 129270 144 158 255 dv:f:0.0649 df:i:28
  + telB 120000 43822 48750 + s2 60000 4005 8978 4743 4950 255 dv:f:0.0375 df:i:414
  + telB 120000 85540 85683 - zA 150000 129118 129270 135 147 255 dv:f:0.0559 df:i:25
  ```
- mmat: takes the frequencies from both genomes. `--fastga 1.5.2` gives FastGA's 149 lines of b
  against a, line for line.
- Fix: as mmat.

### FG-20 -T0 crashes GIXmake, and a file check tests the wrong index
- Where: FastGA.c:4591-4592 accepts `-T0` (`ARG_NON_NEGATIVE`); FastGA.c:5159 checks
  `C_Units[j].file` where `[k]` was just opened; FastGA.c's three Compute_Trace_PTS calls are under
  DEBUG_ALIGN (3294) or after a `continue` (3622, 3639).
- What happens: `-T0` reaches GIXmake, which divides by it. The file check tests one of the
  first thread's files, opened earlier, so a failed open of any later one goes unnoticed.
- Example (`fastga_bugs.sh FG-20`; the last three lines are FG-34's):
  ```
  -T0: exit 1, 0 lines; Floating point exception  FastGA: Call to GIXmake failed sh: 1: Syntax error: "(" unexpected sh: 1: Syntax error: "(" unexpected  FastGA: Warning: Could not successfully remove .1gdb/.gix
  ```
- mmat: `-t 0` means the default thread count.
- Fix: require `-T` of 1 or more; `C_Units[k]`.

### FG-24 A tube can start past a contig's end, where the waves read what earlier contigs left
- Where: FastGA.c:3234-3243: each step's tube, diagonals dgmin..dgmax on anti-diagonal amid, is
  clipped at B's start (`dgmin = -amid`) but not at either contig's end; the waves follow a
  diagonal until a 4 or a mismatch, so one that starts past B's closing 4 never meets it.
- What happens: at a chain's last step the tube's lower diagonals can lie past B's end (and the
  upper past A's). The waves then read the contig buffer beyond the contig, which holds the last
  longer contig the thread loaded, and align on it where it resembles A. In FastGA 1.2's own runs 3
  of 5,521,123 alignment calls started partly past a contig's end, none changing a line.
- Example (`fastga_bugs.sh FG-24`, FastGA 1.5.2's align.c through `bench/fastga_wave.c`): B is A's
  first 200 bases with 6 changes, the tube diagonals -30..30 on anti-diagonal 400, and B's buffer
  after its 4 holds 0s, random bases, or bases matching A along diagonal -10 for 20 or 40 bases.
  The answers (A start and end, B start and end, differences):
  ```
  FG-24-zero    0  200    0  200  6
  FG-24-rand    0  200    0  200  6
  FG-24-diag20  201 201  211 211  0
  FG-24-diag40  191 232  201 242  0
  ```
  With 40 such bytes it reports B 201-242 of a 200-base B.
- mmat: clips each step's tube to both contigs. `--fastga 1.5.2` replays FastGA's buffers.
- Fix: clip the tube to both contigs, as it is clipped at B's start.

## Programs

### FG-33 GIXmake crashes on long runs of A (or T)
- Where: not found. AddressSanitizer first sees a read before the bucket table at GIXmake.c:677
  (`buck[i-1]` with `i = 0`, in `distribute`, when the k-mers starting with A alone fill a part's
  share), then a segmentation fault in `k_sort` at GIXmake.c:1425. Guarding 677 alone does not stop
  the crash.
- What happens: GIXmake, and so FastGA, dies on a genome whose poly-A or poly-T runs are more than
  about a quarter of its bases, at any `-T`. Poly-C and poly-G runs of the same lengths, and long
  soft-masked stretches, are fine. In other tests it crashed with 1,000 Ts alone, 200 kb of As after
  500 kb of random bases (150 kb was fine), and 20 kb of As inside a 70 kb contig. It usually dies
  on SIGSEGV; once polyA.fa gave glibc's `corrupted size vs. prev_size` abort (exit 134), so memory
  is overwritten, not only read out of bounds.
- Example (`fastga_bugs.sh FG-33`):
  ```
  GIXmake -T1 polyA.fa: exit 139 (segmentation fault)
  GIXmake -T1 polyC.fa: exit 0
  GIXmake -T1 rA17k.fa: exit 0
  GIXmake -T1 rA20k.fa: exit 139 (segmentation fault)
  (polyA, polyC: 1,000 As or Cs; rA17k, rA20k: 50 kb of random bases, then 17 or 20 kb of As)
  ```
- mmat: not affected (no index files): `mmat align a.fa.gz polyA.fa` exits 0.

### FG-34 After a helper fails, FastGA's cleanup command is malformed
- Where: FastGA.c:152-195 (`Clean_Exit`) builds `GIXrm -fg PATH/ROOT%s` with `GEXTN1` and
  `GEXTN2`, which are set only at 4951-4966, after the indexes are built; it is called when
  GIXmake fails (4801, 4845) or the second FAtoGDB does (4831).
- What happens: glibc prints the unset extension as `(null)`, `/bin/sh` rejects the command, and
  the `.1gdb`, `.gix`, `.1ano` and hidden files FastGA made are left behind.
- Example (`fastga_bugs.sh FG-34`: `FastGA -T1 a.fa.gz polyA.fa`, whose GIXmake crashes, FG-33;
  the commands from `strace -f -e execve`):
  ```
  FastGA a.fa.gz polyA.fa: exit 1; FastGA: Call to GIXmake failed sh: 1: Syntax error: "(" unexpected sh: 1: Syntax error: "(" unexpected FastGA: Warning: Could not successfully remove .1gdb/.gix
  sh -c "GIXrm -fg ./a(null)"
  sh -c "GIXrm -fg ./polyA(null)"
  left in the folder: a.1ano a.1gdb .a.bps a.gix .a.ktab.1 ... .a.ktab.8 polyA.1gdb .polyA.bps .polyA.ktab.1 ... .polyA.ktab.5
  ```
- mmat: not affected (no helpers, no index files).
- Fix: set `GEXTN1` and `GEXTN2` when the genomes are first read. Nearby, FastGA.c:4966 picks
  `GEXTN2` by looking for `PATH1/ROOT1.gdb`, the first genome's file (`PATH2/ROOT2` looks meant);
  it matters only with old `.gdb` files.

## Latent (no example in FastGA 1.5.2)

### FG-15 Trace values above 255 would wrap silently
- Where: FastGA.c:3266 (`Compress_TraceTo8(ovl,0)`, its check off) and align.c:3911-3920 (each
  value cast to `uint8`).
- What happens: a B advance or difference count over 255 within one 100-base A interval would be
  kept modulo 256, corrupting entwine and the differences of a fused alignment. It needs more than
  155 extra B bases in 100 of A, which the wave's band makes practically impossible; none was seen.
- mmat: keeps them whole; `--fastga 1.5.2` wraps them as FastGA does.

### FG-23 A wave with no diagonals left goes on from outside the matrix
- Where: align.c:518, 527, 759 and 769 (forward_wave, reverse_wave): the clip after a wave reaches
  an end (`hgh = aclip-1`, `low = bclip+1`) can drop every diagonal, and the loop goes on.
- What happens: in FastGA 1.2 it followed FG-22's read past A, and then read before A or B, looped
  for ever or crashed (3 cases in `tests/data/align/fastga_wave_fg.fa`). With 1.5's start none of
  the three empties its band, and FastGA 1.5.2 stops at once on them with no sanitizer report; it
  could still be reached through FG-24's stale bytes.
- mmat: ends a wave when no diagonal is left, in both modes.
- Fix: `if (low > hgh) break;` after each clip.
