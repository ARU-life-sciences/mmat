# FastGA review for mmat

Bugs and quirks in FastGA 1.2 (module fastga/1.2-c1, source v1.2) found while porting it, each with
what mmat does about it. mmat's `align` must give FastGA's output, so for now it copies each of
these; where one is a plain bug, mmat could offer the corrected behaviour as an option later. Stage 3
(the aligner, its merging and the PAF writer) adds to this list as it goes.

**Evidence tags.** *Confirmed* = seen in FastGA's own output (runs named below). *Code* = from
reading the source only. Source lines are FastGA v1.2's, except FG-27 to FG-32 (FastGA 1.5.1's
masks, at the end), whose lines are v1.5.1's.

FG-05 to FG-20, from a critical reading of FastGA's path from a hit to a PAF line (stage 3), are in
`notes/fastga_code_review.md`, with a porting map; their repros are in
`bench/s3/review/repro_s3.sh` (on Lustre), all rerun and reproduced on 2026-12-06.

## Which still apply in FastGA 1.5.2

Checked on 2026-12-15 against FastGA v1.5.2 (7b3e108, released 2026-12-14): every finding against
its source, and where stated by running it (mmat's FastGA reference outputs from
`bench/fastga15_paf.sh fixtures`, and the test genomes). Of the 32, 20 still apply as written, 3
apply in a changed form and 9 are fixed (5 before 1.5.1, 4 in 1.5.2). *Run* = seen in 1.5.2's output;
otherwise from the 1.5.2 source (line numbers v1.5.2's).

| FG | In 1.5.2 | Evidence |
|---|---|---|
| 01 | fixed in 1.3 | the report was corrected in 1.3; since 1.5 GIXmake drops nothing and prints only "Sampled" |
| 02 | applies | each thread still halves its own seed total (FastGA.c:1906-1907) |
| 03 | fixed in 1.3 | the wrapped copy is skipped (2203); 1.5 indexes have no ring (1813) |
| 04 | applies | GDB.c's `number[]` table is v1.2's byte for byte |
| 05-12 | apply | stage-3 code in FastGA.c is unchanged apart from Local_Alignment's return type |
| 13 | fixed in 1.3 | ALNtoPAF returns early on an empty file (ALNtoPAF.c:133) |
| 14 | applies | both orderings are still aligned separately (1812-1864); v1.2's counts need re-measuring |
| 15, 16 | apply | unchanged (align.c:3919-3920; int fields in align.h:91-94) |
| 17 | fixed in 1.5.2 | `parm->tmaxl = 0` before la_sort's early return (3848) |
| 18 | changed | ONElib's schema files follow TMPDIR in 1.5.2, but still not -P; helpers still called by bare name |
| 19 | applies | still `New_Align_Spec(1.-ALIGN_RATE,100,gdb1->freq,0)` (3760) |
| 20 | changed | the B-trace slip went with the B path in 1.5; the other three remain |
| 21 | fixed in 1.3.1 | the command buffer is sized from all its parts (4773) |
| 22 | fixed in 1.5 | the rewritten waves start at A's last base, not past it (align.c:420, 515) |
| 23 | changed | the code is unchanged, but its trigger (FG-22) is gone; reachable only through FG-24's stale bytes |
| 24 | applies | tubes are still not clipped to the contigs (3234-3243); buffers still not cleared |
| 25 | fixed in 1.5.2 | *Run*: df:i: differs from the CIGAR's X+I+D in 0 of 965 -pafx lines (1.5.1: 34). The cause was Gap_Improver leaving each box's extension mismatches out of `Hamm` (now `Hamm += 1`, align.c:6853, 6873, 7021, 7041) |
| 26 | fixed in 1.5.2 | Gap_Improver no longer starts a snake beyond its box (align.c:6951, 7119) |
| 27 | applies | *Run*: `-M` or `'#a'` with FASTA input gives the unmasked output (36,345 seeds; through a masked index 27,351) |
| 28 | applies | *Run*: rapae v napi -M through GIXmake -T8 indexes gives 268,974 lines and 130,505,337 seeds, through -T1 indexes 262,180 and 124,641,183 (mmat's seeds), as 1.5.1 |
| 29 | fixed in 1.5.2 | *Run*: the ANOtoBED round trip now gives the `.1ano`'s 27,351 seeds and 71 lines (1.5.1: 28,170, 75) |
| 30 | applies | *Run*: rapae v napi, -M with dust and window masks: 253,910 lines and 120,420,922 seeds, as 1.5.1 (mmat, the union FastGA means: 251,258 and 118,735,162) |
| 31 | applies | ANO.c is unchanged (`Read_ANO`, ANO.c:465-490) |
| 32 | applies | *Run*: "GDB structures not equivalent" with header descriptions; accepted with ID-only headers |

What 1.5.2 changes for mmat: on the reference fixtures FastGA 1.5.2's seed counts and plain PAF are
1.5.1's line for line, but every output that goes through Gap_Improver (-pafx, -pafm, -psl, -pafs,
-pafS) differs in about 1 line in 7 (14 of the pair's 97, 62 of selfa's 501), from the FG-25 and
FG-26 fixes; on rapae v napi with -M (-T1 indexes), 95,192 of 262,180 -pafx lines differ, with the
same seeds and number of lines. 1.5.2 also refuses -T above an index's contig count (`check_GIX_threads`).

---

## Medium

### FG-21 FastGA overruns a heap buffer when the -P directory's path is long
- Where: FastGA.c:3865 (`command = Malloc(strlen(SPATH1)+100,...)`) and FastGA.c:3877
  (`sprintf(command,"GIXmake%s -T%d -P%s -f%d %s",...,SORT_PATH,FREQ,tpath1)`); the same for the
  second genome at FastGA.c:3891 and 3902. SORT_PATH has been made absolute (FastGA.c:3920-3940).
- Category: bug (report only). Severity: medium (a crash with ordinary farm paths). *Confirmed*
  (the container's FastGA, and an AddressSanitizer build of the v1.2 source).
- What happens: the buffer holds the genome's path plus 100 bytes, but the command also holds the
  -P directory and the .1gdb path. With -v, a one-digit -T, a two-digit -f and a `.fa` genome, it
  needs 31 + the genome's root name + the -P path's length, so any -P over 74 characters overruns
  it. glibc's padding hides the first few bytes; past that FastGA aborts with "malloc(): invalid
  size (unsorted)" (exit 134, no output). ASan: "heap-buffer-overflow ... WRITE of size 118" into a
  112-byte region at FastGA.c:3877, with an 80-character -P. Only when FastGA builds an index (a
  FASTA or .1gdb given, not a .gix). A relative -P does not help (FastGA prepends the working
  directory), nor does an absolute genome path (it lengthens the .1gdb path as much as the buffer).
  Lustre work directories here are often longer: the repro agent's run fitted by a few characters,
  and the same script in `bench/s3/repros/verify` (75) aborted on the FG-03 inputs.
- mmat now: not affected (it runs no commands). Our FastGA runs: `bench/fastga_pairs.sh` and
  `bench/bench.sh` use -P under /tmp (about 30 characters); both repro scripts now use -P WORKDIR
  and refuse one over 74 characters.
- Recommendation: size the buffer from all its parts (`strlen(SORT_PATH)+strlen(tpath1)+100`), or
  build the command with `asprintf`. See also FG-18 (the helper programs).
- Repro: `notes/fastga_repros.md`, FG-21. FG-01's 5 kb genome with -P of 71 characters: 2 PAF
  lines; with -P of 90 characters: exit 134, "malloc(): invalid size (unsorted)".

## Low

### FG-01 GIXmake reports kept positions as all positions less twice the dropped ones
- Where: GIXmake.c:1110 (`npost = (x-range->off)/swide - nbase`: the kept positions), then
  GIXmake.c:1433-1436, which prints `npost-nbase` as kept and both percentages over `npost`.
- Category: bug (report only). Severity: low. *Confirmed.*
- What happens: the dropped positions are taken off twice, and the percentages are of the kept
  positions, not of all of them; they add up to 100% only because of that. _V. murinus_ (bats,
  `bench/bats/fastga.log`): `Kept: 1340745038 (92.0%)`, `Dropped: 115873849 (8.0%)`, where the
  genome has 1,572,492,736 positions, of which 1,456,618,887 (92.6%) are kept and 7.4% dropped.
- mmat now: prints FastGA's numbers in `align --counts`, which must equal them.
- Recommendation: report the true figures wherever mmat is not imitating `-v`.
- Repro: `notes/fastga_repros.md`, FG-01. On 5 kb, `-f20` keeps all 4,003 positions; `-f10`
  drops 96 and prints `Kept: 3811 (97.5%)`, `Dropped: 96 (2.5%)`, for 3,907 (97.6%) and 2.4%.

### FG-02 The seed count of a genome against itself depends on the thread count
- Where: FastGA.c:1536-1538 (`nhits/2`, `tseed/2` per thread, in `self_adaptamer_merge`).
- Category: bug (report only). Severity: low. *Confirmed.*
- What happens: each thread counts every seed twice (both orders) and halves its own total,
  rounding down, so "Total seeds" and the average seed length lose up to one per thread, and
  change with `-T`. The test fixtures (`tests/data/align/fastga.txt`): a.fa.gz with itself has
  73,184 seeds at 1 thread and 73,183 at 2 and 4; b.fa.gz 59,949 at 1 and 2, 59,948 at 4.
- mmat now: counts as FastGA would with mmat's `-t` (threads take ranges of 8-base prefixes cut
  where the kept 40-mers divide evenly, as FastGA's do).
- Recommendation: halve the total once.
- Repro: `notes/fastga_repros.md`, FG-02. Two 1.9 kb genomes, each with two families of four
  40-mers that add 7 one-way seeds: 14 / 13 / 13 and 19 / 19 / 18 seeds at `-T1` / `-T2` /
  `-T4`. The three can never all differ (the `-T2` cut is also a `-T4` cut).

### FG-03 With a genome against itself, a position can be paired with itself
- Where: FastGA.c:569 (`POST_BUF_LEN 0x1000`), the ring of positions in `self_adaptamer_merge`,
  reset at each new 12-base panel, and FastGA.c:1465 (`if (jptr == iptr) continue;`), which
  skips a 40-mer's own position by its address in the ring.
- Category: bug. Severity: low so far (to be weighed again in stage 3). *Confirmed* (see Repro).
- What happens: when a 40-mer's match range wraps around the 4,096-slot ring and its own position
  lies in the wrapped part, the address test sees a copy, not the original, and the position is
  paired with itself: a seed on the main diagonal, as long as the shared prefix. These seeds are
  not in "Total seeds", but they are chained: on ilPieNapi1.2 with itself
  they make 5 of FastGA's 1,922,581 hits over 85 bp. mmat matched that hit count only once it
  made the same seeds (1,922,576 without them).
- mmat now: makes the same seeds (`src/align/seeds.rs`, `merge_self`), since in stage 3 they
  may also start or stop alignments near the diagonal.
- Recommendation: compare positions, not addresses.
- Repro: `notes/fastga_repros.md`, FG-03. Three 0.49 Mb genomes that differ only in three
  40-mers, ranked just past the ring's wrap and laid side by side. 80 hits when all three ranges
  wrap, against 78 with two or none; the PAF is the same, since FastGA never aligns a self hit
  that crosses the main diagonal (FastGA.c:2437-2450).

### FG-04 Letters other than a, c, g, t and n are read as a
- Where: GDB.c:344 (the `number[]` table: A/a 0, C/c 1, G/g 2, T/t 3, N/n 4, everything else 0).
- Category: quirk. Severity: low. *Confirmed* (see Repro; also, the fixtures hold R, Y, K, W
  and s, and mmat's counts equal FastGA's with them read as a).
- What happens: an IUPAC code such as R or Y, or any other letter, becomes an a. A run of them can
  seed and align as a run of a's, and alignments count them as a's. N and n split contigs instead.
- mmat now: `align` reads them as a, as mmat's genome packs them, and splits contigs only at N
  and n (`src/align/contig.rs`); `search` and `place` follow BLAST, as before.
- Recommendation: treat them as N (split, or never match).
- Repro: `notes/fastga_repros.md`, FG-04. A 2 kb sequence against itself with every A (477)
  written as Y aligns end to end as identical: `df:i:0`, `cg:Z:2000=`.

### FG-22 The forward wave can read one byte past A's end
- Where: align.c:559 (forward_wave, after the first wave: `aseq[besta - besty] != 4`), and again
  at align.c:849 in later waves while nothing has passed the start.
- Category: bug (an out-of-bounds read). Severity: low. *Confirmed* through FastGA's own align.c in
  `bench/fastga_wave.c` (AddressSanitizer: "READ of size 1 ... 0 bytes to the right of" A's
  buffer). Not seen in FastGA's own runs: an instrumented FastGA (`bench/fastga_calls.sh`) flagged
  it in none of the 5,521,123 local alignments of napi, pieris, napiself and the bats (jobs
  111824 and 114667).
- What happens: when a diagonal of the first wave reaches an end of A or B, align.c asks whether
  its best point is at an end, to decide whether to go on. If no diagonal got past the starting
  anti-diagonal, the best point is still the initial `(anti, (anti-hgh)>>1)`, which for odd
  `anti - hgh` lies on diagonal hgh+1, outside the tube; when the tube's top diagonal starts at
  A's end, that point's A position is A's length plus one, one past the 4 that ends A. In FastGA
  that byte is inside the contig buffer (`New_Contig_Buffer`, maxctg+4 bytes) but stale: what an
  earlier, longer contig left there, or fresh memory, so nearly always a base (the wave goes on),
  and a 4 only after a contig exactly one base longer. In the 264,200 fuzz cases of jobs 106458
  and 106459 the best point's A position was past A's end 242 times (align.c reads it there
  unless B's base is a 4).
- FastGA 1.5 fixed it: its waves start the best point on A, `bestx = (mida+hgh)>>1`
  (align.c:420, 944), on diagonal hgh or hgh-1, inside the tube, so the check reads A's last
  base at most. FastGA 1.5.2 answers the FG-22 case as 1.2 did, with no sanitizer report.
- mmat now: since 2026-12-16 (2a0b8d5) its waves start from 1.5's point in both modes. Until
  then it kept 1.2's start with a base (0) after A's closing 4, which matched FastGA 1.2 but put
  43, 77 and 111 calls one diagonal or anti-diagonal off FastGA 1.5.2's on rapae x napi, napi
  with itself and the bats (no PAF line; test `starts_from_fastga_15s_best_point`).
- Recommendation (to 1.2): start besty from the tube's top diagonal (`(mida-hgh+1)>>1` for odd
  parity), or skip the check when nothing has moved. 1.5 did the former.
- Repro: `bash bench/fastga_wave.sh FASTGA_SRC repro` with 1.2's source (case FG-22 of
  `tests/data/align/fastga_wave_fg.fa`: A of 33 bases, tube 15..17 on anti-diagonal 50, so A[34]
  is read); test `align::wave::tests::fg22_reads_nothing_past_a`.

### FG-23 A wave with no diagonals left goes on from outside the matrix, and can run forever
- Where: align.c:556-583 and 840-880 (forward_wave; reverse_wave alike): the clip after a wave
  reaches an end (`hgh = aclip-1`, `low = bclip+1`) can drop every diagonal, and the loop goes on
  if `more` was set again.
- Category: bug (out-of-bounds reads, an endless loop, a crash). Severity: low: FastGA's own hit
  loop did not reach it in 5,521,123 local alignments on napi, pieris, napiself and the bats
  (flagged by `bench/fastga_calls.sh`'s instrumented FastGA, jobs 111824 and 114667), though if
  it did a thread would spin for ever or FastGA crash. *Confirmed* through align.c in
  `bench/fastga_wave.c` (AddressSanitizer: "READ of size 1 ... 7 bytes to the left of" A's
  buffer at align.c:756 in one case; in another, reads 1 and 2 bytes before B at align.c:749 and
  no end).
- What happens: the clip drops every diagonal from the lowest one that reached A's end upwards,
  including ones that did not reach it, so the band can be left empty while the best point is
  not at an end (or FG-22's byte says it is not). The next wave then grows two new diagonals from
  the sentinels (-1, or INT32_MAX in reverse_wave) and starts at anti-diagonal 1 (in reverse, near
  2^31), with the history its vectors last held, reading A or B before its start (FastGA's
  malloc header, or an earlier page). In one case found it read 7 bytes before A and then
  stopped, with the answer it gives when it stops at once; in another it reads B before its start
  and loops for ever (the 1-minute watchdog of `fastga_wave.c` stops it); in a third it reads A
  far outside it, so that a sanitizer build crashes (SEGV at align.c:756) and FastGA's own build
  loops; in reverse it would read about 2^30 bytes away. All three begin with FG-22's read. In
  the 264,200 fuzz cases of jobs 106458 and 106459 a wave lost every diagonal and went on in 62:
  FastGA's own build hung or crashed on 54 of them (the sanitizer build on 2 more), the sanitizer
  saw reads outside the buffers in 58, and in the 8 that FastGA's build finished its answer was
  the port's. Of the 61 set apart, 43 were unrelated pairs and 14 sequences under 60 bases, only
  4 homologues, so it may be rare where FastGA aligns, from inside seed chains.
- mmat now: ends a wave when no diagonal is left (counted as `EmptiedGoesOn` in the tests, which
  set such cases apart). In all three cases that is FastGA 1.2's answer when FG-22's byte is a
  4, and in the first also its answer with a base there. With 1.5's start (mmat's since
  2026-12-16) none of the three empties its band; FastGA 1.5.2 and mmat both stop at once, with
  1.2's answers and no sanitizer report.
- Recommendation: stop the wave (`if (low > hgh) break;`) after each clip.
- Repro: as FG-22 (case FG-23: A of 24 bases complemented, tube -17..-16 on anti-diagonal 65;
  case FG-23-loop: A of 25 bases complemented, B of 59, tube 7..8 on anti-diagonal 43, which
  FastGA never finishes; case FG-23-crash: A of 3 bases complemented, B of 2,978, diagonal -2869
  on anti-diagonal 2876); tests `align::wave::tests::fg23_stops_with_no_diagonals`,
  `fg23_loop_stops` and `fg23_crash_stops`.

### FG-24 A tube can start past a contig's end, where the waves read what earlier contigs left
- Where: FastGA.c:2427-2452 (align_contigs: each step's tube, diagonals dgmin..dgmax on
  anti-diagonal amid, is clipped at B's start, `dgmin = -amid`, but not at either contig's end);
  align.c:479 and 749 (forward_wave follows each diagonal until B gives a 4 or a mismatch, so a
  diagonal that starts past B's closing 4 never meets it; reverse_wave alike).
- Category: bug (reads outside the contig; for the longest contig, outside the buffer). Severity:
  low. *Confirmed* in FastGA's own runs (instrumented by `bench/fastga_calls.sh`, job 111824): 3 of
  5,521,123 local alignments start with part of the tube past a contig's end: by up to 20 bases
  past B's (napiself, A contig 72 against B contig 54), 11 past B's (bats, A 711 reversed against
  B 664) and 14 past A's (bats, A 1099 reversed against B 954); none in napi or pieris (counted
  on mmat's call logs, which equal FastGA's, job 116974).
- What happens: at a hit's last step amid is its highest anti-diagonal, and on that anti-diagonal
  the tube's lower diagonals lie at B positions up to half its width (64) beyond the top one's;
  near B's end they start past it (and the top ones past A's end). The waves read on into what
  FastGA's contig buffer holds there: it is as long as the longest contig, new for each thread,
  strand and part (0s, as the system gives memory this large to malloc), and never cleared, so past a contig's closing 4 lie the bases, 4 and
  padding of the last longer contig the thread loaded (A's complemented on the reverse strand),
  or 0s. B contigs come longest first for each A contig, so B's bytes there are those of the B
  contig before; A's are those of the A contig before in the thread's share, which depends on
  the thread count. On bytes unlike A those diagonals die at once, and in all three cases
  FastGA's answer is the same with 0s there (job 114951). Where they resemble A, align.c follows
  them: with 40 bytes matching A, it reports B 201..242 of a 200-base B; with all 64 bytes given
  matching A, it runs past them and never finishes.
- mmat now: `src/align/hits.rs` replays each search's buffers (`Buffer`): each sequence carries
  the 1,024 bytes FastGA's buffer would hold past its closing 4, from the contigs loaded before
  in the same search, then reads 4s. It reads what FastGA reads wherever the contigs loaded
  before are the same, which holds for B within each A contig in self comparisons (all of an A
  contig's pairs are in one search) but not always at the start of mmat's searches. On the four
  genome pairs its call lists equal FastGA's (job 114667).
- Recommendation: clip each step's tube to both contigs, as it is clipped at B's start.
- Repro: `bash bench/fastga_wave.sh FASTGA_SRC repro` (cases FG-24-zero, -rand, -diag20 and
  -diag40 of `tests/data/align/fastga_wave_fg.fa`: B is A's first 200 bases with 6 changed, the
  tube diagonals -30..30 on anti-diagonal 400, and B's buffer holds after its 4 0s, random
  bases, or bases matching A along diagonal -10 for 20 or 40 then random); test
  `align::wave::tests::fg24_reads_past_b_end`.

### FG-25 -pafx, -pafm and -psl count the differences from before Gap_Improver moves the gaps
- Where: ALNtoPAF.c:193-195 (Compute_Trace_PTS sets `path->diffs`, the differences of the
  stretches between trace points added up; Gap_Improver, align.c:5631, then moves gaps across trace
  points, which can remove differences, and leaves `path->diffs` as it was); ALNtoPAF.c:380-388
  (columns 10 and 11, dv:f: and df:i: from `path->diffs`); ALNtoPSL alike (its mismatches are
  `diffs` less the gap bases, its matches the rest).
- Category: quirk. Severity: low. *Confirmed* (FastGA's own lines, `tests/data/align/fastga_cigar.txt.gz`).
- What happens: in 112 of the fixtures' 1,885 alignments, df:i: is 1 to 4 more than the CIGAR's X,
  I and D (93 by 1, 15 by 2, 2 by 3, 2 by 4; 137 in all), so column 10 and PSL's matches are that
  many fewer than the CIGAR's `=`, and PSL's mismatches that many more than its X.
- mmat now: writes FastGA's numbers, and `GenomeAlignment::diffs` and `matches()` are FastGA's
  (documented); the CIGAR is the path's. `tests/align.rs` (`paths_match_fastga`) checks the 137.
- Recommendation: count the differences of the improved path (the CIGAR's X + I + D).

### FG-26 ALNtoPAF's path search can read bytes beyond what it loaded
- Where: align.c's Gap_Improver (align.c:5631) and Compute_Trace_PTS, on the sequences ALNtoPAF
  loads (ALNtoPAF.c:172-190): the A contig, and only the stretch of the B contig the alignment
  covers (`Get_Contig_Piece(gdb2,bcontig,bmin,bmax,...)`), each into a per-thread buffer that is
  reused and never cleared.
- Category: bug (reads outside the data). Severity: low. *Code*, and counted by mmat's port.
- What happens: a box of Gap_Improver spans several diagonals. Near an end of the alignment, on
  the diagonals other than the alignment's own, A's positions are still inside A's contig (all of
  it is loaded) but B's lie beyond the stretch loaded and its 4, so the snakes there (align.c:5557,
  which stop at a 4 or a mismatch) start past the 4 and compare whatever the thread's buffer held
  before: bytes of earlier alignments, which depend on FastGA's thread count and order. mmat
  models the bytes FastGA's buffers hold near the piece (malloc's size field before A, the 4s, the
  padding of the last 2-bit word) and counts the alignments that read beyond them: 1 of the
  fixtures' 1,885; on the genome pairs (job ids in PLAN.md) napi 35 of 578,204, pieris 17 of
  270,888, napiself 120 of 1,827,888 and bats 384 of 1,228,430. In every one the line is still
  FastGA's.
- mmat now: reads such bytes as matching nothing, counts them (`MMAT_TIMES=1` prints the count)
  and writes the line it finds. A line could differ from FastGA's where FastGA's stale bytes
  happen to match; none has.
- Recommendation: stop the boxes' waves at the 4s, as the forward and reverse waves stop.

---

## FastGA 1.5.1: masks

Found on 2026-12-14 while checking `mmat align`'s masks (pull request #2) against FastGA 1.5.1
(tag v1.5.1, 178afcb) on the test genomes and on two real soft-masked pairs: rapae v napi
(ilPieRapa1.1, ilPieNapi1.2) and the bats (V. murinus GCA_963924515.1, P. auritus GCA_963455305.1),
with `mmft dust` and windows as BED masks. Lines are FastGA v1.5.1's. FastGA was given masks the
only way that works (FG-27): `FAtoGDB`, `BEDtoANO`, `GIXmake '#MASK'`, then `FastGA -M` on the
`.gix` files. The scripts are `bench/masks_real.sh` and `bench/fastga15_paf.sh`.

### FG-27 FastGA ignores masks given with FASTA input
- Where: FastGA.c:4739-4775 and 4783-4819, where FastGA builds the `GIXmake` command it passes to
  `system()`: `sprintf(command+nchar," #%s",MF1[k])` at 4771 and 4815 (v1.5.2: 4798 and 4842).
- Category: bug. Severity: medium (masks silently not applied). *Confirmed* (test genomes).
- What happens: `FastGA -M a.fa.gz b.fa.gz` builds each index with no `#` argument, so `GIXmake`
  applies no lower-case mask, and `FastGA a.fa.gz '#a' b.fa.gz` puts ` #a` unquoted in the command
  line, where `/bin/sh` reads `#...` as a comment and drops it. Either way FastGA aligns as if
  unmasked, with no warning. Masks work only through indexes built beforehand.
- mmat now: applies `-M` and `#` masks to FASTA input (`mmat compat FastGA` documents the
  difference).
- Recommendation: pass `'#%s'` quoted, or call `GIXmake` with `execv` rather than a shell, and pass
  `#ROOT` when `-M` is given with FASTA input.

### FG-28 Masked GIXmake gives a different index at more than one thread
- Where: GIXmake.c:1007, 1087-1088, 1181 (`setup_thread_with_masks`), and 1820 (`short_GDB_fix`).
- Category: bug (a data race). Severity: medium (results depend on -T, and GIXmake's default is
  more than one thread). *Confirmed*.
- What happens: each thread writes the shared sentinel `MASK_ANO->masks[moff[ncntg]]` in place
  and does not restore it at the end of its part, so with `-T > 1` one thread's sentinel can cut
  another's mask interval short; `short_GDB_fix` also pads `ncontig` up to the thread count
  without extending `moff`. Through `GIXmake -T8` indexes, FastGA -M gives rapae v napi 268,974
  lines and 130,505,337 seeds against 262,180 and 124,641,183 through `-T1` indexes, and the bats
  993,610 against 993,265 lines. At `-T1` (where `lastm == nmasks` lies past every interval)
  FastGA and mmat give the same lines and seeds on both pairs.
- mmat now: matches FastGA with `GIXmake -T1` indexes, whatever its own thread count.
- Recommendation: give each thread its own copy of the sentinel, or restore it after each part.

### FG-29 ANOtoBED writes contig coordinates under scaffold names
- Where: ANOtoBED.c:138; `Read_ANO` has made the intervals contig-relative (ANO.c:487-488).
- Category: bug. Severity: low. *Confirmed* (test genomes).
- What happens: intervals after an N gap come out shifted by the contig's start in its scaffold.
  On the test genomes, `GIXmake '#a'` on the `.1ano` gives 71 lines and 27,351 seeds, and the same
  mask round-tripped through `ANOtoBED` and `BEDtoANO` gives 75 lines and 28,170 seeds.
- mmat now: not affected (reads BED, writes no masks).
- Fixed in FastGA 1.5.2 (`ANOtoBED` adds `ctg[c].sbeg`): its round trip gives the direct 71 lines
  and 27,351 seeds.

### FG-30 ANO_Union's heap takes the wrong child, and drops masking
- Where: ANO.c:661, `heapify` in `ANO_Union`: `if (hl->beg > hr->beg)` and then promotes `hl`.
- Category: bug. Severity: medium (masked bases left unmasked). *Confirmed*.
- What happens: the heap promotes the child with the larger start, so with three or more masks
  on one contig the union can take intervals out of order and lose some. On rapae v napi with
  `-M` plus dust and window masks, stock FastGA gives 253,910 lines and 120,420,922 seeds; with
  `<` in that line, 251,258 lines and 118,735,162 seeds, the same as mmat's (and on the bats, with
  FG-31 avoided too, 951,593 lines each).
- mmat now: takes the union FastGA means to (sorted, overlapping or touching intervals merged).
- Recommendation: `if (hl->beg < hr->beg)`.

### FG-31 A BED interval that crosses an N gap is masked only up to the gap
- Where: ANO.c:465-490, `Read_ANO`.
- Category: bug. Severity: low (masks across gaps are short). *Confirmed* (bats).
- What happens: each interval is put in the contig that holds its start, made relative to it,
  and never clipped or split, so the part beyond the gap, in the next contig, is not masked. On
  the bats with dust and window masks (38 windows across gaps), stock FastGA gives 1,108,380 lines
  and 1,195,385,658 seeds, mmat 1,108,116 and 1,195,133,322; with the gaps cut out of the BED
  (`bedtools subtract`), stock FastGA gives mmat's 1,108,116 lines.
- mmat now: clips each interval to every contig it covers, as `GIXmake` treats lower case.
- Recommendation: split intervals at contig boundaries in `Read_ANO`.

### FG-32 BEDtoANO's masks are refused when FASTA headers have descriptions
- Where: BEDtoANO.c:297-301 cuts each header at its first space in place (to look names up), and
  BEDtoANO.c:350 then writes those headers into the `.1ano`'s skeleton; `Read_ANO` (ANO.c:283)
  compares them with the genome's full headers (`Are_Skeletons_Equal`, GDB.c, by `strcmp`).
- Category: bug. Severity: medium (BED masks unusable on most assemblies). *Confirmed* (both real
  pairs, whose headers have descriptions).
- What happens: `GIXmake` stops with "GDB structures not equivalent". Headers of the name alone
  (`mmft seq -i`) avoid it.
- mmat now: not affected (names are the header's first word, as in BED).
- Recommendation: cut a copy of each header for the lookup, or write the skeleton first.
