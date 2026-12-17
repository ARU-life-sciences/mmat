# FastGA 1.2 code review for stage 3 (from a hit to a PAF line)

**Since 2026-12-17 this is the FastGA 1.2 record.** The findings still in FastGA 1.5.2 (all of
Part 1 but FG-13 and FG-17, which 1.3 and 1.5.2 fixed) are in `notes/fastga_review.md`, with 1.5.2's
source lines and an example run on 1.5.2 each; Part 2, the porting map, is still current for what
mmat ported.

A critical reading of FastGA v1.2 (module fastga/1.2-c1; the same source, unpacked under the
review session's scratchpad as `fastga/src12`) from the point where a seed chain becomes a "hit"
to the PAF line, to plan mmat's stage 3. It continues `fastga_review.md` (FG-01 to FG-04) in the
same format. Part 1 lists what is wrong or surprising; Part 2 is the porting map.

**Evidence tags.** *Confirmed* = seen in FastGA's output (the container's binaries) or in a build of
the v1.2 source with print statements added (`instr.patch`; its PAFs equal the container's,
sorted, on the fixtures). *Code* = from reading the source only. Source lines are v1.2's.

**Where the tests are.** `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench/s3/review/`:
`repro_s3.sh WORKDIR` regenerates every small input used below from fixed seeds and reruns the
container FastGA for FG-05 to FG-08, FG-12 and FG-13 (seconds; singularity needs its setuid
install, so not from inside a bubblewrap sandbox); `instr.patch` is the instrumented build (event
lines `EV ...` on stderr for slack-only alignments, exact duplicates with different diffs, fusions,
BOX_ELIM, traces over 255, start points outside the matrix, self straddles). Fixtures are
`tests/data/align/{a,b}.fa.gz`.

**Read closely:** FastGA.c (entwine, align_contigs, search_seeds, SORT_MAP, la_sort, la_merge,
pair_sort_search, main; merge_thread and reimport_thread only for the seed encoding), align.c
(New_Align_Spec, forward_wave, reverse_wave, Local_Alignment, Compress/Decompress, Complement_Seq,
Compute_Trace_PTS), alncode.c, ALNtoPAF.c, GDB.c (Get_Contig, New_Contig_Buffer, base counts),
gene_core.c (Uncompress_Read). **Skimmed or not read:** the inner DP of iter_np/middle_np (only
for -pafm/-pafx), Gap_Improver, Compute_Trace_MID/IRR, Find_Extension and the *_extend routines
(unused by FastGA), the Print routines, ONElib.c (except its temp files), GIXmake.c, MSDsort.c,
RSDsort.c (rmsd_sort), ALNtoPSL, ALNchain, ALNplot. The two wave routines were read for structure
and asymmetries, not proved correct line by line; the plan is to port them verbatim and fuzz.

---

# Part 1. Findings

## Medium

### FG-05 The documented -l and -i cut-offs are never applied: FastGA keeps alignments of 50 bp with up to 35% differences
- Where: FastGA.c:2205-2206 (`alnMin = ALIGN_MIN - 50; alnRate = ALIGN_RATE + .05;`), FastGA.c:2457
  (the only length/identity test); the stated cut-offs appear only inside `#ifdef DEBUG_ALIGN`
  (FastGA.c:2476). Defaults FastGA.c:3626-3629; `-i` FastGA.c:3670-3677.
- Category: quirk (a slack meant for an intermediate step; the final filter was never written).
  Severity: medium. *Confirmed.*
- What happens: an alignment is kept if `aepos-abpos >= ALIGN_MIN-50` and
  `(ALIGN_RATE+.05)*(aepos-abpos) >= diffs`: with the defaults, an A-span of 50 bp or more and
  diffs up to 0.35 of the A-span (not of the alignment length). Nothing later applies 100 bp or
  70%. a.fa.gz x b.fa.gz: 2 of 106 PAF lines have an A-span under 100; a.fa.gz with itself: 44 of
  512 lines under 100 and 7 with df over 0.3 of the A-span, e.g.
  `s2 60000 27984 28169 - s2 60000 27893 28040 135 166 255 dv:f:0.2703 df:i:61` (61 diffs over
  185 bp, 33%). Instrumented build: 3, 5, 71 and 77 alignments (a x b, b x a, a self, b self)
  passed only because of the slack, before duplicate removal.
- Implication for mmat: filter with `alnMin = ALIGN_MIN - 50` and the f64 expression
  `(ALIGN_RATE + 0.05) * rlen as f64 >= diffs as f64`, with ALIGN_RATE the literal 0.3 by default and
  `1.0 - i` when `-i` is given (they differ in the last bit). Offer the documented cut-offs only as
  an option.

### FG-06 Alignments depend on the length of the longest contig in each genome
- Where: FastGA.c:1897-1906 (forward `diag = BMXPOS + (i - j)`, complement
  `diag = MAXDAG - (i + j)`; `band = diag >> 6`), FastGA.c:4078-4099 (AMXPOS, BMXPOS = longest
  contig, MAXDAG = their sum), FastGA.c:2235-2600 (chains are made within pairs of adjacent
  64-diagonal buckets).
- Category: quirk. Severity: medium. *Confirmed.*
- What happens: bucket boundaries fall where `BMXPOS + a - b` (forward) or `MAXDAG - a - b`
  (complement) is a multiple of 64, so they move with the longest contig's length modulo 64. Seeds
  64-127 diagonals apart then share a bucket pair or not, which changes chains, tubes, which chains
  are blocked, and so the alignments. Test: a.fa.gz against b.fa.gz plus a poly-A contig of
  150,001, 150,016, 150,032 or 150,048 bp (poly-A gives no seeds: Total seeds = 32,777 every
  time): hits 121, 121, 121, 120, and the four sorted PAFs all differ, 14 to 18 changed lines
  among the other contigs relative to 150,001 (e.g. `dup 20000 10878 10964 - zB 150000 57291
  57377 ...` is reported with 150,001 but not with 150,032).
- Implication for mmat: the chain stage already reproduces this (its hit counts equal FastGA's);
  keep AMXPOS/BMXPOS/MAXDAG exactly as FastGA computes them. The poly-A contig is a cheap test
  family: it moves bucket boundaries without touching the seeds. A fix would anchor buckets at
  fixed diagonals.

### FG-07 In a self comparison, chains that touch or cross the main diagonal are never aligned
- Where: FastGA.c:2222-2225 (`self` = one genome, same contig, forward strand),
  FastGA.c:2437-2450 (dgmin > 0: border below; dgmax < 0: border above; otherwise
  `path->abpos = path->aepos = 0` and no alignment).
- Category: quirk (meant for the identity diagonal; it also drops real near-diagonal repeats).
  Severity: medium for self comparisons. *Confirmed.*
- What happens: a tube spans the lowest to highest diagonal of its chain's seeds. A tandem repeat
  of period p puts seeds on +-p, +-2p, ...; when +p and -p land in one bucket pair (p up to 127,
  depending on where the boundaries are, FG-06) they make one chain across diagonal 0 and nothing
  is aligned; the repeat is reported only if some other bucket pair holds a chain of it entirely on
  one side. Test: a 30-bp unit x 8 inside a 6.2-kb contig, plus a second contig that sets the
  longest length: at 20,000 bp (32 mod 64) the diagonal-30 pair (`tr 2998 3210 + tr 3028 3240`,
  212 bp, and its mirror) is missing and only the diagonal-60 pair (182 bp) is reported; at
  20,016, 20,032 and 20,048 bp the diagonal-30 pair is reported. FG-03's diagonal seeds always
  straddle, so they never give alignments themselves but can pull a nearby chain across 0.
- Implication for mmat: replicate exactly, testing the converted tube (after `dgmin = -amid`
  clipping). Local_Alignment's own self rule (`selfie`, align.c:1772-1790) is dead in FastGA,
  whose A and B buffers are always distinct (FastGA.c:2936-2937): do not port it.

### FG-08 The self straddle case reuses the previous alignment's end point and can block later chains
- Where: FastGA.c:2449 (only abpos and aepos are reset), FastGA.c:2501-2504
  (`eant = path->aepos + path->bepos`), FastGA.c:2526-2532 (`alow = eant`, then `alast = alow`),
  FastGA.c:2419 (`if (ahgh > alast)`: later chains of the triple are skipped);
  `Contig_Bundle _pair` (FastGA.c:2927) is on the stack and its path is never initialised.
- Category: bug (stale memory, uninitialised at first use). Severity: medium for self
  comparisons. *Confirmed* within a contig; *Code* for the uninitialised and cross-contig cases.
- What happens: for a straddling chain, eant is the bepos left by this thread's last
  Local_Alignment call. If that lies beyond alow, the loop stops there and alast takes it, and every
  later chain in the same bucket pair whose top anti-diagonal is at most that value is not aligned
  (it is still counted in "Total hits"). Test (`stQ`/`stC` in repro_s3.sh): one 120,032-bp contig
  (32 mod 64) with a 30-bp x 8 tandem at 2 kb (straddles) and an 80-bp x 3 tandem at 20 kb. Adding
  a 70-bp x 3 tandem at 100 kb removes the +80 line `X 20080 20246 + X 20000 20166` (its mirror
  stays, so the self PAF is no longer symmetric): the last call before the straddle was the 100-kb
  one, bepos about 100,140, above the 20-kb chain's top (about 40,500). Without the 100-kb tandem
  both lines are there. The instrumented fixture self runs had 24 straddles, 3 of them with the
  stale bepos beyond alow.
- Which call was last is fixed within one A contig and strand (B contigs in order, and within a
  pair diagonals ascending). Only when no Local_Alignment has run yet for this
  A contig in this search_seeds call does the value come from the previous A contig handled by the
  thread in this part (which depends on -T and the split of A contigs), or, for a thread's first,
  from uninitialised stack. Two-contig tests at -T1 to -T4 gave identical output: the mirror of a
  near-diagonal chain is usually aligned first.
- Implication for mmat: keep a "last path end" per (thread, part, strand) exactly as FastGA does
  within an A contig; for the "nothing yet" case pick a rule (0 never blocks) and list it as a
  possible divergence. The fix is to set eant = alow for a straddle.

## Low

### FG-09 Duplicate removal keeps the first-found copy, not the one with fewer differences
- Where: FastGA.c:2646-2654 (`if (op->diffs < wp->aepos)`), after the qsort by abpos only
  (FastGA.c:2627, ALIGN_SORT at 2154-2160).
- Category: bug (typo for `wp->diffs`). Severity: low. *Confirmed* (instrumented build).
- What happens: for two alignments with identical end points, o's diffs is compared with w's
  aepos, which is always true here (diffs <= 0.35 A-span < aepos), so w, the later one in the sort,
  is dropped. The container's glibc 2.35 implements qsort as a stable merge sort unless the array
  is too large for its memory limit (glibc's code, not tested), so "later" means found later. In the four fixture runs, 28 duplicate pairs had different diffs and the copy
  kept had more in 19 (e.g. kept 48, dropped 47); its trace is also the one used afterwards.
  FastGA's own runs on whole genomes (`bench/fastga_calls.sh`, job 166256) met two alignments with
  the same ends and different diffs 194,711 times: napi 31,103, pieris 21,382, napi with itself
  11,891, the bats 130,335.
- Implication for mmat: stable sort by abpos over alignments in discovery order (bucket pair,
  chain, call) and keep the first; df depends on it. Done (`src/align/dedup.rs`).

### FG-10 After BOX_ELIM removes o, the loop still compares o with later alignments
- Where: FastGA.c:2773-2778 (`o->flags |= ELIMINATED; continue;`; the first loop breaks in the same
  situation, FastGA.c:2653-2655); fusion FastGA.c:2716-2761, BOX_ELIM FastGA.c:2764-2779.
- Category: bug. Severity: low. *Confirmed* (FastGA's own runs, job 166256).
- What happens: an eliminated o can still fuse with a later w (w is dropped and o, which carries
  w's extent, is not written: both are lost) or drop w by BOX_ELIM. The instrumented build saw no
  fusion at all in 14 runs (fixtures, diverged blocks with and without divergent patches,
  inversions, a synthetic TE genome; about 2,700 output lines), no eliminated o dropping a w, and
  one eliminated o eliminated again. Whole genomes do reach both: FastGA's runs on napi, pieris,
  napi with itself and the bats (`bench/fastga_calls.sh`, job 166256) fused alignments 6,058 times
  (727, 2,501, 262, 2,568) and met FG-10 1,365 times (159, 34, 1,038, 134): 1,334 times an
  eliminated o was eliminated again (no harm), 25 times it dropped a later w, and 6 times it fused
  with one, losing both. Its lists before removal, through a Python port (`bench/dedup_fg10.py`) that leaves all 1,609 as
  FastGA does and then with a `break` there instead (job 169041), would keep 14 more alignments
  (6, 1, 3, 4) and 19,382 more bases of A, of 3,905,410 alignments left.
- Implication for mmat: replicate (continue, not break). Done (`src/align/dedup.rs`, tested on
  FastGA's own lists before removal: `tests/data/align/fastga_dedup.txt.gz`).

### FG-11 entwine interpolates partial trace intervals as if they were 100 bases long
- Where: FastGA.c:2010-2152; the tests `kpath->aepos >= ac` and `jpath->aepos >= ac`
  (FastGA.c:2087, 2094) are always true (ac < ae there), so their else branches are dead; first
  interval at FastGA.c:2037-2040.
- Category: quirk. Severity: low. *Confirmed* (it changes which alignments are left on FastGA's
  own lists).
- What happens: the b positions of the two paths at the start and end of their A overlap are
  interpolated with integer division by TSPACE even when the interval is a shorter last one, and
  when the overlap lies within one 100-bp panel the end interpolation starts from ac rather than
  kpath's abpos. Only `min` (do the paths cross?) is affected, which gates BOX_ELIM; `where` (the
  fusion point) is set only at exact trace points. BOX_ELIM is common (instrumented fixture runs:
  10, 19, 135, 204 eliminations; FastGA's runs on napi, pieris, napi with itself and the bats,
  13,044, 1,485, 41,704 and 17,201). Interpolating the end interval by its true length instead
  leaves the test genomes' alignments as they were but changes those left from FastGA's own lists
  of the four genome pairs (`tests/data/align/fastga_dedup.txt.gz`).
- Implication for mmat: port with the same integer arithmetic and branches. Done.

### FG-12 The order of PAF lines depends on -T
- Where: FastGA.c:3098-3110 (MAPARE: aread, abpos, then the thread's slot address),
  FastGA.c:2992-3027 (SORT_MAP within a thread: aread, abpos, bread, strand, position in file).
  The A contigs are split among threads separately for each part and strand (rmsd_sort ranges,
  FastGA.c:3508), so one A contig's records can sit in two thread files.
- Category: quirk. Severity: low. *Confirmed.*
- What happens: records with equal A contig and abpos from different thread files come out in
  thread order. a.fa.gz with itself: `s2 60000 36944 37026 + zA ...` and `s2 60000 36944 37034 -
  tel ...` swap between -T1 and -T2. Sorted PAFs were identical at -T1, 2, 4 and 8 (a x b and
  a self). ALNtoPAF keeps the .1aln order at any -T (ALNtoPAF.c:548-557, 614-631).
- Implication for mmat: compare sorted PAFs (with `LC_ALL=C sort`); no need to emulate the heap.

### FG-13 With no alignments FastGA fails and writes nothing
- Where: ALNtoPAF.c:125-129 (oneGoto to the first A object fails on an empty .1aln),
  FastGA.c:4288-4300.
- Category: bug. Severity: low (but the gate must allow for it). *Confirmed.*
- What happens: two unrelated random 50-kb sequences: "ALNtoPAF: Can't locate to object 1 in aln
  file" (once per ALNtoPAF thread), "FastGA: Call to ALNtoPAF failed", exit status 1, empty stdout.
- Implication for mmat: write an empty PAF and exit 0; the gate should read FastGA's exit 1 with
  this message as an empty PAF.

### FG-14 A self comparison is not symmetric
- Where: FastGA.c:2165-2888 (each mirrored seed pair is chained, aligned and deduplicated on its
  own, in its own buckets), align.c (trace points are taken on A only).
- Category: quirk. Severity: low. *Confirmed.*
- What happens: both (x, y) and (y, x) are reported, but they are found independently and differ:
  a.fa.gz with itself, 375 of 512 lines have an exact mirror (coordinates swapped, same strand and
  df); 59 of 367 '+' lines have no line with mirrored coordinates at all. b.fa.gz: 365 of 572, and
  128 of 492. FG-07 and FG-08 add to it.
- Implication for mmat: align both sides; never derive one from the other.

### FG-15 Trace values above 255 would wrap silently
- Where: FastGA.c:2458 (`Compress_TraceTo8(ovl,0)`, check off), align.c:3124-3142; alncode.c:158-194
  (Read_Aln_Trace stores int64 into uint8).
- Category: risk. Severity: low. *Code* (the instrumented build checked every recorded trace; none
  over 255).
- What happens: a b-advance or diff count over 255 within one 100-base A interval would be kept
  modulo 256, corrupting entwine and the diffs of a fused alignment. The wave band (70
  anti-diagonals) and suffix-positive trimming make it practically impossible (over 155 net extra B
  bases in 100 A bases).
- Implication for mmat: keep u8 semantics where FastGA stores them; assert in debug builds.

### FG-16 Anti-diagonals are 32-bit: contig pairs longer than 2^31 bases in total overflow
- Where: Path fields and Local_Alignment's `anti` are int (align.h:89-95, 232-233); the waves
  compute `c = (y << 1) + k` in int (align.c:496, 769, 1154, 1424); align_contigs passes its int64
  amid (FastGA.c:2439-2453); Get_Contig reads the int64 clen into int (GDB.c:1638), as does the
  AMXPOS loop (FastGA.c:4083).
- Category: risk. Severity: low for current targets, high for giant chromosomes. *Code.*
- What happens: a + b must fit in an int. Fine for 200-Mb contigs and 2-4 Gb genomes (any two
  contigs summing to under 2,147,483,648 bases), wrong once two chromosomes of about 1.07 Gb or more
  meet, and contigs of 2^31 bases or more cannot be loaded at all.
- Implication for mmat: use i64; there is no FastGA output to match in that range.

### FG-17 la_merge reads an uninitialised maximum trace length
- Where: FastGA.c:3331 (`TP tarm[NTHREADS]`, tmaxl never initialised), FastGA.c:3036-3037
  (la_sort returns before setting it for a thread without alignments), FastGA.c:3215-3216 and
  3226 (trace64 sized from it, NULL not checked).
- Category: bug. Severity: low. *Code.*
- What happens: a thread with no alignments adds stack garbage to the maximum; a huge value would
  make the allocation fail and the first trace write go through NULL. Never seen.
- Implication for mmat: none for output.

### FG-18 Helper programs and temporary files outside -P
- Where: FastGA.c:3870-3880 and 4278-4284 (FAtoGDB, GIXmake and ALNtoPAF run through `system()` and
  $PATH), ONElib.c:311 and 397 (schema files at `/tmp/OneSchema.PID` and
  `/tmp/OneTextSchema-PID.schema`, whatever -P or TMPDIR say).
- Category: quirk. Severity: low. *Confirmed* (a build of the v1.2 source stopped with "failed to
  open temporary file /tmp/OneTextSchema-9.schema" where /tmp was read-only; instr.patch uses
  TMPDIR). In the container /tmp is the node's.
- Implication for mmat: when timing FastGA, the PAF step is a second process (`ALNtoPAF -T`) that
  re-reads both genomes from the FASTA paths stored in the .1aln; it belongs to FastGA's wall time.

### FG-19 The scoring depends on genome A's base composition only
- Where: FastGA.c:2952 (`New_Align_Spec(1.-ALIGN_RATE,100,gdb1->freq,0)`), align.c:222-268,
  frequencies as float (GDB.c:1002-1005).
- Category: quirk. Severity: low. *Code.*
- What happens: m = f(A)+f(T), summed as floats and folded to 1-m above 0.5, picks a bias bin
  `(int)((m+.025)*20-1)` that changes at minor-base fractions .325, .375, .425 and .475 (bins 5-9;
  below .2 it is forced to 3 with a warning). The bin sets ave_path and the match score of the trim
  tables (table in Part 2). A x B and B x A can score differently, and a genome within float
  rounding of a boundary needs FastGA's exact f32 frequencies.
- Implication for mmat: compute freq as f32 from the same counts (FG-04 letters as a), sum in f32,
  then the f64 expressions in FastGA's order.

### FG-20 Slips with no effect on output
- *Code.* reverse_wave's B trace stores `b-a` where `d-e` is meant when the forward part was empty
  (align.c:1670-1671); FastGA never uses the B path (the value Local_Alignment returns is ignored,
  FastGA.c:2439-2453), so do not port the B path at all. FastGA.c:4184 checks `C_Units[j].file`
  instead of `[k]`. `-T0` is accepted (FastGA.c:3712). FastGA.c's three Compute_Trace_PTS calls are
  under DEBUG_ALIGN or after a `continue` (FastGA.c:2486, 2814, 2831): FastGA never computes exact
  alignments itself.

---

# Part 2. Porting map for stage 3

## 2.1 From a hit to a PAF line

0. **Thread and part setup** (search_seeds, FastGA.c:2908-2990). Each thread takes a range of A
   contigs for one part and one strand; parts run forward first, then complement
   (FastGA.c:3444-3529), with a barrier after each. Per call: one A and one B buffer of maxctg+4
   bytes, a sentinel 4 before and after the loaded sequence (GDB.c:1594-1603, 1679, 1709;
   gene_core.c:305); a Work_Data; the Align_Spec; for the complement pass `ovl.flags = COMP_FLAG`
   and `align.flags = ACOMP_FLAG`; `ovl.aread = ovl.bread = -1` (sequence cache). `ovl.path` is not
   initialised (FG-08).
1. **Per (A contig, B contig, strand)** (align_contigs, FastGA.c:2165-2888). `ctg = Perm[...]`;
   return if either contig has `boff < 0` (the length-KMER fakes that short_GDB_fix adds when there
   are fewer contigs than threads, FastGA.c:3589-3608); alnMin, alnRate (FG-05); `self` (FG-07);
   `doffset = alen - MAXDAG`, `aoffset = alen - AMXPOS`.
2. **Bucket pairs and chains** (FastGA.c:2235-2600): already in mmat (`src/align/chain.rs`). A hit
   is a chain with `cov >= CHAIN_MIN && (mix != 1 || new)` (FastGA.c:2349); "Total hits" counts it
   there, before the blocking test. The aligner needs from it: cdiag, dgmin and dgmax (0-127 within
   the pair), alow (lowest seed anti-diagonal), ahgh (highest anti + 2 lcp), and the bucket pair's
   running `alast` (-1 at the start of each pair, FastGA.c:2279). Finding chains does not depend
   on alignments, but whether a hit is aligned does (alast), so within a bucket pair the aligner
   must run in chain order (increasing anti-diagonal).
3. **Sequences** (FastGA.c:2371-2389): A numeric, complemented in place (Complement_Seq,
   align.c:3314-3331; sentinels untouched) for the complement pass; B forward. Cached by contig id.
4. **Tube to alignment space** (FastGA.c:2397-2410): `dg += cdiag << 6`; complement:
   `dg += alen - MAXDAG`, `alow, ahgh += alen - AMXPOS`, which gives diagonal a'-b and
   anti-diagonal a'+b on the complemented A (a' = alen - ipost, b = jpost); forward: `dg -= BMXPOS`
   (diagonal a-b, anti-diagonal a+b).
5. **Blocking and stepping** (FastGA.c:2419-2532):
   ```
   if ahgh > alast:
       alow = max(alow, alast); ahgh -= 128
       do:
           amid = alow + 128
           if amid > ahgh: amid = ahgh
                           if amid + dgmin < 0: dgmin = -amid; if dgmin > dgmax: break
           self:  dgmin > 0  -> LA(dgmin, dgmax, amid, lbord = dgmin-1, hbord = -1)
                  dgmax < 0  -> LA(dgmin, dgmax, amid, -1, -(dgmax+1))
                  otherwise  -> abpos = aepos = 0, rest of the path stale (FG-07, FG-08)
           else:  LA(dgmin, dgmax, amid, -1, -1)
           rlen = aepos - abpos
           if rlen >= alnMin and alnRate*rlen >= diffs: trace to u8, append to the pair's list
           eant = comp ? (alen+blen) - (abpos+bbpos) : aepos + bepos
           alow = (eant <= alow) ? amid : eant
       while alow < ahgh
       alast = alow
   ```
   The complement eant looks wrong but is right: Local_Alignment returns complement paths flipped
   to A forward / B reverse-complement coordinates (step 6), and `mlen - (abpos+bbpos)` is the end
   anti-diagonal in the complemented-A space of alow. The `dgmin = -amid` change persists for the
   rest of that chain. The geometry keeps every start point inside the matrix (the 128 offset and
   the 127-diagonal tube width; *Code*, worked through for the forward strand); the instrumented
   build never saw one outside on either strand.
6. **Local_Alignment** (align.c:1727-1953):
   - band storage for at least 10,000 diagonals; trace storage 4 maxtp u16 with
     `maxtp = 2*(max(alen,blen)/100 + 2)`;
   - `while (((anti-hgh) >> 1) < 0) hgh -= 1` (b >= 0); minp/maxp from lbord/hbord (plus or minus
     INT32_MAX when negative; ignore `selfie`, FG-07);
   - complement pass: `aoff = alen % 100` so that trace points land on multiples of 100 in
     forward-A coordinates after the flip; boff = 0;
   - forward_wave over diagonals low..hgh on anti-diagonal anti gives the end point, diffs and the
     forward trace, and sets `low` to the start diagonal of the best path (align.c:1009);
   - reverse_wave from the single point (anti, low) gives the start point, prepends its trace and
     adds its diffs;
   - `fshort = (aepos+bepos) - anti < 45`, `rshort = anti - (abpos+bbpos) < 45` (DUB_TRIM): both
     short gives an empty path at the midpoint; fshort only reruns forward_wave from
     (abpos, bbpos) (trace restarts, diffs = forward only); rshort only sets diffs = 0 and reruns
     reverse_wave from (aepos, bepos);
   - complement: coordinates flipped (`abpos = alen - aepos'`, `bbpos = blen - bepos'`, ...) and the
     (diff, b-advance) pairs reversed (align.c:1858-1882).
   - The waves (forward align.c:353-1012, reverse 1015-1724): furthest-reaching O(nd) waves over a
     band of diagonals. Per diagonal: V (anti-diagonal of the furthest point), M (matches among the
     last 60 columns), T (u64 column history; bit 60 is the column leaving), HA/HB (heads of the A
     and B trace-point chains of Pebbles {ptr, diag, diff, mark}), NA/NB (next A/B trace point). A
     snake stops at a mismatch or a sentinel 4 (which clears `more` and clips the band). After each
     wave, diagonals more than WAVE_LAG (70) behind the best are dropped from the ends; the loop
     stops when the band is empty, `more` is 0, or the last trim point lags the best by more than
     TRIM_MLAG (250). A point becomes the trim tip only if M >= ave_path and its last 30 columns are
     suffix-positive by the two 15-bit table lookups (align.c:822-833). The end is the trim tip;
     REACH = 0, so the `more*` bookkeeping is unused. The A trace holds (diffs since the previous
     A trace point, b advance) per crossed multiple of 100, with the first and last partial
     intervals handled at align.c:945-955 and 1587-1628. Array recentring and reallocation do not
     affect results.
7. **Record** (FastGA.c:2457-2475): the Overlap record and the u8 trace are appended to the
   thread's temporary file in discovery order.
8. **Per-pair duplicate removal** (FastGA.c:2601-2880), within one (A contig, B contig, strand):
   - stable sort by abpos (FastGA.c:2627);
   - loop 1 (FastGA.c:2633-2681), j from last to first, k = j+1 while the A intervals overlap,
     skipping eliminated w: identical end points: drop w (FG-09); same start: drop the one with the
     smaller aepos (equal aepos: drop o); same end: drop the one with the larger abpos (equal: drop
     o); dropping o ends the k loop;
   - loop 2 (FastGA.c:2685-2840), j from last to first, skipping eliminated o; k = j+1 while the A
     intervals overlap, skipping eliminated w and disjoint B intervals: entwine (FG-11) gives
     `where` (the last multiple of 100 at which both paths have the same b) and `min` (closest
     signed approach, 0 if they meet or cross). `where >= 0`: fuse, o keeps its intervals up to
     where and takes w's from there, o's end becomes w's, diffs = sum of the u8 interval diffs, w
     dropped. Else if `min != 0`, BOX_ELIM with BOX_FUZZ 10: if o's A-span + 10 >= w's, drop w when
     `w.aepos <= o.aepos+10`, `w.bbpos >= o.bbpos-10`, `w.bepos <= o.bepos+10`; otherwise drop o when
     it lies inside w +-10 at all four ends, and carry on (FG-10);
   - survivors go, in abpos order, to the thread's output file; counters nlas (all recorded), nliv
     (survivors) and ncov (sum of A-spans).
9. **la_sort** per thread (FastGA.c:3029-3092): sort by aread, abpos, bread, strand, file position.
10. **la_merge** (FastGA.c:3183-3323): heap merge of the thread files by aread, abpos, thread;
    removes nothing. Writes the .1aln (alncode.c:256-283): `t 100`, then per alignment
    `A aread abpos aepos bread bbpos bepos`, `R` for the complement, `D diffs`, `T` b-advances, `X`
    diffs per interval. Contig indices are GDB contig numbers; coordinates are contig-local, B on
    the reverse complement for R.
11. **ALNtoPAF** (run as `ALNtoPAF -T<threads> <tmp>.1aln`, FastGA.c:4278-4302; gen_paf,
    ALNtoPAF.c:69-421) reads both genomes again (only names, lengths and contig offsets are needed
    for the default PAF) and prints the columns of 2.3. Without -pafm/-pafx the trace is read and
    ignored.

## 2.2 Constants

| Name | Value | Where | Role |
|---|---|---|---|
| TSPACE | 100 | FastGA.c:47; literal 100 at FastGA.c:2952 | trace spacing on A |
| BUCK_SHIFT / BUCK_WIDTH | 6 / 64 | FastGA.c:53-54 | diagonal bucket |
| BUCK_ANTI | 128 | FastGA.c:55 | `ahgh -= 128`, `amid = alow + 128` |
| BOX_FUZZ | 10 | FastGA.c:56 | BOX_ELIM tolerance |
| FREQ (-f) | 10 | FastGA.c:3625 | seed frequency cap |
| CHAIN_BREAK (-s) | 2000 anti-diagonals (-s 1000 x 2) | FastGA.c:3626, 3704-3707 | chain gap |
| CHAIN_MIN (-c) | 170 anti-diagonals (-c 85 x 2) | FastGA.c:3627, 3663-3666 | hit threshold |
| ALIGN_MIN (-l) | 100, applied as alnMin = 50 | FastGA.c:3628, 2205 | FG-05 |
| ALIGN_RATE (-i) | 0.3 (= 1 - i), applied as alnRate = 0.35 | FastGA.c:3629, 3670-3677, 2206 | FG-05 |
| ave_corr | 1 - ALIGN_RATE = 0.7 | FastGA.c:2952 | Align_Spec |
| reach | 0 | FastGA.c:2952 | REACH off |
| AMXPOS, BMXPOS | longest A, B contig (BMXPOS = AMXPOS for one genome) | FastGA.c:4078-4097 | bucket origin (FG-06) |
| MAXDAG | AMXPOS + BMXPOS | FastGA.c:4099 | complement origin |
| DBYTE | bytes to hold MAXDAG | FastGA.c:4100-4105 | seed record width |
| doffset, aoffset | alen - MAXDAG, alen - AMXPOS | FastGA.c:2227-2228 | complement tube shift |
| TRIM_LEN / DUB_TRIM | 15 / 45 | align.c:162, 166 | trim window; fshort/rshort |
| PATH_LEN, PATH_TOP, PATH_INT | 60, 1<<60, (1<<60)-1 | align.c:168, 172-173 | column history |
| TRIM_MASK | 0x7fff | align.c:174 | 15-bit table index |
| TRIM_MLAG / WAVE_LAG | 250 / 70 | align.c:175-176 | wave stop / band trim |
| Bias_Factor | .690 x4, .780, .850, .900, .933, .966, 1.000 | align.c:178-179 | by bias bin |
| FRACTION | 1000 | align.c:198 | score scale |
| VectorEl | 32 bytes per diagonal | align.c:351 | band storage |
| TRACE_XOVR | 125 | align.h:22 | spacing <= 125: u8 traces |
| COMP_FLAG / ACOMP_FLAG | 0x1 / 0x2 | align.h:127-128 | strand flags |
| ELIMINATED / OWNS_MEMORY / RESET_FLAGS | 0x4 / 0x8 / 0x3 | FastGA.c:2629-2631 | dedup flags |
| MEMORY | 4000 (MB) | FastGA.c:3094 | la_merge buffers |
| mapq | 255 | ALNtoPAF.c:409 | PAF column 12 |
| GREEDIEST | 0 | align.h:254 | -pafm/-pafx only |

The Align_Spec for the default ave_corr 0.7 (gcc, FastGA's expressions; `-i .7` gives the same
integers):

| bias bin (minor-base fraction) | Bias_Factor | ave_path | mscore | dscore |
|---|---|---|---|---|
| 9 (.475-.5) | 1.000 | 42 | 300 | 700 |
| 8 (.425-.475) | .966 | 42 | 289 | 711 |
| 7 (.375-.425) | .933 | 43 | 279 | 721 |
| 6 (.325-.375) | .900 | 43 | 270 | 730 |
| 5 (.275-.325) | .850 | 44 | 255 | 745 |
| 4 (.225-.275) | .780 | 45 | 234 | 766 |
| 3 (.2-.225, or < .2) | .690 | 47 | 207 | 793 |

`ave_path = (int)(60*(1 - BF*(1-ave_corr)))`, `mscore = (int)(1000*BF*(1-ave_corr))`,
`dscore = 1000 - mscore`; TABLE and SCORE come from set_table over all 2^15 patterns
(align.c:207-220).

## 2.3 PAF columns (default -paf)

ALNtoPAF.c:143-172 and 401-415. L_a = aepos - abpos, L_b = bepos - bbpos (contig coordinates from
the .1aln; for R, B coordinates are on the reverse complement of the B contig).

1. A scaffold name: the header up to its first whitespace (ALNtoPAF.c:525-545; two headers equal
   up to whitespace print the same name).
2. A scaffold length (slen, including N gaps).
3. sbeg_A + abpos; 4. sbeg_A + aepos (sbeg = the contig's start in its scaffold).
5. `-` if R, else `+`.
6. B scaffold name; 7. B scaffold length.
8. and 9. `+`: sbeg_B + bbpos, sbeg_B + bepos. `-`: (sbeg_B + clen_B) - bepos,
   (sbeg_B + clen_B) - bbpos.
10. Residue matches: `(L_a + L_b - diffs) / 2`, integer division (an estimate; ALNtoPAF says so).
11. Block length: `(L_a + L_b) / 2`, integer division.
12. `255`.
13. `dv:f:` `%.04f` of `(L_a - col10) / L_a` in double. Rust's `{:.4}` prints the same digits as
    glibc, exact ties included (1/32 -> 0.0312, 3/32 -> 0.0938, 1/64 -> 0.0156, 7/32 -> 0.2188;
    checked with rustc 1.100 against gcc 11 / glibc 2.35).
14. `df:i:` diffs: Local_Alignment's, or the sum of the u8 interval diffs after a fusion.

No other tags. mmat writes these lines (`src/align/paf.rs`), equal to ALNtoPAF's on FastGA's own
.1aln for the test genomes and four genome pairs (`bench/fastga_paf.sh`, job 174132).
With -pafm or -pafx (not the gate): Compute_Trace_PTS (align.c:5170-5280, iter_np
between trace points, mode GREEDIEST) and Gap_Improver per line; df becomes the recomputed diffs,
columns 10 and 11 become exact (block = L_a + deletions) and a cg:Z tag is added, reversed for `-`.

## 2.4 Order of the output and ties

The .1aln, and so the PAF, is ordered by A contig number (GDB order, which is FASTA order), then
abpos; within one thread's file then B contig number, strand (`+` first) and write order; between
thread files by thread number (FG-12). Write order inside one (A, B, strand) is the dedup's abpos
order, ties in discovery order. Since the gate sorts the PAF, mmat can sort by
(A contig, abpos, B contig, strand, discovery) or just sort lines. No step removes alignments
across contig pairs or strands: la_merge only merges.

## 2.5 What is deterministic

- Fixed for given inputs and parameters: everything inside one (A contig, B contig, strand),
  except that in a self comparison FG-08 carries an end point over from earlier pairs of the same
  A contig (still fixed) or, when there is none, from another A contig (depends on -T) or from
  uninitialised memory.
- Depends on the whole genomes, not just the pair: the bucket origins (FG-06), the adaptive seeds,
  the Align_Spec (A's composition, FG-19).
- Depends on -T: the line order (FG-12), the self seed count (FG-02), and the rare FG-08 case.
  Content was identical at -T1, 2, 4 and 8 on the fixtures.
- Depends on which hit found an alignment first: which of two identical alignments survives, and
  so its df and trace (FG-09); fusion and BOX_ELIM outcomes (both loops run from the last abpos to
  the first); `alast` blocking (an earlier chain's alignment end can skip a later chain in the same
  bucket pair); FG-08's stale end point.
- Floating point: `alnRate*rlen`, dv and the Align_Spec casts are f64 (frequencies f32). The
  Makefile builds with gcc -O3 and no -march, so SSE2 without FMA contraction: Rust f64 in the same
  operation order gives the same values (*Code*: the container's build flags were not checked).

## 2.6 What to port first, and how to test each piece

1. **Align_Spec** (align.c:222-268) from f32 base frequencies: compare bias, ave_path, mscore,
   dscore and all 2 x 32,768 TABLE/SCORE entries against a small C driver that links align.c.
2. **Local_Alignment** with both waves, the short-path reruns, the complement flip and the
   sentinels. Differential fuzzing against unmodified align.c through a C driver (or the cc crate
   in a test-only build): random and planted pairs at 0-35% divergence with indels, tubes of width
   1-128, odd and even anti-diagonals, lbord/hbord borders, complemented A (aoff), alignments that
   run into either end of either sequence, low-complexity sequence, alignments of several Mb (band
   recentring). Compare abpos, aepos, bbpos, bepos, diffs and the u16 trace exactly. This is most of
   the risk; run it as an LSF array with the `testing` skill's fuzz template.
3. **The hit loop** (step 5): tube conversion, `amid` stepping, alast blocking, the slack filter,
   eant, and FG-07/FG-08. Test against a call log: extend instr.patch to print every
   Local_Alignment call (pair, strand, dgmin, dgmax, amid, lbord, hbord) with its result and whether
   it was recorded, have mmat print the same behind a debug variable, and compare per (A, B,
   strand) in order. FastGA's `-v` line then checks it in bulk: "N aln's" is nlas (recorded
   before dedup). Fixtures: a x b gives 121 hits, 129 aln's; a with itself 711 and 837.
4. **Duplicate removal** (step 8) with entwine, fusion and BOX_ELIM: dump FastGA's per-pair lists
   before and after dedup (instrumented build, with u8 traces) and run mmat's dedup on FastGA's own
   input lists as a unit test, which also covers fusion and FG-10 that generated data does not
   reach. In bulk: "M non-redundant aln's of ave len X" in `-v` (M = PAF lines; X = sum of A-spans /
   M, integer). Fixtures: a x b 106 and 1465; a with itself 512 and 812.
5. **PAF writer** (2.3) from (contig ids, strand, path, diffs) and the scaffold map: compare with
   ALNtoPAF on FastGA's own .1aln (`FastGA -1:x.1aln ...`; `ONEview x.1aln` prints its A/R/D/T/X
   lines as text, which also makes a record-level comparison for steps 3-4).
6. **End to end**: sorted PAF byte-identical on the fixtures (a x b, b x a, each with itself, at
   -T1, 2, 4), the repro_s3.sh inputs (FG-05 to FG-08 and the empty case FG-13), then the real
   genome pairs; then wall time against FastGA including its ALNtoPAF step (FG-18).

For speed: FastGA's search phase is split into 2 x NPARTS rounds with a barrier after each (the
slowest thread decides), the dedup is quadratic in the overlap depth of a contig pair, la_merge is
single-threaded and writes a compressed .1aln, and the PAF comes from a second process that parses
both FASTAs again. Every (A, B, strand) is independent apart from FG-08, so mmat can schedule
pairs freely and write the PAF directly.
