# Changelog

## Unreleased

`mmat search` searches each query as if it were alone, as blastn does a file of one query, so a
query's hits no longer depend on the queries next to it in the file; `--one-batch` gives the
output of 0.4.0.

- blastn searches a file's queries in batches, joined end to end, and a query's hits can depend on
  its neighbours in the batch: the approximate first pass of an ungapped extension (blastn,
  megablast) reads on past the query's end into the next query, a pair of words can span two
  queries (dc-megablast), megablast's lookup words (8, 11 or 12 letters) are chosen for the
  batch's length, and blastn-short's gapped X-drop comes from the smallest λ of the batch's
  strands. mmat 0.4.0 searched all the queries as one batch. Now each query is searched as blastn
  searches it alone: on 2,000 1-kb pieces, 2,000 consecutive 100-bp tiles and 200 queries of 1 to
  200 kb, 13 of 16,600 searches of a query change (16 lines lost and 3 gained of 34.2 million, all
  with blastn or megablast; no best hit changes), and 183 searches compared with blastn run on one
  query, those 13 among them, give blastn's output. In 960 fuzzing cases the output is 0.4.0's
  run on each query alone.
- dc-megablast scores a paired word hit's ungapped extension four letters at a time first, as
  BLAST does, and drops it there if that falls below the reduced cutoff. mmat extended them exactly
  only, which gave 3 alignments of the 200 long queries that blastn lacks (m087, m090, m098; one
  line each); they are gone.
- DUST is now blastn's own (NCBI's symdust, ported step for step) rather than sdust: it restarts
  its scan after a run of one letter and at a query's end, so it can mask a query's last window
  further, and it reads N as a pseudo-random base, as blastn does. Its masks equal dustmasker
  2.16.0's on 114,320 test sequences. sdust left 6 letters of a low-complexity tail unmasked where
  blastn masks them, and mmat reported a 40-letter hit there that blastn does not. blastn merges a
  newly found interval with only the last one, so one found on a restart pass that starts before
  the last loses its front (blastn-rs's BLAST bug 1.2); masking every interval whole changed no
  mask on those 114,320 sequences, so mmat keeps blastn's merge.
- E-values and cutoffs use the effective search space in 128 bits: BLAST's 64 bits wrap past
  9.2e18 (a 1e12-letter database and a 10-Mb query), and every e-value becomes 0.
- megablast picks its lookup word (8, 11 or 12 letters) for each query, and checks the 4 letters
  on each side of a lookup word before extending it, so it is a little faster than 0.4.0 and
  uses less memory (the 2,000 pieces: 19.5 s against 20.1 s, 533 against 594 MB).
- `--max-target-seqs` keeps the genome sequences blastn keeps: blastn ranks a query's sequences
  by their preliminary alignments, before the traceback, and traces only the best
  (`-max_target_seqs` + 50 of them, or twice as many if fewer: 550 for the default 500), then
  writes the best `-max_target_seqs` of those. mmat traced every sequence and wrote the best,
  which differed from blastn where a query hits more than 550 sequences and one ranked lower
  before the traceback than after it. On the 2,000 pieces against P. napi cut into 319,300
  sequences, 284 queries differed with megablast and 459 with dc-megablast; now all are
  byte-identical to blastn, at the default and at 1, 5, 50 and 2,000 (megablast) and 50
  (dc-megablast), and the sequences left out are not traced: dc-megablast there takes 72 s
  against 228 s (8 threads, one node), in the same memory (1.14 GB against 1.11 GB).
- `search --one-batch` (`SearchOptions::one_batch`) searches the queries as one batch, as 0.4.0
  did: blastn's output for a file it searches in one batch.
- `search` takes the queries in batches of at most 2,000,000 letters (`--batch-letters`,
  `SearchOptions::batch_letters`) and scans the genome once per batch, so memory no longer grows
  with the number of queries; the output is the same at any size. 100,000 simulated 150-bp reads
  with megablast took 9.7 GB in one batch and 1.8 GB in batches of 2,000,000 letters (399 s against
  536 s). The 2,000 1-kb pieces stay one batch; in 4 batches they took 25.5 s against 26.7 s with
  megablast, and 676 s against 582 to 627 s (two runs) with blastn's task.
- `align`: loading a contig clears only memory not used before (output unchanged).
- `net` cuts an alignment into the stretches left free by better chains in one walk along its
  path; it read the path from its start for each stretch, which is quadratic where a long
  alignment is cut into many. The sponge ohVazPour4's hap1 against hap2 took 38 s against 774 s,
  and the birch haplotypes' mmat PAF 17.5 s against 34 s, with the same output (found by mmhap).

## 0.4.0 (Tetrodontium)

`mmat net` and `mmat align --one-to-one`: the one-to-one alignments of two haplotypes, for
haplotype comparison (mmhap), with `paftools.js call`'s rule as an option. The output of the other
commands does not change.

- `mmat net` and `mmat align --one-to-one` keep the one-to-one (allelic) alignments of two
  genomes, as UCSC's chainNet chooses them: alignments are joined into chains, chains are taken
  best first, and each alignment is kept where none of its bases, on either genome, is in one kept
  before, cut to the stretches that are not; a chain inside a better chain's span is kept only if
  it is syntenic with it (UCSC's `netFilter -syn`). So of a segmental duplication only the copy
  that chains with its flanks is kept, and a transposon only one haplotype has is not paired with
  an unrelated one only the other has. `mmat net` reads a PAF with paths (`cg:Z:` of `=` and `X`, or
  `cs:Z:`, from mmat, FastGA or minimap2) and writes the records kept, tagged `nt:A:` (kept whole,
  in part, or with `--all` dropped), `nc:i:` (the chain's rank) and `ns:i:` (its score), with each
  genome's bases kept as BED (`--query-bed`, `--target-bed`). `mmat net --paftools` applies
  `paftools.js call`'s rule instead: the target's bases covered by exactly one alignment of 10 kb or
  more, counted where it is 50 kb or more (`-l`, `-L`, `-q` as its own).
- Library: `mmat::net` (`net`, `paftools`, `piece_record`, `Fate`), `paf::Record::alignment` (the path from
  `cg:Z:` or `cs:Z:`), `Display` for `paf::Record`, and `Alignment::path`, the path without the
  genomes (`Option`, `Some` for every alignment so far).
- `notes/fastga_review.md` now lists only the FastGA bugs that FastGA 1.5.2 still has (25 of
  them), each with an example run on FastGA 1.5.2: small ones from `notes/fastga_bugs.sh`,
  whole-genome ones from `bench/fastga_bugs_real.sh`. Two are new: GIXmake crashes on long poly-A
  runs (FG-33), and FastGA's cleanup after a failed helper never runs (FG-34).
  `notes/fastga_repros.md` has a self-contained repro of each, with its output from FastGA 1.5.2,
  in place of FastGA 1.2's.

## 0.3.0 (Chlaenandra)

FastGA 1.5.2's alignments with FastGA's bugs fixed, by default; `--fastga 1.5.2` gives FastGA
1.5.2's own. Also FastGA 1.5's masks, `cs:Z:` tags and `-l`, `-i` and `-S` (pull request #2,
xiekunwhy). The default output changes, and `--fastga 1.2` is gone (0.2.1 gives FastGA 1.2's).

- `mmat align` writes FastGA 1.5.2's alignments with the FastGA bugs that touch its output fixed,
  each with a test named after it (`tests/fixes.rs`) and its effect on three genome pairs measured
  and explained (`notes/fastga_fixes.md`; the numbers are those of `notes/fastga_review.md` and
  `notes/fastga_code_review.md`): the `-l` and `-i` cut-offs applied as documented, on the mean of
  the two spans (FG-05); of two alignments with the same ends, the one with fewer differences kept
  (FG-09); bands at fixed diagonals whatever the longest contigs (FG-06); a genome against itself
  searched once per pair of positions, inside both contigs, and written with each alignment's
  mirror image, so that its PAF is symmetric (FG-07, FG-08, FG-14, FG-22, FG-24); alignments boxed
  in no longer compared, and partial trace intervals measured by their length (FG-10, FG-11); trace
  values over 255 kept (FG-15); 64-bit positions, and 64-bit waves for contig pairs whose
  anti-diagonals pass 2^31, as two contigs of 1.07 Gb do (FG-16); letters other than a, c, g, t and
  n split contigs as n does (FG-04); the scoring's base frequencies from both genomes (FG-19); and
  the self seed count halved once (FG-02). `--fastga 1.5.2` (`AlignOptions::fastga`) turns them off.
  On _P. rapae_ against _P. napi_ the default writes 288,103 lines where FastGA 1.5.2 writes 301,629
  (35,868 of FastGA's lines are not among them, 22,342 of the default's not among FastGA's); _P.
  napi_ against itself 1,380,315 (1,365,573; 154,004 and 168,746); two bats 1,169,508 (1,188,088;
  96,475 and 77,895). With CIGARs (`-F pafx`) at 8 threads, 24, 37 and 145 s against FastGA
  1.5.2's 89, 101 and 404 s. Its peak memory is FastGA's, give or take a quarter (0.83 to 0.89 GB on
  the butterflies against 0.71, 0.85 to 0.87 GB on napi with itself against 1.17, 3.3 GB on the bats
  against 3.4).
- `--memory` documented for big genome pairs (README, `--help`): on a bat's two haplotypes
  (3.81 Gb) the default budget chains the longest chromosomes' seeds one bucket at a time;
  `--memory 2G` took 160 to 165 s against 203 to 239 s, with a peak of 5.5 GB against 4.1 GB
  (FastGA 1.5.2: 521 s, 4.5 GB). The default stays a quarter of a byte per base.
- `--fastga 1.5.2` gives FastGA 1.5.2's alignments exactly: on _P. rapae_ against _P. napi_ and on
  the bats, with `-M`, the same 262,180 and 993,265 `-pafx` lines as FastGA 1.5.2 once sorted, and
  on the test genomes and on the whole of those two pairs and _P. napi_ with itself the same hits,
  local alignments and removals of duplicates as an instrumented FastGA 1.5.2, call by call
  (`bench/fastga_calls.sh`: 323,209, 1,443,233 and 1,456,338 hits). FastGA 1.5 changed two things
  mmat copies: the waves start from a best point on A, `(anti + hgh) >> 1`, where 1.2's on B lay
  one diagonal further where `anti - hgh` is odd and could read past A's end (FG-22); mmat kept
  1.2's start until now, which changed 43 calls on _P. rapae_ against _P. napi_, 77 on napi with
  itself and 111 on the bats (empty local alignments one diagonal over, and steps after them one
  anti-diagonal over) but no PAF line; and 1.5.2's
  `Gap_Improver` (FG-25 and FG-26 fixed): the paths of `-pafx`, `-pafm`, `-pafs`, `-pafS` and
  `-psl` change, and `df:i:` is now the CIGAR's differences; seeds and plain PAF are 1.5.1's.
- `--fastga 1.2` is gone, with `FastgaVersion::V1_2` and `V1_5_1`, the index's dropped 40-mers
  (`IndexCounts::kmers_dropped`, `positions_dropped`, and their `--counts=tsv` columns) and 1.2's
  rounded `dv:f:`: the default was no slower than any of them on any pair, beyond the runs'
  noise, and faster with a genome against itself (at 8 threads with CIGARs, mean user CPU s: 172
  against 172 to 174 on the butterflies; 205 against 284, 287 and 357 for 1.5.1, 1.5.2 and 1.2 on
  napi with itself; 1,158 against 1,141, 1,155 and 1,233 on the bats over eight runs). FastGA 1.2's syncmers and self merge went with it. `--fastga 1.2` and
  `--fastga 1.5.1` say so. The tests' FastGA fixtures are FastGA 1.5.2's.
- `-F pafs` and `-F pafS` (with `x` or `m` too, as `pafxs`) add FastGA 1.5's `cs:Z:` tags
  (`-pafs`, `-pafS`). Library: `AlignOptions::cs`, `paf::CsTag`.
- `-M`, `--mask-query` and `--mask-target` soft-mask seeds in lower-case stretches and BED
  intervals: on two soft-masked pairs the same lines as FastGA 1.5.2 run through indexes made
  with `GIXmake -T1`, except where two FastGA bugs drop masking (`bench/fastga15_paf.sh` lists
  them). Masks cost little:
  the bats take 124 and 128 s with `-M` at 8 threads (130 and 131 s without, fewer seeds to
  chain), where looking up masked bases in each contig's list of intervals took 182 and 194 s.
  A bitmap of masked bases replaced the lists; the bats' peak memory with `-M` is 3.8 GB, 0.1 GB
  more than with the lists and 0.5 GB more than without masks.
- `--index-dir DIR` (`AlignOptions::index_dir`), off by default: each genome's index is saved
  in DIR, named after a hash of its bases and contigs, and later runs read it rather than scan
  and sort again; one file serves any masks and `-f`, and a damaged one is refused, by name. The
  output is the same. Bats at 8 threads: 103 and 117 s reading both indexes, 122 and 138 s
  without; the saving run 135 s; files of 7.2 and 8.0 GB. On the butterflies the gain is within
  the runs' noise. `Counts::index_files` lists the files read and written.
- `-l`, `-i` and `-S`, as FastGA 1.5.2's: the same lines as FastGA on the same pairs.
  Library: `AlignOptions::align_min`, `identity`, `symmetric`.
- `mmat compat FastGA` takes FastGA 1.5.2's command line:
  `-paf` letters combine across arguments as FastGA's do, and `#`, `#ROOT` and `#FILE.bed` masks
  (BED in place of FastGA's `.1ano`) apply to FASTA input, where FastGA's own front end drops them.
- `bench/fastga15_paf.sh` makes the FastGA 1.5.2 reference outputs the tests read.
- mmft 0.9 (FASTA reading) and mmst 0.3.1 (CRAM writing), now on one mm-io (0.2.1). Output is
  unchanged: CRAM and SAM byte for byte from `align`, `search` and `place`.

## 0.2.1 (Alexfloydia)

Two fixes (no stalls from huge pages; a quicker alignment of a genome with itself) and mmft 0.7.

- `search`, `place` and `index` no longer ask Linux for 2 MB pages (`madvise(MADV_HUGEPAGE)`).
  On farm nodes, where the kernel compacts fragmented memory to find them, runs stalled in the
  kernel for minutes: 5 of 9 runs of one scan took 40 to 312 s of system time against 10 s of work,
  and none of 9 without. Output is unchanged.
- `align` of a genome with itself (`align_each(&g, None, …)`) lost a fixed cost of about 0.8 s:
  its counts were kept per index part (4,096 of them) rather than per thread. A 19 kb sequence
  with itself now takes 0.01 s rather than 0.9 s. Output, `-v` counts included, is unchanged.
- mmft 0.7: programs that link mmat with other crates on mmft 0.7 carry one mmft, not two.
  Output is unchanged.

## 0.2.0 (Kingella)

FastGA's other outputs, blastn's other tasks, SAM and CRAM, and a saved genome index.

- `mmat align -F pafx|pafm|psl` writes FastGA 1.2's `-pafx`, `-pafm` and `-psl`: on four genome
  pairs the same lines as FastGA's once sorted, 2.3 to 4.5 times faster than FastGA and its
  converter at 16 threads. Library: `AlignOptions::cigar`, `GenomeAlignment::cigar`,
  `align::align_psl`.
- `mmat compat FastGA ARGS...` runs FastGA's own command line unchanged; FastGA's `.1aln`,
  `.1gdb` and `.gix` files, `-k`, `-S`, `-l` and `-i` are refused in one line.
- `mmat align` peaks at FastGA's memory or below: 1.00 GB on two 319 Mb butterflies (was 1.57),
  3.40 GB on two bats (was 4.55; FastGA 4.79), at the same speed.
- `mmat search --task blastn` and `--task blastn-short` (and `mmat place --task`) give blastn
  2.16.0's output for those tasks, with each task's defaults. Library: `search::Task::{Blastn,
  BlastnShort, Megablast}`, `Task::ALL`, `Task::name`, `SearchOptions::for_task`.
- `mmat search --task megablast` and `mmat place --task megablast`: blastn's default task,
  byte-identical to BLAST+ 2.16.0's `-task megablast` (words of 28, the greedy gapped extension,
  every alignment rescored for ambiguity codes), 0:12 against blastn's 0:56 at 16 threads.
  blastn-short is about 14% faster than before, with the same output.
- Fixed: with queries rich in tandem repeats `mmat search` could differ from blastn by a line or
  two; it now keeps an alignment that shares an end with a better one out of the containment test,
  as BLAST's interval tree does. Also as blastn: preliminary alignments whose e-value misses `-e`
  are dropped before the traceback, and of two alignments that tie after being cut back, the one
  blastn keeps is kept.
- `mmat search --format sam` writes what `blastn -outfmt '17 SQ SR'` writes, byte for byte apart
  from the `@PG` line; `--format cram` the same records as CRAM 3.1, with the genome as the
  reference. `mmat place --format sam|cram`: one record per query. Library: `mmat::sam::Writer`,
  and `sam::CramWriter` through mmst (the `cram` feature, on by default, pure Rust).
- `mmat align -F sam` and `-F cram` write the alignments as SAM or CRAM records, with the second
  genome as the reference; one primary record per query sequence, the others secondary or
  supplementary as minimap2 marks them. `--eqx` gives = and X CIGARs (SAM only) and `--no-seq`
  leaves the bases out. Library: `align::align_sam`, `align::align_cram`,
  `GenomeAlignment::alignment`, `sam::Writer::eqx` and `seq`, `sam::CramWriter::seq`.
- `mmat index GENOME` saves the genome with the places of its dc-megablast seed words
  (`GENOME.mmat`). `search` and `place` use it when it is there (or with `--index`, or a `.mmat`
  given as the genome), with the same output, and refuse an index whose genome file has changed.
  One query against a 319 Mb genome: 0.52 s rather than 0.96 s from the command line, 0.09 s
  rather than 2.4 s through the library. Library: `mmat::Index`, `mmat::IndexOptions`.
- mmst 0.2.4: CRAM records without qualities that contain IUPAC letters other than N now read
  back with no qualities (mmst 0.2.2 gave `?`s). mmat now needs Rust 1.91 (mmst's zflate).
- `libc` is now a dependency on all Unix systems; the crate leaves out `tests/`.

## 0.1.0 (Whiteochloa)

First release: three commands, and a library that gives their results as values.

- `mmat align GENOME_A [GENOME_B]` aligns two genomes, or a genome with itself, as FastGA 1.2
  does, without its index files. Its PAF (FastGA's default output, without CIGARs) has the same
  lines as FastGA's once sorted, on every pair tried up to two bat genomes, in FastGA's
  one-thread order at any thread count, 2.5 to 4.3 times faster than FastGA at 8 threads.
  `--counts` prints FastGA's `-v` counts, and `--counts=tsv` the same as a table.
- `mmat search QUERIES GENOME` does what `blastn -task dc-megablast -outfmt 6` does, without
  `makeblastdb`: on 2,000 1-kb pieces against a 319 Mb genome its output is byte-identical to
  blastn 2.16.0's.
- `mmat place QUERIES GENOME` gives each query's best place in a genome, the best elsewhere and
  how many places it has, 18 times faster than blastn.
- The library: `mmat::align::{align, align_each, counts}`, `mmat::search::{search, place}`,
  `Genome`, `Alignment`, and PAF and BLAST-table writers.

Not written yet: CIGARs in `align`'s PAF (FastGA's `-pafx` and `-pafm`), PSL, and blastn's other
tasks.
