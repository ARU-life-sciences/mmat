# Changelog

## Unreleased

FastGA 1.5.1's alignments by default, with its masks, `cs:Z:` tags and `-l`, `-i` and `-S`
(pull request #2, xiekunwhy). The default output changes; `--fastga 1.2` keeps 0.2.1's.

- `mmat align` writes FastGA 1.5.1's alignments: on four genome pairs, up to two bats, the same
  lines as FastGA 1.5.1's once sorted (301,629 to 1,365,573 lines), 2.6 to 4.1 times faster than
  it at 8 threads. 13.5 to 26% of them are not among FastGA 1.2's, leaving `dv:f:` aside.
  `--fastga 1.2` (`AlignOptions::fastga`) gives 0.2.1's output byte for byte, `-v` counts
  included, at about 0.2.1's speed (bats 198 and 202 s at 8 threads, 0.2.1 187 and 208 s).
- `-F pafs` and `-F pafS` (with `x` or `m` too, as `pafxs`) add FastGA 1.5's `cs:Z:` tags
  (`-pafs`, `-pafS`). Library: `AlignOptions::cs`, `paf::CsTag`.
- `-M`, `--mask-query` and `--mask-target` soft-mask seeds in lower-case stretches and BED
  intervals: on two soft-masked pairs the same lines as FastGA 1.5.1 run through indexes made
  with `GIXmake -T1`, except where two FastGA bugs drop masking (`bench/fastga15_paf.sh` lists
  them). FastGA 1.2 has no masks or `cs:Z:`, so `--fastga 1.2` refuses them. Masks cost little:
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
- `-l`, `-i` and `-S`, as FastGA's (1.5.1 and 1.2): the same lines as FastGA on the same pairs.
  Library: `AlignOptions::align_min`, `identity`, `symmetric`.
- `mmat compat FastGA` takes FastGA 1.5.1's command line (FastGA 1.2's with `--fastga=1.2`):
  `-paf` letters combine across arguments as FastGA's do, and `#`, `#ROOT` and `#FILE.bed` masks
  (BED in place of FastGA's `.1ano`) apply to FASTA input, where FastGA's own front end drops them.
- `bench/fastga15_paf.sh` makes the FastGA 1.5.1 reference outputs the tests read.
- mmft 0.8 (FASTA reading) and mmst 0.2.6 (CRAM writing), now on one mm-io (0.2.1). Output is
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
