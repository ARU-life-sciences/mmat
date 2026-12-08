# Changelog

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
