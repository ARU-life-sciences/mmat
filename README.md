# mmat

My minimal alignment toolkit: a Rust library and command for two jobs, aligning two genomes as
[FastGA](https://github.com/thegenemyers/FASTGA) does (the same alignments, faster, with no index files),
and placing pieces of sequence in a genome with e-values as blastn does (without a database step).

Five commands:

- `mmat search QUERIES GENOME`: blastn `-task dc-megablast -outfmt 6`, without `makeblastdb`, reading
  the genome as it is (FASTA, gzip, BGZF, zstd); `--task megablast` (blastn's default), `--task
  blastn` and `--task blastn-short` do what those tasks of blastn do. On 2,000 1-kb pieces against a 319 Mb butterfly
  genome its output is byte-identical to blastn 2.16.0's (4.26 million lines), in about a third of
  the time. `--format sam` writes blastn's SAM (`-outfmt '17 SQ SR'`), byte-identical too apart
  from the `@PG` line, and `--format cram` the same records as CRAM, with the genome as reference.
- `mmat place QUERIES GENOME`: each query's best place (blastn's best for 99.55% of those
  pieces), the best elsewhere and how many places it has, 18 times faster than blastn. As a table,
  or as SAM or CRAM with one record per query (unplaced queries unmapped).
- `mmat align GENOME_A [GENOME_B]`: FastGA 1.5.1's PAF between two genomes, or a genome and
  itself, without its index files (`--fastga 1.2` for FastGA 1.2's): once sorted, the same lines
  as FastGA's on every pair tried, in FastGA's one-thread order at any thread count. At 8 threads
  it is 2.5 to 4.3 times faster than FastGA, a genome against itself included.
  `-M` (`--soft-mask`) soft-masks adaptive seeds in lower-case stretches of the FASTAs, and
  `--mask-query` / `--mask-target` soft-mask intervals from one or more standard `.bed` (or
  `.bed.gz`) files (unioned together, without FastGA's `.1ano` step).
  `-F pafx`, `-F pafm`, `-F pafs` and `-F pafS` (or combinations such as `-F pafxs`) add FastGA's
  `cg:Z:` CIGARs and `cs:Z:` difference strings (`-paf[mxsS]*`), and `-F psl` writes its PSL
  (`-psl`).
  `-F sam` and `-F cram` write the same alignments as SAM or CRAM records, with the second genome
  as the reference (PAF's target) and the -pafx paths as CIGARs (`--eqx` for = and X), primary,
  supplementary and secondary as minimap2 marks them (FastGA writes no SAM).
  `--counts` gives the counts FastGA's `-v` prints, `--counts=tsv` the same as a table.
- `mmat compat FastGA ARGS...`: FastGA 1.5.1's own command line, unchanged (`-M -pafxs -T16 A.fa
  #repeats.bed B.fa`), run as `mmat align`; what mmat does not do (FastGA's `.1aln`, `.1gdb`,
  `.gix` and `.1ano` files) is refused in one line.
- `mmat index GENOME`: saves the genome, packed, with the places of its seed words, as
  `GENOME.mmat` (1.4 GB for the 319 Mb genome, built in 13 s). `search` and `place` use it when it
  is there, with the same output: they read no FASTA, and look a few queries' words up rather than
  scanning the genome. A one-query search of that genome takes 0.52 s rather than 0.96 s (0.36 s
  with the index given in place of the genome, which skips checking it against the genome), and
  through the library 0.09 s rather than 2.4 s (median, one thread).

Not written yet: FastGA's `.1aln` output. `mmat --help` maps FastGA
and blastn command lines to mmat's, and `mmat COMMAND --help` describes each output column by
column.

The library (`mmat`, the same crate) gives the same results as values: `mmat::align::align_each`
each genome alignment, `mmat::search::search` each query's hits and `mmat::search::place` its
place, with the alignment's CIGAR if asked for (`AlignOptions::cigar`), and writers for PAF,
BLAST tables, SAM and CRAM (`mmat::sam`, and `mmat::align::align_sam` for genome alignments; CRAM
through [mmst](https://crates.io/crates/mmst), the default `cram` feature); `mmat::Index` searches
a saved index, one query at a time if need be.
Its documentation is on [docs.rs](https://docs.rs/mmat).

## Install

Binaries for Linux (x86-64) and macOS (Intel and Apple Silicon) are on the
[releases page](https://github.com/ARU-life-sciences/mmat/releases). With Rust 1.91 or later:

```sh
cargo install mmat
```

The fastest code paths use AVX2 on x86-64 CPUs; elsewhere mmat runs plain code with the same
output.

## More

In the repository, `PLAN.md` has the stages and their results, `bench/` the comparisons with
FastGA and blastn, `notes/` a review of FastGA 1.2's bugs, and `docs/scope.pdf` the design.

## Licence

MIT (`LICENSE`), except the parts of `mmat align` ported from FastGA, which keep FastGA's
BSD-style licence (`LICENSE-FastGA`).
