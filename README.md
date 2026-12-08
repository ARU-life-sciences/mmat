# mmat

My minimal alignment toolkit: a Rust library and command for two jobs, aligning two genomes as
[FastGA](https://github.com/thegenemyers/FASTGA) does (the same alignments, faster, with no index files),
and placing pieces of sequence in a genome with e-values as blastn's dc-megablast does (without a
database step).

Version 0.1. Three commands:

- `mmat search QUERIES GENOME`: blastn `-task dc-megablast -outfmt 6`, without `makeblastdb`, reading
  the genome as it is (FASTA, gzip, BGZF, zstd). On 2,000 1-kb pieces against a 319 Mb butterfly
  genome its output is byte-identical to blastn 2.16.0's (4.26 million lines), in about a third of
  the time.
- `mmat place QUERIES GENOME`: each query's best place (blastn's best for 99.55% of those
  pieces), the best elsewhere and how many places it has, 18 times faster than blastn.
- `mmat align GENOME_A [GENOME_B]`: FastGA 1.2's PAF between two genomes, or a genome and
  itself, without its index files: once sorted, the same lines as FastGA's on every pair tried, up
  to two bat genomes (1.23 million lines), in FastGA's one-thread order at any thread count. At 8
  threads it is 2.5 to 4.3 times faster than FastGA, a genome against itself included.
  `--counts` gives the counts FastGA's `-v` prints, `--counts=tsv` the same as a table.

Not written yet: CIGARs in `mmat align`'s PAF (FastGA's `-pafx` and `-pafm`), PSL, and blastn's
other tasks. `mmat --help` maps FastGA and blastn command lines to mmat's, and `mmat COMMAND
--help` describes each output column by column.

The library (`mmat`, the same crate) gives the same results as values: `mmat::align::align_each`
each genome alignment, `mmat::search::search` each query's hits and `mmat::search::place` its
place. Its documentation is on [docs.rs](https://docs.rs/mmat).

## Install

Binaries for Linux (x86-64) and macOS (Intel and Apple Silicon) are on the
[releases page](https://github.com/ARU-life-sciences/mmat/releases). With Rust 1.88 or later:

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
