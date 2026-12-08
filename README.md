# mmat

My minimal alignment toolkit: a Rust library and command for two jobs, aligning two genomes as
[FastGA](https://github.com/thegenemyers/FASTGA) does (the same alignments, faster, with no index files),
and placing pieces of sequence in a genome with e-values as blastn's dc-megablast does (without a
database step).

Under construction. Working now:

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

The library (`mmat`, the same crate) gives the same results as values: `mmat::align::align_each`
each genome alignment, `mmat::search::search` each query's hits and `mmat::search::place` its
place; `cargo doc --open` documents it.

See `PLAN.md` for the stages and results, `bench/` for the comparisons, and `docs/scope.pdf` for
the design.

Licence: MIT. `mmat align` follows FastGA's method and constants (its licence is in
`LICENSE-FastGA`).
