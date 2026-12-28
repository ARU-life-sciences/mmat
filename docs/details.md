# mmat in detail

Each command and the library at length, with the measurements behind them. The
[README](../README.md) has the short version; `mmat --help` and `mmat COMMAND --help` have every
option. Paths in backticks are in the repository.

## The jobs

My minimal alignment toolkit: a Rust library and command for aligning two genomes as
[FastGA](https://github.com/thegenemyers/FASTGA) does (its alignments with its bugs fixed, or exactly its own,
faster, with no index files),
and placing pieces of sequence in a genome with e-values as blastn does (without a database step).
On top of the first, `net` keeps two haplotypes' allelic alignments, each base in one at most, for
comparing haplotypes.

## The commands

Six commands:

- `mmat search QUERIES GENOME`: blastn `-task dc-megablast -outfmt 6`, without `makeblastdb`, reading
  the genome as it is (FASTA, gzip, BGZF, zstd); `--task megablast` (blastn's default), `--task
  blastn` and `--task blastn-short` do what those tasks of blastn do. On 2,000 1-kb pieces against a 319 Mb butterfly
  genome its output is byte-identical to blastn 2.16.0's (4.26 million lines), in about a third of
  the time. `--format sam` writes blastn's SAM (`-outfmt '17 SQ SR'`), byte-identical too apart
  from the `@PG` line, and `--format cram` the same records as CRAM, with the genome as reference.
- `mmat place QUERIES GENOME`: each query's best place (blastn's best for 99.55% of those
  pieces), the best elsewhere and how many places it has, 18 times faster than blastn. As a table,
  or as SAM or CRAM with one record per query (unplaced queries unmapped).
- `mmat align GENOME_A [GENOME_B]`: FastGA 1.5.2's PAF between two genomes, or a genome and
  itself, without its index files, in FastGA's one-thread order at any thread count, with the
  FastGA bugs that touch its output fixed (`notes/fastga_fixes.md`): the `-l` and `-i` cut-offs as
  documented, duplicates removed as meant, seeds and bands that do not depend on the longest contig
  or the thread count, contigs over 1 Gb aligned without overflow, and a genome against itself
  searched once per pair of positions, with each alignment written with its mirror image.
  `--fastga 1.5.2` gives FastGA 1.5.2's own lines, bugs and all: with `-M`, the same 262,180
  (_P. rapae_ against _P. napi_) and 993,265 (two bats) `-pafx` lines as FastGA 1.5.2 once
  sorted, and on the test genomes, those two pairs and _P. napi_ against itself the same hits
  and local alignments as FastGA 1.5.2, call by call. With CIGARs
  (`-F pafx`) at 8 threads on an EPYC 7713, the default took 24 s on _P. rapae_ against _P. napi_,
  37 s on _P. napi_ against itself and 145 s on the bats, where FastGA 1.5.2 took 89, 101 and 404 s.
  `-F pafx` and `-F pafm` add FastGA's CIGARs (`-pafx`, `-pafm`), `-F pafs` and `-F pafS` add
  `cs:Z:` base-difference tags (`-pafs`, `-pafS`, or combined as `-F pafxs`), and `-F psl` writes
  its PSL (`-psl`).
  `-F sam` and `-F cram` write the same alignments as SAM or CRAM records, with the second genome
  as the reference (PAF's target) and the -pafx paths as CIGARs (`--eqx` for = and X), primary,
  supplementary and secondary as minimap2 marks them (FastGA writes no SAM).
  `-M` soft-masks adaptive seeds in lower-case FASTA stretches, `--mask-query` / `--mask-target`
  apply `.bed` (or `.bed.gz`) interval masks (unioned, as FastGA 1.5's `GIXmake -T1` + `FastGA
  -M` do on prebuilt masked indexes: the same lines once sorted on two soft-masked genome pairs up
  to the bats, less two FastGA bugs that drop masking, listed in `bench/fastga15_paf.sh`), and `-f`,
  `-c`, `-s`, `-l`, `-i` and `-S` match FastGA's seeding, chaining and wave-alignment parameters
  (the same lines on the same pairs).
  `--counts` gives the counts FastGA's `-v` prints, `--counts=tsv` the same as a table.
  `--index-dir DIR` (off by default) keeps each genome's index in DIR, named after a hash of its
  bases, and reads it there in later runs rather than making it again, whatever the masks or `-f`;
  the output is the same. On the bats, runs reading both indexes took 103 and 117 s at 8 threads
  against 122 and 138 s without (103 s against 125 s with `-M`), the run saving them 135 s, and
  the files are 7.2 and 8.0 GB (about 5 bytes per index position); on the butterflies (0.8 and
  1.0 GB) the gain is within the runs' noise.
  `--memory SIZE` sets how much of the index and seeds is held in memory, the rest going to temp
  files in `-P` (by default a quarter of a byte per base of the genomes, at least 256 MB); the
  output is the same at any size. Two big genomes with long chromosomes, such as a mammal's two
  haplotypes, run faster with more, as the seeds of the longest chromosomes are otherwise chained
  one bucket at a time: on the bat mVesMur1's hap1 against hap2 (3.81 Gb, `-F pafx`, 8 threads)
  the default took 203 to 239 s with a peak of 4.1 GB, `--memory 2G` 160 to 165 s with 5.5 GB,
  and FastGA 1.5.2 521 s with 4.5 GB.
- `mmat net PAF` (and `mmat align --one-to-one`): the one-to-one, allelic alignments of two
  genomes, for comparing two haplotypes without paralogous alignments making false differences.
  Alignments of the same two sequences in the same order on both are joined into chains (gaps up
  to `--max-gap`, 100 kb); an alignment scores 1 a match, -1 a mismatch and `gap(L)` a run of L
  gaps (L/100 plus twice L's binary digits), a chain its alignments less `gap()` of what lies
  between them. Chains are taken best first, and each alignment kept where none of its bases, on
  either genome, is in one kept before, cut to the stretches that are not (each ending in matches,
  at least `--min-len` bases). A chain inside a better chain's span is kept only if it is
  syntenic with it (the same two sequences, within `--max-gap` of the gap it fills: an inversion,
  say) or scores `--min-nonsyntenic` (20,000), as UCSC's `netFilter -syn` keeps fills; this drops
  a transposon only one haplotype has paired with an unrelated one only the other has. The input
  needs each alignment's path (`cg:Z:` of `=` and `X`, or `cs:Z:`); the output is the records
  kept, tagged `nt:A:` (`K` whole, `P` a piece, `D` dropped with `--all`), `nc:i:` (the chain's
  rank) and `ns:i:` (its score), a piece with its own ends, counts, `cg:Z:` and `cs:Z:`;
  `--query-bed` and `--target-bed` write each genome's bases kept. `--paftools` applies
  `paftools.js call`'s rule instead (minimap2 2.28-r1209's): the target's bases covered by exactly one
  alignment of at least `-l` (10 kb) columns, counted where it has `-L` (50 kb), and the records
  it calls variants from. On the birch
  haplotypes (dhBetPend1 hap2, GCA_965285905.1, against hap1, GCA_965285875.1), `--paftools` on
  minimap2 2.28 `-cx asm5` alignments gives paftools.js call's 1,429 R lines (127,481,367 bases).
  Netting those 28,961 alignments keeps 27,079 records (317.5 Mb of hap1, 78.7%); netting
  `mmat align`'s 940,297 keeps 47,118 (325.7 Mb, 80.6%; 18 s, 2.6 GB), 99.3% and 99.6% of each chromosome's
  kept bases from its main partner. At 200,000 sampled bases the two nets pair 97.3% of the bases
  both keep alike. The mmat net keeps 96.9% of the R bases minimap2 aligns (minimap2's own net,
  99.9%); paftools also counts as covered the bases in its alignments' deletions, mostly insertions
  only hap1 has, which the mmat net leaves unpaired. Without the synteny rule
  (`--min-nonsyntenic 0`) the mmat net keeps 26 Mb more of each genome, but only 93.1% of it from
  the main partner, and pairs 94.6% alike: transposons only one haplotype has, paired with
  unrelated ones only the other has. `bench/net_birch.sh` has the run.
- `mmat compat FastGA ARGS...`: FastGA 1.5.2's command line (`-pafx -T16 A.fa B.fa`; with
  `--fastga=1.5.2`, FastGA 1.5.2's own lines; `#FILE.bed` takes standard BED masks as an extension where FastGA takes
  `.1ano`), run as `mmat align`; what mmat does not do (FastGA's `.1aln`, `.1gdb`, `.gix` and
  `.1ano` files) is refused in one line. Unlike FastGA, it applies `-M` and `#` masks to FASTA
  input, where FastGA's own front end builds its indexes without them (it passes `#` to the shell
  unquoted).
- `mmat index GENOME`: saves the genome, packed, with the places of its seed words, as
  `GENOME.mmat` (1.4 GB for the 319 Mb genome, built in 13 s). `search` and `place` use it when it
  is there, with the same output: they read no FASTA, and look a few queries' words up rather than
  scanning the genome. A one-query search of that genome takes 0.52 s rather than 0.96 s (0.36 s
  with the index given in place of the genome, which skips checking it against the genome), and
  through the library 0.09 s rather than 2.4 s (median, one thread).

`MMAT_TIMES=1` in the environment makes `align` write each phase's time, CPU and memory to stderr.
Not written yet: FastGA's `.1aln` output. `mmat --help` maps FastGA
and blastn command lines to mmat's, and `mmat COMMAND --help` describes each output column by
column.

## The library

The library (`mmat`, the same crate) gives the same results as values: `mmat::align::align_each`
each genome alignment, `mmat::search::search` each query's hits and `mmat::search::place` its
place, with the alignment's CIGAR if asked for (`AlignOptions::cigar`), and writers for PAF,
BLAST tables, SAM and CRAM (`mmat::sam`, and `mmat::align::align_sam` for genome alignments; CRAM
through [mmst](https://crates.io/crates/mmst), the default `cram` feature); `mmat::Index` searches
a saved index, one query at a time if need be. `mmat::net::net` nets alignments in memory (from
`GenomeAlignment::alignment`, or `paf::Record::alignment` for PAF lines), giving the pieces kept,
each chain's fate and each genome's bases kept; `mmat::net::paftools` applies paftools.js call's
rule to PAF records.
Its documentation is on [docs.rs](https://docs.rs/mmat).
