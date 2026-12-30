# mmat

mmat (my minimal alignment toolkit) is a command-line tool and Rust library. It aligns two genomes, or a genome with itself, as [FastGA](https://github.com/thegenemyers/FASTGA)
1.5.2 does, with FastGA's bugs fixed, 2.2 to 3.7 times faster. It searches a genome for pieces of
sequence as blastn 2.16.0 does, with the same hits and e-values, without `makeblastdb`. It keeps
two haplotypes' one-to-one alignments. It reads FASTA (plain, gzip, BGZF or zstd) and writes PAF, PSL, BLAST tables, SAM or CRAM.

## Install

```sh
cargo install mmat                       # the mmat command
cargo add mmat --no-default-features     # the library alone (add --features cram for CRAM)
```

Binaries for Linux (x86-64) and macOS (Intel and Apple Silicon) are on the
[releases page](https://github.com/ARU-life-sciences/mmat/releases). Building needs Rust 1.91 or
later and a C compiler (libdeflate and zstd are built from C). The fastest code paths use AVX2 on
x86-64 CPUs; elsewhere mmat runs plain code with the same output.

## Usage

```sh
# two genomes: FastGA's PAF with CIGARs (FastGA -pafx), 8 threads
mmat align -F pafx -t 8 ilPieRapa1.fa.gz ilPieNapi1.fa.gz > rapae_napi.paf
# a genome with itself, no seeds in lower-case (soft-masked) stretches (FastGA -M)
mmat align -M -F pafx genome.fa.gz > self.paf
# FastGA's own command line, as it is
mmat compat FastGA -pafx -T8 A.fa.gz B.fa.gz > a_b.paf
# two haplotypes: each base in at most one alignment (a chainNet), or a PAF's
mmat align --one-to-one -F pafx -t 8 hap2.fa.gz hap1.fa.gz > net.paf
mmat net --target-bed once.bed asm5.paf > net.paf
# pieces against a genome: blastn -task dc-megablast -outfmt 6
mmat search -e 1e-10 genes.fa genome.fa.gz > hits.tsv
# the same hits as CRAM (blastn's SAM records), the genome as reference
mmat search --format cram -o hits.cram genes.fa genome.fa.gz
# each piece's best place, the best elsewhere, and how many places
mmat place pieces.fa genome.fa.gz > placed.tsv
# save the genome with its seed words, for many searches of it
mmat index genome.fa.gz
```

| Command | Same as | What it does |
|---|---|---|
| `align` | FastGA 1.5.2 | aligns two genomes, or one with itself |
| `compat FastGA` | FastGA's command line | runs FastGA's arguments as `mmat align`; refuses what mmat does not do |
| `net` | UCSC chainNet; `paftools.js call` (`--paftools`) | keeps a PAF's best chains, each base of either genome in one alignment at most |
| `search` | `blastn -outfmt 6` | each query's hits, for blastn's tasks dc-megablast (default), megablast, blastn and blastn-short |
| `place` | `blastn -max_target_seqs 1` | each query's best place, the best elsewhere and how many places it has |
| `index` | `makeblastdb` (not needed) | saves `GENOME.mmat`, which `search` and `place` then read in place of the genome |

`mmat --help` maps FastGA and blastn command lines to mmat's, and `mmat COMMAND --help` describes
each output's columns.

By default `align` fixes the FastGA bugs that touch its output, each with a test and its measured
effect ([`notes/fastga_fixes.md`](notes/fastga_fixes.md)).

| `align` option | What it is for |
|---|---|
| `--fastga 1.5.2` | FastGA 1.5.2's own alignments, bugs and all |
| `-M`, `--mask-query`, `--mask-target` | no seeds in lower-case stretches or BED intervals (FastGA 1.5's masks) |
| `--memory SIZE` | more of the index and seeds in memory: faster for two big genomes with long chromosomes |
| `--index-dir DIR` | keeps each genome's index for later runs (about 5 bytes a position) |
| `--counts[=tsv]` | the counts FastGA's `-v` prints, and no alignments |

### Library

```rust
use mmat::{Genome, align, search};

fn main() -> mmat::Result<()> {
    let a = Genome::open("ilPieRapa1.fa.gz")?;
    let b = Genome::open("ilPieNapi1.fa.gz")?;
    align::align_each(&a, Some(&b), &align::AlignOptions::default(), |x| {
        println!("{}\t{}\t{}\t{}", a.name(x.query.seq), x.query.start, b.name(x.target.seq), x.diffs);
        Ok(())
    })?;
    let genes = Genome::open("genes.fa")?;
    let mut opts = search::SearchOptions::default();
    opts.evalue = 1e-10;
    search::search(&genes, &b, &opts, |q, hits| {
        for h in &hits {
            println!("{}\t{}\t{}\t{:e}", genes.name(q), b.name(h.aln.target.seq), h.aln.target.start, h.evalue);
        }
        Ok(())
    })
}
```

`search::place` gives each query's place, `Index` searches a saved index and `net::net` nets
alignments. `paf`, `blast` and `sam` write PAF, BLAST tables, SAM and CRAM (through
[mmst](https://crates.io/crates/mmst), the default `cram` feature). The library prints nothing, and its results are the same at any
thread count. API docs: [docs.rs/mmat](https://docs.rs/mmat).

## Output

Everything goes to stdout, or to `-o FILE`. Errors go to stderr as one line starting `mmat: `,
with exit status 1 (2 for a bad command line).

- **`align`:** FastGA's PAF (0-based, half-open), in FastGA's one-thread order at any thread
  count. `-F pafx` and `pafm` add FastGA's CIGARs, `pafs` and `pafS` its `cs:Z:` tags, and `psl`
  writes PSL. `-F sam` and `cram` write records with the second genome as the reference, flagged
  as minimap2 flags them.
- **`search`:** blastn's `-outfmt 6` (qseqid sseqid pident length mismatch gapopen qstart qend
  sstart send evalue bitscore), 1-based, with `sstart` above `send` on the minus strand.
  `--format sam` is blastn's `-outfmt '17 SQ SR'`; `cram` the same records as CRAM 3.1.
- **`net`:** the PAF records kept, tagged `nt:A:K` (whole) or `nt:A:P` (cut to the part no better
  chain has, with its own ends and CIGAR), and each genome's bases kept as BED.
- **`place`:** one line per query after a `#` header, or with `--format sam` or `cram` one record
  per query (unplaced queries unmapped).

| `place` column | Meaning |
|---|---|
| `query`, `qlen`, `qstart`, `qend` | the query, its length and the aligned stretch (0-based, end exclusive) |
| `strand` | `+` or `-` |
| `target`, `tlen`, `tstart`, `tend` | the genome sequence, its length and the aligned stretch |
| `pident`, `length`, `evalue`, `bits` | the best hit's identity, columns, e-value and bit score |
| `hits`, `next_bits` | how many hits pass `-e`; the best hit elsewhere's bit score (`*` if none, or unplaced) |

## Performance

| Task (data) | Threads | mmat | Reference |
|---|---|---|---|
| `align -F pafx`, _P. rapae_ (256 Mb) × _P. napi_ (319 Mb) | 8 | 24 s, 0.83 to 0.89 GB | FastGA 1.5.2: 89 s, 0.71 GB |
| `align -F pafx`, _P. napi_ × itself | 8 | 37 s, 0.85 to 0.87 GB | 101 s, 1.17 GB |
| `align -F pafx`, _V. murinus_ (1.93 Gb) × _P. auritus_ (2.16 Gb) | 8 | 145 s, 3.3 GB | 404 s, 3.4 GB |
| `align -F pafx`, _V. murinus_ hap1 × hap2 (3.81 Gb) | 8 | 203 to 239 s, 4.1 GB; `--memory 2G` 160 to 165 s, 5.5 GB | 521 s, 4.5 GB |
| `search`, 2,000 1-kb pieces of _P. rapae_ × _P. napi_ | 16 | 1 m 48 s, 1 m 51 s | blastn 2.16.0: 5 m 8 s |
| `search --task megablast`, the same | 16 | 12 s | 56 s |
| `search --task blastn`, the same | 16 | 2 m 39 s, 2 m 45 s | 7 m 41 s |
| `place`, the same | 8 | 28.9 s | — |

For `align` and `search`, mmat and the reference ran in turn on one AMD EPYC 7713 node; the
genomes' accessions and the scripts are in [`bench/README.md`](bench/README.md).

**Correctness.** `search` writes for each query what blastn 2.16.0 writes for that query alone
(183 searches checked, queries of 100 bp to 200 kb). With `--one-batch` it writes blastn's output
for the whole file, byte for byte on those 2,000 pieces: all 4,260,830 lines for dc-megablast,
1,164,355 for megablast, 3,247,269 for blastn-short and 6,340,283 of 6,340,285 for blastn, and in
3,200 fuzzing cases. Without it, 9 pieces differ (7 with blastn, 2 with megablast). `place` gives blastn's best place for 1,971 of
1,980 pieces (99.55%). `align --fastga 1.5.2` writes FastGA 1.5.2's lines once sorted (with `-M`,
262,180 on the butterflies and 993,265 on the bats), from the same hits and local alignments. On
the birch haplotypes, `net --paftools` gives paftools.js call's 1,429 regions.

## Limitations

- No FastGA `.1aln`, `.1gdb`, `.gix` or `.1ano` files; `compat` takes BED masks after `#` in place
  of `.1ano`.
- blastn's output for a file depends on how it batches the queries: `search` gives blastn's
  output for each query alone, `--one-batch` its whole-file output but for the 2 lines above.
- With dc-megablast, 3 of 200 queries of 1 to 200 kb get one line more than blastn gives.
- `place` misses blastn's best place for a few queries; a higher `-k` is slower and closer.
- `index` holds dc-megablast's seeds; the other tasks scan its genome.
- Contigs of 4 Gb or more are refused.
- CRAM tags are single-precision, so e-values below about 1e-38 read back as 0.
- No Windows builds: the temp files use Unix positioned reads and writes.

## More

- [`docs/details.md`](docs/details.md): each command and the library at length, with the
  measurements behind them.
- In the repository, `PLAN.md` has the stages and their results, `bench/` the comparisons with
  FastGA and blastn, `notes/` reviews of FastGA's bugs and what mmat fixes
  (`notes/fastga_fixes.md`), and `docs/scope.pdf` the design.

## Citation and related tools

There is no paper: cite the repository and the version used.

- [FastGA](https://github.com/thegenemyers/FASTGA): Myers, Durbin and Zhou (2025), FastGA: fast
  genome alignment, _Bioinformatics Advances_ 5:vbaf238,
  [doi:10.1093/bioadv/vbaf238](https://doi.org/10.1093/bioadv/vbaf238). `align` reimplements it.
- [BLAST+](https://blast.ncbi.nlm.nih.gov/): Camacho et al. (2009), _BMC Bioinformatics_ 10:421,
  [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421). `search` and `place`
  reimplement blastn's search.
- [mmft](https://crates.io/crates/mmft) reads the genomes; [mmst](https://crates.io/crates/mmst)
  writes CRAM.

## Licence

MIT (`LICENSE`), except the parts of `mmat align` ported from FastGA, which keep FastGA's
BSD-style licence (`LICENSE-FastGA`).
