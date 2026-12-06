#import "@local/report:0.1.0": *

#show: report.with(
  title: "mmat: my minimal alignment toolkit",
  subtitle: "A design sketch: FastGA's alignments in half the time, and BLAST's sensitivity for placing pieces",
  abstract: [
    mmat would be a pure-Rust library and command-line tool for two jobs that today need two unrelated
    programs: aligning whole genomes, which FastGA does best, and placing pieces of sequence (genes,
    contigs, repeat monomers, organellar fragments) in a genome with e-values, which blastn's
    dc-megablast does best. On the farm, FastGA aligned two 300 Mb butterfly genomes in 2.4 minutes, 4–9
    times faster than minimap2, in a tenth or less of the memory, and covering more of the genomes. But its
    longest phase kept only 3 of 8 cores busy, and on two 2 Gb bat genomes 30% of its time went on
    writing index files to disk. Placing 2,000 one-kilobase pieces of
    one butterfly in the other, dc-megablast found 99.2% in 6.8 minutes and FastGA 84.8% in 19 seconds.
    mmat's targets are FastGA's alignments, line for line, in half its time and with no index files; and
    dc-megablast's sensitivity in a tenth of its time, with no database step. This sketch gives the
    baselines, where the speed and the sensitivity would come from, the library API and command line in
    the style of mmkt, mmst and mmft, the tests, and a staged plan.
  ],
)

= What mmat is for <aims>

mmat has two jobs. *Align two genomes* (or one genome against itself) and report every local alignment
of at least 100 bp, which is FastGA's job. *Place pieces in a genome*: given query sequences of tens of
bases to tens of kilobases, report where each one lies, how well it matches and how sure that is (an
e-value, and how far ahead the best place is of the next). That is what blastn is used for every day
against Tree of Life assemblies. minimap2's job, mapping reads, is left to minimap2 and its Rust port
rammap.

Both jobs share most of the machinery: reading and packing genomes, finding seeds, grouping them on
diagonals, extending them into alignments, and writing PAF, PSL or BLAST tables. They differ in how
seeds are found and how alignments are scored. mmat would be one library with one `Genome` type and
one `Alignment` type, and one command, with each job measured against the tool it replaces.

#figure(
  table(
    columns: (auto, 1fr, 1fr),
    align: left,
    [*Job*], [*Target*], [*Baseline measured here*],
    [Align two genomes (`FastGA -paf`)],
    [The same alignments as FastGA (PAF lines identical once sorted); at most half its wall time at 8
      threads; no more memory; no files written beyond the output],
    [FastGA: 145 s and 0.9 GB for two butterflies, 466 s and 4.6 GB for two bats; index files of
      11–14 GB per Gbp in `$TMPDIR` (6.3 GB at the peak for the butterflies)],
    [Place pieces (`blastn -task dc-megablast -outfmt 6`)],
    [At least 99% of the pieces dc-megablast places, at the same best place; e-values within a factor of two;
      at most a tenth of its time; no database step],
    [dc-megablast: 1,984 of 2,000 pieces in 409 s, after 4.6 s of `makeblastdb`],
    [Library],
    [One call per job; results in the same order at any thread count],
    [FastGA's output order changes with the thread count (@baselines)],
  ),
  caption: [What mmat is for, and how each target would be measured.],
) <tab-aims>

= Baselines on the farm <baselines>

All runs were on one AMD EPYC 7713 node per job with 8 threads, inputs copied to node-local disk first,
timed with `/usr/bin/time -v`. FastGA was 1.2, minimap2 2.28 with `-c` (base-level alignment) and the
`asm5` or `asm20` preset, and BLAST+ 2.15. The scripts and raw outputs are in
`mmat/bench/` on Lustre (`bench.sh`, `search2.sh`, `threads.sh`, `trace.sh`), and the tables here are
built from them by `docs/make_tables.py`.

== Two genomes

#figure(
  text(size: 8.5pt, tsv-table(read("bench/genomes.tsv"))),
  caption: [Whole-genome alignment. _Pieris napi_ ilPieNapi1.2 against ilPieNapi4.1 (two individuals,
    about 300 Mb each); _P. rapae_ ilPieRapa1.1 against _P. napi_ ilPieNapi1.2; _Vespertilio murinus_
    against _Plecotus auritus_ (about 2.2 Gb each). Query covered: share of the first genome's bases
    inside at least one alignment. Identity: matching columns over alignment columns, summed over
    alignments. I stopped minimap2 on the bats after 7 hours (it had aligned 6 query sequences); its
    figures are from its last progress line.],
) <tab-genomes>

FastGA is the tool to beat. Against minimap2 it is 4–9 times faster, needs a tenth to a fourteenth of
the memory, and covers more: 91% of one _P. napi_ against 42% for `asm5`, and 59% of _P. rapae_ in
_P. napi_ against 17% for `asm20`. Between the two species, `asm5`'s higher identity (96.4%) comes from
aligning only the most similar 2.6% of the genome. FastGA's figures in the paper (about 30–100 times less CPU than minimap2) come
from running minimap2 without a preset; with the presets made for assemblies, the gap here is 6–15
times in CPU.

== Where FastGA's time goes

#figure(
  text(size: 9pt, tsv-table(read("bench/phases.tsv"))),
  caption: [FastGA's phases, from its own `-v` report, on the _P. napi_ pair (left) and the bats (right).
    Cores: CPU time over wall time. FastGA runs packing, indexing and PAF writing as separate programs
    (FAtoGDB, GIXmake, ALNtoPAF; seen in a process listing every 2 s during a repeat run). Its report counts
    their wall time but not ALNtoPAF's CPU time, and its own "Total Resources" line leaves out the first
    two phases, so the phases are added up here and compared with the wall time measured around the
    run.],
) <tab-phases>

Two things stand out. On the butterflies, three quarters of the run is the last phase (sorting seeds,
chaining and aligning), and it keeps 3.1 of 8 cores busy. FastGA does it in 16 parts one after another,
loading, sorting and searching each in turn (its log shows the steps), which probably leaves threads
idle while each part loads and at each part's end; stage 0's profile would say how much. On the bats,
building the two indexes is 30% of the run at 4.7 cores; the index is written to disk at 11–14 GB per
Gbp. The rest (packing, the seed merge at 6.5–7 cores, writing PAF, start-up) is small. In the repeat run,
the temporary directory peaked at 6.3 GB, about 0.6 GB of it the copied FASTA. That run took 112 s
against 145 s for the first, nearly all of the difference in the last phase, on the same node type:
timings vary by a quarter between nodes, so mmat and FastGA should be timed in the same job.

#figure(
  text(size: 9pt, tsv-table(read("bench/threads.tsv"))),
  caption: [FastGA on the _P. napi_ pair at 1–8 threads. The two right-hand columns compare each run's
    PAF with the one-thread run's, byte for byte and after sorting.],
) <tab-threads>

FastGA's output is deterministic: the same 578,204 alignments at every thread count, identical once
sorted, and the same order at a given thread count. Only the order changes with the number of threads.
So "identical to FastGA after sorting" is a usable test, as "identical to FastK" was for mmkt. Eight
threads are 4.7 times faster than one, with 3.9 cores busy.

== Placing pieces

#figure(
  text(size: 9pt, tsv-table(read("bench/search.tsv"))),
  caption: [2,000 random one-kilobase pieces of _P. rapae_ (no Ns), searched against _P. napi_. A piece
    is found if it has an alignment at least 100 columns long, at an e-value of at most $10^(-10)$ for
    blastn, LAST and MMseqs2 (minimap2 and FastGA give no e-values). Index:
    the separate database step, where a tool has one.],
) <tab-search>

The two species are about 8% apart where FastGA aligns them (identity 91.6% in @tab-genomes).
dc-megablast finds nearly all of them (99.2%) but takes 6.8 minutes and 10.6 GB.
megablast finds 95.4% in a minute; minimap2's short-read preset 91.2% in 8 seconds; FastGA 84.8% in 19
seconds. FastGA's seeds are 40-mers that must chain over 85 bases, which a short and divergent piece
often lacks. LAST, with its defaults, found the most, 1,988 pieces (99.4%), and its search took only
5.3 seconds, but after 98 seconds of `lastdb`; MMseqs2 found 1,985 in 74 seconds and 10 GB. These two
ran on an Intel Xeon Gold 6242 node, not an EPYC like the rest, so their times are a guide only. LAST
shows that dc-megablast's sensitivity can be had in a small fraction of its search time; its database
step is what mmat would do without.

= Where the speed would come from <speed>

mmat would make the same alignments as FastGA, so the time has to come from doing the same work with
less waiting, less disk and cheaper inner loops, not from doing less.

+ *Keep every core busy in the last phase.* Seeds stay in memory, are radix-sorted (as mmkt sorts
  k-mers), and diagonal bands are handed to threads by work stealing instead of in 16 fixed parts. At
  FastGA's CPU time and 7.5 busy cores, the phase would take about 45 s instead of 109 s on the
  butterflies, and 177 s instead of 257 s on the bats.
+ *Build the index in memory, in parts, and never write it.* FastGA's index is sorted 40-mers at
  (12,8) syncmers on both strands. mmat would build it part by part (by k-mer prefix) for both genomes,
  merge each part and drop it, so memory is bounded by the number of parts and nothing goes to disk.
  For the butterflies that is 22 s of FastGA's 145; for the bats 141 s of 466.
+ *Make the aligner cheaper without changing its choices.* Profiling FastGA's last phase (stage 0) says
  how its CPU time divides between seed sorting, chaining and the wave aligner. Memory layout and SIMD
  in the wave's inner loop can make it cheaper while it takes the same path.

Adding these up, the first two give about twice FastGA's speed on the butterflies. On the bats they give
1.5–1.8 times, depending on how much cheaper the index is in memory than on disk; reaching twice needs
the last phase's CPU time cut by about an eighth as well.

= Where the sensitivity would come from <sensitivity>

blastn finds short divergent matches because it seeds everywhere with short words. dc-megablast uses
discontiguous words (11 or 12 matching positions in a template of 16–21, which tolerate the third codon
position and scattered substitutions), asks for two hits on the same diagonal close together, extends
each pair without gaps, then with gaps under affine scores, and keeps what is significant under
Karlin–Altschul statistics. mmat's search would follow the same recipe, organised for speed:

- *Index the queries, stream the genome.* The queries are usually small (here 2 Mb against 300 Mb), so
  their seed table fits in cache, and the genome is read once, on all threads, straight from its FASTA.
  There is no `makeblastdb`. For many searches against one genome, or a large query set, `mmat index`
  writes a seed table of the genome to one memory-mapped file instead.
- *blastn's seeds and scores.* The same templates, two-hit window and scoring as each blastn task
  (`--task dc-megablast`, the default; `megablast`; `blastn`), so that what counts as a hit means the
  same.
- *Fast extension.* Ungapped X-drop, then gapped X-drop with affine gaps in SIMD: block-aligner (Liu &
  Steinegger 2023, MIT) or a banded kernel of mmat's own.
- *blastn's e-values.* BLAST+ is a United States government work in the public domain, so its tables of
  λ, K and H for each scoring scheme and its effective-length correction can be ported directly, and a
  hit's e-value is the one blastn would give the same alignment.
- *Low-complexity masking.* blastn masks queries with symmetric DUST by default; mmft already
  implements the same algorithm (sdust).

*Placement* is the question most searches are really asking: where does this piece go, and is it
sure? blastn users often answer it with `-max_target_seqs 1`, which does not return the best hit
(Shah et al. 2019). `mmat place` reports each piece's best hit with its query coverage and e-value,
the bit score of the best hit elsewhere, and whether the best place is unique.

= Design <design>

#figure(
  table(
    columns: (auto, 1fr, 1fr),
    align: left,
    [], [*Align two genomes*], [*Place pieces*],
    [Input], table.cell(colspan: 2)[`Genome`: FASTA, FASTQ or GenBank, plain, gzip, BGZF or zstd, read with mmft; bases packed two bits each; names, N gaps and soft-masked runs kept],
    [Seeds], [Adaptive seeds from a merge of two sorted 40-mer syncmer tables, cut off at `-f` 10 occurrences (FastGA)], [Discontiguous words looked up in a table of the queries (blastn)],
    [Candidates], [Seeds in diagonal bands; chains covering 85 bp in both genomes], [Two hits on one diagonal within a window],
    [Alignment], [FastGA's local wave aligner, ported; stored as tracepoints], [Ungapped, then gapped X-drop with affine scores; stored as CIGAR],
    [Scores], [Differences and identity, as FastGA], [Raw score, bits and e-value, as blastn],
    [Output], [PAF (FastGA's `dv:f`, `df:i` tags; CIGAR on request), PSL], [BLAST tabular (`-outfmt 6` columns), placement table, PAF],
    [Shared], table.cell(colspan: 2)[`Alignment` type, CIGAR and `cs` strings, writers, SAM/CRAM through mmst; a parallel driver that hands back results in a fixed order whatever the number of threads],
  ),
  caption: [One engine, two ways to seed and score it.],
) <tab-design>

FastGA's `.1aln` (ONEcode) output, and its `ALNchain` and `ALNshow` tools, are left out: there is no
ONEcode crate, `ONElib.c` alone is 4,202 lines, and PAF covers the projects here.

== The library

The crate documentation would open the way mmkt's, mmst's and mmft's do: a quick start, then a cookbook
of whole examples. Aligning two genomes:

```rust
use mmat::{AlignOptions, Genome};

let a = Genome::open("ilPieRapa1.fa.gz")?; // FASTA, FASTQ or GenBank, any compression
let b = Genome::open("ilPieNapi1.fa.gz")?;
for aln in mmat::align(&a, &b, &AlignOptions::default())? {
    println!(
        "{}:{}-{}\t{}:{}-{}\t{}\t{:.3}",
        a.name(aln.query.seq), aln.query.start, aln.query.end,
        b.name(aln.target.seq), aln.target.start, aln.target.end,
        if aln.reverse { '-' } else { '+' }, aln.identity(),
    );
}
```

For outputs too big to collect, `align_each` hands alignments to a closure, in the same fixed order,
and stops when it returns `false`; a genome against itself is `align_self(&a, &opts)`:

```rust
let mut paf = mmat::paf::Writer::new(std::io::stdout().lock());
mmat::align_each(&a, &b, &AlignOptions::default(), |aln| {
    paf.write(&aln, &a, &b)?;
    Ok(true)
})?;
```

Placing pieces, with dc-megablast's settings unless told otherwise:

```rust
use mmat::{Genome, SearchOptions};

let genome = Genome::open("ilPieNapi1.fa.gz")?;
let genes = Genome::open("plastid_genes.fa")?;
let opts = SearchOptions { evalue: 1e-10, ..Default::default() };
for p in mmat::place(&genes, &genome, &opts)? {
    match &p.best {
        Some(hit) if p.is_unique() => println!(
            "{}\t{}:{}-{}\t{:.1e}",
            genes.name(p.query), genome.name(hit.aln.target.seq),
            hit.aln.target.start, hit.aln.target.end, hit.evalue,
        ),
        Some(_) => println!("{}\tmore than one place", genes.name(p.query)),
        None => println!("{}\tnot found", genes.name(p.query)),
    }
}
```

`mmat::search` returns every hit instead (a `Vec<Hit>`, per query in input order, best first). A
program that places one sequence at a time, as it goes, builds an index of the genome once and asks it
from any thread:

```rust
let index = mmat::Index::build(genome, &mmat::IndexOptions::default())?;
let hits: Vec<mmat::Hit> = index.search(b"ACGTTGCATGGCCTAG...", &opts); // in this thread
index.save("ilPieNapi1.mmat")?; // later: mmat::Index::open("ilPieNapi1.mmat")?, memory-mapped
```

The two result types:

```rust
pub struct Span { pub seq: usize, pub start: u64, pub end: u64 } // 0-based, half-open, forward strand

pub struct Alignment {
    pub query: Span,
    pub target: Span,
    pub reverse: bool,   // the query matches the target's reverse strand
    pub matches: u32,
    pub mismatches: u32,
    pub insertions: u32, // bases in the query, not the target
    pub deletions: u32,  // bases in the target, not the query
    pub gap_opens: u32,
    // the path, as tracepoints or a CIGAR (private)
}
impl Alignment {
    pub fn identity(&self) -> f64; // matches over columns, as PAF's columns 10 and 11
    pub fn cigar(&self, query: &Genome, target: &Genome) -> Cigar; // =/X operations
    pub fn cs(&self, query: &Genome, target: &Genome) -> String;
}

pub struct Hit { pub aln: Alignment, pub score: i32, pub bits: f64, pub evalue: f64 }
```

The conventions would be mmkt's:

- *Options.* Each job takes an options struct with a `Default` (`AlignOptions`, `SearchOptions`,
  `IndexOptions`); each field's documentation names the FastGA or blastn option it matches, as mmkt's
  name FastK's.
- *Threads.* A `threads` field, where 0 means `default_threads()`: `$LSB_DJOB_NUMPROC` under LSF,
  otherwise every core. Each call runs on its own rayon pool.
- *Order.* Results come back in the same order at any thread count: alignments by query sequence and
  position, hits by query in input order and then by e-value. Output files are byte-identical whatever
  `-t` is, which FastGA's are not.
- *Coordinates.* 0-based and half-open on the forward strand of both sequences, with `reverse` for
  the strand. Writers convert: PAF as is, BLAST tables 1-based with the subject's start after its end on
  the minus strand, PSL as PSL.
- *Errors.* One `mmat::Error`; the command line uses anyhow.
- *Features.* `cli` (default) builds the command with clap; `mmst` adds SAM and CRAM output. The library
  alone, with `default-features = false`, depends on mmft, rayon, thiserror and memmap2.

== The command line

```sh
mmat align ilPieRapa1.fa.gz ilPieNapi1.fa.gz > rapa_napi.paf   # FastGA A B -paf
mmat align --cigar -t 16 -o rapa_napi.paf.gz A.fa.gz B.fa.gz    # CIGARs; BGZF output
mmat align genome.fa.gz > self.paf                               # a genome against itself
mmat align -f psl A.fa.gz B.fa.gz > out.psl

mmat search genes.fa genome.fa.gz > hits.tsv                    # dc-megablast, -outfmt 6 columns
mmat search --task megablast -e 1e-10 --cols 'std qlen slen qcovhsp' genes.fa genome.fa.gz
mmat place pieces.fa genome.fa.gz > placed.tsv                  # best place per piece, and how sure
mmat index genome.fa.gz                                          # genome.fa.gz.mmat, used when present

mmat compat FastGA -pafx -T8 A.fa B.fa                           # FastGA's own command line
```

#figure(
  table(
    columns: (1fr, 1fr, 1fr),
    align: left,
    [*Now*], [*mmat*], [*Library*],
    [`FAtoGDB`, `GIXmake`], [not needed (in memory)], [`Genome::open`],
    [`FastGA A B -paf`], [`mmat align A B`], [`align`, `align_each`, `paf::Writer`],
    [`FastGA A B -pafx`, `-pafm`], [`mmat align --cigar`], [`Alignment::cigar`],
    [`FastGA A B -psl`], [`mmat align -f psl`], [`psl::Writer`],
    [`FastGA A`], [`mmat align A`], [`align_self`],
    [`makeblastdb`], [not needed; `mmat index` for reuse], [`Index::build`, `save`, `open`],
    [`blastn -task dc-megablast -outfmt 6`], [`mmat search`], [`search`, `Hit`, `blast::Writer`],
    [`blastn ... -max_target_seqs 1`], [`mmat place`], [`place`, `Placement`],
  ),
  caption: [What mmat replaces, command by command.],
) <tab-cli>

`-h` gives a short usage with examples and `--help` the long form, as in the other mm\* tools. `mmat
compat FastGA` takes FastGA's arguments unchanged, as `mmkt compat` takes FastK's, so existing pipelines
(panteraGA's, for one) could switch by changing a program name.

= Who would use it <customers>

- *pante* (TE insertions between haplotypes and sister genomes) anchors the two flanks of every event
  in both genomes. Its pilot used minimap2 `asm5` on silver birch hap1 against hap2; panteraGA, the tool
  it is measured against, is built on FastGA. With the library it could anchor in-process instead of
  reading PAF.
- *poa* (organellar transfers): for plastid-derived regions in mitogenomes, dc-megablast at ≥ 80%
  identity found 132 of 143 plastid genes and minimap2 `asm20` found 81. That is the placement
  mode's first test set, with a known answer.
- *mito_structural_variation*, *oak_mito_structure*, *plant_organellar_database*: synteny from PAF.
  minimap2 without `-c` can report one loose chain over most of a genome as a single row (median match
  density 27.7% without `-c`, 91.4% with it, over 378 fern pairs). An aligner whose rows are always
  base-level alignments removes that trap.

Beyond these, blastn against Tree of Life assemblies is an everyday job (genes, primers, satellite
monomers, organellar fragments), done with `makeblastdb` on each assembly.

= What exists <prior>

#figure(
  text(size: 8.5pt, table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr),
    align: left,
    [], [*FastGA* 1.2], [*minimap2* 2.28], [*blastn* (BLAST+ 2.15)], [*LAST* 1542], [*MMseqs2* 17],
    [Job], [genome against genome], [reads; genomes with `asm` presets], [search with e-values], [genomes and search, with e-values], [protein and DNA search],
    [Seeds], [adaptive, from two sorted 40-mer tables], [minimizers, hash table], [exact or discontiguous words], [adaptive, from a suffix array], [k-mer prefilter],
    [Alignment], [Myers' wave; tracepoints], [chaining, then ksw2], [X-drop, ungapped then gapped], [gapped X-drop], [SIMD Smith–Waterman],
    [Index], [two on disk, 11–14 GB/Gbp], [in memory], [`makeblastdb`], [`lastdb`], [`createdb`],
    [Licence], [BSD-style, unnamed], [MIT], [public domain], [GPL-3.0-or-later], [MIT],
  )),
  caption: [The tools mmat would be compared with, from their papers, repositories and package
    metadata (read 5 December 2026).],
) <tab-prior>

*FastGA has no Rust port.* fastga-rs on crates.io builds the C program and runs it as a subprocess.
FastGA is by Gene Myers, the author of FastK, and is built from the same parts: it ships FastK's library,
and its index is sorted 40-mer tables made with MSD radix sorts, which mmkt already reproduces for
FastK. *minimap2 is already in Rust*: rammap (Wang lab) mirrors its options and aims at identical
output; cdet used it before replacing it with a narrower placer that ran 57 times faster. *LAST* (Frith
lab; Kiełbasa et al. 2011) introduced adaptive seeds and does both of mmat's jobs with e-values, but is
GPL and C++, with a suffix-array database per genome. *MMseqs2* searches DNA as well as protein, but
is built for many queries against many sequences. LexicMap (Shen, Lees & Iqbal 2025) is fast BLAST-like
search for prokaryotic genome collections.

= How it would be tested <tests>

The same harness as mmkt against FastK (the `testing` skill's golden and differential pattern), with
every difference found turned into a regression test:

+ *Identical to FastGA.* PAF lines equal to FastGA 1.2's once sorted, on the three pairs above and a
  genome against itself; earlier, seed and chain counts equal to `FastGA -v`'s ("Total seeds", "Total
  hits over 85bp").
+ *Same output at any thread count.* mmat's PAF byte-identical at 1, 2, 4, 8 and 16 threads.
+ *Differential fuzzing.* Random genome pairs with planted similar regions of chosen length and
  divergence (the FastGA paper's design: regions of 100 bp–5 kb, 1–65% divergence), run as LSF arrays,
  against FastGA for alignments and against dc-megablast for which regions are found.
+ *Placement.* The 2,000 pieces above: at least 1,964 found (99% of dc-megablast's 1,984), the same
  best place for at least 99% of the pieces both find, e-values within a factor of two for the same
  hit. poa's set: at least 132 of 143 plastid genes.
+ *Speed and memory.* Same node and threads as the baselines, everything included: at most half
  FastGA's wall time and no more memory on both genome pairs; at most a tenth of dc-megablast's time.

= Risks <risks>

+ *The aligner port.* FastGA's output depends on its wave aligner's choices: where an alignment starts
  and stops, and which of equal paths it takes. `align.c` is 7,133 lines of C, against 5,298 for the
  rest of `FastGA.c`, and the identical-output gate makes the port all or nothing. Port it function by
  function, with differential tests on small pairs from the first day.
+ *Speed headroom.* Twice FastGA's speed is reachable on the butterflies from scheduling and the
  in-memory index alone; on the bats it also needs a cheaper aligner, which stage 0's profile will show
  is possible or not. mmkt's gains over FastK were 1.0–2.2 times in counting, depending on memory.
+ *Memory on large genomes.* Two 10 Gb plant genomes need the index built and merged in many parts;
  the number of parts trades memory for repeated passes over the genomes.
+ *Matching blastn.* Its heuristics (two-hit windows, HSP culling and containment, X-drop variants)
  shape which weak hits survive. The gate is sensitivity and the same best place, not identical
  tables.
+ *Licences.* FastGA's notice is BSD-style text without a name ("All rights reserved", three
  conditions); a port keeps it, as mmkt keeps FastK's in `LICENSE-FastK`. BLAST+ is public domain;
  block-aligner is MIT. LAST is GPL, so mmat would take ideas from it, not code.

= Plan <plan>

Sizes are lines of Rust, estimated from the C each stage replaces.

#figure(
  table(
    columns: (auto, 1fr, 1fr, auto),
    align: (center, left, left, right),
    [*Stage*], [*What*], [*Gate*], [*Size*],
    [0], [Harness: FastGA and blastn runners, PAF and BLAST comparison, simulated pairs; profile of FastGA's last phase], [—], [300 (shell, Python)],
    [1], [Core: `Genome`, `Alignment`, writers, the ordered parallel driver, the command skeleton], [round trips; same output at any `-t`], [800–1,200],
    [2], [Genome seeds: syncmer tables in memory in parts, adaptive merge, chains], [seed and chain counts = `FastGA -v`], [1,500–2,500],
    [3], [FastGA's aligner, tracepoints, PAF and PSL; `mmat align`, `compat`], [PAF = FastGA's on all pairs; fuzzing clean; ≥ 2× faster], [3,000–4,000],
    [4], [Search: query seed tables, two-hit, X-drop, e-values; `search`, `place`], [≥ 1,964 of 2,000 pieces; poa's 132 of 143; ≥ 10× faster than dc-megablast], [2,000–2,500],
    [5], [`mmat index`, SAM/CRAM through mmst, documentation, release], [relcheck], [800],
  ),
  caption: [Stages, each ending on a gate measured against FastGA or blastn.],
) <tab-plan>

Stages 1–3 are the faster FastGA; stage 4 is the BLAST-like half. Stage 4 needs only stage 1, so it can
come second instead of fourth.

= Decisions <decisions>

These were put to you with this sketch, and you took the first option of each on 5 December 2026:
search first, identical to FastGA, the command names as below, and the repository at
`/software/team301/mmat`. The repository's `PLAN.md` follows the stages from there.

+ *Order.* Your aim puts the faster FastGA first (stages 1, 2, 3, 4). Search first (stages 1, 4, 2, 3)
  would give a usable tool sooner, since poa could use it after two stages, and it puts off the riskiest
  part, the all-or-nothing aligner port. It would also exercise the shared core on the simpler job
  first. I would do search first, but either works.
+ *Gate for the genome job.* Identical to FastGA, as mmkt is to FastK, which makes "faster" a claim
  about the same alignments. The alternative, "at least as sensitive" with freedom in the aligner,
  allows larger speed-ups but leaves no single right answer to test against.
+ *Names.* Commands `align`, `search`, `place`, `index` and `compat`; `mmat` is free on crates.io and
  bioconda (checked 5 December 2026).
+ *Home.* A git repository at `/software/team301/mmat` (later `ARU-life-sciences/mmat`), and a hub
  project file of its own. mmkt's k ≤ 64 change is no longer needed for mmat, which would keep its 40-mers in
  its own packed form.

= Sources <sources>

- FastGA: Myers, Durbin & Zhou, _Bioinformatics Advances_ 5:vbaf238 (2025); README and usage of FastGA
  1.2; line counts from its source.
- blastn and dc-megablast: Camacho et al., _BMC Bioinformatics_ 10:421 (2009); spaced seeds: Ma, Tromp
  & Li, _Bioinformatics_ 18:440 (2002).
- `-max_target_seqs 1`: Shah, Nute, Warnow & Pop, _Bioinformatics_ 35:1613 (2019).
- LAST: Kiełbasa, Wan, Sato, Horton & Frith, _Genome Research_ 21:487 (2011). MMseqs2: Steinegger &
  Söding, _Nature Biotechnology_ 35:1026 (2017). LexicMap: Shen, Lees & Iqbal, _Nature Biotechnology_
  (2025).
- block-aligner: Liu & Steinegger, _Bioinformatics_ 39:btad487 (2023).
- Customer numbers: the pante, poa and mito_structural_variation project notes in the hub.
