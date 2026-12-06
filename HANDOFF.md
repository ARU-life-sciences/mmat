# mmat: handoff (5 December 2026)

> **Superseded by `PLAN.md`** (5 December 2026, evening): the user took the four decisions below
> (search first; identical to FastGA; names as proposed; repository here), stage 1 is done, and `PLAN.md`
> is the living plan. This file is kept for its FastGA facts and baseline numbers.

Written by the session that scoped mmat; it started in `/software/team301/cdet` and was branched as "mmat"
(session `31100b48-1a2d-41a2-806a-c069c7d0316d`). Read this, then `docs/scope.pdf`, before doing anything.

## The project

The user's aim, in their words: "an alignment tool which is faster than FastGA, but can potentially also match
blast for piece placement. I want it to have a very friendly Rust library API and command line tool in the
spirit of mmkt, mmst, mmft."

So mmat ("my minimal alignment toolkit") is one pure-Rust library and one binary for two jobs:

1. **Align two genomes** (or one against itself): FastGA's job. Target: the same alignments as FastGA 1.2
   (PAF lines identical once sorted), at most half its wall time at 8 threads, no more memory, no index files.
2. **Place pieces in a genome** (genes, contigs, monomers, organellar fragments, 50 bp to 100 kb): blastn
   dc-megablast's job. Target: at least 99% of the pieces dc-megablast places, same best place, e-values within
   2x, at most a tenth of its time, no `makeblastdb`.

## Where it stands

- **Done:** scoping, baselines on the farm, and a design sketch (`docs/scope.typ` -> `docs/scope.pdf`, 7 pages):
  targets, baselines, where speed and sensitivity would come from, the library API, the CLI, tests, risks,
  plan, decisions. Read it; it is the spec.
- **No code yet.** `/software/team301/mmat` is not a git repo yet and has no hub file (`hub show mmat` is empty).
- **Waiting on the user (section "Decisions for you" in the PDF), none answered yet:**
  1. Order: FastGA half first (stages 1, 2, 3, 4; the user's stated priority) or search first (1, 4, 2, 3;
     the scoping session recommended this: usable sooner, defers the riskiest part).
  2. Gate for the genome job: byte-identical to FastGA once sorted (recommended), or "at least as sensitive".
  3. Command names: `align`, `search`, `place`, `index`, `compat`.
  4. Home: `git init` here (GitHub `ARU-life-sciences/mmat` later) and a hub project file.
- **One job pending at handoff:** LSF job 3078 `mmat_search2` (LAST and MMseqs2 on the 2,000-piece set). Nobody
  is watching it. Check with `bjstat 3078`; if it is gone from bjobs, look at `bench/query/times.tsv` and
  `bench/query/found.tsv` for `lastdb`, `lastal`, `mmseqs` rows and `bench/logs/mmat_search2.3078.*`.
  Then:
  1. `cd /software/team301/mmat/docs && python3 -I make_tables.py /lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench bench`
     (adds LAST and MMseqs2 rows to `bench/search.tsv`);
  2. in `scope.typ`, replace the holding sentence "LAST and MMseqs2 are queued on the same set and will be added
     here." with a sentence or two on what they found and how fast;
  3. `typst compile scope.typ`; tell the user the path (`figs -w docs/scope.pdf`).
  If it failed (e.g. MMseqs2 on chromosome-length targets, or MEMLIMIT), say so in the text and fix or drop it.

## Files

`/software/team301/mmat/`
- `HANDOFF.md`: this file.
- `docs/scope.typ`, `docs/scope.pdf`: the design sketch (house typst style `@local/report:0.1.0`).
- `docs/make_tables.py`: builds `docs/bench/{genomes,phases,search,threads}.tsv` from the Lustre outputs;
  the report reads those TSVs (never copy numbers by hand).

`/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench/` (submit jobs from here)
- `bench.sh CASE` (napi | pieris | bats | query): FastGA vs minimap2 asm5/asm20 on a genome pair, or the
  search case (blastn megablast/dc-megablast, minimap2 asm20/sr, FastGA). Genome paths are in the script.
- `search2.sh`: LAST (lastdb + lastal, defaults, BlastTab) and MMseqs2 easy-search on the query case.
- `threads.sh`: FastGA on the napi pair at 8, 4, 2, 1, 8 threads (`threads/threads.tsv`).
- `trace.sh`: FastGA with time-stamped stderr and `ps` every 2 s (`trace/`).
- `paf_cov.py`: PAF -> n, aligned bp, identity, query/target coverage (all, and alignments >= 1 kb).
- Per case: `times.tsv`, `coverage.tsv` (genome pairs), `found.tsv` (query), `*.log`, `*.time`, PAFs cut to 12
  columns and gzipped (FastGA's are reference outputs for tests). `query/queries.fa` is the 2,000-piece set;
  `query/*.out` the full outputs of each search tool.

Sibling tools to copy the style from (read their `lib.rs` front pages first):
- mmkt: `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmkt` (the closest model: "based on FastK, compatible,
  faster"; `src/lib.rs` "Conventions"; `src/bin/mmkt/{main,help,compat}.rs`; `src/radix.rs`; `LICENSE-FastK`;
  `PLAN.md` "Deliberate differences").
- mmst: `/software/team301/mmst` (Quick start + Cookbook doc layout; `Want` options; `par.rs`).
- mmft: `/software/team301/mmft` (library behind a `cli` feature; `fastq_map`/`scan` parallel callbacks with
  results in input order). mmat reads FASTA with `mmft = { version = "0.6", default-features = false }`.

## Numbers (8 threads, AMD EPYC 7713; full tables in the PDF)

- napi pair (ilPieNapi1.2 vs ilPieNapi4.1, ~300 Mb each): FastGA 145 s, 494 CPU s, 0.95 GB, 578,204
  alignments, 90.8% of the query covered; minimap2 asm5 1,288 s / 12.9 GB / 42.0%; asm20 1,039 s / 13.6 GB / 74.9%.
- pieris pair (P. rapae ilPieRapa1.1 vs P. napi ilPieNapi1.2): FastGA 140 s, 0.95 GB, 58.7%; asm5 745 s, 2.6%;
  asm20 498 s, 17.3%.
- bats (Vespertilio GCA_963924515.1 vs Plecotus GCA_963455305.1, ~2.2 Gb each): FastGA 466 s, 2,235 CPU s, 4.6
  GB (its PAF was not kept); minimap2 asm5 stopped after ~7 h with 6 query sequences aligned.
- 2,000 x 1 kb P. rapae pieces in P. napi, found (alignment >= 100 columns; e <= 1e-10 where there are e-values):
  dc-megablast 1,984 in 409 s (10.6 GB, + 4.6 s makeblastdb); megablast 1,908 in 58 s; minimap2 sr 1,825 in
  8 s; FastGA 1,696 in 19 s; minimap2 asm20 730 in 9 s.
- FastGA phases (napi / bats wall s, cores): pack 2.7 / 16.2; index 22.0 (5.1) / 141.2 (4.7); seed merge 5.4
  (6.5) / 28.3 (7.0); seed sort + chain + align 109.1 (3.1) / 257.1 (5.2); PAF 2.4 / 9.4; other 3.4 / 13.9.
  So: the last phase is 75% of the napi run at 3 of 8 cores; the index is 30% of the bats run.
- FastGA threads (napi): 1, 2, 4, 8 threads = 530, 223, 152, 113 s; 3.9 cores busy at 8.

## FastGA facts learned (not obvious from its docs)

- Farm module `fastga/1.2-c1` is a Singularity wrapper; FastGA calls FAtoGDB, GIXmake and ALNtoPAF as separate
  programs. Usage (1.2): `FastGA [-vk] [-T8] [-P$TMPDIR] [-paf|-pafx|-pafm|-psl|-1:out.1aln] [-f10] [-c85]
  [-s1000] [-l100] [-i.7] A [B]`. There is no `-S` in 1.2. PAF tags: `dv:f:` and `df:i:`; MAPQ 255.
- Its `-v` "Total Resources" line leaves out the GDB and GIX phases (separate programs): add the phase lines
  up instead. ALNtoPAF's CPU is not counted at all.
- Output is deterministic: the same lines at every thread count (identical once sorted), and the same order at
  a given thread count (1 and 2 threads also give the same order). So "sorted PAF identical" is a valid gate.
- Timing varies ~25% between nodes of the same type (napi 145 s vs 112 s): time FastGA and mmat in the same job.
- Temp dir peak 6.3 GB for the napi pair (0.6 GB of it the FASTA copies); README says 11–14 GB per Gbp.
- Source: github.com/thegenemyers/FASTGA. `align.c` 7,133 lines, `FastGA.c` 5,298, `ONElib.c` 4,202. Licence is
  BSD-style text with no name ("All rights reserved", three conditions): keep it as `LICENSE-FastGA`, as mmkt
  keeps `LICENSE-FastK`. Not kept locally: download into its own new directory (untrusted; `python3 -I` for
  anything that parses it).
- BLAST+ is a US government work (public domain): its lambda/K/H tables and effective-length code can be ported
  for e-values. LAST is GPL-3.0-or-later (ideas only, no code). MMseqs2 is MIT. block-aligner is MIT.

## Steps

Ask the user the four decisions first. Then, in the order they choose:

0. **Set up.** `git init` (commit only when the user asks); `hub new mmat` and fill it in (Goal, Now, Next,
   Blocked on, Useful elsewhere, Links), `hub save mmat "..."`. Cargo crate like mmkt: edition 2024, rust-version
   1.88, MIT, `cli` default feature (clap), library deps mmft (no default features), rayon, thiserror, memmap2;
   anyhow for the binary. Build and test as LSF jobs (`bq -m 8G -n 4 -t 1h -- 'cargo build --release && cargo
   test'`), one shared target dir.
   **Stage 0, harness and profile:** a FastGA runner and sorted-PAF comparison, blastn runner and BLAST-table
   comparison, simulated pairs with planted regions (100 bp–5 kb, 1–65% divergence), all as LSF arrays (load
   the `testing` skill; copy mmkt's harness). Profile FastGA's last phase (build FastGA from source on Lustre so
   perf sees the symbols); that decides whether 2x on the bats needs aligner changes (it needs ~1/8 less CPU in
   that phase on top of full core use and an in-memory index).
1. **Core:** `Genome` (mmft reading, 2-bit packing, names, N gaps, soft masks), `Alignment`/`Span`/`Hit`, PAF and
   BLAST-table writers, a parallel driver that returns results in a fixed order whatever the thread count, the
   command skeleton with `-h` examples. Gate: round trips; byte-identical output at any `-t`.
2. **Genome seeds:** (12,8)-syncmer 40-mer tables built in memory in parts by prefix (radix sort), FastGA's
   adaptive seed merge (cutoff `-f` 10), diagonal bands, chains (`-c` 85, `-s` 1000). Gate: "Total seeds" and
   "Total hits over 85bp" equal to `FastGA -v` on all pairs.
3. **FastGA's aligner, ported** function by function (`align.c`), tracepoints (100 bp panels), PAF and PSL,
   `mmat align`, `mmat compat FastGA ARGS`. Gate: sorted PAF identical to FastGA's on napi, pieris, bats and a
   self-alignment; fuzzing clean; >= 2x faster at 8 threads in the same job; memory <= FastGA's.
4. **Search:** seed table of the queries with blastn's discontiguous templates, the genome streamed through it on
   all threads, two-hit window, ungapped then gapped affine X-drop (block-aligner or own SIMD), BLAST's
   Karlin–Altschul tables and length adjustment, DUST on queries (mmft's sdust); `mmat search` (outfmt-6
   columns) and `mmat place` (best hit, query coverage, e-value, runner-up bits, unique flag). Gate: >= 1,964 of
   the 2,000 pieces; same best place as dc-megablast for >= 99% of shared pieces; e-values within 2x; poa's MTPT
   set >= 132 of 143 plastid genes (ask the poa project for the set: ~/hub/projects/poa.md, repo
   Euphrasiologist/poa); >= 10x faster than dc-megablast.
5. **`mmat index`** (target seed table in one memory-mapped file), SAM/CRAM via mmst (feature), docs (Quick start
   + Cookbook as mmst), release with the `release` skill and `relcheck` (release names from the goat-cli genus
   command in ~/.claude/CLAUDE.md).

Estimated sizes (lines of Rust): stage 1 800–1,200; 2 1,500–2,500; 3 3,000–4,000; 4 2,000–2,500; 5 800.

## Rules that bite here (all in ~/.claude/CLAUDE.md)

Jobs with `bq`/`bdone`, submitted from Lustre, `TMPDIR=/tmp` inside jobs; nothing heavy on the head node; never
write to /tmp directly; the team's Lustre file-count quota is nearly full (few files, clean up); reports in
typst, prose not bullets; `hub` skill for the project file; no commits or pushes unless asked; confirm every
outward step (GitHub, crates.io, bioconda).
