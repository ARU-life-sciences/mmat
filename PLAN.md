# mmat plan

The living plan: what mmat is for, the decisions taken, the stages with their gates and where each
stands. The design sketch is `docs/scope.pdf` (from `docs/scope.typ`); `HANDOFF.md` is the scoping
session's handoff, kept for its FastGA facts.

## Aim

One pure-Rust library and one command, `mmat`, for two jobs:

1. **Align two genomes** (or one with itself): FastGA 1.2's alignments (PAF lines identical once
   sorted), in at most half its wall time at 8 threads, no more memory, no index files.
2. **Place pieces in a genome** (50 bp to 100 kb): at least 99% of the pieces blastn dc-megablast places,
   the same best place, e-values within 2x, in at most a tenth of its time, with no `makeblastdb`.

## Decisions (the user, 5 December 2026)

- **Order: search first.** Stages 1, 4, 2, 3, 5: placement is usable sooner, and the all-or-nothing
  port of FastGA's aligner comes later.
- **Gate for the genome job: identical to FastGA** once sorted, as mmkt is to FastK.
- **Commands:** `align`, `search`, `place`, `index`, `compat`.
- **Home:** this git repository (`/software/team301/mmat`; GitHub `ARU-life-sciences/mmat` later), hub
  project `mmat`. Benchmark data and job logs stay on Lustre:
  `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench` (submit jobs from there).

## Stages

| Stage | What | Gate | Status |
|---|---|---|---|
| 0 | Harness: blastn runner and BLAST-table comparison; FastGA runner and sorted-PAF comparison; simulated pairs; profile of FastGA's last phase | — | search half next; FastGA half before stage 2 |
| 1 | Core: `Genome`, `Alignment`/`Cigar`/`Hit`, PAF and BLAST writers, ordered parallel driver, command skeleton | round trips; same output at any `-t` | **done** (5 Dec 2026) |
| 4 | Search: query seed tables, two-hit, X-drop, e-values; `search`, `place` | ≥ 1,964 of 2,000 pieces; same best place ≥ 99%; e-values within 2x; poa's ≥ 132 of 143; ≥ 10x faster than dc-megablast | **gate met** (5 Dec 2026); search's last 9 lines at chunk edges to do |
| 2 | Genome seeds: syncmer tables in memory in parts, adaptive merge, chains | seed and chain counts = `FastGA -v` | |
| 3 | FastGA's aligner, tracepoints, PAF and PSL; `align`, `compat` | sorted PAF = FastGA's on all pairs; fuzzing clean; ≥ 2x faster | |
| 5 | `index`, SAM/CRAM through mmst, docs, release | relcheck | |

## Stage 1: what was built, and choices made

- `Genome`: read with mmft (FASTA, FASTQ, GenBank/EMBL; plain, gzip, BGZF, zstd), bases packed two
  bits each (a=0 c=1 g=2 t=3, first base in the highest bits, each sequence starting on a new u64 word,
  one zero word at the end), runs of one non-acgt letter (`Run`, upper case) and lower-case ranges
  kept, so `letters` gives the input back exactly. Non-acgt letters pack as a (0). **Check in stage
  2** what FAtoGDB does with non-acgt letters other than N, and match it.
  _P. napi_ ilPieNapi1.2 (319 Mb, gz): read in 1.3 s, 0.2 GB peak; GC and masked % equal `mmft stats`.
- `Alignment`: query and target `Span`s (forward strand, 0-based half-open), `reverse`, and a private
  path, a CIGAR for now. `cigar()`, `counts()` and `cs()` take the two genomes so that stage 3 can add
  tracepoint paths (filled in from the sequences) without changing the API.
- PAF writer: minimap2's columns (10 = matches, 11 = columns), MAPQ 255, `NM:i:`, optional `cg:Z:`
  (`=X` or `M`) and `cs:Z:`. **FastGA's columns differ** (seen in its output): column 11 =
  (query span + target span) / 2, column 10 = column 11 - diffs / 2, `df:i:` = diffs, `dv:f:` from a
  formula still to be read in ALNtoPAF. Stage 3 adds a FastGA style.
- BLAST tabular writer: numbers formatted as BLAST+ does (`CAlignFormatUtil::GetScoreString`, then
  `CBlastTabularInfo::SetScores`): e-value `0.0` below 1e-180, `%.2e` below 0.0009, then `%4.3f`,
  `%3.2f`, `%2.1f`, `%2.0f`; bits `%5.3e` above 99999, `(long)bits` as `%3ld` above 99.9, else
  `%4.1f` (so ` 9.5`, with a space); pident `%.3f` of matches / length * 100.
- `par::ordered`: work on N threads, results handed back in item order; the first error in item order
  wins, so a run fails the same way at any thread count.

## Stage 4: search and place

Test set: `bench/query/queries.fa` (2,000 1-kb _P. rapae_ pieces) against _P. napi_ ilPieNapi1.2;
dc-megablast's full output is `bench/query/blastn_dcmega.out`. Harnesses in `bench/` (README there).

**`mmat search`** is a port of `blastn -task dc-megablast` meant to give its output byte for byte:
the 11-of-18 coding template, two hits within 40 on a diagonal, BLAST's ungapped and gapped X-drops
(`s_BlastAlignPackedNucl` for the preliminary score, `ALIGN_EX` for the traceback), its containment
tests, purges of common endpoints, re-evaluation, Karlin-Altschul values and length adjustment, the
round-down of odd scores (reward 2: the e-value uses `score & !1`, bits the raw score), and its orders
for hits (`s_EvalueCompareHSPLists`, `s_EvalueCompareHSPs`). The genome is searched in 1 Mb chunks on
all threads; each chunk first rebuilds the two-hit state of the stretch before it, so a chunk sees
what one pass along the sequence would.

Results (job 22098, node-14-26, 8 threads, blastn 2.16.0 rerun in the same job):
4,260,824 of 4,260,830 lines identical, 1,994 of 2,000 pieces identical; found, same best place and
e-values agree for all 1,984 pieces both find. 3:04 to 3:18 wall against blastn's 8:42.
poa's plastid-to-mitochondrion set (five species, `bench/mtpt.sh`, job 22157): output identical to
blastn's for all five, so poa's 132 of 143 genes holds.

**The 9 differing lines** (6 only in blastn, 3 only in mmat) all lie at mmat's 1 Mb chunk edges.
BLAST runs the traceback once per subject sequence, on the preliminary alignments merged from all of
its chunks (`Blast_HSPListsMerge`; its chunks are `MAX_DBSEQ_LEN` long with a 100-letter overlap; the
value, believed 5,000,000, is not in the source excerpt at hand). mmat traces per 1 Mb chunk. Where a
weaker alignment's traceback runs into a stronger one, BLAST cuts it back and re-scores it (score 83
for LR990593.1_9555001-9556000 at FR997716.1:9437120-9437207); mmat meets the two only when merging
chunks, and drops the weaker. The fix: the preliminary stage per chunk, then the traceback stage per
query and sequence on the merged list, as BLAST does (and check its chunk edges and two-hit resets).

**`mmat place`** gives each piece's best place, the bits of its best place elsewhere and how many
places pass `-e` (preliminary alignments over the cutoff), fast:
the same seeds and preliminary stage, but each preliminary alignment is extended from the two ends of
its ungapped hit (not from its middle as BLAST does), and only candidates are traced: the 64 best
preliminary alignments by score and the 16 best loci (`-k`; loci chain alignments in order along
query and genome within 3,000 letters, since the preliminary X-drop of 33 splits what the traceback's
110 joins). Results (same job): blastn's best place for 1,971 of 1,980 pieces (99.55%), all 1,980
found, e-values within 2x for 99.95%; 28.9 s wall, 208 CPU seconds, so 18 times faster than blastn
and its `makeblastdb`.

What was tried for `place` and measured on the full set: ranking by ungapped hits alone (no
preliminary stage) is fast but finds the best place for only 92 to 97% (a diverged orthologous copy
often has weaker single hits than repeat copies, and only the gapped extension shows it is the
longest); skipping the extension for isolated hits, 97 to 98%. Speed came from prefetching the
lookup reads in the scan and putting the lookup on 2 MB pages (the scan fell from 30% to 9% of the
time), sorting word hits by diagonal before the two-hit stage, and a DP loop with one array of
columns and no branches on the X-drop test (6.7 to 4.1 ns a cell; tested against the first port).

## Builds

`cargo build`/`cargo test` run on farm22-agentic1 (52 cores; `-j 8`), outside Claude's sandbox
because the repository and `CARGO_HOME` are on /software. Timings and anything heavier go to LSF with
`bq`, from the Lustre bench directory.
