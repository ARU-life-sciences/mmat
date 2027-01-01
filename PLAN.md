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
| 4 | Search: query seed tables, two-hit, X-drop, e-values; `search`, `place` | ≥ 1,964 of 2,000 pieces; same best place ≥ 99%; e-values within 2x; poa's ≥ 132 of 143; ≥ 10x faster than dc-megablast | **gate met** (5 Dec 2026); search identical to blastn, all lines (6 Dec) |
| 2 | Genome seeds: syncmer tables in memory in parts, adaptive merge, chains | seed and chain counts = `FastGA -v` | **gate met** (6 Dec 2026): all counts equal on four genome pairs and the test fixtures; speed and memory still short of stage 3's targets |
| 3 | FastGA's aligner, tracepoints, PAF and PSL; `align`, `compat` | sorted PAF = FastGA's on all pairs; fuzzing clean; ≥ 2x faster | **gate met** (8 Dec 2026, steps 1-10): sorted PAF and `-v` counts = FastGA's on all four pairs; wave fuzzing clean; 2.5 to 4.3x faster at 8 threads. **CIGARs, PSL and `compat`** (9 Dec, step 13): sorted `-pafx`, `-pafm` and `-psl` = FastGA's on all four pairs |
| 5 | `index`, SAM/CRAM through mmst, docs, release | relcheck | |
| 6 | `net`: one-to-one chains of two haplotypes' alignments, for mmhap; `--paftools` | planted duplication: one copy kept; `--paftools` = paftools.js call's R lines on birch; one-to-one on both genomes | **gate met** (28 Dec 2026), on branch `net` |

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
for hits (`s_EvalueCompareHSPLists`, `s_EvalueCompareHSPs`). The genome is searched in 1 Mb pieces on
all threads up to the preliminary (score-only) gapped stage; each piece first rebuilds the two-hit
state of the stretch before it, so a piece sees what one pass along the sequence would. Then, as
BLAST does, the traceback stage runs once per query strand and genome sequence, on the preliminary
alignments from all of the sequence's pieces, after redoing across piece edges what BLAST does within
a chunk (the containment test, in BLAST's order of ungapped alignments, then the purge of common
endpoints). It reads the sequence in windows around each alignment: the query and 3,000 letters
either side, all that `AdjustSubjectRange` lets the traceback use.

Results (job 81208, node-14-18, 8 threads, against blastn 2.16.0's output, which its rerun in job
22098 reproduced byte for byte): **byte-identical, all 4,260,830 lines of all 2,000 pieces** (also job
78742). 4:04 and 3:52 wall (1,767 and 1,721 CPU seconds, 1.28 GB) against 3:54 and 4:07 (1,774 and
1,775, 1.23 GB) for the build before BLAST's chunks were imitated, run alternately on the same node; that
build gave 3:39 and 3:45 on node-14-15 (job 69283), and an earlier one 3:04 to 3:18 against blastn's 8:42
on node-14-26 (job 22098). poa's plastid-to-mitochondrion set (five species, `bench/mtpt.sh`, jobs
22157, 69285 and 78744): output identical to blastn's for all five, so poa's 132 of 143 genes holds.

**Piece edges** (fixed 6 Dec 2026). mmat used to trace per piece, and 9 lines differed, all at piece
edges. Where a weaker alignment's traceback runs into a better one, BLAST cuts it back and rescores
it (score 83 for LR990593.1_9555001-9556000 at FR997716.1:9437120-9437207); mmat met the two only
when merging pieces, and dropped the weaker. And an alignment seeded in two pieces could be traced
from another start (same score, another path). The test `hits_do_not_depend_on_where_pieces_start`
holds the first case (the query and 600 letters of FR997716.1); it fails on the per-piece code. The
first build of this used 21% more CPU than the one before (run alternately on one node): decoding each
traceback's window a letter at a time took 14% of the time, until `Genome::codes` unpacked a word
at a time.

**BLAST's chunks and skipped hits** (closed 6 Dec 2026). Two differences from BLAST that the data
never showed are closed, each with a test that fails on the code before. BLAST searches a sequence of
more than `MAX_DBSEQ_LEN` letters (5,000,000, `include/algo/blast/core/blast_gapalign.h`) in chunks
overlapping by `DBSEQ_CHUNK_OVERLAP` (100, `blast_hits.h`), which start at multiples of 4,999,900
(`s_GetNextSubjectChunk`): each starts its two-hit table afresh and bounds its extensions, and its
alignments that meet the previous chunk's in the overlap are merged with them (`Blast_HSPListsMerge`,
`s_BlastMergeTwoHSPs`). mmat's pieces now lie within those chunks, and the chunks' alignments are
merged as BLAST merges them. An alignment merged across 4,999,900 is traced from the better half's
start, so blastn gives the span and score mmat gave but another path (74.719% identity where mmat had
74.666%; `alignments_across_blast_chunks_are_merged_as_blast_does`). Fuzzing with copies planted
across chunk boundaries found 3 such cases in 729 before, none in 731 after. And a piece now keeps the
ungapped alignments it skipped as inside one of its alignments: if that alignment is dropped as inside
a better one from the next piece, the skipped one is extended after all, as BLAST, seeing both in one
pass, extends it (`a_skipped_hit_is_extended_if_its_container_goes`, where mmat lacked blastn's fifth
line). Of 3,272 cases screened across piece edges, 2 brought a seed back and 1 changed the output, to
blastn's; in the 2,000 pieces no seed is brought back. Keeping the skipped seeds costs 0.05 GB.

**BLAST's containment tree** (closed 9 Dec 2026). One difference had nothing to do with pieces: with
queries rich in tandem repeats (`bench/search_fuzz.py repeat`), 27 of 1,050 cases differed from
blastn by one or two lines (kept in `bench/fuzz/repeat_open.tar.gz`). It came from BLAST's interval
tree, which mmat had taken for a plain set of the alignments found so far. `BlastIntervalTreeAddHSP`
(`eQueryAndSubject`, in the preliminary stage, the traceback and the last containment pass) does not
put an alignment in the tree if one already there shares its start or its end (in query and
subject) and is better (by score, then the shorter on the query, then on the subject), and takes out
those it beats; the alignment stays in the list all the same. So when a traceback runs on to the end
of a better alignment (to be cut back later by the purge of common endpoints), what lies inside it
is still extended. mmat's index now does the same (`BoxIndex::add`). With it all 27 open cases give
blastn's output (jobs 563010 and 564018), the 2,000 pieces stay byte-identical (job 561849, 2:47 at 8
threads), and the dc-megablast fuzz cases are all identical (see below). It mattered more for the
one-hit tasks, where it was most of the differences.

**blastn's other tasks** (9 Dec 2026). `--task blastn` and `--task blastn-short` (`Task::Blastn`,
`Task::BlastnShort`; `mmat place` takes `--task` too) give blastn 2.16.0's `-task blastn` and
`-task blastn-short` output. Each task is a set of blastn's settings (`Spec`: word and template,
two-hit window or one hit, scores, gap costs, X-drops, minimum diagonal separation, DUST, e-value),
which the genome index can serve as well. blastn has words of 11 and blastn-short of 7, both seeded
by one hit (`s_BlastnDiagTableExtendInitialHit` with no window: a hit is skipped if its diagonal's
last extension reaches past it, and an extension that passes leaves the diagonal at its end, one
that fails at the word's end); blastn's ungapped extensions are first scored four letters at a time
(`s_NuclUngappedExtend`, redone exactly only if within 80% of the cutoff); scores are 2/-3 for blastn
and 1/-3 for blastn-short, gaps 5 + 2k for both (beyond blastn-short's table, so it takes the
ungapped λ, K and H with β 0); the ungapped Karlin values are per query strand (on the reverse
complement's letter counts for the minus strand), which orders blastn-short's many equal hits;
alignments within 50 diagonals can contain each other (6 for dc-megablast); blastn-short has no DUST
and an e-value cutoff of 1000. Three differences found on the way lay in code all tasks share and
are fixed: BLAST's containment tree (above); BLAST's drop of preliminary alignments whose e-value
misses `-evalue` before the traceback (`s_Blast_HSPListReapByPrelimEvalue`: with scores of 2 the
e-value rounds an odd cutoff score down, so an alignment scoring just the cutoff goes, and with it
what its traceback would have found; `one_hit_tasks_give_blastns_output` holds a case); and the
order in which the purge of common endpoints leaves the alignments it cuts back (each goes to just
past those still in play, so the last cut comes first), which decides between two that tie after
rescoring (3 lines of blastn's 6,340,285, in two pieces; the test holds one).

Results, the 2,000 pieces at `-evalue 1e-10` against blastn's output for each task (jobs 450267,
450269, 450265 for megablast's), with the build that has all three fixes (`mmat-t4`): dc-megablast
byte-identical, all 4,260,830 lines (job 565607, 2:59 at 8 threads); blastn 6,340,283 of 6,340,285
lines identical (job 565604; 1,999 of 2,000 pieces identical, the gate passes); blastn-short
byte-identical, all 3,247,269 lines (job 565605, 45:38 at 8 threads). blastn's two lines are one piece, LR990594.1_6539001-6540000, whose alignments
ending at its first letter (minus strand) blastn itself gives two ways: alone, or with one letter
per batch (`BATCH_SIZE=1000`), as 12-183 (74.011%, the baseline's); with the 99 pieces after it in a
batch (queries 400-499, or all in one batch), as 1-183 (72.362%, mmat's), with the same score.
blastn's result thus depends on which pieces share its query batch (likely through its ungapped
extension, which reads four letters at a time past the query's end into the next query of the
batch); mmat does not imitate blastn's batches. Fuzzing (8 jobs of 25 seeds per mode and task, one
thread): every case identical to blastn for all three tasks, in all four modes (`chunk`, `edge`,
`repeat`, `short`: 800 cases per task, jobs 565608-565619), and the 27 open cases (565622); v0.1.0
differs from blastn in 5 of the 200 dc-megablast `repeat` cases, the new build in none. Times on one
EPYC 7713 node, 16 threads (jobs 564027-564029; the build before the last fix, the same speed):
blastn 7:41 (makeblastdb 3 s) against mmat 2:45 and 2:39; dc-megablast 5:08 against 1:48 and 1:51;
blastn-short 37:56 against mmat 40:06
(job 564028): no faster than blastn, and mmat's CPU time is the higher (24,984 s against 19,799);
its words of 7 give many more one-hit extensions, a place to look for speed.

**megablast** (9 Dec 2026). `--task megablast` (`Task::Megablast`, blastn's default task; `mmat
place` takes it too) gives blastn 2.16.0's `-task megablast` output. It differs from the other tasks
in three places. Its seeds are words of 28 letters, which BLAST finds by looking up shorter words (12,
11 or 8 letters, by how many query positions it indexes, `BlastChooseNaLookupTable`) at every 17th,
18th or 21st genome letter and growing each hit into 28 exact matches around it (`s_BlastNaExtend`,
`s_BlastSmallNaExtend`), past words that lie in masked stretches (`s_TypeOfWord`); mmat does the same
(`Stride`, `scan_strided`), one hit being enough. Its gapped extension is BLAST's greedy algorithm
(`BLAST_GreedyGappedAlignment` at gap costs of 0 and 0, ported in `search/greedy.rs` with its
`s_ReduceGaps`): the preliminary stage scores it from the middle of the ungapped hit on the packed
genome, the traceback runs it again from `BlastGetStartForGappedAlignmentNucl`'s start at the final
X-drop, and every alignment is then rescored (`Blast_HSPReevaluateWithAmbiguitiesGapped`, with the
gap cost the greedy distance implies). The third took longest to find: blastn's `CBlastOptionsLocal`
allocates its word options zeroed and megablast's defaults (`SetMBInitialWordOptionsDefaults`) set
only the window, so megablast's ungapped X-drop stays at 0, which `BlastInitialWordParametersUpdate`
takes to mean the ungapped cutoff (13 on the case in the tests, not the 11 that blastn's help text's
20 bits would give); `blastn -xdrop_ungap 20` changes blastn's own output. Before this was found,
the 2,000 pieces gave 83 lines that differed (job 583496): longer ungapped hits move the start of
the greedy extension, and with it the path or the score. To tell such causes apart, BLAST's core
sources were built into a small harness that runs its own greedy code on given starts
(`bench/agents/megablast/cblast/`); on 22,000 random cases (both stages, nine pairs of scores,
X-drops from 10 to 100) mmat's port gives the same box, score, start and path as BLAST's.

Results, with the build that adds megablast (`bench/agents/megablast/mmat.final`): the 2,000 pieces
at `-evalue 1e-10` are byte-identical to blastn's output (job 450265), all 1,164,355 lines (job
594641, 0:31 at 4 threads); fuzzing gives blastn's output in all 800 megablast cases (jobs
594649-594652), and the other three tasks stay identical in all of theirs (2,400 cases, jobs
594653-594672), as do their 2,000 pieces (dc-megablast all 4,260,830 lines, job 597332; blastn
6,340,283 of 6,340,285, the piece whose blastn output depends on its batch, as before, job 597334).
With blastn-short's speed-ups below as well (`mmat.final2`), the same again: megablast and
dc-megablast byte-identical (jobs 599808, 599809), blastn as before (job 599810), blastn-short
byte-identical (job 599811), and all 3,200 fuzz cases of the four tasks identical (jobs
599812-599832); the tests pass in release and debug (job 599833). Times on one EPYC 7713 node, 16 threads
(job 594648): blastn 0:56 (makeblastdb 3 s) against mmat 0:12 in each of three runs, with the same
CPU time (155 s against 152 s), as blastn keeps fewer than three of its threads busy. `mmat place
--task megablast` extends its preliminary alignments as search does (greedily from the middle of the
ungapped hit; the extension from the two ends is for the affine tasks). On the 2,000 pieces at one
thread it finds 1,893 of the 1,894 pieces blastn finds and gives blastn's best place for 1,871 of
them (98.84%, 33 s) at the default 64 candidates, and for 1,882 (99.42%, 42 s) at `-k 256` (jobs
602097, 602118); dc-megablast's 99% gate is thus met only with more candidates. A megablast
search through a genome index scans its genome and gives the same output; `mmat index` itself
stays dc-megablast's only. Two parts of BLAST are left out, as for blastn: the hash of diagonals that
forgets old entries (`s_BlastnDiagHashExtendInitialHit`), which mmat's table of diagonals does not, and
query batches: BLAST chooses its lookup table per batch of 5,000,000 query letters
(`GetQueryBatchSize`), mmat for all queries at once, which gives the same choice up to 5 Mb of
queries and can give another for a last, small batch beyond that.

**blastn-short's time** (9 Dec 2026). On 20 of the pieces against the whole genome at one thread
(`bench/agents/megablast/prof/`), mmat makes 2.08 billion word hits, of which 1.44 billion get past
their diagonals to an ungapped extension; these read 18 letters each on average (26.2 billion in
all) and 0.16% of them pass, so the time goes on many short extensions (47% of it in
`align::ungapped`, 27% in the loop over hits, at 2.5 instructions a cycle and 1.8% of branches
mispredicted). Two changes leave the output as it was. The extension no longer scores its word's own
letters, which in a contiguous word's hit are the same a, c, g or t in both (7 of the 18), and it
indexes the score matrix without bounds checks (`ungapped_from`, tested against BLAST's loop on
random letters). And a hit's query strand is found in an array of the strands' starts rather than
among their records (`Prep::starts`). On all 2,000 pieces against 2 Mb of P. napi at one thread (job
599276), mmat took 156 s and 152 s before and 130 s after (17% less; blastn 363 s), with blastn's
output each time; scoring the extension with selects in place of branches made it slower (141 s)
and was dropped. On the whole genome at 16 threads (EPYC 7713, job 599811, both builds in the one
job), the build before took 22:28 (20,983 CPU seconds) and the build after 19:15 (17,768), 14% less,
both with all 3,247,269 of blastn's lines; CPU use, sampled every 5 s, stays at 16 cores to the last
few minutes. The 40:06 of job 564028 (24,984 CPU seconds) for the build before thus came from its
node, not from the build, so only times taken in one job compare; blastn was not rerun here.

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

**SAM and CRAM** (9 Dec 2026). `mmat search --format sam` writes what blastn writes with `-outfmt
'17 SQ SR'` (the subject as the reference, with sequences; `-parse_deflines` and a database made
with `-parse_seqids`, without which BLAST names the sequences `Query_1` and `BL_ORD_ID:0`), and
BLAST's formatter (`CSAM_Formatter` in the C++ toolkit, `s_BuildScoreList` in blast_seqalign.cpp)
fixes every field: flag 0 or 16, mapping quality 255, the aligned query bases in upper case between
hard clips, and AS, EV (`%g`, and 0 below 1e-180), NM, PI (two decimals, at most 99.99 unless all
identities) and BS (`%g`). BLAST's NM counts only gap columns, and mmat writes the same. Its header
lists only the sequences hit, in the order first hit, so blastn holds the whole output in memory
(11.4 GB for the 2,000 pieces); mmat holds 64 MiB and puts the rest in an unlinked temp file. On
the 2,000 pieces the 4,260,830 records are byte-identical to blastn's apart from the `@PG` line,
in about the table's time and memory (job 559633: 2:56 against 2:46, 1.27 GB); in the SAM fuzz
(`bench/sam_fuzz.sh`, jobs 559634-7) 200 cases of several named sequences with lower case, N runs
and IUPAC letters (16 with no hits at all, where both write nothing), and 300 of the search fuzz's,
are identical apart from the three repeat cases where the table differs too. `mmat place --format sam` is mmat's own: one record per query, the best hit with
soft clips so that the whole query is there, NM as the SAM specification counts it, XN (places) and
XB (the next place's bits), and unplaced queries unmapped. `--format cram` writes the same records
as CRAM 3.1 through mmst, with every genome sequence in the header and the genome as the
reference (130 MB against the SAM's 1.25 GB, in 3:10; samtools and mmst read back the records of
the SAM after a trip through BAM, whose floats are single-precision as CRAM's are). One fault is
mmst's: a read with an IUPAC letter other than N and no qualities is stored without them, and
decoders then give its QUAL as `?`s (htslib always stores qualities in CRAM 3). mmst is pure Rust, so
the `cram` feature is on by default (2.29 to 2.62 MB stripped).

**Queries searched apart** (30 Dec 2026). blastn searches a file's queries in batches joined end to
end, and four things let a query's hits depend on its neighbours there: the approximate first pass
of an ungapped extension reads on past the query's end (blastn, megablast); a pair of words for
the two-hit rule can span two queries (dc-megablast); megablast's lookup word (8 letters under
8,500 lookup entries, 11 under 300,000, else 12) is chosen for the batch; and blastn-short's
gapped X-drop comes from the smallest gapped λ of the batch's strands. mmat searched all the
queries as one batch, so it matched blastn's whole-file output only where blastn made one batch.
Measured first with the library (job 854424): searched apart, 12 of 14,000 searches of the pieces
and tiles change (15 lines lost and 3 gained of 13.2 million, no best line), and mmat apart equals
blastn with a one-query file on all 152 searches checked. So `search` now searches each query as
if alone, and `--one-batch` (`SearchOptions::one_batch`) keeps 0.4.0's way. Queries are separated
by `window + word` masked sentinels, so no pair of words spans two; the approximate extension reads
only its own query's two strands (`Prep::approx_query`); megablast chooses the lookup word per
query and groups the queries by word and packing, each group with its own `Stride` and lookup,
scanned over the genome in step in blocks of 2,048 positions, with the hits sorted before they are
extended so their order is as before; and blastn-short's X-drops are per query (`Ctx::gap_x`). The
gate (jobs 856467, 867761, 867778) covers the 2,000 pieces (4 tasks), 2,000 consecutive 100-bp
tiles of P. rapae (4 tasks) and 200 queries of 1 to 200 kb (3 tasks): the default writes byte for
byte what the library writes run once per query, and `--one-batch` what 0.4.0 writes, in all 11
sets, and `place` is unchanged. 13 of the 16,600 searches change (8 pieces, 2 tiles and 1 long
query with blastn, 2 pieces with megablast): 16 lines lost and 3 gained of 34.2 million, no best
line. On the long queries the default equals blastn's whole-file run for blastn and megablast
(200 of 200 each), and blastn run per query on the 31 searches checked. In the search fuzz
(`bench/search_screen.sh`, 8 task-and-mode pairs of 60 seeds, job 867827) `--one-batch` equals
0.4.0 and the default equals 0.4.0 run per query in all 960 cases; 0.4.0's whole-file output
differs from its per-query output in 20 of them (blastn on short queries, job 868181), so the
screen can fail. The cost was in megablast: with an 8-letter lookup word per query, a probe found
about 61 candidates, and the pieces took 44.6 to 49.3 s against 19.6 s (job 856467). A flank prefilter (`Stride::flank`)
removed it: an exact match of the word length (28) that holds the probe's lookup word must cover
the 4 letters before it or the 4 after it, so each lookup entry keeps its query's 4 letters on
each side (2 bits each), and a candidate is extended only if one side equals the genome's. It
rejects only candidates that could not become a word hit, so the output is unchanged (the test
`the_flank_filter_loses_no_hit` compares it with the filter cleared, and fails with a wrong
filter), and megablast is a little faster than 0.4.0 (job 867761: pieces 19.5 s against 20.1 s,
533 against 594 MB; tiles 1.56 s against 1.75 s; long queries 50 s against 55 s). Found on the
way: with dc-megablast 3 long queries (m087, m090, m098) get one line more from mmat than from
blastn, whole-file or run alone, in both modes and in 0.4.0 (m098's is on FR997695.1 at query
7,542-7,649 of 8 kb); explained under the search checks below.

**Search checks** (31 Dec 2026). The 3 lines that m087, m090 and m098 got from dc-megablast beyond
blastn's came from its ungapped extension: BLAST first scores a paired word hit four letters at a
time and drops it there if that falls below the reduced cutoff, and mmat extended it exactly only.
With that first pass the mixed dc-megablast set loses exactly those 3 lines and equals blastn's
whole-file run (6,574,287 lines), and the other 10 sets of the gate (`bench/search_checks_gate.sh`)
are byte-identical to main in both modes. DUST is now blastn's (NCBI's symdust, ported step for
step to `src/search/dust.rs`): its masks equal dustmasker 2.16.0's on 114,320 test sequences, where
sdust left 6 letters of a low-complexity tail unmasked and mmat reported a 40-letter hit there.
blastn merges a newly found interval with only the last one, so one from a restart pass that starts
before the last loses its front; merging every interval whole changed no mask on those sequences,
so the option that did so (`--dust-union`) was dropped and mmat keeps blastn's merge. The effective
search space is held in 128 bits (BLAST's 64 wrap past 9.2e18, and every e-value becomes 0). Long
queries (`search_long.sh`): 20 Asteraceae organelle contigs of 150-451 kb against Arctium minus
(1.9 Gb) are byte-identical to blastn in both modes with megablast (17 s against 59 s),
dc-megablast (123 s against 391 s) and blastn's task (797 s against 735 s). perf
(`search_prof.sh`) puts the time in gapped extension: `trace_one` 58-82% with blastn and
dc-megablast, the greedy extension 62-79% with megablast.

Reads (`search_reads.sh`): at 20,000 simulated 150-bp reads with megablast mmat took 76 s and 2.1 GB
against blastn's 304 s and 4.3 GB, and `--one-batch` equals blastn's output (7,188,043 lines), but
mmat held every query's preliminary alignments until the end, so 100,000 reads took 9.9 GB. So
`search` now takes the queries in batches of at most 2,000,000 letters (`--batch-letters`,
`SearchOptions::batch_letters`; a longer query is a batch of its own), each made by `Prep::batch`
(whose `first` is its first query's place in the file), searched and written before the next, with
the genome scanned once per batch; `--one-batch` stays one batch. The queries are searched apart, so
the size cannot change the output: the test `queries_are_searched_as_if_alone` compares 1, 1,500
and 7,000 letters with the default for every task, and the gate at 150,000 letters (the pieces in
14 batches; job 942300) is byte-identical to main in all 11 sets in both modes. 100,000 reads (job
937453, EPYC 7713, 8 threads; one output throughout) took 536 s and 9.68 GB in one batch, 431 s and
3.87 GB at 5,000,000 letters, 399 s and 1.77 GB at 2,000,000, 395 s and 1.12 GB at 1,000,000, and
407 s and 0.65 GB at 500,000; 2,000,000 keeps the pieces (2,000,000 letters) in one batch. Small
batches cost little: in that gate the pieces took 485 s against 448 s with blastn's task and 23.5 s
against 23.6 s with megablast, and the mixed queries 881 s against 811 s with blastn's task (in 0.87
against 3.09 GB), the most being megablast on the mixed queries (64 s against 50 s); against the
genome cut into 319,300 sequences, 14 batches of the pieces took 69-77 CPU seconds with megablast
against 60-64 in one (job 959357). Pieces with blastn-short (6,899 s against 4,752 s) cannot be
read, since the two `--one-batch` runs, which batching does not touch, differed by 13% on that node.

Target sequences: where a query hits more than 500 genome sequences, mmat kept other ones than
blastn's 500 (`search_many.sh`, P. napi cut into 319,300 pieces of 500-1,500 letters: 284 of the
2,000 queries with megablast, 459 with dc-megablast). blastn traces only a query's best h + 50
sequences, or 2h if fewer (at least 10; `GetPrelimHitlistSize`, 550 for h = 500), by their
preliminary alignments, kept in a heap (`Blast_HitListUpdate`) ranked by the best e-value (all
below 1e-180 equal), then the score of the first alignment by e-value, then the later sequence first
(`s_EvalueCompareHSPLists`), and after the traceback writes the best h (`s_BlastPruneExtraHits`).
mmat now does the same (`select_targets`, `rank_targets`, and the traceback split into `prelim_list`
and `traceback_list`): all 14 comparisons of `search_targets.sh` (500, 1, 5, 50 and 2,000 with
megablast, 500 and 50 with dc-megablast, both modes) are byte-identical to blastn, in one batch and
at 150,000 letters (job 942302), and the sequences left out are not traced, so dc-megablast there
takes 72 s against 228 s. Not modelled: blastn cuts a long query into chunks and merges their hit
lists (`Blast_HitListMerge`), which could keep other sequences for a long query that hits more than
550; untested.

Open lead: with `--one-batch` and blastn's task, mmat writes one line that blastn's whole-file run
lacks (m085 on FR997696.1, 111 letters at 77.5% identity, e-value 4.73e-14; job 942300, mixed
queries); the default, like blastn's whole-file run, does not have it. Not looked into yet.

## Stage 2: genome seeds and chains

`mmat align --counts A B` (or `A` alone, a genome with itself) prints the counts FastGA 1.2's `-v`
report gives up to its alignments: each genome's index (40-mers kept and dropped, with their
positions), the seeds (number, average length, per position) and the chains ("Total hits over
85bp"). The code is `src/align/` (the module doc describes the method); `-f`, `-c` and `-s` are
FastGA's. FastGA's source (v1.2) was read for every rule; what mattered beyond its README (the
bugs among these, with where they are in FastGA's source, are in `notes/fastga_review.md`):

- FAtoGDB splits a sequence at every N or n; other letters that are not a, c, g or t read as a. A
  contig shorter than 12 has no k-mers.
- GIXmake's "Kept" positions are all positions less twice the dropped ones (the two percentages add
  up to 100); mmat prints the same numbers.
- With a genome against itself, each FastGA thread counts every seed twice and halves its own count
  rounding down; threads take ranges of 8-base prefixes, cut where the kept 40-mers divide evenly. So
  the seed count depends on the thread count (napi with itself: 73,184 seeds on a fixture at 1
  thread, 73,183 at 2 and 4), and mmat counts as FastGA would with `-t` threads.
- Also with itself, FastGA pairs some positions with themselves: it keeps the positions of a 12-base
  panel in a ring of 4,096 and skips a 40-mer's own position by its address, which fails when the
  match range wraps round the ring. These seeds are not counted, but they make chains: 5 more hits of
  1,922,581 on napi with itself. mmat makes them too, since in stage 3 they can also stop
  alignments (FastGA's self case aligns nothing across the main diagonal).

**Decisions (the user, 6 Dec 2026): seeds go to a temp file past a memory limit**, as FastGA keeps
all of its seeds on disk, so that memory stays near FastGA's without making small runs write files;
**and the index is built in one scan of each genome and kept by part, also in a temp file past the
limit** (as FastGA's index is on disk), rather than rescanning the genomes to save memory.
`--memory` (default a quarter of a byte per base of the two genomes, at least 256 MB) holds half
for the index and half for the seeds, and bounds the parts being sorted and the buckets being
chained; `-P` (default `$TMPDIR`) for the temp files, which are unlinked as soon as they are made.

Results (`bench/counts.sh`, job 86378, node-13-17, 8 threads): every number equal to FastGA's.

| Pair | Seeds | Hits over 85 bp | mmat wall, peak memory | FastGA wall, peak memory |
|---|---|---|---|---|
| napi: ilPieNapi1.2 v ilPieNapi4.1 | 198,492,495 | 660,750 | 0:22, 1.12 GB | 2:25, 0.95 GB |
| pieris: _P. rapae_ v _P. napi_ | 184,655,308 | 289,433 | 0:20, 0.95 GB | |
| napiself: ilPieNapi1.2 with itself | 229,359,735 | 1,922,581 | 0:25, 0.92 GB | 2:05 (its own total), 1.5 GB (LSF) |
| bats: _V. murinus_ v _P. auritus_ | 1,354,459,377 | 1,489,163 | 2:51, 3.89 GB | 7:46, 4.56 GB |

FastGA's times include its alignments; its index and seed phases alone took 27 s for napi and 3:05
for bats. mmat's bats run spends 39 s scanning, 101 s on the parts (in thread-seconds: 123 reading
the 40-mers back from the genome, 178 sorting, 185 merging) and 14 s chaining. How it got there:
the first build kept every 40-mer and seed in memory (napi 30.6 s, 8.85 GB); the one the gate was
first met with (c97536d) rescanned a bitmap of syncmers for each group of parts to save memory
(bats 7:56, 6.17 GB). One scan into 1,024 parts by first 5 bases, with positions only on disk (6
bytes) and the 40-mers read again from the genome with prefetches, brought bats to 2:24 (5.58 GB);
holding the parts being worked on to half the memory limit, biggest first and then the smallest
that fits, cost 18% of that on the bats (2:51, 3.89 GB, same node). The bats with everything in
memory took 3:07 and 36.5 GB, against 3:12 and 5.7 GB with temp files on the node's NVMe `/tmp`
(job 83237, one node), so writing the index and seeds out costs little there. Open: the parts phase
of the bats keeps 8 threads busy only 60% of the time. No part is over the limit (job 89530: the
largest is 321 MB against 511 MB, the median 37 MB); the cause is that parts by first 5 bases are
uneven, up to 9 times the median, so only one or two of the biggest fit beside each other. Giving
such parts helper threads in proportion to their size (cut into pieces at 12-base panels, which
seeds never cross) took the bats from 3:31 to 3:20 (parts 126 to 114 s) but raised peak memory by
10% (bats) to 33% (napiself), so it was not kept (job 91972, one node; the patch is
`bench/s2/helpers-1206.patch`). More, smaller parts (4,096 by 6 bases) would even the sizes out
without helpers; not tried. `MMAT_TIMES=1` prints the part sizes. Tests: `tests/align.rs` checks every count against FastGA's on two small genomes cut from
napi (`tests/data/align`), pairs both ways, with itself at 1, 2 and 4 threads, other `-f -c -s`,
and with the index and seeds forced to temp files.

## Stage 3: FastGA's aligner (plan, 6 Dec 2026)

From a chain ("hit") to a PAF line, ported from FastGA v1.2. `notes/fastga_code_review.md` has the
porting map (each step with FastGA's source lines), the constants, the PAF columns and the
findings FG-05 to FG-20; FastGA's quirks that change output are copied, as in stage 2: the real
filter is an A-span of 50 and diffs up to 0.35 of it, not `-l 100 -i .7` (FG-05); bucket edges move
with the longest contig (FG-06); a self chain across the main diagonal is never aligned (FG-07)
and leaves the previous end point in place (FG-08; for a thread's first, FastGA reads
uninitialised memory, so mmat takes 0 and lists it as a divergence); of two identical alignments
the first found is kept (FG-09). The gate compares PAFs sorted with `LC_ALL=C sort` (the line order
depends on `-T`, FG-12) and reads FastGA's exit 1 with no alignments as an empty PAF (FG-13).

Speed budget: FastGA's last phase (seed sort, chains, alignment, dedup, merge) took 1:49 for napi
(308% CPU) and 4:17 for the bats (515%, 21:23 of CPU), and its PAF step 2 to 9 s. 2x faster than
FastGA's 7:46 on the bats leaves mmat 3:53 in all, of which stage 2 now takes about 3:00, so the
aligner must do FastGA's alignment work in about a minute on 8 threads. Steps, each with its gate:

1. Profile FastGA's last phase: **done**, see below.
2. Align_Spec from f32 base frequencies (FG-19): every integer and all 2 x 32,768 TABLE and SCORE
   entries equal to align.c's, through a C driver, in every bias bin. **Done** (6 Dec 2026):
   `src/align/spec.rs` equals FastGA's own align.c (`bench/fastga_spec.sh`) on the 572 cases in
   the tests and on 2,477 in job 98597, among them the base frequencies FAtoGDB stores for the
   test genomes and the five genomes of `counts.sh`, bit for bit. The test fails on each of three
   deliberate slips (adding the frequencies in f64, another multiplication order, the table's
   bits reversed). The butterflies fall in bias bin 6 (a match scores 270 thousandths), the bats
   in bin 8 (289).
3. Local_Alignment with both waves, the short-path reruns and the complement flip: differential
   fuzzing against the unmodified align.c (C driver; an LSF array), random and planted pairs at
   0-35% divergence with indels, tube widths 1-128, borders, complement, ends of either sequence,
   low complexity, Mb-long alignments. Gate: end points, diffs and trace equal on every case.
   **Done** (6 Dec 2026): `src/align/wave.rs`, a line-for-line port, gives align.c's end points,
   diffs and trace (`bench/fastga_wave.sh`, FastGA's own C and compiler flags) on the 300 cases
   in the tests and on 264,200 random ones in jobs 106458-106459: 264,000 at full and three times
   the usual lengths (planted homologues at 0 to 40% substitutions and 0 to 6% indels, tandem
   repeats and low complexity, sequences against themselves with FastGA's borders, unrelated
   pairs, sequences of 1 to 60 bases, tubes up to 9,000 diagonals, both strands) and 200 with
   Mb-long alignments (112 over 1 Mb, the longest 1.79 Mb). Every case where FastGA's answer is
   defined is equal. It is not in 61, all FG-23: a wave loses every diagonal and align.c goes on
   from outside the matrix, reading outside its buffers, and FastGA's build hung or crashed on 54
   of them. FG-22 (a read one byte past A) and FG-23 are in `notes/fastga_review.md`; mmat stops
   the wave, which is FastGA's answer wherever it finishes. The tests fail if the fixture stops
   reaching a rare branch the fuzzing reached; three (a forward path ending on a trace point,
   with or without a pair, and a reverse path starting on one) were never taken in 264,200 cases.
   Each of nine deliberate slips makes the fixture fail (in 1 to 161 of the 300 cases); the lag
   constants off by one (WAVE_LAG 69, TRIM_MLAG 249) do not. Speed: the port runs at align.c's
   speed, 1.46 s against 1.40 s (medians of five rounds in turn, 2,999 cases, one EPYC 7713
   node, job 105352).
4. The hit loop (tube conversion, 128-step windows, blocking, filter, end anti-diagonal, FG-07/08):
   the per (A, B, strand) list of calls equal to an instrumented FastGA's
   (`bench/s3/review/instr.patch`, extended) on the fixtures; `-v` "aln's" equal (a x b 129, a
   with itself 837).
   **Done** (6 Dec 2026): `src/align/hits.rs` (with the chain merge's hit test in
   `src/align/chain.rs`) runs each hit's steps in FastGA's order, and `mmat align --counts` now
   reports "aln's". `bench/fastga_calls.patch` makes FastGA write a line per hit and per step (the
   tube and borders it calls Local_Alignment with, the end points, diffs, a hash of the trace,
   kept or not, and flags for FG-22 and FG-23), and `mmat align` writes the same lines (then with
   `--calls FILE`, now with `MMAT_CALLS=FILE`).
   On the fixtures they are equal pair by pair at -t 1 and 4 (`tests/align.rs`: a x b 27 pairs,
   121 hits, 150 steps, 129 kept; b x a 138/167/150; a with itself 711/1,223/837, 22 steps on
   the main diagonal; b with itself 826/1,134/923), and FastGA's logs are the same at -T 1, 2
   and 4. On whole genomes (`bench/fastga_calls.sh run`, 4 threads, job 114667) every pair's list
   equals FastGA's, with the `-v` counts: napi 6,979 pairs (660,750 hits, 838,584 steps, 756,210
   kept), pieris 3,681 (289,433 / 559,450 / 429,283), napiself 9,864 (1,922,581 / 2,007,224 with
   5,351 on the main diagonal / 1,947,537) and the bats 157,105 (1,489,163 / 2,121,216 /
   1,818,298). FastGA's own runs flag neither FG-22 nor FG-23 in their 5,521,123 local
   alignments. They found FG-24: 3 tubes (napiself 1, bats 2) start partly past a contig's end,
   where align.c reads what earlier contigs left in its buffer; mmat panicked there, and now
   replays FastGA's buffers (`notes/fastga_review.md`); with 0s there instead the answers are the
   same (job 114951). Mutations caught by the fixtures: a straddle forgetting the last path, no
   blocking, a keep rate of 0.34, the reverse strand's end anti-diagonal. Pairs in genome order
   rather than FastGA's change nothing, there or on napiself (job 119313): the order only reaches
   FG-08's path carried from one pair to the next and FG-24's buffers, and neither made a
   difference in these data. Wall time at 4 threads, with call logs (FastGA's includes its PAF):
   napi 164 s against 242, pieris 134 against 212, the bats 776 against 1,061, but napiself 561
   against 277; without logs its chain and hit phase alone takes 566 s, after 18.6 s of seeds (job
   117298; 450 million seeds spilled). The aligner's calls are FastGA's and run at align.c's
   speed, so step 7 should look first at how the work is shared: with itself mmat puts all of a
   contig's pairs in one bucket, 32 buckets in all.
5. Duplicate removal (both loops, entwine, fusion, BOX_ELIM): the same survivors on FastGA's own
   dumped lists before removal (which also reach fusion, never seen in generated data); `-v`
   "non-redundant / ave len" equal (106 / 1,465 and 512 / 812).
   **Done** (7 Dec 2026): `src/align/dedup.rs` removes the duplicates of each (A, B, strand) as
   FastGA.c:2597-2880 does, FG-09, FG-10 and FG-11 included, and `mmat align --counts` reports
   "non-redundant aln's of ave len". `bench/fastga_calls.patch` now also logs, after each pair's
   removal, the alignments left (end points, diffs, a hash of the byte trace) and counts of each
   kind of removal, and the list before removal where a fusion or FG-10 happened. The `-v` lines
   are equal on the fixtures at -t 1, 2 and 4 and with `-f4 -c60 -s400` (a x b 106 / 1,465, a with
   itself 512 / 812), and so are the logs. On whole genomes (job 166256, 4 threads) every pair's
   survivors equal FastGA's: napi 578,204 of 756,210 (164,378 dropped for the same start or end,
   727 fusions, 13,044 boxed in, 159 FG-10), pieris 270,888 of 429,283 (154,440 / 2,501 / 1,485 /
   34), napi with itself 1,827,888 of 1,947,537 (78,713 / 262 / 41,704 / 1,038) and the bats
   1,228,430 of 1,818,298 (570,229 / 2,568 / 17,201 / 134); without logs at 8 threads all four `-v`
   reports equal FastGA's, ave len included (job 167435). So real genomes do fuse (6,058 times);
   FG-09 decided 194,711 ties; FG-10 lost 14 alignments in all (`bench/dedup_fg10.py`).
   `tests/data/align/fastga_dedup.txt.gz` holds 257 of FastGA's lists before removal from the four
   cases (7,720 alignments: 254 fusions, 39 FG-10, 412 boxed in), which the unit test runs through
   mmat's removal (`bench/dedup_fixture.py`). Of ten deliberate slips the tests catch nine (FG-09
   or FG-10 fixed, an unstable sort, BOX_FUZZ 11, FG-11 fixed, fused diffs added rather than
   summed from the trace, fusing at the first meeting point, the same-end rule reversed, boxing in
   only paths that cross); FG-11 fixed and the first meeting point only on FastGA's whole-genome
   lists, the fused diffs on those and a hand-made fusion. The tenth, dropping the test for disjoint B intervals, changes
   nothing: such paths can neither meet nor box each other in. The removal costs no measurable
   time: napi 60 s against step 4's 61, the bats 326 against 343, napiself 568 against 575.
6. PAF writer: equal to ALNtoPAF on FastGA's own .1aln.
   **Done** (7 Dec 2026): `src/align/paf.rs` writes ALNtoPAF's default line for an alignment
   (names cut at C's white space, contig positions moved to their sequences, B's from its
   contig's end on the reverse strand, the estimated matches and block, 255, dv and df).
   `bench/fastga_paf.sh` runs the container FastGA keeping its .1aln, then ONEview and ALNtoPAF,
   and pairs each record with ALNtoPAF's line; mmat writes every line from its record: the test
   genomes' 1,302 (`tests/data/align/fastga_paf.txt.gz`) and, at 8 threads (job 174132), napi's
   578,204, pieris' 270,888, napi with itself 1,827,888 and the bats' 1,228,430, whose headers carry
   descriptions after a space. Each of eight deliberate slips fails the test (B's ends on the
   reverse strand from the start or swapped, matches or block rounded up, dv over the block or to
   three places, the contig's length for the sequence's, names cut at spaces only). One known
   divergence: a name that is not UTF-8 prints with U+FFFD where FastGA prints its bytes. `mmat
   align` does not write PAF yet (step 7).
7. End to end: sorted PAF equal to FastGA's on the fixtures (both ways, each with itself, -t 1, 2,
   4), the inputs of `bench/s3/review/repro_s3.sh`, then napi, pieris, napiself and the bats; then
   wall time against FastGA's, its PAF step included.
   **Done** (7 Dec 2026): `mmat align` writes the PAF (`-v` adds FastGA's counts on stderr;
   `--cigar` waits for a later stage). It sorts the alignments left as FastGA's SORT_MAP does at
   one thread (A contig, start, B contig, strand, then the order written), so its order is
   FastGA's `-T1` at any `-t`. `tests/align.rs` checks FastGA's one-thread PAF, in order, on six
   cases (a with b, b with a, each with itself, and a with b and with itself at -f4 -c60 -s400; 1,885
   lines) at 1, 2 and 4 threads; each of four wrong sort orders fails it. The 13 repro inputs
   (`bench/fastga_e2e.sh repro`: the test pair, a with itself, the poly-A contigs, the tandems,
   two unrelated sequences) give FastGA's sorted PAF at -t 1, 2 and 4; with no alignments mmat
   writes nothing, where FastGA exits 1. On whole genomes (job 179844, 8 threads, FastGA and mmat
   in turn on one node per case, two rounds each from scratch) the sorted PAFs and the `-v`
   counts are FastGA's: napi 578,204 lines, pieris 270,888, napiself 1,827,888, bats 1,228,430.

   | case | FastGA wall | mmat wall | mmat faster by | peak GB FastGA / mmat |
   |---|---|---|---|---|
   | napi | 123.6, 124.1 s | 64.2, 61.8 s | 1.97x | 1.0 / 1.4 |
   | pieris | 134.1, 126.0 s | 85.0, 90.1 s | 1.49x | 1.0 / 1.2 |
   | napiself | 184.9, 196.3 s | 581.5, 618.5 s | 0.32x | 1.6 / 1.2 |
   | bats | 532.6, 534.7 s | 368.6, 354.9 s | 1.48x | 4.6 / 3.9 |

   So stage 3's "≥ 2x faster" is not met yet. mmat spends 8 to 20% less CPU than FastGA (user
   seconds; mmat's from the counts runs of job 167435 on another node, FastGA's the sum of its
   phases here, index building included: napi 392 against 438, pieris 338 against 366, napiself
   666 against 809, bats 1,836 against 2,293), and where it is faster it is mostly by keeping its
   8 threads busy (727% on napi; FastGA's alignment phase runs at 406%). On napiself it uses 129%:
   of its 568 s, 550 are the chains phase, where most threads sit idle, apparently waiting on one
   big piece of work. With its threads kept busy it would take about 85 to 100 s, against
   FastGA's 191.
8. Speed (7 Dec 2026). With itself mmat had put each A group's pairs with every B group in one
   bucket, to keep FastGA's order for FG-08 (a straddle takes the path the previous alignment
   left) and FG-24 (reads past a contig's end find what earlier loads left): 28 buckets of 21 to
   35 million seeds, each over the memory budget, so they ran one at a time. Now self buckets are
   split by B group like any other, and each pair is searched on its own, with empty buffer tails
   and no path behind it; it stops where its answer would depend on them (a straddle before its
   first alignment, or a read past a contig's closing 4). `hits::settle` then walks each search
   (A group and strand) in FastGA's order, replaying the buffers' loads and the path carried from
   pair to pair, and searches the stopped pairs again with exactly what FastGA would have, so the
   answers are the one-at-a-time search's by construction. On napiself one pair is searched
   again; the call logs are the sequential build's (5,767,556 lines) and so are the `-v`
   counts. `tests/data/align/fg08.fa.gz` (a contig with a copy of part of itself) takes the
   search-again path, and its calls are FastGA's (`bench/fastga_calls.sh fixtures`); three
   deliberate slips in the replay fail it. Contigs are also unpacked straight into the aligner's
   buffers through a byte table (napi unpacks 53 Gb in its chains). End to end (job 213092, 8
   threads, FastGA and mmat in turn on one node, two rounds; a busy node, FastGA's times there are
   up to 1.7x step 7's) the sorted PAFs and `-v` counts are FastGA's on all four cases, and mmat
   is faster by 1.9x on napi (FastGA's second round, 424 s, set aside), 1.3 to 1.6x on pieris,
   1.4 to 1.5x on napiself (116 s against 166 to 178) and 1.7 to 1.9x on the bats.
   The waves themselves did not get faster. With itself a wave holds 45 to 57 diagonals and each
   matches 0.4 bases on average (one napi chromosome with itself: 1.49 billion diagonal steps),
   so nearly every run of matches ends at its first base, and where it ends is not predictable:
   the original loop takes about 0.87 branch misses a step. Hardware counters on the EPYC nodes
   (`perf stat`; agentic1 has none) on that chromosome at one thread, against the original's 204
   billion instructions, 1.30 billion branch misses and 77 to 88 billion cycles: comparing 8
   bases at a time with a bulk history update, 261 / 0.81 / 92 to 102; the predecessor chosen
   with masks, no branches, 217 / 1.24 / 89 (so those branches were not the misses); both, 278 /
   0.73 / 89; both in two passes (choose and extend, then trace points and best point in order),
   300 / 0.32 / 80; the band as one array a field, 320 / 0.75 / 130. None is faster, so the waves
   are FastGA's loop as before. Step 1's candidates assumed long runs, which only the leading
   diagonal has. Cycles on a shared node vary by about 6%; instructions and branch misses do not.

9. The waves eight diagonals at a time (7 Dec 2026). Within a wave each diagonal reads only the
   wave before, so with AVX2 eight go in one vector (`src/align/wave/avx2.rs`, chosen at run time;
   with `MMAT_SCALAR=1`, or on a CPU without AVX2, align.c's loop runs, now one function for both
   directions). The predecessor is chosen with masks, the runs of matches are read four bases at a
   time with a gather from each sequence, and the 60-column history is shifted lane by lane; what
   align.c does in diagonal order (trace points, the best and trim points, the ends reached) is done
   lane by lane in that order, for the lanes that need it. A lane whose four bases would fall
   outside a buffer is extended base by base as the scalar loop does, noting reads past the end.
   The band is now an array per field, without `m` (counted from `t`), and the vector loop writes
   each wave over the last in place, taking the one old diagonal a group of eight needs from the
   group before's registers, not from memory (a load across a store just made waits for it; done
   that way, cycles rose 2%). Nearly every group finishes in one step: on chromosome 1 of
   ilPieNapi1.2 with itself, 93% of 198 million groups end every run within four bases. Hardware
   counters on that chromosome at one thread (`bench/speed_ab.sh counters`): the committed build
   took 204 billion instructions, 76 billion cycles and 1.30 billion branch misses, the vector loop
   96, 42 and 0.31 (job 239481, one node); writing in place and skipping the end checks where no
   lane read a 4 took instructions to 88 billion and cycles down another 6% (jobs 241351, 243015).
   Whole words of the contigs are unpacked with AVX2 too (the bats unpack 551 Gb in their chains:
   603 thread-seconds there against 679, job 245021). Tried and left out: a radix sort of the
   index parts and seed buckets (in place, a byte at a time: sorting took 20% longer in the tables
   and 50% longer in the chains than `sort_unstable`, job 242500); jemalloc in place of glibc's
   allocator (more system time, the same wall time, job 243272); and a larger memory budget, which needs no
   change: on the bats `--memory 4G` takes 331 s against 378 s by default, at a peak of 7.9 GB
   against 4.2 GB (job 243303; FastGA's peak is 4.8 GB), so the default stays. Checks:
   `simd_matches_scalar` runs both loops on 5,000 seeded cases, among them waves that run off a
   buffer's end, and compares their paths, reads past each end, branch census and bands, each loop
   keeping its own working storage from case to case; 16 mistakes planted across the final vector
   loop are each caught by it, 12 also by align.c's fixture. `fastga_wave.sh` against FastGA's C:
   320,000 cases with each loop and 200 Mb-long ones on the first vector loop, and 320,000 more and
   200 long on the last (jobs 239562-239564, 243555-243556), equal wherever FastGA's answer is
   defined. End to end (job 245020, node-14-15, `bench/speed_ab.sh ab`: FastGA once, then the
   committed build and this one in turn, twice), the sorted PAFs and `-v` counts are the committed
   build's, so FastGA's, on all four pairs, and mmat is faster than FastGA by 3.1 to 3.4x on napi
   (42 to 46 s against 143), 3.8x on pieris (36 s against 134), 2.7x on napiself (65 to 67 s
   against 178) and 2.2x on the bats (261 to 263 s against 582). Against the committed build it is
   1.4 to 1.9 times as fast. The bats' chains took 81 s against 185, so their index scan and tables
   (47 and 114 s, with about 4.7 threads busy in the tables) are now most of their time.

10. The index and seeds' temp files, and smaller parts (8 Dec 2026). With step 9 the bats' index
   scan and tables were most of their time, and they were waiting on the temp files: on a busy node
   (job 315339) the scan took 71 s with 94 s of user time and 107 s of system time, and in the
   tables the threads were inside a part for 984 seconds between them but on a CPU for 510.
   (`MMAT_TIMES` now gives each phase's user and system seconds and page faults, and the bytes
   written to the temp files.) glibc's transparent huge pages cut the page faults from 26 to 7
   million but not the system time (275 s against 248 s), and keeping freed memory raised the peak
   to 5.3 GB; so the cost was the files, and three changes went at it. The store keeps each block
   encoded, in memory as in the file: index positions as the differences between them, 2.0 to 2.3
   bytes each where they were 6 (the bats' 3.1 billion spilled positions take 7.0 GB, not 18.7), and
   seeds as their 16 bytes; a thread keeps its block's memory when it hands the block over. The
   index is in 4,096 parts by first 6 bases, not FastGA's 1,024 by 5 (the seeds of a 40-mer come
   from 40-mers sharing its first 12 bases, and the self merge's ring counts from its 12-base
   panel, so the parts give the same seeds): the bats' largest part is 159 MB, not 321, 26 parts
   are over a thread's share of the memory, not 337, and the tables keep 7.6 threads busy, not
   4.8. And each store's temp data goes to 16 files by bucket, not one: the kernel takes writes to
   one file one at a time, and the threads waiting showed as system time (job 325346, one node:
   the bats' scan 38 s with 195 s of system time, then 20 s with 43; napi's whole run 56 to 61 s
   of system time, then 23 to 24). End to end (job 329100, node-14-10, `bench/speed_ab.sh ab`:
   FastGA once, then 4d74da3 and this build in turn, twice), the sorted PAFs and `-v` counts are
   4d74da3's, so FastGA's, on all four pairs, and mmat is faster than FastGA by 3.5x on napi (33 s
   against 116), 3.9 to 4.3x on pieris (24 to 27 s against 105), 2.5 to 2.8x on napiself (54 to 60
   s against 152) and 2.8x on the bats (179 s against 509); against 4d74da3, 1.1 to 1.2 times as
   fast on napi and pieris, the same on napiself within this node's noise (54 and 60 s against 58
   and 55), and 1.4 on the bats, whose index scan took 20 s (42), tables 69 s (113) and chains 71
   s (78). Peak memory rose a little: 4.42 to 4.46 GB on the bats (4d74da3 4.21 to
   4.25, FastGA 4.79) and 1.37 GB on napi (1.29 to 1.32; FastGA 1.00, which mmat was already
   over). Left alone: the seeds, 21.2 GB of the bats' temp files at 16 bytes each, would need each
   block sorted before its differences are small, which would cost about what it saves.

11. The index scan, the 40-mers, loading and the end of a run (8 Dec 2026). After step 10 a profile
   of the bats (job 354489) had the waves at 31% of the CPU, the sorts of the index parts and seed
   buckets at 17%, reading each index entry's 40-mer at 10.5%, the seed merge at 13% and the index
   scan at 11%. Most of the scan's time went on putting each position in one of the 4,096 parts'
   blocks (53% of its samples on the store into the block, 20% on reading the block's last
   position), and every run ended with 7 to 10 s between the PAF and the `-v` counts while the
   kernel freed some 28 GB of unlinked temp files as they were closed. Eight changes, none to the
   API or to what is aligned, each faster on the bats in the same job (EPYC nodes) with the sorted
   PAF and `-v` counts unchanged. A scan thread puts its positions in a stage for each group of 64
   parts (by first 3 bases; 256 positions a stage, 128 kB in all, which stays in cache) and hands a
   full stage on to the group's 64 blocks at once: the scan took 19.3 s (113 s of user time) against
   21.2 s (128 s) (job 358901, node-13-16, last of two rounds). The store's small blocks past the
   memory limit (the scan's, about 2 kB each) wait with others of their bucket until there are
   `limit / buckets / 2` bytes of them (4 to 64 kB) and go to the file in one write, and a bucket's
   blocks that follow one another in the file are read back together, up to 1 MB at a time: in the
   same job the scan took 16.8 s with 16 s of system time, not 37, and the tables 55 s of system
   time, not 61. The syncmer test in the scan has no branch: each base writes its 12-mer at the end
   of a list of 64, and only a syncmer moves the end on (`scan_contig_ref` keeps the old loop for
   the test). Each index entry's 40-mer is read at a base number counted from the start of all the
   packed bases, from two or three words rather than four reads through its sequence
   (`Genome::kmer40_at`). Loading a genome skips clean lower-case stretches 16 bytes at a time as it
   already skipped upper-case ones (the bats are 31 to 36% soft-masked: loading took 7.4 and 6.5 s,
   not 9.1 and 8.8, job 366674), packs 32 bases at a time where all are a, c, g or t (from bits 1
   and 2 of each letter), and packs each record on a second thread while the next is read:
   `Genome::open` of the Vespertilio genome (1.93 Gb in 178 records) took 11.2 to 12.7 s before the
   three and 4.2 to 5.7 s after (job 367726). And a store's 16 temp files are closed on as many
   threads when it is dropped, so the end of a run takes 1.2 to 2.7 s, not 6.6 to 10. Four of them
   were checked by leaving each out of the final build in turn (job 371615, node-13-22, two rounds):
   without the 40-mer reader the tables' 40-mers took 150 and 167 thread-seconds, against 125 to 140
   for the four builds with it; without the branch-free scan the scan's user time was 114 and 123 s,
   against 105 to 113 and 98 to 120; and loading took 7.1 and 8.2 s without the second thread and
   6.3 and 6.8 s without the 32-base packing, against 5.5 to 6.7 and 4.8 to 6.2 s with both (the
   packing is the smallest gain). On napi the four are within the noise. Tried and left out:
   transparent huge pages for the genome's packed words (the 40-mers' thread time fell from 141 to
   136 s, job 358901, but on node-13-27 loading a genome took 47 and 112 s, not about 10, job
   360456, the kernel compacting memory to find the pages); punching holes in the temp files as they
   were read back (no end gap, but the bats' chains took 36 s of system time against 24 with the
   files closed on threads instead, job 367415, and napi's tables 16.2 s against 11.5, job 364688);
   a radix pass on the top byte before `sort_unstable` for the index parts (12 to 34% faster on
   index-like keys in a benchmark, jobs 358825 and 358989, but the tables' sort took 208 and 196
   thread-seconds against 188 and 192, job 366674), and an in-place one (no faster than
   `sort_unstable`, job 358989); and reading the positions' varints eight bytes at a time without a
   branch on their length (5.0 to 5.8 ns a position at any length, against 3.5 to 5.3 ns for the
   byte loop at 2.0 bytes a position, 5.6 to 6.9 at 2.2 and 8.4 at 2.4, job 368731: about even on
   the bats' 2.0 to 2.3). Checks: `scan_contig_finds_what_it_did_one_at_a_time` compares the scan
   with the old one on many lengths and starts, runs of one base among them;
   `packs_as_the_table_does` every byte value from several starts; `kmer40_at_is_two_kmers_of_20`
   every start in sequences of 40 to 1,000 bases; the store's tests waiting blocks, flushes, blocks
   read back in runs and differences of 1 to 10 bytes; all tests pass in release and debug builds,
   and clippy is clean. End to end (job 368944, node-13-22, `bench/speed_ab.sh ab`: FastGA once,
   then 9e95f52 and this build in turn, twice), the sorted PAFs and `-v` counts are 9e95f52's, so
   FastGA's, on all four pairs. mmat took 33 and 48 s on napi against 38 and 40 (FastGA 145), 29 s
   on pieris against 32 and 33 (161), 53 and 54 s on napiself against 54 and 57 (179), and 172 s on
   the bats against 197 and 255 (664). Job 371615 ran on the same node at the same time, the likely
   cause of the slowest runs: this build's second on napi and 9e95f52's second on the bats, whose
   chains' threads sat idle (the bats' chains took 132 s for 577 s of user time), and FastGA on the
   bats (509 to 582 s in steps 9 and 10). In job 371615, 9e95f52 took 200 and 174 s on the bats and
   this build 172 and 170, and on napi 40.0 and 39.7 s against 35.7 and 35.9. On the bats the index
   scan takes 15 to 17 s (20 to 23), loading 5 to 6 s (13), and the tables and chains are as they
   were within the noise. Peak memory rose by 0.1 to 0.15 GB: 4.44 to 4.57 GB on the bats (9e95f52
   4.32 to 4.48, FastGA 4.79), 1.46 to 1.54 on napi (1.40 to 1.43), 1.47 to 1.48 on napiself (1.33
   to 1.34) and 1.41 to 1.48 on pieris (1.33 to 1.36). The waiting blocks, up to half of a store's
   limit, raise the scan's peak (the bats 2.46 GB against 2.19, napi 0.74 against 0.58), and on the
   butterflies the rise carries into the later phases.

12. Memory, and the seed merge (9 Dec 2026). After step 11 mmat's peak was above FastGA's on the
   butterflies: 1.46 to 1.60 GB on napi against 1.00. A build that counted its live allocations (job
   451852) showed that on napi the process held 1.5 GB in the chains with 0.85 GB in use: glibc
   keeps what a thread frees in its arena for the next allocation, and each phase frees blocks of
   sizes the next does not ask for (the index's blocks, the parts' entries, the seeds' blocks), so
   what the scan and the tables freed stayed resident under the chains. Three changes, none to what
   is aligned. `malloc_trim` hands the free memory back after the scan, after the tables and after
   each bucket of seeds (a fixed mmap threshold, `MALLOC_MMAP_THRESHOLD_`, held 1.26 GB instead but
   took 15% longer, job 450707; without the trim after each bucket napi peaked at 1.03 to 1.08 GB
   against 0.98 to 1.02, and napi with itself at 0.95 to 0.96 against 0.83 to 0.86, at the same
   speed, job 569198). The search threads' two contig buffers are made as long as the longest contig
   from the start: grown as contigs came, each could reach twice that, and napi's 16 took 357 MB,
   not 242. And a thread hands its seeds of a bucket to the store 1,024 at a time, not 4,096: at
   4,096 a thread's blocks for napi's 392 buckets took 25 MB, 200 MB over 8 threads in the tables.
   In job 562042 (two runs of each build, alternating with bffe79e's, on one node) the peak fell to
   1.00 GB on napi (bffe79e 1.57), 0.88 to 0.93 on pieris (1.47 to 1.50), 0.83 on napi with itself
   (1.37 to 1.47) and 3.40 to 3.42 on the bats (4.54 to 4.59, FastGA 4.79), now near what
   `AlignOptions::memory` says (the genomes, 1.5 times the budget and 64 MB a thread: 1.07 GB for
   napi, 3.07 for the bats), where it had been 0.5 to 1.5 GB above. The times are as they were: napi
   30.2 and 27.9 s (bffe79e 30.1 and 27.3), pieris 24.5 and 25.3 (23.8 and 23.5), napiself 45.8 and
   48.1 (50.1 and 48.6), the bats 143.6 and 147.8 (142.9 and 144.9), with their tables 56.8 and 56.2
   s (54.1 and 54.6) and chains 67.8 and 69.7 (69.9 and 70.4); memory handed back is faulted in
   again when it is next asked for, some 10 s more system time on the bats (99 to 103 s against 88
   to 91). One change was for speed, and it barely shows: the seed merge compares 40-mers as their
   index entries, under a mask of the bases they must share, where it shifted each 40-mer out of its
   entry and counted the leading zeros of two (`merges_match_their_first_form` checks that both
   merges and both self merges give the first form's seeds and counts on random tables with long
   shared prefixes). Its thread-seconds were lower in every case of jobs 558660 and 562042, by 1 to
   15%, but the tables' sort and 40-mers vary as much between nodes: the bats' tables took 49.5 to
   50.9 s against 55.5 to 55.6 in job 558660, and 56.2 to 56.8 against 54.1 to 54.6 in 562042. Tried
   and left out: a radix pass on bases 7 to 10 before the tables' sort, with a scratch buffer kept
   per thread (the bats' sort 145 to 149 thread-seconds against 145 to 147, and up to 0.4 GB more,
   job 455471; step 11 found the same without the scratch); trimming every 64 parts in the tables as
   well (no lower peak on the bats, 3.7 s more, job 454969); holding the chains to half the budget
   (napi 1.02 GB but 6 s more, the bats 20 s more, job 452940); and putting each bucket's seeds in
   place by contig pair as they are read, counted first, then sorting each pair's (the bats' sorting
   took 36 to 37 thread-seconds against 61, but reading 50 against 23, the writes to thousands of
   pairs' places missing the cache, and their chains 62.1 to 65.5 s against 63.0 to 67.4; on napi,
   with a few pairs to a bucket, reading took 5.9 to 6.2 thread-seconds against 2.0 to 2.1 and
   sorting 7.2 to 7.6 against 8.3 to 8.4; job 558660). So the bats' tables and chains are where step
   11 left them, about 55 and 68 s on these nodes; what is left there is the waves (29% of the bats'
   profile, job 451381), the two sorts (17%) and the merge (13%).
13. CIGARs, PSL and `compat` (9 Dec 2026). FastGA writes `-pafx`, `-pafm` and `-psl` by keeping
   each alignment's trace (the differences and B's bases in each 100 bases of A) in its .1aln and
   running a converter on it (ALNtoPAF -x or -m, ALNtoPSL), which loads the A contig and the
   stretch of B the alignment covers, finds the path again between the trace points with an O(np)
   alignment (`Compute_Trace_PTS`, in its GREEDIEST mode) and moves gaps where that leaves fewer
   mismatches (`Gap_Improver`). mmat now keeps the traces when a path is wanted: each alignment
   (`hits::Aln`, still 40 bytes) gains the number of a list and an offset in it, and each search's
   traces go into that list as a length and two bytes an interval, so duplicate removal moves 40
   bytes an alignment as before and the traces stay where they were written. After duplicate
   removal `src/align/realign.rs`, a port of the two functions and of the converters' walk along
   the path, finds the paths in pieces on all threads (an A contig is loaded once while any thread
   holds it) and the writers add the CIGAR (`cg:Z:` with =, X, I and D, or M, I and D) or write the
   PSL line. The port reads the bases as FastGA's buffers hold them, sentinels, padding and the
   top bytes of malloc's size field included; where Gap_Improver reads further, into what earlier
   alignments left in FastGA's per-thread buffers (FG-26), mmat reads a byte that matches nothing
   and counts it. Two FastGA quirks are kept: Gap_Improver leaves the differences as the trace
   search counted them, so FastGA's df:i:, column 10 and PSL's matches and mismatches are off by 1
   to 4 in 112 of the fixtures' 1,885 alignments (FG-25); and its `-i.7` is not its default, as
   1 - .7 is not .3 in floating point. The library gains `AlignOptions::cigar` (a `paf::CigarTag`:
   None, the default, Eqx or M), `GenomeAlignment::cigar` (an `Option<Cigar>`, with `matches()` and
   `block_len()` then FastGA's from the path) and `align::align_psl`; the command gains `-F
   paf|pafx|pafm|psl` (`-F`, as FastGA's `-f` is already `-f`) and `mmat compat FastGA ARGS...`,
   which takes FastGA 1.2's command line unchanged (its defaults: 8 threads, temp files in -P,
   $TMPDIR or '.'; genomes found by FastGA's names and extensions) and refuses in one line what
   mmat does not do (`-1:`, FastGA's .gix and .1gdb files, or a FASTA with one beside it, which
   FastGA would align instead, `-k`, `-S`, `-l` other than 100, `-i`). Checks:
   `bench/fastga_paf.sh cigars` keeps FastGA's records, traces and -pafx, -pafm and PSL lines for
   the six fixture cases (`tests/data/align/fastga_cigar.txt.gz`, 435 kB), and the unit test
   `paths_are_alntopafs` makes all 1,885 lines from the records alone, byte for byte, as the
   integration tests do through `align`, `align_psl`, `align_each` (whose CIGARs are checked
   against the bases), `mmat align -F` and `mmat compat FastGA` with a set of FastGA command lines
   and refusals. On the four genome pairs (`bench/cigar_pairs.sh`, one job each on EPYC 7713 nodes at
   16 threads: napi 455613, pieris 455614, napiself 455616, bats 455617) the sorted -pafx, -pafm and
   PSL are FastGA's, all lines (578,204, 270,888, 1,827,888 and 1,228,430), and the default PAF and
   `-v` counts are 0.1.0's byte for byte. Paths read past what is known in 35, 17, 120 and 384
   alignments, with FastGA's lines all the same. In the same jobs mmat took 18.9, 19.5, 43.7 and 122
   s for -pafx (-pafm and PSL within 3 s of it) against 17.8, 17.2, 42.8 and 104 s for the PAF
   alone (0.1.0: 18.3, 18.0, 43.6 and 99 s), the paths themselves 1.5, 1.5, 4.3 and 9.9 s; FastGA
   took 70, 77, 99 and 454 s for the search and 7.3, 6.6, 9.9 and 39 s for ALNtoPAF -x, so mmat is
   2.3 to 4.5 times faster with paths in every format. Peak memory with paths was 2.02, 1.88, 2.02
   and 5.41 GB against 1.96, 1.86, 1.95 and 5.27 GB without (FastGA's search 1.56, 1.57, 2.76 and
   4.01 GB, its converter about 0.2 GB).
14. SAM and CRAM from `align` (9 Dec 2026). `mmat align -F sam` writes a record per alignment in
   the PAF's order, and `-F cram` the same records as CRAM through `sam::CramWriter`. The second
   genome, PAF's target, is the reference (RNAME, with an `@SQ` line for each of its sequences, or
   the first genome's with itself) and the first genome's sequences are the queries (QNAME), as
   PAF's columns have them, as minimap2 writes SAM and as `paftools.js sam2paf` reads it back; it
   is the reverse of minimap2's argument order, which takes the reference first. The CIGAR is the
   `-pafx` path between hard clips (soft clips would put whole chromosomes in SEQ), with M for =
   and X unless `--eqx` asks for them (SAM only: CRAM keeps M); SEQ is the aligned query bases,
   upper case, reverse-complemented on the reverse strand (`--no-seq` writes `*`); MAPQ is 255 and
   `NM:i` the CIGAR's X, I and D, not FastGA's df, which can be a few more (FG-25). A column is =
   or X as the bases say, as `samtools calmd` reads them: the path compares two-bit codes, in which
   FastGA reads IUPAC letters other than N as a, so an alignment whose spans hold any letter but a,
   c, g or t is compared again letter by letter. SAM wants one primary record a query: as minimap2
   marks them (its mask level 0.5), the alignment with the most matches (PAF column 10, then the
   longest, then the first) is primary, and going down that order one that overlaps a primary or
   supplementary alignment on the query by more than half the shorter of the two is secondary
   (0x100), and any other supplementary (0x800), so the records without 0x100 tile each query
   sequence and those with it are its other copies. Query sequences without an alignment get no
   record (minimap2's `--sam-hit-only`), and with no alignments the header alone is written. The
   library gains `align::align_sam` and `align::align_cram` (given a writer of the reference
   genome), `GenomeAlignment::alignment` (an `Alignment`, for its CIGAR, cs string or `verify`),
   and the builders `sam::Writer::eqx`, `sam::Writer::seq` and `sam::CramWriter::seq`. FastGA
   writes no SAM, so the checks are of consistency: `tests/align_sam.rs` checks every record of the
   fixture cases against FastGA's `-pafx` line and the bases, the flags against the rule, `-F sam`
   and `--no-seq` against `--eqx`, the CRAM read back by mmst, and the command line;
   `bench/alignsam_pairs.sh` runs `-F paf`, `pafx`, `sam --eqx`, `sam`, `sam --no-seq`, `cram` and
   `cram --no-seq` on a genome pair and `bench/alignsam_check.py` checks each record against its
   `-pafx` line in the same way, the CRAM read back by `samtools view` and `mmst view`, `samtools
   quickcheck`, and `samtools calmd -e` on the sorted SAM (NM as mmat's, = and X where the bases
   say). On the four genome pairs (one job each at 8 threads; with the final build, as3_napi
   596640, as3_napiself 596649 and as3_bats 590026, and pieris with the build before it, 581809,
   whose `-F sam --eqx` output is the final build's byte for byte on all four pairs, jobs
   586826-586849) every record matched its `-pafx` line, every = and X its bases and every NM
   calmd's: napi 578,204 records over 43 query sequences (43 primary, 188,512 supplementary,
   389,649 secondary), pieris 270,888 over 39 (211,132 supplementary, 59,717 secondary), napiself
   1,827,888 over 43 (215,546 supplementary, 1,612,299 secondary), and the bats 1,228,430 over 122
   (879,672 supplementary, 348,636 secondary). Comparing the bases again changed no column on these
   pairs. `samtools view` read the CRAM back as the SAM's records, as `mmst view` did for napi and
   pieris (581808, 581809); for the others it was stopped after 30 minutes, as mmst (0.2.0 and
   0.2.2 tried; 0.2.4's source is the same there) loads a whole reference sequence again for each
   record of a slice over several sequences, keeping four (`CACHED` in its reference.rs), and
   records in the query's order make every slice span several: pieris took 953 s against samtools'
   2.3 s, napi 4,644 s against 3.2 s, and pieris sorted by position 1.6 s (job 584687). The CRAM is
   about the PAF's size, 42.5, 29.7, 91.1 and 215.7 MB for napi, pieris, napiself and the bats
   against 60.6, 28.9, 194.5 and 140.5 MB of PAF, 197, 132, 482 and 949 MB of `-pafx`, and 961,
   338, 1,731 and 2,937 MB of `-F sam --eqx`; without the bases (`--no-seq`) the CRAM is 17.8,
   11.6, 42.9 and 69.6 MB. Writing SAM or CRAM takes a few seconds more than `-pafx`, as each
   record's query bases are read and written on the one thread that writes: in jobs 586826-586849,
   run alternately twice, `-F sam --eqx` took 44, 43 to 47, 73 to 74 and 187 to 197 s against 39,
   40 to 43, 61 to 62 and 158 to 159 s for `-pafx`, and `-F cram --no-seq` 44, 39, 70 and 175 s;
   with the bases, `-F cram` took 40, 88 and 240 s on napi, napiself and the bats against `-F
   paf`'s 34, 65 and 189 s (jobs 596640, 596649, 590026). Before the bases were compared again only
   where a span holds a letter other than a, c, g or t, comparing every alignment's cost up to 14 s
   more (napiself and the bats).
15. The chain phase (27 Dec 2026). A profile of 9c54bd2 over the chain phase alone
   (`bench/chain_profile.sh`, job 767970) puts 65 to 76% of its CPU in the waves, 7 to 12% in
   sorting each bucket's seeds, 1 to 6% in unpacking contigs (the bats unpack 449 Gb, as B is loaded
   again for each pair) and 0.6 to 1.5% more in clearing the buffers they go into, and under 5% in
   the chain merge and the hit loop. Calls of the aligner that repeat an earlier call's inputs in the
   same pair are too few to keep answers for: 4 of 697,054 on napi, 51 of 824,199 on napi with itself
   and 39 of 2,081,048 on the bats (job 768309). The threads had been off the CPU for a quarter to a
   third of their bucket time: with 8 threads on 8 slots other processes run on the job's CPUs
   (28,887 and 34,893 involuntary context switches in two napi runs against 718 and 829 on 16 slots,
   109,234 against 3,824 on the bats), and the chains took 22.1 s on napi and 98.5 s on the bats
   against 13.7 and 63.8 s on 16 slots, for the same CPU time (jobs 768218 and 768219, two nodes).
   So time with 16 slots for 8 threads, as `speed_ab.sh` does. Two faster sorts were tried, each
   giving exactly `sort_unstable`'s order (jobs 770377 and 770555: two rounds of 9c54bd2 and each
   variant in turn on one node, every sorted PAF the same). A least significant digit radix sort over
   only the bits in which a bucket's seeds differ (9 passes of 11 bits on the bats; 8 bits a pass
   did no better) took twice as long, sorting in 110 to 119 thread-seconds on the bats against 52 to
   53 and in 34 against 19 on napi with itself, with 0.5 GB more memory on the bats. Sorting 64-bit
   keys, each field as its offset from the bucket's smallest, fits every bucket of napi (51 to 63
   bits) and none of the bats' (67 to 71), and was no faster where it fits (6.5 to 7.0
   thread-seconds against 6.8 to 7.0): `sort_unstable` is bound by its comparisons, not by the 16
   bytes it moves, and stays. Kept: a contig buffer keeps the length of the longest contig it has
   held and a sequence's bytes end at its own (`Seq::bytes`), so loading a contig clears only memory
   never used before; `reused_memory_reads_as_fresh` compares every byte and every read past either
   end with a fresh load. Its gain is within the noise of these runs (the bats' runs took 116.6 to
   129.0 s against 120.9 to 128.1 s).

16. The waves again (29 Dec 2026). On chromosome 1 of ilPieNapi1.2 with itself at one thread
   (EPYC 7713, job 834916), d2a7f2b's two AVX2 wave functions take 49.6% of the cycles, about 890
   cycles a wave. A wave is 6.0 groups of eight diagonals (92% of lanes in use), a group takes 1.20
   rounds of gathers, and 4.3 lanes a wave are handled one at a time (1.1 pass a trace point; 3.4
   are flagged as a possible best point, of which 2.1 are). Within the waves about 20% of the
   samples fall on the two gathers, 14% on the lanes handled one at a time, 13% on widening masks to
   64 bits and updating the history, and 7% on the runs of matches. Three rewrites were timed, each
   giving d2a7f2b's counts exactly, with d2a7f2b in turn on one node, two rounds each: the history
   as two 32-bit halves (no widening; 1.5% fewer instructions); sixteen plain loads in place of the
   two gathers (the eight lanes' reads lie within 16 bytes on both sequences in 78% of rounds and
   within 32 in 97%; 12% more instructions); and the halves with the one-at-a-time lanes done in one
   pass after the wave's groups, the best lanes found exactly from a running maximum (3% more
   instructions, 180 million branch misses against 209). None changed the cycles: d2a7f2b took 30.0
   to 33.6 billion, the rewrites 30.6 to 34.0 billion, and cycles drift about 5% within a job. So on
   Zen 3 the loop is bound neither by its instructions nor by its branch misses, more likely by each
   group's chain of loads, gathers and comparisons, and none was kept. The patches, timings and
   `wave_prof.sh` are in `wave_experiments/` in the bench folder on Lustre. Left: a 32-byte load and
   a permute in place of each gather (at most about 5%, by the gathers' share), and a NEON loop for
   Apple Silicon, which runs the scalar loop.

17. The chain phase again (30 Dec 2026). A profile of b4f96b2 (napi at 8 threads on 16 slots under
   perf, job 909528) gives a run of 22.8 s: the index scan 2.3 s (72% of the 8 threads busy), the
   tables and merge 6.4 s (97%), the chains 11.9 s (97%; 99% of the threads' time in buckets) and the
   PAF 0.2 s. In the chains the waves take 71% of the samples and the narrow waves 5%, sorting each
   bucket's seeds 7.3%, unpacking contigs 2.9% and `Searcher::pair` 2.1%; in the tables and merge,
   sorting each index part takes 28%. On the bats (job 909829) the chains are 59% waves and 5.5% narrow
   waves, 10.7% seed sort, 5.2% unpacking (449 Gb) and 3.8% `pair`, with 96% of the threads busy. So the threads that
   step 15 found off the CPU were the 8 slots' doing; on 16 only napi with itself idles, keeping 83%
   of its threads busy in the chains, as its last bucket starts at 20.2 s of 22.0 (a bucket's time
   follows its seeds poorly: 4.2 s for 1.67 million, 2.0 s for 2.88 million). Whether the waves wait
   on their chains of dependent steps was measured with the node's second hardware threads (job
   909528, one node): `-t 8` on one hardware thread of each of 8 cores against `-t 16` on both
   threads of the same cores (15 threads, as the job held 7 whole cores and 2 halves). The bats'
   chains took 43.6 and 43.3 s against 50.3 and 54.1 s (whole runs 84 s against 101 and 107), napi's
   11.1 and 11.6 s against 11.5 and 11.5 (its biggest buckets bound the phase; whole runs 18.4 and
   18.9 s against 20.7 and 20.5), every sorted PAF the same. A second thread on a core gives the
   chains about a sixth more, an ordinary gain for two hardware threads, so running a seed's forward
   and reverse waves in step in one thread, whose gain that would bound (less what a second wave's
   state takes of AVX2's 16 registers), was not tried; on a machine with two threads a core, `-t`
   twice the cores is the cheaper way to that sixth. Unpacking only B's windows was not tried either:
   it would save at most the bats' 5.2% of the chains (1.4 to 2.9% on the butterflies; about 2% of a
   bats run), and as an alignment's reach in B is known only after its waves, every reader of B (the
   AVX2 gathers, the scalar runs, the realigner) would have to notice a read outside the window and
   the pair be searched again, in both modes. Two seed sorts were tried, each giving
   `sort_unstable`'s order (`sort_experiments.patch` in `chain/` in the bench folder; job 909789:
   main and each variant in turn, two rounds, on napi, napi with itself, pieris and the bats, every
   sorted PAF the same). Sorting each 1,024-seed block as it is made, and the bucket then with the
   stable sort, which merges runs, took 12.1 to 12.7 thread-seconds on napi against 8.0 to 9.2, and
   35.0 to 35.1 against 22.4 to 24.3 on napi with itself. A most significant digit radix sort (the 11 bits
   below the highest bit in which a range differs, then `sort_unstable` on ranges of up to 4,096)
   took 13.6 to 17.2 and 38.2 to 40.1, and on the index parts gained nothing (21.0 to 22.6
   thread-seconds against 21.6 to 23.6 on napi). On the bats, on a busy node (one build's runs took
   167 to 267 s), the runs took 113.2 and 153.4 thread-seconds and the radix sort 134.8 and 135.1,
   with 0.55 to 0.75 GB more memory, against 64.5 to 112.7. On made-up keys (1.75 million index entries, 3
   million seeds) every digit and leaf tried, 6 to 11 bits and 32 to 4,096 values, was slower than
   `sort_unstable` (157 ms or more against 110 to 142; 253 or more against 186 to 317): it spends
   about 2.7 ns a value a level even in cache, and a pass of scattering costs more than the levels
   it saves. Nothing was kept. Left: napi with itself's last bucket (17% of its chains' thread
   time idle), which a better guess of a bucket's time, or splitting the biggest, might shorten.

**Where FastGA's time goes** (step 1; `bench/s3/prof/`: `prof.sh` runs FastGA under perf on prebuilt
indexes, `agg.py` sorts the samples by FastGA function and source line, `cmp.sh` compares builds;
jobs 93721-93723, 95591-95592, 97411-97412). The waves (forward_wave and reverse_wave) are 76 to
81% of the CPU of FastGA's own phases on napi and on napi with itself, and 57 to 58% on the bats,
where loading and complementing the contigs again for each contig pair takes another 12 to 13%
and the adaptive seed merge 10%. Seed sorting is 4 to 8%, chains under 2%, and duplicate removal,
la_sort, la_merge and the PAF step under 1% each. During its alignment search FastGA keeps only
3.6 to 4.4 of its 8 threads busy. Inside the waves, 35% is extending matches (a byte at a time,
updating the 60-column history per base), 30% choosing each diagonal's predecessor (a
data-dependent three-way branch), 24% storing its state in seven arrays, 6% trace points. The
profiled build (v1.2 source, `-g -fno-omit-frame-pointer`; both it and the container are Ubuntu
gcc 11.4, no FMA or AVX) gives the container's sorted PAF exactly, the same time on napi and 11%
more on the bats; perf costs nothing measurable (job 95592, one node). So for the gate: with 8
threads kept busy, FastGA's waves alone would take 46 to 51 s on napi, where stage 2 takes 22 s and
the gate allows 72 s in all, and 125 to 155 s on the bats, where stage 2 takes about 3:00 and the
gate allows 3:53. napi needs only full use of the threads; the bats need the waves about 2.5 to 3
times faster per thread than FastGA's too, or a faster stage 2. Candidates that keep every result
bit for bit (step 3's fuzzing checks them): compare 8 or more bases at a time and update the
history in bulk; choose the predecessor without branches; one 32-byte record per diagonal
instead of seven arrays; unpack each contig once per thread, not once per contig pair. Note:
`bench/napi/fastga.paf.gz` is cut to 12 columns (no dv or df), so the gate needs full PAFs
(`bench/fastga_pairs.sh` with `KEEP_PAF=1`).

**The API before release** (8 Dec 2026). With the gate met, the library and the command were tidied
so that what they offer can stay as it is. `align::align_each` hands over each alignment as a
`GenomeAlignment` (the two spans, the strand, the differences, and the PAF's estimated matches,
block length and divergence), in the PAF's order, as `search` and `place` hand over theirs; on the
fixtures its alignments, written out, are FastGA's PAF at 1, 2 and 4 threads. The options structs
and the structs of counts and placements are `#[non_exhaustive]`, so settings and figures can be
added without breaking callers. The call log is no longer a public option (`MMAT_CALLS=FILE` for
the command), nor are the spill and searched-again figures in `Counts` (the tests that use them
moved inside the crate, to `src/align/tests_fastga.rs`), and `Counts`' `alns`, `live` and `cover`
are now `alignments`, `non_redundant` and `non_redundant_bases`. `mmat align --counts=tsv` prints
the counts as a header and one row. The help no longer lists `index`, `compat` and `--cigar`,
which only said they were not written, and says instead what is not written yet. Output is
unchanged: the PAF and `-v` of napi (578,204 lines) and of napi with itself (1,827,888) are
byte-identical to 9e95f52's (job 355948).

## Stage 5: `mmat index` (9 Dec 2026)

**Where the time goes without an index** (job 452283, P. napi, 319 Mb, EPYC 7713, 8 threads).
Reading and packing the gzipped genome takes 1.1 s. A search for one 1 kb query takes 0.70 s
through the library on 8 threads and 2.4 s on one, nearly all of it the scan of the genome (the
query's words have about 0.9 million hits in it); from the command line, reading included, it takes
1.0 s and 4.8 CPU seconds. In the 2,000-piece batch (158 s) the scan is 50 of 1,149 CPU seconds
and the traceback 1,054, and in `place`'s (22 s) the scan is 51 of 151. So an index of the genome
cannot make the batch much faster (at most the scan and the 1 s of reading), but it removes most
of the work of a search for a few queries.

**What was built.** `mmat index GENOME` writes `GENOME.mmat`: the packed genome, and for each
22-bit key of dc-megablast's 11-of-18 template the places in the genome where a word with that
key starts (4 bytes each while the packed genome is under 4 Gb, else 8), as offsets and positions,
the layout of the query lookup. The file is little-endian, with a versioned header and sections on
4,096-byte boundaries (`src/search/index.rs` documents it); for napi it is 1.43 GB and takes 13 s
to build (70 CPU seconds, 1.55 GB of memory). `search` and `place` use `GENOME.mmat` when it is
there (or `--index FILE`, or a `.mmat` file given as the genome; `--no-index` reads the genome),
and refuse one whose genome file has changed: the header keeps the file's size and a hash of its
bytes, which takes 0.17 s to check for napi's 107 MB. With an index the genome is read from it,
and when the queries' word hits are few (times the threads, at most one per 4 genome letters, and
at most 2^26) they are looked up rather than scanned for. A piece of the genome then takes its
hits from that list, in the order the scan would have found them (by diagonal and subject
position), and is not decoded at all if no two hits on one diagonal are close enough to be a pair:
everything after the word hits is the same code. Otherwise the index's genome is scanned as
before. The file is mapped into memory; on a node where it is not yet in the page cache, the
pages a search needs are read in on up to 32 threads at once, as Lustre gives a page one at a
time in 3.7 ms and sixteen at a time in 0.48 ms each (job 461112). On a node with a fresh copy of
the index (job 461704), the first one-query search then took 2.0 s rather than 14.5 s and the first
twenty 0.60 s each rather than 3.1 s; with the file in memory, 0.27 s rather than 0.23 s (finding
which pages are missing costs about 30 ms). (Asking the system to read them, `MADV_WILLNEED`, did
nothing on Lustre.) The library's
`Index` (`build`, `build_from_file`, `save`, `open`, `built_from`, `genome`) searches one query in
the calling thread (`search`, `place`) or a set on many threads (`search_all`, `place_all`).

**Results** (job 455651, same machine type). Every output is byte-identical with and without the
index: the 2,000 pieces searched one at a time from the command line, concatenated, are blastn's
4.26 million lines, as are the same 2,000 searched one at a time through the library, and the
batch searched with the index; the 200 one-query places and the batch's places are those without
the index; and on 1 to 256 queries at once looking up and scanning give the same lines at 1 and 8
threads. The search fuzz (jobs 456094, 456096, 456098: 200 cases each of the edge, repeat and chunk
modes, each searched without an index, with its words looked up, and with the index's genome
scanned) gives the same output all three ways in all 600 cases; against blastn the only
differences are the five repeat cases among the 27 known (above). From the command line a
one-query search takes 0.52 s rather than 0.96 s with the index checked against the genome, and
0.36 s with the index named as the genome (CPU 1.1 and 0.86 s rather than 4.8); the 2,000 pieces
one at a time took 1,061 s rather than about 1,900. Through the library, in one thread, a query
takes 0.086 s rather than 2.4 s (medians; 0.45 s on average, as queries with many hits spend most
of their time in the traceback, which the index does not change): the 2,000 took 907 s rather than
about 5,000. Placing one query takes 0.080 s rather than 2.3 s (median; 0.15 s on average). How
many queries are worth looking up (wall seconds, lookup / scan, napi, 1 kb queries): at 8
threads 0.55 / 0.76 for one query, 0.43 / 0.79 for 4, 0.91 / 0.97 for 16, 5.0 / 4.2 for 64 and
27 / 21 for 256; at one thread 0.51 / 2.66, 0.63 / 2.85, 1.61 / 3.72 and 17.8 / 19.3 for 1, 4,
16 and 64, and 111 / 106 for 256.

## Stage 6: `mmat net` (28 Dec 2026)

Asked for by mmhap (hub note from tools, 28 Dec): keep two haplotypes' allelic alignments, each
base in one at most, chosen by chain score, as UCSC's chainNet does, and offer paftools.js call's
rule, which mmhap's first output must match.

**What was built** (`src/net.rs`, `src/bin/mmat/net.rs`). Alignments of the same two sequences and
strand are chained by a dynamic programme over query starts (gaps up to `max_gap` on both genomes,
overlaps under half the shorter alignment; an alignment scores 1 a match, -1 a mismatch and
`gap(L) = L/100 + 2·bits(L)` a run of L gaps; a link costs its overlap plus `gap()` of the bases
skipped on each genome). The net takes chains best first and each alignment, best first within its
chain, whole if no base of it on either genome is kept already, else cut to the stretches that are
free (trimmed to start and end with matches, at least `min_len` long; the piece's CIGAR, `cs:Z:`,
`NM:i:`, `dv:f:` and counts recomputed). A chain whose kept parts score under `min_score` is
dropped. `--paftools` is a copy of paftools.js call's sweep (minimap2 2.28-r1209's), over records sorted as its
usage's `sort -k6,6 -k8,8n`.

**The synteny rule.** The first version left 24.4 Mb of mmat's birch net (6.9%) paired off each
hap1 chromosome's main partner, against 2.8 Mb in minimap2's net: in the gaps between an allelic
chain's alignments, a transposon only hap1 has was paired with an unrelated one only hap2 has
(6,075 chains nested in a better chain's span, 23.6 Mb). minimap2 avoids it because its chains
span their gaps. So a chain inside a better kept chain's span, on either genome, is now kept only if
it is syntenic with it (same two sequences, and on the other genome within `max_gap` of the gap it
fills) or scores `min_nonsyntenic` (20,000): UCSC's `netSyntenic` and `netFilter -syn`, made
symmetric. Of the chains kept without it, 6,993 go (27.3 Mb of hap1), and 284 others are kept in their place
(0.97 Mb); the main-partner share goes from 93.1%
to 99.6% and pairing agreement with minimap2's net from 94.6% to 97.3%. The R bases it gives up
(4.50 Mb of 127.48 Mb) are 96.8% inside minimap2's deletions (hap1 only) and had been paired with
another hap2 sequence; of the R bases minimap2 aligns, 96.99% were kept before and 96.87% after.

**Results** (birch, `bench/net_birch.sh`; docs/details.md has the numbers). `--paftools` gives
paftools.js call's 1,429 R lines exactly, in 1.2 s.

## Builds

`cargo build`/`cargo test` run on farm22-agentic1 (52 cores; `-j 8`), outside Claude's sandbox
because the repository and `CARGO_HOME` are on /software. Timings and anything heavier go to LSF with
`bq`, from the Lustre bench directory.
