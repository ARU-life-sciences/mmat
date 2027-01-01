# bench: mmat against the tools it replaces

Farm-scale checks, run as LSF jobs from the Lustre bench directory
`/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench`, where the inputs and results live (the
scoping baselines made them: `query/queries.fa`, 2,000 random 1-kb pieces of _P. rapae_ ilPieRapa1.1
without Ns, and `query/blastn_dcmega.out`, BLAST+ 2.16.0 `blastn -task dc-megablast -outfmt 6
-evalue 1e-10` against _P. napi_ ilPieNapi1.2).

Genomes: _P. rapae_ ilPieRapa1.1 (GCA_905147795.1), _P. napi_ ilPieNapi1.2 (GCA_905475465.2),
_V. murinus_ GCA_963924515.1, _P. auritus_ GCA_963455305.1, mVesMur1's haplotypes
GCA_963924515.2 and GCA_963924695.2, and the birch dhBetPend1's haplotypes GCA_965285875.1 and
GCA_965285905.1.

## search.sh: mmat search against blastn

```sh
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
cp /software/team301/mmat/target/release/mmat bin/mmat-TAG      # freeze the binary first
bq -n 8 -m 24G -t 2h -J mmat_search -- /software/team301/mmat/bench/search.sh $PWD/bin/mmat-TAG 3 blast
```

On one node: `mmat search -e 1e-10` three times (reading the gzipped genome itself), then, with
`blast`, `makeblastdb` and `blastn -task dc-megablast` on the decompressed genome in node-local
/tmp, as the baseline ran. `TASK=blastn` or `TASK=blastn-short` in the environment
(`bq ... -- env TASK=blastn .../search.sh ...`) runs that task of both instead, against
`query/blastn_TASK.out`. Results go to `search/JOBID/`: `times.tsv` (wall, CPU, peak memory),
`env.txt` (node, CPU, versions), `compare.tsv`, and `differences.txt` with the first differing lines;
mmat's output is kept (`mmat.out`) only if it differs from blastn's. To time a change, give the
binary before it as `REF` (`bq ... -- env REF=$PWD/bin/mmat-OLD .../search.sh $PWD/bin/mmat-NEW 2`):
each round runs `REF` then the new binary on the same node (`ref.N` in `times.tsv`), and
`compare.tsv` says whether their outputs are the same (`ref_vs_mmat`). `MMAT_ARGS` (and `REF_ARGS`
for `REF`) add options to `mmat search`. blastn searches the 2,000 pieces in batches, and a piece's
hits can depend on its neighbours there; mmat searches each piece as blastn does a file of one
query, so for the byte-for-byte comparison with the whole-file run give `MMAT_ARGS=--one-batch`.
By default 9 pieces differ from it (2 with megablast, 7 with blastn; none with dc-megablast or
blastn-short), each as blastn gives it alone.

`compare_search.py MMAT BLAST QUERIES` reads both outputs a query at a time and reports whether they
are byte-identical, lines in common and apart, and the stage-4 gate: pieces found (a hit of at least
100 columns with e-value at most 1e-10; mmat at least 99% of blastn's), the same best place for at
least 99% of pieces both found, and how many hits with the same coordinates have e-values within 2x.
It was checked on an identical pair (all equal, gate passes), a pair with one e-value changed and one
line dropped (both counted), and a pair missing a query (gate fails).

## search_fuzz.sh, search_screen.sh: fuzzing search against blastn

```sh
bq -a 1-8 -m 2G -t 4h -J fuzz_chunk -- /software/team301/mmat/bench/search_fuzz.sh chunk 25 OUT BIN...
```

`search_fuzz.py MODE SEED DIR` makes a random genome with mutated copies of the queries planted
where mmat's or BLAST's handling of a long sequence changes: across mmat's 1 Mb pieces (`edge`), in
tandem-repeat queries (`repeat`), or across BLAST's 5 Mb subject chunks (`chunk`); `short` makes
queries of 18 to 90 letters (a third of them tandem repeats of 2 to 6 letters) for blastn-short.
The same mode and seed give the same files. `search_fuzz.sh` runs blastn and each mmat build on
every case and keeps the cases whose output differs (`OUT/results.tsv`); `search_screen.sh`
compares two mmat builds without blastn and runs blastn only where they differ. Both run the task
named by `TASK` in the environment (default dc-megablast), with its default e-value. Counts of
every run are in `fuzz/summary.tsv`; the tandem-repeat cases that stayed open until stage 4's tasks
are in `fuzz/repeat_open.tar.gz`.

## search_checks_gate.sh, search_long.sh, search_reads.sh, search_many.sh, search_prof.sh: the search checks

```sh
cd bench/search_checks   # on Lustre; each script's header has its bq line
bq -a 1-11 -n 8 -m 16G -t 12h -J srch_gate -- $PWD/gate.sh
```

The checks of branch search-checks (blastn's DUST, dc-megablast's approximate ungapped extension,
the search space in 128 bits), each against blastn 2.16.0; `search_cmp.py` compares two `-outfmt 6`
files query by query. `search_checks_gate.sh` runs a build against main on the 2,000 pieces, the
tiles and the 200 mixed queries, each query alone and `--one-batch`, and blastn where they differ:
all 10 sets were byte-identical but mixed dc-megablast, which lost exactly its 3 lines blastn lacks
(and then equals blastn on the whole file, 6,574,287 lines). `search_long.sh`: 20 Asteraceae
organelle contigs (150-451 kb) against Arctium minus (1.9 Gb): byte-identical to blastn in both
modes with megablast (203,191 lines; 17 s against blastn's 59 s) and dc-megablast (284,849 lines;
123 s against 391 s), and blastn's task (308,582 lines; 797 s against 735 s). `search_reads.sh`: simulated 150-bp reads with megablast; at 20,000 reads mmat
takes 76 s and 2.1 GB, blastn 304 s and 4.3 GB, and `--one-batch` equals blastn's output (7,188,043
lines); but mmat held every query's preliminary alignments until the end (about 0.1 MB a read
here, 360 lines a read), so 100,000 reads took 9.9 GB; it now holds one batch's (`search_batches.sh`). `search_many.sh`:
the genome as 319,300 pieces of 500-1,500 letters; where a query hits more than 500 sequences,
mmat keeps other ones than blastn's 500 (284 of 2,000 queries with megablast); with
`-max_target_seqs 1000000` the two are identical. `search_prof.sh`: perf's self time per function:
gapped extension dominates (`trace_one` 58-82% with blastn and dc-megablast, greedy extension
62-79% with megablast).

## search_targets.sh: `--max-target-seqs` against blastn on many sequences

```sh
cd bench/targets   # on Lustre
bq -n 8 -m 16G -t 12h -J tgt_many -- $PWD/search_targets.sh BINARY OUT
```

`search_many.sh`'s 319,300 sequences and 2,000 queries, with mmat in both modes against blastn
2.16.0 at `-max_target_seqs` 500 (megablast, dc-megablast), 1, 5, 50, 2,000 (megablast) and 50
(dc-megablast). blastn traces only a query's best 550 sequences by their preliminary alignments
(`GetPrelimHitlistSize`, `Blast_HitListUpdate` in `blast_hits.c`), and since branch target-seqs
mmat does the same: all 14 comparisons are byte-identical (266,781 lines for megablast at 500,
473,579 for dc-megablast), where main differed in 284 and 459 queries.

## search_batches.sh: query batch sizes against time and memory

```sh
bq -n 8 -m 32G -t 12h -J srch_batches -- $PWD/search_batches.sh BINARY OUT [SIZE...]
```

One build's `search --batch-letters` at several sizes against P. napi: 100,000 simulated 150-bp
reads with megablast, or `QUERIES=FILE` with each task in `TASKS` (`GENOME=FILE` for another
genome); `gate.txt` says whether every size gave the same output. The reads (job 937453, EPYC 7713,
8 threads; one output throughout): 536 s and 9.68 GB in one batch, 431 s and 3.87 GB at 5,000,000
letters, 399 s and 1.77 GB at 2,000,000 (the default), 395 s and 1.12 GB at 1,000,000, 407 s and
0.65 GB at 500,000. Small batches cost little: in `search_checks_gate.sh` with `NEW_ARGS="--batch-letters
150000"` (the pieces in 14 batches; job 942300) all 11 sets were byte-identical to main in both
modes, the pieces took 485 s against 448 s with blastn's task, and the mixed queries 881 s against
811 s (in 0.87 against 3.09 GB); against the genome cut into 319,300 sequences (job 959357, 4
threads), 14 batches of the pieces took 69-77 CPU seconds with megablast against 60-64 in one.

## place.sh: mmat place against blastn's best hit

```sh
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
cp /software/team301/mmat/target/release/mmat bin/mmat-TAG
bq -n 8 -m 8G -t 2h -J mmat_place -- /software/team301/mmat/bench/place.sh $PWD/bin/mmat-TAG "32 64 128"
```

`mmat place -e 1e-10 -k K` once per candidate count K, timed. Results go to `place/JOBID/`:
`place.kK.tsv`, `compare.kK.tsv`, `differences.kK.txt` (pieces placed differently, first 10) and
`times.tsv`. `compare_place.py PLACE BLAST` takes blastn's first line per piece as its best hit and
reports pieces found (as above), the same best place (same sequence and strand, overlapping
blastn's), e-values within 2x, and how many best hits are identical to blastn's (coordinates,
e-value, bits). The gate: found and same best place both at least 99%.

## mtpt.sh: poa's plastid-to-mitochondrion set

```sh
bq -n 8 -m 8G -t 1h -J mmat_mtpt -- /software/team301/mmat/bench/mtpt.sh $PWD/bin/mmat-TAG
```

poa's transfer trial (its `build/transfer/samples.tsv`): five species' plastid contigs as queries
against their mitochondrial contigs, `-task dc-megablast -evalue 1e-10 -max_target_seqs 50`, which poa
scored as 132 of 143 plastid genes found. The script runs blastn and `mmat search` on each pair and
reports whether the outputs are byte-identical (`mtpt/JOBID/summary.tsv`); where they are not,
`compare_search.py` says how. Identical output means poa's count holds for mmat without poa's scorer.

## The FastGA fixtures

The test genomes in `tests/data/align` come from `make_align_fixtures.py` (slices of the 3 Mb pairs
in `s2/pairs`). FastGA 1.5.2's outputs on them (tag v1.5.2, 7b3e108, built with its Makefile in a
directory given as `FG`) come from `fastga15_paf.sh` (`fixtures`: sorted PAF and PSL lines with and
without masks, and `-v` counts; `counts`: the `-v` counts at 1, 2 and 4 threads and with `-f4 -c60
-s400`), `fastga_paf.sh` (each alignment's record with its PAF, `-pafx`, `-pafm` and PSL lines) and
`fastga_calls.sh` (each hit and local alignment). `fastga_spec.sh`, `fastga_wave.sh` and
`dedup_fixture.py` made theirs from FastGA 1.2's C; FastGA 1.5.2's gives the same scoring tables,
the same base frequencies on the four genomes of the real pairs (job 811822) and the same answers
on the 300 wave cases, and mmat matches it call by call. Its waves start from 1.5's initial best
point (a case of `fastga_wave_fg.fa`, `start-parity`), which 1.2's 300 cases never reached.

Until 2026-12-16 mmat also copied FastGA 1.2 and 1.5.1 (`--fastga 1.2`, `--fastga 1.5.1`; mmat 0.2.1
has 1.2), and `counts.sh`, `fastga_pairs.sh`, `fastga_expected.py`, `fastga_e2e.sh` and
`cigar_pairs.sh` checked 1.2 on whole genomes against the module `fastga/1.2-c1`; they are in git
before then (PLAN.md has their results).

## fastga_spec.sh: FastGA's alignment scoring, from its own C

`bash bench/fastga_spec.sh FASTGA_SRC` builds `fastga_spec.c` against FastGA v1.5.2's source (its
`align.c`, `GDB.c` and helpers, with FastGA's compiler flags), runs `New_Align_Spec` on 572 cases
and writes `tests/data/align/fastga_spec.tsv`. The cases are every bias bin at every `-i`, a few
ulps either side of each bin edge, no bases, random frequencies, and the test genomes' base
frequencies as FAtoGDB stores them. Each line holds the integers and FNV-1a hashes of the two
32,768-entry tables, which `src/align/spec.rs`'s tests must reproduce. With `GENOMES="x.fa.gz ..."`
and a larger random count (third argument), it writes a file for the ignored test instead:
`MMAT_SPEC_CASES=FILE cargo test --release --lib spec -- --ignored` (job 98597: the five genomes of
`counts.sh` and 2,000 random cases).

## fastga_wave.sh: FastGA's local aligner, from its own C

`bash bench/fastga_wave.sh FASTGA_SRC fixture` builds `fastga_wave.c` against FastGA v1.5.2's `align.c`
(FastGA's compiler flags) and writes `tests/data/align/fastga_wave.fa.gz` and `fastga_wave.tsv`:
300 random cases from `fastga_wave.py` (seed 1, lengths at 0.3) and FastGA's answer to each, the
A path's end points, differences and trace, which `src/align/wave.rs`'s tests must reproduce. Each
case is a pair of sequences, a tube of diagonals on an anti-diagonal, the borders FastGA passes,
the strand, and genome A's base frequencies with an `-i` value. The kinds are planted homologues
at 0 to 40% substitutions and 0 to 6% indels with flanks of 0 to 2 kb (so alignments end inside
or at either end of either sequence), the same from tandem repeats and low-complexity sequence, a
sequence against itself with copies apart or in tandem (FastGA's borders on either side of the
main diagonal), unrelated pairs, sequences of 1 to 60 bases, tubes up to 9,000 diagonals wide,
and long alignments. The test also counts how often the port takes each of its rare branches
(an end of A or B reached, the borders, the band emptied, the short-side reruns, trace points at
either end) and fails if the fixture stops reaching one. Five are left out: FG-22's and FG-23's
paths, which have tests of their own on `fastga_wave_fg.fa`, and three that the fuzzing below
never reached.

```sh
cd /lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench/s3/wave
cp /software/team301/mmat/$(cd /software/team301/mmat && cargo test --release --lib --no-run 2>&1 | grep -o 'target/release/build/mmat/[^)]*') mmat-wave-test
mkdir -p snap/bench && cp /software/team301/mmat/bench/fastga_wave.{sh,py,c} snap/bench/
bq -a 1-32 -m 1G -t 3h -J wave_fuzz -- bash -c 'export TMPDIR=/tmp; bash $PWD/snap/bench/fastga_wave.sh \
   FASTGA_SRC fuzz $((1000 + LSB_JOBINDEX)) 10000 1 $PWD/run1 $PWD/mmat-wave-test'
```

In `fuzz` mode each job makes N cases from its seed, runs them through the driver built with
FastGA's flags and again built with AddressSanitizer (FastGA's sequences sit in buffers of
exactly their length plus the two 4s around them, so a read beyond those shows), then through the
frozen test binary. Where FastGA reads outside its buffers (the sanitizer names the cases), its
answer is not defined, so those cases are set apart and counted; so are cases it never finishes
(a minute on one case; the driver is stopped and started again after it) or crashes on, and those
where a wave loses every diagonal and align.c would go on (FG-23, counted by the port). The two
builds must agree on the rest, and the port must match on every other case. Each job appends a
line to `OUT/summary.tsv` (seed, cases, cases outside the buffers, cases hung or crashed, whether
the builds agree, the port's result, and its report with the branch counts) and keeps the port's
output as `OUT/test.SEED.out`; failing cases go to `OUT/fail.SEED`, cases set apart to
`OUT/undefined.SEED.fa.gz`. `KINDS=long` with a larger scale makes Mb-long alignments. The port
runs the waves as mmat does, eight diagonals at a time where the CPU has AVX2; `MMAT_SCALAR=1` in
the job's environment fuzzes the one-at-a-time loop instead. `repro`
mode runs the four cases of `tests/data/align/fastga_wave_fg.fa` (FG-22, and FG-23 three ways:
reading before A, an endless loop, a crash) with A's buffer exact, then with a base and with a 4
after it, and prints the answers and the sanitizer's reports; `speed SEED N SCALE TESTBIN
[ROUNDS]` times the aligner alone, FastGA's C against the port, on the same cases in turn.

## fastga_calls.sh: FastGA's search along each hit and its removal of duplicates, call by call

`fastga_calls.patch` instruments FastGA v1.5.2 (`bash bench/fastga_calls.sh build FASTGA_SRC DIR`):
with `FASTGA_CALLS=FILE` it writes a line per hit (`H`: A contig, B contig, strand, band, whether
the band above is in its pair, the tube's diagonals and anti-diagonals in alignment coordinates,
and the blocking point) and per local alignment (`C`: the diagonals, anti-diagonal and borders it
is called with, or `S` for a step FastGA skips on the main diagonal of a contig with itself (FG-07),
then the end points, differences, trace length and FNV-1a hash, whether the alignment is kept, and
flags for FG-22 (1), FG-23 (2) and a reverse-wave read before A (4)). After each contig pair and
strand's removal of duplicates it writes a line per alignment left (`L`: end points, differences,
trace length and hash of the trace's bytes) and one of counts (`D`: before, after, dropped for the
same start or end, of those with different differences (FG-09), fused, boxed in, FG-10); where it
fused alignments or FG-10 happened (or always, with `FASTGA_PRE` set), also the list before removal
with whole traces (`P`), which `src/align/dedup.rs`'s test runs through mmat's removal.
`MMAT_CALLS=FILE mmat align --fastga 1.5.2 --counts` writes the same lines without the flags and `P`
(the `run` mode passes `MMARGS`, by default `--fastga 1.5.2`), and `compare_calls.py FASTGA MMAT` compares them by (A contig, B contig,
strand), in order, which threads do not change. `fixtures DIR WORK` writes `tests/data/align/fastga_calls.txt.gz`, the logs
at one thread on the test genomes and on `fg08.fa.gz` (which it writes: a contig with a copy of
part of itself, where FastGA's straddle takes the path the pair before left, FG-08), which
`tests/align.rs` compares with; FastGA's `-P` must be
under 75 characters (FG-21), so WORK must be short. On whole genomes, from the Lustre bench
directory with a frozen binary and a copy of the scripts:

```sh
bq -a 1-4 -n 8 -m 24G -t 3h -J calls -- bash -c 'c=(napi pieris napiself bats); bash \
   $PWD/snap/bench/fastga_calls.sh run DIR $PWD/mmat-calls $PWD/genomes ${c[$((LSB_JOBINDEX-1))]}'
```

Each job runs DIR's FastGA `-v` and mmat on one node and writes `CASE.cmp`, `CASE.counts` (the `-v`
counts side by side) and a line in `summary.txt`; the call logs are kept, gzipped, only if they
differ, and FastGA's `P`, `L` and `D` lines of the pairs with `P` lines always (`CASE.dedup.gz`).
`dedup_fixture.py OUT FIXTURE [MAX] CASE...` writes `tests/data/align/fastga_dedup.txt.gz` from them:
each case's shortest lists up to 2,000 alignments (job 166256: 257 lists, 254 fusions, 39 FG-10).
`dedup_fg10.py CASE.dedup.gz...` runs the lists through a Python port of the removal, as FastGA
does it and with FG-10 fixed, to count what FG-10 costs (job 169041: 14 alignments in all).

## fastga_paf.sh: mmat's PAF lines against ALNtoPAF's, on FastGA's own alignments

FastGA 1.5.2 (`FG`) keeps its `.1aln` (`-1:`); ONEview prints its records and ALNtoPAF
their PAF lines, in the same order, and each record (A and B contig, strand, contig coordinates,
differences) is paired with its line. `fixtures [WORK]` writes `tests/data/align/fastga_paf.txt.gz`
(six cases of the test genomes at one thread), which `src/align/paf.rs`'s test reads, and `cigars
[WORK]` `fastga_cigar.txt.gz`, with each record's trace and its `-pafx`, `-pafm` and PSL lines, which
`src/align/realign.rs`'s and `tests/align.rs`'s tests read; WORK must
be short, as for `fastga_calls.sh`. On whole genomes, with a frozen copy of the lib's release test
binary (`cargo test --release --lib --no-run` prints its path):

```sh
bq -a 1-4 -n 8 -m 16G -t 2h -J paf -- bash -c 'c=(napi pieris napiself bats); bash \
   $PWD/snap/bench/fastga_paf.sh run $PWD/mmat-paf-test $PWD/genomes ${c[$((LSB_JOBINDEX-1))]}'
```

Each job runs FastGA and ALNtoPAF at its thread count in node-local temp space, then the ignored
test `lines_are_alntopafs_on_genomes` on every line, and writes `CASE.log` and a line in
`summary.txt`.

## speed_ab.sh: one build's speed against another's

`ab OUT BASE NEW CASE...` times two builds of mmat on the same node, on copies of the genomes in
node-local temp space: FastGA once (with `FG`, a FastGA 1.5.2 build), then BASE, NEW, BASE, NEW at 8 threads
with `MMAT_TIMES=1`, so each run's log has its phases. It writes each run's wall, user and system
seconds, peak memory and minor faults to `OUT/CASE.times`, and whether NEW's sorted PAF is BASE's.
`counters OUT FASTA BIN...` runs each build on FASTA against itself at one thread under `perf stat`
(cycles, instructions, branches, branch misses, L1 data misses); PLAN.md's step 9 uses chromosome 1
of ilPieNapi1.2 (`mmft extract GCA_905475465.2.fa.gz FR997694.1`). Agentic1 has no hardware
counters, the EPYC nodes do. Cycles vary with the node and with what shares it (by up to 25% within
one job), and the same build took 240 s on bats on one node and 378 s on another; instructions and
branch misses do not vary. So compare builds only within a job, in turn. The farm's Intel nodes
(64 CPUs) gave wall times 40% apart for the same build in one job, so ask for an EPYC node, and for
16 slots for the 8 threads; the temp files' cost also depends on the node, so read the user and
system seconds that `MMAT_TIMES` gives for each phase as well as the wall times:

```sh
bq -n 16 -m 16G -t 4h -J ab -B '-R select[model==EPYC7713]' -- \
   bash $PWD/snap/speed_ab.sh ab $PWD/ab_x $PWD/mmat-base $PWD/mmat-new napi pieris napiself bats
bq -m 3G -t 1h -J counters -- bash $PWD/snap/speed_ab.sh counters $PWD/counters_x.txt chr1.fa mmat-a mmat-b mmat-a mmat-b
```

## chain_profile.sh: where the chain phase's time goes

`chain_profile.sh BIN OUT CASE...` runs each case (napi, napiself, bats) once at 8 threads under
`perf record` with `MMAT_TIMES=1`, and reports the top functions of the whole run and of the chain
phase alone, whose window it takes from the phases' laps in the log. Ask for 16 slots: with 8, other
processes on the node share the job's CPUs, and the chains took 98.5 s on the bats against 63.8 s
on 16 slots for the same CPU time (PLAN.md stage 3, step 15).

## masks_real.sh: masks and -S, -l, -i on real genome pairs

`fastga OUT MMAT CASE PART` compares `mmat --fastga 1.5.2` with FastGA 1.5.2 (`FG`) on the
butterflies or the bats, sorted lines and seed totals. FastGA takes masks only through prebuilt
indexes (`FAtoGDB`, `BEDtoANO`, `GIXmake -T1 '#MASK'`, `FastGA -M a.gix b.gix`). The parts are
`M` (lower case), `bed` (mmft dust and windows on A), `union` (both, with `-M`) and `opts` (`-S`,
`-l`, `-i`). The BED windows avoid N
runs, and `union` needs a FastGA with its `heapify` fixed: `fastga15_paf.sh` lists the FastGA bugs
behind both. `ab OUT BASE NEW CASE` runs two mmat builds on the same masks (and on BED windows that
do cross N runs) and says whether NEW's output is BASE's byte for byte, then times both with
`MMAT_TIMES=1`:

```sh
bq -n 8 -m 8G -t 6h -J mfg -- bash -c 'FG=$PWD/FASTGA bash $PWD/snap/bench/masks_real.sh fastga $PWD/mfg $PWD/mmat-new bats M'
bq -n 8 -m 8G -t 3h -J mab -- bash $PWD/snap/bench/masks_real.sh ab $PWD/mab $PWD/mmat-base $PWD/mmat-new bats
```

## saved_index.sh: `--index-dir` on real genome pairs

`OUT MMAT CASE` times one build without saved indexes, saving them, and reading them (twice each,
and with `-M`), with the index folder on Lustre, and gives each PAF's md5, which must not change
within a case. On the bats, reading both indexes saved 15 to 17% of a run; on the butterflies the
difference was within the runs' noise. Reading costs more 40-mer time than the scan's order does
(the positions come in 40-mer order, all over the genome), which takes back part of what skipping
the scan and the sort saves:

```sh
bq -n 8 -m 8G -t 3h -J six -- bash $PWD/snap/bench/saved_index.sh $PWD/six $PWD/mmat-new bats
```

## fastga_bugs_real.sh: FastGA 1.5.2's bugs on whole genomes

The whole-genome examples of `notes/fastga_review.md`; the small ones come from
`notes/fastga_bugs.sh FASTGA WORKDIR` (two minutes, no job needed). `dedup FASTGA MMAT OUT [PAIR...]`
runs FastGA 1.5.2, `mmat align --fastga 1.5.2` (which must give the same lines: it did, 301,629 on
rapae against napi and 1,188,088 on the bats) and mmat with only FG-09, FG-10 or FG-11 fixed, and
writes each fix's lines (`-` FastGA's only, `+` the fix's only) to `OUT/PAIR.NN.diff`. `giant FASTGA
MMAT OUT` makes two random contigs of `LEN` bases sharing 20 kb at `P1` and `P2` and runs FastGA,
optionally a sanitizer build of it (`FASTGA_SAN`), and mmat (FG-16: FastGA 1.5.2 dies once an
anti-diagonal passes 2^31):

```sh
bq -q yesterday -n 4 -m 16G -t 6h -J bugs -- bash $PWD/snap/bench/fastga_bugs_real.sh dedup $PWD/FASTGA $PWD/mmat-new $PWD/bugs
bq -q yesterday -n 2 -m 32G -t 12h -J fg16 -- bash $PWD/snap/bench/fastga_bugs_real.sh giant $PWD/FASTGA $PWD/mmat-new $PWD/bugs
```

## net_birch.sh, net_compare.py: `mmat net` on the birch haplotypes

`align OUT MMAT` aligns dhBetPend1 hap2 with hap1 twice: minimap2 2.28 `-cx asm5 --cs` (605 s,
15.8 GB, 28,961 records), then paftools.js call on it, sorted as its usage says (1,429 R lines,
127,481,367 bases), and `MMAT align -F pafx` (67 s, 1.1 GB, 940,297 records). `net OUT MMAT` runs
`MMAT net --paftools` (its R lines must equal paftools.js call's) and `MMAT net` on both PAFs, then
`net_compare.py`, which checks that no base of either genome is in two kept records, gives the
share of each hap1 chromosome's kept bases from its main hap2 partner and the R bases kept (all of
them, and those minimap2 aligns, since paftools counts the bases in its deletions), and samples
200,000 hap1 bases to see whether the two nets pair them with the same hap2 base, through each
record's path. Results are in `docs/details.md` and PLAN.md's stage 6:

```sh
bq -m 24G -n 8 -t 4h -J birch_aln -l minimap2/2.28--he4a0461_1 -- bash $PWD/snap/bench/net_birch.sh align $PWD/net $PWD/bin/mmat-new
bq -m 8G -n 2 -t 1h -J birch_net -- bash $PWD/snap/bench/net_birch.sh net $PWD/net $PWD/bin/mmat-new
```

## The baselines

`bench.sh CASE` (in the Lustre directory) made the scoping numbers in `docs/scope.pdf`: FastGA and
minimap2 on genome pairs, and the search tools on the 2,000 pieces; `docs/make_tables.py` turns its
outputs into the report's tables.
