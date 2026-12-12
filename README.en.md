# mmat Change Summary: FastGA 1.5.1 Compatibility and Parallel Optimization

This document summarizes all changes in the current working tree relative to upstream `ARU-life-sciences/mmat` `v0.2.1` (commit `9be7eee`), for code review and a future Pull Request.

## AI assistance disclosure

This change set was developed with AI assistance using the following tools and models:

- **Gemini 4 Carbon, highest thinking level**.
- **Kimi K3.1 Pro, max thinking level**.

## 1. Overview

The changes cover four main areas:

1. Upgrade the default alignment target of `mmat align` from FastGA 1.2 to FastGA 1.5.1 while retaining a `--fastga 1.2` compatibility mode.
2. Add FastGA 1.5 soft masking, PAF `cs:Z:` tags, and related CLI/library functionality.
3. Rework and extend multithreading across indexing, seed merging, chaining, local alignment, result replay, and output generation.
4. Add version regressions, output hashes, parallel-sort tests, soft-mask tests, and stress validation to preserve deterministic output across thread counts.

The default is `FastgaVersion::V1_5`. Use `mmat align --fastga 1.2` or `mmat compat FastGA --fastga=1.2` to reproduce legacy behavior.

## 2. FastGA 1.5.1 algorithm and count compatibility

### Indexing and syncmers

- Add FastGA 1.5.1's `TMap` 4-mer permutation and corresponding `(12,8)` closed-syncmer selection.
- Keep every sampled 40-mer in FastGA 1.5 mode and defer frequency filtering to adaptive seed merging. FastGA 1.2 mode still filters frequent 40-mers during index construction.
- Rework index entries to hold 40-mer suffixes, packed positions, and soft-mask prefix lengths (`pbg`), while retaining partitioned sorting and disk spilling.
- Add FastGA 1.5 `Sampled:` counts and `ktot` calculation, and retain the 1.2 `Kept` / `Dropped` report.

### Adaptive seed merging

- Implement FastGA 1.5.1's `new_merge_thread` / `new_self_merge_thread` behavior alongside the legacy 1.2 paths.
- Support deferred frequency filtering, bidirectional index lookup, longest-common-prefix calculation, and soft-mask filtering.
- Use the 1.5 self-comparison rules instead of the 1.2 ring-buffer self-pairing behavior; the 4,096-entry ring behavior remains available in 1.2 mode.
- Preserve FastGA's thread-dependent self seed counts caused by per-thread prefix partitioning and integer truncation.
- Use total contig bases of the first genome as the denominator for 1.5 `seeds per genome position`; retain the legacy 1.2 denominator.
- Accept `-f` values greater than 255 in FastGA 1.5 mode, while retaining the 1–255 limit in 1.2 mode.

### PAF, PSL, and count output

- Use integer-truncated four-digit `dv:f:` formatting in FastGA 1.5 mode and rounded formatting in 1.2 mode.
- Match PAF columns 10 and 11, `df:i:`, reverse-strand coordinates, PSL blocks, and `-v` summary counts.
- Retain FastGA's one-thread order as mmat's deterministic order; parallel output matches it after sorting.

## 3. Soft masking and BED support

Add `src/align/mask.rs` with the following functionality:

- Treat lower-case FASTA intervals as implicit soft masks, corresponding to FastGA's `-M`.
- Accept one or more `.bed`, `.bed.gz`, or `.bed.bgz` files through `--mask-query` and `--mask-target`.
- Merge overlapping or adjacent intervals per sequence and clip sequence-level intervals onto individual contigs.
- Compute `pbg` for index entries and filter only seeds completely covered by a mask; frequency counting occurs before mask filtering.
- Support `#`, `#mask.bed`, `-M`, and `-L:<log>` in `mmat compat FastGA`, with an explicit error for unsupported `.1ano` files.

Soft masking was checked against official FastGA using a **prebuilt masked GIX**: both implicit FASTA masks and implicit-plus-BED unions match FastGA's PAF and counts.

## 4. CIGAR and `cs:Z:` output

- Add `CsTag::{None, Short, Long}` and `Alignment::cs_long`.
- Support FastGA's `-paf[mxsS]*` combinations, including `pafx`, `pafm`, `pafs`, `pafS`, `pafxs`, and `pafmS`.
- Use `:N` for matches in short `cs` and `=ACGT...` in long `cs`; substitutions, insertions, and deletions follow FastGA's orientation and base order.
- Handle reverse-complemented sequences and PAF/PSL coordinate conversion on the reverse strand.
- Add `paf::Writer::cs_tag` while preserving the existing short-form `cs(bool)` interface.
- Reuse query and target sequence buffers during path reconstruction and `cs` formatting.

## 5. Multithreading and memory-management changes

### General-purpose parallel sorting

Add to `src/par.rs`:

- A parallel unstable sort using three-way partitioning for duplicate-heavy inputs and a bounded recursion depth.
- A parallel stable sort based on `(key, original_index)`, preserving the original order of equal keys.
- Tests comparing parallel `sort_unstable` and `sort_by_key` against the standard library.

### Index scanning and seed merging

- Use dynamically assigned index-scan tasks while preserving syncmer semantics across contig boundaries.
- Decode index entries and reconstruct 40-mers in parallel for large partitions.
- Split large partitions along 12-mer prefix panels so multiple threads can cooperate on adaptive merging; continue scheduling small partitions within the memory limit.
- Preserve disk spilling, result counts, and thread-specific counting rules under memory pressure.

### Chaining and large contig-pair splitting

- Read, sort, and organize buckets in parallel, assigning sorting threads according to bucket sizes.
- Add `SplitPair` for very large contig pairs, splitting wave work along independent triple boundaries while sharing immutable unpacked sequences.
- Make `CALL_PAST` thread-local so workers sharing a `Seq` do not affect each other's speculative checks.
- Stop work that depends on prior state, such as self-alignment diagonal crossings or unknown buffer tails, and replay it in FastGA's original order.
- Preserve FG-07/FG-08 behavior, buffer history, duplicate removal, alignment counts, and final ordering.
- Recycle seed vectors and work buffers, and increase temporary-file parallelism to reduce allocation and I/O contention.

### Path reconstruction and output

- Replace the global A-contig cache lock with per-contig `Mutex<Weak<Vec<u8>>>` slots so unrelated contigs do not block each other.
- Generate ordinary PAF chunks in parallel and write them in their original order on the calling thread.
- Keep ordered parallel path reconstruction for CIGAR, PSL, and `cs` output.
- Increase temporary store files from 16 to 64 and raise the block-size cap to reduce I/O contention at higher thread counts.

## 6. CLI and library API

Main additions and changes:

- `mmat align --fastga 1.5|1.2`
- `mmat align -M` / `--soft-mask`
- `mmat align --mask-query FILE` / `--mask-target FILE`
- `mmat align -F paf[mxsS]*`
- `AlignOptions::{fastga, cs, soft_mask, mask_a, mask_b, implicit_mask}`
- `FastgaVersion`, `CsTag`, `Alignment::cs_long`, and `paf::Writer::cs_tag`
- `-M`, `#`, `#mask.bed`, `-L:<log>`, and combined PAF options in `mmat compat FastGA`

The following remain explicitly unsupported and produce clear errors: symmetric seeds `-S`, `.1aln`, `.1gdb`, `.gix`, `.1ano`, and non-default `-l` / `-i`. `flate2` is now a runtime dependency for gzip/BGZF BED files and test data.

## 7. Main changed files

| File | Purpose |
|---|---|
| `src/par.rs` | Parallel sorting, stable ordering, and generic scheduling |
| `src/align/index.rs` | TMap, index layout, parallel scanning, and entry construction |
| `src/align/seeds.rs` | 1.5/1.2 adaptive merging, panel splitting, and counts |
| `src/align/mask.rs` | Implicit/BED masks, interval unions, and `pbg` |
| `src/align/mod.rs` | End-to-end scheduling, memory budgets, and result replay |
| `src/align/hits.rs` | Large-pair splitting, wave tasks, and ordered finalization |
| `src/align/wave.rs` | Thread-local out-of-bounds state and atomic shared flags |
| `src/align/realign.rs` | Per-contig caches and path-workspace reuse |
| `src/align/store.rs` | Reusable reads, more temporary files, and larger blocks |
| `src/align/paf.rs` | FastGA 1.5 `dv`, CIGAR, CS, and PSL output |
| `src/alignment.rs`, `src/paf.rs` | Short/long CS APIs and writer support |
| `src/bin/mmat/*.rs` | New CLI options, compatibility arguments, and help text |
| `tests/align.rs` and internal test modules | Version regressions, hashes, masks, and parallel tests |
| `fastga-1.5.1.patch` | Complete patch for the current change set |

## 8. Verification performed

Verified under WSL Linux with Rust 1.91:

- `cargo test --all-features --locked`: **142 passed, 4 ignored**.
- Release build and targeted FastGA and parallel-sort tests passed.
- Independent comparison with official FastGA 1.5.1: eight pairwise output forms with 97 records each and five self-comparison forms with 501 records each, byte-identical after sorting.
- Official FastGA with a prebuilt masked GIX matched all 71 masked records; implicit-plus-BED masking matched all 51 records and their counts.
- PAF, PAFX+CS, and PSL outputs matched at 1, 2, 4, 8, 16, 32, 64, and 128 threads.
- A constructed large pair with 428,976 seeds and 25 hits produced one identical result across 20 repeated runs at both 16 and 32 threads.
- `--memory 1M` spilling, default LSF thread selection, and invalid temporary-directory handling passed.
- `git diff --check` passed.

## 9. Compatibility boundaries and follow-up

- FastGA's fresh-FASTA masking behavior differs from the intended masked-index path: its command construction may fail to apply `#` masks while building a new index, whereas this implementation applies them directly. Exact bug-for-bug emulation would require an explicit `compat` policy. Results match official FastGA when it uses a prebuilt masked GIX.
- Self-comparison seed counts may vary by thread count according to FastGA's rules; PAF/PSL content remains deterministic.
- Validation used the project's small fixtures, independent reference runs, and constructed stress inputs. Before release, run the original large-genome suites and measure stage timings, peak memory, and parallel speedup.
- Historical performance figures in the original README should not be treated as new FastGA 1.5.1 benchmarks for this change set.
