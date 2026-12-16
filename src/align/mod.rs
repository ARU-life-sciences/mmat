//! Genome alignment as [FastGA](https://github.com/thegenemyers/FASTGA)
//! 1.5.2 makes it, with the FastGA bugs mmat knows of fixed (`fixes`,
//! `notes/fastga_fixes.md`), or exactly as FastGA 1.5.2, 1.5.1 or 1.2 makes
//! it, bugs and all, with [`AlignOptions::fastga`]. Below, "fixed" is the
//! default's way where it differs, with the finding's number.
//!
//! [`align`] writes FastGA's PAF, with or without CIGARs (`-pafx`, `-pafm`,
//! `-paf`), and [`align_psl`] its PSL (`-psl`): the same lines once sorted
//! (FastGA's order depends on its threads, FG-12; mmat's is FastGA's at one
//! thread). [`align_each`] hands over the same alignments, in the same
//! order, as [`GenomeAlignment`]s; [`align_sam`] (and `align_cram`) writes
//! them as SAM (or CRAM) records; [`counts`] gives the numbers FastGA's
//! `-v` prints. FastGA builds
//! an index of each genome on disk (GIXmake); mmat builds the same index in
//! 4,096 parts by first 6 bases, kept in memory up to a limit (`--memory`) and
//! beyond it in temp files, and sorts and merges a part at a time:
//!
//! 1. **Contigs.** Each sequence is split at every N; other letters that
//!    are not a, c, g or t count as a (fixed: split there too, FG-04).
//! 2. **Index.** The 40-mers that start or end at a (12,8) closed syncmer
//!    (ordered by GIXmake 1.5's `TMap` table, or 1.2's hash), on each
//!    strand, sorted. FastGA 1.5 keeps every sampled 40-mer in the index;
//!    FastGA 1.2 drops 40-mers seen `freq` (`-f`, 10) or more times here.
//!    With soft-masking (`-M` and/or BED interval masks), each sampled
//!    position also records how many bases from its syncmer start lie inside
//!    a mask interval (`pbg`, up to 40).
//! 3. **Adaptive seeds.** Each forward 40-mer of the first genome takes the
//!    longest prefix it shares with the second genome's 40-mers (at least
//!    12 bases); if that prefix is seen fewer than `freq` times, every pair
//!    of positions is a seed (or, when soft-masking is on, every pair where
//!    neither position's `pbg` covers the seed's length). With `-S`
//!    (`symmetric`), the second genome's 40-mers are also matched back to
//!    the first genome's forward 40-mers in the same way. A genome against
//!    itself is seeded for both orders of each pair of positions (fixed:
//!    once, the lower position as the first genome's, FG-07, FG-08, FG-14).
//! 4. **Chains.** Seeds are put in bands of 64 diagonals (counted from
//!    offsets set by each genome's longest contig; fixed: rounded up to a
//!    multiple of 64, so the bands do not move with it, FG-06) and chained along
//!    each pair of neighbouring bands, a chain ending where the next seed
//!    starts 1,000 bases (`-s`) past it; a chain covering 85 bases (`-c`)
//!    is a hit, where FastGA then looks for an alignment.
//! 5. **Alignments.** Along each hit, a local alignment from every 128
//!    anti-diagonals not yet passed (FastGA's waves, with its scoring for
//!    the first genome's base composition (fixed: both genomes', FG-19) and
//!    `-i`; fixed: each tube clipped to both contigs, and nothing read past
//!    a contig's end, FG-22, FG-24; in 64 bits for contigs too long for 32,
//!    FG-16, in every mode); those of `align_min - 50`
//!    bases or more (50 by default for `-l 100`) with at most `(1 - i) + 0.05`
//!    differences per base (0.35 by default) are kept (FastGA's real
//!    cut-offs, FG-05).
//! 6. **Duplicates.** Of the alignments of a contig pair and strand, those
//!    with the same start or end as another, fused with another where both
//!    pass the same point on a multiple of 100 bases of A, or boxed in by
//!    another, are dropped (fixed: of two with the same ends, the one with
//!    fewer differences is kept, a boxed-in one goes no further, and fusion
//!    interpolates by the true interval, FG-09, FG-10, FG-11). Then, unless
//!    [`AlignOptions::fastga`] names a
//!    release to copy, those under `align_min` bases or with more than
//!    `1 - i` differences per base go too (the documented cut-offs, on the
//!    mean of the two spans, FG-05).
//!    A genome against itself (fixed) has each alignment written with its
//!    mirror image, the two intervals swapped (FG-14).
//! 7. **Paths**, for CIGARs, `cs:Z:` tags and PSL. Each alignment keeps its
//!    trace (the differences and B's bases in each 100 bases of A, a byte
//!    each as FastGA keeps them; fixed: 16 bits, FG-15), from which its path through the bases is found again between the
//!    trace points and improved where gaps can move, as FastGA's ALNtoPAF
//!    and ALNtoPSL find it.

mod chain;
mod contig;
mod dedup;
mod fixes;
mod hits;
mod index;
mod mask;
mod paf;
mod realign;
mod saved;
mod seeds;
mod spec;
mod store;
mod to_sam;
#[cfg(test)]
mod tests_fastga;
mod wave;

use std::io::Write;
use std::ops::Range;
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::{Duration, Instant};

pub use index::IndexCounts;
pub use saved::IndexFile;
pub use seeds::SeedCounts;
#[cfg(feature = "cram")]
pub use to_sam::align_cram;
pub use to_sam::align_sam;

use crate::paf::{CigarTag, CsTag};
use crate::{Cigar, Error, Genome, Result, Span, par};
use chain::{ChainParams, Frame, Placed};
use contig::Contig;
use index::{Packing, PartPositions, gixmake_ktot, scan_index, table};
use fixes::Fixes;
use mask::ContigMasks;
use seeds::SelfRaw;
use spec::Spec;
use store::{Block, Store};

/// Which FastGA release [`align`] copies exactly
/// ([`AlignOptions::fastga`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum FastgaVersion {
    /// FastGA 1.2: `(12,8)` syncmers under GIXmake 1.2's hash, 40-mers seen
    /// `freq` or more times dropped from each genome's index before merging,
    /// and rounded `dv:f:` values.
    V1_2,
    /// FastGA 1.5.1: GIXmake 1.5's `TMap` syncmers, all syncmer 40-mers kept
    /// in the index and filtered by `freq` during the adaptive seed merge,
    /// optional soft-masking (`-M` and/or BED interval masks), and ALNtoPAF
    /// 1.5's truncated `dv:f:` and `cs:Z:` tags (`-pafs` / `-pafS`).
    V1_5_1,
    /// FastGA 1.5.2 (what mmat follows): 1.5.1's seeds and alignments, with the
    /// paths of `-pafx`, `-pafm`, `-pafs`, `-pafS` and `-psl` found as its
    /// `Gap_Improver` finds them (FG-25 and FG-26 fixed), so their `df:i:`
    /// equals the CIGAR's differences.
    #[default]
    V1_5_2,
}

impl FastgaVersion {
    /// GIXmake and FastGA 1.5's index and seeds (1.5.1 and 1.5.2).
    pub(crate) fn is_v15(self) -> bool {
        self != FastgaVersion::V1_2
    }
}

/// Settings for aligning two genomes. Each is the FastGA option named.
/// Start from the defaults, FastGA's, and set what differs (more settings
/// may come, so the struct cannot be written out in full):
///
/// ```
/// let mut opts = mmat::align::AlignOptions::default();
/// opts.threads = 8;
/// opts.chain_min = 100;
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct AlignOptions {
    /// Drop seeds whose match is seen this many times or more (`-f`; 1 or
    /// more in FastGA 1.5, 1 to 255 in FastGA 1.2, where 40-mers seen this
    /// many times or more in one genome are also dropped from its index).
    pub freq: u32,
    /// A chain of seeds must cover this many bases of both genomes (`-c`).
    pub chain_min: u32,
    /// A seed this many bases past a chain starts a new chain (`-s`).
    pub chain_break: u32,
    /// Minimum alignment length (`-l`, at least 51; 100 by default): local
    /// alignments of at least this many bases are kept, on the mean of the
    /// two genomes' spans (so that A x B keeps what B x A does).
    /// FastGA itself keeps them from `align_min - 50` (FG-05), as
    /// [`fastga`](Self::fastga) set does (`align_min <= 50` is refused, as
    /// `align_min - 50 <= 0` accepts empty alignments and crashes FastGA).
    pub align_min: u32,
    /// Minimum alignment similarity (`-i`, in `0.55..1.0`; `None` for
    /// FastGA's default without `-i`, where `ALIGN_RATE = 0.3`). Sets
    /// FastGA's wave scoring for `1 - (1 - i)` and keeps local alignments
    /// with up to `1 - i` differences per base of the mean span (FastGA
    /// itself, and [`fastga`](Self::fastga) set, keep up to `(1 - i) + 0.05`
    /// per base of the first genome's, from `align_min - 50` bases of it:
    /// FG-05). Even
    /// `Some(0.7)` differs by 1 ULP from `None`, matching C FastGA's
    /// `1.0 - 0.7` vs `0.3`.
    pub identity: Option<f64>,
    /// Seed adaptamers in both directions between two genomes (`-S`): after
    /// matching the first genome's 40-mers to the second's, match the
    /// second's back to the first's forward 40-mers as well (no effect when
    /// aligning a genome with itself).
    pub symmetric: bool,
    /// Threads; 0 for [`default_threads`](crate::default_threads) (`-T`).
    pub threads: usize,
    /// Bytes of the index and seeds to hold in memory before the rest go
    /// to temp files; 0 for a quarter of a byte per base of the two
    /// genomes, at least 256 MB. Peak memory is about the genomes (a
    /// quarter of a byte per base), one and a half times this, and some
    /// 64 MB per thread.
    pub memory: u64,
    /// Where the temp files go; `None` for `$TMPDIR` (`-P`).
    pub temp_dir: Option<PathBuf>,
    /// Each alignment's path through the bases, found again from its trace
    /// points as FastGA's `-pafx` and `-pafm` find it: [`align`] writes it
    /// as the PAF's `cg:Z:` tag, with `=` and `X` ([`CigarTag::Eqx`], FastGA's
    /// `-pafx`) or `M` ([`CigarTag::M`], `-pafm`), and [`align_each`] gives
    /// it as [`GenomeAlignment::cigar`]. [`CigarTag::None`], the default,
    /// leaves it out (`-paf`). [`align_psl`] finds it whatever this says.
    pub cigar: CigarTag,
    /// Whether [`align`] writes a `cs:Z:` base-difference tag on each PAF
    /// line ([`CsTag::Short`] for FastGA 1.5's `-pafs`, [`CsTag::Long`] for
    /// `-pafS`).
    pub cs: CsTag,
    /// Soft-mask adaptive seeds using lower-case stretches in the input
    /// sequences (FastGA 1.5's `-M` with implicit FASTA masks). When combined
    /// with [`mask_a`](Self::mask_a) or [`mask_b`](Self::mask_b), the union
    /// of lower-case stretches and BED intervals is masked.
    pub soft_mask: bool,
    /// External `.bed` (or `.bed.gz`) mask files for the first (query)
    /// genome; intervals across multiple files (and lower-case stretches when
    /// [`soft_mask`](Self::soft_mask) is set) are unioned.
    pub mask_a: Vec<PathBuf>,
    /// External `.bed` (or `.bed.gz`) mask files for the second (target)
    /// genome.
    pub mask_b: Vec<PathBuf>,
    /// A FastGA release to copy exactly, bugs and all (`--fastga`); `None`,
    /// the default, for FastGA 1.5.2 with the bugs mmat knows of fixed
    /// (`notes/fastga_fixes.md`).
    pub fastga: Option<FastgaVersion>,
    /// A folder to keep each genome's index in, and to find it in later
    /// runs (`--index-dir`; `None`, the default, for none). A genome's index
    /// found there is read rather than made again, which saves its scan and
    /// sort; one not found is made and saved there. A file is named after a hash of the genome's bases and
    /// contigs, and of the FastGA release, and serves any masks and `-f`. It
    /// takes about 5 bytes a position: some 7 GB for a 2 Gb mammal.
    /// [`Counts::index_files`] says which were read and which written.
    pub index_dir: Option<PathBuf>,
    /// Per-genome implicit FASTA lower-case mask flags used by `mmat compat
    /// FastGA` when `#` is given for only one genome.
    #[doc(hidden)]
    pub implicit_mask: [bool; 2],
    /// For testing: a file for a line per hit and per local alignment, as
    /// the instrumented FastGA of `bench/fastga_calls.sh` writes them
    /// (`MMAT_CALLS` in the environment names one for the command).
    pub(crate) calls: Option<PathBuf>,
}

impl AlignOptions {
    /// The FastGA release whose index, seeds and output formats a run
    /// follows: the one copied, or 1.5.2.
    pub(crate) fn base(&self) -> FastgaVersion {
        self.fastga.unwrap_or(FastgaVersion::V1_5_2)
    }
}

impl Default for AlignOptions {
    fn default() -> AlignOptions {
        AlignOptions {
            freq: 10,
            chain_min: 85,
            chain_break: 1000,
            align_min: 100,
            identity: None,
            symmetric: false,
            threads: 0,
            memory: 0,
            temp_dir: None,
            cigar: CigarTag::None,
            cs: CsTag::None,
            soft_mask: false,
            mask_a: Vec::new(),
            mask_b: Vec::new(),
            fastga: None,
            index_dir: None,
            implicit_mask: [false; 2],
            calls: None,
        }
    }
}

/// FastGA's `-v` counts for a pair of genomes, or a genome with itself.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Counts {
    /// The first genome's index.
    pub index_a: IndexCounts,
    /// The second genome's index (none for a genome with itself).
    pub index_b: Option<IndexCounts>,
    /// The seeds.
    pub seeds: SeedCounts,
    /// Chains covering `chain_min` bases ("Total hits over 85bp").
    pub hits: u64,
    /// Alignments found along them, before duplicates are removed
    /// ("aln's").
    pub alignments: u64,
    /// Alignments left once duplicates are removed ("non-redundant aln's"):
    /// the PAF's lines.
    pub non_redundant: u64,
    /// The sum of their lengths on the first genome ("ave len" is this over
    /// `non_redundant`).
    pub non_redundant_bases: u64,
    /// The saved indexes the run read or wrote ([`AlignOptions::index_dir`]),
    /// not one of FastGA's counts.
    pub index_files: Vec<IndexFile>,
}

/// What a run did that is not FastGA's to count: for `MMAT_TIMES` and the
/// tests.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Diag {
    /// seeds that went to the temp files
    pub seeds_spilled: u64,
    /// index entries that went to the temp files
    pub entries_spilled: u64,
    /// pairs of a genome with itself searched again, in FastGA's order,
    /// because their answers depended on the pairs before them
    pub searched_again: u64,
    /// alignments whose path read bases where mmat does not know what
    /// FastGA's buffers hold
    pub path_misses: u64,
}

/// One alignment of two genomes, as [`align_each`] gives it: what FastGA's
/// PAF line says, and with [`AlignOptions::cigar`] set, its path through
/// the bases (FastGA's `-pafx`).
///
/// Both spans are on the forward strand, `query` in the first genome and
/// `target` in the second (or the first again, aligned with itself), with
/// `reverse` set when the query aligns with the target's reverse strand,
/// as in PAF and [`Alignment`](crate::Alignment).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct GenomeAlignment {
    /// Where it is in the first genome.
    pub query: Span,
    /// Where it is in the second.
    pub target: Span,
    /// On the target's reverse strand.
    pub reverse: bool,
    /// Its differences: substitutions, and bases of either sequence facing
    /// a gap (PAF's `df:i:`). With the path, the path's (FastGA's
    /// `-pafx`), which can differ from those found without it; as FastGA's,
    /// these are the differences of the stretches between trace points
    /// added up, which can be a few more than the CIGAR's `X`, `I` and `D`
    /// (in 6% of the alignments of the tests, by 1 to 4).
    pub diffs: u64,
    /// Its path, read along the target's forward strand and the query on
    /// the strand it aligns with, as FastGA's `-pafx` writes it; `None`
    /// unless [`AlignOptions::cigar`] asks for it.
    pub cigar: Option<Cigar>,
}

impl GenomeAlignment {
    /// The alignment `r` between contigs `ca` and `cb`, moved to their
    /// sequences as `paf::line` moves it.
    fn of(r: &hits::Aln, ca: &[Contig], cb: &[Contig]) -> GenomeAlignment {
        let (a, b) = (ca[r.actg as usize], cb[r.bctg as usize]);
        let (bb, be) = (r.bbpos as u64, r.bepos as u64);
        let (b1, b2) = if r.comp { (b.start + b.len - be, b.start + b.len - bb) } else { (b.start + bb, b.start + be) };
        GenomeAlignment {
            query: Span::new(a.seq as usize, a.start + r.abpos as u64, a.start + r.aepos as u64),
            target: Span::new(b.seq as usize, b1, b2),
            reverse: r.comp,
            diffs: r.diffs as u64,
            cigar: None,
        }
    }

    /// Matching bases, as FastGA's PAF has them (its column 10): with the
    /// path, its columns less [`diffs`](Self::diffs) (so at times a few
    /// fewer than the CIGAR's `=`, as FastGA's); without, estimated from the
    /// lengths and differences as `(query + target - diffs) / 2`, rounded
    /// down.
    pub fn matches(&self) -> u64 {
        match &self.cigar {
            Some(_) => self.block_len() - self.diffs,
            None => (self.query.len() + self.target.len() - self.diffs) / 2,
        }
    }

    /// The alignment's length in columns, as FastGA's PAF has it (its
    /// column 11): with the path, the query's length and the target's bases
    /// facing gaps; without, estimated as the two spans' mean length,
    /// rounded down.
    pub fn block_len(&self) -> u64 {
        match &self.cigar {
            Some(c) => self.query.len() + c.counts().deletions,
            None => (self.query.len() + self.target.len()) / 2,
        }
    }

    /// The share of the query's bases not matched, as PAF's `dv:f:` has it
    /// (below 0 where the target's span is much the longer).
    pub fn divergence(&self) -> f64 {
        (self.query.len() as f64 - self.matches() as f64) / self.query.len() as f64
    }
}

impl Counts {
    /// The lines FastGA's `-v` prints for these counts.
    pub fn fastga_report(&self, opts: &AlignOptions) -> String {
        let mut seeds = self.seeds.fastga_line();
        if self.index_b.is_none() {
            seeds = seeds.replace("per genome position", "per G1 position");
        }
        let (ia, ib) = match opts.base() {
            FastgaVersion::V1_2 => (
                self.index_a.fastga_lines(),
                self.index_b.map(|b| b.fastga_lines()).unwrap_or_default(),
            ),
            FastgaVersion::V1_5_1 | FastgaVersion::V1_5_2 => (
                self.index_a.fastga_lines_v15(),
                self.index_b.map(|b| b.fastga_lines_v15()).unwrap_or_default(),
            ),
        };
        format!(
            "{ia}{ib}{seeds}  Total hits over {}bp = {}, {} aln's, {} non-redundant aln's of ave len {}\n",
            opts.chain_min,
            self.hits,
            self.alignments,
            self.non_redundant,
            self.non_redundant_bases.checked_div(self.non_redundant).unwrap_or(0)
        )
    }
}

/// One genome made ready for the index.
struct Side {
    contigs: Vec<Contig>,
    pack: Packing,
    longest: u64,
    masks: Option<ContigMasks>,
    /// the positions of its index entries, by part
    parts: Positions,
    /// where to save its index, and its hash, when it is to be saved
    save: Option<(PathBuf, u64)>,
}

/// Where a genome's index positions come from.
enum Positions {
    /// the scan, in a store
    Scan(Store<u64>),
    /// a saved index, each part in order
    Saved(saved::Saved),
}

impl PartPositions for Positions {
    fn len(&self, b: usize) -> usize {
        match self {
            Positions::Scan(s) => PartPositions::len(s, b),
            Positions::Saved(s) => s.len(b),
        }
    }

    fn take_each(&self, b: usize, each: impl FnMut(&[u64])) -> Result<()> {
        match self {
            Positions::Scan(s) => PartPositions::take_each(s, b, each),
            Positions::Saved(s) => s.take_each(b, each),
        }
    }
}

impl Positions {
    /// Positions that went to temp files.
    fn spilled(&self) -> u64 {
        match self {
            Positions::Scan(s) => s.spilled(),
            Positions::Saved(_) => 0,
        }
    }

    /// The bytes of them.
    fn spilled_bytes(&self) -> u64 {
        match self {
            Positions::Scan(s) => s.spilled_bytes(),
            Positions::Saved(_) => 0,
        }
    }
}

impl Side {
    /// Scans `g` for its index, keeping `limit` bytes of it in memory; or,
    /// with an `index_dir` that holds `g`'s saved index, reads it from there.
    #[allow(clippy::too_many_arguments)]
    fn new(
        g: &Genome,
        threads: usize,
        ver: FastgaVersion,
        fix: Fixes,
        implicit_mask: bool,
        mask_beds: &[PathBuf],
        limit: u64,
        dir: &std::path::Path,
        index_dir: Option<&std::path::Path>,
    ) -> Result<Side> {
        let contigs = contig::contigs_split(g, fix.fg04);
        let pack = Packing::new(&contigs)
            .filter(|_| contigs.len() < 1 << 28 && contigs.iter().all(|c| c.len < 1 << 32))
            .ok_or_else(|| Error::Invalid("too many contigs (2^28), or one of 4 Gb or more".into()))?;
        let masks = ContigMasks::build(g, &contigs, implicit_mask, mask_beds)?;
        let longest = contigs.iter().map(|c| c.len).max().unwrap_or(0);
        let mut save = None;
        if let Some(d) = index_dir {
            let hash = saved::fingerprint(g, &contigs);
            let path = saved::path(d, hash, ver);
            if let Some(s) = saved::Saved::open(&path, hash, ver, &contigs, pack)? {
                return Ok(Side { contigs, pack, longest, masks, parts: Positions::Saved(s), save });
            }
            save = Some((path, hash));
        }
        let parts = Store::new("index", index::PARTS, limit, dir);
        scan_index(g, &contigs, pack, threads, ver, &parts)?;
        Ok(Side { contigs, pack, longest, masks, parts: Positions::Scan(parts), save })
    }

    /// The index entries of a part, unsorted (in order from a saved index,
    /// which is checked).
    fn part(&self, g: &Genome, part: usize) -> Result<Vec<u128>> {
        let e = index::entries(g, &self.contigs, self.pack, self.masks.as_ref(), &self.parts, part);
        let Positions::Saved(s) = &self.parts else { return e };
        let e = e.map_err(|e| match e {
            Error::Invalid(m) => s.damaged(&m),
            e => e,
        })?;
        // in the order of (40-mer, position), each once
        if e.windows(2).any(|w| w[0] >> 12 >= w[1] >> 12) {
            return Err(s.damaged(&format!("part {part}'s positions are out of order")));
        }
        Ok(e)
    }

    /// A writer for its saved index, if it is to be saved; `side` keeps the
    /// two genomes' temp files apart.
    fn writer(&self, side: usize, ver: FastgaVersion) -> Result<Option<saved::Writer>> {
        let Some((path, hash)) = &self.save else { return Ok(None) };
        let counts: Vec<u64> = (0..index::PARTS).map(|p| self.parts.len(p) as u64).collect();
        saved::Writer::create(path, side, *hash, ver, &self.contigs, self.pack, &counts).map(Some)
    }

    /// The saved index it was read from, as [`Counts::index_files`] has it.
    fn read_from(&self, genome: usize) -> Option<IndexFile> {
        match &self.parts {
            Positions::Saved(s) => Some(IndexFile { genome, path: s.path().to_path_buf(), read: true, bytes: s.bytes() }),
            Positions::Scan(_) => None,
        }
    }
}

/// Finds FastGA's seeds and chains between genomes `a` and `b`, or within
/// `a` if `b` is `None`, and counts them.
///
/// With a genome against itself, FastGA's seed count depends on its thread
/// count (see [`SeedCounts`]); mmat reports it as FastGA would with
/// `opts.threads` threads.
pub fn counts(a: &Genome, b: Option<&Genome>, opts: &AlignOptions) -> Result<Counts> {
    run(a, b, opts, Out::Counts).map(|x| x.0)
}

/// Aligns genome `a` with `b`, or with itself if `b` is `None`, and writes
/// FastGA's PAF to `out`: its default lines (`-paf`), or with
/// [`AlignOptions::cigar`] set its lines with the path (`-pafx`, `-pafm`);
/// by `a`'s contig, then start, `b`'s contig and strand, and FastGA's order
/// for the rest. With no alignments it writes nothing (FastGA fails then,
/// FG-13). Returns FastGA's `-v` counts.
pub fn align(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, out: &mut dyn Write) -> Result<Counts> {
    run(a, b, opts, Out::Paf(out)).map(|x| x.0)
}

/// Aligns genome `a` with `b`, or with itself if `b` is `None`, and writes
/// FastGA's PSL (`-psl`) to `out`, in [`align`]'s order. Returns FastGA's
/// `-v` counts.
///
/// ```
/// use mmat::Genome;
/// use mmat::align::{AlignOptions, align_psl};
///
/// let mut x = 1u64;
/// let s: Vec<u8> = (0..3000)
///     .map(|_| {
///         x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
///         b"ACGT"[(x >> 62) as usize]
///     })
///     .collect();
/// let mut t = s[500..2500].to_vec();
/// t[1000] = if t[1000] == b'A' { b'C' } else { b'A' };
/// let (a, b) = (Genome::from_seqs([("a", s)]), Genome::from_seqs([("b", t)]));
/// let mut out = Vec::new();
/// align_psl(&a, Some(&b), &AlignOptions::default(), &mut out)?;
/// let line = String::from_utf8(out)?;
/// let f: Vec<&str> = line.trim_end().split('\t').collect();
/// // matches, mismatches, then strand, names and ends
/// assert_eq!((f[1], f[8], f[9], f[13]), ("1", "+", "a", "b"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn align_psl(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, out: &mut dyn Write) -> Result<Counts> {
    run(a, b, opts, Out::Psl(out)).map(|x| x.0)
}

/// Aligns genome `a` with `b`, or with itself if `b` is `None`, as
/// [`align`] does, and passes each alignment to `each`, in the order of
/// [`align`]'s PAF lines; an error from `each` stops the run and is
/// returned. Returns FastGA's `-v` counts.
///
/// ```
/// use mmat::Genome;
/// use mmat::align::{AlignOptions, align_each};
///
/// // 3 kb of random bases, and its middle 2 kb with every 50th base changed
/// let mut x = 7u64;
/// let s: Vec<u8> = (0..3000)
///     .map(|_| {
///         x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
///         b"ACGT"[(x >> 62) as usize]
///     })
///     .collect();
/// let mut t = s[500..2500].to_vec();
/// for i in (0..t.len()).step_by(50) {
///     t[i] = if t[i] == b'A' { b'C' } else { b'A' };
/// }
/// let (a, b) = (Genome::from_seqs([("a", s)]), Genome::from_seqs([("b", t)]));
/// let mut found = Vec::new();
/// let n = align_each(&a, Some(&b), &AlignOptions::default(), |x| {
///     found.push(x);
///     Ok(())
/// })?;
/// assert_eq!(found.len() as u64, n.non_redundant);
/// let x = &found[0];
/// assert_eq!((a.name(x.query.seq), b.name(x.target.seq), x.reverse), ("a", "b", false));
/// assert!(x.query.start >= 500 && x.query.end <= 2500 && x.diffs > 0);
/// # Ok::<(), mmat::Error>(())
/// ```
pub fn align_each<F>(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, mut each: F) -> Result<Counts>
where
    F: FnMut(GenomeAlignment) -> Result<()>,
{
    run(a, b, opts, Out::Each(&mut each)).map(|x| x.0)
}

/// What [`run`] does with the alignments.
pub(crate) enum Out<'o> {
    /// nothing: the counts only
    Counts,
    /// FastGA's PAF lines, with the path as `AlignOptions::cigar` says
    Paf(&'o mut dyn Write),
    /// FastGA's PSL lines
    Psl(&'o mut dyn Write),
    /// each alignment, in the PAF's order
    Each(&'o mut dyn FnMut(GenomeAlignment) -> Result<()>),
}

/// The differences and CIGAR (read along B's forward strand) of an
/// alignment found, or of a mirror image from its original's: A and B
/// swapped, so I and D are, and read along the other genome.
fn path_of(found: &realign::Paths, w: &mut realign::Worker, x: &hits::Aln, ca: &[Contig], cb: &[Contig]) -> Result<(i64, Cigar)> {
    let y = if x.mirror { x.mirrored(ca[x.actg as usize].len as i64, cb[x.bctg as usize].len as i64) } else { *x };
    let diffs = found.find(w, &y, x.mirror).map_err(|e| no_path(&y, e))?;
    let mut c = found.cigar(w, &y).map_err(|e| no_path(&y, e))?;
    // read along A, and on the reverse strand along B's reverse
    // complement: the original's along B's forward strand; a mirror's B is
    // the original's A, along which it is read already
    if y.comp && !x.mirror {
        c.reverse();
    }
    if x.mirror {
        c = c.iter().fold(Cigar::new(), |mut m, (op, n)| {
            m.push(
                match op {
                    crate::Op::Insertion => crate::Op::Deletion,
                    crate::Op::Deletion => crate::Op::Insertion,
                    op => op,
                },
                n,
            );
            m
        });
    }
    Ok((diffs, c))
}

/// The counts, and the alignments as `out` asks.
pub(crate) fn run(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, out: Out) -> Result<(Counts, Diag)> {
    let ver = opts.base();
    let fix = Fixes::new(opts.fastga.is_some());
    match ver {
        FastgaVersion::V1_2 if !(1..=255).contains(&opts.freq) => {
            return Err(Error::Invalid(format!("the seed frequency cutoff must be 1 to 255, not {}", opts.freq)));
        }
        FastgaVersion::V1_5_1 | FastgaVersion::V1_5_2 if opts.freq == 0 => {
            return Err(Error::Invalid("the seed frequency cutoff must be at least 1, not 0".into()));
        }
        _ => {}
    }
    if opts.align_min <= 50 {
        return Err(Error::Invalid(format!(
            "the minimum alignment length (-l) must be at least 51, not {} (FastGA keeps alignments of l - 50 bases and fails at l <= 50)",
            opts.align_min
        )));
    }
    let align_rate = match opts.identity {
        None => 0.3,
        Some(x) if (0.55..1.0).contains(&x) => 1.0 - x,
        Some(x) => {
            return Err(Error::Invalid(format!(
                "'-i' minimum alignment similarity must be in [0.55,1.0), not {x}"
            )));
        }
    };
    if b.is_none() && !opts.mask_b.is_empty() {
        return Err(Error::Invalid("mask_b cannot be set when aligning a genome with itself (use mask_a)".into()));
    }
    // FastGA 1.2 has neither soft masks nor ALNtoPAF's cs:Z: tags (its usage
    // lists -paf[mx], -psl and no -M or #), so there is nothing to match
    if ver == FastgaVersion::V1_2 {
        let masked = opts.soft_mask || opts.implicit_mask.contains(&true) || !opts.mask_a.is_empty() || !opts.mask_b.is_empty();
        if masked {
            return Err(Error::Invalid(
                "soft masks (-M, --mask-query, --mask-target, #) are FastGA 1.5's: FastGA 1.2 has none".into(),
            ));
        }
        if opts.cs != CsTag::None {
            return Err(Error::Invalid("cs:Z: tags (-pafs, -pafS) are FastGA 1.5's: FastGA 1.2 writes none".into()));
        }
    }
    let threads = par::resolve(opts.threads);
    let mut clock = Clock::new();
    let bases = a.total_len() + b.map_or(0, |b| b.total_len());
    // memory for the index and seeds: half for the index's positions while
    // the genomes are scanned, then half for seeds (the rest of the index
    // going) and half for the parts being sorted and merged, then all for
    // the seeds being chained
    let budget = if opts.memory > 0 { opts.memory } else { (bases / 4).max(256 << 20) };
    let half = budget / 2;
    let dir = opts.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
    // each genome's share of the index's half, by size
    let share = |g: &Genome| (half as u128 * g.total_len() as u128 / bases.max(1) as u128) as u64;
    let imp_a = opts.soft_mask || opts.implicit_mask[0];
    let imp_b = opts.soft_mask || opts.implicit_mask[1];
    let index_dir = opts.index_dir.as_deref();
    if let Some(d) = index_dir {
        std::fs::create_dir_all(d).map_err(|e| Error::io(d, e))?;
    }
    let sa = Side::new(a, threads, ver, fix, imp_a, &opts.mask_a, share(a), &dir, index_dir)?;
    let sb = match b {
        Some(b) => Some(Side::new(b, threads, ver, fix, imp_b, &opts.mask_b, share(b), &dir, index_dir)?),
        None => None,
    };
    let use_mask = opts.soft_mask || sa.masks.is_some() || sb.as_ref().is_some_and(|s| s.masks.is_some());
    // the scan's blocks are freed, but glibc keeps them
    trim();
    let mut index_files: Vec<IndexFile> = [sa.read_from(0), sb.as_ref().and_then(|s| s.read_from(1))].into_iter().flatten().collect();
    if clock.on {
        for f in &index_files {
            eprintln!("mmat: genome {}'s index read from {} ({:.2} GB)", f.genome + 1, f.path.display(), f.bytes as f64 / 1e9);
        }
    }
    clock.lap("index scan");
    // the saved indexes to write, each part as it is sorted
    let wa = sa.writer(0, ver)?;
    let wb = match &sb {
        Some(s) => s.writer(1, ver)?,
        None => None,
    };
    let other = sb.as_ref().unwrap_or(&sa);
    // the offsets that keep diagonals non-negative: FastGA's are the longest
    // contigs, so where bands of 64 diagonals start moves with them (FG-06);
    // a multiple of 64 starts them where a - b (or a + b on the reverse
    // strand) is one, whatever the other contigs
    let offset = |x: u64| if fix.fg06 { x.next_multiple_of(64) } else { x };
    let frame = Frame { a_max: offset(sa.longest), b_max: offset(other.longest), a: sa.pack, b: other.pack };

    // seeds go to buckets by strand and by the groups of contigs they are
    // in, of each genome, so that no bucket is much more than its share
    let group_of = |contigs: &[Contig]| {
        let mut of = vec![0u32; contigs.len()];
        let groups = contig_groups(contigs, GROUPS);
        for (gi, r) in groups.iter().enumerate() {
            of[r.clone()].fill(gi as u32);
        }
        (of, groups.len())
    };
    let (group_a, na) = group_of(&sa.contigs);
    // with itself too: the pairs of a search in FastGA's order (each A
    // group and strand, FG-08) are searched apart, then settled in order
    let (group_b, nbg) = group_of(&other.contigs);
    let nb = na * nbg;
    let bucket = |comp: bool, s: Placed| {
        group_a[chain::a_ctg(s) as usize] as usize * nbg
            + group_b[chain::b_ctg(s) as usize] as usize
            + if comp { nb } else { 0 }
    };
    let store = Store::<Placed>::new("seeds", 2 * nb, half, &dir);
    let once = sb.is_none() && fix.fg14;
    // each thread's seeds on their way to the store, by bucket
    let pending: Vec<Mutex<Vec<Block<Placed>>>> =
        (0..threads).map(|_| Mutex::new((0..2 * nb).map(|_| Block::with_capacity(0)).collect())).collect();

    let mut n = Counts { index_b: sb.as_ref().map(|_| IndexCounts::default()), ..Default::default() };
    let mut diag = Diag { entries_spilled: sa.parts.spilled() + sb.as_ref().map_or(0, |s| s.parts.spilled()), ..Default::default() };
    let entry_bytes = sa.parts.spilled_bytes() + sb.as_ref().map_or(0, |s| s.parts.spilled_bytes());
    // with itself, each thread's counts (one per part cost 0.8 s on any
    // genome: 4,096 parts of 1.5 MB to clear and add up)
    let raws: Vec<Mutex<SelfRaw>> = if sb.is_none() { (0..threads).map(|_| Mutex::new(SelfRaw::new())).collect() } else { Vec::new() };
    // each part on one thread, as many at once as half the budget holds
    // (as index entries of 16 bytes)
    let sizes: Vec<(usize, u64)> = (0..index::PARTS)
        .map(|p| (p, 16 * (sa.parts.len(p) + sb.as_ref().map_or(0, |s| s.parts.len(p))) as u64))
        .collect();
    if clock.on {
        // how unevenly the index falls into parts: a part bigger than a
        // thread's share of the limit keeps others from running beside it
        let mut by = sizes.iter().map(|x| x.1).collect::<Vec<_>>();
        by.sort_unstable_by(|x, y| y.cmp(x));
        let over: Vec<u64> = by.iter().copied().filter(|&x| x * threads as u64 > half).collect();
        let mb = |x: u64| x as f64 / 1e6;
        eprintln!(
            "mmat: parts: limit {:.0} MB; largest {:?} MB; median {:.1} MB; {} over a thread's share, {:.0} MB of {:.0} MB",
            mb(half),
            by.iter().take(8).map(|&x| mb(x).round() as u64).collect::<Vec<_>>(),
            mb(by[by.len() / 2]),
            over.len(),
            mb(over.iter().sum()),
            mb(by.iter().sum())
        );
    }
    let mut spent = [Duration::ZERO; 4];
    par::sized(
        threads,
        sizes,
        half,
        |slot, part| {
            let mut out = Part::default();
            let t = Instant::now();
            let mut ka = sa.part(a, part)?;
            let mut kb = match (&sb, b) {
                (Some(s), Some(b)) => s.part(b, part)?,
                _ => Vec::new(),
            };
            out.spent[0] = t.elapsed();
            // a part to save is sorted first, then written before table()
            // drops any 40-mers (FastGA 1.2's -f): table()'s sort of it is
            // then one pass
            let t = Instant::now();
            if wa.is_some() {
                ka.sort_unstable();
            }
            if wb.is_some() {
                kb.sort_unstable();
            }
            let sorting = t.elapsed();
            let t = Instant::now();
            if let Some(w) = &wa {
                w.put(part, &ka)?;
            }
            if let Some(w) = &wb {
                w.put(part, &kb)?;
            }
            out.spent[3] = t.elapsed();
            let t = Instant::now();
            let mut seeds = pending[slot].lock().unwrap();
            let mut failed = None;
            let ta = table(part, &mut ka, opts.freq, ver, &mut out.index_a);
            let tb = sb.is_some().then(|| table(part, &mut kb, opts.freq, ver, &mut out.index_b));
            out.spent[1] = sorting + t.elapsed();
            let t = Instant::now();
            let mut put = |x: u64, y: u64, len: u32| {
                // a genome against itself: each pair of positions once, the
                // lower as A (FG-07, FG-14); FastGA seeds both orders
                let (x, y) = if once && x > y { (y, x) } else { (x, y) };
                if once && x == y {
                    return;
                }
                let (comp, s) = frame.place(x, y, len);
                let bi = bucket(comp, s);
                seeds[bi].push(s);
                if seeds[bi].len() >= FLUSH
                    && let Err(e) = store.put(bi, &mut seeds[bi])
                {
                    failed.get_or_insert(e);
                }
            };
            if let Some(tb) = &tb {
                seeds::merge(&ta, tb, opts.freq, use_mask, ver, &mut out.counts, &mut put);
                if opts.symmetric {
                    seeds::merge_symmetric(tb, &ta, opts.freq, use_mask, ver, &mut out.counts, &mut put);
                }
            } else {
                seeds::merge_self(&ta, opts.freq, use_mask, ver, &mut raws[slot].lock().unwrap(), &mut put);
            }
            if let Some(e) = failed {
                return Err(e);
            }
            out.spent[2] = t.elapsed();
            Ok(out)
        },
        |p: Part| {
            for (x, y) in spent.iter_mut().zip(p.spent) {
                *x += y;
            }
            n.index_a.add(&p.index_a);
            if let Some(ib) = &mut n.index_b {
                ib.add(&p.index_b);
            }
            n.seeds.add(&p.counts);
            Ok(())
        },
    )?;
    for p in pending {
        for (bi, mut s) in p.into_inner().unwrap().into_iter().enumerate() {
            store.put(bi, &mut s)?;
        }
    }
    store.flush()?;
    for (genome, w) in [(0, wa), (1, wb)] {
        if let Some(w) = w {
            let path = w.path().to_path_buf();
            let bytes = w.finish()?;
            if clock.on {
                eprintln!("mmat: genome {}'s index saved to {} ({:.2} GB)", genome + 1, path.display(), bytes as f64 / 1e9);
            }
            index_files.push(IndexFile { genome, path, read: false, bytes });
        }
    }
    n.index_files = index_files;
    let mut raw = SelfRaw::new();
    for r in raws {
        raw.add(&r.into_inner().unwrap());
    }
    let selfish = sb.is_none();
    let a_max = sa.longest as i64;
    let b_max = other.longest as i64;
    let Side { contigs: ca, parts, .. } = sa;
    drop(parts);
    let cb = sb.map(|s| {
        drop(s.parts);
        s.contigs
    });
    trim();
    clock.lap(&format!(
        "tables and merge ({} index entries spilled, {:.2} GB; thread-seconds: 40-mers {:.1}, sort {:.1}, merge {:.1}{})",
        diag.entries_spilled,
        entry_bytes as f64 / 1e9,
        spent[0].as_secs_f64(),
        spent[1].as_secs_f64(),
        spent[2].as_secs_f64(),
        if spent[3].is_zero() { String::new() } else { format!(", saving {:.1}", spent[3].as_secs_f64()) }
    ));
    if selfish {
        // FastGA halves each thread's count of seeds counted twice (FG-02)
        n.seeds = raw.counts(if fix.fg02 { 1 } else { threads });
    }
    n.index_a.ktot = gixmake_ktot(&ca, threads);
    if let (Some(ib), Some(cb)) = (&mut n.index_b, &cb) {
        ib.ktot = gixmake_ktot(cb, threads);
    }
    if ver.is_v15() {
        n.seeds.positions = ca.iter().map(|c| c.len).sum();
    }
    diag.seeds_spilled = store.spilled();

    // the buckets, as many at once as the budget holds: the index is gone
    // by now
    let p = ChainParams { min_cover: 2 * opts.chain_min as i64, max_gap: 2 * opts.chain_break as i64 };
    let g = hits::Genomes {
        a,
        ca: &ca,
        b: b.unwrap_or(a),
        cb: cb.as_deref().unwrap_or(&ca),
        selfish,
        a_max,
        b_max,
        a_off: frame.a_max as i64,
        b_off: frame.b_max as i64,
        aln_min: i64::from(opts.align_min) - 50,
        aln_rate: align_rate + 0.05,
        min_len: i64::from(opts.align_min),
        max_rate: align_rate,
        fix,
    };
    // FastGA scores by the first genome's base composition alone (FG-19)
    let freq = match (b, &cb) {
        (Some(b), Some(cb)) if fix.fg19 => spec::base_freq_both(a, &ca, b, cb),
        _ => spec::base_freq(a, &ca),
    };
    let spec = Spec::new(1.0 - align_rate, freq);
    let (rank_a, rank_b) = (hits::ranks(g.ca), hits::ranks(g.cb));
    let calls_to = opts.calls.clone().or_else(|| std::env::var_os("MMAT_CALLS").map(PathBuf::from));
    let mut calls = match &calls_to {
        Some(f) => Some(std::io::BufWriter::new(std::fs::File::create(f)?)),
        None => None,
    };
    let logging = calls.is_some();
    let mut events = dedup::Events::default();
    let mut found: Vec<hits::Aln> = Vec::new();
    // a genome against itself is searched pair by pair in any order, as
    // FastGA's order only matters through FG-08 and FG-24
    let speculative = selfish && !(fix.fg14 && fix.fg24);
    let paths = match out {
        Out::Counts => false,
        Out::Psl(_) => true,
        Out::Paf(_) => opts.cigar != CigarTag::None || opts.cs != CsTag::None,
        Out::Each(_) => opts.cigar != CigarTag::None,
    };
    let keep = match out {
        Out::Counts => hits::Keep::Count,
        _ if paths => hits::Keep::Traces,
        _ => hits::Keep::Ends,
    };
    // the searches' lists of traces, which the alignments point into
    let mut lists: Vec<Vec<u16>> = Vec::new();
    let sizes = (0..2 * nb).map(|bi| (bi, store.len(bi) as u64 * std::mem::size_of::<Placed>() as u64)).collect();
    let timing = clock.on;
    let mut buckets: Vec<BucketTime> = Vec::new();
    let mut pair_times: Vec<PairTime> = Vec::new();
    let mut outs: Vec<hits::PairOut> = Vec::new();
    let chains_start = Instant::now();
    // each thread loads contigs into the memory it loaded them into before
    // (two buffers, as FastGA's threads have), not fresh memory each time;
    // each as long as the longest contig with what follows it (the closing
    // 4s and up to 1 kB of tail), from the start: grown as contigs came,
    // a buffer could reach twice that (napi's 16 were 357 MB, not 242)
    let cap = a_max.max(b_max) as usize + 2048;
    let spare: Vec<Mutex<Vec<Vec<u8>>>> =
        (0..threads.max(1)).map(|_| Mutex::new(vec![Vec::with_capacity(cap), Vec::with_capacity(cap)])).collect();
    par::sized(
        threads,
        sizes,
        budget,
        |thread, bi| {
            let t0 = Instant::now();
            let mut s = store.take(bi)?;
            let take = t0.elapsed();
            s.sort_unstable();
            if once {
                s.dedup();
            }
            let sort = t0.elapsed() - take;
            // the pairs in FastGA's order: A's contigs longest first, and
            // for each, B's
            let mut pairs = chain::pairs(&s);
            let key = |r: &Range<usize>| {
                let x = s[r.start];
                (rank_a[chain::a_ctg(x) as usize], rank_b[chain::b_ctg(x) as usize])
            };
            pairs.sort_by_key(key);
            let mem = std::mem::take(&mut *spare[thread].lock().unwrap());
            let mut w = hits::Searcher::new(&g, &spec, keep, logging, speculative).with_spare(mem);
            let comp = bi >= nb;
            let mut times = Vec::new();
            let npairs = pairs.len();
            for r in pairs {
                let x = s[r.start];
                let (actg, bctg) = (chain::a_ctg(x), chain::b_ctg(x));
                let before = (w.hits, w.steps, w.kept);
                let t = timing.then(Instant::now);
                w.pair(actg, bctg, comp, &s[r.clone()], &p);
                if let Some(t) = t {
                    times.push(PairTime {
                        secs: t.elapsed().as_secs_f64(),
                        actg,
                        bctg,
                        comp,
                        seeds: r.len() as u64,
                        hits: w.hits - before.0,
                        steps: w.steps - before.1,
                        kept: w.kept - before.2,
                    });
                }
            }
            *spare[thread].lock().unwrap() = w.take_spare();
            let nseeds = s.len();
            drop(s);
            trim();
            let bt = BucketTime {
                unpacked: w.unpacked,
                bucket: bi,
                seeds: nseeds as u64,
                pairs: npairs,
                take: take.as_secs_f64(),
                sort: sort.as_secs_f64(),
                secs: t0.elapsed().as_secs_f64(),
                start: t0.duration_since(chains_start).as_secs_f64(),
            };
            Ok((w, bt, times))
        },
        |(mut w, bt, times): (hits::Searcher, BucketTime, Vec<PairTime>)| {
            outs.append(&mut w.pairs);
            take_alns(&mut found, &mut lists, &mut w);
            n.hits += w.hits;
            n.alignments += w.kept;
            n.non_redundant += w.live;
            n.non_redundant_bases += w.cover;
            events.add(&w.events);
            if let (Some(f), Some(log)) = (&mut calls, w.log) {
                f.write_all(&log)?;
            }
            if timing {
                buckets.push(bt);
                pair_times.extend(times);
            }
            Ok(())
        },
    )?;
    if timing {
        report_chain_times(&mut buckets, &mut pair_times, chains_start.elapsed().as_secs_f64(), threads);
    }
    // with itself: each search's pairs in FastGA's order, those that
    // stopped searched again with what the pairs before them left
    let mut again = 0;
    if speculative {
        let t = Instant::now();
        outs.sort_by_key(|x| (x.comp, group_a[x.actg as usize], rank_a[x.actg as usize], rank_b[x.bctg as usize]));
        let mut streams: Vec<Mutex<Vec<hits::PairOut>>> = Vec::new();
        let mut cost = Vec::new();
        let mut at = None;
        for x in outs {
            let key = (x.comp, group_a[x.actg as usize]);
            if at != Some(key) {
                at = Some(key);
                streams.push(Mutex::new(Vec::new()));
                cost.push(0u64);
            }
            *cost.last_mut().unwrap() += x.again.as_ref().map_or(0, |s| s.len() as u64);
            streams.last().unwrap().lock().unwrap().push(x);
        }
        let sizes = cost.iter().enumerate().map(|(i, &c)| (i, c)).collect();
        par::sized(
            threads,
            sizes,
            u64::MAX,
            |_, i| {
                let stream = std::mem::take(&mut *streams[i].lock().unwrap());
                Ok(hits::settle(&g, &spec, keep, logging, stream, &p))
            },
            |(mut w, k): (hits::Searcher, usize)| {
                again += k;
                take_alns(&mut found, &mut lists, &mut w);
                n.hits += w.hits;
                n.alignments += w.kept;
                n.non_redundant += w.live;
                n.non_redundant_bases += w.cover;
                events.add(&w.events);
                if let (Some(f), Some(log)) = (&mut calls, w.log) {
                    f.write_all(&log)?;
                }
                Ok(())
            },
        )?;
        diag.searched_again = again as u64;
        if timing {
            eprintln!("mmat: chains: {again} pairs searched again in FastGA's order: {:.1} s", t.elapsed().as_secs_f64());
        }
    }
    if let Some(mut f) = calls {
        f.flush()?;
    }
    clock.lap(&format!(
        "chains ({} seeds spilled, {:.2} GB; duplicates: {} with the same start or end ({} FG-09), {} fused, {} boxed in, {} FG-10)",
        diag.seeds_spilled,
        store.spilled_bytes() as f64 / 1e9,
        events.same,
        events.fg09,
        events.fused,
        events.boxed,
        events.fg10
    ));
    // FastGA's order at one thread (SORT_MAP in la_sort, FastGA.c 2992): A
    // contig, start, B contig, strand, then the order written, which within
    // a pair (no two share the first four) is the order its alignments are
    // left in; a stable sort keeps that
    if fix.fg14 {
        // mirrors can tie with each other on FastGA's key
        par::sort_by_key(&mut found, threads, |x| (x.actg, x.abpos, x.bctg, x.comp, x.aepos, x.bbpos, x.bepos, x.diffs));
    } else {
        par::sort_by_key(&mut found, threads, |x| (x.actg, x.abpos, x.bctg, x.comp));
    }
    let cbs = cb.as_deref().unwrap_or(&ca);
    let found_paths = realign::Paths::new(a, &ca, g.b, cbs, &lists, ver == FastgaVersion::V1_5_2);
    match out {
        Out::Counts => {}
        Out::Paf(out) if paths => {
            let sa = paf::Side::new(a, &ca);
            let sb = cb.as_ref().map(|cb| paf::Side::new(g.b, cb));
            let sb = sb.as_ref().unwrap_or(&sa);
            let tag = opts.cigar;
            let cs = opts.cs;
            let misses = with_paths(&found, threads, |w, x, buf: &mut Vec<u8>| {
                let (diffs, c) = path_of(&found_paths, w, x, &ca, cbs)?;
                paf::line_path(buf, &sa, sb, x, diffs, &c, tag, cs, ver, &mut w.q_buf, &mut w.t_buf);
                Ok(())
            }, |buf: Vec<u8>| Ok(out.write_all(&buf)?))?;
            diag.path_misses = misses;
            clock.lap(&format!("PAF with paths ({} lines, {misses} read past what is known)", found.len()));
        }
        Out::Psl(out) => {
            let sa = paf::Side::new(a, &ca);
            let sb = cb.as_ref().map(|cb| paf::Side::new(g.b, cb));
            let sb = sb.as_ref().unwrap_or(&sa);
            let misses = with_paths(&found, threads, |w, x, buf: &mut Vec<u8>| {
                if x.mirror {
                    let y = x.mirrored(ca[x.actg as usize].len as i64, cbs[x.bctg as usize].len as i64);
                    let diffs = found_paths.find(w, &y, true).map_err(|e| no_path(&y, e))?;
                    let mut line = Vec::new();
                    paf::psl(&mut line, &sa, sb, &y, &w.re.path, diffs);
                    paf::psl_mirror(buf, &line);
                    return Ok(());
                }
                let diffs = found_paths.find(w, x, false).map_err(|e| no_path(x, e))?;
                paf::psl(buf, &sa, sb, x, &w.re.path, diffs);
                Ok(())
            }, |buf: Vec<u8>| Ok(out.write_all(&buf)?))?;
            diag.path_misses = misses;
            clock.lap(&format!("PSL ({} lines, {misses} read past what is known)", found.len()));
        }
        Out::Each(each) if paths => {
            let misses = with_paths(&found, threads, |w, x, v: &mut Vec<GenomeAlignment>| {
                let (diffs, c) = path_of(&found_paths, w, x, &ca, cbs)?;
                let mut y = GenomeAlignment::of(x, &ca, cbs);
                y.diffs = diffs as u64;
                y.cigar = Some(c);
                v.push(y);
                Ok(())
            }, |v: Vec<GenomeAlignment>| v.into_iter().try_for_each(&mut *each))?;
            diag.path_misses = misses;
            clock.lap(&format!("alignments with paths handed over ({}, {misses} read past what is known)", found.len()));
        }
        Out::Paf(out) => {
            let sa = paf::Side::new(a, &ca);
            let sb = cb.as_ref().map(|cb| paf::Side::new(g.b, cb));
            let sb = sb.as_ref().unwrap_or(&sa);
            let mut buf = Vec::with_capacity(1 << 20);
            for x in &found {
                paf::line(&mut buf, &sa, sb, x, ver);
                if buf.len() >= 1 << 20 {
                    out.write_all(&buf)?;
                    buf.clear();
                }
            }
            out.write_all(&buf)?;
            clock.lap(&format!("PAF ({} lines)", found.len()));
        }
        Out::Each(each) => {
            for x in &found {
                each(GenomeAlignment::of(x, &ca, cbs))?;
            }
            clock.lap(&format!("alignments handed over ({})", found.len()));
        }
    }
    Ok((n, diag))
}

/// Moves a search's alignments to `found`, and its traces to `lists`.
fn take_alns(found: &mut Vec<hits::Aln>, lists: &mut Vec<Vec<u16>>, w: &mut hits::Searcher) {
    let list = lists.len() as u32;
    if !w.traces.is_empty() {
        lists.push(std::mem::take(&mut w.traces));
    }
    found.extend(w.alns.drain(..).map(|mut x| {
        x.list = list;
        x
    }));
}

/// Runs `work` on each alignment of `found` with a thread's memory for
/// finding paths, on `threads` threads, in pieces, each piece's output to
/// `each` in order. Returns how many alignments' paths read bases where
/// mmat does not know what FastGA's buffers hold ([`realign::Worker::misses`]).
fn with_paths<T: Default + Send>(
    found: &[hits::Aln],
    threads: usize,
    work: impl Fn(&mut realign::Worker, &hits::Aln, &mut T) -> Result<()> + Sync,
    mut each: impl FnMut(T) -> Result<()>,
) -> Result<u64> {
    let mut misses = 0;
    par::ordered(
        threads,
        realign::pieces(found).into_iter(),
        realign::Worker::default,
        |w, r| {
            let mut out = T::default();
            let before = w.misses;
            for x in &found[r] {
                work(w, x, &mut out)?;
            }
            Ok((out, w.misses - before))
        },
        |(out, m)| {
            misses += m;
            each(out)?;
            Ok(true)
        },
    )?;
    Ok(misses)
}

/// The error for an alignment whose path FastGA's way cannot find (where
/// FastGA prints an error and writes whatever its buffers hold).
fn no_path(x: &hits::Aln, e: realign::Fail) -> Error {
    Error::Invalid(format!(
        "no path for the alignment of contig {} at {}..{} with contig {} at {}..{}{}: {e}",
        x.actg,
        x.abpos,
        x.aepos,
        x.bctg,
        x.bbpos,
        x.bepos,
        if x.comp { " (reverse strand)" } else { "" }
    ))
}

/// One bucket of the chains phase, for `MMAT_TIMES`.
struct BucketTime {
    /// bases unpacked for the waves
    unpacked: u64,
    bucket: usize,
    seeds: u64,
    pairs: usize,
    /// reading its seeds back, sorting them, and the whole bucket
    take: f64,
    sort: f64,
    secs: f64,
    /// when it started, from the phase's start
    start: f64,
}

/// One contig pair of the chains phase, for `MMAT_TIMES`.
struct PairTime {
    secs: f64,
    actg: u32,
    bctg: u32,
    comp: bool,
    seeds: u64,
    hits: u64,
    steps: u64,
    kept: u64,
}

/// Where the chains phase spent its time, on stderr: the buckets that took
/// longest, the contig pairs, and the A contigs and strands (the smallest
/// pieces that keep FastGA's order, FG-08).
fn report_chain_times(buckets: &mut [BucketTime], pairs: &mut [PairTime], wall: f64, threads: usize) {
    let busy: f64 = buckets.iter().map(|b| b.secs).sum();
    eprintln!(
        "mmat: chains: {} buckets, {:.1} s wall, {:.1} thread-seconds ({:.0}% of {} threads); reading {:.1} s, sorting {:.1} s; {:.2} Gb unpacked",
        buckets.len(),
        wall,
        busy,
        100. * busy / (wall * threads as f64).max(1e-9),
        threads,
        buckets.iter().map(|b| b.take).sum::<f64>(),
        buckets.iter().map(|b| b.sort).sum::<f64>(),
        buckets.iter().map(|b| b.unpacked).sum::<u64>() as f64 / 1e9
    );
    buckets.sort_by(|x, y| y.secs.total_cmp(&x.secs));
    for b in buckets.iter().take(10) {
        eprintln!(
            "mmat:   bucket {:>3}: {:>7.1} s from {:>6.1} s, {:>11} seeds, {:>6} pairs, reading {:.1} s, sorting {:.1} s",
            b.bucket, b.secs, b.start, b.seeds, b.pairs, b.take, b.sort
        );
    }
    pairs.sort_by(|x, y| y.secs.total_cmp(&x.secs));
    for p in pairs.iter().take(15) {
        eprintln!(
            "mmat:   pair {:>5} {:>5} {}: {:>7.1} s, {:>10} seeds, {:>7} hits, {:>8} steps, {:>7} kept",
            p.actg,
            p.bctg,
            if p.comp { '-' } else { '+' },
            p.secs,
            p.seeds,
            p.hits,
            p.steps,
            p.kept
        );
    }
    let mut by: std::collections::HashMap<(u32, bool), (f64, u64, u64)> = std::collections::HashMap::new();
    for p in pairs.iter() {
        let e = by.entry((p.actg, p.comp)).or_default();
        e.0 += p.secs;
        e.1 += p.steps;
        e.2 += p.seeds;
    }
    let mut by: Vec<_> = by.into_iter().collect();
    by.sort_by(|x, y| y.1.0.total_cmp(&x.1.0));
    for ((a, comp), (secs, steps, seeds)) in by.iter().take(10) {
        eprintln!(
            "mmat:   A contig {:>5} {}: {:>7.1} s, {:>10} seeds, {:>8} steps",
            a,
            if *comp { '-' } else { '+' },
            secs,
            seeds,
            steps
        );
    }
}

/// Phase times on stderr, if `MMAT_TIMES` is set: for benchmarks.
struct Clock {
    on: bool,
    last: Instant,
    /// the process's CPU and page faults at the last lap
    usage: Usage,
}

/// User and system seconds and minor page faults of the whole process so
/// far, from `/proc/self/stat` (zero where that cannot be read).
#[derive(Clone, Copy, Default)]
struct Usage {
    user: f64,
    sys: f64,
    faults: u64,
}

impl Usage {
    fn now() -> Usage {
        let stat = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
        // the fields after the command's name, which is in parentheses:
        // minflt is the 8th of them, utime and stime the 12th and 13th, in
        // ticks of 1/100 s
        let f: Vec<&str> = stat.rsplit_once(')').map_or("", |x| x.1).split_whitespace().collect();
        let num = |i: usize| f.get(i).and_then(|x| x.parse::<u64>().ok()).unwrap_or(0);
        Usage { user: num(11) as f64 / 100.0, sys: num(12) as f64 / 100.0, faults: num(7) }
    }
}

impl Clock {
    fn new() -> Clock {
        let on = std::env::var_os("MMAT_TIMES").is_some();
        Clock { on, last: Instant::now(), usage: if on { Usage::now() } else { Usage::default() } }
    }

    fn lap(&mut self, what: &str) {
        let d = self.last.elapsed();
        self.note(what, d);
        self.last = Instant::now();
    }

    fn note(&mut self, what: &str, d: Duration) {
        if self.on {
            // the peak resident memory so far
            let peak = std::fs::read_to_string("/proc/self/status")
                .ok()
                .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).map(|l| l[6..].trim().to_string()))
                .unwrap_or_default();
            let u = Usage::now();
            let (was, d_user) = (self.usage, u.user - self.usage.user);
            self.usage = u;
            eprintln!(
                "mmat: {what}: {:.1} s (peak {peak}; user {d_user:.1} s, sys {:.1} s, {} minor faults)",
                d.as_secs_f64(),
                u.sys - was.sys,
                u.faults - was.faults
            );
        }
    }
}

/// Hands the memory malloc holds free back to the system. glibc keeps
/// what a thread frees in its arena for the next allocation, and each phase
/// frees blocks of sizes the next does not ask for: on napi the process
/// held 1.5 GB with 0.85 GB in use (`MMAT_TIMES` against a count of the
/// allocations). Trimmed after the scan, after the tables and after each
/// bucket of seeds, it peaked at 1.0 GB, at the same speed; cutting the
/// mmap threshold instead held 1.26 GB and took 15% longer (jobs 450707,
/// 451852, 454969).
fn trim() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    // SAFETY: malloc_trim only releases free memory
    unsafe {
        libc::malloc_trim(0);
    }
}

/// A thread hands its seeds of a bucket to the store this many at a time
/// (16 kB: each thread has a block for each of up to 512 buckets).
const FLUSH: usize = 1 << 10;
/// Groups of contigs of each genome for the buckets of seeds.
const GROUPS: usize = 16;

/// The counts from one part of the merge.
#[derive(Default)]
struct Part {
    index_a: IndexCounts,
    index_b: IndexCounts,
    counts: SeedCounts,
    /// time reading the 40-mers, sorting, merging and saving
    spent: [Duration; 4],
}

/// Up to `n` runs of contigs of about equal length.
fn contig_groups(contigs: &[Contig], n: usize) -> Vec<Range<usize>> {
    let total: u64 = contigs.iter().map(|c| c.len).sum();
    let mut out = Vec::new();
    let (mut from, mut size) = (0, 0);
    for (i, c) in contigs.iter().enumerate() {
        size += c.len;
        if size * n as u64 >= total.max(1) {
            out.push(from..i + 1);
            (from, size) = (i + 1, 0);
        }
    }
    if from < contigs.len() || out.is_empty() {
        out.push(from..contigs.len());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contig_groups_cover_everything_once() {
        let c: Vec<Contig> = [5u64, 5, 90, 1, 1].iter().map(|&len| Contig { seq: 0, start: 0, len }).collect();
        let r = contig_groups(&c, 4);
        assert_eq!(r.first().unwrap().start, 0);
        assert_eq!(r.last().unwrap().end, 5);
        assert!(r.windows(2).all(|w| w[0].end == w[1].start));
    }
}
