//! Genome alignment as [FastGA](https://github.com/thegenemyers/FASTGA)
//! 1.5.1 (or 1.2) makes it.
//!
//! [`align`] writes FastGA's PAF, with or without CIGARs (`-pafx`, `-pafm`,
//! `-paf`) and `cs:Z:` difference strings (`-pafs`, `-pafS`), and [`align_psl`]
//! its PSL (`-psl`): the same lines once sorted (FastGA's order depends on its
//! threads, FG-12; mmat's is FastGA's at one thread). [`align_each`] hands over
//! the same alignments, in the same order, as [`GenomeAlignment`]s; [`align_sam`]
//! (and `align_cram`) writes them as SAM (or CRAM) records; [`counts`] gives the
//! numbers FastGA's `-v` prints. FastGA builds an index of each genome on disk
//! (GIXmake); mmat builds the same index in 4,096 parts by first 6 bases, kept
//! in memory up to a limit (`--memory`) and beyond it in temp files, and sorts
//! and merges a part at a time.

mod chain;
mod contig;
mod dedup;
mod hits;
mod index;
mod mask;
mod paf;
mod realign;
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
pub use seeds::SeedCounts;
#[cfg(feature = "cram")]
pub use to_sam::align_cram;
pub use to_sam::align_sam;

use crate::paf::{CigarTag, CsTag};
use crate::{Cigar, Error, Genome, Result, Span, par};
use chain::{ChainParams, Frame, Placed};
use contig::{Contig, contigs};
use index::{Packing, gixmake_ktot, scan_index, table};
use mask::ContigMasks;
use seeds::SelfRaw;
use spec::Spec;
use store::{Block, Store};

/// Which FastGA release [`align`] matches.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum FastgaVersion {
    /// FastGA 1.2: `(12,8)` syncmers under GIXmake 1.2's hash, 40-mers seen
    /// `freq` or more times dropped from each genome's index before merging,
    /// and rounded `dv:f:` values.
    V1_2,
    /// FastGA 1.5.1 (the default): GIXmake 1.5's `TMap` syncmers, all syncmer
    /// 40-mers kept in the index and filtered by `freq` during the adaptive
    /// seed merge, optional soft-masking (`-M` and/or BED interval masks),
    /// and ALNtoPAF 1.5's truncated `dv:f:` and `cs:Z:` tags (`-pafs`/`-pafS`).
    #[default]
    V1_5,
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
    /// more in FastGA 1.5, 1 to 255 in FastGA 1.2).
    pub freq: u32,
    /// A chain of seeds must cover this many bases of both genomes (`-c`).
    pub chain_min: u32,
    /// A seed this many bases past a chain starts a new chain (`-s`).
    pub chain_break: u32,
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
    /// Which FastGA release to match (`FastgaVersion::V1_5` by default).
    pub fastga: FastgaVersion,
    /// Per-genome implicit FASTA lower-case mask flags used by `mmat compat
    /// FastGA` when `#` is given for only one genome.
    #[doc(hidden)]
    pub implicit_mask: [bool; 2],
    /// For testing: a file for a line per hit and per local alignment, as
    /// the instrumented FastGA of `bench/fastga_calls.sh` writes them
    /// (`MMAT_CALLS` in the environment names one for the command).
    pub(crate) calls: Option<PathBuf>,
}

impl Default for AlignOptions {
    fn default() -> AlignOptions {
        AlignOptions {
            freq: 10,
            chain_min: 85,
            chain_break: 1000,
            threads: 0,
            memory: 0,
            temp_dir: None,
            cigar: CigarTag::None,
            cs: CsTag::None,
            soft_mask: false,
            mask_a: Vec::new(),
            mask_b: Vec::new(),
            fastga: FastgaVersion::V1_5,
            implicit_mask: [false, false],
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
        let (ia, ib) = match opts.fastga {
            FastgaVersion::V1_2 => (
                self.index_a.fastga_lines(),
                self.index_b.map(|b| b.fastga_lines()).unwrap_or_default(),
            ),
            FastgaVersion::V1_5 => (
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
    parts: Store<u64>,
}

impl Side {
    /// Scans `g` for its index, keeping `limit` bytes of it in memory.
    fn new(
        g: &Genome,
        threads: usize,
        ver: FastgaVersion,
        implicit_mask: bool,
        bed_masks: &[PathBuf],
        limit: u64,
        dir: &std::path::Path,
    ) -> Result<Side> {
        let contigs = contigs(g);
        let pack = Packing::new(&contigs)
            .filter(|_| contigs.len() < 1 << 28 && contigs.iter().all(|c| c.len < 1 << 32))
            .ok_or_else(|| Error::Invalid("too many contigs (2^28), or one of 4 Gb or more".into()))?;
        let masks = ContigMasks::build(g, &contigs, implicit_mask, bed_masks)?;
        let longest = contigs.iter().map(|c| c.len).max().unwrap_or(0);
        let parts = Store::new("index", index::PARTS, limit, dir);
        scan_index(g, &contigs, pack, threads, ver, &parts)?;
        Ok(Side { contigs, pack, longest, masks, parts })
    }

    /// The index entries of a part, unsorted, into `out`.
    fn part_into(&self, g: &Genome, part: usize, threads: usize, out: &mut Vec<u128>) -> Result<()> {
        index::entries_into(g, &self.contigs, self.pack, self.masks.as_ref(), &self.parts, part, threads, out)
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

/// The counts, and the alignments as `out` asks.
pub(crate) fn run(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, out: Out) -> Result<(Counts, Diag)> {
    match opts.fastga {
        FastgaVersion::V1_2 if !(1..=255).contains(&opts.freq) => {
            return Err(Error::Invalid(format!("the seed frequency cutoff must be 1 to 255, not {}", opts.freq)));
        }
        FastgaVersion::V1_5 if opts.freq == 0 => {
            return Err(Error::Invalid("the seed frequency cutoff must be at least 1, not 0".into()));
        }
        _ => {}
    }
    if b.is_none() && !opts.mask_b.is_empty() {
        return Err(Error::Invalid("mask_b cannot be set when aligning a genome with itself (use mask_a)".into()));
    }
    let ver = opts.fastga;
    let threads = par::resolve(opts.threads);
    let mut clock = Clock::new();
    let bases = a.total_len() + b.map_or(0, |b| b.total_len());
    let pair_bases = a.total_len() + b.unwrap_or(a).total_len();
    let budget = if opts.memory > 0 {
        opts.memory
    } else {
        (pair_bases / 4).max((threads.min(32) as u64).saturating_mul(24 << 20)).max(256 << 20)
    };
    let half = budget / 2;
    let dir = opts.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
    let share = |g: &Genome| (half as u128 * g.total_len() as u128 / bases.max(1) as u128) as u64;
    let imp_a = opts.soft_mask || opts.implicit_mask[0];
    let imp_b = opts.soft_mask || opts.implicit_mask[1];
    let sa = Side::new(a, threads, ver, imp_a, &opts.mask_a, share(a), &dir)?;
    let sb = match b {
        Some(b) => Some(Side::new(b, threads, ver, imp_b, &opts.mask_b, share(b), &dir)?),
        None => None,
    };
    let use_mask = opts.soft_mask || sa.masks.is_some() || sb.as_ref().is_some_and(|s| s.masks.is_some());
    trim();
    clock.lap("index scan");
    let other = sb.as_ref().unwrap_or(&sa);
    let frame = Frame { a_max: sa.longest, b_max: other.longest, a: sa.pack, b: other.pack };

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
    // each thread's seeds on their way to the store, by bucket
    let pending: Vec<Mutex<Vec<Block<Placed>>>> =
        (0..threads).map(|_| Mutex::new((0..2 * nb).map(|_| Block::with_capacity(0)).collect())).collect();

    let mut n = Counts { index_b: sb.as_ref().map(|_| IndexCounts::default()), ..Default::default() };
    let mut diag = Diag { entries_spilled: sa.parts.spilled() + sb.as_ref().map_or(0, |s| s.parts.spilled()), ..Default::default() };
    let entry_bytes = sa.parts.spilled_bytes() + sb.as_ref().map_or(0, |s| s.parts.spilled_bytes());
    // with itself, each thread's counts (one per part cost 0.8 s on any
    // genome: 4,096 parts of 1.5 MB to clear and add up)
    let raws: Vec<Mutex<SelfRaw>> = if sb.is_none() { (0..threads).map(|_| Mutex::new(SelfRaw::new())).collect() } else { Vec::new() };
    // each part on one thread when small enough to keep every thread busy
    // within half the budget, and cooperatively across all threads along
    // 12-mer prefix panels when oversized or repeat-heavy
    let part_lens: Vec<usize> = (0..index::PARTS)
        .map(|p| sa.parts.len(p) + sb.as_ref().map_or(0, |s| s.parts.len(p)))
        .collect();
    let sizes: Vec<(usize, u64)> = part_lens.iter().enumerate().map(|(p, &k)| (p, 16 * k as u64)).collect();
    if clock.on {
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
    let mut big_parts = Vec::new();
    let mut small_sizes = Vec::new();
    for &(p, sz) in &sizes {
        if sz == 0 {
            continue;
        }
        if threads > 1
            && part_lens[p] >= 65_536
            && (sz.saturating_mul(threads as u64) > half || part_lens[p] >= 2_097_152)
        {
            big_parts.push((p, sz));
        } else {
            small_sizes.push((p, sz));
        }
    }
    big_parts.sort_by_key(|&(p, sz)| (std::cmp::Reverse(sz), p));
    let mut spent = [Duration::ZERO; 3];
    if !big_parts.is_empty() {
        let (mut ka, mut kb) = (Vec::new(), Vec::new());
        for (part, _) in big_parts {
            let t = Instant::now();
            sa.part_into(a, part, threads, &mut ka)?;
            if let (Some(s), Some(b)) = (&sb, b) {
                s.part_into(b, part, threads, &mut kb)?;
            } else {
                kb.clear();
            }
            spent[0] += t.elapsed();
            let t = Instant::now();
            let (mut ia, mut ib) = (IndexCounts::default(), IndexCounts::default());
            let ta = table(part, &mut ka, opts.freq, ver, threads, &mut ia);
            let tb = sb.is_some().then(|| table(part, &mut kb, opts.freq, ver, threads, &mut ib));
            n.index_a.add(&ia);
            if let Some(dst) = &mut n.index_b {
                dst.add(&ib);
            }
            spent[1] += t.elapsed();
            let pans = seeds::panels(&ta, threads * 4);
            if !pans.is_empty() {
                let next_r = std::sync::atomic::AtomicUsize::new(0);
                let workers = threads.min(pans.len());
                let sub_out: Mutex<Vec<(SeedCounts, Duration)>> = Mutex::new(Vec::with_capacity(workers));
                let sub_err: Mutex<Option<Error>> = Mutex::new(None);
                std::thread::scope(|sc| {
                    for slot in 0..workers {
                        let (pans, ta, tb, pending, raws, store, sub_out, sub_err, next_r) =
                            (&pans, &ta, &tb, &pending, &raws, &store, &sub_out, &sub_err, &next_r);
                        sc.spawn(move || {
                            let tm = Instant::now();
                            let mut seeds = pending[slot].lock().unwrap();
                            let mut raw_opt = raws.get(slot).map(|m| m.lock().unwrap());
                            let mut lc = SeedCounts::default();
                            let mut failed = None;
                            loop {
                                if sub_err.lock().unwrap().is_some() {
                                    return;
                                }
                                let idx = next_r.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                let Some(rng) = pans.get(idx).cloned() else { break };
                                let mut put = |x: u64, y: u64, len: u32| {
                                    let (comp, s) = frame.place(x, y, len);
                                    let bi = bucket(comp, s);
                                    seeds[bi].push(s);
                                    if seeds[bi].len() >= FLUSH
                                        && let Err(e) = store.put(bi, &mut seeds[bi])
                                    {
                                        failed.get_or_insert(e);
                                    }
                                };
                                if let Some(tb) = tb {
                                    seeds::merge_range(ta, rng, tb, opts.freq, use_mask, ver, &mut lc, &mut put);
                                } else {
                                    seeds::merge_self_range(
                                        ta,
                                        rng,
                                        opts.freq,
                                        use_mask,
                                        ver,
                                        raw_opt.as_deref_mut().unwrap(),
                                        &mut put,
                                    );
                                }
                                if let Some(e) = failed.take() {
                                    sub_err.lock().unwrap().get_or_insert(e);
                                    return;
                                }
                            }
                            sub_out.lock().unwrap().push((lc, tm.elapsed()));
                        });
                    }
                });
                if let Some(e) = sub_err.into_inner().unwrap() {
                    return Err(e);
                }
                for (lc, dur) in sub_out.into_inner().unwrap() {
                    n.seeds.add(&lc);
                    spent[2] += dur;
                }
            }
        }
    }
    if !small_sizes.is_empty() {
        let scratch: Vec<Mutex<(Vec<u128>, Vec<u128>)>> =
            (0..threads.max(1)).map(|_| Mutex::new((Vec::new(), Vec::new()))).collect();
        par::sized(
            threads,
            small_sizes,
            half,
            |slot, part| {
                let mut out = Part::default();
                let mut bufs = scratch[slot].lock().unwrap();
                let (ka, kb) = &mut *bufs;
                let t = Instant::now();
                sa.part_into(a, part, 1, ka)?;
                if let (Some(s), Some(b)) = (&sb, b) {
                    s.part_into(b, part, 1, kb)?;
                } else {
                    kb.clear();
                }
                out.spent[0] = t.elapsed();
                let t = Instant::now();
                let ta = table(part, ka, opts.freq, ver, 1, &mut out.index_a);
                let tb = sb.is_some().then(|| table(part, kb, opts.freq, ver, 1, &mut out.index_b));
                out.spent[1] = t.elapsed();
                let t = Instant::now();
                let mut seeds = pending[slot].lock().unwrap();
                let mut failed = None;
                let mut put = |x: u64, y: u64, len: u32| {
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
                    seeds::merge_range(&ta, 0..ta.len(), tb, opts.freq, use_mask, ver, &mut out.counts, &mut put);
                } else {
                    seeds::merge_self_range(
                        &ta,
                        0..ta.len(),
                        opts.freq,
                        use_mask,
                        ver,
                        &mut raws[slot].lock().unwrap(),
                        &mut put,
                    );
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
    }
    for p in pending {
        for (bi, mut s) in p.into_inner().unwrap().into_iter().enumerate() {
            store.put(bi, &mut s)?;
        }
    }
    store.flush()?;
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
        "tables and merge ({} index entries spilled, {:.2} GB; thread-seconds: 40-mers {:.1}, sort {:.1}, merge {:.1})",
        diag.entries_spilled,
        entry_bytes as f64 / 1e9,
        spent[0].as_secs_f64(),
        spent[1].as_secs_f64(),
        spent[2].as_secs_f64()
    ));
    if selfish {
        n.seeds = raw.counts(threads);
    }
    n.index_a.ktot = gixmake_ktot(&ca, threads);
    if let (Some(ib), Some(cb)) = (&mut n.index_b, &cb) {
        ib.ktot = gixmake_ktot(cb, threads);
    }
    if ver == FastgaVersion::V1_5 {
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
    };
    let spec = Spec::new(hits::ave_corr(), spec::base_freq(a, &ca));
    let (rank_a, rank_b) = (hits::ranks(g.ca), hits::ranks(g.cb));
    let calls_to = opts.calls.clone().or_else(|| std::env::var_os("MMAT_CALLS").map(PathBuf::from));
    let mut calls = match &calls_to {
        Some(f) => Some(std::io::BufWriter::new(std::fs::File::create(f)?)),
        None => None,
    };
    let logging = calls.is_some();
    let mut events = dedup::Events::default();
    let mut found: Vec<hits::Aln> = Vec::new();
    let paths = matches!(out, Out::Psl(_))
        || ((opts.cigar != CigarTag::None || opts.cs != CsTag::None) && !matches!(out, Out::Counts));
    let keep = match out {
        Out::Counts => hits::Keep::Count,
        _ if paths => hits::Keep::Traces,
        _ => hits::Keep::Ends,
    };
    // the searches' lists of traces, which the alignments point into
    let mut lists: Vec<Vec<u8>> = Vec::new();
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
    let spec_mode = selfish || threads > 1;
    let workers: Vec<Mutex<hits::Searcher<'_>>> = (0..threads.max(1))
        .map(|_| {
            let mem = vec![Vec::with_capacity(cap), Vec::with_capacity(cap)];
            Mutex::new(hits::Searcher::new(&g, &spec, keep, logging, spec_mode).with_spare(mem))
        })
        .collect();
    let mut rem_buckets: std::collections::VecDeque<(usize, u64)> = {
        let mut v: Vec<(usize, u64)> = (0..2 * nb)
            .filter_map(|bi| {
                let len = store.len(bi);
                (len > 0).then_some((bi, len as u64 * std::mem::size_of::<Placed>() as u64))
            })
            .collect();
        v.sort_by_key(|&(bi, sz)| (std::cmp::Reverse(sz), bi));
        v.into()
    };
    let mut seed_pool: Vec<Vec<Placed>> = Vec::new();
    let mut pool_bytes = 0u64;

    struct HeavyPair {
        b_idx: usize,
        comp: bool,
        actg: u32,
        bctg: u32,
        r: Range<usize>,
    }
    struct PairGroup {
        b_idx: usize,
        comp: bool,
        seeds: u64,
        pairs: Range<usize>,
    }

    while !rem_buckets.is_empty() {
        let wave_t0 = Instant::now();
        let wave_start = wave_t0.duration_since(chains_start).as_secs_f64();
        let mut batch_ids = Vec::new();
        let mut used = 0u64;
        while batch_ids.len() < threads.max(1) {
            let fits = |s: u64| used == 0 || used + s <= budget;
            let pick = match (rem_buckets.front(), rem_buckets.back()) {
                (None, _) => None,
                (Some(&(bi, s)), _) if fits(s) => rem_buckets.pop_front().map(|_| (bi, s)),
                (_, Some(&(bi, s))) if fits(s) => rem_buckets.pop_back().map(|_| (bi, s)),
                _ => None,
            };
            let Some((bi, s)) = pick else { break };
            used += s;
            batch_ids.push((bi, s));
        }
        let k = batch_ids.len();
        // Pop largest recycled capacities first to match descending buckets at the front of `batch_ids`.
        seed_pool.sort_by_key(|v| v.capacity());
        let mut wave_seeds: Vec<Vec<Placed>> = (0..k)
            .map(|_| {
                if let Some(v) = seed_pool.pop() {
                    pool_bytes = pool_bytes.saturating_sub((v.capacity() * std::mem::size_of::<Placed>()) as u64);
                    v
                } else {
                    Vec::new()
                }
            })
            .collect();
        let total_bytes: u64 = batch_ids.iter().map(|x| x.1).sum::<u64>().max(1);
        let free_threads = threads.saturating_sub(k);
        let shares: Vec<usize> = batch_ids
            .iter()
            .map(|&(_, sz)| 1 + ((free_threads as u128 * sz as u128) / total_bytes as u128) as usize)
            .collect();
        let mut wave_pairs: Vec<Vec<Range<usize>>> = (0..k).map(|_| Vec::new()).collect();
        let mut take_s = vec![0.0f64; k];
        let mut sort_s = vec![0.0f64; k];
        let load_err: Mutex<Option<Error>> = Mutex::new(None);
        std::thread::scope(|sc| {
            for (((&(bi, _), &th), s), (ps, (ts, ss))) in batch_ids
                .iter()
                .zip(&shares)
                .zip(&mut wave_seeds)
                .zip(wave_pairs.iter_mut().zip(take_s.iter_mut().zip(sort_s.iter_mut())))
            {
                let (store, rank_a, rank_b, load_err) = (&store, &rank_a, &rank_b, &load_err);
                sc.spawn(move || {
                    let t0 = Instant::now();
                    if let Err(e) = store.take_into(bi, s) {
                        load_err.lock().unwrap().get_or_insert(e);
                        return;
                    }
                    let td = t0.elapsed();
                    *ts = td.as_secs_f64();
                    par::sort_unstable(s, th.max(1));
                    *ss = (t0.elapsed() - td).as_secs_f64();
                    let mut prs = chain::pairs(s);
                    prs.sort_by_key(|r| {
                        let x = s[r.start];
                        (rank_a[chain::a_ctg(x) as usize], rank_b[chain::b_ctg(x) as usize])
                    });
                    *ps = prs;
                });
            }
        });
        if let Some(e) = load_err.into_inner().unwrap() {
            return Err(e);
        }

        let wave_nseeds: usize = wave_seeds.iter().map(|s| s.len()).sum();
        let total_pairs: usize = wave_pairs.iter().map(|v| v.len()).sum();
        let split_min = (wave_nseeds / threads.max(1)).max(32_768);
        let mut actg_runs = 0usize;
        for (b_idx, prs) in wave_pairs.iter().enumerate() {
            let s = &wave_seeds[b_idx];
            let mut prev_a = u32::MAX;
            for r in prs {
                if r.len() >= split_min {
                    continue;
                }
                let a_id = chain::a_ctg(s[r.start]);
                if a_id != prev_a {
                    actg_runs += 1;
                    prev_a = a_id;
                }
            }
        }
        let max_group_pairs = if threads <= 1 || actg_runs >= threads * 3 {
            usize::MAX
        } else {
            (total_pairs / (threads * 4).max(1)).clamp(1, 32)
        };
        let mut heavy = Vec::new();
        let mut flat_norm: Vec<Range<usize>> = Vec::new();
        let mut groups = Vec::new();
        for (b_idx, (&(bi, _), prs)) in batch_ids.iter().zip(&wave_pairs).enumerate() {
            let comp = bi >= nb;
            let s = &wave_seeds[b_idx];
            let mut g_start = flat_norm.len();
            let mut g_actg = u32::MAX;
            let mut g_seeds = 0u64;
            for r in prs {
                let x = s[r.start];
                let (actg, bctg) = (chain::a_ctg(x), chain::b_ctg(x));
                if threads > 1 && r.len() >= split_min {
                    heavy.push(HeavyPair { b_idx, comp, actg, bctg, r: r.clone() });
                    continue;
                }
                if flat_norm.len() > g_start && (actg != g_actg || flat_norm.len() - g_start >= max_group_pairs) {
                    groups.push(PairGroup { b_idx, comp, seeds: g_seeds, pairs: g_start..flat_norm.len() });
                    g_start = flat_norm.len();
                    g_seeds = 0;
                }
                g_actg = actg;
                g_seeds += r.len() as u64;
                flat_norm.push(r.clone());
            }
            if flat_norm.len() > g_start {
                groups.push(PairGroup { b_idx, comp, seeds: g_seeds, pairs: g_start..flat_norm.len() });
            }
        }
        if threads > 1 {
            heavy.sort_by_key(|h| std::cmp::Reverse(h.r.len()));
            groups.sort_by_key(|g| std::cmp::Reverse(g.seeds));
        }

        let mut busy_align = 0.0f64;
        let pair_times_mu = Mutex::new(Vec::new());
        let sub_cap = threads.max(1);
        for sub in heavy.chunks(sub_cap) {
            let built: Mutex<Vec<(usize, hits::SplitPair<'_>, Instant, u64)>> = Mutex::new(Vec::new());
            let sub_busy = Mutex::new(0.0f64);
            std::thread::scope(|sc| {
                for (slot, hp) in sub.iter().enumerate() {
                    let (workers, wave_seeds, g, built, pair_times_mu, sub_busy) =
                        (&workers, &wave_seeds, &g, &built, &pair_times_mu, &sub_busy);
                    sc.spawn(move || {
                        let pt0 = Instant::now();
                        let s_slice = &wave_seeds[hp.b_idx][hp.r.clone()];
                        let mut w = workers[slot].lock().unwrap();
                        let sp = hits::SplitPair::try_new(g, hp.actg, hp.bctg, hp.comp, s_slice, &p, threads * 8, || {
                            let mut bufs = w.take_spare();
                            (bufs.pop().unwrap_or_default(), bufs.pop().unwrap_or_default())
                        });
                        match sp {
                            Some(sp) => built.lock().unwrap().push((slot, sp, pt0, s_slice.len() as u64)),
                            None => {
                                let before = (w.hits, w.steps, w.kept);
                                w.pair(hp.actg, hp.bctg, hp.comp, s_slice, &p);
                                let el = pt0.elapsed().as_secs_f64();
                                *sub_busy.lock().unwrap() += el;
                                if timing {
                                    pair_times_mu.lock().unwrap().push(PairTime {
                                        secs: el,
                                        actg: hp.actg,
                                        bctg: hp.bctg,
                                        comp: hp.comp,
                                        seeds: s_slice.len() as u64,
                                        hits: w.hits - before.0,
                                        steps: w.steps - before.1,
                                        kept: w.kept - before.2,
                                    });
                                }
                            }
                        }
                    });
                }
            });
            busy_align += *sub_busy.lock().unwrap();
            let mut active = built.into_inner().unwrap();
            active.sort_by_key(|x| x.0);
            if !active.is_empty() {
                let mut flat_tasks = Vec::new();
                for (si, (_, sp, _, _)) in active.iter().enumerate() {
                    for (slot, tr) in sp.tasks() {
                        flat_tasks.push((si, *slot, tr.clone()));
                    }
                }
                let next_t = std::sync::atomic::AtomicUsize::new(0);
                let chunk_busy = Mutex::new(0.0f64);
                std::thread::scope(|sc| {
                    for w_mu in workers.iter().take(threads.min(flat_tasks.len())) {
                        let (active, flat_tasks, next_t, g, spec, chunk_busy) =
                            (&active, &flat_tasks, &next_t, &g, &spec, &chunk_busy);
                        sc.spawn(move || {
                            let tt0 = Instant::now();
                            let mut w = w_mu.lock().unwrap();
                            loop {
                                let idx = next_t.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                let Some((si, slot, tr)) = flat_tasks.get(idx).cloned() else { break };
                                active[si].1.run_chunk(w.work_mut(), g, spec, slot, tr, logging);
                            }
                            *chunk_busy.lock().unwrap() += tt0.elapsed().as_secs_f64();
                        });
                    }
                });
                let fin_busy = Mutex::new(0.0f64);
                std::thread::scope(|sc| {
                    for (slot, sp, pt0, n_s) in active {
                        let (workers, g, spec, pair_times_mu, fin_busy) =
                            (&workers, &g, &spec, &pair_times_mu, &fin_busy);
                        sc.spawn(move || {
                            let ft0 = Instant::now();
                            let mut w = workers[slot].lock().unwrap();
                            let (actg, bctg, comp) = (sp.actg, sp.bctg, sp.comp);
                            let before = (w.hits, w.steps, w.kept);
                            let (ba, bb) = sp.finish(&mut w, g, spec, logging);
                            w.put_spare(ba, bb);
                            *fin_busy.lock().unwrap() += ft0.elapsed().as_secs_f64();
                            if timing {
                                pair_times_mu.lock().unwrap().push(PairTime {
                                    secs: pt0.elapsed().as_secs_f64(),
                                    actg,
                                    bctg,
                                    comp,
                                    seeds: n_s,
                                    hits: w.hits - before.0,
                                    steps: w.steps - before.1,
                                    kept: w.kept - before.2,
                                });
                            }
                        });
                    }
                });
                busy_align += *chunk_busy.lock().unwrap() + *fin_busy.lock().unwrap();
            }
        }

        if !groups.is_empty() {
            if threads <= 1 {
                let tt0 = Instant::now();
                let mut w = workers[0].lock().unwrap();
                let mut cur_b = usize::MAX;
                for grp in &groups {
                    if !spec_mode && grp.b_idx != cur_b {
                        cur_b = grp.b_idx;
                        w.reset_bucket();
                    }
                    let s = &wave_seeds[grp.b_idx];
                    for r in &flat_norm[grp.pairs.clone()] {
                        let x = s[r.start];
                        let (actg, bctg) = (chain::a_ctg(x), chain::b_ctg(x));
                        let before = (w.hits, w.steps, w.kept);
                        let t = timing.then(Instant::now);
                        w.pair(actg, bctg, grp.comp, &s[r.clone()], &p);
                        if let Some(t) = t {
                            pair_times_mu.lock().unwrap().push(PairTime {
                                secs: t.elapsed().as_secs_f64(),
                                actg,
                                bctg,
                                comp: grp.comp,
                                seeds: r.len() as u64,
                                hits: w.hits - before.0,
                                steps: w.steps - before.1,
                                kept: w.kept - before.2,
                            });
                        }
                    }
                }
                busy_align += tt0.elapsed().as_secs_f64();
            } else {
                let next_g = std::sync::atomic::AtomicUsize::new(0);
                let grp_busy = Mutex::new(0.0f64);
                std::thread::scope(|sc| {
                    for w_mu in workers.iter().take(threads.min(groups.len())) {
                        let (groups, flat_norm, wave_seeds, next_g, grp_busy, pair_times_mu) =
                            (&groups, &flat_norm, &wave_seeds, &next_g, &grp_busy, &pair_times_mu);
                        sc.spawn(move || {
                            let tt0 = Instant::now();
                            let mut w = w_mu.lock().unwrap();
                            let mut local_pt = Vec::new();
                            loop {
                                let gi = next_g.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                let Some(grp) = groups.get(gi) else { break };
                                let s = &wave_seeds[grp.b_idx];
                                for r in &flat_norm[grp.pairs.clone()] {
                                    let x = s[r.start];
                                    let (actg, bctg) = (chain::a_ctg(x), chain::b_ctg(x));
                                    let before = (w.hits, w.steps, w.kept);
                                    let t = timing.then(Instant::now);
                                    w.pair(actg, bctg, grp.comp, &s[r.clone()], &p);
                                    if let Some(t) = t {
                                        local_pt.push(PairTime {
                                            secs: t.elapsed().as_secs_f64(),
                                            actg,
                                            bctg,
                                            comp: grp.comp,
                                            seeds: r.len() as u64,
                                            hits: w.hits - before.0,
                                            steps: w.steps - before.1,
                                            kept: w.kept - before.2,
                                        });
                                    }
                                }
                            }
                            *grp_busy.lock().unwrap() += tt0.elapsed().as_secs_f64();
                            if !local_pt.is_empty() {
                                pair_times_mu.lock().unwrap().extend(local_pt);
                            }
                        });
                    }
                });
                busy_align += *grp_busy.lock().unwrap();
            }
        }

        let mut wave_unpacked = 0u64;
        for w_mu in &workers {
            let mut w = w_mu.lock().unwrap();
            outs.append(&mut w.pairs);
            take_alns(&mut found, &mut lists, &mut w);
            n.hits += std::mem::take(&mut w.hits);
            n.alignments += std::mem::take(&mut w.kept);
            n.non_redundant += std::mem::take(&mut w.live);
            n.non_redundant_bases += std::mem::take(&mut w.cover);
            let _ = std::mem::take(&mut w.steps);
            wave_unpacked += std::mem::take(&mut w.unpacked);
            events.add(&std::mem::take(&mut w.events));
            if let (Some(f), Some(log)) = (&mut calls, &mut w.log)
                && !log.is_empty()
            {
                f.write_all(log)?;
                log.clear();
            }
        }
        if timing {
            pair_times.extend(pair_times_mu.into_inner().unwrap());
            let wave_nseeds: usize = wave_seeds.iter().map(|s| s.len()).sum();
            for (j, &(bi, _)) in batch_ids.iter().enumerate() {
                let ns = wave_seeds[j].len();
                let frac = if wave_nseeds > 0 { ns as f64 / wave_nseeds as f64 } else { 1.0 / k as f64 };
                buckets.push(BucketTime {
                    unpacked: if j == 0 { wave_unpacked } else { 0 },
                    bucket: bi,
                    seeds: ns as u64,
                    pairs: wave_pairs[j].len(),
                    take: take_s[j],
                    sort: sort_s[j],
                    secs: take_s[j] + sort_s[j] * shares[j] as f64 + busy_align * frac,
                    start: wave_start,
                });
            }
        }
        if !rem_buckets.is_empty() {
            let max_keep_bytes = rem_buckets.front().map_or(0, |&(_, sz)| (sz * 2).max(16 << 20));
            let pool_limit = half.max(max_keep_bytes);
            wave_seeds.sort_by_key(|v| std::cmp::Reverse(v.capacity()));
            let mut dropped_big = false;
            for mut s in wave_seeds {
                s.clear();
                let cap_bytes = (s.capacity() * std::mem::size_of::<Placed>()) as u64;
                if cap_bytes > 0
                    && cap_bytes <= max_keep_bytes
                    && seed_pool.len() < threads
                    && pool_bytes + cap_bytes <= pool_limit
                {
                    pool_bytes += cap_bytes;
                    seed_pool.push(s);
                } else if cap_bytes >= (16 << 20) {
                    dropped_big = true;
                }
            }
            if dropped_big {
                trim();
            }
        }
    }
    drop(workers);
    drop(seed_pool);
    if timing {
        report_chain_times(&mut buckets, &mut pair_times, chains_start.elapsed().as_secs_f64(), threads);
    }
    // Replay any speculative pairs that needed preceding path/buffer state in
    // FastGA's exact order: per (strand, A group) for self-alignment, or per
    // bucket for pairwise multi-threaded alignment.
    let mut again = 0;
    if spec_mode && outs.iter().any(|x| x.again.is_some()) {
        let t = Instant::now();
        let stream_key = |x: &hits::PairOut| -> usize {
            let ga = group_a[x.actg as usize] as usize;
            if selfish {
                (x.comp as usize) * na + ga
            } else {
                ga * nbg + group_b[x.bctg as usize] as usize + if x.comp { nb } else { 0 }
            }
        };
        par::sort_by_key(
            &mut outs,
            threads,
            |x| (stream_key(x), rank_a[x.actg as usize], rank_b[x.bctg as usize]),
        );
        let mut streams: Vec<Mutex<Vec<hits::PairOut>>> = Vec::new();
        let mut sizes: Vec<(usize, u64)> = Vec::new();
        let mut cur_vec = Vec::new();
        let mut cur_cost = 0u64;
        let mut at = None;
        for x in outs {
            let key = stream_key(&x);
            if at != Some(key) {
                if cur_cost > 0 {
                    let idx = streams.len();
                    streams.push(Mutex::new(std::mem::take(&mut cur_vec)));
                    sizes.push((idx, cur_cost));
                } else {
                    cur_vec.clear();
                }
                at = Some(key);
                cur_cost = 0;
            }
            cur_cost += x.again.as_ref().map_or(0, |s| s.len() as u64);
            cur_vec.push(x);
        }
        if cur_cost > 0 {
            let idx = streams.len();
            streams.push(Mutex::new(cur_vec));
            sizes.push((idx, cur_cost));
        }
        par::sized(
            threads,
            sizes,
            u64::MAX,
            |_, i| {
                let stream = std::mem::take(&mut *streams[i].lock().unwrap());
                Ok(hits::settle(&g, &spec, keep, logging, stream, &p))
            },
            |(mut w, k): (hits::Searcher, usize)| {
                if selfish {
                    again += k;
                }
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
        if timing && selfish {
            eprintln!("mmat: chains: {again} pairs searched again in FastGA's order: {:.1} s", t.elapsed().as_secs_f64());
        }
    } else {
        drop(outs);
    }
    if let Some(mut f) = calls {
        f.flush()?;
    }
    trim();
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
    par::sort_by_key(&mut found, threads, |x| (x.actg, x.abpos, x.bctg, x.comp));
    let cbs = cb.as_deref().unwrap_or(&ca);
    let found_paths = realign::Paths::new(a, &ca, g.b, cbs, &lists);
    match out {
        Out::Counts => {}
        Out::Paf(out) if paths => {
            let sa = paf::Side::new(a, &ca);
            let sb = cb.as_ref().map(|cb| paf::Side::new(g.b, cb));
            let sb = sb.as_ref().unwrap_or(&sa);
            let (tag, cs) = (opts.cigar, opts.cs);
            let misses = with_paths(&found, threads, |w, x, buf: &mut Vec<u8>| {
                let diffs = found_paths.find(w, x).map_err(|e| no_path(x, e))?;
                let mut c = found_paths.cigar(w, x).map_err(|e| no_path(x, e))?;
                if x.comp {
                    c.reverse();
                }
                let (mut qb, mut tb) = (std::mem::take(&mut w.q_buf), std::mem::take(&mut w.t_buf));
                paf::line_path(buf, &sa, sb, x, diffs, &c, tag, cs, ver, &mut qb, &mut tb);
                (w.q_buf, w.t_buf) = (qb, tb);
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
                let diffs = found_paths.find(w, x).map_err(|e| no_path(x, e))?;
                paf::psl(buf, &sa, sb, x, &w.re.path, diffs);
                Ok(())
            }, |buf: Vec<u8>| Ok(out.write_all(&buf)?))?;
            diag.path_misses = misses;
            clock.lap(&format!("PSL ({} lines, {misses} read past what is known)", found.len()));
        }
        Out::Each(each) if paths => {
            let misses = with_paths(&found, threads, |w, x, v: &mut Vec<GenomeAlignment>| {
                let diffs = found_paths.find(w, x).map_err(|e| no_path(x, e))?;
                let mut c = found_paths.cigar(w, x).map_err(|e| no_path(x, e))?;
                if x.comp {
                    c.reverse();
                }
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
            if threads <= 1 || found.len() < 16_384 {
                let mut buf = Vec::with_capacity(1 << 20);
                for x in &found {
                    paf::line(&mut buf, &sa, sb, x, ver);
                    if buf.len() >= 1 << 20 {
                        out.write_all(&buf)?;
                        buf.clear();
                    }
                }
                out.write_all(&buf)?;
            } else {
                const CHUNK: usize = 4096;
                par::ordered_window(
                    threads,
                    8,
                    (0..found.len().div_ceil(CHUNK)).map(|i| i * CHUNK..((i + 1) * CHUNK).min(found.len())),
                    || (),
                    |(), r| {
                        let mut buf = Vec::with_capacity(r.len() * 96);
                        for x in &found[r] {
                            paf::line(&mut buf, &sa, sb, x, ver);
                        }
                        Ok(buf)
                    },
                    |buf| {
                        out.write_all(&buf)?;
                        Ok(true)
                    },
                )?;
            }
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
fn take_alns(found: &mut Vec<hits::Aln>, lists: &mut Vec<Vec<u8>>, w: &mut hits::Searcher) {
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
    par::ordered_window(
        threads,
        8,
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
    /// time reading the 40-mers, sorting and merging
    spent: [Duration; 3],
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
