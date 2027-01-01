//! Searching a genome for sequences as blastn does.
//!
//! [`search`] finds what blastn finds with `-task dc-megablast` (the
//! default here), `-task megablast` (blastn's default), `-task blastn` or
//! `-task blastn-short` ([`Task`]), with the same scores and e-values,
//! without a database: the queries are indexed (their words, both
//! strands, DUST-masked where the task masks) and the genome streams past
//! on all threads in pieces of 1 Mb. Seeds, the one- and two-hit tests,
//! the ungapped and gapped X-drop extensions (megablast's greedy one too),
//! the clean-up of overlapping alignments and the Karlin–Altschul
//! statistics are ported from BLAST+ (public domain), so the alignments
//! and numbers are BLAST's.
//!
//! Each query is searched as if it were alone: its hits are blastn's with
//! that one query. blastn searches a file's queries in batches, joined end
//! to end, and a query's hits can depend on the queries next to it in its
//! batch (a seed near one query's end can pair with one near the next
//! query's start, an approximate extension reads on into the next query,
//! and megablast's word size and blastn-short's X-drop are chosen for the
//! batch); [`SearchOptions::one_batch`] searches them that way, as one
//! batch.
//!
//! ```
//! use mmat::Genome;
//! use mmat::search::{SearchOptions, search};
//!
//! // a 300-base query, and a genome holding a copy with a few changes
//! let mut x = 0x2545_f491_4f6c_dd1du64;
//! let mut rand = |n: usize| -> String {
//!     (0..n).map(|_| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x % 4) as usize] as char }).collect()
//! };
//! let q = rand(300);
//! let mut copy = q.clone().into_bytes();
//! copy[100] = if copy[100] == b'A' { b'C' } else { b'A' };
//! copy.remove(200);
//! let g = format!("{}{}{}", rand(5000), String::from_utf8(copy).unwrap(), rand(5000));
//!
//! let queries = Genome::from_seqs([("q", q.as_str())]);
//! let genome = Genome::from_seqs([("chr1", g.as_str())]);
//! let mut found = Vec::new();
//! search(&queries, &genome, &SearchOptions::default(), |_, hits| {
//!     found.extend(hits);
//!     Ok(())
//! })?;
//! let best = &found[0];
//! assert_eq!((best.aln.target.start, best.aln.target.end), (5000, 5299));
//! assert!(best.evalue < 1e-100);
//! # Ok::<(), mmat::Error>(())
//! ```

mod align;
mod dust;
mod engine;
mod greedy;
mod index;
mod lookup;
mod score;
mod stats;

pub use index::{Index, IndexOptions};

use std::f64::consts::LN_2;

use crate::{Alignment, Error, Genome, Hit, Result, Span, par};
use engine::{BoxIndex, Chunk, Found, Hsp, Init, Worker, subject_chunks};
use lookup::{Lookup, Word};
use score::{SENTINEL, Scoring};
use stats::Karlin;

/// The kind of search: one of blastn's tasks, each with blastn's settings
/// for it. Parse one from blastn's name for it (`"blastn-short"`, and so
/// on) with [`str::parse`]; [`Task::name`] gives the name back.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Task {
    /// `blastn -task dc-megablast`: words of 11 letters out of 18 (the
    /// coding template), two hits on a diagonal within 40 letters, match 2,
    /// mismatch -3, a gap of k letters costs 5 + 2k, DUST.
    DcMegablast,
    /// `blastn -task blastn`: words of 11 letters, one hit enough, match 2,
    /// mismatch -3, a gap of k letters costs 5 + 2k, DUST.
    Blastn,
    /// `blastn -task blastn-short`, for queries of under 50 letters: words
    /// of 7 letters, one hit enough, match 1, mismatch -3, a gap of k
    /// letters costs 5 + 2k, no DUST, and an e-value cut-off of 1000 by
    /// default ([`SearchOptions::for_task`]).
    BlastnShort,
    /// `blastn -task megablast`, blastn's default, for queries much like
    /// the genome: words of 28 letters (looked up 12, 11 or 8 at a time,
    /// by how many query letters there are, every 17, 18 or 21 genome
    /// letters, as BLAST's megablast lookup table does), one hit enough,
    /// ungapped extensions stopped by the ungapped cutoff (blastn leaves
    /// their X-drop at 0, which BLAST takes to mean the cutoff), match 1,
    /// mismatch -2, BLAST's greedy gapped extension with a gap
    /// letter costing 2.5 (gap costs 0 and 0; X-drops of 25 bits, then
    /// 100), every alignment rescored for ambiguity codes, DUST.
    Megablast,
}

impl Task {
    /// Every task, in the order blastn's help lists them.
    pub const ALL: [Task; 4] = [Task::Blastn, Task::BlastnShort, Task::DcMegablast, Task::Megablast];

    /// blastn's name for the task (`-task NAME`).
    pub fn name(self) -> &'static str {
        match self {
            Task::DcMegablast => "dc-megablast",
            Task::Blastn => "blastn",
            Task::BlastnShort => "blastn-short",
            Task::Megablast => "megablast",
        }
    }

    /// blastn's settings for the task.
    pub(crate) fn spec(self) -> Spec {
        // what blastn's tasks share: an ungapped X-drop of 20 bits, a gap
        // trigger of 27 bits, a final gapped X-drop of 100 bits
        let base = Spec {
            template: None,
            word: 11,
            window: 0,
            reward: 2,
            penalty: -3,
            gap_open: 5,
            gap_extend: 2,
            x_ungapped: 20.0,
            x_gapped: 30.0,
            x_final: 100.0,
            gap_trigger: 27.0,
            min_diag_sep: 50,
            approx_ungapped: true,
            dust: true,
            evalue: 10.0,
            greedy: false,
        };
        match self {
            // BLAST computes dc-megablast's ungapped extensions four letters
            // at a time first too (word length 18): mmat 0.4.0 did not, and
            // found 3 alignments of 200 long queries that blastn misses
            Task::DcMegablast => Spec {
                template: Some(lookup::TEMPLATE_11_18_CODING),
                word: 18,
                window: 40,
                min_diag_sep: 6,
                ..base
            },
            Task::Blastn => base,
            Task::BlastnShort => Spec { word: 7, reward: 1, dust: false, evalue: 1000.0, ..base },
            Task::Megablast => Spec {
                word: 28,
                reward: 1,
                penalty: -2,
                gap_open: 0,
                gap_extend: 0,
                // blastn leaves megablast's ungapped X-drop at 0, which
                // BLAST takes as the ungapped cutoff
                x_ungapped: 0.0,
                x_gapped: 25.0,
                min_diag_sep: 6,
                greedy: true,
                ..base
            },
        }
    }
}

impl std::fmt::Display for Task {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

impl std::str::FromStr for Task {
    type Err = Error;

    /// A task from blastn's name for it, in any case.
    fn from_str(s: &str) -> Result<Task> {
        let names: Vec<&str> = Task::ALL.iter().map(|t| t.name()).collect();
        Task::ALL
            .into_iter()
            .find(|t| t.name().eq_ignore_ascii_case(s))
            .ok_or_else(|| Error::invalid(format!("unknown task '{s}': blastn's tasks here are {}", names.join(", "))))
    }
}

/// What blastn sets for a task, as the search uses it: the seed, the
/// scores, the X-drops (in bits) and the statistics follow from these.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Spec {
    /// a discontiguous template, or contiguous words of `word` letters
    pub template: Option<&'static str>,
    /// letters a seed spans
    pub word: usize,
    /// two hits on a diagonal within this many letters start an
    /// extension; with 0, one hit does
    pub window: u32,
    pub reward: i32,
    pub penalty: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// X-drops: ungapped (0: the ungapped cutoff, as BLAST takes it),
    /// preliminary gapped, and the traceback's
    pub x_ungapped: f64,
    pub x_gapped: f64,
    pub x_final: f64,
    /// ungapped score (bits) that sends a seed on to gapped extension
    pub gap_trigger: f64,
    /// `-min_diag_separation`: 6 for the megablast tasks, 50 otherwise
    pub min_diag_sep: i64,
    /// ungapped extensions first scored four letters at a time and redone
    /// exactly only if that comes near the cut-off, as BLAST does for
    /// words of 11 letters or more
    pub approx_ungapped: bool,
    /// the defaults of [`SearchOptions::dust`] and [`SearchOptions::evalue`]
    pub dust: bool,
    pub evalue: f64,
    /// BLAST's greedy gapped extension (megablast's; gap costs 0 and 0)
    /// rather than dynamic programming, and every alignment rescored
    pub greedy: bool,
}

/// Options for [`search`] and [`place`]; the defaults are blastn's for
/// dc-megablast, and [`SearchOptions::for_task`] gives those of another
/// task. Start from them and set what differs (more settings may come,
/// so the struct cannot be written out in full):
///
/// ```
/// use mmat::search::{SearchOptions, Task};
///
/// let mut opts = SearchOptions::for_task(Task::Blastn);
/// opts.evalue = 1e-10;
/// opts.threads = 8;
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct SearchOptions {
    /// The task.
    pub task: Task,
    /// Report hits with e-values up to this (blastn `-evalue`, default 10;
    /// 1000 for blastn-short).
    pub evalue: f64,
    /// Report hits in at most this many genome sequences per query, the
    /// best first (blastn `-max_target_seqs`, default 500).
    pub max_target_seqs: usize,
    /// Mask low-complexity stretches of the queries for seeding (blastn
    /// `-dust yes`, the default but for blastn-short: level 20, window 64,
    /// linker 1).
    pub dust: bool,
    /// Threads; 0 means [`default_threads`](crate::default_threads).
    pub threads: usize,
    /// For [`place`]: how many of a query's best preliminary alignments
    /// are redone with traceback (and a quarter as many of its best loci).
    pub candidates: usize,
    /// Search all queries as one batch, joined end to end as blastn joins
    /// a batch's, so that a query's hits can depend on the queries next to
    /// it: blastn's output for the whole file when blastn makes one batch
    /// of it. Default false: each query as if alone (blastn with that one
    /// query).
    pub one_batch: bool,
    /// Query letters searched together (default
    /// [`SearchOptions::DEFAULT_BATCH_LETTERS`]): the queries are taken in
    /// batches of at most this many letters (a longer query on its own), the
    /// genome scanned once per batch, so that memory is bounded however
    /// many queries there are. Each query is searched as if alone, so the
    /// output is the same at any size; with `one_batch` all the queries are
    /// one batch.
    pub batch_letters: u64,
}

impl SearchOptions {
    /// [`SearchOptions::batch_letters`]' default.
    pub const DEFAULT_BATCH_LETTERS: u64 = 2_000_000;

    /// blastn's defaults for `task`: its e-value cut-off and DUST setting.
    pub fn for_task(task: Task) -> SearchOptions {
        let spec = task.spec();
        SearchOptions { task, evalue: spec.evalue, max_target_seqs: 500, dust: spec.dust, threads: 0, candidates: 64, one_batch: false, batch_letters: SearchOptions::DEFAULT_BATCH_LETTERS }
    }
}

impl Default for SearchOptions {
    /// [`SearchOptions::for_task`] for dc-megablast.
    fn default() -> Self {
        SearchOptions::for_task(Task::DcMegablast)
    }
}

/// One strand of one query, as the search sees it.
pub(crate) struct Ctx {
    /// where it starts in [`Prep::seq`], and its length
    pub start: usize,
    pub len: usize,
    pub query: usize,
    pub minus: bool,
    /// gapped score an alignment needs to be kept
    pub cutoff: i32,
    /// ungapped score a seed's extension needs to go on to gapped
    /// extension (the gap trigger), and its X-drop
    pub ungapped_cutoff: i32,
    pub ungapped_x: i32,
    /// the approximate ungapped score below which a seed is dropped without
    /// an exact extension (`reduced_nucl_cutoff_score`, 0.8 of the cut-off)
    pub reduced_cutoff: i32,
    /// effective search space, for e-values (exact: BLAST's 64 bits wrap
    /// for long queries against big databases)
    pub searchsp: i128,
    /// gapped λ and K, for e-values and bit scores (the same for every
    /// strand but with blastn-short, whose gap costs BLAST has no table
    /// for, so it uses each strand's ungapped values)
    pub kbp: Karlin,
    /// gapped X-drop of the preliminary and traceback stages, from the
    /// smallest gapped λ of the batch's strands (the query's two, or with
    /// [`SearchOptions::one_batch`] every query's)
    pub gap_x: i32,
    pub gap_x_final: i32,
}

/// Everything the threads share: the query strands, their words, and the
/// parameters.
pub(crate) struct Prep {
    /// every query strand in blastn's letters, each after a sentinel, and
    /// unless [`SearchOptions::one_batch`] more sentinels between queries
    /// ([`query_gap`]), so that no pair of words spans two queries
    pub seq: Vec<u8>,
    /// `seq` backwards, for extensions to the left
    pub rev: Vec<u8>,
    pub ctx: Vec<Ctx>,
    /// each context's start, for [`Prep::ctx_of`]'s search (each of
    /// blastn-short's word hits makes one, and [`Ctx`]s are large)
    starts: Vec<usize>,
    /// the queries' words, by the first `lookup.word.len` letters of each
    /// (all of a discontiguous word); empty for megablast, whose
    /// [`Prep::strides`] hold theirs
    pub lookup: Lookup,
    /// letters a seed spans: those after the lookup's must match exactly
    pub word_len: usize,
    pub scoring: Scoring,
    /// two-hit window; 0: one hit is enough
    pub window: u32,
    /// ungapped extensions scored four letters at a time first, with the
    /// scores of each four (`nucl_score_table`)
    pub approx: Option<Box<[i32; 256]>>,
    /// odd scores rounded down to even for e-values (reward 2)
    pub round_down: bool,
    /// the e-value an alignment must reach, after the preliminary stage
    /// as after the traceback (`-evalue`)
    pub max_evalue: f64,
    /// diagonals apart within which one alignment's end can be contained
    /// in another's (`-min_diag_separation`, 6 for megablast tasks)
    pub min_diag_sep: i64,
    /// megablast's seeding, for contiguous words longer than 12 letters:
    /// one [`Stride`] for all queries, or with queries apart one for each
    /// lookup word size among them, `stride_of` giving each query's
    pub strides: Vec<Stride>,
    stride_of: Vec<u8>,
    /// the index in the queries given of the first query here (the
    /// queries are prepared in batches, [`SearchOptions::batch_letters`])
    pub first: usize,
    /// [`SearchOptions::one_batch`]
    one_batch: bool,
    /// the gapped extensions are BLAST's greedy ones ([`Spec::greedy`])
    pub greedy: bool,
    /// genome letters around a piece that its extensions may use
    pub margin: u64,
    /// letters before a piece scanned only to set up the two-hit table, so
    /// that a pair of words across the piece's start is seen as when the
    /// genome is scanned in one go (BLAST's subject pieces overlap by 100
    /// letters, more than a pair spans)
    pub warmup: u64,
    /// diagonals in each thread's two-hit table
    pub diag_size: usize,
}

impl Prep {
    /// Query strand `ci` backwards.
    pub fn strand_rev(&self, ci: usize) -> &[u8] {
        let c = &self.ctx[ci];
        let end = self.rev.len() - c.start;
        &self.rev[end - c.len..end]
    }

    /// The e-value of a score of query strand `ci`. BLAST rounds odd
    /// scores down to even for the e-value only (`round_down`, for match
    /// score 2), not for the bit score.
    pub fn evalue(&self, ci: usize, score: i32) -> f64 {
        let c = &self.ctx[ci];
        c.kbp.evalue(if self.round_down { score & !1 } else { score }, c.searchsp)
    }

    /// The query letters an approximate ungapped extension of strand `ci`
    /// reads, joined as BLAST joins a batch's strands (a sentinel apart,
    /// none at either end), and where they start in [`Prep::seq`]: every
    /// query's with [`SearchOptions::one_batch`], else the query's own two
    /// strands.
    pub fn approx_query(&self, ci: usize) -> (&[u8], usize) {
        if self.one_batch {
            (&self.seq[1..self.seq.len() - 1], 1)
        } else {
            let (plus, minus) = (&self.ctx[ci & !1], &self.ctx[ci | 1]);
            (&self.seq[plus.start..minus.start + minus.len], plus.start)
        }
    }

    /// The megablast [`Stride`] that seeds query strand `ci`.
    #[inline]
    pub fn stride(&self, ci: usize) -> &Stride {
        match self.stride_of.get(self.ctx[ci].query) {
            Some(&g) => &self.strides[g as usize],
            None => &self.strides[0],
        }
    }

    /// The query strand holding position `q` of [`Prep::seq`].
    #[inline]
    pub fn ctx_of(&self, q: usize) -> usize {
        self.starts.partition_point(|&s| s <= q) - 1
    }

    fn new(queries: &Genome, genome: &Genome, opts: &SearchOptions) -> Result<Prep> {
        Prep::batch(queries, 0..queries.len(), genome, opts)
    }

    /// The queries `range` of `queries`, prepared to search together.
    fn batch(queries: &Genome, range: std::ops::Range<usize>, genome: &Genome, opts: &SearchOptions) -> Result<Prep> {
        let spec = opts.task.spec();
        let scoring = Scoring::blastn(spec.reward, spec.penalty, spec.gap_open, spec.gap_extend);
        let values = stats::NuclValues::of(spec.reward, spec.penalty)
            .ok_or_else(|| Error::invalid(format!("no statistics for match {} and mismatch {}", spec.reward, spec.penalty)))?;
        let gapped = values
            .gapped(spec.gap_open, spec.gap_extend)
            .ok_or_else(|| Error::invalid(format!("no statistics for gap costs {} and {}", spec.gap_open, spec.gap_extend)))?;
        let (db_len, db_seqs) = (genome.total_len() as i64, genome.len() as i64);
        let (word, word_len) = match spec.template {
            Some(t) => (Word::template(t), t.len()),
            // longer words are looked up by their first 11 letters
            None => (Word::contiguous(spec.word.min(11)), spec.word),
        };
        let mut seq = vec![SENTINEL];
        let mut masked = vec![true];
        let mut ctx = Vec::with_capacity(2 * range.len());
        let (mut codes, mut letters, mut low) = (Vec::new(), Vec::new(), Vec::new());
        let mut max_len = 0;
        let first = range.start;
        for i in range.clone() {
            let len = queries.seq_len(i) as usize;
            max_len = max_len.max(len);
            codes.clear();
            score::decode(queries, i, 0, len as u64, &mut codes);
            let mut mask = vec![false; len];
            if opts.dust {
                letters.clear();
                queries.letters(i, 0, len as u64, &mut letters);
                dust::symdust(&letters, &mut low);
                for &(a, b) in &low {
                    mask[a..=b].fill(true);
                }
            }
            let mut counts = [0u64; 16];
            for &c in &codes {
                counts[c as usize] += 1;
            }
            for minus in [false, true] {
                // BLAST computes each strand's ungapped values from its own
                // letters: the same in theory, not always to the last bit
                let counts = if minus {
                    let mut rc = [0u64; 16];
                    for (c, &n) in counts.iter().enumerate() {
                        rc[score::COMPLEMENT[c] as usize] += n;
                    }
                    rc
                } else {
                    counts
                };
                let ungapped = if len > 0 { stats::ungapped(&counts, &scoring.m) } else { None };
                // the gapped values: BLAST's table's, or (gap costs beyond
                // the table) the strand's ungapped ones
                let (kbp, alpha, beta) = match (gapped, ungapped) {
                    (stats::Gapped::Table(k, a, b), _) => (k, a, b),
                    (stats::Gapped::Ungapped(b), Some(k)) => (k, k.lambda / k.h, b),
                    (stats::Gapped::Ungapped(_), None) => (Karlin { lambda: 1.0, k: 1.0, log_k: 0.0, h: 1.0 }, 1.0, 0.0),
                };
                let searchsp = stats::search_space(&kbp, alpha, beta, len as i64, db_len, db_seqs);
                let cutoff = kbp.cutoff(opts.evalue, searchsp);
                let (ungapped_x, ungapped_cutoff, cutoff) = match ungapped {
                    Some(k) => {
                        let trigger = ((spec.gap_trigger * LN_2 + k.log_k) / k.lambda) as i32;
                        // BLAST's X-drop of 0 bits means the ungapped cutoff
                        let x = match (spec.x_ungapped * LN_2 / k.lambda).ceil() as i32 {
                            0 => trigger.min(cutoff),
                            x => x,
                        };
                        (x, trigger.min(cutoff), cutoff)
                    }
                    None => (0, i32::MAX, i32::MAX),
                };
                let reduced_cutoff = (0.8 * ungapped_cutoff as f64) as i32;
                let start = seq.len();
                if minus {
                    score::push_revcomp(&codes, &mut seq);
                    masked.extend(mask.iter().rev());
                } else {
                    seq.extend_from_slice(&codes);
                    masked.extend_from_slice(&mask);
                }
                seq.push(SENTINEL);
                masked.push(true);
                ctx.push(Ctx { start, len, query: i - first, minus, cutoff, ungapped_cutoff, ungapped_x, reduced_cutoff, searchsp, kbp, gap_x: 0, gap_x_final: 0 });
            }
            if !opts.one_batch && i + 1 < range.end {
                let gap = query_gap(spec.window, word_len);
                seq.resize(seq.len() + gap, SENTINEL);
                masked.resize(masked.len() + gap, true);
            }
        }
        if seq.len() >= u32::MAX as usize / 2 {
            return Err(Error::invalid(format!(
                "the queries hold {} letters on both strands: search at most a billion at a time",
                seq.len()
            )));
        }
        // a word is looked up if none of its letters is masked, a sentinel
        // or an ambiguity code
        let mut before = Vec::with_capacity(masked.len() + 1);
        before.push(0u32);
        for (&m, &c) in masked.iter().zip(&seq) {
            before.push(before.last().unwrap() + (m || c > 3) as u32);
        }
        let (lookup, strides, stride_of) = if spec.template.is_none() && spec.word > 12 {
            // BLAST chooses megablast's lookup for the batch: for all the
            // queries, or for each query alone, grouped by the choice
            let batches: Vec<(usize, usize)> = if opts.one_batch {
                vec![(1, seq.len())]
            } else {
                ctx.chunks(2).map(|s| (s[0].start, s[1].start + s[1].len)).collect()
            };
            let mut groups: std::collections::BTreeMap<(usize, bool), Vec<(usize, usize)>> = Default::default();
            let mut chosen = Vec::with_capacity(batches.len());
            let mut segs = Vec::new();
            for &(first, end) in &batches {
                segs.clear();
                let choice = Stride::choose(&masked, first, end, &mut segs);
                groups.entry(choice).or_default().extend_from_slice(&segs);
                chosen.push(choice);
            }
            let keys: Vec<(usize, bool)> = groups.keys().copied().collect();
            let stride_of = if keys.len() > 1 { chosen.iter().map(|c| keys.binary_search(c).unwrap() as u8).collect() } else { Vec::new() };
            let strides = groups.into_iter().map(|((lut, packed), segs)| Stride::new(&seq, &segs, lut, packed, word_len)).collect();
            (Lookup::empty(), strides, stride_of)
        } else {
            (Lookup::build(word, &seq, |p| p + word_len <= seq.len() && before[p + word_len] == before[p]), Vec::new(), Vec::new())
        };
        // the gapped X-drops, from the smallest gapped λ of the batch's
        // strands with statistics (BlastExtensionParametersNew)
        let x_drops = |batch: &[Ctx]| {
            let l = batch.iter().filter(|c| c.cutoff < i32::MAX).map(|c| c.kbp.lambda).fold(f64::INFINITY, f64::min);
            let l = if l.is_finite() { l } else { 1.0 };
            let x = (spec.x_gapped * LN_2 / l) as i32;
            (x, (spec.x_final * LN_2 / l).max(x as f64) as i32)
        };
        let per = if opts.one_batch { ctx.len().max(1) } else { 2 };
        for batch in ctx.chunks_mut(per) {
            let (x, x_final) = x_drops(batch);
            for c in batch {
                (c.gap_x, c.gap_x_final) = (x, x_final);
            }
        }
        let diag_size = (seq.len() + max_len + 128).next_power_of_two();
        let rev = seq.iter().rev().copied().collect();
        let approx = spec.approx_ungapped && word_len >= 11;
        let starts = ctx.iter().map(|c| c.start).collect();
        Ok(Prep {
            starts,
            seq,
            rev,
            ctx,
            lookup,
            word_len,
            scoring,
            window: spec.window,
            approx: approx.then(|| Box::new(align::approx_table(spec.reward, spec.penalty))),
            round_down: values.round_down,
            max_evalue: opts.evalue,
            min_diag_sep: spec.min_diag_sep,
            strides,
            stride_of,
            first,
            one_batch: opts.one_batch,
            greedy: spec.greedy,
            margin: 2 * max_len as u64 + 3100 + word_len as u64,
            // inside the margin, with a whole query's ungapped extension to
            // the left still in it
            warmup: max_len as u64 + 3100,
            diag_size,
        })
    }
}

/// How BLAST seeds a search with contiguous words longer than 12 letters
/// (megablast's 28): it looks up shorter words (`lut` letters, 12, 11 or
/// 8 by how many query letters it indexes, `BlastChooseNaLookupTable`), at
/// every `step`-th genome position, and makes each hit into a whole word
/// of exact matches around it; the query words it indexes are those
/// inside unmasked stretches long enough for a whole word.
pub(crate) struct Stride {
    pub lut: usize,
    pub step: u64,
    /// the small lookup table's word extension, which reads query letters
    /// packed two bits each, an ambiguity code as its low two bits
    pub packed: bool,
    /// one bit per query position: is the lookup word starting there in
    /// the lookup?
    indexed: Vec<u64>,
    /// the lookup words of its queries
    pub lookup: Lookup,
    /// for each lookup entry (as [`Lookup::positions`] lists them), the
    /// [`FLANK`] query letters before its word and the [`FLANK`] after it,
    /// 2 bits each (the letter's low two), before in the high byte; empty
    /// when a whole word is too short to hold one side or the other
    pub flank: Vec<u16>,
}

/// A whole word of `w` letters around a lookup word of `lut` holds the
/// `FLANK` letters before the lookup word or the `FLANK` after it, if
/// `w + 1 >= lut + 2 * FLANK`: so the scan passes over lookup entries that
/// match the genome on neither side ([`Stride::flank`]), which would make
/// no whole word.
pub(crate) const FLANK: usize = 4;

impl Stride {
    /// BLAST's lookup segments of the batch of query strands `first..end`
    /// of [`Prep::seq`] (sentinels and DUST-masked letters marked in
    /// `masked`): its unmasked stretches, added to `segs`; and the lookup
    /// word size and table BLAST chooses for them, as `(lut, packed)`.
    fn choose(masked: &[bool], first: usize, end: usize, segs: &mut Vec<(usize, usize)>) -> (usize, bool) {
        let (mut entries, mut max_off) = (0usize, 0usize);
        let mut i = first;
        while i < end {
            if masked[i] {
                i += 1;
                continue;
            }
            let a = i;
            while i < end && !masked[i] {
                i += 1;
            }
            // EstimateNumTableEntries: each stretch's length less one;
            // BLAST's offsets count from the batch's first letter
            entries += i - a - 1;
            max_off = max_off.max(i - 1 - first);
            segs.push((a, i));
        }
        let lut = if entries < 8500 {
            8
        } else if entries < 300_000 {
            11
        } else {
            12
        };
        // the small table, unless BLAST's 15-bit offsets would not do
        (lut, lut == 8 && max_off < 32768)
    }

    /// The seeding for words of `word` letters of the query strands `seq`
    /// from the lookup segments `segs`, with lookup words of `lut` letters.
    fn new(seq: &[u8], segs: &[(usize, usize)], lut: usize, packed: bool, word: usize) -> Stride {
        // s_FillContigMBTable: no word from a stretch shorter than a whole
        // word
        let mut usable = vec![false; seq.len()];
        for &(a, b) in segs {
            if b - a >= word {
                usable[a..=b - lut].fill(true);
            }
        }
        let mut indexed = vec![0u64; seq.len().div_ceil(64)];
        let mut clean = 0;
        for (p, &c) in seq.iter().enumerate() {
            clean = if c < 4 { clean + 1 } else { 0 };
            if clean >= lut && usable[p + 1 - lut] {
                let w = p + 1 - lut;
                indexed[w / 64] |= 1 << (w % 64);
            }
        }
        let lookup = Lookup::build(Word::contiguous(lut), seq, |p| usable[p]);
        let flank = if word + 1 >= lut + 2 * FLANK {
            let at = |i: Option<usize>| i.and_then(|i| seq.get(i)).map_or(0, |&c| (c & 3) as u16);
            let side = |from: Option<usize>| (0..FLANK).fold(0, |f, k| (f << 2) | at(from.map(|i| i + k)));
            lookup.positions().iter().map(|&q| (side(q.checked_sub(FLANK as u32).map(|i| i as usize)) << 8) | side(Some(q as usize + lut))).collect()
        } else {
            Vec::new()
        };
        Stride { lut, step: (word - lut + 1) as u64, packed, indexed, lookup, flank }
    }

    /// Is the lookup word starting at query position `p` in the lookup?
    #[inline]
    pub fn indexed(&self, p: usize) -> bool {
        self.indexed[p / 64] & (1 << (p % 64)) != 0
    }
}

/// Sentinels added between two queries searched apart: more than the
/// two-hit window, so that no pair of words joins two queries.
fn query_gap(window: u32, word_len: usize) -> usize {
    window as usize + word_len
}

/// The genome is searched in pieces of this many letters.
const CHUNK: u64 = 1 << 20;

/// Searches `genome` for each sequence of `queries` and passes each
/// query's hits to `each`, queries in input order. A query's hits are
/// grouped by genome sequence, the sequence with the best hit first, and
/// sorted by e-value within one; queries with no hits are passed an empty
/// list. The output is the same at any thread count.
pub fn search<F>(queries: &Genome, genome: &Genome, opts: &SearchOptions, each: F) -> Result<()>
where
    F: FnMut(usize, Vec<Hit>) -> Result<()>,
{
    search_in(queries, genome, None, opts, each)
}

/// [`search`], with the word hits taken from `index` (of `genome`) when
/// that is quicker than scanning the genome for them.
fn search_in<F>(queries: &Genome, genome: &Genome, index: Option<&Index>, opts: &SearchOptions, each: F) -> Result<()>
where
    F: FnMut(usize, Vec<Hit>) -> Result<()>,
{
    let n = queries.len();
    if opts.one_batch || n == 0 {
        let p = Prep::new(queries, genome, opts)?;
        return search_prep(&p, genome, index, opts, each);
    }
    let mut each = each;
    let mut a = 0;
    while a < n {
        let (mut b, mut letters) = (a + 1, queries.seq_len(a));
        while b < n && letters + queries.seq_len(b) <= opts.batch_letters {
            letters += queries.seq_len(b);
            b += 1;
        }
        let p = Prep::batch(queries, a..b, genome, opts)?;
        search_prep(&p, genome, index, opts, &mut each)?;
        a = b;
    }
    Ok(())
}

/// [`search_in`] for the queries prepared in `p`, passed to `each` by
/// their index in all the queries.
fn search_prep<F>(p: &Prep, genome: &Genome, index: Option<&Index>, opts: &SearchOptions, mut each: F) -> Result<()>
where
    F: FnMut(usize, Vec<Hit>) -> Result<()>,
{
    let given = index.and_then(|ix| ix.word_hits(p, par::resolve(opts.threads)));
    let mut per_query = prelim_stage(p, genome, opts, false, given.as_deref())?;
    // the traceback stage, as BLAST runs it: per query strand and genome
    // sequence, on the preliminary alignments from all of the sequence;
    // the groups of a query with many sequences are made ahead
    let mut ready = select_targets(p, genome, opts, &mut per_query)?;
    let groups = per_query.into_iter().enumerate().flat_map(move |(qi, (list, skipped))| ready[qi].take().unwrap_or_else(|| groups_of(qi, list, skipped)));
    let mut next = 0;
    let mut found: Vec<(usize, Found)> = Vec::new();
    par::ordered_window(
        opts.threads,
        16,
        groups,
        Worker::for_traceback,
        |w, (qi, seq, ci, prelim, skipped, joined)| {
            let fs = if joined { w.traceback_list(p, genome, seq, ci, prelim) } else { w.traceback(p, genome, seq, ci, prelim, skipped) };
            Ok((qi, seq, fs))
        },
        |(qi, seq, fs)| {
            while next < qi {
                each(p.first + next, finish(p, next, std::mem::take(&mut found), opts)?)?;
                next += 1;
            }
            found.extend(fs.into_iter().map(|f| (seq, f)));
            Ok(true)
        },
    )?;
    while next < p.ctx.len() / 2 {
        each(p.first + next, finish(p, next, std::mem::take(&mut found), opts)?)?;
        next += 1;
    }
    Ok(())
}

/// One traceback: query, genome sequence, query strand, and the
/// preliminary alignments and skipped ungapped ones of that strand there,
/// or (true last) the alignments [`Worker::prelim_list`] made of them.
type Group = (usize, usize, u32, Vec<Hsp>, Vec<Init>, bool);

/// One query's [`Group`]s, by genome sequence, then strand.
fn groups_of(qi: usize, mut list: Vec<(usize, u32, Hsp)>, mut skipped: Vec<(u32, u32, Init)>) -> Vec<Group> {
    list.sort_by_key(|&(seq, ci, _)| (seq, ci));
    skipped.sort_by_key(|&(seq, ci, _)| (seq, ci));
    let mut groups: Vec<Group> = Vec::new();
    for (seq, ci, h) in list {
        match groups.last_mut() {
            Some(g) if (g.1, g.2) == (seq, ci) => g.3.push(h),
            _ => groups.push((qi, seq, ci, vec![h], Vec::new(), false)),
        }
    }
    // (a piece skips an ungapped alignment only inside one of its own
    // preliminary alignments, so each has its group already)
    let mut k = 0;
    for (seq, ci, i) in skipped {
        let key = (seq as usize, ci);
        while k < groups.len() && (groups[k].1, groups[k].2) < key {
            k += 1;
        }
        if k == groups.len() || (groups[k].1, groups[k].2) != key {
            groups.insert(k, (qi, key.0, key.1, Vec::new(), Vec::new(), false));
        }
        groups[k].4.push(i);
    }
    groups
}

/// `GetPrelimHitlistSize` for a gapped search without composition-based
/// statistics: how many genome sequences BLAST keeps per query after the
/// preliminary stage, 550 for `-max_target_seqs 500`.
fn prelim_hitlist_size(max_target_seqs: usize) -> usize {
    max_target_seqs.saturating_mul(2).max(10).min(max_target_seqs.saturating_add(50))
}

/// BLAST's preliminary hit list (`Blast_HitListUpdate`): of a query's
/// genome sequences with preliminary alignments that pass `-evalue`, only
/// the best [`prelim_hitlist_size`] go on to the traceback, ranked as
/// `s_EvalueCompareHSPLists` ranks them: by their best preliminary e-value
/// (`s_EvalueComp`), then the score of the alignment first in e-value
/// order (`Blast_HSPListSortByEvalue`), then the later sequence first. The
/// heap that keeps them holds the best by that order whatever order the
/// sequences come in. A query with more sequences than that has its
/// groups made here, joined ([`Worker::prelim_list`]) so the traceback
/// takes them as they are, and those of the sequences left out dropped;
/// they are returned in its place, its preliminary alignments taken. The
/// traceback's own hit list, [`SearchOptions::max_target_seqs`] long, is
/// [`finish`]'s cut. Other queries are left as they are.
fn select_targets(p: &Prep, genome: &Genome, opts: &SearchOptions, per_query: &mut [Prelims]) -> Result<Vec<Option<Vec<Group>>>> {
    let keep = prelim_hitlist_size(opts.max_target_seqs);
    let mut ready: Vec<Option<Vec<Group>>> = (0..per_query.len()).map(|_| None).collect();
    let over: Vec<bool> = per_query
        .iter()
        .map(|(list, skipped)| {
            let seqs: std::collections::HashSet<usize> = list.iter().map(|x| x.0).chain(skipped.iter().map(|x| x.0 as usize)).collect();
            seqs.len() > keep
        })
        .collect();
    if !over.contains(&true) {
        return Ok(ready);
    }
    // a query's groups are made as they are taken and ranked once all are
    // joined, so only the alignments of the sequences kept stay in memory
    let jobs = per_query.iter_mut().enumerate().filter(|(qi, _)| over[*qi]).flat_map(|(qi, (list, skipped))| groups_of(qi, std::mem::take(list), std::mem::take(skipped)));
    let mut query: Vec<Group> = Vec::new();
    par::ordered_window(
        opts.threads,
        16,
        jobs,
        Worker::for_traceback,
        |w, (qi, seq, ci, prelim, skipped, _)| Ok((qi, seq, ci, w.prelim_list(p, genome, seq, ci, prelim, skipped))),
        |(qi, seq, ci, list)| {
            if let Some(&(last, ..)) = query.last().filter(|g| g.0 != qi) {
                ready[last] = Some(rank_targets(p, keep, std::mem::take(&mut query)));
            }
            query.push((qi, seq, ci, list, Vec::new(), true));
            Ok(true)
        },
    )?;
    if let Some(&(last, ..)) = query.last() {
        ready[last] = Some(rank_targets(p, keep, query));
    }
    Ok(ready)
}

/// The ranges of `groups` whose members are `same` as the range's first.
fn runs(groups: &[Group], same: impl Fn(&Group, &Group) -> bool) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < groups.len() {
        let start = i;
        while i < groups.len() && same(&groups[start], &groups[i]) {
            i += 1;
        }
        out.push(start..i);
    }
    out
}

/// [`select_targets`] for one query, whose groups are joined: those of
/// the best `keep` genome sequences that have an alignment left, in order.
fn rank_targets(p: &Prep, keep: usize, groups: Vec<Group>) -> Vec<Group> {
    // per genome sequence: its best e-value, the score of the alignment
    // first by e-value then score, and its groups
    let mut ranked: Vec<(f64, i32, usize, std::ops::Range<usize>)> = Vec::new();
    for s in runs(&groups, |a, b| a.1 == b.1) {
        let hs: Vec<(f64, i32)> = groups[s.clone()].iter().flat_map(|g| g.3.iter().map(|h| (p.evalue(g.2 as usize, h.score), h.score))).collect();
        if let Some(best) = hs.iter().map(|x| x.0).min_by(|a, b| a.total_cmp(b)) {
            let score = hs.iter().filter(|x| evalue_cmp(x.0, best).is_eq()).map(|x| x.1).max().unwrap_or(0);
            ranked.push((best, score, groups[s.start].1, s));
        }
    }
    if ranked.len() > keep {
        ranked.sort_by(|a, b| evalue_cmp(a.0, b.0).then(b.1.cmp(&a.1)).then(b.2.cmp(&a.2)));
        ranked.truncate(keep);
    }
    let mut kept = vec![false; groups.len()];
    for r in ranked {
        kept[r.3].fill(true);
    }
    groups.into_iter().zip(kept).filter_map(|(g, k)| k.then_some(g)).collect()
}

/// One query's alignments by score only, and (for [`search`]) the ungapped
/// alignments skipped as inside them, each with its genome sequence and
/// query strand, in genome order.
type Prelims = (Vec<(usize, u32, Hsp)>, Vec<(u32, u32, Init)>);

/// The preliminary stage on every piece of the genome, on all threads, per
/// query. For [`search`] the pieces lie in BLAST's chunks of each
/// sequence, which bound their extensions; [`place`] uses whole sequences.
fn prelim_stage(p: &Prep, genome: &Genome, opts: &SearchOptions, from_ends: bool, given: Option<&[u64]>) -> Result<Vec<Prelims>> {
    let chunks = (0..genome.len()).flat_map(|seq| {
        let n = genome.seq_len(seq);
        let parts = if from_ends { vec![(0, n)] } else { subject_chunks(n) };
        parts.into_iter().enumerate().flat_map(move |(part, (lo, hi))| {
            (0..(hi - lo).div_ceil(CHUNK)).map(move |k| {
                let start = lo + k * CHUNK;
                Chunk { seq, start, end: (start + CHUNK).min(hi), lo, hi, part: part as u32 }
            })
        })
    });
    let mut per_query: Vec<Prelims> = (0..p.ctx.len() / 2).map(|_| (Vec::new(), Vec::new())).collect();
    // every result is kept to the end anyway, so many chunks may be in
    // flight: a chunk dense in repeats then holds up no other thread
    par::ordered_window(
        opts.threads,
        256,
        chunks,
        || Worker::new(p),
        |w, c| Ok((c.seq, w.run_prelim(p, genome, c, from_ends, given))),
        |(seq, (found, skipped))| {
            for (ci, h) in found {
                per_query[p.ctx[ci as usize].query].0.push((seq, ci, h));
            }
            for (ci, i) in skipped {
                per_query[p.ctx[ci as usize].query].1.push((seq as u32, ci, i));
            }
            Ok(true)
        },
    )?;
    Ok(per_query)
}

/// Where a query goes in the genome, from [`place`].
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Placement {
    /// The best alignment, as [`search`] would rank it first.
    pub best: Option<Hit>,
    /// The best alignment of those redone that is elsewhere: on another
    /// sequence or strand, or not overlapping the best in the genome.
    pub next: Option<Hit>,
    /// How many places the query aligns to: preliminary (score-only)
    /// alignments that pass the e-value, none inside another.
    pub places: usize,
}

/// Places each query: [`search`]'s seeds, ungapped and preliminary gapped
/// stages, then the traceback only for the query's best
/// [`SearchOptions::candidates`] preliminary alignments, which is most of
/// a search's work spared for a query with many copies in the genome. The
/// best alignment found is [`search`]'s first hit when that comes from one
/// of the candidates. Calls `each` with every query's index in order.
pub fn place<F>(queries: &Genome, genome: &Genome, opts: &SearchOptions, each: F) -> Result<()>
where
    F: FnMut(usize, Placement) -> Result<()>,
{
    place_in(queries, genome, None, opts, each)
}

/// [`place`], with the word hits taken from `index` (of `genome`) when that
/// is quicker than scanning the genome for them.
fn place_in<F>(queries: &Genome, genome: &Genome, index: Option<&Index>, opts: &SearchOptions, mut each: F) -> Result<()>
where
    F: FnMut(usize, Placement) -> Result<()>,
{
    let p = Prep::new(queries, genome, opts)?;
    let given = index.and_then(|ix| ix.word_hits(&p, par::resolve(opts.threads)));
    let per_query = prelim_stage(&p, genome, opts, true, given.as_deref())?.into_iter().map(|(list, _)| list);
    par::ordered(
        opts.threads,
        per_query.enumerate(),
        Worker::for_traceback,
        |w, (qi, cands)| Ok((qi, place_one(&p, genome, w, qi, cands, opts)?)),
        |(qi, pl)| {
            each(qi, pl)?;
            Ok(true)
        },
    )
}

/// One query's placement from its preliminary alignments in every chunk.
fn place_one(p: &Prep, genome: &Genome, w: &mut Worker, qi: usize, mut cands: Vec<(usize, u32, Hsp)>, opts: &SearchOptions) -> Result<Placement> {
    // the same alignment from neighbouring chunks, or one inside another:
    // per sequence and strand, keep those no better one contains
    cands.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then_with(|| engine::score_cmp(&a.2, &b.2)));
    let mut distinct: Vec<(usize, u32, Hsp)> = Vec::new();
    let mut it = cands.into_iter().peekable();
    while let Some((seq, ci, first)) = it.next() {
        let mut done: BoxIndex<Hsp> = BoxIndex::new();
        done.push(first);
        while let Some((_, _, h)) = it.next_if(|(s, c, _)| *s == seq && *c == ci) {
            if !done.contains_any(&h, p.min_diag_sep) {
                done.push(h);
            }
        }
        distinct.extend(done.into_vec().into_iter().map(|h| (seq, ci, h)));
    }
    let places = distinct.len();
    // the candidates: the best preliminary alignments by score, and the
    // best by locus (a quarter as many); measured on the 2,000-piece set,
    // 64 + 16 hold blastn's best place for 1,976 of 1,985 pieces, 64 by
    // score alone for 1,962
    let k = opts.candidates.max(1);
    let mut picked: Vec<(usize, u32, Hsp)> = Vec::new();
    let mut by_score = distinct.clone();
    by_score.sort_by(|a, b| b.2.score.cmp(&a.2.score).then(b.0.cmp(&a.0)).then_with(|| engine::score_cmp(&a.2, &b.2)));
    picked.extend(by_score.into_iter().take(k));
    for (_, seq, ci, h) in loci(distinct).into_iter().take(k.div_ceil(4)) {
        if !picked.iter().any(|(s, c, x)| *s == seq && *c == ci && x.q0 == h.q0 && x.s0 == h.s0 && x.q1 == h.q1 && x.s1 == h.s1) {
            picked.push((seq, ci, h));
        }
    }
    let mut hits: Vec<Hit> = Vec::new();
    for (seq, ci, h) in picked {
        let Some(f) = w.trace(p, genome, seq, ci, h) else { continue };
        let evalue = p.evalue(ci as usize, f.score);
        if evalue > opts.evalue {
            continue;
        }
        let hit = to_hit(p, qi, seq, f, evalue)?;
        if !hits.iter().any(|x| x.aln == hit.aln) {
            hits.push(hit);
        }
    }
    // search's order: e-value, score, the later sequence first; then
    // ScoreCompareHSPs within a sequence
    hits.sort_by(|a, b| {
        evalue_cmp(a.evalue, b.evalue)
            .then(b.score.cmp(&a.score))
            .then(b.aln.target.seq.cmp(&a.aln.target.seq))
            .then(a.aln.target.start.cmp(&b.aln.target.start))
            .then(b.aln.target.end.cmp(&a.aln.target.end))
    });
    let mut hits = hits.into_iter();
    let best = hits.next();
    let next = best.as_ref().and_then(|b| {
        let t = &b.aln.target;
        hits.find(|h| h.aln.target.seq != t.seq || h.aln.reverse != b.aln.reverse || h.aln.target.end <= t.start || h.aln.target.start >= t.end)
    });
    Ok(Placement { best, next, places })
}

/// Groups a query's preliminary alignments into loci, the best guess first:
/// per sequence and strand, alignments in order along both the query and
/// the genome and within a traceback's reach of each other (3,000 letters)
/// are chained, and a chain's guess is its alignments' scores added up
/// (the preliminary stage's X-drop of 33 stops at gaps that the traceback's
/// 110 crosses). Each locus is given by its best alignment, where the
/// traceback starts.
fn loci(mut hs: Vec<(usize, u32, Hsp)>) -> Vec<(i64, usize, u32, Hsp)> {
    const REACH: i64 = 3000;
    // tolerated overlap between neighbours in a chain
    const SLACK: i64 = 10;
    hs.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.s0.cmp(&b.2.s0)).then(a.2.q0.cmp(&b.2.q0)));
    let n = hs.len();
    // per alignment: the best chain ending with it, and that chain's best
    // alignment
    let mut chain = vec![0i64; n];
    let mut top = vec![0usize; n];
    let mut group_start = 0;
    // how far back along the genome a neighbour can start
    let mut back = 0;
    for i in 0..n {
        if i == 0 || (hs[i].0, hs[i].1) != (hs[i - 1].0, hs[i - 1].1) {
            group_start = i;
            let group_end = hs[i..].iter().position(|x| (x.0, x.1) != (hs[i].0, hs[i].1)).map_or(n, |k| i + k);
            back = REACH + hs[i..group_end].iter().map(|x| x.2.s1 - x.2.s0).max().unwrap_or(0);
        }
        let hi = &hs[i].2;
        chain[i] = hi.score as i64;
        top[i] = i;
        for j in (group_start..i).rev() {
            let hj = &hs[j].2;
            if hi.s0 - hj.s0 > back {
                break;
            }
            let follows = hj.q0 < hi.q0 && hj.q1 <= hi.q0 + SLACK && hj.s1 <= hi.s0 + SLACK;
            if follows && hi.s0 - hj.s1 <= REACH && hi.q0 - hj.q1 <= REACH && chain[j] + hi.score as i64 > chain[i] {
                chain[i] = chain[j] + hi.score as i64;
                top[i] = if hs[top[j]].2.score >= hi.score { top[j] } else { i };
            }
        }
    }
    // a locus per best alignment, with the best chain through it
    let mut guess = vec![i64::MIN; n];
    for i in 0..n {
        guess[top[i]] = guess[top[i]].max(chain[i]);
    }
    let mut out: Vec<(i64, usize, u32, Hsp)> =
        hs.into_iter().zip(guess).filter(|(_, g)| *g != i64::MIN).map(|((seq, ci, h), g)| (g, seq, ci, h)).collect();
    out.sort_by(|a, b| b.0.cmp(&a.0).then(b.3.score.cmp(&a.3.score)).then(b.1.cmp(&a.1)).then_with(|| engine::score_cmp(&a.3, &b.3)));
    out
}

/// A query strand's alignment as a hit on the query's forward strand.
fn to_hit(p: &Prep, qi: usize, seq: usize, f: Found, evalue: f64) -> Result<Hit> {
    let ctx = &p.ctx[f.ctx as usize];
    let len = ctx.len as u64;
    let (q0, q1) = if ctx.minus { (len - f.q1 as u64, len - f.q0 as u64) } else { (f.q0 as u64, f.q1 as u64) };
    let aln = Alignment::new(Span::new(p.first + qi, q0, q1), Span::new(seq, f.s0 as u64, f.s1 as u64), ctx.minus, f.cigar)?;
    Ok(Hit { aln, score: f.score, bits: ctx.kbp.bits(f.score), evalue })
}

/// `s_EvalueComp`: e-values below 1e-180 are all equal.
fn evalue_cmp(a: f64, b: f64) -> std::cmp::Ordering {
    if a < 1.0e-180 && b < 1.0e-180 { std::cmp::Ordering::Equal } else { a.total_cmp(&b) }
}

/// One query's alignments, per genome sequence, to hits: e-values, the
/// cut-off, and the order of [`search`].
fn finish(p: &Prep, qi: usize, list: Vec<(usize, Found)>, opts: &SearchOptions) -> Result<Vec<Hit>> {
    let mut subjects: Vec<Vec<Hit>> = Vec::new();
    let mut it = list.into_iter().peekable();
    while let Some((seq, first)) = it.next() {
        let mut kept: Vec<(f64, Found)> = Vec::new();
        for f in std::iter::once(first).chain(std::iter::from_fn(|| it.next_if(|(s, _)| *s == seq).map(|(_, f)| f))) {
            let evalue = p.evalue(f.ctx as usize, f.score);
            if evalue <= opts.evalue {
                kept.push((evalue, f));
            }
        }
        if kept.is_empty() {
            continue;
        }
        // s_EvalueCompareHSPs: e-value, then ScoreCompareHSPs (on strand
        // coordinates)
        kept.sort_by(|a, b| evalue_cmp(a.0, b.0).then_with(|| engine::score_cmp(&a.1, &b.1)));
        let mut hits = Vec::with_capacity(kept.len());
        for (evalue, f) in kept {
            hits.push(to_hit(p, qi, seq, f, evalue)?);
        }
        subjects.push(hits);
    }
    // s_EvalueCompareHSPLists: best e-value, its score, then the later
    // sequence first
    subjects.sort_by(|a, b| {
        evalue_cmp(a[0].evalue, b[0].evalue)
            .then(b[0].score.cmp(&a[0].score))
            .then(b[0].aln.target.seq.cmp(&a[0].aln.target.seq))
    });
    subjects.truncate(opts.max_target_seqs);
    Ok(subjects.into_iter().flatten().collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::tests::Rng;

    fn random(rng: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    /// A copy with about one change in `every` letters.
    fn mutate(rng: &mut Rng, s: &[u8], every: u64) -> Vec<u8> {
        let mut out = Vec::new();
        for &b in s {
            match rng.below(every) {
                0 => out.push(b"ACGT"[rng.below(4) as usize]),
                1 if rng.below(4) == 0 => {}
                2 if rng.below(4) == 0 => {
                    out.push(b);
                    out.push(b"ACGT"[rng.below(4) as usize]);
                }
                _ => out.push(b),
            }
        }
        out
    }

    /// Regression: a 40-letter copy has two-hit pairs only between words
    /// starting 18 apart, so with the piece boundary 5 letters in, every
    /// pair has its first word in one piece and its second in the next.
    /// The two-hit table was empty at a piece's start, and blastn's hit
    /// (seen in the 2,000-piece comparison, 32 lines) was lost.
    #[test]
    fn a_pair_of_words_across_pieces_is_seen() {
        let mut rng = Rng::new(5);
        let q = random(&mut rng, 300);
        let mut chr = random(&mut rng, CHUNK as usize - 5);
        let at = chr.len();
        chr.extend_from_slice(&q[100..140]);
        chr.extend(random(&mut rng, 1000));
        let queries = Genome::from_seqs([("q", std::str::from_utf8(&q).unwrap())]);
        let genome = Genome::from_seqs([("chr", std::str::from_utf8(&chr).unwrap())]);
        for threads in [1, 2] {
            let mut found = false;
            search(&queries, &genome, &SearchOptions { threads, ..Default::default() }, |_, hits| {
                found = hits.iter().any(|h| h.aln.target.start == at as u64 && h.aln.query.start == 100 && h.aln.query.len() == 40);
                Ok(())
            })
            .unwrap();
            assert!(found, "{threads} threads");
        }
    }

    /// Regression: alignments found from different pieces were traced
    /// apart, so where a weaker one's traceback ran into a better one
    /// across a piece's edge, it was dropped rather than cut back and
    /// rescored as BLAST does (9 lines of the 2,000-piece comparison, all
    /// at piece edges). One of them: P. rapae LR990593.1:9555001-9556000
    /// against P. napi FR997716.1:9436885-9437484 (ilPieNapi1.2), where
    /// blastn finds query 613-704 at 9437120-9437207 beside a better hit
    /// at 9437263-9437355, and a piece started at 9437184.
    const EDGE_QUERY: &str = concat!(
        "TCGAATTAACGAGAGTCGACTgtaattactataatttaattttccctAAGATGACGGTATGCACTGGCGACTTTTGACGCATTaagttattatctaaata",
        "tatataaatgacgtgtcacgttgtttgtccgctatggactcctaaactaccgaactaATGTCAATGAAATTTGCACACCAAAGTGGTTCTTTGTTCAAAT",
        "TGTGGTTTTTGGTGAAATTGTAAACAGGTTGTCCACAAcatgataataacaataacaaatgaaataatcatGATGGAGTCGACCGAGTGATCGGTAATAA",
        "CTGAGAGCATGGAAATtccttgttttgttttattgtaaatggttaggttaggttagtattgTTGCCTTTAGGAAACTCGTTAAACGTTTCGCTTACTCAC",
        "TTGTCTGACGGAATTTTAGCGACTTGATagaatctttaattaactgccTATGGATTCAAACAACGCTCTGATTAAACTACTTTACTgcaacatatataaa",
        "attctttcgTTCCCATACTCCTCTGAAATGGCTCGACcaattcttatgaaattttttatgcatatttattAAGGTGTGAGAATAGGCTGTCTATCTTTCG",
        "CACccaaaaaagtttttcttattttattatgatacagcatacaaaaatacatacatccCTTAATTGTCACCCCCTTAAAAAGTAAcccctattttaattt",
        "gttaattacttGAACTGGGAGGTTTTCTGGAGAAAAATTCTCAGAACAACCTACCGAATAGTGTCTGGGGtggcatagcaaaatgttccatgttggtatg",
        "tactaactGAAAAGGTAGGCATttaggagaaacgaagttcgtgGAGGCAGCTAGTctctatatatttgtatagatattttattcagaGTTGTTCAGGTCG",
        "GTATGACGAATAATCTTATCAGAATTGCAGAACGGTATCGTGACCTAGGTGAATGTCGATGTTATTTATACTACTACTGTTTTCTTTGTTGtatacaaat",
    );
    const EDGE_GENOME: &str = concat!(
        "GTGTCACCATCACTGGGGCTATACAAAACGTGTACGCCGCTAGACAGCAGTTGGTGGTGAGTTTTTAGTCTaccctttttatattttaggtgCCTAAATA",
        "TGTCTACCCTCCAGTTTGTAAGAGGCAATatcatttcataattaatgCTAGGTGTGTAGGGACACCTGTCATCGGCTACAAATTAGTGCGATGGCGTCAT",
        "ACCCTTAAACGCGGTAAAGATCAGATATAAcgctataacaaaaaataggggttgatcgtagaggcgtgaaaattaagggttgtatgtatttttgtatgtt",
        "gtatcagaaaaaaaaacaaaaaaaattatctaaaaatatttttttttggtgtggacaccccttatcacttaaaggtttgaaagatagatagtagccgatt",
        "ctcagacttactgaatatgcataaatttcataagaatcggtcgagccgtttcggaggagtatgggaacgaacattgtgacacgagaattttatatataaa",
        "ttttctaaattctcgagcttctaaatttacatttactgccggttctcaaatcaagggcttGGAACATACGAGAAGTGGCATAAAtctctccgtcactctt",
    );

    /// The genome window in Ns, with the same hits wherever the second
    /// piece starts in it.
    #[test]
    fn hits_do_not_depend_on_where_pieces_start() {
        let queries = Genome::from_seqs([("q", EDGE_QUERY)]);
        let hits_at = |at: usize| {
            let mut chr = "N".repeat(at);
            chr.push_str(EDGE_GENOME);
            chr.push_str(&"N".repeat(2 * CHUNK as usize - chr.len()));
            let genome = Genome::from_seqs([("chr", chr.as_str())]);
            let mut out = Vec::new();
            search(&queries, &genome, &SearchOptions { evalue: 1e-10, threads: 2, ..Default::default() }, |_, hits| {
                for mut h in hits {
                    h.aln.target.start -= at as u64;
                    h.aln.target.end -= at as u64;
                    out.push(h);
                }
                Ok(())
            })
            .unwrap();
            out
        };
        let alone = hits_at(CHUNK as usize / 2);
        let spans: Vec<_> = alone.iter().map(|h| (h.aln.query.start, h.aln.query.end, h.aln.target.start, h.aln.target.end, h.score)).collect();
        // blastn's two hits (minus strand; 0-based, in the window)
        assert_eq!(spans, [(505, 599, 378, 471, 111), (612, 704, 235, 323, 83)]);
        for edge in [0, 100, 200, 235, 299, 300, 323, 400, 600] {
            assert_eq!(hits_at(CHUNK as usize - edge), alone, "piece edge {edge} letters into the window");
        }
    }

    /// Regression: BLAST searches a sequence of more than 5,000,000 letters
    /// in chunks overlapping by 100 (`s_GetNextSubjectChunk`), bounds the
    /// preliminary extensions by the chunk, and merges the chunks'
    /// alignments that meet in the overlap (`Blast_HSPListsMerge`), so the
    /// traceback of a copy across 5,000,000 starts elsewhere than it would
    /// in the middle of a chunk: the same span and score by another path.
    /// mmat searched as if in one chunk, and gave the other path. A case of
    /// `bench/search_fuzz.sh chunk` (seed 274, query q10): its query, and
    /// 2,100 letters of its genome at 4,998,700, in Ns.
    const CHUNK_QUERY: &str = concat!(
        "CGGCAAACGCGCTTAGTAGGTAATCGACTGTCCCATTCTATGGATGCCGGCTGATCCGTATGACCAGGCAATAGCGGTAACGTCCACCGCGCTTGCCGGT",
        "GCCTGGCTTAAGTTTTAGCTAGACTTGGGCAATCTCCGAGTTAGTCCTCTGCCTCCACTGCTTGGTCAGCAACTATATCGCAAGAGACCAGAGAGCCTTG",
        "TGAATTCCCTCGACCGGCACGAGCGAAGAAATCAGTTGGCTGCGTTAGGCAACCTGGATAGGAGAAGTTTGTCCAGCGCGACATACCATCCCCCCGGGTT",
        "ATTTCACGCACTCCCAAACGAGACTCCGGTCGCAGGTTCGGCCTCAAATGCTGTTTACGCACGAAGGGTAGCTAGGTGGGACAAATTGTACCGCCGACTA",
        "GTGCCTAATCATGGGGACGTTGTAAGTAGTTATAGCTGTTAACGTCAGACAGTGCTGTCGCCAGGGACAAACGGTATCGAGTGATGAATGTCTTCGTAAG",
        "GGTTAAATTTATATGTGAAGGTTACTACAATTAGAGTTAGGCACTCTTGCATACCTCACTCGTAAACGTGTCACAGCCTGGCTCAAGAGCACCGCCACAT",
        "GGGAGGTATCCCCAGTTAATTAACAGAATCGGTTGAATATGATAGTGGGCTTCGGGGTATAGTTTACGTGGTTGATACCTCTCAGGGGTCCTTCCCTACT",
        "CGATCAAGGTGGCAAAAACCACGCCCAGACTTCAGCCCTTCCAGGTGGATAACGCGTAGGCACTACAAATCGCCTACACGTTCTTAATCAGATCATATGT",
        "GGCCACTCATCCGATCTGTATCATGCGATGGGGCAAGACTACTTTCCTGTAAGTTTCGCTACTGGCAGAGTTGCCAGGTGTATTGTACGTAGACAGACGC",
        "GGGCGCTCGCTTGACCCTTGCTGGTGCGGAGGTTCCCGGGACTCCAAACGTCCCCTCCGTCCTTACAATTAGATGATTGCGTTCATTCGACGGTGCTCCG",
        "CCTCGGCACTCTGAACCTGGAGTGCACAGCACCAGCCCTTTAAACGCCAATTGCCTTACAATTAGCGTCACGCCCGCTGAACCGCCGGATCTGGGCGTCT",
        "ACGGGATTTTCGCTGAGAATGGGCGTGGTTCGCACAACCGCGTTTCACATAGCGTTAGCCTTAGGCAAGAACGATTATCACCTGCCATCCGGACGTAATG",
        "CTACAGCGCTTCTGTGCATTTGTGCTAGTGACCGATCGCTCAGTGTTATTAAATATCGCCTAACCAGGTCATAAATTAAAGGGGTAAAAGAACAGTATAG",
        "ATCTGATAGCCTTTTATGCTAACATACAGTTGGCACTACACAGCTTCGTTTTCGTAACTTCTTCGGCGTACCAACCCGTTTCCAATGCCGCAAAGACCGT",
        "GCGCACATGGTTTACGCAGGTTGAGTATCCCCGTTGGTGGGAGGCATGGGGCCACATCTCAAGAACCCTATCGCCGAAACCAATGTCGGTTACTAATAGT",
        "TGTTTTTTACGCTTAGTAGGTAATCGACTGTCCCATTCTATGGATGCCGGCTGATCCGTATGACCAGGCAATAGCGGTAACGTCCACCGCGCTTGCCATA",
        "CTTGGGAACAACGTTCCCGGTTCGGTTCGATTTAGAACAGCGTACAACCGTGCTATTGTTTATGTCGGGAGCTTCCATGTGCACCGTTCGGATAATAGAA",
        "CGGACATTTATCCACGAGTCGACCCAGAGACACACCCTACGTTCAGCACGGGCTGTACCTACTGGCTCTACGGATAACGTAGCAGCCAACAGTGCATATT",
        "TTCATTGGCGTGTATTAGATGTTAGCCCAGCGTAAAATTCGAAGTGGGGTCCACAACAGATTATAATTTCCTCTCCCAGCTATTTGGCTCGATCCTTCTA",
        "TCCGTGACCCACGATCGAAACCGTCCTTTTTTATGTCCTTCGACAAGTTATTCTGGGGTGATCTTCGGGCGCCTTTCTTACTTCCGTTTACGACAGGTGG",
        "AACAAGTGGGGACCCTTCTTCCACCGACGTTGATTTTCGAACATTTCTTGTGATGCAGGCTAGCCGAACCGTCACAGACCAACCCGCCTTGCAGTTCTCA",
        "CACGATGGTCAGGAAGTGACAAGTGATCTTAATGTCGGAGGGTGCTGAAACAGACCTTACAATAAGTTTTAATCCCTGTGCCGGGGCCGGGAACTCTTCG",
        "GCTGCA",
    );
    const CHUNK_GENOME: &str = concat!(
        "AATTGCGTTAGCAGGACGGAAAATTGGCCTGGCTGATTCCAGAGCTCATAAGAGCAAACATGCAAGGATTGCTCGCAATCCATAGCCGTCGGCATCTATT",
        "TCTCTTGAGGAAACTAACATAAACGGCGAACTCGCTTAGTAACGTAATCGACAGGCCCGTTCTAGTCTAATATGGATAGCGGCTGGTCCGTATGACCAAG",
        "TAAGAGCATGGCTAGACGAGGTGACGTGCACTGCGCTTTCGGGTCCCTGGTGTAAGCTGTCAACGTTCTAGACTTGGTCAGTCTCCCAGCAAGTCCTTTG",
        "TGTCCAAGGCTTGGTTGTCAATTTATCGCAAGTGACAAGAAGGACCCTTATTAATTCCCTCGACCTCAGCGAGCGAAGGAAACAGCATGGTGCGTTAGTC",
        "AAAGTAGAATAGCCGAAATTTGTCCAGGGCGACATACCCTCCACCCGGGCTATTTATTGCCACGGTGTCAGACCAGTCTCCGGTCGCCGGTTCGCCCTCA",
        "AATGCCGTTAAATCGATTCACTAAATTCACGAAGGAAAGCAAGGATTGGGACAAATTGGAGCGCCGAGAATTGTCTAATCATGGGGGCTCGTTGTAAGTA",
        "GCGTTTATAGCTGTTCACGTCTGAGTGTGGTGGCGCCCGGGACAAACAGTATCAACTGTGAATTTCTTCGTAATACCAGGGTGGCAAATTATCCGCGAAG",
        "GTTACCACACCTAAAGGCACGCACTCTTCCCCACCTCATTGGTACATGAGTCACAGCGTGGCTCAATAGCACGGCACATCGCAGGTATCCTCAGTTAATT",
        "AACGCAATCGGTTGAATCTGATACTGGGCTGGTGGTATAGCTTACTGGTTGACATCTCTGAGGGTTCCTTCCATACTCGATCATGGTGGCAAAATCAACA",
        "CCCACCCTTCCTCTCGTCCTGGTGGCTACGAACGCGTAGGCCCTCACAACGGATTACATGTTCTTAAACAGGTCATCTGACGCCACTCATCCGCTCTAGT",
        "CATGCGCTGGGGCTGCACTACGCTCCTGCAGGTTCGCTACTGCCGGAGTTGCCGGGTGCATTGTCCTTGACTTCAGAGGCGGGGTGCGCTCGACACTAGC",
        "TAGTGCCGAGGTGCTCGGTAGTCCAAACGTCCCCTTCGTACTTACCATTAGATGACTCCGTTTATTCGCCGGTTGCTCCGCCTCAATACTGTGAACCTGG",
        "AGTCAATGCACCAGCACTTTAAACGCCAATTACCTGACAATTTGTAGAGTCAAGCCGGCTAAACCGCCGCTCGAGTCGCCCACGGGATGTTGCAGAGACT",
        "GGGCGTCGTTCGCACAACCGCAGTTAACCTACGTTAGGCTTTGGCAAGCACGATTATCACCTGCCATCCGGAGCGTAATGCGAAGTGCTTCGATGTACTT",
        "GATTGATGATTGCGGAGCGATCGCTAATGTTATTGAGTTTCGCCTGAGCACGTTTGGAGGAGTTAAAGGGGCAAAAGCAGGGAACTCAGTCTATGGATCT",
        "GAGAGCCTTTTATGCTTACATACAGCTGGCACCACACATCGCCATTTTCGCGTCGTTCTGCACAACTTCTTCGGCTTTGCCAGACCAGTACCAATCCCTT",
        "TTCAAAGCCGCTGCCAGGCGCGTGCGCTTATGGTTTGGGCAGTTGCTCGTTTCCCAGTTGGTGGGCACGAGCATGGGTCCTGATCTCAAGAATCATATCG",
        "GCGAAACCAAAGTCGGATACTACTATTTGTTGTTTACGCTTATAAGGTAATCGGCTGTCCCATACTATGGCGTTTATAGAGTCTGATCCGGGGGAACCAG",
        "CAATAGCGGTAACGGCCACCGCGATTGCCAGACTTGGGAACAACGTTCCCGGTTCGGTTCGACTCCGAACAGCGTACACCCGTACGATGGTTTGTGTCGA",
        "GCCCTTCCCTTTATGCACCGTTCGTATAATGGAACTGAAATTTAACCTCCAGTCGACACAGCGATAGGCCCTACGATCTGGTATACTTGTAGCCGCGGCA",
        "GATACAGGGGTCGTTTAACTCTATCACGAGTCCGCAGCAGCAGGTCTTCTACACGGGCAGTAAGGGTTCGACGACAGCTCCGGGTGTCTGCGCACCACAT",
    );

    /// The window across BLAST's first chunk boundary, and in the middle of
    /// a chunk: blastn 2.16.0's lines for both (on these genomes in Ns).
    #[test]
    fn alignments_across_blast_chunks_are_merged_as_blast_does() {
        let queries = Genome::from_seqs([("q10", CHUNK_QUERY)]);
        let line_at = |at: usize| {
            let mut chr = "N".repeat(at);
            chr.push_str(CHUNK_GENOME);
            chr.push_str(&"N".repeat(5_100_000 - chr.len()));
            let genome = Genome::from_seqs([("chr", chr.as_str())]);
            let mut w = crate::blast::Writer::new(Vec::new());
            search(&queries, &genome, &SearchOptions { threads: 2, ..Default::default() }, |_, hits| {
                for h in &hits {
                    w.write(h, &queries, &genome)?;
                }
                Ok(())
            })
            .unwrap();
            String::from_utf8(w.into_inner()).unwrap()
        };
        assert_eq!(line_at(4_998_700), "q10\tchr\t74.719\t1871\t330\t50\t1\t1744\t4998824\t5000678\t0.0\t1146\n");
        assert_eq!(line_at(2_000_000), "q10\tchr\t74.666\t1871\t331\t49\t1\t1744\t2000124\t2001978\t0.0\t1146\n");
    }

    /// Regression: an ungapped alignment skipped in its piece because it
    /// lies in an alignment that one from the next piece then removes is
    /// extended after all, as BLAST, seeing both in one pass, extends it.
    /// mmat dropped it, and with it blastn's fifth line here. A case of
    /// `bench/search_screen.sh repeat` (seed 11816, query q9 from letter
    /// 601): the query, and its genome from 1,048,200 to 1,048,615 in Ns, so
    /// that the second piece starts at 1,048,576.
    const SKIP_QUERY: &str = concat!(
        "GAATTAGTGTTGTATGGATCCAATAGATGACACTTTTGCAACCACTATTGCCAACACTATTGCCAACACTATTGCCAACACTATTGCCAACACTATCGGC",
        "AACACCATATACTTGCCACCACTATTGCCAACACTATTGCCAACACTATTGCCAACACTATTGCCAACACTATTGCCAACACTATTGCCAACACTATCGC",
        "CAACGGTCCACTATTGCCAAGATTATTGCTAATACTACTGCCAACACTATTGCCACACTATTGACGCAACACTAGTGCCAACACTATTGCCAACACTATT",
        "ACCAACCCTATTAATGCCAACACTAATGATACACTATTGCGAACACTATTTGCCAACACTAGGGCCTACAATATTGCCAACACTATTGCCGACACTATTG",
        "CCAACACCAATGCCAACACTACTGCCAGCACAATTGCCAACCTTTGTCAACACTATTGCCTACACTACTGCCATCAGTATTGCCAACAGTATTGACTACT",
        "ATTGCCAACACAATTCCCAAAAACGGTCTATAGCCAACGCTATGGCCAACTTTATTGCCAACACTATTGCCAACACTATTGCCAATACTATTGCCAACAC",
        "TATTGCCAACACTATTGCCAACAAACTAATGCCAACATTATTGCCAA",
    );
    const SKIP_GENOME: &str = concat!(
        "CGGTCCACTATTGCCAAGATTATTGCTAATACTACTGCCAACACTATTGCCACACTATTGACGCAACACTAGTGCCAACACTATTGCCAACACTATTACC",
        "AACCCTATTAATGCCAACACTAATGATACACTATTGCGAACACTATTTGCCAACACTAGGGCCTACAATATTGCCAACACTATTGCCGACACTATTGCCA",
        "ACACCAATGCCAACACTACTGCCAGCACAATTGCCAACCTTTGTCAACACTATTGCCTACACTACTGCCATCAGTATTGCCAACAGTATTGACTACTATT",
        "GCCAACACAATTCCCAAAAACGGTCTATAGCCAACGCTATGGCCAACTTTATTGCCAACACTATTGCCAACACTATTGCCAATACTATTGCCAACACTAT",
        "TGCCAACACTATCTC",
    );
    const SKIP_BLASTN: &str = concat!(
        "q9\tchr\t100.000\t412\t0\t0\t204\t615\t1048201\t1048612\t0.0\t744\n",
        "q9\tchr\t76.555\t418\t65\t13\t42\t441\t1048205\t1048607\t1.66e-77\t284\n",
        "q9\tchr\t76.961\t408\t67\t13\t36\t434\t1048223\t1048612\t7.05e-76\t279\n",
        "q9\tchr\t75.714\t420\t66\t14\t119\t520\t1048205\t1048606\t1.28e-72\t268\n",
        "q9\tchr\t76.567\t367\t51\t12\t38\t386\t1048263\t1048612\t9.80e-68\t252\n",
        "q9\tchr\t77.891\t294\t44\t8\t30\t311\t1048328\t1048612\t1.66e-58\t221\n",
        "q9\tchr\t78.596\t285\t34\t10\t30\t299\t1048340\t1048612\t5.79e-58\t219\n",
        "q9\tchr\t78.030\t264\t36\t6\t30\t287\t1048365\t1048612\t1.05e-54\t208\n",
        "q9\tchr\t73.146\t391\t66\t14\t282\t647\t1048206\t1048582\t1.28e-53\t205\n",
        "q9\tchr\t73.950\t357\t65\t13\t312\t647\t1048209\t1048558\t8.05e-50\t192\n",
        "q9\tchr\t78.367\t245\t31\t8\t30\t261\t1048377\t1048612\t3.42e-48\t187\n",
        "q9\tchr\t75.839\t298\t52\t10\t335\t623\t1048221\t1048507\t3.42e-48\t187\n",
        "q9\tchr\t75.912\t274\t49\t9\t381\t646\t1048206\t1048470\t7.54e-44\t172\n",
        "q9\tchr\t78.804\t184\t22\t4\t48\t226\t1048441\t1048612\t2.02e-38\t154\n",
        "q9\tchr\t72.868\t258\t41\t6\t393\t647\t1048206\t1048437\t8.61e-37\t150\n",
        "q9\tchr\t82.301\t113\t12\t4\t540\t647\t1048208\t1048317\t3.21e-23\t104\n",
        "q9\tchr\t83.871\t93\t10\t1\t45\t137\t1048525\t1048612\t3.91e-22\t101\n",
        "q9\tchr\t95.161\t62\t3\t0\t36\t97\t1048552\t1048613\t1.37e-21\t99.6\n",
        "q9\tchr\t93.651\t63\t4\t0\t46\t108\t1048550\t1048612\t4.76e-21\t96.9\n",
        "q9\tchr\t79.032\t124\t17\t5\t529\t647\t1048221\t1048340\t5.80e-20\t93.3\n",
        "q9\tchr\t83.951\t81\t8\t1\t45\t125\t1048537\t1048612\t2.47e-18\t88.7\n",
        "q9\tchr\t92.727\t55\t4\t0\t30\t84\t1048558\t1048612\t1.05e-16\t82.4\n",
    );

    /// blastn 2.16.0's output, line for line.
    #[test]
    fn a_skipped_hit_is_extended_if_its_container_goes() {
        let queries = Genome::from_seqs([("q9", SKIP_QUERY)]);
        let mut chr = "N".repeat(1_048_200);
        chr.push_str(SKIP_GENOME);
        chr.push_str(&"N".repeat(1_100_000 - chr.len()));
        let genome = Genome::from_seqs([("chr", chr.as_str())]);
        let mut w = crate::blast::Writer::new(Vec::new());
        search(&queries, &genome, &SearchOptions { threads: 2, ..Default::default() }, |_, hits| {
            for h in &hits {
                w.write(h, &queries, &genome)?;
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(String::from_utf8(w.into_inner()).unwrap(), SKIP_BLASTN);
    }

    /// Planted copies, on both strands and in several pieces, are found
    /// where they were put, whatever the thread count.
    #[test]
    fn finds_planted_copies() {
        let mut rng = Rng::new(11);
        let qs: Vec<Vec<u8>> = (0..6)
            .map(|_| {
                let n = 400 + rng.below(800) as usize;
                random(&mut rng, n)
            })
            .collect();
        let mut chr = random(&mut rng, 3000);
        let mut planted = Vec::new();
        for (i, q) in qs.iter().enumerate() {
            let copy = mutate(&mut rng, q, 12);
            let copy = if i % 2 == 1 { revcomp(&copy) } else { copy };
            planted.push((i, chr.len(), i % 2 == 1));
            chr.extend_from_slice(&copy);
            let n = 2000 + rng.below(3000) as usize;
            chr.extend(random(&mut rng, n));
        }
        // a second sequence longer than a piece, with a copy across the
        // boundary between the first two pieces
        let mut chr2 = random(&mut rng, CHUNK as usize - 200);
        let at = chr2.len();
        chr2.extend(mutate(&mut rng, &qs[0], 15));
        chr2.extend(random(&mut rng, 5000));
        let names: Vec<String> = (0..qs.len()).map(|i| format!("q{i}")).collect();
        let queries = Genome::from_seqs(names.iter().zip(&qs).map(|(n, s)| (n.as_str(), std::str::from_utf8(s).unwrap())));
        let genome = Genome::from_seqs([("chr1", std::str::from_utf8(&chr).unwrap()), ("chr2", std::str::from_utf8(&chr2).unwrap())]);
        let mut runs = Vec::new();
        for threads in [1, 3] {
            let opts = SearchOptions { threads, ..Default::default() };
            let mut all = Vec::new();
            search(&queries, &genome, &opts, |qi, hits| {
                for h in &hits {
                    assert_eq!(h.aln.query.seq, qi);
                    h.aln.verify(&queries, &genome).unwrap();
                }
                all.push(hits);
                Ok(())
            })
            .unwrap();
            for &(i, pos, rev) in &planted {
                let best = all[i].iter().find(|h| h.aln.target.seq == 0).expect("found");
                assert_eq!(best.aln.reverse, rev, "query {i}");
                assert!((best.aln.target.start as i64 - pos as i64).abs() < 20, "query {i}: {:?}", best.aln);
                assert!(best.aln.query.len() as f64 > 0.9 * qs[i].len() as f64, "query {i}: {:?}", best.aln);
                assert!(best.evalue < 1e-50);
            }
            let across = all[0].iter().find(|h| h.aln.target.seq == 1).expect("found across pieces");
            assert!((across.aln.target.start as i64 - at as i64).abs() < 20);
            assert_eq!(all[0].iter().filter(|h| h.aln.target.seq == 1).count(), 1, "{:?}", all[0]);
            runs.push(all);
        }
        assert_eq!(runs[0], runs[1]);
    }

    /// A real case for the one-hit tasks: 360 letters of P. rapae
    /// (LR990591.1:2198441-2198800, letters 441-800 of the benchmark's
    /// piece LR990591.1_2198001-2199000) and 2,500 of P. napi around its
    /// copy (FR997694.1:620801-623300 of ilPieNapi1.2), in the case the
    /// assemblies give them.
    const TASK_QUERY: &str = concat!(
        "aattaaaagccgcccgcgcggccaataataatagcagtaGCAATAGAcagattagggtaaaaaaccgccttcaccggggaaggcgaggacctttacttcg",
        "cacttcgctcactccagtgagcttccgtcctgcccttcaggcgattgacccccccgcgacggcccaagccgaggttcgagtctcacaggagacgcccttg",
        "cgcgagtcgcgggaaaccccccctttccggctgagctaagctcgccaaacagcccgtgctgagctgtaaaggcccttaaggccaacagcgagattccatt",
        "caaaaaaaaaaaaaaaaaaaaaaaagcttcGAACACGTGCACATCGATATCGTTGGTCCG",
    );
    const TASK_GENOME: &str = concat!(
        "TCGGGATAGATGCGAGTGAACACAGCTGGTGGTATCTCAGTTGTTCCTTAGTTCACTCCGCTCAGCCCATCAATGAACCCTTGAAAACGGAAGACATCAG",
        "ATAATTGAGGAGATGGCAGTTTTGTCCTTACTACTCTACTATAAGAATGTGAAAAATGAAGTTAGACAagacaaaattgttttaatttttcttttaaatt",
        "tgtaaaattttaatcatattaatgcaataattcttaatttatgattgttgttaaattaagtatgtttatttatttattgaagcttaccacatcatacata",
        "ctATATTACGGTATATGTTAAAACCTCTTTTAtctaaaacaatacaataaaaatatatcaaataaaataaaaataccagccATATTTGTTAAGCAGAAAA",
        "AAATGAATTagaatgtatttataaattgataacattacattaaatGGGTTTAAATCAATTATGAAACAGTTAATAAAACATCGAGTAATACAAACATGAT",
        "TTATTCAACATTTTTCAAAAGCCGTCCGCGCAAATAAGTCTACCTCAGATTAGGGTAAAAAACCGCCTTCAGCGGGGAAGGCGTGGACCTTTACTTCGTA",
        "CTTCGCTGACTCCAGTGAGCTtccgtcctgcccttcaggcgattgaccaccccgcgacggcccaagccgaggtccgagtctcgcaggagacgcccttgcg",
        "ctagtcgcAGGAAAACGCCCATTCCGGCCGAtctacgctcgccaaaacagcccgagctgagctgtaaaggcccttaaggccGAGCGAGATTCCATTCAAG",
        "CCAGTTAACTGTTCAATTATCAAGAAGCTATATTGTCATTGACGCAATAATGTAAgtgtacattttaaattataattaagttattaatgAAATGGTGCAC",
        "GCAGTGCTAACGGGAAATTGTCGTAACTTATAAGTGAAAGTATGTGCGTTTACTGCCTTCATTgagtaaagatttattttcgttttattAACATTGACTC",
        "GTAGTAAAAATCTTATATGATTATAACTCTATTCTTTTATAAGTCAGAAAATCACATGTATCGGtcggtaaaaaaataatttgtagaaACAATCAAATAG",
        "AAATTGAATTAGTCAAAtactttgaatttaaattaaatttaacttccGACACTTATCGGAATGAAGTTCTAGTTCAACTTGCGTAATTCCTAATTAATGT",
        "GTTTTGAATGTAAAGTAGGTACTCATTATTGTCACTAACgttcatttattttctaaacgTCGTAAGTCAAACTATATTTTAGAAAGATACGaattctaaa",
        "ttaataattattatttcacgtTTCCAAAAATGTAGTGAAATTCTAAAGACAatggaattttttaaaaactaatggatttttttaaagattattgATTTTG",
        "ATTCCGTTATAGTGAAATAACATaacgattatttatatttagatcaagaatatctttaattaaagtGTCGAAGccctatttgtttaaattttattaaaag",
        "gaaaACTCTTCGCAAATCCAATTCTAGTGAAAGTTGTTATGAGAACTTGTAACACATTTCAAGTTGATGTGAATACCGTAAGTTGAATTATATTTGCGTA",
        "TAGTTATAGGCTGTGAAAGGCCGATAGGGTTTATATGATAGCCATTTCGAGACGAAAGCGTTTTTAGAATCTGTGTAACGGAGTCTGTCTTCAAGGCTAT",
        "GAAAATGCAGTCAATTAGTTCAGGAAGGAGGAGATGGTCTCCGAACCCAACATCATGCTAGACTGAGAGGGAATGGGAGAAGCCTGTCCAGAAGGCATAT",
        "ATCGGAATACGGGCGAGATATCGCTGGAAAGACGCCGTAGACTTGCGCGAGTTCTTTGTCACCAATTGGCAAACAGCAGTGGAAGATCGAAGGGCGTTCT",
        "CTTCTCTCGTAGCTCAAAACTCACGTCACGGTAGGACAGAGGACTAACCAAGTCTAGTAATGCTCGGCTTACTCAAAaattttaagatataaaatgaaaa",
        "caaaatataaatgtacctACTCATAGATTCAGAGTTAAACCAATTTaactataactttaaaaaaaaactataagcAGACTTTAGAGGTTTTGTTATATGC",
        "TCTATCATCTATAGTTTATAGAAGTAGAGTATTTTAGATATTACGTCTTAAACGCTTTCGTTACAAACATGTCCATGTTTTACAACtgttaatttctttt",
        "atgCCTAGAAAGATATAATGCCTACTTTATAAATGCCTAGAAAGTATGAAAgtatacattaaaaacatatgTGTTCTTTTTATGGTATTTTTAATCAACG",
        "AGGGATGGTGAAAATTGGTATTGTTTGAAAACTTTAGAAAAGGTTTTCGTGGAACACGGAATATTAGTTTTACACAagcttgtttaattttaattttttt",
        "tttttttatttggaccacaaaattaggacaaacacatgatataaactaatttaataaattaaattaataaattaaattaatcttattaaattaatttaat",
    );
    /// Four short pieces of [`TASK_QUERY`] (letters 41-72, 131-175,
    /// 201-224 and 301-360) for blastn-short.
    const TASK_SHORT: [&str; 4] = [
        "CAATAGAcagattagggtaaaaaaccgccttc",
        "tgcccttcaggcgattgacccccccgcgacggcccaagccgaggt",
        "cgcgagtcgcgggaaaccccccct",
        "caaaaaaaaaaaaaaaaaaaaaaaagcttcGAACACGTGCACATCGATATCGTTGGTCCG",
    ];
    /// `blastn -task blastn -outfmt 6` (BLAST+ 2.16.0) on these.
    const TASK_BLASTN: &str = concat!(
        "q\tchr\t91.829\t257\t17\t3\t48\t303\t546\t799\t3.29e-103\t360\n",
        "q\tchr\t100.000\t11\t0\t0\t197\t207\t1842\t1852\t0.38\t21.1\n",
    );
    /// `blastn -task blastn-short -evalue 0.6 -outfmt 6` on the short pieces.
    const TASK_BLASTN_SHORT: &str = concat!(
        "s0\tchr\t100.000\t25\t0\t0\t8\t32\t546\t570\t5.12e-11\t50.1\n",
        "s0\tchr\t100.000\t9\t0\t0\t16\t24\t1067\t1075\t0.18\t18.3\n",
        "s1\tchr\t97.778\t45\t1\t0\t1\t45\t629\t673\t2.24e-20\t81.8\n",
        "s2\tchr\t100.000\t8\t0\t0\t6\t13\t658\t651\t0.51\t16.4\n",
        "s3\tchr\t94.737\t19\t1\t0\t1\t19\t2412\t2394\t1.03e-04\t30.2\n",
        "s3\tchr\t100.000\t14\t0\t0\t12\t25\t2407\t2394\t4.07e-04\t28.2\n",
        "s3\tchr\t100.000\t14\t0\t0\t11\t24\t2407\t2394\t4.07e-04\t28.2\n",
        "s3\tchr\t100.000\t14\t0\t0\t10\t23\t2407\t2394\t4.07e-04\t28.2\n",
        "s3\tchr\t100.000\t14\t0\t0\t9\t22\t2407\t2394\t4.07e-04\t28.2\n",
        "s3\tchr\t100.000\t14\t0\t0\t8\t21\t2407\t2394\t4.07e-04\t28.2\n",
        "s3\tchr\t100.000\t14\t0\t0\t7\t20\t2407\t2394\t4.07e-04\t28.2\n",
        "s3\tchr\t100.000\t9\t0\t0\t2\t10\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t3\t11\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t4\t12\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t5\t13\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t6\t14\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t7\t15\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t8\t16\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t9\t17\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t10\t18\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t11\t19\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t12\t20\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t13\t21\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t14\t22\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t15\t23\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t16\t24\t2059\t2067\t0.39\t18.3\n",
        "s3\tchr\t100.000\t9\t0\t0\t17\t25\t2059\t2067\t0.39\t18.3\n",
    );

    /// A case for BLAST's containment tree, from the fuzz cases
    /// (search_fuzz.py short, seed 126: its q0, and 300 letters of the
    /// genome around q0's copy): blastn-short, with ACT repeated along 30
    /// letters of the query, 3 letters off its 30-letter copy. The
    /// traceback of the hit at 52-61 runs on, over a gap of 6, to the
    /// copy's end, which the copy (better) holds already: BLAST keeps it in
    /// the list but out of its tree, so the hit at 55-64, inside it, is
    /// still found; the purge then cuts it back to 52-61.
    const TREE_QUERY: &str = "TTGGGTGCAACGAGAATTTTTCCCAATGTGTCTTATACTACTACTACTACTACTACTACTACTACTAAGTTTGCGAACACCGATGAA";
    const TREE_GENOME: &str = "\
ACCATTTGAGGGCTTCAAAGCCACAACCCGAAAAGCAGCTCAACACAAAGAGGAGGTAGCGCTTGATCTAAGGTGCAATGTATATGTTTGCACGTGTTCA\
AAATCCTCGATCCGAAAAATAAGTCTGCAGCTGCCCCCACACACTGCGCTTGATCTAAGGTGCAAAGTAACTACTACTAAGTTTGCGAACACCGATGAAA\
ACATTCAGTTTTTACATGTGTGACGTTCACATACTTCTCGATTTCGCTACGGAGTGCCAAGTATCAGCCAATTGTAACCCGGGACTTCTTAACCTTGACT";
    const TREE_BLASTN_SHORT: &str = "\
q0	chr	100.000	30	0	0	58	87	170	199	2.09e-14	60.0
q0	chr	100.000	10	0	0	37	46	170	179	0.018	20.3
q0	chr	100.000	10	0	0	40	49	170	179	0.018	20.3
q0	chr	100.000	10	0	0	43	52	170	179	0.018	20.3
q0	chr	100.000	10	0	0	46	55	170	179	0.018	20.3
q0	chr	100.000	10	0	0	49	58	170	179	0.018	20.3
q0	chr	100.000	10	0	0	52	61	170	179	0.018	20.3
q0	chr	100.000	10	0	0	55	64	170	179	0.018	20.3
q0	chr	100.000	8	0	0	36	43	172	179	0.28	16.4
q0	chr	100.000	7	0	0	4	10	72	78	1.1	14.4
q0	chr	100.000	7	0	0	4	10	159	165	1.1	14.4
q0	chr	100.000	7	0	0	16	22	120	114	1.1	14.4
";

    /// A case for the preliminary e-value test, from the fuzz cases
    /// (search_fuzz.py repeat, seed 61: its q13, and 400 letters of the
    /// genome around its copy on the minus strand), at `-e 0.004`: with
    /// blastn's scores of 2 and -3, the cutoff (29) is odd and the e-value
    /// rounds 29 down to 28, which misses 0.004, so BLAST drops the
    /// preliminary alignment scoring 29 before the traceback, which would
    /// have made it 955-1111 scoring 30, e-value 0.001.
    const REAP_QUERY: &str = "\
TCTCTCTTGGTGGTCAGGGCAGAATGCTGTAGTCCACGCAAGCCTGTACCTTGCGCGCCCGTTATTGCTATTGGAGGGCAGAAGCTCGTACAGGCTATCT\
CATTTAGCTGGCATTGGTGCGAAATCCATTATACTAATTAGCATTGGGCATTAGGCCCCTCTTTCCATCACCGAGCTACCCGTCTGTAATTATAAGCATG\
CTCTACGAATATGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAAT\
GGGAATGGGAAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGATGGGAATGGGA\
ATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGGGAATGG\
GAATGGCCCTGATCTAACCTAACGTAACCTACCCCAACCTCCATAACCTAACCTAACCCAACCTGATTTACCCTAACGTAACCTTACGTAACCTAACCTA\
ACAGAACCTTACCTGACTTAAGCTAGCCTAACTTAACCTGACCGAACCTAACCTAACCGAAACTGACCTATCCTAACATAACGGAACCTAGTAGCCCCTA\
ACCTATCCTATTGCGTTTGGTAAATATCACCTACTTTCACCCCGGCCGTTTCTTCTGATATTAGGGAGCCTCACATGCTCGTCCCTGAGCGTGCCGTCGG\
CTCCTCACACGTCTATCGCTCGTCAGGAGGCAATGCGCTTGTCGCGCCTTCATATTCACTTAACTAGCTTCTAGGCTCAATCAAGACCATCGTGCAGTAT\
AGTCGTACGCGTTGATATCACTCTTTGTTTTAAAACCGCGTCCTTTTGGTGGGATTGGATTGGCGTGGTTTAGATTGGATTGGACTGGATGGATTGGATT\
GGATTGGATTGGATCGGATTGGATTCAATAGGATTGGATAGGATATGATTGAACTGGATAGGAGTGGTTTGGCTAGGAGTGGATTGGATTAGCTGATTGG\
ATTGGAGTGGATTCGCTTGGAATGGACTGTGTTGGTGTGAATTGGGATGGATTGCAGTGGATTAGCCTTGGATTTGATTGGATTGGATTGGAGTGCACCG\
CGATAGGACGAAGTGGATTGAGATTGTATTGGACTGGATTGGTTGGAGTAGATTGGATTGGACTGGAGTGGATT";
    const REAP_GENOME: &str = "\
AAACTGACTCCCGCCCTATGTCTAGGCTGAGTTAGTCATGGAAGAGCAGAACTGGTAAGTTAATTTCCGTTACGGGTCTAATAGTTGTGAGCAGTACTTG\
TACCTCGATGGAAAGAATGCCCGGTATGTATAATCCTCAGTCCACTCCAATCCCATCCATTCTACTCCAAACAATCCAGTCCAATACAATATCAATCCAC\
TTCGTTCTAGCGCGGAGCCCTCCAATCCAATCCAATCAACTCCAAGGCTAATCCTCTGCACTCCATCCCAATTCACACCAACACAGTACATTCCCAGCGA\
ATCCAGTCCAATCCAAACAAGGGGGCCTTATGCCTATGCCGAAGCGGAAGCCGAAGTCGAAGCAAAGCCGAAGCCTAGGCCGACGCCGCTACTCCCTACT";
    const REAP_BLASTN: &str = "\
q13	chr	91.061	179	16	0	1094	1272	319	141	6.96e-71	251
q13	chr	66.102	177	44	6	1028	1190	312	138	2.78e-06	37.4
";

    /// A case for the order of alignments cut back by the purge of common
    /// endpoints: one of the 2,000 pieces (LR990601.1_3221001-3222000) and
    /// 3,000 letters of P. napi (FR997714.1:8850001-8853000). Two
    /// tracebacks give the same alignment by two paths, both cut back to
    /// where a better one ends; they tie, and BLAST keeps the one its array
    /// holds first, the one it cut last (72.794% identity, not 73.529%).
    const ORDER_QUERY: &str = "\
atttctgaatctgtttcatgatcattttttaaatctaataggcatatttgcctattagatttaaaaaatctagatagtgatcagcctccagtgcctgaca\
cacatcgtcgacttttcgggtctaagacatgtcggtttcctcacgatgttttccttcatcattcgagcaaatgttaaatgcgcacatagaaagaaagtcc\
attgcacagccgggggattgaacctacgacctcaggtatgagactCGCACGCTGAAcgctaggccaacactgcctGCCTAAAACACGCGTCGAATAAGAc\
gccttatttattaatgataatgttCACTACATTAATATTGTGAACACTACTAAGGTTCATTATAACCAAGTCAGTGCATAGAGGCAGCGATGATTGAAGG\
GTagcagtaaaaaaaatctacaattatttttatagatcttGAGtccttattattaaacaaggGCTAACATTATTGCGCGAAAGAGGAAAATTATCACAAT\
ACCTTTTTATAATGAACATTAAAACACTTTACGAATAAAAATCCGGCGATAAACATAAAGCCCGCAAATTATTCGATTCAAAGGAATTCCACTAAAAGGA\
ACGGAAAGTAACACAAAGCTTTTATATCTCTCTGTCTTGTCTTATTGTCTTCAAGCTTCGccgatatatgtattaaacctTTCTCTTGGGCAGGGGCGGA\
TTTACTTAAGGGCTTTTTCGACTGCAGCCGTGGAAACATAACTGCCCACAGAAAACAATACGtgatcttttaaataaaaaaatccaatcaCAATTTTGGC\
ATCCCTGTGATCAATCAAACCGTGTGCGATGCGCGTCAATAGCACGAAAAGGGGAATTCCCCGTCGTTTGTTTTCGGTCAGTCTATTTTTTCGCGTGTGC\
GTCTATTACTTACCCGTTATAGCCCCAGACATTTACGATCCGTCCATGCTGTTGGGTAATCTATACATGCATTTAATTTCAACCAGCATGAAGCAACGTG";
    const ORDER_GENOME: &str = "\
GTCCTGAGGGGACAATGAAGCGGCGAATCGCTTTTGTGTCACAATTCTCGATGTATCAGTCGGAGGACCATGACGATGATGACGACGACGAGGAAGAGGG\
GAAGACGGGCGAGGTGGGGTCGCTGGAGGAAGCGGTGGCGCTAGCTCGCTCGCGGCTCGCTGCCGGCGCGTCGCAGCCGCATTCGCACGACAACGTCGAC\
GCCGAAGAGAAGGGATACGCGGAGGCGAACATGCCGGCCTACGGAGACCTCATCGAGCCGGAGAACAAGGCTGGGAGCGACGGACCGGTGAGTTGTTGCG\
CTCGATTCGCGCGTCAGTGGGTGATGGCGTATCGTACGATGCGCGCGCGCCATGACCTTCGAGGAGACAGCTGACGAGTGCTACCTAACAGTGTGCGAGT\
GCTGCGGTTTCAGCGCCGAGACGTCGCTATTGTACCCCGTACGTTTCATTTCACGGTAGTTTACAGCGGGGGACATCACAATGCCCTTCGTGAGTACGCA\
AGCCTCTATGCCCGTGTGCTAAcagcttaaaaataatataatttgtttgagTCTGTGCCATtcacttatatttttatttaatcaagtGTCTCTTAACTGA\
CTTACGTTCCATTAATAGTTTCTTTAGTGTTTTAATTCGCgctaatacataatttatttcgtaatcctacagctaacataaattatatataataacaaac\
atttacactgaaaatatagccagagatggaatacataattcATTTAACTACAAAAAGTAATATCGCATTCCAacgtttaattaaacataatgaTAACCAA\
CAGGTgataaatactaaatttttatgcacatttattatatcttataaaacatcaaatttaagtaatttttcgTACTTTATTTAGTTGACTTTGCCCACCA\
ATTAAGGCGCAACaggtttataaaaattggCTGTCCTCTATTTGGAAACAAGTTGAATTTTTTCCTACCTGCGTTTTATTTACGTATCTTTAAACATAAA\
GATAAAATGTCTAAAGATAAAACGCTTATacattaaatcttatttaatctaattaaaataaaataatattctgcATTTCCAACGAGAACGACGCACTTCT\
ATAAATTAGCGCTCGCTATTTGCCGTGGATGGCTAATCACGATGAATCTAAATGAACAATTCATAAGCGTTTATTAACCTTACCTTTCCTTACCTCACCT\
TACCTTAATTTAAACAAGCAAGGCTTTTAAGTAGAACGACTTCGGGGTATGTGGCTATATAACAaccaaatattttctttatattttgtttgattgGCCA\
TTTTCTAACATCAATCAAATCTAGCTTCAACAGCTGTCATGCTTGTGGCGTGTGTGTTTACTGTATAAAGTTTGACATTTTTGACAATACTTAAGGCAAG\
ACTGTGACTTAAGATAATTGGAATTCCTGTCGTAGTTTCTAGAAAACGAGCGATGGCCACAAGAGTTAGAGTCGAGGCTTAGCATTTTATATCAAATCTA\
GtacgttttttattaactcaagtcatacttagcgctaagtgtCGACTCTGAATCtcatatagattttttaaatcacttataacaattaacaatatcacgg\
agcagtgttggcctagtggcttcagcgtgcgactgtcgtacctgaggtcgtaggttcgatccccggctgtgcaccaatggactttctttctaccggcatg\
tcttagacccaaagagTCGACAGCGTTTgacaggcactggaggctgatcacctacttgcctattagatttaaaaatgatcatgaaacagattcagaaatc\
tgatttattattttttataacatcacTACTACGCTAACATTCCACGTATTAATACACTTTGTTGAAATgggtttacattttttttggatgttttgtatat\
attcATACACTTCATAAATGTTTCTTCGAGTGTCGAATTTTCGTTCTAttcagtttttgtttttattgaatattacaCTATCGCCCAttatgatatataa\
ataaatctactaTAATTGTTGCACTATCTGCGCTCGCGACAAACCATAGATAGGTATAAAATTCCACTTTATTAGGTGCATATGCTTCAGTTACAGTTAT\
GAACGCAATAACGTTATATATACAGTATGTATGTTATAAGACGAAcatctattaaatatttagtacataaacaacccaaaataatataaagaattcaaat\
cataaaaaaataatttatgtaacgtTTGCAATTAAGATACTTAACAATCAGGTTGATTGCCCCAACCTTTTAATACGATTTACCCTCGTGTACCCTCTAG\
ATACCCCAGGAATCCCATCATTTCATTTAACCCTCCATTCCGgagaacgcgttttggccaaatttcaaaatttattttaaatatcttttctatgttatgt\
ttgcctttaagtgcttctcatataaaaattggctttttatttttcttatacaaATGTATTAGTGTACCGAGCGtgggcaagcttttataaataaataatt\
caatcatTATCGAACGTCTACATTACAGTATAAacgtatattatgtaaaaccaTTTAAAAACCTTCTATTTTTCTATATCAATGACAGGCCTTAAGCAGT\
CGTGCGTGCAGGTAACTCTATCCTGAAGCTCAAATTACACTCTAACCACATTGGTTTTGCAATTACATTAAGATTATTAGAAGCCTTCAAACATGATACC\
GCGTCTTTCCCTTCGTAGCTAAGCGCGTAGCGTGACGTAGGGTACAAATGAACgttgacaataataatttttcaagcgGCTTATACCATTTGAAACTCGG\
TGTTGTTCATTTGCAAGGATATTTGGAAAGGGTGAGTTTTGTGTGATATTGTGAATACTAAAATTTggttaatttaaatgatttagtACTGTCAATTCTA\
CTAGTCGATTGAACATCAGAATAATGAGTGATTATATCGTTATTAAATATGGTTTTTAAGTAATACGTTTTAGGGATTTCGATTTAGGATTTATATTGAG";
    const ORDER_BLASTN: &str = "\
q96	chr	88.043	92	5	3	187	273	1692	1602	3.23e-27	109
q96	chr	72.794	136	9	3	1	136	1799	1692	8.66e-22	91.5
q96	chr	95.652	23	1	0	45	67	1753	1775	1.67e-05	38.3
q96	chr	94.444	18	1	0	58	75	1574	1557	0.009	29.2
q96	chr	100.000	12	0	0	24	35	1563	1574	0.37	22.9
q96	chr	100.000	11	0	0	518	528	636	626	1.3	21.1
q96	chr	100.000	11	0	0	550	560	991	1001	1.3	21.1
q96	chr	100.000	11	0	0	616	626	2479	2489	1.3	21.1
";

    /// `blastn -task megablast -outfmt 6` on [`TASK_QUERY`]: the query's
    /// copy, by the greedy extension.
    const TASK_MEGABLAST: &str = "q\tchr\t91.829\t257\t17\t3\t48\t303\t546\t799\t7.35e-102\t355\n";

    /// A case for megablast's ungapped X-drop, which blastn leaves at 0
    /// and BLAST then takes as the ungapped cutoff (13 here, not the 11 of
    /// 20 bits): one of the 2,000 pieces (LR990601.1_3293001-3294000) and
    /// 1,400 letters of P. napi (FR997699.1:5557801-5559200), at `-e 1e-12`.
    /// The ungapped extension runs further with the larger X-drop, which
    /// moves the middle of its hit, where the greedy extension starts:
    /// from there it passes the cutoff, and the traceback gives the line
    /// below. With an X-drop of 20 bits (`blastn -xdrop_ungap 20`), blastn
    /// gives no line.
    const XDROP_QUERY: &str = "\
AATATGCTTGTTTGTTGAAGGCATCGCTATCACAGCCACCCACTCGCTTATTTACTTTACGCCTCCTCTTCGGACTTTATATAATGAATTGATACATTCA\
CAACAGTATTATGCCCATGCTAAGTGATTATTCTTGATGgtgcaattaataaaatatgatttgatTTTGCTCCATgtttaatctaaaaaatagCGTAGcg\
aaaagttaaatatattttattttatttgtttctaaaatgtatgataaaaGGTAGCCACTAATCATATATGttaccaataaataaaaaatacaattaaaat\
ttatacaagataaaataaaatatgtacaatatttaagCACAATAAAATTCCAGGACTACATCGGATTTGATTCGAGAACAGCGATCTCTTAATagttttt\
tctgtttatatagtattttttaatataaaatataatatgacccatggacactcatatTGCCAGAAttgctcgcaagtgcgttaccAGCccaaaataactt\
aatataataaaatgcgtTTGTTGGTCAAGTTGATGGGTGTTCTTCTCTGGGCGAGGCGGCGACGTTCTTTGGAgttaatcactacatattataaaacaaa\
gtcgctttctctgtccctatgtccctttgtatgcttaaatctttgaaactacgcaacggattttgatgcggtttttttaatagatagagtgattcaagag\
gaagggatataagtataaacatataacatccattaaatagtgaagaagtactgttatttttgaggtttctaatgtgatgtcgtaaataattacatttttt\
ccgcttacattgcaaacgcaggctgaaccctacgagttttatcaaaataatgtactaagtattgtacacattgaaaaggtctacagaaaagtccgtgatg\
gtatatgtctatctcttatggataacccacatttttatattcaacgttcacagattttctgtagtgtatttactatcagcattgcacccgtgcgaagccg";
    const XDROP_GENOME: &str = "\
GGGAAACGTTCCCTTCCAGTTGATCTCATCTAATATGTCTATTACTCCGTCCCCAGACCCCACGATAAGGCAGCCATCGTCCATTATCATTATTGTCTCA\
ATGCCTAAAACATAATCAGTCAGCGCTTACGGATTTGTCCTTACCATGTATCACGcgatataaaaactaaatcagtcttactatatagaataaataattt\
gtagttACTGgtttgtctcttttcatcacaatgTTAACACGGCTTAATGGAAAGAGAATTAATTTAGTTACCCgtgaaataatttagtttttaagaatAA\
GTGAACTGTAAATTTTGGTATAGCCTTCTAGATAAAGTAAATTGGAAATTCTAGATAAAGGAACTGCTGTGCAAGTGTTATTCAGATAAAATTGCTTATA\
CTTCCGTGATAAACAGTCATCGATCGAAATTTCTCACTgactattaatatataataaaagtaaatgacaaaaaagttttctgtagaccttgtGTAggtac\
ttagtacattattttgataaatctcgtagggttgagcctgcgtttgcaatgtaagcggatttttttttaatatttacgacatcacattagaaacctcaat\
ctcgatggatgttattatatatatatatataaaccttcctcttcaatcactctatctattaaaaaaccgcatcaaaatccgttgcgtagttttaaagatt\
taagcatacatagcGACAAAGATAGTGActttttttatactatgtagtgatagtaaaattcaaagtaaaaaataataagtgacttaagagagagagagag\
agagacagAGTGACATTACCTTGACTGTAGCATAAAGACTCGGGTCGTTTTCCTTTCTTCCATGGACCGCATTTTGCCAAACAGCCGAGTAAAGATGGCT\
TGCAATGCGACACATCTTCCATTGGATCCGGAGGGTAGTTTAAGGAGAATTTTATCATATCACCCGAtctataaacatattttcttgtactTTGTTGGTC\
GCGTATCCATGCAAGTAAATCAAAGCAATTCactaatattcaaatatattaagagGCTGCAATAATAGCTAGCAATAGTTtcagttttgtttaaatttaa\
tcaaaatattttatatataaatcattaGTAATTTTTAGAAGTTCCATTGTTACGTTGTTCCAGCTATCCCATAGGAGTCATCGTGGCTGATCGCAATGCA\
GCGTACACTCCGACGCAATTTTCCTAATGTTACATCGACAACATCTAGGTTCTTGCTCGCCGCACGAATATTCCATACTCGAAGGTTCGCTAGAATCAAG\
AATAGgcaatcttttaaaaaaagcttATCTAcacttattaacattaaagacccacataaaaatgtaatacttCGGacctaatactaataatatgttcgat";
    const XDROP_MEGABLAST: &str = "q\tchr\t80.351\t285\t24\t22\t578\t861\t751\t498\t4.50e-51\t187\n";

    /// blastn 2.16.0's output for its one-hit tasks, line for line: the
    /// query's copy and an 11-letter hit for blastn; for blastn-short,
    /// hits of 7 to 45 letters, a poly-A stretch among them, many with the
    /// same score; the cases of the containment tree, the preliminary
    /// e-value test and the order of cut alignments; and megablast's, on
    /// the query's copy and on its ungapped X-drop.
    #[test]
    fn one_hit_tasks_give_blastns_output() {
        let genome = Genome::from_seqs([("chr", TASK_GENOME)]);
        let names: Vec<String> = (0..TASK_SHORT.len()).map(|i| format!("s{i}")).collect();
        let cases = [
            (Task::Blastn, Genome::from_seqs([("q", TASK_QUERY)]), &genome, None, TASK_BLASTN),
            (Task::BlastnShort, Genome::from_seqs(names.iter().map(|n| n.as_str()).zip(TASK_SHORT)), &genome, Some(0.6), TASK_BLASTN_SHORT),
            (Task::BlastnShort, Genome::from_seqs([("q0", TREE_QUERY)]), &Genome::from_seqs([("chr", TREE_GENOME)]), None, TREE_BLASTN_SHORT),
            (Task::Blastn, Genome::from_seqs([("q13", REAP_QUERY)]), &Genome::from_seqs([("chr", REAP_GENOME)]), Some(0.004), REAP_BLASTN),
            (Task::Blastn, Genome::from_seqs([("q96", ORDER_QUERY)]), &Genome::from_seqs([("chr", ORDER_GENOME)]), None, ORDER_BLASTN),
            (Task::Megablast, Genome::from_seqs([("q", TASK_QUERY)]), &genome, None, TASK_MEGABLAST),
            (Task::Megablast, Genome::from_seqs([("q", XDROP_QUERY)]), &Genome::from_seqs([("chr", XDROP_GENOME)]), Some(1e-12), XDROP_MEGABLAST),
        ];
        for (task, queries, genome, evalue, want) in cases {
            for threads in [1, 2] {
                let mut opts = SearchOptions { threads, ..SearchOptions::for_task(task) };
                if let Some(e) = evalue {
                    opts.evalue = e;
                }
                let mut w = crate::blast::Writer::new(Vec::new());
                search(&queries, genome, &opts, |_, hits| {
                    for h in &hits {
                        w.write(h, &queries, genome)?;
                    }
                    Ok(())
                })
                .unwrap();
                assert_eq!(String::from_utf8(w.into_inner()).unwrap(), want, "{task}, {threads} threads");
            }
        }
    }

    /// `search`'s output as blastn -outfmt 6.
    fn tabular(queries: &Genome, genome: &Genome, opts: &SearchOptions) -> String {
        let mut w = crate::blast::Writer::new(Vec::new());
        search(queries, genome, opts, |_, hits| {
            for h in &hits {
                w.write(h, queries, genome)?;
            }
            Ok(())
        })
        .unwrap();
        String::from_utf8(w.into_inner()).unwrap()
    }

    /// Each query is searched as if alone: one search of all the queries
    /// gives what a search of each query gives, for every task. The
    /// queries are neighbouring pieces of the genome, changed a little, of
    /// 60 to 6,000 letters (so megablast's lookup words differ between
    /// them), with more copies of their ends in the genome. The batches
    /// ([`SearchOptions::batch_letters`]) change nothing either.
    #[test]
    fn queries_are_searched_as_if_alone() {
        let mut rng = Rng::new(0x005e_a10e);
        let mut g = random(&mut rng, 40_000);
        let lens = [60, 1200, 120, 6000, 300, 4500, 90, 2000];
        let mut seqs = Vec::new();
        let mut at = 1000;
        for (i, &n) in lens.iter().enumerate() {
            let piece = g[at..at + n].to_vec();
            seqs.push(if i % 2 == 0 { mutate(&mut rng, &piece, 25) } else { revcomp(&mutate(&mut rng, &piece, 12)) });
            at += n;
            // more copies of the piece's two ends, one of them reversed
            for end in [&piece[..n.min(80)], &piece[n - n.min(80)..]] {
                g.extend(random(&mut rng, 300));
                let copy = if rng.below(2) == 0 { end.to_vec() } else { revcomp(end) };
                g.extend(mutate(&mut rng, &copy, 10));
            }
        }
        g.extend(random(&mut rng, 1000));
        let genome = Genome::from_seqs([("chr", &g)]);
        let names: Vec<String> = (0..seqs.len()).map(|i| format!("q{i}")).collect();
        let queries = Genome::from_seqs(names.iter().zip(&seqs));
        for task in Task::ALL {
            let opts = SearchOptions { threads: 2, ..SearchOptions::for_task(task) };
            let all = tabular(&queries, &genome, &opts);
            let each: String = names.iter().zip(&seqs).map(|q| tabular(&Genome::from_seqs([q]), &genome, &opts)).collect();
            assert!(!all.is_empty(), "{task}");
            assert_eq!(all, each, "{task}");
            // in batches: each query on its own (1), two or three together,
            // and a batch the 6,000-letter query starts
            for batch_letters in [1, 1500, 7000] {
                let o = SearchOptions { batch_letters, ..opts.clone() };
                assert_eq!(tabular(&queries, &genome, &o), all, "{task}, batches of {batch_letters}");
            }
        }
    }

    /// Queries apart are seeded as if alone: megablast's lookup words
    /// are each query's own size, an approximate extension reads only
    /// its query's strands, and no pair of words can join two queries.
    /// One batch: one lookup for all, extensions across queries.
    /// megablast's scan passes over lookup entries by the letters around
    /// their word ([`Stride::flank`]) and loses no hit by it: the same
    /// output as without, with queries apart (8-letter lookup words in the
    /// small table, which reads a query's ambiguity code as its low two
    /// bits, and 11 for the longest query) and in one batch (11), on copies
    /// with changes near their words and ambiguity codes in both.
    #[test]
    fn the_flank_filter_loses_no_hit() {
        let mut rng = Rng::new(0x00f1_a24b);
        let n0 = 30_000;
        let mut g = random(&mut rng, n0);
        let iupac = |rng: &mut Rng, s: Vec<u8>| -> Vec<u8> {
            s.into_iter().map(|b| if rng.below(150) == 0 { b"NRYKM"[rng.below(5) as usize] } else { b }).collect()
        };
        let mut seqs = Vec::new();
        for i in 0..25 {
            let n = if i == 0 { 5000 } else { 150 + rng.below(1200) as usize };
            let at = rng.below((n0 - n) as u64) as usize;
            let piece = g[at..at + n].to_vec();
            let q = if i % 2 == 0 { mutate(&mut rng, &piece, 30) } else { revcomp(&mutate(&mut rng, &piece, 30)) };
            seqs.push(iupac(&mut rng, q));
            for every in [12, 25, 50] {
                g.extend(random(&mut rng, 200));
                let copy = mutate(&mut rng, &piece, every);
                g.extend(iupac(&mut rng, copy));
            }
        }
        let genome = Genome::from_seqs([("chr", &g)]);
        let names: Vec<String> = (0..seqs.len()).map(|i| format!("q{i}")).collect();
        let queries = Genome::from_seqs(names.iter().zip(&seqs));
        for (one_batch, luts) in [(false, vec![8, 11]), (true, vec![11])] {
            let opts = SearchOptions { threads: 2, one_batch, ..SearchOptions::for_task(Task::Megablast) };
            let run = |filter: bool| {
                let mut p = Prep::new(&queries, &genome, &opts).unwrap();
                assert_eq!(p.strides.iter().map(|st| st.lut).collect::<Vec<_>>(), luts);
                assert!(p.strides.iter().all(|st| !st.flank.is_empty() && st.packed == (st.lut == 8)));
                if !filter {
                    p.strides.iter_mut().for_each(|st| st.flank.clear());
                }
                let mut w = crate::blast::Writer::new(Vec::new());
                search_prep(&p, &genome, None, &opts, |_, hits| {
                    for h in &hits {
                        w.write(h, &queries, &genome)?;
                    }
                    Ok(())
                })
                .unwrap();
                String::from_utf8(w.into_inner()).unwrap()
            };
            let with = run(true);
            assert!(with.lines().count() > 60, "{luts:?}: {} lines", with.lines().count());
            assert_eq!(with, run(false), "{luts:?}");
        }
    }

    /// Regression: BLAST extends dc-megablast's paired word hits four
    /// letters at a time first, and drops those that score below the
    /// reduced cutoff that way. mmat extended them exactly only, and found
    /// 3 alignments of the 200 long queries that blastn lacks. One of them:
    /// P. rapae LR990594.1:2329607-2329806 against P. napi
    /// FR997695.1:1511601-1511780 (ilPieNapi1.2), 115 letters at 81.7%,
    /// which blastn drops; the Ns make the subject long enough that the
    /// ungapped cutoff is the gap trigger's.
    #[test]
    fn dc_megablast_drops_what_scores_low_four_letters_at_a_time() {
        let q = concat!(
            "aataacaaattaaaaaaataatcagtggcgttacaacctctttaggtcttgacctcagatttctgaatctgtttcgtgatcacttttaaatctaataggc",
            "aagtagctgtccagtgcctgacatacgtcgtcgactttttgggtctaagacatgtcggtttcctcacgatgttttccttcaccgttcgagcaaatgttaa",
        );
        let mut s = concat!(
            "AAATGCAACGCTACCTCCCGGActattaggtctgggcctcagatttttgaatctatttcatgatcatttttcgatctaataggcaattaggtgatcagc",
            "ctccagtgcctgacacacgctgtcgactttctGGGTCTAAGGTATGAGACAGgcttaacaatgctttctttaaaattgatc",
        )
        .to_string();
        s.push_str(&"N".repeat(3000));
        let queries = Genome::from_seqs([("q", q)]);
        let genome = Genome::from_seqs([("s", &s)]);
        let opts = SearchOptions { threads: 1, ..SearchOptions::for_task(Task::DcMegablast) };
        let run = |approx: bool| {
            let mut p = Prep::new(&queries, &genome, &opts).unwrap();
            assert!(p.approx.is_some());
            if !approx {
                p.approx = None;
            }
            let mut n = 0;
            search_prep(&p, &genome, None, &opts, |_, hits| {
                n += hits.len();
                Ok(())
            })
            .unwrap();
            n
        };
        assert_eq!(run(true), 0);
        assert_eq!(run(false), 1);
    }

    #[test]
    fn queries_apart_have_their_own_lookup_and_extensions() {
        let mut rng = Rng::new(7);
        let (a, b) = (random(&mut rng, 1000), random(&mut rng, 6000));
        let queries = Genome::from_seqs([("a", &a), ("b", &b)]);
        let genome = Genome::from_seqs([("chr", random(&mut rng, 2000))]);
        let mut opts = SearchOptions::for_task(Task::Megablast);
        let apart = Prep::new(&queries, &genome, &opts).unwrap();
        // 2 x 999 words: 8 letters; 2 x 5,999: 11
        assert_eq!(apart.strides.iter().map(|s| s.lut).collect::<Vec<_>>(), [8, 11]);
        assert_eq!([0, 1, 2, 3].map(|ci| apart.stride(ci).lut), [8, 8, 11, 11]);
        let (qs, first) = apart.approx_query(3);
        assert_eq!((first, qs.len()), (apart.ctx[2].start, 2 * 6000 + 1));
        assert_eq!(apart.ctx[2].start - (apart.ctx[1].start + apart.ctx[1].len), 1 + query_gap(0, 28));
        opts.one_batch = true;
        let batch = Prep::new(&queries, &genome, &opts).unwrap();
        assert_eq!(batch.strides.iter().map(|s| s.lut).collect::<Vec<_>>(), [11]);
        let (qs, first) = batch.approx_query(3);
        assert_eq!((first, qs.len()), (1, batch.seq.len() - 2));
        assert_eq!(batch.ctx[2].start, batch.ctx[1].start + batch.ctx[1].len + 1);
        // dc-megablast's pairs of words: queries more than the window apart
        let dc = Prep::new(&queries, &genome, &SearchOptions::default()).unwrap();
        assert!(dc.ctx[2].start - (dc.ctx[1].start + dc.ctx[1].len) > dc.window as usize + dc.word_len);
    }

    /// blastn-short's gapped X-drops come from the smallest λ of the
    /// batch's strands (each strand has its own, which ambiguity codes
    /// change): a query's own apart, every query's in one batch.
    #[test]
    fn blastn_shorts_x_drop_is_the_querys_own() {
        let (plain, ns) = ("GCGGCCGCGCAGGCCGCGGCGCCGGCAGCG", "ANNTNNCNNGNNANNTNNCNNGNNANNTNN");
        let genome = Genome::from_seqs([("chr", "ACGT".repeat(50))]);
        let opts = SearchOptions::for_task(Task::BlastnShort);
        let both = Genome::from_seqs([("plain", plain), ("ns", ns)]);
        let alone = |q: &str| Prep::new(&Genome::from_seqs([("q", q)]), &genome, &opts).unwrap().ctx[0].gap_x;
        let apart = Prep::new(&both, &genome, &opts).unwrap();
        assert_ne!(alone(plain), alone(ns));
        assert_eq!([apart.ctx[0].gap_x, apart.ctx[2].gap_x], [alone(plain), alone(ns)]);
        let batch = Prep::new(&both, &genome, &SearchOptions { one_batch: true, ..opts.clone() }).unwrap();
        // the smallest λ: the larger X-drop
        assert!(batch.ctx.iter().all(|c| c.gap_x == alone(plain).max(alone(ns))));
    }

    #[test]
    fn tasks_go_by_blastns_names() {
        for t in Task::ALL {
            assert_eq!(t.name().parse::<Task>().unwrap(), t);
            assert_eq!(t.to_string(), t.name());
        }
        assert_eq!("BLASTN-Short".parse::<Task>().unwrap(), Task::BlastnShort);
        assert_eq!("megablast".parse::<Task>().unwrap(), Task::Megablast);
        assert!("tblastx".parse::<Task>().unwrap_err().to_string().contains("blastn-short"));
        // each task's own defaults, as blastn's
        let short = SearchOptions::for_task(Task::BlastnShort);
        assert_eq!((short.evalue, short.dust), (1000.0, false));
        let blastn = SearchOptions::for_task(Task::Blastn);
        assert_eq!((blastn.evalue, blastn.dust), (10.0, true));
        let mega = SearchOptions::for_task(Task::Megablast);
        assert_eq!((mega.evalue, mega.dust), (10.0, true));
        assert_eq!(SearchOptions::default().task, Task::DcMegablast);
    }

    /// blastn 2.16.0's output at `-max_target_seqs 1` and 500 for
    /// [`only_the_best_sequences_by_their_preliminary_alignments_are_traced`].
    const TARGETS_BLASTN_1: &str = "q\ts2\t99.443\t359\t2\t0\t12\t370\t192\t550\t0.0\t639\n";
    const TARGETS_BLASTN_500: &str = "q\ts1\t96.840\t633\t14\t4\t1\t630\t201\t830\t0.0\t1040
q\ts2\t99.443\t359\t2\t0\t12\t370\t192\t550\t0.0\t639
q\ts10\t100.000\t351\t0\t0\t20\t370\t200\t550\t0.0\t634
q\ts8\t100.000\t351\t0\t0\t21\t371\t201\t551\t0.0\t634
q\ts6\t100.000\t351\t0\t0\t20\t370\t200\t550\t0.0\t634
q\ts5\t100.000\t351\t0\t0\t21\t371\t201\t551\t0.0\t634
q\ts3\t100.000\t351\t0\t0\t20\t370\t200\t550\t0.0\t634
q\ts3\t100.000\t11\t0\t0\t408\t418\t634\t624\t2.2\t21.1
q\ts11\t100.000\t350\t0\t0\t21\t370\t201\t550\t0.0\t632
q\ts9\t100.000\t350\t0\t0\t21\t370\t201\t550\t0.0\t632
q\ts7\t100.000\t350\t0\t0\t21\t370\t201\t550\t0.0\t632
q\ts7\t100.000\t13\t0\t0\t392\t404\t575\t587\t0.18\t24.7
q\ts4\t100.000\t350\t0\t0\t21\t370\t201\t550\t0.0\t632
";

    /// blastn keeps a query's best `GetPrelimHitlistSize` sequences (10 for
    /// `-max_target_seqs 1`) by their preliminary alignments, and only those
    /// go on to the traceback. s1 holds two 300-letter copies of the
    /// query's ends with 30 changed letters between them: the preliminary
    /// X-drop stops there and the traceback's crosses it, so s1 is last of
    /// the 11 by its preliminary score (600) and first by its final one
    /// (1,040 bits). s2 to s11 hold one 350-letter copy each (about 700;
    /// s2's runs on a little by chance). At `-max_target_seqs 1` blastn
    /// writes s2, not s1; at 500 every sequence is traced and s1 comes
    /// first. (Inputs as FASTA: set `MMAT_DUMP_TARGETS` to a directory.)
    #[test]
    fn only_the_best_sequences_by_their_preliminary_alignments_are_traced() {
        let mut rng = Rng::new(0x07a2_6e75);
        let (a, x, c) = (random(&mut rng, 300), random(&mut rng, 30), random(&mut rng, 300));
        let q = [a.clone(), x.clone(), c.clone()].concat();
        let changed: Vec<u8> = x.iter().map(|&b| b"CGTA"[b"ACGT".iter().position(|&l| l == b).unwrap()]).collect();
        let mut seqs = vec![[random(&mut rng, 200), a, changed, c, random(&mut rng, 200)].concat()];
        for _ in 0..10 {
            seqs.push([random(&mut rng, 200), q[20..370].to_vec(), random(&mut rng, 200)].concat());
        }
        let names: Vec<String> = (1..=seqs.len()).map(|i| format!("s{i}")).collect();
        let genome = Genome::from_seqs(names.iter().zip(&seqs));
        let queries = Genome::from_seqs([("q", &q)]);
        if let Ok(dir) = std::env::var("MMAT_DUMP_TARGETS") {
            let fasta = |recs: Vec<(&str, &[u8])>| recs.iter().map(|(n, s)| format!(">{n}\n{}\n", String::from_utf8_lossy(s))).collect::<String>();
            std::fs::write(format!("{dir}/q.fa"), fasta(vec![("q", &q)])).unwrap();
            std::fs::write(format!("{dir}/g.fa"), fasta(names.iter().map(|n| n.as_str()).zip(seqs.iter().map(|s| s.as_slice())).collect())).unwrap();
        }
        for one_batch in [false, true] {
            let opts = SearchOptions { threads: 2, one_batch, max_target_seqs: 1, ..SearchOptions::for_task(Task::Blastn) };
            assert_eq!(tabular(&queries, &genome, &opts), TARGETS_BLASTN_1, "one_batch {one_batch}");
            let all = tabular(&queries, &genome, &SearchOptions { max_target_seqs: 500, ..opts.clone() });
            assert_eq!(all, TARGETS_BLASTN_500, "one_batch {one_batch}");
        }
    }
}
