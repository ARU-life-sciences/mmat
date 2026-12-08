//! Searching a genome for sequences as blastn does.
//!
//! [`search`] finds what `blastn -task dc-megablast` finds, with the same
//! scores and e-values, without a database: the queries are indexed (their
//! discontiguous words, 11 of 18 letters, both strands, DUST-masked) and
//! the genome streams past on all threads in pieces of 1 Mb. Seeds, the
//! two-hit window, the ungapped and gapped X-drop extensions, the
//! clean-up of overlapping alignments and the Karlin–Altschul statistics
//! are ported from BLAST+ (public domain), so the alignments and numbers
//! are BLAST's.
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
mod engine;
mod lookup;
mod score;
mod stats;

use std::f64::consts::LN_2;

use crate::{Alignment, Error, Genome, Hit, Result, Span, par};
use engine::{BoxIndex, Chunk, Found, Hsp, Init, Worker, subject_chunks};
use lookup::{Lookup, TEMPLATE_11_18_CODING, Word};
use score::{SENTINEL, Scoring};
use stats::Karlin;

/// The kind of search: one of blastn's tasks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Task {
    /// `blastn -task dc-megablast`: words of 11 letters out of 18 (the
    /// coding template), two hits on a diagonal within 40 letters, match 2,
    /// mismatch -3, a gap of k letters costs 5 + 2k.
    DcMegablast,
}

/// Options for [`search`] and [`place`]; the defaults are blastn's. Start
/// from them and set what differs (more settings may come, so the struct
/// cannot be written out in full):
///
/// ```
/// let mut opts = mmat::search::SearchOptions::default();
/// opts.evalue = 1e-10;
/// opts.threads = 8;
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct SearchOptions {
    /// The task.
    pub task: Task,
    /// Report hits with e-values up to this (blastn `-evalue`, default 10).
    pub evalue: f64,
    /// Report hits in at most this many genome sequences per query, the
    /// best first (blastn `-max_target_seqs`, default 500).
    pub max_target_seqs: usize,
    /// Mask low-complexity stretches of the queries for seeding (blastn
    /// `-dust yes`, the default: level 20, window 64, linker 1).
    pub dust: bool,
    /// Threads; 0 means [`default_threads`](crate::default_threads).
    pub threads: usize,
    /// For [`place`]: how many of a query's best preliminary alignments
    /// are redone with traceback (and a quarter as many of its best loci).
    pub candidates: usize,
}

impl Default for SearchOptions {
    fn default() -> Self {
        SearchOptions { task: Task::DcMegablast, evalue: 10.0, max_target_seqs: 500, dust: true, threads: 0, candidates: 64 }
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
    /// effective search space, for e-values
    pub searchsp: i64,
}

/// Everything the threads share: the query strands, their words, and the
/// parameters.
pub(crate) struct Prep {
    /// every query strand in blastn's letters, each after a sentinel
    pub seq: Vec<u8>,
    /// `seq` backwards, for extensions to the left
    pub rev: Vec<u8>,
    pub ctx: Vec<Ctx>,
    pub lookup: Lookup,
    pub scoring: Scoring,
    pub kbp_gap: Karlin,
    /// two-hit window
    pub window: u32,
    /// gapped X-drop of the preliminary and traceback stages
    pub gap_x: i32,
    pub gap_x_final: i32,
    /// diagonals apart within which one alignment's end can be contained
    /// in another's (`-min_diag_separation`, 6 for megablast tasks)
    pub min_diag_sep: i64,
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

    /// The query strand holding position `q` of [`Prep::seq`].
    #[inline]
    pub fn ctx_of(&self, q: usize) -> usize {
        self.ctx.partition_point(|c| c.start <= q) - 1
    }

    fn new(queries: &Genome, genome: &Genome, opts: &SearchOptions) -> Result<Prep> {
        let Task::DcMegablast = opts.task;
        let (reward, penalty, open, extend) = (2, -3, 5, 2);
        let scoring = Scoring::blastn(reward, penalty, open, extend);
        let (kbp_gap, alpha, beta) =
            stats::gapped(reward, penalty, open, extend).ok_or_else(|| Error::invalid("no statistics for these scores"))?;
        let (db_len, db_seqs) = (genome.total_len() as i64, genome.len() as i64);
        let word = Word::template(TEMPLATE_11_18_CODING);
        let mut seq = vec![SENTINEL];
        let mut masked = vec![true];
        let mut ctx = Vec::with_capacity(2 * queries.len());
        let mut dust = mmft::Dust::new(64, 20);
        let (mut codes, mut letters, mut low) = (Vec::new(), Vec::new(), Vec::new());
        let mut max_len = 0;
        for i in 0..queries.len() {
            let len = queries.seq_len(i) as usize;
            max_len = max_len.max(len);
            codes.clear();
            score::decode(queries, i, 0, len as u64, &mut codes);
            let mut mask = vec![false; len];
            if opts.dust {
                letters.clear();
                queries.letters(i, 0, len as u64, &mut letters);
                low.clear();
                dust.run(&letters, &mut low);
                // linker 1: intervals at most one letter apart are one
                let mut merged: Vec<(usize, usize)> = Vec::new();
                for &(a, b) in &low {
                    match merged.last_mut() {
                        Some(last) if a <= last.1 + 1 => last.1 = last.1.max(b),
                        _ => merged.push((a, b)),
                    }
                }
                for (a, b) in merged {
                    mask[a..b].fill(true);
                }
            }
            let mut counts = [0u64; 16];
            for &c in &codes {
                counts[c as usize] += 1;
            }
            let searchsp = stats::search_space(&kbp_gap, alpha, beta, len as i64, db_len, db_seqs);
            let cutoff = kbp_gap.cutoff(opts.evalue, searchsp);
            let (ungapped_x, ungapped_cutoff, cutoff) = match stats::ungapped(&counts, &scoring.m) {
                Some(k) if len > 0 => {
                    let x = (20.0 * LN_2 / k.lambda).ceil() as i32;
                    let trigger = ((27.0 * LN_2 + k.log_k) / k.lambda) as i32;
                    (x, trigger.min(cutoff), cutoff)
                }
                _ => (0, i32::MAX, i32::MAX),
            };
            for minus in [false, true] {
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
                ctx.push(Ctx { start, len, query: i, minus, cutoff, ungapped_cutoff, ungapped_x, searchsp });
            }
        }
        if seq.len() >= u32::MAX as usize / 2 {
            return Err(Error::invalid(format!(
                "the queries hold {} letters on both strands: search at most a billion at a time",
                seq.len()
            )));
        }
        let mut before = Vec::with_capacity(masked.len() + 1);
        before.push(0u32);
        for &m in &masked {
            before.push(before.last().unwrap() + m as u32);
        }
        let wl = word.len;
        let lookup = Lookup::build(word, &seq, |p| before[p + wl] == before[p]);
        let min_lambda = kbp_gap.lambda;
        let gap_x = (30.0 * LN_2 / min_lambda) as i32;
        let gap_x_final = (100.0 * LN_2 / min_lambda).max(gap_x as f64) as i32;
        let diag_size = (seq.len() + max_len + 128).next_power_of_two();
        let rev = seq.iter().rev().copied().collect();
        Ok(Prep {
            seq,
            rev,
            ctx,
            lookup,
            scoring,
            kbp_gap,
            window: 40,
            gap_x,
            gap_x_final,
            min_diag_sep: 6,
            margin: 2 * max_len as u64 + 3100 + wl as u64,
            // inside the margin, with a whole query's ungapped extension to
            // the left still in it
            warmup: max_len as u64 + 3100,
            diag_size,
        })
    }
}

/// The genome is searched in pieces of this many letters.
const CHUNK: u64 = 1 << 20;

/// Searches `genome` for each sequence of `queries` and passes each
/// query's hits to `each`, queries in input order. A query's hits are
/// grouped by genome sequence, the sequence with the best hit first, and
/// sorted by e-value within one; queries with no hits are passed an empty
/// list. The output is the same at any thread count.
pub fn search<F>(queries: &Genome, genome: &Genome, opts: &SearchOptions, mut each: F) -> Result<()>
where
    F: FnMut(usize, Vec<Hit>) -> Result<()>,
{
    let p = Prep::new(queries, genome, opts)?;
    let per_query = prelim_stage(&p, genome, opts, false)?;
    // the traceback stage, as BLAST runs it: per query strand and genome
    // sequence, on the preliminary alignments from all of the sequence
    let groups = per_query.into_iter().enumerate().flat_map(|(qi, (mut list, mut skipped))| {
        list.sort_by_key(|&(seq, ci, _)| (seq, ci));
        skipped.sort_by_key(|&(seq, ci, _)| (seq, ci));
        let mut groups: Vec<Group> = Vec::new();
        for (seq, ci, h) in list {
            match groups.last_mut() {
                Some(g) if (g.1, g.2) == (seq, ci) => g.3.push(h),
                _ => groups.push((qi, seq, ci, vec![h], Vec::new())),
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
                groups.insert(k, (qi, key.0, key.1, Vec::new(), Vec::new()));
            }
            groups[k].4.push(i);
        }
        groups
    });
    let mut next = 0;
    let mut found: Vec<(usize, Found)> = Vec::new();
    par::ordered_window(
        opts.threads,
        16,
        groups,
        Worker::for_traceback,
        |w, (qi, seq, ci, prelim, skipped)| Ok((qi, seq, w.traceback(&p, genome, seq, ci, prelim, skipped))),
        |(qi, seq, fs)| {
            while next < qi {
                each(next, finish(&p, next, std::mem::take(&mut found), opts)?)?;
                next += 1;
            }
            found.extend(fs.into_iter().map(|f| (seq, f)));
            Ok(true)
        },
    )?;
    while next < queries.len() {
        each(next, finish(&p, next, std::mem::take(&mut found), opts)?)?;
        next += 1;
    }
    Ok(())
}

/// One traceback: query, genome sequence, query strand, and the
/// preliminary alignments and skipped ungapped ones of that strand there.
type Group = (usize, usize, u32, Vec<Hsp>, Vec<Init>);

/// One query's alignments by score only, and (for [`search`]) the ungapped
/// alignments skipped as inside them, each with its genome sequence and
/// query strand, in genome order.
type Prelims = (Vec<(usize, u32, Hsp)>, Vec<(u32, u32, Init)>);

/// The preliminary stage on every piece of the genome, on all threads, per
/// query. For [`search`] the pieces lie in BLAST's chunks of each
/// sequence, which bound their extensions; [`place`] uses whole sequences.
fn prelim_stage(p: &Prep, genome: &Genome, opts: &SearchOptions, from_ends: bool) -> Result<Vec<Prelims>> {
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
        |w, c| Ok((c.seq, w.run_prelim(p, genome, c, from_ends))),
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
pub fn place<F>(queries: &Genome, genome: &Genome, opts: &SearchOptions, mut each: F) -> Result<()>
where
    F: FnMut(usize, Placement) -> Result<()>,
{
    let p = Prep::new(queries, genome, opts)?;
    let per_query = prelim_stage(&p, genome, opts, true)?.into_iter().map(|(list, _)| list);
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
        let evalue = p.kbp_gap.evalue(f.score & !1, p.ctx[ci as usize].searchsp);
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
    let aln = Alignment::new(Span::new(qi, q0, q1), Span::new(seq, f.s0 as u64, f.s1 as u64), ctx.minus, f.cigar)?;
    Ok(Hit { aln, score: f.score, bits: p.kbp_gap.bits(f.score), evalue })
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
            // BLAST rounds odd scores down to even for the e-value only
            // (round_down, for match scores 2 and 3)
            let evalue = p.kbp_gap.evalue(f.score & !1, p.ctx[f.ctx as usize].searchsp);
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
}
