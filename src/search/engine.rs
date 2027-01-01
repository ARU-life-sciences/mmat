//! The search proper. Each piece of the genome is searched for every
//! query strand at once: seeds, two hits on a diagonal, ungapped extension
//! and BLAST's preliminary gapped stage (`BLAST_GetGappedScore`). Then,
//! as BLAST does, the traceback stage (`Blast_TracebackFromHSPList`) runs
//! per query strand and genome sequence on the preliminary alignments from
//! all of the sequence's pieces, reading the sequence where they lie.
//!
//! Pieces lie within BLAST's own chunks of a long sequence
//! ([`subject_chunks`]): each chunk starts the two-hit table afresh and
//! bounds the extensions, and its alignments are merged with the previous
//! chunk's where they meet ([`merge_chunk`]), as `s_BlastSearchEngineOneContext`
//! does.

use std::cmp::Ordering;

use super::align::{self, Dp, Edit};
use super::greedy::Greedy;
use super::score;
use super::{Prep, Stride, FLANK};
use crate::genome::Genome;
use crate::{Cigar, Op};

/// A piece of a genome sequence: seeds starting in `start..end` are
/// looked for, extensions may run beyond it but not out of `lo..hi`, the
/// BLAST chunk it lies in (number `part` of the sequence's).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Chunk {
    pub seq: usize,
    pub start: u64,
    pub end: u64,
    pub lo: u64,
    pub hi: u64,
    pub part: u32,
}

/// `MAX_DBSEQ_LEN` (BLAST's `blast_gapalign.h`): longer sequences are
/// searched in chunks of this many letters...
const MAX_DBSEQ_LEN: u64 = 5_000_000;
/// ...overlapping by `DBSEQ_CHUNK_OVERLAP` (`blast_hits.h`).
const DBSEQ_CHUNK_OVERLAP: u64 = 100;

/// The chunks a sequence of `n` letters is searched in by BLAST
/// (`s_GetNextSubjectChunk`): 5,000,000 letters each, the next starting
/// 100 before the end of the last (rounded down to a multiple of 4), the
/// last running to the end.
pub(crate) fn subject_chunks(n: u64) -> Vec<(u64, u64)> {
    let mut out = Vec::new();
    let mut next = 0;
    while next < n {
        let off = next - next % 4;
        if off + MAX_DBSEQ_LEN < n {
            out.push((off, off + MAX_DBSEQ_LEN));
            next = off + MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP;
        } else {
            out.push((off, n));
            break;
        }
    }
    out
}

/// An ungapped alignment that passed the gap trigger (`BlastInitHSP`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Init {
    /// the BLAST chunk of the sequence it was found in
    part: u32,
    ctx: u32,
    /// the word hit it came from (query strand, absolute subject)
    qo: u32,
    so: u64,
    /// the ungapped alignment
    q0: u32,
    s0: u64,
    len: u32,
    score: i32,
}

/// A gapped alignment of a query strand: query positions on the strand,
/// subject positions absolute, half-open.
#[derive(Clone, Debug)]
pub(crate) struct Hsp {
    pub q0: i64,
    pub q1: i64,
    pub s0: i64,
    pub s1: i64,
    pub score: i32,
    /// where the gapped alignment started
    gq: i64,
    gs: i64,
    ops: Vec<(Edit, u32)>,
    /// the ungapped alignment it was extended from
    seed: Init,
}

/// A finished alignment of a query strand from one chunk.
#[derive(Clone, Debug)]
pub(crate) struct Found {
    pub ctx: u32,
    pub q0: i64,
    pub q1: i64,
    pub s0: i64,
    pub s1: i64,
    pub score: i32,
    pub cigar: Cigar,
}

/// What a piece leaves for [`Worker::traceback`]: a preliminary alignment,
/// or an ungapped alignment not extended because it lies in one of the
/// piece's preliminary alignments. If that one is then dropped, as inside
/// a better one from another piece, the skipped one is extended after all,
/// as BLAST would. (The pieces hand the two over in separate lists, the
/// skipped ones taking a third of the room.)
#[derive(Clone, Debug)]
enum Prelim {
    Gapped(Hsp),
    Skipped(Init),
}

/// What a piece hands over: its preliminary alignments and the ungapped
/// alignments it skipped as inside them, each with its query strand.
pub(crate) type PieceOut = (Vec<(u32, Hsp)>, Vec<(u32, Init)>);

/// Word hits found in a genome [`Index`](super::Index) rather than by
/// scanning, for [`Worker::run_prelim`]: each `(genome position <<
/// GIVEN_Q_BITS) | query position`, sorted, the genome position counted as
/// [`Genome::packed_start`] counts them and the query position as the
/// scan's (in all the query strands).
pub(crate) const GIVEN_Q_BITS: u32 = 31;

impl Prelim {
    fn seed(&self) -> &Init {
        match self {
            Prelim::Gapped(h) => &h.seed,
            Prelim::Skipped(i) => i,
        }
    }
}

/// The coordinates and score that ordering and containment look at.
pub(crate) trait Boxed {
    fn b(&self) -> (i64, i64, i64, i64, i32);
}

impl Boxed for Hsp {
    fn b(&self) -> (i64, i64, i64, i64, i32) {
        (self.q0, self.q1, self.s0, self.s1, self.score)
    }
}

impl Boxed for Found {
    fn b(&self) -> (i64, i64, i64, i64, i32) {
        (self.q0, self.q1, self.s0, self.s1, self.score)
    }
}

impl Boxed for Init {
    fn b(&self) -> (i64, i64, i64, i64, i32) {
        let (q0, s0) = (self.q0 as i64, self.s0 as i64);
        (q0, q0 + self.len as i64, s0, s0 + self.len as i64, self.score)
    }
}

/// `score_compare_match`, the order in which the preliminary gapped stage
/// takes ungapped alignments: score down, subject start, length down,
/// query start, then (where BLAST's sort leaves the order open) the word.
fn seed_cmp(a: &Init, b: &Init) -> Ordering {
    b.score.cmp(&a.score).then(a.s0.cmp(&b.s0)).then(b.len.cmp(&a.len)).then(a.q0.cmp(&b.q0)).then(a.so.cmp(&b.so))
}

/// `s_BlastMergeTwoHSPs` (gapped): if `b` starts or ends inside `a`'s box,
/// `a` becomes the box around both, with the better one's score and
/// gapped start, raised to the two's score per query letter over the new
/// box if that is more.
fn merge_two(a: &mut Hsp, b: &Hsp) -> bool {
    let inside = |q: i64, s: i64| a.q0 <= q && q <= a.q1 && a.s0 <= s && s <= a.s1;
    if !inside(b.q0, b.s0) && !inside(b.q1, b.s1) {
        return false;
    }
    let density = (a.score + b.score) as f64 / ((a.q1 - a.q0) + (b.q1 - b.q0)) as f64;
    a.q0 = a.q0.min(b.q0);
    a.s0 = a.s0.min(b.s0);
    a.q1 = a.q1.max(b.q1);
    a.s1 = a.s1.max(b.s1);
    if b.score > a.score {
        a.gq = b.gq;
        a.gs = b.gs;
        a.score = b.score;
    }
    a.score = ((density * (a.q1 - a.q0) as f64) as i32).max(a.score);
    true
}

/// `Blast_HSPListsMerge` for one query strand: the alignments of a BLAST
/// chunk starting at `split` (`new`, by [`score_cmp`]) joined to those of
/// the chunks before it (`combined`, likewise). Those of the earlier
/// chunks ending after `split` meet those of the new one starting in the
/// 100-letter overlap: where one's end diagonal is within 10 of the
/// other's start diagonal they are merged ([`merge_two`]), each earlier one
/// in turn taking in every new one it can. Then all are sorted again.
pub(crate) fn merge_chunk(combined: &mut Vec<Hsp>, mut new: Vec<Hsp>, split: i64) {
    const OVERLAP_DIAG_CLOSE: i64 = 10;
    if new.is_empty() {
        return;
    }
    if combined.is_empty() {
        *combined = new;
        return;
    }
    // those that can meet go to the front, keeping their order
    let mut n1 = 0;
    for i in 0..combined.len() {
        if combined[i].s1 > split {
            combined.swap(n1, i);
            n1 += 1;
        }
    }
    let mut n2 = 0;
    for i in 0..new.len() {
        if new[i].s0 < split + DBSEQ_CHUNK_OVERLAP as i64 {
            new.swap(n2, i);
            n2 += 1;
        }
    }
    let mut gone = vec![false; new.len()];
    for a in combined[..n1].iter_mut() {
        for (b, g) in new[..n2].iter().zip(gone.iter_mut()) {
            if *g {
                continue;
            }
            let end_diag = a.q1 - a.s1;
            let start_diag = b.q0 - b.s0;
            if (end_diag - start_diag).abs() < OVERLAP_DIAG_CLOSE && merge_two(a, b) {
                *g = true;
            }
        }
    }
    combined.extend(new.into_iter().zip(gone).filter(|(_, g)| !g).map(|(h, _)| h));
    combined.sort_by(score_cmp);
}

/// `ScoreCompareHSPs`: score down, subject start up, subject end down,
/// query start up, query end down.
pub(crate) fn score_cmp<T: Boxed>(x: &T, y: &T) -> Ordering {
    let (a, b) = (x.b(), y.b());
    b.4.cmp(&a.4).then(a.2.cmp(&b.2)).then(b.3.cmp(&a.3)).then(a.0.cmp(&b.0)).then(b.1.cmp(&a.1))
}

/// `s_QueryOffsetCompareHSPs` (within one query strand).
fn start_cmp<T: Boxed>(x: &T, y: &T) -> Ordering {
    let (a, b) = (x.b(), y.b());
    a.0.cmp(&b.0).then(a.2.cmp(&b.2)).then(b.4.cmp(&a.4)).then(b.1.cmp(&a.1)).then(b.3.cmp(&a.3))
}

/// `s_QueryEndCompareHSPs` (within one query strand).
fn end_cmp<T: Boxed>(x: &T, y: &T) -> Ordering {
    let (a, b) = (x.b(), y.b());
    a.1.cmp(&b.1).then(a.3.cmp(&b.3)).then(b.4.cmp(&a.4)).then(b.0.cmp(&a.0)).then(b.2.cmp(&a.2))
}

/// `s_HSPIsContained`: `h` scores no more than `t`, both its ends lie in
/// `t`'s box, and (with `sep` > 0) one of its ends is within `sep`
/// diagonals of `t`'s.
pub(crate) fn contains<T: Boxed, U: Boxed>(t: &T, h: &U, sep: i64) -> bool {
    let (t, h) = (t.b(), h.b());
    let inside = |q: i64, s: i64| t.0 <= q && q <= t.1 && t.2 <= s && s <= t.3;
    h.4 <= t.4
        && inside(h.0, h.2)
        && inside(h.1, h.3)
        && (sep == 0 || ((t.0 - t.2) - (h.0 - h.2)).abs() < sep || ((t.1 - t.3) - (h.1 - h.3)).abs() < sep)
}

/// Alignments by subject start, for asking whether any contains a given
/// one (BLAST's interval tree) without looking at them all. Each is kept,
/// but only those in the tree are asked: [`BoxIndex::push`] puts every
/// alignment in it, [`BoxIndex::add`] only as BLAST's tree takes it.
pub(crate) struct BoxIndex<T> {
    items: Vec<(T, bool)>,
    max_len: i64,
}

impl<T: Boxed> BoxIndex<T> {
    pub fn new() -> Self {
        BoxIndex { items: Vec::new(), max_len: 0 }
    }

    /// Does any alignment in the tree contain `h` ([`contains`])?
    pub fn contains_any<U: Boxed>(&self, h: &U, sep: i64) -> bool {
        let (_, _, s0, s1, _) = h.b();
        let end = self.items.partition_point(|t| t.0.b().2 <= s0);
        for (t, live) in self.items[..end].iter().rev() {
            // ends before h does: so does every one before it
            if t.b().2 + self.max_len < s1 {
                break;
            }
            if *live && contains(t, h, sep) {
                return true;
            }
        }
        false
    }

    /// Keeps `t`, in the tree.
    pub fn push(&mut self, t: T) {
        self.insert(t, true);
    }

    /// Keeps `t`, and puts it in the tree as `BlastIntervalTreeAddHSP`
    /// does (`eQueryAndSubject`): not if an alignment in the tree with the
    /// same start (query and subject), or the same end, is better (by
    /// score, then the shorter on the query, then on the subject; on a tie
    /// the one in the tree); those it beats leave the tree, the one with
    /// its start even if one with its end then keeps it out. So an
    /// alignment cut back later to a better one's end does not hide what
    /// lies inside it.
    pub fn add(&mut self, t: T) {
        let (q0, q1, s0, s1, _) = t.b();
        let first = self.items.partition_point(|x| x.0.b().2 < s0);
        let last = self.items.partition_point(|x| x.0.b().2 <= s0);
        let starts = (first..last).find(|&i| self.items[i].1 && self.items[i].0.b().0 == q0);
        let lo = self.items.partition_point(|x| x.0.b().2 < s1 - self.max_len);
        let hi = self.items.partition_point(|x| x.0.b().2 <= s1);
        let ends = (lo..hi).find(|&i| {
            let (x, live) = (&self.items[i].0, self.items[i].1);
            live && x.b().1 == q1 && x.b().3 == s1
        });
        let mut live = true;
        for i in [starts, ends].into_iter().flatten() {
            if !self.items[i].1 {
                // the same alignment holds both ends, and left already
                continue;
            }
            if better(&t, &self.items[i].0) {
                self.items[i].1 = false;
            } else {
                live = false;
                break;
            }
        }
        self.insert(t, live);
    }

    fn insert(&mut self, t: T, live: bool) {
        let (_, _, s0, s1, _) = t.b();
        self.max_len = self.max_len.max(s1 - s0);
        let i = self.items.partition_point(|x| x.0.b().2 <= s0);
        self.items.insert(i, (t, live));
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// Every alignment kept, in the tree or not, by subject start.
    pub fn into_vec(self) -> Vec<T> {
        self.items.into_iter().map(|x| x.0).collect()
    }
}

/// `s_HSPsHaveCommonEndpoint`: is `h` better than `t`, with which it
/// shares an end? The higher score, then the shorter on the query, then
/// on the subject; `t` on a tie.
fn better<T: Boxed>(h: &T, t: &T) -> bool {
    let ((q0, q1, s0, s1, score), (tq0, tq1, ts0, ts1, tscore)) = (h.b(), t.b());
    (score, tq1 - tq0, ts1 - ts0) > (tscore, q1 - q0, s1 - s0)
}

/// `Blast_HSPListPurgeHSPsWithCommonEndpoints` for one query strand:
/// of alignments sharing a start, or an end, only the best is kept. With
/// `purge` false the others are cut back to where the best ends (or
/// starts), if they reach beyond it, and returned apart, in the order
/// BLAST's array leaves them.
pub(crate) fn purge_common<T: Boxed>(mut hs: Vec<T>, purge: bool, mut cut: impl FnMut(&mut T, i64, i64, bool)) -> (Vec<T>, Vec<T>) {
    let (mut cut_starts, mut cut_ends) = (Vec::new(), Vec::new());
    hs.sort_by(start_cmp);
    let mut kept: Vec<T> = Vec::with_capacity(hs.len());
    let mut it = hs.into_iter().peekable();
    while let Some(first) = it.next() {
        let f = first.b();
        while let Some(mut h) = it.next_if(|h| {
            let b = h.b();
            b.0 == f.0 && b.2 == f.2
        }) {
            if !purge && h.b().1 > f.1 {
                cut(&mut h, f.1, f.3, true);
                cut_starts.push(h);
            }
        }
        kept.push(first);
    }
    kept.sort_by(end_cmp);
    let mut out: Vec<T> = Vec::with_capacity(kept.len());
    let mut it = kept.into_iter().peekable();
    while let Some(first) = it.next() {
        let f = first.b();
        while let Some(mut h) = it.next_if(|h| {
            let b = h.b();
            b.1 == f.1 && b.3 == f.3
        }) {
            if !purge && h.b().0 < f.0 {
                cut(&mut h, f.0, f.2, false);
                cut_ends.push(h);
            }
        }
        out.push(first);
    }
    // BLAST moves each one it takes out to just past the alignments still
    // in play, so they end up after them last first, those of the second
    // pass before those of the first; the order counts where two of them
    // tie in the purge after their rescoring
    let extras = cut_ends.into_iter().rev().chain(cut_starts.into_iter().rev()).collect();
    (out, extras)
}

/// `s_CutOffGapEditScript`: cuts `h` to start where it first reaches
/// `(q_cut, s_cut)` (`begin`) or to end there. The score is left as it
/// was; [`reevaluate`] sets it.
fn cut_ops(h: &mut Hsp, q_cut: i64, s_cut: i64, begin: bool) {
    let (qc, sc) = (q_cut - h.q0, s_cut - h.s0);
    let (mut qid, mut sid) = (0i64, 0i64);
    let mut found = None;
    'outer: for (idx, &(op, n)) in h.ops.iter().enumerate() {
        let mut opid = 0u32;
        while opid < n {
            match op {
                Edit::Sub => {
                    qid += 1;
                    sid += 1;
                    opid += 1;
                }
                Edit::Del => {
                    sid += n as i64;
                    opid += n;
                }
                Edit::Ins => {
                    qid += n as i64;
                    opid += n;
                }
            }
            if qid >= qc && sid >= sc {
                found = Some((idx, opid));
                break 'outer;
            }
        }
    }
    let Some((idx, opid)) = found else { return };
    let n = h.ops[idx].1;
    if begin {
        let mut ops = Vec::with_capacity(h.ops.len() - idx);
        if opid < n {
            ops.push((Edit::Sub, n - opid));
        }
        ops.extend_from_slice(&h.ops[idx + 1..]);
        h.ops = ops;
        h.q0 += qid;
        h.s0 += sid;
    } else {
        if opid < n {
            h.ops[idx].1 = opid;
        }
        h.ops.truncate(idx + 1);
        h.q1 = h.q0 + qid;
        h.s1 = h.s0 + sid;
    }
}

/// `Blast_HSPReevaluateWithAmbiguitiesGapped`: rescores `h` along its path,
/// keeps the best-scoring stretch, extends it over exact matches at both
/// ends and says whether it still reaches `cutoff`. `s` holds the subject
/// from `s_base`.
///
/// With gap costs 0 and 0 (megablast) a gap letter costs `reward / 2 -
/// penalty`, all scores doubled if `reward` is odd; as in BLAST, the
/// doubled running score is held to the cut-off, and halved at the end.
#[allow(clippy::too_many_arguments)]
fn reevaluate(h: &mut Hsp, q: &[u8], s: &[u8], s_base: i64, cutoff: i32, sc: &score::Scoring) -> bool {
    let ops = &mut h.ops;
    if ops.is_empty() {
        return false;
    }
    let (factor, open, extend) = if sc.open == 0 && sc.extend == 0 {
        let f = if sc.reward % 2 == 1 { 2 } else { 1 };
        (f, 0, (sc.reward - 2 * sc.penalty) * f / 2)
    } else {
        (1, sc.open, sc.extend)
    };
    let (mut qp, mut sp) = (h.q0, h.s0);
    let (mut sum, mut score) = (0i32, 0i32);
    let (mut best_q0, mut best_s0, mut best_q1, mut best_s1) = (qp, sp, qp, sp);
    let (mut cur_q0, mut cur_s0) = (qp, sp);
    let (mut cur_start, mut best_start, mut best_end) = (0usize, 0usize, 0usize);
    let mut best_end_num: i64 = -1;
    let sat = |i: i64| s[(i - s_base) as usize];
    let mut idx = 0;
    while idx < ops.len() {
        let mut opi = 0u32;
        while opi < ops[idx].1 {
            let (op, n) = ops[idx];
            match op {
                Edit::Sub => {
                    sum += factor * sc.m[q[qp as usize] as usize][sat(sp) as usize];
                    qp += 1;
                    sp += 1;
                    opi += 1;
                }
                Edit::Del => {
                    sum -= open + extend * n as i32;
                    sp += n as i64;
                    opi += n;
                }
                Edit::Ins => {
                    sum -= open + extend * n as i32;
                    qp += n as i64;
                    opi += n;
                }
            }
            if sum < 0 {
                if opi < ops[idx].1 {
                    ops[idx].1 -= opi;
                    cur_start = idx;
                    opi = 0;
                } else {
                    cur_start = idx + 1;
                }
                sum = 0;
                cur_q0 = qp;
                cur_s0 = sp;
                if score < cutoff {
                    best_q0 = qp;
                    best_s0 = sp;
                    score = 0;
                    best_start = cur_start;
                    best_end = cur_start;
                }
            } else if sum > score {
                score = sum;
                best_q0 = cur_q0;
                best_s0 = cur_s0;
                best_q1 = qp;
                best_s1 = sp;
                best_start = cur_start;
                best_end = idx;
                best_end_num = opi as i64;
            }
        }
        idx += 1;
    }
    score /= factor;
    if best_start < ops.len() && best_end < ops.len() {
        // extend over exact matches at both ends
        let (mut qi, mut si) = (best_q0, best_s0);
        let mut ext = 0;
        while qi > 0 && si > s_base {
            qi -= 1;
            si -= 1;
            let c = q[qi as usize];
            if c == sat(si) && c < 4 {
                ext += 1;
            } else {
                break;
            }
        }
        best_q0 -= ext;
        best_s0 -= ext;
        ops[best_start].1 += ext as u32;
        if best_end == best_start {
            best_end_num += ext;
        }
        score += ext as i32 * sc.reward;
        let (mut qi, mut si) = (best_q1, best_s1);
        let mut ext = 0;
        let s_end = s_base + s.len() as i64;
        while qi < q.len() as i64 && si < s_end {
            let c = q[qi as usize];
            if c < 4 && c == sat(si) {
                qi += 1;
                si += 1;
                ext += 1;
            } else {
                break;
            }
        }
        best_q1 += ext;
        best_s1 += ext;
        ops[best_end].1 += ext as u32;
        best_end_num += ext;
        score += ext as i32 * sc.reward;
    }
    h.score = score;
    if score < cutoff || best_end_num < 0 {
        return false;
    }
    h.q0 = best_q0;
    h.q1 = best_q1;
    h.s0 = best_s0;
    h.s1 = best_s1;
    let last = ops.len() - 1;
    if best_end != last || best_start > 0 {
        *ops = ops[best_start..=best_end].to_vec();
    }
    let last = ops.len() - 1;
    ops[last].1 = best_end_num as u32;
    ops.retain(|o| o.1 > 0);
    true
}

/// The diagonal table's flag for a diagonal whose last hit was extended.
const SAVED: u32 = 1 << 31;

/// One thread's working state.
pub(crate) struct Worker {
    /// per diagonal: where its last hit ended (in `off`-shifted subject
    /// positions), and whether that hit was extended
    diag: Vec<u32>,
    mask: u32,
    off: u32,
    /// the subject around the chunk, as blastna
    subj: Vec<u8>,
    /// for the traceback: the genome sequence and range `subj` holds
    window: Option<(usize, i64, i64)>,
    inits: Vec<Init>,
    dp: Dp,
    greedy: Greedy,
    ops_l: Vec<Edit>,
    ops_r: Vec<Edit>,
    /// a stretch of the subject backwards, for the traceback to the left
    rev: Vec<u8>,
    /// word hits waiting for the two-hit stage, as diagonal << 32 |
    /// subject position, and room to sort them
    hits: Vec<u64>,
    sorted: Vec<u64>,
    /// the scan's words in one block
    keys: Vec<u64>,
    /// the BLAST chunk of the piece being searched
    lo: u64,
    hi: u64,
}

/// Word hits gathered before the two-hit stage runs on them.
const HIT_BATCH: usize = 1 << 20;

/// Subject positions per block of the scan.
const SCAN_BLOCK: u64 = 2048;

/// How many words ahead the scan starts reading a word's place in the
/// lookup, and then its query positions (tried on the 2,000-piece set:
/// 16 and 8 were slower, longer no faster).
const PREFETCH_OFFSETS: usize = 64;
const PREFETCH_POSITIONS: usize = 32;

/// Sorts word hits by diagonal (the high 32 bits), keeping their order on
/// each diagonal: least significant digit first, 12 bits at a time.
fn sort_by_diagonal(v: &mut Vec<u64>, tmp: &mut Vec<u64>) {
    let Some(max) = v.iter().map(|h| h >> 32).max() else { return };
    let top = 32 + (64 - max.leading_zeros());
    let mut shift = 32;
    while shift < top {
        let mut start = [0usize; 1 << 12];
        for &h in v.iter() {
            start[((h >> shift) & 0xfff) as usize] += 1;
        }
        let mut sum = 0;
        for c in start.iter_mut() {
            let n = *c;
            *c = sum;
            sum += n;
        }
        tmp.clear();
        tmp.resize(v.len(), 0);
        for &h in v.iter() {
            let k = ((h >> shift) & 0xfff) as usize;
            tmp[start[k]] = h;
            start[k] += 1;
        }
        std::mem::swap(v, tmp);
        shift += 12;
    }
}

impl Worker {
    pub fn new(p: &Prep) -> Worker {
        Worker::with_table(p.diag_size)
    }

    /// A worker for [`Worker::trace`] only, without a two-hit table.
    pub fn for_traceback() -> Worker {
        Worker::with_table(1)
    }

    fn with_table(size: usize) -> Worker {
        Worker {
            diag: vec![0; size],
            mask: (size - 1) as u32,
            off: size as u32,
            subj: Vec::new(),
            window: None,
            inits: Vec::new(),
            dp: Dp::default(),
            greedy: Greedy::default(),
            ops_l: Vec::new(),
            ops_r: Vec::new(),
            rev: Vec::new(),
            hits: Vec::new(),
            sorted: Vec::new(),
            keys: Vec::new(),
            lo: 0,
            hi: 0,
        }
    }

    /// Searches one chunk for every query strand up to the preliminary
    /// gapped stage: its alignments, by score only, with their query
    /// strands. With `from_ends` (for [`place`](super::place)) they are
    /// extended from the ends of their ungapped alignments
    /// ([`Worker::prelims`]) and those with a common end purged here;
    /// without, as BLAST does, and left for [`Worker::traceback`] with the
    /// ungapped alignments skipped as inside them.
    ///
    /// The word hits are found by scanning the chunk, or taken from
    /// `given`, all the queries' hits in the genome from an
    /// [`Index`](super::Index) ([`GIVEN_Q_BITS`]).
    pub fn run_prelim(&mut self, p: &Prep, genome: &Genome, c: Chunk, from_ends: bool, given: Option<&[u64]>) -> PieceOut {
        let rs = c.start.saturating_sub(p.margin).max(c.lo);
        let re = (c.end + p.margin).min(c.hi);
        self.subj.clear();
        self.window = None;
        (self.lo, self.hi) = (c.lo, c.hi);
        self.inits.clear();
        match given {
            None => {
                score::decode(genome, c.seq, rs, re, &mut self.subj);
                match p.strides.as_slice() {
                    [] => self.scan(p, &c, rs),
                    [st] => self.scan_strided(p, st, &c, rs),
                    _ => self.scan_strided_groups(p, &c, rs),
                }
            }
            Some(given) => {
                // a chunk with no pair of hits has nothing to extend, and
                // its letters are not needed
                let Some(ws) = self.given_hits(p, genome, &c, rs, given) else { return (Vec::new(), Vec::new()) };
                score::decode(genome, c.seq, rs, re, &mut self.subj);
                let mut hits = std::mem::take(&mut self.hits);
                self.two_hits_sorted(p, &mut hits, ws, c.start, rs, p.seq.len() as u64);
                self.hits = hits;
            }
        }
        for i in &mut self.inits {
            i.part = c.part;
        }
        let (mut out, mut skips) = (Vec::new(), Vec::new());
        for (ci, hs, skipped) in self.prelims(p, rs as i64, re as i64, from_ends) {
            let hs = if from_ends { purge_common(hs, true, |_, _, _, _| {}).0 } else { hs };
            out.extend(hs.into_iter().map(|h| (ci, h)));
            skips.extend(skipped.into_iter().map(|i| (ci, i)));
        }
        self.next_chunk(p, &c);
        (out, skips)
    }

    /// Makes every diagonal's state stale for the next chunk.
    fn next_chunk(&mut self, p: &Prep, c: &Chunk) {
        let step = (c.end - c.start) as u32 + 2 * p.margin as u32 + p.diag_size as u32 + 64;
        if (self.off as u64) + 2 * step as u64 >= SAVED as u64 {
            self.diag.fill(0);
            self.off = p.diag_size as u32;
        } else {
            self.off += step;
        }
    }

    /// Puts letters `s0 - pad .. s1 + pad` of genome sequence `seq` (all of
    /// it if shorter than AdjustSubjectRange's 90,000 letters, which the
    /// traceback then reads whole) in `subj`, unless it holds them already;
    /// returns the range it holds.
    fn load(&mut self, genome: &Genome, seq: usize, s0: i64, s1: i64, pad: i64) -> (i64, i64) {
        let n = genome.seq_len(seq) as i64;
        let (lo, hi) = if n < 90_000 { (0, n) } else { ((s0 - pad).max(0), (s1 + pad).min(n)) };
        if let Some((s, a, b)) = self.window
            && s == seq
            && a <= lo
            && hi <= b
        {
            return (a, b);
        }
        self.load_exactly(genome, seq, lo, hi);
        (lo, hi)
    }

    /// Puts letters `lo..hi` of genome sequence `seq`, and no more, in `subj`.
    fn load_exactly(&mut self, genome: &Genome, seq: usize, lo: i64, hi: i64) {
        if self.window != Some((seq, lo, hi)) {
            self.subj.clear();
            score::decode(genome, seq, lo as u64, hi as u64, &mut self.subj);
            self.window = Some((seq, lo, hi));
        }
    }

    /// One query strand's preliminary alignments against one genome
    /// sequence, from all its pieces, as BLAST's pass along the sequence
    /// would leave them. Per BLAST chunk: in the order of their ungapped
    /// alignments, those whose ungapped alignment lies in a better
    /// alignment already kept are dropped (the containment test of
    /// `BLAST_GetGappedScore`; within one piece it was done already), and
    /// ungapped alignments a piece skipped are extended if what held them
    /// was dropped; then, of alignments with a common end, all but the best
    /// (`blast_engine.c`, after the gapped stage). Then the chunks'
    /// alignments are merged in order ([`merge_chunk`]).
    fn join(&mut self, p: &Prep, genome: &Genome, seq: usize, ci: u32, prelim: Vec<Hsp>, skipped: Vec<Init>) -> Vec<Hsp> {
        let mut items: Vec<Prelim> = prelim.into_iter().map(Prelim::Gapped).chain(skipped.into_iter().map(Prelim::Skipped)).collect();
        let ctx = &p.ctx[ci as usize];
        let q = &p.seq[ctx.start..ctx.start + ctx.len];
        let chunks = subject_chunks(genome.seq_len(seq));
        items.sort_by(|a, b| a.seed().part.cmp(&b.seed().part).then_with(|| seed_cmp(a.seed(), b.seed())));
        let mut combined: Vec<Hsp> = Vec::new();
        let mut it = items.into_iter().peekable();
        while let Some(first) = it.next() {
            let part = first.seed().part;
            let (lo, hi) = (chunks[part as usize].0 as i64, chunks[part as usize].1 as i64);
            let mut kept: BoxIndex<Hsp> = BoxIndex::new();
            for item in std::iter::once(first).chain(std::iter::from_fn(|| it.next_if(|x| x.seed().part == part))) {
                if kept.contains_any(item.seed(), p.min_diag_sep) {
                    continue;
                }
                match item {
                    Prelim::Gapped(h) => kept.add(h),
                    Prelim::Skipped(init) => {
                        // the extension as its piece would have made it
                        let (rs, re) = ((init.so as i64 - p.margin as i64).max(lo), (init.so as i64 + p.margin as i64).min(hi));
                        self.load_exactly(genome, seq, rs, re);
                        let h = self.prelim(p, ctx.len, q, &init, rs, re);
                        if h.score >= ctx.cutoff {
                            kept.add(h);
                        }
                    }
                }
            }
            let mut list = purge_common(kept.into_vec(), true, |_, _, _, _| {}).0;
            list.sort_by(score_cmp);
            merge_chunk(&mut combined, list, lo);
        }
        combined
    }

    /// The traceback of one preliminary alignment of query strand `ci`
    /// against genome sequence `seq`, alone.
    pub fn trace(&mut self, p: &Prep, genome: &Genome, seq: usize, ci: u32, mut h: Hsp) -> Option<Found> {
        let ctx = &p.ctx[ci as usize];
        let q = &p.seq[ctx.start..ctx.start + ctx.len];
        let seq_len = genome.seq_len(seq) as i64;
        // the query and 3,000 letters of gaps on either side of wherever
        // the traceback starts within h
        let (rs, re) = self.load(genome, seq, h.s0, h.s1, ctx.len as i64 + 3100);
        if !self.trace_one(p, q, &mut h, rs, re, seq_len) {
            return None;
        }
        // as the traceback stage rescores a greedy alignment
        if p.greedy && !reevaluate(&mut h, q, &self.subj, rs, ctx.cutoff, &p.scoring) {
            return None;
        }
        if h.score <= 0 || h.ops.is_empty() {
            return None;
        }
        let cigar = self.cigar(q, rs, &h);
        Some(Found { ctx: ci, q0: h.q0, q1: h.q1, s0: h.s0, s1: h.s1, score: h.score, cigar })
    }

    /// The traceback stage (`Blast_TracebackFromHSPList`) for query strand
    /// `ci` against genome sequence `seq`, on its preliminary alignments
    /// from every piece of the sequence, less those whose e-value misses
    /// `-evalue` (`s_Blast_HSPListReapByPrelimEvalue`: the cutoff score
    /// does not round odd scores down, the e-value does, so with match
    /// score 2 an alignment scoring an odd cutoff goes here): each, best
    /// first, unless an alignment already found contains it, is redone
    /// with traceback; of
    /// those with a common end, the worse are cut back to where the better
    /// ends and rescored (`Blast_HSPReevaluateWithAmbiguitiesGapped`);
    /// then those inside a better one are dropped.
    pub fn traceback(&mut self, p: &Prep, genome: &Genome, seq: usize, ci: u32, prelim: Vec<Hsp>, skipped: Vec<Init>) -> Vec<Found> {
        let prelim = self.prelim_list(p, genome, seq, ci, prelim, skipped);
        self.traceback_list(p, genome, seq, ci, prelim)
    }

    /// The preliminary alignments BLAST saves for query strand `ci` against
    /// genome sequence `seq` ([`Worker::join`], less those whose e-value
    /// misses `-evalue`), which rank the sequence among the query's
    /// (`select_targets`).
    pub fn prelim_list(&mut self, p: &Prep, genome: &Genome, seq: usize, ci: u32, prelim: Vec<Hsp>, skipped: Vec<Init>) -> Vec<Hsp> {
        let mut prelim = self.join(p, genome, seq, ci, prelim, skipped);
        prelim.retain(|h| p.evalue(ci as usize, h.score) <= p.max_evalue);
        prelim
    }

    /// [`Worker::traceback`] on the list [`Worker::prelim_list`] gave.
    pub fn traceback_list(&mut self, p: &Prep, genome: &Genome, seq: usize, ci: u32, mut prelim: Vec<Hsp>) -> Vec<Found> {
        let ctx = &p.ctx[ci as usize];
        let q = &p.seq[ctx.start..ctx.start + ctx.len];
        let qlen = ctx.len as i64;
        let seq_len = genome.seq_len(seq) as i64;
        let sep = p.min_diag_sep;
        prelim.sort_by(score_cmp);
        let mut done: BoxIndex<Hsp> = BoxIndex::new();
        for mut h in prelim {
            if done.contains_any(&h, sep) {
                continue;
            }
            let (rs, re) = self.load(genome, seq, h.s0, h.s1, qlen + 3100);
            if self.trace_one(p, q, &mut h, rs, re, seq_len) {
                done.add(h);
            }
        }
        let (kept, extras) = purge_common(done.into_vec(), false, cut_ops);
        // the greedy extension takes no account of ambiguity codes, so
        // BLAST rescores every alignment; otherwise only those cut back
        let (mut list, rescore) = if p.greedy { (Vec::new(), [kept, extras].concat()) } else { (kept, extras) };
        for mut h in rescore {
            // what is left of it, and room to extend that over exact
            // matches to either end of the query
            let (rs, _) = self.load(genome, seq, h.s0, h.s1, qlen + 1);
            if reevaluate(&mut h, q, &self.subj, rs, ctx.cutoff, &p.scoring) {
                list.push(h);
            }
        }
        let (mut list, _) = purge_common(list, true, cut_ops);
        list.sort_by(score_cmp);
        let mut done: BoxIndex<Hsp> = BoxIndex::new();
        for h in list {
            if !done.contains_any(&h, sep) {
                done.add(h);
            }
        }
        let mut out = Vec::new();
        for h in done.into_vec() {
            if h.score <= 0 || h.ops.is_empty() {
                continue;
            }
            let (rs, _) = self.load(genome, seq, h.s0, h.s1, 0);
            let cigar = self.cigar(q, rs, &h);
            out.push(Found { ctx: ci, q0: h.q0, q1: h.q1, s0: h.s0, s1: h.s1, score: h.score, cigar });
        }
        out
    }

    /// Scans the words starting in the chunk (and ending in its BLAST
    /// chunk) for hits, after a warm-up over the words just before it in
    /// its BLAST chunk: those set the diagonals' state as the previous
    /// chunk left it, but their extensions are that chunk's.
    fn scan(&mut self, p: &Prep, c: &Chunk, rs: u64) {
        let word = &p.lookup.word;
        let wl = word.len as u64;
        let wmask = word.window_mask();
        // the last letter looked up; a word goes on past the lookup's
        // letters to p.word_len, all in the BLAST chunk
        let end = (c.end + wl - 1).min(c.hi.saturating_sub(p.word_len as u64 - wl));
        let ws = c.start.saturating_sub(p.warmup).max(rs);
        // a hit's diagonal is its subject position (from ws) less its query
        // position, plus the queries' length so it is never negative
        let qn = p.seq.len() as u64;
        let lookup = &p.lookup;
        let mut hits = std::mem::take(&mut self.hits);
        hits.clear();
        // a block's words that some query has, (subject position << 32) |
        // key, so that their two reads in the lookup (offsets, then
        // positions: each likely a cache miss) can be started ahead
        let mut keys = std::mem::take(&mut self.keys);
        let mut window = 0u64;
        let mut clean = 0u64;
        let mut from = ws;
        while from < end {
            let to = (from + SCAN_BLOCK).min(end);
            keys.clear();
            for i in from..to {
                let b = self.subj[(i - rs) as usize];
                if b < 4 {
                    window = ((window << 2) | b as u64) & wmask;
                    clean += 1;
                } else {
                    clean = 0;
                    continue;
                }
                if clean >= wl {
                    let k = word.key(window);
                    if lookup.present(k) {
                        keys.push(((i + 1 - wl - ws) << 32) | k as u64);
                    }
                }
            }
            for j in 0..keys.len() {
                if let Some(&x) = keys.get(j + PREFETCH_OFFSETS) {
                    lookup.prefetch_offsets(x as u32);
                }
                if let Some(&x) = keys.get(j + PREFETCH_POSITIONS) {
                    lookup.prefetch_positions(x as u32);
                }
                let sr = keys[j] >> 32;
                for &q in lookup.slice(keys[j] as u32) {
                    hits.push(((sr + qn - q as u64) << 32) | sr);
                }
                if hits.len() >= HIT_BATCH {
                    self.two_hits(p, &mut hits, ws, c.start, rs, qn);
                }
            }
            from = to;
        }
        self.two_hits(p, &mut hits, ws, c.start, rs, qn);
        self.hits = hits;
        self.keys = keys;
    }

    /// megablast's scan (`BlastNaWordFinder` with a megablast or small
    /// lookup table): the lookup words at every `st.step`-th position of
    /// the BLAST chunk (counted from its start) whose letters are all a,
    /// c, g or t, each hit made into a whole word ([`Worker::word_hit`]),
    /// then extended one diagonal at a time ([`Worker::stride_hit`]). A
    /// hit belongs to the piece its whole word starts in; the scan runs
    /// on past the piece's end as far as such a word can be looked up, and
    /// starts a warm-up before it, as [`Worker::scan`] does.
    fn scan_strided(&mut self, p: &Prep, st: &Stride, c: &Chunk, rs: u64) {
        let lut = st.lut as u64;
        let ext = (p.word_len - st.lut) as u64;
        let ws = c.start.saturating_sub(p.warmup).max(rs);
        // whole words start at most `ext` before their hit
        let base = ws.saturating_sub(ext).max(rs);
        let first = c.lo + (ws - c.lo).div_ceil(st.step) * st.step;
        // a lookup word lies inside the BLAST chunk
        let end = (c.end + ext).min((c.hi + 1).saturating_sub(lut));
        let qn = p.seq.len() as u64;
        let mut hits = std::mem::take(&mut self.hits);
        hits.clear();
        let mut s = first;
        while s < end {
            // (hits grow only where a word is looked up)
            self.probe(p, st, s, c, rs, base, qn, &mut hits);
            if hits.len() >= HIT_BATCH {
                self.stride_hits(p, st, &mut hits, base, c, rs, qn);
            }
            s += st.step;
        }
        self.stride_hits(p, st, &mut hits, base, c, rs, qn);
        self.hits = hits;
    }

    /// [`Worker::scan_strided`] for queries searched apart whose lookup
    /// words differ in size (each query's own, [`Prep::stride`]): each
    /// [`Stride`]'s scan of the piece, the scans in step a block of genome
    /// positions at a time, and their hits taken in genome order on each
    /// diagonal, as when each query is searched alone. (Queries apart, no
    /// two queries' words share a diagonal within a hit's reach.)
    fn scan_strided_groups(&mut self, p: &Prep, c: &Chunk, rs: u64) {
        let ws = c.start.saturating_sub(p.warmup).max(rs);
        let ext_max = p.strides.iter().map(|st| p.word_len - st.lut).max().unwrap_or(0) as u64;
        let base = ws.saturating_sub(ext_max).max(rs);
        let qn = p.seq.len() as u64;
        // each scan's next genome position, and where it ends
        let mut at: Vec<(u64, u64)> = p
            .strides
            .iter()
            .map(|st| {
                let ext = (p.word_len - st.lut) as u64;
                let first = c.lo + (ws - c.lo).div_ceil(st.step) * st.step;
                (first, (c.end + ext).min((c.hi + 1).saturating_sub(st.lut as u64)))
            })
            .collect();
        let mut hits = std::mem::take(&mut self.hits);
        hits.clear();
        let mut block_end = ws;
        loop {
            block_end += SCAN_BLOCK;
            let mut more = false;
            for (st, (s, end)) in p.strides.iter().zip(at.iter_mut()) {
                while *s < (*end).min(block_end) {
                    self.probe(p, st, *s, c, rs, base, qn, &mut hits);
                    *s += st.step;
                }
                more |= *s < *end;
            }
            if hits.len() >= HIT_BATCH || !more {
                self.stride_hits_groups(p, &mut hits, base, c, rs, qn);
            }
            if !more {
                break;
            }
        }
        self.hits = hits;
    }

    /// [`Worker::stride_hits`] for [`Worker::scan_strided_groups`]: the
    /// hits sorted by diagonal and genome position (the scans' hits are not
    /// in genome order), each extended with its query's [`Stride`].
    fn stride_hits_groups(&mut self, p: &Prep, hits: &mut Vec<u64>, base: u64, c: &Chunk, rs: u64, qn: u64) {
        hits.sort_unstable();
        for &h in hits.iter() {
            let sr = h & 0xffff_ffff;
            let s = base + sr;
            let q = (sr + qn - (h >> 32)) as usize;
            let st = p.stride(p.ctx_of(q));
            self.stride_hit(p, st, q, s, base, (c.start..c.end).contains(&s), rs);
        }
        hits.clear();
    }

    /// The lookup word of `st` at genome position `s`, if its letters are
    /// all a, c, g or t, looked up, and each query position with it made
    /// into a whole word ([`Worker::word_hit`]), pushed to `hits` by
    /// diagonal and position from `base`. An entry whose letters on neither
    /// side of the word ([`Stride::flank`]) match the genome's is passed
    /// over: [`Worker::word_hit`] would make no whole word of it.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn probe(&self, p: &Prep, st: &Stride, s: u64, c: &Chunk, rs: u64, base: u64, qn: u64, hits: &mut Vec<u64>) {
        let so = (s - rs) as usize;
        let mut key = 0u32;
        for &b in &self.subj[so..so + st.lut] {
            if b > 3 {
                return;
            }
            key = (key << 2) | b as u32;
        }
        if !st.lookup.present(key) {
            return;
        }
        let range = st.lookup.range(key);
        let qs = &st.lookup.positions()[range.clone()];
        let mut push = |q: u32| {
            if let Some((q0, s0)) = self.word_hit(p, st, q as usize, s, c, rs) {
                let sr = s0 - base;
                hits.push(((sr + qn - q0 as u64) << 32) | sr);
            }
        };
        // the genome's letters on each side, as the flank: an ambiguity code
        // as 0x100, which no query side equals; no filter where a side is
        // not loaded
        let side = |from: usize| {
            self.subj[from..from + FLANK].iter().try_fold(0u16, |f, &b| (b < 4).then_some((f << 2) | b as u16)).unwrap_or(0x100)
        };
        if st.flank.is_empty() || so < FLANK || so + st.lut + FLANK > self.subj.len() {
            qs.iter().for_each(|&q| push(q));
            return;
        }
        let (before, after) = (side(so - FLANK), side(so + st.lut));
        for (&q, &f) in qs.iter().zip(&st.flank[range]) {
            if f >> 8 == before || f & 0xff == after {
                push(q);
            }
        }
    }

    /// `s_BlastNaExtend` (`s_BlastSmallNaExtend` for the small table): the
    /// whole word of exact matches around the lookup hit of query position
    /// `q` (in [`Prep::seq`]) at genome position `s`: as far left as the
    /// matches go, up to the word's length less the lookup's, and from
    /// there a whole word, inside the BLAST chunk and the query strand.
    /// Returns where it starts, or None.
    fn word_hit(&self, p: &Prep, st: &Stride, q: usize, s: u64, c: &Chunk, rs: u64) -> Option<(usize, u64)> {
        let (lut, w) = (st.lut, p.word_len);
        let ext = w - lut;
        let seq = &p.seq;
        let subj = &self.subj;
        // a genome ambiguity code matches nothing; the small table reads a
        // query one as its low two bits
        let eq = |qi: usize, si: u64| {
            let (a, b) = (seq[qi], subj[(si - rs) as usize]);
            b < 4 && (a == b || (st.packed && a & 3 == b))
        };
        let ctx = &p.ctx[p.ctx_of(q)];
        let (q_lo, q_hi) = (ctx.start, ctx.start + ctx.len);
        let max_left = ext.min((s - c.lo) as usize).min(q - q_lo);
        let mut left = 0;
        while left < max_left && eq(q - 1 - left, s - 1 - left as u64) {
            left += 1;
        }
        if left < ext {
            let need = ext - left;
            if s + (lut + need) as u64 > c.hi || q + lut + need > q_hi {
                return None;
            }
            if !(0..need).all(|k| eq(q + lut + k, s + (lut + k) as u64)) {
                return None;
            }
        }
        Some((q - left, s - left as u64))
    }

    /// [`Worker::stride_hit`] on a batch of whole-word hits, one diagonal
    /// at a time and in genome order on each, as [`Worker::two_hits`].
    #[allow(clippy::too_many_arguments)]
    fn stride_hits(&mut self, p: &Prep, st: &Stride, hits: &mut Vec<u64>, base: u64, c: &Chunk, rs: u64, qn: u64) {
        sort_by_diagonal(hits, &mut self.sorted);
        for &h in hits.iter() {
            let sr = h & 0xffff_ffff;
            let s = base + sr;
            let q = (sr + qn - (h >> 32)) as usize;
            self.stride_hit(p, st, q, s, base, (c.start..c.end).contains(&s), rs);
        }
        hits.clear();
    }

    /// `s_BlastnDiagHashExtendInitialHit` for megablast's whole words (one
    /// hit enough): a word not inside what its diagonal has explored is
    /// checked against the lookup ([`Worker::masked_word`], which may move
    /// it along its diagonal), then extended without gaps as in
    /// [`Worker::one_hit`]; kept only if `keep`.
    #[allow(clippy::too_many_arguments)]
    fn stride_hit(&mut self, p: &Prep, st: &Stride, q: usize, s: u64, base: u64, keep: bool, rs: u64) {
        let s_pos = self.off + (s - base) as u32;
        let d = (s_pos.wrapping_sub(q as u32) & self.mask) as usize;
        if s_pos < self.diag[d] & !SAVED {
            return;
        }
        let Some((q, s)) = self.masked_word(p, st, q, s, rs) else { return };
        let ci = p.ctx_of(q);
        let ctx = &p.ctx[ci];
        let fail = self.off + (s + p.word_len as u64 - base) as u32;
        if let Some(table) = &p.approx {
            let (qs, q_first) = p.approx_query(ci);
            let (base_rel, s_rel, s_len) = ((rs - self.lo) as usize, (s - self.lo) as usize, (self.hi - self.lo) as usize);
            if align::ungapped_approx(qs, q - q_first, &self.subj, base_rel, s_rel, s_len, table, ctx.ungapped_x) < ctx.reduced_cutoff {
                self.diag[d] = fail;
                return;
            }
        }
        let qo = q - ctx.start;
        let qs = &p.seq[ctx.start..ctx.start + ctx.len];
        let so = (s - rs) as usize;
        let u = align::ungapped(qs, &self.subj, qo, so, &p.scoring.m, ctx.ungapped_x);
        if u.score >= ctx.ungapped_cutoff {
            if keep {
                self.inits.push(Init {
                    part: 0,
                    ctx: ci as u32,
                    qo: qo as u32,
                    so: s,
                    q0: u.q as u32,
                    s0: rs + u.s as u64,
                    len: u.len as u32,
                    score: u.score,
                });
            }
            let s_end = rs + (u.s + u.len) as u64;
            self.diag[d] = (self.off + (s_end - base) as u32) | SAVED;
        } else {
            self.diag[d] = fail;
        }
    }

    /// `s_TypeOfWord` (one word, with BLAST's soft masking): the whole
    /// word at query `q`, genome `s` stands if its last lookup word is in
    /// the lookup; its start moves right to the first lookup word that is,
    /// its end as far (inside the query strand and the BLAST chunk), and
    /// the lookup words back from the new end, a lookup word apart, must
    /// all be in the lookup. A lookup word is in it if the query's is
    /// indexed and the genome's is the same. Returns where the word then
    /// starts, or None.
    fn masked_word(&self, p: &Prep, st: &Stride, q: usize, s: u64, rs: u64) -> Option<(usize, u64)> {
        let (lut, w) = (st.lut, p.word_len);
        let masked = |qp: usize, sp: u64| {
            let so = (sp - rs) as usize;
            !st.indexed(qp) || self.subj[so..so + lut] != p.seq[qp..qp + lut]
        };
        let (mut q0, mut s0) = (q, s);
        let (mut q_end, mut s_end) = (q + w, s + w as u64);
        let ctx = &p.ctx[p.ctx_of(q_end)];
        let q_range = ctx.start + ctx.len;
        if masked(q_end - lut, s_end - lut as u64) {
            return None;
        }
        while masked(q0, s0) {
            q0 += 1;
            s0 += 1;
        }
        let ext_to = w - (q_end - q0);
        let ext_max = (q_range - q_end).min((self.hi - s_end) as usize);
        if ext_to > ext_max {
            return None;
        }
        q_end += ext_to;
        s_end += ext_to as u64;
        let (mut qp, mut sp) = (q_end as i64 - lut as i64, s_end as i64 - lut as i64);
        while sp > s0 as i64 {
            if masked(qp as usize, sp as u64) {
                return None;
            }
            qp -= lut as i64;
            sp -= lut as i64;
        }
        Some((q0, s0))
    }

    /// Puts in `hits` the word hits from `given` that [`Worker::scan`]
    /// would find in chunk `c`, as it puts them, sorted by diagonal and
    /// then subject position. Returns where the chunk's scan would start
    /// (subject positions count from there), or None if no two hits on
    /// one diagonal are close enough to be a pair.
    fn given_hits(&mut self, p: &Prep, genome: &Genome, c: &Chunk, rs: u64, given: &[u64]) -> Option<u64> {
        let wl = p.lookup.word.len as u64;
        // as the scan: words from ws, starting before the chunk's end and
        // ending inside its BLAST chunk
        let ws = c.start.saturating_sub(p.warmup).max(rs);
        let end = c.end.min((c.hi + 1).saturating_sub(wl));
        let base = genome.packed_start(c.seq);
        let qn = p.seq.len() as u64;
        let at = |s: u64| given.partition_point(|&h| h >> GIVEN_Q_BITS < base + s);
        self.hits.clear();
        if ws < end {
            for &h in &given[at(ws)..at(end)] {
                let sr = (h >> GIVEN_Q_BITS) - base - ws;
                let q = h & ((1 << GIVEN_Q_BITS) - 1);
                self.hits.push(((sr + qn - q) << 32) | sr);
            }
        }
        self.hits.sort_unstable();
        // a pair is two hits on a diagonal at most `window` apart, and
        // then so are two hits in a row on it (this skip holds for the
        // two-hit rule only: a task that extends single hits must not skip)
        let pair = self.hits.windows(2).any(|h| h[0] >> 32 == h[1] >> 32 && (h[1] - h[0]) <= p.window as u64);
        pair.then_some(ws)
    }

    /// The two-hit stage on a batch of word hits, one diagonal at a time:
    /// a diagonal's state depends only on the hits on it, in subject
    /// order, so this finds what taking the hits in subject order finds,
    /// with the two-hit table read in order rather than at random.
    fn two_hits(&mut self, p: &Prep, hits: &mut Vec<u64>, ws: u64, start: u64, rs: u64, qn: u64) {
        sort_by_diagonal(hits, &mut self.sorted);
        self.two_hits_sorted(p, hits, ws, start, rs, qn);
    }

    /// [`Worker::two_hits`] on hits sorted already.
    fn two_hits_sorted(&mut self, p: &Prep, hits: &mut Vec<u64>, ws: u64, start: u64, rs: u64, qn: u64) {
        for &h in hits.iter() {
            let sr = h & 0xffff_ffff;
            let s = ws + sr;
            let q = (sr + qn - (h >> 32)) as usize;
            if p.window == 0 {
                self.one_hit(p, q, s, ws, s >= start, rs);
            } else {
                self.two_hit(p, q, s, ws, s >= start, rs);
            }
        }
        hits.clear();
    }

    /// `s_BlastnDiagHashExtendInitialHit` with one hit enough (window 0,
    /// as blastn, blastn-short and megablast): a word hit not inside what
    /// its diagonal has already explored, whose letters beyond the lookup's
    /// match too, is extended without gaps; the diagonal is then explored
    /// to the end of the extension if it passes the gap trigger, else to
    /// the end of the word. With [`Prep::approx`] the extension is scored
    /// four letters at a time first, and redone exactly only if that
    /// reaches [`Ctx::reduced_cutoff`](super::Ctx).
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn one_hit(&mut self, p: &Prep, q: usize, s: u64, base: u64, keep: bool, rs: u64) {
        let s_pos = self.off + (s - base) as u32;
        let d = (s_pos.wrapping_sub(q as u32) & self.mask) as usize;
        if s_pos < self.diag[d] & !SAVED {
            return;
        }
        let (wl, full) = (p.lookup.word.len, p.word_len);
        let so = (s - rs) as usize;
        if full > wl && p.seq[q + wl..q + full] != self.subj[so + wl..so + full] {
            return;
        }
        let ci = p.ctx_of(q);
        let ctx = &p.ctx[ci];
        let fail = s_pos + full as u32;
        if let Some(table) = &p.approx {
            // BLAST's offsets: its queries lack mmat's first sentinel, its
            // subject offsets count from the BLAST chunk
            let (qs, q_first) = p.approx_query(ci);
            let (base_rel, s_rel, s_len) = ((rs - self.lo) as usize, (s - self.lo) as usize, (self.hi - self.lo) as usize);
            if align::ungapped_approx(qs, q - q_first, &self.subj, base_rel, s_rel, s_len, table, ctx.ungapped_x) < ctx.reduced_cutoff {
                self.diag[d] = fail;
                return;
            }
        }
        let qo = q - ctx.start;
        let qs = &p.seq[ctx.start..ctx.start + ctx.len];
        // a contiguous word's letters are the same a, c, g or t in both
        // (the lookup and the scan take only those), so each scores a match
        let known = if p.lookup.word.key_bits == 2 * wl as u32 { wl } else { 0 };
        debug_assert!((0..known).all(|k| p.seq[q + k] < 4 && p.seq[q + k] == self.subj[so + k]));
        let u = align::ungapped_from(qs, &self.subj, qo, so, &p.scoring.m, ctx.ungapped_x, known);
        if u.score >= ctx.ungapped_cutoff {
            if keep {
                self.inits.push(Init {
                    part: 0,
                    ctx: ci as u32,
                    qo: qo as u32,
                    so: s,
                    q0: u.q as u32,
                    s0: rs + u.s as u64,
                    len: u.len as u32,
                    score: u.score,
                });
            }
            let s_end = rs + (u.s + u.len) as u64;
            self.diag[d] = (self.off + (s_end - base) as u32) | SAVED;
        } else {
            self.diag[d] = fail;
        }
    }

    /// `s_BlastnDiagHashExtendInitialHit` for dc-megablast (window 40, no
    /// off-diagonal search): a hit is extended if it is the second on its
    /// diagonal, starting at or after the end of the first and ending at
    /// most `window` after it, with [`Prep::approx`] as in `one_hit`.
    /// Subject positions in the table count from `base`; the hit is kept
    /// only if `keep`.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn two_hit(&mut self, p: &Prep, q: usize, s: u64, base: u64, keep: bool, rs: u64) {
        let s_pos = self.off + (s - base) as u32;
        let s_end_pos = s_pos + p.lookup.word.len as u32;
        let d = (s_pos.wrapping_sub(q as u32) & self.mask) as usize;
        let e = self.diag[d];
        let last = e & !SAVED;
        if s_pos < last {
            return;
        }
        if e & SAVED != 0 || s_end_pos > last + p.window {
            self.diag[d] = s_end_pos;
            return;
        }
        let ci = p.ctx_of(q);
        let ctx = &p.ctx[ci];
        if let Some(table) = &p.approx {
            // as in one_hit: below the reduced cutoff four letters at a
            // time, the hit fails without an exact extension
            let (qs, q_first) = p.approx_query(ci);
            let (base_rel, s_rel, s_len) = ((rs - self.lo) as usize, (s - self.lo) as usize, (self.hi - self.lo) as usize);
            if align::ungapped_approx(qs, q - q_first, &self.subj, base_rel, s_rel, s_len, table, ctx.ungapped_x) < ctx.reduced_cutoff {
                self.diag[d] = s_end_pos;
                return;
            }
        }
        let qo = q - ctx.start;
        let qs = &p.seq[ctx.start..ctx.start + ctx.len];
        let so = (s - rs) as usize;
        let u = align::ungapped(qs, &self.subj, qo, so, &p.scoring.m, ctx.ungapped_x);
        if u.score >= ctx.ungapped_cutoff {
            if keep {
                self.inits.push(Init {
                    part: 0,
                    ctx: ci as u32,
                    qo: qo as u32,
                    so: s,
                    q0: u.q as u32,
                    s0: rs + u.s as u64,
                    len: u.len as u32,
                    score: u.score,
                });
            }
            let s_end = rs + (u.s + u.len) as u64;
            self.diag[d] = (self.off + (s_end - base) as u32) | SAVED;
        } else {
            self.diag[d] = s_end_pos;
        }
    }

    /// The preliminary gapped stage (`BLAST_GetGappedScore`) on this
    /// chunk's ungapped hits: per query strand, the score-only alignments
    /// that pass the cutoff, each from the best hit none before contains.
    ///
    /// With `from_ends` (for [`Worker::run_prelim`]), each alignment is
    /// extended from the ends of its ungapped hit rather than from its
    /// middle as BLAST does: much the same score, for a fraction of the
    /// work, as most hits are not extended far.
    fn prelims(&mut self, p: &Prep, rs: i64, re: i64, from_ends: bool) -> Vec<(u32, Vec<Hsp>, Vec<Init>)> {
        let mut inits = std::mem::take(&mut self.inits);
        // per query strand (containment is only within one), in BLAST's
        // order
        inits.sort_unstable_by(|a, b| a.ctx.cmp(&b.ctx).then_with(|| seed_cmp(a, b)));
        let mut out = Vec::new();
        let sep = p.min_diag_sep;
        for group in inits.chunk_by(|a, b| a.ctx == b.ctx) {
            let ci = group[0].ctx as usize;
            let ctx = &p.ctx[ci];
            let q = &p.seq[ctx.start..ctx.start + ctx.len];
            let mut prelim: BoxIndex<Hsp> = BoxIndex::new();
            let mut skipped = Vec::new();
            for init in group {
                if prelim.contains_any(init, sep) {
                    if !from_ends {
                        skipped.push(*init);
                    }
                    continue;
                }
                // (megablast's greedy extension is quick as it is)
                let h = if from_ends && !p.greedy {
                    self.prelim_from_ends(p, ctx.len, q, init, rs, re)
                } else {
                    self.prelim(p, ctx.len, q, init, rs, re)
                };
                if h.score >= ctx.cutoff {
                    prelim.add(h);
                }
            }
            if !prelim.is_empty() {
                out.push((ci as u32, prelim.into_vec(), skipped));
            }
        }
        self.inits = inits;
        out
    }

    /// `s_BlastDynProgNtGappedAlignment`: the score-only gapped extension
    /// from an ungapped alignment (for megablast, [`Worker::prelim_greedy`]).
    fn prelim(&mut self, p: &Prep, qlen: usize, q: &[u8], init: &Init, rs: i64, re: i64) -> Hsp {
        if p.greedy {
            return self.prelim_greedy(p, q, init, rs, re);
        }
        let (mut qo, mut so) = (init.qo as i64, init.so as i64);
        if init.s0 as i64 + init.len as i64 >= so + 8 {
            qo += 3;
            so += 3;
        }
        let adj = 4 - so % 4;
        let (mut ql, mut sl) = (qo + adj, so + adj);
        if ql > qlen as i64 || sl > re {
            ql -= 4;
            sl -= 4;
        }
        let x = p.ctx[init.ctx as usize].gap_x.min(init.score);
        let sc = &p.scoring;
        let q_rev = p.strand_rev(init.ctx as usize);
        let Worker { dp, subj, .. } = self;
        let subj: &[u8] = subj;
        let mut h = Hsp { q0: ql, q1: ql, s0: sl, s1: sl, score: 0, gq: qo, gs: so, ops: Vec::new(), seed: *init };
        if ql < 0 || ql > qlen as i64 || sl < rs || sl > re {
            return h;
        }
        // to the left, the start letters included: rows are the subject
        let base = (sl - rs) as usize;
        let qlu = ql as usize;
        // B to the left is the query backwards: the end of its reversed copy
        let (left, ao, bo) = dp.score_only(base, |i| subj[base - i], &q_rev[qlen - qlu..], &sc.m, sc.open, sc.extend, x);
        h.q0 = ql - bo as i64;
        h.s0 = sl - ao as i64;
        let mut right = 0;
        if ql < qlen as i64 && sl < re {
            let (r, ao, bo) = dp.score_only((re - sl) as usize, |i| subj[base + i - 1], &q[qlu..], &sc.m, sc.open, sc.extend, x);
            right = r;
            h.q1 = ql + bo as i64;
            h.s1 = sl + ao as i64;
        }
        h.score = left + right;
        h
    }

    /// The greedy branch of `BLAST_GetGappedScore` (megablast): the
    /// score-only greedy extension from the middle of the ungapped
    /// alignment, within the subject held in `subj` (letters `rs..re`),
    /// its traceback to start in the middle of its longest run of matches.
    fn prelim_greedy(&mut self, p: &Prep, q: &[u8], init: &Init, rs: i64, re: i64) -> Hsp {
        let q_off = init.q0 as i64 + init.len as i64 / 2;
        let s_off = init.s0 as i64 + init.len as i64 / 2;
        let sc = &p.scoring;
        let Worker { greedy, subj, .. } = self;
        let g = greedy.extend(q, subj, rs, q_off, s_off, (rs, re), p.ctx[init.ctx as usize].gap_x, (sc.reward, sc.penalty), false);
        Hsp { q0: g.q0, q1: g.q1, s0: g.s0, s1: g.s1, score: g.score, gq: g.seed_q, gs: g.seed_s, ops: Vec::new(), seed: *init }
    }

    /// A score-only gapped extension of an ungapped hit, outward from each of
    /// its ends: the hit's score plus the best extension to the left of its
    /// start and to the right of its end. The traceback starts at the hit's
    /// word.
    fn prelim_from_ends(&mut self, p: &Prep, qlen: usize, q: &[u8], init: &Init, rs: i64, re: i64) -> Hsp {
        let (q0, q1) = (init.q0 as usize, (init.q0 + init.len) as usize);
        let (s0, s1) = (init.s0 as i64, init.s0 as i64 + init.len as i64);
        let x = p.ctx[init.ctx as usize].gap_x.min(init.score);
        let sc = &p.scoring;
        let q_rev = p.strand_rev(init.ctx as usize);
        let Worker { dp, subj, .. } = self;
        let subj: &[u8] = subj;
        // to the left: subject and query backwards from the hit's start
        let start = (s0 - rs) as usize;
        let (left, ls, lq) = dp.score_only(start, |i| subj[start - i], &q_rev[qlen - q0..], &sc.m, sc.open, sc.extend, x);
        // to the right, from its end
        let end = (s1 - rs) as usize;
        let (right, rs_, rq) = dp.score_only((re - s1).max(0) as usize, |i| subj[end + i - 1], &q[q1..], &sc.m, sc.open, sc.extend, x);
        Hsp {
            q0: (q0 - lq) as i64,
            q1: (q1 + rq) as i64,
            s0: s0 - ls as i64,
            s1: s1 + rs_ as i64,
            score: init.score + left + right,
            gq: init.qo as i64,
            gs: init.so as i64,
            ops: Vec::new(),
            seed: *init,
        }
    }

    /// `BLAST_GappedAlignmentWithTraceback` for one preliminary alignment,
    /// from a start inside it, on the subject in `subj` (letters `rs..re`
    /// of a sequence of `seq_len`); false if no start is found.
    fn trace_one(&mut self, p: &Prep, q: &[u8], h: &mut Hsp, rs: i64, re: i64, seq_len: i64) -> bool {
        let sc = &p.scoring;
        let gap_x_final = p.ctx[h.seed.ctx as usize].gap_x_final;
        let qlen = q.len() as i64;
        let Worker { dp, greedy, subj, ops_l, ops_r, rev, .. } = self;
        let subj: &[u8] = subj;
        let (mut gq, mut gs) = (h.gq, h.gs);
        align::start_nucl(q, subj, rs, h.q0, h.q1, h.s0, h.s1, &mut gq, &mut gs);
        if gq < 0 || gq >= qlen || gs < rs || gs >= re {
            return false;
        }
        // AdjustSubjectRange: at most the rest of the query plus 3,000
        // letters of gaps on either side
        let (mut lo, mut hi) = (rs, re);
        if seq_len >= 90_000 {
            lo = lo.max(gs - (gq + 3000));
            hi = hi.min(gs + (qlen - gq + 3000));
        }
        if p.greedy {
            // BLAST_GreedyGappedAlignment with traceback, from the start
            let g = greedy.extend(q, subj, rs, gq, gs, (lo, hi), gap_x_final, (sc.reward, sc.penalty), true);
            (h.q0, h.q1, h.s0, h.s1, h.score) = (g.q0, g.q1, g.s0, g.s1, g.score);
            (h.gq, h.gs) = (gq, gs);
            h.ops = g.ops;
            return true;
        }
        let gsr = (gs - rs) as usize;
        let gqu = gq as usize;
        ops_l.clear();
        ops_r.clear();
        // B to the left: the subject backwards from the start letter
        rev.clear();
        rev.extend(subj[(lo - rs) as usize..=gsr].iter().rev());
        let (left, pq_l, ps_l) = dp.traceback(gqu + 1, |i| q[gqu + 1 - i], rev, &sc.m, sc.open, sc.extend, gap_x_final, ops_l);
        let n_r = (hi - gs - 1).max(0) as usize;
        let (right, pq_r, ps_r) =
            dp.traceback((qlen - gq - 1) as usize, |i| q[gqu + i], &subj[gsr + 1..gsr + 1 + n_r], &sc.m, sc.open, sc.extend, gap_x_final, ops_r);
        h.q0 = gq - pq_l as i64 + 1;
        h.s0 = gs - ps_l as i64 + 1;
        h.q1 = gq + pq_r as i64 + 1;
        h.s1 = gs + ps_r as i64 + 1;
        h.score = left + right;
        h.gq = gq;
        h.gs = gs;
        let mut ops: Vec<(Edit, u32)> = Vec::new();
        for &e in ops_l.iter().chain(ops_r.iter().rev()) {
            match ops.last_mut() {
                Some((op, n)) if *op == e => *n += 1,
                _ => ops.push((e, 1)),
            }
        }
        h.ops = ops;
        true
    }

    /// The path of `h` as a CIGAR with = and X.
    fn cigar(&self, q: &[u8], rs: i64, h: &Hsp) -> Cigar {
        let mut c = Cigar::new();
        let (mut qi, mut si) = (h.q0 as usize, (h.s0 - rs) as usize);
        for &(op, n) in &h.ops {
            match op {
                Edit::Sub => {
                    for _ in 0..n {
                        let same = q[qi] == self.subj[si];
                        c.push(if same { Op::Match } else { Op::Mismatch }, 1);
                        qi += 1;
                        si += 1;
                    }
                }
                Edit::Del => {
                    c.push(Op::Deletion, n as u64);
                    si += n as usize;
                }
                Edit::Ins => {
                    c.push(Op::Insertion, n as u64);
                    qi += n as usize;
                }
            }
        }
        c
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// By diagonal, and on each diagonal in the order given, for diagonals
    /// needing one, two and three 12-bit digits.
    #[test]
    fn sorts_by_diagonal_keeping_order() {
        let mut rng = crate::genome::tests::Rng::new(3);
        for max_diag in [100u64, 5_000_000, 3_000_000_000] {
            let v: Vec<u64> = (0..20_000u64).map(|i| (rng.below(max_diag) << 32) | i).collect();
            let mut got = v.clone();
            sort_by_diagonal(&mut got, &mut Vec::new());
            let mut want = v;
            want.sort_by_key(|h| h >> 32);
            assert_eq!(got, want, "{max_diag}");
        }
        let mut empty = Vec::new();
        sort_by_diagonal(&mut empty, &mut Vec::new());
        assert!(empty.is_empty());
    }

    /// An alignment as query and subject start and end, and score.
    struct B(i64, i64, i64, i64, i32);

    impl Boxed for B {
        fn b(&self) -> (i64, i64, i64, i64, i32) {
            (self.0, self.1, self.2, self.3, self.4)
        }
    }

    /// `add` keeps every alignment, but one sharing a start or an end with
    /// a better one in the tree stays out of it, and so contains nothing;
    /// a better one takes the place of a worse one.
    #[test]
    fn the_tree_keeps_out_the_worse_of_a_common_end() {
        let inner = B(54, 64, 1069, 1079, 10);
        let mut t = BoxIndex::new();
        t.add(B(57, 87, 1069, 1099, 30));
        // the same end, lower score: kept, not in the tree
        t.add(B(51, 87, 1069, 1099, 13));
        assert!(!t.contains_any(&inner, 50));
        // as push puts it, it would hold the inner one
        let mut p = BoxIndex::new();
        p.push(B(57, 87, 1069, 1099, 30));
        p.push(B(51, 87, 1069, 1099, 13));
        assert!(p.contains_any(&inner, 50));
        // a better one with the same start takes the first one's place:
        // what lies in the first alone is no longer held
        let tail = B(82, 86, 1094, 1098, 5);
        assert!(t.contains_any(&tail, 50));
        t.add(B(57, 80, 1069, 1092, 31));
        assert!(!t.contains_any(&tail, 50));
        assert!(t.contains_any(&B(60, 70, 1072, 1082, 10), 50));
        // equal scores: the shorter on the query wins; on a full tie, the
        // one in the tree
        let mut e = BoxIndex::new();
        e.add(B(0, 20, 100, 120, 15));
        e.add(B(0, 18, 100, 118, 15));
        assert!(!e.contains_any(&B(1, 19, 101, 119, 15), 0));
        assert!(e.contains_any(&B(1, 17, 101, 117, 15), 0));
        e.add(B(0, 18, 100, 118, 15));
        assert_eq!(e.into_vec().len(), 3);
    }
}
