//! One-to-one nets: from the alignments of a query genome with a target
//! genome, the allelic set, in which every base of either genome is in at
//! most one alignment.
//!
//! Two genomes' local alignments include, besides the allelic ones,
//! alignments between paralogous copies: segmental duplications, repeats,
//! the copy of a region that one genome has twice. Called on as they are,
//! these make false differences (false heterozygous sites between two
//! haplotypes). [`net`] keeps one alignment for each base, chosen as UCSC's
//! `chainNet` chooses, by the score of the chain it belongs to:
//!
//! 1. **Chains.** Alignments between the same two sequences on the same
//!    strand, in the same order on both, with gaps of at most
//!    [`NetOptions::max_gap`] between them, are joined into chains: the best
//!    chain ending at each alignment, by dynamic programming, then the chains
//!    taken best first, each alignment in one chain.
//! 2. **Scores.** An alignment scores 1 for each match, -1 for each
//!    mismatch, and `gap(L)` for each run of `L` inserted or deleted bases,
//!    where `gap(L)` is `L / 100` (rounded down) plus twice the number of
//!    binary digits of `L` (1 base costs 2, 10 bases 8, 100 bases 15, 1 kb 30,
//!    10 kb 128, 100 kb 1,034). A chain scores the sum of its alignments,
//!    less `gap` of the unaligned bases between each two on the query and on
//!    the target, and less any bases where the two overlap.
//! 3. **The net.** Chains are taken in order of score, best first, and each
//!    alignment of a chain is kept where none of its bases, on either genome,
//!    is in an alignment kept before. An alignment that is partly covered is
//!    cut to the stretches that are not, each ending in matches; stretches
//!    shorter than [`NetOptions::min_len`] are dropped, and so is a chain
//!    whose kept stretches score less than [`NetOptions::min_score`].
//! 4. **Synteny.** Only aligned bases are covered, so the stretch between
//!    two alignments of a chain is free for another. A chain that lies
//!    inside the span of a better chain kept, on either genome, is kept only
//!    if it is syntenic with it: on the same two sequences, and on the other
//!    genome within [`NetOptions::max_gap`] of the gap it fills (an
//!    inversion, or more of the same region), or if what is left of it
//!    scores at least [`NetOptions::min_nonsyntenic`]. This drops the
//!    paralogous pairs that would otherwise fill gaps: a stretch only one
//!    genome has (a transposon inserted in one haplotype) aligned with an
//!    unrelated stretch only the other has. It is UCSC's `netSyntenic` and
//!    `netFilter -syn`, made symmetric.
//!
//! So the copy of a segmental duplication whose alignment chains with its
//! flanks (the allelic copy) is kept, and the other copy is not, on either
//! genome, and an inversion inside a chain is kept too.
//!
//! [`paftools`] gives the other rule people use, `paftools.js call`'s
//! (minimap2): the target's bases covered by exactly one alignment of at
//! least 10 kb, counted where that alignment is at least 50 kb.
//!
//! ```
//! use mmat::{Alignment, Span};
//! use mmat::net::{net, NetOptions};
//!
//! // query 0..50,000 matches target 0..50,000 and 50,000..100,000 matches
//! // 70,000..120,000; the target's 50,000..70,000 is a second copy of the
//! // query's 30,000..50,000
//! let aln = |q: u64, t: u64, len: u64| {
//!     Alignment::new(Span::new(0, q, q + len), Span::new(0, t, t + len), false, format!("{len}=").parse()?)
//! };
//! let alns = [aln(0, 0, 50_000)?, aln(50_000, 70_000, 50_000)?, aln(30_000, 50_000, 20_000)?];
//! let n = net(&alns, &NetOptions::default())?;
//! // the two flanking alignments make one chain, which the net keeps whole;
//! // the copy's alignment covers query bases already kept, so it goes
//! assert_eq!(n.kept.iter().map(|p| p.source).collect::<Vec<_>>(), [0, 1]);
//! assert!(n.kept.iter().all(|p| p.whole && p.chain == 0));
//! assert_eq!(n.target_once, [Span::new(0, 0, 50_000), Span::new(0, 70_000, 120_000)]);
//! assert_eq!(n.query_once, [Span::new(0, 0, 100_000)]);
//! # Ok::<(), mmat::Error>(())
//! ```

use std::collections::{BTreeMap, HashMap};

use crate::paf::Record;
use crate::{Alignment, Cigar, Error, Op, Result, Span};

/// Settings for [`net`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct NetOptions {
    /// The longest gap, on the query or the target, between two alignments of
    /// one chain (default 100,000, minimap2's for assemblies).
    pub max_gap: u64,
    /// Chains scoring less, or whose stretches left once better chains are
    /// kept score less, are dropped (default 1,000: about a kilobase of
    /// close alignment).
    pub min_score: i64,
    /// Stretches of an alignment left with fewer bases than this on the query
    /// or the target, once it is cut where better chains cover it, are
    /// dropped (default 100, FastGA's shortest alignment).
    pub min_len: u64,
    /// A chain inside a better chain's span, on either genome, that is not
    /// syntenic with it (see the [module](self)) is dropped unless what is
    /// left of it scores at least this (default 20,000; 0 keeps them all).
    pub min_nonsyntenic: i64,
}

impl Default for NetOptions {
    fn default() -> NetOptions {
        NetOptions { max_gap: 100_000, min_score: 1_000, min_len: 100, min_nonsyntenic: 20_000 }
    }
}

/// An alignment the net keeps, whole or in part.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Piece {
    /// The input alignment it comes from (its index).
    pub source: usize,
    /// The alignment kept: the input's, or a stretch of it.
    pub aln: Alignment,
    /// The input alignment is kept whole.
    pub whole: bool,
    /// Columns `columns.0..columns.1` of the input's path are this piece's.
    pub columns: (u64, u64),
    /// The chain it is in: an index into [`Net::chains`].
    pub chain: usize,
}

/// A chain of alignments, as [`net`] makes them.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Chain {
    /// The input alignments in it (their indices), in order along the query.
    pub members: Vec<usize>,
    /// Its score (see the [module](self) for how it is counted).
    pub score: i64,
    /// What the net did with it.
    pub fate: Fate,
}

/// What [`net`] did with a chain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fate {
    /// Kept, whole or in part.
    Kept,
    /// Dropped: it scores under [`NetOptions::min_score`].
    LowScore,
    /// Dropped: better chains cover it, all but stretches under
    /// [`NetOptions::min_len`] or scoring under [`NetOptions::min_score`].
    Covered,
    /// Dropped: it lies inside a better chain's span without being syntenic
    /// with it, and scores under [`NetOptions::min_nonsyntenic`].
    Nonsyntenic,
}

/// What [`net`] keeps.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Net {
    /// The alignments kept, and the stretches kept of those cut: in input
    /// order, the stretches of one along its path.
    pub kept: Vec<Piece>,
    /// The chains, best first.
    pub chains: Vec<Chain>,
    /// The chain of each input alignment (an index into `chains`).
    pub chain_of: Vec<usize>,
    /// The query's bases in a kept alignment (each in exactly one), by
    /// sequence and start, touching stretches joined.
    pub query_once: Vec<Span>,
    /// The same for the target.
    pub target_once: Vec<Span>,
}

/// The one-to-one net of `alns`, the alignments of a query genome with a
/// target genome (see the [module](self) for how it chooses).
///
/// An alignment's query and target sequences are its spans' `seq`s, so the
/// alignments must number the sequences of each genome the same way, as one
/// run of [`align`](crate::align) or the PAF lines of one file do; an
/// alignment of a genome with itself is netted as if its query and target
/// were two genomes. Each alignment must have its path, as
/// [`Alignment::new`] makes them and `GenomeAlignment::alignment` gives
/// them.
pub fn net(alns: &[Alignment], opts: &NetOptions) -> Result<Net> {
    if opts.min_len == 0 {
        return Err(Error::invalid("the net's shortest stretch (min_len) must be at least 1"));
    }
    let scores: Vec<i64> = alns.iter().map(|a| path_score(a.stored_cigar())).collect();
    let mut chains = chain(alns, &scores, opts.max_gap);
    let mut chain_of = vec![0; alns.len()];
    for (c, ch) in chains.iter().enumerate() {
        for &m in &ch.members {
            chain_of[m] = c;
        }
    }

    let (mut cover_q, mut cover_t) = (Cover::default(), Cover::default());
    let mut kept = Vec::new();
    let mut order = Vec::new();
    // the chains kept, and those of them on each query and target sequence
    let mut placed: Vec<Placed> = Vec::new();
    let (mut on_q, mut on_t): (Vec<Vec<usize>>, Vec<Vec<usize>>) = (Vec::new(), Vec::new());
    for (c, ch) in chains.iter_mut().enumerate() {
        if ch.score < opts.min_score {
            ch.fate = Fate::LowScore;
            continue;
        }
        // the chain's own pieces cover too, for its later alignments
        let (mut own_q, mut own_t) = (Cover::default(), Cover::default());
        let mut pieces = Vec::new();
        let mut left = 0i64;
        order.clear();
        order.extend(ch.members.iter().copied());
        order.sort_by_key(|&m| (std::cmp::Reverse(scores[m]), m));
        for &m in &order {
            let a = &alns[m];
            let cols = cigar_columns(a.stored_cigar());
            let free = free_columns(a, [&cover_q, &own_q], [&cover_t, &own_t]);
            if free == [(0, cols)] {
                // nothing covers it: kept as it is, whatever its length
                left += scores[m];
                own_q.insert(a.query.seq, a.query.start, a.query.end);
                own_t.insert(a.target.seq, a.target.start, a.target.end);
                pieces.push(Piece { source: m, aln: a.clone(), whole: true, columns: (0, cols), chain: c });
                continue;
            }
            // (in order along the path, which is walked once for them all)
            let mut walk = Walk::new(a);
            for (f0, f1) in free {
                let Some(p) = cut(a, &mut walk, f0, f1, opts.min_len)? else { continue };
                left += path_score(p.aln.stored_cigar());
                own_q.insert(p.aln.query.seq, p.aln.query.start, p.aln.query.end);
                own_t.insert(p.aln.target.seq, p.aln.target.start, p.aln.target.end);
                pieces.push(Piece { source: m, chain: c, ..p });
            }
        }
        if pieces.is_empty() || left < opts.min_score {
            ch.fate = Fate::Covered;
            continue;
        }
        let me = Placed::of(&pieces);
        if left < opts.min_nonsyntenic {
            // the best chain kept whose span holds this one's, on each genome
            let within = |on: &[Vec<usize>], seq: usize, side: fn(&Placed) -> (u64, u64)| {
                let (s, e) = side(&me);
                on.get(seq).and_then(|v| v.iter().map(|&i| &placed[i]).find(|p| side(p).0 <= s && e <= side(p).1))
            };
            let pt = within(&on_t, me.tseq, |p| p.t);
            let pq = within(&on_q, me.qseq, |p| p.q);
            let syn = pt.is_some_and(|p| syntenic(p, &me, true, opts.max_gap)) || pq.is_some_and(|p| syntenic(p, &me, false, opts.max_gap));
            if (pt.is_some() || pq.is_some()) && !syn {
                ch.fate = Fate::Nonsyntenic;
                continue;
            }
        }
        cover_q.absorb(own_q);
        cover_t.absorb(own_t);
        ch.fate = Fate::Kept;
        for (on, seq) in [(&mut on_q, me.qseq), (&mut on_t, me.tseq)] {
            if on.len() <= seq {
                on.resize_with(seq + 1, Vec::new);
            }
            on[seq].push(placed.len());
        }
        placed.push(me);
        kept.extend(pieces);
    }
    kept.sort_by_key(|p| (p.source, p.columns.0));
    Ok(Net { kept, chains, chain_of, query_once: cover_q.spans(), target_once: cover_t.spans() })
}

/// A chain kept, as the synteny rule sees it: its sequences, strand, spans
/// (first base kept to last, on each genome), and its pieces' spans,
/// `(t0, t1, q0, q1)`, by target and by query.
struct Placed {
    qseq: usize,
    tseq: usize,
    reverse: bool,
    q: (u64, u64),
    t: (u64, u64),
    by_t: Vec<(u64, u64, u64, u64)>,
    by_q: Vec<(u64, u64, u64, u64)>,
}

impl Placed {
    fn of(pieces: &[Piece]) -> Placed {
        let a = &pieces[0].aln;
        let mut by_t: Vec<_> = pieces.iter().map(|p| (p.aln.target.start, p.aln.target.end, p.aln.query.start, p.aln.query.end)).collect();
        by_t.sort_unstable();
        let mut by_q = by_t.clone();
        by_q.sort_unstable_by_key(|x| (x.2, x.3));
        let q = (by_q[0].2, by_q.iter().map(|x| x.3).max().unwrap_or(0));
        let t = (by_t[0].0, by_t.iter().map(|x| x.1).max().unwrap_or(0));
        Placed { qseq: a.query.seq, tseq: a.target.seq, reverse: a.reverse, q, t, by_t, by_q }
    }
}

/// Whether chain `c`, inside the span of the better chain `p` on the
/// target (`on_target`) or on the query, is syntenic with it: on the same
/// two sequences, and on the other genome within `tol` of the gap between
/// the pieces of `p` either side of it (an inversion, or a stretch of the
/// same region, but not a copy from elsewhere).
fn syntenic(p: &Placed, c: &Placed, on_target: bool, tol: u64) -> bool {
    if p.qseq != c.qseq || p.tseq != c.tseq {
        return false;
    }
    // (start, end) of a piece on the genome p holds c on, and on the other
    let (pieces, (c0, c1), (o0, o1), span) = if on_target { (&p.by_t, c.t, c.q, p.q) } else { (&p.by_q, c.q, c.t, p.t) };
    let side = |x: &(u64, u64, u64, u64)| if on_target { (x.0, x.1) } else { (x.2, x.3) };
    let other = |x: &(u64, u64, u64, u64)| if on_target { (x.2, x.3) } else { (x.0, x.1) };
    // pieces are disjoint on each genome, so sorted by start they are by end too
    let n_before = pieces.partition_point(|x| side(x).1 <= c0);
    let before = n_before.checked_sub(1).map(|i| &pieces[i]);
    let after = pieces[pieces.partition_point(|x| side(x).0 < c1)..].first();
    // on the reverse strand the other genome runs down as this one runs up
    let (lo, hi) = if p.reverse {
        (after.map_or(span.0, |x| other(x).1), before.map_or(span.1, |x| other(x).0))
    } else {
        (before.map_or(span.0, |x| other(x).1), after.map_or(span.1, |x| other(x).0))
    };
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    o0 + tol >= lo && o1 <= hi + tol
}

/// `gap(L)`: what `L` inserted, deleted or unaligned bases cost.
fn gap(len: u64) -> i64 {
    if len == 0 { 0 } else { (len / 100) as i64 + 2 * (64 - len.leading_zeros()) as i64 }
}

/// A path's score: 1 a match, -1 a mismatch, `gap` a run of gaps.
fn path_score(c: &Cigar) -> i64 {
    c.iter()
        .map(|(op, n)| match op {
            Op::Match => n as i64,
            Op::Mismatch => -(n as i64),
            Op::Insertion | Op::Deletion => -gap(n),
        })
        .sum()
}

fn cigar_columns(c: &Cigar) -> u64 {
    c.iter().map(|(_, n)| n).sum()
}

/// An alignment as chaining sees it: on the query's forward strand, with the
/// target's coordinates negated (and so its ends swapped) on the reverse
/// strand, so that the next alignment of a chain is further on in both.
#[derive(Clone, Copy)]
struct Item {
    idx: usize,
    q0: i64,
    q1: i64,
    t0: i64,
    t1: i64,
}

/// At most this many alignments are looked back at for the one before each.
const LOOK_BACK: usize = 1000;

/// What joining `j` to the `i` after it costs, or `None` if they can't be
/// joined: `i` must start and end after `j` on both genomes, with gaps of
/// at most `max_gap`, and overlap `j` by less than half the shorter of the
/// two on either; the cost is the overlap and `gap` of what is left
/// between them once the overlap is cut from `i`.
fn link(j: &Item, i: &Item, max_gap: u64) -> Option<i64> {
    if i.q0 <= j.q0 || i.t0 <= j.t0 || i.q1 <= j.q1 || i.t1 <= j.t1 {
        return None;
    }
    let (dq, dt) = (i.q0 - j.q1, i.t0 - j.t1);
    if dq > max_gap as i64 || dt > max_gap as i64 {
        return None;
    }
    let over = (-dq.min(dt)).max(0);
    if over > 0 {
        let shortest = (j.q1 - j.q0).min(j.t1 - j.t0).min(i.q1 - i.q0).min(i.t1 - i.t0);
        if 2 * over >= shortest {
            return None;
        }
    }
    Some(over + gap((dq + over) as u64) + gap((dt + over) as u64))
}

/// The chains of `alns`, best first (ties: the one with the first
/// alignment in input order first).
fn chain(alns: &[Alignment], scores: &[i64], max_gap: u64) -> Vec<Chain> {
    let mut groups: HashMap<(usize, usize, bool), Vec<Item>> = HashMap::new();
    for (idx, a) in alns.iter().enumerate() {
        let (t0, t1) = if a.reverse { (-(a.target.end as i64), -(a.target.start as i64)) } else { (a.target.start as i64, a.target.end as i64) };
        let it = Item { idx, q0: a.query.start as i64, q1: a.query.end as i64, t0, t1 };
        groups.entry((a.query.seq, a.target.seq, a.reverse)).or_default().push(it);
    }
    let mut chains = Vec::new();
    let mut best = Vec::new();
    let mut prev: Vec<Option<usize>> = Vec::new();
    for items in groups.values_mut() {
        items.sort_by_key(|it| (it.q0, it.t0, it.q1, it.t1, it.idx));
        let longest = items.iter().map(|it| it.q1 - it.q0).max().unwrap_or(0);
        best.clear();
        prev.clear();
        for (i, it) in items.iter().enumerate() {
            let (mut f, mut p) = (scores[it.idx], None);
            for (looked, j) in (0..i).rev().enumerate() {
                let jt = &items[j];
                // sorted by start: none further back can end within max_gap
                if looked == LOOK_BACK || jt.q0 + longest + (max_gap as i64) < it.q0 {
                    break;
                }
                if let Some(cost) = link(jt, it, max_gap) {
                    let g = best[j] + scores[it.idx] - cost;
                    if g > f {
                        (f, p) = (g, Some(j));
                    }
                }
            }
            best.push(f);
            prev.push(p);
        }
        // best ends first, each alignment in the first chain that reaches it
        let mut ends: Vec<usize> = (0..items.len()).collect();
        ends.sort_by_key(|&i| (std::cmp::Reverse(best[i]), items[i].idx));
        let mut used = vec![false; items.len()];
        for &e in &ends {
            if used[e] {
                continue;
            }
            let mut path = Vec::new();
            let mut k = e;
            loop {
                used[k] = true;
                path.push(k);
                match prev[k] {
                    Some(j) if !used[j] => k = j,
                    _ => break,
                }
            }
            path.reverse();
            let mut score = scores[items[path[0]].idx];
            for w in path.windows(2) {
                let (j, i) = (&items[w[0]], &items[w[1]]);
                score += scores[i.idx] - link(j, i, max_gap).expect("a chain's links were possible");
            }
            chains.push(Chain { members: path.iter().map(|&k| items[k].idx).collect(), score, fate: Fate::Covered });
        }
    }
    chains.sort_by_key(|c| (std::cmp::Reverse(c.score), c.members.iter().copied().min()));
    chains
}

/// Stretches of sequences covered: for each sequence, disjoint intervals,
/// touching ones joined, by start.
#[derive(Default)]
struct Cover {
    seqs: Vec<BTreeMap<u64, u64>>,
}

impl Cover {
    /// The intervals overlapping `lo..hi` of sequence `seq`, appended to `out`.
    fn overlapping(&self, seq: usize, lo: u64, hi: u64, out: &mut Vec<(u64, u64)>) {
        let Some(m) = self.seqs.get(seq) else { return };
        let at = out.len();
        for (&s, &e) in m.range(..hi).rev() {
            if e <= lo {
                break;
            }
            out.push((s, e));
        }
        out[at..].reverse();
    }

    fn insert(&mut self, seq: usize, mut lo: u64, mut hi: u64) {
        if lo >= hi {
            return;
        }
        if self.seqs.len() <= seq {
            self.seqs.resize_with(seq + 1, BTreeMap::new);
        }
        let m = &mut self.seqs[seq];
        // join every interval overlapping or touching lo..hi
        let joined: Vec<(u64, u64)> = m.range(..=hi).rev().take_while(|&(_, &e)| e >= lo).map(|(&s, &e)| (s, e)).collect();
        for (s, e) in joined {
            m.remove(&s);
            lo = lo.min(s);
            hi = hi.max(e);
        }
        m.insert(lo, hi);
    }

    fn absorb(&mut self, other: Cover) {
        for (seq, m) in other.seqs.into_iter().enumerate() {
            for (s, e) in m {
                self.insert(seq, s, e);
            }
        }
    }

    fn spans(&self) -> Vec<Span> {
        let mut v = Vec::new();
        for (seq, m) in self.seqs.iter().enumerate() {
            v.extend(m.iter().map(|(&s, &e)| Span::new(seq, s, e)));
        }
        v
    }
}

/// The columns of `a`'s path none of whose bases is in `cq` (on the query)
/// or `ct` (on the target), as ranges.
fn free_columns(a: &Alignment, cq: [&Cover; 2], ct: [&Cover; 2]) -> Vec<(u64, u64)> {
    let path = a.stored_cigar();
    let cols = cigar_columns(path);
    let (mut ivq, mut ivt) = (Vec::new(), Vec::new());
    for c in cq {
        c.overlapping(a.query.seq, a.query.start, a.query.end, &mut ivq);
    }
    for c in ct {
        c.overlapping(a.target.seq, a.target.start, a.target.end, &mut ivt);
    }
    if ivq.is_empty() && ivt.is_empty() {
        return vec![(0, cols)];
    }
    ivt.sort_unstable();
    // the query is read downwards on the reverse strand
    if a.reverse {
        ivq.sort_unstable_by(|x, y| y.cmp(x));
    } else {
        ivq.sort_unstable();
    }
    let mut blocked = Vec::new();
    let (mut c, mut qc, mut tc) = (0u64, 0u64, 0u64);
    let (mut iq, mut it) = (0usize, 0usize);
    for (op, n) in path.iter() {
        if op.in_target() {
            let (t0, t1) = (a.target.start + tc, a.target.start + tc + n);
            while it < ivt.len() && ivt[it].1 <= t0 {
                it += 1;
            }
            for &(s, e) in ivt[it..].iter().take_while(|&&(s, _)| s < t1) {
                blocked.push((c + s.max(t0) - t0, c + e.min(t1) - t0));
            }
            tc += n;
        }
        if op.in_query() {
            if a.reverse {
                // columns go down from top - 1 to top - n
                let top = a.query.end - qc;
                while iq < ivq.len() && ivq[iq].0 >= top {
                    iq += 1;
                }
                for &(s, e) in ivq[iq..].iter().take_while(|&&(_, e)| e > top - n) {
                    let (lo, hi) = (s.max(top - n), e.min(top));
                    blocked.push((c + top - hi, c + top - lo));
                }
            } else {
                let (q0, q1) = (a.query.start + qc, a.query.start + qc + n);
                while iq < ivq.len() && ivq[iq].1 <= q0 {
                    iq += 1;
                }
                for &(s, e) in ivq[iq..].iter().take_while(|&&(s, _)| s < q1) {
                    blocked.push((c + s.max(q0) - q0, c + e.min(q1) - q0));
                }
            }
            qc += n;
        }
        c += n;
    }
    blocked.sort_unstable();
    let mut free = Vec::new();
    let mut at = 0u64;
    for (s, e) in blocked {
        if s > at {
            free.push((at, s));
        }
        at = at.max(e);
    }
    if at < cols {
        free.push((at, cols));
    }
    free
}

/// A place in an alignment's path: a run, and what comes before it.
struct Walk<I> {
    rest: I,
    /// the run reached
    run: Option<(Op, u64)>,
    /// columns, and bases of the query and the target, before the run
    c: u64,
    q: u64,
    t: u64,
}

impl Walk<()> {
    /// The start of `a`'s path.
    fn new(a: &Alignment) -> Walk<impl Iterator<Item = (Op, u64)> + '_> {
        let mut rest = a.stored_cigar().iter();
        let run = rest.next();
        Walk { rest, run, c: 0, q: 0, t: 0 }
    }
}

impl<I: Iterator<Item = (Op, u64)>> Walk<I> {
    /// On to the next run.
    fn step(&mut self) {
        if let Some((op, n)) = self.run {
            self.c += n;
            self.q += if op.in_query() { n } else { 0 };
            self.t += if op.in_target() { n } else { 0 };
            self.run = self.rest.next();
        }
    }
}

/// Columns `f0..f1` of `a`'s path, trimmed to begin and end with matches,
/// as an alignment, if one is left with at least `min_len` bases on both
/// genomes. Its `whole` and `chain` are for the caller to set. `walk` is at or
/// before `f0`, and is left at the run `f1` is in, so that cutting a path into
/// stretches, first to last, reads it once.
fn cut(a: &Alignment, walk: &mut Walk<impl Iterator<Item = (Op, u64)>>, f0: u64, f1: u64, min_len: u64) -> Result<Option<Piece>> {
    let mut runs: Vec<(Op, u64)> = Vec::new();
    let (mut qpre, mut tpre) = (0u64, 0u64);
    while let Some((op, n)) = walk.run {
        let (s, e) = (walk.c.max(f0), (walk.c + n).min(f1));
        if s < e {
            if runs.is_empty() {
                // the first run may begin before the piece
                let k = s - walk.c;
                qpre = walk.q + if op.in_query() { k } else { 0 };
                tpre = walk.t + if op.in_target() { k } else { 0 };
            }
            runs.push((op, e - s));
        }
        // the run may go on into the next stretch
        if walk.c + n > f1 {
            break;
        }
        walk.step();
    }
    // trim to matches at both ends
    let (mut c0, mut c1) = (f0, f1);
    while let Some(&(op, n)) = runs.first() {
        if op == Op::Match {
            break;
        }
        runs.remove(0);
        c0 += n;
        if op.in_query() {
            qpre += n;
        }
        if op.in_target() {
            tpre += n;
        }
    }
    while let Some(&(op, n)) = runs.last() {
        if op == Op::Match {
            break;
        }
        runs.pop();
        c1 -= n;
    }
    if runs.is_empty() {
        return Ok(None);
    }
    let mut cig = Cigar::new();
    for (op, n) in runs {
        cig.push(op, n);
    }
    let (ql, tl) = (cig.query_len(), cig.target_len());
    if ql < min_len || tl < min_len {
        return Ok(None);
    }
    let t = Span::new(a.target.seq, a.target.start + tpre, a.target.start + tpre + tl);
    let q = if a.reverse {
        Span::new(a.query.seq, a.query.end - qpre - ql, a.query.end - qpre)
    } else {
        Span::new(a.query.seq, a.query.start + qpre, a.query.start + qpre + ql)
    };
    let aln = Alignment::new(q, t, a.reverse, cig)?;
    Ok(Some(Piece { source: 0, aln, whole: false, columns: (c0, c1), chain: 0 }))
}

/// Settings for [`paftools`]: `paftools.js call`'s options of the same
/// letters.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct PaftoolsOptions {
    /// Alignments shorter than this (PAF's column 11) are left out (`-l`,
    /// default 10,000).
    pub min_cov_len: u64,
    /// Stretches covered once count only where the alignment covering them
    /// is at least this long (`-L`, default 50,000): the alignments
    /// `paftools.js call` calls variants from.
    pub min_var_len: u64,
    /// Alignments with a lower mapping quality are left out (`-q`, default
    /// 5).
    pub min_mapq: u8,
}

impl Default for PaftoolsOptions {
    fn default() -> PaftoolsOptions {
        PaftoolsOptions { min_cov_len: 10_000, min_var_len: 50_000, min_mapq: 5 }
    }
}

/// What [`paftools`] finds.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Paftools {
    /// The records `paftools.js call` calls variants from (at least
    /// `min_var_len` long, and not left out): their indices, in input order.
    pub kept: Vec<usize>,
    /// Its `R` lines: the target's stretches covered once, as target name,
    /// start and end, in the order it prints them.
    pub once: Vec<(String, u64, u64)>,
}

impl Paftools {
    /// The target bases covered once, as `paftools.js call` counts them
    /// ("reference bases covered by exactly one contig").
    pub fn bases(&self) -> u64 {
        self.once.iter().map(|(_, s, e)| e - s).sum()
    }
}

/// The target's stretches covered by exactly one alignment, as minimap2's
/// `paftools.js call` finds them (minimap2 2.28-r1209's, its `R` lines): its rule for
/// which variants to call between two assemblies.
///
/// Records are taken in the order of `LC_ALL=C sort -k6,6 -k8,8n`, the
/// sort its usage asks for: by target name, then target start, then the
/// whole line. Unmapped records (target `*`), records with column 11 below
/// `min_cov_len` or mapping quality below `min_mapq`, secondary ones (an
/// `s1:i:` tag with no `s2:i:`) and those with `tp:A:S` or `tp:A:i` are left
/// out. Of the rest, each one ends the stretch covered once before it where
/// it begins, as `paftools.js call` does it (a sweep that keeps one stretch
/// at a time, so not quite every base covered once where three alignments
/// overlap), and a stretch is reported only if the alignment that began it
/// is at least `min_var_len` long.
pub fn paftools(records: &[Record], opts: &PaftoolsOptions) -> Paftools {
    let usable = |r: &Record| {
        let has = |p: &str| r.tags.iter().any(|t| t.starts_with(p));
        r.target != "*"
            && r.block_len >= opts.min_cov_len
            && r.mapq >= opts.min_mapq
            && !(has("s1:i:") && !has("s2:i:"))
            && !has("tp:A:S")
            && !has("tp:A:i")
    };
    let mut order: Vec<(usize, String)> = records.iter().enumerate().filter(|(_, r)| usable(r)).map(|(i, r)| (i, r.to_string())).collect();
    order.sort_by(|(i, li), (j, lj)| {
        let (a, b) = (&records[*i], &records[*j]);
        (a.target.as_bytes(), a.target_start, li.as_bytes()).cmp(&(b.target.as_bytes(), b.target_start, lj.as_bytes()))
    });

    let mut out = Paftools::default();
    // the stretch covered once so far: contig, start, end, and whether it counts
    let mut c1: Option<(&str, u64, u64, bool)> = None;
    for (i, _) in &order {
        let r = &records[*i];
        let (ctg, x, end) = (r.target.as_str(), r.target_start, r.target_end);
        let counted = r.block_len >= opts.min_var_len;
        match c1 {
            Some((cc, cs, ce, cn)) if cc == ctg && x < ce => {
                if end > ce {
                    // overlap: the old stretch ends where this one begins
                    if cn && x > cs {
                        out.once.push((cc.to_string(), cs, x));
                    }
                    c1 = Some((cc, ce, end, counted));
                } else if end > cs {
                    // contained
                    if cn && x > cs {
                        out.once.push((cc.to_string(), cs, x));
                    }
                    c1 = Some((cc, end, ce, cn));
                }
            }
            _ => {
                if let Some((cc, cs, ce, cn)) = c1
                    && cn
                    && ce > cs
                {
                    out.once.push((cc.to_string(), cs, ce));
                }
                c1 = Some((ctg, x, end, counted));
            }
        }
        if counted {
            out.kept.push(*i);
        }
    }
    if let Some((cc, cs, ce, cn)) = c1
        && cn
        && ce > cs
    {
        out.once.push((cc.to_string(), cs, ce));
    }
    out.kept.sort_unstable();
    out
}

/// The PAF record of `piece`, a stretch of the alignment of record `rec`
/// (the line `piece.source` was read from): with its ends, columns 10 and 11
/// (matches, and alignment columns), and the `NM:i:`, `cg:Z:` (with `=`
/// and `X`, or with `M` if the line's has `M`), `cs:Z:` (short or long, as
/// the line's) and mmat's and FastGA's `dv:f:` and `df:i:` tags counted
/// again for the stretch; the line's other columns and its `tp:A:` tag as
/// they are, and its other tags, which describe the whole alignment, left
/// out. A whole piece's record is `rec` as it is.
pub fn piece_record(rec: &Record, piece: &Piece) -> Result<Record> {
    if piece.whole {
        return Ok(rec.clone());
    }
    let path = piece.aln.stored_cigar();
    let n = path.counts();
    let (q, t) = (&piece.aln.query, &piece.aln.target);
    let mut r = Record {
        query_start: q.start,
        query_end: q.end,
        target_start: t.start,
        target_end: t.end,
        matches: n.matches,
        block_len: n.columns(),
        tags: Vec::new(),
        ..rec.clone()
    };
    for tag in &rec.tags {
        let Some(head) = tag.get(..5) else { continue };
        let value = &tag[5..];
        r.tags.push(match head {
            "NM:i:" => format!("NM:i:{}", n.diffs()),
            "cg:Z:" if value.contains('M') => format!("cg:Z:{}", path.to_m_string()),
            "cg:Z:" => format!("cg:Z:{path}"),
            "cs:Z:" => format!("cs:Z:{}", crate::paf::cs_cut(value, piece.columns.0, piece.columns.1)?),
            "dv:f:" => format!("dv:f:{}", fastga_dv(q.len(), n.matches)),
            "df:i:" => format!("df:i:{}", n.diffs()),
            "tp:A:" => tag.clone(),
            _ => continue,
        });
    }
    Ok(r)
}

/// FastGA's `dv:f:` for a query stretch of `la` bases with `matches`
/// matches: `(la - matches) / la`, truncated to four places as FastGA 1.5
/// writes it (`ALNtoPAF.c:612-617`).
fn fastga_dv(la: u64, matches: u64) -> String {
    let x = 10_000 + (10_000 * (la as i64 - matches as i64)) / la.max(1) as i64;
    let d = |k: i64| (b'0' + ((x / k) % 10).unsigned_abs() as u8) as char;
    format!("0.{}{}{}{}", d(1000), d(100), d(10), d(1))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn aln(q: (usize, u64, u64), t: (usize, u64, u64), rev: bool, cig: &str) -> Alignment {
        Alignment::new(Span::new(q.0, q.1, q.2), Span::new(t.0, t.1, t.2), rev, cig.parse().unwrap()).unwrap()
    }

    fn opts(min_score: i64, min_len: u64) -> NetOptions {
        NetOptions { min_score, min_len, ..NetOptions::default() }
    }

    /// The synteny rule: of the chains in the gaps of better chains, an
    /// inversion of the gap is kept, and a paralogous pair (a stretch only
    /// one genome has, aligned with one only the other has, elsewhere) is
    /// not, unless it scores min_nonsyntenic.
    #[test]
    fn synteny_rule() {
        let a = [
            // P: query 10,000..14,000 and target 10,000..14,000 unaligned
            aln((0, 0, 10_000), (0, 0, 10_000), false, "10000="),
            aln((0, 14_000, 24_000), (0, 14_000, 24_000), false, "10000="),
            // P2, on other sequences: 4 kb only in the target at 10,000
            aln((1, 0, 10_000), (1, 0, 10_000), false, "10000="),
            aln((1, 10_000, 20_000), (1, 14_000, 24_000), false, "10000="),
            // the gap of P inverted: kept
            aln((0, 10_500, 13_500), (0, 10_500, 13_500), true, "3000="),
            // query in P's gap, target in P2's: a paralogous pair
            aln((0, 13_550, 13_750), (1, 11_000, 11_200), false, "200="),
            // P's target gap, but the query 500 kb away on the same sequence
            aln((0, 500_000, 500_300), (0, 13_600, 13_900), false, "300="),
            // query in P's gap, target on a sequence no chain has
            aln((0, 13_800, 13_950), (2, 5_000, 5_150), false, "150="),
            // R, on the reverse strand of sequences 3: query 300-304 kb and
            // 604-608 kb unaligned, facing target 604-608 kb and 300-304 kb
            aln((3, 0, 300_000), (3, 608_000, 908_000), true, "300000="),
            aln((3, 304_000, 604_000), (3, 304_000, 604_000), true, "300000="),
            aln((3, 608_000, 908_000), (3, 0, 300_000), true, "300000="),
            // the second gap on both genomes (an inversion of it): kept
            aln((3, 604_500, 606_300), (3, 302_000, 303_800), false, "1800="),
            // the first gap's query with the second's target, 300 kb apart: not
            aln((3, 300_500, 301_500), (3, 300_500, 301_500), false, "1000="),
        ];
        let o = opts(0, 10);
        let n = net(&a, &o).unwrap();
        let fate = |i: usize| n.chains[n.chain_of[i]].fate;
        let (k, s) = (Fate::Kept, Fate::Nonsyntenic);
        assert_eq!([fate(0), fate(2), fate(4), fate(5), fate(6), fate(7)], [k, k, k, s, s, s]);
        assert_eq!([fate(8), fate(11), fate(12)], [k, k, s]);
        assert_eq!((n.chain_of[0], n.chain_of[8], n.chain_of[8]), (n.chain_of[1], n.chain_of[9], n.chain_of[10]));
        // big enough, or with the rule off, they are kept
        let n = net(&a, &NetOptions { min_nonsyntenic: 300, ..o.clone() }).unwrap();
        let fate = |i: usize| n.chains[n.chain_of[i]].fate;
        assert_eq!([fate(5), fate(6), fate(7)], [s, k, s]);
        let n = net(&a, &NetOptions { min_nonsyntenic: 0, ..o }).unwrap();
        assert!(n.chains.iter().all(|c| c.fate == Fate::Kept));
    }

    #[test]
    fn gap_costs() {
        assert_eq!([gap(0), gap(1), gap(10), gap(100), gap(1000), gap(10_000), gap(100_000)], [0, 2, 8, 15, 30, 128, 1034]);
        assert_eq!(path_score(&"10=2X3I5=1D".parse().unwrap()), 15 - 2 - gap(3) - gap(1));
    }

    /// A planted segmental duplication: the target has the query's
    /// 30-50 kb twice; only the copy that chains with its flanks is kept.
    #[test]
    fn planted_duplication_keeps_one_copy() {
        let a = [
            aln((0, 0, 50_000), (0, 0, 50_000), false, "50000="),
            aln((0, 50_000, 100_000), (0, 70_000, 120_000), false, "50000="),
            aln((0, 30_000, 50_000), (0, 50_000, 70_000), false, "20000="),
        ];
        let n = net(&a, &NetOptions::default()).unwrap();
        assert_eq!(n.chains.len(), 2);
        assert_eq!(n.chains[0].members, [0, 1]);
        assert_eq!(n.chains[0].score, 100_000 - gap(20_000));
        assert_eq!(n.chains[1].fate, Fate::Covered);
        assert_eq!(n.chain_of, [0, 0, 1]);
        assert_eq!(n.kept.len(), 2);
        assert_eq!(n.target_once, [Span::new(0, 0, 50_000), Span::new(0, 70_000, 120_000)]);
        // the same with the copy on the query side, both genomes swapped
        let b: Vec<Alignment> = a.iter().map(|x| aln((0, x.target.start, x.target.end), (0, x.query.start, x.query.end), false, &x.stored_cigar().to_string())).collect();
        let n = net(&b, &NetOptions::default()).unwrap();
        assert_eq!(n.kept.iter().map(|p| p.source).collect::<Vec<_>>(), [0, 1]);
        assert_eq!(n.query_once, [Span::new(0, 0, 50_000), Span::new(0, 70_000, 120_000)]);
    }

    /// Cut where a better chain covers the target: the piece keeps the
    /// columns before and after, each trimmed to end in matches.
    #[test]
    fn cut_forward_and_reverse() {
        // the better chain covers target 100..200 (and query 1000..1100),
        // and scores 100 + 500 - gap(800) with the alignment it chains with
        let best = [aln((0, 1000, 1100), (0, 100, 200), false, "100="), aln((0, 1100, 1600), (0, 1000, 1500), false, "500=")];
        // query 0..301 against target 0..300: 50= 1X 49= | 100= | 2I 98= 1D 1=
        let cig = "50=1X49=100=2I98=1D1=";
        let fwd = aln((1, 0, 301), (0, 0, 300), false, cig);
        let n = net(&[best[0].clone(), best[1].clone(), fwd], &opts(0, 10)).unwrap();
        assert_eq!(n.chains[0].score, 600 - gap(800));
        let p: Vec<_> = n.kept.iter().filter(|p| p.source == 2).collect();
        assert_eq!(p.len(), 2);
        assert_eq!((p[0].aln.query, p[0].aln.target, p[0].columns), (Span::new(1, 0, 100), Span::new(0, 0, 100), (0, 100)));
        assert_eq!(p[0].aln.stored_cigar().to_string(), "50=1X49=");
        // the 2I left at the start of the second stretch is trimmed
        assert_eq!(p[1].aln.stored_cigar().to_string(), "98=1D1=");
        assert_eq!((p[1].aln.query, p[1].aln.target, p[1].columns), (Span::new(1, 202, 301), Span::new(0, 200, 300), (202, 302)));
        assert!(!p[0].whole && !p[1].whole);

        // the same on the reverse strand: the query is read downwards
        let rev = aln((1, 0, 301), (0, 0, 300), true, cig);
        let n = net(&[best[0].clone(), best[1].clone(), rev], &opts(0, 10)).unwrap();
        let p: Vec<_> = n.kept.iter().filter(|p| p.source == 2).collect();
        assert_eq!((p[0].aln.query, p[0].aln.target), (Span::new(1, 201, 301), Span::new(0, 0, 100)));
        assert_eq!((p[1].aln.query, p[1].aln.target), (Span::new(1, 0, 99), Span::new(0, 200, 300)));
    }

    #[test]
    fn pieces_begin_and_end_with_matches() {
        // the better chain (100 + 500 - gap(900)) covers target 0..100
        let best = [aln((0, 0, 100), (0, 0, 100), false, "100="), aln((0, 100, 600), (0, 1000, 1500), false, "500=")];
        // what is left after the covered 100= is 1X 2D 50= 1I 1X: cut to the 50=
        let other = aln((1, 0, 153), (0, 0, 154), false, "100=1X2D50=1I1X");
        // (inside the better chain's target span, from another query sequence)
        let o = NetOptions { min_nonsyntenic: 0, ..opts(0, 10) };
        let n = net(&[best[0].clone(), best[1].clone(), other], &o).unwrap();
        let p = n.kept.iter().find(|p| p.source == 2).unwrap();
        assert_eq!(p.aln.stored_cigar().to_string(), "50=");
        assert_eq!((p.aln.query, p.aln.target, p.columns), (Span::new(1, 101, 151), Span::new(0, 103, 153), (103, 153)));
    }

    #[test]
    fn cut_by_the_query_on_the_reverse_strand() {
        // the better chain covers query 150..200 of sequence 1 (50 + 500 - 2 gap(50))
        let best = [aln((1, 150, 200), (1, 1000, 1050), false, "50="), aln((1, 250, 750), (1, 1100, 1600), false, "500=")];
        // reverse: column k reads query 199 - k, so query 150..200 is columns 0..50
        let rev = aln((1, 0, 200), (0, 0, 200), true, "200=");
        let n = net(&[best[0].clone(), best[1].clone(), rev], &opts(0, 10)).unwrap();
        assert_eq!(n.chains[0].score, 550 - 2 * gap(50));
        let p = n.kept.iter().find(|p| p.source == 2).unwrap();
        assert_eq!((p.aln.query, p.aln.target, p.columns), (Span::new(1, 0, 150), Span::new(0, 50, 200), (50, 200)));
    }

    #[test]
    fn short_pieces_and_low_chains_go() {
        let best = aln((0, 0, 1000), (0, 0, 1000), false, "1000=");
        // scores 850, and is covered but for its last 50 bases on the target
        let other = aln((1, 0, 1050), (0, 0, 1050), false, "400=100X550=");
        let n = net(&[best.clone(), other.clone()], &opts(0, 100)).unwrap();
        assert_eq!(n.kept.len(), 1);
        let n = net(&[best.clone(), other], &opts(0, 50)).unwrap();
        assert_eq!(n.kept.len(), 2);
        // a chain scoring under min_score is dropped
        let n = net(&[best], &opts(1001, 1)).unwrap();
        assert!(n.kept.is_empty() && n.query_once.is_empty());
    }

    #[test]
    fn chains_join_across_gaps_and_overlaps_but_not_far() {
        // the second overlaps the first by 10 on both; the third is 200 kb on
        let a = [
            aln((0, 0, 1000), (0, 0, 1000), false, "1000="),
            aln((0, 990, 2000), (0, 990, 2000), false, "1010="),
            aln((0, 202_000, 203_000), (0, 202_000, 203_000), false, "1000="),
        ];
        let n = net(&a, &opts(0, 10)).unwrap();
        assert_eq!(n.chains[0].members, [0, 1]);
        assert_eq!(n.chains[0].score, 2010 - 10);
        assert_eq!(n.chains.len(), 2);
        // the overlap is kept once: by the better-scoring alignment
        let spans: Vec<_> = n.kept.iter().map(|p| p.aln.query).collect();
        assert_eq!(spans, [Span::new(0, 0, 990), Span::new(0, 990, 2000), Span::new(0, 202_000, 203_000)]);
        assert_eq!(n.query_once, [Span::new(0, 0, 2000), Span::new(0, 202_000, 203_000)]);
        // next on the query but 200 kb on along the target: not joined either
        // (10 kb each, so joining would pay for the gap but for max_gap)
        let far_t = [aln((0, 0, 10_000), (0, 0, 10_000), false, "10000="), aln((0, 10_500, 20_500), (0, 210_000, 220_000), false, "10000=")];
        assert_eq!(net(&far_t, &opts(0, 10)).unwrap().chains.len(), 2);
        // reverse strand chains: query up, target down
        let r = [aln((0, 0, 1000), (0, 5000, 6000), true, "1000="), aln((0, 1500, 2500), (0, 2000, 3000), true, "1000=")];
        let n = net(&r, &opts(0, 10)).unwrap();
        assert_eq!(n.chains.len(), 1);
        assert_eq!(n.chains[0].score, 2000 - gap(500) - gap(2000));
    }

    fn rec(t: &str, ts: u64, te: u64, block: u64, tags: &[&str]) -> Record {
        let mut s = format!("q\t1000000\t0\t{}\t+\t{t}\t1000000\t{ts}\t{te}\t{block}\t{block}\t60", te - ts);
        for x in tags {
            s.push('\t');
            s.push_str(x);
        }
        s.parse().unwrap()
    }

    /// paftools.js call's sweep, worked by hand.
    #[test]
    fn paftools_rule() {
        let r = [
            rec("c", 0, 100_000, 100_000, &[]),
            // overlaps the first: 0..60,000 is reported, 100,000..180,000 begins
            rec("c", 60_000, 180_000, 120_000, &[]),
            // contained: 100,000..150,000 reported, the stretch now 170,000..180,000
            rec("c", 150_000, 170_000, 20_000, &[]),
            // too short: left out
            rec("c", 175_000, 176_000, 1_000, &[]),
            // secondary: left out
            rec("c", 172_000, 179_000, 60_000, &["s1:i:5"]),
            // a short one starts a stretch that doesn't count
            rec("d", 0, 20_000, 20_000, &["tp:A:P"]),
            rec("d", 30_000, 90_000, 60_000, &["tp:A:P"]),
        ];
        let p = paftools(&r, &PaftoolsOptions::default());
        let want = [("c", 0, 60_000), ("c", 100_000, 150_000), ("c", 170_000, 180_000), ("d", 30_000, 90_000)];
        assert_eq!(p.once, want.map(|(c, s, e)| (c.to_string(), s, e)));
        assert_eq!(p.kept, [0, 1, 6]);
        assert_eq!(p.bases(), 60_000 + 50_000 + 10_000 + 60_000);
    }

    /// The cut of 0.4.0, which read the path from its start for each stretch.
    fn cut_from_start(a: &Alignment, f0: u64, f1: u64, min_len: u64) -> Result<Option<Piece>> {
        let mut runs: Vec<(Op, u64)> = Vec::new();
        let (mut c, mut qpre, mut tpre) = (0u64, 0u64, 0u64);
        for (op, n) in a.stored_cigar().iter() {
            if c >= f1 {
                break;
            }
            // this run's columns before the piece
            let k = f0.saturating_sub(c).min(n);
            if op.in_query() {
                qpre += k;
            }
            if op.in_target() {
                tpre += k;
            }
            let (s, e) = (c.max(f0), (c + n).min(f1));
            if s < e {
                runs.push((op, e - s));
            }
            c += n;
        }
        // trim to matches at both ends
        let (mut c0, mut c1) = (f0, f1);
        while let Some(&(op, n)) = runs.first() {
            if op == Op::Match {
                break;
            }
            runs.remove(0);
            c0 += n;
            if op.in_query() {
                qpre += n;
            }
            if op.in_target() {
                tpre += n;
            }
        }
        while let Some(&(op, n)) = runs.last() {
            if op == Op::Match {
                break;
            }
            runs.pop();
            c1 -= n;
        }
        if runs.is_empty() {
            return Ok(None);
        }
        let mut cig = Cigar::new();
        for (op, n) in runs {
            cig.push(op, n);
        }
        let (ql, tl) = (cig.query_len(), cig.target_len());
        if ql < min_len || tl < min_len {
            return Ok(None);
        }
        let t = Span::new(a.target.seq, a.target.start + tpre, a.target.start + tpre + tl);
        let q = if a.reverse {
            Span::new(a.query.seq, a.query.end - qpre - ql, a.query.end - qpre)
        } else {
            Span::new(a.query.seq, a.query.start + qpre, a.query.start + qpre + ql)
        };
        let aln = Alignment::new(q, t, a.reverse, cig)?;
        Ok(Some(Piece { source: 0, aln, whole: false, columns: (c0, c1), chain: 0 }))
    }

    #[test]
    fn one_walk_cuts_as_many_do() {
        let mut x = 11u64;
        let mut rnd = |n: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) % n
        };
        let mut pieces = 0;
        for round in 0..20_000 {
            let mut c = Cigar::new();
            for _ in 0..1 + rnd(30) {
                c.push([Op::Match, Op::Mismatch, Op::Insertion, Op::Deletion][rnd(4) as usize], 1 + rnd(12));
            }
            let (ql, tl, cols) = (c.query_len(), c.target_len(), cigar_columns(&c));
            if ql == 0 || tl == 0 {
                continue;
            }
            let a = Alignment::new(Span::new(0, 5, 5 + ql), Span::new(1, 9, 9 + tl), round % 2 == 1, c).unwrap();
            let mut walk = Walk::new(&a);
            let mut at = rnd(4);
            while at < cols {
                let end = (at + 1 + rnd(25)).min(cols);
                let min = 1 + rnd(4);
                let (new, old) = (cut(&a, &mut walk, at, end, min).unwrap(), cut_from_start(&a, at, end, min).unwrap());
                assert_eq!(new, old, "{at}..{end} of {a:?}");
                pieces += usize::from(new.is_some());
                // the next may touch this one
                at = end + rnd(6);
            }
        }
        assert!(pieces > 10_000);
    }
}
