//! FastGA's search for alignments along each hit (`align_contigs`,
//! FastGA.c:2340-2535): the hit's tube moved to alignment coordinates,
//! stepped through 128 anti-diagonals at a time with a local alignment
//! from each step, each alignment long and similar enough kept, and the
//! next step taken from where the last alignment ended. Within a pair of
//! bands, a hit wholly below where an earlier alignment ended is skipped
//! (blocked).
//!
//! Two of FastGA's quirks are copied. With a genome against itself, a tube
//! that touches or crosses the main diagonal of a contig with itself gets
//! no alignment (FG-07), and its end point is the one the thread's last
//! alignment left (FG-08), which depends on the pairs searched before, in
//! FastGA's order (contigs longest first, A then B).
//!
//! A tube can also start partly beyond the end of a contig, where FastGA
//! reads what its contig buffer holds past the contig's closing 4 (FG-24):
//! what contigs loaded earlier left there. A [`Searcher`] keeps the history
//! of its buffers (`Buffer`), so that it reads the same.
//!
//! So a search's answers depend on the pairs before it only through those
//! two, and rarely: a pair needs the path before it only if a tube on the
//! main diagonal comes before its first alignment, and the buffers only if
//! a wave reads past a contig's closing 4. A genome against itself is
//! searched pair by pair in any order, speculatively (`Searcher::new` with
//! `speculative`): a pair that would need either stops, and [`settle`] then
//! replays each search's buffers and path in FastGA's order and runs those
//! pairs again, so that every answer is the one the search in order gives.
//!
//! The alignments of each contig pair and strand then lose their
//! duplicates ([`dedup`](super::dedup)).

use super::chain::{ChainParams, Hit, Placed, pair_chains};
use super::contig::Contig;
use super::dedup::{Events, Rec, dedup, log_left};
use super::spec::Spec;
use super::wave::{Path, Seq, Work, local_alignment};
use crate::Genome;
use std::io::Write;

/// FastGA's `-l` and `-i` defaults: alignments are kept from 50 bases
/// with up to 0.35 differences per base (FastGA.c:2205-2206, FG-05).
const ALIGN_MIN: i32 = 100;
const ALIGN_RATE: f64 = 0.3;
/// Anti-diagonals per step (`BUCK_ANTI`).
const STEP: i64 = 128;
/// Bytes past a contig's closing 4 that a [`Seq`] carries of what FastGA's
/// buffer holds there (FG-24); a tube starts at most 64 past the end, and
/// the waves die out within tens of bases of what does not match.
const TAIL: i64 = 1024;

/// The similarity FastGA's scoring is set for (`1.-ALIGN_RATE`).
pub(crate) fn ave_corr() -> f64 {
    1. - ALIGN_RATE
}

/// An alignment left once duplicates are removed, as the PAF needs it: its
/// contigs, strand, end points in them and differences, and where its
/// trace is kept, if it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Aln {
    pub actg: u32,
    pub bctg: u32,
    /// on B's reverse complement (B's positions are on it)
    pub comp: bool,
    pub abpos: i32,
    pub aepos: i32,
    pub bbpos: i32,
    pub bepos: i32,
    pub diffs: i32,
    /// its trace: which list of traces ([`Searcher::traces`] once handed
    /// on), and where in it ([`trace`])
    pub list: u32,
    pub at: u32,
}

/// What a search keeps of the alignments left.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Keep {
    /// nothing: they are only counted
    Count,
    /// their ends and differences
    Ends,
    /// and their traces, for their paths through the bases
    Traces,
}

/// Appends a trace to a list of them: its length (LEB128), then its
/// bytes; returns where it starts.
pub(crate) fn put_trace(list: &mut Vec<u8>, trace: &[u8]) -> u32 {
    let at = u32::try_from(list.len()).expect("over 4 GB of traces in one bucket");
    let mut n = trace.len();
    while n >= 0x80 {
        list.push((n & 0x7f) as u8 | 0x80);
        n >>= 7;
    }
    list.push(n as u8);
    list.extend_from_slice(trace);
    at
}

/// The trace put in `list` at `at` ([`put_trace`]).
pub(crate) fn trace(list: &[u8], at: u32) -> &[u8] {
    let mut i = at as usize;
    let (mut n, mut shift) = (0usize, 0);
    loop {
        let x = list[i];
        i += 1;
        n |= ((x & 0x7f) as usize) << shift;
        if x < 0x80 {
            break;
        }
        shift += 7;
    }
    &list[i..i + n]
}

/// The two genomes as FastGA aligns them: contigs, and the frame of its
/// seed coordinates.
pub(crate) struct Genomes<'g> {
    pub a: &'g Genome,
    pub ca: &'g [Contig],
    pub b: &'g Genome,
    pub cb: &'g [Contig],
    /// a genome against itself
    pub selfish: bool,
    /// the longest contig of each (`AMXPOS`, `BMXPOS`)
    pub a_max: i64,
    pub b_max: i64,
}

/// One thread's search state, as FastGA keeps it per thread and strand.
pub(crate) struct Searcher<'g> {
    g: &'g Genomes<'g>,
    spec: &'g Spec,
    work: Work,
    /// what the last local alignment left (FastGA's `ovl->path`, FG-08)
    last: Path,
    /// the contigs loaded (A with its strand), with what the buffers hold
    /// after them
    a: Option<((u32, bool), Seq)>,
    b: Option<(u32, Seq)>,
    /// memory for contigs to load into ([`Searcher::with_spare`])
    spare: Vec<Vec<u8>>,
    abuf: Buffer,
    bbuf: Buffer,
    keep: Keep,
    /// the alignments of the pair being searched
    found: Vec<Rec>,
    /// the alignments left, unless only counted
    pub alns: Vec<Aln>,
    /// their traces, if kept ([`trace`])
    pub traces: Vec<u8>,
    /// alignments kept along the hits (FastGA's "aln's")
    pub kept: u64,
    /// alignments left once duplicates are removed ("non-redundant"), and
    /// the sum of their lengths on A
    pub live: u64,
    pub cover: u64,
    /// what the removal of duplicates did
    pub events: Events,
    /// hits
    pub hits: u64,
    /// local alignments run (FastGA's calls, straddles left out)
    pub steps: u64,
    /// bases unpacked for the waves (contigs loaded)
    pub unpacked: u64,
    /// the call log: a line per hit and per step
    pub log: Option<Vec<u8>>,
    /// searching pairs without what the pairs before them left
    speculative: bool,
    /// whether this pair has run a local alignment (so its path is its own)
    known: bool,
    /// the pair needs what the pairs before it left
    stopped: bool,
    /// the pair's contigs were loaded
    loaded: bool,
    /// each pair searched, if `speculative`, in the order searched
    pub pairs: Vec<PairOut>,
}

/// What a pair searched speculatively left for the pairs after it, or the
/// seeds to search it again with what the pairs before it left.
pub(crate) struct PairOut {
    pub actg: u32,
    pub bctg: u32,
    pub comp: bool,
    /// its contigs went into the buffers (it had a hit)
    pub loaded: bool,
    /// the path it left, if it ran a local alignment (without the trace,
    /// which a tube on the main diagonal does not read)
    pub exit: Option<Path>,
    /// its seeds, if it has to be searched again
    pub again: Option<Vec<Placed>>,
}

impl<'g> Searcher<'g> {
    /// A search; `speculative`: each pair as if nothing came before it,
    /// stopping where that would matter (see the module's notes).
    pub(crate) fn new(g: &'g Genomes<'g>, spec: &'g Spec, keep: Keep, log: bool, speculative: bool) -> Searcher<'g> {
        Searcher {
            g,
            spec,
            work: Work::default(),
            last: Path::default(),
            a: None,
            b: None,
            spare: Vec::new(),
            abuf: Buffer::new(g.a_max),
            bbuf: Buffer::new(g.b_max),
            keep,
            found: Vec::new(),
            alns: Vec::new(),
            traces: Vec::new(),
            kept: 0,
            live: 0,
            cover: 0,
            events: Events::default(),
            hits: 0,
            steps: 0,
            unpacked: 0,
            log: log.then(Vec::new),
            speculative,
            known: false,
            stopped: false,
            loaded: false,
            pairs: Vec::new(),
        }
    }

    /// The search, loading contigs into `spare` (a thread's, from an earlier
    /// search's [`Searcher::take_spare`]).
    pub(crate) fn with_spare(mut self, spare: Vec<Vec<u8>>) -> Searcher<'g> {
        self.spare = spare;
        self
    }

    /// The memory its contigs were loaded into, for the thread's next search.
    pub(crate) fn take_spare(&mut self) -> Vec<Vec<u8>> {
        let mut spare = std::mem::take(&mut self.spare);
        spare.extend(self.a.take().map(|x| x.1.into_buf()));
        spare.extend(self.b.take().map(|x| x.1.into_buf()));
        spare
    }

    pub(crate) fn put_spare(&mut self, a: Vec<u8>, b: Vec<u8>) {
        self.spare.push(a);
        self.spare.push(b);
    }

    pub(crate) fn reset_bucket(&mut self) {
        let spare = self.take_spare();
        self.spare = spare;
        self.abuf = Buffer::new(self.g.a_max);
        self.bbuf = Buffer::new(self.g.b_max);
        self.last = Path::default();
    }

    pub(crate) fn work_mut(&mut self) -> &mut Work {
        &mut self.work
    }

    /// Searches the hits of one contig pair, from its sorted seeds, and
    /// removes the duplicates among the alignments found.
    pub(crate) fn pair(&mut self, actg: u32, bctg: u32, comp: bool, seeds: &[Placed], p: &ChainParams) {
        let alen = self.g.ca[actg as usize].len as i64;
        let blen = self.g.cb[bctg as usize].len as i64;
        let selfish = self.g.selfish && actg == bctg && !comp;
        let mut at = 0;
        let mut alast = -1;
        let before = (self.hits, self.steps, self.kept, self.log.as_ref().map_or(0, |l| l.len()));
        if self.speculative {
            self.known = false;
            self.stopped = false;
            self.loaded = false;
            for s in [self.a.as_ref().map(|x| &x.1), self.b.as_ref().map(|x| &x.1)].into_iter().flatten() {
                s.clear_past();
            }
        }
        pair_chains(seeds, p, |triple, h| {
            if triple != at {
                at = triple;
                alast = -1;
            }
            self.hit(actg, bctg, comp, selfish, alen, blen, h, &mut alast);
        });
        if self.speculative {
            if self.stopped {
                // as if it had not been searched: it will be again
                (self.hits, self.steps, self.kept) = (before.0, before.1, before.2);
                if let Some(l) = &mut self.log {
                    l.truncate(before.3);
                }
                self.found.clear();
                self.pairs.push(PairOut { actg, bctg, comp, loaded: self.loaded, exit: None, again: Some(seeds.to_vec()) });
                return;
            }
            let exit = self.known.then(|| self.last.clone_ends());
            self.pairs.push(PairOut { actg, bctg, comp, loaded: self.loaded, exit, again: None });
        }
        self.finish_found(actg, bctg, comp);
    }

    fn finish_found(&mut self, actg: u32, bctg: u32, comp: bool) {
        if self.found.is_empty() {
            return;
        }
        let found = std::mem::take(&mut self.found);
        let nlas = found.len();
        let mut ev = Events::default();
        let left = dedup(found, &mut ev);
        self.live += left.len() as u64;
        self.cover += left.iter().map(|r| (r.aepos - r.abpos) as u64).sum::<u64>();
        self.events.add(&ev);
        if let Some(log) = &mut self.log {
            log_left(log, (actg, bctg, comp), nlas, &left, &ev);
        }
        if self.keep != Keep::Count {
            for r in &left {
                let at = if self.keep == Keep::Traces { put_trace(&mut self.traces, &r.trace) } else { 0 };
                self.alns.push(Aln {
                    actg,
                    bctg,
                    comp,
                    abpos: r.abpos,
                    aepos: r.aepos,
                    bbpos: r.bbpos,
                    bepos: r.bepos,
                    diffs: r.diffs,
                    list: 0,
                    at,
                });
            }
        }
    }

    /// One hit: its tube in alignment coordinates, then the steps along it
    /// (FastGA.c:2395-2532).
    #[allow(clippy::too_many_arguments)]
    fn hit(&mut self, actg: u32, bctg: u32, comp: bool, selfish: bool, alen: i64, blen: i64, h: Hit, alast: &mut i64) {
        if self.stopped {
            return;
        }
        let Some((dgmin, dgmax, alow, ahgh)) =
            prep_hit(self.g, actg, bctg, comp, alen, h, alast, &mut self.hits, &mut self.log)
        else {
            return;
        };
        self.load(actg, bctg, comp);
        let (a, b) = (&self.a.as_ref().unwrap().1, &self.b.as_ref().unwrap().1);
        let mut ctx = StepCtx {
            work: &mut self.work,
            spec: self.spec,
            a,
            b,
            actg,
            bctg,
            comp,
            selfish,
            speculative: self.speculative,
            alen,
            blen,
            last: &mut self.last,
            known: &mut self.known,
            stopped: &mut self.stopped,
            steps: &mut self.steps,
            kept: &mut self.kept,
            found: &mut self.found,
            log: &mut self.log,
        };
        step_tube(&mut ctx, dgmin, dgmax, alow, ahgh, alast);
    }

    /// The contigs' sequences, A complemented for the reverse strand, kept
    /// while the next pair needs the same, as FastGA keeps them; each with
    /// what FastGA's buffer holds after it.
    fn load(&mut self, actg: u32, bctg: u32, comp: bool) {
        let g = self.g;
        self.loaded = true;
        if self.a.as_ref().is_none_or(|x| x.0 != (actg, comp)) {
            let tail = if self.speculative { Vec::new() } else { a_tail(g, &mut self.abuf, actg, comp) };
            let mem = self.a.take().map(|x| x.1.into_buf()).or_else(|| self.spare.pop()).unwrap_or_default();
            self.a = Some(((actg, comp), a_seq(g, actg, comp, &tail, mem)));
            self.unpacked += g.ca[actg as usize].len;
        }
        if self.b.as_ref().is_none_or(|x| x.0 != bctg) {
            let tail = if self.speculative { Vec::new() } else { b_tail(g, &mut self.bbuf, bctg) };
            let mem = self.b.take().map(|x| x.1.into_buf()).or_else(|| self.spare.pop()).unwrap_or_default();
            self.b = Some((bctg, b_seq(g, bctg, &tail, mem)));
            self.unpacked += g.cb[bctg as usize].len;
        }
    }
}

/// Converts hit `h` into alignment coordinates, logs its `H` line, and checks
/// anti-diagonal blocking against `*alast`.
#[allow(clippy::too_many_arguments)]
fn prep_hit(
    g: &Genomes,
    actg: u32,
    bctg: u32,
    comp: bool,
    alen: i64,
    h: Hit,
    alast: &i64,
    hits: &mut u64,
    log: &mut Option<Vec<u8>>,
) -> Option<(i64, i64, i64, i64)> {
    *hits += 1;
    let base = (h.band as i64) << 6;
    let (mut dgmin, mut dgmax) = (h.dgmin + base, h.dgmax + base);
    let (mut alow, mut ahgh) = (h.alow, h.ahgh);
    if comp {
        // diagonal a' - b and anti-diagonal a' + b on A complemented
        let doffset = alen - (g.a_max + g.b_max);
        dgmin += doffset;
        dgmax += doffset;
        alow += alen - g.a_max;
        ahgh += alen - g.a_max;
    } else {
        dgmin -= g.b_max;
        dgmax -= g.b_max;
    }
    if let Some(log) = log {
        let _ = writeln!(
            log,
            "H\t{actg}\t{bctg}\t{}\t{}\t{}\t{dgmin}\t{dgmax}\t{alow}\t{ahgh}\t{alast}",
            comp as u8, h.band, h.aux as u8
        );
    }
    if ahgh <= *alast {
        return None;
    }
    if alow < *alast {
        alow = *alast;
    }
    ahgh -= STEP;
    Some((dgmin, dgmax, alow, ahgh))
}

struct StepCtx<'a> {
    work: &'a mut Work,
    spec: &'a Spec,
    a: &'a Seq,
    b: &'a Seq,
    actg: u32,
    bctg: u32,
    comp: bool,
    selfish: bool,
    speculative: bool,
    alen: i64,
    blen: i64,
    last: &'a mut Path,
    known: &'a mut bool,
    stopped: &'a mut bool,
    steps: &'a mut u64,
    kept: &'a mut u64,
    found: &'a mut Vec<Rec>,
    log: &'a mut Option<Vec<u8>>,
}

fn step_tube(c: &mut StepCtx, mut dgmin: i64, dgmax: i64, mut alow: i64, ahgh: i64, alast: &mut i64) {
    loop {
        let mut amid = alow + STEP;
        if amid > ahgh {
            amid = ahgh;
            if amid + dgmin < 0 {
                dgmin = -amid;
                if dgmin > dgmax {
                    break;
                }
            }
        }
        if c.speculative {
            super::wave::clear_call_past();
        }
        // a self tube on or across the main diagonal: no alignment,
        // and the last one's path stays (FG-07, FG-08)
        let straddle = c.selfish && dgmin <= 0 && dgmax >= 0;
        let (lb, hb) = match (c.selfish, dgmin > 0, dgmax < 0) {
            (true, true, _) => (dgmin as i32 - 1, -1),
            (true, false, true) => (-1, -(dgmax as i32 + 1)),
            _ => (-1, -1),
        };
        if straddle {
            if !*c.known && c.speculative {
                *c.stopped = true;
                return;
            }
            c.last.abpos = 0;
            c.last.aepos = 0;
        } else {
            *c.steps += 1;
            *c.known = true;
            *c.last = local_alignment(
                c.work,
                c.spec,
                c.a,
                c.b,
                c.comp,
                dgmin as i32,
                dgmax as i32,
                amid as i32,
                lb,
                hb,
            );
            if c.speculative && super::wave::take_call_past() {
                *c.stopped = true;
                return;
            }
        }
        let p = &*c.last;
        let rlen = p.aepos - p.abpos;
        let keep = rlen >= ALIGN_MIN - 50 && (ALIGN_RATE + 0.05) * rlen as f64 >= p.diffs as f64;
        if let Some(log) = c.log.as_mut() {
            let head = format!("C\t{}\t{}\t{}\t{dgmin}\t{dgmax}\t{amid}", c.actg, c.bctg, c.comp as u8);
            let _ = if straddle {
                writeln!(
                    log,
                    "{head}\tS\tS\t{}\t{}\t{}\t{}\t{}\t-\t-\t{}",
                    p.abpos, p.aepos, p.bbpos, p.bepos, p.diffs, keep as u8
                )
            } else {
                let mut x: u64 = 0xcbf29ce484222325;
                for &v in &p.trace {
                    x = (x ^ v as u64).wrapping_mul(0x100000001b3);
                }
                writeln!(
                    log,
                    "{head}\t{lb}\t{hb}\t{}\t{}\t{}\t{}\t{}\t{}\t{x:016x}\t{}",
                    p.abpos,
                    p.aepos,
                    p.bbpos,
                    p.bepos,
                    p.diffs,
                    p.trace.len(),
                    keep as u8
                )
            };
        }
        if keep {
            *c.kept += 1;
            c.found.push(Rec::new(p));
        }
        let eant = if c.comp { (c.alen + c.blen) - (p.abpos + p.bbpos) as i64 } else { (p.aepos + p.bepos) as i64 };
        alow = if eant <= alow { amid } else { eant };
        if alow >= ahgh {
            break;
        }
    }
    *alast = alow;
}

enum SplitPiece {
    Parallel(usize),
    Straddle(std::ops::Range<usize>),
}

struct ChunkOut {
    hits: u64,
    steps: u64,
    kept: u64,
    loaded: bool,
    stopped: bool,
    last: Option<Path>,
    found: Vec<Rec>,
    log: Option<Vec<u8>>,
}

/// A heavy contig pair split along independent 64-diagonal `triple`
/// boundaries so all worker threads can align its tubes concurrently on one
/// shared pair of unpacked sequences while keeping exact sequential order.
pub(crate) struct SplitPair<'s> {
    pub actg: u32,
    pub bctg: u32,
    pub comp: bool,
    seeds: &'s [Placed],
    seq_a: Seq,
    seq_b: Seq,
    hits: Vec<Hit>,
    triples: Vec<std::ops::Range<usize>>,
    pieces: Vec<SplitPiece>,
    tasks: Vec<(usize, std::ops::Range<usize>)>,
    results: Vec<std::sync::Mutex<Option<ChunkOut>>>,
}

impl<'s> SplitPair<'s> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn try_new<F>(
        g: &Genomes,
        actg: u32,
        bctg: u32,
        comp: bool,
        seeds: &'s [Placed],
        p: &ChainParams,
        target_chunks: usize,
        take_bufs: F,
    ) -> Option<SplitPair<'s>>
    where
        F: FnOnce() -> (Vec<u8>, Vec<u8>),
    {
        let pair_selfish = g.selfish && actg == bctg && !comp;
        let mut hits = Vec::new();
        let mut triples: Vec<(std::ops::Range<usize>, bool)> = Vec::new();
        let mut cur_t = 0u32;
        pair_chains(seeds, p, |triple, h| {
            let base = (h.band as i64) << 6;
            let may_straddle =
                pair_selfish && (h.dgmin + base - g.b_max) <= 0 && (h.dgmax + base - g.b_max) >= 0;
            let idx = hits.len();
            hits.push(h);
            if triples.is_empty() || triple != cur_t {
                cur_t = triple;
                triples.push((idx..idx + 1, may_straddle));
            } else {
                let last = triples.last_mut().unwrap();
                last.0.end = idx + 1;
                last.1 |= may_straddle;
            }
        });
        let par_triples = triples.iter().filter(|t| !t.1).count();
        if par_triples < 2 || hits.len() < 8 {
            return None;
        }
        let target = (hits.len() / target_chunks.max(2)).max(4);
        let mut pieces = Vec::new();
        let mut tasks = Vec::new();
        let mut t_ranges = Vec::with_capacity(triples.len());
        let mut i = 0;
        while i < triples.len() {
            if triples[i].1 {
                let start = i;
                while i < triples.len() && triples[i].1 {
                    t_ranges.push(triples[i].0.clone());
                    i += 1;
                }
                pieces.push(SplitPiece::Straddle(start..i));
            } else {
                let start = i;
                let mut acc = 0usize;
                while i < triples.len() && !triples[i].1 && (acc < target || i == start) {
                    acc += triples[i].0.len();
                    t_ranges.push(triples[i].0.clone());
                    i += 1;
                }
                let slot = tasks.len();
                tasks.push((slot, start..i));
                pieces.push(SplitPiece::Parallel(slot));
            }
        }
        if tasks.len() < 2 {
            return None;
        }
        let (mem_a, mem_b) = take_bufs();
        let seq_a = a_seq(g, actg, comp, &[], mem_a);
        let seq_b = b_seq(g, bctg, &[], mem_b);
        let results = (0..tasks.len()).map(|_| std::sync::Mutex::new(None)).collect();
        Some(SplitPair { actg, bctg, comp, seeds, seq_a, seq_b, hits, triples: t_ranges, pieces, tasks, results })
    }

    pub(crate) fn tasks(&self) -> &[(usize, std::ops::Range<usize>)] {
        &self.tasks
    }

    pub(crate) fn run_chunk(&self, work: &mut Work, g: &Genomes, spec: &Spec, slot: usize, t_rng: std::ops::Range<usize>, logging: bool) {
        let alen = g.ca[self.actg as usize].len as i64;
        let blen = g.cb[self.bctg as usize].len as i64;
        let pair_selfish = g.selfish && self.actg == self.bctg && !self.comp;
        let mut hits_n = 0u64;
        let mut steps_n = 0u64;
        let mut kept_n = 0u64;
        let mut loaded = false;
        let mut known = false;
        let mut stopped = false;
        let mut last = Path::default();
        let mut found = Vec::new();
        let mut log = logging.then(Vec::new);
        'outer: for hr in &self.triples[t_rng] {
            let mut alast = -1i64;
            for &h in &self.hits[hr.clone()] {
                if stopped {
                    break 'outer;
                }
                let Some((dgmin, dgmax, alow, ahgh)) =
                    prep_hit(g, self.actg, self.bctg, self.comp, alen, h, &alast, &mut hits_n, &mut log)
                else {
                    continue;
                };
                loaded = true;
                let mut ctx = StepCtx {
                    work,
                    spec,
                    a: &self.seq_a,
                    b: &self.seq_b,
                    actg: self.actg,
                    bctg: self.bctg,
                    comp: self.comp,
                    selfish: pair_selfish,
                    speculative: true,
                    alen,
                    blen,
                    last: &mut last,
                    known: &mut known,
                    stopped: &mut stopped,
                    steps: &mut steps_n,
                    kept: &mut kept_n,
                    found: &mut found,
                    log: &mut log,
                };
                step_tube(&mut ctx, dgmin, dgmax, alow, ahgh, &mut alast);
            }
        }
        *self.results[slot].lock().unwrap() = Some(ChunkOut {
            hits: hits_n,
            steps: steps_n,
            kept: kept_n,
            loaded,
            stopped,
            last: known.then_some(last),
            found,
            log,
        });
    }

    pub(crate) fn finish(self, w: &mut Searcher, g: &Genomes, spec: &Spec, logging: bool) -> (Vec<u8>, Vec<u8>) {
        let alen = g.ca[self.actg as usize].len as i64;
        let blen = g.cb[self.bctg as usize].len as i64;
        let pair_selfish = g.selfish && self.actg == self.bctg && !self.comp;
        w.unpacked += g.ca[self.actg as usize].len + g.cb[self.bctg as usize].len;
        let (mut hits_n, mut steps_n, mut kept_n) = (0u64, 0u64, 0u64);
        let (mut loaded, mut known, mut stopped) = (false, false, false);
        let mut last = Path::default();
        let mut found = Vec::new();
        let mut pair_log = logging.then(Vec::new);
        'pieces: for piece in &self.pieces {
            match piece {
                SplitPiece::Parallel(slot) => {
                    let c = self.results[*slot].lock().unwrap().take().expect("split chunk finished");
                    loaded |= c.loaded;
                    if c.stopped {
                        stopped = true;
                        break 'pieces;
                    }
                    hits_n += c.hits;
                    steps_n += c.steps;
                    kept_n += c.kept;
                    if let Some(p) = c.last {
                        last = p;
                        known = true;
                    }
                    found.extend(c.found);
                    if let (Some(dst), Some(src)) = (&mut pair_log, c.log) {
                        dst.extend_from_slice(&src);
                    }
                }
                SplitPiece::Straddle(t_rng) => {
                    for hr in &self.triples[t_rng.clone()] {
                        let mut alast = -1i64;
                        for &h in &self.hits[hr.clone()] {
                            if stopped {
                                break 'pieces;
                            }
                            let Some((dgmin, dgmax, alow, ahgh)) = prep_hit(
                                g,
                                self.actg,
                                self.bctg,
                                self.comp,
                                alen,
                                h,
                                &alast,
                                &mut hits_n,
                                &mut pair_log,
                            ) else {
                                continue;
                            };
                            loaded = true;
                            let mut ctx = StepCtx {
                                work: &mut w.work,
                                spec,
                                a: &self.seq_a,
                                b: &self.seq_b,
                                actg: self.actg,
                                bctg: self.bctg,
                                comp: self.comp,
                                selfish: pair_selfish,
                                speculative: true,
                                alen,
                                blen,
                                last: &mut last,
                                known: &mut known,
                                stopped: &mut stopped,
                                steps: &mut steps_n,
                                kept: &mut kept_n,
                                found: &mut found,
                                log: &mut pair_log,
                            };
                            step_tube(&mut ctx, dgmin, dgmax, alow, ahgh, &mut alast);
                        }
                    }
                }
            }
        }
        if stopped {
            w.pairs.push(PairOut {
                actg: self.actg,
                bctg: self.bctg,
                comp: self.comp,
                loaded,
                exit: None,
                again: Some(self.seeds.to_vec()),
            });
        } else {
            w.hits += hits_n;
            w.steps += steps_n;
            w.kept += kept_n;
            if let (Some(dst), Some(src)) = (&mut w.log, pair_log) {
                dst.extend_from_slice(&src);
            }
            let exit = known.then(|| last.clone_ends());
            w.pairs.push(PairOut { actg: self.actg, bctg: self.bctg, comp: self.comp, loaded, exit, again: None });
            w.found = found;
            w.finish_found(self.actg, self.bctg, self.comp);
        }
        (self.seq_a.into_buf(), self.seq_b.into_buf())
    }
}

/// Loads A contig `actg` (complemented if `comp`) into its buffer, and
/// returns what the buffer then holds past its closing 4.
fn a_tail(g: &Genomes, buf: &mut Buffer, actg: u32, comp: bool) -> Vec<u8> {
    // A on the reverse strand is complemented in its buffer, so what it
    // leaves there is too
    buf.load(actg, g.ca[actg as usize].len as i64, |ctg, from, to, out| {
        let c = g.ca[ctg as usize];
        if comp {
            let len = c.len as i64;
            g.a.codes_rc(c.seq as usize, c.start + (len - to) as u64, c.start + (len - from) as u64, out);
        } else {
            g.a.codes(c.seq as usize, c.start + from as u64, c.start + to as u64, out);
        }
    })
}

/// Loads B contig `bctg` into its buffer, and returns what the buffer then
/// holds past its closing 4.
fn b_tail(g: &Genomes, buf: &mut Buffer, bctg: u32) -> Vec<u8> {
    buf.load(bctg, g.cb[bctg as usize].len as i64, |ctg, from, to, out| {
        let c = g.cb[ctg as usize];
        g.b.codes(c.seq as usize, c.start + from as u64, c.start + to as u64, out);
    })
}

/// A contig `actg` as the waves read it, complemented if `comp`, in `mem`.
fn a_seq(g: &Genomes, actg: u32, comp: bool, tail: &[u8], mem: Vec<u8>) -> Seq {
    let c = g.ca[actg as usize];
    let mut s = Seq::from_fn_in(mem, c.len as usize, tail, |o| g.a.codes_into(c.seq as usize, c.start, c.start + c.len, o));
    if comp {
        s.complement();
    }
    s
}

/// B contig `bctg` as the waves read it, in `mem`.
fn b_seq(g: &Genomes, bctg: u32, tail: &[u8], mem: Vec<u8>) -> Seq {
    let c = g.cb[bctg as usize];
    Seq::from_fn_in(mem, c.len as usize, tail, |o| g.b.codes_into(c.seq as usize, c.start, c.start + c.len, o))
}

/// Completes one search of pairs searched speculatively: `stream` is every
/// pair it holds, in FastGA's order. Replays the buffers and the path the
/// search in order would carry from pair to pair, and searches again, with
/// them, the pairs that stopped. Returns a [`Searcher`] holding what those
/// found, and how many there were.
pub(crate) fn settle<'g>(
    g: &'g Genomes<'g>,
    spec: &'g Spec,
    keep: Keep,
    log: bool,
    stream: Vec<PairOut>,
    p: &ChainParams,
) -> (Searcher<'g>, usize) {
    let mut w = Searcher::new(g, spec, keep, log, false);
    let (mut abuf, mut bbuf) = (Buffer::new(g.a_max), Buffer::new(g.b_max));
    let (mut atail, mut btail) = (Vec::new(), Vec::new());
    let (mut cur_a, mut cur_b) = (None, None);
    let mut carried = Path::default();
    let mut again = 0;
    for x in stream {
        if x.loaded {
            if cur_a != Some((x.actg, x.comp)) {
                atail = a_tail(g, &mut abuf, x.actg, x.comp);
                cur_a = Some((x.actg, x.comp));
            }
            if cur_b != Some(x.bctg) {
                btail = b_tail(g, &mut bbuf, x.bctg);
                cur_b = Some(x.bctg);
            }
        }
        if let Some(seeds) = x.again {
            again += 1;
            let mem = w.a.take().map(|x| x.1.into_buf()).unwrap_or_default();
            w.a = Some(((x.actg, x.comp), a_seq(g, x.actg, x.comp, &atail, mem)));
            let mem = w.b.take().map(|x| x.1.into_buf()).unwrap_or_default();
            w.b = Some((x.bctg, b_seq(g, x.bctg, &btail, mem)));
            w.last = std::mem::take(&mut carried);
            w.pair(x.actg, x.bctg, x.comp, &seeds, p);
            carried = w.last.clone_ends();
        } else if let Some(e) = x.exit {
            carried = e;
        }
    }
    (w, again)
}

/// What FastGA's buffer for one genome's contigs holds past the end of the
/// contig in it (FG-24). Each search thread has one per genome, as long as
/// the longest contig and fresh (0s) for each strand, and loads contigs over
/// each other without clearing it (`Get_Contig`): past a contig's closing 4
/// lie its decoder's padding (0s) to the end of its last 4-base byte, then
/// whatever the last contig to reach further left there.
struct Buffer {
    /// the earlier loads that still show past where later ones wrote: the
    /// later, the less far each reached
    loads: Vec<Load>,
    /// positions in the buffer end here (`maxctg + 3`: it starts at -1)
    size: i64,
}

#[derive(Clone, Copy, Debug)]
struct Load {
    ctg: u32,
    len: i64,
    /// the first position it did not write
    end: i64,
}

impl Buffer {
    fn new(longest: i64) -> Buffer {
        Buffer { loads: Vec::new(), size: longest + 3 }
    }

    /// Loads a contig of `len` bases; returns what follows its closing 4,
    /// up to [`TAIL`] bytes or the end of the buffer. `bases(ctg, from, to,
    /// out)` appends positions `from..to` of an earlier contig as it lay in
    /// the buffer.
    fn load(&mut self, ctg: u32, len: i64, mut bases: impl FnMut(u32, i64, i64, &mut Vec<u8>)) -> Vec<u8> {
        // Uncompress_Read writes whole bytes of 4 bases, then the 4
        let end = (4 * ((len - 1).max(0) / 4) + 4).max(len + 1);
        let stop = (len + 1 + TAIL).min(self.size);
        let mut tail = Vec::with_capacity((stop - len - 1).max(0) as usize);
        let mut p = len + 1;
        while p < end.min(stop) {
            tail.push(0);
            p += 1;
        }
        // then each position as the latest load to reach it left it
        let mut i = self.loads.len();
        while p < stop {
            while i > 0 && self.loads[i - 1].end <= p {
                i -= 1;
            }
            let Some(&e) = i.checked_sub(1).map(|i| &self.loads[i]) else {
                // fresh memory
                tail.resize((stop - len - 1) as usize, 0);
                break;
            };
            let upto = e.end.min(stop);
            if p < e.len {
                let q = e.len.min(upto);
                bases(e.ctg, p, q, &mut tail);
                p = q;
            }
            if p == e.len && p < upto {
                tail.push(4);
                p += 1;
            }
            while p < upto {
                tail.push(0);
                p += 1;
            }
        }
        // this load hides those that reached no further
        while self.loads.last().is_some_and(|l| l.end <= end) {
            self.loads.pop();
        }
        self.loads.push(Load { ctg, len, end });
        tail
    }
}

/// FastGA's order of contigs (`Perm`): longest first, in genome order
/// among equals; `rank[c]` is contig `c`'s place in it.
pub(crate) fn ranks(contigs: &[Contig]) -> Vec<u32> {
    let mut order: Vec<u32> = (0..contigs.len() as u32).collect();
    order.sort_by(|&x, &y| contigs[y as usize].len.cmp(&contigs[x as usize].len));
    let mut rank = vec![0; contigs.len()];
    for (i, &c) in order.iter().enumerate() {
        rank[c as usize] = i as u32;
    }
    rank
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Loads contigs of these lengths, contig `c`'s base at `p` being
    /// `(c + p) % 4`, into a buffer for contigs up to `longest`; the tails.
    fn tails(longest: i64, lens: &[i64]) -> Vec<Vec<u8>> {
        let mut b = Buffer::new(longest);
        let mut out = Vec::new();
        for (c, &len) in lens.iter().enumerate() {
            out.push(b.load(c as u32, len, |ctg, from, to, v| {
                assert!(0 <= from && from <= to && to <= lens[ctg as usize]);
                v.extend((from..to).map(|p| ((ctg as i64 + p) % 4) as u8));
            }));
        }
        out
    }

    #[test]
    fn buffer_tails_as_fastga_leaves_them() {
        let t = tails(20, &[20, 9, 15, 10, 9, 5]);
        // fresh: 0s to the end of the buffer (position 22)
        assert_eq!(t[0], [0, 0]);
        // 9 bases fill 3 bytes, so 10 and 11 are padding; then contig 0's
        // bases 12..19, its 4, and fresh memory to the end
        assert_eq!(t[1], [0, 0, 0, 1, 2, 3, 0, 1, 2, 3, 4, 0, 0]);
        // 15 bases end a byte: contig 0's 16..19 (contig 1 reached 12)
        assert_eq!(t[2], [0, 1, 2, 3, 4, 0, 0]);
        // 10 bases: padding at 11, contig 2's 12..14 and its 4, contig 0's
        assert_eq!(t[3], [0, 2, 3, 0, 4, 0, 1, 2, 3, 4, 0, 0]);
        // contig 3 reached no further than this one: as for contig 3
        assert_eq!(t[4], [0, 0, 2, 3, 0, 4, 0, 1, 2, 3, 4, 0, 0]);
        // 5 bases: padding to 8, contig 4's base 8, its 4 and padding, then
        // contig 2's and contig 0's
        assert_eq!(t[5], [0, 0, 0, 4, 0, 0, 2, 3, 0, 4, 0, 1, 2, 3, 4, 0, 0]);
    }

    #[test]
    fn buffer_tail_has_the_4_of_a_contig_one_longer() {
        // 11 bases write to 12, 12 bases to 13 (their 4 at 12)
        let t = tails(20, &[20, 12, 11]);
        assert_eq!(t[2], [4, 1, 2, 3, 0, 1, 2, 3, 4, 0, 0]);
    }

    #[test]
    fn buffer_tail_stops_at_the_buffer_end_and_at_tail() {
        assert!(tails(20, &[20])[0].len() == 2);
        let t = tails(5000, &[5000, 10]);
        assert_eq!(t[1].len(), TAIL as usize);
        assert_eq!(t[1][..5], [0, 0, 1, 2, 3]);
    }
}
