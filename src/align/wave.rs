//! FastGA's local aligner (align.c's `Local_Alignment`, `forward_wave` and
//! `reverse_wave`, v1.2), ported line for line so that every end point,
//! difference count and trace point is FastGA's.
//!
//! From a tube of diagonals `low..=hgh` on anti-diagonal `anti` (a point
//! `a, b` has diagonal `a - b` and anti-diagonal `a + b`), a forward wave
//! of furthest-reaching points runs to the end of the alignment and a
//! reverse wave from the forward path's first diagonal runs back to its
//! start. Each wave keeps, per diagonal, the furthest anti-diagonal
//! reached (`v`), the last 60 columns as bits (`t`, 1 a match) and their
//! matches (`m`), and a chain of trace points on A every 100 bases. A
//! point becomes the end (the "trim" point) when it is the furthest yet,
//! its last 60 columns hold `ave_path` matches and its last 30 are
//! suffix-positive by the [`Spec`] tables. A wave drops diagonals 70
//! anti-diagonals behind the best and stops 250 past the last good point,
//! or at either sequence's end.
//!
//! Left out, as FastGA never uses them: the path of B against A (its
//! trace and its own trace points; only the diagonal its chain starts on
//! is used, which is the A chain's), the `reach` bookkeeping (FastGA sets
//! it to 0), and the case of a sequence against itself in one buffer
//! (FastGA's buffers are always two).

// used by the hit loop (stage 3, step 4)
#![allow(dead_code)]

use std::collections::VecDeque;

use super::spec::{PATH_LEN, Spec, TRIM_LEN, TRIM_MASK};

/// Trace points every this many bases of A (FastGA's `trace_space`).
pub(crate) const TRACE_SPACE: i32 = 100;
/// A side of the path shorter than this (in anti-diagonals) is run again
/// from the other side's end (`DUB_TRIM`).
const DUB_TRIM: i32 = 45;
/// A wave stops this far past its last trim point (`TRIM_MLAG`).
const TRIM_MLAG: i32 = 250;
/// Diagonals this far behind the best are dropped (`WAVE_LAG`).
const WAVE_LAG: i32 = 70;
const PATH_TOP: u64 = 1 << PATH_LEN;
const PATH_INT: u64 = PATH_TOP - 1;

/// A sequence as the waves read it: codes 0 to 3, with 4 just before the
/// first base and just after the last, where the waves stop, as in FastGA's
/// contig buffers. A tail follows: what FastGA's buffer holds past the
/// closing 4, where align.c reads one past A's (FG-22) and, from a tube that
/// starts beyond a contig's end, many (FG-24); FastGA's buffer holds there
/// what earlier contigs left, or fresh memory (0s). [`Seq::new`] gives a
/// tail of one base (0), nearly always what is there for FG-22; the hit
/// search gives what FastGA's buffer would hold (`hits::Buffer`), or no
/// tail when it does not know it yet. Reads past the tail, or before the
/// first 4, give 4, and a read past the closing 4 that finds no tail is
/// noted ([`Seq::read_past`]).
#[derive(Clone, Debug)]
pub(crate) struct Seq {
    buf: Vec<u8>,
    len: i32,
    past: std::cell::Cell<bool>,
}

impl Seq {
    /// From two-bit codes.
    pub(crate) fn new(codes: &[u8]) -> Seq {
        Seq::with_tail(codes, &[0])
    }

    /// `len` codes that `fill` writes, then what follows the closing 4, in
    /// one buffer.
    pub(crate) fn from_fn(len: usize, tail: &[u8], fill: impl FnOnce(&mut [u8])) -> Seq {
        let mut buf = vec![0u8; len + 2 + tail.len()];
        buf[0] = 4;
        fill(&mut buf[1..=len]);
        buf[len + 1] = 4;
        buf[len + 2..].copy_from_slice(tail);
        Seq { buf, len: len as i32, past: std::cell::Cell::new(false) }
    }

    /// From two-bit codes and what follows the closing 4.
    pub(crate) fn with_tail(codes: &[u8], tail: &[u8]) -> Seq {
        let mut buf = Vec::with_capacity(codes.len() + 2 + tail.len());
        buf.push(4);
        buf.extend_from_slice(codes);
        buf.push(4);
        buf.extend_from_slice(tail);
        Seq { buf, len: codes.len() as i32, past: std::cell::Cell::new(false) }
    }

    /// Whether a read went past the closing 4 and beyond the tail since
    /// [`Seq::clear_past`]: with no tail, whether the answer depended on
    /// what FastGA's buffer holds there (FG-22, FG-24).
    pub(crate) fn read_past(&self) -> bool {
        self.past.get()
    }

    pub(crate) fn clear_past(&self) {
        self.past.set(false);
    }

    pub(crate) fn len(&self) -> i32 {
        self.len
    }

    /// Base `i`, or 4 at `-1` and at the length, then the tail.
    #[inline]
    fn at(&self, i: i32) -> u8 {
        match self.buf.get((i + 1) as usize) {
            Some(&c) => c,
            None => {
                if i > self.len {
                    self.past.set(true);
                }
                4
            }
        }
    }

    /// Reverses and complements it in place (`Complement_Seq`), the tail
    /// left as it is.
    pub(crate) fn complement(&mut self) {
        let s = &mut self.buf[1..=self.len as usize];
        s.reverse();
        for c in s {
            *c = 3 - *c;
        }
    }
}

/// An alignment: A `abpos..aepos` against B `bbpos..bepos`, with `diffs`
/// differences, and per 100 bases of A (from multiples of 100, or of
/// `alen % 100` on the reverse strand) the differences and B bases, as
/// pairs (`trace`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Path {
    pub abpos: i32,
    pub aepos: i32,
    pub bbpos: i32,
    pub bepos: i32,
    pub diffs: i32,
    pub trace: Vec<u16>,
}

impl Path {
    /// Its end points and differences, without the trace.
    pub(crate) fn clone_ends(&self) -> Path {
        Path { abpos: self.abpos, aepos: self.aepos, bbpos: self.bbpos, bepos: self.bepos, diffs: self.diffs, trace: Vec::new() }
    }
}

/// A trace point (`Pebble`): the previous one in its chain, its diagonal,
/// the differences when it was passed, and its A position.
#[derive(Clone, Copy, Debug)]
struct Pebble {
    ptr: i32,
    diag: i32,
    diff: i32,
    mark: i32,
}

/// A diagonal's furthest point (`V`), its last 60 columns (`T`) and their
/// matches (`M`), its chain of trace points (`HA`) and its next trace point
/// on A (`NA`).
#[derive(Clone, Copy, Debug, Default)]
struct Diag {
    v: i32,
    m: i32,
    ha: i32,
    na: i32,
    t: u64,
}

/// The diagonals of a wave, by diagonal number.
#[derive(Default)]
struct Band {
    d: Vec<Diag>,
    base: i32,
}

impl Band {
    /// Makes diagonals `lo..=hi` addressable, keeping what is there.
    fn ensure(&mut self, lo: i32, hi: i32) {
        let end = self.base + self.d.len() as i32;
        if lo >= self.base && hi < end {
            return;
        }
        let want = (hi - lo + 1) as usize;
        // re-centre in place if it fits in half, else grow
        let len = if 2 * want <= self.d.len() {
            self.d.len()
        } else {
            (2 * want).max(2 * self.d.len()).max(1024)
        };
        let base = lo - ((len - want) / 2) as i32;
        if len > self.d.len() && !self.d.is_empty() {
            census(Branch::BandGrown);
        }
        let mut d = vec![Diag::default(); len];
        // what was there, where it overlaps
        let (from, to) = (self.base.max(base), end.min(base + len as i32));
        if from < to {
            d[(from - base) as usize..(to - base) as usize]
                .copy_from_slice(&self.d[(from - self.base) as usize..(to - self.base) as usize]);
        }
        self.d = d;
        self.base = base;
    }

    #[inline]
    fn get(&self, k: i32) -> &Diag {
        &self.d[(k - self.base) as usize]
    }

    #[inline]
    fn at(&mut self, k: i32) -> &mut Diag {
        &mut self.d[(k - self.base) as usize]
    }
}

/// Working storage, kept between alignments (`Work_Data`).
#[derive(Default)]
pub(crate) struct Work {
    band: Band,
    cells: Vec<Pebble>,
}

impl Work {
    fn cell(&mut self, ptr: i32, diag: i32, diff: i32, mark: i32) -> i32 {
        self.cells.push(Pebble { ptr, diag, diff, mark });
        self.cells.len() as i32 - 1
    }

    /// Turns the chain ending at `h` around, returning its first cell.
    fn reverse_chain(&mut self, mut h: i32) -> i32 {
        let mut a = -1;
        while h >= 0 {
            let b = self.cells[h as usize].ptr;
            self.cells[h as usize].ptr = a;
            a = h;
            h = b;
        }
        a
    }
}

/// Branches the tests must see taken (counted in test builds only).
#[derive(Clone, Copy, Debug)]
pub(crate) enum Branch {
    /// A wave reached the end of A, or of B, and dropped those diagonals.
    ClipA,
    ClipB,
    /// ... but its best point was not at an end, so it went on.
    MoreAgain,
    /// That check read one past A's end (FG-22).
    PastEndOfA,
    /// The tube's borders (`lbord`, `hbord`) stopped the band growing.
    Border,
    /// No diagonal is left (all 70 behind the best, or past an end), and
    /// the wave stops; or align.c would go on, from its sentinels outside
    /// the matrix (FG-23), where mmat stops.
    Emptied,
    EmptiedGoesOn,
    /// The band outgrew its storage.
    BandGrown,
    /// The forward path ends on a trace point's A position on another
    /// diagonal (its last pair is adjusted), with or without a pair.
    EndOnPoint,
    EndOnPointNoPair,
    /// The reverse path starts off a trace point, or on one on another
    /// diagonal.
    StartOffPoint,
    StartOnPoint,
    /// Both sides short; forward short (run again from the start); reverse
    /// short (run again from the end).
    BothShort,
    ForwardAgain,
    ReverseAgain,
}

pub(crate) const BRANCHES: usize = 15;

#[cfg(test)]
thread_local! {
    pub(crate) static CENSUS: std::cell::RefCell<[u64; BRANCHES]> =
        const { std::cell::RefCell::new([0; BRANCHES]) };
}

#[inline(always)]
fn census(_b: Branch) {
    #[cfg(test)]
    CENSUS.with(|c| c.borrow_mut()[_b as usize] += 1);
}

/// The trim test on the last 30 columns `b`.
#[inline]
fn trims(spec: &Spec, b: u64) -> bool {
    spec.table[(b & TRIM_MASK) as usize] >= 0
        && spec.table[((b >> TRIM_LEN) & TRIM_MASK) as usize] as i32 + spec.score[(b & TRIM_MASK) as usize] as i32 >= 0
}

/// `forward_wave`: from diagonals `*mind..=maxd` on anti-diagonal `mida`
/// to the end of the alignment, which goes in `path` (`aepos`, `bepos`,
/// `diffs` and the trace from the start); `*mind` becomes the diagonal the
/// path starts on.
#[allow(clippy::too_many_arguments)]
fn forward(
    w: &mut Work,
    spec: &Spec,
    a: &Seq,
    b: &Seq,
    path: &mut Path,
    mind: &mut i32,
    maxd: i32,
    mida: i32,
    minp: i32,
    maxp: i32,
    aoff: i32,
) {
    let ts = TRACE_SPACE;
    let (mut hgh, mut low, mut dif) = (maxd, *mind, 0);
    w.cells.clear();
    w.band.ensure(low - 1, hgh + 1);

    let mut more = true;
    let (mut aclip, mut bclip) = (i32::MAX, -i32::MAX);
    let (mut besta, mut trima, mut lasta) = (mida, mida, mida);
    let (mut besty, mut trimy) = ((mida - hgh) >> 1, (mida - hgh) >> 1);
    let (mut trimd, mut trimha) = (0, 0);

    // the 0-wave from the mid-line
    for k in (low..=hgh).rev() {
        let mut y = (mida - k) >> 1;
        let mut na = ((y + k + (ts - aoff)) / ts - 1) * ts + aoff;
        let mut ha = w.cell(-1, k, 0, na);
        na += ts;
        loop {
            let c = b.at(y);
            if c == 4 {
                more = false;
                if bclip < k {
                    bclip = k;
                }
                break;
            }
            let d = a.at(y + k);
            if c != d {
                if d == 4 {
                    more = false;
                    aclip = k;
                }
                break;
            }
            y += 1;
        }
        let c = (y << 1) + k;
        while y + k >= na {
            ha = w.cell(ha, k, 0, na);
            na += ts;
        }
        if c > besta {
            (besta, trima, lasta) = (c, c, c);
            (besty, trimy) = (y, y);
            trimha = ha;
        }
        *w.band.at(k) = Diag { v: c, t: PATH_INT, m: PATH_LEN, ha, na };
    }
    if !more {
        if besta - besty > a.len() {
            census(Branch::PastEndOfA);
        }
        if b.at(besty) != 4 && a.at(besta - besty) != 4 {
            more = true;
            census(Branch::MoreAgain);
        }
        if hgh >= aclip {
            hgh = aclip - 1;
            census(Branch::ClipA);
        }
        if low <= bclip {
            low = bclip + 1;
            census(Branch::ClipB);
        }
        (aclip, bclip) = (i32::MAX, -i32::MAX);
    }
    if hgh < low && more {
        // FG-23: align.c goes on from its sentinels, outside the matrix
        census(Branch::EmptiedGoesOn);
        more = false;
    }

    // successive waves until no furthest reaching points remain
    while more && lasta >= besta - TRIM_MLAG {
        low -= 1;
        hgh += 1;
        w.band.ensure(low - 1, hgh + 1);
        if low >= minp {
            let na = w.band.get(low + 1).na;
            let x = w.band.at(low);
            x.na = na;
            x.v = -1;
        } else {
            low += 1;
            census(Branch::Border);
        }
        let mut am;
        if hgh <= maxp {
            let na = w.band.get(hgh - 1).na;
            let x = w.band.at(hgh);
            x.na = na;
            x.v = -1;
            am = -1;
        } else {
            hgh -= 1;
            census(Branch::Border);
            am = w.band.get(hgh).v;
        }
        dif += 1;

        let mut ac = -1;
        w.band.at(hgh + 1).v = -1;
        w.band.at(low - 1).v = -1;
        let (mut t, mut n, mut ua) = (PATH_INT, PATH_LEN, -1);
        for k in (low..=hgh).rev() {
            let ap = ac;
            ac = am;
            am = w.band.get(k - 1).v;
            let (c, mut m, mut bv, mut ha);
            if ac < am {
                if am < ap {
                    (c, m, bv, ha) = (ap + 1, n, t, ua);
                } else {
                    let x = w.band.get(k - 1);
                    (c, m, bv, ha) = (am + 1, x.m, x.t, x.ha);
                }
            } else if ac < ap {
                (c, m, bv, ha) = (ap + 1, n, t, ua);
            } else {
                let x = w.band.get(k);
                (c, m, bv, ha) = (ac + 2, x.m, x.t, x.ha);
            }
            if bv & PATH_TOP != 0 {
                m -= 1;
            }
            bv <<= 1;

            let mut y = (c - k) >> 1;
            loop {
                let c = b.at(y);
                if c == 4 {
                    more = false;
                    if bclip < k {
                        bclip = k;
                    }
                    break;
                }
                let d = a.at(y + k);
                if c != d {
                    if d == 4 {
                        more = false;
                        aclip = k;
                    }
                    break;
                }
                y += 1;
                if bv & PATH_TOP == 0 {
                    m += 1;
                }
                bv = (bv << 1) | 1;
            }
            let c = (y << 1) + k;

            let mut na = w.band.get(k).na;
            while y + k >= na {
                if w.cells[ha as usize].mark < na {
                    ha = w.cell(ha, k, dif, na);
                }
                na += ts;
            }

            if c > besta {
                besta = c;
                besty = y;
                if m >= spec.ave_path {
                    lasta = c;
                    if trims(spec, bv) {
                        (trima, trimy, trimd, trimha) = (c, y, dif, ha);
                    }
                }
            }

            let x = w.band.at(k);
            (t, n, ua) = (x.t, x.m, x.ha);
            *x = Diag { v: c, t: bv, m, ha, na };
        }

        if !more {
            if besta - besty > a.len() {
                census(Branch::PastEndOfA);
            }
            if b.at(besty) != 4 && a.at(besta - besty) != 4 {
                more = true;
            census(Branch::MoreAgain);
            }
            if hgh >= aclip {
                hgh = aclip - 1;
            census(Branch::ClipA);
            }
            if low <= bclip {
                low = bclip + 1;
            census(Branch::ClipB);
            }
            (aclip, bclip) = (i32::MAX, -i32::MAX);
        }

        let n = besta - WAVE_LAG;
        while hgh >= low {
            if w.band.get(hgh).v < n {
                hgh -= 1;
            } else {
                while w.band.get(low).v < n {
                    low += 1;
                }
                break;
            }
        }
        if hgh < low {
            if more && lasta >= besta - TRIM_MLAG {
                // FG-23: align.c goes on from its sentinels, outside the matrix
                census(Branch::EmptiedGoesOn);
                break;
            }
            census(Branch::Emptied);
        }
    }

    // the trace, from the start
    let trimx = trima - trimy;
    let mut h = w.reverse_chain(trimha);
    let mut k = w.cells[h as usize].diag;
    *mind = k;
    let mut b = (mida - k) / 2;
    let mut e = 0;
    let mut tr = Vec::new();
    h = w.cells[h as usize].ptr;
    while h >= 0 {
        let p = w.cells[h as usize];
        k = p.diag;
        let a = p.mark - k;
        tr.push((p.diff - e) as u16);
        tr.push((a - b) as u16);
        b = a;
        e = p.diff;
        h = p.ptr;
    }
    if b + k != trimx {
        tr.push((trimd - e) as u16);
        tr.push((trimy - b) as u16);
    } else if b != trimy {
        // align.c adds to the last pair; with none, it writes outside the trace
        let l = tr.len();
        census(if l >= 2 { Branch::EndOnPoint } else { Branch::EndOnPointNoPair });
        if l >= 2 {
            tr[l - 1] = tr[l - 1].wrapping_add((trimy - b) as u16);
            tr[l - 2] = tr[l - 2].wrapping_add((trimd - e) as u16);
        }
    }
    path.aepos = trimx;
    path.bepos = trimy;
    path.diffs = trimd;
    path.trace = tr;
}

/// `reverse_wave`: from diagonals `mind..=maxd` on anti-diagonal `mida`
/// back to the start of the alignment, which goes in `path` (`abpos`,
/// `bbpos`, its differences added and its trace put in front).
#[allow(clippy::too_many_arguments)]
fn reverse(
    w: &mut Work,
    spec: &Spec,
    a: &Seq,
    b: &Seq,
    path: &mut Path,
    mind: i32,
    maxd: i32,
    mida: i32,
    minp: i32,
    maxp: i32,
    aoff: i32,
) {
    // align.c reads both sequences one base back here (aseq - 1)
    let ts = TRACE_SPACE;
    let (mut hgh, mut low, mut dif) = (maxd, mind, 0);
    w.cells.clear();
    w.band.ensure(low - 1, hgh + 1);

    let mut more = true;
    let (mut aclip, mut bclip) = (-i32::MAX, i32::MAX);
    let (mut besta, mut trima, mut lasta) = (mida, mida, mida);
    let (mut besty, mut trimy) = ((mida - hgh) >> 1, (mida - hgh) >> 1);
    let (mut trimd, mut trimha) = (0, 0);

    for k in low..=hgh {
        let mut y = (mida - k) >> 1;
        let mut na = ((y + k + (ts - aoff) - 1) / ts - 1) * ts + aoff;
        let mut ha = w.cell(-1, k, 0, y + k);
        loop {
            let c = b.at(y - 1);
            if c == 4 {
                more = false;
                if bclip > k {
                    bclip = k;
                }
                break;
            }
            let d = a.at(y + k - 1);
            if c != d {
                if d == 4 {
                    more = false;
                    aclip = k;
                }
                break;
            }
            y -= 1;
        }
        let c = (y << 1) + k;
        while y + k <= na {
            ha = w.cell(ha, k, 0, na);
            na -= ts;
        }
        if c < besta {
            (besta, trima, lasta) = (c, c, c);
            (besty, trimy) = (y, y);
            trimha = ha;
        }
        *w.band.at(k) = Diag { v: c, t: PATH_INT, m: PATH_LEN, ha, na };
    }
    if !more {
        if b.at(besty - 1) != 4 && a.at(besta - besty - 1) != 4 {
            more = true;
            census(Branch::MoreAgain);
        }
        if low <= aclip {
            low = aclip + 1;
            census(Branch::ClipA);
        }
        if hgh >= bclip {
            hgh = bclip - 1;
            census(Branch::ClipB);
        }
        (aclip, bclip) = (-i32::MAX, i32::MAX);
    }
    if hgh < low && more {
        // FG-23, as in forward
        census(Branch::EmptiedGoesOn);
        more = false;
    }

    while more && lasta <= besta + TRIM_MLAG {
        low -= 1;
        hgh += 1;
        w.band.ensure(low - 1, hgh + 1);
        let mut ap;
        if low >= minp {
            let na = w.band.get(low + 1).na;
            let x = w.band.at(low);
            x.na = na;
            x.v = i32::MAX;
            ap = i32::MAX;
        } else {
            low += 1;
            census(Branch::Border);
            ap = w.band.get(low).v;
        }
        if hgh <= maxp {
            let na = w.band.get(hgh - 1).na;
            let x = w.band.at(hgh);
            x.na = na;
            x.v = i32::MAX;
        } else {
            hgh -= 1;
            census(Branch::Border);
        }
        dif += 1;

        let mut ac = i32::MAX;
        w.band.at(hgh + 1).v = i32::MAX;
        w.band.at(low - 1).v = i32::MAX;
        let (mut t, mut n, mut ua) = (PATH_INT, PATH_LEN, -1);
        for k in low..=hgh {
            let am = ac;
            ac = ap;
            ap = w.band.get(k + 1).v;
            let (c, mut m, mut bv, mut ha);
            if ac > ap {
                if ap > am {
                    (c, m, bv, ha) = (am - 1, n, t, ua);
                } else {
                    let x = w.band.get(k + 1);
                    (c, m, bv, ha) = (ap - 1, x.m, x.t, x.ha);
                }
            } else if ac > am {
                (c, m, bv, ha) = (am - 1, n, t, ua);
            } else {
                let x = w.band.get(k);
                (c, m, bv, ha) = (ac - 2, x.m, x.t, x.ha);
            }
            if bv & PATH_TOP != 0 {
                m -= 1;
            }
            bv <<= 1;

            let mut y = (c - k) >> 1;
            loop {
                let c = b.at(y - 1);
                if c == 4 {
                    more = false;
                    if bclip > k {
                        bclip = k;
                    }
                    break;
                }
                let d = a.at(y + k - 1);
                if c != d {
                    if d == 4 {
                        more = false;
                        aclip = k;
                    }
                    break;
                }
                y -= 1;
                if bv & PATH_TOP == 0 {
                    m += 1;
                }
                bv = (bv << 1) | 1;
            }
            let c = (y << 1) + k;

            let mut na = w.band.get(k).na;
            while y + k <= na {
                if w.cells[ha as usize].mark > na {
                    ha = w.cell(ha, k, dif, na);
                }
                na -= ts;
            }

            if c < besta {
                besta = c;
                besty = y;
                if m >= spec.ave_path {
                    lasta = c;
                    if trims(spec, bv) {
                        (trima, trimy, trimd, trimha) = (c, y, dif, ha);
                    }
                }
            }

            let x = w.band.at(k);
            (t, n, ua) = (x.t, x.m, x.ha);
            *x = Diag { v: c, t: bv, m, ha, na };
        }

        if !more {
            if b.at(besty - 1) != 4 && a.at(besta - besty - 1) != 4 {
                more = true;
            census(Branch::MoreAgain);
            }
            if low <= aclip {
                low = aclip + 1;
            census(Branch::ClipA);
            }
            if hgh >= bclip {
                hgh = bclip - 1;
            census(Branch::ClipB);
            }
            (aclip, bclip) = (-i32::MAX, i32::MAX);
        }

        let n = besta + WAVE_LAG;
        while hgh >= low {
            if w.band.get(hgh).v > n {
                hgh -= 1;
            } else {
                while w.band.get(low).v > n {
                    low += 1;
                }
                break;
            }
        }
        if hgh < low {
            if more && lasta <= besta + TRIM_MLAG {
                // FG-23, as in forward
                census(Branch::EmptiedGoesOn);
                break;
            }
            census(Branch::Emptied);
        }
    }

    // the trace back to the start, put in front of the forward one
    let trimx = trima - trimy;
    let forward_len = path.trace.len();
    let mut tr: VecDeque<u16> = std::mem::take(&mut path.trace).into();
    let mut h = w.reverse_chain(trimha);
    let mut k = w.cells[h as usize].diag;
    let mut b = w.cells[h as usize].mark - k;
    let mut e = 0;
    if (b + k) % ts != aoff {
        h = w.cells[h as usize].ptr;
        let (a, d);
        if h < 0 {
            (a, d) = (trimy, trimd);
        } else {
            let p = w.cells[h as usize];
            k = p.diag;
            (a, d) = (p.mark - k, p.diff);
        }
        census(Branch::StartOffPoint);
        if forward_len == 0 {
            tr.push_front((b - a) as u16);
            tr.push_front((d - e) as u16);
        } else if tr.len() >= 2 {
            tr[1] = tr[1].wrapping_add((b - a) as u16);
            tr[0] = tr[0].wrapping_add((d - e) as u16);
        }
        b = a;
        e = d;
    }
    if h >= 0 {
        h = w.cells[h as usize].ptr;
        while h >= 0 {
            let p = w.cells[h as usize];
            k = p.diag;
            let a = p.mark - k;
            tr.push_front((b - a) as u16);
            tr.push_front((p.diff - e) as u16);
            b = a;
            e = p.diff;
            h = p.ptr;
        }
        if b + k != trimx {
            tr.push_front((b - trimy) as u16);
            tr.push_front((trimd - e) as u16);
        } else if b != trimy && tr.len() >= 2 {
            census(Branch::StartOnPoint);
            // as above: with no pair, align.c's write is outside the trace
            tr[1] = tr[1].wrapping_add((b - trimy) as u16);
            tr[0] = tr[0].wrapping_add((trimd - e) as u16);
        }
    }
    path.abpos = trimx;
    path.bbpos = trimy;
    path.diffs += trimd;
    path.trace = tr.into();
}

/// `Local_Alignment`: the alignment through diagonals `low..=hgh` on
/// anti-diagonal `anti`, kept on or above diagonal `low - lbord` and on or
/// below `hgh + hbord` where those are not negative. On the reverse strand
/// (`acomp`), `a` is A complemented, and the path comes back in A's forward
/// coordinates with its trace pairs reversed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn local_alignment(
    w: &mut Work,
    spec: &Spec,
    a: &Seq,
    b: &Seq,
    acomp: bool,
    mut low: i32,
    mut hgh: i32,
    mut anti: i32,
    lbord: i32,
    hbord: i32,
) -> Path {
    while ((anti - hgh) >> 1) < 0 {
        hgh -= 1;
    }
    let minp = if lbord < 0 { -i32::MAX } else { low - lbord };
    let maxp = if hbord < 0 { i32::MAX } else { hgh + hbord };
    let aoff = if acomp { a.len() % TRACE_SPACE } else { 0 };

    let mut p = Path::default();
    forward(w, spec, a, b, &mut p, &mut low, hgh, anti, minp, maxp, aoff);
    let fshort = (p.aepos + p.bepos) - anti < DUB_TRIM;
    reverse(w, spec, a, b, &mut p, low, low, anti, minp, maxp, aoff);
    let rshort = anti - (p.abpos + p.bbpos) < DUB_TRIM;

    if fshort {
        if rshort {
            census(Branch::BothShort);
            p.abpos = (p.abpos + p.aepos) / 2;
            p.aepos = p.abpos;
            p.bbpos = (p.bbpos + p.bepos) / 2;
            p.bepos = p.bbpos;
            p.trace.clear();
        } else {
            census(Branch::ForwardAgain);
            low = p.abpos - p.bbpos;
            anti = p.abpos + p.bbpos;
            p.trace.clear();
            let maxd = low;
            forward(w, spec, a, b, &mut p, &mut low, maxd, anti, minp, maxp, aoff);
        }
    } else if rshort {
        census(Branch::ReverseAgain);
        low = p.aepos - p.bepos;
        anti = p.aepos + p.bepos;
        p.trace.clear();
        p.diffs = 0;
        reverse(w, spec, a, b, &mut p, low, low, anti, minp, maxp, aoff);
    }

    if acomp {
        let (alen, blen) = (a.len(), b.len());
        let (ab, ae, bb, be) = (p.abpos, p.aepos, p.bbpos, p.bepos);
        p.abpos = alen - ae;
        p.bbpos = blen - be;
        p.aepos = alen - ab;
        p.bepos = blen - bb;
        let n = p.trace.len() / 2;
        for i in 0..n / 2 {
            p.trace.swap(2 * i, 2 * (n - 1 - i));
            p.trace.swap(2 * i + 1, 2 * (n - 1 - i) + 1);
        }
    }
    p
}

#[cfg(test)]
mod tests {
    use std::collections::{HashMap, HashSet};
    use std::path::{Path as FsPath, PathBuf};

    use super::*;

    fn data(f: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
    }

    /// A case of bench/fastga_wave.py: its name, then the arguments.
    struct Case {
        name: String,
        acomp: bool,
        args: [i32; 5],
        freq: [f32; 4],
        corr: f64,
        a: Vec<u8>,
        b: Vec<u8>,
        /// what the buffers hold past the closing 4s, if given (after a
        /// '|' in the sequence line, as fastga_wave.c reads it)
        atail: Option<Vec<u8>>,
        btail: Option<Vec<u8>>,
    }

    impl Case {
        /// A, complemented if `acomp`, and B, as fastga_wave.c lays them out.
        fn seqs(&self) -> (Seq, Seq) {
            let mut a = Seq::with_tail(&self.a, self.atail.as_deref().unwrap_or(&[0]));
            if self.acomp {
                a.complement();
            }
            (a, Seq::with_tail(&self.b, self.btail.as_deref().unwrap_or(&[0])))
        }
    }

    /// A sequence line's bases, and those after a '|'.
    fn split(s: &[u8]) -> (Vec<u8>, Option<Vec<u8>>) {
        match s.iter().position(|&c| c == b'|') {
            Some(i) => (codes(&s[..i]), Some(codes(&s[i + 1..]))),
            None => (codes(s), None),
        }
    }

    fn codes(s: &[u8]) -> Vec<u8> {
        s.iter()
            .map(|&c| match c {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => panic!("not a base: {}", c as char),
            })
            .collect()
    }

    fn read_cases(path: &FsPath) -> Vec<Case> {
        let mut r = mmft::open(path).unwrap();
        let mut out = Vec::new();
        while let Some(ra) = r.next().unwrap() {
            let head = String::from_utf8(ra.id().to_vec()).unwrap();
            let (a, atail) = split(&ra.bases());
            let rb = r.next().unwrap().expect("a case without B");
            let (b, btail) = split(&rb.bases());
            let f: Vec<&str> = head.split(',').collect();
            assert_eq!(f.len(), 12, "{head}");
            let int = |i: usize| f[i].parse::<i32>().unwrap();
            let bits = |i: usize| f32::from_bits(u32::from_str_radix(f[i], 16).unwrap());
            out.push(Case {
                name: f[0].to_string(),
                acomp: f[1] == "1",
                args: [int(2), int(3), int(4), int(5), int(6)],
                freq: [bits(7), bits(8), bits(9), bits(10)],
                corr: f64::from_bits(u64::from_str_radix(f[11], 16).unwrap()),
                a,
                b,
                atail,
                btail,
            });
        }
        out
    }

    /// The line fastga_wave.c prints for a path.
    fn line(name: &str, p: &Path) -> String {
        let trace = if p.trace.is_empty() {
            "-".to_string()
        } else {
            p.trace.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
        };
        format!(
            "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{trace}",
            p.abpos,
            p.aepos,
            p.bbpos,
            p.bepos,
            p.diffs,
            p.trace.len()
        )
    }

    const NAMES: [&str; BRANCHES] = [
        "ClipA",
        "ClipB",
        "MoreAgain",
        "PastEndOfA",
        "Border",
        "Emptied",
        "EmptiedGoesOn",
        "BandGrown",
        "EndOnPoint",
        "EndOnPointNoPair",
        "StartOffPoint",
        "StartOnPoint",
        "BothShort",
        "ForwardAgain",
        "ReverseAgain",
    ];

    /// What a comparison found.
    struct Report {
        cases: usize,
        /// Cases where FastGA's answer is not defined (named in `undefined`:
        /// it read outside its buffers, or never finished), and how many of
        /// them differ.
        outside: (usize, usize),
        /// Cases where a wave lost every diagonal and align.c would go on
        /// (FG-23, counted by the port), and how many of them differ.
        fg23: (usize, usize),
        census: [u64; BRANCHES],
        /// Seconds in local_alignment.
        secs: f64,
    }

    impl Report {
        fn line(&self) -> String {
            format!(
                "{} cases ({:.3} s aligning); FastGA not defined in {} ({} differ); FG-23 in {} ({} differ); branches taken: {}",
                self.cases,
                self.secs,
                self.outside.0,
                self.outside.1,
                self.fg23.0,
                self.fg23.1,
                census_line(&self.census)
            )
        }
    }

    /// Runs every case and compares it with fastga_wave.c's line. Cases where
    /// FastGA's answer is not defined (it read outside its buffers or never
    /// finished, from bench/fastga_wave.sh) and FG-23's are counted apart; any
    /// other difference, and any panic, fails, and the first ten are printed.
    fn check(cases: &FsPath, expected: &FsPath, undefined: &HashSet<String>) -> Report {
        let want: HashMap<String, String> = std::fs::read_to_string(expected)
            .unwrap()
            .lines()
            .map(|l| (l.split('\t').next().unwrap().to_string(), l.to_string()))
            .collect();
        let cases = read_cases(cases);
        CENSUS.with(|c| *c.borrow_mut() = [0; BRANCHES]);
        let fg23_count = || CENSUS.with(|c| c.borrow()[Branch::EmptiedGoesOn as usize]);
        let mut work = Work::default();
        let mut spec: Option<(([u32; 4], u64), Spec)> = None;
        let (mut bad, mut outside, mut fg23, mut secs) = (Vec::new(), (0, 0), (0, 0), 0.0);
        for c in &cases {
            let key = (c.freq.map(f32::to_bits), c.corr.to_bits());
            if spec.as_ref().is_none_or(|s| s.0 != key) {
                spec = Some((key, Spec::new(c.corr, c.freq)));
            }
            let s = &spec.as_ref().unwrap().1;
            let (a, b) = c.seqs();
            let [low, hgh, anti, lbord, hbord] = c.args;
            let before = fg23_count();
            let t0 = std::time::Instant::now();
            let got = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                local_alignment(&mut work, s, &a, &b, c.acomp, low, hgh, anti, lbord, hbord)
            }));
            secs += t0.elapsed().as_secs_f64();
            let (got, panicked) = match got {
                Ok(p) => (line(&c.name, &p), false),
                Err(_) => {
                    work = Work::default();
                    (format!("{}\tpanicked", c.name), true)
                }
            };
            let w = want.get(&c.name).map(String::as_str).unwrap_or("(missing)");
            let differs = got != w;
            if panicked {
                bad.push(format!("  fastga {w}\n  mmat   {got}"));
            } else if undefined.contains(&c.name) {
                outside.0 += 1;
                outside.1 += differs as usize;
            } else if fg23_count() > before {
                fg23.0 += 1;
                fg23.1 += differs as usize;
            } else if differs {
                bad.push(format!("  fastga {w}\n  mmat   {got}"));
            }
        }
        for b in bad.iter().take(10) {
            eprintln!("{b}");
        }
        let report = Report { cases: cases.len(), outside, fg23, census: CENSUS.with(|c| *c.borrow()), secs };
        eprintln!("{}", report.line());
        assert!(bad.is_empty(), "{} of {} cases differ from FastGA", bad.len(), cases.len());
        report
    }

    fn census_line(counts: &[u64; BRANCHES]) -> String {
        NAMES.iter().zip(counts).map(|(n, c)| format!("{n} {c}")).collect::<Vec<_>>().join(", ")
    }

    #[test]
    fn matches_fastga() {
        let r = check(&data("fastga_wave.fa.gz"), &data("fastga_wave.tsv"), &HashSet::new());
        assert!(r.cases >= 200, "{}", r.line());
        // every branch but those align.c never took in the fuzzing (and FG-23)
        let counts = r.census;
        for (i, c) in counts.iter().enumerate() {
            let rare = matches!(
                NAMES[i],
                "PastEndOfA" | "EmptiedGoesOn" | "EndOnPoint" | "EndOnPointNoPair" | "StartOnPoint"
            );
            assert!(rare || *c > 0, "no case takes {}: {}", NAMES[i], census_line(&counts));
        }
    }

    /// Cases from `MMAT_WAVE_CASES` against `MMAT_WAVE_EXPECTED`, with the
    /// names of those where FastGA's answer is not defined in
    /// `MMAT_WAVE_UNDEFINED` (bench/fastga_wave.sh).
    #[test]
    #[ignore]
    fn matches_fastga_more() {
        let cases = std::env::var("MMAT_WAVE_CASES").expect("MMAT_WAVE_CASES");
        let expected = std::env::var("MMAT_WAVE_EXPECTED").expect("MMAT_WAVE_EXPECTED");
        let undefined = match std::env::var("MMAT_WAVE_UNDEFINED") {
            Ok(f) => std::fs::read_to_string(f).unwrap().lines().map(String::from).collect(),
            Err(_) => HashSet::new(),
        };
        check(FsPath::new(&cases), FsPath::new(&expected), &undefined);
    }

    /// Runs one case of a file, returning mmat's line and the branches taken.
    fn run_one(file: &str, name: &str) -> (String, [u64; BRANCHES]) {
        let c = read_cases(&data(file)).into_iter().find(|c| c.name == name).unwrap();
        CENSUS.with(|c| *c.borrow_mut() = [0; BRANCHES]);
        let s = Spec::new(c.corr, c.freq);
        let (a, b) = c.seqs();
        let [low, hgh, anti, lbord, hbord] = c.args;
        let p = local_alignment(&mut Work::default(), &s, &a, &b, c.acomp, low, hgh, anti, lbord, hbord);
        (line(&c.name, &p), CENSUS.with(|c| *c.borrow()))
    }

    /// FG-22: with no point past the start and a diagonal at an end, align.c
    /// checks the initial best point, which lies on diagonal hgh + 1, and
    /// reads one past A's closing 4 when the tube's top diagonal starts at
    /// A's end (A of 33 bases, anti-diagonal 50, top diagonal 17: A[34]).
    /// mmat reads a base there, as FastGA nearly always does; the answer is
    /// fastga_wave.c's (with a base, and with a 4).
    #[test]
    fn fg22_reads_one_past_a() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-22");
        assert_eq!(got, "FG-22\t31\t31\t14\t14\t1\t0\t-");
        assert!(census[Branch::PastEndOfA as usize] > 0);
    }

    /// FG-23: the first wave loses every diagonal at A's end, FG-22's byte
    /// says to go on, and align.c starts the next wave from its sentinels on
    /// anti-diagonal 1, reading A 8 bytes before its start. mmat stops the
    /// wave, which is FastGA's answer when that byte is a 4.
    #[test]
    fn fg23_stops_with_no_diagonals() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-23");
        assert_eq!(got, "FG-23\t0\t0\t41\t41\t0\t0\t-");
        assert!(census[Branch::EmptiedGoesOn as usize] > 0);
    }

    /// FG-23 again: here align.c's waves from the sentinels read B before its
    /// start and never end (FastGA hangs). mmat stops, which is FastGA's
    /// answer when FG-22's byte is a 4.
    #[test]
    fn fg23_loop_stops() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-23-loop");
        assert_eq!(got, "FG-23-loop\t0\t0\t42\t42\t0\t0\t-");
        assert!(census[Branch::EmptiedGoesOn as usize] > 0);
    }

    /// FG-23 a third time: align.c reads A far outside it (a sanitizer build
    /// crashes; FastGA's own build loops). mmat stops, as FastGA does when
    /// FG-22's byte is a 4.
    #[test]
    fn fg23_crash_stops() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-23-crash");
        assert_eq!(got, "FG-23-crash\t0\t0\t106\t106\t0\t0\t-");
        assert!(census[Branch::EmptiedGoesOn as usize] > 0);
    }

    /// FG-24: a tube that starts past B's end (B of 200 bases, A's first 200
    /// with 6 changed; diagonals -30..30 on anti-diagonal 400, so those
    /// below -3 start at B 202 or later) reads what B's buffer holds there.
    /// With 0s or random bases the answer is the alignment of the two; where
    /// those bytes match A along diagonal -10 for 20 or 40 bases, align.c
    /// answers with alignments to B positions past its end. mmat reads the
    /// same bytes and gives fastga_wave.c's answers.
    #[test]
    fn fg24_reads_past_b_end() {
        for (name, want) in [
            ("FG-24-zero", "0\t200\t0\t200\t6\t4\t4,100,2,100"),
            ("FG-24-rand", "0\t200\t0\t200\t6\t4\t4,100,2,100"),
            ("FG-24-diag20", "201\t201\t211\t211\t0\t0\t-"),
            ("FG-24-diag40", "191\t232\t201\t242\t0\t4\t0,9,0,32"),
        ] {
            assert_eq!(run_one("fastga_wave_fg.fa", name).0, format!("{name}\t{want}"));
        }
    }

    #[test]
    fn reads_outside_the_buffer_give_4() {
        let s = Seq::with_tail(&[0, 1], &[2, 3]);
        assert_eq!((-3..6).map(|i| s.at(i)).collect::<Vec<_>>(), [4, 4, 4, 0, 1, 4, 2, 3, 4]);
        assert_eq!(s.len(), 2);
    }

    #[test]
    fn complement_twice_restores() {
        let mut s = Seq::new(&[0, 1, 2, 3, 3]);
        s.complement();
        assert_eq!(s.buf, [4, 0, 0, 1, 2, 3, 4, 0]);
        s.complement();
        assert_eq!(s.buf, [4, 0, 1, 2, 3, 3, 4, 0]);
    }
}
