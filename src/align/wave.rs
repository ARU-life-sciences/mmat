//! FastGA's local aligner (align.c's `Local_Alignment`, `forward_wave` and
//! `reverse_wave`, v1.2), ported line for line so that every end point,
//! difference count and trace point is FastGA's.
//!
//! From a tube of diagonals `low..=hgh` on anti-diagonal `anti` (a point
//! `a, b` has diagonal `a - b` and anti-diagonal `a + b`), a forward wave
//! of furthest-reaching points runs to the end of the alignment and a
//! reverse wave from the forward path's first diagonal runs back to its
//! start. Each wave keeps, per diagonal, the furthest anti-diagonal
//! reached (`v`), the last 60 columns as bits (`t`, 1 a match; their
//! matches, align.c's `m`, are counted from it), and a chain of trace
//! points on A every 100 bases. A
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
//!
//! A wave's diagonals run one at a time as align.c runs them ([`scalar`]),
//! or eight at a time where the CPU has AVX2 (`avx2`). The two give the
//! same results (`tests`: align.c's cases with each, and seeded random
//! cases compared, their bands included); with `MMAT_SCALAR` set mmat runs
//! the first.

// used by the hit loop (stage 3, step 4)
#![allow(dead_code)]

use std::collections::VecDeque;

use super::spec::{PATH_LEN, Spec, TRIM_LEN, TRIM_MASK};

#[cfg(target_arch = "x86_64")]
mod avx2;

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
/// The columns whose matches align.c counts in `M[k]`: a history's last 61
/// bits. Each step drops bit 60 from the count and shifts, adding 1 on a
/// match, so `M[k]` is always the number of these bits set in `T[k]`.
const PATH_M: u64 = (PATH_TOP << 1) - 1;

thread_local! {
    /// Per-thread flag noting whether the current `local_alignment` call
    /// read past a contig's closing `4` with no tail, so threads sharing
    /// an immutable `Seq` never trip each other's speculative check.
    static CALL_PAST: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

pub(crate) fn clear_call_past() {
    CALL_PAST.with(|p| p.set(false));
}

pub(crate) fn take_call_past() -> bool {
    CALL_PAST.with(|p| p.replace(false))
}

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
#[derive(Debug)]
pub(crate) struct Seq {
    buf: Vec<u8>,
    len: i32,
    past: std::sync::atomic::AtomicBool,
    /// reads past the closing 4 that found no tail, in tests
    #[cfg(test)]
    pasts: std::sync::atomic::AtomicU32,
}

impl Clone for Seq {
    fn clone(&self) -> Seq {
        use std::sync::atomic::{AtomicBool, Ordering};
        Seq {
            buf: self.buf.clone(),
            len: self.len,
            past: AtomicBool::new(self.past.load(Ordering::Relaxed)),
            #[cfg(test)]
            pasts: std::sync::atomic::AtomicU32::new(self.pasts.load(Ordering::Relaxed)),
        }
    }
}

impl Seq {
    /// From two-bit codes.
    pub(crate) fn new(codes: &[u8]) -> Seq {
        Seq::with_tail(codes, &[0])
    }

    /// `len` codes that `fill` writes, then what follows the closing 4, in
    /// one buffer: `buf`'s memory (an earlier sequence's, from
    /// [`Seq::into_buf`], so that contig after contig loads without fresh
    /// memory from the system each time).
    pub(crate) fn from_fn_in(mut buf: Vec<u8>, len: usize, tail: &[u8], fill: impl FnOnce(&mut [u8])) -> Seq {
        // every byte is written below: what was there is never read
        buf.resize(len + 2 + tail.len(), 0);
        buf[0] = 4;
        fill(&mut buf[1..=len]);
        buf[len + 1] = 4;
        buf[len + 2..].copy_from_slice(tail);
        Seq { buf, len: len as i32, past: Default::default(), #[cfg(test)] pasts: Default::default() }
    }

    /// From two-bit codes and what follows the closing 4.
    pub(crate) fn with_tail(codes: &[u8], tail: &[u8]) -> Seq {
        let mut buf = Vec::with_capacity(codes.len() + 2 + tail.len());
        buf.push(4);
        buf.extend_from_slice(codes);
        buf.push(4);
        buf.extend_from_slice(tail);
        Seq { buf, len: codes.len() as i32, past: Default::default(), #[cfg(test)] pasts: Default::default() }
    }

    /// Its memory, for [`Seq::from_fn_in`].
    pub(crate) fn into_buf(self) -> Vec<u8> {
        self.buf
    }

    /// Whether a read went past the closing 4 and beyond the tail since
    /// [`Seq::clear_past`]: with no tail, whether the answer depended on
    /// what FastGA's buffer holds there (FG-22, FG-24).
    pub(crate) fn read_past(&self) -> bool {
        self.past.load(std::sync::atomic::Ordering::Relaxed)
    }

    pub(crate) fn clear_past(&self) {
        self.past.store(false, std::sync::atomic::Ordering::Relaxed);
        #[cfg(test)]
        self.pasts.store(0, std::sync::atomic::Ordering::Relaxed);
    }

    /// Notes a read past the closing 4 that found no tail.
    #[inline]
    fn went_past(&self) {
        self.past.store(true, std::sync::atomic::Ordering::Relaxed);
        CALL_PAST.with(|p| p.set(true));
        #[cfg(test)]
        self.pasts.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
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
                    self.went_past();
                }
                4
            }
        }
    }

    /// Notes a read of 4 at `i` if `at` would: outside the buffer, past the
    /// closing 4. The waves' inner loops read with [`base`] and call this
    /// only when they find a 4.
    #[inline]
    fn note_four(&self, i: i32) {
        if (i + 1) as usize >= self.buf.len() && i > self.len {
            self.went_past();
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

/// Base `i` of a [`Seq`]'s buffer `buf`, as [`Seq::at`] but without noting
/// reads past it ([`Seq::note_four`] does, when this gives 4).
#[inline(always)]
fn base(buf: &[u8], i: i32) -> u8 {
    match buf.get((i + 1) as usize) {
        Some(&c) => c,
        None => 4,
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

/// The diagonals of a wave by diagonal number, in align.c's arrays: each
/// one's furthest point (`V`), its last 60 columns (`T`; their matches,
/// `M`, are counted from it: [`PATH_M`]), its chain of trace points (`HA`)
/// and its next trace point on A (`NA`).
#[derive(Default)]
struct Band {
    base: i32,
    v: Vec<i32>,
    ha: Vec<i32>,
    na: Vec<i32>,
    t: Vec<u64>,
}

/// Diagonals the band keeps beyond a wave's top sentinel, so that the AVX2
/// loop reads whole vectors (both loops ask for them, so that the band
/// grows the same way whichever runs).
const MARGIN: i32 = 8;

/// `old` (from diagonal `old_base`) in `len` places from `base`, 0 where it
/// had nothing.
fn moved<T: Copy + Default>(old: &[T], old_base: i32, base: i32, len: usize) -> Vec<T> {
    let mut d = vec![T::default(); len];
    let (from, to) = (old_base.max(base), (old_base + old.len() as i32).min(base + len as i32));
    if from < to {
        d[(from - base) as usize..(to - base) as usize].copy_from_slice(&old[(from - old_base) as usize..(to - old_base) as usize]);
    }
    d
}

impl Band {
    /// Makes diagonals `lo..=hi` addressable, keeping what is there.
    fn ensure(&mut self, lo: i32, hi: i32) {
        let n = self.v.len();
        if lo >= self.base && hi < self.base + n as i32 {
            return;
        }
        let want = (hi - lo + 1) as usize;
        // re-centre in place if it fits in half, else grow
        let len = if 2 * want <= n { n } else { (2 * want).max(2 * n).max(1024) };
        let base = lo - ((len - want) / 2) as i32;
        if len > n && n > 0 {
            census(Branch::BandGrown);
        }
        self.v = moved(&self.v, self.base, base, len);
        self.ha = moved(&self.ha, self.base, base, len);
        self.na = moved(&self.na, self.base, base, len);
        self.t = moved(&self.t, self.base, base, len);
        self.base = base;
    }

    /// Diagonal `k`'s place.
    #[inline]
    fn ix(&self, k: i32) -> usize {
        (k - self.base) as usize
    }

    /// Diagonal `k`'s furthest point.
    #[inline]
    fn v(&self, k: i32) -> i32 {
        self.v[self.ix(k)]
    }

    #[inline]
    fn set_v(&mut self, k: i32, v: i32) {
        let i = self.ix(k);
        self.v[i] = v;
    }

    /// A diagonal of the first wave, with an empty history.
    fn start(&mut self, k: i32, v: i32, ha: i32, na: i32) {
        let i = self.ix(k);
        (self.v[i], self.t[i], self.ha[i], self.na[i]) = (v, PATH_INT, ha, na);
    }

    /// Diagonal `k` added to the band: its next trace point its neighbour
    /// `from`'s, and no point yet (`v`).
    fn add(&mut self, k: i32, from: i32, v: i32) {
        let (i, j) = (self.ix(k), self.ix(from));
        self.na[i] = self.na[j];
        self.v[i] = v;
    }
}

/// The next wave, before it goes into the band (the scalar loop's; the
/// AVX2 loop writes the band in place).
#[derive(Default)]
struct Lanes {
    v: Vec<i32>,
    ha: Vec<i32>,
    na: Vec<i32>,
    t: Vec<u64>,
}

impl Lanes {
    /// Room for `n` diagonals.
    fn room(&mut self, n: usize) {
        if self.v.len() < n {
            self.v.resize(n, 0);
            self.ha.resize(n, 0);
            self.na.resize(n, 0);
            self.t.resize(n, 0);
        }
    }

    /// Its diagonals `1..top` into the band's from place `i0 + 1`.
    fn store(&self, band: &mut Band, i0: usize, top: usize) {
        band.v[i0 + 1..i0 + top].copy_from_slice(&self.v[1..top]);
        band.ha[i0 + 1..i0 + top].copy_from_slice(&self.ha[1..top]);
        band.na[i0 + 1..i0 + top].copy_from_slice(&self.na[1..top]);
        band.t[i0 + 1..i0 + top].copy_from_slice(&self.t[1..top]);
    }
}

/// Which way a wave runs: forward (diagonals in descending order, runs of
/// matches up the sequences) or in reverse.
trait Way {
    const FORWARD: bool;
}
struct Forward;
struct Reverse;
impl Way for Forward {
    const FORWARD: bool = true;
}
impl Way for Reverse {
    const FORWARD: bool = false;
}

/// Working storage, kept between alignments (`Work_Data`).
#[derive(Default)]
pub(crate) struct Work {
    band: Band,
    cells: Vec<Pebble>,
    lanes: Lanes,
}

/// What a wave carries from diagonal to diagonal in align.c's order: the
/// best point so far, the last that held enough matches (`lasta`) and the
/// last trim point, whether to go on, and the ends of A and B reached.
struct Run {
    besta: i32,
    besty: i32,
    lasta: i32,
    trima: i32,
    trimy: i32,
    trimd: i32,
    trimha: i32,
    more: bool,
    aclip: i32,
    bclip: i32,
}

#[cfg(test)]
thread_local! {
    /// Set, this thread's waves take the scalar loop.
    pub(crate) static SCALAR: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the waves run eight diagonals at a time ([`avx2`]): where the
/// CPU has AVX2 and popcnt, unless `MMAT_SCALAR` is set.
fn simd() -> bool {
    #[cfg(test)]
    if SCALAR.with(|s| s.get()) {
        return false;
    }
    #[cfg(target_arch = "x86_64")]
    {
        use std::sync::atomic::{AtomicU8, Ordering::Relaxed};
        static FOUND: AtomicU8 = AtomicU8::new(0);
        match FOUND.load(Relaxed) {
            0 => {
                let yes = std::is_x86_feature_detected!("avx2")
                    && std::is_x86_feature_detected!("popcnt")
                    && std::env::var_os("MMAT_SCALAR").is_none();
                FOUND.store(1 + yes as u8, Relaxed);
                yes
            }
            f => f == 2,
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    false
}

impl Work {
    /// One wave over diagonals `low..=hgh`, the sentinels at `low - 1` and
    /// `hgh + 1` set, as align.c's loop runs it; `run` carries what that
    /// loop carries from diagonal to diagonal.
    #[allow(clippy::too_many_arguments)]
    fn wave<W: Way>(&mut self, spec: &Spec, a: &Seq, b: &Seq, low: i32, hgh: i32, dif: i32, run: &mut Run) {
        if simd() {
            // SAFETY: simd() found AVX2 and popcnt
            #[cfg(target_arch = "x86_64")]
            unsafe {
                avx2::wave::<W>(self, spec, a, b, low, hgh, dif, run)
            };
        } else {
            scalar::<W>(self, spec, a, b, low, hgh, dif, run);
        }
    }

    fn cell(&mut self, ptr: i32, diag: i32, diff: i32, mark: i32) -> i32 {
        push_cell(&mut self.cells, ptr, diag, diff, mark)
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

/// A trace point added to `cells`, and its index.
#[inline]
fn push_cell(cells: &mut Vec<Pebble>, ptr: i32, diag: i32, diff: i32, mark: i32) -> i32 {
    cells.push(Pebble { ptr, diag, diff, mark });
    cells.len() as i32 - 1
}

/// One wave over diagonals `low..=hgh` a diagonal at a time, as align.c
/// runs it: each from the previous wave's points (the band's), the new ones
/// into `lanes`, then the band.
#[allow(clippy::too_many_arguments)]
fn scalar<W: Way>(w: &mut Work, spec: &Spec, a: &Seq, b: &Seq, low: i32, hgh: i32, dif: i32, run: &mut Run) {
    let ts = TRACE_SPACE;
    let Work { band, cells, lanes } = w;
    // diagonals low - 1 ..= hgh + 1, as [0..=top]
    let i0 = band.ix(low - 1);
    let top = (hgh - low + 2) as usize;
    lanes.room(top + 1);
    let (v, h, t, nas) = (&band.v[i0..=i0 + top], &band.ha[i0..=i0 + top], &band.t[i0..=i0 + top], &band.na[i0..=i0 + top]);
    let (ov, oh, ot, ona) = (&mut lanes.v[..=top], &mut lanes.ha[..=top], &mut lanes.t[..=top], &mut lanes.na[..=top]);
    let (abuf, bbuf) = (&a.buf[..], &b.buf[..]);
    for n in 1..top {
        let j = if W::FORWARD { top - n } else { n };
        let k = low - 1 + j as i32;
        let (am, ac, ap) = (v[j - 1], v[j], v[j + 1]);
        // the point it goes on from: its own, or a neighbour's
        let (c, bv, mut ha) = if W::FORWARD {
            if ac < am {
                if am < ap { (ap + 1, t[j + 1], h[j + 1]) } else { (am + 1, t[j - 1], h[j - 1]) }
            } else if ac < ap {
                (ap + 1, t[j + 1], h[j + 1])
            } else {
                (ac + 2, t[j], h[j])
            }
        } else if ac > ap {
            if ap > am { (am - 1, t[j - 1], h[j - 1]) } else { (ap - 1, t[j + 1], h[j + 1]) }
        } else if ac > am {
            (am - 1, t[j - 1], h[j - 1])
        } else {
            (ac - 2, t[j], h[j])
        };
        let mut bv = bv << 1;

        let mut y = (c - k) >> 1;
        loop {
            let yb = if W::FORWARD { y } else { y - 1 };
            let c = base(bbuf, yb);
            if c == 4 {
                b.note_four(yb);
                run.more = false;
                if W::FORWARD && run.bclip < k || !W::FORWARD && run.bclip > k {
                    run.bclip = k;
                }
                break;
            }
            let e = base(abuf, yb + k);
            if c != e {
                if e == 4 {
                    a.note_four(yb + k);
                    run.more = false;
                    run.aclip = k;
                }
                break;
            }
            y += if W::FORWARD { 1 } else { -1 };
            bv = (bv << 1) | 1;
        }
        let c = (y << 1) + k;

        let mut na = nas[j];
        if W::FORWARD {
            while y + k >= na {
                if cells[ha as usize].mark < na {
                    ha = push_cell(cells, ha, k, dif, na);
                }
                na += ts;
            }
        } else {
            while y + k <= na {
                if cells[ha as usize].mark > na {
                    ha = push_cell(cells, ha, k, dif, na);
                }
                na -= ts;
            }
        }

        if if W::FORWARD { c > run.besta } else { c < run.besta } {
            run.besta = c;
            run.besty = y;
            if (bv & PATH_M).count_ones() as i32 >= spec.ave_path {
                run.lasta = c;
                if trims(spec, bv) {
                    (run.trima, run.trimy, run.trimd, run.trimha) = (c, y, dif, ha);
                }
            }
        }
        (ov[j], oh[j], ot[j], ona[j]) = (c, ha, bv, na);
    }
    lanes.store(band, i0, top);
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
        w.band.start(k, c, ha, na);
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
        w.band.ensure(low - 1, hgh + 1 + MARGIN);
        if low >= minp {
            w.band.add(low, low + 1, -1);
        } else {
            low += 1;
            census(Branch::Border);
        }
        if hgh <= maxp {
            w.band.add(hgh, hgh - 1, -1);
        } else {
            hgh -= 1;
            census(Branch::Border);
        }
        dif += 1;

        w.band.set_v(hgh + 1, -1);
        w.band.set_v(low - 1, -1);
        let mut run = Run { besta, besty, lasta, trima, trimy, trimd, trimha, more, aclip, bclip };
        w.wave::<Forward>(spec, a, b, low, hgh, dif, &mut run);
        Run { besta, besty, lasta, trima, trimy, trimd, trimha, more, aclip, bclip } = run;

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
            if w.band.v(hgh) < n {
                hgh -= 1;
            } else {
                while w.band.v(low) < n {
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
        w.band.start(k, c, ha, na);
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
        w.band.ensure(low - 1, hgh + 1 + MARGIN);
        if low >= minp {
            w.band.add(low, low + 1, i32::MAX);
        } else {
            low += 1;
            census(Branch::Border);
        }
        if hgh <= maxp {
            w.band.add(hgh, hgh - 1, i32::MAX);
        } else {
            hgh -= 1;
            census(Branch::Border);
        }
        dif += 1;

        w.band.set_v(hgh + 1, i32::MAX);
        w.band.set_v(low - 1, i32::MAX);
        let mut run = Run { besta, besty, lasta, trima, trimy, trimd, trimha, more, aclip, bclip };
        w.wave::<Reverse>(spec, a, b, low, hgh, dif, &mut run);
        Run { besta, besty, lasta, trima, trimy, trimd, trimha, more, aclip, bclip } = run;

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
            if w.band.v(hgh) > n {
                hgh -= 1;
            } else {
                while w.band.v(low) > n {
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
    /// align.c's cases through the scalar loop, where the AVX2 one runs by
    /// default.
    #[test]
    fn matches_fastga_scalar() {
        SCALAR.with(|s| s.set(true));
        let r = check(&data("fastga_wave.fa.gz"), &data("fastga_wave.tsv"), &HashSet::new());
        SCALAR.with(|s| s.set(false));
        assert!(r.cases >= 200, "{}", r.line());
    }

    /// The AVX2 waves' answers are the scalar loop's (the path, and whether
    /// a read went past either sequence's end) on seeded random cases:
    /// homologues at 0 to 40% substitutions and up to 6% indels with flanks,
    /// unrelated pairs, sequences of 1 to 60 bases, tubes up to 100
    /// diagonals either side of a true column or anywhere, starts at the
    /// ends, both strands, and buffer tails of 0s, of codes 0 to 4, or none;
    /// and tubes at or past the ends (FG-24), whose reads run into tails
    /// that share a stretch along a diagonal, or past the buffers.
    #[test]
    fn simd_matches_scalar() {
        if !simd() {
            return;
        }
        use crate::genome::tests::Rng;
        let mut r = Rng::new(17);
        // each kernel's working storage, kept from case to case as a
        // thread keeps it: the bands must stay equal throughout, past the
        // waves too
        let (mut wv, mut ws) = (Work::default(), Work::default());
        let rand = |r: &mut Rng, n: usize| (0..n).map(|_| r.below(4) as u8).collect::<Vec<u8>>();
        let pick = |r: &mut Rng, xs: &[i32]| xs[r.below(xs.len() as u64) as usize];
        let (mut n, mut tried, mut pasts) = (0, 0, 0);
        while n < 5000 {
            tried += 1;
            let len = if r.below(5) == 0 { 1 + r.below(60) } else { 50 + r.below(3000) } as usize;
            let core = rand(&mut r, len);
            let sub = pick(&mut r, &[0, 1, 3, 5, 10, 15, 20, 30, 40]) as u64;
            let ind = pick(&mut r, &[0, 0, 2, 5, 10, 30, 60]) as u64;
            let (mut copy, mut cols) = (Vec::new(), Vec::new());
            let mut i = 0;
            while i < core.len() {
                let x = r.below(1000);
                if x < ind / 2 {
                    let k = 1 + r.below(6) as usize;
                    copy.extend(rand(&mut r, k));
                } else if x < ind {
                    i += 1 + r.below(6) as usize;
                } else {
                    let c = if r.below(100) < sub { (core[i] + 1 + r.below(3) as u8) % 4 } else { core[i] };
                    cols.push((i, copy.len()));
                    copy.push(c);
                    i += 1;
                }
            }
            if r.below(10) == 0 {
                copy = rand(&mut r, copy.len());
            }
            let flank = |r: &mut Rng| if r.below(4) == 0 { 0 } else { 1 + r.below(500) as usize };
            let (fa1, fa2, fb1, fb2) = (flank(&mut r), flank(&mut r), flank(&mut r), flank(&mut r));
            let a = [rand(&mut r, fa1), core, rand(&mut r, fa2)].concat();
            let b = [rand(&mut r, fb1), copy, rand(&mut r, fb2)].concat();
            let (alen, blen) = (a.len() as i32, b.len() as i32);
            let (x0, y0) = match r.below(10) {
                0 => (r.below(a.len() as u64 + 1) as i32, r.below(b.len() as u64 + 1) as i32),
                1 => (alen, blen),
                2 => (0, 0),
                _ if !cols.is_empty() => {
                    let (i, j) = cols[r.below(cols.len() as u64) as usize];
                    ((i + fa1) as i32, (j + fb1) as i32)
                }
                _ => continue,
            };
            let widths = [0, 0, 1, 2, 5, 10, 20, 31, 63, 100];
            let beyond = r.below(7) == 0;
            let (anti, mut low, mut hgh);
            if beyond {
                anti = alen + blen + pick(&mut r, &[-6, -2, 0, 1, 3, 10, 40]);
                let d0 = alen - blen + pick(&mut r, &[-20, -3, 0, 2, 15]);
                (low, hgh) = (d0 - pick(&mut r, &widths[..7]), d0 + pick(&mut r, &widths[..7]));
                if anti < 0 || (anti - low) >> 1 < 0 {
                    continue;
                }
            } else {
                anti = x0 + y0 + pick(&mut r, &[0, 0, 0, 1, -1, 2, -3]);
                (low, hgh) = (x0 - y0 - pick(&mut r, &widths), x0 - y0 + pick(&mut r, &widths));
                let ok = |k: i32| (anti - k) >> 1 <= blen && 0 <= ((anti - k) >> 1) + k && ((anti - k) >> 1) + k <= alen;
                while low <= hgh && !ok(low) {
                    low += 1;
                }
                while hgh >= low && (anti - hgh) >> 1 >= 0 && !ok(hgh) {
                    hgh -= 1;
                }
                if low > hgh || anti < 0 || (anti - low) >> 1 < 0 || (low..=hgh).any(|k| (anti - k) >> 1 >= 0 && !ok(k)) {
                    continue;
                }
            }
            let (lbord, hbord) = match r.below(4) {
                0 => (r.below(50) as i32, r.below(50) as i32),
                _ => (-1, -1),
            };
            let tail = |r: &mut Rng| match r.below(3) {
                0 => vec![0],
                1 => (0..1 + r.below(300)).map(|_| r.below(5) as u8).collect(),
                _ => Vec::new(),
            };
            let (ta, tb) = if beyond && r.below(3) != 0 {
                // a stretch both tails hold along some diagonal, with
                // substitutions in B's, so that runs stop and go on wave
                // after wave until one buffer ends
                let n = 200 + r.below(300) as usize;
                let s = rand(&mut r, n);
                let mut tb = s.clone();
                for c in tb.iter_mut() {
                    if r.below(100) < 5 {
                        *c = (*c + 1) % 4;
                    }
                }
                let o = r.below(40) as usize;
                let mut ta = s[o..].to_vec();
                let extra = r.below(60) as usize;
                match r.below(3) {
                    0 => tb.extend(rand(&mut r, extra)),
                    1 => ta.extend(rand(&mut r, extra)),
                    _ => {}
                }
                (ta, tb)
            } else if beyond {
                (Vec::new(), Vec::new())
            } else {
                (tail(&mut r), tail(&mut r))
            };
            let acomp = r.below(2) == 1;
            let mut sa = Seq::with_tail(&a, &ta);
            if acomp {
                sa.complement();
            }
            let sb = Seq::with_tail(&b, &tb);
            let freq = [0.2, 0.3, 0.3, 0.2];
            let spec = Spec::new(pick(&mut r, &[70, 80, 85]) as f64 / 100.0, freq);
            let go = |w: &mut Work, scalar: bool| {
                SCALAR.with(|s| s.set(scalar));
                sa.clear_past();
                sb.clear_past();
                CENSUS.with(|c| *c.borrow_mut() = [0; BRANCHES]);
                let p = local_alignment(w, &spec, &sa, &sb, acomp, low, hgh, anti, lbord, hbord);
                SCALAR.with(|s| s.set(false));
                (
                    p,
                    sa.read_past(),
                    sb.read_past(),
                    sa.pasts.load(std::sync::atomic::Ordering::Relaxed),
                    sb.pasts.load(std::sync::atomic::Ordering::Relaxed),
                    CENSUS.with(|c| *c.borrow()),
                )
            };
            let (v, s) = (go(&mut wv, false), go(&mut ws, true));
            pasts += (v.1 || v.2) as usize;
            assert_eq!(v, s, "case {n}: A {alen} B {blen} tube {low}..={hgh} on {anti}, borders {lbord} {hbord}, acomp {acomp}");
            let (x, y) = (&wv.band, &ws.band);
            assert!(x.base == y.base && x.v == y.v && x.ha == y.ha && x.na == y.na && x.t == y.t, "case {n}: the bands differ");
            n += 1;
        }
        assert!(tried < 4 * n, "{tried} tries for {n} cases");
        assert!(pasts > 50, "{pasts} cases read past an end");
    }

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
