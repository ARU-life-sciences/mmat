// The waves over a coordinate type `C` (positions, diagonals and anti-
// diagonals), included by wave.rs twice: `narrow` (i32, with the AVX2 loop)
// and `wide` (i64). Each module also gives `fast`, the AVX2 loop or none.

use std::collections::VecDeque;

/// Trace points every this many bases of A (FastGA's `trace_space`).
const TS: C = TRACE_SPACE as C;
/// A side of the path shorter than this (in anti-diagonals) is run again
/// from the other side's end (`DUB_TRIM`).
const DUB_TRIM: C = 45;
/// A wave stops this far past its last trim point (`TRIM_MLAG`).
const TRIM_MLAG: C = 250;
/// Diagonals this far behind the best are dropped (`WAVE_LAG`).
const WAVE_LAG: C = 70;

/// A sequence's length.
#[inline(always)]
fn len(s: &Seq) -> C {
    s.len() as C
}

/// A trace point (`Pebble`): the previous one in its chain, its diagonal,
/// the differences when it was passed, and its A position.
#[derive(Clone, Copy, Debug)]
pub(super) struct Pebble {
    pub(super) ptr: C,
    pub(super) diag: C,
    pub(super) diff: C,
    pub(super) mark: C,
}

/// The diagonals of a wave by diagonal number, in align.c's arrays: each
/// one's furthest point (`V`), its last 60 columns (`T`; their matches,
/// `M`, are counted from it: [`PATH_M`]), its chain of trace points (`HA`)
/// and its next trace point on A (`NA`).
#[derive(Default)]
pub(super) struct Band {
    pub(super) base: C,
    pub(super) v: Vec<C>,
    pub(super) ha: Vec<C>,
    pub(super) na: Vec<C>,
    pub(super) t: Vec<u64>,
}

/// Diagonals the band keeps beyond a wave's top sentinel, so that the AVX2
/// loop reads whole vectors (both loops ask for them, so that the band
/// grows the same way whichever runs).
const MARGIN: C = 8;

/// `old` (from diagonal `old_base`) in `len` places from `base`, 0 where it
/// had nothing.
fn moved<T: Copy + Default>(old: &[T], old_base: C, base: C, len: usize) -> Vec<T> {
    let mut d = vec![T::default(); len];
    let (from, to) = (old_base.max(base), (old_base + old.len() as C).min(base + len as C));
    if from < to {
        d[(from - base) as usize..(to - base) as usize].copy_from_slice(&old[(from - old_base) as usize..(to - old_base) as usize]);
    }
    d
}

impl Band {
    /// Makes diagonals `lo..=hi` addressable, keeping what is there.
    fn ensure(&mut self, lo: C, hi: C) {
        let n = self.v.len();
        if lo >= self.base && hi < self.base + n as C {
            return;
        }
        let want = (hi - lo + 1) as usize;
        // re-centre in place if it fits in half, else grow
        let len = if 2 * want <= n { n } else { (2 * want).max(2 * n).max(1024) };
        let base = lo - ((len - want) / 2) as C;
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
    pub(super) fn ix(&self, k: C) -> usize {
        (k - self.base) as usize
    }

    /// Diagonal `k`'s furthest point.
    #[inline]
    fn v(&self, k: C) -> C {
        self.v[self.ix(k)]
    }

    #[inline]
    fn set_v(&mut self, k: C, v: C) {
        let i = self.ix(k);
        self.v[i] = v;
    }

    /// A diagonal of the first wave, with an empty history.
    fn start(&mut self, k: C, v: C, ha: C, na: C) {
        let i = self.ix(k);
        (self.v[i], self.t[i], self.ha[i], self.na[i]) = (v, PATH_INT, ha, na);
    }

    /// Diagonal `k` added to the band: its next trace point its neighbour
    /// `from`'s, and no point yet (`v`).
    fn add(&mut self, k: C, from: C, v: C) {
        let (i, j) = (self.ix(k), self.ix(from));
        self.na[i] = self.na[j];
        self.v[i] = v;
    }
}

/// The next wave, before it goes into the band (the scalar loop's; the
/// AVX2 loop writes the band in place).
#[derive(Default)]
pub(super) struct Lanes {
    pub(super) v: Vec<C>,
    pub(super) ha: Vec<C>,
    pub(super) na: Vec<C>,
    pub(super) t: Vec<u64>,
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

/// Working storage, kept between alignments (`Work_Data`).
#[derive(Default)]
pub(super) struct Work {
    pub(super) band: Band,
    pub(super) cells: Vec<Pebble>,
    pub(super) lanes: Lanes,
}

/// What a wave carries from diagonal to diagonal in align.c's order: the
/// best point so far, the last that held enough matches (`lasta`) and the
/// last trim point, whether to go on, and the ends of A and B reached.
pub(super) struct Run {
    pub(super) besta: C,
    pub(super) besty: C,
    pub(super) lasta: C,
    pub(super) trima: C,
    pub(super) trimy: C,
    pub(super) trimd: C,
    pub(super) trimha: C,
    pub(super) more: bool,
    pub(super) aclip: C,
    pub(super) bclip: C,
}

impl Work {
    /// One wave over diagonals `low..=hgh`, the sentinels at `low - 1` and
    /// `hgh + 1` set, as align.c's loop runs it; `run` carries what that
    /// loop carries from diagonal to diagonal.
    #[allow(clippy::too_many_arguments)]
    fn wave<W: Way>(&mut self, spec: &Spec, a: &Seq, b: &Seq, low: C, hgh: C, dif: C, run: &mut Run) {
        if !fast::<W>(self, spec, a, b, low, hgh, dif, run) {
            scalar::<W>(self, spec, a, b, low, hgh, dif, run);
        }
    }

    fn cell(&mut self, ptr: C, diag: C, diff: C, mark: C) -> C {
        push_cell(&mut self.cells, ptr, diag, diff, mark)
    }

    /// Turns the chain ending at `h` around, returning its first cell.
    fn reverse_chain(&mut self, mut h: C) -> C {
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
pub(super) fn push_cell(cells: &mut Vec<Pebble>, ptr: C, diag: C, diff: C, mark: C) -> C {
    cells.push(Pebble { ptr, diag, diff, mark });
    cells.len() as C - 1
}

/// One wave over diagonals `low..=hgh` a diagonal at a time, as align.c
/// runs it: each from the previous wave's points (the band's), the new ones
/// into `lanes`, then the band.
#[allow(clippy::too_many_arguments)]
fn scalar<W: Way>(w: &mut Work, spec: &Spec, a: &Seq, b: &Seq, low: C, hgh: C, dif: C, run: &mut Run) {
    let ts = TS;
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
        let k = low - 1 + j as C;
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
    path: &mut Path<C>,
    mind: &mut C,
    maxd: C,
    mida: C,
    minp: C,
    maxp: C,
    aoff: C,
) {
    let ts = TS;
    let (mut hgh, mut low, mut dif) = (maxd, *mind, 0);
    w.cells.clear();
    w.band.ensure(low - 1, hgh + 1);

    let mut more = true;
    let (mut aclip, mut bclip) = (C::MAX, -C::MAX);
    let (mut besta, mut trima, mut lasta) = (mida, mida, mida);
    // FastGA 1.5's start (align.c:420): A's (mida + hgh) >> 1, on the tube's
    // top diagonal or, where mida - hgh is odd, the one below; 1.2 started
    // from B's (mida - hgh) >> 1, the diagonal above, past A's end where the
    // top diagonal starts there (FG-22)
    let (mut besty, mut trimy) = (mida - ((mida + hgh) >> 1), mida - ((mida + hgh) >> 1));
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
        if besta - besty > len(a) {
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
        (aclip, bclip) = (C::MAX, -C::MAX);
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
            if besta - besty > len(a) {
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
            (aclip, bclip) = (C::MAX, -C::MAX);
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
    path: &mut Path<C>,
    mind: C,
    maxd: C,
    mida: C,
    minp: C,
    maxp: C,
    aoff: C,
) {
    // align.c reads both sequences one base back here (aseq - 1)
    let ts = TS;
    let (mut hgh, mut low, mut dif) = (maxd, mind, 0);
    w.cells.clear();
    w.band.ensure(low - 1, hgh + 1);

    let mut more = true;
    let (mut aclip, mut bclip) = (-C::MAX, C::MAX);
    let (mut besta, mut trima, mut lasta) = (mida, mida, mida);
    // FastGA 1.5's start, as the forward wave's (align.c:944)
    let (mut besty, mut trimy) = (mida - ((mida + hgh) >> 1), mida - ((mida + hgh) >> 1));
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
        (aclip, bclip) = (-C::MAX, C::MAX);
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
            w.band.add(low, low + 1, C::MAX);
        } else {
            low += 1;
            census(Branch::Border);
        }
        if hgh <= maxp {
            w.band.add(hgh, hgh - 1, C::MAX);
        } else {
            hgh -= 1;
            census(Branch::Border);
        }
        dif += 1;

        w.band.set_v(hgh + 1, C::MAX);
        w.band.set_v(low - 1, C::MAX);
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
            (aclip, bclip) = (-C::MAX, C::MAX);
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
pub(super) fn local_alignment(
    w: &mut Work,
    spec: &Spec,
    a: &Seq,
    b: &Seq,
    acomp: bool,
    mut low: C,
    mut hgh: C,
    mut anti: C,
    lbord: C,
    hbord: C,
) -> Path<C> {
    while ((anti - hgh) >> 1) < 0 {
        hgh -= 1;
    }
    let minp = if lbord < 0 { -C::MAX } else { low - lbord };
    let maxp = if hbord < 0 { C::MAX } else { hgh + hbord };
    let aoff = if acomp { len(a) % TS } else { 0 };

    let mut p = Path::<C>::default();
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
        let (alen, blen) = (len(a), len(b));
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
