//! An alignment's path through the bases, found again from its trace points
//! as FastGA 1.2's converters find it for `-pafx`, `-pafm` and `-psl`
//! (ALNtoPAF.c:166-399, ALNtoPSL.c:110-330):
//!
//! 1. Between each two trace points (every 100 bases of A), an O(np)
//!    alignment of the two stretches (`Compute_Trace_PTS`,
//!    align.c:5170-5280, with `iter_np` in its `GREEDIEST` mode,
//!    align.c:4549-4885), whose differences are allowed up to the most the
//!    trace has in one interval.
//! 2. Runs of gaps of one kind close together are moved where they leave
//!    fewer mismatches (`Gap_Improver`, align.c:5631-6040). FastGA up to
//!    1.5.1 leaves out of each box's mismatches those its extension steps
//!    over, so its differences can be a few more than the path's (FG-25 in
//!    `notes/fastga_review.md`); 1.5.2 counts them (align.c:6853, 6873,
//!    7021, 7041), and starts no snake beyond the box (6951, 7119; FG-26).
//!
//! The path is FastGA's: an entry per base facing a gap, in order, `-a` for
//! a base of B alone just before A's base `a` and `b` for a base of A alone
//! just before B's base `b` (both counted from 1). [`Realign::cigar`] walks
//! it as ALNtoPAF does.
//!
//! The sequences are read as FastGA's buffers hold them ([`Bases`]): A's
//! whole contig with a 4 on each side, B's bases of the alignment alone,
//! on its strand, with a 4 on each side. The waves can step past a 4 and
//! read on, a base or two. Past A's start lie the top bytes of malloc's
//! size field (0s); past its end, the 0s that end its last byte of 4
//! bases, then what earlier contigs left in the buffer. Around B's piece
//! lie the rest of its first and last bytes of 4 bases, on the forward
//! strand whatever the alignment's, then a 4 after it, and what earlier
//! pieces left in the buffer. What earlier contigs and pieces left depends
//! on which alignments each of FastGA's threads converted before, so mmat
//! does not follow it: a read there counts as a miss ([`Worker::misses`]),
//! and equals nothing (FG-26). On the four genome pairs 556 of 3,905,410
//! alignments read there, and all their lines are FastGA's.

use super::contig::Contig;
use super::hits::{self, Aln};
use crate::{Cigar, Genome, Op};
use std::cell::Cell;
use std::sync::{Arc, Mutex, Weak};

/// FastGA's trace spacing on A (`TSPACE`).
const TSPACE: i64 = 100;
/// Gap runs this far apart are not put in one box (`LONG_SNAKE`).
const LONG_SNAKE: i64 = 50;
/// Room on each side of `iter_np`'s rows, where FastGA's would run into
/// the memory around them.
const MARGIN: usize = 512;
/// What a read outside what FastGA's buffers are known to hold gives: it
/// equals no base and no 4.
const OUTSIDE: u8 = 0xff;
/// A's positions -5 to -1 as FastGA's buffer has them.
const A_FRONT: [u8; 5] = [0, 0, 0, 0, 4];

/// A sequence as one of FastGA's buffers holds it, read at signed
/// positions; a read where mmat does not know what the buffer holds
/// counts in `miss`.
#[derive(Clone, Copy)]
pub(crate) struct Bases<'s> {
    v: &'s [u8],
    /// the index in `v` of position 0
    zero: isize,
    miss: &'s Cell<u32>,
}

impl<'s> Bases<'s> {
    /// The bases in `v`, position 0 at index `zero`; `OUTSIDE` in `v` is
    /// not known.
    pub(crate) fn new(v: &'s [u8], zero: isize, miss: &'s Cell<u32>) -> Bases<'s> {
        Bases { v, zero, miss }
    }

    #[inline(always)]
    fn at(&self, i: i64) -> u8 {
        match self.v.get((self.zero + i as isize) as usize) {
            Some(&x) if x != OUTSIDE => x,
            _ => {
                self.miss.set(self.miss.get() + 1);
                OUTSIDE
            }
        }
    }
}

/// A contig as ALNtoPAF loads A (`Get_Contig`): from position -5 to the
/// end of its last byte of 4 bases; position 0 is at [`A_ZERO`].
pub(crate) fn a_contig(g: &Genome, c: Contig) -> Vec<u8> {
    let len = c.len as usize;
    let mut v = Vec::with_capacity(len + 10);
    v.extend_from_slice(&A_FRONT);
    g.codes(c.seq as usize, c.start, c.start + c.len, &mut v);
    v.push(4);
    // Uncompress_Read decodes whole bytes: 0s to the end of the last
    while v.len() < A_FRONT.len() + len.div_ceil(4) * 4 {
        v.push(0);
    }
    v
}

/// Index of A's position 0 in [`a_contig`]'s bases.
pub(crate) const A_ZERO: isize = A_FRONT.len() as isize;

/// Bases on each side of an alignment that [`a_piece`] loads too.
const A_PAD: i64 = 1000;

/// A's bases `abpos..aepos`, with [`A_PAD`] on each side, as [`a_contig`]
/// has them (its front at the contig's start, its closing 4 and 0s at the
/// end), into `v`; the index of position 0. A read outside them is a miss.
fn a_piece(g: &Genome, c: Contig, abpos: i64, aepos: i64, v: &mut Vec<u8>) -> isize {
    let len = c.len as i64;
    let (lo, hi) = ((abpos - A_PAD).max(0), (aepos + A_PAD).min(len));
    v.clear();
    let zero = if lo == 0 {
        v.extend_from_slice(&A_FRONT);
        A_ZERO
    } else {
        -lo as isize
    };
    g.codes(c.seq as usize, c.start + lo as u64, c.start + hi as u64, v);
    if hi == len {
        v.push(4);
        while (v.len() as isize) < zero + (c.len.div_ceil(4) * 4) as isize {
            v.push(0);
        }
    }
    zero
}

/// B's bases `bbpos..bepos` as ALNtoPAF loads them into `v`, and the index
/// of position 0. `Get_Contig_Piece` decodes the bytes of 4 bases that
/// hold the piece, forward bases `bmin..bmax`, from the start of the first
/// (`bmin / 4 * 4`) to the end of the last, and a 4 after them; puts a 4
/// on each side of the piece; and on the reverse strand (where B's
/// positions are on the contig's reverse complement) `Complement_Seq` turns
/// the piece alone round.
pub(crate) fn b_piece(g: &Genome, c: Contig, comp: bool, bbpos: i64, bepos: i64, v: &mut Vec<u8>) -> isize {
    let (bb, be) = (bbpos as u64, bepos as u64);
    let (bmin, bmax) = if comp { (c.len - be, c.len - bb) } else { (bb, be) };
    let (first, last) = (bmin / 4 * 4, bmax.div_ceil(4) * 4);
    v.clear();
    // what is before the buffer: unknown, or the 4 of the piece
    v.push(OUTSIDE);
    // forward bases from the first byte's start, 0s past the contig
    let real = last.min(c.len);
    g.codes(c.seq as usize, c.start + first, c.start + real.max(first), v);
    v.resize(1 + (last - first) as usize, 0);
    v.push(4);
    let p = 1 + (bmin - first) as usize;
    let n = (bmax - bmin) as usize;
    if comp {
        v[p..p + n].reverse();
        for x in &mut v[p..p + n] {
            *x = 3 - *x;
        }
    }
    v[p - 1] = 4;
    v[p + n] = 4;
    p as isize - bbpos as isize
}

/// Why a path could not be found: FastGA prints an error and goes on with
/// what its buffers hold, so its line for the alignment is not to be had.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Fail {
    /// a trace point beyond a contig's end (`TP_Error`)
    Bounds,
    /// more differences between two trace points than the trace allows
    /// (`TP_Align`)
    Align,
    /// a walk of the path went backwards
    Walk,
}

impl std::fmt::Display for Fail {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Fail::Bounds => "a trace point is out of bounds",
            Fail::Align => "the bases between two trace points do not align within the trace's differences",
            Fail::Walk => "the path goes backwards",
        })
    }
}

/// The memory the search for paths reuses from one alignment to the next
/// (FastGA's `Work_Data`).
#[derive(Default)]
pub(crate) struct Realign {
    /// `iter_np`'s waves: its rows of furthest points, then of directions
    vector: Vec<i64>,
    /// the path
    pub path: Vec<i64>,
    /// `Gap_Improver`'s furthest points and directions
    f: Vec<i64>,
    h: Vec<i64>,
}

/// An alignment's ends, on A and on B's strand.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Ends {
    pub abpos: i64,
    pub aepos: i64,
    pub bbpos: i64,
    pub bepos: i64,
}

impl Realign {
    /// The path of the alignment with ends `e` and FastGA's trace (byte
    /// pairs: differences and B bases per interval), between contigs of
    /// `alen` and `blen` bases, into [`Realign::path`]; returns its
    /// differences.
    /// `v152`: FastGA 1.5.2's `Gap_Improver`, not 1.5.1's.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn find(&mut self, a: Bases, alen: i64, b: Bases, blen: i64, e: Ends, trace: &[u16], v152: bool) -> Result<i64, Fail> {
        let d = self.trace_pts(a, alen, b, blen, e, trace)?;
        Ok(d + self.gap_improver(a, alen, b, blen, e, v152))
    }

    /// `Compute_Trace_PTS`: the path between each two trace points.
    fn trace_pts(&mut self, a: Bases, alen: i64, b: Bases, blen: i64, e: Ends, points: &[u16]) -> Result<i64, Fail> {
        let tlen = points.len();
        let (mut nmax, mut dmax) = (0i64, 0i64);
        let mut i = 1;
        while i < tlen {
            dmax = dmax.max(points[i - 1] as i64);
            nmax = nmax.max(points[i] as i64);
            i += 2;
        }
        if tlen <= 1 {
            nmax = e.bepos - e.bbpos;
        }
        if dmax & 1 != 0 {
            dmax += 1;
        }
        let need = 2 * MARGIN + 2 * (dmax as usize + 3) * (TSPACE + nmax + 3) as usize;
        if self.vector.len() < need {
            self.vector.resize(need, 0);
        }
        self.path.clear();
        let mut diffs = 0;
        let (mut ab, mut bb) = (e.abpos, e.bbpos);
        let mut ae = (ab / TSPACE) * TSPACE;
        let mut i = 1;
        while i + 2 < tlen {
            ae += TSPACE;
            let be = bb + points[i] as i64;
            if ae > alen || be > blen {
                return Err(Fail::Bounds);
            }
            diffs += self.iter_np(a, ab, ae - ab, b, bb, be - bb, dmax, nmax).ok_or(Fail::Align)?;
            ab = ae;
            bb = be;
            i += 2;
        }
        let (ae, be) = (e.aepos, e.bepos);
        if ae > alen || be > blen {
            return Err(Fail::Bounds);
        }
        diffs += self.iter_np(a, ab, ae - ab, b, bb, be - bb, dmax, nmax).ok_or(Fail::Align)?;
        Ok(diffs)
    }

    /// `iter_np`, `GREEDIEST`: the alignment of A's `a0..a0+m` with B's
    /// `b0..b0+n` with at most `dmax` waves, its gaps added to the path;
    /// its differences.
    #[allow(clippy::too_many_arguments)]
    fn iter_np(&mut self, a: Bases, a0: i64, m: i64, b: Bases, b0: i64, n: i64, dmax: i64, nmax: i64) -> Option<i64> {
        // align.c's rows of TSPACE + nmax + 3 ints each, diagonal 0 at
        // nmax + 1: PVF[-2..=dmax], then PHF[-2..=dmax], end to end
        let s = (TSPACE + nmax + 3) as isize;
        let base = MARGIN as isize + (nmax + 1) as isize;
        let pvf = |d: i64| base + (d + 2) as isize * s;
        let phf = |d: i64| base + (dmax + 3 + d + 2) as isize * s;
        let v = &mut self.vector;
        let ix = |r: isize, k: i64| (r + k as isize) as usize;

        let del = m - n;
        let (mut low, mut hgh) = if del >= 0 { (0, del) } else { (del, 0) };
        let (posl, posh) = (-dmax, dmax);
        let (f1, f0) = (pvf(-2), pvf(-1));
        for k in low - 1..=hgh + 1 {
            v[ix(f1, k)] = -2;
            v[ix(f0, k)] = -2;
        }
        v[ix(f0, 0)] = -1;
        low += 1;
        hgh -= 1;

        // FS_MOVE: the furthest point on diagonal k from those before it,
        // its direction, then the snake from it
        let fs_move = |v: &mut Vec<i64>, f1: isize, f0: isize, hf: isize, k: i64, am: i64, ap: i64, mdir: i64, pdir: i64| {
            let ac = v[ix(f1, k)] + 1;
            let mut j;
            if ac < am {
                if ap < am {
                    v[ix(hf, k)] = mdir;
                    j = am;
                } else {
                    v[ix(hf, k)] = pdir;
                    j = ap;
                }
            } else if ap < ac {
                v[ix(hf, k)] = 0;
                j = ac;
            } else {
                v[ix(hf, k)] = pdir;
                j = ap;
            }
            let lim = n.min(m - k);
            while j < lim && b.at(b0 + j) == a.at(a0 + k + j) {
                j += 1;
            }
            v[ix(f0, k)] = j;
            j
        };

        let mut d = 0;
        loop {
            if d > dmax {
                return None;
            }
            let (f2, f1, f0, hf) = (pvf(d - 2), pvf(d - 1), pvf(d), phf(d));
            if d & 1 == 0 {
                if low > posl {
                    low -= 1;
                }
                if hgh < posh {
                    hgh += 1;
                }
            }
            v[ix(f0, hgh + 1)] = -2;
            v[ix(f0, low - 1)] = -2;

            let mut j = -2;
            let mut k = hgh;
            while k > del {
                let am = v[ix(f2, k - 1)];
                j = fs_move(v, f1, f0, hf, k, am, j + 1, -1, 4);
                k -= 1;
            }
            j = -2;
            let mut k = low;
            while k < del {
                let ap = v[ix(f2, k + 1)] + 1;
                j = fs_move(v, f1, f0, hf, k, j, ap, 2, 1);
                k += 1;
            }
            let ap = v[ix(f0, del + 1)] + 1;
            fs_move(v, f1, f0, hf, del, j, ap, 2, 4);

            if v[ix(f0, del)] >= n {
                break;
            }
            d += 1;
        }

        // back from the end to (0, 0), turning each direction round, then
        // forward, an entry per gap
        let ap = -a0 - 1;
        let bp = b0 + 1;
        v[ix(phf(0), 0)] = 3;
        let mut k = del;
        let mut e = v[ix(phf(d), k)];
        v[ix(phf(d), k)] = 3;
        while e != 3 {
            let mut h = k + e;
            if e > 1 {
                h -= 3;
            } else if e == 0 {
                d -= 1;
            } else {
                d -= 2;
            }
            let x = v[ix(phf(d), h)];
            v[ix(phf(d), h)] = e;
            e = x;
            k = h;
        }
        k = 0;
        d = 0;
        e = v[ix(phf(d), k)];
        while e != 3 {
            let mut h = k - e;
            let c = v[ix(pvf(d), k)];
            if e > 1 {
                h += 3;
            } else if e == 0 {
                d += 1;
            } else {
                d += 2;
            }
            if h > k {
                self.path.push(bp + c);
            } else if h < k {
                self.path.push(ap - (c + k));
            }
            k = h;
            e = v[ix(phf(d), h)];
        }
        Some(d + del.abs())
    }

    /// `Gap_Improver`: each run of gaps of one kind, with others of the same
    /// kind less than 50 bases on, is a box, realigned to the fewest gaps
    /// and mismatches; returns the change in differences. `v152`: as FastGA
    /// 1.5.2 does it, counting the mismatches each box's extension steps
    /// over and starting no snake past the box's end.
    fn gap_improver(&mut self, a: Bases, alen: i64, b: Bases, blen: i64, e: Ends, v152: bool) -> i64 {
        // align.c reads both from 1
        let a1 = |i: i64| a.at(i - 1);
        let b1 = |i: i64| b.at(i - 1);
        let snake = |ai: i64, bi: i64| {
            let mut i = 0;
            loop {
                let x = a1(ai + i);
                if x == 4 || x != b1(bi + i) {
                    return i;
                }
                i += 1;
            }
        };
        let rsnake = |ai: i64, bi: i64| {
            let mut i = 0;
            loop {
                let x = a1(ai - i - 1);
                if x == 4 || x != b1(bi - i - 1) {
                    return i;
                }
                i += 1;
            }
        };
        let hamming = |ai: i64, bi: i64, n: i64| {
            let mut h = 0;
            for i in 0..n {
                let x = a1(ai + i);
                if x == 4 {
                    break;
                }
                let y = b1(bi + i);
                if x != y {
                    if y == 4 {
                        break;
                    }
                    h += 1;
                }
            }
            h
        };

        let mut t = std::mem::take(&mut self.path);
        let mut f = std::mem::take(&mut self.f);
        let mut hs = std::mem::take(&mut self.h);
        let tn = t.len();
        let mut cdiff = 0;
        let mut d = e.abpos - e.bbpos;
        let mut q = t.first().copied().unwrap_or(0);
        let mut x = 0usize;
        while x < tn {
            let mut p = q;
            let mut m = x;
            let fdag = d;
            let mut fpos = p;
            let mut hamm = 0;
            let mut gaps = 1;
            loop {
                x += 1;
                q = 0;
                if x >= tn || {
                    q = t[x];
                    q != p
                } {
                    let run = (x - m) as i64;
                    if p < 0 {
                        d -= run;
                        if q >= 0 || p - q >= LONG_SNAKE {
                            break;
                        }
                        hamm += hamming(-p, -(d + p), p - q);
                    } else {
                        d += run;
                        if q <= 0 || q - p >= LONG_SNAKE {
                            break;
                        }
                        hamm += hamming(p + d, p, q - p);
                    }
                    gaps += 1;
                    p = q;
                    m = x;
                }
            }
            if gaps == 1 {
                continue;
            }
            let mut lpos = p;
            let diag = (fdag - d).abs() + 1;
            f.clear();
            hs.clear();
            // G[0]: align.c leaves it as it finds it, and only compares
            // it with what it derives from it
            let mut g: i64 = 0;

            // one pass of the box's dynamic programme over diagonals
            // `diags`; `at(p, m)` the A and B positions of p on diagonal m
            macro_rules! pass {
                ($diags:expr, $snake:expr) => {{
                    let mut bb = fpos;
                    let mut c = 0;
                    let mut u: i64 = 0x7fffffff;
                    let mut pp = 0;
                    for (fi, mm) in $diags.enumerate() {
                        let mut nn = f[fi];
                        if nn >= bb {
                            pp = nn + 1;
                            hs.push(0);
                            if nn > bb {
                                c = 0;
                                u = g + 1;
                                bb = nn;
                            } else if g + 1 < u {
                                c = 0;
                                u = g + 1;
                            } else {
                                c += 1;
                            }
                        } else {
                            nn += 1;
                            pp = bb;
                            c += 1;
                            if nn == bb {
                                if g < u {
                                    hs.push(0);
                                } else {
                                    hs.push(c);
                                    g = u;
                                }
                            } else {
                                hs.push(c);
                                g = u;
                            }
                        }
                        if v152 && pp > lpos {
                            pp = lpos;
                        }
                        pp += $snake(pp, mm);
                        f[fi] = pp;
                    }
                    pp
                }};
            }

            if fpos < 0 {
                // B's bases alone: diagonals fdag down to d
                fpos = -fpos;
                lpos = -lpos;
                let mut lim = 0;
                if x >= diag as usize {
                    let mm = t[x - diag as usize];
                    lim = if mm < 0 { -mm } else { mm + fdag };
                }
                while a1(fpos - 1) != b1(fpos - fdag - 1) && a1(fpos - 1) != 4 && b1(fpos - fdag - 1) != 4 {
                    if fpos <= lim {
                        break;
                    }
                    fpos -= 1;
                    hamm += v152 as i64;
                }
                let lim = if x >= tn {
                    alen
                } else {
                    let mm = t[x];
                    if mm < 0 { -mm } else { mm + d }
                };
                while a1(lpos) != b1(lpos - d) && a1(lpos) != 4 && b1(lpos - d) != 4 {
                    if lpos >= lim {
                        break;
                    }
                    lpos += 1;
                    hamm += v152 as i64;
                }
                f.push(fpos + snake(fpos, fpos - fdag));
                for _ in d..fdag {
                    f.push(fpos - 2);
                }
                let mut passes = 0;
                let mut p = fpos;
                while p < lpos {
                    p = pass!((d..=fdag).rev(), |pp: i64, mm: i64| snake(pp, pp - mm));
                    passes += 1;
                }
                if passes < gaps + hamm {
                    let (mut p, mut m, mut y) = (lpos, d, x);
                    let mut nham = 0;
                    let mut h = hs.len();
                    while h > 0 {
                        p -= rsnake(p, p - m);
                        if p < fpos {
                            p = fpos;
                        }
                        h -= diag as usize;
                        let k = hs[h + (fdag - m) as usize];
                        if k == 0 {
                            p -= 1;
                            nham += 1;
                        } else {
                            m += k;
                            for _ in 0..k {
                                y -= 1;
                                t[y] = -p;
                            }
                        }
                    }
                    cdiff += nham - hamm;
                }
            } else {
                // A's bases alone: diagonals fdag up to d
                let mut lim = 0;
                if x >= diag as usize {
                    let mm = t[x - diag as usize];
                    lim = if mm < 0 { -(mm + fdag) } else { mm };
                }
                while b1(fpos - 1) != a1(fpos + fdag - 1) && b1(fpos - 1) != 4 && a1(fpos + fdag - 1) != 4 {
                    if fpos <= lim {
                        break;
                    }
                    fpos -= 1;
                    hamm += v152 as i64;
                }
                let lim = if x >= tn {
                    blen
                } else {
                    let mm = t[x];
                    if mm < 0 { -(mm + d) } else { mm }
                };
                while b1(lpos) != a1(lpos + d) && b1(lpos) != 4 && a1(lpos + d) != 4 {
                    if lpos >= lim {
                        break;
                    }
                    lpos += 1;
                    hamm += v152 as i64;
                }
                f.push(fpos + snake(fpos + fdag, fpos));
                for _ in fdag..d {
                    f.push(fpos - 2);
                }
                let mut passes = 0;
                let mut p = fpos;
                while p < lpos {
                    p = pass!(fdag..=d, |pp: i64, mm: i64| snake(mm + pp, pp));
                    passes += 1;
                }
                if passes < gaps + hamm {
                    let (mut p, mut m, mut y) = (lpos, d, x);
                    let mut nham = 0;
                    let mut h = hs.len();
                    while h > 0 {
                        p -= rsnake(p + m, p);
                        if p < fpos {
                            p = fpos;
                        }
                        h -= diag as usize;
                        let k = hs[h + (m - fdag) as usize];
                        if k == 0 {
                            p -= 1;
                            nham += 1;
                        } else {
                            m -= k;
                            for _ in 0..k {
                                y -= 1;
                                t[y] = p;
                            }
                        }
                    }
                    cdiff += nham - hamm;
                }
            }
        }
        self.path = t;
        self.f = f;
        self.h = hs;
        cdiff
    }

    /// The path as ALNtoPAF writes it with `-x`, read along A (and B on
    /// its strand).
    pub(crate) fn cigar(&self, a: Bases, b: Bases, e: Ends) -> Result<Cigar, Fail> {
        let mut c = Cigar::new();
        let (mut ilen, mut dlen) = (0, 0);
        let (mut k, mut h) = (e.abpos + 1, e.bbpos + 1);
        // matches and mismatches from A's base k and B's base h on
        let block = |c: &mut Cigar, k: &mut i64, h: &mut i64, n: i64| {
            for _ in 0..n {
                c.push(if a.at(*k - 1) == b.at(*h - 1) { Op::Match } else { Op::Mismatch }, 1);
                *k += 1;
                *h += 1;
            }
        };
        for &p in &self.path {
            if p < 0 {
                let blen = -(p + k);
                if dlen > 0 {
                    c.push(Op::Insertion, dlen as u64);
                }
                dlen = 0;
                if blen == 0 {
                    ilen += 1;
                } else {
                    if blen < 0 {
                        return Err(Fail::Walk);
                    }
                    if ilen > 0 {
                        c.push(Op::Deletion, ilen as u64);
                    }
                    block(&mut c, &mut k, &mut h, blen);
                    ilen = 1;
                }
                h += 1;
            } else {
                let blen = p - h;
                if ilen > 0 {
                    c.push(Op::Deletion, ilen as u64);
                }
                ilen = 0;
                if blen == 0 {
                    dlen += 1;
                } else {
                    if blen < 0 {
                        return Err(Fail::Walk);
                    }
                    if dlen > 0 {
                        c.push(Op::Insertion, dlen as u64);
                    }
                    block(&mut c, &mut k, &mut h, blen);
                    dlen = 1;
                }
                k += 1;
            }
        }
        if dlen > 0 {
            c.push(Op::Insertion, dlen as u64);
        }
        if ilen > 0 {
            c.push(Op::Deletion, ilen as u64);
        }
        let blen = e.aepos - k + 1;
        if blen > 0 {
            block(&mut c, &mut k, &mut h, blen);
        }
        Ok(c)
    }
}

/// What finding alignments' paths needs: the genomes and their contigs,
/// the traces, and A's contigs as loaded, shared by the threads (each
/// holds the one it is on; one goes when none does).
pub(crate) struct Paths<'g> {
    a: &'g Genome,
    ca: &'g [Contig],
    b: &'g Genome,
    cb: &'g [Contig],
    /// the lists of traces the alignments' `list` and `at` point into
    lists: &'g [Vec<u16>],
    /// per-contig slot so threads on distinct A contigs never block each other
    loaded: Vec<Mutex<Weak<Vec<u8>>>>,
    /// FastGA 1.5.2's `Gap_Improver` (1.5.1's and 1.2's otherwise)
    v152: bool,
}

/// One thread's memory for finding paths.
#[derive(Default)]
pub(crate) struct Worker {
    pub re: Realign,
    /// the A contig it is on, as [`a_contig`] loads it
    a: Option<(u32, Arc<Vec<u8>>)>,
    /// or a piece of an A contig, as [`a_piece`] loads it, and the index of
    /// position 0, if the last path was found on one
    apiece: Vec<u8>,
    azero: Option<isize>,
    /// the alignment's B bases, as [`b_piece`] loads them
    b: Vec<u8>,
    bzero: isize,
    /// scratch buffers reused when formatting `cs:Z:` tags
    pub q_buf: Vec<u8>,
    pub t_buf: Vec<u8>,
    /// reads of the alignment's bases where mmat does not know what
    /// FastGA's buffers hold
    miss: Cell<u32>,
    /// alignments whose path made such reads: FastGA's line for one may
    /// differ, depending on the alignments its thread converted before
    pub misses: u64,
}

impl Worker {
    /// The bases of the alignment last found.
    fn bases(&self) -> (Bases<'_>, Bases<'_>) {
        let a = match self.azero {
            Some(z) => Bases::new(&self.apiece, z, &self.miss),
            None => Bases::new(self.a.as_ref().map_or(&[][..], |x| &x.1[..]), A_ZERO, &self.miss),
        };
        (a, Bases::new(&self.b, self.bzero, &self.miss))
    }
}

impl<'g> Paths<'g> {
    pub(crate) fn new(
        a: &'g Genome,
        ca: &'g [Contig],
        b: &'g Genome,
        cb: &'g [Contig],
        lists: &'g [Vec<u16>],
        v152: bool,
    ) -> Paths<'g> {
        let loaded = (0..ca.len()).map(|_| Mutex::new(Weak::new())).collect();
        Paths { a, ca, b, cb, lists, loaded, v152 }
    }

    /// A's contig `actg`, loaded once while any thread is on it, without
    /// blocking threads that are loading other contigs.
    fn contig(&self, actg: u32) -> Arc<Vec<u8>> {
        let mut slot = self.loaded[actg as usize].lock().unwrap();
        if let Some(v) = slot.upgrade() {
            return v;
        }
        let v = Arc::new(a_contig(self.a, self.ca[actg as usize]));
        *slot = Arc::downgrade(&v);
        v
    }

    /// The path of alignment `x`, into `w.re.path`; returns its
    /// differences. With `piece`, on the A bases around it alone (for the
    /// mirror images of a genome against itself, whose A contigs change from
    /// line to line, so that each does not load a whole contig), unless the
    /// path reads outside them: then, as without, on the whole contig.
    pub(crate) fn find(&self, w: &mut Worker, x: &Aln, piece: bool) -> Result<i64, Fail> {
        if piece {
            w.azero = Some(a_piece(self.a, self.ca[x.actg as usize], x.abpos, x.aepos, &mut w.apiece));
            let r = self.run(w, x);
            if w.miss.get() == 0 {
                return r;
            }
        }
        w.azero = None;
        if w.a.as_ref().map(|y| y.0) != Some(x.actg) {
            w.a = None;
            w.a = Some((x.actg, self.contig(x.actg)));
        }
        let r = self.run(w, x);
        w.misses += (w.miss.get() > 0) as u64;
        r
    }

    /// [`Paths::find`] on the A bases loaded.
    fn run(&self, w: &mut Worker, x: &Aln) -> Result<i64, Fail> {
        let (ca, cb) = (self.ca[x.actg as usize], self.cb[x.bctg as usize]);
        w.bzero = b_piece(self.b, cb, x.comp, x.bbpos, x.bepos, &mut w.b);
        let trace = hits::trace(&self.lists[x.list as usize], x.at);
        w.miss.set(0);
        let a = match w.azero {
            Some(z) => Bases::new(&w.apiece, z, &w.miss),
            None => Bases::new(w.a.as_ref().map_or(&[][..], |y| &y.1[..]), A_ZERO, &w.miss),
        };
        let b = Bases::new(&w.b, w.bzero, &w.miss);
        w.re.find(a, ca.len as i64, b, cb.len as i64, ends(x), trace, self.v152)
    }

    /// The path of alignment `x`, once [`Paths::find`] has found it, as a
    /// CIGAR read along A.
    pub(crate) fn cigar(&self, w: &Worker, x: &Aln) -> Result<Cigar, Fail> {
        let (a, b) = w.bases();
        w.re.cigar(a, b, ends(x))
    }
}

/// An alignment's ends.
fn ends(x: &Aln) -> Ends {
    Ends { abpos: x.abpos, aepos: x.aepos, bbpos: x.bbpos, bepos: x.bepos }
}

/// The alignments in pieces for the threads that find their paths: each
/// piece about the same work (bases of A, and a little per alignment).
pub(crate) fn pieces(found: &[Aln]) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let (mut start, mut cost) = (0, 0u64);
    for (i, x) in found.iter().enumerate() {
        cost += (x.aepos - x.abpos) as u64 + 1000;
        if cost >= 1 << 19 || i + 1 - start >= 256 {
            out.push(start..i + 1);
            start = i + 1;
            cost = 0;
        }
    }
    if start < found.len() {
        out.push(start..found.len());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::contig::contigs;
    use super::super::paf::{self, Side};
    use super::*;
    use crate::paf::CigarTag;
    use std::io::Read;

    fn data(f: &str) -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
    }

    /// A piece of A holds a_contig's bytes for the same positions: at the
    /// contig's start (its front), in the middle, and at its end (its 4 and
    /// 0s), and nothing else.
    #[test]
    fn a_piece_is_a_contig_s() {
        let g = Genome::open(data("a.fa.gz")).unwrap();
        for c in contigs(&g) {
            let whole = a_contig(&g, c);
            let len = c.len as i64;
            let mut v = Vec::new();
            for (ab, ae) in [(0, len.min(50)), (len / 2, len / 2 + 10), (len - len.min(30), len), (0, len)] {
                let z = a_piece(&g, c, ab, ae, &mut v);
                let (lo, hi) = ((ab - A_PAD).max(0), (ae + A_PAD).min(len));
                let first = if lo == 0 { -A_ZERO } else { lo as isize };
                let last = if hi == len { whole.len() as isize - A_ZERO } else { hi as isize };
                assert_eq!(v.len() as isize, last - first, "{c:?} {ab}..{ae}");
                assert_eq!(&v[..], &whole[(A_ZERO + first) as usize..(A_ZERO + last) as usize], "{c:?} {ab}..{ae}");
                assert_eq!(z + first, 0);
            }
        }
    }

    /// The alignments of `lines` (`bench/fastga_paf.sh cigars`: a record
    /// with its trace, then ALNtoPAF's `-x` and `-m` lines and ALNtoPSL's)
    /// between `ga` and `gb`; returns how many there were and the lines
    /// that differ, as (record, what FastGA wrote, what mmat writes).
    fn check(ga: &Genome, gb: &Genome, lines: &str) -> (usize, Vec<(String, String, String)>) {
        let (ca, cb) = (contigs(ga), contigs(gb));
        let (sa, sb) = (Side::new(ga, &ca), Side::new(gb, &cb));
        let mut list = Vec::new();
        let mut alns = Vec::new();
        let mut want = Vec::new();
        for l in lines.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 60, "{l}");
            let n = |i: usize| f[i].parse::<i64>().unwrap();
            let trace: Vec<u16> =
                if f[8] == "-" { Vec::new() } else { f[8].split(',').map(|x| x.parse::<u32>().unwrap() as u8 as u16).collect() };
            let at = hits::put_trace(&mut list, &trace);
            alns.push(Aln {
                actg: n(0) as u32,
                bctg: n(1) as u32,
                comp: f[2] == "1",
                abpos: n(3),
                aepos: n(4),
                bbpos: n(5),
                bepos: n(6),
                diffs: n(7),
                list: 0,
                at,
                mirror: false,
            });
            want.push((f[..9].join("\t"), f[9..24].join("\t"), f[24..39].join("\t"), f[39..].join("\t")));
        }
        let lists = [list];
        // FastGA 1.2's lines
        let paths = Paths::new(ga, &ca, gb, &cb, &lists, false);
        let (mut w, mut wp) = (Worker::default(), Worker::default());
        let mut bad = Vec::new();
        let mut missed = 0;
        for (x, (rec, px, pm, ps)) in alns.iter().zip(&want) {
            let before = w.misses;
            let diffs = paths.find(&mut w, x, false).unwrap();
            if w.misses > before {
                missed += 1;
                eprintln!("missed {rec}");
            }
            let mut c = paths.cigar(&w, x).unwrap();
            // on a piece of A (the mirrors' way): the same path, or the whole
            // contig's where it reads outside the piece
            assert_eq!(paths.find(&mut wp, x, true).unwrap(), diffs, "{rec}");
            assert_eq!((&wp.re.path, paths.cigar(&wp, x).unwrap()), (&w.re.path, paths.cigar(&w, x).unwrap()), "{rec}");
            if x.comp {
                c.reverse();
            }
            let mut got = Vec::new();
            let (mut qb, mut tb) = (Vec::new(), Vec::new());
            paf::line_path(
                &mut got,
                &sa,
                &sb,
                x,
                diffs,
                &c,
                CigarTag::Eqx,
                crate::paf::CsTag::None,
                crate::align::FastgaVersion::V1_2,
                &mut qb,
                &mut tb,
            );
            paf::line_path(
                &mut got,
                &sa,
                &sb,
                x,
                diffs,
                &c,
                CigarTag::M,
                crate::paf::CsTag::None,
                crate::align::FastgaVersion::V1_2,
                &mut qb,
                &mut tb,
            );
            paf::psl(&mut got, &sa, &sb, x, &w.re.path, diffs);
            let got = String::from_utf8(got).unwrap();
            let got: Vec<&str> = got.lines().collect();
            for (g, f) in got.iter().zip([px, pm, ps]) {
                if g != f {
                    bad.push((rec.clone(), f.clone(), g.to_string()));
                }
            }
        }
        if missed > 0 {
            eprintln!("{missed} paths read past what is known of FastGA's buffers");
        }
        (alns.len(), bad)
    }

    /// Every alignment of FastGA's .1aln on the test genomes (as in
    /// `paf::tests::lines_are_alntopafs`) gives ALNtoPAF's `-x` and `-m`
    /// lines and ALNtoPSL's line for it, from its trace.
    #[test]
    fn paths_are_alntopafs() {
        let mut s = String::new();
        let f = std::fs::File::open(data("fastga_cigar.txt.gz")).unwrap();
        flate2::read::GzDecoder::new(f).read_to_string(&mut s).unwrap();
        let (ga, gb) = (Genome::open(data("a.fa.gz")).unwrap(), Genome::open(data("b.fa.gz")).unwrap());
        let (mut n, mut bad) = (0, Vec::new());
        for block in s.split('>').skip(1) {
            let (name, lines) = block.split_once('\n').unwrap();
            let (x, y) = match name {
                "pair" | "pairopts" => (&ga, &gb),
                "swap" => (&gb, &ga),
                "selfa" | "selfopts" => (&ga, &ga),
                "selfb" => (&gb, &gb),
                _ => panic!("{name}"),
            };
            let (k, b) = check(x, y, lines);
            n += k;
            bad.extend(b.into_iter().map(|b| (name.to_string(), b)));
        }
        for (name, (rec, want, got)) in bad.iter().take(5) {
            eprintln!("{name} {rec}\n  FastGA {want}\n  mmat   {got}");
        }
        assert_eq!(bad.len(), 0, "{} lines differ", bad.len());
        assert_eq!(n, 1885);
    }
}
