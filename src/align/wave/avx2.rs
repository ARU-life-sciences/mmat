//! The waves' inner loop on AVX2, eight diagonals at a time. Within a wave
//! each diagonal reads only the wave before (its own furthest point and its
//! neighbours', and the history and trace chain of the one it extends), so
//! the diagonals are independent but for what align.c does in their order:
//! the trace points they add (whose places in `cells` follow it), the best
//! point (`besta`, `lasta` and the trim point) and the ends reached
//! (`aclip`, `bclip`). Those are rare, and done lane by lane in align.c's
//! order (descending diagonals forward, ascending in reverse) when a lane
//! needs them. The run of matches on each diagonal is read four bases at a
//! time with a gather from each sequence; a lane whose four bases would
//! fall outside a sequence's buffer is extended as the scalar loop does,
//! noting reads past the end ([`Seq::note_four`]). The new wave goes
//! straight into the band, over the old: the next group takes the one old
//! diagonal it needs that this group overwrites from this group's vectors,
//! not from memory (a load across a store just made would wait for it). The
//! results equal
//! the scalar loop's (`tests`: align.c's cases with each, and seeded random
//! cases compared).

use std::arch::x86_64::*;

use super::narrow::{Run, Work, push_cell};
use super::{PATH_M, Seq, Way, trims};
use crate::align::spec::Spec;

#[inline]
#[target_feature(enable = "avx2")]
fn ld(v: &[i32], i: usize) -> __m256i {
    let s = &v[i..i + 8];
    // SAFETY: s holds the 8 values read
    unsafe { _mm256_loadu_si256(s.as_ptr().cast()) }
}

#[inline]
#[target_feature(enable = "avx2")]
fn ld64(v: &[u64], i: usize) -> __m256i {
    let s = &v[i..i + 4];
    // SAFETY: s holds the 4 values read
    unsafe { _mm256_loadu_si256(s.as_ptr().cast()) }
}

#[inline]
#[target_feature(enable = "avx2")]
fn st(v: &mut [i32], i: usize, x: __m256i) {
    let s = &mut v[i..i + 8];
    // SAFETY: s holds the 8 values written
    unsafe { _mm256_storeu_si256(s.as_mut_ptr().cast(), x) }
}

#[inline]
#[target_feature(enable = "avx2")]
fn st64(v: &mut [u64], i: usize, x: __m256i) {
    let s = &mut v[i..i + 4];
    // SAFETY: s holds the 4 values written
    unsafe { _mm256_storeu_si256(s.as_mut_ptr().cast(), x) }
}

/// The lanes whose top bit is set, as bits.
#[inline]
#[target_feature(enable = "avx2")]
fn bits(x: __m256i) -> u32 {
    _mm256_movemask_ps(_mm256_castsi256_ps(x)) as u32
}

#[inline]
#[target_feature(enable = "avx2")]
fn arr(x: __m256i) -> [i32; 8] {
    let mut a = [0; 8];
    st(&mut a, 0, x);
    a
}

#[inline]
#[target_feature(enable = "avx2")]
fn arr64(lo: __m256i, hi: __m256i) -> [u64; 8] {
    let mut a = [0; 8];
    st64(&mut a, 0, lo);
    st64(&mut a, 4, hi);
    a
}

/// A mask of eight 32-bit lanes as two of four 64-bit ones.
#[inline]
#[target_feature(enable = "avx2")]
fn widen(m: __m256i) -> (__m256i, __m256i) {
    (_mm256_cvtepi32_epi64(_mm256_castsi256_si128(m)), _mm256_cvtepi32_epi64(_mm256_extracti128_si256::<1>(m)))
}

/// Picks `x` where `m`'s lanes are set, else `y`.
#[inline]
#[target_feature(enable = "avx2")]
fn pick(m: __m256i, x: __m256i, y: __m256i) -> __m256i {
    _mm256_blendv_epi8(y, x, m)
}

/// How many bases from four (in a lane's bytes, the first base read
/// lowest) continue a run of matches: the bytes of `good` set before the
/// first unset one.
#[inline]
#[target_feature(enable = "avx2")]
fn run4(good: __m256i) -> __m256i {
    let p = _mm256_and_si256(good, _mm256_or_si256(_mm256_slli_epi32::<8>(good), _mm256_set1_epi32(0xff)));
    let p = _mm256_and_si256(p, _mm256_or_si256(_mm256_slli_epi32::<16>(p), _mm256_set1_epi32(0xffff)));
    let q = _mm256_and_si256(p, _mm256_set1_epi32(0x0101_0101));
    let q = _mm256_add_epi32(q, _mm256_srli_epi32::<8>(q));
    let q = _mm256_add_epi32(q, _mm256_srli_epi32::<16>(q));
    _mm256_and_si256(q, _mm256_set1_epi32(0xff))
}

/// One wave over diagonals `low..=hgh` (`Work::wave`), eight at a time.
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx2,popcnt")]
pub(super) fn wave<W: Way>(w: &mut Work, spec: &Spec, a: &Seq, b: &Seq, low: i32, hgh: i32, dif: i32, run: &mut Run) {
    let ts = super::TRACE_SPACE;
    let Work { band, cells, .. } = w;
    // diagonals low - 1 ..= hgh + 1, as [0..=top], and the band's margin
    // past them for whole vectors
    let i0 = band.ix(low - 1);
    let top = (hgh - low + 2) as usize;
    let n = top + 9;
    let (v, h, t, nas) = (&mut band.v[i0..i0 + n], &mut band.ha[i0..i0 + n], &mut band.t[i0..i0 + n], &mut band.na[i0..i0 + n]);
    let k0 = low - 1;
    let one = _mm256_set1_epi32(1);
    let one64 = _mm256_set1_epi64x(1);
    let ff = _mm256_set1_epi32(0xff);
    let four = _mm256_set1_epi32(4);
    let four8 = _mm256_set1_epi8(4);
    let zero = _mm256_setzero_si256();
    let lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    // reverse: the first base read is the last of the four: reverse each
    // lane's bytes
    let rev = _mm256_setr_epi8(3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8, 15, 14, 13, 12, 3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8, 15, 14, 13, 12);
    // a lane reads its four bases with a gather where they lie in the buffer
    let (abuf, bbuf) = (&a.buf[..], &b.buf[..]);
    // (0 <= i < end as one unsigned comparison: signed, with the sign bit
    // flipped on both sides; an end of 0 passes nothing)
    let sign = _mm256_set1_epi32(i32::MIN);
    let aend = _mm256_set1_epi32((abuf.len() as i32 - 3).max(0) ^ i32::MIN);
    let bend = _mm256_set1_epi32((bbuf.len() as i32 - 3).max(0) ^ i32::MIN);
    let (aptr, bptr) = (abuf.as_ptr() as *const i32, bbuf.as_ptr() as *const i32);
    let groups = (top - 1).div_ceil(8);
    // the group before's old diagonals (above forward, below in reverse),
    // one of which the group reads: at first the band's
    let s = if W::FORWARD { 8 * groups + 1 } else { 0 };
    let (mut pv, mut ph, mut pt) = (_mm256_set1_epi32(v[s]), _mm256_set1_epi32(h[s]), _mm256_set1_epi64x(t[s] as i64));
    for g in 0..groups {
        let g = if W::FORWARD { groups - 1 - g } else { g };
        let j0 = 1 + 8 * g;
        let jv = _mm256_add_epi32(lane, _mm256_set1_epi32(j0 as i32));
        let kv = _mm256_add_epi32(jv, _mm256_set1_epi32(k0));
        let valid = _mm256_cmpgt_epi32(_mm256_set1_epi32(top as i32), jv);
        let k = |i: usize| k0 + (j0 + i) as i32;

        // the point each diagonal extends, and that diagonal's history and
        // trace chain
        let (ac, hc, tlc, thc) = (ld(v, j0), ld(h, j0), ld64(t, j0), ld64(t, j0 + 4));
        let (am, ap, hm, hp, tlm, tlp, thm, thp);
        if W::FORWARD {
            // up: this group's lanes 1.. and the group before's lane 0
            ap = _mm256_alignr_epi8::<4>(_mm256_permute2x128_si256::<0x21>(ac, pv), ac);
            hp = _mm256_alignr_epi8::<4>(_mm256_permute2x128_si256::<0x21>(hc, ph), hc);
            thp = _mm256_alignr_epi8::<8>(_mm256_permute2x128_si256::<0x21>(thc, pt), thc);
            (am, hm, tlm, thm, tlp) = (ld(v, j0 - 1), ld(h, j0 - 1), ld64(t, j0 - 1), ld64(t, j0 + 3), ld64(t, j0 + 1));
            (pv, ph, pt) = (ac, hc, tlc);
        } else {
            // down: the group before's last lane and this group's lanes ..7
            am = _mm256_alignr_epi8::<12>(ac, _mm256_permute2x128_si256::<0x21>(pv, ac));
            hm = _mm256_alignr_epi8::<12>(hc, _mm256_permute2x128_si256::<0x21>(ph, hc));
            tlm = _mm256_alignr_epi8::<8>(tlc, _mm256_permute2x128_si256::<0x21>(pt, tlc));
            (ap, hp, tlp, thp, thm) = (ld(v, j0 + 1), ld(h, j0 + 1), ld64(t, j0 + 1), ld64(t, j0 + 5), ld64(t, j0 + 3));
            (pv, ph, pt) = (ac, hc, thc);
        }
        let (c, up, down);
        if W::FORWARD {
            up = _mm256_cmpgt_epi32(ap, _mm256_max_epi32(ac, am));
            down = _mm256_andnot_si256(up, _mm256_cmpgt_epi32(am, ac));
            c = pick(up, _mm256_add_epi32(ap, one), pick(down, _mm256_add_epi32(am, one), _mm256_add_epi32(ac, _mm256_set1_epi32(2))));
        } else {
            down = _mm256_cmpgt_epi32(_mm256_min_epi32(ac, ap), am);
            up = _mm256_andnot_si256(down, _mm256_cmpgt_epi32(ac, ap));
            c = pick(down, _mm256_sub_epi32(am, one), pick(up, _mm256_sub_epi32(ap, one), _mm256_sub_epi32(ac, _mm256_set1_epi32(2))));
        }
        let ha = pick(up, hp, pick(down, hm, hc));
        let ((ul, uh), (dl, dh)) = (widen(up), widen(down));
        let tl = pick(ul, tlp, pick(dl, tlm, tlc));
        let th = pick(uh, thp, pick(dh, thm, thc));
        let (mut bl, mut bh) = (_mm256_slli_epi64::<1>(tl), _mm256_slli_epi64::<1>(th));
        let mut y = _mm256_srai_epi32::<1>(_mm256_sub_epi32(c, kv));

        // the runs of matches, four bases at a time
        let (mut act, mut slow, mut b4, mut a4) = (valid, zero, zero, zero);
        loop {
            // the buffer index of the first of the four bases each reads
            let (ib, ia) = if W::FORWARD {
                let ib = _mm256_add_epi32(y, one);
                (ib, _mm256_add_epi32(ib, kv))
            } else {
                let ib = _mm256_sub_epi32(y, _mm256_set1_epi32(3));
                (ib, _mm256_add_epi32(ib, kv))
            };
            let ok = _mm256_and_si256(
                _mm256_cmpgt_epi32(bend, _mm256_xor_si256(ib, sign)),
                _mm256_cmpgt_epi32(aend, _mm256_xor_si256(ia, sign)),
            );
            let fast = _mm256_and_si256(act, ok);
            slow = _mm256_or_si256(slow, _mm256_andnot_si256(ok, act));
            if bits(fast) == 0 {
                break;
            }
            // SAFETY: a lane gathers only where its four bytes lie in the
            // buffer (ok)
            let (mut gb, mut ga) = unsafe {
                (
                    _mm256_mask_i32gather_epi32::<1>(zero, bptr, ib, fast),
                    _mm256_mask_i32gather_epi32::<1>(zero, aptr, ia, fast),
                )
            };
            if !W::FORWARD {
                gb = _mm256_shuffle_epi8(gb, rev);
                ga = _mm256_shuffle_epi8(ga, rev);
            }
            let gb4 = _mm256_cmpeq_epi8(gb, four8);
            let good = _mm256_andnot_si256(gb4, _mm256_cmpeq_epi8(gb, ga));
            let r = _mm256_and_si256(run4(good), fast);
            let full = _mm256_cmpeq_epi32(r, four);
            let stop = _mm256_andnot_si256(full, fast);
            // where a run stopped within the four: at a 4 of B, or one of A
            // (only where some lane read a 4)
            let any4 = _mm256_or_si256(gb4, _mm256_cmpeq_epi8(ga, four8));
            if _mm256_testz_si256(any4, any4) == 0 {
                let sh = _mm256_slli_epi32::<3>(r);
                let isb4 = _mm256_cmpeq_epi32(_mm256_and_si256(_mm256_srlv_epi32(gb, sh), ff), four);
                let isa4 = _mm256_cmpeq_epi32(_mm256_and_si256(_mm256_srlv_epi32(ga, sh), ff), four);
                b4 = _mm256_or_si256(b4, _mm256_and_si256(stop, isb4));
                a4 = _mm256_or_si256(a4, _mm256_and_si256(_mm256_andnot_si256(isb4, stop), isa4));
            }
            y = if W::FORWARD { _mm256_add_epi32(y, r) } else { _mm256_sub_epi32(y, r) };
            // the history: r more matches
            let rl = _mm256_cvtepu32_epi64(_mm256_castsi256_si128(r));
            let rh = _mm256_cvtepu32_epi64(_mm256_extracti128_si256::<1>(r));
            bl = _mm256_or_si256(_mm256_sllv_epi64(bl, rl), _mm256_sub_epi64(_mm256_sllv_epi64(one64, rl), one64));
            bh = _mm256_or_si256(_mm256_sllv_epi64(bh, rh), _mm256_sub_epi64(_mm256_sllv_epi64(one64, rh), one64));
            act = _mm256_and_si256(fast, full);
            if bits(act) == 0 {
                break;
            }
        }
        // the lanes near or past a buffer's end, as the scalar loop does them
        let slow = bits(slow);
        if slow != 0 {
            let (mut ys, mut bs) = (arr(y), arr64(bl, bh));
            for i in 0..8 {
                if slow & (1 << i) != 0 {
                    extend::<W>(a, b, k(i), &mut ys[i], &mut bs[i], run);
                }
            }
            y = ld(&ys, 0);
            (bl, bh) = (ld64(&bs, 0), ld64(&bs, 4));
        }
        // the ends reached
        let (b4, a4) = (bits(b4), bits(a4));
        if b4 | a4 != 0 {
            run.more = false;
            for i in 0..8 {
                if b4 & (1 << i) != 0 {
                    run.bclip = if W::FORWARD { run.bclip.max(k(i)) } else { run.bclip.min(k(i)) };
                }
                if a4 & (1 << i) != 0 {
                    run.aclip = if W::FORWARD { run.aclip.min(k(i)) } else { run.aclip.max(k(i)) };
                }
            }
        }

        // trace points passed, and the best point: lane by lane, in order
        let c = _mm256_add_epi32(_mm256_add_epi32(y, y), kv);
        let na = ld(nas, j0);
        let yk = _mm256_add_epi32(y, kv);
        let (point, best) = if W::FORWARD {
            (_mm256_cmpgt_epi32(yk, _mm256_sub_epi32(na, one)), _mm256_cmpgt_epi32(c, _mm256_set1_epi32(run.besta)))
        } else {
            (_mm256_cmpgt_epi32(_mm256_add_epi32(na, one), yk), _mm256_cmpgt_epi32(_mm256_set1_epi32(run.besta), c))
        };
        // the lanes past the wave keep what they had
        let (vl, vh) = widen(valid);
        st(v, j0, pick(valid, c, ac));
        st(h, j0, pick(valid, ha, hc));
        st64(t, j0, pick(vl, bl, tlc));
        st64(t, j0 + 4, pick(vh, bh, thc));
        let mut need = bits(_mm256_and_si256(_mm256_or_si256(point, best), valid));
        // a lane that passes a trace point or the best point so far, in
        // align.c's order (no other lane can)
        let ys = if need != 0 { arr(y) } else { [0; 8] };
        while need != 0 {
            let i = if W::FORWARD { 31 - need.leading_zeros() } else { need.trailing_zeros() } as usize;
            need &= !(1 << i);
            let (j, k) = (j0 + i, k(i));
            let (y, c, bv) = (ys[i], v[j], t[j]);
            let (mut ha, mut na) = (h[j], nas[j]);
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
            (h[j], nas[j]) = (ha, na);
        }
    }
}

/// Diagonal `k`'s run of matches from `y`, history `bv`, as the scalar loop
/// reads it (base by base, noting reads past a buffer's end).
fn extend<W: Way>(a: &Seq, b: &Seq, k: i32, y: &mut i32, bv: &mut u64, run: &mut Run) {
    let (abuf, bbuf) = (&a.buf[..], &b.buf[..]);
    let o = if W::FORWARD { 0 } else { -1 };
    loop {
        let c = super::base(bbuf, *y + o);
        if c == 4 {
            b.note_four(*y + o);
            run.more = false;
            run.bclip = if W::FORWARD { run.bclip.max(k) } else { run.bclip.min(k) };
            break;
        }
        let e = super::base(abuf, *y + k + o);
        if c != e {
            if e == 4 {
                a.note_four(*y + k + o);
                run.more = false;
                run.aclip = if W::FORWARD { run.aclip.min(k) } else { run.aclip.max(k) };
            }
            break;
        }
        *y += if W::FORWARD { 1 } else { -1 };
        *bv = (*bv << 1) | 1;
    }
}
