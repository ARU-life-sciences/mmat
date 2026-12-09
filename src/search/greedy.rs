//! megablast's gapped extension, ported from BLAST+ (`greedy_align.c` and
//! `blast_gapalign.c`, a United States government work in the public
//! domain): `BLAST_GreedyAlign`, the greedy X-drop alignment with
//! non-affine gap costs (megablast's gap costs 0 and 0), by score only or
//! with traceback; `BLAST_GreedyGappedAlignment`, which extends both ways
//! from a start point and, by score only, estimates where the traceback
//! should start; and `s_ReduceGaps`, which tidies the gaps of a
//! traceback.
//!
//! Instead of scores the aligner tracks distance (mismatches plus gap
//! letters): for each distance, how far along each diagonal an alignment at
//! that distance reaches, sliding down a diagonal over exact matches for
//! free. A letter matches only if it is a, c, g or t in the query and the
//! same in the genome. The loops, ties and quirks are BLAST's line by line.

use super::align::Edit;

/// `kInvalidOffset`: no alignment reaches this diagonal at this distance.
const INVALID: i32 = -2;

/// One row of BLAST's `last_seq2_off`: for the diagonals from `base` on,
/// the furthest subject offset an alignment at one distance reaches.
#[derive(Default)]
struct Row {
    base: i32,
    v: Vec<i32>,
}

impl Row {
    /// Room for diagonals `lo..=hi`, none reached yet.
    fn reset(&mut self, lo: i32, hi: i32) {
        self.base = lo;
        self.v.clear();
        self.v.resize((hi - lo + 1) as usize, INVALID);
    }

    #[inline]
    fn get(&self, k: i32) -> i32 {
        self.v[(k - self.base) as usize]
    }

    #[inline]
    fn set(&mut self, k: i32, x: i32) {
        let i = (k - self.base) as usize;
        self.v[i] = x;
    }
}

/// `SGreedySeed`: the longest run of exact matches an extension slid
/// over, as offsets from where it started, in its direction.
#[derive(Clone, Copy, Debug, Default)]
struct Seed {
    q: i32,
    s: i32,
    len: i32,
}

/// What one direction of an extension found: its distance and how far it
/// reaches in the query and the subject.
struct Half {
    dist: i32,
    q: i32,
    s: i32,
    seed: Seed,
}

/// `GapPrelimEditBlock`: a traceback's operations as it gives them, a
/// run of one kind added to the last if that is of the same kind.
#[derive(Default)]
struct Block(Vec<(Edit, i32)>);

impl Block {
    fn add(&mut self, op: Edit, n: i32) {
        if n == 0 {
            return;
        }
        match self.0.last_mut() {
            Some((o, m)) if *o == op => *m += n,
            _ => self.0.push((op, n)),
        }
    }
}

/// A greedy gapped alignment: query and subject start and end (half-open;
/// subject positions as given), its score, where a traceback should start
/// (by score only: the middle of its longest run of matches; with
/// traceback: where it started), and with traceback its path.
#[derive(Debug, Default)]
pub(crate) struct Gapped {
    pub q0: i64,
    pub q1: i64,
    pub s0: i64,
    pub s1: i64,
    pub score: i32,
    pub seed_q: i64,
    pub seed_s: i64,
    pub ops: Vec<(Edit, u32)>,
}

/// Working memory for greedy alignments, reused between calls.
#[derive(Default)]
pub(crate) struct Greedy {
    rows: Vec<Row>,
    max_score: Vec<i32>,
    fwd: Block,
    rev: Block,
}

impl Greedy {
    /// `BLAST_GreedyGappedAlignment` with gap costs 0 and 0: the
    /// alignment of query strand `q` with the subject (letters from
    /// `s_base` in `s`, the alignment kept within `s_lo..s_hi`) through
    /// `q_off`, `s_off`, extended to the right from there and to the left
    /// from the letters before it, each until it falls `x` below its best.
    /// The score is the distance turned into a score (`reward` a match,
    /// `penalty` a mismatch, `reward / 2 - penalty` a gap letter); it
    /// takes no account of ambiguity codes, which never match.
    #[allow(clippy::too_many_arguments)]
    pub fn extend(
        &mut self,
        q: &[u8],
        s: &[u8],
        s_base: i64,
        q_off: i64,
        s_off: i64,
        (s_lo, s_hi): (i64, i64),
        x: i32,
        (reward, penalty): (i32, i32),
        trace: bool,
    ) -> Gapped {
        // BLAST_AffineGreedyAlign doubles an odd match score, so that
        // halving it loses nothing
        let (mc, mmc, xd) = if reward % 2 == 1 { (2 * reward, -2 * penalty, 2 * x) } else { (reward, -penalty, x) };
        let qlen = q.len() as i64;
        let sat = |j: i64| s[(j - s_base) as usize];
        self.fwd.0.clear();
        self.rev.0.clear();
        let Greedy { rows, max_score, fwd, rev } = self;
        let right = {
            let (qo, so) = (q_off as usize, s_off);
            let eq = |i: i32, j: i32| {
                let a = q[qo + i as usize];
                a < 4 && a == sat(so + j as i64)
            };
            align(rows, max_score, (qlen - q_off) as i32, (s_hi - s_off) as i32, eq, xd, mc, mmc, trace.then_some(&mut *fwd))
        };
        let left = {
            let (qo, so) = (q_off as usize, s_off);
            let eq = |i: i32, j: i32| {
                let a = q[qo - 1 - i as usize];
                a < 4 && a == sat(so - 1 - j as i64)
            };
            align(rows, max_score, q_off as i32, (s_off - s_lo) as i32, eq, xd, mc, mmc, trace.then_some(&mut *rev))
        };
        let dist = right.dist + left.dist;
        let score = (right.q + right.s + left.q + left.s) * reward / 2 - dist * (reward - penalty);
        let mut g = Gapped {
            q0: q_off - left.q as i64,
            q1: q_off + right.q as i64,
            s0: s_off - left.s as i64,
            s1: s_off + right.s as i64,
            score,
            seed_q: q_off,
            seed_s: s_off,
            ops: Vec::new(),
        };
        if trace {
            let mut esp = edit_script(&rev.0, &fwd.0);
            let qa = |i: i64| if (0..qlen).contains(&i) { q[i as usize] as i32 } else { -1 };
            let sa = |j: i64| {
                let r = j - s_base;
                if r >= 0 && (r as usize) < s.len() { s[r as usize] as i32 } else { -2 }
            };
            reduce_gaps(&mut esp, qa, sa, (g.q0, g.s0), (g.q1, g.s1));
            g.ops = esp.into_iter().filter(|o| o.1 > 0).map(|(op, n)| (op, n as u32)).collect();
        } else {
            // the middle of the longest run of matches, if it lies in the
            // alignment's box; the longer of the two sides'
            let (q_box_l, s_box_l, q_box_r, s_box_r) = (g.q0, g.s0, g.q1, g.s1);
            let (mut qsl, mut ssl) = (q_off - left.seed.q as i64, s_off - left.seed.s as i64);
            let (mut qsr, mut ssr) = (q_off + right.seed.q as i64, s_off + right.seed.s as i64);
            let (mut vl, mut vr) = (0i64, 0i64);
            if qsr < q_box_r && ssr < s_box_r {
                vr = (q_box_r - qsr).min(s_box_r - ssr).min(right.seed.len as i64) / 2;
            } else {
                (qsr, ssr) = (q_off, s_off);
            }
            if qsl > q_box_l && ssl > s_box_l {
                vl = (qsl - q_box_l).min(ssl - s_box_l).min(left.seed.len as i64) / 2;
            } else {
                (qsl, ssl) = (q_off, s_off);
            }
            (g.seed_q, g.seed_s) = if vr > vl { (qsr + vr, ssr + vr) } else { (qsl - vl, ssl - vl) };
        }
        g
    }
}

/// `BLAST_GreedyAlign`: the greedy alignment of `len1` query letters with
/// `len2` subject letters from a fixed start, `eq(i, j)` saying whether
/// query letter `i` matches subject letter `j` (counted from the start in
/// the direction of the extension), a match costing `mc` (even), a
/// mismatch `mmc` more, X-drop `xdrop`, all in BLAST's doubled units. With
/// `block`, the traceback is added to it, from the far end back to the
/// start.
#[allow(clippy::too_many_arguments)]
fn align(
    rows: &mut Vec<Row>,
    ms: &mut Vec<i32>,
    len1: i32,
    len2: i32,
    eq: impl Fn(i32, i32) -> bool,
    xdrop: i32,
    mc: i32,
    mmc: i32,
    block: Option<&mut Block>,
) -> Half {
    let ffm = |i: i32, j: i32| {
        let (mut a, mut b) = (i, j);
        while a < len1 && b < len2 && eq(a, b) {
            a += 1;
            b += 1;
        }
        a - i
    };
    // X-drop: the best score some distances back, as BLAST looks it up
    let xo = (xdrop + mc / 2) / (mc + mmc) + 1;
    let index = ffm(0, 0);
    let mut out = Half { dist: 0, q: index, s: index, seed: Seed { q: 0, s: 0, len: index } };
    if index == len1 || index == len2 {
        if let Some(b) = block {
            b.add(Edit::Sub, index);
        }
        return out;
    }
    let trace = block.is_some();
    // by score only BLAST keeps two rows, the next reusing the one before
    let at = |d: i32| if trace { d as usize } else { (d % 2) as usize };
    if rows.len() < 2 {
        rows.resize_with(2, Row::default);
    }
    rows[0].reset(-3, 3);
    rows[1].reset(-3, 3);
    // ms[i] is BLAST's max_score[i - xo]; the first xo are 0
    ms.clear();
    ms.resize(xo as usize, 0);
    // diagonals are numbered from the start's, 0 (BLAST's diag_origin)
    rows[0].set(0, index);
    ms.push(index * mc);
    let (mut lower, mut upper) = (-1i32, 1i32);
    let (mut end1, mut end2) = (false, false);
    let mut longest = index;
    let (mut best_dist, mut best_diag) = (0, 0);
    let mut d = 1i32;
    loop {
        let (tl, tu) = (lower, upper);
        let (pi, ci) = (at(d - 1), at(d));
        {
            let prev = &mut rows[pi];
            prev.set(lower - 1, INVALID);
            prev.set(lower, INVALID);
            prev.set(upper, INVALID);
            prev.set(upper + 1, INVALID);
        }
        let xs = ms[d as usize] + (mc + mmc) * d - xdrop;
        let xs = (xs as f64 / (mc / 2) as f64).ceil() as i32;
        let (mut extent, mut c_s2, mut c_diag) = (0, 0, 0);
        for k in tl..=tu {
            let prev = &rows[pi];
            let s2 = (prev.get(k + 1).max(prev.get(k)) + 1).max(prev.get(k - 1));
            let s1 = s2 + k;
            if s2 < 0 || s1 + s2 < xs {
                if k == lower {
                    lower += 1;
                } else {
                    rows[ci].set(k, INVALID);
                }
                continue;
            }
            upper = k;
            let n = ffm(s1, s2);
            if n > longest {
                out.seed = Seed { q: s1, s: s2, len: n };
                longest = n;
            }
            let (s1, s2) = (s1 + n, s2 + n);
            rows[ci].set(k, s2);
            if s1 + s2 > extent {
                extent = s1 + s2;
                c_s2 = s2;
                c_diag = k;
            }
            if s2 == len2 {
                lower = k + 1;
                end2 = true;
            }
            if s1 == len1 {
                upper = k - 1;
                end1 = true;
            }
        }
        let score = extent * (mc / 2) - d * (mc + mmc);
        let prev_best = ms[(d - 1 + xo) as usize];
        if score >= prev_best {
            ms.push(score);
            best_dist = d;
            best_diag = c_diag;
            out.s = c_s2;
            out.q = c_s2 + c_diag;
        } else {
            ms.push(prev_best);
        }
        if lower > upper {
            break;
        }
        if !end2 {
            lower -= 1;
        }
        if !end1 {
            upper += 1;
        }
        let ni = at(d + 1);
        if rows.len() <= ni {
            rows.resize_with(ni + 1, Row::default);
        }
        rows[ni].reset(lower - 2, upper + 4);
        d += 1;
    }
    out.dist = best_dist;
    if let Some(b) = block {
        // back from the best distance: at each, the step that reached
        // furthest into the subject
        let (mut d, mut diag, mut s2) = (best_dist, best_diag, out.s);
        while d > 0 {
            let r = &rows[d as usize - 1];
            let (a, m, c) = (r.get(diag - 1), r.get(diag), r.get(diag + 1));
            let (nd, ns) = if a > m.max(c) {
                (diag - 1, a)
            } else if m > c {
                (diag, m)
            } else {
                (diag + 1, c)
            };
            // (a run of no substitutions adds nothing)
            if nd == diag {
                b.add(Edit::Sub, (s2 - ns).max(0));
            } else if nd < diag {
                b.add(Edit::Sub, (s2 - ns).max(0));
                b.add(Edit::Ins, 1);
            } else {
                b.add(Edit::Sub, (s2 - ns - 1).max(0));
                b.add(Edit::Del, 1);
            }
            d -= 1;
            diag = nd;
            s2 = ns;
        }
        b.add(Edit::Sub, rows[0].get(0));
    }
    out
}

/// `Blast_PrelimEditBlockToGapEditScript`: the left extension's path as
/// it is (its traceback ran from its far end, the alignment's start),
/// then the right one's reversed, the two runs where they meet joined if
/// of one kind.
fn edit_script(rev: &[(Edit, i32)], fwd: &[(Edit, i32)]) -> Vec<(Edit, i32)> {
    let mut esp = rev.to_vec();
    let mut rest = fwd.iter().rev();
    if let (Some(f), Some(r)) = (fwd.last(), esp.last_mut())
        && f.0 == r.0
    {
        r.1 += f.1;
        rest.next();
    }
    esp.extend(rest);
    esp
}

/// `s_UpdateEditScript`: moves `bf` matches found before run `pos` of
/// substitutions, and `af` after it, into it, taking them out of the
/// operations around it.
fn update_edit_script(esp: &mut [(Edit, i32)], pos: usize, bf: i32, af: i32) {
    let size = esp.len() as isize;
    let pos = pos as isize;
    let take = |op: Edit, n: i32, qd: &mut i32, sd: &mut i32| match op {
        Edit::Sub => {
            *qd -= n;
            *sd -= n;
        }
        Edit::Ins => *qd -= n,
        Edit::Del => *sd -= n,
    };
    if bf > 0 {
        let (mut op, mut qd, mut sd) = (pos, bf, bf);
        loop {
            op -= 1;
            if op < 0 {
                return;
            }
            let (o, n) = esp[op as usize];
            take(o, n, &mut qd, &mut sd);
            if !(qd > 0 || sd > 0) {
                break;
            }
        }
        esp[op as usize] = (Edit::Sub, -qd.max(sd));
        op += 1;
        while op < pos - 1 {
            esp[op as usize].1 = 0;
            op += 1;
        }
        esp[pos as usize].1 += bf;
        qd -= sd;
        esp[pos as usize - 1] = if qd > 0 { (Edit::Del, qd) } else { (Edit::Ins, -qd) };
    }
    if af > 0 {
        let (mut op, mut qd, mut sd) = (pos, af, af);
        loop {
            op += 1;
            if op >= size {
                return;
            }
            let (o, n) = esp[op as usize];
            take(o, n, &mut qd, &mut sd);
            if !(qd > 0 || sd > 0) {
                break;
            }
        }
        esp[op as usize] = (Edit::Sub, -qd.max(sd));
        op -= 1;
        while op > pos + 1 {
            esp[op as usize].1 = 0;
            op -= 1;
        }
        esp[pos as usize].1 += af;
        qd -= sd;
        esp[pos as usize + 1] = if qd > 0 { (Edit::Del, qd) } else { (Edit::Ins, -qd) };
    }
}

/// `s_RebuildEditScript`: drops empty operations, joins runs of one kind,
/// and nets a gap in one sequence against a gap in the other next to it.
fn rebuild(esp: &mut Vec<(Edit, i32)>) {
    let mut j: isize = -1;
    for i in 0..esp.len() {
        if esp[i].1 == 0 {
            continue;
        }
        if j >= 0 && esp[i].0 == esp[j as usize].0 {
            esp[j as usize].1 += esp[i].1;
        } else if j == -1 || esp[i].0 == Edit::Sub || esp[j as usize].0 == Edit::Sub {
            j += 1;
            esp[j as usize] = esp[i];
        } else {
            // two gaps of different kinds in a row (BLAST writes before the
            // script's start if the first operation is such a gap; never
            // seen, and left alone here)
            let ju = j as usize;
            let d = esp[ju].1 - esp[i].1;
            if d > 0 {
                if ju > 0 {
                    esp[ju - 1].1 += esp[i].1;
                }
                esp[ju].1 = d;
            } else if d < 0 {
                if j == 0 && i as isize - j > 0 {
                    esp[0].0 = Edit::Sub;
                    j += 1;
                } else if ju > 0 {
                    esp[ju - 1].1 += esp[ju].1;
                }
                esp[j as usize] = (esp[i].0, -d);
            } else {
                if ju > 0 {
                    esp[ju - 1].1 += esp[ju].1;
                }
                j -= 1;
            }
        }
    }
    esp.truncate((j + 1) as usize);
}

/// `s_ReduceGaps`: grows each run of 12 or more substitutions over the
/// exact matches beside it, and replaces a gap, a short run of
/// substitutions and a gap in the other sequence by substitutions where
/// that matches no fewer letters. `qa` and `sa` read the query and the
/// subject (raw codes; outside them, values that match nothing); the
/// alignment runs from `start` to `end` (query and subject positions).
fn reduce_gaps(esp: &mut Vec<(Edit, i32)>, qa: impl Fn(i64) -> i32, sa: impl Fn(i64) -> i32, start: (i64, i64), end: (i64, i64)) {
    let ((q, s), (qf, sf)) = (start, end);
    let (mut q1, mut s1) = (q, s);
    for i in 0..esp.len() {
        let (op, n) = esp[i];
        if n == 0 {
            continue;
        }
        match op {
            Edit::Sub if n >= 12 => {
                let mut nm1 = 1i64;
                if i > 0 {
                    while q1 - nm1 >= q && qa(q1 - nm1) == sa(s1 - nm1) {
                        nm1 += 1;
                    }
                }
                q1 += n as i64;
                s1 += n as i64;
                let mut nm2 = 0;
                if i < esp.len() - 1 {
                    // BLAST's `(*(q1++) == *(s1++))`: both step past a
                    // mismatch too
                    while q1 + 1 < qf && s1 + 1 < sf {
                        let same = qa(q1) == sa(s1);
                        q1 += 1;
                        s1 += 1;
                        if !same {
                            break;
                        }
                        nm2 += 1;
                    }
                }
                if nm1 > 1 || nm2 > 0 {
                    update_edit_script(esp, i, nm1 as i32 - 1, nm2);
                }
                q1 -= 1;
                s1 -= 1;
            }
            Edit::Sub => {
                q1 += n as i64;
                s1 += n as i64;
            }
            Edit::Ins => q1 += n as i64,
            Edit::Del => s1 += n as i64,
        }
    }
    rebuild(esp);
    let (mut q, mut s) = (q, s);
    for i in 0..esp.len() {
        if esp[i].0 == Edit::Sub {
            q += esp[i].1 as i64;
            s += esp[i].1 as i64;
            continue;
        }
        if i > 1 && esp[i].0 != esp[i - 2].0 && esp[i - 2].1 > 0 {
            let d = esp[i].1 + esp[i - 1].1 + esp[i - 2].1;
            if d == 3 {
                esp[i - 2].1 = 0;
                esp[i - 1].1 = 2;
                esp[i].1 = 0;
                if esp[i].0 == Edit::Ins {
                    q += 1;
                } else {
                    s += 1;
                }
            } else if d < 12 {
                let (mut nm1, mut nm2) = (0, 0);
                let d = esp[i].1.min(esp[i - 2].1);
                let mid = esp[i - 1].1 as i64;
                q -= mid;
                s -= mid;
                let (mut q1, mut s1) = (q, s);
                if esp[i].0 == Edit::Ins {
                    s -= d as i64;
                } else {
                    q -= d as i64;
                }
                for _ in 0..mid {
                    if qa(q1) == sa(s1) {
                        nm1 += 1;
                    }
                    if qa(q) == sa(s) {
                        nm2 += 1;
                    }
                    q1 += 1;
                    s1 += 1;
                    q += 1;
                    s += 1;
                }
                for _ in 0..d {
                    if qa(q) == sa(s) {
                        nm2 += 1;
                    }
                    q += 1;
                    s += 1;
                }
                if nm2 >= nm1 - d {
                    esp[i - 2].1 -= d;
                    esp[i - 1].1 += d;
                    esp[i].1 -= d;
                } else {
                    q = q1;
                    s = s1;
                }
            }
        }
        if esp[i].0 == Edit::Ins {
            q += esp[i].1 as i64;
        } else {
            s += esp[i].1 as i64;
        }
    }
    rebuild(esp);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn codes(s: &str) -> Vec<u8> {
        s.bytes().map(|b| super::super::score::FROM_LETTER[b as usize]).collect()
    }

    /// Identical sequences: one run of substitutions, the score all
    /// matches; the start estimate in the middle of the run.
    #[test]
    fn identical() {
        let q = codes("ACGTTGCAAGGCTTACGATCGATCGGATCCATGCATGCAAGT");
        let mut g = Greedy::default();
        let r = g.extend(&q, &q, 0, 20, 20, (0, q.len() as i64), 13, (1, -2), true);
        assert_eq!((r.q0, r.q1, r.s0, r.s1), (0, q.len() as i64, 0, q.len() as i64));
        assert_eq!(r.score, q.len() as i32);
        assert_eq!(r.ops, vec![(Edit::Sub, q.len() as u32)]);
        let r = g.extend(&q, &q, 0, 20, 20, (0, q.len() as i64), 13, (1, -2), false);
        assert_eq!(r.score, q.len() as i32);
        assert_eq!((r.seed_q, r.seed_s), (31, 31));
    }

    /// One letter deleted from the subject: a gap of one in the path,
    /// scored (40 + 39) / 2 - 3 = 36.
    #[test]
    fn one_gap() {
        let q = codes("ACGTTGCAAGGCTTACGATCGATCGGATCCATGCATGCAA");
        let mut s = q.clone();
        s.remove(25);
        let mut g = Greedy::default();
        let r = g.extend(&q, &s, 0, 5, 5, (0, s.len() as i64), 13, (1, -2), true);
        assert_eq!((r.q0, r.q1, r.s0, r.s1), (0, 40, 0, 39));
        assert_eq!(r.score, 36);
        let (qn, sn) = r.ops.iter().fold((0, 0), |(a, b), &(op, n)| match op {
            Edit::Sub => (a + n, b + n),
            Edit::Ins => (a + n, b),
            Edit::Del => (a, b + n),
        });
        assert_eq!((qn, sn), (40, 39));
        assert_eq!(r.ops.iter().filter(|o| o.0 == Edit::Ins).map(|o| o.1).sum::<u32>(), 1);
    }

    /// Two gaps of different kinds around a short run are netted against
    /// each other where that matches no fewer letters.
    #[test]
    fn rebuild_joins_and_nets() {
        let mut esp = vec![(Edit::Sub, 5), (Edit::Sub, 0), (Edit::Sub, 3), (Edit::Del, 2), (Edit::Ins, 3), (Edit::Sub, 4)];
        rebuild(&mut esp);
        assert_eq!(esp, vec![(Edit::Sub, 10), (Edit::Ins, 1), (Edit::Sub, 4)]);
    }
}
