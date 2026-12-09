//! The alignment routines of blastn's extension stages, ported from BLAST+
//! (`na_ungapped.c` and `blast_gapalign.c`, a United States government work
//! in the public domain): exact ungapped X-drop extension, gapped X-drop
//! extension by score only, gapped X-drop extension with traceback
//! (`ALIGN_EX`), and the choice of where a traceback starts.
//!
//! The gapped routines align letters `A_1..A_m` (rows) with `B_1..B_n`
//! (columns) from a fixed start before `A_1` and `B_1`, given as functions
//! from 1-based index to blastna code, so one routine serves both
//! directions. Their loops, tie-breaking and quirks follow BLAST's line by
//! line: the alignments found are BLAST's.

use super::score::Matrix;

/// BLAST's `MININT`: low enough to lose, far enough from `i32::MIN` not to
/// overflow when a score is added.
pub(crate) const MININT: i32 = i32::MIN / 2;

// traceback states (`SCRIPT_*` in blast_gapalign.c)
const SUB: u8 = 3;
const GAP_IN_A: u8 = 0;
const GAP_IN_B: u8 = 6;
const OP_MASK: u8 = 7;
const EXTEND_GAP_A: u8 = 0x10;
const EXTEND_GAP_B: u8 = 0x40;

/// An alignment step in BLAST's terms, with the query as A and the subject
/// as B.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Edit {
    /// a query letter against a subject letter
    Sub,
    /// a subject letter against a gap (`eGapAlignDel`)
    Del,
    /// a query letter against a gap (`eGapAlignIns`)
    Ins,
}

/// The result of an ungapped extension: where it starts in the query and
/// subject, its length and score.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Ungapped {
    pub q: usize,
    pub s: usize,
    pub len: usize,
    pub score: i32,
}

/// `s_NuclUngappedExtendExact`: extends a word hit starting at `q[qo]`,
/// `s[so]` to the left (from the letters before it) and to the right
/// (from the word's first letter), each until the score falls more than `x`
/// below the best; to the right, also once it would turn negative.
pub(crate) fn ungapped(q: &[u8], s: &[u8], qo: usize, so: usize, m: &Matrix, x: i32) -> Ungapped {
    ungapped_from(q, s, qo, so, m, x, 0)
}

/// [`ungapped`] when the first `known` letters from `q[qo]`, `s[so]` are
/// known to be the same a, c, g or t in both (a contiguous word hit's):
/// each adds the match score, as the loop would. The loops mask each
/// letter with 15, which changes none (every code is below 16) but spares
/// the matrix's bounds checks; most extensions are of random word hits and
/// end within a few letters, so these few instructions are much of
/// blastn-short's time.
#[inline]
pub(crate) fn ungapped_from(q: &[u8], s: &[u8], qo: usize, so: usize, m: &Matrix, x: i32, known: usize) -> Ungapped {
    let xneg = -x;
    let mut score = 0;
    let mut sum = 0;
    let mut q_beg = qo;
    for (k, (&a, &b)) in q[..qo].iter().rev().zip(s[..so].iter().rev()).enumerate() {
        sum += m[(a & 15) as usize][(b & 15) as usize];
        if sum > 0 {
            q_beg = qo - 1 - k;
            score += sum;
            sum = 0;
        } else if sum < xneg {
            break;
        }
    }
    let mut q_end = qo + known;
    let mut x_cur = xneg;
    if known > 0 {
        score += known as i32 * m[0][0];
        x_cur = (-score).max(xneg);
    }
    sum = 0;
    for (k, (&a, &b)) in q[q_end..].iter().zip(&s[so + known..]).enumerate() {
        sum += m[(a & 15) as usize][(b & 15) as usize];
        if sum > 0 {
            q_end = qo + known + k + 1;
            score += sum;
            x_cur = (-score).max(xneg);
            sum = 0;
        } else if sum < x_cur {
            break;
        }
    }
    Ungapped { q: q_beg, s: so - (qo - q_beg), len: q_end - q_beg, score }
}

/// `nucl_score_table`: the score of four letters packed two bits each,
/// indexed by query byte XOR subject byte (a group of two bits that is not
/// zero is a mismatch).
pub(crate) fn approx_table(reward: i32, penalty: i32) -> [i32; 256] {
    let mut t = [0; 256];
    for (i, v) in t.iter_mut().enumerate() {
        *v = (0..4).map(|k| if (i >> (2 * k)) & 3 != 0 { penalty } else { reward }).sum();
    }
    t
}

/// The approximate first pass of `s_NuclUngappedExtend`: the score of an
/// ungapped extension of the word hit at query `q_off`, subject `s_off`,
/// taken four letters at a time from the first subject offset at or after
/// `s_off` that is a multiple of 4, to the left and to the right, each way
/// until its sum falls more than `x` below zero. Offsets are BLAST's: `q`
/// holds all query strands as BLAST concatenates them (strands apart by a
/// sentinel, no sentinel at either end), so a block may take letters of
/// the next strand, as BLAST's does; subject offsets count from the start
/// of the BLAST chunk, `s_len` long, of which `s` holds the letters from
/// `base`. Query letters are packed as BLAST packs them, codes above 3
/// spilling into their neighbours' bits; a subject ambiguity code is read
/// as its two low bits (BLAST reads a random base there).
#[allow(clippy::too_many_arguments)]
pub(crate) fn ungapped_approx(q: &[u8], q_off: usize, s: &[u8], base: usize, s_off: usize, s_len: usize, table: &[i32; 256], x: i32) -> i32 {
    let xneg = -x;
    let pad = (4 - s_off % 4) % 4;
    let (q_ext, s_ext) = (q_off + pad, s_off + pad);
    let qb = |i: usize| ((q[i] as u32) << 6 | (q[i + 1] as u32) << 4 | (q[i + 2] as u32) << 2 | q[i + 3] as u32) as u8;
    let sb = |r: usize| {
        let i = r - base;
        ((s[i] & 3) << 6) | ((s[i + 1] & 3) << 4) | ((s[i + 2] & 3) << 2) | (s[i + 3] & 3)
    };
    let (mut score, mut sum) = (0, 0);
    // to the left (the buffer reaches as far as an extension can)
    let n = (q_ext.min(s_ext) / 4).min(s_ext.saturating_sub(base) / 4);
    for i in 1..=n {
        sum += table[(qb(q_ext - 4 * i) ^ sb(s_ext - 4 * i)) as usize];
        if sum > 0 {
            score += sum;
            sum = 0;
        }
        if sum < xneg {
            break;
        }
    }
    // to the right, from the same offsets
    let n = (q.len().saturating_sub(q_ext).min(s_len.saturating_sub(s_ext)) / 4).min((base + s.len()).saturating_sub(s_ext) / 4);
    sum = 0;
    for i in 0..n {
        sum += table[(qb(q_ext + 4 * i) ^ sb(s_ext + 4 * i)) as usize];
        if sum > 0 {
            score += sum;
            sum = 0;
        }
        if sum < xneg {
            break;
        }
    }
    score
}

/// Working memory for the gapped routines, reused between calls.
#[derive(Default)]
pub(crate) struct Dp {
    /// the first port's columns (tests only)
    #[cfg(test)]
    best: Vec<i32>,
    #[cfg(test)]
    best_gap: Vec<i32>,
    /// the columns of [`Dp::score_only`] and [`Dp::traceback`], best and gap
    /// scores side by side
    cells: Vec<Cell>,
    script: Vec<u8>,
    /// where each row's traceback states start in `script`, and the column
    /// of the first
    row_base: Vec<usize>,
    row_first: Vec<usize>,
}

/// A column of [`Dp::score_only`]: its best score, and its best ending in
/// a gap (BLAST's `BlastGapDP`).
#[derive(Clone, Copy, Default)]
struct Cell {
    best: i32,
    gap: i32,
}

const DEAD: Cell = Cell { best: MININT, gap: MININT };

#[cfg(test)]
fn grow(best: &mut Vec<i32>, gap: &mut Vec<i32>, n: usize) {
    if best.len() < n {
        let n = n.max(2 * best.len());
        best.resize(n, MININT);
        gap.resize(n, MININT);
    }
}

impl Dp {
    /// [`Dp::score_only`] as first ported, with B as a function: the
    /// reference the tests hold the faster loop to.
    #[cfg(test)]
    #[allow(clippy::too_many_arguments)]
    pub fn score_only_ref(
        &mut self,
        m: usize,
        n: usize,
        a: impl Fn(usize) -> u8,
        b: impl Fn(usize) -> u8,
        mat: &Matrix,
        open: i32,
        extend: i32,
        x: i32,
    ) -> (i32, usize, usize) {
        let goe = open + extend;
        let x = x.max(goe);
        if n == 0 || m == 0 {
            return (0, 0, 0);
        }
        let extra = if extend > 0 { (x / extend + 3) as usize } else { n + 3 };
        let (best_v, gap_v) = (&mut self.best, &mut self.best_gap);
        grow(best_v, gap_v, extra + 3);
        let mut score = -goe;
        best_v[0] = 0;
        gap_v[0] = -goe;
        let mut i = 1;
        while i <= n {
            if score < -x {
                break;
            }
            best_v[i] = score;
            gap_v[i] = score - goe;
            score -= extend;
            i += 1;
        }
        let mut b_size = i;
        let mut best = 0;
        let (mut a_off, mut b_off) = (0, 0);
        let mut first_b = 0;
        for ai in 1..=m {
            grow(best_v, gap_v, b_size + extra + 3);
            let row = &mat[a(ai) as usize];
            let mut score = MININT;
            let mut gap_row = MININT;
            let mut last_b = first_b;
            // as in BLAST, moving first_b inside the row affects the next row
            #[allow(clippy::mut_range_bound)]
            for bi in first_b..b_size {
                let gap_col = gap_v[bi];
                let next = if bi < n { best_v[bi] + row[b(bi + 1) as usize] } else { MININT };
                if score < gap_col {
                    score = gap_col;
                }
                if score < gap_row {
                    score = gap_row;
                }
                if best - score > x {
                    if bi == first_b {
                        first_b += 1;
                    } else {
                        best_v[bi] = MININT;
                    }
                } else {
                    last_b = bi;
                    if score > best {
                        best = score;
                        a_off = ai;
                        b_off = bi;
                    }
                    gap_row -= extend;
                    let gc = gap_col - extend;
                    gap_v[bi] = (score - goe).max(gc);
                    gap_row = (score - goe).max(gap_row);
                    best_v[bi] = score;
                }
                score = next;
            }
            if first_b == b_size {
                break;
            }
            if last_b + 1 < b_size {
                b_size = last_b + 1;
            } else {
                while gap_row >= best - x && b_size <= n {
                    best_v[b_size] = gap_row;
                    gap_v[b_size] = gap_row - goe;
                    gap_row -= extend;
                    b_size += 1;
                }
            }
            if b_size <= n {
                best_v[b_size] = MININT;
                gap_v[b_size] = MININT;
                b_size += 1;
            }
        }
        (best, a_off, b_off)
    }

    /// [`Dp::traceback`] as first ported, with B as a function: the
    /// reference the tests hold the faster loop to.
    #[cfg(test)]
    #[allow(clippy::too_many_arguments)]
    pub fn traceback_ref(
        &mut self,
        m: usize,
        n: usize,
        a: impl Fn(usize) -> u8,
        b: impl Fn(usize) -> u8,
        mat: &Matrix,
        open: i32,
        extend: i32,
        x: i32,
        ops: &mut Vec<Edit>,
    ) -> (i32, usize, usize) {
        let goe = open + extend;
        let x = x.max(goe);
        if n == 0 || m == 0 {
            return (0, 0, 0);
        }
        let extra = if extend > 0 { (x / extend + 3) as usize } else { n + 3 };
        let Dp { best: best_v, best_gap: gap_v, script, row_base, row_first, .. } = self;
        grow(best_v, gap_v, extra + 3);
        script.clear();
        row_base.clear();
        row_first.clear();
        // row 0
        script.resize(extra + 3, GAP_IN_A);
        row_base.push(0);
        row_first.push(0);
        let mut score = -goe;
        best_v[0] = 0;
        gap_v[0] = -goe;
        let mut i = 1;
        while i <= n {
            if score < -x {
                break;
            }
            best_v[i] = score;
            gap_v[i] = score - goe;
            score -= extend;
            script[i] = GAP_IN_A;
            i += 1;
        }
        script.truncate(i + 1);
        let mut b_size = i;
        let mut best = 0;
        let (mut a_off, mut b_off) = (0, 0);
        let mut first_b = 0;
        for ai in 1..=m {
            grow(best_v, gap_v, b_size + extra + 3);
            let base = script.len();
            let orig_first = first_b;
            script.resize(base + (b_size - first_b) + extra + 3, 0);
            row_base.push(base);
            row_first.push(first_b);
            // script index of column bi in this row: base + bi - orig_first
            let row = &mat[a(ai) as usize];
            let mut score = MININT;
            let mut gap_row = MININT;
            let mut last_b = first_b;
            let mut bi = first_b;
            while bi < b_size {
                let gap_col = gap_v[bi];
                let next = if bi < n { best_v[bi] + row[b(bi + 1) as usize] } else { MININT };
                let mut st = SUB;
                if score < gap_col {
                    st = GAP_IN_B;
                    score = gap_col;
                }
                if score < gap_row {
                    st = GAP_IN_A;
                    score = gap_row;
                }
                if best - score > x {
                    if first_b == bi {
                        first_b += 1;
                    } else {
                        best_v[bi] = MININT;
                    }
                } else {
                    last_b = bi;
                    if score > best {
                        best = score;
                        a_off = ai;
                        b_off = bi;
                    }
                    gap_row -= extend;
                    let gc = gap_col - extend;
                    if gc < score - goe {
                        gap_v[bi] = score - goe;
                    } else {
                        gap_v[bi] = gc;
                        st += EXTEND_GAP_B;
                    }
                    if gap_row < score - goe {
                        gap_row = score - goe;
                    } else {
                        st += EXTEND_GAP_A;
                    }
                    best_v[bi] = score;
                }
                score = next;
                script[base + bi - orig_first] = st;
                bi += 1;
            }
            if first_b == b_size {
                break;
            }
            if last_b + 1 < b_size {
                b_size = last_b + 1;
            } else {
                while gap_row >= best - x && b_size <= n {
                    best_v[b_size] = gap_row;
                    gap_v[b_size] = gap_row - goe;
                    gap_row -= extend;
                    let k = base + b_size - orig_first;
                    if k >= script.len() {
                        script.resize(k + extra + 3, 0);
                    }
                    script[k] = GAP_IN_A;
                    b_size += 1;
                }
            }
            script.truncate(base + bi.max(b_size) - orig_first + 1);
            if b_size <= n {
                best_v[b_size] = MININT;
                gap_v[b_size] = MININT;
                b_size += 1;
            }
        }
        // walk back from the best cell
        let (mut ai, mut bi) = (a_off, b_off);
        let mut st = SUB;
        while ai > 0 || bi > 0 {
            let next = script[row_base[ai] + bi - row_first[ai]];
            st = match st {
                GAP_IN_A if next & EXTEND_GAP_A != 0 => GAP_IN_A,
                GAP_IN_B if next & EXTEND_GAP_B != 0 => GAP_IN_B,
                _ => next & OP_MASK,
            };
            match st {
                GAP_IN_A => {
                    bi -= 1;
                    ops.push(Edit::Del);
                }
                GAP_IN_B => {
                    ai -= 1;
                    ops.push(Edit::Ins);
                }
                _ => {
                    ai -= 1;
                    bi -= 1;
                    ops.push(Edit::Sub);
                }
            }
        }
        (best, a_off, b_off)
    }
}

impl Dp {
    /// Gapped X-drop extension by score only (`s_BlastAlignPackedNucl`,
    /// the same loop as `Blast_SemiGappedAlign` without traceback): A is
    /// given by `a(1..=m)`, B is the slice `b` (`B_j` is `b[j - 1]`).
    /// Returns the best score and how many letters of A and of B it covers.
    #[allow(clippy::too_many_arguments)]
    pub fn score_only(
        &mut self,
        m: usize,
        a: impl Fn(usize) -> u8,
        b: &[u8],
        mat: &Matrix,
        open: i32,
        extend: i32,
        x: i32,
    ) -> (i32, usize, usize) {
        let n = b.len();
        let goe = open + extend;
        let x = x.max(goe);
        if n == 0 || m == 0 {
            return (0, 0, 0);
        }
        // columns 0..=n are all a row can reach
        let cells = &mut self.cells;
        if cells.len() < n + 2 {
            cells.resize((n + 2).max(2 * cells.len()), DEAD);
        }
        let mut score = -goe;
        cells[0] = Cell { best: 0, gap: -goe };
        let mut i = 1;
        while i <= n {
            if score < -x {
                break;
            }
            cells[i] = Cell { best: score, gap: score - goe };
            score -= extend;
            i += 1;
        }
        let mut b_size = i;
        let mut best = 0;
        let (mut a_off, mut b_off) = (0, 0);
        let mut first_b = 0;
        for ai in 1..=m {
            let row = &mat[(a(ai) & 15) as usize];
            let start = first_b;
            let row_cells = &mut cells[start..b_size];
            // the columns with a letter of B: all but column n
            let letters = &b[start.min(n)..b_size.min(n)];
            let mut score = MININT;
            // the row's first columns that drop out: the next row starts
            // after them (they are left as they are, as in BLAST)
            let mut k = 0;
            while k < row_cells.len() {
                let c = row_cells[k];
                if best - score.max(c.gap) <= x {
                    break;
                }
                score = c.best + letters.get(k).map_or(0, |&l| row[(l & 15) as usize]);
                k += 1;
            }
            first_b = start + k;
            if k == row_cells.len() {
                break;
            }
            // the rest: a column that drops out is set to MININT and keeps
            // its gap score; written without branches, as the X-drop test
            // is hard to predict at the band's edges
            let best_before = best;
            let mut gap_row = MININT;
            let mut last_b = k;
            let mut row_b_off = 0;
            let with_letter = letters.len();
            let mut step = |c: &mut Cell, kk: usize, score: i32| {
                let gap_col = c.gap;
                let s = score.max(gap_col).max(gap_row);
                let live = best - s <= x;
                if s > best {
                    best = s;
                    row_b_off = kk;
                }
                last_b = if live { kk } else { last_b };
                let mask = -(live as i32);
                c.gap = (((s - goe).max(gap_col - extend)) & mask) | (gap_col & !mask);
                gap_row = (((s - goe).max(gap_row - extend)) & mask) | (gap_row & !mask);
                c.best = (s & mask) | (MININT & !mask);
            };
            for kk in k..with_letter {
                let c = &mut row_cells[kk];
                let next = c.best + row[(letters[kk] & 15) as usize];
                step(c, kk, score);
                score = next;
            }
            if with_letter < row_cells.len() {
                step(&mut row_cells[with_letter], with_letter, score);
            }
            if best > best_before {
                a_off = ai;
                b_off = start + row_b_off;
            }
            let last_b = start + last_b;
            if last_b + 1 < b_size {
                b_size = last_b + 1;
            } else {
                while gap_row >= best - x && b_size <= n {
                    cells[b_size] = Cell { best: gap_row, gap: gap_row - goe };
                    gap_row -= extend;
                    b_size += 1;
                }
            }
            if b_size <= n {
                cells[b_size] = DEAD;
                b_size += 1;
            }
        }
        (best, a_off, b_off)
    }

    /// Gapped X-drop extension with traceback (`ALIGN_EX`), A and B as for
    /// [`Dp::score_only`]. Returns what that does and appends the path to
    /// `ops`, from the far end back to the start.
    #[allow(clippy::too_many_arguments)]
    pub fn traceback(
        &mut self,
        m: usize,
        a: impl Fn(usize) -> u8,
        b: &[u8],
        mat: &Matrix,
        open: i32,
        extend: i32,
        x: i32,
        ops: &mut Vec<Edit>,
    ) -> (i32, usize, usize) {
        let n = b.len();
        let goe = open + extend;
        let x = x.max(goe);
        if n == 0 || m == 0 {
            return (0, 0, 0);
        }
        let extra = if extend > 0 { (x / extend + 3) as usize } else { n + 3 };
        let Dp { cells, script, row_base, row_first, .. } = self;
        // columns 0..=n are all a row can reach
        if cells.len() < n + 2 {
            cells.resize((n + 2).max(2 * cells.len()), DEAD);
        }
        script.clear();
        row_base.clear();
        row_first.clear();
        // row 0
        script.resize(extra + 3, GAP_IN_A);
        row_base.push(0);
        row_first.push(0);
        let mut score = -goe;
        cells[0] = Cell { best: 0, gap: -goe };
        let mut i = 1;
        while i <= n {
            if score < -x {
                break;
            }
            cells[i] = Cell { best: score, gap: score - goe };
            score -= extend;
            script[i] = GAP_IN_A;
            i += 1;
        }
        script.truncate(i + 1);
        let mut b_size = i;
        let mut best = 0;
        let (mut a_off, mut b_off) = (0, 0);
        let mut first_b = 0;
        for ai in 1..=m {
            let base = script.len();
            let start = first_b;
            script.resize(base + (b_size - start) + extra + 3, 0);
            row_base.push(base);
            row_first.push(start);
            // the state of column bi in this row is script[base + bi - start]
            let row = &mat[(a(ai) & 15) as usize];
            let row_cells = &mut cells[start..b_size];
            let states = &mut script[base..base + (b_size - start)];
            // the columns with a letter of B: all but column n
            let letters = &b[start.min(n)..b_size.min(n)];
            let mut score = MININT;
            // the row's first columns that drop out: the next row starts
            // after them (their scores are left as they are, as in BLAST)
            let mut k = 0;
            while k < row_cells.len() {
                let c = row_cells[k];
                states[k] = if score < c.gap { GAP_IN_B } else { SUB };
                if best - score.max(c.gap) <= x {
                    break;
                }
                score = c.best + letters.get(k).map_or(0, |&l| row[(l & 15) as usize]);
                k += 1;
            }
            first_b = start + k;
            if k == row_cells.len() {
                break;
            }
            // the rest, without branches as in score_only: a column that
            // drops out is set to MININT, keeps its gap score and leaves the
            // row's gap alone
            let best_before = best;
            let mut gap_row = MININT;
            let mut last_b = k;
            let mut row_b_off = 0;
            let with_letter = letters.len();
            let mut step = |c: &mut Cell, sv: &mut u8, kk: usize, score: i32| {
                let gap_col = c.gap;
                let mut st = if score < gap_col { GAP_IN_B } else { SUB };
                let s = score.max(gap_col);
                st = if s < gap_row { GAP_IN_A } else { st };
                let s = s.max(gap_row);
                let live = best - s <= x;
                if s > best {
                    best = s;
                    row_b_off = kk;
                }
                last_b = if live { kk } else { last_b };
                let open_here = s - goe;
                let (gc, gr) = (gap_col - extend, gap_row - extend);
                let (ext_b, ext_a) = (gc >= open_here, gr >= open_here);
                let mask = -(live as i32);
                c.gap = (gc.max(open_here) & mask) | (gap_col & !mask);
                gap_row = (gr.max(open_here) & mask) | (gap_row & !mask);
                c.best = (s & mask) | (MININT & !mask);
                *sv = st + (live as u8) * ((ext_b as u8) * EXTEND_GAP_B + (ext_a as u8) * EXTEND_GAP_A);
            };
            for kk in k..with_letter {
                let c = &mut row_cells[kk];
                let next = c.best + row[(letters[kk] & 15) as usize];
                step(c, &mut states[kk], kk, score);
                score = next;
            }
            if with_letter < row_cells.len() {
                step(&mut row_cells[with_letter], &mut states[with_letter], with_letter, score);
            }
            if best > best_before {
                a_off = ai;
                b_off = start + row_b_off;
            }
            let last_b = start + last_b;
            let row_end = b_size;
            if last_b + 1 < b_size {
                b_size = last_b + 1;
            } else {
                while gap_row >= best - x && b_size <= n {
                    cells[b_size] = Cell { best: gap_row, gap: gap_row - goe };
                    gap_row -= extend;
                    let k = base + b_size - start;
                    if k >= script.len() {
                        script.resize(k + extra + 3, 0);
                    }
                    script[k] = GAP_IN_A;
                    b_size += 1;
                }
            }
            script.truncate(base + row_end.max(b_size) - start + 1);
            if b_size <= n {
                cells[b_size] = DEAD;
                b_size += 1;
            }
        }
        // walk back from the best cell
        let (mut ai, mut bi) = (a_off, b_off);
        let mut st = SUB;
        while ai > 0 || bi > 0 {
            let next = script[row_base[ai] + bi - row_first[ai]];
            st = match st {
                GAP_IN_A if next & EXTEND_GAP_A != 0 => GAP_IN_A,
                GAP_IN_B if next & EXTEND_GAP_B != 0 => GAP_IN_B,
                _ => next & OP_MASK,
            };
            match st {
                GAP_IN_A => {
                    bi -= 1;
                    ops.push(Edit::Del);
                }
                GAP_IN_B => {
                    ai -= 1;
                    ops.push(Edit::Ins);
                }
                _ => {
                    ai -= 1;
                    bi -= 1;
                    ops.push(Edit::Sub);
                }
            }
        }
        (best, a_off, b_off)
    }
}

/// `BlastGetStartForGappedAlignmentNucl`: keeps the start `(gq, gs)` if
/// more than 10 letters match around it; otherwise moves it into the
/// longest run of matches on the HSP's diagonal through it (to 7 letters
/// into the first run longer than 15). `q` is the query strand, `s` the
/// subject from position `s_base`; the HSP is `q0..q1`, `s0..s1` (subject
/// positions absolute).
#[allow(clippy::too_many_arguments)]
pub(crate) fn start_nucl(q: &[u8], s: &[u8], s_base: i64, q0: i64, q1: i64, s0: i64, s1: i64, gq: &mut i64, gs: &mut i64) {
    let qa = |i: i64| -> Option<u8> { (i >= 0 && (i as usize) < q.len()).then(|| q[i as usize]) };
    let sa = |i: i64| -> Option<u8> {
        let r = i - s_base;
        (r >= 0 && (r as usize) < s.len()).then(|| s[r as usize])
    };
    let mut run = 10;
    let mut score = -1;
    let (mut qi, mut si) = (*gq, *gs);
    while qi < q1 {
        let same = matches!((qa(qi), sa(si)), (Some(x), Some(y)) if x == y);
        qi += 1;
        si += 1;
        if !same {
            break;
        }
        score += 1;
        if score > run {
            return;
        }
    }
    let (mut qi, mut si) = (*gq, *gs);
    while qi >= 0 {
        let same = matches!((qa(qi), sa(si)), (Some(x), Some(y)) if x == y);
        qi -= 1;
        si -= 1;
        if !same {
            break;
        }
        score += 1;
        if score > run {
            return;
        }
    }
    run = (run as f64 * 1.5) as i64;
    let offset = (*gs - s0).min(*gq - q0);
    let q_start = *gq - offset;
    let s_start = *gs - offset;
    let q_len = (s1 - s_start).min(q1 - q_start);
    let mut max_score = 0;
    let mut max_offset = q_start;
    let mut score = 0;
    let mut matched = false;
    let mut prev = false;
    let mut index = q_start;
    while index < q_start + q_len {
        matched = matches!((qa(index), sa(index - q_start + s_start)), (Some(x), Some(y)) if x == y);
        if matched != prev {
            prev = matched;
            if matched {
                score = 1;
            } else if score > max_score {
                max_score = score;
                max_offset = index - score / 2;
            }
        } else if matched {
            score += 1;
            if score > run {
                max_offset = index - run / 2;
                *gq = max_offset;
                *gs = max_offset + s_start - q_start;
                return;
            }
        }
        index += 1;
    }
    if matched && score > max_score {
        max_score = score;
        max_offset = index - score / 2;
    }
    if max_score > 0 {
        *gq = max_offset;
        *gs = max_offset + s_start - q_start;
    }
}

#[cfg(test)]
mod tests {
    use super::super::score::{FROM_LETTER, Scoring};
    use super::*;

    fn codes(s: &str) -> Vec<u8> {
        s.bytes().map(|b| FROM_LETTER[b as usize]).collect()
    }

    /// Scores a path of edits from the start of `q` and `s`.
    fn path_score(q: &[u8], s: &[u8], ops: &[Edit], sc: &Scoring) -> i32 {
        let (mut i, mut j, mut total) = (0, 0, 0);
        let mut k = 0;
        while k < ops.len() {
            match ops[k] {
                Edit::Sub => {
                    total += sc.m[q[i] as usize][s[j] as usize];
                    i += 1;
                    j += 1;
                    k += 1;
                }
                op => {
                    let mut n = 0;
                    while k < ops.len() && ops[k] == op {
                        n += 1;
                        k += 1;
                    }
                    total -= sc.open + sc.extend * n;
                    if op == Edit::Del {
                        j += n as usize;
                    } else {
                        i += n as usize;
                    }
                }
            }
        }
        total
    }

    #[test]
    fn ungapped_extends_both_ways() {
        let sc = Scoring::blastn(2, -3, 5, 2);
        //                 word starts at 10 in both
        let q = codes("GGGGGACGTACGTACGTACGTACGTTTTTT");
        let s = codes("CCCCCACGTACGTACGTACGTACGTAAAAA");
        let u = ungapped(&q, &s, 10, 10, &sc.m, 22);
        assert_eq!((u.q, u.s, u.len, u.score), (5, 5, 20, 40));
    }

    /// The ungapped extension as BLAST writes it, letter by letter, for
    /// [`ungapped_from_is_blasts_loop`].
    fn ungapped_reference(q: &[u8], s: &[u8], qo: usize, so: usize, m: &Matrix, x: i32) -> Ungapped {
        let xneg = -x;
        let (mut score, mut sum, mut q_beg) = (0, 0, qo);
        for k in 1..=qo.min(so) {
            sum += m[q[qo - k] as usize][s[so - k] as usize];
            if sum > 0 {
                q_beg = qo - k;
                score += sum;
                sum = 0;
            } else if sum < xneg {
                break;
            }
        }
        let (mut q_end, mut x_cur) = (qo, xneg);
        sum = 0;
        for k in 0..(q.len() - qo).min(s.len() - so) {
            sum += m[q[qo + k] as usize][s[so + k] as usize];
            if sum > 0 {
                q_end = qo + k + 1;
                score += sum;
                x_cur = (-score).max(xneg);
                sum = 0;
            } else if sum < x_cur {
                break;
            }
        }
        Ungapped { q: q_beg, s: so - (qo - q_beg), len: q_end - q_beg, score }
    }

    /// [`ungapped_from`] gives what BLAST's loop gives, on random letters
    /// (all 16 codes in some cases, the sentinel among them) with runs of
    /// matches at the start, and with the start's matching a, c, g or t
    /// given as known.
    #[test]
    fn ungapped_from_is_blasts_loop() {
        let scorings = [Scoring::blastn(1, -3, 5, 2), Scoring::blastn(2, -3, 5, 2), Scoring::blastn(1, -2, 0, 0)];
        let mut st = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st % n
        };
        for case in 0..200_000u32 {
            let m = &scorings[case as usize % 3].m;
            let alpha = if case % 7 == 0 { 16 } else if case % 3 == 0 { 2 } else { 4 };
            let (ql, sl) = (1 + rnd(60) as usize, 1 + rnd(60) as usize);
            let mut q: Vec<u8> = (0..ql).map(|_| rnd(alpha) as u8).collect();
            let mut s: Vec<u8> = (0..sl).map(|_| rnd(alpha) as u8).collect();
            let (qo, so, x) = (rnd(ql as u64) as usize, rnd(sl as u64) as usize, 1 + rnd(30) as i32);
            for k in 0..rnd(12) as usize {
                if qo + k < ql && so + k < sl {
                    s[so + k] = q[qo + k];
                }
            }
            let (a, b) = (ungapped_reference(&q, &s, qo, so, m, x), ungapped_from(&q, &s, qo, so, m, x, 0));
            assert_eq!(a, b, "case {case}");
            let known = rnd(8) as usize;
            if qo + known <= ql && so + known <= sl {
                for k in 0..known {
                    let c = rnd(4) as u8;
                    (q[qo + k], s[so + k]) = (c, c);
                }
                let (a, b) = (ungapped_reference(&q, &s, qo, so, m, x), ungapped_from(&q, &s, qo, so, m, x, known));
                assert_eq!(a, b, "case {case}, {known} known");
            }
        }
    }

    /// Four letters scored at once: 2 for each pair of bits that is zero
    /// (a match), -3 for each that is not.
    #[test]
    fn approx_table_scores_four_letters() {
        let t = approx_table(2, -3);
        assert_eq!((t[0], t[0b11], t[0b0100_0001], t[0xff]), (8, 3, -2, -12));
    }

    /// The approximate extension takes whole blocks of four from the
    /// subject's first multiple of 4 at or after the word: from 12 here, 3
    /// blocks to the left and 7 to the right of 40 matching letters; then
    /// with a block of mismatches 8 letters in, the left stops there (it
    /// falls 12 below its best, more than x = 10) and the right goes on.
    #[test]
    fn approx_extension_takes_blocks_of_four() {
        let t = approx_table(2, -3);
        let q = codes("ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCTTTGA");
        assert_eq!(ungapped_approx(&q, 10, &q, 0, 10, q.len(), &t, 10), 80);
        let mut s = q.clone();
        for c in &mut s[4..8] {
            *c = (*c + 1) % 4;
        }
        assert_eq!(ungapped_approx(&q, 10, &s, 0, 10, s.len(), &t, 10), 8 + 56);
        // the subject held from 4 on, as from a later piece: the left
        // extension stops where the letters held do
        assert_eq!(ungapped_approx(&q, 10, &q[4..], 4, 10, q.len(), &t, 10), 16 + 56);
    }

    #[test]
    fn gapped_finds_a_deletion() {
        let sc = Scoring::blastn(2, -3, 5, 2);
        let q = codes("ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCTTTGACCA");
        // the subject has 3 extra letters after 20
        let s = codes("ACGTTGCAAGCTAGCTAGGAGGGTCGATCGTAGCTAGCTTTGACCA");
        let mut dp = Dp::default();
        let mut ops = Vec::new();
        let (score, am, bn) = dp.traceback(q.len(), |i| q[i - 1], &s, &sc.m, 5, 2, 110, &mut ops);
        ops.reverse();
        assert_eq!((am, bn), (q.len(), s.len()));
        assert_eq!(score, 2 * q.len() as i32 - 11);
        assert_eq!(path_score(&q, &s, &ops, &sc), score);
        assert_eq!(ops.iter().filter(|&&o| o == Edit::Del).count(), 3);
        let (s2, a2, b2) = dp.score_only(s.len(), |i| s[i - 1], &q, &sc.m, 5, 2, 110);
        assert_eq!((s2, a2, b2), (score, s.len(), q.len()));
    }

    /// On random pairs of related sequences the traceback's path scores
    /// what it reports, and covers the letters it says.
    #[test]
    fn traceback_path_scores_its_score() {
        let sc = Scoring::blastn(2, -3, 5, 2);
        let mut rng = crate::genome::tests::Rng::new(7);
        let mut dp = Dp::default();
        for _ in 0..300 {
            let n = 20 + rng.below(300) as usize;
            let q: Vec<u8> = (0..n).map(|_| rng.below(4) as u8).collect();
            let mut s = Vec::new();
            for &c in &q {
                match rng.below(20) {
                    0 => {}
                    1 => {
                        s.push(c);
                        s.push(rng.below(4) as u8);
                    }
                    2 | 3 => s.push(rng.below(4) as u8),
                    _ => s.push(c),
                }
            }
            let mut ops = Vec::new();
            let (score, am, bn) = dp.traceback(q.len(), |i| q[i - 1], &s, &sc.m, 5, 2, 110, &mut ops);
            ops.reverse();
            assert_eq!(path_score(&q, &s, &ops, &sc), score);
            let qn = ops.iter().filter(|&&o| o != Edit::Del).count();
            let sn = ops.iter().filter(|&&o| o != Edit::Ins).count();
            assert_eq!((qn, sn), (am, bn));
            let (s2, _, _) = dp.score_only(q.len(), |i| q[i - 1], &s, &sc.m, 5, 2, 110);
            assert_eq!(s2, score);
        }
    }

    /// Timing of `score_only` on extensions like place's: mostly into
    /// unrelated sequence, some along a diverged copy. Run with
    /// `cargo test --release score_only_speed -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn score_only_speed() {
        let sc = Scoring::blastn(2, -3, 5, 2);
        let mut rng = crate::genome::tests::Rng::new(7);
        let mut cases = Vec::new();
        for case in 0..20000 {
            let n = rng.below(1000) as usize;
            let q: Vec<u8> = (0..n).map(|_| rng.below(4) as u8).collect();
            let mut s = Vec::new();
            if case % 3 == 0 {
                let along = rng.below(n as u64 + 1) as usize;
                for &c in &q[..along] {
                    match rng.below(40) {
                        0 => {}
                        1 => s.push(rng.below(4) as u8),
                        2..=5 => s.push(rng.below(4) as u8),
                        _ => s.push(c),
                    }
                }
            }
            while s.len() < 3000 {
                s.push(rng.below(4) as u8);
            }
            cases.push((q, s));
        }
        let mut dp = Dp::default();
        for round in 0..3 {
            let t = std::time::Instant::now();
            let mut total = 0i64;
            for (q, s) in &cases {
                let (score, a, b) = dp.score_only(s.len(), |i| s[i - 1], q, &sc.m, 5, 2, 33);
                total += score as i64 + a as i64 + b as i64;
            }
            let ns = t.elapsed().as_nanos() as f64 / cases.len() as f64;
            eprintln!("round {round}: {ns:.0} ns per extension (check {total})");
        }
    }

    /// The slice loops give exactly what the first port (B as a function)
    /// gave: score, end cell and path, at both of blastn's X-drops, on
    /// related pairs (with ambiguity codes and runs of gaps) and unrelated
    /// ones of many lengths.
    #[test]
    fn slice_loops_match_the_first_port() {
        let sc = Scoring::blastn(2, -3, 5, 2);
        let mut rng = crate::genome::tests::Rng::new(11);
        let mut dp = Dp::default();
        let mut cells = 0;
        for case in 0..3000 {
            let n = 1 + rng.below(if case % 10 == 0 { 2000 } else { 300 }) as usize;
            let letter = |rng: &mut crate::genome::tests::Rng| if rng.below(50) == 0 { rng.below(15) as u8 } else { rng.below(4) as u8 };
            let q: Vec<u8> = (0..n).map(|_| letter(&mut rng)).collect();
            let mut s = Vec::new();
            let related = case % 7 != 0;
            for &c in &q {
                if !related {
                    s.push(letter(&mut rng));
                    continue;
                }
                match rng.below(40) {
                    0 => {}
                    1 => {
                        for _ in 0..1 + rng.below(30) {
                            s.push(letter(&mut rng));
                        }
                        s.push(c);
                    }
                    2..=7 => s.push(letter(&mut rng)),
                    _ => s.push(c),
                }
            }
            for _ in 0..rng.below(50) {
                s.push(letter(&mut rng));
            }
            for x in [33, 110] {
                let (mut o1, mut o2) = (Vec::new(), Vec::new());
                let new = dp.traceback(q.len(), |i| q[i - 1], &s, &sc.m, 5, 2, x, &mut o1);
                let old = dp.traceback_ref(q.len(), s.len(), |i| q[i - 1], |j| s[j - 1], &sc.m, 5, 2, x, &mut o2);
                assert_eq!(new, old, "case {case} x {x}");
                assert_eq!(o1, o2, "case {case} x {x}");
                let new = dp.score_only(s.len(), |i| s[i - 1], &q, &sc.m, 5, 2, x);
                let old = dp.score_only_ref(s.len(), q.len(), |i| s[i - 1], |j| q[j - 1], &sc.m, 5, 2, x);
                assert_eq!(new, old, "case {case} x {x}");
                cells += o1.len();
            }
        }
        assert!(cells > 500_000, "{cells}");
    }

    #[test]
    fn start_moves_into_a_run_of_matches() {
        // the diagonal matches at 7..27; around the start at 2 only 2 match
        let q = codes("AAAAAAAACGTACGTTGCAGCTAGGCTTTTTTTT");
        let s = codes("CCAACCCACGTACGTTGCAGCTAGGCTGGGGGGG");
        let (mut gq, mut gs) = (2, 2);
        start_nucl(&q, &s, 0, 0, q.len() as i64, 0, s.len() as i64, &mut gq, &mut gs);
        // the run reaches 16 > 15 at 22: the start goes 7 letters back
        assert_eq!((gq, gs), (22 - 7, 22 - 7));
    }
}
