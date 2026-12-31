//! blastn's DUST: NCBI's symmetric DUST masker (`CSymDustMasker`,
//! algo/dustmask/symdust.cpp in the NCBI C++ Toolkit, a United States
//! government work in the public domain), ported step for step as blastn
//! 2.16.0 runs it: one masker per query (dust_filter.cpp), level 20, window
//! 64, linker 1.
//!
//! It finds what sdust (`mmft::Dust`, which mmat used before) finds but for
//! three things, each of which changes masks and so seeds and hits:
//! - A pass ends after a window of one repeated triplet (a run of one letter
//!   64 long) and at the sequence's end, and a new pass starts at that
//!   window's start with no perfect intervals: the last window of the
//!   sequence, say, is scanned again and can be masked further.
//! - N is a pseudo-random base from NCBI's `CRandom`, made afresh for each
//!   query and drawn on every read of an N (a restart pass draws again), and
//!   every other letter but C, G and T is A.
//! - A saved interval is merged only with the last one before it, by moving
//!   that one's end, so an interval a restart pass saves that starts before
//!   the last one loses its front ([`Merge::Blast`]; blastn-rs's BLAST bug
//!   1.2). [`Merge::Union`] keeps every interval whole.

use std::collections::VecDeque;

/// How a newly saved interval joins those saved before it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Merge {
    /// symdust's: if it reaches the last one, that one's end moves to its
    /// end, and anything of it before the last one's start is lost
    Blast,
    /// the union of every interval saved
    Union,
}

/// NCBI's `CRandom` (util/random_gen.cpp, public domain): a lagged
/// Fibonacci generator from its fixed initial state.
struct Rng {
    state: [u32; 33],
    j: i32,
    k: i32,
}

impl Rng {
    const STATE: [u32; 33] = [
        0xd53f1852, 0xdfc78b83, 0x4f256096, 0x0e643df7, 0x82c359bf, 0xc7794dfa, 0xd5e9ffaa, 0x2c8cb64a, 0x2f07b334,
        0xad5a7eb5, 0x96dc0cde, 0x6fc24589, 0xa5853646, 0xe71576e2, 0x0dae30df, 0xb09ce711, 0x5e56ef87, 0x4b4b0082,
        0x6f4f340e, 0xc5bb17e8, 0xd788d765, 0x67498087, 0x9d7aba26, 0x261351d4, 0x411ee7ea, 0x0393a263, 0x2c5a5835,
        0xc115fcd8, 0x25e9132c, 0xd0c6e906, 0xc2bc5b2d, 0x6c065c98, 0x6e37bd55,
    ];

    fn new() -> Self {
        Rng { state: Self::STATE, j: 12, k: 32 }
    }

    /// `CRandom::GetRand`
    fn next(&mut self) -> u32 {
        let r = self.state[self.k as usize].wrapping_add(self.state[self.j as usize]);
        self.state[self.k as usize] = r;
        self.j -= 1;
        self.k -= 1;
        if self.k < 0 {
            self.k = 32;
        } else if self.j < 0 {
            self.j = 32;
        }
        r >> 1
    }
}

/// `CIupac2Ncbi2na_converter`: a letter as symdust reads it.
fn code(rng: &mut Rng, c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'N' => (rng.next() & 3) as u8,
        _ => 0,
    }
}

/// A perfect interval: letters `first..=second` of the pass.
#[derive(Clone, Copy, Debug)]
struct Perfect {
    first: usize,
    second: usize,
    score: u32,
    len: usize,
}

fn add(r: &mut u32, c: &mut [u8; 64], t: u8) {
    *r += c[t as usize] as u32;
    c[t as usize] += 1;
}

fn rem(r: &mut u32, c: &mut [u8; 64], t: u8) {
    c[t as usize] -= 1;
    *r -= c[t as usize] as u32;
}

/// symdust's `triplets`: the window of a pass. Triplet positions are
/// `start..stop`; `l` starts the suffix in which no triplet is more than
/// `low_k` times.
struct Window<'a> {
    start: usize,
    stop: usize,
    max_size: usize,
    low_k: u8,
    l: usize,
    thresholds: &'a [u32],
    r_w: u32,
    r_v: u32,
    num_diff: u32,
    c_w: [u8; 64],
    c_v: [u8; 64],
    /// the newest first
    list: VecDeque<u8>,
}

impl<'a> Window<'a> {
    fn new(window: usize, low_k: u8, thresholds: &'a [u32]) -> Self {
        Window {
            start: 0,
            stop: 0,
            max_size: window - 2,
            low_k,
            l: 0,
            thresholds,
            r_w: 0,
            r_v: 0,
            num_diff: 0,
            c_w: [0; 64],
            c_v: [0; 64],
            list: VecDeque::with_capacity(window),
        }
    }

    fn shift_high(&mut self, t: u8, p: &mut VecDeque<Perfect>) -> bool {
        let s = self.list.pop_back().unwrap();
        rem(&mut self.r_w, &mut self.c_w, s);
        if self.c_w[s as usize] == 0 {
            self.num_diff -= 1;
        }
        self.start += 1;
        self.list.push_front(t);
        if self.c_w[t as usize] == 0 {
            self.num_diff += 1;
        }
        add(&mut self.r_w, &mut self.c_w, t);
        self.stop += 1;
        if self.num_diff <= 1 {
            p.push_front(Perfect { first: self.start, second: self.stop + 1, score: 0, len: 0 });
            false
        } else {
            true
        }
    }

    /// Adds triplet `t`; false once the window is full of one triplet.
    fn shift_window(&mut self, t: u8, p: &mut VecDeque<Perfect>) -> bool {
        if self.list.len() >= self.max_size {
            if self.num_diff <= 1 {
                return self.shift_high(t, p);
            }
            let s = self.list.pop_back().unwrap();
            rem(&mut self.r_w, &mut self.c_w, s);
            if self.c_w[s as usize] == 0 {
                self.num_diff -= 1;
            }
            if self.l == self.start {
                self.l += 1;
                rem(&mut self.r_v, &mut self.c_v, s);
            }
            self.start += 1;
        }
        self.list.push_front(t);
        if self.c_w[t as usize] == 0 {
            self.num_diff += 1;
        }
        add(&mut self.r_w, &mut self.c_w, t);
        add(&mut self.r_v, &mut self.c_v, t);
        if self.c_v[t as usize] > self.low_k {
            let mut off = self.list.len() - (self.l - self.start) - 1;
            loop {
                let s = self.list[off];
                rem(&mut self.r_v, &mut self.c_v, s);
                self.l += 1;
                if s == t {
                    break;
                }
                off -= 1;
            }
        }
        self.stop += 1;
        if self.list.len() >= self.max_size && self.num_diff <= 1 {
            p.clear();
            p.push_front(Perfect { first: self.start, second: self.stop + 1, score: 0, len: 0 });
            false
        } else {
            true
        }
    }

    fn needs_processing(&self) -> bool {
        let count = self.stop - self.l;
        count < self.list.len() && 10 * self.r_w > self.thresholds[count]
    }

    /// Adds the window's suffixes that are perfect intervals to `p`, which
    /// is in descending order of start.
    fn find_perfect(&self, p: &mut VecDeque<Perfect>) {
        let mut counts = self.c_v;
        let mut score = self.r_v;
        let mut at = 0;
        let (mut max_score, mut max_len) = (0u32, 0usize);
        let mut pos = self.l.wrapping_sub(1);
        // count: the suffix's triplets, as the list's index
        for count in self.stop - self.l..self.list.len() {
            let t = self.list[count];
            let cnt = counts[t as usize];
            add(&mut score, &mut counts, t);
            if cnt > 0 && score * 10 > self.thresholds[count] {
                while at < p.len() && pos <= p[at].first {
                    let q = p[at];
                    if max_score == 0 || max_len as u64 * q.score as u64 > max_score as u64 * q.len as u64 {
                        (max_score, max_len) = (q.score, q.len);
                    }
                    at += 1;
                }
                if max_score == 0 || score as u64 * max_len as u64 >= max_score as u64 * count as u64 {
                    (max_score, max_len) = (score, count);
                    p.insert(at, Perfect { first: pos, second: self.stop + 1, score, len: count });
                }
            }
            pos = pos.wrapping_sub(1);
        }
    }
}

/// `save_masked_regions`: saves the perfect interval with the smallest
/// start if the window has passed it, and drops those it has passed.
fn save(res: &mut Vec<(usize, usize)>, p: &mut VecDeque<Perfect>, wstart: usize, start: usize, linker: usize, merge: Merge) {
    let Some(b) = p.back() else { return };
    if b.first >= wstart {
        return;
    }
    let mut b1 = (b.first + start, b.second + start);
    match (res.last_mut(), merge) {
        (None, _) => res.push(b1),
        (Some(last), Merge::Blast) => {
            if last.1 + linker >= b1.0 {
                last.1 = last.1.max(b1.1);
            } else {
                res.push(b1);
            }
        }
        (Some(_), Merge::Union) => {
            // the intervals after it stay; those it reaches join it
            let mut after = res.len();
            while after > 0 && res[after - 1].0 > b1.1 + linker {
                after -= 1;
            }
            let mut from = after;
            while from > 0 && res[from - 1].1 + linker >= b1.0 {
                from -= 1;
                b1 = (b1.0.min(res[from].0), b1.1.max(res[from].1));
            }
            res.splice(from..after, [b1]);
        }
    }
    while p.back().is_some_and(|q| q.first < wstart) {
        p.pop_back();
    }
}

/// blastn's DUST masks of `seq` (letters as read, any case) into `out`, as
/// intervals `first..=last` in order: `CSymDustMasker::operator()` with
/// level 20, window 64 and linker 1.
pub(crate) fn symdust(seq: &[u8], merge: Merge, out: &mut Vec<(usize, usize)>) {
    const LEVEL: u32 = 20;
    const WINDOW: usize = 64;
    const LINKER: usize = 1;
    out.clear();
    if seq.is_empty() {
        return;
    }
    let low_k = (LEVEL / 5) as u8;
    let thresholds: Vec<u32> = std::iter::once(1).chain((1..WINDOW as u32 - 2).map(|i| i * LEVEL)).collect();
    let mut rng = Rng::new();
    let (mut start, stop) = (0usize, seq.len() - 1);
    let mut p = VecDeque::new();
    while stop > 2 + start {
        p.clear();
        let mut w = Window::new(WINDOW, low_k, &thresholds);
        let c1 = code(&mut rng, seq[start]);
        let c2 = code(&mut rng, seq[start + 1]);
        let mut t = (c1 << 2) + c2;
        let mut pos = start + w.stop + 2;
        let mut done = false;
        while !done && pos <= stop {
            save(out, &mut p, w.start, start, LINKER, merge);
            t = ((t << 2) & 0x3f) + (code(&mut rng, seq[pos]) & 3);
            pos += 1;
            if w.shift_window(t, &mut p) {
                if w.needs_processing() {
                    w.find_perfect(&mut p);
                }
            } else {
                while pos <= stop {
                    save(out, &mut p, w.start, start, LINKER, merge);
                    t = ((t << 2) & 0x3f) + (code(&mut rng, seq[pos]) & 3);
                    if w.shift_window(t, &mut p) {
                        done = true;
                        break;
                    }
                    pos += 1;
                }
            }
        }
        // the perfect intervals left
        let mut wstart = w.start;
        while !p.is_empty() {
            save(out, &mut p, wstart, start, LINKER, merge);
            wstart += 1;
        }
        if w.start > 0 {
            start += w.start;
        } else {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dust(seq: &[u8], merge: Merge) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        symdust(seq, merge, &mut out);
        out
    }

    /// dustmasker 2.16.0 (`-outfmt interval`) on a poly-A tail: the same
    /// interval sdust finds.
    #[test]
    fn a_poly_a_tail_as_dustmasker() {
        let mut seq = b"ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCT".to_vec();
        seq.extend_from_slice(&[b'A'; 60]);
        seq.extend_from_slice(b"CGATCGGCTAGCTAGGCATCGA");
        assert_eq!(dust(&seq, Merge::Blast), [(36, 95)]);
        assert_eq!(dust(&seq.to_ascii_lowercase(), Merge::Blast), [(36, 95)]);
    }

    /// NCBI's `CRandom` from its fixed state: the first draws, from its
    /// recurrence (r = s[k] + s[j], s[k] = r, j and k counting down from 12
    /// and 32), halved.
    #[test]
    fn ncbis_random_draws() {
        let mut r = Rng::new();
        let s = Rng::STATE;
        assert_eq!(r.next(), s[32].wrapping_add(s[12]) >> 1);
        assert_eq!(r.next(), s[31].wrapping_add(s[11]) >> 1);
        for _ in 2..13 {
            r.next();
        }
        // j has wrapped to 32, which now holds the first draw
        let first = s[32].wrapping_add(s[12]);
        assert_eq!(r.next(), s[19].wrapping_add(first) >> 1);
    }

    /// symdust's restart pass at the end of a sequence: the tail's window
    /// starts afresh and masks the end of the `GAAAG` repeats too. 400
    /// random letters and the end of a seeded low-complexity sequence:
    /// dustmasker 2.16.0 masks 402-482, sdust (mmft 0.9.0) only 402-475.
    #[test]
    fn the_tails_restart_pass_masks_further() {
        let tail = b"CCAAAAAAAAAGAAAGAAAGAAAGAAAGGAAGATAGAAAGAAAGAAAGAAAGACCGAAAGGCAGAACGAAAGAAAGTATGAAGGTATA";
        let mut seq = Vec::new();
        let mut x = 0x2545_f491u32;
        while seq.len() < 400 {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            seq.push(b"ACGT"[(x >> 30) as usize]);
        }
        seq.extend_from_slice(tail);
        assert_eq!(seq.len(), 488);
        assert_eq!(dust(&seq, Merge::Blast), [(402, 482)]);
        assert_eq!(dust(&seq, Merge::Union), [(402, 482)]);
    }

    /// An interval saved on a restart pass that starts before the last one:
    /// symdust keeps only the part from the last one's start; the union
    /// keeps all of it. The intervals of either cover what the other's do
    /// otherwise.
    #[test]
    fn the_union_keeps_what_symdusts_merge_loses() {
        let mut res = vec![(10, 20), (30, 40)];
        let mut p = VecDeque::from([Perfect { first: 22, second: 45, score: 1, len: 1 }]);
        save(&mut res, &mut p, 100, 0, 1, Merge::Blast);
        assert_eq!(res, [(10, 20), (30, 45)]);
        let mut res = vec![(10, 20), (30, 40)];
        let mut p = VecDeque::from([Perfect { first: 22, second: 45, score: 1, len: 1 }]);
        save(&mut res, &mut p, 100, 0, 1, Merge::Union);
        assert_eq!(res, [(10, 20), (22, 45)]);
        // reaching both: one interval
        let mut res = vec![(10, 20), (30, 40)];
        let mut p = VecDeque::from([Perfect { first: 21, second: 35, score: 1, len: 1 }]);
        save(&mut res, &mut p, 100, 0, 1, Merge::Union);
        assert_eq!(res, [(10, 40)]);
        // before both, reaching neither: inserted in order
        let mut res = vec![(10, 20), (30, 40)];
        let mut p = VecDeque::from([Perfect { first: 2, second: 5, score: 1, len: 1 }]);
        save(&mut res, &mut p, 100, 0, 1, Merge::Union);
        assert_eq!(res, [(2, 5), (10, 20), (30, 40)]);
    }

    /// Writes the masks of every sequence of the FASTA $MMAT_SYMDUST_IN to
    /// $MMAT_SYMDUST_OUT as `dustmasker -outfmt interval` does (the union's
    /// with $MMAT_SYMDUST_UNION set), to compare with dustmasker's
    /// (bench/search_checks).
    #[test]
    #[ignore]
    fn symdust_intervals_of_a_file() {
        use std::io::Write;
        let (Ok(input), Ok(output)) = (std::env::var("MMAT_SYMDUST_IN"), std::env::var("MMAT_SYMDUST_OUT")) else { return };
        let merge = if std::env::var_os("MMAT_SYMDUST_UNION").is_some() { Merge::Union } else { Merge::Blast };
        let mut r = mmft::open(input.as_str()).unwrap();
        let mut w = std::io::BufWriter::new(std::fs::File::create(output).unwrap());
        let mut out = Vec::new();
        while let Some(rec) = r.next().unwrap() {
            symdust(&rec.bases(), merge, &mut out);
            w.write_all(b">").unwrap();
            w.write_all(rec.id()).unwrap();
            w.write_all(b"\n").unwrap();
            for &(a, b) in &out {
                writeln!(w, "{a} - {b}").unwrap();
            }
        }
    }
}
