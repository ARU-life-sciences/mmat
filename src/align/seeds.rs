//! FastGA's adaptive seeds (`new_merge_thread` / `new_self_merge_thread` in
//! FastGA 1.5.1, and `old_merge_thread` / `old_self_merge_thread` in 1.2):
//! each 40-mer of the first genome's index is matched to the second's as
//! far as it can be, and seeds are made where that longest match is seen
//! fewer than `freq` times.

use super::FastgaVersion;
use super::index::{KMER, Table, first_bases, lcp_entries, post};

/// The position bits of an index entry.
const POST: u128 = (1 << 48) - 1;

/// Counts as FastGA reports them after its seed merge.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct SeedCounts {
    /// Seeds: pairs of positions, one in each genome.
    pub seeds: u64,
    /// Their lengths added up.
    pub length: u64,
    /// Denominator of FastGA's "seeds per genome position": in FastGA 1.5,
    /// the total contig bases of the first genome (`gdb1->seqtot`); in
    /// FastGA 1.2, positions of the first genome with at least one seed
    /// (or kept positions for self).
    pub positions: u64,
}

impl SeedCounts {
    pub(crate) fn add(&mut self, o: &SeedCounts) {
        self.seeds += o.seeds;
        self.length += o.length;
        self.positions += o.positions;
    }

    /// FastGA's line.
    pub fn fastga_line(&self) -> String {
        format!(
            "  Total seeds = {}, ave. len = {:.1}, seeds per genome position = {:.1}\n",
            self.seeds,
            self.length as f64 / self.seeds as f64,
            self.seeds as f64 / self.positions as f64
        )
    }
}

/// The shortest match FastGA seeds with: matches are looked for among
/// 40-mers sharing the first 12 bases (its prefix panels).
const MIN_SEED: u32 = 12;

/// Merges one part of the two indexes. For each 40-mer `x` of `a`, the
/// longest prefix it shares with any 40-mer of `b` (at least 12 bases) is
/// its seed length; if the 40-mers of `b` that share that prefix are seen
/// fewer than `freq` times in all, each forward position of `x` is paired
/// with each of their positions. `seed(a_post, b_post, len)` gets each pair.
///
/// The 40-mers are compared as their entries ([`Table::head`]): `x`'s with
/// its position cleared is below every entry of a greater or equal 40-mer.
pub(crate) fn merge(
    a: &Table,
    b: &Table,
    freq: u32,
    ver: FastgaVersion,
    n: &mut SeedCounts,
    mut seed: impl FnMut(u64, u64, u32),
) {
    let nb = b.len();
    let v12 = ver == FastgaVersion::V1_2;
    let mut p = 0;
    for ai in 0..a.len() {
        let x = a.head(ai) & !POST;
        while p < nb && b.head(p) < x {
            p += 1;
        }
        let below = if p > 0 { lcp_entries(x, b.head(p - 1)) } else { 0 };
        let above = if p < nb { lcp_entries(x, b.head(p)) } else { 0 };
        let len = below.max(above);
        if len < MIN_SEED {
            continue;
        }
        // the 40-mers of b sharing len bases with x lie around p; stop
        // counting at freq
        let shared = first_bases(len);
        let mut total = 0;
        let mut lo = p;
        while lo > 0 && (x ^ b.head(lo - 1)) & shared == 0 && total < freq {
            lo -= 1;
            total += b.count(lo);
        }
        let mut hi = p;
        while hi < nb && (x ^ b.head(hi)) & shared == 0 && total < freq {
            total += b.count(hi);
            hi += 1;
        }
        if total >= freq {
            continue;
        }
        let bs = b.entries(lo..hi);
        for &ae in a.entries(ai..ai + 1) {
            let ap = post(ae);
            if ap & 1 != 0 {
                // a reverse position
                continue;
            }
            n.seeds += total as u64;
            n.length += total as u64 * len as u64;
            if v12 {
                n.positions += 1;
            }
            for &be in bs {
                seed(ap, post(be), len);
            }
        }
    }
    debug_assert!(MIN_SEED <= KMER as u32);
}

/// [`merge`] as it was written first, comparing 40-mers, for the tests.
#[cfg(test)]
pub(crate) fn merge_ref(a: &Table, b: &Table, freq: u32, n: &mut SeedCounts, mut seed: impl FnMut(u64, u64, u32)) {
    use super::index::lcp;
    let nb = b.len();
    let mut p = 0;
    for ai in 0..a.len() {
        let x = a.kmer(ai);
        while p < nb && b.kmer(p) < x {
            p += 1;
        }
        let below = if p > 0 { lcp(x, b.kmer(p - 1)) } else { 0 };
        let above = if p < nb { lcp(x, b.kmer(p)) } else { 0 };
        let len = below.max(above);
        if len < MIN_SEED {
            continue;
        }
        let mut total = 0;
        let mut lo = p;
        while lo > 0 && lcp(x, b.kmer(lo - 1)) >= len && total < freq {
            lo -= 1;
            total += b.count(lo);
        }
        let mut hi = p;
        while hi < nb && lcp(x, b.kmer(hi)) >= len && total < freq {
            total += b.count(hi);
            hi += 1;
        }
        if total >= freq {
            continue;
        }
        let bs = b.entries(lo..hi);
        for &ae in a.entries(ai..ai + 1) {
            let ap = post(ae);
            if ap & 1 != 0 {
                continue;
            }
            n.seeds += total as u64;
            n.length += total as u64 * len as u64;
            n.positions += 1;
            for &be in bs {
                seed(ap, post(be), len);
            }
        }
    }
}

/// What the self merge counts, before FastGA's halving: seeds and their
/// lengths by the first eight bases of the 40-mer they come from (FastGA
/// halves them per thread, and its threads take ranges of these), and the
/// kept 40-mers by the same eight bases.
pub(crate) struct SelfRaw {
    pub seeds: Vec<u64>,
    pub length: Vec<u64>,
    pub kmers: Vec<u64>,
    pub positions: u64,
}

impl SelfRaw {
    pub(crate) fn new() -> SelfRaw {
        SelfRaw { seeds: vec![0; 1 << 16], length: vec![0; 1 << 16], kmers: vec![0; 1 << 16], positions: 0 }
    }

    pub(crate) fn add(&mut self, o: &SelfRaw) {
        for (a, b) in [(&mut self.seeds, &o.seeds), (&mut self.length, &o.length), (&mut self.kmers, &o.kmers)] {
            for (x, y) in a.iter_mut().zip(b) {
                *x += y;
            }
        }
        self.positions += o.positions;
    }

    /// The counts as FastGA reports them with `threads` threads. Each of its
    /// threads takes the 40-mers whose first eight bases fall in a range
    /// (cut where the kept 40-mers divide evenly, `self_adaptamer_merge`),
    /// counts every seed twice (once from each end), and halves its count
    /// rounding down; so the total depends on the thread count.
    pub(crate) fn counts(&self, threads: usize) -> SeedCounts {
        let nels: u64 = self.kmers.iter().sum();
        // the eight-base prefix of the kept 40-mer at index i
        let cum: Vec<u64> = self.kmers.iter().scan(0, |s, &k| { *s += k; Some(*s) }).collect();
        let prefix_at = |i: u64| cum.partition_point(|&c| c <= i);
        // thread t takes prefixes (cut[t], cut[t + 1]]; thread 0 from 0
        let mut cut: Vec<i64> = vec![-1];
        for t in 1..threads as u64 {
            let p = nels * t / threads as u64;
            cut.push(if p >= nels { 0xffff } else { prefix_at(p) as i64 });
        }
        cut.push(0xffff);
        let mut n = SeedCounts { positions: self.positions, ..Default::default() };
        for w in cut.windows(2) {
            let r = (w[0] + 1).max(0) as usize..=(w[1].max(w[0])) as usize;
            let s: u64 = self.seeds[r.clone()].iter().sum();
            let l: u64 = self.length[r].iter().sum();
            n.seeds += s / 2;
            n.length += l / 2;
        }
        n
    }
}

/// The merge of a genome's index with itself (`self_merge_thread`), for one
/// part. A 40-mer seen more than once pairs each of its positions with each
/// other (both strands, seeds of 40); one seen once is matched to the
/// 40-mers around it that share the most with it, as in [`merge`], and
/// paired with their positions. `seed(post, other_post, len)` gets each
/// ordered pair.
///
/// FastGA also pairs some positions with themselves, which mmat copies
/// (they can make chains, so they change the hits and, in stage 3, the
/// alignments). It holds the positions of a 12-base panel in a ring of
/// 4,096 (`POST_BUF_LEN`), copying the wrapped part past the end when a
/// range runs over it, and skips a 40-mer's own position by its address;
/// when a once-seen 40-mer's position is in the wrapped part of its range,
/// the copy's address isn't the original's, so the position is paired
/// with itself (same strand, its seed length), outside the counts.
/// Self merge dispatcher for FastGA 1.5.1 (`new_self_merge_thread`) and
/// FastGA 1.2 (`old_self_merge_thread`).
pub(crate) fn merge_self(
    a: &Table,
    freq: u32,
    ver: FastgaVersion,
    n: &mut SelfRaw,
    seed: impl FnMut(u64, u64, u32),
) {
    match ver {
        FastgaVersion::V1_5 => merge_self_v15(a, freq, n, seed),
        FastgaVersion::V1_2 => merge_self_v12(a, freq, n, seed),
    }
}

/// FastGA 1.5.1's `new_self_merge_thread` (`FastGA.c:1645-1908`): `T1` holds
/// every sampled position (so thread slicing in `self_adaptamer_merge` is by
/// total positions, `c > 1` copies of a 40-mer are dropped at `c >= freq` and
/// otherwise have `plen == 40`, and there is no 4,096-entry ring buffer
/// wrap-around self-pairing).
fn merge_self_v15(a: &Table, freq: u32, n: &mut SelfRaw, mut seed: impl FnMut(u64, u64, u32)) {
    let nk = a.len();
    let near = |x: u128, i: usize| {
        let l = lcp_entries(x, a.head(i));
        if l >= MIN_SEED { l } else { MIN_SEED - 1 }
    };
    for xi in 0..nk {
        let x = a.head(xi) & !POST;
        let pfx = (x >> 112) as usize & 0xffff;
        let c = a.count(xi);
        n.kmers[pfx] += c as u64;
        let own = a.entries(xi..xi + 1);
        if c > 1 {
            if c >= freq {
                continue;
            }
            let pairs = c as u64 * (c as u64 - 1);
            n.seeds[pfx] += pairs;
            n.length[pfx] += pairs * KMER;
            for &p in own {
                for &q in own {
                    if p != q {
                        seed(post(p), post(q), KMER as u32);
                    }
                }
            }
            continue;
        }
        let below = if xi > 0 { near(x, xi - 1) } else { MIN_SEED - 1 };
        let above = if xi + 1 < nk { near(x, xi + 1) } else { MIN_SEED - 1 };
        let len = below.max(above);
        if len < MIN_SEED {
            continue;
        }
        let shared = first_bases(len);
        let mut total = 1;
        let mut lo = xi;
        while lo > 0 && (x ^ a.head(lo - 1)) & shared == 0 && total < freq {
            lo -= 1;
            total += a.count(lo);
        }
        let mut hi = xi + 1;
        while hi < nk && (x ^ a.head(hi)) & shared == 0 && total < freq {
            total += a.count(hi);
            hi += 1;
        }
        if total >= freq {
            continue;
        }
        n.seeds[pfx] += total as u64 - 1;
        n.length[pfx] += (total as u64 - 1) * len as u64;
        let p = post(own[0]);
        for &q in a.entries(lo..hi) {
            if post(q) != p {
                seed(p, post(q), len);
            }
        }
    }
}

fn merge_self_v12(a: &Table, freq: u32, n: &mut SelfRaw, mut seed: impl FnMut(u64, u64, u32)) {
    const RING: u32 = 4096;
    let nk = a.len();
    // the first 40-mer of the current 12-base panel
    let mut panel = 0;
    // lcp with a neighbour in the same 12-base panel, else 11 (FastGA's
    // sentinel)
    let near = |x: u128, i: usize| {
        let l = lcp_entries(x, a.head(i));
        if l >= MIN_SEED { l } else { MIN_SEED - 1 }
    };
    let mut prev: Option<u128> = None;
    for xi in 0..nk {
        // its entry with the position cleared (see [`merge`])
        let x = a.head(xi) & !POST;
        if prev.is_some_and(|p| x >> 104 != p >> 104) {
            panel = xi;
        }
        prev = Some(x);
        let pfx = (x >> 112) as usize & 0xffff;
        n.kmers[pfx] += 1;
        let c = a.count(xi);
        // FastGA counts every seed's length as this, even those of 40
        let below = if xi > 0 { near(x, xi - 1) } else { MIN_SEED - 1 };
        let above = if xi + 1 < nk { near(x, xi + 1) } else { MIN_SEED - 1 };
        let len = below.max(above);
        let own = a.entries(xi..xi + 1);
        if c > 1 {
            let pairs = c as u64 * (c as u64 - 1);
            n.seeds[pfx] += pairs;
            n.length[pfx] += pairs * len as u64;
            n.positions += c as u64;
            for &p in own {
                for &q in own {
                    if p != q {
                        seed(post(p), post(q), KMER as u32);
                    }
                }
            }
            continue;
        }
        if len < MIN_SEED {
            n.positions += 1;
            continue;
        }
        let shared = first_bases(len);
        let mut total = 1;
        let mut lo = xi;
        while lo > 0 && (x ^ a.head(lo - 1)) & shared == 0 && total < freq {
            lo -= 1;
            total += a.count(lo);
        }
        let mut hi = xi + 1;
        while hi < nk && (x ^ a.head(hi)) & shared == 0 && total < freq {
            total += a.count(hi);
            hi += 1;
        }
        if total >= freq {
            continue;
        }
        n.seeds[pfx] += total as u64 - 1;
        n.length[pfx] += (total as u64 - 1) * len as u64;
        n.positions += 1;
        let p = post(own[0]);
        for &q in a.entries(lo..hi) {
            if post(q) != p {
                seed(p, post(q), len);
            }
        }
        // where the range and this 40-mer's position are in the ring
        let (first, mine) = (a.first(lo) - a.first(panel), a.first(xi) - a.first(panel));
        if mine / RING > first / RING {
            seed(p, p, len);
        }
    }
}

/// [`merge_self`] as it was written first, comparing 40-mers, for the
/// tests.
#[cfg(test)]
pub(crate) fn merge_self_ref(a: &Table, freq: u32, n: &mut SelfRaw, mut seed: impl FnMut(u64, u64, u32)) {
    use super::index::lcp;
    const RING: u32 = 4096;
    let nk = a.len();
    // the first 40-mer of the current 12-base panel
    let mut panel = 0;
    // lcp with a neighbour in the same 12-base panel, else 11 (FastGA's
    // sentinel)
    let near = |x: u128, i: usize| {
        let l = lcp(x, a.kmer(i));
        if l >= MIN_SEED { l } else { MIN_SEED - 1 }
    };
    let mut prev: Option<u128> = None;
    for xi in 0..nk {
        let x = a.kmer(xi);
        if prev.is_some_and(|p| x >> 56 != p >> 56) {
            panel = xi;
        }
        prev = Some(x);
        let pfx = (x >> 64) as usize & 0xffff;
        n.kmers[pfx] += 1;
        let c = a.count(xi);
        // FastGA counts every seed's length as this, even those of 40
        let below = if xi > 0 { near(x, xi - 1) } else { MIN_SEED - 1 };
        let above = if xi + 1 < nk { near(x, xi + 1) } else { MIN_SEED - 1 };
        let len = below.max(above);
        let own = a.entries(xi..xi + 1);
        if c > 1 {
            let pairs = c as u64 * (c as u64 - 1);
            n.seeds[pfx] += pairs;
            n.length[pfx] += pairs * len as u64;
            n.positions += c as u64;
            for &p in own {
                for &q in own {
                    if p != q {
                        seed(post(p), post(q), KMER as u32);
                    }
                }
            }
            continue;
        }
        if len < MIN_SEED {
            n.positions += 1;
            continue;
        }
        let mut total = 1;
        let mut lo = xi;
        while lo > 0 && lcp(x, a.kmer(lo - 1)) >= len && total < freq {
            lo -= 1;
            total += a.count(lo);
        }
        let mut hi = xi + 1;
        while hi < nk && lcp(x, a.kmer(hi)) >= len && total < freq {
            total += a.count(hi);
            hi += 1;
        }
        if total >= freq {
            continue;
        }
        n.seeds[pfx] += total as u64 - 1;
        n.length[pfx] += (total as u64 - 1) * len as u64;
        n.positions += 1;
        let p = post(own[0]);
        for &q in a.entries(lo..hi) {
            if post(q) != p {
                seed(p, post(q), len);
            }
        }
        // where the range and this 40-mer's position are in the ring
        let (first, mine) = (a.first(lo) - a.first(panel), a.first(xi) - a.first(panel));
        if mine / RING > first / RING {
            seed(p, p, len);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::index::{IndexCounts, table};

    /// A part's index entries: 40-mers from a few, each a variant of one
    /// before it past its first 12 bases (so many share prefixes of 12 to
    /// 39 bases), each seen 1 to 14 times at random positions.
    fn entries(seed: u64, n: usize) -> Vec<u128> {
        let mut x = seed;
        let mut next = move || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            x >> 11
        };
        let part = 0x5a5u128 << 68;
        let mut kmers: Vec<u128> = Vec::new();
        let mut out = Vec::new();
        while out.len() < n {
            let k = if kmers.is_empty() || next() % 5 == 0 {
                part | ((next() as u128) << 40 | next() as u128) & ((1 << 68) - 1)
            } else {
                // change a base at 13 to 40 of an earlier 40-mer
                let k = kmers[next() as usize % kmers.len()];
                let at = 12 + next() % 28;
                let sh = 2 * (39 - at);
                k & !(3 << sh) | ((next() as u128 & 3) << sh)
            };
            kmers.push(k);
            for _ in 0..1 + next() % 14 {
                out.push(k << 48 | (next() & ((1 << 48) - 1)) as u128);
            }
        }
        out
    }

    #[test]
    fn merges_match_their_first_form() {
        for s in 0..40 {
            let (mut ka, mut kb) = (entries(s, 3000), entries(s + 1000, 3000));
            // b shares some of a's 40-mers
            kb.extend(ka.iter().step_by(3).map(|&e| e ^ 0x10));
            let mut na = IndexCounts::default();
            let (ta, tb) = (
                table(&mut ka, 10, FastgaVersion::V1_2, &mut na),
                table(&mut kb, 10, FastgaVersion::V1_2, &mut na),
            );
            let (mut n1, mut n2) = (SeedCounts::default(), SeedCounts::default());
            let (mut s1, mut s2) = (Vec::new(), Vec::new());
            merge(&ta, &tb, 10, FastgaVersion::V1_2, &mut n1, |a, b, l| s1.push((a, b, l)));
            merge_ref(&ta, &tb, 10, &mut n2, |a, b, l| s2.push((a, b, l)));
            assert!(!s1.is_empty() && s1 == s2 && n1 == n2);
            let (mut r1, mut r2) = (SelfRaw::new(), SelfRaw::new());
            let (mut s1, mut s2) = (Vec::new(), Vec::new());
            merge_self(&ta, 10, FastgaVersion::V1_2, &mut r1, |a, b, l| s1.push((a, b, l)));
            merge_self_ref(&ta, 10, &mut r2, |a, b, l| s2.push((a, b, l)));
            assert!(!s1.is_empty() && s1 == s2);
            assert!(r1.seeds == r2.seeds && r1.length == r2.length && r1.kmers == r2.kmers && r1.positions == r2.positions);
        }
    }
}
