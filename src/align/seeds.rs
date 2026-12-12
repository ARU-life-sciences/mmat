//! FastGA's adaptive seeds (`new_merge_thread` / `new_self_merge_thread` in
//! FastGA 1.5.1, and `old_merge_thread` / `old_self_merge_thread` in 1.2):
//! each 40-mer of the first genome's index is matched to the second's as
//! far as it can be, and seeds are made where that longest match is seen
//! fewer than `freq` times (and not soft-masked).

use super::FastgaVersion;
use super::index::{KMER, META, Table, first_bases, lcp_entries, mask_len, post};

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

/// Cuts `0..a.len()` into up to `pieces` non-empty ranges along 12-base
/// prefix panel boundaries (`first_bases(12)`), so every range can be merged
/// independently with identical results in both FastGA 1.5 and 1.2.
pub(crate) fn panels(a: &Table, pieces: usize) -> Vec<std::ops::Range<usize>> {
    let nk = a.len();
    if nk == 0 {
        return Vec::new();
    }
    let pieces = pieces.max(1).min(nk);
    if pieces == 1 {
        return std::iter::once(0..nk).collect();
    }
    let step = nk.div_ceil(pieces);
    let mask = first_bases(MIN_SEED);
    let mut out = Vec::with_capacity(pieces);
    let mut lo = 0;
    while lo < nk {
        let mut hi = (lo + step).min(nk);
        while hi < nk && (a.head(hi) ^ a.head(hi - 1)) & mask == 0 {
            hi += 1;
        }
        out.push(lo..hi);
        lo = hi;
    }
    out
}

/// Merges one part of two genomes' indexes (`a` against `b`).
///
/// Frequency counting (`total >= freq`) always counts all matching positions
/// in `b` before soft-mask filtering, matching `FastGA.c:819-826`. When
/// `soft_mask` is enabled, any entry whose masked prefix length is at least
/// `len` (`pbg >= len`) is skipped.
#[allow(dead_code)]
pub(crate) fn merge(
    a: &Table,
    b: &Table,
    freq: u32,
    soft_mask: bool,
    ver: FastgaVersion,
    n: &mut SeedCounts,
    seed: impl FnMut(u64, u64, u32),
) {
    merge_range(a, 0..a.len(), b, freq, soft_mask, ver, n, seed);
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn merge_range(
    a: &Table,
    range: std::ops::Range<usize>,
    b: &Table,
    freq: u32,
    soft_mask: bool,
    ver: FastgaVersion,
    n: &mut SeedCounts,
    mut seed: impl FnMut(u64, u64, u32),
) {
    if range.is_empty() {
        return;
    }
    let nb = b.len();
    let v12 = ver == FastgaVersion::V1_2;
    let first_x = a.head(range.start) & !META;
    let (mut lo_p, mut hi_p) = (0, nb);
    while lo_p < hi_p {
        let mid = lo_p + (hi_p - lo_p) / 2;
        if b.head(mid) < first_x {
            lo_p = mid + 1;
        } else {
            hi_p = mid;
        }
    }
    let mut p = lo_p;
    for ai in range {
        let x = a.head(ai) & !META;
        while p < nb && b.head(p) < x {
            p += 1;
        }
        let below = if p > 0 { lcp_entries(x, b.head(p - 1)) } else { 0 };
        let above = if p < nb { lcp_entries(x, b.head(p)) } else { 0 };
        let len = below.max(above);
        if len < MIN_SEED {
            continue;
        }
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
        let mlen = if soft_mask { len } else { KMER as u32 + 1 };
        let bs = b.entries(lo..hi);
        for &ae in a.entries(ai..ai + 1) {
            let ap = post(ae);
            if ap & 1 != 0 || mask_len(ae) >= mlen {
                continue;
            }
            if v12 {
                n.positions += 1;
            }
            if !soft_mask {
                n.seeds += total as u64;
                n.length += total as u64 * len as u64;
                for &be in bs {
                    seed(ap, post(be), len);
                }
            } else {
                for &be in bs {
                    if mask_len(be) >= mlen {
                        continue;
                    }
                    n.seeds += 1;
                    n.length += len as u64;
                    seed(ap, post(be), len);
                }
            }
        }
    }
    debug_assert!(MIN_SEED <= KMER as u32);
}

/// What the self merge counts, before FastGA's per-thread halving.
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

    /// The counts as FastGA reports them with `threads` threads.
    pub(crate) fn counts(&self, threads: usize) -> SeedCounts {
        let nels: u64 = self.kmers.iter().sum();
        let cum: Vec<u64> = self.kmers.iter().scan(0, |s, &k| { *s += k; Some(*s) }).collect();
        let prefix_at = |i: u64| cum.partition_point(|&c| c <= i);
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

/// Self merge dispatcher for FastGA 1.5.1 (`new_self_merge_thread`) and
/// FastGA 1.2 (`old_self_merge_thread`).
#[allow(dead_code)]
pub(crate) fn merge_self(
    a: &Table,
    freq: u32,
    soft_mask: bool,
    ver: FastgaVersion,
    n: &mut SelfRaw,
    seed: impl FnMut(u64, u64, u32),
) {
    merge_self_range(a, 0..a.len(), freq, soft_mask, ver, n, seed);
}

/// Self merge on a 12-base-panel-aligned subrange `range` (`panels`).
pub(crate) fn merge_self_range(
    a: &Table,
    range: std::ops::Range<usize>,
    freq: u32,
    soft_mask: bool,
    ver: FastgaVersion,
    n: &mut SelfRaw,
    seed: impl FnMut(u64, u64, u32),
) {
    match ver {
        FastgaVersion::V1_5 => merge_self_v15(a, range, freq, soft_mask, n, seed),
        FastgaVersion::V1_2 => merge_self_v12(a, range, freq, soft_mask, n, seed),
    }
}

/// FastGA 1.5.1's `new_self_merge_thread` (`FastGA.c:1645-1908`): `T1` holds
/// every sampled position (so thread slicing in `self_adaptamer_merge` is by
/// total positions, `c > 1` copies of a 40-mer have `plen == 40`, and there
/// is no 4,096-entry ring buffer wrap-around self-pairing).
fn merge_self_v15(
    a: &Table,
    range: std::ops::Range<usize>,
    freq: u32,
    soft_mask: bool,
    n: &mut SelfRaw,
    mut seed: impl FnMut(u64, u64, u32),
) {
    let nk = a.len();
    let near = |x: u128, i: usize| {
        let l = lcp_entries(x, a.head(i));
        if l >= MIN_SEED { l } else { MIN_SEED - 1 }
    };
    for xi in range {
        let x = a.head(xi);
        let pfx = a.prefix8(xi);
        let c = a.count(xi);
        n.kmers[pfx] += c as u64;
        let own = a.entries(xi..xi + 1);
        if c > 1 {
            if c >= freq {
                continue;
            }
            let mlen = if soft_mask { KMER as u32 } else { KMER as u32 + 1 };
            for (ip, &pe) in own.iter().enumerate() {
                if mask_len(pe) >= mlen {
                    continue;
                }
                let p = post(pe);
                for (iq, &qe) in own.iter().enumerate() {
                    if ip == iq || mask_len(qe) >= mlen {
                        continue;
                    }
                    n.seeds[pfx] += 1;
                    n.length[pfx] += KMER;
                    seed(p, post(qe), KMER as u32);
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
        let mlen = if soft_mask { len } else { KMER as u32 + 1 };
        let pe = own[0];
        if mask_len(pe) >= mlen {
            continue;
        }
        let p = post(pe);
        for &qe in a.entries(lo..hi) {
            if post(qe) == p || mask_len(qe) >= mlen {
                continue;
            }
            n.seeds[pfx] += 1;
            n.length[pfx] += len as u64;
            seed(p, post(qe), len);
        }
    }
}

/// FastGA 1.2's `self_merge_thread`, including its 4,096-position ring wrap
/// quirk (FG-03) and seed length sum on exact duplicates.
fn merge_self_v12(
    a: &Table,
    range: std::ops::Range<usize>,
    freq: u32,
    soft_mask: bool,
    n: &mut SelfRaw,
    mut seed: impl FnMut(u64, u64, u32),
) {
    const RING: u32 = 4096;
    let nk = a.len();
    let mut panel = range.start;
    let near = |x: u128, i: usize| {
        let l = lcp_entries(x, a.head(i));
        if l >= MIN_SEED { l } else { MIN_SEED - 1 }
    };
    let mut prev: Option<u128> = None;
    for xi in range {
        let x = a.head(xi);
        if prev.is_some_and(|p| (x ^ p) & first_bases(MIN_SEED) != 0) {
            panel = xi;
        }
        prev = Some(x);
        let pfx = a.prefix8(xi);
        n.kmers[pfx] += 1;
        let c = a.count(xi);
        let below = if xi > 0 { near(x, xi - 1) } else { MIN_SEED - 1 };
        let above = if xi + 1 < nk { near(x, xi + 1) } else { MIN_SEED - 1 };
        let len = below.max(above);
        let own = a.entries(xi..xi + 1);
        if c > 1 {
            let mlen = if soft_mask { KMER as u32 } else { KMER as u32 + 1 };
            if !soft_mask {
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
            } else {
                for (ip, &pe) in own.iter().enumerate() {
                    if mask_len(pe) >= mlen {
                        continue;
                    }
                    n.positions += 1;
                    for (iq, &qe) in own.iter().enumerate() {
                        if ip != iq && mask_len(qe) < mlen {
                            n.seeds[pfx] += 1;
                            n.length[pfx] += len as u64;
                            seed(post(pe), post(qe), KMER as u32);
                        }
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
        let mlen = if soft_mask { len } else { KMER as u32 + 1 };
        let pe = own[0];
        if mask_len(pe) >= mlen {
            continue;
        }
        let p = post(pe);
        if !soft_mask {
            n.seeds[pfx] += total as u64 - 1;
            n.length[pfx] += (total as u64 - 1) * len as u64;
            n.positions += 1;
            for &q in a.entries(lo..hi) {
                if post(q) != p {
                    seed(p, post(q), len);
                }
            }
            let (first, mine) = (a.first(lo) - a.first(panel), a.first(xi) - a.first(panel));
            if mine / RING > first / RING {
                seed(p, p, len);
            }
        } else {
            n.positions += 1;
            for &qe in a.entries(lo..hi) {
                if post(qe) != p && mask_len(qe) < mlen {
                    n.seeds[pfx] += 1;
                    n.length[pfx] += len as u64;
                    seed(p, post(qe), len);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Genome;
    use crate::align::contig::contigs;
    use crate::align::index::{PARTS, Packing, entries, scan_index, table};
    use crate::align::store::Store;

    #[test]
    fn soft_mask_filters_fully_masked_seeds_only() {
        let mut x = 99887766u64;
        let mut rand_seq = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x % 4) as usize]
                })
                .collect()
        };
        let mut s1 = rand_seq(400);
        let s2 = s1.clone();
        // Lower-case bases 100..250 in s1 (150 bp soft-masked stretch)
        for b in &mut s1[100..250] {
            *b = b.to_ascii_lowercase();
        }
        let ga = Genome::from_seqs([("a", s1.as_slice())]);
        let gb = Genome::from_seqs([("b", s2.as_slice())]);
        let (ca, cb) = (contigs(&ga), contigs(&gb));
        let (pa, pb) = (Packing::new(&ca).unwrap(), Packing::new(&cb).unwrap());
        let ma = crate::align::mask::ContigMasks::build(&ga, &ca, true, &[] as &[&str]).unwrap();
        let dir = std::env::temp_dir();
        let (sa, sb) = (Store::new("tma", PARTS, 1 << 20, &dir), Store::new("tmb", PARTS, 1 << 20, &dir));
        scan_index(&ga, &ca, pa, 1, FastgaVersion::V1_5, &sa).unwrap();
        scan_index(&gb, &cb, pb, 1, FastgaVersion::V1_5, &sb).unwrap();

        let (mut unmasked_seeds, mut masked_seeds) = (0u64, 0u64);
        for part in 0..PARTS {
            let mut ka = entries(&ga, &ca, pa, ma.as_ref(), &sa, part, 1).unwrap();
            let mut kb = entries(&gb, &cb, pb, None, &sb, part, 1).unwrap();
            let mut ia = Default::default();
            let mut ib = Default::default();
            let ta = table(part, &mut ka, 10, FastgaVersion::V1_5, 1, &mut ia);
            let tb = table(part, &mut kb, 10, FastgaVersion::V1_5, 1, &mut ib);
            let mut c0 = SeedCounts::default();
            let mut c1 = SeedCounts::default();
            merge(&ta, &tb, 10, false, FastgaVersion::V1_5, &mut c0, |_, _, _| {});
            merge(&ta, &tb, 10, true, FastgaVersion::V1_5, &mut c1, |ap, _, len| {
                // Any surviving forward seed starting in 100..250 must extend past 250!
                let st = pa.start(ap);
                if (100..250).contains(&st) {
                    assert!(st + (len as u64) > 250, "seed at {st} len {len} should have been masked");
                }
            });
            unmasked_seeds += c0.seeds;
            masked_seeds += c1.seeds;
        }
        assert!(unmasked_seeds > masked_seeds && masked_seeds > 0, "{unmasked_seeds} vs {masked_seeds}");
    }
}
