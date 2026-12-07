//! FastGA's seed chains (`align_contigs`): seeds sorted by contig pair,
//! diagonal band and anti-diagonal, and chained along each pair of
//! neighbouring bands.

use super::index::Packing;

/// Diagonals are grouped in bands of 64 (`BUCK_SHIFT`).
const BAND_SHIFT: u32 = 6;

/// Where FastGA puts seeds on its diagonals: offsets that keep diagonals
/// and anti-diagonals non-negative, from the longest contig of each genome
/// (`AMXPOS`, `BMXPOS`). The bands depend on them, so they are FastGA's.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Frame {
    pub a_max: u64,
    pub b_max: u64,
    pub a: Packing,
    pub b: Packing,
}

/// A seed for chaining, as one sortable number: first contig (28 bits),
/// second contig (28), band (27), anti-diagonal (33), diagonal within the
/// band (6), length (6). Sorting these groups seeds by contig pair, then
/// band, then anti-diagonal.
pub(crate) type Placed = u128;

impl Frame {
    /// The seed of `len` bases at positions `a` and `b` of the two
    /// genomes: whether the two are on opposite strands, and its sortable
    /// form.
    #[inline]
    pub(crate) fn place(&self, a: u64, b: u64, len: u32) -> (bool, Placed) {
        let (i, j) = (self.a.pos(a), self.b.pos(b));
        let comp = self.a.rc(a) != self.b.rc(b);
        let (diag, anti) = if comp {
            (self.a_max + self.b_max - (i + j), self.a_max + j - i)
        } else {
            (self.b_max + i - j, i + j)
        };
        let band = diag >> BAND_SHIFT;
        debug_assert!(band < 1 << 27 && anti < 1 << 33 && len < 64);
        let key = (self.a.ctg(a) as u128) << 100
            | (self.b.ctg(b) as u128) << 72
            | (band as u128) << 45
            | (anti as u128) << 12
            | ((diag & 63) as u128) << 6
            | len as u128;
        (comp, key)
    }
}

/// The contig of the first genome a placed seed is in.
#[inline]
pub(crate) fn a_ctg(s: Placed) -> u32 {
    (s >> 100) as u32
}

/// The contig of the second genome a placed seed is in.
#[inline]
pub(crate) fn b_ctg(s: Placed) -> u32 {
    (s >> 72) as u32 & ((1 << 28) - 1)
}
#[inline]
fn pair(s: Placed) -> u64 {
    (s >> 72) as u64
}
#[inline]
fn band(s: Placed) -> u64 {
    ((s >> 45) & ((1 << 27) - 1)) as u64
}
#[inline]
fn anti(s: Placed) -> i64 {
    ((s >> 12) & ((1 << 33) - 1)) as i64
}
#[inline]
fn len(s: Placed) -> i64 {
    (s & 63) as i64
}
/// The diagonal within its band (0 to 63).
#[inline]
fn dg(s: Placed) -> i64 {
    ((s >> 6) & 63) as i64
}

/// Chain settings in anti-diagonal units (two per base), as FastGA keeps
/// them: `-c` and `-s` doubled.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ChainParams {
    /// A chain must cover this many anti-diagonals (`CHAIN_MIN`).
    pub min_cover: i64,
    /// A seed this far past the chain's end starts a new chain
    /// (`CHAIN_BREAK`).
    pub max_gap: i64,
}

/// A chain covering `min_cover` anti-diagonals: a hit, where FastGA looks
/// for alignments. Its tube is in FastGA's seed coordinates: diagonals
/// `dgmin..=dgmax` counted from the start of band `band` (0 to 127, the
/// band above holding 64 to 127), anti-diagonals `alow` (its first seed's)
/// to `ahgh` (the furthest a seed reached).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Hit {
    pub band: u64,
    /// whether the band above is in its pair of bands (FastGA's `aux`)
    pub aux: bool,
    pub dgmin: i64,
    pub dgmax: i64,
    pub alow: i64,
    pub ahgh: i64,
}

/// Counts the chains in sorted seeds (all of one strand) that cover
/// `min_cover` anti-diagonals: FastGA's "hits".
#[cfg(test)]
pub(crate) fn count_hits(seeds: &[Placed], p: &ChainParams) -> u64 {
    let mut hits = 0;
    for r in pairs(seeds) {
        pair_chains(&seeds[r], p, |_, _| hits += 1);
    }
    hits
}

/// The contig pairs in sorted seeds: the ranges of seeds of each.
pub(crate) fn pairs(seeds: &[Placed]) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < seeds.len() {
        let mut j = i + 1;
        while j < seeds.len() && pair(seeds[j]) == pair(seeds[i]) {
            j += 1;
        }
        out.push(i..j);
        i = j;
    }
    out
}

/// `align_contigs`' chains for one contig pair: `each(pairs_of_bands,
/// hit)` for each hit, in FastGA's order, with the number of pairs of
/// bands examined so far (FastGA starts its blocking afresh with each).
/// Each band is merged by anti-diagonal with the band above it; a chain
/// ends where a seed starts `max_gap` or more past the furthest
/// anti-diagonal reached. A chain of seeds from the lower band alone
/// counts only when that band was not the upper band of the pair before
/// (`new`), where it was counted already.
pub(crate) fn pair_chains(s: &[Placed], p: &ChainParams, mut each: impl FnMut(u32, Hit)) {
    let n = s.len();
    let mut b = 0;
    let mut cdiag = band(s[0]);
    let mut e = b;
    while e < n && band(s[e]) == cdiag {
        e += 1;
    }
    let mut new = true;
    let mut triple = 0;
    loop {
        let m = e;
        let mut aux = false;
        while e < n && band(s[e]) == cdiag + 1 {
            e += 1;
            aux = true;
        }
        if new || aux {
            triple += 1;
            // merge [b, m) (the lower band) and [m, e) by anti-diagonal,
            // the lower band first on ties; FastGA's starting values,
            // which only a first seed with no cover (-c 0) would keep
            let (mut si, mut ti) = (b, m);
            let mut ahgh = -p.max_gap;
            let mut cov = 0;
            let mut mix = 0u8;
            let (mut dgmin, mut dgmax) = (128, 0);
            let mut alow = if aux { anti(s[b]).min(anti(s[m])) } else { anti(s[b]) };
            loop {
                let lower = ti >= e || (si < m && anti(s[si]) <= anti(s[ti]));
                let (x, wch) = if si >= m && ti >= e {
                    (None, 1)
                } else if lower {
                    si += 1;
                    (Some(s[si - 1]), 1)
                } else {
                    ti += 1;
                    (Some(s[ti - 1]), 2)
                };
                let hit = |cov: i64, mix: u8| cov >= p.min_cover && (mix != 1 || new);
                let Some(x) = x else {
                    if hit(cov, mix) {
                        each(triple, Hit { band: cdiag, aux, dgmin, dgmax, alow, ahgh });
                    }
                    break;
                };
                let (a, l) = (anti(x), 2 * len(x));
                let d = dg(x) + if wch == 2 { 64 } else { 0 };
                if a < ahgh + p.max_gap {
                    let cps = a + l;
                    if cps > ahgh {
                        cov += if a >= ahgh { l } else { cps - ahgh };
                        ahgh = cps;
                    }
                    mix |= wch;
                    if d < dgmin {
                        dgmin = d;
                    } else if d > dgmax {
                        dgmax = d;
                    }
                } else {
                    if hit(cov, mix) {
                        each(triple, Hit { band: cdiag, aux, dgmin, dgmax, alow, ahgh });
                    }
                    cov = l;
                    ahgh = a + l;
                    mix = wch;
                    alow = a;
                    dgmin = d;
                    dgmax = d;
                }
            }
        }
        if e >= n {
            break;
        }
        if aux {
            b = m;
            cdiag += 1;
            new = false;
        } else {
            b = e;
            cdiag = band(s[e]);
            while e < n && band(s[e]) == cdiag {
                e += 1;
            }
            new = true;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::contig::Contig;

    fn seed(f: &Frame, a: u64, b: u64, len: u32) -> Placed {
        f.place(f.a.post(0, a, false), f.b.post(0, b, false), len).1
    }

    #[test]
    fn chains_need_cover_and_break_at_gaps() {
        let p = Packing::new(&[Contig { seq: 0, start: 0, len: 10_000 }]).unwrap();
        let f = Frame { a_max: 10_000, b_max: 10_000, a: p, b: p };
        let p = ChainParams { min_cover: 170, max_gap: 2000 };
        // three 40-base seeds on one diagonal, 30 apart: 100 bases covered
        let mut s: Vec<_> = [0, 30, 60].iter().map(|&d| seed(&f, 1000 + d, 2000 + d, 40)).collect();
        s.sort_unstable();
        assert_eq!(count_hits(&s, &p), 1);
        // two of them cover only 70 bases
        assert_eq!(count_hits(&s[..2], &p), 0);
        // a next seed starting 1,000 bases (2,000 anti-diagonals) or more
        // past the chain's end splits it; just under that, it joins
        let chain = |ds: &[u64]| {
            let mut s: Vec<_> = ds.iter().map(|&d| seed(&f, 1000 + d, 2000 + d, 40)).collect();
            s.sort_unstable();
            count_hits(&s, &p)
        };
        assert_eq!(chain(&[0, 30, 1070, 1100]), 0);
        assert_eq!(chain(&[0, 30, 1069, 1099]), 1);
    }
}
