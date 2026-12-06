//! FastGA's genome index (GIXmake), built in memory: the 40-mers that start
//! or end at a (12,8) closed syncmer, on both strands, sorted, with those
//! seen `freq` or more times dropped.
//!
//! FastGA writes the index to disk. mmat keeps a bitmap of each genome's
//! syncmers (one bit a base) and builds the index a group of parts at a
//! time: each part is the 40-mers starting with one 4-mer, read from the
//! genome where the bitmap says, and sorted.

use std::mem::MaybeUninit;
use std::ops::Range;

use super::contig::Contig;
use crate::{Genome, Result, par};

/// FastGA's k-mer length.
pub(crate) const KMER: u64 = 40;
/// Syncmer length (GIXmake's `TMER`).
const TMER: u64 = 12;
/// How far the last s-mer of a syncmer starts from its first
/// (`SOFF = TMER - SMER`, with s-mers of 8).
const SOFF: u64 = 4;
/// A reverse 40-mer needs this many bases before its syncmer's last s-mer
/// (GIXmake's `KM4`).
const KM4: u64 = KMER - 8;

/// GIXmake's `hash`: a shuffle of the 256 4-mers, used to order s-mers.
const HASH: [u32; 256] = {
    let mut h = [0u32; 256];
    let mut x = 0;
    while x < 256 {
        let (i1, i2, i3, i4) = (x >> 6, (x >> 4) & 3, (x >> 2) & 3, x & 3);
        h[x] = ((i1 << 6) | (((i2 + 1) & 3) << 4) | (((i3 + 2) & 3) << 2) | ((i4 + 3) & 3)) as u32;
        x += 1;
    }
    h
};

/// The reverse complement of each 4-mer (GIXmake's `Comp`).
pub(crate) const RC4: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut x = 0;
    while x < 256 {
        let (b0, b1, b2, b3) = (x >> 6, (x >> 4) & 3, (x >> 2) & 3, x & 3);
        t[x] = (((3 - b3) << 6) | ((3 - b2) << 4) | ((3 - b1) << 2) | (3 - b0)) as u8;
        x += 1;
    }
    t
};

/// How a genome's positions are packed into the 47 bits an index entry
/// has for them: contig, syncmer start in the contig, and strand (1 for
/// the reverse complement), in that order, so they sort by position.
///
/// The 40-mer of a forward position starts at the syncmer; that of a
/// reverse one is the reverse complement of the 40 bases ending at the
/// syncmer's end (`start + 12`), which is where FastGA puts its position.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Packing {
    /// bits for the start
    sbits: u32,
}

impl Packing {
    /// The packing for these contigs, if their numbers and lengths fit.
    pub(crate) fn new(contigs: &[Contig]) -> Option<Packing> {
        let longest = contigs.iter().map(|c| c.len).max().unwrap_or(1).max(1);
        let sbits = 64 - longest.leading_zeros();
        let cbits = 64 - (contigs.len() as u64).leading_zeros();
        (sbits + cbits < 48).then_some(Packing { sbits })
    }

    #[inline]
    pub(crate) fn post(&self, ctg: u32, start: u64, rc: bool) -> u64 {
        ((ctg as u64) << self.sbits | start) << 1 | rc as u64
    }

    #[inline]
    pub(crate) fn ctg(&self, p: u64) -> u32 {
        (p >> (self.sbits + 1)) as u32
    }

    #[inline]
    pub(crate) fn start(&self, p: u64) -> u64 {
        (p >> 1) & ((1 << self.sbits) - 1)
    }

    #[inline]
    pub(crate) fn rc(&self, p: u64) -> bool {
        p & 1 != 0
    }

    /// FastGA's position for a post: the syncmer's start, or its end on
    /// the reverse strand.
    #[inline]
    pub(crate) fn pos(&self, p: u64) -> u64 {
        self.start(p) + if self.rc(p) { TMER } else { 0 }
    }
}

/// A genome's syncmers: one bit a base, set where a syncmer starts, each
/// contig's bits from a new word.
pub(crate) struct Syncmers {
    bits: Vec<u64>,
    /// each contig's first word in `bits`
    word: Vec<usize>,
    /// how many index entries (40-mers) start with each 4-mer
    pub per_byte: [u64; 256],
    /// the work, in stretches of about 4 Mb (parts of a long contig, or
    /// runs of short ones), and the entries of each by first 4-mer
    items: Vec<Vec<Span>>,
    item_bytes: Vec<[u64; 256]>,
}

/// Syncmers starting at `lo..hi` of contig `ci`.
#[derive(Clone, Copy, Debug)]
struct Span {
    ci: usize,
    lo: u64,
    hi: u64,
}

/// The size of a stretch of work, in bases (a multiple of 64, so that
/// stretches of a contig have bitmap words of their own).
const STRETCH: u64 = 1 << 22;

/// Contigs cut into stretches of work of `size` bases.
fn stretches(contigs: &[Contig], stretch: u64) -> Vec<Vec<Span>> {
    debug_assert!(stretch.is_multiple_of(64));
    let mut out = Vec::new();
    let (mut cur, mut size) = (Vec::new(), 0);
    for (ci, c) in contigs.iter().enumerate() {
        let mut lo = 0;
        while lo < c.len {
            let hi = (lo + stretch).min(c.len);
            cur.push(Span { ci, lo, hi });
            size += hi - lo;
            if size >= stretch {
                out.push(std::mem::take(&mut cur));
                size = 0;
            }
            lo = hi;
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

impl Syncmers {
    /// Finds every syncmer of a genome, on all threads.
    pub(crate) fn find(g: &Genome, contigs: &[Contig], threads: usize) -> Result<Syncmers> {
        Syncmers::find_in(g, contigs, threads, STRETCH)
    }

    fn find_in(g: &Genome, contigs: &[Contig], threads: usize, stretch: u64) -> Result<Syncmers> {
        let items = stretches(contigs, stretch);
        let mut s = Syncmers {
            bits: Vec::new(),
            word: vec![0; contigs.len()],
            per_byte: [0; 256],
            item_bytes: Vec::with_capacity(items.len()),
            items: Vec::new(),
        };
        par::ordered(
            threads,
            items.iter(),
            || (),
            |_, spans| {
                let mut bits = Vec::new();
                let mut per_byte = [0u64; 256];
                for sp in spans {
                    let c = &contigs[sp.ci];
                    let at = bits.len();
                    bits.resize(at + (sp.hi.div_ceil(64) - sp.lo / 64) as usize, 0);
                    let end = (sp.hi + TMER - 1).min(c.len);
                    let w = g.words(c.seq as usize);
                    let codes = (c.start + sp.lo..c.start + end)
                        .map(|p| ((w[(p / 32) as usize] >> (62 - 2 * (p % 32))) & 3) as u8);
                    scan_contig(c.len, sp.lo, codes, |j, fwd, rev| {
                        let k = j - sp.lo;
                        bits[at + (k / 64) as usize] |= 1 << (k % 64);
                        if let Some(b) = fwd {
                            per_byte[b as usize] += 1;
                        }
                        if let Some(b) = rev {
                            per_byte[b as usize] += 1;
                        }
                    });
                }
                Ok((bits, per_byte))
            },
            |(mut bits, per_byte)| {
                let i = s.item_bytes.len();
                let mut at = s.bits.len();
                for sp in &items[i] {
                    if sp.lo == 0 {
                        s.word[sp.ci] = at;
                    }
                    at += (sp.hi.div_ceil(64) - sp.lo / 64) as usize;
                }
                s.bits.append(&mut bits);
                for (a, b) in s.per_byte.iter_mut().zip(per_byte) {
                    *a += b;
                }
                s.item_bytes.push(per_byte);
                Ok(true)
            },
        )?;
        s.items = items;
        Ok(s)
    }

    /// How many index entries start with a 4-mer in `bytes`.
    pub(crate) fn entries_in(&self, bytes: Range<usize>) -> usize {
        self.per_byte[bytes].iter().sum::<u64>() as usize
    }

    /// Puts the index entries whose 40-mers start with a 4-mer in `bytes`
    /// in `arena`, by that 4-mer (where each starts is returned, and the
    /// end), each in position order: each 40-mer in the top 80 bits, its
    /// position (`pack`) in the low 48. Each stretch of work fills its own
    /// slice of each part.
    pub(crate) fn entries(
        &self,
        g: &Genome,
        contigs: &[Contig],
        pack: Packing,
        bytes: Range<usize>,
        threads: usize,
        arena: &mut Vec<u128>,
    ) -> Result<Vec<usize>> {
        let np = bytes.len();
        let total = self.entries_in(bytes.clone());
        arena.clear();
        arena.reserve(total);
        let mut bounds = vec![0usize];
        let mut slices: Vec<Vec<&mut [MaybeUninit<u128>]>> = (0..self.items.len()).map(|_| Vec::with_capacity(np)).collect();
        {
            let mut rest = &mut arena.spare_capacity_mut()[..total];
            for b in bytes.clone() {
                for (ii, n) in self.item_bytes.iter().enumerate() {
                    let (head, tail) = std::mem::take(&mut rest).split_at_mut(n[b] as usize);
                    slices[ii].push(head);
                    rest = tail;
                }
                bounds.push(bounds.last().unwrap() + self.per_byte[b] as usize);
            }
        }
        par::ordered(
            threads,
            self.items.iter().zip(slices),
            || (),
            |_, (spans, mut parts)| {
                let mut at = vec![0usize; np];
                let mut put = |b: usize, x: u128| {
                    let i = b - bytes.start;
                    parts[i][at[i]].write(x);
                    at[i] += 1;
                };
                for sp in spans {
                    let c = &contigs[sp.ci];
                    let seq = c.seq as usize;
                    let words = g.words(seq);
                    // the 4-mer at contig position p, from the packed words
                    let four = |p: u64| {
                        let p = c.start + p;
                        let (w, s) = ((p / 32) as usize, 2 * (p % 32) as u32);
                        let x = if s <= 56 { words[w] << s } else { words[w] << s | words[w + 1] >> (64 - s) };
                        (x >> 56) as usize
                    };
                    let w0 = self.word[sp.ci] + (sp.lo / 64) as usize;
                    let nw = (sp.hi.div_ceil(64) - sp.lo / 64) as usize;
                    for (wi, &w) in self.bits[w0..w0 + nw].iter().enumerate() {
                        let mut w = w;
                        while w != 0 {
                            let j = sp.lo + wi as u64 * 64 + w.trailing_zeros() as u64;
                            w &= w - 1;
                            if j + KMER <= c.len {
                                let b = four(j);
                                if bytes.contains(&b) {
                                    let k = kmer40(g, seq, c.start + j);
                                    put(b, k << 48 | pack.post(sp.ci as u32, j, false) as u128);
                                }
                            }
                            if j + SOFF >= KM4 {
                                let b = RC4[four(j + 8)] as usize;
                                if bytes.contains(&b) {
                                    let k = rc40(kmer40(g, seq, c.start + j + TMER - KMER));
                                    put(b, k << 48 | pack.post(sp.ci as u32, j, true) as u128);
                                }
                            }
                        }
                    }
                }
                // every slot must be written before the arena is read
                if at.iter().zip(&parts).any(|(a, p)| *a != p.len()) {
                    return Err(crate::Error::Invalid("index entries miscounted (a bug in mmat)".into()));
                }
                Ok(())
            },
            |()| Ok(true),
        )?;
        // SAFETY: the check above found each slot of 0..total written once
        unsafe { arena.set_len(total) };
        Ok(bounds)
    }
}

/// Finds the syncmers starting at `lo` or after in a contig of `len`
/// bases (its two-bit codes from `lo` in `codes`), as GIXmake's
/// `scan_thread` does, and calls `hit(start, forward, reverse)` for each:
/// `forward` and `reverse` are the first 4-mers of its 40-mers on each
/// strand, where the contig has room for them.
///
/// An s-mer's order value is the smaller of two hashes: of its two 4-mers,
/// and of the reverse complements of the two (each in place, not the
/// s-mer's reverse complement). A 12-mer is a syncmer when its first
/// s-mer's value is at most those of the three inside it, or its last
/// s-mer's value is at most those of the other four.
pub(crate) fn scan_contig(len: u64, lo: u64, codes: impl Iterator<Item = u8>, mut hit: impl FnMut(u64, Option<u8>, Option<u8>)) {
    if len < TMER {
        return;
    }
    let mut e8: u32 = 0;
    let mut val = [0u32; 8];
    let mut first = [0u8; 8];
    for (q, c) in codes.enumerate() {
        let q = q as u64;
        e8 = ((e8 << 2) | c as u32) & 0xffff;
        if q < 7 {
            continue;
        }
        // the s-mer starting at i is complete
        let i = lo + q - 7;
        let (hi, lo8) = ((e8 >> 8) as usize, (e8 & 0xff) as usize);
        let v = (HASH[hi] * 251 + HASH[lo8]).min(HASH[RC4[hi] as usize] * 251 + HASH[RC4[lo8] as usize]);
        val[(i & 7) as usize] = v;
        first[(i & 7) as usize] = hi as u8;
        if i < lo + SOFF {
            continue;
        }
        let w = |d: u64| val[((i - d) & 7) as usize];
        let inner = w(1).min(w(2)).min(w(3));
        if !(v <= w(4).min(inner) || w(4) <= inner) {
            continue;
        }
        let j = i - SOFF;
        let fwd = (j + KMER <= len).then_some(first[(j & 7) as usize]);
        let rev = (i >= KM4).then_some(RC4[lo8]);
        hit(j, fwd, rev);
    }
}

#[inline]
fn kmer40(g: &Genome, seq: usize, pos: u64) -> u128 {
    (g.kmer(seq, pos, 20) as u128) << 40 | g.kmer(seq, pos + 20, 20) as u128
}

/// Reverse complement of a 40-mer.
#[inline]
pub(crate) fn rc40(x: u128) -> u128 {
    const M2: u128 = 0x3333_3333_3333_3333_3333_3333_3333_3333;
    const M4: u128 = 0x0f0f_0f0f_0f0f_0f0f_0f0f_0f0f_0f0f_0f0f;
    let v = !x;
    let v = ((v >> 2) & M2) | ((v & M2) << 2);
    let v = ((v >> 4) & M4) | ((v & M4) << 4);
    v.swap_bytes() >> (128 - 2 * KMER)
}

/// Bases two 40-mers share at their start (40 if equal).
#[inline]
pub(crate) fn lcp(x: u128, y: u128) -> u32 {
    if x == y { KMER as u32 } else { ((x ^ y).leading_zeros() - (128 - 2 * KMER as u32)) / 2 }
}

/// The index of one part: its entries (40-mer and position, as one
/// number) whose 40-mers are seen fewer than `freq` times, sorted, and
/// where each 40-mer's entries start.
pub(crate) struct Table<'a> {
    keys: &'a [u128],
    /// the first entry of each 40-mer, and the number of entries at the end
    start: Vec<u32>,
}

impl Table<'_> {
    /// The number of 40-mers.
    #[inline]
    pub fn len(&self) -> usize {
        self.start.len() - 1
    }

    /// The `i`th 40-mer.
    #[inline]
    pub fn kmer(&self, i: usize) -> u128 {
        self.keys[self.start[i] as usize] >> 48
    }

    /// How many times the `i`th 40-mer is seen.
    #[inline]
    pub fn count(&self, i: usize) -> u32 {
        self.start[i + 1] - self.start[i]
    }

    /// The index of the `i`th 40-mer's first position among all the
    /// part's positions (`len()` for the end).
    #[inline]
    pub fn first(&self, i: usize) -> u32 {
        self.start[i]
    }

    /// The entries of 40-mers `r` (their positions through [`post`]).
    #[inline]
    pub fn entries(&self, r: Range<usize>) -> &[u128] {
        &self.keys[self.start[r.start] as usize..self.start[r.end] as usize]
    }
}

/// An entry's position.
#[inline]
pub(crate) fn post(entry: u128) -> u64 {
    (entry & 0xffff_ffff_ffff) as u64
}

/// Counts as GIXmake reports them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IndexCounts {
    /// Distinct 40-mers kept (seen fewer than `freq` times).
    pub kmers_kept: u64,
    /// Distinct 40-mers dropped.
    pub kmers_dropped: u64,
    /// Positions of every 40-mer, kept or dropped.
    pub positions: u64,
    /// Positions of the dropped 40-mers.
    pub positions_dropped: u64,
}

impl IndexCounts {
    pub(crate) fn add(&mut self, o: &IndexCounts) {
        self.kmers_kept += o.kmers_kept;
        self.kmers_dropped += o.kmers_dropped;
        self.positions += o.positions;
        self.positions_dropped += o.positions_dropped;
    }

    /// GIXmake's two lines. Its "kept" positions are all positions less
    /// twice the dropped ones, as a share of all less the dropped (so the
    /// two shares add up to 100%); this gives the same numbers.
    pub fn fastga_lines(&self) -> String {
        let (e, d) = (self.positions as i64, self.positions_dropped as i64);
        let base = (e - d) as f64;
        format!(
            "  Kept:    {:11} kmers, {:11}({:5.1}%) positions\n  Dropped: {:11} kmers, {:11}({:5.1}%) positions\n",
            self.kmers_kept,
            e - 2 * d,
            (e - 2 * d) as f64 * 100.0 / base,
            self.kmers_dropped,
            d,
            d as f64 * 100.0 / base
        )
    }
}

/// Sorts one part's entries and keeps the 40-mers seen fewer than `freq`
/// times, in place.
pub(crate) fn table<'a>(keys: &'a mut [u128], freq: u32, n: &mut IndexCounts) -> Table<'a> {
    keys.sort_unstable();
    n.positions += keys.len() as u64;
    let mut start = vec![0u32];
    let (mut i, mut w) = (0, 0);
    while i < keys.len() {
        let k = keys[i] >> 48;
        let mut j = i + 1;
        while j < keys.len() && keys[j] >> 48 == k {
            j += 1;
        }
        let c = j - i;
        if c as u32 >= freq {
            n.kmers_dropped += 1;
            n.positions_dropped += c as u64;
        } else {
            n.kmers_kept += 1;
            keys.copy_within(i..j, w);
            w += c;
            start.push(w as u32);
        }
        i = j;
    }
    Table { keys: &keys[..w], start }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tables_match_gixmake() {
        // GIXmake's printed table starts and ends so
        assert_eq!(&HASH[..4], &[0x1b, 0x18, 0x19, 0x1a]);
        assert_eq!(HASH[255], 0xc6);
        assert_eq!(HASH[0x40], 0x5b);
        // aacg -> cgtt
        assert_eq!(RC4[0b00_00_01_10], 0b01_10_11_11);
    }

    #[test]
    fn rc_and_lcp() {
        let g = Genome::from_seqs([("s", "ACGTTGCAAGGCTTAACCGGTATATCCGGAAGTCAGTCAGGATCCA")]);
        let x = kmer40(&g, 0, 0);
        assert_eq!(rc40(rc40(x)), x);
        let mut v = Vec::new();
        g.codes_rc(0, 0, 40, &mut v);
        let r = v.iter().fold(0u128, |a, &b| a << 2 | b as u128);
        assert_eq!(rc40(x), r);
        assert_eq!(lcp(x, x), 40);
        assert_eq!(lcp(x, x ^ 1), 39);
        assert_eq!(lcp(x, x ^ (3 << 78)), 0);
        assert_eq!(lcp(x, x ^ (1 << 56)), 11);
    }

    #[test]
    fn packing_round_trips() {
        let c = [Contig { seq: 0, start: 0, len: 1000 }, Contig { seq: 1, start: 5, len: 70 }];
        let p = Packing::new(&c).unwrap();
        let x = p.post(1, 999, true);
        assert_eq!((p.ctg(x), p.start(x), p.rc(x), p.pos(x)), (1, 999, true, 1011));
        assert!(p.post(0, 5, false) < p.post(0, 5, true) && p.post(0, 999, true) < p.post(1, 0, false));
    }

    /// Each entry's 40-mer is what the genome has there: forward from the
    /// syncmer, or reversed from 40 bases before its end; and stretches of
    /// work find what one scan of each contig does.
    #[test]
    fn entries_hold_their_kmers() {
        let mut x = 12345u64;
        let mut seq = |n: usize| -> String {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x % 4) as usize] as char
                })
                .collect()
        };
        let (s1, s2, s3) = (seq(3000), seq(30), seq(700));
        let g = Genome::from_seqs([("s1", s1.as_str()), ("s2", s2.as_str()), ("s3", s3.as_str())]);
        let c = super::super::contig::contigs(&g);
        let p = Packing::new(&c).unwrap();
        // one scan of each contig
        let mut want = Vec::new();
        for (ci, ct) in c.iter().enumerate() {
            let w = g.words(ct.seq as usize);
            let codes = (ct.start..ct.start + ct.len).map(|q| ((w[(q / 32) as usize] >> (62 - 2 * (q % 32))) & 3) as u8);
            scan_contig(ct.len, 0, codes, |j, f, r| {
                if let Some(b) = f {
                    want.push((b, p.post(ci as u32, j, false)));
                }
                if let Some(b) = r {
                    want.push((b, p.post(ci as u32, j, true)));
                }
            });
        }
        want.sort_unstable();
        for stretch in [64, 128, 640, STRETCH] {
            let sy = Syncmers::find_in(&g, &c, 3, stretch).unwrap();
            let mut arena = Vec::new();
            let bounds = sy.entries(&g, &c, p, 0..256, 3, &mut arena).unwrap();
            assert_eq!(bounds.len(), 257);
            let mut got = Vec::new();
            for b in 0..256 {
                for &k in &arena[bounds[b]..bounds[b + 1]] {
                    let (post, kmer) = ((k & 0xffff_ffff_ffff) as u64, k >> 48);
                    assert_eq!((kmer >> 72) as usize, b);
                    let (ci, j) = (p.ctg(post) as usize, p.start(post));
                    let at = c[ci].start + j;
                    let seqi = c[ci].seq as usize;
                    let kmer_there =
                        if p.rc(post) { rc40(kmer40(&g, seqi, at + TMER - KMER)) } else { kmer40(&g, seqi, at) };
                    assert_eq!(kmer, kmer_there);
                    got.push((b as u8, post));
                }
            }
            got.sort_unstable();
            assert_eq!(got, want, "stretch {stretch}");
            // a part of the bytes only
            let bounds = sy.entries(&g, &c, p, 40..90, 3, &mut arena).unwrap();
            assert_eq!(bounds.last().copied(), Some(sy.entries_in(40..90)));
            assert_eq!(arena.len(), sy.entries_in(40..90));
        }
        assert!(want.len() > 1500, "{} entries", want.len());
    }
}
