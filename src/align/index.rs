//! FastGA's genome index (GIXmake): the 40-mers that start or end at a
//! (12,8) closed syncmer, on both strands, sorted, with those seen `freq`
//! or more times dropped.
//!
//! As FastGA does, mmat scans each genome once and keeps the index in
//! parts by first 6-mer ([`PARTS`] of them), in memory up to a limit and beyond
//! it in temp files; each part is then sorted on its own. A part holds
//! positions only (about two bytes each, as the differences between them),
//! and its 40-mers are read from the genome again when it is sorted.
//! FastGA's parts are by first 5-mer; smaller ones let more be sorted at
//! once in the same memory, and give the same index.

use std::ops::Range;

use super::contig::Contig;
use super::store::{Block, Store};
use crate::mem::prefetch;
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

/// The index is in parts by the first 6 bases of each 40-mer. The seeds
/// of a 40-mer come from 40-mers sharing at least its first 12 bases, so
/// they are always in the same part.
pub(crate) const PARTS: usize = 1 << 12;

/// The part of an index entry: its first 6 bases.
#[cfg(test)]
fn part_of(entry: u128) -> usize {
    (entry >> (48 + 68)) as usize
}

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

/// Syncmers starting at `lo..hi` of contig `ci`.
#[derive(Clone, Copy, Debug)]
struct Span {
    ci: usize,
    lo: u64,
    hi: u64,
}

/// The size of a stretch of work, in bases.
const STRETCH: u64 = 1 << 22;

/// Contigs cut into stretches of work of about `stretch` bases: parts of a
/// long contig, or runs of short ones.
fn stretches(contigs: &[Contig], stretch: u64) -> Vec<Vec<Span>> {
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

/// A thread hands the positions of a part to the store this many at a
/// time (some 5 kB).
const FLUSH: usize = 1 << 11;

/// Parts are staged in groups of this many (by their first 3 bases).
const GROUP: usize = 64;
/// A group's stage holds this many positions.
const STAGE: usize = 256;

/// A scan thread's positions on their way to the parts: a block for each
/// part, and in front of them a stage for each group of [`GROUP`] parts,
/// which collects positions (with their part in the group in the top
/// bits) and hands them on to the group's blocks [`STAGE`] at a time. A
/// position sent straight to one of 4,096 blocks missed the cache, on the
/// block and on the end of its bytes, and the scan spent more time on that
/// than on finding the syncmers; the stages (128 kB) stay in cache, and a
/// group's blocks are taken in turn.
struct Scatter {
    bufs: Vec<Block<u64>>,
    stage: Vec<u64>,
    fill: Vec<usize>,
    /// the first error from the store, if any: the scan goes on, and it is
    /// returned at the end of the work item
    failed: Option<crate::Error>,
}

impl Scatter {
    fn new() -> Scatter {
        Scatter {
            bufs: (0..PARTS).map(|_| Block::with_capacity(2 * FLUSH)).collect(),
            stage: vec![0; PARTS / GROUP * STAGE],
            fill: vec![0; PARTS / GROUP],
            failed: None,
        }
    }

    /// Adds position `x` (under 2^48: [`Packing::new`]) to part `b`.
    #[inline]
    fn put(&mut self, b: u16, x: u64, parts: &Store<u64>) {
        debug_assert!(x >> 48 == 0);
        let g = b as usize / GROUP;
        let f = self.fill[g];
        self.stage[g * STAGE + f] = (b as u64 % GROUP as u64) << 48 | x;
        self.fill[g] = f + 1;
        if f + 1 == STAGE {
            self.drain(g, parts);
        }
    }

    /// Hands group `g`'s stage on to its blocks, and full blocks to `parts`.
    fn drain(&mut self, g: usize, parts: &Store<u64>) {
        let n = std::mem::take(&mut self.fill[g]);
        let bufs = &mut self.bufs[g * GROUP..(g + 1) * GROUP];
        for &e in &self.stage[g * STAGE..g * STAGE + n] {
            let i = (e >> 48) as usize;
            let buf = &mut bufs[i];
            buf.push(e & 0xffff_ffff_ffff);
            if buf.len() >= FLUSH
                && let Err(e) = parts.put(g * GROUP + i, buf)
            {
                self.failed.get_or_insert(e);
            }
        }
    }

    /// Hands everything on to `parts`, so that nothing stays behind in a
    /// thread.
    fn finish(&mut self, parts: &Store<u64>) -> Result<()> {
        for g in 0..PARTS / GROUP {
            self.drain(g, parts);
        }
        if let Some(e) = self.failed.take() {
            return Err(e);
        }
        for (b, buf) in self.bufs.iter_mut().enumerate() {
            parts.put(b, buf)?;
        }
        Ok(())
    }
}

/// Scans a genome on all threads and puts the positions of its index
/// entries (`pack`) in `parts`, [`PARTS`] buckets by the first 6 bases of
/// each 40-mer.
pub(crate) fn scan_index(g: &Genome, contigs: &[Contig], pack: Packing, threads: usize, parts: &Store<u64>) -> Result<()> {
    scan_index_in(g, contigs, pack, threads, parts, STRETCH)
}

fn scan_index_in(
    g: &Genome,
    contigs: &[Contig],
    pack: Packing,
    threads: usize,
    parts: &Store<u64>,
    stretch: u64,
) -> Result<()> {
    // the stretches are about the same size, and each gives nothing back
    let items = stretches(contigs, stretch);
    let window = items.len().div_ceil(threads);
    par::ordered_window(
        threads,
        window,
        items.into_iter(),
        Scatter::new,
        |sc, spans| {
            for sp in &spans {
                let c = &contigs[sp.ci];
                let end = (sp.hi + TMER - 1).min(c.len);
                let w = g.words(c.seq as usize);
                let codes = (c.start + sp.lo..c.start + end).map(|p| ((w[(p / 32) as usize] >> (62 - 2 * (p % 32))) & 3) as u8);
                let ci = sp.ci as u32;
                scan_contig(c.len, sp.lo, codes, |j, fwd, rev| {
                    if let Some(b) = fwd {
                        sc.put(b, pack.post(ci, j, false), parts);
                    }
                    if let Some(b) = rev {
                        sc.put(b, pack.post(ci, j, true), parts);
                    }
                });
            }
            sc.finish(parts)
        },
        |()| Ok(true),
    )?;
    parts.flush()
}

/// Takes the positions of part `b` from `parts` as index entries: each
/// position's 40-mer, read from the genome, in the top 80 bits and the
/// position in the low 48.
pub(crate) fn entries(g: &Genome, contigs: &[Contig], pack: Packing, parts: &Store<u64>, b: usize) -> Result<Vec<u128>> {
    // where a position's 40-mer starts: the reads are far apart in the
    // genome, so each would miss the cache; they are started this many
    // positions ahead
    const AHEAD: usize = 32;
    // where each contig starts among the genome's packed bases
    let first: Vec<u64> = contigs.iter().map(|c| g.packed_start(c.seq as usize) + c.start).collect();
    let at = |p: u64| first[pack.ctg(p) as usize] + pack.start(p) - if pack.rc(p) { KMER - TMER } else { 0 };
    let mut out = Vec::with_capacity(parts.len(b));
    parts.take_each(b, |posts| {
        for (i, &p) in posts.iter().enumerate() {
            if let Some(&q) = posts.get(i + AHEAD) {
                let x = at(q);
                prefetch(g.packed_word(x));
                prefetch(g.packed_word(x + KMER - 1));
            }
            let k = g.kmer40_at(at(p));
            out.push((if pack.rc(p) { rc40(k) } else { k }) << 48 | p as u128);
        }
    })?;
    Ok(out)
}

/// Finds the syncmers starting at `lo` or after in a contig of `len`
/// bases (its two-bit codes from `lo` in `codes`), as GIXmake's
/// `scan_thread` does, and calls `hit(start, forward, reverse)` for each:
/// `forward` and `reverse` are the first 6 bases of its 40-mers on each
/// strand (their parts), where the contig has room for them.
///
/// An s-mer's order value is the smaller of two hashes: of its two 4-mers,
/// and of the reverse complements of the two (each in place, not the
/// s-mer's reverse complement). A 12-mer is a syncmer when its first
/// s-mer's value is at most those of the three inside it, or its last
/// s-mer's value is at most those of the other four.
pub(crate) fn scan_contig(
    len: u64,
    lo: u64,
    codes: impl Iterator<Item = u8>,
    mut hit: impl FnMut(u64, Option<u16>, Option<u16>),
) {
    if len < TMER {
        return;
    }
    // the syncmers found, handed to `hit` some at a time: each base adds
    // its 12-mer whether it is a syncmer or not, and only a syncmer moves
    // past it (a syncmer comes every 2.5 bases or so, at random, so a
    // branch on it cannot be predicted)
    const SOME: usize = 64;
    let mut found_j = [0u64; SOME];
    let mut found_t = [0u32; SOME];
    let mut n = 0;
    let mut give = |found_j: &[u64], found_t: &[u32]| {
        for (&j, &t) in found_j.iter().zip(found_t) {
            // the 12-mer at j, base j + 11 lowest: forward, bases j to
            // j + 5; reverse, the complements of j + 11 down to j + 6
            let fwd = (j + KMER <= len).then_some((t >> 12) as u16 & 0xfff);
            let rev = (j + SOFF >= KM4).then(|| {
                (RC4[(t & 0xff) as usize] as u16) << 4 | ((3 - ((t >> 8) & 3)) as u16) << 2 | (3 - ((t >> 10) & 3)) as u16
            });
            hit(j, fwd, rev);
        }
    };
    // the bases so far, newest lowest, and the order values of the four
    // s-mers before the current one (w1 the one just before)
    let mut e: u64 = 0;
    let (mut w1, mut w2, mut w3, mut w4) = (0u32, 0u32, 0u32, 0u32);
    for (q, c) in codes.enumerate() {
        let q = q as u64;
        e = (e << 2) | c as u64;
        if q < 7 {
            continue;
        }
        // the s-mer starting at i is complete
        let i = lo + q - 7;
        let (hi, lo8) = (((e >> 8) & 0xff) as usize, (e & 0xff) as usize);
        let v = (HASH[hi] * 251 + HASH[lo8]).min(HASH[RC4[hi] as usize] * 251 + HASH[RC4[lo8] as usize]);
        if i >= lo + SOFF {
            let inner = w1.min(w2).min(w3);
            let syncmer = (v <= w4.min(inner)) | (w4 <= inner);
            found_j[n] = i - SOFF;
            found_t[n] = (e & 0xff_ffff) as u32;
            n += syncmer as usize;
            if n == SOME {
                give(&found_j, &found_t);
                n = 0;
            }
        }
        (w4, w3, w2, w1) = (w3, w2, w1, v);
    }
    give(&found_j[..n], &found_t[..n]);
}

/// [`scan_contig`] as it was, one syncmer at a time: the reference for
/// its test.
#[cfg(test)]
fn scan_contig_ref(
    len: u64,
    lo: u64,
    codes: impl Iterator<Item = u8>,
    mut hit: impl FnMut(u64, Option<u16>, Option<u16>),
) {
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
        // forward: bases j..j+4, then j+4 and j+5 (the last of the 4-mers
        // at j+1 and j+2); reverse: the complements of j+11 down to j+8,
        // then of j+7 and j+6 (the s-mer's first 4-mer from its end)
        let fwd = (j + KMER <= len).then(|| {
            (first[(j & 7) as usize] as u16) << 4
                | ((first[((j + 1) & 7) as usize] & 3) as u16) << 2
                | (first[((j + 2) & 7) as usize] & 3) as u16
        });
        let rev = (i >= KM4)
            .then(|| (RC4[lo8] as u16) << 4 | ((3 - (hi & 3)) as u16) << 2 | (3 - ((hi >> 2) & 3)) as u16);
        hit(j, fwd, rev);
    }
}

#[cfg(test)]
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
#[cfg(test)]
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
    #[cfg(test)]
    #[inline]
    pub fn kmer(&self, i: usize) -> u128 {
        self.keys[self.start[i] as usize] >> 48
    }

    /// The entry of the `i`th 40-mer's first position: the 40-mer in the
    /// top 80 bits, so that two compare as their 40-mers do, unless equal.
    #[inline]
    pub fn head(&self, i: usize) -> u128 {
        self.keys[self.start[i] as usize]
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

/// The bases two entries' 40-mers share from their start (40 if equal).
#[inline]
pub(crate) fn lcp_entries(x: u128, y: u128) -> u32 {
    ((x ^ y).leading_zeros() / 2).min(KMER as u32)
}

/// The bits of an entry that hold the first `len` bases of its 40-mer.
#[inline]
pub(crate) fn first_bases(len: u32) -> u128 {
    !0u128 << (128 - 2 * len)
}

/// An entry's position.
#[inline]
pub(crate) fn post(entry: u128) -> u64 {
    (entry & 0xffff_ffff_ffff) as u64
}

/// Counts as GIXmake reports them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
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

    /// Each position goes to the part of its 40-mer's first 6 bases
    /// (forward from the syncmer, or reversed from 40 bases before its
    /// end), and stretches of work find what one scan of each contig does.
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
        // stretches of any size, and the parts in memory or spilled
        for (stretch, limit) in [(64, 1 << 30), (100, 4096), (640, 1 << 30), (STRETCH, 0)] {
            let parts = Store::new("test", PARTS, limit, &std::env::temp_dir());
            scan_index_in(&g, &c, p, 3, &parts, stretch).unwrap();
            let mut got = Vec::new();
            for b in 0..PARTS {
                for k in entries(&g, &c, p, &parts, b).unwrap() {
                    assert_eq!(part_of(k), b);
                    got.push((b as u16, post(k)));
                }
            }
            got.sort_unstable();
            assert_eq!(got, want, "stretch {stretch}");
            assert_eq!(parts.spilled() > 0, limit < 1 << 20, "stretch {stretch}");
        }
        assert!(want.len() > 1500, "{} entries", want.len());
    }

    #[test]
    fn scan_contig_finds_what_it_did_one_at_a_time() {
        let mut x = 0x0123_4567_89ab_cdefu64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for len in [0, 11, 12, 13, 20, 39, 40, 41, 45, 100, 1000, 5000] {
            // random bases, and runs of one base (equal order values)
            let codes: Vec<u8> =
                (0..len).map(|i| if (i / 50) % 3 == 1 { 2 } else { (rng() >> 20) as u8 & 3 }).collect();
            for lo in [0, 1, 7, 33, 400] {
                if lo > len {
                    continue;
                }
                let (mut a, mut b) = (Vec::new(), Vec::new());
                scan_contig(len, lo, codes[lo as usize..].iter().copied(), |j, f, r| a.push((j, f, r)));
                scan_contig_ref(len, lo, codes[lo as usize..].iter().copied(), |j, f, r| b.push((j, f, r)));
                assert_eq!(a, b, "len {len} lo {lo}");
            }
        }
    }
}
