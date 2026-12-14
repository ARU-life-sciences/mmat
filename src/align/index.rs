//! FastGA's genome index (GIXmake): the 40-mers that start or end at a
//! (12,8) closed syncmer, on both strands, sorted.
//!
//! In FastGA 1.5.1 (the default), s-mers are ordered by GIXmake's `TMap`
//! permutation, every syncmer 40-mer is kept in the index (with frequency
//! filtering deferred to the adaptive seed merge), and each position carries
//! its soft-mask prefix length (`pbg`, 0..=40); in FastGA 1.2 mode, s-mers
//! use GIXmake 1.2's `hash` and 40-mers seen `freq` or more times in one
//! genome are dropped from its index.
//!
//! As FastGA does, mmat scans each genome once and keeps the index in
//! parts by first 6-mer ([`PARTS`] of them), in memory up to a limit and beyond
//! it in temp files; each part is then sorted on its own. A part holds
//! positions only (about two bytes each, as the differences between them),
//! and its 40-mers are read from the genome again when it is sorted.
//! FastGA's parts are by first 5-mer; smaller ones let more be sorted at
//! once in the same memory, and give the same index.

use std::ops::Range;

use super::FastgaVersion;
use super::contig::Contig;
use super::mask::ContigMasks;
use super::store::{Block, Store};
use crate::mem::prefetch;
use crate::{Genome, Result, par};

/// FastGA's k-mer length.
pub(crate) const KMER: u64 = 40;
/// Syncmer length (GIXmake's `TMER`).
pub(crate) const TMER: u64 = 12;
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

/// Low 60 bits of an index entry: 48 bits of packed position (`bits 12..60`)
/// and 12 bits holding the soft-mask prefix length `pbg` (`bits 0..8`).
/// The top 68 bits (`bits 60..128`) hold bases 7..=40 of the 40-mer (whose
/// first 6 bases are the part index).
pub(crate) const META: u128 = (1u128 << 60) - 1;

/// GIXmake 1.2's `hash`: a shuffle of the 256 4-mers, used to order s-mers.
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

/// GIXmake 1.5.1's `TMap`: 256-entry permutation of 4-mers used to order s-mers.
const TMAP: [u32; 256] = [
    0xff, 0xd4, 0xf5, 0xfd, 0xe4, 0xad, 0x21, 0xa5, 0xed, 0x64, 0xbf, 0xa9, 0xf3, 0x70, 0xd6, 0xf0,
    0xca, 0x89, 0xcb, 0xc9, 0x82, 0x9d, 0x13, 0x79, 0x0a, 0x0f, 0x25, 0x19, 0x3e, 0x47, 0xa3, 0xa8,
    0xf9, 0x5e, 0xe8, 0xa1, 0xb0, 0x71, 0x1d, 0x8c, 0xde, 0x69, 0xe7, 0x7c, 0x56, 0x3f, 0x90, 0xa4,
    0xeb, 0x45, 0x59, 0xf1, 0x97, 0x4c, 0x08, 0xa0, 0xb8, 0x4a, 0x86, 0xc8, 0xcd, 0x98, 0x7d, 0xfc,
    0xef, 0x4d, 0x83, 0x7e, 0xdc, 0x66, 0x2b, 0x8e, 0xe0, 0xa7, 0xd0, 0xa2, 0x88, 0x5f, 0x7f, 0xd9,
    0x9b, 0x78, 0xd1, 0x8b, 0xc3, 0x8f, 0x2d, 0xe6, 0x18, 0x27, 0x2c, 0x24, 0x94, 0xb7, 0xce, 0xbd,
    0x0d, 0x04, 0x1c, 0x09, 0x16, 0x23, 0x00, 0x1e, 0x1a, 0x29, 0x2e, 0x15, 0x01, 0x10, 0x2a, 0x20,
    0xbe, 0x31, 0x43, 0x58, 0xc2, 0xaa, 0x1f, 0xe5, 0xc5, 0x9e, 0xcf, 0xc6, 0x68, 0xb2, 0x80, 0xf4,
    0xf8, 0x53, 0xb6, 0x93, 0x76, 0x37, 0x11, 0x40, 0xda, 0x51, 0xba, 0x46, 0x42, 0x30, 0x60, 0x6d,
    0x5c, 0x39, 0x9f, 0x48, 0x6c, 0x62, 0x28, 0x67, 0x06, 0x12, 0x26, 0x0e, 0x33, 0x50, 0xa6, 0x63,
    0xdd, 0x3b, 0xab, 0x4b, 0x72, 0x5b, 0x22, 0x6f, 0xb4, 0x61, 0x92, 0x99, 0x36, 0x38, 0x65, 0xac,
    0x4f, 0x2f, 0x32, 0x44, 0x54, 0x3c, 0x03, 0x5d, 0x73, 0x3a, 0x77, 0x84, 0x8d, 0x4e, 0x49, 0xd2,
    0xfb, 0x91, 0x6a, 0xcc, 0x8a, 0x35, 0x02, 0x55, 0x7a, 0x34, 0x96, 0x3d, 0xd3, 0x41, 0x85, 0xf2,
    0xb1, 0x75, 0xc4, 0xb5, 0xbb, 0xb3, 0x1b, 0xd5, 0x07, 0x05, 0x17, 0x0b, 0x7b, 0xd7, 0xdf, 0xea,
    0xe3, 0x57, 0xc0, 0x95, 0x9c, 0x6e, 0x14, 0xae, 0xb9, 0x6b, 0xc1, 0x81, 0x87, 0x74, 0xd8, 0xe2,
    0xec, 0x52, 0xbc, 0xe9, 0xe1, 0xdb, 0x0c, 0xf7, 0xaf, 0x5a, 0x9a, 0xc7, 0xfa, 0xf6, 0xee, 0xfe,
];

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
pub(crate) fn scan_index(
    g: &Genome,
    contigs: &[Contig],
    pack: Packing,
    threads: usize,
    ver: FastgaVersion,
    parts: &Store<u64>,
) -> Result<()> {
    scan_index_in(g, contigs, pack, threads, ver, parts, STRETCH)
}

fn scan_index_in(
    g: &Genome,
    contigs: &[Contig],
    pack: Packing,
    threads: usize,
    ver: FastgaVersion,
    parts: &Store<u64>,
    stretch: u64,
) -> Result<()> {
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

    let v15 = ver == FastgaVersion::V1_5;
    // the stretches are about the same size, and each gives nothing back
    let items = stretches(contigs, stretch);
    let workers = par::resolve(threads).min(items.len().max(1));
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let err: Mutex<Option<crate::Error>> = Mutex::new(None);
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| {
                let mut sc = Scatter::new();
                loop {
                    if stop.load(Ordering::Relaxed) {
                        return;
                    }
                    let idx = next.fetch_add(1, Ordering::Relaxed);
                    let Some(spans) = items.get(idx) else { break };
                    for sp in spans {
                        let c = &contigs[sp.ci];
                        let end = (sp.hi + TMER - 1).min(c.len);
                        let w = g.words(c.seq as usize);
                        let codes = (c.start + sp.lo..c.start + end)
                            .map(|p| ((w[(p / 32) as usize] >> (62 - 2 * (p % 32))) & 3) as u8);
                        let ci = sp.ci as u32;
                        let put = |j, fwd, rev| {
                            if let Some(b) = fwd {
                                sc.put(b, pack.post(ci, j, false), parts);
                            }
                            if let Some(b) = rev {
                                sc.put(b, pack.post(ci, j, true), parts);
                            }
                        };
                        if v15 {
                            scan_contig_with::<true>(c.len, sp.lo, codes, put);
                        } else {
                            scan_contig_with::<false>(c.len, sp.lo, codes, put);
                        }
                    }
                    if let Some(e) = sc.failed.take() {
                        stop.store(true, Ordering::Relaxed);
                        err.lock().unwrap().get_or_insert(e);
                        return;
                    }
                }
                if let Err(e) = sc.finish(parts) {
                    stop.store(true, Ordering::Relaxed);
                    err.lock().unwrap().get_or_insert(e);
                }
            });
        }
    });
    if let Some(e) = err.into_inner().unwrap() {
        return Err(e);
    }
    parts.flush()
}

/// Where the positions of an index's parts come from: the scan's store, or
/// a saved index ([`super::saved::Saved`]).
pub(crate) trait PartPositions {
    /// How many positions part `b` has.
    fn len(&self, b: usize) -> usize;
    /// Gives part `b`'s positions to `each`, a run of them at a time.
    fn take_each(&self, b: usize, each: impl FnMut(&[u64])) -> Result<()>;
}

impl PartPositions for Store<u64> {
    fn len(&self, b: usize) -> usize {
        Store::len(self, b)
    }

    fn take_each(&self, b: usize, each: impl FnMut(&[u64])) -> Result<()> {
        Store::take_each(self, b, each)
    }
}

/// Takes the positions of part `b` from `parts` as index entries: bases
/// 7..=40 of each position's 40-mer, read from the genome, in the top 68
/// bits, the packed position in bits `12..60`, and the soft-mask prefix
/// length `pbg` (`0..=40`) in the low 8 bits. A 40-mer of another part
/// (from a saved index that is not its genome's) is an error.
pub(crate) fn entries(
    g: &Genome,
    contigs: &[Contig],
    pack: Packing,
    masks: Option<&ContigMasks>,
    parts: &impl PartPositions,
    b: usize,
) -> Result<Vec<u128>> {
    // where a position's 40-mer starts: the reads are far apart in the
    // genome, so each would miss the cache; they are started this many
    // positions ahead
    const AHEAD: usize = 32;
    const SUF68: u128 = (1u128 << 68) - 1;
    // where each contig starts among the genome's packed bases
    let first: Vec<u64> = contigs.iter().map(|c| g.packed_start(c.seq as usize) + c.start).collect();
    let at = |p: u64| first[pack.ctg(p) as usize] + pack.start(p) - if pack.rc(p) { KMER - TMER } else { 0 };
    let mut out = Vec::with_capacity(parts.len(b));
    // 40-mers of another part: none from the scan
    let mut stray = false;
    if let Some(m) = masks {
        parts.take_each(b, |posts| {
            for (i, &p) in posts.iter().enumerate() {
                if let Some(&q) = posts.get(i + AHEAD) {
                    let x = at(q);
                    prefetch(g.packed_word(x));
                    prefetch(g.packed_word(x + KMER - 1));
                    m.prefetch(pack.ctg(q) as usize, pack.start(q));
                }
                let k = g.kmer40_at(at(p));
                let k = if pack.rc(p) { rc40(k) } else { k };
                // FastGA 1.5's setup_thread_with_masks evaluates pbg at `bost`
                // (the syncmer start `pack.start(p)`) before `if (inv) bost += TMER`.
                let pbg = m.pbg(pack.ctg(p) as usize, pack.start(p));
                stray |= (k >> 68) as usize != b;
                out.push((k & SUF68) << 60 | (p as u128) << 12 | pbg as u128);
            }
        })?;
    } else {
        parts.take_each(b, |posts| {
            for (i, &p) in posts.iter().enumerate() {
                if let Some(&q) = posts.get(i + AHEAD) {
                    let x = at(q);
                    prefetch(g.packed_word(x));
                    prefetch(g.packed_word(x + KMER - 1));
                }
                let k = g.kmer40_at(at(p));
                let k = if pack.rc(p) { rc40(k) } else { k };
                stray |= (k >> 68) as usize != b;
                out.push((k & SUF68) << 60 | (p as u128) << 12);
            }
        })?;
    }
    if stray {
        return Err(crate::Error::invalid(format!("index part {b}: a position whose 40-mer belongs to another part")));
    }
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
#[inline]
fn smer_val<const V15: bool>(hi: usize, lo8: usize) -> u32 {
    if V15 {
        ((TMAP[hi] << 8) | TMAP[lo8]).min((TMAP[RC4[lo8] as usize] << 8) | TMAP[RC4[hi] as usize])
    } else {
        (HASH[hi] * 251 + HASH[lo8]).min(HASH[RC4[hi] as usize] * 251 + HASH[RC4[lo8] as usize])
    }
}

pub(crate) fn scan_contig_with<const V15: bool>(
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
        let v = smer_val::<V15>(hi, lo8);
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
fn scan_contig_ref<const V15: bool>(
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
        let v = smer_val::<V15>(hi, lo8);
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

/// The index of one part (`0..PARTS`): its entries (40-mer suffix, position
/// and soft-mask length, as one number), sorted, and where each 40-mer's
/// entries start.
pub(crate) struct Table<'a> {
    part: usize,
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
        (self.part as u128) << 68 | (self.keys[self.start[i] as usize] >> 60)
    }

    /// The first 8 bases (16 bits) of the `i`th 40-mer, for FastGA's thread
    /// prefix division in `self_adaptamer_merge`.
    #[inline]
    pub fn prefix8(&self, i: usize) -> usize {
        (self.part << 4) | ((self.keys[self.start[i] as usize] >> 124) as usize)
    }

    /// The entry of the `i`th 40-mer's first position: bases 7..=40 in the
    /// top 68 bits, so two entries in the same part compare as their 40-mers
    /// do, unless equal.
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

/// The bases two entries' 40-mers (from the same part, so sharing their
/// first 6 bases) share from their start (40 if equal).
#[inline]
pub(crate) fn lcp_entries(x: u128, y: u128) -> u32 {
    6 + ((x ^ y) | META).leading_zeros() / 2
}

/// The bits of an entry in a part that hold bases `7..=len` of its 40-mer
/// (`len` in `7..=40`; the first 6 bases are fixed by the part).
#[inline]
pub(crate) fn first_bases(len: u32) -> u128 {
    debug_assert!((7..=KMER as u32).contains(&len));
    !0u128 << (140 - 2 * len)
}

/// An entry's position.
#[inline]
pub(crate) fn post(entry: u128) -> u64 {
    ((entry >> 12) & 0xffff_ffff_ffff) as u64
}

/// An entry's soft-mask prefix length (`pbg`, 0..=40).
#[inline]
pub(crate) fn mask_len(entry: u128) -> u32 {
    (entry & 0xff) as u32
}

/// Counts as GIXmake reports them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct IndexCounts {
    /// Distinct 40-mers kept in the index (in FastGA 1.5, all sampled
    /// distinct 40-mers; in FastGA 1.2, those seen fewer than `freq` times).
    pub kmers_kept: u64,
    /// Distinct 40-mers dropped while building the index (0 in FastGA 1.5).
    pub kmers_dropped: u64,
    /// Positions of every 40-mer, kept or dropped.
    pub positions: u64,
    /// Positions of the dropped 40-mers (0 in FastGA 1.5).
    pub positions_dropped: u64,
    /// GIXmake 1.5's `ktot` denominator (`seqtot - 39 * ncontig`, after
    /// `short_GDB_fix`), for its `-v` `Sampled:` percentage.
    pub(crate) ktot: i64,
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

/// Computes GIXmake 1.5's `ktot` (`gdb->seqtot - (KMER - 1) * gdb->ncontig`
/// after `short_GDB_fix` pads genomes with fewer than `threads` contigs).
pub(crate) fn gixmake_ktot(contigs: &[Contig], threads: usize) -> i64 {
    let mut seqtot: i64 = contigs.iter().map(|c| c.len as i64).sum();
    let mut ncontig = contigs.len() as i64;
    let nth = threads as i64;
    if ncontig > 0 && ncontig < nth {
        seqtot += (nth - ncontig) * KMER as i64;
        ncontig = nth;
    }
    seqtot - (KMER as i64 - 1) * ncontig
}

impl IndexCounts {
    /// GIXmake 1.5.1's `Sampled:` line.
    pub(crate) fn fastga_lines_v15(&self) -> String {
        let pct = if self.ktot != 0 {
            (100.0 * self.positions as f64) / self.ktot as f64
        } else {
            0.0
        };
        format!("  Sampled:   {:11} ({:5.1}%) kmers/positions\n", self.positions, pct)
    }
}

/// Sorts one part's entries and builds its lookup [`Table`]. In FastGA 1.2
/// mode, 40-mers seen `freq` or more times are dropped in place; in FastGA
/// 1.5 mode, all 40-mers are kept (`GIXmake` has no `-f`).
pub(crate) fn table<'a>(
    part: usize,
    keys: &'a mut [u128],
    freq: u32,
    ver: FastgaVersion,
    n: &mut IndexCounts,
) -> Table<'a> {
    keys.sort_unstable();
    n.positions += keys.len() as u64;
    let drop_at = match ver {
        FastgaVersion::V1_2 => freq as usize,
        FastgaVersion::V1_5 => usize::MAX,
    };
    let mut start = vec![0u32];
    let (mut i, mut w) = (0, 0);
    while i < keys.len() {
        let k = keys[i] >> 60;
        let mut j = i + 1;
        while j < keys.len() && keys[j] >> 60 == k {
            j += 1;
        }
        let c = j - i;
        if c >= drop_at {
            n.kmers_dropped += 1;
            n.positions_dropped += c as u64;
        } else {
            n.kmers_kept += 1;
            if w != i {
                keys.copy_within(i..j, w);
            }
            w += c;
            start.push(w as u32);
        }
        i = j;
    }
    Table { part, keys: &keys[..w], start }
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
        assert_eq!(&TMAP[..4], &[0xff, 0xd4, 0xf5, 0xfd]);
        assert_eq!(TMAP[255], 0xfe);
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
        for ver in [FastgaVersion::V1_2, FastgaVersion::V1_5] {
            // one scan of each contig
            let mut want = Vec::new();
            for (ci, ct) in c.iter().enumerate() {
                let w = g.words(ct.seq as usize);
                let codes = (ct.start..ct.start + ct.len).map(|q| ((w[(q / 32) as usize] >> (62 - 2 * (q % 32))) & 3) as u8);
                let push = |j, f, r| {
                    if let Some(b) = f {
                        want.push((b, p.post(ci as u32, j, false)));
                    }
                    if let Some(b) = r {
                        want.push((b, p.post(ci as u32, j, true)));
                    }
                };
                if ver == FastgaVersion::V1_5 {
                    scan_contig_with::<true>(ct.len, 0, codes, push);
                } else {
                    scan_contig_with::<false>(ct.len, 0, codes, push);
                }
            }
            want.sort_unstable();
            // stretches of any size, and the parts in memory or spilled
            for (stretch, limit) in [(64, 1 << 30), (100, 4096), (640, 1 << 30), (STRETCH, 0)] {
                let parts = Store::new("test", PARTS, limit, &std::env::temp_dir());
                scan_index_in(&g, &c, p, 3, ver, &parts, stretch).unwrap();
                let mut got = Vec::new();
                for b in 0..PARTS {
                    for k in entries(&g, &c, p, None, &parts, b).unwrap() {
                        let po = post(k);
                        let ct = &c[p.ctg(po) as usize];
                        let full = (b as u128) << 68 | (k >> 60);
                        let exp = if p.rc(po) {
                            rc40(g.kmer40_at(g.packed_start(ct.seq as usize) + ct.start + p.start(po) - (KMER - TMER)))
                        } else {
                            g.kmer40_at(g.packed_start(ct.seq as usize) + ct.start + p.start(po))
                        };
                        assert_eq!(full, exp);
                        got.push((b as u16, po));
                    }
                }
                got.sort_unstable();
                assert_eq!(got, want, "{ver:?} stretch {stretch}");
                assert_eq!(parts.spilled() > 0, limit < 1 << 20, "stretch {stretch}");
            }
            assert!(want.len() > 1500, "{} entries", want.len());
        }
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
                scan_contig_with::<false>(len, lo, codes[lo as usize..].iter().copied(), |j, f, r| a.push((j, f, r)));
                scan_contig_ref::<false>(len, lo, codes[lo as usize..].iter().copied(), |j, f, r| b.push((j, f, r)));
                assert_eq!(a, b, "v1.2 len {len} lo {lo}");

                let (mut a15, mut b15) = (Vec::new(), Vec::new());
                scan_contig_with::<true>(len, lo, codes[lo as usize..].iter().copied(), |j, f, r| a15.push((j, f, r)));
                scan_contig_ref::<true>(len, lo, codes[lo as usize..].iter().copied(), |j, f, r| b15.push((j, f, r)));
                assert_eq!(a15, b15, "v1.5 len {len} lo {lo}");
            }
        }
    }
}
