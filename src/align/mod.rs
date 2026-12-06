//! Genome alignment as [FastGA](https://github.com/thegenemyers/FASTGA)
//! 1.2 makes it.
//!
//! Under construction: so far its seeds and chains (stage 2), which
//! [`counts`] reports with the numbers FastGA's `-v` prints. FastGA builds
//! an index of each genome on disk (GIXmake); mmat builds the same index
//! in memory, a part at a time:
//!
//! 1. **Contigs.** Each sequence is split at every N; other letters that
//!    are not a, c, g or t count as a.
//! 2. **Index.** The 40-mers that start at a (12,8) closed syncmer, on
//!    each strand, sorted; those seen `freq` (`-f`, 10) or more times are
//!    dropped.
//! 3. **Adaptive seeds.** Each forward 40-mer of the first genome takes the
//!    longest prefix it shares with the second genome's 40-mers (at least
//!    12 bases); if that prefix is seen fewer than `freq` times, every pair
//!    of positions is a seed.
//! 4. **Chains.** Seeds are put in bands of 64 diagonals and chained along
//!    each pair of neighbouring bands, a chain ending where the next seed
//!    starts 1,000 bases (`-s`) past it; a chain covering 85 bases (`-c`)
//!    is a hit, where FastGA then looks for an alignment.

mod chain;
mod contig;
mod index;
mod seeds;
mod store;

use std::ops::Range;
use std::path::PathBuf;
use std::time::{Duration, Instant};

pub use index::IndexCounts;
pub use seeds::SeedCounts;

use crate::{Error, Genome, Result, par};
use chain::{ChainParams, Frame, Placed};
use contig::{Contig, contigs};
use index::{Packing, Syncmers, table};
use seeds::SelfRaw;
use store::Store;

/// Settings for aligning two genomes. Each is the FastGA option named.
#[derive(Clone, Debug)]
pub struct AlignOptions {
    /// Drop 40-mers seen this many times or more in a genome, and seeds
    /// whose match is seen this many times or more (`-f`, 1 to 255).
    pub freq: u32,
    /// A chain of seeds must cover this many bases of both genomes (`-c`).
    pub chain_min: u32,
    /// A seed this many bases past a chain starts a new chain (`-s`).
    pub chain_break: u32,
    /// Threads; 0 for [`default_threads`](crate::default_threads) (`-T`).
    pub threads: usize,
    /// Bytes of seeds to hold in memory before the rest go to a temp file;
    /// 0 for a quarter of a byte per base of the two genomes, at least
    /// 256 MB.
    pub seed_memory: u64,
    /// Where the temp file goes; `None` for `$TMPDIR` (`-P`).
    pub temp_dir: Option<PathBuf>,
}

impl Default for AlignOptions {
    fn default() -> AlignOptions {
        AlignOptions { freq: 10, chain_min: 85, chain_break: 1000, threads: 0, seed_memory: 0, temp_dir: None }
    }
}

/// FastGA's `-v` counts for a pair of genomes, or a genome with itself, up
/// to its chains.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// The first genome's index.
    pub index_a: IndexCounts,
    /// The second genome's index (none for a genome with itself).
    pub index_b: Option<IndexCounts>,
    /// The seeds.
    pub seeds: SeedCounts,
    /// Chains covering `chain_min` bases ("Total hits over 85bp").
    pub hits: u64,
    /// Seeds that went to the temp file.
    pub seeds_spilled: u64,
}

impl Counts {
    /// The lines FastGA's `-v` prints for these counts.
    pub fn fastga_report(&self, opts: &AlignOptions) -> String {
        let mut seeds = self.seeds.fastga_line();
        if self.index_b.is_none() {
            seeds = seeds.replace("per genome position", "per G1 position");
        }
        format!(
            "{}{}{}  Total hits over {}bp = {}\n",
            self.index_a.fastga_lines(),
            self.index_b.map(|b| b.fastga_lines()).unwrap_or_default(),
            seeds,
            opts.chain_min,
            self.hits
        )
    }
}

/// One genome made ready for the index.
struct Side<'a> {
    g: &'a Genome,
    contigs: Vec<Contig>,
    pack: Packing,
    syncmers: Syncmers,
    longest: u64,
}

impl<'a> Side<'a> {
    fn new(g: &'a Genome, threads: usize) -> Result<Side<'a>> {
        let contigs = contigs(g);
        let pack = Packing::new(&contigs)
            .filter(|_| contigs.len() < 1 << 28 && contigs.iter().all(|c| c.len < 1 << 32))
            .ok_or_else(|| Error::Invalid("too many contigs (2^28), or one of 4 Gb or more".into()))?;
        let syncmers = Syncmers::find(g, &contigs, threads)?;
        let longest = contigs.iter().map(|c| c.len).max().unwrap_or(0);
        Ok(Side { g, contigs, pack, syncmers, longest })
    }

    /// Fills `arena` with the index entries starting with `bytes`, and
    /// gives where each part starts.
    fn entries(&self, bytes: Range<usize>, threads: usize, arena: &mut Vec<u128>) -> Result<Vec<usize>> {
        self.syncmers.entries(self.g, &self.contigs, self.pack, bytes, threads, arena)
    }
}

/// Finds FastGA's seeds and chains between genomes `a` and `b`, or within
/// `a` if `b` is `None`, and counts them.
///
/// With a genome against itself, FastGA's seed count depends on its thread
/// count (see [`SeedCounts`]); mmat reports it as FastGA would with
/// `opts.threads` threads.
pub fn counts(a: &Genome, b: Option<&Genome>, opts: &AlignOptions) -> Result<Counts> {
    if !(1..=255).contains(&opts.freq) {
        return Err(Error::Invalid(format!("the seed frequency cutoff must be 1 to 255, not {}", opts.freq)));
    }
    let threads = par::resolve(opts.threads);
    let mut clock = Clock::new();
    let sa = Side::new(a, threads)?;
    let sb = match b {
        Some(b) => Some(Side::new(b, threads)?),
        None => None,
    };
    clock.lap("syncmers");
    let (mut t_entries, mut t_merge) = (Duration::ZERO, Duration::ZERO);
    let other = sb.as_ref().unwrap_or(&sa);
    let frame = Frame { a_max: sa.longest, b_max: other.longest, a: sa.pack, b: other.pack };

    // seeds go to buckets by strand and by stretch of the first genome
    let groups = contig_groups(&sa.contigs, 32);
    let nb = groups.len();
    let mut group_of = vec![0u32; sa.contigs.len()];
    for (gi, r) in groups.iter().enumerate() {
        group_of[r.clone()].fill(gi as u32);
    }
    let bases = a.total_len() + b.map_or(0, |b| b.total_len());
    let limit = if opts.seed_memory > 0 { opts.seed_memory } else { (bases / 4).max(256 << 20) };
    let dir = opts.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
    let store = Store::new(2 * nb, limit, &dir);

    let mut n = Counts { index_b: sb.as_ref().map(|_| IndexCounts::default()), ..Default::default() };
    let mut raw = SelfRaw::new();
    let groups = byte_groups(&sa.syncmers.per_byte, sb.as_ref().map(|s| &s.syncmers.per_byte));
    let n_groups = groups.len();
    // one arena per genome, the size of its largest group
    let most = |s: &Side| groups.iter().map(|g| s.syncmers.entries_in(g.clone())).max().unwrap_or(0);
    let mut arena_a = Vec::with_capacity(most(&sa));
    let mut arena_b = Vec::with_capacity(sb.as_ref().map_or(0, most));
    for bytes in groups {
        let t = Instant::now();
        let bounds_a = sa.entries(bytes.clone(), threads, &mut arena_a)?;
        let bounds_b = match &sb {
            Some(s) => s.entries(bytes.clone(), threads, &mut arena_b)?,
            None => vec![0; bytes.len() + 1],
        };
        t_entries += t.elapsed();
        let t = Instant::now();
        let parts = split(&mut arena_a, &bounds_a).into_iter().zip(split(&mut arena_b, &bounds_b));
        par::ordered(
            threads,
            parts,
            || (),
            |_, (ka, kb)| {
                let mut out = Part::default();
                let mut seeds: Vec<Vec<Placed>> = vec![Vec::new(); 2 * nb];
                let mut failed = None;
                let ta = table(ka, opts.freq, &mut out.index_a);
                let mut put = |x: u64, y: u64, len: u32| {
                    let (comp, s) = frame.place(x, y, len);
                    let bi = group_of[chain::a_ctg(s) as usize] as usize + if comp { nb } else { 0 };
                    seeds[bi].push(s);
                    if seeds[bi].len() >= FLUSH
                        && let Err(e) = store.put(bi, std::mem::replace(&mut seeds[bi], Vec::with_capacity(FLUSH)))
                    {
                        failed.get_or_insert(e);
                    }
                };
                if sb.is_some() {
                    let tb = table(kb, opts.freq, &mut out.index_b);
                    seeds::merge(&ta, &tb, opts.freq, &mut out.counts, &mut put);
                } else {
                    let mut r = SelfRaw::new();
                    seeds::merge_self(&ta, opts.freq, &mut r, &mut put);
                    out.raw = Some(r);
                }
                if let Some(e) = failed {
                    return Err(e);
                }
                for (bi, s) in seeds.into_iter().enumerate() {
                    store.put(bi, s)?;
                }
                Ok(out)
            },
            |p: Part| {
                n.index_a.add(&p.index_a);
                if let Some(ib) = &mut n.index_b {
                    ib.add(&p.index_b);
                }
                n.seeds.add(&p.counts);
                if let Some(r) = &p.raw {
                    raw.add(r);
                }
                Ok(true)
            },
        )?;
        t_merge += t.elapsed();
    }
    drop((arena_a, arena_b));
    clock.note(&format!("entries ({n_groups} groups)"), t_entries);
    clock.note("tables and merge", t_merge);
    clock.lap("index and seeds");
    if sb.is_none() {
        n.seeds = raw.counts(threads);
    }
    n.seeds_spilled = store.spilled();

    // one bucket a thread at a time, so that only those are in memory
    let p = ChainParams { min_cover: 2 * opts.chain_min as i64, max_gap: 2 * opts.chain_break as i64 };
    par::ordered_window(
        threads,
        1,
        (0..2 * nb).map(|bi| store.take(bi)),
        || (),
        |_, s| {
            let mut s = s?;
            s.sort_unstable();
            Ok(chain::count_hits(&s, &p))
        },
        |h| {
            n.hits += h;
            Ok(true)
        },
    )?;
    clock.lap(&format!("chains ({} seeds spilled)", n.seeds_spilled));
    Ok(n)
}

/// Phase times on stderr, if `MMAT_TIMES` is set: for benchmarks.
struct Clock {
    on: bool,
    last: Instant,
}

impl Clock {
    fn new() -> Clock {
        Clock { on: std::env::var_os("MMAT_TIMES").is_some(), last: Instant::now() }
    }

    fn lap(&mut self, what: &str) {
        let d = self.last.elapsed();
        self.note(what, d);
        self.last = Instant::now();
    }

    fn note(&self, what: &str, d: Duration) {
        if self.on {
            // the peak resident memory so far
            let peak = std::fs::read_to_string("/proc/self/status")
                .ok()
                .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).map(|l| l[6..].trim().to_string()))
                .unwrap_or_default();
            eprintln!("mmat: {what}: {:.1} s (peak {peak})", d.as_secs_f64());
        }
    }
}

/// A thread hands its seeds of a bucket to the store this many at a time.
const FLUSH: usize = 1 << 16;

/// `arena` cut at `bounds` (from 0 to its length).
fn split<'a>(arena: &'a mut [u128], bounds: &[usize]) -> Vec<&'a mut [u128]> {
    let mut out = Vec::with_capacity(bounds.len().saturating_sub(1));
    let mut rest = arena;
    for w in bounds.windows(2) {
        let (head, tail) = std::mem::take(&mut rest).split_at_mut(w[1] - w[0]);
        out.push(head);
        rest = tail;
    }
    out
}

/// The counts from one part of the merge.
#[derive(Default)]
struct Part {
    index_a: IndexCounts,
    index_b: IndexCounts,
    counts: SeedCounts,
    raw: Option<SelfRaw>,
}

/// Up to `n` runs of contigs of about equal length.
fn contig_groups(contigs: &[Contig], n: usize) -> Vec<Range<usize>> {
    let total: u64 = contigs.iter().map(|c| c.len).sum();
    let mut out = Vec::new();
    let (mut from, mut size) = (0, 0);
    for (i, c) in contigs.iter().enumerate() {
        size += c.len;
        if size * n as u64 >= total.max(1) {
            out.push(from..i + 1);
            (from, size) = (i + 1, 0);
        }
    }
    if from < contigs.len() || out.is_empty() {
        out.push(from..contigs.len());
    }
    out
}

/// Runs of first 4-mers whose index entries (both genomes) are built
/// together: about a 48th of all entries, or 16 million, whichever is
/// more.
fn byte_groups(a: &[u64; 256], b: Option<&[u64; 256]>) -> Vec<Range<usize>> {
    let per: Vec<u64> = (0..256).map(|i| a[i] + b.map_or(0, |b| b[i])).collect();
    let total: u64 = per.iter().sum();
    let budget = (total / 48).max(16 << 20);
    let mut out = Vec::new();
    let (mut from, mut size) = (0, 0);
    for (i, &n) in per.iter().enumerate() {
        if size > 0 && size + n > budget {
            out.push(from..i);
            (from, size) = (i, 0);
        }
        size += n;
    }
    out.push(from..256);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn groups_cover_everything_once() {
        let mut per = [1u64; 256];
        per[0] = 40 << 20;
        let g = byte_groups(&per, None);
        assert_eq!(g[0], 0..1);
        assert_eq!(g.last().unwrap().end, 256);
        assert!(g.windows(2).all(|w| w[0].end == w[1].start));
        let c: Vec<Contig> = [5u64, 5, 90, 1, 1].iter().map(|&len| Contig { seq: 0, start: 0, len }).collect();
        let r = contig_groups(&c, 4);
        assert_eq!(r.first().unwrap().start, 0);
        assert_eq!(r.last().unwrap().end, 5);
        assert!(r.windows(2).all(|w| w[0].end == w[1].start));
    }
}
