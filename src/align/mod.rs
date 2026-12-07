//! Genome alignment as [FastGA](https://github.com/thegenemyers/FASTGA)
//! 1.2 makes it.
//!
//! [`align`] writes FastGA's PAF, the same lines once sorted (FastGA's
//! order depends on its threads, FG-12; mmat's is FastGA's at one thread);
//! [`counts`] gives the numbers FastGA's `-v` prints. FastGA builds
//! an index of each genome on disk (GIXmake); mmat builds the same index in
//! 1,024 parts by first 5 bases, kept in memory up to a limit (`--memory`) and
//! beyond it in a temp file, and sorts and merges a part at a time:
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
//! 5. **Alignments.** Along each hit, a local alignment from every 128
//!    anti-diagonals not yet passed (FastGA's waves, with its scoring for
//!    the first genome's base composition); those of 50 bases or more with
//!    at most 0.35 differences per base are kept (FastGA's real cut-offs,
//!    not its documented 100 and 0.7).
//! 6. **Duplicates.** Of the alignments of a contig pair and strand, those
//!    with the same start or end as another, fused with another where both
//!    pass the same point on a multiple of 100 bases of A, or boxed in by
//!    another, are dropped.

mod chain;
mod contig;
mod dedup;
mod hits;
mod index;
mod paf;
mod seeds;
mod spec;
mod store;
mod wave;

use std::io::Write;
use std::ops::Range;
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::{Duration, Instant};

pub use index::IndexCounts;
pub use seeds::SeedCounts;

use crate::{Error, Genome, Result, par};
use chain::{ChainParams, Frame, Placed};
use contig::{Contig, contigs};
use index::{Packing, scan_index, table};
use seeds::SelfRaw;
use spec::Spec;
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
    /// Bytes of the index and seeds to hold in memory before the rest go
    /// to temp files; 0 for a quarter of a byte per base of the two
    /// genomes, at least 256 MB. Peak memory is about the genomes (a
    /// quarter of a byte per base), one and a half times this, and some
    /// 64 MB per thread.
    pub memory: u64,
    /// Where the temp file goes; `None` for `$TMPDIR` (`-P`).
    pub temp_dir: Option<PathBuf>,
    /// For testing: a file for a line per hit and per local alignment, as
    /// the instrumented FastGA of `bench/fastga_calls.sh` writes them.
    pub calls: Option<PathBuf>,
}

impl Default for AlignOptions {
    fn default() -> AlignOptions {
        AlignOptions { freq: 10, chain_min: 85, chain_break: 1000, threads: 0, memory: 0, temp_dir: None, calls: None }
    }
}

/// FastGA's `-v` counts for a pair of genomes, or a genome with itself.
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
    /// Alignments found along them, before duplicates are removed
    /// ("aln's").
    pub alns: u64,
    /// Alignments left once duplicates are removed ("non-redundant aln's").
    pub live: u64,
    /// The sum of their lengths on the first genome ("ave len" is this over
    /// `live`).
    pub cover: u64,
    /// Seeds that went to the temp file.
    pub seeds_spilled: u64,
    /// Index entries that went to the temp file.
    pub entries_spilled: u64,
}

impl Counts {
    /// The lines FastGA's `-v` prints for these counts.
    pub fn fastga_report(&self, opts: &AlignOptions) -> String {
        let mut seeds = self.seeds.fastga_line();
        if self.index_b.is_none() {
            seeds = seeds.replace("per genome position", "per G1 position");
        }
        format!(
            "{}{}{}  Total hits over {}bp = {}, {} aln's, {} non-redundant aln's of ave len {}\n",
            self.index_a.fastga_lines(),
            self.index_b.map(|b| b.fastga_lines()).unwrap_or_default(),
            seeds,
            opts.chain_min,
            self.hits,
            self.alns,
            self.live,
            self.cover.checked_div(self.live).unwrap_or(0)
        )
    }
}

/// One genome made ready for the index.
struct Side {
    contigs: Vec<Contig>,
    pack: Packing,
    longest: u64,
    /// the positions of its index entries, by part
    parts: Store<u64>,
}

impl Side {
    /// Scans `g` for its index, keeping `limit` bytes of it in memory.
    fn new(g: &Genome, threads: usize, limit: u64, dir: &std::path::Path) -> Result<Side> {
        let contigs = contigs(g);
        let pack = Packing::new(&contigs)
            .filter(|_| contigs.len() < 1 << 28 && contigs.iter().all(|c| c.len < 1 << 32))
            .ok_or_else(|| Error::Invalid("too many contigs (2^28), or one of 4 Gb or more".into()))?;
        let longest = contigs.iter().map(|c| c.len).max().unwrap_or(0);
        let parts = Store::new("index", index::PARTS, limit, dir);
        scan_index(g, &contigs, pack, threads, &parts)?;
        Ok(Side { contigs, pack, longest, parts })
    }

    /// The index entries of a part, unsorted.
    fn part(&self, g: &Genome, part: usize) -> Result<Vec<u128>> {
        index::entries(g, &self.contigs, self.pack, &self.parts, part)
    }
}

/// Finds FastGA's seeds and chains between genomes `a` and `b`, or within
/// `a` if `b` is `None`, and counts them.
///
/// With a genome against itself, FastGA's seed count depends on its thread
/// count (see [`SeedCounts`]); mmat reports it as FastGA would with
/// `opts.threads` threads.
pub fn counts(a: &Genome, b: Option<&Genome>, opts: &AlignOptions) -> Result<Counts> {
    run(a, b, opts, None)
}

/// Aligns genome `a` with `b`, or with itself if `b` is `None`, and writes
/// FastGA's PAF to `out`: its default lines (no CIGAR), by `a`'s contig,
/// then start, `b`'s contig and strand, and FastGA's order for the rest.
/// With no alignments it writes nothing (FastGA fails then, FG-13).
/// Returns FastGA's `-v` counts.
pub fn align(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, out: &mut dyn Write) -> Result<Counts> {
    run(a, b, opts, Some(out))
}

/// The counts, and the PAF if `paf` is given.
fn run(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, paf: Option<&mut dyn Write>) -> Result<Counts> {
    if !(1..=255).contains(&opts.freq) {
        return Err(Error::Invalid(format!("the seed frequency cutoff must be 1 to 255, not {}", opts.freq)));
    }
    let threads = par::resolve(opts.threads);
    let mut clock = Clock::new();
    let bases = a.total_len() + b.map_or(0, |b| b.total_len());
    // memory for the index and seeds: half for the index's positions while
    // the genomes are scanned, then half for seeds (the rest of the index
    // going) and half for the parts being sorted and merged, then all for
    // the seeds being chained
    let budget = if opts.memory > 0 { opts.memory } else { (bases / 4).max(256 << 20) };
    let half = budget / 2;
    let dir = opts.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
    // each genome's share of the index's half, by size
    let share = |g: &Genome| (half as u128 * g.total_len() as u128 / bases.max(1) as u128) as u64;
    let sa = Side::new(a, threads, share(a), &dir)?;
    let sb = match b {
        Some(b) => Some(Side::new(b, threads, share(b), &dir)?),
        None => None,
    };
    clock.lap("index scan");
    let other = sb.as_ref().unwrap_or(&sa);
    let frame = Frame { a_max: sa.longest, b_max: other.longest, a: sa.pack, b: other.pack };

    // seeds go to buckets by strand and by the groups of contigs they are
    // in, of each genome, so that no bucket is much more than its share
    let group_of = |contigs: &[Contig]| {
        let mut of = vec![0u32; contigs.len()];
        let groups = contig_groups(contigs, GROUPS);
        for (gi, r) in groups.iter().enumerate() {
            of[r.clone()].fill(gi as u32);
        }
        (of, groups.len())
    };
    let (group_a, na) = group_of(&sa.contigs);
    // with itself, all of a contig's pairs in one bucket, so that they go
    // through the aligner in FastGA's order (FG-08)
    let (group_b, nbg) = if sb.is_none() { (vec![0; sa.contigs.len()], 1) } else { group_of(&other.contigs) };
    let nb = na * nbg;
    let bucket = |comp: bool, s: Placed| {
        group_a[chain::a_ctg(s) as usize] as usize * nbg
            + group_b[chain::b_ctg(s) as usize] as usize
            + if comp { nb } else { 0 }
    };
    let store = Store::<Placed>::new("seeds", 2 * nb, half, &dir);
    // each thread's seeds on their way to the store, by bucket
    let pending: Vec<Mutex<Vec<Vec<Placed>>>> = (0..threads).map(|_| Mutex::new(vec![Vec::new(); 2 * nb])).collect();

    let mut n = Counts { index_b: sb.as_ref().map(|_| IndexCounts::default()), ..Default::default() };
    n.entries_spilled = sa.parts.spilled() + sb.as_ref().map_or(0, |s| s.parts.spilled());
    let mut raw = SelfRaw::new();
    // each part on one thread, as many at once as half the budget holds
    // (as index entries of 16 bytes)
    let sizes: Vec<(usize, u64)> = (0..index::PARTS)
        .map(|p| (p, 16 * (sa.parts.len(p) + sb.as_ref().map_or(0, |s| s.parts.len(p))) as u64))
        .collect();
    if clock.on {
        // how unevenly the index falls into parts: a part bigger than a
        // thread's share of the limit keeps others from running beside it
        let mut by = sizes.iter().map(|x| x.1).collect::<Vec<_>>();
        by.sort_unstable_by(|x, y| y.cmp(x));
        let over: Vec<u64> = by.iter().copied().filter(|&x| x * threads as u64 > half).collect();
        let mb = |x: u64| x as f64 / 1e6;
        eprintln!(
            "mmat: parts: limit {:.0} MB; largest {:?} MB; median {:.1} MB; {} over a thread's share, {:.0} MB of {:.0} MB",
            mb(half),
            by.iter().take(8).map(|&x| mb(x).round() as u64).collect::<Vec<_>>(),
            mb(by[by.len() / 2]),
            over.len(),
            mb(over.iter().sum()),
            mb(by.iter().sum())
        );
    }
    let mut spent = [Duration::ZERO; 3];
    par::sized(
        threads,
        sizes,
        half,
        |slot, part| {
            let mut out = Part::default();
            let t = Instant::now();
            let mut ka = sa.part(a, part)?;
            let mut kb = match (&sb, b) {
                (Some(s), Some(b)) => s.part(b, part)?,
                _ => Vec::new(),
            };
            out.spent[0] = t.elapsed();
            let t = Instant::now();
            let mut seeds = pending[slot].lock().unwrap();
            let mut failed = None;
            let ta = table(&mut ka, opts.freq, &mut out.index_a);
            let tb = sb.is_some().then(|| table(&mut kb, opts.freq, &mut out.index_b));
            out.spent[1] = t.elapsed();
            let t = Instant::now();
            let mut put = |x: u64, y: u64, len: u32| {
                let (comp, s) = frame.place(x, y, len);
                let bi = bucket(comp, s);
                seeds[bi].push(s);
                if seeds[bi].len() >= FLUSH
                    && let Err(e) = store.put(bi, std::mem::replace(&mut seeds[bi], Vec::with_capacity(FLUSH)))
                {
                    failed.get_or_insert(e);
                }
            };
            if let Some(tb) = &tb {
                seeds::merge(&ta, tb, opts.freq, &mut out.counts, &mut put);
            } else {
                let mut r = SelfRaw::new();
                seeds::merge_self(&ta, opts.freq, &mut r, &mut put);
                out.raw = Some(r);
            }
            if let Some(e) = failed {
                return Err(e);
            }
            out.spent[2] = t.elapsed();
            Ok(out)
        },
        |p: Part| {
            for (x, y) in spent.iter_mut().zip(p.spent) {
                *x += y;
            }
            n.index_a.add(&p.index_a);
            if let Some(ib) = &mut n.index_b {
                ib.add(&p.index_b);
            }
            n.seeds.add(&p.counts);
            if let Some(r) = &p.raw {
                raw.add(r);
            }
            Ok(())
        },
    )?;
    for p in pending {
        for (bi, s) in p.into_inner().unwrap().into_iter().enumerate() {
            store.put(bi, s)?;
        }
    }
    let selfish = sb.is_none();
    let a_max = sa.longest as i64;
    let b_max = other.longest as i64;
    let Side { contigs: ca, parts, .. } = sa;
    drop(parts);
    let cb = sb.map(|s| {
        drop(s.parts);
        s.contigs
    });
    clock.lap(&format!(
        "tables and merge ({} index entries spilled; thread-seconds: 40-mers {:.1}, sort {:.1}, merge {:.1})",
        n.entries_spilled,
        spent[0].as_secs_f64(),
        spent[1].as_secs_f64(),
        spent[2].as_secs_f64()
    ));
    if selfish {
        n.seeds = raw.counts(threads);
    }
    n.seeds_spilled = store.spilled();

    // the buckets, as many at once as the budget holds: the index is gone
    // by now
    let p = ChainParams { min_cover: 2 * opts.chain_min as i64, max_gap: 2 * opts.chain_break as i64 };
    let g = hits::Genomes {
        a,
        ca: &ca,
        b: b.unwrap_or(a),
        cb: cb.as_deref().unwrap_or(&ca),
        selfish,
        a_max,
        b_max,
    };
    let spec = Spec::new(hits::ave_corr(), spec::base_freq(a, &ca));
    let (rank_a, rank_b) = (hits::ranks(g.ca), hits::ranks(g.cb));
    let mut calls = match &opts.calls {
        Some(f) => Some(std::io::BufWriter::new(std::fs::File::create(f)?)),
        None => None,
    };
    let logging = calls.is_some();
    let mut events = dedup::Events::default();
    let mut found: Vec<hits::Aln> = Vec::new();
    let keep = paf.is_some();
    let sizes = (0..2 * nb).map(|bi| (bi, store.len(bi) as u64 * std::mem::size_of::<Placed>() as u64)).collect();
    par::sized(
        threads,
        sizes,
        budget,
        |_, bi| {
            let mut s = store.take(bi)?;
            s.sort_unstable();
            // the pairs in FastGA's order: A's contigs longest first, and
            // for each, B's
            let mut pairs = chain::pairs(&s);
            let key = |r: &Range<usize>| {
                let x = s[r.start];
                (rank_a[chain::a_ctg(x) as usize], rank_b[chain::b_ctg(x) as usize])
            };
            pairs.sort_by_key(key);
            let mut w = hits::Searcher::new(&g, &spec, keep, logging);
            let comp = bi >= nb;
            for r in pairs {
                let x = s[r.start];
                w.pair(chain::a_ctg(x), chain::b_ctg(x), comp, &s[r], &p);
            }
            Ok((w.hits, w.kept, w.live, w.cover, w.events, w.log, w.alns))
        },
        |(h, k, l, c, e, log, alns)| {
            found.extend(alns);
            n.hits += h;
            n.alns += k;
            n.live += l;
            n.cover += c;
            events.add(&e);
            if let (Some(f), Some(log)) = (&mut calls, log) {
                f.write_all(&log)?;
            }
            Ok(())
        },
    )?;
    if let Some(mut f) = calls {
        f.flush()?;
    }
    clock.lap(&format!(
        "chains ({} seeds spilled; duplicates: {} with the same start or end ({} FG-09), {} fused, {} boxed in, {} FG-10)",
        n.seeds_spilled, events.same, events.fg09, events.fused, events.boxed, events.fg10
    ));
    if let Some(out) = paf {
        // FastGA's order at one thread (SORT_MAP in la_sort, FastGA.c 2992):
        // A contig, start, B contig, strand, then the order written, which
        // within a pair (no two share the first four) is the order its
        // alignments are left in; a stable sort keeps that
        found.sort_by_key(|x| (x.actg, x.abpos, x.bctg, x.comp));
        let sa = paf::Side::new(a, &ca);
        let sb = cb.as_ref().map(|cb| paf::Side::new(g.b, cb));
        let sb = sb.as_ref().unwrap_or(&sa);
        let mut buf = Vec::with_capacity(1 << 20);
        for x in &found {
            paf::line(&mut buf, &sa, sb, x);
            if buf.len() >= 1 << 20 {
                out.write_all(&buf)?;
                buf.clear();
            }
        }
        out.write_all(&buf)?;
        clock.lap(&format!("PAF ({} lines)", found.len()));
    }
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
const FLUSH: usize = 1 << 12;
/// Groups of contigs of each genome for the buckets of seeds.
const GROUPS: usize = 16;

/// The counts from one part of the merge.
#[derive(Default)]
struct Part {
    index_a: IndexCounts,
    index_b: IndexCounts,
    counts: SeedCounts,
    raw: Option<SelfRaw>,
    /// time reading the 40-mers, sorting and merging
    spent: [Duration; 3],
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contig_groups_cover_everything_once() {
        let c: Vec<Contig> = [5u64, 5, 90, 1, 1].iter().map(|&len| Contig { seq: 0, start: 0, len }).collect();
        let r = contig_groups(&c, 4);
        assert_eq!(r.first().unwrap().start, 0);
        assert_eq!(r.last().unwrap().end, 5);
        assert!(r.windows(2).all(|w| w[0].end == w[1].start));
    }
}
