//! Saved genome indexes ([`Index`]): a genome packed as [`Genome`] holds it,
//! and where each of its seed words is, so that a search for a few queries
//! looks their words up rather than scanning the genome, and reads no
//! FASTA.
//!
//! # The file
//!
//! All numbers little-endian. A header of 4,096 bytes, then three sections,
//! each starting at a multiple of 4,096 bytes (zeros between), so that the
//! file can be mapped into memory and its tables used where they lie:
//!
//! | bytes   | header field                                                |
//! |---------|-------------------------------------------------------------|
//! | 0–7     | `mmat-idx`                                                  |
//! | 8–11    | format version (`u32`, 1)                                   |
//! | 12–15   | flags (`u32`): 1, positions are `u64` (else `u32`); 2, the source genome file is known |
//! | 16–19   | key bits (`u32`): 2 per letter the seed template cares for  |
//! | 20–23   | template length (`u32`), then the template (`1` where letters must match, `0` where not) in 24–55 |
//! | 56–71   | the source genome file's size and hash of its bytes (`u64`s) |
//! | 72–119  | offset and length in bytes of each section (`u64` pairs): the genome, the key offsets, the positions |
//! | 120–127 | the file's length (`u64`)                                   |
//!
//! The genome section is the packed genome (sequence names, lengths, the
//! letters two bits each, runs of other letters, lower-case stretches). The
//! key offsets are `2^key bits + 1` `u64`s: the words with key `k` are
//! positions `offsets[k]..offsets[k + 1]`, each where a word of the
//! template's length starts that has only a, c, g and t, in genome order,
//! counted in the packed genome (a sequence's letters start at a multiple
//! of 32).

use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::Path;

use super::engine::GIVEN_Q_BITS;
use super::lookup::{TEMPLATE_11_18_CODING, Word};
use super::{Placement, Prep, SearchOptions, Task, place_in, score, search_in};
use crate::mem::huge_pages;
use crate::{Error, Genome, Hit, Result, par};

/// How [`Index::build`] builds an index.
///
/// ```
/// let mut opts = mmat::IndexOptions::default();
/// opts.threads = 4;
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct IndexOptions {
    /// The task whose seed words are indexed: dc-megablast's (11 of 18
    /// letters) by default. A search whose task seeds otherwise still uses
    /// the index's genome, and scans it.
    pub task: Task,
    /// Threads; 0 for [`default_threads`](crate::default_threads).
    pub threads: usize,
}

impl Default for IndexOptions {
    fn default() -> Self {
        IndexOptions { task: Task::DcMegablast, threads: 0 }
    }
}

/// A genome made ready to be searched many times (`mmat index`): the
/// genome, packed, and where each of its seed words is.
///
/// [`Index::search`] and [`Index::place`] look up one query's words in the
/// index, in the calling thread, rather than scanning the genome for them:
/// on a 319 Mb genome, a few hundredths of a second for a 1 kb query rather
/// than seconds. [`Index::search_all`] and [`Index::place_all`] take a set
/// of queries, on many threads; with many queries (hundreds of 1 kb ones in
/// that genome) scanning finds their words sooner, and they scan the
/// index's genome. Either way the hits are what [`search`](super::search)
/// and [`place`](super::place) give on the same genome, in the same order.
///
/// [`Index::save`] writes it to a file (about 4 bytes per genome letter,
/// and a quarter for the genome); [`Index::open`] maps that file into
/// memory, so that a search reads only the parts it needs.
///
/// ```
/// use mmat::{Genome, Index, IndexOptions};
/// use mmat::search::SearchOptions;
///
/// // a genome, and a 300-letter piece of it to look for
/// let mut x = 0x2545_f491_4f6c_dd1du64;
/// let g: Vec<u8> = (0..20_000).map(|_| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x % 4) as usize] }).collect();
/// let genome = Genome::from_seqs([("chr1", &g)]);
/// let index = Index::build(&genome, &IndexOptions::default())?;
///
/// let hits = index.search(&g[5000..5300], &SearchOptions::default())?;
/// assert_eq!((hits[0].aln.target.start, hits[0].aln.target.end), (5000, 5300));
///
/// let place = index.place(&g[5000..5300], &SearchOptions::default())?;
/// assert_eq!(place.best.unwrap().aln.target.start, 5000);
/// # Ok::<(), mmat::Error>(())
/// ```
///
/// Saved and opened again:
///
/// ```no_run
/// # use mmat::{Index, IndexOptions};
/// let index = Index::build_from_file("genome.fa.gz", &IndexOptions::default())?;
/// index.save("genome.fa.gz.mmat")?;
/// // later, perhaps in another program
/// let index = Index::open("genome.fa.gz.mmat")?;
/// assert!(index.built_from("genome.fa.gz")?);
/// # Ok::<(), mmat::Error>(())
/// ```
pub struct Index {
    genome: Genome,
    /// the seed template, `1` where letters must match
    template: String,
    word: Word,
    /// the genome file it was built from: its size and hash
    source: Option<(u64, u64)>,
    table: Table,
}

impl std::fmt::Debug for Index {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Index")
            .field("sequences", &self.genome.len())
            .field("letters", &self.genome.total_len())
            .field("template", &self.template)
            .field("words", &self.table.positions().len())
            .finish_non_exhaustive()
    }
}

/// The seed template of `task`'s words, for the tasks an index serves:
/// those that seed with two hits on a diagonal (dc-megablast so far), as
/// the lookup skips a piece of the genome with no pair of hits.
fn seed_template(task: Task) -> Option<&'static str> {
    match task {
        Task::DcMegablast => Some(TEMPLATE_11_18_CODING),
        _ => None,
    }
}

/// The queries' word hits are looked up in an index when, times the
/// threads, there are at most one per this many genome letters: with more,
/// scanning the genome (on all the threads) finds them sooner. Measured on
/// a 319 Mb genome with 1 kb queries (about 0.9 million hits each): at 8
/// threads looking up was quicker for 4 queries and as quick for 16, at
/// one thread quicker for 64.
const LOOKUP_RATIO: u64 = 4;

/// At most this many hits are looked up (8 bytes each).
const MAX_LOOKUP_HITS: u64 = 1 << 26;

impl Index {
    /// Indexes `genome` (a copy of it) for `opts.task`'s seeds.
    pub fn build(genome: &Genome, opts: &IndexOptions) -> Result<Index> {
        Index::build_owned(genome.clone(), opts, None)
    }

    /// Reads a genome file and indexes it, noting the file's size and a
    /// hash of its bytes for [`Index::built_from`].
    pub fn build_from_file(path: impl AsRef<Path>, opts: &IndexOptions) -> Result<Index> {
        let path = path.as_ref();
        // the hash first: if the file changes while it is read, the index
        // is then stale rather than wrongly current
        let source = if path == Path::new("-") { None } else { Some(file_stamp(path)?) };
        Index::build_owned(Genome::open(path)?, opts, source)
    }

    fn build_owned(genome: Genome, opts: &IndexOptions, source: Option<(u64, u64)>) -> Result<Index> {
        let Some(template) = seed_template(opts.task) else {
            return Err(Error::invalid(format!(
                "an index of {}'s words is not written yet: index for dc-megablast, whose index the other tasks search by scanning its genome",
                opts.task
            )));
        };
        let word = Word::template(template);
        // each thread counts every key (4 bytes each)
        let threads = par::resolve(opts.threads).min(16);
        let table = build_table(&genome, &word, threads);
        Ok(Index { genome, template: template.to_string(), word, source, table })
    }

    /// The genome the index holds.
    pub fn genome(&self) -> &Genome {
        &self.genome
    }

    /// Whether the index was built from the genome file at `path` as it is
    /// now: the same size and the same hash of its bytes (the file is read
    /// but not parsed). False for an index built from a [`Genome`] in
    /// memory.
    pub fn built_from(&self, path: impl AsRef<Path>) -> Result<bool> {
        let path = path.as_ref();
        let Some((len, _)) = self.source else { return Ok(false) };
        let now = std::fs::metadata(path).map_err(|e| Error::io(path, e))?.len();
        Ok(now == len && Some(file_stamp(path)?) == self.source)
    }

    /// Searches the genome for one sequence, in this thread: the hits
    /// [`search`](super::search) gives for it (as query 0).
    /// `opts.threads` is not used.
    pub fn search(&self, query: &[u8], opts: &SearchOptions) -> Result<Vec<Hit>> {
        let queries = Genome::from_seqs([("query", query)]);
        let mut opts = opts.clone();
        opts.threads = 1;
        let mut out = Vec::new();
        search_in(&queries, &self.genome, Some(self), &opts, |_, hits| {
            out = hits;
            Ok(())
        })?;
        Ok(out)
    }

    /// Places one sequence in the genome, in this thread: what
    /// [`place`](super::place) gives for it. `opts.threads` is not used.
    pub fn place(&self, query: &[u8], opts: &SearchOptions) -> Result<Placement> {
        let queries = Genome::from_seqs([("query", query)]);
        let mut opts = opts.clone();
        opts.threads = 1;
        let mut out = None;
        place_in(&queries, &self.genome, Some(self), &opts, |_, pl| {
            out = Some(pl);
            Ok(())
        })?;
        Ok(out.expect("a placement for the one query"))
    }

    /// [`search`](super::search) in the index's genome, on
    /// `opts.threads` threads.
    pub fn search_all<F>(&self, queries: &Genome, opts: &SearchOptions, each: F) -> Result<()>
    where
        F: FnMut(usize, Vec<Hit>) -> Result<()>,
    {
        search_in(queries, &self.genome, Some(self), opts, each)
    }

    /// [`place`](super::place) in the index's genome, on `opts.threads`
    /// threads.
    pub fn place_all<F>(&self, queries: &Genome, opts: &SearchOptions, each: F) -> Result<()>
    where
        F: FnMut(usize, Placement) -> Result<()>,
    {
        place_in(queries, &self.genome, Some(self), opts, each)
    }

    /// Every word hit of the queries in the genome, for
    /// [`Worker::run_prelim`](super::engine::Worker::run_prelim), sorted;
    /// None if the search's seeds are not the index's, or if there are so
    /// many hits that scanning on `threads` threads finds them sooner.
    pub(crate) fn word_hits(&self, p: &Prep, threads: usize) -> Option<Vec<u64>> {
        // genome positions must fit above the query positions; a one-hit
        // task's pieces cannot be skipped for having no pair of hits
        if p.window == 0 || p.lookup.word != self.word || packed_span(&self.genome) >= 1 << (64 - GIVEN_Q_BITS) {
            return None;
        }
        self.table.prefetch(p.lookup.keys().map(|(k, _)| k), Part::Offsets);
        let offsets = self.table.offsets();
        let count = |k: u32| offsets[k as usize + 1] - offsets[k as usize];
        let n: u64 = p.lookup.keys().map(|(k, qs)| qs.len() as u64 * count(k)).sum();
        if n.saturating_mul(threads as u64) > self.genome.total_len() / LOOKUP_RATIO || n > MAX_LOOKUP_HITS {
            return None;
        }
        self.table.prefetch(p.lookup.keys().map(|(k, _)| k), Part::Positions);
        let mut hits = Vec::with_capacity(n as usize);
        let mut add = |g: u64, qs: &[u32]| hits.extend(qs.iter().map(|&q| (g << GIVEN_Q_BITS) | q as u64));
        for (k, qs) in p.lookup.keys() {
            match self.table.get(k) {
                Pos::Narrow(gs) => gs.iter().for_each(|&g| add(g as u64, qs)),
                Pos::Wide(gs) => gs.iter().for_each(|&g| add(g, qs)),
            }
        }
        hits.sort_unstable();
        Some(hits)
    }
}

// ---- building

/// Letters per piece of genome a thread indexes at once.
const BLOCK: u64 = 1 << 22;

/// The genome's words by key: the genome split among the threads in order,
/// each counting the keys of its words, then putting their positions in its
/// share of each key's.
fn build_table(genome: &Genome, word: &Word, threads: usize) -> Table {
    let wl = word.len as u64;
    let nkeys = 1usize << word.key_bits;
    // pieces of the genome, as (sequence, first and last word start + 1)
    let mut pieces = Vec::new();
    for seq in 0..genome.len() {
        let n = genome.seq_len(seq);
        let mut a = 0;
        while a + wl <= n {
            let b = (a + BLOCK).min(n + 1 - wl);
            pieces.push((seq, a, b));
            a = b;
        }
    }
    // runs of pieces with about as many letters each, in order
    let total: u64 = pieces.iter().map(|p| p.2 - p.1).sum();
    let threads = threads.clamp(1, pieces.len().max(1));
    let mut shares: Vec<&[(usize, u64, u64)]> = Vec::new();
    let (mut from, mut sum) = (0, 0);
    for (i, p) in pieces.iter().enumerate() {
        sum += p.2 - p.1;
        if sum * threads as u64 >= total * (shares.len() as u64 + 1) {
            shares.push(&pieces[from..=i]);
            from = i + 1;
        }
    }
    if from < pieces.len() {
        shares.push(&pieces[from..]);
    }
    let mut counts: Vec<Vec<u32>> = std::thread::scope(|s| {
        let running: Vec<_> = shares
            .iter()
            .map(|&share| {
                s.spawn(move || {
                    let mut c = vec![0u32; nkeys];
                    huge_pages(&c);
                    each_word(genome, word, share, |_, k| c[k as usize] += 1);
                    c
                })
            })
            .collect();
        running.into_iter().map(|t| t.join().expect("indexing panicked")).collect()
    });
    // each key's first position, and where each thread's share of it starts
    let mut offsets = vec![0u64; nkeys + 1];
    let mut n = 0u64;
    for k in 0..nkeys {
        offsets[k] = n;
        let mut within = 0u32;
        for c in counts.iter_mut() {
            let m = c[k];
            c[k] = within;
            within += m;
        }
        n += within as u64;
    }
    offsets[nkeys] = n;
    let positions = if packed_span(genome) <= u32::MAX as u64 {
        Positions::Narrow(fill(genome, word, &shares, counts, &offsets, |g| g as u32))
    } else {
        Positions::Wide(fill(genome, word, &shares, counts, &offsets, |g| g))
    };
    Table::Built { offsets, positions }
}

/// One past the last position of the packed genome.
fn packed_span(genome: &Genome) -> u64 {
    genome.len().checked_sub(1).map_or(0, |s| genome.packed_start(s) + genome.seq_len(s))
}

/// A pointer the threads of [`fill`] write through, each to its own places.
struct Out<T>(*mut T);

// SAFETY: the threads write to different elements (see `fill`)
unsafe impl<T: Send> Sync for Out<T> {}

/// The positions of the words, each thread writing its share of each key's
/// from where `starts` says.
fn fill<T: Send>(genome: &Genome, word: &Word, shares: &[&[(usize, u64, u64)]], starts: Vec<Vec<u32>>, offsets: &[u64], conv: fn(u64) -> T) -> Vec<T> {
    let n = *offsets.last().expect("offsets") as usize;
    let mut out: Vec<T> = Vec::with_capacity(n);
    // written at random
    huge_pages(out.spare_capacity_mut());
    let ptr = Out(out.as_mut_ptr());
    std::thread::scope(|s| {
        for (&share, mut next) in shares.iter().zip(starts) {
            let ptr = &ptr;
            s.spawn(move || {
                each_word(genome, word, share, |g, k| {
                    let i = offsets[k as usize] + next[k as usize] as u64;
                    next[k as usize] += 1;
                    debug_assert!(i < offsets[k as usize + 1]);
                    // SAFETY: i < n, and no other thread writes element i:
                    // this thread's share of key k's positions starts at
                    // `next[k]` and holds as many as it counted, the same
                    // words it finds here
                    unsafe { ptr.0.add(i as usize).write(conv(g)) };
                });
            });
        }
    });
    // SAFETY: all n elements were written above: the threads' shares of
    // each key's positions fill it, as they were counted
    unsafe { out.set_len(n) };
    out
}

/// Calls `f(position, key)` for each word of the genome pieces, in order:
/// each place where `word.len` letters, all a, c, g or t, start.
fn each_word(genome: &Genome, word: &Word, pieces: &[(usize, u64, u64)], mut f: impl FnMut(u64, u32)) {
    let wl = word.len as u64;
    let wmask = word.window_mask();
    let mut letters = Vec::new();
    for &(seq, a, b) in pieces {
        letters.clear();
        score::decode(genome, seq, a, b + wl - 1, &mut letters);
        let base = genome.packed_start(seq) + a;
        let (mut window, mut clean) = (0u64, 0u64);
        for (i, &c) in letters.iter().enumerate() {
            if c < 4 {
                window = ((window << 2) | c as u64) & wmask;
                clean += 1;
            } else {
                clean = 0;
                continue;
            }
            if clean >= wl {
                f(base + i as u64 + 1 - wl, word.key(window));
            }
        }
    }
}

// ---- the table, built or in a file

/// Where each word of the genome is: for key `k`, positions
/// `offsets[k]..offsets[k + 1]`.
enum Table {
    Built { offsets: Vec<u64>, positions: Positions },
    File { bytes: Bytes, offsets: Range<usize>, positions: Range<usize>, wide: bool },
}

enum Positions {
    Narrow(Vec<u32>),
    Wide(Vec<u64>),
}

/// The parts of a [`Table`] that [`Table::prefetch`] reads in.
#[derive(Clone, Copy)]
enum Part {
    Offsets,
    Positions,
}

/// Positions of words, `u32` where the genome is small enough.
#[derive(Clone, Copy)]
enum Pos<'a> {
    Narrow(&'a [u32]),
    Wide(&'a [u64]),
}

impl Pos<'_> {
    fn len(&self) -> usize {
        match self {
            Pos::Narrow(p) => p.len(),
            Pos::Wide(p) => p.len(),
        }
    }
}

impl Table {
    fn offsets(&self) -> &[u64] {
        match self {
            Table::Built { offsets, .. } => offsets,
            Table::File { bytes, offsets, .. } => cast(&bytes.get()[offsets.clone()]),
        }
    }

    fn positions(&self) -> Pos<'_> {
        match self {
            Table::Built { positions: Positions::Narrow(p), .. } => Pos::Narrow(p),
            Table::Built { positions: Positions::Wide(p), .. } => Pos::Wide(p),
            Table::File { bytes, positions, wide: false, .. } => Pos::Narrow(cast(&bytes.get()[positions.clone()])),
            Table::File { bytes, positions, wide: true, .. } => Pos::Wide(cast(&bytes.get()[positions.clone()])),
        }
    }

    /// For a file not all in memory, reads in the offsets, or the
    /// positions, of the words with `keys` (in order) many pages at once,
    /// rather than one at a time as they are used ([`map::Map::read_in`]).
    fn prefetch(&self, keys: impl Iterator<Item = u32>, part: Part) {
        #[cfg(unix)]
        if let Table::File { bytes: Bytes::Mapped(m), offsets, positions, wide } = self {
            let w = if *wide { 8 } else { 4 };
            let o = self.offsets();
            m.read_in(keys.map(|k| {
                let k = k as usize;
                match part {
                    Part::Offsets => offsets.start + 8 * k..offsets.start + 8 * (k + 2),
                    Part::Positions => positions.start + w * o[k] as usize..positions.start + w * o[k + 1] as usize,
                }
            }));
        }
        #[cfg(not(unix))]
        let _ = (keys, part);
    }

    /// The positions of the words with key `k` (none if the file says
    /// something impossible).
    fn get(&self, k: u32) -> Pos<'_> {
        let o = self.offsets();
        let r = o[k as usize] as usize..o[k as usize + 1] as usize;
        match self.positions() {
            Pos::Narrow(p) => Pos::Narrow(p.get(r).unwrap_or(&[])),
            Pos::Wide(p) => Pos::Wide(p.get(r).unwrap_or(&[])),
        }
    }
}

/// `u32` and `u64`: types any bytes are a valid value of.
trait Plain: Copy {}
impl Plain for u32 {}
impl Plain for u64 {}

/// Bytes of an index file as the numbers they hold (the file and the
/// machine are both little-endian: [`Index::open`] checks).
fn cast<T: Plain>(b: &[u8]) -> &[T] {
    let size = std::mem::size_of::<T>();
    assert!((b.as_ptr() as usize).is_multiple_of(std::mem::align_of::<T>()) && b.len().is_multiple_of(size));
    // SAFETY: aligned and a whole number of `T`s, as asserted; any bits
    // are a valid `T`; the result borrows `b`
    unsafe { std::slice::from_raw_parts(b.as_ptr().cast::<T>(), b.len() / size) }
}

/// An index file's bytes: mapped into memory where there is `mmap`, else
/// read.
enum Bytes {
    #[cfg(unix)]
    Mapped(map::Map),
    #[cfg(not(unix))]
    Read(Vec<u64>),
}

impl Bytes {
    fn load(file: &File, len: usize) -> std::io::Result<Bytes> {
        #[cfg(unix)]
        return map::Map::new(file, len).map(Bytes::Mapped);
        #[cfg(not(unix))]
        {
            // u64s, for their alignment
            let mut v = vec![0u64; len.div_ceil(8)];
            let b = &mut cast_mut(&mut v)[..len];
            (&*file).read_exact(b)?;
            Ok(Bytes::Read(v))
        }
    }

    fn get(&self) -> &[u8] {
        match self {
            #[cfg(unix)]
            Bytes::Mapped(m) => m.bytes(),
            #[cfg(not(unix))]
            Bytes::Read(v) => {
                // SAFETY: the u64s' bytes, borrowed with them
                unsafe { std::slice::from_raw_parts(v.as_ptr().cast::<u8>(), 8 * v.len()) }
            }
        }
    }
}

#[cfg(not(unix))]
fn cast_mut(v: &mut [u64]) -> &mut [u8] {
    // SAFETY: the u64s' bytes, borrowed with them; any bytes are valid u64s
    unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr().cast::<u8>(), 8 * v.len()) }
}

#[cfg(unix)]
mod map {
    use std::fs::File;
    use std::os::fd::AsRawFd;
    use std::os::unix::fs::FileExt;

    /// A file mapped into memory, read-only.
    pub(super) struct Map {
        ptr: *mut libc::c_void,
        len: usize,
        file: File,
    }

    // SAFETY: the mapping is read-only, and nothing in mmat writes to it
    unsafe impl Send for Map {}
    // SAFETY: as above
    unsafe impl Sync for Map {}

    /// Pages read in at most this many at once by one read.
    const RUN: usize = 256;

    impl Map {
        /// Maps the first `len` bytes (more than 0) of `file`.
        pub(super) fn new(file: &File, len: usize) -> std::io::Result<Map> {
            // SAFETY: a new private read-only mapping of an open file,
            // checked before use
            let ptr = unsafe { libc::mmap(std::ptr::null_mut(), len, libc::PROT_READ, libc::MAP_PRIVATE, file.as_raw_fd(), 0) };
            if ptr == libc::MAP_FAILED {
                return Err(std::io::Error::last_os_error());
            }
            Ok(Map { ptr, len, file: file.try_clone()? })
        }

        /// Reads into memory the pages holding the byte ranges `ranges` (in
        /// order) that are not there yet, on up to 32 threads. Each page
        /// read when it is first used is a wait: from Lustre, 3.7 ms a page
        /// one at a time, and 0.48 ms with 16 reads at once (0.26 ms with
        /// 64). A search's pages of a 1.4 GB index are scattered, a few
        /// thousand for a 1 kb query.
        pub(super) fn read_in(&self, ranges: impl Iterator<Item = std::ops::Range<usize>>) {
            // SAFETY: sysconf only reads a setting
            let page = (unsafe { libc::sysconf(libc::_SC_PAGESIZE) }).max(4096) as usize;
            let mut pages: Vec<usize> = Vec::new();
            for r in ranges {
                let first = (r.start / page).max(pages.last().map_or(0, |&p| p + 1));
                let end = r.end.min(self.len).div_ceil(page);
                if !r.is_empty() {
                    pages.extend(first..end);
                }
            }
            let (Some(&a), Some(&z)) = (pages.first(), pages.last()) else { return };
            let mut resident = vec![0u8; z + 1 - a];
            // SAFETY: pages a..=z lie inside the mapping, and `resident`
            // has a byte for each
            let known = unsafe { libc::mincore(self.ptr.cast::<u8>().add(a * page) as _, (z + 1 - a) * page, resident.as_mut_ptr() as _) } == 0;
            let missing: Vec<usize> = pages.into_iter().filter(|&p| !known || resident[p - a] & 1 == 0).collect();
            if missing.len() < 8 {
                return;
            }
            let threads = missing.len().div_ceil(8).min(32);
            std::thread::scope(|s| {
                for part in missing.chunks(missing.len().div_ceil(threads)) {
                    s.spawn(move || {
                        let mut buf = vec![0u8; RUN * page];
                        // runs of pages in a row, as one read each
                        let mut i = 0;
                        while i < part.len() {
                            let mut j = i + 1;
                            while j < part.len() && j - i < RUN && part[j] == part[j - 1] + 1 {
                                j += 1;
                            }
                            // only to bring the pages in: a failed read
                            // shows when the page is used
                            let _ = self.file.read_at(&mut buf[..(j - i) * page], (part[i] * page) as u64);
                            i = j;
                        }
                    });
                }
            });
        }

        pub(super) fn bytes(&self) -> &[u8] {
            // SAFETY: the mapping holds `len` readable bytes until dropped
            // (a file changed under it changes them: `Index::save` writes a
            // new file and renames it rather than writing over one)
            unsafe { std::slice::from_raw_parts(self.ptr.cast::<u8>(), self.len) }
        }
    }

    impl Drop for Map {
        fn drop(&mut self) {
            // SAFETY: the mapping made in `new`, unmapped once
            unsafe {
                libc::munmap(self.ptr, self.len);
            }
        }
    }
}

// ---- the file

const MAGIC: &[u8; 8] = b"mmat-idx";
const VERSION: u32 = 1;
/// The header's length, and the alignment of each section.
const ALIGN: u64 = 4096;
const WIDE: u32 = 1;
const HAS_SOURCE: u32 = 2;

impl Index {
    /// Writes the index to `path` (by convention the genome file's name
    /// with `.mmat` added). It is written beside it under another name and
    /// then renamed, so a search that has the old file open is not
    /// disturbed.
    pub fn save(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let name = path.file_name().map_or("index".into(), |n| n.to_string_lossy());
        let tmp = path.with_file_name(format!(".{name}.{}.tmp", std::process::id()));
        self.write(&tmp).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            Error::io(path, e)
        })?;
        std::fs::rename(&tmp, path).map_err(|e| Error::io(path, e))
    }

    fn write(&self, path: &Path) -> std::io::Result<()> {
        let mut w = BufWriter::with_capacity(1 << 22, File::create(path)?);
        let mut at = 0u64;
        let pad = |w: &mut BufWriter<File>, at: &mut u64| {
            let to = at.next_multiple_of(ALIGN);
            let r = w.write_all(&vec![0u8; (to - *at) as usize]);
            *at = to;
            r
        };
        w.write_all(&[0u8; ALIGN as usize])?;
        at += ALIGN;
        let genome = at..at + self.genome.write_to(&mut w)?;
        at = genome.end;
        pad(&mut w, &mut at)?;
        let offsets = at..at + write_all(&mut w, self.table.offsets(), u64::to_le_bytes)?;
        at = offsets.end;
        pad(&mut w, &mut at)?;
        let (positions, wide) = match self.table.positions() {
            Pos::Narrow(p) => (at..at + write_all(&mut w, p, u32::to_le_bytes)?, false),
            Pos::Wide(p) => (at..at + write_all(&mut w, p, u64::to_le_bytes)?, true),
        };
        at = positions.end;
        pad(&mut w, &mut at)?;
        let mut h = vec![0u8; 128];
        h[0..8].copy_from_slice(MAGIC);
        let flags = if wide { WIDE } else { 0 } | if self.source.is_some() { HAS_SOURCE } else { 0 };
        let (src_len, src_hash) = self.source.unwrap_or((0, 0));
        for (i, x) in [VERSION, flags, self.word.key_bits, self.template.len() as u32].into_iter().enumerate() {
            h[8 + 4 * i..12 + 4 * i].copy_from_slice(&x.to_le_bytes());
        }
        h[24..24 + self.template.len()].copy_from_slice(self.template.as_bytes());
        let nums = [src_len, src_hash, genome.start, genome.end - genome.start, offsets.start, offsets.end - offsets.start];
        let nums = nums.into_iter().chain([positions.start, positions.end - positions.start, at]);
        for (i, x) in nums.enumerate() {
            h[56 + 8 * i..64 + 8 * i].copy_from_slice(&x.to_le_bytes());
        }
        let mut f = w.into_inner().map_err(|e| e.into_error())?;
        f.seek(SeekFrom::Start(0))?;
        f.write_all(&h)?;
        Ok(())
    }

    /// Opens an index file that [`Index::save`] wrote, mapping it into
    /// memory: the genome is read from it, and the words' places are read
    /// where a search needs them. The file must not be changed while the
    /// index is open.
    pub fn open(path: impl AsRef<Path>) -> Result<Index> {
        let path = path.as_ref();
        let bad = |msg: String| Error::format(format!("index {}", path.display()), msg);
        if cfg!(target_endian = "big") {
            return Err(Error::invalid("mmat reads index files on little-endian machines only"));
        }
        let file = File::open(path).map_err(|e| Error::io(path, e))?;
        let len = file.metadata().map_err(|e| Error::io(path, e))?.len();
        let mut head = [0u8; 128];
        if len < ALIGN || (&file).read_exact(&mut head).is_err() || &head[0..8] != MAGIC {
            return Err(bad("not an mmat index".into()));
        }
        let u32_at = |i: usize| u32::from_le_bytes(head[i..i + 4].try_into().expect("4 bytes"));
        let u64_at = |i: usize| u64::from_le_bytes(head[i..i + 8].try_into().expect("8 bytes"));
        if u32_at(8) != VERSION {
            return Err(bad(format!(
                "made by another version of mmat (index format {}; this mmat reads {VERSION}): build it again with mmat index",
                u32_at(8)
            )));
        }
        let (flags, key_bits, tlen) = (u32_at(12), u32_at(16), u32_at(20) as usize);
        if u64_at(120) != len {
            return Err(bad(format!("{len} bytes long rather than {}: cut short? Build it again with mmat index", u64_at(120))));
        }
        let template = std::str::from_utf8(head.get(24..24 + tlen).unwrap_or(&[])).ok().filter(|t| {
            !t.is_empty() && t.len() <= 32 && t.bytes().all(|b| b == b'0' || b == b'1')
        });
        let Some(template) = template else { return Err(bad("its seed template is not one".into())) };
        let word = Word::template(template);
        if word.key_bits != key_bits || key_bits > 30 {
            return Err(bad("its seed template is not one".into()));
        }
        let section = |i: usize, each: u64| {
            let (off, n) = (u64_at(i), u64_at(i + 8));
            (off.is_multiple_of(ALIGN) && n.is_multiple_of(each) && off.checked_add(n).is_some_and(|e| e <= len))
                .then(|| off as usize..(off + n) as usize)
                .ok_or_else(|| bad("a section is out of place".into()))
        };
        let wide = flags & WIDE != 0;
        let (genome, offsets, positions) = (section(72, 8)?, section(88, 8)?, section(104, if wide { 8 } else { 4 })?);
        let bytes = Bytes::load(&file, len as usize).map_err(|e| Error::io(path, e))?;
        #[cfg(unix)]
        let Bytes::Mapped(m) = &bytes;
        #[cfg(unix)]
        m.read_in(std::iter::once(genome.clone()));
        let g = Genome::read_from(&bytes.get()[genome]).map_err(bad)?;
        let source = (flags & HAS_SOURCE != 0).then(|| (u64_at(56), u64_at(64)));
        let table = Table::File { bytes, offsets, positions, wide };
        let n = table.positions().len() as u64;
        let o = table.offsets();
        if o.len() != (1 << key_bits) + 1 || o[0] != 0 || o[o.len() - 1] != n {
            return Err(bad("its key offsets do not fit its positions".into()));
        }
        Ok(Index { genome: g, template: template.to_string(), word, source, table })
    }
}

/// Writes numbers as little-endian bytes; returns how many bytes.
fn write_all<T: Copy, const N: usize>(w: &mut impl Write, xs: &[T], le: fn(T) -> [u8; N]) -> std::io::Result<u64> {
    let mut buf = Vec::with_capacity(N << 14);
    for c in xs.chunks(1 << 14) {
        buf.clear();
        for &x in c {
            buf.extend_from_slice(&le(x));
        }
        w.write_all(&buf)?;
    }
    Ok((N * xs.len()) as u64)
}

/// A file's size and a hash of its bytes (xxHash64's rounds, four lanes of
/// 8 bytes): to tell whether an index was built from it as it is now.
fn file_stamp(path: &Path) -> Result<(u64, u64)> {
    const P1: u64 = 0x9E37_79B1_85EB_CA87;
    const P2: u64 = 0xC2B2_AE3D_27D4_EB4F;
    const P3: u64 = 0x1656_67B1_9E37_79F9;
    let round = |acc: u64, x: u64| acc.wrapping_add(x.wrapping_mul(P2)).rotate_left(31).wrapping_mul(P1);
    let io = |e| Error::io(path, e);
    let mut f = File::open(path).map_err(io)?;
    let mut buf = vec![0u8; 1 << 22];
    let mut lanes = [P1.wrapping_add(P2), P2, 0, P1.wrapping_neg()];
    let mut len = 0u64;
    loop {
        // a full buffer each time but the last
        let mut n = 0;
        while n < buf.len() {
            match f.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(io(e)),
            }
        }
        len += n as u64;
        let (blocks, rest) = buf[..n].as_chunks::<32>();
        for b in blocks {
            for (i, lane) in lanes.iter_mut().enumerate() {
                *lane = round(*lane, u64::from_le_bytes(b[8 * i..8 * i + 8].try_into().expect("8 bytes")));
            }
        }
        if n < buf.len() {
            let mut h = lanes.iter().enumerate().fold(len, |h, (i, &l)| (h ^ round(0, l)).rotate_left(27 + i as u32).wrapping_mul(P1));
            for &b in rest {
                h = (h ^ (b as u64).wrapping_mul(P3)).rotate_left(11).wrapping_mul(P1);
            }
            h ^= h >> 33;
            h = h.wrapping_mul(P2);
            h ^= h >> 29;
            return Ok((len, h));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::tests::Rng;
    use crate::search::{place, search};

    fn random(rng: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
    }

    /// A copy with about one change in `every` letters.
    fn mutate(rng: &mut Rng, s: &[u8], every: u64) -> Vec<u8> {
        let mut out = Vec::new();
        for &b in s {
            match rng.below(every) {
                0 => out.push(b"ACGT"[rng.below(4) as usize]),
                1 => {}
                2 => {
                    out.push(b);
                    out.push(b"ACGT"[rng.below(4) as usize]);
                }
                _ => out.push(b),
            }
        }
        out
    }

    /// A genome of several sequences (one with Ns, one shorter than a word,
    /// one past a BLAST chunk) holding mutated copies of the queries on
    /// both strands, and repeats.
    fn genome_and_queries(rng: &mut Rng) -> (Genome, Genome) {
        let qs: Vec<Vec<u8>> = (0..6).map(|i| random(rng, 200 + 300 * i)).collect();
        let rep = random(rng, 300);
        let mut seqs: Vec<(String, Vec<u8>)> = Vec::new();
        for (i, n) in [60_000usize, 17, 5_100_000, 300_000].into_iter().enumerate() {
            let mut s = random(rng, n);
            if n > 1000 {
                for (j, q) in qs.iter().enumerate() {
                    let mut c = mutate(rng, q, 12 + 3 * j as u64);
                    if (i + j) % 2 == 1 {
                        c = c.iter().rev().map(|&b| b"TGCA"[b"ACGT".iter().position(|&x| x == b).unwrap()]).collect();
                    }
                    let at = rng.below((n - c.len()) as u64) as usize;
                    s[at..at + c.len()].copy_from_slice(&c);
                }
                for _ in 0..20 {
                    let c = mutate(rng, &rep, 10);
                    let at = rng.below((n - c.len()) as u64) as usize;
                    s[at..at + c.len()].copy_from_slice(&c);
                }
            }
            if i == 0 {
                s[1000..1100].fill(b'N');
                s[30_000..30_005].copy_from_slice(b"RYKMn");
            }
            if n == 5_100_000 {
                // a copy across the BLAST chunks' overlap
                let q = &qs[2];
                s[4_999_800..4_999_800 + q.len()].copy_from_slice(q);
            }
            seqs.push((format!("chr{i}"), s));
        }
        let mut queries: Vec<(String, Vec<u8>)> = qs.into_iter().enumerate().map(|(i, q)| (format!("q{i}"), q)).collect();
        queries.push(("rep".into(), rep));
        (Genome::from_seqs(seqs), Genome::from_seqs(queries))
    }

    fn all_hits(f: impl FnOnce(&mut dyn FnMut(usize, Vec<Hit>) -> Result<()>) -> Result<()>) -> Vec<(usize, Vec<Hit>)> {
        let mut out = Vec::new();
        f(&mut |qi, hits| {
            out.push((qi, hits));
            Ok(())
        })
        .unwrap();
        out
    }

    fn key(h: &Hit) -> String {
        format!("{:?} {} {:e}", h.aln, h.score, h.evalue)
    }

    /// With the index, the same hits and placements as without, whether
    /// the words are looked up or scanned for, built or opened from a file.
    #[test]
    fn same_hits_with_and_without_the_index() {
        let mut rng = Rng::new(11);
        let (genome, queries) = genome_and_queries(&mut rng);
        let built = Index::build(&genome, &IndexOptions { threads: 3, ..Default::default() }).unwrap();
        let dir = std::env::temp_dir().join(format!("mmat-index-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("g.mmat");
        built.save(&file).unwrap();
        let opened = Index::open(&file).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(!opened.built_from(file.as_path()).unwrap_or(false));
        let mut opts = SearchOptions { threads: 2, evalue: 1e-5, ..Default::default() };
        let want = all_hits(|each| search(&queries, &genome, &opts, each));
        assert!(want.iter().filter(|(_, h)| !h.is_empty()).count() >= 6, "the queries are found");
        let mut places = Vec::new();
        place(&queries, &genome, &opts, |_, pl| {
            places.push(format!("{:?} {:?} {}", pl.best.as_ref().map(key), pl.next.as_ref().map(key), pl.places));
            Ok(())
        })
        .unwrap();
        for ix in [&built, &opened] {
            // looked up (few hits), and scanned for (no hits are few enough)
            assert!(ix.word_hits(&Prep::new(&queries, &genome, &opts).unwrap(), 2).is_some());
            let got = all_hits(|each| ix.search_all(&queries, &opts, each));
            assert_eq!(got.len(), want.len());
            for (a, b) in got.iter().zip(&want) {
                assert_eq!(a.1.iter().map(key).collect::<Vec<_>>(), b.1.iter().map(key).collect::<Vec<_>>(), "query {}", a.0);
            }
            for qi in 0..queries.len() {
                let mut q = Vec::new();
                queries.letters(qi, 0, queries.seq_len(qi), &mut q);
                let one: Vec<String> = ix.search(&q, &opts).unwrap().iter().map(key).collect();
                let mut alone = Vec::new();
                search(&Genome::from_seqs([("query", &q)]), &genome, &opts, |_, h| {
                    alone = h.iter().map(key).collect();
                    Ok(())
                })
                .unwrap();
                assert_eq!(one, alone, "query {qi} alone");
                let show = |pl: &Placement| format!("{:?} {:?} {}", pl.best.as_ref().map(key), pl.next.as_ref().map(key), pl.places);
                let mut alone = String::new();
                place(&Genome::from_seqs([("query", &q)]), &genome, &opts, |_, pl| {
                    alone = show(&pl);
                    Ok(())
                })
                .unwrap();
                assert_eq!(show(&ix.place(&q, &opts).unwrap()), alone, "query {qi} placed alone");
            }
            let mut i = 0;
            ix.place_all(&queries, &opts, |qi, pl| {
                assert_eq!(qi, i);
                assert_eq!(format!("{:?} {:?} {}", pl.best.as_ref().map(key), pl.next.as_ref().map(key), pl.places), places[qi]);
                i += 1;
                Ok(())
            })
            .unwrap();
        }
        // the genome read back from the file, scanned
        opts.threads = 3;
        let got = all_hits(|each| search(&queries, opened.genome(), &opts, each));
        assert_eq!(got.iter().map(|x| x.1.iter().map(key).collect::<Vec<_>>()).collect::<Vec<_>>(), want.iter().map(|x| x.1.iter().map(key).collect::<Vec<_>>()).collect::<Vec<_>>());
    }

    #[test]
    fn the_table_holds_every_word_once_in_order() {
        let g = Genome::from_seqs([("a", "ACGTACGTACGTACGTACGTAC"), ("b", "ACGTACGTACGTACGTACNTACGTACGTACGTACGTACGTAC"), ("c", "ACG")]);
        for threads in [1, 4] {
            let ix = Index::build(&g, &IndexOptions { threads, ..Default::default() }).unwrap();
            let mut all: Vec<(u32, u64)> = Vec::new();
            let o = ix.table.offsets();
            for k in 0..o.len() - 1 {
                let Pos::Narrow(p) = ix.table.get(k as u32) else { panic!("narrow") };
                assert!(p.is_sorted());
                all.extend(p.iter().map(|&x| (k as u32, x as u64)));
            }
            all.sort_by_key(|x| x.1);
            // a: 22 letters, 5 words; b starts at 32: 18 letters before the
            // N (1 word), then 23 (6 words); c: none
            let starts: Vec<u64> = all.iter().map(|x| x.1).collect();
            assert_eq!(starts, [0, 1, 2, 3, 4, 32, 51, 52, 53, 54, 55, 56]);
        }
    }

    #[test]
    fn a_file_that_is_not_an_index_is_refused() {
        let dir = std::env::temp_dir().join(format!("mmat-index-bad-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("x.mmat");
        std::fs::write(&file, b">chr1\nACGT\n").unwrap();
        let e = Index::open(&file).unwrap_err().to_string();
        assert!(e.contains("not an mmat index"), "{e}");
        let g = Genome::from_seqs([("a", "ACGTACGTACGTACGTACGTAC")]);
        Index::build(&g, &IndexOptions::default()).unwrap().save(&file).unwrap();
        let bytes = std::fs::read(&file).unwrap();
        std::fs::write(&file, &bytes[..bytes.len() - 4096]).unwrap();
        let e = Index::open(&file).unwrap_err().to_string();
        assert!(e.contains("cut short"), "{e}");
        let mut b = bytes.clone();
        b[8] = 9;
        std::fs::write(&file, &b).unwrap();
        let e = Index::open(&file).unwrap_err().to_string();
        assert!(e.contains("another version"), "{e}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_changed_genome_file_makes_the_index_stale() {
        let dir = std::env::temp_dir().join(format!("mmat-index-stale-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("g.fa");
        std::fs::write(&fa, b">chr1\nACGTACGTACGTACGTACGTACGGT\n").unwrap();
        let ix = Index::build_from_file(&fa, &IndexOptions::default()).unwrap();
        assert!(ix.built_from(&fa).unwrap());
        ix.save(dir.join("g.fa.mmat")).unwrap();
        let ix = Index::open(dir.join("g.fa.mmat")).unwrap();
        assert!(ix.built_from(&fa).unwrap());
        // the same length, one letter changed
        std::fs::write(&fa, b">chr1\nACGTACGTACGTACGTACGTACGGA\n").unwrap();
        assert!(!ix.built_from(&fa).unwrap());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
