//! Records in buckets (index positions by part, seeds by contigs): in
//! memory up to a limit, and beyond it in temp files, as FastGA keeps its
//! index and seeds on disk. Threads add records at once, in blocks
//! ([`Block`]) encoded as they are made; blocks past the limit are written
//! by the thread that made them, to one of [`FILES`] files by bucket (the
//! kernel takes writes to one file one at a time, and threads waiting on
//! one file spent more time than they wrote).
//!
//! A block is kept encoded in memory as in the file: index positions as
//! the differences between them, about two bytes each where the scan made
//! them in order, rather than six; seeds as their 16 bytes.
//!
//! Small blocks past the limit (the scan's, some 2 kB) wait in memory with
//! the others of their bucket until there are [`Store`]'s `chunk` bytes of
//! them, and go to the file together, one after another, so that a bucket
//! is read back in a few large reads: written and read one at a time, the
//! bats' scan spent 40 to 46 s of its threads' time in the kernel, and 18
//! to 21 s so.

use std::fs::{File, OpenOptions};
use std::marker::PhantomData;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use crate::{Error, Result};

/// The temp files of a store: a bucket's blocks go to file `bucket % FILES`.
const FILES: usize = 64;

/// What a store holds, and how a block of them is encoded.
pub(crate) trait Record: Copy + Send + Default {
    /// Appends `x`, the record after `last` in its block (the default
    /// value for the first), to `out`.
    fn encode(x: Self, last: Self, out: &mut Vec<u8>);
    /// The record after `last` in a block, from `b` at `*i`, moving `*i`
    /// past it.
    fn decode(b: &[u8], i: &mut usize, last: Self) -> Self;

    /// Appends the `n` records of a block's bytes `b` to `out`.
    fn decode_block(b: &[u8], n: usize, out: &mut Vec<Self>) {
        out.reserve(n);
        let (mut i, mut last) = (0, Self::default());
        for _ in 0..n {
            last = Self::decode(b, &mut i, last);
            out.push(last);
        }
        debug_assert_eq!(i, b.len());
    }
}

/// A seed ([`super::chain::Placed`]): its 16 bytes.
impl Record for u128 {
    #[inline]
    fn encode(x: u128, _: u128, out: &mut Vec<u8>) {
        out.extend_from_slice(&x.to_le_bytes());
    }
    #[inline]
    fn decode(b: &[u8], i: &mut usize, _: u128) -> u128 {
        let x = u128::from_le_bytes(b[*i..*i + 16].try_into().expect("16 bytes"));
        *i += 16;
        x
    }

    /// The bytes as they are (a copy, where the loop of
    /// [`Record::decode`]s does not become one).
    fn decode_block(b: &[u8], n: usize, out: &mut Vec<u128>) {
        debug_assert_eq!(b.len(), 16 * n);
        out.extend(b.as_chunks::<16>().0.iter().map(|&c| u128::from_le_bytes(c)));
    }
}

/// A position in a genome ([`super::index::Packing`]): its difference from
/// the one before, zigzag-encoded (so a smaller position costs no more than
/// a larger one), in 7-bit groups, low first, with the top bit set on all
/// but the last.
impl Record for u64 {
    #[inline]
    fn encode(x: u64, last: u64, out: &mut Vec<u8>) {
        let d = x.wrapping_sub(last) as i64;
        let mut z = ((d << 1) ^ (d >> 63)) as u64;
        while z >= 0x80 {
            out.push(z as u8 | 0x80);
            z >>= 7;
        }
        out.push(z as u8);
    }
    #[inline]
    fn decode(b: &[u8], i: &mut usize, last: u64) -> u64 {
        let (mut z, mut shift) = (0u64, 0);
        loop {
            let byte = b[*i];
            *i += 1;
            z |= ((byte & 0x7f) as u64) << shift;
            if byte < 0x80 {
                break;
            }
            shift += 7;
        }
        let d = (z >> 1) as i64 ^ -((z & 1) as i64);
        last.wrapping_add(d as u64)
    }
}

/// Records on their way to a store, encoded as they are added.
pub(crate) struct Block<R> {
    bytes: Vec<u8>,
    n: usize,
    last: R,
}

impl<R: Record> Block<R> {
    /// An empty block with room for `bytes` bytes.
    pub(crate) fn with_capacity(bytes: usize) -> Block<R> {
        Block { bytes: Vec::with_capacity(bytes), n: 0, last: R::default() }
    }

    /// Adds a record.
    #[inline]
    pub(crate) fn push(&mut self, x: R) {
        R::encode(x, self.last, &mut self.bytes);
        self.last = x;
        self.n += 1;
    }

    /// The number of records.
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.n
    }

    fn clear(&mut self) {
        self.bytes.clear();
        self.n = 0;
        self.last = R::default();
    }
}

/// A bucket's blocks in memory: their bytes and records.
type InMemory = Vec<(Vec<u8>, usize)>;

/// A bucket's blocks waiting to be written: their bytes one after
/// another, and the bytes and records of each.
#[derive(Default)]
struct Waiting {
    bytes: Vec<u8>,
    blocks: Vec<(usize, usize)>,
}

/// Blocks of a bucket's file read at once, at most this many bytes (unless
/// one block is bigger).
const READ: usize = 1 << 20;

pub(crate) struct Store<R> {
    /// each bucket's blocks in memory
    mem: Vec<Mutex<InMemory>>,
    /// each bucket's blocks in its file: (offset, bytes, records)
    blocks: Vec<Mutex<Vec<(u64, usize, usize)>>>,
    /// each bucket's blocks past the limit, waiting to be written
    waiting: Vec<Mutex<Waiting>>,
    /// bytes of a bucket's blocks written at once: a block this big is
    /// written by itself
    chunk: usize,
    /// the files, made when first needed, and the bytes of each reserved
    /// so far
    files: Vec<(OnceLock<std::result::Result<File, String>>, AtomicU64)>,
    /// bytes in memory, and how many may be
    held: AtomicUsize,
    limit: usize,
    dir: PathBuf,
    /// what the records are, for messages
    what: &'static str,
    /// records written to the file
    spilled: AtomicU64,
    _records: PhantomData<R>,
}

impl<R: Record> Store<R> {
    /// A store of `buckets` buckets of `what` holding at most `limit` bytes
    /// in memory, the rest in temp files in `dir`.
    pub(crate) fn new(what: &'static str, buckets: usize, limit: u64, dir: &Path) -> Store<R> {
        Store {
            mem: (0..buckets).map(|_| Mutex::new(Vec::new())).collect(),
            blocks: (0..buckets).map(|_| Mutex::new(Vec::new())).collect(),
            waiting: (0..buckets).map(|_| Mutex::default()).collect(),
            // what waits is outside the limit: at most half of it
            chunk: (limit as usize / buckets.max(1) / 2).clamp(4 << 10, 256 << 10),
            files: (0..FILES).map(|_| (OnceLock::new(), AtomicU64::new(0))).collect(),
            held: AtomicUsize::new(0),
            limit: limit as usize,
            dir: dir.to_path_buf(),
            what,
            spilled: AtomicU64::new(0),
            _records: PhantomData,
        }
    }

    /// Records written to the temp files.
    pub(crate) fn spilled(&self) -> u64 {
        self.spilled.load(Ordering::Relaxed)
    }

    /// Bytes written to the temp files.
    pub(crate) fn spilled_bytes(&self) -> u64 {
        self.files.iter().map(|f| f.1.load(Ordering::Relaxed)).sum()
    }

    /// Adds block `blk` to bucket `b`: kept if there is room, else written
    /// to its temp file (with others of the bucket, if it is small). The
    /// block is left empty, for more records.
    pub(crate) fn put(&self, b: usize, blk: &mut Block<R>) -> Result<()> {
        let (n, len) = (blk.n, blk.bytes.len());
        if n == 0 {
            return Ok(());
        }
        if self.held.fetch_add(len, Ordering::Relaxed) + len <= self.limit {
            // a copy of just its size: the block keeps its room
            self.mem[b].lock().unwrap().push((blk.bytes.clone(), n));
        } else {
            self.held.fetch_sub(len, Ordering::Relaxed);
            let mut w = self.waiting[b].lock().unwrap();
            if w.blocks.is_empty() && len >= self.chunk {
                drop(w);
                self.write(b, &blk.bytes, &[(len, n)])?;
            } else {
                if w.blocks.is_empty() {
                    w.bytes.reserve(self.chunk + len);
                }
                w.bytes.extend_from_slice(&blk.bytes);
                w.blocks.push((len, n));
                if w.bytes.len() >= self.chunk {
                    let w = std::mem::take(&mut *w);
                    self.write(b, &w.bytes, &w.blocks)?;
                }
            }
        }
        blk.clear();
        Ok(())
    }

    /// Writes the blocks of bucket `b` still waiting, so that what the
    /// store holds in memory is within its limit again.
    pub(crate) fn flush(&self) -> Result<()> {
        for b in 0..self.waiting.len() {
            let w = std::mem::take(&mut *self.waiting[b].lock().unwrap());
            if !w.blocks.is_empty() {
                self.write(b, &w.bytes, &w.blocks)?;
            }
        }
        Ok(())
    }

    /// Writes blocks of bucket `b` (`blocks` their bytes and records, one
    /// after another in `bytes`) to its file.
    fn write(&self, b: usize, bytes: &[u8], blocks: &[(usize, usize)]) -> Result<()> {
        let file = self.file(b)?;
        let at = self.files[b % FILES].1.fetch_add(bytes.len() as u64, Ordering::Relaxed);
        file.write_all_at(bytes, at).map_err(|e| self.io(e))?;
        let (mut o, mut recs) = (at, 0);
        let mut list = self.blocks[b].lock().unwrap();
        for &(len, n) in blocks {
            list.push((o, len, n));
            o += len as u64;
            recs += n;
        }
        self.spilled.fetch_add(recs as u64, Ordering::Relaxed);
        Ok(())
    }

    /// The number of records in bucket `b`.
    pub(crate) fn len(&self, b: usize) -> usize {
        // one lock at a time: put holds `waiting` while it takes `blocks`
        let mem: usize = self.mem[b].lock().unwrap().iter().map(|c| c.1).sum();
        let filed: usize = self.blocks[b].lock().unwrap().iter().map(|x| x.2).sum();
        let waiting: usize = self.waiting[b].lock().unwrap().blocks.iter().map(|x| x.1).sum();
        mem + filed + waiting
    }

    /// Takes all of bucket `b`'s records (in no particular order).
    #[allow(dead_code)]
    pub(crate) fn take(&self, b: usize) -> Result<Vec<R>> {
        let mut v = Vec::new();
        self.take_into(b, &mut v)?;
        Ok(v)
    }

    /// Takes all of bucket `b`'s records into `v`, reusing its allocation.
    pub(crate) fn take_into(&self, b: usize, v: &mut Vec<R>) -> Result<()> {
        v.clear();
        v.reserve(self.len(b));
        self.drain(b, |bytes, n| R::decode_block(bytes, n, v))
    }

    /// Takes all of bucket `b`'s records, handing them to `each` a block
    /// at a time, and freeing each block after.
    pub(crate) fn take_each(&self, b: usize, mut each: impl FnMut(&[R])) -> Result<()> {
        let mut recs = Vec::new();
        self.drain(b, |bytes, n| {
            recs.clear();
            R::decode_block(bytes, n, &mut recs);
            each(&recs);
        })
    }

    /// Takes bucket `b`'s blocks, handing each to `each` as its bytes and
    /// records.
    pub(crate) fn drain(&self, b: usize, mut each: impl FnMut(&[u8], usize)) -> Result<()> {
        let chunks = std::mem::take(&mut *self.mem[b].lock().unwrap());
        let blocks = std::mem::take(&mut *self.blocks[b].lock().unwrap());
        let waiting = std::mem::take(&mut *self.waiting[b].lock().unwrap());
        for (bytes, n) in chunks {
            self.held.fetch_sub(bytes.len(), Ordering::Relaxed);
            each(&bytes, n);
        }
        let mut i = 0;
        for &(len, n) in &waiting.blocks {
            each(&waiting.bytes[i..i + len], n);
            i += len;
        }
        drop(waiting);
        if !blocks.is_empty() {
            let file = self.file(b)?;
            let mut buf = Vec::new();
            // runs of blocks that follow one another in the file, read at once
            let mut s = 0;
            while s < blocks.len() {
                let (start, mut end) = (blocks[s].0, blocks[s].0 + blocks[s].1 as u64);
                let mut e = s + 1;
                while e < blocks.len() && blocks[e].0 == end && (end + blocks[e].1 as u64 - start) as usize <= READ {
                    end += blocks[e].1 as u64;
                    e += 1;
                }
                buf.resize((end - start) as usize, 0);
                file.read_exact_at(&mut buf, start).map_err(|e| self.io(e))?;
                let mut i = 0;
                for &(_, len, n) in &blocks[s..e] {
                    each(&buf[i..i + len], n);
                    i += len;
                }
                s = e;
            }
        }
        Ok(())
    }

    /// Bucket `b`'s file.
    fn file(&self, b: usize) -> Result<&File> {
        self.files[b % FILES]
            .0
            .get_or_init(|| temp_file(&self.dir, self.what))
            .as_ref()
            .map_err(|e| Error::Invalid(e.clone()))
    }

    fn io(&self, e: std::io::Error) -> Error {
        Error::Io { path: self.dir.join(format!(".mmat-{} (a temp file)", self.what)), source: e }
    }
}

/// Closing the temp files frees their pages in the page cache and their
/// blocks on disk, which for tens of GB took the one thread doing it
/// seconds at the end of a run: the files are closed on several threads.
impl<R> Drop for Store<R> {
    fn drop(&mut self) {
        let files: Vec<File> = std::mem::take(&mut self.files).into_iter().filter_map(|f| f.0.into_inner()?.ok()).collect();
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(files.len());
        if threads <= 1 {
            return;
        }
        let per = files.len().div_ceil(threads);
        let mut files = files;
        std::thread::scope(|s| {
            while !files.is_empty() {
                let some: Vec<File> = files.drain(..per.min(files.len())).collect();
                s.spawn(move || drop(some));
            }
        });
    }
}

/// A new file in `dir`, already unlinked, so that it goes when it is
/// closed, however mmat ends.
fn temp_file(dir: &Path, what: &str) -> std::result::Result<File, String> {
    static N: AtomicUsize = AtomicUsize::new(0);
    let path = dir.join(format!(".mmat-{what}.{}.{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
    let f = OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)
        .map_err(|e| format!("cannot make a temp file for the {what} in {}: {e}", dir.display()))?;
    let _ = std::fs::remove_file(&path);
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Adds `xs` to bucket `b` as one block.
    fn put<R: Record>(s: &Store<R>, b: usize, xs: &[R]) {
        let mut blk = Block::with_capacity(0);
        for &x in xs {
            blk.push(x);
        }
        s.put(b, &mut blk).unwrap();
        assert_eq!(blk.len(), 0);
    }

    #[test]
    fn spills_and_gives_everything_back() {
        let dir = std::env::temp_dir();
        // room for 10 seeds in memory
        let s = Store::<u128>::new("test", 3, 10 * 16, &dir);
        for i in 0..25u128 {
            put(&s, (i % 3) as usize, &[i, i << 64 | u128::MAX >> 80]);
        }
        // the 40 past the limit wait in memory (blocks of 32 bytes, chunks
        // of 4 kB) until the store is flushed
        assert!(s.spilled() == 0 && s.held.load(Ordering::Relaxed) == 10 * 16);
        assert_eq!((0..3).map(|b| s.len(b)).sum::<usize>(), 50);
        s.flush().unwrap();
        assert!(s.spilled() == 40 && s.held.load(Ordering::Relaxed) == 10 * 16);
        for b in 0..3 {
            let mut v = s.take(b).unwrap();
            v.sort_unstable();
            let mut want: Vec<u128> =
                (0..25u128).filter(|i| i % 3 == b as u128).flat_map(|i| [i, i << 64 | u128::MAX >> 80]).collect();
            want.sort_unstable();
            assert_eq!(v, want);
        }
        assert_eq!(s.held.load(Ordering::Relaxed), 0);
        // positions of 48 bits, in any order, in memory and spilled
        let xs = vec![0, 1, (1 << 48) - 1, 0x1234_5678_9abc, 5, 5, 1 << 47, 2];
        for limit in [0, 1 << 20] {
            for flush in [false, true] {
                let s = Store::<u64>::new("test", 2, limit, &dir);
                put(&s, 1, &xs);
                put(&s, 1, &xs);
                if flush {
                    s.flush().unwrap();
                }
                assert_eq!(s.spilled(), if limit == 0 && flush { 16 } else { 0 });
                assert_eq!(s.len(1), 16);
                assert_eq!(s.take(1).unwrap(), [xs.clone(), xs.clone()].concat());
                assert!(s.take(1).unwrap().is_empty() && s.take(0).unwrap().is_empty());
            }
        }
        // blocks written together are read back together, and apart where
        // other buckets' blocks come between them in the file: chunks of
        // 4 kB, blocks of 1,000 positions in one bucket and of 1 in the other
        let s = Store::<u64>::new("test", 2, 0, &dir);
        let mut want = Vec::new();
        for i in 0..40u64 {
            let big: Vec<u64> = (0..1000).map(|j| (i << 20) | (j * 7)).collect();
            put(&s, 0, &big);
            put(&s, 1, &[i]);
            want.extend(big);
        }
        s.flush().unwrap();
        assert_eq!(s.spilled(), 40 * 1001);
        assert_eq!(s.take(0).unwrap(), want);
        assert_eq!(s.take(1).unwrap(), (0..40).collect::<Vec<u64>>());
    }

    #[test]
    fn numbers_of_every_length_round_trip() {
        // differences of 0 to 64 bits, either way, so 1 to 10 bytes each,
        // in blocks of every length from none to all of them
        let mut want = vec![0u64];
        for bits in 0..64 {
            for d in [1u64 << bits, (1u64 << bits).wrapping_sub(1), 3 << bits >> 1] {
                let last = *want.last().unwrap();
                want.push(last.wrapping_add(d));
                want.push(last.wrapping_sub(d));
            }
        }
        want.push(u64::MAX);
        want.push(0);
        for n in 0..=want.len() {
            let mut blk = Block::<u64>::with_capacity(0);
            for &x in &want[..n] {
                blk.push(x);
            }
            let mut got: Vec<u64> = Vec::new();
            u64::decode_block(&blk.bytes, blk.len(), &mut got);
            assert_eq!(got, want[..n], "{n}");
        }
    }

    #[test]
    fn positions_round_trip_in_few_bytes() {
        // seeded random gaps, as a part's positions come from the scan
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut want = Vec::new();
        let mut p = 0u64;
        for _ in 0..100_000 {
            p += rng() % 3000;
            // now and then a jump (another contig) or a step back
            match rng() % 1000 {
                0 => p += rng() % (1 << 40),
                1 => p -= p.min(rng() % 100_000),
                _ => {}
            }
            want.push(p & ((1 << 48) - 1));
        }
        let mut blk = Block::<u64>::with_capacity(0);
        for &x in &want {
            blk.push(x);
        }
        let bytes = blk.bytes.len();
        assert!(bytes < 2 * want.len() + want.len() / 50, "{bytes} bytes for {} positions", want.len());
        let mut got: Vec<u64> = Vec::new();
        u64::decode_block(&blk.bytes, blk.len(), &mut got);
        assert_eq!(got, want);
    }
}
