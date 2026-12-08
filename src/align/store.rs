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

use std::fs::{File, OpenOptions};
use std::marker::PhantomData;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use crate::{Error, Result};

/// The temp files of a store: a bucket's blocks go to file `bucket % FILES`.
const FILES: usize = 16;

/// What a store holds, and how a block of them is encoded.
pub(crate) trait Record: Copy + Send + Default {
    /// Appends `x`, the record after `last` in its block (the default
    /// value for the first), to `out`.
    fn encode(x: Self, last: Self, out: &mut Vec<u8>);
    /// The record after `last` in a block, from `b` at `*i`, moving `*i`
    /// past it.
    fn decode(b: &[u8], i: &mut usize, last: Self) -> Self;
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

/// Appends the `n` records of a block's bytes `b` to `out`.
fn decode_block<R: Record>(b: &[u8], n: usize, out: &mut Vec<R>) {
    out.reserve(n);
    let (mut i, mut last) = (0, R::default());
    for _ in 0..n {
        last = R::decode(b, &mut i, last);
        out.push(last);
    }
    debug_assert_eq!(i, b.len());
}

/// A bucket's blocks in memory: their bytes and records.
type InMemory = Vec<(Vec<u8>, usize)>;

pub(crate) struct Store<R> {
    /// each bucket's blocks in memory
    mem: Vec<Mutex<InMemory>>,
    /// each bucket's blocks in its file: (offset, bytes, records)
    blocks: Vec<Mutex<Vec<(u64, usize, usize)>>>,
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
    /// to its temp file. The block is left empty, for more records.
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
            let file = self.file(b)?;
            let at = self.files[b % FILES].1.fetch_add(len as u64, Ordering::Relaxed);
            file.write_all_at(&blk.bytes, at).map_err(|e| self.io(e))?;
            self.blocks[b].lock().unwrap().push((at, len, n));
            self.spilled.fetch_add(n as u64, Ordering::Relaxed);
        }
        blk.clear();
        Ok(())
    }

    /// The number of records in bucket `b`.
    pub(crate) fn len(&self, b: usize) -> usize {
        self.mem[b].lock().unwrap().iter().map(|c| c.1).sum::<usize>()
            + self.blocks[b].lock().unwrap().iter().map(|x| x.2).sum::<usize>()
    }

    /// Takes all of bucket `b`'s records (in no particular order).
    pub(crate) fn take(&self, b: usize) -> Result<Vec<R>> {
        let mut v = Vec::with_capacity(self.len(b));
        self.drain(b, |bytes, n| decode_block(bytes, n, &mut v))?;
        Ok(v)
    }

    /// Takes all of bucket `b`'s records, handing them to `each` a block
    /// at a time, and freeing each block after.
    pub(crate) fn take_each(&self, b: usize, mut each: impl FnMut(&[R])) -> Result<()> {
        let mut recs = Vec::new();
        self.drain(b, |bytes, n| {
            recs.clear();
            decode_block(bytes, n, &mut recs);
            each(&recs);
        })
    }

    /// Takes bucket `b`'s blocks, handing each to `each` as its bytes and
    /// records.
    fn drain(&self, b: usize, mut each: impl FnMut(&[u8], usize)) -> Result<()> {
        let chunks = std::mem::take(&mut *self.mem[b].lock().unwrap());
        let blocks = std::mem::take(&mut *self.blocks[b].lock().unwrap());
        for (bytes, n) in chunks {
            self.held.fetch_sub(bytes.len(), Ordering::Relaxed);
            each(&bytes, n);
        }
        if !blocks.is_empty() {
            let file = self.file(b)?;
            let mut buf = Vec::new();
            for (at, len, n) in blocks {
                buf.resize(len, 0);
                file.read_exact_at(&mut buf, at).map_err(|e| self.io(e))?;
                each(&buf, n);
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
            let s = Store::<u64>::new("test", 2, limit, &dir);
            put(&s, 1, &xs);
            put(&s, 1, &xs);
            assert_eq!(s.spilled(), if limit == 0 { 16 } else { 0 });
            assert_eq!(s.len(1), 16);
            assert_eq!(s.take(1).unwrap(), [xs.clone(), xs.clone()].concat());
            assert!(s.take(1).unwrap().is_empty() && s.take(0).unwrap().is_empty());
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
        decode_block(&blk.bytes, blk.len(), &mut got);
        assert_eq!(got, want);
    }
}
