//! Records in buckets (index positions by part, seeds by contigs): in
//! memory up to a limit, and beyond it in one temp file, as FastGA keeps
//! its index and seeds on disk. Threads add records at once; those past
//! the limit are written by the thread that made them.

use std::fs::{File, OpenOptions};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use crate::{Error, Result};

/// What a store holds, and how it is written to the temp file.
pub(crate) trait Record: Copy + Send {
    /// bytes in the file
    const BYTES: usize;
    fn write(self, out: &mut Vec<u8>);
    fn read(b: &[u8]) -> Self;
}

/// A seed ([`super::chain::Placed`]).
impl Record for u128 {
    const BYTES: usize = 16;
    fn write(self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.to_le_bytes());
    }
    fn read(b: &[u8]) -> u128 {
        u128::from_le_bytes(b.try_into().expect("16 bytes"))
    }
}

/// A position in a genome ([`super::index::Packing`]), of 48 bits.
impl Record for u64 {
    const BYTES: usize = 6;
    fn write(self, out: &mut Vec<u8>) {
        debug_assert!(self < 1 << 48);
        out.extend_from_slice(&self.to_le_bytes()[..6]);
    }
    fn read(b: &[u8]) -> u64 {
        let mut x = [0u8; 8];
        x[..6].copy_from_slice(b);
        u64::from_le_bytes(x)
    }
}

pub(crate) struct Store<R> {
    /// each bucket's records in memory, as the threads gave them
    mem: Vec<Mutex<Vec<Vec<R>>>>,
    /// where each bucket's records in the file are: (offset, records)
    blocks: Vec<Mutex<Vec<(u64, usize)>>>,
    file: OnceLock<std::result::Result<File, String>>,
    /// bytes of the file reserved so far
    end: AtomicU64,
    /// records in memory, and how many may be
    held: AtomicUsize,
    limit: usize,
    dir: PathBuf,
    /// what the records are, for messages
    what: &'static str,
    spilled: AtomicU64,
}

impl<R: Record> Store<R> {
    /// A store of `buckets` buckets of `what` holding at most `limit` bytes
    /// in memory, the rest in a temp file in `dir`.
    pub(crate) fn new(what: &'static str, buckets: usize, limit: u64, dir: &Path) -> Store<R> {
        Store {
            mem: (0..buckets).map(|_| Mutex::new(Vec::new())).collect(),
            blocks: (0..buckets).map(|_| Mutex::new(Vec::new())).collect(),
            file: OnceLock::new(),
            end: AtomicU64::new(0),
            held: AtomicUsize::new(0),
            limit: (limit as usize / std::mem::size_of::<R>()).max(1),
            dir: dir.to_path_buf(),
            what,
            spilled: AtomicU64::new(0),
        }
    }

    /// Records written to the temp file.
    pub(crate) fn spilled(&self) -> u64 {
        self.spilled.load(Ordering::Relaxed)
    }

    /// Adds `recs` to bucket `b`: kept if there is room, else written to
    /// the temp file.
    pub(crate) fn put(&self, b: usize, recs: Vec<R>) -> Result<()> {
        let n = recs.len();
        if n == 0 {
            return Ok(());
        }
        if self.held.fetch_add(n, Ordering::Relaxed) + n <= self.limit {
            self.mem[b].lock().unwrap().push(recs);
            return Ok(());
        }
        self.held.fetch_sub(n, Ordering::Relaxed);
        let file = self.file()?;
        let mut buf = Vec::with_capacity(n * R::BYTES);
        for &x in &recs {
            x.write(&mut buf);
        }
        let at = self.end.fetch_add(buf.len() as u64, Ordering::Relaxed);
        file.write_all_at(&buf, at).map_err(|e| self.io(e))?;
        self.blocks[b].lock().unwrap().push((at, n));
        self.spilled.fetch_add(n as u64, Ordering::Relaxed);
        Ok(())
    }

    /// The number of records in bucket `b`.
    pub(crate) fn len(&self, b: usize) -> usize {
        self.mem[b].lock().unwrap().iter().map(|c| c.len()).sum::<usize>()
            + self.blocks[b].lock().unwrap().iter().map(|x| x.1).sum::<usize>()
    }

    /// Takes all of bucket `b`'s records (in no particular order).
    pub(crate) fn take(&self, b: usize) -> Result<Vec<R>> {
        let mut v = Vec::with_capacity(self.len(b));
        self.take_each(b, |x| v.extend_from_slice(x))?;
        Ok(v)
    }

    /// Takes all of bucket `b`'s records, handing them to `each` a piece
    /// at a time, and freeing each piece after.
    pub(crate) fn take_each(&self, b: usize, mut each: impl FnMut(&[R])) -> Result<()> {
        let chunks = std::mem::take(&mut *self.mem[b].lock().unwrap());
        let blocks = std::mem::take(&mut *self.blocks[b].lock().unwrap());
        for c in chunks {
            self.held.fetch_sub(c.len(), Ordering::Relaxed);
            each(&c);
        }
        if !blocks.is_empty() {
            let file = self.file()?;
            let (mut buf, mut recs) = (Vec::new(), Vec::new());
            for (at, n) in blocks {
                buf.resize(n * R::BYTES, 0);
                file.read_exact_at(&mut buf, at).map_err(|e| self.io(e))?;
                recs.clear();
                recs.extend(buf.chunks_exact(R::BYTES).map(R::read));
                each(&recs);
            }
        }
        Ok(())
    }

    fn file(&self) -> Result<&File> {
        self.file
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

    #[test]
    fn spills_and_gives_everything_back() {
        let dir = std::env::temp_dir();
        // room for 10 records in memory
        let s = Store::<u128>::new("test", 3, 10 * 16, &dir);
        for i in 0..25u128 {
            s.put((i % 3) as usize, vec![i, i << 64 | u128::MAX >> 80]).unwrap();
        }
        assert!(s.spilled() == 40 && s.held.load(Ordering::Relaxed) == 10);
        for b in 0..3 {
            let mut v = s.take(b).unwrap();
            v.sort_unstable();
            let mut want: Vec<u128> =
                (0..25u128).filter(|i| i % 3 == b as u128).flat_map(|i| [i, i << 64 | u128::MAX >> 80]).collect();
            want.sort_unstable();
            assert_eq!(v, want);
        }
        assert_eq!(s.held.load(Ordering::Relaxed), 0);
        // positions of 48 bits in 6 bytes
        let s = Store::<u64>::new("test", 2, 8, &dir);
        let xs = vec![0, 1, (1 << 48) - 1, 0x1234_5678_9abc];
        s.put(1, xs.clone()).unwrap();
        s.put(1, xs.clone()).unwrap();
        assert_eq!(s.spilled(), 8);
        assert_eq!(s.take(1).unwrap(), [xs.clone(), xs].concat());
    }
}
