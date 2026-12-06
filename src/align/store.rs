//! Seeds waiting to be chained, in buckets: in memory up to a limit, and
//! beyond it in one temp file, as FastGA keeps all of its seeds. Threads
//! add seeds at once; those past the limit are written by the thread that
//! made them.

use std::fs::{File, OpenOptions};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use super::chain::Placed;
use crate::{Error, Result};

const BYTES: usize = std::mem::size_of::<Placed>();

pub(crate) struct Store {
    /// each bucket's seeds in memory, as the threads gave them
    mem: Vec<Mutex<Vec<Vec<Placed>>>>,
    /// where each bucket's seeds in the file are: (offset, seeds)
    blocks: Vec<Mutex<Vec<(u64, usize)>>>,
    file: OnceLock<std::result::Result<File, String>>,
    /// bytes of the file reserved so far
    end: AtomicU64,
    /// seeds in memory, and how many may be
    held: AtomicUsize,
    limit: usize,
    dir: PathBuf,
    spilled: AtomicU64,
}

impl Store {
    /// A store of `buckets` buckets holding at most `limit` bytes of seeds
    /// in memory, the rest in a temp file in `dir`.
    pub(crate) fn new(buckets: usize, limit: u64, dir: &Path) -> Store {
        Store {
            mem: (0..buckets).map(|_| Mutex::new(Vec::new())).collect(),
            blocks: (0..buckets).map(|_| Mutex::new(Vec::new())).collect(),
            file: OnceLock::new(),
            end: AtomicU64::new(0),
            held: AtomicUsize::new(0),
            limit: (limit as usize / BYTES).max(1),
            dir: dir.to_path_buf(),
            spilled: AtomicU64::new(0),
        }
    }

    /// Seeds written to the temp file.
    pub(crate) fn spilled(&self) -> u64 {
        self.spilled.load(Ordering::Relaxed)
    }

    /// Adds `seeds` to bucket `b`: kept if there is room, else written to
    /// the temp file.
    pub(crate) fn put(&self, b: usize, seeds: Vec<Placed>) -> Result<()> {
        let n = seeds.len();
        if n == 0 {
            return Ok(());
        }
        if self.held.fetch_add(n, Ordering::Relaxed) + n <= self.limit {
            self.mem[b].lock().unwrap().push(seeds);
            return Ok(());
        }
        self.held.fetch_sub(n, Ordering::Relaxed);
        let file = self.file()?;
        let mut buf = Vec::with_capacity(n * BYTES);
        for x in &seeds {
            buf.extend_from_slice(&x.to_le_bytes());
        }
        let at = self.end.fetch_add(buf.len() as u64, Ordering::Relaxed);
        file.write_all_at(&buf, at).map_err(|e| self.io(e))?;
        self.blocks[b].lock().unwrap().push((at, n));
        self.spilled.fetch_add(n as u64, Ordering::Relaxed);
        Ok(())
    }

    /// Takes all of bucket `b`'s seeds (in no particular order).
    pub(crate) fn take(&self, b: usize) -> Result<Vec<Placed>> {
        let chunks = std::mem::take(&mut *self.mem[b].lock().unwrap());
        let blocks = std::mem::take(&mut *self.blocks[b].lock().unwrap());
        let n = chunks.iter().map(|c| c.len()).sum::<usize>() + blocks.iter().map(|b| b.1).sum::<usize>();
        let mut v = Vec::with_capacity(n);
        for c in chunks {
            self.held.fetch_sub(c.len(), Ordering::Relaxed);
            v.extend_from_slice(&c);
        }
        if !blocks.is_empty() {
            let file = self.file()?;
            let mut buf = Vec::new();
            for (at, n) in blocks {
                buf.resize(n * BYTES, 0);
                file.read_exact_at(&mut buf, at).map_err(|e| self.io(e))?;
                v.extend(buf.as_chunks::<BYTES>().0.iter().map(|c| Placed::from_le_bytes(*c)));
            }
        }
        Ok(v)
    }

    fn file(&self) -> Result<&File> {
        self.file
            .get_or_init(|| temp_file(&self.dir))
            .as_ref()
            .map_err(|e| Error::Invalid(e.clone()))
    }

    fn io(&self, e: std::io::Error) -> Error {
        Error::Io { path: self.dir.join(".mmat-seeds (the seeds' temp file)"), source: e }
    }
}

/// A new file in `dir`, already unlinked, so that it goes when it is
/// closed, however mmat ends.
fn temp_file(dir: &Path) -> std::result::Result<File, String> {
    let path = dir.join(format!(".mmat-seeds.{}", std::process::id()));
    let f = OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)
        .map_err(|e| format!("cannot make the seeds' temp file in {}: {e}", dir.display()))?;
    let _ = std::fs::remove_file(&path);
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spills_and_gives_everything_back() {
        let dir = std::env::temp_dir();
        // room for 10 seeds in memory
        let s = Store::new(3, 10 * BYTES as u64, &dir);
        for i in 0..25u128 {
            s.put((i % 3) as usize, vec![i, i << 64]).unwrap();
        }
        assert!(s.spilled() == 40 && s.held.load(Ordering::Relaxed) == 10);
        for b in 0..3 {
            let mut v = s.take(b).unwrap();
            v.sort_unstable();
            let mut want: Vec<u128> = (0..25u128).filter(|i| i % 3 == b as u128).flat_map(|i| [i, i << 64]).collect();
            want.sort_unstable();
            assert_eq!(v, want);
        }
        assert_eq!(s.held.load(Ordering::Relaxed), 0);
    }
}
