//! Saved indexes ([`AlignOptions::index_dir`](super::AlignOptions::index_dir)):
//! a genome's index positions, part by part, in the order of their 40-mers,
//! so that a later run with the same genome skips the index scan and the
//! sort.
//!
//! What a saved index holds depends on the genome's bases, its contigs
//! (where its N runs are) and the FastGA release (which syncmers), and on
//! nothing else. Masks set each entry's `pbg` as the entries are made from
//! the positions, and FastGA 1.2's `-f` drops 40-mers after the sort, so one
//! file serves any masks and any `-f`. It is named after a hash of what it
//! depends on, `HASH.v15.mmai` (or `.v12.mmai`), and its header repeats the
//! hash. A run writes it to a temp file beside it, and renames it once every
//! part is in.
//!
//! The layout, little-endian: [`MAGIC`]; the format version, the FastGA
//! release (15 or 12) and the bytes a position takes (u32 each); the hash,
//! the number of contigs and their bases (u64 each); `PARTS + 1` offsets
//! (u64), part `p`'s positions being numbers `off[p]..off[p + 1]`; then the
//! positions, in each part in the order of (40-mer, position).
//!
//! A position read back must lie in its contig with its 40-mer, the 40-mer
//! must belong to its part (`index::entries`), and a part's must come in
//! order (`Side::part`). A file that fails any of these, or whose header
//! does not match its genome, is refused, never used.

use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

use super::FastgaVersion;
use super::contig::Contig;
use super::index::{KMER, PARTS, Packing, PartPositions, TMER};
use crate::{Error, Genome, Result};

/// The first bytes of a saved index.
pub(crate) const MAGIC: [u8; 8] = *b"MMATAIX\0";
/// The layout's version: a change of layout, or of what a position means,
/// changes it, and files of another version are refused.
const FORMAT: u32 = 1;
/// The header's bytes before the offsets.
const HEAD: u64 = 8 + 3 * 4 + 3 * 8;
/// Positions read at a time.
const CHUNK: usize = 1 << 18;

/// A saved index that a run read or wrote ([`AlignOptions::index_dir`](super::AlignOptions::index_dir)).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct IndexFile {
    /// Whose: 0 for the first genome, 1 for the second.
    pub genome: usize,
    /// The file.
    pub path: PathBuf,
    /// Whether the run read it (rather than wrote it).
    pub read: bool,
    /// Its size in bytes.
    pub bytes: u64,
}

/// A 64-bit hash that stays the same across Rust releases and machines
/// (std's `DefaultHasher` may not), for naming saved indexes. Two lanes,
/// each word mixed in by a multiplication, and a final avalanche.
struct Hash64(u64, u64);

impl Hash64 {
    fn new() -> Hash64 {
        Hash64(0x243f_6a88_85a3_08d3, 0x1319_8a2e_0370_7344)
    }

    #[inline]
    fn word(&mut self, x: u64) {
        self.0 = (self.0 ^ x).wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(31);
        self.1 = (self.1.wrapping_add(x)).wrapping_mul(0xc2b2_ae3d_27d4_eb4f).rotate_left(27);
    }

    fn finish(&self) -> u64 {
        // splitmix64's finaliser
        let mut z = self.0 ^ self.1.rotate_left(32);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

/// The hash a saved index of `g` is named after: its contigs and its
/// bases, as two-bit codes (lower case is upper case here), and the
/// layout's version.
pub(crate) fn fingerprint(g: &Genome, contigs: &[Contig]) -> u64 {
    let mut h = Hash64::new();
    h.word(FORMAT as u64);
    h.word(g.len() as u64);
    for s in 0..g.len() {
        h.word(g.seq_len(s));
        for &w in g.words(s) {
            h.word(w);
        }
    }
    h.word(contigs.len() as u64);
    for c in contigs {
        h.word(c.seq as u64);
        h.word(c.start);
        h.word(c.len);
    }
    h.finish()
}

/// Where the saved index of a genome with this hash is, in `dir`.
pub(crate) fn path(dir: &Path, hash: u64, ver: FastgaVersion) -> PathBuf {
    dir.join(format!("{hash:016x}.{}.mmai", tag(ver)))
}

fn tag(ver: FastgaVersion) -> &'static str {
    match ver {
        FastgaVersion::V1_5_1 | FastgaVersion::V1_5_2 => "v15",
        FastgaVersion::V1_2 => "v12",
    }
}

fn release(ver: FastgaVersion) -> u32 {
    match ver {
        FastgaVersion::V1_5_1 | FastgaVersion::V1_5_2 => 15,
        FastgaVersion::V1_2 => 12,
    }
}

/// The bytes a position takes for these contigs.
pub(crate) fn width(contigs: &[Contig], pack: Packing) -> usize {
    let longest = contigs.iter().map(|c| c.len).max().unwrap_or(0);
    let top = pack.post(contigs.len().saturating_sub(1) as u32, longest, true);
    ((64 - top.leading_zeros()) as usize).div_ceil(8).max(1)
}

/// What a header says, and where the positions start.
struct Header {
    hash: u64,
    ver: u32,
    width: usize,
    contigs: u64,
    bases: u64,
    off: Vec<u64>,
}

impl Header {
    fn bytes(&self) -> Vec<u8> {
        let mut b = Vec::with_capacity(Self::len() as usize);
        b.extend_from_slice(&MAGIC);
        for x in [FORMAT, self.ver, self.width as u32] {
            b.extend_from_slice(&x.to_le_bytes());
        }
        for x in [self.hash, self.contigs, self.bases].iter().chain(&self.off) {
            b.extend_from_slice(&x.to_le_bytes());
        }
        b
    }

    fn len() -> u64 {
        HEAD + 8 * (PARTS as u64 + 1)
    }

    /// The file's length with these positions.
    fn file_len(&self) -> u64 {
        Self::len() + self.off[PARTS] * self.width as u64
    }
}

/// A saved index being read: a genome's positions, part by part.
pub(crate) struct Saved {
    file: File,
    path: PathBuf,
    width: usize,
    off: Vec<u64>,
    pack: Packing,
    /// each contig's length
    lens: Vec<u64>,
    bytes: u64,
}

impl Saved {
    /// Opens the saved index at `path`, if there is one, for a genome with
    /// this hash, these contigs and this packing; a file there that is not
    /// one, or not this genome's, is an error.
    pub(crate) fn open(path: &Path, hash: u64, ver: FastgaVersion, contigs: &[Contig], pack: Packing) -> Result<Option<Saved>> {
        let file = match File::open(path) {
            Ok(f) => f,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(Error::io(path, e)),
        };
        let bytes = file.metadata().map_err(|e| Error::io(path, e))?.len();
        let bad = |msg: &str| Err(damaged(path, msg));
        if bytes < Header::len() {
            return bad("shorter than its header");
        }
        let mut h = vec![0u8; Header::len() as usize];
        file.read_exact_at(&mut h, 0).map_err(|e| Error::io(path, e))?;
        if h[..8] != MAGIC {
            return bad("not a saved mmat index");
        }
        let u32_at = |i: usize| u32::from_le_bytes(h[i..i + 4].try_into().expect("4 bytes"));
        let u64_at = |i: usize| u64::from_le_bytes(h[i..i + 8].try_into().expect("8 bytes"));
        if u32_at(8) != FORMAT {
            return bad(&format!("layout version {}, where this mmat writes {FORMAT}", u32_at(8)));
        }
        let want = Header {
            hash,
            ver: release(ver),
            width: width(contigs, pack),
            contigs: contigs.len() as u64,
            bases: contigs.iter().map(|c| c.len).sum(),
            off: (0..=PARTS).map(|p| u64_at(HEAD as usize + 8 * p)).collect(),
        };
        let got = (u32_at(12), u32_at(16) as usize, u64_at(20), u64_at(28), u64_at(36));
        if got != (want.ver, want.width, want.hash, want.contigs, want.bases) {
            return bad("made for another genome or FastGA release than its name says");
        }
        if want.off[0] != 0 || want.off.windows(2).any(|w| w[0] > w[1]) {
            return bad("its parts' offsets are out of order");
        }
        if bytes != want.file_len() {
            return bad(&format!("{bytes} bytes, where its header says {}", want.file_len()));
        }
        Ok(Some(Saved {
            file,
            path: path.to_path_buf(),
            width: want.width,
            off: want.off,
            pack,
            lens: contigs.iter().map(|c| c.len).collect(),
            bytes,
        }))
    }

    pub(crate) fn path(&self) -> &Path {
        &self.path
    }

    pub(crate) fn bytes(&self) -> u64 {
        self.bytes
    }

    /// The error for this file not being what it should.
    pub(crate) fn damaged(&self, msg: &str) -> Error {
        damaged(&self.path, msg)
    }

    /// Whether position `p` can be one of the scan's: in a contig, with its
    /// 40-mer in the contig too (which starts `KMER - TMER` before a
    /// reverse syncmer's start).
    #[inline]
    fn valid(&self, p: u64) -> bool {
        let (c, s) = (self.pack.ctg(p) as usize, self.pack.start(p));
        let Some(&len) = self.lens.get(c) else { return false };
        if self.pack.rc(p) { s >= KMER - TMER && s + TMER <= len } else { s + KMER <= len }
    }
}

fn damaged(path: &Path, msg: &str) -> Error {
    Error::format(format!("saved index {}", path.display()), format!("{msg}; delete it, and it is made again"))
}

impl PartPositions for Saved {
    fn len(&self, b: usize) -> usize {
        (self.off[b + 1] - self.off[b]) as usize
    }

    fn take_each(&self, b: usize, mut each: impl FnMut(&[u64])) -> Result<()> {
        let w = self.width;
        let (mut at, end) = (self.off[b], self.off[b + 1]);
        let (mut buf, mut posts) = (Vec::new(), Vec::new());
        while at < end {
            let n = (end - at).min(CHUNK as u64) as usize;
            buf.resize(n * w, 0);
            self.file.read_exact_at(&mut buf, Header::len() + at * w as u64).map_err(|e| Error::io(&self.path, e))?;
            posts.clear();
            for c in buf.chunks_exact(w) {
                let mut x = [0u8; 8];
                x[..w].copy_from_slice(c);
                let p = u64::from_le_bytes(x);
                if !self.valid(p) {
                    return Err(self.damaged(&format!("part {b} has a position outside its genome's contigs")));
                }
                posts.push(p);
            }
            each(&posts);
            at += n as u64;
        }
        Ok(())
    }
}

/// A saved index being written: its parts go in as they are sorted, in any
/// order, at offsets known from the start; [`finish`](Writer::finish)
/// renames it into place, and a writer dropped before then deletes it.
pub(crate) struct Writer {
    file: File,
    tmp: PathBuf,
    path: PathBuf,
    width: usize,
    off: Vec<u64>,
    done: bool,
}

impl Writer {
    /// Starts the saved index at `path` of a genome with this hash, these
    /// contigs and packing, and `counts[p]` positions in part `p`.
    /// `side` keeps the temp files of the two genomes of a run apart.
    pub(crate) fn create(
        path: &Path,
        side: usize,
        hash: u64,
        ver: FastgaVersion,
        contigs: &[Contig],
        pack: Packing,
        counts: &[u64],
    ) -> Result<Writer> {
        let mut off = Vec::with_capacity(PARTS + 1);
        off.push(0);
        for &n in counts {
            off.push(off[off.len() - 1] + n);
        }
        let h = Header {
            hash,
            ver: release(ver),
            width: width(contigs, pack),
            contigs: contigs.len() as u64,
            bases: contigs.iter().map(|c| c.len).sum(),
            off,
        };
        let (len, head) = (h.file_len(), h.bytes());
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let tmp = path.with_file_name(format!(".{name}.{}.{side}.tmp", std::process::id()));
        let file = File::create(&tmp).map_err(|e| Error::io(&tmp, e))?;
        // from here on, an error drops the writer, which deletes the file
        let w = Writer { file, tmp, path: path.to_path_buf(), width: h.width, off: h.off, done: false };
        w.file.set_len(len).map_err(|e| Error::io(&w.tmp, e))?;
        w.file.write_all_at(&head, 0).map_err(|e| Error::io(&w.tmp, e))?;
        Ok(w)
    }

    /// Where it goes.
    pub(crate) fn path(&self) -> &Path {
        &self.path
    }

    /// Writes part `b`: the positions of its entries, sorted.
    pub(crate) fn put(&self, b: usize, sorted: &[u128]) -> Result<()> {
        if sorted.len() as u64 != self.off[b + 1] - self.off[b] {
            return Err(Error::invalid(format!("saved index: part {b} has {} entries, where its scan had {}", sorted.len(), self.off[b + 1] - self.off[b])));
        }
        let w = self.width;
        let mut buf = Vec::with_capacity(sorted.len() * w);
        for &e in sorted {
            let p = (e >> 12) as u64 & ((1 << 48) - 1);
            buf.extend_from_slice(&p.to_le_bytes()[..w]);
        }
        self.file.write_all_at(&buf, Header::len() + self.off[b] * w as u64).map_err(|e| Error::io(&self.tmp, e))
    }

    /// Puts the file in place, once every part is in; its size.
    pub(crate) fn finish(mut self) -> Result<u64> {
        self.file.sync_all().map_err(|e| Error::io(&self.tmp, e))?;
        std::fs::rename(&self.tmp, &self.path).map_err(|e| Error::io(&self.path, e))?;
        self.done = true;
        Ok(Header::len() + self.off[PARTS] * self.width as u64)
    }
}

impl Drop for Writer {
    fn drop(&mut self) {
        if !self.done {
            let _ = std::fs::remove_file(&self.tmp);
        }
    }
}
