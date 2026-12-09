//! Genomes held in memory: names, lengths, and bases packed two bits each,
//! with what two bits cannot hold (N and other IUPAC letters, lower case)
//! kept on the side, so the original letters can be given back exactly.

use std::ops::Range;
use std::path::Path;

use crate::{Error, Result};

/// Two-bit base codes: a = 0, c = 1, g = 2, t = 3. The complement of code
/// `x` is `3 - x`.
pub const CODES: &[u8; 4] = b"ACGT";

/// Byte to two-bit code; 4 for anything that is not a, c, g or t (either
/// case).
static CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// The two-bit code of a letter: `Some(0..=3)` for a, c, g, t (either
/// case), `None` for anything else.
#[inline]
pub fn code(letter: u8) -> Option<u8> {
    let c = CODE[letter as usize];
    (c < 4).then_some(c)
}

/// A run of one letter other than a, c, g or t (`N`, or another IUPAC
/// code), which the two-bit packing cannot hold. The packed bases hold
/// code 0 (a) there. Positions are 0-based and half-open; `letter` is in
/// upper case (the case is in [`Genome::masked`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Run {
    /// First base of the run, from 0.
    pub start: u64,
    /// One past the last base.
    pub end: u64,
    /// The letter, in upper case.
    pub letter: u8,
}

impl Run {
    /// Number of bases in the run.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// True if the run has no bases (never the case in a [`Genome`]).
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }
}

#[derive(Clone, Debug)]
struct Entry {
    name: Range<usize>,
    len: u64,
    /// first word of the packed bases
    word: usize,
    runs: Range<usize>,
    masked: Range<usize>,
}

/// A set of sequences (a genome, or the queries of a search) held in
/// memory.
///
/// Sequences are numbered from 0 in input order. Each has a name (the
/// header up to the first space or tab), a length, and its bases packed two
/// bits each ([`CODES`]): 2.2 Gb of genome take 550 MB. Letters other than
/// a, c, g and t are kept as [`Run`]s and lower-case (soft-masked) stretches
/// as ranges, so [`Genome::letters`] gives back the sequence exactly as it
/// was read, without its line breaks.
///
/// ```
/// use mmat::Genome;
///
/// let g = Genome::from_seqs([("chr1", "ACGTnnnnACgt"), ("chrM", "GGRA")]);
/// assert_eq!(g.len(), 2);
/// assert_eq!((g.name(0), g.seq_len(0)), ("chr1", 12));
/// assert_eq!(g.find("chrM"), Some(1));
/// assert_eq!(g.total_len(), 16);
///
/// let mut v = Vec::new();
/// g.letters(0, 0, 12, &mut v);
/// assert_eq!(v, b"ACGTnnnnACgt"); // exactly as read
/// v.clear();
/// g.codes(0, 2, 6, &mut v);       // two-bit codes; an N reads as 0 (a)
/// assert_eq!(v, [2, 3, 0, 0]);
/// v.clear();
/// g.codes_rc(0, 0, 4, &mut v);    // reverse complement of ACGT
/// assert_eq!(v, [0, 1, 2, 3]);
///
/// assert_eq!(g.runs(0)[0].start..g.runs(0)[0].end, 4..8);
/// assert_eq!(g.masked(0), [4..8, 10..12]);
/// assert_eq!(g.kmer(0, 0, 4), 0b00_01_10_11); // ACGT, first base highest
/// ```
#[derive(Clone, Debug, Default)]
pub struct Genome {
    seqs: Vec<Entry>,
    names: String,
    /// sequence numbers sorted by name, for `find`
    by_name: Vec<usize>,
    /// packed bases: base i of a sequence is in word `entry.word + i / 32`,
    /// at bits `62 - 2 * (i % 32)` (first base highest); each sequence
    /// starts on a new word, the last word of each is padded with zeros,
    /// and one zero word ends the vector
    words: Vec<u64>,
    runs: Vec<Run>,
    masked: Vec<Range<u64>>,
    total: u64,
}

impl Genome {
    /// Reads every record of a FASTA, FASTQ or GenBank/EMBL file, plain,
    /// gzip, BGZF or zstd (detected from the bytes), or `-` for stdin. Line
    /// breaks and spaces inside sequence lines are not bases; FASTQ
    /// qualities are dropped.
    pub fn open(path: impl AsRef<Path>) -> Result<Genome> {
        let path = path.as_ref();
        let input = |e: anyhow::Error| Error::Input { path: path.into(), source: e };
        let mut r = mmft::open(path).map_err(input)?;
        // records are packed on a thread of their own while the next is
        // read: one after the other, reading a bat genome (2 Gb) took 3 s
        // and packing it 4 to 6 more
        let (tx, rx) = std::sync::mpsc::sync_channel::<(Vec<u8>, Vec<u8>)>(1);
        std::thread::scope(|s| {
            let packer = s.spawn(move || {
                let mut b = Genome::default();
                for (name, seq) in rx {
                    b.push(&name, &seq);
                }
                b
            });
            let read: Result<()> = (|| {
                while let Some(rec) = r.next().map_err(input)? {
                    if tx.send((rec.id().to_vec(), rec.bases().into_owned())).is_err() {
                        break;
                    }
                }
                Ok(())
            })();
            drop(tx);
            let mut b = packer.join().expect("packing a genome panicked");
            read?;
            b.finish();
            Ok(b)
        })
    }

    /// A genome from `(name, sequence)` pairs, in order. Names are cut at
    /// the first space or tab, as headers are.
    pub fn from_seqs<I, N, S>(seqs: I) -> Genome
    where
        I: IntoIterator<Item = (N, S)>,
        N: AsRef<[u8]>,
        S: AsRef<[u8]>,
    {
        let mut b = Genome::default();
        for (name, seq) in seqs {
            b.push(mmft::id_of(name.as_ref()), seq.as_ref());
        }
        b.finish();
        b
    }

    fn push(&mut self, name: &[u8], seq: &[u8]) {
        let n0 = self.names.len();
        self.names.push_str(&String::from_utf8_lossy(name));
        let (word, runs0, masked0) = (self.words.len(), self.runs.len(), self.masked.len());
        pack(seq, &mut self.words);
        find_runs(seq, &mut self.runs, &mut self.masked);
        self.total += seq.len() as u64;
        self.seqs.push(Entry {
            name: n0..self.names.len(),
            len: seq.len() as u64,
            word,
            runs: runs0..self.runs.len(),
            masked: masked0..self.masked.len(),
        });
    }

    fn finish(&mut self) {
        self.words.push(0);
        self.words.shrink_to_fit();
        self.runs.shrink_to_fit();
        self.masked.shrink_to_fit();
        let mut by_name: Vec<usize> = (0..self.seqs.len()).collect();
        // stable: of several sequences with one name, `find` gives the first
        by_name.sort_by(|&a, &b| self.name(a).cmp(self.name(b)));
        self.by_name = by_name;
    }

    /// Number of sequences.
    pub fn len(&self) -> usize {
        self.seqs.len()
    }

    /// True if there are no sequences.
    pub fn is_empty(&self) -> bool {
        self.seqs.is_empty()
    }

    /// Total length of all sequences, in bases.
    pub fn total_len(&self) -> u64 {
        self.total
    }

    /// Name of sequence `seq`: its header up to the first space or tab
    /// (invalid UTF-8 replaced).
    pub fn name(&self, seq: usize) -> &str {
        &self.names[self.seqs[seq].name.clone()]
    }

    /// Length of sequence `seq`, in bases.
    pub fn seq_len(&self, seq: usize) -> u64 {
        self.seqs[seq].len
    }

    /// The number of the (first) sequence called `name`.
    pub fn find(&self, name: &str) -> Option<usize> {
        let i = self.by_name.partition_point(|&s| self.name(s) < name);
        self.by_name.get(i).copied().filter(|&s| self.name(s) == name)
    }

    /// The runs of letters other than a, c, g and t in sequence `seq`, in
    /// order.
    pub fn runs(&self, seq: usize) -> &[Run] {
        &self.runs[self.seqs[seq].runs.clone()]
    }

    /// The lower-case (soft-masked) stretches of sequence `seq`, in order.
    pub fn masked(&self, seq: usize) -> &[Range<u64>] {
        &self.masked[self.seqs[seq].masked.clone()]
    }

    /// The packed bases of sequence `seq`: `ceil(len / 32)` words, base `i`
    /// at bits `62 - 2 * (i % 32)` of word `i / 32`, the last word padded
    /// with zeros.
    pub fn words(&self, seq: usize) -> &[u64] {
        let e = &self.seqs[seq];
        &self.words[e.word..e.word + e.len.div_ceil(32) as usize]
    }

    /// The two-bit code of base `pos` of sequence `seq`.
    #[inline]
    pub fn base(&self, seq: usize, pos: u64) -> u8 {
        let e = &self.seqs[seq];
        debug_assert!(pos < e.len);
        let w = self.words[e.word + (pos / 32) as usize];
        ((w >> (62 - 2 * (pos % 32))) & 3) as u8
    }

    /// The `k` bases (1 to 32) of sequence `seq` from `pos` as one integer,
    /// two bits a base, first base highest. `pos + k` must not pass the
    /// sequence's end.
    #[inline]
    pub fn kmer(&self, seq: usize, pos: u64, k: u32) -> u64 {
        let e = &self.seqs[seq];
        debug_assert!((1..=32).contains(&k) && pos + k as u64 <= e.len);
        let w = e.word + (pos / 32) as usize;
        let s = 2 * (pos % 32) as u32;
        let hi = self.words[w] << s;
        // the word after may belong to the next sequence (or be the final
        // zero word): its bits fall beyond the k-mer and are shifted out
        let lo = if s == 0 { 0 } else { self.words[w + 1] >> (64 - s) };
        (hi | lo) >> (64 - 2 * k)
    }

    /// Where sequence `seq` starts among all the packed bases, for
    /// [`Genome::kmer40_at`]: base `i` of the sequence is base
    /// `packed_start(seq) + i` of them.
    #[inline]
    pub(crate) fn packed_start(&self, seq: usize) -> u64 {
        32 * self.seqs[seq].word as u64
    }

    /// The 40 bases from base `at` of all the packed bases
    /// ([`Genome::packed_start`]), two bits a base, first base highest: as
    /// [`Genome::kmer`] gives them, from three words at most rather than
    /// four reads. The 40 bases must be within one sequence.
    #[inline]
    pub(crate) fn kmer40_at(&self, at: u64) -> u128 {
        let w = (at / 32) as usize;
        let s = 2 * (at % 32) as u32;
        let two = (self.words[w] as u128) << 64 | self.words[w + 1] as u128;
        // from base 25 of word w on, the 40 run into the word after the
        // next; bits past the 40th base (padding, or the next sequence's)
        // are shifted out
        let three = if s > 48 { (two << s) | (self.words[w + 2] >> (64 - s)) as u128 } else { two << s };
        three >> 48
    }

    /// The word holding base `at` of all the packed bases, to prefetch.
    #[inline]
    pub(crate) fn packed_word(&self, at: u64) -> &u64 {
        &self.words[(at / 32) as usize]
    }

    /// Appends the two-bit codes of bases `start..end` of sequence `seq` to
    /// `out`.
    pub fn codes(&self, seq: usize, start: u64, end: u64, out: &mut Vec<u8>) {
        let n = out.len();
        out.resize(n + end.saturating_sub(start) as usize, 0);
        self.codes_into(seq, start, end, &mut out[n..]);
    }

    /// Writes the two-bit codes of bases `start..end` of sequence `seq` to
    /// `out`, which must be that long.
    pub fn codes_into(&self, seq: usize, start: u64, end: u64, out: &mut [u8]) {
        let e = &self.seqs[seq];
        assert!(start <= end && end <= e.len, "{start}..{end} is outside sequence {seq} (length {})", e.len);
        assert_eq!(out.len() as u64, end - start);
        // a word (32 bases, the first highest) at a time: part of the
        // first, the whole words, part of the last
        let (mut p, mut o) = (start, 0);
        let part = |out: &mut [u8], p: &mut u64, o: &mut usize| {
            let w = self.words[e.word + (*p / 32) as usize];
            let off = (*p % 32) as usize;
            let n = (32 - off).min((end - *p) as usize);
            let mut buf = [0u8; 32];
            unpack_word(w, &mut buf);
            out[*o..*o + n].copy_from_slice(&buf[off..off + n]);
            *p += n as u64;
            *o += n;
        };
        if p % 32 != 0 && p < end {
            part(out, &mut p, &mut o);
        }
        let whole = ((end - p) / 32) as usize;
        if whole > 0 {
            let w = e.word + (p / 32) as usize;
            unpack_words(&self.words[w..w + whole], &mut out[o..o + 32 * whole]);
            p += 32 * whole as u64;
            o += 32 * whole;
        }
        if p < end {
            part(out, &mut p, &mut o);
        }
    }

    /// Appends the two-bit codes of the reverse complement of bases
    /// `start..end` of sequence `seq` to `out`.
    pub fn codes_rc(&self, seq: usize, start: u64, end: u64, out: &mut Vec<u8>) {
        let n = out.len();
        self.codes(seq, start, end, out);
        let new = &mut out[n..];
        new.reverse();
        for c in new {
            *c = 3 - *c;
        }
    }

    /// Appends bases `start..end` of sequence `seq` to `out` as they were
    /// read: case, N and other IUPAC letters included.
    pub fn letters(&self, seq: usize, start: u64, end: u64, out: &mut Vec<u8>) {
        let n = out.len();
        self.codes(seq, start, end, out);
        let new = &mut out[n..];
        for c in new.iter_mut() {
            *c = CODES[*c as usize];
        }
        let runs = self.runs(seq);
        for r in &runs[runs.partition_point(|r| r.end <= start)..] {
            if r.start >= end {
                break;
            }
            new[(r.start.max(start) - start) as usize..(r.end.min(end) - start) as usize].fill(r.letter);
        }
        let masked = self.masked(seq);
        for m in &masked[masked.partition_point(|m| m.end <= start)..] {
            if m.start >= end {
                break;
            }
            new[(m.start.max(start) - start) as usize..(m.end.min(end) - start) as usize].make_ascii_lowercase();
        }
    }
}

/// Whether all of `c` is a, c, g or t, in either case: a test the
/// compiler makes 32 bytes at once.
#[inline]
fn all_acgt(c: &[u8; 32]) -> bool {
    c.iter().fold(true, |ok, &b| {
        let l = b | 0x20;
        ok & ((l == b'a') | (l == b'c') | (l == b'g') | (l == b't'))
    })
}

/// Whether all of `c` is upper case A, C, G or T.
#[inline]
fn all_upper_acgt(c: &[u8; 16]) -> bool {
    c.iter().fold(true, |ok, &b| ok & ((b == b'A') | (b == b'C') | (b == b'G') | (b == b'T')))
}

/// Whether all of `c` is lower case a, c, g or t.
#[inline]
fn all_lower_acgt(c: &[u8; 16]) -> bool {
    c.iter().fold(true, |ok, &b| ok & ((b == b'a') | (b == b'c') | (b == b'g') | (b == b't')))
}

/// The packed word of 32 bases, all a, c, g or t in either case: their
/// codes are bits 1 and 2 of each letter, the one xor the other (A 00,
/// C 01, G 10, T 11), taken eight bases at a time.
#[inline]
fn pack_acgt(c: &[u8; 32]) -> u64 {
    let mut w = 0u64;
    for e in c.as_chunks::<8>().0 {
        // the first base in the top byte
        let x = u64::from_be_bytes(*e);
        let x = ((x >> 1) ^ (x >> 2)) & 0x0303_0303_0303_0303;
        // two bytes' codes into four bits, then four bytes' into eight,
        // then eight into sixteen, the first base highest
        let x = (x | (x >> 6)) & 0x000f_000f_000f_000f;
        let x = (x | (x >> 12)) & 0x0000_00ff_0000_00ff;
        let x = (x | (x >> 24)) & 0xffff;
        w = (w << 16) | x;
    }
    w
}

/// Packs `seq` two bits a base onto the end of `words`, starting a new word.
fn pack(seq: &[u8], words: &mut Vec<u64>) {
    words.reserve(seq.len().div_ceil(32));
    let (chunks, rest) = seq.as_chunks::<32>();
    for c in chunks {
        if all_acgt(c) {
            words.push(pack_acgt(c));
            continue;
        }
        let mut w = 0u64;
        for &b in c {
            w = (w << 2) | (CODE[b as usize] & 3) as u64;
        }
        words.push(w);
    }
    if !rest.is_empty() {
        let mut w = 0u64;
        for &b in rest {
            w = (w << 2) | (CODE[b as usize] & 3) as u64;
        }
        words.push(w << (64 - 2 * rest.len()));
    }
}

/// Finds the runs of non-acgt letters and of lower case in `seq`.
fn find_runs(seq: &[u8], runs: &mut Vec<Run>, masked: &mut Vec<Range<u64>>) {
    let mut run: Option<(u64, u8)> = None;
    let mut low: Option<u64> = None;
    let mut i = 0;
    while i < seq.len() {
        // most of a genome is clean upper case, and much of the rest
        // (soft-masked repeats) clean lower case: skip them 16 bytes at a
        // time
        if run.is_none() {
            if low.is_none() {
                while i + 16 <= seq.len() && all_upper_acgt(seq[i..i + 16].try_into().expect("16 bytes")) {
                    i += 16;
                }
            } else {
                while i + 16 <= seq.len() && all_lower_acgt(seq[i..i + 16].try_into().expect("16 bytes")) {
                    i += 16;
                }
            }
            if i == seq.len() {
                break;
            }
        }
        let b = seq[i];
        let p = i as u64;
        if CODE[b as usize] == 4 {
            let up = b.to_ascii_uppercase();
            match run {
                Some((_, l)) if l == up => {}
                Some((s, l)) => {
                    runs.push(Run { start: s, end: p, letter: l });
                    run = Some((p, up));
                }
                None => run = Some((p, up)),
            }
        } else if let Some((s, l)) = run.take() {
            runs.push(Run { start: s, end: p, letter: l });
        }
        if b.is_ascii_lowercase() {
            low.get_or_insert(p);
        } else if let Some(s) = low.take() {
            masked.push(s..p);
        }
        i += 1;
    }
    let n = seq.len() as u64;
    if let Some((s, l)) = run {
        runs.push(Run { start: s, end: n, letter: l });
    }
    if let Some(s) = low {
        masked.push(s..n);
    }
}

/// The four two-bit codes in each byte of a packed word, first highest.
const UNPACK: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [(i >> 6) as u8 & 3, (i >> 4) as u8 & 3, (i >> 2) as u8 & 3, i as u8 & 3];
        i += 1;
    }
    t
};

/// The 32 codes of a packed word.
#[inline]
fn unpack_word(w: u64, out: &mut [u8; 32]) {
    for (j, byte) in w.to_be_bytes().into_iter().enumerate() {
        out[4 * j..4 * j + 4].copy_from_slice(&UNPACK[byte as usize]);
    }
}

/// The codes of whole packed words, 32 each.
fn unpack_words(words: &[u64], out: &mut [u8]) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2
        unsafe { unpack_words_avx2(words, out) };
        return;
    }
    for (&w, o) in words.iter().zip(out.as_chunks_mut::<32>().0) {
        unpack_word(w, o);
    }
}

/// [`unpack_words`] a word to a vector: each byte of the word copied to
/// the four places it fills, each of those shifted to its base, and the
/// base kept.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn unpack_words_avx2(words: &[u64], out: &mut [u8]) {
    use std::arch::x86_64::*;
    assert_eq!(out.len(), 32 * words.len());
    // the word's bytes, first base highest: byte 7 - j / 4 to place j
    let spread = _mm256_setr_epi8(7, 7, 7, 7, 6, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 4, 3, 3, 3, 3, 2, 2, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0);
    // place j holds bits 6 - 2 (j % 4) of its byte: shifted 16-bit lanes,
    // whose low two bits of each byte are the byte's own
    let (m0, m1, m2, m3) = (
        _mm256_set1_epi32(0x0000_00ff),
        _mm256_set1_epi32(0x0000_ff00),
        _mm256_set1_epi32(0x00ff_0000),
        _mm256_set1_epi32(0xff00_0000_u32 as i32),
    );
    let three = _mm256_set1_epi8(3);
    for (&w, o) in words.iter().zip(out.as_chunks_mut::<32>().0) {
        let x = _mm256_shuffle_epi8(_mm256_set1_epi64x(w as i64), spread);
        let r = _mm256_or_si256(
            _mm256_or_si256(_mm256_and_si256(_mm256_srli_epi16::<6>(x), m0), _mm256_and_si256(_mm256_srli_epi16::<4>(x), m1)),
            _mm256_or_si256(_mm256_and_si256(_mm256_srli_epi16::<2>(x), m2), _mm256_and_si256(x, m3)),
        );
        // SAFETY: o holds the 32 bytes written
        unsafe { _mm256_storeu_si256(o.as_mut_ptr().cast(), _mm256_and_si256(r, three)) };
    }
}

/// A genome as bytes, for the files of [`crate::search::Index`]: all
/// little-endian `u64`s. Five counts (sequences, bytes of names, packed
/// words, runs, masked stretches); per sequence its name's range in the
/// names, length, first word, and ranges of runs and of masked stretches
/// (eight numbers); the packed words (with the zero word that ends them);
/// the runs (start, end, letter); the masked stretches (start, end); the
/// names, padded with zeros to a multiple of 8 bytes.
impl Genome {
    /// Writes the genome as bytes; returns how many.
    pub(crate) fn write_to(&self, w: &mut impl std::io::Write) -> std::io::Result<u64> {
        let mut n = 0u64;
        let mut put = |w: &mut dyn std::io::Write, x: u64| {
            n += 8;
            w.write_all(&x.to_le_bytes())
        };
        for x in [self.seqs.len(), self.names.len(), self.words.len(), self.runs.len(), self.masked.len()] {
            put(w, x as u64)?;
        }
        for e in &self.seqs {
            for x in [e.name.start, e.name.end, e.len as usize, e.word, e.runs.start, e.runs.end, e.masked.start, e.masked.end] {
                put(w, x as u64)?;
            }
        }
        for &x in &self.words {
            put(w, x)?;
        }
        for r in &self.runs {
            for x in [r.start, r.end, r.letter as u64] {
                put(w, x)?;
            }
        }
        for m in &self.masked {
            put(w, m.start)?;
            put(w, m.end)?;
        }
        let pad = self.names.len().next_multiple_of(8) - self.names.len();
        w.write_all(self.names.as_bytes())?;
        w.write_all(&[0u8; 8][..pad])?;
        Ok(n + (self.names.len() + pad) as u64)
    }

    /// The genome that [`Genome::write_to`] wrote to `b`, or what is wrong
    /// with `b`.
    pub(crate) fn read_from(b: &[u8]) -> std::result::Result<Genome, String> {
        let mut at = 0usize;
        let mut take = |n: usize| -> std::result::Result<&[u8], String> {
            let end = at.checked_add(n).ok_or("a count too large")?;
            let s = b.get(at..end).ok_or("the genome is cut short")?;
            at = end;
            Ok(s)
        };
        let u64s = |s: &[u8]| s.as_chunks::<8>().0.iter().map(|&c| u64::from_le_bytes(c)).collect::<Vec<u64>>();
        let size = |x: u64| usize::try_from(x).map_err(|_| "a count too large".to_string());
        let bytes = |n: usize, each: usize| n.checked_mul(each).ok_or("a count too large");
        let head = u64s(take(40)?);
        let (n_seqs, names_len, n_words, n_runs, n_masked) =
            (size(head[0])?, size(head[1])?, size(head[2])?, size(head[3])?, size(head[4])?);
        let entries = u64s(take(bytes(n_seqs, 64)?)?);
        let words = u64s(take(bytes(n_words, 8)?)?);
        let runs: Vec<Run> = u64s(take(bytes(n_runs, 24)?)?)
            .as_chunks::<3>()
            .0
            .iter()
            .map(|&[start, end, letter]| Run { start, end, letter: letter as u8 })
            .collect();
        let masked: Vec<Range<u64>> = u64s(take(bytes(n_masked, 16)?)?).as_chunks::<2>().0.iter().map(|&[a, b]| a..b).collect();
        let names = take(names_len.next_multiple_of(8))?;
        let names = String::from_utf8(names[..names_len].to_vec()).map_err(|_| "a name is not UTF-8")?;
        let mut seqs = Vec::with_capacity(n_seqs);
        let mut total = 0u64;
        for e in entries.as_chunks::<8>().0 {
            let bad = || format!("sequence {} is out of bounds", seqs.len());
            let within = |a: u64, b: u64, n: usize| (a <= b && b <= n as u64).then_some(a as usize..b as usize);
            let name = within(e[0], e[1], names_len).filter(|n| names.is_char_boundary(n.start) && names.is_char_boundary(n.end));
            let (len, word) = (e[2], size(e[3])?);
            // the sequence's words, and at least one after them (the next
            // sequence's, or the zero word), which `kmer` may read
            let words_fit = word.checked_add(size(len.div_ceil(32))?).is_some_and(|x| x < n_words);
            let (Some(name), true, Some(rs), Some(ms)) = (name, words_fit, within(e[4], e[5], n_runs), within(e[6], e[7], n_masked))
            else {
                return Err(bad());
            };
            // in order, not overlapping, inside the sequence
            fn ordered(mut spans: impl Iterator<Item = (u64, u64)>, len: u64) -> bool {
                spans.try_fold(0, |last, (a, b)| (last <= a && a < b && b <= len).then_some(b)).is_some()
            }
            if !ordered(runs[rs.clone()].iter().map(|r| (r.start, r.end)), len) || !ordered(masked[ms.clone()].iter().map(|m| (m.start, m.end)), len) {
                return Err(bad());
            }
            total += len;
            seqs.push(Entry { name, len, word, runs: rs, masked: ms });
        }
        let mut g = Genome { seqs, names, by_name: Vec::new(), words, runs, masked, total };
        let mut by_name: Vec<usize> = (0..g.seqs.len()).collect();
        by_name.sort_by(|&a, &b| g.name(a).cmp(g.name(b)));
        g.by_name = by_name;
        Ok(g)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A small deterministic generator (xorshift), so tests need no crate.
    pub(crate) struct Rng(u64);
    impl Rng {
        pub(crate) fn new(seed: u64) -> Rng {
            Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
        }
        pub(crate) fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        pub(crate) fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// `MMAT_OPEN=FILE cargo test --release --lib genome::tests::open_speed -- --ignored --nocapture`:
    /// the time to read FILE's records alone, and to read them into a
    /// genome.
    #[test]
    #[ignore]
    fn open_speed() {
        let Ok(path) = std::env::var("MMAT_OPEN") else { return };
        for _ in 0..2 {
            let t = std::time::Instant::now();
            let mut r = mmft::open(&path).unwrap();
            let (mut n, mut bases) = (0, 0);
            while let Some(rec) = r.next().unwrap() {
                n += 1;
                bases += rec.bases().len();
            }
            let read = t.elapsed().as_secs_f64();
            let t = std::time::Instant::now();
            let g = Genome::open(&path).unwrap();
            let open = t.elapsed().as_secs_f64();
            let t = std::time::Instant::now();
            let mut b = Genome::default();
            let mut r = mmft::open(&path).unwrap();
            let mut push = 0.0;
            while let Some(rec) = r.next().unwrap() {
                let s = rec.bases();
                let t = std::time::Instant::now();
                b.push(rec.id(), &s);
                push += t.elapsed().as_secs_f64();
            }
            let t2 = std::time::Instant::now();
            b.finish();
            let fin = t2.elapsed().as_secs_f64();
            let all = t.elapsed().as_secs_f64();
            eprintln!(
                "{n} records, {bases} bases: read {read:.2} s; open {open:.2} s ({} bases); read + push {all:.2} s, of which push {push:.2} s, finish {fin:.2} s",
                g.total_len()
            );
        }
    }

    #[test]
    fn packs_as_the_table_does() {
        // every letter in either case, and runs of acgt (the fast path)
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut seq = Vec::new();
        for i in 0..20_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let b = if (i / 500) % 2 == 0 { b"ACGTacgt"[(x % 8) as usize] } else { (x >> 8) as u8 };
            seq.push(b);
        }
        seq.extend(0..=255u8);
        for start in [0, 1, 31, 32, 33, 100] {
            let s = &seq[start..];
            let mut got = Vec::new();
            pack(s, &mut got);
            let mut want = Vec::new();
            for c in s.chunks(32) {
                let w = c.iter().fold(0u64, |w, &b| (w << 2) | (CODE[b as usize] & 3) as u64);
                want.push(w << (64 - 2 * c.len()));
            }
            assert_eq!(got, want, "from {start}");
        }
        for b in 0..=255u8 {
            let c = [b; 32];
            assert_eq!(all_acgt(&c), CODE[b as usize] < 4, "{b}");
            assert_eq!(all_upper_acgt(&[b; 16]), CODE[b as usize] < 4 && b < b'a', "{b}");
            assert_eq!(all_lower_acgt(&[b; 16]), CODE[b as usize] < 4 && b >= b'a', "{b}");
        }
    }

    #[test]
    fn kmer40_at_is_two_kmers_of_20() {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut seqs = Vec::new();
        for len in [40, 41, 63, 64, 65, 100, 1000, 40] {
            let s: Vec<u8> = (0..len)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x >> 40) as usize % 4]
                })
                .collect();
            seqs.push((format!("s{len}"), s));
        }
        let g = Genome::from_seqs(seqs.iter().map(|(n, s)| (n.as_bytes(), s.as_slice())));
        for (i, (_, s)) in seqs.iter().enumerate() {
            for pos in 0..=s.len() as u64 - 40 {
                let want = (g.kmer(i, pos, 20) as u128) << 40 | g.kmer(i, pos + 20, 20) as u128;
                assert_eq!(g.kmer40_at(g.packed_start(i) + pos), want, "seq {i} pos {pos}");
            }
        }
    }

    #[test]
    fn unpacks_words_as_the_table_does() {
        let mut rng = Rng::new(9);
        let words: Vec<u64> = (0..1000).map(|_| rng.next()).chain([0, u64::MAX]).collect();
        let mut want = vec![0u8; 32 * words.len()];
        for (&w, o) in words.iter().zip(want.as_chunks_mut::<32>().0) {
            unpack_word(w, o);
        }
        let mut got = vec![9u8; want.len()];
        unpack_words(&words, &mut got);
        assert!(got == want);
    }

    #[test]
    fn codes_into_any_range() {
        let mut rng = Rng::new(10);
        let s = random_seq(&mut rng, 1000);
        let g = Genome::from_seqs([(b"s".as_slice(), &s)]);
        for _ in 0..3000 {
            let a = rng.below(1001);
            let b = a + rng.below(1001 - a);
            let mut out = vec![9u8; (b - a) as usize];
            g.codes_into(0, a, b, &mut out);
            let want: Vec<u8> = (a..b).map(|p| g.base(0, p)).collect();
            assert!(out == want, "{a}..{b}");
        }
    }

    fn random_seq(rng: &mut Rng, len: usize) -> Vec<u8> {
        let mut v = Vec::with_capacity(len);
        while v.len() < len {
            let kind = rng.below(20);
            let n = 1 + rng.below(70) as usize;
            for _ in 0..n.min(len - v.len()) {
                let b = match kind {
                    0 => b'N',
                    1 => b'n',
                    2 => b"RYKMSWBDHV"[rng.below(10) as usize],
                    3..=6 => b"acgt"[rng.below(4) as usize],
                    _ => b"ACGT"[rng.below(4) as usize],
                };
                v.push(b);
            }
        }
        v
    }

    #[test]
    fn letters_round_trip() {
        let mut rng = Rng::new(1);
        for round in 0..200 {
            let seqs: Vec<(String, Vec<u8>)> = (0..1 + rng.below(5))
                .map(|i| {
                    let len = match rng.below(4) {
                        0 => rng.below(3) as usize,
                        1 => 32 * (1 + rng.below(4) as usize),
                        _ => rng.below(400) as usize,
                    };
                    (format!("s{round}_{i}"), random_seq(&mut rng, len))
                })
                .collect();
            let g = Genome::from_seqs(seqs.iter().map(|(n, s)| (n.as_bytes(), s)));
            assert_eq!(g.len(), seqs.len());
            for (i, (name, s)) in seqs.iter().enumerate() {
                assert_eq!(g.name(i), name);
                assert_eq!(g.seq_len(i), s.len() as u64);
                let mut v = Vec::new();
                g.letters(i, 0, s.len() as u64, &mut v);
                assert_eq!(v, *s, "round {round} seq {i}");
                // every sub-range, codes and letters
                if s.len() > 1 {
                    let a = rng.below(s.len() as u64);
                    let b = a + rng.below(s.len() as u64 - a + 1);
                    let mut v = Vec::new();
                    g.letters(i, a, b, &mut v);
                    assert_eq!(v, s[a as usize..b as usize]);
                    let mut c = Vec::new();
                    g.codes(i, a, b, &mut c);
                    let want: Vec<u8> = s[a as usize..b as usize].iter().map(|&x| code(x).unwrap_or(0)).collect();
                    assert_eq!(c, want);
                    let mut rc = Vec::new();
                    g.codes_rc(i, a, b, &mut rc);
                    let want: Vec<u8> = want.iter().rev().map(|&x| 3 - x).collect();
                    assert_eq!(rc, want);
                    for p in a..b {
                        assert_eq!(g.base(i, p), c[(p - a) as usize]);
                    }
                    for k in [1u32, 5, 31, 32] {
                        for p in [0, a, b.saturating_sub(k as u64)] {
                            if p + k as u64 <= s.len() as u64 {
                                let want = s[p as usize..p as usize + k as usize]
                                    .iter()
                                    .fold(0u64, |acc, &x| (acc << 2) | code(x).unwrap_or(0) as u64);
                                assert_eq!(g.kmer(i, p, k), want, "kmer {p} {k}");
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn find_and_duplicates() {
        let g = Genome::from_seqs([("b x", "A"), ("a", "C"), ("b", "G"), ("", "")]);
        assert_eq!(g.name(0), "b"); // cut at the space
        assert_eq!(g.find("b"), Some(0)); // the first of two
        assert_eq!(g.find("a"), Some(1));
        assert_eq!(g.find("c"), None);
        assert_eq!(g.find(""), Some(3));
        assert_eq!(g.seq_len(3), 0);
        assert!(g.words(3).is_empty());
    }

    #[test]
    fn runs_merge_by_letter() {
        let g = Genome::from_seqs([("x", "NnNRRnA")]);
        let r: Vec<(u64, u64, u8)> = g.runs(0).iter().map(|r| (r.start, r.end, r.letter)).collect();
        assert_eq!(r, [(0, 3, b'N'), (3, 5, b'R'), (5, 6, b'N')]);
        assert_eq!(g.masked(0), [1..2, 5..6]);
    }
}
