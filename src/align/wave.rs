//! FastGA's local aligner (align.c's `Local_Alignment`, `forward_wave` and
//! `reverse_wave`, v1.2), ported line for line so that every end point,
//! difference count and trace point is FastGA's.
//!
//! From a tube of diagonals `low..=hgh` on anti-diagonal `anti` (a point
//! `a, b` has diagonal `a - b` and anti-diagonal `a + b`), a forward wave
//! of furthest-reaching points runs to the end of the alignment and a
//! reverse wave from the forward path's first diagonal runs back to its
//! start. Each wave keeps, per diagonal, the furthest anti-diagonal
//! reached (`v`), the last 60 columns as bits (`t`, 1 a match; their
//! matches, align.c's `m`, are counted from it), and a chain of trace
//! points on A every 100 bases. A
//! point becomes the end (the "trim" point) when it is the furthest yet,
//! its last 60 columns hold `ave_path` matches and its last 30 are
//! suffix-positive by the [`Spec`] tables. A wave drops diagonals 70
//! anti-diagonals behind the best and stops 250 past the last good point,
//! or at either sequence's end.
//!
//! Left out, as FastGA never uses them: the path of B against A (its
//! trace and its own trace points; only the diagonal its chain starts on
//! is used, which is the A chain's), the `reach` bookkeeping (FastGA sets
//! it to 0), and the case of a sequence against itself in one buffer
//! (FastGA's buffers are always two).
//!
//! A wave's diagonals run one at a time as align.c runs them (`scalar`),
//! or eight at a time where the CPU has AVX2 (`avx2`). The two give the
//! same results (`tests`: align.c's cases with each, and seeded random
//! cases compared, their bands included); with `MMAT_SCALAR` set mmat runs
//! the first.
//!
//! The waves are written once (`wave/core.rs`) over a coordinate type and
//! built twice: in 32 bits, as FastGA's, with the AVX2 loop ([`narrow`]),
//! and in 64 bits ([`wide`]), for a pair of contigs whose anti-diagonals
//! (`a + b`) would not fit in 32 (FG-16: FastGA's overflow once two contigs
//! add up to 2^31 bases, about two of 1.07 Gb, and it cannot load a contig
//! of 2^31). The two give the same paths (`tests`); `MMAT_WIDE` set, every
//! pair takes the wide ones.

// used by the hit loop (stage 3, step 4)
#![allow(dead_code)]

use super::spec::{PATH_LEN, Spec, TRIM_LEN, TRIM_MASK};

#[cfg(target_arch = "x86_64")]
mod avx2;

/// Trace points every this many bases of A (FastGA's `trace_space`).
pub(crate) const TRACE_SPACE: i32 = 100;
const PATH_TOP: u64 = 1 << PATH_LEN;
const PATH_INT: u64 = PATH_TOP - 1;
/// The columns whose matches align.c counts in `M[k]`: a history's last 61
/// bits. Each step drops bit 60 from the count and shifts, adding 1 on a
/// match, so `M[k]` is always the number of these bits set in `T[k]`.
const PATH_M: u64 = (PATH_TOP << 1) - 1;

/// A sequence as the waves read it: codes 0 to 3, with 4 just before the
/// first base and just after the last, where the waves stop, as in FastGA's
/// contig buffers. A tail follows: what FastGA's buffer holds past the
/// closing 4, where FastGA 1.2 read one past A's (FG-22; 1.5 starts its
/// waves inside A) and, from a tube that starts beyond a contig's end, many
/// (FG-24); FastGA's buffer holds there what earlier contigs left, or fresh
/// memory (0s). [`Seq::new`] gives a tail of one base (0); the hit
/// search gives what FastGA's buffer would hold (`hits::Buffer`), or no
/// tail when it does not know it yet. Reads past the tail, or before the
/// first 4, give 4, and a read past the closing 4 that finds no tail is
/// noted ([`Seq::read_past`]).
#[derive(Clone, Debug)]
pub(crate) struct Seq {
    /// its bytes (`bytes`) and, past `end`, what longer sequences loaded
    /// into the same memory left
    buf: Vec<u8>,
    end: usize,
    len: i64,
    past: std::cell::Cell<bool>,
    /// reads past the closing 4 that found no tail, in tests
    #[cfg(test)]
    pasts: std::cell::Cell<u32>,
}

impl Seq {
    /// From two-bit codes.
    pub(crate) fn new(codes: &[u8]) -> Seq {
        Seq::with_tail(codes, &[0])
    }

    /// `len` codes that `fill` writes, then what follows the closing 4, in
    /// one buffer: `buf`'s memory (an earlier sequence's, from
    /// [`Seq::into_buf`], so that contig after contig loads without fresh
    /// memory from the system each time). The buffer keeps the length of
    /// the longest sequence it has held, so that only memory never used
    /// before is cleared (the bats cleared 1.5% of their chains' time).
    pub(crate) fn from_fn_in(mut buf: Vec<u8>, len: usize, tail: &[u8], fill: impl FnOnce(&mut [u8])) -> Seq {
        // every byte up to `end` is written below: what was there is never read
        let end = len + 2 + tail.len();
        if buf.len() < end {
            buf.resize(end, 0);
        }
        buf[0] = 4;
        fill(&mut buf[1..=len]);
        buf[len + 1] = 4;
        buf[len + 2..end].copy_from_slice(tail);
        Seq { buf, end, len: len as i64, past: Default::default(), #[cfg(test)] pasts: Default::default() }
    }

    /// From two-bit codes and what follows the closing 4.
    pub(crate) fn with_tail(codes: &[u8], tail: &[u8]) -> Seq {
        let mut buf = Vec::with_capacity(codes.len() + 2 + tail.len());
        buf.push(4);
        buf.extend_from_slice(codes);
        buf.push(4);
        buf.extend_from_slice(tail);
        Seq { end: buf.len(), buf, len: codes.len() as i64, past: Default::default(), #[cfg(test)] pasts: Default::default() }
    }

    /// Its bytes: the opening 4, the codes, the closing 4 and the tail.
    #[inline]
    pub(crate) fn bytes(&self) -> &[u8] {
        &self.buf[..self.end]
    }

    /// Its memory, for [`Seq::from_fn_in`].
    pub(crate) fn into_buf(self) -> Vec<u8> {
        self.buf
    }

    /// Whether a read went past the closing 4 and beyond the tail since
    /// [`Seq::clear_past`]: with no tail, whether the answer depended on
    /// what FastGA's buffer holds there (FG-22, FG-24).
    pub(crate) fn read_past(&self) -> bool {
        self.past.get()
    }

    pub(crate) fn clear_past(&self) {
        self.past.set(false);
        #[cfg(test)]
        self.pasts.set(0);
    }

    /// Notes a read past the closing 4 that found no tail.
    #[inline]
    fn went_past(&self) {
        self.past.set(true);
        #[cfg(test)]
        self.pasts.set(self.pasts.get() + 1);
    }

    pub(crate) fn len(&self) -> i64 {
        self.len
    }

    /// Base `i`, or 4 at `-1` and at the length, then the tail.
    #[inline]
    fn at(&self, i: impl Into<i64>) -> u8 {
        let i = i.into();
        match self.bytes().get((i + 1) as usize) {
            Some(&c) => c,
            None => {
                if i > self.len {
                    self.went_past();
                }
                4
            }
        }
    }

    /// Notes a read of 4 at `i` if `at` would: outside the buffer, past the
    /// closing 4. The waves' inner loops read with [`base`] and call this
    /// only when they find a 4.
    #[inline]
    fn note_four(&self, i: impl Into<i64>) {
        let i = i.into();
        if (i + 1) as usize >= self.end && i > self.len {
            self.went_past();
        }
    }

    /// Reverses and complements it in place (`Complement_Seq`), the tail
    /// left as it is.
    pub(crate) fn complement(&mut self) {
        let s = &mut self.buf[1..=self.len as usize];
        s.reverse();
        for c in s {
            *c = 3 - *c;
        }
    }
}

/// Base `i` of a [`Seq`]'s buffer `buf`, as [`Seq::at`] but without noting
/// reads past it ([`Seq::note_four`] does, when this gives 4).
#[inline(always)]
fn base(buf: &[u8], i: impl Into<i64>) -> u8 {
    match buf.get((i.into() + 1) as usize) {
        Some(&c) => c,
        None => 4,
    }
}

/// An alignment: A `abpos..aepos` against B `bbpos..bepos`, with `diffs`
/// differences, and per 100 bases of A (from multiples of 100, or of
/// `alen % 100` on the reverse strand) the differences and B bases, as
/// pairs (`trace`).
/// Positions are 64-bit (`P`, a wave's own coordinates inside it).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Path<P = i64> {
    pub abpos: P,
    pub aepos: P,
    pub bbpos: P,
    pub bepos: P,
    pub diffs: P,
    pub trace: Vec<u16>,
}

impl<P: Copy> Path<P> {
    /// Its end points and differences, without the trace.
    pub(crate) fn clone_ends(&self) -> Path<P> {
        Path { abpos: self.abpos, aepos: self.aepos, bbpos: self.bbpos, bepos: self.bepos, diffs: self.diffs, trace: Vec::new() }
    }
}

impl<P: Into<i64>> Path<P> {
    /// In 64 bits.
    fn widen(self) -> Path {
        let Path { abpos, aepos, bbpos, bepos, diffs, trace } = self;
        Path { abpos: abpos.into(), aepos: aepos.into(), bbpos: bbpos.into(), bepos: bepos.into(), diffs: diffs.into(), trace }
    }
}

/// Which way a wave runs: forward (diagonals in descending order, runs of
/// matches up the sequences) or in reverse.
trait Way {
    const FORWARD: bool;
}
struct Forward;
struct Reverse;
impl Way for Forward {
    const FORWARD: bool = true;
}
impl Way for Reverse {
    const FORWARD: bool = false;
}

#[cfg(test)]
thread_local! {
    /// Set, this thread's waves take the scalar loop.
    pub(crate) static SCALAR: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the 32-bit waves run eight diagonals at a time (`avx2`): where
/// the CPU has AVX2 and popcnt, unless `MMAT_SCALAR` is set.
fn simd() -> bool {
    #[cfg(test)]
    if SCALAR.with(|s| s.get()) {
        return false;
    }
    #[cfg(target_arch = "x86_64")]
    {
        use std::sync::atomic::{AtomicU8, Ordering::Relaxed};
        static FOUND: AtomicU8 = AtomicU8::new(0);
        match FOUND.load(Relaxed) {
            0 => {
                let yes = std::is_x86_feature_detected!("avx2")
                    && std::is_x86_feature_detected!("popcnt")
                    && std::env::var_os("MMAT_SCALAR").is_none();
                FOUND.store(1 + yes as u8, Relaxed);
                yes
            }
            f => f == 2,
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    false
}

/// The waves in 32 bits, as FastGA's, eight diagonals at a time where the
/// CPU has AVX2.
pub(crate) mod narrow {
    use super::*;
    type C = i32;
    include!("wave/core.rs");

    /// A wave by the AVX2 loop, where [`simd`] finds it; whether it ran.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn fast<W: Way>(_w: &mut Work, _spec: &Spec, _a: &Seq, _b: &Seq, _low: C, _hgh: C, _dif: C, _run: &mut Run) -> bool {
        #[cfg(target_arch = "x86_64")]
        if simd() {
            // SAFETY: simd() found AVX2 and popcnt
            unsafe { super::avx2::wave::<W>(_w, _spec, _a, _b, _low, _hgh, _dif, _run) };
            return true;
        }
        false
    }
}

/// The waves in 64 bits, one diagonal at a time.
pub(crate) mod wide {
    use super::*;
    type C = i64;
    include!("wave/core.rs");

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn fast<W: Way>(_: &mut Work, _: &Spec, _: &Seq, _: &Seq, _: C, _: C, _: C, _: &mut Run) -> bool {
        false
    }
}

/// Working storage for the waves of either width, kept between alignments
/// (`Work_Data`).
#[derive(Default)]
pub(crate) struct Work {
    narrow: narrow::Work,
    wide: wide::Work,
}

/// The longest two buffers (with their 4s and tails) whose anti-diagonals
/// the 32-bit waves hold: a wave reads no further than a buffer's end, and
/// the room above is for the bands' sentinels and the borders.
const NARROW: i64 = i32::MAX as i64 - (1 << 20);

#[cfg(test)]
thread_local! {
    /// Set, this thread's waves are the 64-bit ones.
    pub(crate) static WIDE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether `a` and `b` take the 64-bit waves: when their buffers are too
/// long for the 32-bit ones, or `MMAT_WIDE` is set.
fn wide_for(a: &Seq, b: &Seq) -> bool {
    #[cfg(test)]
    if WIDE.with(|w| w.get()) {
        return true;
    }
    static FORCED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    (a.end + b.end) as i64 > NARROW || *FORCED.get_or_init(|| std::env::var_os("MMAT_WIDE").is_some())
}

/// `Local_Alignment`: the alignment through diagonals `low..=hgh` on
/// anti-diagonal `anti`, kept on or above diagonal `low - lbord` and on or
/// below `hgh + hbord` where those are not negative. On the reverse strand
/// (`acomp`), `a` is A complemented, and the path comes back in A's forward
/// coordinates with its trace pairs reversed. By the 32-bit waves where the
/// two fit, else the 64-bit ones (FG-16).
#[allow(clippy::too_many_arguments)]
pub(crate) fn local_alignment(
    w: &mut Work,
    spec: &Spec,
    a: &Seq,
    b: &Seq,
    acomp: bool,
    low: i64,
    hgh: i64,
    anti: i64,
    lbord: i64,
    hbord: i64,
) -> Path {
    if wide_for(a, b) {
        wide::local_alignment(&mut w.wide, spec, a, b, acomp, low, hgh, anti, lbord, hbord)
    } else {
        let n = |x: i64| x as i32;
        narrow::local_alignment(&mut w.narrow, spec, a, b, acomp, n(low), n(hgh), n(anti), n(lbord), n(hbord)).widen()
    }
}

/// Branches the tests must see taken (counted in test builds only).
#[derive(Clone, Copy, Debug)]
pub(crate) enum Branch {
    /// A wave reached the end of A, or of B, and dropped those diagonals.
    ClipA,
    ClipB,
    /// ... but its best point was not at an end, so it went on.
    MoreAgain,
    /// That check read past A's end: FG-22 with FastGA 1.2's start; with
    /// 1.5's, only from a tube that starts past it (FG-24).
    PastEndOfA,
    /// The tube's borders (`lbord`, `hbord`) stopped the band growing.
    Border,
    /// No diagonal is left (all 70 behind the best, or past an end), and
    /// the wave stops; or align.c would go on, from its sentinels outside
    /// the matrix (FG-23), where mmat stops.
    Emptied,
    EmptiedGoesOn,
    /// The band outgrew its storage.
    BandGrown,
    /// The forward path ends on a trace point's A position on another
    /// diagonal (its last pair is adjusted), with or without a pair.
    EndOnPoint,
    EndOnPointNoPair,
    /// The reverse path starts off a trace point, or on one on another
    /// diagonal.
    StartOffPoint,
    StartOnPoint,
    /// Both sides short; forward short (run again from the start); reverse
    /// short (run again from the end).
    BothShort,
    ForwardAgain,
    ReverseAgain,
}

pub(crate) const BRANCHES: usize = 15;

#[cfg(test)]
thread_local! {
    pub(crate) static CENSUS: std::cell::RefCell<[u64; BRANCHES]> =
        const { std::cell::RefCell::new([0; BRANCHES]) };
}

#[inline(always)]
fn census(_b: Branch) {
    #[cfg(test)]
    CENSUS.with(|c| c.borrow_mut()[_b as usize] += 1);
}

/// The trim test on the last 30 columns `b`.
#[inline]
fn trims(spec: &Spec, b: u64) -> bool {
    spec.table[(b & TRIM_MASK) as usize] >= 0
        && spec.table[((b >> TRIM_LEN) & TRIM_MASK) as usize] as i32 + spec.score[(b & TRIM_MASK) as usize] as i32 >= 0
}

#[cfg(test)]
mod tests {
    use std::collections::{HashMap, HashSet};
    use std::path::{Path as FsPath, PathBuf};

    use super::*;

    fn data(f: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
    }

    /// A case of bench/fastga_wave.py: its name, then the arguments.
    struct Case {
        name: String,
        acomp: bool,
        args: [i32; 5],
        freq: [f32; 4],
        corr: f64,
        a: Vec<u8>,
        b: Vec<u8>,
        /// what the buffers hold past the closing 4s, if given (after a
        /// '|' in the sequence line, as fastga_wave.c reads it)
        atail: Option<Vec<u8>>,
        btail: Option<Vec<u8>>,
    }

    impl Case {
        /// A, complemented if `acomp`, and B, as fastga_wave.c lays them out.
        fn seqs(&self) -> (Seq, Seq) {
            let mut a = Seq::with_tail(&self.a, self.atail.as_deref().unwrap_or(&[0]));
            if self.acomp {
                a.complement();
            }
            (a, Seq::with_tail(&self.b, self.btail.as_deref().unwrap_or(&[0])))
        }
    }

    /// A sequence line's bases, and those after a '|'.
    fn split(s: &[u8]) -> (Vec<u8>, Option<Vec<u8>>) {
        match s.iter().position(|&c| c == b'|') {
            Some(i) => (codes(&s[..i]), Some(codes(&s[i + 1..]))),
            None => (codes(s), None),
        }
    }

    fn codes(s: &[u8]) -> Vec<u8> {
        s.iter()
            .map(|&c| match c {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => panic!("not a base: {}", c as char),
            })
            .collect()
    }

    fn read_cases(path: &FsPath) -> Vec<Case> {
        let mut r = mmft::open(path).unwrap();
        let mut out = Vec::new();
        while let Some(ra) = r.next().unwrap() {
            let head = String::from_utf8(ra.id().to_vec()).unwrap();
            let (a, atail) = split(&ra.bases());
            let rb = r.next().unwrap().expect("a case without B");
            let (b, btail) = split(&rb.bases());
            let f: Vec<&str> = head.split(',').collect();
            assert_eq!(f.len(), 12, "{head}");
            let int = |i: usize| f[i].parse::<i32>().unwrap();
            let bits = |i: usize| f32::from_bits(u32::from_str_radix(f[i], 16).unwrap());
            out.push(Case {
                name: f[0].to_string(),
                acomp: f[1] == "1",
                args: [int(2), int(3), int(4), int(5), int(6)],
                freq: [bits(7), bits(8), bits(9), bits(10)],
                corr: f64::from_bits(u64::from_str_radix(f[11], 16).unwrap()),
                a,
                b,
                atail,
                btail,
            });
        }
        out
    }

    /// The line fastga_wave.c prints for a path.
    fn line(name: &str, p: &Path) -> String {
        let trace = if p.trace.is_empty() {
            "-".to_string()
        } else {
            p.trace.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
        };
        format!(
            "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{trace}",
            p.abpos,
            p.aepos,
            p.bbpos,
            p.bepos,
            p.diffs,
            p.trace.len()
        )
    }

    const NAMES: [&str; BRANCHES] = [
        "ClipA",
        "ClipB",
        "MoreAgain",
        "PastEndOfA",
        "Border",
        "Emptied",
        "EmptiedGoesOn",
        "BandGrown",
        "EndOnPoint",
        "EndOnPointNoPair",
        "StartOffPoint",
        "StartOnPoint",
        "BothShort",
        "ForwardAgain",
        "ReverseAgain",
    ];

    /// What a comparison found.
    struct Report {
        cases: usize,
        /// Cases where FastGA's answer is not defined (named in `undefined`:
        /// it read outside its buffers, or never finished), and how many of
        /// them differ.
        outside: (usize, usize),
        /// Cases where a wave lost every diagonal and align.c would go on
        /// (FG-23, counted by the port), and how many of them differ.
        fg23: (usize, usize),
        census: [u64; BRANCHES],
        /// Seconds in local_alignment.
        secs: f64,
    }

    impl Report {
        fn line(&self) -> String {
            format!(
                "{} cases ({:.3} s aligning); FastGA not defined in {} ({} differ); FG-23 in {} ({} differ); branches taken: {}",
                self.cases,
                self.secs,
                self.outside.0,
                self.outside.1,
                self.fg23.0,
                self.fg23.1,
                census_line(&self.census)
            )
        }
    }

    /// Runs every case and compares it with fastga_wave.c's line. Cases where
    /// FastGA's answer is not defined (it read outside its buffers or never
    /// finished, from bench/fastga_wave.sh) and FG-23's are counted apart; any
    /// other difference, and any panic, fails, and the first ten are printed.
    fn check(cases: &FsPath, expected: &FsPath, undefined: &HashSet<String>) -> Report {
        let want: HashMap<String, String> = std::fs::read_to_string(expected)
            .unwrap()
            .lines()
            .map(|l| (l.split('\t').next().unwrap().to_string(), l.to_string()))
            .collect();
        let cases = read_cases(cases);
        CENSUS.with(|c| *c.borrow_mut() = [0; BRANCHES]);
        let fg23_count = || CENSUS.with(|c| c.borrow()[Branch::EmptiedGoesOn as usize]);
        let mut work = Work::default();
        let mut spec: Option<(([u32; 4], u64), Spec)> = None;
        let (mut bad, mut outside, mut fg23, mut secs) = (Vec::new(), (0, 0), (0, 0), 0.0);
        for c in &cases {
            let key = (c.freq.map(f32::to_bits), c.corr.to_bits());
            if spec.as_ref().is_none_or(|s| s.0 != key) {
                spec = Some((key, Spec::new(c.corr, c.freq)));
            }
            let s = &spec.as_ref().unwrap().1;
            let (a, b) = c.seqs();
            let [low, hgh, anti, lbord, hbord] = c.args.map(i64::from);
            let before = fg23_count();
            let t0 = std::time::Instant::now();
            let got = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                local_alignment(&mut work, s, &a, &b, c.acomp, low, hgh, anti, lbord, hbord)
            }));
            secs += t0.elapsed().as_secs_f64();
            let (got, panicked) = match got {
                Ok(p) => (line(&c.name, &p), false),
                Err(_) => {
                    work = Work::default();
                    (format!("{}\tpanicked", c.name), true)
                }
            };
            let w = want.get(&c.name).map(String::as_str).unwrap_or("(missing)");
            let differs = got != w;
            if panicked {
                bad.push(format!("  fastga {w}\n  mmat   {got}"));
            } else if undefined.contains(&c.name) {
                outside.0 += 1;
                outside.1 += differs as usize;
            } else if fg23_count() > before {
                fg23.0 += 1;
                fg23.1 += differs as usize;
            } else if differs {
                bad.push(format!("  fastga {w}\n  mmat   {got}"));
            }
        }
        for b in bad.iter().take(10) {
            eprintln!("{b}");
        }
        let report = Report { cases: cases.len(), outside, fg23, census: CENSUS.with(|c| *c.borrow()), secs };
        eprintln!("{}", report.line());
        assert!(bad.is_empty(), "{} of {} cases differ from FastGA", bad.len(), cases.len());
        report
    }

    fn census_line(counts: &[u64; BRANCHES]) -> String {
        NAMES.iter().zip(counts).map(|(n, c)| format!("{n} {c}")).collect::<Vec<_>>().join(", ")
    }

    #[test]
    fn matches_fastga() {
        let r = check(&data("fastga_wave.fa.gz"), &data("fastga_wave.tsv"), &HashSet::new());
        assert!(r.cases >= 200, "{}", r.line());
        // every branch but those align.c never took in the fuzzing (and FG-23)
        let counts = r.census;
        for (i, c) in counts.iter().enumerate() {
            let rare = matches!(
                NAMES[i],
                "PastEndOfA" | "EmptiedGoesOn" | "EndOnPoint" | "EndOnPointNoPair" | "StartOnPoint"
            );
            assert!(rare || *c > 0, "no case takes {}: {}", NAMES[i], census_line(&counts));
        }
    }

    /// Cases from `MMAT_WAVE_CASES` against `MMAT_WAVE_EXPECTED`, with the
    /// names of those where FastGA's answer is not defined in
    /// `MMAT_WAVE_UNDEFINED` (bench/fastga_wave.sh).
    /// align.c's cases through the scalar loop, where the AVX2 one runs by
    /// default.
    #[test]
    fn matches_fastga_scalar() {
        SCALAR.with(|s| s.set(true));
        let r = check(&data("fastga_wave.fa.gz"), &data("fastga_wave.tsv"), &HashSet::new());
        SCALAR.with(|s| s.set(false));
        assert!(r.cases >= 200, "{}", r.line());
    }

    /// align.c's cases through the 64-bit waves (FG-16).
    #[test]
    fn matches_fastga_wide() {
        WIDE.with(|s| s.set(true));
        let r = check(&data("fastga_wave.fa.gz"), &data("fastga_wave.tsv"), &HashSet::new());
        WIDE.with(|s| s.set(false));
        assert!(r.cases >= 200, "{}", r.line());
    }

    /// The AVX2 waves' answers are the scalar loop's, and the 64-bit waves'
    /// (FG-16) both's (the path, whether a read went past either sequence's
    /// end, and the branches taken) on seeded random cases:
    /// homologues at 0 to 40% substitutions and up to 6% indels with flanks,
    /// unrelated pairs, sequences of 1 to 60 bases, tubes up to 100
    /// diagonals either side of a true column or anywhere, starts at the
    /// ends, both strands, and buffer tails of 0s, of codes 0 to 4, or none;
    /// and tubes at or past the ends (FG-24), whose reads run into tails
    /// that share a stretch along a diagonal, or past the buffers.
    #[test]
    fn simd_matches_scalar() {
        use crate::genome::tests::Rng;
        let mut r = Rng::new(17);
        // each kernel's working storage, kept from case to case as a
        // thread keeps it: the bands must stay equal throughout, past the
        // waves too
        let (mut wv, mut ws, mut ww) = (Work::default(), Work::default(), Work::default());
        let rand = |r: &mut Rng, n: usize| (0..n).map(|_| r.below(4) as u8).collect::<Vec<u8>>();
        let pick = |r: &mut Rng, xs: &[i32]| xs[r.below(xs.len() as u64) as usize];
        let (mut n, mut tried, mut pasts) = (0, 0, 0);
        while n < 5000 {
            tried += 1;
            let len = if r.below(5) == 0 { 1 + r.below(60) } else { 50 + r.below(3000) } as usize;
            let core = rand(&mut r, len);
            let sub = pick(&mut r, &[0, 1, 3, 5, 10, 15, 20, 30, 40]) as u64;
            let ind = pick(&mut r, &[0, 0, 2, 5, 10, 30, 60]) as u64;
            let (mut copy, mut cols) = (Vec::new(), Vec::new());
            let mut i = 0;
            while i < core.len() {
                let x = r.below(1000);
                if x < ind / 2 {
                    let k = 1 + r.below(6) as usize;
                    copy.extend(rand(&mut r, k));
                } else if x < ind {
                    i += 1 + r.below(6) as usize;
                } else {
                    let c = if r.below(100) < sub { (core[i] + 1 + r.below(3) as u8) % 4 } else { core[i] };
                    cols.push((i, copy.len()));
                    copy.push(c);
                    i += 1;
                }
            }
            if r.below(10) == 0 {
                copy = rand(&mut r, copy.len());
            }
            let flank = |r: &mut Rng| if r.below(4) == 0 { 0 } else { 1 + r.below(500) as usize };
            let (fa1, fa2, fb1, fb2) = (flank(&mut r), flank(&mut r), flank(&mut r), flank(&mut r));
            let a = [rand(&mut r, fa1), core, rand(&mut r, fa2)].concat();
            let b = [rand(&mut r, fb1), copy, rand(&mut r, fb2)].concat();
            let (alen, blen) = (a.len() as i32, b.len() as i32);
            let (x0, y0) = match r.below(10) {
                0 => (r.below(a.len() as u64 + 1) as i32, r.below(b.len() as u64 + 1) as i32),
                1 => (alen, blen),
                2 => (0, 0),
                _ if !cols.is_empty() => {
                    let (i, j) = cols[r.below(cols.len() as u64) as usize];
                    ((i + fa1) as i32, (j + fb1) as i32)
                }
                _ => continue,
            };
            let widths = [0, 0, 1, 2, 5, 10, 20, 31, 63, 100];
            let beyond = r.below(7) == 0;
            let (anti, mut low, mut hgh);
            if beyond {
                anti = alen + blen + pick(&mut r, &[-6, -2, 0, 1, 3, 10, 40]);
                let d0 = alen - blen + pick(&mut r, &[-20, -3, 0, 2, 15]);
                (low, hgh) = (d0 - pick(&mut r, &widths[..7]), d0 + pick(&mut r, &widths[..7]));
                if anti < 0 || (anti - low) >> 1 < 0 {
                    continue;
                }
            } else {
                anti = x0 + y0 + pick(&mut r, &[0, 0, 0, 1, -1, 2, -3]);
                (low, hgh) = (x0 - y0 - pick(&mut r, &widths), x0 - y0 + pick(&mut r, &widths));
                let ok = |k: i32| (anti - k) >> 1 <= blen && 0 <= ((anti - k) >> 1) + k && ((anti - k) >> 1) + k <= alen;
                while low <= hgh && !ok(low) {
                    low += 1;
                }
                while hgh >= low && (anti - hgh) >> 1 >= 0 && !ok(hgh) {
                    hgh -= 1;
                }
                if low > hgh || anti < 0 || (anti - low) >> 1 < 0 || (low..=hgh).any(|k| (anti - k) >> 1 >= 0 && !ok(k)) {
                    continue;
                }
            }
            let (lbord, hbord) = match r.below(4) {
                0 => (r.below(50) as i32, r.below(50) as i32),
                _ => (-1, -1),
            };
            let tail = |r: &mut Rng| match r.below(3) {
                0 => vec![0],
                1 => (0..1 + r.below(300)).map(|_| r.below(5) as u8).collect(),
                _ => Vec::new(),
            };
            let (ta, tb) = if beyond && r.below(3) != 0 {
                // a stretch both tails hold along some diagonal, with
                // substitutions in B's, so that runs stop and go on wave
                // after wave until one buffer ends
                let n = 200 + r.below(300) as usize;
                let s = rand(&mut r, n);
                let mut tb = s.clone();
                for c in tb.iter_mut() {
                    if r.below(100) < 5 {
                        *c = (*c + 1) % 4;
                    }
                }
                let o = r.below(40) as usize;
                let mut ta = s[o..].to_vec();
                let extra = r.below(60) as usize;
                match r.below(3) {
                    0 => tb.extend(rand(&mut r, extra)),
                    1 => ta.extend(rand(&mut r, extra)),
                    _ => {}
                }
                (ta, tb)
            } else if beyond {
                (Vec::new(), Vec::new())
            } else {
                (tail(&mut r), tail(&mut r))
            };
            let acomp = r.below(2) == 1;
            let mut sa = Seq::with_tail(&a, &ta);
            if acomp {
                sa.complement();
            }
            let sb = Seq::with_tail(&b, &tb);
            let freq = [0.2, 0.3, 0.3, 0.2];
            let spec = Spec::new(pick(&mut r, &[70, 80, 85]) as f64 / 100.0, freq);
            let go = |w: &mut Work, scalar: bool, wide: bool| {
                SCALAR.with(|s| s.set(scalar));
                WIDE.with(|s| s.set(wide));
                sa.clear_past();
                sb.clear_past();
                CENSUS.with(|c| *c.borrow_mut() = [0; BRANCHES]);
                let p = local_alignment(w, &spec, &sa, &sb, acomp, low.into(), hgh.into(), anti.into(), lbord.into(), hbord.into());
                SCALAR.with(|s| s.set(false));
                WIDE.with(|s| s.set(false));
                (p, sa.read_past(), sb.read_past(), sa.pasts.get(), sb.pasts.get(), CENSUS.with(|c| *c.borrow()))
            };
            let (v, s, wd) = (go(&mut wv, false, false), go(&mut ws, true, false), go(&mut ww, false, true));
            pasts += (v.1 || v.2) as usize;
            let case = format!("case {n}: A {alen} B {blen} tube {low}..={hgh} on {anti}, borders {lbord} {hbord}, acomp {acomp}");
            assert_eq!(v, s, "{case}");
            assert_eq!(wd, s, "{case}: the 64-bit waves");
            let (x, y) = (&wv.narrow.band, &ws.narrow.band);
            assert!(x.base == y.base && x.v == y.v && x.ha == y.ha && x.na == y.na && x.t == y.t, "case {n}: the bands differ");
            n += 1;
        }
        assert!(tried < 4 * n, "{tried} tries for {n} cases");
        assert!(pasts > 50, "{pasts} cases read past an end");
    }

    #[test]
    #[ignore]
    fn matches_fastga_more() {
        let cases = std::env::var("MMAT_WAVE_CASES").expect("MMAT_WAVE_CASES");
        let expected = std::env::var("MMAT_WAVE_EXPECTED").expect("MMAT_WAVE_EXPECTED");
        let undefined = match std::env::var("MMAT_WAVE_UNDEFINED") {
            Ok(f) => std::fs::read_to_string(f).unwrap().lines().map(String::from).collect(),
            Err(_) => HashSet::new(),
        };
        check(FsPath::new(&cases), FsPath::new(&expected), &undefined);
    }

    /// Runs one case of a file, returning mmat's line and the branches taken.
    fn run_one(file: &str, name: &str) -> (String, [u64; BRANCHES]) {
        let c = read_cases(&data(file)).into_iter().find(|c| c.name == name).unwrap();
        CENSUS.with(|c| *c.borrow_mut() = [0; BRANCHES]);
        let s = Spec::new(c.corr, c.freq);
        let (a, b) = c.seqs();
        let [low, hgh, anti, lbord, hbord] = c.args.map(i64::from);
        let p = local_alignment(&mut Work::default(), &s, &a, &b, c.acomp, low, hgh, anti, lbord, hbord);
        (line(&c.name, &p), CENSUS.with(|c| *c.borrow()))
    }

    /// FG-22 (FastGA 1.2; fixed in 1.5): with no point past the start and a
    /// diagonal at an end, align.c checks the initial best point. 1.2's lay
    /// on diagonal hgh + 1 and read one past A's closing 4 when the tube's
    /// top diagonal starts at A's end (A of 33 bases, anti-diagonal 50, top
    /// diagonal 17: A[34]); 1.5's lies on A's last base, so nothing is read
    /// past A. The answer is FastGA 1.5.2's (`fastga_wave.sh repro`, with no
    /// sanitizer report, and the same with a base or a 4 after A).
    #[test]
    fn fg22_reads_nothing_past_a() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-22");
        assert_eq!(got, "FG-22\t31\t31\t14\t14\t1\t0\t-");
        assert_eq!(census[Branch::PastEndOfA as usize], 0);
    }

    /// FG-23 (FastGA 1.2): the first wave loses every diagonal at A's end,
    /// FG-22's byte says to go on, and align.c starts the next wave from its
    /// sentinels on anti-diagonal 1, reading A 8 bytes before its start. With
    /// 1.5's start the check reads A's last base and the wave stops, which is
    /// FastGA 1.5.2's answer (with no sanitizer report); mmat's way on from
    /// the sentinels is now reached only through FG-24's stale bytes.
    #[test]
    fn fg23_stops_with_no_diagonals() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-23");
        assert_eq!(got, "FG-23\t0\t0\t41\t41\t0\t0\t-");
        assert_eq!(census[Branch::EmptiedGoesOn as usize], 0);
    }

    /// FG-23 again: there FastGA 1.2's waves from the sentinels read B before
    /// its start and never ended; 1.5.2 stops, as mmat does.
    #[test]
    fn fg23_loop_stops() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-23-loop");
        assert_eq!(got, "FG-23-loop\t0\t0\t42\t42\t0\t0\t-");
        assert_eq!(census[Branch::EmptiedGoesOn as usize], 0);
    }

    /// FG-23 a third time: there FastGA 1.2 read A far outside it (a
    /// sanitizer build crashed, FastGA's own build looped); 1.5.2 stops, as
    /// mmat does.
    #[test]
    fn fg23_crash_stops() {
        let (got, census) = run_one("fastga_wave_fg.fa", "FG-23-crash");
        assert_eq!(got, "FG-23-crash\t0\t0\t106\t106\t0\t0\t-");
        assert_eq!(census[Branch::EmptiedGoesOn as usize], 0);
    }

    /// FastGA 1.5's initial best point (align.c:420, 944): on A's
    /// (anti + hgh) >> 1, so where anti - hgh is odd it lies on diagonal
    /// hgh - 1, where 1.2's lay on hgh + 1. It is the answer when neither
    /// wave gets past the start. 400 bases of each of _P. rapae_'s and _P.
    /// napi_'s contigs around a tube where `mmat --fastga 1.5.2` answered
    /// (200, 198) and FastGA 1.5.2 (199, 199), in a call of
    /// `bench/fastga_calls.sh run` on the two (2026-12-16); the answer is
    /// fastga_wave.c's on FastGA 1.5.2.
    #[test]
    fn starts_from_fastga_15s_best_point() {
        let (got, census) = run_one("fastga_wave_fg.fa", "start-parity");
        assert_eq!(got, "start-parity\t199\t199\t199\t199\t0\t0\t-");
        assert!(census[Branch::BothShort as usize] > 0);
    }

    /// FG-24: a tube that starts past B's end (B of 200 bases, A's first 200
    /// with 6 changed; diagonals -30..30 on anti-diagonal 400, so those
    /// below -3 start at B 202 or later) reads what B's buffer holds there.
    /// With 0s or random bases the answer is the alignment of the two; where
    /// those bytes match A along diagonal -10 for 20 or 40 bases, align.c
    /// answers with alignments to B positions past its end. mmat reads the
    /// same bytes and gives fastga_wave.c's answers.
    #[test]
    fn fg24_reads_past_b_end() {
        for (name, want) in [
            ("FG-24-zero", "0\t200\t0\t200\t6\t4\t4,100,2,100"),
            ("FG-24-rand", "0\t200\t0\t200\t6\t4\t4,100,2,100"),
            ("FG-24-diag20", "201\t201\t211\t211\t0\t0\t-"),
            ("FG-24-diag40", "191\t232\t201\t242\t0\t4\t0,9,0,32"),
        ] {
            assert_eq!(run_one("fastga_wave_fg.fa", name).0, format!("{name}\t{want}"));
        }
    }

    #[test]
    fn reads_outside_the_buffer_give_4() {
        let s = Seq::with_tail(&[0, 1], &[2, 3]);
        assert_eq!((-3..6).map(|i| s.at(i)).collect::<Vec<_>>(), [4, 4, 4, 0, 1, 4, 2, 3, 4]);
        assert_eq!(s.len(), 2);
    }

    #[test]
    fn complement_twice_restores() {
        let mut s = Seq::new(&[0, 1, 2, 3, 3]);
        s.complement();
        assert_eq!(s.bytes(), [4, 0, 0, 1, 2, 3, 4, 0]);
        s.complement();
        assert_eq!(s.bytes(), [4, 0, 1, 2, 3, 3, 4, 0]);
    }

    #[test]
    fn reused_memory_reads_as_fresh() {
        // a long sequence, then a shorter one with a tail, then one with
        // none, in the same memory: each reads as if loaded alone
        let codes: Vec<u8> = (0..40).map(|i| (i * 7 % 4) as u8).collect();
        let mut mem = Vec::new();
        for (len, tail) in [(40, &[][..]), (10, &[2, 1][..]), (5, &[][..]), (12, &[3][..])] {
            let s = Seq::from_fn_in(mem, len, tail, |o| o.copy_from_slice(&codes[..len]));
            let fresh = Seq::with_tail(&codes[..len], tail);
            assert_eq!(s.bytes(), fresh.bytes());
            let reads = |x: &Seq| (-3..len as i64 + 6).map(|i| x.at(i)).collect::<Vec<_>>();
            assert_eq!(reads(&s), reads(&fresh));
            assert_eq!(s.read_past(), fresh.read_past());
            assert_eq!(wide_for(&s, &s), wide_for(&fresh, &fresh));
            mem = s.into_buf();
        }
        assert!(mem.len() >= 42);
    }
}
