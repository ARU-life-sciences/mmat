//! SAM output, and CRAM output through [mmst](https://docs.rs/mmst) with
//! the `cram` feature (on by default).
//!
//! [`Writer`] writes SAM text and `CramWriter` (with the `cram` feature) the same records as CRAM
//! 3.1, with the target genome as the reference. Both write three kinds of
//! record:
//!
//! - [`Writer::write_hit`]: a [`search`](crate::search::search) hit as
//!   blastn writes it with `-outfmt '17 SQ SR'` (the subject as the
//!   reference, with sequences): flag 0 or 16, the target position, mapping
//!   quality 255 (none), a CIGAR of `M`, `I` and `D` between hard clips, the
//!   aligned query bases in upper case (reverse-complemented for a hit on
//!   the reverse strand), and blastn's tags: `AS:i` the raw score, `EV:f`
//!   the e-value, `NM:i` the gap columns, `PI:f` the identities as a
//!   percentage of the columns without gaps, and `BS:f` the bit score.
//!   blastn's `NM` leaves out the mismatches that the SAM specification
//!   counts; mmat writes what blastn does.
//! - [`Writer::write_placement`]: the one record for a query placed by
//!   [`place`](crate::search::place). Its best hit, with soft clips so that
//!   the whole query is in the record, the same tags as a hit except that
//!   `NM:i` is the SAM specification's (mismatches and gap columns), and
//!   two of mmat's own: `XN:i`, how many places the query aligns to, and
//!   `XB:f`, the bit score of its best alignment elsewhere (left out when
//!   there is none). A query not placed is an unmapped record (flag 4) with
//!   its whole sequence, as [`Writer::write_unmapped`] writes.
//! - [`Writer::write`]: any [`Alignment`], hard-clipped as a hit, with only
//!   `NM:i` (the SAM specification's).
//! - [`align_sam`](crate::align::align_sam) and `align_cram` write genome
//!   alignments as such records, with flags for primary, secondary and
//!   supplementary records (see there).
//!
//! [`Writer::eqx`] writes CIGARs with `=` and `X` rather than `M`, and
//! [`Writer::seq`] can leave the bases out (`*`).
//!
//! Numbers are formatted as blastn's SAM has them: `EV` and `BS` as C's
//! `%g` (six significant digits), with e-values below 1e-180 as 0; `PI`
//! with two decimals, at most 99.99 unless every column is an identity.
//!
//! The header ([`Header`]) lists every target sequence, so records go out
//! as they come; or, as blastn's does, only the sequences hit, in the
//! order first hit, so that records are held back until
//! [`Writer::finish`]. Call `finish` in either case: it writes what is
//! left and flushes.
//!
//! ```
//! use mmat::{Alignment, Genome, Hit, Span, sam};
//!
//! let q = Genome::from_seqs([("q", "GGACGTTGCA")]);
//! let t = Genome::from_seqs([("t", "TTACGATGCATT")]);
//! // query 2..10 ACGTTGCA against target 2..10 ACGATGCA: one mismatch
//! let aln = Alignment::new(Span::new(0, 2, 10), Span::new(0, 2, 10), false, "3=1X4=".parse()?)?;
//! let hit = Hit { aln, score: 11, bits: 11.5, evalue: 0.0123 };
//!
//! let mut w = sam::Writer::new(Vec::new(), &t).program(sam::Program::new("mmat", "0.1.0", "mmat search q.fa t.fa"));
//! w.write_hit(&hit, &q)?;
//! let text = String::from_utf8(w.finish()?)?;
//! assert_eq!(
//!     text,
//!     "@HD\tVN:1.6\tGO:query\n@SQ\tSN:t\tLN:12\n@PG\tID:mmat\tPN:mmat\tVN:0.1.0\tCL:mmat search q.fa t.fa\n\
//!      q\t0\tt\t3\t255\t2H8M\t*\t0\t0\tACGTTGCA\t*\tAS:i:11\tEV:f:0.0123\tNM:i:0\tPI:f:87.50\tBS:f:11.5\n"
//! );
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::fs::{File, OpenOptions};
use std::io::{Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::search::Placement;
use crate::{Alignment, Error, Genome, Hit, Op, Result};

/// The program named in the header's `@PG` line.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Program {
    /// Its name (`PN`, and the `ID` of mmat's own headers).
    pub name: String,
    /// Its version (`VN`).
    pub version: String,
    /// The command line it was run with (`CL`); tabs and line breaks are
    /// written as spaces.
    pub command_line: String,
}

impl Program {
    /// A program line.
    pub fn new(name: impl Into<String>, version: impl Into<String>, command_line: impl Into<String>) -> Program {
        Program { name: name.into(), version: version.into(), command_line: command_line.into() }
    }
}

/// Which header a [`Writer`] writes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Header {
    /// mmat's: `@HD VN:1.6 GO:query`, an `@SQ` line for every target
    /// sequence in the genome's order, and `@PG` if a [`Program`] is set.
    /// It is written before the first record, and records are written as
    /// they come.
    #[default]
    All,
    /// blastn's: `@HD VN:1.2 GO:query`, `@SQ` lines only for the target
    /// sequences hit, in the order first hit, and `@PG` with blastn's
    /// fields. Records are held until [`Writer::finish`] (in memory, then
    /// in an unlinked temp file), which writes the header and then them;
    /// with no records it writes nothing at all, as blastn does.
    Blastn,
}

// BAM's CIGAR operation codes
const M: u8 = 0;
const I: u8 = 1;
const D: u8 = 2;
const S: u8 = 4;
const H: u8 = 5;
const EQ: u8 = 7;
const X: u8 = 8;
const OP_LETTERS: &[u8; 9] = b"MIDNSHP=X";

/// A tag's value: an integer, or a real number kept as the text written.
enum Val {
    Int(i64),
    Real(String),
}

/// One record's fields, made once and written as SAM text or CRAM.
struct Rec<'q> {
    name: &'q str,
    flag: u16,
    /// Target sequence and 1-based position; `None` when unmapped.
    at: Option<(usize, u64)>,
    mapq: u8,
    cigar: Vec<(u8, u64)>,
    seq: Vec<u8>,
    tags: Vec<([u8; 2], Val)>,
}

/// How records are written: CIGARs with `=` and `X` or with `M`, and
/// with the bases or without.
#[derive(Clone, Copy)]
struct Style {
    eqx: bool,
    seq: bool,
}

impl Default for Style {
    fn default() -> Style {
        Style { eqx: false, seq: true }
    }
}

/// What a genome alignment's record is among its query sequence's: SAM
/// wants one primary record a query, the rest secondary (`0x100`) or
/// supplementary (`0x800`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Role {
    Primary,
    Secondary,
    Supplementary,
}

impl Role {
    fn flag(self) -> u16 {
        match self {
            Role::Primary => 0,
            Role::Secondary => 0x100,
            Role::Supplementary => 0x800,
        }
    }
}

/// How the query outside the alignment shows in a record.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Clip {
    /// Hard clips; only the aligned bases are in SEQ.
    Hard,
    /// Soft clips; the whole query is in SEQ.
    Soft,
}

/// The complement of an upper-case IUPAC nucleotide letter (other letters
/// are their own).
pub(crate) fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    }
}

/// C's `%g`: six significant digits, fixed notation for exponents from -4
/// to 5 and scientific outside, trailing zeros dropped. How blastn's SAM
/// writes e-values and bit scores (`NStr::DoubleToString` with no
/// precision).
pub(crate) fn c_g(x: f64) -> String {
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    if !x.is_finite() {
        return if x.is_nan() {
            "nan"
        } else if x > 0.0 {
            "inf"
        } else {
            "-inf"
        }
        .to_string();
    }
    // the exponent after rounding to six digits decides the notation
    let sci = format!("{x:.5e}");
    let (mantissa, e) = sci.split_once('e').expect("{:e} has an exponent");
    let exp: i32 = e.parse().expect("{:e} has a numeric exponent");
    let trim = |s: &str| -> String {
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() }
    };
    if (-4..6).contains(&exp) {
        trim(&format!("{x:.*}", (5 - exp) as usize))
    } else {
        format!("{}e{}{:02}", trim(mantissa), if exp < 0 { '-' } else { '+' }, exp.unsigned_abs())
    }
}

/// An e-value as blastn's alignments hold it: 0 below 1e-180
/// (`SMALLEST_EVALUE` in BLAST+'s blast_seqalign.cpp), else as computed.
fn evalue(e: f64) -> String {
    c_g(if e < 1.0e-180 { 0.0 } else { e })
}

/// Percent identity as blastn's SAM has it: 100 when every column without
/// a gap is an identity, otherwise at most 99.99, with two decimals.
fn pident(identities: u64, columns: u64) -> String {
    let pi = if identities == columns { 100.0 } else { (100.0 * identities as f64 / columns as f64).min(99.99) };
    format!("{pi:.2}")
}

impl<'q> Rec<'q> {
    /// A mapped record for `aln`, and its counts.
    fn mapped(aln: &Alignment, query: &'q Genome, target: &Genome, clip: Clip, style: Style) -> (Rec<'q>, crate::Counts) {
        let q = &aln.query;
        let qlen = query.seq_len(q.seq);
        // the clips in the record's order: the query reverse-complemented
        // for a reverse alignment
        let (front, back) = if aln.reverse { (qlen - q.end, q.start) } else { (q.start, qlen - q.end) };
        let op = if clip == Clip::Hard { H } else { S };
        let path = aln.cigar(query, target);
        let mut cigar: Vec<(u8, u64)> = Vec::with_capacity(path.len() + 2);
        if front > 0 {
            cigar.push((op, front));
        }
        for (o, n) in path.iter() {
            let c = match o {
                Op::Match if style.eqx => EQ,
                Op::Mismatch if style.eqx => X,
                Op::Match | Op::Mismatch => M,
                Op::Insertion => I,
                Op::Deletion => D,
            };
            match cigar.last_mut() {
                Some((last, len)) if *last == c => *len += n,
                _ => cigar.push((c, n)),
            }
        }
        if back > 0 {
            cigar.push((op, back));
        }
        let mut seq = Vec::new();
        match clip {
            _ if !style.seq => {}
            Clip::Hard => query.letters(q.seq, q.start, q.end, &mut seq),
            Clip::Soft => query.letters(q.seq, 0, qlen, &mut seq),
        }
        seq.make_ascii_uppercase();
        if aln.reverse {
            seq.reverse();
            for b in &mut seq {
                *b = complement(*b);
            }
        }
        let rec = Rec {
            name: query.name(q.seq),
            flag: if aln.reverse { 16 } else { 0 },
            at: Some((aln.target.seq, aln.target.start + 1)),
            mapq: 255,
            cigar,
            seq,
            tags: Vec::new(),
        };
        (rec, path.counts())
    }

    /// A hit as blastn writes it.
    fn hit(hit: &Hit, query: &'q Genome, target: &Genome, style: Style) -> Rec<'q> {
        let (mut r, n) = Rec::mapped(&hit.aln, query, target, Clip::Hard, style);
        r.tags = vec![
            (*b"AS", Val::Int(hit.score as i64)),
            (*b"EV", Val::Real(evalue(hit.evalue))),
            (*b"NM", Val::Int((n.insertions + n.deletions) as i64)),
            (*b"PI", Val::Real(pident(n.matches, n.matches + n.mismatches))),
            (*b"BS", Val::Real(c_g(hit.bits))),
        ];
        r
    }

    /// Any alignment: hard clips and `NM`, flagged as `role` says.
    fn alignment(aln: &Alignment, role: Role, query: &'q Genome, target: &Genome, style: Style) -> Rec<'q> {
        let (mut r, n) = Rec::mapped(aln, query, target, Clip::Hard, style);
        r.flag |= role.flag();
        r.tags = vec![(*b"NM", Val::Int(n.diffs() as i64))];
        r
    }

    /// A query with no alignment: flag 4 and its whole sequence.
    fn unmapped(seq: usize, query: &'q Genome, style: Style) -> Rec<'q> {
        let mut s = Vec::new();
        if style.seq {
            query.letters(seq, 0, query.seq_len(seq), &mut s);
        }
        s.make_ascii_uppercase();
        Rec { name: query.name(seq), flag: 4, at: None, mapq: 0, cigar: Vec::new(), seq: s, tags: Vec::new() }
    }

    /// A placement: its best hit soft-clipped, or unmapped.
    fn placement(seq: usize, pl: &Placement, query: &'q Genome, target: &Genome, style: Style) -> Rec<'q> {
        let Some(best) = &pl.best else {
            return Rec::unmapped(seq, query, style);
        };
        let (mut r, n) = Rec::mapped(&best.aln, query, target, Clip::Soft, style);
        r.tags = vec![
            (*b"AS", Val::Int(best.score as i64)),
            (*b"EV", Val::Real(evalue(best.evalue))),
            (*b"NM", Val::Int(n.diffs() as i64)),
            (*b"PI", Val::Real(pident(n.matches, n.matches + n.mismatches))),
            (*b"BS", Val::Real(c_g(best.bits))),
            (*b"XN", Val::Int(pl.places as i64)),
        ];
        if let Some(next) = &pl.next {
            r.tags.push((*b"XB", Val::Real(c_g(next.bits))));
        }
        r
    }

    /// Appends the record as a SAM line.
    fn sam(&self, target: &Genome, out: &mut Vec<u8>) {
        let _ = write!(out, "{}\t{}\t", self.name, self.flag);
        match self.at {
            Some((s, pos)) => {
                let _ = write!(out, "{}\t{pos}", target.name(s));
            }
            None => out.extend_from_slice(b"*\t0"),
        }
        let _ = write!(out, "\t{}\t", self.mapq);
        if self.cigar.is_empty() {
            out.push(b'*');
        }
        for &(op, n) in &self.cigar {
            let _ = write!(out, "{n}");
            out.push(OP_LETTERS[op as usize]);
        }
        out.extend_from_slice(b"\t*\t0\t0\t");
        if self.seq.is_empty() {
            out.push(b'*');
        }
        out.extend_from_slice(&self.seq);
        out.extend_from_slice(b"\t*");
        for (k, v) in &self.tags {
            out.push(b'\t');
            out.extend_from_slice(k);
            let _ = match v {
                Val::Int(i) => write!(out, ":i:{i}"),
                Val::Real(s) => write!(out, ":f:{s}"),
            };
        }
        out.push(b'\n');
    }
}

/// The header text.
fn header_text(target: &Genome, seqs: impl Iterator<Item = usize>, program: Option<&Program>, blastn: bool) -> String {
    use std::fmt::Write as _;
    let mut h = String::from(if blastn { "@HD\tVN:1.2\tGO:query\n" } else { "@HD\tVN:1.6\tGO:query\n" });
    for s in seqs {
        let _ = writeln!(h, "@SQ\tSN:{}\tLN:{}", target.name(s), target.seq_len(s));
    }
    if let Some(p) = program {
        let id = if blastn || p.name.is_empty() { "0" } else { &p.name };
        // blastn's order is CSAM_Formatter::Flush's: ID, then VN, CL and PN
        // when set
        let fields: [(&str, &str); 4] = if blastn {
            [("ID", id), ("VN", &p.version), ("CL", &p.command_line), ("PN", &p.name)]
        } else {
            [("ID", id), ("PN", &p.name), ("VN", &p.version), ("CL", &p.command_line)]
        };
        h.push_str("@PG");
        for (tag, v) in fields {
            if !v.is_empty() {
                let _ = write!(h, "\t{tag}:{}", v.replace(['\t', '\n', '\r'], " "));
            }
        }
        h.push('\n');
    }
    h
}

/// How many bytes of held records stay in memory before they go to a temp
/// file.
const HOLD: usize = 64 << 20;

/// Records held until the header can be written: in memory, and past
/// [`HOLD`] bytes in a temp file, unlinked as soon as it is made so that
/// nothing is left behind.
struct Held {
    mem: Vec<u8>,
    file: Option<File>,
    any: bool,
    /// [`HOLD`], less in tests.
    limit: usize,
}

impl Default for Held {
    fn default() -> Held {
        Held { mem: Vec::new(), file: None, any: false, limit: HOLD }
    }
}

impl Held {
    /// Holds `line`; past the limit, everything held goes to a temp file in
    /// `dir` (or [`std::env::temp_dir`]).
    fn push(&mut self, line: &[u8], dir: Option<&Path>) -> Result<()> {
        self.any = true;
        self.mem.extend_from_slice(line);
        if self.mem.len() >= self.limit {
            let dir = dir.map_or_else(std::env::temp_dir, Path::to_path_buf);
            if self.file.is_none() {
                self.file = Some(temp_file(&dir)?);
            }
            let f = self.file.as_mut().expect("made above");
            f.write_all(&self.mem).map_err(|e| Error::io(&dir, e))?;
            self.mem.clear();
        }
        Ok(())
    }

    /// Writes everything held to `out`, in order.
    fn copy_to(&mut self, out: &mut impl Write) -> Result<()> {
        if let Some(f) = &mut self.file {
            f.seek(SeekFrom::Start(0)).map_err(|e| Error::io("the temp file of held SAM records", e))?;
            let mut r = std::io::BufReader::with_capacity(1 << 20, f);
            std::io::copy(&mut r, out)?;
        }
        out.write_all(&self.mem)?;
        Ok(())
    }
}

/// A new temp file in `dir`, already unlinked.
fn temp_file(dir: &Path) -> Result<File> {
    static N: AtomicU64 = AtomicU64::new(0);
    loop {
        let path = dir.join(format!("mmat-sam-{}-{}.tmp", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
        match OpenOptions::new().read(true).write(true).create_new(true).open(&path) {
            Ok(f) => {
                let _ = std::fs::remove_file(&path);
                return Ok(f);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(Error::io(path, e)),
        }
    }
}

/// Writes SAM text: a header, then records. See the [module](self) for the
/// records and [`Header`] for the headers.
pub struct Writer<'a, W: Write> {
    out: W,
    target: &'a Genome,
    program: Option<Program>,
    header: Header,
    temp_dir: Option<PathBuf>,
    style: Style,
    started: bool,
    seen: Vec<bool>,
    order: Vec<usize>,
    held: Held,
    line: Vec<u8>,
}

impl<'a, W: Write> Writer<'a, W> {
    /// A writer of alignments to sequences of `target`, with mmat's header
    /// ([`Header::All`]) and no `@PG` line. Give it a buffered writer: it
    /// writes a line at a time.
    pub fn new(out: W, target: &'a Genome) -> Writer<'a, W> {
        Writer {
            out,
            target,
            program: None,
            header: Header::All,
            temp_dir: None,
            style: Style::default(),
            started: false,
            seen: vec![false; target.len()],
            order: Vec::new(),
            held: Held::default(),
            line: Vec::new(),
        }
    }

    /// Names `program` in an `@PG` line.
    pub fn program(mut self, program: Program) -> Self {
        self.program = Some(program);
        self
    }

    /// Writes `header` (see [`Header`]).
    pub fn header(mut self, header: Header) -> Self {
        self.header = header;
        self
    }

    /// Writes CIGARs with `=` and `X` (minimap2's `--eqx`) rather than `M`
    /// [default: `M`, as blastn's SAM has it].
    pub fn eqx(mut self, eqx: bool) -> Self {
        self.style.eqx = eqx;
        self
    }

    /// Writes the bases in SEQ, or with `false` leaves them out (`*`)
    /// [default: the bases].
    pub fn seq(mut self, seq: bool) -> Self {
        self.style.seq = seq;
        self
    }

    /// Where held records go past 64 MiB with [`Header::Blastn`]
    /// [default: [`std::env::temp_dir`], so `$TMPDIR`].
    pub fn temp_dir(mut self, dir: impl Into<PathBuf>) -> Self {
        self.temp_dir = Some(dir.into());
        self
    }

    /// Writes a hit of a sequence of `query`, as blastn does.
    pub fn write_hit(&mut self, hit: &Hit, query: &Genome) -> Result<()> {
        let r = Rec::hit(hit, query, self.target, self.style);
        self.put(&r)
    }

    /// Writes the record for sequence `seq` of `query` placed as `placement`
    /// says: its best hit, or unmapped.
    pub fn write_placement(&mut self, seq: usize, placement: &Placement, query: &Genome) -> Result<()> {
        let r = Rec::placement(seq, placement, query, self.target, self.style);
        self.put(&r)
    }

    /// Writes an alignment of a sequence of `query`, with `NM` as its only
    /// tag.
    pub fn write(&mut self, aln: &Alignment, query: &Genome) -> Result<()> {
        let r = Rec::alignment(aln, Role::Primary, query, self.target, self.style);
        self.put(&r)
    }

    /// Writes sequence `seq` of `query` as unmapped.
    pub fn write_unmapped(&mut self, seq: usize, query: &Genome) -> Result<()> {
        let r = Rec::unmapped(seq, query, self.style);
        self.put(&r)
    }

    fn put(&mut self, r: &Rec) -> Result<()> {
        self.line.clear();
        r.sam(self.target, &mut self.line);
        match self.header {
            Header::All => {
                self.start()?;
                self.out.write_all(&self.line)?;
            }
            Header::Blastn => {
                if let Some((s, _)) = r.at
                    && !self.seen[s]
                {
                    self.seen[s] = true;
                    self.order.push(s);
                }
                self.held.push(&self.line, self.temp_dir.as_deref())?;
            }
        }
        Ok(())
    }

    /// Writes mmat's header if not yet written.
    fn start(&mut self) -> Result<()> {
        if !self.started {
            let h = header_text(self.target, 0..self.target.len(), self.program.as_ref(), false);
            self.out.write_all(h.as_bytes())?;
            self.started = true;
        }
        Ok(())
    }

    /// Writes what is left (with [`Header::Blastn`], the header and every
    /// record), flushes, and gives back the writer underneath.
    pub fn finish(mut self) -> Result<W> {
        match self.header {
            Header::All => self.start()?,
            Header::Blastn => {
                if self.held.any {
                    let h = header_text(self.target, self.order.iter().copied(), self.program.as_ref(), true);
                    self.out.write_all(h.as_bytes())?;
                    self.held.copy_to(&mut self.out)?;
                }
            }
        }
        self.out.flush()?;
        Ok(self.out)
    }
}

/// A writer of genome alignments' records: [`Writer`] or `CramWriter`.
pub(crate) trait Sink {
    /// The genome the records' positions are on.
    fn target(&self) -> &Genome;
    /// Writes `aln`, of a sequence of `query`, flagged as `role` says.
    fn put_role(&mut self, aln: &Alignment, role: Role, query: &Genome) -> Result<()>;
}

impl<W: Write> Sink for Writer<'_, W> {
    fn target(&self) -> &Genome {
        self.target
    }

    fn put_role(&mut self, aln: &Alignment, role: Role, query: &Genome) -> Result<()> {
        let r = Rec::alignment(aln, role, query, self.target, self.style);
        self.put(&r)
    }
}

#[cfg(feature = "cram")]
pub use cram::CramWriter;

#[cfg(feature = "cram")]
mod cram {
    use std::collections::HashSet;
    use std::io::Write;
    use std::sync::{Arc, OnceLock};

    use super::{Program, Rec, Role, Sink, Style, Val, header_text};
    use crate::search::Placement;
    use crate::{Alignment, Error, Genome, Hit, Result};

    /// Records in a CRAM container (htslib's default slice).
    const BATCH: usize = 10_000;

    /// An mmst error as mmat's: writing output failed.
    fn cram_err(e: mmst::Error) -> Error {
        Error::Write(std::io::Error::other(e))
    }

    /// The target genome as mmst's reference: upper-case letters, whole
    /// sequences kept once made (the encoder compares every read with its
    /// sequence, and slices of unsorted records span many sequences).
    struct GenomeRef<'a> {
        g: &'a Genome,
        whole: Vec<OnceLock<Arc<Vec<u8>>>>,
    }

    impl GenomeRef<'_> {
        fn seq(&self, name: &str) -> mmst::Result<usize> {
            self.g.find(name).ok_or_else(|| mmst::Error::Reference(format!("no sequence {name} in the genome")))
        }
    }

    impl mmst::Reference for GenomeRef<'_> {
        fn fetch(&self, name: &str, start: u64, end: u64, out: &mut Vec<u8>) -> mmst::Result<()> {
            let s = self.seq(name)?;
            let end = end.min(self.g.seq_len(s));
            if start >= end {
                return Ok(());
            }
            if let Some(w) = self.whole[s].get() {
                out.extend_from_slice(&w[start as usize..end as usize]);
            } else {
                let n = out.len();
                self.g.letters(s, start, end, out);
                out[n..].make_ascii_uppercase();
            }
            Ok(())
        }

        fn sequence(&self, name: &str, _len: u64) -> mmst::Result<Arc<Vec<u8>>> {
            let s = self.seq(name)?;
            let w = self.whole[s].get_or_init(|| {
                let mut v = Vec::with_capacity(self.g.seq_len(s) as usize);
                self.g.letters(s, 0, self.g.seq_len(s), &mut v);
                v.make_ascii_uppercase();
                Arc::new(v)
            });
            Ok(w.clone())
        }
    }

    impl Rec<'_> {
        /// The record as mmst's, tags in BAM's binary layout as samtools
        /// would store them from the SAM text: integers in the smallest
        /// type that holds them, reals as single-precision floats.
        fn cram(&self) -> Result<mmst::Record> {
            let mut r = mmst::Record { mapq: self.mapq, mate_ref: -1, next_frag: -1, read_group: -1, ..Default::default() };
            r.flag = self.flag;
            r.name = self.name.as_bytes().to_vec();
            let mut ref_len = 0i64;
            for &(op, n) in &self.cigar {
                if n >= 1 << 28 {
                    return Err(Error::invalid(format!("{}: a CIGAR run of {n} is too long for CRAM", self.name)));
                }
                r.cigar.push((n as u32) << 4 | op as u32);
                if matches!(op, super::M | super::D | super::EQ | super::X) {
                    ref_len += n as i64;
                }
            }
            match self.at {
                Some((s, pos)) => {
                    r.ref_id = s as i32;
                    r.pos = pos as i64;
                    r.end = pos as i64 + ref_len - 1;
                }
                None => {
                    r.ref_id = -1;
                    r.pos = 0;
                    r.end = 0;
                }
            }
            r.seq = self.seq.clone();
            for (k, v) in &self.tags {
                r.aux.extend_from_slice(k);
                match v {
                    // htslib's sam_parse1
                    &Val::Int(x) => {
                        if x < 0 {
                            if x >= i8::MIN as i64 {
                                r.aux.push(b'c');
                                r.aux.push(x as i8 as u8);
                            } else if x >= i16::MIN as i64 {
                                r.aux.push(b's');
                                r.aux.extend_from_slice(&(x as i16).to_le_bytes());
                            } else {
                                r.aux.push(b'i');
                                r.aux.extend_from_slice(&(x as i32).to_le_bytes());
                            }
                        } else if x <= u8::MAX as i64 {
                            r.aux.push(b'C');
                            r.aux.push(x as u8);
                        } else if x <= u16::MAX as i64 {
                            r.aux.push(b'S');
                            r.aux.extend_from_slice(&(x as u16).to_le_bytes());
                        } else {
                            r.aux.push(b'I');
                            r.aux.extend_from_slice(&(x as u32).to_le_bytes());
                        }
                    }
                    Val::Real(s) => {
                        let f = s.parse::<f64>().unwrap_or(f64::NAN) as f32;
                        r.aux.push(b'f');
                        r.aux.extend_from_slice(&f.to_le_bytes());
                    }
                }
            }
            Ok(r)
        }
    }

    /// Writes the records [`Writer`](super::Writer) writes as CRAM 3.1,
    /// with the target genome as the reference, through
    /// [mmst](https://docs.rs/mmst). The header is mmat's
    /// ([`Header::All`](super::Header::All)): every target sequence, in
    /// order. Records are not sorted (they come by query), so a container's
    /// reads lie on many sequences, and the writer keeps the letters of
    /// each target sequence a read lands on, a byte a base. Containers of
    /// 10,000 records are encoded on [`CramWriter::threads`] threads.
    ///
    /// Reals in tags (`EV`, `PI`, `BS`, `XB`) are single-precision floats
    /// in CRAM, as in BAM: e-values below about 1e-38 read back as 0, as
    /// they do when samtools converts the SAM.
    ///
    /// Read it back with the genome: `samtools view -T genome.fa out.cram`
    /// (samtools needs the FASTA plain or bgzipped), or `mmst view`.
    pub struct CramWriter<'a, W: Write> {
        out: Option<W>,
        w: Option<mmst::write::Writer<W>>,
        target: &'a Genome,
        reference: GenomeRef<'a>,
        program: Option<Program>,
        header: mmst::SamHeader,
        enc: mmst::write::Encoder,
        learned: bool,
        batch: Vec<mmst::Record>,
        pending: Vec<Vec<mmst::Record>>,
        threads: usize,
        style: Style,
    }

    impl<'a, W: Write> CramWriter<'a, W> {
        /// A writer of alignments to sequences of `target`, which is also
        /// the reference. Its sequence names must differ (a CRAM's
        /// reference sequences are found by name).
        pub fn new(out: W, target: &'a Genome) -> Result<CramWriter<'a, W>> {
            let mut names = HashSet::with_capacity(target.len());
            for s in 0..target.len() {
                if !names.insert(target.name(s)) {
                    return Err(Error::invalid(format!(
                        "CRAM output needs distinct sequence names in the genome; '{}' is there twice",
                        target.name(s)
                    )));
                }
            }
            Ok(CramWriter {
                out: Some(out),
                w: None,
                target,
                reference: GenomeRef { g: target, whole: (0..target.len()).map(|_| OnceLock::new()).collect() },
                program: None,
                header: mmst::SamHeader::parse(""),
                enc: mmst::write::Encoder::new(mmst::write::Options::default()),
                learned: false,
                batch: Vec::new(),
                pending: Vec::new(),
                threads: 0,
                style: Style::default(),
            })
        }

        /// Names `program` in an `@PG` line.
        pub fn program(mut self, program: Program) -> Self {
            self.program = Some(program);
            self
        }

        /// Writes the bases, or with `false` leaves them out (CRAM's unknown
        /// bases; readers give `*`) [default: the bases]. CRAM keeps no `=`
        /// or `X` in CIGARs: readers give `M`.
        pub fn seq(mut self, seq: bool) -> Self {
            self.style.seq = seq;
            self
        }

        /// Encodes containers on this many threads (0, the default, means
        /// [`default_threads`](crate::default_threads)). The file is the
        /// same at any number.
        pub fn threads(mut self, threads: usize) -> Self {
            self.threads = threads;
            self
        }

        /// Writes a hit of a sequence of `query`, as
        /// [`Writer::write_hit`](super::Writer::write_hit).
        pub fn write_hit(&mut self, hit: &Hit, query: &Genome) -> Result<()> {
            let r = Rec::hit(hit, query, self.target, self.style).cram()?;
            self.put(r)
        }

        /// Writes a placement, as
        /// [`Writer::write_placement`](super::Writer::write_placement).
        pub fn write_placement(&mut self, seq: usize, placement: &Placement, query: &Genome) -> Result<()> {
            let r = Rec::placement(seq, placement, query, self.target, self.style).cram()?;
            self.put(r)
        }

        /// Writes an alignment, as [`Writer::write`](super::Writer::write).
        pub fn write(&mut self, aln: &Alignment, query: &Genome) -> Result<()> {
            let r = Rec::alignment(aln, Role::Primary, query, self.target, self.style).cram()?;
            self.put(r)
        }

        /// Writes sequence `seq` of `query` as unmapped.
        pub fn write_unmapped(&mut self, seq: usize, query: &Genome) -> Result<()> {
            let r = Rec::unmapped(seq, query, self.style).cram()?;
            self.put(r)
        }

        fn put(&mut self, r: mmst::Record) -> Result<()> {
            self.batch.push(r);
            if self.batch.len() == BATCH {
                self.pending.push(std::mem::take(&mut self.batch));
                if !self.learned || self.pending.len() >= crate::par::resolve(self.threads) {
                    self.encode()?;
                }
            }
            Ok(())
        }

        /// Writes the header if not yet written.
        fn start(&mut self) -> Result<()> {
            if self.w.is_none() {
                let text = header_text(self.target, 0..self.target.len(), self.program.as_ref(), false);
                self.header = mmst::SamHeader::parse(&text);
                let out = self.out.take().expect("the output is there until the header is written");
                self.w = Some(mmst::write::Writer::new(out, &self.header).map_err(cram_err)?);
            }
            Ok(())
        }

        /// Encodes and writes the pending containers: the first alone, as
        /// the encoder learns from it which codecs suit each block, then the
        /// rest at once on threads.
        fn encode(&mut self) -> Result<()> {
            self.start()?;
            let mut pending = std::mem::take(&mut self.pending).into_iter();
            let w = self.w.as_mut().expect("started");
            let (header, reference) = (&self.header, &self.reference);
            if !self.learned {
                let Some(first) = pending.next() else { return Ok(()) };
                w.write(self.enc.learn(&first, header, Some(reference)).map_err(cram_err)?).map_err(cram_err)?;
                self.learned = true;
            }
            let rest: Vec<Vec<mmst::Record>> = pending.collect();
            let enc = &self.enc;
            let encoded: Vec<mmst::Result<mmst::write::Encoded>> = std::thread::scope(|s| {
                let handles: Vec<_> =
                    rest.iter().map(|recs| s.spawn(move || enc.encode(recs, header, Some(reference)))).collect();
                handles.into_iter().map(|h| h.join().expect("encoding a CRAM container panicked")).collect()
            });
            for e in encoded {
                w.write(e.map_err(cram_err)?).map_err(cram_err)?;
            }
            Ok(())
        }

        /// Encodes and writes what is left, and ends the file.
        pub fn finish(mut self) -> Result<()> {
            if !self.batch.is_empty() {
                self.pending.push(std::mem::take(&mut self.batch));
            }
            self.start()?;
            self.encode()?;
            self.w.take().expect("started").finish().map_err(cram_err)?;
            Ok(())
        }
    }

    impl<W: Write> Sink for CramWriter<'_, W> {
        fn target(&self) -> &Genome {
            self.target
        }

        fn put_role(&mut self, aln: &Alignment, role: Role, query: &Genome) -> Result<()> {
            let r = Rec::alignment(aln, role, query, self.target, self.style).cram()?;
            self.put(r)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Span;

    /// Expected strings from C's printf("%g") (checked with Python's
    /// %-formatting, which is C's).
    #[test]
    fn g_as_c_writes_it() {
        for (x, s) in [
            (0.0, "0"),
            (3.48292e-76, "3.48292e-76"),
            (2.197963e-72, "2.19796e-72"),
            (285.3174, "285.317"),
            (169.0, "169"),
            (70.716, "70.716"),
            (1611.6949, "1611.69"),
            (0.0123, "0.0123"),
            (1e-5, "1e-05"),
            (0.0001, "0.0001"),
            (123456.0, "123456"),
            (1234567.0, "1.23457e+06"),
            (999999.5, "1e+06"),
            (1e100, "1e+100"),
            (2.5e-300, "2.5e-300"),
        ] {
            assert_eq!(c_g(x), s, "%g of {x}");
        }
    }

    #[test]
    fn percent_identity_as_blastn() {
        assert_eq!(pident(10, 10), "100.00");
        assert_eq!(pident(9999, 10000), "99.99");
        assert_eq!(pident(99999, 100000), "99.99"); // 99.999 capped, not 100.00
        assert_eq!(pident(267, 311), "85.85");
        assert_eq!(pident(0, 5), "0.00");
    }

    /// Records held past the limit go to a temp file and come back in
    /// order, after blastn's header (the sequences in the order hit).
    #[test]
    fn held_records_spill_and_come_back_in_order() {
        let t = Genome::from_seqs([("t1", "ACGTACGTAC"), ("t2", "GGACGTACGT")]);
        let q = Genome::from_seqs([("q", "ACGTACGT")]);
        let alns: Vec<Alignment> = (0..60)
            .map(|i| {
                let (seq, start) = if i % 3 == 0 { (0, 0) } else { (1, 2) };
                Alignment::new(Span::new(0, 0, 8), Span::new(seq, start, start + 8), false, "8=".parse().unwrap()).unwrap()
            })
            .collect();
        let write = |header: Header, limit: usize| {
            let mut w = Writer::new(Vec::new(), &t).header(header).temp_dir(std::env::temp_dir());
            w.held.limit = limit;
            for a in &alns {
                w.write(a, &q).unwrap();
            }
            let spilled = w.held.file.is_some();
            (String::from_utf8(w.finish().unwrap()).unwrap(), spilled)
        };
        let (held, spilled) = write(Header::Blastn, 100);
        assert!(spilled);
        let (kept, spilled) = write(Header::Blastn, HOLD);
        assert!(!spilled);
        assert_eq!(held, kept);
        assert!(held.starts_with("@HD\tVN:1.2\tGO:query\n@SQ\tSN:t1\tLN:10\n@SQ\tSN:t2\tLN:10\nq\t0\tt1\t1\t255\t8M\t"));
        let (all, _) = write(Header::All, 100);
        let records = |s: &str| s.lines().filter(|l| !l.starts_with('@')).map(String::from).collect::<Vec<_>>();
        assert_eq!(records(&held), records(&all));
        assert_eq!(records(&all).len(), 60);
        // no records: blastn's header writes nothing, mmat's its header
        assert!(Writer::new(Vec::new(), &t).header(Header::Blastn).finish().unwrap().is_empty());
        let empty = String::from_utf8(Writer::new(Vec::new(), &t).finish().unwrap()).unwrap();
        assert_eq!(empty, "@HD\tVN:1.6\tGO:query\n@SQ\tSN:t1\tLN:10\n@SQ\tSN:t2\tLN:10\n");
    }

    /// Hard and soft clips on both strands, the reverse complement of
    /// IUPAC letters, and `NM` as blastn's hits and the SAM specification
    /// have it.
    #[test]
    fn clips_strands_and_tags() {
        // query: 2 bases, then ACGRT aligned (R a mismatch), then 3 bases
        let q = Genome::from_seqs([("q", "ttACGRTggg")]);
        let t = Genome::from_seqs([("t", "CCACGATCC")]);
        let fwd = Alignment::new(Span::new(0, 2, 7), Span::new(0, 2, 7), false, "3=1X1=".parse().unwrap()).unwrap();
        let hit = Hit { aln: fwd.clone(), score: 5, bits: 9.25, evalue: 3.5e-3 };
        let line = |f: &dyn Fn(&mut Writer<Vec<u8>>)| {
            let mut w = Writer::new(Vec::new(), &t);
            f(&mut w);
            let s = String::from_utf8(w.finish().unwrap()).unwrap();
            s.lines().last().unwrap().to_string()
        };
        assert_eq!(
            line(&|w| w.write_hit(&hit, &q).unwrap()),
            "q\t0\tt\t3\t255\t2H5M3H\t*\t0\t0\tACGRT\t*\tAS:i:5\tEV:f:0.0035\tNM:i:0\tPI:f:80.00\tBS:f:9.25"
        );
        assert_eq!(line(&|w| w.write(&fwd, &q).unwrap()), "q\t0\tt\t3\t255\t2H5M3H\t*\t0\t0\tACGRT\t*\tNM:i:1");
        // the same query bases on the reverse strand: the record shows them
        // reverse-complemented (AYCGT), the clips swapped
        let t = Genome::from_seqs([("t", "CCAYCGTCC")]);
        let rev = Alignment::new(Span::new(0, 2, 7), Span::new(0, 2, 7), true, "5=".parse().unwrap()).unwrap();
        let line = |f: &dyn Fn(&mut Writer<Vec<u8>>)| {
            let mut w = Writer::new(Vec::new(), &t);
            f(&mut w);
            let s = String::from_utf8(w.finish().unwrap()).unwrap();
            s.lines().last().unwrap().to_string()
        };
        assert_eq!(line(&|w| w.write(&rev, &q).unwrap()), "q\t16\tt\t3\t255\t3H5M2H\t*\t0\t0\tAYCGT\t*\tNM:i:0");
        let pl = Placement { best: Some(Hit { aln: rev.clone(), score: 10, bits: 20.5, evalue: 1e-200 }), next: None, places: 1 };
        assert_eq!(
            line(&|w| w.write_placement(0, &pl, &q).unwrap()),
            "q\t16\tt\t3\t255\t3S5M2S\t*\t0\t0\tCCCAYCGTAA\t*\tAS:i:10\tEV:f:0\tNM:i:0\tPI:f:100.00\tBS:f:20.5\tXN:i:1"
        );
        assert_eq!(line(&|w| w.write_unmapped(0, &q).unwrap()), "q\t4\t*\t0\t0\t*\t*\t0\t0\tTTACGRTGGG\t*");
    }

    #[test]
    fn iupac_complements() {
        let s = b"ACGTRYKMBVDHSWN";
        let c: Vec<u8> = s.iter().map(|&b| complement(b)).collect();
        assert_eq!(&c, b"TGCAYRMKVBHDSWN");
    }
}
