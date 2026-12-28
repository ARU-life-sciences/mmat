//! Alignments and their parts: spans, CIGARs, counts, and search hits.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::str::FromStr;

use crate::{Error, Genome, Result};

/// A stretch of one sequence: sequence number `seq` of its [`Genome`],
/// bases `start..end`, 0-based and half-open, on the forward strand.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Span {
    /// The sequence's number in its genome.
    pub seq: usize,
    /// First base, from 0.
    pub start: u64,
    /// One past the last base.
    pub end: u64,
}

impl Span {
    /// A span of sequence `seq`, `start..end`.
    pub fn new(seq: usize, start: u64, end: u64) -> Span {
        Span { seq, start, end }
    }

    /// Number of bases.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// True if the span has no bases.
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }
}

/// One kind of alignment column.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Op {
    /// The same base in both (`=`).
    Match = 0,
    /// Different bases (`X`).
    Mismatch = 1,
    /// A base of the query, not the target (`I`).
    Insertion = 2,
    /// A base of the target, not the query (`D`).
    Deletion = 3,
}

impl Op {
    const ALL: [Op; 4] = [Op::Match, Op::Mismatch, Op::Insertion, Op::Deletion];

    /// The CIGAR letter: `=`, `X`, `I` or `D`.
    pub fn letter(self) -> char {
        b"=XID"[self as usize] as char
    }

    /// True for operations that use a query base (`=`, `X`, `I`).
    pub fn in_query(self) -> bool {
        self != Op::Deletion
    }

    /// True for operations that use a target base (`=`, `X`, `D`).
    pub fn in_target(self) -> bool {
        self != Op::Insertion
    }
}

const MAX_RUN: u64 = (1 << 30) - 1;

/// An alignment's path: runs of [`Op`]s, read along the target's forward
/// strand and the query on the strand it aligns with (the query's reverse
/// complement for an alignment to the reverse strand), as in PAF and SAM.
///
/// ```
/// use mmat::{Cigar, Op};
///
/// let mut c = Cigar::new();
/// c.push(Op::Match, 10);
/// c.push(Op::Match, 5); // joins the run before
/// c.push(Op::Mismatch, 1);
/// c.push(Op::Deletion, 2);
/// c.push(Op::Match, 4);
/// assert_eq!(c.to_string(), "15=1X2D4=");
/// assert_eq!(c.to_m_string(), "16M2D4M");
/// assert_eq!((c.query_len(), c.target_len()), (20, 22));
/// assert_eq!("15=1X2D4=".parse::<Cigar>()?, c);
///
/// let n = c.counts();
/// assert_eq!((n.matches, n.mismatches, n.deletions, n.gap_opens), (19, 1, 2, 1));
/// assert_eq!(n.columns(), 22);
/// # Ok::<(), mmat::Error>(())
/// ```
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct Cigar {
    /// run length << 2 | op
    runs: Vec<u32>,
}

impl Cigar {
    /// An empty CIGAR.
    pub fn new() -> Cigar {
        Cigar::default()
    }

    /// Adds `len` columns of `op` at the end, joining a run of the same
    /// operation there. A zero `len` adds nothing.
    pub fn push(&mut self, op: Op, mut len: u64) {
        if len == 0 {
            return;
        }
        if let Some(last) = self.runs.last_mut()
            && *last & 3 == op as u32
        {
            let room = MAX_RUN - (*last >> 2) as u64;
            let add = room.min(len);
            *last += (add as u32) << 2;
            len -= add;
        }
        while len > 0 {
            let add = len.min(MAX_RUN);
            self.runs.push((add as u32) << 2 | op as u32);
            len -= add;
        }
    }

    /// The runs, in order, as `(operation, length)`. A run longer than about
    /// a billion columns comes as several.
    pub fn iter(&self) -> impl Iterator<Item = (Op, u64)> + '_ {
        self.runs.iter().map(|&r| (Op::ALL[(r & 3) as usize], (r >> 2) as u64))
    }

    /// Number of runs.
    pub fn len(&self) -> usize {
        self.runs.len()
    }

    /// True if there are no columns.
    pub fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }

    /// Bases of the query the path covers (`=`, `X`, `I`).
    pub fn query_len(&self) -> u64 {
        self.iter().filter(|(op, _)| op.in_query()).map(|(_, n)| n).sum()
    }

    /// Bases of the target the path covers (`=`, `X`, `D`).
    pub fn target_len(&self) -> u64 {
        self.iter().filter(|(op, _)| op.in_target()).map(|(_, n)| n).sum()
    }

    /// Matches, mismatches, inserted and deleted bases, and gap openings.
    pub fn counts(&self) -> Counts {
        let mut c = Counts::default();
        let mut prev = None;
        for (op, n) in self.iter() {
            match op {
                Op::Match => c.matches += n,
                Op::Mismatch => c.mismatches += n,
                Op::Insertion => c.insertions += n,
                Op::Deletion => c.deletions += n,
            }
            if matches!(op, Op::Insertion | Op::Deletion) && prev != Some(op) {
                c.gap_opens += 1;
            }
            prev = Some(op);
        }
        c
    }

    /// The same path read from the other end (as the other strand reads
    /// it).
    pub fn reverse(&mut self) {
        self.runs.reverse();
        // a run split at MAX_RUN may now have its short part first: rejoin
        let runs = std::mem::take(&mut self.runs);
        for r in runs {
            self.push(Op::ALL[(r & 3) as usize], (r >> 2) as u64);
        }
    }

    /// The CIGAR with matches and mismatches together as `M`, as SAM's
    /// classic form and FastGA's `-pafm` write it.
    pub fn to_m_string(&self) -> String {
        let mut s = String::new();
        let mut m = 0u64;
        for (op, n) in self.iter() {
            match op {
                Op::Match | Op::Mismatch => m += n,
                _ => {
                    if m > 0 {
                        s.push_str(&format!("{m}M"));
                        m = 0;
                    }
                    s.push_str(&format!("{n}{}", op.letter()));
                }
            }
        }
        if m > 0 {
            s.push_str(&format!("{m}M"));
        }
        s
    }
}

impl fmt::Display for Cigar {
    /// The CIGAR with `=` and `X` (minimap2's `--eqx`, FastGA's `-pafx`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (op, n) in self.iter() {
            write!(f, "{n}{}", op.letter())?;
        }
        Ok(())
    }
}

impl FromStr for Cigar {
    type Err = Error;

    /// Reads a CIGAR of `=`, `X`, `I` and `D` operations. `M` is refused:
    /// it does not say which columns match.
    fn from_str(s: &str) -> Result<Cigar> {
        let bad = |msg: &str| Error::format(format!("CIGAR '{}'", s.chars().take(40).collect::<String>()), msg);
        let mut c = Cigar::new();
        let mut n: Option<u64> = None;
        for ch in s.chars() {
            if let Some(d) = ch.to_digit(10) {
                n = Some(n.unwrap_or(0).checked_mul(10).and_then(|x| x.checked_add(d as u64)).ok_or_else(|| bad("a run is too long"))?);
                continue;
            }
            let op = match ch {
                '=' => Op::Match,
                'X' => Op::Mismatch,
                'I' => Op::Insertion,
                'D' => Op::Deletion,
                'M' => return Err(bad("'M' does not say which columns match: use '=' and 'X'")),
                _ => return Err(bad(&format!("'{ch}' is not a CIGAR operation"))),
            };
            c.push(op, n.take().ok_or_else(|| bad(&format!("'{ch}' has no length")))?);
        }
        if n.is_some() {
            return Err(bad("it ends with a number"));
        }
        Ok(c)
    }
}

/// The columns of an alignment by kind.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Counts {
    /// Columns with the same base in both.
    pub matches: u64,
    /// Columns with different bases.
    pub mismatches: u64,
    /// Query bases facing a gap in the target.
    pub insertions: u64,
    /// Target bases facing a gap in the query.
    pub deletions: u64,
    /// Runs of insertions or deletions (an insertion next to a deletion is
    /// two), as BLAST's `gapopen` column counts them.
    pub gap_opens: u64,
}

impl Counts {
    /// Alignment columns: matches, mismatches and gap columns (BLAST's
    /// `length`, PAF's column 11 as minimap2 writes it).
    pub fn columns(&self) -> u64 {
        self.matches + self.mismatches + self.insertions + self.deletions
    }

    /// Edit distance: mismatches and gap columns (PAF's `NM`).
    pub fn diffs(&self) -> u64 {
        self.mismatches + self.insertions + self.deletions
    }

    /// Matches over columns (0 with no columns): BLAST's `pident` over 100.
    pub fn identity(&self) -> f64 {
        match self.columns() {
            0 => 0.0,
            n => self.matches as f64 / n as f64,
        }
    }
}

/// How an alignment's path is stored.
#[derive(Clone, Debug, PartialEq)]
enum Path {
    Cigar(Cigar),
}

/// A local alignment between a stretch of a query and a stretch of a
/// target.
///
/// Both spans are on their sequence's forward strand; `reverse` says the
/// query aligns with the target's reverse strand. The path is kept as a
/// CIGAR (for search hits) and, from the genome job on, as FastGA's
/// tracepoints, so reading it takes the two genomes, from which a path
/// stored as tracepoints is filled in.
///
/// ```
/// use mmat::{Alignment, Genome, Span};
///
/// let q = Genome::from_seqs([("q", "ACGTTGCA")]);
/// let t = Genome::from_seqs([("t", "TTACGATGCATT")]);
/// // q 0..8 ACGTTGCA against t 2..10 ACGATGCA: one mismatch
/// let a = Alignment::new(Span::new(0, 0, 8), Span::new(0, 2, 10), false, "3=1X4=".parse()?)?;
/// a.verify(&q, &t)?;
/// assert_eq!(a.counts(&q, &t).mismatches, 1);
/// assert_eq!(a.cs(&q, &t), ":3*at:4");
/// # Ok::<(), mmat::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Alignment {
    /// The stretch of the query sequence aligned.
    pub query: Span,
    /// The stretch of the target sequence aligned.
    pub target: Span,
    /// The query aligns with the target's reverse strand.
    pub reverse: bool,
    path: Path,
}

impl Alignment {
    /// An alignment with its path as a CIGAR. The CIGAR must cover exactly
    /// the two spans.
    pub fn new(query: Span, target: Span, reverse: bool, cigar: Cigar) -> Result<Alignment> {
        if query.start > query.end || target.start > target.end {
            return Err(Error::invalid(format!("an alignment span ends before it starts: {query:?}, {target:?}")));
        }
        let (ql, tl) = (cigar.query_len(), cigar.target_len());
        if ql != query.len() || tl != target.len() {
            return Err(Error::invalid(format!(
                "the CIGAR covers {ql} query and {tl} target bases, but the spans have {} and {}",
                query.len(),
                target.len()
            )));
        }
        Ok(Alignment { query, target, reverse, path: Path::Cigar(cigar) })
    }

    /// The path as a CIGAR. `query` and `target` are the genomes the
    /// alignment is between.
    pub fn cigar(&self, query: &Genome, target: &Genome) -> Cow<'_, Cigar> {
        let _ = (query, target);
        match &self.path {
            Path::Cigar(c) => Cow::Borrowed(c),
        }
    }

    /// The path, without the genomes, when the alignment stores it as a
    /// CIGAR: so far always (`Some`), for alignments from [`align`](crate::align),
    /// [`search`](crate::search), [`paf::Record::alignment`](crate::paf::Record::alignment)
    /// and [`net`](crate::net). A later version may store some paths in a
    /// form that needs the genomes to expand; for those it gives `None`, and
    /// [`Alignment::cigar`] the path.
    ///
    /// ```
    /// use mmat::paf::Record;
    /// let r: Record = "q\t20\t0\t10\t+\tt\t30\t5\t15\t9\t10\t60\tcg:Z:4=1X5=".parse()?;
    /// let a = r.alignment(0, 0)?;
    /// assert_eq!(a.path().unwrap().to_string(), "4=1X5=");
    /// # Ok::<(), mmat::Error>(())
    /// ```
    pub fn path(&self) -> Option<&Cigar> {
        Some(self.stored_cigar())
    }

    /// The path stored as a CIGAR, for code in the crate that has no genomes
    /// at hand, such as [`net`](crate::net) on PAF lines.
    pub(crate) fn stored_cigar(&self) -> &Cigar {
        match &self.path {
            Path::Cigar(c) => c,
        }
    }

    /// Matches, mismatches, gaps and gap openings.
    pub fn counts(&self, query: &Genome, target: &Genome) -> Counts {
        self.cigar(query, target).counts()
    }

    /// The bases of the query span as they align: the reverse complement
    /// for a reverse alignment (two-bit codes).
    fn query_codes(&self, query: &Genome, out: &mut Vec<u8>) {
        let q = &self.query;
        if self.reverse {
            query.codes_rc(q.seq, q.start, q.end, out);
        } else {
            query.codes(q.seq, q.start, q.end, out);
        }
    }

    /// The alignment as a short `cs` string (minimap2's `cs:Z:` tag
    /// without the prefix, FastGA's `-pafs`): `:N` for N matches, `*xy`
    /// for target base x against query base y, `+bases` for bases only in
    /// the query, `-bases` for bases only in the target, all in lower case.
    pub fn cs(&self, query: &Genome, target: &Genome) -> String {
        self.cs_form(query, target, false)
    }

    /// The alignment as a long `cs` string (minimap2's `--cs=long`,
    /// FastGA's `-pafS`): `=ACGT...` (upper case) for matches, and `*xy`,
    /// `+bases`, `-bases` (lower case) as in [`cs`](Self::cs).
    pub fn cs_long(&self, query: &Genome, target: &Genome) -> String {
        self.cs_form(query, target, true)
    }

    fn cs_form(&self, query: &Genome, target: &Genome, long: bool) -> String {
        let (mut q, mut t) = (Vec::new(), Vec::new());
        self.query_codes(query, &mut q);
        target.codes(self.target.seq, self.target.start, self.target.end, &mut t);
        let low = |c: u8| b"acgt"[c as usize] as char;
        let up = |c: u8| b"ACGT"[c as usize] as char;
        let (mut i, mut j) = (0usize, 0usize);
        let mut s = String::new();
        for (op, n) in self.cigar(query, target).iter() {
            let n = n as usize;
            match op {
                Op::Match => {
                    if long {
                        s.push('=');
                        s.extend(q[i..i + n].iter().map(|&c| up(c)));
                    } else {
                        s.push_str(&format!(":{n}"));
                    }
                    i += n;
                    j += n;
                }
                Op::Mismatch => {
                    for _ in 0..n {
                        s.push('*');
                        s.push(low(t[j]));
                        s.push(low(q[i]));
                        i += 1;
                        j += 1;
                    }
                }
                Op::Insertion => {
                    s.push('+');
                    s.extend(q[i..i + n].iter().map(|&c| low(c)));
                    i += n;
                }
                Op::Deletion => {
                    s.push('-');
                    s.extend(t[j..j + n].iter().map(|&c| low(c)));
                    j += n;
                }
            }
        }
        s
    }

    /// Checks the path against the sequences: every `=` column has the
    /// same base in both and every `X` column different ones (as two-bit
    /// codes, so an N counts as an a). For tests, and for checking
    /// alignments made elsewhere.
    pub fn verify(&self, query: &Genome, target: &Genome) -> Result<()> {
        if self.query.end > query.seq_len(self.query.seq) || self.target.end > target.seq_len(self.target.seq) {
            return Err(Error::invalid("the alignment runs past the end of a sequence"));
        }
        let (mut q, mut t) = (Vec::new(), Vec::new());
        self.query_codes(query, &mut q);
        target.codes(self.target.seq, self.target.start, self.target.end, &mut t);
        let (mut i, mut j) = (0usize, 0usize);
        for (op, n) in self.cigar(query, target).iter() {
            for _ in 0..n {
                match op {
                    Op::Match | Op::Mismatch => {
                        if (q[i] == t[j]) != (op == Op::Match) {
                            return Err(Error::invalid(format!(
                                "column at query +{i}, target {}: '{}' but the bases are {} and {}",
                                self.target.start + j as u64,
                                op.letter(),
                                crate::genome::CODES[q[i] as usize] as char,
                                crate::genome::CODES[t[j] as usize] as char
                            )));
                        }
                        i += 1;
                        j += 1;
                    }
                    Op::Insertion => i += 1,
                    Op::Deletion => j += 1,
                }
            }
        }
        Ok(())
    }

    /// The order alignments are reported in: by query sequence, start and
    /// end, then target sequence, start and end, forward before reverse.
    pub fn cmp_position(&self, other: &Alignment) -> Ordering {
        (self.query, self.target, self.reverse).cmp(&(other.query, other.target, other.reverse))
    }
}

/// An alignment found by a search, with its scores.
#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    /// The alignment.
    pub aln: Alignment,
    /// Raw score under the search's scoring scheme.
    pub score: i32,
    /// Bit score.
    pub bits: f64,
    /// Expected number of hits this good by chance.
    pub evalue: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_long_runs_split_and_rejoin() {
        let mut c = Cigar::new();
        c.push(Op::Match, MAX_RUN + 5);
        c.push(Op::Insertion, 1);
        assert_eq!(c.len(), 3);
        assert_eq!(c.query_len(), MAX_RUN + 6);
        c.reverse();
        let runs: Vec<(Op, u64)> = c.iter().collect();
        assert_eq!(runs, [(Op::Insertion, 1), (Op::Match, MAX_RUN), (Op::Match, 5)]);
        assert_eq!(c.to_string(), format!("1I{MAX_RUN}=5="));
    }

    #[test]
    fn cigar_parse_errors() {
        for bad in ["5M", "5", "=", "3Q", "99999999999999999999="] {
            assert!(bad.parse::<Cigar>().is_err(), "{bad}");
        }
        assert_eq!("".parse::<Cigar>().unwrap(), Cigar::new());
        assert_eq!("2I3D".parse::<Cigar>().unwrap().counts().gap_opens, 2);
    }

    #[test]
    fn reverse_alignment_cs() {
        // query ACGTT reverse-complemented is AACGT; target has AACCGT
        let q = Genome::from_seqs([("q", "ACGTT")]);
        let t = Genome::from_seqs([("t", "AACCGT")]);
        let a = Alignment::new(Span::new(0, 0, 5), Span::new(0, 0, 6), true, "3=1D2=".parse().unwrap()).unwrap();
        a.verify(&q, &t).unwrap();
        assert_eq!(a.cs(&q, &t), ":3-c:2");
        assert_eq!(a.cs_long(&q, &t), "=AAC-c=GT");
        let bad = Alignment::new(Span::new(0, 0, 5), Span::new(0, 0, 6), false, "3=1D2=".parse().unwrap()).unwrap();
        assert!(bad.verify(&q, &t).is_err());
        assert!(Alignment::new(Span::new(0, 0, 4), Span::new(0, 0, 6), true, "3=1D2=".parse().unwrap()).is_err());
    }
}
