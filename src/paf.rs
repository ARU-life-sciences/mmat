//! PAF: writing alignments, and reading PAF lines back (for tests and for
//! comparing with other aligners).
//!
//! ```
//! use mmat::{Alignment, Genome, Span, paf};
//!
//! let q = Genome::from_seqs([("q", "ACGTTGCA")]);
//! let t = Genome::from_seqs([("t", "TTACGATGCATT")]);
//! let a = Alignment::new(Span::new(0, 0, 8), Span::new(0, 2, 10), false, "3=1X4=".parse()?)?;
//!
//! let mut w = paf::Writer::new(Vec::new()).cigar(paf::CigarTag::Eqx);
//! w.write(&a, &q, &t)?;
//! let text = String::from_utf8(w.into_inner())?;
//! assert_eq!(text, "q\t8\t0\t8\t+\tt\t12\t2\t10\t7\t8\t255\tNM:i:1\tcg:Z:3=1X4=\n");
//!
//! let r: paf::Record = text.trim_end().parse()?;
//! assert_eq!((r.target.as_str(), r.target_start, r.matches), ("t", 2, 7));
//! assert_eq!(r.cigar().unwrap()?.to_string(), "3=1X4=");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::fmt;
use std::io::Write;
use std::str::FromStr;

use crate::{Alignment, Cigar, Error, Genome, Op, Result, Span};

/// Whether and how a [`Writer`] or [`align`](crate::align::align) adds each
/// alignment's path as a `cg:Z:` tag.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum CigarTag {
    /// No CIGAR (FastGA's `-paf`).
    #[default]
    None,
    /// With `=` and `X` (FastGA's `-pafx`, minimap2's `--eqx`).
    Eqx,
    /// With `M` (FastGA's `-pafm`, minimap2's default).
    M,
}

/// Whether and how [`align`](crate::align::align) or a [`Writer`] adds each
/// alignment's base differences as a `cs:Z:` tag (FastGA 1.5's `-pafs` and
/// `-pafS`, minimap2's `--cs` and `--cs=long`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum CsTag {
    /// No `cs:Z:` tag.
    #[default]
    None,
    /// Short form: `:N` for matches (FastGA's `-pafs`, minimap2's `--cs`).
    Short,
    /// Long form: `=ACGT...` for matches (FastGA's `-pafS`, minimap2's `--cs=long`).
    Long,
}

/// Writes alignments as PAF lines: the 12 standard columns (column 10
/// matches, 11 alignment columns, 12 a mapping quality of 255, meaning
/// none), then `NM:i:` (mismatches and gap columns), and the CIGAR and `cs`
/// tags if asked.
pub struct Writer<W: Write> {
    out: W,
    cigar: CigarTag,
    cs: CsTag,
    line: String,
}

impl<W: Write> Writer<W> {
    /// A writer with no CIGAR or `cs` tags. Give it a buffered writer:
    /// it writes a line at a time.
    pub fn new(out: W) -> Writer<W> {
        Writer { out, cigar: CigarTag::None, cs: CsTag::None, line: String::new() }
    }

    /// Adds each path as a `cg:Z:` tag, as `tag` says.
    pub fn cigar(mut self, tag: CigarTag) -> Writer<W> {
        self.cigar = tag;
        self
    }

    /// Adds each path as a `cs:Z:` tag (short form).
    pub fn cs(mut self, on: bool) -> Writer<W> {
        self.cs = if on { CsTag::Short } else { CsTag::None };
        self
    }

    /// Adds each path as a `cs:Z:` tag, in short or long form as `tag` says.
    pub fn cs_tag(mut self, tag: CsTag) -> Writer<W> {
        self.cs = tag;
        self
    }

    /// Writes one alignment between sequences of `query` and `target`.
    pub fn write(&mut self, aln: &Alignment, query: &Genome, target: &Genome) -> Result<()> {
        use std::fmt::Write as _;
        let (q, t) = (&aln.query, &aln.target);
        let cigar = aln.cigar(query, target);
        let n = cigar.counts();
        let l = &mut self.line;
        l.clear();
        let _ = write!(
            l,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255\tNM:i:{}",
            query.name(q.seq),
            query.seq_len(q.seq),
            q.start,
            q.end,
            if aln.reverse { '-' } else { '+' },
            target.name(t.seq),
            target.seq_len(t.seq),
            t.start,
            t.end,
            n.matches,
            n.columns(),
            n.diffs()
        );
        match self.cigar {
            CigarTag::None => {}
            CigarTag::Eqx => {
                let _ = write!(l, "\tcg:Z:{cigar}");
            }
            CigarTag::M => {
                let _ = write!(l, "\tcg:Z:{}", cigar.to_m_string());
            }
        }
        match self.cs {
            CsTag::None => {}
            CsTag::Short => {
                let _ = write!(l, "\tcs:Z:{}", aln.cs(query, target));
            }
            CsTag::Long => {
                let _ = write!(l, "\tcs:Z:{}", aln.cs_long(query, target));
            }
        }
        l.push('\n');
        self.out.write_all(l.as_bytes())?;
        Ok(())
    }

    /// Flushes the output.
    pub fn flush(&mut self) -> Result<()> {
        self.out.flush()?;
        Ok(())
    }

    /// The writer underneath, after a flush.
    pub fn into_inner(mut self) -> W {
        let _ = self.out.flush();
        self.out
    }
}

/// One PAF line, read back.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Record {
    /// Column 1: query name.
    pub query: String,
    /// Column 2: query length.
    pub query_len: u64,
    /// Column 3: query start, from 0.
    pub query_start: u64,
    /// Column 4: query end (one past the last base).
    pub query_end: u64,
    /// The strand column is `-`.
    pub reverse: bool,
    /// Column 6: target name.
    pub target: String,
    /// Column 7: target length.
    pub target_len: u64,
    /// Column 8: target start, from 0.
    pub target_start: u64,
    /// Column 9: target end.
    pub target_end: u64,
    /// Column 10.
    pub matches: u64,
    /// Column 11.
    pub block_len: u64,
    /// Column 12: mapping quality (255: none).
    pub mapq: u8,
    /// Columns 13 on, as written (`NM:i:3`).
    pub tags: Vec<String>,
}

impl Record {
    /// The value of tag `name` (`"NM"` gives `"3"` for `NM:i:3`).
    pub fn tag(&self, name: &str) -> Option<&str> {
        self.tags
            .iter()
            .find(|t| t.len() >= 5 && t.as_bytes()[2] == b':' && &t[..2] == name)
            .map(|t| &t[5..])
    }

    /// The `cg:Z:` CIGAR, if there is one (an error if it uses `M`).
    pub fn cigar(&self) -> Option<Result<Cigar>> {
        self.tag("cg").map(str::parse)
    }

    /// The alignment the line describes, between sequence number `query` of
    /// the query genome and `target` of the target genome, with its path
    /// from the `cg:Z:` tag if it has `=` and `X`, else from the `cs:Z:` tag
    /// (short or long, as minimap2's `--cs` writes it): an error if it has
    /// neither, or if the path does not cover the line's spans.
    ///
    /// ```
    /// use mmat::paf::Record;
    ///
    /// let r: Record = "q\t10\t0\t10\t-\tt\t20\t5\t14\t8\t10\t60\tNM:i:2\tcg:Z:8M1I1M\tcs:Z::4*ag:3+c:1".parse()?;
    /// let a = r.alignment(0, 3)?;
    /// assert_eq!((a.query.end, a.target.seq, a.reverse), (10, 3, true));
    /// assert_eq!(r.cigar().map(|c| c.is_err()), Some(true)); // M says no more
    /// # Ok::<(), mmat::Error>(())
    /// ```
    pub fn alignment(&self, query: usize, target: usize) -> Result<Alignment> {
        let path = match self.cigar() {
            Some(Ok(c)) => c,
            _ => match self.tag("cs") {
                Some(cs) => cs_cigar(cs)?,
                None => {
                    return Err(Error::format(
                        format!("PAF line of {} and {}", self.query, self.target),
                        "no path: it needs a cg:Z: tag with = and X (mmat align -F pafx, minimap2 -c --eqx) or a cs:Z: tag (minimap2 -c --cs)",
                    ));
                }
            },
        };
        let (q, t) = (Span::new(query, self.query_start, self.query_end), Span::new(target, self.target_start, self.target_end));
        Alignment::new(q, t, self.reverse, path).map_err(|e| Error::format(format!("PAF line of {} and {}", self.query, self.target), e.to_string()))
    }
}

impl fmt::Display for Record {
    /// The line, without its newline: the line read, if it was read from
    /// one with numbers written plainly.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.query,
            self.query_len,
            self.query_start,
            self.query_end,
            if self.reverse { '-' } else { '+' },
            self.target,
            self.target_len,
            self.target_start,
            self.target_end,
            self.matches,
            self.block_len,
            self.mapq
        )?;
        for t in &self.tags {
            write!(f, "\t{t}")?;
        }
        Ok(())
    }
}

/// One element of a `cs` string: its operation letter and what follows.
fn cs_parts(cs: &str) -> impl Iterator<Item = Result<(u8, &str)>> + '_ {
    let b = cs.as_bytes();
    let mut i = 0;
    std::iter::from_fn(move || {
        if i >= b.len() {
            return None;
        }
        let bad = |msg: &str| Error::format(format!("cs:Z: string '{}'", cs.chars().take(40).collect::<String>()), msg);
        let op = b[i];
        let start = i + 1;
        let mut j = start;
        match op {
            b':' => {
                while j < b.len() && b[j].is_ascii_digit() {
                    j += 1;
                }
            }
            b'*' => j = (start + 2).min(b.len()),
            b'=' | b'+' | b'-' => {
                while j < b.len() && b[j].is_ascii_alphabetic() {
                    j += 1;
                }
            }
            b'~' => return Some(Err(bad("'~' (an intron) is for spliced alignments, not genomes"))),
            c => return Some(Err(bad(&format!("'{}' is not a cs operation", c as char)))),
        }
        if j == start || (op == b'*' && (j - start != 2 || !b[start..j].iter().all(u8::is_ascii_alphabetic))) {
            return Some(Err(bad(&format!("'{}' has nothing after it", op as char))));
        }
        i = j;
        Some(Ok((op, &cs[start..j])))
    })
}

/// The columns of one `cs` element, and their operation.
fn cs_columns(op: u8, arg: &str) -> Result<(Op, u64)> {
    Ok(match op {
        b':' => (Op::Match, arg.parse().map_err(|_| Error::format(format!("cs:Z: ':{arg}'"), "the run is too long"))?),
        b'=' => (Op::Match, arg.len() as u64),
        b'*' => (Op::Mismatch, 1),
        b'+' => (Op::Insertion, arg.len() as u64),
        _ => (Op::Deletion, arg.len() as u64),
    })
}

/// The path a `cs` string describes.
pub(crate) fn cs_cigar(cs: &str) -> Result<Cigar> {
    let mut c = Cigar::new();
    for part in cs_parts(cs) {
        let (op, arg) = part?;
        let (o, n) = cs_columns(op, arg)?;
        c.push(o, n);
    }
    Ok(c)
}

/// Columns `c0..c1` of the path a `cs` string describes, as a `cs` string
/// of the same form.
pub(crate) fn cs_cut(cs: &str, c0: u64, c1: u64) -> Result<String> {
    let mut out = String::new();
    let mut c = 0u64;
    for part in cs_parts(cs) {
        if c >= c1 {
            break;
        }
        let (op, arg) = part?;
        let (_, n) = cs_columns(op, arg)?;
        let (s, e) = (c.max(c0), (c + n).min(c1));
        if s < e {
            let (from, to) = ((s - c) as usize, (e - c) as usize);
            match op {
                b':' => out.push_str(&format!(":{}", e - s)),
                b'*' => {
                    out.push('*');
                    out.push_str(arg);
                }
                _ => {
                    out.push(op as char);
                    out.push_str(&arg[from..to]);
                }
            }
        }
        c += n;
    }
    Ok(out)
}

impl FromStr for Record {
    type Err = Error;

    fn from_str(line: &str) -> Result<Record> {
        let bad = |msg: String| Error::format(format!("PAF line '{}'", line.chars().take(60).collect::<String>()), msg);
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            return Err(bad(format!("{} columns, not at least 12", f.len())));
        }
        let num = |i: usize| f[i].parse::<u64>().map_err(|_| bad(format!("column {} ('{}') is not a number", i + 1, f[i])));
        let reverse = match f[4] {
            "+" => false,
            "-" => true,
            s => return Err(bad(format!("strand '{s}' is not + or -"))),
        };
        Ok(Record {
            query: f[0].to_string(),
            query_len: num(1)?,
            query_start: num(2)?,
            query_end: num(3)?,
            reverse,
            target: f[5].to_string(),
            target_len: num(6)?,
            target_start: num(7)?,
            target_end: num(8)?,
            matches: num(9)?,
            block_len: num(10)?,
            mapq: f[11].parse().map_err(|_| bad(format!("mapping quality '{}' is not 0 to 255", f[11])))?,
            tags: f[12..].iter().map(|s| s.to_string()).collect(),
        })
    }
}
