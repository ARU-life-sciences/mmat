//! BLAST tabular output (`-outfmt 6`): writing hits with the numbers
//! formatted as BLAST+ formats them, and reading such lines back.
//!
//! The 12 columns are `qseqid sseqid pident length mismatch gapopen qstart
//! qend sstart send evalue bitscore`. Positions are 1-based and inclusive;
//! the query's are on its forward strand, and for a hit on the subject's
//! reverse strand `sstart` is greater than `send`.
//!
//! ```
//! use mmat::{Alignment, Genome, Hit, Span, blast};
//!
//! let q = Genome::from_seqs([("q", "ACGTTGCA")]);
//! let t = Genome::from_seqs([("t", "TTACGATGCATT")]);
//! let aln = Alignment::new(Span::new(0, 0, 8), Span::new(0, 2, 10), false, "3=1X4=".parse()?)?;
//! let hit = Hit { aln, score: 11, bits: 11.5, evalue: 0.0123 };
//!
//! let mut w = blast::Writer::new(Vec::new());
//! w.write(&hit, &q, &t)?;
//! let text = String::from_utf8(w.into_inner())?;
//! assert_eq!(text, "q\tt\t87.500\t8\t1\t0\t1\t8\t3\t10\t0.012\t11.5\n");
//!
//! // as BLAST+ writes them
//! assert_eq!(blast::evalue(1.35e-109), "1.35e-109");
//! assert_eq!(blast::evalue(1e-200), "0.0");
//! assert_eq!(blast::bits(1234.9), "1234");
//! assert_eq!(blast::bits(9.5), " 9.5");
//!
//! let r: blast::Record = text.trim_end().parse()?;
//! assert_eq!((r.sstart, r.send, r.length), (3, 10, 8));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::io::Write;
use std::str::FromStr;

use crate::{Error, Genome, Hit, Result};

/// An e-value as BLAST+ writes it in tabular output: `0.0` below 1e-180,
/// two decimals in scientific notation below 0.0009 (`1.35e-109`), and
/// fixed notation above (`0.012`, `0.25`, `2.5`, `12`).
pub fn evalue(e: f64) -> String {
    // CAlignFormatUtil::GetScoreString, then CBlastTabularInfo::SetScores
    if e < 1.0e-180 {
        "0.0".to_string()
    } else if e < 0.0009 {
        c_sci(e, 2)
    } else if e < 0.1 {
        format!("{e:.3}")
    } else if e < 1.0 {
        format!("{e:.2}")
    } else if e < 10.0 {
        format!("{e:.1}")
    } else {
        format!("{e:.0}")
    }
}

/// A bit score as BLAST+ writes it: one decimal up to 99.9 (padded to
/// four characters, so `9.5` is ` 9.5`), the whole part above, and three
/// decimals in scientific notation above 99,999.
pub fn bits(b: f64) -> String {
    if b > 99999.0 {
        c_sci(b, 3)
    } else if b > 99.9 {
        // "%3.0ld" of (long)bit_score: truncated, padded to three
        format!("{:>3}", b as i64)
    } else {
        format!("{b:>4.1}")
    }
}

/// C's `%.{prec}e`: Rust's `{:e}` with the exponent signed and at least two
/// digits.
fn c_sci(x: f64, prec: usize) -> String {
    let s = format!("{x:.prec$e}");
    let (m, e) = s.split_once('e').expect("{:e} has an exponent");
    let (sign, digits) = match e.strip_prefix('-') {
        Some(d) => ('-', d),
        None => ('+', e),
    };
    format!("{m}e{sign}{digits:0>2}")
}

/// Writes hits as BLAST tabular lines, 12 columns.
pub struct Writer<W: Write> {
    out: W,
    line: String,
}

impl<W: Write> Writer<W> {
    /// A writer. Give it a buffered writer: it writes a line at a time.
    pub fn new(out: W) -> Writer<W> {
        Writer { out, line: String::new() }
    }

    /// Writes one hit of a sequence of `query` in `target` (the subject).
    pub fn write(&mut self, hit: &Hit, query: &Genome, target: &Genome) -> Result<()> {
        use std::fmt::Write as _;
        let a = &hit.aln;
        let n = a.counts(query, target);
        let (sstart, send) = if a.reverse { (a.target.end, a.target.start + 1) } else { (a.target.start + 1, a.target.end) };
        // x_PrintPercentIdentical: (double)ident / length * 100, 3 decimals
        let pident = if n.columns() > 0 { n.matches as f64 / n.columns() as f64 * 100.0 } else { 0.0 };
        let l = &mut self.line;
        l.clear();
        let _ = writeln!(
            l,
            "{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            query.name(a.query.seq),
            target.name(a.target.seq),
            pident,
            n.columns(),
            n.mismatches,
            n.gap_opens,
            a.query.start + 1,
            a.query.end,
            sstart,
            send,
            evalue(hit.evalue),
            bits(hit.bits)
        );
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

/// One BLAST tabular line (12 standard columns), read back. Lines starting
/// `#` (`-outfmt 7` comments) are not records.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    /// Query name.
    pub qseqid: String,
    /// Subject (target) name.
    pub sseqid: String,
    /// Percent identity: matches over alignment columns, times 100.
    pub pident: f64,
    /// Alignment columns.
    pub length: u64,
    /// Mismatched columns.
    pub mismatch: u64,
    /// Gap openings.
    pub gapopen: u64,
    /// First query base, from 1.
    pub qstart: u64,
    /// Last query base.
    pub qend: u64,
    /// Subject base aligned with `qstart`, from 1.
    pub sstart: u64,
    /// Subject base aligned with `qend`.
    pub send: u64,
    /// E-value.
    pub evalue: f64,
    /// Bit score.
    pub bitscore: f64,
}

impl Record {
    /// The hit is on the subject's reverse strand (`sstart > send`).
    pub fn reverse(&self) -> bool {
        self.sstart > self.send
    }
}

impl FromStr for Record {
    type Err = Error;

    fn from_str(line: &str) -> Result<Record> {
        let bad = |msg: String| Error::format(format!("BLAST line '{}'", line.chars().take(60).collect::<String>()), msg);
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            return Err(bad(format!("{} columns, not at least 12", f.len())));
        }
        let int = |i: usize| f[i].trim().parse::<u64>().map_err(|_| bad(format!("column {} ('{}') is not a whole number", i + 1, f[i])));
        let real = |i: usize| f[i].trim().parse::<f64>().map_err(|_| bad(format!("column {} ('{}') is not a number", i + 1, f[i])));
        Ok(Record {
            qseqid: f[0].to_string(),
            sseqid: f[1].to_string(),
            pident: real(2)?,
            length: int(3)?,
            mismatch: int(4)?,
            gapopen: int(5)?,
            qstart: int(6)?,
            qend: int(7)?,
            sstart: int(8)?,
            send: int(9)?,
            evalue: real(10)?,
            bitscore: real(11)?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Expected strings from C's printf with the formats BLAST+ uses
    /// (checked with Python's %-formatting, which is C's).
    #[test]
    fn numbers_as_blast_writes_them() {
        for (e, s) in [
            (0.0, "0.0"),
            (9.99e-181, "0.0"),
            (1.0e-180, "1.00e-180"),
            (1.35e-109, "1.35e-109"),
            (9.5e-5, "9.50e-05"),
            (8.99e-4, "8.99e-04"),
            (0.0009, "0.001"),
            (0.0123, "0.012"),
            (0.0995, "0.100"),
            (0.25, "0.25"),
            (0.125, "0.12"), // a tie: C rounds half to even
            (2.25, "2.2"),
            (9.96, "10.0"),
            (12.5, "12"),
            (13.5, "14"),
            (1234.0, "1234"),
        ] {
            assert_eq!(evalue(e), s, "evalue {e}");
        }
        for (b, s) in [
            (0.0, " 0.0"),
            (9.5, " 9.5"),
            (71.62, "71.6"),
            (99.9, "99.9"),
            (99.95, " 99"),
            (100.0, "100"),
            (399.9, "399"),
            (99999.0, "99999"),
            (123456.0, "1.235e+05"),
        ] {
            assert_eq!(bits(b), s, "bits {b}");
        }
    }

    #[test]
    fn reverse_hit_columns() {
        use crate::{Alignment, Span};
        let q = Genome::from_seqs([("q", "ACGTT")]);
        let t = Genome::from_seqs([("t", "GGAACCGT")]);
        let aln = Alignment::new(Span::new(0, 0, 5), Span::new(0, 2, 8), true, "3=1D2=".parse().unwrap()).unwrap();
        aln.verify(&q, &t).unwrap();
        let mut w = Writer::new(Vec::new());
        w.write(&Hit { aln, score: 5, bits: 10.0, evalue: 2.0 }, &q, &t).unwrap();
        let s = String::from_utf8(w.into_inner()).unwrap();
        assert_eq!(s, "q\tt\t83.333\t6\t0\t1\t1\t5\t8\t3\t2.0\t10.0\n");
        let r: Record = s.trim_end().parse().unwrap();
        assert!(r.reverse());
    }
}
