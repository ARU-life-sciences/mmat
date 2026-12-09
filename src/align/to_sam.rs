//! Genome alignments as SAM and CRAM records: [`align_sam`] and
//! `align_cram`.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::io::Write;

use super::{AlignOptions, Counts, GenomeAlignment, align_each};
use crate::paf::CigarTag;
use crate::sam::{self, Role, Sink, complement};
use crate::{Alignment, Cigar, Error, Genome, Op, Result};

impl GenomeAlignment {
    /// The alignment as an [`Alignment`], for its CIGAR, `cs` string or
    /// [`verify`](Alignment::verify): an error without the path (set
    /// [`AlignOptions::cigar`]).
    pub fn alignment(&self) -> Result<Alignment> {
        let c = self.cigar.clone().ok_or_else(|| Error::invalid("the alignment has no path: set AlignOptions::cigar"))?;
        Alignment::new(self.query, self.target, self.reverse, c)
    }
}

/// Aligns genome `a` with `b`, or with itself if `b` is `None`, as
/// [`align`](super::align) does, and writes the alignments to `w` as SAM
/// records, in the PAF's order. Returns FastGA's `-v` counts.
///
/// The query (`QNAME`) is a sequence of `a` and the reference (`RNAME`) one
/// of `b` (or `a`), as PAF's query and target columns, as minimap2 writes
/// SAM and `paftools.js sam2paf` reads it back; `w` must be a writer of
/// `b` (or `a`). Each record has the alignment's path (always found, so
/// [`AlignOptions::cigar`] makes no difference) between hard clips, mapping
/// quality 255 (none) and `NM:i`, the mismatches and gap columns, with
/// matches told from mismatches by the bases as `samtools calmd` tells
/// them: the same letter in both (in either case), N matching nothing.
/// FastGA's `-pafx` path reads the IUPAC letters other than N as `a`, so
/// where a genome has them a column can be `=` there and `X` here; else
/// the CIGAR is the path's. Query sequences with no alignment get no
/// record.
///
/// SAM has one primary record a query, and FastGA's alignments of a
/// sequence are many, overlapping where it has repeats. As minimap2 marks
/// them: the alignment with the most matches (column 10 of the PAF; then
/// the longest, then the first) is primary; going down that order, one
/// that overlaps an alignment primary or supplementary on the query by more
/// than half the shorter of the two is secondary (`0x100`), and any other
/// is supplementary (`0x800`). So the records without `0x100` tile each
/// query sequence, and those with it are its other copies.
///
/// ```
/// use mmat::{Genome, sam};
/// use mmat::align::{AlignOptions, align_sam};
///
/// let mut x = 3u64;
/// let s: Vec<u8> = (0..3000)
///     .map(|_| {
///         x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
///         b"ACGT"[(x >> 62) as usize]
///     })
///     .collect();
/// let mut t = s[500..2500].to_vec();
/// t[1000] = if t[1000] == b'A' { b'C' } else { b'A' };
/// let (a, b) = (Genome::from_seqs([("a", s)]), Genome::from_seqs([("b", t)]));
/// let mut w = sam::Writer::new(Vec::new(), &b).eqx(true);
/// align_sam(&a, Some(&b), &AlignOptions::default(), &mut w)?;
/// let text = String::from_utf8(w.finish()?)?;
/// let rec: Vec<&str> = text.lines().last().unwrap().split('\t').collect();
/// // a's 500..2500 on b, with b's one change: flag, place, CIGAR, NM
/// assert_eq!((rec[0], rec[1], rec[2], rec[3]), ("a", "0", "b", "1"));
/// assert_eq!((rec[5], rec[11]), ("500H1000=1X999=500H", "NM:i:1"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn align_sam<W: Write>(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, w: &mut sam::Writer<'_, W>) -> Result<Counts> {
    records(a, b, opts, w)
}

/// Aligns genome `a` with `b`, or with itself if `b` is `None`, and writes
/// the records [`align_sam`] writes to `w` as CRAM, with `b` (or `a`) as
/// the reference. Returns FastGA's `-v` counts.
///
/// CRAM stores a CIGAR run in 28 bits, so a hard clip of 2^28 bases or more
/// (an alignment that far into a query sequence, or ending that far before
/// its end) is an error.
#[cfg(feature = "cram")]
pub fn align_cram<W: Write>(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, w: &mut sam::CramWriter<'_, W>) -> Result<Counts> {
    records(a, b, opts, w)
}

fn records(a: &Genome, b: Option<&Genome>, opts: &AlignOptions, w: &mut dyn Sink) -> Result<Counts> {
    let tb = b.unwrap_or(a);
    let wt = w.target();
    if wt.len() != tb.len() || (0..tb.len()).any(|s| wt.name(s) != tb.name(s) || wt.seq_len(s) != tb.seq_len(s)) {
        return Err(Error::invalid("the SAM writer's genome is not the one aligned to (the second, or the first with itself)"));
    }
    let mut opts = opts.clone();
    if opts.cigar == CigarTag::None {
        opts.cigar = CigarTag::Eqx;
    }
    // the alignments come by query sequence (by contig of the first genome)
    let mut group: Vec<GenomeAlignment> = Vec::new();
    let mut bases = Bases::default();
    let n = align_each(a, b, &opts, |x| {
        if group.first().is_some_and(|g| g.query.seq != x.query.seq) {
            write_group(&mut group, a, tb, w, &mut bases)?;
        }
        group.push(x);
        Ok(())
    })?;
    write_group(&mut group, a, tb, w, &mut bases)?;
    Ok(n)
}

/// Writes the alignments of one query sequence, in their order, flagged as
/// [`roles`] says, and empties `group`.
fn write_group(group: &mut Vec<GenomeAlignment>, a: &Genome, b: &Genome, w: &mut dyn Sink, bases: &mut Bases) -> Result<()> {
    let roles = roles(group);
    for (x, role) in group.drain(..).zip(roles) {
        let aln = by_bases(&x.alignment()?, a, b, bases);
        w.put_role(&aln, role, a)?;
    }
    Ok(())
}

/// Each alignment's role among those of one query sequence: see
/// [`align_sam`].
fn roles(group: &[GenomeAlignment]) -> Vec<Role> {
    let mut order: Vec<usize> = (0..group.len()).collect();
    order.sort_by_key(|&i| (Reverse(group[i].matches()), Reverse(group[i].block_len()), i));
    let mut roles = vec![Role::Secondary; group.len()];
    // query spans of the primary and supplementary alignments, start to
    // end: as none of them holds another (it would overlap it wholly),
    // their ends rise with their starts
    let mut kept: BTreeMap<u64, u64> = BTreeMap::new();
    for (rank, &i) in order.iter().enumerate() {
        let (s, e) = (group[i].query.start, group[i].query.end);
        let overlapped = kept
            .range(..e)
            .rev()
            .take_while(|&(_, &ke)| ke > s)
            .any(|(&ks, &ke)| 2 * (e.min(ke) - s.max(ks)) > (e - s).min(ke - ks));
        if !overlapped {
            roles[i] = if rank == 0 { Role::Primary } else { Role::Supplementary };
            kept.insert(s, e);
        }
    }
    roles
}

/// Buffers for [`by_bases`].
#[derive(Default)]
struct Bases {
    q: Vec<u8>,
    t: Vec<u8>,
}

/// `aln` with its matches and mismatches told by the bases, as `samtools
/// calmd` tells them: the same letter (in either case) in both, N matching
/// nothing.
fn by_bases(aln: &Alignment, a: &Genome, b: &Genome, buf: &mut Bases) -> Alignment {
    let (q, t) = (&aln.query, &aln.target);
    // with only a, c, g and t in both, the path's are the letters' (it
    // compares their two-bit codes)
    let plain = |g: &Genome, s: &crate::Span| {
        let r = g.runs(s.seq);
        r.get(r.partition_point(|r| r.end <= s.start)).is_none_or(|r| r.start >= s.end)
    };
    if plain(a, q) && plain(b, t) {
        return aln.clone();
    }
    buf.q.clear();
    buf.t.clear();
    a.letters(q.seq, q.start, q.end, &mut buf.q);
    b.letters(t.seq, t.start, t.end, &mut buf.t);
    buf.q.make_ascii_uppercase();
    buf.t.make_ascii_uppercase();
    if aln.reverse {
        buf.q.reverse();
        for c in buf.q.iter_mut() {
            *c = complement(*c);
        }
    }
    let (mut i, mut j) = (0usize, 0usize);
    let mut c = Cigar::new();
    for (op, n) in aln.cigar(a, b).iter() {
        let n = n as usize;
        match op {
            Op::Match | Op::Mismatch => {
                for k in 0..n {
                    let same = buf.q[i + k] == buf.t[j + k] && buf.q[i + k] != b'N';
                    c.push(if same { Op::Match } else { Op::Mismatch }, 1);
                }
                i += n;
                j += n;
            }
            Op::Insertion => {
                c.push(op, n as u64);
                i += n;
            }
            Op::Deletion => {
                c.push(op, n as u64);
                j += n;
            }
        }
    }
    Alignment::new(aln.query, aln.target, aln.reverse, c).expect("the same columns as the path's")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Span;

    fn ga(start: u64, end: u64, diffs: u64) -> GenomeAlignment {
        GenomeAlignment { query: Span::new(0, start, end), target: Span::new(0, start, end), reverse: false, diffs, cigar: None }
    }

    /// The most matches is primary; a span over half inside a kept one's is
    /// secondary, whichever is the shorter; the rest tile the query.
    #[test]
    fn roles_as_minimap2_marks_them() {
        use Role::*;
        let g = [
            ga(0, 1000, 10),    // 995 matches: primary
            ga(900, 1500, 0),   // 600: overlaps the primary by 100 of 600, supplementary
            ga(100, 600, 0),    // 500: inside the primary, secondary
            ga(1300, 1700, 0),  // 400: overlaps 900..1500 by 200 of 400, not more than half: supplementary
            ga(1350, 1600, 0),  // 250: inside 1300..1700, secondary
            ga(5000, 5100, 50), // 75: apart, supplementary
        ];
        assert_eq!(roles(&g), [Primary, Supplementary, Secondary, Supplementary, Secondary, Supplementary]);
        // 100 matches each: the longer (101 columns), then the first
        assert_eq!(roles(&[ga(0, 100, 0), ga(0, 101, 1)]), [Secondary, Primary]);
        assert_eq!(roles(&[ga(0, 100, 0), ga(0, 100, 0)]), [Primary, Secondary]);
        assert!(roles(&[]).is_empty());
    }

    /// Matches by the bases where a span has letters other than a, c, g
    /// and t: N matches nothing, IUPAC letters themselves, case does not
    /// count, and a reverse alignment compares the query's reverse
    /// complement; elsewhere the path's.
    #[test]
    fn matches_by_the_bases() {
        let by = |x: &Alignment, a: &Genome, b: &Genome| by_bases(x, a, b, &mut Bases::default()).cigar(a, b).to_string();
        let path = |q: u64, t: u64, rev: bool, c: &str| Alignment::new(Span::new(0, 0, q), Span::new(0, 0, t), rev, c.parse().unwrap()).unwrap();
        // paths that say every column matches, or none
        let (a, b) = (Genome::from_seqs([("q", "ACGTNRacgt")]), Genome::from_seqs([("t", "ACGANRACGA")]));
        assert_eq!(by(&path(10, 10, false, "10="), &a, &b), "3=2X4=1X");
        // AAYGT reverse-complemented is ACRTT
        let (a, b) = (Genome::from_seqs([("q", "AAYGT")]), Genome::from_seqs([("t", "ACRTT")]));
        assert_eq!(by(&path(5, 5, true, "5X"), &a, &b), "5=");
        let (a, b) = (Genome::from_seqs([("q", "ACGT")]), Genome::from_seqs([("t", "ACGA")]));
        assert_eq!(by(&path(4, 4, false, "4X"), &a, &b), "4X");
    }
}
