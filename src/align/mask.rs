//! Soft-mask intervals on contigs: from lower-case bases in the input
//! sequences ([`Genome::masked`]) and/or external BED files (`.bed`,
//! `.bed.gz`, `.bed.bgz`), merged into sorted disjoint intervals per contig
//! as FastGA 1.5's `FAtoGDB` + `BEDtoANO` + `ANO_Union` + `GIXmake` do.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::ops::Range;
use std::path::Path;

use super::contig::Contig;
use super::index::KMER;
use crate::{Error, Genome, Result};

/// C's `isspace` in the C locale, matching how FastGA truncates scaffold
/// headers.
fn c_space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\x0b' | '\x0c' | '\r')
}

/// Disjoint sorted 0-based half-open mask intervals for each contig of a
/// genome, in contig coordinates `0..contig.len`.
#[derive(Clone, Debug, Default)]
pub(crate) struct ContigMasks {
    /// All contig intervals laid end to end.
    ranges: Vec<Range<u64>>,
    /// `ranges[off[ci]..off[ci + 1]]` are contig `ci`'s mask intervals.
    off: Vec<usize>,
}

impl ContigMasks {
    /// Builds the union of mask intervals for `g`'s `contigs` from `g`'s own
    /// lower-case ranges (when `implicit` is true) and any `bed_files`.
    /// Returns `None` when neither source is requested.
    pub(crate) fn build<P: AsRef<Path>>(
        g: &Genome,
        contigs: &[Contig],
        implicit: bool,
        bed_files: &[P],
    ) -> Result<Option<ContigMasks>> {
        if !implicit && bed_files.is_empty() {
            return Ok(None);
        }
        let mut by_seq: Vec<Vec<Range<u64>>> = vec![Vec::new(); g.len()];
        if implicit {
            for (s, dst) in by_seq.iter_mut().enumerate() {
                dst.extend(g.masked(s).iter().cloned());
            }
        }
        if !bed_files.is_empty() {
            let mut name_map: HashMap<&str, usize> = HashMap::with_capacity(g.len());
            for s in 0..g.len() {
                let short = g.name(s).split(c_space).next().unwrap_or("");
                name_map.entry(short).or_insert(s);
            }
            for path in bed_files {
                read_bed(path.as_ref(), g, &name_map, &mut by_seq)?;
            }
        }

        // Sort and union overlapping or adjacent intervals on each sequence
        // (matching ANO_Union, where pair->beg == end merges into one interval).
        for ivs in &mut by_seq {
            if ivs.len() <= 1 {
                continue;
            }
            ivs.sort_unstable_by_key(|r| r.start);
            let mut w = 0usize;
            for i in 1..ivs.len() {
                if ivs[i].start <= ivs[w].end {
                    ivs[w].end = ivs[w].end.max(ivs[i].end);
                } else {
                    w += 1;
                    ivs[w] = ivs[i].clone();
                }
            }
            ivs.truncate(w + 1);
        }

        // Clip sequence intervals onto each contig (which are ordered by
        // sequence, then left to right).
        let mut ranges = Vec::new();
        let mut off = Vec::with_capacity(contigs.len() + 1);
        let mut cur_seq = usize::MAX;
        let mut cur_idx = 0usize;
        for c in contigs {
            off.push(ranges.len());
            let s = c.seq as usize;
            if s != cur_seq {
                cur_seq = s;
                cur_idx = 0;
            }
            let ivs = &by_seq[s];
            let c_start = c.start;
            let c_end = c.start + c.len;
            while cur_idx < ivs.len() && ivs[cur_idx].end <= c_start {
                cur_idx += 1;
            }
            let mut k = cur_idx;
            while k < ivs.len() && ivs[k].start < c_end {
                let beg = ivs[k].start.max(c_start) - c_start;
                let end = ivs[k].end.min(c_end) - c_start;
                if beg < end {
                    ranges.push(beg..end);
                }
                if ivs[k].end <= c_end {
                    cur_idx = k + 1;
                }
                k += 1;
            }
        }
        off.push(ranges.len());
        Ok(Some(ContigMasks { ranges, off }))
    }

    /// Mask intervals for contig `ci`, sorted and disjoint in `0..contig.len`.
    #[inline]
    pub(crate) fn contig(&self, ci: usize) -> &[Range<u64>] {
        &self.ranges[self.off[ci]..self.off[ci + 1]]
    }

    /// FastGA 1.5's `pbg` (0..=40) at syncmer start `pos` in contig `ci`:
    /// how many bases from `pos` lie inside the mask interval containing `pos`
    /// (capped at `KMER`), or 0 if `pos` is unmasked.
    #[inline]
    pub(crate) fn pbg(&self, ci: usize, pos: u64) -> u8 {
        let ivs = self.contig(ci);
        let idx = ivs.partition_point(|r| r.end <= pos);
        if let Some(r) = ivs.get(idx)
            && pos >= r.start
        {
            (r.end - pos).min(KMER) as u8
        } else {
            0
        }
    }
}

/// Reads one BED file (plain text or gzip/BGZF, detected from magic bytes)
/// and appends non-empty `0-based [start, end)` intervals onto `by_seq`.
fn read_bed(
    path: &Path,
    g: &Genome,
    name_map: &HashMap<&str, usize>,
    by_seq: &mut [Vec<Range<u64>>],
) -> Result<()> {
    let f = File::open(path).map_err(|e| Error::io(path, e))?;
    let mut peek = BufReader::new(f);
    let gz = {
        let buf = peek.fill_buf().map_err(|e| Error::io(path, e))?;
        buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b
    };
    let mut reader: Box<dyn BufRead> = if gz {
        Box::new(BufReader::new(flate2::bufread::MultiGzDecoder::new(peek)))
    } else {
        Box::new(peek)
    };

    let mut line = String::new();
    let mut lineno = 0usize;
    loop {
        line.clear();
        let n = reader.read_line(&mut line).map_err(|e| Error::io(path, e))?;
        if n == 0 {
            break;
        }
        lineno += 1;
        let t = line.trim();
        if t.is_empty()
            || t.starts_with('#')
            || is_ucsc_header(t, "track")
            || is_ucsc_header(t, "browser")
        {
            continue;
        }
        let what = || format!("BED file {} line {lineno}", path.display());
        let mut fields = t.split_ascii_whitespace();
        let (Some(chrom), Some(s_beg), Some(s_end)) = (fields.next(), fields.next(), fields.next()) else {
            return Err(Error::format(what(), "fewer than 3 fields"));
        };
        let Some(&seq) = name_map.get(chrom) else {
            return Err(Error::format(what(), format!("sequence '{chrom}' not found in genome")));
        };
        let beg: i64 = s_beg
            .parse()
            .map_err(|_| Error::format(what(), format!("start '{s_beg}' is not an integer")))?;
        let end: i64 = s_end
            .parse()
            .map_err(|_| Error::format(what(), format!("end '{s_end}' is not an integer")))?;
        if beg < 0 {
            return Err(Error::format(what(), format!("start {beg} is less than 0")));
        }
        if beg > end {
            return Err(Error::format(what(), format!("start {beg} > end {end}")));
        }
        let (beg, end) = (beg as u64, end as u64);
        let slen = g.seq_len(seq);
        if end > slen {
            return Err(Error::format(
                what(),
                format!("end {end} exceeds sequence '{chrom}' length ({slen})"),
            ));
        }
        if beg < end {
            by_seq[seq].push(beg..end);
        }
    }
    Ok(())
}

fn is_ucsc_header(line: &str, kw: &str) -> bool {
    line.strip_prefix(kw)
        .is_some_and(|rest| rest.is_empty() || rest.starts_with(c_space) || rest.starts_with(':'))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::contig::contigs;

    #[test]
    fn unions_implicit_and_bed_and_computes_pbg() {
        // chr1: 0..4 upper, 4..8 lower ('acgt'), 8..10 'NN' (contig break), 10..55 upper/lower
        let seq = format!("ACGTacgtNN{}acgt{}", "A".repeat(20), "C".repeat(21));
        let g = Genome::from_seqs([("chr1 desc", seq.as_str())]);
        let c = contigs(&g);
        assert_eq!(c.len(), 2);
        // Contig 0: 0..8 (implicit mask 4..8); Contig 1: 10..55 (len 45, implicit mask 20..24)
        let dir = std::env::temp_dir();
        let bed = dir.join(format!("mmat-mask-test-{}.bed", std::process::id()));
        // Touching 24..30 on contig 1 (seq 34..40) and spanning N gap 6..15
        std::fs::write(&bed, "# comment\ntrack name=rep\nchr1\t6\t15\nchr1\t34\t40\n").unwrap();
        let cm = ContigMasks::build(&g, &c, true, &[&bed]).unwrap().unwrap();
        std::fs::remove_file(&bed).unwrap();
        // Contig 0 (seq 0..8): implicit 4..8 U bed 6..8 => 4..8
        assert_eq!(cm.contig(0), std::slice::from_ref(&(4..8)));
        // Contig 1 (seq 10..55): bed 10..15 => 0..5; implicit 30..34 (20..24) U bed 34..40 (24..30) => 20..30
        assert_eq!(cm.contig(1), &[0..5, 20..30]);
        assert_eq!(cm.pbg(0, 3), 0);
        assert_eq!(cm.pbg(0, 4), 4);
        assert_eq!(cm.pbg(1, 0), 5);
        assert_eq!(cm.pbg(1, 20), 10);
        assert_eq!(cm.pbg(1, 29), 1);
        assert_eq!(cm.pbg(1, 30), 0);
    }
}
