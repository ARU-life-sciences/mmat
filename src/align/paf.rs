//! FastGA's PAF and PSL lines, as ALNtoPAF and ALNtoPSL write them from
//! FastGA's alignments (ALNtoPAF.c:143-172 and 401-415 for the default
//! `-paf`, 166-399 for `-pafx`, `-pafm`, `-pafs` and `-pafS`; ALNtoPSL.c:
//! 155-327).
//!
//! Positions are the contigs' moved to their sequences; on the reverse
//! strand B's are on its reverse complement, so they are taken from B's
//! contig's end. With no trace through the bases, columns 10 and 11 are
//! estimates from the lengths and differences: matches `(La + Lb - diffs) /
//! 2` and block `(La + Lb) / 2`, then mapping quality 255, `dv:f:` (A's
//! length less the matches, over A's length, to four places) and `df:i:`
//! (the differences). Names are cut at the first white space (C's
//! `isspace`).
//!
//! With the path through the bases ([`realign`](super::realign)), the
//! differences are the path's, the block is A's length and the bases of B
//! facing gaps, the matches the block less the differences, and the path
//! follows as `cg:Z:` and/or `cs:Z:`, read along B's forward strand
//! (reversed on the reverse strand). The PSL line comes from the same path,
//! less any gaps it ends with.

use super::FastgaVersion;
use super::contig::Contig;
use super::hits::Aln;
use crate::paf::{CigarTag, CsTag};
use crate::{Cigar, Genome, Op};
use std::io::Write;

/// A genome as FastGA's PAF names it: its sequences' names and lengths,
/// and its contigs.
pub(crate) struct Side<'g> {
    g: &'g Genome,
    contigs: &'g [Contig],
    names: Vec<&'g str>,
}

/// C's `isspace` in the C locale, where ALNtoPAF cuts headers.
fn c_space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\x0b' | '\x0c' | '\r')
}

impl<'g> Side<'g> {
    pub(crate) fn new(g: &'g Genome, contigs: &'g [Contig]) -> Side<'g> {
        let names = (0..g.len()).map(|s| g.name(s).split(c_space).next().unwrap_or("")).collect();
        Side { g, contigs, names }
    }
}

/// Writes `\tdv:f:...`: rounded float in FastGA 1.2, truncated 4-digit
/// integer quotient in FastGA 1.5.1 (`ALNtoPAF.c:612-617`).
#[inline]
fn write_dv(out: &mut Vec<u8>, la: i32, matches: i32, ver: FastgaVersion) {
    match ver {
        FastgaVersion::V1_2 => {
            let _ = write!(out, "\tdv:f:{:.4}", (la - matches) as f64 / la as f64);
        }
        FastgaVersion::V1_5_1 | FastgaVersion::V1_5_2 => {
            let x = 10000 + (10000 * (la as i64 - matches as i64)) / la as i64;
            let d = |k: i64| b'0' + ((x / k) % 10).unsigned_abs() as u8;
            out.extend_from_slice(b"\tdv:f:0.");
            out.extend_from_slice(&[d(1000), d(100), d(10), d(1)]);
        }
    }
}

/// Appends the PAF line of an alignment of `a` with `b`.
#[inline]
pub(crate) fn line(out: &mut Vec<u8>, a: &Side, b: &Side, r: &Aln, ver: FastgaVersion) {
    ends(out, a, b, r);
    let la = r.aepos - r.abpos;
    let block = la + (r.bepos - r.bbpos);
    let matches = (block - r.diffs) / 2;
    let _ = write!(out, "\t{matches}\t{}\t255", block / 2);
    write_dv(out, la, matches, ver);
    let _ = writeln!(out, "\tdf:i:{}", r.diffs);
}

/// Columns 1 to 9 of a PAF line: names, lengths, ends and strand.
fn ends(out: &mut Vec<u8>, a: &Side, b: &Side, r: &Aln) {
    let (ca, cb) = (a.contigs[r.actg as usize], b.contigs[r.bctg as usize]);
    let (sa, sb) = (ca.seq as usize, cb.seq as usize);
    let (b1, b2) = b_ends(cb, r.comp, r.bbpos, r.bepos);
    let a0 = ca.start as i64;
    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{b1}\t{b2}",
        a.names[sa],
        a.g.seq_len(sa),
        a0 + r.abpos as i64,
        a0 + r.aepos as i64,
        if r.comp { '-' } else { '+' },
        b.names[sb],
        b.g.seq_len(sb),
    );
}

/// B's ends `bbpos..bepos` in its sequence (on the reverse strand they are
/// on the contig's reverse complement).
fn b_ends(cb: Contig, comp: bool, bb: i32, be: i32) -> (i64, i64) {
    if comp {
        let end = (cb.start + cb.len) as i64;
        (end - be as i64, end - bb as i64)
    } else {
        (cb.start as i64 + bb as i64, cb.start as i64 + be as i64)
    }
}

/// Appends the PAF line of an alignment with its path (`-pafx` with
/// [`CigarTag::Eqx`], `-pafm` with [`CigarTag::M`], `-pafs` / `-pafS` with
/// [`CsTag::Short`] / [`CsTag::Long`]): `diffs` its differences and `cigar`
/// the path read along B's forward strand.
#[inline]
#[allow(clippy::too_many_arguments)]
pub(crate) fn line_path(
    out: &mut Vec<u8>,
    a: &Side,
    b: &Side,
    r: &Aln,
    diffs: i32,
    cigar: &Cigar,
    tag: CigarTag,
    cs: CsTag,
    ver: FastgaVersion,
    q_buf: &mut Vec<u8>,
    t_buf: &mut Vec<u8>,
) {
    ends(out, a, b, r);
    let la = r.aepos - r.abpos;
    // ALNtoPAF's del: the bases of B facing gaps
    let block = la + cigar.counts().deletions as i32;
    let matches = block - diffs;
    let _ = write!(out, "\t{matches}\t{block}\t255");
    write_dv(out, la, matches, ver);
    let _ = write!(out, "\tdf:i:{diffs}");
    match tag {
        CigarTag::None => {}
        CigarTag::M => {
            out.extend_from_slice(b"\tcg:Z:");
            out.extend_from_slice(cigar.to_m_string().as_bytes());
        }
        CigarTag::Eqx => {
            let _ = write!(out, "\tcg:Z:{cigar}");
        }
    }
    if cs != CsTag::None {
        let (ca, cb) = (a.contigs[r.actg as usize], b.contigs[r.bctg as usize]);
        let (q_start, q_end) = (ca.start + r.abpos as u64, ca.start + r.aepos as u64);
        let (b1, b2) = b_ends(cb, r.comp, r.bbpos, r.bepos);
        q_buf.clear();
        if r.comp {
            a.g.codes_rc(ca.seq as usize, q_start, q_end, q_buf);
        } else {
            a.g.codes(ca.seq as usize, q_start, q_end, q_buf);
        }
        t_buf.clear();
        b.g.codes(cb.seq as usize, b1 as u64, b2 as u64, t_buf);
        out.extend_from_slice(b"\tcs:Z:");
        let long = cs == CsTag::Long;
        let (mut qi, mut ti) = (0usize, 0usize);
        for (op, n) in cigar.iter() {
            let n = n as usize;
            match op {
                Op::Match => {
                    if long {
                        out.push(b'=');
                        for &c in &q_buf[qi..qi + n] {
                            out.push(b"ACGT"[c as usize]);
                        }
                    } else {
                        let _ = write!(out, ":{n}");
                    }
                    qi += n;
                    ti += n;
                }
                Op::Mismatch => {
                    for k in 0..n {
                        out.push(b'*');
                        out.push(b"acgt"[t_buf[ti + k] as usize]);
                        out.push(b"acgt"[q_buf[qi + k] as usize]);
                    }
                    qi += n;
                    ti += n;
                }
                Op::Insertion => {
                    out.push(b'+');
                    for &c in &q_buf[qi..qi + n] {
                        out.push(b"acgt"[c as usize]);
                    }
                    qi += n;
                }
                Op::Deletion => {
                    out.push(b'-');
                    for &c in &t_buf[ti..ti + n] {
                        out.push(b"acgt"[c as usize]);
                    }
                    ti += n;
                }
            }
        }
    }
    out.push(b'\n');
}

/// Appends the mirror image of a PSL line (FG-14 fixed): query and target
/// swapped, and on the reverse strand the blocks listed along the new
/// target, the new query's starts on its reverse strand.
pub(crate) fn psl_mirror(out: &mut Vec<u8>, line: &[u8]) {
    let line = std::str::from_utf8(line).expect("PSL is ASCII");
    let f: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
    let list = |s: &str| -> Vec<i64> { s.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect() };
    let (sizes, qs, ts) = (list(f[18]), list(f[19]), list(f[20]));
    let (qsize, tsize): (i64, i64) = (f[10].parse().unwrap(), f[14].parse().unwrap());
    let (sizes, qs, ts): (Vec<i64>, Vec<i64>, Vec<i64>) = if f[8] == "-" {
        let n = sizes.len();
        (
            (0..n).rev().map(|i| sizes[i]).collect(),
            (0..n).rev().map(|i| tsize - ts[i] - sizes[i]).collect(),
            (0..n).rev().map(|i| qsize - qs[i] - sizes[i]).collect(),
        )
    } else {
        (sizes, ts, qs)
    };
    let join = |v: &[i64]| v.iter().map(|x| format!("{x},")).collect::<String>();
    let g = [
        f[0], f[1], f[2], f[3], f[6], f[7], f[4], f[5], f[8], f[13], f[14], f[15], f[16], f[9], f[10], f[11], f[12], f[17],
    ];
    let _ = writeln!(out, "{}\t{}\t{}\t{}", g.join("\t"), join(&sizes), join(&qs), join(&ts));
}

/// Appends the PSL line of an alignment with its path (`path` as
/// [`realign`](super::realign) gives it, `diffs` its differences).
pub(crate) fn psl(out: &mut Vec<u8>, a: &Side, b: &Side, r: &Aln, path: &[i32], diffs: i32) {
    let (abpos, bbpos) = (r.abpos, r.bbpos);
    let (mut aepos, mut bepos, mut diffs) = (r.aepos, r.bepos, diffs);
    // gaps at the end go (ALNtoPSL.c:170-195); with none left ALNtoPSL
    // reads the int before its path, the top of malloc's size field: 0
    let mut t = path;
    let last = |t: &[i32]| t.last().copied().unwrap_or(0);
    let mut trim = 0;
    while last(t) == -aepos - 1 {
        trim += 1;
        t = &t[..t.len() - 1];
    }
    if trim > 0 {
        bepos -= trim;
        diffs -= trim;
    }
    trim = 0;
    while last(t) == bepos + 1 {
        trim += 1;
        t = &t[..t.len() - 1];
    }
    if trim > 0 {
        aepos -= trim;
        diffs -= trim;
    }
    // gap bases and runs: B's alone (I, IB), A's alone (D, DB)
    let (mut i_, mut d_, mut ib, mut db) = (0, 0, 0, 0);
    let mut p = 0;
    for &x in t {
        let q = p;
        p = x;
        if p < 0 {
            i_ += 1;
            ib += (p != q) as i32;
        } else {
            d_ += 1;
            db += (p != q) as i32;
        }
    }
    let m = aepos - abpos;
    let s = diffs - (i_ + d_);
    let x = m - d_ - s;
    // the blocks without gaps: lengths and starts in A and B, from 0
    let mut blocks: Vec<(i32, i32, i32)> = Vec::new();
    let (mut i, mut j) = (abpos + 1, bbpos + 1);
    for &p in t {
        let n;
        let (ai, bj) = (i - 1, j - 1);
        if p < 0 {
            n = -(p + i);
            i += n;
            j += n + 1;
        } else {
            n = p - j;
            i += n + 1;
            j += n;
        }
        if n > 0 {
            blocks.push((n, ai, bj));
        }
    }
    let n = aepos - i + 1;
    if n > 0 {
        blocks.push((n, i - 1, j - 1));
    }

    let (ca, cb) = (a.contigs[r.actg as usize], b.contigs[r.bctg as usize]);
    let (sa, sb) = (ca.seq as usize, cb.seq as usize);
    let (b1, b2) = b_ends(cb, r.comp, bbpos, bepos);
    let a0 = ca.start as i64;
    let _ = write!(
        out,
        "{x}\t{s}\t0\t0\t{db}\t{d_}\t{ib}\t{i_}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{b1}\t{b2}\t{}\t",
        if r.comp { '-' } else { '+' },
        a.names[sa],
        a.g.seq_len(sa),
        a0 + abpos as i64,
        a0 + aepos as i64,
        b.names[sb],
        b.g.seq_len(sb),
        blocks.len()
    );
    if r.comp {
        let alen = a.g.seq_len(sa) as i64;
        let bend = (cb.start + cb.len) as i64;
        for &(n, _, _) in blocks.iter().rev() {
            let _ = write!(out, "{n},");
        }
        out.push(b'\t');
        for &(n, ai, _) in blocks.iter().rev() {
            let _ = write!(out, "{},", alen - (a0 + ai as i64 + n as i64));
        }
        out.push(b'\t');
        for &(n, _, bj) in blocks.iter().rev() {
            let _ = write!(out, "{},", bend - (bj as i64 + n as i64));
        }
    } else {
        for &(n, _, _) in &blocks {
            let _ = write!(out, "{n},");
        }
        out.push(b'\t');
        for &(_, ai, _) in &blocks {
            let _ = write!(out, "{},", a0 + ai as i64);
        }
        out.push(b'\t');
        for &(_, _, bj) in &blocks {
            let _ = write!(out, "{},", cb.start as i64 + bj as i64);
        }
    }
    out.push(b'\n');
}

#[cfg(test)]
mod tests {
    use super::super::contig::contigs;
    use super::*;
    use std::io::Read;

    #[test]
    fn names_are_cut_at_c_white_space() {
        let g = Genome::from_seqs([("a b", "ACGT"), ("c\x0bd", "ACGT"), ("e\x0cf", "AC"), ("g\rh", "A"), ("ij", "ACG")]);
        let c = contigs(&g);
        assert_eq!(Side::new(&g, &c).names, ["a", "c", "e", "g", "ij"]);
    }

    /// An alignment from FastGA's .1aln (`aread bread comp abpos aepos bbpos
    /// bepos diffs`) and ALNtoPAF's line for it.
    fn check(a: &Side, b: &Side, line_: &str) -> bool {
        let f: Vec<&str> = line_.splitn(9, '\t').collect();
        let n = |i: usize| f[i].parse::<i32>().unwrap();
        let r = Aln {
            actg: n(0) as u32,
            bctg: n(1) as u32,
            comp: f[2] == "1",
            abpos: n(3),
            aepos: n(4),
            bbpos: n(5),
            bepos: n(6),
            diffs: n(7),
            list: 0,
            at: 0,
            mirror: false,
        };
        let mut out = Vec::new();
        line(&mut out, a, b, &r, FastgaVersion::V1_2);
        let got = String::from_utf8(out).unwrap();
        assert_eq!(got.trim_end(), f[8], "{line_}");
        true
    }

    fn data(f: &str) -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
    }

    /// Every alignment of FastGA's .1aln on the test genomes (a with b, b
    /// with a, each with itself, and a with b and with itself at `-f4 -c60
    /// -s400`; one thread) gives ALNtoPAF's line for it (`bench/fastga_paf.sh
    /// fixtures`).
    #[test]
    fn lines_are_alntopafs() {
        let mut s = String::new();
        let f = std::fs::File::open(data("fastga_paf.txt.gz")).unwrap();
        flate2::read::GzDecoder::new(f).read_to_string(&mut s).unwrap();
        let (ga, gb) = (Genome::open(data("a.fa.gz")).unwrap(), Genome::open(data("b.fa.gz")).unwrap());
        let (ca, cb) = (contigs(&ga), contigs(&gb));
        let (sa, sb) = (Side::new(&ga, &ca), Side::new(&gb, &cb));
        let mut n = 0;
        for block in s.split('>').skip(1) {
            let (name, lines) = block.split_once('\n').unwrap();
            let (x, y) = match name {
                "pair" | "pairopts" => (&sa, &sb),
                "swap" => (&sb, &sa),
                "selfa" | "selfopts" => (&sa, &sa),
                "selfb" => (&sb, &sb),
                _ => panic!("{name}"),
            };
            for l in lines.lines() {
                n += check(x, y, l) as usize;
            }
        }
        // 106 + 112 + 512 + 572 + 127 + 456 alignments
        assert_eq!(n, 1885);
    }

    /// The same on a pair of genomes or a genome with itself: set
    /// `MMAT_PAF_CASE` to `A B FILE` (B `-` for A with itself; FILE as
    /// `bench/fastga_paf.sh run` makes it, gzipped).
    #[test]
    #[ignore]
    fn lines_are_alntopafs_on_genomes() {
        let case = std::env::var("MMAT_PAF_CASE").expect("MMAT_PAF_CASE");
        let p: Vec<&str> = case.split_whitespace().collect();
        let ga = Genome::open(p[0]).unwrap();
        let gb = (p[1] != "-").then(|| Genome::open(p[1]).unwrap());
        let ca = contigs(&ga);
        let cb = gb.as_ref().map(contigs);
        let sa = Side::new(&ga, &ca);
        let sb = gb.as_ref().map(|g| Side::new(g, cb.as_ref().unwrap()));
        let mut s = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(p[2]).unwrap()).read_to_string(&mut s).unwrap();
        let mut n = 0;
        for l in s.lines() {
            n += check(&sa, sb.as_ref().unwrap_or(&sa), l) as usize;
        }
        eprintln!("{n} lines the same as ALNtoPAF's");
    }
}
