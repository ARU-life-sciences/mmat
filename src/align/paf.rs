//! FastGA's PAF lines, as ALNtoPAF writes them from FastGA's alignments by
//! default (`-paf`, ALNtoPAF.c:143-172 and 401-415).
//!
//! Positions are the contigs' moved to their sequences; on the reverse
//! strand B's are on its reverse complement, so they are taken from B's
//! contig's end. With no trace through the bases, columns 10 and 11 are
//! estimates from the lengths and differences: matches `(La + Lb - diffs) /
//! 2` and block `(La + Lb) / 2`, then mapping quality 255, `dv:f:` (A's
//! length less the matches, over A's length, to four places) and `df:i:`
//! (the differences). Names are cut at the first white space (C's
//! `isspace`).

use super::contig::Contig;
use super::hits::Aln;
use crate::Genome;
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

/// Appends the PAF line of an alignment of `a` with `b`.
pub(crate) fn line(out: &mut Vec<u8>, a: &Side, b: &Side, r: &Aln) {
    let comp = r.comp;
    let (ca, cb) = (a.contigs[r.actg as usize], b.contigs[r.bctg as usize]);
    let (sa, sb) = (ca.seq as usize, cb.seq as usize);
    let (ab, ae, bb, be) = (r.abpos as i64, r.aepos as i64, r.bbpos as i64, r.bepos as i64);
    let a0 = ca.start as i64;
    let (b1, b2) = if comp {
        let end = (cb.start + cb.len) as i64;
        (end - be, end - bb)
    } else {
        (cb.start as i64 + bb, cb.start as i64 + be)
    };
    let la = r.aepos - r.abpos;
    let block = la + (r.bepos - r.bbpos);
    let matches = (block - r.diffs) / 2;
    let _ = writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{b1}\t{b2}\t{matches}\t{}\t255\tdv:f:{:.4}\tdf:i:{}",
        a.names[sa],
        a.g.seq_len(sa),
        a0 + ab,
        a0 + ae,
        if comp { '-' } else { '+' },
        b.names[sb],
        b.g.seq_len(sb),
        block / 2,
        (la - matches) as f64 / la as f64,
        r.diffs
    );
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
        };
        let mut out = Vec::new();
        line(&mut out, a, b, &r);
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
