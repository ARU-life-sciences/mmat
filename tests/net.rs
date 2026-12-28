//! The one-to-one net (`mmat::net`, `mmat net`, `mmat align --one-to-one`)
//! on two small generated haplotypes: hap2 has a second, diverged copy of a
//! stretch of hap1 (a planted segmental duplication), an inversion, and a
//! sequence that overlaps two of hap1's (so that one alignment is cut where
//! a better one covers it). Every piece kept is checked base by base
//! against the genomes, through the library and through PAF.

use std::path::PathBuf;
use std::process::Command;

use mmat::align::{AlignOptions, align, align_each};
use mmat::net::{Net, NetOptions, net, piece_record};
use mmat::paf::{CigarTag, CsTag, Record};
use mmat::{Alignment, Genome, Span};

const MMAT: &str = env!("CARGO_BIN_EXE_mmat");

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn seq(&mut self, n: usize) -> String {
        (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize] as char).collect()
    }
    /// `s` with substitutions at `rate` and 1-3 base indels at a tenth of it.
    fn mutate(&mut self, s: &str, rate: f64) -> String {
        let mut out = String::with_capacity(s.len());
        let r = |x: &mut Rng| (x.next() % 1_000_000) as f64 / 1e6;
        for c in s.chars() {
            let x = r(self);
            if x < rate {
                out.push(*b"ACGT".iter().map(|&b| b as char).filter(|&b| b != c).collect::<Vec<_>>().get((self.next() % 3) as usize).unwrap());
            } else if x < rate * 1.05 {
                // deleted
            } else if x < rate * 1.1 {
                out.push(c);
                let n = 1 + (self.next() % 3) as usize;
                out.push_str(&self.seq(n));
            } else {
                out.push(c);
            }
        }
        out
    }
}

fn revcomp(s: &str) -> String {
    s.chars().rev().map(|c| match c { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).collect()
}

/// hap1 (the target) and hap2 (the query), with where the planted
/// duplicate is in hap2 (sequence 1, `dup`).
struct Pair {
    hap1: Genome,
    hap2: Genome,
    dup: (u64, u64),
    fasta: [String; 2],
}

fn pair() -> Pair {
    let mut r = Rng(0x9e37_79b9_7f4a_7c15);
    let (x, y, z, w) = (r.seq(40_000), r.seq(20_000), r.seq(40_000), r.seq(50_000));
    // hap1: c1 = X Y Z, c2 = W
    let c1 = format!("{x}{y}{z}");
    // hap2: h1 = X' Y' (close), h2 = Y'' Z' (Y'' 5% diverged), so h2's
    // alignment overlaps h1's on Y and is cut to Z
    let h1 = format!("{}{}", r.mutate(&x, 0.004), r.mutate(&y, 0.004));
    let h2 = format!("{}{}", r.mutate(&y, 0.05), r.mutate(&z, 0.004));
    // h3 = W' with an inversion of W's 20,000..24,000 and, at 30,000, a
    // second copy of X's 10,000..18,000, 2% diverged
    let inv = r.mutate(&revcomp(&w[20_000..24_000]), 0.004);
    let wm = r.mutate(&w, 0.004);
    let (wa, wb) = (wm[..20_000].to_string(), wm[24_000..].to_string());
    let copy = r.mutate(&x[10_000..18_000], 0.02);
    let cut = 30_000 - 24_000;
    let h3 = format!("{wa}{inv}{}{copy}{}", &wb[..cut], &wb[cut..]);
    let dup_at = (wa.len() + inv.len() + cut) as u64;
    let dup = (dup_at, dup_at + copy.len() as u64);
    let hap1 = Genome::from_seqs([("c1", c1.as_str()), ("c2", w.as_str())]);
    let hap2 = Genome::from_seqs([("h1", h1.as_str()), ("h2", h2.as_str()), ("h3", h3.as_str())]);
    let fa = |recs: &[(&str, &str)]| recs.iter().map(|(n, s)| format!(">{n}\n{s}\n")).collect::<String>();
    let fasta = [fa(&[("c1", &c1), ("c2", &w)]), fa(&[("h1", &h1), ("h2", &h2), ("h3", &h3)])];
    Pair { hap1, hap2, dup, fasta }
}

/// hap2's alignments with hap1, with their paths.
fn alignments(p: &Pair) -> Vec<Alignment> {
    let mut o = AlignOptions::default();
    o.cigar = CigarTag::Eqx;
    o.threads = 2;
    let mut v = Vec::new();
    align_each(&p.hap2, Some(&p.hap1), &o, |g| {
        v.push(g.alignment()?);
        Ok(())
    })
    .unwrap();
    v
}

fn overlap(a: &Span, b: &Span) -> u64 {
    if a.seq != b.seq { 0 } else { a.end.min(b.end).saturating_sub(a.start.max(b.start)) }
}

/// What every net must give: pieces that are real alignments of the
/// genomes, no base of either genome in two, and the bases kept listed.
fn check_net(n: &Net, alns: &[Alignment], p: &Pair) {
    for k in &n.kept {
        k.aln.verify(&p.hap2, &p.hap1).unwrap();
        let src = &alns[k.source];
        assert!(overlap(&k.aln.query, &src.query) == k.aln.query.len() && overlap(&k.aln.target, &src.target) == k.aln.target.len());
        assert_eq!(k.whole, k.aln == *src);
        if !k.whole {
            let c = k.aln.cigar(&p.hap2, &p.hap1);
            let ops: Vec<mmat::Op> = c.iter().map(|(op, _)| op).collect();
            assert!(ops.first() == Some(&mmat::Op::Match) && ops.last() == Some(&mmat::Op::Match), "{k:?}");
        }
        assert_eq!(n.chains[k.chain].fate, mmat::net::Fate::Kept);
    }
    for side in 0..2 {
        let mut spans: Vec<Span> = n.kept.iter().map(|k| if side == 0 { k.aln.query } else { k.aln.target }).collect();
        spans.sort();
        for w in spans.windows(2) {
            assert_eq!(overlap(&w[0], &w[1]), 0, "two kept alignments share bases: {w:?}");
        }
        // the bases kept: the spans, touching ones joined
        let mut joined: Vec<Span> = Vec::new();
        for s in spans {
            match joined.last_mut() {
                Some(l) if l.seq == s.seq && l.end == s.start => l.end = s.end,
                _ => joined.push(s),
            }
        }
        assert_eq!(joined, if side == 0 { n.query_once.clone() } else { n.target_once.clone() });
    }
}

#[test]
fn planted_duplication_one_copy_kept() {
    let p = pair();
    let alns = alignments(&p);
    let dup = Span::new(2, p.dup.0, p.dup.1);
    let x_copied = Span::new(0, 10_000, 18_000);
    // the aligner finds both copies of X's 10-18 kb
    assert!(alns.iter().any(|a| overlap(&a.query, &dup) > 7_000 && overlap(&a.target, &x_copied) > 7_000), "{alns:#?}");
    let n = net(&alns, &NetOptions::default()).unwrap();
    check_net(&n, &alns, &p);
    // only the allelic copy is kept: h1's, not h3's second copy
    let inside = Span::new(2, p.dup.0 + 200, p.dup.1 - 200);
    assert!(n.kept.iter().all(|k| overlap(&k.aln.query, &inside) == 0), "{:#?}", n.kept);
    assert_eq!(n.kept.iter().map(|k| overlap(&k.aln.target, &x_copied)).sum::<u64>(), 8_000);
    assert!(n.kept.iter().any(|k| k.aln.query.seq == 0 && overlap(&k.aln.target, &x_copied) == 8_000));
    // the inversion is kept, on the reverse strand
    let inv = Span::new(1, 20_100, 23_900);
    assert!(n.kept.iter().any(|k| k.aln.reverse && overlap(&k.aln.target, &inv) == inv.len()));
    // h2's alignment is cut where h1's covers Y: what is left is on Z
    let y = Span::new(0, 40_000, 60_000);
    let h2: Vec<_> = n.kept.iter().filter(|k| k.aln.query.seq == 1).collect();
    assert!(!h2.is_empty() && h2.iter().all(|k| overlap(&k.aln.target, &y) == 0), "{h2:#?}");
    assert!(h2.iter().map(|k| k.aln.target.len()).sum::<u64>() > 39_000);
    // a minimum score above every chain keeps nothing
    let mut o = NetOptions::default();
    o.min_score = i64::MAX;
    assert!(net(&alns, &o).unwrap().kept.is_empty());
}

/// The same through PAF: records parsed back to alignments, netted, and
/// the pieces' records written with their own ends, counts, cg:Z: and
/// cs:Z:, read back and checked against the genomes; in each form of the
/// two tags.
#[test]
fn paf_pieces_have_their_own_paths() {
    let p = pair();
    for (cg, cs) in [(CigarTag::Eqx, CsTag::Short), (CigarTag::M, CsTag::Long), (CigarTag::None, CsTag::Short), (CigarTag::Eqx, CsTag::None)] {
        let mut o = AlignOptions::default();
        o.cigar = cg;
        o.cs = cs;
        o.threads = 2;
        let mut buf = Vec::new();
        align(&p.hap2, Some(&p.hap1), &o, &mut buf).unwrap();
        let recs: Vec<Record> = String::from_utf8(buf).unwrap().lines().map(|l| l.parse().unwrap()).collect();
        let alns: Vec<Alignment> =
            recs.iter().map(|r| r.alignment(p.hap2.find(&r.query).unwrap(), p.hap1.find(&r.target).unwrap()).unwrap()).collect();
        let n = net(&alns, &NetOptions::default()).unwrap();
        check_net(&n, &alns, &p);
        assert!(n.kept.iter().any(|k| !k.whole), "no piece was cut");
        for k in &n.kept {
            let r = piece_record(&recs[k.source], k).unwrap();
            let back: Record = r.to_string().parse().unwrap();
            assert_eq!(back, r);
            let a = back.alignment(k.aln.query.seq, k.aln.target.seq).unwrap();
            assert_eq!(a, k.aln);
            if k.whole {
                assert_eq!(back, recs[k.source]);
                continue;
            }
            let c = k.aln.counts(&p.hap2, &p.hap1);
            assert_eq!((back.matches, back.block_len), (c.matches, c.columns()));
            match cg {
                CigarTag::Eqx => assert_eq!(back.tag("cg"), Some(k.aln.cigar(&p.hap2, &p.hap1).to_string().as_str())),
                CigarTag::M => assert_eq!(back.tag("cg"), Some(k.aln.cigar(&p.hap2, &p.hap1).to_m_string().as_str())),
                _ => assert_eq!(back.tag("cg"), None),
            }
            match cs {
                CsTag::Short => assert_eq!(back.tag("cs"), Some(k.aln.cs(&p.hap2, &p.hap1).as_str())),
                CsTag::Long => assert_eq!(back.tag("cs"), Some(k.aln.cs_long(&p.hap2, &p.hap1).as_str())),
                _ => assert_eq!(back.tag("cs"), None),
            }
            assert_eq!(back.tag("df"), Some(c.diffs().to_string().as_str()));
        }
    }
}

/// A scratch directory for one test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-net-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }
    fn path(&self, f: &str) -> String {
        self.0.join(f).to_str().unwrap().to_string()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run(args: &[&str]) -> (String, String) {
    let o = Command::new(MMAT).args(args).output().unwrap();
    let (out, err) = (String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap());
    assert!(o.status.success(), "mmat {args:?}: {err}");
    (out, err)
}

fn tag<'a>(line: &'a str, t: &str) -> Option<&'a str> {
    line.split('\t').find_map(|f| f.strip_prefix(t))
}

#[test]
fn net_command_and_align_one_to_one() {
    let s = Scratch::new("cmd");
    let p = pair();
    let (h1, h2) = (s.path("hap1.fa"), s.path("hap2.fa"));
    std::fs::write(&h1, &p.fasta[0]).unwrap();
    std::fs::write(&h2, &p.fasta[1]).unwrap();
    let (paf, _) = run(&["align", "-F", "pafxs", "-t", "2", &h2, &h1]);
    let in_paf = s.path("aln.paf");
    std::fs::write(&in_paf, &paf).unwrap();
    let (qb, tb) = (s.path("q.bed"), s.path("t.bed"));
    let (all, err) = run(&["net", &in_paf, "--all", "-v", "--query-bed", &qb, "--target-bed", &tb]);
    assert!(err.starts_with("mmat net: "), "{err}");
    // every input record is there, in order: as it was (nt:A:K or D), or
    // as pieces within it (nt:A:P)
    let kinds: Vec<&str> = all.lines().map(|l| tag(l, "nt:A:").unwrap()).collect();
    for k in ["K", "P", "D"] {
        assert!(kinds.contains(&k), "no nt:A:{k}");
    }
    let mut out = all.lines().map(|l| l.parse::<Record>().unwrap()).peekable();
    for r in paf.lines().map(|l| l.parse::<Record>().unwrap()) {
        let o = out.next().unwrap();
        match o.tag("nt").unwrap() {
            "K" | "D" => assert_eq!(Record { tags: o.tags[..o.tags.len() - 3].to_vec(), ..o.clone() }, r),
            _ => {
                let mut o = Some(o);
                while let Some(x) = o.take().or_else(|| out.next_if(|x| x.tag("nt") == Some("P") && x.query == r.query && x.query_start >= r.query_start && x.query_end <= r.query_end)) {
                    assert!(x.target == r.target && x.reverse == r.reverse && x.target_start >= r.target_start && x.target_end <= r.target_end);
                }
            }
        }
    }
    assert!(out.next().is_none());
    let (kept, _) = run(&["net", &in_paf]);
    assert_eq!(kept, all.lines().filter(|l| tag(l, "nt:A:") != Some("D")).map(|l| format!("{l}\n")).collect::<String>());
    // the BED files: the kept records' spans, joined where they touch
    let mut want = String::new();
    let mut last: Option<(String, u64, u64)> = None;
    let mut spans: Vec<(String, u64, u64)> =
        kept.lines().map(|l| l.parse::<Record>().unwrap()).map(|r| (r.target.clone(), r.target_start, r.target_end)).collect();
    spans.sort();
    for (n, a, b) in spans {
        match &mut last {
            Some((ln, _, le)) if *ln == n && *le == a => *le = b,
            _ => {
                if let Some((ln, ls, le)) = last.take() {
                    want += &format!("{ln}\t{ls}\t{le}\n");
                }
                last = Some((n, a, b));
            }
        }
    }
    if let Some((ln, ls, le)) = last {
        want += &format!("{ln}\t{ls}\t{le}\n");
    }
    assert_eq!(std::fs::read_to_string(&tb).unwrap(), want);
    assert!(!std::fs::read_to_string(&qb).unwrap().is_empty());
    // align --one-to-one gives what mmat net keeps
    let (one, _) = run(&["align", "-F", "pafxs", "-t", "2", "--one-to-one", &h2, &h1]);
    assert_eq!(one, kept);
    // gzip input and stdin read the same
    let gz = s.path("aln.paf.gz");
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    std::io::Write::write_all(&mut e, paf.as_bytes()).unwrap();
    std::fs::write(&gz, e.finish().unwrap()).unwrap();
    assert_eq!(run(&["net", &gz]).0, kept);
    let o = Command::new(MMAT)
        .args(["net", "-"])
        .stdin(std::fs::File::open(&in_paf).unwrap())
        .output()
        .unwrap();
    assert_eq!(String::from_utf8(o.stdout).unwrap(), kept);
}

#[test]
fn net_command_paftools_rule() {
    let s = Scratch::new("paftools");
    // paftools.js call's sweep (worked by hand in src/net.rs): out of order,
    // with an unmapped record, as minimap2 writes them
    let line = |t: &str, ts: u64, te: u64, block: u64, tags: &str| {
        format!("q\t1000000\t0\t{}\t+\t{t}\t1000000\t{ts}\t{te}\t{block}\t{block}\t60{tags}\n", te - ts)
    };
    let paf = [
        line("d", 30_000, 90_000, 60_000, "\ttp:A:P"),
        line("c", 60_000, 180_000, 120_000, ""),
        line("c", 0, 100_000, 100_000, ""),
        "u\t500\t*\t*\t*\t*\t*\t*\t*\t*\t*\t0\n".to_string(),
        line("c", 150_000, 170_000, 20_000, ""),
        line("c", 175_000, 176_000, 1_000, ""),
        line("c", 172_000, 179_000, 60_000, "\ts1:i:5"),
        line("d", 0, 20_000, 20_000, "\ttp:A:P"),
    ]
    .concat();
    let f = s.path("in.paf");
    std::fs::write(&f, &paf).unwrap();
    let r = s.path("R.bed");
    let (out, err) = run(&["net", "--paftools", &f, "--target-bed", &r, "-v"]);
    assert_eq!(std::fs::read_to_string(&r).unwrap(), "c\t0\t60000\nc\t100000\t150000\nc\t170000\t180000\nd\t30000\t90000\n");
    assert!(err.contains("180000 target bases covered by exactly one alignment"), "{err}");
    let ends: Vec<&str> = out.lines().map(|l| l.split('\t').nth(7).unwrap()).collect();
    assert_eq!(ends, ["30000", "60000", "0"]);
    assert!(out.lines().all(|l| tag(l, "nt:A:") == Some("K")));
    // -L and -l as paftools.js call's: with -L 20000 the 20 kb records count
    let (_, _) = run(&["net", "--paftools", &f, "--target-bed", &r, "-L", "20000"]);
    assert_eq!(std::fs::read_to_string(&r).unwrap(), "c\t0\t60000\nc\t100000\t150000\nc\t170000\t180000\nd\t0\t20000\nd\t30000\t90000\n");
}

#[test]
fn net_command_errors() {
    let s = Scratch::new("errors");
    let f = s.path("nopath.paf");
    std::fs::write(&f, "q\t100\t0\t100\t+\tt\t100\t0\t100\t100\t100\t60\tcg:Z:100M\n").unwrap();
    let o = Command::new(MMAT).args(["net", &f]).output().unwrap();
    let err = String::from_utf8(o.stderr).unwrap();
    assert!(!o.status.success() && err.contains("record 1") && err.contains("no path"), "{err}");
    let o = Command::new(MMAT).args(["net", &f, "-l", "5"]).output().unwrap();
    assert!(!o.status.success());
    let o = Command::new(MMAT).args(["net", "--paftools", &f, "--query-bed", &s.path("q.bed")]).output().unwrap();
    assert!(!o.status.success() && String::from_utf8(o.stderr).unwrap().contains("--target-bed"));
    // align --one-to-one needs two genomes and a path
    let g = s.path("g.fa");
    std::fs::write(&g, ">a\nACGTACGTAC\n").unwrap();
    for args in [vec!["align", "--one-to-one", "-F", "pafx", g.as_str()], vec!["align", "--one-to-one", g.as_str(), g.as_str()]] {
        let o = Command::new(MMAT).args(&args).output().unwrap();
        assert!(!o.status.success() && String::from_utf8(o.stderr).unwrap().contains("--one-to-one"), "{args:?}");
    }
}
