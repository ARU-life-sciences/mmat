//! `mmat align` against FastGA 1.2 on two small genomes cut from
//! ilPieNapi1.2 and ilPieNapi4.1 (tests/data/align, made by
//! bench/make_align_fixtures.py): the PAF (bench/fastga_paf.sh) and the
//! `-v` counts (bench/fastga_expected.py), through the library and the
//! command. The search along each hit and the removal of duplicates, call
//! by call (bench/fastga_calls.sh), and the counts with the index and seeds
//! in temp files, are checked inside the crate (src/align/tests_fastga.rs).
//! They have soft-masking, IUPAC letters, N and n runs, a contig too short
//! for a 40-mer, telomeric repeats (40-mers dropped as too frequent) and a
//! reverse-complemented duplicate. A genome with itself is run at 1, 2 and
//! 4 threads, since FastGA's self seed count depends on its thread count.

use std::collections::HashMap;
use std::io::Read;
use std::path::PathBuf;
use std::process::Command;

use mmat::Genome;
use mmat::align::{AlignOptions, GenomeAlignment, align, align_each, counts};

fn data(f: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
}

/// FastGA's lines for each case.
fn fastga() -> HashMap<String, String> {
    let t = std::fs::read_to_string(data("fastga.txt")).unwrap();
    let mut out = HashMap::new();
    for block in t.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        out.insert(name.to_string(), lines.to_string());
    }
    out
}

fn check(case: &str, a: &str, b: Option<&str>, opts: AlignOptions) {
    let want = &fastga()[case];
    let ga = Genome::open(data(a)).unwrap();
    let gb = b.map(|b| Genome::open(data(b)).unwrap());
    let n = counts(&ga, gb.as_ref(), &opts).unwrap();
    assert_eq!(&n.fastga_report(&opts), want, "{case}");
}

/// The default options with `set` applied (the struct is non-exhaustive,
/// so it cannot be written out).
fn opts(set: impl FnOnce(&mut AlignOptions)) -> AlignOptions {
    let mut o = AlignOptions::default();
    set(&mut o);
    o
}

fn threads(t: usize) -> AlignOptions {
    opts(|o| o.threads = t)
}

/// FastGA's options other than the defaults: -f4 -c60 -s400.
fn fastga_opts(o: &mut AlignOptions) {
    o.freq = 4;
    o.chain_min = 60;
    o.chain_break = 400;
}

#[test]
fn pairs_match_fastga() {
    for t in [1, 2, 4] {
        check(&format!("pairT{t}"), "a.fa.gz", Some("b.fa.gz"), threads(t));
        check(&format!("swapT{t}"), "b.fa.gz", Some("a.fa.gz"), threads(t));
    }
}

#[test]
fn self_matches_fastga_at_each_thread_count() {
    for t in [1, 2, 4] {
        check(&format!("selfaT{t}"), "a.fa.gz", None, threads(t));
        check(&format!("selfbT{t}"), "b.fa.gz", None, threads(t));
    }
}

/// FastGA's PAF for each case, in its order at one thread: ALNtoPAF's line
/// after each of its records in bench/fastga_paf.sh's fixture.
fn fastga_paf() -> HashMap<String, String> {
    let mut gz = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data("fastga_paf.txt.gz")).unwrap())
        .read_to_string(&mut gz)
        .unwrap();
    let mut out = HashMap::new();
    for block in gz.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        let paf: String = lines.lines().map(|l| l.splitn(9, '\t').nth(8).unwrap().to_string() + "\n").collect();
        out.insert(name.to_string(), paf);
    }
    out
}

/// An alignment from [`align_each`] as FastGA's PAF line, from its fields
/// and methods alone.
fn paf_line(x: &GenomeAlignment, a: &Genome, b: &Genome) -> String {
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255\tdv:f:{:.4}\tdf:i:{}\n",
        a.name(x.query.seq),
        a.seq_len(x.query.seq),
        x.query.start,
        x.query.end,
        if x.reverse { '-' } else { '+' },
        b.name(x.target.seq),
        b.seq_len(x.target.seq),
        x.target.start,
        x.target.end,
        x.matches(),
        x.block_len(),
        x.divergence(),
        x.diffs
    )
}

/// The PAF end to end: FastGA's lines in FastGA's order at one thread, at
/// any thread count (FastGA's own order changes with -T, FG-12), with the
/// default options and with others; and the same alignments, in the same
/// order, from [`align_each`].
#[test]
fn paf_matches_fastga() {
    let want = fastga_paf();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let opts = opts(fastga_opts);
    for (case, a, b, o) in [
        ("pair", &ga, Some(&gb), AlignOptions::default()),
        ("swap", &gb, Some(&ga), AlignOptions::default()),
        ("selfa", &ga, None, AlignOptions::default()),
        ("selfb", &gb, None, AlignOptions::default()),
        ("pairopts", &ga, Some(&gb), opts.clone()),
        ("selfopts", &ga, None, opts.clone()),
    ] {
        for t in [1, 2, 4] {
            let mut o = o.clone();
            o.threads = t;
            let mut out = Vec::new();
            let n = align(a, b, &o, &mut out).unwrap();
            let got = String::from_utf8(out).unwrap();
            assert_eq!(got, want[case], "{case} at {t} threads");
            assert_eq!(n.non_redundant as usize, got.lines().count());
            let mut each = String::new();
            let m = align_each(a, b, &o, |x| {
                each += &paf_line(&x, a, b.unwrap_or(a));
                Ok(())
            })
            .unwrap();
            assert_eq!(each, want[case], "{case} at {t} threads, align_each");
            assert_eq!(m, n);
        }
    }
}

/// With no alignments FastGA fails and writes nothing (FG-13); mmat writes
/// nothing, and that is all.
#[test]
fn no_alignments_no_lines() {
    let mut x: u64 = 88172645463325252;
    let mut seq = |n: usize| -> String {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 30) as usize & 3] as char
            })
            .collect()
    };
    let (s1, s2) = (seq(50_000), seq(50_000));
    let (g1, g2) = (Genome::from_seqs([("e1", s1)]), Genome::from_seqs([("e2", s2)]));
    let mut out = Vec::new();
    let n = align(&g1, Some(&g2), &threads(2), &mut out).unwrap();
    assert!(out.is_empty());
    assert_eq!((n.alignments, n.non_redundant), (0, 0));
    assert!(n.fastga_report(&AlignOptions::default()).ends_with("0 non-redundant aln's of ave len 0\n"));
}

#[test]
fn options_match_fastga() {
    let o = opts(|o| {
        fastga_opts(o);
        o.threads = 1;
    });
    check("pairopts", "a.fa.gz", Some("b.fa.gz"), o.clone());
    check("selfopts", "a.fa.gz", None, o);
}

/// `mmat align` writes the PAF to stdout or a file, with FastGA's `-v`
/// counts on stderr if asked.
#[test]
fn command_line_paf() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let (a, b) = (data("a.fa.gz"), data("b.fa.gz"));
    let out = Command::new(mmat).args(["align", "-t", "2", "-v"]).arg(&a).arg(&b).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga_paf()["pair"]);
    assert_eq!(String::from_utf8(out.stderr).unwrap(), fastga()["pairT2"]);
    let f = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-align-{}.paf", std::process::id()));
    let out = Command::new(mmat).args(["align", "-t", "1", "-o"]).arg(&f).arg(&a).output().unwrap();
    assert!(out.status.success() && out.stdout.is_empty() && out.stderr.is_empty());
    assert_eq!(std::fs::read_to_string(&f).unwrap(), fastga_paf()["selfa"]);
    std::fs::remove_file(&f).unwrap();
}

/// An error from [`align_each`]'s closure stops the run and comes back.
#[test]
fn align_each_stops_at_an_error() {
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let mut seen = 0;
    let r = align_each(&ga, None, &threads(2), |_| {
        seen += 1;
        if seen == 3 { Err(mmat::Error::Invalid("enough".into())) } else { Ok(()) }
    });
    assert!(matches!(r, Err(mmat::Error::Invalid(ref s)) if s == "enough"), "{r:?}");
    assert_eq!(seen, 3);
}

#[test]
fn command_line_counts() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let a = data("a.fa.gz");
    let b = data("b.fa.gz");
    let out = Command::new(mmat).args(["align", "--counts", "-t", "4"]).arg(&a).arg(&b).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga()["pairT4"]);
    let out = Command::new(mmat)
        .args(["align", "--counts", "-t", "1", "-f4", "-c60", "-s400", "--memory", "1K"])
        .arg(&a)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga()["selfopts"]);
    // a temp directory that isn't there is an error once seeds spill
    let out = Command::new(mmat)
        .args(["align", "--counts", "--memory", "1K", "-P", "/nonexistent/mmat-test"])
        .arg(&a)
        .arg(&b)
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("/nonexistent/mmat-test"));
    // sizes are checked
    let out = Command::new(mmat).args(["align", "--counts", "--memory", "lots"]).arg(&a).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("not a size"));
    // --counts takes a format only after '=', so a genome after it is a genome
    let out = Command::new(mmat).args(["align", "--counts", "-t", "1"]).arg(&a).arg(&b).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga()["pairT1"]);
}

/// `--counts=tsv`: a header and one row, the library's counts.
#[test]
fn command_line_counts_tsv() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let (a, b) = (data("a.fa.gz"), data("b.fa.gz"));
    let (ga, gb) = (Genome::open(&a).unwrap(), Genome::open(&b).unwrap());
    for (target, gt) in [(Some(&b), Some(&gb)), (None, None)] {
        let mut cmd = Command::new(mmat);
        cmd.args(["align", "--counts=tsv", "-t", "2"]).arg(&a);
        if let Some(t) = target {
            cmd.arg(t);
        }
        let out = cmd.output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let text = String::from_utf8(out.stdout).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 2, "{text}");
        let head: Vec<&str> = lines[0].split('\t').collect();
        let row: Vec<&str> = lines[1].split('\t').collect();
        assert_eq!(head.len(), 15);
        assert_eq!(row.len(), 15);
        assert_eq!(head[0], "#query_kmers_kept");
        let get = |name: &str| row[head.iter().position(|h| h.trim_start_matches('#') == name).unwrap()];
        let n = counts(&ga, gt, &threads(2)).unwrap();
        assert_eq!(get("query_kmers_kept"), n.index_a.kmers_kept.to_string());
        assert_eq!(get("query_positions_dropped"), n.index_a.positions_dropped.to_string());
        match n.index_b {
            Some(ib) => assert_eq!(get("target_kmers_dropped"), ib.kmers_dropped.to_string()),
            None => assert!(row[4..8].iter().all(|x| *x == "*"), "{text}"),
        }
        assert_eq!(get("seeds"), n.seeds.seeds.to_string());
        assert_eq!(get("seed_length"), n.seeds.length.to_string());
        assert_eq!(get("seed_positions"), n.seeds.positions.to_string());
        assert_eq!(get("hits"), n.hits.to_string());
        assert_eq!(get("alignments"), n.alignments.to_string());
        assert_eq!(get("non_redundant_bases"), n.non_redundant_bases.to_string());
        let paf = fastga_paf()[if target.is_some() { "pair" } else { "selfa" }].lines().count();
        assert_eq!(get("non_redundant"), paf.to_string());
    }
}

/// `MMAT_CALLS` makes the command write the call log, as
/// bench/fastga_calls.sh uses it (src/align/tests_fastga.rs checks the
/// log's lines against FastGA's).
#[test]
fn command_line_call_log() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let log = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-align-calls-{}", std::process::id()));
    let out = Command::new(mmat)
        .env("MMAT_CALLS", &log)
        .args(["align", "--counts", "-t", "2"])
        .arg(data("a.fa.gz"))
        .arg(data("b.fa.gz"))
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let text = std::fs::read_to_string(&log).unwrap();
    std::fs::remove_file(&log).unwrap();
    let kinds: std::collections::BTreeSet<&str> = text.lines().map(|l| l.split('\t').next().unwrap()).collect();
    assert!(kinds.contains("C") && kinds.contains("L") && kinds.contains("D"), "{kinds:?}");
}
