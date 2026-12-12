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

use mmat::align::{AlignOptions, FastgaVersion, GenomeAlignment, align, align_each, align_psl, counts};
use mmat::paf::{CigarTag, CsTag};
use mmat::{Genome, Op};

fn data(f: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
}

/// FastGA's lines for each case.
fn fastga() -> HashMap<String, String> {
    let t = std::fs::read_to_string(data("fastga.txt")).unwrap().replace("\r\n", "\n");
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
    o.fastga = FastgaVersion::V1_2;
    set(&mut o);
    o
}

fn v12_default() -> AlignOptions {
    opts(|_| {})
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
        ("pair", &ga, Some(&gb), v12_default()),
        ("swap", &gb, Some(&ga), v12_default()),
        ("selfa", &ga, None, v12_default()),
        ("selfb", &gb, None, v12_default()),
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

/// FastGA's `-pafx`, `-pafm` and `-psl` lines for each case, in its order
/// at one thread: columns 10-24, 25-39 and 40-60 of bench/fastga_paf.sh's
/// `cigars` fixture (the first nine are the alignment's .1aln record).
fn fastga_paths() -> HashMap<String, [String; 3]> {
    let mut gz = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data("fastga_cigar.txt.gz")).unwrap())
        .read_to_string(&mut gz)
        .unwrap();
    let mut out = HashMap::new();
    for block in gz.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        let mut f: [String; 3] = Default::default();
        for l in lines.lines() {
            let c: Vec<&str> = l.split('\t').collect();
            assert_eq!(c.len(), 60, "{l}");
            for (k, r) in [(0, 9..24), (1, 24..39), (2, 39..60)] {
                f[k] += &c[r].join("\t");
                f[k].push('\n');
            }
        }
        out.insert(name.to_string(), f);
    }
    out
}

/// FastGA's `-pafx`, `-pafm` and `-psl` (each alignment's path found again
/// from its trace points, as ALNtoPAF and ALNtoPSL find it): the same lines
/// in FastGA's order at one thread, at any thread count; and through
/// [`align_each`] the same alignments, whose paths agree with the bases
/// and give [`GenomeAlignment::matches`].
#[test]
fn paths_match_fastga() {
    let want = fastga_paths();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let opts = opts(fastga_opts);
    let mut extras = 0;
    for (case, a, b, o) in [
        ("pair", &ga, Some(&gb), v12_default()),
        ("swap", &gb, Some(&ga), v12_default()),
        ("selfa", &ga, None, v12_default()),
        ("selfb", &gb, None, v12_default()),
        ("pairopts", &ga, Some(&gb), opts.clone()),
        ("selfopts", &ga, None, opts.clone()),
    ] {
        let lines = want[case][0].lines().count();
        for t in [1, 3] {
            let mut o = o.clone();
            o.threads = t;
            // -pafm differs from -pafx in its CIGAR's letters only: once
            for (k, tag) in [(0, CigarTag::Eqx), (1, CigarTag::M)].into_iter().filter(|&(k, _)| t == 3 || k == 0) {
                o.cigar = tag;
                let mut out = Vec::new();
                let n = align(a, b, &o, &mut out).unwrap();
                assert_eq!(String::from_utf8(out).unwrap(), want[case][k], "{case} {tag:?} at {t} threads");
                assert_eq!(n.non_redundant as usize, lines);
            }
            let mut out = Vec::new();
            align_psl(a, b, &o, &mut out).unwrap();
            assert_eq!(String::from_utf8(out).unwrap(), want[case][2], "{case} PSL at {t} threads");
            o.cigar = CigarTag::Eqx;
            let tb = b.unwrap_or(a);
            let (mut each, mut extra) = (String::new(), 0);
            align_each(a, b, &o, |x| {
                let c = x.cigar.clone().expect("a path was asked for");
                let line = paf_line(&x, a, tb);
                each += &format!("{}\tcg:Z:{c}\n", line.trim_end());
                // FastGA's differences add up those between trace points,
                // which can be a few more than the CIGAR's (112 of the 1,885)
                let eq: u64 = c.iter().filter(|&(op, _)| op == Op::Match).map(|(_, n)| n).sum();
                let more = x.diffs - c.counts().diffs();
                assert!(more <= 4 && eq == x.matches() + more, "{x:?}");
                assert_eq!(c.counts().columns(), x.block_len());
                extra += more;
                x.alignment().unwrap().verify(a, tb).unwrap();
                Ok(())
            })
            .unwrap();
            assert_eq!(each, want[case][0], "{case} at {t} threads, align_each");
            extras += extra;
        }
    }
    // the differences FastGA counts beyond its CIGARs', in all six cases (twice)
    assert_eq!(extras, 2 * EXTRA_DIFFS);
}

/// FastGA's `df:i:` less its CIGAR's `X`, `I` and `D`, over the alignments
/// of [`fastga_paths`].
const EXTRA_DIFFS: u64 = 137;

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
    assert!(n.fastga_report(&v12_default()).ends_with("0 non-redundant aln's of ave len 0\n"));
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
    let out = Command::new(mmat).args(["align", "--fastga", "1.2", "-t", "2", "-v"]).arg(&a).arg(&b).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga_paf()["pair"]);
    assert_eq!(String::from_utf8(out.stderr).unwrap(), fastga()["pairT2"]);
    let f = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-align-{}.paf", std::process::id()));
    let out = Command::new(mmat).args(["align", "--fastga", "1.2", "-t", "1", "-o"]).arg(&f).arg(&a).output().unwrap();
    assert!(out.status.success() && out.stdout.is_empty() && out.stderr.is_empty());
    assert_eq!(std::fs::read_to_string(&f).unwrap(), fastga_paf()["selfa"]);
    std::fs::remove_file(&f).unwrap();
}

/// `mmat align -F pafx|pafm|psl` writes FastGA's `-pafx`, `-pafm` and
/// `-psl` lines.
#[test]
fn command_line_paths() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let want = fastga_paths();
    for (k, f) in ["pafx", "pafm", "psl"].iter().enumerate() {
        let out = Command::new(mmat).args(["align", "--fastga", "1.2", "-t", "2", "-F", f]).arg(data("a.fa.gz")).arg(data("b.fa.gz")).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert_eq!(String::from_utf8(out.stdout).unwrap(), want["pair"][k], "-F {f}");
    }
}

fn sorted(s: &str) -> Vec<&str> {
    let mut l: Vec<&str> = s.lines().collect();
    l.sort_unstable();
    l
}

/// `mmat compat FastGA` takes FastGA's command lines as they are, with
/// genomes named as FastGA finds them, and gives FastGA's lines once
/// sorted, and its `-v` counts; what mmat does not do is refused in one
/// line, exit status 1, with nothing on stdout.
#[test]
fn compat_fastga() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let (paf, paths, v) = (fastga_paf(), fastga_paths(), fastga());
    let fg = |args: &str| {
        Command::new(mmat)
            .args(["compat", "FastGA", "--fastga=1.2"])
            .args(args.split(' '))
            .current_dir(data(""))
            .env("TMPDIR", &tmp)
            .output()
            .unwrap()
    };
    for (args, want, counts) in [
        ("-v -T1 a.fa.gz b.fa.gz", &paf["pair"], Some("pairT1")),
        ("-paf a b.fa", &paf["pair"], None),
        ("-T2 -pafx a b", &paths["pair"][0], None),
        ("-pafm -T4 -v b.fa.gz a.fa.gz", &paths["swap"][1], Some("swapT4")),
        ("-psl a.fa.gz", &paths["selfa"][2], None),
        ("-paf -pafx -v -T2 b", &paths["selfb"][0], Some("selfbT2")),
        ("-f4 -c60 -s400 -T1 -v -pafx a.fa.gz b.fa.gz", &paths["pairopts"][0], Some("pairopts")),
        ("-psl -P. -f4 -c60 -s400 a.fa", &paths["selfopts"][2], None),
    ] {
        let out = fg(args);
        assert!(out.status.success(), "{args}: {}", String::from_utf8_lossy(&out.stderr));
        assert_eq!(sorted(&String::from_utf8(out.stdout).unwrap()), sorted(want), "{args}");
        let err = String::from_utf8(out.stderr).unwrap();
        assert_eq!(err, counts.map_or("", |c| &v[c]), "{args}");
    }
    // FastGA's own files: a .1gdb named, or a .gix beside the FASTA
    let dir = tmp.join(format!("mmat-compat-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::copy(data("a.fa.gz"), dir.join("x.fa.gz")).unwrap();
    std::fs::write(dir.join("x.gix"), "").unwrap();
    std::fs::write(dir.join("y.1gdb"), "").unwrap();
    let (x, y) = (dir.join("x.fa.gz"), dir.join("y"));
    let (x, y) = (x.to_str().unwrap(), y.to_str().unwrap());
    for (args, msg) in [
        (format!("-1:out.1aln {x}"), "-1:out.1aln: FastGA's .1aln output is not written by mmat"),
        (x.to_string(), "x.gix is there, which FastGA would align"),
        (y.to_string(), "FastGA's genome databases (.1gdb) are not read by mmat"),
        ("-k a.fa.gz".into(), "-k (keep FastGA's .1gdb and .gix files) is not supported"),
        ("-S a.fa.gz".into(), "-S (FastGA's hidden symmetric seeds) is not supported"),
        ("-l50 a.fa.gz".into(), "-l50: mmat keeps the alignments FastGA keeps by default only"),
        ("-i.7 a.fa.gz".into(), "-i.7: mmat keeps the alignments FastGA keeps without -i only"),
        ("-i.5 a.fa.gz".into(), "'-i' minimum alignment similarity must be in [0.55,1.0)"),
        ("-pafz a.fa.gz".into(), "Do not recognize option -pafz"),
        ("-f300 a.fa.gz".into(), "The maximum allowable frequency cutoff is 255"),
        ("-c-1 a.fa.gz".into(), "minimum seed cover must be non-negative (-1)"),
        ("-Tx a.fa.gz".into(), "-T 'x' argument is not an integer"),
        ("-vq a.fa.gz".into(), "-q is an illegal option"),
        ("nothere".into(), "Could not find nothere or a fasta or 1-code extension there of"),
        ("a b a".into(), "FastGA takes one or two genomes"),
    ] {
        let out = fg(&args);
        let err = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(1), "{args}: {err}");
        assert!(out.stdout.is_empty(), "{args}");
        assert!(err.starts_with("mmat: ") && err.contains(msg) && err.lines().count() == 1, "{args}: {err}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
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
    let out = Command::new(mmat).args(["align", "--fastga", "1.2", "--counts", "-t", "4"]).arg(&a).arg(&b).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga()["pairT4"]);
    let out = Command::new(mmat)
        .args(["align", "--fastga", "1.2", "--counts", "-t", "1", "-f4", "-c60", "-s400", "--memory", "1K"])
        .arg(&a)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), fastga()["selfopts"]);
    // a temp directory that isn't there is an error once seeds spill
    let out = Command::new(mmat)
        .args(["align", "--fastga", "1.2", "--counts", "--memory", "1K", "-P", "/nonexistent/mmat-test"])
        .arg(&a)
        .arg(&b)
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("/nonexistent/mmat-test"));
    // sizes are checked
    let out = Command::new(mmat).args(["align", "--fastga", "1.2", "--counts", "--memory", "lots"]).arg(&a).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8(out.stderr).unwrap().contains("not a size"));
    // --counts takes a format only after '=', so a genome after it is a genome
    let out = Command::new(mmat).args(["align", "--fastga", "1.2", "--counts", "-t", "1"]).arg(&a).arg(&b).output().unwrap();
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
        cmd.args(["align", "--fastga", "1.2", "--counts=tsv", "-t", "2"]).arg(&a);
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

/// FNV-1a 64-bit hash over sorted lines (each followed by `\n`), matching
/// exact byte-for-byte output of C FastGA 1.5.1 once sorted.
fn fnv1a_sorted(bytes: &[u8]) -> (usize, u64) {
    let mut lines: Vec<&[u8]> = bytes.split(|&b| b == b'\n').filter(|l| !l.is_empty()).collect();
    lines.sort_unstable();
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for line in &lines {
        for &b in *line {
            h = (h ^ b as u64).wrapping_mul(0x0100_0000_01b3);
        }
        h = (h ^ b'\n' as u64).wrapping_mul(0x0100_0000_01b3);
    }
    (lines.len(), h)
}

/// FastGA 1.5.1 parity (the default): TMap syncmer sampling, deferred
/// frequency filtering, truncated `dv:f:`, `-pafs` / `-pafS` (`cs:Z:` tags),
/// `-psl`, self-alignment without ring wrap, and thread-count determinism.
#[test]
fn fastga_v15_paf_cs_psl_and_counts() {
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();

    // Pairwise formats against C FastGA 1.5.1 + ALNtoPAF / ALNtoPSL
    for (cigar, cs, want_lines, want_hash) in [
        (CigarTag::None, CsTag::None, 97, 0x9313_0846_3bf4_aab9),
        (CigarTag::Eqx, CsTag::None, 97, 0xe22d_48c6_b94e_56ec),
        (CigarTag::M, CsTag::None, 97, 0xe568_86a2_c687_4362),
        (CigarTag::None, CsTag::Short, 97, 0x9248_a93f_8d2f_32de),
        (CigarTag::None, CsTag::Long, 97, 0x00a3_3777_9095_43b8),
        (CigarTag::Eqx, CsTag::Short, 97, 0x9a47_8739_739f_c221),
        (CigarTag::M, CsTag::Long, 97, 0x0705_5004_385d_f957),
    ] {
        let mut ref_out = None;
        for t in [1, 2, 4] {
            let mut o = AlignOptions::default();
            o.threads = t;
            o.cigar = cigar;
            o.cs = cs;
            let mut out = Vec::new();
            let n = align(&ga, Some(&gb), &o, &mut out).unwrap();
            assert_eq!(n.non_redundant as usize, want_lines);
            assert_eq!(fnv1a_sorted(&out), (want_lines, want_hash), "{cigar:?} {cs:?} T{t}");
            if t == 2 && cigar == CigarTag::None && cs == CsTag::None {
                assert_eq!(
                    n.fastga_report(&o),
                    "  Sampled:        272049 ( 77.8%) kmers/positions\n\
                     \x20 Sampled:        257762 ( 78.2%) kmers/positions\n\
                     \x20 Total seeds = 36345, ave. len = 23.4, seeds per genome position = 0.1\n\
                     \x20 Total hits over 85bp = 111, 120 aln's, 97 non-redundant aln's of ave len 1249\n"
                );
            }
            if let Some(prev) = &ref_out {
                assert_eq!(&out, prev, "deterministic order across -t");
            } else {
                ref_out = Some(out);
            }
        }
    }

    // PSL, swap (b vs a), non-default options (-f4 -c60 -s400), and self
    let mut out = Vec::new();
    let mut o = AlignOptions::default();
    o.threads = 2;
    align_psl(&ga, Some(&gb), &o, &mut out).unwrap();
    assert_eq!(fnv1a_sorted(&out), (97, 0x0f72_ce07_35cc_cb1e));

    out.clear();
    o.cigar = CigarTag::Eqx;
    o.cs = CsTag::Short;
    align(&gb, Some(&ga), &o, &mut out).unwrap();
    assert_eq!(fnv1a_sorted(&out), (149, 0x70fd_aaf9_3846_b94a));

    out.clear();
    let mut o_opts = AlignOptions::default();
    fastga_opts(&mut o_opts);
    o_opts.threads = 1;
    align(&ga, Some(&gb), &o_opts, &mut out).unwrap();
    assert_eq!(fnv1a_sorted(&out), (126, 0xba76_0703_88a0_96f0));

    for (g, want_lines, paf_hash, pafxs_hash, psl_hash, want_seeds) in [
        (&ga, 501, 0x99a5_b69d_8c5b_b37d, 0x679c_09b9_1c58_cab0, 0x67e0_5654_da85_ed54, 88087),
        (&gb, 566, 0x89b8_e282_cc40_5cdf, 0xdb17_a557_a66f_e737, 0xe3a3_5ccf_3141_8de5, 61594),
    ] {
        let mut o = AlignOptions::default();
        o.threads = 2;
        out.clear();
        let n = align(g, None, &o, &mut out).unwrap();
        assert_eq!(n.seeds.seeds, want_seeds);
        assert_eq!(fnv1a_sorted(&out), (want_lines, paf_hash));

        o.cigar = CigarTag::Eqx;
        o.cs = CsTag::Short;
        o.threads = 4;
        out.clear();
        align(g, None, &o, &mut out).unwrap();
        assert_eq!(fnv1a_sorted(&out), (want_lines, pafxs_hash));

        o.threads = 1;
        out.clear();
        align_psl(g, None, &o, &mut out).unwrap();
        assert_eq!(fnv1a_sorted(&out), (want_lines, psl_hash));
    }
}

/// FastGA 1.5.1 soft-masking: FASTA lower-case (`-M`), external `.bed` /
/// `.bed.gz` interval files, their union, and `mmat compat FastGA`.
#[test]
fn fastga_v15_soft_masking_and_bed_union() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write as _;

    let mmat = env!("CARGO_BIN_EXE_mmat");
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-v15-mask-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let a_path = dir.join("a.fa.gz");
    let b_path = dir.join("b.fa.gz");
    std::fs::copy(data("a.fa.gz"), &a_path).unwrap();
    std::fs::copy(data("b.fa.gz"), &b_path).unwrap();

    let ga = Genome::open(&a_path).unwrap();
    let gb = Genome::open(&b_path).unwrap();

    // 1. Implicit FASTA lower-case soft-masking (-M)
    let mut o = AlignOptions::default();
    o.threads = 2;
    o.soft_mask = true;
    let mut out = Vec::new();
    let n = align(&ga, Some(&gb), &o, &mut out).unwrap();
    assert_eq!((n.seeds.seeds, n.hits, n.alignments, n.non_redundant), (27351, 77, 84, 71));
    assert_eq!(fnv1a_sorted(&out), (71, 0x0075_cfd2_7acd_c52a));

    o.cigar = CigarTag::Eqx;
    o.cs = CsTag::Short;
    out.clear();
    align(&ga, Some(&gb), &o, &mut out).unwrap();
    assert_eq!(fnv1a_sorted(&out), (71, 0x10a2_76f3_dee1_a588));

    // 2. External BED (.bed and .bed.gz) + union with FASTA lower-case
    let (a0, a1, b0) = (ga.name(0), ga.name(1), gb.name(0));
    let bed_a1 = dir.join("mask_a1.bed");
    let bed_a2_gz = dir.join("mask_a2.bed.gz");
    let bed_b1 = dir.join("mask_b1.bed");
    std::fs::write(&bed_a1, format!("# comment\n{a0}\t1000\t25000\n{a0}\t24000\t40000\n")).unwrap();
    {
        let mut enc = GzEncoder::new(std::fs::File::create(&bed_a2_gz).unwrap(), Compression::fast());
        write!(enc, "track name=repeats\n{a0}\t39500\t55000\n{a1}\t500\t30000\n").unwrap();
        enc.finish().unwrap();
    }
    std::fs::write(&bed_b1, format!("{b0}\t2000\t35000\n")).unwrap();

    // BED-only (ignoring FASTA lowercase)
    let mut o_bed = AlignOptions::default();
    o_bed.threads = 2;
    o_bed.mask_a = vec![bed_a1.clone(), bed_a2_gz.clone()];
    o_bed.mask_b = vec![bed_b1.clone()];
    out.clear();
    align(&ga, Some(&gb), &o_bed, &mut out).unwrap();
    assert_eq!(fnv1a_sorted(&out), (63, 0x1975_948a_ffd6_d279));

    // Union of FASTA lowercase (-M) + multiple BED(.gz) files
    o_bed.soft_mask = true;
    out.clear();
    let n = align(&ga, Some(&gb), &o_bed, &mut out).unwrap();
    assert_eq!((n.seeds.seeds, n.hits, n.alignments, n.non_redundant), (21479, 53, 60, 51));
    assert_eq!(fnv1a_sorted(&out), (51, 0x92ce_a8d8_fa50_ba8b));

    // Self alignment with union of FASTA lowercase + multiple BED(.gz) files
    let mut o_self = AlignOptions::default();
    o_self.threads = 2;
    o_self.soft_mask = true;
    o_self.mask_a = vec![bed_a1.clone(), bed_a2_gz.clone()];
    out.clear();
    let n_self = align(&ga, None, &o_self, &mut out).unwrap();
    assert_eq!((n_self.seeds.seeds, n_self.hits, n_self.alignments, n_self.non_redundant), (32349, 222, 253, 160));
    assert_eq!(fnv1a_sorted(&out), (160, 0x6d7f_a6fe_0274_aa12));

    // 3. CLI `mmat align` and `mmat compat FastGA` with #, #mask.bed(.gz), -L:, -pafxs, and -f300
    let cli_out = Command::new(mmat)
        .args(["align", "-M", "--mask-query"])
        .arg(&bed_a1)
        .arg("--mask-query")
        .arg(&bed_a2_gz)
        .arg("--mask-target")
        .arg(&bed_b1)
        .args(["-t", "2", "-F", "pafxs"])
        .arg(&a_path)
        .arg(&b_path)
        .output()
        .unwrap();
    assert!(cli_out.status.success(), "{}", String::from_utf8_lossy(&cli_out.stderr));
    assert_eq!(fnv1a_sorted(&cli_out.stdout), (51, 0x2bcd_65cb_f343_c2f2));

    let compat_out = Command::new(mmat)
        .args([
            "compat",
            "FastGA",
            "-T2",
            "-L:compat.log",
            "-pafxs",
            "a.fa.gz",
            "#",
            "#mask_a1.bed",
            "#mask_a2.bed.gz",
            "b.fa.gz",
            "#mask_b1",
        ])
        .current_dir(&dir)
        .env("TMPDIR", &dir)
        .output()
        .unwrap();
    assert!(compat_out.status.success(), "{}", String::from_utf8_lossy(&compat_out.stderr));
    assert_eq!(compat_out.stdout, cli_out.stdout);
    let log_text = std::fs::read_to_string(dir.join("compat.log")).unwrap();
    assert!(log_text.contains("Total seeds = 21479") && log_text.contains("51 non-redundant aln's"));

    // FastGA 1.5 allows -f > 255, and refuses .1ano in one line
    let hi_f = Command::new(mmat)
        .args(["compat", "FastGA", "-T1", "-f300", "a.fa.gz", "b.fa.gz"])
        .current_dir(&dir)
        .env("TMPDIR", &dir)
        .output()
        .unwrap();
    assert!(hi_f.status.success(), "{}", String::from_utf8_lossy(&hi_f.stderr));

    let ano_err = Command::new(mmat)
        .args(["compat", "FastGA", "a.fa.gz", "#rep.1ano", "b.fa.gz"])
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(!ano_err.status.success());
    assert!(String::from_utf8_lossy(&ano_err.stderr).contains(".1ano mask files are not read by mmat"));

    std::fs::remove_dir_all(&dir).unwrap();
}
