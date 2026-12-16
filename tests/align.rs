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
    o.fastga = Some(FastgaVersion::V1_2);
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
        Command::new(mmat).args(["compat", "FastGA", "--fastga=1.2"]).args(args.split(' ')).current_dir(data("")).env("TMPDIR", &tmp).output().unwrap()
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
        ("-S -psl a.fa.gz", &paths["selfa"][2], None),
        ("-i.7 -T1 a.fa.gz b.fa.gz", &paf["pair"], None),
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
        ("-l50 a.fa.gz".into(), "-l50: minimum alignment length must be at least 51"),
        ("-l0 a.fa.gz".into(), "-l0: minimum alignment length must be at least 51"),
        ("-i.5 a.fa.gz".into(), "'-i' minimum alignment similarity must be in [0.55,1.0)"),
        ("-i1.0 a.fa.gz".into(), "'-i' minimum alignment similarity must be in [0.55,1.0)"),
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

/// Runs `mmat ARGS` in `dir` with temp files there, and checks a refusal:
/// exit status 1, nothing on stdout, one `mmat:` line naming `msg`.
fn refused(dir: &std::path::Path, args: &[&str], msg: &str) {
    let out = Command::new(env!("CARGO_BIN_EXE_mmat")).args(args).current_dir(dir).env("TMPDIR", dir).output().unwrap();
    let err = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.code(), Some(1), "{args:?}: {err}");
    assert!(out.stdout.is_empty(), "{args:?}");
    assert!(err.starts_with("mmat: ") && err.contains(msg) && err.lines().count() == 1, "{args:?}: {err}");
}

/// Review of PR 2, R-01: `mmat compat FastGA` ORs the letters of every
/// `-paf` argument as FastGA does (`OUT_OPT |=`), so `-pafx -pafs` writes
/// both `cg:Z:` and `cs:Z:`, `-pafx -paf` keeps the CIGAR, and `-pafm
/// -pafx` and `-pafs -pafS` are refused as FastGA refuses them. Before,
/// each `-paf` argument cleared the letters of the ones before it.
#[test]
fn compat_paf_letters_combine() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let run = |args: &[&str]| {
        let out = Command::new(mmat).args(["compat", "FastGA", "--fastga=1.5.2", "-T2"]).args(args).args(["a.fa.gz", "b.fa.gz"]).current_dir(data("")).env("TMPDIR", &tmp).output().unwrap();
        assert!(out.status.success(), "{args:?}: {}", String::from_utf8_lossy(&out.stderr));
        out.stdout
    };
    let xs = run(&["-pafxs"]);
    let first = String::from_utf8_lossy(&xs).lines().next().unwrap_or("").to_string();
    assert!(first.contains("\tcg:Z:") && first.contains("\tcs:Z:"), "{first}");
    for args in [&["-pafx", "-pafs"][..], &["-pafs", "-pafx"], &["-paf", "-pafs", "-pafx"]] {
        assert_eq!(run(args), xs, "{args:?}");
    }
    assert_eq!(run(&["-pafx", "-paf"]), run(&["-pafx"]));
    for (args, msg) in [
        (&["compat", "FastGA", "-pafm", "-pafx", "a.fa.gz"][..], "Only one of -paf[m] or -paf[x] can be set"),
        (&["compat", "FastGA", "-pafs", "-pafS", "a.fa.gz"], "Only one of -paf[s] or -paf[S] can be set"),
    ] {
        refused(&data(""), args, msg);
    }
}

/// Review of PR 2, R-02: in `mmat compat FastGA`, `#ROOT` after a genome
/// (`a.fa.gz '#a'`, as FastGA names the mask FAtoGDB makes of its lower
/// case, `a.1ano`) is that genome's lower-case mask, as a bare `#` is;
/// it was refused as a missing BED file. A directory is not a BED file.
#[test]
fn compat_hash_root_is_the_lower_case_mask() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let dir = tmp.join(format!("mmat-hashroot-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("rep")).unwrap();
    for f in ["a.fa.gz", "b.fa.gz"] {
        std::fs::copy(data(f), dir.join(f)).unwrap();
    }
    let run = |args: &[&str]| {
        let out = Command::new(mmat).args(["compat", "FastGA", "--fastga=1.5.2", "-T2"]).args(args).current_dir(&dir).env("TMPDIR", &dir).output().unwrap();
        assert!(out.status.success(), "{args:?}: {}", String::from_utf8_lossy(&out.stderr));
        out.stdout
    };
    let bare = run(&["a.fa.gz", "#", "b.fa.gz"]);
    assert_ne!(bare, run(&["a.fa.gz", "b.fa.gz"]), "the lower-case mask changes nothing: the test tests nothing");
    let a_full = dir.join("a.fa.gz").to_str().unwrap().to_string();
    let hash_root = format!("#{}", dir.join("a").display());
    for args in [
        ["a.fa.gz", "#a", "b.fa.gz"],
        ["a", "#a", "b.fa.gz"],
        [&a_full, "#a", "b.fa.gz"],
        [&a_full, &hash_root, "b.fa.gz"],
    ] {
        assert_eq!(run(&args), bare, "{args:?}");
    }
    refused(&dir, &["compat", "FastGA", "a.fa.gz", "#rep", "b.fa.gz"], "Cannot find/open BED mask file rep");
    std::fs::write(dir.join("rep.bed"), "zA\t1000\t25000\n").unwrap();
    let rep = Command::new(mmat).args(["align", "--fastga", "1.5.2", "-t", "2", "--mask-query", "rep.bed", "a.fa.gz", "b.fa.gz"]).current_dir(&dir).env("TMPDIR", &dir).output().unwrap();
    assert!(rep.status.success(), "{}", String::from_utf8_lossy(&rep.stderr));
    assert_eq!(run(&["a.fa.gz", "#rep", "b.fa.gz"]), rep.stdout);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Review of PR 2, R-03: FastGA 1.2 has no soft masks and writes no
/// `cs:Z:` tags, so `--fastga 1.2` refuses them in one line from every front
/// end (its self merge also pairs positions with themselves, which the
/// masked merge does not); before, they were taken and ran an untested mix.
#[test]
fn fastga_1_2_refuses_masks_and_cs_tags() {
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let dir = tmp.join(format!("mmat-v12-masks-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for f in ["a.fa.gz", "b.fa.gz"] {
        std::fs::copy(data(f), dir.join(f)).unwrap();
    }
    std::fs::write(dir.join("rep.bed"), "zA\t1000\t25000\n").unwrap();
    let masks = "soft masks (-M, --mask-query, --mask-target, #) are FastGA 1.5's";
    let cs = "cs:Z: tags (-pafs, -pafS) are FastGA 1.5's";
    for (args, msg) in [
        (&["align", "--fastga", "1.2", "-M", "a.fa.gz", "b.fa.gz"][..], masks),
        (&["align", "--fastga", "1.2", "-M", "a.fa.gz"], masks),
        (&["align", "--fastga", "1.2", "--mask-query", "rep.bed", "a.fa.gz", "b.fa.gz"], masks),
        (&["align", "--fastga", "1.2", "--counts", "-M", "a.fa.gz", "b.fa.gz"], masks),
        (&["align", "--fastga", "1.2", "-F", "pafs", "a.fa.gz", "b.fa.gz"], cs),
        (&["align", "--fastga", "1.2", "-F", "pafxS", "a.fa.gz"], cs),
        (&["compat", "FastGA", "--fastga=1.2", "-M", "a.fa.gz", "b.fa.gz"], masks),
        (&["compat", "FastGA", "--fastga=1.2", "a.fa.gz", "#", "b.fa.gz"], masks),
        (&["compat", "FastGA", "--fastga=1.2", "-pafs", "a.fa.gz", "b.fa.gz"], cs),
    ] {
        refused(&dir, args, msg);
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
    assert!(String::from_utf8_lossy(&out.stderr).contains("not a size"));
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
        .args(["align", "--fastga", "1.2", "--counts", "-t", "2"])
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

/// Reference counts and sorted lines written by C FastGA 1.5.2
/// (`bench/fastga15_paf.sh fixtures`).
/// The options for FastGA 1.5.2 exactly, bugs and all (`--fastga 1.5.2`).
fn v152() -> AlignOptions {
    let mut o = AlignOptions::default();
    o.fastga = Some(FastgaVersion::V1_5_2);
    o
}

fn fastga15() -> HashMap<String, String> {
    blocks("fastga15.txt.gz")
}

/// The named blocks of a fixture written by `bench/fastga15_paf.sh`.
fn blocks(file: &str) -> HashMap<String, String> {
    let mut gz = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data(file)).unwrap())
        .read_to_string(&mut gz)
        .unwrap();
    let mut out = HashMap::new();
    for block in gz.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        out.insert(name.to_string(), lines.to_string());
    }
    out
}

/// FastGA 1.5.2 parity (the default): TMap syncmer sampling, deferred
/// frequency filtering, truncated `dv:f:`, `-pafx` / `-pafm` / `-pafs` /
/// `-pafS` (`cs:Z:` tags) / `-psl`, self-alignment without ring wrap, and
/// thread-count determinism, against C FastGA 1.5.2 (`bench/fastga15_paf.sh`).
#[test]
fn fastga_v15_paf_psl_and_counts() {
    let want = fastga15();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();

    for (cigar, cs, key) in [
        (CigarTag::None, CsTag::None, "pair_paf"),
        (CigarTag::Eqx, CsTag::None, "pair_pafx"),
        (CigarTag::M, CsTag::None, "pair_pafm"),
        (CigarTag::None, CsTag::Short, "pair_pafs"),
        (CigarTag::None, CsTag::Long, "pair_pafS"),
        (CigarTag::Eqx, CsTag::Short, "pair_pafxs"),
        (CigarTag::M, CsTag::Long, "pair_pafmS"),
    ] {
        let mut ref_out = None;
        for t in [1, 2, 4] {
            let mut o = v152();
            o.threads = t;
            o.cigar = cigar;
            o.cs = cs;
            let mut out = Vec::new();
            let n = align(&ga, Some(&gb), &o, &mut out).unwrap();
            let got = String::from_utf8(out).unwrap();
            assert_eq!(sorted(&got), sorted(&want[key]), "{key} T{t}");
            assert_eq!(n.non_redundant as usize, want[key].lines().count());
            if t == 2 && cigar == CigarTag::None && cs == CsTag::None {
                assert_eq!(n.fastga_report(&o), want["counts_pairT2"]);
            }
            if let Some(prev) = &ref_out {
                assert_eq!(&got, prev, "deterministic order across -t");
            } else {
                ref_out = Some(got);
            }
        }
    }

    let mut out = Vec::new();
    let mut o = v152();
    o.threads = 2;
    align_psl(&ga, Some(&gb), &o, &mut out).unwrap();
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["pair_psl"]));

    out.clear();
    align(&gb, Some(&ga), &o, &mut out).unwrap();
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["swap_paf"]));

    out.clear();
    o.cigar = CigarTag::Eqx;
    o.cs = CsTag::Short;
    align(&gb, Some(&ga), &o, &mut out).unwrap();
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["swap_pafxs"]));

    out.clear();
    let mut o_opts = v152();
    fastga_opts(&mut o_opts);
    o_opts.threads = 1;
    align(&ga, Some(&gb), &o_opts, &mut out).unwrap();
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["pairopts_paf"]));

    for (g, paf_key, counts_key, psl_key, pafxs_key) in [
        (&ga, "selfa_paf", "counts_selfaT2", Some("selfa_psl"), Some("selfa_pafxs")),
        (&gb, "selfb_paf", "counts_selfbT2", None, None),
    ] {
        let mut o = v152();
        o.threads = 2;
        out.clear();
        let n = align(g, None, &o, &mut out).unwrap();
        assert_eq!(n.fastga_report(&o), want[counts_key]);
        assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want[paf_key]));
        if let Some(pk) = psl_key {
            o.threads = 1;
            out.clear();
            align_psl(g, None, &o, &mut out).unwrap();
            assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want[pk]));
        }
        if let Some(xk) = pafxs_key {
            o.threads = 2;
            o.cigar = CigarTag::Eqx;
            o.cs = CsTag::Short;
            out.clear();
            align(g, None, &o, &mut out).unwrap();
            assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want[xk]));
        }
    }

    let mmat = env!("CARGO_BIN_EXE_mmat");
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let cli = Command::new(mmat)
        .args(["align", "--fastga", "1.5.2", "-t", "2", "-F", "pafxs"])
        .arg(data("a.fa.gz"))
        .arg(data("b.fa.gz"))
        .output()
        .unwrap();
    assert!(cli.status.success(), "{}", String::from_utf8_lossy(&cli.stderr));
    assert_eq!(sorted(&String::from_utf8(cli.stdout.clone()).unwrap()), sorted(&want["pair_pafxs"]));

    let compat = Command::new(mmat)
        .args(["compat", "FastGA", "--fastga=1.5.2", "-T2", "-pafxs", "a.fa.gz", "b.fa.gz"])
        .current_dir(data(""))
        .env("TMPDIR", &tmp)
        .output()
        .unwrap();
    assert!(compat.status.success(), "{}", String::from_utf8_lossy(&compat.stderr));
    assert_eq!(compat.stdout, cli.stdout);
}

/// `--fastga 1.5.1`: the paths of `-pafx`, `-pafm`, `-pafs`, `-pafS` and
/// `-psl` as FastGA 1.5.1's `Gap_Improver` finds them (FG-25: its `df:i:`
/// can be a few more than the CIGAR's differences), against C FastGA 1.5.1
/// (178afcb; the blocks of `bench/fastga15_paf.sh fixtures` where 1.5.2's
/// differ). Seeds, alignments and plain PAF are 1.5.2's.
#[test]
fn fastga_v151_paths() {
    let want = blocks("fastga151_paths.txt.gz");
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let run = |a: &Genome, b: Option<&Genome>, cigar, cs, psl: bool| {
        let mut o = v152();
        o.fastga = Some(FastgaVersion::V1_5_1);
        o.threads = 2;
        o.cigar = cigar;
        o.cs = cs;
        let mut out = Vec::new();
        if psl {
            align_psl(a, b, &o, &mut out).unwrap();
        } else {
            align(a, b, &o, &mut out).unwrap();
        }
        String::from_utf8(out).unwrap()
    };
    for (cigar, cs, key) in [
        (CigarTag::Eqx, CsTag::None, "pair_pafx"),
        (CigarTag::M, CsTag::None, "pair_pafm"),
        (CigarTag::None, CsTag::Short, "pair_pafs"),
        (CigarTag::None, CsTag::Long, "pair_pafS"),
        (CigarTag::Eqx, CsTag::Short, "pair_pafxs"),
        (CigarTag::M, CsTag::Long, "pair_pafmS"),
    ] {
        assert_eq!(sorted(&run(&ga, Some(&gb), cigar, cs, false)), sorted(&want[key]), "{key}");
    }
    assert_eq!(sorted(&run(&ga, Some(&gb), CigarTag::None, CsTag::None, true)), sorted(&want["pair_psl"]));
    assert_eq!(sorted(&run(&gb, Some(&ga), CigarTag::Eqx, CsTag::Short, false)), sorted(&want["swap_pafxs"]));
    assert_eq!(sorted(&run(&ga, None, CigarTag::None, CsTag::None, true)), sorted(&want["selfa_psl"]));
    assert_eq!(sorted(&run(&ga, None, CigarTag::Eqx, CsTag::Short, false)), sorted(&want["selfa_pafxs"]));
    // and 1.5.2 differs from it: 14 of the pair's 97 -pafx lines
    let new = fastga15();
    let v152 = sorted(&new["pair_pafx"]);
    let v151 = sorted(&want["pair_pafx"]);
    assert_eq!(v152.iter().filter(|l| !v151.contains(l)).count(), 14);
}

/// FastGA 1.5.2 soft-masking (`-M` lower-case stretches, `.bed` / `.bed.gz`
/// interval masks, their union, and `mmat compat FastGA` `#` / `#FILE.bed`),
/// checked line for line and count for count against C FastGA 1.5.2's
/// prebuilt masked-index route (`FAtoGDB`, `BEDtoANO`, `GIXmake -T1`,
/// `FastGA -M`) generated by `bench/fastga15_paf.sh fixtures`.
///
/// Note on C FastGA 1.5.x quirks documented in `bench/fastga15_paf.sh` and
/// `notes/fastga_review.md` (FG-27 to FG-32):
/// - Masked `GIXmake` must run at `-T1`: at `-T > 1`,
///   `setup_thread_with_masks` (`GIXmake.c:1087-1088, 1181`) mutates the
///   shared `MASK_ANO->masks[moff[ncntg]]` sentinel in place across threads
///   without restoring it at the end of each part, leaving boundary contigs
///   partially unmasked (`-T1` gives the deterministic 71 lines / 27,351
///   seeds on `a.fa.gz` vs `b.fa.gz`).
/// - `ANOtoBED` (`ANO.c:487-488`, `ANOtoBED.c:138`) prints scaffold names
///   with contig-relative coordinates without adding `contig[c].sbeg` back
///   after `N`/`n` gaps (and its `# Provenance` header and empty 4th-column
///   label field must be stripped to 3-column BED for `BEDtoANO`); `GIXmake '#a'`
///   reads `a.1ano` directly with true contig offsets (71 lines / 27,351 seeds
///   vs 75 lines / 28,170 seeds on the shifted 3-column BED). Fixed in 1.5.2
///   (FG-29).
#[test]
fn fastga_v15_soft_masking_and_bed_union() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write as _;

    let want = fastga15();
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-v15-mask-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let a_path = dir.join("a.fa.gz");
    let b_path = dir.join("b.fa.gz");
    std::fs::copy(data("a.fa.gz"), &a_path).unwrap();
    std::fs::copy(data("b.fa.gz"), &b_path).unwrap();

    let ga = Genome::open(&a_path).unwrap();
    let gb = Genome::open(&b_path).unwrap();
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

    // 1. Single BED on query only (overlapping intervals 1000..25000 and 24000..40000: 93 lines, 33,908 seeds)
    let mut o_bed1 = v152();
    o_bed1.threads = 2;
    o_bed1.mask_a = vec![bed_a1.clone()];
    let mut out = Vec::new();
    let n = align(&ga, Some(&gb), &o_bed1, &mut out).unwrap();
    assert_eq!(n.fastga_report(&o_bed1), want["counts_mask_bed_a"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_bed_a_paf"]));

    // 2. Implicit FASTA lower-case soft-masking (-M: 71 lines, 27,351 seeds)
    let mut o = v152();
    o.threads = 2;
    o.soft_mask = true;
    out.clear();
    let n = align(&ga, Some(&gb), &o, &mut out).unwrap();
    assert_eq!(n.fastga_report(&o), want["counts_mask_implicit"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_implicit_paf"]));

    o.cigar = CigarTag::Eqx;
    o.cs = CsTag::Short;
    out.clear();
    align(&ga, Some(&gb), &o, &mut out).unwrap();
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_implicit_pafxs"]));

    // 2b. ANOtoBED's 3-column BED export of a.1ano, round-tripped through BEDtoANO: the
    //     lower-case runs in scaffold coordinates (1,107 intervals, 60,851 bp), so the same
    //     71 lines and 27,351 seeds as the mask read directly. FastGA 1.5.1's ANOtoBED wrote
    //     contig coordinates under scaffold names (FG-29; 75 lines, 28,170 seeds); 1.5.2's adds
    //     each contig's start.
    let mut fasta_a = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(&a_path).unwrap()).read_to_string(&mut fasta_a).unwrap();
    let mut bed = String::new();
    let mut span_bp = 0usize;
    let mut cur_name = String::new();
    let mut cur_seq = Vec::<u8>::new();
    // lower-case runs of each contig (the stretches between Ns), in scaffold coordinates
    let flush_seq = |name: &str, seq: &[u8], bed: &mut String, span: &mut usize| {
        let mut i = 0;
        while i < seq.len() {
            if seq[i].is_ascii_lowercase() && seq[i] != b'n' {
                let beg = i;
                while i < seq.len() && seq[i].is_ascii_lowercase() && seq[i] != b'n' {
                    i += 1;
                }
                *span += i - beg;
                bed.push_str(&format!("{name}\t{beg}\t{i}\n"));
            } else {
                i += 1;
            }
        }
    };
    for line in fasta_a.lines() {
        if let Some(rest) = line.strip_prefix('>') {
            if !cur_name.is_empty() {
                flush_seq(&cur_name, &cur_seq, &mut bed, &mut span_bp);
                cur_seq.clear();
            }
            cur_name = rest.split_ascii_whitespace().next().unwrap_or("").to_string();
        } else {
            cur_seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    if !cur_name.is_empty() {
        flush_seq(&cur_name, &cur_seq, &mut bed, &mut span_bp);
    }
    assert_eq!(bed.lines().count(), 1107);
    assert_eq!(span_bp, 60_851);
    assert_eq!(bed, want["anotobed_a_bed"]);

    let anotobed_path = dir.join("anotobed_a.bed");
    std::fs::write(&anotobed_path, &want["anotobed_a_bed"]).unwrap();
    let mut o_anotobed = v152();
    o_anotobed.threads = 2;
    o_anotobed.mask_a = vec![anotobed_path];
    out.clear();
    let n_ano = align(&ga, Some(&gb), &o_anotobed, &mut out).unwrap();
    assert_eq!((n_ano.seeds.seeds, n_ano.non_redundant), (27_351, 71));
    assert_eq!(n_ano.fastga_report(&o_anotobed), want["counts_mask_anotobed"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_anotobed_paf"]));

    // 3. Multiple BED (.bed and .bed.gz) on query and target without implicit lower-case (63 lines)
    let mut o_bed = v152();
    o_bed.threads = 2;
    o_bed.mask_a = vec![bed_a1.clone(), bed_a2_gz.clone()];
    o_bed.mask_b = vec![bed_b1.clone()];
    out.clear();
    align(&ga, Some(&gb), &o_bed, &mut out).unwrap();
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_beds_paf"]));

    // 4. Union of FASTA lower-case (-M) + multiple BED(.gz) files (51 lines, 21,479 seeds)
    o_bed.soft_mask = true;
    out.clear();
    let n = align(&ga, Some(&gb), &o_bed, &mut out).unwrap();
    assert_eq!(n.fastga_report(&o_bed), want["counts_mask_union"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_union_paf"]));

    // 5. Self-alignment with union of FASTA lower-case + multiple BED(.gz) files (160 lines, 32,349 seeds)
    let mut o_self = v152();
    o_self.threads = 2;
    o_self.soft_mask = true;
    o_self.mask_a = vec![bed_a1.clone(), bed_a2_gz.clone()];
    out.clear();
    let n_self = align(&ga, None, &o_self, &mut out).unwrap();
    assert_eq!(n_self.fastga_report(&o_self), want["counts_mask_self_union"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["mask_self_union_paf"]));

    // 6. CLI `mmat align` and `mmat compat FastGA` with #, #mask.bed(.gz), -L:, -pafxs, -f300, and .1ano refusal
    let cli_out = Command::new(mmat)
        .args(["align", "--fastga", "1.5.2", "-M", "--mask-query"])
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
    assert_eq!(sorted(&String::from_utf8(cli_out.stdout.clone()).unwrap()), sorted(&want["mask_union_pafxs"]));

    let compat_out = Command::new(mmat)
        .args([
            "compat",
            "FastGA",
            "--fastga=1.5.2",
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
    assert!(log_text.contains(&want["counts_mask_union"]), "{log_text}");

    let hi_f = Command::new(mmat)
        .args(["compat", "FastGA", "--fastga=1.5.2", "-T1", "-f300", "a.fa.gz", "b.fa.gz"])
        .current_dir(&dir)
        .env("TMPDIR", &dir)
        .output()
        .unwrap();
    assert!(hi_f.status.success(), "{}", String::from_utf8_lossy(&hi_f.stderr));

    let ano_err = Command::new(mmat)
        .args(["compat", "FastGA", "--fastga=1.5.2", "a.fa.gz", "#rep.1ano", "b.fa.gz"])
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(!ano_err.status.success());
    assert!(String::from_utf8_lossy(&ano_err.stderr).contains(".1ano mask files are not read by mmat"));

    std::fs::remove_dir_all(&dir).unwrap();
}

/// FastGA's `-S` (symmetric adaptive seed merge), `-l` (`align_min >= 51`,
/// applied as `l - 50`, FG-05), and `-i` (`identity` in `[0.55, 1.0)`,
/// setting both `New_Align_Spec` wave scoring and `(1 - i) + 0.05` filtering),
/// checked against C FastGA 1.5.1 and 1.2 on counts and sorted lines.
#[test]
fn fastga_align_params_l_i_and_symmetric() {
    let want = fastga15();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();

    // 1. Symmetric seeding (-S) on pairwise alignment (165 lines, 76,158 seeds) and deterministic across -t
    let mut ref_sym = None;
    for t in [1, 4] {
        let mut o = v152();
        o.threads = t;
        o.symmetric = true;
        let mut out = Vec::new();
        let n = align(&ga, Some(&gb), &o, &mut out).unwrap();
        let got = String::from_utf8(out).unwrap();
        assert_eq!(n.fastga_report(&o), want["counts_sym_pair"]);
        assert_eq!(sorted(&got), sorted(&want["sym_pair_paf"]));
        if let Some(prev) = &ref_sym {
            assert_eq!(&got, prev);
        } else {
            ref_sym = Some(got);
        }
    }

    // 2. Symmetric seeding (-S) on self-alignment is a no-op, matching C FastGA
    let mut o_self_sym = v152();
    o_self_sym.threads = 2;
    o_self_sym.symmetric = true;
    let mut out = Vec::new();
    let n_self = align(&ga, None, &o_self_sym, &mut out).unwrap();
    assert_eq!(n_self.fastga_report(&o_self_sym), want["counts_selfaT2"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["selfa_paf"]));

    // 3. -l 500 -i 0.85 pairwise (-pafxs: 36 lines) and -l 51 -i 0.55 boundary (71 lines)
    let mut o_li = v152();
    o_li.threads = 2;
    o_li.align_min = 500;
    o_li.identity = Some(0.85);
    o_li.cigar = CigarTag::Eqx;
    o_li.cs = CsTag::Short;
    out.clear();
    let n_li = align(&ga, Some(&gb), &o_li, &mut out).unwrap();
    assert_eq!(n_li.fastga_report(&o_li), want["counts_li_pair"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["li_pair_pafxs"]));

    let mut o_lo = v152();
    o_lo.threads = 2;
    o_lo.align_min = 51;
    o_lo.identity = Some(0.55);
    out.clear();
    let n_lo = align(&ga, Some(&gb), &o_lo, &mut out).unwrap();
    assert_eq!(n_lo.fastga_report(&o_lo), want["counts_i55_l51"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["i55_l51_paf"]));

    // 4. -l 400 -i 0.85 self-alignment PSL (241 lines)
    let mut o_sli = v152();
    o_sli.threads = 2;
    o_sli.align_min = 400;
    o_sli.identity = Some(0.85);
    out.clear();
    let n_sli = align_psl(&ga, None, &o_sli, &mut out).unwrap();
    assert_eq!(n_sli.fastga_report(&o_sli), want["counts_li_self"]);
    assert_eq!(sorted(&String::from_utf8(out.clone()).unwrap()), sorted(&want["li_self_psl"]));

    // 5. Combined -M -S -l 250 -i 0.8 via library, `mmat align`, and `mmat compat FastGA` (60 lines)
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let cli = Command::new(mmat)
        .args(["align", "--fastga", "1.5.2", "-v", "-t", "2", "-M", "-S", "-l", "250", "-i", "0.8", "-F", "pafxs"])
        .arg(data("a.fa.gz"))
        .arg(data("b.fa.gz"))
        .output()
        .unwrap();
    assert!(cli.status.success(), "{}", String::from_utf8_lossy(&cli.stderr));
    assert_eq!(String::from_utf8(cli.stderr).unwrap(), want["counts_msym"]);
    assert_eq!(sorted(&String::from_utf8(cli.stdout.clone()).unwrap()), sorted(&want["msym_pafxs"]));

    let compat = Command::new(mmat)
        .args(["compat", "FastGA", "--fastga=1.5.2", "-v", "-T2", "-M", "-S", "-l250", "-i.8", "-pafxs", "a.fa.gz", "b.fa.gz"])
        .current_dir(data(""))
        .env("TMPDIR", &tmp)
        .output()
        .unwrap();
    assert!(compat.status.success(), "{}", String::from_utf8_lossy(&compat.stderr));
    assert_eq!(compat.stdout, cli.stdout);
    assert_eq!(String::from_utf8(compat.stderr).unwrap(), want["counts_msym"]);

    // 6. FastGA 1.2 (-S -l 300 -i 0.8), including old_merge_thread's forward-B position denominator
    let mut o_v12 = v152();
    o_v12.fastga = Some(FastgaVersion::V1_2);
    o_v12.threads = 2;
    o_v12.symmetric = true;
    o_v12.align_min = 300;
    o_v12.identity = Some(0.8);
    out.clear();
    let n_v12 = align(&ga, Some(&gb), &o_v12, &mut out).unwrap();
    assert_eq!((n_v12.seeds.seeds, n_v12.hits, n_v12.alignments, n_v12.non_redundant), (67_330, 166, 134, 85));
    assert!(
        n_v12
            .fastga_report(&o_v12)
            .ends_with("  Total seeds = 67330, ave. len = 24.8, seeds per genome position = 1.3\n  Total hits over 85bp = 166, 134 aln's, 85 non-redundant aln's of ave len 2232\n")
    );

    // 7. Invalid -l and -i values are rejected cleanly; huge u32 -l values (> i32::MAX, u32::MAX)
    //    do not overflow or wrap negative into 0-length alignments
    for bad_l in [0, 50] {
        let mut bad = v152();
        bad.align_min = bad_l;
        assert!(counts(&ga, Some(&gb), &bad).is_err());
    }
    for huge_l in [i32::MAX as u32 + 1, u32::MAX] {
        let mut huge = v152();
        huge.threads = 2;
        huge.align_min = huge_l;
        out.clear();
        let n_huge = align(&ga, Some(&gb), &huge, &mut out).unwrap();
        assert!(out.is_empty());
        assert_eq!((n_huge.alignments, n_huge.non_redundant), (0, 0));

        let cli_huge = Command::new(mmat)
            .args(["align", "--fastga", "1.5.2", "-t", "2", "-l", &huge_l.to_string()])
            .arg(data("a.fa.gz"))
            .arg(data("b.fa.gz"))
            .output()
            .unwrap();
        assert!(cli_huge.status.success(), "{}", String::from_utf8_lossy(&cli_huge.stderr));
        assert!(cli_huge.stdout.is_empty());
    }
    for bad_i in [0.54, 1.0, -0.1, f64::NAN] {
        let mut bad = v152();
        bad.identity = Some(bad_i);
        assert!(counts(&ga, Some(&gb), &bad).is_err());
    }
}

/// `--index-dir`: the first run saves each genome's index there and a later
/// one reads it, and every run writes what a run without it writes, `-v`
/// counts included: two genomes and one with itself, FastGA 1.5 and 1.2
/// (with `-f`), and masks (`-M`, BED) on indexes saved without them. Two
/// genomes and two releases make four files, and no temp files are left.
/// A saved index cut short, or with bytes overwritten, is refused, by name.
#[test]
fn saved_indexes() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let dir = tmp.join(format!("mmat-saved-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::copy(data("a.fa.gz"), dir.join("a.fa.gz")).unwrap();
    std::fs::copy(data("b.fa.gz"), dir.join("b.fa.gz")).unwrap();
    std::fs::write(dir.join("rep.bed"), "zA\t1000\t25000\n").unwrap();
    let ix = dir.join("ix");
    // stdout, the -v counts, and the lines about saved indexes
    let go = |args: &[&str], saved: bool| -> (String, String, Vec<String>) {
        let mut c = Command::new(mmat);
        c.arg("align");
        if !args.contains(&"--fastga") {
            c.args(["--fastga", "1.5.2"]);
        }
        c.args(["-v", "-t", "2"]).args(args).current_dir(&dir).env("TMPDIR", &dir);
        if saved {
            c.arg("--index-dir").arg(&ix);
        }
        let out = c.output().unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{args:?}: {err}");
        let (files, counts): (Vec<&str>, Vec<&str>) = err.lines().partition(|l| l.starts_with("mmat: "));
        let counts: String = counts.iter().map(|l| format!("{l}\n")).collect();
        (String::from_utf8(out.stdout).unwrap(), counts, files.iter().map(|l| l.to_string()).collect())
    };
    let did = |files: &[String]| -> Vec<String> { files.iter().map(|l| l.split(' ').nth(1).unwrap().to_string()).collect() };
    let pair: &[&str] = &["a.fa.gz", "b.fa.gz"];
    let v12: &[&str] = &["--fastga", "1.2", "-f", "4", "a.fa.gz", "b.fa.gz"];
    // (arguments, what the run does with saved indexes)
    let cases: [(&[&str], &[&str]); 8] = [
        (pair, &["saved", "saved"]),
        (pair, &["read", "read"]),
        (&["-M", "a.fa.gz", "b.fa.gz"], &["read", "read"]),
        (&["--mask-query", "rep.bed", "-F", "pafx", "a.fa.gz", "b.fa.gz"], &["read", "read"]),
        (&["-M", "a.fa.gz"], &["read"]),
        (v12, &["saved", "saved"]),
        (v12, &["read", "read"]),
        (&["--fastga", "1.2", "b.fa.gz"], &["read"]),
    ];
    for (args, want) in cases {
        let (out, counts, _) = go(args, false);
        let (out_ix, counts_ix, files) = go(args, true);
        assert!(!out.is_empty() && !counts.is_empty(), "{args:?}");
        assert_eq!(out_ix, out, "{args:?}");
        assert_eq!(counts_ix, counts, "{args:?}");
        assert_eq!(did(&files), want, "{args:?}: {files:?}");
    }
    let mut names: Vec<String> = std::fs::read_dir(&ix).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
    names.sort();
    assert_eq!(names.len(), 4, "{names:?}");
    assert_eq!(names.iter().filter(|n| n.ends_with(".v15.mmai")).count(), 2, "{names:?}");
    assert_eq!(names.iter().filter(|n| n.ends_with(".v12.mmai")).count(), 2, "{names:?}");

    // a's FastGA 1.5 index, damaged two ways: each run is refused, naming it
    let (_, _, files) = go(&["a.fa.gz"], true);
    let f = PathBuf::from(files[0].split(" from ").nth(1).unwrap().split(" (").next().unwrap());
    let good = std::fs::read(&f).unwrap();
    let refused = |what: &str| {
        let out = Command::new(mmat).args(["align", "--fastga", "1.5.2", "-t", "2", "--index-dir"]).arg(&ix).arg("a.fa.gz").current_dir(&dir).env("TMPDIR", &dir).output().unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(1), "{what}: {err}");
        assert!(out.stdout.is_empty(), "{what}");
        assert!(err.contains(&format!("saved index {}", f.display())) && err.contains("delete it"), "{what}: {err}");
    };
    std::fs::write(&f, &good[..good.len() - 1]).unwrap();
    refused("one byte short");
    let mut bad = good.clone();
    let mid = bad.len() / 2;
    bad[mid..mid + 64].fill(0xab);
    std::fs::write(&f, &bad).unwrap();
    refused("64 bytes overwritten");
    // two positions of a part swapped: valid positions, out of order
    let mut bad = good.clone();
    let w = u32::from_le_bytes(good[16..20].try_into().unwrap()) as usize;
    let head = 44 + 8 * 4097;
    let off = |p: usize| u64::from_le_bytes(good[44 + 8 * p..52 + 8 * p].try_into().unwrap()) as usize;
    let p = (0..4096).find(|&p| off(p + 1) - off(p) >= 2).unwrap();
    let (x, y) = (head + off(p) * w, head + (off(p) + 1) * w);
    let first: Vec<u8> = bad[x..x + w].to_vec();
    bad.copy_within(y..y + w, x);
    bad[y..y + w].copy_from_slice(&first);
    std::fs::write(&f, &bad).unwrap();
    refused("two positions swapped");
    // and two of different parts: each 40-mer then in the wrong part
    let mut bad = good.clone();
    let q = (p + 1..4096).find(|&q| off(q + 1) > off(q)).unwrap();
    let (x, y) = (head + off(p) * w, head + off(q) * w);
    let first: Vec<u8> = bad[x..x + w].to_vec();
    bad.copy_within(y..y + w, x);
    bad[y..y + w].copy_from_slice(&first);
    std::fs::write(&f, &bad).unwrap();
    refused("two positions of different parts swapped");
    std::fs::write(&f, &good).unwrap();
    assert_eq!(did(&go(&["a.fa.gz"], true).2), ["read"]);
    std::fs::remove_dir_all(&dir).unwrap();
}
