//! `mmat align` against FastGA 1.2 on two small genomes cut from
//! ilPieNapi1.2 and ilPieNapi4.1 (tests/data/align, made by
//! bench/make_align_fixtures.py): the PAF (bench/fastga_paf.sh), the `-v`
//! counts (bench/fastga_expected.py), and the search along each hit and
//! the removal of duplicates, call by call (bench/fastga_calls.sh).
//! They have soft-masking, IUPAC letters, N and n runs, a contig too short
//! for a 40-mer, telomeric repeats (40-mers dropped as too frequent) and a
//! reverse-complemented duplicate. A genome with itself is run at 1, 2 and
//! 4 threads, since FastGA's self seed count depends on its thread count.

use std::collections::{BTreeMap, HashMap};
use std::io::Read;
use std::path::PathBuf;
use std::process::Command;

use mmat::Genome;
use mmat::align::{AlignOptions, align, counts};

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

fn threads(t: usize) -> AlignOptions {
    AlignOptions { threads: t, ..Default::default() }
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

/// The PAF end to end: FastGA's lines in FastGA's order at one thread, at
/// any thread count (FastGA's own order changes with -T, FG-12), with the
/// default options and with others.
#[test]
fn paf_matches_fastga() {
    let want = fastga_paf();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let opts = AlignOptions { freq: 4, chain_min: 60, chain_break: 400, ..Default::default() };
    for (case, a, b, o) in [
        ("pair", &ga, Some(&gb), AlignOptions::default()),
        ("swap", &gb, Some(&ga), AlignOptions::default()),
        ("selfa", &ga, None, AlignOptions::default()),
        ("selfb", &gb, None, AlignOptions::default()),
        ("pairopts", &ga, Some(&gb), opts.clone()),
        ("selfopts", &ga, None, opts.clone()),
    ] {
        for t in [1, 2, 4] {
            let mut out = Vec::new();
            let n = align(a, b, &AlignOptions { threads: t, ..o.clone() }, &mut out).unwrap();
            let got = String::from_utf8(out).unwrap();
            assert_eq!(got, want[case], "{case} at {t} threads");
            assert_eq!(n.live as usize, got.lines().count());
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
    let n = align(&g1, Some(&g2), &AlignOptions { threads: 2, ..Default::default() }, &mut out).unwrap();
    assert!(out.is_empty());
    assert_eq!((n.alns, n.live), (0, 0));
    assert!(n.fastga_report(&AlignOptions::default()).ends_with("0 non-redundant aln's of ave len 0\n"));
}

#[test]
fn options_match_fastga() {
    let o = AlignOptions { freq: 4, chain_min: 60, chain_break: 400, threads: 1, ..Default::default() };
    check("pairopts", "a.fa.gz", Some("b.fa.gz"), o.clone());
    check("selfopts", "a.fa.gz", None, o);
}

/// The index and seeds spilled to temp files give the same counts as
/// in memory, and the files are gone afterwards.
#[test]
fn spilled_seeds_count_the_same() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-align-spill-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    // 4 kB: every part over the memory limit, so each runs alone; 128 kB:
    // parts of every size against it, run beside each other as they fit
    for (t, memory) in [(2, 4096), (4, 4096), (4, 128 << 10)] {
        let opts = AlignOptions { threads: t, memory, temp_dir: Some(dir.clone()), ..Default::default() };
        let n = counts(&ga, Some(&gb), &opts).unwrap();
        assert!(n.seeds_spilled > 10_000, "{} seeds spilled", n.seeds_spilled);
        assert!(n.entries_spilled > 100_000, "{} entries spilled", n.entries_spilled);
        assert_eq!(n.fastga_report(&opts), fastga()[&format!("pairT{t}")]);
        let n = counts(&ga, None, &opts).unwrap();
        assert!(n.seeds_spilled > 10_000);
        assert_eq!(n.fastga_report(&opts), fastga()[&format!("selfaT{t}")]);
    }
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0, "temp files left in {}", dir.display());
    std::fs::remove_dir(&dir).unwrap();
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
    let out = Command::new(mmat).args(["align", "--cigar", "eqx"]).arg(&a).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("not written yet"));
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
}

/// A call log's lines by (A contig, B contig, strand), in order; FastGA's
/// FG-22/FG-23 flags (the last column of its steps) must be 0 and are left
/// out, as are its lists before duplicates are removed (P lines, which
/// src/align/dedup.rs tests).
fn by_pair(text: &str, flags: bool) -> BTreeMap<(u32, u32, u8), Vec<String>> {
    let mut out: BTreeMap<_, Vec<String>> = BTreeMap::new();
    for line in text.lines() {
        let mut f: Vec<&str> = line.split('\t').collect();
        if f[0] == "P" {
            continue;
        }
        if flags && f[0] == "C" {
            assert_eq!(f.pop(), Some("0"), "{line}");
        }
        let key = (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap());
        out.entry(key).or_default().push(f.join("\t"));
    }
    out
}

/// Each hit, its tube and every local alignment along it (with its end
/// points, differences, trace and whether it is kept), then the alignments
/// left once duplicates are removed and what the removal did, as FastGA
/// 1.2's instrumented build logs them at one thread, for each contig pair,
/// in order: FG-07's skipped steps and FG-08's stale end points included.
#[test]
fn calls_match_fastga() {
    let mut gz = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data("fastga_calls.txt.gz")).unwrap())
        .read_to_string(&mut gz)
        .unwrap();
    let mut want = HashMap::new();
    for block in gz.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        want.insert(name, lines);
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    // fg08: T's first tube against itself lies across its main diagonal,
    // so it takes the path T against L left (FG-08): searched apart, the
    // pair stops and is searched again with it
    for (case, a, b) in [
        ("pair", "a.fa.gz", Some("b.fa.gz")),
        ("swap", "b.fa.gz", Some("a.fa.gz")),
        ("selfa", "a.fa.gz", None),
        ("selfb", "b.fa.gz", None),
        ("fg08", "fg08.fa.gz", None),
    ] {
        let ga = Genome::open(data(a)).unwrap();
        let gb = b.map(|b| Genome::open(data(b)).unwrap());
        for t in [1, 4] {
            let log = dir.join(format!("mmat-calls-{case}-{t}-{}", std::process::id()));
            let opts = AlignOptions { threads: t, calls: Some(log.clone()), ..Default::default() };
            let n = counts(&ga, gb.as_ref(), &opts).unwrap();
            assert_eq!(n.searched_again, (case == "fg08") as u64, "{case}: pairs searched again");
            let got = std::fs::read_to_string(&log).unwrap();
            std::fs::remove_file(&log).unwrap();
            let (x, y) = (by_pair(want[case], true), by_pair(&got, false));
            assert_eq!(x.len(), y.len(), "{case}: pairs");
            for (k, v) in &x {
                assert_eq!(Some(v), y.get(k), "{case} at {t} threads, pair {k:?}");
            }
        }
    }
}
