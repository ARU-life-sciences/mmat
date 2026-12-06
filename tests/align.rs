//! `mmat align --counts` against FastGA 1.2's `-v` counts on two small
//! genomes cut from ilPieNapi1.2 and ilPieNapi4.1 (tests/data/align, made
//! by bench/make_align_fixtures.py; the counts by bench/fastga_expected.py).
//! They have soft-masking, IUPAC letters, N and n runs, a contig too short
//! for a 40-mer, telomeric repeats (40-mers dropped as too frequent) and a
//! reverse-complemented duplicate. A genome with itself is run at 1, 2 and
//! 4 threads, since FastGA's self seed count depends on its thread count.

use std::collections::HashMap;
use std::path::PathBuf;
use std::process::Command;

use mmat::Genome;
use mmat::align::{AlignOptions, counts};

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
