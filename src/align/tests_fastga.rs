//! Checks against FastGA 1.5.2 that need what the library keeps to itself:
//! the log of each hit and local alignment (bench/fastga_calls.sh), and how
//! much of the index and seeds went to the temp files. The rest are in
//! tests/align.rs, on the same genomes (tests/data/align).

use super::{AlignOptions, FastgaVersion, Out, run};
use crate::Genome;
use std::collections::{BTreeMap, HashMap};
use std::io::Read;
use std::path::PathBuf;

fn data(f: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
}

/// FastGA's `-v` lines for each case.
fn fastga() -> HashMap<String, String> {
    let t = std::fs::read_to_string(data("fastga.txt")).unwrap().replace("\r\n", "\n");
    let mut out = HashMap::new();
    for block in t.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        out.insert(name.to_string(), lines.to_string());
    }
    out
}

/// The index and seeds spilled to temp files give the same counts as
/// in memory, and the files are gone afterwards.
#[test]
fn spilled_seeds_count_the_same() {
    let dir = std::env::temp_dir().join(format!("mmat-align-spill-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    // 4 kB: every part over the memory limit, so each runs alone; 128 kB:
    // parts of every size against it, run beside each other as they fit
    for (t, memory) in [(2, 4096), (4, 4096), (4, 128 << 10)] {
        let opts = AlignOptions {
            threads: t,
            memory,
            temp_dir: Some(dir.clone()),
            fastga: Some(FastgaVersion::V1_5_2),
            ..Default::default()
        };
        let (n, d) = run(&ga, Some(&gb), &opts, Out::Counts).unwrap();
        assert!(d.seeds_spilled > 10_000, "{} seeds spilled", d.seeds_spilled);
        assert!(d.entries_spilled > 100_000, "{} entries spilled", d.entries_spilled);
        assert_eq!(n.fastga_report(&opts), fastga()[&format!("pairT{t}")]);
        let (n, d) = run(&ga, None, &opts, Out::Counts).unwrap();
        assert!(d.seeds_spilled > 10_000);
        assert_eq!(n.fastga_report(&opts), fastga()[&format!("selfaT{t}")]);
    }
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0, "temp files left in {}", dir.display());
    std::fs::remove_dir(&dir).unwrap();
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
/// 1.5.2's instrumented build logs them at one thread, for each contig pair,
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
    let dir = std::env::temp_dir();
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
            let opts = AlignOptions {
                threads: t,
                calls: Some(log.clone()),
                fastga: Some(FastgaVersion::V1_5_2),
                ..Default::default()
            };
            let (_, d) = run(&ga, gb.as_ref(), &opts, Out::Counts).unwrap();
            assert_eq!(d.searched_again, (case == "fg08") as u64, "{case}: pairs searched again");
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
