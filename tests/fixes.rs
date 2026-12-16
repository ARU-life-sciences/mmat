//! `mmat align`'s FastGA bugs fixed (`notes/fastga_fixes.md`): the default,
//! against `--fastga 1.5.2`'s exact copy. Each test checks what its fix
//! promises; those inside the crate are in `src/align` (FG-09, FG-10,
//! FG-11 in `dedup.rs`, FG-19 in `spec.rs`, FG-04's contigs in `contig.rs`).

use std::collections::HashSet;
use std::path::PathBuf;
use std::process::Command;

use mmat::Genome;
use mmat::align::{AlignOptions, FastgaVersion, align};

fn data(f: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
}

fn fixed(threads: usize) -> AlignOptions {
    let mut o = AlignOptions::default();
    o.threads = threads;
    o
}

fn exact(threads: usize) -> AlignOptions {
    let mut o = fixed(threads);
    o.fastga = Some(FastgaVersion::V1_5_2);
    o
}

fn paf(a: &Genome, b: Option<&Genome>, o: &AlignOptions) -> String {
    let mut out = Vec::new();
    align(a, b, o, &mut out).unwrap();
    String::from_utf8(out).unwrap()
}

/// A PAF line's A span and `df:i:`.
fn span_df(line: &str) -> (i64, i64) {
    let f: Vec<&str> = line.split('\t').collect();
    let span = f[3].parse::<i64>().unwrap() - f[2].parse::<i64>().unwrap();
    let df = f.iter().find_map(|t| t.strip_prefix("df:i:")).unwrap().parse().unwrap();
    (span, df)
}

/// A random sequence (xorshift), the same for the same seed.
fn random(n: usize, seed: u64) -> String {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 30) as usize & 3] as char
        })
        .collect()
}

/// The fixed mode gives the same lines, in the same order, at any thread
/// count.
#[test]
fn fixed_mode_is_the_same_at_any_thread_count() {
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    for (a, b) in [(&ga, Some(&gb)), (&gb, Some(&ga)), (&ga, None), (&gb, None)] {
        let one = paf(a, b, &fixed(1));
        assert!(one.lines().count() > 50);
        for t in [2, 3, 5] {
            assert_eq!(paf(a, b, &fixed(t)), one, "{t} threads");
        }
    }
}

/// FG-02 fixed: a genome's seeds against itself are counted once, whatever
/// the thread count; FastGA's count loses up to one per thread.
#[test]
fn fg02_self_seed_count_ignores_the_thread_count() {
    for f in ["a.fa.gz", "b.fa.gz"] {
        let g = Genome::open(data(f)).unwrap();
        let count = |o: &AlignOptions| align(&g, None, o, &mut Vec::new()).unwrap().seeds.seeds;
        let fixed: HashSet<u64> = [1, 2, 4].map(|t| count(&fixed(t))).into();
        assert_eq!(fixed.len(), 1, "{f}: {fixed:?}");
        let exact: HashSet<u64> = [1, 2, 4].map(|t| count(&exact(t))).into();
        assert!(exact.len() > 1, "{f}: {exact:?}");
    }
}

/// FG-05 fixed: the documented cut-offs, `-l` bases of the first genome
/// and at most `1 - i` differences per base; FastGA keeps alignments from
/// 50 bases shorter and with 0.05 more differences per base.
#[test]
fn fg05_the_documented_cut_offs() {
    let g = Genome::open(data("a.fa.gz")).unwrap();
    for (l, i, rate) in [(None, None, 0.3), (Some(250), Some(0.8), 1.0 - 0.8)] {
        let set = |mut o: AlignOptions| {
            if let Some(l) = l {
                o.align_min = l;
            }
            o.identity = i;
            o
        };
        let min = l.unwrap_or(100) as i64;
        let fixed = paf(&g, None, &set(fixed(2)));
        assert!(fixed.lines().count() > 20);
        for line in fixed.lines() {
            let (span, df) = span_df(line);
            assert!(span >= min && df as f64 <= rate * span as f64, "{line}");
        }
        let exact = paf(&g, None, &set(exact(2)));
        let slack = exact
            .lines()
            .map(span_df)
            .filter(|&(span, df)| span < min || df as f64 > rate * span as f64)
            .count();
        assert!(slack > 0, "-l {l:?} -i {i:?}: FastGA keeps none in its slack");
    }
}

/// FG-06 fixed: bands start at fixed diagonals. b.fa.gz with a poly-A
/// contig of 150,001 to 150,048 bases, the longest, which gives no seeds:
/// FastGA's bands move with its length and its alignments change; fixed,
/// they are the same.
#[test]
fn fg06_alignments_ignore_the_longest_contig() {
    use std::io::Read;
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let mut b = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data("b.fa.gz")).unwrap()).read_to_string(&mut b).unwrap();
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-fg06-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (mut fixed_out, mut exact_out) = (HashSet::new(), HashSet::new());
    for len in [150_001, 150_016, 150_032, 150_048] {
        let f = dir.join(format!("b{len}.fa"));
        std::fs::write(&f, format!("{}\n>polyA\n{}\n", b.trim_end(), "A".repeat(len))).unwrap();
        let gb = Genome::open(&f).unwrap();
        fixed_out.insert(paf(&ga, Some(&gb), &fixed(2)));
        exact_out.insert(paf(&ga, Some(&gb), &exact(2)));
    }
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(fixed_out.len(), 1);
    assert!(exact_out.len() > 1);
}

/// FG-04 fixed: an IUPAC code is not an a. FastGA aligns 300 Ys to 300 As
/// as identical; fixed, no alignment crosses them.
#[test]
fn fg04_other_letters_do_not_align() {
    let s = random(6000, 0x9e3779b97f4a7c15);
    let (left, right) = (&s[..2850], &s[3150..]);
    let ga = Genome::from_seqs([("y", format!("{left}{}{right}", "Y".repeat(300)))]);
    let gb = Genome::from_seqs([("a", format!("{left}{}{right}", "A".repeat(300)))]);
    let exact = paf(&ga, Some(&gb), &exact(2));
    assert!(exact.lines().any(|l| span_df(l) == (6000, 0)), "{exact}");
    let fixed = paf(&ga, Some(&gb), &fixed(2));
    assert!(fixed.lines().count() >= 2, "{fixed}");
    for line in fixed.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (s, e): (u64, u64) = (f[2].parse().unwrap(), f[3].parse().unwrap());
        assert!(e <= 2850 || s >= 3150, "{line}");
    }
}

/// `mmat align` is fixed by default; `--fastga 1.5.2` is FastGA 1.5.2's
/// exact copy, as the library's.
#[test]
fn command_line_fixed_by_default() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let a = data("a.fa.gz");
    let g = Genome::open(&a).unwrap();
    let run = |args: &[&str]| {
        let out = Command::new(mmat).args(["align", "-t", "2"]).args(args).arg(&a).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8(out.stdout).unwrap()
    };
    let by_default = run(&[]);
    assert_eq!(by_default, paf(&g, None, &fixed(2)));
    let copy = run(&["--fastga", "1.5.2"]);
    assert_eq!(copy, paf(&g, None, &exact(2)));
    assert_ne!(by_default, copy);
}
