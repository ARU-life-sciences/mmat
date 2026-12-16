//! `mmat align`'s FastGA bugs fixed (`notes/fastga_fixes.md`): the default,
//! against `--fastga 1.5.2`'s exact copy. Each test checks what its fix
//! promises; those inside the crate are in `src/align` (FG-09, FG-10,
//! FG-11 in `dedup.rs`, FG-19 in `spec.rs`, FG-04's contigs in `contig.rs`).

use std::collections::HashSet;
use std::path::PathBuf;
use std::process::Command;

use mmat::align::{AlignOptions, FastgaVersion, align, align_each, align_psl};
use mmat::paf::CigarTag;
use mmat::{Cigar, Genome, Op};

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

/// A PAF line's two spans added, and `df:i:`.
fn spans_df(line: &str) -> (i64, i64) {
    let f: Vec<&str> = line.split('\t').collect();
    let n = |i: usize| f[i].parse::<i64>().unwrap();
    let span = n(3) - n(2) + n(8) - n(7);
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

/// FG-05 fixed: the documented cut-offs, `-l` bases and at most `1 - i`
/// differences per base, on the mean of the two spans (PAF's column 11);
/// FastGA keeps alignments from 50 bases shorter on the first genome, and
/// with 0.05 more differences per base of it.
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
            let (both, df) = spans_df(line);
            assert!(both >= 2 * min && 2.0 * df as f64 <= rate * both as f64, "{line}");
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

/// An alignment as a comparable key: query and target spans, strand,
/// differences, CIGAR.
type Key = ((usize, u64, u64), (usize, u64, u64), bool, u64, String);

/// The alignments of a genome with itself, each checked against the bases.
fn self_alignments(g: &Genome, o: &AlignOptions) -> Vec<Key> {
    let mut o = o.clone();
    o.cigar = CigarTag::Eqx;
    let mut v = Vec::new();
    align_each(g, None, &o, |x| {
        x.alignment().unwrap().verify(g, g).unwrap();
        let c = x.cigar.clone().unwrap();
        v.push(((x.query.seq, x.query.start, x.query.end), (x.target.seq, x.target.start, x.target.end), x.reverse, x.diffs, c.to_string()));
        Ok(())
    })
    .unwrap();
    v
}

/// The mirror image of an alignment: query and target swapped, so the
/// CIGAR's I and D are; on the reverse strand read the other way.
fn mirror(k: &Key) -> Key {
    let c: Cigar = k.4.parse().unwrap();
    let mut m = Cigar::new();
    let ops: Vec<(Op, u64)> = c.iter().collect();
    let ops: Vec<(Op, u64)> = if k.2 { ops.into_iter().rev().collect() } else { ops };
    for (op, n) in ops {
        m.push(match op { Op::Insertion => Op::Deletion, Op::Deletion => Op::Insertion, op => op }, n);
    }
    (k.1, k.0, k.2, k.3, m.to_string())
}

/// FG-14 fixed (with FG-07 and FG-08): a genome against itself gives each
/// alignment with its mirror image, paths and all; FastGA finds the two
/// apart, and they differ.
#[test]
fn fg14_self_alignments_come_with_their_mirror_images() {
    for f in ["a.fa.gz", "b.fa.gz"] {
        let g = Genome::open(data(f)).unwrap();
        let fixed: Vec<Key> = self_alignments(&g, &fixed(3));
        let set: HashSet<&Key> = fixed.iter().collect();
        assert!(fixed.len() > 100 && fixed.iter().any(|k| k.2) && fixed.iter().any(|k| k.0 .0 == k.1 .0 && !k.2));
        // one of a stretch with its own reverse complement is its own
        // mirror image (its path need not be a palindrome)
        let own = |k: &Key| k.0 == k.1;
        assert!(fixed.iter().filter(|k| !own(k)).count() > 100);
        for k in fixed.iter().filter(|k| !own(k)) {
            assert!(set.contains(&mirror(k)), "{f}: {k:?} has no mirror image");
        }
        let exact = self_alignments(&g, &exact(3));
        let set: HashSet<&Key> = exact.iter().collect();
        assert!(exact.iter().any(|k| !own(k) && !set.contains(&mirror(k))), "{f}: FastGA's are symmetric");
    }
}

/// A PSL line's mirror image: query and target swapped; on the reverse
/// strand the blocks listed along the new target.
fn psl_mirror(line: &str) -> String {
    let f: Vec<&str> = line.split('\t').collect();
    let list = |s: &str| -> Vec<u64> { s.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect() };
    let (sizes, qs, ts) = (list(f[18]), list(f[19]), list(f[20]));
    let (qsize, tsize): (u64, u64) = (f[10].parse().unwrap(), f[14].parse().unwrap());
    let n = sizes.len();
    let (sizes, qs, ts): (Vec<u64>, Vec<u64>, Vec<u64>) = if f[8] == "-" {
        let idx: Vec<usize> = (0..n).rev().collect();
        (idx.iter().map(|&i| sizes[i]).collect(), idx.iter().map(|&i| tsize - ts[i] - sizes[i]).collect(), idx.iter().map(|&i| qsize - qs[i] - sizes[i]).collect())
    } else {
        (sizes, ts, qs)
    };
    let join = |v: &[u64]| v.iter().map(|x| format!("{x},")).collect::<String>();
    let mut g: Vec<String> = [0, 1, 2, 3, 6, 7, 4, 5, 8, 13, 14, 15, 16, 9, 10, 11, 12, 17].iter().map(|&i| f[i].to_string()).collect();
    g.extend([join(&sizes), join(&qs), join(&ts)]);
    g.join("\t")
}

/// FG-14 fixed in PSL: each line's mirror image is there, and every line's
/// blocks lie in its spans, the query's on its reverse strand for '-'.
#[test]
fn fg14_psl_lines_come_with_their_mirror_images() {
    let g = Genome::open(data("b.fa.gz")).unwrap();
    let mut out = Vec::new();
    align_psl(&g, None, &fixed(2), &mut out).unwrap();
    let out = String::from_utf8(out).unwrap();
    let lines: HashSet<&str> = out.lines().collect();
    assert!(lines.len() > 100);
    for l in out.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        // one of a stretch with its own reverse complement is its own mirror
        if f[9..13] != f[13..17] {
            assert!(lines.contains(psl_mirror(l).as_str()), "{l}");
        }
        let n = |i: usize| f[i].parse::<u64>().unwrap();
        let list = |s: &str| -> Vec<u64> { s.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect() };
        let (sizes, qs, ts) = (list(f[18]), list(f[19]), list(f[20]));
        let last = sizes.len() - 1;
        let (q0, q1) = if f[8] == "-" { (n(10) - n(12), n(10) - n(11)) } else { (n(11), n(12)) };
        assert_eq!((qs[0], qs[last] + sizes[last], ts[0], ts[last] + sizes[last]), (q0, q1, n(15), n(16)), "{l}");
        assert_eq!(sizes.iter().sum::<u64>(), n(0) + n(1) + n(2) + n(3), "{l}");
    }
}

/// FG-07 fixed: a tandem repeat near a contig's main diagonal is aligned
/// with itself one unit along, whatever the longest contig (FastGA leaves
/// out a chain that crosses the diagonal, as one of period 30 can when
/// the longest contig is 32 more than a multiple of 64).
#[test]
fn fg07_tandem_repeats_near_the_main_diagonal() {
    let unit = random(30, 77);
    let s = format!("{}{}{}", random(3000, 5), unit.repeat(8), random(3000, 6));
    for long in [20_000, 20_016, 20_032, 20_048] {
        let g = Genome::from_seqs([("tr", s.clone()), ("long", random(long, 9))]);
        let v = self_alignments(&g, &fixed(2));
        let tr: Vec<&Key> = v.iter().filter(|k| k.0 .0 == 0 && k.1 .0 == 0 && !k.2).collect();
        for d in [30i64, -30] {
            assert!(tr.iter().any(|k| k.0 .1 as i64 - k.1 .1 as i64 == d && k.0 .2 - k.0 .1 >= 200), "{long}: diagonal {d}: {tr:?}");
        }
    }
}

/// FG-24 fixed: a tube that reaches past a contig's end reads nothing
/// there. B is A's first 200 bases with 3 changed, after a longer contig;
/// FastGA's answer can depend on what that one left in its buffer. (The
/// waves past a contig's end are checked in `wave.rs`.)
#[test]
fn fg24_alignments_stay_inside_both_contigs() {
    let a = random(5000, 24);
    let mut b: Vec<u8> = a.as_bytes()[..200].to_vec();
    for i in [45, 110, 160] {
        b[i] = if b[i] == b'A' { b'C' } else { b'A' };
    }
    let gb = Genome::from_seqs([("long", random(8000, 25)), ("b", String::from_utf8(b).unwrap())]);
    let ga = Genome::from_seqs([("a", a)]);
    let mut out = Vec::new();
    align(&ga, Some(&gb), &fixed(1), &mut out).unwrap();
    let out = String::from_utf8(out).unwrap();
    for l in out.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        assert!(f[8].parse::<u64>().unwrap() <= f[6].parse().unwrap(), "{l}");
    }
    assert!(out.lines().any(|l| l.split('\t').nth(5) == Some("b")), "{out}");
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

/// FG-16 fixed: a pair of contigs whose anti-diagonals pass 2^31 (two of
/// about 1.07 Gb) takes 64-bit waves, which give the 32-bit ones' paths
/// (`src/align/wave.rs` checks them on align.c's cases and on seeded random
/// ones). Here, with every pair made to take them (`MMAT_WIDE`), the PAF
/// with CIGARs of each genome against the other and of one against itself,
/// fixed and exact, is the same.
#[test]
fn fg16_wide_waves_change_nothing() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let (a, b) = (data("a.fa.gz"), data("b.fa.gz"));
    let run = |args: &[&str], files: &[&PathBuf], wide: bool| {
        let mut c = Command::new(mmat);
        c.args(["align", "-t", "2", "-F", "pafx"]).args(args).args(files);
        if wide {
            c.env("MMAT_WIDE", "1");
        }
        let out = c.output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8(out.stdout).unwrap()
    };
    for (args, files) in [(&[][..], &[&a, &b][..]), (&[][..], &[&a][..]), (&["--fastga", "1.5.2"][..], &[&a, &b][..])] {
        let narrow = run(args, files, false);
        assert!(narrow.lines().count() > 50, "{args:?}");
        assert_eq!(run(args, files, true), narrow, "{args:?} {files:?}");
    }
}
