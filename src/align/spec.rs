//! FastGA's scoring of an alignment's last columns (align.c's
//! `New_Align_Spec`), which its waves use to decide where an alignment
//! ends.
//!
//! From genome A's base frequencies, as FAtoGDB stores them (f32), the
//! fraction of the rarer pair of bases (a and t, or c and g) picks a bias
//! bin, and the bin and the expected correlation (`1 - (1 - i)` for `-i`, by
//! default `1 - .3`) set a match score and a mismatch cost in thousandths.
//! From them come the number of matches the last 60 columns must hold for
//! an end point (`ave_path`) and two tables over the last 15 columns. The
//! arithmetic is FastGA's, step for step: the frequencies are added in f32
//! and the rest is in f64 in the same order, so that bin edges and integer
//! casts fall where FastGA's do (`bench/fastga_spec.sh` checks it against
//! FastGA's own align.c).

// used by the aligner (stage 3, from step 3)
#![allow(dead_code)]

use super::contig::Contig;
use crate::Genome;

/// Columns of an alignment's history the waves follow (align.c's `PATH_LEN`).
pub(crate) const PATH_LEN: i32 = 60;
/// Columns in one trim test (`TRIM_LEN`).
pub(crate) const TRIM_LEN: u32 = 15;
/// The last [`TRIM_LEN`] columns of a history (`TRIM_MASK`).
pub(crate) const TRIM_MASK: u64 = (1 << TRIM_LEN) - 1;
/// Scores are in thousandths (`FRACTION`).
const FRACTION: f64 = 1000.0;
/// By bias bin (`Bias_Factor`).
const BIAS_FACTOR: [f64; 10] = [0.690, 0.690, 0.690, 0.690, 0.780, 0.850, 0.900, 0.933, 0.966, 1.000];

/// FastGA's alignment scoring for one genome A and correlation.
pub(crate) struct Spec {
    /// The expected correlation, 1 less the error rate.
    pub ave_corr: f64,
    /// The base frequencies it came from (a, c, g, t).
    pub freq: [f32; 4],
    /// The bias bin, 3 to 9.
    pub bias: usize,
    /// The bias was capped at 80/20 (FastGA warns).
    pub capped: bool,
    /// Matches the last [`PATH_LEN`] columns must hold for a point to be an
    /// end point.
    pub ave_path: i32,
    /// A match's score and a mismatch's cost, in thousandths.
    pub mscore: i32,
    pub dscore: i32,
    /// For the last 15 columns `x` (1 a match, the latest lowest): their
    /// score less the highest score reached before their last column (0 to
    /// start with), so `table[x] >= 0` when every suffix of them scores at
    /// least 0 (`TABLE`).
    pub table: Box<[i16]>,
    /// The score of those 15 columns (`SCORE`).
    pub score: Box<[i16]>,
}

impl Spec {
    /// The scoring for base frequencies `freq` (a, c, g, t) and correlation
    /// `ave_corr`.
    pub(crate) fn new(ave_corr: f64, freq: [f32; 4]) -> Spec {
        // the sum in f32, as C adds two floats, then widened
        let mut m = (freq[0] + freq[3]) as f64;
        if (m <= 0.0) == (m > 0.0) {
            // no frequencies (NaN)
            m = 0.5;
        }
        if m > 0.5 {
            m = 1.0 - m;
        }
        let mut bias = ((m + 0.025) * 20.0 - 1.0) as i32;
        let capped = m < 0.2;
        if capped {
            bias = 3;
        }
        let bias = bias as usize;
        let bf = BIAS_FACTOR[bias];
        let ave_path = (PATH_LEN as f64 * (1.0 - bf * (1.0 - ave_corr))) as i32;
        let mscore = (FRACTION * bf * (1.0 - ave_corr)) as i32;
        let dscore = FRACTION as i32 - mscore;
        let (table, score) = trim_tables(mscore, dscore);
        Spec { ave_corr, freq, bias, capped, ave_path, mscore, dscore, table, score }
    }
}

/// `TABLE` and `SCORE` (set_table): every 15-column history, its first
/// column the highest bit, built a column at a time over all prefixes.
fn trim_tables(mscore: i32, dscore: i32) -> (Box<[i16]>, Box<[i16]>) {
    // the score of each prefix, and the highest score before it
    let (mut s, mut hi) = (vec![0i32], vec![0i32]);
    for _ in 0..TRIM_LEN {
        let (mut ns, mut nh) = (Vec::with_capacity(2 * s.len()), Vec::with_capacity(2 * s.len()));
        for (&x, &h) in s.iter().zip(&hi) {
            let h = h.max(x);
            ns.extend([x - dscore, x + mscore]);
            nh.extend([h, h]);
        }
        (s, hi) = (ns, nh);
    }
    let table = s.iter().zip(&hi).map(|(&x, &h)| (x - h) as i16).collect();
    let score = s.iter().map(|&x| x as i16).collect();
    (table, score)
}

/// The number of a, c, g and t in the contigs of `g`, letters other than
/// a, c, g and t counting as a, as FAtoGDB counts them.
pub(crate) fn base_counts(g: &Genome, contigs: &[Contig]) -> [u64; 4] {
    const LO: u64 = 0x5555_5555_5555_5555;
    let mut n = [0u64; 4];
    for c in contigs {
        let words = g.words(c.seq as usize);
        let (mut p, end) = (c.start, c.start + c.len);
        while p < end {
            let w = (p / 32) as usize;
            // bases a..b of this word (base i at bits 62 - 2i and 63 - 2i)
            let a = (p % 32) as u32;
            let b = (end - w as u64 * 32).min(32) as u32;
            let keep = (!0u64 >> (2 * a)) & if b == 32 { !0 } else { !(!0u64 >> (2 * b)) };
            let v = keep & LO;
            let lo = words[w] & v;
            let hi = (words[w] >> 1) & v;
            let (c1, c2, c3) = ((lo & !hi).count_ones(), (hi & !lo).count_ones(), (lo & hi).count_ones());
            n[0] += (v.count_ones() - c1 - c2 - c3) as u64;
            n[1] += c1 as u64;
            n[2] += c2 as u64;
            n[3] += c3 as u64;
            p = (w as u64 + 1) * 32;
        }
    }
    n
}

/// The base frequencies FAtoGDB stores (a, c, g, t): each count over all
/// of them, divided in f64 and kept as f32 (NaN with no bases, as FastGA's).
pub(crate) fn base_freq(g: &Genome, contigs: &[Contig]) -> [f32; 4] {
    freq(base_counts(g, contigs))
}

/// The base frequencies of two genomes together, as [`base_freq`] gives
/// them for one (FG-19 fixed: FastGA scores by the first genome's alone).
pub(crate) fn base_freq_both(a: &Genome, ca: &[Contig], b: &Genome, cb: &[Contig]) -> [f32; 4] {
    let (x, y) = (base_counts(a, ca), base_counts(b, cb));
    freq([x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]])
}

fn freq(n: [u64; 4]) -> [f32; 4] {
    let total = n.iter().sum::<u64>() as f64;
    n.map(|x| (x as f64 / total) as f32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::contig::contigs;
    use std::path::PathBuf;

    fn data(f: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
    }

    /// FNV-1a 64 over int16 values as little-endian bytes, as
    /// bench/fastga_spec.c hashes FastGA's tables.
    fn fnv(x: &[i16]) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for &v in x {
            for b in v.to_le_bytes() {
                h = (h ^ b as u64).wrapping_mul(0x100_0000_01b3);
            }
        }
        h
    }

    fn hex(s: &str) -> u64 {
        u64::from_str_radix(s, 16).unwrap()
    }

    /// Every case FastGA's own New_Align_Spec was run on
    /// (tests/data/align/fastga_spec.tsv, by bench/fastga_spec.sh): every
    /// bias bin at every -i, a few ulps either side of each bin edge, no
    /// bases, random frequencies, and the test genomes' frequencies as
    /// FAtoGDB stores them, which mmat must also compute.
    #[test]
    fn matches_fastga() {
        assert!(check(&data("fastga_spec.tsv")) > 500);
    }

    /// The same on a file of cases from `bench/fastga_spec.sh` named by
    /// `MMAT_SPEC_CASES`, with whole genomes (by absolute path) and more
    /// random cases.
    #[test]
    #[ignore]
    fn matches_fastga_more() {
        let path = std::env::var("MMAT_SPEC_CASES").expect("MMAT_SPEC_CASES");
        eprintln!("{} cases", check(std::path::Path::new(&path)));
    }

    fn check(path: &std::path::Path) -> usize {
        let t = std::fs::read_to_string(path).unwrap();
        let mut cases = 0;
        for line in t.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = line.split('\t').collect();
            let freq = [1, 2, 3, 4].map(|i| f32::from_bits(hex(f[i]) as u32));
            let ave_corr = f64::from_bits(hex(f[5]));
            if f[0].ends_with(".fa.gz") || f[0].ends_with(".fa") {
                let g = Genome::open(if f[0].starts_with('/') { PathBuf::from(f[0]) } else { data(f[0]) }).unwrap();
                let got = base_freq(&g, &contigs(&g));
                assert_eq!(got.map(f32::to_bits), freq.map(f32::to_bits), "{}: base frequencies", f[0]);
            }
            let s = Spec::new(ave_corr, freq);
            let want: Vec<i64> = f[6..10].iter().map(|x| x.parse().unwrap()).collect();
            let got = [s.ave_path as i64, s.score[0x7fff] as i64, s.score[0] as i64, s.capped as i64];
            assert_eq!(got.as_slice(), want.as_slice(), "{}: ave_path, 15 matches, 15 mismatches, capped", f[0]);
            assert_eq!(s.score[0x7fff] as i32, 15 * s.mscore);
            assert_eq!(fnv(&s.score), hex(f[10]), "{}: SCORE", f[0]);
            assert_eq!(fnv(&s.table), hex(f[11]), "{}: TABLE", f[0]);
            cases += 1;
        }
        cases
    }

    /// The bias bins of the defaults (`-i .7`), from the review of FastGA's
    /// source (notes/fastga_code_review.md, 2.2).
    #[test]
    fn default_bins() {
        for (m, bias, ave_path, mscore) in
            [(0.49, 9, 42, 300), (0.45, 8, 42, 289), (0.40, 7, 43, 279), (0.35, 6, 43, 270), (0.30, 5, 44, 255), (0.25, 4, 45, 234), (0.21, 3, 47, 207)]
        {
            let (at, cg) = (m as f32 / 2.0, (1.0 - m) as f32 / 2.0);
            for freq in [[at, cg, cg, at], [cg, at, at, cg]] {
                let s = Spec::new(1.0 - 0.3, freq);
                assert_eq!((s.bias, s.ave_path, s.mscore, s.dscore), (bias, ave_path, mscore, 1000 - mscore), "{m}");
            }
        }
    }

    #[test]
    fn tables_by_definition() {
        let s = Spec::new(1.0 - 0.3, [0.25; 4]);
        for x in [0usize, 1, 0x4000, 0x7fff, 0x5555, 0x2aaa, 0x7ffe, 0x3fff] {
            // the score after each column, the first column the highest bit
            let mut sc = 0;
            let mut hi = 0;
            for i in (0..15).rev() {
                hi = hi.max(sc);
                sc += if x >> i & 1 == 1 { s.mscore } else { -s.dscore };
            }
            assert_eq!((s.score[x] as i32, s.table[x] as i32), (sc, sc - hi), "{x:#x}");
        }
    }

    #[test]
    fn counts_bases_in_contigs_only() {
        let mut r = crate::genome::tests::Rng::new(5);
        let seqs: Vec<(String, String)> = (0..40)
            .map(|i| {
                let len = r.below(300) as usize;
                let s: String = (0..len).map(|_| b"ACGTacgtNNnRY"[r.below(13) as usize] as char).collect();
                (format!("s{i}"), s)
            })
            .collect();
        let g = Genome::from_seqs(seqs.iter().map(|(n, s)| (n.as_str(), s.as_str())));
        let c = contigs(&g);
        let mut want = [0u64; 4];
        for k in &c {
            for p in k.start..k.start + k.len {
                want[g.base(k.seq as usize, p) as usize] += 1;
            }
        }
        assert_eq!(base_counts(&g, &c), want);
        let letters: usize =
            seqs.iter().map(|(_, s)| s.bytes().filter(|b| !matches!(b, b'N' | b'n')).count()).sum();
        assert_eq!(want.iter().sum::<u64>() as usize, letters);
        assert!(base_freq(&g, &[])[0].is_nan());
    }

    /// FG-19 fixed: two genomes are scored by their bases together, as one
    /// genome holding both would be, whichever is first.
    #[test]
    fn fg19_both_genomes_base_frequencies() {
        let mut r = crate::genome::tests::Rng::new(19);
        let mut seq = |n: usize, gc: u64| -> String {
            (0..n).map(|_| if r.below(100) < gc { b"GC"[r.below(2) as usize] } else { b"AT"[r.below(2) as usize] } as char).collect()
        };
        let (x, y) = (seq(5000, 30), seq(3000, 60));
        let ga = Genome::from_seqs([("x", x.as_str())]);
        let gb = Genome::from_seqs([("y", y.as_str())]);
        let gab = Genome::from_seqs([("x", x.as_str()), ("y", y.as_str())]);
        let (ca, cb, cab) = (contigs(&ga), contigs(&gb), contigs(&gab));
        let both = base_freq_both(&ga, &ca, &gb, &cb);
        assert_eq!(both.map(f32::to_bits), base_freq(&gab, &cab).map(f32::to_bits));
        assert_eq!(both.map(f32::to_bits), base_freq_both(&gb, &cb, &ga, &ca).map(f32::to_bits));
        // A's alone and B's alone fall in different bias bins
        let (sa, sb, s) = (Spec::new(0.7, base_freq(&ga, &ca)), Spec::new(0.7, base_freq(&gb, &cb)), Spec::new(0.7, both));
        assert_ne!(sa.ave_path, sb.ave_path, "{both:?}");
        assert!(s.ave_path == sa.ave_path || s.ave_path == sb.ave_path || (s.ave_path - sa.ave_path).signum() != (s.ave_path - sb.ave_path).signum());
    }
}
