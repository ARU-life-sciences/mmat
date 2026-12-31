//! Karlin–Altschul statistics as BLAST+ computes them for blastn (ported
//! from `blast_stat.c`, a United States government work in the public
//! domain): λ, K and H for ungapped scores, the tables of gapped values,
//! the length adjustment, e-values and bit scores.

use std::f64::consts::LN_2;

/// λ, K (with its log) and H of a scoring system.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Karlin {
    pub lambda: f64,
    pub k: f64,
    pub log_k: f64,
    pub h: f64,
}

impl Karlin {
    /// Expected number of alignments scoring `score` or more in a search
    /// space of `searchsp` (`BLAST_KarlinStoE_simple`).
    pub fn evalue(&self, score: i32, searchsp: i128) -> f64 {
        searchsp as f64 * (-self.lambda * score as f64 + self.log_k).exp()
    }

    /// Bit score of a raw score.
    pub fn bits(&self, score: i32) -> f64 {
        (self.lambda * score as f64 - self.log_k) / LN_2
    }

    /// The smallest score with an e-value of at most `e` in `searchsp`
    /// (`BlastKarlinEtoS_simple`).
    pub fn cutoff(&self, e: f64, searchsp: i128) -> i32 {
        let e = e.max(1.0e-297);
        (((self.k * searchsp as f64 / e).ln()) / self.lambda).ceil() as i32
    }
}

/// One row of BLAST's tables: gap open, gap extend, λ, K, H, α, β.
type Row = (i32, i32, f64, f64, f64, f64, f64);

/// `blastn_values_2_3`: substitution scores 2 and -3. The first row (gap
/// costs 0, 0) holds the values for linear gap costs.
const VALUES_2_3: &[Row] = &[
    (0, 0, 0.55, 0.21, 0.46, 1.2, -5.0),
    (4, 4, 0.63, 0.42, 0.84, 0.75, -2.0),
    (2, 4, 0.615, 0.37, 0.72, 0.85, -3.0),
    (0, 4, 0.55, 0.21, 0.46, 1.2, -5.0),
    (3, 3, 0.615, 0.37, 0.68, 0.9, -3.0),
    (6, 2, 0.63, 0.42, 0.84, 0.75, -2.0),
    (5, 2, 0.625, 0.41, 0.78, 0.8, -2.0),
    (4, 2, 0.61, 0.35, 0.68, 0.9, -3.0),
    (2, 2, 0.515, 0.14, 0.33, 1.55, -9.0),
];

/// `blastn_values_1_3`: substitution scores 1 and -3.
const VALUES_1_3: &[Row] = &[
    (0, 0, 1.374, 0.711, 1.31, 1.05, 0.0),
    (2, 2, 1.37, 0.70, 1.2, 1.1, 0.0),
    (1, 2, 1.35, 0.64, 1.1, 1.2, -1.0),
    (0, 2, 1.25, 0.42, 0.83, 1.5, -2.0),
    (2, 1, 1.34, 0.60, 1.1, 1.2, -1.0),
    (1, 1, 1.21, 0.34, 0.71, 1.7, -2.0),
];

/// `blastn_values_1_2`: substitution scores 1 and -2.
const VALUES_1_2: &[Row] = &[
    (0, 0, 1.28, 0.46, 0.85, 1.5, -2.0),
    (2, 2, 1.33, 0.62, 1.1, 1.2, 0.0),
    (1, 2, 1.30, 0.52, 0.93, 1.4, -2.0),
    (0, 2, 1.19, 0.34, 0.66, 1.8, -3.0),
    (3, 1, 1.32, 0.57, 1.0, 1.3, -1.0),
    (2, 1, 1.29, 0.49, 0.92, 1.4, -1.0),
    (1, 1, 1.14, 0.26, 0.52, 2.2, -5.0),
];

/// BLAST's values for one pair of substitution scores
/// (`s_GetNuclValuesArray`): a table by gap costs, the largest gap costs it
/// covers, and whether odd scores are rounded down for e-values.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NuclValues {
    rows: &'static [Row],
    open_max: i32,
    extend_max: i32,
    pub round_down: bool,
    /// β for gap costs beyond the table (`s_GetUngappedBeta`)
    ungapped_beta: f64,
}

/// The gapped values BLAST uses for a scoring system.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Gapped {
    /// From BLAST's table: λ, K and H, and the α and β of the length
    /// adjustment.
    Table(Karlin, f64, f64),
    /// Gap costs at or beyond the table's largest: each query strand's
    /// ungapped λ, K and H, with α = λ/H and this β.
    Ungapped(f64),
}

impl NuclValues {
    /// The values for match score `reward` and mismatch score `penalty`
    /// (negative), if BLAST has them.
    pub fn of(reward: i32, penalty: i32) -> Option<NuclValues> {
        let (rows, open_max, extend_max, round_down, ungapped_beta) = match (reward, penalty) {
            (2, -3) => (VALUES_2_3, 6, 4, true, -2.0),
            (1, -3) => (VALUES_1_3, 2, 2, false, 0.0),
            (1, -2) => (VALUES_1_2, 2, 2, false, 0.0),
            _ => return None,
        };
        Some(NuclValues { rows, open_max, extend_max, round_down, ungapped_beta })
    }

    /// The gapped values for these gap costs (`Blast_KarlinBlkNuclGappedCalc`,
    /// `Blast_GetNuclAlphaBeta`): gap costs 0 and 0 (linear, as megablast
    /// uses) take the table's first row; others their own row, or if
    /// beyond the table, the ungapped values; `None` if neither.
    pub fn gapped(&self, gap_open: i32, gap_extend: i32) -> Option<Gapped> {
        let row = |r: &Row| Gapped::Table(Karlin { lambda: r.2, k: r.3, log_k: r.3.ln(), h: r.4 }, r.5, r.6);
        let (linear, affine) = match self.rows.split_first() {
            Some((first, rest)) if first.0 == 0 && first.1 == 0 => (Some(first), rest),
            _ => (None, self.rows),
        };
        if gap_open == 0 && gap_extend == 0
            && let Some(r) = linear
        {
            return Some(row(r));
        }
        if let Some(r) = affine.iter().find(|r| r.0 == gap_open && r.1 == gap_extend) {
            return Some(row(r));
        }
        (gap_open >= self.open_max && gap_extend >= self.extend_max).then_some(Gapped::Ungapped(self.ungapped_beta))
    }
}

/// Gapped λ, K, H and the α and β of the length adjustment, from BLAST's
/// tables, for gap costs the table has.
#[cfg(test)]
pub(crate) fn gapped(reward: i32, penalty: i32, gap_open: i32, gap_extend: i32) -> Option<(Karlin, f64, f64)> {
    match NuclValues::of(reward, penalty)?.gapped(gap_open, gap_extend)? {
        Gapped::Table(k, a, b) => Some((k, a, b)),
        Gapped::Ungapped(_) => None,
    }
}

/// Ungapped λ, K and H for a query whose letters have scores `m[c][j]`
/// against subject base `j` (a, c, g, t, each a quarter of the subject),
/// as BLAST computes them from the query's composition
/// (`Blast_ScoreBlkKbpUngappedCalc`). `counts` gives how often each blastna
/// code occurs in the query. `None` if the scores cannot give statistics
/// (no positive score, or a mean score that is not negative).
pub(crate) fn ungapped(counts: &[u64; 16], m: &[[i32; 16]; 16]) -> Option<Karlin> {
    let total: u64 = counts[..15].iter().sum();
    if total == 0 {
        return None;
    }
    let mut by_score: Vec<(i32, f64)> = Vec::new();
    for (c, &n) in counts[..15].iter().enumerate() {
        if n == 0 {
            continue;
        }
        for row in m[c].iter().take(4) {
            by_score.push((*row, n as f64 / total as f64 * 0.25));
        }
    }
    let low = by_score.iter().map(|x| x.0).min()?;
    let high = by_score.iter().map(|x| x.0).max()?;
    if low >= 0 || high <= 0 {
        return None;
    }
    let mut probs = vec![0.0; (high - low + 1) as usize];
    for &(sc, p) in &by_score {
        probs[(sc - low) as usize] += p;
    }
    let sum: f64 = probs.iter().sum();
    for p in probs.iter_mut() {
        *p /= sum;
    }
    let score_avg: f64 = probs.iter().enumerate().map(|(i, p)| (low + i as i32) as f64 * p).sum();
    if score_avg >= 0.0 {
        return None;
    }
    let sp = ScoreProbs { probs, low, high, score_avg };
    let lambda = sp.lambda();
    let h = sp.h(lambda);
    let k = sp.k(lambda, h);
    Some(Karlin { lambda, k, log_k: k.ln(), h })
}

/// Score probabilities from `low` to `high` (`Blast_ScoreFreq`).
struct ScoreProbs {
    probs: Vec<f64>,
    low: i32,
    high: i32,
    score_avg: f64,
}

fn gcd(mut a: i32, mut b: i32) -> i32 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}

impl ScoreProbs {
    fn p(&self, score: i32) -> f64 {
        self.probs[(score - self.low) as usize]
    }

    /// `Blast_KarlinLambdaNR`, with `NlmKarlinLambdaNR`.
    fn lambda(&self) -> f64 {
        let (low, high) = (self.low, self.high);
        let mut d = -low;
        for i in 1..=(high - low) {
            if d <= 1 {
                break;
            }
            if self.p(low + i) != 0.0 {
                d = gcd(d, i);
            }
        }
        let (tolx, itmax, max_newton) = (1.0e-5, 20, 20 + 17);
        let x0 = (-0.5f64).exp();
        let mut x = if 0.0 < x0 && x0 < 1.0 { x0 } else { 0.5 };
        let (mut a, mut b) = (0.0f64, 1.0f64);
        let mut f = 4.0f64;
        let mut is_newton = false;
        for k in 0..itmax {
            let fold = f;
            let was_newton = is_newton;
            is_newton = false;
            let mut g = 0.0;
            f = self.p(low);
            let mut i = low + d;
            while i < 0 {
                g = x * g + f;
                f = f * x + self.p(i);
                i += d;
            }
            g = x * g + f;
            f = f * x + self.p(0) - 1.0;
            let mut i = d;
            while i <= high {
                g = x * g + f;
                f = f * x + self.p(i);
                i += d;
            }
            if f > 0.0 {
                a = x;
            } else if f < 0.0 {
                b = x;
            } else {
                break;
            }
            if b - a < 2.0 * a * (1.0 - b) * tolx {
                x = (a + b) / 2.0;
                break;
            }
            if k >= max_newton || (was_newton && f.abs() > 0.9 * fold.abs()) || g >= 0.0 {
                x = (a + b) / 2.0;
            } else {
                let p = -f / g;
                let y = x + p;
                if y <= a || y >= b {
                    x = (a + b) / 2.0;
                } else {
                    is_newton = true;
                    x = y;
                    if p.abs() < tolx * x * (1.0 - x) {
                        break;
                    }
                }
            }
        }
        -x.ln() / d as f64
    }

    /// `BlastKarlinLtoH`.
    fn h(&self, lambda: f64) -> f64 {
        let etonlam = (-lambda).exp();
        let mut sum = self.low as f64 * self.p(self.low);
        for score in self.low + 1..=self.high {
            sum = score as f64 * self.p(score) + etonlam * sum;
        }
        let scale = etonlam.powi(self.high);
        if scale > 0.0 { lambda * sum / scale } else { lambda * (lambda * self.high as f64 + sum.ln()).exp() }
    }

    /// `BlastKarlinLHtoK`.
    fn k(&self, lambda: f64, h: f64) -> f64 {
        let (mut low, mut high) = (self.low, self.high);
        let mut range = high - low;
        let mut divisor = -low;
        let mut i = 1;
        while i <= range && divisor > 1 {
            if self.p(self.low + i) != 0.0 {
                divisor = gcd(divisor, i);
            }
            i += 1;
        }
        high /= divisor;
        low /= divisor;
        let lambda = lambda * divisor as f64;
        range = high - low;
        let mut first_term = h / lambda;
        let exp_minus_lambda = (-lambda).exp();
        if low == -1 && high == 1 {
            let (pl, ph) = (self.p(low * divisor), self.p(high * divisor));
            return (pl - ph) * (pl - ph) / pl;
        }
        if low == -1 || high == 1 {
            if high != 1 {
                let avg = self.score_avg / divisor as f64;
                first_term = (avg * avg) / first_term;
            }
            return first_term * (1.0 - exp_minus_lambda);
        }
        let sumlimit = 0.0001;
        let iterlimit = 100usize;
        // probabilities of the scores low..=high, then of sums of them
        let prob_low: Vec<f64> = (0..=range).map(|j| self.p(self.low + j * divisor)).collect();
        let mut asp = vec![0.0f64; iterlimit * range as usize + 1];
        let mut outer_sum = 0.0;
        let (mut low_score, mut high_score) = (0i32, 0i32);
        asp[0] = 1.0;
        let mut inner_sum = 1.0;
        let mut iter = 0usize;
        while iter < iterlimit && inner_sum > sumlimit {
            let (mut first, mut last) = (range, range);
            low_score += low;
            high_score += high;
            // convolve: new asp[p] = sum over j of old asp[p - j] * prob_low[j]
            let mut p = (high_score - low_score) as isize;
            while p >= 0 {
                let mut s = 0.0;
                let mut q1 = p - first as isize;
                let q1e = p - last as isize;
                let mut j = first as usize;
                while q1 >= q1e {
                    s += asp[q1 as usize] * prob_low[j];
                    q1 -= 1;
                    j += 1;
                }
                asp[p as usize] = s;
                if first > 0 {
                    first -= 1;
                }
                if p <= range as isize {
                    last -= 1;
                }
                p -= 1;
            }
            // the sum of exp(lambda * score) weighted terms
            let mut idx = 0usize;
            inner_sum = asp[idx];
            let mut i = low_score + 1;
            while i < 0 {
                idx += 1;
                inner_sum = asp[idx] + inner_sum * exp_minus_lambda;
                i += 1;
            }
            inner_sum *= exp_minus_lambda;
            while i <= high_score {
                idx += 1;
                inner_sum += asp[idx];
                i += 1;
            }
            iter += 1;
            inner_sum /= iter as f64;
            outer_sum += inner_sum;
        }
        -(-2.0 * outer_sum).exp() / (first_term * (-lambda).exp_m1())
    }
}

/// `BLAST_ComputeLengthAdjustment`: the length by which the query and each
/// database sequence are shortened for the effective search space.
pub(crate) fn length_adjustment(k: f64, log_k: f64, alpha_d_lambda: f64, beta: f64, query_len: i64, db_len: i64, db_seqs: i64) -> i64 {
    let (m, n, nn) = (query_len as f64, db_len as f64, db_seqs as f64);
    let ell_max;
    {
        let a = nn;
        let mb = m * nn + n;
        let c = n * m - m.max(n) / k;
        if c < 0.0 {
            return 0;
        }
        ell_max = 2.0 * c / (mb + (mb * mb - 4.0 * a * c).sqrt());
    }
    let mut ell_max = ell_max;
    let (mut ell_min, mut ell_next) = (0.0f64, 0.0f64);
    let mut converged = false;
    for i in 1..=20 {
        let ell = ell_next;
        let ss = (m - ell) * (n - nn * ell);
        let ell_bar = alpha_d_lambda * (log_k + ss.ln()) + beta;
        if ell_bar >= ell {
            ell_min = ell;
            if ell_bar - ell_min <= 1.0 {
                converged = true;
                break;
            }
            if ell_min == ell_max {
                break;
            }
        } else {
            ell_max = ell;
        }
        ell_next = if ell_min <= ell_bar && ell_bar <= ell_max {
            ell_bar
        } else if i == 1 {
            ell_max
        } else {
            (ell_min + ell_max) / 2.0
        };
    }
    if converged {
        let mut adj = ell_min as i64;
        let ell = ell_min.ceil();
        if ell <= ell_max {
            let ss = (m - ell) * (n - nn * ell);
            if alpha_d_lambda * (log_k + ss.ln()) + beta >= ell {
                adj = ell as i64;
            }
        }
        adj
    } else {
        ell_min as i64
    }
}

/// The effective search space of a query strand of `query_len` against a
/// database of `db_len` bases in `db_seqs` sequences (`BLAST_CalcEffLengths`).
/// BLAST multiplies in 64 bits, which wraps past 9.2e18 (a 300-Mb query
/// against 30 Gb, say): the space turns negative, the cut-off falls to 1 and
/// every e-value prints as 0. The product here is exact, so it equals BLAST's
/// wherever BLAST's doesn't wrap.
pub(crate) fn search_space(kbp: &Karlin, alpha: f64, beta: f64, query_len: i64, db_len: i64, db_seqs: i64) -> i128 {
    let adj = length_adjustment(kbp.k, kbp.log_k, alpha / kbp.lambda, beta, query_len, db_len, db_seqs);
    let eff_db = (db_len - db_seqs * adj).max(1);
    eff_db as i128 * (query_len - adj) as i128
}

#[cfg(test)]
mod tests {
    use super::*;

    /// For a query of a, c, g and t only, a match has probability 1/4, so
    /// λ solves 0.25 e^(2λ) + 0.75 e^(-3λ) = 1.
    #[test]
    fn ungapped_2_3_for_an_acgt_query() {
        let m = crate::search::score::Scoring::blastn(2, -3, 5, 2).m;
        let mut counts = [0u64; 16];
        counts[..4].copy_from_slice(&[10, 20, 30, 40]);
        let k = ungapped(&counts, &m).unwrap();
        let f = 0.25 * (2.0 * k.lambda).exp() + 0.75 * (-3.0 * k.lambda).exp();
        assert!((f - 1.0).abs() < 1e-4, "{k:?}");
        assert!((k.lambda - 0.6337).abs() < 0.001, "{k:?}");
        assert!(k.k > 0.0 && k.k < 1.0 && k.h > 0.0, "{k:?}");
        // N scores -2 against every base: a lower mean score, a higher lambda
        counts[14] = 50;
        let kn = ungapped(&counts, &m).unwrap();
        assert!(kn.lambda > k.lambda);
        // all N: no positive score
        assert!(ungapped(&[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 9, 0], &m).is_none());
    }

    /// blastn's tables: (2, -3) rounds its scores down, (1, -3) does not;
    /// linear costs (0, 0) take the first row; costs past the table's take
    /// the ungapped values, with beta -2 for (2, -3) and 0 otherwise; costs
    /// within the table's range but not in it have no values.
    #[test]
    fn gapped_values_from_blastns_tables() {
        let v = NuclValues::of(2, -3).unwrap();
        assert!(v.round_down);
        let Some(Gapped::Table(k, alpha, beta)) = v.gapped(5, 2) else { panic!() };
        assert_eq!((k.lambda, k.k, k.h, alpha, beta), (0.625, 0.41, 0.78, 0.8, -2.0));
        assert!(matches!(v.gapped(100, 100), Some(Gapped::Ungapped(b)) if b == -2.0));
        assert!(v.gapped(1, 1).is_none());
        // blastn-short's 1, -3 with gaps of 5 + 2k: past the table
        let v = NuclValues::of(1, -3).unwrap();
        assert!(!v.round_down);
        assert!(matches!(v.gapped(2, 2), Some(Gapped::Table(..))));
        assert!(matches!(v.gapped(5, 2), Some(Gapped::Ungapped(b)) if b == 0.0));
        let Some(Gapped::Table(k, ..)) = NuclValues::of(1, -2).unwrap().gapped(0, 0) else { panic!() };
        assert_eq!(k.lambda, 1.28);
    }

    /// A dc-megablast hit from the benchmark: query 1,000 bp against P.
    /// napi (319,202,095 bp in 43 sequences), raw score 442 (from 344
    /// columns, 32 mismatches, 6 gap openings, 14 gap columns), printed as
    /// e-value 1.35e-109 and bit score 399.
    #[test]
    fn evalue_and_bits_of_a_blast_hit() {
        let (kbp, alpha, beta) = gapped(2, -3, 5, 2).unwrap();
        let sp = search_space(&kbp, alpha, beta, 1000, 319_202_095, 43);
        assert_eq!(crate::blast::evalue(kbp.evalue(442, sp)), "1.35e-109");
        assert_eq!(crate::blast::bits(kbp.bits(442)), "399");
    }

    /// blastn-rs's BLAST bug 1.1: BLAST's 64-bit search space wraps for a
    /// long query against a big database. mmat's equals BLAST's 64-bit
    /// product where that doesn't wrap, and is exact where it does.
    #[test]
    fn search_space_past_64_bits() {
        let (kbp, alpha, beta) = gapped(2, -3, 5, 2).unwrap();
        let blast = |q: i64, db: i64, n: i64| {
            let adj = length_adjustment(kbp.k, kbp.log_k, alpha / kbp.lambda, beta, q, db, n);
            ((db - n * adj).max(1)).checked_mul(q - adj).map(|sp| (sp, adj))
        };
        for (q, db, n) in [(1000, 319_202_095, 43), (500_000, 3_000_000_000, 25), (300_000_000, 30_000_000_000, 1)] {
            let (sp, _) = blast(q, db, n).unwrap();
            assert_eq!(search_space(&kbp, alpha, beta, q, db, n), sp as i128);
        }
        // a 1-Gb query against 30 Gb: 3e19, past i64::MAX
        let (q, db, n) = (1_000_000_000, 30_000_000_000, 1);
        assert!(blast(q, db, n).is_none());
        let sp = search_space(&kbp, alpha, beta, q, db, n);
        let adj = length_adjustment(kbp.k, kbp.log_k, alpha / kbp.lambda, beta, q, db, n);
        assert_eq!(sp, (db - adj) as i128 * (q - adj) as i128);
        assert!(sp > i64::MAX as i128);
        let e = kbp.evalue(100, sp);
        assert!(e > 0.0 && (e / (sp as f64 * kbp.evalue(100, 1)) - 1.0).abs() < 1e-12, "{e}");
        assert!(kbp.cutoff(1e-10, sp) > kbp.cutoff(1e-10, i64::MAX as i128), "a larger space, a higher cut-off");
    }
}
