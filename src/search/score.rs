//! blastn's letters and scores: the blastna alphabet BLAST+ uses inside
//! (a, c, g and t as 0 to 3, the IUPAC ambiguity codes as 4 to 14, 15 as
//! the sentinel between sequences) and its score matrix, with BLAST's
//! scores for ambiguity codes (`BlastScoreBlkNuclMatrixCreate`).

use crate::genome::Genome;

/// The sentinel between query strands; it scores far below anything.
pub(crate) const SENTINEL: u8 = 15;

/// Letter to blastna code: `ACGTRYMKWSBDHVN` in either case are 0 to 14,
/// U is T, `-` the sentinel, anything else N.
pub(crate) static FROM_LETTER: [u8; 256] = {
    let mut t = [14u8; 256];
    let s = b"ACGTRYMKWSBDHVN";
    let mut i = 0;
    while i < 15 {
        t[s[i] as usize] = i as u8;
        t[(s[i] + 32) as usize] = i as u8;
        i += 1;
    }
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t[b'-' as usize] = SENTINEL;
    t
};

/// blastna to ncbi4na (one bit per base it may be).
const TO_NCBI4NA: [u8; 16] = [1, 2, 4, 8, 5, 10, 3, 12, 9, 6, 14, 13, 11, 7, 15, 0];

/// The complement of each blastna code.
pub(crate) const COMPLEMENT: [u8; 16] = [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 13, 12, 11, 10, 14, 15];

/// A score for every pair of blastna codes.
pub(crate) type Matrix = [[i32; 16]; 16];

/// blastn's scoring: the matrix, the match and mismatch scores, and
/// affine gap costs (a gap of `k` costs `open + k * extend`; 0 and 0 for
/// megablast's greedy extension, whose gaps cost by the letter).
#[derive(Clone, Debug)]
pub(crate) struct Scoring {
    pub m: Matrix,
    pub reward: i32,
    pub penalty: i32,
    pub open: i32,
    pub extend: i32,
}

/// `BLAST_Nint`: rounds half away from zero.
fn nint(x: f64) -> i32 {
    if x < 0.0 { (x - 0.5) as i32 } else { (x + 0.5) as i32 }
}

impl Scoring {
    /// `reward` and `penalty` (negative) for a match and a mismatch of a,
    /// c, g and t; an ambiguity code scores the mean over the bases it may
    /// be, rounded as BLAST rounds it.
    pub fn blastn(reward: i32, penalty: i32, open: i32, extend: i32) -> Scoring {
        let mut degen = [0i32; 16];
        for (i, d) in degen.iter_mut().enumerate() {
            *d = if i < 4 { 1 } else { (0..4).filter(|&j| TO_NCBI4NA[i] & TO_NCBI4NA[j] != 0).count() as i32 };
        }
        let mut m = [[0i32; 16]; 16];
        for i in 0..16 {
            for j in i..16 {
                let v = if TO_NCBI4NA[i] & TO_NCBI4NA[j] != 0 {
                    nint(((degen[j] - 1) * penalty + reward) as f64 / degen[j] as f64)
                } else {
                    penalty
                };
                m[i][j] = v;
                m[j][i] = v;
            }
        }
        for i in 0..16 {
            m[15][i] = i32::MIN / 2;
            m[i][15] = i32::MIN / 2;
        }
        Scoring { m, reward, penalty, open, extend }
    }
}

/// Appends the blastna codes of bases `start..end` of sequence `seq`.
pub(crate) fn decode(g: &Genome, seq: usize, start: u64, end: u64, out: &mut Vec<u8>) {
    let n = out.len();
    g.codes(seq, start, end, out);
    let runs = g.runs(seq);
    for r in &runs[runs.partition_point(|r| r.end <= start)..] {
        if r.start >= end {
            break;
        }
        let code = FROM_LETTER[r.letter as usize];
        for p in r.start.max(start)..r.end.min(end) {
            out[n + (p - start) as usize] = code;
        }
    }
}

/// Appends the blastna codes of the reverse complement of `codes`.
pub(crate) fn push_revcomp(codes: &[u8], out: &mut Vec<u8>) {
    out.extend(codes.iter().rev().map(|&c| COMPLEMENT[c as usize]));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blastn_2_3_matrix() {
        let s = Scoring::blastn(2, -3, 5, 2);
        assert_eq!(s.m[0][0], 2);
        assert_eq!(s.m[0][1], -3);
        // N against a base: (3 * -3 + 2) / 4 = -1.75, rounded to -2
        assert_eq!(s.m[14][0], -2);
        assert_eq!(s.m[0][14], -2);
        assert_eq!(s.m[14][14], -2);
        // R (A or G) against A: (-3 + 2) / 2 = -0.5, rounded away from zero
        assert_eq!(s.m[0][4], -1);
        // R against C: no overlap
        assert_eq!(s.m[4][1], -3);
        assert!(s.m[15][0] < -1_000_000);
    }

    #[test]
    fn decode_keeps_ambiguity_codes() {
        let g = Genome::from_seqs([("s", "ACGTNNRYacgt")]);
        let mut v = Vec::new();
        decode(&g, 0, 0, 12, &mut v);
        assert_eq!(v, [0, 1, 2, 3, 14, 14, 4, 5, 0, 1, 2, 3]);
        v.clear();
        decode(&g, 0, 5, 7, &mut v);
        assert_eq!(v, [14, 4]);
        let mut rc = Vec::new();
        push_revcomp(&[0, 1, 4, 14], &mut rc);
        assert_eq!(rc, [14, 5, 2, 3]);
    }
}
