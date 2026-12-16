//! FastGA's contigs: the stretches of each sequence between Ns (or, with
//! FG-04 fixed, between any letters other than a, c, g and t).

use crate::Genome;

/// A stretch of a sequence with no N in it, which is what FastGA aligns:
/// FAtoGDB splits each sequence at every N (`-n` 0, its default), and reads
/// every other letter that is not a, c, g or t as a, as mmat packs it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Contig {
    /// The sequence it is in.
    pub seq: u32,
    /// Its first base in the sequence.
    pub start: u64,
    /// Its length.
    pub len: u64,
}

/// The contigs of a genome, in order: sequence by sequence, left to right
/// (FastGA's order in its genome database).
#[cfg(test)]
pub(crate) fn contigs(g: &Genome) -> Vec<Contig> {
    contigs_split(g, false)
}

/// [`contigs`], split at every letter other than a, c, g and t if `all`
/// (FG-04 fixed: FastGA reads R, Y and the rest as a, so they seed and
/// match as a's), not at N alone.
pub(crate) fn contigs_split(g: &Genome, all: bool) -> Vec<Contig> {
    let mut out = Vec::new();
    for s in 0..g.len() {
        let mut push = |start: u64, end: u64| {
            if end > start {
                out.push(Contig { seq: s as u32, start, len: end - start });
            }
        };
        let mut at = 0;
        for r in g.runs(s).iter().filter(|r| all || r.letter == b'N') {
            push(at, r.start);
            at = r.end;
        }
        push(at, g.seq_len(s));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_at_every_n_and_nothing_else() {
        let g = Genome::from_seqs([("a", "NNACGTnACRYGTN"), ("b", "NNNN"), ("c", "acgt")]);
        let c: Vec<_> = contigs(&g).iter().map(|c| (c.seq, c.start, c.len)).collect();
        // n splits as N does; R and Y stay inside a contig (read as a)
        assert_eq!(c, [(0, 2, 4), (0, 7, 6), (2, 0, 4)]);
    }

    /// FG-04 fixed: R, Y and other letters split contigs as N does.
    #[test]
    fn fg04_split_at_every_other_letter() {
        let g = Genome::from_seqs([("a", "NNACGTnACRYGTN"), ("b", "NNNN"), ("c", "acgt"), ("d", "AwCGTkkA")]);
        let c: Vec<_> = contigs_split(&g, true).iter().map(|c| (c.seq, c.start, c.len)).collect();
        assert_eq!(c, [(0, 2, 4), (0, 7, 2), (0, 11, 2), (2, 0, 4), (3, 0, 1), (3, 2, 3), (3, 7, 1)]);
        assert_eq!(contigs_split(&g, false), contigs(&g));
    }
}
