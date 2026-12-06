//! FastGA's contigs: the stretches of each sequence between Ns.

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
pub(crate) fn contigs(g: &Genome) -> Vec<Contig> {
    let mut out = Vec::new();
    for s in 0..g.len() {
        let mut push = |start: u64, end: u64| {
            if end > start {
                out.push(Contig { seq: s as u32, start, len: end - start });
            }
        };
        let mut at = 0;
        for r in g.runs(s).iter().filter(|r| r.letter == b'N') {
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
}
