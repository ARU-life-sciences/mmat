//! Long help texts for `mmat --help` and `mmat COMMAND --help`.

pub const ABOUT: &str = "My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does";

pub const LONG_ABOUT: &str = "\
My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does.

mmat is under construction (version 0.1): 'mmat search' and 'mmat place' work (dc-megablast);
'mmat align', 'mmat index' and 'mmat compat' come next.";

pub const AFTER_LONG: &str = "\
What mmat replaces:
  FAtoGDB, GIXmake                       not needed (everything in memory)
  FastGA A B -paf                        mmat align A B
  FastGA A B -pafx | -pafm               mmat align --cigar eqx | m A B
  FastGA A                               mmat align A
  makeblastdb                            not needed; 'mmat index' to reuse a genome's seeds
  blastn -task dc-megablast -outfmt 6    mmat search
  blastn ... -max_target_seqs 1          mmat place (the best place, and how sure it is)
  FastGA's own command line              mmat compat FastGA ARGS

Inputs are FASTA, FASTQ or GenBank/EMBL, plain, gzip, BGZF or zstd (detected from the bytes).";

pub const ALIGN_AFTER: &str = "\
Output: FastGA's PAF (its default, no CIGAR): the same lines, in FastGA's order at one thread at any
-t (by the query's contig, then start, the target's contig and strand). Columns 10 and 11 are
estimates from the differences, as FastGA's; dv:f: is the divergence and df:i: the differences.
Writes nothing if there are no alignments (FastGA fails then).

Examples:
  mmat align ilPieRapa1.fa.gz ilPieNapi1.fa.gz > rapa_napi.paf   # FastGA A B -paf
  mmat align -v -t 16 A.fa.gz B.fa.gz > out.paf                   # FastGA -v -T16
  mmat align genome.fa.gz > self.paf                              # a genome against itself";

pub const SEARCH_AFTER: &str = "\
Output: blastn -outfmt 6 (qseqid sseqid pident length mismatch gapopen qstart qend sstart send
evalue bitscore), hits as blastn -task dc-megablast finds them, numbers as BLAST+ prints them.
E-values count the whole genome as the database, as makeblastdb would.

Examples:
  mmat search genes.fa genome.fa.gz > hits.tsv                    # dc-megablast, -outfmt 6
  mmat search -e 1e-10 -t 16 genes.fa genome.fa.gz";

pub const PLACE_AFTER: &str = "\
Output: one line per query, after a header: query, qlen, qstart, qend, strand, target, tlen, tstart,
tend (0-based, end exclusive, as PAF), pident, length (alignment columns), evalue, bits, hits (how
many hits pass -e) and next_bits (the bit score of the best hit elsewhere, '*' if none). A query
with no hit has '*' for its place and 0 hits.

Examples:
  mmat place pieces.fa genome.fa.gz > placed.tsv";

pub const INDEX_AFTER: &str = "\
Examples:
  mmat index genome.fa.gz          # writes genome.fa.gz.mmat, used by search and place when present";

pub const COMPAT_AFTER: &str = "\
Examples:
  mmat compat FastGA -pafx -T8 A.fa B.fa    # FastGA -pafx -T8 A.fa B.fa";
