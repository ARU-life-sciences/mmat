//! Long help texts for `mmat --help` and `mmat COMMAND --help`.

pub const ABOUT: &str = "My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does";

pub const LONG_ABOUT: &str = "\
My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does.

Version 0.1: 'mmat align' gives FastGA's PAF without CIGARs; 'mmat search' and 'mmat place' do what
blastn -task dc-megablast does.";

pub const AFTER_LONG: &str = "\
What mmat replaces:
  FAtoGDB, GIXmake                       not needed (mmat align builds its index each run)
  FastGA A B -paf                        mmat align A B
  FastGA A                               mmat align A
  FastGA -v                              mmat align -v; --counts[=tsv] for the counts alone
  makeblastdb                            not needed
  blastn -task dc-megablast -outfmt 6    mmat search
  blastn ... -max_target_seqs 1          mmat place (the best place, and how sure it is)

Not written yet: FastGA's -pafx, -pafm, -psl and -1aln outputs, and blastn's other tasks.

Inputs are FASTA, FASTQ or GenBank/EMBL, plain, gzip, BGZF or zstd (detected from the bytes).
Errors go to stderr as one line starting 'mmat: ', with exit status 1 (2 for a bad command line).";

pub const ALIGN_AFTER: &str = "\
Output: FastGA's PAF (its default, no CIGAR): the same lines, in FastGA's order at one thread at any
-t (by the query's contig, then start, the target's contig and strand). Columns 10 and 11 are
estimates from the differences, as FastGA's; dv:f: is the divergence and df:i: the differences.
Writes nothing if there are no alignments (FastGA fails then).

--counts prints FastGA's -v lines instead of the alignments, and --counts=tsv the same counts as a
header and one row: for the query's index and then the target's, its 40-mers kept and dropped and
their positions (query_kmers_kept, query_kmers_dropped, query_positions, query_positions_dropped,
then target_..., all '*' for a genome with itself, which has one index); then seeds, seed_length
(their lengths added up), seed_positions (query positions with a seed), hits (chains covering -c
bases), alignments (before duplicates are removed), non_redundant (the PAF's lines) and
non_redundant_bases (their length on the query).

Examples:
  mmat align ilPieRapa1.fa.gz ilPieNapi1.fa.gz > rapa_napi.paf   # FastGA A B -paf
  mmat align -v -t 16 A.fa.gz B.fa.gz > out.paf                   # FastGA -v -T16
  mmat align genome.fa.gz > self.paf                              # a genome against itself
  mmat align --counts=tsv A.fa.gz B.fa.gz > counts.tsv            # the counts alone, as a table";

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
