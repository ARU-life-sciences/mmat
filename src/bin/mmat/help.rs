//! Long help texts for `mmat --help` and `mmat COMMAND --help`.

pub const ABOUT: &str = "My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does";

pub const LONG_ABOUT: &str = "\
My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does.

'mmat align' gives FastGA's PAF (with or without CIGARs) and PSL, and 'mmat compat FastGA' runs
FastGA's own command lines; 'mmat search' and 'mmat place' do what blastn -task dc-megablast does.";

pub const AFTER_LONG: &str = "\
What mmat replaces:
  FAtoGDB, GIXmake                       not needed (mmat align builds its index each run)
  FastGA A B -paf                        mmat align A B
  FastGA A                               mmat align A
  FastGA -pafx, -pafm, -psl              mmat align -F pafx, -F pafm, -F psl
  FastGA -v                              mmat align -v; --counts[=tsv] for the counts alone
  FastGA ARGS...                         mmat compat FastGA ARGS... (FastGA's command line as it is)
  makeblastdb                            not needed
  blastn -task dc-megablast -outfmt 6    mmat search
  blastn ... -max_target_seqs 1          mmat place (the best place, and how sure it is)

Not written yet: FastGA's .1aln output, and blastn's other tasks.

Inputs are FASTA, FASTQ or GenBank/EMBL, plain, gzip, BGZF or zstd (detected from the bytes).
Errors go to stderr as one line starting 'mmat: ', with exit status 1 (2 for a bad command line).";

pub const ALIGN_AFTER: &str = "\
Output (-F): FastGA's lines, in FastGA's order at one thread at any -t (by the query's contig, then
start, the target's contig and strand). Writes nothing if there are no alignments (FastGA fails).
  paf    FastGA -paf, its default: no CIGAR. Columns 10 and 11 are estimates from the differences,
         as FastGA's; dv:f: is the divergence and df:i: the differences.
  pafx   FastGA -pafx: each alignment's path found again from its trace points, as FastGA's
         ALNtoPAF finds it, as a cg:Z: CIGAR of =, X, I (query bases) and D (target bases);
         columns 10 and 11 are then the matches and the alignment's columns, and dv:f: and df:i:
         from the path. As FastGA's, the differences are counted before gaps are moved to leave
         fewer, so df:i: can be a few more than the CIGAR's X, I and D, and column 10 as many
         fewer than its =.
  pafm   FastGA -pafm: the same with M for = and X.
  psl    FastGA -psl: PSL lines (no header), the blocks of the same paths.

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
  mmat align -F pafx A.fa.gz B.fa.gz > out.paf                    # FastGA -pafx: with CIGARs
  mmat align -F psl A.fa.gz B.fa.gz > out.psl                     # FastGA -psl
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

pub const COMPAT_AFTER: &str = "\
FastGA 1.2's command line, unchanged:
  mmat compat FastGA [-v] [-T<int(8)>] [-P<dir($TMPDIR)>] [-paf|-pafx|-pafm|-psl]
                     [-f<int(10)>] [-c<int(85)>] [-s<int(1000)>] <source1> [<source2>]

As FastGA: 8 threads unless -T, temp files in -P, else $TMPDIR, else '.'; the PAF or PSL on stdout
and -v's counts on stderr; a source is NAME, or NAME with the first of .fasta.gz, .fna.gz, .fa.gz,
.gz, .fasta, .fna, .fa that is there. The lines are FastGA's once sorted (in FastGA's order at one
thread, as 'mmat align'). Messages start 'mmat:', exit status 1.

Refused, with a one-line error: -1: (FastGA's .1aln), -k, -S, -l other than 100, -i (even -i.7
differs from FastGA's default, as 1-.7 is not .3 in floating point), FastGA's .gix and .1gdb files,
and 1-code sequence files. A FASTA with a .gix or .1gdb of its root beside it is refused too, as
FastGA would align those instead.

Examples:
  mmat compat FastGA -pafx -T16 A.fa.gz B.fa.gz > out.paf
  mmat compat FastGA -psl -v genome.fa > self.psl";
