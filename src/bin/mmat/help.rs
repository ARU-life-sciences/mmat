//! Long help texts for `mmat --help` and `mmat COMMAND --help`.

pub const ABOUT: &str = "My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does";

pub const LONG_ABOUT: &str = "\
My minimal alignment toolkit: align genomes as FastGA does, place sequences in a genome as blastn does.

'mmat align' gives FastGA's PAF (with or without CIGARs) and PSL, and 'mmat compat FastGA' runs
FastGA's own command lines; 'mmat search' and 'mmat place' do what blastn does with -task
dc-megablast, megablast, blastn or blastn-short, and write BLAST tables, SAM or CRAM.";

pub const AFTER_LONG: &str = "\
What mmat replaces:
  FAtoGDB, GIXmake                       not needed (mmat align builds its index each run)
  FastGA A B -paf                        mmat align A B
  FastGA A                               mmat align A
  FastGA -pafx, -pafm, -psl              mmat align -F pafx, -F pafm, -F psl
  FastGA -v                              mmat align -v; --counts[=tsv] for the counts alone
  FastGA ARGS...                         mmat compat FastGA ARGS... (FastGA's command line as it is)
  makeblastdb                            not needed; mmat index for many searches of one genome
  blastn -task dc-megablast -outfmt 6    mmat search
  blastn ... -outfmt '17 SQ SR'          mmat search --format sam (or cram)
  blastn -outfmt 6 (megablast)           mmat search --task megablast
  blastn -task blastn -outfmt 6          mmat search --task blastn (and so for blastn-short)
  blastn ... -max_target_seqs 1          mmat place (the best place, and how sure it is)

Not written yet: FastGA's .1aln output.

Inputs are FASTA, FASTQ or GenBank/EMBL, plain, gzip, BGZF or zstd (detected from the bytes).
Errors go to stderr as one line starting 'mmat: ', with exit status 1 (2 for a bad command line).";

pub const ALIGN_AFTER: &str = "\
The alignments are FastGA 1.5.2's with the FastGA bugs mmat knows of fixed (notes/fastga_fixes.md
in the source): seeds, chains and tubes that do not depend on the longest contig or the thread
count, duplicates removed as meant, the -l and -i cut-offs as documented (on the mean of the query
and target spans), contigs over 1 Gb aligned without overflow, and a genome against itself searched
once per pair of positions, each alignment written with its mirror image (the query's and target's
intervals swapped). --fastga 1.5.2 copies FastGA 1.5.2 exactly, bugs and all.

Output (-F): FastGA's lines, or for sam and cram records of the same alignments, in FastGA's order
at one thread at any -t (by the query's contig, then start, the target's contig and strand). Writes
nothing if there are no alignments (FastGA fails; SAM and CRAM: the header alone).
  paf    FastGA -paf, its default: no CIGAR. Columns 10 and 11 are estimates from the differences,
         as FastGA's; dv:f: is the divergence and df:i: the differences.
  pafx   FastGA -pafx: each alignment's path found again from its trace points, as FastGA's
         ALNtoPAF finds it, as a cg:Z: CIGAR of =, X, I (query bases) and D (target bases);
         columns 10 and 11 are then the matches and the alignment's columns, and dv:f: and df:i:
         from the path. As FastGA's, the differences are counted before gaps are moved to leave
         fewer, so df:i: can be a few more than the CIGAR's X, I and D, and column 10 as many
         fewer than its =.
  pafm   FastGA -pafm: the same with M for = and X.
  pafs   FastGA -pafs: each alignment's path as a short cs:Z: difference string (:N, *xy, +ins,
         -del); may be combined with x or m (e.g. -F pafxs, -F pafms).
  pafS   FastGA -pafS: the same with long cs:Z: (=ACGT... for matches; e.g. -F pafxS).
  psl    FastGA -psl: PSL lines (no header), the blocks of the same paths.
  sam    a record per alignment: the query genome's sequence as QNAME and the target's (the
         query's, with itself) as RNAME, as in PAF and minimap2's SAM (whose reference comes
         first; here it is second). The -pafx path between hard clips, with M for = and X
         (--eqx: = and X), matches told from mismatches by the bases as samtools calmd tells
         them; SEQ the query's bases as they align (--no-seq: '*'); MAPQ 255 and NM:i (the X, I
         and D). Of a query sequence's alignments, the one with most matches is primary; going
         down by matches, one overlapping a primary or supplementary one by over half the
         shorter is secondary (0x100), any other supplementary (0x800), as minimap2 marks them.
         The header lists every target sequence; query sequences with no alignment get no record.
  cram   the same records as CRAM 3.1 (to -o FILE, or redirected), with the target genome as
         the reference (samtools view -T TARGET.fa); its CIGARs read back with M. Records are in
         the query's order, as for sam: samtools sort puts them in the reference's, for an index.

--counts prints FastGA's -v lines instead of the alignments, and --counts=tsv the same counts as a
header and one row: for the query's index and then the target's, its 40-mers and their positions
(query_kmers_kept, query_positions, then target_..., '*' for a genome with itself, which has one
index); then seeds, seed_length
(their lengths added up), seed_positions (the query's bases), hits (chains covering -c
bases), alignments (before duplicates are removed), non_redundant (the PAF's lines) and
non_redundant_bases (their length on the query).

Examples:
  mmat align ilPieRapa1.fa.gz ilPieNapi1.fa.gz > rapa_napi.paf   # FastGA A B -paf
  mmat align -v -t 16 A.fa.gz B.fa.gz > out.paf                   # FastGA -v -T16
  mmat align genome.fa.gz > self.paf                              # a genome against itself
  mmat align -F pafx A.fa.gz B.fa.gz > out.paf                    # FastGA -pafx: with CIGARs
  mmat align -F psl A.fa.gz B.fa.gz > out.psl                     # FastGA -psl
  mmat align --index-dir idx REF.fa.gz Q.fa.gz > q.paf            # keep indexes in idx/ for reuse
  mmat align -F sam --eqx A.fa.gz B.fa.gz > a_on_b.sam            # SAM, B the reference
  mmat align -F cram -o a_on_b.cram A.fa.gz B.fa.gz               # the same as CRAM
  mmat align --counts=tsv A.fa.gz B.fa.gz > counts.tsv            # the counts alone, as a table
  mmat align --one-to-one -F pafx hap2.fa.gz hap1.fa.gz > net.paf # the allelic alignments only

--one-to-one writes only the alignments 'mmat net' keeps (see mmat net --help): each base of either
genome in at most one alignment, chosen by chain score, cut where a better chain covers part of one,
tagged nt:A:K (whole) or nt:A:P (a piece), nc:i: (the chain's rank) and ns:i: (its score). It needs
two genomes, and a format with the path (-F pafx, or one with a cs:Z:); --max-gap, --min-score and
--min-len tune it as for mmat net. The alignments come in the same order, less those dropped.";

pub const SEARCH_AFTER: &str = "\
Hits are those blastn finds with the same -task (dc-megablast unless --task says otherwise), each
query's as blastn finds them with that query alone (--one-batch: as blastn finds them in one batch of
all the queries); e-values count the whole genome as the database, as makeblastdb would. Each task
has blastn's defaults: -e 10 (1000 for blastn-short), and DUST on the queries for all but
blastn-short (blastn's DUST; --dust-union masks every interval it finds whole).

Output (--format):
  blast  blastn -outfmt 6, the default: qseqid sseqid pident length mismatch gapopen qstart qend
         sstart send evalue bitscore, numbers as BLAST+ prints them.
  sam    blastn -outfmt '17 SQ SR' (with -parse_deflines, and a database made with -parse_seqids),
         byte for byte but for the @PG line. A record per hit: flag 0 or 16, mapping quality 255,
         the aligned query bases in upper case between hard clips, and blastn's tags AS:i (raw
         score), EV:f (e-value), NM:i (gap columns only, as blastn counts it), PI:f (identities per
         column without a gap) and BS:f (bits). The header, as blastn's, lists only the sequences
         hit, in the order first hit, so records are held until the end (past 64 MiB in a temp
         file in $TMPDIR); with no hits nothing is written.
  cram   the same records as CRAM 3.1 (to -o FILE, or redirected), with every genome sequence in
         the header and the genome as the reference. Read it with the genome: samtools view -T
         GENOME (plain or bgzipped) or mmst view -T GENOME. Reals in tags are single-precision, as
         in BAM, so e-values below about 1e-38 read back as 0.

With GENOME.mmat there ('mmat index GENOME'), the genome is read from it rather than from GENOME,
and a few queries' words are looked up in it rather than found by scanning the genome: the same
hits, sooner (for dc-megablast, whose seeds the index holds; the other tasks scan its genome).
--index FILE names another index of GENOME, and --no-index reads GENOME.

Examples:
  mmat search genes.fa genome.fa.gz > hits.tsv                    # dc-megablast, -outfmt 6
  mmat search -e 1e-10 -t 16 genes.fa genome.fa.gz
  mmat search --format sam genes.fa genome.fa.gz > hits.sam       # -outfmt '17 SQ SR'
  mmat search --task megablast contigs.fa genome.fa.gz            # blastn's default: near-identical
  mmat search --task blastn repeats.fa genome.fa.gz               # words of 11, one hit enough
  mmat search --task blastn-short primers.fa genome.fa.gz         # queries under 50 bases
  mmat search gene.fa genome.fa.gz.mmat                           # an index, without its genome";

pub const PLACE_AFTER: &str = "\
Output (--format):
  tsv    one line per query, after a header: query, qlen, qstart, qend, strand, target, tlen,
         tstart, tend (0-based, end exclusive, as PAF), pident, length (alignment columns), evalue,
         bits, hits (how many hits pass -e) and next_bits (the bit score of the best hit elsewhere,
         '*' if none). A query with no hit has '*' for its place and 0 hits.
  sam    one record per query, in order, after a header with every genome sequence: the best hit
         with soft clips, so the whole query is there (samtools fasta gives the queries back), and
         search's tags, but NM:i as SAM counts it (mismatches and gap columns), with XN:i (hits)
         and XB:f (next_bits, left out if none). A query with no hit is unmapped (flag 4).
  cram   the same records as CRAM 3.1, as search --format cram writes them.

Uses GENOME.mmat ('mmat index GENOME') as 'mmat search' does: the same places, sooner for a few
queries.

Examples:
  mmat place pieces.fa genome.fa.gz > placed.tsv
  mmat place --format cram -o placed.cram pieces.fa genome.fa";

pub const COMPAT_AFTER: &str = "\
FastGA 1.5.2's command line (with .bed files after '#' in place of FastGA's .1ano):
  mmat compat FastGA [-vMS] [-L:<log>] [-T<int(8)>] [-P<dir($TMPDIR)>] [-paf[mxsS]*|-psl]
                     [-f<int(10)>] [-c<int(85)>] [-s<int(1000)>] [-l<int(100)>] [-i<float(.7)>]
                     <source1> (#[<mask>[.bed]])* [<source2> (#[<mask>[.bed]])*]

As FastGA: 8 threads unless -T, temp files in -P, else $TMPDIR, else '.'; the PAF or PSL on stdout
and -v's counts on stderr (and/or appended to -L:<log>); a source is NAME, or NAME with the first
of .fasta.gz, .fna.gz, .fa.gz, .gz, .fasta, .fna, .fa that is there. -M soft-masks using lower-case
stretches in the FASTAs, '#' or '#ROOT' (the genome's name less its extension) soft-masks the
preceding genome's lower-case stretches, and '#FILE' (an mmat extension where FastGA takes .1ano)
soft-masks it with intervals from a standard BED (.bed or .bed.gz) file; multiple '#' / '#FILE'
masks are unioned. Quote '#' arguments in a shell, where a word starting # begins a comment. Masks
are FastGA's through indexes made with GIXmake -T1 '#MASK' (FastGA itself ignores -M and # on FASTA
input), less two FastGA bugs: a union of three or more masks on a contig loses some, and a BED
interval running into an N gap is not masked past it. -S seeds adaptamers in both directions
between two genomes, -l (>= 51) keeps alignments of l bases or more, and -i in [0.55, 1.0) sets wave
scoring and keeps up to 1 - i differences per base (both on the mean of the two spans; FastGA keeps
them from l - 50 query bases and up to (1 - i) + 0.05). The lines are FastGA 1.5.2's once sorted,
less the FastGA bugs mmat fixes (mmat align --help); --fastga=1.5.2 copies FastGA 1.5.2 exactly.
In FastGA's order at one thread.
Messages start 'mmat:', exit status 1.

Refused, with a one-line error: -1: (FastGA's .1aln), .1ano mask files (give .bed instead), -k,
-l <= 50 (where FastGA fails), FastGA's .gix and .1gdb files, and 1-code sequence files. A FASTA
with a .gix or .1gdb of its root beside it is refused too, as FastGA would align those instead.

Examples:
  mmat compat FastGA -pafx -T16 A.fa.gz B.fa.gz > out.paf
  mmat compat FastGA -M -pafxs A.fa.gz B.fa.gz > out.paf
  mmat compat FastGA -paf A.fa.gz '#' '#repeats.bed' B.fa.gz '#repeats_b.bed' > out.paf
  mmat compat FastGA -psl -v genome.fa > self.psl";

pub const INDEX_AFTER: &str = "\
Writes GENOME.mmat (or -o FILE): the genome, packed, and where each of its seed words is, about 4
bytes per letter of the genome. 'mmat search' and 'mmat place' use GENOME.mmat when it is there
(or the index given with --index, or GENOME itself if it is a .mmat file): they read no FASTA, and
look a few queries' words up rather than scanning the genome for them. The hits are the same as
without the index. An index of GENOME as it was is refused (its size and a hash of its bytes are
compared): index it again.

Examples:
  mmat index genome.fa.gz                                          # writes genome.fa.gz.mmat
  for g in genes/*.fa; do mmat search $g genome.fa.gz > $g.tsv; done   # each uses the index
  mmat place pieces.fa genome.fa.gz.mmat > placed.tsv              # the index without the genome";

pub const NET_AFTER: &str = "\
The net (the default) keeps the allelic alignments of two genomes: every base of either genome in
at most one alignment, chosen by chain score, as UCSC's chainNet chooses, so that alignments of
paralogous copies (segmental duplications, repeats) do not make false differences.
  1. Chains. Alignments of the same two sequences, on the same strand and in the same order on
     both, with gaps of at most --max-gap, are joined: the best chain ending at each alignment,
     then the chains taken best first, each alignment in one.
  2. Scores. An alignment scores 1 a match, -1 a mismatch, and gap(L) a run of L inserted or
     deleted bases: L/100 plus twice L's binary digits (1 base 2, 100 bases 15, 1 kb 30, 10 kb
     128, 100 kb 1,034). A chain scores its alignments, less gap() of the bases between each two
     on the query and on the target, and less any bases where the two overlap.
  3. The net. Chains are taken best first, and each alignment of a chain is kept where none of
     its bases, on either genome, is in an alignment kept before: one partly covered is cut to
     the stretches that are not, each ending in matches, and stretches under --min-len are
     dropped; so is a chain whose kept stretches score under --min-score.
  4. Synteny. Only aligned bases are covered, so the bases between two alignments of a chain are
     free for another. A chain inside the span of a better chain kept, on either genome, is kept
     only if it is syntenic with it (on the same two sequences, and on the other genome within
     --max-gap of the gap it fills: an inversion, or more of the same region), or scores at least
     --min-nonsyntenic. This drops paralogous pairs filling gaps, such as a transposon only one
     haplotype has aligned with an unrelated one only the other has (UCSC's netFilter -syn).
So of a segmental duplication, the copy whose alignment chains with its flanks is kept, and the
other copy is not, on either genome, and an inversion within a chain is kept too.

Input: the PAF of a query genome's alignments with a target genome (one run of mmat align, FastGA,
minimap2), each with its path as a cg:Z: of = and X (mmat align -F pafx, minimap2 --eqx) or as a
cs:Z: (minimap2 --cs), plain or gzip. Unmapped records (target '*') are left out. A genome with
itself is netted as two genomes.

Output: the records kept, in the input's order, tagged nt:A:K (kept whole) or nt:A:P (a piece of
one cut where a better chain covers it), nc:i: (the chain's rank by score, from 1) and ns:i: (its
score); with --all, the records dropped as well, tagged nt:A:D. A piece's ends, columns 10 and 11,
NM:i:, cg:Z: and cs:Z: (in the input's forms), dv:f: and df:i: are its own; it keeps tp:A: and
leaves out the record's other tags (AS:i:, s1:i:, de:f: ...), which describe the whole alignment.
--query-bed and --target-bed write the bases kept (each in one alignment) as BED, -v a summary
of what was kept and why chains were dropped.

--paftools applies paftools.js call's rule (minimap2 2.28-r1209's) instead, to records as they are, with
or without paths: records in the order of 'LC_ALL=C sort -k6,6 -k8,8n' (its usage's), less those
under -l columns (10 kb), under -q mapping quality (5), secondary (s1:i: but no s2:i:) or tagged
tp:A:S or tp:A:i, then its sweep along each target sequence. --target-bed gets its R lines: the
target's bases covered by exactly one alignment, where that alignment has -L columns or more (50
kb); the output, the records it calls variants from (-L columns or more), tagged nt:A:K.

Examples:
  mmat align -F pafx hap2.fa.gz hap1.fa.gz | mmat net - > net.paf
  mmat net aln.paf --query-bed q_once.bed --target-bed t_once.bed -v -o net.paf
  minimap2 -cx asm5 --cs hap1.fa hap2.fa | mmat net --paftools - --target-bed R.bed > called.paf";
