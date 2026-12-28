//! # mmat: my minimal alignment toolkit
//!
//! mmat is a library and a command-line tool, `mmat`, for two jobs:
//!
//! - **aligning two genomes**, or a genome with itself, as
//!   [FastGA](https://github.com/thegenemyers/FASTGA) does: the same
//!   alignments, in less time, with no index kept on disk;
//! - **placing pieces of sequence in a genome** (genes, contigs, repeat
//!   monomers, organellar fragments, primers), with e-values, as blastn
//!   does (its dc-megablast, megablast, blastn and blastn-short tasks), without a
//!   database step, or with a saved [`Index`] of the genome for many
//!   searches of it.
//!
//! The two share one [`Genome`] type, one [`Alignment`] type, and writers
//! for PAF ([`paf`]), BLAST tables ([`blast`]), and SAM and CRAM
//! ([`sam`]).
//!
//! ## Where it stands
//!
//! Both jobs work:
//!
//! - [`align::align`] writes FastGA 1.5.2's PAF with FastGA's bugs fixed (or
//!   exactly FastGA 1.5.2's, as [`align::AlignOptions::fastga`] says), with or without CIGARs (`-pafx`, `-pafm`
//!   or `-paf`, as [`align::AlignOptions::cigar`] says), `cs:Z:` tags (`-pafs`,
//!   `-pafS`, [`align::AlignOptions::cs`]), and soft-masking from FASTA
//!   lower-case stretches and/or standard `.bed` files,
//!   and [`align::align_psl`] its PSL (`-psl`), copying a release the same
//!   lines as FastGA's once sorted; [`align::align_each`] gives the same alignments as values,
//!   [`align::align_sam`] (and `align::align_cram`) writes them as SAM (and
//!   CRAM) records, and [`align::counts`] the counts FastGA's `-v` prints.
//! - [`search::search`] finds what blastn finds with `-task dc-megablast`,
//!   `megablast`, `blastn` or `blastn-short` ([`search::Task`]), with its scores and
//!   e-values, and [`search::place`] each query's best place and how sure
//!   it is. [`sam::Writer`] writes the hits as blastn's
//!   SAM (`-outfmt '17 SQ SR'`), byte for byte, and places as SAM with one
//!   record per query; `sam::CramWriter` the same records as CRAM.
//! - [`Index`] (`mmat index`) saves a genome with the places of its seed
//!   words, so that many searches of it, one query at a time for
//!   instance, read no FASTA and look each query's words up rather than
//!   scanning the genome: the same hits, sooner.
//! - [`net::net`] (`mmat net`, `mmat align --one-to-one`) keeps the best
//!   chains of two genomes' alignments so that each base of either is in
//!   one alignment at most, as UCSC's chainNet does: two haplotypes'
//!   allelic alignments, without those of repeats and duplications.
//!   [`net::paftools`] applies `paftools.js call`'s rule instead.
//!
//! Not written yet: FastGA's `.1aln` output.
//! The repository's `PLAN.md` has the stages and their results.
//!
//! Options structs ([`align::AlignOptions`], [`search::SearchOptions`],
//! [`IndexOptions`]), the structs of counts, placements and genome
//! alignments, [`sam::Program`], and the [`Error`], [`search::Task`],
//! [`paf::CigarTag`] and [`sam::Header`] enums are
//! `#[non_exhaustive]`, so that settings, figures and kinds can be added
//! without breaking callers: start options from `Default::default()` and
//! set fields, and give a `match` a `_` arm.
//!
//! ## Genomes
//!
//! [`Genome::open`] reads FASTA, FASTQ or GenBank/EMBL, plain, gzip, BGZF
//! or zstd (detected from the bytes), with [mmft](https://docs.rs/mmft).
//! Bases are packed two bits each; letters other than a, c, g and t, and
//! lower case, are kept on the side, so the sequence can be given back
//! exactly as read.
//!
//! ```
//! use mmat::Genome;
//!
//! let g = Genome::from_seqs([("chr1 a description", "ACGTNNNNacgt")]);
//! assert_eq!((g.name(0), g.seq_len(0)), ("chr1", 12));
//! let mut v = Vec::new();
//! g.letters(0, 2, 10, &mut v);
//! assert_eq!(v, b"GTNNNNac");
//! ```
//!
//! ## Alignments
//!
//! An [`Alignment`] joins a [`Span`] of a query sequence to a [`Span`] of a
//! target sequence, both on the forward strand, with `reverse` set when the
//! query aligns with the target's reverse strand. Its path reads along the
//! target, with the query reverse-complemented for a reverse alignment, as
//! in PAF and SAM.
//!
//! ```
//! use mmat::{Alignment, Genome, Span, paf};
//!
//! let q = Genome::from_seqs([("q", "ACGTT")]);
//! let t = Genome::from_seqs([("t", "GGAACCGT")]);
//! // ACGTT reverse-complemented is AACGT; the target has AACCGT
//! let a = Alignment::new(Span::new(0, 0, 5), Span::new(0, 2, 8), true, "3=1D2=".parse()?)?;
//! a.verify(&q, &t)?;
//! let n = a.counts(&q, &t);
//! assert_eq!((n.matches, n.deletions, n.columns()), (5, 1, 6));
//!
//! let mut w = paf::Writer::new(Vec::new()).cigar(paf::CigarTag::Eqx).cs(true);
//! w.write(&a, &q, &t)?;
//! assert_eq!(
//!     String::from_utf8(w.into_inner())?,
//!     "q\t5\t0\t5\t-\tt\t8\t2\t8\t5\t6\t255\tNM:i:1\tcg:Z:3=1D2=\tcs:Z::3-c:2\n"
//! );
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ## Conventions
//!
//! - **Coordinates.** 0-based and half-open on the forward strand of both
//!   sequences, with `reverse` for the strand. The writers convert: PAF as
//!   is, BLAST tables 1-based with the subject's start after its end on the
//!   reverse strand, SAM 1-based with the query reverse-complemented.
//! - **Threads.** Options structs have a `threads` field, where 0 means
//!   [`default_threads`]: `$LSB_DJOB_NUMPROC` under LSF, otherwise every
//!   core.
//! - **Order.** Results come back in the same order at any thread count:
//!   alignments by query sequence and position
//!   ([`Alignment::cmp_position`]), hits by query in input order and then
//!   by e-value. Output is byte-identical whatever the thread count.
//! - **Errors.** One [`Error`], naming the file or value at fault. The
//!   library prints nothing, unless `MMAT_TIMES` is set in the
//!   environment: then [`align`] writes each phase's time, CPU and memory
//!   to stderr.
//! - **Features.** `cli` (default) builds the `mmat` command with clap;
//!   `cram` (default) adds `sam::CramWriter` and the commands' `--format
//!   cram`, through [mmst](https://docs.rs/mmst) (pure Rust, no C
//!   libraries). The library alone, with `default-features = false`,
//!   depends on mmft, thiserror and anyhow, and on libc on Unix.

#![warn(missing_docs)]

pub mod align;
mod alignment;
pub mod blast;
mod error;
pub mod genome;
mod mem;
pub mod net;
pub mod paf;
mod par;
pub mod sam;
pub mod search;

pub use alignment::{Alignment, Cigar, Counts, Hit, Op, Span};
pub use error::{Error, Result};
pub use genome::{Genome, Run};
pub use par::default_threads;
pub use search::{Index, IndexOptions};
