//! `mmat`: the command-line tool.

mod compat;
mod help;
mod net;

use std::fs::File;
use std::io::{self, BufWriter, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use anyhow::{Context, bail};
use clap::{Args, Parser, Subcommand, ValueEnum};
use mmat::align::{AlignOptions, Counts, FastgaVersion, IndexCounts};
use mmat::paf::{CigarTag, CsTag};
use mmat::search::{Placement, SearchOptions, Task, place, search};
use mmat::{Genome, Hit, Index, IndexOptions, blast, sam};

#[derive(Parser)]
#[command(
    name = "mmat",
    version,
    about = help::ABOUT,
    long_about = help::LONG_ABOUT,
    after_help = "'mmat --help' maps FastGA and blastn to mmat's commands; 'mmat <command> --help' explains a command.",
    after_long_help = help::AFTER_LONG,
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Align two genomes, or one with itself, as FastGA does (PAF or PSL)
    #[command(after_help = help::ALIGN_AFTER)]
    Align(AlignArgs),
    /// Search a genome for sequences, as blastn does (BLAST tabular or SAM)
    #[command(after_help = help::SEARCH_AFTER)]
    Search(SearchArgs),
    /// Place each sequence in a genome: its best hit, and how sure it is
    #[command(after_help = help::PLACE_AFTER)]
    Place(PlaceArgs),
    /// Index a genome for many searches and places (GENOME.mmat)
    #[command(after_help = help::INDEX_AFTER)]
    Index(IndexArgs),
    /// Keep the one-to-one (allelic) alignments of two genomes from a PAF,
    /// as chainNet does, or paftools.js call's
    #[command(after_help = help::NET_AFTER)]
    Net(net::NetArgs),
    /// Run a FastGA command line as it is: mmat compat FastGA ARGS...
    #[command(subcommand)]
    Compat(CompatCmd),
}

#[derive(Subcommand)]
enum CompatCmd {
    /// FastGA 1.5.2: align two genomes, or one with itself
    #[command(name = "FastGA", disable_help_flag = true, after_help = help::COMPAT_AFTER)]
    Fastga(CompatArgs),
}

#[derive(Args)]
struct CompatArgs {
    /// FastGA's arguments (with .bed mask files after '#' in place of .1ano)
    #[arg(trailing_var_arg = true, allow_hyphen_values = true, value_name = "ARGS")]
    args: Vec<String>,
    /// Print help
    #[arg(long, action = clap::ArgAction::Help)]
    help: Option<bool>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum AlignFormat {
    /// PAF, optionally with cg:Z: (x or m) and/or cs:Z: (s or S)
    Paf(CigarTag, CsTag),
    /// PSL (FastGA -psl)
    Psl,
    /// SAM: a record per alignment, the target genome the reference
    Sam,
    /// CRAM: the same records, with the target genome as the reference
    Cram,
}

fn parse_align_format(s: &str) -> Result<AlignFormat, String> {
    match s {
        "psl" | "PSL" => return Ok(AlignFormat::Psl),
        "sam" | "SAM" => return Ok(AlignFormat::Sam),
        "cram" | "CRAM" => return Ok(AlignFormat::Cram),
        _ => {}
    }
    if let Some(rest) = s.strip_prefix("paf") {
        let (mut m, mut x, mut cs_s, mut cs_l) = (false, false, false, false);
        for ch in rest.chars() {
            match ch {
                'm' => m = true,
                'x' => x = true,
                's' => cs_s = true,
                'S' => cs_l = true,
                _ => {
                    return Err(format!(
                        "'{s}' is not an output format (expected paf, pafx, pafm, pafs, pafS, pafxs, psl, sam or cram)"
                    ));
                }
            }
        }
        if m && x {
            return Err(format!("'{s}': choose at most one of m and x for cg:Z:"));
        }
        if cs_s && cs_l {
            return Err(format!("'{s}': choose at most one of s and S for cs:Z:"));
        }
        let cg = if x {
            CigarTag::Eqx
        } else if m {
            CigarTag::M
        } else {
            CigarTag::None
        };
        let cs = if cs_s {
            CsTag::Short
        } else if cs_l {
            CsTag::Long
        } else {
            CsTag::None
        };
        return Ok(AlignFormat::Paf(cg, cs));
    }
    Err(format!(
        "'{s}' is not an output format (expected paf, pafx, pafm, pafs, pafS, pafxs, psl, sam or cram)"
    ))
}

fn parse_fastga_version(s: &str) -> Result<FastgaVersion, String> {
    match s {
        "1.5" | "1.5.2" => Ok(FastgaVersion::V1_5_2),
        "1.2" | "1.5.1" => Err(format!("'{s}': --fastga 1.2 and 1.5.1 are gone in mmat 0.3 (mmat 0.2.1 copies FastGA 1.2); mmat copies FastGA 1.5.2")),
        _ => Err(format!("'{s}' is not a supported FastGA version (expected 1.5.2)")),
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum CountsFormat {
    /// FastGA's -v lines
    Fastga,
    /// A header and one row, tab-separated
    Tsv,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum SearchFormat {
    /// BLAST tabular, as blastn -outfmt 6
    Blast,
    /// SAM, as blastn -outfmt '17 SQ SR'
    Sam,
    /// CRAM 3.1, with the genome as the reference
    Cram,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum PlaceFormat {
    /// A table, one line per query
    Tsv,
    /// SAM, one record per query
    Sam,
    /// CRAM 3.1, with the genome as the reference
    Cram,
}

#[derive(Args)]
struct Common {
    /// Output file [default: stdout]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
}

#[derive(Args)]
struct AlignArgs {
    /// The query genome (PAF's first columns)
    query: PathBuf,
    /// The target genome [default: the query, aligned with itself]
    target: Option<PathBuf>,
    /// Drop 40-mers seen this often or more in a genome, and seeds whose
    /// match is seen this often (FastGA -f)
    #[arg(short = 'f', long, default_value_t = 10, value_name = "N")]
    freq: u32,
    /// Chains of seeds must cover this many bases (FastGA -c)
    #[arg(short = 'c', long, default_value_t = 85, value_name = "BASES")]
    chain_min: u32,
    /// A seed this far past a chain starts a new one (FastGA -s)
    #[arg(short = 's', long, default_value_t = 1000, value_name = "BASES")]
    chain_break: u32,
    /// Minimum alignment length, at least 51: alignments of at least BASES
    /// (the mean of their query and target spans) are kept (FastGA -l, which
    /// keeps them from BASES - 50 on the query, as --fastga does)
    #[arg(short = 'l', long, default_value_t = 100, value_name = "BASES")]
    align_min: u32,
    /// Minimum alignment similarity in [0.55, 1.0): sets FastGA's wave
    /// scoring and keeps alignments with up to 1 - FRAC differences per
    /// base [default: 0.7] (FastGA -i, which keeps up to (1 - FRAC) + 0.05
    /// per query base, as --fastga does)
    #[arg(short = 'i', long, value_name = "FRAC")]
    identity: Option<f64>,
    /// Seed adaptamers from the target genome back to the query as well
    /// (FastGA -S; no effect on self-alignment)
    #[arg(short = 'S', long)]
    symmetric: bool,
    /// Soft-mask seeds in lower-case stretches of the input sequences
    /// (FastGA 1.5 -M); unioned with any --mask-query / --mask-target BED
    /// intervals
    #[arg(short = 'M', long)]
    soft_mask: bool,
    /// Soft-mask seeds in intervals of this BED (.bed or .bed.gz) file on
    /// the query genome (may be repeated; unioned)
    #[arg(long = "mask-query", visible_alias = "mask", value_name = "BED")]
    mask_query: Vec<PathBuf>,
    /// Soft-mask seeds in intervals of this BED (.bed or .bed.gz) file on
    /// the target genome (may be repeated; unioned)
    #[arg(long = "mask-target", value_name = "BED")]
    mask_target: Vec<PathBuf>,
    /// Copy this FastGA release exactly, bugs and all: 1.5.2 (or 1.5)
    /// [default: FastGA 1.5.2 with the bugs mmat knows of fixed]
    #[arg(long, value_name = "VER", value_parser = parse_fastga_version)]
    fastga: Option<FastgaVersion>,
    /// Hold this much of the index and seeds in memory (e.g. 2G), and write
    /// the rest to temp files; peak memory is about the genomes plus 1.5
    /// times this. The output is the same at any size; two big genomes with
    /// long chromosomes (a mammal's haplotypes) run faster with more, e.g.
    /// half a byte per base [default: a quarter of a byte per base of the
    /// genomes, at least 256M]
    #[arg(long, value_name = "SIZE", value_parser = parse_size)]
    memory: Option<u64>,
    /// Directory for the temp files [default: $TMPDIR] (FastGA -P)
    #[arg(short = 'P', long, value_name = "DIR")]
    temp_dir: Option<PathBuf>,
    /// Keep each genome's index in DIR, named after a hash of its bases, and
    /// read it from there in later runs rather than make it again (off by
    /// default). About 5 bytes a position: 7 GB for a 2 Gb mammal. Serves
    /// any masks and -f
    #[arg(long, value_name = "DIR")]
    index_dir: Option<PathBuf>,
    /// Output format: paf, pafx, pafm, pafs, pafS, pafxs or psl (FastGA
    /// -paf[mxsS]*, -psl), or sam or cram (see Output below)
    #[arg(short = 'F', long, default_value = "paf", value_name = "FORMAT", value_parser = parse_align_format)]
    format: AlignFormat,
    /// With -F sam: CIGARs of =, X, I and D rather than M, I and D
    /// (minimap2's --eqx)
    #[arg(long)]
    eqx: bool,
    /// With -F sam or cram: no bases in the records (SEQ '*')
    #[arg(long)]
    no_seq: bool,
    /// Print the counts of seeds, chains and alignments, and no alignments:
    /// FastGA's -v lines, or with --counts=tsv a table
    #[arg(
        long,
        value_enum,
        value_name = "FORMAT",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "fastga"
    )]
    counts: Option<CountsFormat>,
    /// Print FastGA's -v counts to stderr as well as the alignments
    #[arg(short = 'v', long)]
    verbose: bool,
    /// Keep the one-to-one (allelic) alignments only, as mmat net does: each
    /// base of either genome in at most one, chosen by chain score (with -F
    /// pafx, or a cs:Z: format, and two genomes)
    #[arg(long)]
    one_to_one: bool,
    #[command(flatten, next_help_heading = "With --one-to-one")]
    net: net::NetTuning,
    #[command(flatten)]
    common: Common,
}

/// A size in bytes, with an optional K, M or G (powers of 1,024).
fn parse_size(s: &str) -> Result<u64, String> {
    let t = s.trim();
    let (num, mult) = match t.char_indices().last() {
        Some((i, c)) if c.is_ascii_alphabetic() => (
            &t[..i],
            match c.to_ascii_uppercase() {
                'K' => 1u64 << 10,
                'M' => 1 << 20,
                'G' => 1 << 30,
                _ => return Err(format!("'{s}' is not a size (e.g. 512M, 4G)")),
            },
        ),
        _ => (t, 1),
    };
    let x: f64 = num.parse().map_err(|_| format!("'{s}' is not a size (e.g. 512M, 4G)"))?;
    if x.is_nan() || x <= 0.0 {
        return Err(format!("'{s}': the size must be more than 0"));
    }
    Ok((x * mult as f64) as u64)
}

#[derive(Args)]
struct SearchArgs {
    /// The sequences to look for
    queries: PathBuf,
    /// The genome to look in
    genome: PathBuf,
    /// blastn's task, for its seeds, scores and defaults: dc-megablast,
    /// megablast, blastn or blastn-short
    #[arg(long, default_value = "dc-megablast", value_parser = parse_task)]
    task: Task,
    /// Report hits with e-values up to this [default: 10; 1000 for
    /// blastn-short]
    #[arg(short, long)]
    evalue: Option<f64>,
    /// Report hits in at most this many genome sequences per query
    #[arg(long, default_value_t = 500)]
    max_target_seqs: usize,
    /// Seed in low-complexity stretches of the queries too (blastn -dust no)
    #[arg(long)]
    no_dust: bool,
    /// Search all queries as one of blastn's batches, joined end to end, so
    /// that a query's hits can depend on the queries next to it (blastn's
    /// output for a file it searches in one batch); by default each query is
    /// searched as if alone
    #[arg(long)]
    one_batch: bool,
    /// Search the queries in batches of at most this many letters (e.g. 1M;
    /// a longer query on its own), scanning the genome once per batch: the
    /// output is the same at any size, and less uses less memory [default:
    /// 2000000]
    #[arg(long, value_name = "SIZE", value_parser = parse_size)]
    batch_letters: Option<u64>,
    /// Output format (see Output below)
    #[arg(long, value_enum, default_value = "blast", value_name = "FORMAT")]
    format: SearchFormat,
    #[command(flatten)]
    use_index: UseIndex,
    #[command(flatten)]
    common: Common,
}

#[derive(Args)]
struct PlaceArgs {
    /// The sequences to place
    queries: PathBuf,
    /// The genome to place them in
    genome: PathBuf,
    /// blastn's task, for its seeds and scores: dc-megablast, megablast,
    /// blastn or blastn-short
    #[arg(long, default_value = "dc-megablast", value_parser = parse_task)]
    task: Task,
    /// Count only hits with e-values up to this
    #[arg(short, long, default_value_t = 1e-10)]
    evalue: f64,
    /// Seed in low-complexity stretches of the queries too (blastn -dust no)
    #[arg(long)]
    no_dust: bool,
    /// Redo this many of each query's best preliminary alignments (and a
    /// quarter as many of its best loci) with traceback: more is slower and
    /// closer to search's best hit
    #[arg(short = 'k', long, default_value_t = 64, value_name = "N")]
    candidates: usize,
    /// Output format (see Output below)
    #[arg(long, value_enum, default_value = "tsv", value_name = "FORMAT")]
    format: PlaceFormat,
    #[command(flatten)]
    use_index: UseIndex,
    #[command(flatten)]
    common: Common,
}

#[derive(Args)]
struct UseIndex {
    /// Use this index of the genome [default: GENOME.mmat, if there is one]
    #[arg(long, value_name = "FILE", conflicts_with = "no_index")]
    index: Option<PathBuf>,
    /// Read the genome, even if GENOME.mmat is there
    #[arg(long)]
    no_index: bool,
}

#[derive(Args)]
struct IndexArgs {
    /// The genome to index
    genome: PathBuf,
    /// The index file [default: GENOME.mmat]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
    /// The blastn task whose seeds to index (only dc-megablast so far; the
    /// other tasks search an index by scanning its genome)
    #[arg(long, default_value = "dc-megablast", value_parser = parse_task)]
    task: Task,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short, long, default_value_t = 0, hide_default_value = true)]
    threads: usize,
}

/// The output file, or stdout.
fn output(path: &Option<PathBuf>) -> anyhow::Result<BufWriter<Box<dyn Write>>> {
    let w: Box<dyn Write> = match path {
        Some(p) => Box::new(File::create(p).with_context(|| format!("cannot create {}", p.display()))?),
        None => Box::new(io::stdout().lock()),
    };
    Ok(BufWriter::with_capacity(1 << 20, w))
}

/// Reads the queries and the genome at the same time.
fn open_both(queries: &Path, genome: &Path) -> anyhow::Result<(Genome, Genome)> {
    std::thread::scope(|s| {
        let q = s.spawn(|| Genome::open(queries));
        let g = Genome::open(genome)?;
        let q = q.join().expect("reading the queries panicked")?;
        Ok((q, g))
    })
}

/// GENOME.mmat, where `mmat index GENOME` puts the index.
fn index_path(genome: &Path) -> PathBuf {
    let mut p = genome.as_os_str().to_owned();
    p.push(".mmat");
    p.into()
}

/// The genome to search: read, or an index of it.
enum Target {
    Genome(Genome),
    Index(Index),
}

impl Target {
    fn genome(&self) -> &Genome {
        match self {
            Target::Genome(g) => g,
            Target::Index(ix) => ix.genome(),
        }
    }

    /// [`search`], or the index's [`Index::search_all`].
    fn search(&self, queries: &Genome, opts: &SearchOptions, each: impl FnMut(usize, Vec<Hit>) -> mmat::Result<()>) -> mmat::Result<()> {
        match self {
            Target::Genome(g) => search(queries, g, opts, each),
            Target::Index(ix) => ix.search_all(queries, opts, each),
        }
    }

    /// [`place`], or the index's [`Index::place_all`].
    fn place(&self, queries: &Genome, opts: &SearchOptions, each: impl FnMut(usize, Placement) -> mmat::Result<()>) -> mmat::Result<()> {
        match self {
            Target::Genome(g) => place(queries, g, opts, each),
            Target::Index(ix) => ix.place_all(queries, opts, each),
        }
    }
}

/// Reads the queries, and at the same time the genome or its index: the
/// index given, else GENOME itself if it is an index (a .mmat file), else
/// GENOME.mmat if there is one. An index found or given for GENOME must
/// have been built from GENOME as it is now.
fn open_target(queries: &Path, genome: &Path, u: &UseIndex) -> anyhow::Result<(Genome, Target)> {
    let auto = index_path(genome);
    let found = match &u.index {
        _ if u.no_index => None,
        Some(ix) => Some((ix.clone(), true)),
        None if genome.extension().is_some_and(|e| e == "mmat") => Some((genome.to_path_buf(), false)),
        None if auto.is_file() => Some((auto, true)),
        None => None,
    };
    let Some((path, check)) = found else {
        let (q, g) = open_both(queries, genome)?;
        return Ok((q, Target::Genome(g)));
    };
    std::thread::scope(|s| {
        let q = s.spawn(|| Genome::open(queries));
        let ix = Index::open(&path)?;
        if check && !ix.built_from(genome)? {
            bail!(
                "{} was not built from {} as it is now: index it again (mmat index), or give --no-index",
                path.display(),
                genome.display()
            );
        }
        let q = q.join().expect("reading the queries panicked")?;
        Ok((q, Target::Index(ix)))
    })
}

fn run_index(a: IndexArgs) -> anyhow::Result<()> {
    let mut opts = IndexOptions::default();
    opts.task = a.task;
    opts.threads = a.threads;
    let out = match a.out {
        Some(o) => o,
        None if a.genome == Path::new("-") => bail!("give the index file (-o FILE) for a genome from stdin"),
        None => index_path(&a.genome),
    };
    Index::build_from_file(&a.genome, &opts)?.save(&out)?;
    Ok(())
}

/// A task from blastn's name for it.
fn parse_task(name: &str) -> Result<Task, mmat::Error> {
    name.parse()
}

/// The `@PG` line of SAM and CRAM output: mmat, its version and the
/// command line.
fn program() -> sam::Program {
    let cl: Vec<String> = std::env::args_os().map(|a| a.to_string_lossy().into_owned()).collect();
    sam::Program::new("mmat", env!("CARGO_PKG_VERSION"), cl.join(" "))
}

/// Refuses CRAM to a terminal, and CRAM from a build without it.
fn check_cram(out: &Option<PathBuf>) -> anyhow::Result<()> {
    if !cfg!(feature = "cram") {
        bail!("--format cram: this mmat was built without CRAM (cargo's cram feature)");
    }
    if out.is_none() && io::stdout().is_terminal() {
        bail!("--format cram writes a binary file: give -o FILE, or redirect the output");
    }
    Ok(())
}

#[cfg(feature = "cram")]
fn cram_writer<'a, W: Write>(out: W, genome: &'a Genome, threads: usize) -> anyhow::Result<sam::CramWriter<'a, W>> {
    Ok(sam::CramWriter::new(out, genome)?.program(program()).threads(threads))
}

fn run_search(a: SearchArgs) -> anyhow::Result<()> {
    let mut opts = SearchOptions::for_task(a.task);
    if let Some(e) = a.evalue {
        opts.evalue = e;
    }
    opts.max_target_seqs = a.max_target_seqs;
    opts.dust &= !a.no_dust;
    opts.one_batch = a.one_batch;
    if let Some(n) = a.batch_letters {
        opts.batch_letters = n;
    }
    opts.threads = a.common.threads;
    if a.format == SearchFormat::Cram {
        check_cram(&a.common.out)?;
    }
    let (queries, target) = open_target(&a.queries, &a.genome, &a.use_index)?;
    let genome = target.genome();
    let out = output(&a.common.out)?;
    match a.format {
        SearchFormat::Blast => {
            let mut w = blast::Writer::new(out);
            target.search(&queries, &opts, |_, hits| {
                for h in &hits {
                    w.write(h, &queries, genome)?;
                }
                Ok(())
            })?;
            w.flush()?;
        }
        SearchFormat::Sam => {
            // blastn's header lists the sequences hit, so the records are
            // held (past 64 MiB in a temp file in $TMPDIR) until the end
            let mut w = sam::Writer::new(out, genome).header(sam::Header::Blastn).program(program());
            target.search(&queries, &opts, |_, hits| {
                for h in &hits {
                    w.write_hit(h, &queries)?;
                }
                Ok(())
            })?;
            w.finish()?;
        }
        #[cfg(feature = "cram")]
        SearchFormat::Cram => {
            let mut w = cram_writer(out, genome, a.common.threads)?;
            target.search(&queries, &opts, |_, hits| {
                for h in &hits {
                    w.write_hit(h, &queries)?;
                }
                Ok(())
            })?;
            w.finish()?;
        }
        #[cfg(not(feature = "cram"))]
        SearchFormat::Cram => unreachable!("refused by check_cram"),
    }
    Ok(())
}


fn run_place(a: PlaceArgs) -> anyhow::Result<()> {
    let mut opts = SearchOptions::for_task(a.task);
    opts.evalue = a.evalue;
    opts.dust &= !a.no_dust;
    opts.threads = a.common.threads;
    opts.candidates = a.candidates;
    if a.format == PlaceFormat::Cram {
        check_cram(&a.common.out)?;
    }
    let (queries, target) = open_target(&a.queries, &a.genome, &a.use_index)?;
    let genome = target.genome();
    let out = output(&a.common.out)?;
    match a.format {
        PlaceFormat::Tsv => place_tsv(&queries, &target, &opts, out),
        PlaceFormat::Sam => {
            let mut w = sam::Writer::new(out, genome).program(program());
            target.place(&queries, &opts, |qi, pl| w.write_placement(qi, &pl, &queries))?;
            w.finish()?;
            Ok(())
        }
        #[cfg(feature = "cram")]
        PlaceFormat::Cram => {
            let mut w = cram_writer(out, genome, a.common.threads)?;
            target.place(&queries, &opts, |qi, pl| w.write_placement(qi, &pl, &queries))?;
            w.finish()?;
            Ok(())
        }
        #[cfg(not(feature = "cram"))]
        PlaceFormat::Cram => unreachable!("refused by check_cram"),
    }
}

/// place's table: a header, then a line per query.
fn place_tsv(queries: &Genome, target: &Target, opts: &SearchOptions, mut w: impl Write) -> anyhow::Result<()> {
    let genome = target.genome();
    writeln!(
        w,
        "#query\tqlen\tqstart\tqend\tstrand\ttarget\ttlen\ttstart\ttend\tpident\tlength\tevalue\tbits\thits\tnext_bits"
    )?;
    target.place(queries, opts, |qi, pl| {
        let name = queries.name(qi);
        let qlen = queries.seq_len(qi);
        let Some(best) = &pl.best else {
            writeln!(w, "{name}\t{qlen}\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t0\t*").map_err(mmat::Error::Write)?;
            return Ok(());
        };
        let a = &best.aln;
        let n = a.counts(queries, genome);
        let pident = n.matches as f64 / n.columns() as f64 * 100.0;
        let next = pl.next.as_ref().map_or("*".to_string(), |h| blast::bits(h.bits).trim().to_string());
        writeln!(
            w,
            "{name}\t{qlen}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{pident:.3}\t{}\t{}\t{}\t{}\t{next}",
            a.query.start,
            a.query.end,
            if a.reverse { '-' } else { '+' },
            genome.name(a.target.seq),
            genome.seq_len(a.target.seq),
            a.target.start,
            a.target.end,
            n.columns(),
            blast::evalue(best.evalue),
            blast::bits(best.bits).trim(),
            pl.places,
        )
        .map_err(mmat::Error::Write)?;
        Ok(())
    })?;
    w.flush()?;
    Ok(())
}

/// The counts as a header and one row (`--counts=tsv`); `*` for the
/// target's index when a genome is aligned with itself.
fn counts_tsv(n: &Counts) -> String {
    let index = |x: Option<&IndexCounts>| match x {
        Some(i) => format!("{}\t{}", i.kmers_kept, i.positions),
        None => "*\t*".to_string(),
    };
    let mut head = String::from("#");
    for side in ["query", "target"] {
        for f in ["kmers_kept", "positions"] {
            head += &format!("{side}_{f}\t");
        }
    }
    head += "seeds\tseed_length\tseed_positions\thits\talignments\tnon_redundant\tnon_redundant_bases";
    let s = &n.seeds;
    format!(
        "{head}\n{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        index(Some(&n.index_a)),
        index(n.index_b.as_ref()),
        s.seeds,
        s.length,
        s.positions,
        n.hits,
        n.alignments,
        n.non_redundant,
        n.non_redundant_bases
    )
}

fn run_align(a: AlignArgs) -> anyhow::Result<()> {
    if a.target.is_none() && !a.mask_target.is_empty() {
        bail!("--mask-target requires a target genome (for self-alignment use --mask-query / --mask)");
    }
    let mut opts = AlignOptions::default();
    opts.freq = a.freq;
    opts.chain_min = a.chain_min;
    opts.chain_break = a.chain_break;
    opts.align_min = a.align_min;
    opts.identity = a.identity;
    opts.symmetric = a.symmetric;
    opts.soft_mask = a.soft_mask;
    opts.mask_a = a.mask_query.clone();
    opts.mask_b = a.mask_target.clone();
    opts.fastga = a.fastga;
    opts.threads = a.common.threads;
    opts.memory = a.memory.unwrap_or(0);
    opts.temp_dir = a.temp_dir.clone();
    opts.index_dir = a.index_dir.clone();
    if let AlignFormat::Paf(cg, cs) = a.format {
        opts.cigar = cg;
        opts.cs = cs;
    }
    let sam_out = matches!(a.format, AlignFormat::Sam | AlignFormat::Cram) && a.counts.is_none();
    if a.eqx && a.format != AlignFormat::Sam {
        bail!("--eqx is for -F sam (CRAM keeps no = or X: its readers give M)");
    }
    if a.no_seq && !sam_out {
        bail!("--no-seq is for -F sam or cram");
    }
    if a.format == AlignFormat::Cram && a.counts.is_none() {
        check_cram(&a.common.out)?;
    }
    if a.one_to_one {
        if a.target.is_none() {
            bail!("--one-to-one needs two genomes (with itself, a genome has each alignment twice, mirrored)");
        }
        let path = matches!(a.format, AlignFormat::Paf(cg, cs) if cg == CigarTag::Eqx || cs != CsTag::None);
        if !path || a.counts.is_some() {
            bail!("--one-to-one needs each alignment's path: give -F pafx (or pafs, pafS, pafxs, ...)");
        }
    }
    let mut w = output(&a.common.out)?;
    let run = |q: &Genome, t: Option<&Genome>, w: &mut dyn Write| -> anyhow::Result<()> {
        match a.counts {
            Some(f) => {
                let n = mmat::align::counts(q, t, &opts)?;
                index_files(&n);
                let text = match f {
                    CountsFormat::Fastga => n.fastga_report(&opts),
                    CountsFormat::Tsv => counts_tsv(&n),
                };
                w.write_all(text.as_bytes())?;
            }
            None => {
                let tg = t.unwrap_or(q);
                let n = match a.format {
                    AlignFormat::Psl => mmat::align::align_psl(q, t, &opts, w)?,
                    AlignFormat::Sam => {
                        let mut sw = sam::Writer::new(&mut *w, tg).program(program()).eqx(a.eqx).seq(!a.no_seq);
                        let n = mmat::align::align_sam(q, t, &opts, &mut sw)?;
                        sw.finish()?;
                        n
                    }
                    #[cfg(feature = "cram")]
                    AlignFormat::Cram => {
                        let mut cw = cram_writer(&mut *w, tg, a.common.threads)?.seq(!a.no_seq);
                        let n = mmat::align::align_cram(q, t, &opts, &mut cw)?;
                        cw.finish()?;
                        n
                    }
                    #[cfg(not(feature = "cram"))]
                    AlignFormat::Cram => unreachable!("refused by check_cram"),
                    _ if a.one_to_one => {
                        let mut buf = Vec::new();
                        let n = mmat::align::align(q, t, &opts, &mut buf)?;
                        let what = "the alignments";
                        let text = String::from_utf8(buf).context("the alignments are not text")?;
                        let (recs, _) = net::records(text.lines().map(|l| Ok(l.to_string())), what)?;
                        drop(text);
                        let netted = net::net_records(&recs, &a.net.options(), what)?;
                        net::write_net(&recs, &netted, false, w)?;
                        if a.verbose {
                            net::summary(&netted, recs.len());
                        }
                        n
                    }
                    _ => mmat::align::align(q, t, &opts, w)?,
                };
                if a.verbose {
                    eprint!("{}", n.fastga_report(&opts));
                }
                index_files(&n);
            }
        }
        Ok(())
    };
    match &a.target {
        Some(target) => {
            let (qg, tg) = open_both(&a.query, target)?;
            run(&qg, Some(&tg), &mut w)?;
        }
        None => run(&Genome::open(&a.query)?, None, &mut w)?,
    }
    w.flush()?;
    Ok(())
}

/// One line on stderr for each saved index a run read or wrote
/// (`--index-dir`), after any `-v` counts.
fn index_files(n: &mmat::align::Counts) {
    for f in &n.index_files {
        let whose = if f.genome == 0 { "query" } else { "target" };
        let (did, to) = if f.read { ("read", "from") } else { ("saved", "to") };
        eprintln!("mmat: {did} the {whose}'s index {to} {} ({:.2} GB)", f.path.display(), f.bytes as f64 / 1e9);
    }
}

fn run(cli: Cli) -> anyhow::Result<()> {
    match cli.cmd {
        Cmd::Align(a) => run_align(a),
        Cmd::Search(a) => run_search(a),
        Cmd::Place(a) => run_place(a),
        Cmd::Index(a) => run_index(a),
        Cmd::Net(a) => net::run(a, output),
        Cmd::Compat(CompatCmd::Fastga(a)) => compat::fastga(&a.args),
    }
}

/// A write to a closed pipe (`mmat search ... | head`): not an error.
fn broken_pipe(e: &anyhow::Error) -> bool {
    e.chain().any(|c| c.downcast_ref::<io::Error>().is_some_and(|io| io.kind() == io::ErrorKind::BrokenPipe))
}

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) if broken_pipe(&e) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("mmat: {}", message(&e));
            ExitCode::FAILURE
        }
    }
}

/// An error and its causes, each cause only if the message so far doesn't
/// already say it (mmat's own errors include their causes).
fn message(e: &anyhow::Error) -> String {
    let mut msg = e.to_string();
    for c in e.chain().skip(1) {
        let s = c.to_string();
        if !msg.contains(&s) {
            msg = format!("{msg}: {s}");
        }
    }
    msg
}
