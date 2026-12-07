//! `mmat`: the command-line tool.

// the argument structs are filled in as each command is written
#![allow(dead_code)]

mod help;

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use anyhow::{Context, bail};
use clap::{Args, Parser, Subcommand, ValueEnum};
use mmat::align::AlignOptions;
use mmat::search::{SearchOptions, Task, place, search};
use mmat::{Genome, blast};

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
    /// Align two genomes, or one with itself, as FastGA does (PAF)
    #[command(after_help = help::ALIGN_AFTER)]
    Align(AlignArgs),
    /// Search a genome for sequences, as blastn does (BLAST tabular)
    #[command(after_help = help::SEARCH_AFTER)]
    Search(SearchArgs),
    /// Place each sequence in a genome: its best hit, and how sure it is
    #[command(after_help = help::PLACE_AFTER)]
    Place(PlaceArgs),
    /// Save a genome's search seeds for reuse
    #[command(after_help = help::INDEX_AFTER)]
    Index(IndexArgs),
    /// Run a FastGA command line unchanged
    #[command(after_help = help::COMPAT_AFTER)]
    Compat(CompatArgs),
}

#[derive(Clone, Copy, ValueEnum)]
enum CigarArg {
    /// = and X (FastGA -pafx)
    Eqx,
    /// M (FastGA -pafm)
    M,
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
    /// Add each alignment's path as a cg:Z: tag
    #[arg(long, value_enum)]
    cigar: Option<CigarArg>,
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
    /// Hold this much of the index and seeds in memory (e.g. 2G), and write
    /// the rest to temp files; peak memory is about the genomes plus 1.5
    /// times this [default: a quarter of a byte per base of the genomes, at
    /// least 256M]
    #[arg(long, value_name = "SIZE", value_parser = parse_size)]
    memory: Option<u64>,
    /// Directory for the temp files [default: $TMPDIR] (FastGA -P)
    #[arg(short = 'P', long, value_name = "DIR")]
    temp_dir: Option<PathBuf>,
    /// Print FastGA's -v counts of seeds, chains and alignments, and no
    /// alignments
    #[arg(long)]
    counts: bool,
    /// Print FastGA's -v counts to stderr as well as the alignments
    #[arg(short = 'v', long)]
    verbose: bool,
    /// For testing: write a line per hit and per local alignment to FILE,
    /// as bench/fastga_calls.sh's instrumented FastGA does
    #[arg(long, value_name = "FILE", hide = true)]
    calls: Option<PathBuf>,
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
    /// blastn's task: its seeds and scores
    #[arg(long, default_value = "dc-megablast")]
    task: String,
    /// Report hits with e-values up to this
    #[arg(short, long, default_value_t = 10.0)]
    evalue: f64,
    /// Report hits in at most this many genome sequences per query
    #[arg(long, default_value_t = 500)]
    max_target_seqs: usize,
    /// Seed in low-complexity stretches of the queries too (blastn -dust no)
    #[arg(long)]
    no_dust: bool,
    #[command(flatten)]
    common: Common,
}

#[derive(Args)]
struct PlaceArgs {
    /// The sequences to place
    queries: PathBuf,
    /// The genome to place them in
    genome: PathBuf,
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
    #[command(flatten)]
    common: Common,
}

#[derive(Args)]
struct IndexArgs {
    /// The genome
    genome: PathBuf,
    /// Index file [default: GENOME.mmat]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
}

#[derive(Args)]
struct CompatArgs {
    /// The program whose command line follows: FastGA
    program: String,
    /// Its arguments, unchanged
    #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
    args: Vec<String>,
}

fn not_yet(what: &str, stage: &str) -> anyhow::Result<()> {
    anyhow::bail!("'mmat {what}' is not written yet: it comes in {stage} (see PLAN.md)")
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

fn task(name: &str) -> anyhow::Result<Task> {
    match name {
        "dc-megablast" => Ok(Task::DcMegablast),
        "megablast" | "blastn" | "blastn-short" => bail!("--task {name} is not written yet: only dc-megablast"),
        _ => bail!("--task {name}: blastn's tasks are dc-megablast (the default), megablast, blastn, blastn-short"),
    }
}

fn run_search(a: SearchArgs) -> anyhow::Result<()> {
    let opts = SearchOptions {
        task: task(&a.task)?,
        evalue: a.evalue,
        max_target_seqs: a.max_target_seqs,
        dust: !a.no_dust,
        threads: a.common.threads,
        ..Default::default()
    };
    let (queries, genome) = open_both(&a.queries, &a.genome)?;
    let mut w = blast::Writer::new(output(&a.common.out)?);
    search(&queries, &genome, &opts, |_, hits| {
        for h in &hits {
            w.write(h, &queries, &genome)?;
        }
        Ok(())
    })?;
    w.flush()?;
    Ok(())
}


fn run_place(a: PlaceArgs) -> anyhow::Result<()> {
    let opts = SearchOptions {
        evalue: a.evalue,
        dust: !a.no_dust,
        threads: a.common.threads,
        candidates: a.candidates,
        ..Default::default()
    };
    let (queries, genome) = open_both(&a.queries, &a.genome)?;
    let mut w = output(&a.common.out)?;
    writeln!(
        w,
        "#query\tqlen\tqstart\tqend\tstrand\ttarget\ttlen\ttstart\ttend\tpident\tlength\tevalue\tbits\thits\tnext_bits"
    )?;
    place(&queries, &genome, &opts, |qi, pl| {
        let name = queries.name(qi);
        let qlen = queries.seq_len(qi);
        let Some(best) = &pl.best else {
            writeln!(w, "{name}\t{qlen}\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t0\t*").map_err(mmat::Error::Write)?;
            return Ok(());
        };
        let a = &best.aln;
        let n = a.counts(&queries, &genome);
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

fn run_align(a: AlignArgs) -> anyhow::Result<()> {
    if a.cigar.is_some() {
        return not_yet("align --cigar", "a later stage (FastGA's -pafx and -pafm)");
    }
    let opts = AlignOptions {
        freq: a.freq,
        chain_min: a.chain_min,
        chain_break: a.chain_break,
        threads: a.common.threads,
        memory: a.memory.unwrap_or(0),
        temp_dir: a.temp_dir.clone(),
        calls: a.calls.clone(),
    };
    let mut w = output(&a.common.out)?;
    let run = |q: &Genome, t: Option<&Genome>, w: &mut dyn Write| -> anyhow::Result<()> {
        if a.counts {
            let n = mmat::align::counts(q, t, &opts)?;
            w.write_all(n.fastga_report(&opts).as_bytes())?;
        } else {
            let n = mmat::align::align(q, t, &opts, w)?;
            if a.verbose {
                eprint!("{}", n.fastga_report(&opts));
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

fn run(cli: Cli) -> anyhow::Result<()> {
    match cli.cmd {
        Cmd::Align(a) => run_align(a),
        Cmd::Search(a) => run_search(a),
        Cmd::Place(a) => run_place(a),
        Cmd::Index(_) => not_yet("index", "stage 5"),
        Cmd::Compat(_) => not_yet("compat", "stage 3"),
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
