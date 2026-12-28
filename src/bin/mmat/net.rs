//! `mmat net`, and `mmat align --one-to-one`: the one-to-one net of the
//! alignments of two genomes, from PAF.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, bail};
use clap::Args;
use mmat::net::{self, Fate, Net, NetOptions, PaftoolsOptions};
use mmat::paf::Record;

/// How the net chooses: shared by `mmat net` and `mmat align --one-to-one`.
#[derive(Args, Clone)]
pub struct NetTuning {
    /// Join alignments into one chain across gaps of up to BASES, on the
    /// query or the target
    #[arg(long, default_value_t = 100_000, value_name = "BASES")]
    pub max_gap: u64,
    /// Drop chains scoring less than N, and chains whose stretches left
    /// once better chains are kept score less (1 a match, -1 a mismatch,
    /// less what gaps cost)
    #[arg(long, default_value_t = 1_000, value_name = "N", allow_negative_numbers = true)]
    pub min_score: i64,
    /// Drop stretches of a cut alignment with fewer than BASES on the query
    /// or the target
    #[arg(long, default_value_t = 100, value_name = "BASES")]
    pub min_len: u64,
    /// Keep a chain inside a better chain's span that is not syntenic with
    /// it only if it scores N or more (0 keeps them all)
    #[arg(long, default_value_t = 20_000, value_name = "N")]
    pub min_nonsyntenic: i64,
}

impl NetTuning {
    pub fn options(&self) -> NetOptions {
        let mut o = NetOptions::default();
        o.max_gap = self.max_gap;
        o.min_score = self.min_score;
        o.min_len = self.min_len;
        o.min_nonsyntenic = self.min_nonsyntenic;
        o
    }
}

#[derive(Args)]
pub struct NetArgs {
    /// PAF of a query genome's alignments with a target genome ('-' for
    /// stdin; plain or gzip), with each alignment's path as a cg:Z: of =
    /// and X or a cs:Z: (not needed with --paftools)
    pub paf: PathBuf,
    #[command(flatten)]
    pub tuning: NetTuning,
    /// Write the records dropped as well, tagged nt:A:D
    #[arg(long)]
    pub all: bool,
    /// Write the query's bases kept (each in one alignment) to FILE as BED
    #[arg(long, value_name = "FILE")]
    pub query_bed: Option<PathBuf>,
    /// Write the target's bases kept (each in one alignment) to FILE as BED
    /// (with --paftools: paftools.js call's R lines)
    #[arg(long, value_name = "FILE")]
    pub target_bed: Option<PathBuf>,
    /// paftools.js call's rule instead of the net: keep the records it calls
    /// variants from, and find the target's bases covered by exactly one
    /// alignment as it does (see below)
    #[arg(long)]
    pub paftools: bool,
    /// With --paftools: leave out alignments of fewer columns than BASES
    /// (paftools.js call -l)
    #[arg(short = 'l', long, default_value_t = 10_000, value_name = "BASES", requires = "paftools")]
    pub min_cov_len: u64,
    /// With --paftools: count bases covered once, and keep records, only
    /// where the alignment has BASES columns or more (paftools.js call -L)
    #[arg(short = 'L', long, default_value_t = 50_000, value_name = "BASES", requires = "paftools")]
    pub min_var_len: u64,
    /// With --paftools: leave out alignments of a lower mapping quality
    /// (paftools.js call -q)
    #[arg(short = 'q', long, default_value_t = 5, value_name = "N", requires = "paftools")]
    pub min_mapq: u8,
    /// Print what was kept on stderr
    #[arg(short, long)]
    pub verbose: bool,
    /// Output file [default: stdout]
    #[arg(short, long, value_name = "FILE")]
    pub out: Option<PathBuf>,
}

/// Reads a PAF file, plain or gzip, or stdin for `-`: its records, less
/// blank lines, `#` lines and unmapped records (target `*`), and the
/// number of those unmapped.
pub fn read_paf(path: &Path) -> anyhow::Result<(Vec<Record>, u64)> {
    let what = if path == Path::new("-") { "stdin".to_string() } else { path.display().to_string() };
    let raw: Box<dyn io::Read> = if path == Path::new("-") {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(path).with_context(|| format!("cannot open {what}"))?)
    };
    let mut peek = BufReader::with_capacity(1 << 20, raw);
    let gz = {
        let b = peek.fill_buf().with_context(|| format!("reading {what}"))?;
        b.len() >= 2 && b[0] == 0x1f && b[1] == 0x8b
    };
    let reader: Box<dyn BufRead> =
        if gz { Box::new(BufReader::with_capacity(1 << 20, flate2::bufread::MultiGzDecoder::new(peek))) } else { Box::new(peek) };
    records(reader.lines().map(|l| l.with_context(|| format!("reading {what}"))), &what)
}

/// The records of PAF lines (see [`read_paf`]); `what` names them in
/// errors.
pub fn records(lines: impl Iterator<Item = anyhow::Result<String>>, what: &str) -> anyhow::Result<(Vec<Record>, u64)> {
    let (mut recs, mut unmapped) = (Vec::new(), 0u64);
    for (i, line) in lines.enumerate() {
        let line = line?;
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line.split('\t').nth(5) == Some("*") {
            unmapped += 1;
            continue;
        }
        recs.push(line.parse::<Record>().with_context(|| format!("{what} line {}", i + 1))?);
    }
    Ok((recs, unmapped))
}

/// Sequence names, numbered as first seen, with their lengths.
#[derive(Default)]
pub struct Names {
    index: HashMap<String, usize>,
    pub names: Vec<(String, u64)>,
}

impl Names {
    fn number(&mut self, name: &str, len: u64) -> anyhow::Result<usize> {
        if let Some(&i) = self.index.get(name) {
            if self.names[i].1 != len {
                bail!("sequence {name} has length {} on one line and {len} on another", self.names[i].1);
            }
            return Ok(i);
        }
        self.index.insert(name.to_string(), self.names.len());
        self.names.push((name.to_string(), len));
        Ok(self.names.len() - 1)
    }

    fn bases(&self) -> u64 {
        self.names.iter().map(|(_, l)| l).sum()
    }
}

/// The net of records, with the query's and target's names.
pub struct Netted {
    pub net: Net,
    pub query: Names,
    pub target: Names,
}

/// The one-to-one net of `recs`.
pub fn net_records(recs: &[Record], opts: &NetOptions, what: &str) -> anyhow::Result<Netted> {
    let (mut query, mut target) = (Names::default(), Names::default());
    let mut alns = Vec::with_capacity(recs.len());
    for (i, r) in recs.iter().enumerate() {
        let at = || format!("{what}, record {}", i + 1);
        let q = query.number(&r.query, r.query_len).with_context(at)?;
        let t = target.number(&r.target, r.target_len).with_context(at)?;
        alns.push(r.alignment(q, t).with_context(at)?);
    }
    let net = net::net(&alns, opts)?;
    Ok(Netted { net, query, target })
}

/// `r` less any net tags of an earlier run, with `nt:A:KIND` and, for a
/// chain, `nc:i:` (its rank, from 1) and `ns:i:` (its score).
fn tagged(mut r: Record, kind: char, chain: Option<(usize, i64)>) -> Record {
    r.tags.retain(|t| !(t.starts_with("nt:A:") || t.starts_with("nc:i:") || t.starts_with("ns:i:")));
    r.tags.push(format!("nt:A:{kind}"));
    if let Some((c, s)) = chain {
        r.tags.push(format!("nc:i:{}", c + 1));
        r.tags.push(format!("ns:i:{s}"));
    }
    r
}

/// Writes what the net keeps of `recs`, in their order, the pieces of a
/// cut one along its path; with `all`, the records it drops as well.
pub fn write_net(recs: &[Record], n: &Netted, all: bool, out: &mut dyn Write) -> anyhow::Result<()> {
    let net = &n.net;
    let mut k = 0;
    for (i, r) in recs.iter().enumerate() {
        let c = net.chain_of[i];
        let chain = Some((c, net.chains[c].score));
        let start = k;
        while k < net.kept.len() && net.kept[k].source == i {
            let p = &net.kept[k];
            let rec = net::piece_record(r, p)?;
            writeln!(out, "{}", tagged(rec, if p.whole { 'K' } else { 'P' }, chain))?;
            k += 1;
        }
        if all && k == start {
            writeln!(out, "{}", tagged(r.clone(), 'D', chain))?;
        }
    }
    Ok(())
}

fn write_bed(path: &Path, rows: impl Iterator<Item = (String, u64, u64)>) -> anyhow::Result<()> {
    let f = File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
    let mut w = io::BufWriter::new(f);
    for (name, s, e) in rows {
        writeln!(w, "{name}\t{s}\t{e}")?;
    }
    w.flush().with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}

fn pct(x: u64, of: u64) -> f64 {
    if of == 0 { 0.0 } else { 100.0 * x as f64 / of as f64 }
}

/// A summary of a net on stderr.
pub fn summary(n: &Netted, records: usize) {
    let net = &n.net;
    let whole = net.kept.iter().filter(|p| p.whole).count();
    let mut cut: Vec<usize> = net.kept.iter().filter(|p| !p.whole).map(|p| p.source).collect();
    cut.dedup();
    let fates = |f: Fate| net.chains.iter().filter(|c| c.fate == f).count();
    let kept = fates(Fate::Kept);
    let once = |s: &[mmat::Span]| s.iter().map(|x| x.len()).sum::<u64>();
    let (q, t) = (once(&net.query_once), once(&net.target_once));
    eprintln!(
        "mmat net: {records} alignments in {} chains; kept {whole} whole and {} in {} pieces, from {kept} chains; dropped {}",
        net.chains.len(),
        cut.len(),
        net.kept.len() - whole,
        records - whole - cut.len()
    );
    eprintln!(
        "mmat net: chains dropped: {} scoring under --min-score, {} covered by better ones, {} inside a better one's span and not syntenic with it",
        fates(Fate::LowScore),
        fates(Fate::Covered),
        fates(Fate::Nonsyntenic)
    );
    eprintln!(
        "mmat net: bases in one kept alignment: query {q} ({:.2}% of its sequences with alignments), target {t} ({:.2}%)",
        pct(q, n.query.bases()),
        pct(t, n.target.bases())
    );
}

pub fn run(a: NetArgs, output: impl FnOnce(&Option<PathBuf>) -> anyhow::Result<io::BufWriter<Box<dyn Write>>>) -> anyhow::Result<()> {
    if a.paftools && a.query_bed.is_some() {
        bail!("--paftools counts the target's bases only (as paftools.js call): give --target-bed, not --query-bed");
    }
    let what = if a.paf == Path::new("-") { "stdin".to_string() } else { a.paf.display().to_string() };
    let (recs, unmapped) = read_paf(&a.paf)?;
    let mut w = output(&a.out)?;
    if a.paftools {
        let mut o = PaftoolsOptions::default();
        o.min_cov_len = a.min_cov_len;
        o.min_var_len = a.min_var_len;
        o.min_mapq = a.min_mapq;
        let p = net::paftools(&recs, &o);
        let mut k = 0;
        for (i, r) in recs.iter().enumerate() {
            if k < p.kept.len() && p.kept[k] == i {
                writeln!(w, "{}", tagged(r.clone(), 'K', None))?;
                k += 1;
            } else if a.all {
                writeln!(w, "{}", tagged(r.clone(), 'D', None))?;
            }
        }
        w.flush()?;
        if let Some(b) = &a.target_bed {
            write_bed(b, p.once.iter().cloned())?;
        }
        if a.verbose {
            eprintln!(
                "mmat net --paftools: {} of {} records called from ({unmapped} unmapped left out); {} target bases covered by exactly one alignment",
                p.kept.len(),
                recs.len(),
                p.bases()
            );
        }
        return Ok(());
    }
    let n = net_records(&recs, &a.tuning.options(), &what)?;
    write_net(&recs, &n, a.all, &mut w)?;
    w.flush()?;
    let rows = |spans: &[mmat::Span], names: &Names| -> Vec<(String, u64, u64)> {
        spans.iter().map(|s| (names.names[s.seq].0.clone(), s.start, s.end)).collect()
    };
    if let Some(b) = &a.query_bed {
        write_bed(b, rows(&n.net.query_once, &n.query).into_iter())?;
    }
    if let Some(b) = &a.target_bed {
        write_bed(b, rows(&n.net.target_once, &n.target).into_iter())?;
    }
    if a.verbose {
        summary(&n, recs.len());
    }
    Ok(())
}
