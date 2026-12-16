//! `mmat compat FastGA ARGS...`: a FastGA 1.5.2 command line, run as
//! `mmat align` (FastGA's bugs fixed, or a release copied exactly with
//! `--fastga=1.5.2`): FastGA's options, defaults (8 threads, temp files in
//! `$TMPDIR` or `.`), `-M` and `#` soft masks (with standard `.bed` files
//! after `#` as an extension in place of FastGA's `.1ano`; `#` or `#ROOT`,
//! the genome's own root, for its lower-case stretches), `-L:<logfile>`,
//! `-paf[mxsS]*` / `-psl`, the names it finds its genomes by, and its output
//! on stdout, sorted the same; messages start `mmat:` rather than `FastGA:`.
//! What mmat does not do (FastGA's own `.1aln`, `.1gdb`, `.gix` and `.1ano`
//! files, `-k`, and `-l` at or below 50 where FastGA fails) is refused in
//! one line.
//!
//! Two deliberate differences, both where FastGA 1.5 drops masks it was
//! given: on FASTA input FastGA builds its indexes without masks, so its `-M`
//! and `#` change nothing there (FastGA.c:4771, 4815: GIXmake's `#` arguments
//! go to the shell unquoted), while mmat masks as FastGA does through indexes
//! made with `GIXmake -T1 '#MASK'`; and mmat's masks are FastGA's as meant,
//! not as two of its bugs make them (see `bench/fastga15_paf.sh`).

use std::fs::OpenOptions;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::bail;
use mmat::Genome;
use mmat::align::{AlignOptions, FastgaVersion, align, align_psl};
use mmat::paf::{CigarTag, CsTag};

/// FastGA's output formats.
#[derive(Clone, Copy, PartialEq, Eq)]
enum OutType {
    Paf,
    Psl,
}

/// C's `strtol` on `s`: the number its longest prefix of white space, a
/// sign and digits reads as, saturating, and the rest.
fn strtol(s: &str) -> (Option<i64>, &str) {
    let t = s.trim_start_matches([' ', '\t', '\n', '\r', '\x0b', '\x0c']);
    let b = t.as_bytes();
    let sign = usize::from(matches!(b.first(), Some(b'+' | b'-')));
    let digits = b[sign..].iter().take_while(|c| c.is_ascii_digit()).count();
    if digits == 0 {
        return (None, s);
    }
    let v = t[..sign + digits].parse::<i64>().unwrap_or(if b[0] == b'-' { i64::MIN } else { i64::MAX });
    (Some(v), &t[sign + digits..])
}

/// FastGA's `ARG_NON_NEGATIVE` on option `arg` (`-f4`): its integer, with
/// FastGA's messages (FastGA reads it into an int).
fn non_negative(arg: &str, what: &str) -> anyhow::Result<u32> {
    let (letter, val) = (arg.chars().nth(1).unwrap_or('?'), arg.get(2..).unwrap_or(""));
    let v = match strtol(val) {
        (Some(v), "") => v as i32,
        _ => bail!("-{letter} '{val}' argument is not an integer"),
    };
    if v < 0 {
        bail!("{what} must be non-negative ({v})");
    }
    Ok(v as u32)
}

/// FastGA's `ARG_REAL` on option `arg` (`-i.8`).
fn real(arg: &str) -> anyhow::Result<f64> {
    let (letter, val) = (arg.chars().nth(1).unwrap_or('?'), arg.get(2..).unwrap_or(""));
    match val.trim_start_matches([' ', '\t', '\n', '\r', '\x0b', '\x0c']).parse::<f64>() {
        Ok(v) if !val.is_empty() => Ok(v),
        _ => bail!("-{letter} '{val}' argument is not a real number"),
    }
}

/// A genome named as FastGA finds it (`Get_GDB_Paths`, FastGA.c:3780-3850):
/// `name` itself, or with the first of FastGA's extensions that is there
/// (a genome database before a FASTA); then, beside it, an index (`.gix`)
/// or genome database of the same root, which FastGA would align instead.
/// mmat reads FASTA alone, so finding one of FastGA's own files is an error.
fn source(name: &str) -> anyhow::Result<PathBuf> {
    let there = |s: &str| Path::new(s).exists();
    let gix = "FastGA's .gix indexes are not read by mmat: give the FASTA";
    if name.ends_with(".gix") || there(&format!("{name}.gix")) {
        bail!("{name}: {gix}");
    }
    let file = name.rsplit('/').next().unwrap_or(name);
    const SUFFIXES: [&str; 10] = [".1gdb", ".gdb", ".fasta.gz", ".fna.gz", ".fa.gz", ".gz", ".fasta", ".fna", ".fa", ""];
    let Some(suffix) = SUFFIXES.iter().find(|s| there(&format!("{name}{s}"))) else {
        bail!("Could not find {file} or a fasta or 1-code extension there of");
    };
    let path = format!("{name}{suffix}");
    // the root: the name less its extension
    let fasta = [".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"];
    let root = match *suffix {
        ".1gdb" | ".gdb" => bail!("{path}: FastGA's genome databases (.1gdb) are not read by mmat: give the FASTA"),
        ".gz" => match [".fasta", ".fna", ".fa"].iter().find(|e| name.ends_with(*e)) {
            Some(e) => &name[..name.len() - e.len()],
            None => bail!("Could not find valid extension of {file}"),
        },
        "" => {
            if name.ends_with(".1gdb") || name.ends_with(".gdb") {
                bail!("{name}: FastGA's genome databases (.1gdb) are not read by mmat: give the FASTA");
            }
            match fasta.iter().find(|e| name.ends_with(*e)) {
                Some(e) => &name[..name.len() - e.len()],
                None => bail!(
                    "{name}: FastGA takes FASTA named .fa, .fna or .fasta (gzipped or not), or 1-code sequence files, which mmat does not read"
                ),
            }
        }
        _ => name,
    };
    for ext in [".gix", ".1gdb", ".gdb"] {
        let f = format!("{root}{ext}");
        if there(&f) {
            bail!("{f} is there, which FastGA would align rather than {path}; mmat reads only FASTA (move {f} away)");
        }
    }
    Ok(PathBuf::from(path))
}

/// Whether `#<mask>` names the root of `source`, the genome it follows (`a` or
/// `dir/a` after `dir/a.fa.gz`): in FastGA that is `a.1ano`, the mask FAtoGDB
/// makes of the FASTA's lower-case stretches, so it means what a bare `#` does.
fn names_root(mask: &str, source: &str) -> bool {
    const EXTS: [&str; 7] = [".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa", ".gz"];
    let root = EXTS.iter().find_map(|e| source.strip_suffix(e)).unwrap_or(source);
    mask == root || Some(mask) == root.rsplit('/').next()
}

/// Resolves a `#<mask>` argument to a standard `.bed` (or `.bed.gz`) file,
/// refusing FastGA's `.1ano` / `.ano` files in one line.
fn mask_source(name: &str) -> anyhow::Result<PathBuf> {
    if name.ends_with(".1ano") || name.ends_with(".ano") {
        bail!("#{name}: FastGA's .1ano mask files are not read by mmat: give a .bed file");
    }
    let there = |s: &str| Path::new(s).exists();
    for suffix in ["", ".bed", ".bed.gz", ".bed.bgz"] {
        let candidate = format!("{name}{suffix}");
        if Path::new(&candidate).is_file() {
            return Ok(PathBuf::from(candidate));
        }
    }
    if there(&format!("{name}.1ano")) || there(&format!("{name}.ano")) {
        bail!("#{name}: FastGA's .1ano mask files are not read by mmat: give a .bed file");
    }
    bail!("Cannot find/open BED mask file {name}");
}

/// Runs `mmat compat FastGA ARGS...`.
pub fn fastga(args: &[String]) -> anyhow::Result<()> {
    let mut opts = AlignOptions::default();
    opts.threads = 8;
    opts.temp_dir = Some(std::env::var_os("TMPDIR").map_or_else(|| PathBuf::from("."), PathBuf::from));
    let mut out_type = OutType::Paf;
    let (mut paf_m, mut paf_x, mut paf_s, mut paf_l) = (false, false, false, false);
    let mut log_path: Option<&str> = None;
    let mut flags = Vec::new();
    let mut sources = Vec::new();
    let mut has_hash_mask = false;
    for a in args {
        if let Some(v) = a.strip_prefix("--fastga=") {
            opts.fastga = Some(match v {
                "1.5" | "1.5.2" => FastgaVersion::V1_5_2,
                "1.2" | "1.5.1" => bail!("--fastga={v}: --fastga 1.2 and 1.5.1 are gone in mmat 0.3 (mmat 0.2.1 copies FastGA 1.2); mmat copies FastGA 1.5.2"),
                _ => bail!("--fastga={v}: unknown FastGA version (expected 1.5.2)"),
            });
            continue;
        }
        if let Some(m) = a.strip_prefix('#') {
            if sources.is_empty() {
                bail!("{a}: mask argument must follow a genome source");
            }
            has_hash_mask = true;
            let side = sources.len() - 1;
            if m.is_empty() || names_root(m, sources[side]) {
                opts.implicit_mask[side] = true;
            } else {
                let p = mask_source(m)?;
                if side == 0 {
                    opts.mask_a.push(p);
                } else {
                    opts.mask_b.push(p);
                }
            }
            continue;
        }
        if !a.starts_with('-') {
            sources.push(a.as_str());
            if sources.len() > 2 {
                break;
            }
            continue;
        }
        let rest = a.get(2..).unwrap_or("");
        match a.as_bytes().get(1) {
            Some(b'1') if a.starts_with("-1:") => {
                bail!("{a}: FastGA's .1aln output is not written by mmat (-paf[mxsS]* and -psl are)")
            }
            Some(b'1') => bail!("Do not recognize option {a}"),
            Some(b'c') => opts.chain_min = non_negative(a, "minimum seed cover")?,
            Some(b'f') => opts.freq = non_negative(a, "maximum seed frequency")?,
            Some(b'i') => {
                let x = real(a)?;
                if !(0.55..1.).contains(&x) {
                    bail!("'-i' minimum alignment similarity must be in [0.55,1.0)");
                }
                opts.identity = Some(x);
            }
            Some(b'l') => opts.align_min = non_negative(a, "minimum alignment length")?,
            Some(b'p') if a.get(1..4) == Some("paf") => {
                // FastGA ORs the letters of every -paf argument (OUT_OPT |=, FastGA.c:4511-4530),
                // so -pafx -pafs is -pafxs and -pafm -pafx is refused below
                out_type = OutType::Paf;
                for ch in a[4..].chars() {
                    match ch {
                        'm' => paf_m = true,
                        'x' => paf_x = true,
                        's' => paf_s = true,
                        'S' => paf_l = true,
                        _ => bail!("Do not recognize option {a}"),
                    }
                }
            }
            Some(b'p') if a == "-psl" => out_type = OutType::Psl,
            Some(b'p') => bail!("Do not recognize option {a}"),
            Some(b's') => opts.chain_break = non_negative(a, "seed chain break threshold")?,
            Some(b'L') => {
                let Some(path) = rest.strip_prefix(':') else {
                    bail!("option -L must be followed by :<filename>");
                };
                if path.is_empty() {
                    bail!("Cannot open logfile  for output");
                }
                log_path = Some(path);
            }
            Some(b'P') => opts.temp_dir = Some(PathBuf::from(rest)),
            Some(b'T') => opts.threads = non_negative(a, "number of threads to use")? as usize,
            _ => {
                for c in a[1..].chars() {
                    if !"vkMS".contains(c) {
                        bail!("-{c} is an illegal option");
                    }
                    flags.push(c);
                }
            }
        }
    }
    if paf_m && paf_x {
        bail!("Only one of -paf[m] or -paf[x] can be set");
    }
    if paf_s && paf_l {
        bail!("Only one of -paf[s] or -paf[S] can be set");
    }
    if sources.is_empty() || sources.len() > 2 {
        bail!("FastGA takes one or two genomes: mmat compat FastGA [options] GENOME1 [GENOME2] ('mmat compat FastGA --help')");
    }
    // (FastGA 1.5.2 refuses -f over 255 only for 1.2's .gix files, FastGA.c:4991, which mmat
    // does not read; mmat 0.2's --fastga=1.2 refused it, as FastGA 1.2 did)
    if opts.freq == 0 {
        bail!("the seed frequency cutoff must be at least 1, not 0");
    }
    if flags.contains(&'k') {
        bail!("-k (keep FastGA's .1gdb and .gix files) is not supported: mmat makes neither");
    }
    if flags.contains(&'S') {
        opts.symmetric = true;
    }
    if opts.align_min <= 50 {
        bail!(
            "-l{}: minimum alignment length must be at least 51 (FastGA keeps alignments of l - 50 bases and fails at l <= 50)",
            opts.align_min
        );
    }
    if opts.threads == 0 {
        bail!("-T0: give FastGA at least one thread");
    }
    if opts.temp_dir.as_ref().is_some_and(|d| d.as_os_str().is_empty()) {
        opts.temp_dir = Some(PathBuf::from("."));
    }
    if flags.contains(&'M') && !has_hash_mask {
        opts.soft_mask = true;
    }
    opts.cigar = match (out_type, paf_x, paf_m) {
        (OutType::Paf, true, _) => CigarTag::Eqx,
        (OutType::Paf, _, true) => CigarTag::M,
        _ => CigarTag::None,
    };
    opts.cs = match (out_type, paf_s, paf_l) {
        (OutType::Paf, true, _) => CsTag::Short,
        (OutType::Paf, _, true) => CsTag::Long,
        _ => CsTag::None,
    };
    let mut log_file = match log_path {
        Some(p) => Some(
            OpenOptions::new()
                .create(true)
                .append(true)
                .open(p)
                .map_err(|_| anyhow::anyhow!("Cannot open logfile {p} for output"))?,
        ),
        None => None,
    };
    let a = source(sources[0])?;
    let b = sources.get(1).map(|s| source(s)).transpose()?;
    let (ga, gb) = match &b {
        Some(b) => {
            let (ga, gb) = crate::open_both(&a, b)?;
            (ga, Some(gb))
        }
        None => (Genome::open(&a)?, None),
    };
    let mut w = BufWriter::with_capacity(1 << 20, io::stdout().lock());
    let n = match out_type {
        OutType::Psl => align_psl(&ga, gb.as_ref(), &opts, &mut w)?,
        OutType::Paf => align(&ga, gb.as_ref(), &opts, &mut w)?,
    };
    w.flush()?;
    if flags.contains(&'v') || log_file.is_some() {
        let rep = n.fastga_report(&opts);
        if flags.contains(&'v') {
            eprint!("{rep}");
        }
        if let Some(f) = &mut log_file {
            let cl = format!("mmat compat FastGA {}", args.join(" "));
            writeln!(f, "\n{cl}\n{rep}")?;
        }
    }
    Ok(())
}
