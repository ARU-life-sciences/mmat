//! The `mmat` command, run as a user runs it: search and place on small
//! generated files, their output formats and errors.

use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

const MMAT: &str = env!("CARGO_BIN_EXE_mmat");

/// A scratch directory for one test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-cli-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }
    fn path(&self, f: &str) -> PathBuf {
        self.0.join(f)
    }
    fn write(&self, f: &str, text: &str) -> String {
        let p = self.path(f);
        std::fs::write(&p, text).unwrap();
        p.to_str().unwrap().to_string()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

struct Rng(u64);

impl Rng {
    fn seq(&mut self, n: usize) -> String {
        (0..n)
            .map(|_| {
                self.0 ^= self.0 << 13;
                self.0 ^= self.0 >> 7;
                self.0 ^= self.0 << 17;
                b"ACGT"[(self.0 % 4) as usize] as char
            })
            .collect()
    }
}

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// Three queries: q1 copied forward into chr1, q2 reverse-complemented
/// into chr2 (with a change), q3 nowhere.
fn inputs(s: &Scratch) -> (String, String) {
    let mut r = Rng(0x9e37_79b9_7f4a_7c15);
    let (q1, q2, q3) = (r.seq(500), r.seq(700), r.seq(400));
    let mut q2c = revcomp(&q2).into_bytes();
    q2c[300] = if q2c[300] == b'A' { b'G' } else { b'A' };
    let chr1 = format!("{}{}{}", r.seq(3000), q1, r.seq(2000));
    let chr2 = format!("{}{}{}", r.seq(1000), String::from_utf8(q2c).unwrap(), r.seq(4000));
    let q = s.write("q.fa", &format!(">q1 first\n{q1}\n>q2\n{q2}\n>q3\n{q3}\n"));
    let g = s.write("g.fa", &format!(">chr1\n{chr1}\n>chr2\n{chr2}\n"));
    (q, g)
}

fn run(args: &[&str]) -> Output {
    Command::new(MMAT).args(args).output().unwrap()
}

fn stdout(o: &Output) -> String {
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout.clone()).unwrap()
}

#[test]
fn search_writes_blast_tabular() {
    let s = Scratch::new("search");
    let (q, g) = inputs(&s);
    let out = stdout(&run(&["search", "-t", "2", &q, &g]));
    let lines: Vec<Vec<&str>> = out.lines().map(|l| l.split('\t').collect()).collect();
    assert!(lines.iter().all(|c| c.len() == 12), "{out}");
    assert_eq!(&lines[0][..10], ["q1", "chr1", "100.000", "500", "0", "0", "1", "500", "3001", "3500"]);
    let q2 = lines.iter().find(|c| c[0] == "q2").unwrap();
    // reverse strand: subject start after its end
    assert_eq!(&q2[1..10], ["chr2", "99.857", "700", "1", "0", "1", "700", "1700", "1001"]);
    assert_eq!(q2[10], "0.0");
    assert!(lines.iter().all(|c| c[0] != "q3"));
    // the same at one thread, and into a file
    let o = s.path("hits.tsv");
    stdout(&run(&["search", "-t", "1", "-o", o.to_str().unwrap(), &q, &g]));
    assert_eq!(std::fs::read_to_string(&o).unwrap(), out);
}

/// Each task finds the copies; blastn-short's e-value of 1000 lets more
/// through by default than blastn's 10, and place takes the task too.
#[test]
fn tasks_search_and_place() {
    let s = Scratch::new("tasks");
    let (q, g) = inputs(&s);
    let mut counts = Vec::new();
    for task in ["blastn", "blastn-short", "dc-megablast"] {
        let out = stdout(&run(&["search", "--task", task, "-t", "2", &q, &g]));
        let first: Vec<&str> = out.lines().next().unwrap().split('\t').collect();
        assert_eq!(&first[..10], ["q1", "chr1", "100.000", "500", "0", "0", "1", "500", "3001", "3500"], "{task}");
        counts.push(out.lines().count());
        let out = stdout(&run(&["place", "--task", task, &q, &g]));
        assert!(out.lines().nth(1).unwrap().starts_with("q1\t500\t0\t500\t+\tchr1\t5500\t3000\t3500"), "{task}: {out}");
    }
    assert!(counts[1] > counts[0], "{counts:?}");
}

#[test]
fn place_writes_one_line_per_query() {
    let s = Scratch::new("place");
    let (q, g) = inputs(&s);
    let out = stdout(&run(&["place", &q, &g]));
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 4, "{out}");
    assert!(lines[0].starts_with("#query\tqlen\tqstart"));
    let c: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(&c[..12], ["q1", "500", "0", "500", "+", "chr1", "5500", "3000", "3500", "100.000", "500", "0.0"]);
    let c: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(&c[..9], ["q2", "700", "0", "700", "-", "chr2", "5700", "1000", "1700"]);
    assert_eq!(lines[3], "q3\t400\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t0\t*");
}

/// `mmat index GENOME` writes GENOME.mmat, which search and place then
/// use, with the same output; an index of a changed genome is refused.
#[test]
fn search_and_place_use_the_index() {
    let s = Scratch::new("index");
    let (q, g) = inputs(&s);
    let without = stdout(&run(&["search", "-t", "2", &q, &g]));
    let placed = stdout(&run(&["place", &q, &g]));
    stdout(&run(&["index", "-t", "2", &g]));
    let ix = format!("{g}.mmat");
    assert!(std::path::Path::new(&ix).is_file());
    assert_eq!(stdout(&run(&["search", "-t", "2", &q, &g])), without);
    assert_eq!(stdout(&run(&["search", "-t", "1", &q, &ix])), without);
    assert_eq!(stdout(&run(&["search", "--no-index", &q, &g])), without);
    assert_eq!(stdout(&run(&["place", &q, &g])), placed);
    let other = s.path("other.mmat");
    stdout(&run(&["index", "-o", other.to_str().unwrap(), &g]));
    assert_eq!(stdout(&run(&["place", "--index", other.to_str().unwrap(), &q, &g])), placed);
    // the genome changes: its index is refused, not used
    let text = std::fs::read_to_string(&g).unwrap();
    std::fs::write(&g, text.replacen("ACGT", "ACGA", 1)).unwrap();
    let o = run(&["search", &q, &g]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("was not built from"), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(run(&["search", "--no-index", &q, &g]).status.success());
    let o = run(&["search", &q, &q]);
    assert!(o.status.success(), "no index of the queries: they are read");
    let o = run(&["search", &q, other.to_str().unwrap().trim_end_matches(".mmat")]);
    assert!(!o.status.success());
}

#[test]
fn errors_name_what_is_wrong() {
    let s = Scratch::new("errors");
    let (q, g) = inputs(&s);
    let missing = s.path("missing.fa");
    let o = run(&["search", missing.to_str().unwrap(), &g]);
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.starts_with("mmat: ") && e.contains("missing.fa"), "{e}");
    let o = run(&["index", "--task", "megablast", "-o", s.path("mega.mmat").to_str().unwrap(), &g]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("not written yet"));
    assert!(!s.path("mega.mmat").exists());
    let o = run(&["search", "--task", "tblastx", &q, &g]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("blastn's tasks here are"));
}

/// `mmat search ... | head -1`: the closed pipe ends mmat quietly.
#[test]
fn closed_pipe_is_not_an_error() {
    let s = Scratch::new("pipe");
    let (q, g) = inputs(&s);
    let mut child = Command::new(MMAT)
        .args(["search", &q, &g])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    drop(child.stdout.take());
    let o = child.wait_with_output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(o.stderr.is_empty(), "{}", String::from_utf8_lossy(&o.stderr));
}

/// `--format sam`: blastn's SAM for search (the sequences hit in the
/// header, the aligned bases between hard clips), a record per query for
/// place (the unplaced one unmapped); `--format cram` a CRAM file.
#[test]
fn search_and_place_write_sam_and_cram() {
    let s = Scratch::new("sam");
    let (q, g) = inputs(&s);
    let out = stdout(&run(&["search", "--format", "sam", "-t", "2", &q, &g]));
    let head: Vec<&str> = out.lines().take_while(|l| l.starts_with('@')).collect();
    assert_eq!(head[..3], ["@HD\tVN:1.2\tGO:query", "@SQ\tSN:chr1\tLN:5500", "@SQ\tSN:chr2\tLN:5700"]);
    assert!(head[3].starts_with("@PG\tID:0\tVN:") && head[3].contains("\tCL:") && head[3].ends_with("\tPN:mmat"), "{}", head[3]);
    let recs: Vec<Vec<&str>> = out.lines().skip(4).map(|l| l.split('\t').collect()).collect();
    assert_eq!(recs[0][..9], ["q1", "0", "chr1", "3001", "255", "500M", "*", "0", "0"]);
    assert_eq!((recs[0][9].len(), recs[0][10]), (500, "*"));
    assert_eq!(recs[0][11..], ["AS:i:1000", "EV:f:0", "NM:i:0", "PI:f:100.00", "BS:f:902.971"]);
    let q2 = recs.iter().find(|r| r[0] == "q2").unwrap();
    assert_eq!(q2[1..6], ["16", "chr2", "1001", "255", "700M"]);
    assert_eq!(q2[13..15], ["NM:i:0", "PI:f:99.86"]);
    assert!(recs.iter().all(|r| r[0] != "q3"));

    let out = stdout(&run(&["place", "--format", "sam", &q, &g]));
    let recs: Vec<Vec<&str>> = out.lines().filter(|l| !l.starts_with('@')).map(|l| l.split('\t').collect()).collect();
    assert_eq!(recs.len(), 3);
    assert_eq!(recs[1][..6], ["q2", "16", "chr2", "1001", "255", "700M"]);
    assert_eq!(recs[1][13], "NM:i:1");
    assert_eq!(recs[2][..9], ["q3", "4", "*", "0", "0", "*", "*", "0", "0"]);
    assert_eq!((recs[2][9].len(), recs[2].len()), (400, 11));

    for cmd in ["search", "place"] {
        let o = s.path(&format!("{cmd}.cram"));
        stdout(&run(&[cmd, "--format", "cram", "-o", o.to_str().unwrap(), &q, &g]));
        let bytes = std::fs::read(&o).unwrap();
        assert_eq!(&bytes[..6], b"CRAM\x03\x01", "{cmd}");
    }
}
