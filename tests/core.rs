//! Stage 1 gate: genomes read from files as they were written, in every
//! input form mmft reads.

use std::path::PathBuf;

use mmat::{Error, Genome};

/// A scratch directory for one test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-test-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }
    fn path(&self, f: &str) -> PathBuf {
        self.0.join(f)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn seqs() -> Vec<(&'static str, String)> {
    let mut long = String::new();
    for i in 0..5000 {
        long.push(b"ACGTacgtNNRY"[(i * 7 + i / 13) % 12] as char);
    }
    vec![("chr1", long), ("empty", String::new()), ("chrM", "ACGTTGCAnnnnACGT".into()), ("x", "N".into())]
}

fn same(g: &Genome, want: &[(&str, String)]) {
    assert_eq!(g.len(), want.len());
    for (i, (name, s)) in want.iter().enumerate() {
        assert_eq!(g.name(i), *name);
        let mut v = Vec::new();
        g.letters(i, 0, g.seq_len(i), &mut v);
        assert_eq!(String::from_utf8(v).unwrap(), *s, "{name}");
    }
}

#[test]
fn fasta_multi_line_crlf_and_descriptions() {
    let d = Scratch::new("fasta");
    let mut text = String::new();
    for (name, s) in seqs() {
        text.push_str(&format!(">{name} some description\r\n"));
        for line in s.as_bytes().chunks(61) {
            text.push_str(std::str::from_utf8(line).unwrap());
            text.push_str("\r\n");
        }
    }
    std::fs::write(d.path("a.fa"), &text).unwrap();
    same(&Genome::open(d.path("a.fa")).unwrap(), &seqs());
}

#[test]
fn bgzf_and_fastq() {
    let d = Scratch::new("bgzf");
    let mut out = mmft::Out::open(Some(&d.path("a.fa.gz")), 2).unwrap();
    for (name, s) in seqs() {
        out.fasta(name.as_bytes(), s.as_bytes(), 60).unwrap();
    }
    out.finish().unwrap();
    same(&Genome::open(d.path("a.fa.gz")).unwrap(), &seqs());

    let mut fq = String::new();
    for (name, s) in seqs() {
        fq.push_str(&format!("@{name}\n{s}\n+\n{}\n", "I".repeat(s.len())));
    }
    std::fs::write(d.path("a.fq"), fq).unwrap();
    same(&Genome::open(d.path("a.fq")).unwrap(), &seqs());
}

#[test]
fn missing_file_names_the_path() {
    match Genome::open("no/such/genome.fa") {
        Err(Error::Input { path, .. }) => assert_eq!(path, PathBuf::from("no/such/genome.fa")),
        other => panic!("expected an input error, got {other:?}"),
    }
}
