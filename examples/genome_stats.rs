//! Reads a genome with `Genome::open` and prints what it holds, to check
//! against `mmft stats` on real assemblies:
//! `cargo run --release --example genome_stats -- genome.fa.gz`.

use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("usage: genome_stats GENOME")?;
    let t = Instant::now();
    let g = mmat::Genome::open(&path)?;
    let secs = t.elapsed().as_secs_f64();
    let (mut n_bases, mut other, mut masked, mut gc) = (0u64, 0u64, 0u64, 0u64);
    for i in 0..g.len() {
        for r in g.runs(i) {
            if r.letter == b'N' { n_bases += r.len() } else { other += r.len() }
        }
        masked += g.masked(i).iter().map(|m| m.end - m.start).sum::<u64>();
        // G and C codes (1, 2) in the packed words, minus nothing: runs pack as a (0)
        let mut v = Vec::new();
        g.codes(i, 0, g.seq_len(i), &mut v);
        gc += v.iter().filter(|&&c| c == 1 || c == 2).count() as u64;
    }
    let acgt = g.total_len() - n_bases - other;
    println!("seqs\t{}", g.len());
    println!("bases\t{}", g.total_len());
    println!("N\t{n_bases}");
    println!("other_iupac\t{other}");
    println!("masked\t{masked}");
    println!("gc_pct\t{:.2}", 100.0 * gc as f64 / acgt.max(1) as f64);
    println!("read_s\t{secs:.2}");
    Ok(())
}
