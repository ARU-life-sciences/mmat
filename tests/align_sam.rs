//! `mmat align -F sam|cram` ([`align_sam`], `align_cram`) on the genomes
//! of tests/align.rs: each record against FastGA's `-pafx` line for the
//! same alignment, against the bases, its flags among its query's records,
//! the CRAM read back, and the command. (FastGA writes no SAM.)

use std::collections::HashMap;
use std::io::Read;
use std::path::PathBuf;
use std::process::Command;

use mmat::align::{AlignOptions, align_sam};
use mmat::{Genome, sam};

fn data(f: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(f)
}

/// FastGA's `-pafx` lines for each case, in its order at one thread
/// (columns 10-24 of bench/fastga_paf.sh's `cigars` fixture).
fn pafx() -> HashMap<String, String> {
    let mut gz = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data("fastga_cigar.txt.gz")).unwrap())
        .read_to_string(&mut gz)
        .unwrap();
    let mut out = HashMap::new();
    for block in gz.split('>').skip(1) {
        let (name, lines) = block.split_once('\n').unwrap();
        let mut f = String::new();
        for l in lines.lines() {
            let c: Vec<&str> = l.split('\t').collect();
            f += &c[9..24].join("\t");
            f.push('\n');
        }
        out.insert(name.to_string(), f);
    }
    out
}

fn records(s: &str) -> Vec<Vec<String>> {
    s.lines().filter(|l| !l.starts_with('@')).map(|l| l.split('\t').map(String::from).collect()).collect()
}

fn runs(cigar: &str) -> Vec<(u64, char)> {
    let mut out = Vec::new();
    let mut n = 0;
    for c in cigar.chars() {
        match c.to_digit(10) {
            Some(d) => n = n * 10 + d as u64,
            None => {
                out.push((n, c));
                n = 0;
            }
        }
    }
    out
}

fn complement(c: u8) -> u8 {
    let (from, to) = (b"ACGTRYKMBVDH", b"TGCAYRMKVBHD");
    from.iter().position(|&f| f == c).map_or(c, |i| to[i])
}

/// A record's query start and end, matches and columns (`-pafx`'s columns
/// 10 and 11), and flag 0x100, 0x800 or neither.
type Placed = (u64, u64, u64, u64, u16);

fn opts(threads: usize) -> AlignOptions {
    let mut o = AlignOptions::default();
    o.threads = threads;
    o
}

/// The SAM text [`align_sam`] writes, with `=` and `X` or not, with the
/// bases or not.
fn sam_text(a: &Genome, b: Option<&Genome>, o: &AlignOptions, eqx: bool, seq: bool) -> String {
    let mut w = sam::Writer::new(Vec::new(), b.unwrap_or(a)).eqx(eqx).seq(seq);
    align_sam(a, b, o, &mut w).unwrap();
    String::from_utf8(w.finish().unwrap()).unwrap()
}

/// A record per `-pafx` line, in its order: the query's name, strand and
/// span (from the hard clips), the reference's name and span, and the CIGAR
/// between the clips the same; `NM:i` its `X`, `I` and `D`; SEQ the query's
/// bases as they align (`=` where the reference's is the same letter, `X`
/// where not); one primary record a query, of most matches, with the
/// others supplementary unless they overlap one kept before them by over
/// half (secondary). Without `--eqx` the same records with `M`, and
/// without the bases the same with SEQ `*`.
#[test]
fn records_match_pafx() {
    let want = pafx();
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let mut flags: HashMap<u16, usize> = HashMap::new();
    for (case, a, b) in [("pair", &ga, Some(&gb)), ("swap", &gb, Some(&ga)), ("selfa", &ga, None), ("selfb", &gb, None)] {
        let tb = b.unwrap_or(a);
        for t in [1, 3] {
            let o = opts(t);
            let text = sam_text(a, b, &o, true, true);
            let head: Vec<&str> = text.lines().take_while(|l| l.starts_with('@')).collect();
            assert_eq!(head[0], "@HD\tVN:1.6\tGO:query");
            assert_eq!(head.len(), 1 + tb.len());
            for (i, l) in head[1..].iter().enumerate() {
                assert_eq!(*l, format!("@SQ\tSN:{}\tLN:{}", tb.name(i), tb.seq_len(i)));
            }
            let recs = records(&text);
            let lines: Vec<Vec<&str>> = want[case].lines().map(|l| l.split('\t').collect()).collect();
            assert_eq!(recs.len(), lines.len(), "{case}");
            let mut by_query: HashMap<&str, Vec<Placed>> = HashMap::new();
            for (r, p) in recs.iter().zip(&lines) {
                let num = |s: &str| s.parse::<u64>().unwrap();
                let flag: u16 = r[1].parse().unwrap();
                let rev = flag & 16 != 0;
                assert_eq!(flag & !(16 | 0x100 | 0x800), 0);
                assert_ne!(flag & 0x900, 0x900);
                let ops = runs(&r[5]);
                let clip = |i: usize| if ops[i].1 == 'H' { ops[i].0 } else { 0 };
                let (h1, h2) = (clip(0), clip(ops.len() - 1));
                let core: Vec<(u64, char)> = ops.iter().copied().filter(|&(_, c)| c != 'H').collect();
                let q: u64 = core.iter().filter(|r| "=XI".contains(r.1)).map(|r| r.0).sum();
                let t: u64 = core.iter().filter(|r| "=XD".contains(r.1)).map(|r| r.0).sum();
                let qs = if rev { h2 } else { h1 };
                let pos = num(&r[3]) - 1;
                assert_eq!(
                    (r[0].as_str(), h1 + q + h2, qs, qs + q, if rev { "-" } else { "+" }),
                    (p[0], num(p[1]), num(p[2]), num(p[3]), p[4]),
                    "{case}"
                );
                assert_eq!((r[2].as_str(), pos, pos + t), (p[5], num(p[7]), num(p[8])), "{case}");
                let cg: String = core.iter().map(|(n, c)| format!("{n}{c}")).collect();
                assert_eq!(p[14], format!("cg:Z:{cg}"), "{case}");
                let nm: u64 = core.iter().filter(|r| "XID".contains(r.1)).map(|r| r.0).sum();
                assert_eq!(r[11..], [format!("NM:i:{nm}")]);
                assert_eq!((r[4].as_str(), r[6].as_str(), r[7].as_str(), r[8].as_str(), r[10].as_str()), ("255", "*", "0", "0", "*"));
                // the bases
                let (qi, ti) = (a.find(&r[0]).unwrap(), tb.find(&r[2]).unwrap());
                let mut s = Vec::new();
                a.letters(qi, qs, qs + q, &mut s);
                s.make_ascii_uppercase();
                if rev {
                    s.reverse();
                    s.iter_mut().for_each(|c| *c = complement(*c));
                }
                assert_eq!(r[9].as_bytes(), s, "{case}");
                let mut tr = Vec::new();
                tb.letters(ti, pos, pos + t, &mut tr);
                tr.make_ascii_uppercase();
                let (mut i, mut j) = (0, 0);
                for &(n, c) in &core {
                    for _ in 0..n {
                        match c {
                            '=' | 'X' => {
                                assert_eq!(c == '=', s[i] == tr[j] && s[i] != b'N', "{case} {}", r[0]);
                                i += 1;
                                j += 1;
                            }
                            'I' => i += 1,
                            _ => j += 1,
                        }
                    }
                }
                by_query.entry(p[0]).or_default().push((qs, qs + q, num(p[9]), num(p[10]), flag & 0x900));
                *flags.entry(flag & 0x900).or_default() += 1;
            }
            for (name, v) in &by_query {
                let primary: Vec<usize> = (0..v.len()).filter(|&i| v[i].4 == 0).collect();
                assert_eq!(primary.len(), 1, "{case} {name}");
                let p = primary[0];
                // the most matches, then the longest, then the first
                assert!(v.iter().enumerate().all(|(i, x)| (x.2, x.3) < (v[p].2, v[p].3) || ((x.2, x.3) == (v[p].2, v[p].3) && i >= p)));
                let over = |x: &Placed, y: &Placed| {
                    2 * x.1.min(y.1).saturating_sub(x.0.max(y.0)) > (x.1 - x.0).min(y.1 - y.0)
                };
                let kept: Vec<_> = v.iter().filter(|x| x.4 != 0x100).collect();
                for (i, x) in kept.iter().enumerate() {
                    assert!(kept[..i].iter().all(|y| !over(x, y)), "{case} {name}");
                }
                for x in v.iter().filter(|x| x.4 == 0x100) {
                    assert!(kept.iter().any(|y| over(x, y)), "{case} {name}");
                }
            }
            // -F sam: the same with M; --no-seq: the same with SEQ *
            let m = sam_text(a, b, &o, false, true);
            let n = sam_text(a, b, &o, false, false);
            let (m, n) = (records(&m), records(&n));
            for ((x, m), n) in recs.iter().zip(&m).zip(&n) {
                let as_m: String = {
                    let mut out: Vec<(u64, char)> = Vec::new();
                    for (k, c) in runs(&x[5]) {
                        let c = if c == '=' || c == 'X' { 'M' } else { c };
                        match out.last_mut() {
                            Some(l) if l.1 == c => l.0 += k,
                            _ => out.push((k, c)),
                        }
                    }
                    out.iter().map(|(k, c)| format!("{k}{c}")).collect()
                };
                assert_eq!(m[5], as_m);
                assert_eq!((&m[..5], &m[6..]), (&x[..5], &x[6..]));
                assert_eq!((&n[..9], n[9].as_str(), &n[10..]), (&m[..9], "*", &m[10..]));
            }
        }
    }
    // all three kinds of record
    assert!(flags.len() == 3 && flags.values().all(|&n| n > 10), "{flags:?}");
}

/// The writer's genome must be the one aligned to; with no alignments, the
/// header alone.
#[test]
fn writer_and_no_alignments() {
    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let mut w = sam::Writer::new(Vec::new(), &ga);
    assert!(align_sam(&ga, Some(&gb), &opts(2), &mut w).is_err());
    let mut x: u64 = 88172645463325252;
    let mut seq = |n: usize| -> String {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 30) as usize & 3] as char
            })
            .collect()
    };
    let (g1, g2) = (Genome::from_seqs([("e1", seq(50_000))]), Genome::from_seqs([("e2", seq(50_000))]));
    let text = sam_text(&g1, Some(&g2), &opts(2), false, true);
    assert_eq!(text, "@HD\tVN:1.6\tGO:query\n@SQ\tSN:e2\tLN:50000\n");
}

/// The CRAM, read back with mmst against the reference: the records
/// `-F sam` writes (CRAM keeps `M`), header and all, but for QUAL where
/// the bases or the reference's under them have IUPAC letters other than
/// N: mmst 0.2.2 stores such bases without saying there are no qualities,
/// and readers give `?` (fixed in mmst 0.2.4).
#[cfg(feature = "cram")]
#[test]
fn cram_reads_back_as_the_sam() {
    use mmat::align::align_cram;
    use mmst::Source;

    let ga = Genome::open(data("a.fa.gz")).unwrap();
    let gb = Genome::open(data("b.fa.gz")).unwrap();
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-align-sam-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut lossy = 0;
    for (case, a, b, seq) in [("pair", &ga, Some(&gb), true), ("selfa", &ga, None, true), ("pairnoseq", &ga, Some(&gb), false)] {
        let tb = b.unwrap_or(a);
        let o = opts(2);
        let path = dir.join(format!("{case}.cram"));
        let file = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        let mut c = sam::CramWriter::new(file, tb).unwrap().threads(2).seq(seq);
        align_cram(a, b, &o, &mut c).unwrap();
        c.finish().unwrap();
        let text = sam_text(a, b, &o, false, seq);

        let mut reader = mmst::open(&path).unwrap();
        let header = reader.header().clone();
        assert_eq!(header.text, text.lines().take_while(|l| l.starts_with('@')).map(|l| format!("{l}\n")).collect::<String>());
        let mut genome = mmst::reference::InMemory::default();
        for i in 0..tb.len() {
            let mut v = Vec::new();
            tb.letters(i, 0, tb.seq_len(i), &mut v);
            genome.insert(tb.name(i), v);
        }
        let ctx = mmst::Context { header: Some(&header), reference: Some(&genome), ..Default::default() };
        let want = mmst::Want::all();
        let mut back = Vec::new();
        let mut recs = mmst::Records::new();
        while let Some(chunk) = reader.next_chunk(&want).unwrap() {
            recs.clear();
            mmst::AnyReader::decode(&chunk, &want, &ctx, &mut recs).unwrap();
            for r in recs.iter() {
                mmst::sam::format_record(&mut back, r, &header);
            }
        }
        let back = records(&String::from_utf8_lossy(&back));
        let ours = records(&text);
        assert_eq!(back.len(), ours.len(), "{case}");
        assert!(ours.len() > 50);
        for (x, y) in back.iter().zip(&ours) {
            if x[10] != y[10] {
                let (ti, pos) = (tb.find(&y[2]).unwrap(), y[3].parse::<u64>().unwrap() - 1);
                let t: u64 = runs(&y[5]).iter().filter(|r| "MD".contains(r.1)).map(|r| r.0).sum();
                let mut tr = Vec::new();
                tb.letters(ti, pos, pos + t, &mut tr);
                let iupac = |s: &[u8]| s.iter().any(|c| !b"ACGTNacgtn".contains(c));
                assert!(iupac(y[9].as_bytes()) || iupac(&tr), "{case}: {}", y[0]);
                lossy += 1;
            }
            assert_eq!((&x[..10], &x[11..]), (&y[..10], &y[11..]), "{case}");
        }
    }
    // the reads written whole (as of mmst 0.2.2)
    assert!(lossy < 30, "{lossy}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `mmat align -F sam` writes the library's records, with a `@PG` line;
/// `--eqx` and `--no-seq` as [`sam::Writer::eqx`] and [`sam::Writer::seq`];
/// `-F cram` writes CRAM to a file; the options refuse the formats they do
/// not fit.
#[test]
fn command_line_sam() {
    let mmat = env!("CARGO_BIN_EXE_mmat");
    let (a, b) = (data("a.fa.gz"), data("b.fa.gz"));
    let (ga, gb) = (Genome::open(&a).unwrap(), Genome::open(&b).unwrap());
    for (args, eqx, seq) in [(&["-F", "sam"][..], false, true), (&["-F", "sam", "--eqx"], true, true), (&["-F", "sam", "--no-seq"], false, false)] {
        let out = Command::new(mmat).args(["align", "-t", "2"]).args(args).arg(&a).arg(&b).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let got = String::from_utf8(out.stdout).unwrap();
        let pg: Vec<&str> = got.lines().filter(|l| l.starts_with("@PG")).collect();
        assert!(pg.len() == 1 && pg[0].starts_with("@PG\tID:mmat\tPN:mmat\tVN:"), "{pg:?}");
        let got: Vec<&str> = got.lines().filter(|l| !l.starts_with("@PG")).collect();
        let want = sam_text(&ga, Some(&gb), &opts(2), eqx, seq);
        assert_eq!(got, want.lines().collect::<Vec<_>>(), "{args:?}");
    }
    let f = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-align-{}.cram", std::process::id()));
    let out = Command::new(mmat).args(["align", "-t", "2", "-F", "cram", "-o"]).arg(&f).arg(&a).output().unwrap();
    if cfg!(feature = "cram") {
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert!(std::fs::read(&f).unwrap().starts_with(b"CRAM\x03"));
        std::fs::remove_file(&f).unwrap();
    } else {
        assert!(!out.status.success());
    }
    for (args, msg) in [
        (&["-F", "cram", "--eqx"][..], "--eqx is for -F sam"),
        (&["-F", "pafx", "--eqx"], "--eqx is for -F sam"),
        (&["-F", "paf", "--no-seq"], "--no-seq is for -F sam or cram"),
    ] {
        let out = Command::new(mmat).args(["align"]).args(args).arg(&a).arg(&b).output().unwrap();
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains(msg), "{}", String::from_utf8_lossy(&out.stderr));
    }
}
