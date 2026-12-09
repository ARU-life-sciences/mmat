//! SAM and CRAM output, on tests/data/sam (made by bench/sam_fixture.py; five sequences, ten queries
//! with lower case, N runs, IUPAC letters, weak hits and one with none): search's SAM against
//! blastn's, place's records, and CRAM read back with mmst.

use std::path::{Path, PathBuf};

use mmat::search::{Placement, SearchOptions, place, search};
use mmat::{Genome, Hit, sam};

fn data(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sam").join(f)
}

fn inputs() -> (Genome, Genome) {
    (Genome::open(data("q.fa")).unwrap(), Genome::open(data("g.fa.gz")).unwrap())
}

fn opts() -> SearchOptions {
    let mut o = SearchOptions::default();
    o.threads = 2;
    o
}

fn hits(q: &Genome, g: &Genome) -> Vec<Hit> {
    let mut all = Vec::new();
    search(q, g, &opts(), |_, hits| {
        all.extend(hits);
        Ok(())
    })
    .unwrap();
    all
}

fn placements(q: &Genome, g: &Genome) -> Vec<Placement> {
    let mut all = Vec::new();
    place(q, g, &opts(), |_, p| {
        all.push(p);
        Ok(())
    })
    .unwrap();
    all
}

fn without_pg(s: &str) -> String {
    s.lines().filter(|l| !l.starts_with("@PG")).map(|l| format!("{l}\n")).collect()
}

fn records(s: &str) -> Vec<Vec<String>> {
    s.lines().filter(|l| !l.starts_with('@')).map(|l| l.split('\t').map(String::from).collect()).collect()
}

/// blastn -task dc-megablast -outfmt '17 SQ SR' byte for byte, but for
/// the `@PG` line: the sequences hit in the header in the order hit,
/// e-values below 1e-180 as 0 and the rest as `%g`, IUPAC letters
/// reverse-complemented, lower case upper-cased, the query with no hit left
/// out.
#[test]
fn search_sam_is_blastns() {
    let (q, g) = inputs();
    let program = sam::Program::new("mmat", "0.1.0", "mmat search --format sam q.fa g.fa.gz");
    let mut w = sam::Writer::new(Vec::new(), &g).header(sam::Header::Blastn).program(program);
    for h in hits(&q, &g) {
        w.write_hit(&h, &q).unwrap();
    }
    let ours = String::from_utf8(w.finish().unwrap()).unwrap();
    let blastn = std::fs::read_to_string(data("blastn.sam")).unwrap();
    assert_eq!(without_pg(&ours), without_pg(&blastn));
    assert!(ours.contains("\n@PG\tID:0\tVN:0.1.0\tCL:mmat search --format sam q.fa g.fa.gz\tPN:mmat\n"), "{ours}");
}

/// One record per query in order: the best hit with soft clips (the whole
/// query in SEQ), or unmapped; mmat's header with every sequence.
#[test]
fn place_sam_has_every_query_whole() {
    let (q, g) = inputs();
    let pls = placements(&q, &g);
    let mut w = sam::Writer::new(Vec::new(), &g);
    for (i, p) in pls.iter().enumerate() {
        w.write_placement(i, p, &q).unwrap();
    }
    let text = String::from_utf8(w.finish().unwrap()).unwrap();
    let head: Vec<&str> = text.lines().take_while(|l| l.starts_with('@')).collect();
    assert_eq!(head[0], "@HD\tVN:1.6\tGO:query");
    let sq: Vec<String> = (0..g.len()).map(|s| format!("@SQ\tSN:{}\tLN:{}", g.name(s), g.seq_len(s))).collect();
    assert_eq!(&head[1..], &sq[..]);
    let recs = records(&text);
    assert_eq!(recs.len(), q.len());
    // the best hit is search's first for every query here
    let hits = hits(&q, &g);
    for (i, r) in recs.iter().enumerate() {
        assert_eq!(r[0], q.name(i));
        let mut letters = Vec::new();
        q.letters(i, 0, q.seq_len(i), &mut letters);
        let upper = String::from_utf8(letters.to_ascii_uppercase()).unwrap();
        match &pls[i].best {
            None => {
                assert_eq!(&r[1..], ["4", "*", "0", "0", "*", "*", "0", "0", upper.as_str(), "*"]);
            }
            Some(best) => {
                let first = hits.iter().find(|h| h.aln.query.seq == i).unwrap();
                assert_eq!(best, first);
                let a = &best.aln;
                assert_eq!(r[1], if a.reverse { "16" } else { "0" });
                assert_eq!((r[2].as_str(), r[3].parse::<u64>().unwrap()), (g.name(a.target.seq), a.target.start + 1));
                assert!(!r[5].contains('H'));
                assert_eq!(r[9].len() as u64, q.seq_len(i));
                if !a.reverse {
                    assert_eq!(r[9], upper);
                }
                assert_eq!(r[11], format!("AS:i:{}", best.score));
                assert!(r.iter().any(|t| *t == format!("XN:i:{}", pls[i].places)));
                assert_eq!(r.iter().any(|t| t.starts_with("XB:f:")), pls[i].next.is_some());
            }
        }
    }
    assert!(recs.iter().any(|r| r[1] == "4") && recs.iter().any(|r| r[1] == "16"));
}

/// The same records from CRAM, read back with mmst against the genome:
/// fields as written, reals (EV, PI, BS, XB) as single-precision floats,
/// as BAM and CRAM keep them.
#[cfg(feature = "cram")]
#[test]
fn cram_reads_back_as_the_sam() {
    use mmst::Source;

    let (q, g) = inputs();
    let (hits, pls) = (hits(&q, &g), placements(&q, &g));
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mmat-sam-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for (kind, threads) in [("hits", 1), ("hits", 3), ("places", 2)] {
        let path = dir.join(format!("{kind}.{threads}.cram"));
        let program = sam::Program::new("mmat", "0.1.0", "test");
        let mut s = sam::Writer::new(Vec::new(), &g).program(program.clone());
        let file = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        let mut c = sam::CramWriter::new(file, &g).unwrap().program(program).threads(threads);
        // many copies, so that the file has several containers
        for _ in 0..2500 {
            if kind == "hits" {
                for h in &hits {
                    s.write_hit(h, &q).unwrap();
                    c.write_hit(h, &q).unwrap();
                }
            } else {
                for (i, p) in pls.iter().enumerate() {
                    s.write_placement(i, p, &q).unwrap();
                    c.write_placement(i, p, &q).unwrap();
                }
            }
        }
        c.finish().unwrap();
        let text = String::from_utf8(s.finish().unwrap()).unwrap();

        let mut reader = mmst::open(&path).unwrap();
        let header = reader.header().clone();
        assert_eq!(header.text, text.lines().take_while(|l| l.starts_with('@')).map(|l| format!("{l}\n")).collect::<String>());
        let mut genome = mmst::reference::InMemory::default();
        for i in 0..g.len() {
            let mut v = Vec::new();
            g.letters(i, 0, g.seq_len(i), &mut v);
            genome.insert(g.name(i), v);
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
        // (lossy: the qualities of the records with IUPAC letters, below)
        let back = records(&String::from_utf8_lossy(&back));
        let ours = records(&text);
        assert_eq!(back.len(), ours.len(), "{kind}");
        for (b, o) in back.iter().zip(&ours) {
            // mmst 0.2.2 stores a read without qualities that needs a base
            // feature (an IUPAC letter other than N) without them, and
            // decoders (htslib, htsjdk, mmst) then give its qualities as
            // '?'; reported, to be fixed in mmst
            let iupac = o[9].bytes().any(|c| !b"ACGTN".contains(&c));
            assert_eq!(b[..10], o[..10], "{kind}");
            assert!(b[10] == o[10] || iupac, "{kind}: {}", b[10]);
            assert_eq!(b.len(), o.len());
            for (bt, ot) in b[11..].iter().zip(&o[11..]) {
                match (bt.strip_prefix(&ot[..5]), ot.split_at(5)) {
                    (Some(bv), (k, ov)) if k.ends_with(":f:") => {
                        let (bv, ov) = (bv.parse::<f64>().unwrap(), ov.parse::<f64>().unwrap() as f32 as f64);
                        assert!((bv - ov).abs() <= 1e-5 * ov.abs(), "{kind}: {bt} {ot}");
                    }
                    _ => assert_eq!(bt, ot, "{kind}"),
                }
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
