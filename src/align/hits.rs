//! FastGA's search for alignments along each hit (`align_contigs`,
//! FastGA.c:2340-2535): the hit's tube moved to alignment coordinates,
//! stepped through 128 anti-diagonals at a time with a local alignment
//! from each step, each alignment long and similar enough kept, and the
//! next step taken from where the last alignment ended. Within a pair of
//! bands, a hit wholly below where an earlier alignment ended is skipped
//! (blocked).
//!
//! Two of FastGA's quirks are copied. With a genome against itself, a tube
//! that touches or crosses the main diagonal of a contig with itself gets
//! no alignment (FG-07), and its end point is the one the thread's last
//! alignment left (FG-08): so pairs go through a [`Searcher`] in FastGA's
//! order (contigs longest first, A then B), which keeps that path.
//!
//! A tube can also start partly beyond the end of a contig, where FastGA
//! reads what its contig buffer holds past the contig's closing 4 (FG-24):
//! what contigs loaded earlier left there. A [`Searcher`] keeps the history
//! of its buffers (`Buffer`), so that it reads the same.
//!
//! The alignments of each contig pair and strand then lose their
//! duplicates ([`dedup`](super::dedup)).

use super::chain::{ChainParams, Hit, Placed, pair_chains};
use super::contig::Contig;
use super::dedup::{Events, Rec, dedup, log_left};
use super::spec::Spec;
use super::wave::{Path, Seq, Work, local_alignment};
use crate::Genome;
use std::io::Write;

/// FastGA's `-l` and `-i` defaults: alignments are kept from 50 bases
/// with up to 0.35 differences per base (FastGA.c:2205-2206, FG-05).
const ALIGN_MIN: i32 = 100;
const ALIGN_RATE: f64 = 0.3;
/// Anti-diagonals per step (`BUCK_ANTI`).
const STEP: i64 = 128;
/// Bytes past a contig's closing 4 that a [`Seq`] carries of what FastGA's
/// buffer holds there (FG-24); a tube starts at most 64 past the end, and
/// the waves die out within tens of bases of what does not match.
const TAIL: i64 = 1024;

/// The similarity FastGA's scoring is set for (`1.-ALIGN_RATE`).
pub(crate) fn ave_corr() -> f64 {
    1. - ALIGN_RATE
}

/// An alignment left once duplicates are removed, as the PAF needs it: its
/// contigs, strand, end points in them and differences.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Aln {
    pub actg: u32,
    pub bctg: u32,
    /// on B's reverse complement (B's positions are on it)
    pub comp: bool,
    pub abpos: i32,
    pub aepos: i32,
    pub bbpos: i32,
    pub bepos: i32,
    pub diffs: i32,
}

/// The two genomes as FastGA aligns them: contigs, and the frame of its
/// seed coordinates.
pub(crate) struct Genomes<'g> {
    pub a: &'g Genome,
    pub ca: &'g [Contig],
    pub b: &'g Genome,
    pub cb: &'g [Contig],
    /// a genome against itself
    pub selfish: bool,
    /// the longest contig of each (`AMXPOS`, `BMXPOS`)
    pub a_max: i64,
    pub b_max: i64,
}

/// One thread's search state, as FastGA keeps it per thread and strand.
pub(crate) struct Searcher<'g> {
    g: &'g Genomes<'g>,
    spec: &'g Spec,
    work: Work,
    /// what the last local alignment left (FastGA's `ovl->path`, FG-08)
    last: Path,
    /// the contigs loaded (A with its strand), with what the buffers hold
    /// after them
    a: Option<((u32, bool), Seq)>,
    b: Option<(u32, Seq)>,
    abuf: Buffer,
    bbuf: Buffer,
    keep: bool,
    /// the alignments of the pair being searched
    found: Vec<Rec>,
    /// the alignments left, if `keep`
    pub alns: Vec<Aln>,
    /// alignments kept along the hits (FastGA's "aln's")
    pub kept: u64,
    /// alignments left once duplicates are removed ("non-redundant"), and
    /// the sum of their lengths on A
    pub live: u64,
    pub cover: u64,
    /// what the removal of duplicates did
    pub events: Events,
    /// hits
    pub hits: u64,
    /// the call log: a line per hit and per step
    pub log: Option<Vec<u8>>,
}

impl<'g> Searcher<'g> {
    pub(crate) fn new(g: &'g Genomes<'g>, spec: &'g Spec, keep: bool, log: bool) -> Searcher<'g> {
        Searcher {
            g,
            spec,
            work: Work::default(),
            last: Path::default(),
            a: None,
            b: None,
            abuf: Buffer::new(g.a_max),
            bbuf: Buffer::new(g.b_max),
            keep,
            found: Vec::new(),
            alns: Vec::new(),
            kept: 0,
            live: 0,
            cover: 0,
            events: Events::default(),
            hits: 0,
            log: log.then(Vec::new),
        }
    }

    /// Searches the hits of one contig pair, from its sorted seeds, and
    /// removes the duplicates among the alignments found.
    pub(crate) fn pair(&mut self, actg: u32, bctg: u32, comp: bool, seeds: &[Placed], p: &ChainParams) {
        let alen = self.g.ca[actg as usize].len as i64;
        let blen = self.g.cb[bctg as usize].len as i64;
        let selfish = self.g.selfish && actg == bctg && !comp;
        let mut at = 0;
        let mut alast = -1;
        pair_chains(seeds, p, |triple, h| {
            if triple != at {
                at = triple;
                alast = -1;
            }
            self.hit(actg, bctg, comp, selfish, alen, blen, h, &mut alast);
        });
        if self.found.is_empty() {
            return;
        }
        let found = std::mem::take(&mut self.found);
        let nlas = found.len();
        let mut ev = Events::default();
        let left = dedup(found, &mut ev);
        self.live += left.len() as u64;
        self.cover += left.iter().map(|r| (r.aepos - r.abpos) as u64).sum::<u64>();
        self.events.add(&ev);
        if let Some(log) = &mut self.log {
            log_left(log, (actg, bctg, comp), nlas, &left, &ev);
        }
        if self.keep {
            self.alns.extend(left.iter().map(|r| Aln {
                actg,
                bctg,
                comp,
                abpos: r.abpos,
                aepos: r.aepos,
                bbpos: r.bbpos,
                bepos: r.bepos,
                diffs: r.diffs,
            }));
        }
    }

    /// One hit: its tube in alignment coordinates, then the steps along it
    /// (FastGA.c:2395-2532).
    #[allow(clippy::too_many_arguments)]
    fn hit(&mut self, actg: u32, bctg: u32, comp: bool, selfish: bool, alen: i64, blen: i64, h: Hit, alast: &mut i64) {
        self.hits += 1;
        let base = (h.band as i64) << 6;
        let (mut dgmin, mut dgmax) = (h.dgmin + base, h.dgmax + base);
        let (mut alow, mut ahgh) = (h.alow, h.ahgh);
        if comp {
            // diagonal a' - b and anti-diagonal a' + b on A complemented
            let doffset = alen - (self.g.a_max + self.g.b_max);
            dgmin += doffset;
            dgmax += doffset;
            alow += alen - self.g.a_max;
            ahgh += alen - self.g.a_max;
        } else {
            dgmin -= self.g.b_max;
            dgmax -= self.g.b_max;
        }
        if let Some(log) = &mut self.log {
            let _ = writeln!(
                log,
                "H\t{actg}\t{bctg}\t{}\t{}\t{}\t{dgmin}\t{dgmax}\t{alow}\t{ahgh}\t{alast}",
                comp as u8, h.band, h.aux as u8
            );
        }
        if ahgh <= *alast {
            return;
        }
        if alow < *alast {
            alow = *alast;
        }
        ahgh -= STEP;
        self.load(actg, bctg, comp);
        let (a, b) = (&self.a.as_ref().unwrap().1, &self.b.as_ref().unwrap().1);
        loop {
            let mut amid = alow + STEP;
            if amid > ahgh {
                amid = ahgh;
                if amid + dgmin < 0 {
                    dgmin = -amid;
                    if dgmin > dgmax {
                        break;
                    }
                }
            }
            // a self tube on or across the main diagonal: no alignment,
            // and the last one's path stays (FG-07, FG-08)
            let straddle = selfish && dgmin <= 0 && dgmax >= 0;
            let (lb, hb) = match (selfish, dgmin > 0, dgmax < 0) {
                (true, true, _) => (dgmin as i32 - 1, -1),
                (true, false, true) => (-1, -(dgmax as i32 + 1)),
                _ => (-1, -1),
            };
            if straddle {
                self.last.abpos = 0;
                self.last.aepos = 0;
            } else {
                self.last = local_alignment(
                    &mut self.work,
                    self.spec,
                    a,
                    b,
                    comp,
                    dgmin as i32,
                    dgmax as i32,
                    amid as i32,
                    lb,
                    hb,
                );
            }
            let p = &self.last;
            let rlen = p.aepos - p.abpos;
            let keep = rlen >= ALIGN_MIN - 50 && (ALIGN_RATE + 0.05) * rlen as f64 >= p.diffs as f64;
            if let Some(log) = &mut self.log {
                let head = format!("C\t{actg}\t{bctg}\t{}\t{dgmin}\t{dgmax}\t{amid}", comp as u8);
                let _ = if straddle {
                    writeln!(
                        log,
                        "{head}\tS\tS\t{}\t{}\t{}\t{}\t{}\t-\t-\t{}",
                        p.abpos, p.aepos, p.bbpos, p.bepos, p.diffs, keep as u8
                    )
                } else {
                    let mut x: u64 = 0xcbf29ce484222325;
                    for &v in &p.trace {
                        x = (x ^ v as u64).wrapping_mul(0x100000001b3);
                    }
                    writeln!(
                        log,
                        "{head}\t{lb}\t{hb}\t{}\t{}\t{}\t{}\t{}\t{}\t{x:016x}\t{}",
                        p.abpos,
                        p.aepos,
                        p.bbpos,
                        p.bepos,
                        p.diffs,
                        p.trace.len(),
                        keep as u8
                    )
                };
            }
            if keep {
                self.kept += 1;
                self.found.push(Rec::new(p));
            }
            let eant = if comp { (alen + blen) - (p.abpos + p.bbpos) as i64 } else { (p.aepos + p.bepos) as i64 };
            alow = if eant <= alow { amid } else { eant };
            if alow >= ahgh {
                break;
            }
        }
        *alast = alow;
    }

    /// The contigs' sequences, A complemented for the reverse strand, kept
    /// while the next pair needs the same, as FastGA keeps them; each with
    /// what FastGA's buffer holds after it.
    fn load(&mut self, actg: u32, bctg: u32, comp: bool) {
        let g = self.g;
        let mut codes = Vec::new();
        if self.a.as_ref().is_none_or(|x| x.0 != (actg, comp)) {
            // A on the reverse strand is complemented in its buffer, so
            // what it leaves there is too
            let tail = self.abuf.load(actg, g.ca[actg as usize].len as i64, |ctg, from, to, out| {
                let c = g.ca[ctg as usize];
                if comp {
                    let len = c.len as i64;
                    g.a.codes_rc(c.seq as usize, c.start + (len - to) as u64, c.start + (len - from) as u64, out);
                } else {
                    g.a.codes(c.seq as usize, c.start + from as u64, c.start + to as u64, out);
                }
            });
            let c = g.ca[actg as usize];
            g.a.codes(c.seq as usize, c.start, c.start + c.len, &mut codes);
            let mut s = Seq::with_tail(&codes, &tail);
            if comp {
                s.complement();
            }
            self.a = Some(((actg, comp), s));
        }
        if self.b.as_ref().is_none_or(|x| x.0 != bctg) {
            let tail = self.bbuf.load(bctg, g.cb[bctg as usize].len as i64, |ctg, from, to, out| {
                let c = g.cb[ctg as usize];
                g.b.codes(c.seq as usize, c.start + from as u64, c.start + to as u64, out);
            });
            let c = g.cb[bctg as usize];
            codes.clear();
            g.b.codes(c.seq as usize, c.start, c.start + c.len, &mut codes);
            self.b = Some((bctg, Seq::with_tail(&codes, &tail)));
        }
    }
}

/// What FastGA's buffer for one genome's contigs holds past the end of the
/// contig in it (FG-24). Each search thread has one per genome, as long as
/// the longest contig and fresh (0s) for each strand, and loads contigs over
/// each other without clearing it (`Get_Contig`): past a contig's closing 4
/// lie its decoder's padding (0s) to the end of its last 4-base byte, then
/// whatever the last contig to reach further left there.
struct Buffer {
    /// the earlier loads that still show past where later ones wrote: the
    /// later, the less far each reached
    loads: Vec<Load>,
    /// positions in the buffer end here (`maxctg + 3`: it starts at -1)
    size: i64,
}

#[derive(Clone, Copy, Debug)]
struct Load {
    ctg: u32,
    len: i64,
    /// the first position it did not write
    end: i64,
}

impl Buffer {
    fn new(longest: i64) -> Buffer {
        Buffer { loads: Vec::new(), size: longest + 3 }
    }

    /// Loads a contig of `len` bases; returns what follows its closing 4,
    /// up to [`TAIL`] bytes or the end of the buffer. `bases(ctg, from, to,
    /// out)` appends positions `from..to` of an earlier contig as it lay in
    /// the buffer.
    fn load(&mut self, ctg: u32, len: i64, mut bases: impl FnMut(u32, i64, i64, &mut Vec<u8>)) -> Vec<u8> {
        // Uncompress_Read writes whole bytes of 4 bases, then the 4
        let end = (4 * ((len - 1).max(0) / 4) + 4).max(len + 1);
        let stop = (len + 1 + TAIL).min(self.size);
        let mut tail = Vec::with_capacity((stop - len - 1).max(0) as usize);
        let mut p = len + 1;
        while p < end.min(stop) {
            tail.push(0);
            p += 1;
        }
        // then each position as the latest load to reach it left it
        let mut i = self.loads.len();
        while p < stop {
            while i > 0 && self.loads[i - 1].end <= p {
                i -= 1;
            }
            let Some(&e) = i.checked_sub(1).map(|i| &self.loads[i]) else {
                // fresh memory
                tail.resize((stop - len - 1) as usize, 0);
                break;
            };
            let upto = e.end.min(stop);
            if p < e.len {
                let q = e.len.min(upto);
                bases(e.ctg, p, q, &mut tail);
                p = q;
            }
            if p == e.len && p < upto {
                tail.push(4);
                p += 1;
            }
            while p < upto {
                tail.push(0);
                p += 1;
            }
        }
        // this load hides those that reached no further
        while self.loads.last().is_some_and(|l| l.end <= end) {
            self.loads.pop();
        }
        self.loads.push(Load { ctg, len, end });
        tail
    }
}

/// FastGA's order of contigs (`Perm`): longest first, in genome order
/// among equals; `rank[c]` is contig `c`'s place in it.
pub(crate) fn ranks(contigs: &[Contig]) -> Vec<u32> {
    let mut order: Vec<u32> = (0..contigs.len() as u32).collect();
    order.sort_by(|&x, &y| contigs[y as usize].len.cmp(&contigs[x as usize].len));
    let mut rank = vec![0; contigs.len()];
    for (i, &c) in order.iter().enumerate() {
        rank[c as usize] = i as u32;
    }
    rank
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Loads contigs of these lengths, contig `c`'s base at `p` being
    /// `(c + p) % 4`, into a buffer for contigs up to `longest`; the tails.
    fn tails(longest: i64, lens: &[i64]) -> Vec<Vec<u8>> {
        let mut b = Buffer::new(longest);
        let mut out = Vec::new();
        for (c, &len) in lens.iter().enumerate() {
            out.push(b.load(c as u32, len, |ctg, from, to, v| {
                assert!(0 <= from && from <= to && to <= lens[ctg as usize]);
                v.extend((from..to).map(|p| ((ctg as i64 + p) % 4) as u8));
            }));
        }
        out
    }

    #[test]
    fn buffer_tails_as_fastga_leaves_them() {
        let t = tails(20, &[20, 9, 15, 10, 9, 5]);
        // fresh: 0s to the end of the buffer (position 22)
        assert_eq!(t[0], [0, 0]);
        // 9 bases fill 3 bytes, so 10 and 11 are padding; then contig 0's
        // bases 12..19, its 4, and fresh memory to the end
        assert_eq!(t[1], [0, 0, 0, 1, 2, 3, 0, 1, 2, 3, 4, 0, 0]);
        // 15 bases end a byte: contig 0's 16..19 (contig 1 reached 12)
        assert_eq!(t[2], [0, 1, 2, 3, 4, 0, 0]);
        // 10 bases: padding at 11, contig 2's 12..14 and its 4, contig 0's
        assert_eq!(t[3], [0, 2, 3, 0, 4, 0, 1, 2, 3, 4, 0, 0]);
        // contig 3 reached no further than this one: as for contig 3
        assert_eq!(t[4], [0, 0, 2, 3, 0, 4, 0, 1, 2, 3, 4, 0, 0]);
        // 5 bases: padding to 8, contig 4's base 8, its 4 and padding, then
        // contig 2's and contig 0's
        assert_eq!(t[5], [0, 0, 0, 4, 0, 0, 2, 3, 0, 4, 0, 1, 2, 3, 4, 0, 0]);
    }

    #[test]
    fn buffer_tail_has_the_4_of_a_contig_one_longer() {
        // 11 bases write to 12, 12 bases to 13 (their 4 at 12)
        let t = tails(20, &[20, 12, 11]);
        assert_eq!(t[2], [4, 1, 2, 3, 0, 1, 2, 3, 4, 0, 0]);
    }

    #[test]
    fn buffer_tail_stops_at_the_buffer_end_and_at_tail() {
        assert!(tails(20, &[20])[0].len() == 2);
        let t = tails(5000, &[5000, 10]);
        assert_eq!(t[1].len(), TAIL as usize);
        assert_eq!(t[1][..5], [0, 0, 1, 2, 3]);
    }
}
