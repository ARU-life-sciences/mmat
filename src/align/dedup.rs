//! FastGA's removal of duplicate alignments (FastGA.c:2597-2880), within
//! the alignments of one contig pair and strand.
//!
//! The alignments are sorted by where they start on A, ties in the order
//! found, and gone through twice, each time from the last to the first,
//! against those that start after it while their A intervals overlap:
//!
//! 1. Two with the same start (on A and B), or the same end, are one: the
//!    longer one is kept, and of two with the same ends the one found
//!    first (FG-09).
//! 2. Two whose B intervals overlap too are compared at each multiple of
//!    100 on A where both have a trace point ([`entwine`]). If they are at
//!    the same B position at one, they are fused there: the first takes the
//!    second's path from the last such point on, and its differences
//!    become the sum of the trace's. If they never meet or cross, the
//!    shorter one is dropped if it lies within 10 bases of the other at
//!    each end (`BOX_ELIM`). An alignment dropped this way still goes on
//!    to be compared with the later ones (FG-10).
//!
//! Traces are kept as FastGA keeps them, in bytes (`Compress_TraceTo8`),
//! where values over 255 would wrap (FG-15), or with the fixes whole.
//!
//! With the fixes ([`Fixes`]), of two with the same ends the one with fewer
//! differences is kept (FG-09; the first found on a tie), an alignment
//! dropped as boxed in goes no further (FG-10), and [`entwine`]
//! interpolates a partial trace interval by its true length (FG-11).

use super::fixes::Fixes;

/// FastGA's trace spacing on A (`TSPACE`).
const TSPACE: i64 = 100;
/// `BOX_FUZZ`.
const BOX_FUZZ: i64 = 10;

/// An alignment as FastGA keeps it for this step.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Rec {
    pub abpos: i64,
    pub aepos: i64,
    pub bbpos: i64,
    pub bepos: i64,
    pub diffs: i64,
    /// differences and B bases per 100-base A interval
    pub trace: Vec<u16>,
}

impl Rec {
    /// The record of a local alignment's path: its trace whole if `whole`
    /// (FG-15 fixed), else to bytes as FastGA's, wrapping past 255.
    pub(crate) fn new(p: &super::wave::Path, whole: bool) -> Rec {
        Rec {
            abpos: p.abpos,
            aepos: p.aepos,
            bbpos: p.bbpos,
            bepos: p.bepos,
            diffs: p.diffs,
            trace: if whole { p.trace.clone() } else { p.trace.iter().map(|&x| x as u8 as u16).collect() },
        }
    }
}

/// What the removal did: alignments dropped in the first pass (`same`), of
/// those with the same ends how many had different differences (FG-09),
/// fusions, alignments dropped as boxed in (`boxed`), and steps taken by an
/// alignment already dropped (FG-10).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Events {
    pub same: u32,
    pub fg09: u32,
    pub fused: u32,
    pub boxed: u32,
    pub fg10: u32,
}

impl Events {
    pub(crate) fn add(&mut self, o: &Events) {
        self.same += o.same;
        self.fg09 += o.fg09;
        self.fused += o.fused;
        self.boxed += o.boxed;
        self.fg10 += o.fg10;
    }
}

/// The call log's lines for a contig pair and strand (`bench/fastga_calls.sh`):
/// one per alignment left (L: end points, differences, trace length and an
/// FNV-1a hash of the trace's bytes), then the counts (D: before, after,
/// and the [`Events`]).
pub(crate) fn log_left(log: &mut Vec<u8>, (actg, bctg, comp): (u32, u32, bool), before: usize, left: &[Rec], ev: &Events) {
    use std::io::Write;
    let comp = comp as u8;
    for r in left {
        let mut x: u64 = 0xcbf29ce484222325;
        for &v in &r.trace {
            x = (x ^ v as u64).wrapping_mul(0x100000001b3);
        }
        let _ = writeln!(
            log,
            "L\t{actg}\t{bctg}\t{comp}\t{}\t{}\t{}\t{}\t{}\t{}\t{x:016x}",
            r.abpos,
            r.aepos,
            r.bbpos,
            r.bepos,
            r.diffs,
            r.trace.len()
        );
    }
    let _ = writeln!(
        log,
        "D\t{actg}\t{bctg}\t{comp}\t{before}\t{}\t{}\t{}\t{}\t{}\t{}",
        left.len(),
        ev.same,
        ev.fg09,
        ev.fused,
        ev.boxed,
        ev.fg10
    );
}

/// The alignments that are left, in FastGA's order (by A start, ties in
/// the order found).
pub(crate) fn dedup(mut recs: Vec<Rec>, ev: &mut Events, fix: Fixes) -> Vec<Rec> {
    // stable, as glibc's qsort (a merge sort) is
    recs.sort_by_key(|r| r.abpos);
    let n = recs.len();
    let mut gone = vec![false; n];

    for j in (0..n).rev() {
        for k in j + 1..n {
            let (o, w) = (&recs[j], &recs[k]);
            if o.aepos <= w.abpos {
                break;
            }
            if gone[k] {
                continue;
            }
            // which goes: the other, or o (which ends the comparisons)
            let drop_w = if o.abpos == w.abpos && o.bbpos == w.bbpos {
                if o.aepos == w.aepos && o.bepos == w.bepos {
                    if o.diffs != w.diffs {
                        ev.fg09 += 1;
                    }
                    // FastGA compares o's differences with w's end (FG-09)
                    if fix.fg09 { o.diffs <= w.diffs } else { o.diffs < w.aepos }
                } else {
                    o.aepos > w.aepos
                }
            } else if o.aepos == w.aepos && o.bepos == w.bepos {
                o.abpos < w.abpos
            } else {
                continue;
            };
            ev.same += 1;
            if drop_w {
                gone[k] = true;
            } else {
                gone[j] = true;
                break;
            }
        }
    }

    for j in (0..n).rev() {
        if gone[j] {
            continue;
        }
        for k in j + 1..n {
            let (head, tail) = recs.split_at_mut(k);
            let (o, w) = (&mut head[j], &tail[0]);
            if o.aepos <= w.abpos {
                break;
            }
            if gone[k] {
                continue;
            }
            if o.bepos <= w.bbpos || o.bbpos >= w.bepos {
                continue;
            }
            let (dist, at) = entwine(o, w, fix.fg11);
            if let Some(at) = at {
                // fuse at the last trace point the two share
                ev.fused += 1;
                if gone[j] {
                    ev.fg10 += 1;
                }
                let ocut = 2 * (((at - o.abpos) - 1) / TSPACE + 1);
                let wcut = 2 * (((at - w.abpos) - 1) / TSPACE + 1);
                let mut t = o.trace[..ocut as usize].to_vec();
                t.extend_from_slice(&w.trace[wcut as usize..]);
                o.diffs = t.iter().step_by(2).map(|&d| d as i64).sum();
                o.trace = t;
                o.aepos = w.aepos;
                o.bepos = w.bepos;
                gone[k] = true;
                continue;
            }
            if dist != 0 {
                if (o.aepos - o.abpos) + BOX_FUZZ >= w.aepos - w.abpos {
                    if w.aepos <= o.aepos + BOX_FUZZ && w.bbpos >= o.bbpos - BOX_FUZZ && w.bepos <= o.bepos + BOX_FUZZ {
                        ev.boxed += 1;
                        if gone[j] {
                            ev.fg10 += 1;
                        }
                        gone[k] = true;
                    }
                } else if o.aepos <= w.aepos + BOX_FUZZ
                    && o.bbpos >= w.bbpos - BOX_FUZZ
                    && o.bepos <= w.bepos + BOX_FUZZ
                    && o.abpos >= w.abpos - BOX_FUZZ
                {
                    ev.boxed += 1;
                    if gone[j] {
                        ev.fg10 += 1;
                    }
                    // and o goes on (FG-10)
                    gone[j] = true;
                    if fix.fg10 {
                        break;
                    }
                }
            }
        }
    }

    recs.into_iter().zip(gone).filter(|x| !x.1).map(|x| x.0).collect()
}

/// How two alignments that overlap on A, `j` starting first, lie against
/// each other (FastGA's `entwine`): B's distance between them at the start
/// of their overlap, each trace point inside it and its end, as the
/// closest signed distance (0 if they meet or cross), and the last trace
/// point inside, if any, where they are at the same B position. The
/// overlap's ends are interpolated from 100-base intervals even where an
/// alignment's interval is shorter (FG-11), unless `fg11`: then from each
/// interval's true ends.
fn entwine(j: &Rec, k: &Rec, fg11: bool) -> (i64, Option<i64>) {
    let (jt, kt) = (&j.trace, &k.trace);
    // the indices stay inside both traces (FastGA would read the next
    // record's bytes); 0 rather than a panic if one ever does not
    let at = |t: &[u16], i: i64| {
        debug_assert!((i as usize) < t.len(), "entwine reads past a trace");
        t.get(i as usize).map_or(0, |&x| x as i64)
    };
    let mut place = None;
    let mut y2 = j.bbpos;
    let mut b2 = k.bbpos;
    let jp = j.abpos / TSPACE;
    let kp = k.abpos / TSPACE;
    let mut ac = kp * TSPACE;
    let mut ji = 1 + 2 * (kp - jp);
    let mut ki = 1;
    let mut i = 1;
    while i < ji {
        y2 += at(jt, i);
        i += 2;
    }
    // B's bases over part of an interval of r's from `s` to `e` on A: from
    // its start to `x`
    let part = |t: &[u16], i: i64, r: &Rec, s: i64, x: i64| {
        let (s, e) = (s.max(r.abpos), (s + TSPACE).min(r.aepos));
        if e > s { (at(t, i) * (x - s)) / (e - s) } else { 0 }
    };
    let yp = if fg11 {
        y2 + part(jt, ji, j, ac, k.abpos)
    } else if ji == 1 {
        y2 + (at(jt, ji) * (k.abpos - j.abpos)) / (ac + TSPACE - j.abpos)
    } else {
        y2 + (at(jt, ji) * (k.abpos - ac)) / TSPACE
    };
    let mut min = b2 - yp;
    let closer = |min: &mut i64, i: i64| {
        if *min < 0 && *min < i {
            *min = if i >= 0 { 0 } else { i };
        } else if *min > 0 && *min > i {
            *min = if i <= 0 { 0 } else { i };
        }
    };
    let ae = j.aepos.min(k.aepos);
    ac += TSPACE;
    while ac < ae {
        y2 += at(jt, ji);
        b2 += at(kt, ki);
        ji += 2;
        ki += 2;
        let i = b2 - y2;
        closer(&mut min, i);
        if i == 0 {
            place = Some(ac);
        }
        ac += TSPACE;
    }
    ac -= TSPACE;
    if fg11 {
        if ae == j.aepos {
            y2 = j.bepos;
            b2 += part(kt, ki, k, ac, ae);
        } else {
            b2 = k.bepos;
            y2 += part(jt, ji, j, ac, ae);
        }
    } else if ae == j.aepos {
        y2 = j.bepos;
        b2 += if k.aepos >= ac {
            (at(kt, ki) * (ae - ac)) / TSPACE
        } else {
            (at(kt, ki) * (ae - ac)) / (k.aepos - ac)
        };
    } else {
        b2 = k.bepos;
        y2 += if j.aepos >= ac {
            (at(jt, ji) * (ae - ac)) / TSPACE
        } else {
            (at(jt, ji) * (ae - ac)) / (j.aepos - ac)
        };
    }
    closer(&mut min, b2 - y2);
    (min, place)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    fn rec(abpos: i64, aepos: i64, bbpos: i64, bepos: i64, diffs: i64, trace: &[u16]) -> Rec {
        Rec { abpos, aepos, bbpos, bepos, diffs, trace: trace.to_vec() }
    }

    /// FG-09: of two alignments with the same ends, the one found first is
    /// kept, whatever their differences.
    #[test]
    fn same_ends_keep_the_first_found() {
        let a = rec(0, 150, 0, 150, 9, &[5, 100, 4, 50]);
        let b = rec(0, 150, 0, 150, 7, &[3, 100, 4, 50]);
        let mut ev = Events::default();
        assert_eq!(dedup(vec![a.clone(), b.clone()], &mut ev, Fixes::NONE), vec![a]);
        assert_eq!(ev, Events { same: 1, fg09: 1, ..Default::default() });
        let mut ev = Events::default();
        assert_eq!(dedup(vec![b.clone(), rec(0, 150, 0, 150, 9, &[5, 100, 4, 50])], &mut ev, Fixes::NONE), vec![b]);
    }

    /// FG-15 fixed: a trace value over 255 is kept whole; FastGA keeps a
    /// byte of it. Fused, the differences add up the true values.
    #[test]
    fn fg15_trace_values_kept_whole() {
        let p = super::super::wave::Path { abpos: 0, aepos: 200, bbpos: 0, bepos: 400, diffs: 210, trace: vec![10, 300, 200, 100] };
        assert_eq!(Rec::new(&p, true).trace, [10, 300, 200, 100]);
        assert_eq!(Rec::new(&p, false).trace, [10, 44, 200, 100]);
        // o's first interval and w's second, fused at A 100, B 300
        let o = rec(0, 150, 0, 350, 260, &[10, 300, 250, 50]);
        let w = rec(50, 200, 150, 400, 250, &[200, 150, 50, 100]);
        let mut ev = Events::default();
        let left = dedup(vec![o, w], &mut ev, Fixes::ALL);
        assert_eq!(ev.fused, 1);
        assert_eq!((left.len(), left[0].diffs, &left[0].trace[..]), (1, 60, &[10, 300, 50, 100][..]));
    }

    /// FG-09 fixed: of two alignments with the same ends the one with fewer
    /// differences is kept, the first found on a tie.
    #[test]
    fn fg09_same_ends_keep_fewer_differences() {
        let a = rec(0, 150, 0, 150, 9, &[5, 100, 4, 50]);
        let b = rec(0, 150, 0, 150, 7, &[3, 100, 4, 50]);
        let mut ev = Events::default();
        assert_eq!(dedup(vec![a.clone(), b.clone()], &mut ev, Fixes::ALL), vec![b.clone()]);
        assert_eq!(dedup(vec![b.clone(), a.clone()], &mut ev, Fixes::ALL), vec![b.clone()]);
        let c = rec(0, 150, 0, 150, 7, &[4, 100, 3, 50]);
        assert_eq!(dedup(vec![b.clone(), c.clone()], &mut ev, Fixes::ALL), vec![b.clone()]);
        assert_eq!(dedup(vec![c.clone(), b], &mut ev, Fixes::ALL), vec![c]);
    }

    /// FG-10: o (A 95..300) lies within w (A 100..400) and goes; FastGA's o
    /// then still boxes in x (A 101..290), which w does not (x starts 14
    /// bases before w on B). Fixed, x stays.
    #[test]
    fn fg10_boxed_alignment_goes_no_further() {
        let o = rec(95, 300, 990, 1195, 0, &[0, 5, 0, 100, 0, 100]);
        let w = rec(100, 400, 1000, 1300, 0, &[0, 100, 0, 100, 0, 100]);
        let x = rec(101, 290, 986, 1175, 0, &[0, 99, 0, 90]);
        let mut ev = Events::default();
        assert_eq!(dedup(vec![o.clone(), w.clone(), x.clone()], &mut ev, Fixes::NONE), vec![w.clone()]);
        assert_eq!(ev, Events { boxed: 2, fg10: 1, ..Default::default() });
        let mut ev = Events::default();
        assert_eq!(dedup(vec![o, w.clone(), x.clone()], &mut ev, Fixes::ALL), vec![w, x]);
        assert_eq!(ev, Events { boxed: 1, ..Default::default() });
    }

    /// FG-11: k (A 210..259) runs one base above j (A 0..250) on B, within
    /// j's last, half-length interval. FastGA interpolates j's position at
    /// k's start and k's at j's end as if the interval were 100 bases from
    /// 200, finds them crossing and keeps both; by the intervals' true ends
    /// they never meet, so k is boxed in and goes.
    #[test]
    fn fg11_partial_intervals_by_their_true_length() {
        let j = rec(0, 250, 0, 250, 0, &[0, 100, 0, 100, 0, 50]);
        let k = rec(210, 259, 211, 260, 0, &[0, 49]);
        assert_eq!(entwine(&j, &k, false), (0, None));
        assert_eq!(entwine(&j, &k, true), (1, None));
        let mut ev = Events::default();
        assert_eq!(dedup(vec![j.clone(), k.clone()], &mut ev, Fixes::NONE).len(), 2);
        assert_eq!(dedup(vec![j.clone(), k], &mut ev, Fixes::ALL), vec![j]);
    }

    /// Two alignments at the same B position on a multiple of 100 of A are
    /// fused there: the first's trace to that point, the second's after it,
    /// differences summed from the trace.
    #[test]
    fn paths_that_meet_on_a_trace_point_are_fused() {
        // o: A 50..350, B 1000 + its trace; at A 100, 200 and 300 it is at
        // B 1050, 1150, 1250. w: A 120..480, at A 200 B 1150 (as o), 300
        // B 1260, 400 B 1360.
        let o = rec(50, 350, 1000, 1300, 6, &[1, 50, 2, 100, 2, 100, 1, 50]);
        let w = rec(120, 480, 1070, 1440, 9, &[3, 80, 2, 110, 3, 100, 1, 80]);
        let mut ev = Events::default();
        let left = dedup(vec![w, o], &mut ev, Fixes::NONE);
        assert_eq!(ev, Events { fused: 1, ..Default::default() });
        assert_eq!(left, vec![rec(50, 480, 1000, 1440, 1 + 2 + 2 + 3 + 1, &[1, 50, 2, 100, 2, 110, 3, 100, 1, 80])]);
    }

    fn gz(name: &str) -> String {
        let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/align").join(name);
        let mut s = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap()).read_to_string(&mut s).unwrap();
        s
    }

    /// A block's name, a contig pair and strand, FastGA's list before
    /// removal and its log of what was left.
    type List = (String, (u32, u32, bool), Vec<Rec>, String);

    /// FastGA's lists before removal (P lines, in the order found) from a
    /// call log, by block and contig pair, with its log of what was left (L
    /// and D lines).
    fn lists(log: &str) -> Vec<List> {
        let mut out: Vec<List> = Vec::new();
        for block in log.split('>').skip(1) {
            let (name, lines) = block.split_once('\n').unwrap();
            let mut by: std::collections::BTreeMap<(u32, u32, bool), (Vec<Rec>, String)> = Default::default();
            for line in lines.lines() {
                let f: Vec<&str> = line.split('\t').collect();
                if !matches!(f[0], "P" | "L" | "D") {
                    continue;
                }
                let key = (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3] == "1");
                let e = by.entry(key).or_default();
                if f[0] == "P" {
                    let n = |i: usize| f[i].parse::<i64>().unwrap();
                    let trace = f[9].split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect();
                    e.0.push(Rec { abpos: n(4), aepos: n(5), bbpos: n(6), bepos: n(7), diffs: n(8), trace });
                } else {
                    e.1 += line;
                    e.1 += "\n";
                }
            }
            out.extend(by.into_iter().filter(|x| !x.1.0.is_empty()).map(|(k, (r, l))| (name.to_string(), k, r, l)));
        }
        out
    }

    /// FastGA's own lists before removal, where it fused alignments or
    /// FG-10 happened (from the test genomes and from napi, pieris,
    /// napiself and the bats, `bench/fastga_calls.sh`): mmat leaves the
    /// same alignments, with the same traces, and counts the same.
    #[test]
    fn fastga_lists_lose_the_same() {
        let mut all = Events::default();
        let mut n = 0;
        for file in ["fastga_calls.txt.gz", "fastga_dedup.txt.gz"] {
            for (name, key, recs, want) in lists(&gz(file)) {
                let before = recs.len();
                let mut ev = Events::default();
                let left = dedup(recs, &mut ev, Fixes::NONE);
                let mut got = Vec::new();
                log_left(&mut got, key, before, &left, &ev);
                assert_eq!(String::from_utf8(got).unwrap(), want, "{file} {name} {key:?}");
                all.add(&ev);
                n += 1;
            }
        }
        // the lists reach every kind of removal
        assert!(n > 1 && all.same > 0 && all.fg09 > 0 && all.fused > 0 && all.boxed > 0 && all.fg10 > 0, "{n} {all:?}");
    }
}
