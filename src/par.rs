//! Threads, and the driver that runs work on many threads but hands the
//! results back in a fixed order, so output is the same at any thread
//! count; and one that runs items of known sizes within a memory limit.

use std::collections::{BTreeMap, VecDeque};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Condvar, Mutex};

use crate::Result;

/// The number of threads used when an options struct says 0:
/// `$LSB_DJOB_NUMPROC` (the cores an LSF job was given) if set, otherwise
/// every core.
pub fn default_threads() -> usize {
    std::env::var("LSB_DJOB_NUMPROC")
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
}

/// `threads`, or [`default_threads`] for 0.
#[allow(dead_code)] // search and align use these from stage 4 on
pub(crate) fn resolve(threads: usize) -> usize {
    if threads == 0 { default_threads() } else { threads }
}

/// Runs `work` on each item on `threads` threads (each with its own state
/// from `init`) and passes the results to `each` on the calling thread, in
/// the items' order.
///
/// `each` returning `Ok(false)` stops the run early. The first error in
/// item order, from `work` or `each`, stops it and is returned; nothing
/// after it is passed on, so a run fails the same way at any thread count.
/// At most four items per thread are in flight, so memory stays bounded
/// however many items there are. With one thread everything runs on the
/// calling thread.
#[allow(dead_code)]
pub(crate) fn ordered<I, T, S, N, W, E>(threads: usize, items: I, init: N, work: W, each: E) -> Result<()>
where
    I: Iterator + Send,
    I::Item: Send,
    T: Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, I::Item) -> Result<T> + Sync,
    E: FnMut(T) -> Result<bool>,
{
    ordered_window(threads, 4, items, init, work, each)
}

/// [`ordered`] with at most `per_thread` items per thread in flight: more
/// keeps threads busy past an item that takes much longer than the rest,
/// at the cost of holding more results.
pub(crate) fn ordered_window<I, T, S, N, W, E>(
    threads: usize,
    per_thread: usize,
    items: I,
    init: N,
    work: W,
    mut each: E,
) -> Result<()>
where
    I: Iterator + Send,
    I::Item: Send,
    T: Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, I::Item) -> Result<T> + Sync,
    E: FnMut(T) -> Result<bool>,
{
    let threads = resolve(threads);
    if threads == 1 {
        let mut st = init();
        for x in items {
            if !each(work(&mut st, x)?)? {
                break;
            }
        }
        return Ok(());
    }
    let window = threads * per_thread.max(1);
    // a worker takes a token before an item, and the token comes back when
    // the item's result has been passed on: so at most `window` items are
    // out, the result channel (as big) never blocks a sender, and the item
    // the consumer waits for has always been taken or can be
    let (tok_tx, tok_rx) = sync_channel::<()>(window);
    for _ in 0..window {
        tok_tx.send(()).expect("the channel holds the window");
    }
    let tok_rx = Mutex::new(tok_rx);
    let (res_tx, res_rx) = sync_channel::<(u64, Result<T>)>(window);
    let src = Mutex::new((0u64, items));
    let stop = AtomicBool::new(false);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            let res_tx = res_tx.clone();
            let (tok_rx, src, stop, init, work) = (&tok_rx, &src, &stop, &init, &work);
            sc.spawn(move || {
                let mut st = init();
                loop {
                    if stop.load(Ordering::Relaxed) || tok_rx.lock().unwrap().recv().is_err() {
                        return;
                    }
                    let next = {
                        let mut g = src.lock().unwrap();
                        let (n, it) = &mut *g;
                        it.next().map(|x| {
                            *n += 1;
                            (*n - 1, x)
                        })
                    };
                    let Some((i, x)) = next else { return };
                    if res_tx.send((i, work(&mut st, x))).is_err() {
                        return;
                    }
                }
            });
        }
        drop(res_tx);
        // the consumer owns the token sender and the result receiver, and
        // drops both when it returns, which ends any worker still waiting
        let mut consume = move || -> Result<()> {
            let mut held = BTreeMap::new();
            let mut want = 0u64;
            for (i, r) in res_rx.iter() {
                held.insert(i, r);
                while let Some(r) = held.remove(&want) {
                    want += 1;
                    if !each(r?)? {
                        return Ok(());
                    }
                    let _ = tok_tx.send(());
                }
            }
            Ok(())
        };
        let r = consume();
        stop.store(true, Ordering::Relaxed);
        r
    })
}

/// Runs `work(thread, item)` on items of known sizes on `threads` threads,
/// with at most `limit` of the items' sizes at work at once (an item
/// bigger than that alone): the biggest first, and the smallest that fits
/// while the biggest left waits for room. `thread` (0 to `threads - 1`)
/// says which thread runs the item. Results go to `each` on the calling
/// thread as they come, in no particular order, so they should be small;
/// the first error stops the run.
pub(crate) fn sized<T, W, E>(threads: usize, items: Vec<(usize, u64)>, limit: u64, work: W, mut each: E) -> Result<()>
where
    T: Send,
    W: Fn(usize, usize) -> Result<T> + Sync,
    E: FnMut(T) -> Result<()>,
{
    let mut items = items;
    items.sort_by_key(|&(i, size)| (std::cmp::Reverse(size), i));
    if threads <= 1 {
        for (i, _) in items {
            each(work(0, i)?)?;
        }
        return Ok(());
    }
    struct Queue {
        left: VecDeque<(usize, u64)>,
        used: u64,
        stop: bool,
    }
    let queue = Mutex::new(Queue { left: items.into(), used: 0, stop: false });
    let room = Condvar::new();
    let (tx, rx) = channel::<Result<T>>();
    std::thread::scope(|sc| {
        for t in 0..threads {
            let tx = tx.clone();
            let (queue, room, work) = (&queue, &room, &work);
            sc.spawn(move || {
                loop {
                    let (i, size) = {
                        let mut q = queue.lock().unwrap();
                        loop {
                            if q.stop {
                                return;
                            }
                            let used = q.used;
                            let fits = |s: u64| used == 0 || used + s <= limit;
                            let pick = match (q.left.front(), q.left.back()) {
                                (None, _) => return,
                                (Some(&(i, s)), _) if fits(s) => q.left.pop_front().map(|_| (i, s)),
                                (_, Some(&(i, s))) if fits(s) => q.left.pop_back().map(|_| (i, s)),
                                _ => None,
                            };
                            if let Some((i, s)) = pick {
                                q.used += s;
                                break (i, s);
                            }
                            q = room.wait(q).unwrap();
                        }
                    };
                    let r = work(t, i);
                    {
                        let mut q = queue.lock().unwrap();
                        q.used -= size;
                        q.stop |= r.is_err();
                    }
                    room.notify_all();
                    if tx.send(r).is_err() {
                        return;
                    }
                }
            });
        }
        drop(tx);
        let mut out = Ok(());
        for r in rx.iter() {
            if let Err(e) = r.and_then(&mut each) {
                out = Err(e);
                break;
            }
        }
        if out.is_err() {
            queue.lock().unwrap().stop = true;
            room.notify_all();
        }
        out
    })
}

/// Sorts `v` in place on up to `threads` threads with zero heap allocation,
/// falling back to `sort_unstable` once slices are cache-sized or recursion
/// reaches the introsort depth limit.
pub(crate) fn sort_unstable<T: Ord + Send>(v: &mut [T], threads: usize) {
    let depth = 2 * (usize::BITS - v.len().leading_zeros());
    sort_rec(v, threads, depth);
}

fn sort_rec<T: Ord + Send>(mut v: &mut [T], threads: usize, mut depth: u32) {
    while threads > 1 && v.len() >= 32_768 && depth > 0 {
        depth -= 1;
        let n = v.len();
        let s = n / 9;
        let med3 = |v: &[T], a: usize, b: usize, c: usize| {
            if v[a] < v[b] {
                if v[b] < v[c] { b } else if v[a] < v[c] { c } else { a }
            } else if v[a] < v[c] {
                a
            } else if v[b] < v[c] {
                c
            } else {
                b
            }
        };
        let p0 = med3(v, 0, s, 2 * s);
        let p1 = med3(v, 3 * s + 1, 4 * s, 5 * s);
        let p2 = med3(v, 6 * s, 7 * s, n - 1);
        let piv = med3(v, p0, p1, p2);
        v.swap(0, piv);
        // 3-way partition around v[0]: handles heavy duplicate runs in O(n)
        let (mut lt, mut i, mut gt) = (1usize, 1usize, n);
        while i < gt {
            match v[i].cmp(&v[0]) {
                std::cmp::Ordering::Less => {
                    v.swap(lt, i);
                    lt += 1;
                    i += 1;
                }
                std::cmp::Ordering::Equal => i += 1,
                std::cmp::Ordering::Greater => {
                    gt -= 1;
                    v.swap(i, gt);
                }
            }
        }
        v.swap(0, lt - 1);
        let (left, rest) = v.split_at_mut(lt - 1);
        let (_, right) = rest.split_at_mut(gt - (lt - 1));
        match (left.is_empty(), right.is_empty()) {
            (true, true) => return,
            (false, true) => v = left,
            (true, false) => v = right,
            (false, false) => {
                let tot = left.len() + right.len();
                let tl = ((threads * left.len()) / tot).clamp(1, threads - 1);
                let tr = threads - tl;
                std::thread::scope(|sc| {
                    sc.spawn(|| sort_rec(left, tl, depth));
                    sort_rec(right, tr, depth);
                });
                return;
            }
        }
    }
    v.sort_unstable();
}

/// Stably sorts `v` by `key` in parallel when `threads > 1` and `v` is large.
pub(crate) fn sort_by_key<T: Send, K: Ord + Send>(
    v: &mut [T],
    threads: usize,
    key: impl Fn(&T) -> K + Sync,
) {
    if threads <= 1 || v.len() < 32_768 {
        v.sort_by_key(key);
        return;
    }
    let n = v.len();
    let mut ord: Vec<(K, usize)> = (0..n).map(|i| (key(&v[i]), i)).collect();
    sort_unstable(&mut ord, threads);
    for i in 0..n {
        let mut cur = i;
        while ord[cur].1 != i {
            let src = ord[cur].1;
            v.swap(cur, src);
            ord[cur].1 = cur;
            cur = src;
        }
        ord[cur].1 = cur;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;
    use std::sync::atomic::AtomicU64;

    #[test]
    fn sized_runs_each_item_once_within_the_limit() {
        // sizes 1..=40, a limit of 50, and one item (999) over it
        let mut items: Vec<(usize, u64)> = (1..=40).map(|i| (i, i as u64)).collect();
        items.push((0, 999));
        for threads in [1, 2, 4, 8] {
            let (used, most) = (AtomicU64::new(0), AtomicU64::new(0));
            let mut seen = Vec::new();
            sized(
                threads,
                items.clone(),
                50,
                |t, i| {
                    assert!(t < threads.max(1));
                    let size = items.iter().find(|x| x.0 == i).unwrap().1;
                    let now = used.fetch_add(size, Ordering::SeqCst) + size;
                    most.fetch_max(if size > 50 { 0 } else { now }, Ordering::SeqCst);
                    assert!(size <= 50 || now == size, "an item over the limit runs alone");
                    std::thread::sleep(std::time::Duration::from_micros(200));
                    used.fetch_sub(size, Ordering::SeqCst);
                    Ok(i)
                },
                |i| {
                    seen.push(i);
                    Ok(())
                },
            )
            .unwrap();
            seen.sort_unstable();
            assert_eq!(seen, (0..=40).collect::<Vec<_>>(), "{threads} threads");
            assert!(most.load(Ordering::SeqCst) <= 50, "{threads} threads");
        }
    }

    #[test]
    fn sized_stops_on_an_error() {
        for threads in [1, 3] {
            let items: Vec<(usize, u64)> = (0..100).map(|i| (i, 1)).collect();
            let r = sized(
                threads,
                items,
                10,
                |_, i| if i == 7 { Err(Error::Invalid("seven".into())) } else { Ok(i) },
                |_| Ok(()),
            );
            assert!(matches!(r, Err(Error::Invalid(m)) if m == "seven"));
        }
    }

    #[test]
    fn same_order_at_any_thread_count() {
        for threads in [1, 2, 3, 8, 16] {
            let mut got = Vec::new();
            ordered(
                threads,
                0..1000u64,
                || 0u64,
                |calls, x| {
                    *calls += 1;
                    // uneven work, so results finish out of order
                    let mut h = x;
                    for _ in 0..(x * 7919 % 500) {
                        h = h.wrapping_mul(6364136223846793005).wrapping_add(1);
                    }
                    Ok((x, h))
                },
                |r| {
                    got.push(r);
                    Ok(true)
                },
            )
            .unwrap();
            assert_eq!(got.len(), 1000);
            assert!(got.iter().enumerate().all(|(i, &(x, _))| x == i as u64), "{threads} threads");
        }
    }

    #[test]
    fn stops_early_and_on_the_first_error_in_order() {
        for threads in [1, 4] {
            let mut n = 0;
            ordered(threads, 0..100_000u32, || (), |_, x| Ok(x), |_| {
                n += 1;
                Ok(n < 10)
            })
            .unwrap();
            assert_eq!(n, 10);

            let mut seen = Vec::new();
            let e = ordered(
                threads,
                0..1000u32,
                || (),
                |_, x| if x == 300 || x == 200 { Err(Error::invalid(format!("item {x}"))) } else { Ok(x) },
                |x| {
                    seen.push(x);
                    Ok(true)
                },
            )
            .unwrap_err();
            assert_eq!(e.to_string(), "item 200");
            assert_eq!(seen, (0..200).collect::<Vec<_>>());
        }
    }

    #[test]
    fn parallel_sort_matches_std() {
        let mut x = 0xfeed_face_cafe_beefu64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for n in [0, 1, 17, 40_000, 150_000] {
            let base: Vec<u64> = (0..n).map(|i| if i % 7 == 0 { 42 } else { next() % 50_000 }).collect();
            let mut want = base.clone();
            want.sort_unstable();
            for t in [1, 2, 4, 20] {
                let mut got = base.clone();
                sort_unstable(&mut got, t);
                assert_eq!(got, want, "n={n} t={t}");

                let mut pairs: Vec<(u64, usize)> = base.iter().copied().enumerate().map(|(i, k)| (k / 8, i)).collect();
                let mut want_p = pairs.clone();
                want_p.sort_by_key(|p| p.0);
                sort_by_key(&mut pairs, t, |p| p.0);
                assert_eq!(pairs, want_p, "stable n={n} t={t}");
            }
        }
    }
}
