//! Threads, and the driver that runs work on many threads but hands the
//! results back in a fixed order, so output is the same at any thread
//! count.

use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::sync_channel;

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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;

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
}
