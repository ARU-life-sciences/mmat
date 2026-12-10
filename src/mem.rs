//! Hints about memory: prefetches.
//!
//! Not 2 MB pages: asked for with `madvise(MADV_HUGEPAGE)` on the search's
//! lookup (8% of `place`'s time on the 2,000-piece set), they stalled
//! runs for minutes on farm nodes, where the kernel compacts fragmented
//! memory to find them as the buffer fills (`defrag=madvise`): 5 of 9
//! runs of mmom's scan spent 40 to 312 s in the kernel against 10 s of
//! work, none of 9 without (2026-12-10). Align left them out for the same
//! reason (PLAN.md, stage 3).

/// A hint to bring `x` into the cache (nothing elsewhere than x86-64).
#[inline(always)]
pub(crate) fn prefetch<T>(x: &T) {
    // SAFETY: a prefetch is only a hint: it never faults, whatever the
    // address, and SSE (its instruction set) is part of every x86-64 CPU
    #[cfg(target_arch = "x86_64")]
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(x as *const T as *const i8);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = x;
}
