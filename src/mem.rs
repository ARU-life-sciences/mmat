//! Hints about memory: 2 MB pages, and prefetches.

/// Asks Linux to back `v`'s buffer with 2 MB pages (before it is filled):
/// the scan reads the lookup at random, and with 4 kB pages most of those
/// reads miss the TLB as well as the cache (8% of `place`'s time on the
/// 2,000-piece set).
pub(crate) fn huge_pages<T>(v: &[T]) {
    #[cfg(target_os = "linux")]
    {
        const HUGE: usize = 1 << 21;
        let start = v.as_ptr() as usize;
        let end = start + std::mem::size_of_val(v);
        let (a, e) = (start.next_multiple_of(HUGE), end / HUGE * HUGE);
        if e > a {
            // SAFETY: madvise only gives advice about pages inside `v`'s
            // buffer, which stays allocated; it changes no contents
            unsafe {
                libc::madvise(a as *mut libc::c_void, e - a, libc::MADV_HUGEPAGE);
            }
        }
    }
    #[cfg(not(target_os = "linux"))]
    let _ = v;
}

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
