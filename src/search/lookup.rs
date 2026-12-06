//! Seed words and the lookup table of the queries' words.

/// A seed word: a template of `len` bases of which the positions marked
/// `true` must match. Contiguous words mark them all.
#[derive(Clone, Debug)]
pub(crate) struct Word {
    pub len: usize,
    /// (mask, shift) pairs that gather the cared-for bases of a window of
    /// `len` bases (2 bits each, last base lowest) into the key, as BLAST's
    /// `DiscontigIndex_*` functions do
    terms: Vec<(u64, u32)>,
    /// key bits: 2 per cared-for base
    pub key_bits: u32,
}

impl Word {
    /// A word from a template such as `"101101100101101101"` (1: the base
    /// must match).
    pub fn template(t: &str) -> Word {
        let len = t.len();
        let care: Vec<bool> = t.bytes().map(|b| b == b'1').collect();
        // window bit positions: base l (from the left) at bits 2*(len-1-l)
        let mut terms = Vec::new();
        let mut out_bit = 0u32;
        let mut r = 0; // from the right
        while r < len {
            if !care[len - 1 - r] {
                r += 1;
                continue;
            }
            let start = r;
            while r < len && care[len - 1 - r] {
                r += 1;
            }
            let n = (r - start) as u32;
            let mask = ((1u64 << (2 * n)) - 1) << (2 * start);
            // shift right by (2*start - out_bit)
            terms.push((mask, 2 * start as u32 - out_bit));
            out_bit += 2 * n;
        }
        Word { len, terms, key_bits: out_bit }
    }

    /// A contiguous word of `len` bases (megablast's words).
    #[allow(dead_code)] // for --task megablast
    pub fn contiguous(len: usize) -> Word {
        Word::template(&"1".repeat(len))
    }

    /// The key of a window of `len` bases (2 bits each, last base lowest).
    #[inline]
    pub fn key(&self, window: u64) -> u32 {
        let mut k = 0u64;
        for &(mask, shift) in &self.terms {
            k |= (window & mask) >> shift;
        }
        k as u32
    }

    /// Mask for a window of `len` bases.
    #[inline]
    pub fn window_mask(&self) -> u64 {
        if self.len >= 32 { u64::MAX } else { (1u64 << (2 * self.len)) - 1 }
    }
}

/// Asks Linux to back `v`'s buffer with 2 MB pages (before it is filled):
/// the scan reads the lookup at random, and with 4 kB pages most of those
/// reads miss the TLB as well as the cache (8% of `place`'s time on the
/// 2,000-piece set).
fn huge_pages<T>(v: &[T]) {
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
fn prefetch<T>(x: &T) {
    // SAFETY: a prefetch is only a hint: it never faults, whatever the
    // address, and SSE (its instruction set) is part of every x86-64 CPU
    #[cfg(target_arch = "x86_64")]
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(x as *const T as *const i8);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = x;
}

/// dc-megablast's default word: 11 of 18, coding template
/// (`eDiscTemplate_11_18_Coding`: 10,110,110,010,110,110,1).
pub(crate) const TEMPLATE_11_18_CODING: &str = "101101100101101101";

/// The words of all query strands, by key: for each key, the positions
/// (in the concatenated query strands) where a word with that key starts.
pub(crate) struct Lookup {
    pub word: Word,
    /// one bit per key: does any query word have it?
    presence: Vec<u64>,
    /// `offsets[key]..offsets[key + 1]` index `positions`
    offsets: Vec<u32>,
    positions: Vec<u32>,
}

impl Lookup {
    /// Indexes every word of `codes` that starts at a position for which
    /// `usable(start)` is true and has only a, c, g and t (codes 0 to 3).
    pub fn build(word: Word, codes: &[u8], usable: impl Fn(usize) -> bool) -> Lookup {
        let nkeys = 1usize << word.key_bits;
        let mut counts = vec![0u32; nkeys + 1];
        huge_pages(&counts);
        let mut keys: Vec<(u32, u32)> = Vec::new();
        let wl = word.len;
        let wmask = word.window_mask();
        let mut window = 0u64;
        let mut clean = 0usize; // bases since the last non-acgt
        for (i, &c) in codes.iter().enumerate() {
            if c < 4 {
                window = ((window << 2) | c as u64) & wmask;
                clean += 1;
            } else {
                clean = 0;
            }
            if clean >= wl {
                let start = i + 1 - wl;
                if usable(start) {
                    let k = word.key(window);
                    counts[k as usize] += 1;
                    keys.push((k, start as u32));
                }
            }
        }
        // counts to offsets
        let mut sum = 0u32;
        for c in counts.iter_mut() {
            let n = *c;
            *c = sum;
            sum += n;
        }
        let mut positions = vec![0u32; keys.len()];
        huge_pages(&positions);
        let mut fill = counts.clone();
        let mut presence = vec![0u64; nkeys.div_ceil(64)];
        for &(k, p) in &keys {
            positions[fill[k as usize] as usize] = p;
            fill[k as usize] += 1;
            presence[k as usize / 64] |= 1 << (k % 64);
        }
        Lookup { word, presence, offsets: counts, positions }
    }

    /// The query positions whose word has key `k` (empty if none).
    #[inline]
    #[cfg(test)]
    pub fn get(&self, k: u32) -> &[u32] {
        if !self.present(k) {
            return &[];
        }
        self.slice(k)
    }

    /// Does any query word have key `k`?
    #[inline]
    pub fn present(&self, k: u32) -> bool {
        self.presence[k as usize / 64] & (1 << (k % 64)) != 0
    }

    /// The query positions whose word has key `k`.
    #[inline]
    pub fn slice(&self, k: u32) -> &[u32] {
        &self.positions[self.offsets[k as usize] as usize..self.offsets[k as usize + 1] as usize]
    }

    /// Starts loading where key `k`'s positions are: the first of the two
    /// reads [`Lookup::slice`] makes, each likely a cache miss.
    #[inline]
    pub fn prefetch_offsets(&self, k: u32) {
        prefetch(&self.offsets[k as usize]);
    }

    /// Starts loading key `k`'s positions (the second read; best once
    /// [`Lookup::prefetch_offsets`] has had time to bring its offset in).
    #[inline]
    pub fn prefetch_positions(&self, k: u32) {
        if let Some(x) = self.positions.get(self.offsets[k as usize] as usize) {
            prefetch(x);
        }
    }

    /// Number of words indexed.
    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.positions.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The template gives the same key as BLAST's
    /// `DiscontigIndex_11_18_Coding` for any window.
    #[test]
    fn key_matches_blast_11_18_coding() {
        fn blast(accum: u64) -> u32 {
            let lo = accum as u32;
            let hi = (accum >> 32) as u32;
            (lo & 0x00000003)
                | ((lo & 0x000000f0) >> 2)
                | ((lo & 0x00003c00) >> 4)
                | ((lo & 0x00030000) >> 6)
                | ((lo & 0x03c00000) >> 10)
                | ((lo & 0xf0000000) >> 12)
                | ((hi & 0x0000000c) << 18)
        }
        let w = Word::template(TEMPLATE_11_18_CODING);
        assert_eq!((w.len, w.key_bits), (18, 22));
        let mut x = 0x1234_5678_9abc_def1u64;
        for _ in 0..10_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let window = x & w.window_mask();
            assert_eq!(w.key(window), blast(window));
        }
        let c = Word::contiguous(11);
        assert_eq!(c.key(0x3f_ffff), 0x3f_ffff);
    }

    #[test]
    fn lookup_finds_words() {
        let w = Word::contiguous(4);
        // ACGTACGT: words ACGT at 0 and 4, CGTA at 1, GTAC at 2, TACG at 3; an N breaks
        let codes = [0, 1, 2, 3, 0, 1, 2, 3, 4, 0, 1, 2, 3];
        let l = Lookup::build(w.clone(), &codes, |_| true);
        let acgt = w.key(0b00_01_10_11);
        assert_eq!(l.get(acgt), [0, 4, 9]);
        assert_eq!(l.len(), 6);
        let l = Lookup::build(w.clone(), &codes, |p| p != 4);
        assert_eq!(l.get(acgt), [0, 9]);
    }
}
