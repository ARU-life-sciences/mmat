//! The FastGA bugs and quirks mmat fixes (`notes/fastga_review.md`,
//! `notes/fastga_code_review.md`, `notes/fastga_fixes.md`): all of them
//! unless [`AlignOptions::fastga`](super::AlignOptions::fastga) names a
//! FastGA release to copy exactly, bugs and all.
//!
//! `MMAT_UNFIX` in the environment turns fixes off again, for measuring
//! what each one changes: FG numbers separated by commas (`MMAT_UNFIX=06,14`),
//! or `all`.
//!
//! FG-16 (FastGA's 32-bit anti-diagonals, which overflow once two contigs
//! add up to 2^31 bases) is fixed in every mode, with no switch: there is
//! no FastGA output to copy there ([`wave`](super::wave) takes 64-bit waves
//! for such a pair).

/// Which fixes are on. Each is named after its finding.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Fixes {
    /// FG-02: a genome against itself, the seed count halved once, not
    /// per thread
    pub fg02: bool,
    /// FG-04: letters other than a, c, g, t and n split contigs as N does
    pub fg04: bool,
    /// FG-05: the documented cut-offs (`-l`, `-i`) applied to the
    /// alignments left
    pub fg05: bool,
    /// FG-06: bands start at fixed diagonals, whatever the longest contigs
    pub fg06: bool,
    /// FG-07, FG-08, FG-14: a genome against itself searched once per pair
    /// of positions, each alignment written with its mirror image
    pub fg14: bool,
    /// FG-09: of two alignments with the same ends, the one with fewer
    /// differences kept
    pub fg09: bool,
    /// FG-10: an alignment dropped as boxed in is compared no further
    pub fg10: bool,
    /// FG-11: partial trace intervals interpolated by their true length
    pub fg11: bool,
    /// FG-15: trace values over 255 kept whole
    pub fg15: bool,
    /// FG-19: the scoring's base frequencies from both genomes
    pub fg19: bool,
    /// FG-24: each step's tube clipped to both contigs, so that nothing is
    /// read past a contig's end (FG-22's read went with FastGA 1.5's start)
    pub fg24: bool,
}

impl Fixes {
    /// FastGA's own behaviour, every bug in it.
    pub(crate) const NONE: Fixes = Fixes {
        fg02: false,
        fg04: false,
        fg05: false,
        fg06: false,
        fg14: false,
        fg09: false,
        fg10: false,
        fg11: false,
        fg15: false,
        fg19: false,
        fg24: false,
    };

    /// Every fix.
    pub(crate) const ALL: Fixes = Fixes {
        fg02: true,
        fg04: true,
        fg05: true,
        fg06: true,
        fg14: true,
        fg09: true,
        fg10: true,
        fg11: true,
        fg15: true,
        fg19: true,
        fg24: true,
    };

    /// The fixes for a run: none when copying a FastGA release, otherwise
    /// all but those `MMAT_UNFIX` names.
    pub(crate) fn new(exact: bool) -> Fixes {
        if exact {
            return Fixes::NONE;
        }
        match std::env::var("MMAT_UNFIX") {
            Ok(v) => Fixes::ALL.without(&v),
            Err(_) => Fixes::ALL,
        }
    }

    /// These fixes less those `list` names (FG numbers, or `all`).
    fn without(mut self, list: &str) -> Fixes {
        for w in list.split(',').map(str::trim).filter(|w| !w.is_empty()) {
            let w = w.trim_start_matches("FG-").trim_start_matches("fg");
            match w {
                "all" => self = Fixes::NONE,
                "02" | "2" => self.fg02 = false,
                "04" | "4" => self.fg04 = false,
                "05" | "5" => self.fg05 = false,
                "06" | "6" => self.fg06 = false,
                "07" | "7" | "08" | "8" | "14" => self.fg14 = false,
                "09" | "9" => self.fg09 = false,
                "10" => self.fg10 = false,
                "11" => self.fg11 = false,
                "15" => self.fg15 = false,
                "19" => self.fg19 = false,
                "22" | "24" => self.fg24 = false,
                _ => eprintln!("mmat: MMAT_UNFIX: no fix named '{w}'"),
            }
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unfix_names_fixes() {
        assert_eq!(Fixes::ALL.without("all"), Fixes::NONE);
        let f = Fixes::ALL.without("06, FG-14,fg09,8");
        assert!(!f.fg06 && !f.fg14 && !f.fg09);
        assert_eq!(Fixes { fg06: true, fg14: true, fg09: true, ..f }, Fixes::ALL);
    }
}
