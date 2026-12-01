//
// Project : QuYuan (曲院)
// File    : src/driver/steps.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the two step numberings of the contour
//

//! The step numbering of Feynman and of the library, and their
//! conversion.
//!
//! *Remarks* : *Step numbering*
//!
//! KB step `0` is the Matsubara axis, the real-time KB steps are
//! `1..=nt+1`, and the library step is the KB step minus one: the
//! start-up block is the KB steps `1..=k+1` (library steps `0..=k`) and
//! the propagation the KB steps `k+2..=nt+1` (library steps `k+1..=nt`).

/// The KB step of the Matsubara axis; the real-time KB steps are
/// `1..=nt+1`.
pub const KB_MATSUBARA: i64 = 0;

/// The library (0-based real-time) step of the KB step `kb >= 1`.
pub const fn library_step(kb: i64) -> i64 {
    kb - 1
}

/// The KB step of the library step `tstp >= 0`.
pub const fn kb_step(tstp: i64) -> i64 {
    tstp + 1
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The two numberings are shifted by one and round-trip.
    #[test]
    fn step_numberings_round_trip() {
        assert_eq!(KB_MATSUBARA, 0);
        assert_eq!(library_step(1), 0);
        assert_eq!(kb_step(0), 1);
        for n in 0..50 {
            assert_eq!(library_step(kb_step(n)), n);
        }
    }
}
