//
// Project : QuYuan (曲院)
// File    : src/ed/basis.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the occupation-number sectors of the exact-diagonalization module
//

//!
//! The occupation-number basis of `n` spin-orbitals, split into sectors
//! of fixed particle number, and the action of the fermionic operators
//! between neighbouring sectors.
//!
//! *Remarks* : *Signs*
//!
//! The spin-orbital `a = 2 i + sigma` sits at bit `a` of the occupation
//! pattern, and
//!
//! ```math
//! c_a | \ldots n_a \ldots \rangle = (-1)^{sum_{b < a} n_b} n_a | \ldots 0 \ldots \rangle,
//! ```
//!
//! the Jordan-Wigner sign of the ordered modes; the same convention in
//! every sector makes the matrix elements consistent.
//!

/// A sector of fixed particle number.
#[derive(Clone, Debug)]
pub struct Sector {
    /// The occupation patterns of the sector, ascending.
    pub states: Vec<u32>,

    /// The position of a pattern in `states`, `usize::MAX` when absent.
    index: Vec<usize>,
}

impl Sector {
    /// The sector of `particles` particles on `n_orb` spin-orbitals.
    pub fn new(n_orb: usize, particles: usize) -> Sector {
        assert!(n_orb <= 16, "Sector: at most 16 spin-orbitals");
        assert!(
            particles <= n_orb,
            "Sector: more particles than spin-orbitals"
        );
        let mut states = Vec::new();
        for s in 0..(1u32 << n_orb) {
            if s.count_ones() as usize == particles {
                states.push(s);
            }
        }
        let mut index = vec![usize::MAX; 1 << n_orb];
        for (p, &s) in states.iter().enumerate() {
            index[s as usize] = p;
        }
        Sector { states, index }
    }

    /// The number of states of the sector.
    pub fn len(&self) -> usize {
        self.states.len()
    }

    /// Whether the sector has no state.
    pub fn is_empty(&self) -> bool {
        self.states.is_empty()
    }

    /// The position of the pattern `s` in `states`, `usize::MAX` when
    /// absent.
    pub fn position(&self, s: u32) -> usize {
        self.index[s as usize]
    }

    /// The matrix element `< s' | c_a | s >` with `s` at the position
    /// `p` of `self`: the sign and the position of `s'` in the sector of
    /// one particle less; `(0.0, usize::MAX)` when `a` is empty in `s`.
    pub fn annihilate(&self, lower: &Sector, a: usize, p: usize) -> (f64, usize) {
        let s = self.states[p];
        if s & (1 << a) == 0 {
            return (0.0, usize::MAX);
        }
        let sign = ((s & ((1 << a) - 1)).count_ones() % 2) as f64;
        let sign = if sign == 0.0 { 1.0 } else { -1.0 };
        (sign, lower.index[(s & !(1 << a)) as usize])
    }

    /// The matrix element `< s' | c^dag_a | s >` with `s` at the position
    /// `p` of `self`: the sign and the position of `s'` in the sector of
    /// one particle more; `(0.0, usize::MAX)` when `a` is occupied.
    pub fn create(&self, upper: &Sector, a: usize, p: usize) -> (f64, usize) {
        let s = self.states[p];
        if s & (1 << a) != 0 {
            return (0.0, usize::MAX);
        }
        let sign = ((s & ((1 << a) - 1)).count_ones() % 2) as f64;
        let sign = if sign == 0.0 { 1.0 } else { -1.0 };
        (sign, upper.index[(s | (1 << a)) as usize])
    }
}

/// Applies `c_a` or `c^dag_a` to the pattern `s`: the Jordan-Wigner sign
/// and the new pattern, `None` when the operator vanishes (`c_a` on an
/// empty mode, `c^dag_a` on an occupied one).
pub(crate) fn act(s: u32, create: bool, a: usize) -> Option<(f64, u32)> {
    if ((s >> a) & 1 == 1) == create {
        return None;
    }
    let sign = if (s & ((1 << a) - 1)).count_ones().is_multiple_of(2) {
        1.0
    } else {
        -1.0
    };
    Some((sign, if create { s | (1 << a) } else { s & !(1 << a) }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The sectors have the binomial sizes and every pattern is found
    /// back at its position.
    #[test]
    fn sector_sizes_and_positions() {
        for n in [2usize, 4, 8] {
            let mut total = 0;
            for particles in 0..=n {
                let sector = Sector::new(n, particles);
                assert_eq!(sector.len(), binomial(n, particles));
                for (p, &s) in sector.states.iter().enumerate() {
                    assert_eq!(sector.index[s as usize], p);
                    assert_eq!(s.count_ones() as usize, particles);
                }
                total += sector.len();
            }
            assert_eq!(total, 1 << n);
        }
    }

    /// `c_a c^dag_a + c^dag_a c_a = 1` and the anticommutator of distinct
    /// modes vanishes, on every state of every sector.
    #[test]
    fn canonical_anticommutation_relations() {
        let n = 4;
        for particles in 0..=n {
            let sector = Sector::new(n, particles);
            let lower = Sector::new(n, particles.saturating_sub(1));
            let upper = Sector::new(n, (particles + 1).min(n));
            for p in 0..sector.len() {
                for a in 0..n {
                    // < s | c_a c^dag_a | s >
                    let ccd = match sector.create(&upper, a, p) {
                        (sign, q) if q != usize::MAX => {
                            let (s2, _) = upper.annihilate(&sector, a, q);
                            sign * s2
                        }

                        _ => 0.0,
                    };
                    let cdc = match sector.annihilate(&lower, a, p) {
                        (sign, q) if q != usize::MAX => {
                            let (s2, _) = lower.create(&sector, a, q);
                            sign * s2
                        }

                        _ => 0.0,
                    };
                    assert!((ccd + cdc - 1.0).abs() < 1e-15);
                    for b in 0..n {
                        if a == b {
                            continue;
                        }
                        // < s | c_a c^dag_b | s > + < s | c^dag_b c_a | s >
                        let x = match sector.create(&upper, b, p) {
                            (sign, q) if q != usize::MAX => {
                                let (s2, _) = upper.annihilate(&sector, a, q);
                                sign * s2
                            }

                            _ => 0.0,
                        };
                        let y = match sector.annihilate(&lower, a, p) {
                            (sign, q) if q != usize::MAX => {
                                let (s2, _) = lower.create(&sector, b, q);
                                sign * s2
                            }

                            _ => 0.0,
                        };
                        assert!((x + y).abs() < 1e-15, "{a} {b} {p}");
                    }
                }
            }
        }
    }

    /// The binomial coefficient.
    fn binomial(n: usize, k: usize) -> usize {
        (1..=k).fold(1, |acc, i| acc * (n - k + i) / i)
    }
}
