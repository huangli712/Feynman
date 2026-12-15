//
// Project : QuYuan (曲院)
// File    : src/kernels/hadamard.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the clearing of a step
//

//!
//! The clearing of a time step of a two-time function.
//!
//! *Remarks* : *Elements*
//!
//! At `MATSUBARA` the Matsubara component is formed; at a real-time step
//! the retarded row `(tstp, m)`, `m = 0..=tstp`, the lesser column
//! `(m, tstp)` and the left-mixing row `(tstp, tau)`. `clear_step` zeroes
//! exactly the elements a bubble writes.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

/// `C[tstp] = 0`: the elements a bubble writes at the step.
pub fn clear_step(tstp: i64, c: &mut ContourGreen) {
    if tstp == MATSUBARA {
        for z in c.mat.raw_mut() {
            *z = Complex::ZERO;
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        for z in c.ret.block_mut(c.ret.idx(tstp, m)) {
            *z = Complex::ZERO;
        }
        for z in c.less.block_mut(c.less.idx(m, tstp)) {
            *z = Complex::ZERO;
        }
    }
    for m in 0..=ntau {
        for z in c.lmix.block_mut(c.lmix.idx(tstp, m)) {
            *z = Complex::ZERO;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, Sign};

    /// A pseudo-random complex number of modulus below one.
    fn random(state: &mut u64) -> Complex {
        let mut next = || {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((*state >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 2.0
        };
        let (x, y) = (next(), next());
        Complex::new(x, y)
    }

    /// Fills every stored element with pseudo-random numbers.
    fn randomize(g: &mut ContourGreen, state: &mut u64) {
        for z in g.mat.raw_mut() {
            *z = random(state);
        }
        for z in g.ret.raw_mut() {
            *z = random(state);
        }
        for z in g.lmix.raw_mut() {
            *z = random(state);
        }
        for z in g.less.raw_mut() {
            *z = random(state);
        }
    }

    /// The elements of the step: `(component, block, position)`.
    fn elements(tstp: i64, g: &ContourGreen) -> Vec<(&'static str, usize, usize)> {
        let mut out = Vec::new();
        if tstp == MATSUBARA {
            for m in 0..=g.ntau {
                for e in 0..g.size1 * g.size2 {
                    out.push(("mat", m, e));
                }
            }
            return out;
        }
        for m in 0..=tstp as usize {
            for e in 0..g.size1 * g.size2 {
                out.push(("ret", g.ret.idx(tstp, m as i64), e));
                out.push(("less", g.less.idx(m as i64, tstp), e));
            }
        }
        for m in 0..=g.ntau {
            for e in 0..g.size1 * g.size2 {
                out.push(("lmix", g.lmix.idx(tstp, m as i64), e));
            }
        }
        out
    }

    /// `clear_step` zeroes the elements of the step only, for the
    /// Matsubara component and for the real-time steps.
    #[test]
    fn clear_step_zeroes_the_elements_of_the_step() {
        let contour = Contour::new(3, 4, 3, 3, 0.3, 5.0);
        let mut d = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let mut state = 11u64;
        randomize(&mut d, &mut state);
        let raw = |g: &ContourGreen, comp: &'static str, k: usize, e: usize| match comp {
            "mat" => g.mat.block(k)[e],
            "ret" => g.ret.block(k)[e],
            "less" => g.less.block(k)[e],
            _ => g.lmix.block(k)[e],
        };
        for &tstp in &[MATSUBARA, 0, 1, 3] {
            let mut cleared = d.clone();
            clear_step(tstp, &mut cleared);
            for (comp, k, e) in elements(tstp, &cleared) {
                assert_eq!(
                    raw(&cleared, comp, k, e),
                    Complex::ZERO,
                    "{comp} {k} {e} at {tstp}"
                );
            }
            // the elements outside the step are untouched
            for m in 0..=contour.nt as usize {
                if m as i64 > tstp {
                    for e in 0..9 {
                        assert_eq!(
                            cleared.ret.block(cleared.ret.idx(m as i64, m as i64))[e],
                            d.ret.block(d.ret.idx(m as i64, m as i64))[e]
                        );
                    }
                }
            }
        }
    }
}
