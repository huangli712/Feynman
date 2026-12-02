//
// Project : QuYuan (曲院)
// File    : src/kernels/hadamard.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the pointwise product and the clearing of a step
//

//!
//! The pointwise (Hadamard) product of two two-time functions at one
//! time step, accumulated into a third one, and the clearing of a step.
//!
//! *Remarks* : *Elements*
//!
//! At `MATSUBARA` the Matsubara component is formed; at a real-time step
//! the retarded row `(tstp, m)`, `m = 0..=tstp`, the lesser column
//! `(m, tstp)` and the left-mixing row `(tstp, tau)`, element by element
//! on the stored blocks. The product of two stored columns at the same
//! arguments is what the screening by a vertex needs, for example
//! `W = U P U` with `U_i(t) U_j(t')` at the two ends; the row of the
//! lesser component is not stored and is left to the adjoint relation of
//! the reader. `clear_step` zeroes exactly the elements a bubble writes.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

/// `C[tstp] = alpha * C[tstp] + beta * (A ⊙ B)`: the pointwise product
/// of `A` and `B` on the elements of the step, accumulated into `C`.
pub fn hadamard_step(
    tstp: i64,
    c: &mut ContourGreen,
    a: &ContourGreen,
    b: &ContourGreen,
    alpha: Complex,
    beta: Complex,
) {
    if tstp == MATSUBARA {
        let ntau = c.ntau;
        for m in 0..=ntau {
            let x = a.mat.block(m);
            let y = b.mat.block(m);
            let z = c.mat.block_mut(m);
            for ((z, x), y) in z.iter_mut().zip(x).zip(y) {
                *z = alpha * *z + beta * *x * *y;
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        let x = a.ret.block(a.ret.idx(tstp, m));
        let y = b.ret.block(b.ret.idx(tstp, m));
        let z = c.ret.block_mut(c.ret.idx(tstp, m));
        for ((z, x), y) in z.iter_mut().zip(x).zip(y) {
            *z = alpha * *z + beta * *x * *y;
        }
        let x = a.less.block(a.less.idx(m, tstp));
        let y = b.less.block(b.less.idx(m, tstp));
        let z = c.less.block_mut(c.less.idx(m, tstp));
        for ((z, x), y) in z.iter_mut().zip(x).zip(y) {
            *z = alpha * *z + beta * *x * *y;
        }
    }
    for m in 0..=ntau {
        let x = a.lmix.block(a.lmix.idx(tstp, m));
        let y = b.lmix.block(b.lmix.idx(tstp, m));
        let z = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for ((z, x), y) in z.iter_mut().zip(x).zip(y) {
            *z = alpha * *z + beta * *x * *y;
        }
    }
}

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

    /// The naive loops agree with the kernel on every element of the
    /// step, for a zero destination and for a nonzero one, and the other
    /// elements are untouched; `clear_step` zeroes the elements of the
    /// step only.
    #[test]
    fn hadamard_matches_the_naive_loops() {
        let contour = Contour::new(3, 4, 3, 3, 0.3, 5.0);
        let mut a = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let mut b = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let mut c = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let mut state = 11u64;
        randomize(&mut a, &mut state);
        randomize(&mut b, &mut state);
        randomize(&mut c, &mut state);
        let (alpha, beta) = (Complex::new(0.3, -0.2), Complex::new(-1.5, 0.7));
        let raw = |g: &ContourGreen, comp: &'static str, k: usize, e: usize| match comp {
            "mat" => g.mat.block(k)[e],
            "ret" => g.ret.block(k)[e],
            "less" => g.less.block(k)[e],
            _ => g.lmix.block(k)[e],
        };
        for &tstp in &[MATSUBARA, 0, 1, 3] {
            for zero in [false, true] {
                let mut d = c.clone();
                if zero {
                    clear_step(tstp, &mut d);
                }
                let before = d.clone();
                hadamard_step(tstp, &mut d, &a, &b, alpha, beta);
                for (comp, k, e) in elements(tstp, &d) {
                    let want = alpha * raw(&before, comp, k, e)
                        + beta * raw(&a, comp, k, e) * raw(&b, comp, k, e);
                    assert_eq!(raw(&d, comp, k, e), want, "{comp} {k} {e} at {tstp}");
                    if zero {
                        assert_eq!(raw(&before, comp, k, e), Complex::ZERO);
                    }
                }
                // the elements outside the step are untouched
                let all = elements(MATSUBARA, &d);
                let _ = all;
                for m in 0..=contour.nt as usize {
                    if m as i64 > tstp {
                        for e in 0..9 {
                            assert_eq!(
                                d.ret.block(d.ret.idx(m as i64, m as i64))[e],
                                before.ret.block(before.ret.idx(m as i64, m as i64))[e]
                            );
                        }
                    }
                }
            }
        }
    }
}
