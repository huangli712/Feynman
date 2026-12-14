//
// Project : QuYuan (曲院)
// File    : src/kernels/sunset.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second-order self-energy kernel of an antisymmetrized vertex
//

//!
//! The three-line kernel of the second-order self-energy of an
//! antisymmetrized bare vertex (`docs/theory/kanamori.md`, section 4): for
//! every pair of a tuple `(p, b, c, d)` at the first time argument and a
//! tuple `(e, f, q, h)` at the second
//!
//! ```math
//! C_{p q} \mathrel{+}= w\, v_{p b, c d}(t_1)\, v_{e f, q h}(t_2)\,
//!     G_{c e}(1, 2)\, G_{d f}(1, 2)\, G_{h b}(2, 1),
//! ```
//!
//! with `values[step][k]` the value of the tuple `k` at the library step,
//! the last entry the Matsubara slot. The pointwise product of the three
//! lines follows the Langreth rules on the stored components, element by
//! element and with the adjoint form of the lesser at `(t_1, t_2)`, as
//! `exchange_step` does; the third line `(h, b)` is free here, where the
//! exchange kernel reads it as the `B` line of `bubble1`.
//!
//! *Remarks* : *Pairs*
//!
//! The kernel runs over every pair of tuples; a tuple whose value is zero
//! at a step contributes exactly zero, and the pair is skipped.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::model::Tuple;

use crate::greens::SPIN;

/// The element `(x, y)` of a block with `d2` columns.
fn at(blk: &[Complex], d2: usize, x: usize, y: usize) -> Complex {
    blk[x * d2 + y]
}

/// `C[p, q] += weight * v1 v2 G[c, e](1, 2) G[d, f](1, 2) G[h, b](2, 1)`
/// for every pair of a tuple `(p, b, c, d)` at the first time argument
/// and a tuple `(e, f, q, h)` at the second, with `v1` and `v2` the values
/// of the two tuples at the two time arguments of the block, by the
/// Langreth rules on the stored components: the lesser block `(t_2, t_1)`
/// carries the two lines `(1, 2)` as stored and the line `(2, 1)` as the
/// greater at `(t_1, t_2)`; the retarded block `(t_1, t_2)` is the greater
/// there minus the lesser there, both with the two lines `(1, 2)` and the
/// line `(2, 1)` through the adjoint of the stored components; the
/// left-mixing row carries the two lines at `(t, tau)` and the third as
/// the right-mixing line; the Matsubara component the two lines at `tau`
/// and the third at `beta - tau`. The values of the two tuples are taken
/// at the two time arguments of every block, `(tstp, m)` for the retarded
/// block and `(m, tstp)` for the lesser one, whose first time argument is
/// the earlier step; the order matters when the two tuples have a
/// different time dependence.
pub fn sunset_step(
    tstp: i64,
    c: &mut ContourGreen,
    g: &ContourGreen,
    tuples: &[Tuple],
    values: &[Vec<f64>],
    weight: Complex,
) {
    let initial = values.len() - 1;
    let d2 = c.size2;
    if tstp == MATSUBARA {
        let ntau = c.ntau as i64;
        for (k1, t1) in tuples.iter().enumerate() {
            let v1 = values[initial][k1];
            if v1 == 0.0 {
                continue;
            }
            for (k2, t2) in tuples.iter().enumerate() {
                let v = v1 * values[initial][k2];
                if v == 0.0 {
                    continue;
                }
                let w = weight * Complex::new(v, 0.0);
                for m in 0..=ntau {
                    let x = at(g.mat.block(m as usize), d2, t1.c, t2.a)
                        * at(g.mat.block(m as usize), d2, t1.d, t2.b)
                        * at(g.mat.block((ntau - m) as usize), d2, t2.d, t1.b);
                    let blk = c.mat.block_mut(m as usize);
                    blk[t1.a * d2 + t2.c] += w * x;
                }
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        let les = g.less.block(g.less.idx(m, tstp));
        let ret = g.ret.block(g.ret.idx(tstp, m));
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for (k1, t1) in tuples.iter().enumerate() {
            let v1 = values[tstp as usize][k1];
            let v1_les = values[m as usize][k1];
            if v1 == 0.0 && v1_les == 0.0 {
                continue;
            }
            for (k2, t2) in tuples.iter().enumerate() {
                // the two tuples at the two time arguments of the blocks:
                // (tstp, m) for the retarded block, (m, tstp) for the lesser
                // one, whose first time argument is the earlier step
                let v_ret = v1 * values[m as usize][k2];
                let v_les = v1_les * values[tstp as usize][k2];
                if v_ret == 0.0 && v_les == 0.0 {
                    continue;
                }
                // the two lines (1, 2): the lesser at (t_2, t_1) as
                // stored, the lesser and the greater at (t_1, t_2) through
                // the adjoint
                let les_1 = at(les, d2, t1.c, t2.a);
                let les_1_late = -at(les, d2, t2.a, t1.c).conj();
                let gtr_1 = at(ret, d2, t1.c, t2.a) + les_1_late;
                let les_2 = at(les, d2, t1.d, t2.b);
                let les_2_late = -at(les, d2, t2.b, t1.d).conj();
                let gtr_2 = at(ret, d2, t1.d, t2.b) + les_2_late;
                // the line (2, 1): the lesser at (t_2, t_1) as stored, the
                // greater at (t_1, t_2) and the greater at (t_2, t_1), the
                // adjoint forms of the stored components
                let les_3 = at(les, d2, t2.d, t1.b);
                let gtr_3 = at(ret, d2, t2.d, t1.b) - at(les, d2, t1.b, t2.d).conj();
                let gtr_3_late = les_3 - at(ret, d2, t1.b, t2.d).conj();
                // X^<(t_2, t_1) for the lesser block, X^>(t_1, t_2) -
                // X^<(t_1, t_2) for the retarded block
                let xles = les_1 * les_2 * gtr_3;
                let xles_late = les_1_late * les_2_late * gtr_3_late;
                let xgtr = gtr_1 * gtr_2 * les_3;
                let out = t1.a * d2 + t2.c;
                c_ret[out] += weight * Complex::new(v_ret, 0.0) * (xgtr - xles_late);
                c_les[out] += weight * Complex::new(v_les, 0.0) * xles;
            }
        }
    }
    for m in 0..=ntau {
        let lmix = g.lmix.block(g.lmix.idx(tstp, m));
        let rmix = g.lmix.block(g.lmix.idx(tstp, ntau - m));
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for (k1, t1) in tuples.iter().enumerate() {
            let v1 = values[tstp as usize][k1];
            if v1 == 0.0 {
                continue;
            }
            for (k2, t2) in tuples.iter().enumerate() {
                let v = v1 * values[initial][k2];
                if v == 0.0 {
                    continue;
                }
                // the right-mixing line G_{h b}(tau, t): the conjugate of
                // the left-mixing element (b, h) at (t, beta - tau)
                let x = at(lmix, d2, t1.c, t2.a)
                    * at(lmix, d2, t1.d, t2.b)
                    * at(rmix, d2, t1.b, t2.d).conj();
                let w = weight * Complex::new(v, 0.0);
                c_lmix[t1.a * d2 + t2.c] += w * x;
            }
        }
    }
}

/// The pairs of indices of `tuples` that `sunset_k_step` contracts for
/// the spin `spin` of the spin structure `(sigma, m)` of `n`
/// site-orbitals: the external indices `a` and `c` of the spin, and the
/// three lines joining equal spins (a line between two spins reads
/// nothing, the blocks being diagonal in the spin). The conditions are
/// those of the tuples alone: the list is built once, in the order of the
/// nested loops over the tuples, and the kernel visits no other pair.
pub fn sunset_pairs(tuples: &[Tuple], n: usize, spin: usize) -> Vec<(usize, usize)> {
    let mut pairs = Vec::new();
    for (k1, t1) in tuples.iter().enumerate() {
        if t1.a / n != spin {
            continue;
        }
        for (k2, t2) in tuples.iter().enumerate() {
            if t2.c / n == spin
                && t1.c / n == t2.a / n
                && t1.d / n == t2.b / n
                && t2.d / n == t1.b / n
            {
                pairs.push((k1, k2));
            }
        }
    }
    pairs
}

/// `C[p, q] += weight * v1 v2 G[c, e](1, 2) G[d, f](1, 2) G[h, b](2, 1)`
/// in momentum space (`docs/theory/kpoint-kanamori.md`, section 4): the
/// same pairs of tuples and the same Langreth rules as `sunset_step`, the
/// three lines read from three blocks of `g`, the blocks `n x n` of every
/// k point and spin in the order `(k point, spin)`, the indices of the
/// tuples on the spin structure `(sigma, m)`: the line `(c, e)` at the
/// k point `q1`, the line `(d, f)` at `q2`, the line `(h, b)` at
/// `q3 = q1 + q2 - k`. The output is the block of the k point `k` and of
/// one spin: the pairs `pairs` (`sunset_pairs`), whose external indices
/// `a` and `c` are of that spin and whose lines join equal spins (the
/// Green's function of the lattice conserves `N` up and `N` down apart,
/// so the spin-off-diagonal elements that `sunset_step` reads are zero).
#[allow(clippy::too_many_arguments)]
pub fn sunset_k_step(
    tstp: i64,
    c: &mut ContourGreen,
    g: &[ContourGreen],
    n: usize,
    q1: usize,
    q2: usize,
    q3: usize,
    pairs: &[(usize, usize)],
    tuples: &[Tuple],
    values: &[Vec<f64>],
    weight: Complex,
) {
    let initial = values.len() - 1;
    let d2 = c.size2;
    // the element `(x mod n, y mod n)` of a block
    let at_n = |blk: &[Complex], x: usize, y: usize| blk[(x % n) * d2 + (y % n)];
    if tstp == MATSUBARA {
        let ntau = c.ntau as i64;
        for &(k1, k2) in pairs {
            let (t1, t2) = (&tuples[k1], &tuples[k2]);
            let v1 = values[initial][k1];
            if v1 == 0.0 {
                continue;
            }
            let v = v1 * values[initial][k2];
            if v == 0.0 {
                continue;
            }
            let w = weight * Complex::new(v, 0.0);
            let (g1, g2, g3) = (
                &g[q1 * SPIN + t1.c / n],
                &g[q2 * SPIN + t1.d / n],
                &g[q3 * SPIN + t2.d / n],
            );
            let out = (t1.a % n) * d2 + (t2.c % n);
            for m in 0..=ntau {
                let x = at_n(g1.mat.block(m as usize), t1.c, t2.a)
                    * at_n(g2.mat.block(m as usize), t1.d, t2.b)
                    * at_n(g3.mat.block((ntau - m) as usize), t2.d, t1.b);
                c.mat.block_mut(m as usize)[out] += w * x;
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for &(k1, k2) in pairs {
            let (t1, t2) = (&tuples[k1], &tuples[k2]);
            let v1 = values[tstp as usize][k1];
            let v1_les = values[m as usize][k1];
            if v1 == 0.0 && v1_les == 0.0 {
                continue;
            }
            // the two tuples at the two time arguments of the blocks:
            // (tstp, m) for the retarded block, (m, tstp) for the lesser
            // one, whose first time argument is the earlier step
            let v_ret = v1 * values[m as usize][k2];
            let v_les = v1_les * values[tstp as usize][k2];
            if v_ret == 0.0 && v_les == 0.0 {
                continue;
            }
            let (g1, g2, g3) = (
                &g[q1 * SPIN + t1.c / n],
                &g[q2 * SPIN + t1.d / n],
                &g[q3 * SPIN + t2.d / n],
            );
            let (l1, r1) = (
                g1.less.block(g1.less.idx(m, tstp)),
                g1.ret.block(g1.ret.idx(tstp, m)),
            );
            let (l2, r2) = (
                g2.less.block(g2.less.idx(m, tstp)),
                g2.ret.block(g2.ret.idx(tstp, m)),
            );
            let (l3, r3) = (
                g3.less.block(g3.less.idx(m, tstp)),
                g3.ret.block(g3.ret.idx(tstp, m)),
            );
            // the two lines (1, 2): the lesser at (t_2, t_1) as
            // stored, the lesser and the greater at (t_1, t_2) through
            // the adjoint
            let les_1 = at_n(l1, t1.c, t2.a);
            let les_1_late = -at_n(l1, t2.a, t1.c).conj();
            let gtr_1 = at_n(r1, t1.c, t2.a) + les_1_late;
            let les_2 = at_n(l2, t1.d, t2.b);
            let les_2_late = -at_n(l2, t2.b, t1.d).conj();
            let gtr_2 = at_n(r2, t1.d, t2.b) + les_2_late;
            // the line (2, 1): the lesser at (t_2, t_1) as stored, the
            // greater at (t_1, t_2) and the greater at (t_2, t_1), the
            // adjoint forms of the stored components
            let les_3 = at_n(l3, t2.d, t1.b);
            let gtr_3 = at_n(r3, t2.d, t1.b) - at_n(l3, t1.b, t2.d).conj();
            let gtr_3_late = les_3 - at_n(r3, t1.b, t2.d).conj();
            // X^<(t_2, t_1) for the lesser block, X^>(t_1, t_2) -
            // X^<(t_1, t_2) for the retarded block
            let xles = les_1 * les_2 * gtr_3;
            let xles_late = les_1_late * les_2_late * gtr_3_late;
            let xgtr = gtr_1 * gtr_2 * les_3;
            let out = (t1.a % n) * d2 + (t2.c % n);
            c_ret[out] += weight * Complex::new(v_ret, 0.0) * (xgtr - xles_late);
            c_les[out] += weight * Complex::new(v_les, 0.0) * xles;
        }
    }
    for m in 0..=ntau {
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for &(k1, k2) in pairs {
            let (t1, t2) = (&tuples[k1], &tuples[k2]);
            let v1 = values[tstp as usize][k1];
            if v1 == 0.0 {
                continue;
            }
            let v = v1 * values[initial][k2];
            if v == 0.0 {
                continue;
            }
            let (g1, g2, g3) = (
                &g[q1 * SPIN + t1.c / n],
                &g[q2 * SPIN + t1.d / n],
                &g[q3 * SPIN + t2.d / n],
            );
            // the right-mixing line G_{h b}(tau, t): the conjugate of
            // the left-mixing element (b, h) at (t, beta - tau)
            let x = at_n(g1.lmix.block(g1.lmix.idx(tstp, m)), t1.c, t2.a)
                * at_n(g2.lmix.block(g2.lmix.idx(tstp, m)), t1.d, t2.b)
                * at_n(g3.lmix.block(g3.lmix.idx(tstp, ntau - m)), t1.b, t2.d).conj();
            let w = weight * Complex::new(v, 0.0);
            c_lmix[(t1.a % n) * d2 + (t2.c % n)] += w * x;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::{Contour, Sign};

    use kadanoffbaym::equilibrium::from_ham;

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

    /// A random hermitian `d x d` matrix.
    fn random_hermitian(d: usize, state: &mut u64) -> DenseMat {
        let mut h0 = DenseMat::zeros(d);
        for a in 0..d {
            for b in a..d {
                let z = random(state).scale(0.4);
                let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                h0.set(a, b, z);
                h0.set(b, a, z.conj());
            }
        }
        h0
    }

    /// Every tuple `(a, b, c, d)` of `d` spin-orbitals.
    fn all_tuples(d: usize) -> Vec<Tuple> {
        let mut out = Vec::new();
        for a in 0..d {
            for b in 0..d {
                for c in 0..d {
                    for e in 0..d {
                        out.push(Tuple { a, b, c, d: e });
                    }
                }
            }
        }
        out
    }

    /// Random values `values[step][k]` in `[-1, 1)` for `nt + 2` steps,
    /// every seventh one zero (the skip of a vanishing tuple).
    fn random_values(n: usize, nt: i64, state: &mut u64) -> Vec<Vec<f64>> {
        (0..nt + 2)
            .map(|s| {
                (0..n)
                    .map(|k| {
                        let x = random(state).re;
                        if (s * n as i64 + k as i64) % 7 == 0 {
                            0.0
                        } else {
                            x
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// The largest absolute difference of the step `tstp` of two objects.
    fn max_abs_difference(a: &ContourGreen, b: &ContourGreen, tstp: i64) -> f64 {
        let mut worst = 0.0f64;
        let ntau = a.ntau as i64;
        if tstp == MATSUBARA {
            for m in 0..=ntau {
                for (x, y) in a.mat.block(m as usize).iter().zip(b.mat.block(m as usize)) {
                    worst = worst.max((*x - *y).abs());
                }
            }
            return worst;
        }
        for m in 0..=tstp {
            for (x, y) in a
                .ret
                .block(a.ret.idx(tstp, m))
                .iter()
                .zip(b.ret.block(b.ret.idx(tstp, m)))
            {
                worst = worst.max((*x - *y).abs());
            }
            for (x, y) in a
                .less
                .block(a.less.idx(m, tstp))
                .iter()
                .zip(b.less.block(b.less.idx(m, tstp)))
            {
                worst = worst.max((*x - *y).abs());
            }
        }
        for m in 0..=ntau {
            for (x, y) in a
                .lmix
                .block(a.lmix.idx(tstp, m))
                .iter()
                .zip(b.lmix.block(b.lmix.idx(tstp, m)))
            {
                worst = worst.max((*x - *y).abs());
            }
        }
        worst
    }

    /// The naive loop over the pairs of tuples through the element
    /// accessors of the library, by the Langreth rules of the kernel, the
    /// values of the tuples at the two time arguments of every block.
    fn reference(
        tstp: i64,
        c: &mut ContourGreen,
        g: &ContourGreen,
        tuples: &[Tuple],
        values: &[Vec<f64>],
        weight: Complex,
    ) {
        let initial = values.len() - 1;
        if tstp == MATSUBARA {
            let ntau = g.ntau as i64;
            for (k1, t1) in tuples.iter().enumerate() {
                for (k2, t2) in tuples.iter().enumerate() {
                    let v = values[initial][k1] * values[initial][k2];
                    for m in 0..=ntau {
                        let x = g.get_mat(m, t1.c, t2.a)
                            * g.get_mat(m, t1.d, t2.b)
                            * g.get_mat(ntau - m, t2.d, t1.b);
                        let old = c.get_mat(m, t1.a, t2.c);
                        c.set_mat(m, t1.a, t2.c, old + weight * Complex::new(v, 0.0) * x);
                    }
                }
            }
            return;
        }
        let ntau = g.ntau as i64;
        // G^>(x, y) = G^<(x, y) + G^R(x, y), the accessors reconstruct the
        // blocks outside the stored triangles
        let gtr =
            |x: i64, y: i64, a: usize, b: usize| g.get_less(x, y, a, b) + g.get_ret(x, y, a, b);
        for m in 0..=tstp {
            for (k1, t1) in tuples.iter().enumerate() {
                for (k2, t2) in tuples.iter().enumerate() {
                    let w = weight
                        * Complex::new(values[tstp as usize][k1] * values[m as usize][k2], 0.0);
                    let w_les = weight
                        * Complex::new(values[m as usize][k1] * values[tstp as usize][k2], 0.0);
                    let xles = g.get_less(m, tstp, t1.c, t2.a)
                        * g.get_less(m, tstp, t1.d, t2.b)
                        * gtr(tstp, m, t2.d, t1.b);
                    let xles_late = g.get_less(tstp, m, t1.c, t2.a)
                        * g.get_less(tstp, m, t1.d, t2.b)
                        * (g.get_less(m, tstp, t2.d, t1.b) - g.get_ret(tstp, m, t1.b, t2.d).conj());
                    let xgtr = gtr(tstp, m, t1.c, t2.a)
                        * gtr(tstp, m, t1.d, t2.b)
                        * g.get_less(m, tstp, t2.d, t1.b);
                    let old = c.get_ret(tstp, m, t1.a, t2.c);
                    c.set_ret(tstp, m, t1.a, t2.c, old + w * (xgtr - xles_late));
                    let old = c.get_less(m, tstp, t1.a, t2.c);
                    c.set_less(m, tstp, t1.a, t2.c, old + w_les * xles);
                }
            }
        }
        for m in 0..=ntau {
            for (k1, t1) in tuples.iter().enumerate() {
                for (k2, t2) in tuples.iter().enumerate() {
                    let v = values[tstp as usize][k1] * values[initial][k2];
                    let w = weight * Complex::new(v, 0.0);
                    // the right-mixing line G_{h b}(tau, t): the conjugate
                    // of the left-mixing element (b, h) at (t, beta - tau)
                    let rmix = g.get_lmix(tstp, ntau - m, t1.b, t2.d).conj();
                    let x =
                        g.get_lmix(tstp, m, t1.c, t2.a) * g.get_lmix(tstp, m, t1.d, t2.b) * rmix;
                    let old = c.get_lmix(tstp, m, t1.a, t2.c);
                    c.set_lmix(tstp, m, t1.a, t2.c, old + w * x);
                }
            }
        }
    }

    /// Case U2: the kernel equals the naive loop on the free `G` of a
    /// random hermitian `3 x 3` and `4 x 4` Hamiltonian for the Matsubara
    /// step, the start-up steps and the propagation steps, with every
    /// tuple and random values (some zero); the accumulation adds to a
    /// non-zero destination.
    #[test]
    fn sunset_matches_the_naive_loop() {
        let mut state = 0x9e3779b97f4a7c15u64;
        for (d, nt, ntau) in [(3, 4, 4), (4, 5, 6)] {
            let contour = Contour::new(nt, ntau, d as i64, d as i64, 1.0, 5.0);
            let h0 = random_hermitian(d, &mut state);
            let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            from_ham(&mut g, 1.0, &h0, 5.0, 1.0 / nt as f64);
            let tuples = all_tuples(d);
            let values = random_values(tuples.len(), nt, &mut state);
            for tstp in [MATSUBARA, 0, 1, 2, nt - 1] {
                let mut c = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                let mut want = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                sunset_step(tstp, &mut c, &g, &tuples, &values, Complex::new(0.5, 0.0));
                reference(
                    tstp,
                    &mut want,
                    &g,
                    &tuples,
                    &values,
                    Complex::new(0.5, 0.0),
                );
                // accumulation on a non-zero destination
                sunset_step(tstp, &mut c, &g, &tuples, &values, Complex::new(-0.3, 0.0));
                reference(
                    tstp,
                    &mut want,
                    &g,
                    &tuples,
                    &values,
                    Complex::new(-0.3, 0.0),
                );
                let diff = max_abs_difference(&c, &want, tstp);
                assert!(diff < 1e-13, "d = {d}, tstp = {tstp}: {diff:.3e}");
            }
        }
    }

    /// Case U2: with all values zero the kernel leaves a non-zero
    /// destination untouched.
    #[test]
    fn zero_values_leave_the_destination() {
        let (d, nt, ntau) = (3, 3, 4);
        let contour = Contour::new(nt, ntau, d as i64, d as i64, 1.0, 5.0);
        let mut state = 0x123456789abcdef0u64;
        let h0 = random_hermitian(d, &mut state);
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        from_ham(&mut g, 1.0, &h0, 5.0, 1.0 / nt as f64);
        let tuples = all_tuples(d);
        let values = vec![vec![0.0; tuples.len()]; nt as usize + 2];
        let mut c = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for z in c.less.raw_mut() {
            *z = random(&mut state);
        }
        let before = c.less.raw().to_vec();
        for tstp in [MATSUBARA, 0, 2] {
            sunset_step(tstp, &mut c, &g, &tuples, &values, Complex::ONE);
        }
        assert_eq!(c.less.raw(), before);
    }
}
