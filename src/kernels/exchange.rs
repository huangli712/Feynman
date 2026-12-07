//
// Project : QuYuan (曲院)
// File    : src/kernels/exchange.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second-order exchange kernel
//

//!
//! The second-order exchange kernel of a density-density vertex
//! (`docs/theory/vertex.md`, section 3): for every pair the contraction
//!
//! ```math
//! C_{p q} \mathrel{+}= w\, V_{p b}(t_1) V_{q g}(t_2)\,
//!     G_{p g}(1, 2)\, G_{b q}(1, 2)\, G_{g b}(2, 1),
//! ```
//!
//! with `(c1, c2) = (p, q)`, `(a1, a2) = (p, g)` and `(b1, b2) = (b, q)`
//! the output element and the two lines `(p, g)`, `(b, q)` of the first
//! time argument; the third line is `(g, b)` at the second argument, read
//! as the `B[b2, b1]` line of `bubble1` with `(b1, b2) = (b, g)`. The
//! pointwise product of the three lines follows the Langreth rules on the
//! stored components, element by element as `bubble1_step` does, with the
//! lesser at `(t_1, t_2)` taken as the adjoint of the stored lesser (the
//! line `(2, 1)` as the greater at `(t_2, t_1)`), so the kernel composes
//! with the pairwise contractions and the self-energy keeps the adjoint
//! relation between its components; the vertex matrices are the per-step
//! record of `model::Vertex` (the initial values last), taken at the two
//! time arguments of every block.
//!
//! *Remarks* : *Pairs*
//!
//! The pairs are built once from the bonds of the cluster; a vertex entry
//! that is zero at a step contributes exactly zero.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::kernels::Pair;

/// The element `(x, y)` of a block with `d2` columns.
fn at(blk: &[Complex], d2: usize, x: usize, y: usize) -> Complex {
    blk[x * d2 + y]
}

/// `C[c1, c2] += weight * V[p, b](t_1) V[q, g](t_2) G[p, g](1, 2)
/// G[b, q](1, 2) G[g, b](2, 1)` for every pair at the step `tstp`, the
/// pointwise product of three lines by the Langreth rules, with the
/// element reads of `bubble1_step`: the lesser block `(t_2, t_1)` carries
/// the two lines `(1, 2)` at `(t_2, t_1)` and the line `(2, 1)` as the
/// greater at `(t_1, t_2)`; the retarded block `(t_1, t_2)` is the greater
/// there, the two lines at `(t_1, t_2)` and the line `(2, 1)` as the lesser
/// at `(t_2, t_1)`, minus the lesser there, the two lines at `(t_1, t_2)`
/// and the line `(2, 1)` as the greater at `(t_2, t_1)`, which is the
/// adjoint of the stored lesser (the self-energy must satisfy the adjoint
/// relation between its components for the dynamics to conserve the
/// particle number and the energy); the left-mixing row carries the two
/// lines at `(t, tau)` and the third as the right-mixing line, the
/// Matsubara component the two lines at `tau` and the third at
/// `beta - tau`.
///
/// The lines `(p, g)`, `(b, q)` and `(g, b)` are read from `ga`, `gb`
/// and `gc` (one object in `exchange_step`); the vertex factor of a pair
/// is `vertex` of the pair and the step records of its block, the first
/// and the second time argument of a real-time block: the retarded block
/// `(tstp, m)` and the lesser block `(m, tstp)` take them in the opposite
/// order, which matters when the two entries of the vertex have a
/// different time dependence; the step and the
/// record `initial` of a left-mixing block, the record `initial` twice
/// in the Matsubara component.
#[allow(clippy::too_many_arguments)]
pub fn exchange_with(
    tstp: i64,
    c: &mut ContourGreen,
    ga: &ContourGreen,
    gb: &ContourGreen,
    gc: &ContourGreen,
    pairs: &[Pair],
    initial: usize,
    vertex: impl Fn(&Pair, usize, usize) -> Complex,
    weight: Complex,
) {
    let (d2, da, db, dc) = (c.size2, ga.size2, gb.size2, gc.size2);
    if tstp == MATSUBARA {
        let ntau = c.ntau as i64;
        for p in pairs {
            let v = vertex(p, initial, initial);
            for m in 0..=ntau {
                let x = at(ga.mat.block(m as usize), da, p.a1, p.a2)
                    * at(gb.mat.block(m as usize), db, p.b1, p.b2)
                    * at(gc.mat.block((ntau - m) as usize), dc, p.a2, p.b1);
                let blk = c.mat.block_mut(m as usize);
                blk[p.c1 * d2 + p.c2] += weight * v * x;
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        let les_a = ga.less.block(ga.less.idx(m, tstp));
        let ret_a = ga.ret.block(ga.ret.idx(tstp, m));
        let les_b = gb.less.block(gb.less.idx(m, tstp));
        let ret_b = gb.ret.block(gb.ret.idx(tstp, m));
        let les_c = gc.less.block(gc.less.idx(m, tstp));
        let ret_c = gc.ret.block(gc.ret.idx(tstp, m));
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for p in pairs {
            // the vertex factor at the two time arguments of the blocks:
            // (tstp, m) for the retarded block, (m, tstp) for the lesser
            // one, whose first time argument is the earlier step
            let v_ret = weight * vertex(p, tstp as usize, m as usize);
            let v_les = weight * vertex(p, m as usize, tstp as usize);
            // the two lines (1, 2) as the A line of bubble1: the lesser at
            // (t_2, t_1) as stored, the lesser at (t_1, t_2) and the greater
            // at (t_1, t_2) through the adjoint
            let les_pg = at(les_a, da, p.a1, p.a2);
            let les_pg_late = -at(les_a, da, p.a2, p.a1).conj();
            let gtr_pg = at(ret_a, da, p.a1, p.a2) + les_pg_late;
            let les_bq = at(les_b, db, p.b1, p.b2);
            let les_bq_late = -at(les_b, db, p.b2, p.b1).conj();
            let gtr_bq = at(ret_b, db, p.b1, p.b2) + les_bq_late;
            // the line (2, 1) as the B line of bubble1, read as B[b2, b1]
            // with (b1, b2) = (b, g): the lesser at (t_2, t_1) as stored,
            // the greater at (t_1, t_2) as the retarded plus the adjoint lesser
            let les_gb = at(les_c, dc, p.a2, p.b1);
            let gtr_gb = at(ret_c, dc, p.a2, p.b1) - at(les_c, dc, p.b1, p.a2).conj();
            // X^<(t_2, t_1) for the lesser block, X^>(t_1, t_2) - X^<(t_1, t_2)
            // for the retarded block
            let xles = les_pg * les_bq * gtr_gb;
            // X^<(t_1, t_2): the two lines (1, 2) at (t_1, t_2) and the
            // third as the greater at (t_2, t_1), the adjoint of the stored
            // lesser of the line (2, 1)
            let gtr_gb_late = les_gb - at(ret_c, dc, p.b1, p.a2).conj();
            let xles_late = les_pg_late * les_bq_late * gtr_gb_late;
            let xgtr = gtr_pg * gtr_bq * les_gb;
            c_ret[p.c1 * d2 + p.c2] += v_ret * (xgtr - xles_late);
            c_les[p.c1 * d2 + p.c2] += v_les * xles;
        }
    }
    for m in 0..=ntau {
        let lmix_a = ga.lmix.block(ga.lmix.idx(tstp, m));
        let lmix_b = gb.lmix.block(gb.lmix.idx(tstp, m));
        let rmix_c = gc.lmix.block(gc.lmix.idx(tstp, ntau - m));
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for p in pairs {
            let v = vertex(p, tstp as usize, initial);
            // the right-mixing line G_{g b}(tau, t): the adjoint of the
            // left-mixing element (b, g) at (t, beta - tau), as bubble1 reads it
            let x = at(lmix_a, da, p.a1, p.a2)
                * at(lmix_b, db, p.b1, p.b2)
                * at(rmix_c, dc, p.b1, p.a2).conj();
            c_lmix[p.c1 * d2 + p.c2] += weight * v * x;
        }
    }
}

/// The exchange kernel of a per-step vertex record `blocks` (the steps
/// `0..=nt`, then the initial values), `exchange_with` on one `g` with
/// the factor `V[p, b]` of the first time argument times `V[q, g]` of
/// the second.
pub fn exchange_step(
    tstp: i64,
    c: &mut ContourGreen,
    g: &ContourGreen,
    pairs: &[Pair],
    vertex: &[DenseMat],
    weight: Complex,
) {
    let initial = vertex.len() - 1;
    exchange_with(
        tstp,
        c,
        g,
        g,
        g,
        pairs,
        initial,
        |p: &Pair, first: usize, second: usize| {
            vertex[first].get(p.c1, p.b1) * vertex[second].get(p.c2, p.a2)
        },
        weight,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::equilibrium::from_ham;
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

    /// A pseudo-random real number in `[-0.5, 0.5)`.
    fn random_real(state: &mut u64) -> f64 {
        random(state).re
    }

    /// A fermionic `d x d` two-time function on the grid of the tests,
    /// every stored element random.
    fn random_green(d: usize, nt: i64, ntau: i64, state: &mut u64) -> ContourGreen {
        let contour = Contour::new(nt, ntau, d as i64, d as i64, 1.0, 5.0);
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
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
        g
    }

    /// A random real symmetric `d x d` vertex with a zero diagonal, as a
    /// per-step record of `nt + 2` entries.
    fn random_vertex(d: usize, nt: i64, state: &mut u64) -> Vec<DenseMat> {
        (0..nt + 2)
            .map(|_| {
                let mut v = DenseMat::zeros(d);
                for a in 0..d {
                    for b in (a + 1)..d {
                        let x = Complex::new(random_real(state), 0.0);
                        v.set(a, b, x);
                        v.set(b, a, x);
                    }
                }
                v
            })
            .collect()
    }

    /// Every pair of `d` indices with distinct lines: `(p, q)`, `(p, g)`,
    /// `(b, q)` with `g != p`, `b != q` and `(g, b)` not both equal.
    fn all_pairs(d: usize) -> Vec<Pair> {
        let mut out = Vec::new();
        for p in 0..d {
            for q in 0..d {
                for g in 0..d {
                    for b in 0..d {
                        if g != p && b != q {
                            out.push(Pair {
                                c1: p,
                                c2: q,
                                a1: p,
                                a2: g,
                                b1: b,
                                b2: q,
                            });
                        }
                    }
                }
            }
        }
        out
    }

    /// The naive loop over the pairs through the element accessors of the
    /// library, by the Langreth rules of the pointwise product
    /// `X(1, 2) = G_pg(1, 2) G_bq(1, 2) G_gb(2, 1)`: the lesser at
    /// `(t_2, t_1)` with the two lines at `(t_2, t_1)` and the third as
    /// the greater at `(t_1, t_2)`, the retarded at `(t_1, t_2)` as the
    /// greater there minus the lesser there, whose third line is the
    /// greater at `(t_2, t_1)` (the adjoint of the stored lesser), the
    /// left-mixing row with the third line as the right-mixing `G(tau, t)`,
    /// and the Matsubara component; the vertex factor is taken at the two
    /// time arguments of every block, `(tstp, m)` for the retarded block
    /// and `(m, tstp)` for the lesser one.
    fn reference(
        tstp: i64,
        c: &mut ContourGreen,
        g: &ContourGreen,
        pairs: &[Pair],
        vertex: &[DenseMat],
        weight: Complex,
    ) {
        let initial = vertex.len() - 1;
        if tstp == MATSUBARA {
            let ntau = g.ntau as i64;
            for p in pairs {
                let v = vertex[initial].get(p.c1, p.b1) * vertex[initial].get(p.c2, p.a2);
                for m in 0..=ntau {
                    let x = g.get_mat(m, p.a1, p.a2)
                        * g.get_mat(m, p.b1, p.b2)
                        * g.get_mat(ntau - m, p.a2, p.b1);
                    let old = c.get_mat(m, p.c1, p.c2);
                    c.set_mat(m, p.c1, p.c2, old + weight * v * x);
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
            for p in pairs {
                let v = vertex[tstp as usize].get(p.c1, p.b1) * vertex[m as usize].get(p.c2, p.a2);
                let v_les =
                    vertex[m as usize].get(p.c1, p.b1) * vertex[tstp as usize].get(p.c2, p.a2);
                let xles = g.get_less(m, tstp, p.a1, p.a2)
                    * g.get_less(m, tstp, p.b1, p.b2)
                    * gtr(tstp, m, p.a2, p.b1);
                // X^<(t_1, t_2): the two lines (1, 2) at (t_1, t_2) and the
                // third as the greater at (t_2, t_1), the adjoint of the
                // stored lesser of the line (2, 1)
                let xles_late = g.get_less(tstp, m, p.a1, p.a2)
                    * g.get_less(tstp, m, p.b1, p.b2)
                    * (g.get_less(m, tstp, p.a2, p.b1) - g.get_ret(tstp, m, p.b1, p.a2).conj());
                let xgtr = gtr(tstp, m, p.a1, p.a2)
                    * gtr(tstp, m, p.b1, p.b2)
                    * g.get_less(m, tstp, p.a2, p.b1);
                let old = c.get_ret(tstp, m, p.c1, p.c2);
                c.set_ret(tstp, m, p.c1, p.c2, old + weight * v * (xgtr - xles_late));
                let old = c.get_less(m, tstp, p.c1, p.c2);
                c.set_less(m, tstp, p.c1, p.c2, old + weight * v_les * xles);
            }
        }
        for m in 0..=ntau {
            for p in pairs {
                let v = vertex[tstp as usize].get(p.c1, p.b1) * vertex[initial].get(p.c2, p.a2);
                // the right-mixing line G_{g b}(tau, t): the adjoint of the
                // left-mixing element (b, g) at (t, beta - tau), as rmix_block
                let rmix = g.get_lmix(tstp, ntau - m, p.b1, p.a2).conj();
                let x = g.get_lmix(tstp, m, p.a1, p.a2) * g.get_lmix(tstp, m, p.b1, p.b2) * rmix;
                let old = c.get_lmix(tstp, m, p.c1, p.c2);
                c.set_lmix(tstp, m, p.c1, p.c2, old + weight * v * x);
            }
        }
    }

    /// Case U3: the kernel equals the naive loop on the free `G` of a
    /// random hermitian `3 x 3` and `4 x 4` Hamiltonian (a physical `G`
    /// carries the adjoint relations between the stored components, which
    /// the element reads assume) for the Matsubara step, the start-up
    /// steps and the propagation steps, with random vertex records and
    /// the weight `-1`; the accumulation adds to a non-zero destination.
    #[test]
    fn exchange_matches_the_naive_loop() {
        let mut state = 0x9e3779b97f4a7c15u64;
        for (d, nt, ntau) in [(3, 4, 4), (4, 5, 6)] {
            let contour = Contour::new(nt, ntau, d as i64, d as i64, 1.0, 5.0);
            let mut h0 = DenseMat::zeros(d);
            for a in 0..d {
                for b in a..d {
                    let z = random(&mut state).scale(0.4);
                    let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                    h0.set(a, b, z);
                    h0.set(b, a, z.conj());
                }
            }
            let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            from_ham(&mut g, 1.0, &h0, 5.0, 1.0 / nt as f64);
            let vertex = random_vertex(d, nt, &mut state);
            let pairs = all_pairs(d);
            for tstp in [MATSUBARA, 0, 1, 2, nt - 1] {
                let mut c = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                let mut want = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                exchange_step(tstp, &mut c, &g, &pairs, &vertex, Complex::new(-1.0, 0.0));
                reference(
                    tstp,
                    &mut want,
                    &g,
                    &pairs,
                    &vertex,
                    Complex::new(-1.0, 0.0),
                );
                // accumulation on a non-zero destination
                exchange_step(tstp, &mut c, &g, &pairs, &vertex, Complex::new(0.5, 0.0));
                reference(tstp, &mut want, &g, &pairs, &vertex, Complex::new(0.5, 0.0));
                let diff = max_abs_difference(&c, &want, tstp);
                assert!(diff < 1e-13, "d = {d}, tstp = {tstp}: {diff:.3e}");
            }
        }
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

    /// Case U5: `exchange_with` reads its three lines from three
    /// distinct `G` and the vertex factor from the pair and the two step
    /// records of the block: it equals the naive loop on the free `G` of
    /// three random hermitian `3 x 3` Hamiltonians, for the Matsubara
    /// step, the start-up steps and the propagation steps, with a complex
    /// weight.
    #[test]
    fn exchange_with_reads_three_lines() {
        let (d, nt, ntau) = (3, 4, 4);
        let mut state = 0x51ed270b2f3c4a69u64;
        let contour = Contour::new(nt, ntau, d as i64, d as i64, 1.0, 5.0);
        let free = |state: &mut u64| {
            let mut h0 = DenseMat::zeros(d);
            for a in 0..d {
                for b in a..d {
                    let z = random(state).scale(0.4);
                    let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                    h0.set(a, b, z);
                    h0.set(b, a, z.conj());
                }
            }
            let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            from_ham(&mut g, 1.0, &h0, 5.0, 1.0 / nt as f64);
            g
        };
        let (ga, gb, gc) = (free(&mut state), free(&mut state), free(&mut state));
        let pairs = all_pairs(d);
        let initial = nt as usize + 1;
        let vertex = |p: &Pair, first: usize, second: usize| {
            Complex::new(
                0.2 * (p.c1 + 2 * p.b1) as f64 + 0.1 * first as f64,
                -0.05 * second as f64,
            )
        };
        let weight = Complex::new(-0.3, 0.2);
        let gtr = |g: &ContourGreen, x: i64, y: i64, a: usize, b: usize| {
            g.get_less(x, y, a, b) + g.get_ret(x, y, a, b)
        };
        for tstp in [MATSUBARA, 0, 1, 3, nt] {
            let mut c = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            let mut want = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            exchange_with(tstp, &mut c, &ga, &gb, &gc, &pairs, initial, vertex, weight);
            if tstp == MATSUBARA {
                for p in &pairs {
                    let v = vertex(p, initial, initial);
                    for m in 0..=ntau {
                        let x = ga.get_mat(m, p.a1, p.a2)
                            * gb.get_mat(m, p.b1, p.b2)
                            * gc.get_mat(ntau - m, p.a2, p.b1);
                        let old = want.get_mat(m, p.c1, p.c2);
                        want.set_mat(m, p.c1, p.c2, old + weight * v * x);
                    }
                }
            } else {
                for m in 0..=tstp {
                    for p in &pairs {
                        let v = vertex(p, tstp as usize, m as usize);
                        let v_les = vertex(p, m as usize, tstp as usize);
                        let xles = ga.get_less(m, tstp, p.a1, p.a2)
                            * gb.get_less(m, tstp, p.b1, p.b2)
                            * gtr(&gc, tstp, m, p.a2, p.b1);
                        let xles_late = ga.get_less(tstp, m, p.a1, p.a2)
                            * gb.get_less(tstp, m, p.b1, p.b2)
                            * (gc.get_less(m, tstp, p.a2, p.b1)
                                - gc.get_ret(tstp, m, p.b1, p.a2).conj());
                        let xgtr = gtr(&ga, tstp, m, p.a1, p.a2)
                            * gtr(&gb, tstp, m, p.b1, p.b2)
                            * gc.get_less(m, tstp, p.a2, p.b1);
                        let old = want.get_ret(tstp, m, p.c1, p.c2);
                        want.set_ret(tstp, m, p.c1, p.c2, old + weight * v * (xgtr - xles_late));
                        let old = want.get_less(m, tstp, p.c1, p.c2);
                        want.set_less(m, tstp, p.c1, p.c2, old + weight * v_les * xles);
                    }
                }
                for m in 0..=ntau {
                    for p in &pairs {
                        let v = vertex(p, tstp as usize, initial);
                        let rmix = gc.get_lmix(tstp, ntau - m, p.b1, p.a2).conj();
                        let x = ga.get_lmix(tstp, m, p.a1, p.a2)
                            * gb.get_lmix(tstp, m, p.b1, p.b2)
                            * rmix;
                        let old = want.get_lmix(tstp, m, p.c1, p.c2);
                        want.set_lmix(tstp, m, p.c1, p.c2, old + weight * v * x);
                    }
                }
            }
            let diff = max_abs_difference(&c, &want, tstp);
            assert!(diff < 1e-13, "tstp = {tstp}: {diff:.3e}");
        }
    }

    /// The exchange kernel on the two-site dimer of the quick profile is
    /// zero when the vertex has no off-site entry and `G` is
    /// spin-block-diagonal: the exchange term of the on-site Hubbard
    /// interaction vanishes.
    #[test]
    fn onsite_exchange_vanishes_for_a_spin_diagonal_g() {
        let (d, nt, ntau) = (4, 3, 4);
        let mut state = 0x123456789abcdef0u64;
        let mut g = random_green(d, nt, ntau, &mut state);
        // make G spin-block-diagonal: zero the spin-off-diagonal elements
        let spin = |a: usize| a % 2;
        let zero = |blk: &mut [Complex]| {
            for a in 0..d {
                for b in 0..d {
                    if spin(a) != spin(b) {
                        blk[a * d + b] = Complex::ZERO;
                    }
                }
            }
        };
        for t in 0..=nt {
            for m in 0..=t {
                let k = g.ret.idx(t, m);
                zero(g.ret.block_mut(k));
                let k = g.less.idx(m, t);
                zero(g.less.block_mut(k));
            }
            for m in 0..=ntau {
                let k = g.lmix.idx(t, m);
                zero(g.lmix.block_mut(k));
            }
        }
        for m in 0..=ntau {
            for a in 0..d {
                for b in 0..d {
                    if spin(a) != spin(b) {
                        g.set_mat(m, a, b, Complex::ZERO);
                    }
                }
            }
        }
        // the on-site vertex of the dimer, U = 1 on both sites
        let mut v = DenseMat::zeros(d);
        for i in 0..2 {
            v.set(2 * i, 2 * i + 1, Complex::ONE);
            v.set(2 * i + 1, 2 * i, Complex::ONE);
        }
        let vertex = vec![v.clone(); nt as usize + 2];
        let pairs = all_pairs(d);
        let contour = Contour::new(nt, ntau, d as i64, d as i64, 1.0, 5.0);
        for tstp in [MATSUBARA, 0, 1, 3] {
            let mut c = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            exchange_step(tstp, &mut c, &g, &pairs, &vertex, -Complex::ONE);
            let zero = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            assert_eq!(max_abs_difference(&c, &zero, tstp), 0.0, "tstp = {tstp}");
        }
    }
}
