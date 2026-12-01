//
// Project : QuYuan (曲院)
// File    : src/sigma/born2.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second Born approximation of a cluster
//

//!
//! The second Born approximation of a real-space cluster
//! (`docs/theory/born2.md`): the Hartree term of the on-site `U`, written
//! into `h_eff`, and the second-order self-energy
//!
//! ```math
//! \Sigma^{(2)}_{a b}(t, t') = U_i(t) U_j(t')
//!     G_{a b}(t, t') G_{a b}(t, t') G_{b' a'}(t', t),
//! ```
//!
//! with `a = (i, sigma)`, `b = (j, sigma)`, `a' = (i, -sigma)` and
//! `b' = (j, -sigma)`, written as the two-time self-energy by the minimal
//! on-site kernel of section 3 of the document.
//!
//! *Remarks* : *Index*
//!
//! The cluster is one dense block with the spin-orbital `(i, sigma)` at
//! `2 i + sigma`, `i` the site-orbital.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::Cluster;
use crate::sigma::{SelfEnergy, SolveError};

use crate::greens::SPIN;

/// The second Born approximation of a cluster: the Hartree term and the
/// second-order self-energy of the on-site `U`. The cluster must have no
/// non-local `V_ij` bond (they enter at P7).
#[derive(Clone, Debug)]
pub struct SecondBorn {
    /// `Sigma^H` of the library steps `0..=nt`, then the Matsubara slot
    /// (the initial state); recorded for the energy observables.
    sigma_h: Vec<DenseMat>,

    /// The on-site couplings `U_i(t)` of the library steps `0..=nt`, then
    /// the Matsubara slot (the initial values).
    u: Vec<Vec<f64>>,
}

impl SecondBorn {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the cluster has a `V_ij` bond.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> SecondBorn {
        assert!(nt >= 1, "SecondBorn: at least one real-time step");
        assert!(
            !cluster.has_v(),
            "SecondBorn: the cluster has a non-local V_ij bond, which the second Born approximation of this stage does not treat"
        );
        let n = cluster.n_site_orbitals();
        let d = cluster.n_spin_orbitals();
        let mut u = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            u.push((0..n).map(|i| cluster.u_at(i, t)).collect());
        }
        u.push((0..n).map(|i| cluster.u_initial(i)).collect());
        SecondBorn {
            sigma_h: vec![DenseMat::zeros(d); nt as usize + 2],
            u,
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[Self::index(tstp, self.sigma_h.len())]
    }

    /// The position of the step `tstp` in the per-step records; the last
    /// entry is the Matsubara slot.
    fn index(tstp: i64, len: usize) -> usize {
        if tstp == MATSUBARA {
            len - 1
        } else {
            assert!(
                (0..len - 1).contains(&(tstp as usize)),
                "SecondBorn: step {tstp} out of range"
            );
            tstp as usize
        }
    }

    /// Writes `Sigma^{(2)}` of the step `tstp` into `sigma` and adds
    /// `Sigma^H` of the step to `h_eff[tstp]`, for every block; records
    /// the Hartree block of the last block.
    fn write(
        &mut self,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let t_index = Self::index(tstp, self.sigma_h.len());
        let u = &self.u[Self::index(tstp, self.u.len())];
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            write_second_order(gb, &self.u, tstp, sb);
            let rho = density_matrix(gb, tstp);
            let sh = hartree(u, &rho);
            for (x, y) in hb.block_mut(tstp).iter_mut().zip(sh.raw()) {
                *x += *y;
            }
            last = Some(sh);
        }
        if let Some(sh) = last {
            self.sigma_h[t_index] = sh;
        }
        Ok(())
    }
}

impl SelfEnergy for SecondBorn {
    fn name(&self) -> &'static str {
        "2B"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(MATSUBARA, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for tstp in 0..=ctx.order() {
            self.write(tstp, g, sigma, h_eff)?;
        }
        Ok(())
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

/// The Hartree block of the on-site `U`: `U_i n_{i, -sigma}` on the
/// diagonal, from the density matrix `rho`.
fn hartree(u: &[f64], rho: &DenseMat) -> DenseMat {
    let d = rho.nrows();
    let n = d / SPIN;
    let mut out = DenseMat::zeros(d);
    for (i, &ui) in u.iter().enumerate().take(n) {
        for s in 0..SPIN {
            let a = SPIN * i + s;
            let opposite = rho.get(SPIN * i + (1 - s), SPIN * i + (1 - s)).re;
            out.set(a, a, Complex::new(ui * opposite, 0.0));
        }
    }
    out
}

/// The minimal on-site kernel (`docs/theory/born2.md`, section 3): writes
/// the Matsubara component at `MATSUBARA` and otherwise the retarded row,
/// the lesser column and the left-mixing row of the step `tstp` of
/// `sigma`, from `g` and the on-site couplings `u` per step (the last
/// entry the initial values, at the Matsubara end of the lmix row).
fn write_second_order(g: &ContourGreen, u: &[Vec<f64>], tstp: i64, sigma: &mut ContourGreen) {
    let d2 = g.size2;
    let n = g.size1 / SPIN;
    let at = |blk: &[Complex], a: usize, b: usize| blk[a * d2 + b];
    let initial = u.len() - 1;
    let i_c = Complex::new(0.0, 1.0);
    // the pairs (a, b) of the same spin with the opposite-spin partners
    // (a', b'); the pair of the transposed indices is at `pair(b, a)`
    let pairs: Vec<(usize, usize, usize, usize)> = (0..n)
        .flat_map(|i| {
            (0..n).flat_map(move |j| {
                (0..SPIN).map(move |s| {
                    (
                        SPIN * i + s,
                        SPIN * j + s,
                        SPIN * i + (1 - s),
                        SPIN * j + (1 - s),
                    )
                })
            })
        })
        .collect();
    let pair = |a: usize, b: usize| (a / SPIN * n + b / SPIN) * SPIN + a % SPIN;
    if tstp == MATSUBARA {
        let ntau = g.ntau as i64;
        let u_init = &u[initial];
        for &(a, b, _, _) in &pairs {
            let f = u_init[a / SPIN] * u_init[b / SPIN];
            let (ap, bp) = (a - a % SPIN + (1 - a % SPIN), b - b % SPIN + (1 - b % SPIN));
            for m in 0..=ntau {
                let am = at(g.mat.block(m as usize), a, b);
                let ym = at(g.mat.block((ntau - m) as usize), bp, ap);
                sigma.mat.block_mut(m as usize)[a * d2 + b] = f * am * am * ym;
            }
        }
        return;
    }
    let ntau = g.ntau as i64;
    let u_t = &u[tstp as usize];
    let u_init = &u[initial];
    for m in 0..=tstp {
        let u_m = &u[m as usize];
        let les = g.less.block(g.less.idx(m, tstp));
        let ret = g.ret.block(g.ret.idx(tstp, m));
        // the polarization of every pair: the greater and lesser at (t, t_m)
        // and the lesser at (t_m, t), before the screening
        let mut p_gtr = vec![Complex::ZERO; pairs.len()];
        let mut p_les = vec![Complex::ZERO; pairs.len()];
        let mut p_col = vec![Complex::ZERO; pairs.len()];
        for (p, &(a, b, ap, bp)) in pairs.iter().enumerate() {
            let bles21_tt1 = -at(les, ap, bp).conj();
            let bgtr21_tt1 = at(ret, bp, ap) + bles21_tt1;
            // the partner line at the reversed arguments (t_m, t)
            let bles21_t1t = at(les, bp, ap);
            let bgtr21_t1t = -at(ret, ap, bp).conj() + bles21_t1t;
            let ales12_tt1 = -at(les, b, a).conj();
            let agtr12_tt1 = at(ret, a, b) + ales12_tt1;
            p_gtr[p] = -i_c * agtr12_tt1 * bles21_t1t;
            p_les[p] = -i_c * ales12_tt1 * bgtr21_t1t;
            p_col[p] = -i_c * at(les, a, b) * bgtr21_tt1;
        }
        // the screening and the self-energy: `bubble2` reads the transposed
        // lesser column of the screened interaction through the adjoint
        // relation
        for (p, &(a, b, _, _)) in pairs.iter().enumerate() {
            let f = u_t[a / SPIN] * u_m[b / SPIN];
            let q = pair(b, a);
            let a_les_row = -at(les, b, a).conj();
            let a_gtr = at(ret, a, b) + a_les_row;
            let w_gtr = f * (p_gtr[p] - p_les[p] - p_col[q].conj());
            let w_les_row = -f * p_col[q].conj();
            sigma.ret.block_mut(sigma.ret.idx(tstp, m))[a * d2 + b] =
                i_c * (a_gtr * w_gtr - a_les_row * w_les_row);
            sigma.less.block_mut(sigma.less.idx(m, tstp))[a * d2 + b] =
                i_c * at(les, a, b) * (f * p_col[p]);
        }
    }
    for m in 0..=ntau {
        for &(a, b, ap, bp) in &pairs {
            let f = u_t[a / SPIN] * u_init[b / SPIN];
            let a_l = at(g.lmix.block(g.lmix.idx(tstp, m)), a, b);
            let y_l = at(g.lmix.block(g.lmix.idx(tstp, ntau - m)), ap, bp);
            sigma.lmix.block_mut(sigma.lmix.idx(tstp, m))[a * d2 + b] = f * a_l * a_l * y_l.conj();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, Sign, TimeFunction};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::convolution::{bubble1, bubble2};
    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::typed::{MatsubaraSolver, Solver};
    use crate::driver::SolverContext;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling, Drive};

    /// A dimer with hopping `t = 1` and the on-site `u` on both sites.
    fn dimer(u: Coupling) -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![u; 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap()
    }

    /// The context of a grid with `nt` steps and the solver order 2.
    fn context(nt: i64) -> (Contour, Integrator, Solver) {
        let contour = Contour::new(nt, 8, 4, 4, nt as f64 * 0.1, 5.0);
        let solver = Solver {
            nt,
            ntau: 8,
            tmax: nt as f64 * 0.1,
            beta: 5.0,
            order: 2,
            threads: 1,
            method: MatsubaraSolver::Fixpoint,
            mats_tol: 1e-13,
            mats_max_iter: 200,
            mix: 1.0,
            start_tol: 1e-13,
            start_max_iter: 200,
            step_tol: 1e-13,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
        };
        (contour, Integrator::new(2), solver)
    }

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

    /// Fills every stored element of `g` with pseudo-random numbers.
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

    /// The largest distance of the stored elements of `a` and `b`.
    fn distance(a: &ContourGreen, b: &ContourGreen) -> f64 {
        let mut worst = 0.0f64;
        for (x, y) in a
            .mat
            .raw()
            .iter()
            .chain(a.ret.raw())
            .chain(a.lmix.raw())
            .chain(a.less.raw())
            .zip(
                b.mat
                    .raw()
                    .iter()
                    .chain(b.ret.raw())
                    .chain(b.lmix.raw())
                    .chain(b.less.raw()),
            )
        {
            worst = worst.max((*x - *y).abs());
        }
        worst
    }

    /// Copies the element `(c1, c2)` of the step `tstp` of `src` into
    /// `dst`, scaled by `s`: the Matsubara component at `MATSUBARA`, and
    /// otherwise the retarded row, the lesser column and the lmix row.
    fn scale_step(
        src: &ContourGreen,
        dst: &mut ContourGreen,
        tstp: i64,
        c1: usize,
        c2: usize,
        s: f64,
    ) {
        let d2 = src.size2;
        if tstp == MATSUBARA {
            for m in 0..=src.ntau {
                let v = src.mat.block(m)[c1 * d2 + c2];
                dst.mat.block_mut(m)[c1 * d2 + c2] = v.scale(s);
            }
            return;
        }
        let ntau = src.ntau as i64;
        for m in 0..=tstp {
            let v = src.ret.block(src.ret.idx(tstp, m))[c1 * d2 + c2];
            dst.ret.block_mut(dst.ret.idx(tstp, m))[c1 * d2 + c2] = v.scale(s);
            let v = src.less.block(src.less.idx(m, tstp))[c1 * d2 + c2];
            dst.less.block_mut(dst.less.idx(m, tstp))[c1 * d2 + c2] = v.scale(s);
        }
        for m in 0..=ntau {
            let v = src.lmix.block(src.lmix.idx(tstp, m))[c1 * d2 + c2];
            dst.lmix.block_mut(dst.lmix.idx(tstp, m))[c1 * d2 + c2] = v.scale(s);
        }
    }

    /// The minimal kernel agrees, element by element, with the
    /// composition of the library's bubbles that `chain_2b` uses: the
    /// polarization as `bubble1` of the pair `(a, b)` with the
    /// opposite-spin partners, scaled by `-U_i U_j`, and the self-energy
    /// as `bubble2` of `G` with it, at `MATSUBARA` and at every step, on
    /// the free `G` of a random hermitian Hamiltonian with a constant `U`.
    #[test]
    fn kernel_matches_the_library_bubbles() {
        let contour = Contour::new(3, 4, 4, 4, 0.3, 5.0);
        // a physical `G`: the free solution of a random hermitian Hamiltonian
        // (the adjoint relations between the stored blocks are needed, a
        // randomly filled function would not be consistent)
        let mut h0 = DenseMat::zeros(4);
        let mut state = 3u64;
        for a in 0..4 {
            for b in a..4 {
                let z = random(&mut state).scale(0.4);
                let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                h0.set(a, b, z);
                h0.set(b, a, z.conj());
            }
        }
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        from_ham(&mut g, 0.3, &h0, 5.0, 0.1);
        let u = [0.7, -1.3];
        let steps: Vec<Vec<f64>> = (0..5).map(|_| u.to_vec()).collect();
        // the polarization and the screened interaction are bosonic, one
        // object for all pairs: `bubble2` reads the transposed elements of
        // the screened interaction, so every pair is written before any
        // self-energy is formed (the order of `chain_2b`)
        let (mut p, mut w) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let steps_list = [MATSUBARA, 0, 1, 2, 3];
        let mut pairs = Vec::new();
        for i in 0..2 {
            for j in 0..2 {
                for s in 0..SPIN {
                    pairs.push((
                        SPIN * i + s,
                        SPIN * j + s,
                        SPIN * i + (1 - s),
                        SPIN * j + (1 - s),
                    ));
                }
            }
        }
        for &(a, b, ap, bp) in &pairs {
            for &tstp in &steps_list {
                bubble1(tstp, &mut p, a, b, &g, &g, a, b, &g, &g, ap, bp);
            }
        }
        for &(a, b, _, _) in &pairs {
            for &tstp in &steps_list {
                scale_step(&p, &mut w, tstp, a, b, -u[a / SPIN] * u[b / SPIN]);
            }
        }
        let mut reference = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for &(a, b, _, _) in &pairs {
            for &tstp in &steps_list {
                bubble2(tstp, &mut reference, a, b, &g, &g, a, b, &w, &w, a, b);
            }
        }
        let mut mine = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for &tstp in &[MATSUBARA, 0, 1, 2, 3] {
            write_second_order(&g, &steps, tstp, &mut mine);
        }
        let diff = distance(&mine, &reference);
        assert!(diff <= 1e-14, "kernel vs library bubbles: {diff:.3e}");
    }

    /// Case W: for a fixed input `G` the second-order self-energy is
    /// homogeneous of degree two in the couplings (`Sigma(U/2) = Sigma(U)/4`)
    /// and carries the factor `U_i(t) U_j(t')` element by element: a step
    /// drive of `U` at `t = 0` leaves the Matsubara and lmix components
    /// zero and the elements with both ends after the step nonzero; the
    /// Hartree term is linear in `U` and vanishes with it.
    #[test]
    fn weak_coupling_scaling() {
        let (contour, integ, solver) = context(3);
        let mut hopping = TimeFunction::zeros(3, 4, 4);
        for tstp in -1..=3 {
            let blk = hopping.block_mut(tstp);
            blk[2] = Complex::new(1.0, 0.0);
            blk[8] = Complex::new(1.0, 0.0);
            blk[7] = Complex::new(1.0, 0.0);
            blk[13] = Complex::new(1.0, 0.0);
        }
        let h = HamiltonianSet::from_fn(&contour, SpinLayout::Dense { n_orb: 2 }, 1, |_, _, _| {
            hopping.clone()
        });
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.5,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        randomize(g.get_mut(KPointIdx(0), 0), &mut 11);
        let scale = |u: f64, tstp: i64| {
            let cluster = dimer(Coupling::driven(0.0, u, Drive::step(0.0)));
            let mut approx = SecondBorn::new(&cluster, 3, 0.1);
            let mut sigma = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
            let mut h_eff = h.clone();
            if tstp == MATSUBARA {
                approx.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
            } else {
                approx.step(&ctx, tstp, &g, &mut sigma, &mut h_eff).unwrap();
            }
            (sigma, h_eff, approx.sigma_hartree_at(tstp).clone())
        };
        for &tstp in &[MATSUBARA, 1, 3] {
            let (s1, h1, sh1) = scale(2.0, tstp);
            let (s2, h2, sh2) = scale(1.0, tstp);
            let (a, b) = (s1.get(KPointIdx(0), 0), s2.get(KPointIdx(0), 0));
            // the second-order term scales by 4 ...
            for (x, y) in a
                .ret
                .raw()
                .iter()
                .chain(a.less.raw())
                .chain(a.lmix.raw())
                .chain(a.mat.raw())
                .zip(
                    b.ret
                        .raw()
                        .iter()
                        .chain(b.less.raw())
                        .chain(b.lmix.raw())
                        .chain(b.mat.raw()),
                )
            {
                assert!(
                    (*x - y.scale(4.0)).abs() <= 1e-13,
                    "tstp {tstp}: {x} vs 4 {y}"
                );
            }
            // ... the Hartree term is linear
            for p in 0..4 {
                for q in 0..4 {
                    let (x, y) = (sh1.get(p, q), sh2.get(p, q));
                    assert!((x - y.scale(2.0)).abs() <= 1e-14);
                }
            }
            let (x, y) = (h1.get(KPointIdx(0), 0), h2.get(KPointIdx(0), 0));
            for p in 0..4 {
                for q in 0..4 {
                    let hx =
                        x.block(tstp)[p * 4 + q] - h.get(KPointIdx(0), 0).block(tstp)[p * 4 + q];
                    let hy =
                        y.block(tstp)[p * 4 + q] - h.get(KPointIdx(0), 0).block(tstp)[p * 4 + q];
                    assert!((hx - hy.scale(2.0)).abs() <= 1e-14, "h_eff {p}{q}");
                }
            }
        }
        // the step drive at t = 0: the Matsubara and lmix components vanish
        let (s, _, _) = scale(2.0, 2);
        let sb = s.get(KPointIdx(0), 0);
        for z in sb.mat.raw().iter().chain(sb.lmix.raw()) {
            assert_eq!(*z, Complex::ZERO);
        }
        let mut nonzero = 0;
        for m in 0..=2 {
            for p in 0..4 {
                for q in 0..4 {
                    if sb.ret.block(sb.ret.idx(2, m))[p * 4 + q] != Complex::ZERO
                        || sb.less.block(sb.less.idx(m, 2))[p * 4 + q] != Complex::ZERO
                    {
                        nonzero += 1;
                    }
                }
            }
        }
        assert!(nonzero > 0);
        // U = 0: no self-energy, no Hartree term
        let (s0, h0, sh0) = scale(0.0, 2);
        let sb = s0.get(KPointIdx(0), 0);
        for z in sb
            .ret
            .raw()
            .iter()
            .chain(sb.less.raw())
            .chain(sb.lmix.raw())
        {
            assert_eq!(*z, Complex::ZERO);
        }
        assert_eq!(sh0.raw(), DenseMat::zeros(4).raw());
        assert_eq!(
            h0.get(KPointIdx(0), 0).block(2),
            h.get(KPointIdx(0), 0).block(2)
        );
    }

    /// A cluster with a `V_ij` bond is rejected.
    #[test]
    #[should_panic(expected = "non-local V_ij bond")]
    fn rejects_non_local_bonds() {
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![(0, 1, Coupling::constant(0.5))],
            Coupling::constant(0.0),
        )
        .unwrap();
        let _ = SecondBorn::new(&cluster, 2, 0.1);
    }
}
