//
// Project : QuYuan (曲院)
// File    : src/sigma/tph.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the T-matrix approximation in the particle-hole channel
//

//!
//! The T-matrix approximation of a real-space cluster in the
//! particle-hole channel (`docs/theory/tph.md`) with the on-site Hubbard
//! interaction and explicit spin: the bubble of the spin `sigma`,
//! `Phi^sigma_ij = -i G_{ij sigma}(t, t') G_{ji, -sigma}(t', t)`, as the
//! pairwise contraction `bubble1` of the kernels, carried on the spin
//! diagonal of the block; the ladder
//! `T^sigma = (1 - Phi^sigma V)^{-1} Phi^sigma` solved by the VIE2 of the
//! library through the ladder core (`src/sigma/ladder.rs`: the sign of
//! the channel is negative, the vertex is diagonal in the spin); `W = V T V`;
//! and the self-energy `Sigma_{a b} = i W_{a b} G_{a' b'}(t, t')` as the
//! pairwise contraction `bubble2` with the opposite-spin line at the same
//! arguments. The Hartree term is the only instantaneous part and goes
//! into `h_eff` as in `born2.rs`; the exchange channel vanishes for the
//! on-site interaction.
//!
//! *Remarks* : *Spin*
//!
//! In the spin-symmetric case `Phi^sigma` is the density bubble and the
//! equations are those of GW (the RPA of the density channel).
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::Pair;
use crate::model::Cluster;
use crate::sigma::ladder::LadderCore;
use crate::sigma::{SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::kernels::{bubble1_step, bubble2_step, clear_step};
use crate::sigma::ladder::vertex_spin_diagonal;

/// The sign of the particle-hole channel: `F = -Phi V`.
const SIGN: f64 = -1.0;

/// The T-matrix approximation in the particle-hole channel: the
/// Hartree-Fock term and the self-energy `i [V T V] G`. The non-local
/// `V_ij` channel is deferred (`docs/theory/vertex.md`, section 5): the
/// cluster must have no `V_ij` bond.
pub struct TMatrixPH {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The pairs of the bubble.
    bubble_pairs: Vec<Pair>,

    /// The pairs of the self-energy.
    sigma_pairs: Vec<Pair>,
}

impl TMatrixPH {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the cluster has a `V_ij` bond or a
    /// Kanamori `U'` or `J`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> TMatrixPH {
        assert!(
            !cluster.has_kanamori(),
            "TPH: the cluster carries a Kanamori U' or J, whose ladder channel is not delivered (docs/theory/kanamori.md, section 6)"
        );
        assert!(
            !cluster.has_v(),
            "TPH: the cluster has a non-local V_ij bond, which the particle-hole ladder does not treat (docs/theory/vertex.md, section 5)"
        );
        TMatrixPH {
            core: LadderCore::new(cluster, nt, hstep, "TPH", vertex_spin_diagonal),
            bubble_pairs: bubble_pairs(cluster.n_site_orbitals()),
            sigma_pairs: sigma_pairs(cluster.n_site_orbitals()),
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.core.sigma_hartree_at(tstp)
    }
}

impl SelfEnergy for TMatrixPH {
    fn name(&self) -> &'static str {
        "TPH"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let (bubble_pairs, sigma_pairs) = (&self.bubble_pairs, &self.sigma_pairs);
        let bubble =
            |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| bubble(tstp, g, bubble_pairs, p);
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            self_energy(tstp, g, w, sigma_pairs, s)
        };
        self.core
            .write_matsubara(ctx, g, sigma, h_eff, &bubble, SIGN, &self_energy)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let (bubble_pairs, sigma_pairs) = (&self.bubble_pairs, &self.sigma_pairs);
        let bubble =
            |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| bubble(tstp, g, bubble_pairs, p);
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            self_energy(tstp, g, w, sigma_pairs, s)
        };
        self.core
            .write_start(ctx, g, sigma, h_eff, &bubble, SIGN, &self_energy)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let (bubble_pairs, sigma_pairs) = (&self.bubble_pairs, &self.sigma_pairs);
        let bubble =
            |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| bubble(tstp, g, bubble_pairs, p);
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            self_energy(tstp, g, w, sigma_pairs, s)
        };
        self.core
            .write_step(ctx, tstp, g, sigma, h_eff, &bubble, SIGN, &self_energy)
    }

    fn reset(&mut self) {}
}

/// The pairs of the bubble of `n` site-orbitals: the output element
/// `(a, b)` of spin `s`, the line `A = G_{a b}(t, t')` and the
/// opposite-spin line `B = G_{b' a'}` read swapped as `G_{b' a'}(t', t)`.
fn bubble_pairs(n: usize) -> Vec<Pair> {
    (0..n)
        .flat_map(|i| {
            (0..n).flat_map(move |j| {
                (0..SPIN).map(move |s| Pair {
                    c1: SPIN * i + s,
                    c2: SPIN * j + s,
                    a1: SPIN * i + s,
                    a2: SPIN * j + s,
                    b1: SPIN * i + (1 - s),
                    b2: SPIN * j + (1 - s),
                })
            })
        })
        .collect()
}

/// The pairs of the self-energy of `n` site-orbitals: the output element
/// `(a, b)`, the opposite-spin line `A = G_{a' b'}(t, t')` and
/// `B = W_{a b}`.
fn sigma_pairs(n: usize) -> Vec<Pair> {
    (0..n)
        .flat_map(|i| {
            (0..n).flat_map(move |j| {
                (0..SPIN).map(move |s| Pair {
                    c1: SPIN * i + s,
                    c2: SPIN * j + s,
                    a1: SPIN * i + (1 - s),
                    a2: SPIN * j + (1 - s),
                    b1: SPIN * i + s,
                    b2: SPIN * j + s,
                })
            })
        })
        .collect()
}

/// `Phi^sigma = -i G_{a b}(t, t') G_{b' a'}(t', t)` of the step: the
/// pairwise contraction of the kernels.
fn bubble(tstp: i64, g: &ContourGreen, pairs: &[Pair], phi: &mut ContourGreen) {
    clear_step(tstp, phi);
    bubble1_step(tstp, phi, g, g, g, g, pairs, Complex::new(-1.0, 0.0));
}

/// `Sigma_{a b} = i W_{a b} G_{a' b'}(t, t')` of the step: the pairwise
/// contraction of the kernels, into a cleared step.
fn self_energy(
    tstp: i64,
    g: &ContourGreen,
    w: &ContourGreen,
    pairs: &[Pair],
    sigma: &mut ContourGreen,
) {
    clear_step(tstp, sigma);
    bubble2_step(tstp, sigma, g, g, w, w, pairs, Complex::new(1.0, 0.0));
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, Sign};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::convolution::convolution;
    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::driver::residual::Rows;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling};
    use crate::sigma::{GW, SecondBorn};

    use crate::driver::residual::vie2_residual;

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

    /// The context of a grid with `nt` steps, `h = 0.1` and the solver
    /// order 2.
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
            anderson: 5,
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

    /// A spin-dependent random Hermitian hopping of the dimer.
    fn hopping(state: &mut u64) -> DenseMat {
        let mut h = DenseMat::zeros(4);
        for s in 0..SPIN {
            for i in 0..2 {
                for j in i..2 {
                    let z = random(state).scale(0.4);
                    let z = if i == j { Complex::new(z.re, 0.0) } else { z };
                    h.set(SPIN * i + s, SPIN * j + s, z);
                    h.set(SPIN * j + s, SPIN * i + s, z.conj());
                }
            }
        }
        h
    }

    /// A spin-independent random Hermitian hopping of the dimer.
    fn symmetric_hopping(state: &mut u64) -> DenseMat {
        let mut h = DenseMat::zeros(4);
        for i in 0..2 {
            for j in i..2 {
                let z = random(state).scale(0.4);
                let z = if i == j { Complex::new(z.re, 0.0) } else { z };
                for s in 0..SPIN {
                    h.set(SPIN * i + s, SPIN * j + s, z);
                    h.set(SPIN * j + s, SPIN * i + s, z.conj());
                }
            }
        }
        h
    }

    /// A fixed input `G` of one block: the free solution of `h0`.
    fn fixed_input(contour: &Contour, h0: &DenseMat) -> GreenSet {
        let mut g = GreenSet::zeros(contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let mut gb = ContourGreen::new(contour, Sign::Fermi, Complex::ZERO);
        from_ham(&mut gb, 0.3, h0, 5.0, 0.1);
        g.get_mut(KPointIdx(0), 0).memcpy_from(&gb);
        g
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

    /// `s` times every stored element of `g`.
    fn scaled(g: &ContourGreen, s: f64) -> ContourGreen {
        let mut out = g.clone();
        for z in out
            .mat
            .raw_mut()
            .iter_mut()
            .chain(out.ret.raw_mut())
            .chain(out.lmix.raw_mut())
            .chain(out.less.raw_mut())
        {
            *z = s * *z;
        }
        out
    }

    /// Runs every entry of `approx` on the fixed input `g` and returns
    /// the self-energy block of the single point.
    fn run(
        approx: &mut impl SelfEnergy,
        ctx: &SolverContext,
        g: &GreenSet,
        h: &HamiltonianSet,
        nt: i64,
    ) -> ContourGreen {
        let mut sigma = GreenSet::zeros(ctx.contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let mut h_eff = h.clone();
        approx.matsubara(ctx, g, &mut sigma, &mut h_eff).unwrap();
        approx.start(ctx, g, &mut sigma, &mut h_eff).unwrap();
        for tstp in ctx.order() + 1..=nt {
            approx.step(ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
        }
        sigma.get(KPointIdx(0), 0).clone()
    }

    /// Case R: the T-matrix solves `T + F * T = Phi` on every stored
    /// element, in the convention of the solver.
    #[test]
    fn t_matrix_satisfies_its_equation() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &hopping(&mut 3));
        let mut approx = TMatrixPH::new(&dimer(Coupling::constant(0.8)), 4, 0.1);
        let _ = run(&mut approx, &ctx, &g, &h, 4);
        let ws = approx.core.workspace.as_ref().unwrap();
        let r = vie2_residual(
            Rows::All,
            &ws.solution,
            &ws.kernel,
            &ws.kernel_cc,
            &ws.source,
            &integ,
            5.0,
            0.1,
        );
        eprintln!(
            "T + F*T - Phi: mat {:.3e}, ret {:.3e}, less {:.3e}, lmix {:.3e}; |T| = {:.3e}",
            r.mat,
            r.ret,
            r.less,
            r.lmix,
            distance(&ws.solution, &scaled(&ws.solution, 0.0))
        );
        // the equal-time retarded blocks: T^R(t, t) = Phi^R(t, t)
        let (t, phi) = (&ws.solution, &ws.source);
        for t_ in 0..=4 {
            let k = t.ret.idx(t_, t_);
            let d = t
                .ret
                .block(k)
                .iter()
                .zip(phi.ret.block(k))
                .map(|(x, y)| (*x - *y).abs())
                .fold(0.0, f64::max);
            assert!(d <= 1e-13, "T^R({t_}, {t_}) vs Phi^R: {d:.3e}");
        }
        assert!(r.mat <= 1e-9 && r.ret <= 1e-9 && r.less <= 1e-9 && r.lmix <= 1e-9);
    }

    /// Case W: the weak-coupling expansion at a fixed spin-asymmetric
    /// input: `Sigma = U^2 S_2 + U^3 S_3 + O(U^4)` with `S_2` the second
    /// Born self-energy and `S_3` the third order of the ladder,
    /// `i V (Phi V Phi) V G`, formed independently by the full
    /// convolution of the library.
    #[test]
    fn weak_coupling_expansion() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &hopping(&mut 5));
        let gb = g.get(KPointIdx(0), 0);
        let tph = |u: f64| {
            run(
                &mut TMatrixPH::new(&dimer(Coupling::constant(u)), 4, 0.1),
                &ctx,
                &g,
                &h,
                4,
            )
        };
        let born = |u: f64| {
            run(
                &mut SecondBorn::new(&dimer(Coupling::constant(u)), 4, 0.1),
                &ctx,
                &g,
                &h,
                4,
            )
        };
        let (bubble_pairs, sigma_pairs) = (bubble_pairs(2), sigma_pairs(2));
        let map_blocks =
            |f: &mut ContourGreen, g: &ContourGreen, op: &dyn Fn(&DenseMat) -> DenseMat| {
                for m in 0..=contour.ntau as usize {
                    let b = DenseMat::from_slice(4, 4, g.mat.block(m));
                    f.mat.block_mut(m).copy_from_slice(op(&b).raw());
                }
                for t in 0..=4i64 {
                    for m in 0..=t {
                        let k = g.ret.idx(t, m);
                        let b = DenseMat::from_slice(4, 4, g.ret.block(k));
                        f.ret.block_mut(k).copy_from_slice(op(&b).raw());
                        let k = g.less.idx(m, t);
                        let b = DenseMat::from_slice(4, 4, g.less.block(k));
                        f.less.block_mut(k).copy_from_slice(op(&b).raw());
                    }
                    for m in 0..=contour.ntau {
                        let k = g.lmix.idx(t, m);
                        let b = DenseMat::from_slice(4, 4, g.lmix.block(k));
                        f.lmix.block_mut(k).copy_from_slice(op(&b).raw());
                    }
                }
            };
        // the independent third order of the ladder, with the sign of the
        // channel: W3 = V (Phi V Phi) V and Sigma3 = i W3 G
        let third_order = |u: f64| {
            let v = vertex_spin_diagonal(&[u, u], 4);
            let mut phi = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            for &tstp in &[MATSUBARA, 0, 1, 2, 3, 4] {
                bubble(tstp, gb, &bubble_pairs, &mut phi);
            }
            let mut phi_v = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            let mut v_phi = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            map_blocks(&mut phi_v, &phi, &|b| b.mat_mul(&v));
            map_blocks(&mut v_phi, &phi, &|b| v.mat_mul(b));
            let mut pvp = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            convolution(&mut pvp, &phi_v, &v_phi, None, &phi, &phi, &integ, 5.0, 0.1);
            let vertex = vec![v.clone(); 6];
            let mut w3 = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            for &tstp in &[MATSUBARA, 0, 1, 2, 3, 4] {
                crate::sigma::ladder::screen(tstp, &pvp, &vertex, &mut w3);
            }
            let mut sigma3 = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            for &tstp in &[MATSUBARA, 0, 1, 2, 3, 4] {
                self_energy(tstp, gb, &w3, &sigma_pairs, &mut sigma3);
            }
            sigma3
        };
        let (s1, s2, s4) = (tph(0.2), tph(0.1), tph(0.05));
        let (b1, b2, b4) = (born(0.2), born(0.1), born(0.05));
        // the U^2 coefficient is the second Born one and the next term is
        // of order U^3: (S_tph(U) - S_2B(U)) / U^3 converges as U -> 0
        let (d1, d2, d4) = (
            distance(&s1, &b1) / 0.2f64.powi(3),
            distance(&s2, &b2) / 0.1f64.powi(3),
            distance(&s4, &b4) / 0.05f64.powi(3),
        );
        eprintln!("|TPH - 2B|/U^3: {d1:.6}, {d2:.6}, {d4:.6}");
        assert!(
            (d1 - d4).abs() < 0.25 * d4.abs(),
            "the difference scales as U^3: {d1} vs {d4}"
        );
        // ... and the coefficient is the third order of the ladder:
        // S_tph(U) - S_2B(U) = U^3 S_3 + O(U^5), elementwise at U = 0.05
        let s3 = third_order(1.0);
        let norm3 = distance(&s3, &scaled(&s3, 0.0));
        let u3 = Complex::new(0.05f64.powi(3), 0.0);
        let mut worst = 0.0f64;
        for ((x, y), z) in s4
            .mat
            .raw()
            .iter()
            .chain(s4.ret.raw())
            .chain(s4.lmix.raw())
            .chain(s4.less.raw())
            .zip(
                b4.mat
                    .raw()
                    .iter()
                    .chain(b4.ret.raw())
                    .chain(b4.lmix.raw())
                    .chain(b4.less.raw()),
            )
            .zip(
                s3.mat
                    .raw()
                    .iter()
                    .chain(s3.ret.raw())
                    .chain(s3.lmix.raw())
                    .chain(s3.less.raw()),
            )
        {
            worst = worst.max((*x - *y - u3 * *z).abs());
        }
        eprintln!(
            "TPH - 2B - U^3 S_3 at U = 0.05: {worst:.3e} against |U^3 S_3| = {:.3e}",
            0.05f64.powi(3) * norm3
        );
        assert!(
            worst < 0.15 * 0.05f64.powi(3) * norm3,
            "the U^3 coefficient is not the ladder's third order"
        );
    }

    /// Case S: on a spin-symmetric input the particle-hole ladder is the
    /// RPA of the density channel: the T-matrix of the particle-hole
    /// channel equals GW at weak coupling up to the `U^3` term that GW
    /// lacks.
    #[test]
    fn spin_symmetric_input_is_gw() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 9));
        let tph = |u: f64| {
            run(
                &mut TMatrixPH::new(&dimer(Coupling::constant(u)), 4, 0.1),
                &ctx,
                &g,
                &h,
                4,
            )
        };
        let gw = |u: f64| {
            run(
                &mut GW::new(&dimer(Coupling::constant(u)), 4, 0.1),
                &ctx,
                &g,
                &h,
                4,
            )
        };
        // the two agree at order U^2: the difference scales as U^3
        let (d1, d2) = (
            distance(&tph(0.1), &gw(0.1)) / 0.1f64.powi(3),
            distance(&tph(0.05), &gw(0.05)) / 0.05f64.powi(3),
        );
        eprintln!("|TPH - GW|/U^3: {d1:.6}, {d2:.6}");
        assert!(
            (d1 - d2).abs() < 0.3 * d2.abs(),
            "the difference scales as U^3: {d1} vs {d2}"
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
        let _ = TMatrixPH::new(&cluster, 2, 0.1);
    }
}
