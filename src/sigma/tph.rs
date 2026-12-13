//
// Project : QuYuan (曲院)
// File    : src/sigma/tph.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the T-matrix approximation in the particle-hole channel
//

//!
//! The T-matrix approximation of a real-space cluster in the
//! particle-hole channel (`docs/theory/tph.md`,
//! `docs/theory/vertex.md`, section 5) with explicit spin. Without a
//! `V_ij` bond the ladder is the on-site one: the bubble of the spin
//! `sigma`, `Phi^sigma_ij = -i G_{ij sigma}(t, t') G_{ji, -sigma}(t', t)`,
//! as the pairwise contraction `bubble1` of the kernels, carried on the
//! spin diagonal of the block; the ladder
//! `T^sigma = (1 + Phi^sigma V)^{-1} Phi^sigma`, the alternating series of
//! the particle-particle channel, solved by the VIE2 of the library
//! through the ladder core (`src/sigma/ladder.rs`: the sign of the channel
//! is positive, the vertex is diagonal in the spin, `V = U \otimes 1`, so
//! that the rung returns the pair to itself); `W = V T V`;
//! and the self-energy `Sigma_{a b} = i W_{a b} G_{a' b'}(t, t')` as the
//! pairwise contraction `bubble2` with the opposite-spin line at the same
//! arguments. With a `V_ij` bond the ladder is solved in the pair basis of
//! the pairs that carry a bond (`src/sigma/pairs.rs`): the bubble
//! `-i G_{p q}(t, t') G_{s r}(t', t)`, the diagonal rung `V_{p r}` and the
//! self-energy of `docs/theory/vertex.md`, section 5, which reduce to the
//! on-site equations for a spin-block-diagonal `G` when the bond is zero.
//! The Hartree-Fock block of the vertex is the only instantaneous part and
//! as in `born2.rs`; the exchange channel vanishes for the on-site
//! interaction.
//!
//! *Remarks* : *Spin*
//!
//! In the spin-symmetric case `Phi^sigma` is the density bubble: the two
//! approximations agree at the second order and differ from the third
//! order on, since GW keeps the all-plus series (`gw.rs`).
//!
//! *Remarks* : *Sign*
//!
//! The sign of the ladder is settled against the exact Hubbard atom by
//! `tests/flex_sign.rs`: the third order of the ladder enters the exact
//! self-energy with the sign of the particle-particle chain
//! (`docs/theory/tph.md`, section 2).
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::Pair;
use crate::model::{Cluster, Vertex};
use crate::sigma::ladder::{HartreeFock, LadderCore};
use crate::sigma::pairs::{Channel, PairBasis, PairLists};
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::kernels::{bubble1_step, bubble2_step, clear_step};
use crate::sigma::ladder::vertex_spin_diagonal;
use crate::sigma::pairs::{
    bubble as basis_bubble, rung_diagonal, self_energy as basis_self_energy,
};

/// The sign of the particle-hole channel: `F = +Phi V`, as the
/// particle-particle channel.
const SIGN: f64 = 1.0;

/// The T-matrix approximation in the particle-hole channel: the
/// Hartree-Fock term and the self-energy `i [V T V] G`, in the pair basis
/// of `docs/theory/vertex.md`, section 5, when the cluster has a `V_ij`
/// bond and on site otherwise.
pub struct TMatrixPH {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The contraction lists of the pair basis when the cluster has a
    /// `V_ij` bond; `None` selects the on-site lists below.
    pair: Option<PairLists>,

    /// The pairs of the bubble.
    bubble_pairs: Vec<Pair>,

    /// The pairs of the self-energy.
    sigma_pairs: Vec<Pair>,
}

impl TMatrixPH {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`: the ladder in the pair basis when the cluster has
    /// a `V_ij` bond, the on-site ladder of `tph.md` otherwise; panics when
    /// the cluster carries a Kanamori `U'` or `J` (the channels of that
    /// vertex are `KanamoriTPH` and the other approximations of
    /// `docs/theory/kanamori.md`, section 6).
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> TMatrixPH {
        assert!(
            !cluster.has_kanamori(),
            "TPH: the cluster carries a Kanamori U' or J; its particle-hole ladder is KanamoriTPH (docs/theory/kanamori.md, section 6)"
        );
        if cluster.has_v() {
            return TMatrixPH::pair_path(cluster, nt, hstep);
        }
        TMatrixPH {
            core: LadderCore::new(cluster, nt, hstep, "TPH", vertex_spin_diagonal),
            pair: None,
            bubble_pairs: bubble_pairs(cluster.n_site_orbitals()),
            sigma_pairs: sigma_pairs(cluster.n_site_orbitals()),
        }
    }

    /// The ladder in the pair basis of the pairs that carry a bond of the
    /// density-density vertex of `cluster` (`docs/theory/vertex.md`,
    /// section 5), for a cluster with or without a `V_ij` bond: without a
    /// bond the equations are those of the on-site ladder.
    pub(crate) fn pair_path(cluster: &Cluster, nt: i64, hstep: f64) -> TMatrixPH {
        assert!(
            !cluster.has_kanamori(),
            "TPH: the cluster carries a Kanamori U' or J; its particle-hole ladder is KanamoriTPH (docs/theory/kanamori.md, section 6)"
        );
        let d = cluster.n_spin_orbitals();
        let vertex = Vertex::new(cluster, nt, hstep);
        let basis = PairBasis::bonded(cluster, Channel::ParticleHole);
        let rung = rung_diagonal(vertex.blocks(), &basis);
        // the channel of the interaction energy: the rung of the on-site
        // pairs alone
        let onsite = cluster.has_v().then(|| Vertex::onsite(cluster, nt, hstep));
        let tagged = onsite
            .as_ref()
            .map_or_else(Vec::new, |v| rung_diagonal(v.blocks(), &basis));
        TMatrixPH {
            core: LadderCore::from_steps(nt, "TPH", d, rung, HartreeFock::Density(vertex))
                .with_channel(tagged, onsite),
            pair: Some(PairLists::new(&basis, d)),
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

impl TMatrixPH {
    /// The bubble and the self-energy closures of the selected equations:
    /// those of the pair basis when `pair` is given, the on-site ones
    /// otherwise.
    #[allow(clippy::type_complexity)]
    fn closures<'a>(
        pair: Option<&'a PairLists>,
        bubble_pairs: &'a [Pair],
        sigma_pairs: &'a [Pair],
    ) -> (
        impl Fn(i64, &ContourGreen, &mut ContourGreen) + 'a,
        impl Fn(i64, &ContourGreen, &ContourGreen, &mut ContourGreen) + 'a,
    ) {
        let bubble = move |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| match pair {
            Some(lists) => basis_bubble(tstp, Channel::ParticleHole, lists, g, p),
            None => bubble(tstp, g, bubble_pairs, p),
        };
        let self_energy =
            move |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| match pair {
                Some(lists) => basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s),
                None => self_energy(tstp, g, w, sigma_pairs, s),
            };
        (bubble, self_energy)
    }
}

impl SelfEnergy for TMatrixPH {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.core.workspace.as_ref() else {
            return Vec::new();
        };
        // the pair basis of a cluster with a bond `V`, the spin-orbitals
        // otherwise
        let basis = match &self.pair {
            Some(lists) => lists.aux_basis(),
            None => AuxBasis::SpinOrbital,
        };
        Vec::from(ws.auxiliaries(AuxChannel::Hole, basis))
    }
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
        let (bubble, self_energy) =
            TMatrixPH::closures(self.pair.as_ref(), &self.bubble_pairs, &self.sigma_pairs);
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
        let (bubble, self_energy) =
            TMatrixPH::closures(self.pair.as_ref(), &self.bubble_pairs, &self.sigma_pairs);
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
        let (bubble, self_energy) =
            TMatrixPH::closures(self.pair.as_ref(), &self.bubble_pairs, &self.sigma_pairs);
        self.core
            .write_step(ctx, tstp, g, sigma, h_eff, &bubble, SIGN, &self_energy)
    }

    fn resolve_channels(&mut self) {
        self.core.resolve_channels();
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        self.core.hubbard_channel()
    }

    fn reset(&mut self) {}
}

/// The pairs of the bubble of `n` site-orbitals: the output element
/// `(a, b)` of spin `s`, the line `A = G_{a b}(t, t')` and the
/// opposite-spin line `B = G_{b' a'}` read swapped as `G_{b' a'}(t', t)`.
pub(crate) fn bubble_pairs(n: usize) -> Vec<Pair> {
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
pub(crate) fn sigma_pairs(n: usize) -> Vec<Pair> {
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
pub(crate) fn bubble(tstp: i64, g: &ContourGreen, pairs: &[Pair], phi: &mut ContourGreen) {
    clear_step(tstp, phi);
    bubble1_step(tstp, phi, g, g, g, g, pairs, Complex::new(-1.0, 0.0));
}

/// `Sigma_{a b} = i W_{a b} G_{a' b'}(t, t')` of the step: the pairwise
/// contraction of the kernels, into a cleared step.
pub(crate) fn self_energy(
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
    use crate::driver::Rows;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling};
    use crate::sigma::{GW, SecondBorn};

    use crate::driver::vie2_residual;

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

    /// A dimer with hopping `t = 1`, the on-site `u` and the bond `v`
    /// between the two sites; a bond of zero selects the pair basis with
    /// the rungs of the on-site interaction.
    fn bonded(u: f64, v: f64) -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(u); 2],
            vec![(0, 1, Coupling::constant(v))],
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
            mode: Solver::DEFAULT_MODE,
            base: Solver::DEFAULT_BASE.to_string(),
            start_tol: 1e-13,
            start_max_iter: 200,
            step_tol: 1e-13,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
            residual_stride: 1,
            step_anderson: 0,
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
    /// Born self-energy and `S_3` the third order of the alternating
    /// ladder, `-i V (Phi V Phi) V G`, formed independently by the full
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
        // the independent third order of the alternating ladder:
        // W3 = -V (Phi V Phi) V and Sigma3 = i W3 G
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
        let s3 = scaled(&third_order(1.0), -1.0);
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

    /// Case S: on a spin-symmetric input the bubble of the particle-hole
    /// ladder is the density bubble: the T-matrix of the particle-hole
    /// channel agrees with GW at the second order and differs from the
    /// third order on (the alternating chain carries a `U^3` term, the
    /// all-plus chain of the spin-flip vertex none).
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

    /// A cluster with a `V_ij` bond takes the pair basis, a cluster
    /// without one the on-site equations.
    #[test]
    fn selects_the_pair_basis_for_a_non_local_bond() {
        let pair = TMatrixPH::new(&bonded(1.0, 0.5), 2, 0.1);
        assert!(pair.pair.is_some());
        let on_site = TMatrixPH::new(&dimer(Coupling::constant(1.0)), 2, 0.1);
        assert!(on_site.pair.is_none());
    }

    /// A cluster with a Kanamori `U'` or `J` is rejected: the channels of
    /// that vertex are the Kanamori approximations.
    #[test]
    #[should_panic(expected = "Kanamori U' or J")]
    fn rejects_a_kanamori_cluster() {
        let cluster = Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(1.5),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.3); 2],
            vec![Coupling::constant(1.2); 2],
        )
        .unwrap();
        let _ = TMatrixPH::new(&cluster, 2, 0.1);
    }

    /// The pair basis at `V_ij = 0` is the on-site ladder: with a bond of
    /// zero the two paths of `new` agree on every stored element of
    /// `Sigma` for a spin-block-diagonal input.
    #[test]
    fn pair_basis_reduces_to_the_on_site_ladder() {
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
        let on_site = run(
            &mut TMatrixPH::new(&dimer(Coupling::constant(0.8)), 4, 0.1),
            &ctx,
            &g,
            &h,
            4,
        );
        let pair = run(
            &mut TMatrixPH::new(&bonded(0.8, 0.0), 4, 0.1),
            &ctx,
            &g,
            &h,
            4,
        );
        let d = distance(&pair, &on_site);
        eprintln!("TPH pair basis against the on-site ladder at V = 0: {d:.3e}");
        assert!(d <= 1e-12, "the pair basis at V = 0: {d:.3e}");
    }

    /// With every coupling zero the two-time self-energy vanishes.
    #[test]
    fn zero_couplings_give_no_self_energy() {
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
        let sigma = run(
            &mut TMatrixPH::new(&bonded(0.0, 0.0), 4, 0.1),
            &ctx,
            &g,
            &h,
            4,
        );
        assert_eq!(distance(&sigma, &scaled(&sigma, 0.0)), 0.0);
    }

    /// With `U` and `V_ij` scaled by `s` the ladder minus GW falls as
    /// `s^3`: the pair basis carries the direct sunset of order `v^2`, the
    /// exchange term vanishing for the on-site interaction.
    #[test]
    fn weak_coupling_with_v() {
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
        let mut previous = f64::MAX;
        for s in [1.0, 0.5, 0.25] {
            let cluster = bonded(0.3 * s, 0.2 * s);
            let ladder = run(&mut TMatrixPH::new(&cluster, 4, 0.1), &ctx, &g, &h, 4);
            let gw = run(&mut GW::new(&cluster, 4, 0.1), &ctx, &g, &h, 4);
            let d = distance(&ladder, &gw) / (s * s);
            eprintln!("TPH with U + V: |T-matrix - GW| / s^2 at s = {s}: {d:.3e}");
            assert!(d < 0.8 * previous, "s = {s}: {d:.3e} vs {previous:.3e}");
            previous = d;
        }
    }

    /// The ladder with `U` and `V_ij` solves `T + F * T = Phi` on every
    /// stored element, in the convention of the solver.
    #[test]
    fn ladder_with_v_satisfies_its_equation() {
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
        let mut approx = TMatrixPH::new(&bonded(0.8, 0.5), 4, 0.1);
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
            "T + F*T - Phi with U and V: mat {:.3e}, ret {:.3e}, less {:.3e}, lmix {:.3e}",
            r.mat, r.ret, r.less, r.lmix
        );
        assert!(r.mat <= 1e-9 && r.ret <= 1e-9 && r.less <= 1e-9 && r.lmix <= 1e-9);
    }
}
