//
// Project : QuYuan (曲院)
// File    : src/sigma/gw.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the GW approximation of a cluster
//

//!
//! The GW approximation of a real-space cluster (`docs/theory/gw.md`,
//! `docs/theory/vertex.md`) with explicit spin and the density-density
//! vertex matrix of the on-site `U` and the non-local `V_ij`: the
//! polarization `P = -i G G` as the pairwise contraction of the kernels,
//! the susceptibility `chi = P + P V chi` solved by the VIE2 of the
//! library through the ladder core (`src/sigma/ladder.rs`: the sign of
//! the channel is negative), the dynamical screened interaction
//! `delta W = V chi V`, and the self-energy `Sigma = i G delta W` as the
//! pairwise contraction. The Hartree-Fock block of the vertex is the only
//! instantaneous part and goes into `h_eff` as in `born2.rs`.
//!
//! *Remarks* : *Vertex*
//!
//! The vertex is the dense `d x d` matrix of the block per time step
//! (`model::Vertex`): `U_i` between opposite spins on a site-orbital, the
//! non-local `V_ij` between every spin pair of two bonded site-orbitals;
//! the on-site Hubbard vertex is the spin-flip matrix of `gw.md`.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::Pair;
use crate::model::{Cluster, Vertex};
use crate::sigma::ladder::LadderCore;
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SelfEnergy, SolveError};

use crate::kernels::{bubble1_step, bubble2_step, clear_step};

/// The sign of the density channel: `F = -P V`.
/// The sign of the density channel: `F = -P V`.
const SIGN: f64 = -1.0;

/// The GW approximation of a cluster: the Hartree-Fock term and the
/// dynamical self-energy `i G delta W`, through the density-density
/// vertex of the cluster.
pub struct GW {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The polarization pairs of every element.
    pairs: Vec<Pair>,
}

impl GW {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the cluster carries a Kanamori `U'`
    /// or `J`, whose GW channel is `KanamoriGW`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> GW {
        assert!(
            !cluster.has_kanamori(),
            "GW: the cluster carries a Kanamori U' or J; its GW channel is KanamoriGW (docs/theory/kanamori.md, section 6)"
        );
        // the channel of the interaction energy: the on-site part of the
        // vertex of a cluster with a bond
        let onsite = cluster.has_v().then(|| Vertex::onsite(cluster, nt, hstep));
        let tagged = onsite
            .as_ref()
            .map_or_else(Vec::new, |v| v.blocks().to_vec());
        GW {
            core: LadderCore::from_vertex(cluster, nt, "GW", Vertex::new(cluster, nt, hstep))
                .with_channel(tagged, onsite),
            pairs: polarization_pairs(cluster.n_spin_orbitals()),
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.core.sigma_hartree_at(tstp)
    }

    /// The vertex matrix at the library step `tstp` (`MATSUBARA` for the
    /// initial values).
    pub fn vertex_at(&self, tstp: i64) -> &DenseMat {
        self.core.vertex_at(tstp)
    }
}

impl SelfEnergy for GW {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the density channel on the spin-orbitals of the cluster
        self.core.workspace.as_ref().map_or_else(Vec::new, |ws| {
            Vec::from(ws.auxiliaries(AuxChannel::Gw, AuxBasis::SpinOrbital))
        })
    }
    fn name(&self) -> &'static str {
        "GW"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let pairs = &self.pairs;
        let bubble =
            |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| polarization(tstp, g, pairs, p);
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            self_energy(tstp, g, w, pairs, s)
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
        let pairs = &self.pairs;
        let bubble =
            |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| polarization(tstp, g, pairs, p);
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            self_energy(tstp, g, w, pairs, s)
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
        let pairs = &self.pairs;
        let bubble =
            |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| polarization(tstp, g, pairs, p);
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            self_energy(tstp, g, w, pairs, s)
        };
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

/// The polarization pairs of every element `(a, b)`: the line `G_{a b}`
/// and the partner line `G_{b a}(t', t)`, which `bubble1` reads swapped
/// as `B[b2, b1]` with `(b1, b2) = (a, b)`.
pub(crate) fn polarization_pairs(d: usize) -> Vec<Pair> {
    let mut out = Vec::with_capacity(d * d);
    for a in 0..d {
        for b in 0..d {
            out.push(Pair {
                c1: a,
                c2: b,
                a1: a,
                a2: b,
                b1: a,
                b2: b,
            });
        }
    }
    out
}

/// `P = -i G G` of the step: the pairwise contraction of the kernels.
pub(crate) fn polarization(tstp: i64, g: &ContourGreen, pairs: &[Pair], p: &mut ContourGreen) {
    clear_step(tstp, p);
    bubble1_step(tstp, p, g, g, g, g, pairs, Complex::new(-1.0, 0.0));
}

/// `Sigma = i G W` of the step: the pairwise contraction of the kernels,
/// into a cleared step.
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

    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::driver::Rows;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling};
    use crate::sigma::SecondBorn;

    use crate::greens::SPIN;

    use crate::driver::vie2_residual;
    use crate::sigma::ladder::vertex_spin_flip;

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

    /// A spin-independent random Hermitian hopping of the dimer.
    fn hopping(state: &mut u64) -> DenseMat {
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

    /// A spin-dependent random Hermitian hopping of the dimer: the two
    /// spins see different hoppings and on-site energies.
    fn asymmetric_hopping(state: &mut u64) -> DenseMat {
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

    /// Case R: the susceptibility solves `chi + F * chi = P` on every
    /// stored element, the convolution by the library's full kernel.
    #[test]
    fn susceptibility_satisfies_its_equation() {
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
        let mut approx = GW::new(&dimer(Coupling::constant(0.8)), 4, 0.1);
        let _ = run(&mut approx, &ctx, &g, &h, 4);
        let ws = approx.core.workspace.as_ref().unwrap();
        // the residual in the convention of the solver (the partial
        // kernels of the library, the retarded propagation rows in the
        // right-action form), the diagnostic of the driver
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
            "chi + F*chi - P: mat {:.3e}, ret {:.3e}, less {:.3e}, lmix {:.3e}",
            r.mat, r.ret, r.less, r.lmix
        );
        // the equal-time retarded blocks: chi^R(t, t) = P^R(t, t)
        let (chi, p) = (&ws.solution, &ws.source);
        for t in 0..=4 {
            let k = chi.ret.idx(t, t);
            let d = chi
                .ret
                .block(k)
                .iter()
                .zip(p.ret.block(k))
                .map(|(x, y)| (*x - *y).abs())
                .fold(0.0, f64::max);
            assert!(d <= 1e-13, "chi^R({t}, {t}) vs P^R: {d:.3e}");
        }
        assert!(r.mat <= 1e-9 && r.ret <= 1e-9 && r.less <= 1e-9 && r.lmix <= 1e-9);
    }

    /// Case W: the weak-coupling expansion at the fixed input: the
    /// self-energy is `U^2 S_2 + O(U^4)` with no `U^3` term, and `S_2`
    /// is the second Born self-energy.
    #[test]
    fn weak_coupling_expansion() {
        weak_coupling(&hopping(&mut 5));
    }

    /// Case W' (spin-asymmetric input): with a fixed spin-dependent `G`
    /// the `U^2` coefficient of GW is still the second Born one: the two
    /// self-energies differ by a term of order `U^4` only. This pins the
    /// spin structure of the second Born bubble (both lines of the spin
    /// opposite to the output element), which a spin-symmetric input
    /// cannot tell apart.
    #[test]
    fn weak_coupling_expansion_spin_asymmetric() {
        weak_coupling(&asymmetric_hopping(&mut 7));
    }

    /// The weak-coupling checks on the fixed input of `h0`.
    fn weak_coupling(h0: &DenseMat) {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, h0);
        let gw = |u: f64| {
            run(
                &mut GW::new(&dimer(Coupling::constant(u)), 4, 0.1),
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
        let (s1, s2, s4) = (gw(0.2), gw(0.1), gw(0.05));
        // no U^3 term: S(U) - 4 S(U/2) is of order U^4 (ratio 16 under halving)
        let d1 = distance(&s1, &scaled(&s2, 4.0));
        let d2 = distance(&s2, &scaled(&s4, 4.0));
        eprintln!("S(U) - 4 S(U/2): {d1:.3e}, {d2:.3e}, ratio {:.2}", d1 / d2);
        assert!(
            (12.0..=20.0).contains(&(d1 / d2)),
            "an odd term would give a ratio of 8"
        );
        // the U^2 coefficient is the second Born one: GW - 2B is of order U^4
        let (e1, e2, e4) = (
            distance(&s1, &born(0.2)),
            distance(&s2, &born(0.1)),
            distance(&s4, &born(0.05)),
        );
        let norm = distance(&born(0.05), &scaled(&born(0.05), 0.0));
        eprintln!("GW - 2B: {e1:.3e}, {e2:.3e}, {e4:.3e}; |2B(U = 0.05)| = {norm:.3e}");
        assert!(
            e2 < e1 / 10.0 && e4 < e2 / 10.0,
            "the difference would halve with U for a U^3 term, or stay at U^2 for a wrong spin structure"
        );
        // ... and small against the leading term at U = 0.05
        assert!(e4 / norm < 5e-3);
    }

    /// Case U6: the on-site reduction. The vertex matrix of an on-site
    /// cluster is the spin-flip matrix of the P5 formulation, element by
    /// element, at every step and at the Matsubara slot; with a non-local
    /// bond the off-site entries carry `V` between every spin pair and the
    /// on-site ones are unchanged.
    #[test]
    fn onsite_vertex_is_the_spin_flip_matrix() {
        let cluster = dimer(Coupling::driven(0.0, 1.3, crate::model::Drive::step(0.0)));
        let vertex = Vertex::new(&cluster, 3, 0.1);
        let u0 = [0.0, 0.0];
        let u1 = [1.3, 1.3];
        assert_eq!(vertex.at(MATSUBARA).raw(), vertex_spin_flip(&u0, 4).raw());
        for tstp in 0..=3 {
            assert_eq!(vertex.at(tstp).raw(), vertex_spin_flip(&u1, 4).raw());
        }
        let with_v = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(1.3); 2],
            vec![(0, 1, Coupling::constant(0.5))],
            Coupling::constant(0.5),
        )
        .unwrap();
        let vertex = Vertex::new(&with_v, 2, 0.1);
        let v = vertex.at(1);
        for (a, b) in [(0, 2), (2, 0), (1, 3), (3, 1), (0, 3), (1, 2)] {
            assert_eq!(v.get(a, b), Complex::new(0.5, 0.0));
        }
        for (a, b) in [(0, 1), (1, 0), (2, 3), (3, 2)] {
            assert_eq!(v.get(a, b), Complex::new(1.3, 0.0));
        }
        assert_eq!(v.get(0, 0), Complex::ZERO);
    }
}
