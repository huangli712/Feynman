//
// Project : QuYuan (曲院)
// File    : src/sigma/flex.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the FLEX approximation of the Hubbard cluster
//

//! The fluctuation-exchange (FLEX) approximation of the on-site Hubbard
//! cluster (`docs/theory/flex.md`).
//!
//! *Remarks* : *Definition*
//!
//! With the full self-energies of `born2.md`, `gw.md`, `tpp.md` and
//! `tph.md`, each with its Hartree part, on the same `G`:
//!
//! ```text
//! Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH
//! ```
//!
//! The two-time part is the weighted sum of the four two-time
//! self-energies, each evaluated on the same input by its approximation.
//! The weight `- 2` of the second Born term removes the Hartree part and
//! the common `U^2` term that each of the three other approximations
//! carries once (`- 2 + 1 + 1 + 1 = 1`); the Hartree block is the one of
//! the second Born approximation, written once.
//!
//! *Scope*
//!
//! The on-site `U` alone of a Hubbard cluster: the constructor rejects
//! a `V_ij` bond and a Kanamori vertex by a panic, as the constructors
//! of the components do. Since V10b (2026-12-08) the sites may carry
//! several orbitals with the intra-orbital `U` alone (`docs/theory/flex.md`,
//! section 12).

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::Cluster;
use crate::sigma::{Auxiliary, GW, SecondBorn, SelfEnergy, SolveError, TMatrixPH, TMatrixPP};

/// The FLEX approximation: the four component approximations and the
/// scratch buffers of the combination, allocated at the first entry.
pub struct Flex {
    /// The second Born approximation, the weight `- 2`.
    born: SecondBorn,

    /// The GW approximation.
    gw: GW,

    /// The T-matrix of the particle-particle channel.
    tpp: TMatrixPP,

    /// The T-matrix of the particle-hole channel.
    tph: TMatrixPH,

    /// The two-time self-energy of the second Born entry, the one of the
    /// component being combined, and the effective Hamiltonian that
    /// component writes.
    scratch: Option<(GreenSet, GreenSet, HamiltonianSet)>,
}

impl Flex {
    /// The approximation of `cluster` on a grid of `nt` steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> Flex {
        assert!(
            !cluster.has_v() && !cluster.has_kanamori(),
            "FLEX: the on-site Hubbard cluster alone (docs/theory/flex.md)"
        );
        Flex {
            born: SecondBorn::new(cluster, nt, hstep),
            gw: GW::new(cluster, nt, hstep),
            tpp: TMatrixPP::new(cluster, nt, hstep),
            tph: TMatrixPH::new(cluster, nt, hstep),
            scratch: None,
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.born.sigma_hartree_at(tstp)
    }

    /// One entry of the three stages on the steps `tstps` (the Matsubara
    /// slot, the steps `0..=k`, or the step `tstp`): the second Born
    /// entry writes `sigma` and `h_eff`, whose Hartree part is kept; the
    /// three other entries write the scratch buffers and add their
    /// two-time self-energies to `sigma`; `- 3 Sigma^2B` closes the
    /// weight `- 2`.
    fn combine(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        entry: impl Fn(
            &mut dyn SelfEnergy,
            &mut GreenSet,
            &mut HamiltonianSet,
        ) -> Result<(), SolveError>,
    ) -> Result<(), SolveError> {
        let Flex {
            born,
            gw,
            tpp,
            tph,
            scratch,
        } = self;
        entry(born, sigma, h_eff)?;
        let (s_born, s_part, h_part) = scratch.get_or_insert_with(|| {
            (
                GreenSet::zeros(ctx.contour, sigma.layout(), sigma.n_points()),
                GreenSet::zeros(ctx.contour, sigma.layout(), sigma.n_points()),
                HamiltonianSet::new(ctx.contour, h_eff.layout(), h_eff.n_points(), Complex::ZERO),
            )
        });
        copy_at(s_born, sigma, tstps.clone());
        for part in [
            &mut *gw as &mut dyn SelfEnergy,
            &mut *tpp as &mut dyn SelfEnergy,
            &mut *tph as &mut dyn SelfEnergy,
        ] {
            // a component adds its Hartree part to a copy of `h`
            for (dst, src) in h_part.iter_mut().zip(ctx.h.iter()) {
                for t in tstps.clone() {
                    dst.block_mut(t).copy_from_slice(src.block(t));
                }
            }
            entry(part, s_part, h_part)?;
            accumulate(sigma, s_part, 1.0, tstps.clone());
        }
        accumulate(sigma, s_born, -3.0, tstps);
        Ok(())
    }
}

impl SelfEnergy for Flex {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the density channel and the two ladders; the second Born part
        // keeps none
        let mut out = self.gw.auxiliaries();
        out.extend(self.tpp.auxiliaries());
        out.extend(self.tph.auxiliaries());
        out
    }
    fn name(&self) -> &'static str {
        "FLEX"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.combine(ctx, MATSUBARA..=MATSUBARA, sigma, h_eff, |approx, s, h| {
            approx.matsubara(ctx, g, s, h)
        })
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.combine(ctx, 0..=ctx.order(), sigma, h_eff, |approx, s, h| {
            approx.start(ctx, g, s, h)
        })
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.combine(ctx, tstp..=tstp, sigma, h_eff, |approx, s, h| {
            approx.step(ctx, tstp, g, s, h)
        })
    }

    fn reset(&mut self) {
        self.born.reset();
        self.gw.reset();
        self.tpp.reset();
        self.tph.reset();
    }
}

/// `dst[t] = src[t]` at the steps `tstps` for every block.
fn copy_at(dst: &mut GreenSet, src: &GreenSet, tstps: RangeInclusive<i64>) {
    for (d, s) in dst.iter_mut().zip(src.iter()) {
        for t in tstps.clone() {
            d.memcpy_from_at(t, s);
        }
    }
}

/// `dst[t] += w src[t]` at the steps `tstps` for every block.
fn accumulate(dst: &mut GreenSet, src: &GreenSet, w: f64, tstps: RangeInclusive<i64>) {
    let w = Complex::new(w, 0.0);
    for (d, s) in dst.iter_mut().zip(src.iter()) {
        for t in tstps.clone() {
            d.incr_scaled_at(t, s, w);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::types::{Contour, ContourGreen, Sign};
    use kadanoffbaym::weights::Integrator;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::driver::SolverContext;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling};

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

    /// A spin-independent random Hermitian hopping of the dimer: the
    /// free input is spin-diagonal.
    fn symmetric_hopping(state: &mut u64) -> DenseMat {
        let mut h = DenseMat::zeros(4);
        for i in 0..2 {
            for j in i..2 {
                let z = random(state).scale(0.4);
                let z = if i == j { Complex::new(z.re, 0.0) } else { z };
                for s in 0..2 {
                    h.set(2 * i + s, 2 * j + s, z);
                    h.set(2 * j + s, 2 * i + s, z.conj());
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

    /// Every stored element of `g`, component after component.
    fn raw(g: &ContourGreen) -> impl Iterator<Item = &Complex> {
        g.mat
            .raw()
            .iter()
            .chain(g.ret.raw())
            .chain(g.lmix.raw())
            .chain(g.less.raw())
    }

    /// Every stored element of `g`, mutable, component after component.
    fn raw_mut(g: &mut ContourGreen) -> impl Iterator<Item = &mut Complex> {
        g.mat
            .raw_mut()
            .iter_mut()
            .chain(g.ret.raw_mut())
            .chain(g.lmix.raw_mut())
            .chain(g.less.raw_mut())
    }

    /// The largest modulus of the stored elements of `g`.
    fn norm(g: &ContourGreen) -> f64 {
        raw(g).map(|x| x.abs()).fold(0.0, f64::max)
    }

    /// The largest distance of the stored elements of `a` and `b`.
    fn distance(a: &ContourGreen, b: &ContourGreen) -> f64 {
        raw(a)
            .zip(raw(b))
            .map(|(x, y)| (*x - *y).abs())
            .fold(0.0, f64::max)
    }

    /// The linear combination of the stored elements of the terms.
    fn linear(terms: &[(&ContourGreen, f64)]) -> ContourGreen {
        let parts: Vec<Vec<Complex>> = terms
            .iter()
            .map(|(g, _)| raw(g).copied().collect())
            .collect();
        let mut out = terms[0].0.clone();
        for (i, z) in raw_mut(&mut out).enumerate() {
            *z = terms
                .iter()
                .zip(&parts)
                .map(|((_, w), p)| *w * p[i])
                .fold(Complex::ZERO, |acc, x| acc + x);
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

    /// The self-energies of FLEX, the second Born, GW, TPP and TPH on
    /// the fixed input `g` of the dimer with the on-site `u`.
    fn all(u: f64, ctx: &SolverContext, g: &GreenSet, h: &HamiltonianSet) -> [ContourGreen; 5] {
        let cluster = dimer(Coupling::constant(u));
        [
            run(&mut Flex::new(&cluster, 4, 0.1), ctx, g, h, 4),
            run(&mut SecondBorn::new(&cluster, 4, 0.1), ctx, g, h, 4),
            run(&mut GW::new(&cluster, 4, 0.1), ctx, g, h, 4),
            run(&mut TMatrixPP::new(&cluster, 4, 0.1), ctx, g, h, 4),
            run(&mut TMatrixPH::new(&cluster, 4, 0.1), ctx, g, h, 4),
        ]
    }

    /// Case F1: at a fixed spin-diagonal input `Sigma^FLEX - Sigma^2B`
    /// starts at the order `U^3` (the Hartree and second-order terms
    /// enter once).
    #[test]
    fn flex_minus_born_starts_at_the_third_order() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        let d = [0.1, 0.05, 0.025].map(|u| {
            let [flex, born, ..] = all(u, &ctx, &g, &h);
            distance(&flex, &born) / u.powi(3)
        });
        eprintln!("F1: |FLEX - 2B|/U^3: {:.6}, {:.6}, {:.6}", d[0], d[1], d[2]);
        assert!(
            (d[0] - d[2]).abs() < 0.25 * d[2] && d[2] > 1e-3,
            "the difference scales as U^3: {d:?}"
        );
    }

    /// Case F2: `Sigma^FLEX - Sigma^TPP - Sigma^TPH + Sigma^2B = Sigma^GW
    /// - Sigma^2B` starts at the order `U^4` (the spin selection of GW).
    #[test]
    fn remainder_is_gw_and_starts_at_the_fourth_order() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        let (mut gap, mut e) = ([0.0; 3], [0.0; 3]);
        for (i, u) in [0.2, 0.1, 0.05].into_iter().enumerate() {
            let [flex, born, gw, tpp, tph] = all(u, &ctx, &g, &h);
            let remainder = linear(&[(&flex, 1.0), (&tpp, -1.0), (&tph, -1.0), (&born, 1.0)]);
            gap[i] = distance(&remainder, &linear(&[(&gw, 1.0), (&born, -1.0)]));
            e[i] = norm(&remainder) / u.powi(4);
        }
        eprintln!(
            "F2: |remainder|/U^4: {:.6}, {:.6}, {:.6}; |remainder - (GW - 2B)|: {:.3e}, {:.3e}, {:.3e}",
            e[0], e[1], e[2], gap[0], gap[1], gap[2]
        );
        assert!(gap.iter().all(|x| *x <= 1e-13));
        assert!(
            (e[0] - e[2]).abs() < 0.1 * e[2] && e[2] > 1e-3,
            "the remainder scales as U^4: {e:?}"
        );
    }

    /// Case F3: the Hartree block of FLEX is the one of the second Born
    /// approximation bit for bit, at every step.
    #[test]
    fn hartree_block_is_that_of_the_second_born() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        let cluster = dimer(Coupling::constant(0.8));
        let mut flex = Flex::new(&cluster, 4, 0.1);
        let mut born = SecondBorn::new(&cluster, 4, 0.1);
        let _ = run(&mut flex, &ctx, &g, &h, 4);
        let _ = run(&mut born, &ctx, &g, &h, 4);
        for tstp in [MATSUBARA, 0, 1, 2, 3, 4] {
            let (x, y) = (flex.sigma_hartree_at(tstp), born.sigma_hartree_at(tstp));
            let worst = x
                .raw()
                .iter()
                .zip(y.raw())
                .map(|(a, b)| (*a - *b).abs())
                .fold(0.0, f64::max);
            assert!(worst == 0.0, "Sigma^H({tstp}): {worst:.3e}");
        }
    }

    /// Case F6 (V10b): a cluster with two orbitals per site and the
    /// intra-orbital `U` alone is taken (it was rejected until V10b),
    /// under the name of the FLEX.
    #[test]
    fn takes_a_cluster_with_several_orbitals_per_site() {
        let cluster = Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        assert_eq!(Flex::new(&cluster, 1, 0.05).name(), "FLEX");
    }

    /// Case F4: at zero coupling the self-energy vanishes on every stored
    /// element, so the solution is the free propagator.
    #[test]
    fn zero_coupling_gives_no_self_energy() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        let cluster = dimer(Coupling::constant(0.0));
        let sigma = run(&mut Flex::new(&cluster, 4, 0.1), &ctx, &g, &h, 4);
        let largest = norm(&sigma);
        eprintln!("F4: |Sigma| at U = 0: {largest:.3e}");
        assert!(largest == 0.0, "Sigma at U = 0: {largest:.3e}");
    }

    /// Case F5: each ladder beyond its third order: `L(U) - 8 L(U/2)`,
    /// with `L` the ladder minus the second Born, starts at the order
    /// `U^4` on the same footing as F2.
    #[test]
    fn ladders_beyond_the_third_order() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        let chains = [0.1, 0.05].map(|u| {
            let [_, born_u, _, tpp_u, tph_u] = all(u, &ctx, &g, &h);
            let [_, born_h, _, tpp_h, tph_h] = all(u / 2.0, &ctx, &g, &h);
            let next =
                |x: &ContourGreen, b: &ContourGreen, xh: &ContourGreen, bh: &ContourGreen| {
                    distance(
                        &linear(&[(x, 1.0), (b, -1.0), (xh, -8.0), (bh, 8.0)]),
                        &linear(&[(x, 0.0)]),
                    ) / u.powi(4)
                };
            [
                next(&tpp_u, &born_u, &tpp_h, &born_h),
                next(&tph_u, &born_u, &tph_h, &born_h),
            ]
        });
        let [[tpp_u4, tph_u4], [tpp_h4, tph_h4]] = chains;
        eprintln!(
            "F5: |L(U) - 8 L(U/2)|/U^4: TPP {:.6}, {:.6}; TPH {:.6}, {:.6}",
            tpp_u4, tpp_h4, tph_u4, tph_h4
        );
        for (name, a, b) in [("TPP", tpp_u4, tpp_h4), ("TPH", tph_u4, tph_h4)] {
            assert!(
                (a - b).abs() < 0.25 * b && b > 1e-3,
                "the next term of the ladder {name} is of order U^4: {a}, {b}"
            );
        }
    }

    /// Case F6 (added after the review of the S9B audit): on the fixed
    /// input the `U^4` term of GW equals the one of TPH with the same
    /// sign, the ring that `Sigma^FLEX` carries twice. With
    /// `A = GW - 2B = a4 U^4 + ..` and `H = TPH - 2B = h3 U^3 + h4 U^4 + ..`
    /// the fourth-order terms are `a4 = (4 / 3) [A (U) - 4 A (U / 2)]`
    /// and `h4 = 2 [H (U) - 8 H (U / 2)]`: `abs (a4 - h4)` is the `U^5`
    /// remainder of `h4` and halves under the halving of `U`, while
    /// `abs (a4 + h4)` stays at the sum of the norms.
    #[test]
    fn fourth_order_ring_of_gw_is_that_of_the_ph_ladder() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        // (|a4 - h4| / U^4, |a4 + h4| / U^4) per coupling
        let terms = [0.1, 0.05, 0.025].map(|u| {
            let [_, born_u, gw_u, _, tph_u] = all(u, &ctx, &g, &h);
            let [_, born_h, gw_h, _, tph_h] = all(u / 2.0, &ctx, &g, &h);
            // A (U) - 4 A (U / 2) = 3 a4 U^4 / 4
            let a4 = linear(&[
                (&gw_u, 4.0 / 3.0),
                (&born_u, -4.0 / 3.0),
                (&gw_h, -16.0 / 3.0),
                (&born_h, 16.0 / 3.0),
            ]);
            // H (U) - 8 H (U / 2) = h4 U^4 / 2
            let h4 = linear(&[
                (&tph_u, 2.0),
                (&born_u, -2.0),
                (&tph_h, -16.0),
                (&born_h, 16.0),
            ]);
            (
                distance(&a4, &h4) / u.powi(4),
                distance(&a4, &linear(&[(&h4, -1.0)])) / u.powi(4),
            )
        });
        eprintln!(
            "F6: |a4 - h4|/U^4: {:.3e}, {:.3e}, {:.3e}; |a4 + h4|/U^4: {:.3}, {:.3}, {:.3}",
            terms[0].0, terms[1].0, terms[2].0, terms[0].1, terms[1].1, terms[2].1
        );
        for pair in terms.windows(2) {
            let (previous, current) = (pair[0], pair[1]);
            assert!(
                current.0 < 0.6 * previous.0,
                "the remainder halves under the halving of U: {terms:?}"
            );
            assert!(
                (current.1 - previous.1).abs() < 0.1 * current.1,
                "the sum of the norms is stable: {terms:?}"
            );
        }
        assert!(
            terms[2].0 < 0.05 * terms[2].1,
            "a4 and h4 are the same term: {terms:?}"
        );
    }
}
