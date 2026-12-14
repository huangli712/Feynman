//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_flex.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the fluctuation-exchange approximation of the Hubbard lattice in momentum space
//

//! The fluctuation-exchange (FLEX) approximation of the on-site Hubbard
//! lattice in momentum space (`docs/theory/flex.md`, section 8).
//!
//! *Remarks* : *Definition*
//!
//! With the full self-energies of the momentum-space second Born, GW,
//! TPP and TPH (`kpoint_born2.rs`, `kpoint_gw.rs`, `kpoint_tpp.rs` and
//! `kpoint_tph.rs`), each with its Hartree part, on the same `G`:
//!
//! ```text
//! Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH
//! ```
//!
//! as for the cluster (`flex.rs`): the two-time part is the weighted sum
//! of the four two-time self-energies, each evaluated on the same input
//! by its approximation; the Hartree block is the one of the second Born
//! approximation, written once.
//!
//! *Scope*
//!
//! The on-site `U` of a lattice without a non-local `V` term: the
//! constructor rejects a `V` term by a panic, as the components do. A
//! basis of several single-orbital sites is taken, and since V10b
//! (2026-12-08) several orbitals per site with the intra-orbital `U`
//! alone (`docs/theory/flex.md`, section 12).

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::Lattice;
use crate::sigma::toa::{accumulate, copy_at};
use crate::sigma::{
    Auxiliary, KPointGW, KPointSecondBorn, KPointTPH, KPointTPP, SelfEnergy, SolveError,
};

/// The FLEX approximation of the lattice: the four component
/// approximations and the scratch buffers of the combination, allocated
/// at the first entry.
pub struct KPointFlex {
    /// The second Born approximation in momentum space, the weight
    /// `- 2`.
    born: KPointSecondBorn,

    /// The GW approximation in momentum space.
    gw: KPointGW,

    /// The T-matrix of the particle-particle channel in momentum space.
    tpp: KPointTPP,

    /// The T-matrix of the particle-hole channel in momentum space.
    tph: KPointTPH,

    /// The two-time self-energy of the second Born entry, the one of the
    /// component being combined, and the effective Hamiltonian that
    /// component writes.
    scratch: Option<(GreenSet, GreenSet, HamiltonianSet)>,
}

impl KPointFlex {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the lattice has a non-local `V`
    /// term or the Kanamori lists, whose ladder channels are not delivered.
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointFlex {
        assert!(
            !lattice.has_v() && !lattice.has_kanamori(),
            "KPointFlex: the lattice has a non-local V term or the Kanamori lists, whose ladder channels are not delivered (docs/theory/flex.md)"
        );
        KPointFlex {
            born: KPointSecondBorn::new(lattice, nt, hstep),
            gw: KPointGW::new(lattice, nt, hstep),
            tpp: KPointTPP::new(lattice, nt, hstep),
            tph: KPointTPH::new(lattice, nt, hstep),
            scratch: None,
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        self.born.sigma_at(tstp, k, spin)
    }

    /// One entry of the three stages on the steps `tstps`, as
    /// `Flex::combine` of `flex.rs`: the second Born entry writes
    /// `sigma` and `h_eff`, whose Hartree part is kept; the three other
    /// entries write the scratch buffers and add their two-time
    /// self-energies to `sigma`; `- 3 Sigma^2B` closes the weight `- 2`.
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
        let KPointFlex {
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

impl SelfEnergy for KPointFlex {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the two GW channels, the screened `W` and the two ladders; the
        // second Born part keeps none
        let mut out = self.gw.auxiliaries();
        out.extend(self.tpp.auxiliaries());
        out.extend(self.tph.auxiliaries());
        out
    }
    fn name(&self) -> &'static str {
        "flex (k)"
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
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::{Contour, ContourGreen, Sign};

    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::types::MATSUBARA;
    use kadanoffbaym::weights::Integrator;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::driver::SolverContext;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Coupling, Lattice, Term};

    use crate::greens::SPIN;

    /// The ring of `n` single-orbital sites with the hopping `- 1`, the
    /// on-site `u` and the bond `v` (none when `None`).
    fn ring(n: usize, u: f64, v: Option<f64>) -> Lattice {
        let bonds = v.map(|x| {
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(x),
            }]
        });
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(u)],
            bonds.unwrap_or_default(),
            Coupling::constant(0.5),
        )
        .unwrap()
    }

    /// The grid of `nt` steps of `h = 0.1`, `ntau = 8` and `beta = 5`
    /// with the solver order 2: the contour, the Hamiltonians of the k
    /// points as the solvers receive them, the integrator and the solver
    /// settings.
    fn grid(lattice: &Lattice, nt: i64) -> (Contour, HamiltonianSet, Integrator, Solver) {
        let (hstep, tmax) = (0.1, nt as f64 * 0.1);
        let contour = Contour::new(nt, 8, 1, 1, tmax, 5.0);
        let a_field = lattice.vector_potential(2, nt, hstep);
        let layout = SpinLayout::Diagonal {
            n_orb: lattice.n_site_orbitals(),
        };
        let mu = lattice.mu(-1.0);
        let h = HamiltonianSet::from_fn(&contour, layout, lattice.nk(), |c, k, spin| {
            lattice.hamiltonian(k, spin, c, mu, &a_field)
        });
        let solver = Solver {
            nt,
            ntau: 8,
            tmax,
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
        (contour, h, Integrator::new(2), solver)
    }

    /// A fixed input `G`: the free solution of the Hamiltonian of every
    /// k point, in both spin blocks.
    fn fixed_input(contour: &Contour, lattice: &Lattice, h: &HamiltonianSet) -> GreenSet {
        let s = lattice.n_site_orbitals() as i64;
        let block_contour =
            Contour::new(contour.nt, contour.ntau, s, s, contour.tmax(), contour.beta);
        let mut g = GreenSet::zeros(contour, h.layout(), lattice.nk());
        let (hstep, mu) = (contour.tmax() / contour.nt as f64, lattice.mu(-1.0));
        for k in 0..lattice.nk() {
            let f = h.get(KPointIdx(k), 0);
            let mut h0 = DenseMat::zeros(s as usize);
            for a in 0..s as usize {
                for b in 0..s as usize {
                    h0.set(a, b, f.get(0, a, b));
                }
            }
            let mut gb = ContourGreen::new(&block_contour, Sign::Fermi, Complex::ZERO);
            from_ham(&mut gb, mu, &h0, contour.beta, hstep);
            for spin in 0..SPIN {
                g.get_mut(KPointIdx(k), spin).memcpy_from(&gb);
            }
        }
        g
    }

    /// Every entry of `approx` on the fixed input `g`: the two-time
    /// self-energy it writes.
    fn run(approx: &mut impl SelfEnergy, ctx: &SolverContext, g: &GreenSet) -> GreenSet {
        let mut sigma = GreenSet::zeros(ctx.contour, g.layout(), g.n_points());
        let mut h_eff = HamiltonianSet::new(ctx.contour, g.layout(), g.n_points(), Complex::ZERO);
        approx.matsubara(ctx, g, &mut sigma, &mut h_eff).unwrap();
        approx.start(ctx, g, &mut sigma, &mut h_eff).unwrap();
        for tstp in ctx.order() + 1..=ctx.contour.nt {
            approx.step(ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
        }
        sigma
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

    /// The largest modulus of the stored elements of a k-space set.
    fn norm(g: &GreenSet) -> f64 {
        g.iter()
            .map(|b| raw(b).map(|x| x.abs()).fold(0.0, f64::max))
            .fold(0.0, f64::max)
    }

    /// The largest distance of the stored elements of two k-space sets.
    fn distance(a: &GreenSet, b: &GreenSet) -> f64 {
        a.iter()
            .zip(b.iter())
            .map(|(x, y)| {
                raw(x)
                    .zip(raw(y))
                    .map(|(p, q)| (*p - *q).abs())
                    .fold(0.0, f64::max)
            })
            .fold(0.0, f64::max)
    }

    /// The linear combination of the stored elements of the dense terms.
    fn block_linear(terms: &[(&ContourGreen, f64)]) -> ContourGreen {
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

    /// The linear combination of the k-space sets, block by block.
    fn linear(terms: &[(&GreenSet, f64)]) -> GreenSet {
        let mut out = terms[0].0.clone();
        for k in 0..out.n_points() {
            for spin in 0..SPIN {
                let blocks: Vec<(&ContourGreen, f64)> = terms
                    .iter()
                    .map(|(g, w)| (g.get(KPointIdx(k), spin), *w))
                    .collect();
                let combined = block_linear(&blocks);
                out.get_mut(KPointIdx(k), spin).memcpy_from(&combined);
            }
        }
        out
    }

    /// Case K1: a lattice with a non-local `V` term is rejected.
    #[test]
    #[should_panic(expected = "KPointFlex: the lattice has a non-local V term")]
    fn rejects_a_lattice_with_v() {
        let lattice = ring(2, 1.0, Some(0.5));
        let _ = KPointFlex::new(&lattice, 1, 0.05);
    }

    /// V24 of the v5 plan: a lattice with the Kanamori lists is rejected
    /// (the configuration reports it first; the lists would be ignored).
    #[test]
    #[should_panic(
        expected = "KPointFlex: the lattice has a non-local V term or the Kanamori lists"
    )]
    fn rejects_a_lattice_with_the_kanamori_lists() {
        let lattice = Lattice::new(
            vec![2],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.3); 2],
            vec![Coupling::constant(1.2); 2],
        )
        .unwrap();
        let _ = KPointFlex::new(&lattice, 1, 0.05);
    }

    /// Case K1 (V10b): a lattice with two orbitals per site and the
    /// intra-orbital `U` alone is taken (it was rejected until V10b),
    /// under the name of the momentum-space FLEX.
    #[test]
    fn takes_a_lattice_with_several_orbitals_per_site() {
        let lattice = Lattice::new(
            vec![2],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        assert_eq!(KPointFlex::new(&lattice, 1, 0.05).name(), "flex (k)");
    }

    /// Case K2: at zero coupling the self-energy vanishes on every stored
    /// element, so the solution is the free propagator.
    #[test]
    fn zero_coupling_gives_no_self_energy() {
        let lattice = ring(2, 0.0, None);
        let (contour, h, integ, solver) = grid(&lattice, 4);
        let ctx = SolverContext {
            contour: &contour,
            mu: lattice.mu(-1.0),
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &lattice, &h);
        let sigma = run(&mut KPointFlex::new(&lattice, 4, 0.1), &ctx, &g);
        let largest = norm(&sigma);
        eprintln!("K2: |Sigma| at U = 0: {largest:.3e}");
        assert_eq!(largest, 0.0, "Sigma at U = 0: {largest:.3e}");
    }

    /// Case K3: the Hartree block of FLEX is the one of the second Born
    /// approximation bit for bit, at every k point, spin and step.
    #[test]
    fn hartree_block_is_that_of_the_second_born() {
        let lattice = ring(2, 0.8, None);
        let (contour, h, integ, solver) = grid(&lattice, 4);
        let ctx = SolverContext {
            contour: &contour,
            mu: lattice.mu(-1.0),
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &lattice, &h);
        let mut flex = KPointFlex::new(&lattice, 4, 0.1);
        let mut born = KPointSecondBorn::new(&lattice, 4, 0.1);
        let _ = run(&mut flex, &ctx, &g);
        let _ = run(&mut born, &ctx, &g);
        for tstp in [MATSUBARA, 0, 1, 2, 3, 4] {
            for k in 0..lattice.nk() {
                for spin in 0..SPIN {
                    let (x, y) = (flex.sigma_at(tstp, k, spin), born.sigma_at(tstp, k, spin));
                    let worst = x
                        .raw()
                        .iter()
                        .zip(y.raw())
                        .map(|(a, b)| (*a - *b).abs())
                        .fold(0.0, f64::max);
                    assert_eq!(worst, 0.0, "Sigma^H({tstp}, {k}, {spin}): {worst:.3e}");
                }
            }
        }
    }

    /// Case K4: on the fixed input
    /// `Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH`,
    /// the four components being evaluated apart on the same input.
    #[test]
    fn weights_of_the_components() {
        let lattice = ring(2, 0.8, None);
        let (contour, h, integ, solver) = grid(&lattice, 4);
        let ctx = SolverContext {
            contour: &contour,
            mu: lattice.mu(-1.0),
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let g = fixed_input(&contour, &lattice, &h);
        let (nt, hstep) = (ctx.contour.nt, 0.1);
        let flex = run(&mut KPointFlex::new(&lattice, nt, hstep), &ctx, &g);
        let born = run(&mut KPointSecondBorn::new(&lattice, nt, hstep), &ctx, &g);
        let gw = run(&mut KPointGW::new(&lattice, nt, hstep), &ctx, &g);
        let tpp = run(&mut KPointTPP::new(&lattice, nt, hstep), &ctx, &g);
        let tph = run(&mut KPointTPH::new(&lattice, nt, hstep), &ctx, &g);
        let expected = linear(&[(&born, -2.0), (&gw, 1.0), (&tpp, 1.0), (&tph, 1.0)]);
        let d = distance(&flex, &expected);
        eprintln!("K4: |FLEX - (- 2 2B + GW + TPP + TPH)|: {d:.3e}");
        assert!(d <= 1e-13, "the weights of the components: {d:.3e}");
    }
}
