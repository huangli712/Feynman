//
// Project : QuYuan (曲院)
// File    : src/sigma/hubbard_holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Hubbard-Holstein approximation of the lattice
//

//!
//! The Hubbard-Holstein approximation of the lattice in momentum space
//! (`docs/theory/migdal.md`, section 4): the second Born self-energy of
//! `kpoint_born2` (its Hartree-Fock block included) plus the Migdal
//! self-energy of `migdal`: without the cross diagrams (`2b+migdal`),
//! or with the cross diagram of the order `U g^2` (`cross.rs`,
//! `2b+migdal+cross`):
//!
//! ```math
//! Sigma = Sigma^{(2)} + Sigma^M + Sigma^{cross},
//!
//! h_eff = h + Sigma^{HF} + g_0 x.
//! ```
//!
//! Both parts are evaluated from the same input; the entry clears the
//! steps of `Sigma` it owns, writes the second Born part into the scratch
//! `sigma_born`, adds the scratch to `Sigma`, the Migdal part accumulates
//! into `Sigma`, and the cross diagram adds its self-energy last, after
//! the phonon propagators of the Migdal part are solved with its
//! polarization. The two-time self-energies of the second Born part and
//! of the cross diagram are recorded for the energy observables (`E_U`),
//! the Migdal part keeps its own kernels (`E_ep`, `E_ph`).
//!
//! *Remarks* : *Limits*
//!
//! `g = 0` leaves the second Born approximation alone
//! (`KPointSecondBorn`) and `U = 0` leaves the Migdal approximation alone
//! (`KPointMigdal`); the cross diagram vanishes at `U = 0` and at `g = 0`. A
//! lattice with a non-local `V` term is taken by `2b+migdal` (the second
//! Born part takes the bonds, the Migdal part has no `V`; V21 of the v5
//! plan); `2b+migdal+cross` takes a bond of a site-orbital to itself, with
//! its exchange term and the ring of its polarization (`cross.rs`, V21b
//! of the v5 plan), and refuses a bond between two site-orbitals (the
//! configuration rejects it, `Cross::new` asserts it).
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::Holstein;
use crate::sigma::cross::Cross;
use crate::sigma::kpoint_born2::KPointSecondBorn;
use crate::sigma::migdal::KPointMigdal;
use crate::sigma::{Auxiliary, SelfEnergy, SolveError};

use crate::kernels::clear_step;

/// The stage of an entry.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stage {
    /// The Matsubara component.
    Matsubara,

    /// The start-up block `0..=k`.
    Start,

    /// A propagation step.
    Step,
}

/// The Hubbard-Holstein approximation of the lattice in momentum space.
pub struct KPointHubbardHolstein {
    /// The second Born part.
    born: KPointSecondBorn,

    /// The Migdal part.
    migdal: KPointMigdal,

    /// The two-time self-energy of the second Born part of the latest
    /// entry; allocated at the first entry.
    sigma_born: Option<GreenSet>,

    /// The cross diagram of the order `U g^2` (`cross.rs`); absent in
    /// the plain `2b+migdal` approximation.
    cross: Option<Cross>,
}

impl KPointHubbardHolstein {
    /// The approximation for `model` on a grid with `nt` real-time steps
    /// of `hstep`: the second Born part takes the non-local bonds of the
    /// lattice (`docs/theory/lattice.md`, section 5), the Migdal part no
    /// electron-electron interaction at all.
    pub fn new(model: &Holstein, nt: i64, hstep: f64) -> KPointHubbardHolstein {
        assert!(
            nt >= 1,
            "KPointHubbardHolstein: at least one real-time step"
        );
        KPointHubbardHolstein {
            born: KPointSecondBorn::new(model.lattice(), nt, hstep),
            migdal: KPointMigdal::with_bonds(model, nt, hstep),
            sigma_born: None,
            cross: None,
        }
    }

    /// The approximation with the cross diagram of the mixed order
    /// `U g^2` added to the Migdal part (`docs/theory/migdal.md`, section
    /// 4.1); with the non-local bonds of the lattice the whole mixed
    /// order enters, the two-bubble term with the bond vertex, the
    /// exchange term and the ring of the polarization (`docs/theory/migdal.md`,
    /// section 4.2; V21b of the v5 plan).
    pub fn with_cross(model: &Holstein, nt: i64, hstep: f64) -> KPointHubbardHolstein {
        let mut hh = KPointHubbardHolstein::new(model, nt, hstep);
        hh.cross = Some(Cross::new(model, nt, hstep));
        hh
    }

    /// The cross diagram, when it is part of the approximation.
    pub fn cross(&self) -> Option<&Cross> {
        self.cross.as_ref()
    }

    /// The two-time cross self-energy of the latest entry, when the cross
    /// diagram is part of the approximation.
    pub fn sigma_cross(&self) -> Option<&GreenSet> {
        self.cross.as_ref().map(Cross::sigma)
    }

    /// The second Born part.
    pub fn born(&self) -> &KPointSecondBorn {
        &self.born
    }

    /// The Migdal part.
    pub fn migdal(&self) -> &KPointMigdal {
        &self.migdal
    }

    /// The two-time self-energy of the second Born part of the latest
    /// entry.
    pub fn sigma_born(&self) -> &GreenSet {
        self.sigma_born
            .as_ref()
            .expect("KPointHubbardHolstein: no entry has been called")
    }

    /// One entry: the second Born part into the scratch `sigma_born` and
    /// `h_eff`, the scratch added to `sigma`, the Migdal part accumulated
    /// into `sigma` and `h_eff`.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        stage: Stage,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        if self.sigma_born.is_none() {
            self.sigma_born = Some(GreenSet::zeros(ctx.contour, g.layout(), g.n_points()));
        }
        let KPointHubbardHolstein {
            born,
            migdal,
            sigma_born,
            cross,
        } = self;
        let scratch = sigma_born.as_mut().expect("the scratch is allocated");
        let end = *tstps.end();
        // the entry owns the steps of `sigma`: they are written afresh
        for tstp in tstps.clone() {
            for s in sigma.iter_mut() {
                clear_step(tstp, s);
            }
        }
        match stage {
            Stage::Matsubara => born.matsubara(ctx, g, scratch, h_eff)?,
            Stage::Start => born.start(ctx, g, scratch, h_eff)?,
            Stage::Step => born.step(ctx, end, g, scratch, h_eff)?,
        }
        for tstp in tstps.clone() {
            for (dst, src) in sigma.iter_mut().zip(scratch.iter()) {
                dst.incr_scaled_at(tstp, src, Complex::ONE);
            }
        }
        let extra = match cross.as_mut() {
            Some(cross) => {
                cross.prepare(ctx, tstps.clone(), g)?;
                Some(cross.polarization())
            }
            None => None,
        };
        match stage {
            Stage::Matsubara => migdal.add_matsubara(ctx, g, sigma, h_eff, extra),
            Stage::Start => migdal.add_start(ctx, g, sigma, h_eff, extra),
            Stage::Step => migdal.add_step(ctx, end, g, sigma, h_eff, extra),
        }?;
        if let Some(cross) = cross.as_mut() {
            let phonons = migdal.phonons();
            cross.add(ctx, tstps, g, phonons, sigma)?;
        }
        Ok(())
    }
}

impl SelfEnergy for KPointHubbardHolstein {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the phonon polarization of the Migdal part; the second Born and
        // the cross diagram keep no block of their own here
        self.migdal.auxiliaries()
    }
    fn name(&self) -> &'static str {
        if self.cross.is_some() {
            "2b+migdal+cross (k)"
        } else {
            "2b+migdal (k)"
        }
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            MATSUBARA..=MATSUBARA,
            Stage::Matsubara,
            g,
            sigma,
            h_eff,
        )
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, 0..=ctx.order(), Stage::Start, g, sigma, h_eff)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, tstp..=tstp, Stage::Step, g, sigma, h_eff)
    }

    fn resolve_channels(&mut self) {
        // the channel of the second Born part alone: the cross diagram
        // carries a phonon-line term without an electronic vertex at the
        // outer time (`docs/theory/channels.md`, section 4)
        if self.cross.is_none() {
            self.born.resolve_channels();
        }
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        self.born.hubbard_channel()
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::{Contour, ContourGreen, Sign};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::greens::{KPointIdx, SpinLayout};
    use crate::model::{Coupling, Lattice, Term};

    use crate::greens::SPIN;

    /// A Holstein ring of `4` k points with the on-site `u`, the coupling
    /// `g` and the frequency `w`.
    fn model(u: f64, g: f64, w: f64) -> Holstein {
        let lattice = Lattice::new(
            vec![4],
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
            vec![],
            Coupling::constant(1.0),
        )
        .unwrap();
        Holstein::new(
            lattice,
            vec![Coupling::constant(g); 4],
            vec![Coupling::constant(w); 4],
        )
        .unwrap()
    }

    /// The free Green's functions of the ring at `mu = 1`: the solution of
    /// the Bloch Hamiltonian of every k point.
    fn free(contour: &Contour, lattice: &Lattice) -> GreenSet {
        let mut g = GreenSet::zeros(contour, SpinLayout::Diagonal { n_orb: 1 }, lattice.nk());
        let h = contour.tmax() / contour.nt as f64;
        for k in 0..lattice.nk() {
            for spin in 0..SPIN {
                let hk = DenseMat::from_slice(
                    1,
                    1,
                    lattice.one_particle(KPointIdx(k), spin, contour).block(0),
                );
                let mut gb = ContourGreen::new(contour, Sign::Fermi, Complex::ZERO);
                from_ham(&mut gb, 1.0, &hk, 5.0, h);
                g.get_mut(KPointIdx(k), spin).memcpy_from(&gb);
            }
        }
        g
    }

    /// The largest distance of the stored elements of two sets.
    fn distance(a: &GreenSet, b: &GreenSet) -> f64 {
        a.iter()
            .zip(b.iter())
            .map(|(x, y)| {
                x.mat
                    .raw()
                    .iter()
                    .chain(x.ret.raw())
                    .chain(x.lmix.raw())
                    .chain(x.less.raw())
                    .zip(
                        y.mat
                            .raw()
                            .iter()
                            .chain(y.ret.raw())
                            .chain(y.lmix.raw())
                            .chain(y.less.raw()),
                    )
                    .map(|(p, q)| (*p - *q).abs())
                    .fold(0.0, f64::max)
            })
            .fold(0.0, f64::max)
    }

    /// The largest distance of the blocks of `h_eff` of two runs.
    fn field_distance(a: &HamiltonianSet, b: &HamiltonianSet) -> f64 {
        a.iter()
            .zip(b.iter())
            .map(|(x, y)| {
                (MATSUBARA..=x.nt as i64)
                    .flat_map(|t| x.block(t).iter().zip(y.block(t)))
                    .map(|(p, q)| (*p - *q).abs())
                    .fold(0.0, f64::max)
            })
            .fold(0.0, f64::max)
    }

    /// Runs every entry of `approx` on the fixed input `g`.
    fn run(
        approx: &mut impl SelfEnergy,
        ctx: &SolverContext,
        g: &GreenSet,
        h: &HamiltonianSet,
        nt: i64,
    ) -> (GreenSet, HamiltonianSet) {
        let mut sigma = GreenSet::zeros(ctx.contour, g.layout(), g.n_points());
        let mut h_eff = h.clone();
        approx.matsubara(ctx, g, &mut sigma, &mut h_eff).unwrap();
        approx.start(ctx, g, &mut sigma, &mut h_eff).unwrap();
        for tstp in ctx.order() + 1..=nt {
            approx.step(ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
        }
        (sigma, h_eff)
    }

    /// Case U8: `U = 0` is the Migdal approximation, `g = 0` is the second
    /// Born approximation.
    #[test]
    fn the_limits_are_the_single_paths() {
        let (nt, h) = (4i64, 0.1f64);
        let contour = Contour::new(nt, 8, 1, 1, nt as f64 * h, 5.0);
        let integ = Integrator::new(2);
        let solver = Solver {
            nt,
            ntau: 8,
            tmax: nt as f64 * h,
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
        let hh = HamiltonianSet::new(
            &contour,
            SpinLayout::Diagonal { n_orb: 1 },
            4,
            Complex::ZERO,
        );
        let ctx = SolverContext {
            contour: &contour,
            mu: 1.0,
            h: &hh,
            integ: &integ,
            solver: &solver,
        };
        // U = 0: the Migdal approximation
        let m = model(0.0, 0.3, 1.0);
        let g = free(&contour, m.lattice());
        let (s1, h1) = run(
            &mut KPointHubbardHolstein::new(&m, nt, h),
            &ctx,
            &g,
            &hh,
            nt,
        );
        let (s2, h2) = run(&mut KPointMigdal::new(&m, nt, h), &ctx, &g, &hh, nt);
        eprintln!(
            "U = 0: Sigma {}, h_eff {}",
            distance(&s1, &s2),
            field_distance(&h1, &h2)
        );
        assert!(distance(&s1, &s2) < 1e-14);
        assert!(field_distance(&h1, &h2) < 1e-14);
        // g = 0: the second Born approximation
        let m = model(1.0, 0.0, 1.0);
        let g = free(&contour, m.lattice());
        let (s1, h1) = run(
            &mut KPointHubbardHolstein::new(&m, nt, h),
            &ctx,
            &g,
            &hh,
            nt,
        );
        let (s2, h2) = run(
            &mut KPointSecondBorn::new(m.lattice(), nt, h),
            &ctx,
            &g,
            &hh,
            nt,
        );
        eprintln!(
            "g = 0: Sigma {}, h_eff {}",
            distance(&s1, &s2),
            field_distance(&h1, &h2)
        );
        assert!(distance(&s1, &s2) < 1e-14);
        assert!(field_distance(&h1, &h2) < 1e-14);
    }
}
