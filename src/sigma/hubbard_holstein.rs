//
// Project : QuYuan (曲院)
// File    : src/sigma/hubbard_holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Hubbard-Holstein approximations of the lattice
//

//!
//! The Hubbard-Holstein approximations of the lattice in momentum space
//! (`docs/theory/migdal.md`, sections 4 and 9): an electronic
//! approximation `X` of the lattice in momentum space (its Hartree-Fock
//! block included) plus the Migdal self-energy of `migdal`: without the
//! cross diagram (`2b+migdal`, `gw+migdal`, `tpp+migdal`, `tph+migdal`),
//! or with the cross diagram of the order `U g^2` (`cross.rs`, the names
//! with `+cross`):
//!
//! ```math
//! Sigma = Sigma^X + Sigma^M + Sigma^{cross},
//!
//! h_eff = h + Sigma^{HF, X} + g_0 x.
//! ```
//!
//! The parts are evaluated from the same input; the entry clears the
//! steps of `Sigma` it owns, writes the electronic part into the scratch
//! `sigma_electronic`, adds the scratch to `Sigma`, the Migdal part
//! accumulates into `Sigma`, and the cross diagram adds its self-energy
//! last, after the phonon propagators of the Migdal part are solved with
//! its polarization and the polarization of the cross diagram. The
//! two-time self-energies of the electronic part and of the cross diagram
//! are recorded for the energy observables (`E_U`), the Migdal part keeps
//! its own kernels (`E_ep`, `E_ph`).
//!
//! *Remarks* : *Limits*
//!
//! `g = 0` leaves the electronic approximation alone and `U = 0` without
//! a bond leaves the Migdal approximation alone (`KPointMigdal`); the
//! cross diagram vanishes at `U = 0` and at `g = 0`. A lattice with a
//! non-local `V` term is taken by every name without `+cross` (the
//! electronic part takes the bonds as on `[lattice]`, the Migdal part has
//! no `V`; V21 of the v5 plan); a name with `+cross` takes a bond of a
//! site-orbital to itself, with its exchange term and the ring of its
//! polarization (`cross.rs`, V21b of the v5 plan), and refuses a bond
//! between two site-orbitals (the configuration rejects it, `Cross::new`
//! asserts it).
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::{Holstein, Lattice};
use crate::sigma::cross::Cross;
use crate::sigma::kpoint_born2::KPointSecondBorn;
use crate::sigma::kpoint_gw::KPointGW;
use crate::sigma::kpoint_tph::KPointTPH;
use crate::sigma::kpoint_tpp::KPointTPP;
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

/// The electronic part of the combination: an approximation `X` of the
/// lattice in momentum space, as on `[lattice]` (`docs/theory/migdal.md`,
/// section 9).
pub enum Electronic {
    /// The second Born (`2b`).
    Born(KPointSecondBorn),

    /// GW (`gw`).
    Gw(KPointGW),

    /// The T-matrix of the particle-particle channel (`tpp`).
    Tpp(KPointTPP),

    /// The T-matrix of the particle-hole channel (`tph`).
    Tph(KPointTPH),
}

impl Electronic {
    /// The part for the electronic approximation `name` of `[lattice]`;
    /// `None` for any other name. The `tph` part of a spin-symmetric run
    /// (`symmetric`) folds its pair basis on a lattice without a Zeeman
    /// field (`KPointTPH::new_spin_symmetric`).
    fn new(
        name: &str,
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        symmetric: bool,
    ) -> Option<Electronic> {
        match name {
            "2b" => Some(Electronic::Born(KPointSecondBorn::new(lattice, nt, hstep))),
            "gw" => Some(Electronic::Gw(KPointGW::new(lattice, nt, hstep))),
            "tpp" => Some(Electronic::Tpp(KPointTPP::new(lattice, nt, hstep))),
            "tph" => Some(Electronic::Tph(if symmetric {
                KPointTPH::new_spin_symmetric(lattice, nt, hstep)
            } else {
                KPointTPH::new(lattice, nt, hstep)
            })),
            _ => None,
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the Matsubara
    /// slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        match self {
            Electronic::Born(x) => x.sigma_at(tstp, k, spin),
            Electronic::Gw(x) => x.sigma_at(tstp, k, spin),
            Electronic::Tpp(x) => x.sigma_at(tstp, k, spin),
            Electronic::Tph(x) => x.sigma_at(tstp, k, spin),
        }
    }
}

impl SelfEnergy for Electronic {
    fn name(&self) -> &'static str {
        match self {
            Electronic::Born(_) => "2b",
            Electronic::Gw(_) => "gw",
            Electronic::Tpp(_) => "tpp",
            Electronic::Tph(_) => "tph",
        }
    }

    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        match self {
            Electronic::Born(x) => x.auxiliaries(),
            Electronic::Gw(x) => x.auxiliaries(),
            Electronic::Tpp(x) => x.auxiliaries(),
            Electronic::Tph(x) => x.auxiliaries(),
        }
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        match self {
            Electronic::Born(x) => x.matsubara(ctx, g, sigma, h_eff),
            Electronic::Gw(x) => x.matsubara(ctx, g, sigma, h_eff),
            Electronic::Tpp(x) => x.matsubara(ctx, g, sigma, h_eff),
            Electronic::Tph(x) => x.matsubara(ctx, g, sigma, h_eff),
        }
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        match self {
            Electronic::Born(x) => x.start(ctx, g, sigma, h_eff),
            Electronic::Gw(x) => x.start(ctx, g, sigma, h_eff),
            Electronic::Tpp(x) => x.start(ctx, g, sigma, h_eff),
            Electronic::Tph(x) => x.start(ctx, g, sigma, h_eff),
        }
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        match self {
            Electronic::Born(x) => x.step(ctx, tstp, g, sigma, h_eff),
            Electronic::Gw(x) => x.step(ctx, tstp, g, sigma, h_eff),
            Electronic::Tpp(x) => x.step(ctx, tstp, g, sigma, h_eff),
            Electronic::Tph(x) => x.step(ctx, tstp, g, sigma, h_eff),
        }
    }

    fn resolve_channels(&mut self) {
        match self {
            Electronic::Born(x) => x.resolve_channels(),
            Electronic::Gw(x) => x.resolve_channels(),
            Electronic::Tpp(x) => x.resolve_channels(),
            Electronic::Tph(x) => x.resolve_channels(),
        }
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        match self {
            Electronic::Born(x) => x.hubbard_channel(),
            Electronic::Gw(x) => x.hubbard_channel(),
            Electronic::Tpp(x) => x.hubbard_channel(),
            Electronic::Tph(x) => x.hubbard_channel(),
        }
    }

    fn reset(&mut self) {
        match self {
            Electronic::Born(x) => x.reset(),
            Electronic::Gw(x) => x.reset(),
            Electronic::Tpp(x) => x.reset(),
            Electronic::Tph(x) => x.reset(),
        }
    }
}

/// The Hubbard-Holstein approximation of the lattice in momentum space:
/// an electronic approximation of `Electronic` plus the Migdal part, with
/// or without the cross diagram.
pub struct KPointHubbardHolstein {
    /// The electronic part.
    electronic: Electronic,

    /// The Migdal part.
    migdal: KPointMigdal,

    /// The two-time self-energy of the electronic part of the latest
    /// entry; allocated at the first entry.
    sigma_electronic: Option<GreenSet>,

    /// The cross diagram of the order `U g^2` (`cross.rs`); absent in the
    /// names without `+cross`.
    cross: Option<Cross>,

    /// Whether [`SelfEnergy::auxiliaries`] hands out the two-particle
    /// blocks of the electronic part besides the phonon polarization
    /// (`expose_electronic_blocks`): off by default, since GW and the
    /// ladders build their susceptibilities at the first call.
    electronic_blocks: bool,

    /// The interaction energy of the Hubbard channel per step once the
    /// run adds the one of the cross diagram to the one of the electronic
    /// part (`add_cross_channel`); `None` until then.
    channel: Option<Vec<f64>>,
}

impl KPointHubbardHolstein {
    /// The electronic approximation and the cross flag of the name `name`
    /// of `[hubbard-holstein]`: `X` and `false` for `X + migdal`, `X`
    /// and `true` for `X + migdal + cross`, with `X` one of `2b`, `gw`,
    /// `tpp` and `tph`; `None` for any other name.
    pub fn parts(name: &str) -> Option<(&str, bool)> {
        name.strip_suffix("+migdal+cross")
            .map(|x| (x, true))
            .or_else(|| name.strip_suffix("+migdal").map(|x| (x, false)))
            .filter(|(x, _)| matches!(*x, "2b" | "gw" | "tpp" | "tph"))
    }

    /// The approximation of the name `name` of `[hubbard-holstein]`
    /// (`docs/theory/migdal.md`, section 9): the electronic part `X` takes
    /// the non-local bonds of the lattice as on `[lattice]`, the Migdal
    /// part no electron-electron interaction at all, and the cross diagram
    /// a bond of a site-orbital to itself alone; `None` for any other
    /// name.
    pub fn from_name(
        name: &str,
        model: &Holstein,
        nt: i64,
        hstep: f64,
    ) -> Option<KPointHubbardHolstein> {
        Self::from_name_with(name, model, nt, hstep, false)
    }

    /// The approximation of `from_name` for a run whose Green's function
    /// is symmetric in the two spins, the solve of the driver: its `tph`
    /// part folds the pair basis on a lattice without a Zeeman field
    /// (`KPointTPH::new_spin_symmetric`, `docs/theory/kpoint-kanamori.md`,
    /// section 13).
    pub fn from_name_spin_symmetric(
        name: &str,
        model: &Holstein,
        nt: i64,
        hstep: f64,
    ) -> Option<KPointHubbardHolstein> {
        Self::from_name_with(name, model, nt, hstep, true)
    }

    /// The approximation of `from_name`, the electronic part built for a
    /// spin-symmetric run when `symmetric`.
    fn from_name_with(
        name: &str,
        model: &Holstein,
        nt: i64,
        hstep: f64,
        symmetric: bool,
    ) -> Option<KPointHubbardHolstein> {
        assert!(
            nt >= 1,
            "KPointHubbardHolstein: at least one real-time step"
        );
        let (electronic, cross) = Self::parts(name)?;
        let electronic = Electronic::new(electronic, model.lattice(), nt, hstep, symmetric)?;
        let mut hh = Self::build(electronic, model, nt, hstep);
        if cross {
            hh.cross = Some(Cross::new(model, nt, hstep));
        }
        Some(hh)
    }

    /// The approximation `2b+migdal` for `model` on a grid with `nt`
    /// real-time steps of `hstep`: the second Born part takes the
    /// non-local bonds of the lattice (`docs/theory/lattice.md`, section
    /// 5), the Migdal part no electron-electron interaction at all.
    pub fn new(model: &Holstein, nt: i64, hstep: f64) -> KPointHubbardHolstein {
        assert!(
            nt >= 1,
            "KPointHubbardHolstein: at least one real-time step"
        );
        let born = KPointSecondBorn::new(model.lattice(), nt, hstep);
        Self::build(Electronic::Born(born), model, nt, hstep)
    }

    /// The approximation `2b+migdal+cross`: the cross diagram of the
    /// mixed order `U g^2` added to the Migdal part (`docs/theory/migdal.md`,
    /// section 4.1); with a bond of a site-orbital to itself the whole
    /// mixed order enters, the two-bubble term with the bond vertex, the
    /// exchange term and the ring of the polarization
    /// (`docs/theory/migdal.md`, section 4.2; V21b of the v5 plan).
    pub fn with_cross(model: &Holstein, nt: i64, hstep: f64) -> KPointHubbardHolstein {
        let mut hh = KPointHubbardHolstein::new(model, nt, hstep);
        hh.cross = Some(Cross::new(model, nt, hstep));
        hh
    }

    /// The combination of the electronic part `electronic` and the Migdal
    /// part, without the cross diagram.
    fn build(
        electronic: Electronic,
        model: &Holstein,
        nt: i64,
        hstep: f64,
    ) -> KPointHubbardHolstein {
        KPointHubbardHolstein {
            electronic,
            migdal: KPointMigdal::with_bonds(model, nt, hstep),
            sigma_electronic: None,
            cross: None,
            electronic_blocks: false,
            channel: None,
        }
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

    /// The tagged cross self-energy `Sigma^{x, U}` of the latest entry,
    /// the cross self-energy of the on-site `U` alone, when the run
    /// resolves the channel (`docs/theory/channels.md`, section 4).
    pub fn tagged_sigma_cross(&self) -> Option<&GreenSet> {
        self.cross.as_ref()?.tagged_sigma()
    }

    /// Adds the interaction energy of the Hubbard channel of the cross
    /// diagram per library step, `cross[tstp]` for `0..=nt`, to the
    /// channel of the electronic part: the run calls it after the solve
    /// with the Galitskii term of [`Self::tagged_sigma_cross`] less one
    /// half of the tagged correlation of the Migdal part
    /// (`KPointMigdal::tagged_correlation_at`, `docs/theory/channels.md`,
    /// section 4). The Matsubara slot keeps the electronic part alone.
    ///
    /// # Panics
    ///
    /// Panics when the channel of the electronic part is not resolved.
    pub fn add_cross_channel(&mut self, cross: Vec<f64>) {
        let electronic = self
            .electronic
            .hubbard_channel()
            .expect("KPointHubbardHolstein: the channel is not resolved");
        let energy = self.channel.insert(electronic.to_vec());
        for (e, x) in energy.iter_mut().zip(cross) {
            *e += x;
        }
    }

    /// Lets [`SelfEnergy::auxiliaries`] hand out the two-particle blocks
    /// of the electronic part besides the phonon polarization: for
    /// `two_particle` and `equal_time` with a channel on the phonon tables
    /// (V25b of the v5 plan).
    pub fn expose_electronic_blocks(&mut self) {
        self.electronic_blocks = true;
    }

    /// The electronic part.
    pub fn electronic(&self) -> &Electronic {
        &self.electronic
    }

    /// The Migdal part.
    pub fn migdal(&self) -> &KPointMigdal {
        &self.migdal
    }

    /// The two-time self-energy of the electronic part of the latest
    /// entry.
    pub fn sigma_electronic(&self) -> &GreenSet {
        self.sigma_electronic
            .as_ref()
            .expect("KPointHubbardHolstein: no entry has been called")
    }

    /// One entry: the electronic part into the scratch `sigma_electronic`
    /// and `h_eff`, the scratch added to `sigma`, the Migdal part
    /// accumulated into `sigma` and `h_eff`, the cross diagram last.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        stage: Stage,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        if self.sigma_electronic.is_none() {
            self.sigma_electronic = Some(GreenSet::zeros(ctx.contour, g.layout(), g.n_points()));
        }
        let KPointHubbardHolstein {
            electronic,
            migdal,
            sigma_electronic,
            cross,
            electronic_blocks: _,
            channel: _,
        } = self;
        let scratch = sigma_electronic.as_mut().expect("the scratch is allocated");
        let end = *tstps.end();
        // the entry owns the steps of `sigma`: they are written afresh
        for tstp in tstps.clone() {
            for s in sigma.iter_mut() {
                clear_step(tstp, s);
            }
        }
        match stage {
            Stage::Matsubara => electronic.matsubara(ctx, g, scratch, h_eff)?,
            Stage::Start => electronic.start(ctx, g, scratch, h_eff)?,
            Stage::Step => electronic.step(ctx, end, g, scratch, h_eff)?,
        }
        for tstp in tstps.clone() {
            for (dst, src) in sigma.iter_mut().zip(scratch.iter()) {
                dst.incr_scaled_at(tstp, src, Complex::ONE);
            }
        }
        // the cross polarization, and with the channel resolved its
        // on-site part (`Cross::resolve_channels`)
        let (extra, tagged) = match cross.as_mut() {
            Some(cross) => {
                cross.prepare(ctx, tstps.clone(), g)?;
                (Some(cross.polarization()), cross.tagged_polarization())
            }
            None => (None, None),
        };
        match stage {
            Stage::Matsubara => migdal.add_matsubara(ctx, g, sigma, h_eff, extra, tagged),
            Stage::Start => migdal.add_start(ctx, g, sigma, h_eff, extra, tagged),
            Stage::Step => migdal.add_step(ctx, end, g, sigma, h_eff, extra, tagged),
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
        // the phonon polarization of the Migdal part, as stored, scaled by
        // the coupling at its two times; with the two-particle blocks of
        // the electronic part once they are exposed (`expose_electronic_blocks`),
        // and no block of the cross diagram: a selection names a channel
        // for the electronic blocks, none for the polarization
        let mut out = self.migdal.auxiliaries();
        if self.electronic_blocks {
            out.extend(self.electronic.auxiliaries());
        }
        out
    }
    fn name(&self) -> &'static str {
        match (self.electronic.name(), self.cross.is_some()) {
            ("gw", false) => "gw+migdal (k)",
            ("gw", true) => "gw+migdal+cross (k)",
            ("tpp", false) => "tpp+migdal (k)",
            ("tpp", true) => "tpp+migdal+cross (k)",
            ("tph", false) => "tph+migdal (k)",
            ("tph", true) => "tph+migdal+cross (k)",
            (_, true) => "2b+migdal+cross (k)",
            (_, false) => "2b+migdal (k)",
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
        // the channel of the electronic part and the one of the cross
        // diagram together (`docs/theory/channels.md`, section 4)
        self.electronic.resolve_channels();
        if let Some(cross) = self.cross.as_mut() {
            cross.resolve_channels();
        }
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        // the sum with the channel of the cross diagram once the run
        // added it (`add_cross_channel`)
        self.channel
            .as_deref()
            .or_else(|| self.electronic.hubbard_channel())
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::{Contour, ContourGreen, Sign};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::convolution::convolution;
    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::observables::correlation_energy;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::greens::{KPointIdx, SpinLayout};
    use crate::model::{Coupling, Lattice, Term};

    use crate::greens::SPIN;
    use crate::run::cross_channel_at;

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
        approx: &mut dyn SelfEnergy,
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

    /// The solver of the cases: the order `2`, `ntau = 8`, `beta = 5`.
    fn solver(nt: i64, tmax: f64) -> Solver {
        Solver {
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
        }
    }

    /// Case U8: `U = 0` is the Migdal approximation, `g = 0` is the second
    /// Born approximation.
    #[test]
    fn the_limits_are_the_single_paths() {
        let (nt, h) = (4i64, 0.1f64);
        let contour = Contour::new(nt, 8, 1, 1, nt as f64 * h, 5.0);
        let integ = Integrator::new(2);
        let solver = solver(nt, nt as f64 * h);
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

    /// The electronic approximation `name` of the lattice behind the
    /// trait.
    fn electronic(name: &str, lattice: &Lattice, nt: i64, h: f64) -> Box<dyn SelfEnergy> {
        match name {
            "2b" => Box::new(KPointSecondBorn::new(lattice, nt, h)),
            "gw" => Box::new(KPointGW::new(lattice, nt, h)),
            "tpp" => Box::new(KPointTPP::new(lattice, nt, h)),
            "tph" => Box::new(KPointTPH::new(lattice, nt, h)),
            other => panic!("no electronic approximation `{other}`"),
        }
    }

    /// Case U9 (V25 of the v5 plan): the names of the combination are the
    /// Migdal approximation at `U = 0` and their electronic approximation
    /// alone at `g = 0`, with and without the cross diagram.
    #[test]
    fn every_combination_is_its_parts() {
        let (nt, h) = (4i64, 0.1f64);
        let contour = Contour::new(nt, 8, 1, 1, nt as f64 * h, 5.0);
        let integ = Integrator::new(2);
        let solver = solver(nt, nt as f64 * h);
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
        for x in ["2b", "gw", "tpp", "tph"] {
            for cross in [false, true] {
                let name = if cross {
                    format!("{x}+migdal+cross")
                } else {
                    format!("{x}+migdal")
                };
                // U = 0: the Migdal approximation
                let m = model(0.0, 0.3, 1.0);
                let g = free(&contour, m.lattice());
                let (s1, h1) = run(
                    &mut KPointHubbardHolstein::from_name(&name, &m, nt, h).unwrap(),
                    &ctx,
                    &g,
                    &hh,
                    nt,
                );
                let (s2, h2) = run(&mut KPointMigdal::new(&m, nt, h), &ctx, &g, &hh, nt);
                eprintln!(
                    "{name}: U = 0: Sigma {}, h_eff {}",
                    distance(&s1, &s2),
                    field_distance(&h1, &h2)
                );
                assert!(distance(&s1, &s2) < 1e-14, "{name}: U = 0, Sigma");
                assert!(field_distance(&h1, &h2) < 1e-14, "{name}: U = 0, h_eff");
                // g = 0: the electronic approximation alone
                let m = model(1.0, 0.0, 1.0);
                let g = free(&contour, m.lattice());
                let (s1, h1) = run(
                    &mut KPointHubbardHolstein::from_name(&name, &m, nt, h).unwrap(),
                    &ctx,
                    &g,
                    &hh,
                    nt,
                );
                let (s2, h2) = run(
                    electronic(x, m.lattice(), nt, h).as_mut(),
                    &ctx,
                    &g,
                    &hh,
                    nt,
                );
                eprintln!(
                    "{name}: g = 0: Sigma {}, h_eff {}",
                    distance(&s1, &s2),
                    field_distance(&h1, &h2)
                );
                assert!(distance(&s1, &s2) < 1e-14, "{name}: g = 0, Sigma");
                assert!(field_distance(&h1, &h2) < 1e-14, "{name}: g = 0, h_eff");
            }
        }
    }

    /// Case U10 (V25 of the v5 plan): a name of the combination splits
    /// into its electronic approximation and its cross flag, and no other
    /// name does.
    #[test]
    fn the_names_split_into_their_parts() {
        assert_eq!(
            KPointHubbardHolstein::parts("2b+migdal"),
            Some(("2b", false))
        );
        assert_eq!(
            KPointHubbardHolstein::parts("gw+migdal+cross"),
            Some(("gw", true))
        );
        assert_eq!(
            KPointHubbardHolstein::parts("tpp+migdal"),
            Some(("tpp", false))
        );
        assert_eq!(
            KPointHubbardHolstein::parts("tph+migdal+cross"),
            Some(("tph", true))
        );
        for other in [
            "migdal",
            "2b+migdalcross",
            "2b",
            "gw",
            "flex+migdal",
            "toa+migdal+cross",
        ] {
            assert_eq!(KPointHubbardHolstein::parts(other), None, "{other}");
        }
    }

    /// A Holstein ring of `4` k points with the on-site `u`, the coupling
    /// `g`, the frequency `w` and the nearest-neighbour self-bond `v`.
    fn bonded(u: f64, g: f64, w: f64, v: f64) -> Holstein {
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
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(v),
            }],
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

    /// The correlation term `Re i (D * Pi)^< (t, t)` of two scalar bosonic
    /// functions at the library step `tstp`, by the full convolution of
    /// the library: `i D^M (0)` on the Matsubara slot.
    fn correlation(d: &ContourGreen, p: &ContourGreen, tstp: i64, ctx: &SolverContext) -> f64 {
        let mut c = ContourGreen::new(ctx.contour, Sign::Bose, Complex::ZERO);
        convolution(
            &mut c,
            d,
            d,
            None,
            p,
            p,
            ctx.integ,
            ctx.solver.beta,
            ctx.hstep(),
        );
        let value = if tstp == MATSUBARA {
            Complex::new(0.0, 1.0) * c.mat.block(0)[0]
        } else {
            c.less.block(c.less.idx(tstp, tstp))[0]
        };
        (Complex::new(0.0, 1.0) * value).re
    }

    /// Case U11 (V29 of the v5 plan, `docs/theory/channels.md`, section
    /// 6): the objects of the Hubbard channel of the cross diagram with a
    /// self-bond. On a fixed `G` and fixed phonon propagators the tagged
    /// cross self-energy and the tagged cross polarization of the bonded
    /// diagram are the cross self-energy and the cross polarization of the
    /// diagram without the bond, element by element; the tagged record of
    /// the Migdal part is the correlation of the tagged cross polarization
    /// with the solved `D_q` by the full convolution of the library, and
    /// the record of the extra correlation the one of the whole cross
    /// polarization, the two apart by the part of the bond; and the
    /// channel of a step, as the run evaluates it, is the Galitskii term
    /// of the tagged cross self-energy less one half of that record.
    ///
    /// Measured on the ring of four k points, `U = 1`, `V = 0.5`,
    /// `g = 0.3`: every distance is zero (the same arithmetic on the same
    /// data) and the two convolutions stand `3.04e-3` apart; the bounds
    /// are a margin of rounding.
    #[test]
    fn the_tagged_objects_are_the_onsite_cross_diagram() {
        let (nt, h) = (4i64, 0.1f64);
        let contour = Contour::new(nt, 8, 1, 1, nt as f64 * h, 5.0);
        let integ = Integrator::new(2);
        let solver = solver(nt, nt as f64 * h);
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
        let (u, gc, w, v) = (1.0, 0.3, 1.0, 0.5);
        let with = bonded(u, gc, w, v);
        let without = model(u, gc, w);
        let g = free(&contour, with.lattice());
        // the combination with the cross diagram and its channel on the
        // fixed `G`: its Migdal part solves `D_q` with the total
        // polarization and keeps the records
        let mut combination = KPointHubbardHolstein::with_cross(&with, nt, h);
        combination.resolve_channels();
        run(&mut combination, &ctx, &g, &hh, nt);
        // the two diagrams alone on the same `G` and the same `D_q`
        let phonons = combination.migdal().phonons();
        let mut bonded_diagram = Cross::new(&with, nt, h);
        bonded_diagram.resolve_channels();
        let mut unbonded = Cross::new(&without, nt, h);
        let mut sigma = GreenSet::zeros(&contour, g.layout(), g.n_points());
        let mut entries = vec![MATSUBARA..=MATSUBARA, 0..=ctx.order()];
        entries.extend((ctx.order() + 1..=nt).map(|tstp| tstp..=tstp));
        for tstps in entries {
            bonded_diagram.prepare(&ctx, tstps.clone(), &g).unwrap();
            bonded_diagram
                .add(&ctx, tstps.clone(), &g, phonons, &mut sigma)
                .unwrap();
            unbonded.prepare(&ctx, tstps.clone(), &g).unwrap();
            unbonded
                .add(&ctx, tstps.clone(), &g, phonons, &mut sigma)
                .unwrap();
        }
        let ds = distance(bonded_diagram.tagged_sigma().unwrap(), unbonded.sigma());
        let dp = distance(
            bonded_diagram.tagged_polarization().unwrap(),
            unbonded.polarization(),
        );
        eprintln!(
            "U11: the tagged cross self-energy against the one without the bond {ds:.3e}, the tagged cross polarization {dp:.3e}"
        );
        assert!(ds <= 1e-13, "the tagged cross self-energy: {ds:.3e}");
        assert!(dp <= 1e-13, "the tagged cross polarization: {dp:.3e}");
        // the records against the full convolutions of the stored sets
        let (nk, weight) = (with.lattice().nk(), with.lattice().weight());
        let cross = combination.cross().unwrap();
        let (tagged, total) = (cross.tagged_polarization().unwrap(), cross.polarization());
        let mut full = vec![0.0; nt as usize + 2];
        let (mut worst_tagged, mut worst_total, mut gap) = (0.0f64, 0.0f64, 0.0f64);
        for tstp in MATSUBARA..=nt {
            let (mut tagged_t, mut total_t) = (0.0f64, 0.0f64);
            for q in 0..nk {
                let d = phonons.get(KPointIdx(q), 0);
                tagged_t += weight * correlation(d, tagged.get(KPointIdx(q), 0), tstp, &ctx);
                total_t += weight * correlation(d, total.get(KPointIdx(q), 0), tstp, &ctx);
            }
            full[(tstp + 1) as usize] = tagged_t;
            worst_tagged = worst_tagged
                .max((combination.migdal().tagged_correlation_at(tstp) - tagged_t).abs());
            worst_total =
                worst_total.max((combination.migdal().extra_correlation_at(tstp) - total_t).abs());
            gap = gap.max((total_t - tagged_t).abs());
        }
        eprintln!(
            "U11: the tagged record against the full convolution {worst_tagged:.3e}, the extra record against the one of the whole polarization {worst_total:.3e}, the two convolutions apart by {gap:.3e}"
        );
        assert!(
            worst_tagged <= 1e-13,
            "the tagged record: {worst_tagged:.3e}"
        );
        assert!(worst_total <= 1e-13, "the extra record: {worst_total:.3e}");
        assert!(
            gap > 1e-6,
            "the two polarizations are not told apart: {gap:.3e}"
        );
        // the channel of a step as the run evaluates it
        let tagged_sigma = combination.tagged_sigma_cross().unwrap();
        let mut worst_rows = 0.0f64;
        for tstp in 0..=nt {
            let galitskii = (0..nk)
                .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
                .map(|(k, spin)| {
                    correlation_energy(
                        tstp,
                        g.get(KPointIdx(k), spin),
                        tagged_sigma.get(KPointIdx(k), spin),
                        &integ,
                        5.0,
                        h,
                    )
                })
                .sum::<f64>()
                * weight;
            let want = galitskii - 0.5 * full[(tstp + 1) as usize];
            let got = cross_channel_at(tstp, &combination, &g, nk, weight, &integ, 5.0, h);
            worst_rows = worst_rows.max((got - want).abs());
        }
        eprintln!(
            "U11: the channel of a step against the Galitskii term less the full convolution {worst_rows:.3e}"
        );
        assert!(
            worst_rows <= 1e-13,
            "the channel of a step: {worst_rows:.3e}"
        );
    }
}
