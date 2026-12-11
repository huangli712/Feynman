//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_toa.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the third-order approximation of the Hubbard lattice in momentum space
//

//!
//! The third-order approximation (TOA) of the lattice in momentum space
//! (`docs/theory/toa.md`, section 7): `Sigma^TOA = Sigma^H +
//! Sigma^{(2)} + Sigma^{(3)}` with the two third-order chains of the
//! ladders of `kpoint_ladder.md`.
//!
//! *Remarks* : *Composition*
//!
//! As for the cluster (`toa.rs`): each ladder of `kpoint_ladder.rs`
//! truncated after its second rung, `T = Q - Q U Q`, carries the Hartree
//! part, the second Born term and one chain,
//!
//! ```text
//! Sigma^TOA = L^{(3)}_pp + L^{(3)}_ph - Sigma^2B,
//! ```
//!
//! the momentum-space second Born entry being subtracted twice. The rung
//! is the contour convolution of the bubble of the `(q, sigma)` channel
//! with itself through the on-site vertex at the time of the middle
//! vertex, by the convolution of the library; the bubbles and the closing
//! contractions are those of `kpoint_ladder.rs`, the channels in
//! parallel over the k points.
//!
//! *Scope*
//!
//! The on-site `U` of a lattice without a non-local `V` term: the
//! constructor rejects a `V` term by a panic, as the ladders do. A basis
//! of several single-orbital sites is taken, and since V10b (2026-12-08)
//! several orbitals per site with the intra-orbital `U` alone
//! (`docs/theory/toa.md`, section 12).
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, Sign, TimeFunction};

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, SpinLayout};
use crate::kernels::Pair;
use crate::model::Lattice;
use crate::sigma::kpoint_hf::Core;
use crate::sigma::kpoint_ladder::Channel;
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, KPointSecondBorn, SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::for_chunks;
use crate::sigma::channel_pair;
use crate::sigma::kpoint_hf::{check_layout, instantaneous};
use crate::sigma::kpoint_ladder::{bubble, contract, pairs, vertex};
use crate::sigma::ladder::screen;
use crate::sigma::toa::{accumulate, copy_at, rung, truncate};

/// The third-order approximation of the lattice: the second Born entry,
/// the two truncated ladders and the scratch buffers of the combination,
/// allocated at the first entry.
pub struct KPointToa {
    /// The second Born approximation in momentum space, the weight
    /// `- 1`.
    born: KPointSecondBorn,

    /// The truncated ladder of the particle-particle channel.
    pp: Truncated,

    /// The truncated ladder of the particle-hole channel.
    ph: Truncated,

    /// The two-time self-energy of the second Born entry, the one of the
    /// truncated ladder being combined, and the effective Hamiltonian
    /// that ladder writes.
    scratch: Option<(GreenSet, GreenSet, HamiltonianSet)>,
}

/// The bosonic sets of a truncated ladder, one block per `(q, spin)`;
/// allocated at the first entry.
struct Blocks {
    /// The bubble `Q`, the source of the ladder.
    source: GreenSet,

    /// The rung `R = Q U Q`.
    rung: GreenSet,

    /// The truncated ladder `T = Q - R`.
    ladder: GreenSet,

    /// The screened ladder `W = U T U`.
    screened: GreenSet,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone: with coincident positions
    /// (`Core::gauge_is_identity`) the approximation reads `g` itself and
    /// allocates no copy (V23 of the v5 plan).
    cell: Option<GreenSet>,
}

/// The ladder of a channel truncated after its second rung in momentum
/// space: the Hartree term and the self-energy `i [U T U] G` of
/// `kpoint_ladder.md`, the second Born term and one third-order chain.
struct Truncated {
    /// The shared core.
    core: Core,

    /// The channel.
    channel: Channel,

    /// The name of the approximation in the messages.
    name: &'static str,

    /// The on-site vertex per step record (the library steps `0..=nt`,
    /// then the initial values).
    vertex: Vec<DenseMat>,

    /// The vertex as a function of time: the factor of the rung at the
    /// middle vertex.
    vertex_in_time: TimeFunction,

    /// The elementwise pairs of the site-orbitals of the bubbles and of
    /// the self-energy contraction.
    pairs: Vec<Pair>,

    /// The bosonic sets; allocated at the first entry.
    blocks: Option<Blocks>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`.
    sigma_h: Vec<Vec<DenseMat>>,
}

impl Truncated {
    /// The truncated ladder of `channel` for `lattice` on a grid with
    /// `nt` steps of `hstep`; panics when the lattice has a non-local `V`
    /// term, whose ladder channel is not delivered.
    fn new(
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        channel: Channel,
        name: &'static str,
    ) -> Truncated {
        assert!(nt >= 1, "{name}: at least one real-time step");
        assert!(
            !lattice.has_v(),
            "{name}: the lattice has a non-local V term, whose ladder channel is not delivered (docs/theory/kpoint_ladder.md)"
        );
        let (s, nk) = (lattice.n_site_orbitals(), lattice.nk());
        let vertex = vertex(lattice, nt, hstep);
        let mut vertex_in_time = TimeFunction::new(nt as usize, s, s, Complex::ZERO);
        for (tstp, v) in (0..=nt).chain([MATSUBARA]).zip(&vertex) {
            vertex_in_time.block_mut(tstp).copy_from_slice(v.raw());
        }
        Truncated {
            core: Core::new(lattice),
            channel,
            name,
            vertex,
            vertex_in_time,
            pairs: pairs(s),
            blocks: None,
            sigma_h: vec![vec![DenseMat::zeros(s); SPIN * nk]; nt as usize + 2],
        }
    }

    /// One entry on the steps `tstps`: the cell-periodic copy of the
    /// steps, the channels (the bubble, the rung, the truncated ladder
    /// and its screening, for every `(q, spin)` in parallel), then the
    /// self-energy contraction of every step, the restoration of the
    /// gauge and the instantaneous part.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) {
        check_layout(&self.core, g, self.name);
        let Truncated {
            core,
            channel,
            name: _,
            vertex,
            vertex_in_time,
            pairs,
            blocks,
            sigma_h,
        } = self;
        let (s, nk) = (core.lattice().n_site_orbitals(), core.nk());
        let threads = ctx.solver.threads;
        let ws = blocks.get_or_insert_with(|| {
            let bosons = || {
                GreenSet::from_fn(
                    ctx.contour,
                    SpinLayout::Diagonal { n_orb: s },
                    nk,
                    |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
                )
            };
            Blocks {
                source: bosons(),
                rung: bosons(),
                ladder: bosons(),
                screened: bosons(),
                cell: None,
            }
        });
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        // the four bosonic sets of every `(q, spin)`, channel by channel
        let mut sets: Vec<_> = ws
            .source
            .as_mut_slice()
            .iter_mut()
            .zip(ws.rung.as_mut_slice())
            .zip(ws.ladder.as_mut_slice())
            .zip(ws.screened.as_mut_slice())
            .collect();
        let cell = core.cell_view(g, &ws.cell);
        for_chunks(threads, &mut sets, |q0, chunk| {
            for (offset, (((b, r), t), w)) in chunk.iter_mut().enumerate() {
                let i = q0 + offset;
                let (q, spin) = (i / SPIN, i % SPIN);
                for tstp in tstps.clone() {
                    bubble(tstp, core, *channel, pairs, cell, b, q, spin);
                }
                // the bubbles of every step first: the rung of a start step
                // `n <= k` reads the bubbles of the steps up to `k`
                for tstp in tstps.clone() {
                    rung(tstp, ctx, r, b, vertex_in_time);
                    // the truncated ladder `T = Q - R`
                    truncate(tstp, t, b, r, 0);
                    screen(tstp, t, vertex, w);
                }
            }
        });
        for tstp in tstps {
            contract(
                tstp,
                core,
                threads,
                *channel,
                pairs,
                cell,
                sigma,
                &ws.screened,
            );
            core.restore_step(tstp, threads, sigma);
            instantaneous(core, ctx, tstp, g, h_eff, sigma_h);
        }
    }
}

impl SelfEnergy for Truncated {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(blocks) = self.blocks.as_ref() else {
            return Vec::new();
        };
        let channel = match self.channel {
            Channel::Pair => AuxChannel::Pair,
            Channel::Hole => AuxChannel::Hole,
        };
        // one block per `(q, spin)`, the spin block following the q point
        blocks
            .ladder
            .as_slice()
            .iter()
            .zip(blocks.screened.as_slice())
            .enumerate()
            .flat_map(|(i, (ladder, screened))| {
                channel_pair(
                    channel,
                    Some(i / SPIN),
                    Some(i % SPIN),
                    AuxBasis::SiteOrbital,
                    ladder,
                    screened,
                )
            })
            .collect()
    }
    fn name(&self) -> &'static str {
        match self.channel {
            Channel::Pair => "tpp (k, 3)",
            Channel::Hole => "tph (k, 3)",
        }
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, MATSUBARA..=MATSUBARA, g, sigma, h_eff);
        Ok(())
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, 0..=ctx.order(), g, sigma, h_eff);
        Ok(())
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, tstp..=tstp, g, sigma, h_eff);
        Ok(())
    }

    fn reset(&mut self) {}
}

impl KPointToa {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the lattice has a non-local `V`
    /// term.
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointToa {
        KPointToa {
            born: KPointSecondBorn::new(lattice, nt, hstep),
            pp: Truncated::new(lattice, nt, hstep, Channel::Pair, "KPointToa"),
            ph: Truncated::new(lattice, nt, hstep, Channel::Hole, "KPointToa"),
            scratch: None,
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        self.born.sigma_at(tstp, k, spin)
    }

    /// One entry of the three stages on the steps `tstps`, as `Toa::combine`
    /// of `toa.rs`: the second Born entry writes `sigma` and `h_eff`,
    /// whose Hartree part is kept; the two truncated ladders write the
    /// scratch buffers and add their two-time self-energies to `sigma`;
    /// `- 2 Sigma^2B` closes the weight `- 1`.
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
        let KPointToa {
            born,
            pp,
            ph,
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
            &mut *pp as &mut dyn SelfEnergy,
            &mut *ph as &mut dyn SelfEnergy,
        ] {
            // a truncated ladder adds its Hartree part to a copy of `h`
            for (dst, src) in h_part.iter_mut().zip(ctx.h.iter()) {
                for t in tstps.clone() {
                    dst.block_mut(t).copy_from_slice(src.block(t));
                }
            }
            entry(part, s_part, h_part)?;
            accumulate(sigma, s_part, 1.0, tstps.clone());
        }
        accumulate(sigma, s_born, -2.0, tstps);
        Ok(())
    }
}

impl SelfEnergy for KPointToa {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the two truncated ladders; the second Born part keeps none
        let mut out = self.pp.auxiliaries();
        out.extend(self.ph.auxiliaries());
        out
    }
    fn name(&self) -> &'static str {
        "toa (k)"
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
    use super::KPointToa;

    use crate::model::{Coupling, Lattice};
    use crate::sigma::SelfEnergy;

    /// Case T0 (V10b): a lattice with two orbitals per site and the
    /// intra-orbital `U` alone is taken (it was rejected until V10b),
    /// under the name of the momentum-space TOA.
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
        assert_eq!(KPointToa::new(&lattice, 1, 0.05).name(), "toa (k)");
    }
}
