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
use std::sync::OnceLock;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use crate::kernels::{Pair, StepRecords};
use crate::model::Lattice;
use crate::sigma::kpoint_hf::Core;
use crate::sigma::kpoint_ladder::Channel;
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, KPointSecondBorn, SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks_with, n_chunks};
use crate::sigma::channel_pair;
use crate::sigma::kpoint_hf::{check_layout, instantaneous};
use crate::sigma::kpoint_ladder::{bubble, contract, pairs, vertex};
use crate::sigma::ladder::screen;
use crate::sigma::toa::{accumulate, copy_at, rung, rung_with, truncate};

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
    /// The bubble `Q`, the source of the rung, which reads its whole
    /// history.
    source: GreenSet,

    /// The lines of the step records of the screened ladder `W = U T U`
    /// per `(q, spin)`, the spin block following the k point (V23b of the
    /// v5 plan).
    screened: Vec<StepRecords>,

    /// The rung and the truncated ladder of one chunk of `(q, spin)`
    /// blocks (V23b of the v5 plan).
    tools: Vec<Tools>,

    /// The truncated ladder `T = Q - R` of every `(q, spin)`: unset
    /// until the first call of `auxiliaries`, which builds it from the
    /// bubbles (V23b of the v5 plan).
    ladder: OnceLock<GreenSet>,

    /// The screened ladder of every step record: unset until the first
    /// call of `auxiliaries` (V23b of the v5 plan).
    screened_blocks: OnceLock<GreenSet>,

    /// The grid of the solve, for that build.
    grid: Grid,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone: with coincident positions
    /// (`Core::gauge_is_identity`) the approximation reads `g` itself and
    /// allocates no copy (V23 of the v5 plan).
    cell: Option<GreenSet>,
}

/// The tools of one chunk of `(q, spin)` blocks: the rung and the
/// truncated ladder are written and read within one step alone, and the
/// screened block of the step is copied into the lines.
struct Tools {
    /// The rung `R = Q U Q`.
    rung: ContourGreen,

    /// The truncated ladder `T = Q - R`.
    ladder: ContourGreen,

    /// The screened ladder `W = U T U` of the step.
    screened: ContourGreen,
}

/// The grid of the solve: what the truncated ladders are built from the
/// bubbles with after the solve.
struct Grid {
    /// The contour.
    contour: Contour,

    /// The integrator.
    integ: Integrator,

    /// The inverse temperature.
    beta: f64,

    /// The real-time step.
    hstep: f64,
}

impl Blocks {
    /// The truncated ladders of every `(q, spin)` built from the bubbles,
    /// for `auxiliaries`: the rung of every step record again in a
    /// scratch, then `T = Q - R`.
    fn ladders_of(&self, vertex: &TimeFunction) -> GreenSet {
        let nk = self.source.n_points();
        let n = self.source.get(KPointIdx(0), 0).size1;
        let Grid {
            contour,
            integ,
            beta,
            hstep,
        } = &self.grid;
        let mut scratch = ContourGreen::new(
            &Contour::new(
                contour.nt,
                contour.ntau,
                n as i64,
                n as i64,
                contour.tmax(),
                contour.beta,
            ),
            Sign::Bose,
            Complex::ZERO,
        );
        let mut ladder =
            GreenSet::from_fn(contour, SpinLayout::Diagonal { n_orb: n }, nk, |c, _, _| {
                ContourGreen::new(c, Sign::Bose, Complex::ZERO)
            });
        for (i, q) in self.source.as_slice().iter().enumerate() {
            let t = ladder.get_mut(KPointIdx(i / SPIN), i % SPIN);
            for tstp in (MATSUBARA..=MATSUBARA).chain(0..=contour.nt) {
                rung_with(tstp, integ, *beta, *hstep, &mut scratch, q, vertex);
                truncate(tstp, t, q, &scratch, 0);
            }
        }
        ladder
    }

    /// The screened ladder of every `(q, spin)` built from the truncated
    /// ladder: `W = U T U` of every step record, that `auxiliaries`
    /// exposes.
    fn screened_of(&self, vertex: &[DenseMat], ladder: &GreenSet) -> GreenSet {
        let nk = self.source.n_points();
        let n = self.source.get(KPointIdx(0), 0).size1;
        let mut set = GreenSet::from_fn(
            &self.grid.contour,
            SpinLayout::Diagonal { n_orb: n },
            nk,
            |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
        );
        {
            let w = set.as_mut_slice();
            for (i, t) in ladder.as_slice().iter().enumerate() {
                for tstp in (MATSUBARA..=MATSUBARA).chain(0..=self.grid.contour.nt) {
                    screen(tstp, t, vertex, &mut w[i]);
                }
            }
        }
        set
    }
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
    /// term or the Kanamori lists, whose ladder channel is not delivered.
    fn new(
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        channel: Channel,
        name: &'static str,
    ) -> Truncated {
        assert!(nt >= 1, "{name}: at least one real-time step");
        assert!(
            !lattice.has_v() && !lattice.has_kanamori(),
            "{name}: the lattice has a non-local V term or the Kanamori lists, whose ladder channel is not delivered (docs/theory/kpoint_ladder.md)"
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
            // the grid of the solver with the block of the site-orbitals
            let block = Contour::new(
                ctx.contour.nt,
                ctx.contour.ntau,
                s as i64,
                s as i64,
                ctx.contour.tmax(),
                ctx.contour.beta,
            );
            let tools = || Tools {
                rung: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
                ladder: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
                screened: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            };
            Blocks {
                source: bosons(),
                screened: (0..SPIN * nk)
                    .map(|_| StepRecords::new(ctx.order()))
                    .collect(),
                tools: (0..n_chunks(threads, SPIN * nk)).map(|_| tools()).collect(),
                ladder: OnceLock::new(),
                screened_blocks: OnceLock::new(),
                grid: Grid {
                    contour: ctx.contour.clone(),
                    integ: ctx.integ.clone(),
                    beta: ctx.solver.beta,
                    hstep: ctx.hstep(),
                },
                cell: None,
            }
        });
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        // the bubble and the screened ladder of every `(q, spin)`, channel
        // by channel
        let mut sets: Vec<_> = ws
            .source
            .as_mut_slice()
            .iter_mut()
            .zip(ws.screened.iter_mut())
            .collect();
        let cell = core.cell_view(g, &ws.cell);
        for_chunks_with(threads, &mut sets, &mut ws.tools, |q0, chunk, tools| {
            let Tools {
                rung: r,
                ladder: t,
                screened: w,
            } = tools;
            for (offset, (b, lines)) in chunk.iter_mut().enumerate() {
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
                    lines.take(tstp, w);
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
            instantaneous(core, None, ctx, tstp, g, h_eff, sigma_h);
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
        // the truncated ladders are built from the bubbles at the first
        // call (V23b of the v5 plan), and the screened ladder from them
        let ladder = blocks
            .ladder
            .get_or_init(|| blocks.ladders_of(&self.vertex_in_time));
        let screened = blocks
            .screened_blocks
            .get_or_init(|| blocks.screened_of(&self.vertex, ladder));
        // one block per `(q, spin)`, the spin block following the q point
        ladder
            .as_slice()
            .iter()
            .zip(screened.as_slice())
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
    /// term or the Kanamori lists.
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

    /// V24 of the v5 plan: a lattice with the Kanamori lists is rejected
    /// (the configuration reports it first; the lists would be ignored).
    #[test]
    #[should_panic(
        expected = "KPointToa: the lattice has a non-local V term or the Kanamori lists"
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
        let _ = KPointToa::new(&lattice, 1, 0.05);
    }
}
