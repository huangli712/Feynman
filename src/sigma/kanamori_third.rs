//
// Project : QuYuan (曲院)
// File    : src/sigma/kanamori_third.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the third-order chains of the Kanamori cluster
//

//! The third-order chains of the antisymmetrized Kanamori vertex
//! (`docs/theory/kanamori-third-order.md`): the ladders of the two channels
//! truncated after their second rung, `T = Q - Q V Q`, on the pair basis
//! (`src/sigma/pairs.rs`).
//!
//! *Remarks* : *Rungs*
//!
//! The particle-particle channel takes the full vertex as the rung,
//! `v_{[a b], [c d]} = \bar v_{a b, c d}` (`rung_pp`), as `KanamoriTPP`
//! does; the particle-hole channel takes the full antisymmetrized kernel
//! `v_{(p r), (q s)} = \bar v_{p s, q r}` (`rung_ph_full`) over every pair
//! a tuple scatters (`PairBasis::scattered`), the diagonal density rung of
//! `KanamoriTPH` being its density part alone.
//!
//! *Remarks* : *The rung*
//!
//! `Q V Q` is the contour convolution of the bubble with itself through the
//! rung at the time of the middle vertex (`toa.rs`); the bubbles and the
//! closing contractions are those of the pair basis. The Hartree-Fock
//! block is the one of the full vertex, added to `h_eff` and recorded.

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::TimeFunction;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::{BareVertex, Cluster, index};
use crate::sigma::kanamori::KanamoriSecondBorn;
use crate::sigma::kanamori_ladder::{KanamoriTPHFull, KanamoriTPP};
use crate::sigma::ladder::{HartreeFock, screen};
use crate::sigma::pairs::{self, Channel, PairBasis, PairLists};
use crate::sigma::toa::{Blocks, accumulate, rung as second_rung, truncate};
use crate::sigma::{AuxChannel, Auxiliary, SelfEnergy, SolveError};

/// The channel of a truncated ladder of the Kanamori vertex.
#[derive(Clone, Copy)]
pub enum Chain {
    /// The particle-particle channel, the full vertex as the rung.
    Pair,

    /// The particle-hole channel, the full antisymmetrized kernel as the
    /// rung.
    Hole,
}

impl Chain {
    /// The channel of the pair basis.
    fn channel(self) -> Channel {
        match self {
            Chain::Pair => Channel::ParticleParticle,
            Chain::Hole => Channel::ParticleHole,
        }
    }

    /// The name of the ladder.
    fn name(self) -> &'static str {
        match self {
            Chain::Pair => "KanamoriTPP(3)",
            Chain::Hole => "KanamoriTPH(3)",
        }
    }
}

/// The ladder of the Kanamori vertex truncated after its second rung,
/// `T = Q - Q V Q`: the Hartree-Fock block of the full vertex and the
/// self-energy `i [V T V] G` of the pair basis, the second Born term and
/// one third-order chain.
pub struct KanamoriTruncated {
    /// The channel.
    chain: Chain,

    /// The contraction lists of the pair basis.
    lists: PairLists,

    /// The rung per step record (the library steps `0..=nt`, then the
    /// initial values).
    rung: Vec<DenseMat>,

    /// The rung as a function of time: the factor of the middle vertex.
    rung_in_time: TimeFunction,

    /// The source of the Hartree-Fock block.
    hf: HartreeFock,

    /// `Sigma^H` of the library steps `0..=nt`, then the Matsubara slot.
    sigma_h: Vec<DenseMat>,

    /// The bosonic blocks; allocated at the first entry.
    blocks: Option<Blocks>,
}

impl KanamoriTruncated {
    /// The truncated ladder of `chain` for `cluster` on a grid with `nt`
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64, chain: Chain) -> KanamoriTruncated {
        let bare = BareVertex::new(cluster, nt, hstep);
        let basis = match chain {
            Chain::Pair => PairBasis::connected(&bare, Channel::ParticleParticle),
            Chain::Hole => PairBasis::scattered(&bare),
        };
        let rung = match chain {
            Chain::Pair => pairs::rung_pp(&bare, &basis),
            Chain::Hole => pairs::rung_ph_full(&bare, &basis),
        };
        let m = basis.len();
        let mut rung_in_time = TimeFunction::new(nt as usize, m, m, Complex::ZERO);
        for (tstp, r) in (0..=nt).chain([MATSUBARA]).zip(&rung) {
            rung_in_time.block_mut(tstp).copy_from_slice(r.raw());
        }
        KanamoriTruncated {
            chain,
            lists: PairLists::new(&basis, cluster.n_spin_orbitals()),
            rung,
            rung_in_time,
            hf: HartreeFock::Kanamori(bare),
            sigma_h: vec![DenseMat::zeros(cluster.n_spin_orbitals()); nt as usize + 2],
            blocks: None,
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())]
    }

    /// One entry on the steps `tstps`: for every block the bubble of
    /// every step first, then on every step the rung, the truncated
    /// ladder, the screening, the closing contraction and the Hartree
    /// part. The two passes matter in the start-up entry: the quadrature
    /// of the rung at a step `n <= k` reads the bubbles of the steps up
    /// to `k`, which the single pass would leave at the values of the
    /// previous entry (zero in the first one), as `LadderCore::write_start`.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) {
        let KanamoriTruncated {
            chain,
            lists,
            rung,
            rung_in_time,
            hf,
            sigma_h,
            blocks,
        } = self;
        let (channel, initial) = (chain.channel(), rung.len() - 1);
        let ws = blocks.get_or_insert_with(|| Blocks::new(ctx, rung[0].nrows()));
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            for tstp in tstps.clone() {
                pairs::bubble(tstp, channel, lists, gb, &mut ws.source);
            }
            for tstp in tstps.clone() {
                second_rung(tstp, ctx, &mut ws.rung, &ws.source, rung_in_time);
                // the truncated ladder `T = Q - R`
                truncate(tstp, &mut ws.ladder, &ws.source, &ws.rung, initial);
                screen(tstp, &ws.ladder, rung, &mut ws.screened);
                pairs::self_energy(tstp, channel, lists, gb, &ws.screened, sb);
                let sh = hf.add(tstp, gb, hb);
                let i = index(tstp, sigma_h.len());
                sigma_h[i] = sh;
            }
        }
    }
}

impl SelfEnergy for KanamoriTruncated {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(blocks) = self.blocks.as_ref() else {
            return Vec::new();
        };
        let channel = match self.chain {
            Chain::Pair => AuxChannel::Pair,
            Chain::Hole => AuxChannel::Hole,
        };
        Vec::from(blocks.auxiliaries(channel, self.lists.aux_basis()))
    }
    fn name(&self) -> &'static str {
        self.chain.name()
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

/// The weight of the second Born entry of the combinations: the pp chain
/// carries the second Born term once and the ph chain of the full kernel
/// twice, so `weight` keeps the term once (`1 + 2 - 2 = 1`).
const WEIGHT: f64 = -2.0;

/// The combination of the two chains with the second Born entry:
/// `Sigma = L_pp + L_ph + weight Sigma^2B` on the two-time parts, the
/// Hartree-Fock block written once by the pp chain.
struct Combined<P, H> {
    /// The name.
    name: &'static str,

    /// The second Born approximation, the weight `weight` on its two-time
    /// part.
    born: KanamoriSecondBorn,

    /// The chain of the particle-particle channel.
    pp: P,

    /// The chain of the particle-hole channel.
    ph: H,

    /// The weight of the two-time part of the second Born entry.
    weight: f64,

    /// The two-time self-energy and the effective Hamiltonian of the
    /// component being combined; allocated at the first entry.
    scratch: Option<(GreenSet, HamiltonianSet)>,
}

impl<P: SelfEnergy, H: SelfEnergy> Combined<P, H> {
    /// The combination of `pp` and `ph` for `cluster` on a grid with `nt`
    /// steps of `hstep`.
    fn new(
        name: &'static str,
        cluster: &Cluster,
        nt: i64,
        hstep: f64,
        weight: f64,
        pp: P,
        ph: H,
    ) -> Combined<P, H> {
        Combined {
            name,
            born: KanamoriSecondBorn::new(cluster, nt, hstep),
            pp,
            ph,
            weight,
            scratch: None,
        }
    }

    /// One entry of the three stages on the steps `tstps` (the Matsubara
    /// slot, the steps `0..=k`, or the step `tstp`): the pp chain writes
    /// `sigma` and `h_eff`, whose Hartree part is kept; the ph chain and
    /// the second Born entry write the scratch buffers and add their
    /// two-time self-energies to `sigma`.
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
        let Combined {
            born,
            pp,
            ph,
            weight,
            scratch,
            ..
        } = self;
        entry(pp, sigma, h_eff)?;
        let (s_part, h_part) = scratch.get_or_insert_with(|| {
            (
                GreenSet::zeros(ctx.contour, sigma.layout(), sigma.n_points()),
                HamiltonianSet::new(ctx.contour, h_eff.layout(), h_eff.n_points(), Complex::ZERO),
            )
        });
        // a component adds its Hartree part to a copy of `h`
        let copy_hamiltonian = |h_part: &mut HamiltonianSet| {
            for (dst, src) in h_part.iter_mut().zip(ctx.h.iter()) {
                for t in tstps.clone() {
                    dst.block_mut(t).copy_from_slice(src.block(t));
                }
            }
        };
        copy_hamiltonian(h_part);
        entry(ph, s_part, h_part)?;
        accumulate(sigma, s_part, 1.0, tstps.clone());
        copy_hamiltonian(h_part);
        entry(born, s_part, h_part)?;
        accumulate(sigma, s_part, *weight, tstps);
        Ok(())
    }
}

impl<P: SelfEnergy, H: SelfEnergy> SelfEnergy for Combined<P, H> {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the two chains; the second Born part keeps none
        let mut out = self.pp.auxiliaries();
        out.extend(self.ph.auxiliaries());
        out
    }
    fn name(&self) -> &'static str {
        self.name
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
        self.pp.reset();
        self.ph.reset();
    }
}

/// The third-order approximation (TOA) of the Kanamori cluster
/// (`docs/theory/kanamori-third-order.md`): the two chains truncated after
/// their second rung and the second Born entry,
///
/// ```text
/// Sigma^TOA = L^(3)_pp + L^(3)_ph - 2 Sigma^2B
/// ```
///
/// on the two-time parts, with the Hartree-Fock block once.
pub struct KanamoriToa(Combined<KanamoriTruncated, KanamoriTruncated>);

impl KanamoriToa {
    /// The approximation for `cluster` on a grid with `nt` steps of
    /// `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriToa {
        KanamoriToa::with_weight(cluster, nt, hstep, WEIGHT)
    }

    /// The approximation with the weight `weight` of the second Born
    /// entry in place of `WEIGHT`: the other weights are not exact through
    /// the second order and serve the comparison.
    pub fn with_weight(cluster: &Cluster, nt: i64, hstep: f64, weight: f64) -> KanamoriToa {
        KanamoriToa(Combined::new(
            "KanamoriTOA",
            cluster,
            nt,
            hstep,
            weight,
            KanamoriTruncated::new(cluster, nt, hstep, Chain::Pair),
            KanamoriTruncated::new(cluster, nt, hstep, Chain::Hole),
        ))
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.0.pp.sigma_hartree_at(tstp)
    }
}

impl SelfEnergy for KanamoriToa {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        self.0.auxiliaries()
    }
    fn name(&self) -> &'static str {
        self.0.name()
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.0.matsubara(ctx, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.0.start(ctx, g, sigma, h_eff)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.0.step(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {
        self.0.reset();
    }
}

/// The fluctuation-exchange (FLEX) approximation of the Kanamori cluster
/// (`docs/theory/kanamori-third-order.md`): the two full ladders and the
/// second Born entry,
///
/// ```text
/// Sigma^FLEX = L_pp + L_ph - 2 Sigma^2B
/// ```
///
/// on the two-time parts, with the Hartree-Fock block once.
pub struct KanamoriFlex(Combined<KanamoriTPP, KanamoriTPHFull>);

impl KanamoriFlex {
    /// The approximation for `cluster` on a grid with `nt` steps of
    /// `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriFlex {
        KanamoriFlex::with_weight(cluster, nt, hstep, WEIGHT)
    }

    /// The approximation with the weight `weight` of the second Born
    /// entry in place of `WEIGHT`: the other weights are not exact through
    /// the second order and serve the comparison.
    pub fn with_weight(cluster: &Cluster, nt: i64, hstep: f64, weight: f64) -> KanamoriFlex {
        KanamoriFlex(Combined::new(
            "KanamoriFLEX",
            cluster,
            nt,
            hstep,
            weight,
            KanamoriTPP::new(cluster, nt, hstep),
            KanamoriTPHFull::new(cluster, nt, hstep),
        ))
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.0.pp.sigma_hartree_at(tstp)
    }
}

impl SelfEnergy for KanamoriFlex {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        self.0.auxiliaries()
    }
    fn name(&self) -> &'static str {
        self.0.name()
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.0.matsubara(ctx, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.0.start(ctx, g, sigma, h_eff)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.0.step(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {
        self.0.reset();
    }
}
