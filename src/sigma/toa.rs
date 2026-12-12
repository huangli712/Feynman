//
// Project : QuYuan (曲院)
// File    : src/sigma/toa.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the third-order approximation of the Hubbard cluster
//

//!
//! The third-order approximation (TOA) of the on-site Hubbard cluster
//! (`docs/theory/toa.md`): `Sigma^TOA = Sigma^H + Sigma^{(2)} +
//! Sigma^{(3)}` with the complete third-order self-energy.
//!
//! *Remarks* : *Composition*
//!
//! The ladder of a channel truncated after its second rung, `T = Q - Q V Q`,
//! carries the Hartree part, the second Born term and one of the two
//! third-order chains. With the two truncated ladders and the second Born
//! entry evaluated on the same `G`,
//!
//! ```text
//! Sigma^TOA = L^{(3)}_pp + L^{(3)}_ph - Sigma^2B,
//! ```
//!
//! the weight `- 1` of the second Born term removes the Hartree part and
//! the common `U^2` term that the two truncated ladders carry once
//! (`1 + 1 - 1 = 1`); the Hartree block is the one of the second Born
//! approximation, written once.
//!
//! *Remarks* : *The rung*
//!
//! `Q V Q` is the contour convolution of the bubble with itself through
//! the vertex at the time of the middle vertex (the convolution of the
//! library with the time factor), the bubble being its own Hermitian
//! conjugate partner; no integral equation is solved. The bubbles and the
//! closing contractions are those of `tpp.rs` (the pair bubble, the
//! closing line at the reversed arguments) and `tph.rs` (the
//! particle-hole bubble, the closing line at the same arguments).
//!
//! *Scope*
//!
//! The on-site `U` alone of a Hubbard cluster: the constructor rejects
//! a `V_ij` bond and a Kanamori vertex by a panic, as the constructors
//! of the components do. Since V10b (2026-12-08) the sites may carry
//! several orbitals with the intra-orbital `U` alone (`docs/theory/toa.md`,
//! section 12).
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, Sign, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::convolution::{convolution_timestep, incr_convolution_mat};

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::Pair;
use crate::model::Cluster;
use crate::model::Vertex;
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SecondBorn, SelfEnergy, SolveError};

use crate::kernels::clear_step;
use crate::model::index;
use crate::sigma::channel_pair;
use crate::sigma::ladder::{
    add_hartree, block, block_contour, block_mut, screen, step_blocks, vertex_spin_diagonal,
};
use crate::sigma::{tph, tpp};

/// The bubble of a channel on the step: `(tstp, g, pairs, q)`.
type Bubble = fn(i64, &ContourGreen, &[Pair], &mut ContourGreen);

/// The closing contraction of a channel on the step:
/// `(tstp, g, w, pairs, sigma)`.
type Contraction = fn(i64, &ContourGreen, &ContourGreen, &[Pair], &mut ContourGreen);

/// The third-order approximation: the second Born entry, the two
/// truncated ladders and the scratch buffers of the combination,
/// allocated at the first entry.
pub struct Toa {
    /// The second Born approximation, the weight `- 1`.
    born: SecondBorn,

    /// The truncated ladder of the particle-particle channel.
    pp: Truncated,

    /// The truncated ladder of the particle-hole channel.
    ph: Truncated,

    /// The two-time self-energy of the second Born entry, the one of the
    /// truncated ladder being combined, and the effective Hamiltonian
    /// that ladder writes.
    scratch: Option<(GreenSet, GreenSet, HamiltonianSet)>,
}

/// The channel of a truncated ladder.
#[derive(Clone, Copy)]
enum Channel {
    /// The particle-particle channel.
    Pair,

    /// The particle-hole channel.
    Hole,
}

impl Channel {
    /// The bubble and the closing contraction of the channel: those of
    /// `tpp.rs` or those of `tph.rs`.
    fn closures(self) -> (Bubble, Contraction) {
        match self {
            Channel::Pair => (tpp::pair_bubble, tpp::self_energy),
            Channel::Hole => (tph::bubble, tph::self_energy),
        }
    }

    /// The element pairs of the bubble and of the closing contraction of
    /// `n` site-orbitals.
    fn pairs(self, n: usize) -> (Vec<Pair>, Vec<Pair>) {
        match self {
            Channel::Pair => (tpp::bubble_pairs(n), tpp::sigma_pairs(n)),
            Channel::Hole => (tph::bubble_pairs(n), tph::sigma_pairs(n)),
        }
    }
}

/// The bosonic blocks of a truncated ladder, on a block contour of the
/// block size; allocated at the first entry.
pub(crate) struct Blocks {
    /// The bubble `Q`, the source of the ladder.
    pub(crate) source: ContourGreen,

    /// The rung `R = Q V Q`.
    pub(crate) rung: ContourGreen,

    /// The truncated ladder `T = Q - R`.
    pub(crate) ladder: ContourGreen,

    /// The screened ladder `W = V T V`.
    pub(crate) screened: ContourGreen,
}

impl Blocks {
    /// The bosonic blocks of the block size `d` on the grid of
    /// `ctx.contour`, zero.
    pub(crate) fn new(ctx: &SolverContext, d: usize) -> Blocks {
        let zeros = || ContourGreen::new(&block_contour(ctx.contour, d), Sign::Bose, Complex::ZERO);
        Blocks {
            source: zeros(),
            rung: zeros(),
            ladder: zeros(),
            screened: zeros(),
        }
    }

    /// The auxiliary pair of the blocks (V6e of the v4 plan): `chi`, the
    /// truncated ladder, and `screened`, of the channel `channel` of a
    /// cluster on the basis `basis`.
    pub(crate) fn auxiliaries<'a>(
        &'a self,
        channel: AuxChannel,
        basis: AuxBasis,
    ) -> [Auxiliary<'a>; 2] {
        channel_pair(channel, None, None, basis, &self.ladder, &self.screened)
    }
}

/// The ladder of a channel truncated after its second rung,
/// `T = Q - Q V Q`: the Hartree term and the self-energy `i [V T V] G`,
/// the second Born term and one third-order chain.
struct Truncated {
    /// The channel.
    channel: Channel,

    /// The spin-diagonal vertex of the on-site interaction per step
    /// record (the library steps `0..=nt`, then the initial values).
    vertex: Vec<DenseMat>,

    /// The vertex as a function of time: the factor of the rung at the
    /// middle vertex.
    vertex_in_time: TimeFunction,

    /// The source of the Hartree block.
    hf: Vertex,

    /// `Sigma^H` of the library steps `0..=nt`, then the Matsubara slot.
    sigma_h: Vec<DenseMat>,

    /// The element pairs of the bubble and of the closing contraction.
    pairs: (Vec<Pair>, Vec<Pair>),

    /// The bosonic blocks; allocated at the first entry.
    blocks: Option<Blocks>,
}

impl Truncated {
    /// The truncated ladder of `channel` for `cluster` on a grid with
    /// `nt` steps of `hstep`.
    fn new(cluster: &Cluster, nt: i64, hstep: f64, channel: Channel) -> Truncated {
        let (n, d) = (cluster.n_site_orbitals(), cluster.n_spin_orbitals());
        let mut u = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            u.push((0..n).map(|i| cluster.u_at(i, t)).collect::<Vec<f64>>());
        }
        u.push((0..n).map(|i| cluster.u_initial(i)).collect());
        let vertex: Vec<DenseMat> = u.iter().map(|ui| vertex_spin_diagonal(ui, d)).collect();
        let mut vertex_in_time = TimeFunction::new(nt as usize, d, d, Complex::ZERO);
        for (tstp, v) in (0..=nt).chain([MATSUBARA]).zip(&vertex) {
            vertex_in_time.block_mut(tstp).copy_from_slice(v.raw());
        }
        Truncated {
            channel,
            vertex,
            vertex_in_time,
            hf: Vertex::new(cluster, nt, hstep),
            sigma_h: vec![DenseMat::zeros(d); nt as usize + 2],
            pairs: channel.pairs(n),
            blocks: None,
        }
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
        let Truncated {
            channel,
            vertex,
            vertex_in_time,
            hf,
            sigma_h,
            pairs,
            blocks,
        } = self;
        let ws = blocks.get_or_insert_with(|| Blocks::new(ctx, vertex[0].nrows()));
        let (bubble, contract) = channel.closures();
        let initial = vertex.len() - 1;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            for tstp in tstps.clone() {
                bubble(tstp, gb, &pairs.0, &mut ws.source);
            }
            for tstp in tstps.clone() {
                rung(tstp, ctx, &mut ws.rung, &ws.source, vertex_in_time);
                // the truncated ladder `T = Q - R`
                truncate(tstp, &mut ws.ladder, &ws.source, &ws.rung, initial);
                screen(tstp, &ws.ladder, vertex, &mut ws.screened);
                contract(tstp, gb, &ws.screened, &pairs.1, sb);
                let sh = add_hartree(tstp, gb, hf.at(tstp), hb);
                let i = index(tstp, sigma_h.len());
                sigma_h[i] = sh;
            }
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
        Vec::from(blocks.auxiliaries(channel, AuxBasis::SpinOrbital))
    }
    fn name(&self) -> &'static str {
        match self.channel {
            Channel::Pair => "TPP(3)",
            Channel::Hole => "TPH(3)",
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

/// The rung `R = Q V Q` of the step: the convolution of the bubble `Q`
/// with itself through the vertex `V` at the time of the middle vertex,
/// by the library; the bubble is its own Hermitian conjugate partner and
/// the vertex at the Matsubara end is the initial value.
pub(crate) fn rung(
    tstp: i64,
    ctx: &SolverContext,
    r: &mut ContourGreen,
    q: &ContourGreen,
    v: &TimeFunction,
) {
    rung_with(tstp, ctx.integ, ctx.solver.beta, ctx.hstep(), r, q, v);
}

/// `rung` with the integrator, the inverse temperature and the step in
/// place of the context: the truncated ladders of the lattice are built
/// from the bubbles again after the solve (V23b of the v5 plan).
#[allow(clippy::too_many_arguments)]
pub(crate) fn rung_with(
    tstp: i64,
    integ: &Integrator,
    beta: f64,
    hstep: f64,
    r: &mut ContourGreen,
    q: &ContourGreen,
    v: &TimeFunction,
) {
    clear_step(tstp, r);
    if tstp == MATSUBARA {
        incr_convolution_mat(r, q, Some(v), q, integ, beta, Complex::ONE);
    } else {
        convolution_timestep(tstp, r, q, q, Some(v), q, q, integ, beta, hstep, None);
    }
}

/// The truncated ladder `T = Q - R` on the blocks of the step, with
/// `initial` the position of the initial values in a step record.
pub(crate) fn truncate(
    tstp: i64,
    t: &mut ContourGreen,
    q: &ContourGreen,
    r: &ContourGreen,
    initial: usize,
) {
    for (c, k, _, _) in step_blocks(tstp, q, initial) {
        for (x, (y, z)) in block_mut(t, c, k)
            .iter_mut()
            .zip(block(q, c, k).iter().zip(block(r, c, k)))
        {
            *x = *y - *z;
        }
    }
}

impl Toa {
    /// The approximation for `cluster` on a grid of `nt` steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> Toa {
        assert!(
            !cluster.has_v() && !cluster.has_kanamori(),
            "TOA: the on-site Hubbard cluster alone (docs/theory/toa.md)"
        );
        Toa {
            born: SecondBorn::new(cluster, nt, hstep),
            pp: Truncated::new(cluster, nt, hstep, Channel::Pair),
            ph: Truncated::new(cluster, nt, hstep, Channel::Hole),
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
    /// two truncated ladders write the scratch buffers and add their
    /// two-time self-energies to `sigma`; `- 2 Sigma^2B` closes the weight
    /// `- 1`.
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
        let Toa {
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

impl SelfEnergy for Toa {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the two truncated ladders; the second Born part keeps none
        let mut out = self.pp.auxiliaries();
        out.extend(self.ph.auxiliaries());
        out
    }
    fn name(&self) -> &'static str {
        "TOA"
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

/// `dst[t] = src[t]` at the steps `tstps` for every block.
pub(crate) fn copy_at(dst: &mut GreenSet, src: &GreenSet, tstps: RangeInclusive<i64>) {
    for (d, s) in dst.iter_mut().zip(src.iter()) {
        for t in tstps.clone() {
            d.memcpy_from_at(t, s);
        }
    }
}

/// `dst[t] += w src[t]` at the steps `tstps` for every block.
pub(crate) fn accumulate(dst: &mut GreenSet, src: &GreenSet, w: f64, tstps: RangeInclusive<i64>) {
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
    use kadanoffbaym::types::{Contour, Sign};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::types::MATSUBARA;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::greens::{KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling};
    use crate::sigma::{Flex, TMatrixPH, TMatrixPP};

    use crate::driver::SolverContext;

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

    /// The grid of the cases and its context.
    fn setup() -> (Contour, Integrator, Solver, HamiltonianSet, GreenSet) {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: 2 }, 1, Complex::ZERO);
        let g = fixed_input(&contour, &symmetric_hopping(&mut 5));
        (contour, integ, solver, h, g)
    }

    /// Runs every entry of `approx` on the fixed input `g` and returns
    /// the self-energy block of the single point and the effective
    /// Hamiltonian it wrote.
    fn entry(
        approx: &mut impl SelfEnergy,
        ctx: &SolverContext,
        g: &GreenSet,
        h: &HamiltonianSet,
        nt: i64,
    ) -> (ContourGreen, HamiltonianSet) {
        let mut sigma = GreenSet::zeros(ctx.contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let mut h_eff = h.clone();
        approx.matsubara(ctx, g, &mut sigma, &mut h_eff).unwrap();
        approx.start(ctx, g, &mut sigma, &mut h_eff).unwrap();
        for tstp in ctx.order() + 1..=nt {
            approx.step(ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
        }
        (sigma.get(KPointIdx(0), 0).clone(), h_eff)
    }

    /// The self-energies of TOA, FLEX, the second Born, TPP and TPH on
    /// the fixed input `g` of the dimer with the on-site `u`.
    fn all(u: f64, ctx: &SolverContext, g: &GreenSet, h: &HamiltonianSet) -> [ContourGreen; 5] {
        let cluster = dimer(Coupling::constant(u));
        let (a, _) = entry(&mut Toa::new(&cluster, 4, 0.1), ctx, g, h, 4);
        let (b, _) = entry(&mut Flex::new(&cluster, 4, 0.1), ctx, g, h, 4);
        let (c, _) = entry(&mut SecondBorn::new(&cluster, 4, 0.1), ctx, g, h, 4);
        let (d, _) = entry(&mut TMatrixPP::new(&cluster, 4, 0.1), ctx, g, h, 4);
        let (e, _) = entry(&mut TMatrixPH::new(&cluster, 4, 0.1), ctx, g, h, 4);
        [a, b, c, d, e]
    }

    /// Case T0 (V10b): a cluster with two orbitals per site and the
    /// intra-orbital `U` alone is taken (it was rejected until V10b),
    /// under the name of the TOA.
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
        assert_eq!(Toa::new(&cluster, 1, 0.05).name(), "TOA");
    }

    /// Case T1: `U -> 0` gives no self-energy, no Hartree block and the
    /// Hamiltonian unchanged.
    #[test]
    fn zero_coupling_gives_no_self_energy() {
        let (contour, integ, solver, h, g) = setup();
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut toa = Toa::new(&dimer(Coupling::constant(0.0)), 4, 0.1);
        let (sigma, h_eff) = entry(&mut toa, &ctx, &g, &h, 4);
        assert_eq!(norm(&sigma), 0.0);
        for tstp in [MATSUBARA, 0, 1, 2, 3, 4] {
            assert!(
                toa.sigma_hartree_at(tstp)
                    .raw()
                    .iter()
                    .all(|z| *z == Complex::ZERO)
            );
        }
        for (a, b) in h_eff.iter().zip(h.iter()) {
            assert_eq!(a.raw(), b.raw());
        }
    }

    /// Case T2: at the fixed spin-diagonal input `Sigma^TOA - Sigma^2B`
    /// is the third order, the same `U^3` coefficient at every coupling,
    /// and it is the third order of the ladders: `Sigma^TOA - Sigma^TPP -
    /// Sigma^TPH + Sigma^2B` is of the fourth order.
    #[test]
    fn third_order_is_that_of_the_ladders() {
        let (contour, integ, solver, h, g) = setup();
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let [toa1, _, born1, tpp1, tph1] = all(0.2, &ctx, &g, &h);
        let [toa2, _, born2, tpp2, tph2] = all(0.1, &ctx, &g, &h);
        let [toa4, _, born4, tpp4, tph4] = all(0.05, &ctx, &g, &h);
        // the third order: |TOA - 2B| / U^3 is a constant
        let ratio = [
            distance(&toa1, &born1) / 0.2f64.powi(3),
            distance(&toa2, &born2) / 0.1f64.powi(3),
            distance(&toa4, &born4) / 0.05f64.powi(3),
        ];
        eprintln!("T2: |TOA - 2B| / U^3 at 0.2, 0.1, 0.05: {ratio:.6?}");
        assert!(
            (ratio[0] - ratio[2]).abs() <= 1e-9 * ratio[2]
                && (ratio[1] - ratio[2]).abs() <= 1e-9 * ratio[2],
            "{ratio:?}"
        );
        // the remainder of the two ladders is of the fourth order
        let remainder =
            |toa: &ContourGreen, tpp: &ContourGreen, tph: &ContourGreen, born: &ContourGreen| {
                norm(&linear(&[
                    (toa, 1.0),
                    (tpp, -1.0),
                    (tph, -1.0),
                    (born, 1.0),
                ]))
            };
        let size = [
            remainder(&toa1, &tpp1, &tph1, &born1),
            remainder(&toa2, &tpp2, &tph2, &born2),
            remainder(&toa4, &tpp4, &tph4, &born4),
        ];
        let exponent = [(size[0] / size[1]).log2(), (size[1] / size[2]).log2()];
        eprintln!(
            "T2: |TOA - TPP - TPH + 2B| {:.6e}, {:.6e}, {:.6e}; the exponents {:.4}, {:.4}",
            size[0], size[1], size[2], exponent[0], exponent[1]
        );
        assert!(
            (3.5..=4.5).contains(&exponent[0]) && (3.5..=4.5).contains(&exponent[1]),
            "{exponent:?}"
        );
    }

    /// Case T3: `Sigma^FLEX - Sigma^TOA` agrees through `U^3` and is of
    /// the fourth order.
    #[test]
    fn flex_minus_toa_starts_at_the_fourth_order() {
        let (contour, integ, solver, h, g) = setup();
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let [toa1, flex1, _, _, _] = all(0.2, &ctx, &g, &h);
        let [toa2, flex2, _, _, _] = all(0.1, &ctx, &g, &h);
        let [toa4, flex4, _, _, _] = all(0.05, &ctx, &g, &h);
        let size = [
            distance(&flex1, &toa1),
            distance(&flex2, &toa2),
            distance(&flex4, &toa4),
        ];
        let exponent = [(size[0] / size[1]).log2(), (size[1] / size[2]).log2()];
        eprintln!(
            "T3: |FLEX - TOA| / U^4 at 0.2, 0.1, 0.05: {:.6}, {:.6}, {:.6}; the exponents {:.4}, {:.4}",
            size[0] / 0.2f64.powi(4),
            size[1] / 0.1f64.powi(4),
            size[2] / 0.05f64.powi(4),
            exponent[0],
            exponent[1]
        );
        assert!(
            (3.5..=4.5).contains(&exponent[0]) && (3.5..=4.5).contains(&exponent[1]),
            "{exponent:?}"
        );
    }

    /// Case T4: the Hartree block and the effective Hamiltonian are those
    /// of the second Born approximation, bit for bit.
    #[test]
    fn hartree_block_is_that_of_the_second_born() {
        let (contour, integ, solver, h, g) = setup();
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let cluster = dimer(Coupling::constant(0.7));
        let mut toa = Toa::new(&cluster, 4, 0.1);
        let (_, h_toa) = entry(&mut toa, &ctx, &g, &h, 4);
        let mut born = SecondBorn::new(&cluster, 4, 0.1);
        let (_, h_born) = entry(&mut born, &ctx, &g, &h, 4);
        for tstp in [MATSUBARA, 0, 1, 2, 3, 4] {
            assert_eq!(
                toa.sigma_hartree_at(tstp).raw(),
                born.sigma_hartree_at(tstp).raw()
            );
        }
        for (a, b) in h_toa.iter().zip(h_born.iter()) {
            assert_eq!(a.raw(), b.raw());
        }
    }

    /// Case T5 (the cluster part): at a fixed `G` the third-order term
    /// scales with the cube of the couplings.
    #[test]
    fn third_order_scales_as_the_cube() {
        let (contour, integ, solver, h, g) = setup();
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let [toa1, _, born1, _, _] = all(0.2, &ctx, &g, &h);
        let [toa2, _, born2, _, _] = all(0.1, &ctx, &g, &h);
        let full = linear(&[(&toa1, 1.0), (&born1, -1.0)]);
        let half = linear(&[(&toa2, 8.0), (&born2, -8.0)]);
        let (d, n) = (distance(&full, &half), norm(&full));
        eprintln!("T5: |(TOA - 2B)(U) - 8 (TOA - 2B)(U / 2)|: {d:.3e} against {n:.3e}");
        assert!(d <= 1e-12 * n, "{d:.3e} {n:.3e}");
    }

    /// Case T6: one start entry is complete. The rung of a start step
    /// `n <= k` reads the bubbles of the steps up to `k`, so the
    /// self-energy after the first entry on the fixed `g` equals the one
    /// after a second entry (a single pass would leave the first entry
    /// with the bubbles of the later steps missing).
    #[test]
    fn one_start_entry_is_complete() {
        let (contour, integ, solver, h, g) = setup();
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.3,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let cluster = dimer(Coupling::constant(0.2));
        let started = |entries: usize| {
            let mut toa = Toa::new(&cluster, 4, 0.1);
            let mut sigma = GreenSet::zeros(ctx.contour, SpinLayout::Dense { n_orb: 2 }, 1);
            let mut h_eff = h.clone();
            toa.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
            for _ in 0..entries {
                toa.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
            }
            sigma.get(KPointIdx(0), 0).clone()
        };
        let d = distance(&started(1), &started(2));
        eprintln!("T6: |start once - start twice| {d:.3e}");
        assert_eq!(d, 0.0, "one start entry of TOA is incomplete: {d:.3e}");
    }
}
