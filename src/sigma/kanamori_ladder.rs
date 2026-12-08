//
// Project : QuYuan (曲院)
// File    : src/sigma/kanamori_ladder.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the GW, TPP and TPH channels of the Kanamori interaction
//

//!
//! The GW, TPP and TPH approximations of the antisymmetrized vertex of the
//! Kanamori interaction (`docs/theory/kanamori.md`, section 6), through
//! the ladder core (`src/sigma/ladder.rs`) and the pair basis
//! (`src/sigma/pairs.rs`).
//!
//! *GW*: the matrix GW of `docs/theory/vertex.md`, section 4, with the
//! density matrix of the vertex, `W_{a b} = \bar v_{a b, a b}`: the
//! polarization `P_{a b} = -i G_{a b}(t, t') G_{b a}(t', t)` over every
//! pair, `chi = P + P W chi`, `delta W = W chi W` and
//! `Sigma = Sigma^{HF} + i G delta W`.
//!
//! *TPP*: the particle-particle ladder of `docs/theory/vertex.md`, section 5,
//! with the full antisymmetrized vertex as the rung, the matrix element
//! `v_{[a b], [c d]} = \bar v_{a b, c d}` of `H_int` between the pair
//! states, `T = Phi - Phi v T`, `W = v T v` and
//! `Sigma_{p q} = i sum_{b h} s_{p b} s_{q h} W_{[p b], [q h]}(1, 2) G_{h b}(2, 1)`.
//!
//! *TPH*: the particle-hole ladder with the diagonal rung of the density
//! part, `v_{(p r), (q s)} = W_{p r} delta_{p q} delta_{r s}`,
//! `T = Phi - Phi v T` and `Sigma_{p q} = i sum_{r s} W_{(p r), (q s)}(1, 2) G_{r s}(1, 2)`;
//! the spin-flip and the pair-hopping terms are not diagonal in the pairs
//! and act through the Hartree-Fock block only.
//!
//! *Remarks* : *Hartree-Fock*
//!
//! The instantaneous part is the Hartree-Fock block of the full vertex
//! (`BareVertex::hartree_fock`, `docs/theory/kanamori.md`, section 3),
//! added to `h_eff` and recorded.
//!
//! *Remarks* : *Limits*
//!
//! With one orbital per site the three approximations are `gw.rs`, `tpp.rs`
//! and `tph.rs`; with `J = 0` they are the density-density channels with
//! the interaction matrix `W`.
//!

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::Pair;
use crate::model::{BareVertex, Cluster};
use crate::sigma::ladder::{HartreeFock, LadderCore};
use crate::sigma::pairs::{Channel, PairBasis, PairLists};
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SelfEnergy, SolveError};

use crate::sigma::gw::self_energy as gw_self_energy;
use crate::sigma::gw::{polarization, polarization_pairs};
use crate::sigma::pairs::{
    bubble as basis_bubble, density_vertex, rung_ph, rung_ph_full, rung_pp,
    self_energy as basis_self_energy,
};

/// The sign of the density channel: `F = -P W`.
const GW_SIGN: f64 = -1.0;

/// The sign of the particle-particle channel: `F = +Phi v`.
const PP_SIGN: f64 = 1.0;

/// The sign of the particle-hole channel: `F = +Phi v`, as `tph.rs`.
const PH_SIGN: f64 = 1.0;

/// The GW approximation of the Kanamori vertex: the Hartree-Fock term of
/// the full vertex and the self-energy `i G delta W` through its density
/// matrix.
pub struct KanamoriGW {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The polarization pairs of every element.
    pairs: Vec<Pair>,
}

impl KanamoriGW {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriGW {
        let bare = BareVertex::new(cluster, nt, hstep);
        KanamoriGW {
            core: LadderCore::from_steps(
                nt,
                "KanamoriGW",
                bare.size(),
                density_vertex(&bare),
                HartreeFock::Kanamori(bare),
            ),
            pairs: polarization_pairs(cluster.n_spin_orbitals()),
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.core.sigma_hartree_at(tstp)
    }

    /// The density matrix `W` at the library step `tstp` (`MATSUBARA` for
    /// the initial values).
    pub fn vertex_at(&self, tstp: i64) -> &DenseMat {
        self.core.vertex_at(tstp)
    }
}

impl SelfEnergy for KanamoriGW {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        // the density channel of the Kanamori vertex on the spin-orbitals
        self.core.workspace.as_ref().map_or_else(Vec::new, |ws| {
            Vec::from(ws.auxiliaries(AuxChannel::Gw, AuxBasis::SpinOrbital))
        })
    }
    fn name(&self) -> &'static str {
        "KanamoriGW"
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
            gw_self_energy(tstp, g, w, pairs, s)
        };
        self.core
            .write_matsubara(ctx, g, sigma, h_eff, &bubble, GW_SIGN, &self_energy)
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
            gw_self_energy(tstp, g, w, pairs, s)
        };
        self.core
            .write_start(ctx, g, sigma, h_eff, &bubble, GW_SIGN, &self_energy)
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
            gw_self_energy(tstp, g, w, pairs, s)
        };
        self.core
            .write_step(ctx, tstp, g, sigma, h_eff, &bubble, GW_SIGN, &self_energy)
    }

    fn reset(&mut self) {}
}

/// The T-matrix approximation of the Kanamori vertex in the
/// particle-particle channel: the Hartree-Fock term of the full vertex
/// and the self-energy `i [v T v] G` of the pair basis.
pub struct KanamoriTPP {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The contraction lists of the pair basis.
    lists: PairLists,
}

impl KanamoriTPP {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriTPP {
        let bare = BareVertex::new(cluster, nt, hstep);
        let basis = PairBasis::connected(&bare, Channel::ParticleParticle);
        let rung = rung_pp(&bare, &basis);
        KanamoriTPP {
            core: LadderCore::from_steps(
                nt,
                "KanamoriTPP",
                bare.size(),
                rung,
                HartreeFock::Kanamori(bare),
            ),
            lists: PairLists::new(&basis, cluster.n_spin_orbitals()),
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.core.sigma_hartree_at(tstp)
    }
}

impl SelfEnergy for KanamoriTPP {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.core.workspace.as_ref() else {
            return Vec::new();
        };
        Vec::from(ws.auxiliaries(AuxChannel::Pair, self.lists.aux_basis()))
    }
    fn name(&self) -> &'static str {
        "KanamoriTPP"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleParticle, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleParticle, lists, g, w, s)
        };
        self.core
            .write_matsubara(ctx, g, sigma, h_eff, &bubble, PP_SIGN, &self_energy)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleParticle, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleParticle, lists, g, w, s)
        };
        self.core
            .write_start(ctx, g, sigma, h_eff, &bubble, PP_SIGN, &self_energy)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleParticle, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleParticle, lists, g, w, s)
        };
        self.core
            .write_step(ctx, tstp, g, sigma, h_eff, &bubble, PP_SIGN, &self_energy)
    }

    fn reset(&mut self) {}
}

/// The T-matrix approximation of the Kanamori vertex in the particle-hole
/// channel: the Hartree-Fock term of the full vertex and the self-energy
/// `i [v T v] G` of the pair basis with the diagonal rung of the density
/// part.
pub struct KanamoriTPH {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The contraction lists of the pair basis.
    lists: PairLists,
}

impl KanamoriTPH {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriTPH {
        let bare = BareVertex::new(cluster, nt, hstep);
        let basis = PairBasis::connected(&bare, Channel::ParticleHole);
        let rung = rung_ph(&bare, &basis);
        KanamoriTPH {
            core: LadderCore::from_steps(
                nt,
                "KanamoriTPH",
                bare.size(),
                rung,
                HartreeFock::Kanamori(bare),
            ),
            lists: PairLists::new(&basis, cluster.n_spin_orbitals()),
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.core.sigma_hartree_at(tstp)
    }
}

impl SelfEnergy for KanamoriTPH {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.core.workspace.as_ref() else {
            return Vec::new();
        };
        Vec::from(ws.auxiliaries(AuxChannel::Hole, self.lists.aux_basis()))
    }
    fn name(&self) -> &'static str {
        "KanamoriTPH"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleHole, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s)
        };
        self.core
            .write_matsubara(ctx, g, sigma, h_eff, &bubble, PH_SIGN, &self_energy)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleHole, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s)
        };
        self.core
            .write_start(ctx, g, sigma, h_eff, &bubble, PH_SIGN, &self_energy)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleHole, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s)
        };
        self.core
            .write_step(ctx, tstp, g, sigma, h_eff, &bubble, PH_SIGN, &self_energy)
    }

    fn reset(&mut self) {}
}

/// The particle-hole ladder of the Kanamori vertex with the full
/// antisymmetrized kernel, `v_{(p r), (q s)} = \bar v_{p s, q r}` over every
/// pair a tuple scatters (`PairBasis::scattered`): the Hartree-Fock term
/// of the full vertex and the self-energy `i [v T v] G` of the pair basis
/// (`docs/theory/kanamori-third-order.md`).
pub struct KanamoriTPHFull {
    /// The per-step records and the workspace.
    core: LadderCore,

    /// The contraction lists of the pair basis.
    lists: PairLists,
}

impl KanamoriTPHFull {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriTPHFull {
        let bare = BareVertex::new(cluster, nt, hstep);
        let basis = PairBasis::scattered(&bare);
        let rung = rung_ph_full(&bare, &basis);
        KanamoriTPHFull {
            core: LadderCore::from_steps(
                nt,
                "KanamoriTPHFull",
                bare.size(),
                rung,
                HartreeFock::Kanamori(bare),
            ),
            lists: PairLists::new(&basis, cluster.n_spin_orbitals()),
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        self.core.sigma_hartree_at(tstp)
    }
}

impl SelfEnergy for KanamoriTPHFull {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.core.workspace.as_ref() else {
            return Vec::new();
        };
        Vec::from(ws.auxiliaries(AuxChannel::Hole, self.lists.aux_basis()))
    }
    fn name(&self) -> &'static str {
        "KanamoriTPHFull"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleHole, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s)
        };
        self.core
            .write_matsubara(ctx, g, sigma, h_eff, &bubble, PH_SIGN, &self_energy)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleHole, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s)
        };
        self.core
            .write_start(ctx, g, sigma, h_eff, &bubble, PH_SIGN, &self_energy)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let lists = &self.lists;
        let bubble = |tstp: i64, g: &ContourGreen, p: &mut ContourGreen| {
            basis_bubble(tstp, Channel::ParticleHole, lists, g, p)
        };
        let self_energy = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
            basis_self_energy(tstp, Channel::ParticleHole, lists, g, w, s)
        };
        self.core
            .write_step(ctx, tstp, g, sigma, h_eff, &bubble, PH_SIGN, &self_energy)
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::types::{Contour, Sign};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::driver::Rows;
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::Coupling;
    use crate::sigma::{GW, KanamoriSecondBorn, TMatrixPH, TMatrixPP};

    use crate::greens::SPIN;

    use crate::driver::vie2_residual;

    /// A Hubbard dimer with hopping `t = 1`, the on-site `u`, `mu = 0.5`
    /// and the inert Kanamori arrays `J` and `U'` of one orbital.
    fn hubbard_dimer(u: f64) -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(u); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.3); 2],
            vec![Coupling::constant(1.2); 2],
        )
        .unwrap()
    }

    /// One site with two orbitals, `mu = 0.5`, the hopping `t` between
    /// the two orbitals, the on-site `u` and the Kanamori couplings `up`
    /// and `j`.
    fn atom(u: f64, up: f64, j: f64, t: f64) -> Cluster {
        let hopping = if t == 0.0 {
            vec![]
        } else {
            vec![(0, 1, Coupling::constant(t))]
        };
        Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            hopping,
            vec![Coupling::constant(u); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(j); 2],
            vec![Coupling::constant(up); 2],
        )
        .unwrap()
    }

    /// The density-density image of the atom at `J = 0`: the `V_ij` bond
    /// between the two orbitals carries `U'`.
    fn bonded_atom(u: f64, v: f64) -> Cluster {
        Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(u); 2],
            vec![(0, 1, Coupling::constant(v))],
            Coupling::constant(0.5),
        )
        .unwrap()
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

    /// A spin-dependent random Hermitian hopping of `n` site-orbitals:
    /// the block is spin-block-diagonal.
    fn hopping(n: usize, state: &mut u64) -> DenseMat {
        let mut h = DenseMat::zeros(SPIN * n);
        for s in 0..SPIN {
            for i in 0..n {
                for j in i..n {
                    let z = random(state).scale(0.4);
                    let z = if i == j { Complex::new(z.re, 0.0) } else { z };
                    h.set(SPIN * i + s, SPIN * j + s, z);
                    h.set(SPIN * j + s, SPIN * i + s, z.conj());
                }
            }
        }
        h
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

    /// The harness of a fixed input: the grid, the solver settings, `h`
    /// and `G` of one block of `n` site-orbitals.
    struct Fixture {
        /// The number of site-orbitals of the block.
        n: usize,

        /// The real-time steps of the grid, of the step `h = 0.1`.
        nt: i64,

        /// The contour, `ntau = 8` and `beta = 5`.
        contour: Contour,

        /// The integrator of the solver order 2.
        integ: Integrator,

        /// The solver settings.
        solver: Solver,

        /// `h` as the solvers receive it: zero.
        h: HamiltonianSet,

        /// The fixed input `G`: the free solution of a spin-dependent
        /// random hopping, `mu = 0.3`.
        g: GreenSet,
    }

    impl Fixture {
        /// The fixture of a block of `n` site-orbitals with `nt` steps
        /// and the hopping of `state`.
        fn new(n: usize, nt: i64, state: &mut u64) -> Fixture {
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
            let h = HamiltonianSet::new(&contour, SpinLayout::Dense { n_orb: n }, 1, Complex::ZERO);
            let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: n }, 1);
            let mut gb = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            from_ham(&mut gb, 0.3, &hopping(n, state), 5.0, 0.1);
            g.get_mut(KPointIdx(0), 0).memcpy_from(&gb);
            Fixture {
                n,
                nt,
                contour,
                integ: Integrator::new(2),
                solver,
                h,
                g,
            }
        }

        /// The solver context.
        fn ctx(&self) -> SolverContext<'_> {
            SolverContext {
                contour: &self.contour,
                mu: 0.3,
                h: &self.h,
                integ: &self.integ,
                solver: &self.solver,
            }
        }

        /// Runs every entry of `approx` on the fixed input and returns
        /// the self-energy block.
        fn sigma(&self, approx: &mut impl SelfEnergy) -> ContourGreen {
            let ctx = self.ctx();
            let mut sigma = GreenSet::zeros(&self.contour, SpinLayout::Dense { n_orb: self.n }, 1);
            let mut h_eff = self.h.clone();
            approx
                .matsubara(&ctx, &self.g, &mut sigma, &mut h_eff)
                .unwrap();
            approx.start(&ctx, &self.g, &mut sigma, &mut h_eff).unwrap();
            for tstp in ctx.order() + 1..=self.nt {
                approx
                    .step(&ctx, tstp, &self.g, &mut sigma, &mut h_eff)
                    .unwrap();
            }
            sigma.get(KPointIdx(0), 0).clone()
        }
    }

    /// Case L7: with one orbital per site the Kanamori channels are the
    /// Hubbard ones: on a fixed spin-block-diagonal input the
    /// self-energies of `KanamoriGW`, `KanamoriTPP` and `KanamoriTPH`
    /// equal those of `GW`, `TMatrixPP` and `TMatrixPH` (the arrays `U'`
    /// and `J` of a single orbital are inert).
    #[test]
    fn single_orbital_is_the_hubbard_channel() {
        let cluster = hubbard_dimer(0.8);
        assert!(!cluster.has_kanamori());
        let f = Fixture::new(2, 4, &mut 3);
        let kanamori = [
            f.sigma(&mut KanamoriGW::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPP::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPH::new(&cluster, 4, 0.1)),
        ];
        let hubbard = [
            f.sigma(&mut GW::new(&cluster, 4, 0.1)),
            f.sigma(&mut TMatrixPP::new(&cluster, 4, 0.1)),
            f.sigma(&mut TMatrixPH::new(&cluster, 4, 0.1)),
        ];
        let pairs: Vec<f64> = kanamori
            .iter()
            .zip(&hubbard)
            .map(|(a, b)| distance(a, b))
            .collect();
        eprintln!(
            "Kanamori vs Hubbard, single orbital: GW {:.3e}, TPP {:.3e}, TPH {:.3e}",
            pairs[0], pairs[1], pairs[2]
        );
        assert!(pairs.iter().all(|&d| d <= 1e-12), "{pairs:?}");
    }

    /// Case L8: at `J = 0` the Kanamori vertex is the density-density one
    /// with `U'` between the orbitals: the self-energies of the Kanamori
    /// channels of the atom equal those of the density-density channels on
    /// the atom with the `U'` bond, on a fixed spin-block-diagonal input.
    #[test]
    fn j_zero_is_the_density_density_channel() {
        let (u, up) = (0.8, 0.6);
        let cluster = atom(u, up, 0.0, 0.0);
        let bonded = bonded_atom(u, up);
        let f = Fixture::new(2, 4, &mut 3);
        let kanamori = [
            f.sigma(&mut KanamoriGW::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPP::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPH::new(&cluster, 4, 0.1)),
        ];
        let density = [
            f.sigma(&mut GW::new(&bonded, 4, 0.1)),
            f.sigma(&mut TMatrixPP::new(&bonded, 4, 0.1)),
            f.sigma(&mut TMatrixPH::new(&bonded, 4, 0.1)),
        ];
        let pairs: Vec<f64> = kanamori
            .iter()
            .zip(&density)
            .map(|(a, b)| distance(a, b))
            .collect();
        eprintln!(
            "Kanamori vs density-density at J = 0: GW {:.3e}, TPP {:.3e}, TPH {:.3e}",
            pairs[0], pairs[1], pairs[2]
        );
        assert!(pairs.iter().all(|&d| d <= 1e-12), "{pairs:?}");
    }

    /// Case L9: with `U' = J = 0` the two-orbital atom with a hopping
    /// between the orbitals is the Hubbard dimer of the two orbitals: the
    /// Kanamori channels equal the density-density ones on the same
    /// cluster.
    #[test]
    fn zero_kanamori_couplings_are_the_hubbard_model() {
        let cluster = atom(0.8, 0.0, 0.0, 1.0);
        assert!(!cluster.has_kanamori());
        let f = Fixture::new(2, 4, &mut 3);
        let kanamori = [
            f.sigma(&mut KanamoriGW::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPP::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPH::new(&cluster, 4, 0.1)),
        ];
        let density = [
            f.sigma(&mut GW::new(&cluster, 4, 0.1)),
            f.sigma(&mut TMatrixPP::new(&cluster, 4, 0.1)),
            f.sigma(&mut TMatrixPH::new(&cluster, 4, 0.1)),
        ];
        let pairs: Vec<f64> = kanamori
            .iter()
            .zip(&density)
            .map(|(a, b)| distance(a, b))
            .collect();
        eprintln!(
            "Kanamori vs density-density at U' = J = 0: GW {:.3e}, TPP {:.3e}, TPH {:.3e}",
            pairs[0], pairs[1], pairs[2]
        );
        assert!(pairs.iter().all(|&d| d <= 1e-12), "{pairs:?}");
    }

    /// With every coupling zero the two-time self-energies of the three
    /// channels vanish.
    #[test]
    fn zero_couplings_give_no_self_energy() {
        let cluster = atom(0.0, 0.0, 0.0, 0.0);
        let f = Fixture::new(2, 4, &mut 3);
        for sigma in [
            f.sigma(&mut KanamoriGW::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPP::new(&cluster, 4, 0.1)),
            f.sigma(&mut KanamoriTPH::new(&cluster, 4, 0.1)),
        ] {
            assert_eq!(distance(&sigma, &scaled(&sigma, 0.0)), 0.0);
        }
    }

    /// With the couplings scaled by `s` the particle-particle ladder of
    /// the Kanamori vertex minus its second Born falls as `s^3`: the rung
    /// `v` and the bubble carry the second Born of the vertex at order
    /// `v^2`.
    #[test]
    fn tpp_starts_at_the_second_born() {
        let f = Fixture::new(2, 4, &mut 3);
        let mut previous = f64::MAX;
        for s in [1.0, 0.5, 0.25] {
            let cluster = atom(0.3 * s, 0.2 * s, 0.1 * s, 0.0);
            let ladder = f.sigma(&mut KanamoriTPP::new(&cluster, 4, 0.1));
            let born = f.sigma(&mut KanamoriSecondBorn::new(&cluster, 4, 0.1));
            let d = distance(&ladder, &born) / (s * s);
            eprintln!("Kanamori TPP: |ladder - 2B| / s^2 at s = {s}: {d:.3e}");
            assert!(d < 0.8 * previous, "s = {s}: {d:.3e} vs {previous:.3e}");
            previous = d;
        }
    }

    /// Case L6: the three channels solve their equations on every stored
    /// element, in the convention of the solver.
    #[test]
    fn channels_solve_their_equations() {
        let cluster = atom(1.0, 0.6, 0.2, 0.0);
        let f = Fixture::new(2, 4, &mut 3);
        let mut gw = KanamoriGW::new(&cluster, 4, 0.1);
        let mut tph = KanamoriTPH::new(&cluster, 4, 0.1);
        let mut tpp = KanamoriTPP::new(&cluster, 4, 0.1);
        let _ = f.sigma(&mut gw);
        let _ = f.sigma(&mut tph);
        let _ = f.sigma(&mut tpp);
        for (name, ws) in [
            ("GW", gw.core.workspace.as_ref().unwrap()),
            ("TPH", tph.core.workspace.as_ref().unwrap()),
            ("TPP", tpp.core.workspace.as_ref().unwrap()),
        ] {
            let r = vie2_residual(
                Rows::All,
                &ws.solution,
                &ws.kernel,
                &ws.kernel_cc,
                &ws.source,
                &f.integ,
                5.0,
                0.1,
            );
            eprintln!(
                "Kanamori {name}: X + F*X - Q: mat {:.3e}, ret {:.3e}, less {:.3e}, lmix {:.3e}",
                r.mat, r.ret, r.less, r.lmix
            );
            assert!(
                r.mat <= 1e-9 && r.ret <= 1e-9 && r.less <= 1e-9 && r.lmix <= 1e-9,
                "Kanamori {name}"
            );
        }
    }
}
