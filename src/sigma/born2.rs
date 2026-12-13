//
// Project : QuYuan (曲院)
// File    : src/sigma/born2.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second Born approximation of a cluster
//

//!
//! The second Born approximation of a real-space cluster through the
//! density-density vertex of the on-site `U` and the non-local `V_ij`
//! (`docs/theory/born2.md`, `docs/theory/vertex.md`): the Hartree-Fock
//! block of the vertex, written into `h_eff`, and the second-order
//! self-energy
//!
//! ```math
//! \Sigma^{(2)}_{p q}(t, t') = \sum_{b g} V_{p b}(t) V_{q g}(t')
//!     \left[ G_{p q} G_{b g}(t, t') G_{g b}(t', t)
//!         - G_{p g}(t, t') G_{b q}(t, t') G_{g b}(t', t) \right],
//! ```
//!
//! the direct term as the bubble `P = -i G G` over every pair (the
//! pairwise contraction `bubble1`), the screening `W = V P V` with the
//! vertex at the two time arguments of every block, and the pairwise
//! contraction `bubble2` of `G` with `W`; the exchange term by the kernel
//! `exchange_step`. With `V_ij = 0` the exchange vanishes for a
//! spin-block-diagonal `G` and the opposite-spin bubble of `born2.md` is
//! recovered.
//!
//! *Remarks* : *Index*
//!
//! The cluster is one dense block with the spin-orbital `(i, sigma)` at
//! `2 i + sigma`, `i` the site-orbital.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign};

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::Pair;
use crate::model::{Cluster, Vertex};
use crate::sigma::{SelfEnergy, SolveError};

use crate::kernels::{bubble1_step, bubble2_step, clear_step, exchange_step};
use crate::model::{hartree_fock, index};
use crate::sigma::Channel;
use crate::sigma::ladder::{screen, screen_with};

/// The second Born approximation of a cluster: the Hartree-Fock block and
/// the second-order self-energy of the density-density vertex, the
/// on-site `U` and the non-local `V_ij`.
#[derive(Clone, Debug)]
pub struct SecondBorn {
    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara slot
    /// (the initial state); recorded for the energy observables.
    sigma_h: Vec<DenseMat>,

    /// The vertex matrix of every step.
    vertex: Vertex,

    /// The polarization pairs: every element `(a, b)`, the lines
    /// `(a, b)` and `(b, a)`.
    bubble_pairs: Vec<Pair>,

    /// The self-energy pairs: every element `(a, b)` and the line `(a, b)`.
    sigma_pairs: Vec<Pair>,

    /// The exchange pairs: the output element `(p, q)`, the lines
    /// `(p, g)`, `(b, q)` and `(g, b)`, over the entries of the vertex
    /// that are non-zero at some step.
    exchange_pairs: Vec<Pair>,

    /// The on-site part of the vertex of a cluster with a bond, for the
    /// channel of the interaction energy (`docs/theory/channels.md`);
    /// `None` without a bond.
    onsite: Option<Vertex>,

    /// Whether the run asked for the channel (`SelfEnergy::resolve_channels`).
    resolved: bool,

    /// The scratch blocks; allocated at the first entry.
    workspace: Option<Workspace>,
}

impl SecondBorn {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the cluster carries a Kanamori `U'`
    /// or `J`, which `KanamoriSecondBorn` treats.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> SecondBorn {
        assert!(nt >= 1, "SecondBorn: at least one real-time step");
        assert!(
            !cluster.has_kanamori(),
            "SecondBorn: the cluster carries a Kanamori U' or J; use KanamoriSecondBorn (docs/theory/kanamori.md)"
        );
        let d = cluster.n_spin_orbitals();
        let vertex = Vertex::new(cluster, nt, hstep);
        SecondBorn {
            sigma_h: vec![DenseMat::zeros(d); nt as usize + 2],
            exchange_pairs: exchange_pairs(&vertex),
            vertex,
            bubble_pairs: polarization_pairs(d),
            sigma_pairs: polarization_pairs(d),
            onsite: cluster.has_v().then(|| Vertex::onsite(cluster, nt, hstep)),
            resolved: false,
            workspace: None,
        }
    }

    /// The block of `Sigma^HF` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())]
    }

    /// Writes `Sigma^{(2)}` of the step `tstp` into `sigma` and adds
    /// `Sigma^HF` of the step to `h_eff[tstp]`, for every block; the
    /// scratch blocks are allocated at the first entry and reused by every
    /// block in turn; records the Hartree-Fock block of the last block.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let t_index = index(tstp, self.sigma_h.len());
        let ws = self
            .workspace
            .get_or_insert_with(|| Workspace::new(ctx, self.vertex.size()));
        let hf = self.vertex.at(tstp);
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            second_order_step(
                tstp,
                gb,
                &self.bubble_pairs,
                &self.sigma_pairs,
                &self.exchange_pairs,
                self.vertex.blocks(),
                &mut ws.polarization,
                &mut ws.screened,
                sb,
            );
            let sh = hartree_fock(hf, &density_matrix(gb, tstp));
            for (x, y) in hb.block_mut(tstp).iter_mut().zip(sh.raw()) {
                *x += *y;
            }
            last = Some(sh);
            // the channel of the interaction energy
            // (`docs/theory/channels.md`, section 3): the direct term with
            // the vertex replaced by its on-site part at the left and at
            // the right; the exchange term carries the bond alone
            if let Some(onsite) = &self.onsite
                && self.resolved
            {
                let d = self.vertex.size();
                let channel = ws.channel.get_or_insert_with(|| Channel::new(ctx, d, d));
                let tag = |tstp: i64, g: &ContourGreen, w: &ContourGreen, s: &mut ContourGreen| {
                    clear_step(tstp, s);
                    bubble2_step(
                        tstp,
                        s,
                        g,
                        g,
                        w,
                        w,
                        &self.sigma_pairs,
                        Complex::new(1.0, 0.0),
                    );
                };
                // `W^{(L)} = U(1) P(1, 2) V(2)` and `W^{(R)} = V(1) P(1, 2) U(2)`
                let [left, right] = &mut channel.screened;
                clear_step(tstp, left);
                screen_with(
                    tstp,
                    &ws.polarization,
                    onsite.blocks(),
                    self.vertex.blocks(),
                    left,
                );
                clear_step(tstp, right);
                screen_with(
                    tstp,
                    &ws.polarization,
                    self.vertex.blocks(),
                    onsite.blocks(),
                    right,
                );
                channel.tag(tstp, gb, &tag);
                channel.write_hartree_fock(tstp, onsite.at(tstp), gb);
            }
        }
        if let Some(sh) = last {
            self.sigma_h[t_index] = sh;
        }
        Ok(())
    }
    /// The channel energies of the steps `tstps`
    /// (`docs/theory/channels.md`, section 5): the Galitskii term of the
    /// tagged pair of every block of `g` added to the Hartree-Fock part
    /// of the step; nothing for a run that does not resolve the channel.
    fn add_channel_energies(
        &mut self,
        ctx: &SolverContext,
        tstps: std::ops::RangeInclusive<i64>,
        g: &GreenSet,
    ) {
        if let Some(channel) = self.workspace.as_mut().and_then(|ws| ws.channel.as_mut()) {
            for gb in g.iter() {
                for tstp in tstps.clone() {
                    channel.add_correlation(ctx, tstp, gb);
                }
            }
        }
    }
}

impl SelfEnergy for SecondBorn {
    fn name(&self) -> &'static str {
        "2B"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, MATSUBARA, g, sigma, h_eff)?;
        self.add_channel_energies(ctx, MATSUBARA..=MATSUBARA, g);
        Ok(())
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for tstp in 0..=ctx.order() {
            self.write(ctx, tstp, g, sigma, h_eff)?;
        }
        self.add_channel_energies(ctx, 0..=ctx.order(), g);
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
        self.write(ctx, tstp, g, sigma, h_eff)?;
        self.add_channel_energies(ctx, tstp..=tstp, g);
        Ok(())
    }

    fn resolve_channels(&mut self) {
        self.resolved = self.onsite.is_some();
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        self.workspace
            .as_ref()
            .and_then(|ws| ws.channel.as_ref())
            .map(Channel::energy)
    }

    fn reset(&mut self) {}
}

/// The scratch blocks of the polarization and the screened interaction.
#[derive(Clone, Debug)]
struct Workspace {
    /// The scratch block of the polarization.
    polarization: ContourGreen,

    /// The scratch block of the screened interaction.
    screened: ContourGreen,

    /// The record of the channel of the interaction energy; allocated at
    /// the first entry of a run that resolves it.
    channel: Option<Channel>,
}

impl Workspace {
    /// The scratch blocks of the block size `d` on the grid of `contour`
    /// (a block contour, not the sizes of the grid contour).
    fn new(ctx: &SolverContext, d: usize) -> Workspace {
        let c = ctx.contour;
        let block_contour = Contour::new(c.nt, c.ntau, d as i64, d as i64, c.tmax(), c.beta);
        let zeros = || ContourGreen::new(&block_contour, Sign::Bose, Complex::ZERO);
        Workspace {
            polarization: zeros(),
            screened: zeros(),
            channel: None,
        }
    }
}

/// The pairs of every element `(c1, c2)` of a block of size `d` with the
/// lines `(c1, c2)`: `bubble1` reads the partner line swapped as
/// `G_{c2 c1}(t', t)`, `bubble2` reads `B` at the element itself.
fn polarization_pairs(d: usize) -> Vec<Pair> {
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

/// The exchange pairs of a vertex: for every `(p, q)` and every `b` with
/// a non-zero `V_{p b}` and `g` with a non-zero `V_{q g}` at some step,
/// the output element `(p, q)` and the lines `(p, g)`, `(b, q)`; the
/// third line `(g, b)` is fixed by them.
fn exchange_pairs(vertex: &Vertex) -> Vec<Pair> {
    let d = vertex.size();
    let mut bonded = vec![vec![false; d]; d];
    for v in vertex.blocks() {
        for (p, row) in bonded.iter_mut().enumerate() {
            for (b, flag) in row.iter_mut().enumerate() {
                if v.get(p, b) != Complex::ZERO {
                    *flag = true;
                }
            }
        }
    }
    let mut out = Vec::new();
    for p in 0..d {
        for q in 0..d {
            for (b, _) in bonded[p].iter().enumerate().filter(|(_, x)| **x) {
                for (g, _) in bonded[q].iter().enumerate().filter(|(_, x)| **x) {
                    out.push(Pair {
                        c1: p,
                        c2: q,
                        a1: p,
                        a2: g,
                        b1: b,
                        b2: q,
                    });
                }
            }
        }
    }
    out
}

/// Writes `Sigma^{(2)}` of the step `tstp` of `sigma` from `g` by the
/// kernels (`docs/theory/vertex.md`, section 3): the bubble
/// `P = -bubble1(G, G)` over every pair, the screening `W = V P V` with
/// the vertex at the two time arguments, the direct term
/// `Sigma = bubble2(G, W)` over every pair and the exchange term by
/// `exchange_step`; the step of every destination is cleared before the
/// accumulation.
#[allow(clippy::too_many_arguments)]
fn second_order_step(
    tstp: i64,
    g: &ContourGreen,
    bubble_pairs: &[Pair],
    sigma_pairs: &[Pair],
    exchange_pairs: &[Pair],
    vertex: &[DenseMat],
    p: &mut ContourGreen,
    w: &mut ContourGreen,
    sigma: &mut ContourGreen,
) {
    clear_step(tstp, p);
    bubble1_step(tstp, p, g, g, g, g, bubble_pairs, Complex::new(-1.0, 0.0));
    clear_step(tstp, w);
    screen(tstp, p, vertex, w);
    clear_step(tstp, sigma);
    bubble2_step(tstp, sigma, g, g, w, w, sigma_pairs, Complex::new(1.0, 0.0));
    exchange_step(
        tstp,
        sigma,
        g,
        exchange_pairs,
        vertex,
        Complex::new(-1.0, 0.0),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::TimeFunction;
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::convolution::{bubble1, bubble2};
    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling, Drive};

    use crate::greens::SPIN;

    /// A dimer with hopping `t = 1`, the on-site `u` on both sites and the
    /// bond `v` between them.
    fn dimer_with_v(u: Coupling, v: Coupling) -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![u; 2],
            vec![(0, 1, v)],
            Coupling::constant(0.5),
        )
        .unwrap()
    }

    /// The context of a grid with `nt` steps and the solver order 2.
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

    /// Fills every stored element of `g` with pseudo-random numbers.
    fn randomize(g: &mut ContourGreen, state: &mut u64) {
        for z in g.mat.raw_mut() {
            *z = random(state);
        }
        for z in g.ret.raw_mut() {
            *z = random(state);
        }
        for z in g.lmix.raw_mut() {
            *z = random(state);
        }
        for z in g.less.raw_mut() {
            *z = random(state);
        }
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

    /// Copies the element `(c1, c2)` of the step `tstp` of `src` into
    /// `dst`, scaled by `s`: the Matsubara component at `MATSUBARA`, and
    /// otherwise the retarded row, the lesser column and the lmix row.
    fn scale_step(
        src: &ContourGreen,
        dst: &mut ContourGreen,
        tstp: i64,
        c1: usize,
        c2: usize,
        s: f64,
    ) {
        let d2 = src.size2;
        if tstp == MATSUBARA {
            for m in 0..=src.ntau {
                let v = src.mat.block(m)[c1 * d2 + c2];
                dst.mat.block_mut(m)[c1 * d2 + c2] = v.scale(s);
            }
            return;
        }
        let ntau = src.ntau as i64;
        for m in 0..=tstp {
            let v = src.ret.block(src.ret.idx(tstp, m))[c1 * d2 + c2];
            dst.ret.block_mut(dst.ret.idx(tstp, m))[c1 * d2 + c2] = v.scale(s);
            let v = src.less.block(src.less.idx(m, tstp))[c1 * d2 + c2];
            dst.less.block_mut(dst.less.idx(m, tstp))[c1 * d2 + c2] = v.scale(s);
        }
        for m in 0..=ntau {
            let v = src.lmix.block(src.lmix.idx(tstp, m))[c1 * d2 + c2];
            dst.lmix.block_mut(dst.lmix.idx(tstp, m))[c1 * d2 + c2] = v.scale(s);
        }
    }

    /// The opposite-spin bubble pairs of `n` site-orbitals, the arithmetic
    /// of P3: the output element `(a, b)` of spin `s` and the lines
    /// `(a', b')`, `(b', a')` of the opposite spin.
    fn onsite_bubble_pairs(n: usize) -> Vec<Pair> {
        (0..n)
            .flat_map(|i| {
                (0..n).flat_map(move |j| {
                    (0..SPIN).map(move |s| Pair {
                        c1: SPIN * i + s,
                        c2: SPIN * j + s,
                        a1: SPIN * i + (1 - s),
                        a2: SPIN * j + (1 - s),
                        b1: SPIN * i + (1 - s),
                        b2: SPIN * j + (1 - s),
                    })
                })
            })
            .collect()
    }

    /// Case U4: the on-site reduction. With `V_ij = 0` the second Born
    /// through the vertex matrix equals the arithmetic of P3 element by
    /// element: the polarization as the library's `bubble1` of the
    /// opposite-spin pairs scaled by `-U_i U_j`, and the self-energy as
    /// the library's `bubble2` of `G` with it, at `MATSUBARA` and at every
    /// step, on the free `G` of a random hermitian spin-block-diagonal
    /// Hamiltonian (the exchange term vanishes on a spin-block-diagonal
    /// `G`; a Hamiltonian with spin flips would activate it).
    #[test]
    fn onsite_reduction_matches_the_p3_arithmetic() {
        let contour = Contour::new(3, 4, 4, 4, 0.3, 5.0);
        let mut h0 = DenseMat::zeros(4);
        let mut state = 3u64;
        for a in 0..4 {
            for b in a..4 {
                if a % SPIN != b % SPIN {
                    continue;
                }
                let z = random(&mut state).scale(0.4);
                let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                h0.set(a, b, z);
                h0.set(b, a, z.conj());
            }
        }
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        from_ham(&mut g, 0.3, &h0, 5.0, 0.1);
        let u = [0.7, -1.3];
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(u[0]), Coupling::constant(u[1])],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        let (mut p, mut w) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let steps_list = [MATSUBARA, 0, 1, 2, 3];
        let pairs = onsite_bubble_pairs(2);
        for pair in &pairs {
            for &tstp in &steps_list {
                bubble1(
                    tstp, &mut p, pair.c1, pair.c2, &g, &g, pair.a1, pair.a2, &g, &g, pair.b1,
                    pair.b2,
                );
            }
        }
        for pair in &pairs {
            for &tstp in &steps_list {
                scale_step(
                    &p,
                    &mut w,
                    tstp,
                    pair.c1,
                    pair.c2,
                    -u[pair.c1 / SPIN] * u[pair.c2 / SPIN],
                );
            }
        }
        let mut reference = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for pair in &pairs {
            for &tstp in &steps_list {
                bubble2(
                    tstp,
                    &mut reference,
                    pair.c1,
                    pair.c2,
                    &g,
                    &g,
                    pair.c1,
                    pair.c2,
                    &w,
                    &w,
                    pair.c1,
                    pair.c2,
                );
            }
        }
        let vertex = Vertex::new(&cluster, 3, 0.1);
        let (mut scratch_p, mut scratch_w) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let mut mine = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for &tstp in &steps_list {
            second_order_step(
                tstp,
                &g,
                &polarization_pairs(4),
                &polarization_pairs(4),
                &exchange_pairs(&vertex),
                vertex.blocks(),
                &mut scratch_p,
                &mut scratch_w,
                &mut mine,
            );
        }
        let diff = distance(&mine, &reference);
        eprintln!("second Born through the vertex against the P3 arithmetic: {diff:.3e}");
        assert!(diff <= 1e-12, "vertex vs P3 arithmetic: {diff:.3e}");
    }

    /// The self-energy and the Hartree-Fock block of the step `tstp` for
    /// the couplings `(u, v)` stepping from zero at `t = 0`, on the fixed
    /// random input `g`.
    fn evaluate(
        ctx: &SolverContext,
        h: &HamiltonianSet,
        g: &GreenSet,
        u: f64,
        v: f64,
        tstp: i64,
    ) -> (GreenSet, DenseMat) {
        let cluster = dimer_with_v(
            Coupling::driven(0.0, u, Drive::step(0.0)),
            Coupling::driven(0.0, v, Drive::step(0.0)),
        );
        let mut approx = SecondBorn::new(&cluster, 3, 0.1);
        let mut sigma = GreenSet::zeros(&contour_of(ctx), SpinLayout::Dense { n_orb: 2 }, 1);
        let mut h_eff = h.clone();
        if tstp == MATSUBARA {
            approx.matsubara(ctx, g, &mut sigma, &mut h_eff).unwrap();
        } else {
            approx.step(ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
        }
        (sigma, approx.sigma_hartree_at(tstp).clone())
    }

    /// The contour of a context.
    fn contour_of(ctx: &SolverContext) -> Contour {
        Contour::new(
            ctx.contour.nt,
            ctx.contour.ntau,
            4,
            4,
            ctx.contour.tmax(),
            ctx.contour.beta,
        )
    }

    /// Case W (on-site): for a fixed input `G` the second-order self-energy
    /// is homogeneous of degree two in `U` (`Sigma(U/2) = Sigma(U)/4`)
    /// and carries the factor `U_i(t) U_j(t')` element by element: a step
    /// drive of `U` at `t = 0` leaves the Matsubara and lmix components
    /// zero and the elements with both ends after the step nonzero; the
    /// Hartree term is linear in `U` and vanishes with it.
    #[test]
    fn weak_coupling_scaling() {
        let (contour, integ, solver) = context(3);
        let mut hopping = TimeFunction::zeros(3, 4, 4);
        for tstp in -1..=3 {
            let blk = hopping.block_mut(tstp);
            blk[2] = Complex::new(1.0, 0.0);
            blk[8] = Complex::new(1.0, 0.0);
            blk[7] = Complex::new(1.0, 0.0);
            blk[13] = Complex::new(1.0, 0.0);
        }
        let h = HamiltonianSet::from_fn(&contour, SpinLayout::Dense { n_orb: 2 }, 1, |_, _, _| {
            hopping.clone()
        });
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.5,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        randomize(g.get_mut(KPointIdx(0), 0), &mut 11);
        let scale = |u: f64, tstp: i64| evaluate(&ctx, &h, &g, u, 0.0, tstp);
        for &tstp in &[MATSUBARA, 1, 3] {
            let (s1, sh1) = scale(2.0, tstp);
            let (s2, sh2) = scale(1.0, tstp);
            let (a, b) = (s1.get(KPointIdx(0), 0), s2.get(KPointIdx(0), 0));
            // the second-order term scales by 4 ...
            for (x, y) in a
                .ret
                .raw()
                .iter()
                .chain(a.less.raw())
                .chain(a.lmix.raw())
                .chain(a.mat.raw())
                .zip(
                    b.ret
                        .raw()
                        .iter()
                        .chain(b.less.raw())
                        .chain(b.lmix.raw())
                        .chain(b.mat.raw()),
                )
            {
                assert!(
                    (*x - y.scale(4.0)).abs() <= 1e-13,
                    "tstp {tstp}: {x} vs 4 {y}"
                );
            }
            // ... the Hartree term is linear
            for p in 0..4 {
                for q in 0..4 {
                    let (x, y) = (sh1.get(p, q), sh2.get(p, q));
                    assert!((x - y.scale(2.0)).abs() <= 1e-14);
                }
            }
        }
        // the step drive at t = 0: the Matsubara and lmix components vanish
        let (s, _) = scale(2.0, 2);
        let sb = s.get(KPointIdx(0), 0);
        for z in sb.mat.raw().iter().chain(sb.lmix.raw()) {
            assert_eq!(*z, Complex::ZERO);
        }
        let mut nonzero = 0;
        for m in 0..=2 {
            for p in 0..4 {
                for q in 0..4 {
                    if sb.ret.block(sb.ret.idx(2, m))[p * 4 + q] != Complex::ZERO
                        || sb.less.block(sb.less.idx(m, 2))[p * 4 + q] != Complex::ZERO
                    {
                        nonzero += 1;
                    }
                }
            }
        }
        assert!(nonzero > 0);
        // U = 0: no self-energy, no Hartree term
        let (s0, sh0) = scale(0.0, 2);
        let sb = s0.get(KPointIdx(0), 0);
        for z in sb
            .ret
            .raw()
            .iter()
            .chain(sb.less.raw())
            .chain(sb.lmix.raw())
        {
            assert_eq!(*z, Complex::ZERO);
        }
        assert_eq!(sh0.raw(), DenseMat::zeros(4).raw());
    }

    /// The channel of a bond of amplitude zero is the potential energy
    /// itself (`docs/theory/channels.md`, section 5): on a fixed random
    /// input, block diagonal in spin, `E_U = E_pot` at the Matsubara slot
    /// and at every step, those of the start-up block included; without a
    /// bond the approximation does not resolve the channel.
    #[test]
    fn the_channel_of_a_zero_bond_is_the_potential_energy() {
        let (contour, integ, solver) = context(3);
        let h = HamiltonianSet::from_fn(&contour, SpinLayout::Dense { n_orb: 2 }, 1, |_, _, _| {
            TimeFunction::zeros(3, 4, 4)
        });
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.5,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        randomize(g.get_mut(KPointIdx(0), 0), &mut 5);
        // block diagonal in spin, as in the runs of the cluster table: the
        // exchange term of the second Born vanishes there
        let gb = g.get_mut(KPointIdx(0), 0);
        for raw in [
            gb.mat.raw_mut(),
            gb.ret.raw_mut(),
            gb.less.raw_mut(),
            gb.lmix.raw_mut(),
        ] {
            for blk in raw.as_chunks_mut::<16>().0 {
                for p in 0..4 {
                    for q in 0..4 {
                        if p % 2 != q % 2 {
                            blk[p * 4 + q] = Complex::ZERO;
                        }
                    }
                }
            }
        }
        let cluster = dimer_with_v(Coupling::constant(2.0), Coupling::constant(0.0));
        let mut approx = SecondBorn::new(&cluster, 3, 0.1);
        approx.resolve_channels();
        assert!(approx.hubbard_channel().is_none());
        let mut sigma = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let mut h_eff = h.clone();
        approx.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        approx.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        for tstp in 2..=3 {
            approx.step(&ctx, tstp, &g, &mut sigma, &mut h_eff).unwrap();
        }
        let channel = approx.hubbard_channel().unwrap();
        let gb = g.get(KPointIdx(0), 0);
        for tstp in [MATSUBARA, 0, 1, 2, 3] {
            let (_, e_pot, _) = crate::observables::energy(
                tstp,
                gb,
                sigma.get(KPointIdx(0), 0),
                approx.sigma_hartree_at(tstp),
                h.get(KPointIdx(0), 0).block(tstp),
                &density_matrix(gb, tstp),
                &integ,
                solver.beta,
                0.1,
            );
            let e_u = channel[index(tstp, channel.len())];
            assert!(
                (e_u - e_pot).abs() <= 1e-12,
                "tstp {tstp}: E_U {e_u} against E_pot {e_pot}"
            );
        }
        // without a bond the channel stays unresolved
        let free = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        let mut plain = SecondBorn::new(&free, 3, 0.1);
        plain.resolve_channels();
        plain.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        assert!(plain.hubbard_channel().is_none());
    }

    /// Case W (non-local vertex): with `U` and `V` both stepping from
    /// zero, the second-order self-energy at fixed random input is
    /// homogeneous of degree two when both couplings are scaled, the
    /// Hartree-Fock block is linear, and the exchange term is active: it
    /// changes the self-energy with a finite `V` and drops out exactly
    /// with `V = 0` on a spin-block-diagonal input.
    #[test]
    fn nonlocal_vertex_scaling() {
        let (contour, integ, solver) = context(3);
        let mut hopping = TimeFunction::zeros(3, 4, 4);
        for tstp in -1..=3 {
            let blk = hopping.block_mut(tstp);
            blk[2] = Complex::new(1.0, 0.0);
            blk[8] = Complex::new(1.0, 0.0);
            blk[7] = Complex::new(1.0, 0.0);
            blk[13] = Complex::new(1.0, 0.0);
        }
        let h = HamiltonianSet::from_fn(&contour, SpinLayout::Dense { n_orb: 2 }, 1, |_, _, _| {
            hopping.clone()
        });
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.5,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        randomize(g.get_mut(KPointIdx(0), 0), &mut 23);
        for &tstp in &[MATSUBARA, 1, 3] {
            let (s1, sh1) = evaluate(&ctx, &h, &g, 1.6, 0.8, tstp);
            let (s2, sh2) = evaluate(&ctx, &h, &g, 0.8, 0.4, tstp);
            let (a, b) = (s1.get(KPointIdx(0), 0), s2.get(KPointIdx(0), 0));
            for (x, y) in a
                .ret
                .raw()
                .iter()
                .chain(a.less.raw())
                .chain(a.lmix.raw())
                .chain(a.mat.raw())
                .zip(
                    b.ret
                        .raw()
                        .iter()
                        .chain(b.less.raw())
                        .chain(b.lmix.raw())
                        .chain(b.mat.raw()),
                )
            {
                assert!(
                    (*x - y.scale(4.0)).abs() <= 1e-13,
                    "tstp {tstp}: {x} vs 4 {y}"
                );
            }
            for p in 0..4 {
                for q in 0..4 {
                    assert!((sh1.get(p, q) - sh2.get(p, q).scale(2.0)).abs() <= 1e-14);
                }
            }
        }
        // the exchange term is active with a finite V on the random input
        let cluster = dimer_with_v(Coupling::constant(1.2), Coupling::constant(0.7));
        let vertex = Vertex::new(&cluster, 3, 0.1);
        let d = 4;
        let (mut p, mut w) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let (mut with, mut without) = (
            ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO),
        );
        let gb = g.get(KPointIdx(0), 0);
        for &tstp in &[MATSUBARA, 0, 1, 2, 3] {
            second_order_step(
                tstp,
                gb,
                &polarization_pairs(d),
                &polarization_pairs(d),
                &exchange_pairs(&vertex),
                vertex.blocks(),
                &mut p,
                &mut w,
                &mut with,
            );
            second_order_step(
                tstp,
                gb,
                &polarization_pairs(d),
                &polarization_pairs(d),
                &[],
                vertex.blocks(),
                &mut p,
                &mut w,
                &mut without,
            );
        }
        let exchange = distance(&with, &without);
        eprintln!("exchange term on the random input: {exchange:.3e}");
        assert!(
            exchange > 1e-3,
            "the exchange term is missing: {exchange:.3e}"
        );
        // the pairs of the exchange: every spin-orbital is bonded to its
        // on-site partner and to both spins of the other site, 4 x 3 = 12
        // bonded entries, 12 x 12 pairs
        assert_eq!(exchange_pairs(&vertex).len(), 12 * 12);
    }
}
