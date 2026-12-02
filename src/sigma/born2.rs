//
// Project : QuYuan (曲院)
// File    : src/sigma/born2.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second Born approximation of a cluster
//

//!
//! The second Born approximation of a real-space cluster
//! (`docs/theory/born2.md`): the Hartree term of the on-site `U`, written
//! into `h_eff`, and the second-order self-energy
//!
//! ```math
//! \Sigma^{(2)}_{a b}(t, t') = U_i(t) U_j(t')
//!     G_{a b}(t, t') G_{a' b'}(t, t') G_{b' a'}(t', t),
//! ```
//!
//! with `a = (i, sigma)`, `b = (j, sigma)`, `a' = (i, -sigma)` and
//! `b' = (j, -sigma)`: the line `(a, b)` of spin `sigma` and the
//! particle-hole bubble of the opposite spin, written as the two-time
//! self-energy by the self-written kernels of `crate::kernels`: the
//! bubble `P = -i G G` of the opposite spin as the pairwise contraction
//! `bubble1` over the pairs `(a, b; a', b')` written at `(a, b)`, the
//! screened interaction `W = S \odot P` as the pointwise product with the
//! vertex function `S_{a b}(t_1, t_2) = U_i(t_1) U_j(t_2)`, and the
//! self-energy as the pairwise contraction `bubble2` of `G` with `W`.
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
use crate::model::Cluster;
use crate::sigma::{SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::kernels::{bubble1_step, bubble2_step, clear_step, hadamard_step};

/// The second Born approximation of a cluster: the Hartree term and the
/// second-order self-energy of the on-site `U`. The cluster must have no
/// non-local `V_ij` bond (they enter at P7).
#[derive(Clone, Debug)]
pub struct SecondBorn {
    /// `Sigma^H` of the library steps `0..=nt`, then the Matsubara slot
    /// (the initial state); recorded for the energy observables.
    sigma_h: Vec<DenseMat>,

    /// The on-site couplings `U_i(t)` of the library steps `0..=nt`, then
    /// the Matsubara slot (the initial values).
    u: Vec<Vec<f64>>,

    /// The bubble pairs: the output element `(a, b)` and the lines
    /// `(a', b')`, `(b', a')` of the opposite spin.
    bubble_pairs: Vec<Pair>,

    /// The self-energy pairs: the output element `(a, b)` and the line
    /// `(a, b)`.
    sigma_pairs: Vec<Pair>,

    /// The vertex function and the scratch blocks; allocated at the first
    /// entry.
    workspace: Option<Workspace>,
}

impl SecondBorn {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the cluster has a `V_ij` bond.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> SecondBorn {
        assert!(nt >= 1, "SecondBorn: at least one real-time step");
        assert!(
            !cluster.has_v(),
            "SecondBorn: the cluster has a non-local V_ij bond, which the second Born approximation of this stage does not treat"
        );
        let n = cluster.n_site_orbitals();
        let d = cluster.n_spin_orbitals();
        let mut u = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            u.push((0..n).map(|i| cluster.u_at(i, t)).collect());
        }
        u.push((0..n).map(|i| cluster.u_initial(i)).collect());
        SecondBorn {
            sigma_h: vec![DenseMat::zeros(d); nt as usize + 2],
            u,
            bubble_pairs: bubble_pairs(n),
            sigma_pairs: sigma_pairs(n),
            workspace: None,
        }
    }

    /// The block of `Sigma^H` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[Self::index(tstp, self.sigma_h.len())]
    }

    /// The position of the step `tstp` in the per-step records; the last
    /// entry is the Matsubara slot.
    fn index(tstp: i64, len: usize) -> usize {
        if tstp == MATSUBARA {
            len - 1
        } else {
            assert!(
                (0..len - 1).contains(&(tstp as usize)),
                "SecondBorn: step {tstp} out of range"
            );
            tstp as usize
        }
    }

    /// Writes `Sigma^{(2)}` of the step `tstp` into `sigma` and adds
    /// `Sigma^H` of the step to `h_eff[tstp]`, for every block; the
    /// vertex function and the scratch blocks are allocated at the first
    /// entry and reused by every block in turn; records the Hartree block
    /// of the last block.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let t_index = Self::index(tstp, self.sigma_h.len());
        let u = &self.u[Self::index(tstp, self.u.len())];
        let d = self.sigma_h[0].nrows();
        let ws = self
            .workspace
            .get_or_insert_with(|| Workspace::new(ctx, &self.u, d));
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            second_order_step(
                tstp,
                gb,
                &self.bubble_pairs,
                &self.sigma_pairs,
                &ws.vertex,
                &mut ws.polarization,
                &mut ws.screened,
                sb,
            );
            let rho = density_matrix(gb, tstp);
            let sh = hartree(u, &rho);
            for (x, y) in hb.block_mut(tstp).iter_mut().zip(sh.raw()) {
                *x += *y;
            }
            last = Some(sh);
        }
        if let Some(sh) = last {
            self.sigma_h[t_index] = sh;
        }
        Ok(())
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
        self.write(ctx, MATSUBARA, g, sigma, h_eff)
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
        self.write(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

/// The vertex function `S_{a b}(t_1, t_2) = U_i(t_1) U_j(t_2)` and the
/// scratch blocks of the polarization and the screened interaction.
#[derive(Clone, Debug)]
struct Workspace {
    /// The vertex function.
    vertex: ContourGreen,

    /// The scratch block of the polarization.
    polarization: ContourGreen,

    /// The scratch block of the screened interaction.
    screened: ContourGreen,
}

impl Workspace {
    /// The vertex function and the scratch blocks of the block size `d`
    /// on the grid of `contour`.
    fn new(ctx: &SolverContext, u: &[Vec<f64>], d: usize) -> Workspace {
        let c = ctx.contour;
        let block_contour = Contour::new(c.nt, c.ntau, d as i64, d as i64, c.tmax(), c.beta);
        let zeros = || ContourGreen::new(&block_contour, Sign::Bose, Complex::ZERO);
        Workspace {
            vertex: vertex_function(c, u, d / SPIN),
            polarization: zeros(),
            screened: zeros(),
        }
    }
}

/// The bubble pairs of `n` site-orbitals: the output element `(a, b)` of
/// spin `s` and the lines `(a', b')`, `(b', a')` of the opposite spin.
fn bubble_pairs(n: usize) -> Vec<Pair> {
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

/// The self-energy pairs of `n` site-orbitals: the output element
/// `(a, b)` and the line `(a, b)` of the same spin.
fn sigma_pairs(n: usize) -> Vec<Pair> {
    (0..n)
        .flat_map(|i| {
            (0..n).flat_map(move |j| {
                (0..SPIN).map(move |s| Pair {
                    c1: SPIN * i + s,
                    c2: SPIN * j + s,
                    a1: SPIN * i + s,
                    a2: SPIN * j + s,
                    b1: SPIN * i + s,
                    b2: SPIN * j + s,
                })
            })
        })
        .collect()
}

/// The vertex function `S_{a b}(t_1, t_2) = U_i(t_1) U_j(t_2)` on the
/// contour, from the on-site couplings `u` per step (the last entry the
/// initial values, at the Matsubara end of the lmix row).
fn vertex_function(contour: &Contour, u: &[Vec<f64>], n: usize) -> ContourGreen {
    let d = SPIN * n;
    let initial = u.len() - 1;
    // the Matsubara component and the lmix row end at the initial values
    let value =
        |ui: &[f64], uj: &[f64], a: usize, b: usize| Complex::new(ui[a / SPIN] * uj[b / SPIN], 0.0);
    let fill = |blk: &mut [Complex], ui: &[f64], uj: &[f64]| {
        for a in 0..d {
            for b in 0..d {
                blk[a * d + b] = value(ui, uj, a, b);
            }
        }
    };
    // the blocks have the block size, not the sizes of the grid contour
    let block_contour = Contour::new(
        contour.nt,
        contour.ntau,
        d as i64,
        d as i64,
        contour.tmax(),
        contour.beta,
    );
    let mut s = ContourGreen::new(&block_contour, Sign::Bose, Complex::ZERO);
    for m in 0..=contour.ntau {
        fill(s.mat.block_mut(m as usize), &u[initial], &u[initial]);
    }
    for tstp in 0..=contour.nt {
        let ut = &u[tstp as usize];
        for m in 0..=contour.ntau {
            fill(s.lmix.block_mut(s.lmix.idx(tstp, m)), ut, &u[initial]);
        }
        for m in 0..=tstp {
            let um = &u[m as usize];
            fill(s.ret.block_mut(s.ret.idx(tstp, m)), ut, um);
            fill(s.less.block_mut(s.less.idx(m, tstp)), um, ut);
        }
    }
    s
}

/// The Hartree block of the on-site `U`: `U_i n_{i, -sigma}` on the
/// diagonal, from the density matrix `rho`.
pub(crate) fn hartree(u: &[f64], rho: &DenseMat) -> DenseMat {
    let d = rho.nrows();
    let n = d / SPIN;
    let mut out = DenseMat::zeros(d);
    for (i, &ui) in u.iter().enumerate().take(n) {
        for s in 0..SPIN {
            let a = SPIN * i + s;
            let opposite = rho.get(SPIN * i + (1 - s), SPIN * i + (1 - s)).re;
            out.set(a, a, Complex::new(ui * opposite, 0.0));
        }
    }
    out
}

/// Writes `Sigma^{(2)}` of the step `tstp` of `sigma` from `g` by the
/// kernels (`docs/theory/born2.md`, section 3): the bubble
/// `P = -bubble1(G, G)` of the opposite spin over the bubble pairs, the
/// screened interaction `W = S \odot P`, and the self-energy
/// `Sigma = bubble2(G, W)` over the self-energy pairs; the step of every
/// destination is cleared before the accumulation.
#[allow(clippy::too_many_arguments)]
fn second_order_step(
    tstp: i64,
    g: &ContourGreen,
    bubble_pairs: &[Pair],
    sigma_pairs: &[Pair],
    s: &ContourGreen,
    p: &mut ContourGreen,
    w: &mut ContourGreen,
    sigma: &mut ContourGreen,
) {
    clear_step(tstp, p);
    bubble1_step(tstp, p, g, g, g, g, bubble_pairs, Complex::new(-1.0, 0.0));
    clear_step(tstp, w);
    hadamard_step(tstp, w, p, s, Complex::ZERO, Complex::new(1.0, 0.0));
    clear_step(tstp, sigma);
    bubble2_step(tstp, sigma, g, g, w, w, sigma_pairs, Complex::new(1.0, 0.0));
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::TimeFunction;
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::convolution::{bubble1, bubble2};
    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::typed::{MatsubaraSolver, Solver};
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling, Drive};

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
            start_tol: 1e-13,
            start_max_iter: 200,
            step_tol: 1e-13,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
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

    /// The kernel agrees, element by element, with the composition of the
    /// library's bubbles that `chain_2b` uses: the polarization as
    /// `bubble1` of the pair `(a, b)` with the opposite-spin partners,
    /// scaled by `-U_i U_j`, and the self-energy as `bubble2` of `G` with
    /// it, at `MATSUBARA` and at every step, on the free `G` of a random
    /// hermitian Hamiltonian with a constant `U`. The migration to the
    /// self-written kernels (`P4`) keeps this agreement.
    #[test]
    fn kernel_matches_the_library_bubbles() {
        let contour = Contour::new(3, 4, 4, 4, 0.3, 5.0);
        // a physical `G`: the free solution of a random hermitian Hamiltonian
        // (the adjoint relations between the stored blocks are needed, a
        // randomly filled function would not be consistent)
        let mut h0 = DenseMat::zeros(4);
        let mut state = 3u64;
        for a in 0..4 {
            for b in a..4 {
                let z = random(&mut state).scale(0.4);
                let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                h0.set(a, b, z);
                h0.set(b, a, z.conj());
            }
        }
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        from_ham(&mut g, 0.3, &h0, 5.0, 0.1);
        let u = [0.7, -1.3];
        let steps: Vec<Vec<f64>> = (0..5).map(|_| u.to_vec()).collect();
        // the polarization and the screened interaction are bosonic, one
        // object for all pairs: `bubble2` reads the transposed elements of
        // the screened interaction, so every pair is written before any
        // self-energy is formed (the order of `chain_2b`)
        let (mut p, mut w) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let steps_list = [MATSUBARA, 0, 1, 2, 3];
        let pairs = bubble_pairs(2);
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
        let vertex = vertex_function(&contour, &steps, 2);
        let (mut scratch_p, mut scratch_w) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let mut mine = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for &tstp in &[MATSUBARA, 0, 1, 2, 3] {
            second_order_step(
                tstp,
                &g,
                &pairs,
                &sigma_pairs(2),
                &vertex,
                &mut scratch_p,
                &mut scratch_w,
                &mut mine,
            );
        }
        let diff = distance(&mine, &reference);
        eprintln!("second Born kernels against the library bubbles: {diff:.3e}");
        assert!(diff <= 1e-14, "kernel vs library bubbles: {diff:.3e}");
    }

    /// Case W: for a fixed input `G` the second-order self-energy is
    /// homogeneous of degree two in the couplings (`Sigma(U/2) = Sigma(U)/4`)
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
        let scale = |u: f64, tstp: i64| {
            let cluster = dimer(Coupling::driven(0.0, u, Drive::step(0.0)));
            let mut approx = SecondBorn::new(&cluster, 3, 0.1);
            let mut sigma = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
            let mut h_eff = h.clone();
            if tstp == MATSUBARA {
                approx.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
            } else {
                approx.step(&ctx, tstp, &g, &mut sigma, &mut h_eff).unwrap();
            }
            (sigma, h_eff, approx.sigma_hartree_at(tstp).clone())
        };
        for &tstp in &[MATSUBARA, 1, 3] {
            let (s1, h1, sh1) = scale(2.0, tstp);
            let (s2, h2, sh2) = scale(1.0, tstp);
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
            let (x, y) = (h1.get(KPointIdx(0), 0), h2.get(KPointIdx(0), 0));
            for p in 0..4 {
                for q in 0..4 {
                    let hx =
                        x.block(tstp)[p * 4 + q] - h.get(KPointIdx(0), 0).block(tstp)[p * 4 + q];
                    let hy =
                        y.block(tstp)[p * 4 + q] - h.get(KPointIdx(0), 0).block(tstp)[p * 4 + q];
                    assert!((hx - hy.scale(2.0)).abs() <= 1e-14, "h_eff {p}{q}");
                }
            }
        }
        // the step drive at t = 0: the Matsubara and lmix components vanish
        let (s, _, _) = scale(2.0, 2);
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
        let (s0, h0, sh0) = scale(0.0, 2);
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
        assert_eq!(
            h0.get(KPointIdx(0), 0).block(2),
            h.get(KPointIdx(0), 0).block(2)
        );
    }

    /// A cluster with a `V_ij` bond is rejected.
    #[test]
    #[should_panic(expected = "non-local V_ij bond")]
    fn rejects_non_local_bonds() {
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![(0, 1, Coupling::constant(0.5))],
            Coupling::constant(0.0),
        )
        .unwrap();
        let _ = SecondBorn::new(&cluster, 2, 0.1);
    }
}
