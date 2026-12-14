//
// Project : QuYuan (曲院)
// File    : src/sigma/kanamori.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Hartree-Fock and second Born approximations of the Kanamori vertex
//

//!
//! The Hartree-Fock and the second Born approximation of a cluster through
//! the antisymmetrized bare vertex of the Kanamori interaction
//! (`docs/theory/kanamori.md`, sections 3 and 4): the instantaneous block
//!
//! ```math
//! \Sigma^{HF}_{p q}(t) = \sum_{r s} \bar v_{p r, q s}(t)\, \rho_{s r}(t)
//! ```
//!
//! added to `h_eff` and recorded for the energy observables, and the
//! second-order self-energy
//!
//! ```math
//! \Sigma^{(2)}_{p q}(1, 2) = \frac{1}{2} \sum_{b c d e f h}
//!     \bar v_{p b, c d}(t_1)\, \bar v_{e f, q h}(t_2)\,
//!     G_{c e}(1, 2)\, G_{d f}(1, 2)\, G_{h b}(2, 1),
//! ```
//!
//! the kernel `sunset_step` over every pair of tuples of the vertex. With
//! one orbital per site the two approximations are `HartreeFock` and
//! `SecondBorn` of the Hubbard cluster; with `J = 0` the density-density
//! `SecondBorn` on a cluster whose `V_ij` bonds carry `U'`.
//!
//! *Remarks* : *Index*
//!
//! The cluster is one dense block with the spin-orbital `(m, sigma)` at
//! `2 m + sigma`, `m` the site-orbital.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::{BareVertex, Cluster};
use crate::sigma::{SelfEnergy, SolveError};

use crate::kernels::{clear_step, sunset_step};
use crate::model::index;

/// The prefactor of the second-order self-energy, eq. (4) of the theory
/// document.
pub(crate) const SECOND_ORDER: f64 = 0.5;

/// The Hartree-Fock approximation of the antisymmetrized bare vertex: the
/// instantaneous block `Sigma^HF` of every Kanamori term.
#[derive(Clone, Debug)]
pub struct KanamoriHartreeFock {
    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara slot
    /// (the initial state); recorded for the energy observables.
    sigma_h: Vec<DenseMat>,

    /// The bare vertex of every step.
    vertex: BareVertex,
}

impl KanamoriHartreeFock {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriHartreeFock {
        assert!(nt >= 1, "KanamoriHartreeFock: at least one real-time step");
        let vertex = BareVertex::new(cluster, nt, hstep);
        KanamoriHartreeFock {
            sigma_h: vec![DenseMat::zeros(vertex.size()); nt as usize + 2],
            vertex,
        }
    }

    /// The block of `Sigma^HF` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())]
    }

    /// Adds `Sigma^HF[rho(tstp)]` to `h_eff[tstp]` for every block,
    /// records the block of the last one and zeroes `sigma`; the Matsubara
    /// slot takes the couplings of the initial state.
    fn write(
        &mut self,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let t_index = index(tstp, self.sigma_h.len());
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            let sh = self.vertex.hartree_fock(tstp, &density_matrix(gb, tstp));
            for (x, y) in hb.block_mut(tstp).iter_mut().zip(sh.raw()) {
                *x += *y;
            }
            last = Some(sh);
            sb.set_zero();
        }
        if let Some(sh) = last {
            self.sigma_h[t_index] = sh;
        }
        Ok(())
    }
}

impl SelfEnergy for KanamoriHartreeFock {
    fn name(&self) -> &'static str {
        "kanamori-hf"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(MATSUBARA, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for tstp in 0..=ctx.order() {
            self.write(tstp, g, sigma, h_eff)?;
        }
        Ok(())
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

/// The second Born approximation of the antisymmetrized bare vertex: the
/// Hartree-Fock block and the second-order self-energy of every Kanamori
/// term.
#[derive(Clone, Debug)]
pub struct KanamoriSecondBorn {
    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara slot
    /// (the initial state); recorded for the energy observables.
    sigma_h: Vec<DenseMat>,

    /// The bare vertex of every step.
    vertex: BareVertex,
}

impl KanamoriSecondBorn {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> KanamoriSecondBorn {
        assert!(nt >= 1, "KanamoriSecondBorn: at least one real-time step");
        let vertex = BareVertex::new(cluster, nt, hstep);
        KanamoriSecondBorn {
            sigma_h: vec![DenseMat::zeros(vertex.size()); nt as usize + 2],
            vertex,
        }
    }

    /// The block of `Sigma^HF` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())]
    }

    /// Writes `Sigma^{(2)}` of the step `tstp` into `sigma` by
    /// `sunset_step` and adds `Sigma^HF` of the step to `h_eff[tstp]`,
    /// for every block; records the Hartree-Fock block of the last one.
    fn write(
        &mut self,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let t_index = index(tstp, self.sigma_h.len());
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            clear_step(tstp, sb);
            sunset_step(
                tstp,
                sb,
                gb,
                self.vertex.tuples(),
                self.vertex.values(),
                Complex::new(SECOND_ORDER, 0.0),
            );
            let sh = self.vertex.hartree_fock(tstp, &density_matrix(gb, tstp));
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

impl SelfEnergy for KanamoriSecondBorn {
    fn name(&self) -> &'static str {
        "kanamori-2b"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(MATSUBARA, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for tstp in 0..=ctx.order() {
            self.write(tstp, g, sigma, h_eff)?;
        }
        Ok(())
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling, Drive};
    use crate::sigma::{GW, HartreeFock, SecondBorn, TMatrixPH, TMatrixPP};

    /// The fixed inputs of the unit tests: a grid with `nt` steps of
    /// `0.1`, `ntau = 8`, the solver order 2 and a zero one-particle
    /// Hamiltonian of one `4 x 4` block.
    struct Fixture {
        contour: Contour,

        integ: Integrator,

        solver: Solver,

        h: HamiltonianSet,
    }

    impl Fixture {
        /// The fixture of `nt` real-time steps.
        fn new(nt: i64) -> Fixture {
            Fixture {
                contour: Contour::new(nt, 8, 4, 4, nt as f64 * 0.1, 5.0),
                integ: Integrator::new(2),
                solver: Solver {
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
                },
                h: HamiltonianSet::from_fn(
                    &Contour::new(nt, 8, 4, 4, nt as f64 * 0.1, 5.0),
                    SpinLayout::Dense { n_orb: 2 },
                    1,
                    |_, _, _| TimeFunction::zeros(nt as usize, 4, 4),
                ),
            }
        }

        /// The solver context of the fixture.
        fn ctx(&self) -> SolverContext<'_> {
            SolverContext {
                contour: &self.contour,
                mu: 0.5,
                h: &self.h,
                integ: &self.integ,
                solver: &self.solver,
            }
        }

        /// A zero self-energy of the one block.
        fn zeros(&self) -> GreenSet {
            GreenSet::zeros(&self.contour, SpinLayout::Dense { n_orb: 2 }, 1)
        }

        /// Runs the entry of the step `tstp` of `approx` on `g` and
        /// returns the self-energy and `h_eff`.
        fn run<A: SelfEnergy>(
            &self,
            approx: &mut A,
            g: &GreenSet,
            tstp: i64,
        ) -> (GreenSet, HamiltonianSet) {
            let mut sigma = self.zeros();
            let mut h_eff = self.h.clone();
            if tstp == MATSUBARA {
                approx
                    .matsubara(&self.ctx(), g, &mut sigma, &mut h_eff)
                    .unwrap();
            } else {
                approx
                    .step(&self.ctx(), tstp, g, &mut sigma, &mut h_eff)
                    .unwrap();
            }
            (sigma, h_eff)
        }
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
        a.mat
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
            .map(|(x, y)| (*x - *y).abs())
            .fold(0.0f64, f64::max)
    }

    /// The free `G` of a random hermitian `4 x 4` Hamiltonian on the grid
    /// of `contour`, as the single block of a `GreenSet` (a physical `G`
    /// carries the adjoint relations between the stored components).
    fn free_green(contour: &Contour, state: &mut u64) -> GreenSet {
        let mut h0 = DenseMat::zeros(4);
        for a in 0..4 {
            for b in a..4 {
                let z = random(state).scale(0.4);
                let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                h0.set(a, b, z);
                h0.set(b, a, z.conj());
            }
        }
        let mut g = ContourGreen::new(contour, Sign::Fermi, Complex::ZERO);
        from_ham(&mut g, 0.5, &h0, 5.0, 0.1);
        let mut set = GreenSet::zeros(contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let dst = set.get_mut(KPointIdx(0), 0);
        dst.mat.raw_mut().clone_from_slice(g.mat.raw());
        dst.ret.raw_mut().clone_from_slice(g.ret.raw());
        dst.lmix.raw_mut().clone_from_slice(g.lmix.raw());
        dst.less.raw_mut().clone_from_slice(g.less.raw());
        set
    }

    /// A dimer with one orbital per site, hopping `t = 1`, the on-site
    /// `U` on both sites and the bond `V` between them.
    fn dimer(u: f64, v: f64) -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(u); 2],
            vec![(0, 1, Coupling::constant(v))],
            Coupling::constant(0.5),
        )
        .unwrap()
    }

    /// One site with two orbitals and the Kanamori couplings `(u, up, j)`
    /// on both orbitals.
    fn kanamori_atom(u: Coupling, up: Coupling, j: Coupling) -> Cluster {
        Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![u; 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap()
        .with_kanamori(vec![j; 2], vec![up; 2])
        .unwrap()
    }

    /// One site with two orbitals, the on-site `u` and the `V_ij` bond
    /// `v` between the two orbitals (the density-density image of a
    /// Kanamori atom at `J = 0`).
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

    /// The largest distance of two `h_eff` sets and of two blocks.
    fn blocks_distance(a: &HamiltonianSet, b: &HamiltonianSet, x: &DenseMat, y: &DenseMat) -> f64 {
        let mut worst = x
            .raw()
            .iter()
            .zip(y.raw())
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0f64, f64::max);
        for (fa, fb) in a.iter().zip(b.iter()) {
            for (p, q) in fa.raw().iter().zip(fb.raw()) {
                worst = worst.max((*p - *q).abs());
            }
        }
        worst
    }

    /// Case U3: with one orbital per site the two approximations are the
    /// Hubbard ones: on the dimer with `U` and a `V_ij` bond the blocks of
    /// `Sigma^HF` and `h_eff` and the second-order self-energy equal those
    /// of `HartreeFock` and `SecondBorn` at the Matsubara slot and at
    /// every step, on a free `G`.
    #[test]
    fn single_orbital_reduces_to_the_hubbard_approximations() {
        let fx = Fixture::new(3);
        let g = free_green(&fx.contour, &mut 5);
        let cluster = dimer(1.3, 0.4);
        let mut hf = HartreeFock::new(&cluster, 3);
        let mut hf_k = KanamoriHartreeFock::new(&cluster, 3, 0.1);
        let mut born = SecondBorn::new(&cluster, 3, 0.1);
        let mut born_k = KanamoriSecondBorn::new(&cluster, 3, 0.1);
        let (mut worst_hf, mut worst_2b) = (0.0f64, 0.0f64);
        for tstp in [MATSUBARA, 0, 1, 2, 3] {
            let (sa, ha) = fx.run(&mut hf, &g, tstp);
            let (sb, hb) = fx.run(&mut hf_k, &g, tstp);
            worst_hf = worst_hf.max(blocks_distance(
                &ha,
                &hb,
                hf.sigma_at(tstp),
                hf_k.sigma_hartree_at(tstp),
            ));
            worst_hf = worst_hf.max(distance(sa.get(KPointIdx(0), 0), sb.get(KPointIdx(0), 0)));
            let (sa, ha) = fx.run(&mut born, &g, tstp);
            let (sb, hb) = fx.run(&mut born_k, &g, tstp);
            worst_2b = worst_2b.max(distance(sa.get(KPointIdx(0), 0), sb.get(KPointIdx(0), 0)));
            worst_hf = worst_hf.max(blocks_distance(
                &ha,
                &hb,
                born.sigma_hartree_at(tstp),
                born_k.sigma_hartree_at(tstp),
            ));
        }
        eprintln!("U3: Hartree-Fock blocks {worst_hf:.3e}, second Born {worst_2b:.3e}");
        assert!(worst_hf <= 1e-13, "Hartree-Fock: {worst_hf:.3e}");
        assert!(worst_2b <= 1e-12, "second Born: {worst_2b:.3e}");
    }

    /// Case U4: with `J = 0` the vertex is the density-density one with
    /// `U'` between the two orbitals: the two approximations equal
    /// `HartreeFock` and `SecondBorn` on the atom whose `V_ij` bond
    /// carries `U'`, on a free `G`.
    #[test]
    fn j_zero_reduces_to_the_density_density_approximations() {
        let fx = Fixture::new(3);
        let g = free_green(&fx.contour, &mut 7);
        let kanamori = kanamori_atom(
            Coupling::constant(1.0),
            Coupling::constant(0.6),
            Coupling::constant(0.0),
        );
        let bonded = bonded_atom(1.0, 0.6);
        let mut hf = HartreeFock::new(&bonded, 3);
        let mut hf_k = KanamoriHartreeFock::new(&kanamori, 3, 0.1);
        let mut born = SecondBorn::new(&bonded, 3, 0.1);
        let mut born_k = KanamoriSecondBorn::new(&kanamori, 3, 0.1);
        let (mut worst_hf, mut worst_2b) = (0.0f64, 0.0f64);
        for tstp in [MATSUBARA, 0, 1, 2, 3] {
            let (sa, ha) = fx.run(&mut hf, &g, tstp);
            let (sb, hb) = fx.run(&mut hf_k, &g, tstp);
            worst_hf = worst_hf.max(blocks_distance(
                &ha,
                &hb,
                hf.sigma_at(tstp),
                hf_k.sigma_hartree_at(tstp),
            ));
            worst_hf = worst_hf.max(distance(sa.get(KPointIdx(0), 0), sb.get(KPointIdx(0), 0)));
            let (sa, ha) = fx.run(&mut born, &g, tstp);
            let (sb, hb) = fx.run(&mut born_k, &g, tstp);
            worst_2b = worst_2b.max(distance(sa.get(KPointIdx(0), 0), sb.get(KPointIdx(0), 0)));
            worst_hf = worst_hf.max(blocks_distance(
                &ha,
                &hb,
                born.sigma_hartree_at(tstp),
                born_k.sigma_hartree_at(tstp),
            ));
        }
        eprintln!("U4: Hartree-Fock blocks {worst_hf:.3e}, second Born {worst_2b:.3e}");
        assert!(worst_hf <= 1e-13, "Hartree-Fock: {worst_hf:.3e}");
        assert!(worst_2b <= 1e-12, "second Born: {worst_2b:.3e}");
    }

    /// Case U5: for a fixed input `G` the second-order self-energy of the
    /// Kanamori atom is homogeneous of degree two in the couplings scaled
    /// together and the Hartree-Fock block is linear; a step drive of all
    /// three couplings from zero at `t = 0` leaves the Matsubara and lmix
    /// components zero and the elements with both ends after the step
    /// nonzero.
    #[test]
    fn weak_coupling_scaling() {
        let fx = Fixture::new(3);
        let mut g = fx.zeros();
        randomize(g.get_mut(KPointIdx(0), 0), &mut 11);
        let scale = |s: f64, tstp: i64| {
            let step = |x: f64| Coupling::driven(0.0, x, Drive::step(0.0));
            let cluster = kanamori_atom(step(2.0 * s), step(1.2 * s), step(0.3 * s));
            let mut approx = KanamoriSecondBorn::new(&cluster, 3, 0.1);
            let (sigma, _) = fx.run(&mut approx, &g, tstp);
            (sigma, approx.sigma_hartree_at(tstp).clone())
        };
        for tstp in [MATSUBARA, 1, 3] {
            let (s1, sh1) = scale(2.0, tstp);
            let (s2, sh2) = scale(1.0, tstp);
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
    }

    /// The spin-flip and the pair-hopping terms are active: with `J`
    /// alone the second-order self-energy of a random input is nonzero.
    #[test]
    fn spin_flip_and_pair_hopping_contribute() {
        let fx = Fixture::new(3);
        let mut g = fx.zeros();
        randomize(g.get_mut(KPointIdx(0), 0), &mut 13);
        let cluster = kanamori_atom(
            Coupling::constant(0.0),
            Coupling::constant(0.0),
            Coupling::constant(0.3),
        );
        let mut approx = KanamoriSecondBorn::new(&cluster, 3, 0.1);
        let (s, _) = fx.run(&mut approx, &g, 2);
        let b = s.get(KPointIdx(0), 0);
        let norm = b
            .ret
            .raw()
            .iter()
            .chain(b.less.raw())
            .chain(b.lmix.raw())
            .map(|z| z.abs())
            .fold(0.0f64, f64::max);
        eprintln!("second Born with J only: {norm:.3e}");
        assert!(norm > 1e-3, "the J terms are missing: {norm:.3e}");
        // and the Hartree-Fock block is linear in the couplings
        let (s, _) = fx.run(&mut approx, &g, MATSUBARA);
        let b = s.get(KPointIdx(0), 0);
        let norm = b.mat.raw().iter().map(|z| z.abs()).fold(0.0f64, f64::max);
        assert!(norm > 1e-3, "the J terms are missing: {norm:.3e}");
    }

    /// Case U6: a cluster with a non-zero `U'` or `J` is rejected by GW,
    /// TPP and TPH of the density-density vertex, whose channels are the
    /// Kanamori ones (`kanamori_ladder.rs`).
    #[test]
    #[should_panic(expected = "Kanamori")]
    fn gw_rejects_a_kanamori_cluster() {
        let cluster = kanamori_atom(
            Coupling::constant(1.0),
            Coupling::constant(0.6),
            Coupling::constant(0.0),
        );
        let _ = GW::new(&cluster, 3, 0.1);
    }

    /// Case U6: TPP rejects a cluster with a non-zero `J`.
    #[test]
    #[should_panic(expected = "Kanamori")]
    fn tpp_rejects_a_kanamori_cluster() {
        let cluster = kanamori_atom(
            Coupling::constant(1.0),
            Coupling::constant(0.0),
            Coupling::constant(0.3),
        );
        let _ = TMatrixPP::new(&cluster, 3, 0.1);
    }

    /// Case U6: TPH rejects a cluster with a non-zero `J`.
    #[test]
    #[should_panic(expected = "Kanamori")]
    fn tph_rejects_a_kanamori_cluster() {
        let cluster = kanamori_atom(
            Coupling::constant(1.0),
            Coupling::constant(0.0),
            Coupling::constant(0.3),
        );
        let _ = TMatrixPH::new(&cluster, 3, 0.1);
    }

    /// Case U6: `HartreeFock` and `SecondBorn`, defined for the
    /// density-density vertex, reject a cluster with a non-zero `U'` or
    /// `J` instead of ignoring the two lists.
    #[test]
    #[should_panic(expected = "Kanamori")]
    fn hartree_fock_rejects_a_kanamori_cluster() {
        let cluster = kanamori_atom(
            Coupling::constant(1.0),
            Coupling::constant(0.6),
            Coupling::constant(0.0),
        );
        let _ = HartreeFock::new(&cluster, 3);
    }

    /// Case U6: `SecondBorn` rejects a cluster with a non-zero `J`.
    #[test]
    #[should_panic(expected = "Kanamori")]
    fn second_born_rejects_a_kanamori_cluster() {
        let cluster = kanamori_atom(
            Coupling::constant(1.0),
            Coupling::constant(0.0),
            Coupling::constant(0.3),
        );
        let _ = SecondBorn::new(&cluster, 3, 0.1);
    }
}
