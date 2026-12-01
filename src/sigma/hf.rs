//
// Project : QuYuan (曲院)
// File    : src/sigma/hf.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Hartree-Fock approximation of a cluster
//

//! The Hartree-Fock approximation of a real-space cluster
//! (`docs/theory/hf.md`): the self-energy
//!
//! ```math
//! \Sigma^{HF}_{(i \sigma)(j \sigma')} = \delta_{\sigma \sigma'}
//!     \left[
//!         \delta_{i j} \sum_l W_{i l} n_l - W_{i j} \rho_{(i \sigma)(j \sigma)}
//!     \right],
//! ```
//!
//! is instantaneous and is written into `h_eff`; the two-time self-energy
//! handed to the library is zero. The blocks of `Sigma_HF` are recorded
//! for every step, for the energy observables.
//!
//! *Remarks* : *Index*
//!
//! The cluster is one dense block with the spin-orbital `(i, sigma)` at
//! `2 i + sigma`, `i` the site-orbital; `rho_ab = < c^dag_b c_a >` is the
//! library's `density_matrix`.

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::observables::density_matrix;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, SPIN};
use crate::model::Cluster;
use crate::sigma::{SelfEnergy, SolveError};

/// The Hartree-Fock approximation of `cluster`.
#[derive(Clone, Debug)]
pub struct HartreeFock {
    /// The cluster, for its `W(t)`.
    cluster: Cluster,

    /// `Sigma_HF` of the library steps `0..=nt`, then the Matsubara slot.
    sigma: Vec<DenseMat>,
}

impl HartreeFock {
    /// The approximation for `cluster` on a grid with `nt` real-time
    /// steps.
    pub fn new(cluster: &Cluster, nt: i64) -> HartreeFock {
        assert!(nt >= 1, "HartreeFock: at least one real-time step");
        let d = cluster.n_spin_orbitals();
        HartreeFock {
            cluster: cluster.clone(),
            sigma: vec![DenseMat::zeros(d); nt as usize + 2],
        }
    }

    /// The block of `Sigma_HF` built from the density matrix `rho` with
    /// the couplings at time `t`, eq. (HF) of `docs/theory/hf.md`.
    pub fn self_energy(&self, rho: &DenseMat, t: f64) -> DenseMat {
        self.self_energy_with(rho, &self.cluster.interaction(t))
    }

    /// The block of `Sigma_HF` of the initial state, with the couplings
    /// before every drive: the Matsubara slot is built from it.
    fn self_energy_initial(&self, rho: &DenseMat) -> DenseMat {
        self.self_energy_with(rho, &self.cluster.interaction_initial())
    }

    /// The block of `Sigma_HF` built from `rho` and the interaction matrix
    /// `w`.
    fn self_energy_with(&self, rho: &DenseMat, w: &DenseMat) -> DenseMat {
        let n = self.cluster.n_site_orbitals();
        let d = SPIN * n;
        assert!(
            rho.nrows() == d && rho.ncols() == d,
            "HartreeFock::self_energy: rho must be {d} x {d}, got {} x {}",
            rho.nrows(),
            rho.ncols()
        );
        let site_density =
            |l: usize| (rho.get(SPIN * l, SPIN * l) + rho.get(SPIN * l + 1, SPIN * l + 1)).re;
        let mut out = DenseMat::zeros(d);
        for i in 0..n {
            let hartree: f64 = (0..n).map(|l| w.get(i, l).re * site_density(l)).sum();
            for s in 0..SPIN {
                let a = SPIN * i + s;
                out.set(
                    a,
                    a,
                    Complex::new(hartree, 0.0) - w.get(i, i) * rho.get(a, a),
                );
            }
        }
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    for s in 0..SPIN {
                        let (a, b) = (SPIN * i + s, SPIN * j + s);
                        out.set(a, b, -w.get(i, j) * rho.get(a, b));
                    }
                }
            }
        }
        out
    }

    /// The block of `Sigma_HF` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64) -> &DenseMat {
        let idx = if tstp == MATSUBARA {
            self.sigma.len() - 1
        } else {
            assert!(
                (0..self.sigma.len() - 1).contains(&(tstp as usize)),
                "HartreeFock::sigma_at: step {tstp} out of range"
            );
            tstp as usize
        };
        &self.sigma[idx]
    }

    /// Writes `h_eff[tstp] = h[tstp] + Sigma_HF[rho(tstp)]` for the block
    /// of the cluster, records the block and zeroes `sigma`; the Matsubara
    /// slot takes the couplings of the initial state.
    fn write(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        tstp: i64,
    ) -> Result<(), SolveError> {
        let t = tstp as f64 * ctx.hstep();
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            let rho = density_matrix(gb, tstp);
            let s = if tstp == MATSUBARA {
                self.self_energy_initial(&rho)
            } else {
                self.self_energy(&rho, t)
            };
            let blk = hb.block_mut(tstp);
            for (x, y) in blk.iter_mut().zip(s.raw()) {
                *x += *y;
            }
            let idx = if tstp == MATSUBARA {
                self.sigma.len() - 1
            } else {
                tstp as usize
            };
            self.sigma[idx] = s;
            sb.set_zero();
        }
        Ok(())
    }
}

impl SelfEnergy for HartreeFock {
    fn name(&self) -> &'static str {
        "hf"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, g, sigma, h_eff, MATSUBARA)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for n in 0..=ctx.order() {
            self.write(ctx, g, sigma, h_eff, n)?;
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
        self.write(ctx, g, sigma, h_eff, tstp)
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::types::{Contour, Sign};

    use kadanoffbaym::weights::Integrator;

    use crate::config::typed::{MatsubaraSolver, Solver};
    use crate::greens::{KPointIdx, SpinLayout};
    use crate::model::Coupling;

    /// A dimer with `U = 1.3` on both sites and `V = 0.4` between them.
    fn dimer() -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(1.3); 2],
            vec![(0, 1, Coupling::constant(0.4))],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// A Hermitian, spin-block-diagonal `4 x 4` density matrix with
    /// complex off-diagonal elements.
    fn sample_rho() -> DenseMat {
        let mut rho = DenseMat::zeros(4);
        for (a, v) in [0.3, 0.6, 0.5, 0.4].iter().enumerate() {
            rho.set(a, a, Complex::new(*v, 0.0));
        }
        let off = Complex::new(0.1, 0.07);
        rho.set(0, 2, off);
        rho.set(2, 0, off.conj());
        rho.set(1, 3, Complex::new(0.05, -0.02));
        rho.set(3, 1, Complex::new(0.05, 0.02));
        rho
    }

    /// Case K: the Hartree term is `U n_{i, -sigma} + V n_j` on the
    /// diagonal, the Fock term `- V rho_(i sigma)(j sigma)` off it, in
    /// the same index order as `h_eff`; the spin-off-diagonal block is 0.
    #[test]
    fn hartree_and_fock_terms() {
        let hf = HartreeFock::new(&dimer(), 4);
        let rho = sample_rho();
        let s = hf.self_energy(&rho, 0.0);
        let (u, v) = (1.3, 0.4);
        let n = |i: usize| (rho.get(2 * i, 2 * i) + rho.get(2 * i + 1, 2 * i + 1)).re;
        for i in 0..2 {
            for sp in 0..2 {
                let a = 2 * i + sp;
                let want =
                    Complex::new(u, 0.0) * rho.get(a ^ 1, a ^ 1) + Complex::new(v * n(1 - i), 0.0);
                assert!(
                    (s.get(a, a) - want).abs() < 1e-14,
                    "({a},{a}): {} vs {want}",
                    s.get(a, a)
                );
            }
        }
        for sp in 0..2 {
            let (a, b) = (sp, 2 + sp);
            assert!((s.get(a, b) + Complex::new(v, 0.0) * rho.get(a, b)).abs() < 1e-14);
            assert!((s.get(b, a) + Complex::new(v, 0.0) * rho.get(b, a)).abs() < 1e-14);
            assert_eq!(s.get(a, b), s.get(b, a).conj());
        }
        assert_eq!(s.get(0, 1), Complex::ZERO);
        assert_eq!(s.get(2, 3), Complex::ZERO);
        // U only: the Hartree and Fock terms on site combine to U n_-sigma
        let atom = Cluster::new(
            1,
            1,
            vec![Coupling::constant(0.0)],
            vec![],
            vec![Coupling::constant(0.7)],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        let hf = HartreeFock::new(&atom, 4);
        let mut rho2 = DenseMat::zeros(2);
        rho2.set(0, 0, rho.get(0, 0));
        rho2.set(1, 1, rho.get(1, 1));
        let s = hf.self_energy(&rho2, 0.0);
        assert!((s.get(0, 0) - Complex::new(0.7 * 0.6, 0.0)).abs() < 1e-14);
        assert!((s.get(1, 1) - Complex::new(0.7 * 0.3, 0.0)).abs() < 1e-14);
    }

    /// The equation of motion of `rho` under `H_int`, evaluated with
    /// Wick's theorem for the determinant `rho` (three- and four-operator
    /// expectations expanded by hand), equals the commutator
    /// `[rho, Sigma_HF]`: this fixes the orientation and the sign of the Fock
    /// term independently of the derivation.
    #[test]
    fn wick_eom_matches_the_commutator_with_sigma() {
        let hf = HartreeFock::new(&dimer(), 4);
        let rho = sample_rho();
        let s = hf.self_energy(&rho, 0.0);
        let (u, v) = (1.3, 0.4);
        let w = |p: usize, q: usize| if p == q { u } else { v };
        // composite index a = 2 * site + spin; site-orbital of a
        let site = |a: usize| a / 2;
        for i in 0..4 {
            for j in 0..4 {
                // E1(p) = <n_p c^dag_j c_i>, E2(p) = <c^dag_j n_p c_i>, E4(q) = <c^dag_j c_i n_q>
                let e1 = |p: usize| {
                    (0..2)
                        .map(|sp| {
                            let a = 2 * p + sp;
                            rho.get(a, a) * rho.get(i, j)
                                + rho.get(i, a)
                                    * (if a == j { Complex::ONE } else { Complex::ZERO }
                                        - rho.get(a, j))
                        })
                        .sum::<Complex>()
                };
                let e2 = |p: usize| {
                    (0..2)
                        .map(|sp| {
                            let a = 2 * p + sp;
                            rho.get(i, j) * rho.get(a, a) - rho.get(a, j) * rho.get(i, a)
                        })
                        .sum::<Complex>()
                };
                let e4 = |q: usize| {
                    (0..2)
                        .map(|sp| {
                            let a = 2 * q + sp;
                            rho.get(i, j) * rho.get(a, a)
                                + rho.get(a, j)
                                    * (if a == i { Complex::ONE } else { Complex::ZERO }
                                        - rho.get(i, a))
                        })
                        .sum::<Complex>()
                };
                let delta = |p: usize, a: usize| if p == site(a) { 1.0 } else { 0.0 };
                let mut t = Complex::ZERO;
                for p in 0..2 {
                    for q in 0..2 {
                        t += Complex::new(0.5 * w(p, q), 0.0)
                            * (Complex::new(delta(q, j), 0.0) * e1(p)
                                + Complex::new(delta(p, j), 0.0) * e2(q)
                                - Complex::new(delta(q, i), 0.0) * e2(p)
                                - Complex::new(delta(p, i), 0.0) * e4(q));
                    }
                }
                for p in 0..2 {
                    t -= Complex::new(0.5 * u * (delta(p, j) - delta(p, i)), 0.0) * rho.get(i, j);
                }
                let comm = (0..4)
                    .map(|a| rho.get(i, a) * s.get(a, j) - s.get(i, a) * rho.get(a, j))
                    .sum::<Complex>();
                assert!(
                    (t - comm).abs() < 1e-13,
                    "({i},{j}): Wick {t} vs commutator {comm}"
                );
            }
        }
    }

    /// The Matsubara entry writes `h_eff = h + Sigma_HF[rho^M]` into the
    /// Matsubara slot, records the block and zeroes `sigma`.
    #[test]
    fn matsubara_entry_writes_h_eff() {
        let cluster = dimer();
        let contour = Contour::new(4, 8, 4, 4, 0.2, 5.0);
        let layout = SpinLayout::Dense { n_orb: 2 };
        let mut g = GreenSet::zeros(&contour, layout, 1);
        let mut sigma = GreenSet::new(&contour, layout, 1, Sign::Fermi, Complex::ONE);
        let mut h_eff = HamiltonianSet::new(&contour, layout, 1, Complex::ONE);
        let h = HamiltonianSet::new(&contour, layout, 1, Complex::ONE);
        // rho^M = -G^M(beta): set G^M(beta) = -rho
        let rho = sample_rho();
        let gb = g.get_mut(KPointIdx(0), 0);
        for a in 0..4 {
            for b in 0..4 {
                gb.set_mat(8, a, b, -rho.get(a, b));
            }
        }
        let solver = Solver {
            nt: 4,
            ntau: 8,
            tmax: 0.2,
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
        let integ = Integrator::new(2);
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.0,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut hf = HartreeFock::new(&cluster, 4);
        hf.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        let want = hf.self_energy(&rho, 0.0);
        assert_eq!(hf.sigma_at(MATSUBARA).raw(), want.raw());
        let blk = h_eff.get(KPointIdx(0), 0).block(MATSUBARA);
        for a in 0..4 {
            for b in 0..4 {
                assert_eq!(blk[4 * a + b], Complex::ONE + want.get(a, b));
            }
        }
        assert!(
            sigma
                .iter()
                .all(|sb| sb.mat.raw().iter().all(|z| *z == Complex::ZERO))
        );
    }
}
