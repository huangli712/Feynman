//
// Project : QuYuan (曲院)
// File    : tests/util/lattice.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run harness of the k-space acceptance cases
//

//! The run harness of the momentum-space acceptance cases: a run of a
//! lattice on the grid of the active test profile (the contour, the
//! vector potential, the Hamiltonians of every k point, the integrator
//! and the solver settings), the periodic ring and its real-space
//! cluster, the Fourier transform of the k-space functions of a ring
//! onto the cluster, and the phonon observables of a Migdal run.

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};
use kadanoffbaym::weights::Integrator;

use feynman::config::{MatsubaraSolver, Solver};
use feynman::driver::SolverContext;
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SPIN, SpinLayout};
use feynman::model::{Cluster, Coupling, Holstein, Lattice, Term};
use feynman::sigma::{KPointMigdal, SelfEnergy};

use feynman::driver::solve_with_sigma;
use feynman::greens::cluster_index;
use feynman::observables::{
    cell_particle_number, interaction_energy, mode_energy_driven, momentum_fluctuation,
    phonon_energy, phonon_number, potential_energy, total_kinetic_energy,
};

use crate::util::{Grid, Run};

use crate::util::{HSTEP, grid};

/// The ring of `n` single-orbital sites with one site per cell: the
/// hopping term `R = a` with the amplitude `t`, the on-site `u` and the
/// chemical potential `mu`.
pub fn ring(n: usize, t: f64, u: Coupling, mu: f64) -> Lattice {
    Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        1,
        vec![Coupling::constant(0.0)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(t),
        }],
        vec![u],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The real-space cluster of the ring of `n` sites: the same hopping,
/// on-site interaction and chemical potential; the bonds `(i, i + 1)`
/// and the wrap bond `(0, n - 1)` (`n = 2`: the two directions of the
/// ring join the same pair, the bond carries `2 t`).
pub fn ring_cluster(n: usize, t: f64, u: Coupling, mu: f64) -> Cluster {
    let constant = |x| Coupling::constant(x);
    let mut hopping = Vec::new();
    if n == 2 {
        hopping.push((0, 1, constant(2.0 * t)));
    } else {
        for i in 0..n - 1 {
            hopping.push((i, i + 1, constant(t)));
        }
        hopping.push((0, n - 1, constant(t)));
    }
    Cluster::new(
        n,
        1,
        vec![constant(0.0); n],
        hopping,
        vec![u; n],
        vec![],
        constant(mu),
    )
    .unwrap()
}

/// A run of a lattice: the grid, the vector potential, the Hamiltonians
/// of every k point (`h` as the solvers receive it, `h_phys` without the
/// chemical-potential shift and the field), the integrator and the
/// solver settings.
pub struct LatticeRun {
    /// The contour.
    pub contour: Contour,

    /// The lattice.
    pub lattice: Lattice,

    /// The vector potential `A(t)` on the KB steps (the Matsubara slot
    /// first).
    pub a_field: Vec<f64>,

    /// `h_k(t)` for the solvers, with the `-(mu(t) - mu0)` shift.
    pub h: HamiltonianSet,

    /// The physical one-particle Hamiltonian of every k point and spin
    /// (`k` first), for the kinetic energy and the current.
    pub h_phys: Vec<TimeFunction>,

    /// The integrator of the solver order.
    pub integ: Integrator,

    /// The solver settings.
    pub solver: Solver,

    /// The fixed chemical potential `mu0`.
    pub mu: f64,
}

impl LatticeRun {
    /// A run of the solver order `order` for `lattice` on the grid of
    /// the profile; the Matsubara loop mixes with `mix`.
    pub fn new(lattice: &Lattice, order: i64, mix: f64) -> LatticeRun {
        let Grid { nt, ntau, beta } = grid();
        LatticeRun::with_grid(lattice, order, mix, nt, ntau, beta, HSTEP)
    }

    /// A run on the given grid.
    #[allow(clippy::too_many_arguments)]
    pub fn with_grid(
        lattice: &Lattice,
        order: i64,
        mix: f64,
        nt: i64,
        ntau: i64,
        beta: f64,
        hstep: f64,
    ) -> LatticeRun {
        let tmax = nt as f64 * hstep;
        let contour = Contour::new(nt, ntau, 4, 4, tmax, beta);
        let a_field = lattice.vector_potential(order, nt, hstep);
        let layout = SpinLayout::Diagonal {
            n_orb: lattice.n_site_orbitals(),
        };
        let mu = lattice.mu(-1.0);
        let h = HamiltonianSet::from_fn(&contour, layout, lattice.nk(), |c, k, spin| {
            lattice.hamiltonian(k, spin, c, mu, &a_field)
        });
        let h_phys = (0..lattice.nk())
            .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
            .map(|(k, spin)| lattice.one_particle(KPointIdx(k), spin, &contour))
            .collect();
        let solver = Solver {
            nt,
            ntau,
            tmax,
            beta,
            order,
            threads: 1,
            method: MatsubaraSolver::Fixpoint,
            mats_tol: 1e-13,
            mats_max_iter: 500,
            mix,
            anderson: 5,
            mode: Solver::DEFAULT_MODE,
            base: Solver::DEFAULT_BASE.to_string(),
            start_tol: 1e-13,
            start_max_iter: 200,
            step_tol: 1e-12,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
            residual_stride: 1,
            step_anderson: 0,
        };
        LatticeRun {
            contour,
            lattice: lattice.clone(),
            a_field,
            h,
            h_phys,
            integ: Integrator::new(order),
            solver,
            mu,
        }
    }

    /// The solver context.
    pub fn ctx(&self) -> SolverContext<'_> {
        SolverContext {
            contour: &self.contour,
            mu: self.mu,
            h: &self.h,
            integ: &self.integ,
            solver: &self.solver,
        }
    }

    /// Zero Green's functions, two blocks per k point.
    pub fn greens(&self) -> GreenSet {
        GreenSet::zeros(
            &self.contour,
            SpinLayout::Diagonal {
                n_orb: self.h.block_size(),
            },
            self.lattice.nk(),
        )
    }

    /// Solves the lattice with `approx`: `G` and the two-time
    /// self-energy of the last evaluation.
    pub fn solve(&self, approx: &mut dyn SelfEnergy) -> (GreenSet, GreenSet) {
        let mut g = self.greens();
        let mut sigma = self.greens();
        solve_with_sigma(approx, &self.ctx(), &mut g, &mut sigma, &mut |_| {}).unwrap();
        (g, sigma)
    }

    /// The vector potential at the library step `tstp`.
    pub fn a_at(&self, tstp: i64) -> f64 {
        self.a_field[tstp as usize + 1]
    }

    /// The time of the library step `tstp`.
    pub fn time(&self, tstp: i64) -> f64 {
        tstp as f64 * self.contour.tmax() / self.contour.nt as f64
    }
}

/// The cluster run of the ring on the same grid as `run`.
pub fn cluster_run(run: &LatticeRun, cluster: &Cluster, mix: f64) -> Run {
    Run::with_grid(
        cluster,
        run.solver.order,
        mix,
        run.contour.nt,
        run.contour.ntau,
        run.contour.beta,
        run.contour.tmax() / run.contour.nt as f64,
    )
}

/// The particle number and the energies of a run per cell on the library
/// steps `0..=nt`.
pub struct EnergySeries {
    /// `N(t)`, the cell particle number.
    pub n: Vec<f64>,

    /// `E_kin(t)`.
    pub ekin: Vec<f64>,

    /// `E_pot(t)`, the instantaneous and the two-time self-energy.
    pub epot: Vec<f64>,

    /// `E_tot(t)`.
    pub etot: Vec<f64>,
}

/// The particle number and the energies of a solved run from `G`, the
/// two-time self-energy `sigma` and the instantaneous blocks
/// `sigma_h(tstp, k, spin)`, per cell on the steps `0..=nt`.
pub fn energy_series(
    run: &LatticeRun,
    g: &GreenSet,
    sigma: &GreenSet,
    sigma_h: &dyn Fn(i64, usize, usize) -> DenseMat,
) -> EnergySeries {
    let (nt, nk) = (run.contour.nt, run.lattice.nk());
    let (beta, dt) = (run.contour.beta, run.contour.tmax() / nt as f64);
    let mut s = EnergySeries {
        n: Vec::new(),
        ekin: Vec::new(),
        epot: Vec::new(),
        etot: Vec::new(),
    };
    for tstp in 0..=nt {
        let blocks: Vec<DenseMat> = (0..nk)
            .flat_map(|k| (0..SPIN).map(move |spin| sigma_h(tstp, k, spin)))
            .collect();
        let ekin = total_kinetic_energy(tstp, &run.lattice, g, &run.a_field, dt);
        let epot = potential_energy(tstp, &run.lattice, g, sigma, &blocks, &run.integ, beta, dt);
        s.n.push(cell_particle_number(tstp, &run.lattice, g));
        s.ekin.push(ekin);
        s.epot.push(epot);
        s.etot.push(ekin + epot);
    }
    s
}

/// The real-space functions of a ring of `n` single-site cells from its
/// k-space functions `g` (two scalar blocks per k point):
/// `F_ij = (1 / N) sum_k e^{i k (R_i - R_j)} F_k`, component by
/// component, on a dense block with the spin-orbital index
/// `(site) * 2 + spin`, the layout of a cluster run.
pub fn fourier_to_cluster(run: &LatticeRun, g: &GreenSet) -> ContourGreen {
    let lattice = &run.lattice;
    let n = lattice.nk();
    assert_eq!(
        lattice.n_site_orbitals(),
        1,
        "fourier_to_cluster: single-orbital cells"
    );
    let (nt, ntau) = (run.contour.nt as usize, run.contour.ntau as usize);
    let d = SPIN * n;
    let contour = Contour::new(
        nt as i64,
        ntau as i64,
        d as i64,
        d as i64,
        run.contour.tmax(),
        run.contour.beta,
    );
    let mut out = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
    for k in 0..n {
        let kv = lattice.k_point(KPointIdx(k));
        for i in 0..n {
            for j in 0..n {
                let theta = kv[0] * (i as f64 - j as f64);
                let phase = Complex::new(theta.cos(), theta.sin()).scale(1.0 / n as f64);
                for spin in 0..SPIN {
                    let gb = g.get(KPointIdx(k), spin);
                    let pos = cluster_index(i, 0, 1, spin) * d + cluster_index(j, 0, 1, spin);
                    for m in 0..=ntau {
                        out.mat.block_mut(m)[pos] += phase * gb.mat.block(m)[0];
                    }
                    for tstp in 0..=nt {
                        for m in 0..=tstp {
                            let b = gb.ret.idx(tstp as i64, m as i64);
                            out.ret.block_mut(b)[pos] += phase * gb.ret.block(b)[0];
                            let b = gb.less.idx(m as i64, tstp as i64);
                            out.less.block_mut(b)[pos] += phase * gb.less.block(b)[0];
                        }
                        for m in 0..=ntau {
                            let b = gb.lmix.idx(tstp as i64, m as i64);
                            out.lmix.block_mut(b)[pos] += phase * gb.lmix.block(b)[0];
                        }
                    }
                }
            }
        }
    }
    out
}

/// The two-time self-energy of one evaluation of `approx` on the fixed
/// `g`: the Matsubara entry, the start-up block and every propagation
/// step.
pub fn fixed(ctx: &SolverContext<'_>, approx: &mut dyn SelfEnergy, g: &GreenSet) -> GreenSet {
    let mut sigma = GreenSet::zeros(ctx.contour, g.layout(), g.n_points());
    let mut h_eff = HamiltonianSet::new(ctx.contour, g.layout(), g.n_points(), Complex::ZERO);
    approx.matsubara(ctx, g, &mut sigma, &mut h_eff).unwrap();
    approx.start(ctx, g, &mut sigma, &mut h_eff).unwrap();
    for tstp in ctx.order() + 1..=ctx.contour.nt {
        approx.step(ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
    }
    sigma
}

/// The largest absolute difference of every stored element of two dense
/// functions of the same grid (`mat`, `ret`, `less`, `lmix`).
pub fn dense_difference(a: &ContourGreen, b: &ContourGreen) -> f64 {
    let worst = |x: &[Complex], y: &[Complex]| {
        x.iter()
            .zip(y)
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max)
    };
    assert_eq!(a.mat.raw().len(), b.mat.raw().len());
    worst(a.mat.raw(), b.mat.raw())
        .max(worst(a.ret.raw(), b.ret.raw()))
        .max(worst(a.less.raw(), b.less.raw()))
        .max(worst(a.lmix.raw(), b.lmix.raw()))
}

/// The real-space functions of a lattice of single-orbital sites with a
/// basis from its k-space functions `g` (one `n_basis x n_basis` block
/// per spin): `F_{(R alpha)(R' beta)} = (1 / N) sum_k e^{i k . ((R + tau_alpha) - (R' + tau_beta))} F_k`,
/// component by component, on a dense block with the spin-orbital index
/// `(site) * 2 + spin`, `site = cell * n_basis + alpha`, the cells in the
/// order of the multi-indices of the k points (the layout of a cluster
/// run whose sites are numbered the same way).
pub fn fourier_to_cluster_general(run: &LatticeRun, g: &GreenSet) -> ContourGreen {
    let lattice = &run.lattice;
    assert_eq!(
        lattice.n_orb(),
        1,
        "fourier_to_cluster_general: single-orbital sites"
    );
    let grid = lattice.grid();
    let (nk, nb) = (lattice.nk(), lattice.n_sites());
    let cells: Vec<Vec<f64>> = (0..nk)
        .map(|k| lattice.cartesian(&grid.multi(KPointIdx(k))))
        .collect();
    let (nt, ntau) = (run.contour.nt as usize, run.contour.ntau as usize);
    let d = SPIN * nk * nb;
    let contour = Contour::new(
        nt as i64,
        ntau as i64,
        d as i64,
        d as i64,
        run.contour.tmax(),
        run.contour.beta,
    );
    let mut out = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
    for k in 0..nk {
        let kv = lattice.k_point(KPointIdx(k));
        for (c, rc) in cells.iter().enumerate() {
            for (cp, rcp) in cells.iter().enumerate() {
                for (alpha, tau) in lattice.basis().iter().enumerate() {
                    for (beta, taup) in lattice.basis().iter().enumerate() {
                        let theta: f64 = kv
                            .iter()
                            .zip(rc.iter().zip(tau.iter()))
                            .zip(rcp.iter().zip(taup.iter()))
                            .map(|((ki, (ri, ti)), (rip, tip))| ki * ((ri + ti) - (rip + tip)))
                            .sum();
                        let phase = Complex::new(theta.cos(), theta.sin()).scale(1.0 / nk as f64);
                        for spin in 0..SPIN {
                            let gb = g.get(KPointIdx(k), spin);
                            let pos = cluster_index(c * nb + alpha, 0, 1, spin) * d
                                + cluster_index(cp * nb + beta, 0, 1, spin);
                            for m in 0..=ntau {
                                out.mat.block_mut(m)[pos] +=
                                    phase * gb.mat.block(m)[alpha * nb + beta];
                            }
                            for tstp in 0..=nt {
                                for m in 0..=tstp {
                                    let b = gb.ret.idx(tstp as i64, m as i64);
                                    out.ret.block_mut(b)[pos] +=
                                        phase * gb.ret.block(b)[alpha * nb + beta];
                                    let b = gb.less.idx(m as i64, tstp as i64);
                                    out.less.block_mut(b)[pos] +=
                                        phase * gb.less.block(b)[alpha * nb + beta];
                                }
                                for m in 0..=ntau {
                                    let b = gb.lmix.idx(tstp as i64, m as i64);
                                    out.lmix.block_mut(b)[pos] +=
                                        phase * gb.lmix.block(b)[alpha * nb + beta];
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// The real-space functions of a ring of `n` cells with one site per
/// cell and `n_orb` orbitals from its k-space functions `g` (one
/// `n_orb x n_orb` block per spin): `F^{o o'}_{R R'} = (1 / N) sum_k
/// e^{i k (R - R')} F_k^{o o'}`, component by component, on a dense
/// block with the spin-orbital index `(cell * n_orb + o) * 2 + spin`,
/// the layout of a cluster run of `n` sites with `n_orb` orbitals each
/// (`fourier_to_cluster` is the case of one orbital).
pub fn fourier_to_cluster_orbitals(run: &LatticeRun, g: &GreenSet) -> ContourGreen {
    let lattice = &run.lattice;
    assert_eq!(
        lattice.n_sites(),
        1,
        "fourier_to_cluster_orbitals: one site per cell"
    );
    let (n, n_orb) = (lattice.nk(), lattice.n_orb());
    let (nt, ntau) = (run.contour.nt as usize, run.contour.ntau as usize);
    let d = SPIN * n * n_orb;
    let contour = Contour::new(
        nt as i64,
        ntau as i64,
        d as i64,
        d as i64,
        run.contour.tmax(),
        run.contour.beta,
    );
    let mut out = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
    for k in 0..n {
        let kv = lattice.k_point(KPointIdx(k));
        for i in 0..n {
            for j in 0..n {
                let theta = kv[0] * (i as f64 - j as f64);
                let phase = Complex::new(theta.cos(), theta.sin()).scale(1.0 / n as f64);
                for spin in 0..SPIN {
                    let gb = g.get(KPointIdx(k), spin);
                    for o in 0..n_orb {
                        for p in 0..n_orb {
                            let pos = cluster_index(i, o, n_orb, spin) * d
                                + cluster_index(j, p, n_orb, spin);
                            for m in 0..=ntau {
                                out.mat.block_mut(m)[pos] += phase * gb.mat.block(m)[o * n_orb + p];
                            }
                            for tstp in 0..=nt {
                                for m in 0..=tstp {
                                    let b = gb.ret.idx(tstp as i64, m as i64);
                                    out.ret.block_mut(b)[pos] +=
                                        phase * gb.ret.block(b)[o * n_orb + p];
                                    let b = gb.less.idx(m as i64, tstp as i64);
                                    out.less.block_mut(b)[pos] +=
                                        phase * gb.less.block(b)[o * n_orb + p];
                                }
                                for m in 0..=ntau {
                                    let b = gb.lmix.idx(tstp as i64, m as i64);
                                    out.lmix.block_mut(b)[pos] +=
                                        phase * gb.lmix.block(b)[o * n_orb + p];
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// The real-space functions of a lattice with a basis of `n_basis` sites
/// and `n_orb` orbitals per site from its k-space functions `g` (one
/// `n_so x n_so` block per spin, `n_so = n_basis n_orb`, the site-orbital
/// `alpha n_orb + o`): `F_{(R alpha o)(R' beta o')} = (1 / N) sum_k
/// e^{i k . ((R + tau_alpha) - (R' + tau_beta))} F_k`, component by
/// component, on a dense block with the spin-orbital index of the site
/// `cell * n_basis + alpha` and the orbital `o`, times `SPIN`, plus the
/// spin: the layout of a cluster run of `N n_basis` sites with `n_orb`
/// orbitals each (`fourier_to_cluster_general` is its case of one orbital
/// per site, `fourier_to_cluster_orbitals` its case of one site per cell).
pub fn fourier_to_cluster_basis(run: &LatticeRun, g: &GreenSet) -> ContourGreen {
    let lattice = &run.lattice;
    let grid = lattice.grid();
    let (nk, nb, n_orb) = (lattice.nk(), lattice.n_sites(), lattice.n_orb());
    let n_so = nb * n_orb;
    let cells: Vec<Vec<f64>> = (0..nk)
        .map(|k| lattice.cartesian(&grid.multi(KPointIdx(k))))
        .collect();
    let (nt, ntau) = (run.contour.nt as usize, run.contour.ntau as usize);
    let d = SPIN * nk * n_so;
    let contour = Contour::new(
        nt as i64,
        ntau as i64,
        d as i64,
        d as i64,
        run.contour.tmax(),
        run.contour.beta,
    );
    let mut out = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
    for k in 0..nk {
        let kv = lattice.k_point(KPointIdx(k));
        for (c, rc) in cells.iter().enumerate() {
            for (cp, rcp) in cells.iter().enumerate() {
                for (alpha, tau) in lattice.basis().iter().enumerate() {
                    for (beta, taup) in lattice.basis().iter().enumerate() {
                        let theta: f64 = kv
                            .iter()
                            .zip(rc.iter().zip(tau.iter()))
                            .zip(rcp.iter().zip(taup.iter()))
                            .map(|((ki, (ri, ti)), (rip, tip))| ki * ((ri + ti) - (rip + tip)))
                            .sum();
                        let phase = Complex::new(theta.cos(), theta.sin()).scale(1.0 / nk as f64);
                        for spin in 0..SPIN {
                            let gb = g.get(KPointIdx(k), spin);
                            for o in 0..n_orb {
                                for p in 0..n_orb {
                                    // the flattened element `(alpha o, beta p)` of the block
                                    let flat = (alpha * n_orb + o) * n_so + beta * n_orb + p;
                                    let pos = cluster_index(c * nb + alpha, o, n_orb, spin) * d
                                        + cluster_index(cp * nb + beta, p, n_orb, spin);
                                    for m in 0..=ntau {
                                        out.mat.block_mut(m)[pos] += phase * gb.mat.block(m)[flat];
                                    }
                                    for tstp in 0..=nt {
                                        for m in 0..=tstp {
                                            let b = gb.ret.idx(tstp as i64, m as i64);
                                            out.ret.block_mut(b)[pos] +=
                                                phase * gb.ret.block(b)[flat];
                                            let b = gb.less.idx(m as i64, tstp as i64);
                                            out.less.block_mut(b)[pos] +=
                                                phase * gb.less.block(b)[flat];
                                        }
                                        for m in 0..=ntau {
                                            let b = gb.lmix.idx(tstp as i64, m as i64);
                                            out.lmix.block_mut(b)[pos] +=
                                                phase * gb.lmix.block(b)[flat];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// The Holstein model of `lattice`: the couplings `g_q` and the constant
/// frequencies `Omega_q`, one entry per q point.
pub fn holstein(lattice: &Lattice, g: Vec<Coupling>, omega: Vec<f64>) -> Holstein {
    let omega = omega.into_iter().map(Coupling::constant).collect();
    Holstein::new(lattice.clone(), g, omega).unwrap()
}

/// The scratch of the phonon derivatives: two bosonic `1 x 1` functions
/// of the grid of the run (the block of a phonon mode).
pub fn phonon_scratch(run: &LatticeRun) -> [ContourGreen; 2] {
    let contour = Contour::new(
        run.contour.nt,
        run.contour.ntau,
        1,
        1,
        run.contour.tmax(),
        run.contour.beta,
    );
    [
        ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
    ]
}

/// The observables of a Migdal run per cell on the library steps `0..=nt`.
pub struct PhononSeries {
    /// `N(t)`, the cell particle number.
    pub n: Vec<f64>,

    /// `x(t)`, the displacement.
    pub x: Vec<f64>,

    /// `p(t)`, the momentum of the displacement.
    pub p: Vec<f64>,

    /// `n_ph(t)`, the phonon number.
    pub n_ph: Vec<f64>,

    /// `E_0(t)`, the one-particle energy.
    pub e0: Vec<f64>,

    /// `E_ep(t)`, the electron-phonon interaction energy.
    pub e_ep: Vec<f64>,

    /// `E_ph(t)`, the phonon energy.
    pub e_ph: Vec<f64>,
}

/// The phonon observables of a solved run whose Migdal part is `migdal`
/// (`docs/theory/migdal.md`, section 5), per cell on the steps `0..=nt`.
pub fn phonon_series(run: &LatticeRun, g: &GreenSet, migdal: &KPointMigdal) -> PhononSeries {
    let nt = run.contour.nt;
    let (model, lattice) = (migdal.model(), &run.lattice);
    let (dt, weight) = (run.contour.tmax() / nt as f64, migdal.model().weight());
    let omega: Vec<f64> = (0..model.nq()).map(|q| model.omega_initial(q)).collect();
    let mut s = PhononSeries {
        n: Vec::new(),
        x: Vec::new(),
        p: Vec::new(),
        n_ph: Vec::new(),
        e0: Vec::new(),
        e_ep: Vec::new(),
        e_ph: Vec::new(),
    };
    for tstp in 0..=nt {
        let (x, p) = migdal.displacement_at(tstp);
        let n = cell_particle_number(tstp, lattice, g);
        let x2: Vec<f64> = (0..omega.len())
            .map(|q| migdal.fluctuation_at(tstp, q))
            .collect();
        let t = tstp as f64 * dt;
        s.n.push(n);
        s.x.push(x);
        s.p.push(p);
        s.e0.push(total_kinetic_energy(tstp, lattice, g, &run.a_field, dt));
        s.e_ep.push(interaction_energy(
            model.g_at(0, t),
            x,
            n,
            migdal.interaction_correlation_at(tstp),
        ));
        if model.omega_driven() {
            // a driven frequency: the energy of every mode at the frequency
            // of the step, `n + 1 / 2 = E / Omega (t)`, `x' = Omega_0 p`
            let at: Vec<f64> = (0..model.nq()).map(|q| model.omega_at(q, t)).collect();
            let modes: Vec<f64> = (0..model.nq())
                .map(|q| {
                    mode_energy_driven(
                        x2[q],
                        momentum_fluctuation(tstp, migdal.phonon_at(q), dt),
                        omega[q],
                        at[q],
                    )
                })
                .collect();
            let coherent = mode_energy_driven(x * x, (omega[0] * p).powi(2), omega[0], at[0]);
            s.n_ph.push(
                coherent / at[0] + weight * modes.iter().zip(&at).map(|(e, w)| e / w).sum::<f64>()
                    - 0.5,
            );
            s.e_ph.push(coherent + weight * modes.iter().sum::<f64>());
            continue;
        }
        let p2: Vec<f64> = (0..omega.len())
            .map(|q| momentum_fluctuation(tstp, migdal.phonon_at(q), dt) / (omega[q] * omega[q]))
            .collect();
        // the second moments of the local oscillator
        let (sx2, sp2) = (
            x * x + weight * x2.iter().sum::<f64>(),
            p * p + weight * p2.iter().sum::<f64>(),
        );
        s.n_ph.push(phonon_number(sx2, sp2));
        s.e_ph
            .push(phonon_energy(omega[0], x, p, &omega, weight, &x2, &p2));
    }
    s
}

/// The ring of `n` single-orbital sites with the nearest-neighbour bond
/// `v`: the hopping term `R = a` with the amplitude `t`, the on-site `u`
/// and the chemical potential `mu`; `n >= 3`, so that every unordered
/// pair of neighbours is one instance of the bond term.
pub fn ring_with_bonds(n: usize, t: f64, u: Coupling, v: Coupling, mu: f64) -> Lattice {
    assert!(n >= 3, "ring_with_bonds: at least three sites");
    Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        1,
        vec![Coupling::constant(0.0)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(t),
        }],
        vec![u],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: v,
        }],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The real-space cluster of the ring of `n` sites with the
/// nearest-neighbour bond `v`: the hopping of `ring_cluster` and the
/// bonds `(i, i + 1)` with the wrap bond `(0, n - 1)`.
pub fn ring_bonds_cluster(n: usize, t: f64, u: Coupling, v: Coupling, mu: f64) -> Cluster {
    assert!(n >= 3, "ring_bonds_cluster: at least three sites");
    let constant = |x| Coupling::constant(x);
    let mut hopping = Vec::new();
    let mut bonds = Vec::new();
    for i in 0..n - 1 {
        hopping.push((i, i + 1, constant(t)));
        bonds.push((i, i + 1, v.clone()));
    }
    hopping.push((0, n - 1, constant(t)));
    bonds.push((0, n - 1, v));
    Cluster::new(
        n,
        1,
        vec![constant(0.0); n],
        hopping,
        vec![u; n],
        bonds,
        constant(mu),
    )
    .unwrap()
}

/// The ring of `n` single-orbital sites with two bonds, the
/// nearest-neighbour bond `v` and the next-nearest bond `w`: the hopping
/// term `R = a` with the amplitude `t`, the on-site `u` and the chemical
/// potential `mu`; `n >= 5`, so that the two directions of every bond
/// join two different pairs of cells.
pub fn ring_with_two_bonds(
    n: usize,
    t: f64,
    u: Coupling,
    v: Coupling,
    w: Coupling,
    mu: f64,
) -> Lattice {
    assert!(n >= 5, "ring_with_two_bonds: at least five sites");
    Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        1,
        vec![Coupling::constant(0.0)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(t),
        }],
        vec![u],
        vec![
            Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: v,
            },
            Term {
                a: 0,
                b: 0,
                r: vec![2],
                c: w,
            },
        ],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The real-space cluster of the ring of `n` sites with two bonds: the
/// bonds `(i, i + 1)` of `v` and `(i, i + 2)` of `w`, every unordered
/// pair once (`n >= 5`).
pub fn ring_two_bonds_cluster(
    n: usize,
    t: f64,
    u: Coupling,
    v: Coupling,
    w: Coupling,
    mu: f64,
) -> Cluster {
    assert!(n >= 5, "ring_two_bonds_cluster: at least five sites");
    let constant = |x| Coupling::constant(x);
    let mut hopping = Vec::new();
    let mut bonds = Vec::new();
    for i in 0..n {
        hopping.push((i, (i + 1) % n, constant(t)));
        bonds.push((i, (i + 1) % n, v.clone()));
        bonds.push((i, (i + 2) % n, w.clone()));
    }
    Cluster::new(
        n,
        1,
        vec![constant(0.0); n],
        hopping,
        vec![u; n],
        bonds,
        constant(mu),
    )
    .unwrap()
}

/// `n` cells of two single-orbital sites, the second at the basis
/// position `split`: the intra-cell hopping `-1`, the inter-cell hopping
/// `-0.6` (the term `(1, 0, r = 1)`), `U = 1` and `mu = 1`; with `bonds`
/// the intra-cell bond `(0, 1, 0)` of `0.5` and the inter-cell bond
/// `(0, 1, 1)` of `0.3`. Every lattice bond couples `(R, a)` to
/// `(R + r, b)` and to `(R - r, b)` with its amplitude each; the cluster
/// site is `cell * 2 + site` (`docs/theory/lattice.md`, section 3).
pub fn two_site_cell(n: usize, split: f64, bonds: bool) -> (Lattice, Cluster) {
    assert!(n >= 2, "two_site_cell: at least two cells");
    let c = Coupling::constant;
    let (v1, v2) = (0.5, 0.3);
    let v = if bonds {
        vec![
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: c(v1),
            },
            Term {
                a: 0,
                b: 1,
                r: vec![1],
                c: c(v2),
            },
        ]
    } else {
        Vec::new()
    };
    let lattice = Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0], vec![split]],
        1,
        vec![c(0.0); 2],
        vec![
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: c(-1.0),
            },
            Term {
                a: 1,
                b: 0,
                r: vec![1],
                c: c(-0.6),
            },
        ],
        vec![c(1.0); 2],
        v,
        c(1.0),
    )
    .unwrap();
    let mut hopping = Vec::new();
    let mut cluster_bonds = Vec::new();
    for cell in 0..n {
        let i = 2 * cell;
        hopping.push((i, i + 1, c(-1.0)));
        hopping.push((i + 1, 2 * ((cell + 1) % n), c(-0.6)));
        if bonds {
            // `r = 0`: the two orientations join the same pair
            cluster_bonds.push((i, i + 1, c(2.0 * v1)));
            // `r = 1`: the pairs to the next cell and to the previous one
            let next = 2 * ((cell + 1) % n) + 1;
            let previous = 2 * ((cell + n - 1) % n) + 1;
            if next == previous {
                cluster_bonds.push((i, next, c(2.0 * v2)));
            } else {
                cluster_bonds.push((i, next, c(v2)));
                cluster_bonds.push((i, previous, c(v2)));
            }
        }
    }
    let cluster = Cluster::new(
        2 * n,
        1,
        vec![c(0.0); 2 * n],
        hopping,
        vec![c(1.0); 2 * n],
        cluster_bonds,
        c(1.0),
    )
    .unwrap();
    (lattice, cluster)
}
