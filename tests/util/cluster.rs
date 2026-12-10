//
// Project : QuYuan (曲院)
// File    : tests/util/cluster.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run harness of the cluster acceptance cases
//

//! The run harness shared by the cluster acceptance cases: the grid of
//! the active test profile, a run (the contour, the Hamiltonians, the
//! integrator and the solver settings) and the observables of a solved
//! run over time.

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::io::fmt_g17;

use kadanoffbaym::observables::density_matrix;

use feynman::config::{MatsubaraSolver, Solver};
use feynman::driver::SolverContext;
use feynman::ed::{HubbardModel, RealTimeEvolution, ThermalState};
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::SelfEnergy;

use super::input::{HSTEP, is_release};

use feynman::driver::solve_with_sigma;
use feynman::observables::{double_occupancy_total, drift, energy, particle_number};

/// The index of the only k point.
pub const K: KPointIdx = KPointIdx(0);

/// Numerical parameters of a run.
pub struct Grid {
    /// Real-time steps.
    pub nt: i64,

    /// Matsubara intervals.
    pub ntau: i64,

    /// Inverse temperature; the reference values of the case tables use 5.
    pub beta: f64,
}

/// The grid of the active test profile.
pub fn grid() -> Grid {
    if is_release() {
        Grid {
            nt: 40,
            ntau: 64,
            beta: 5.0,
        }
    } else {
        Grid {
            nt: 20,
            ntau: 24,
            beta: 5.0,
        }
    }
}

/// A run: the grid, the Hamiltonians (`h` as the solvers receive it,
/// `h_phys` without the chemical-potential shift), the integrator and the
/// solver settings.
pub struct Run {
    /// The contour.
    pub contour: Contour,

    /// `h(t)` for the solvers, with the `-(mu(t) - mu0)` shift.
    pub h: HamiltonianSet,

    /// The physical `h(t)`, for the kinetic energy.
    pub h_phys: TimeFunction,

    /// The integrator of the solver order.
    pub integ: Integrator,

    /// The solver settings.
    pub solver: Solver,

    /// The fixed chemical potential `mu0`.
    pub mu: f64,
}

impl Run {
    /// A run on a refined grid: the same `tmax` as `new` with the step
    /// `hstep` (a divisor of `HSTEP`), the Matsubara grid of the profile.
    pub fn refined(cluster: &Cluster, order: i64, mix: f64, hstep: f64) -> Run {
        let Grid { ntau, beta, .. } = grid();
        let nt = (grid().nt as f64 * HSTEP / hstep) as i64;
        Run::with_grid(cluster, order, mix, nt, ntau, beta, hstep)
    }

    /// A run of the solver order `order` for `cluster`; the Matsubara
    /// loop mixes with `mix`.
    pub fn new(cluster: &Cluster, order: i64, mix: f64) -> Run {
        let Grid { nt, ntau, beta } = grid();
        Run::with_grid(cluster, order, mix, nt, ntau, beta, HSTEP)
    }

    /// A run on the given grid.
    pub fn with_grid(
        cluster: &Cluster,
        order: i64,
        mix: f64,
        nt: i64,
        ntau: i64,
        beta: f64,
        hstep: f64,
    ) -> Run {
        Run::sized(cluster, order, mix, nt, ntau, beta, hstep, 4)
    }

    /// [`Run::with_grid`] with the dense block of the size of `cluster`,
    /// `2 x sites x orbitals` (the block of `with_grid` has four rows and
    /// columns whatever the cluster).
    pub fn with_block(
        cluster: &Cluster,
        order: i64,
        mix: f64,
        nt: i64,
        ntau: i64,
        beta: f64,
        hstep: f64,
    ) -> Run {
        Run::sized(
            cluster,
            order,
            mix,
            nt,
            ntau,
            beta,
            hstep,
            (2 * cluster.n_site_orbitals()) as i64,
        )
    }

    /// A run on the given grid with the dense block of the size `d`.
    #[allow(clippy::too_many_arguments)]
    fn sized(
        cluster: &Cluster,
        order: i64,
        mix: f64,
        nt: i64,
        ntau: i64,
        beta: f64,
        hstep: f64,
        d: i64,
    ) -> Run {
        let tmax = nt as f64 * hstep;
        let contour = Contour::new(nt, ntau, d, d, tmax, beta);
        let layout = SpinLayout::Dense {
            n_orb: cluster.n_site_orbitals(),
        };
        let mu = cluster.mu(-1.0);
        // the Peierls phase of the cluster, when it carries a pulse
        let a_field = cluster.vector_potential(order, nt, hstep);
        let h = HamiltonianSet::from_fn(&contour, layout, 1, |c, _, _| {
            cluster.hamiltonian_in_field(c, mu, &a_field)
        });
        let h_phys = cluster.one_particle_in_field(&contour, &a_field);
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
            // the corrector of a long run stalls at the round-off of the
            // step, about 1e-13 on the finest refined grid
            step_tol: 1e-12,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
            residual_stride: 1,
            step_anderson: 0,
        };
        Run {
            contour,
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

    /// Zero Green's functions on the block.
    pub fn greens(&self) -> GreenSet {
        GreenSet::zeros(
            &self.contour,
            SpinLayout::Dense {
                n_orb: self.h.block_size() / 2,
            },
            1,
        )
    }

    /// Solves `cluster` with `approx`: `G` and the two-time self-energy
    /// of the last evaluation.
    pub fn solve(&self, approx: &mut dyn SelfEnergy) -> (GreenSet, GreenSet) {
        let mut g = self.greens();
        let mut sigma = self.greens();
        solve_with_sigma(approx, &self.ctx(), &mut g, &mut sigma, &mut |_| {}).unwrap();
        (g, sigma)
    }
}

/// The observables of one run over time.
pub struct Solved {
    /// `N(t)`.
    pub n: Vec<f64>,

    /// `E_kin(t)`.
    pub ekin: Vec<f64>,

    /// `E_pot(t)`: the instantaneous and the two-time self-energy.
    pub epot: Vec<f64>,

    /// `E_tot(t)`.
    pub etot: Vec<f64>,

    /// `N^M`.
    pub n_m: f64,
}

impl Solved {
    /// The series of the library steps `0..=nt` of the run, from `G`,
    /// the two-time self-energy `sigma` and the instantaneous blocks
    /// `sigma_h(tstp)`.
    pub fn new(
        run: &Run,
        g: &GreenSet,
        sigma: &GreenSet,
        sigma_h: &dyn Fn(i64) -> DenseMat,
    ) -> Solved {
        let gb = g.get(K, 0);
        let sb = sigma.get(K, 0);
        let nt = run.contour.nt;
        let (beta, dt) = (run.contour.beta, run.contour.dt());
        let mut s = Solved {
            n: vec![0.0; nt as usize + 1],
            ekin: vec![0.0; nt as usize + 1],
            epot: vec![0.0; nt as usize + 1],
            etot: vec![0.0; nt as usize + 1],
            n_m: 0.0,
        };
        let rho = density_matrix(gb, MATSUBARA);
        s.n_m = particle_number(&rho);
        for tstp in 0..=nt {
            let rho = density_matrix(gb, tstp);
            let (ekin, epot, etot) = energy(
                tstp,
                gb,
                sb,
                &sigma_h(tstp),
                run.h_phys.block(tstp),
                &rho,
                &run.integ,
                beta,
                dt,
            );
            s.n[tstp as usize] = particle_number(&rho);
            s.ekin[tstp as usize] = ekin;
            s.epot[tstp as usize] = epot;
            s.etot[tstp as usize] = etot;
        }
        s
    }

    /// The conservation drifts, per particle: `|dN|/N` from `N^M` over
    /// `[0, tmax]` and `|dE|/N` of the total energy from the first step
    /// after the drive at `t_drive`.
    pub fn conservation(&self, hstep: f64, t_drive: f64) -> (f64, f64) {
        (
            drift(&self.n, 0, self.n_m),
            drift(&self.etot, (t_drive / hstep) as usize, self.n_m),
        )
    }
}

/// The Hubbard dimer: hopping `t = 1`, the on-site `u` on both sites,
/// `mu`, no `V`.
pub fn hubbard_dimer(u: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![],
        mu,
    )
    .unwrap()
}

/// The Hubbard atom: the on-site `u`, `mu`, no hopping.
pub fn hubbard_atom(u: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(
        1,
        1,
        vec![Coupling::constant(0.0)],
        vec![],
        vec![u],
        vec![],
        mu,
    )
    .unwrap()
}

/// The Kanamori atom: one site with two orbitals and the Kanamori
/// couplings `u`, `up`, `j` on both orbitals, no hopping, `mu`.
pub fn kanamori_atom(u: Coupling, up: Coupling, j: Coupling, mu: f64) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![],
        vec![u; 2],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_kanamori(vec![j; 2], vec![up; 2])
    .unwrap()
}

/// The quench of the dimer: `U` from 0 to `u1` at `t = 0`, `mu`.
pub fn quench_dimer(u1: f64, mu: f64) -> Cluster {
    hubbard_dimer(
        Coupling::driven(0.0, u1, Drive::step(0.0)),
        Coupling::constant(mu),
    )
}

/// The quench of the atom: `U` from 0 to `u1` at `t = 0`, `mu`.
pub fn quench_atom(u1: f64, mu: f64) -> Cluster {
    hubbard_atom(
        Coupling::driven(0.0, u1, Drive::step(0.0)),
        Coupling::constant(mu),
    )
}

/// The asymmetric dimer of the common input of P1: hopping `1`, the
/// on-site energies `- 0.4` and `0.6`, `mu = 0.1`, the on-site `u` on both
/// sites, no `V`.
pub fn asymmetric_dimer(u: Coupling) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(-0.4), Coupling::constant(0.6)],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![],
        Coupling::constant(0.1),
    )
    .unwrap()
}

/// The density `n_{i sigma}(t)` of the library steps `0..=nt`.
pub fn site_density(g: &GreenSet, tstp: i64, i: usize, sigma: usize) -> f64 {
    let rho = density_matrix(g.get(K, 0), tstp);
    rho.get(2 * i + sigma, 2 * i + sigma).re
}

/// The exact-diagonalization models of a cluster whose couplings are
/// constant before and after a step at `t = 0`: the initial state and the
/// quenched Hamiltonian. One orbital per site, `eps = 0`.
pub fn ed_models(cluster: &Cluster) -> (HubbardModel, HubbardModel) {
    let n = cluster.n_sites();
    let hopping: Vec<(usize, usize, f64)> = (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| (i, j, 1.0)))
        .collect();
    let u0: Vec<f64> = (0..n).map(|i| cluster.u_initial(i)).collect();
    let u1: Vec<f64> = (0..n).map(|i| cluster.u_at(i, 1.0)).collect();
    let mu = cluster.mu(1.0);
    (
        HubbardModel::new(n, vec![0.0; n], hopping.clone(), u0, mu),
        HubbardModel::new(n, vec![0.0; n], hopping, u1, mu),
    )
}

/// The total double occupancy of a run at `tstp`, `E_U / U`, or `None`
/// when `U = 0`.
pub fn total_double_occupancy(cluster: &Cluster, run: &Run, s: &Solved, tstp: i64) -> Option<f64> {
    let t = tstp as f64 * run.contour.dt();
    double_occupancy_total(s.epot[tstp as usize], cluster.uniform_hubbard_u(t)?)
}

/// A solved run of a cluster approximation: `G`, the two-time self-energy
/// and the observables.
pub type SolvedRun = (GreenSet, GreenSet, Solved);

/// A solver of a cluster approximation on a run.
pub type Solve = dyn Fn(&Cluster, &Run) -> SolvedRun;

/// The equilibrium kinetic energy of the half-filled dimer (`mu = U / 2`
/// at every coupling), the sum of the bond-order elements
/// `t (rho_01 + rho_10)` over the spins, at the coupling `u`: the error
/// of the Matsubara density matrix against the exact thermal state.
pub fn dimer_equilibrium_kinetic_error(u: f64, solve: &Solve) -> f64 {
    let cluster = hubbard_dimer(Coupling::constant(u), Coupling::constant(u / 2.0));
    let run = Run::with_grid(&cluster, 4, 0.5, 4, 24, 5.0, HSTEP);
    let (g, _, _) = solve(&cluster, &run);
    let (model, _) = ed_models(&cluster);
    let state = ThermalState::new(&model, 5.0);
    let exact_rho = state.density_matrix(&model);
    let rho = density_matrix(g.get(K, 0), MATSUBARA);
    // (i sigma) is the flat index 2 i + sigma
    let bond_order = |r: &dyn Fn(usize, usize) -> f64| -> f64 {
        (0..2)
            .map(|sigma| r(sigma, 2 + sigma) + r(2 + sigma, sigma))
            .sum()
    };
    let exact = bond_order(&|a, b| exact_rho[4 * a + b]);
    let found = bond_order(&|a, b| rho.get(a, b).re);
    (found - exact).abs()
}

/// The site densities of the asymmetric dimer after the interaction
/// quench `U: 0 -> u` at `t = 0`: the largest error over the sites and
/// the steps against the exact evolution.
pub fn asymmetric_density_error(u: f64, solve: &Solve) -> f64 {
    let cluster = asymmetric_dimer(Coupling::driven(0.0, u, Drive::step(0.0)));
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let (g, _, _) = solve(&cluster, &run);
    let sites = vec![-0.4, 0.6];
    let hopping = vec![(0, 1, 1.0)];
    let model0 = HubbardModel::new(2, sites.clone(), hopping.clone(), vec![0.0; 2], 0.1);
    let model1 = HubbardModel::new(2, sites, hopping, vec![u; 2], 0.1);
    let evolution = RealTimeEvolution::new(&model0, &model1, 5.0);
    (0..=run.contour.nt)
        .map(|tstp| {
            let t = tstp as f64 * HSTEP;
            (0..2)
                .map(|i| {
                    let found: f64 = (0..2).map(|sigma| site_density(&g, tstp, i, sigma)).sum();
                    let exact: f64 = (0..2)
                        .map(|sigma| evolution.density(&model1, i, sigma, t))
                        .sum();
                    (found - exact).abs()
                })
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max)
}

/// The largest error of the total double occupancy of the half-filled
/// dimer after the quench `U: 0 -> u` against the exact evolution. A
/// two-body observable: `d = E_U / U` carries the order of the
/// interaction energy, one power below the one-body observables.
pub fn dimer_double_occupancy_error(u: f64, solve: &Solve) -> f64 {
    let cluster = quench_dimer(u, 1.0);
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let (_, _, s) = solve(&cluster, &run);
    let (model0, model1) = ed_models(&cluster);
    let evolution = RealTimeEvolution::new(&model0, &model1, 5.0);
    (0..=run.contour.nt)
        .filter_map(|tstp| {
            let t = tstp as f64 * HSTEP;
            let exact: f64 = (0..2)
                .map(|i| evolution.double_occupancy(&model1, i, t))
                .sum();
            total_double_occupancy(&cluster, &run, &s, tstp).map(|x| (x - exact).abs())
        })
        .fold(0.0, f64::max)
}

/// The rows of one time step of an approximation-error table: `n_i` per
/// site and the total double occupancy, the approximation against the
/// exact reference.
#[allow(clippy::too_many_arguments)]
pub fn error_rows(
    label: &str,
    cluster: &Cluster,
    run: &Run,
    g: &GreenSet,
    s: &Solved,
    evolution: &RealTimeEvolution,
    model1: &HubbardModel,
    out: &mut String,
) {
    let n = cluster.n_sites();
    for tstp in 0..=run.contour.nt {
        let t = tstp as f64 * run.contour.dt();
        for i in 0..n {
            let approx: f64 = (0..2).map(|sigma| site_density(g, tstp, i, sigma)).sum();
            let reference: f64 = (0..2)
                .map(|sigma| evolution.density(model1, i, sigma, t))
                .sum();
            out.push_str(&format!(
                "{label} {t} n_{i} {} {} {}\n",
                fmt_g17(approx),
                fmt_g17(reference),
                fmt_g17(approx - reference)
            ));
        }
        let approx = total_double_occupancy(cluster, run, s, tstp);
        let reference: f64 = (0..n)
            .map(|i| evolution.double_occupancy(model1, i, t))
            .sum();
        let approx = approx
            .map(fmt_g17)
            .unwrap_or_else(|| "unavailable".to_string());
        let diff = match total_double_occupancy(cluster, run, s, tstp) {
            Some(x) => fmt_g17(x - reference),
            None => "unavailable".to_string(),
        };
        out.push_str(&format!(
            "{label} {t} d_total {approx} {} {diff}\n",
            fmt_g17(reference)
        ));
    }
}
