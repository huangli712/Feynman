//
// Project : QuYuan (曲院)
// File    : tests/cluster.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : integration tests of the cluster model with Hartree-Fock
//

//! The acceptance cases of the P2 case table (`docs/acceptance/p2-cases.md`)
//! run through the public API: the cluster model, the Hartree-Fock
//! approximation, the driver and the observables.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use kadanoffbaym::types::{Contour, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::observables::density_matrix;
use kadanoffbaym::types::MATSUBARA;

use feynman::config::typed::{MatsubaraSolver, Solver};
use feynman::driver::SolverContext;
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use feynman::model::{Cluster, Coupling, Drive, DriveShape};
use feynman::sigma::{HartreeFock, SelfEnergy};
use util::ZeroSelfEnergy;

use feynman::driver::solve;
use feynman::observables::{
    double_occupancy, drift, hf_potential_energy, kinetic_energy, particle_number, spin_density,
};
use util::{is_release, max_abs_difference};

/// Real time step of the runs.
const HSTEP: f64 = 0.05;

/// The index of the only k point.
const K: KPointIdx = KPointIdx(0);

/// Numerical parameters of a run.
struct Grid {
    /// Real-time steps.
    nt: i64,

    /// Matsubara intervals.
    ntau: i64,

    /// Inverse temperature; the reference values of the case table use 5.
    beta: f64,
}

/// A run: the grid, the Hamiltonians (`h` as the solvers receive it,
/// `h_phys` without the chemical-potential shift), the integrator and the
/// solver settings.
struct Run {
    /// The contour.
    contour: Contour,

    /// `h(t)` for the solvers, with the `-(mu(t) - mu0)` shift.
    h: HamiltonianSet,

    /// The physical `h(t)`, for the kinetic energy.
    h_phys: TimeFunction,

    /// The integrator of the solver order.
    integ: Integrator,

    /// The solver settings.
    solver: Solver,

    /// The fixed chemical potential `mu0`.
    mu: f64,
}

impl Run {
    /// A run on a refined grid: the same `tmax` as `new` with the step
    /// `hstep` (a divisor of `HSTEP`), the Matsubara grid of the profile.
    fn refined(cluster: &Cluster, order: i64, mix: f64, hstep: f64) -> Run {
        let Grid { ntau, beta, .. } = grid();
        let nt = (grid().nt as f64 * HSTEP / hstep) as i64;
        Run::with_grid(cluster, order, mix, nt, ntau, beta, hstep)
    }

    /// A run of the solver order `order` for `cluster`; the Matsubara
    /// loop mixes with `mix`.
    fn new(cluster: &Cluster, order: i64, mix: f64) -> Run {
        let Grid { nt, ntau, beta } = grid();
        Run::with_grid(cluster, order, mix, nt, ntau, beta, HSTEP)
    }

    /// A run on the given grid.
    fn with_grid(
        cluster: &Cluster,
        order: i64,
        mix: f64,
        nt: i64,
        ntau: i64,
        beta: f64,
        hstep: f64,
    ) -> Run {
        let tmax = nt as f64 * hstep;
        let contour = Contour::new(nt, ntau, 4, 4, tmax, beta);
        let layout = SpinLayout::Dense {
            n_orb: cluster.n_site_orbitals(),
        };
        let mu = cluster.mu(-1.0);
        let h = HamiltonianSet::from_fn(&contour, layout, 1, |c, _, _| cluster.hamiltonian(c, mu));
        let h_phys = cluster.one_particle(&contour);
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
            start_tol: 1e-13,
            start_max_iter: 200,
            // the corrector of a long run stalls at the round-off of the
            // step, about 1e-13 on the finest refined grid
            step_tol: 1e-12,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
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
    fn ctx(&self) -> SolverContext<'_> {
        SolverContext {
            contour: &self.contour,
            mu: self.mu,
            h: &self.h,
            integ: &self.integ,
            solver: &self.solver,
        }
    }

    /// Zero Green's functions on the block.
    fn greens(&self) -> GreenSet {
        GreenSet::zeros(
            &self.contour,
            SpinLayout::Dense {
                n_orb: self.h.block_size() / 2,
            },
            1,
        )
    }

    /// Solves `cluster` with Hartree-Fock; returns `G` and the
    /// approximation, which holds the blocks of `Sigma_HF`.
    fn solve_hf(&self, cluster: &Cluster) -> (GreenSet, HartreeFock) {
        let mut g = self.greens();
        let mut hf = HartreeFock::new(cluster, self.contour.nt);
        solve(&mut hf, &self.ctx(), &mut g, &mut |_| {}).unwrap();
        (g, hf)
    }

    /// Solves with another approximation.
    fn solve_with(&self, approx: &mut dyn SelfEnergy) -> GreenSet {
        let mut g = self.greens();
        solve(approx, &self.ctx(), &mut g, &mut |_| {}).unwrap();
        g
    }

    /// The densities `N(t)` and the energies `E_kin`, `E_pot`, `E_tot`
    /// of the library steps `0..=nt`, from `G` and the recorded blocks of
    /// `Sigma_HF`.
    fn series(&self, g: &GreenSet, hf: &HartreeFock) -> Series {
        let gb = g.get(K, 0);
        let nt = self.contour.nt;
        let mut s = Series::new(nt as usize + 1);
        let rho = density_matrix(gb, MATSUBARA);
        s.n_m = particle_number(&rho);
        for tstp in 0..=nt {
            let rho = density_matrix(gb, tstp);
            let ekin = kinetic_energy(self.h_phys.block(tstp), &rho);
            let epot = hf_potential_energy(hf.sigma_at(tstp), &rho);
            s.n[tstp as usize] = particle_number(&rho);
            s.ekin[tstp as usize] = ekin;
            s.epot[tstp as usize] = epot;
            s.etot[tstp as usize] = ekin + epot;
        }
        s
    }

    /// The conservation drifts of a Hartree-Fock run of `cluster`, per
    /// particle: `|dN|/N` from `N^M` over `[0, tmax]` and `|dE|/N` of the
    /// total energy from the first step after the drive at `t_drive`.
    fn conservation(&self, cluster: &Cluster, t_drive: f64) -> (f64, f64) {
        let (g, hf) = self.solve_hf(cluster);
        let s = self.series(&g, &hf);
        let hstep = self.contour.dt();
        (
            drift(&s.n, 0, s.n_m),
            drift(&s.etot, (t_drive / hstep) as usize, s.n_m),
        )
    }
}

/// The observables of one run over time.
struct Series {
    /// `N(t)`.
    n: Vec<f64>,

    /// `E_kin(t)`.
    ekin: Vec<f64>,

    /// `E_pot(t)`.
    epot: Vec<f64>,

    /// `E_tot(t)`.
    etot: Vec<f64>,

    /// `N^M`.
    n_m: f64,
}

impl Series {
    /// Empty series of `len` steps.
    fn new(len: usize) -> Series {
        Series {
            n: vec![0.0; len],
            ekin: vec![0.0; len],
            epot: vec![0.0; len],
            etot: vec![0.0; len],
            n_m: 0.0,
        }
    }
}

/// The grid of the active test profile.
fn grid() -> Grid {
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

/// A Hubbard atom: one site, one orbital, `U`, `mu`.
fn atom(u: Coupling, mu: Coupling) -> Cluster {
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

/// A dimer with hopping `t = 1`, on-site `U` on both sites and the bond
/// `V` between them.
fn dimer(u: Coupling, v: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![(0, 1, v)],
        mu,
    )
    .unwrap()
}

/// The dimer of the conservation cases: `U` quenched from 0 to 2, `V`
/// ramped from 0 to 0.5 on `[0, 0.5]` with the shape `shape`, and `mu`,
/// the constant 1 or a `sin^2` ramp from 1 to 1.4 on `[0, 0.5]`.
fn quench_dimer(shape: DriveShape, mu_ramp: bool) -> Cluster {
    let mu = if mu_ramp {
        Coupling::driven(1.0, 1.4, Drive::ramp(DriveShape::Sin2, 0.0, 0.5))
    } else {
        Coupling::constant(1.0)
    };
    dimer(
        Coupling::driven(0.0, 2.0, Drive::step(0.0)),
        Coupling::driven(0.0, 0.5, Drive::ramp(shape, 0.0, 0.5)),
        mu,
    )
}

/// The Fermi function at `beta = 5`.
fn fermi(x: f64) -> f64 {
    1.0 / (1.0 + (5.0 * x).exp())
}

/// Threshold of the real-time drift of the equilibrium atom (case D),
/// per solver order: the truncation error of the static propagation.
fn atom_drift_tol(order: i64) -> f64 {
    if order == 2 { 1e-6 } else { 1e-10 }
}

/// Threshold of the density drifts under the quench of the atom (case
/// D') and of the `mu` drive (case E), per solver order: the step at
/// `t = 0` costs one order, the drifts are `O(h^2)` at order 2 and
/// `O(h^4)` at order 4.
fn quench_drift_tol(order: i64) -> f64 {
    if order == 2 { 2e-3 } else { 5e-6 }
}

/// Threshold of the particle-number drift of the quench (case B), per
/// solver order: the linear ramp of `V` has a kink at the end of the
/// drive, which limits the drift to `O(h^3)` at every order.
fn number_drift_tol(order: i64) -> f64 {
    if order == 2 { 5e-3 } else { 1e-3 }
}

/// Threshold of the energy drift after the drive (case C), per solver
/// order; the kink of the linear ramp limits it to `O(h^3)` as well.
fn energy_drift_tol(order: i64) -> f64 {
    if order == 2 { 2e-2 } else { 4e-3 }
}

/// Case A: with `U = V = 0` Hartree-Fock is the free propagation, the
/// same discrete solution as the vanishing self-energy, for orders 1 to 5.
#[test]
fn free_limit_matches_zero_sigma() {
    let cluster = dimer(
        Coupling::constant(0.0),
        Coupling::constant(0.0),
        Coupling::constant(0.1),
    );
    for order in 1..=5 {
        let run = Run::new(&cluster, order, 1.0);
        let (g, _) = run.solve_hf(&cluster);
        let g0 = run.solve_with(&mut ZeroSelfEnergy);
        let diff = max_abs_difference(g.get(K, 0), g0.get(K, 0));
        assert!(diff <= 1e-12, "order {order}: {diff:.3e}");
    }
}

/// Case D: the Hubbard atom at equilibrium reaches the spin-symmetric
/// Hartree-Fock fixed point `n_sigma = f(U n_sigma - mu)` on the Matsubara
/// axis (ensemble: grand canonical at `mu`; half filling `mu = U/2` gives
/// `d = 1/4`) and keeps it in real time.
#[test]
fn hubbard_atom_hf_analytic() {
    let cases = [
        (0.5, 0.25, 0.5, 0.25),
        (0.5, 0.3, 0.538414859089, 0.289890560487),
        (1.0, 0.0, 0.235501052831, 0.055460745884),
        (0.5, 0.5, 0.686492042856, 0.471271324904),
    ];
    for (u, mu, n_ref, d_ref) in cases {
        let cluster = atom(Coupling::constant(u), Coupling::constant(mu));
        for order in [2, 4] {
            let run = Run::new(&cluster, order, 0.5);
            let (g, _) = run.solve_hf(&cluster);
            let gb = g.get(K, 0);
            let rho = density_matrix(gb, MATSUBARA);
            for a in 0..2 {
                let n = spin_density(&rho, a);
                assert!(
                    (n - n_ref).abs() <= 1e-10,
                    "U {u} mu {mu}: n_{a} = {n:.12} vs {n_ref:.12}"
                );
            }
            let d = double_occupancy(&rho, 0);
            assert!(
                (d - d_ref).abs() <= 1e-10,
                "U {u} mu {mu}: d = {d:.12} vs {d_ref:.12}"
            );
            let mut worst = 0.0f64;
            for tstp in 0..=run.contour.nt {
                let rho = density_matrix(gb, tstp);
                worst = worst.max((spin_density(&rho, 0) - n_ref).abs());
            }
            eprintln!("D U {u} mu {mu} order {order}: real-time drift {worst:.3e}");
            assert!(
                worst <= atom_drift_tol(order),
                "U {u} mu {mu} order {order}: real-time drift {worst:.3e}"
            );
        }
    }
}

/// Case D': a single site keeps its densities under an on-site quench
/// (`N_up` and `N_down` are conserved separately); the reference is the
/// free initial value.
#[test]
fn hubbard_atom_quench_density_constant() {
    let cluster = atom(
        Coupling::driven(0.0, 2.0, Drive::step(0.0)),
        Coupling::constant(0.3),
    );
    let n0 = fermi(-0.3);
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 1.0);
        let (g, _) = run.solve_hf(&cluster);
        let gb = g.get(K, 0);
        let mut worst = 0.0f64;
        let mut worst_d = 0.0f64;
        for tstp in 0..=run.contour.nt {
            let rho = density_matrix(gb, tstp);
            worst = worst.max((spin_density(&rho, 0) - n0).abs());
            worst_d = worst_d.max((double_occupancy(&rho, 0) - n0 * n0).abs());
        }
        let tol = quench_drift_tol(order);
        eprintln!(
            "D' order {order}: density drift {worst:.3e}, double occupancy drift {worst_d:.3e}"
        );
        assert!(
            worst <= tol && worst_d <= tol,
            "order {order}: density drift {worst:.3e}, double occupancy drift {worst_d:.3e}"
        );
    }
}

/// Case E: a `mu(t)` drive is the diagonal shift of `h`; the physics is
/// unchanged by it (`[N, H_phys] = 0`).
#[test]
fn mu_shift_is_diagonal_and_physical() {
    let free = Coupling::constant(0.0);
    // (i) mu(t) ramp under Hartree-Fock
    let cluster = dimer(free, free, Coupling::driven(0.1, 0.4, Drive::step(0.0)));
    // (ii) the same shift moved into the on-site energies, fixed mu,
    // vanishing self-energy: the same discrete equation
    let shifted = Cluster::new(
        2,
        1,
        vec![Coupling::driven(0.0, -0.3, Drive::step(0.0)); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![free; 2],
        vec![],
        Coupling::constant(0.1),
    )
    .unwrap();
    // (iii) no mu drive: the density matrices agree with (i)
    let plain = dimer(free, free, Coupling::constant(0.1));
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 1.0);
        let run2 = Run::new(&shifted, order, 1.0);
        let run3 = Run::new(&plain, order, 1.0);
        let (g1, _) = run.solve_hf(&cluster);
        let g2 = run2.solve_with(&mut ZeroSelfEnergy);
        let diff = max_abs_difference(g1.get(K, 0), g2.get(K, 0));
        assert!(diff <= 1e-12, "order {order}, (i) vs (ii): {diff:.3e}");
        let (g3, _) = run3.solve_hf(&plain);
        let mut worst = 0.0f64;
        for tstp in 0..=run.contour.nt {
            let (a, b) = (
                density_matrix(g1.get(K, 0), tstp),
                density_matrix(g3.get(K, 0), tstp),
            );
            for p in 0..a.raw().len() {
                worst = worst.max((a.raw()[p] - b.raw()[p]).abs());
            }
        }
        eprintln!("E (iii) order {order}: density drift {worst:.3e}");
        assert!(
            worst <= quench_drift_tol(order),
            "order {order}, (i) vs (iii): density drift {worst:.3e}"
        );
    }
}

/// Case G: the spin-resolved densities of the dimer at equilibrium match
/// the independently solved spin-symmetric fixed point.
#[test]
fn spin_resolved_density_reference() {
    let cases = [
        (2.0, 1.0, 0.5, 0.25),
        (1.0, 0.3, 0.492610186731, 0.242664796071),
        (1.0, 0.0, 0.467685210839, 0.218729456438),
        (1.0, 0.5, 0.5, 0.25),
        (2.0, 0.5, 0.471341373986, 0.222162690831),
    ];
    for (u, mu, n_ref, d_ref) in cases {
        let cluster = dimer(
            Coupling::constant(u),
            Coupling::constant(0.0),
            Coupling::constant(mu),
        );
        let run = Run::new(&cluster, 2, 0.5);
        let (g, _) = run.solve_hf(&cluster);
        let rho = density_matrix(g.get(K, 0), MATSUBARA);
        for i in 0..2 {
            for s in 0..2 {
                let n = spin_density(&rho, 2 * i + s);
                assert!(
                    (n - n_ref).abs() <= 1e-10,
                    "U {u} mu {mu}: n_{i}{s} = {n:.12} vs {n_ref:.12}"
                );
            }
            let d = double_occupancy(&rho, i);
            assert!(
                (d - d_ref).abs() <= 1e-10,
                "U {u} mu {mu}: d_{i} = {d:.12} vs {d_ref:.12}"
            );
        }
    }
}

/// Case B: the particle number is conserved under the quench, the linear
/// ramp of `V` and the `mu(t)` drive; the drift is measured from `N^M`
/// over `[0, tmax]`, per particle.
#[test]
fn particle_number_conserved() {
    for mu_ramp in [false, true] {
        let cluster = quench_dimer(DriveShape::Linear, mu_ramp);
        for order in [2, 4] {
            let run = Run::new(&cluster, order, 1.0);
            let (dn, _) = run.conservation(&cluster, 0.5);
            eprintln!("B mu_ramp {mu_ramp} order {order}: |dN|/N = {dn:.3e}");
            assert!(
                dn <= number_drift_tol(order),
                "mu_ramp {mu_ramp} order {order}: |dN|/N = {dn:.3e}"
            );
        }
    }
}

/// Case C: after every drive has ended (`t = 0.5`) the total energy is
/// conserved; the drift is measured from the first step after the drive
/// over `[0.5, tmax]`, per particle.
#[test]
fn energy_conserved_after_drive() {
    for mu_ramp in [false, true] {
        let cluster = quench_dimer(DriveShape::Linear, mu_ramp);
        for order in [2, 4] {
            let run = Run::new(&cluster, order, 1.0);
            let (_, de) = run.conservation(&cluster, 0.5);
            eprintln!("C mu_ramp {mu_ramp} order {order}: |dE|/N = {de:.3e}");
            assert!(
                de <= energy_drift_tol(order),
                "mu_ramp {mu_ramp} order {order}: |dE|/N = {de:.3e}"
            );
        }
    }
}

/// Case B': the conservation drifts are truncation errors: halving the
/// step reduces each of them by at least 6. With the smooth `sin^2` ramp
/// of `V` the drifts converge with the order of the solver (third at
/// order 2, fourth at order 4, the quench at `t = 0` costs the fifth);
/// the kink of the linear ramp at the end of the drive limits every
/// order to the third.
#[test]
fn conservation_drifts_refine() {
    let levels: &[f64] = if is_release() {
        &[0.05, 0.025, 0.0125]
    } else {
        &[0.05, 0.025]
    };
    for shape in [DriveShape::Linear, DriveShape::Sin2] {
        for order in [2, 4] {
            let cluster = quench_dimer(shape, false);
            let (mut last_n, mut last_e) = (f64::INFINITY, f64::INFINITY);
            for &h in levels {
                let run = Run::refined(&cluster, order, 1.0, h);
                let (dn, de) = run.conservation(&cluster, 0.5);
                eprintln!("B' {shape:?} order {order} h {h}: |dN|/N = {dn:.3e}, |dE|/N = {de:.3e}");
                assert!(
                    last_n / dn >= 6.0 && last_e / de >= 6.0,
                    "{shape:?} order {order}, h {h}: |dN|/N {last_n:.3e} -> {dn:.3e}, \
                     |dE|/N {last_e:.3e} -> {de:.3e}"
                );
                (last_n, last_e) = (dn, de);
            }
        }
    }
}
