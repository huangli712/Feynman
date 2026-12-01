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

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::equilibrium::from_ham;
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
        let h = HamiltonianSet::from_fn(&contour, layout, 1, |c, _, _| {
            cluster.hamiltonian(c, mu)
        });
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

/// The Fermi function at `beta = 5`.
fn fermi(x: f64) -> f64 {
    1.0 / (1.0 + (5.0 * x).exp())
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
            assert!((n - n_ref).abs() <= 1e-10, "U {u} mu {mu}: n_{a} = {n:.12} vs {n_ref:.12}");
        }
        let d = double_occupancy(&rho, 0);
        assert!((d - d_ref).abs() <= 1e-10, "U {u} mu {mu}: d = {d:.12} vs {d_ref:.12}");
        let mut worst = 0.0f64;
        for tstp in 0..=run.contour.nt {
            let rho = density_matrix(gb, tstp);
            worst = worst.max((spin_density(&rho, 0) - n_ref).abs());
        }
        eprintln!("D U {u} mu {mu} order {order}: real-time drift {worst:.3e}");
        assert!(worst <= 1e-2, "U {u} mu {mu} order {order}: real-time drift {worst:.3e}");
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
    eprintln!("D' order {order}: density drift {worst:.3e}, double occupancy drift {worst_d:.3e}");
    assert!(worst <= 1e-2 && worst_d <= 1e-2);
    }
}

/// Case E: a `mu(t)` drive is the diagonal shift of `h`; the physics is
/// unchanged by it (`[N, H_phys] = 0`).
#[test]
fn mu_shift_is_diagonal_and_physical() {
    let mu_ramp = Coupling::driven(0.1, 0.4, Drive::step(0.0));
    let free = Coupling::constant(0.0);
    // (i) mu(t) ramp under Hartree-Fock
    let cluster = dimer(free, free, mu_ramp);
    let run = Run::new(&cluster, 2, 1.0);
    let (g1, _) = run.solve_hf(&cluster);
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
    let run2 = Run::new(&shifted, 2, 1.0);
    let g2 = run2.solve_with(&mut ZeroSelfEnergy);
    let diff = max_abs_difference(g1.get(K, 0), g2.get(K, 0));
    assert!(diff <= 1e-12, "(i) vs (ii): {diff:.3e}");
    // (iii) no mu drive: the density matrices agree with (i)
    let plain = dimer(free, free, Coupling::constant(0.1));
    for order in [2, 4] {
    let run = Run::new(&cluster, order, 1.0);
    let run3 = Run::new(&plain, order, 1.0);
    let (g1, _) = run.solve_hf(&cluster);
    let (g3, _) = run3.solve_hf(&plain);
    let mut worst = 0.0f64;
    for tstp in 0..=run.contour.nt {
        let (a, b) = (density_matrix(g1.get(K, 0), tstp), density_matrix(g3.get(K, 0), tstp));
        for p in 0..a.raw().len() {
            worst = worst.max((a.raw()[p] - b.raw()[p]).abs());
        }
    }
    eprintln!("E (iii) order {order}: density drift {worst:.3e}");
    assert!(worst <= 1e-2, "(i) vs (iii) order {order}: {worst:.3e}");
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
                assert!((n - n_ref).abs() <= 1e-10, "U {u} mu {mu}: n_{i}{s} = {n:.12} vs {n_ref:.12}");
            }
            let d = double_occupancy(&rho, i);
            assert!((d - d_ref).abs() <= 1e-10, "U {u} mu {mu}: d_{i} = {d:.12} vs {d_ref:.12}");
        }
    }
}

/// The dimer of the conservation cases: `U` quenched from 0 to 2, `V`
/// ramped from 0 to 0.5 on `[0, 0.5]`, `mu = 1`, optionally with a
/// `sin^2` ramp of `mu` from 1 to 1.4 on `[0, 0.5]`.
fn conserved_cluster(mu_ramp: bool) -> Cluster {
    let mu = if mu_ramp {
        Coupling::driven(1.0, 1.4, Drive::ramp(DriveShape::Sin2, 0.0, 0.5))
    } else {
        Coupling::constant(1.0)
    };
    dimer(
        Coupling::driven(0.0, 2.0, Drive::step(0.0)),
        Coupling::driven(0.0, 0.5, Drive::ramp(DriveShape::Linear, 0.0, 0.5)),
        mu,
    )
}

/// Case B: the particle number is conserved under the quench, the ramp
/// and the `mu(t)` drive; the drift is measured from `N^M` over
/// `[0, tmax]`, per particle.
#[test]
fn particle_number_conserved() {
    for mu_ramp in [false, true] {
        let cluster = conserved_cluster(mu_ramp);
        for order in [2, 4] {
            let run = Run::new(&cluster, order, 1.0);
            let (g, hf) = run.solve_hf(&cluster);
            let s = run.series(&g, &hf);
            let d = drift(&s.n, 0, s.n_m);
            eprintln!("B mu_ramp {mu_ramp} order {order}: |dN|/N = {d:.3e}");
            assert!(d <= 1e-2, "mu_ramp {mu_ramp} order {order}: |dN|/N = {d:.3e}");
        }
    }
}

/// Case C: after every drive has ended (`t = 0.5`) the total energy is
/// conserved; the drift is measured from the first step after the drive
/// over `[0.5, tmax]`, per particle.
#[test]
fn energy_conserved_after_drive() {
    let base = (0.5 / HSTEP) as usize;
    for mu_ramp in [false, true] {
        let cluster = conserved_cluster(mu_ramp);
        for order in [2, 4] {
            let run = Run::new(&cluster, order, 1.0);
            let (g, hf) = run.solve_hf(&cluster);
            let s = run.series(&g, &hf);
            let d = drift(&s.etot, base, s.n_m);
            eprintln!("C mu_ramp {mu_ramp} order {order}: |dE|/N = {d:.3e}");
            assert!(d <= 1e-2, "mu_ramp {mu_ramp} order {order}: |dE|/N = {d:.3e}");
        }
    }
}

/// TEMP: refinement of the conservation drifts, Linear vs Sin2 ramp.
#[test]
fn temp_refinement() {
    for shape in [DriveShape::Linear, DriveShape::Sin2] {
        for order in [2, 4] {
            for h in [0.05, 0.025, 0.0125] {
                let cluster = dimer(
                    Coupling::driven(0.0, 2.0, Drive::step(0.0)),
                    Coupling::driven(0.0, 0.5, Drive::ramp(shape, 0.0, 0.5)),
                    Coupling::constant(1.0),
                );
                let run = Run::refined(&cluster, order, 1.0, h);
                let (g, hf) = run.solve_hf(&cluster);
                let s = run.series(&g, &hf);
                let base = (0.5 / h) as usize;
                eprintln!(
                    "R {shape:?} order {order} h {h}: |dN|/N = {:.3e}, |dE|/N = {:.3e}",
                    drift(&s.n, 0, s.n_m),
                    drift(&s.etot, base, s.n_m)
                );
            }
        }
    }
}

/// The dimer also runs with the `from_ham` reference when free: the
/// Hartree-Fock run with `U = V = 0` agrees with the library's free
/// propagation of the constant Hamiltonian to the truncation error.
#[test]
fn free_dimer_agrees_with_from_ham() {
    let cluster = dimer(
        Coupling::constant(0.0),
        Coupling::constant(0.0),
        Coupling::constant(0.3),
    );
    let run = Run::new(&cluster, 4, 1.0);
    let (g, _) = run.solve_hf(&cluster);
    let gb = g.get(K, 0);
    let mut h0 = DenseMat::zeros(4);
    let hb = run.h_phys.block(MATSUBARA);
    for (x, y) in h0.raw_mut().iter_mut().zip(hb) {
        *x = *y;
    }
    let mut g0 = ContourGreen::new(&run.contour, Sign::Fermi, Complex::ZERO);
    from_ham(&mut g0, run.mu, &h0, run.contour.beta, HSTEP);
    let diff = max_abs_difference(gb, &g0);
    eprintln!("from_ham agreement: {diff:.3e}");
    assert!(diff <= 1e-5);
}
