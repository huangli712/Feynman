//
// Project : QuYuan (曲院)
// File    : src/run/lattice.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run of a lattice in momentum space
//

//! The run of a lattice in momentum space: the Hartree-Fock theory, the
//! second Born approximation, GW, TPP or TPH, with the observables per
//! cell, the occupation of every k point and the total current
//! (`docs/theory/lattice.md`, `kpoint_ladder.md`).

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::MATSUBARA;

use crate::config::Config;
use crate::driver::LogEvent;
use crate::greens::GreenSet;
use crate::model::Lattice;
use crate::run::RunError;
use crate::run::RunReport;
use crate::run::observables::ObservableInput;

use crate::observables::{cell_particle_number, current_peierls, current_plain, drift};
use crate::observables::{occupation, potential_energy, total_kinetic_energy};

use crate::run::approximation::LatticeApproximation;
use crate::run::execute::{drive, one_shot};
use crate::run::grid::LatticeGrid;
use crate::run::observables::write_all;
use crate::run::output::{components, prepare_dir, table};

/// The equilibrium particle number per cell of the Matsubara slot.
fn matsubara_number(lattice: &Lattice, g: &GreenSet) -> f64 {
    cell_particle_number(MATSUBARA, lattice, g)
}

/// The run of the `lattice` table.
pub(super) fn run(config: &Config, log: &mut dyn FnMut(&LogEvent)) -> Result<RunReport, RunError> {
    let spec = config
        .lattice
        .as_ref()
        .ok_or_else(|| RunError::Model("the lattice table is missing".to_string()))?;
    let lattice = spec.lattice().map_err(|e| RunError::Model(e.to_string()))?;
    let grid = LatticeGrid::new(&config.solver, &lattice);
    let (nt, dt) = (config.solver.nt, grid.grid.hstep());
    let (beta, dtau) = (grid.grid.contour.beta, grid.grid.dtau());
    let nk = lattice.nk();
    let spins = 2;
    let mut approx = LatticeApproximation::new(&spec.approximation, &lattice, nt, dt)?;
    let (mut g, mut sigma) = (grid.greens(), grid.greens());
    let mut g0 = one_shot(config).then(|| grid.greens());
    drive(
        &grid.ctx(&config.solver),
        approx.solver(),
        g0.as_mut(),
        &mut g,
        &mut sigma,
        log,
    )?;

    // the series on the library steps 0..=nt
    let n_m = matsubara_number(&lattice, &g);
    let norm = if n_m > 0.0 { n_m } else { 1.0 };
    let mut n = Vec::new();
    let mut etot = Vec::new();
    let mut e_pot = Vec::new();
    let mut density = Vec::new();
    let mut energies = Vec::new();
    let mut currents = Vec::new();
    let mut sigma_h_series = Vec::new();
    for tstp in 0..=nt {
        let number = cell_particle_number(tstp, &lattice, &g);
        let sigma_h: Vec<DenseMat> = (0..nk)
            .flat_map(|k| (0..spins).map(move |spin| (k, spin)))
            .map(|(k, spin)| approx.sigma_at(tstp, k, spin).clone())
            .collect();
        let ekin = total_kinetic_energy(tstp, &lattice, &g, &grid.a_field, dt);
        let epot = potential_energy(
            tstp,
            &lattice,
            &g,
            &sigma,
            &sigma_h,
            &grid.grid.integ,
            beta,
            dt,
        );
        sigma_h_series.push(sigma_h);
        let t = tstp as f64 * dt;
        n.push(number);
        etot.push(ekin + epot);
        e_pot.push(epot);
        let mut row = vec![t];
        row.extend((0..nk).map(|k| {
            (0..spins)
                .map(|spin| occupation(tstp, &g, k, spin))
                .sum::<f64>()
        }));
        row.push(number);
        density.push(row);
        energies.push(vec![t, ekin, epot, ekin + epot]);
        currents.push(vec![
            t,
            current_plain(tstp, &lattice, &g, dt),
            current_peierls(tstp, &lattice, &g, &grid.a_field, dt),
        ]);
    }

    let dir = prepare_dir(&config.output.dir)?;
    let mut files = Vec::new();
    let header: Vec<String> = (0..nk)
        .map(|k| format!("n_k{k}"))
        .chain(std::iter::once("n_cell".to_string()))
        .collect();
    let mut labels: Vec<&str> = std::iter::once("t").collect();
    labels.extend(header.iter().map(String::as_str));
    files.push(table(&dir, "density.txt", &labels, density)?);
    files.push(table(
        &dir,
        "energy.txt",
        &["t", "e_kin", "e_pot", "e_tot"],
        energies,
    )?);
    files.push(table(
        &dir,
        "current.txt",
        &["t", "j_plain", "j_peierls"],
        currents,
    )?);
    let (observable_files, double_occupancy_total_rows) = write_all(
        &dir,
        &config.observables,
        &ObservableInput {
            g: &g,
            sigma: &sigma,
            sigma_h: &sigma_h_series,
            nt,
            dt,
            beta: config.solver.beta,
            order: config.solver.order,
            accuracy: drift(&n, 0, norm),
            sites: 1,
            orb: lattice.n_site_orbitals(),
            lattice: Some(&lattice),
            h_phys: None,
            phonons: None,
            a_field: &grid.a_field,
            e_pot: &e_pot,
            uniform_u: &|t| lattice.uniform_hubbard_u(t),
            phonon_field: &[],
        },
    )?;
    files.extend(observable_files);
    files.extend(components(&dir, &config.output, &g, dt, dtau)?);
    Ok(RunReport {
        files,
        n_matsubara: n_m,
        drift_n: drift(&n, 0, norm),
        drift_e: drift(&etot, 0, norm),
        double_occupancy_total_rows,
    })
}
