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
use crate::driver::{Diagnostics, LogEvent};
use crate::greens::GreenSet;
use crate::model::Lattice;
use crate::run::RunError;
use crate::run::RunReport;
use crate::run::observables::{ObservableInput, asks_total_double_occupancy};

use crate::observables::{
    cell_particle_number, cell_spin, current_peierls, current_plain, drift, drift_from,
};
use crate::observables::{occupation, potential_energy, total_kinetic_energy};

use crate::run::approximation::LatticeApproximation;
use crate::run::execute::{base, drive, one_shot, solve_base};
use crate::run::grid::LatticeGrid;
use crate::run::observables::{write_all, write_probed};
use crate::run::output::{components, failure, prepare_dir, summary, table};
use crate::run::probe;

/// The equilibrium particle number per cell of the Matsubara slot.
fn matsubara_number(lattice: &Lattice, g: &GreenSet) -> f64 {
    cell_particle_number(MATSUBARA, lattice, g)
}

/// The run of the `lattice` table, the memory lines of `summary.txt` at
/// the budget `budget` (in bytes).
pub(super) fn run(
    config: &Config,
    budget: Option<f64>,
    diagnostics: Diagnostics,
    log: &mut dyn FnMut(&LogEvent),
) -> Result<RunReport, RunError> {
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
    // the directory and its first file exist before the solve: a failed
    // solve leaves its diagnostic there
    let dir = prepare_dir(&config.output.dir)?;
    let mut files = vec![summary(&dir, config, budget)?];
    // the base point named by `solver.base`: the self-consistent solution
    // of that approximation into `g0`; its events reach `log` and are not
    // counted in the statistics of the evaluation
    if let Some(name) = base(config)
        && let Some(g0) = g0.as_mut()
    {
        let mut base_approx = LatticeApproximation::new(name, &lattice, nt, dt)?;
        let mut sigma_base = grid.greens();
        if let Err(error) = solve_base(
            &grid.ctx(&config.solver),
            base_approx.solver(),
            g0,
            &mut sigma_base,
            diagnostics,
            log,
        ) {
            failure(&dir, &config.output, g0, &error, dt);
            return Err(error.into());
        }
    }
    // the total double occupancy of a model with bonds needs the
    // interaction energy by channel (`docs/theory/channels.md`, section 5)
    if lattice.has_v() && asks_total_double_occupancy(&config.observables.list) {
        approx.solver().resolve_channels();
    }
    let statistics = match drive(
        &grid.ctx(&config.solver),
        approx.solver(),
        g0.as_mut(),
        base(config).is_some(),
        &mut g,
        &mut sigma,
        diagnostics,
        log,
    ) {
        Ok(statistics) => statistics,
        Err(error) => {
            failure(&dir, &config.output, &g, &error, dt);
            return Err(error.into());
        }
    };

    // the series on the library steps 0..=nt
    let n_m = matsubara_number(&lattice, &g);
    let norm = if n_m > 0.0 { n_m } else { 1.0 };
    let mut n = Vec::new();
    let mut etot = Vec::new();
    let mut sz = Vec::new();
    let mut e_pot = Vec::new();
    let mut density = Vec::new();
    let mut energies = Vec::new();
    let mut currents = Vec::new();
    let mut sigma_h_series = Vec::new();
    for tstp in 0..=nt {
        let number = cell_particle_number(tstp, &lattice, &g);
        sz.push(cell_spin(tstp, &lattice, &g));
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
    let drift_n = drift_from(&n, n_m);
    let (observable_files, double_occupancy_total_rows, fdt_failed, drude_estimates) = write_all(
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
            accuracy: drift_n,
            sites: 1,
            orb: lattice.n_site_orbitals(),
            lattice: Some(&lattice),
            h_phys: None,
            cluster: None,
            phonons: None,
            a_field: &grid.a_field,
            e_pot: &e_pot,
            // with a bond the rows come from the channel of the interaction
            // energy (`docs/theory/channels.md`, section 4)
            uniform_u: &|t| {
                approx
                    .reference()
                    .hubbard_channel()
                    .map_or_else(|| lattice.uniform_hubbard_u(t), |_| lattice.uniform_u(t))
            },
            phonon_field: &[],
            approximation: approx.reference(),
        },
    )?;
    files.extend(observable_files);
    let output = &config.output;
    files.extend(components(
        &dir,
        "g",
        &output.blocks,
        &output.elements,
        &g,
        dt,
        dtau,
    )?);
    files.extend(components(
        &dir,
        "sigma",
        &output.sigma_blocks,
        &output.sigma_elements,
        &sigma,
        dt,
        dtau,
    )?);
    // the conserving optical response: its probe solves come after every
    // other output, with the base point, the self-energy, its series and
    // the approximation of the run released (`docs/theory/optical.md`,
    // section 12.2)
    let mut probe_solves = 0;
    if probe::conserving(&config.observables).is_some() {
        drop(g0);
        drop(sigma);
        drop(approx);
        drop(sigma_h_series);
        let (kernels, solves) = probe::lattice(
            &config.observables,
            &grid,
            &config.solver,
            &g,
            &spec.approximation,
        )?;
        probe_solves = solves;
        // the stationary free reference with decoupled bands takes the
        // analytic kernel and keeps its Drude row
        let certified = lattice.is_stationary_free() && lattice.has_decoupled_bands();
        files.extend(write_probed(
            &dir,
            &config.observables,
            &kernels,
            dt,
            certified,
        )?);
    }
    Ok(RunReport {
        files,
        n_matsubara: n_m,
        n_initial: n[0],
        drift_n,
        drift_e: drift(&etot, 0, norm),
        drift_sz: drift(&sz, 0, norm),
        fdt_failed,
        drude_estimates,
        probe_solves,
        double_occupancy_total_rows,
        statistics: diagnostics.on.then_some(statistics),
    })
}
