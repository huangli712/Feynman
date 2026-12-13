//
// Project : QuYuan (曲院)
// File    : src/run/cluster.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run of a cluster and of a Kanamori cluster
//

//! The run of a cluster and of a Kanamori cluster: the Hartree-Fock
//! theory, the second Born approximation, GW, TPP, TPH, FLEX and TOA
//! (`hf` to `toa`) with the observables per site-orbital and
//! the bond currents (`docs/theory/hf.md`, `born2.md`, `gw.md`,
//! `kpoint_ladder.md`, `kanamori.md`, `kanamori-third-order.md`,
//! `spectrum.md`).

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::observables::density_matrix;
use kadanoffbaym::types::MATSUBARA;

use crate::config::Config;
use crate::driver::{Diagnostics, LogEvent};
use crate::greens::KPointIdx;
use crate::run::RunError;
use crate::run::RunReport;
use crate::run::observables::{ObservableInput, asks_total_double_occupancy};

use crate::observables::{
    bond_currents, drift, drift_from, energy, orbital_density, particle_number, spin_density,
};

use crate::run::approximation::ClusterApproximation;
use crate::run::execute::{base, drive, one_shot, solve_base};
use crate::run::grid::ClusterGrid;
use crate::run::observables::{write_all, write_probed};
use crate::run::output::{components, failure, prepare_dir, summary, table};
use crate::run::probe;

/// The run of the `cluster` table (the Kanamori names with `kanamori`),
/// the memory lines of `summary.txt` at the budget `budget` (in bytes).
pub(super) fn run(
    config: &Config,
    kanamori: bool,
    budget: Option<f64>,
    diagnostics: Diagnostics,
    log: &mut dyn FnMut(&LogEvent),
) -> Result<RunReport, RunError> {
    let spec = config
        .cluster
        .as_ref()
        .ok_or_else(|| RunError::Model("the cluster table is missing".to_string()))?;
    let cluster = spec.cluster().map_err(|e| RunError::Model(e.to_string()))?;
    let grid = ClusterGrid::new(&config.solver, &cluster);
    let (nt, dt) = (config.solver.nt, grid.grid.hstep());
    let (beta, dtau) = (grid.grid.contour.beta, grid.grid.dtau());
    let n_orb = cluster.n_site_orbitals();
    let mut approx = ClusterApproximation::new(kanamori, &spec.approximation, &cluster, nt, dt)?;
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
        let mut base_approx = ClusterApproximation::new(kanamori, name, &cluster, nt, dt)?;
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
    if cluster.has_v() && asks_total_double_occupancy(&config.observables.list) {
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
    let gb = g.get(KPointIdx(0), 0);
    let sb = sigma.get(KPointIdx(0), 0);
    let n_m = particle_number(&density_matrix(gb, MATSUBARA));
    let norm = if n_m > 0.0 { n_m } else { 1.0 };
    let mut n = Vec::new();
    let mut etot = Vec::new();
    let mut sz = Vec::new();
    let mut e_pot = Vec::new();
    let mut density = Vec::new();
    let mut energies = Vec::new();
    let mut currents = Vec::new();
    let mut bonds = None;
    let mut sigma_h_series = Vec::new();
    for tstp in 0..=nt {
        let rho = density_matrix(gb, tstp);
        let sigma_h: DenseMat = approx.sigma_at(tstp).clone();
        let (ekin, epot, e) = energy(
            tstp,
            gb,
            sb,
            &sigma_h,
            grid.h_phys.block(tstp),
            &rho,
            &grid.grid.integ,
            beta,
            dt,
        );
        sigma_h_series.push(vec![sigma_h]);
        let t = tstp as f64 * dt;
        let number = particle_number(&rho);
        // `S^z = (N_up - N_down) / 2` from the spin-orbitals `2 i + s`
        sz.push(
            (0..n_orb)
                .map(|i| spin_density(&rho, 2 * i) - spin_density(&rho, 2 * i + 1))
                .sum::<f64>()
                / 2.0,
        );
        n.push(number);
        etot.push(e);
        e_pot.push(epot);
        let mut row = vec![t];
        row.extend((0..n_orb).map(|i| orbital_density(&rho, i)));
        density.push(row);
        energies.push(vec![t, ekin, epot, e]);
        // the currents of the bonds of the cluster, in the order of the
        // hoppings
        let list = bond_currents(&g, &grid.h_phys, cluster.n_sites(), cluster.n_orb(), tstp);
        if bonds.is_none() && !list.is_empty() {
            bonds = Some(list.iter().map(|(i, j, _)| (*i, *j)).collect::<Vec<_>>());
        }
        if bonds.is_some() {
            let mut row = vec![t];
            row.extend(list.iter().map(|(_, _, j)| *j));
            currents.push(row);
        }
    }

    let header: Vec<String> = std::iter::once("t".to_string())
        .chain((0..n_orb).map(|i| format!("n{i}")))
        .collect();
    let labels: Vec<&str> = header.iter().map(String::as_str).collect();
    files.push(table(&dir, "density.txt", &labels, density)?);
    files.push(table(
        &dir,
        "energy.txt",
        &["t", "e_kin", "e_pot", "e_tot"],
        energies,
    )?);
    if let Some(bonds) = bonds {
        let header: Vec<String> = std::iter::once("t".to_string())
            .chain(bonds.iter().map(|(i, j)| format!("j_{i}_{j}")))
            .collect();
        let labels: Vec<&str> = header.iter().map(String::as_str).collect();
        files.push(table(&dir, "current.txt", &labels, currents)?);
    }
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
            sites: cluster.n_sites(),
            orb: cluster.n_orb(),
            lattice: None,
            h_phys: Some(&grid.h_phys),
            cluster: Some(&cluster),
            phonons: None,
            a_field: &[],
            e_pot: &e_pot,
            // with a bond the rows come from the channel of the interaction
            // energy (`docs/theory/channels.md`, section 4)
            uniform_u: &|t| {
                approx
                    .reference()
                    .hubbard_channel()
                    .map_or_else(|| cluster.uniform_hubbard_u(t), |_| cluster.uniform_u(t))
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
        let (kernels, solves) = probe::cluster(
            &config.observables,
            &grid,
            &config.solver,
            &g,
            &cluster,
            kanamori,
            &spec.approximation,
        )?;
        probe_solves = solves;
        files.extend(write_probed(
            &dir,
            &config.observables,
            &kernels,
            dt,
            false,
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
