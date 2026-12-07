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
use crate::driver::LogEvent;
use crate::greens::KPointIdx;
use crate::run::RunError;
use crate::run::RunReport;
use crate::run::observables::ObservableInput;

use crate::observables::{bond_currents, drift, energy, orbital_density, particle_number};

use crate::run::approximation::ClusterApproximation;
use crate::run::execute::{drive, one_shot};
use crate::run::grid::ClusterGrid;
use crate::run::observables::write_all;
use crate::run::output::{components, prepare_dir, table};

/// The run of the `cluster` table (the Kanamori names with `kanamori`).
pub(super) fn run(
    config: &Config,
    kanamori: bool,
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
    drive(
        &grid.ctx(&config.solver),
        approx.solver(),
        g0.as_mut(),
        &mut g,
        &mut sigma,
        log,
    )?;

    // the series on the library steps 0..=nt
    let gb = g.get(KPointIdx(0), 0);
    let sb = sigma.get(KPointIdx(0), 0);
    let n_m = particle_number(&density_matrix(gb, MATSUBARA));
    let norm = if n_m > 0.0 { n_m } else { 1.0 };
    let mut n = Vec::new();
    let mut etot = Vec::new();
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

    let dir = prepare_dir(&config.output.dir)?;
    let mut files = Vec::new();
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
            sites: cluster.n_sites(),
            orb: cluster.n_orb(),
            lattice: None,
            h_phys: Some(&grid.h_phys),
            phonons: None,
            a_field: &[],
            e_pot: &e_pot,
            uniform_u: &|t| cluster.uniform_hubbard_u(t),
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
