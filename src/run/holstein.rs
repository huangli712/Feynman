//
// Project : QuYuan (曲院)
// File    : src/run/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run of a Holstein lattice
//

//! The run of a Holstein lattice with the Migdal self-energy
//! (`[holstein]`) and of a Hubbard-Holstein lattice with the second Born
//! and the Migdal parts (`[hubbard-holstein]`): the phonon observables
//! and the energies per cell (`docs/theory/migdal.md`, section 5).

use kadanoffbaym::types::MATSUBARA;

use crate::config::Config;
use crate::driver::LogEvent;
use crate::greens::GreenSet;
use crate::model::Holstein;
use crate::run::RunError;
use crate::run::RunReport;
use crate::sigma::{KPointHubbardHolstein, KPointMigdal};

use crate::observables::{cell_particle_number, current_peierls, current_plain, drift};
use crate::observables::{interaction_energy, momentum_fluctuation, phonon_energy, phonon_number};
use crate::observables::{potential_energy, total_kinetic_energy};

use crate::run::execute::{drive, one_shot};
use crate::run::grid::LatticeGrid;
use crate::run::output::{components, prepare_dir, table};

/// The phonon observables of a solved Migdal part at the library step
/// `tstp`, per cell: `(n, x, p, n_ph, e_0, e_ep, e_ph)`, the particle
/// number, the displacement and its momentum, the phonon number, the
/// one-particle energy, the electron-phonon interaction energy and the
/// phonon energy.
fn phonons(
    tstp: i64,
    grid: &LatticeGrid,
    model: &Holstein,
    g: &GreenSet,
    migdal: &KPointMigdal,
) -> [f64; 7] {
    let dt = grid.grid.hstep();
    let weight = model.weight();
    let omega: Vec<f64> = (0..model.nq()).map(|q| model.omega(q)).collect();
    let (x, p) = migdal.displacement_at(tstp);
    let n = cell_particle_number(tstp, &grid.lattice, g);
    let x2: Vec<f64> = (0..omega.len())
        .map(|q| migdal.fluctuation_at(tstp, q))
        .collect();
    let p2: Vec<f64> = omega
        .iter()
        .enumerate()
        .map(|(q, w)| momentum_fluctuation(tstp, migdal.phonon_at(q), dt) / (w * w))
        .collect();
    // the second moments of the local oscillator
    let (sx2, sp2) = (
        x * x + weight * x2.iter().sum::<f64>(),
        p * p + weight * p2.iter().sum::<f64>(),
    );
    let t = tstp as f64 * dt;
    [
        n,
        x,
        p,
        phonon_number(sx2, sp2),
        total_kinetic_energy(tstp, &grid.lattice, g, &grid.a_field, dt),
        interaction_energy(
            model.g_at(0, t),
            x,
            n,
            migdal.interaction_correlation_at(tstp),
        ),
        phonon_energy(omega[0], x, p, &omega, weight, &x2, &p2),
    ]
}

/// One step of the series: `(n, x, p, n_ph, e_0, e_u, e_ep, e_ph)` per
/// cell, `e_u` the potential energy of the second Born part (zero for
/// `[holstein]`).
type Step = [f64; 8];

/// The run of the `holstein` table (`migdal`) and of the
/// `hubbard-holstein` table (`2b+migdal` with `hubbard`).
pub(super) fn run(
    config: &Config,
    hubbard: bool,
    log: &mut dyn FnMut(&LogEvent),
) -> Result<RunReport, RunError> {
    let spec = config
        .holstein
        .as_ref()
        .ok_or_else(|| RunError::Model("the holstein table is missing".to_string()))?;
    let model = spec.model().map_err(|e| RunError::Model(e.to_string()))?;
    let grid = LatticeGrid::new(&config.solver, model.lattice());
    let (nt, dt) = (config.solver.nt, grid.grid.hstep());
    let (beta, dtau) = (grid.grid.contour.beta, grid.grid.dtau());
    if nt < 2 {
        return Err(RunError::Model(
            "the phonon observables need at least two time steps (nt >= 2)".to_string(),
        ));
    }
    let (mut g, mut sigma) = (grid.greens(), grid.greens());
    let mut g0 = one_shot(config).then(|| grid.greens());
    let nk = grid.lattice.nk();
    let with_part =
        |s: [f64; 7], e_u: f64| -> Step { [s[0], s[1], s[2], s[3], s[4], e_u, s[5], s[6]] };
    let (n_m, series) = if hubbard {
        // the second Born part and the Migdal part together
        let mut hh = KPointHubbardHolstein::new(&model, nt, dt);
        drive(
            &grid.ctx(&config.solver),
            &mut hh,
            g0.as_mut(),
            &mut g,
            &mut sigma,
            log,
        )?;
        let (born, migdal) = (hh.born(), hh.migdal());
        let n_m = cell_particle_number(MATSUBARA, &grid.lattice, &g);
        let series: Vec<Step> = (0..=nt)
            .map(|tstp| {
                let sigma_h: Vec<_> = (0..nk)
                    .flat_map(|k| (0..2).map(move |spin| (k, spin)))
                    .map(|(k, spin)| born.sigma_at(tstp, k, spin).clone())
                    .collect();
                let e_u = potential_energy(
                    tstp,
                    &grid.lattice,
                    &g,
                    hh.sigma_born(),
                    &sigma_h,
                    &grid.grid.integ,
                    beta,
                    dt,
                );
                with_part(phonons(tstp, &grid, &model, &g, migdal), e_u)
            })
            .collect();
        (n_m, series)
    } else {
        let mut migdal = KPointMigdal::new(&model, nt, dt);
        drive(
            &grid.ctx(&config.solver),
            &mut migdal,
            g0.as_mut(),
            &mut g,
            &mut sigma,
            log,
        )?;
        let n_m = cell_particle_number(MATSUBARA, &grid.lattice, &g);
        let series: Vec<Step> = (0..=nt)
            .map(|tstp| with_part(phonons(tstp, &grid, &model, &g, &migdal), 0.0))
            .collect();
        (n_m, series)
    };

    // the total energy per cell
    let total = |s: &Step| s[4] + s[5] + s[6] + s[7];
    let norm = if n_m > 0.0 { n_m } else { 1.0 };
    let n: Vec<f64> = series.iter().map(|s| s[0]).collect();
    let etot: Vec<f64> = series.iter().map(total).collect();
    let currents: Vec<Vec<f64>> = (0..=nt)
        .map(|tstp| {
            vec![
                tstp as f64 * dt,
                current_plain(tstp, &grid.lattice, &g, dt),
                current_peierls(tstp, &grid.lattice, &g, &grid.a_field, dt),
            ]
        })
        .collect();
    let time = |tstp: usize| tstp as f64 * dt;

    let dir = prepare_dir(&config.output.dir)?;
    let mut files = Vec::new();
    files.push(table(
        &dir,
        "density.txt",
        &["t", "n_cell"],
        series
            .iter()
            .enumerate()
            .map(|(tstp, s)| vec![time(tstp), s[0]])
            .collect(),
    )?);
    files.push(table(
        &dir,
        "phonon.txt",
        &["t", "x", "p", "n_ph"],
        series
            .iter()
            .enumerate()
            .map(|(tstp, s)| vec![time(tstp), s[1], s[2], s[3]])
            .collect(),
    )?);
    // Migdal: (e_0, e_ep, e_ph); Hubbard-Holstein adds the Hubbard part
    let energies: Vec<Vec<f64>> = series
        .iter()
        .enumerate()
        .map(|(tstp, s)| {
            let mut row = vec![time(tstp), s[4]];
            if hubbard {
                row.push(s[5]);
            }
            row.extend([s[6], s[7], total(s)]);
            row
        })
        .collect();
    let energy_header: Vec<&str> = if hubbard {
        vec!["t", "e_0", "e_u", "e_ep", "e_ph", "e_tot"]
    } else {
        vec!["t", "e_0", "e_ep", "e_ph", "e_tot"]
    };
    files.push(table(&dir, "energy.txt", &energy_header, energies)?);
    files.push(table(
        &dir,
        "current.txt",
        &["t", "j_plain", "j_peierls"],
        currents,
    )?);
    files.extend(components(&dir, &config.output, &g, dt, dtau)?);
    Ok(RunReport {
        files,
        n_matsubara: n_m,
        drift_n: drift(&n, 0, norm),
        drift_e: drift(&etot, 0, norm),
    })
}
