//
// Project : QuYuan (曲院)
// File    : src/run/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run of a Holstein lattice
//

//! The run of a Holstein lattice with the Migdal self-energy
//! (`[holstein]`) and of a Hubbard-Holstein lattice with the second Born
//! and the Migdal parts (`[hubbard-holstein]`): the phonon observables
//! and the energies per cell (`docs/theory/migdal.md`, section 5);
//! `density.txt` carries the occupation of every k point and of the
//! cell, as the one of the `lattice` table.
//!
//! The conserving optical response (`response = "conserving"`) is
//! written as for the `lattice` table: its probe solves run after every
//! other output with the approximation of the run released
//! (`docs/theory/optical.md`, section 12.5).

use kadanoffbaym::types::MATSUBARA;
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::observables::correlation_energy;

use crate::config::Config;
use crate::driver::{Diagnostics, LogEvent};
use crate::greens::{GreenSet, KPointIdx};
use crate::model::Holstein;
use crate::run::RunError;
use crate::run::RunReport;
use crate::run::observables::{ObservableInput, asks_total_double_occupancy};
use crate::sigma::{KPointHubbardHolstein, KPointMigdal, SelfEnergy};

use crate::observables::{
    cell_particle_number, cell_spin, current_peierls, current_plain, drift, drift_from, occupation,
};
use crate::observables::{
    interaction_energy, mode_energy_driven, momentum_fluctuation, phonon_energy, phonon_number,
};
use crate::observables::{potential_energy, total_kinetic_energy};

use crate::run::execute::{base, drive, one_shot, solve_base};
use crate::run::grid::LatticeGrid;
use crate::run::observables::{write_all, write_probed};
use crate::run::output::{components, failure, prepare_dir, summary, table};
use crate::run::probe;

use crate::greens::SPIN;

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
    let omega: Vec<f64> = (0..model.nq()).map(|q| model.omega_initial(q)).collect();
    let (x, p) = migdal.displacement_at(tstp);
    let n = cell_particle_number(tstp, &grid.lattice, g);
    let x2: Vec<f64> = (0..omega.len())
        .map(|q| migdal.fluctuation_at(tstp, q))
        .collect();
    if model.omega_driven() {
        // a driven frequency: the energy of every mode at the frequency of
        // the step (`docs/theory/migdal.md`, section 3), `x' = Omega_0 p`
        let at: Vec<f64> = (0..model.nq())
            .map(|q| model.omega_at(q, tstp as f64 * dt))
            .collect();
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
        // the coherent `q = 0` mode: `x' = Omega_0 p`
        let coherent = mode_energy_driven(x * x, (omega[0] * p).powi(2), omega[0], at[0]);
        let (e_ph, n_ph) = (
            coherent + weight * modes.iter().sum::<f64>(),
            coherent / at[0] + weight * modes.iter().zip(&at).map(|(e, w)| e / w).sum::<f64>()
                - 0.5,
        );
        return [
            n,
            x,
            p,
            n_ph,
            total_kinetic_energy(tstp, &grid.lattice, g, &grid.a_field, dt),
            interaction_energy(
                model.g_at(0, tstp as f64 * dt),
                x,
                n,
                migdal.interaction_correlation_at(tstp),
            ),
            e_ph,
        ];
    }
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

/// The approximation of a Holstein run; the Migdal part is kept alive
/// until the phonon observables are written. Both variants are on the
/// heap: the two approximations differ in size. Built anew on the grid
/// of a probe solve by the conserving optical response (`run::probe`).
pub(super) enum Part {
    /// The Migdal self-energy alone (`holstein`).
    Migdal(Box<KPointMigdal>),

    /// The electronic part and the Migdal part (`hubbard-holstein`).
    HubbardHolstein(Box<KPointHubbardHolstein>),
}

impl Part {
    /// The part of the approximation `name` of the table: `migdal` of
    /// `[holstein]`, or a name of `[hubbard-holstein]` (with `hubbard`), an
    /// electronic approximation of the lattice and the Migdal part, with
    /// the cross diagram for a name ending in `+cross`
    /// (`KPointHubbardHolstein::parts`). The configuration layer admits
    /// these names alone, for the approximation of the table and for the
    /// base point of the one-shot mode alike.
    pub(super) fn new(
        hubbard: bool,
        name: &str,
        model: &Holstein,
        nt: i64,
        dt: f64,
    ) -> Result<Part, RunError> {
        let part = match (hubbard, name) {
            (false, "migdal") => Part::Migdal(Box::new(KPointMigdal::new(model, nt, dt))),
            (true, _) => match KPointHubbardHolstein::from_name_spin_symmetric(name, model, nt, dt)
            {
                Some(hh) => Part::HubbardHolstein(Box::new(hh)),
                None => {
                    return Err(RunError::Unsupported {
                        model: "hubbard-holstein".to_string(),
                        approximation: name.to_string(),
                    });
                }
            },
            _ => {
                return Err(RunError::Unsupported {
                    model: "holstein".to_string(),
                    approximation: name.to_string(),
                });
            }
        };
        Ok(part)
    }

    /// The self-energy object handed to the driver.
    pub(super) fn solver(&mut self) -> &mut dyn SelfEnergy {
        match self {
            Part::Migdal(migdal) => migdal.as_mut(),
            Part::HubbardHolstein(hh) => hh.as_mut(),
        }
    }

    /// The solved Migdal part.
    fn migdal(&self) -> &KPointMigdal {
        match self {
            Part::Migdal(migdal) => migdal.as_ref(),
            Part::HubbardHolstein(hh) => hh.migdal(),
        }
    }
}

/// The run of the `holstein` table (`migdal`) and of the
/// `hubbard-holstein` table (`2b+migdal`, or `2b+migdal+cross` with the
/// cross diagram, with `hubbard`), the memory lines of `summary.txt` at
/// the budget `budget` (in bytes).
pub(super) fn run(
    config: &Config,
    hubbard: bool,
    budget: Option<f64>,
    diagnostics: Diagnostics,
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
    let mut part = Part::new(hubbard, config.approximation(), &model, nt, dt)?;
    // the instantaneous self-energy of the second Born part per step, and
    // the phonon field `g_0 x`
    let mut sigma_h_series = Vec::new();
    let mut phonon_field = Vec::new();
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
        let mut base_approx = Part::new(hubbard, name, &model, nt, dt)?;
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
    // the Migdal part alone, or the second Born part and the Migdal part
    // together
    // the total double occupancy of a lattice with bonds needs the
    // interaction energy by channel of the second Born part
    // (`docs/theory/channels.md`, section 5)
    let channel =
        hubbard && grid.lattice.has_v() && asks_total_double_occupancy(&config.observables.list);
    if channel {
        part.solver().resolve_channels();
    }
    let approx = part.solver();
    let statistics = match drive(
        &grid.ctx(&config.solver),
        approx,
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
    let (n_m, series) = match &mut part {
        Part::HubbardHolstein(hh) => {
            let (electronic, migdal) = (hh.electronic(), hh.migdal());
            let n_m = cell_particle_number(MATSUBARA, &grid.lattice, &g);
            // the Hubbard channel of the cross diagram per step, for the
            // rows of the total double occupancy
            let mut cross_channel = Vec::new();
            let series: Vec<Step> = (0..=nt)
                .map(|tstp| {
                    let sigma_h: Vec<_> = (0..nk)
                        .flat_map(|k| (0..2).map(move |spin| (k, spin)))
                        .map(|(k, spin)| electronic.sigma_at(tstp, k, spin).clone())
                        .collect();
                    let e_u = potential_energy(
                        tstp,
                        &grid.lattice,
                        &g,
                        hh.sigma_electronic(),
                        &sigma_h,
                        &grid.grid.integ,
                        beta,
                        dt,
                    );
                    // the cross diagram of the order `U g^2` goes to the
                    // Hubbard column as its Galitskii term
                    // `1 / 2 Re Tr[ Sigma^{cross} G ]` minus one half of
                    // `E_ep^{cross} = Re i sum_q w_q (D_q * Pi^{cross}_q)^< (t, t)`,
                    // which the `e_ep` column already carries through the
                    // total polarization: `Re Tr[ Sigma^{cross} G ] =
                    // 2 E_U^{cross} + E_ep^{cross}` (`docs/theory/migdal.md`,
                    // section 4.1)
                    let e_cross = hh.sigma_cross().map_or(0.0, |sigma_cross| {
                        (0..nk)
                            .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
                            .map(|(k, spin)| {
                                correlation_energy(
                                    tstp,
                                    g.get(KPointIdx(k), spin),
                                    sigma_cross.get(KPointIdx(k), spin),
                                    &grid.grid.integ,
                                    beta,
                                    dt,
                                )
                            })
                            .sum::<f64>()
                            * grid.lattice.weight()
                            - 0.5 * migdal.extra_correlation_at(tstp)
                    });
                    // the Hubbard channel of the cross diagram
                    // (`docs/theory/channels.md`, section 4): the Galitskii
                    // term of its tagged cross self-energy, the on-site `U`
                    // alone, less one half of the correlation of its tagged
                    // cross polarization, the record of the Migdal part
                    if channel && hh.cross().is_some() {
                        cross_channel.push(cross_channel_at(
                            tstp,
                            hh.as_ref(),
                            &g,
                            nk,
                            grid.lattice.weight(),
                            &grid.grid.integ,
                            beta,
                            dt,
                        ));
                    }
                    sigma_h_series.push(sigma_h);
                    phonon_field.push(migdal.field_at(tstp));
                    with_part(phonons(tstp, &grid, &model, &g, migdal), e_u + e_cross)
                })
                .collect();
            // the channel of the cross diagram joins the one of the
            // electronic part for the rows of the total double occupancy
            if channel && hh.cross().is_some() {
                hh.add_cross_channel(cross_channel);
            }
            (n_m, series)
        }
        Part::Migdal(migdal) => {
            let n_m = cell_particle_number(MATSUBARA, &grid.lattice, &g);
            let series: Vec<Step> = (0..=nt)
                .map(|tstp| {
                    phonon_field.push(migdal.as_ref().field_at(tstp));
                    with_part(phonons(tstp, &grid, &model, &g, migdal.as_ref()), 0.0)
                })
                .collect();
            (n_m, series)
        }
    };

    // the total energy per cell
    let total = |s: &Step| s[4] + s[5] + s[6] + s[7];
    let norm = if n_m > 0.0 { n_m } else { 1.0 };
    let n: Vec<f64> = series.iter().map(|s| s[0]).collect();
    let etot: Vec<f64> = series.iter().map(total).collect();
    // `S^z` per cell on the library steps
    let sz: Vec<f64> = (0..=nt)
        .map(|tstp| cell_spin(tstp, &grid.lattice, &g))
        .collect();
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

    // `# t n_k0 ... n_cell`, as the file of the `lattice` table
    let density: Vec<Vec<f64>> = (0..=nt)
        .map(|tstp| {
            let mut row = vec![time(tstp as usize)];
            row.extend((0..nk).map(|k| {
                (0..2)
                    .map(|spin| occupation(tstp, &g, k, spin))
                    .sum::<f64>()
            }));
            row.push(series[tstp as usize][0]);
            row
        })
        .collect();
    let mut density_header: Vec<String> = (0..nk).map(|k| format!("n_k{k}")).collect();
    density_header.push("n_cell".to_string());
    let mut labels: Vec<&str> = std::iter::once("t").collect();
    labels.extend(density_header.iter().map(String::as_str));
    files.push(table(&dir, "density.txt", &labels, density)?);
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
    // the electronic potential energy `e_U` of Hubbard-Holstein (zero
    // for `[holstein]`): the potential energy of the energy split
    let e_pot: Vec<f64> = series.iter().map(|s| s[5]).collect();
    let drift_n = drift_from(&n, n_m);
    // a two-particle observable with a channel selects the blocks of the
    // electronic part of `[hubbard-holstein]`: the approximation hands them
    // out with the phonon polarization from here on (V25b of the v5 plan)
    if let Part::HubbardHolstein(hh) = &mut part
        && config.observables.list.iter().any(|spec| {
            [&spec.two_particle, &spec.equal_time]
                .into_iter()
                .flatten()
                .any(|tp| !tp.channels.is_empty())
        })
    {
        hh.expose_electronic_blocks();
    }
    let (observable_files, double_occupancy_total_rows, fdt_failed, drude_estimates) = write_all(
        &dir,
        &config.observables,
        &ObservableInput {
            g: &g,
            sigma: &sigma,
            sigma_h: &sigma_h_series,
            phonon_field: &phonon_field,
            nt,
            dt,
            beta: config.solver.beta,
            order: config.solver.order,
            accuracy: drift_n,
            sites: 1,
            orb: grid.lattice.n_site_orbitals(),
            lattice: Some(&grid.lattice),
            h_phys: None,
            cluster: None,
            phonons: Some(part.migdal()),
            a_field: &grid.a_field,
            e_pot: &e_pot,
            // the total double occupancy of the Hubbard column, from the
            // uniform on-site `U` alone: `None` otherwise, and for a
            // Holstein run, whose potential energy is zero
            uniform_u: &|t| {
                // with a bond the rows come from the channel of the second
                // Born part (`docs/theory/channels.md`, section 4)
                let channel = match &part {
                    Part::HubbardHolstein(hh) => hh.as_ref().hubbard_channel().is_some(),
                    Part::Migdal(_) => false,
                };
                if !hubbard {
                    None
                } else if channel {
                    grid.lattice.uniform_u(t)
                } else {
                    grid.lattice.uniform_hubbard_u(t)
                }
            },
            approximation: match &part {
                Part::Migdal(migdal) => migdal.as_ref(),
                Part::HubbardHolstein(hubbard_holstein) => hubbard_holstein.as_ref(),
            },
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
    // other output, with the self-energy and the approximation of the run
    // released (`docs/theory/optical.md`, sections 12.2 and 12.5)
    let mut probe_solves = 0;
    if probe::conserving(&config.observables).is_some() {
        drop(g0);
        drop(sigma);
        drop(part);
        drop(sigma_h_series);
        let (kernels, solves) = probe::holstein(
            &config.observables,
            &grid,
            &config.solver,
            &g,
            &model,
            hubbard,
            config.approximation(),
        )?;
        probe_solves = solves;
        // a phonon table is never the stationary free reference of the
        // optical response: no analytic kernel and no Drude row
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

/// The interaction energy of the Hubbard channel of the cross diagram at
/// the library step `tstp` (`docs/theory/channels.md`, section 4): the
/// Galitskii term of its tagged cross self-energy, the on-site `U` alone,
/// summed over the k points and the spins with their weights, less one
/// half of the correlation of its tagged cross polarization, the record
/// of the Migdal part.
///
/// # Panics
///
/// Panics when the approximation has no cross diagram or its channel is
/// not resolved.
#[allow(clippy::too_many_arguments)]
pub(crate) fn cross_channel_at(
    tstp: i64,
    hh: &KPointHubbardHolstein,
    g: &GreenSet,
    nk: usize,
    weight: f64,
    integ: &Integrator,
    beta: f64,
    dt: f64,
) -> f64 {
    let tagged = hh
        .tagged_sigma_cross()
        .expect("KPointHubbardHolstein: the channel of the cross diagram is not resolved");
    (0..nk)
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| {
            correlation_energy(
                tstp,
                g.get(KPointIdx(k), spin),
                tagged.get(KPointIdx(k), spin),
                integ,
                beta,
                dt,
            )
        })
        .sum::<f64>()
        * weight
        - 0.5 * hh.migdal().tagged_correlation_at(tstp)
}
