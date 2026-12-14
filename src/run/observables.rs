//
// Project : QuYuan (曲院)
// File    : src/run/observables.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the observable registry of a run
//

//! The observable registry of a run (`docs/acceptance/v2-contracts.md`,
//! sections 1 and 4): the enabled observables of `[observables]` in the
//! order of the list, written after the files of the model and before
//! the component files of `[output]`. Every observable is
//! post-processing of the solved `G` and `Sigma` through
//! `crate::observables`; an observable that cannot be evaluated fails
//! the run with a diagnostic that names it instead of writing its file.
//! The FDT fit of a probe step without a solution is the exception: the
//! probe step is skipped and named in the report (`run.fdt_failed`), and
//! `fdt.txt` is left out when every probe step fails. The Drude
//! estimates of the optical conductivity (`drude = true`) go to the
//! report as `run.drude_estimate` lines, unverified. The conserving
//! optical response (`response = "conserving"`) is the exception to the
//! order of the files: its probe solves run after every other output and
//! `write_probed` writes its file last.

use std::path::Path;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::observables::density_matrix;

use crate::config::{
    ObservableKind, ObservableSpec, Observables, OpticalSpec, PadeSpec, Response, WignerSpec,
};
use crate::greens::{GreenSet, KPointIdx, SpinLayout};
use crate::model::{Cluster, Lattice};
use crate::observables::{ProbedKernel, Spectrum, WindowShape};
use crate::run::{DrudeEstimate, RunError};
use crate::sigma::{AuxChannel, AuxQuantity, KPointMigdal, SelfEnergy};

use crate::greens::{SPIN, cluster_index};

use crate::observables::{
    bubble, cell_double_occupancy, cluster_bubble, cluster_diamagnetic, conductivity_shaped,
    continuity_series, diamagnetic, dos_rows, dos_t_rows, double_occupancy, double_occupancy_total,
    drude_estimate, effective_temperature, fdt_peaks, frequencies, hf_potential_energy,
    hf_potential_energy_k, kinetic_energy_k, kinetic_energy_site, ldos_rows_cluster,
    ldos_rows_lattice, mode_occupation, mode_occupation_driven, momentum_fluctuation, occupation,
    pade_diagonal, pes_spectrum, phonon_spectrum_rows, quasiparticle, quasiparticle_cluster,
    response_from, spectral_diagonal_shaped, spectral_function_shaped, spin_density,
    tr_arpes_rows_with, wigner_elements_shaped, wigner_shaped, wigner_two_sided_shaped, within,
};

use crate::output::write_table;

/// The solved input of the observables of a run.
pub(super) struct ObservableInput<'a> {
    /// The solved Green's functions of the output.
    pub g: &'a GreenSet,

    /// The two-time self-energy of the output; the Wigner transform of
    /// its retarded component is `Sigma^R (omega)`.
    pub sigma: &'a GreenSet,

    /// The instantaneous self-energy `Sigma^HF` of the library steps
    /// `0..=nt`, for the energy split: the dense block of a cluster, the
    /// blocks `(k, spin)` of a lattice-type model (those of the second
    /// Born part for Hubbard-Holstein); empty for a Holstein run.
    pub sigma_h: &'a [Vec<DenseMat>],

    /// The number of real-time steps.
    pub nt: i64,

    /// The real-time step.
    pub dt: f64,

    /// The inverse temperature of the run, the starting point of the
    /// FDT fit.
    pub beta: f64,

    /// The order of the Gregory weights of the run, for the continuity
    /// residual.
    pub order: i64,

    /// The particle-number drift of the run (`run.drift_n`): the accuracy
    /// of an occupation for the FDT fit.
    pub accuracy: f64,

    /// The sites of a cluster; a lattice has one cell.
    pub sites: usize,

    /// The orbitals per site.
    pub orb: usize,

    /// The lattice of a lattice-type model (`None` for a cluster).
    pub lattice: Option<&'a Lattice>,

    /// The physical one-particle Hamiltonian of a cluster (`None` for a
    /// lattice-type model).
    pub h_phys: Option<&'a TimeFunction>,

    /// The cluster of the cluster and Kanamori tables, for the optical
    /// response with `h_phys` (`None` for a lattice-type model).
    pub cluster: Option<&'a Cluster>,

    /// The solved Migdal part of a Holstein run: the read-only access to
    /// the phonon propagators `D_q` (`None` for the other models).
    pub phonons: Option<&'a KPointMigdal>,

    /// The vector potential `A(t)` on the KB steps of a lattice-type
    /// model, for the optical response; empty for a cluster.
    pub a_field: &'a [f64],

    /// The potential energy `e_pot` of the library steps `0..=nt`, for
    /// the total double occupancy and the energy split; empty for a
    /// Holstein run (the electronic part `e_U` for Hubbard-Holstein).
    pub e_pot: &'a [f64],

    /// The instantaneous interaction when it is a uniform, non-zero
    /// on-site `U` alone (`Cluster::uniform_hubbard_u`,
    /// `Lattice::uniform_hubbard_u`), `None` at every time otherwise.
    pub uniform_u: &'a dyn Fn(f64) -> Option<f64>,

    /// The phonon field `g_0 x`, the instantaneous self-energy of a
    /// Holstein run, on the library steps `0..=nt`
    /// (`KPointMigdal::field_at`); empty for the other models.
    pub phonon_field: &'a [f64],

    /// The approximation of the run, for its auxiliary two-time blocks
    /// (`SelfEnergy::auxiliaries`).
    pub approximation: &'a dyn SelfEnergy,
}

/// The files of the registry in the order of the list, the number of
/// rows of the total double occupancy (`None` when that observable is
/// not enabled), the probe steps whose FDT fit has no solution, and
/// the unverified Drude estimates of the report.
type Registry = (Vec<String>, Option<usize>, Vec<i64>, Vec<DrudeEstimate>);

/// Writes the files of the enabled observables into `dir` and returns
/// their names in the order of the list with the number of rows of the
/// total double occupancy (`None` when that observable is not enabled)
/// and the probe steps whose FDT fit has no solution, with the Drude
/// estimates of the report; nothing is written when no observable is
/// enabled.
pub(super) fn write_all(
    dir: &Path,
    observables: &Observables,
    input: &ObservableInput,
) -> Result<Registry, RunError> {
    let mut files = Vec::new();
    let mut total_rows = None;
    let mut fdt_failed = Vec::new();
    let mut drude_estimates = Vec::new();
    for spec in &observables.list {
        let (names, rows) = write_one(dir, spec, input, &mut fdt_failed, &mut drude_estimates)?;
        files.extend(names.into_iter().map(str::to_string));
        total_rows = rows.or(total_rows);
    }
    Ok((files, total_rows, fdt_failed, drude_estimates))
}

/// The files of one observable and the number of rows of the total double
/// occupancy (`Some(0)` and no file when `U = 0` at every step).
type Written = (Vec<&'static str>, Option<usize>);

/// The rows of a table.
type Rows = Vec<Vec<f64>>;

/// Writes the files of one observable: their names in the order of the
/// report, and the number of rows of the total double occupancy;
/// `fdt_failed` takes the probe steps whose FDT fit has no solution and
/// `drude` the Drude estimates of the report.
fn write_one(
    dir: &Path,
    spec: &ObservableSpec,
    input: &ObservableInput,
    fdt_failed: &mut Vec<i64>,
    drude: &mut Vec<DrudeEstimate>,
) -> Result<Written, RunError> {
    let kind = spec.kind;
    let (header, rows) = match kind {
        ObservableKind::DoubleOccupancyTotal => {
            let rows = double_occupancy_total_rows(input);
            let names = if rows.is_empty() {
                Vec::new()
            } else {
                write_table(&dir.join(kind.file()), &["t", "d_U"], &rows)?;
                vec![kind.file()]
            };
            return Ok((names, Some(rows.len())));
        }
        ObservableKind::FdtTemperature => {
            let (peaks, rows, failed) = fdt_file_rows(input, parameters(spec)?)?;
            write_table(
                &dir.join("fdt_peaks.txt"),
                &["t", "eps", "height", "occupation"],
                &peaks,
            )?;
            fdt_failed.extend(failed);
            return Ok(match rows {
                Some(rows) => {
                    write_table(&dir.join("fdt.txt"), &["t", "T_eff", "mu", "n_fit"], &rows)?;
                    (vec!["fdt.txt", "fdt_peaks.txt"], None)
                }
                None => (vec!["fdt_peaks.txt"], None),
            });
        }
        ObservableKind::EnergyTerms => {
            let (kinetic, name, header, split) = energy_terms_file_rows(input)?;
            write_table(&dir.join(name), &header, &kinetic)?;
            write_table(
                &dir.join("energy_split.txt"),
                &["t", "e_h", "e_corr"],
                &split,
            )?;
            return Ok((vec![name, "energy_split.txt"], None));
        }
        ObservableKind::SpinDensity => spin_density_rows(input),
        ObservableKind::DoubleOccupancy => double_occupancy_rows(input),
        ObservableKind::MomentumDensity => momentum_density_rows(input)?,
        ObservableKind::Ldos => ldos_file_rows(input, parameters(spec)?)?,
        ObservableKind::Dos => dos_file_rows(input, parameters(spec)?),
        ObservableKind::Quasiparticle => quasiparticle_file_rows(input, spec)?,
        ObservableKind::Continuity => continuity_file_rows(input)?,
        ObservableKind::TrArpes => tr_arpes_file_rows(input, spec)?,
        ObservableKind::SelfEnergy => self_energy_file_rows(input, spec)?,
        ObservableKind::TrPes => tr_pes_file_rows(input, spec)?,
        ObservableKind::MatsubaraSpectrum => matsubara_spectrum_file_rows(input, spec)?,
        ObservableKind::TwoParticle => two_particle_file_rows(input, spec)?,
        ObservableKind::EqualTime => equal_time_file_rows(input, spec)?,
        ObservableKind::DosTime => dos_t_file_rows(input, parameters(spec)?)?,
        ObservableKind::PhononOccupation => phonon_occupation_file_rows(input)?,
        ObservableKind::PhononFluctuation => phonon_fluctuation_file_rows(input)?,
        ObservableKind::PhononSpectrum => phonon_spectrum_file_rows(input, parameters(spec)?)?,
        ObservableKind::OpticalConductivity => match spec.optical.as_ref().map(|o| o.response) {
            // the conserving response is written by `write_probed`, after
            // its probe solves
            Some(Response::Conserving) => return Ok((Vec::new(), None)),
            _ => optical_conductivity_file_rows(input, spec, drude)?,
        },
    };
    write_table(&dir.join(kind.file()), &header, &rows)?;
    Ok((vec![kind.file()], None))
}

/// The parameters of the Pade spectrum; the configuration rejects the
/// observable without them before the run.
fn pade_parameters(spec: &ObservableSpec) -> Result<&PadeSpec, RunError> {
    spec.pade
        .as_ref()
        .ok_or_else(|| RunError::Observable(format!("`{}` needs its parameters", spec.kind.name())))
}

/// The rows of `matsubara_spectrum.txt`: the Pade spectrum of the
/// Matsubara component (V6d of the v4 plan), `# site orb spin omega A`
/// for a cluster (the two spins of every site-orbital of the dense
/// block, `a = 2 m + spin`, apart; a Zeeman field splits them) and
/// `# k orb omega A` for a lattice-type model (the selected k points,
/// every one when `k` is absent; the spin sum). The frequencies cover
/// `- omega_max ..= omega_max` in `n_omega` points; the spectrum is a
/// Lorentzian of the half-width `4` output spacings, which a peak of
/// the grid resolves for a quadrature to `1e-9`.
fn matsubara_spectrum_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let pade = pade_parameters(spec)?;
    let spacing = 2.0 * pade.omega_max / (pade.n_omega - 1) as f64;
    let omegas: Vec<f64> = (0..pade.n_omega)
        .map(|j| -pade.omega_max + j as f64 * spacing)
        .collect();
    let (header, spins, orbitals) = match input.lattice {
        None => (
            vec!["site", "orb", "spin", "omega", "A"],
            vec![0],
            input.sites * input.orb,
        ),
        Some(lattice) => (
            vec!["k", "orb", "omega", "A"],
            (0..SPIN).collect(),
            lattice.n_site_orbitals(),
        ),
    };
    let nk = input.g.n_points();
    let selected: Vec<usize> = if spec.ks.is_empty() {
        (0..nk).collect()
    } else {
        spec.ks.clone()
    };
    let mut rows = Vec::new();
    for &k in &selected {
        assert!(
            k < nk,
            "matsubara_spectrum: the k point {k} is outside the {nk} k points of the model"
        );
        let spectra: Vec<Vec<DenseMat>> = spins
            .iter()
            .map(|&spin| {
                pade_diagonal(
                    &input.g.get(KPointIdx(k), spin).mat,
                    input.beta,
                    &omegas,
                    4.0 * spacing,
                )
            })
            .collect();
        for o in 0..orbitals {
            for (j, &omega) in omegas.iter().enumerate() {
                match input.lattice {
                    // the site and the orbital of the site-orbital, and its
                    // two spins `a = 2 o + spin` of the dense block apart
                    None => {
                        for spin in 0..SPIN {
                            let a = SpinLayout::dense_index(o, spin);
                            let value = spectra[0][j].get(a, a).re;
                            rows.push(vec![
                                (o / input.orb) as f64,
                                (o % input.orb) as f64,
                                spin as f64,
                                omega,
                                value,
                            ]);
                        }
                    }
                    // the spin sum of the site-orbital at the frequency
                    Some(_) => {
                        let a: f64 = spectra
                            .iter()
                            .map(|spectrum| spectrum[j].get(o, o).re)
                            .sum();
                        rows.push(vec![k as f64, o as f64, omega, a]);
                    }
                }
            }
        }
    }
    Ok((header, rows))
}

/// The rows of `two_particle.txt` (V6e of the v4 plan): the Wigner
/// transform of the retarded component of the auxiliary two-time blocks
/// of the approximation (`SelfEnergy::auxiliaries`) for the quantities,
/// the channels and the q points of the selection: `# t quantity channel
/// i j omega re im` for a cluster, `# t quantity channel q spin i j
/// omega re im` for the electronic blocks of a lattice-type model, those
/// of the electronic part of `[hubbard-holstein]` included, and `# t
/// quantity q omega re im` for the phonon polarization of the phonon
/// tables: a selection without a channel takes the polarization, one with
/// a channel the electronic blocks (V25b of the v5 plan). `quantity` and `channel` are the codes of
/// `AuxQuantity::code` and `AuxChannel::code`; `q` and `spin` are `-1`
/// where the model has no such index or the block does not depend on
/// it. The elements are the diagonal ones of a block unless `elements`
/// selects them, within the block.
fn two_particle_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(tp) = &spec.two_particle else {
        return Err(RunError::Observable(
            "`two_particle` needs its parameters".to_string(),
        ));
    };
    let w = parameters(spec)?;
    // a selection that names a channel takes the blocks of the electrons in
    // the columns of the model; one without a channel, the phonon
    // polarization of a phonon table (V25b of the v5 plan)
    let electronic = !tp.channels.is_empty();
    let (header, width) = match (input.lattice.is_none(), electronic) {
        // the electronic blocks of a lattice-type model
        (false, true) => (
            vec![
                "t", "quantity", "channel", "q", "spin", "i", "j", "omega", "re", "im",
            ],
            10,
        ),
        // the phonon polarization
        (false, false) => (vec!["t", "quantity", "q", "omega", "re", "im"], 6),
        // a cluster
        (true, _) => (
            vec!["t", "quantity", "channel", "i", "j", "omega", "re", "im"],
            8,
        ),
    };
    let omegas = frequencies(w.nfft, input.dt);
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut blocks = 0usize;
    for auxiliary in input.approximation.auxiliaries() {
        let quantity = tp.quantities.contains(&auxiliary.quantity);
        let channel = match auxiliary.channel {
            Some(c) => tp.channels.contains(&c),
            // a phonon mode: the selection names no channel
            None => tp.channels.is_empty(),
        };
        let q = auxiliary
            .q
            .is_none_or(|q| tp.qs.is_empty() || tp.qs.contains(&q));
        if !(quantity && channel && q) {
            continue;
        }
        blocks += 1;
        let gb = auxiliary.green;
        let d = gb.size1;
        if let Some(&(i, j)) = tp.elements.iter().find(|&&(i, j)| i >= d || j >= d) {
            let of_channel = auxiliary
                .channel
                .map_or(String::new(), |c| format!(" of the `{}` channel", c.name()));
            return Err(RunError::Observable(format!(
                "`two_particle`: the element ({i}, {j}) is outside the {d} x {d} block of `{}`{of_channel}",
                auxiliary.quantity.name()
            )));
        }
        let elements: Vec<(usize, usize)> = if tp.elements.is_empty() {
            (0..d).map(|a| (a, a)).collect()
        } else {
            tp.elements.clone()
        };
        for &t in &w.t {
            let time = t as f64 * input.dt;
            // the stored block of the retarded component at the two times
            let transform = wigner_elements_shaped(
                w.window_shape,
                d,
                &elements,
                |t1, t2| gb.ret.block(gb.ret.idx(t1, t2)),
                t,
                w.window,
                w.nfft,
                input.dt,
            );
            for &(i, j) in &elements {
                for (p, &omega) in omegas.iter().enumerate() {
                    if !within(omega, w.omega_max) {
                        continue;
                    }
                    let value = transform[p].get(i, j);
                    let mut row = Vec::with_capacity(width);
                    row.extend([time, auxiliary.quantity.code()]);
                    if electronic {
                        row.push(auxiliary.channel.map_or(-1.0, AuxChannel::code));
                    }
                    if input.lattice.is_some() {
                        row.push(auxiliary.q.map_or(-1.0, |q| q as f64));
                    }
                    if electronic && input.lattice.is_some() {
                        row.push(auxiliary.spin.map_or(-1.0, |s| s as f64));
                    }
                    // a phonon mode is a block of one element: no `i`, `j`
                    if electronic {
                        row.extend([i as f64, j as f64]);
                    }
                    row.extend([omega, value.re, value.im]);
                    rows.push(row);
                }
            }
        }
    }
    if blocks == 0 {
        return Err(RunError::Observable(
            "`two_particle`: the approximation keeps no block of the selection".to_string(),
        ));
    }
    Ok((header, rows))
}

/// The rows of `equal_time.txt` (V20 of the v5 plan;
/// `docs/theory/spectrum.md`, section 7): the lesser component of the
/// auxiliary two-time blocks of the approximation (`SelfEnergy::auxiliaries`)
/// on the equal-time diagonal, at every step of the run, for the quantity
/// `chi` and the channels and the q points of the selection: `# t quantity
/// channel i j re im` for a cluster, `# t quantity channel q spin i j re
/// im` for the electronic blocks of a lattice-type model, those of the
/// electronic part of `[hubbard-holstein]` included, and `# t quantity
/// q re im` for the phonon polarization of the phonon tables (the
/// selection of `two_particle`: a channel takes the electronic blocks,
/// none the polarization); the columns are those of `two_particle.txt`
/// without its frequency, in the codes of
/// `AuxQuantity::code` and `AuxChannel::code`. The steps come first, then
/// the blocks in the order the approximation lists them, then the
/// elements of a block: the diagonal ones unless `elements` selects them.
fn equal_time_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(tp) = &spec.equal_time else {
        return Err(RunError::Observable(
            "`equal_time` needs its selection".to_string(),
        ));
    };
    // the selection of `two_particle`: a channel takes the blocks of the
    // electrons in the columns of the model, none the phonon polarization
    // of a phonon table (V25b of the v5 plan)
    let electronic = !tp.channels.is_empty();
    let (header, width) = match (input.lattice.is_none(), electronic) {
        // the electronic blocks of a lattice-type model
        (false, true) => (
            vec![
                "t", "quantity", "channel", "q", "spin", "i", "j", "re", "im",
            ],
            9,
        ),
        // the phonon polarization
        (false, false) => (vec!["t", "quantity", "q", "re", "im"], 5),
        // a cluster
        (true, _) => (vec!["t", "quantity", "channel", "i", "j", "re", "im"], 7),
    };
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut blocks = 0usize;
    for auxiliary in input.approximation.auxiliaries() {
        // the quantity `chi` alone
        if auxiliary.quantity != AuxQuantity::Chi {
            continue;
        }
        let channel = match auxiliary.channel {
            Some(c) => tp.channels.contains(&c),
            // a phonon mode: the selection names no channel
            None => tp.channels.is_empty(),
        };
        let q = auxiliary
            .q
            .is_none_or(|q| tp.qs.is_empty() || tp.qs.contains(&q));
        if !(channel && q) {
            continue;
        }
        blocks += 1;
        let gb = auxiliary.green;
        let d = gb.size1;
        if let Some(&(i, j)) = tp.elements.iter().find(|&&(i, j)| i >= d || j >= d) {
            let of_channel = auxiliary
                .channel
                .map_or(String::new(), |c| format!(" of the `{}` channel", c.name()));
            return Err(RunError::Observable(format!(
                "`equal_time`: the element ({i}, {j}) is outside the {d} x {d} block of `{}`{of_channel}",
                auxiliary.quantity.name()
            )));
        }
        let elements: Vec<(usize, usize)> = if tp.elements.is_empty() {
            (0..d).map(|a| (a, a)).collect()
        } else {
            tp.elements.clone()
        };
        // the steps of the real axis; the Matsubara slot has no row
        for t in 0..=input.nt {
            let time = t as f64 * input.dt;
            // the stored block of the lesser component at the equal times
            let block = gb.less.block(gb.less.idx(t, t));
            for &(i, j) in &elements {
                let value = block[i * gb.size2 + j];
                let mut row = Vec::with_capacity(width);
                row.extend([time, AuxQuantity::Chi.code()]);
                if electronic {
                    row.push(auxiliary.channel.map_or(-1.0, AuxChannel::code));
                }
                if input.lattice.is_some() {
                    row.push(auxiliary.q.map_or(-1.0, |q| q as f64));
                }
                if electronic && input.lattice.is_some() {
                    row.push(auxiliary.spin.map_or(-1.0, |s| s as f64));
                }
                // a phonon mode is a block of one element: no `i`, `j`
                if electronic {
                    row.extend([i as f64, j as f64]);
                }
                row.extend([value.re, value.im]);
                rows.push(row);
            }
        }
    }
    if blocks == 0 {
        return Err(RunError::Observable(
            "`equal_time`: the approximation keeps no block of the selection".to_string(),
        ));
    }
    Ok((header, rows))
}

/// The Wigner parameters of an observable with a sub-table; the
/// configuration rejects the observable without them before the run.
fn parameters(spec: &ObservableSpec) -> Result<&WignerSpec, RunError> {
    spec.wigner
        .as_ref()
        .ok_or_else(|| RunError::Observable(format!("`{}` needs its parameters", spec.kind.name())))
}

/// The blocks of the model: the dense block of a cluster, the spin
/// blocks `(k, spin)` of a lattice-type model.
fn blocks<'a>(input: &'a ObservableInput<'a>) -> Vec<&'a ContourGreen> {
    if input.lattice.is_none() {
        return vec![input.g.get(KPointIdx(0), 0)];
    }
    (0..input.g.n_points())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| input.g.get(KPointIdx(k), spin))
        .collect()
}

/// The diagonal spectral functions of the blocks
/// ([`spectral_diagonal`]): the spectra of the observables that read the
/// diagonal alone.
fn spectra(
    input: &ObservableInput,
    t: i64,
    window: usize,
    nfft: usize,
    shape: WindowShape,
) -> Vec<Spectrum> {
    blocks(input)
        .iter()
        .map(|gb| spectral_diagonal_shaped(shape, gb, t, window, nfft, input.dt))
        .collect()
}

/// The rows of `ldos.txt`: `# t omega site orb A` (the spin sum per
/// site-orbital of the dense block) for a cluster, `# t omega orb A` (the
/// k average of the spin blocks) for a lattice-type model.
fn ldos_file_rows(
    input: &ObservableInput,
    w: &WignerSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let with_time = |mut row: Vec<f64>, time: f64| {
        row.insert(0, time);
        row
    };
    let (header, cluster) = match input.lattice {
        None => (vec!["t", "omega", "site", "orb", "A"], true),
        Some(_) => (vec!["t", "omega", "orb", "A"], false),
    };
    let weight = input.lattice.map_or(1.0, Lattice::weight);
    let mut rows = Vec::new();
    for &t in &w.t {
        let time = t as f64 * input.dt;
        let spectra = spectra(input, t, w.window, w.nfft, w.window_shape);
        if cluster {
            rows.extend(
                ldos_rows_cluster(&spectra[0], input.sites, input.orb, w.omega_max)
                    .into_iter()
                    .map(|row| with_time(row, time)),
            );
        } else {
            rows.extend(
                ldos_rows_lattice(&spectra, weight, w.omega_max)
                    .into_iter()
                    .map(|row| with_time(row, time)),
            );
        }
    }
    Ok((header, rows))
}

/// The rows of `dos.txt`: `# t omega A`, the trace of the spectra with
/// the weight `1 / N` of a lattice.
fn dos_file_rows(input: &ObservableInput, w: &WignerSpec) -> (Vec<&'static str>, Vec<Vec<f64>>) {
    let weight = input.lattice.map_or(1.0, Lattice::weight);
    let mut rows = Vec::new();
    for &t in &w.t {
        let time = t as f64 * input.dt;
        let spectra = spectra(input, t, w.window, w.nfft, w.window_shape);
        rows.extend(
            dos_rows(&spectra, weight, w.omega_max)
                .into_iter()
                .map(|mut row| {
                    row.insert(0, time);
                    row
                }),
        );
    }
    (vec!["t", "omega", "A"], rows)
}

/// The rows of `quasiparticle.txt`: for a lattice `# t k orb spin Z
/// ReSigma ImSigma` at the spectral peak of the site-orbital `orb` of
/// every `(k, spin)` block; for a cluster `# t site spin eps height Z
/// ReSigma ImSigma` at every probe step, one row per site-orbital `i`
/// (the column `site` is the index `site * orb + o`) and spin, the
/// selected site-orbitals alone when `orbs` is given: the peak and the
/// height of the local spectrum of the spin and its self-energy there
/// (`quasiparticle_cluster`). `ReSigma` and `ImSigma` carry the
/// instantaneous block `Sigma^inst` of the probe step next to the Wigner
/// transform of the retarded two-time part; `Z` keeps the centered
/// difference of the two-time part alone (`Sigma^inst` does not depend
/// on the frequency).
fn quasiparticle_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let w = parameters(spec)?;
    let Some(lattice) = input.lattice else {
        return Ok(cluster_quasiparticle_rows(input, w, &spec.orbs));
    };
    let n_orb = lattice.n_site_orbitals();
    let orbitals: Vec<usize> = if spec.orbs.is_empty() {
        (0..n_orb).collect()
    } else {
        spec.orbs.clone()
    };
    let mut rows = Vec::new();
    for &t in &w.t {
        let time = t as f64 * input.dt;
        for k in 0..lattice.nk() {
            for &o in &orbitals {
                assert!(
                    o < n_orb,
                    "quasiparticle: the site-orbital {o} is outside the {n_orb} site-orbitals of the model"
                );
                for spin in 0..SPIN {
                    let s = spectral_diagonal_shaped(
                        w.window_shape,
                        input.g.get(KPointIdx(k), spin),
                        t,
                        w.window,
                        w.nfft,
                        input.dt,
                    );
                    let sb = input.sigma.get(KPointIdx(k), spin);
                    let sigma = wigner_elements_shaped(
                        w.window_shape,
                        n_orb,
                        &[(o, o)],
                        |a, b| sb.ret.block(sb.ret.idx(a, b)),
                        t,
                        w.window,
                        w.nfft,
                        input.dt,
                    );
                    let (_, z, re, im) = quasiparticle(&s, &sigma, o, w.omega_max);
                    let inst = instantaneous(input, t, k, spin, o);
                    rows.push(vec![
                        time,
                        k as f64,
                        o as f64,
                        spin as f64,
                        z,
                        re + inst,
                        im,
                    ]);
                }
            }
        }
    }
    Ok((
        vec!["t", "k", "orb", "spin", "Z", "ReSigma", "ImSigma"],
        rows,
    ))
}

/// The rows of `quasiparticle.txt` of a cluster: the dense block and
/// its self-energy at every probe step, one row per site-orbital `i` of
/// the selection `orbs` (every one when empty) and spin, in that order.
fn cluster_quasiparticle_rows(
    input: &ObservableInput,
    w: &WignerSpec,
    orbs: &[usize],
) -> (Vec<&'static str>, Vec<Vec<f64>>) {
    let sb = input.sigma.get(KPointIdx(0), 0);
    let mut rows = Vec::new();
    for &t in &w.t {
        let s = spectral_diagonal_shaped(
            w.window_shape,
            input.g.get(KPointIdx(0), 0),
            t,
            w.window,
            w.nfft,
            input.dt,
        );
        // the dense block of the cluster, every site-orbital and spin
        let sigma = wigner_shaped(
            w.window_shape,
            SPIN * input.sites * input.orb,
            |a, b| sb.ret.block(sb.ret.idx(a, b)),
            t,
            w.window,
            w.nfft,
            input.dt,
        );
        for i in 0..input.sites * input.orb {
            if !orbs.is_empty() && !orbs.contains(&i) {
                continue;
            }
            for spin in 0..SPIN {
                let a = SPIN * i + spin;
                let (eps, height, z, re, im) = quasiparticle_cluster(&s, &sigma, a, w.omega_max);
                // the instantaneous block of the spin at the site-orbital
                let inst = input
                    .sigma_h
                    .get(t as usize)
                    .filter(|blocks| !blocks.is_empty())
                    .map_or(0.0, |blocks| blocks[0].get(a, a).re);
                rows.push(vec![
                    t as f64 * input.dt,
                    i as f64,
                    spin as f64,
                    eps,
                    height,
                    z,
                    re + inst,
                    im,
                ]);
            }
        }
    }
    (
        vec![
            "t", "site", "spin", "eps", "height", "Z", "ReSigma", "ImSigma",
        ],
        rows,
    )
}

/// The rows of `fdt_peaks.txt` and of `fdt.txt`: `# t eps height
/// occupation`, one row per peak of the spectra of a probe step
/// (`fdt_peaks`: the maxima of every diagonal element with the
/// occupation of the lesser component there); `# t T_eff mu n_fit`, the
/// least-squares temperature of the FDT over the resolvable peaks of
/// all the diagonal elements, one row per probe step. A probe step
/// without a determinable temperature is skipped: its number is in the
/// third value, and the second value is `None` when every probe step
/// is.
fn fdt_file_rows(
    input: &ObservableInput,
    w: &WignerSpec,
) -> Result<(Rows, Option<Rows>, Vec<i64>), RunError> {
    let mut peaks_rows = Vec::new();
    let mut rows = Vec::new();
    let mut failed = Vec::new();
    for &t in &w.t {
        let a = spectra(input, t, w.window, w.nfft, w.window_shape);
        let less: Vec<Vec<DenseMat>> = blocks(input)
            .iter()
            .map(|gb| {
                wigner_two_sided_shaped(
                    w.window_shape,
                    gb.size1,
                    |x, y, i, j| gb.get_less(x, y, i, j),
                    t,
                    w.window,
                    w.nfft,
                    input.dt,
                )
            })
            .collect();
        let peaks = fdt_peaks(&a, &less, w.omega_max);
        for peak in &peaks {
            peaks_rows.push(vec![
                t as f64 * input.dt,
                peak.eps,
                peak.height,
                peak.occupation,
            ]);
        }
        if let Ok((t_eff, mu, n_fit)) = effective_temperature(&peaks, input.beta, input.accuracy) {
            rows.push(vec![t as f64 * input.dt, t_eff, mu, n_fit as f64]);
        } else {
            failed.push(t);
        }
    }
    let all = !w.t.is_empty() && failed.len() == w.t.len();
    Ok((peaks_rows, (!all).then_some(rows), failed))
}

/// The rows of `continuity.txt`: `# t site residual`, the continuity
/// residual of every physical site of a cluster on every step.
fn continuity_file_rows(
    input: &ObservableInput,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(h) = input.h_phys else {
        return Err(RunError::Observable(
            "`continuity` is not defined for a lattice".to_string(),
        ));
    };
    Ok((
        vec!["t", "site", "residual"],
        continuity_series(
            input.g,
            h,
            input.sites,
            input.orb,
            input.nt,
            input.dt,
            input.order,
        ),
    ))
}

/// The instantaneous self-energy `Sigma^inst` of the k point `k`, the
/// spin `spin` and the site-orbital `orb` at the library step `t`: the
/// recorded Hartree-Fock block (the electronic part) plus the phonon
/// field `g_0 x`; zero when the run records neither.
fn instantaneous(input: &ObservableInput, t: i64, k: usize, spin: usize, orb: usize) -> f64 {
    let electronic = input
        .sigma_h
        .get(t as usize)
        .filter(|blocks| !blocks.is_empty())
        .map_or(0.0, |blocks| blocks[k * SPIN + spin].get(orb, orb).re);
    electronic + input.phonon_field.get(t as usize).copied().unwrap_or(0.0)
}

/// The rows of `self_energy.txt`: `# t k orb spin omega ReSigma ImSigma`,
/// the retarded self-energy
/// `Sigma^R (k, o, sigma, omega, t) = Sigma^inst (t) + Sigma~^R_dyn (t, omega)`
/// of the selected k points (every k point when `k` is absent),
/// site-orbitals (every one when `orbs` is absent) and spins at every
/// probe step: the instantaneous block of the probe step (the recorded
/// Hartree-Fock block, the phonon field `g_0 x` included) and the Wigner
/// transform of the retarded two-time part on the window of the
/// sub-table, one row per spin; on a cluster `# t site orb spin omega
/// ReSigma ImSigma` for its dense block (`cluster_self_energy_rows`).
fn self_energy_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let w = parameters(spec)?;
    let Some(lattice) = input.lattice else {
        return Ok(cluster_self_energy_rows(input, w, &spec.orbs));
    };
    let selected: Vec<usize> = if spec.ks.is_empty() {
        (0..lattice.nk()).collect()
    } else {
        spec.ks.clone()
    };
    let n_orb = lattice.n_site_orbitals();
    let orbitals: Vec<usize> = if spec.orbs.is_empty() {
        (0..n_orb).collect()
    } else {
        spec.orbs.clone()
    };
    let omegas = frequencies(w.nfft, input.dt);
    let mut rows = Vec::new();
    for &t in &w.t {
        let time = t as f64 * input.dt;
        for &k in &selected {
            assert!(
                k < lattice.nk(),
                "self_energy: the k point {k} is outside the {} k points of the model",
                lattice.nk()
            );
            for &o in &orbitals {
                assert!(
                    o < n_orb,
                    "self_energy: the site-orbital {o} is outside the {n_orb} site-orbitals of the model"
                );
                for spin in 0..SPIN {
                    let inst = instantaneous(input, t, k, spin, o);
                    let sb = input.sigma.get(KPointIdx(k), spin);
                    let sigma = wigner_elements_shaped(
                        w.window_shape,
                        n_orb,
                        &[(o, o)],
                        |a, b| sb.ret.block(sb.ret.idx(a, b)),
                        t,
                        w.window,
                        w.nfft,
                        input.dt,
                    );
                    for (p, &omega) in omegas.iter().enumerate() {
                        if within(omega, w.omega_max) {
                            let value = sigma[p].get(o, o);
                            rows.push(vec![
                                time,
                                k as f64,
                                o as f64,
                                spin as f64,
                                omega,
                                inst + value.re,
                                value.im,
                            ]);
                        }
                    }
                }
            }
        }
    }
    Ok((
        vec!["t", "k", "orb", "spin", "omega", "ReSigma", "ImSigma"],
        rows,
    ))
}

/// The rows of `self_energy.txt` of a cluster: `# t site orb spin omega
/// ReSigma ImSigma`, the retarded self-energy
/// `Sigma^R (i, sigma, omega, t) = Sigma^inst_{a a} (t) + Sigma~^R_{a a} (t, omega)`
/// with `a = 2 i + sigma` the spin-orbital of the site-orbital
/// `i = site * orb + orb`: the diagonal element of the instantaneous
/// block of the probe step and the Wigner transform of the diagonal
/// element of the retarded two-time part of the dense block on the
/// window of the sub-table, at every probe step, one row per
/// site-orbital of the selection `orbs` (every one when empty), spin and
/// frequency.
fn cluster_self_energy_rows(
    input: &ObservableInput,
    w: &WignerSpec,
    orbs: &[usize],
) -> (Vec<&'static str>, Vec<Vec<f64>>) {
    let sb = input.sigma.get(KPointIdx(0), 0);
    let n = input.sites * input.orb;
    let diagonal: Vec<(usize, usize)> = (0..SPIN * n).map(|a| (a, a)).collect();
    let omegas = frequencies(w.nfft, input.dt);
    let mut rows = Vec::new();
    for &t in &w.t {
        let time = t as f64 * input.dt;
        let sigma = wigner_elements_shaped(
            w.window_shape,
            SPIN * n,
            &diagonal,
            |a, b| sb.ret.block(sb.ret.idx(a, b)),
            t,
            w.window,
            w.nfft,
            input.dt,
        );
        for i in 0..n {
            if !orbs.is_empty() && !orbs.contains(&i) {
                continue;
            }
            for spin in 0..SPIN {
                let a = SPIN * i + spin;
                // the diagonal element of the instantaneous block
                let inst = input
                    .sigma_h
                    .get(t as usize)
                    .filter(|blocks| !blocks.is_empty())
                    .map_or(0.0, |blocks| blocks[0].get(a, a).re);
                for (p, &omega) in omegas.iter().enumerate() {
                    if within(omega, w.omega_max) {
                        let value = sigma[p].get(a, a);
                        rows.push(vec![
                            time,
                            (i / input.orb) as f64,
                            (i % input.orb) as f64,
                            spin as f64,
                            omega,
                            inst + value.re,
                            value.im,
                        ]);
                    }
                }
            }
        }
    }
    (
        vec!["t", "site", "orb", "spin", "omega", "ReSigma", "ImSigma"],
        rows,
    )
}

/// The rows of `tr_arpes.txt`: `# t k orb omega A`, the spin-summed
/// diagonal element `A_oo` of the spectral function of the selected k
/// points and site-orbitals at every probe step.
fn tr_arpes_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    if input.lattice.is_none() {
        return Err(RunError::Observable(
            "`tr_arpes` is not defined for a cluster".to_string(),
        ));
    }
    let w = parameters(spec)?;
    let mut rows = Vec::new();
    for &t in &w.t {
        // the spectra of the selected k points alone, the diagonal alone
        rows.extend(tr_arpes_rows_with(
            |k| {
                (0..SPIN)
                    .map(|spin| {
                        spectral_diagonal_shaped(
                            w.window_shape,
                            input.g.get(KPointIdx(k), spin),
                            t,
                            w.window,
                            w.nfft,
                            input.dt,
                        )
                    })
                    .collect()
            },
            input.g.n_points(),
            &spec.ks,
            &spec.orbs,
            t as f64 * input.dt,
            w.omega_max,
            |mat, o| mat.get(o, o).re,
        ));
    }
    Ok((vec!["t", "k", "orb", "omega", "A"], rows))
}

/// The photoemission intensities of the site-orbitals of a spin block
/// on the diagonal of one spectrum: `A (omega_k) [(o, o)]` is the
/// intensity `I` of the site-orbital `o` at the frequency `k`, for the
/// rows of `tr_pes.txt` through [`tr_arpes_rows_with`].
fn pes_diagonal(gb: &ContourGreen, t: i64, window: usize, nfft: usize, hstep: f64) -> Spectrum {
    let n_orb = gb.size1;
    let each: Vec<Spectrum> = (0..n_orb)
        .map(|o| pes_spectrum(|x, y| gb.get_less(x, y, o, o), t, window, nfft, hstep))
        .collect();
    let a = (0..nfft)
        .map(|p| {
            let mut mat = DenseMat::zeros(n_orb);
            for (o, s) in each.iter().enumerate() {
                mat.set(o, o, Complex::new(s.a[p].get(0, 0).re, 0.0));
            }
            mat
        })
        .collect();
    Spectrum {
        t_avg: each[0].t_avg,
        omega: each[0].omega.clone(),
        domega: each[0].domega,
        a,
    }
}

/// The rows of `tr_pes.txt`: `# t k orb omega I`, the spin sum of the
/// photoemission intensity `I_oo` of the selected k points and
/// site-orbitals at every probe step (`observables::pes_spectrum`, the
/// probe-weighted correlation function of the lesser component); on a
/// cluster `# t site orb omega I` for its dense block
/// (`cluster_pes_rows`).
fn tr_pes_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let w = parameters(spec)?;
    if input.lattice.is_none() {
        return Ok(cluster_pes_rows(input, w, &spec.orbs));
    }
    let mut rows = Vec::new();
    for &t in &w.t {
        // the intensities of the selected k points and site-orbitals alone
        rows.extend(tr_arpes_rows_with(
            |k| {
                (0..SPIN)
                    .map(|spin| {
                        pes_diagonal(
                            input.g.get(KPointIdx(k), spin),
                            t,
                            w.window,
                            w.nfft,
                            input.dt,
                        )
                    })
                    .collect()
            },
            input.g.n_points(),
            &spec.ks,
            &spec.orbs,
            t as f64 * input.dt,
            w.omega_max,
            |mat, o| mat.get(o, o).re,
        ));
    }
    Ok((vec!["t", "k", "orb", "omega", "I"], rows))
}

/// The rows of `tr_pes.txt` of a cluster: `# t site orb omega I`, the
/// spin sum `I_aa + I_(a+1)(a+1)` of the photoemission intensity of the
/// dense block at the site-orbital `i = site * orb + orb` (`a = 2 i`,
/// `pes_diagonal` on the block), within the cutoff, at every probe
/// step: one row per site-orbital of the selection `orbs` (every one
/// when empty) and frequency, the frequency innermost.
fn cluster_pes_rows(
    input: &ObservableInput,
    w: &WignerSpec,
    orbs: &[usize],
) -> (Vec<&'static str>, Vec<Vec<f64>>) {
    let mut rows = Vec::new();
    for &t in &w.t {
        let time = t as f64 * input.dt;
        let s = pes_diagonal(input.g.get(KPointIdx(0), 0), t, w.window, w.nfft, input.dt);
        for i in 0..input.sites * input.orb {
            if !orbs.is_empty() && !orbs.contains(&i) {
                continue;
            }
            let a = SPIN * i;
            for (p, &omega) in s.omega.iter().enumerate() {
                if within(omega, w.omega_max) {
                    let value: f64 = (0..SPIN)
                        .map(|sigma| s.a[p].get(a + sigma, a + sigma).re)
                        .sum();
                    rows.push(vec![
                        time,
                        (i / input.orb) as f64,
                        (i % input.orb) as f64,
                        omega,
                        value,
                    ]);
                }
            }
        }
    }
    (vec!["t", "site", "orb", "omega", "I"], rows)
}

/// The rows of `dos_t.txt`: `# t omega A`, the trace of the spectra at
/// every probe step, with the weight `1 / N` of a lattice (one spectrum
/// of weight `1` for a cluster); several orbitals per site are taken.
fn dos_t_file_rows(
    input: &ObservableInput,
    w: &WignerSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let weight = input.lattice.map_or(1.0, Lattice::weight);
    let mut rows = Vec::new();
    for &t in &w.t {
        let spectra = spectra(input, t, w.window, w.nfft, w.window_shape);
        rows.extend(dos_t_rows(
            &spectra,
            weight,
            t as f64 * input.dt,
            w.omega_max,
        ));
    }
    Ok((vec!["t", "omega", "A"], rows))
}

/// The rows of `phonon_occupation.txt`: `# t q n_ph`, the phonon number
/// of every mode at every step of a Holstein run.
fn phonon_occupation_file_rows(
    input: &ObservableInput,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(migdal) = input.phonons else {
        return Err(RunError::Observable(
            "`phonon_occupation` needs the phonon propagators of a Holstein model".to_string(),
        ));
    };
    let model = migdal.model();
    let mut rows = Vec::new();
    for tstp in 0..=input.nt {
        let t = tstp as f64 * input.dt;
        for q in 0..model.nq() {
            rows.push(vec![
                t,
                q as f64,
                if model.omega_driven() {
                    mode_occupation_driven(
                        tstp,
                        migdal.phonon_at(q),
                        model.omega_initial(q),
                        model.omega_at(q, t),
                        input.dt,
                    )
                } else {
                    mode_occupation(tstp, migdal.phonon_at(q), model.omega_initial(q), input.dt)
                },
            ]);
        }
    }
    Ok((vec!["t", "q", "n_ph"], rows))
}

/// The rows of `phonon_spectrum.txt`: `# t q omega A`, the spectral
/// function `- Im D~^R (omega) / pi` of every mode at every probe step,
/// in the order of the steps and of the modes.
fn phonon_spectrum_file_rows(
    input: &ObservableInput,
    w: &WignerSpec,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(migdal) = input.phonons else {
        return Err(RunError::Observable(
            "`phonon_spectrum` needs the phonon propagators of a Holstein model".to_string(),
        ));
    };
    let model = migdal.model();
    let mut rows = Vec::new();
    for &t in &w.t {
        let spectra: Vec<Spectrum> = (0..model.nq())
            .map(|q| {
                spectral_function_shaped(
                    w.window_shape,
                    migdal.phonon_at(q),
                    t,
                    w.window,
                    w.nfft,
                    input.dt,
                )
            })
            .collect();
        rows.extend(phonon_spectrum_rows(
            &spectra,
            t as f64 * input.dt,
            w.omega_max,
        ));
    }
    Ok((vec!["t", "q", "omega", "A"], rows))
}

/// The rows of `phonon_fluctuation.txt`: `# t q x2 p2`, the second
/// moments of the modes at every step of a Holstein run:
/// `x2 = i D_q^< (t, t)`, the contribution of the mode to `< X_R^2 >`,
/// and `p2 = < P_q P_{-q} > / Omega_q^2`; `phonon_number (x2, p2)` is
/// the `n_ph (q)` of `phonon_occupation.txt`.
fn phonon_fluctuation_file_rows(
    input: &ObservableInput,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(migdal) = input.phonons else {
        return Err(RunError::Observable(
            "`phonon_fluctuation` needs the phonon propagators of a Holstein model".to_string(),
        ));
    };
    let model = migdal.model();
    let mut rows = Vec::new();
    for tstp in 0..=input.nt {
        let t = tstp as f64 * input.dt;
        for q in 0..model.nq() {
            let omega = model.omega_initial(q);
            rows.push(vec![
                t,
                q as f64,
                migdal.fluctuation_at(tstp, q),
                momentum_fluctuation(tstp, migdal.phonon_at(q), input.dt) / (omega * omega),
            ]);
        }
    }
    Ok((vec!["t", "q", "x2", "p2"], rows))
}

/// The rows of `energy_terms` (`docs/acceptance/v2-contracts.md`, section
/// 12): the kinetic energy per k point of a lattice-type model
/// (`kinetic_k.txt`, `# t k e_kin`, the grid weight carried) or per site
/// of a cluster (`kinetic_site.txt`, `# t site e_kin`, the terms of a
/// bond split between its two ends), and the split of the potential
/// energy (`energy_split.txt`, `# t e_h e_corr`): `e_h = 1/2 Re Tr
/// [Sigma^HF rho]`, the Hartree-Fock part from the recorded
/// instantaneous self-energy (the Fock terms of the bonds and the
/// Kanamori terms included), and `e_corr = e_pot - e_h`; for
/// Hubbard-Holstein `e_pot` is the electronic part `e_U` alone. The
/// returned name and header are those of the kinetic file.
fn energy_terms_file_rows(
    input: &ObservableInput,
) -> Result<(Rows, &'static str, Vec<&'static str>, Rows), RunError> {
    let split = |e_h: f64, tstp: usize| vec![tstp as f64 * input.dt, e_h, input.e_pot[tstp] - e_h];
    if let Some(lattice) = input.lattice {
        let kinetic: Vec<Vec<f64>> = (0..=input.nt)
            .flat_map(|tstp| {
                let t = tstp as f64 * input.dt;
                kinetic_energy_k(tstp, lattice, input.g, input.a_field, input.dt)
                    .into_iter()
                    .enumerate()
                    .map(move |(k, e)| vec![t, k as f64, e])
            })
            .collect();
        let split: Vec<Vec<f64>> = (0..=input.nt)
            .map(|tstp| {
                split(
                    hf_potential_energy_k(tstp, lattice, input.g, &input.sigma_h[tstp as usize]),
                    tstp as usize,
                )
            })
            .collect();
        return Ok((kinetic, "kinetic_k.txt", vec!["t", "k", "e_kin"], split));
    }
    let Some(h) = input.h_phys else {
        return Err(RunError::Observable(
            "`energy_terms` needs the one-particle Hamiltonian of the cluster".to_string(),
        ));
    };
    let gb = input.g.get(KPointIdx(0), 0);
    let per = SPIN * input.orb;
    let kinetic: Vec<Vec<f64>> = (0..=input.nt)
        .flat_map(|tstp| {
            let t = tstp as f64 * input.dt;
            let rho = density_matrix(gb, tstp);
            kinetic_energy_site(h.block(tstp), &rho, input.sites, per)
                .into_iter()
                .enumerate()
                .map(move |(i, e)| vec![t, i as f64, e])
        })
        .collect();
    let split: Vec<Vec<f64>> = (0..=input.nt)
        .map(|tstp| {
            let rho = density_matrix(gb, tstp);
            split(
                hf_potential_energy(&input.sigma_h[tstp as usize][0], &rho),
                tstp as usize,
            )
        })
        .collect();
    Ok((
        kinetic,
        "kinetic_site.txt",
        vec!["t", "site", "e_kin"],
        split,
    ))
}

/// The rows of `optical_conductivity.txt` of a lattice-type model or of
/// a cluster (V11 of the v4 plan): `# t axis omega ReSigma ImSigma`, the
/// windowed optical response at the RPA level along every axis of the
/// observable at every probe step (`docs/acceptance/v2-contracts.md`,
/// section 9), the rows of the positive frequencies within the cutoff.
/// The Drude row (`omega = 0`, `ReSigma = 0`, `ImSigma = D = K`) is
/// written for the stationary free reference only: a lattice without
/// phonons, interaction, drive or pulse whose bands are mutually
/// decoupled, whose Kubo bubble vanishes. Any other run has the rows of
/// the windowed kernel itself and asserts no Drude weight; with
/// `drude = true` its unverified estimates of the time grid go to
/// `drude`, for the report (`docs/theory/optical.md`, section 6).
fn optical_conductivity_file_rows(
    input: &ObservableInput,
    spec: &ObservableSpec,
    drude: &mut Vec<DrudeEstimate>,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let w = parameters(spec)?;
    let default = OpticalSpec::default();
    let o = spec.optical.as_ref().unwrap_or(&default);
    let Some(kernel) = Kernel::of(input) else {
        return Err(RunError::Observable(
            "`optical_conductivity` needs a lattice or a cluster with its Hamiltonian".to_string(),
        ));
    };
    let integ = Integrator::new(input.order);
    // the stationary free reference: its Drude weight is the diamagnetic
    // term and its regular part vanishes
    let free = input.phonons.is_none()
        && input
            .lattice
            .is_some_and(|l| l.is_stationary_free() && l.has_decoupled_bands());
    let mut rows = Vec::new();
    for &axis in &o.axes {
        let k_term = |x: i64| kernel.diamagnetic(input, x, axis);
        let chi = |x: i64, m: i64| kernel.bubble(input, x, m, axis);
        for &t in &w.t {
            let response = |x: i64, s: i64| response_from(x, s, k_term, chi, input.dt, &integ);
            rows.extend(optical_step_rows(
                w,
                t,
                axis,
                input.dt,
                free.then(|| k_term(t)),
                response,
            ));
            if o.drude && !free {
                drude.push(drude_estimate_of(input, &kernel, &integ, t, axis));
            }
        }
    }
    Ok((vec!["t", "axis", "omega", "ReSigma", "ImSigma"], rows))
}

/// The rows of one probe step of the windowed response along the axis:
/// `(T h, axis, omega, Re sigma, Im sigma)` for the positive frequencies
/// within the cutoff, the Drude row first when its weight `drude_weight`
/// is known; `response (x, s)` returns the kernel for `x >= s`.
fn optical_step_rows(
    w: &WignerSpec,
    t: i64,
    axis: usize,
    dt: f64,
    drude_weight: Option<f64>,
    response: impl Fn(i64, i64) -> Complex,
) -> Vec<Vec<f64>> {
    let c = conductivity_shaped(
        w.window_shape,
        t,
        w.window,
        w.nfft,
        dt,
        drude_weight,
        response,
    );
    c.rows(dt)
        .into_iter()
        .filter(|row| within(row[1], w.omega_max))
        .map(|mut row| {
            row.insert(1, axis as f64);
            row
        })
        .collect()
}

/// The files of the conserving optical response, written after its probe
/// solves (`docs/theory/optical.md`, section 12; [`write_all`] leaves the
/// observable out): the samples of the probed kernel of every axis in
/// place of the bubble, at the probe steps and with the window of the
/// observable. `certified` names the stationary free reference with
/// decoupled bands, whose kernel is the analytic constant and whose Drude
/// row, the diamagnetic term, is written.
pub(super) fn write_probed(
    dir: &Path,
    observables: &Observables,
    kernels: &[ProbedKernel],
    dt: f64,
    certified: bool,
) -> Result<Vec<String>, RunError> {
    let mut files = Vec::new();
    for spec in &observables.list {
        let conserving = spec.kind == ObservableKind::OpticalConductivity
            && spec
                .optical
                .as_ref()
                .is_some_and(|o| o.response == Response::Conserving);
        if !conserving {
            continue;
        }
        let w = parameters(spec)?;
        let o = spec.optical.as_ref().unwrap();
        let mut rows = Vec::new();
        for &axis in &o.axes {
            let Some(kernel) = kernels.iter().find(|kernel| kernel.axis == axis) else {
                return Err(RunError::Observable(format!(
                    "`optical_conductivity` at the conserving level has no probed kernel along the axis {axis}"
                )));
            };
            for &t in &w.t {
                let response = |x: i64, s: i64| Complex::new(kernel.sample(x, s), 0.0);
                let drude_weight = certified.then(|| kernel.k_term[t as usize]);
                rows.extend(optical_step_rows(w, t, axis, dt, drude_weight, response));
            }
        }
        write_table(
            &dir.join(spec.kind.file()),
            &["t", "axis", "omega", "ReSigma", "ImSigma"],
            &rows,
        )?;
        files.push(spec.kind.file().to_string());
    }
    Ok(files)
}

/// The solved model of the optical kernel: the k points of a lattice
/// with the vector potential, or the dense block of a cluster with its
/// physical Hamiltonian.
enum Kernel<'a> {
    /// A lattice-type model.
    Lattice(&'a Lattice),

    /// A cluster with its physical one-particle Hamiltonian.
    Cluster(&'a Cluster, &'a TimeFunction),
}

impl<'a> Kernel<'a> {
    /// The kernel of the input; `None` when the input carries neither a
    /// lattice nor a cluster with its Hamiltonian.
    fn of(input: &'a ObservableInput<'a>) -> Option<Kernel<'a>> {
        if let Some(lattice) = input.lattice {
            return Some(Kernel::Lattice(lattice));
        }
        Some(Kernel::Cluster(input.cluster?, input.h_phys?))
    }

    /// The diamagnetic term at the step `tstp` along the axis.
    fn diamagnetic(&self, input: &ObservableInput, tstp: i64, axis: usize) -> f64 {
        match self {
            Kernel::Lattice(lattice) => {
                diamagnetic(tstp, lattice, input.g, input.a_field, input.dt, axis)
            }
            Kernel::Cluster(cluster, h_phys) => {
                cluster_diamagnetic(tstp, cluster, h_phys, input.g, axis)
            }
        }
    }

    /// The Kubo bubble at `(t, m)` along the axis.
    fn bubble(&self, input: &ObservableInput, t: i64, m: i64, axis: usize) -> Complex {
        match self {
            Kernel::Lattice(lattice) => {
                bubble(t, m, lattice, input.g, input.a_field, input.dt, axis)
            }
            Kernel::Cluster(cluster, h_phys) => {
                cluster_bubble(t, m, cluster, h_phys, input.g, axis)
            }
        }
    }
}

/// The unverified Drude estimate of a probe step along an axis: the
/// damping `eta = 1 / (T h)` and its half (`docs/theory/optical.md`,
/// section 6); their difference is a check of the stability in the
/// damping, not a convergence proof.
fn drude_estimate_of(
    input: &ObservableInput,
    kernel: &Kernel,
    integ: &Integrator,
    t: i64,
    axis: usize,
) -> DrudeEstimate {
    let eta = 1.0 / (t as f64 * input.dt);
    let k_term = kernel.diamagnetic(input, t, axis);
    let chi = |x: i64, m: i64| kernel.bubble(input, x, m, axis);
    DrudeEstimate {
        t,
        axis,
        eta,
        value: drude_estimate(t, k_term, chi, input.dt, eta, integ),
        half: drude_estimate(t, k_term, chi, input.dt, eta / 2.0, integ),
    }
}

/// The rows of `spin_density.txt`: `# t site orb spin n` for a cluster
/// (the dense block), `# t spin n` (the cell density per spin) for a
/// lattice-type model.
fn spin_density_rows(input: &ObservableInput) -> (Vec<&'static str>, Vec<Vec<f64>>) {
    let mut rows = Vec::new();
    if let Some(lattice) = input.lattice {
        for tstp in 0..=input.nt {
            for spin in 0..SPIN {
                let n: f64 = (0..lattice.nk())
                    .map(|k| occupation(tstp, input.g, k, spin))
                    .sum::<f64>()
                    * lattice.weight();
                rows.push(vec![tstp as f64 * input.dt, spin as f64, n]);
            }
        }
        return (vec!["t", "spin", "n"], rows);
    }
    for tstp in 0..=input.nt {
        let rho = density_matrix(input.g.get(KPointIdx(0), 0), tstp);
        for site in 0..input.sites {
            for orb in 0..input.orb {
                for spin in 0..SPIN {
                    let a = cluster_index(site, orb, input.orb, spin);
                    rows.push(vec![
                        tstp as f64 * input.dt,
                        site as f64,
                        orb as f64,
                        spin as f64,
                        spin_density(&rho, a),
                    ]);
                }
            }
        }
    }
    (vec!["t", "site", "orb", "spin", "n"], rows)
}

/// The rows of `double_occupancy.txt`: `# t site orb d` for a cluster,
/// `# t d` for a lattice-type model, the determinant of the `2 x 2` spin
/// block of the density matrix: the double occupancy of a determinant
/// state (Wick's theorem), the Hartree-Fock value and the one of a free
/// trajectory, not the one of a correlated trajectory, which is
/// `double_occupancy_total.txt` (`double_occupancy_total_rows`).
fn double_occupancy_rows(input: &ObservableInput) -> (Vec<&'static str>, Vec<Vec<f64>>) {
    if let Some(lattice) = input.lattice {
        let rows = (0..=input.nt)
            .map(|tstp| {
                vec![
                    tstp as f64 * input.dt,
                    cell_double_occupancy(tstp, lattice, input.g),
                ]
            })
            .collect();
        return (vec!["t", "d"], rows);
    }
    let mut rows = Vec::new();
    for tstp in 0..=input.nt {
        let rho = density_matrix(input.g.get(KPointIdx(0), 0), tstp);
        for i in 0..input.sites * input.orb {
            rows.push(vec![
                tstp as f64 * input.dt,
                (i / input.orb) as f64,
                (i % input.orb) as f64,
                double_occupancy(&rho, i),
            ]);
        }
    }
    (vec!["t", "site", "orb", "d"], rows)
}

/// Whether the list of observables asks for the total double
/// occupancy, which a model with a bond gets from the channel of the
/// interaction energy (`docs/theory/channels.md`, section 5).
pub(super) fn asks_total_double_occupancy(list: &[ObservableSpec]) -> bool {
    list.iter()
        .any(|spec| spec.kind == ObservableKind::DoubleOccupancyTotal)
}

/// The rows of `double_occupancy_total.txt`: `# t d_U` with the total
/// double occupancy of a correlated trajectory,
/// `d_U = sum_i < n_{i up} n_{i down} >`, at the steps where the on-site
/// couplings are a uniform, non-zero `U` (`Cluster::uniform_u`,
/// `Lattice::uniform_u`); a step with `U = 0` carries no row (the
/// quotient is undefined there). The interaction energy of the Hubbard
/// channel is the potential energy itself without a bond and comes from
/// the channel the approximation resolved with one
/// (`SelfEnergy::hubbard_channel`, `docs/theory/channels.md`).
fn double_occupancy_total_rows(input: &ObservableInput) -> Vec<Vec<f64>> {
    let channel = input.approximation.hubbard_channel();
    (0..=input.nt)
        .filter_map(|tstp| {
            let u = (input.uniform_u)(tstp as f64 * input.dt)?;
            let e_u = channel.map_or(input.e_pot[tstp as usize], |e_u| e_u[tstp as usize]);
            Some(vec![
                tstp as f64 * input.dt,
                double_occupancy_total(e_u, u)?,
            ])
        })
        .collect()
}

/// The rows of `momentum_density.txt`: `# t k spin n` for a
/// lattice-type model.
fn momentum_density_rows(
    input: &ObservableInput,
) -> Result<(Vec<&'static str>, Vec<Vec<f64>>), RunError> {
    let Some(lattice) = input.lattice else {
        return Err(RunError::Observable(
            "`momentum_density` is not defined for a cluster".to_string(),
        ));
    };
    let mut rows = Vec::new();
    for tstp in 0..=input.nt {
        for k in 0..lattice.nk() {
            for spin in 0..SPIN {
                rows.push(vec![
                    tstp as f64 * input.dt,
                    k as f64,
                    spin as f64,
                    occupation(tstp, input.g, k, spin),
                ]);
            }
        }
    }
    Ok((vec!["t", "k", "spin", "n"], rows))
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::env;
    use std::fs;
    use std::path::PathBuf;
    use std::process;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use kadanoffbaym::types::Contour;

    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::complex::Complex;

    use crate::config::{ObservableSpec, OpticalSpec, TwoParticleSpec, WignerSpec};
    use crate::driver::SolverContext;
    use crate::greens::{HamiltonianSet, SpinLayout};
    use crate::model::{Cluster, Coupling, Term};
    use crate::sigma::{AuxBasis, Auxiliary, SolveError};

    use crate::observables::{one_particle_block, total_kinetic_energy};

    static COUNTER: AtomicUsize = AtomicUsize::new(0);

    /// The approximation of the test inputs.
    static NO_AUXILIARIES: NoAuxiliaries = NoAuxiliaries;

    /// A vanishing vector potential on the KB steps of the tests.
    const ZERO_FIELD: [f64; 64] = [0.0; 64];

    /// A fresh directory under the system temp dir, unique per call.
    fn scratch() -> PathBuf {
        let dir = env::temp_dir().join(format!(
            "feynman-registry-{}-{}",
            process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// The observables with the single `kind` of the list and the
    /// Wigner parameters `w` (`None` for a kind without parameters).
    fn single(kind: ObservableKind, w: Option<WignerSpec>) -> Observables {
        Observables {
            list: vec![ObservableSpec {
                kind,
                wigner: w,
                pade: None,
                two_particle: None,
                equal_time: None,
                optical: None,
                ks: Vec::new(),
                orbs: Vec::new(),
            }],
        }
    }

    /// A free ring of `n` cells with the hopping `- 1` and `mu = 0.5`,
    /// solved on a grid of `nt` steps of `0.1`: the lattice, its Green's
    /// functions and the zero two-time self-energy.
    fn free_ring(n: usize, nt: i64) -> (Lattice, GreenSet, GreenSet) {
        let lattice = Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        let contour = Contour::new(nt, 8, 1, 1, nt as f64 * 0.1, 5.0);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for k in 0..lattice.nk() {
            for spin in 0..SPIN {
                let hb = one_particle_block(&lattice, k, spin, MATSUBARA, 0.1, 0.0);
                from_ham(g.get_mut(KPointIdx(k), spin), 0.5, &hb, 5.0, 0.1);
            }
        }
        let sigma = GreenSet::zeros(&contour, layout, lattice.nk());
        (lattice, g, sigma)
    }

    /// An approximation without entries and without auxiliary blocks:
    /// the input of the observables that need none of them.
    struct NoAuxiliaries;

    impl SelfEnergy for NoAuxiliaries {
        fn name(&self) -> &'static str {
            "none"
        }

        fn matsubara(
            &mut self,
            _: &SolverContext,
            _: &GreenSet,
            _: &mut GreenSet,
            _: &mut HamiltonianSet,
        ) -> Result<(), SolveError> {
            unreachable!("no entries")
        }

        fn start(
            &mut self,
            _: &SolverContext,
            _: &GreenSet,
            _: &mut GreenSet,
            _: &mut HamiltonianSet,
        ) -> Result<(), SolveError> {
            unreachable!("no entries")
        }

        fn step(
            &mut self,
            _: &SolverContext,
            _: i64,
            _: &GreenSet,
            _: &mut GreenSet,
            _: &mut HamiltonianSet,
        ) -> Result<(), SolveError> {
            unreachable!("no entries")
        }

        fn reset(&mut self) {}
    }

    /// The input of the registry of a lattice-type run at `beta = 5`.
    fn input_of<'a>(
        lattice: &'a Lattice,
        g: &'a GreenSet,
        sigma: &'a GreenSet,
        nt: i64,
    ) -> ObservableInput<'a> {
        ObservableInput {
            g,
            sigma,
            sigma_h: &[],
            nt,
            dt: 0.1,
            beta: 5.0,
            order: 4,
            accuracy: 0.0,
            sites: 1,
            orb: 1,
            lattice: Some(lattice),
            h_phys: None,
            cluster: None,
            phonons: None,
            a_field: &ZERO_FIELD,
            e_pot: &[],
            uniform_u: &|_| None,
            phonon_field: &[],
            approximation: &NO_AUXILIARIES,
        }
    }

    /// The Wigner parameters of the probe step `t` with the window 4.
    fn wigner_spec(t: i64) -> WignerSpec {
        WignerSpec {
            t: vec![t],
            window: 4,
            nfft: 64,
            omega_max: None,
            window_shape: WindowShape::Hann,
        }
    }

    /// No observable enabled: no file, no error.
    #[test]
    fn empty_list_writes_nothing() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let (files, total_rows, _, _) = write_all(
            &dir,
            &Observables::default(),
            &input_of(&lattice, &g, &sigma, 20),
        )
        .unwrap();
        assert!(files.is_empty());
        assert_eq!(total_rows, None);
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        let _ = fs::remove_dir_all(&dir);
    }

    /// A kind with a missing sub-table and the phonon kinds without a
    /// propagator fail the run and name themselves; the optical
    /// conductivity without a model is rejected.
    #[test]
    fn missing_input_is_an_error() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let input = input_of(&lattice, &g, &sigma, 20);
        let cluster = ObservableInput {
            lattice: None,
            a_field: &[],
            ..input_of(&lattice, &g, &sigma, 20)
        };
        let error = write_all(
            &dir,
            &single(ObservableKind::OpticalConductivity, Some(wigner_spec(10))),
            &cluster,
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "observable: `optical_conductivity` needs a lattice or a cluster with its Hamiltonian"
        );
        let error = write_all(&dir, &single(ObservableKind::Ldos, None), &input).unwrap_err();
        assert_eq!(error.to_string(), "observable: `ldos` needs its parameters");
        let error = write_all(
            &dir,
            &single(ObservableKind::PhononOccupation, None),
            &input,
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "observable: `phonon_occupation` needs the phonon propagators of a Holstein model"
        );
        let error = write_all(
            &dir,
            &single(ObservableKind::PhononSpectrum, Some(wigner_spec(5))),
            &input,
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "observable: `phonon_spectrum` needs the phonon propagators of a Holstein model"
        );
        let error = write_all(
            &dir,
            &single(ObservableKind::PhononFluctuation, None),
            &input,
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "observable: `phonon_fluctuation` needs the phonon propagators of a Holstein model"
        );
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        let _ = fs::remove_dir_all(&dir);
    }

    /// The rows of a file of the directory, without the header.
    fn rows_of(dir: &Path, name: &str) -> Vec<Vec<f64>> {
        fs::read_to_string(dir.join(name))
            .unwrap()
            .lines()
            .skip(1)
            .map(|line| {
                line.split_whitespace()
                    .map(|x| x.parse::<f64>().unwrap())
                    .collect()
            })
            .collect()
    }

    /// The energy terms of the free ring: `kinetic_k.txt` carries the
    /// kinetic energy per k point with the grid weight
    /// (`2 f (eps_k - mu) eps_k / 2`), the sum over the k points of a step
    /// is the kinetic energy of the cell, and the split of a vanishing
    /// potential energy is zero; the files come in the order of the
    /// report.
    #[test]
    fn energy_terms_of_a_free_ring() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let zeros: Vec<Vec<DenseMat>> = vec![vec![DenseMat::zeros(1); 2 * SPIN]; 21];
        let e_pot = vec![0.0; 21];
        let input = ObservableInput {
            sigma_h: &zeros,
            e_pot: &e_pot,
            ..input_of(&lattice, &g, &sigma, 20)
        };
        let (files, total_rows, _, _) =
            write_all(&dir, &single(ObservableKind::EnergyTerms, None), &input).unwrap();
        assert_eq!(total_rows, None);
        assert_eq!(files, ["kinetic_k.txt", "energy_split.txt"]);
        assert!(
            fs::read_to_string(dir.join("kinetic_k.txt"))
                .unwrap()
                .starts_with("# t k e_kin\n")
        );
        let f = |eps: f64| 1.0 / (1.0 + (5.0 * eps).exp());
        let kinetic = rows_of(&dir, "kinetic_k.txt");
        assert_eq!(kinetic.len(), 21 * 2);
        let mut worst = 0.0f64;
        for row in &kinetic {
            assert_eq!(row.len(), 3);
            let eps = if row[1] == 0.0 { -2.0 } else { 2.0 };
            let want = f(eps - 0.5) * eps;
            worst = worst.max((row[2] - want).abs());
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        for tstp in 0..=20i64 {
            let first = 2 * tstp as usize;
            let sum: f64 = kinetic[first..first + 2].iter().map(|r| r[2]).sum();
            let total = total_kinetic_energy(tstp, &lattice, &g, &ZERO_FIELD, 0.1);
            assert!((sum - total).abs() < 1e-12);
        }
        let split = rows_of(&dir, "energy_split.txt");
        assert_eq!(split.len(), 21);
        assert!(
            split
                .iter()
                .all(|row| row.len() == 3 && row[1] == 0.0 && row[2] == 0.0)
        );
        let _ = fs::remove_dir_all(&dir);
    }

    /// `optical_conductivity.txt` of the stationary free ring at the
    /// probe step 10 (V11: the column of the axis): the header, the Drude
    /// row `omega = 0` with `ReSigma = 0` and `ImSigma = D = K`, the
    /// diamagnetic term built here from the density matrices and the
    /// poles at `- 2` and `+ 2`, and a regular part vanishing on the `32`
    /// positive frequencies.
    #[test]
    fn optical_conductivity_of_a_free_ring() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let input = input_of(&lattice, &g, &sigma, 20);
        let (files, total_rows, _, _) = write_all(
            &dir,
            &single(ObservableKind::OpticalConductivity, Some(wigner_spec(10))),
            &input,
        )
        .unwrap();
        assert_eq!(total_rows, None);
        assert_eq!(files, ["optical_conductivity.txt"]);
        let text = fs::read_to_string(dir.join("optical_conductivity.txt")).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("# t axis omega ReSigma ImSigma"));
        let rows: Vec<Vec<f64>> = lines
            .map(|line| {
                line.split_whitespace()
                    .map(|x| x.parse::<f64>().unwrap())
                    .collect()
            })
            .collect();
        assert_eq!(rows.len(), 33);
        assert!(
            rows.iter()
                .all(|row| row.len() == 5 && row[0] == 1.0 && row[1] == 0.0)
        );
        // K = sum_{k sigma} w_k Re rho_{k sigma} (- eps_k), eps_k = - 2 cos k
        let mut k_term = 0.0;
        for k in 0..2 {
            let eps = if k == 0 { -2.0 } else { 2.0 };
            for spin in 0..SPIN {
                let rho = density_matrix(g.get(KPointIdx(k), spin), 10);
                k_term += 0.5 * rho.get(0, 0).re * (-eps);
            }
        }
        assert_eq!(rows[0][2], 0.0);
        assert_eq!(rows[0][3], 0.0);
        assert!(
            (rows[0][4] - k_term).abs() < 1e-13,
            "{} {k_term}",
            rows[0][4]
        );
        let most = rows[1..]
            .iter()
            .flat_map(|row| &row[3..])
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(most < 1e-12, "{most:.3e}");
        assert!(rows[1..].iter().all(|row| row[2] > 0.0));
        assert!(rows.windows(2).all(|w| w[0][2] < w[1][2]));
        let _ = fs::remove_dir_all(&dir);
    }

    /// The reference cell of `docs/theory/optical.md`, two sites of a
    /// cell with coupled bands, free at `mu = 0`: the lattice and its
    /// Green's functions on a grid of steps of `0.1` at `beta = 5`, with
    /// the zero two-time self-energy.
    fn reference_cell(nt: i64) -> (Lattice, GreenSet, GreenSet) {
        let lattice = Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0], vec![0.5]],
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-0.6),
            }],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        let contour = Contour::new(nt, 8, 1, 1, nt as f64 * 0.1, 5.0);
        let layout = SpinLayout::Diagonal { n_orb: 2 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for spin in 0..SPIN {
            let hb = one_particle_block(&lattice, 0, spin, MATSUBARA, 0.1, 0.0);
            from_ham(g.get_mut(KPointIdx(0), spin), 0.0, &hb, 5.0, 0.1);
        }
        let sigma = GreenSet::zeros(&contour, layout, lattice.nk());
        (lattice, g, sigma)
    }

    /// The optical conductivity of the observables `kind` with the axes
    /// and the Drude key of its sub-table, at the probe step 10.
    fn optical_with(axes: Vec<usize>, drude: bool) -> Observables {
        Observables {
            list: vec![ObservableSpec {
                kind: ObservableKind::OpticalConductivity,
                wigner: Some(wigner_spec(10)),
                pade: None,
                two_particle: None,
                equal_time: None,
                optical: Some(OpticalSpec {
                    axes,
                    drude,
                    ..OpticalSpec::default()
                }),
                ks: Vec::new(),
                orbs: Vec::new(),
            }],
        }
    }

    /// The reference cell of the theory, two coupled bands (V11): the
    /// stationary free lattice without decoupled bands has no Drude row,
    /// and `drude = true` gives one unverified estimate per probe step
    /// and axis in the registry; the free ring with its Drude row gives
    /// none.
    #[test]
    fn the_reference_cell_has_no_drude_row() {
        let dir = scratch();
        let (lattice, g, sigma) = reference_cell(20);
        let input = input_of(&lattice, &g, &sigma, 20);
        let (files, _, _, estimates) =
            write_all(&dir, &optical_with(vec![0], false), &input).unwrap();
        assert_eq!(files, ["optical_conductivity.txt"]);
        assert!(estimates.is_empty());
        let rows = rows_of(&dir, "optical_conductivity.txt");
        assert!(!rows.is_empty() && rows.iter().all(|row| row[2] > 0.0));
        // the estimates of the report: one per probe step and axis
        let (_, _, _, estimates) = write_all(&dir, &optical_with(vec![0], true), &input).unwrap();
        assert_eq!(estimates.len(), 1);
        let e = &estimates[0];
        assert_eq!((e.t, e.axis), (10, 0));
        assert!((e.eta - 1.0).abs() < 1e-15);
        assert!(e.value.is_finite() && e.half.is_finite());
        // the free ring keeps its Drude row: no estimate
        let (ring, g, sigma) = free_ring(2, 20);
        let input = input_of(&ring, &g, &sigma, 20);
        let (_, _, _, estimates) = write_all(&dir, &optical_with(vec![0], true), &input).unwrap();
        assert!(estimates.is_empty());
        let _ = fs::remove_dir_all(&dir);
    }

    /// A cluster through the registry gives the rows of the lattice of
    /// its Gamma point (V11, section 10): the free dimer cluster, whose
    /// hopping carries the key vector `0.5` of the reference cell, and
    /// the cell at its single k point; the two axes of the cluster give
    /// the rows of the first axis and those of the second.
    #[test]
    fn a_cluster_gives_the_rows_of_the_lattice_of_its_gamma_point() {
        let dir = scratch();
        let (lattice, g, sigma) = reference_cell(20);
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![(0, 1, Coupling::constant(-0.6))],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_bond_vectors(vec![vec![0.5]])
        .unwrap();
        let contour = Contour::new(20, 8, 1, 1, 2.0, 5.0);
        let h_phys = cluster.one_particle(&contour);
        let layout = SpinLayout::Dense { n_orb: 2 };
        let mut gc = GreenSet::zeros(&contour, layout, 1);
        let sigma_c = GreenSet::zeros(&contour, layout, 1);
        let hb = DenseMat::from_slice(4, 4, h_phys.block(MATSUBARA));
        from_ham(gc.get_mut(KPointIdx(0), 0), 0.0, &hb, 5.0, 0.1);
        let input = ObservableInput {
            g: &gc,
            sigma: &sigma_c,
            lattice: None,
            cluster: Some(&cluster),
            h_phys: Some(&h_phys),
            sites: 2,
            ..input_of(&lattice, &g, &sigma, 20)
        };
        write_all(
            &dir,
            &optical_with(vec![0], false),
            &input_of(&lattice, &g, &sigma, 20),
        )
        .unwrap();
        let rows_lattice = rows_of(&dir, "optical_conductivity.txt");
        write_all(&dir, &optical_with(vec![0], false), &input).unwrap();
        let rows_cluster = rows_of(&dir, "optical_conductivity.txt");
        assert_eq!(rows_lattice.len(), rows_cluster.len());
        let worst = rows_lattice
            .iter()
            .flatten()
            .zip(rows_cluster.iter().flatten())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        assert!(worst < 1e-12, "{worst:.3e}");
        // the two axes of the cluster
        write_all(&dir, &optical_with(vec![0, 1], false), &input).unwrap();
        let rows = rows_of(&dir, "optical_conductivity.txt");
        let n = rows_lattice.len();
        assert_eq!(rows.len(), 2 * n);
        assert!(rows[..n].iter().all(|row| row[1] == 0.0));
        assert!(rows[n..].iter().all(|row| row[1] == 1.0));
        let _ = fs::remove_dir_all(&dir);
    }

    /// The files of a free ring: the three tier-one files, the three
    /// spectroscopic ones and the FDT, with their headers and the number
    /// of their rows, in the order of the list; the free ring at
    /// `beta = 5` has `T_eff = 0.2`.
    #[test]
    fn files_of_a_free_ring() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let input = input_of(&lattice, &g, &sigma, 20);
        let of = |kind| ObservableSpec {
            kind,
            wigner: None,
            pade: None,
            two_particle: None,
            equal_time: None,
            optical: None,
            ks: Vec::new(),
            orbs: Vec::new(),
        };
        let with = |kind| ObservableSpec {
            kind,
            wigner: Some(wigner_spec(10)),
            pade: None,
            two_particle: None,
            equal_time: None,
            optical: None,
            ks: Vec::new(),
            orbs: Vec::new(),
        };
        let observables = Observables {
            list: vec![
                of(ObservableKind::SpinDensity),
                of(ObservableKind::DoubleOccupancy),
                of(ObservableKind::MomentumDensity),
                with(ObservableKind::Ldos),
                with(ObservableKind::Dos),
                with(ObservableKind::Quasiparticle),
                with(ObservableKind::FdtTemperature),
                with(ObservableKind::TrArpes),
                with(ObservableKind::DosTime),
            ],
        };
        let (files, total_rows, _, _) = write_all(&dir, &observables, &input).unwrap();
        assert_eq!(total_rows, None);
        assert_eq!(
            files,
            [
                "spin_density.txt",
                "double_occupancy.txt",
                "momentum_density.txt",
                "ldos.txt",
                "dos.txt",
                "quasiparticle.txt",
                "fdt.txt",
                "fdt_peaks.txt",
                "tr_arpes.txt",
                "dos_t.txt",
            ]
        );
        let text = fs::read_to_string(dir.join("spin_density.txt")).unwrap();
        assert!(text.starts_with("# t spin n\n"));
        assert_eq!(text.lines().count() - 1, 2 * 21);
        let text = fs::read_to_string(dir.join("double_occupancy.txt")).unwrap();
        assert!(text.starts_with("# t d\n"));
        assert_eq!(text.lines().count() - 1, 21);
        let text = fs::read_to_string(dir.join("momentum_density.txt")).unwrap();
        assert!(text.starts_with("# t k spin n\n"));
        assert_eq!(text.lines().count() - 1, 2 * 2 * 21);
        let text = fs::read_to_string(dir.join("ldos.txt")).unwrap();
        assert!(text.starts_with("# t omega orb A\n"));
        assert_eq!(text.lines().count() - 1, 64);
        let text = fs::read_to_string(dir.join("dos.txt")).unwrap();
        assert!(text.starts_with("# t omega A\n"));
        assert_eq!(text.lines().count() - 1, 64);
        let text = fs::read_to_string(dir.join("quasiparticle.txt")).unwrap();
        assert!(text.starts_with("# t k orb spin Z ReSigma ImSigma\n"));
        assert_eq!(text.lines().count() - 1, 4);
        // the free ring: Z = 1 and no self-energy at every peak
        for line in text.lines().skip(1) {
            let cells: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect();
            assert_eq!(cells[4], 1.0);
            assert_eq!(cells[5], 0.0);
            assert_eq!(cells[6], 0.0);
        }
        let text = fs::read_to_string(dir.join("fdt.txt")).unwrap();
        assert!(text.starts_with("# t T_eff mu n_fit\n"));
        assert_eq!(text.lines().count() - 1, 1);
        let cells: Vec<f64> = text
            .lines()
            .nth(1)
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse::<f64>().unwrap())
            .collect();
        // the energies of the peaks are grid points: the temperature is
        // recovered to the bias of the grid
        assert_eq!(cells[0], 1.0);
        assert!((cells[1] - 0.2).abs() <= 0.05, "{cells:?}");
        assert_eq!(cells[3], 4.0);
        // the time-resolved spectrum of the two k points at the probe step
        // 10: the peaks at - 2.5 and 1.5 within one frequency spacing
        let text = fs::read_to_string(dir.join("tr_arpes.txt")).unwrap();
        assert!(text.starts_with("# t k orb omega A\n"));
        assert_eq!(text.lines().count() - 1, 2 * 64);
        let mut peaks = [(f64::NAN, f64::NEG_INFINITY); 2];
        for line in text.lines().skip(1) {
            let cells: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect();
            assert_eq!(cells[0], 1.0);
            let k = cells[1] as usize;
            if cells[4] > peaks[k].1 {
                peaks[k] = (cells[3], cells[4]);
            }
        }
        assert!(
            (peaks[0].0 + 2.5).abs() <= 0.5 && (peaks[1].0 - 1.5).abs() <= 0.5,
            "{peaks:?}"
        );
        // the k-summed spectrum at the probe step 10
        let text = fs::read_to_string(dir.join("dos_t.txt")).unwrap();
        assert!(text.starts_with("# t omega A\n"));
        assert_eq!(text.lines().count() - 1, 64);
        for line in text.lines().skip(1) {
            let cells: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect();
            assert_eq!(cells.len(), 3);
            assert_eq!(cells[0], 1.0);
        }
        let _ = fs::remove_dir_all(&dir);
    }

    /// The total double occupancy: the rows are the steps with a uniform,
    /// non-zero `U`, `d_U = e_pot / U`; without such a step no file is
    /// written and the count is zero.
    #[test]
    fn double_occupancy_total_rows_and_file() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let e_pot: Vec<f64> = (0..=20).map(|i| 0.5 + 0.01 * i as f64).collect();
        let input = ObservableInput {
            e_pot: &e_pot,
            uniform_u: &|t| (t >= 0.05).then_some(2.0),
            ..input_of(&lattice, &g, &sigma, 20)
        };
        let observables = single(ObservableKind::DoubleOccupancyTotal, None);
        let (files, rows, _, _) = write_all(&dir, &observables, &input).unwrap();
        assert_eq!(files, ["double_occupancy_total.txt"]);
        assert_eq!(rows, Some(20));
        let text = fs::read_to_string(dir.join("double_occupancy_total.txt")).unwrap();
        assert!(text.starts_with("# t d_U\n"));
        assert_eq!(text.lines().count() - 1, 20);
        let first: Vec<f64> = text
            .lines()
            .nth(1)
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(first[0], 0.1);
        assert!((first[1] - 0.255).abs() < 1e-15, "{first:?}");
        let _ = fs::remove_dir_all(&dir);
        // `U = 0` at every step: no file, the count is zero
        let dir = scratch();
        let input = ObservableInput {
            uniform_u: &|_| None,
            ..input
        };
        let (files, rows, _, _) = write_all(&dir, &observables, &input).unwrap();
        assert!(files.is_empty());
        assert_eq!(rows, Some(0));
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        let _ = fs::remove_dir_all(&dir);
    }

    /// The self-energy spectrum and the quasiparticle rows carry the
    /// instantaneous block: with the blocks `c_t I` on the free ring and
    /// the phonon field `f_t` the two-time part vanishes, so
    /// `ReSigma = c_t + f_t` at every frequency, k point and spin and
    /// `ImSigma = 0`; the quasiparticle rows carry the same block at the
    /// An approximation without entries that keeps the auxiliary blocks
    /// of the tests: one per element of its lists, in their order.
    struct WithAuxiliaries {
        greens: Vec<ContourGreen>,
        quantities: Vec<AuxQuantity>,
        channels: Vec<Option<AuxChannel>>,
        qs: Vec<Option<usize>>,
        spins: Vec<Option<usize>>,
    }

    impl SelfEnergy for WithAuxiliaries {
        fn name(&self) -> &'static str {
            "auxiliaries"
        }

        fn matsubara(
            &mut self,
            _: &SolverContext,
            _: &GreenSet,
            _: &mut GreenSet,
            _: &mut HamiltonianSet,
        ) -> Result<(), SolveError> {
            unreachable!("no entries")
        }

        fn start(
            &mut self,
            _: &SolverContext,
            _: &GreenSet,
            _: &mut GreenSet,
            _: &mut HamiltonianSet,
        ) -> Result<(), SolveError> {
            unreachable!("no entries")
        }

        fn step(
            &mut self,
            _: &SolverContext,
            _: i64,
            _: &GreenSet,
            _: &mut GreenSet,
            _: &mut HamiltonianSet,
        ) -> Result<(), SolveError> {
            unreachable!("no entries")
        }

        fn reset(&mut self) {}

        fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
            self.greens
                .iter()
                .zip(self.quantities.iter())
                .zip(self.channels.iter())
                .zip(self.qs.iter())
                .zip(self.spins.iter())
                .map(|((((green, &quantity), &channel), &q), &spin)| {
                    Auxiliary::new(quantity, channel, q, spin, AuxBasis::SpinOrbital, green)
                })
                .collect()
        }
    }

    /// `n` auxiliary blocks of `2 x 2` on `nt` steps whose lesser
    /// component on the equal-time diagonal is `(100 a + 10 i + j) + i t`
    /// for the block `a` and the element `(i, j)`: the element is set
    /// apart by its real part and the step by its imaginary part.
    fn blocks_of(n: usize, nt: i64) -> Vec<ContourGreen> {
        let contour = Contour::new(nt, 4, 2, 2, nt as f64 * 0.1, 5.0);
        (0..n)
            .map(|a| {
                let mut green = ContourGreen::zeros(&contour);
                for t in 0..=nt {
                    for i in 0..2 {
                        for j in 0..2 {
                            let value = Complex::new((100 * a + 10 * i + j) as f64, t as f64);
                            green.less.block_mut(green.less.idx(t, t))[i * 2 + j] = value;
                        }
                    }
                }
                green
            })
            .collect()
    }

    /// The `equal_time` selection of the channels, the q points and the
    /// elements for the quantity `chi`.
    fn equal_time_selection(
        channels: Vec<AuxChannel>,
        qs: Vec<usize>,
        elements: Vec<(usize, usize)>,
    ) -> ObservableSpec {
        ObservableSpec {
            kind: ObservableKind::EqualTime,
            wigner: None,
            pade: None,
            two_particle: None,
            equal_time: Some(TwoParticleSpec {
                quantities: vec![AuxQuantity::Chi],
                channels,
                qs,
                elements,
            }),
            optical: None,
            ks: Vec::new(),
            orbs: Vec::new(),
        }
    }

    /// `n` blocks of the density channel of a cluster.
    fn approximation_of(n: usize, nt: i64) -> WithAuxiliaries {
        WithAuxiliaries {
            greens: blocks_of(n, nt),
            quantities: vec![AuxQuantity::Chi; n],
            channels: vec![Some(AuxChannel::Gw); n],
            qs: vec![None; n],
            spins: vec![None; n],
        }
    }

    /// V20 (c) of the v5 plan: the rows of `equal_time.txt` are the
    /// elements of the lesser component of the auxiliary blocks on the
    /// equal-time diagonal; the header of a cluster; the steps first,
    /// then the blocks in the order of the approximation, then the
    /// diagonal elements; the quantity `screened` has no row; `elements`
    /// selects the elements; a channel the approximation does not keep
    /// and an element outside the block are errors.
    #[test]
    fn equal_time_rows_are_the_elements_of_the_blocks() {
        const NT: i64 = 3;
        let (lattice, g, sigma) = free_ring(1, NT);
        let mut approximation = approximation_of(3, NT);
        // the third block is the screened interaction: no row
        approximation.quantities[2] = AuxQuantity::Screened;
        let spec = equal_time_selection(vec![AuxChannel::Gw], Vec::new(), Vec::new());
        let input = ObservableInput {
            approximation: &approximation,
            lattice: None,
            ..input_of(&lattice, &g, &sigma, NT)
        };
        let (header, rows) = equal_time_file_rows(&input, &spec).unwrap();
        assert_eq!(header, ["t", "quantity", "channel", "i", "j", "re", "im"]);
        assert_eq!(rows.len(), 2 * 2 * (NT + 1) as usize);
        let mut expected = Vec::new();
        for a in 0..2 {
            for t in 0..=NT {
                for i in 0..2 {
                    expected.push(vec![
                        t as f64 * 0.1,
                        0.0,
                        0.0,
                        i as f64,
                        i as f64,
                        (100 * a + 11 * i) as f64,
                        t as f64,
                    ]);
                }
            }
        }
        assert_eq!(rows, expected);
        // the element `(1, 0)` of the two blocks
        let spec = equal_time_selection(vec![AuxChannel::Gw], Vec::new(), vec![(1, 0)]);
        let (_, rows) = equal_time_file_rows(&input, &spec).unwrap();
        assert_eq!(rows.len(), 2 * (NT + 1) as usize);
        assert_eq!(rows[0], vec![0.0, 0.0, 0.0, 1.0, 0.0, 10.0, 0.0]);
        assert_eq!(
            rows[(NT + 1) as usize],
            vec![0.0, 0.0, 0.0, 1.0, 0.0, 110.0, 0.0]
        );
        // a channel the approximation does not keep
        let spec = equal_time_selection(vec![AuxChannel::Spin], Vec::new(), Vec::new());
        let error = equal_time_file_rows(&input, &spec).unwrap_err().to_string();
        assert_eq!(
            error,
            "observable: `equal_time`: the approximation keeps no block of the selection"
        );
        // an element outside the 2 x 2 block
        let spec = equal_time_selection(vec![AuxChannel::Gw], Vec::new(), vec![(2, 0)]);
        let error = equal_time_file_rows(&input, &spec).unwrap_err().to_string();
        assert_eq!(
            error,
            "observable: `equal_time`: the element (2, 0) is outside the 2 x 2 block of `chi` of the `gw` channel"
        );
    }

    /// V20 (c) of the v5 plan: the header of a lattice-type model carries
    /// the q point and the spin; the selection of the q points keeps
    /// their blocks.
    #[test]
    fn equal_time_rows_of_a_lattice() {
        const NT: i64 = 2;
        let (lattice, g, sigma) = free_ring(2, NT);
        let mut approximation = approximation_of(4, NT);
        approximation.qs = vec![Some(0), Some(1), Some(0), Some(1)];
        approximation.spins = vec![Some(0), Some(0), Some(1), Some(1)];
        let spec = equal_time_selection(vec![AuxChannel::Gw], vec![1], Vec::new());
        let input = ObservableInput {
            approximation: &approximation,
            ..input_of(&lattice, &g, &sigma, NT)
        };
        let (header, rows) = equal_time_file_rows(&input, &spec).unwrap();
        assert_eq!(
            header,
            [
                "t", "quantity", "channel", "q", "spin", "i", "j", "re", "im"
            ]
        );
        // the blocks `q = 1` of spin 0 (`a = 1`) and of spin 1 (`a = 3`)
        assert_eq!(rows.len(), 2 * 2 * (NT + 1) as usize);
        assert_eq!(rows[0], vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 100.0, 0.0]);
        assert_eq!(
            rows[2 * (NT + 1) as usize],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 300.0, 0.0]
        );
    }

    /// peak with `Z = 1`.
    #[test]
    fn self_energy_carries_the_instantaneous_part() {
        let dir = scratch();
        let (lattice, g, sigma) = free_ring(2, 20);
        let block = |t: usize| {
            let mut m = DenseMat::zeros(1);
            m.set(0, 0, Complex::new(0.3 + 0.01 * t as f64, 0.0));
            vec![m; 2 * SPIN]
        };
        let blocks: Vec<Vec<DenseMat>> = (0..=20).map(block).collect();
        let phonon_field: Vec<f64> = (0..=20).map(|t| -0.2 * t as f64 / 20.0).collect();
        let input = ObservableInput {
            sigma_h: &blocks,
            phonon_field: &phonon_field,
            ..input_of(&lattice, &g, &sigma, 20)
        };
        let spec = |kind: ObservableKind, t: Vec<i64>| ObservableSpec {
            kind,
            wigner: Some(WignerSpec {
                t,
                window: 4,
                nfft: 64,
                omega_max: None,
                window_shape: WindowShape::Hann,
            }),
            pade: None,
            two_particle: None,
            equal_time: None,
            optical: None,
            ks: Vec::new(),
            orbs: Vec::new(),
        };
        let observables = Observables {
            list: vec![
                spec(ObservableKind::SelfEnergy, vec![10, 12]),
                spec(ObservableKind::Quasiparticle, vec![10]),
            ],
        };
        let (files, total_rows, _, _) = write_all(&dir, &observables, &input).unwrap();
        assert_eq!(total_rows, None);
        assert_eq!(files, ["self_energy.txt", "quasiparticle.txt"]);
        let text = fs::read_to_string(dir.join("self_energy.txt")).unwrap();
        assert!(text.starts_with("# t k orb spin omega ReSigma ImSigma\n"));
        let rows = rows_of(&dir, "self_energy.txt");
        assert_eq!(rows.len(), 2 * 2 * SPIN * 64);
        let expected = |t: usize| 0.3 + 0.01 * t as f64 - 0.2 * t as f64 / 20.0;
        for row in &rows {
            assert_eq!(row.len(), 7);
            let t = (row[0] * 10.0).round() as usize;
            assert!((row[5] - expected(t)).abs() < 1e-15, "{row:?}");
            assert_eq!(row[6], 0.0);
        }
        let rows = rows_of(&dir, "quasiparticle.txt");
        assert_eq!(rows.len(), 4);
        for row in &rows {
            assert_eq!(row[4], 1.0);
            assert!((row[5] - expected(10)).abs() < 1e-15, "{row:?}");
            assert_eq!(row[6], 0.0);
        }
        let _ = fs::remove_dir_all(&dir);
    }
}
