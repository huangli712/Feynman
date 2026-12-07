//
// Project : QuYuan (曲院)
// File    : src/config/observables.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the typed [observables] table of the v2 contract
//

//! The typed `[observables]` table (`docs/acceptance/v2-contracts.md`,
//! section 2): the names of the observables, the Wigner parameters of
//! the spectroscopic ones and the k points of `tr_arpes`. The table is
//! absent by default; nothing is enabled then. The ranges that depend
//! on the solver grid and on the model (`window <= t <= nt - window`,
//! `k < nk`, the support of a model and the single-orbital condition)
//! are checked by `typed::resolve` once the presets are merged.

use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::io::fmt_g17;

use crate::config::Model;
use crate::config::value::{Diag, Entry, Table, Value};

use crate::config::value::join_path;

/// One observable of `[observables]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ObservableKind {
    /// `spin_density`: the spin-resolved densities.
    SpinDensity,

    /// `double_occupancy`: the Wick double occupancy.
    DoubleOccupancy,

    /// `double_occupancy_total`: the total double occupancy of a
    /// correlated trajectory, `E_U / U`.
    DoubleOccupancyTotal,

    /// `momentum_density`: the occupation of every k point and spin.
    MomentumDensity,

    /// `continuity`: the continuity residual of a cluster.
    Continuity,

    /// `ldos`: the local spectral function at one probe step.
    Ldos,

    /// `dos`: the trace of the spectral function at one probe step.
    Dos,

    /// `quasiparticle`: `Z`, `Re Sigma` and `Im Sigma` at the spectral peak.
    Quasiparticle,

    /// `fdt_temperature`: the effective temperature of the FDT.
    FdtTemperature,

    /// `tr_arpes`: the time-resolved spectral function `A(k, omega, t)`.
    TrArpes,

    /// `dos_t`: the time-resolved density of states.
    DosTime,

    /// `phonon_occupation`: the phonon number per mode.
    PhononOccupation,

    /// `phonon_spectrum`: the phonon spectral function per mode.
    PhononSpectrum,

    /// `optical_conductivity`: the RPA optical conductivity.
    OpticalConductivity,

    /// `phonon_fluctuation`: the second moments `x2` and `p2` of every
    /// phonon mode.
    PhononFluctuation,

    /// `energy_terms`: the kinetic energy per k point or per site, and
    /// the potential energy split into its Hartree-Fock part and its
    /// correlation part.
    EnergyTerms,

    /// `self_energy`: the retarded self-energy per k point, the
    /// instantaneous block and the Wigner transform of the two-time part.
    SelfEnergy,

    /// `tr_pes`: the photoemission intensity `I (k, omega, t)`, the
    /// probe-weighted correlation function of the lesser component.
    TrPes,
}

impl ObservableKind {
    /// Every observable, in the order of the contract.
    pub const ALL: [ObservableKind; 18] = [
        ObservableKind::SpinDensity,
        ObservableKind::DoubleOccupancy,
        ObservableKind::DoubleOccupancyTotal,
        ObservableKind::MomentumDensity,
        ObservableKind::Continuity,
        ObservableKind::Ldos,
        ObservableKind::Dos,
        ObservableKind::Quasiparticle,
        ObservableKind::FdtTemperature,
        ObservableKind::TrArpes,
        ObservableKind::DosTime,
        ObservableKind::PhononOccupation,
        ObservableKind::PhononSpectrum,
        ObservableKind::OpticalConductivity,
        ObservableKind::PhononFluctuation,
        ObservableKind::EnergyTerms,
        ObservableKind::SelfEnergy,
        ObservableKind::TrPes,
    ];

    /// Name in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            ObservableKind::SpinDensity => "spin_density",
            ObservableKind::DoubleOccupancy => "double_occupancy",
            ObservableKind::DoubleOccupancyTotal => "double_occupancy_total",
            ObservableKind::MomentumDensity => "momentum_density",
            ObservableKind::Continuity => "continuity",
            ObservableKind::Ldos => "ldos",
            ObservableKind::Dos => "dos",
            ObservableKind::Quasiparticle => "quasiparticle",
            ObservableKind::FdtTemperature => "fdt_temperature",
            ObservableKind::TrArpes => "tr_arpes",
            ObservableKind::DosTime => "dos_t",
            ObservableKind::PhononOccupation => "phonon_occupation",
            ObservableKind::PhononSpectrum => "phonon_spectrum",
            ObservableKind::OpticalConductivity => "optical_conductivity",
            ObservableKind::PhononFluctuation => "phonon_fluctuation",
            ObservableKind::EnergyTerms => "energy_terms",
            ObservableKind::SelfEnergy => "self_energy",
            ObservableKind::TrPes => "tr_pes",
        }
    }

    /// Observable with this name, if any.
    pub fn from_name(name: &str) -> Option<ObservableKind> {
        ObservableKind::ALL
            .into_iter()
            .find(|kind| kind.name() == name)
    }

    /// The file of the observable, relative to the output directory (the
    /// file common to the models for `energy_terms`, whose kinetic file
    /// is `kinetic_k.txt` or `kinetic_site.txt`).
    pub fn file(self) -> &'static str {
        match self {
            ObservableKind::SpinDensity => "spin_density.txt",
            ObservableKind::DoubleOccupancy => "double_occupancy.txt",
            ObservableKind::DoubleOccupancyTotal => "double_occupancy_total.txt",
            ObservableKind::MomentumDensity => "momentum_density.txt",
            ObservableKind::Continuity => "continuity.txt",
            ObservableKind::Ldos => "ldos.txt",
            ObservableKind::Dos => "dos.txt",
            ObservableKind::Quasiparticle => "quasiparticle.txt",
            ObservableKind::FdtTemperature => "fdt.txt",
            ObservableKind::TrArpes => "tr_arpes.txt",
            ObservableKind::DosTime => "dos_t.txt",
            ObservableKind::PhononOccupation => "phonon_occupation.txt",
            ObservableKind::PhononSpectrum => "phonon_spectrum.txt",
            ObservableKind::OpticalConductivity => "optical_conductivity.txt",
            ObservableKind::PhononFluctuation => "phonon_fluctuation.txt",
            ObservableKind::EnergyTerms => "energy_split.txt",
            ObservableKind::SelfEnergy => "self_energy.txt",
            ObservableKind::TrPes => "tr_pes.txt",
        }
    }

    /// Whether the observable takes the sub-table
    /// `[observables.<name>]`.
    pub fn has_parameters(self) -> bool {
        !matches!(
            self,
            ObservableKind::SpinDensity
                | ObservableKind::DoubleOccupancy
                | ObservableKind::DoubleOccupancyTotal
                | ObservableKind::MomentumDensity
                | ObservableKind::Continuity
                | ObservableKind::PhononOccupation
                | ObservableKind::PhononFluctuation
                | ObservableKind::EnergyTerms
        )
    }

    /// Whether `t` is an array of probe steps (`true`) or a single step.
    pub fn takes_t_array(self) -> bool {
        matches!(
            self,
            ObservableKind::FdtTemperature
                | ObservableKind::TrArpes
                | ObservableKind::DosTime
                | ObservableKind::OpticalConductivity
                | ObservableKind::PhononSpectrum
                | ObservableKind::SelfEnergy
                | ObservableKind::TrPes
        )
    }

    /// Whether `k` selects the k points.
    pub fn takes_k(self) -> bool {
        matches!(
            self,
            ObservableKind::TrArpes | ObservableKind::SelfEnergy | ObservableKind::TrPes
        )
    }

    /// The smallest window: `2` for the phonon spectrum, whose
    /// retarded propagator vanishes at equal times, `1` otherwise.
    pub fn min_window(self) -> i64 {
        if self == ObservableKind::PhononSpectrum {
            2
        } else {
            1
        }
    }

    /// The smallest padded length for the window: `2 (window + 1)` on
    /// the relative times `2 s hstep`; `4 window + 2` for the
    /// photoemission intensity, whose correlation function is sampled on
    /// every step, `tau_j = j hstep` with `j = - 2 window ..= 2 window`.
    pub fn min_nfft(self, window: i64) -> i64 {
        if self == ObservableKind::TrPes {
            4 * window + 2
        } else {
            2 * (window + 1)
        }
    }

    /// Whether the observable is defined for the model.
    pub fn supports(self, model: Model) -> bool {
        // the total double occupancy: the electron tables with the on-site
        // `U` alone (the phonon tables carry the Migdal energy)
        let total = self == ObservableKind::DoubleOccupancyTotal
            && matches!(model, Model::Cluster | Model::Lattice);
        // the energy terms: the electron tables (the phonon table carries
        // no instantaneous self-energy to split the potential energy with)
        let terms = self == ObservableKind::EnergyTerms
            && matches!(
                model,
                Model::Cluster | Model::Kanamori | Model::Lattice | Model::HubbardHolstein
            );
        match model {
            Model::Cluster | Model::Kanamori => {
                total
                    || terms
                    || matches!(
                        self,
                        ObservableKind::SpinDensity
                            | ObservableKind::DoubleOccupancy
                            | ObservableKind::Continuity
                            | ObservableKind::Ldos
                            | ObservableKind::Dos
                            | ObservableKind::Quasiparticle
                            | ObservableKind::FdtTemperature
                            | ObservableKind::DosTime
                    )
            }
            Model::Lattice => total || terms || (self.on_lattice() && self.has_no_phonons()),
            Model::Holstein => self.on_lattice() && self != ObservableKind::DoubleOccupancy,
            Model::HubbardHolstein => terms || self.on_lattice(),
        }
    }

    /// Whether the observable needs a single orbital on the model: the
    /// momentum-resolved spectra (`tr_arpes`, `self_energy`, `tr_pes`),
    /// whose files have no orbital column, and `quasiparticle` on a
    /// lattice-type model (the file of a cluster is per site-orbital).
    /// `dos_t` takes the trace and `optical_conductivity` the full bubble
    /// of the cell orbitals, so they take several orbitals per site.
    pub fn needs_single_orbital(self, model: Model) -> bool {
        match self {
            ObservableKind::TrArpes | ObservableKind::SelfEnergy | ObservableKind::TrPes => true,
            ObservableKind::Quasiparticle => matches!(
                model,
                Model::Lattice | Model::Holstein | Model::HubbardHolstein
            ),
            _ => false,
        }
    }

    /// The observables of the lattice-type models.
    fn on_lattice(self) -> bool {
        matches!(
            self,
            ObservableKind::SpinDensity
                | ObservableKind::DoubleOccupancy
                | ObservableKind::MomentumDensity
                | ObservableKind::Ldos
                | ObservableKind::Dos
                | ObservableKind::Quasiparticle
                | ObservableKind::FdtTemperature
                | ObservableKind::TrArpes
                | ObservableKind::DosTime
                | ObservableKind::PhononOccupation
                | ObservableKind::PhononSpectrum
                | ObservableKind::PhononFluctuation
                | ObservableKind::OpticalConductivity
                | ObservableKind::SelfEnergy
                | ObservableKind::TrPes
        )
    }

    /// Whether the observable is none of the phonon ones.
    fn has_no_phonons(self) -> bool {
        !matches!(
            self,
            ObservableKind::PhononOccupation
                | ObservableKind::PhononSpectrum
                | ObservableKind::PhononFluctuation
        )
    }
}

/// The Wigner parameters of a spectroscopic observable.
#[derive(Clone, Debug, PartialEq)]
pub struct WignerSpec {
    /// The probe steps `T` (one, or a list).
    pub t: Vec<i64>,

    /// The half-length `S` of the window.
    pub window: usize,

    /// The even padded length of the transform.
    pub nfft: usize,

    /// The output cutoff `| omega | <= omega_max`, when given.
    pub omega_max: Option<f64>,
}

/// One entry of `observables.list` with its parameters.
#[derive(Clone, Debug, PartialEq)]
pub struct ObservableSpec {
    /// The observable.
    pub kind: ObservableKind,

    /// The Wigner parameters, present for the observables with a
    /// sub-table.
    pub wigner: Option<WignerSpec>,

    /// The selected k points of `tr_arpes` (every k point when empty).
    pub ks: Vec<usize>,
}

/// The effective `[observables]` values; empty by default.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Observables {
    /// The enabled observables in the order of `list`.
    pub list: Vec<ObservableSpec>,
}

impl Observables {
    /// Writes the `observables` lines of the summary of the binary
    /// (`docs/acceptance/v2-contracts.md`, section 2.4); nothing when
    /// no observable is enabled.
    pub fn summary(&self, f: &mut Formatter<'_>) -> FmtResult {
        if self.list.is_empty() {
            return Ok(());
        }
        let names: Vec<&str> = self.list.iter().map(|spec| spec.kind.name()).collect();
        writeln!(f, "observables = {}", names.join(" "))?;
        for spec in &self.list {
            let Some(w) = &spec.wigner else {
                continue;
            };
            let name = spec.kind.name();
            if !spec.ks.is_empty() {
                let ks: Vec<String> = spec.ks.iter().map(|k| k.to_string()).collect();
                writeln!(f, "observables.{name}.k = {}", ks.join(" "))?;
            }
            let ts: Vec<String> = w.t.iter().map(|t| t.to_string()).collect();
            writeln!(f, "observables.{name}.t = {}", ts.join(" "))?;
            writeln!(f, "observables.{name}.window = {}", w.window)?;
            writeln!(f, "observables.{name}.nfft = {}", w.nfft)?;
            if let Some(omega_max) = w.omega_max {
                writeln!(f, "observables.{name}.omega_max = {}", fmt_g17(omega_max))?;
            }
        }
        Ok(())
    }
}

impl Display for Observables {
    /// The `observables` lines of the summary.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        self.summary(f)
    }
}

/// Reads `[observables]`: the `list` of names and the sub-tables of the
/// observables with parameters; `None` when the `list` is absent or
/// invalid.
pub fn read_observables(table: &Table, path: &str, diags: &mut Vec<Diag>) -> Option<Observables> {
    let mut list: Option<&Entry> = None;
    let mut subs: Vec<(&Entry, &Table)> = Vec::new();
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match (entry.key.as_str(), entry.value.as_table()) {
            ("list", _) => list = Some(entry),
            (_, Some(sub)) => subs.push((entry, sub)),
            (_, None) => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
    }
    let Some(list) = list else {
        diags.push(Diag::nowhere(
            &join_path(path, "list"),
            "missing required key",
        ));
        return None;
    };
    let list_path = join_path(path, "list");
    let Value::Array(items) = &list.value else {
        diags.push(Diag::at(
            &list_path,
            list.line,
            format!("expected array, found {}", list.value.type_name()),
        ));
        return None;
    };
    let mut out = Observables { list: Vec::new() };
    let mut ok = true;
    for (n, item) in items.iter().enumerate() {
        let item_path = join_path(&list_path, &n.to_string());
        let Value::String(name) = item else {
            diags.push(Diag::at(
                &item_path,
                list.line,
                format!("expected string, found {}", item.type_name()),
            ));
            ok = false;
            continue;
        };
        // the elements of an array carry no line: the line of `list`
        let Some(kind) = ObservableKind::from_name(name) else {
            diags.push(Diag::at(
                &item_path,
                list.line,
                format!("unknown observable \"{name}\""),
            ));
            ok = false;
            continue;
        };
        if out.list.iter().any(|spec| spec.kind == kind) {
            diags.push(Diag::at(&item_path, list.line, "listed twice"));
            ok = false;
            continue;
        }
        out.list.push(ObservableSpec {
            kind,
            wigner: None,
            ks: Vec::new(),
        });
    }
    // the sub-tables, in the order of the file
    let mut attempted: Vec<ObservableKind> = Vec::new();
    for (entry, sub) in subs {
        let key_path = join_path(path, &entry.key);
        let found = out
            .list
            .iter_mut()
            .find(|spec| spec.kind.name() == entry.key.as_str());
        match found {
            Some(spec) if spec.kind.has_parameters() => {
                attempted.push(spec.kind);
                let kind = spec.kind;
                match read_parameters(sub, &key_path, kind, diags) {
                    Some((wigner, ks)) => {
                        spec.wigner = Some(wigner);
                        spec.ks = ks;
                    }
                    None => ok = false,
                }
            }
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown table")),
        }
    }
    for spec in &out.list {
        if spec.kind.has_parameters() && !attempted.contains(&spec.kind) {
            diags.push(Diag::nowhere(
                &join_path(path, spec.kind.name()),
                "missing required table",
            ));
            ok = false;
        }
    }
    ok.then_some(out)
}

/// Reads the sub-table `[observables.<name>]`: the probe steps, the
/// window, the padded length, the cutoff and the k points; `None` when
/// a value is invalid or a required key is absent.
fn read_parameters(
    table: &Table,
    path: &str,
    kind: ObservableKind,
    diags: &mut Vec<Diag>,
) -> Option<(WignerSpec, Vec<usize>)> {
    let mut t = None;
    let mut window = None;
    let mut nfft = None;
    let mut omega_max = None;
    let mut ks = None;
    let mut present: Vec<&str> = Vec::new();
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "t" => {
                t = if kind.takes_t_array() {
                    integer_array(entry, &key_path, diags)
                } else {
                    integer_at_least(entry, &key_path, 0, diags).map(|t| vec![t])
                };
            }
            "window" => window = integer_at_least(entry, &key_path, kind.min_window(), diags),
            "nfft" => nfft = even_integer(entry, &key_path, 2, diags),
            "omega_max" => omega_max = positive_float(entry, &key_path, diags),
            "k" if kind.takes_k() => ks = integer_array(entry, &key_path, diags),
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
        if matches!(entry.key.as_str(), "t" | "window" | "nfft") {
            present.push(entry.key.as_str());
        }
    }
    for key in ["t", "window", "nfft"] {
        if !present.contains(&key) {
            diags.push(Diag::nowhere(&join_path(path, key), "missing required key"));
        }
    }
    // the padded length must hold the window
    if let (Some(w), Some(n)) = (window, nfft)
        && n < kind.min_nfft(w)
    {
        diags.push(Diag::at(
            &join_path(path, "nfft"),
            table.line_of("nfft"),
            format!(
                "expected an even integer >= {}, found {n}",
                kind.min_nfft(w)
            ),
        ));
        nfft = None;
    }
    Some((
        WignerSpec {
            t: t?,
            window: usize::try_from(window?).ok()?,
            nfft: usize::try_from(nfft?).ok()?,
            omega_max,
        },
        ks.map(|list| {
            list.iter()
                .filter_map(|&x| usize::try_from(x).ok())
                .collect()
        })
        .unwrap_or_default(),
    ))
}

/// An integer of at least `min`; the diagnostic names the bound.
fn integer_at_least(entry: &Entry, path: &str, min: i64, diags: &mut Vec<Diag>) -> Option<i64> {
    let Value::Integer(n) = entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected integer, found {}", entry.value.type_name()),
        ));
        return None;
    };
    if n < min {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected an integer >= {min}, found {n}"),
        ));
        return None;
    }
    Some(n)
}

/// An even integer of at least `min`.
fn even_integer(entry: &Entry, path: &str, min: i64, diags: &mut Vec<Diag>) -> Option<i64> {
    let n = integer_at_least(entry, path, min, diags)?;
    if n % 2 != 0 {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected an even integer >= {min}, found {n}"),
        ));
        return None;
    }
    Some(n)
}

/// A float `> 0`; an integer literal is accepted.
fn positive_float(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<f64> {
    let x = match entry.value {
        Value::Float(x) => x,
        Value::Integer(n) => n as f64,
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!("expected float, found {}", entry.value.type_name()),
            ));
            return None;
        }
    };
    if x <= 0.0 {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected a float > 0, found {x}"),
        ));
        return None;
    }
    Some(x)
}

/// An array of non-negative integers; an invalid element is reported at
/// the line of the array.
fn integer_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<i64>> {
    let Value::Array(items) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected array, found {}", entry.value.type_name()),
        ));
        return None;
    };
    let mut out = Vec::with_capacity(items.len());
    let mut ok = true;
    for (n, item) in items.iter().enumerate() {
        match item {
            Value::Integer(x) if *x >= 0 => out.push(*x),
            Value::Integer(x) => {
                diags.push(Diag::at(
                    &join_path(path, &n.to_string()),
                    entry.line,
                    format!("expected an integer >= 0, found {x}"),
                ));
                ok = false;
            }
            other => {
                diags.push(Diag::at(
                    &join_path(path, &n.to_string()),
                    entry.line,
                    format!("expected integer, found {}", other.type_name()),
                ));
                ok = false;
            }
        }
    }
    ok.then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::config::toml::parse;

    /// A valid table with a parameter-less observable, a single-step
    /// one and an array-step one with k points.
    #[test]
    fn names_round_trip_and_parameters_are_read() {
        for kind in ObservableKind::ALL {
            assert_eq!(ObservableKind::from_name(kind.name()), Some(kind));
        }
        assert_eq!(ObservableKind::from_name("none"), None);
        assert_eq!(ObservableKind::ALL.len(), 18);
        let root = parse(
            "[observables]\nlist = [\"spin_density\", \"ldos\", \"tr_arpes\"]\n\
             [observables.ldos]\nt = 10\nwindow = 8\nnfft = 512\nomega_max = 8\n\
             [observables.tr_arpes]\nk = [0, 3]\nt = [10, 20]\nwindow = 8\nnfft = 512\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags).unwrap();
        assert!(diags.is_empty(), "{diags:?}");
        let kinds: Vec<ObservableKind> = observables.list.iter().map(|s| s.kind).collect();
        assert_eq!(
            kinds,
            [
                ObservableKind::SpinDensity,
                ObservableKind::Ldos,
                ObservableKind::TrArpes
            ]
        );
        assert_eq!(observables.list[0].wigner, None);
        assert_eq!(
            observables.list[1].wigner,
            Some(WignerSpec {
                t: vec![10],
                window: 8,
                nfft: 512,
                omega_max: Some(8.0),
            })
        );
        assert_eq!(observables.list[2].ks, [0, 3]);
        assert_eq!(observables.list[2].wigner.as_ref().unwrap().t, [10, 20]);
        assert_eq!(observables.list[2].wigner.as_ref().unwrap().omega_max, None);
    }

    /// The summary lists the names and one line per given parameter.
    #[test]
    fn summary_lists_names_and_parameters() {
        let root = parse(
            "[observables]\nlist = [\"spin_density\", \"tr_arpes\"]\n\
             [observables.tr_arpes]\nk = [0, 3]\nt = [10, 20]\nwindow = 8\nnfft = 512\nomega_max = 8\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags).unwrap();
        let text = observables.to_string();
        assert_eq!(
            text,
            "observables = spin_density tr_arpes\n\
             observables.tr_arpes.k = 0 3\n\
             observables.tr_arpes.t = 10 20\n\
             observables.tr_arpes.window = 8\n\
             observables.tr_arpes.nfft = 512\n\
             observables.tr_arpes.omega_max = 8\n"
        );
        assert_eq!(Observables::default().to_string(), "");
    }

    /// An unknown name and a name listed twice are reported at the line
    /// of `list`; a sub-table of a name that is not listed is an unknown
    /// table. (A non-string element is rejected by the parser, which
    /// requires one type per array.)
    #[test]
    fn unknown_duplicate_and_orphan_subtable() {
        let root = parse(
            "[observables]\nlist = [\"spin_density\", \"flux\", \"spin_density\"]\n\
             [observables.dos]\nt = 1\nwindow = 1\nnfft = 4\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.list.1 (line 2): unknown observable \"flux\"",
                "observables.list.2 (line 2): listed twice",
                "observables.dos (line 3): unknown table",
            ]
        );
    }

    /// A parameterized observable without its sub-table, a sub-table of
    /// an observable without parameters and a missing `list` are
    /// reported.
    #[test]
    fn missing_subtable_and_missing_list() {
        let root =
            parse("[observables]\nlist = [\"ldos\"]\n[observables.spin_density]\nt = 1\n").unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.spin_density (line 3): unknown table".to_string(),
                "observables.ldos: missing required table".to_string(),
            ]
        );
        let root =
            parse("[observables]\n[observables.dos]\nt = 1\nwindow = 1\nnfft = 4\n").unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        assert_eq!(
            diags[0].to_string(),
            "observables.list: missing required key"
        );
    }

    /// Type errors, missing keys, an unknown key (also `k` for an
    /// observable without k points), a float probe step and a padded
    /// length that cannot hold the window are reported with their lines.
    #[test]
    fn parameter_errors() {
        let root = parse(
            "[observables]\nlist = [\"dos\", \"phonon_spectrum\"]\n\
             [observables.dos]\nt = 1.5\nk = [0]\nwindow = 0\nnfft = 3\n\
             [observables.phonon_spectrum]\nwindow = 1\nnfft = 4\nomega_max = -1\nfoo = 1\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.dos.t (line 4): expected integer, found float",
                "observables.dos.k (line 5): unknown key",
                "observables.dos.window (line 6): expected an integer >= 1, found 0",
                "observables.dos.nfft (line 7): expected an even integer >= 2, found 3",
                "observables.phonon_spectrum.window (line 9): expected an integer >= 2, found 1",
                "observables.phonon_spectrum.omega_max (line 11): expected a float > 0, found -1",
                "observables.phonon_spectrum.foo (line 12): unknown key",
                "observables.phonon_spectrum.t: missing required key",
            ]
        );
        // the padded length must hold the window
        let root = parse(
            "[observables]\nlist = [\"dos\"]\n[observables.dos]\nt = 1\nwindow = 8\nnfft = 16\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        assert_eq!(
            diags[0].to_string(),
            "observables.dos.nfft (line 6): expected an even integer >= 18, found 16"
        );
        // the photoemission intensity samples the correlation function on
        // every step: nfft >= 4 window + 2
        let root = parse(
            "[observables]\nlist = [\"tr_pes\"]\n[observables.tr_pes]\nt = [10]\nwindow = 8\nnfft = 32\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        assert_eq!(
            diags[0].to_string(),
            "observables.tr_pes.nfft (line 6): expected an even integer >= 34, found 32"
        );
    }

    /// The model support and the single-orbital condition of the table
    /// of the contract.
    #[test]
    fn model_support() {
        let supports =
            |name: &str, model: Model| ObservableKind::from_name(name).unwrap().supports(model);
        assert!(supports("continuity", Model::Cluster));
        assert!(supports("continuity", Model::Kanamori));
        assert!(!supports("continuity", Model::Lattice));
        assert!(!supports("momentum_density", Model::Cluster));
        assert!(supports("momentum_density", Model::Lattice));
        assert!(supports("double_occupancy", Model::Lattice));
        assert!(!supports("double_occupancy", Model::Holstein));
        assert!(supports("double_occupancy", Model::HubbardHolstein));
        assert!(supports("phonon_spectrum", Model::Holstein));
        assert!(!supports("phonon_spectrum", Model::Lattice));
        assert!(supports("optical_conductivity", Model::HubbardHolstein));
        // the single-orbital condition: the momentum-resolved spectrum on
        // every model, `quasiparticle` on a lattice-type model alone
        assert!(ObservableKind::TrArpes.needs_single_orbital(Model::Lattice));
        assert!(ObservableKind::TrArpes.needs_single_orbital(Model::Holstein));
        assert!(!ObservableKind::Ldos.needs_single_orbital(Model::Cluster));
        assert!(ObservableKind::Quasiparticle.needs_single_orbital(Model::Lattice));
        assert!(ObservableKind::Quasiparticle.needs_single_orbital(Model::HubbardHolstein));
        assert!(!ObservableKind::Quasiparticle.needs_single_orbital(Model::Cluster));
        assert!(!ObservableKind::DosTime.needs_single_orbital(Model::Lattice));
        assert!(!ObservableKind::OpticalConductivity.needs_single_orbital(Model::Holstein));
        // W3: `dos_t` and `quasiparticle` on the cluster and Kanamori tables
        assert!(supports("dos_t", Model::Cluster));
        assert!(supports("dos_t", Model::Kanamori));
        assert!(supports("quasiparticle", Model::Cluster));
        assert!(supports("quasiparticle", Model::Kanamori));
        assert!(!supports("tr_arpes", Model::Cluster));
        assert!(ObservableKind::PhononSpectrum.has_parameters());
        assert!(!ObservableKind::PhononOccupation.has_parameters());
        assert!(ObservableKind::TrArpes.takes_t_array());
        assert!(!ObservableKind::Quasiparticle.takes_t_array());
        assert!(ObservableKind::TrArpes.takes_k());
        assert_eq!(ObservableKind::PhononSpectrum.file(), "phonon_spectrum.txt");
        // the total double occupancy: the electron tables with the on-site U alone
        assert!(supports("double_occupancy_total", Model::Cluster));
        assert!(!supports("double_occupancy_total", Model::Kanamori));
        assert!(supports("double_occupancy_total", Model::Lattice));
        assert!(!supports("double_occupancy_total", Model::Holstein));
        assert!(!supports("double_occupancy_total", Model::HubbardHolstein));
        assert!(!ObservableKind::DoubleOccupancyTotal.has_parameters());
        assert_eq!(
            ObservableKind::DoubleOccupancyTotal.file(),
            "double_occupancy_total.txt"
        );
        // W4: the phonon fluctuation and the energy terms
        assert!(supports("phonon_fluctuation", Model::Holstein));
        assert!(supports("phonon_fluctuation", Model::HubbardHolstein));
        assert!(!supports("phonon_fluctuation", Model::Lattice));
        assert!(!ObservableKind::PhononFluctuation.has_parameters());
        assert_eq!(
            ObservableKind::PhononFluctuation.file(),
            "phonon_fluctuation.txt"
        );
        for model in [
            Model::Cluster,
            Model::Kanamori,
            Model::Lattice,
            Model::HubbardHolstein,
        ] {
            assert!(supports("energy_terms", model));
        }
        assert!(!supports("energy_terms", Model::Holstein));
        assert!(!ObservableKind::EnergyTerms.has_parameters());
        assert_eq!(ObservableKind::EnergyTerms.file(), "energy_split.txt");
        // W1: the self-energy spectrum, a lattice-type model with a single
        // orbital
        assert!(supports("self_energy", Model::Lattice));
        assert!(supports("self_energy", Model::Holstein));
        assert!(supports("self_energy", Model::HubbardHolstein));
        assert!(!supports("self_energy", Model::Cluster));
        assert!(!supports("self_energy", Model::Kanamori));
        assert!(ObservableKind::SelfEnergy.needs_single_orbital(Model::Holstein));
        assert!(ObservableKind::SelfEnergy.takes_k());
        assert!(ObservableKind::SelfEnergy.takes_t_array());
        assert!(ObservableKind::SelfEnergy.has_parameters());
        assert_eq!(ObservableKind::SelfEnergy.file(), "self_energy.txt");
        // W2: the photoemission intensity, the same parameters as tr_arpes
        // and the padded length of the step-sampled correlation function
        assert!(supports("tr_pes", Model::Lattice));
        assert!(supports("tr_pes", Model::Holstein));
        assert!(!supports("tr_pes", Model::Cluster));
        assert!(ObservableKind::TrPes.needs_single_orbital(Model::Lattice));
        assert!(ObservableKind::TrPes.takes_k());
        assert!(ObservableKind::TrPes.takes_t_array());
        assert_eq!(ObservableKind::TrPes.file(), "tr_pes.txt");
        assert_eq!(ObservableKind::TrPes.min_nfft(8), 34);
        assert_eq!(ObservableKind::TrArpes.min_nfft(8), 18);
        assert!(ObservableKind::PhononSpectrum.takes_t_array());
    }

    /// The empty list is allowed and enables nothing.
    #[test]
    fn empty_list() {
        let root = parse("[observables]\nlist = []\n").unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags).unwrap();
        assert!(diags.is_empty());
        assert!(observables.list.is_empty());
    }
}
