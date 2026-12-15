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
use crate::sigma::{AuxChannel, AuxQuantity};

use crate::observables::WindowShape;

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

    /// `ldos`: the local spectral function at the probe steps.
    Ldos,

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

    /// `matsubara_spectrum`: the equilibrium spectral function of the
    /// Matsubara component, by Pade continuation.
    MatsubaraSpectrum,

    /// `two_particle`: the Wigner spectra of the auxiliary two-time
    /// blocks of the approximation (the susceptibility, the screened
    /// interaction, the phonon polarization).
    TwoParticle,

    /// `equal_time`: the lesser component of the auxiliary two-time
    /// blocks on the equal-time diagonal (`docs/theory/spectrum.md`,
    /// section 7).
    EqualTime,
}

impl ObservableKind {
    /// Every observable, in the order of the contract.
    pub const ALL: [ObservableKind; 20] = [
        ObservableKind::SpinDensity,
        ObservableKind::DoubleOccupancy,
        ObservableKind::DoubleOccupancyTotal,
        ObservableKind::MomentumDensity,
        ObservableKind::Continuity,
        ObservableKind::Ldos,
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
        ObservableKind::MatsubaraSpectrum,
        ObservableKind::TwoParticle,
        ObservableKind::EqualTime,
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
            ObservableKind::MatsubaraSpectrum => "matsubara_spectrum",
            ObservableKind::TwoParticle => "two_particle",
            ObservableKind::EqualTime => "equal_time",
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
            ObservableKind::MatsubaraSpectrum => "matsubara_spectrum.txt",
            ObservableKind::TwoParticle => "two_particle.txt",
            ObservableKind::EqualTime => "equal_time.txt",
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
            ObservableKind::Ldos
                | ObservableKind::Quasiparticle
                | ObservableKind::FdtTemperature
                | ObservableKind::TrArpes
                | ObservableKind::DosTime
                | ObservableKind::OpticalConductivity
                | ObservableKind::PhononSpectrum
                | ObservableKind::SelfEnergy
                | ObservableKind::TrPes
                | ObservableKind::TwoParticle
        )
    }

    /// Whether `t` also takes a single step next to the list (`ldos`
    /// and `quasiparticle`, whose files had one probe step before V6a of
    /// the v4 plan).
    pub fn takes_single_t(self) -> bool {
        matches!(self, ObservableKind::Ldos | ObservableKind::Quasiparticle)
    }

    /// Whether `k` selects the k points.
    pub fn takes_k(self) -> bool {
        matches!(
            self,
            ObservableKind::TrArpes
                | ObservableKind::SelfEnergy
                | ObservableKind::TrPes
                | ObservableKind::MatsubaraSpectrum
        )
    }

    /// Whether `q` selects the q points (`two_particle` and `equal_time`).
    pub fn takes_q(self) -> bool {
        matches!(
            self,
            ObservableKind::TwoParticle | ObservableKind::EqualTime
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
        // `U` alone, and the Hubbard-Holstein table, whose Hubbard column
        // of the energy is the interaction energy (the phonon table
        // carries the Migdal energy alone)
        let total = self == ObservableKind::DoubleOccupancyTotal
            && matches!(
                model,
                Model::Cluster | Model::Lattice | Model::HubbardHolstein
            );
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
                            | ObservableKind::Quasiparticle
                            | ObservableKind::FdtTemperature
                            | ObservableKind::MatsubaraSpectrum
                            | ObservableKind::TwoParticle
                            | ObservableKind::DosTime
                            // V11: the optical response of the cluster
                            | ObservableKind::OpticalConductivity
                            // V20: the photoemission intensity and the self-energy
                            // spectrum of the dense block
                            | ObservableKind::TrPes
                            | ObservableKind::SelfEnergy
                            // V20: the equal-time correlations
                            | ObservableKind::EqualTime
                    )
            }
            Model::Lattice => total || terms || (self.on_lattice() && self.has_no_phonons()),
            Model::Holstein => self.on_lattice() && self != ObservableKind::DoubleOccupancy,
            Model::HubbardHolstein => total || terms || self.on_lattice(),
        }
    }

    /// Whether the observable needs a single orbital on the model
    /// (nothing since V6b of the v4 plan: the momentum-resolved spectra
    /// carry an orbital column).
    pub fn takes_orbs(self) -> bool {
        matches!(
            self,
            ObservableKind::TrArpes
                | ObservableKind::SelfEnergy
                | ObservableKind::TrPes
                | ObservableKind::Quasiparticle
        )
    }

    /// The observables of the lattice-type models.
    fn on_lattice(self) -> bool {
        matches!(
            self,
            ObservableKind::SpinDensity
                | ObservableKind::DoubleOccupancy
                | ObservableKind::MomentumDensity
                | ObservableKind::Ldos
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
                | ObservableKind::MatsubaraSpectrum
                | ObservableKind::TwoParticle
                | ObservableKind::EqualTime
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

    /// The window of the transform (`hann` by default).
    pub window_shape: WindowShape,

    /// The output cutoff `| omega | <= omega_max`, when given.
    pub omega_max: Option<f64>,
}

/// The parameters of the Pade spectrum `matsubara_spectrum` (V6d of the
/// v4 plan).
#[derive(Clone, Debug, PartialEq)]
pub struct PadeSpec {
    /// The output cutoff `omega_max`.
    pub omega_max: f64,

    /// The number of output frequencies `n_omega`.
    pub n_omega: usize,
}

/// The parameters of `two_particle` (V6e of the v4 plan): its
/// quantities, channels, q points and elements; the selection of
/// `equal_time` (V20 of the v5 plan), whose quantity is `chi` alone.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TwoParticleSpec {
    /// The quantities of the selection; `chi` alone when the key is
    /// absent.
    pub quantities: Vec<AuxQuantity>,

    /// The channels of the electronic blocks: required for an electronic
    /// table, absent for a phonon one.
    pub channels: Vec<AuxChannel>,

    /// The selected q points of a lattice-type model (every one when
    /// empty).
    pub qs: Vec<usize>,

    /// The selected elements `(i, j)` of the blocks (every diagonal one
    /// when empty).
    pub elements: Vec<(usize, usize)>,
}

/// The level of the optical response of `optical_conductivity` (V14 of
/// the v4 plan).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Response {
    /// `bubble`: the RPA level, the bubble of the solved propagator
    /// with the bare current vertex.
    Bubble,

    /// `conserving`: the response of the solved approximation to every
    /// order of its kernel, by finite differences of a probe of the
    /// vector potential (`docs/theory/optical.md`, section 12).
    Conserving,
}

impl Response {
    /// Name in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            Response::Bubble => "bubble",
            Response::Conserving => "conserving",
        }
    }

    /// The level with this name, if any.
    pub fn from_name(name: &str) -> Option<Response> {
        match name {
            "bubble" => Some(Response::Bubble),
            "conserving" => Some(Response::Conserving),
            _ => None,
        }
    }
}

/// The default amplitude `eps` of the step of the probe of the
/// conserving optical response: in the flat part between the truncation
/// error, `O (eps^2)`, and the residual of the solve over `eps`
/// (`docs/theory/optical.md`, section 12.4).
pub const DEFAULT_EPS: f64 = 1e-3;

/// The parameters of `optical_conductivity` (V11 and V14 of the v4
/// plan).
#[derive(Clone, Debug, PartialEq)]
pub struct OpticalSpec {
    /// The Cartesian components `x` of the current: the first axis alone
    /// when the key `axis` is absent (a lattice-type model; the key is
    /// required on a cluster or a Kanamori table).
    pub axes: Vec<usize>,

    /// Whether the report carries the unverified Drude estimate of the
    /// time grid (`drude`, `false` when absent).
    pub drude: bool,

    /// The level of the response (`response`, the bubble when absent).
    pub response: Response,

    /// The amplitude `eps` of the step of the probe (`eps`, `DEFAULT_EPS`
    /// when absent; the conserving response alone).
    pub eps: f64,
}

impl Default for OpticalSpec {
    /// The defaults of the absent sub-table: the first axis, no estimate,
    /// the bubble.
    fn default() -> OpticalSpec {
        OpticalSpec {
            axes: vec![0],
            drude: false,
            response: Response::Bubble,
            eps: DEFAULT_EPS,
        }
    }
}

/// One entry of `observables.list` with its parameters.
#[derive(Clone, Debug, PartialEq)]
pub struct ObservableSpec {
    /// The observable.
    pub kind: ObservableKind,

    /// The Wigner parameters, present for the observables with a
    /// sub-table.
    pub wigner: Option<WignerSpec>,

    /// The parameters of the Pade spectrum, present for
    /// `matsubara_spectrum` alone.
    pub pade: Option<PadeSpec>,

    /// The parameters of `two_particle`, present for that observable
    /// alone.
    pub two_particle: Option<TwoParticleSpec>,

    /// The selection of `equal_time`, present for that observable alone.
    pub equal_time: Option<TwoParticleSpec>,

    /// The parameters of `optical_conductivity`, present for that
    /// observable alone.
    pub optical: Option<OpticalSpec>,

    /// The selected k points of `tr_arpes` (every k point when empty).
    pub ks: Vec<usize>,

    /// The selected site-orbitals of the momentum-resolved spectra and
    /// of the quasiparticle rows (every one when empty).
    pub orbs: Vec<usize>,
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
            let name = spec.kind.name();
            if !spec.ks.is_empty() {
                let ks: Vec<String> = spec.ks.iter().map(|k| k.to_string()).collect();
                writeln!(f, "observables.{name}.k = {}", ks.join(" "))?;
            }
            if !spec.orbs.is_empty() {
                let orbs: Vec<String> = spec.orbs.iter().map(|o| o.to_string()).collect();
                writeln!(f, "observables.{name}.orbs = {}", orbs.join(" "))?;
            }
            if let Some(p) = &spec.pade {
                writeln!(f, "observables.{name}.omega_max = {}", fmt_g17(p.omega_max))?;
                writeln!(f, "observables.{name}.n_omega = {}", p.n_omega)?;
            }
            // the selections of `two_particle` and of `equal_time`
            for tp in [spec.two_particle.as_ref(), spec.equal_time.as_ref()]
                .into_iter()
                .flatten()
            {
                let names: Vec<&str> = tp.quantities.iter().map(|q| q.name()).collect();
                writeln!(f, "observables.{name}.quantity = {}", names.join(" "))?;
                if !tp.channels.is_empty() {
                    let names: Vec<&str> = tp.channels.iter().map(|c| c.name()).collect();
                    writeln!(f, "observables.{name}.channel = {}", names.join(" "))?;
                }
                if !tp.qs.is_empty() {
                    let qs: Vec<String> = tp.qs.iter().map(|q| q.to_string()).collect();
                    writeln!(f, "observables.{name}.q = {}", qs.join(" "))?;
                }
                if !tp.elements.is_empty() {
                    let pairs: Vec<String> = tp
                        .elements
                        .iter()
                        .flat_map(|&(i, j)| [i.to_string(), j.to_string()])
                        .collect();
                    writeln!(f, "observables.{name}.elements = {}", pairs.join(" "))?;
                }
            }
            if let Some(o) = &spec.optical {
                // the first axis alone and no estimate are the defaults
                if o.axes != [0] {
                    let axes: Vec<String> = o.axes.iter().map(|x| x.to_string()).collect();
                    writeln!(f, "observables.{name}.axis = {}", axes.join(" "))?;
                }
                if o.drude {
                    writeln!(f, "observables.{name}.drude = true")?;
                }
                // the bubble is the default: the conserving level echoes
                // itself and its amplitude
                if o.response != Response::Bubble {
                    writeln!(f, "observables.{name}.response = {}", o.response.name())?;
                    writeln!(f, "observables.{name}.eps = {}", fmt_g17(o.eps))?;
                }
            }
            let Some(w) = &spec.wigner else {
                continue;
            };
            let ts: Vec<String> = w.t.iter().map(|t| t.to_string()).collect();
            writeln!(f, "observables.{name}.t = {}", ts.join(" "))?;
            writeln!(f, "observables.{name}.window = {}", w.window)?;
            writeln!(f, "observables.{name}.nfft = {}", w.nfft)?;
            if w.window_shape != WindowShape::Hann {
                writeln!(
                    f,
                    "observables.{name}.window_shape = {}",
                    w.window_shape.name()
                )?;
            }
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

/// The diagnostic of the name `dos`: the observable is `dos_t` since V34
/// of the v5 plan, the same table with `t` an array.
const DOS_IS_DOS_T: &str = "the observable `dos` is `dos_t` since V34 of the v5 plan: list `dos_t` and give `[observables.dos_t]`, with `t` an array (`t = [10]` for one probe step)";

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
        // `dos` is `dos_t` (V34 of the v5 plan): the replacement is named
        if name == "dos" {
            diags.push(Diag::at(&item_path, list.line, DOS_IS_DOS_T));
            ok = false;
            continue;
        }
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
            two_particle: None,
            equal_time: None,
            pade: None,
            optical: None,
            ks: Vec::new(),
            orbs: Vec::new(),
        });
    }
    // the sub-tables, in the order of the file
    let mut attempted: Vec<ObservableKind> = Vec::new();
    for (entry, sub) in subs {
        let key_path = join_path(path, &entry.key);
        // the sub-table of the name `dos`: the replacement is named
        if entry.key == "dos" {
            diags.push(Diag::at(&key_path, entry.line, DOS_IS_DOS_T));
            ok = false;
            continue;
        }
        let found = out
            .list
            .iter_mut()
            .find(|spec| spec.kind.name() == entry.key.as_str());
        match found {
            Some(spec) if spec.kind.has_parameters() => {
                attempted.push(spec.kind);
                let kind = spec.kind;
                // the selection of the equal-time correlations: no Wigner
                // parameter (V20 of the v5 plan)
                if kind == ObservableKind::EqualTime {
                    match read_two_particle(sub, &key_path, false, diags) {
                        Some(tp) => spec.equal_time = Some(tp),
                        None => ok = false,
                    }
                    continue;
                }
                if kind == ObservableKind::MatsubaraSpectrum {
                    match read_pade_parameters(sub, &key_path, diags) {
                        Some((pade, ks)) => {
                            spec.pade = Some(pade);
                            spec.ks = ks;
                        }
                        None => ok = false,
                    }
                    continue;
                }
                match read_parameters(sub, &key_path, kind, diags) {
                    Some((wigner, ks, orbs)) => {
                        spec.wigner = Some(wigner);
                        spec.ks = ks;
                        spec.orbs = orbs;
                        // the selection of the two-particle quantities
                        if kind == ObservableKind::TwoParticle {
                            match read_two_particle(sub, &key_path, true, diags) {
                                Some(tp) => spec.two_particle = Some(tp),
                                None => ok = false,
                            }
                        }
                        // the axes and the Drude estimate of the optical
                        // conductivity
                        if kind == ObservableKind::OpticalConductivity {
                            match read_optical(sub, &key_path, diags) {
                                Some(o) => spec.optical = Some(o),
                                None => ok = false,
                            }
                        }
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
) -> Option<(WignerSpec, Vec<usize>, Vec<usize>)> {
    let mut t = None;
    let mut window = None;
    let mut nfft = None;
    let mut omega_max = None;
    let mut window_shape = None;
    let mut ks = None;
    let mut orbs = None;
    let mut present: Vec<&str> = Vec::new();
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "t" => {
                t = if kind.takes_t_array() && !kind.takes_single_t() {
                    integer_array(entry, &key_path, diags)
                } else if kind.takes_t_array() {
                    integer_or_array(entry, &key_path, diags)
                } else {
                    integer_at_least(entry, &key_path, 0, diags).map(|t| vec![t])
                };
            }
            "window" => window = integer_at_least(entry, &key_path, kind.min_window(), diags),
            "nfft" => nfft = even_integer(entry, &key_path, 2, diags),
            "omega_max" => omega_max = positive_float(entry, &key_path, diags),
            "window_shape" if kind != ObservableKind::TrPes => {
                window_shape = window_shape_value(entry, &key_path, diags);
            }
            "k" if kind.takes_k() => ks = integer_array(entry, &key_path, diags),
            "orbs" if kind.takes_orbs() => orbs = integer_array(entry, &key_path, diags),
            // the other keys of `optical_conductivity` and of `two_particle`
            // are read, or reported, by their own readers
            _ if kind == ObservableKind::OpticalConductivity || kind.takes_q() => {}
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
            window_shape: window_shape.unwrap_or(WindowShape::Hann),
        },
        ks.map(|list| {
            list.iter()
                .filter_map(|&x| usize::try_from(x).ok())
                .collect()
        })
        .unwrap_or_default(),
        orbs.map(|list| {
            list.iter()
                .filter_map(|&x| usize::try_from(x).ok())
                .collect()
        })
        .unwrap_or_default(),
    ))
}

/// Reads the selection of `two_particle` (with `wigner`: its sub-table
/// also carries the Wigner parameters, read by `read_parameters`) or of
/// `equal_time` (no Wigner parameter): the quantities, the channels, the
/// q points and the elements; `None` when a value is invalid. The
/// quantities are `chi` alone when the key is absent; the channels and
/// the elements are checked against the model and the approximation by
/// `typed::resolve`.
fn read_two_particle(
    table: &Table,
    path: &str,
    wigner: bool,
    diags: &mut Vec<Diag>,
) -> Option<TwoParticleSpec> {
    let mut quantities = None;
    let mut channels = None;
    let mut qs = None;
    let mut elements = None;
    // whether a value was invalid: its diagnostic is written
    let mut valid = true;
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        // the diagnostics written for the key
        let before = diags.len();
        match entry.key.as_str() {
            "quantity" => {
                quantities = name_list(
                    entry,
                    &key_path,
                    "chi or screened",
                    AuxQuantity::from_name,
                    diags,
                );
            }
            "channel" => {
                channels = name_list(
                    entry,
                    &key_path,
                    "gw, pp, ph, charge or spin",
                    AuxChannel::from_name,
                    diags,
                );
            }
            "q" => qs = integer_array(entry, &key_path, diags),
            "elements" => elements = element_array(entry, &key_path, diags),
            // the Wigner parameters, read by `read_parameters`
            "t" | "window" | "nfft" | "omega_max" | "window_shape" if wigner => {}
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
        valid &= diags.len() == before;
    }
    valid.then_some(TwoParticleSpec {
        quantities: quantities.unwrap_or_else(|| vec![AuxQuantity::Chi]),
        channels: channels.unwrap_or_default(),
        qs: qs
            .map(|list| {
                list.iter()
                    .filter_map(|&x| usize::try_from(x).ok())
                    .collect()
            })
            .unwrap_or_default(),
        elements: elements.unwrap_or_default(),
    })
}

/// Reads the keys of `optical_conductivity` in its sub-table: `axis`, an
/// integer or an array of them (the first axis alone when absent), `drude`
/// (`false` when absent), `response` (the bubble when absent) and `eps`
/// (`DEFAULT_EPS` when absent); `None` when a value is invalid. That the
/// key `axis` is required, the range of the axes, the mode of the solver
/// and the keys the level takes are checked against the model and the
/// solver by `typed::resolve`.
fn read_optical(table: &Table, path: &str, diags: &mut Vec<Diag>) -> Option<OpticalSpec> {
    let mut axes = None;
    let mut drude = None;
    let mut response = None;
    let mut eps = None;
    // whether a value was invalid: its diagnostic is written
    let mut valid = true;
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        // the diagnostics written for the key
        let before = diags.len();
        match entry.key.as_str() {
            "axis" => {
                axes = integer_or_array(entry, &key_path, diags);
                if matches!(&axes, Some(list) if list.is_empty()) {
                    diags.push(Diag::at(
                        &key_path,
                        entry.line,
                        "expected at least one axis",
                    ));
                }
            }
            "drude" => drude = boolean_value(entry, &key_path, diags),
            "response" => response = response_value(entry, &key_path, diags),
            "eps" => eps = positive_float(entry, &key_path, diags),
            // the Wigner parameters, read by `read_parameters`
            "t" | "window" | "nfft" | "omega_max" | "window_shape" => {}
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
        valid &= diags.len() == before;
    }
    valid.then_some(OpticalSpec {
        axes: axes
            .unwrap_or_else(|| vec![0])
            .into_iter()
            .filter_map(|x| usize::try_from(x).ok())
            .collect(),
        drude: drude.unwrap_or(false),
        response: response.unwrap_or(Response::Bubble),
        eps: eps.unwrap_or(DEFAULT_EPS),
    })
}

/// The level of the optical response, one of its two names; the
/// diagnostic names them when the name is unknown.
fn response_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Response> {
    let Value::String(name) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!(
                "expected bubble or conserving, found {}",
                entry.value.type_name()
            ),
        ));
        return None;
    };
    Response::from_name(name).or_else(|| {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected bubble or conserving, found \"{name}\""),
        ));
        None
    })
}

/// A boolean value; the diagnostic names the type found.
fn boolean_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<bool> {
    match entry.value {
        Value::Boolean(b) => Some(b),
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!("expected boolean, found {}", entry.value.type_name()),
            ));
            None
        }
    }
}

/// A quoted string (a list of one) or an array of quoted strings, the
/// values of a selection through `parse`; the diagnostic names the
/// expected values when a name is unknown.
fn name_list<T>(
    entry: &Entry,
    path: &str,
    expected: &str,
    parse: fn(&str) -> Option<T>,
    diags: &mut Vec<Diag>,
) -> Option<Vec<T>> {
    let items: Vec<&Value> = match &entry.value {
        Value::String(_) => vec![&entry.value],
        Value::Array(items) => items.iter().collect(),
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!(
                    "expected a string or an array, found {}",
                    entry.value.type_name()
                ),
            ));
            return None;
        }
    };
    let mut out = Vec::with_capacity(items.len());
    let mut ok = true;
    for (n, item) in items.iter().enumerate() {
        let Value::String(name) = item else {
            diags.push(Diag::at(
                &join_path(path, &n.to_string()),
                entry.line,
                format!("expected string, found {}", item.type_name()),
            ));
            ok = false;
            continue;
        };
        let Some(value) = parse(name) else {
            diags.push(Diag::at(
                &join_path(path, &n.to_string()),
                entry.line,
                format!("expected {expected}, found \"{name}\""),
            ));
            ok = false;
            continue;
        };
        out.push(value);
    }
    ok.then_some(out)
}

/// An array of inline tables `{ i = .., j = .. }`: the elements of a
/// selection.
fn element_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<(usize, usize)>> {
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
        let item_path = join_path(path, &n.to_string());
        let Value::Table(sub) = item else {
            diags.push(Diag::at(
                &item_path,
                entry.line,
                "expected a table of `i` and `j`",
            ));
            ok = false;
            continue;
        };
        let (mut i, mut j) = (None, None);
        for element in &sub.entries {
            let element_path = join_path(&item_path, &element.key);
            match element.key.as_str() {
                "i" => i = integer_at_least(element, &element_path, 0, diags),
                "j" => j = integer_at_least(element, &element_path, 0, diags),
                _ => diags.push(Diag::at(&element_path, element.line, "unknown key")),
            }
        }
        for key in ["i", "j"] {
            if sub.entry(key).is_none() {
                diags.push(Diag::nowhere(
                    &join_path(&item_path, key),
                    "missing required key",
                ));
            }
        }
        match (i, j) {
            (Some(i), Some(j)) => out.push((i as usize, j as usize)),
            _ => ok = false,
        }
    }
    ok.then_some(out)
}

/// Reads the sub-table `[observables.matsubara_spectrum]`: the cutoff
/// `omega_max`, the number of output frequencies `n_omega` (`400` by
/// default) and the k points; `None` when a value is invalid or the
/// cutoff is absent.
fn read_pade_parameters(
    table: &Table,
    path: &str,
    diags: &mut Vec<Diag>,
) -> Option<(PadeSpec, Vec<usize>)> {
    let mut omega_max = None;
    let mut n_omega = None;
    let mut ks = None;
    let mut present = false;
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "omega_max" => {
                present = true;
                omega_max = positive_float(entry, &key_path, diags);
            }
            "n_omega" => n_omega = integer_at_least(entry, &key_path, 2, diags),
            "k" => ks = integer_array(entry, &key_path, diags),
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
    }
    if !present {
        diags.push(Diag::nowhere(
            &join_path(path, "omega_max"),
            "missing required key",
        ));
    }
    let n_omega = usize::try_from(n_omega.unwrap_or(400)).ok()?;
    Some((
        PadeSpec {
            omega_max: omega_max?,
            n_omega,
        },
        ks.map(|list| {
            list.iter()
                .filter_map(|&x| usize::try_from(x).ok())
                .collect()
        })
        .unwrap_or_default(),
    ))
}

/// A list of integers or a single integer (a list of one): the probe
/// steps of the observables that had a single step before.
fn integer_or_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<i64>> {
    if matches!(entry.value, Value::Array(_)) {
        integer_array(entry, path, diags)
    } else {
        integer_at_least(entry, path, 0, diags).map(|t| vec![t])
    }
}

/// A window shape by name (`hann`, `blackman` or `rect`); the
/// diagnostic names the three names.
fn window_shape_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<WindowShape> {
    let Value::String(name) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!(
                "expected hann, blackman or rect, found {}",
                entry.value.type_name()
            ),
        ));
        return None;
    };
    WindowShape::from_name(name).or_else(|| {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected hann, blackman or rect, found \"{name}\""),
        ));
        None
    })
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

    /// The sub-table of `two_particle` with the Wigner parameters alone.
    const TWO_PARTICLE_MINIMAL: &str = "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\nt = [10]\nwindow = 8\nnfft = 512\n";

    /// The selection of `two_particle` (V6e of the v4 plan): the
    /// quantities, the channels, the q points and the elements, a single
    /// name or an array; the defaults are `chi` alone, no channel, every q
    /// point and every diagonal element; an unknown name and a key of the
    /// other tables are diagnostics.
    #[test]
    fn two_particle_selection_is_read() {
        let root = parse(
            "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\nt = [10]\n\
             window = 8\nnfft = 512\nquantity = [\"chi\", \"screened\"]\nchannel = \"charge\"\n\
             q = [0, 3]\nelements = [{ i = 0, j = 1 }, { i = 2, j = 2 }]\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags)
            .unwrap_or_else(|| panic!("{diags:?}"));
        assert!(diags.is_empty(), "{diags:?}");
        let spec = observables.list[0].two_particle.as_ref().unwrap();
        assert_eq!(spec.quantities, [AuxQuantity::Chi, AuxQuantity::Screened]);
        assert_eq!(spec.channels, [AuxChannel::Charge]);
        assert_eq!(spec.qs, [0, 3]);
        assert_eq!(spec.elements, [(0, 1), (2, 2)]);
        // the defaults
        let root = parse(TWO_PARTICLE_MINIMAL).unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags)
            .unwrap_or_else(|| panic!("{diags:?}"));
        assert!(diags.is_empty(), "{diags:?}");
        let spec = observables.list[0].two_particle.as_ref().unwrap();
        assert_eq!(spec.quantities, [AuxQuantity::Chi]);
        assert!(spec.channels.is_empty());
        assert!(spec.qs.is_empty());
        assert!(spec.elements.is_empty());
        // an unknown quantity and the key `k` of the other tables
        let root = parse(
            "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\nt = [10]\n\
             window = 8\nnfft = 512\nquantity = \"flux\"\nk = [0]\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.two_particle.quantity.0 (line 7): expected chi or screened, found \"flux\"",
                "observables.two_particle.k (line 8): unknown key",
            ]
        );
    }

    /// The selection of `equal_time` (V20 of the v5 plan): the keys of
    /// the selection of `two_particle` without a Wigner parameter; the
    /// defaults are `chi` alone, no channel, every q point and every
    /// diagonal element; a Wigner parameter and the key `k` are
    /// diagnostics, and the table is required.
    #[test]
    fn equal_time_selection_is_read() {
        let root = parse(
            "[observables]\nlist = [\"two_particle\", \"equal_time\"]\n\
             [observables.two_particle]\nt = [10]\nwindow = 8\nnfft = 512\nchannel = \"gw\"\n\
             [observables.equal_time]\nchannel = \"charge\"\nq = [0, 3]\n\
             elements = [{ i = 0, j = 1 }, { i = 2, j = 2 }]\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags)
            .unwrap_or_else(|| panic!("{diags:?}"));
        assert!(diags.is_empty(), "{diags:?}");
        let spec = observables.list[1].equal_time.as_ref().unwrap();
        assert!(observables.list[1].wigner.is_none());
        assert!(observables.list[1].two_particle.is_none());
        assert!(observables.list[0].equal_time.is_none());
        assert_eq!(spec.quantities, [AuxQuantity::Chi]);
        assert_eq!(spec.channels, [AuxChannel::Charge]);
        assert_eq!(spec.qs, [0, 3]);
        assert_eq!(spec.elements, [(0, 1), (2, 2)]);
        // the defaults
        let root = parse(
            "[observables]\nlist = [\"equal_time\"]\n[observables.equal_time]\nquantity = \"chi\"\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        let observables = read_observables(table, "observables", &mut diags)
            .unwrap_or_else(|| panic!("{diags:?}"));
        assert!(diags.is_empty(), "{diags:?}");
        let spec = observables.list[0].equal_time.as_ref().unwrap();
        assert_eq!(spec.quantities, [AuxQuantity::Chi]);
        assert!(spec.channels.is_empty());
        assert!(spec.qs.is_empty());
        assert!(spec.elements.is_empty());
        // a Wigner parameter and the key `k` of the other tables
        let root = parse(
            "[observables]\nlist = [\"equal_time\"]\n[observables.equal_time]\nt = [10]\nk = [0]\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.equal_time.t (line 4): unknown key",
                "observables.equal_time.k (line 5): unknown key",
            ]
        );
        // the table is required
        let root = parse("[observables]\nlist = [\"equal_time\"]\n").unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(texts, ["observables.equal_time: missing required table"]);
    }

    /// A valid table with a parameter-less observable, one with a
    /// single probe step (an array) and one with several steps, the
    /// Blackman window and k points.
    #[test]
    fn names_round_trip_and_parameters_are_read() {
        for kind in ObservableKind::ALL {
            assert_eq!(ObservableKind::from_name(kind.name()), Some(kind));
        }
        assert_eq!(ObservableKind::from_name("none"), None);
        assert_eq!(ObservableKind::ALL.len(), 20);
        let root = parse(
            "[observables]\nlist = [\"spin_density\", \"ldos\", \"tr_arpes\"]\n\
             [observables.ldos]\nt = [10]\nwindow = 8\nnfft = 512\nomega_max = 8\n\
             [observables.tr_arpes]\nk = [0, 3]\norbs = [1]\nt = [10, 20]\nwindow = 8\nnfft = 512\n\
             window_shape = \"blackman\"\n",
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
                window_shape: WindowShape::Hann,
            })
        );
        assert_eq!(observables.list[2].ks, [0, 3]);
        assert_eq!(observables.list[2].orbs, [1]);
        assert_eq!(observables.list[2].wigner.as_ref().unwrap().t, [10, 20]);
        assert_eq!(observables.list[2].wigner.as_ref().unwrap().omega_max, None);
        assert_eq!(
            observables.list[2].wigner.as_ref().unwrap().window_shape,
            WindowShape::Blackman
        );
    }

    /// `ldos` and `quasiparticle` take a list of probe steps or a single
    /// step (V6a of the v4 plan); a float is rejected in both forms.
    #[test]
    fn single_probe_step_stays_usable() {
        for kind in [ObservableKind::Ldos, ObservableKind::Quasiparticle] {
            let name = kind.name();
            for (t, expected) in [("10", vec![10]), ("[10, 20]", vec![10, 20])] {
                let text = format!(
                    "[observables]\nlist = [\"{name}\"]\n[observables.{name}]\nt = {t}\nwindow = 8\nnfft = 512\n"
                );
                let root = parse(&text).unwrap();
                let table = root.get("observables").and_then(Value::as_table).unwrap();
                let mut diags = Vec::new();
                let observables = read_observables(table, "observables", &mut diags).unwrap();
                assert!(diags.is_empty(), "{name} {t}: {diags:?}");
                assert_eq!(observables.list[0].wigner.as_ref().unwrap().t, expected);
            }
            // a float is not a step, in either form
            for t in ["1.5", "[1.5]"] {
                let text = format!(
                    "[observables]\nlist = [\"{name}\"]\n[observables.{name}]\nt = {t}\nwindow = 8\nnfft = 512\n"
                );
                let root = parse(&text).unwrap();
                let table = root.get("observables").and_then(Value::as_table).unwrap();
                let mut diags = Vec::new();
                assert!(read_observables(table, "observables", &mut diags).is_none());
                assert!(
                    diags
                        .iter()
                        .all(|d| d.to_string().contains("expected integer, found float")),
                    "{name} {t}: {diags:?}"
                );
            }
        }
    }

    /// `window_shape` takes `hann`, `blackman` or `rect` and is not a key
    /// of `tr_pes`, whose window is the probe envelope (V6c).
    #[test]
    fn window_shape_names_and_tr_pes() {
        for name in ["hann", "blackman", "rect"] {
            assert_eq!(WindowShape::from_name(name).unwrap().name(), name);
        }
        assert_eq!(WindowShape::from_name("Hamming"), None);
        let root = parse(
            "[observables]\nlist = [\"tr_arpes\", \"tr_pes\"]\n\
             [observables.tr_arpes]\nt = [10]\nwindow = 8\nnfft = 512\nwindow_shape = \"rect\"\n\
             [observables.tr_pes]\nt = [10]\nwindow = 8\nnfft = 512\nwindow_shape = \"rect\"\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        read_observables(table, "observables", &mut diags);
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            ["observables.tr_pes.window_shape (line 12): unknown key"]
        );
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
             [observables.tr_arpes]\nt = 1\nwindow = 1\nnfft = 4\n",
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
                "observables.tr_arpes (line 3): unknown table",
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
            parse("[observables]\n[observables.tr_arpes]\nt = 1\nwindow = 1\nnfft = 4\n").unwrap();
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
            "[observables]\nlist = [\"ldos\", \"phonon_spectrum\"]\n\
             [observables.ldos]\nt = 1.5\nk = [0]\nwindow = 0\nnfft = 3\n\
             [observables.phonon_spectrum]\nwindow = 1\nnfft = 4\nomega_max = -1\nfoo = 1\nwindow_shape = 2\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.ldos.t (line 4): expected integer, found float",
                "observables.ldos.k (line 5): unknown key",
                "observables.ldos.window (line 6): expected an integer >= 1, found 0",
                "observables.ldos.nfft (line 7): expected an even integer >= 2, found 3",
                "observables.phonon_spectrum.window (line 9): expected an integer >= 2, found 1",
                "observables.phonon_spectrum.omega_max (line 11): expected a float > 0, found -1",
                "observables.phonon_spectrum.foo (line 12): unknown key",
                "observables.phonon_spectrum.window_shape (line 13): expected hann, blackman or rect, found integer",
                "observables.phonon_spectrum.t: missing required key",
            ]
        );
        // the padded length must hold the window
        let root = parse(
            "[observables]\nlist = [\"dos_t\"]\n[observables.dos_t]\nt = [1]\nwindow = 8\nnfft = 16\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        assert_eq!(
            diags[0].to_string(),
            "observables.dos_t.nfft (line 6): expected an even integer >= 18, found 16"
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
        // V11: the optical response of a cluster, of a Kanamori table and
        // of a lattice
        assert!(supports("optical_conductivity", Model::Cluster));
        assert!(supports("optical_conductivity", Model::Kanamori));
        assert!(supports("optical_conductivity", Model::Lattice));
        // the single-orbital condition: the momentum-resolved spectrum on
        // every model, `quasiparticle` on a lattice-type model alone
        // V6b: the momentum-resolved spectra and the quasiparticle rows take
        // several orbitals and select them with `orbs`
        for kind in [
            ObservableKind::TrArpes,
            ObservableKind::SelfEnergy,
            ObservableKind::TrPes,
            ObservableKind::Quasiparticle,
        ] {
            assert!(kind.takes_orbs(), "{}", kind.name());
        }
        for kind in [
            ObservableKind::Ldos,
            ObservableKind::DosTime,
            ObservableKind::OpticalConductivity,
        ] {
            assert!(!kind.takes_orbs(), "{}", kind.name());
        }
        // W3: `dos_t` and `quasiparticle` on the cluster and Kanamori tables
        assert!(supports("dos_t", Model::Cluster));
        assert!(supports("dos_t", Model::Kanamori));
        assert!(supports("quasiparticle", Model::Cluster));
        assert!(supports("quasiparticle", Model::Kanamori));
        assert!(!supports("tr_arpes", Model::Cluster));
        // V6d: the Pade spectrum on every model
        for model in [
            Model::Cluster,
            Model::Kanamori,
            Model::Lattice,
            Model::Holstein,
            Model::HubbardHolstein,
        ] {
            assert!(supports("matsubara_spectrum", model), "{:?}", model);
        }
        assert!(ObservableKind::MatsubaraSpectrum.has_parameters());
        assert!(ObservableKind::MatsubaraSpectrum.takes_k());
        assert!(!ObservableKind::MatsubaraSpectrum.takes_t_array());
        // V6e: the two-particle quantities on every model, `q` and not `k`
        for model in [
            Model::Cluster,
            Model::Kanamori,
            Model::Lattice,
            Model::Holstein,
            Model::HubbardHolstein,
        ] {
            assert!(supports("two_particle", model), "{:?}", model);
            assert!(supports("equal_time", model), "{:?}", model);
        }
        assert!(ObservableKind::TwoParticle.takes_q());
        assert!(!ObservableKind::TwoParticle.takes_k());
        assert!(ObservableKind::TwoParticle.takes_t_array());
        // V20 of the v5 plan: the equal-time correlations on the same models
        assert!(ObservableKind::EqualTime.takes_q());
        assert!(!ObservableKind::EqualTime.takes_k());
        assert!(!ObservableKind::EqualTime.takes_t_array());
        assert!(ObservableKind::EqualTime.has_parameters());
        assert_eq!(ObservableKind::EqualTime.file(), "equal_time.txt");
        assert!(ObservableKind::PhononSpectrum.has_parameters());
        assert!(!ObservableKind::PhononOccupation.has_parameters());
        assert!(ObservableKind::TrArpes.takes_t_array());
        assert!(ObservableKind::Quasiparticle.takes_t_array());
        assert!(ObservableKind::Ldos.takes_t_array());
        assert!(!ObservableKind::PhononOccupation.has_parameters());
        assert!(ObservableKind::TrArpes.takes_k());
        assert_eq!(ObservableKind::PhononSpectrum.file(), "phonon_spectrum.txt");
        // the total double occupancy: the electron tables with the on-site U alone
        assert!(supports("double_occupancy_total", Model::Cluster));
        assert!(!supports("double_occupancy_total", Model::Kanamori));
        assert!(supports("double_occupancy_total", Model::Lattice));
        assert!(!supports("double_occupancy_total", Model::Holstein));
        assert!(supports("double_occupancy_total", Model::HubbardHolstein));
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
        assert!(supports("self_energy", Model::Cluster));
        assert!(supports("self_energy", Model::Kanamori));
        assert!(ObservableKind::SelfEnergy.takes_orbs());
        assert!(ObservableKind::SelfEnergy.takes_k());
        assert!(ObservableKind::SelfEnergy.takes_t_array());
        assert!(ObservableKind::SelfEnergy.has_parameters());
        assert_eq!(ObservableKind::SelfEnergy.file(), "self_energy.txt");
        // W2: the photoemission intensity, the same parameters as tr_arpes
        // and the padded length of the step-sampled correlation function
        assert!(supports("tr_pes", Model::Lattice));
        assert!(supports("tr_pes", Model::Holstein));
        assert!(supports("tr_pes", Model::Cluster));
        assert!(supports("tr_pes", Model::Kanamori));
        assert!(ObservableKind::TrPes.takes_orbs());
        assert!(ObservableKind::TrPes.takes_k());
        assert!(ObservableKind::TrPes.takes_t_array());
        assert_eq!(ObservableKind::TrPes.file(), "tr_pes.txt");
        assert_eq!(ObservableKind::TrPes.min_nfft(8), 34);
        assert_eq!(ObservableKind::TrArpes.min_nfft(8), 18);
        assert!(ObservableKind::PhononSpectrum.takes_t_array());
    }

    /// The keys of `optical_conductivity` (V11 of the v4 plan): `axis`,
    /// an integer or an array (the first axis alone when absent) and
    /// `drude` (`false` when absent); an empty array, a value of the
    /// wrong type and the key of another table are diagnostics; the
    /// summary echoes an axis other than the first and a `drude = true`.
    #[test]
    fn optical_keys_are_read() {
        let read = |text: &str| {
            let root = parse(text).unwrap();
            let table = root.get("observables").and_then(Value::as_table).unwrap();
            let mut diags = Vec::new();
            let out = read_observables(table, "observables", &mut diags);
            (out, diags)
        };
        const BASE: &str = "[observables]\nlist = [\"optical_conductivity\"]\n\
                            [observables.optical_conductivity]\nt = [10]\nwindow = 8\nnfft = 256\n";
        // the defaults: the first axis, no estimate, nothing echoed
        let (out, diags) = read(BASE);
        assert!(diags.is_empty(), "{diags:?}");
        let observables = out.unwrap();
        let spec = observables.list[0].optical.as_ref().unwrap();
        assert_eq!(spec.axes, [0]);
        assert!(!spec.drude);
        assert!(!observables.to_string().contains(".axis = "));
        // the keys given, in either form
        let text = format!("{BASE}axis = [0, 1]\ndrude = true\n");
        let (out, diags) = read(&text);
        assert!(diags.is_empty(), "{diags:?}");
        let observables = out.unwrap();
        let spec = observables.list[0].optical.as_ref().unwrap();
        assert_eq!(spec.axes, [0, 1]);
        assert!(spec.drude);
        let summary = observables.to_string();
        assert!(summary.contains("observables.optical_conductivity.axis = 0 1\n"));
        assert!(summary.contains("observables.optical_conductivity.drude = true\n"));
        let (out, diags) = read(&format!("{BASE}axis = 1\n"));
        assert!(diags.is_empty(), "{diags:?}");
        assert_eq!(out.unwrap().list[0].optical.as_ref().unwrap().axes, [1]);
        // an empty array, a value of the wrong type and the key of
        // another table
        let (out, diags) = read(&format!("{BASE}axis = []\ndrude = 1\nk = [0]\n"));
        assert!(out.is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.optical_conductivity.axis (line 7): expected at least one axis",
                "observables.optical_conductivity.drude (line 8): expected boolean, found integer",
                "observables.optical_conductivity.k (line 9): unknown key",
            ]
        );
    }

    /// The keys `response` and `eps` of `optical_conductivity` (V14 of
    /// the v4 plan): the bubble and the default amplitude when absent,
    /// nothing echoed then; the conserving level and its amplitude are
    /// echoed; an unknown name and a non-positive amplitude are
    /// diagnostics.
    #[test]
    fn response_and_eps_are_read() {
        let read = |text: &str| {
            let root = parse(text).unwrap();
            let table = root.get("observables").and_then(Value::as_table).unwrap();
            let mut diags = Vec::new();
            let out = read_observables(table, "observables", &mut diags);
            (out, diags)
        };
        const BASE: &str = "[observables]\nlist = [\"optical_conductivity\"]\n\
                            [observables.optical_conductivity]\nt = [10]\nwindow = 8\nnfft = 256\n";
        let (out, diags) = read(BASE);
        assert!(diags.is_empty(), "{diags:?}");
        let observables = out.unwrap();
        let spec = observables.list[0].optical.as_ref().unwrap();
        assert_eq!(spec.response, Response::Bubble);
        assert_eq!(spec.eps, DEFAULT_EPS);
        assert!(!observables.to_string().contains(".response = "));
        let text = format!("{BASE}response = \"conserving\"\neps = 0.5\n");
        let (out, diags) = read(&text);
        assert!(diags.is_empty(), "{diags:?}");
        let observables = out.unwrap();
        let spec = observables.list[0].optical.as_ref().unwrap();
        assert_eq!(spec.response, Response::Conserving);
        assert_eq!(spec.eps, 0.5);
        let summary = observables.to_string();
        assert!(summary.contains("observables.optical_conductivity.response = conserving\n"));
        assert!(summary.contains("observables.optical_conductivity.eps = "));
        let (out, diags) = read(&format!("{BASE}response = \"rpa\"\neps = 0\n"));
        assert!(out.is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.optical_conductivity.response (line 7): expected bubble or conserving, found \"rpa\"",
                "observables.optical_conductivity.eps (line 8): expected a float > 0, found 0",
            ]
        );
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

    /// V34 of the v5 plan: `dos` is `dos_t`. The name in the list and its
    /// sub-table name the replacement, whose `t` is an array.
    #[test]
    fn dos_names_dos_t() {
        let root = parse(
            "[observables]\nlist = [\"ldos\", \"dos\"]\n\
             [observables.ldos]\nt = 10\nwindow = 8\nnfft = 64\n\
             [observables.dos]\nt = 10\nwindow = 8\nnfft = 64\n",
        )
        .unwrap();
        let table = root.get("observables").and_then(Value::as_table).unwrap();
        let mut diags = Vec::new();
        assert!(read_observables(table, "observables", &mut diags).is_none());
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                format!("observables.list.1 (line 2): {DOS_IS_DOS_T}"),
                format!("observables.dos (line 7): {DOS_IS_DOS_T}"),
            ]
        );
        assert!(ObservableKind::from_name("dos").is_none());
    }
}
