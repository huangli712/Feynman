//
// Project : QuYuan (曲院)
// File    : src/config/lattice.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the typed [lattice] table
//

//! The typed `[lattice]` table (`docs/theory/lattice.md`, section 1): the
//! k grid `nk`, the lattice vectors, the basis, the orbitals, the on-site
//! energies, the hopping terms with their lattice vectors, the on-site
//! interaction, the non-local bonds, the Kanamori lists of a site with
//! several orbitals and their listed pairs
//! (`docs/theory/kpoint-kanamori.md`, section 1), the chemical potential, the Peierls
//! pulse `[lattice.field]` and the drives `[[lattice.drive]]`. The
//! structural checks of the model (`Lattice::new`) are reported here as
//! diagnostics with their key paths, so a file is rejected before a
//! lattice is built.

use std::cmp::Ordering;

use crate::config::cluster::{DriveSpec, Target};
use crate::config::value::{Diag, Entry, Table, Value};
use crate::model::{Coupling, Lattice, LatticeError, Pulse, Term};

use crate::config::cluster::{check_targets, drive_array, float_array, float_value, pair_array};
use crate::config::cluster::{integer_at_least, name_value, table_index};
use crate::config::value::join_path;

/// The names of the approximations of the `[lattice]` table, the first
/// being the default.
pub const LATTICE_APPROXIMATIONS: &[&str] = &["hf", "2b", "gw", "tpp", "tph", "toa", "flex"];

/// One hopping term or one non-local density-density bond of the table.
#[derive(Clone, Debug, PartialEq)]
pub struct LatticeTerm {
    /// The site-orbital of the first end, `site * orbitals + orbital`.
    pub a: usize,

    /// The site-orbital of the second end.
    pub b: usize,

    /// The lattice vector to the cell of the second end, in units of the
    /// lattice vectors.
    pub r: Vec<i64>,

    /// The amplitude `t` of a hopping or `v` of a bond.
    pub value: f64,
}

/// The typed `[lattice.field]` table: the pulse, or the table of samples
/// of the field, along a Cartesian direction.
#[derive(Clone, Debug, PartialEq)]
pub struct PulseSpec {
    /// The field amplitude `e0`.
    pub e0: f64,

    /// The frequency `omega`.
    pub omega: f64,

    /// The center `t0` of the envelope.
    pub t0: f64,

    /// The width `w` of the envelope.
    pub width: f64,

    /// The Cartesian direction `axis` of the field, as written (the model
    /// normalizes it); empty for the first axis.
    pub axis: Vec<f64>,

    /// The samples `(t, e)` of the key `table`; empty for the pulse (the
    /// four keys above are then required).
    pub table: Vec<(f64, f64)>,
}

impl PulseSpec {
    /// The field of the spec: the samples, or the pulse; along `axis`
    /// when the key is given.
    pub fn pulse(&self) -> Pulse {
        let pulse = if self.table.is_empty() {
            Pulse::new(self.e0, self.omega, self.t0, self.width)
        } else {
            Pulse::sampled(self.table.clone())
        };
        if self.axis.is_empty() {
            pulse
        } else {
            pulse.along(self.axis.clone())
        }
    }
}

/// The typed `[lattice]` table.
#[derive(Clone, Debug, PartialEq)]
pub struct LatticeSpec {
    /// Points per axis of the k grid.
    pub nk: Vec<usize>,

    /// The approximation: `hf`, `2b`, `gw`, `tpp`, `tph`, `toa` or `flex`
    /// for the `[lattice]` table, `migdal` for `[holstein]` and `2b+migdal` for
    /// `[hubbard-holstein]`; the first name of the table by default.
    pub approximation: String,

    /// The lattice vectors, row by row; the identity by default.
    pub lattice: Vec<Vec<f64>>,

    /// The positions of the basis sites, one row per site; the origin by
    /// default.
    pub basis: Vec<Vec<f64>>,

    /// Orbitals per site.
    pub orbitals: usize,

    /// On-site energies per site-orbital.
    pub onsite: Vec<f64>,

    /// The hopping terms, in file order.
    pub hopping: Vec<LatticeTerm>,

    /// The on-site interaction per site-orbital.
    pub u: Vec<f64>,

    /// The Zeeman field per site-orbital: one entry (a constant field for
    /// every site-orbital) or one per site-orbital; the constant zero
    /// without the key.
    pub zeeman: Vec<f64>,

    /// The Kanamori `U'` per site-orbital (`docs/theory/kpoint-kanamori.md`,
    /// section 1); zeros without the key.
    pub up: Vec<f64>,

    /// The Kanamori `J` per site-orbital; zeros without the key.
    pub j: Vec<f64>,

    /// The Kanamori `U'` of listed pairs of site-orbitals, `(a, b, U')`
    /// with `a < b` of one site of a cell: the pair takes it instead of
    /// the average of the two orbitals.
    pub up_pair: Vec<(usize, usize, f64)>,

    /// The Kanamori `J` of listed pairs of site-orbitals.
    pub j_pair: Vec<(usize, usize, f64)>,

    /// The Kanamori pair-hopping `J'` per site-orbital; equal to `j` by
    /// default.
    pub jp: Vec<f64>,

    /// The Kanamori `J'` of listed pairs of site-orbitals.
    pub jp_pair: Vec<(usize, usize, f64)>,

    /// The non-local bonds, in file order.
    pub v: Vec<LatticeTerm>,

    /// The chemical potential.
    pub mu: f64,

    /// The Peierls pulse.
    pub field: Option<PulseSpec>,

    /// The electron-phonon coupling per q point: one entry (a constant
    /// coupling) or one per q point; empty without the phonon keys.
    pub g: Vec<f64>,

    /// The phonon frequency per q point: one entry or one per q point;
    /// empty without the phonon keys.
    pub omega: Vec<f64>,

    /// The drives, in file order.
    pub drives: Vec<DriveSpec>,
}

impl LatticeSpec {
    /// Number of basis sites.
    pub fn n_sites(&self) -> usize {
        self.basis.len()
    }

    /// Number of site-orbitals.
    pub fn n_site_orbitals(&self) -> usize {
        self.basis.len() * self.orbitals
    }

    /// Whether the table carries a Kanamori coupling: the criterion of
    /// `Lattice::has_kanamori` without building the lattice, as the checks
    /// of the configuration run before the structural ones of the model.
    /// At least two orbitals per site and a non-zero `U'`, `J` or `J'` at
    /// some time (the value after a drive counts), or a listed pair of
    /// orbitals.
    pub fn has_kanamori(&self) -> bool {
        let driven = |list: &[f64], target: fn(usize) -> Target| {
            list.iter().enumerate().any(|(i, &x)| {
                x != 0.0
                    || self
                        .drives
                        .iter()
                        .any(|d| d.target == target(i) && d.v1 != 0.0)
            })
        };
        self.orbitals > 1
            && (driven(&self.up, Target::Up)
                || driven(&self.j, Target::J)
                || driven(&self.jp, Target::Jp)
                || !self.up_pair.is_empty()
                || !self.j_pair.is_empty()
                || !self.jp_pair.is_empty())
    }

    /// Builds the lattice with every drive applied to its coupling (a
    /// coupling without a drive is constant), the pulse and the Kanamori
    /// lists attached (`docs/theory/kpoint-kanamori.md`, section 1).
    pub fn lattice(&self) -> Result<Lattice, LatticeError> {
        let driven =
            |base: f64, target: Target| match self.drives.iter().find(|d| d.target == target) {
                Some(d) => Coupling::driven(base, d.v1, d.drive()),
                None => Coupling::constant(base),
            };
        let eps = (0..self.n_site_orbitals())
            .map(|i| driven(self.onsite[i], Target::Onsite(i)))
            .collect();
        let hopping = self
            .hopping
            .iter()
            .enumerate()
            .map(|(k, t)| Term {
                a: t.a,
                b: t.b,
                r: t.r.clone(),
                c: driven(t.value, Target::Hopping(k)),
            })
            .collect();
        let u = (0..self.n_site_orbitals())
            .map(|i| driven(self.u[i], Target::U(i)))
            .collect();
        let n = self.n_site_orbitals();
        let up = (0..n).map(|i| driven(self.up[i], Target::Up(i))).collect();
        let j = (0..n).map(|i| driven(self.j[i], Target::J(i))).collect();
        let jp = (0..n).map(|i| driven(self.jp[i], Target::Jp(i))).collect();
        let zeeman = if self.zeeman.len() == 1 {
            vec![driven(self.zeeman[0], Target::Zeeman(None)); n]
        } else {
            (0..n)
                .map(|i| driven(self.zeeman[i], Target::Zeeman(Some(i))))
                .collect()
        };
        let v = self
            .v
            .iter()
            .enumerate()
            .map(|(k, t)| Term {
                a: t.a,
                b: t.b,
                r: t.r.clone(),
                c: driven(t.value, Target::V(k)),
            })
            .collect();
        let lattice = Lattice::new(
            self.nk.clone(),
            self.lattice.clone(),
            self.basis.clone(),
            self.orbitals,
            eps,
            hopping,
            u,
            v,
            driven(self.mu, Target::Mu),
        )?
        .with_zeeman(zeeman)?
        // the Kanamori lists: a lattice without a non-zero list keeps its
        // density-density form (`Lattice::has_kanamori`)
        .with_kanamori(j, up)?
        .with_pair_hopping(jp, self.jp_pair.clone())?;
        let lattice = if self.up_pair.is_empty() && self.j_pair.is_empty() {
            lattice
        } else {
            lattice.with_kanamori_pairs(self.up_pair.clone(), self.j_pair.clone())?
        };
        Ok(match &self.field {
            Some(p) => lattice.with_pulse(p.pulse()),
            None => lattice,
        })
    }
}

/// Reads the model table at `path`: the spec when `required`, otherwise
/// `None` after the validation; every problem is reported with its key
/// path and line. Every key is optional: `nk` defaults to `[1]`,
/// `lattice` to the identity, `basis` to one site at the origin,
/// `orbitals` to 1, `onsite` and `u` to zeros, `mu` to 0. The Zeeman field
/// `zeeman` takes one constant or one value per site-orbital (default 0)
/// with the drive targets `zeeman` and `zeeman.i`. With `phonons`
/// the table is a Holstein table and takes the coupling `g` and the
/// frequency `omega` (one constant or one value per q point, `omega > 0`,
/// coupling) and `g.i` (one value per q point), and the same for the
/// frequency, `omega` and `omega.i`. A table with one site-orbital (one
/// q point) reads the indexed target `zeeman.0` (`g.0`, `omega.0`) as the
/// constant target, the form its single entry has (V15 of the v5 plan).
/// The key `approximation` takes one of `approximations`, whose first
/// name is the default. The Kanamori lists `up`, `j` and `jp`, one value
/// per site-orbital (`jp` equal to `j` by default), and their listed
/// pairs `up_pair`, `j_pair` and `jp_pair` are read on every lattice
/// table; the phonon tables report them (`typed.rs`).
///
/// A profile (`required` unset) is checked on its keys and their types;
/// the lengths, the indices, the drive targets and the frequencies are
/// checked on the merged instance (`resolve`), where the sizes and the
/// other keys are known.
pub fn read_lattice(
    table: &Table,
    path: &str,
    required: bool,
    phonons: bool,
    approximations: &'static [&'static str],
    diags: &mut Vec<Diag>,
) -> Option<LatticeSpec> {
    let mut nk = None;
    let mut lattice = None;
    let mut basis = None;
    let mut orbitals = None;
    let mut onsite = None;
    let mut u = None;
    let mut zeeman = None;
    let mut up = None;
    let mut j = None;
    let mut jp = None;
    // the listed pairs are read once the sizes are known
    let mut up_pair_entry = None;
    let mut j_pair_entry = None;
    let mut jp_pair_entry = None;
    let mut mu = None;
    let mut field = None;
    let mut drives = None;
    let mut g = None;
    let mut omega = None;
    let mut approximation = None;
    // the terms are read once the sizes are known
    let mut hopping_entry = None;
    let mut v_entry = None;
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "nk" => nk = integer_array(entry, &key_path, diags),
            "approximation" => approximation = name_value(entry, &key_path, approximations, diags),
            "lattice" => lattice = float_matrix(entry, &key_path, diags),
            "basis" => basis = float_matrix(entry, &key_path, diags),
            "orbitals" => orbitals = integer_at_least(entry, &key_path, 1, diags),
            "onsite" => onsite = float_array(entry, &key_path, diags),
            "u" => u = float_array(entry, &key_path, diags),
            "up" => up = float_array(entry, &key_path, diags),
            "j" => j = float_array(entry, &key_path, diags),
            "jp" => jp = float_array(entry, &key_path, diags),
            "up_pair" => up_pair_entry = Some(entry),
            "j_pair" => j_pair_entry = Some(entry),
            "jp_pair" => jp_pair_entry = Some(entry),
            "zeeman" => zeeman = scalar_or_array(entry, &key_path, diags),
            "hopping" => hopping_entry = Some(entry),
            "v" => v_entry = Some(entry),
            "mu" => mu = float_value(entry, &key_path, diags),
            "field" => field = pulse_table(entry, &key_path, diags),
            "drive" => drives = drive_array(entry, &key_path, false, phonons, true, diags),
            "g" if phonons => g = scalar_or_array(entry, &key_path, diags),
            "omega" if phonons => omega = scalar_or_array(entry, &key_path, diags),
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
    }
    let dim = nk.as_ref().map(|n| n.len());
    // the dimensions of the lattice vectors and the basis against the grid
    if let (Some(dim), Some(vectors)) = (dim, lattice.as_ref()) {
        if vectors.len() != dim {
            diags.push(Diag::nowhere(
                &join_path(path, "lattice"),
                format!("expected {dim} lattice vectors, found {}", vectors.len()),
            ));
        }
        for (i, row) in vectors.iter().enumerate() {
            if row.len() != dim {
                diags.push(Diag::nowhere(
                    &join_path(&join_path(path, "lattice"), &i.to_string()),
                    format!("expected {dim} components, found {}", row.len()),
                ));
            }
        }
        if vectors.len() == dim && vectors.iter().all(|r| r.len() == dim) && !nonsingular(vectors) {
            diags.push(Diag::nowhere(
                &join_path(path, "lattice"),
                "the lattice vectors are singular",
            ));
        }
    }
    if let Some(sites) = basis.as_ref() {
        if sites.is_empty() {
            diags.push(Diag::nowhere(
                &join_path(path, "basis"),
                "the basis has no site",
            ));
        }
        if let Some(dim) = dim {
            for (alpha, tau) in sites.iter().enumerate() {
                if tau.len() != dim {
                    diags.push(Diag::nowhere(
                        &join_path(&join_path(path, "basis"), &alpha.to_string()),
                        format!("expected {dim} components, found {}", tau.len()),
                    ));
                }
            }
        }
    }
    // The checks below need the sizes of the table or the form of its
    // other keys. A profile has neither (the lists of a table of several
    // site-orbitals, a drive whose list is in the base file), so it makes
    // no report here: `resolve` makes them on the merged instance.
    let mut deferred = Vec::new();
    let diags = if required { diags } else { &mut deferred };
    let n = basis
        .as_ref()
        .filter(|b| !b.is_empty())
        .map(|b| b.len())
        .or(Some(1))
        .map(|sites| sites * orbitals.unwrap_or(1));
    let hopping =
        hopping_entry.and_then(|e| term_array(e, &join_path(path, "hopping"), "t", n, dim, diags));
    let v = v_entry.and_then(|e| term_array(e, &join_path(path, "v"), "v", n, dim, diags));
    let mut pair = |entry: Option<&Entry>, key: &str, value_key: &str| {
        entry.and_then(|e| {
            pair_array(
                e,
                &join_path(path, key),
                value_key,
                n,
                orbitals.unwrap_or(1),
                diags,
            )
        })
    };
    let up_pair = pair(up_pair_entry, "up_pair", "up");
    let j_pair = pair(j_pair_entry, "j_pair", "j");
    let jp_pair = pair(jp_pair_entry, "jp_pair", "jp");
    for (key, list) in [
        ("onsite", onsite.as_ref()),
        ("u", u.as_ref()),
        ("up", up.as_ref()),
        ("j", j.as_ref()),
        ("jp", jp.as_ref()),
    ] {
        if let (Some(n), Some(list)) = (n, list)
            && list.len() != n
        {
            diags.push(Diag::at(
                &join_path(path, key),
                table.line_of(key),
                format!("expected {n} entries, found {}", list.len()),
            ));
        }
    }
    // a table with one site-orbital (one q point) reads the indexed
    // target of its single entry as the constant target, the form the
    // model is built with (V15 of the v5 plan)
    if let Some(drives) = drives.as_mut() {
        let one_site_orbital = n.unwrap_or(1) == 1;
        let one_point = nk.as_ref().map_or(1, |n| n.iter().product::<usize>()) == 1;
        for drive in drives {
            drive.target = match drive.target {
                Target::Zeeman(Some(0)) if one_site_orbital => Target::Zeeman(None),
                Target::G(Some(0)) if one_point => Target::G(None),
                Target::Omega(Some(0)) if one_point => Target::Omega(None),
                other => other,
            };
        }
    }
    if let Some(drives) = &drives {
        let tuples = |terms: &Option<Vec<LatticeTerm>>| -> Option<Vec<(usize, usize, f64)>> {
            terms
                .as_ref()
                .map(|t| t.iter().map(|x| (x.a, x.b, x.value)).collect())
        };
        let (h, v) = (tuples(&hopping), tuples(&v));
        check_targets(
            drives,
            path,
            n.unwrap_or(1),
            onsite.as_deref(),
            u.as_deref(),
            up.as_deref(),
            j.as_deref(),
            zeeman.as_deref(),
            jp.as_deref(),
            h.as_deref(),
            v.as_deref(),
            diags,
        );
    }
    let scalar = |g: &Option<Vec<f64>>| g.as_ref().is_none_or(|x| x.len() == 1);
    // the Zeeman key: one constant or one value per site-orbital, the
    // drive targets against its form
    if let Some(list) = zeeman.as_ref()
        && list.len() != 1
        && list.len() != n.unwrap_or(1)
    {
        diags.push(Diag::at(
            &join_path(path, "zeeman"),
            table.line_of("zeeman"),
            format!(
                "expected 1 or {} entries, found {}",
                n.unwrap_or(1),
                list.len()
            ),
        ));
    }
    if let Some(drives) = &drives {
        for (k, drive) in drives.iter().enumerate() {
            let key_path = join_path(&join_path(path, "drive"), &k.to_string());
            match drive.target {
                Target::Zeeman(Some(_)) if scalar(&zeeman) => diags.push(Diag::nowhere(
                    &key_path,
                    "drive of zeeman.i needs one zeeman per site-orbital: a single entry is the constant field, drive `zeeman` without the index",
                )),
                Target::Zeeman(None) if !scalar(&zeeman) => diags.push(Diag::nowhere(
                    &key_path,
                    "drive of zeeman needs a constant zeeman; drive zeeman.i for one site-orbital",
                )),
                _ => {}
            }
        }
    }
    // the phonon keys: one constant or one value per q point, a positive
    // frequency, the drive targets against the form of `g`
    let nq = nk.as_ref().map_or(1, |n| n.iter().product::<usize>());
    if phonons {
        for (key, list) in [("g", g.as_ref()), ("omega", omega.as_ref())] {
            if let Some(list) = list
                && list.len() != 1
                && list.len() != nq
            {
                diags.push(Diag::at(
                    &join_path(path, key),
                    table.line_of(key),
                    format!("expected 1 or {nq} entries, found {}", list.len()),
                ));
            }
        }
        if let Some(omega) = &omega
            && let Some(i) = omega
                .iter()
                .position(|&w| w.partial_cmp(&0.0) != Some(Ordering::Greater))
        {
            diags.push(Diag::at(
                &join_path(path, "omega"),
                table.line_of("omega"),
                format!("expected a positive frequency, found {}", omega[i]),
            ));
        }
        if let Some(drives) = &drives {
            for (k, drive) in drives.iter().enumerate() {
                let key_path = join_path(&join_path(path, "drive"), &k.to_string());
                match drive.target {
                    Target::G(Some(_)) if scalar(&g) => diags.push(Diag::nowhere(
                        &key_path,
                        "drive of g.i needs one g per q point: a single entry is the constant coupling, drive `g` without the index",
                    )),
                    Target::G(Some(i)) if g.as_ref().is_some_and(|x| i >= x.len()) => diags.push(
                        Diag::nowhere(&key_path, "drive of g.i beyond the entries of the table"),
                    ),
                    Target::G(None) if !scalar(&g) => diags.push(Diag::nowhere(
                        &key_path,
                        "drive of g needs a constant g; drive g.i for one q point",
                    )),
                    Target::Omega(Some(_)) if scalar(&omega) => diags.push(Diag::nowhere(
                        &key_path,
                        "drive of omega.i needs one omega per q point: a single entry is the constant frequency, drive `omega` without the index",
                    )),
                    Target::Omega(Some(i)) if omega.as_ref().is_some_and(|x| i >= x.len()) => diags
                        .push(Diag::nowhere(
                            &key_path,
                            "drive of omega.i beyond the entries of the table",
                        )),
                    Target::Omega(None) if !scalar(&omega) => diags.push(Diag::nowhere(
                        &key_path,
                        "drive of omega needs a constant omega; drive omega.i for one q point",
                    )),
                    _ => {}
                }
            }
        }
    }
    if !required {
        return None;
    }
    let nk = nk.unwrap_or_else(|| vec![1]);
    let dim = nk.len();
    let lattice = lattice.unwrap_or_else(|| {
        (0..dim)
            .map(|i| (0..dim).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
            .collect()
    });
    let basis = basis
        .filter(|b| !b.is_empty())
        .unwrap_or_else(|| vec![vec![0.0; dim]]);
    let orbitals = orbitals.unwrap_or(1);
    let n = basis.len() * orbitals;
    let zeros = || vec![0.0; n];
    let u = u.filter(|x| x.len() == n).unwrap_or_else(zeros);
    let onsite = onsite.filter(|x| x.len() == n).unwrap_or_else(zeros);
    let j = j.filter(|x| x.len() == n).unwrap_or_else(zeros);
    let jp = jp.filter(|x| x.len() == n).unwrap_or_else(|| j.clone());
    let valid = |t: &LatticeTerm| t.a < n && t.b < n && t.r.len() == dim;
    Some(LatticeSpec {
        nk,
        approximation: approximation.unwrap_or_else(|| approximations[0].to_string()),
        lattice,
        basis,
        orbitals,
        onsite,
        hopping: hopping
            .map(|t| t.into_iter().filter(valid).collect())
            .unwrap_or_default(),
        u,
        up: up.filter(|x| x.len() == n).unwrap_or_else(zeros),
        j,
        up_pair: up_pair.unwrap_or_default(),
        j_pair: j_pair.unwrap_or_default(),
        jp,
        jp_pair: jp_pair.unwrap_or_default(),
        zeeman: zeeman
            .filter(|x| x.len() == 1 || x.len() == n)
            .unwrap_or_else(|| vec![0.0]),
        v: v.map(|t| t.into_iter().filter(valid).collect())
            .unwrap_or_default(),
        mu: mu.unwrap_or(0.0),
        field,
        g: if phonons {
            g.filter(|x| x.len() == 1 || x.len() == nq)
                .unwrap_or_else(|| vec![0.0])
        } else {
            Vec::new()
        },
        omega: if phonons {
            omega
                .filter(|x| x.len() == 1 || x.len() == nq)
                .unwrap_or_else(|| vec![1.0])
        } else {
            Vec::new()
        },
        drives: drives.unwrap_or_default(),
    })
}

/// A float or an array of floats (integers accepted): a scalar becomes a
/// list of one entry; `None` when not a number or an array, or when an
/// element is invalid.
fn scalar_or_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<f64>> {
    match entry.value {
        Value::Float(_) | Value::Integer(_) => float_value(entry, path, diags).map(|x| vec![x]),
        Value::Array(_) => float_array(entry, path, diags),
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!("expected float or array, found {}", entry.value.type_name()),
            ));
            None
        }
    }
}

/// An array of integers; `None` when not an array or an element is invalid.
pub(crate) fn integer_vector(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<i64>> {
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
    for (k, item) in items.iter().enumerate() {
        match item {
            Value::Integer(n) => out.push(*n),
            other => {
                diags.push(Diag::nowhere(
                    &join_path(path, &k.to_string()),
                    format!("expected integer, found {}", other.type_name()),
                ));
                ok = false;
            }
        }
    }
    ok.then_some(out)
}

/// A non-empty array of integers of at least 1; `None` when not an array
/// or an element is invalid.
fn integer_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<usize>> {
    let Value::Array(items) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected array, found {}", entry.value.type_name()),
        ));
        return None;
    };
    if items.is_empty() {
        diags.push(Diag::at(path, entry.line, "expected at least one entry"));
        return None;
    }
    let mut out = Vec::with_capacity(items.len());
    let mut ok = true;
    for (k, item) in items.iter().enumerate() {
        match item {
            Value::Integer(n) if *n >= 1 => out.push(*n as usize),
            Value::Integer(n) => {
                diags.push(Diag::nowhere(
                    &join_path(path, &k.to_string()),
                    format!("expected an integer >= 1, found {n}"),
                ));
                ok = false;
            }
            other => {
                diags.push(Diag::nowhere(
                    &join_path(path, &k.to_string()),
                    format!("expected integer, found {}", other.type_name()),
                ));
                ok = false;
            }
        }
    }
    ok.then_some(out)
}

/// An array of terms, each an inline table `{ oi, oj, r, <value_key> }`;
/// `None` when not an array or an element is invalid. The indices are
/// checked against `n`, the lattice vector against `dim`, and a term
/// joining a site-orbital to itself over `r = 0` is reported.
fn term_array(
    entry: &Entry,
    path: &str,
    value_key: &str,
    n: Option<usize>,
    dim: Option<usize>,
    diags: &mut Vec<Diag>,
) -> Option<Vec<LatticeTerm>> {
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
    for (k, item) in items.iter().enumerate() {
        let item_path = join_path(path, &k.to_string());
        let Value::Table(table) = item else {
            diags.push(Diag::nowhere(
                &item_path,
                format!(
                    "expected an inline table {{ oi, oj, r, {value_key} }}, found {}",
                    item.type_name()
                ),
            ));
            ok = false;
            continue;
        };
        for sub in &table.entries {
            let known = ["oi", "oj", "r", value_key].contains(&sub.key.as_str());
            if !known {
                diags.push(Diag::nowhere(
                    &join_path(&item_path, &sub.key),
                    "unknown key",
                ));
                ok = false;
            }
        }
        let a = table_index(table, "oi", &item_path, diags);
        let b = table_index(table, "oj", &item_path, diags);
        let r_path = join_path(&item_path, "r");
        let r = table
            .entry("r")
            .map(|e| integer_vector(e, &r_path, diags))
            .unwrap_or_else(|| {
                diags.push(Diag::nowhere(&r_path, "missing required key"));
                None
            });
        let value_path = join_path(&item_path, value_key);
        let x = table
            .entry(value_key)
            .map(|e| float_value(e, &value_path, diags));
        if x.is_none() {
            diags.push(Diag::nowhere(&value_path, "missing required key"));
        }
        match (a, b, r, x.flatten()) {
            (Some(a), Some(b), Some(r), Some(value)) => {
                let mut bad = false;
                for (name, i) in [("oi", a), ("oj", b)] {
                    if n.is_some_and(|n| i >= n) {
                        diags.push(Diag::nowhere(
                            &join_path(&item_path, name),
                            format!(
                                "site-orbital {i} out of range: the lattice has {} site-orbitals",
                                n.unwrap_or(0)
                            ),
                        ));
                        bad = true;
                    }
                }
                if let Some(dim) = dim
                    && r.len() != dim
                {
                    diags.push(Diag::nowhere(
                        &r_path,
                        format!("expected {dim} components, found {}", r.len()),
                    ));
                    bad = true;
                }
                if a == b && r.iter().all(|&x| x == 0) {
                    diags.push(Diag::nowhere(
                        &item_path,
                        "the term joins a site-orbital to itself in the same cell",
                    ));
                    bad = true;
                }
                if bad {
                    ok = false;
                } else {
                    out.push(LatticeTerm { a, b, r, value });
                }
            }
            _ => ok = false,
        }
    }
    ok.then_some(out)
}

/// An array of arrays of floats (integers accepted); `None` when not an
/// array of arrays or an element is invalid.
fn float_matrix(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<Vec<f64>>> {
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
    for (k, item) in items.iter().enumerate() {
        let Value::Array(row) = item else {
            diags.push(Diag::nowhere(
                &join_path(path, &k.to_string()),
                format!("expected array, found {}", item.type_name()),
            ));
            ok = false;
            continue;
        };
        let mut values = Vec::with_capacity(row.len());
        for (l, x) in row.iter().enumerate() {
            match x {
                Value::Float(x) => values.push(*x),
                Value::Integer(n) => values.push(*n as f64),
                other => {
                    diags.push(Diag::nowhere(
                        &join_path(&join_path(path, &k.to_string()), &l.to_string()),
                        format!("expected float, found {}", other.type_name()),
                    ));
                    ok = false;
                }
            }
        }
        out.push(values);
    }
    ok.then_some(out)
}

/// The `[lattice.field]` table: the pulse `e0`, `omega`, `t0` and `width`
/// (every key required), or the samples `table = [{ t, e }, ...]` of the
/// field (at least two, at increasing times; the four keys of the pulse
/// are then not required and have no effect); `axis` is the optional
/// Cartesian direction of the field. `None` when not a table or a key is
/// invalid.
pub(crate) fn pulse_table(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<PulseSpec> {
    let Value::Table(table) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected table, found {}", entry.value.type_name()),
        ));
        return None;
    };
    // a float key: `None` when absent, `Some(None)` when invalid
    let mut float = |key: &str| -> Option<Option<f64>> {
        table
            .entry(key)
            .map(|e| float_value(e, &join_path(path, key), diags))
    };
    let keys = [float("e0"), float("omega"), float("t0"), float("width")];
    let mut axis = None;
    let mut samples = None;
    for sub in &table.entries {
        let key_path = join_path(path, &sub.key);
        match sub.key.as_str() {
            "e0" | "omega" | "t0" | "width" => {}
            "axis" => axis = float_array(sub, &key_path, diags),
            "table" => samples = field_samples(sub, &key_path, diags),
            _ => diags.push(Diag::at(&key_path, sub.line, "unknown key")),
        }
    }
    // the key `table` is given: its samples replace the pulse, also when
    // they are invalid (reported by `field_samples`)
    let table_given = table.entry("table").is_some();
    let samples = samples.unwrap_or_default();
    for (name, key) in ["e0", "omega", "t0", "width"].iter().zip(&keys) {
        if !table_given && key.is_none() {
            diags.push(Diag::nowhere(
                &join_path(path, name),
                "missing required key".to_string(),
            ));
        } else if table_given && key.is_some() {
            diags.push(Diag::nowhere(
                &join_path(path, name),
                "the key has no effect: the field is the table".to_string(),
            ));
        }
    }
    // an invalid value is reported by its reader; the spec is not built
    if keys.iter().any(|key| matches!(key, Some(None)))
        || (table.entry("axis").is_some() && axis.is_none())
        || (table_given && samples.is_empty())
    {
        return None;
    }
    let pulse = keys.map(|key| key.flatten());
    let [e0, omega, t0, width] = if !table_given { pulse } else { [Some(0.0); 4] };
    Some(PulseSpec {
        e0: e0?,
        omega: omega?,
        t0: t0?,
        width: width?,
        axis: axis.unwrap_or_default(),
        table: samples,
    })
}

/// The samples `table = [{ t, e }, ...]` of the field of `[lattice.field]`:
/// at least two inline tables, at strictly increasing times; `None` when
/// not an array or a row is invalid.
fn field_samples(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<(f64, f64)>> {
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
    for (k, item) in items.iter().enumerate() {
        let item_path = join_path(path, &k.to_string());
        let Value::Table(table) = item else {
            diags.push(Diag::nowhere(
                &item_path,
                format!(
                    "expected an inline table {{ t, e }}, found {}",
                    item.type_name()
                ),
            ));
            ok = false;
            continue;
        };
        for sub in &table.entries {
            if sub.key != "t" && sub.key != "e" {
                diags.push(Diag::nowhere(
                    &join_path(&item_path, &sub.key),
                    "unknown key".to_string(),
                ));
                ok = false;
            }
        }
        // a float of the row: `None` when absent or invalid
        let mut value = |key: &str| -> Option<f64> {
            let key_path = join_path(&item_path, key);
            match table.entry(key) {
                None => {
                    diags.push(Diag::nowhere(&key_path, "missing required key".to_string()));
                    None
                }
                Some(e) => float_value(e, &key_path, diags),
            }
        };
        match (value("t"), value("e")) {
            (Some(t), Some(e)) => out.push((t, e)),
            _ => ok = false,
        }
    }
    if out.len() < 2 || out.windows(2).any(|w| w[0].0 >= w[1].0) {
        diags.push(Diag::at(
            path,
            entry.line,
            format!(
                "expected at least two samples at increasing times, found {}",
                out.len()
            ),
        ));
        return None;
    }
    ok.then_some(out)
}

/// Whether the square matrix `vectors` is (numerically) non-singular.
fn nonsingular(vectors: &[Vec<f64>]) -> bool {
    let n = vectors.len();
    let mut a: Vec<Vec<f64>> = vectors.to_vec();
    for col in 0..n {
        // the pivot row
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()));
        let Some(pivot) = pivot else {
            return false;
        };
        if a[pivot][col].abs() < 1e-12 {
            return false;
        }
        a.swap(col, pivot);
        let pivot_row = a[col].clone();
        for row in a.iter_mut().skip(col + 1) {
            let f = row[col] / pivot_row[col];
            for (x, p) in row.iter_mut().skip(col).zip(pivot_row.iter().skip(col)) {
                *x -= f * p;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::config::value::Origin;
    use crate::model::DriveShape;

    use crate::config::holstein::HOLSTEIN_APPROXIMATIONS;
    use crate::config::toml::parse;

    /// The spec of the `[lattice]` table of `text`, read in full.
    fn read_spec(text: &str) -> (Option<LatticeSpec>, Vec<Diag>) {
        let root = parse(text).unwrap();
        let table = root.entry("lattice").unwrap().value.as_table().unwrap();
        let mut diags = Vec::new();
        let spec = read_lattice(
            table,
            "lattice",
            true,
            false,
            LATTICE_APPROXIMATIONS,
            &mut diags,
        );
        (spec, diags)
    }

    /// Case L2: the full table; the lattice carries the drives on their
    /// couplings and the pulse.
    #[test]
    fn full_table() {
        let text = "
            [lattice]
            nk = [4, 4]
            lattice = [[1.0, 0.0], [0.0, 1.0]]
            basis = [[0.0, 0.0]]
            orbitals = 1
            onsite = [0.0]
            hopping = [{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }, { oi = 0, oj = 0, r = [0, 1], t = -1.0 }]
            u = [2.0]
            v = [{ oi = 0, oj = 0, r = [1, 0], v = 0.5 }]
            mu = 1.0
            [lattice.field]
            e0 = 1.0
            omega = 8.0
            t0 = 1.0
            width = 0.5
            [[lattice.drive]]
            target = \"u.0\"
            v1 = 0.0
            t0 = 0.0
        ";
        let (spec, diags) = read_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.nk, vec![4, 4]);
        assert_eq!(spec.hopping.len(), 2);
        assert_eq!(spec.v.len(), 1);
        assert_eq!(spec.drives.len(), 1);
        let lattice = spec.lattice().unwrap();
        assert_eq!(lattice.nk(), 16);
        assert_eq!(lattice.dim(), 2);
        assert_eq!(lattice.u_at(0, 0.5), 0.0);
        assert_eq!(lattice.u_initial(0), 2.0);
        assert!(lattice.pulse().is_some());
        assert_eq!(lattice.hopping().len(), 2);
        assert!(lattice.has_v());
    }

    /// The Zeeman field: one constant or one value per site-orbital; the
    /// bare drive target `zeeman` needs the constant form and `zeeman.i`
    /// the list; the lattice carries the driven field on every spin
    /// channel.
    #[test]
    fn zeeman_field() {
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\n[[lattice.drive]]\ntarget = \"zeeman\"\nv1 = 0.6\nt0 = 0.0\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.zeeman, vec![0.0]);
        assert_eq!(spec.drives[0].target, Target::Zeeman(None));
        let lattice = spec.lattice().unwrap();
        assert_eq!(lattice.zeeman_initial(0), 0.0);
        assert_eq!(lattice.zeeman_at(0, 1.0), 0.6);
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\nbasis = [[0.0], [0.5]]\nzeeman = [0.3, -0.1]\n[[lattice.drive]]\ntarget = \"zeeman.1\"\nv1 = 0.5\nt0 = 0.0\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.zeeman, vec![0.3, -0.1]);
        let lattice = spec.lattice().unwrap();
        assert_eq!(lattice.zeeman_initial(0), 0.3);
        assert_eq!(lattice.zeeman_initial(1), -0.1);
        assert_eq!(lattice.zeeman_at(1, 1.0), 0.5);
        // the length (one entry is the constant form) and the two forms of the drive targets
        let (_, diags) = read_spec(
            "[lattice]\nbasis = [[0.0], [0.5]]\nzeeman = [0.1, 0.2, 0.3]\nonsite = [0.0, 0.0]\n",
        );
        assert!(
            diags.iter().any(
                |d| d.path == "lattice.zeeman" && d.message.contains("expected 1 or 2 entries")
            ),
            "{diags:?}"
        );
        let two_sites = "[lattice]\nbasis = [[0.0], [0.5]]\n";
        for (text, message) in [
            (
                "[[lattice.drive]]\ntarget = \"zeeman.0\"\nv1 = 0.5\nt0 = 0.0\n",
                "needs one zeeman per site-orbital",
            ),
            (
                "zeeman = [0.3, -0.1]\nonsite = [0.0, 0.0]\n[[lattice.drive]]\ntarget = \"zeeman\"\nv1 = 0.5\nt0 = 0.0\n",
                "needs a constant zeeman",
            ),
            (
                "zeeman = [0.3, -0.1]\n[[lattice.drive]]\ntarget = \"zeeman.2\"\nv1 = 0.5\nt0 = 0.0\n",
                "beyond",
            ),
        ] {
            let (_, diags) = read_spec(&format!("{two_sites}{text}"));
            assert!(
                diags
                    .iter()
                    .any(|d| d.path == "lattice.drive.0" && d.message.contains(message)),
                "{diags:?}"
            );
        }
    }

    /// V15 of the v5 plan: a table with one site-orbital (one q point)
    /// reads the indexed target of its single entry as the constant
    /// target, the form the model is built with, and the drive acts.
    #[test]
    fn single_entry_takes_the_indexed_target() {
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\nzeeman = 0.1\n[[lattice.drive]]\ntarget = \"zeeman.0\"\nv1 = 0.6\nt0 = 0.0\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.drives[0].target, Target::Zeeman(None));
        assert_eq!(spec.lattice().unwrap().zeeman_at(0, 1.0), 0.6);
        let drive = |target: &str, v1: f64| {
            format!("[[holstein.drive]]\ntarget = \"{target}\"\nv1 = {v1}\nt0 = 0.0\n")
        };
        let root = parse(&format!(
            "[holstein]\nnk = [1]\ng = 0.2\nomega = 1.0\n{}{}",
            drive("g.0", 0.4),
            drive("omega.0", 0.8)
        ))
        .unwrap();
        let table = root.entry("holstein").unwrap().value.as_table().unwrap();
        let mut diags = Vec::new();
        let spec = read_lattice(
            table,
            "holstein",
            true,
            true,
            crate::config::holstein::HOLSTEIN_APPROXIMATIONS,
            &mut diags,
        )
        .unwrap();
        assert!(diags.is_empty(), "{diags:?}");
        assert_eq!(spec.drives[0].target, Target::G(None));
        assert_eq!(spec.drives[1].target, Target::Omega(None));
    }

    /// Case L2: the defaults, also for an empty table.
    #[test]
    fn defaults() {
        let (spec, diags) = read_spec("[lattice]\nnk = [2]\nu = [1.0]\n");
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.orbitals, 1);
        assert_eq!(spec.lattice, vec![vec![1.0]]);
        assert_eq!(spec.basis, vec![vec![0.0]]);
        assert!(spec.onsite == vec![0.0] && spec.hopping.is_empty() && spec.v.is_empty());
        let lattice = spec.lattice().unwrap();
        assert_eq!(lattice.n_site_orbitals(), 1);
        assert!(lattice.pulse().is_none());
        let (spec, diags) = read_spec("[lattice]\n");
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.nk, vec![1]);
        assert_eq!(spec.lattice().unwrap().nk(), 1);
    }

    /// Case L2: the dimensions against `nk`, a singular lattice matrix,
    /// a basis without site, the lengths against `sites * orbitals`, a
    /// term out of range, a term with a wrong lattice vector and a term
    /// joining a site-orbital to itself with `r = 0`; every problem with
    /// its key path.
    #[test]
    fn structural_errors() {
        let (_, diags) = read_spec("[lattice]\nnk = [2, 2]\nlattice = [[1.0, 0.0]]\n");
        assert!(
            diags
                .iter()
                .any(|d| d.path == "lattice.lattice" && d.message.contains("2 lattice")),
            "{diags:?}"
        );
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2, 2]\nlattice = [[1.0, 0.0], [1.0, 0.0]]\nbasis = [[0.0, 0.0], [0.5, 0.5]]\nu = [1.0, 1.0]\n",
        );
        assert!(
            diags
                .iter()
                .any(|d| d.path == "lattice.lattice" && d.message.contains("singular")),
            "{diags:?}"
        );
        let (_, diags) = read_spec("[lattice]\nnk = [2, 2]\nbasis = []\n");
        assert!(diags.iter().any(|d| d.path == "lattice.basis"), "{diags:?}");
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2, 2]\nbasis = [[0.0, 0.0], [0.5, 0.0]]\nonsite = [0.0]\nu = [1.0, 1.0, 1.0]\n",
        );
        assert!(
            diags.iter().any(|d| d.path == "lattice.onsite"),
            "{diags:?}"
        );
        assert!(diags.iter().any(|d| d.path == "lattice.u"), "{diags:?}");
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 2, r = [1], t = -1.0 }, { oi = 0, oj = 0, r = [1, 1], t = -1.0 }, { oi = 0, oj = 0, r = [0], t = -1.0 }, { oi = 0, oj = 0, r = [1] }]\n",
        );
        let paths: Vec<&str> = diags.iter().map(|d| d.path.as_str()).collect();
        assert!(paths.contains(&"lattice.hopping.0.oj"), "{diags:?}");
        assert!(paths.contains(&"lattice.hopping.1.r"), "{diags:?}");
        assert!(
            paths.contains(&"lattice.hopping.2")
                && diags
                    .iter()
                    .any(|d| d.path == "lattice.hopping.2" && d.message.contains("itself")),
            "{diags:?}"
        );
        assert!(paths.contains(&"lattice.hopping.3.t"), "{diags:?}");
    }

    /// Case L2: the drive targets and the field table.
    #[test]
    fn drives_and_field() {
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n[[lattice.drive]]\ntarget = \"hopping.1\"\nv1 = 0.0\nt0 = 0.0\n",
        );
        assert!(
            diags
                .iter()
                .any(|d| d.path == "lattice.drive.0" && d.message.contains("beyond")),
            "{diags:?}"
        );
        // the Kanamori targets belong to `[lattice]` (V24 of the v5 plan)
        // and to no phonon table; a target of the electron-phonon tables is
        // reported
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2]\n[[lattice.drive]]\ntarget = \"g.0\"\nv1 = 0.0\nt0 = 0.0\n",
        );
        assert!(
            diags.iter().any(|d| d.path == "lattice.drive.0.target"),
            "{diags:?}"
        );
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\nup = [0.6, 0.6]\nj = [0.3, 0.3]\n\
             [[lattice.drive]]\ntarget = \"j.0\"\nv1 = 0.0\nt0 = 0.5\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        assert_eq!(spec.unwrap().drives[0].target, Target::J(0));
        let root = parse(
            "[holstein]\nnk = [2]\ng = [1.0]\nomega = [1.0]\n\
             [[holstein.drive]]\ntarget = \"j.0\"\nv1 = 0.0\nt0 = 0.0\n",
        )
        .unwrap();
        let table = root.entry("holstein").unwrap().value.as_table().unwrap();
        let mut diags = Vec::new();
        read_lattice(
            table,
            "holstein",
            true,
            true,
            HOLSTEIN_APPROXIMATIONS,
            &mut diags,
        );
        assert!(
            diags.iter().any(|d| d.path == "holstein.drive.0.target"),
            "{diags:?}"
        );
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n[[lattice.drive]]\ntarget = \"hopping.0\"\nv1 = -0.5\nt0 = 0.0\nt1 = 1.0\nshape = \"linear\"\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let drives = spec.unwrap().drives;
        assert_eq!(drives[0].shape, DriveShape::Linear);
        let (_, diags) = read_spec("[lattice]\nnk = [2]\n[lattice.field]\ne0 = 1.0\nomega = 8.0\n");
        let paths: Vec<&str> = diags.iter().map(|d| d.path.as_str()).collect();
        assert!(
            paths.contains(&"lattice.field.t0") && paths.contains(&"lattice.field.width"),
            "{diags:?}"
        );
        let (spec, diags) = read_spec("[lattice]\nnk = [2]\nbogus = 1\n");
        assert!(diags.iter().any(|d| d.path == "lattice.bogus"), "{diags:?}");
        assert!(spec.is_some());
    }

    /// V8 (c): the field table takes the direction `axis` and the samples
    /// `table`; under a table the keys of the pulse are not required and a
    /// given one has no effect; the samples need at least two rows at
    /// increasing times, each with `t` and `e`.
    #[test]
    fn field_table_and_axis() {
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2, 2]\n[lattice.field]\naxis = [0.0, 2.0]\n\
             table = [{ t = 0.0, e = 0.0 }, { t = 0.5, e = 1.0 }, { t = 1.0, e = 0.0 }]\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.field.as_ref().unwrap().axis, vec![0.0, 2.0]);
        assert_eq!(
            spec.field.as_ref().unwrap().table,
            vec![(0.0, 0.0), (0.5, 1.0), (1.0, 0.0)]
        );
        let lattice = spec.lattice().unwrap();
        // the model normalizes the direction
        assert_eq!(lattice.pulse().unwrap().axis, vec![0.0, 1.0]);
        assert_eq!(lattice.electric_field(4, 0.25)[2], 0.5);
        assert_eq!(lattice.electric_field(4, 0.25)[5], 0.0);
        let bad = |keys: &str| {
            let paths: Vec<String> =
                read_spec(&format!("[lattice]\nnk = [2]\n[lattice.field]\n{keys}\n"))
                    .1
                    .iter()
                    .map(|d| format!("{}: {}", d.path, d.message))
                    .collect();
            paths
        };
        assert_eq!(
            bad("table = [{ t = 0.0, e = 0.0 }, { t = 1.0, e = 1.0 }]\ne0 = 1.0"),
            vec!["lattice.field.e0: the key has no effect: the field is the table".to_string()]
        );
        assert_eq!(
            bad("table = [{ t = 0.0, e = 0.0 }]"),
            vec![
                "lattice.field.table: expected at least two samples at increasing times, found 1"
                    .to_string()
            ]
        );
        assert_eq!(
            bad("table = [{ t = 1.0, e = 0.0 }, { t = 0.0, e = 1.0 }]"),
            vec![
                "lattice.field.table: expected at least two samples at increasing times, found 2"
                    .to_string()
            ]
        );
        assert_eq!(
            bad("table = [{ t = 0.0 }, { t = 1.0, e = 1.0 }, { t = 2.0, e = 0.0 }]"),
            vec!["lattice.field.table.0.e: missing required key".to_string()]
        );
    }

    /// A partial instance (a profile) is validated on its own keys and
    /// yields no spec.
    #[test]
    fn partial_instance() {
        let root = parse("[lattice]\nnk = [2]\nu = [1.0]\n").unwrap();
        let table = root.entry("lattice").unwrap().value.as_table().unwrap();
        let mut diags = Vec::new();
        let partial = read_lattice(
            table,
            "lattice",
            false,
            false,
            LATTICE_APPROXIMATIONS,
            &mut diags,
        );
        assert!(partial.is_none());
        assert!(diags.is_empty(), "{diags:?}");
        let mut bad = Table::new(Origin::Header);
        bad.push("bogus".to_string(), 3, Value::Integer(1));
        let mut diags = Vec::new();
        let _ = read_lattice(
            &bad,
            "lattice",
            false,
            false,
            LATTICE_APPROXIMATIONS,
            &mut diags,
        );
        assert_eq!(diags[0].path, "lattice.bogus");
        assert_eq!(diags[0].line, Some(3));
    }

    /// V24: the Kanamori lists of the table, their listed pairs and their
    /// drives; `jp` equals `j` by default and `has_kanamori` is the
    /// criterion of the model without building the lattice.
    #[test]
    fn kanamori_lists_are_read() {
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nup = [1.2, 1.2]\nj = [0.3, 0.3]\n\
             jp_pair = [{ a = 0, b = 1, jp = 0.1 }]\nup_pair = [{ a = 0, b = 1, up = 1.5 }]\n\
             [[lattice.drive]]\ntarget = \"jp.0\"\nv1 = 0.2\nt0 = 0.5\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.jp, spec.j);
        assert_eq!(spec.jp_pair, vec![(0, 1, 0.1)]);
        assert_eq!(spec.up_pair, vec![(0, 1, 1.5)]);
        assert_eq!(spec.drives[0].target, Target::Jp(0));
        assert!(spec.has_kanamori());
        let lattice = spec.lattice().unwrap();
        assert!(lattice.has_kanamori());
        assert_eq!(lattice.jp_pair(0, 1), Some(0.1));
        assert_eq!(lattice.up_pair(0, 1), Some(1.5));
        // lists at zero are inert; a drive alone carries them
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nup = [0.0, 0.0]\nj = [0.0, 0.0]\n",
        );
        assert!(
            diags.is_empty() && !spec.unwrap().has_kanamori(),
            "{diags:?}"
        );
        let (spec, diags) = read_spec(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nj = [0.0, 0.0]\n\
             [[lattice.drive]]\ntarget = \"j.1\"\nv1 = 0.4\nt0 = 0.5\n",
        );
        assert!(
            diags.is_empty() && spec.unwrap().has_kanamori(),
            "{diags:?}"
        );
        // one orbital per site: the lists are inert, as in the model
        let (spec, diags) = read_spec("[lattice]\nnk = [2]\nu = [2.0]\nup = [1.2]\nj = [0.3]\n");
        assert!(
            diags.is_empty() && !spec.unwrap().has_kanamori(),
            "{diags:?}"
        );
        // the lengths, a pair of two sites, a drive beyond the entries
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nup = [1.2]\nj = [0.3]\njp = [0.1, 0.1]\n",
        );
        let paths: Vec<&str> = diags.iter().map(|d| d.path.as_str()).collect();
        assert_eq!(paths, ["lattice.up", "lattice.j"], "{diags:?}");
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2]\nbasis = [[0.0], [1.0]]\norbitals = 2\nu = [2.0, 2.0, 2.0, 2.0]\n\
             up = [1.2, 1.2, 1.2, 1.2]\nj = [0.3, 0.3, 0.3, 0.3]\n\
             jp_pair = [{ a = 0, b = 2, jp = 0.1 }]\n",
        );
        assert!(
            diags.iter().any(|d| d.path == "lattice.jp_pair.0"
                && d.message
                    .contains("expected two site-orbitals a < b of one site, found 0, 2")),
            "{diags:?}"
        );
        let (_, diags) = read_spec(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nj = [0.3, 0.3]\n\
             [[lattice.drive]]\ntarget = \"up.2\"\nv1 = 0.4\nt0 = 0.5\n",
        );
        assert!(
            diags.iter().any(|d| d.path == "lattice.drive.0"
                && d.message
                    .contains("drive of up.2 beyond the entries of the table")),
            "{diags:?}"
        );
    }
}
