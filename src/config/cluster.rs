//
// Project : QuYuan (曲院)
// File    : src/config/cluster.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the typed [cluster] table
//

//!
//! The typed model table of the `cluster` and `kanamori` subcommands
//! (PLAN.md, appendix C.2): a real-space cluster of `sites` sites with
//! `orbitals` orbitals each, the on-site energies, the hoppings, the
//! on-site `U`, the non-local `V_ij` and the chemical potential, with the
//! drives of the couplings as a table array; the `[kanamori]` table adds
//! the Kanamori couplings `up`, `j` and `jp` per site-orbital
//! (`docs/theory/kanamori.md`; `jp` is the pair-hopping `J'`, `j` by
//! default) and the drive targets `up.i`, `j.i` and `jp.i`:
//!
//! ```toml
//! [cluster]
//! sites = 2                          # optional, integer >= 1, default 1
//! orbitals = 1                       # optional, integer >= 1, default 1
//! onsite = [0.0, 0.0]                # optional, per site-orbital, default 0
//! hopping = [{ i = 0, j = 1, t = 1.0 }]   # optional, bonds with i < j
//!                                    #   r = [1]: the key vector of the Peierls phase, optional
//! u = [2.0, 2.0]                     # optional, per site-orbital, default 0
//! zeeman = [0.0, 0.0]               # optional, the Zeeman field, per site-orbital, default 0
//! v = [{ i = 0, j = 1, v = 0.5 }]        # optional, bonds with i < j
//! mu = 1.0                           # optional, default 0
//!
//! [cluster.field]                   # optional: the Peierls pulse, the keys of [lattice.field]
//! e0 = 1.0                           # required
//! omega = 8.0                        # required
//! t0 = 1.0                           # required
//! width = 0.5                        # required
//!
//! [[cluster.drive]]                  # optional, one table per drive
//! target = "u.0"                     # required: onsite.i | hopping.k | u.i | v.k | zeeman.i | mu
//! v1 = 0.0                           # required, the value after the drive
//! t0 = 0.0                           # required, the start of the drive
//! t1 = 0.5                           # required for a ramp, a pulse or a train, absent for a step
//! shape = "linear"                   # optional: step (default) | linear | sin2 | pulse | periodic
//! ```
//!
//! Every key is optional, so that the empty table of the P0 minimal input
//! stays valid: it is one free site at `mu = 0`. The site-orbital index is
//! `site * orbitals + orbital`; a drive of the `k`-th entry of `hopping`
//! or `v` counts the entries of the file in order. Every key carries its
//! full path in the diagnostics; the lengths of `onsite`, `u`, `zeeman`,
//! `up`, `j` and `jp` and the ranges of the bonds are checked against `sites * orbitals`
//! of the same table. `[cluster]` does not know `up`, `j`, `jp` and their
//! three drive targets: they are reported as unknown keys. The shapes `pulse`
//! (a `sin^2` envelope between `t0` and `t1`, back to the initial value)
//! and `periodic` (the pulse repeated with the period `t1 - t0`) end at the
//! initial value. The Peierls pulse `[cluster.field]` acts on the hoppings
//! that carry a key vector `r` (`Cluster::with_field`,
//! `docs/theory/lattice.md`, section 2); `[kanamori]` reports `field` as an
//! unknown key.
//!
//! *Remarks* : *Profiles*
//!
//! A profile is validated as a partial instance: the keys it carries are
//! checked on their own, the lengths and ranges against the `sites` and
//! `orbitals` it carries itself; the effective instance is validated in
//! full after the merge.
//!

use crate::config::lattice::PulseSpec;
use crate::config::value::{Diag, Entry, Table, Value};
use crate::model::{Cluster, ClusterError, Coupling, Drive, DriveShape};

use crate::config::lattice::{integer_vector, pulse_table};
use crate::config::value::join_path;

/// The names of the approximations of the `[cluster]` table, the first
/// being the default.
pub const CLUSTER_APPROXIMATIONS: &[&str] = &["hf", "2b", "gw", "tpp", "tph", "flex", "toa"];

/// The names of the approximations of the `[kanamori]` table, the first
/// being the default; `tph-full` is the particle-hole ladder of the full
/// antisymmetrized kernel (`docs/theory/kanamori-third-order.md`).
pub const KANAMORI_APPROXIMATIONS: &[&str] =
    &["hf", "2b", "gw", "tpp", "tph", "tph-full", "flex", "toa"];

/// The coupling a drive acts on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// `onsite.i`: the on-site energy of the site-orbital `i`.
    Onsite(usize),

    /// `hopping.k`: the `k`-th hopping of `hopping`, in file order.
    Hopping(usize),

    /// `u.i`: the on-site interaction of the site-orbital `i`.
    U(usize),

    /// `zeeman.i`: the Zeeman field of the site-orbital `i` (every model
    /// table); `zeeman`: one constant field for every site-orbital, in the
    /// lattice tables only (the rule of `g` and `omega`).
    Zeeman(Option<usize>),

    /// `up.i`: the Kanamori `U'_i` of the site-orbital `i` (`[kanamori]`).
    Up(usize),

    /// `j.i`: the Kanamori `J_i` of the site-orbital `i` (`[kanamori]`).
    J(usize),

    /// `jp.i`: the Kanamori pair-hopping `J'_i` of the site-orbital `i`
    /// (`[kanamori]`).
    Jp(usize),

    /// `v.k`: the `k`-th bond of `v`, in file order.
    V(usize),

    /// `mu`: the chemical potential.
    Mu,

    /// `g`: the electron-phonon coupling of the `[holstein]` tables, a
    /// constant coupling (`[holstein]` and `[hubbard-holstein]`);
    /// `g.i`: the coupling of the q point `i`.
    G(Option<usize>),

    /// `omega`: the phonon frequency of the `[holstein]` tables, a
    /// constant frequency (`[holstein]` and `[hubbard-holstein]`);
    /// `omega.i`: the frequency of the q point `i` (the model requires
    /// the frequency of `-q` to be driven alike).
    Omega(Option<usize>),
}

impl Target {
    /// The target named `name`, if it is well-formed.
    pub fn parse(name: &str) -> Option<Target> {
        if name == "mu" {
            return Some(Target::Mu);
        }
        if name == "g" {
            return Some(Target::G(None));
        }
        if name == "omega" {
            return Some(Target::Omega(None));
        }
        if name == "zeeman" {
            return Some(Target::Zeeman(None));
        }
        let (kind, index) = name.split_once('.')?;
        let index = index.parse::<usize>().ok()?;
        match kind {
            "onsite" => Some(Target::Onsite(index)),
            "hopping" => Some(Target::Hopping(index)),
            "u" => Some(Target::U(index)),
            "zeeman" => Some(Target::Zeeman(Some(index))),
            "up" => Some(Target::Up(index)),
            "j" => Some(Target::J(index)),
            "jp" => Some(Target::Jp(index)),
            "v" => Some(Target::V(index)),
            "g" => Some(Target::G(Some(index))),
            "omega" => Some(Target::Omega(Some(index))),
            _ => None,
        }
    }

    /// The name of the target.
    pub fn name(self) -> String {
        match self {
            Target::Onsite(i) => format!("onsite.{i}"),
            Target::Hopping(k) => format!("hopping.{k}"),
            Target::U(i) => format!("u.{i}"),
            Target::Zeeman(None) => "zeeman".to_string(),
            Target::Zeeman(Some(i)) => format!("zeeman.{i}"),
            Target::Up(i) => format!("up.{i}"),
            Target::J(i) => format!("j.{i}"),
            Target::Jp(i) => format!("jp.{i}"),
            Target::V(k) => format!("v.{k}"),
            Target::Mu => "mu".to_string(),
            Target::G(None) => "g".to_string(),
            Target::G(Some(i)) => format!("g.{i}"),
            Target::Omega(None) => "omega".to_string(),
            Target::Omega(Some(i)) => format!("omega.{i}"),
        }
    }
}

/// One drive of the table array `[cluster.drive]`.
#[derive(Clone, Debug, PartialEq)]
pub struct DriveSpec {
    /// The driven coupling.
    pub target: Target,

    /// The value after the drive.
    pub v1: f64,

    /// The shape of the envelope.
    pub shape: DriveShape,

    /// The start of the drive (the jump of a step).
    pub t0: f64,

    /// The end of a ramp.
    pub t1: f64,
}

impl DriveSpec {
    /// The `Drive` of the spec.
    pub fn drive(&self) -> Drive {
        match &self.shape {
            DriveShape::Step => Drive::step(self.t0),
            shape => Drive::ramp(shape.clone(), self.t0, self.t1),
        }
    }
}

/// The typed `[cluster]` table.
#[derive(Clone, Debug, PartialEq)]
pub struct ClusterSpec {
    /// Number of sites.
    pub sites: usize,

    /// Orbitals per site.
    pub orbitals: usize,

    /// The approximation: `hf`, `2b`, `gw`, `tpp`, `tph`, `flex` or `toa`
    /// (`hf` to `tph` for `[kanamori]`); `hf` by default.
    pub approximation: String,

    /// On-site energies per site-orbital.
    pub onsite: Vec<f64>,

    /// Hoppings `(i, j, t)` with `i < j`, in file order.
    pub hopping: Vec<(usize, usize, f64)>,

    /// The key vectors `r` of the hoppings, in file order; empty without
    /// any (`[cluster]` and `[kanamori]`).
    pub hopping_r: Vec<Vec<i64>>,

    /// The Peierls pulse `[cluster.field]`, the keys of `[lattice.field]`
    /// (`[cluster]` alone).
    pub field: Option<PulseSpec>,

    /// On-site interactions per site-orbital.
    pub u: Vec<f64>,

    /// The Zeeman field per site-orbital; zeros by default.
    pub zeeman: Vec<f64>,

    /// The Kanamori `U'` per site-orbital (`[kanamori]` only).
    pub up: Vec<f64>,

    /// The Kanamori `J` per site-orbital (`[kanamori]` only).
    pub j: Vec<f64>,

    /// The Kanamori `U'` of listed pairs of site-orbitals, `(a, b, U')`
    /// with `a < b` of one site (`[kanamori]` only): the pair takes it
    /// instead of the average of the two orbitals.
    pub up_pair: Vec<(usize, usize, f64)>,

    /// The Kanamori `J` of listed pairs of site-orbitals (`[kanamori]` only).
    pub j_pair: Vec<(usize, usize, f64)>,

    /// The Kanamori pair-hopping `J'` per site-orbital (`[kanamori]`
    /// only); equal to `j` by default.
    pub jp: Vec<f64>,

    /// The Kanamori `J'` of listed pairs of site-orbitals (`[kanamori]` only).
    pub jp_pair: Vec<(usize, usize, f64)>,

    /// Non-local bonds `(i, j, v)` with `i < j`, in file order.
    pub v: Vec<(usize, usize, f64)>,

    /// The chemical potential.
    pub mu: f64,

    /// The drives, in file order.
    pub drives: Vec<DriveSpec>,
}

impl ClusterSpec {
    /// Number of site-orbitals.
    pub fn n_site_orbitals(&self) -> usize {
        self.sites * self.orbitals
    }

    /// Builds the cluster with every drive applied to its coupling; a
    /// coupling without a drive is constant. The bond checks of
    /// `Cluster::new` apply.
    pub fn cluster(&self) -> Result<Cluster, ClusterError> {
        let driven =
            |base: f64, target: Target| match self.drives.iter().find(|d| d.target == target) {
                Some(d) => Coupling::driven(base, d.v1, d.drive()),
                None => Coupling::constant(base),
            };
        let n = self.n_site_orbitals();
        let onsite = (0..n)
            .map(|i| driven(self.onsite[i], Target::Onsite(i)))
            .collect();
        let hopping = self
            .hopping
            .iter()
            .enumerate()
            .map(|(k, (i, j, t))| (*i, *j, driven(*t, Target::Hopping(k))))
            .collect();
        let u = (0..n).map(|i| driven(self.u[i], Target::U(i))).collect();
        let zeeman = (0..n)
            .map(|i| driven(self.zeeman[i], Target::Zeeman(Some(i))))
            .collect();
        let up = (0..n).map(|i| driven(self.up[i], Target::Up(i))).collect();
        let j = (0..n).map(|i| driven(self.j[i], Target::J(i))).collect();
        let jp = (0..n).map(|i| driven(self.jp[i], Target::Jp(i))).collect();
        let v = self
            .v
            .iter()
            .enumerate()
            .map(|(k, (i, j, x))| (*i, *j, driven(*x, Target::V(k))))
            .collect();
        let cluster = Cluster::new(
            self.sites,
            self.orbitals,
            onsite,
            hopping,
            u,
            v,
            driven(self.mu, Target::Mu),
        )?
        .with_kanamori(j, up)?
        .with_pair_hopping(jp, self.jp_pair.clone())?
        .with_zeeman(zeeman)?;
        let cluster = if self.up_pair.is_empty() && self.j_pair.is_empty() {
            cluster
        } else {
            cluster.with_kanamori_pairs(self.up_pair.clone(), self.j_pair.clone())?
        };
        let cluster = if self.hopping_r.is_empty() {
            cluster
        } else {
            cluster.with_bond_vectors(
                self.hopping_r
                    .iter()
                    .map(|r| r.iter().map(|x| *x as f64).collect())
                    .collect(),
            )?
        };
        Ok(match &self.field {
            Some(p) => cluster.with_field(p.pulse()),
            None => cluster,
        })
    }
}

/// Reads the model table at `path`: the spec when `required`, otherwise
/// `None` after the validation; every problem is reported with its key
/// path and line. Every key is optional: `sites` and `orbitals` default to
/// 1, `onsite`, `u`, `zeeman`, `up` and `j` to zeros, `jp` to `j`, `mu` to 0,
/// `approximation` to `hf`. The Kanamori lists `up`, `j` and `jp` and their
/// drive targets belong to the `[kanamori]` table only (`kanamori` set);
/// `[cluster]` reports them as unknown. The names of the approximation are `hf`, `2b`, `gw`, `tpp`,
/// `tph`, `flex` and `toa` on both tables (`flex` is also an
/// approximation of the lattice). A profile (`required` unset) is checked
/// on its keys and their types; the lengths, the indices and the drive
/// targets are checked on the merged instance (`resolve`).
pub fn read_cluster(
    table: &Table,
    path: &str,
    required: bool,
    kanamori: bool,
    diags: &mut Vec<Diag>,
) -> Option<ClusterSpec> {
    let mut sites = None;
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
    let mut drives = None;
    let mut approximation = None;
    let mut field = None;
    // the bonds are read once the sizes are known
    let mut hopping_entry = None;
    let mut v_entry = None;
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "sites" => sites = integer_at_least(entry, &key_path, 1, diags),
            "orbitals" => orbitals = integer_at_least(entry, &key_path, 1, diags),
            "approximation" => {
                approximation = name_value(
                    entry,
                    &key_path,
                    if kanamori {
                        KANAMORI_APPROXIMATIONS
                    } else {
                        CLUSTER_APPROXIMATIONS
                    },
                    diags,
                )
            }
            "onsite" => onsite = float_array(entry, &key_path, diags),
            "hopping" => hopping_entry = Some(entry),
            "u" => u = float_array(entry, &key_path, diags),
            "zeeman" => zeeman = float_array(entry, &key_path, diags),
            "up" if kanamori => up = float_array(entry, &key_path, diags),
            "j" if kanamori => j = float_array(entry, &key_path, diags),
            "up_pair" if kanamori => up_pair_entry = Some(entry),
            "j_pair" if kanamori => j_pair_entry = Some(entry),
            "jp" if kanamori => jp = float_array(entry, &key_path, diags),
            "jp_pair" if kanamori => jp_pair_entry = Some(entry),
            "v" => v_entry = Some(entry),
            "mu" => mu = float_value(entry, &key_path, diags),
            "drive" => drives = drive_array(entry, &key_path, kanamori, false, false, diags),
            "field" if !kanamori => field = pulse_table(entry, &key_path, diags),
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
    }
    // The checks below need the sizes of the table or the form of its
    // other keys. A profile has neither (the lists of a table of several
    // site-orbitals, a drive whose list is in the base file), so it makes
    // no report here: `resolve` makes them on the merged instance.
    let mut deferred = Vec::new();
    let diags = if required { diags } else { &mut deferred };
    // the lengths and ranges against the sizes of this table
    let n = sites.map(|s| s * orbitals.unwrap_or(1));
    let hopping =
        hopping_entry.and_then(|e| bond_array(e, &join_path(path, "hopping"), "t", n, diags));
    let hopping_r = hopping_entry.and_then(|e| bond_vectors(e, &join_path(path, "hopping"), diags));
    let v = v_entry.and_then(|e| bond_array(e, &join_path(path, "v"), "v", n, diags));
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
        ("zeeman", zeeman.as_ref()),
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
    if let Some(drives) = &drives {
        check_targets(
            drives,
            path,
            sites.unwrap_or(1) * orbitals.unwrap_or(1),
            onsite.as_deref(),
            u.as_deref(),
            up.as_deref(),
            j.as_deref(),
            zeeman.as_deref(),
            jp.as_deref(),
            hopping.as_deref(),
            v.as_deref(),
            diags,
        );
    }
    if !required {
        return None;
    }
    let (sites, orbitals) = (sites.unwrap_or(1), orbitals.unwrap_or(1));
    let n = sites * orbitals;
    let zeros = || vec![0.0; n];
    let u = u.filter(|u| u.len() == n).unwrap_or_else(zeros);
    let up = up.filter(|x| x.len() == n).unwrap_or_else(zeros);
    let j = j.filter(|x| x.len() == n).unwrap_or_else(zeros);
    let jp = jp.filter(|x| x.len() == n).unwrap_or_else(|| j.clone());
    let onsite = onsite
        .filter(|x| x.len() == n)
        .unwrap_or_else(|| vec![0.0; n]);
    Some(ClusterSpec {
        sites,
        orbitals,
        approximation: approximation.unwrap_or_else(|| CLUSTER_APPROXIMATIONS[0].to_string()),
        onsite,
        hopping: hopping
            .filter(|h| h.iter().all(|(_, j, _)| *j < n))
            .unwrap_or_default(),
        u,
        zeeman: zeeman.filter(|x| x.len() == n).unwrap_or_else(zeros),
        up,
        j,
        up_pair: up_pair.unwrap_or_default(),
        j_pair: j_pair.unwrap_or_default(),
        jp,
        jp_pair: jp_pair.unwrap_or_default(),
        hopping_r: hopping_r
            .filter(|r| r.iter().any(|x| !x.is_empty()))
            .unwrap_or_default(),
        field,
        v: v.filter(|h| h.iter().all(|(_, j, _)| *j < n))
            .unwrap_or_default(),
        mu: mu.unwrap_or(0.0),
        drives: drives.unwrap_or_default(),
    })
}

/// Checks the targets of the drives against the arrays of the table. A
/// table the file does not give (`onsite`, `u`, `up`, `j`, `zeeman`, `jp`) takes
/// `n` zero entries: a drive of one of them is valid within `n`; a drive of
/// `hopping` or `v` needs the table.
#[allow(clippy::too_many_arguments)]
pub(crate) fn check_targets(
    drives: &[DriveSpec],
    path: &str,
    n: usize,
    onsite: Option<&[f64]>,
    u: Option<&[f64]>,
    up: Option<&[f64]>,
    j: Option<&[f64]>,
    zeeman: Option<&[f64]>,
    jp: Option<&[f64]>,
    hopping: Option<&[(usize, usize, f64)]>,
    v: Option<&[(usize, usize, f64)]>,
    diags: &mut Vec<Diag>,
) {
    for (k, drive) in drives.iter().enumerate() {
        let key_path = join_path(&join_path(path, "drive"), &k.to_string());
        // the key of the table the target refers to, and whether the
        // entry exists: `None` when a table without a default is not given
        let (key, found) = match drive.target {
            Target::Onsite(i) => ("onsite", Some(onsite.map_or(i < n, |x| i < x.len()))),
            Target::U(i) => ("u", Some(u.map_or(i < n, |x| i < x.len()))),
            Target::Zeeman(Some(i)) => ("zeeman", Some(zeeman.map_or(i < n, |x| i < x.len()))),
            Target::Up(i) => ("up", Some(up.map_or(i < n, |x| i < x.len()))),
            Target::J(i) => ("j", Some(j.map_or(i < n, |x| i < x.len()))),
            Target::Jp(i) => ("jp", Some(jp.map_or(i < n, |x| i < x.len()))),
            Target::Hopping(k) => ("hopping", hopping.map(|x| k < x.len())),
            Target::V(k) => ("v", v.map(|x| k < x.len())),
            Target::Mu | Target::G(_) | Target::Omega(_) | Target::Zeeman(None) => continue,
        };
        let message = match found {
            Some(true) => continue,
            None => {
                format!(
                    "drive of {}: the table `{key}` is not given",
                    drive.target.name()
                )
            }
            Some(false) => format!(
                "drive of {} beyond the entries of the table",
                drive.target.name()
            ),
        };
        diags.push(Diag::nowhere(&key_path, message));
    }
}

/// The value of a float field; an integer literal is accepted.
pub(crate) fn float_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<f64> {
    match entry.value {
        Value::Float(x) => Some(x),
        Value::Integer(n) => Some(n as f64),
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!("expected float, found {}", entry.value.type_name()),
            ));
            None
        }
    }
}

/// An integer of at least `min`.
pub(crate) fn integer_at_least(
    entry: &Entry,
    path: &str,
    min: i64,
    diags: &mut Vec<Diag>,
) -> Option<usize> {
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
    usize::try_from(n).ok()
}

/// An array of floats (integers accepted); `None` when not an array or an
/// element is invalid.
pub(crate) fn float_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<f64>> {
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
            Value::Float(x) => out.push(*x),
            Value::Integer(n) => out.push(*n as f64),
            other => {
                diags.push(Diag::nowhere(
                    &join_path(path, &k.to_string()),
                    format!("expected float, found {}", other.type_name()),
                ));
                ok = false;
            }
        }
    }
    ok.then_some(out)
}

/// A string among `names`; the message of a problem quotes the names.
pub(crate) fn name_value(
    entry: &Entry,
    path: &str,
    names: &[&str],
    diags: &mut Vec<Diag>,
) -> Option<String> {
    let Value::String(s) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected string, found {}", entry.value.type_name()),
        ));
        return None;
    };
    if names.contains(&s.as_str()) {
        Some(s.clone())
    } else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected one of {}, found \"{s}\"", names.join(", ")),
        ));
        None
    }
}

/// An array of bonds, each an inline table `{ i, j, x }` with the two
/// site-orbital indices `i < j` and the value under `value_key`; the
/// hoppings (`value_key` `t`) may carry the key vector `r` of the Peierls
/// phase. `None` when not an array or an element is invalid.
fn bond_array(
    entry: &Entry,
    path: &str,
    value_key: &str,
    n: Option<usize>,
    diags: &mut Vec<Diag>,
) -> Option<Vec<(usize, usize, f64)>> {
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
                    "expected an inline table {{ i, j, {value_key} }}, found {}",
                    item.type_name()
                ),
            ));
            ok = false;
            continue;
        };
        for sub in &table.entries {
            let known = sub.key == "i"
                || sub.key == "j"
                || sub.key == value_key
                || (sub.key == "r" && value_key == "t");
            if !known {
                diags.push(Diag::nowhere(
                    &join_path(&item_path, &sub.key),
                    "unknown key",
                ));
                ok = false;
            }
        }
        let i = table_index(table, "i", &item_path, diags);
        let j = table_index(table, "j", &item_path, diags);
        let value_path = join_path(&item_path, value_key);
        let x = table
            .entry(value_key)
            .map(|e| float_value(e, &value_path, diags));
        if x.is_none() {
            diags.push(Diag::nowhere(&value_path, "missing required key"));
        }
        match (i, j, x.flatten()) {
            (Some(i), Some(j), Some(x)) if i < j && n.is_none_or(|n| j < n) => out.push((i, j, x)),
            (Some(_), Some(j), Some(_)) if n.is_some_and(|n| j >= n) => {
                diags.push(Diag::nowhere(
                    &item_path,
                    format!(
                        "site-orbital {j} out of range: the cluster has {} site-orbitals",
                        n.unwrap_or(0)
                    ),
                ));
                ok = false;
            }
            (Some(i), Some(j), Some(_)) => {
                diags.push(Diag::nowhere(
                    &item_path,
                    format!("expected i < j, found {i}, {j}"),
                ));
                ok = false;
            }
            _ => ok = false,
        }
    }
    ok.then_some(out)
}

/// An array of listed pairs of orbitals of a site, each an inline table
/// `{ a, b, value }` with the value under `value_key`: two site-orbitals
/// `a < b` of one site of the `n` site-orbitals with `orbitals` per site,
/// each pair once. `None` when not an array or an entry is invalid.
pub(crate) fn pair_array(
    entry: &Entry,
    path: &str,
    value_key: &str,
    n: Option<usize>,
    orbitals: usize,
    diags: &mut Vec<Diag>,
) -> Option<Vec<(usize, usize, f64)>> {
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
                    "expected an inline table {{ a, b, {value_key} }}, found {}",
                    item.type_name()
                ),
            ));
            ok = false;
            continue;
        };
        for sub in &table.entries {
            if sub.key != "a" && sub.key != "b" && sub.key != value_key {
                diags.push(Diag::nowhere(
                    &join_path(&item_path, &sub.key),
                    "unknown key".to_string(),
                ));
                ok = false;
            }
        }
        let a = table_index(table, "a", &item_path, diags);
        let b = table_index(table, "b", &item_path, diags);
        let value_path = join_path(&item_path, value_key);
        let x = table
            .entry(value_key)
            .map(|e| float_value(e, &value_path, diags));
        if x.is_none() {
            diags.push(Diag::nowhere(
                &value_path,
                "missing required key".to_string(),
            ));
        }
        // two site-orbitals `a < b` of one site, once the sizes are known
        let valid =
            |a: usize, b: usize| n.is_none_or(|n| a < b && b < n && a / orbitals == b / orbitals);
        match (a, b, x.flatten()) {
            (Some(a), Some(b), Some(x)) if valid(a, b) => out.push((a, b, x)),
            (Some(a), Some(b), Some(_)) => {
                diags.push(Diag::nowhere(
                    &item_path,
                    format!("expected two site-orbitals a < b of one site, found {a}, {b}"),
                ));
                ok = false;
            }
            _ => ok = false,
        }
    }
    for (k, &(a, b, _)) in out.iter().enumerate() {
        if out[..k].iter().any(|&(x, y, _)| (x, y) == (a, b)) {
            diags.push(Diag::nowhere(
                &join_path(path, &k.to_string()),
                format!("the pair {a}, {b} is listed twice"),
            ));
            ok = false;
        }
    }
    ok.then_some(out)
}

/// The key vectors `r` of an array of bonds (the `hopping` of the
/// cluster), one per entry in file order: an integer array, empty for an
/// entry without `r`; `None` when not an array (reported by `bond_array`).
fn bond_vectors(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<Vec<i64>>> {
    let Value::Array(items) = &entry.value else {
        return None;
    };
    Some(
        items
            .iter()
            .enumerate()
            .map(|(k, item)| {
                let item_path = join_path(path, &k.to_string());
                let Value::Table(table) = item else {
                    return Vec::new();
                };
                let r_path = join_path(&item_path, "r");
                table
                    .entry("r")
                    .and_then(|e| integer_vector(e, &r_path, diags))
                    .unwrap_or_default()
            })
            .collect(),
    )
}

/// The non-negative integer `key` of an inline table; a missing or
/// invalid key is reported under `item_path`.
pub(crate) fn table_index(
    table: &Table,
    key: &str,
    item_path: &str,
    diags: &mut Vec<Diag>,
) -> Option<usize> {
    match table.get(key) {
        Some(Value::Integer(n)) if *n >= 0 => Some(*n as usize),
        Some(other) => {
            diags.push(Diag::nowhere(
                &join_path(item_path, key),
                format!("expected integer, found {}", other.type_name()),
            ));
            None
        }
        None => {
            diags.push(Diag::nowhere(
                &join_path(item_path, key),
                "missing required key",
            ));
            None
        }
    }
}

/// The table array `[cluster.drive]`; `None` when not a table array or an
/// element is invalid. The Kanamori targets `up.i`, `j.i` and `jp.i` are accepted
/// for the `kanamori` table and for `[lattice]`, the electron-phonon targets
/// `g`, `g.i`,
/// `omega` and `omega.i` for the Holstein tables only, and the constant
/// Zeeman target `zeeman` for the lattice tables only (`[lattice]`,
/// `[holstein]`, `[hubbard-holstein]`).
pub(crate) fn drive_array(
    entry: &Entry,
    path: &str,
    kanamori: bool,
    phonons: bool,
    lattice: bool,
    diags: &mut Vec<Diag>,
) -> Option<Vec<DriveSpec>> {
    let Value::TableArray(tables) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!(
                "expected an array of tables, found {}",
                entry.value.type_name()
            ),
        ));
        return None;
    };
    let mut out = Vec::with_capacity(tables.len());
    let mut ok = true;
    for (k, table) in tables.iter().enumerate() {
        let table_path = join_path(path, &k.to_string());
        let mut target = None;
        let mut v1 = None;
        let mut t0 = None;
        let mut t1 = None;
        let (mut shape_entry, mut table_entry) = (None, None);
        for entry in &table.entries {
            let key_path = join_path(&table_path, &entry.key);
            match entry.key.as_str() {
                "target" => match &entry.value {
                    Value::String(name) => {
                        let expected = match (kanamori, phonons, lattice) {
                            (true, _, _) => {
                                "onsite.i | hopping.k | u.i | v.k | up.i | j.i | jp.i | zeeman.i | mu"
                            }
                            (false, true, _) => {
                                "onsite.i | hopping.k | u.i | v.k | mu | zeeman | zeeman.i \
                                 | g | g.i | omega | omega.i"
                            }
                            (false, false, true) => {
                                "onsite.i | hopping.k | u.i | v.k | mu | zeeman | zeeman.i | up.i | j.i | jp.i"
                            }
                            (false, false, false) => {
                                "onsite.i | hopping.k | u.i | v.k | zeeman.i | mu"
                            }
                        };
                        let accepted = |target: &Target| {
                            (kanamori
                                || (lattice && !phonons)
                                || !matches!(target, Target::Up(_) | Target::J(_) | Target::Jp(_)))
                                && (phonons || !matches!(target, Target::G(_) | Target::Omega(_)))
                                && (lattice || !matches!(target, Target::Zeeman(None)))
                        };
                        match Target::parse(name).filter(|target| accepted(target)) {
                            Some(target_name) => target = Some(target_name),
                            _ => diags.push(Diag::at(
                                &key_path,
                                entry.line,
                                format!("expected {expected}, found \"{name}\""),
                            )),
                        }
                    }
                    other => diags.push(Diag::at(
                        &key_path,
                        entry.line,
                        format!("expected string, found {}", other.type_name()),
                    )),
                },
                "v1" => v1 = float_value(entry, &key_path, diags),
                "t0" => t0 = float_value(entry, &key_path, diags),
                "t1" => t1 = float_value(entry, &key_path, diags),
                "shape" => shape_entry = Some(entry),
                "table" => table_entry = Some(entry),
                _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
            }
        }
        let shape = drive_shape(shape_entry, table_entry, &table_path, diags);
        let (Some(target), Some(v1), Some(t0), Some(shape)) = (target, v1, t0, shape) else {
            for key in ["target", "v1", "t0"] {
                if table.entry(key).is_none() {
                    diags.push(Diag::nowhere(
                        &join_path(&table_path, key),
                        "missing required key",
                    ));
                }
            }
            ok = false;
            continue;
        };
        match (&shape, t1) {
            (DriveShape::Step, None) => out.push(DriveSpec {
                target,
                v1,
                shape: shape.clone(),
                t0,
                t1: t0,
            }),
            (DriveShape::Step, Some(_)) => {
                diags.push(Diag::at(
                    &join_path(&table_path, "t1"),
                    table.line_of("t1"),
                    "a step has no end time; use shape = \"linear\" or \"sin2\"",
                ));
                ok = false;
            }
            (_, Some(t1)) if t1 > t0 => out.push(DriveSpec {
                target,
                v1,
                shape: shape.clone(),
                t0,
                t1,
            }),
            (shape, _) => {
                diags.push(Diag::nowhere(
                    &join_path(&table_path, "t1"),
                    format!(
                        "a {} ramp needs t1 > t0, found t0 = {t0}, t1 = {}",
                        shape.name(),
                        t1.map(|x| x.to_string()).unwrap_or_default()
                    ),
                ));
                ok = false;
            }
        }
    }
    ok.then_some(out)
}

/// The shape of a drive from its `shape` entry (a step when absent)
/// and its `table` entry: the name `"table"` takes the samples of the
/// envelope, at least two finite numbers; any other name takes none of
/// the five named shapes. `table_path` is the key path of the drive.
fn drive_shape(
    shape: Option<&Entry>,
    samples: Option<&Entry>,
    table_path: &str,
    diags: &mut Vec<Diag>,
) -> Option<DriveShape> {
    let shape_path = join_path(table_path, "shape");
    let table_path = join_path(table_path, "table");
    let table_alone = |diags: &mut Vec<Diag>, line: usize| {
        diags.push(Diag::at(
            &table_path,
            line,
            "the key belongs to shape = \"table\" alone".to_string(),
        ));
    };
    let Some(shape) = shape else {
        if let Some(samples) = samples {
            table_alone(diags, samples.line);
            return None;
        }
        return Some(DriveShape::Step);
    };
    let Value::String(name) = &shape.value else {
        diags.push(Diag::at(
            &shape_path,
            shape.line,
            format!("expected string, found {}", shape.value.type_name()),
        ));
        return None;
    };
    if name != "table" {
        if let Some(samples) = samples {
            table_alone(diags, samples.line);
        }
        return DriveShape::from_name(name).or_else(|| {
            diags.push(Diag::at(
                &shape_path,
                shape.line,
                format!("expected one of {}, found \"{name}\"", DriveShape::NAMES),
            ));
            None
        });
    }
    let Some(samples) = samples else {
        diags.push(Diag::nowhere(
            &table_path,
            "missing required key (shape = \"table\")".to_string(),
        ));
        return None;
    };
    let values = float_array(samples, &table_path, diags)?;
    if values.len() < 2 || values.iter().any(|x| !x.is_finite()) {
        diags.push(Diag::at(
            &table_path,
            samples.line,
            format!(
                "expected at least two finite numbers, found {} sample(s)",
                values.len()
            ),
        ));
        return None;
    }
    Some(DriveShape::table(values))
}

#[cfg(test)]
mod tests {
    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::types::Contour;

    use super::*;

    use crate::config::value::Origin;

    use crate::config::toml::parse;

    /// A parse of `text`; panics on a syntax error.
    fn root(text: &str) -> Table {
        parse(text).unwrap()
    }

    /// The spec of a `[cluster]` table of `text`, read in full.
    fn read_spec(text: &str) -> (Option<ClusterSpec>, Vec<Diag>) {
        read_table(text, "cluster", false)
    }

    /// The spec of a `[kanamori]` table of `text`, read in full.
    fn read_kanamori_spec(text: &str) -> (Option<ClusterSpec>, Vec<Diag>) {
        read_table(text, "kanamori", true)
    }

    /// The spec of the table `name` of `text`, read in full.
    fn read_table(text: &str, name: &str, kanamori: bool) -> (Option<ClusterSpec>, Vec<Diag>) {
        let root = root(text);
        let table = root.entry(name).unwrap().value.as_table().unwrap();
        let mut diags = Vec::new();
        let spec = read_cluster(table, name, true, kanamori, &mut diags);
        (spec, diags)
    }

    /// The full table: every key, a bond, a step and a ramp; the cluster
    /// carries the drives on their couplings.
    #[test]
    fn full_table() {
        let text = "
            [cluster]
            sites = 2
            orbitals = 1
            onsite = [-0.5, 0.0]
            hopping = [{ i = 0, j = 1, t = 1.0 }]
            u = [2.0, 2.0]
            v = [{ i = 0, j = 1, v = 0.5 }]
            mu = 1
            [[cluster.drive]]
            target = \"u.0\"
            v1 = 0.0
            t0 = 0.0
            [[cluster.drive]]
            target = \"v.0\"
            v1 = 1.0
            t0 = 0.0
            t1 = 0.5
            shape = \"sin2\"
        ";
        let (spec, diags) = read_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.n_site_orbitals(), 2);
        assert_eq!(spec.u, vec![2.0, 2.0]);
        assert_eq!(spec.drives.len(), 2);
        assert_eq!(spec.drives[1].shape, DriveShape::Sin2);
        let cluster = spec.cluster().unwrap();
        assert_eq!(cluster.u_at(0, 0.0), 0.0);
        assert_eq!(cluster.u_at(0, -1.0), 2.0);
        assert_eq!(cluster.u_at(1, 0.3), 2.0);
        assert_eq!(cluster.mu(0.7), 1.0);
        let w = cluster.interaction(0.25);
        // the sin^2 ramp of V is at s = 1/2 at t = 0.25: V = 0.75
        assert!((w.get(0, 1).re - 0.75).abs() < 1e-15);
        assert!((cluster.interaction(0.5).get(0, 1).re - 1.0).abs() < 1e-15);
        assert_eq!(cluster.n_sites(), 2);
    }

    /// V8 (b): the shape `table` takes the samples of the envelope from
    /// the key `table`, at least two finite numbers, and keeps them on
    /// the shape of the spec. The key belongs to that shape alone, and an
    /// unknown name of a shape lists the six names.
    #[test]
    fn table_drive() {
        let text = "[cluster]\nsites = 1\nu = [1.0]\nmu = 0.5\n\
                    [[cluster.drive]]\ntarget = \"u.0\"\nv1 = 0.0\nt0 = 0.0\nt1 = 0.5\n\
                    shape = \"table\"\ntable = [0.0, 0.5, 0.25, 1.0]\n";
        let (spec, diags) = read_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(
            spec.drives[0].shape,
            DriveShape::table(vec![0.0, 0.5, 0.25, 1.0])
        );
        let drive = spec.drives[0].drive();
        assert_eq!(drive.envelope(0.25), 0.375);
        assert_eq!(drive.envelope(0.375), 0.4375);
        assert_eq!(drive.envelope(0.7), 1.0);
        let cluster = spec.cluster().unwrap();
        assert!((cluster.u_at(0, 0.25) - 0.625).abs() < 1e-15);
        assert_eq!(cluster.u_at(0, 0.7), 0.0);
        // the diagnostics: the drive keys `keys` close the file
        let bad = |keys: &str| {
            read_spec(&format!(
                "[cluster]\nsites = 1\nu = [1.0]\nmu = 0.5\n\
                 [[cluster.drive]]\ntarget = \"u.0\"\nv1 = 0.0\nt0 = 0.0\nt1 = 0.5\n{keys}\n"
            ))
            .1
        };
        assert_eq!(
            bad("shape = \"table\""),
            vec![Diag::nowhere(
                "cluster.drive.0.table",
                "missing required key (shape = \"table\")".to_string()
            )]
        );
        assert_eq!(
            bad("shape = \"linear\"\ntable = [0, 1]"),
            vec![Diag::at(
                "cluster.drive.0.table",
                11,
                "the key belongs to shape = \"table\" alone".to_string()
            )]
        );
        assert_eq!(
            bad("table = [0, 1]"),
            vec![Diag::at(
                "cluster.drive.0.table",
                10,
                "the key belongs to shape = \"table\" alone".to_string()
            )]
        );
        assert_eq!(
            bad("shape = \"table\"\ntable = [0]"),
            vec![Diag::at(
                "cluster.drive.0.table",
                11,
                "expected at least two finite numbers, found 1 sample(s)".to_string()
            )]
        );
        assert_eq!(
            bad("shape = \"sin3\""),
            vec![Diag::at(
                "cluster.drive.0.shape",
                10,
                "expected one of step, linear, sin2, pulse, periodic, table, found \"sin3\""
                    .to_string()
            )]
        );
    }

    /// The defaults: `orbitals = 1`, `onsite` zeros, no `hopping`, no
    /// `v`, no drive; an empty `[cluster]` is complete with `sites`, `u`
    /// and `mu`.
    #[test]
    fn defaults() {
        let (spec, diags) = read_spec("[cluster]\nsites = 1\nu = [1.0]\nmu = 0.5\n");
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.orbitals, 1);
        assert_eq!(spec.onsite, vec![0.0]);
        assert!(spec.hopping.is_empty() && spec.v.is_empty() && spec.drives.is_empty());
        let cluster = spec.cluster().unwrap();
        assert_eq!(cluster.n_spin_orbitals(), 2);
        assert_eq!(cluster.u_initial(0), 1.0);
    }

    /// W6: the key vectors `r` of the hoppings and the Peierls pulse
    /// `[cluster.field]`, both on the built cluster; the shapes `pulse`
    /// and `periodic` are names of drives and a pulse returns to the
    /// initial value; the Kanamori table reports `field` as unknown, a
    /// `V` bond rejects `r`, and `r` takes integers.
    #[test]
    fn hopping_vectors_and_field() {
        let text = "[cluster]\nsites = 3\n\
                    hopping = [{ i = 0, j = 1, t = 1.0, r = [1] }, { i = 1, j = 2, t = 0.5 }]\n\
                    [cluster.field]\ne0 = 0.5\nomega = 8.0\nt0 = 1.0\nwidth = 0.3\n\
                    [[cluster.drive]]\ntarget = \"hopping.1\"\nv1 = 0.6\nt0 = 0.2\nt1 = 0.4\nshape = \"periodic\"\n";
        let (spec, diags) = read_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.hopping_r, vec![vec![1], vec![]]);
        assert_eq!(
            spec.field,
            Some(PulseSpec {
                e0: 0.5,
                omega: 8.0,
                t0: 1.0,
                width: 0.3,
                axis: vec![],
                table: vec![],
            })
        );
        assert_eq!(spec.drives[0].shape, DriveShape::Periodic);
        let cluster = spec.cluster().unwrap();
        assert!(cluster.has_field());
        assert_eq!(cluster.bond_vector(0), &[1.0]);
        // a hopping without `r` has the empty vector: no phase
        assert!(cluster.bond_vector(1).is_empty());
        // a pulse drive returns to the initial value: 1.0 -> 2.0 -> 1.0
        // (the step `h = 0.1`, the pulse from `0.2` to `0.4`)
        let (spec, diags) = read_spec(
            "[cluster]\nsites = 2\n\
             hopping = [{ i = 0, j = 1, t = 1.0 }]\n\
             [[cluster.drive]]\ntarget = \"hopping.0\"\nv1 = 2.0\nt0 = 0.2\nt1 = 0.4\nshape = \"pulse\"\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let cluster = spec.unwrap().cluster().unwrap();
        assert!(!cluster.has_field());
        let h = cluster.one_particle(&Contour::new(5, 8, 2, 2, 0.5, 5.0));
        for (tstp, value) in [(1, 1.0), (2, 1.0), (3, 2.0), (4, 1.0), (5, 1.0)] {
            assert_eq!(h.block(tstp)[2], Complex::new(value, 0.0), "step {tstp}");
        }
        let (_, diags) = read_kanamori_spec("[kanamori]\nfield = { e0 = 1.0 }\n");
        assert!(
            diags
                .iter()
                .any(|d| d.path == "kanamori.field" && d.message == "unknown key"),
            "{diags:?}"
        );
        let (_, diags) =
            read_spec("[cluster]\nsites = 2\nv = [{ i = 0, j = 1, v = 0.5, r = [1] }]\n");
        assert!(
            diags
                .iter()
                .any(|d| d.path == "cluster.v.0.r" && d.message == "unknown key"),
            "{diags:?}"
        );
        let (_, diags) =
            read_spec("[cluster]\nsites = 2\nhopping = [{ i = 0, j = 1, t = 1.0, r = [0.5] }]\n");
        assert!(
            diags.iter().any(|d| d.path == "cluster.hopping.0.r.0"),
            "{diags:?}"
        );
    }

    /// Two orbitals: the site-orbital index is `site * orbitals + orb`.
    #[test]
    fn two_orbitals() {
        let text = "
            [cluster]
            sites = 2
            orbitals = 2
            onsite = [0.0, 0.1, 0.2, 0.3]
            hopping = [{ i = 0, j = 2, t = 1.0 }, { i = 1, j = 3, t = 0.5 }]
            u = [1.0, 1.0, 1.0, 1.0]
            mu = 0.0
        ";
        let (spec, diags) = read_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.n_site_orbitals(), 4);
        assert_eq!(spec.hopping, vec![(0, 2, 1.0), (1, 3, 0.5)]);
        let cluster = spec.cluster().unwrap();
        assert_eq!(cluster.n_spin_orbitals(), 8);
        assert_eq!(cluster.index(1, 1, 1), 7);
    }

    /// Every error carries its key path: a wrong length, a bad bond, an
    /// unknown key, a bad size; the problems are reported whether or not
    /// the spec can be completed from the defaults.
    #[test]
    fn errors() {
        let text = "
            [cluster]
            sites = 2
            u = [1.0]
            mu = 0.0
            hopping = [{ i = 1, j = 0, t = 1.0 }, { i = 0, j = 3, t = 1.0 }]
            v = [{ i = 0 }]
            bogus = 1
        ";
        let (_, diags) = read_spec(text);
        let paths: Vec<&str> = diags.iter().map(|d| d.path.as_str()).collect();
        assert!(paths.contains(&"cluster.u"), "{diags:?}");
        assert!(paths.contains(&"cluster.hopping.0"), "{diags:?}");
        assert!(paths.contains(&"cluster.hopping.1"), "{diags:?}");
        assert!(
            paths.contains(&"cluster.v.0.j") && paths.contains(&"cluster.v.0.v"),
            "{diags:?}"
        );
        assert!(paths.contains(&"cluster.bogus"), "{diags:?}");
        let (_, diags) = read_spec("[cluster]\nsites = 2\nu = [1.0, 2.0]\nmu = 0\norbitals = 0\n");
        assert!(
            diags.iter().any(|d| d.path == "cluster.orbitals"),
            "{diags:?}"
        );
        let (_, diags) =
            read_spec("[cluster]\nsites = 2\nu = [1.0, 2.0]\nmu = 0\nonsite = [0.0]\n");
        assert!(
            diags.iter().any(|d| d.path == "cluster.onsite"),
            "{diags:?}"
        );
    }

    /// The drives: the target names, a step without `t1`, a ramp with
    /// `t1 > t0`; a malformed target, a step with `t1`, a ramp without
    /// `t1` or with `t1 <= t0`, a drive beyond the entries and a missing
    /// key are reported.
    #[test]
    fn drives() {
        let head =
            "[cluster]\nsites = 2\nu = [1.0, 2.0]\nmu = 0\nhopping = [{ i = 0, j = 1, t = 1.0 }]\n";
        let (spec, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"mu\"\nv1 = 1.0\nt0 = 0.0\n"
        ));
        assert!(diags.is_empty(), "{diags:?}");
        let drives = spec.unwrap().drives;
        assert_eq!(drives[0].target, Target::Mu);
        let (spec, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"hopping.0\"\nv1 = 0.5\nt0 = 0.0\nt1 = 1.0\nshape = \"linear\"\n"
        ));
        assert!(diags.is_empty(), "{diags:?}");
        let drives = spec.unwrap().drives;
        assert_eq!(drives[0].shape, DriveShape::Linear);
        assert_eq!(drives[0].drive(), Drive::ramp(DriveShape::Linear, 0.0, 1.0));
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"x.0\"\nv1 = 0.0\nt0 = 0.0\n"
        ));
        assert!(
            diags.iter().any(|d| d.path == "cluster.drive.0.target"),
            "{diags:?}"
        );
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"u.0\"\nv1 = 0.0\nt0 = 0.0\nt1 = 1.0\n"
        ));
        assert!(
            diags.iter().any(|d| d.path == "cluster.drive.0.t1"),
            "{diags:?}"
        );
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"u.0\"\nv1 = 0.0\nt0 = 1.0\nt1 = 1.0\nshape = \"sin2\"\n"
        ));
        assert!(
            diags.iter().any(|d| d.path == "cluster.drive.0.t1"),
            "{diags:?}"
        );
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"u.2\"\nv1 = 0.0\nt0 = 0.0\n"
        ));
        assert!(
            diags
                .iter()
                .any(|d| d.path == "cluster.drive.0" && d.message.contains("beyond")),
            "{diags:?}"
        );
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"u.0\"\nv1 = 0.0\n"
        ));
        assert!(
            diags.iter().any(|d| d.path == "cluster.drive.0.t0"),
            "{diags:?}"
        );
        assert!(Target::parse("onsite.1") == Some(Target::Onsite(1)));
        assert_eq!(Target::V(3).name(), "v.3");
    }

    /// The Zeeman field: the list has one entry per site-orbital, the
    /// drive target `zeeman.i` follows it and a table the file does not
    /// give takes `n` zero entries; the bare `zeeman` belongs to the
    /// lattice tables; the cluster carries the driven field on both
    /// tables.
    #[test]
    fn zeeman_table() {
        let (spec, diags) = read_spec(
            "[cluster]\nsites = 2\nzeeman = [0.3, -0.1]\n[[cluster.drive]]\ntarget = \"zeeman.1\"\nv1 = 0.5\nt0 = 0.0\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.zeeman, vec![0.3, -0.1]);
        assert_eq!(spec.drives[0].target, Target::Zeeman(Some(1)));
        assert_eq!(Target::Zeeman(Some(1)).name(), "zeeman.1");
        assert_eq!(Target::Zeeman(None).name(), "zeeman");
        let cluster = spec.cluster().unwrap();
        assert_eq!(cluster.zeeman_initial(0), 0.3);
        assert_eq!(cluster.zeeman_initial(1), -0.1);
        assert_eq!(cluster.zeeman_at(1, 1.0), 0.5);
        // the length against `sites * orbitals`
        let (_, diags) = read_spec("[cluster]\nsites = 2\nzeeman = [0.1]\n");
        assert!(
            diags
                .iter()
                .any(|d| d.path == "cluster.zeeman" && d.message.contains("expected 2 entries")),
            "{diags:?}"
        );
        // the default is zero, and a drive without the table is valid within n
        let (spec, diags) = read_spec(
            "[cluster]\nsites = 2\n[[cluster.drive]]\ntarget = \"zeeman.1\"\nv1 = 0.2\nt0 = 0.0\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.zeeman, vec![0.0, 0.0]);
        assert_eq!(spec.cluster().unwrap().zeeman_at(1, 1.0), 0.2);
        let (_, diags) = read_spec(
            "[cluster]\nsites = 2\n[[cluster.drive]]\ntarget = \"zeeman.2\"\nv1 = 0.2\nt0 = 0.0\n",
        );
        assert!(
            diags
                .iter()
                .any(|d| d.path == "cluster.drive.0" && d.message.contains("beyond")),
            "{diags:?}"
        );
        // the bare target is not a target of the cluster tables
        let bare = |name: &str, kanamori: bool| {
            read_table(
                &format!("[{name}]\n[[{name}.drive]]\ntarget = \"zeeman\"\nv1 = 0.2\nt0 = 0.0\n"),
                name,
                kanamori,
            )
        };
        for diags in [bare("cluster", false).1, bare("kanamori", true).1] {
            assert!(
                diags.iter().any(|d| d.path.ends_with("drive.0.target")),
                "{diags:?}"
            );
        }
        // the Kanamori table takes the key and the target alike
        let (spec, diags) = read_kanamori_spec(
            "[kanamori]\nzeeman = [0.4]\n[[kanamori.drive]]\ntarget = \"zeeman.0\"\nv1 = 0.6\nt0 = 0.0\nt1 = 0.5\nshape = \"linear\"\n",
        );
        assert!(diags.is_empty(), "{diags:?}");
        let cluster = spec.unwrap().cluster().unwrap();
        assert_eq!(cluster.zeeman_initial(0), 0.4);
        assert_eq!(cluster.zeeman_at(0, 0.25), 0.5);
    }

    /// A table the file does not give takes `n` zero entries: a drive of
    /// `u.0` of a one-site cluster without `u` is valid and one of `u.1`
    /// is beyond the entries; a drive of `hopping.0` without `hopping` is
    /// reported with the missing table.
    #[test]
    fn drive_of_a_table_that_is_not_given() {
        let head = "[cluster]\nsites = 1\nmu = 0\n";
        let (spec, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"u.0\"\nv1 = 1.0\nt0 = 0.0\n"
        ));
        assert!(diags.is_empty(), "{diags:?}");
        assert_eq!(spec.unwrap().drives.len(), 1);
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"u.1\"\nv1 = 1.0\nt0 = 0.0\n"
        ));
        assert!(
            diags
                .iter()
                .any(|d| d.path == "cluster.drive.0" && d.message.contains("beyond")),
            "{diags:?}"
        );
        let (_, diags) = read_spec(&format!(
            "{head}[[cluster.drive]]\ntarget = \"hopping.0\"\nv1 = 1.0\nt0 = 0.0\n"
        ));
        assert!(
            diags.iter().any(|d| d.path == "cluster.drive.0"
                && d.message.contains("the table `hopping` is not given")),
            "{diags:?}"
        );
    }

    /// A partial instance (a profile) is validated on its own keys and
    /// yields no spec.
    #[test]
    fn partial_instance() {
        let root = root("[cluster]\nsites = 2\nu = [1.0, 2.0]\n");
        let table = root.entry("cluster").unwrap().value.as_table().unwrap();
        let mut diags = Vec::new();
        let partial = read_cluster(table, "cluster", false, false, &mut diags);
        assert!(partial.is_none());
        assert!(diags.is_empty(), "{diags:?}");
        let mut bad = Table::new(Origin::Header);
        bad.push("bogus".to_string(), 3, Value::Integer(1));
        let mut diags = Vec::new();
        let _ = read_cluster(&bad, "cluster", false, false, &mut diags);
        assert_eq!(diags[0].path, "cluster.bogus");
        assert_eq!(diags[0].line, Some(3));
    }

    /// The `[kanamori]` table: the keys of `[cluster]` and the lists `up`
    /// and `j` with their drives; the cluster carries the Kanamori lists
    /// and the driven couplings; the defaults are zeros.
    #[test]
    fn kanamori_table() {
        let text = "
            [kanamori]
            sites = 1
            orbitals = 2
            u = [2.0, 1.8]
            up = [1.2, 1.0]
            j = [0.3, 0.2]
            mu = 1.0
            [[kanamori.drive]]
            target = \"j.0\"
            v1 = 0.5
            t0 = 0.0
            [[kanamori.drive]]
            target = \"up.1\"
            v1 = 2.0
            t0 = 0.0
            t1 = 0.5
            shape = \"linear\"
        ";
        let (spec, diags) = read_kanamori_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.up, vec![1.2, 1.0]);
        assert_eq!(spec.j, vec![0.3, 0.2]);
        assert_eq!(spec.drives.len(), 2);
        assert_eq!(spec.drives[0].target, Target::J(0));
        assert_eq!(spec.drives[1].target, Target::Up(1));
        assert_eq!(Target::Up(1).name(), "up.1");
        assert_eq!(Target::J(0).name(), "j.0");
        let cluster = spec.cluster().unwrap();
        assert!(cluster.has_kanamori());
        assert_eq!(cluster.j_initial(0), 0.3);
        assert_eq!(cluster.j_at(0, 0.5), 0.5);
        assert_eq!(cluster.up_initial(1), 1.0);
        // the linear ramp is at s = 1/2 at t = 0.25
        assert!((cluster.up_at(1, 0.25) - 1.5).abs() < 1e-15);
        assert!((cluster.up_at(1, 0.5) - 2.0).abs() < 1e-15);
        let (spec, diags) = read_kanamori_spec("[kanamori]\nsites = 1\norbitals = 2\n");
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.up, vec![0.0, 0.0]);
        assert_eq!(spec.j, vec![0.0, 0.0]);
        assert!(!spec.cluster().unwrap().has_kanamori());
    }

    /// The listed pairs of `[kanamori]` (V8 of the v4 plan): `up_pair`
    /// and `j_pair` are arrays of `{ a, b, up }` and `{ a, b, j }` and the
    /// cluster carries them; `[cluster]` does not know them; a pair that
    /// is not two site-orbitals `a < b` of one site, a pair listed twice,
    /// an unknown key of a row and a missing value are reported under
    /// their paths.
    #[test]
    fn kanamori_pairs() {
        let text = "
            [kanamori]
            sites = 2
            orbitals = 2
            u = [2.0, 2.0, 2.0, 2.0]
            up_pair = [{ a = 0, b = 1, up = 0.7 }, { a = 2, b = 3, up = 0.7 }]
            j_pair = [{ a = 2, b = 3, j = 0.25 }]
        ";
        let (spec, diags) = read_kanamori_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.up_pair, vec![(0, 1, 0.7), (2, 3, 0.7)]);
        assert_eq!(spec.j_pair, vec![(2, 3, 0.25)]);
        let cluster = spec.cluster().unwrap();
        assert!(cluster.has_kanamori());
        assert_eq!(cluster.up_pair(0, 1), Some(0.7));
        assert_eq!(cluster.up_pair(2, 3), Some(0.7));
        assert_eq!(cluster.j_pair(2, 3), Some(0.25));
        assert_eq!(cluster.j_pair(0, 1), None);
        // the [cluster] table does not know the pairs
        let (_, diags) = read_spec("[cluster]\nsites = 1\norbitals = 2\nj_pair = []\n");
        assert_eq!(diags[0].path, "cluster.j_pair", "{diags:?}");
        // the order of the two site-orbitals
        let reported = |text: &str| {
            let (_, diags) = read_kanamori_spec(text);
            diags
                .iter()
                .map(|d| (d.path.clone(), d.message.clone()))
                .collect::<Vec<_>>()
        };
        let diags =
            reported("[kanamori]\nsites = 1\norbitals = 2\nj_pair = [{ a = 1, b = 0, j = 0.3 }]\n");
        assert!(
            diags.contains(&(
                "kanamori.j_pair.0".to_string(),
                "expected two site-orbitals a < b of one site, found 1, 0".to_string()
            )),
            "{diags:?}"
        );
        // two orbitals of different sites
        let diags = reported(
            "[kanamori]\nsites = 2\norbitals = 2\nup_pair = [{ a = 0, b = 2, up = 0.7 }]\n",
        );
        assert!(
            diags
                .iter()
                .any(|(p, m)| p == "kanamori.up_pair.0" && m.contains("found 0, 2")),
            "{diags:?}"
        );
        // out of range
        let diags = reported(
            "[kanamori]\nsites = 1\norbitals = 2\nup_pair = [{ a = 0, b = 5, up = 0.7 }]\n",
        );
        assert!(
            diags
                .iter()
                .any(|(p, m)| p == "kanamori.up_pair.0" && m.contains("found 0, 5")),
            "{diags:?}"
        );
        // listed twice
        let diags = reported(
            "[kanamori]\nsites = 1\norbitals = 2\nup_pair = [{ a = 0, b = 1, up = 0.7 }, { a = 0, b = 1, up = 0.9 }]\n",
        );
        assert!(
            diags
                .iter()
                .any(|(p, m)| p == "kanamori.up_pair.1" && m.contains("twice")),
            "{diags:?}"
        );
        // an unknown key of a row and a missing value
        let diags = reported(
            "[kanamori]\nsites = 1\norbitals = 2\nj_pair = [{ a = 0, b = 1, j = 0.3, x = 1.0 }]\nup_pair = [{ a = 0, b = 1 }]\n",
        );
        assert!(
            diags.contains(&("kanamori.j_pair.0.x".to_string(), "unknown key".to_string())),
            "{diags:?}"
        );
        assert!(
            diags.contains(&(
                "kanamori.up_pair.0.up".to_string(),
                "missing required key".to_string()
            )),
            "{diags:?}"
        );
    }

    /// The Kanamori lists belong to `[kanamori]`: `[cluster]` reports `j`
    /// as an unknown key and its drive target as a bad target; a wrong
    /// length of `up`, a drive beyond the entries of `j` and a malformed
    /// target of `[kanamori]` are reported under their paths.
    #[test]
    fn kanamori_errors() {
        let (_, diags) = read_spec("[cluster]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n");
        assert_eq!(diags[0].path, "cluster.j", "{diags:?}");
        let (_, diags) = read_spec(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"j.0\"\nv1 = 0.0\nt0 = 0.0\n",
        );
        assert_eq!(diags[0].path, "cluster.drive.0.target", "{diags:?}");
        assert!(diags[0].message.contains("expected onsite.i"), "{diags:?}");
        let (_, diags) = read_kanamori_spec("[kanamori]\nsites = 1\norbitals = 2\nup = [1.2]\n");
        assert_eq!(diags[0].path, "kanamori.up", "{diags:?}");
        let (_, diags) = read_kanamori_spec(
            "[kanamori]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n[[kanamori.drive]]\ntarget = \"j.2\"\nv1 = 0.5\nt0 = 0.0\n",
        );
        assert!(
            diags
                .iter()
                .any(|d| d.path == "kanamori.drive.0" && d.message.contains("beyond")),
            "{diags:?}"
        );
        let (_, diags) = read_kanamori_spec(
            "[kanamori]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n[[kanamori.drive]]\ntarget = \"x.0\"\nv1 = 0.5\nt0 = 0.0\n",
        );
        assert!(diags[0].message.contains("up.i | j.i"), "{diags:?}");
    }

    /// The pair-hopping coupling of `[kanamori]` (V21 of the v5 plan):
    /// `jp` is a list per site-orbital, `j` by default, and `jp_pair` an
    /// array of `{ a, b, jp }`; the drive target `jp.i` belongs to the
    /// `[kanamori]` table alone and its index is checked against the list.
    #[test]
    fn kanamori_pair_hopping() {
        let text = "
            [kanamori]
            sites = 1
            orbitals = 2
            u = [2.0, 1.8]
            up = [1.2, 1.0]
            j = [0.3, 0.2]
            jp = [0.1, 0.05]
            jp_pair = [{ a = 0, b = 1, jp = 0.07 }]
            [[kanamori.drive]]
            target = \"jp.1\"
            v1 = 0.0
            t0 = 0.25
        ";
        let (spec, diags) = read_kanamori_spec(text);
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.jp, vec![0.1, 0.05]);
        assert_eq!(spec.jp_pair, vec![(0, 1, 0.07)]);
        assert_eq!(spec.drives[0].target, Target::Jp(1));
        assert_eq!(Target::Jp(1).name(), "jp.1");
        let cluster = spec.cluster().unwrap();
        assert_eq!(cluster.j_initial(1), 0.2);
        assert_eq!(cluster.jp_initial(1), 0.05);
        assert_eq!(cluster.jp_at(1, 0.25), 0.0);
        assert_eq!(cluster.jp_pair(0, 1), Some(0.07));
        // `jp` equal to `j` by default, `jp_pair` empty
        let (spec, diags) =
            read_kanamori_spec("[kanamori]\nsites = 1\norbitals = 2\nj = [0.3, 0.2]\n");
        assert!(diags.is_empty(), "{diags:?}");
        let spec = spec.unwrap();
        assert_eq!(spec.jp, vec![0.3, 0.2]);
        assert!(spec.jp_pair.is_empty());
        // the target beyond the list, and the keys on `[cluster]`
        let (_, diags) = read_kanamori_spec(
            "[kanamori]\nsites = 1\norbitals = 2\njp = [0.1, 0.05]\n\
             [[kanamori.drive]]\ntarget = \"jp.2\"\nv1 = 0.0\nt0 = 0.0\n",
        );
        assert!(
            diags
                .iter()
                .any(|d| d.path == "kanamori.drive.0" && d.message.contains("drive of jp.2 beyond")),
            "{diags:?}"
        );
        let (_, diags) =
            read_spec("[cluster]\n[[cluster.drive]]\ntarget = \"jp.0\"\nv1 = 0.0\nt0 = 0.0\n");
        assert_eq!(diags[0].path, "cluster.drive.0.target", "{diags:?}");
        let (_, diags) = read_spec("[cluster]\nsites = 1\norbitals = 2\njp = [0.1, 0.05]\n");
        assert_eq!(diags[0].path, "cluster.jp", "{diags:?}");
    }
}
