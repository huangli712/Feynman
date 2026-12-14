//
// Project : QuYuan (曲院)
// File    : src/config/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the typed [holstein] and [hubbard-holstein] tables
//

//!
//! The typed `[holstein]` and `[hubbard-holstein]` tables
//! (`docs/theory/migdal.md`, section 1): the keys of the `[lattice]` table
//! with the phonon keys `g` and `omega` and the drive targets `g`, `g.i`,
//! `omega` and `omega.i`, read by `lattice::read_lattice` with the phonon
//! keys enabled:
//!
//! ```toml
//! [holstein]
//! nk = [4]                                # the [lattice] keys
//! hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]
//! u = [0.0]                               # the Hubbard-Holstein table sets it
//! mu = 1.0
//! g = 0.3                                 # optional, a float or one value per q point, default 0
//! omega = 1.0                             # optional, > 0, a float or one value per q point, default 1
//!
//! [[holstein.drive]]                      # the [lattice] drive targets and g, g.i, omega, omega.i
//! target = "g"                            # a constant g; g.i drives the q point i of a list
//! v1 = 0.6
//! t0 = 0.0
//!
//! [[holstein.drive]]                      # a driven frequency: omega of every q point, or omega.i
//! target = "omega"                        # and omega.j alike, j the q point -i (Omega_q = Omega_-q > 0
//! v1 = 1.4                                # at every time, the initial state included)
//! t0 = 0.0
//! ```
//!
//! The two tables share the keys; the `hubbard-holstein` subcommand adds
//! nothing, its on-site `u` is the Hubbard interaction of the combination.
//!

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use crate::config::cluster::Target;
use crate::config::lattice::LatticeSpec;
use crate::config::value::{Diag, Table};
use crate::model::{Coupling, Holstein};
use crate::model::{HolsteinError, LatticeError};

use crate::config::lattice::read_lattice;

/// The names of the approximations of the `[holstein]` table.
pub const HOLSTEIN_APPROXIMATIONS: &[&str] = &["migdal"];

/// The names of the approximations of the `[hubbard-holstein]` table: an
/// electronic approximation of the lattice (`2b`, `gw`, `tpp`, `tph`) and
/// the Migdal part, alone and with the cross diagram of the order
/// `U g^2` (`src/sigma/cross.rs`; V25 of the v5 plan for the three names
/// beyond the second Born).
pub const HUBBARD_HOLSTEIN_APPROXIMATIONS: &[&str] = &[
    "2b+migdal",
    "2b+migdal+cross",
    "gw+migdal",
    "gw+migdal+cross",
    "tpp+migdal",
    "tpp+migdal+cross",
    "tph+migdal",
    "tph+migdal+cross",
];

/// The typed `[holstein]` and `[hubbard-holstein]` tables.
#[derive(Clone, Debug, PartialEq)]
pub struct HolsteinSpec {
    /// The electron table with the phonon keys.
    pub lattice: LatticeSpec,
}

impl HolsteinSpec {
    /// The number of q points.
    pub fn nq(&self) -> usize {
        self.lattice.nk.iter().product()
    }

    /// The couplings `g_q (t)` per q point with every drive applied to its
    /// coupling (a coupling without a drive is constant).
    pub fn couplings(&self) -> Vec<Coupling> {
        let driven = |base: f64, target: Target| match self
            .lattice
            .drives
            .iter()
            .find(|d| d.target == target)
        {
            Some(d) => Coupling::driven(base, d.v1, d.drive()),
            None => Coupling::constant(base),
        };
        let g = &self.lattice.g;
        if g.len() == 1 {
            vec![driven(g[0], Target::G(None)); self.nq()]
        } else {
            (0..self.nq())
                .map(|q| driven(g[q], Target::G(Some(q))))
                .collect()
        }
    }

    /// The frequencies `Omega_q (t)` per q point with every drive applied
    /// to its frequency (a frequency without a drive is constant).
    pub fn frequencies(&self) -> Vec<Coupling> {
        let driven = |base: f64, target: Target| match self
            .lattice
            .drives
            .iter()
            .find(|d| d.target == target)
        {
            Some(d) => Coupling::driven(base, d.v1, d.drive()),
            None => Coupling::constant(base),
        };
        let w = &self.lattice.omega;
        if w.len() == 1 {
            vec![driven(w[0], Target::Omega(None)); self.nq()]
        } else {
            (0..self.nq())
                .map(|q| driven(w[q], Target::Omega(Some(q))))
                .collect()
        }
    }

    /// The model; the structural checks of `Lattice::new` and
    /// `Holstein::new` apply.
    pub fn model(&self) -> Result<Holstein, SpecError> {
        let lattice = self.lattice.lattice().map_err(SpecError::Lattice)?;
        Holstein::new(lattice, self.couplings(), self.frequencies()).map_err(SpecError::Holstein)
    }
}

/// A problem of the definition of a Holstein lattice.
#[derive(Clone, Debug, PartialEq)]
pub enum SpecError {
    /// The electrons.
    Lattice(LatticeError),

    /// The phonons.
    Holstein(HolsteinError),
}

impl Display for SpecError {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            SpecError::Lattice(e) => write!(f, "{e}"),
            SpecError::Holstein(e) => write!(f, "{e}"),
        }
    }
}

impl Error for SpecError {}

/// Reads the model table at `path` as a Holstein table: the spec when
/// `required`, otherwise `None` after the validation; every problem is
/// reported with its key path and line. The key `approximation` takes one
/// of `approximations`.
pub fn read_holstein(
    table: &Table,
    path: &str,
    required: bool,
    approximations: &'static [&'static str],
    diags: &mut Vec<Diag>,
) -> Option<HolsteinSpec> {
    read_lattice(table, path, required, true, approximations, diags)
        .map(|lattice| HolsteinSpec { lattice })
}
