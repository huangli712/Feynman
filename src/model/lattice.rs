//
// Project : QuYuan (曲院)
// File    : src/model/lattice.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the k-space lattice model
//

//!
//! The translation-invariant lattice in momentum space
//! (`docs/theory/lattice.md`): a Bravais lattice with a basis and
//! orbitals, the uniform Gamma-centered k grid, the Bloch Hamiltonian with
//! the Peierls phase of a pulse, the momentum-space interactions and the
//! Gregory integral of the pulse.
//!
//! *Remarks* : *Index*
//!
//! The site-orbital index of a cell is `site * orbitals + orbital`, the
//! block of one spin channel at a k point. A hopping term or a bond is
//! listed once with the lattice vector `r` (in units of the lattice
//! vectors) from the cell of its first end to the cell of its second end;
//! the hermitian-conjugate term is implied. The phases carry the whole
//! displacement `R + tau_b - tau_a` (the periodic gauge), so the basis
//! positions enter `h_k`.
//!

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use std::f64::consts::PI;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use crate::greens::{KPointIdx, MomentumGrid};

use crate::model::cluster::{Cluster, ClusterError};
use crate::model::{Coupling, Potential, Probe};

use crate::model::cluster::pair_value;
use crate::model::potential_at;

/// One hopping term or one non-local density-density bond: the
/// site-orbital `a` of the cell `0`, the site-orbital `b` of the cell
/// `r` and the amplitude.
#[derive(Clone, Debug, PartialEq)]
pub struct Term {
    /// The site-orbital of the first end, `site * orbitals + orbital`.
    pub a: usize,

    /// The site-orbital of the second end.
    pub b: usize,

    /// The lattice vector to the cell of the second end, in units of the
    /// lattice vectors.
    pub r: Vec<i64>,

    /// The amplitude `t(t)` of a hopping or `v(t)` of a bond.
    pub c: Coupling,
}

/// The light field of the Peierls phase (`docs/theory/lattice.md`,
/// section 8): a Gaussian-envelope sine pulse, or a table of samples of
/// the field, along a Cartesian direction.
#[derive(Clone, Debug, PartialEq)]
pub struct Pulse {
    /// The field amplitude `E0` of the pulse.
    pub e0: f64,

    /// The frequency `omega` of the pulse.
    pub omega: f64,

    /// The center `t0` of the envelope of the pulse.
    pub t0: f64,

    /// The width `w` of the envelope of the pulse.
    pub width: f64,

    /// The Cartesian direction of the field: a unit vector with as many
    /// components as the displacements of the model once the model took
    /// the field (`Pulse::settle_axis`); empty before, which is the
    /// first axis.
    pub axis: Vec<f64>,

    /// The samples `(t, E)` of the field at strictly increasing times,
    /// linearly interpolated in between and zero outside; `None` is the
    /// pulse of the four keys above.
    pub table: Option<Vec<(f64, f64)>>,
}

impl Pulse {
    /// The pulse `E0 exp(-((t - t0) / w)^2) sin(omega (t - t0))` along the
    /// first axis.
    pub fn new(e0: f64, omega: f64, t0: f64, width: f64) -> Pulse {
        Pulse {
            e0,
            omega,
            t0,
            width,
            axis: Vec::new(),
            table: None,
        }
    }

    /// The field sampled at `samples` `(t, E)` along the first axis.
    ///
    /// # Panics
    ///
    /// Panics on fewer than two samples, on times out of order and on a
    /// sample that is not finite.
    pub fn sampled(samples: Vec<(f64, f64)>) -> Pulse {
        assert!(
            samples.len() >= 2
                && samples.windows(2).all(|w| w[0].0 < w[1].0)
                && samples.iter().all(|&(t, e)| t.is_finite() && e.is_finite()),
            "Pulse::sampled: at least two samples at strictly increasing finite times required, found {samples:?}"
        );
        Pulse {
            e0: 0.0,
            omega: 0.0,
            t0: 0.0,
            width: 0.0,
            axis: Vec::new(),
            table: Some(samples),
        }
    }

    /// The same field along the Cartesian direction `axis`: any non-zero
    /// multiple of the direction, settled by the model that takes the
    /// field.
    pub fn along(mut self, axis: Vec<f64>) -> Pulse {
        self.axis = axis;
        self
    }

    /// Whether the field is a table of samples.
    pub fn is_table(&self) -> bool {
        self.table.is_some()
    }

    /// The field `E(t)`: the pulse, or the linear interpolation of the
    /// samples (zero outside them, the value of the first or the last
    /// sample at its time).
    pub fn field(&self, t: f64) -> f64 {
        let Some(samples) = &self.table else {
            let x = (t - self.t0) / self.width;
            return self.e0 * (-x * x).exp() * (self.omega * (t - self.t0)).sin();
        };
        // the samples with a time below `t`: the first one at or after it
        // is `i`; a sample is returned as it is, the interval `[i - 1, i]`
        // is interpolated in between
        let i = samples.partition_point(|&(ts, _)| ts < t);
        if i >= samples.len() {
            return 0.0;
        }
        let (t1, e1) = samples[i];
        if t == t1 {
            return e1;
        }
        if i == 0 {
            return 0.0;
        }
        let (t0, e0) = samples[i - 1];
        e0 + (e1 - e0) * (t - t0) / (t1 - t0)
    }

    /// Settles the direction for a model whose displacements have `dim`
    /// Cartesian components: the first axis when none is given, the
    /// normalized direction otherwise.
    ///
    /// # Panics
    ///
    /// Panics when the given direction has a length other than `dim` or
    /// is zero.
    pub(crate) fn settle_axis(&mut self, dim: usize) {
        if self.axis.is_empty() {
            self.axis = (0..dim).map(|i| if i == 0 { 1.0 } else { 0.0 }).collect();
            return;
        }
        assert_eq!(
            self.axis.len(),
            dim,
            "Pulse: the direction needs {dim} components, found {}",
            self.axis.len()
        );
        let norm = self.axis.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!(
            norm > 0.0 && norm.is_finite(),
            "Pulse: the direction is zero"
        );
        for x in &mut self.axis {
            *x /= norm;
        }
    }
}

/// A problem of the definition of a lattice.
#[derive(Clone, Debug, PartialEq)]
pub enum LatticeError {
    /// The grid has no axis.
    EmptyGrid,

    /// The number of lattice vectors is not the dimension.
    VectorsCount {
        /// The dimension.
        dim: usize,

        /// The number of vectors.
        len: usize,
    },

    /// A lattice vector has the wrong length.
    VectorShape {
        /// The vector.
        i: usize,

        /// Its length.
        len: usize,

        /// The dimension.
        dim: usize,
    },

    /// The lattice vectors are (numerically) singular.
    SingularVectors,

    /// The basis has no site.
    EmptyBasis,

    /// A basis position has the wrong length.
    BasisShape {
        /// The site.
        alpha: usize,

        /// The length.
        len: usize,

        /// The dimension.
        dim: usize,
    },

    /// A lattice vector of a term has the wrong length.
    TermShape {
        /// The term.
        i: usize,

        /// The length.
        len: usize,

        /// The dimension.
        dim: usize,
    },

    /// A list has the wrong number of entries.
    LengthMismatch {
        /// The list.
        name: &'static str,

        /// Its length.
        len: usize,

        /// The expected number.
        n: usize,
    },

    /// A term reaches a site-orbital out of range.
    TermOutOfRange {
        /// The term.
        i: usize,
    },

    /// A term joins a site-orbital to itself in the same cell.
    DegenerateTerm {
        /// The term.
        i: usize,
    },

    /// A listed pair of a Kanamori coupling is not two site-orbitals of
    /// one site in the order `a < b`, or is listed twice.
    Pair {
        /// The name of the list.
        name: &'static str,

        /// The first site-orbital of the pair.
        a: usize,

        /// The second site-orbital of the pair.
        b: usize,

        /// Whether the pair is listed twice.
        twice: bool,
    },
}

impl Display for LatticeError {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            LatticeError::EmptyGrid => write!(f, "the k grid has no axis"),
            LatticeError::VectorsCount { dim, len } => {
                write!(f, "expected {dim} lattice vectors, found {len}")
            }
            LatticeError::VectorShape { i, len, dim } => {
                write!(f, "lattice vector {i} has {len} components, expected {dim}")
            }
            LatticeError::SingularVectors => write!(f, "the lattice vectors are singular"),
            LatticeError::EmptyBasis => write!(f, "the basis has no site"),
            LatticeError::BasisShape { alpha, len, dim } => {
                write!(
                    f,
                    "basis position {alpha} has {len} components, expected {dim}"
                )
            }
            LatticeError::TermShape { i, len, dim } => {
                write!(
                    f,
                    "term {i} has a lattice vector of {len} components, expected {dim}"
                )
            }
            LatticeError::LengthMismatch { name, len, n } => {
                write!(f, "{name} has {len} entries, expected {n}")
            }
            LatticeError::TermOutOfRange { i } => {
                write!(f, "term {i} reaches a site-orbital out of range")
            }
            LatticeError::DegenerateTerm { i } => {
                write!(
                    f,
                    "term {i} joins a site-orbital to itself in the same cell"
                )
            }
            LatticeError::Pair {
                name,
                a,
                b,
                twice: false,
            } => {
                write!(
                    f,
                    "{name} needs two site-orbitals a < b of one site, found {a}, {b}"
                )
            }
            LatticeError::Pair {
                name,
                a,
                b,
                twice: true,
            } => {
                write!(f, "{name} lists the pair {a}, {b} twice")
            }
        }
    }
}

impl Error for LatticeError {}

/// Checks the listed pairs of a Kanamori coupling: two site-orbitals of
/// one site in the order `a < b`, each pair once.
fn check_pairs(
    name: &'static str,
    list: &[(usize, usize, f64)],
    n: usize,
    orb: usize,
) -> Result<(), LatticeError> {
    for (k, &(a, b, _)) in list.iter().enumerate() {
        let twice = list[..k].iter().any(|(x, y, _)| (*x, *y) == (a, b));
        if a >= b || b >= n || a / orb != b / orb || twice {
            return Err(LatticeError::Pair { name, a, b, twice });
        }
    }
    Ok(())
}

/// The translation-invariant lattice.
#[derive(Clone, Debug, PartialEq)]
pub struct Lattice {
    /// Points per axis of the k grid.
    dims: Vec<usize>,

    /// The momentum grid of the k points, built once with the lattice.
    grid: MomentumGrid,

    /// The lattice vectors `a_i`.
    vectors: Vec<Vec<f64>>,

    /// The reciprocal vectors `b_j`, `a_i . b_j = 2 pi delta_ij`.
    reciprocal: Vec<Vec<f64>>,

    /// The positions `tau_alpha` of the basis sites.
    basis: Vec<Vec<f64>>,

    /// Orbitals per site.
    n_orb: usize,

    /// The on-site energies `eps_i(t)`, per site-orbital.
    eps: Vec<Coupling>,

    /// The hopping terms.
    hopping: Vec<Term>,

    /// The on-site interactions `U_i(t)`, per site-orbital.
    u: Vec<Coupling>,

    /// The non-local density-density bonds.
    v: Vec<Term>,

    /// The chemical potential `mu(t)`; `v0` is the `mu0` of the solvers.
    mu: Coupling,

    /// The Zeeman field `h_i(t)`, per site-orbital: spin 0 takes `- h_i`
    /// and spin 1 `+ h_i` on the diagonal of `h_{k sigma}`; zero unless
    /// `with_zeeman` sets it.
    zeeman: Vec<Coupling>,

    /// The Peierls pulse.
    pulse: Option<Pulse>,

    /// The spin-flip coupling `J_i(t)` of the Kanamori interaction, per
    /// site-orbital; zero unless `with_kanamori` sets it.
    j: Vec<Coupling>,

    /// The inter-orbital Coulomb coupling `U'_i(t)`, per site-orbital.
    up: Vec<Coupling>,

    /// The pair-hopping coupling `J'_i(t)`, per site-orbital: equal to
    /// `j` under `with_kanamori`, apart under `with_pair_hopping`.
    jp: Vec<Coupling>,

    /// The listed pairs `(a, b, U')` of the orbitals of a site.
    up_pair: Vec<(usize, usize, f64)>,

    /// The listed pairs `(a, b, J)`.
    j_pair: Vec<(usize, usize, f64)>,

    /// The listed pairs `(a, b, J')`.
    jp_pair: Vec<(usize, usize, f64)>,
}

impl Lattice {
    /// Assembles a lattice; `eps` and `u` have one entry per
    /// site-orbital, every term joins two site-orbitals in range and
    /// never a site-orbital to itself in the same cell.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        dims: Vec<usize>,
        vectors: Vec<Vec<f64>>,
        basis: Vec<Vec<f64>>,
        n_orb: usize,
        eps: Vec<Coupling>,
        hopping: Vec<Term>,
        u: Vec<Coupling>,
        v: Vec<Term>,
        mu: Coupling,
    ) -> Result<Lattice, LatticeError> {
        if dims.is_empty() {
            return Err(LatticeError::EmptyGrid);
        }
        let dim = dims.len();
        if vectors.len() != dim {
            return Err(LatticeError::VectorsCount {
                dim,
                len: vectors.len(),
            });
        }
        for (i, a) in vectors.iter().enumerate() {
            if a.len() != dim {
                return Err(LatticeError::VectorShape {
                    i,
                    len: a.len(),
                    dim,
                });
            }
        }
        let inverse = inverse(&vectors).ok_or(LatticeError::SingularVectors)?;
        let reciprocal = (0..dim)
            .map(|j| (0..dim).map(|x| 2.0 * PI * inverse[x][j]).collect())
            .collect();
        if basis.is_empty() {
            return Err(LatticeError::EmptyBasis);
        }
        for (alpha, tau) in basis.iter().enumerate() {
            if tau.len() != dim {
                return Err(LatticeError::BasisShape {
                    alpha,
                    len: tau.len(),
                    dim,
                });
            }
        }
        assert!(n_orb >= 1, "Lattice: at least one orbital, got {n_orb}");
        let n = basis.len() * n_orb;
        for (name, len) in [("eps", eps.len()), ("u", u.len())] {
            if len != n {
                return Err(LatticeError::LengthMismatch { name, len, n });
            }
        }
        for (i, term) in hopping.iter().chain(v.iter()).enumerate() {
            if term.r.len() != dim {
                return Err(LatticeError::TermShape {
                    i,
                    len: term.r.len(),
                    dim,
                });
            }
            if term.a >= n || term.b >= n {
                return Err(LatticeError::TermOutOfRange { i });
            }
            if term.a == term.b && term.r.iter().all(|&x| x == 0) {
                return Err(LatticeError::DegenerateTerm { i });
            }
        }
        let grid = MomentumGrid::new(dims.clone());
        Ok(Lattice {
            dims,
            grid,
            vectors,
            reciprocal,
            basis,
            n_orb,
            eps,
            hopping,
            u,
            v,
            mu,
            zeeman: vec![Coupling::constant(0.0); n],
            pulse: None,
            j: vec![Coupling::constant(0.0); n],
            up: vec![Coupling::constant(0.0); n],
            jp: vec![Coupling::constant(0.0); n],
            up_pair: Vec::new(),
            j_pair: Vec::new(),
            jp_pair: Vec::new(),
        })
    }

    /// The lattice under the light field `pulse`: its direction is
    /// settled for the dimension of the lattice (the first axis unless
    /// the field names one).
    pub fn with_pulse(mut self, mut pulse: Pulse) -> Lattice {
        pulse.settle_axis(self.dim());
        self.pulse = Some(pulse);
        self
    }

    /// The lattice with the Zeeman field `h_i(t)`, one entry per
    /// site-orbital (`docs/theory/hf.md`, section 1): spin 0 takes
    /// `- h_i (t)` and spin 1 `+ h_i (t)` on the diagonal of every
    /// `h_{k sigma}`, so a positive field polarizes spin 0; the field is
    /// part of the one-particle Hamiltonian, the solver's and the physical
    /// one alike.
    pub fn with_zeeman(mut self, zeeman: Vec<Coupling>) -> Result<Lattice, LatticeError> {
        let n = self.n_site_orbitals();
        if zeeman.len() != n {
            return Err(LatticeError::LengthMismatch {
                name: "zeeman",
                len: zeeman.len(),
                n,
            });
        }
        self.zeeman = zeeman;
        Ok(self)
    }

    /// The lattice with the Kanamori couplings `j` and `up`, one entry
    /// per site-orbital (`docs/theory/kpoint-kanamori.md`, section 1),
    /// the pair hopping `J'` equal to `J` (`with_pair_hopping` sets it
    /// apart); a density-density lattice carries both lists at zero.
    pub fn with_kanamori(
        mut self,
        j: Vec<Coupling>,
        up: Vec<Coupling>,
    ) -> Result<Lattice, LatticeError> {
        let n = self.n_site_orbitals();
        for (name, len) in [("j", j.len()), ("up", up.len())] {
            if len != n {
                return Err(LatticeError::LengthMismatch { name, len, n });
            }
        }
        self.jp = j.clone();
        self.j = j;
        self.up = up;
        Ok(self)
    }

    /// The lattice with the pair-hopping coupling `J'` apart from the
    /// spin-flip `J`: `jp` holds one entry per site-orbital and
    /// `jp_pair` the listed pairs `(a, b, J')` with the rule of
    /// `with_kanamori_pairs`; a pair listed in `j_pair` alone takes that
    /// `J` as its `J'`. Call it after `with_kanamori`, which sets `J'`
    /// equal to `J`.
    pub fn with_pair_hopping(
        mut self,
        jp: Vec<Coupling>,
        jp_pair: Vec<(usize, usize, f64)>,
    ) -> Result<Lattice, LatticeError> {
        let (n, orb) = (self.n_site_orbitals(), self.n_orb);
        if jp.len() != n {
            return Err(LatticeError::LengthMismatch {
                name: "jp",
                len: jp.len(),
                n,
            });
        }
        check_pairs("jp_pair", &jp_pair, n, orb)?;
        self.jp = jp;
        self.jp_pair = jp_pair;
        Ok(self)
    }

    /// The lattice with the Kanamori couplings of listed pairs of
    /// orbitals of a site (`docs/theory/kpoint-kanamori.md`, section 1):
    /// `up` and `j` hold `(a, b, U')` and `(a, b, J)` with `a < b` two
    /// site-orbitals of one site, each pair once. A listed pair takes its
    /// values instead of the averages of the two orbitals, at every
    /// time: the pair couplings are not driven.
    pub fn with_kanamori_pairs(
        mut self,
        up: Vec<(usize, usize, f64)>,
        j: Vec<(usize, usize, f64)>,
    ) -> Result<Lattice, LatticeError> {
        let (n, orb) = (self.n_site_orbitals(), self.n_orb);
        check_pairs("up_pair", &up, n, orb)?;
        check_pairs("j_pair", &j, n, orb)?;
        self.up_pair = up;
        self.j_pair = j;
        Ok(self)
    }

    /// Points per axis of the k grid.
    pub fn dims(&self) -> &[usize] {
        &self.dims
    }

    /// The dimension.
    pub fn dim(&self) -> usize {
        self.dims.len()
    }

    /// The momentum grid.
    pub fn grid(&self) -> &MomentumGrid {
        &self.grid
    }

    /// Number of k points.
    pub fn nk(&self) -> usize {
        self.dims.iter().product()
    }

    /// The weight `1 / N_k` of a k point.
    pub fn weight(&self) -> f64 {
        1.0 / self.nk() as f64
    }

    /// Number of basis sites.
    pub fn n_sites(&self) -> usize {
        self.basis.len()
    }

    /// Orbitals per site.
    pub fn n_orb(&self) -> usize {
        self.n_orb
    }

    /// Number of site-orbitals of a cell, the block size of a spin channel.
    pub fn n_site_orbitals(&self) -> usize {
        self.basis.len() * self.n_orb
    }

    /// The k vector of the k point: `sum_i m_i b_i / N_i`, the `Gamma`
    /// point at the index `0` (the points `m_i >= N_i / 2` are the
    /// negative momenta); a difference of multi-indices wraps modulo
    /// `N_i`, which folds `k - q` into the grid (`greens::MomentumGrid`).
    pub fn k_point(&self, k: KPointIdx) -> Vec<f64> {
        let mut out = vec![0.0; self.dim()];
        for (m, (n, b)) in self
            .grid()
            .multi(k)
            .iter()
            .zip(self.dims.iter().zip(&self.reciprocal))
        {
            let c = *m as f64 / *n as f64;
            for (o, bi) in out.iter_mut().zip(b) {
                *o += c * bi;
            }
        }
        out
    }

    /// The lattice vector `R = sum_i r_i a_i`.
    pub fn cartesian(&self, r: &[i64]) -> Vec<f64> {
        let mut out = vec![0.0; self.dim()];
        for (ri, a) in r.iter().zip(&self.vectors) {
            for (o, ai) in out.iter_mut().zip(a) {
                *o += *ri as f64 * ai;
            }
        }
        out
    }

    /// The displacement `R + tau_b - tau_a` of a term.
    pub fn displacement(&self, term: &Term) -> Vec<f64> {
        let mut d = self.cartesian(&term.r);
        let (ta, tb) = (
            &self.basis[term.a / self.n_orb],
            &self.basis[term.b / self.n_orb],
        );
        for ((o, xb), xa) in d.iter_mut().zip(tb).zip(ta) {
            *o += xb - xa;
        }
        d
    }

    /// The reciprocal vectors `b_j`.
    pub fn reciprocal(&self) -> &[Vec<f64>] {
        &self.reciprocal
    }

    /// The positions `tau_alpha` of the basis sites.
    pub fn basis(&self) -> &[Vec<f64>] {
        &self.basis
    }

    /// The hopping terms.
    pub fn hopping(&self) -> &[Term] {
        &self.hopping
    }

    /// The non-local density-density bonds `(a, b, r, v(t))`.
    pub fn bonds(&self) -> &[Term] {
        &self.v
    }

    /// The chemical potential `mu(t)`.
    pub fn mu(&self, t: f64) -> f64 {
        self.mu.value(t)
    }

    /// Whether the lattice has a non-local bond.
    pub fn has_v(&self) -> bool {
        !self.v.is_empty()
    }

    /// The on-site interaction `U_i(t)` of the site-orbital `i`.
    pub fn u_at(&self, i: usize, t: f64) -> f64 {
        self.u[i].value(t)
    }

    /// The on-site interaction `U_i` of the initial state (`t <= 0`).
    pub fn u_initial(&self, i: usize) -> f64 {
        self.u[i].initial()
    }

    /// The Zeeman field `h_i(t)` of the site-orbital `i`.
    pub fn zeeman_at(&self, i: usize, t: f64) -> f64 {
        self.zeeman[i].value(t)
    }

    /// The Zeeman field `h_i` of the initial state (`t <= 0`).
    pub fn zeeman_initial(&self, i: usize) -> f64 {
        self.zeeman[i].initial()
    }

    /// Whether the Zeeman field is identically zero at every time on
    /// every site-orbital: a lattice symmetric in the two spins
    /// (`docs/theory/kpoint-kanamori.md`, section 13).
    pub fn zeeman_is_zero(&self) -> bool {
        self.zeeman.iter().all(|c| c.v0 == 0.0 && c.v1 == 0.0)
    }

    /// The instantaneous interaction when it is a uniform, nonzero
    /// Hubbard `U` without any bond: `Some(U(t))`, otherwise `None` (the
    /// rule of the cluster, `Cluster::uniform_hubbard_u`).
    pub fn uniform_hubbard_u(&self, t: f64) -> Option<f64> {
        let u0 = self.u.first()?.value(t);
        let uniform = self.u.iter().all(|c| c.value(t) == u0);
        (uniform && u0 != 0.0 && !self.has_v() && !self.has_kanamori()).then_some(u0)
    }

    /// The instantaneous on-site interaction when it is a uniform,
    /// non-zero Hubbard `U`, with or without bonds: `Some(U(t))`,
    /// otherwise `None` (the rule of the cluster, `Cluster::uniform_u`).
    pub fn uniform_u(&self, t: f64) -> Option<f64> {
        let u0 = self.u.first()?.value(t);
        let uniform = self.u.iter().all(|c| c.value(t) == u0);
        (uniform && u0 != 0.0 && !self.has_kanamori()).then_some(u0)
    }

    /// The listed `U'` of the pair of site-orbitals `a < b` of a site;
    /// `None` when the pair takes the average of the two orbitals.
    pub fn up_pair(&self, a: usize, b: usize) -> Option<f64> {
        pair_value(&self.up_pair, a, b)
    }

    /// The listed `J` of the pair of site-orbitals `a < b` of a site;
    /// `None` when the pair takes the average of the two orbitals.
    pub fn j_pair(&self, a: usize, b: usize) -> Option<f64> {
        pair_value(&self.j_pair, a, b)
    }

    /// The `J'` of the pair of site-orbitals `a < b` of a site: the
    /// listed `J'`, else the listed `J` of the pair; `None` when the
    /// pair takes the averages of the two orbitals.
    pub fn jp_pair(&self, a: usize, b: usize) -> Option<f64> {
        pair_value(&self.jp_pair, a, b).or_else(|| pair_value(&self.j_pair, a, b))
    }

    /// Whether the lattice carries a Kanamori coupling: at least two
    /// orbitals per site and a non-zero `U'_i`, `J_i` or `J'_i` at some
    /// time, or a listed pair of orbitals; with one orbital per site the
    /// lists are inert (`Cluster::has_kanamori`).
    pub fn has_kanamori(&self) -> bool {
        self.n_orb > 1
            && (!self.up_pair.is_empty()
                || !self.j_pair.is_empty()
                || !self.jp_pair.is_empty()
                || self
                    .j
                    .iter()
                    .chain(self.up.iter())
                    .chain(self.jp.iter())
                    .any(|c| c.v0 != 0.0 || c.v1 != 0.0))
    }

    /// The interaction of one cell as a cluster: the sites of the basis
    /// with their orbitals, the on-site `U` and the Kanamori lists of the
    /// lattice, no hopping and no bond. Its bare vertex is the vertex of
    /// the lattice at every k point in the cell-periodic gauge
    /// (`docs/theory/kpoint-kanamori.md`, section 1).
    pub fn cell(&self) -> Result<Cluster, ClusterError> {
        let n = self.n_site_orbitals();
        Cluster::new(
            self.n_sites(),
            self.n_orb(),
            vec![Coupling::constant(0.0); n],
            Vec::new(),
            self.u.clone(),
            Vec::new(),
            Coupling::constant(0.0),
        )?
        .with_kanamori(self.j.clone(), self.up.clone())?
        .with_kanamori_pairs(self.up_pair.clone(), self.j_pair.clone())?
        .with_pair_hopping(self.jp.clone(), self.jp_pair.clone())
    }

    /// The Peierls pulse.
    pub fn pulse(&self) -> Option<&Pulse> {
        self.pulse.as_ref()
    }

    /// Whether the lattice is the stationary free reference of the
    /// optical response (`docs/acceptance/v2-contracts.md`, section 9.4):
    /// no on-site interaction at any time, no bond, no pulse and no
    /// drive of a one-particle coupling. Together with
    /// `has_decoupled_bands` such a lattice is the stationary free
    /// reference whose Drude weight is the diamagnetic term
    /// (`docs/theory/optical.md`, section 6).
    pub fn is_stationary_free(&self) -> bool {
        let constant = |c: &Coupling| c.drive.is_none();
        self.pulse.is_none()
            && self.v.is_empty()
            && self.u.iter().all(|c| c.v0 == 0.0 && c.v1 == 0.0)
            && constant(&self.mu)
            && self.eps.iter().all(constant)
            && self.zeeman.iter().all(constant)
            && self.hopping.iter().all(|term| constant(&term.c))
    }

    /// Whether the bands of the lattice are mutually decoupled: every
    /// hopping joins a site-orbital to itself, so the velocity is
    /// diagonal in the site-orbitals, like the Hamiltonian, and the Kubo
    /// bubble of a stationary free lattice vanishes. A sufficient
    /// condition: the bubble also vanishes when the velocity commutes
    /// with the Hamiltonian at every k point (`docs/theory/optical.md`,
    /// section 6).
    pub fn has_decoupled_bands(&self) -> bool {
        self.hopping.iter().all(|term| term.a == term.b)
    }

    /// The field `E(t)` on the KB steps (`pulse_field`).
    pub fn electric_field(&self, nt: i64, h: f64) -> Vec<f64> {
        pulse_field(self.pulse.as_ref(), nt, h)
    }

    /// The vector potential `A(t) = - int E dt` on the KB steps
    /// (`pulse_potential`).
    pub fn vector_potential(&self, order: i64, nt: i64, h: f64) -> Vec<f64> {
        pulse_potential(self.pulse.as_ref(), order, nt, h)
    }

    /// The Bloch Hamiltonian `h_{k sigma}` of the k point at time `t`
    /// with the vector potential `a` and the diagonal shift `-shift`, the
    /// couplings by `at`: one `n_so x n_so` block of the spin channel
    /// `spin` (`0` or `1`), whose Zeeman term is `(2 spin - 1) h_i (t)` on
    /// the diagonal.
    pub fn block(
        &self,
        k: &[f64],
        spin: usize,
        a: f64,
        shift: f64,
        at: impl Fn(&Coupling) -> f64,
    ) -> DenseMat {
        self.block_in(k, spin, Potential::field(a), shift, at)
    }

    /// [`Self::block`] under the potential `potential`: the vector
    /// potential `a` along the direction of the field and `b` along the
    /// Cartesian axis of the probe (`docs/theory/optical.md`, section
    /// 12.3).
    pub fn block_in(
        &self,
        k: &[f64],
        spin: usize,
        potential: Potential,
        shift: f64,
        at: impl Fn(&Coupling) -> f64,
    ) -> DenseMat {
        let s = self.n_site_orbitals();
        let sign = 2.0 * spin as f64 - 1.0;
        let mut h = DenseMat::zeros(s);
        for i in 0..s {
            let e = at(&self.eps[i]) - shift + sign * at(&self.zeeman[i]);
            h.set(i, i, Complex::new(e, 0.0));
        }
        for term in &self.hopping {
            let x = self
                .phase_in(k, potential, &self.displacement(term))
                .scale(at(&term.c));
            h.set(term.a, term.b, h.get(term.a, term.b) + x);
            h.set(term.b, term.a, h.get(term.b, term.a) + x.conj());
        }
        h
    }

    /// The velocity block `dh_k / dk_x` of the k point at time `t` with
    /// the vector potential `a`, along the Cartesian axis `axis`: the
    /// band velocity at `k - a e_alpha`, the component `x` of the
    /// current matrix of the spin channel (`e_alpha` the direction of
    /// the field, the first axis without one; `docs/theory/optical.md`,
    /// section 9).
    pub fn velocity(
        &self,
        k: &[f64],
        a: f64,
        axis: usize,
        at: impl Fn(&Coupling) -> f64,
    ) -> DenseMat {
        self.velocity_in(k, Potential { a, b: 0.0, axis }, at)
    }

    /// [`Self::velocity`] under the potential `potential`, along its axis:
    /// the band velocity at `k - a e_alpha - b e_x`.
    pub fn velocity_in(
        &self,
        k: &[f64],
        potential: Potential,
        at: impl Fn(&Coupling) -> f64,
    ) -> DenseMat {
        let s = self.n_site_orbitals();
        let axis = potential.axis;
        assert!(
            axis < self.dim(),
            "Lattice::velocity_in: the axis {axis} is out of range"
        );
        let mut v = DenseMat::zeros(s);
        for term in &self.hopping {
            let d = self.displacement(term);
            let x = Complex::new(0.0, d[axis]) * self.phase_in(k, potential, &d).scale(at(&term.c));
            v.set(term.a, term.b, v.get(term.a, term.b) + x);
            v.set(term.b, term.a, v.get(term.b, term.a) + x.conj());
        }
        v
    }

    /// The curvature block `d^2 h_k / d k_x^2` of the k point at time
    /// `t` with the vector potential `a`, along the Cartesian axis
    /// `axis`: the band curvature at `k - a e_alpha`, the component `x`
    /// of the diamagnetic (contact) term of the optical response
    /// (`docs/acceptance/v2-contracts.md`, section 9.1); the second
    /// derivative of `t e^{i (k - a e_alpha) . D}` with respect to `k_x`
    /// is `- D_x^2` times the phase.
    pub fn curvature(
        &self,
        k: &[f64],
        a: f64,
        axis: usize,
        at: impl Fn(&Coupling) -> f64,
    ) -> DenseMat {
        self.curvature_in(k, Potential { a, b: 0.0, axis }, at)
    }

    /// [`Self::curvature`] under the potential `potential`, along its
    /// axis: the band curvature at `k - a e_alpha - b e_x`.
    pub fn curvature_in(
        &self,
        k: &[f64],
        potential: Potential,
        at: impl Fn(&Coupling) -> f64,
    ) -> DenseMat {
        let s = self.n_site_orbitals();
        let axis = potential.axis;
        assert!(
            axis < self.dim(),
            "Lattice::curvature_in: the axis {axis} is out of range"
        );
        let mut c = DenseMat::zeros(s);
        for term in &self.hopping {
            let d = self.displacement(term);
            let x = (-d[axis] * d[axis]) * self.phase_in(k, potential, &d).scale(at(&term.c));
            c.set(term.a, term.b, c.get(term.a, term.b) + x);
            c.set(term.b, term.a, c.get(term.b, term.a) + x.conj());
        }
        c
    }

    /// The physical one-particle Hamiltonian `h_{k sigma}(t)` of the spin
    /// channel `spin` on the time grid of `contour` (no chemical-potential
    /// shift, no field); the Matsubara slot carries the initial values.
    pub fn one_particle(&self, k: KPointIdx, spin: usize, contour: &Contour) -> TimeFunction {
        let s = self.n_site_orbitals();
        let kv = self.k_point(k);
        let dt = contour.tmax() / contour.nt as f64;
        let mut h = TimeFunction::zeros(contour.nt as usize, s, s);
        for tstp in 0..=contour.nt {
            let b = self.block(&kv, spin, 0.0, 0.0, |c| c.value(tstp as f64 * dt));
            h.block_mut(tstp).copy_from_slice(b.raw());
        }
        let b = self.block(&kv, spin, 0.0, 0.0, Coupling::initial);
        h.block_mut(MATSUBARA).copy_from_slice(b.raw());
        h
    }

    /// The Bloch Hamiltonian `h_{k sigma}` as the solvers receive it:
    /// `one_particle` with the Peierls phase (`a_field` on the KB steps,
    /// see `vector_potential`) and the `-(mu(t) - mu0)` shift on the
    /// diagonal; `mu0` must be the initial value of `mu(t)`.
    pub fn hamiltonian(
        &self,
        k: KPointIdx,
        spin: usize,
        contour: &Contour,
        mu0: f64,
        a_field: &[f64],
    ) -> TimeFunction {
        self.hamiltonian_in(k, spin, contour, mu0, a_field, None)
    }

    /// [`Self::hamiltonian`] with the probe `probe`: its vector potential
    /// adds the Peierls phase along its Cartesian axis
    /// (`docs/theory/optical.md`, section 12.3); `None` is the phase of
    /// the field alone.
    pub fn hamiltonian_in(
        &self,
        k: KPointIdx,
        spin: usize,
        contour: &Contour,
        mu0: f64,
        a_field: &[f64],
        probe: Option<&Probe>,
    ) -> TimeFunction {
        assert_eq!(
            self.mu.v0, mu0,
            "Lattice::hamiltonian: mu(t) must start at the solver mu {mu0}"
        );
        assert!(
            a_field.len() as i64 >= contour.nt + 2,
            "Lattice::hamiltonian: a_field needs the KB steps 0..=nt + 1"
        );
        if let Some(probe) = probe {
            assert!(
                probe.values.len() as i64 >= contour.nt + 2,
                "Lattice::hamiltonian_in: the probe needs the KB steps 0..=nt + 1"
            );
        }
        let s = self.n_site_orbitals();
        let kv = self.k_point(k);
        let dt = contour.tmax() / contour.nt as f64;
        let mut h = TimeFunction::zeros(contour.nt as usize, s, s);
        for tstp in 0..=contour.nt {
            let t = tstp as f64 * dt;
            let shift = self.mu.value(t) - mu0;
            let b = self.block_in(&kv, spin, potential_at(a_field, tstp, probe), shift, |c| {
                c.value(t)
            });
            h.block_mut(tstp).copy_from_slice(b.raw());
        }
        let b = self.block(&kv, spin, 0.0, 0.0, Coupling::initial);
        h.block_mut(MATSUBARA).copy_from_slice(b.raw());
        h
    }

    /// The vertex `V(q, t)` of the bonds in the cell-periodic gauge
    /// (`docs/theory/lattice.md`, section 3; the on-site `U` is not
    /// included): every bond adds `v(t) (e^{i q . R} + e^{-i q . R})` with
    /// its lattice vector `R` at `(a, b)` and `(b, a)`, a real symmetric
    /// block. The positions of the basis enter the cell-periodic phases of
    /// the Green's functions, not the vertex; `R` is the displacement `D`
    /// for one site-orbital per cell or coincident positions of the basis.
    pub fn v_q(&self, q: &[f64], at: impl Fn(&Coupling) -> f64) -> DenseMat {
        let s = self.n_site_orbitals();
        let mut v = DenseMat::zeros(s);
        for term in &self.v {
            let d = self.cartesian(&term.r);
            let theta: f64 = q.iter().zip(&d).map(|(qi, di)| qi * di).sum();
            let x = Complex::new(2.0 * at(&term.c) * theta.cos(), 0.0);
            // the bond and its reverse are both in `x`: a bond between a
            // site-orbital and itself over `R` adds once
            v.set(term.a, term.b, v.get(term.a, term.b) + x);
            if term.a != term.b {
                v.set(term.b, term.a, v.get(term.b, term.a) + x);
            }
        }
        v
    }

    /// The phase `exp(i (k . d - a (axis_f . d) - b d_x))` of a displacement
    /// under the potential `potential`: the vector potential `a` along
    /// the direction `axis_f` of the field (the first axis without a
    /// field) and `b` along the Cartesian axis of the probe
    /// (`docs/theory/optical.md`, section 12.3).
    fn phase_in(&self, k: &[f64], potential: Potential, d: &[f64]) -> Complex {
        // the zero components of the direction are skipped: the first
        // axis is the phase `a * d[0]` bit for bit
        let along = |axis: &[f64]| {
            axis.iter()
                .zip(d)
                .filter(|(x, _)| **x != 0.0)
                .map(|(x, di)| x * di)
                .sum::<f64>()
        };
        let shift = match &self.pulse {
            Some(pulse) => along(&pulse.axis),
            None => d[0],
        };
        let mut theta = k.iter().zip(d).map(|(ki, di)| ki * di).sum::<f64>() - potential.a * shift;
        // the probe is a second direction of the phase; without one the
        // phase is the one of the model, bit for bit
        if potential.b != 0.0 {
            theta -= potential.b * d[potential.axis];
        }
        Complex::new(theta.cos(), theta.sin())
    }
}

/// The field `E(t)` of a pulse on the KB steps (`nt + 2` entries; zero
/// in the Matsubara slot and without a pulse), `t_n = n h`; shared by the
/// lattice and the cluster.
pub fn pulse_field(pulse: Option<&Pulse>, nt: i64, h: f64) -> Vec<f64> {
    let mut e = vec![0.0; nt as usize + 2];
    if let Some(pulse) = pulse {
        for n in 0..=nt {
            e[n as usize + 1] = pulse.field(n as f64 * h);
        }
    }
    e
}

/// The vector potential `A(t) = - int E dt` of a pulse on the KB steps
/// by the Gregory weights of the solver order (`gregory_integral`);
/// shared by the lattice and the cluster.
pub fn pulse_potential(pulse: Option<&Pulse>, order: i64, nt: i64, h: f64) -> Vec<f64> {
    let a = gregory_integral(&pulse_field(pulse, nt, h), h, nt, order);
    a.iter().map(|x| -x).collect()
}

/// `F(t_n) = int_0^{t_n} e(t) dt` by the Gregory weights of the order
/// `order` on the start-up rows: `F` on the KB steps (`nt + 2` entries,
/// zero in the Matsubara slot), `e` on the KB steps.
pub fn gregory_integral(e: &[f64], h: f64, nt: i64, order: i64) -> Vec<f64> {
    assert!(
        e.len() as i64 >= nt + 2,
        "gregory_integral: e needs the KB steps"
    );
    let k = order.min(nt);
    let integ = Integrator::new(k);
    let mut f = vec![0.0; nt as usize + 2];
    for tstp in 0..=nt {
        let n1 = tstp.max(k);
        let mut acc = 0.0;
        for n in 0..=n1 {
            acc += integ.giw.at(tstp as usize, n as usize) * e[n as usize + 1];
        }
        f[tstp as usize + 1] = h * acc;
    }
    f
}

/// The inverse of a small square matrix by Gauss-Jordan elimination;
/// `None` when the matrix is singular.
fn inverse(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut m: Vec<Vec<f64>> = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut r = row.clone();
            r.extend((0..n).map(|j| if i == j { 1.0 } else { 0.0 }));
            r
        })
        .collect();
    for col in 0..n {
        let pivot = (col..n)
            .max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()).then(j.cmp(&i)))?;
        if m[pivot][col].abs() <= 1e-14 {
            return None;
        }
        m.swap(col, pivot);
        let p = m[col][col];
        for x in &mut m[col] {
            *x /= p;
        }
        for row in 0..n {
            if row != col {
                let f = m[row][col];
                let pivot_row = m[col].clone();
                for (x, p) in m[row].iter_mut().zip(pivot_row.iter()) {
                    *x -= f * p;
                }
            }
        }
    }
    Some(m.into_iter().map(|mut r| r.split_off(n)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::Drive;

    /// The ring of `n` sites: the term `R = a` with the hopping `t`.
    fn ring(n: usize, t: f64, u: f64, mu: f64) -> Lattice {
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(t),
            }],
            vec![Coupling::constant(u)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap()
    }

    /// The lattice of one site of two orbitals: `U = 2` on each and a
    /// hopping `t` between the orbitals.
    fn two_orbital_site(t: f64) -> Lattice {
        Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![Coupling::constant(0.0); 2],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(t),
            }],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(1.0),
        )
        .unwrap()
    }

    /// The Kanamori lists of the lattice follow those of the cluster
    /// (`docs/theory/kpoint-kanamori.md`, section 1): `J' = J` unless it
    /// is set apart, a listed pair once and in the order of its
    /// site-orbitals, the lists inert with one orbital per site, no
    /// uniform `U` for the total double occupancy with a Kanamori
    /// coupling; and the cell of the lattice is the cluster of its
    /// interaction.
    #[test]
    fn kanamori_lists_and_the_cell() {
        let free = two_orbital_site(0.4);
        assert!(!free.has_kanamori());
        assert_eq!(free.uniform_u(0.0), Some(2.0));
        let lists = vec![Coupling::constant(0.3); 2];
        let up = vec![Coupling::constant(1.2); 2];
        let jp = vec![Coupling::constant(0.1); 2];
        let lattice = free
            .clone()
            .with_kanamori(lists.clone(), up.clone())
            .unwrap()
            .with_kanamori_pairs(vec![(0, 1, 1.5)], vec![])
            .unwrap()
            .with_pair_hopping(jp.clone(), vec![(0, 1, 0.5)])
            .unwrap();
        assert!(lattice.has_kanamori());
        assert_eq!(lattice.uniform_u(0.0), None);
        let cell = lattice.cell().unwrap();
        assert_eq!(cell.jp_pair(0, 1), Some(0.5));
        assert_eq!(cell.up_pair(0, 1), Some(1.5));
        assert_eq!(cell.j_pair(0, 1), None);
        assert_eq!(cell.jp_initial(0), 0.1);
        let expected = Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_kanamori(lists, up)
        .unwrap()
        .with_kanamori_pairs(vec![(0, 1, 1.5)], vec![])
        .unwrap()
        .with_pair_hopping(jp, vec![(0, 1, 0.5)])
        .unwrap();
        assert_eq!(cell, expected);
        // `J' = J` without `with_pair_hopping`
        let default = free
            .clone()
            .with_kanamori(
                vec![Coupling::constant(0.3); 2],
                vec![Coupling::constant(0.0); 2],
            )
            .unwrap();
        assert_eq!(default.cell().unwrap().jp_initial(1), 0.3);
        // the lists are inert with one orbital per site
        let single = ring(4, -1.0, 2.0, 1.0)
            .with_kanamori(vec![Coupling::constant(1.0)], vec![Coupling::constant(1.0)])
            .unwrap();
        assert!(!single.has_kanamori());
        // the lengths and the listed pairs are checked
        assert_eq!(
            free.clone().with_kanamori(
                vec![Coupling::constant(0.0); 3],
                vec![Coupling::constant(0.0); 2],
            ),
            Err(LatticeError::LengthMismatch {
                name: "j",
                len: 3,
                n: 2
            })
        );
        assert_eq!(
            free.clone().with_kanamori_pairs(vec![(1, 0, 1.0)], vec![]),
            Err(LatticeError::Pair {
                name: "up_pair",
                a: 1,
                b: 0,
                twice: false
            })
        );
        assert_eq!(
            free.clone()
                .with_kanamori_pairs(vec![(0, 1, 1.0), (0, 1, 2.0)], vec![]),
            Err(LatticeError::Pair {
                name: "up_pair",
                a: 0,
                b: 1,
                twice: true
            })
        );
    }

    /// Case L1: the curvature block is the second derivative of the
    /// dispersion, the Peierls phase included; it matches the central
    /// difference of the velocity block and the closed form of a chain
    /// with two hopping ranges, and the square lattice couples to the
    /// first axis only.
    #[test]
    fn curvature_is_the_second_derivative() {
        let chain = Lattice::new(
            vec![6],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![
                Term {
                    a: 0,
                    b: 0,
                    r: vec![1],
                    c: Coupling::constant(-1.0),
                },
                Term {
                    a: 0,
                    b: 0,
                    r: vec![2],
                    c: Coupling::constant(-0.3),
                },
            ],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        for k in [0.3, 1.1, 2.4] {
            for a in [0.0, 0.4] {
                let c = chain.curvature(&[k], a, 0, Coupling::initial).get(0, 0).re;
                // d^2 (2 t_1 cos(k - a) + 2 t_2 cos(2 (k - a))) / dk^2
                let want = 2.0 * (k - a).cos() + 2.4 * (2.0 * (k - a)).cos();
                assert!((c - want).abs() < 1e-14, "{c}");
                let dk = 1e-4;
                let v = |x: f64| chain.velocity(&[x], a, 0, Coupling::initial).get(0, 0).re;
                assert!(
                    (c - (v(k + dk) - v(k - dk)) / (2.0 * dk)).abs() < 1e-7,
                    "{c}"
                );
            }
        }
        let square = Lattice::new(
            vec![4, 4],
            vec![vec![1.0, 0.0], vec![0.0, 1.0]],
            vec![vec![0.0, 0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![
                Term {
                    a: 0,
                    b: 0,
                    r: vec![1, 0],
                    c: Coupling::constant(-1.0),
                },
                Term {
                    a: 0,
                    b: 0,
                    r: vec![0, 1],
                    c: Coupling::constant(-1.0),
                },
            ],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        let c = square
            .curvature(&[0.7, 1.3], 0.2, 0, Coupling::initial)
            .get(0, 0)
            .re;
        assert!((c - 2.0 * 0.5_f64.cos()).abs() < 1e-14, "{c}");
    }

    /// Case L2 (V11): the velocity and the curvature take the Cartesian
    /// axis: along `x` and along `y` they are the first and the second
    /// derivative of the dispersion in `k_x` and in `k_y`, the vector
    /// potential shifting the first component alone, and the square
    /// lattice gives the component `y` at `(k_x, k_y)` as the component
    /// `x` at `(k_y, k_x)`.
    #[test]
    fn velocity_and_curvature_take_the_axis() {
        let c = Coupling::constant;
        let build = |tx: f64, ty: f64| {
            Lattice::new(
                vec![4, 4],
                vec![vec![1.0, 0.0], vec![0.0, 1.0]],
                vec![vec![0.0, 0.0]],
                1,
                vec![c(0.0)],
                vec![
                    Term {
                        a: 0,
                        b: 0,
                        r: vec![1, 0],
                        c: c(tx),
                    },
                    Term {
                        a: 0,
                        b: 0,
                        r: vec![0, 1],
                        c: c(ty),
                    },
                ],
                vec![c(0.0)],
                vec![],
                c(0.0),
            )
            .unwrap()
        };
        let (tx, ty) = (-1.0, -0.7);
        let lattice = build(tx, ty);
        for (kx, ky) in [(0.3, 1.1), (2.4, -0.6)] {
            for a in [0.0, 0.4] {
                // eps = 2 tx cos (k_x - a) + 2 ty cos (k_y)
                let vx = lattice.velocity(&[kx, ky], a, 0, Coupling::initial);
                let vy = lattice.velocity(&[kx, ky], a, 1, Coupling::initial);
                assert!((vx.get(0, 0).re + 2.0 * tx * (kx - a).sin()).abs() < 1e-14);
                assert!((vy.get(0, 0).re + 2.0 * ty * ky.sin()).abs() < 1e-14);
                let cx = lattice.curvature(&[kx, ky], a, 0, Coupling::initial);
                let cy = lattice.curvature(&[kx, ky], a, 1, Coupling::initial);
                assert!((cx.get(0, 0).re + 2.0 * tx * (kx - a).cos()).abs() < 1e-14);
                assert!((cy.get(0, 0).re + 2.0 * ty * ky.cos()).abs() < 1e-14);
            }
        }
        // the square lattice: the component y at (k_x, k_y) is the
        // component x at (k_y, k_x)
        let square = build(-1.0, -1.0);
        let vy = square.velocity(&[0.3, 1.1], 0.0, 1, Coupling::initial);
        let vx = square.velocity(&[1.1, 0.3], 0.0, 0, Coupling::initial);
        assert!((vy.get(0, 0).re - vx.get(0, 0).re).abs() < 1e-14);
        assert!((vy.get(0, 0).re - 2.0 * 1.1_f64.sin()).abs() < 1e-14);
    }

    /// Case L2 (V11): an axis out of range panics.
    #[test]
    #[should_panic(expected = "the axis 2 is out of range")]
    fn an_axis_out_of_range_panics() {
        let lattice = ring(4, -1.0, 0.0, 1.0);
        let _ = lattice.velocity(&[0.0], 0.0, 2, Coupling::initial);
    }

    /// Case L2 (V11): the bands are mutually decoupled when every hopping
    /// joins a site-orbital to itself: one band always, two orbitals with
    /// a dispersion each; a hopping between two site-orbitals declares
    /// them coupled, a hybridization without displacement included
    /// (`docs/theory/optical.md`, section 6).
    #[test]
    fn decoupled_bands() {
        let c = Coupling::constant;
        assert!(ring(4, -1.0, 0.0, 1.0).has_decoupled_bands());
        let two_orbitals = |hybrid: Option<f64>| {
            let mut hopping = vec![
                Term {
                    a: 0,
                    b: 0,
                    r: vec![1],
                    c: c(-1.0),
                },
                Term {
                    a: 1,
                    b: 1,
                    r: vec![1],
                    c: c(-0.5),
                },
            ];
            if let Some(t) = hybrid {
                hopping.push(Term {
                    a: 0,
                    b: 1,
                    r: vec![0],
                    c: c(t),
                });
            }
            Lattice::new(
                vec![4],
                vec![vec![1.0]],
                vec![vec![0.0]],
                2,
                vec![c(0.0); 2],
                hopping,
                vec![c(0.0); 2],
                vec![],
                c(0.0),
            )
            .unwrap()
        };
        assert!(two_orbitals(None).has_decoupled_bands());
        assert!(!two_orbitals(Some(0.3)).has_decoupled_bands());
    }

    /// Case L1: the stationary free reference of the optical response
    /// has no interaction at any time, no bond, no pulse and no drive.
    #[test]
    fn stationary_free_lattice() {
        let build = |u: Coupling, hop: Coupling, mu: Coupling, bond: bool| {
            let v = if bond {
                vec![Term {
                    a: 0,
                    b: 0,
                    r: vec![1],
                    c: Coupling::constant(0.5),
                }]
            } else {
                vec![]
            };
            Lattice::new(
                vec![4],
                vec![vec![1.0]],
                vec![vec![0.0]],
                1,
                vec![Coupling::constant(0.0)],
                vec![Term {
                    a: 0,
                    b: 0,
                    r: vec![1],
                    c: hop,
                }],
                vec![u],
                v,
                mu,
            )
            .unwrap()
        };
        let step = Drive::step(0.0);
        assert!(
            build(
                Coupling::constant(0.0),
                Coupling::constant(-1.0),
                Coupling::constant(0.5),
                false
            )
            .is_stationary_free()
        );
        assert!(
            build(
                Coupling::driven(0.0, 0.0, step.clone()),
                Coupling::constant(-1.0),
                Coupling::constant(0.5),
                false
            )
            .is_stationary_free()
        );
        for (u, hop, mu, bond) in [
            (
                Coupling::constant(1.0),
                Coupling::constant(-1.0),
                Coupling::constant(0.5),
                false,
            ),
            (
                Coupling::driven(0.0, 1.0, step.clone()),
                Coupling::constant(-1.0),
                Coupling::constant(0.5),
                false,
            ),
            (
                Coupling::constant(0.0),
                Coupling::driven(-1.0, -0.5, step.clone()),
                Coupling::constant(0.5),
                false,
            ),
            (
                Coupling::constant(0.0),
                Coupling::constant(-1.0),
                Coupling::driven(0.5, 0.6, step),
                false,
            ),
            (
                Coupling::constant(0.0),
                Coupling::constant(-1.0),
                Coupling::constant(0.5),
                true,
            ),
        ] {
            assert!(
                !build(u.clone(), hop.clone(), mu.clone(), bond).is_stationary_free(),
                "{u:?} {hop:?} {mu:?} {bond}"
            );
        }
        let free = build(
            Coupling::constant(0.0),
            Coupling::constant(-1.0),
            Coupling::constant(0.5),
            false,
        );
        let pulse = Pulse::new(1.0, 1.0, 1.0, 0.5);
        assert!(!free.clone().with_pulse(pulse).is_stationary_free());
        assert!(free.is_stationary_free());
    }

    /// The Zeeman field splits the two spin channels of every k point by
    /// `(2 spin - 1) h_i (t)` on the diagonal and ends the stationary free
    /// reference; the length of the list is checked.
    #[test]
    fn the_zeeman_field_splits_the_spins() {
        let base = ring(2, -1.0, 0.0, 1.0);
        assert_eq!(
            base.clone().with_zeeman(vec![]).unwrap_err(),
            LatticeError::LengthMismatch {
                name: "zeeman",
                len: 0,
                n: 1
            }
        );
        let lattice = base
            .clone()
            .with_zeeman(vec![Coupling::driven(0.3, 0.6, Drive::step(0.0))])
            .unwrap();
        assert!(base.is_stationary_free());
        assert!(!lattice.is_stationary_free());
        assert_eq!(lattice.zeeman_initial(0), 0.3);
        assert_eq!(lattice.zeeman_at(0, 1.0), 0.6);
        let kv = lattice.k_point(KPointIdx(0));
        // the band of the ring at k = 0 is `2 t = -2`
        assert_eq!(
            lattice
                .block(&kv, 0, 0.0, 0.0, Coupling::initial)
                .get(0, 0)
                .re,
            -2.3
        );
        assert_eq!(
            lattice
                .block(&kv, 1, 0.0, 0.0, Coupling::initial)
                .get(0, 0)
                .re,
            -1.7
        );
        let contour = Contour::new(4, 8, 1, 1, 0.4, 5.0);
        for spin in 0..2 {
            let h = lattice.one_particle(KPointIdx(0), spin, &contour);
            assert_eq!(
                h.block(MATSUBARA)[0].re,
                -2.0 + (2.0 * spin as f64 - 1.0) * 0.3
            );
            for tstp in 0..=4 {
                assert_eq!(h.block(tstp)[0].re, -2.0 + (2.0 * spin as f64 - 1.0) * 0.6);
            }
        }
    }

    /// Case L1: `h_k` of the ring and the Peierls phase.
    #[test]
    fn ring_dispersion_and_phase() {
        let lattice = ring(4, -1.0, 0.0, 1.0);
        let at = |c: &Coupling| c.value(0.0);
        for (j, k) in [0.0, PI / 2.0, PI, 3.0 * PI / 2.0].iter().enumerate() {
            let kv = lattice.k_point(KPointIdx(j));
            assert!((kv[0] - k).abs() < 1e-14, "{kv:?}");
            let h = lattice.block(&kv, 0, 0.0, 0.0, at).get(0, 0).re;
            assert!((h + 2.0 * k.cos()).abs() < 1e-14, "{h}");
            let a = 0.3;
            let h = lattice.block(&kv, 0, a, 0.0, at).get(0, 0).re;
            assert!((h + 2.0 * (k - a).cos()).abs() < 1e-14, "{h}");
            let v = lattice.velocity(&kv, a, 0, at).get(0, 0).re;
            // d(2 t cos(k - a)) / dk = -2 t sin(k - a)
            assert!((v - 2.0 * (k - a).sin()).abs() < 1e-14, "{v}");
        }
        assert_eq!(lattice.nk(), 4);
        assert_eq!(lattice.weight(), 0.25);
    }

    /// Case L1: the basis positions enter the phases of a two-site cell.
    #[test]
    fn two_site_cell_carries_the_basis_positions() {
        let lattice = Lattice::new(
            vec![2],
            vec![vec![2.0]],
            vec![vec![0.0], vec![0.5]],
            1,
            vec![Coupling::constant(0.0); 2],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        let k = PI / 2.0;
        let h = lattice.block(&[k], 0, 0.0, 0.0, Coupling::initial);
        // D = tau_b - tau_a = 0.5: t e^{i k . D} with t = -1
        let theta = k * 0.5;
        let want = Complex::new(-theta.cos(), -theta.sin());
        assert!((h.get(0, 1) - want).abs() < 1e-14, "{:?}", h.get(0, 1));
        assert!((h.get(1, 0) - want.conj()).abs() < 1e-14);
    }

    /// Case L1: the reciprocal vectors of a non-orthogonal lattice.
    #[test]
    fn reciprocal_vectors_of_an_oblique_lattice() {
        let lattice = Lattice::new(
            vec![2, 2],
            vec![vec![1.0, 0.0], vec![0.5, 0.75f64.sqrt()]],
            vec![vec![0.0, 0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        for a in &lattice.vectors {
            for b in &lattice.reciprocal {
                let x = a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>() / (2.0 * PI);
                let y = (x - x.round()).abs();
                assert!(y < 1e-14, "{x}");
            }
        }
        assert_eq!(lattice.dim(), 2);
        assert_eq!(lattice.nk(), 4);
    }

    /// Case L1: the vector potential of `E = sin(omega t)` converges
    /// with the order of the Gregory weights.
    #[test]
    fn vector_potential_of_a_sine() {
        let (omega, order) = (1.0, 4);
        let error = |h: f64, nt: i64| {
            let e: Vec<f64> = (0..=nt + 1)
                .map(|n| {
                    if n == 0 {
                        0.0
                    } else {
                        (omega * (n - 1) as f64 * h).sin()
                    }
                })
                .collect();
            let a: Vec<f64> = gregory_integral(&e, h, nt, order)
                .iter()
                .map(|x| -x)
                .collect();
            (1..=nt as usize + 1)
                .map(|n| {
                    let t = (n - 1) as f64 * h;
                    (a[n] - ((omega * t).cos() - 1.0) / omega).abs()
                })
                .fold(0.0, f64::max)
        };
        let (e1, e2) = (error(0.1, 10), error(0.05, 20));
        eprintln!("A(t) of sin(omega t): error {e1:.3e} at h = 0.1, {e2:.3e} at h = 0.05");
        assert!(e2 < e1 / 10.0, "{e1:.3e} {e2:.3e}");
    }

    /// Case L1: `V(q) = 2 v cos q` of the nearest-neighbour chain, and
    /// the pulse field and potential vanish without a pulse.
    #[test]
    fn vertex_of_the_chain_and_no_pulse() {
        let lattice = Lattice::new(
            vec![4],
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
            vec![Coupling::constant(2.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(0.5),
            }],
            Coupling::constant(1.0),
        )
        .unwrap();
        for q in [0.0, 0.7, PI] {
            let got = lattice.v_q(&[q], Coupling::initial).get(0, 0).re;
            assert!((got - 2.0 * 0.5 * q.cos()).abs() < 1e-14, "{got}");
        }
        let a = lattice.vector_potential(4, 10, 0.05);
        assert!(a.iter().all(|&x| x == 0.0));
        let lattice = lattice.with_pulse(Pulse::new(1.0, 6.0, 1.0, 0.5));
        let a = lattice.vector_potential(4, 40, 0.05);
        assert!(a.iter().any(|&x| x != 0.0));
        assert_eq!(a.len(), 42);
    }

    /// The square lattice of the hopping `t` along both axes, one orbital
    /// per cell.
    fn square(t: f64) -> Lattice {
        Lattice::new(
            vec![4, 4],
            vec![vec![1.0, 0.0], vec![0.0, 1.0]],
            vec![vec![0.0, 0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![
                Term {
                    a: 0,
                    b: 0,
                    r: vec![1, 0],
                    c: Coupling::constant(t),
                },
                Term {
                    a: 0,
                    b: 0,
                    r: vec![0, 1],
                    c: Coupling::constant(t),
                },
            ],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// Whether two square blocks are equal element by element.
    fn same(a: &DenseMat, b: &DenseMat) -> bool {
        (0..a.nrows()).all(|i| (0..a.nrows()).all(|j| a.get(i, j) == b.get(i, j)))
    }

    /// `c (a - b)` element by element.
    fn difference(a: &DenseMat, b: &DenseMat, c: f64) -> DenseMat {
        let mut out = DenseMat::zeros(a.nrows());
        for i in 0..a.nrows() {
            for j in 0..a.nrows() {
                out.set(i, j, (a.get(i, j) - b.get(i, j)).scale(c));
            }
        }
        out
    }

    /// The largest modulus of the entries of a square block.
    fn largest(a: &DenseMat) -> f64 {
        (0..a.nrows())
            .flat_map(|i| (0..a.nrows()).map(move |j| (i, j)))
            .map(|(i, j)| {
                let z = a.get(i, j);
                (z.re * z.re + z.im * z.im).sqrt()
            })
            .fold(0.0, f64::max)
    }

    /// Case V14 (the model): the probe of the conserving response is a
    /// second direction of the Peierls phase. A probe `b` along the
    /// Cartesian axis `x` shifts the momentum by `b` along `x`,
    /// `h (k; a, b e_x) = h (k - b e_x; a)`; the velocity and the curvature
    /// under the probe are the derivatives of the block with respect to
    /// `k_x` there. Without a probe the block, the velocity, the curvature
    /// and the history of the Hamiltonian are those of the field alone,
    /// bit for bit; with one the history carries it step by step.
    #[test]
    fn the_probe_is_a_second_direction_of_the_phase() {
        let lattice = square(-1.0);
        let k = [0.3, 0.7];
        let (a, b) = (0.11, 0.23);
        let at = |c: &Coupling| c.value(0.4);
        let field = Potential::field(a);
        let probe = Potential { a, b, axis: 1 };
        let plain = lattice.block_in(&k, 0, field, 0.0, at);
        let shifted = [k[0], k[1] - b];
        assert!(same(
            &lattice.block_in(&k, 0, probe, 0.0, at),
            &lattice.block_in(&shifted, 0, field, 0.0, at)
        ));
        assert!(!same(&lattice.block_in(&k, 0, probe, 0.0, at), &plain));
        // the derivatives with respect to k_y at the potential of the probe
        let d = 1e-4;
        let at_k = |q: f64| lattice.block_in(&[k[0], q], 0, probe, 0.0, at);
        let first = difference(&at_k(k[1] + d), &at_k(k[1] - d), 1.0 / (2.0 * d));
        let second = difference(
            &difference(&at_k(k[1] + d), &at_k(k[1]), 1.0),
            &difference(&at_k(k[1]), &at_k(k[1] - d), 1.0),
            1.0 / (d * d),
        );
        let v = lattice.velocity_in(&k, probe, at);
        let c = lattice.curvature_in(&k, probe, at);
        assert!(largest(&difference(&first, &v, 1.0)) < 1e-8 * largest(&v));
        assert!(largest(&difference(&second, &c, 1.0)) < 1e-6 * largest(&c));
        // without a probe: the functions of the field, bit for bit
        let none = Potential { a, b: 0.0, axis: 1 };
        assert!(same(&plain, &lattice.block(&k, 0, a, 0.0, at)));
        assert!(same(
            &lattice.velocity_in(&k, none, at),
            &lattice.velocity(&k, a, 1, at)
        ));
        assert!(same(
            &lattice.curvature_in(&k, none, at),
            &lattice.curvature(&k, a, 1, at)
        ));
        // the histories on the grid
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let a_field: Vec<f64> = vec![0.0, 0.05, 0.1, 0.15];
        let history = Probe::step(1, 1, b, 2);
        assert_eq!(history.values, vec![0.0, 0.0, b, b]);
        let bare = lattice.hamiltonian(KPointIdx(0), 0, &contour, 0.0, &a_field);
        let alone = lattice.hamiltonian_in(KPointIdx(0), 0, &contour, 0.0, &a_field, None);
        let driven =
            lattice.hamiltonian_in(KPointIdx(0), 0, &contour, 0.0, &a_field, Some(&history));
        for tstp in 0..=2 {
            assert_eq!(alone.block(tstp), bare.block(tstp));
            let expected = lattice.block_in(
                &lattice.k_point(KPointIdx(0)),
                0,
                potential_at(&a_field, tstp, Some(&history)),
                0.0,
                |c| c.value(tstp as f64 * 0.1),
            );
            assert_eq!(driven.block(tstp), expected.raw());
        }
        assert_eq!(driven.block(MATSUBARA), bare.block(MATSUBARA));
    }
}
