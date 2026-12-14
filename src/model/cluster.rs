//
// Project : QuYuan (曲院)
// File    : src/model/cluster.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the real-space cluster model
//

//! The real-space cluster model of PLAN.md section 2.1: a finite set of
//! sites with `n_orb` orbitals each and both spins, on-site energies and
//! hoppings `h_ij(t)`, the on-site interaction `U_i(t)` and the
//! non-local density-density interaction `V_ij(t)`. A cluster with several
//! orbitals per site may carry the Kanamori couplings `U'_i(t)` and
//! `J_i(t)` (`with_kanamori`, `docs/theory/kanamori.md`); they are zero by
//! default and do not enter `interaction`.
//!
//! *Remarks* : *Index*
//!
//! The spin-orbital index of the dense block is
//! `(site * n_orb + orb) * 2 + spin` (`greens::cluster_index`); the
//! spin-free site-orbital index is `site * n_orb + orb`. The total number
//! of spin-orbitals is `2 * n_sites * n_orb`, even by construction and at
//! most `MAX_SPIN_ORBITALS`; the count is checked in two layers, the
//! parity first and the maximum second.
//!
//! *Remarks* : *Chemical potential*
//!
//! The solvers use a fixed `mu0`. A time-dependent `mu(t)` enters the
//! Hamiltonian handed to the solver as the diagonal shift
//! `-(mu(t) - mu0)`, see `hamiltonian`; the Matsubara slot carries no
//! shift, so `mu(t)` must equal `mu0` for `t <= 0`, which every drive
//! shape guarantees when it starts at `t >= 0` and the coupling has
//! `v0 = mu0`.
//!
//! *Remarks* : *Peierls phase*
//!
//! A cluster may carry the Peierls pulse of the lattice (`with_field`,
//! `docs/theory/lattice.md`, section 2) on the hoppings that have a key
//! vector (`with_bond_vectors`): the field acts along the first Cartesian
//! axis; the element `h_ij = <i| H |j>` of the hopping `(i, j)` whose key
//! vector `D_ij` points from the site `i` to the site `j` carries
//! `t_ij (t) exp(-i A (t) . D_ij)` with `A = - int E dt`, and `h_ji` the
//! conjugate, the real-space image of the lattice phase
//! `t exp(i (k - A) . D)` under the Fourier correspondence of section 8
//! of `docs/theory/lattice.md`. The solvers and the energy take the
//! Hamiltonian in the field (`hamiltonian_in_field`,
//! `one_particle_in_field`); without a phase the blocks are those of the
//! field-free cluster, bit for bit.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, TimeFunction};

use kadanoffbaym::types::MATSUBARA;

use crate::model::lattice::Pulse;

use crate::model::Coupling;
use crate::model::lattice::{pulse_field, pulse_potential};
use crate::model::potential_at;
use crate::model::{Potential, Probe};

use crate::greens::{SPIN, cluster_index};

/// Maximum number of spin-orbitals of a cluster (PLAN.md section 2.1).
pub const MAX_SPIN_ORBITALS: usize = 24;

/// An invalid cluster definition.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ClusterError {
    /// The number of spin-orbitals is odd (the parity layer).
    OddSpinOrbitals {
        /// The offending count.
        n: usize,
    },

    /// The number of spin-orbitals exceeds `MAX_SPIN_ORBITALS`.
    TooManySpinOrbitals {
        /// The offending count.
        n: usize,
        /// The maximum.
        max: usize,
    },

    /// A hopping or a `V_ij` bond has equal site-orbitals.
    DegenerateBond {
        /// The site-orbital index of both ends.
        i: usize,
    },

    /// A hopping or a `V_ij` bond has a site-orbital out of range.
    BondOutOfRange {
        /// The offending site-orbital index.
        i: usize,
    },

    /// The length of a per-site-orbital list does not match the cluster.
    LengthMismatch {
        /// The name of the list.
        name: &'static str,
        /// Its length.
        len: usize,
        /// The number of site-orbitals.
        n: usize,
    },

    /// A listed pair of orbitals is not two site-orbitals `a < b` of one
    /// site, or is listed twice (`with_kanamori_pairs`).
    Pair {
        /// The name of the list.
        name: &'static str,

        /// The first site-orbital.
        a: usize,

        /// The second site-orbital.
        b: usize,

        /// Whether the pair is listed twice.
        twice: bool,
    },
}

impl Display for ClusterError {
    /// The error and its counts.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            ClusterError::OddSpinOrbitals { n } => {
                write!(f, "the number of spin-orbitals {n} is odd")
            }
            ClusterError::TooManySpinOrbitals { n, max } => {
                write!(
                    f,
                    "the number of spin-orbitals {n} exceeds the maximum {max}"
                )
            }
            ClusterError::DegenerateBond { i } => {
                write!(f, "a bond joins the site-orbital {i} to itself")
            }
            ClusterError::BondOutOfRange { i } => {
                write!(f, "a bond reaches the site-orbital {i}, out of range")
            }
            ClusterError::LengthMismatch { name, len, n } => {
                write!(f, "{name} has {len} entries, expected {n}")
            }
            ClusterError::Pair {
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
            ClusterError::Pair {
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

impl Error for ClusterError {}

/// A real-space cluster.
#[derive(Clone, Debug, PartialEq)]
pub struct Cluster {
    /// Number of sites.
    n_sites: usize,

    /// Orbitals per site.
    n_orb: usize,

    /// On-site energies `eps_i(t)`, per site-orbital.
    eps: Vec<Coupling>,

    /// Hoppings `(i, j, t_ij(t))` between distinct site-orbitals, each
    /// pair listed once; the matrix is symmetric (`t_ji = t_ij`) and real.
    hopping: Vec<(usize, usize, Coupling)>,

    /// The key vectors `D_ij` of the hoppings, in file order; zero unless
    /// `with_bond_vectors` sets them (the Peierls phase).
    bond_vectors: Vec<Vec<f64>>,

    /// The Peierls pulse of the cluster, if any (`with_field`).
    pulse: Option<Pulse>,

    /// On-site interactions `U_i(t)`, per site-orbital.
    u: Vec<Coupling>,

    /// Non-local density-density bonds `(i, j, V_ij(t))`, `i < j`.
    v: Vec<(usize, usize, Coupling)>,

    /// The Kanamori spin-flip couplings `J_i(t)`, per site-orbital (the
    /// pair hopping takes them too while `J'` equals `J`); zero unless
    /// `with_kanamori` sets them.
    j: Vec<Coupling>,

    /// The Kanamori inter-orbital couplings `U'_i(t)`, per site-orbital;
    /// zero unless `with_kanamori` sets them.
    up: Vec<Coupling>,

    /// The Kanamori `U'` of listed pairs of orbitals of a site, `(a, b)`
    /// with `a < b`: constant in time, taken instead of the average of
    /// the two orbitals (`with_kanamori_pairs`).
    up_pair: Vec<(usize, usize, f64)>,

    /// The Kanamori `J` of listed pairs of orbitals of a site.
    j_pair: Vec<(usize, usize, f64)>,

    /// The Kanamori pair-hopping couplings `J'_i(t)`, per site-orbital:
    /// equal to `j` by default (`with_kanamori`), apart from it with
    /// `with_pair_hopping`.
    jp: Vec<Coupling>,

    /// The Kanamori `J'` of listed pairs of orbitals of a site; a pair
    /// listed in `j_pair` alone takes that `J` as its `J'`.
    jp_pair: Vec<(usize, usize, f64)>,

    /// The Zeeman field `h_i(t)`, per site-orbital: spin 0 takes `- h_i`
    /// and spin 1 `+ h_i` on the diagonal; zero unless `with_zeeman` sets
    /// it.
    zeeman: Vec<Coupling>,

    /// The chemical potential `mu(t)`; `v0` is the `mu0` of the solvers.
    mu: Coupling,
}

impl Cluster {
    /// Assembles a cluster; `eps` and `u` have one entry per
    /// site-orbital, every hopping and bond joins two distinct
    /// site-orbitals in range.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n_sites: usize,
        n_orb: usize,
        eps: Vec<Coupling>,
        hopping: Vec<(usize, usize, Coupling)>,
        u: Vec<Coupling>,
        v: Vec<(usize, usize, Coupling)>,
        mu: Coupling,
    ) -> Result<Cluster, ClusterError> {
        assert!(n_sites >= 1, "Cluster: at least one site, got {n_sites}");
        assert!(n_orb >= 1, "Cluster: at least one orbital, got {n_orb}");
        check_spin_orbital_count(SPIN * n_sites * n_orb)?;
        let n = n_sites * n_orb;
        for (name, len) in [("eps", eps.len()), ("u", u.len())] {
            if len != n {
                return Err(ClusterError::LengthMismatch { name, len, n });
            }
        }
        for (i, j, _) in hopping.iter().chain(v.iter()) {
            if *i >= n || *j >= n {
                return Err(ClusterError::BondOutOfRange { i: (*i).max(*j) });
            }
            if i == j {
                return Err(ClusterError::DegenerateBond { i: *i });
            }
        }
        let bonds = hopping.len();
        Ok(Cluster {
            n_sites,
            n_orb,
            eps,
            hopping,
            bond_vectors: vec![vec![0.0]; bonds],
            pulse: None,
            u,
            v,
            j: vec![Coupling::constant(0.0); n],
            up: vec![Coupling::constant(0.0); n],
            up_pair: Vec::new(),
            j_pair: Vec::new(),
            jp: vec![Coupling::constant(0.0); n],
            jp_pair: Vec::new(),
            zeeman: vec![Coupling::constant(0.0); n],
            mu,
        })
    }

    /// Number of sites.
    pub fn n_sites(&self) -> usize {
        self.n_sites
    }

    /// Orbitals per site.
    pub fn n_orb(&self) -> usize {
        self.n_orb
    }

    /// Number of site-orbitals.
    pub fn n_site_orbitals(&self) -> usize {
        self.n_sites * self.n_orb
    }

    /// Number of spin-orbitals, the size of the dense block.
    pub fn n_spin_orbitals(&self) -> usize {
        SPIN * self.n_site_orbitals()
    }

    /// The spin-orbital index of `(site, orb, spin)`; the indices are
    /// checked and out of range panics (library API).
    pub fn index(&self, site: usize, orb: usize, spin: usize) -> usize {
        assert!(site < self.n_sites, "Cluster: site {site} out of range");
        assert!(orb < self.n_orb, "Cluster: orbital {orb} out of range");
        assert!(spin < SPIN, "Cluster: spin is 0 or 1, got {spin}");
        cluster_index(site, orb, self.n_orb, spin)
    }

    /// The chemical potential `mu(t)`.
    pub fn mu(&self, t: f64) -> f64 {
        self.mu.value(t)
    }

    /// Whether the cluster has a non-local `V_ij` bond.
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

    /// The Kanamori inter-orbital coupling `U'_i(t)` of the site-orbital `i`.
    pub fn up_at(&self, i: usize, t: f64) -> f64 {
        self.up[i].value(t)
    }

    /// The Kanamori spin-flip coupling `J_i(t)` of the site-orbital `i`.
    pub fn j_at(&self, i: usize, t: f64) -> f64 {
        self.j[i].value(t)
    }

    /// The Kanamori inter-orbital coupling `U'_i` of the initial state
    /// (`t <= 0`).
    pub fn up_initial(&self, i: usize) -> f64 {
        self.up[i].initial()
    }

    /// The Kanamori coupling `J_i` of the initial state (`t <= 0`).
    pub fn j_initial(&self, i: usize) -> f64 {
        self.j[i].initial()
    }

    /// The Kanamori pair-hopping coupling `J'_i(t)` of the site-orbital
    /// `i`.
    pub fn jp_at(&self, i: usize, t: f64) -> f64 {
        self.jp[i].value(t)
    }

    /// The Kanamori pair-hopping coupling `J'_i` of the initial state
    /// (`t <= 0`).
    pub fn jp_initial(&self, i: usize) -> f64 {
        self.jp[i].initial()
    }

    /// The Zeeman field `h_i(t)` of the site-orbital `i`.
    pub fn zeeman_at(&self, i: usize, t: f64) -> f64 {
        self.zeeman[i].value(t)
    }

    /// The Zeeman field `h_i` of the initial state (`t <= 0`).
    pub fn zeeman_initial(&self, i: usize) -> f64 {
        self.zeeman[i].initial()
    }

    /// The cluster with the Zeeman field `h_i(t)`, one entry per
    /// site-orbital (`docs/theory/hf.md`, section 1): spin 0 takes
    /// `- h_i (t)` and spin 1 `+ h_i (t)` on the diagonal, so a positive
    /// field polarizes spin 0; the field is part of the one-particle
    /// Hamiltonian, the solver's and the physical one alike.
    pub fn with_zeeman(mut self, zeeman: Vec<Coupling>) -> Result<Cluster, ClusterError> {
        let n = self.n_site_orbitals();
        if zeeman.len() != n {
            return Err(ClusterError::LengthMismatch {
                name: "zeeman",
                len: zeeman.len(),
                n,
            });
        }
        self.zeeman = zeeman;
        Ok(self)
    }

    /// The cluster with the Kanamori couplings `j` and `up`, one entry
    /// per site-orbital (`docs/theory/kanamori.md`, section 1), the pair
    /// hopping `J'` equal to `J` (`with_pair_hopping` sets it apart); a
    /// density-density cluster carries both lists at zero.
    pub fn with_kanamori(
        mut self,
        j: Vec<Coupling>,
        up: Vec<Coupling>,
    ) -> Result<Cluster, ClusterError> {
        let n = self.n_site_orbitals();
        for (name, len) in [("j", j.len()), ("up", up.len())] {
            if len != n {
                return Err(ClusterError::LengthMismatch { name, len, n });
            }
        }
        self.jp = j.clone();
        self.j = j;
        self.up = up;
        Ok(self)
    }

    /// The cluster with the pair-hopping coupling `J'` apart from the
    /// spin-flip `J` (`docs/theory/kanamori.md`, section 1): `jp` holds
    /// one entry per site-orbital and `jp_pair` the listed pairs
    /// `(a, b, J')` with the rule of `with_kanamori_pairs`; a pair listed
    /// in `j_pair` alone takes that `J` as its `J'`. Call it after
    /// `with_kanamori`, which sets `J'` equal to `J`.
    pub fn with_pair_hopping(
        mut self,
        jp: Vec<Coupling>,
        jp_pair: Vec<(usize, usize, f64)>,
    ) -> Result<Cluster, ClusterError> {
        let (n, orb) = (self.n_site_orbitals(), self.n_orb);
        if jp.len() != n {
            return Err(ClusterError::LengthMismatch {
                name: "jp",
                len: jp.len(),
                n,
            });
        }
        for (k, &(a, b, _)) in jp_pair.iter().enumerate() {
            let twice = jp_pair[..k].iter().any(|(x, y, _)| (*x, *y) == (a, b));
            if a >= b || b >= n || a / orb != b / orb || twice {
                return Err(ClusterError::Pair {
                    name: "jp_pair",
                    a,
                    b,
                    twice,
                });
            }
        }
        self.jp = jp;
        self.jp_pair = jp_pair;
        Ok(self)
    }

    /// The cluster with the Kanamori couplings of listed pairs of orbitals
    /// of a site (`docs/theory/kanamori.md`, section 1): `up` and `j`
    /// hold `(a, b, U')` and `(a, b, J)` with `a < b` two site-orbitals
    /// of one site, each pair once. A listed pair takes its values instead
    /// of the averages of the two orbitals, at every time: the pair
    /// couplings are not driven.
    pub fn with_kanamori_pairs(
        mut self,
        up: Vec<(usize, usize, f64)>,
        j: Vec<(usize, usize, f64)>,
    ) -> Result<Cluster, ClusterError> {
        let (n, orb) = (self.n_site_orbitals(), self.n_orb);
        for (name, list) in [("up_pair", &up), ("j_pair", &j)] {
            for (k, &(a, b, _)) in list.iter().enumerate() {
                if a >= b || b >= n || a / orb != b / orb {
                    return Err(ClusterError::Pair {
                        name,
                        a,
                        b,
                        twice: false,
                    });
                }
                if list[..k].iter().any(|&(x, y, _)| (x, y) == (a, b)) {
                    return Err(ClusterError::Pair {
                        name,
                        a,
                        b,
                        twice: true,
                    });
                }
            }
        }
        self.up_pair = up;
        self.j_pair = j;
        Ok(self)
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
    /// listed `J'`, else the listed `J` of the pair; `None` when the pair
    /// takes the averages of the two orbitals.
    pub fn jp_pair(&self, a: usize, b: usize) -> Option<f64> {
        pair_value(&self.jp_pair, a, b).or_else(|| pair_value(&self.j_pair, a, b))
    }

    /// The cluster with the key vectors `D_ij` of the hoppings, one per
    /// hopping in file order: the vector from the site `i` to the site `j`
    /// of the entry `(i, j)` (the `r` of a hopping of the lattice); the
    /// Peierls phase uses the first Cartesian component alone.
    pub fn with_bond_vectors(mut self, vectors: Vec<Vec<f64>>) -> Result<Cluster, ClusterError> {
        let n = self.hopping.len();
        if vectors.len() != n {
            return Err(ClusterError::LengthMismatch {
                name: "bond vectors",
                len: vectors.len(),
                n,
            });
        }
        self.bond_vectors = vectors;
        // the direction of a field taken before the key vectors is settled
        // now, for the length of the first key vector
        if let Some(pulse) = &mut self.pulse
            && let Some(dim) = key_dimension(&self.bond_vectors)
        {
            pulse.settle_axis(dim);
        }
        Ok(self)
    }

    /// The cluster with the light field `pulse` (`docs/theory/lattice.md`,
    /// section 8): under the vector potential `A(t) = - int E dt` the
    /// element `<i| H |j>` of a hopping whose key vector `D_ij`
    /// (`with_bond_vectors`) points from `i` to `j` carries the phase
    /// `exp(-i A (t) axis . D_ij)`, and `<j| H |i>` the conjugate; `axis`
    /// is the direction of the field, the first Cartesian axis unless the
    /// field names one, settled for the length of the key vectors.
    pub fn with_field(mut self, mut pulse: Pulse) -> Cluster {
        if let Some(dim) = key_dimension(&self.bond_vectors) {
            pulse.settle_axis(dim);
        }
        self.pulse = Some(pulse);
        self
    }

    /// Whether the cluster carries a Peierls pulse.
    pub fn has_field(&self) -> bool {
        self.pulse.is_some()
    }

    /// The key vector `D_ij` of the `k`-th hopping.
    pub fn bond_vector(&self, k: usize) -> &[f64] {
        &self.bond_vectors[k]
    }

    /// The factor matrix `E_x` of the current along the Cartesian axis
    /// `axis`: the current matrix of the cluster is `E_x` times the
    /// block of the one-particle Hamiltonian element by element,
    /// `J_x = - d h / d A_x` for a vector potential `A_x e_x` added to
    /// the Peierls phase (`docs/theory/optical.md`, section 10). The
    /// hopping whose key vector `D_ij` points from `i` to `j` puts
    /// `i D_ij,x` at `(i sigma) (j sigma)` and `- i D_ij,x` at
    /// `(j sigma) (i sigma)`, on both spins, by the rule of the
    /// Hamiltonian: a pair listed twice keeps its last hopping. A
    /// hopping without a key vector, or whose key vector has no
    /// component `x`, carries no current; an on-site term carries none.
    pub fn current_factor(&self, axis: usize) -> DenseMat {
        let d = self.n_spin_orbitals();
        let mut e = DenseMat::zeros(d);
        for ((i, j, _), key) in self.hopping.iter().zip(&self.bond_vectors) {
            let x = key.get(axis).copied().unwrap_or(0.0);
            for s in 0..SPIN {
                e.set(i * SPIN + s, j * SPIN + s, Complex::new(0.0, x));
                e.set(j * SPIN + s, i * SPIN + s, Complex::new(0.0, -x));
            }
        }
        e
    }

    /// The factor matrix `D_x^2` of the curvature along the Cartesian
    /// axis `axis`: the second derivative of the Hamiltonian with
    /// respect to `A_x` is `- D_x^2` times its block element by
    /// element; the rule of [`Self::current_factor`].
    pub fn curvature_factor(&self, axis: usize) -> DenseMat {
        let d = self.n_spin_orbitals();
        let mut f = DenseMat::zeros(d);
        for ((i, j, _), key) in self.hopping.iter().zip(&self.bond_vectors) {
            let x = key.get(axis).copied().unwrap_or(0.0);
            for s in 0..SPIN {
                f.set(i * SPIN + s, j * SPIN + s, Complex::new(x * x, 0.0));
                f.set(j * SPIN + s, i * SPIN + s, Complex::new(x * x, 0.0));
            }
        }
        f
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

    /// Whether the cluster carries a Kanamori coupling: at least two
    /// orbitals per site and a non-zero `U'_i`, `J_i` or `J'_i` at some
    /// time, or a listed pair of orbitals (`with_kanamori_pairs`,
    /// `with_pair_hopping`). The approximations defined for a
    /// density-density vertex reject such a cluster; with one orbital per
    /// site the lists are inert.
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

    /// The `V_ij` bonds `(i, j, V_ij(t))`, `i < j`, in file order.
    pub fn v_bonds(&self) -> &[(usize, usize, Coupling)] {
        &self.v
    }

    /// The instantaneous interaction when it is a uniform, nonzero
    /// Hubbard `U` without any `V_ij` bond or Kanamori coupling:
    /// `Some(U(t))`, otherwise `None`. The total double occupancy of a
    /// correlated trajectory is available from the interaction energy in
    /// the first case only (`docs/theory/born2.md`, section 4).
    pub fn uniform_hubbard_u(&self, t: f64) -> Option<f64> {
        let u0 = self.u.first()?.value(t);
        let uniform = self.u.iter().all(|c| c.value(t) == u0);
        (uniform && u0 != 0.0 && !self.has_v() && !self.has_kanamori()).then_some(u0)
    }

    /// The instantaneous on-site interaction when it is a uniform,
    /// non-zero Hubbard `U`, with or without `V_ij` bonds: `Some(U(t))`,
    /// `None` otherwise (a Kanamori coupling included). It is the
    /// interaction the rows of the total double occupancy need from a run
    /// that resolves the interaction energy by channel
    /// (`docs/theory/channels.md`, section 4).
    pub fn uniform_u(&self, t: f64) -> Option<f64> {
        let u0 = self.u.first()?.value(t);
        let uniform = self.u.iter().all(|c| c.value(t) == u0);
        (uniform && u0 != 0.0 && !self.has_kanamori()).then_some(u0)
    }

    /// The interaction matrix `W_ij(t)` on the site-orbitals: `U_i(t)` on
    /// the diagonal and `V_ij(t)` off it (`docs/theory/hf.md`, section 1).
    pub fn interaction(&self, t: f64) -> DenseMat {
        self.interaction_with(|c| c.value(t))
    }

    /// The interaction matrix of the initial state (`t <= 0`), every
    /// coupling at its initial value; the Matsubara slot is built from it,
    /// also when a drive starts at `t = 0`.
    pub fn interaction_initial(&self) -> DenseMat {
        self.interaction_with(Coupling::initial)
    }

    /// The interaction matrix of the on-site couplings alone, `U_i(t)` on
    /// the diagonal and no bond (`docs/theory/channels.md`, section 3).
    pub fn onsite_interaction(&self, t: f64) -> DenseMat {
        self.onsite_with(|c| c.value(t))
    }

    /// The on-site interaction matrix of the initial state (`t <= 0`).
    pub fn onsite_interaction_initial(&self) -> DenseMat {
        self.onsite_with(Coupling::initial)
    }

    /// The interaction matrix of the on-site couplings alone from the
    /// values `at` takes of them.
    fn onsite_with(&self, at: impl Fn(&Coupling) -> f64) -> DenseMat {
        let mut w = DenseMat::zeros(self.n_site_orbitals());
        for (i, u) in self.u.iter().enumerate() {
            w.set(i, i, Complex::new(at(u), 0.0));
        }
        w
    }

    /// The interaction matrix from the values `at` takes of the couplings.
    fn interaction_with(&self, at: impl Fn(&Coupling) -> f64) -> DenseMat {
        let n = self.n_site_orbitals();
        let mut w = DenseMat::zeros(n);
        for (i, u) in self.u.iter().enumerate() {
            w.set(i, i, Complex::new(at(u), 0.0));
        }
        for (i, j, v) in &self.v {
            let x = Complex::new(at(v), 0.0);
            w.set(*i, *j, x);
            w.set(*j, *i, x);
        }
        w
    }

    /// The physical one-particle Hamiltonian `h(t)` on the time grid of
    /// `contour` without any field: the spin-independent `eps_i(t)` and
    /// `t_ij(t)` on each spin channel. The Matsubara slot is the initial
    /// Hamiltonian, every coupling at its initial value (`t <= 0`); the
    /// real-time step `0` is `t = 0`, where a step drive at `0` has
    /// already acted. A cluster with a Peierls pulse is refused: take
    /// `one_particle_in_field`.
    pub fn one_particle(&self, contour: &Contour) -> TimeFunction {
        self.require_no_field("one_particle");
        self.one_particle_in_field(contour, &[])
    }

    /// The physical one-particle Hamiltonian `h(t)` of `one_particle` with
    /// the Peierls phase of the vector potential `a_field` on the KB steps
    /// (`vector_potential`; empty for none); the Matsubara slot carries no
    /// phase. This is the Hamiltonian of the kinetic-energy observable
    /// and of the bond currents.
    pub fn one_particle_in_field(&self, contour: &Contour, a_field: &[f64]) -> TimeFunction {
        self.one_particle_in(contour, a_field, None)
    }

    /// [`Self::one_particle_in_field`] with the probe `probe`: its vector
    /// potential adds the Peierls phase along its Cartesian axis
    /// (`docs/theory/optical.md`, section 12.3); `None` is the phase of
    /// the field alone.
    pub fn one_particle_in(
        &self,
        contour: &Contour,
        a_field: &[f64],
        probe: Option<&Probe>,
    ) -> TimeFunction {
        self.require_field_steps(contour, a_field);
        self.require_probe_steps("one_particle_in", contour, probe);
        let d = self.n_spin_orbitals();
        let mut h = TimeFunction::zeros(contour.nt as usize, d, d);
        let dt = contour.tmax() / contour.nt as f64;
        for tstp in 0..=contour.nt {
            let potential = potential_at(a_field, tstp, probe);
            self.fill_block_in(h.block_mut(tstp), 0.0, potential, |c| {
                c.value(tstp as f64 * dt)
            });
        }
        self.fill_block_initial(h.block_mut(MATSUBARA));
        h
    }

    /// The one-particle Hamiltonian as the solvers receive it:
    /// `one_particle` shifted by `-(mu(t) - mu0)` on the diagonal. The
    /// Matsubara slot carries no shift; `mu0` must be the initial value of
    /// `mu(t)`. A cluster with a Peierls pulse is refused: take
    /// `hamiltonian_in_field`.
    pub fn hamiltonian(&self, contour: &Contour, mu0: f64) -> TimeFunction {
        self.require_no_field("hamiltonian");
        self.hamiltonian_in_field(contour, mu0, &[])
    }

    /// The one-particle Hamiltonian as the solvers receive it:
    /// `one_particle_in_field` shifted by `-(mu(t) - mu0)` on the
    /// diagonal.
    pub fn hamiltonian_in_field(
        &self,
        contour: &Contour,
        mu0: f64,
        a_field: &[f64],
    ) -> TimeFunction {
        self.hamiltonian_in(contour, mu0, a_field, None)
    }

    /// [`Self::hamiltonian_in_field`] with the probe `probe`: the
    /// one-particle Hamiltonian as the solvers receive it under the
    /// Peierls phase of the field and of the probe
    /// (`docs/theory/optical.md`, section 12.3).
    pub fn hamiltonian_in(
        &self,
        contour: &Contour,
        mu0: f64,
        a_field: &[f64],
        probe: Option<&Probe>,
    ) -> TimeFunction {
        assert_eq!(
            self.mu.v0, mu0,
            "Cluster::hamiltonian_in: mu(t) must start at the solver mu {mu0}"
        );
        let mut h = self.one_particle_in(contour, a_field, probe);
        let d = self.n_spin_orbitals();
        let dt = contour.tmax() / contour.nt as f64;
        for tstp in 0..=contour.nt {
            let shift = self.mu.value(tstp as f64 * dt) - mu0;
            for a in 0..d {
                h.block_mut(tstp)[a * d + a] -= Complex::new(shift, 0.0);
            }
        }
        h
    }

    /// One block of the physical one-particle Hamiltonian at time `t`
    /// under the potential `potential`, without a shift: the block of
    /// [`Self::one_particle_in`] at the step `t / h`. The current matrix
    /// of a probe solve is the factor of [`Self::current_factor`] times
    /// this block element by element
    /// (`observables::optical::cluster_current`).
    pub fn block_in(&self, t: f64, potential: Potential) -> DenseMat {
        let d = self.n_spin_orbitals();
        let mut blk = vec![Complex::ZERO; d * d];
        self.fill_block_in(&mut blk, 0.0, potential, |c| c.value(t));
        DenseMat::from_slice(d, d, &blk)
    }

    /// Refuses a cluster with a Peierls pulse for the builder `name`.
    fn require_no_field(&self, name: &str) {
        assert!(
            self.pulse.is_none(),
            "Cluster::{name}: the cluster carries a Peierls pulse; take {name}_in_field with its vector potential"
        );
    }

    /// The vector potential needs the KB steps `0..=nt + 1`, or nothing.
    fn require_field_steps(&self, contour: &Contour, a_field: &[f64]) {
        assert!(
            a_field.is_empty() || a_field.len() as i64 >= contour.nt + 2,
            "Cluster::one_particle_in_field: a_field needs the KB steps 0..=nt + 1"
        );
    }

    /// The history of the probe needs the KB steps `0..=nt + 1`.
    fn require_probe_steps(&self, name: &str, contour: &Contour, probe: Option<&Probe>) {
        if let Some(probe) = probe {
            assert!(
                probe.values.len() as i64 >= contour.nt + 2,
                "Cluster::{name}: the probe needs the KB steps 0..=nt + 1"
            );
        }
    }

    /// One block of the initial Hamiltonian, every coupling at its initial
    /// value, no shift and no phase.
    fn fill_block_initial(&self, blk: &mut [Complex]) {
        self.fill_block_in(blk, 0.0, Potential::field(0.0), Coupling::initial)
    }

    /// One block from the values `at` takes of the couplings, with the
    /// diagonal shift `-shift` and the Peierls phase of the potential
    /// `potential` (`model::Probe`): the element `h_ij` of the hopping
    /// whose key vector `D_ij` points from `i` to `j` carries
    /// `exp(-i [ a (axis_f . D_ij) + b D_ij,x ])`, `h_ji` the conjugate;
    /// `a` is the vector potential along the direction `axis_f` of the
    /// field and `b` the probe along the Cartesian axis `x`
    /// (`docs/theory/optical.md`, section 12.3).
    fn fill_block_in(
        &self,
        blk: &mut [Complex],
        shift: f64,
        potential: Potential,
        at: impl Fn(&Coupling) -> f64,
    ) {
        let n = self.n_site_orbitals();
        let d = SPIN * n;
        let pos = |i: usize, j: usize, s: usize| (i * SPIN + s) * d + j * SPIN + s;
        blk.fill(Complex::ZERO);
        for i in 0..n {
            let e = at(&self.eps[i]) - shift;
            let h = at(&self.zeeman[i]);
            // spin 0 at `- h`, spin 1 at `+ h`
            for s in 0..SPIN {
                blk[pos(i, i, s)] = Complex::new(e + (2.0 * s as f64 - 1.0) * h, 0.0);
            }
        }
        for ((i, j, c), key) in self.hopping.iter().zip(&self.bond_vectors) {
            let x = Complex::new(at(c), 0.0);
            // the phase `- A (t) axis . D_ij` of h_ij: along the first
            // component of the key vector without a field, bit for bit
            let theta = match &self.pulse {
                Some(pulse) => {
                    let along = pulse
                        .axis
                        .iter()
                        .zip(key)
                        .filter(|(x, _)| **x != 0.0)
                        .map(|(x, d)| x * d)
                        .sum::<f64>();
                    -potential.a * along
                }
                None => -potential.a * key.first().copied().unwrap_or(0.0),
            };
            // the probe is a second direction of the phase; without one
            // the phase is the one of the model, bit for bit
            let theta = if potential.b != 0.0 {
                theta - potential.b * key.get(potential.axis).copied().unwrap_or(0.0)
            } else {
                theta
            };
            // the phase exp(-i A . D_ij) of h_ij, its conjugate on h_ji;
            // without a phase the block is the field-free one, bit for bit
            let (ij, ji) = if theta == 0.0 {
                (x, x)
            } else {
                let phase = Complex::new(theta.cos(), theta.sin());
                (x * phase, x * phase.conj())
            };
            for s in 0..SPIN {
                blk[pos(*i, *j, s)] = ij;
                blk[pos(*j, *i, s)] = ji;
            }
        }
    }
}

/// The value of the pair `(a, b)` of a list of listed pairs, `None`
/// when the pair is not listed.
pub(crate) fn pair_value(list: &[(usize, usize, f64)], a: usize, b: usize) -> Option<f64> {
    list.iter()
        .find(|(x, y, _)| (*x, *y) == (a, b))
        .map(|(_, _, value)| *value)
}

/// The number of Cartesian components of the key vectors of a cluster:
/// the length of the first one that is not empty (a hopping without a
/// key vector has the empty one), `None` without any.
fn key_dimension(vectors: &[Vec<f64>]) -> Option<usize> {
    vectors.iter().find(|v| !v.is_empty()).map(Vec::len)
}

/// Checks the number of spin-orbitals of a cluster: the parity layer
/// first (the count is even by construction, `2 * n_sites * n_orb`), then
/// the maximum of PLAN.md section 2.1.
pub fn check_spin_orbital_count(n: usize) -> Result<(), ClusterError> {
    if !n.is_multiple_of(2) {
        Err(ClusterError::OddSpinOrbitals { n })
    } else if n > MAX_SPIN_ORBITALS {
        Err(ClusterError::TooManySpinOrbitals {
            n,
            max: MAX_SPIN_ORBITALS,
        })
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::collections::BTreeSet;

    use crate::model::drive::{Drive, DriveShape};

    /// `n` sites with one orbital, no hopping, `U = 1`, `mu = 0`.
    fn build_chain(n: usize) -> Result<Cluster, ClusterError> {
        Cluster::new(
            n,
            1,
            vec![Coupling::constant(0.0); n],
            vec![],
            vec![Coupling::constant(1.0); n],
            vec![],
            Coupling::constant(0.0),
        )
    }

    /// The uniform Hubbard `U(t)` is reported for a uniform, nonzero
    /// on-site interaction without `V_ij` bonds only: a step drive to
    /// zero, a non-uniform `U` and a `V_ij` bond make it unavailable.
    #[test]
    fn uniform_hubbard_u_rule() {
        let chain = build_chain(2).unwrap();
        assert_eq!(chain.uniform_hubbard_u(0.3), Some(1.0));
        let quenched = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::driven(2.0, 0.0, Drive::step(0.0)); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert_eq!(quenched.uniform_hubbard_u(-1.0), Some(2.0));
        assert_eq!(quenched.uniform_hubbard_u(0.5), None);
        let uneven = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0), Coupling::constant(2.0)],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert_eq!(uneven.uniform_hubbard_u(0.0), None);
        let with_v = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![(0, 1, Coupling::constant(0.5))],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert_eq!(with_v.uniform_hubbard_u(0.0), None);
        let free = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert_eq!(free.uniform_hubbard_u(0.0), None);
    }

    /// Case I: the index is `(site * n_orb + orb) * 2 + spin`, a
    /// permutation of `0..2 n_sites n_orb`, with round trip.
    #[test]
    fn index_mapping() {
        let c = Cluster::new(
            3,
            2,
            vec![Coupling::constant(0.0); 6],
            vec![],
            vec![Coupling::constant(1.0); 6],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert_eq!(c.n_site_orbitals(), 6);
        assert_eq!(c.n_spin_orbitals(), 12);
        let mut seen = BTreeSet::new();
        for site in 0..3 {
            for orb in 0..2 {
                for spin in 0..2 {
                    let idx = c.index(site, orb, spin);
                    assert_eq!(idx, (site * 2 + orb) * 2 + spin);
                    assert_eq!(idx, cluster_index(site, orb, 2, spin));
                    assert_eq!((idx / 2) / 2, site);
                    assert_eq!((idx / 2) % 2, orb);
                    assert_eq!(idx % 2, spin);
                    seen.insert(idx);
                }
            }
        }
        assert_eq!(
            seen.into_iter().collect::<Vec<_>>(),
            (0..12).collect::<Vec<_>>()
        );
        assert_eq!(c.index(2, 1, 1), 11);
        assert_eq!(c.index(0, 0, 0), 0);
    }

    /// Case I: an index out of range panics.
    #[test]
    #[should_panic(expected = "site 3 out of range")]
    fn index_out_of_range_panics() {
        let c = build_chain(3).unwrap();
        c.index(3, 0, 0);
    }

    /// Case F: 24 spin-orbitals are accepted and 26 rejected; the parity
    /// layer rejects 25 on its own, through the constructor as well.
    #[test]
    fn size_boundary() {
        assert_eq!(check_spin_orbital_count(24), Ok(()));
        assert_eq!(check_spin_orbital_count(2), Ok(()));
        assert_eq!(
            check_spin_orbital_count(26),
            Err(ClusterError::TooManySpinOrbitals { n: 26, max: 24 })
        );
        assert_eq!(
            check_spin_orbital_count(25),
            Err(ClusterError::OddSpinOrbitals { n: 25 })
        );
        assert!(build_chain(12).is_ok());
        assert_eq!(
            build_chain(13),
            Err(ClusterError::TooManySpinOrbitals { n: 26, max: 24 })
        );
    }

    /// Case F: wrong list lengths and bad bonds are reported, and the
    /// messages name the counts.
    #[test]
    fn definition_errors() {
        let bad_len = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0)],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.0),
        );
        assert_eq!(
            bad_len,
            Err(ClusterError::LengthMismatch {
                name: "eps",
                len: 1,
                n: 2
            })
        );
        let degenerate = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 0, Coupling::constant(1.0))],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.0),
        );
        assert_eq!(degenerate, Err(ClusterError::DegenerateBond { i: 0 }));
        let out_of_range = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![(1, 2, Coupling::constant(0.5))],
            Coupling::constant(0.0),
        );
        assert_eq!(out_of_range, Err(ClusterError::BondOutOfRange { i: 2 }));
        assert_eq!(
            ClusterError::TooManySpinOrbitals { n: 26, max: 24 }.to_string(),
            "the number of spin-orbitals 26 exceeds the maximum 24"
        );
        assert_eq!(
            ClusterError::OddSpinOrbitals { n: 25 }.to_string(),
            "the number of spin-orbitals 25 is odd"
        );
    }

    /// `W(t)` carries `U_i(t)` on the diagonal and the symmetric `V_ij(t)`
    /// off it.
    #[test]
    fn interaction_matrix() {
        let c = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![
                Coupling::driven(0.0, 2.0, Drive::step(0.0)),
                Coupling::constant(0.5),
            ],
            vec![(
                0,
                1,
                Coupling::driven(0.0, 0.5, Drive::ramp(DriveShape::Linear, 0.0, 0.5)),
            )],
            Coupling::constant(0.0),
        )
        .unwrap();
        let w0 = c.interaction(-1.0);
        assert_eq!((w0.nrows(), w0.ncols()), (2, 2));
        assert_eq!(w0.get(0, 0), Complex::new(0.0, 0.0));
        assert_eq!(w0.get(1, 1), Complex::new(0.5, 0.0));
        assert_eq!(w0.get(0, 1), Complex::ZERO);
        let w1 = c.interaction(0.25);
        assert_eq!(w1.get(0, 0), Complex::new(2.0, 0.0));
        assert_eq!(w1.get(0, 1), Complex::new(0.25, 0.0));
        assert_eq!(w1.get(1, 0), w1.get(0, 1));
        assert_eq!(c.interaction(1.0).get(0, 1), Complex::new(0.5, 0.0));
    }

    /// The Matsubara slot holds the initial state: a coupling with a step
    /// at `t = 0` is at `v0` there and at `v1` from the real-time step `0`
    /// on, in `h` and in `W` alike.
    #[test]
    fn matsubara_slot_takes_the_initial_couplings() {
        let c = Cluster::new(
            2,
            1,
            vec![
                Coupling::driven(0.0, -0.3, Drive::step(0.0)),
                Coupling::constant(0.0),
            ],
            vec![(0, 1, Coupling::driven(1.0, 0.5, Drive::step(0.0)))],
            vec![
                Coupling::driven(0.0, 2.0, Drive::step(0.0)),
                Coupling::constant(0.5),
            ],
            vec![(0, 1, Coupling::driven(0.0, 0.5, Drive::step(0.0)))],
            Coupling::constant(0.1),
        )
        .unwrap();
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let h = c.hamiltonian(&contour, 0.1);
        let at = |blk: &[Complex], i: usize, j: usize| blk[i * 4 + j];
        for s in 0..2 {
            let b = h.block(MATSUBARA);
            assert_eq!(at(b, s, s), Complex::ZERO);
            assert_eq!(at(b, s, 2 + s), Complex::new(1.0, 0.0));
            for tstp in 0..=2 {
                let b = h.block(tstp);
                assert_eq!(at(b, s, s), Complex::new(-0.3, 0.0));
                assert_eq!(at(b, s, 2 + s), Complex::new(0.5, 0.0));
            }
        }
        let w_init = c.interaction_initial();
        assert_eq!(w_init.get(0, 0), Complex::ZERO);
        assert_eq!(w_init.get(0, 1), Complex::ZERO);
        assert_eq!(w_init.get(1, 1), Complex::new(0.5, 0.0));
        assert_eq!(c.interaction(0.0).get(0, 0), Complex::new(2.0, 0.0));
    }

    /// Case E (model layer): `h(t)` carries the hoppings on each spin
    /// channel, the on-site energies, the diagonal `-(mu(t) - mu0)` shift
    /// after the drive starts, and the unshifted initial Hamiltonian in
    /// the Matsubara slot; `one_particle` carries no shift at all.
    #[test]
    fn hamiltonian_carries_the_mu_shift() {
        let c = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::driven(0.1, 0.4, Drive::step(0.0)),
        )
        .unwrap();
        let contour = Contour::new(4, 8, 4, 4, 0.4, 5.0);
        let h = c.hamiltonian(&contour, 0.1);
        assert_eq!((h.size1, h.size2, h.nt), (4, 4, 4));
        let at = |blk: &[Complex], i: usize, j: usize| blk[i * 4 + j];
        for s in 0..2 {
            let b = h.block(MATSUBARA);
            assert_eq!(at(b, s, s), Complex::new(0.0, 0.0));
            assert_eq!(at(b, s, 2 + s), Complex::new(1.0, 0.0));
            assert_eq!(at(b, 2 + s, s), Complex::new(1.0, 0.0));
            for tstp in 0..=4 {
                let b = h.block(tstp);
                assert!((at(b, s, s) - Complex::new(-0.3, 0.0)).abs() < 1e-15);
                assert!((at(b, 2 + s, 2 + s) - Complex::new(-0.3, 0.0)).abs() < 1e-15);
                assert_eq!(at(b, s, 2 + s), Complex::new(1.0, 0.0));
            }
        }
        assert_eq!(at(h.block(0), 0, 1), Complex::ZERO);
        let h_phys = c.one_particle(&contour);
        for tstp in 0..=4 {
            let b = h_phys.block(tstp);
            assert_eq!(at(b, 0, 0), Complex::new(0.0, 0.0));
            assert_eq!(at(b, 3, 3), Complex::new(0.0, 0.0));
        }
    }

    /// The Zeeman field splits the two spins of every site-orbital: spin
    /// 0 at `- h_i (t)`, spin 1 at `+ h_i (t)`, in `hamiltonian` and in
    /// `one_particle`; the length of the list is checked.
    #[test]
    fn the_zeeman_field_splits_the_spins() {
        let base = build_chain(1).unwrap();
        assert_eq!(
            base.clone().with_zeeman(vec![]).unwrap_err(),
            ClusterError::LengthMismatch {
                name: "zeeman",
                len: 0,
                n: 1
            }
        );
        let c = base
            .with_zeeman(vec![Coupling::driven(0.2, 0.5, Drive::step(0.0))])
            .unwrap();
        assert_eq!(c.zeeman_initial(0), 0.2);
        assert_eq!(c.zeeman_at(0, 0.5), 0.5);
        let contour = Contour::new(4, 8, 4, 4, 0.4, 5.0);
        // one site-orbital: the block holds its two spin-orbitals
        let at = |blk: &[Complex], i: usize, j: usize| blk[i * 2 + j];
        for h in [c.hamiltonian(&contour, 0.0), c.one_particle(&contour)] {
            // the Matsubara slot: the initial field
            assert_eq!(at(h.block(MATSUBARA), 0, 0), Complex::new(-0.2, 0.0));
            assert_eq!(at(h.block(MATSUBARA), 1, 1), Complex::new(0.2, 0.0));
            for tstp in 0..=4 {
                let b = h.block(tstp);
                assert_eq!(at(b, 0, 0), Complex::new(-0.5, 0.0));
                assert_eq!(at(b, 1, 1), Complex::new(0.5, 0.0));
            }
        }
    }

    /// `hamiltonian` refuses a `mu(t)` that does not start at `mu0`.
    #[test]
    #[should_panic(expected = "must start at the solver mu")]
    fn hamiltonian_requires_the_solver_mu() {
        let c = build_chain(1).unwrap();
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let _ = c.hamiltonian(&contour, 0.7);
    }

    /// The Kanamori lists are zero by default, set by `with_kanamori` with
    /// the length check, and `has_kanamori` sees a non-zero `U'` or `J`
    /// only with several orbitals per site; the lists do not enter the
    /// interaction matrix.
    #[test]
    fn kanamori_lists() {
        let hubbard = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert!(!hubbard.has_kanamori());
        let two_orbitals = Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap();
        assert!(!two_orbitals.has_kanamori());
        assert_eq!(two_orbitals.up_at(1, 0.0), 0.0);
        assert_eq!(two_orbitals.j_at(0, 0.0), 0.0);
        let bad = two_orbitals
            .clone()
            .with_kanamori(vec![Coupling::constant(0.3)], vec![]);
        assert_eq!(
            bad,
            Err(ClusterError::LengthMismatch {
                name: "j",
                len: 1,
                n: 2
            })
        );
        let kanamori = two_orbitals
            .clone()
            .with_kanamori(
                vec![Coupling::constant(0.3); 2],
                vec![
                    Coupling::driven(0.0, 1.2, Drive::step(0.0)),
                    Coupling::constant(1.2),
                ],
            )
            .unwrap();
        assert!(kanamori.has_kanamori());
        assert_eq!(kanamori.j_at(1, -1.0), 0.3);
        assert_eq!(kanamori.up_at(0, -1.0), 0.0);
        assert_eq!(kanamori.up_at(0, 0.0), 1.2);
        assert_eq!(kanamori.interaction(0.0), two_orbitals.interaction(0.0));
        // with a Kanamori coupling the interaction energy is not U times
        // a double occupancy
        assert_eq!(two_orbitals.uniform_hubbard_u(0.0), Some(2.0));
        assert_eq!(kanamori.uniform_hubbard_u(0.0), None);
        // one orbital per site: the lists are inert
        let inert = hubbard
            .with_kanamori(
                vec![Coupling::constant(0.3); 2],
                vec![Coupling::constant(1.2); 2],
            )
            .unwrap();
        assert!(!inert.has_kanamori());
    }

    /// A dimer with one hopping of the key vector `1`.
    fn dimer_with_key() -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_bond_vectors(vec![vec![1.0]])
        .unwrap()
    }

    /// The Peierls phase of the cluster: the element `h_ij` of the hopping
    /// of the key vector `D = 1` carries `t e^{ - i A D }`, `h_ji` the
    /// conjugate, on both spins; the Matsubara slot and a field-free block
    /// carry no phase, bit for bit.
    #[test]
    fn peierls_phase_of_a_hopping() {
        let dimer = dimer_with_key();
        assert_eq!(dimer.bond_vector(0), &[1.0]);
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let at = |blk: &[Complex], i: usize, j: usize| blk[i * 4 + j];
        let a: Vec<f64> = (0..6).map(|n| 0.1 * n as f64).collect();
        let h = dimer.hamiltonian_in_field(&contour, 0.0, &a);
        for tstp in 0..=2 {
            let theta = -a[tstp as usize + 1];
            let phase = Complex::new(theta.cos(), theta.sin());
            for s in 0..2 {
                assert_eq!(at(h.block(tstp), s, 2 + s), phase);
                assert_eq!(at(h.block(tstp), 2 + s, s), phase.conj());
            }
        }
        for s in 0..2 {
            assert_eq!(at(h.block(MATSUBARA), 2 + s, s), Complex::new(1.0, 0.0));
        }
        let free = dimer.hamiltonian_in_field(&contour, 0.0, &[]);
        assert_eq!(at(free.block(1), 2, 0), Complex::new(1.0, 0.0));
        assert_eq!(at(free.block(1), 0, 2).im.to_bits(), 0);
    }

    /// The elementwise product of two square matrices.
    fn product(a: &DenseMat, b: &DenseMat) -> DenseMat {
        let mut out = DenseMat::zeros(a.nrows());
        for i in 0..a.nrows() {
            for j in 0..a.nrows() {
                out.set(i, j, a.get(i, j) * b.get(i, j));
            }
        }
        out
    }

    /// Case C7 (V11): the factors of the current and of the curvature
    /// along an axis: `E_x` and `- D_x^2` times the block of the
    /// Hamiltonian are the first and the second derivative of the block
    /// with respect to a vector potential along `x`: the central
    /// differences of the blocks along the first axis, the one the
    /// field-free builder shifts, and the entries along the second axis.
    #[test]
    fn current_factors_are_the_derivatives_of_the_hamiltonian() {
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
        .with_bond_vectors(vec![vec![0.5, 1.5]])
        .unwrap();
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        // the dense block of step 1 for the constant vector potential `a`
        let block = |a: f64| -> DenseMat {
            let h = cluster.one_particle_in_field(&contour, &[a; 4]);
            DenseMat::from_slice(4, 4, h.block(1))
        };
        let (h, da) = (block(0.0), 1e-5);
        let (plus, minus) = (block(da), block(-da));
        let e = cluster.current_factor(0);
        // the second derivative is - D_x^2 times the block
        let mut f = cluster.curvature_factor(0);
        f.scale(-1.0);
        let (current, curvature) = (product(&e, &h), product(&f, &h));
        for i in 0..4 {
            for j in 0..4 {
                let first = -(plus.get(i, j) - minus.get(i, j)) / (2.0 * da);
                let second = (plus.get(i, j) - 2.0 * h.get(i, j) + minus.get(i, j)) / (da * da);
                assert!((current.get(i, j) - first).abs() < 1e-9, "{i} {j}");
                assert!((curvature.get(i, j) - second).abs() < 1e-6, "{i} {j}");
            }
        }
        // the second axis: i D_y t on h_ij, - i D_y t on h_ji, and
        // - D_y^2 t on both
        let (e, mut f) = (cluster.current_factor(1), cluster.curvature_factor(1));
        f.scale(-1.0);
        let (current, curvature) = (product(&e, &h), product(&f, &h));
        assert!((current.get(0, 2) - Complex::new(0.0, -0.9)).abs() < 1e-15);
        assert!((current.get(3, 1) - Complex::new(0.0, 0.9)).abs() < 1e-15);
        assert!((current.get(0, 0)).abs() == 0.0);
        assert!((curvature.get(1, 3) - Complex::new(1.35, 0.0)).abs() < 1e-14);
        assert!((curvature.get(3, 1) - Complex::new(1.35, 0.0)).abs() < 1e-14);
    }

    /// Case C7 (V11): a pair listed twice keeps its last hopping in the
    /// Hamiltonian and in the factors alike; a cluster without key
    /// vectors has no current factor.
    #[test]
    fn the_factors_follow_the_last_hopping() {
        let c = Coupling::constant;
        let cluster = Cluster::new(
            2,
            1,
            vec![c(0.0); 2],
            vec![(0, 1, c(-0.6)), (0, 1, c(-0.2))],
            vec![c(0.0); 2],
            vec![],
            c(0.0),
        )
        .unwrap()
        .with_bond_vectors(vec![vec![0.5], vec![2.0]])
        .unwrap();
        let h = cluster.one_particle(&Contour::new(2, 8, 2, 2, 0.2, 5.0));
        assert_eq!(h.block(1)[2], Complex::new(-0.2, 0.0));
        let e = cluster.current_factor(0);
        assert_eq!(e.get(0, 2), Complex::new(0.0, 2.0));
        assert_eq!(e.get(3, 1), Complex::new(0.0, -2.0));
        assert_eq!(
            cluster.curvature_factor(0).get(3, 1),
            Complex::new(4.0, 0.0)
        );
        let bare = Cluster::new(
            2,
            1,
            vec![c(0.0); 2],
            vec![(0, 1, c(-0.6))],
            vec![c(0.0); 2],
            vec![],
            c(0.0),
        )
        .unwrap();
        for axis in [0, 1] {
            assert!(
                bare.current_factor(axis)
                    .raw()
                    .iter()
                    .all(|x| *x == Complex::ZERO)
            );
        }
    }

    /// The field and the vector potential: zero without a pulse, `E (t)`
    /// of the pulse on the real-time steps, `A = - int E dt` from zero and
    /// of the opposite sign to the field; one key vector per hopping is
    /// required.
    #[test]
    fn field_and_vector_potential() {
        let dimer = dimer_with_key();
        assert!(!dimer.has_field());
        assert_eq!(dimer.vector_potential(4, 4, 0.1), vec![0.0; 6]);
        assert_eq!(
            dimer.clone().with_bond_vectors(vec![]),
            Err(ClusterError::LengthMismatch {
                name: "bond vectors",
                len: 0,
                n: 1
            })
        );
        let pulse = Pulse::new(0.8, 2.0, 0.5, 0.3);
        let driven = dimer.with_field(pulse.clone());
        assert!(driven.has_field());
        let e = driven.electric_field(4, 0.1);
        assert_eq!(e[0], 0.0);
        assert_eq!(e[1], pulse.field(0.0));
        assert_eq!(e[3], pulse.field(0.2));
        assert_eq!(e[5], pulse.field(0.4));
        // the field is negative on the steps before the center: A = - int E
        // grows from zero
        assert!(pulse.field(0.2) < 0.0 && pulse.field(0.4) < 0.0);
        let a = driven.vector_potential(4, 4, 0.1);
        assert_eq!(a[0], 0.0);
        assert!(a[2..].iter().all(|x| *x > 0.0), "{a:?}");
        assert!(a.windows(2).all(|w| w[1] >= w[0]));
    }

    /// The field-free builders refuse a cluster with a Peierls pulse.
    #[test]
    #[should_panic(expected = "Cluster::hamiltonian: the cluster carries a Peierls pulse")]
    fn hamiltonian_refuses_a_pulse() {
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let driven = dimer_with_key().with_field(Pulse::new(0.8, 0.0, 0.5, 0.3));
        let _ = driven.hamiltonian(&contour, 0.0);
    }

    /// The field-free builders refuse a cluster with a Peierls pulse.
    #[test]
    #[should_panic(expected = "Cluster::one_particle: the cluster carries a Peierls pulse")]
    fn one_particle_refuses_a_pulse() {
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let driven = dimer_with_key().with_field(Pulse::new(0.8, 0.0, 0.5, 0.3));
        let _ = driven.one_particle(&contour);
    }

    /// Case V14 (the model): the probe of the conserving response is a
    /// second direction of the Peierls phase of a cluster. With the key
    /// vector `D = (1, 2)` the element `h_ij` carries
    /// `t exp(-i [ a D_x + b D_y ])`, `h_ji` the conjugate, on both spins;
    /// without a probe the blocks and the histories are those of the field
    /// alone, bit for bit, and with one the history carries it step by
    /// step.
    #[test]
    fn the_probe_is_a_second_direction_of_the_phase() {
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_bond_vectors(vec![vec![1.0, 2.0]])
        .unwrap();
        let (a, b) = (0.11, 0.23);
        let phase = |theta: f64| Complex::new(theta.cos(), theta.sin());
        let field = cluster.block_in(0.3, Potential::field(a));
        let probe = cluster.block_in(0.3, Potential { a, b, axis: 1 });
        let expected = phase(-(a * 1.0 + b * 2.0));
        for s in 0..2 {
            assert_eq!(field.get(s, 2 + s), phase(-a));
            assert_eq!(probe.get(s, 2 + s), expected);
            assert_eq!(probe.get(2 + s, s), expected.conj());
        }
        let none = cluster.block_in(0.3, Potential { a, b: 0.0, axis: 1 });
        for i in 0..4 {
            for j in 0..4 {
                assert_eq!(none.get(i, j), field.get(i, j));
            }
        }
        // the histories on the grid
        let contour = Contour::new(2, 8, 2, 2, 0.2, 5.0);
        let a_field: Vec<f64> = vec![0.0, 0.05, 0.1, 0.15];
        let history = Probe::step(1, 1, b, 2);
        let bare = cluster.hamiltonian_in_field(&contour, 0.0, &a_field);
        let alone = cluster.hamiltonian_in(&contour, 0.0, &a_field, None);
        let driven = cluster.hamiltonian_in(&contour, 0.0, &a_field, Some(&history));
        let free = cluster.one_particle_in(&contour, &[], Some(&history));
        for tstp in 0..=2 {
            assert_eq!(alone.block(tstp), bare.block(tstp));
            let expected = cluster.block_in(
                tstp as f64 * 0.1,
                potential_at(&a_field, tstp, Some(&history)),
            );
            assert_eq!(driven.block(tstp), expected.raw());
            let expected =
                cluster.block_in(tstp as f64 * 0.1, potential_at(&[], tstp, Some(&history)));
            assert_eq!(free.block(tstp), expected.raw());
        }
        assert_eq!(driven.block(MATSUBARA), bare.block(MATSUBARA));
    }

    /// V21 (a): `J'` equals `J` by default, `with_pair_hopping` sets it
    /// apart, a pair that lists its `J` alone lends it to `J'`, a cluster
    /// with `J'` alone carries a Kanamori coupling, and a listed pair
    /// that is not two site-orbitals `a < b` of one site is refused.
    #[test]
    fn pair_hopping_apart_from_the_spin_flip() {
        let zero = || Coupling::constant(0.0);
        let cluster = |j: f64| {
            Cluster::new(
                1,
                2,
                vec![zero(), zero()],
                vec![],
                vec![Coupling::constant(1.0); 2],
                vec![],
                zero(),
            )
            .unwrap()
            .with_kanamori(vec![Coupling::constant(j); 2], vec![zero(); 2])
            .unwrap()
        };
        let same = cluster(0.3);
        assert_eq!(same.jp_at(0, 0.5), same.j_at(0, 0.5));
        assert_eq!(same.jp_initial(1), same.j_initial(1));
        assert!(!cluster(0.0).has_kanamori());
        let apart = cluster(0.0)
            .with_pair_hopping(vec![Coupling::constant(0.1); 2], vec![])
            .unwrap();
        assert_eq!((apart.j_at(1, 0.5), apart.jp_at(1, 0.5)), (0.0, 0.1));
        assert!(apart.has_kanamori());
        let listed = cluster(0.0)
            .with_kanamori_pairs(vec![], vec![(0, 1, 0.2)])
            .unwrap()
            .with_pair_hopping(vec![Coupling::constant(0.1); 2], vec![])
            .unwrap();
        assert_eq!(listed.jp_pair(0, 1), Some(0.2));
        let listed = listed
            .with_pair_hopping(vec![Coupling::constant(0.1); 2], vec![(0, 1, 0.07)])
            .unwrap();
        assert_eq!(listed.jp_pair(0, 1), Some(0.07));
        assert!(
            cluster(0.0)
                .with_pair_hopping(vec![zero(); 2], vec![(1, 0, 0.1)])
                .is_err()
        );
        assert!(
            cluster(0.0)
                .with_pair_hopping(vec![zero()], vec![])
                .is_err()
        );
    }
}
