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

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, TimeFunction};

use kadanoffbaym::types::MATSUBARA;

use crate::model::Coupling;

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

    /// On-site interactions `U_i(t)`, per site-orbital.
    u: Vec<Coupling>,

    /// Non-local density-density bonds `(i, j, V_ij(t))`, `i < j`.
    v: Vec<(usize, usize, Coupling)>,

    /// The Kanamori spin-flip and pair-hopping couplings `J_i(t)`, per
    /// site-orbital; zero unless `with_kanamori` sets them.
    j: Vec<Coupling>,

    /// The Kanamori inter-orbital couplings `U'_i(t)`, per site-orbital;
    /// zero unless `with_kanamori` sets them.
    up: Vec<Coupling>,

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
        Ok(Cluster {
            n_sites,
            n_orb,
            eps,
            hopping,
            u,
            v,
            j: vec![Coupling::constant(0.0); n],
            up: vec![Coupling::constant(0.0); n],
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

    /// The Kanamori spin-flip and pair-hopping coupling `J_i(t)` of the
    /// site-orbital `i`.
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

    /// The cluster with the Kanamori couplings `j` and `up`, one entry
    /// per site-orbital (`docs/theory/kanamori.md`, section 1); a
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
        self.j = j;
        self.up = up;
        Ok(self)
    }

    /// Whether the cluster carries a Kanamori coupling: at least two
    /// orbitals per site and a non-zero `U'_i` or `J_i` at some time. The
    /// approximations defined for a density-density vertex reject such a
    /// cluster; with one orbital per site the two lists are inert.
    pub fn has_kanamori(&self) -> bool {
        self.n_orb > 1
            && self
                .j
                .iter()
                .chain(self.up.iter())
                .any(|c| c.v0 != 0.0 || c.v1 != 0.0)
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
    /// `contour`: the spin-independent `eps_i(t)` and `t_ij(t)` on each
    /// spin channel, without any chemical-potential shift. The Matsubara
    /// slot is the initial Hamiltonian, every coupling at its initial value
    /// (`t <= 0`); the real-time step `0` is `t = 0`, where a step drive at
    /// `0` has already acted. This is the Hamiltonian of the kinetic-energy
    /// observable.
    pub fn one_particle(&self, contour: &Contour) -> TimeFunction {
        let d = self.n_spin_orbitals();
        let mut h = TimeFunction::zeros(contour.nt as usize, d, d);
        let dt = contour.tmax() / contour.nt as f64;
        for tstp in 0..=contour.nt {
            self.fill_block(h.block_mut(tstp), tstp as f64 * dt, 0.0);
        }
        self.fill_block_initial(h.block_mut(MATSUBARA));
        h
    }

    /// The one-particle Hamiltonian as the solvers receive it:
    /// `one_particle` shifted by `-(mu(t) - mu0)` on the diagonal. The
    /// Matsubara slot carries no shift; `mu0` must be the initial value of
    /// `mu(t)`.
    pub fn hamiltonian(&self, contour: &Contour, mu0: f64) -> TimeFunction {
        assert_eq!(
            self.mu.v0, mu0,
            "Cluster::hamiltonian: mu(t) must start at the solver mu {mu0}"
        );
        let mut h = self.one_particle(contour);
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

    /// One block of `hamiltonian` at time `t` with the diagonal shift
    /// `-shift`.
    fn fill_block(&self, blk: &mut [Complex], t: f64, shift: f64) {
        self.fill_block_with(blk, shift, |c| c.value(t))
    }

    /// One block of the initial Hamiltonian, every coupling at its initial
    /// value and no shift.
    fn fill_block_initial(&self, blk: &mut [Complex]) {
        self.fill_block_with(blk, 0.0, Coupling::initial)
    }

    /// One block from the values `at` takes of the couplings, with the
    /// diagonal shift `-shift`.
    fn fill_block_with(&self, blk: &mut [Complex], shift: f64, at: impl Fn(&Coupling) -> f64) {
        let n = self.n_site_orbitals();
        let d = SPIN * n;
        let pos = |i: usize, j: usize, s: usize| (i * SPIN + s) * d + j * SPIN + s;
        blk.fill(Complex::ZERO);
        for i in 0..n {
            let e = Complex::new(at(&self.eps[i]) - shift, 0.0);
            for s in 0..SPIN {
                blk[pos(i, i, s)] = e;
            }
        }
        for (i, j, c) in &self.hopping {
            let x = Complex::new(at(c), 0.0);
            for s in 0..SPIN {
                blk[pos(*i, *j, s)] = x;
                blk[pos(*j, *i, s)] = x;
            }
        }
    }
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
}
