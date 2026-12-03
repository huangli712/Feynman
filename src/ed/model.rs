//
// Project : QuYuan (曲院)
// File    : src/ed/model.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the interface shared by the exact-diagonalization models
//

//!
//! The interface every exact-diagonalization model shares (`hubbard`,
//! `kanamori`, `holstein`): the particle-number sectors of its
//! spin-orbitals, the dimension of a sector and the grand-canonical
//! Hamiltonian `K` in every sector, the eigen-decomposition of a sector,
//! and the matrix elements of the annihilation operators between the
//! eigenstates of neighbouring sectors. A model with phonons (`holstein`)
//! extends every sector by the phonon Fock space: the dimension of a
//! sector is then larger than its number of occupation patterns, and the
//! annihilation operators act on the patterns alone.
//!

use crate::ed::basis::Sector;

/// The eigen-decomposition of one sector.
#[derive(Clone, Debug)]
pub(crate) struct SectorEig {
    /// The eigenvalues, ascending.
    pub(crate) values: Vec<f64>,

    /// The orthonormal eigenvectors, as columns (row major).
    pub(crate) vectors: Vec<f64>,

    /// The dimension of the sector.
    pub(crate) dim: usize,
}

/// A model on a finite set of spin-orbitals.
pub trait SectorModel {
    /// The number of spin-orbitals.
    fn n_spin_orbitals(&self) -> usize;

    /// The sectors `0..=n`, `n` the number of spin-orbitals.
    fn sectors(&self) -> Vec<Sector>;

    /// The dimension of the sector `particles`: its number of occupation
    /// patterns, unless the model adds degrees of freedom to a sector.
    fn sector_dim(&self, particles: usize) -> usize {
        self.sectors()[particles].len()
    }

    /// `K` in the sector `sector` (row major).
    fn sector_matrix(&self, sector: &Sector) -> Vec<f64>;

    /// The raw matrix `< m | c_a | n >` between the bases of the sectors
    /// `particles` (rows) and `particles + 1` (columns), the
    /// Jordan-Wigner signs on the occupation patterns; the degrees of
    /// freedom a model adds to a sector are spectators.
    fn annihilation_matrix(&self, particles: usize, a: usize) -> Vec<f64> {
        let sectors = self.sectors();
        let (lower, upper) = (&sectors[particles], &sectors[particles + 1]);
        let (n, m) = (self.sector_dim(particles), self.sector_dim(particles + 1));
        assert_eq!(
            (n, m),
            (lower.len(), upper.len()),
            "SectorModel::annihilation_matrix: the default matrix needs the pattern dimensions; override it for a model with larger sectors"
        );
        let mut raw = vec![0.0; n * m];
        for q in 0..m {
            let (sign, p) = upper.annihilate(lower, a, q);
            if p != usize::MAX {
                raw[p * m + q] = sign;
            }
        }
        raw
    }
}

/// The matrix `< m | c_a | n >` between the eigenstates of the sectors
/// `particles` (rows) and `particles + 1` (columns), for the
/// eigen-decomposition `diag` of the sectors.
pub(crate) fn annihilation(
    model: &impl SectorModel,
    diag: &[SectorEig],
    particles: usize,
    a: usize,
) -> Vec<f64> {
    let raw = model.annihilation_matrix(particles, a);
    assert_eq!(
        raw.len(),
        diag[particles].dim * diag[particles + 1].dim,
        "annihilation: the matrix of the sectors {particles} and {} has the wrong shape",
        particles + 1
    );
    rotate(&diag[particles], &diag[particles + 1], &raw)
}

/// The trace `Tr[rho a]` of the product of two `dim` by `dim` matrices
/// (row major).
pub(crate) fn trace_product(rho: &[f64], a: &[f64], dim: usize) -> f64 {
    let mut out = 0.0;
    for p in 0..dim {
        for q in 0..dim {
            out += rho[p * dim + q] * a[q * dim + p];
        }
    }
    out
}

/// Rotates the raw inter-sector matrix `raw` (rows in the lower sector,
/// columns in the upper one) into the eigenbases: `V_0^T raw V_1`, in
/// two matrix products.
fn rotate(lower: &SectorEig, upper: &SectorEig, raw: &[f64]) -> Vec<f64> {
    let (n, m) = (lower.dim, upper.dim);
    // t = V_0^T raw
    let mut t = vec![0.0; n * m];
    for i in 0..n {
        for j in 0..m {
            let mut x = 0.0;
            for p in 0..n {
                x += lower.vectors[p * n + i] * raw[p * m + j];
            }
            t[i * m + j] = x;
        }
    }
    // out = t V_1
    let mut out = vec![0.0; n * m];
    for i in 0..n {
        for j in 0..m {
            let mut x = 0.0;
            for q in 0..m {
                x += t[i * m + q] * upper.vectors[q * m + j];
            }
            out[i * m + j] = x;
        }
    }
    out
}
