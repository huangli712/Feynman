//
// Project : QuYuan (曲院)
// File    : src/ed/model.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the interface shared by the exact-diagonalization models
//

//!
//! The interface every exact-diagonalization model shares (`hubbard`,
//! `kanamori`): the particle-number sectors of its spin-orbitals and the
//! grand-canonical Hamiltonian `K` in every sector, the eigen-decomposition
//! of a sector, and the matrix elements of the annihilation operators
//! between the eigenstates of neighbouring sectors.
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

    /// `K` in the sector `sector` (row major).
    fn sector_matrix(&self, sector: &Sector) -> Vec<f64>;
}

/// The matrix `< m | c_a | n >` between the eigenstates of the sectors
/// `particles` (rows) and `particles + 1` (columns), for the
/// eigen-decomposition `diag` of the sectors.
pub(crate) fn annihilation(
    sectors: &[Sector],
    diag: &[SectorEig],
    particles: usize,
    a: usize,
) -> Vec<f64> {
    let (n, m) = (diag[particles].dim, diag[particles + 1].dim);
    let mut raw = vec![0.0; n * m];
    for q in 0..m {
        let (sign, p) = sectors[particles + 1].annihilate(&sectors[particles], a, q);
        if p != usize::MAX {
            raw[p * m + q] = sign;
        }
    }
    rotate(&diag[particles], &diag[particles + 1], &raw)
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
