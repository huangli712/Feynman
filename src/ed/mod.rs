//
// Project : QuYuan (曲院)
// File    : src/ed/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the exact-diagonalization reference
//

//! The exact-diagonalization reference for the acceptance tests of the
//! approximations (`docs/theory/born2.md`, section 5): a spin Hubbard
//! cluster of at most four sites (`hubbard`), a cluster with the
//! Kanamori interaction of at most eight spin-orbitals (`kanamori`,
//! `docs/theory/kanamori.md`) and a Holstein cluster of at most two sites
//! with phonons (`holstein`, `docs/theory/migdal.md`), with no dependency
//! beyond `std`. The three share the `SectorModel` interface (`model`),
//! the thermal state is the grand-canonical trace over the particle-number
//! sectors (`basis`), the symmetric eigenvalue problem is solved by Jacobi
//! rotations (`jacobi`), and the references provide the densities, the
//! double occupancies, the Matsubara Green's function and the exact
//! real-time evolution after a quench to a constant Hamiltonian.

mod basis;
mod holstein;
mod hubbard;
mod jacobi;
mod kanamori;
mod model;

pub use basis::Sector;
pub use holstein::{HolsteinModel, HolsteinValues};
pub use hubbard::{HubbardModel, RealTimeEvolution, ThermalState};
pub use kanamori::KanamoriModel;
pub use model::SectorModel;

pub use holstein::MAX_SITES as HOLSTEIN_MAX_SITES;
pub use hubbard::MAX_SITES;
pub use kanamori::MAX_SPIN_ORBITALS;

pub use holstein::{thermal_values, values_at};
pub use jacobi::eigh_symmetric;
