//
// Project : QuYuan (曲院)
// File    : src/ed/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the exact-diagonalization reference
//

//! The exact-diagonalization reference for the acceptance tests of the
//! approximations (`docs/theory/born2.md`, section 5): a spin Hubbard
//! cluster of at most four sites (`hubbard`) and a cluster with the
//! Kanamori interaction of at most eight spin-orbitals (`kanamori`,
//! `docs/theory/kanamori.md`), with no dependency beyond `std`. The two
//! share the `SectorModel` interface (`model`); the thermal state is the
//! grand-canonical trace over the particle-number sectors (`basis`), the
//! symmetric eigenvalue problem is solved by Jacobi rotations (`jacobi`),
//! and the reference provides the densities, the double occupancies, the
//! Matsubara Green's function and the exact real-time evolution after a
//! quench to a constant Hamiltonian.

mod basis;
mod hubbard;
mod jacobi;
mod kanamori;
mod model;

pub use basis::Sector;
pub use hubbard::{HubbardModel, RealTimeEvolution, ThermalState};
pub use kanamori::KanamoriModel;
pub use model::SectorModel;

pub use hubbard::MAX_SITES;
pub use kanamori::MAX_SPIN_ORBITALS;

pub use jacobi::eigh_symmetric;
