//
// Project : QuYuan (曲院)
// File    : src/observables/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the observables
//

//! The observables: the density matrix and the densities derived from it
//! (`density`), and the kinetic, potential and total energies with the
//! conservation diagnostics (`energy`). The correlation energy is the
//! library's routine. The current, the spectrum and the phonon
//! observables are added by later stages.

mod density;
mod energy;

pub use density::{double_occupancy, double_occupancy_total, particle_number, spin_density};
pub use energy::{drift, energy, hf_potential_energy, kinetic_energy};
