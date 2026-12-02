//
// Project : QuYuan (曲院)
// File    : src/observables/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the observables
//

//! The observables: the density matrix and the densities derived from it
//! (`density`), the kinetic, potential and total energies with the
//! conservation diagnostics (`energy`), and the observables of the
//! momentum-space run (`lattice`). The correlation energy is the
//! library's routine. The spectrum and the phonon observables are added
//! by later stages.

mod density;
mod energy;
mod lattice;

pub use density::{double_occupancy, double_occupancy_total, particle_number, spin_density};
pub use energy::{drift, energy, hf_potential_energy, kinetic_energy};
pub use lattice::{cell_particle_number, momentum_density_matrices};
pub use lattice::{current, current_peierls, current_plain};
pub use lattice::{occupation, one_particle_block, potential_energy, total_kinetic_energy};
