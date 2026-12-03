//
// Project : QuYuan (曲院)
// File    : src/observables/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the observables
//

//!
//! The observables: the density matrix and the densities derived from it
//! (`density`), the kinetic, potential and total energies with the
//! conservation diagnostics (`energy`), the observables of the
//! momentum-space run (`lattice`), the phonon observables of the
//! Holstein model (`phonon`), the time-resolved spectral function
//! (`spectrum`) and the bond current of a cluster (`bond`). The
//! correlation energy is the library's routine.
//!

mod bond;
mod density;
mod energy;
mod lattice;
mod phonon;
mod spectrum;

pub use phonon::Scratch;
pub use spectrum::Spectrum;

pub use bond::{bond_current, bond_current_site, bond_currents};
pub use density::{double_occupancy, double_occupancy_total, particle_number, spin_density};
pub use energy::{drift, energy, hf_potential_energy, kinetic_energy};
pub use lattice::{cell_particle_number, momentum_density_matrices};
pub use lattice::{current, current_peierls, current_plain};
pub use lattice::{occupation, one_particle_block, potential_energy, total_kinetic_energy};
pub use phonon::{interaction_energy, momentum_fluctuation, momentum_fluctuation_matsubara};
pub use phonon::{phonon_energy, phonon_number};
pub use spectrum::{frequencies, spectral_function};
