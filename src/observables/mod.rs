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
//! Holstein model (`phonon`) and the phonon spectral function of the modes
//! (`phonon_spectrum`), the RPA optical response of a lattice or a
//! cluster (`optical`), the Pade spectrum of the Matsubara component (`pade`),
//! the time-resolved spectral function
//! (`spectrum`) and the bond current of a cluster (`bond`). The
//! correlation energy is the library's routine.
//!

mod bond;
mod density;
mod diagnostics;
mod energy;
mod lattice;
mod ldos;
mod optical;
mod pade;
mod phonon;
mod phonon_spectrum;
mod quasiparticle;
mod spectrum;
mod tr_arpes;

pub use phonon::Scratch;
pub use spectrum::{Spectrum, WindowShape};

pub use bond::{bond_current, bond_current_site, bond_currents};
pub use density::{
    double_occupancy, double_occupancy_total, orbital_density, particle_number, spin_density,
};
pub use diagnostics::{FdtError, FdtResidual, Peak};
pub use diagnostics::{
    continuity_residual, continuity_series, effective_temperature, fdt_lesser, fdt_peaks,
    fdt_reader, fdt_residual, history_spectrum,
};
pub use energy::{
    drift, drift_from, energy, hf_potential_energy, kinetic_energy, kinetic_energy_site,
};
pub use lattice::{cell_double_occupancy, cell_particle_number, cell_spin, local_density_matrix};
pub use lattice::{current, current_along, current_peierls, current_plain};
pub use lattice::{hf_potential_energy_k, kinetic_energy_k};
pub use lattice::{momentum_density_matrices, occupation, one_particle_block};
pub use lattice::{potential_energy, total_kinetic_energy};
pub use ldos::{dos_rows, ldos_rows_cluster, ldos_rows_lattice, within};
pub use optical::{Conductivity, Mode, ProbedKernel};
pub use optical::{
    abel_bounds, abel_integral, bubble, cluster_bubble, cluster_current, cluster_diamagnetic,
    conductivity, conductivity_shaped, diamagnetic, drude_estimate, drude_reference, onset_shift,
    response, response_from,
};
pub use pade::pade_diagonal;
pub use phonon::{cell_occupation, mode_occupation, mode_occupation_matsubara};
pub use phonon::{
    interaction_energy, mode_energy_driven, mode_occupation_driven, momentum_fluctuation,
    momentum_fluctuation_matsubara,
};
pub use phonon::{phonon_energy, phonon_number};
pub use phonon_spectrum::{phonon_spectrum_rows, spectrum_occupation};
pub use quasiparticle::{quasiparticle, quasiparticle_cluster};
pub use spectrum::{
    frequencies, pes_spectrum, spectral_diagonal, spectral_diagonal_shaped, spectral_function,
    spectral_function_shaped, spectral_reader, wigner, wigner_elements, wigner_elements_shaped,
    wigner_shaped, wigner_two_sided, wigner_two_sided_shaped,
};
pub use tr_arpes::{dos_t_rows, tr_arpes_rows, tr_arpes_rows_with};
