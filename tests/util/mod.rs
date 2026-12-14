//
// Project : QuYuan (曲院)
// File    : tests/util/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : shared helpers of the integration tests
//

//! The shared helpers of the integration tests: the common input of the
//! acceptance case tables (`input`), the self-energy approximations that
//! validate the driver (`sigma`), the run harness of the cluster
//! acceptance cases (`cluster`), with the models and the exact-diagonalization
//! references of its approximation-error cases, the run harness of the
//! k-space acceptance cases (`lattice`), with the phonon observables of a
//! Migdal run, and the file helpers (`tables`); the exact spectral
//! references of a probe step (`spectrum`).

mod cluster;
mod input;
mod lattice;
mod sigma;
mod spectrum;
mod tables;

pub use cluster::{Grid, Run, Solve, Solved, SolvedRun};
pub use input::TestGrid;
pub use lattice::{
    EnergySeries, LatticeRun, PhononSeries, holstein, phonon_scratch, phonon_series, ring,
    ring_bonds_cluster, ring_cluster, ring_two_bonds_cluster, ring_with_bonds, ring_with_two_bonds,
};
pub use sigma::{
    AuxiliarySelfEnergy, GivenSelfEnergy, InstantaneousSelfEnergy, NonConvergingSelfEnergy,
    ZeroSelfEnergy,
};

// each test binary uses a subset of the helpers
#[allow(unused_imports)]
pub use cluster::{K, grid};
#[allow(unused_imports)]
pub use cluster::{
    asymmetric_density_error, asymmetric_dimer, dimer_double_occupancy_error,
    dimer_equilibrium_kinetic_error, ed_models, error_rows, hubbard_atom, hubbard_dimer,
    kanamori_atom, quench_atom, quench_dimer, site_density, total_double_occupancy,
};
#[allow(unused_imports)]
pub use input::{
    HSTEP, MU, ham_a, is_release, max_abs_difference, test_grid, test_sigma,
    time_dependent_hamiltonian,
};
#[allow(unused_imports)]
pub use lattice::{
    cluster_run, dense_difference, energy_series, fixed, fourier_to_cluster,
    fourier_to_cluster_basis, fourier_to_cluster_general, fourier_to_cluster_orbitals,
    two_site_cell,
};
#[allow(unused_imports)]
pub use spectrum::{Sampled, ed_sampled, sampled};
#[allow(unused_imports)]
pub use tables::{golden_path, read_table, scratch};
