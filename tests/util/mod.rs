//
// Project : QuYuan (曲院)
// File    : tests/util/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : shared helpers of the integration tests
//

//! The shared helpers of the integration tests: the common input of the
//! acceptance case tables (`input`), the self-energy approximations that
//! validate the driver (`sigma`), the run harness of the cluster
//! acceptance cases (`cluster`) and the run harness of the k-space
//! acceptance cases (`lattice`), with the phonon observables of a Migdal
//! run.

mod cluster;
mod input;
mod lattice;
mod sigma;

pub use cluster::{Grid, Run, Solved};
pub use input::TestGrid;
pub use lattice::{
    LatticeRun, PhononSeries, holstein, phonon_scratch, phonon_series, ring, ring_cluster,
};
pub use sigma::{
    AuxiliarySelfEnergy, GivenSelfEnergy, InstantaneousSelfEnergy, NonConvergingSelfEnergy,
    ZeroSelfEnergy,
};

// each test binary uses a subset of the helpers
#[allow(unused_imports)]
pub use cluster::{K, grid};
#[allow(unused_imports)]
pub use input::{
    HSTEP, MU, ham_a, is_release, max_abs_difference, test_grid, test_sigma,
    time_dependent_hamiltonian,
};
#[allow(unused_imports)]
pub use lattice::{cluster_run, dense_difference, fourier_to_cluster, fourier_to_cluster_general};
