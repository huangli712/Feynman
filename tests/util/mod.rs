//
// Project : QuYuan (曲院)
// File    : tests/util/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : shared inputs of the integration tests
//

//! The shared pieces of the integration tests: the common input of the
//! acceptance case tables (`input`) and the self-energy approximations
//! that validate the driver (`sigma`).

mod input;
mod sigma;

pub use input::TestGrid;
pub use sigma::{AuxiliarySelfEnergy, GivenSelfEnergy, NonConvergingSelfEnergy, ZeroSelfEnergy};

// `is_release` is used by `tests/cluster.rs` only
#[allow(unused_imports)]
pub use input::{
    HSTEP, MU, ham_a, is_release, max_abs_difference, test_grid, test_sigma,
    time_dependent_hamiltonian,
};
