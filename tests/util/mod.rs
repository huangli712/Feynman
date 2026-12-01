//
// Project : QuYuan (曲院)
// File    : tests/util/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : shared inputs of the integration tests
//

//! The shared pieces of the integration tests: the common input of the
//! acceptance case tables (`input`) and the approximations that validate
//! the driver (`approximations`).

mod approximations;
mod input;

pub use approximations::{
    AuxiliarySelfEnergy, GivenSelfEnergy, NonConvergingSelfEnergy, ZeroSelfEnergy,
};
pub use input::TestGrid;

pub use input::{
    HSTEP, MU, ham_a, max_abs_difference, test_grid, test_sigma, time_dependent_hamiltonian,
};
