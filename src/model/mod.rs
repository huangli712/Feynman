//
// Project : QuYuan (曲院)
// File    : src/model/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the models
//

//! The models: the real-space cluster (`cluster`) and the time-dependent
//! drives shared by every model (`drive`). The k-space lattice model is
//! added by a later stage.

mod cluster;
mod drive;

pub use cluster::{Cluster, ClusterError};
pub use drive::{Coupling, Drive, DriveShape};

pub use cluster::MAX_SPIN_ORBITALS;

pub use cluster::check_spin_orbital_count;
