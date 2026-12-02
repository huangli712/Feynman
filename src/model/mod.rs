//
// Project : QuYuan (曲院)
// File    : src/model/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the models
//

//! The models: the real-space cluster (`cluster`), the density-density
//! vertex matrix of a cluster (`vertex`), the antisymmetrized bare vertex
//! of the Kanamori interaction (`kanamori`) and the time-dependent drives
//! shared by every model (`drive`). The k-space lattice model is added by
//! a later stage.

mod cluster;
mod drive;
mod kanamori;
mod vertex;

pub use cluster::{Cluster, ClusterError};
pub use drive::{Coupling, Drive, DriveShape};
pub use kanamori::{BareVertex, Tuple};
pub use vertex::Vertex;

pub use cluster::MAX_SPIN_ORBITALS;

pub use cluster::check_spin_orbital_count;
pub use vertex::{from_interaction, hartree_fock, index};
