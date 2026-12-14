//
// Project : QuYuan (曲院)
// File    : src/model/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the models
//

//! The models: the real-space cluster (`cluster`), the density-density
//! vertex matrix of a cluster (`vertex`), the antisymmetrized bare vertex
//! of the Kanamori interaction (`kanamori`), the k-space lattice
//! (`lattice`), the lattice Holstein model (`holstein`) and the
//! time-dependent drives shared by every model (`drive`) and the probe
//! of the conserving optical response (`probe`).

mod cluster;
mod drive;
mod holstein;
mod kanamori;
mod lattice;
mod probe;
mod vertex;

pub use cluster::{Cluster, ClusterError};
pub use drive::{Coupling, Drive, DriveShape};
pub use holstein::{Holstein, HolsteinError, Propagator};
pub use kanamori::{BareVertex, Tuple};
pub use lattice::{Lattice, LatticeError, Pulse, Term};
pub use probe::{Potential, Probe};
pub use vertex::Vertex;

pub use cluster::MAX_SPIN_ORBITALS;

pub use cluster::check_spin_orbital_count;
pub use kanamori::lattice_vertex;
pub use lattice::gregory_integral;
pub use probe::potential_at;
pub use vertex::{from_interaction, hartree_fock, index};
