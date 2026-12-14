//
// Project : QuYuan (曲院)
// File    : src/sigma/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the pluggable self-energy trait shared by all approximations
//

//!
//! The interface of every approximation, `SelfEnergy`.
//!
//! *Remarks* : *Contract*
//!
//! The input `GreenSet` of every entry is read-only and the outputs
//! (`Sigma`, `h_eff`) are passed separately, so an approximation may
//! evaluate `Sigma[G0]` on a function that differs from the one being
//! solved (the one-shot mode of a later stage). The driver calls the
//! entries in the fixed order of PLAN.md section 4.2: first the
//! instantaneous fields and the bubble-like quantities of all k points
//! from one snapshot of `G`, then the auxiliary quantities, and only
//! then `Sigma`; `G` is updated after all of `Sigma` is written. An
//! auxiliary Matsubara solve whose residual stays above `residual_tol`
//! after the solves of `solve_vie2_mat` is a `SolveError`: the driver
//! turns it into `DriverError::Inner`, the run stops and no output is
//! written.
//!

mod auxiliary;
mod born2;
mod channel;
mod core;
mod cross;
mod error;
mod flex;
mod gw;
mod hf;
mod hubbard_holstein;
mod kanamori;
mod kanamori_ladder;
mod kanamori_third;
mod kpoint_born2;
mod kpoint_channel;
mod kpoint_flex;
mod kpoint_gw;
mod kpoint_hf;
mod kpoint_kanamori;
mod kpoint_ladder;
mod kpoint_pairs;
mod kpoint_toa;
mod kpoint_tph;
mod kpoint_tpp;
mod ladder;
mod migdal;
mod pairs;
mod toa;
mod tph;
mod tpp;

pub use auxiliary::{AuxBasis, AuxChannel, AuxQuantity, Auxiliary};
pub use born2::SecondBorn;
pub use core::SelfEnergy;
pub use cross::Cross;
pub use error::SolveError;
pub use flex::Flex;
pub use gw::GW;
pub use hf::HartreeFock;
pub use hubbard_holstein::Electronic;
pub use hubbard_holstein::KPointHubbardHolstein;
pub use kanamori::{KanamoriHartreeFock, KanamoriSecondBorn};
pub use kanamori_ladder::{KanamoriGW, KanamoriTPH, KanamoriTPHFull, KanamoriTPP};
pub use kanamori_third::{Chain, KanamoriFlex, KanamoriToa, KanamoriTruncated};
pub use kpoint_born2::KPointSecondBorn;
pub use kpoint_flex::KPointFlex;
pub use kpoint_gw::KPointGW;
pub use kpoint_hf::KPointHartreeFock;
pub use kpoint_toa::KPointToa;
pub use kpoint_tph::KPointTPH;
pub use kpoint_tpp::KPointTPP;
pub use migdal::KPointMigdal;
pub use toa::Toa;
pub use tph::TMatrixPH;
pub use tpp::TMatrixPP;

pub use auxiliary::channel_pair;
pub(crate) use channel::Channel;
pub(crate) use kpoint_ladder::Channel as KPointChannel;
pub(crate) use kpoint_pairs::{n_types, n_types_of_run};
pub(crate) use pairs::{Channel as PairChannel, PairBasis};
