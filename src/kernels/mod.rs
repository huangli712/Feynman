//
// Project : QuYuan (曲院)
// File    : src/kernels/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the self-written kernels
//

//! The self-written kernels shared by the approximations: the pairwise
//! contraction of bubble diagrams (`bubble`), the pointwise product of
//! two-time functions at a step and the clearing of a step (`hadamard`),
//! the second-order exchange of a vertex (`exchange`), the three-line
//! kernel of an antisymmetrized vertex (`sunset`), its form in momentum
//! space through closed objects (`sunset_k`), the small transforms of
//! the k points of a grid (`transform`) and the momentum-sum accumulation
//! (`sum`); `step_lines` holds the lines of one step of a bosonic block,
//! the form in which a set read by every k point in a second phase of a
//! step is kept (V23b of the v5 plan). Every kernel works at one
//! time step on the stored elements, accumulates into its destination,
//! and takes borrows that never cross; the `*_chunk` and `sum_step_chunk`
//! entries restrict a destination to a range of points, the work of one
//! thread.

mod bubble;
mod exchange;
mod hadamard;
mod step_lines;
mod sum;
mod sunset;
mod sunset_k;
mod transform;

pub(crate) use bubble::bubble2_lines_of;
pub use bubble::{Operand, Pair};
pub(crate) use step_lines::{StepLines, StepRecords};

pub use bubble::{bubble1_pairs, bubble1_pairs_chunk, bubble1_step};
pub use bubble::{bubble2_lines_step, bubble2_pairs, bubble2_pairs_chunk, bubble2_step};
pub use exchange::{exchange_step, exchange_with};
pub use hadamard::{clear_step, hadamard_step};
pub use sum::{sum_point_step, sum_step, sum_step_chunk, sum_step_parallel};
pub use sunset::{sunset_k_step, sunset_pairs, sunset_step};
pub use sunset_k::{MomentumGrid, SunsetClosed};
pub use transform::GridTransform;
