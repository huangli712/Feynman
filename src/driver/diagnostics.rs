//
// Project : QuYuan (曲院)
// File    : src/driver/diagnostics.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the diagnostics of a run
//

//! The diagnostics of a run (`Diagnostics`): off by default, they add the
//! equation residual of every tenth accepted propagation step and of the
//! last one to the events of the driver (`Phase::EquationResidual`).

/// The diagnostics of a run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Diagnostics {
    /// Whether the diagnostics are on.
    pub on: bool,
}

/// The cadence of the equation residual of the diagnostics: every tenth
/// propagation step, and the last one.
pub const RESIDUAL_STEP: i64 = 10;
