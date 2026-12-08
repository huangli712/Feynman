//
// Project : QuYuan (曲院)
// File    : src/driver/event.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the log events of the driver
//

//! The events the driver reports: the stage, the step in both numberings,
//! the iteration and the error.

use std::fmt::{Display, Formatter, Result as FmtResult};

/// What a log event reports.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    /// One iteration of a loop; `err` is the change of the iterate.
    Iteration,

    /// The predictor of a propagation step; `err` is NaN.
    Predictor,

    /// The nonlinear residual of an accepted stage; `err` is the residual.
    Residual,

    /// The equation residual of an accepted propagation step, reported
    /// under the diagnostics; `err` is the residual.
    EquationResidual,
}

/// The stage of the driver an event or an error belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stage {
    /// The Matsubara self-consistency.
    Matsubara,

    /// The start-up block.
    Start,

    /// The propagation.
    Propagate,
}

impl Stage {
    /// Name used in logs and errors.
    pub fn name(self) -> &'static str {
        match self {
            Stage::Matsubara => "matsubara",
            Stage::Start => "start",
            Stage::Propagate => "propagate",
        }
    }
}

impl Display for Stage {
    /// The name of the stage.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.write_str(self.name())
    }
}

/// One event of the driver: the stage, the step (both numberings), the
/// iteration and the error.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LogEvent {
    /// Stage of the driver.
    pub stage: Stage,

    /// What the event reports.
    pub phase: Phase,

    /// KB step: `0` on the Matsubara axis, `k+1` for the start-up block.
    pub kb_step: i64,

    /// Library step, `-1` on the Matsubara axis.
    pub step: i64,

    /// Real time of the step.
    pub t: f64,

    /// Iteration within the loop, `-1` for the predictor and the residual.
    pub iter: i64,

    /// Change of the iterate or residual, NaN when there is none.
    pub err: f64,
}

impl Display for LogEvent {
    /// One line in the style of the examples of the library, e.g.
    /// `matsubara iteration 3  error = 1.234567e-05`.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        let place = if self.stage == Stage::Matsubara {
            String::new()
        } else {
            format!(
                " kb_step {} (step {}, t = {:.6})",
                self.kb_step, self.step, self.t
            )
        };
        match self.phase {
            Phase::Iteration => write!(
                f,
                "{}{} iteration {}  error = {:.6e}",
                self.stage, place, self.iter, self.err
            ),
            Phase::Predictor => write!(f, "predictor{place}"),
            Phase::Residual => write!(
                f,
                "{} residual{place}  value = {:.6e}",
                self.stage, self.err
            ),
            Phase::EquationResidual => write!(
                f,
                "{} equation residual{place}  value = {:.6e}",
                self.stage, self.err
            ),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every phase renders in the style of the library, with both step
    /// numbers away from the Matsubara axis.
    #[test]
    fn events_render_one_line() {
        let matsubara = LogEvent {
            stage: Stage::Matsubara,
            phase: Phase::Iteration,
            kb_step: 0,
            step: -1,
            t: 0.0,
            iter: 3,
            err: 1.234567e-5,
        };
        assert_eq!(
            matsubara.to_string(),
            "matsubara iteration 3  error = 1.234567e-5"
        );
        let predictor = LogEvent {
            stage: Stage::Propagate,
            phase: Phase::Predictor,
            kb_step: 7,
            step: 6,
            t: 0.3,
            iter: -1,
            err: f64::NAN,
        };
        assert_eq!(
            predictor.to_string(),
            "predictor kb_step 7 (step 6, t = 0.300000)"
        );
        let residual = LogEvent {
            stage: Stage::Start,
            phase: Phase::Residual,
            kb_step: 6,
            step: 5,
            t: 0.25,
            iter: -1,
            err: 3e-12,
        };
        assert_eq!(
            residual.to_string(),
            "start residual kb_step 6 (step 5, t = 0.250000)  value = 3.000000e-12"
        );
        let equation = LogEvent {
            stage: Stage::Propagate,
            phase: Phase::EquationResidual,
            kb_step: 12,
            step: 11,
            t: 0.55,
            iter: -1,
            err: 4e-13,
        };
        assert_eq!(
            equation.to_string(),
            "propagate equation residual kb_step 12 (step 11, t = 0.550000)  value = 4.000000e-13"
        );
        assert_eq!(Stage::Propagate.to_string(), "propagate");
    }
}
