//
// Project : QuYuan (曲院)
// File    : src/run/statistics.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the timing and the iteration counts of the stages of a run
//

//! The statistics of a solve (`Statistics`): the wall-clock time and the
//! iteration counts of the three stages of the driver, collected from
//! its events. They are the report of the diagnostics
//! (`driver::Diagnostics`), off by default.

use std::time::Instant;

use crate::driver::{LogEvent, Phase, Stage};

/// The wall-clock time and the iteration counts of the stages of a
/// solve: the report of the diagnostics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Statistics {
    /// Wall-clock seconds of the Matsubara stage, up to its residual
    /// check.
    pub time_matsubara: f64,

    /// Wall-clock seconds of the start-up block.
    pub time_start: f64,

    /// Wall-clock seconds of the propagation.
    pub time_propagate: f64,

    /// Iterations of the Matsubara loop, the converging one included.
    pub iter_matsubara: i64,

    /// Iterations of the start-up loop, the converging one included.
    pub iter_start: i64,

    /// The largest number of corrector iterations of a propagation step.
    pub iter_step_max: i64,

    /// The mean number of corrector iterations of a propagation step,
    /// `0` without a propagation step.
    pub iter_step_mean: f64,
}

/// Collects the statistics of a solve from the events of the driver,
/// between the start and the end of the solve.
#[derive(Debug)]
pub(super) struct Collector {
    /// The start of the solve.
    start: Instant,

    /// The instants of the last event of the Matsubara stage and of the
    /// start-up block: the ends of the two stages.
    ends: [Option<Instant>; 2],

    /// The iterations of the Matsubara loop and of the start-up loop.
    iterations: [i64; 2],

    /// The corrector iterations of every propagation step, in the order
    /// of the steps: `(kb_step, iterations)`.
    steps: Vec<(i64, i64)>,
}

impl Collector {
    /// A collector started now.
    pub(super) fn new() -> Self {
        Collector {
            start: Instant::now(),
            ends: [None, None],
            iterations: [0, 0],
            steps: Vec::new(),
        }
    }

    /// Records one event of the driver.
    pub(super) fn event(&mut self, event: &LogEvent) {
        match event.stage {
            Stage::Matsubara | Stage::Start => {
                let index = usize::from(event.stage == Stage::Start);
                self.ends[index] = Some(Instant::now());
                if event.phase == Phase::Iteration {
                    self.iterations[index] += 1;
                }
            }
            Stage::Propagate if event.phase == Phase::Iteration => match self.steps.last_mut() {
                Some((kb_step, count)) if *kb_step == event.kb_step => *count += 1,
                _ => self.steps.push((event.kb_step, 1)),
            },
            Stage::Propagate => {}
        }
    }

    /// The statistics of the solve that ended at `end`.
    pub(super) fn finish(self, end: Instant) -> Statistics {
        let seconds = |from: Instant, to: Instant| (to - from).as_secs_f64();
        // a stage that reported no event takes no time
        let matsubara = self.ends[0].unwrap_or(end);
        let start = self.ends[1].unwrap_or(matsubara);
        let counts: Vec<i64> = self.steps.iter().map(|(_, count)| *count).collect();
        Statistics {
            time_matsubara: seconds(self.start, matsubara),
            time_start: seconds(matsubara, start),
            time_propagate: seconds(start, end),
            iter_matsubara: self.iterations[0],
            iter_start: self.iterations[1],
            iter_step_max: counts.iter().copied().max().unwrap_or(0),
            iter_step_mean: if counts.is_empty() {
                0.0
            } else {
                counts.iter().sum::<i64>() as f64 / counts.len() as f64
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One event of the stage `stage` at the KB step `kb_step`.
    fn event(stage: Stage, phase: Phase, kb_step: i64) -> LogEvent {
        LogEvent {
            stage,
            phase,
            kb_step,
            step: kb_step - 1,
            t: 0.0,
            iter: 0,
            err: 0.0,
        }
    }

    /// The iterations of the three stages are counted from the events:
    /// the iterations of the two loops, the corrector iterations of
    /// every propagation step.
    #[test]
    fn collector_counts_the_iterations() {
        let mut collector = Collector::new();
        for _ in 0..3 {
            collector.event(&event(Stage::Matsubara, Phase::Iteration, 0));
        }
        collector.event(&event(Stage::Matsubara, Phase::Residual, 0));
        for _ in 0..2 {
            collector.event(&event(Stage::Start, Phase::Iteration, 6));
        }
        collector.event(&event(Stage::Start, Phase::Residual, 6));
        collector.event(&event(Stage::Propagate, Phase::Predictor, 7));
        collector.event(&event(Stage::Propagate, Phase::Iteration, 7));
        collector.event(&event(Stage::Propagate, Phase::Residual, 7));
        collector.event(&event(Stage::Propagate, Phase::Predictor, 8));
        for _ in 0..2 {
            collector.event(&event(Stage::Propagate, Phase::Iteration, 8));
        }
        let statistics = collector.finish(Instant::now());
        assert_eq!(statistics.iter_matsubara, 3);
        assert_eq!(statistics.iter_start, 2);
        assert_eq!(statistics.iter_step_max, 2);
        assert_eq!(statistics.iter_step_mean, 1.5);
        assert!(statistics.time_matsubara >= 0.0);
        assert!(statistics.time_start >= 0.0);
        assert!(statistics.time_propagate >= 0.0);
    }
}
