//
// Project : QuYuan (曲院)
// File    : src/model/drive.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the shapes of the time-dependent drives
//

//! The shapes of the time-dependent drives: a step, a linear ramp, a
//! smooth `sin^2` ramp, a `sin^2` pulse, a periodic train of `sin^2`
//! pulses and a table of samples. A drive is the envelope `s(t)` of one
//! coupling, `v(t) = v0 + (v1 - v0) s(t)`, with `s = 0` before the drive;
//! the step and the ramps end at `s = 1`, the pulse and the periodic train
//! return to `s = 0` (`v0`), the table holds its last sample.

use std::f64::consts::PI;
use std::sync::Arc;

/// Shape of the envelope between `t0` and `t1`.
#[derive(Clone, Debug, PartialEq)]
pub enum DriveShape {
    /// A step at `t0`: `s = 0` for `t < t0` and `s = 1` for `t >= t0`.
    Step,

    /// A linear ramp: `s = (t - t0) / (t1 - t0)` on `[t0, t1]`.
    Linear,

    /// A smooth ramp: `s = sin^2( pi (t - t0) / (2 (t1 - t0)) )` on
    /// `[t0, t1]`, with zero slope at both ends.
    Sin2,

    /// A pulse: `s = sin^2( pi (t - t0) / (t1 - t0) )` on `[t0, t1]`,
    /// zero slope at both ends, and `s = 0` after `t1` again.
    Pulse,

    /// A periodic train: the pulse of the period `T = t1 - t0`, repeated
    /// from `t0` until the end of the run.
    Periodic,

    /// A table of `N >= 2` samples of the envelope at the equidistant
    /// times of `[t0, t1]`, linearly interpolated in between; `s = 0`
    /// before `t0`, the last sample after `t1`. The samples are shared
    /// (`Arc`): a coupling travels into the parallel loops of the
    /// approximations.
    Table(Arc<[f64]>),
}

impl DriveShape {
    /// The shape named `name` in a configuration file; the name `"table"`
    /// alone does not define a shape ([`DriveShape::table`] takes its
    /// samples).
    pub fn from_name(name: &str) -> Option<DriveShape> {
        match name {
            "step" => Some(DriveShape::Step),
            "linear" => Some(DriveShape::Linear),
            "sin2" => Some(DriveShape::Sin2),
            "pulse" => Some(DriveShape::Pulse),
            "periodic" => Some(DriveShape::Periodic),
            _ => None,
        }
    }

    /// The names of the shapes of a configuration file.
    pub const NAMES: &'static str = "step, linear, sin2, pulse, periodic, table";

    /// The table shape of `samples`, at least two finite numbers.
    ///
    /// # Panics
    ///
    /// Panics when `samples` has fewer than two entries or one that is
    /// not finite.
    pub fn table(samples: Vec<f64>) -> DriveShape {
        assert!(
            samples.len() >= 2 && samples.iter().all(|s| s.is_finite()),
            "DriveShape::table: at least two finite samples required, found {samples:?}"
        );
        DriveShape::Table(samples.into())
    }

    /// The name of the shape in a configuration file.
    pub fn name(&self) -> &'static str {
        match self {
            DriveShape::Step => "step",
            DriveShape::Linear => "linear",
            DriveShape::Sin2 => "sin2",
            DriveShape::Pulse => "pulse",
            DriveShape::Periodic => "periodic",
            DriveShape::Table(_) => "table",
        }
    }
}

/// A drive of one coupling between the times `t0` and `t1`.
#[derive(Clone, Debug, PartialEq)]
pub struct Drive {
    /// The shape.
    pub shape: DriveShape,

    /// Start of the drive (the jump for `Step`).
    pub t0: f64,

    /// End of the drive; ignored by `Step`.
    pub t1: f64,
}

impl Drive {
    /// A step at `t0`.
    pub fn step(t0: f64) -> Drive {
        Drive {
            shape: DriveShape::Step,
            t0,
            t1: t0,
        }
    }

    /// A ramp of the given `shape` from `t0` to `t1`, with `t0 < t1`.
    pub fn ramp(shape: DriveShape, t0: f64, t1: f64) -> Drive {
        assert!(t0 < t1, "Drive::ramp: t0 < t1 required, got {t0}, {t1}");
        Drive { shape, t0, t1 }
    }

    /// A `sin^2` pulse from `t0` to `t1`, with `t0 < t1`.
    pub fn pulse(t0: f64, t1: f64) -> Drive {
        Drive::ramp(DriveShape::Pulse, t0, t1)
    }

    /// A periodic train of `sin^2` pulses of the period `t1 - t0`,
    /// starting at `t0`, with `t0 < t1`.
    pub fn periodic(t0: f64, t1: f64) -> Drive {
        Drive::ramp(DriveShape::Periodic, t0, t1)
    }

    /// A table of `samples` of the envelope from `t0` to `t1`, with
    /// `t0 < t1` ([`DriveShape::table`]).
    pub fn table(samples: Vec<f64>, t0: f64, t1: f64) -> Drive {
        Drive::ramp(DriveShape::table(samples), t0, t1)
    }

    /// The envelope `s(t)`: `0` for `t <= t0`; `1` for `t >= t1` for the
    /// step and the ramps, the shape in between; the pulse returns to `0`
    /// for `t >= t1`, the periodic train repeats the pulse and the table
    /// holds its last sample.
    pub fn envelope(&self, t: f64) -> f64 {
        match &self.shape {
            DriveShape::Step => {
                if t < self.t0 {
                    0.0
                } else {
                    1.0
                }
            }
            DriveShape::Linear | DriveShape::Sin2 => {
                if t <= self.t0 {
                    0.0
                } else if t >= self.t1 {
                    1.0
                } else {
                    let x = (t - self.t0) / (self.t1 - self.t0);
                    match &self.shape {
                        DriveShape::Linear => x,
                        DriveShape::Sin2 => (0.5 * PI * x).sin().powi(2),
                        _ => 1.0,
                    }
                }
            }
            DriveShape::Pulse | DriveShape::Periodic => {
                let period = self.t1 - self.t0;
                let over = self.shape == DriveShape::Pulse && t >= self.t1;
                if t <= self.t0 || over {
                    0.0
                } else {
                    let x = ((t - self.t0) % period) / period;
                    (PI * x).sin().powi(2)
                }
            }
            DriveShape::Table(samples) => {
                let last = samples.len() - 1;
                if t <= self.t0 {
                    0.0
                } else if t >= self.t1 {
                    samples[last]
                } else {
                    let x = (t - self.t0) / (self.t1 - self.t0) * last as f64;
                    let i = x.floor() as usize;
                    let (a, b) = (samples[i], samples[i + 1]);
                    a + (b - a) * (x - i as f64)
                }
            }
        }
    }
}

/// A time-dependent coupling `v(t) = v0 + (v1 - v0) s(t)`: the initial
/// value `v0`, the final value `v1` and the drive in between.
#[derive(Clone, Debug, PartialEq)]
pub struct Coupling {
    /// The value before the drive (the initial state).
    pub v0: f64,

    /// The value after the drive.
    pub v1: f64,

    /// The drive; `None` keeps the coupling at `v0`.
    pub drive: Option<Drive>,
}

impl Coupling {
    /// A coupling constant in time, `v`.
    pub fn constant(v: f64) -> Coupling {
        Coupling {
            v0: v,
            v1: v,
            drive: None,
        }
    }

    /// A coupling driven from `v0` to `v1` by `drive`.
    pub fn driven(v0: f64, v1: f64, drive: Drive) -> Coupling {
        Coupling {
            v0,
            v1,
            drive: Some(drive),
        }
    }

    /// The value before every drive, `v0`: the coupling of the initial
    /// state (`t <= 0`), whatever the start time of the drive.
    pub fn initial(&self) -> f64 {
        self.v0
    }

    /// The value at time `t`.
    pub fn value(&self, t: f64) -> f64 {
        match &self.drive {
            None => self.v0,
            Some(d) => self.v0 + (self.v1 - self.v0) * d.envelope(t),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The envelopes vanish before the drive and are one after it; the
    /// ramps are monotone and reach one half at the middle.
    #[test]
    fn envelope_endpoints_and_midpoint() {
        let (t0, t1) = (0.2, 0.7);
        for shape in [DriveShape::Linear, DriveShape::Sin2] {
            let d = Drive::ramp(shape.clone(), t0, t1);
            assert_eq!(d.envelope(0.0), 0.0);
            assert_eq!(d.envelope(t0), 0.0);
            assert_eq!(d.envelope(t1), 1.0);
            assert_eq!(d.envelope(1.0), 1.0);
            let s = d.envelope(0.5 * (t0 + t1));
            assert!((s - 0.5).abs() < 1e-15, "{shape:?}: {s}");
            let mut last = 0.0;
            for n in 0..=50 {
                let t = t0 + (t1 - t0) * n as f64 / 50.0;
                let s = d.envelope(t);
                assert!((0.0..=1.0).contains(&s));
                assert!(s >= last, "{shape:?}: not monotone at {t}");
                last = s;
            }
        }
        let step = Drive::step(t0);
        assert_eq!(step.envelope(t0 - 1e-12), 0.0);
        assert_eq!(step.envelope(t0), 1.0);
        assert_eq!(step.envelope(1.0), 1.0);
    }

    /// The `sin^2` ramp has zero slope at both ends, the linear ramp the
    /// slope `1 / (t1 - t0)` throughout; both are polynomial-free smooth.
    #[test]
    fn sin2_ramp_is_smooth_at_the_ends() {
        let d = Drive::ramp(DriveShape::Sin2, 0.2, 0.7);
        let (e, eps) = (d.envelope(0.2 + 1e-6), 1e-6);
        assert!(e / eps < 1e-5, "slope at t0: {}", e / eps);
        let e = 1.0 - d.envelope(0.7 - 1e-6);
        assert!(e / eps < 1e-5, "slope at t1: {}", e / eps);
        let l = Drive::ramp(DriveShape::Linear, 0.2, 0.7);
        assert!((l.envelope(0.45) - 0.5).abs() < 1e-15);
        assert!((l.envelope(0.3) - 0.2).abs() < 1e-15);
    }

    /// A coupling is constant without a drive and interpolates between
    /// `v0` and `v1` with the envelope otherwise.
    #[test]
    fn coupling_interpolates() {
        let c = Coupling::constant(1.5);
        assert_eq!(c.value(0.3), 1.5);
        let c = Coupling::driven(1.0, 3.0, Drive::ramp(DriveShape::Linear, 0.0, 1.0));
        assert_eq!(c.value(-1.0), 1.0);
        assert_eq!(c.value(0.25), 1.5);
        assert_eq!(c.value(2.0), 3.0);
    }

    /// A ramp needs `t0 < t1`.
    #[test]
    #[should_panic(expected = "Drive::ramp: t0 < t1 required")]
    fn ramp_requires_increasing_times() {
        Drive::ramp(DriveShape::Linear, 1.0, 1.0);
    }

    /// The pulse rises to one half at the middle, to one at no point
    /// beyond, returns to zero at `t1` and stays there; the periodic train
    /// repeats it with the period `t1 - t0` from `t0` on; the shapes are
    /// named in both directions.
    #[test]
    fn pulse_and_periodic_envelopes() {
        let (t0, t1) = (0.2, 1.0);
        let pulse = Drive::pulse(t0, t1);
        assert_eq!(pulse.envelope(0.0), 0.0);
        assert_eq!(pulse.envelope(t0), 0.0);
        assert!((pulse.envelope(0.5 * (t0 + t1)) - 1.0).abs() < 1e-15);
        assert!((pulse.envelope(t0 + 0.25 * (t1 - t0)) - 0.5).abs() < 1e-15);
        assert_eq!(pulse.envelope(t1), 0.0);
        assert_eq!(pulse.envelope(1.7), 0.0);
        let train = Drive::periodic(t0, t1);
        let period = t1 - t0;
        assert_eq!(train.envelope(t0 - 1e-9), 0.0);
        for n in 0..4 {
            let start = t0 + n as f64 * period;
            assert!(
                (train.envelope(start + 0.5 * period) - 1.0).abs() < 1e-14,
                "{n}"
            );
            assert!(
                (train.envelope(start + 0.25 * period) - 0.5).abs() < 1e-14,
                "{n}"
            );
            assert!(train.envelope(start) < 1e-28, "{}", train.envelope(start));
            assert!(train.envelope(start + period) < 1e-28);
        }
        assert_eq!(pulse.envelope(0.6), train.envelope(0.6));
        for shape in [DriveShape::Pulse, DriveShape::Periodic] {
            assert_eq!(DriveShape::from_name(shape.name()), Some(shape));
        }
        assert_eq!(DriveShape::Pulse.name(), "pulse");
        assert_eq!(DriveShape::Periodic.name(), "periodic");
        let c = Coupling::driven(1.0, 3.0, pulse);
        assert_eq!(c.value(0.6), 3.0);
        assert_eq!(c.value(1.5), 1.0);
    }

    /// A table sampled from the `sin^2` ramp equals it at the samples;
    /// the chords lie above the curve on its convex first half and below
    /// it on its concave second half. A table is zero before `t0`, holds
    /// its last sample after `t1` and interpolates linearly.
    #[test]
    fn table_envelope() {
        let (t0, t1) = (0.2, 0.7);
        let sin2 = Drive::ramp(DriveShape::Sin2, t0, t1);
        let n = 9;
        let samples: Vec<f64> = (0..n)
            .map(|k| sin2.envelope(t0 + (t1 - t0) * k as f64 / (n - 1) as f64))
            .collect();
        let table = Drive::table(samples, t0, t1);
        for k in 0..n {
            let t = t0 + (t1 - t0) * k as f64 / (n - 1) as f64;
            assert!((table.envelope(t) - sin2.envelope(t)).abs() < 1e-15, "{k}");
        }
        for k in 0..n - 1 {
            let t = t0 + (t1 - t0) * (k as f64 + 0.5) / (n - 1) as f64;
            let (chord, curve) = (table.envelope(t), sin2.envelope(t));
            if k < (n - 1) / 2 {
                assert!(chord > curve, "{k}: {chord} against {curve}");
            } else {
                assert!(chord < curve, "{k}: {chord} against {curve}");
            }
        }
        assert_eq!(table.envelope(t0), 0.0);
        assert_eq!(table.envelope(0.1), 0.0);
        assert_eq!(table.envelope(1.0), 1.0);
        let linear = Drive::table(vec![0.0, 0.5, 0.25, 1.0], 0.0, 1.0);
        assert_eq!(linear.envelope(0.25), 0.375);
        assert_eq!(linear.envelope(0.75), 0.4375);
        assert_eq!(linear.envelope(2.0), 1.0);
        assert_eq!(linear.envelope(-1.0), 0.0);
        assert_eq!(DriveShape::Table(vec![0.0, 1.0].into()).name(), "table");
        let c = Coupling::driven(1.0, 3.0, linear);
        assert_eq!(c.value(0.25), 1.75);
    }

    /// A table needs at least two finite samples.
    #[test]
    #[should_panic(expected = "DriveShape::table: at least two finite samples required")]
    fn table_needs_two_finite_samples() {
        DriveShape::table(vec![0.0, f64::NAN]);
    }
}
