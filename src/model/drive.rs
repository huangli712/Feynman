//
// Project : QuYuan (曲院)
// File    : src/model/drive.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the shapes of the time-dependent drives
//

//! The shapes of the time-dependent drives: a step, a linear ramp, a
//! smooth `sin^2` ramp, a `sin^2` pulse and a periodic train of `sin^2`
//! pulses. A drive is the envelope `s(t)` of one coupling,
//! `v(t) = v0 + (v1 - v0) s(t)`, with `s = 0` before the drive; the step
//! and the ramps end at `s = 1`, the pulse and the periodic train return
//! to `s = 0` (`v0`).

use std::f64::consts::PI;

/// Shape of the envelope between `t0` and `t1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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
}

impl DriveShape {
    /// The shape named `name` in a configuration file.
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

    /// The name of the shape in a configuration file.
    pub fn name(self) -> &'static str {
        match self {
            DriveShape::Step => "step",
            DriveShape::Linear => "linear",
            DriveShape::Sin2 => "sin2",
            DriveShape::Pulse => "pulse",
            DriveShape::Periodic => "periodic",
        }
    }
}

/// A drive of one coupling between the times `t0` and `t1`.
#[derive(Clone, Copy, Debug, PartialEq)]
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

    /// The envelope `s(t)`: `0` for `t <= t0`; `1` for `t >= t1` for the
    /// step and the ramps, the shape in between; the pulse returns to `0`
    /// for `t >= t1` and the periodic train repeats the pulse.
    pub fn envelope(&self, t: f64) -> f64 {
        match self.shape {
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
                    match self.shape {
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
        }
    }
}

/// A time-dependent coupling `v(t) = v0 + (v1 - v0) s(t)`: the initial
/// value `v0`, the final value `v1` and the drive in between.
#[derive(Clone, Copy, Debug, PartialEq)]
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
        match self.drive {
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
            let d = Drive::ramp(shape, t0, t1);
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
}
