//
// Project : QuYuan (曲院)
// File    : src/model/probe.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the probe of the conserving optical response
//

//! The probe of the conserving optical response
//! (`docs/theory/optical.md`, section 12): the vector potential of the
//! Peierls phase takes a second direction, the Cartesian axis of the
//! observed current.

/// The vector potential of one step of the Peierls phase: `a` along the
/// direction of the field of the model and `b` along the Cartesian axis
/// `axis` of the probe. The phases are `k . d - a (axis_f . d) - b d_x` on
/// a lattice and `- a (axis_f . D_ij) - b D_ij,x` on a cluster, `axis_f`
/// the direction of the field: a probe `b` shifts the momentum by `b`
/// along its axis. Without a probe (`b = 0`) the phase is the one of the
/// model, bit for bit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Potential {
    /// Along the direction of the field of the model.
    pub a: f64,

    /// Along the Cartesian axis `axis`; zero without a probe.
    pub b: f64,

    /// The Cartesian axis of the probe.
    pub axis: usize,
}

impl Potential {
    /// The potential `a` along the direction of the field, without a
    /// probe.
    pub fn field(a: f64) -> Potential {
        Potential { a, b: 0.0, axis: 0 }
    }
}

/// The history of the probe on the KB steps: its Cartesian axis and its
/// vector potential on the steps, zero in the Matsubara slot and before
/// the source step.
#[derive(Clone, Debug, PartialEq)]
pub struct Probe {
    /// The Cartesian axis `x` of the observed current.
    pub axis: usize,

    /// The vector potential `b` on the KB steps, the Matsubara slot first:
    /// the library step `n` is the entry `n + 1`.
    pub values: Vec<f64>,
}

impl Probe {
    /// The step of the amplitude `amplitude` switched on at the source
    /// step `s` on a grid of `nt` library steps: zero up to the library
    /// step `s - 1` and `amplitude` from the step `s` on (`t_n = n h`).
    pub fn step(axis: usize, s: i64, amplitude: f64, nt: i64) -> Probe {
        assert!(
            s >= 0,
            "Probe::step: the source step is at least zero, got {s}"
        );
        let mut values = vec![0.0; nt as usize + 2];
        for value in values.iter_mut().skip(s as usize + 1) {
            *value = amplitude;
        }
        Probe { axis, values }
    }
}

/// The potential of the library step `tstp` of a grid: `a` is `a_field`
/// on the KB steps (zero when empty) and `b` the history of the probe on
/// the same steps; without a probe the field alone, bit for bit.
pub fn potential_at(a_field: &[f64], tstp: i64, probe: Option<&Probe>) -> Potential {
    let a = a_field.first().map_or(0.0, |_| a_field[tstp as usize + 1]);
    probe.map_or(Potential::field(a), |probe| Potential {
        a,
        b: probe.values[tstp as usize + 1],
        axis: probe.axis,
    })
}
