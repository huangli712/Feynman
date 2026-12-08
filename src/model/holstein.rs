//
// Project : QuYuan (曲院)
// File    : src/model/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the lattice Holstein model
//

//!
//! The lattice Holstein model (`docs/theory/migdal.md`, section 1): the
//! electrons of the k-space lattice coupled to one phonon branch of the
//! momentum `q` and the frequency `Omega_q (t)` through the total density
//! of the cell, `H_ep = (1 / N) sum_q g_q X_q n_{-q}` with `X_q = b_q +
//! b^dag_{-q}`, and the coherent displacement of the `q = 0` mode
//! (section 2). The frequency is a coupling: constant, or driven with
//! `Omega_q (t) = Omega_{-q} (t) > 0` (section 3, the propagator
//! `Propagator`).
//!
//! *Remarks* : *Displacement*
//!
//! The displacement per cell obeys `x'' + Omega_0^2 x = - 2 Omega_0 g_0
//! n` with the equilibrium `x_0 = - 2 g_0 n_0 / Omega_0`; written for the
//! source `g_0 (t) n (t) - g_0 n_0` the deviation vanishes in an
//! undriven run (`displacement`). With a driven frequency the same
//! equation holds with `Omega_0 (t)` and the normalization `X = b +
//! b^dag` of the initial state (`displacement_driven`): the oscillator
//! starts from `x_0` at rest and is driven by the full source. Both
//! integrals use the Gregory weights of the solver order, the start-up
//! rows included, as `lattice::gregory_integral`.
//!

use std::cmp::Ordering;
use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::weights::Integrator;

use crate::greens::{KPointIdx, QPointIdx};
use crate::model::{Coupling, Drive, DriveShape, Lattice};

/// The tolerance of the sub-step doubling of the classical propagator:
/// the states of `sub` and `2 sub` sub-steps agree to this relative
/// difference.
const PROPAGATOR_TOLERANCE: f64 = 1e-13;

/// The largest number of sub-steps of a step of the classical
/// propagator.
const PROPAGATOR_MAX_SUB: usize = 1 << 12;

/// A problem of the definition of a Holstein lattice.
#[derive(Clone, Debug, PartialEq)]
pub enum HolsteinError {
    /// The couplings `g_q` have the wrong number of entries.
    CouplingCount {
        /// The number of q points.
        n: usize,

        /// The number of entries.
        len: usize,
    },

    /// The frequencies `Omega_q` have the wrong number of entries.
    FrequencyCount {
        /// The number of entries.
        len: usize,

        /// The number of q points.
        n: usize,
    },

    /// A frequency is not positive: its initial value, its value after
    /// the drive or a sample of a time-table drive.
    FrequencyNotPositive {
        /// The q point.
        q: usize,

        /// The frequency.
        omega: f64,
    },

    /// The frequency of a q point differs from the frequency of `-q`:
    /// `X_q = b_q + b^dag_{-q}` needs `Omega_q (t) = Omega_{-q} (t)`.
    FrequencyPair {
        /// The q point.
        q: usize,

        /// The q point `-q`.
        minus_q: usize,
    },
}

impl Display for HolsteinError {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            HolsteinError::CouplingCount { len, n } => {
                write!(f, "g has {len} entries, expected {n}")
            }

            HolsteinError::FrequencyCount { len, n } => {
                write!(f, "omega has {len} entries, expected {n}")
            }

            HolsteinError::FrequencyNotPositive { q, omega } => {
                write!(
                    f,
                    "omega at the q point {q} is {omega}, expected a positive frequency"
                )
            }

            HolsteinError::FrequencyPair { q, minus_q } => {
                write!(
                    f,
                    "omega at the q point {q} differs from the omega at the q point {minus_q} (-q); drive omega, or omega.{q} and omega.{minus_q} alike"
                )
            }
        }
    }
}

impl Error for HolsteinError {}

/// The lattice Holstein model.
#[derive(Clone, Debug, PartialEq)]
pub struct Holstein {
    /// The electrons.
    lattice: Lattice,

    /// The couplings `g_q (t)`, one per q point.
    g: Vec<Coupling>,

    /// The frequencies `Omega_q (t)`, one per q point; `Omega_q (t) =
    /// Omega_{-q} (t) > 0`.
    omega: Vec<Coupling>,
}

impl Holstein {
    /// Assembles the model; `g` and `omega` have one entry per q point,
    /// every frequency is positive at every time and the frequencies of
    /// the q points `q` and `-q` agree.
    pub fn new(
        lattice: Lattice,
        g: Vec<Coupling>,
        omega: Vec<Coupling>,
    ) -> Result<Holstein, HolsteinError> {
        let n = lattice.nk();
        if g.len() != n {
            return Err(HolsteinError::CouplingCount { len: g.len(), n });
        }
        if omega.len() != n {
            return Err(HolsteinError::FrequencyCount {
                len: omega.len(),
                n,
            });
        }
        for (q, w) in omega.iter().enumerate() {
            if let Some(omega) = first_non_positive(w) {
                return Err(HolsteinError::FrequencyNotPositive { q, omega });
            }
        }
        for q in 0..n {
            let minus_q = lattice.grid().opposite(QPointIdx(q)).0;
            if omega[q] != omega[minus_q] {
                return Err(HolsteinError::FrequencyPair { q, minus_q });
            }
        }
        Ok(Holstein { lattice, g, omega })
    }

    /// The electrons.
    pub fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// The number of q points.
    pub fn nq(&self) -> usize {
        self.lattice.nk()
    }

    /// The weight `1 / N` of a q point.
    pub fn weight(&self) -> f64 {
        self.lattice.weight()
    }

    /// The coupling `g_q (t)`.
    pub fn g_at(&self, q: usize, t: f64) -> f64 {
        self.g[q].value(t)
    }

    /// The coupling `g_q` of the initial state (`t <= 0`).
    pub fn g_initial(&self, q: usize) -> f64 {
        self.g[q].initial()
    }

    /// The coupling `g_q` by the q point index.
    pub fn coupling(&self, q: KPointIdx) -> Coupling {
        self.g[q.0].clone()
    }

    /// The frequency `Omega_q` of the initial state (`t <= 0`): the
    /// frequency of the thermal state, of the Matsubara component and of
    /// the normalization of `X_q`.
    pub fn omega_initial(&self, q: usize) -> f64 {
        self.omega[q].initial()
    }

    /// The frequency `Omega_q (t)`.
    pub fn omega_at(&self, q: usize, t: f64) -> f64 {
        self.omega[q].value(t)
    }

    /// The frequency `Omega_q` by the q point index.
    pub fn frequency(&self, q: KPointIdx) -> Coupling {
        self.omega[q.0].clone()
    }

    /// Whether a frequency is driven: the free propagator and the
    /// displacement take the time-dependent path (`Propagator`,
    /// `displacement_driven`); otherwise the closed forms of the
    /// constant frequency are used.
    pub fn omega_driven(&self) -> bool {
        self.omega.iter().any(|w| w.drive.is_some())
    }

    /// The equilibrium displacement per cell, `x_0 = - 2 g_0 n_0 / Omega_0`
    /// (`g_0`, `Omega_0`: the `q = 0` mode, `n_0` the density per cell).
    pub fn equilibrium_displacement(&self, n0: f64) -> f64 {
        -2.0 * self.g_initial(0) * n0 / self.omega_initial(0)
    }

    /// The displacement `x` and the momentum `p = x' / Omega_0` per cell at
    /// the library step `tstp` of the `q = 0` mode: `x_0` plus the
    /// deviation integrals of the theory document, section 2, by the
    /// Gregory weights of the order of `integ`; `source[j]` is the source
    /// `g_0 (t_j) n (t_j) - g_0 n_0` at the library steps `0..=tstp` (the
    /// steps after `tstp` may be missing), `h` the real time step. The
    /// closed forms of a frequency constant in time.
    pub fn displacement(
        &self,
        tstp: i64,
        source: &[f64],
        n0: f64,
        integ: &Integrator,
        h: f64,
    ) -> (f64, f64) {
        let last = tstp.min(source.len() as i64 - 1);
        assert!(
            last >= 0,
            "Holstein::displacement: the source of the step {tstp} is missing"
        );
        let w = self.omega_initial(0);
        // the start-up rows read the steps up to the order
        let n1 = last.max(integ.k);
        let (mut sx, mut sp) = (0.0, 0.0);
        for j in 0..=n1 {
            let weight = integ.giw.at(tstp as usize, j as usize) * source[j as usize];
            let dt = (tstp - j) as f64 * h;
            sx += weight * (w * dt).sin();
            sp += weight * (w * dt).cos();
        }
        let x = self.equilibrium_displacement(n0) - 2.0 * h * sx;
        (x, -2.0 * h * sp)
    }

    /// The classical propagator of the mode `q` on a grid with `nt`
    /// real-time steps of `hstep` (`Propagator`).
    ///
    /// # Panics
    ///
    /// Panics without a real-time step.
    pub fn propagator(&self, q: usize, nt: i64, hstep: f64) -> Propagator {
        assert!(nt >= 1, "Holstein::propagator: at least one real-time step");
        // the state (x, p) of the two fundamental solutions and the
        // response to a unit source, from rest
        let mut y = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0];
        let rhs = |t: f64, y: &[f64; 6]| -> [f64; 6] {
            let k = self.omega_at(q, t).powi(2);
            [y[1], -k * y[0], y[3], -k * y[2], y[5], -k * y[4] + 1.0]
        };
        let (mut row, mut derivative, mut response) = (
            Vec::with_capacity(nt as usize + 1),
            Vec::with_capacity(nt as usize + 1),
            Vec::with_capacity(nt as usize + 1),
        );
        let mut push = |y: &[f64; 6]| {
            row.push((y[0], y[2]));
            derivative.push((y[1], y[3]));
            response.push((y[4], y[5]));
        };
        push(&y);
        for step in 0..nt {
            let t = step as f64 * hstep;
            // the sub-steps double until the step with their halves agrees
            let mut sub = 1usize;
            loop {
                let coarse = rk4(&y, t, hstep, sub, &rhs);
                let fine = rk4(&y, t, hstep, 2 * sub, &rhs);
                let done = difference(&coarse, &fine) <= PROPAGATOR_TOLERANCE
                    || 2 * sub >= PROPAGATOR_MAX_SUB;
                if done {
                    y = fine;
                    break;
                }
                sub *= 2;
            }
            push(&y);
        }
        Propagator {
            row,
            derivative,
            response,
        }
    }

    /// The displacement `x` and the momentum `p = x' / Omega_0` per cell
    /// at the library step `tstp` of the `q = 0` mode for a driven
    /// frequency (`docs/theory/migdal.md`, section 3): the oscillator
    /// starts from the equilibrium `x_0` at rest and obeys `x'' +
    /// Omega_0 (t)^2 x = - 2 Omega_0 g_0 (t) n (t)` with the constant
    /// `Omega_0` of the initial state. The constant part `- 2 Omega_0 g_0
    /// n_0` of the source is the response `w` of the propagator; the
    /// deviation `source[j] = g_0 (t_j) n (t_j) - g_0 n_0` at the library
    /// steps `0..=tstp` is integrated by the Gregory weights of the order
    /// of `integ` on the kernel `v (t) u (s) - u (t) v (s)` of `prop`
    /// (the propagator of the mode on the grid of `h`).
    pub fn displacement_driven(
        &self,
        tstp: i64,
        source: &[f64],
        n0: f64,
        integ: &Integrator,
        h: f64,
        prop: &Propagator,
    ) -> (f64, f64) {
        let last = tstp.min(source.len() as i64 - 1);
        assert!(
            last >= 0,
            "Holstein::displacement_driven: the source of the step {tstp} is missing"
        );
        let w0 = self.omega_initial(0);
        let x0 = self.equilibrium_displacement(n0);
        // the constant part of the source, `- 2 Omega_0 g_0 n_0 = Omega_0^2 x_0`
        let constant = w0 * w0 * x0;
        let ((u, v), (du, dv), (w, dw)) =
            (prop.row(tstp), prop.derivative(tstp), prop.response(tstp));
        // the start-up rows read the steps up to the order
        let n1 = last.max(integ.k);
        let (mut sx, mut sp) = (0.0, 0.0);
        for j in 0..=n1 {
            let weight = integ.giw.at(tstp as usize, j as usize) * source[j as usize];
            let (uj, vj) = prop.row(j);
            sx += weight * w0 * (v * uj - u * vj);
            sp += weight * w0 * (dv * uj - du * vj);
        }
        (
            u * x0 + constant * w - 2.0 * h * sx,
            (du * x0 + constant * dw - 2.0 * h * sp) / w0,
        )
    }
}

/// The classical propagator of a mode on the real-time grid, for a
/// frequency that depends on time (`docs/theory/migdal.md`, section 3):
/// per library step the first row `(u, v)` of the propagator of
/// `x' = p`, `p' = - Omega (t)^2 x` (unit mass), its time derivatives
/// `(u', v')`, and the response `(w, w')` to a constant unit source.
#[derive(Clone, Debug, PartialEq)]
pub struct Propagator {
    /// `(u, v)` per library step `0..=nt`.
    row: Vec<(f64, f64)>,

    /// `(u', v')` per library step.
    derivative: Vec<(f64, f64)>,

    /// `(w, w')` per library step.
    response: Vec<(f64, f64)>,
}

impl Propagator {
    /// The first row `(u, v)` of the propagator at the library step
    /// `tstp`: `x (t) = u x (0) + v p (0)`.
    pub fn row(&self, tstp: i64) -> (f64, f64) {
        self.row[index(tstp, self.row.len())]
    }

    /// The time derivatives `(u', v')` at the library step `tstp`:
    /// `p (t) = u' x (0) + v' p (0)`.
    pub fn derivative(&self, tstp: i64) -> (f64, f64) {
        self.derivative[index(tstp, self.derivative.len())]
    }

    /// The response `(w, w')` to a constant unit source at the library
    /// step `tstp`: `w'' + Omega (t)^2 w = 1` from rest.
    pub fn response(&self, tstp: i64) -> (f64, f64) {
        self.response[index(tstp, self.response.len())]
    }
}

/// The position of the library step `tstp` in a per-step record of the
/// steps `0..=nt`.
fn index(tstp: i64, len: usize) -> usize {
    assert!(
        tstp >= 0 && (tstp as usize) < len,
        "Holstein: the library step {tstp} is not on the grid"
    );
    tstp as usize
}

/// The first value of a coupling that is not positive: its initial value,
/// its value after the drive or, for a time-table drive, a sample.
fn first_non_positive(c: &Coupling) -> Option<f64> {
    let positive = |x: f64| x.partial_cmp(&0.0) == Some(Ordering::Greater);
    if !positive(c.v0) {
        return Some(c.v0);
    }
    if !positive(c.v1) {
        return Some(c.v1);
    }
    match &c.drive {
        Some(Drive {
            shape: DriveShape::Table(samples),
            ..
        }) => samples
            .iter()
            .map(|&s| c.v0 + (c.v1 - c.v0) * s)
            .find(|&x| !positive(x)),
        _ => None,
    }
}

/// The largest difference of two states, each component relative to one
/// plus the magnitude of its reference.
fn difference(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs() / (1.0 + y.abs()))
        .fold(0.0f64, f64::max)
}

/// The state `y + s k`.
fn advance(y: &[f64; 6], k: &[f64; 6], s: f64) -> [f64; 6] {
    let mut out = *y;
    for (y, k) in out.iter_mut().zip(k) {
        *y += s * k;
    }
    out
}

/// The state after one step of `h` from `t` by the classical Runge-Kutta
/// of the order 4 with `sub` sub-steps; `rhs (t, y)` the derivative.
fn rk4(
    y: &[f64; 6],
    t: f64,
    h: f64,
    sub: usize,
    rhs: &impl Fn(f64, &[f64; 6]) -> [f64; 6],
) -> [f64; 6] {
    let dt = h / sub as f64;
    let mut y = *y;
    let mut t = t;
    for _ in 0..sub {
        let k1 = rhs(t, &y);
        let k2 = rhs(t + 0.5 * dt, &advance(&y, &k1, 0.5 * dt));
        let k3 = rhs(t + 0.5 * dt, &advance(&y, &k2, 0.5 * dt));
        let k4 = rhs(t + dt, &advance(&y, &k3, dt));
        for i in 0..6 {
            y[i] += dt / 6.0 * (k1[i] + 2.0 * (k2[i] + k3[i]) + k4[i]);
        }
        t += dt;
    }
    y
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::Term;

    /// A ring of `n` k points with the hopping `t` and no interaction.
    fn ring(n: usize, t: f64, mu: f64) -> Lattice {
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(t),
            }],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap()
    }

    /// The model checks the lengths of the lists, the frequencies at
    /// every time and the pairs `q`, `-q`; a self-inverse q point is
    /// driven alone, two others only alike.
    #[test]
    fn definition_errors() {
        let lattice = ring(4, -1.0, 1.0);
        let g = |n: usize| vec![Coupling::constant(0.3); n];
        let w = |n: usize| vec![Coupling::constant(1.0); n];
        assert!(Holstein::new(lattice.clone(), g(4), w(4)).is_ok());
        assert_eq!(
            Holstein::new(lattice.clone(), g(3), w(4)).unwrap_err(),
            HolsteinError::CouplingCount { len: 3, n: 4 }
        );
        assert_eq!(
            Holstein::new(lattice.clone(), g(4), w(2)).unwrap_err(),
            HolsteinError::FrequencyCount { len: 2, n: 4 }
        );
        assert_eq!(
            Holstein::new(lattice.clone(), g(4), vec![Coupling::constant(1.0); 3])
                .unwrap_err()
                .to_string(),
            "omega has 3 entries, expected 4"
        );
        let not_positive =
            |omega: Vec<Coupling>| Holstein::new(lattice.clone(), g(4), omega).unwrap_err();
        assert_eq!(
            not_positive(vec![
                Coupling::constant(1.0),
                Coupling::constant(0.0),
                Coupling::constant(1.0),
                Coupling::constant(-1.0)
            ]),
            HolsteinError::FrequencyNotPositive { q: 1, omega: 0.0 }
        );
        // after the drive
        assert_eq!(
            not_positive(vec![
                Coupling::constant(1.0),
                Coupling::driven(1.0, -0.5, Drive::step(0.0)),
                Coupling::constant(1.0),
                Coupling::constant(1.0)
            ]),
            HolsteinError::FrequencyNotPositive { q: 1, omega: -0.5 }
        );
        // a sample of a time-table drive: `1 + (2 - 1) (- 1) = 0`
        let table = Drive::ramp(DriveShape::Table(vec![0.5, -1.0, 1.0].into()), 0.0, 1.0);
        assert_eq!(
            not_positive(vec![
                Coupling::constant(1.0),
                Coupling::driven(1.0, 2.0, table),
                Coupling::constant(1.0),
                Coupling::constant(2.0)
            ]),
            HolsteinError::FrequencyNotPositive { q: 1, omega: 0.0 }
        );
        // the pairs: q = 1 and q = 3 are opposed, q = 2 is self-inverse
        let driven = Coupling::driven(1.0, 2.0, Drive::step(0.0));
        assert_eq!(
            not_positive(vec![
                Coupling::constant(1.0),
                driven.clone(),
                Coupling::constant(1.0),
                Coupling::constant(1.0)
            ]),
            HolsteinError::FrequencyPair { q: 1, minus_q: 3 }
        );
        let model = Holstein::new(
            lattice.clone(),
            g(4),
            vec![
                Coupling::constant(1.0),
                driven.clone(),
                driven.clone(),
                driven.clone(),
            ],
        )
        .unwrap();
        assert!(model.omega_driven());
        assert_eq!(model.omega_initial(1), 1.0);
        assert_eq!(model.omega_at(1, 0.5), 2.0);
        assert_eq!(model.frequency(KPointIdx(1)), driven);
        // the self-inverse q point alone
        assert!(
            Holstein::new(
                lattice.clone(),
                g(4),
                vec![
                    Coupling::constant(1.0),
                    Coupling::constant(1.0),
                    driven.clone(),
                    Coupling::constant(1.0)
                ]
            )
            .is_ok()
        );
        assert!(!Holstein::new(lattice, g(4), w(4)).unwrap().omega_driven());
    }

    /// The displacement of a constant source is the closed form
    /// `x_0 - 2 s (1 - cos Omega t) / Omega`, `p = - 2 s sin Omega t / Omega`,
    /// to the truncation error of the order; a zero source leaves `x_0`.
    #[test]
    fn displacement_of_a_constant_source() {
        let model = Holstein::new(
            ring(2, 0.0, 0.0),
            vec![Coupling::constant(0.5); 2],
            vec![Coupling::constant(1.3); 2],
        )
        .unwrap();
        let (w, n0, s) = (1.3, 0.7, 0.21);
        let x0 = -2.0 * 0.5 * n0 / w;
        let (h, nt) = (0.05, 40i64);
        let source = vec![s; nt as usize + 1];
        for order in [2i64, 4] {
            let integ = Integrator::new(order);
            let mut worst: f64 = 0.0;
            for tstp in 0..=nt {
                let (x, p) = model.displacement(tstp, &source, n0, &integ, h);
                let t = tstp as f64 * h;
                let want = (
                    x0 - 2.0 * s * (1.0 - (w * t).cos()) / w,
                    -2.0 * s * (w * t).sin() / w,
                );
                worst = worst.max((x - want.0).abs()).max((p - want.1).abs());
            }
            // the closed form at the rounding level up to the truncation
            // error of the start-up rows
            assert!(worst < 1e-6, "order {order}: {worst}");
        }
        let integ = Integrator::new(4);
        for tstp in 0..=nt {
            let (x, p) = model.displacement(tstp, &vec![0.0; nt as usize + 1], n0, &integ, h);
            assert!((x - x0).abs() < 1e-14 && p.abs() < 1e-14);
        }
    }

    /// Case V8 (a) of the v4 plan: the propagator of a constant frequency
    /// is the closed form `u = cos`, `v = sin / Omega`, `u' = - Omega sin`,
    /// `v' = cos`, `w = (1 - cos) / Omega^2`, `w' = sin / Omega`, to the
    /// tolerance of the sub-steps.
    #[test]
    fn propagator_of_a_constant_frequency() {
        let (w, h, nt) = (1.3f64, 0.05, 40i64);
        let model = Holstein::new(
            ring(2, 0.0, 0.0),
            vec![Coupling::constant(0.5); 2],
            vec![Coupling::constant(w); 2],
        )
        .unwrap();
        let prop = model.propagator(1, nt, h);
        let mut worst = 0.0f64;
        for tstp in 0..=nt {
            let t = tstp as f64 * h;
            let (c, s) = ((w * t).cos(), (w * t).sin());
            let want = [(c, s / w), (-w * s, c), ((1.0 - c) / (w * w), s / w)];
            let got = [prop.row(tstp), prop.derivative(tstp), prop.response(tstp)];
            for (g, w) in got.iter().zip(want) {
                worst = worst.max((g.0 - w.0).abs()).max((g.1 - w.1).abs());
            }
        }
        eprintln!("V8a: the propagator against the closed form: {worst:.3e}");
        assert!(worst <= 1e-12, "{worst:.3e}");
    }

    /// Case V8 (a) of the v4 plan: at a constant frequency the
    /// time-dependent path of the displacement (`displacement_driven`,
    /// the propagator and the full source) and the deviation form of the
    /// constant frequency (`displacement`) agree to the tolerance of the
    /// propagator, at both solver orders.
    #[test]
    fn driven_displacement_reduces_to_the_constant_one() {
        let (w, n0, s) = (1.3f64, 0.7, 0.21);
        let model = Holstein::new(
            ring(2, 0.0, 0.0),
            vec![Coupling::constant(0.5); 2],
            vec![Coupling::constant(w); 2],
        )
        .unwrap();
        let (h, nt) = (0.05, 40i64);
        // the deviation source of a constant source: `g (t) n (t) - g n0`
        let source = vec![s; nt as usize + 1];
        let prop = model.propagator(0, nt, h);
        for order in [2i64, 4] {
            let integ = Integrator::new(order);
            let mut worst = 0.0f64;
            for tstp in 0..=nt {
                let a = model.displacement(tstp, &source, n0, &integ, h);
                let b = model.displacement_driven(tstp, &source, n0, &integ, h, &prop);
                worst = worst.max((a.0 - b.0).abs()).max((a.1 - b.1).abs());
            }
            eprintln!(
                "V8a: the driven displacement against the deviation form, order {order}: {worst:.3e}"
            );
            assert!(worst <= 1e-12, "order {order}: {worst:.3e}");
        }
    }

    /// Case V8 (a) of the v4 plan: the quench of the frequency at a
    /// constant coupling and density moves the displacement from `x_0` to
    /// the closed form `x (t) = x_0 [Omega_0^2 + (Omega_1^2 - Omega_0^2)
    /// cos Omega_1 t] / Omega_1^2` (the new equilibrium `x_0 Omega_0^2 /
    /// Omega_1^2`, the normalization of `X` at the initial frequency) and
    /// the momentum `p = - x_0 (Omega_1^2 - Omega_0^2) sin Omega_1 t /
    /// (Omega_1 Omega_0)`.
    #[test]
    fn frequency_quench_moves_the_displacement() {
        let (w0, w1, g, n0) = (1.3f64, 0.9, 0.5, 0.7);
        let model = Holstein::new(
            ring(2, 0.0, 0.0),
            vec![Coupling::constant(g); 2],
            vec![Coupling::driven(w0, w1, Drive::step(0.0)); 2],
        )
        .unwrap();
        assert!(model.omega_driven());
        let (h, nt) = (0.05, 60i64);
        // a constant source: the deviation vanishes
        let source = vec![0.0; nt as usize + 1];
        let prop = model.propagator(0, nt, h);
        let integ = Integrator::new(4);
        let x0 = -2.0 * g * n0 / w0;
        let mut worst = 0.0f64;
        for tstp in 0..=nt {
            let (x, p) = model.displacement_driven(tstp, &source, n0, &integ, h, &prop);
            let t = tstp as f64 * h;
            let want = (
                x0 * (w0 * w0 + (w1 * w1 - w0 * w0) * (w1 * t).cos()) / (w1 * w1),
                -x0 * (w1 * w1 - w0 * w0) * (w1 * t).sin() / (w1 * w0),
            );
            worst = worst.max((x - want.0).abs()).max((p - want.1).abs());
        }
        eprintln!("V8a: the frequency quench against the closed form: {worst:.3e}");
        assert!(worst <= 1e-11, "{worst:.3e}");
    }
}
