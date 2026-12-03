//
// Project : QuYuan (曲院)
// File    : src/model/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the lattice Holstein model
//

//!
//! The lattice Holstein model (`docs/theory/migdal.md`, section 1): the
//! electrons of the k-space lattice coupled to one phonon branch of the
//! momentum `q` and the frequency `Omega_q` through the total density of
//! the cell, `H_ep = (1 / N) sum_q g_q X_q n_{-q}` with `X_q = b_q +
//! b^dag_{-q}`, and the coherent displacement of the `q = 0` mode
//! (section 2).
//!
//! *Remarks* : *Displacement*
//!
//! The displacement per cell obeys `x'' + Omega_0^2 x = - 2 Omega_0 g_0
//! n` with the equilibrium `x_0 = - 2 g_0 n_0 / Omega_0`; written for the
//! source `g_0 (t) n (t) - g_0 n_0` the deviation vanishes in an
//! undriven run. Both integrals use the Gregory weights of the solver
//! order, the start-up rows included, as `lattice::gregory_integral`.
//!

use std::cmp::Ordering;
use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::weights::Integrator;

use crate::greens::KPointIdx;
use crate::model::{Coupling, Lattice};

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

    /// A frequency is not positive.
    FrequencyNotPositive {
        /// The q point.
        q: usize,

        /// The frequency.
        omega: f64,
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

    /// The frequencies `Omega_q`, one per q point.
    omega: Vec<f64>,
}

impl Holstein {
    /// Assembles the model; `g` and `omega` have one entry per q point
    /// and every frequency is positive.
    pub fn new(
        lattice: Lattice,
        g: Vec<Coupling>,
        omega: Vec<f64>,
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
        for (q, &w) in omega.iter().enumerate() {
            if w.partial_cmp(&0.0) != Some(Ordering::Greater) {
                return Err(HolsteinError::FrequencyNotPositive { q, omega: w });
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
        self.g[q.0]
    }

    /// The frequency `Omega_q`.
    pub fn omega(&self, q: usize) -> f64 {
        self.omega[q]
    }

    /// The equilibrium displacement per cell, `x_0 = - 2 g_0 n_0 / Omega_0`
    /// (`g_0`, `Omega_0`: the `q = 0` mode, `n_0` the density per cell).
    pub fn equilibrium_displacement(&self, n0: f64) -> f64 {
        -2.0 * self.g_initial(0) * n0 / self.omega[0]
    }

    /// The displacement `x` and the momentum `p = x' / Omega_0` per cell at
    /// the library step `tstp` of the `q = 0` mode: `x_0` plus the
    /// deviation integrals of the theory document, section 2, by the
    /// Gregory weights of the order of `integ`; `source[j]` is the source
    /// `g_0 (t_j) n (t_j) - g_0 n_0` at the library steps `0..=tstp` (the
    /// steps after `tstp` may be missing), `h` the real time step.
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
        let w = self.omega[0];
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

    /// The model checks the lengths of the lists and the frequencies.
    #[test]
    fn definition_errors() {
        let lattice = ring(4, -1.0, 1.0);
        let g = |n: usize| vec![Coupling::constant(0.3); n];
        let w = |n: usize| vec![1.0; n];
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
            Holstein::new(lattice, g(4), vec![1.0, 0.0, 1.0, -1.0]).unwrap_err(),
            HolsteinError::FrequencyNotPositive { q: 1, omega: 0.0 }
        );
    }

    /// The displacement of a constant source is the closed form
    /// `x_0 - 2 s (1 - cos Omega t) / Omega`, `p = - 2 s sin Omega t / Omega`,
    /// to the truncation error of the order; a zero source leaves `x_0`.
    #[test]
    fn displacement_of_a_constant_source() {
        let model = Holstein::new(
            ring(2, 0.0, 0.0),
            vec![Coupling::constant(0.5); 2],
            vec![1.3; 2],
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
}
