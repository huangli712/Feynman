//
// Project : QuYuan (曲院)
// File    : src/driver/anderson.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Anderson acceleration of the Matsubara loop
//

//!
//! The Anderson acceleration of the fixed-point iteration of the Matsubara
//! loop of the driver (`solve.rs`).
//!
//! *Remarks* : *Algorithm*
//!
//! The loop iterates `x <- g(x)` with the residual `f(x) = g(x) - x` and
//! the base mixing `beta`: the plain step is `x + beta f(x)`. The
//! acceleration of Walker and Ni (type II) keeps the inputs `x_i` and the
//! residuals `f_i` of the last `memory` iterations and takes
//!
//! ```math
//! x + \beta f - \sum_i \gamma_i \left[ (x_i - x) + \beta (f_i - f) \right],
//! ```
//!
//! where `gamma` minimizes `|f - \sum_i \gamma_i (f_i - f)|`: the plain
//! step corrected by the best linear combination of the differences of
//! the stored iterations, an affine combination of their plain steps (the
//! weights sum to one). The small normal equations are solved by Gaussian
//! elimination with partial pivoting; a singular system leaves the plain
//! step. The convergence test of the loop is unchanged, the residual of
//! the plain iterate, so the accepted solution never depends on the
//! acceleration. With `memory = 0` the step is always the plain one, the
//! linear mixing `g_new = mix * g_solved + (1 - mix) * g_old` of appendix
//! C.2.
//!
//! *Remarks* : *Linear Mixing*
//!
//! The linear mixing approaches a fixed point at the rate `1 - mix` at
//! best (the iterate moves a fraction `mix` of the way however good the
//! new solution is), and it cannot reach a fixed point that is unstable
//! in a direction of the map, such as the spin-symmetric Hartree-Fock
//! solution of a Kanamori atom: a perturbation along that direction grows
//! by `1 - mix + mix * gain` per iteration. The acceleration removes
//! both limits.
//!

use kadanoffbaym::complex::Complex;

/// The Anderson acceleration of a fixed-point iteration on flat vectors.
pub(crate) struct Anderson {
    /// The inputs `x_i` of the stored iterations, newest first.
    xs: Vec<Vec<Complex>>,

    /// The residuals `f_i` of the stored iterations, newest first.
    fs: Vec<Vec<Complex>>,

    /// The number of stored iterations; `0` keeps the plain step.
    memory: usize,
}

impl Anderson {
    /// An accelerator that remembers `memory` iterations.
    pub(crate) fn new(memory: usize) -> Anderson {
        Anderson {
            xs: Vec::new(),
            fs: Vec::new(),
            memory,
        }
    }

    /// The next iterate for the input `x` and its residual `f = g(x) - x`
    /// with the base mixing `beta`; the pair `(x, f)` enters the history.
    pub(crate) fn next(&mut self, x: &[Complex], f: &[Complex], beta: f64) -> Vec<Complex> {
        let plain = plain_step(x, f, beta);
        let out = if self.memory == 0 || self.xs.is_empty() {
            plain
        } else {
            accelerated_step(x, f, &self.xs, &self.fs, beta).unwrap_or(plain)
        };
        if self.memory > 0 {
            self.xs.insert(0, x.to_vec());
            self.fs.insert(0, f.to_vec());
            self.xs.truncate(self.memory);
            self.fs.truncate(self.memory);
        }
        out
    }
}

/// The plain step `x + beta f`.
fn plain_step(x: &[Complex], f: &[Complex], beta: f64) -> Vec<Complex> {
    let w = Complex::new(beta, 0.0);
    x.iter().zip(f).map(|(a, b)| *a + w * *b).collect()
}

/// The real inner product `Re <a, b>`.
fn dot(a: &[Complex], b: &[Complex]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(p, q)| p.re * q.re + p.im * q.im)
        .sum()
}

/// The accelerated step from the histories `xs` and `fs` (newest first);
/// `None` when the normal equations are singular or the step is not
/// finite.
fn accelerated_step(
    x: &[Complex],
    f: &[Complex],
    xs: &[Vec<Complex>],
    fs: &[Vec<Complex>],
    beta: f64,
) -> Option<Vec<Complex>> {
    let m = xs.len();
    let df: Vec<Vec<Complex>> = fs
        .iter()
        .map(|fi| fi.iter().zip(f).map(|(a, b)| *a - *b).collect())
        .collect();
    let mut normal = vec![vec![0.0; m]; m];
    let mut rhs = vec![0.0; m];
    for i in 0..m {
        for j in 0..m {
            normal[i][j] = dot(&df[i], &df[j]);
        }
        rhs[i] = dot(&df[i], f);
    }
    let gamma = solve(&mut normal, &rhs)?;
    let w = Complex::new(beta, 0.0);
    let mut out = plain_step(x, f, beta);
    for (c, (xi, di)) in gamma.iter().zip(xs.iter().zip(&df)) {
        let c = Complex::new(*c, 0.0);
        for q in 0..out.len() {
            out[q] -= c * ((xi[q] - x[q]) + w * di[q]);
        }
    }
    out.iter()
        .all(|z| z.re.is_finite() && z.im.is_finite())
        .then_some(out)
}

/// `a x = b` by Gaussian elimination with partial pivoting; `None` when
/// `a` is singular or the solution is not finite.
fn solve(a: &mut [Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let scale = a
        .iter()
        .flat_map(|row| row.iter())
        .fold(0.0f64, |s, v| s.max(v.abs()));
    if scale == 0.0 {
        return None;
    }
    let mut x = b.to_vec();
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col].abs() <= 1e-14 * scale {
            return None;
        }
        a.swap(col, pivot);
        x.swap(col, pivot);
        for row in (col + 1)..n {
            let (head, tail) = a.split_at_mut(row);
            let factor = tail[0][col] / head[col][col];
            let (pivot_row, this_row) = (&head[col], &mut tail[0]);
            for (v, p) in this_row.iter_mut().zip(pivot_row).skip(col) {
                *v -= factor * *p;
            }
            x[row] -= factor * x[col];
        }
    }
    for row in (0..n).rev() {
        for c in (row + 1)..n {
            x[row] -= a[row][c] * x[c];
        }
        x[row] /= a[row][row];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The affine map `g(x) = a x + b` with the real matrix `a` (row
    /// major).
    fn affine(a: &[f64], b: &[f64]) -> impl Fn(&[Complex]) -> Vec<Complex> {
        let n = b.len();
        move |x: &[Complex]| {
            (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| Complex::new(a[i * n + j], 0.0) * x[j])
                        .fold(Complex::new(b[i], 0.0), |s, z| s + z)
                })
                .collect()
        }
    }

    /// A real vector as complex numbers.
    fn real(v: &[f64]) -> Vec<Complex> {
        v.iter().map(|&x| Complex::new(x, 0.0)).collect()
    }

    /// Iterates `x <- g(x)` from `x0` with the accelerator of `memory`
    /// and the base mixing `beta` until every element of the residual is
    /// below `1e-13`: the number of steps and the last iterate, `None`
    /// after `limit` steps.
    fn iterate(
        memory: usize,
        beta: f64,
        g: &impl Fn(&[Complex]) -> Vec<Complex>,
        x0: &[Complex],
        limit: usize,
    ) -> Option<(usize, Vec<Complex>)> {
        let mut accelerator = Anderson::new(memory);
        let mut x = x0.to_vec();
        for steps in 0..limit {
            let f: Vec<Complex> = g(&x).iter().zip(&x).map(|(a, b)| *a - *b).collect();
            if f.iter().all(|z| z.abs() < 1e-13) {
                return Some((steps, x));
            }
            x = accelerator.next(&x, &f, beta);
        }
        None
    }

    /// The largest absolute element.
    fn sup(v: &[Complex]) -> f64 {
        v.iter().map(|z| z.abs()).fold(0.0, f64::max)
    }

    /// Without memory the step is the linear mixing `x + beta f`.
    #[test]
    fn memory_zero_is_the_linear_mixing() {
        let x = real(&[0.3, -0.7]);
        let f = real(&[0.5, 0.2]);
        let got = Anderson::new(0).next(&x, &f, 0.25);
        let want = real(&[0.425, -0.65]);
        assert_eq!(got.len(), want.len());
        assert!(got.iter().zip(&want).all(|(p, q)| (*p - *q).abs() <= 1e-15));
    }

    /// The gains of the symmetric Hartree-Fock solution of the Kanamori
    /// atom: the linear mixing at `0.5` never converges (the symmetric
    /// mode oscillates, the spin mode grows), the acceleration reaches
    /// the fixed point `x = a x + b` in a few steps.
    #[test]
    fn unstable_and_oscillating_modes_converge() {
        let (a, b) = (
            [-4.9, 0.0, 0.0, 0.0, 2.7, 0.0, 0.0, 0.0, 0.1],
            [0.3, -0.2, 0.7],
        );
        let g = affine(&a, &b);
        assert!(iterate(0, 0.5, &g, &real(&[1.0, 1.0, 1.0]), 500).is_none());
        let (steps, x) =
            iterate(5, 0.5, &g, &real(&[1.0, 1.0, 1.0]), 100).expect("the acceleration converges");
        assert!(steps <= 8, "{steps} steps");
        let fixed: Vec<Complex> = (0..3)
            .map(|i| Complex::new(b[i] / (1.0 - a[i * 3 + i]), 0.0))
            .collect();
        let difference = x
            .iter()
            .zip(&fixed)
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max);
        assert!(difference <= 1e-12, "{difference:.3e}");
    }

    /// A non-normal affine map in three dimensions is solved by the
    /// acceleration with the memory three in `3 + 1` steps.
    #[test]
    fn an_affine_map_is_solved_in_dimension_plus_one_steps() {
        let a = [0.3, 0.2, -0.1, -0.4, 0.1, 0.3, 0.2, 0.5, -0.2];
        let b = [0.5, -0.3, 0.1];
        let g = affine(&a, &b);
        let (steps, x) =
            iterate(3, 0.5, &g, &real(&[1.0, -1.0, 0.5]), 50).expect("the acceleration converges");
        assert!(steps <= 4, "{steps} steps");
        let residual: Vec<Complex> = g(&x).iter().zip(&x).map(|(p, q)| *p - *q).collect();
        assert!(sup(&residual) <= 1e-13);
    }

    /// Two equal history entries make the normal equations singular: the
    /// plain step.
    #[test]
    fn singular_history_leaves_the_plain_step() {
        let (x, f) = (real(&[0.3, -0.7]), real(&[0.5, 0.2]));
        let mut accelerator = Anderson::new(5);
        let _ = accelerator.next(&x, &f, 0.5);
        let got = accelerator.next(&x, &f, 0.5);
        assert_eq!(got, plain_step(&x, &f, 0.5));
    }

    /// Complex maps converge to the fixed point as well.
    #[test]
    fn complex_maps_converge() {
        let b = [Complex::new(1.0, 2.0), Complex::new(0.0, -0.3)];
        let g = |x: &[Complex]| -> Vec<Complex> {
            x.iter()
                .zip(b.iter())
                .map(|(z, c)| Complex::new(0.0, 0.5) * *z + *c)
                .collect()
        };
        let (steps, x) = iterate(2, 0.5, &g, &real(&[1.0, 1.0]), 50).expect("converges");
        assert!(steps <= 6, "{steps} steps");
        let one = Complex::new(1.0, 0.0);
        let fixed: Vec<Complex> = b
            .iter()
            .map(|c| *c / (one - Complex::new(0.0, 0.5)))
            .collect();
        let difference = x
            .iter()
            .zip(&fixed)
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max);
        assert!(difference <= 1e-12, "{difference:.3e}");
    }
}
