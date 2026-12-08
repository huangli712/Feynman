//
// Project : QuYuan (曲院)
// File    : src/driver/residual.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : equation residuals of the Dyson and VIE2 solutions, formed
//           with the public derivatives and convolutions of the library
//

//!
//! The residuals of the discrete equations of the library solvers,
//! evaluated with the public derivatives and convolutions of
//! `kadanoffbaym`. Every residual is the largest absolute element of one
//! equation, on one block.
//!
//! *Remarks* : *Dyson residuals*
//!
//! With `H(t) = h_eff(t) - mu` the solvers of the library discretize
//!
//! ```math
//! i \partial_t G^R = H G^R + [\Sigma^R * G^R], \quad
//! i \partial_t G^{\rceil} = H G^{\rceil} + [\Sigma * G]^{\rceil}, \quad
//! i \partial_t G^{<} = H G^{<} + [\Sigma * G]^{<},
//! ```
//!
//! where the lesser convolution sums the retarded-lesser, the lesser-
//! advanced and the two mixed terms, formed as the solvers of the library
//! form it: the partial convolutions with the diagonal blocks taken
//! directly, without the start-up substitution of
//! `incr_convolution_less` (the two agree only for an anti-Hermitian
//! diagonal block, which a kernel of a self-consistent loop satisfies
//! only up to its truncation error). The start-up rows use the polynomial
//! differentiation of order `k`, the propagation rows the backward
//! differentiation of order `k + 1`. The retarded propagation row is
//! solved by marching backward in `t'`: its interior columns satisfy the
//! right equation with the backward differentiation in `t'`, its `k`
//! innermost columns the right equation with the polynomial
//! differentiation. Each piece below uses the stencil of the solver that
//! produced it, so the residual of a library solution sits at the
//! round-off level. Two pieces are not covered and are reported only:
//!
//! * the Matsubara component: its residual depends on the Matsubara
//!   solver (the Fourier method solves in the frequency domain);
//! * the lesser component of the start-up block: the library produces it
//!   by a bootstrap that is not the equation above for orders >= 3.
//!
//! *Remarks* : *VIE2 residuals*
//!
//! The VIE2 reads `[1 + F] * X = Q`, equivalently `X + X * F^{cc} = Q`.
//! The start-up retarded rows are solved in the left form, the
//! propagation retarded row in the right form; the left-mixing and lesser
//! components use the left form. The lesser start-up block is not
//! covered, as above.
//!
//! The Matsubara component alone, `vie2_mat_residual`, is the convergence
//! check of the auxiliary solves of the approximations: `solve_vie2_mat`
//! solves them with the fixed-point solver of the library and repeats the
//! solve with more corrections while the residual exceeds the threshold.
//!

use kadanoffbaym::base::MatsubaraMethod;
use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, MatComp, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::convolution::{
    conv_mat, incr_convolution_less_adv, incr_convolution_lmix, incr_convolution_lmix_rmix,
    incr_convolution_ret, incr_convolution_ret_less,
};
use kadanoffbaym::equilibrium::from_ham_mat;
use kadanoffbaym::math::{deriv1_element, deriv1_lmix};
use kadanoffbaym::vie2::vie2_mat;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};

/// The real-time rows a residual covers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rows {
    /// The Matsubara component only.
    Matsubara,

    /// The start-up block, library steps `0..=k`.
    Start,

    /// One propagation step `n`, a library step `> k`.
    Step(i64),

    /// Every real-time step: a diagnostic over the whole contour.
    All,
}

/// Residuals of the Dyson equation, each the largest absolute element of
/// one equation over the rows of [`Rows`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DysonResidual {
    /// Matsubara component, `max |F * G + G - G0|` with `F = -G0 * Sigma`;
    /// it depends on the Matsubara solver (report only).
    pub mat: f64,

    /// Retarded component: the left equation of the start-up rows and the
    /// right equation of the propagation rows, `j < n`.
    pub ret: f64,

    /// Left-mixing rows `n >= 1`.
    pub lmix: f64,

    /// Lesser component of the propagation columns, rows `1..=n`.
    pub less: f64,

    /// Lesser component of the start-up block against the left equation,
    /// which the library bootstrap does not enforce for orders >= 3
    /// (report only).
    pub less_start: f64,

    /// Equal-time and contour-start relations: `G^R(n,n) = -i`,
    /// `G^{<}(0,n) = -G^{\rceil}(n,0)^{\dagger}` and
    /// `G^{\rceil}(0,\tau) = i \xi G^M(\beta - \tau)`.
    pub boundary: f64,
}

impl DysonResidual {
    /// The residual of the real-time equations: the largest of the
    /// retarded, left-mixing, lesser and boundary residuals. The
    /// Matsubara component and the lesser start-up block are not solved
    /// equations and are reported apart.
    pub fn equation(&self) -> f64 {
        self.ret.max(self.lmix).max(self.less).max(self.boundary)
    }
}

/// Residuals of the VIE2, each the largest absolute element of one
/// equation over the rows of [`Rows`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vie2Residual {
    /// Matsubara component, `max |X + F * X - Q|`.
    pub mat: f64,

    /// Retarded component: the left form on the start-up rows, the right
    /// form `X + X * F^{cc} = Q` on the propagation rows, `j < n`.
    pub ret: f64,

    /// Left-mixing rows.
    pub lmix: f64,

    /// Lesser component of the propagation columns, rows `0..<n`; the
    /// start-up block is not covered.
    pub less: f64,
}

/// The lesser convolution `[a * b]^<` on the column `n`, formed as the
/// Dyson and VIE2 solvers of the library form it: the retarded-lesser
/// and lesser-advanced partials with the diagonal blocks taken directly
/// (the solvers apply no start-up substitution) and the mixed partial.
#[allow(clippy::too_many_arguments)]
fn less_convolution(
    n: i64,
    conv: &mut ContourGreen,
    a: &ContourGreen,
    acc: &ContourGreen,
    b: &ContourGreen,
    bcc: &ContourGreen,
    integ: &Integrator,
    beta: f64,
    hstep: f64,
) {
    incr_convolution_ret_less(
        n,
        conv,
        a,
        acc,
        None,
        b,
        bcc,
        integ,
        beta,
        hstep,
        Complex::ONE,
    );
    incr_convolution_less_adv(n, conv, a, acc, None, b, bcc, integ, hstep, Complex::ONE);
    incr_convolution_lmix_rmix(
        n,
        conv,
        a,
        acc,
        None,
        b,
        bcc,
        integ,
        beta,
        hstep,
        Complex::ONE,
    );
}

/// Largest absolute element of `a - b - c`.
fn residual(a: &[Complex], b: &[Complex], c: &[Complex]) -> f64 {
    a.iter()
        .zip(b)
        .zip(c)
        .map(|((x, y), z)| *x - *y - *z)
        .map(|z| z.abs())
        .fold(0.0, f64::max)
}

/// Largest absolute element of `a + b - c`.
fn sum_residual(a: &[Complex], b: &[Complex], c: &[Complex]) -> f64 {
    a.iter()
        .zip(b)
        .zip(c)
        .map(|((x, y), z)| *x + *y - *z)
        .map(|z| z.abs())
        .fold(0.0, f64::max)
}

/// Largest absolute element of `a + b`.
fn sum_abs(a: &[Complex], b: &[Complex]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| *x + *y)
        .map(|z| z.abs())
        .fold(0.0, f64::max)
}

/// `h(t) - mu` as a dense block.
fn shifted(h: &TimeFunction, t: i64, mu: f64) -> DenseMat {
    let d = h.size1;
    let mut m = DenseMat::from_slice(d, d, h.block(t));
    for i in 0..d {
        m.set(i, i, m.get(i, i) - Complex::new(mu, 0.0));
    }
    m
}

/// `(i / hstep) sum_l w_l G(n, j + l)`: the backward differentiation in
/// `t'` of the retarded row `n` at the column `j`.
fn right_derivative(g: &ContourGreen, n: i64, j: i64, weights: &[f64], hstep: f64) -> Vec<Complex> {
    let d = g.size1;
    let mut deriv = vec![Complex::ZERO; d * d];
    for (l, w) in weights.iter().enumerate() {
        let w = Complex::new(0.0, w / hstep);
        for (a, s) in deriv.iter_mut().zip(g.ret_raw_block(n, j + l as i64)) {
            *a += *s * w;
        }
    }
    deriv
}

/// The real-time steps covered by `rows`, and whether the start-up block
/// is among them.
fn steps(rows: Rows, k: i64, nt: i64) -> (Vec<i64>, bool) {
    match rows {
        Rows::Matsubara => (Vec::new(), false),
        Rows::Start => ((0..=k).collect(), true),
        Rows::Step(n) => {
            assert!(
                n > k,
                "Rows::Step: the step {n} must be larger than k = {k}"
            );
            assert!(
                n <= nt,
                "Rows::Step: the step {n} must not exceed nt = {nt}"
            );
            (vec![n], false)
        }
        Rows::All => ((0..=nt).collect(), true),
    }
}

/// Residuals of the Dyson equation `(g, sigma)` on the rows of `rows`.
///
/// `g` is the solution, `sigma` the self-energy, `mu` the chemical
/// potential, `h` the effective Hamiltonian `h_eff(t)`, `integ` the
/// integrator (its order `k` is the solver order), `beta` the inverse
/// temperature and `hstep` the real time step. `g` and `sigma` are one
/// square block each and are their own Hermitian conjugate partners.
#[allow(clippy::too_many_arguments)]
pub fn dyson_residual(
    rows: Rows,
    g: &ContourGreen,
    sigma: &ContourGreen,
    mu: f64,
    h: &TimeFunction,
    integ: &Integrator,
    beta: f64,
    hstep: f64,
) -> DysonResidual {
    let k = integ.k;
    let (nt, ntau, d) = (g.nt as i64, g.ntau as i64, g.size1);
    let (steps, with_start) = steps(rows, k, nt);
    let contour = Contour::new(nt, ntau, d as i64, d as i64, nt as f64 * hstep, beta);
    let mut dg = ContourGreen::new(&contour, g.sign, Complex::ZERO);
    let mut conv = ContourGreen::new(&contour, g.sign, Complex::ZERO);
    let one = Complex::ONE;

    // matsubara: F = -G0 * Sigma, R = F * G + G - G0
    let mut g0 = MatComp::new(g.ntau, d, d, Complex::ZERO);
    from_ham_mat(&mut g0, mu, h, beta, g.sign);
    let mut f = MatComp::new(g.ntau, d, d, Complex::ZERO);
    conv_mat(&mut f, &g0, &sigma.mat, integ, beta, g.sign);
    f.smul(Complex::new(-1.0, 0.0));
    let mut fg = MatComp::new(g.ntau, d, d, Complex::ZERO);
    conv_mat(&mut fg, &f, &g.mat, integ, beta, g.sign);

    let mut r = DysonResidual {
        mat: 0.0,
        ret: 0.0,
        lmix: 0.0,
        less: 0.0,
        less_start: 0.0,
        boundary: 0.0,
    };
    r.mat = sum_residual(fg.raw(), g.mat.raw(), g0.raw());

    for &n in &steps {
        // retarded: the start-up rows in the left equation
        if (1..=k).contains(&n) {
            conv.set_zero();
            incr_convolution_ret(n, &mut conv, sigma, sigma, None, g, g, integ, hstep, one);
            let hn = shifted(h, n, mu);
            for j in 0..n {
                dg.set_zero();
                deriv1_element(n, j, &mut dg, g, Some(g), integ, hstep);
                let want = hn.mat_mul(&DenseMat::from_slice(d, d, g.ret_raw_block(n, j)));
                r.ret = r.ret.max(residual(
                    dg.ret_raw_block(n, j),
                    want.raw(),
                    conv.ret_raw_block(n, j),
                ));
            }
        }
        // retarded: a propagation row in the right equation; the interior
        // columns use the backward differentiation in t', the innermost k
        // columns the polynomial differentiation
        if n > k {
            conv.set_zero();
            incr_convolution_ret(n, &mut conv, g, g, None, sigma, sigma, integ, hstep, one);
            let bdw: Vec<f64> = (0..=k + 1).map(|p| integ.bdw.at(p as usize)).collect();
            for j in 0..=n - k - 1 {
                let deriv = right_derivative(g, n, j, &bdw, hstep);
                let want = DenseMat::from_slice(d, d, g.ret_raw_block(n, j))
                    .mat_mul(&shifted(h, j, mu).adjoint());
                r.ret = r
                    .ret
                    .max(residual(&deriv, want.raw(), conv.ret_raw_block(n, j)));
            }
            for q in 1..=k {
                let mut deriv = vec![Complex::ZERO; d * d];
                for l in 0..=k {
                    let w = Complex::new(0.0, integ.pdw.at(q as usize, l as usize) / hstep);
                    for (a, s) in deriv.iter_mut().zip(g.ret_raw_block(n, n - l)) {
                        *a += *s * w;
                    }
                }
                let want = DenseMat::from_slice(d, d, g.ret_raw_block(n, n - q)).mat_mul(&shifted(
                    h,
                    n - q,
                    mu,
                ));
                r.ret = r
                    .ret
                    .max(residual(&deriv, want.raw(), conv.ret_raw_block(n, n - q)));
            }
        }

        // left-mixing rows
        if n >= 1 {
            dg.set_zero();
            deriv1_lmix(n, &mut dg, g, integ, hstep);
            conv.set_zero();
            incr_convolution_lmix(
                n, &mut conv, sigma, sigma, None, g, g, integ, beta, hstep, one,
            );
            let hn = shifted(h, n, mu);
            for m in 0..=ntau {
                let want = hn.mat_mul(&DenseMat::from_slice(d, d, g.lmix_raw_block(n, m)));
                r.lmix = r.lmix.max(residual(
                    dg.lmix_raw_block(n, m),
                    want.raw(),
                    conv.lmix_raw_block(n, m),
                ));
            }
        }

        // lesser: the left equation; the propagation columns are covered,
        // the start-up columns only reported
        if n >= 1 {
            conv.set_zero();
            less_convolution(n, &mut conv, sigma, sigma, g, g, integ, beta, hstep);
            for i in 1..=n {
                dg.set_zero();
                deriv1_element(i, n, &mut dg, g, Some(g), integ, hstep);
                let want =
                    shifted(h, i, mu).mat_mul(&DenseMat::from_slice(d, d, g.less_raw_block(i, n)));
                let e = residual(
                    dg.less_raw_block(i, n),
                    want.raw(),
                    conv.less_raw_block(i, n),
                );
                if n <= k {
                    r.less_start = r.less_start.max(e);
                } else {
                    r.less = r.less.max(e);
                }
            }
        }

        // equal-time and contour-start relations of the row
        for a in 0..d {
            r.boundary = r
                .boundary
                .max((g.get_ret(n, n, a, a) - Complex::new(0.0, -1.0)).abs());
        }
        let lmix_n0 = DenseMat::from_slice(d, d, g.lmix_raw_block(n, 0)).adjoint();
        r.boundary = r
            .boundary
            .max(sum_abs(g.less_raw_block(0, n), lmix_n0.raw()));
    }
    if with_start {
        // the initial row of the left-mixing component
        let xi = Complex::new(0.0, g.sign.as_i64() as f64);
        for m in 0..=ntau {
            let want: Vec<Complex> = g.mat_raw_block(ntau - m).iter().map(|z| xi * *z).collect();
            r.boundary = r.boundary.max(residual(
                g.lmix_raw_block(0, m),
                &want,
                &vec![Complex::ZERO; d * d],
            ));
        }
    }
    r
}

/// The equation residual of the Dyson equation `(g, sigma)` on the rows
/// of `rows` over every block of the sets: the largest
/// equation residual of the blocks. `h_eff` holds the effective
/// Hamiltonian the approximation wrote last.
pub fn equation_residual(
    ctx: &SolverContext,
    rows: Rows,
    g: &GreenSet,
    sigma: &GreenSet,
    h_eff: &HamiltonianSet,
) -> f64 {
    g.as_slice()
        .iter()
        .zip(sigma.as_slice())
        .zip(h_eff.as_slice())
        .map(|((g, sigma), h)| {
            dyson_residual(
                rows,
                g,
                sigma,
                ctx.mu,
                h,
                ctx.integ,
                ctx.contour.beta,
                ctx.hstep(),
            )
            .equation()
        })
        .fold(0.0, f64::max)
}

/// Residuals of the VIE2 `(x, f, fcc, q)` on the rows of `rows`.
///
/// `x` is the solution, `f` the kernel `F`, `fcc` its Hermitian conjugate
/// partner, `q` the source `Q`, `integ` the integrator (its order `k` is
/// the solver order), `beta` the inverse temperature and `hstep` the real
/// time step. `x` is its own Hermitian conjugate partner.
#[allow(clippy::too_many_arguments)]
pub fn vie2_residual(
    rows: Rows,
    x: &ContourGreen,
    f: &ContourGreen,
    fcc: &ContourGreen,
    q: &ContourGreen,
    integ: &Integrator,
    beta: f64,
    hstep: f64,
) -> Vie2Residual {
    let k = integ.k;
    let (nt, ntau, d) = (x.nt as i64, x.ntau as i64, x.size1);
    let (steps, _) = steps(rows, k, nt);
    let contour = Contour::new(nt, ntau, d as i64, d as i64, nt as f64 * hstep, beta);
    let mut conv = ContourGreen::new(&contour, x.sign, Complex::ZERO);
    let one = Complex::ONE;

    // matsubara: X + F * X - Q
    let mut fx = MatComp::new(x.ntau, d, d, Complex::ZERO);
    conv_mat(&mut fx, &f.mat, &x.mat, integ, beta, x.sign);
    let mut r = Vie2Residual {
        mat: sum_residual(fx.raw(), x.mat.raw(), q.mat.raw()),
        ret: 0.0,
        lmix: 0.0,
        less: 0.0,
    };

    for &n in &steps {
        // retarded: the start-up rows in the left form, a propagation row
        // in the right form
        if n >= 1 {
            conv.set_zero();
            let (a, acc, b, bcc) = if n <= k {
                (f, fcc, x, x)
            } else {
                (x, x, fcc, f)
            };
            incr_convolution_ret(n, &mut conv, a, acc, None, b, bcc, integ, hstep, one);
            for j in 0..n {
                r.ret = r.ret.max(sum_residual(
                    conv.ret_raw_block(n, j),
                    x.ret_raw_block(n, j),
                    q.ret_raw_block(n, j),
                ));
            }
        }
        // left-mixing rows
        conv.set_zero();
        incr_convolution_lmix(n, &mut conv, f, fcc, None, x, x, integ, beta, hstep, one);
        for m in 0..=ntau {
            r.lmix = r.lmix.max(sum_residual(
                conv.lmix_raw_block(n, m),
                x.lmix_raw_block(n, m),
                q.lmix_raw_block(n, m),
            ));
        }
        // lesser: the propagation columns in the left form
        if n > k {
            conv.set_zero();
            less_convolution(n, &mut conv, f, fcc, x, x, integ, beta, hstep);
            for i in 0..n {
                r.less = r.less.max(sum_residual(
                    conv.less_raw_block(i, n),
                    x.less_raw_block(i, n),
                    q.less_raw_block(i, n),
                ));
            }
        }
    }
    r
}

/// The Matsubara component of the VIE2 residual of a solution of
/// `vie2_mat`: `max |X + F * X - Q|`, with `x` the solution, `f` the
/// kernel, `q` the source, `integ` the integrator and `beta` the inverse
/// temperature; `x` is its own Hermitian conjugate partner.
pub fn vie2_mat_residual(
    x: &ContourGreen,
    f: &ContourGreen,
    q: &ContourGreen,
    integ: &Integrator,
    beta: f64,
) -> f64 {
    let d = x.size1;
    let mut fx = MatComp::new(x.ntau, d, d, Complex::ZERO);
    conv_mat(&mut fx, &f.mat, &x.mat, integ, beta, x.sign);
    sum_residual(fx.raw(), x.mat.raw(), q.mat.raw())
}

/// The numbers of preconditioned residual corrections of the successive
/// solves of one auxiliary quantity: `12`, the number every approximation
/// took before the check of the solves, then doubled while the residual
/// exceeds the threshold; `96` is the largest number.
const CORRECTIONS: [i64; 4] = [12, 24, 48, 96];

/// A Matsubara solve of the VIE2 whose residual stays above the threshold.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vie2Failure {
    /// The residual after the last solve.
    pub residual: f64,

    /// The number of preconditioned residual corrections of the last
    /// solve.
    pub corrections: i64,

    /// Whether the residual stopped decreasing (`false` when the largest
    /// number of corrections was reached while it still decreased).
    pub stalled: bool,
}

/// Solves the Matsubara component of the VIE2 `(x, f, fcc, q)` with the
/// fixed-point solver of the library, whatever the Matsubara method of
/// the Dyson equation: a solve of `12` preconditioned residual
/// corrections, then solves with the number doubled while the residual
/// [`vie2_mat_residual`] exceeds `tol`, until the residual stops
/// decreasing or `96` corrections are reached. Every solve starts from
/// the seed of the library again, so a solve that needs the second level
/// costs `12 + 24` corrections.
pub fn solve_vie2_mat(
    x: &mut ContourGreen,
    f: &ContourGreen,
    fcc: &ContourGreen,
    q: &ContourGreen,
    integ: &Integrator,
    beta: f64,
    tol: f64,
) -> Result<(), Vie2Failure> {
    let mut previous = f64::INFINITY;
    let mut level = 0;
    loop {
        let corrections = CORRECTIONS[level];
        vie2_mat(
            x,
            f,
            fcc,
            q,
            beta,
            integ,
            MatsubaraMethod::Fixpoint,
            corrections,
            0,
            0.0,
        );
        let residual = vie2_mat_residual(x, f, q, integ, beta);
        let stalled = residual >= previous;
        if residual <= tol {
            return Ok(());
        }
        if stalled || level == CORRECTIONS.len() - 1 {
            return Err(Vie2Failure {
                residual,
                corrections,
                stalled,
            });
        }
        previous = residual;
        level += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::env;

    use kadanoffbaym::base::MatsubaraMethod;
    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::Sign;

    use kadanoffbaym::dyson::{dyson, dyson_mat_kernel};
    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::vie2::vie2;

    /// Chemical potential of the common input.
    const MU: f64 = 0.1;

    /// Real time step of the common input.
    const HSTEP: f64 = 0.05;

    /// The grid of the active test profile: `(nt, ntau, beta)`.
    fn test_grid() -> (i64, i64, f64) {
        let release = env::var("FEYNMAN_TEST_PROFILE").is_ok_and(|v| v == "release");
        if release {
            (40, 64, 4.0)
        } else {
            (20, 24, 2.0)
        }
    }

    /// The constant part `Ha` of the time-dependent Hamiltonian.
    fn ham_a() -> DenseMat {
        DenseMat::from_rows(&[
            vec![Complex::new(-0.4, 0.0), Complex::new(0.0, 0.1)],
            vec![Complex::new(0.0, -0.1), Complex::new(0.6, 0.0)],
        ])
    }

    /// The driven part `Hb` of the time-dependent Hamiltonian.
    fn ham_b() -> DenseMat {
        DenseMat::from_rows(&[
            vec![Complex::new(0.3, 0.0), Complex::new(0.2, 0.0)],
            vec![Complex::new(0.2, 0.0), Complex::new(-0.2, 0.0)],
        ])
    }

    /// `H(t) = Ha + a(t) Hb`, `a(t) = 0.3 cos(1.7 t)`, on `-1..=nt`.
    fn time_dependent_hamiltonian(nt: i64) -> TimeFunction {
        let (ha, hb) = (ham_a(), ham_b());
        let mut ham = TimeFunction::new(nt as usize, 2, 2, Complex::ZERO);
        for t in -1..=nt {
            let a = 0.3 * (1.7 * t.max(0) as f64 * HSTEP).cos();
            for i in 0..2 {
                for j in 0..2 {
                    ham.set(t, i, j, ha.get(i, j) + hb.get(i, j).scale(a));
                }
            }
        }
        ham
    }

    /// A `2 x 2` contour of the test profile.
    fn contour(nt: i64, ntau: i64, beta: f64) -> Contour {
        Contour::new(nt, ntau, 2, 2, nt as f64 * HSTEP, beta)
    }

    /// The given self-energy `0.3 G0[Hb]` of the common input.
    fn test_sigma(c: &Contour) -> ContourGreen {
        let mut sigma = ContourGreen::new(c, Sign::Fermi, Complex::ZERO);
        from_ham(&mut sigma, MU, &ham_b(), c.beta, HSTEP);
        sigma.smul(Complex::new(0.3, 0.0));
        sigma
    }

    /// The explicit Matsubara kernel of the residual is the kernel of the
    /// library.
    #[test]
    fn matsubara_kernel_matches_the_library() {
        let (nt, ntau, beta) = test_grid();
        let c = contour(nt, ntau, beta);
        let ham = time_dependent_hamiltonian(nt);
        let sigma = test_sigma(&c);
        let mut g = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
        let integ = Integrator::new(3);
        dyson(
            &mut g,
            MU,
            &ham,
            &sigma,
            c.beta,
            HSTEP,
            3,
            MatsubaraMethod::Fixpoint,
            true,
        );
        let (g0, f) = dyson_mat_kernel(&g, &sigma, MU, &ham, c.beta, &integ);
        let mut my_g0 = MatComp::new(g.ntau, 2, 2, Complex::ZERO);
        from_ham_mat(&mut my_g0, MU, &ham, c.beta, Sign::Fermi);
        assert_eq!(g0.raw(), my_g0.raw());
        let mut my_f = MatComp::new(g.ntau, 2, 2, Complex::ZERO);
        conv_mat(&mut my_f, &my_g0, &sigma.mat, &integ, c.beta, Sign::Fermi);
        my_f.smul(Complex::new(-1.0, 0.0));
        assert_eq!(f.raw(), my_f.raw());
    }

    /// A perturbed solution shows a large residual: the residual is not
    /// vacuously zero.
    #[test]
    fn perturbed_solution_has_a_large_residual() {
        let c = contour(12, 16, 2.0);
        let ham = time_dependent_hamiltonian(12);
        let sigma = test_sigma(&c);
        let mut g = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
        let k = 3;
        dyson(
            &mut g,
            MU,
            &ham,
            &sigma,
            c.beta,
            HSTEP,
            k,
            MatsubaraMethod::Fixpoint,
            true,
        );
        let integ = Integrator::new(k);
        let clean = dyson_residual(Rows::Step(10), &g, &sigma, MU, &ham, &integ, c.beta, HSTEP);
        assert!(clean.ret <= 1e-10 && clean.lmix <= 1e-10 && clean.less <= 1e-10);
        let eps = Complex::new(1e-3, 0.0);
        g.set_ret(10, 4, 0, 0, g.get_ret(10, 4, 0, 0) + eps);
        g.set_lmix(10, 3, 0, 0, g.get_lmix(10, 3, 0, 0) + eps);
        g.set_less(4, 10, 0, 0, g.get_less(4, 10, 0, 0) + eps);
        let bad = dyson_residual(Rows::Step(10), &g, &sigma, MU, &ham, &integ, c.beta, HSTEP);
        assert!(bad.ret > 1e-4, "{bad:?}");
        assert!(bad.lmix > 1e-4, "{bad:?}");
        assert!(bad.less > 1e-4, "{bad:?}");
        g.set_ret(10, 10, 0, 0, Complex::new(0.0, -1.0) + eps);
        let bad = dyson_residual(Rows::Step(10), &g, &sigma, MU, &ham, &integ, c.beta, HSTEP);
        assert!(bad.boundary > 1e-4, "{bad:?}");
    }

    /// On the solution of the library the covered residuals sit at the
    /// round-off level for every order, on the whole contour and on every
    /// propagation step; the Matsubara and start-up lesser residuals are
    /// reported (case L and case M of the case table).
    #[test]
    fn library_dyson_solution_residuals() {
        let (nt, ntau, beta) = test_grid();
        for k in 1..=5i64 {
            let c = contour(nt, ntau, beta);
            let ham = time_dependent_hamiltonian(nt);
            let sigma = test_sigma(&c);
            let mut g = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
            dyson(
                &mut g,
                MU,
                &ham,
                &sigma,
                c.beta,
                HSTEP,
                k,
                MatsubaraMethod::Fixpoint,
                true,
            );
            let integ = Integrator::new(k);

            let all = dyson_residual(Rows::All, &g, &sigma, MU, &ham, &integ, c.beta, HSTEP);
            eprintln!("k={k} dyson all: {all:?}");
            assert!(all.ret <= 1e-10, "k={k}: {all:?}");
            assert!(all.lmix <= 1e-10, "k={k}: {all:?}");
            assert!(all.less <= 1e-10, "k={k}: {all:?}");
            assert!(all.boundary <= 1e-10, "k={k}: {all:?}");

            let start = dyson_residual(Rows::Start, &g, &sigma, MU, &ham, &integ, c.beta, HSTEP);
            assert!(
                start.ret <= 1e-10 && start.lmix <= 1e-10,
                "k={k}: {start:?}"
            );
            assert_eq!(start.less, 0.0);

            for n in (k + 1)..=nt {
                let step =
                    dyson_residual(Rows::Step(n), &g, &sigma, MU, &ham, &integ, c.beta, HSTEP);
                assert!(
                    step.ret <= 1e-10
                        && step.lmix <= 1e-10
                        && step.less <= 1e-10
                        && step.boundary <= 1e-10,
                    "k={k} n={n}: {step:?}"
                );
            }
        }
    }

    /// The solve takes one call of `12` corrections when the residual
    /// meets the threshold (the solution is the one of the library, bit
    /// for bit), and reports a threshold no residual can meet once the
    /// residual stops decreasing at the round-off level.
    #[test]
    fn solve_vie2_mat_levels() {
        let (nt, ntau, beta) = test_grid();
        let c = contour(nt, ntau, beta);
        let integ = Integrator::new(4);
        let f = test_sigma(&c);
        let fcc = f.clone();
        let mut q = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
        from_ham(&mut q, MU, &ham_a(), c.beta, HSTEP);

        let mut x = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
        solve_vie2_mat(&mut x, &f, &fcc, &q, &integ, c.beta, 1e-8).unwrap();
        let mut reference = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
        vie2_mat(
            &mut reference,
            &f,
            &fcc,
            &q,
            c.beta,
            &integ,
            MatsubaraMethod::Fixpoint,
            12,
            0,
            0.0,
        );
        assert_eq!(x.mat.raw(), reference.mat.raw());

        let failure =
            solve_vie2_mat(&mut x, &f, &fcc, &q, &integ, c.beta, f64::MIN_POSITIVE).unwrap_err();
        eprintln!("solve_vie2_mat: {failure:?}");
        assert!(failure.stalled, "{failure:?}");
        assert!(CORRECTIONS.contains(&failure.corrections), "{failure:?}");
        assert!(failure.residual < 1e-12, "{failure:?}");
    }

    /// On the solution of the VIE2 of the library the covered residuals
    /// sit at the round-off level for every order (case L).
    #[test]
    fn library_vie2_solution_residuals() {
        let (nt, ntau, beta) = test_grid();
        for k in 1..=5i64 {
            let c = contour(nt, ntau, beta);
            let integ = Integrator::new(k);
            let f = test_sigma(&c);
            let fcc = f.clone();
            let mut q = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
            from_ham(&mut q, MU, &ham_a(), c.beta, HSTEP);
            let mut x = ContourGreen::new(&c, Sign::Fermi, Complex::ZERO);
            vie2(
                &mut x,
                &f,
                &fcc,
                &q,
                &integ,
                c.beta,
                HSTEP,
                MatsubaraMethod::Fixpoint,
            );

            let all = vie2_residual(Rows::All, &x, &f, &fcc, &q, &integ, c.beta, HSTEP);
            eprintln!("k={k} vie2 all: {all:?}");
            assert_eq!(vie2_mat_residual(&x, &f, &q, &integ, c.beta), all.mat);
            assert!(
                all.mat <= 1e-10 && all.ret <= 1e-10 && all.lmix <= 1e-10 && all.less <= 1e-10,
                "k={k}: {all:?}"
            );
            let start = vie2_residual(Rows::Start, &x, &f, &fcc, &q, &integ, c.beta, HSTEP);
            assert!(
                start.ret <= 1e-10 && start.lmix <= 1e-10,
                "k={k}: {start:?}"
            );
            for n in (k + 1)..=nt {
                let step = vie2_residual(Rows::Step(n), &x, &f, &fcc, &q, &integ, c.beta, HSTEP);
                assert!(
                    step.ret <= 1e-10 && step.lmix <= 1e-10 && step.less <= 1e-10,
                    "k={k} n={n}: {step:?}"
                );
            }
        }
    }
}
