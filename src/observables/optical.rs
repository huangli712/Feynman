//
// Project : QuYuan (曲院)
// File    : src/observables/optical.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the RPA optical response of a lattice or a cluster
//

//!
//! The optical response of a solved lattice or cluster at the RPA
//! level, without vertex correction (`docs/acceptance/v2-contracts.md`,
//! section 9; `docs/theory/optical.md`): the diamagnetic term, the Kubo
//! bubble of the paramagnetic current, the two-time response to a pulse
//! of the electric field and its windowed Wigner transform, the optical
//! conductivity, and the Drude weight of a reference whose complete term
//! is known; and the conserving response by finite differences of
//! section 12 of the theory: the onset shift of the solver and the
//! samples of the probed kernel the writer takes in place of the bubble.
//!
//! *Remarks* : *Conventions*
//!
//! Units `e = hbar = 1` and the electron charge `-1`; the Peierls phase
//! is `k - A(t) e_alpha`, along the direction `e_alpha` of the field
//! (`docs/theory/lattice.md`, section 2). `axis` is the Cartesian
//! component `x` of the current that is observed (section 9 of the
//! theory): the kernel is the `xx` component of the response, in the
//! background of the field when there is one. `a_field` is the vector
//! potential on the KB steps (the Matsubara slot first, zero there) and
//! `h` the real-time step; the steps of the kernel are library steps.
//! The current operator is the velocity block of [`Lattice::velocity`]
//! along the axis, the one of the current observable, and the
//! diamagnetic term carries the curvature block of
//! [`Lattice::curvature`].
//!
//! *Remarks* : *The cluster*
//!
//! A cluster has one dense contour with both spins. Its current and
//! curvature matrices along the axis are the factors of
//! [`Cluster::current_factor`] and [`Cluster::curvature_factor`] times
//! the block of its physical one-particle Hamiltonian element by
//! element, the Peierls phase included (section 10 of the theory): the
//! kernel of a lattice of one k point, without a weight.
//!
//! *Remarks* : *Response*
//!
//! The response of the current to a delta pulse of the field at `s` is
//! the two-time kernel
//!
//! ```math
//! sigma (t, s) = K (t) + int_s^t chi^R (t, u) du,  t >= s,
//! ```
//!
//! the diamagnetic contact term plus the integral of the Kubo bubble
//! along the segment. The integral takes the row `n = (t - s) / h` of
//! the Gregory weights of the solver order by the distance from the end
//! of the segment, as the retarded convolution of the library does: the
//! rows `n >= k + 1` weigh the points of the segment, the start-up rows
//! `n <= k` the `k + 1` points ending at `t`, so a probe step must be
//! at least the solver order. The kernel is evaluated on demand; no
//! two-time kernel is stored.
//!
//! *Remarks* : *Drude weight*
//!
//! The windowed transform of a constant is the window kernel, not a
//! delta function: a finite window cannot carry the Drude weight. The
//! row of the zero frequency is written for the stationary free lattice
//! with decoupled bands only (`Lattice::is_stationary_free` and
//! [`Lattice::has_decoupled_bands`]): its Kubo bubble vanishes, the Drude
//! weight is the diamagnetic term, `D = K`, and the transform is applied
//! to `sigma - D`. In any other case the rows are those of the windowed
//! kernel itself and no Drude weight is asserted; [`drude_reference`]
//! gives the weight of a reference whose complete term is known and
//! [`drude_estimate`] the unverified estimate on the time grid (section
//! 6 of the theory).
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::ContourGreen;
use kadanoffbaym::types::TimeFunction;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use crate::greens::{GreenSet, KPointIdx};
use crate::model::{Cluster, Coupling, Lattice, Potential};

use crate::greens::SPIN;

use crate::observables::WindowShape;

use crate::observables::{frequencies, kinetic_energy, wigner_shaped};

/// The diamagnetic term of the optical response at the step `tstp`
/// along the Cartesian axis `axis`,
/// `K = sum_{k sigma} w_k Re Tr[ rho_{k sigma} eps'' (k - A) ]`: the
/// curvature block of [`Lattice::curvature`] with the density matrix of
/// the step, the contact term of the shift `k -> k - A`.
pub fn diamagnetic(
    tstp: i64,
    lattice: &Lattice,
    g: &GreenSet,
    a_field: &[f64],
    h: f64,
    axis: usize,
) -> f64 {
    (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| {
            let c = curvature(lattice, k, tstp, a_field, h, axis);
            let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
            kinetic_energy(c.raw(), &rho)
        })
        .sum::<f64>()
        * lattice.weight()
}

/// The Kubo bubble of the paramagnetic current for `t > m`, along the
/// Cartesian axis `axis`,
/// `chi^R_jj (t, m) = -i sum_{k sigma} w_k Tr[ v_k (t) G^R (t, m) v_k (m) G^< (m, t) + v_k (t) G^< (t, m) v_k (m) G^A (m, t) ]`
/// with the spin blocks `G_{k sigma}` of `g`, the velocity blocks of
/// [`Lattice::velocity`] along the axis at `k - A` and
/// `G^A (m, t) = [ G^R (t, m) ]^dag`. For a single band the trace is the
/// product `v (t) v (m) [ G^R G^< + G^< G^A ]` of the contract (section
/// 9.2), and the bubble of a free band vanishes.
pub fn bubble(
    t: i64,
    m: i64,
    lattice: &Lattice,
    g: &GreenSet,
    a_field: &[f64],
    h: f64,
    axis: usize,
) -> Complex {
    let mut chi = Complex::ZERO;
    for k in 0..lattice.nk() {
        let vt = velocity(lattice, k, t, a_field, h, axis);
        let vm = velocity(lattice, k, m, a_field, h, axis);
        for spin in 0..SPIN {
            chi += bubble_trace(g.get(KPointIdx(k), spin), &vt, &vm, t, m);
        }
    }
    Complex::new(0.0, -1.0) * chi.scale(lattice.weight())
}

/// The trace of a contour block with the two matrices,
/// `Tr[ a G^R (t, m) b G^< (m, t) + a G^< (t, m) b G^A (m, t) ]`: the
/// matrix form of the Kubo bubble of one block.
fn bubble_trace(gb: &ContourGreen, a: &DenseMat, b: &DenseMat, t: i64, m: i64) -> Complex {
    let mut chi = a
        .mat_mul(&gb.ret_block(t, m))
        .mat_mul(b)
        .mat_mul(&gb.less_block(m, t))
        .trace();
    chi += a
        .mat_mul(&gb.less_block(t, m))
        .mat_mul(b)
        .mat_mul(&gb.adv_block(m, t))
        .trace();
    chi
}

/// The elementwise product of two square matrices.
fn product(a: &DenseMat, b: &DenseMat) -> DenseMat {
    let mut out = DenseMat::zeros(a.nrows());
    for i in 0..a.nrows() {
        for j in 0..a.nrows() {
            out.set(i, j, a.get(i, j) * b.get(i, j));
        }
    }
    out
}

/// The current matrix `J_x` of a cluster at the step `tstp` along the
/// axis: the factor of [`Cluster::current_factor`] times the block of the
/// physical one-particle Hamiltonian element by element.
fn current(cluster: &Cluster, h_phys: &TimeFunction, tstp: i64, axis: usize) -> DenseMat {
    let d = cluster.n_spin_orbitals();
    product(
        &DenseMat::from_slice(d, d, h_phys.block(tstp)),
        &cluster.current_factor(axis),
    )
}

/// The diamagnetic term of a cluster at the step `tstp` along the
/// Cartesian axis `axis`, `K = Re Tr[ rho C_x ]`: the curvature matrix
/// `C_x` is the factor of [`Cluster::curvature_factor`] with the other
/// sign, times the block of the physical one-particle Hamiltonian
/// `h_phys` element by element, the Peierls phase included
/// (`docs/theory/optical.md`, section 10), and `rho` the dense density
/// matrix of the step.
pub fn cluster_diamagnetic(
    tstp: i64,
    cluster: &Cluster,
    h_phys: &TimeFunction,
    g: &GreenSet,
    axis: usize,
) -> f64 {
    let d = cluster.n_spin_orbitals();
    let mut f = cluster.curvature_factor(axis);
    f.scale(-1.0);
    let c = product(&DenseMat::from_slice(d, d, h_phys.block(tstp)), &f);
    let rho = density_matrix(g.get(KPointIdx(0), 0), tstp);
    kinetic_energy(c.raw(), &rho)
}

/// The Kubo bubble of the paramagnetic current of a cluster for `t > m`,
/// along the Cartesian axis `axis`: `bubble_trace` over the one dense
/// contour of the cluster with the current matrices `J_x (t)` and
/// `J_x (m)`, without a weight, the kernel of a lattice of one k point
/// (`docs/theory/optical.md`, section 10).
pub fn cluster_bubble(
    t: i64,
    m: i64,
    cluster: &Cluster,
    h_phys: &TimeFunction,
    g: &GreenSet,
    axis: usize,
) -> Complex {
    let (jt, jm) = (
        current(cluster, h_phys, t, axis),
        current(cluster, h_phys, m, axis),
    );
    Complex::new(0.0, -1.0) * bubble_trace(g.get(KPointIdx(0), 0), &jt, &jm, t, m)
}

/// The two-time response to a delta pulse of the electric field at the
/// step `s` along the Cartesian axis `axis`,
/// `sigma (t, s) = K (t) + int_s^t chi^R (t, u) du` for `t >= s`:
/// [`response_from`] with [`diamagnetic`] and [`bubble`].
#[allow(clippy::too_many_arguments)]
pub fn response(
    t: i64,
    s: i64,
    lattice: &Lattice,
    g: &GreenSet,
    a_field: &[f64],
    h: f64,
    axis: usize,
    integ: &Integrator,
) -> Complex {
    response_from(
        t,
        s,
        |t| diamagnetic(t, lattice, g, a_field, h, axis),
        |t, m| bubble(t, m, lattice, g, a_field, h, axis),
        h,
        integ,
    )
}

/// The two-time response to a delta pulse of the electric field at the
/// step `s` built from the diamagnetic term `k_term (t)` and the bubble
/// `chi (t, m)`, `sigma (t, s) = k_term (t) + int_s^t chi (t, u) du` for
/// `t >= s`: the segment integral by the Gregory weights of the order of
/// `integ` (the module remarks); the step `t` must be at least that
/// order.
pub fn response_from(
    t: i64,
    s: i64,
    k_term: impl Fn(i64) -> f64,
    chi: impl Fn(i64, i64) -> Complex,
    h: f64,
    integ: &Integrator,
) -> Complex {
    assert!(t >= s, "response: t >= s, got {t} and {s}");
    let k = integ.k as usize;
    assert!(
        t as usize >= k,
        "response: the step {t} must be at least the solver order {k}"
    );
    let n = (t - s) as usize;
    let mut acc = Complex::ZERO;
    for d in 0..=n.max(k) {
        acc += chi(t, t - d as i64).scale(integ.giw.at(n, d));
    }
    Complex::new(k_term(t) + h * acc.re, h * acc.im)
}

/// The windowed optical conductivity of a probe step at the RPA level
/// (`docs/acceptance/v2-contracts.md`, sections 9.3-9.4).
#[derive(Clone, Debug)]
pub struct Conductivity {
    /// The probe step `T`.
    pub t_avg: i64,

    /// The frequencies of the rows in ascending order: `omega > 0`, and
    /// the zero frequency first when the Drude weight is known.
    pub omega: Vec<f64>,

    /// `Re sigma` per frequency of `omega`.
    pub re: Vec<f64>,

    /// `Im sigma` per frequency of `omega`; the Drude weight in the
    /// zero-frequency row.
    pub im: Vec<f64>,

    /// The spectral weight of the regular part on the full grid,
    /// `(2 / pi) int_{0+}^inf Re sigma_reg d omega` with the half weights
    /// of the zero frequency and of the Nyquist frequency: the discrete
    /// integral picks the zero-delay sample, so it is `K - D` up to
    /// rounding (section 9.5); it does not validate the Drude weight.
    pub weight: f64,
}

impl Conductivity {
    /// The table rows `(T hstep, omega, Re sigma, Im sigma)`.
    pub fn rows(&self, hstep: f64) -> Vec<Vec<f64>> {
        let t = self.t_avg as f64 * hstep;
        self.omega
            .iter()
            .zip(&self.re)
            .zip(&self.im)
            .map(|((omega, re), im)| vec![t, *omega, *re, *im])
            .collect()
    }
}

/// The windowed Wigner transform of the two-time response about the
/// probe step `t_avg`: the samples `sigma (t_avg + s, t_avg - s)` on the
/// relative times `tau_s = 2 s hstep`, `s = 0..=window`, with the one-sided
/// Hann window, the half weight at `tau = 0`, the padding and the
/// frequency order of [`wigner_shaped`]; `response (t, s)` returns the kernel
/// for `t >= s`. With a known Drude weight (`drude = Some (D)`, the
/// stationary free reference) the weight is written into the
/// zero-frequency row, `Re sigma = 0` and `Im sigma = D`, and the
/// transform is applied to `sigma - D`; without it the rows are those of
/// the kernel itself. Only the positive frequencies are kept.
pub fn conductivity(
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
    drude: Option<f64>,
    response: impl Fn(i64, i64) -> Complex,
) -> Conductivity {
    conductivity_shaped(
        WindowShape::Hann,
        t_avg,
        window,
        nfft,
        hstep,
        drude,
        response,
    )
}

/// [`conductivity`] with the window `shape`.
pub fn conductivity_shaped(
    shape: WindowShape,
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
    drude: Option<f64>,
    response: impl Fn(i64, i64) -> Complex,
) -> Conductivity {
    assert!(window >= 1, "conductivity: the window is at least one step");
    assert!(
        nfft >= 2 * (window + 1) && nfft.is_multiple_of(2),
        "conductivity: an even nfft >= 2 (window + 1), got {nfft}"
    );
    // the response minus the Drude weight when it is known (section 9.4)
    let samples: Vec<Complex> = (0..=window as i64)
        .map(|s| response(t_avg + s, t_avg - s) - Complex::new(drude.unwrap_or(0.0), 0.0))
        .collect();
    let read = |t: i64, m: i64| &samples[((t - m) / 2) as usize..];
    let transformed = wigner_shaped(shape, 1, read, t_avg, window, nfft, hstep);
    let values: Vec<Complex> = transformed.iter().map(|mat| mat.get(0, 0)).collect();
    let mut omega = Vec::new();
    let mut re = Vec::new();
    let mut im = Vec::new();
    if let Some(d) = drude {
        omega.push(0.0);
        re.push(0.0);
        im.push(d);
    }
    for (w, z) in frequencies(nfft, hstep).into_iter().zip(&values) {
        if w > 0.0 {
            omega.push(w);
            re.push(z.re);
            im.push(z.im);
        }
    }
    Conductivity {
        t_avg,
        omega,
        re,
        im,
        // the full grid: the one-sided integral of the even real part
        // with the half weights equals the full sum, `d omega / pi = 1 / (nfft hstep)`
        weight: values.iter().map(|z| z.re).sum::<f64>() / (nfft as f64 * hstep),
    }
}

/// The onset shift of the implicit collocation of the library
/// (`docs/theory/optical.md`, section 12.1): a step switched on at a grid
/// point acts in the row of that point as if it had acted over the whole
/// step. The step response of the free equation at the delay `j h`, in
/// units of the step, is `w_j`, the solution of the backward
/// differentiation of the order of `integ` for a unit forcing switched on
/// at the step `0`: `w_0 = 1 / b_0` and
/// `b_0 w_j + ... + b_{k + 1} w_{j - k - 1} = 1` afterwards. By the
/// generating function of the sequence, `1 / ((1 - z) B (z))` with `B`
/// the polynomial of the weights, `w_j - j` tends to
/// `c = 1 - B'' (1) / 2` with `B'' (1) = sum_p p (p - 1) b_p`; for the
/// backward differentiation `B'' (1) = 1` at every order and `c = 1 / 2`.
/// The raw step response is the kernel of section 4 taken at a source
/// `c h` earlier.
pub fn onset_shift(integ: &Integrator) -> f64 {
    let second: f64 = (2..=integ.k as usize + 1)
        .map(|p| (p * (p - 1)) as f64 * integ.bdw.at(p))
        .sum();
    1.0 - second / 2.0
}

/// The samples of the conserving response by finite differences
/// (`docs/theory/optical.md`, section 12) along one Cartesian axis: the
/// raw step kernels of the sources `first..`, the diamagnetic term `K (t)`
/// of the main run and the onset shift of the solver order. The kernel at
/// `(t, s)` is `K (t)` at `t = s` and `(1 - c) raw_s (t) + c raw_{s + 1} (t)`
/// otherwise: the combination of two raw kernels cancels the shift of the
/// collocation ([`onset_shift`]).
#[derive(Clone, Debug, PartialEq)]
pub struct ProbedKernel {
    /// The Cartesian axis `x` of the current.
    pub axis: usize,

    /// The onset shift `c`.
    pub shift: f64,

    /// The diamagnetic term `K (t)` of the main run on the steps of its
    /// grid.
    pub k_term: Vec<f64>,

    /// The first source step of the table.
    pub first: i64,

    /// The raw kernels: `raw[s - first][t - s]` is `raw_s (t)`, the
    /// source `s` on the steps from `s` on.
    pub raw: Vec<Vec<f64>>,
}

impl ProbedKernel {
    /// The table of the raw kernels `raw[s - first][t - s] = raw_s (t)`
    /// of the sources `first..` along the axis, with the diamagnetic term
    /// and the onset shift.
    pub fn new(
        axis: usize,
        shift: f64,
        k_term: Vec<f64>,
        first: i64,
        raw: Vec<Vec<f64>>,
    ) -> ProbedKernel {
        ProbedKernel {
            axis,
            shift,
            k_term,
            first,
            raw,
        }
    }

    /// The analytic kernel of the stationary free reference with
    /// decoupled bands (`docs/theory/optical.md`, section 12.1): the
    /// constant `K (t)` at every source `first..=last`, the diamagnetic
    /// term alone; no probe solve stands behind it.
    pub fn constant(axis: usize, k_term: Vec<f64>, first: i64, last: i64) -> ProbedKernel {
        let raw = (first..=last)
            .map(|s| k_term[s as usize..].to_vec())
            .collect();
        ProbedKernel {
            axis,
            shift: 0.0,
            k_term,
            first,
            raw,
        }
    }

    /// The kernel at `(t, s)` for `t >= s`: the diamagnetic term at zero
    /// delay, the combination of the raw kernels of the sources `s` and
    /// `s + 1` otherwise. A missing raw kernel is an internal error: the
    /// probe plan of the run covers every sample the writer asks for.
    pub fn sample(&self, t: i64, s: i64) -> f64 {
        assert!(t >= s, "ProbedKernel::sample: t >= s, got {t} and {s}");
        if t == s {
            return self.k_term[t as usize];
        }
        let raw = |source: i64| {
            let row = self.raw.get((source - self.first) as usize);
            match row.and_then(|row| row.get((t - source) as usize)) {
                Some(value) => *value,
                None => panic!(
                    "ProbedKernel::sample: no raw kernel of the source {source} at the step {t}"
                ),
            }
        };
        (1.0 - self.shift) * raw(s) + self.shift * raw(s + 1)
    }
}

/// The current along the axis of `potential` of a cluster at the step
/// `tstp` under the potential `potential`, the current of a probe solve
/// of the conserving response (`docs/theory/optical.md`, section 12.3):
/// `j_x = Re Tr[ rho J_x ]` with `J_x` the factor of
/// [`Cluster::current_factor`] times the block of the physical
/// one-particle Hamiltonian under the potential element by element, and
/// `rho` the dense density matrix of the step.
pub fn cluster_current(
    tstp: i64,
    cluster: &Cluster,
    g: &GreenSet,
    potential: Potential,
    h: f64,
) -> f64 {
    let block = cluster.block_in(tstp as f64 * h, potential);
    let j = product(&block, &cluster.current_factor(potential.axis));
    let rho = density_matrix(g.get(KPointIdx(0), 0), tstp);
    kinetic_energy(j.raw(), &rho)
}
/// The velocity block `v_k` of the k point at the step `tstp` along the
/// axis: the band velocity at `k - A` with the couplings of the step;
/// the initial values and `A = 0` in the Matsubara slot.
fn velocity(
    lattice: &Lattice,
    k: usize,
    tstp: i64,
    a_field: &[f64],
    h: f64,
    axis: usize,
) -> DenseMat {
    let kv = lattice.k_point(KPointIdx(k));
    if tstp == MATSUBARA {
        lattice.velocity(&kv, 0.0, axis, Coupling::initial)
    } else {
        lattice.velocity(&kv, a_field[tstp as usize + 1], axis, |c| {
            c.value(tstp as f64 * h)
        })
    }
}

/// The curvature block `eps''_k` of the k point at the step `tstp` along
/// the axis, the band curvature at `k - A`; the rule of `velocity`.
fn curvature(
    lattice: &Lattice,
    k: usize,
    tstp: i64,
    a_field: &[f64],
    h: f64,
    axis: usize,
) -> DenseMat {
    let kv = lattice.k_point(KPointIdx(k));
    if tstp == MATSUBARA {
        lattice.curvature(&kv, 0.0, axis, Coupling::initial)
    } else {
        lattice.curvature(&kv, a_field[tstp as usize + 1], axis, |c| {
            c.value(tstp as f64 * h)
        })
    }
}

/// A mode of a complete known term of the Kubo bubble,
/// `chi^R (tau) = sum_j c_j sin (Omega_j tau)` (`docs/theory/optical.md`,
/// section 6).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mode {
    /// The amplitude `c_j`.
    pub amplitude: f64,

    /// The frequency `Omega_j`, nonzero.
    pub frequency: f64,
}

/// The Drude weight of a reference whose complete term is known,
/// `D = K_d + sum_j c_j / Omega_j`: the analytic Abel limit of the bubble
/// of the modes plus the diamagnetic term.
pub fn drude_reference(k_term: f64, modes: &[Mode]) -> f64 {
    k_term + modes.iter().map(|m| m.amplitude / m.frequency).sum::<f64>()
}

/// The analytic Abel integral of the modes on the history `history` with
/// the damping `eta`,
/// `I = Re int_0^H e^{ - eta tau } chi^R (tau) d tau`.
pub fn abel_integral(modes: &[Mode], eta: f64, history: f64) -> f64 {
    modes
        .iter()
        .map(|m| {
            let (c, w) = (m.amplitude, m.frequency);
            c * (w - (-eta * history).exp() * (eta * (w * history).sin() + w * (w * history).cos()))
                / (eta * eta + w * w)
        })
        .sum()
}

/// The two bounds on the miss of [`abel_integral`]: the tail
/// `sum_j abs(c_j) e^{ - eta H } / eta` of the finite history and the
/// bias `sum_j abs(c_j / Omega_j) eta^2 / (eta^2 + Omega_j^2)` of the
/// finite damping. They constrain the analytic integral alone, never a
/// sum on the time grid (section 6).
pub fn abel_bounds(modes: &[Mode], eta: f64, history: f64) -> (f64, f64) {
    let tail = modes
        .iter()
        .map(|m| m.amplitude.abs() * (-eta * history).exp() / eta)
        .sum::<f64>();
    let bias = modes
        .iter()
        .map(|m| {
            (m.amplitude / m.frequency).abs() * eta * eta / (eta * eta + m.frequency * m.frequency)
        })
        .sum::<f64>();
    (tail, bias)
}

/// The unverified estimate of the Drude weight on the time grid,
/// `K (t) + Re sum_n g_n e^{ - eta tau_n } chi^R (t, t - n)` with
/// `tau_n = n h`: the Gregory weights `g_n` of the row `t` over the
/// history `0..t`; the step `t` must be at least the order of `integ`.
/// A mode of `Omega h = 2 pi` is missed by the sum, so the value is an
/// estimate and never a reference (section 6).
pub fn drude_estimate(
    t: i64,
    k_term: f64,
    chi: impl Fn(i64, i64) -> Complex,
    h: f64,
    eta: f64,
    integ: &Integrator,
) -> f64 {
    let k = integ.k as usize;
    assert!(
        t as usize >= k,
        "drude_estimate: the step {t} must be at least the solver order {k}"
    );
    let mut acc = 0.0;
    for n in 0..=t {
        let tau = n as f64 * h;
        acc += integ.giw.at(t as usize, n as usize) * (-eta * tau).exp() * chi(t, t - n).re;
    }
    k_term + h * acc
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::f64::consts::PI;

    use kadanoffbaym::types::Contour;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::greens::SpinLayout;
    use crate::model::Term;

    use crate::observables::{current, current_along, one_particle_block};

    /// The real-time step and the probe step of the tests.
    const H: f64 = 0.05;

    const T0: i64 = 30;

    /// The Fermi function at the inverse temperature `5` of the tests.
    fn fermi(x: f64) -> f64 {
        1.0 / (1.0 + (5.0 * x).exp())
    }

    /// The free ring of `n` sites with the hopping `2 t cos k`.
    fn ring(n: usize, t: f64) -> Lattice {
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
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The free equilibrium Green's functions of the lattice on a
    /// contour of `nt` steps at the inverse temperature `5`, by
    /// `from_ham` per k point and spin; `mu` is the chemical potential.
    fn free(lattice: &Lattice, mu: f64, nt: i64) -> GreenSet {
        let contour = Contour::new(nt, 128, 4, 4, nt as f64 * H, 5.0);
        let mut g = GreenSet::zeros(
            &contour,
            SpinLayout::Diagonal {
                n_orb: lattice.n_site_orbitals(),
            },
            lattice.nk(),
        );
        for k in 0..lattice.nk() {
            let hb = one_particle_block(lattice, k, 0, MATSUBARA, H, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), mu, &hb, 5.0, H);
            }
        }
        g
    }

    /// The stationary free reference: the Kubo bubble vanishes, the
    /// response is the diamagnetic term for every delay, the Drude
    /// weight is `D = K` and the regular part carries no weight (the
    /// f-sum of section 9.5 at the rounding level).
    #[test]
    fn free_ring_drude_weight() {
        let (n, hop) = (8, -0.5);
        let lattice = ring(n, hop);
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let integ = Integrator::new(4);
        let (window, nfft) = (20_usize, 128);
        let w = window as i64;
        // the bubble on the Wigner grid and along the segments
        let mut worst = 0.0_f64;
        for x in T0 - w..=T0 + w {
            for m in T0 - w..x {
                worst = worst.max(bubble(x, m, &lattice, &g, &a_field, H, 0).abs());
            }
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        // K = sum_k w_k 2 f (2 t cos k) (- 2 t cos k)
        let mut want = 0.0;
        for k in 0..n {
            let eps = 2.0 * hop * (2.0 * PI * k as f64 / n as f64).cos();
            want += 2.0 * fermi(eps) * (-eps);
        }
        want /= n as f64;
        let d = diamagnetic(T0, &lattice, &g, &a_field, H, 0);
        assert!((d - want).abs() < 1e-12, "{:.3e}", (d - want).abs());
        // the response: K for every delay of the window
        let mut worst = 0.0_f64;
        for s in T0 - w..=T0 {
            let sigma = response(T0, s, &lattice, &g, &a_field, H, 0, &integ);
            worst = worst.max((sigma - Complex::new(want, 0.0)).abs());
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        // the conductivity: the zero-frequency row carries D = K, the
        // regular part vanishes and its weight is K - D = 0
        let c = conductivity(T0, window, nfft, H, Some(d), |x, s| {
            response(x, s, &lattice, &g, &a_field, H, 0, &integ)
        });
        assert_eq!(c.omega[0], 0.0);
        assert_eq!(c.re[0], 0.0);
        assert!((c.im[0] - d).abs() < 1e-14);
        let most = c.re[1..]
            .iter()
            .chain(&c.im[1..])
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(most < 1e-12, "{most:.3e}");
        assert!(c.weight.abs() < 1e-12, "{:.3e}", c.weight);
        // the positive frequencies once, ascending; `t = T h`
        assert_eq!(c.omega.len(), nfft / 2 + 1);
        assert!(c.omega.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(c.rows(H)[0][0], T0 as f64 * H);
    }

    /// The reverse test of the plan: without the diamagnetic term the
    /// free response misses `K` and the regular part carries `- K`
    /// instead of `K - D = 0`.
    #[test]
    fn without_the_diamagnetic_term_the_free_case_fails() {
        let lattice = ring(8, -0.5);
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let integ = Integrator::new(4);
        let d = diamagnetic(T0, &lattice, &g, &a_field, H, 0);
        let bare = |x: i64, s: i64| {
            response(x, s, &lattice, &g, &a_field, H, 0, &integ)
                - Complex::new(diamagnetic(x, &lattice, &g, &a_field, H, 0), 0.0)
        };
        let miss = (bare(T0, T0 - 10) - Complex::new(d, 0.0)).abs();
        assert!(miss > 0.5 * d.abs(), "{miss:.3e}");
        let c = conductivity(T0, 20, 128, H, Some(d), bare);
        assert!((c.weight + d).abs() < 1e-12, "{:.3e}", c.weight + d);
    }

    /// The current operator of the bubble is the one of `current`: at a
    /// fixed density matrix a static shift `k -> k - A` tilts the
    /// current by `d j / dA = - K`.
    #[test]
    fn current_operator_agrees_with_the_current_observable() {
        let lattice = ring(8, -0.5);
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let k_term = diamagnetic(T0, &lattice, &g, &a_field, H, 0);
        let da = 1e-5;
        let slope =
            (current(T0, &lattice, &g, da, H) - current(T0, &lattice, &g, -da, H)) / (2.0 * da);
        assert!(
            (slope + k_term).abs() < 1e-9 * k_term.abs(),
            "{slope:.6e} {k_term:.6e}"
        );
    }

    /// The onset shift of the collocation (`docs/theory/optical.md`,
    /// section 12.1): one half for every solver order.
    #[test]
    fn the_onset_shift_is_one_half() {
        for k in 1..=5 {
            let c = onset_shift(&Integrator::new(k));
            assert!((c - 0.5).abs() < 1e-9, "order {k}: {c:.12}");
        }
    }

    /// The kernel of the probed samples (section 12.1 of the theory): the
    /// raw step kernels are the kernel of section 4 at a source `c h`
    /// earlier and the combination of two cancels the shift; the
    /// zero-delay sample is the diamagnetic term, and a missing raw kernel
    /// is an internal error.
    #[test]
    fn the_combination_cancels_the_onset_shift() {
        let (c, h) = (0.51, 0.05);
        // sigma (t, s) = K (t) + alpha (t - s) h, the raw kernels shifted
        let k_term: Vec<f64> = (0..=12).map(|t| 2.0 + 0.3 * t as f64).collect();
        let sigma = |t: i64, s: f64| k_term[t as usize] + 0.7 * (t as f64 - s) * h;
        let first = 4;
        let raw: Vec<Vec<f64>> = (first..=9)
            .map(|s| (s..=12).map(|t| sigma(t, s as f64 - c)).collect())
            .collect();
        let kernel = ProbedKernel::new(0, c, k_term.clone(), first, raw);
        let mut worst = 0.0_f64;
        for s in first..=8 {
            assert_eq!(kernel.sample(s, s), k_term[s as usize]);
            for t in s + 1..=12 {
                let got = kernel.sample(t, s);
                worst = worst.max((got - sigma(t, s as f64)).abs());
            }
        }
        assert!(worst < 1e-12, "{worst:.3e}");
    }

    #[test]
    #[should_panic(expected = "no raw kernel of the source 1")]
    fn a_missing_raw_kernel_is_an_internal_error() {
        let kernel = ProbedKernel::constant(0, vec![1.0; 6], 2, 5);
        let _ = kernel.sample(4, 1);
    }

    /// The current of a probe solve of a cluster is the current of the
    /// lattice of the Gamma point matched term by term (section 12.3 of
    /// the theory), under the potential of the field and under the probe
    /// alike.
    #[test]
    fn the_cluster_current_is_the_lattice_current() {
        let lattice = dimer();
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![(0, 1, Coupling::constant(-0.6))],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_bond_vectors(vec![vec![0.5]])
        .unwrap();
        let nt = 60;
        let contour = Contour::new(nt, 128, 4, 4, nt as f64 * H, 5.0);
        let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let h_phys = cluster.one_particle(&contour);
        let hb = DenseMat::from_slice(4, 4, h_phys.block(MATSUBARA));
        from_ham(g.get_mut(KPointIdx(0), 0), 0.0, &hb, 5.0, H);
        let gl = free(&lattice, 0.0, nt);
        for potential in [
            Potential::field(0.07),
            Potential {
                a: 0.07,
                b: 0.13,
                axis: 0,
            },
        ] {
            let a = cluster_current(T0, &cluster, &g, potential, H);
            let b = current_along(T0, &lattice, &gl, potential, H);
            assert!((a - b).abs() < 1e-12, "{a:.6e} {b:.6e}");
        }
    }
    /// The two-band lattice of one k point, a dimer cell with the
    /// displacement `1 / 2` between its sites, the site energies
    /// `( - 0.4, 0.3 )` and the hopping `- 0.6`.
    fn dimer() -> Lattice {
        Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0], vec![0.5]],
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-0.6),
            }],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The closed form of the free dimer.
    struct DimerForm {
        /// The diamagnetic term `K`.
        k_term: f64,

        /// The amplitude of the interband bubble.
        amp: f64,

        /// The transition frequency `Delta = xi_0 - xi_1`.
        delta: f64,
    }

    /// The closed form of the free dimer in its band basis: the bubble
    /// is the interband transition `amp sin (Delta tau)` with
    /// `amp = -4 |v~_01|^2 (n_1 - n_0)`.
    fn dimer_form(lattice: &Lattice) -> DimerForm {
        let hb = one_particle_block(lattice, 0, 0, MATSUBARA, H, 0.0);
        let v = lattice.velocity(&[0.0], 0.0, 0, Coupling::initial);
        let c = lattice.curvature(&[0.0], 0.0, 0, Coupling::initial);
        let (e0, e1, t01) = (hb.get(0, 0).re, hb.get(1, 1).re, hb.get(0, 1).re);
        let mid = 0.5 * (e0 + e1);
        let r = (0.25 * (e0 - e1).powi(2) + t01 * t01).sqrt();
        let (xi0, xi1) = (mid - r, mid + r);
        let real = |x: f64| Complex::new(x, 0.0);
        let zero = Complex::ZERO;
        // the columns are the band eigenvectors, `(cos phi, sin phi)` of `xi_0`
        let phi = ((xi0 - e0) / t01).atan();
        let rot = DenseMat::from_rows(&[
            vec![real(phi.cos()), real(-phi.sin())],
            vec![real(phi.sin()), real(phi.cos())],
        ]);
        let diag = DenseMat::from_rows(&[vec![real(xi0), zero], vec![zero, real(xi1)]]);
        let back = rot.mat_mul(&diag).mat_mul(&rot.adjoint());
        for a in 0..2 {
            for b in 0..2 {
                assert!((back.get(a, b) - hb.get(a, b)).abs() < 1e-14);
            }
        }
        // the velocity in the band basis, `R^dag v R`
        let vb = rot.adjoint().mat_mul(&v).mat_mul(&rot);
        let (n0, n1) = (fermi(xi0), fermi(xi1));
        let occ = DenseMat::from_rows(&[vec![real(n0), zero], vec![zero, real(n1)]]);
        // K = 2 Re Tr[ R n R^dag c ], the spin sum
        let rho = rot.mat_mul(&occ).mat_mul(&rot.adjoint());
        DimerForm {
            k_term: 2.0 * rho.mat_mul(&c).trace().re,
            amp: -4.0 * vb.get(0, 1).abs().powi(2) * (n1 - n0),
            delta: xi0 - xi1,
        }
    }

    /// The bubble of the two-band dimer is the interband transition and
    /// the response follows the closed form; with the Drude weight of
    /// the Abel limit the regular part carries `K - D` and peaks at the
    /// transition frequency. The Drude weight of the free dimer vanishes
    /// exactly, `K = - amp / Delta`.
    #[test]
    fn two_band_dimer_against_the_closed_form() {
        let lattice = dimer();
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let integ = Integrator::new(4);
        let (window, nfft) = (26_usize, 128);
        let w = window as i64;
        let form = dimer_form(&lattice);
        let d = form.k_term + form.amp / form.delta;
        assert!(d.abs() < 1e-14, "{d:.3e}");
        let mut worst = 0.0_f64;
        for x in T0 - w..=T0 + w {
            for m in T0 - w..x {
                let tau = (x - m) as f64 * H;
                let got = bubble(x, m, &lattice, &g, &a_field, H, 0)
                    - Complex::new(form.amp * (form.delta * tau).sin(), 0.0);
                worst = worst.max(got.abs());
            }
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        let k_term = diamagnetic(T0, &lattice, &g, &a_field, H, 0);
        assert!((k_term - form.k_term).abs() < 1e-12);
        // the response D - (amp / Delta) cos (Delta tau): the accuracy
        // of the Gregory segment integral
        let mut worst = 0.0_f64;
        for s in T0 - w..=T0 {
            let tau = (T0 - s) as f64 * H;
            let want = d - (form.amp / form.delta) * (form.delta * tau).cos();
            let got = response(T0, s, &lattice, &g, &a_field, H, 0, &integ);
            worst = worst.max((got - Complex::new(want, 0.0)).abs());
        }
        assert!(worst < 1e-8, "{worst:.3e}");
        // the regular part carries K - D at the rounding level and
        // peaks at the transition frequency
        let c = conductivity(T0, window, nfft, H, Some(d), |x, s| {
            response(x, s, &lattice, &g, &a_field, H, 0, &integ)
        });
        let miss = c.weight - (form.k_term - d);
        assert!(miss.abs() < 1e-12, "{:.3e}", miss);
        assert_eq!(c.re[0], 0.0);
        assert!((c.im[0] - d).abs() < 1e-14);
        let (peak, height) = c.omega[1..]
            .iter()
            .zip(&c.re[1..])
            .max_by(|p, q| p.1.total_cmp(q.1))
            .unwrap();
        assert!(*height > 0.0);
        assert!(
            (peak - form.delta.abs()).abs() <= PI / (nfft as f64 * H),
            "{peak}"
        );
    }

    /// Section 6 for the single mode of the reference cell (V11): the
    /// analytic reference is `D = K_d + amp / Delta = 0` to the rounding,
    /// and the analytic Abel integral `I (eta, H)` misses `amp / Delta`
    /// by at most the tail `abs(amp) e^{ - eta H } / eta` plus the bias
    /// `abs(amp / Delta) eta^2 / (eta^2 + Delta^2)`, for several
    /// histories and dampings.
    #[test]
    fn abel_integral_stays_within_the_bounds() {
        let lattice = dimer();
        let form = dimer_form(&lattice);
        let modes = [Mode {
            amplitude: form.amp,
            frequency: form.delta,
        }];
        let d = drude_reference(form.k_term, &modes);
        assert!(d.abs() < 1e-14, "{d:.3e}");
        for (eta, history) in [(1.0, 3.0), (0.4, 2.5), (0.1, 10.0), (2.0, 0.7)] {
            let (tail, bias) = abel_bounds(&modes, eta, history);
            let miss = abel_integral(&modes, eta, history) - form.amp / form.delta;
            assert!(
                miss.abs() <= tail + bias,
                "{miss:.3e} {tail:.3e} {bias:.3e}"
            );
        }
    }

    /// A mode whose samples vanish on the time grid, `Omega h = 2 pi`, is
    /// missed by the Gregory sum: `drude_estimate` returns the diamagnetic
    /// term alone although the mode contributes `c / Omega` to the
    /// weight, by more than its two bounds, which cover the analytic
    /// integral alone (section 6).
    #[test]
    fn the_grid_sum_misses_a_mode() {
        let (nt, eta, k_term) = (200, 1.0, 0.7);
        let integ = Integrator::new(4);
        let omega = 2.0 * PI / H;
        let modes = [Mode {
            amplitude: 0.3,
            frequency: omega,
        }];
        let c = modes[0].amplitude;
        let chi = |t: i64, m: i64| Complex::new(c * (omega * (t - m) as f64 * H).sin(), 0.0);
        let estimate = drude_estimate(nt, k_term, chi, H, eta, &integ);
        assert!(
            (estimate - k_term).abs() < 1e-12,
            "{:.3e}",
            estimate - k_term
        );
        let (tail, bias) = abel_bounds(&modes, eta, nt as f64 * H);
        let miss = drude_reference(k_term, &modes) - estimate;
        assert!(miss > tail + bias, "{miss:.3e} {tail:.3e} {bias:.3e}");
    }

    /// The kernel of a cluster is that of the lattice of the Gamma point
    /// matched term by term (V11, section 10): the free dimer cluster,
    /// whose hopping carries the key vector of the basis displacement
    /// `0.5` of the reference cell, has the diamagnetic term and the
    /// bubble of the cell at its single k point, to the rounding.
    #[test]
    fn cluster_kernel_is_the_lattice_of_the_gamma_point() {
        let lattice = dimer();
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![(0, 1, Coupling::constant(-0.6))],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_bond_vectors(vec![vec![0.5]])
        .unwrap();
        let nt = 60;
        let contour = Contour::new(nt, 128, 4, 4, nt as f64 * H, 5.0);
        let mut g = GreenSet::zeros(&contour, SpinLayout::Dense { n_orb: 2 }, 1);
        let h_phys = cluster.one_particle(&contour);
        let hb = DenseMat::from_slice(4, 4, h_phys.block(MATSUBARA));
        from_ham(g.get_mut(KPointIdx(0), 0), 0.0, &hb, 5.0, H);
        let gl = free(&lattice, 0.0, nt);
        let a_field = vec![0.0; nt as usize + 2];
        let k_l = diamagnetic(T0, &lattice, &gl, &a_field, H, 0);
        let k_c = cluster_diamagnetic(T0, &cluster, &h_phys, &g, 0);
        assert!((k_l - k_c).abs() < 1e-13, "{:.3e}", k_l - k_c);
        let mut worst = 0.0_f64;
        for x in T0 - 10..=T0 + 10 {
            for m in T0 - 10..x {
                let a = bubble(x, m, &lattice, &gl, &a_field, H, 0);
                let b = cluster_bubble(x, m, &cluster, &h_phys, &g, 0);
                worst = worst.max((a - b).abs());
            }
        }
        assert!(worst < 1e-12, "{worst:.3e}");
    }

    /// The second axis (V11, section 9): the lattice with two sites on
    /// the diagonal of the square cell and equal hoppings along `x` and
    /// along `y` has the same diamagnetic term and the same interband
    /// bubble along the two axes.
    #[test]
    fn the_second_axis_of_the_square_lattice() {
        let c = Coupling::constant;
        let lattice = Lattice::new(
            vec![4, 4],
            vec![vec![1.0, 0.0], vec![0.0, 1.0]],
            vec![vec![0.0, 0.0], vec![0.5, 0.5]],
            1,
            vec![c(-0.4), c(0.3)],
            vec![
                Term {
                    a: 0,
                    b: 1,
                    r: vec![0, 0],
                    c: c(-0.6),
                },
                Term {
                    a: 0,
                    b: 0,
                    r: vec![1, 0],
                    c: c(-0.5),
                },
                Term {
                    a: 0,
                    b: 0,
                    r: vec![0, 1],
                    c: c(-0.5),
                },
                Term {
                    a: 1,
                    b: 1,
                    r: vec![1, 0],
                    c: c(-0.3),
                },
                Term {
                    a: 1,
                    b: 1,
                    r: vec![0, 1],
                    c: c(-0.3),
                },
            ],
            vec![c(0.0); 2],
            vec![],
            c(0.0),
        )
        .unwrap();
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let kx = diamagnetic(T0, &lattice, &g, &a_field, H, 0);
        let ky = diamagnetic(T0, &lattice, &g, &a_field, H, 1);
        assert!(
            (kx - ky).abs() < 1e-14 && kx.abs() > 1e-3,
            "{kx:.6e} {ky:.6e}"
        );
        for (x, m) in [(T0, T0 - 3), (T0 + 5, T0 - 7)] {
            let a = bubble(x, m, &lattice, &g, &a_field, H, 0);
            let b = bubble(x, m, &lattice, &g, &a_field, H, 1);
            assert!(a.abs() > 1e-3, "{a}");
            assert!((a - b).abs() < 1e-13, "{:.3e}", (a - b).abs());
        }
    }
}
