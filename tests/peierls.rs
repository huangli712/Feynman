//
// Project : QuYuan (曲院)
// File    : tests/peierls.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the Peierls phase of the cluster
//

//! The acceptance cases of the Peierls phase of the cluster (W6 of the v3
//! plan): the cluster field against the lattice field on the rings, the
//! propagator of the free dimer under the accumulated vector potential of
//! a pulse, and the conservation of the energy after the pulse.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::{Contour, ContourGreen, MATSUBARA};

use feynman::greens::{GreenSet, KPointIdx};
use feynman::model::{Cluster, Coupling, Drive, Lattice, Pulse, Term};
use feynman::sigma::{HartreeFock, KPointHartreeFock, KPointSecondBorn, SecondBorn};

use crate::util::{K, LatticeRun, Run, Solved};

use crate::util::{cluster_run, dense_difference, fourier_to_cluster, ring, ring_cluster};

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(K, 0)
}

/// The key vectors of the ring cluster of `n` sites (`n >= 3`): the
/// bonds `(i, i + 1)` carry `+ 1` and the wrap bond `(0, n - 1)` carries
/// `- 1`, the short way round the periodic ring (the flux `n A` of the
/// lattice).
fn ring_vectors(n: usize) -> Vec<Vec<f64>> {
    (0..n - 1).map(|_| vec![1.0]).chain([vec![-1.0]]).collect()
}

/// The free dimer of the hopping `1` and the key vector `key` on its
/// bond.
fn dimer_along(key: Vec<f64>) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![Coupling::constant(0.0); 2],
        vec![],
        Coupling::constant(0.0),
    )
    .unwrap()
    .with_bond_vectors(vec![key])
    .unwrap()
}

/// The free dimer of the hopping `1` and the key vector `1` on its bond.
fn keyed_dimer() -> Cluster {
    dimer_along(vec![1.0])
}

/// The largest distance of the stored elements of two scalar blocks.
fn block_distance(a: &ContourGreen, b: &ContourGreen) -> f64 {
    a.mat
        .raw()
        .iter()
        .chain(a.ret.raw())
        .chain(a.lmix.raw())
        .chain(a.less.raw())
        .zip(
            b.mat
                .raw()
                .iter()
                .chain(b.ret.raw())
                .chain(b.lmix.raw())
                .chain(b.less.raw()),
        )
        .map(|(x, y)| (*x - *y).abs())
        .fold(0.0, f64::max)
}

/// The square lattice of `nk` points per axis, one site at the origin,
/// with the hopping `t` over the lattice vector `r`, under the field
/// `pulse`.
fn square(nk: usize, r: Vec<i64>, t: f64, u: Coupling, pulse: Pulse) -> Lattice {
    Lattice::new(
        vec![nk, nk],
        vec![vec![1.0, 0.0], vec![0.0, 1.0]],
        vec![vec![0.0, 0.0]],
        1,
        vec![Coupling::constant(0.0)],
        vec![Term {
            a: 0,
            b: 0,
            r,
            c: Coupling::constant(t),
        }],
        vec![u],
        vec![],
        Coupling::constant(1.0),
    )
    .unwrap()
    .with_pulse(pulse)
}

/// The one-particle propagator `u (t, 0)` of the free dimer in the field
/// of `pulse`: `i u' = h(A) u` with the element `h_01 = exp(- i A)` and
/// `h_10` its conjugate (the key vector `1` of the bond),
/// `A (t) = - int E dt`, integrated from
/// `A = 0`, `u = 1` by the classical Runge-Kutta scheme on the multiples
/// of `hstep` up to `tmax`, `sub` substeps per step; `u` in a spin
/// channel as `[u00, u01, u10, u11]`, the entry `n` at `t = n hstep`.
fn propagator(pulse: &Pulse, hstep: f64, tmax: f64, sub: usize) -> Vec<[Complex; 4]> {
    let i = Complex::new(0.0, 1.0);
    let step = hstep / sub as f64;
    // the derivative of (A, u) at (t, y)
    let f = |t: f64, y: &[Complex; 5]| -> [Complex; 5] {
        let plus = Complex::new(y[0].re.cos(), y[0].re.sin());
        let minus = plus.conj();
        [
            Complex::new(-pulse.field(t), 0.0),
            -i * (minus * y[3]),
            -i * (minus * y[4]),
            -i * (plus * y[1]),
            -i * (plus * y[2]),
        ]
    };
    let add = |y: &[Complex; 5], k: &[Complex; 5], c: f64| -> [Complex; 5] {
        core::array::from_fn(|a| y[a] + k[a].scale(c))
    };
    let mut y = [Complex::ZERO; 5];
    y[1] = Complex::ONE;
    y[4] = Complex::ONE;
    let mut out = vec![[Complex::ONE, Complex::ZERO, Complex::ZERO, Complex::ONE]];
    let steps = (tmax / hstep) as usize * sub;
    for k in 0..steps {
        let t = k as f64 * step;
        let k1 = f(t, &y);
        let k2 = f(t + 0.5 * step, &add(&y, &k1, 0.5 * step));
        let k3 = f(t + 0.5 * step, &add(&y, &k2, 0.5 * step));
        let k4 = f(t + step, &add(&y, &k3, step));
        for a in 0..5 {
            y[a] += (k1[a] + k2[a].scale(2.0) + k3[a].scale(2.0) + k4[a]).scale(step / 6.0);
        }
        if (k + 1) % sub == 0 {
            out.push([y[1], y[2], y[3], y[4]]);
        }
    }
    out
}

/// Case P1: the rings of `N = 3, 4` sites under the Peierls pulse (the
/// quench `U: 0 -> 2` at `mu = 1`, order 2, a short grid): `G` and
/// `Sigma` of the lattice run against the cluster run with the key
/// vectors of the ring, component by component after the Fourier
/// transform, for HF and 2B: the two fields are the same, `exp(- i A D)`
/// on the hop of the key vector `D`.
#[test]
fn p1_the_cluster_field_matches_the_lattice_field() {
    let pulse = Pulse::new(1.0, 20.0, 0.1, 0.05);
    let (nt, ntau, beta, hstep) = (6, 8, 5.0, 0.05);
    for n in [3, 4] {
        let u = Coupling::driven(0.0, 2.0, Drive::step(0.0));
        let lattice = ring(n, -1.0, u.clone(), 1.0).with_pulse(pulse.clone());
        let cluster = ring_cluster(n, -1.0, u.clone(), 1.0)
            .with_bond_vectors(ring_vectors(n))
            .unwrap()
            .with_field(pulse.clone());
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        let (gh, sh) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
        let (ch, csh) = crun.solve(&mut HartreeFock::new(&cluster, nt));
        let (g2, s2) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
        let (c2, cs2) = crun.solve(&mut SecondBorn::new(&cluster, nt, hstep));
        for (name, gk, sk, gc, sc) in [("hf", &gh, &sh, &ch, &csh), ("2b", &g2, &s2, &c2, &cs2)] {
            let dg = dense_difference(&fourier_to_cluster(&run, gk), single(gc));
            let ds = dense_difference(&fourier_to_cluster(&run, sk), single(sc));
            eprintln!("P1: N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// Case P2: the free dimer of the key vector `1` under the pulse `E0 = 2`,
/// `omega = 6`, `t0 = 0.5`, `w = 0.25` (HF, a vanishing self-energy):
/// `G^R (t, 0)` equals `- i u (t, 0)`, the one-particle propagator under
/// the vector potential accumulated over the pulse, by a Runge-Kutta
/// reference; after the pulse the hopping is back to its initial value,
/// yet `G^R (t, 0)` keeps the history (it differs from the free
/// propagator), while the relative propagator `G^R (t, t')` of two late
/// times is the free one (the symmetric pulse has no net area).
#[test]
fn p2_the_phase_accumulates_over_the_pulse() {
    let pulse = Pulse::new(2.0, 6.0, 0.5, 0.25);
    let cluster = keyed_dimer().with_field(pulse.clone());
    let (nt, hstep) = (60, 0.05);
    let run = Run::with_grid(&cluster, 2, 0.5, nt, 32, 5.0, hstep);
    let (g, _) = run.solve(&mut HartreeFock::new(&cluster, nt));
    let gb = g.get(K, 0);
    let want = propagator(&pulse, hstep, nt as f64 * hstep, 100);
    let i = Complex::new(0.0, 1.0);
    let mut worst = 0.0f64;
    for n in [10, 20, 30, 40, 50, 60] {
        let blk = gb.ret.block(gb.ret.idx(n, 0));
        for (a, b) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            let got = blk[(2 * a) * 4 + 2 * b];
            let w = -i * want[n as usize][a * 2 + b];
            worst = worst.max((got - w).abs());
        }
    }
    // the history after the pulse: G^R_10 (3, 0) against the free -sin (3)
    let late = gb.ret.block(gb.ret.idx(60, 0))[2 * 4];
    let free = -3.0f64.sin();
    // the relative propagator of two late times: G^R_10 (t, t') = -sin (t - t')
    let mut relative = 0.0f64;
    for (n, m) in [(55, 50), (60, 50), (60, 55)] {
        let got = gb.ret.block(gb.ret.idx(n, m))[2 * 4];
        relative = relative.max((got + ((n - m) as f64 * hstep).sin()).abs());
    }
    let history = (late - free).abs();
    eprintln!(
        "P2: G^R vs the accumulated propagator {worst:.3e}; after the pulse |G^R_10 (3, 0) - free| {history:.3e}, relative propagator {relative:.3e}"
    );
    // measured 4.4e-4, 3.8e-2 and 1.4e-4 (order 2, both profiles)
    assert!(worst <= 2e-3, "{worst:.3e}");
    assert!(history >= 1e-2, "{history:.3e}");
    assert!(relative <= 1e-3, "{relative:.3e}");
}

/// Case P3: the ring of `N = 4` sites at `U = 1`, `mu = 1` under the
/// Peierls pulse (2B): after the pulse the total energy stays constant,
/// the particle number is conserved throughout; the drift is compared
/// with the drift of the same ring without the pulse.
#[test]
fn p3_energy_is_conserved_after_the_pulse() {
    let pulse = Pulse::new(1.0, 6.0, 0.4, 0.15);
    let (nt, hstep) = (60, 0.05);
    let t_end = 1.5;
    let mut runs = Vec::new();
    for driven in [false, true] {
        let cluster = ring_cluster(4, -1.0, Coupling::constant(1.0), 1.0)
            .with_bond_vectors(ring_vectors(4))
            .unwrap();
        let cluster = if driven {
            cluster.with_field(pulse.clone())
        } else {
            cluster
        };
        let run = Run::with_grid(&cluster, 2, 0.5, nt, 32, 5.0, hstep);
        let mut born = SecondBorn::new(&cluster, nt, hstep);
        let (g, sigma) = run.solve(&mut born);
        let s = Solved::new(&run, &g, &sigma, &|tstp| {
            born.sigma_hartree_at(tstp).clone()
        });
        let (dn, de) = s.conservation(hstep, t_end);
        let change = s.etot[(t_end / hstep) as usize] - s.etot[0];
        eprintln!(
            "P3: pulse {driven}: |dN|/N {dn:.3e}, |dE|/N after the pulse {de:.3e}, the change of the energy up to t = {t_end} {change:.3e}"
        );
        runs.push((dn, de, change));
    }
    let ((dn0, de0, change0), (dn, de, change)) = (runs[0], runs[1]);
    // measured (order 2, both profiles): 2.2e-3 and 1.9e-3 with and
    // without the pulse
    assert!(
        dn <= 6e-3 && de <= 6e-3,
        "pulse: |dN|/N {dn:.3e}, |dE|/N {de:.3e}"
    );
    // the drift after the pulse is the drift of the field-free ring
    assert!(
        dn <= 2.0 * dn0 + 1e-6 && de <= 2.0 * de0 + 1e-6,
        "free {dn0:.3e} {de0:.3e}, pulse {dn:.3e} {de:.3e}"
    );
    // the field acts: the energy of the driven ring differs from the one
    // of the field-free ring (measured 1.5e-4)
    let gap = (change - change0).abs();
    assert!(gap >= 1e-5, "{gap:.3e}");
}

/// Case P4 (V8 of the v4 plan): on the square lattice the field along the
/// second axis is the field along the first axis of the lattice with `x`
/// and `y` exchanged. The `3 x 3` lattice with the hopping over `(1, 0)`
/// under the field along `x`, and the one with the hopping over `(0, 1)`
/// under the field along `y` (2B, the quench `U: 0 -> 2`): `G` of the k
/// point `(kx, ky)` of the first against `(ky, kx)` of the second. The
/// field along `x` on the second lattice does not act (the hopping has no
/// component along the field).
#[test]
fn p4_the_second_axis_is_the_first_axis_after_the_swap() {
    let pulse = Pulse::new(1.0, 6.0, 0.5, 0.25);
    let (nt, ntau, beta, hstep) = (6, 8, 5.0, 0.05);
    let quench = |u1: f64| Coupling::driven(0.0, u1, Drive::step(0.0));
    let x = square(3, vec![1, 0], -1.0, quench(2.0), pulse.clone());
    let y = square(
        3,
        vec![0, 1],
        -1.0,
        quench(2.0),
        pulse.clone().along(vec![0.0, 1.0]),
    );
    let unacted = square(3, vec![0, 1], -1.0, quench(2.0), pulse);
    let run_x = LatticeRun::with_grid(&x, 2, 0.5, nt, ntau, beta, hstep);
    let run_y = LatticeRun::with_grid(&y, 2, 0.5, nt, ntau, beta, hstep);
    let run_u = LatticeRun::with_grid(&unacted, 2, 0.5, nt, ntau, beta, hstep);
    let (gx, _) = run_x.solve(&mut KPointSecondBorn::new(&x, nt, hstep));
    let (gy, _) = run_y.solve(&mut KPointSecondBorn::new(&y, nt, hstep));
    let (gu, _) = run_u.solve(&mut KPointSecondBorn::new(&unacted, nt, hstep));
    let (mut swapped, mut separate) = (0.0f64, 0.0f64);
    for k in 0..x.nk() {
        let m = x.grid().multi(KPointIdx(k));
        let k_y = y.grid().index(&[m[1], m[0]]);
        let bx = gx.get(KPointIdx(k), 0);
        swapped = swapped.max(block_distance(bx, gy.get(k_y, 0)));
        separate = separate.max(block_distance(bx, gu.get(k_y, 0)));
    }
    eprintln!("P4: the swapped k points {swapped:.3e}; the unacted field {separate:.3e}");
    assert!(swapped <= 1e-12, "{swapped:.3e}");
    assert!(separate >= 1e-3, "{separate:.3e}");
}

/// Case P5: a cluster whose key vector points along `y` under the field
/// along `y` is the cluster with the key vector along `x` under the field
/// along `x`: the Hamiltonian of the free dimer in the field of the pulse
/// `E0 = 2`, `omega = 6`, `t0 = 0.5`, `w = 0.25`, block by block.
#[test]
fn p5_a_key_vector_along_y_equals_one_along_x() {
    let pulse = Pulse::new(2.0, 6.0, 0.5, 0.25);
    let along_x = dimer_along(vec![1.0, 0.0]).with_field(pulse.clone());
    let along_y = dimer_along(vec![0.0, 1.0]).with_field(pulse.along(vec![0.0, 1.0]));
    let (nt, h) = (6, 0.05);
    let contour = Contour::new(nt, 8, 2, 2, nt as f64 * h, 5.0);
    let a_x = along_x.vector_potential(2, nt, h);
    let a_y = along_y.vector_potential(2, nt, h);
    assert_eq!(a_x, a_y);
    let hx = along_x.hamiltonian_in_field(&contour, 0.0, &a_x);
    let hy = along_y.hamiltonian_in_field(&contour, 0.0, &a_y);
    let mut worst = 0.0f64;
    for tstp in MATSUBARA..=nt {
        for (x, y) in hx.block(tstp).iter().zip(hy.block(tstp)) {
            worst = worst.max((*x - *y).abs());
        }
    }
    eprintln!("P5: the Hamiltonian along y against the one along x {worst:.3e}");
    assert!(worst <= 1e-15, "{worst:.3e}");
}

/// Case P6 (V8 of the v4 plan): a table sampled from the Gaussian pulse
/// `E0 = 2`, `omega = 6`, `t0 = 0.5`, `w = 0.25` against the pulse: the
/// error of the linear interpolation at the midpoints of the samples is
/// of the second order in the spacing of the samples; the table carries
/// the samples themselves and vanishes outside them.
#[test]
fn p6_a_sampled_pulse_converges_with_the_second_order() {
    let pulse = Pulse::new(2.0, 6.0, 0.5, 0.25);
    let (t_lo, t_hi) = (0.0, 1.5);
    let midpoint_error = |samples: usize| {
        let dt = (t_hi - t_lo) / samples as f64;
        let time = |j: usize| t_lo + j as f64 * dt;
        let table = Pulse::sampled(
            (0..=samples)
                .map(|j| (time(j), pulse.field(time(j))))
                .collect(),
        );
        (0..samples)
            .map(|j| {
                let t = time(j) + 0.5 * dt;
                (table.field(t) - pulse.field(t)).abs()
            })
            .fold(0.0, f64::max)
    };
    let (e1, e2, e3) = (midpoint_error(10), midpoint_error(20), midpoint_error(40));
    eprintln!("P6: the midpoint error {e1:.3e} / {e2:.3e} / {e3:.3e} at 10 / 20 / 40 samples");
    assert!(e1 / e2 > 3.5 && e2 / e3 > 3.5, "{e1:.3e} {e2:.3e} {e3:.3e}");
    let dt = (t_hi - t_lo) / 20.0;
    let table = Pulse::sampled(
        (0..=20)
            .map(|j| {
                let t = t_lo + j as f64 * dt;
                (t, pulse.field(t))
            })
            .collect(),
    );
    assert!(table.is_table());
    for j in 0..=20 {
        let t = t_lo + j as f64 * dt;
        assert_eq!(table.field(t), pulse.field(t), "{j}");
    }
    assert_eq!(table.field(t_lo - 0.1), 0.0);
    assert_eq!(table.field(t_hi + 0.1), 0.0);
}
