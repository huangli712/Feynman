//
// Project : QuYuan (曲院)
// File    : tests/spectral_ed.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the spectral observables against the exact evolution
//

//! The spectral observables against the exact evolution (V17 (a) of the
//! v5 plan; `docs/acceptance/v5-index.md`, section 3), on the grid
//! `nt = 40`, `ntau = 64`, `hstep = 0.05`, `beta = 5`, at the probe step
//! 20 with the window 10: the spectral function of a probe step under
//! the cluster approximations against the exact spectrum of the same
//! window (`util::ed_sampled`: the exact-diagonalization evolution
//! sampled on the pairs the transform reads).
//!
//! *Remarks* : *The cases*
//!
//! - L1, L2: the spectral function of `ldos.txt` of the Hubbard atom
//!   after the interaction quench `U: 0 -> U` and of the asymmetric
//!   dimer in equilibrium (the interaction present in the initial state),
//!   with the weak-coupling exponents of `tests/toa.rs`, case E2: an
//!   approximation exact through the second order of the self-energy
//!   errs at the third order in a one-body observable, one exact through
//!   the third order at the fourth; the Hartree-Fock theory errs at the
//!   second order. The dimer is taken in equilibrium: after the quench
//!   the error of its spectrum in the largest absolute difference has
//!   no cubic window on this grid (the transient of the two-particle
//!   excitations), in equilibrium it has.
//! - L3: the moment of the photoemission intensity `tr_pes.txt` of the
//!   reference cell of the dimer: the integral over the full grid equals
//!   the occupation of the same solution averaged with the weights of
//!   the probe, the free one against the exact occupation.
//! - L4: the self-energy `self_energy.txt` of the atom (a lattice of one
//!   cell) against its closed form, with the exponents of L1.
//!
//! *Remarks* : *The couplings of the exponents*
//!
//! The couplings of an approximation are `lambda U1`,
//! `lambda = 1 / 2, 1 / 4, 1 / 8`, with the amplitude `U1` chosen so
//! that its error stays inside its power law and above the floor of the
//! propagation (the error of the free spectrum, `4e-10` on the atom and
//! `2e-8` on the dimer): the second-order approximations (the second
//! Born, GW and the ladders where they err at the third order) take
//! `U1 = 1 / 2`, since the error of the spectrum of the dimer leaves
//! the cubic regime above `U ~ 0.3`; the approximations exact through
//! the third order (FLEX, TOA and the particle-particle ladder of the
//! atom) take `U1 = 2`, their error being a power of the coupling
//! higher; the Hartree-Fock theory takes `U1 = 1`.
//!
//! *Remarks* : *The particle-particle ladder of the atom*
//!
//! On the atom the particle-particle ladder errs at the fourth order
//! too: the only two-particle state is the doubly occupied atom, a
//! single level, and the ladder sums the scattering of a pair off it
//! exactly.
//!
//! *Remarks* : *The self-energy of the atom*
//!
//! The thermal state of the free atom is diagonal in the number states,
//! which are the eigenstates of the quenched Hamiltonian too: the state
//! does not move after the quench, and the exact kernels are functions
//! of the difference of the two times, with the initial occupation
//! `n = f (xi0)`. The Dyson equation `G = G0 + G0 Sigma G` then reads
//! `Sigma (omega) = G0^-1 - G^-1` in frequency space,
//!
//! ```text
//! G^R (tau) = - i [ ( 1 - n ) e^{ - i xi0 tau } + n e^{ - i ( xi0 + U ) tau } ],
//! Sigma (omega) = U n + U^2 n ( 1 - n ) / [ omega - xi0 - U ( 1 - n ) ],
//! ```
//!
//! so the two-time part on the samples of the window is
//! `- i U^2 n ( 1 - n ) e^{ - i [ xi0 + U ( 1 - n ) ] tau }` and the
//! instantaneous part is `U n`. The exact-diagonalization kernel is
//! checked against the closed form on the samples of the window.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::ops::RangeInclusive;
use std::time::Instant;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::observables::density_matrix;

use feynman::ed::{HubbardModel, RealTimeEvolution};
use feynman::greens::{GreenSet, KPointIdx};
use feynman::model::{Cluster, Coupling, Drive, Lattice, Term};
use feynman::observables::{
    Spectrum, WindowShape, ldos_rows_cluster, pes_spectrum, spectral_diagonal_shaped,
    wigner_elements_shaped,
};
use feynman::sigma::{
    Flex, GW, HartreeFock, KPointFlex, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH,
    KPointTPP, KPointToa, SecondBorn, TMatrixPH, TMatrixPP, Toa,
};

use util::{HSTEP, K, LatticeRun, Run, asymmetric_dimer, ed_sampled, quench_atom, sampled};

/// The real-time steps of the grid (`tmax = 2`).
const NT: i64 = 40;

/// The Matsubara intervals of the grid.
const NTAU: i64 = 64;

/// The inverse temperature of the grid.
const BETA: f64 = 5.0;

/// The probe step of the cases.
const T: i64 = 20;

/// The half-length of the window, in steps.
const WINDOW: usize = 10;

/// The padded length of the transforms of the spectral function and of
/// the self-energy.
const NFFT: usize = 256;

/// The padded length of the photoemission intensity (`nfft >= 4 window + 2`).
const NFFT_PES: usize = 128;

/// The couplings `lambda` of the weak-coupling range.
const LAMBDAS: [f64; 3] = [0.5, 0.25, 0.125];

/// The chemical potential of the atom (`eps = 0`): its level
/// `xi0 = - mu` lies away from half filling.
const ATOM_MU: f64 = 0.5;

/// The level of the atom relative to the chemical potential.
const XI0: f64 = -ATOM_MU;

/// The frozen threshold of the error of the free spectrum (the accuracy
/// of the propagation of the free solution on the grid).
const FREE_TOLERANCE: f64 = 1.0e-7;

/// The frozen threshold of the moment of the free photoemission
/// intensity against the exact occupation.
const PES_FREE_TOLERANCE: f64 = 1.0e-6;

/// The frozen threshold of the moment of the interacting photoemission
/// intensity against the occupation of the same solution.
const PES_TOLERANCE: f64 = 1.0e-12;

/// The frozen threshold of the exact kernel against its closed form on
/// the samples of the window.
const CLOSED_FORM_TOLERANCE: f64 = 1.0e-12;

/// The systems of the cases, one orbital per site.
#[derive(Clone, Copy)]
enum System {
    /// The Hubbard atom: `eps = 0`, `mu = 0.5`, the quench `U: 0 -> U`
    /// at `t = 0`.
    Atom,

    /// The asymmetric dimer in equilibrium: the levels `- 0.4` and
    /// `0.6`, the hopping `1`, `mu = 0.1`, the interaction `U` from the
    /// start.
    Dimer,
}

impl System {
    /// The name in the messages.
    fn name(self) -> &'static str {
        match self {
            System::Atom => "atom",
            System::Dimer => "asymmetric dimer",
        }
    }

    /// The sites.
    fn sites(self) -> usize {
        match self {
            System::Atom => 1,
            System::Dimer => 2,
        }
    }

    /// The exact-diagonalization models at the coupling `u`: the one of
    /// the initial state and the one of the real axis (the same for the
    /// dimer in equilibrium).
    fn models(self, u: f64) -> (HubbardModel, HubbardModel) {
        match self {
            System::Atom => (
                HubbardModel::new(1, vec![0.0], vec![], vec![0.0], ATOM_MU),
                HubbardModel::new(1, vec![0.0], vec![], vec![u], ATOM_MU),
            ),
            System::Dimer => {
                let model =
                    HubbardModel::new(2, vec![-0.4, 0.6], vec![(0, 1, 1.0)], vec![u; 2], 0.1);
                (model.clone(), model)
            }
        }
    }

    /// The cluster at the coupling `u`.
    fn cluster(self, u: f64) -> Cluster {
        match self {
            System::Atom => quench_atom(u, ATOM_MU),
            System::Dimer => asymmetric_dimer(Coupling::constant(u)),
        }
    }

    /// The same system as a lattice of one cell: the reference cell of
    /// the Gamma point (`docs/theory/optical.md`, section 6), the
    /// spin-orbital `2 o + sigma` of the cluster being the site-orbital
    /// `o` of the spin `sigma` block.
    fn cell(self, u: f64) -> Lattice {
        let (onsite, basis, hopping) = match self {
            System::Atom => (vec![0.0], vec![vec![0.0]], Vec::new()),
            System::Dimer => (
                vec![-0.4, 0.6],
                vec![vec![0.0], vec![1.0]],
                vec![Term {
                    a: 0,
                    b: 1,
                    r: vec![0],
                    c: Coupling::constant(1.0),
                }],
            ),
        };
        let interaction = match self {
            System::Atom => Coupling::driven(0.0, u, Drive::step(0.0)),
            System::Dimer => Coupling::constant(u),
        };
        Lattice::new(
            vec![1],
            vec![vec![1.0]],
            basis,
            1,
            onsite.iter().map(|x| Coupling::constant(*x)).collect(),
            hopping,
            vec![interaction; onsite.len()],
            Vec::new(),
            Coupling::constant(match self {
                System::Atom => ATOM_MU,
                System::Dimer => 0.1,
            }),
        )
        .unwrap()
    }

    /// The exact evolution at the coupling `u`.
    fn evolution(self, u: f64) -> RealTimeEvolution {
        let (model0, model1) = self.models(u);
        RealTimeEvolution::new(&model0, &model1, BETA)
    }

    /// The exact spectrum of the probe step at the coupling `u`: the
    /// spin-orbitals of the dense block, the Hann window of the
    /// observables.
    fn exact(self, u: f64) -> Spectrum {
        let (_, model1) = self.models(u);
        let evolution = self.evolution(u);
        let d = 2 * self.sites();
        ed_sampled(
            &evolution,
            &model1,
            &(0..d).collect::<Vec<_>>(),
            T,
            WINDOW,
            HSTEP,
        )
        .spectrum(WINDOW, NFFT, HSTEP)
    }
}

/// The approximations of the cases.
#[derive(Clone, Copy)]
enum Approx {
    /// The Hartree-Fock theory.
    Hf,

    /// The second Born approximation.
    Born,

    /// GW.
    Gw,

    /// The particle-particle ladder.
    Tpp,

    /// The particle-hole ladder.
    Tph,

    /// FLEX.
    Flex,

    /// The third-order approximation.
    Toa,
}

impl Approx {
    /// The approximations of the cases.
    const ALL: [Approx; 7] = [
        Approx::Hf,
        Approx::Born,
        Approx::Gw,
        Approx::Tpp,
        Approx::Tph,
        Approx::Flex,
        Approx::Toa,
    ];

    /// The name in the tables.
    fn name(self) -> &'static str {
        match self {
            Approx::Hf => "hf",
            Approx::Born => "2b",
            Approx::Gw => "gw",
            Approx::Tpp => "tpp",
            Approx::Tph => "tph",
            Approx::Flex => "flex",
            Approx::Toa => "toa",
        }
    }

    /// The amplitude `U1` of the couplings `lambda U1` of the exponents
    /// on `system`: `1 / 2` where the error starts at the third order,
    /// `2` where it starts at the fourth, `1` for the Hartree-Fock
    /// theory.
    fn amplitude(self, system: System) -> f64 {
        let fourth = matches!(
            (system, self),
            (System::Atom, Approx::Tpp | Approx::Flex | Approx::Toa)
                | (System::Dimer, Approx::Flex | Approx::Toa)
        );
        match self {
            Approx::Hf => 1.0,
            _ if fourth => 2.0,
            _ => 0.5,
        }
    }

    /// The asserted range of the weak-coupling exponent on `system`: the
    /// same ranges as `tests/toa.rs`, case E2.
    fn range(self, system: System) -> RangeInclusive<f64> {
        match self {
            Approx::Hf => 1.7..=2.6,
            Approx::Flex | Approx::Toa => 3.5..=5.0,
            Approx::Tpp if matches!(system, System::Atom) => 3.5..=5.0,
            _ => 2.7..=3.6,
        }
    }

    /// Solves `cluster` on `run`: `G`.
    fn cluster(self, run: &Run, cluster: &Cluster) -> GreenSet {
        let nt = run.contour.nt;
        match self {
            Approx::Hf => run.solve(&mut HartreeFock::new(cluster, nt)).0,
            Approx::Born => run.solve(&mut SecondBorn::new(cluster, nt, HSTEP)).0,
            Approx::Gw => run.solve(&mut GW::new(cluster, nt, HSTEP)).0,
            Approx::Tpp => run.solve(&mut TMatrixPP::new(cluster, nt, HSTEP)).0,
            Approx::Tph => run.solve(&mut TMatrixPH::new(cluster, nt, HSTEP)).0,
            Approx::Flex => run.solve(&mut Flex::new(cluster, nt, HSTEP)).0,
            Approx::Toa => run.solve(&mut Toa::new(cluster, nt, HSTEP)).0,
        }
    }

    /// Solves `lattice` on `run`: `G`, the two-time self-energy and the
    /// instantaneous self-energy of the spin `spin` at the site-orbital
    /// `0` of the probe step.
    fn lattice(
        self,
        run: &LatticeRun,
        lattice: &Lattice,
        spin: usize,
    ) -> (GreenSet, GreenSet, f64) {
        let nt = run.contour.nt;
        macro_rules! solve {
            ($make:expr, $a:ident) => {{
                let mut $a = $make;
                let (g, sigma) = run.solve(&mut $a);
                let inst = $a.sigma_at(T, 0, spin).get(0, 0).re;
                (g, sigma, inst)
            }};
        }
        match self {
            Approx::Hf => solve!(KPointHartreeFock::new(lattice, nt), a),
            Approx::Born => solve!(KPointSecondBorn::new(lattice, nt, HSTEP), a),
            Approx::Gw => solve!(KPointGW::new(lattice, nt, HSTEP), a),
            Approx::Tpp => solve!(KPointTPP::new(lattice, nt, HSTEP), a),
            Approx::Tph => solve!(KPointTPH::new(lattice, nt, HSTEP), a),
            Approx::Flex => solve!(KPointFlex::new(lattice, nt, HSTEP), a),
            Approx::Toa => solve!(KPointToa::new(lattice, nt, HSTEP), a),
        }
    }
}

/// The errors of `measure (k, u)` at the couplings `lambda U1`,
/// `lambda = 1 / 2, 1 / 4, 1 / 8`, of `approx` in `case` and the local
/// exponents `log2 ( e (lambda) / e (lambda / 2) )` (`k` the index of
/// the coupling): printed; the exponents outside the range of the
/// approximation on `system` are returned.
fn exponents(
    case: &str,
    system: System,
    approx: Approx,
    measure: impl Fn(usize, f64) -> f64,
) -> Vec<String> {
    let u1 = approx.amplitude(system);
    let couplings = LAMBDAS.map(|lambda| lambda * u1);
    let error: [f64; 3] = std::array::from_fn(|k| measure(k, couplings[k]));
    let mut outside = Vec::new();
    for (k, u) in couplings.iter().enumerate() {
        eprintln!("{case}: {}, U = {u}: error {:.6e}", approx.name(), error[k]);
    }
    for k in 1..3 {
        let x = (error[k - 1] / error[k]).log2();
        eprintln!(
            "{case}: {}, U = {}: exponent {x:.4}",
            approx.name(),
            couplings[k]
        );
        if !approx.range(system).contains(&x) {
            outside.push(format!(
                "{case}: U = {}, {}: exponent {x:.4}",
                couplings[k],
                approx.name()
            ));
        }
    }
    outside
}

/// The largest absolute difference of the last column of two tables of
/// the same rows.
fn gap(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    assert_eq!(a.len(), b.len(), "{} rows against {}", a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| (x[3] - y[3]).abs())
        .fold(0.0, f64::max)
}

/// The error of `ldos.txt` (the spin sum per site-orbital, every
/// frequency of the grid) of `approx` at the coupling `u` against the
/// exact spectrum `exact` of the probe step.
fn ldos_error(system: System, approx: Approx, u: f64, exact: &Spectrum) -> f64 {
    let cluster = system.cluster(u);
    let run = Run::with_block(&cluster, 4, 0.5, NT, NTAU, BETA, HSTEP);
    let g = approx.cluster(&run, &cluster);
    let found = spectral_diagonal_shaped(WindowShape::Hann, g.get(K, 0), T, WINDOW, NFFT, HSTEP);
    gap(
        &ldos_rows_cluster(&found, system.sites(), 1, None),
        &ldos_rows_cluster(exact, system.sites(), 1, None),
    )
}

/// The cases L1 and L2: `ldos.txt` of `system` against the exact
/// spectrum.
fn ldos_exponents(system: System) {
    let started = Instant::now();
    let case = format!("ldos {}", system.name());
    // the free spectrum against the exact one: the sampling, the reader
    // and the observable agree
    let free = ldos_error(system, Approx::Born, 0.0, &system.exact(0.0));
    eprintln!("{case}: the free spectrum against the exact one {free:.3e}");
    assert!(
        free <= FREE_TOLERANCE,
        "{case}: the free spectrum {free:.3e}"
    );
    let mut outside = Vec::new();
    for approx in Approx::ALL {
        let exact: Vec<Spectrum> = LAMBDAS
            .iter()
            .map(|&lambda| system.exact(lambda * approx.amplitude(system)))
            .collect();
        outside.extend(exponents(&case, system, approx, |k, u| {
            ldos_error(system, approx, u, &exact[k])
        }));
    }
    eprintln!("{case}: {:.1} s", started.elapsed().as_secs_f64());
    assert!(outside.is_empty(), "{}", outside.join("; "));
}

/// Case L1: the spectral function of the Hubbard atom after the quench.
#[test]
fn l1_ldos_exponent_on_the_atom() {
    ldos_exponents(System::Atom);
}

/// Case L2: the spectral function of the asymmetric dimer in
/// equilibrium.
#[test]
fn l2_ldos_exponent_on_the_asymmetric_dimer() {
    ldos_exponents(System::Dimer);
}

/// The weights of the probe of the window of `tr_pes` (`w_a = [ 1 +
/// cos (pi a / window) ] / 2`), squared: the intensity carries the
/// product of the two weights.
fn probe_weight(a: i64) -> f64 {
    let w = 0.5 * (1.0 + (PI * a.unsigned_abs() as f64 / WINDOW as f64).cos());
    w * w
}

/// The moment of the photoemission intensity of the site-orbital `o` of
/// the solution `g` of the reference cell: the integral of `I_oo` over
/// the full grid of the frequencies, the spin sum.
fn photoemission_moment(g: &GreenSet, o: usize) -> f64 {
    (0..2)
        .map(|spin| {
            let gb = g.get(KPointIdx(0), spin);
            let s = pes_spectrum(|x, y| gb.get_less(x, y, o, o), T, WINDOW, NFFT_PES, HSTEP);
            s.a.iter().map(|m| m.get(0, 0).re).sum::<f64>() * s.domega
        })
        .sum()
}

/// The occupation of the site-orbital `o` of the solution `g` of the
/// reference cell averaged with the squared weights of the probe:
/// `sum_a w_a^2 n (T + a) / sum_a w_a^2`.
fn probe_occupation(g: &GreenSet, o: usize) -> f64 {
    let (mut sum, mut norm) = (0.0f64, 0.0f64);
    for a in -(WINDOW as i64)..=WINDOW as i64 {
        sum += probe_weight(a)
            * (0..2)
                .map(|spin| {
                    density_matrix(g.get(KPointIdx(0), spin), T + a)
                        .get(o, o)
                        .re
                })
                .sum::<f64>();
        norm += probe_weight(a);
    }
    sum / norm
}

/// Case L3: the moment of the photoemission intensity of the reference
/// cell of the dimer (the second Born): the free one at `U = 0` against
/// the exact occupation averaged with the same weights, the interacting
/// one at `U = 1 / 2` against the occupation of the same solution
/// averaged with the same weights.
#[test]
fn l3_photoemission_moment() {
    let system = System::Dimer;
    let (free, interacting) = (0.0, 0.5);
    let solve = |u: f64| {
        let lattice = system.cell(u);
        let run = LatticeRun::with_grid(&lattice, 4, 0.5, NT, NTAU, BETA, HSTEP);
        Approx::Born.lattice(&run, &lattice, 0).0
    };
    let (g_free, g_interacting) = (solve(free), solve(interacting));
    let evolution = system.evolution(free);
    let (_, model1) = system.models(free);
    let mut worst_free = 0.0f64;
    let mut worst_interacting = 0.0f64;
    for o in 0..system.sites() {
        // the exact occupation of the free dimer, averaged with the same
        // weights
        let exact = (-(WINDOW as i64)..=WINDOW as i64)
            .map(|a| {
                probe_weight(a)
                    * (0..2)
                        .map(|sigma| evolution.density(&model1, o, sigma, (T + a) as f64 * HSTEP))
                        .sum::<f64>()
            })
            .sum::<f64>()
            / (-(WINDOW as i64)..=WINDOW as i64)
                .map(probe_weight)
                .sum::<f64>();
        let moment_free = photoemission_moment(&g_free, o);
        let moment_interacting = photoemission_moment(&g_interacting, o);
        let occupation = probe_occupation(&g_interacting, o);
        eprintln!(
            "L3: site-orbital {o}: the free moment {moment_free:.12} against the exact occupation {exact:.12}; the interacting moment {moment_interacting:.12} against its occupation {occupation:.12}"
        );
        worst_free = worst_free.max((moment_free - exact).abs());
        worst_interacting = worst_interacting.max((moment_interacting - occupation).abs());
    }
    eprintln!("L3: the free moment against the exact occupation {worst_free:.3e}");
    eprintln!("L3: the interacting moment against its occupation {worst_interacting:.3e}");
    assert!(
        worst_free <= PES_FREE_TOLERANCE,
        "L3: the free moment {worst_free:.3e}"
    );
    assert!(
        worst_interacting <= PES_TOLERANCE,
        "L3: the interacting moment {worst_interacting:.3e}"
    );
}

/// The error of `self_energy.txt` (the spin `0`, the site-orbital `0`,
/// every frequency of the grid) of `approx` on the atom at the coupling
/// `u` against the closed form: the instantaneous part `U n` and the
/// two-time part
/// `- i U^2 n ( 1 - n ) e^{ - i [ xi0 + U ( 1 - n ) ] tau }`, through
/// the same window transform.
fn self_energy_error(approx: Approx, u: f64, n: f64) -> f64 {
    let lattice = System::Atom.cell(u);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, NT, NTAU, BETA, HSTEP);
    let (_, sigma, inst) = approx.lattice(&run, &lattice, 0);
    let sb = sigma.get(KPointIdx(0), 0);
    let found = wigner_elements_shaped(
        WindowShape::Hann,
        1,
        &[(0, 0)],
        |t, tp| sb.ret.block(sb.ret.idx(t, tp)),
        T,
        WINDOW,
        NFFT,
        HSTEP,
    );
    let (c, z) = (u * u * n * (1.0 - n), XI0 + u * (1.0 - n));
    let exact = sampled(T, &[0], WINDOW, HSTEP, |_, _, t, tp| {
        Complex::new(0.0, -c) * Complex::new(0.0, -z * (t - tp)).exp()
    });
    let reference = wigner_elements_shaped(
        WindowShape::Hann,
        1,
        &[(0, 0)],
        |t, tp| exact.read(t, tp),
        T,
        WINDOW,
        NFFT,
        HSTEP,
    );
    found
        .iter()
        .zip(&reference)
        .map(|(f, e)| {
            let (re, im) = (f.get(0, 0), e.get(0, 0));
            ((inst + re.re - (u * n + im.re)).abs()).max((re.im - im.im).abs())
        })
        .fold(0.0, f64::max)
}

/// Case L4: the self-energy of the atom after the quench against the
/// closed form, with the exponents of L1.
#[test]
fn l4_self_energy_of_the_atom() {
    let started = Instant::now();
    let system = System::Atom;
    // the occupation of the free atom per spin, `n = f (xi0)`
    let n = 1.0 / (1.0 + (BETA * XI0).exp());
    let case = "self_energy atom";
    for lambda in LAMBDAS {
        let u = lambda;
        let (_, model1) = system.models(u);
        let evolution = system.evolution(u);
        // the exact kernel against the closed form on the samples of the
        // window
        let ed = ed_sampled(&evolution, &model1, &[0], T, WINDOW, HSTEP);
        let form = sampled(T, &[0], WINDOW, HSTEP, |_, _, t, tp| {
            let tau = t - tp;
            Complex::new(0.0, -1.0)
                * ((1.0 - n) * Complex::new(0.0, -XI0 * tau).exp()
                    + n * Complex::new(0.0, -(XI0 + u) * tau).exp())
        });
        let worst = ed.difference(&form);
        eprintln!("{case}: U = {u}: the exact kernel against the closed form {worst:.3e}");
        assert!(
            worst <= CLOSED_FORM_TOLERANCE,
            "{case}: U = {u}: the exact kernel against the closed form {worst:.3e}"
        );
    }
    let mut outside = Vec::new();
    for approx in Approx::ALL {
        outside.extend(exponents(case, system, approx, |_, u| {
            self_energy_error(approx, u, n)
        }));
    }
    eprintln!("{case}: {:.1} s", started.elapsed().as_secs_f64());
    assert!(outside.is_empty(), "{}", outside.join("; "));
}
