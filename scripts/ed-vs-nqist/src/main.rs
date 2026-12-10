use feynman::ed::{HolsteinModel, HubbardModel, ThermalState};
use nqist::ed::{BathCoupling, EdReference, PhononCoupling, PhononSpec};
use nqist::hamilton::LocalHamiltonian;
use nqist::hilbert::{SectorClass, build};

use feynman::ed::thermal_values;

use std::env;
use std::process::exit;

/// The tolerance of `--check`: far above the round-off of the recorded
/// differences (6.7e-16 on the Hubbard models, 1.4e-14 with the phonons),
/// far below the change of an eigenvalue, of a matrix element or of a
/// thermal average.
const TOLERANCE: f64 = 1.0e-12;

/// The `--check` flag from the command line: with it the worst difference
/// stands against `TOLERANCE` and the script exits with the code 1 when
/// it exceeds it.
fn check() -> bool {
    let mut check = false;
    for arg in env::args().skip(1) {
        match arg.as_str() {
            "--check" => check = true,
            other => panic!("usage: cargo run --release -- [--check], got {other}"),
        }
    }
    check
}

fn report(name: &str, a: f64, b: f64, worst: &mut f64) {
    let d = (a - b).abs();
    *worst = worst.max(d);
    println!("  {name:<14} feynman {a:>16.12}  nqist {b:>16.12}  diff {d:.3e}");
}

fn main() {
    let check = check();
    let beta = 5.0;
    let (u, mu) = (1.7, 0.6);
    let mut worst = 0.0f64;
    println!("atom: U {u}, mu {mu}, beta {beta}");
    let fey = HubbardModel::new(1, vec![0.0], vec![], vec![u], mu);
    let st = ThermalState::new(&fey, beta);
    let hs = build(1, SectorClass::SpinResolved);
    let ham = LocalHamiltonian::SingleBand {
        mu,
        u: vec![u],
        eps_up: vec![u / 2.0],
        eps_do: vec![u / 2.0],
    };
    let ed = EdReference::build(&ham, &hs, &[], &[], beta);
    let n = |m: usize| ed.expectation(&[(m, true), (m, false)]).re;
    report("n_up", st.density(&fey, 0, 0), n(0), &mut worst);
    report("n_dn", st.density(&fey, 0, 1), n(1), &mut worst);
    report(
        "d",
        st.double_occupancy(&fey, 0),
        ed.expectation(&[(0, true), (0, false), (1, true), (1, false)])
            .re,
        &mut worst,
    );
    for tau in [0.0, 0.37, 1.1, 2.5, beta] {
        report(
            &format!("G_up({tau})"),
            st.green(&fey, 0, 0, tau),
            ed.greens_tau(0, tau),
            &mut worst,
        );
    }
    println!("dimer: U on site 0 only");
    let (e0, e1, t) = (0.2, -0.1, 1.3);
    let fey = HubbardModel::new(2, vec![e0, e1], vec![(0, 1, t)], vec![u, 0.0], mu);
    let st = ThermalState::new(&fey, beta);
    let ham = LocalHamiltonian::SingleBand {
        mu,
        u: vec![u],
        eps_up: vec![e0 + u / 2.0],
        eps_do: vec![e0 + u / 2.0],
    };
    let bath = [
        BathCoupling {
            imp_mode: 0,
            eps: e1 - mu,
            v: t,
        },
        BathCoupling {
            imp_mode: 1,
            eps: e1 - mu,
            v: t,
        },
    ];
    let ed = EdReference::build(&ham, &hs, &bath, &[], beta);
    report(
        "n_0up",
        st.density(&fey, 0, 0),
        ed.expectation(&[(0, true), (0, false)]).re,
        &mut worst,
    );
    report(
        "n_0dn",
        st.density(&fey, 0, 1),
        ed.expectation(&[(1, true), (1, false)]).re,
        &mut worst,
    );
    report(
        "n_1up",
        st.density(&fey, 1, 0),
        ed.expectation(&[(2, true), (2, false)]).re,
        &mut worst,
    );
    report(
        "n_1dn",
        st.density(&fey, 1, 1),
        ed.expectation(&[(3, true), (3, false)]).re,
        &mut worst,
    );
    report(
        "d_0",
        st.double_occupancy(&fey, 0),
        ed.expectation(&[(0, true), (0, false), (1, true), (1, false)])
            .re,
        &mut worst,
    );
    for tau in [0.0, 0.37, 1.1, 2.5, beta] {
        report(
            &format!("G_00({tau})"),
            st.green(&fey, 0, 0, tau),
            ed.greens_tau(0, tau),
            &mut worst,
        );
        report(
            &format!("G_11({tau})"),
            st.green(&fey, 2, 2, tau),
            ed.greens_tau(2, tau),
            &mut worst,
        );
    }
    // the Holstein atom: the phonon couples to the impurity density
    let (g, w, m) = (0.5f64, 1.0f64, 12usize);
    println!("holstein atom: U {u}, mu {mu}, g {g}, omega {w}, M {m}, beta {beta}");
    let fey = HolsteinModel::new(1, vec![0.0], vec![], vec![u], mu, vec![g], vec![w], m);
    let st = ThermalState::new(&fey, beta);
    let v = thermal_values(&st, &fey);
    // the isolated atom: eps = 0
    let ham_atom = LocalHamiltonian::SingleBand {
        mu,
        u: vec![u],
        eps_up: vec![u / 2.0],
        eps_do: vec![u / 2.0],
    };
    let phonon = |g: f64, m: usize| PhononSpec {
        nph: m + 1,
        omega: w,
        // g (n_up + n_dn) (b + b^dag), the lambda of the equilibrium slice
        couplings: [0usize, 1]
            .into_iter()
            .map(|mode| PhononCoupling {
                ops: vec![(mode, true), (mode, false)],
                lambda: vec![g],
            })
            .collect(),
    };
    let ed = EdReference::build_with_phonon(&ham_atom, &hs, &[], &[], beta, Some(&phonon(g, m)));
    report(
        "n_up",
        v.density[0],
        ed.expectation(&[(0, true), (0, false)]).re,
        &mut worst,
    );
    report(
        "n_dn",
        v.density[1],
        ed.expectation(&[(1, true), (1, false)]).re,
        &mut worst,
    );
    report("n_ph", v.phonon[0], ed.phonon_number(), &mut worst);
    for tau in [0.0, 0.37, 1.1, 2.5, beta] {
        report(
            &format!("G_up({tau})"),
            st.green(&fey, 0, 0, tau),
            ed.greens_tau(0, tau),
            &mut worst,
        );
    }
    // the Holstein dimer: the phonon sits on site 0 only, the bath site
    // carries no U and no phonon
    let (g, m) = (0.4f64, 6usize);
    println!("holstein dimer: g {g} on site 0, M {m}, U {u} on site 0");
    let fey = HolsteinModel::new(
        2,
        vec![e0, e1],
        vec![(0, 1, t)],
        vec![u, 0.0],
        mu,
        vec![g, 0.0],
        vec![w, w],
        m,
    );
    let st = ThermalState::new(&fey, beta);
    let v = thermal_values(&st, &fey);
    let ed = EdReference::build_with_phonon(&ham, &hs, &bath, &[], beta, Some(&phonon(g, m)));
    report(
        "n_0up",
        v.density[0],
        ed.expectation(&[(0, true), (0, false)]).re,
        &mut worst,
    );
    report(
        "n_0dn",
        v.density[1],
        ed.expectation(&[(1, true), (1, false)]).re,
        &mut worst,
    );
    report(
        "n_1up",
        v.density[2],
        ed.expectation(&[(2, true), (2, false)]).re,
        &mut worst,
    );
    report(
        "n_1dn",
        v.density[3],
        ed.expectation(&[(3, true), (3, false)]).re,
        &mut worst,
    );
    report("n_ph", v.phonon[0], ed.phonon_number(), &mut worst);
    for tau in [0.0, 0.37, 1.1, 2.5, beta] {
        report(
            &format!("G_00({tau})"),
            st.green(&fey, 0, 0, tau),
            ed.greens_tau(0, tau),
            &mut worst,
        );
        report(
            &format!("G_11({tau})"),
            st.green(&fey, 2, 2, tau),
            ed.greens_tau(2, tau),
            &mut worst,
        );
    }
    println!("worst difference {worst:.3e}");
    if check {
        let passed = worst <= TOLERANCE;
        println!(
            "check against the tolerance {TOLERANCE:.0e}: {}",
            if passed { "pass" } else { "FAIL" }
        );
        if !passed {
            exit(1);
        }
    }
}
