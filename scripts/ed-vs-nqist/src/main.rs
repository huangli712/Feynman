use feynman::ed::{HubbardModel, ThermalState};
use nqist::ed::{BathCoupling, EdReference};
use nqist::hamilton::LocalHamiltonian;
use nqist::hilbert::{SectorClass, build};

fn report(name: &str, a: f64, b: f64, worst: &mut f64) {
    let d = (a - b).abs();
    *worst = worst.max(d);
    println!("  {name:<14} feynman {a:>16.12}  nqist {b:>16.12}  diff {d:.3e}");
}

fn main() {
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
    println!("worst difference {worst:.3e}");
}
