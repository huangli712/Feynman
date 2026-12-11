//
// Project : QuYuan (曲院)
// File    : tests/self_energy.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the self-energy spectrum
//

//! The acceptance cases of the self-energy spectrum (W1 of
//! `.omo/plans/feynman-v3-capabilities.md`;
//! `docs/acceptance/v2-contracts.md`, section 4.2):
//! `self_energy.txt` carries `Sigma^inst (t) + Sigma~^R_dyn (t, omega)`,
//! the instantaneous self-energy of the probe step next to the Wigner
//! transform of the retarded two-time part, and `quasiparticle.txt` reads
//! the self-energy at the peak the same way (its `Z` from the frequency
//! derivative of the two-time part alone).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};

use feynman::config::{Config, Diag, Model, Overrides, Preset};
use feynman::greens::{GreenSet, KPointIdx};
use feynman::model::{Coupling, Drive};
use feynman::sigma::KPointMigdal;

use feynman::greens::SPIN;

use feynman::config::{parse, resolve};
use feynman::observables::{frequencies, wigner};
use feynman::run::execute;

use crate::util::LatticeRun;

use crate::util::{golden_path, holstein, read_table, ring, scratch};

/// The solver of the lattice cases: 20 steps of `0.05`, 128 Matsubara
/// intervals, the order 4.
const SOLVER: &str =
    "[solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\norder = 4\nthreads = 2\n";

/// The Wigner parameters of the probe step `T = 10`.
const PROBE: &str = "t = [10]\nwindow = 8\nnfft = 128\n";

/// Resolves `text` as `model` with the output directory `dir`.
fn config_model(text: &str, dir: &Path, model: Model) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        model,
        Preset::Default,
        &Overrides {
            threads: None,
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// Runs `text` as `model` into a fresh directory and returns the
/// directory with the files written.
fn run_into(model: Model, text: &str, name: &str) -> PathBuf {
    let dir = scratch(name);
    execute(&config_model(text, &dir, model).unwrap(), &mut |_| {}).unwrap();
    dir
}

/// The largest absolute `ReSigma` and `ImSigma` of the rows of
/// `self_energy.txt`.
fn largest_parts(dir: &Path) -> (f64, f64) {
    read_table(&dir.join("self_energy.txt"))
        .iter()
        .fold((0.0f64, 0.0f64), |(re, im), row| {
            (re.max(row[5].abs()), im.max(row[6].abs()))
        })
}

/// Case W1-1: with every interaction zero (`U = V = g = 0`) the
/// self-energy spectrum vanishes, on the lattice and on the Holstein
/// lattice (the phonon field `g x` vanishes with `g`), and the
/// quasiparticle rows of the free lattice carry no self-energy.
#[test]
fn w1_1_zero_spectrum_without_interactions() {
    let lattice = format!(
        "[lattice]\nnk = [2]\nhopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\n\
         mu = 0.5\n{SOLVER}[observables]\nlist = [\"self_energy\", \"quasiparticle\"]\n\
         [observables.self_energy]\n{PROBE}\
         [observables.quasiparticle]\nt = [10]\nwindow = 8\nnfft = 128\n"
    );
    let dir = run_into(Model::Lattice, &lattice, "w1-1-free-lattice");
    let text = fs::read_to_string(dir.join("self_energy.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t k orb spin omega ReSigma ImSigma")
    );
    let parts = largest_parts(&dir);
    let rows = read_table(&dir.join("quasiparticle.txt"));
    let (mut re, mut im) = (0.0f64, 0.0f64);
    let mut weight = 0.0f64;
    for row in &rows {
        re = re.max(row[5].abs());
        im = im.max(row[6].abs());
        weight = weight.max((row[4] - 1.0).abs());
    }
    eprintln!(
        "W1-1: free lattice |ReSigma| {}, |ImSigma| {} ({} spectrum rows); quasiparticle rows {}, |ReSigma| {re}, |ImSigma| {im}, |Z - 1| {weight:.3e}",
        parts.0,
        parts.1,
        read_table(&dir.join("self_energy.txt")).len(),
        rows.len()
    );
    assert_eq!(parts, (0.0, 0.0));
    assert_eq!((re, im, weight), (0.0, 0.0, 0.0));
    let _ = fs::remove_dir_all(&dir);
    let holstein_free = format!(
        "[holstein]\napproximation = \"migdal\"\nnk = [2]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\nu = [0.0]\nmu = 1.0\n\
         g = 0.0\nomega = [1.2, 1.0]\n{SOLVER}[observables]\n\
         list = [\"self_energy\"]\n[observables.self_energy]\n{PROBE}"
    );
    let dir = run_into(Model::Holstein, &holstein_free, "w1-1-free-holstein");
    let parts = largest_parts(&dir);
    eprintln!(
        "W1-1: Holstein at g = 0 |ReSigma| {}, |ImSigma| {}",
        parts.0, parts.1
    );
    assert_eq!(parts, (0.0, 0.0));
    let _ = fs::remove_dir_all(&dir);
}

/// The ring of `N = 4` with the hopping `- 1`, the on-site `U = 1` and the
/// bond `V = 0.5` to the two neighbours, at `mu = 0.5`, at Hartree-Fock,
/// with the spectrum and the occupations.
const HF_RING: &str = "[lattice]\nnk = [4]\n\
                       hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [1.0]\n\
                       v = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\nmu = 0.5\n";

/// Case W1-2: at Hartree-Fock the two-time part vanishes and `ReSigma` is
/// the complete `Sigma^HF` of the step and the spin, constant over the
/// frequency: the
/// Hartree field `U n_{-sigma} + V (0) n` built from the cell densities
/// and the Fock term of the bond
/// `- sum_q w_q V (q) rho (k - q, sigma)`, here from the occupations of
/// `momentum_density.txt` of the same step; `ImSigma` vanishes.
#[test]
fn w1_2_hartree_fock_blocks_with_a_bond() {
    let text = format!(
        "{HF_RING}{SOLVER}[observables]\nlist = [\"self_energy\", \"momentum_density\"]\n\
         [observables.self_energy]\n{PROBE}"
    );
    let dir = run_into(Model::Lattice, &text, "w1-2-hf-ring");
    let spectrum = read_table(&dir.join("self_energy.txt"));
    assert_eq!(spectrum.len(), 4 * 2 * 128);
    let momentum = read_table(&dir.join("momentum_density.txt"));
    assert_eq!(momentum.len(), 21 * 4 * 2);
    // the occupation n_{k sigma} and the cell density n_{sigma} at the probe step 10
    let n = |k: usize, spin: usize| momentum[10 * 8 + 2 * k + spin][3];
    let (u, v) = (1.0, 0.5);
    let v_q = |q: usize| 2.0 * v * (2.0 * PI * q as f64 / 4.0).cos();
    let n_cell = |spin: usize| (0..4).map(|q| 0.25 * n(q, spin)).sum::<f64>();
    let n_total: f64 = n_cell(0) + n_cell(1);
    let block = |k: usize, spin: usize| {
        let fock: f64 = (0..4)
            .map(|q| -0.25 * v_q(q) * n((k + 4 - q) % 4, spin))
            .sum();
        u * n_cell(1 - spin) + v_q(0) * n_total + fock
    };
    let (mut worst, mut imaginary) = (0.0f64, 0.0f64);
    for row in &spectrum {
        assert_eq!(row.len(), 7);
        assert_eq!(row[0], 0.5);
        let (k, spin) = (row[1] as usize, row[3] as usize);
        let expected = block(k, spin);
        worst = worst.max((row[5] - expected).abs());
        imaginary = imaginary.max(row[6].abs());
        if row[4] == 0.0 {
            eprintln!(
                "W1-2: k {k}, spin {spin}: Sigma^HF {} against the Hartree-Fock formula {expected:.15}",
                row[5]
            );
        }
    }
    eprintln!(
        "W1-2: |ReSigma - Sigma^HF| {worst:.3e}, |ImSigma| {imaginary:.3e}, n_cell {n_total:.6}"
    );
    assert!(worst <= 1e-13, "{worst:.3e}");
    assert!(imaginary <= 1e-15, "{imaginary:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The Holstein ring of `N = 4` with the dispersive modes and the quench
/// `g: 0.2 -> 0.4` at `t = 0` (the case S11-2), Migdal, on the grid of
/// 20 steps of `0.05`, 24 Matsubara intervals, the order 4, one thread,
/// with the spectrum at the probe step `T = 10`.
const QUENCHED_PHONONS: &str = "[holstein]\napproximation = \"migdal\"\nnk = [4]\n\
                                hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                                u = [0.0]\nmu = 1.0\ng = 0.2\n\
                                omega = [1.2, 1.0, 0.8, 1.0]\n\
                                [[holstein.drive]]\ntarget = \"g\"\nv1 = 0.4\nt0 = 0.0\n\
                                [solver]\nnt = 20\nntau = 24\ntmax = 1.0\nbeta = 5.0\n\
                                order = 4\nmix = 0.5\nthreads = 1\n";

/// Case W1-3: the spectrum of the Migdal run is the Wigner transform of
/// the retarded two-time self-energy plus the phonon field `g x (T)`, the
/// instantaneous block of the Migdal self-energy: the file is compared
/// with a solve of the same model through the library, whose two-time
/// self-energy is transformed here and whose field is read from the
/// approximation (`KPointMigdal::field_at`).
#[test]
fn w1_3_migdal_spectrum_is_the_transform_plus_the_field() {
    let text = format!(
        "{QUENCHED_PHONONS}[observables]\nlist = [\"self_energy\"]\n\
         [observables.self_energy]\n{PROBE}"
    );
    let dir = run_into(Model::Holstein, &text, "w1-3-migdal");
    let spectrum = read_table(&dir.join("self_energy.txt"));
    assert_eq!(spectrum.len(), 4 * 2 * 128);
    // the same run through the library
    let (nt, hstep, t, window, nfft) = (20i64, 0.05, 10i64, 8usize, 128usize);
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let g = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    let model = holstein(&lattice, vec![g; 4], vec![1.2, 1.0, 0.8, 1.0]);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, nt, 24, 5.0, hstep);
    let mut migdal = KPointMigdal::new(&model, nt, hstep);
    let (_, sigma) = run.solve(&mut migdal);
    let field = migdal.field_at(t);
    let (mut worst, mut field_part) = (0.0f64, 0.0f64);
    for k in 0..4 {
        for spin in 0..SPIN {
            let sb = sigma.get(KPointIdx(k), spin);
            let dynamic = wigner(
                1,
                |a, b| sb.ret.block(sb.ret.idx(a, b)),
                t,
                window,
                nfft,
                hstep,
            );
            let rows: Vec<&Vec<f64>> = spectrum
                .iter()
                .filter(|r| r[1] == k as f64 && r[3] == spin as f64)
                .collect();
            assert_eq!(rows.len(), nfft);
            for (p, omega) in frequencies(nfft, hstep).into_iter().enumerate() {
                assert_eq!(rows[p][4], omega);
                let value = dynamic[p].get(0, 0);
                worst = worst
                    .max((rows[p][5] - field - value.re).abs())
                    .max((rows[p][6] - value.im).abs());
                field_part = field_part.max((rows[p][5] - value.re).abs());
            }
        }
    }
    eprintln!(
        "W1-3: phonon field g x (T) {field:.6}; |file - (transform + field)| {worst:.3e}; the field left out would leave {field_part:.3e}"
    );
    assert!(
        field.abs() > 1e-3,
        "the coherent displacement vanishes: {field}"
    );
    assert!(worst <= 1e-10, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The ring of `N = 4` with the hopping `- 1` and the on-site `U = 1` at
/// `mu = 0.5`, in the second Born approximation, with the spectrum and the
/// quasiparticle rows at the probe step `T = 10`.
#[test]
fn w1_4_quasiparticle_rows_match_the_spectrum() {
    let text = format!(
        "[lattice]\nnk = [4]\nhopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\n\
         u = [1.0]\nmu = 0.5\napproximation = \"2b\"\n{SOLVER}[observables]\n\
         list = [\"self_energy\", \"quasiparticle\"]\n[observables.self_energy]\n{PROBE}\
         [observables.quasiparticle]\nt = [10]\nwindow = 8\nnfft = 128\n"
    );
    let dir = run_into(Model::Lattice, &text, "w1-4-born-ring");
    let spectrum = read_table(&dir.join("self_energy.txt"));
    let quasiparticle = read_table(&dir.join("quasiparticle.txt"));
    assert_eq!(quasiparticle.len(), 4 * 2);
    let (mut value, mut weight) = (0.0f64, 0.0f64);
    for row in &quasiparticle {
        assert_eq!(row.len(), 7);
        assert_eq!(row[0], 0.5);
        let k = row[1] as usize;
        let of_k: Vec<&Vec<f64>> = spectrum
            .iter()
            .filter(|r| r[1] == k as f64 && r[3] == row[3])
            .collect();
        assert_eq!(of_k.len(), 128);
        // the frequency of the peak: the row of the spectrum whose
        // self-energy is the one of the quasiparticle row
        let distance = |r: &Vec<f64>| (r[5] - row[5]).abs() + (r[6] - row[6]).abs();
        let (p, _) = of_k
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| distance(a).partial_cmp(&distance(b)).unwrap())
            .unwrap();
        value = value.max(distance(of_k[p]));
        // Z from the centered difference of the spectrum at the peak
        let (lo, hi) = (p.saturating_sub(1), (p + 1).min(of_k.len() - 1));
        let derivative = (of_k[hi][5] - of_k[lo][5]) / (of_k[hi][4] - of_k[lo][4]);
        weight = weight.max((1.0 / (1.0 - derivative) - row[4]).abs());
        eprintln!(
            "W1-4: k {k}, spin {}: peak at omega {}: Z {}, ReSigma {}, ImSigma {}",
            row[3], of_k[p][4], row[4], row[5], row[6]
        );
    }
    eprintln!(
        "W1-4: |quasiparticle - spectrum| at the peak {value:.3e}, |Z - 1 / (1 - d ReSigma / d omega)| {weight:.3e}"
    );
    assert!(value <= 1e-14, "{value:.3e}");
    assert!(weight <= 1e-10, "{weight:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case W1-5: `quasiparticle.txt` of a cluster (`# t site spin eps height
/// Z ReSigma ImSigma`, one row per site-orbital and spin) carries its
/// instantaneous block too: at Hartree-Fock with the on-site `U` alone
/// `ReSigma` at the peak is the Hartree field `U n_{i -sigma} = U n_i / 2`
/// of the spin (`n_i` the density of the site-orbital), `ImSigma`
/// vanishes and `Z = 1`.
#[test]
fn w1_5_cluster_rows_carry_the_hartree_field() {
    let text = format!(
        "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = 1.0 }}]\n\
         u = [1.0, 1.0]\nmu = 1.0\n{SOLVER}[observables]\n\
         list = [\"quasiparticle\"]\n[observables.quasiparticle]\n\
         t = [10]\nwindow = 8\nnfft = 128\n"
    );
    let dir = run_into(Model::Cluster, &text, "w1-5-hf-dimer");
    let quasiparticle = read_table(&dir.join("quasiparticle.txt"));
    let density = read_table(&dir.join("density.txt"));
    assert_eq!(quasiparticle.len(), 4);
    let (mut worst, mut imaginary, mut weight) = (0.0f64, 0.0f64, 0.0f64);
    for (n, row) in quasiparticle.iter().enumerate() {
        // the rows: the site-orbital, then the spin
        let (i, spin) = (n / 2, n % 2);
        assert_eq!(row.len(), 8);
        assert_eq!((row[1], row[2]), (i as f64, spin as f64));
        // `# t n0 n1`: the density of the site-orbital at the probe step 10
        let expected = 0.5 * density[10][1 + i];
        eprintln!(
            "W1-5: site {i}, spin {spin}: ReSigma {} against U n_i / 2 = {expected:.15}",
            row[6]
        );
        worst = worst.max((row[6] - expected).abs());
        imaginary = imaginary.max(row[7].abs());
        weight = weight.max((row[5] - 1.0).abs());
    }
    eprintln!(
        "W1-5: |ReSigma - U n_i / 2| {worst:.3e}, |ImSigma| {imaginary:.3e}, |Z - 1| {weight:.3e}"
    );
    assert!(worst <= 1e-13, "{worst:.3e}");
    assert!(imaginary <= 1e-15, "{imaginary:.3e}");
    assert!(weight <= 1e-15, "{weight:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The path of the golden standard `stem` of a fixed grid: the same file
/// in both profiles.
fn golden_of(stem: &str) -> PathBuf {
    golden_path("placeholder").with_file_name(format!("{stem}.txt"))
}

/// The HF dimer of W1-5 with the self-energy spectrum.
fn hf_dimer() -> String {
    format!(
        "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = 1.0 }}]\n\
         u = [1.0, 1.0]\nmu = 1.0\n{SOLVER}[observables]\n\
         list = [\"self_energy\"]\n[observables.self_energy]\n{PROBE}"
    )
}

/// Case W1-6 (V20 of the v5 plan, a cluster): `self_energy.txt` of the
/// HF dimer, `# t site orb spin omega ReSigma ImSigma`, one row per
/// site-orbital, spin and frequency; at Hartree-Fock the two-time part
/// vanishes, so `ReSigma` is the Hartree field `U n_i / 2` of the spin at
/// every frequency and `ImSigma` vanishes.
#[test]
fn w1_6_cluster_rows_are_the_hartree_field() {
    let dir = run_into(Model::Cluster, &hf_dimer(), "w1-6-hf-dimer");
    let text = fs::read_to_string(dir.join("self_energy.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t site orb spin omega ReSigma ImSigma")
    );
    let spectrum = read_table(&dir.join("self_energy.txt"));
    let density = read_table(&dir.join("density.txt"));
    assert_eq!(spectrum.len(), 2 * 2 * 128);
    let (mut worst, mut imaginary) = (0.0f64, 0.0f64);
    for (n, row) in spectrum.iter().enumerate() {
        // the rows: the site-orbital, then the spin, then the frequency
        let (i, spin) = (n / 256, (n / 128) % 2);
        assert_eq!(row.len(), 7);
        assert_eq!(row[0], 0.5);
        assert_eq!((row[1], row[2], row[3]), (i as f64, 0.0, spin as f64));
        // `# t n0 n1`: the density of the site-orbital at the probe step 10
        let expected = 0.5 * density[10][1 + i];
        worst = worst.max((row[5] - expected).abs());
        imaginary = imaginary.max(row[6].abs());
    }
    eprintln!("W1-6: |ReSigma - U n_i / 2| {worst:.3e}, |ImSigma| {imaginary:.3e}");
    assert!(worst <= 1e-13, "{worst:.3e}");
    assert!(imaginary <= 1e-15, "{imaginary:.3e}");
    // `k` is not taken on the cluster tables
    let with_k = hf_dimer().replacen("window = ", "k = [0]\nwindow = ", 1);
    let diags = resolve(
        &parse(&with_k).unwrap(),
        Model::Cluster,
        Preset::Default,
        &Overrides::default(),
    )
    .unwrap_err();
    assert!(
        diags
            .iter()
            .any(|d| d.path == "observables.self_energy.k"
                && d.message == "a cluster has no k points"),
        "{with_k}"
    );
    let _ = fs::remove_dir_all(&dir);
}

/// The dimer quench of W1-7: the asymmetric dimer (`onsite = [-0.4,
/// 0.6]`, the hopping `1`, `mu = 0.1`) with `U: 0 -> 0.5` at `t = 0`,
/// under the second Born, on the grid of `tests/spectral_ed.rs` (40
/// steps of `0.05`, 64 Matsubara intervals, the order 4), the spectrum
/// at the probe step `T = 20` on the window `S = 10` (`nfft = 256`), on
/// the table `table` with the layout `sites` and `hopping`; `drive`
/// names the table of the drives.
fn quench(table: &str, sites: &str, hopping: &str, drive: &str) -> String {
    format!(
        "{table}\napproximation = \"2b\"\n{sites}\nonsite = [-0.4, 0.6]\n\
         hopping = [{{ {hopping} }}]\nu = [0.0, 0.0]\nmu = 0.1\n\
         [[{drive}.drive]]\ntarget = \"u.0\"\nv1 = 0.5\nt0 = 0.0\n\
         [[{drive}.drive]]\ntarget = \"u.1\"\nv1 = 0.5\nt0 = 0.0\n\
         [solver]\nnt = 40\nntau = 64\ntmax = 2.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
         [observables]\nlist = [\"self_energy\"]\n[observables.self_energy]\n\
         t = [20]\nwindow = 10\nnfft = 256\n"
    )
}

/// The dimer quench on the cluster table.
fn dimer_quench() -> String {
    quench("[cluster]", "sites = 2", "i = 0, j = 1, t = 1.0", "cluster")
}

/// The dimer quench as a lattice of one cell, the reference cell of the
/// Gamma point of the cluster.
fn cell_quench() -> String {
    quench(
        "[lattice]",
        "nk = [1]\nbasis = [[0.0], [1.0]]",
        "oi = 0, oj = 1, r = [0], t = 1.0",
        "lattice",
    )
}

/// Case W1-7 (V20, a cluster against its reference cell): the
/// `self_energy.txt` of the dimer quench under the second Born is the
/// golden standard `v5-self-energy-dimer` (a fixed grid: the same file
/// in both profiles), and its rows are those of the reference cell of
/// the Gamma point on the `lattice` table: the site-orbital `i` of the
/// cluster is the site-orbital `orb = i` of the cell at `k = 0`, in the
/// same order.
#[test]
fn w1_7_quenched_dimer_is_the_reference_cell() {
    let dir = run_into(Model::Cluster, &dimer_quench(), "w1-7-dimer");
    let text = fs::read_to_string(dir.join("self_energy.txt")).unwrap();
    let rows = read_table(&dir.join("self_energy.txt"));
    assert_eq!(rows.len(), 2 * 2 * 256);
    let _ = fs::remove_dir_all(&dir);
    let cell = run_into(Model::Lattice, &cell_quench(), "w1-7-cell");
    let reference = read_table(&cell.join("self_energy.txt"));
    let _ = fs::remove_dir_all(&cell);
    assert_eq!(reference.len(), rows.len());
    let mut worst = 0.0f64;
    for (r, c) in rows.iter().zip(&reference) {
        // `# t k orb spin omega ReSigma ImSigma`: the k point 0, the
        // site-orbital, the spin and the frequency of the cluster row
        assert!(c[0] == r[0] && c[1] == 0.0 && c[2] == r[1] && c[3] == r[3]);
        assert!(c[4] == r[4]);
        worst = worst.max((r[5] - c[5]).abs()).max((r[6] - c[6]).abs());
    }
    eprintln!(
        "W1-7: |cluster - reference cell| {worst:.3e} on {} rows",
        rows.len()
    );
    let golden = fs::read_to_string(golden_of("v5-self-energy-dimer")).unwrap();
    assert_eq!(text, golden);
    assert!(worst <= 1e-12, "{worst:.3e}");
}

/// Writes the golden standard of the dimer quench (ignored): `cargo test
/// --test self_energy write_golden_self_energy -- --ignored`.
#[test]
#[ignore]
fn write_golden_self_energy() {
    let dir = run_into(Model::Cluster, &dimer_quench(), "w1-7-golden");
    fs::copy(
        dir.join("self_energy.txt"),
        golden_of("v5-self-energy-dimer"),
    )
    .unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case W1-8 (V20, a Kanamori table): the two-orbital atom of the
/// Kanamori example (`configs/kanamori-2b.toml`) at Hartree-Fock, a
/// stationary run: `ReSigma` is the Hartree field of the Kanamori vertex
/// at every frequency, `U n_{m -sigma} + (U' - J) n_{m' sigma} + U'
/// n_{m' -sigma}` with `m'` the other orbital (`docs/theory/kanamori.md`,
/// section 3; the coherences of the atom vanish), read from
/// `spin_density.txt`, and `ImSigma` vanishes; `orbs` selects the
/// site-orbitals and `k` is refused.
#[test]
fn w1_8_kanamori_atom_hartree_field() {
    let text = format!(
        "[kanamori]\napproximation = \"hf\"\nsites = 1\norbitals = 2\n\
         onsite = [0.0, 0.0]\nu = [2.0, 2.0]\nup = [1.2, 1.2]\nj = [0.3, 0.3]\n\
         mu = 1.5\n{SOLVER}[observables]\nlist = [\"self_energy\", \"spin_density\"]\n\
         [observables.self_energy]\n{PROBE}"
    );
    let dir = run_into(Model::Kanamori, &text, "w1-8-kanamori");
    let spectrum = read_table(&dir.join("self_energy.txt"));
    let spins = read_table(&dir.join("spin_density.txt"));
    assert_eq!(spectrum.len(), 2 * 2 * 128);
    // `# t site orb spin n`: the density of the orbital `m` and the spin
    // `sigma` at the probe step 10
    let n = |m: usize, sigma: usize| spins[10 * 4 + 2 * m + sigma][4];
    let (u, up, j) = (2.0f64, 1.2f64, 0.3f64);
    let (mut worst, mut imaginary) = (0.0f64, 0.0f64);
    for (p, row) in spectrum.iter().enumerate() {
        // the rows: the site-orbital, then the spin, then the frequency
        let (m, sigma) = (p / 256, (p / 128) % 2);
        assert_eq!(row.len(), 7);
        assert_eq!((row[1], row[2], row[3]), (0.0, m as f64, sigma as f64));
        let other = 1 - m;
        let expected = u * n(m, 1 - sigma) + (up - j) * n(other, sigma) + up * n(other, 1 - sigma);
        worst = worst.max((row[5] - expected).abs());
        imaginary = imaginary.max(row[6].abs());
    }
    eprintln!("W1-8: |ReSigma - Hartree field| {worst:.3e}, |ImSigma| {imaginary:.3e}");
    assert!(worst <= 1e-13, "{worst:.3e}");
    assert!(imaginary <= 1e-15, "{imaginary:.3e}");
    let _ = fs::remove_dir_all(&dir);
    // `orbs` selects the site-orbitals
    let selected = text.replacen("nfft = 128\n", "nfft = 128\norbs = [1]\n", 1);
    let dir = run_into(Model::Kanamori, &selected, "w1-8-orbs");
    let rows = read_table(&dir.join("self_energy.txt"));
    assert_eq!(rows.len(), 2 * 128);
    assert!(rows.iter().all(|r| r[2] == 1.0));
    let _ = fs::remove_dir_all(&dir);
    // `k` is not taken on the Kanamori table
    let with_k = text.replacen("window = ", "k = [0]\nwindow = ", 1);
    let diags = resolve(
        &parse(&with_k).unwrap(),
        Model::Kanamori,
        Preset::Default,
        &Overrides::default(),
    )
    .unwrap_err();
    assert!(
        diags
            .iter()
            .any(|d| d.path == "observables.self_energy.k"
                && d.message == "a cluster has no k points"),
        "{with_k}"
    );
}
