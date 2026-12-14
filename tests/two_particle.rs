//
// Project : QuYuan (曲院)
// File    : tests/two_particle.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the two-particle quantities (v4)
//

//! The acceptance cases of `two_particle` (V6e of the v4 plan,
//! `docs/acceptance/v4-contracts.md`, section 5): the Wigner spectra of
//! the auxiliary two-time blocks the approximations keep, read through
//! `SelfEnergy::auxiliaries`. A Hubbard dimer in the GW approximation and
//! rings in momentum space on fixed grids are the models.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::path::PathBuf;
use std::process::Command;

use kadanoffbaym::complex::Complex;

use feynman::config::{Config, Diag, Model, Overrides, Preset};
use feynman::config::{parse, resolve};
use feynman::model::Coupling;
use feynman::observables::WindowShape;
use feynman::run::execute;
use feynman::sigma::{AuxQuantity, GW, KPointMigdal, SelfEnergy};

use util::Run;
use util::hubbard_dimer;
use util::{LatticeRun, golden_path, holstein, read_table, ring, scratch};

use feynman::observables::wigner_elements_shaped;

/// The binary of the cases of the configuration errors.
const BIN: &str = env!("CARGO_BIN_EXE_feynman");

/// The solver table of the fixed grid: 20 steps of `0.05`, 128 Matsubara
/// intervals, the order 2, one thread.
const SOLVER: &str =
    "[solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\norder = 2\nthreads = 1\n";

/// The Wigner parameters of the cases: the probe step `T = 10`, the
/// window 8, the padded length 512.
const WIGNER: &str = "t = [10]\nwindow = 8\nnfft = 512\n";

/// The Hubbard dimer at equilibrium, `u = 2`, `mu = 1`, in the GW
/// approximation.
const DIMER: &str = "[cluster]\napproximation = \"gw\"\nsites = 2\n\
                     hopping = [{ i = 0, j = 1, t = 1.0 }]\nu = [2.0, 2.0]\nmu = 1.0\n";

/// A ring of two cells with the hopping `- 1` at half filling (`u = 2`,
/// `mu = 1`); the approximation and the solver table are appended.
const RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                    u = [2.0]\nmu = 1.0\n";

/// A ring of four cells with a bond `v` between neighbours.
const RING_BONDS: &str = "[lattice]\nnk = [4]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                          u = [2.0]\nv = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\nmu = 1.0\n";

/// The Hubbard atom at equilibrium in the particle-particle ladder.
const ATOM: &str =
    "[cluster]\napproximation = \"tpp\"\nsites = 1\nonsite = [0.0]\nu = [2.0]\nmu = 1.0\n";

/// Resolves `text` as the model `model` with the output directory `dir`.
fn config(text: &str, model: Model, dir: &Path) -> Result<Config, Vec<Diag>> {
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
fn run(model: Model, text: &str, name: &str) -> PathBuf {
    let dir = scratch(name);
    execute(&config(text, model, &dir).unwrap(), &mut |_| {}).unwrap();
    dir
}

/// The path of the golden standard `stem` of a fixed grid: the same file
/// in both profiles.
fn golden_of(stem: &str) -> PathBuf {
    golden_path("placeholder").with_file_name(format!("{stem}.txt"))
}

/// The observable table of the two-particle quantities: the list, the
/// Wigner parameters and the selection.
fn selection(quantity: &str, channel: &str) -> String {
    format!(
        "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\n{WIGNER}quantity = {quantity}\nchannel = {channel}\n"
    )
}

/// The text of the GW dimer with the two quantities of the `gw` channel.
fn dimer_text() -> String {
    format!(
        "{DIMER}{SOLVER}{}",
        selection("[\"chi\", \"screened\"]", "\"gw\"")
    )
}

/// Case T1: `two_particle.txt` of the GW dimer is the golden standard
/// `v4-two-particle-gw-dimer` (a fixed grid: the same file in both
/// profiles): `# t quantity channel i j omega re im`, the rows of `chi`
/// then `screened`, each of the four diagonal elements of the `4 x 4`
/// spin-orbital block and the 512 frequencies; the summary names the
/// selection.
#[test]
fn t1_gw_dimer_golden() {
    let dir = run(Model::Cluster, &dimer_text(), "tp-dimer");
    let text = fs::read_to_string(dir.join("two_particle.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t quantity channel i j omega re im")
    );
    let rows = read_table(&dir.join("two_particle.txt"));
    assert_eq!(rows.len(), 2 * 4 * 512);
    assert!(
        rows.iter()
            .all(|r| r.len() == 8 && r[0] == 0.5 && r[2] == 0.0)
    );
    // `chi` first, then `screened`; the diagonal elements in their order
    assert!(rows[..4 * 512].iter().all(|r| r[1] == 0.0));
    assert!(rows[4 * 512..].iter().all(|r| r[1] == 1.0));
    let elements: Vec<(f64, f64)> = rows[..512 * 4]
        .chunks(512)
        .map(|chunk| (chunk[0][3], chunk[0][4]))
        .collect();
    assert_eq!(elements, [(0.0, 0.0), (1.0, 1.0), (2.0, 2.0), (3.0, 3.0)]);
    let golden = fs::read_to_string(golden_of("v4-two-particle-gw-dimer")).unwrap();
    assert_eq!(text, golden);
    let summary = fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(summary.contains("observables.two_particle.quantity = chi screened\n"));
    assert!(summary.contains("observables.two_particle.channel = gw\n"));
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standard of the GW dimer (ignored): `cargo test
/// --test two_particle write_golden_two_particle -- --ignored`.
#[test]
#[ignore]
fn write_golden_two_particle() {
    let dir = run(Model::Cluster, &dimer_text(), "tp-golden");
    fs::copy(
        dir.join("two_particle.txt"),
        golden_of("v4-two-particle-gw-dimer"),
    )
    .unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case T2: the zero-order moment of the `chi` spectrum of the GW dimer
/// is the equal-time value of the block read through `auxiliaries()`: the
/// sum of the Wigner transform over the frequencies is `nfft hstep chi^R
/// (t, t)` (the weight of the relative time zero is `hstep`); and the
/// rows of the file are the Wigner transform of that block, element for
/// element. The block is that of the same solve through the library.
#[test]
fn t2_zero_order_moment_is_the_equal_time_chi() {
    let dir = run(Model::Cluster, &dimer_text(), "tp-moment");
    let rows = read_table(&dir.join("two_particle.txt"));
    let cluster = hubbard_dimer(Coupling::constant(2.0), Coupling::constant(1.0));
    let run = Run::with_grid(&cluster, 2, 0.5, 20, 128, 5.0, 0.05);
    let mut gw = GW::new(&cluster, 20, 0.05);
    let _ = run.solve(&mut gw);
    let auxiliaries = gw.auxiliaries();
    assert_eq!(auxiliaries.len(), 2);
    let chi = auxiliaries
        .iter()
        .find(|a| a.quantity == AuxQuantity::Chi)
        .unwrap();
    let green = chi.green;
    let d = green.size1;
    assert_eq!(d, 4);
    let (t, hstep, nfft) = (10i64, 0.05f64, 512usize);
    let equal_time = green.ret.block(green.ret.idx(t, t));
    // the zero-order moment of every diagonal element
    let mut worst = 0.0f64;
    for a in 0..d {
        let of: Vec<&Vec<f64>> = rows
            .iter()
            .filter(|r| r[1] == 0.0 && r[3] == a as f64 && r[4] == a as f64)
            .collect();
        assert_eq!(of.len(), nfft);
        let moment = of
            .iter()
            .fold(Complex::ZERO, |acc, r| acc + Complex::new(r[6], r[7]))
            / Complex::new(nfft as f64, 0.0);
        let expected = Complex::new(hstep, 0.0) * equal_time[a * d + a];
        worst = worst.max((moment - expected).abs());
    }
    eprintln!("T2: |moment - hstep chi^R (t, t)| {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
    // the rows against the Wigner transform of the block
    let elements: Vec<(usize, usize)> = (0..d).map(|a| (a, a)).collect();
    let transform = wigner_elements_shaped(
        WindowShape::Hann,
        d,
        &elements,
        |t1, t2| green.ret.block(green.ret.idx(t1, t2)),
        t,
        8,
        nfft,
        hstep,
    );
    let spacing = PI / (nfft as f64 * hstep);
    let mut worst = 0.0f64;
    for r in rows.iter().filter(|r| r[1] == 0.0) {
        let (a, b) = (r[3] as usize, r[4] as usize);
        let p = (r[5] / spacing).round() as i64 + nfft as i64 / 2 - 1;
        let value = transform[p as usize].get(a, b);
        worst = worst.max((value - Complex::new(r[6], r[7])).abs());
    }
    eprintln!("T2: |rows - Wigner transform| {worst:.3e}");
    assert!(worst <= 1e-9, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case T3: `screened` scales with the square of the bare vertex. At the
/// weak coupling `s u` (every vertex element scaled) the rows of
/// `screened` of the element `(0, 0)` divided by `s^2` agree for
/// `s = 0.01` and `s = 0.005` within five per cent of their scale
/// (measured 1.8 per cent, the coupling dependence of `chi` itself);
/// they equal `u^2 chi` of the opposite spin-orbital `(1, 1)` to the
/// rounding (`W = V chi V` element for element); and they equal the first
/// term `V Q V` of the weak-coupling expansion, `Q` the `chi` of the
/// vanishing coupling (the pairwise contraction of the free propagator),
/// within the same bound.
#[test]
fn t3_screened_scales_with_the_squared_vertex() {
    let (u, bound) = (2.0f64, 0.05f64);
    let mut spectra = Vec::new();
    for s in [0.01f64, 0.005] {
        let weak = DIMER.replace("u = [2.0, 2.0]", &format!("u = [{}, {}]", s * u, s * u));
        let dir = run(
            Model::Cluster,
            &format!(
                "{weak}{SOLVER}{}",
                selection("[\"chi\", \"screened\"]", "\"gw\"")
            ),
            "tp-scaling",
        );
        let rows = read_table(&dir.join("two_particle.txt"));
        let pick = |quantity: f64, a: usize| -> Vec<f64> {
            rows.iter()
                .filter(|r| r[1] == quantity && r[3] == a as f64 && r[4] == a as f64)
                .map(|r| r[6])
                .collect()
        };
        let screened = pick(1.0, 0);
        let chi = pick(0.0, 1);
        assert_eq!(screened.len(), 512);
        assert_eq!(chi.len(), 512);
        let scaled: Vec<f64> = screened.iter().map(|x| x / (s * s)).collect();
        spectra.push((scaled, chi));
        let _ = fs::remove_dir_all(&dir);
    }
    let scale: f64 = spectra[0]
        .0
        .iter()
        .chain(&spectra[1].0)
        .map(|x| x.abs())
        .fold(0.0f64, f64::max);
    // the two couplings: `screened / s^2` agrees
    let between = spectra[0]
        .0
        .iter()
        .zip(&spectra[1].0)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0f64, f64::max);
    eprintln!("T3: the two couplings differ by {between:.3e}, the scale {scale:.3e}");
    assert!(between <= bound * scale, "{between:.3e}");
    // the identity `W = V chi V` element for element: the element `(a, a)`
    // is `u^2 chi_{a' a'}` with `a'` the opposite spin-orbital
    for (scaled, chi) in &spectra {
        let identity = scaled
            .iter()
            .zip(chi)
            .map(|(x, c)| (x - u * u * c).abs())
            .fold(0.0f64, f64::max);
        eprintln!("T3: screened / s^2 against u^2 chi: {identity:.3e}");
        assert!(identity <= 1e-12 * scale, "{identity:.3e}");
    }
    // the first term `V Q V`: `Q` is the `chi` of the vanishing coupling,
    // the pairwise contraction of the free propagator; its Wigner
    // transform, `u^2` times the element `(1, 1)`, is the limit of
    // `screened / s^2` of the element `(0, 0)`
    let free = hubbard_dimer(Coupling::constant(0.0), Coupling::constant(1.0));
    let run = Run::with_grid(&free, 2, 0.5, 20, 128, 5.0, 0.05);
    let mut gw = GW::new(&free, 20, 0.05);
    let _ = run.solve(&mut gw);
    let auxiliaries = gw.auxiliaries();
    let q = auxiliaries
        .iter()
        .find(|a| a.quantity == AuxQuantity::Chi)
        .unwrap()
        .green;
    assert_eq!(q.size1, 4);
    let transform = wigner_elements_shaped(
        WindowShape::Hann,
        4,
        &[(1, 1)],
        |t1, t2| q.ret.block(q.ret.idx(t1, t2)),
        10,
        8,
        512,
        0.05,
    );
    let first_term: Vec<f64> = (0..512)
        .map(|p| u * u * transform[p].get(1, 1).re)
        .collect();
    for (scaled, _) in &spectra {
        let first = scaled
            .iter()
            .zip(&first_term)
            .map(|(x, c)| (x - c).abs())
            .fold(0.0f64, f64::max);
        eprintln!("T3: screened / s^2 against the first term V Q V: {first:.3e}");
        assert!(first <= bound * scale, "{first:.3e}");
    }
}

/// Case T4: on a single-orbital lattice without bonds the momentum-space
/// ladder keeps one block per `(q, spin)`: `two_particle.txt` is `# t
/// quantity channel q spin i j omega re im`, the `pp` channel (the
/// code `1`) with the four `(q, spin)` blocks of the two quantities, the rows
/// of `chi` and `screened` of a block following each other.
#[test]
fn t4_k_space_ladder_rows_per_q_and_spin() {
    let text = format!(
        "{RING}approximation = \"tpp\"\n{SOLVER}{}",
        selection("[\"chi\", \"screened\"]", "\"pp\"")
    );
    let dir = run(Model::Lattice, &text, "tp-tpp-ring");
    let text = fs::read_to_string(dir.join("two_particle.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t quantity channel q spin i j omega re im")
    );
    let rows = read_table(&dir.join("two_particle.txt"));
    assert_eq!(rows.len(), 2 * 4 * 512);
    assert!(
        rows.iter()
            .all(|r| r.len() == 10 && r[2] == 1.0 && r[5] == 0.0 && r[6] == 0.0)
    );
    // every block: `(quantity, q, spin)`
    let blocks: Vec<(f64, f64, f64)> = rows
        .chunks(512)
        .map(|chunk| (chunk[0][1], chunk[0][3], chunk[0][4]))
        .collect();
    assert_eq!(
        blocks,
        [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 1.0),
            (0.0, 1.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 1.0),
            (1.0, 1.0, 1.0),
        ]
    );
    let _ = fs::remove_dir_all(&dir);
}

/// Case T5: with bonds the momentum-space ladder runs in the pair basis:
/// one block per q point, `m x m` with the `m = 5` pair types of the ring
/// (the on-site pair and the four spin pairs of the bond), the spin
/// column `-1` (the spin is part of a pair type), the `m` diagonal
/// elements of every block.
#[test]
fn t5_pair_basis_blocks_have_no_spin() {
    let text = format!(
        "{RING_BONDS}approximation = \"tpp\"\n{SOLVER}{}",
        selection("[\"chi\", \"screened\"]", "\"pp\"")
    );
    let dir = run(Model::Lattice, &text, "tp-pairs-ring");
    let rows = read_table(&dir.join("two_particle.txt"));
    let m = 5;
    assert_eq!(rows.len(), 2 * 4 * m * 512);
    assert!(
        rows.iter()
            .all(|r| r.len() == 10 && r[4] == -1.0 && r[5] == r[6])
    );
    // the element of a chunk: the diagonal elements in their order
    for (c, chunk) in rows.chunks(512).enumerate() {
        assert_eq!(chunk[0][5], (c % m) as f64, "{:?}", chunk[0]);
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case T6: the channels of GW and of FLEX in momentum space. GW keeps,
/// per q point and spin, `chi^{sigma sigma}` (`charge`, the code `3`),
/// `chi^{sigma -sigma}` (`spin`, the code `4`) and the screened
/// interaction `W^{sigma sigma}` of the channel (`gw`, the code `0`);
/// in a spin-independent state the two spins carry the same blocks. FLEX
/// adds the two ladders (`pp`, `ph`), per `(q, spin)`.
#[test]
fn t6_k_space_gw_and_flex_channels() {
    let channels = "[\"charge\", \"spin\", \"gw\"]";
    let text = format!(
        "{RING}approximation = \"gw\"\n{SOLVER}{}",
        selection("[\"chi\", \"screened\"]", channels)
    );
    let dir = run(Model::Lattice, &text, "tp-gw-ring");
    let rows = read_table(&dir.join("two_particle.txt"));
    // per q point and spin: `chi` of charge, `chi` of spin, `screened` of gw
    assert_eq!(rows.len(), 12 * 512);
    assert!(
        rows.iter()
            .all(|r| r.len() == 10 && (r[4] == 0.0 || r[4] == 1.0))
    );
    let blocks: Vec<(f64, f64, f64, f64)> = rows
        .chunks(512)
        .map(|chunk| (chunk[0][1], chunk[0][2], chunk[0][3], chunk[0][4]))
        .collect();
    assert_eq!(
        blocks,
        [
            (0.0, 3.0, 0.0, 0.0),
            (0.0, 4.0, 0.0, 0.0),
            (1.0, 0.0, 0.0, 0.0),
            (0.0, 3.0, 0.0, 1.0),
            (0.0, 4.0, 0.0, 1.0),
            (1.0, 0.0, 0.0, 1.0),
            (0.0, 3.0, 1.0, 0.0),
            (0.0, 4.0, 1.0, 0.0),
            (1.0, 0.0, 1.0, 0.0),
            (0.0, 3.0, 1.0, 1.0),
            (0.0, 4.0, 1.0, 1.0),
            (1.0, 0.0, 1.0, 1.0),
        ]
    );
    // the spin-independent state of the ring: the blocks of the two
    // spins coincide, for the susceptibilities and the screened interaction
    let chunks: Vec<&[Vec<f64>]> = rows.chunks(512).collect();
    for (a, b) in [(0, 3), (1, 4), (2, 5), (6, 9), (7, 10), (8, 11)] {
        for (x, y) in chunks[a].iter().zip(chunks[b]) {
            assert!(
                (x[8] - y[8]).abs() < 1e-12 && (x[9] - y[9]).abs() < 1e-12,
                "the blocks {a} and {b} differ: {x:?} {y:?}"
            );
        }
    }
    let _ = fs::remove_dir_all(&dir);

    let channels = "[\"charge\", \"spin\", \"gw\", \"pp\", \"ph\"]";
    let text = format!(
        "{RING}approximation = \"flex\"\n{SOLVER}{}",
        selection("[\"chi\", \"screened\"]", channels)
    );
    let dir = run(Model::Lattice, &text, "tp-flex-ring");
    let rows = read_table(&dir.join("two_particle.txt"));
    // `chi`: charge and spin of the two q points and the two spins, pp and
    // ph of the four `(q, spin)` blocks; `screened`: gw of the two q
    // points and the two spins, and the two ladders of the four `(q, spin)`
    // blocks
    assert_eq!(rows.len(), (16 + 12) * 512);
    let of = |quantity: f64| -> Vec<f64> {
        let mut codes: Vec<f64> = rows
            .chunks(512)
            .filter(|chunk| chunk[0][1] == quantity)
            .map(|chunk| chunk[0][2])
            .collect();
        codes.sort_by(f64::total_cmp);
        codes
    };
    assert_eq!(
        of(0.0),
        [
            1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0, 4.0, 4.0, 4.0, 4.0
        ]
    );
    assert_eq!(
        of(1.0),
        [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]
    );
    // every block belongs to a spin
    for chunk in rows.chunks(512) {
        assert!(chunk[0][4] == 0.0 || chunk[0][4] == 1.0, "{:?}", chunk[0]);
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case T7: the on-site ladder of a cluster keeps one block on the
/// spin-orbitals: for the one site-orbital of the Hubbard atom the block
/// is `2 x 2`, its diagonal elements by default and an off-diagonal one
/// on request.
#[test]
fn t7_onsite_ladder_block_is_spin_orbital() {
    let text = format!("{ATOM}{SOLVER}{}", selection("\"chi\"", "\"pp\""));
    let dir = run(Model::Cluster, &text, "tp-atom");
    let rows = read_table(&dir.join("two_particle.txt"));
    assert_eq!(
        fs::read_to_string(dir.join("two_particle.txt"))
            .unwrap()
            .lines()
            .next(),
        Some("# t quantity channel i j omega re im")
    );
    assert_eq!(rows.len(), 2 * 512);
    assert!(
        rows.iter()
            .all(|r| r.len() == 8 && r[3] == r[4] && r[3] <= 1.0)
    );
    assert_eq!(rows[0][3], 0.0);
    assert_eq!(rows[512][3], 1.0);
    let _ = fs::remove_dir_all(&dir);

    let table = format!(
        "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\n{WIGNER}channel = \"pp\"\nelements = [{{ i = 0, j = 1 }}]\n"
    );
    let text = format!("{ATOM}{SOLVER}{table}");
    let dir = run(Model::Cluster, &text, "tp-atom-element");
    let rows = read_table(&dir.join("two_particle.txt"));
    assert_eq!(rows.len(), 512);
    assert!(
        rows.iter()
            .all(|r| r[1] == 0.0 && r[3] == 0.0 && r[4] == 1.0)
    );
    let _ = fs::remove_dir_all(&dir);
}

/// Case T8: the file of a lattice run does not depend on the number of
/// threads: GW on the ring with one and with two threads, byte for byte.
#[test]
fn t8_lattice_gw_threads_are_equivalent() {
    let table = selection("[\"chi\", \"screened\"]", "[\"charge\", \"spin\", \"gw\"]");
    let files: Vec<String> = [1usize, 2]
        .iter()
        .map(|threads| {
            let solver = SOLVER.replace("threads = 1", &format!("threads = {threads}"));
            let dir = scratch(&format!("tp-threads-{threads}"));
            execute(
                &config(
                    &format!("{RING}approximation = \"gw\"\n{solver}{table}"),
                    Model::Lattice,
                    &dir,
                )
                .unwrap(),
                &mut |_| {},
            )
            .unwrap();
            let text = fs::read_to_string(dir.join("two_particle.txt")).unwrap();
            let _ = fs::remove_dir_all(&dir);
            text
        })
        .collect();
    assert!(!files[0].is_empty());
    assert_eq!(files[0], files[1]);
}

/// Runs the binary on `text` as the subcommand `model` and returns the
/// exit code and the standard error.
fn failure(model: &str, text: &str, tag: &str) -> (i32, String) {
    let dir = scratch(tag);
    let path = dir.join("config.toml");
    fs::write(&path, text).unwrap();
    let out = Command::new(BIN)
        .args([model, path.to_str().unwrap(), "--output-dir"])
        .arg(&dir)
        .output()
        .unwrap();
    let _ = fs::remove_dir_all(&dir);
    (
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stderr).to_string(),
    )
}

/// Case T9: the invalid selections are configuration errors, the exit
/// code 1 with the cause: the screened polarization of a phonon table,
/// `chi` with the `gw` channel on a lattice, an electronic table without
/// a channel, a channel the approximation does not keep, and an
/// approximation without auxiliary blocks.
#[test]
fn t9_invalid_selections_are_configuration_errors() {
    let holstein = "[holstein]\napproximation = \"migdal\"\nnk = [2]\ng = 0.3\nomega = [1.0]\n";
    let solver = "[solver]\nnt = 20\nntau = 64\ntmax = 1.0\nbeta = 5.0\norder = 2\n";
    let table = |quantity: &str, channel: &str| {
        format!(
            "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\n{WIGNER}quantity = {quantity}\n{channel}"
        )
    };
    let born = DIMER.replace("approximation = \"gw\"", "approximation = \"2b\"");
    let cases = [
        (
            "holstein",
            format!("{holstein}{solver}{}", table("\"screened\"", "")),
            "observables.two_particle.quantity.0 (line ",
        ),
        (
            "lattice",
            format!(
                "{RING}approximation = \"gw\"\n{solver}{}",
                table("\"chi\"", "channel = \"gw\"\n")
            ),
            "`chi` of a lattice has the channels `charge` and `spin` alone",
        ),
        (
            "lattice",
            format!(
                "{RING}approximation = \"gw\"\n{solver}{}",
                table("\"chi\"", "")
            ),
            "observables.two_particle.channel: missing required key",
        ),
        (
            "lattice",
            format!(
                "{RING}approximation = \"toa\"\n{solver}{}",
                table("\"chi\"", "channel = \"gw\"\n")
            ),
            "the `toa` approximation of the lattice table keeps no `gw` channel",
        ),
        (
            "cluster",
            format!("{born}{solver}{}", table("\"chi\"", "channel = \"gw\"\n")),
            "not defined for the approximation `2b`",
        ),
    ];
    for (model, text, expected) in cases {
        let (code, stderr) = failure(model, &text, "tp-errors");
        assert_eq!(code, 1, "{model}: {stderr}");
        assert!(stderr.contains(expected), "{model}: {stderr}");
    }
}

/// The observable table of the equal-time correlations (V20 (c)): the
/// list and the selection, without a Wigner parameter.
fn equal_time_table(selection: &str) -> String {
    format!("[observables]\nlist = [\"equal_time\"]\n[observables.equal_time]\n{selection}")
}

/// The text of the GW dimer with the equal-time correlations of its
/// density channel.
fn dimer_equal_time_text() -> String {
    format!("{DIMER}{SOLVER}{}", equal_time_table("channel = \"gw\"\n"))
}

/// Case T10: `equal_time.txt` of the GW dimer is the golden standard
/// `v5-equal-time-gw-dimer` (a fixed grid: the same file in both
/// profiles): `# t quantity channel i j re im`, the four diagonal
/// elements of the `4 x 4` spin-orbital block at the 21 steps of the
/// real axis (no Matsubara row); the summary names the selection.
#[test]
fn t10_equal_time_gw_dimer_golden() {
    let dir = run(Model::Cluster, &dimer_equal_time_text(), "et-dimer");
    let text = fs::read_to_string(dir.join("equal_time.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# t quantity channel i j re im"));
    let rows = read_table(&dir.join("equal_time.txt"));
    assert_eq!(rows.len(), 21 * 4);
    assert!(
        rows.iter()
            .all(|r| r.len() == 7 && r[1] == 0.0 && r[2] == 0.0 && r[3] == r[4])
    );
    let elements: Vec<f64> = rows[..4].iter().map(|r| r[3]).collect();
    assert_eq!(elements, [0.0, 1.0, 2.0, 3.0]);
    assert_eq!(
        text,
        fs::read_to_string(golden_of("v5-equal-time-gw-dimer")).unwrap()
    );
    let summary = fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(summary.contains("observables.equal_time.quantity = chi\n"));
    assert!(summary.contains("observables.equal_time.channel = gw\n"));
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standard of the equal-time correlations (ignored):
/// `cargo test --test two_particle write_golden_equal_time -- --ignored`.
#[test]
#[ignore]
fn write_golden_equal_time() {
    let dir = run(Model::Cluster, &dimer_equal_time_text(), "et-golden");
    fs::copy(
        dir.join("equal_time.txt"),
        golden_of("v5-equal-time-gw-dimer"),
    )
    .unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case T11: the rows are the elements of the lesser component of the
/// block on the equal-time diagonal, read through `auxiliaries()` of the
/// same solve through the library, at every step.
#[test]
fn t11_equal_time_rows_are_the_lesser_diagonal() {
    let dir = run(Model::Cluster, &dimer_equal_time_text(), "et-block");
    let rows = read_table(&dir.join("equal_time.txt"));
    let cluster = hubbard_dimer(Coupling::constant(2.0), Coupling::constant(1.0));
    let solver = Run::with_grid(&cluster, 2, 0.5, 20, 128, 5.0, 0.05);
    let mut gw = GW::new(&cluster, 20, 0.05);
    let _ = solver.solve(&mut gw);
    let chi = gw
        .auxiliaries()
        .into_iter()
        .find(|a| a.quantity == AuxQuantity::Chi)
        .unwrap();
    let green = chi.green;
    let d = green.size1;
    assert_eq!(d, 4);
    let mut worst = 0.0f64;
    for r in &rows {
        let step = (r[0] / 0.05).round() as i64;
        let a = r[3] as usize;
        let value = green.less.block(green.less.idx(step, step))[a * d + a];
        worst = worst.max((value - Complex::new(r[5], r[6])).abs());
    }
    eprintln!("T11: |rows - chi^< (t, t)| {worst:.3e}");
    // the run and the library solve are two paths: their rounding
    assert!(worst <= 1e-12, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case T12: at the vanishing interaction `chi` of GW is its source and
/// `i chi^< (t, t)` is the connected density-density correlation of the
/// free trajectory, `rho_{a b} (delta_{a b} - rho_{b a})` for the
/// density matrix `rho` of the same solve through the library
/// (`docs/theory/spectrum.md`, section 7): every element of the `4 x 4`
/// block of the free dimer at every step; on the free atom `rho (1 - rho)`
/// with the occupation `rho` of the propagated state, and `f (1 - f)` with
/// the occupation `f` of the mode at the first step.
#[test]
fn t12_free_trajectory_matches_wick() {
    let free = DIMER.replace("u = [2.0, 2.0]", "u = [0.0, 0.0]");
    let mut elements = String::from("channel = \"gw\"\nelements = [");
    for a in 0..4 {
        for b in 0..4 {
            elements.push_str(&format!("{{ i = {a}, j = {b} }}, "));
        }
    }
    elements.replace_range(elements.len() - 2.., "]\n");
    let text = format!("{free}{SOLVER}{}", equal_time_table(&elements));
    let dir = run(Model::Cluster, &text, "et-wick");
    let rows = read_table(&dir.join("equal_time.txt"));
    assert_eq!(rows.len(), 21 * 16);
    let cluster = hubbard_dimer(Coupling::constant(0.0), Coupling::constant(1.0));
    let solver = Run::with_grid(&cluster, 2, 0.5, 20, 128, 5.0, 0.05);
    let mut gw = GW::new(&cluster, 20, 0.05);
    let (g, _) = solver.solve(&mut gw);
    let mut worst = 0.0f64;
    for r in &rows {
        let step = (r[0] / 0.05).round() as i64;
        let (a, b) = (r[3] as usize, r[4] as usize);
        let rho = kadanoffbaym::observables::density_matrix(
            g.get(feynman::greens::KPointIdx(0), 0),
            step,
        );
        let expected = if a == b {
            rho.get(a, a) * (1.0 - rho.get(a, a))
        } else {
            -rho.get(a, b) * rho.get(b, a)
        };
        // `i` times the row
        worst = worst.max((-r[6] - expected).abs().max(r[5].abs()));
    }
    eprintln!("T12: |i chi^< (t, t) - Wick| {worst:.3e}");
    assert!(worst <= 1e-9, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);

    // the free atom: `f (1 - f)` with `f` the occupation of the mode at
    // the first step, and `rho (1 - rho)` with the occupation `rho` of
    // the propagated state at every step (the density file of the same
    // run): the real-time propagation of the free atom at the order 2 is
    // not exactly stationary (the density drifts by 4.4e-5 over the run),
    // so the stationary value is left by the drift of `rho` alone
    let atom =
        "[cluster]\napproximation = \"gw\"\nsites = 1\nonsite = [0.0]\nu = [0.0]\nmu = 1.0\n";
    let text = format!("{atom}{SOLVER}{}", equal_time_table("channel = \"gw\"\n"));
    let dir = run(Model::Cluster, &text, "et-atom");
    let rows = read_table(&dir.join("equal_time.txt"));
    let density = read_table(&dir.join("density.txt"));
    assert_eq!(rows.len(), 21 * 2);
    assert_eq!(density.len(), 21);
    let f = 1.0 / (1.0 + (-5.0f64).exp());
    let mut worst = 0.0f64;
    let mut left = 0.0f64;
    for (step, n) in rows.chunks(2).zip(density.iter()) {
        let rho = n[1] / 2.0;
        for r in step {
            // `i` times the row against the propagated occupation
            worst = worst.max((-r[6] - rho * (1.0 - rho)).abs().max(r[5].abs()));
            // against the stationary value, within the drift of `rho`
            let drift = (-r[6] - f * (1.0 - f)).abs();
            left = left.max(drift - (rho - f).abs());
        }
    }
    eprintln!("T12: |i chi^< (t, t) - rho (1 - rho)| {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
    eprintln!("T12: |i chi^< (t, t) - f (1 - f)| - |rho - f| {left:.3e}");
    assert!(left <= 1e-12, "{left:.3e}");
    let first = (-rows[0][6] - f * (1.0 - f)).abs();
    eprintln!("T12: |i chi^< (0, 0) - f (1 - f)| {first:.3e}");
    assert!(first <= 1e-11, "{first:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case T13: the column sets of a lattice-type model: the electronic
/// blocks of GW on the ring carry the q point and the spin, the phonon
/// polarization of a phonon table neither a channel nor elements.
#[test]
fn t13_equal_time_shapes_of_a_lattice_and_a_phonon_table() {
    let text = format!(
        "{RING}approximation = \"gw\"\n{SOLVER}{}",
        equal_time_table("channel = \"charge\"\n")
    );
    let dir = run(Model::Lattice, &text, "et-ring");
    assert_eq!(
        fs::read_to_string(dir.join("equal_time.txt"))
            .unwrap()
            .lines()
            .next(),
        Some("# t quantity channel q spin i j re im")
    );
    let rows = read_table(&dir.join("equal_time.txt"));
    // the ring has two q points and two spins; its blocks have one element
    assert_eq!(rows.len(), 21 * 2 * 2);
    assert!(rows.iter().all(|r| r.len() == 9
        && r[1] == 0.0
        && r[2] == 3.0
        && r[5] == r[6]
        && r[5] == 0.0));
    let _ = fs::remove_dir_all(&dir);

    let holstein = "[holstein]\napproximation = \"migdal\"\nnk = [2]\ng = 0.3\nomega = [1.0]\n";
    let solver = "[solver]\nnt = 20\nntau = 64\ntmax = 1.0\nbeta = 5.0\norder = 2\n";
    let text = format!(
        "{holstein}{solver}{}",
        equal_time_table("quantity = \"chi\"\n")
    );
    let dir = run(Model::Holstein, &text, "et-holstein");
    assert_eq!(
        fs::read_to_string(dir.join("equal_time.txt"))
            .unwrap()
            .lines()
            .next(),
        Some("# t quantity q re im")
    );
    let rows = read_table(&dir.join("equal_time.txt"));
    assert_eq!(rows.len(), 21 * 2);
    assert!(rows.iter().all(|r| r.len() == 5 && r[1] == 0.0));
    let _ = fs::remove_dir_all(&dir);
}

/// Case T14: the invalid selections of `equal_time` are configuration
/// errors, the exit code 1 with the cause: the quantity `screened`, a
/// Wigner parameter, the missing table, an approximation without
/// auxiliary blocks, a missing channel, a q point on a cluster and a
/// channel on a phonon table.
#[test]
fn t14_invalid_equal_time_selections_are_configuration_errors() {
    let hartree = DIMER.replace("approximation = \"gw\"", "approximation = \"hf\"");
    let holstein = "[holstein]\napproximation = \"migdal\"\nnk = [2]\ng = 0.3\nomega = [1.0]\n";
    let solver = "[solver]\nnt = 20\nntau = 64\ntmax = 1.0\nbeta = 5.0\norder = 2\n";
    let cases = [
        (
            "cluster",
            format!(
                "{DIMER}{SOLVER}{}",
                equal_time_table("quantity = \"screened\"\nchannel = \"gw\"\n")
            ),
            "`equal_time` writes `chi` alone",
        ),
        (
            "cluster",
            format!(
                "{DIMER}{SOLVER}{}",
                equal_time_table("channel = \"gw\"\nt = [10]\n")
            ),
            "observables.equal_time.t (line ",
        ),
        (
            "cluster",
            format!("{DIMER}{SOLVER}[observables]\nlist = [\"equal_time\"]\n"),
            "observables.equal_time: missing required table",
        ),
        (
            "cluster",
            format!(
                "{hartree}{SOLVER}{}",
                equal_time_table("channel = \"gw\"\n")
            ),
            "not defined for the approximation `hf`",
        ),
        (
            "cluster",
            format!("{DIMER}{SOLVER}{}", equal_time_table("q = [0]\n")),
            "observables.equal_time.channel: missing required key",
        ),
        (
            "cluster",
            format!(
                "{DIMER}{SOLVER}{}",
                equal_time_table("channel = \"gw\"\nq = [0]\n")
            ),
            "observables.equal_time.q (line ",
        ),
        (
            "holstein",
            format!(
                "{holstein}{solver}{}",
                equal_time_table("channel = \"gw\"\n")
            ),
            "observables.equal_time.channel (line ",
        ),
    ];
    for (model, text, expected) in cases {
        let (code, stderr) = failure(model, &text, "et-errors");
        assert_eq!(code, 1, "{model}: {stderr}");
        assert!(stderr.contains(expected), "{model}: {stderr}");
    }
}

/// Case T15 (V25b of the v5 plan): `two_particle.txt` of a phonon table is
/// the Wigner spectrum of the phonon polarization, `# t quantity q omega
/// re im`: one row per probe step, q point and frequency, the quantity
/// `chi` alone, six cells without a channel, elements, `i` or `j` (the
/// rows carried `i` and `j` against the six-column header before, and the
/// writer panicked). The rows are the Wigner transform of the retarded
/// polarization the approximation hands out, of the same solve through the
/// library; `[hubbard-holstein]` at `U = 0` writes the file of
/// `[holstein]` under its second Born names and under `gw+migdal`.
#[test]
fn t15_two_particle_of_the_phonon_tables() {
    let table = format!(
        "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\n{WIGNER}quantity = \"chi\"\n"
    );
    let holstein_text = "[holstein]\napproximation = \"migdal\"\nnk = [2]\n\
                         hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nmu = 0.0\ng = 0.3\nomega = [1.0]\n";
    let solver_text =
        "[solver]\nnt = 20\nntau = 64\ntmax = 1.0\nbeta = 5.0\norder = 2\nthreads = 1\n";
    let text = format!("{holstein_text}{solver_text}{table}");
    let dir = run(Model::Holstein, &text, "tp-holstein");
    let file = fs::read_to_string(dir.join("two_particle.txt")).unwrap();
    assert_eq!(file.lines().next(), Some("# t quantity q omega re im"));
    let rows = read_table(&dir.join("two_particle.txt"));
    // the probe step 10, two q points, 512 frequencies
    assert_eq!(rows.len(), 2 * 512);
    assert!(
        rows.iter()
            .all(|r| r.len() == 6 && r[0] == 0.5 && r[1] == 0.0)
    );
    // the q points one after the other
    let qs: Vec<f64> = rows.chunks(512).map(|c| c[0][2]).collect();
    assert_eq!(qs, [0.0, 1.0]);

    // the rows against the Wigner transform of the polarization of the same
    // solve through the library
    let lattice = ring(2, -1.0, Coupling::constant(0.0), 0.0);
    let model = holstein(&lattice, vec![Coupling::constant(0.3); 2], vec![1.0; 2]);
    let solver = LatticeRun::with_grid(model.lattice(), 2, 0.5, 20, 64, 5.0, 0.05);
    let mut migdal = KPointMigdal::new(&model, 20, 0.05);
    let _ = solver.solve(&mut migdal);
    let auxiliaries = migdal.auxiliaries();
    assert_eq!(auxiliaries.len(), 2);
    let (t, hstep, nfft) = (10i64, 0.05f64, 512usize);
    let spacing = PI / (nfft as f64 * hstep);
    let mut worst = 0.0f64;
    for (q, auxiliary) in auxiliaries.iter().enumerate() {
        assert_eq!((auxiliary.channel, auxiliary.q), (None, Some(q)));
        let green = auxiliary.green;
        assert_eq!((green.size1, green.size2), (1, 1));
        let transform = wigner_elements_shaped(
            WindowShape::Hann,
            1,
            &[(0, 0)],
            |t1, t2| green.ret.block(green.ret.idx(t1, t2)),
            t,
            8,
            nfft,
            hstep,
        );
        for r in rows.iter().filter(|r| r[2] == q as f64) {
            let p = (r[3] / spacing).round() as i64 + nfft as i64 / 2 - 1;
            let value = transform[p as usize].get(0, 0);
            worst = worst.max((value - Complex::new(r[4], r[5])).abs());
        }
    }
    eprintln!("T15: |rows - Wigner transform| {worst:.3e}");
    // the run and the library solve are two paths: their rounding
    // (measured: 3.1e-16 in the debug profile)
    assert!(worst <= 1e-9, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);

    // `[hubbard-holstein]` at `U = 0`: the file of `[holstein]`, under the
    // second Born names and under `gw+migdal`
    let hubbard = "[hubbard-holstein]\napproximation = \"{name}\"\nnk = [2]\n\
                   hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [0.0]\nmu = 0.0\ng = 0.3\nomega = [1.0]\n";
    for name in ["2b+migdal", "2b+migdal+cross", "gw+migdal"] {
        let text = format!("{}{solver_text}{table}", hubbard.replace("{name}", name));
        let dir = run(Model::HubbardHolstein, &text, "tp-hh-polarization");
        assert_eq!(
            fs::read_to_string(dir.join("two_particle.txt")).unwrap(),
            file,
            "{name}"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case T16 (V25b of the v5 plan): a selection with a channel on
/// `[hubbard-holstein]` takes the two-particle blocks of the electronic
/// part in the columns of `[lattice]`: at `g = 0` the `two_particle.txt`
/// and `equal_time.txt` of `gw+migdal`, `tpp+migdal` and `tph+migdal`
/// are those of `gw`, `tpp` and `tph` of the lattice, file for file.
#[test]
fn t16_electronic_blocks_of_the_phonon_tables() {
    let hubbard = "[hubbard-holstein]\napproximation = \"{name}\"\nnk = [2]\n\
                   hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [2.0]\nmu = 1.0\ng = 0.0\nomega = [1.0]\n";
    let cases = [
        ("gw", "gw+migdal", "[\"charge\", \"spin\", \"gw\"]"),
        ("tpp", "tpp+migdal", "\"pp\""),
        ("tph", "tph+migdal", "\"ph\""),
    ];
    for (x, name, channels) in cases {
        // the Wigner spectra
        let text = format!(
            "{RING}approximation = \"{x}\"\n{SOLVER}{}",
            selection("[\"chi\", \"screened\"]", channels)
        );
        let lattice_dir = run(Model::Lattice, &text, "tp16-lattice");
        let text = format!(
            "{}{SOLVER}{}",
            hubbard.replace("{name}", name),
            selection("[\"chi\", \"screened\"]", channels)
        );
        let dir = run(Model::HubbardHolstein, &text, "tp16-combination");
        assert_eq!(
            fs::read_to_string(dir.join("two_particle.txt")).unwrap(),
            fs::read_to_string(lattice_dir.join("two_particle.txt")).unwrap(),
            "{name}: two_particle.txt"
        );
        // the equal-time correlations
        let text = format!(
            "{RING}approximation = \"{x}\"\n{SOLVER}{}",
            equal_time_table(&format!("channel = {channels}\n"))
        );
        let lattice_time = run(Model::Lattice, &text, "tp16-lattice-time");
        let text = format!(
            "{}{SOLVER}{}",
            hubbard.replace("{name}", name),
            equal_time_table(&format!("channel = {channels}\n"))
        );
        let dir_time = run(Model::HubbardHolstein, &text, "tp16-combination-time");
        assert_eq!(
            fs::read_to_string(dir_time.join("equal_time.txt")).unwrap(),
            fs::read_to_string(lattice_time.join("equal_time.txt")).unwrap(),
            "{name}: equal_time.txt"
        );
        for d in [dir, lattice_dir, dir_time, lattice_time] {
            let _ = fs::remove_dir_all(d);
        }
    }
}

/// Case T17 (V25b of the v5 plan): the invalid two-particle selections on
/// the phonon tables are configuration errors, the exit code 1 with the
/// cause: a channel on `[holstein]`, on the key without its index; a
/// channel under the second Born name of `[hubbard-holstein]`, which
/// names the approximation; a channel the electronic part does not keep;
/// `chi` with the `gw` channel alone under `gw+migdal`; an element on the
/// phonon polarization.
#[test]
fn t17_invalid_selections_of_the_phonon_tables() {
    let holstein_text =
        "[holstein]\napproximation = \"migdal\"\nnk = [2]\ng = 0.3\nomega = [1.0]\n";
    let hubbard = |name: &str| {
        format!(
            "[hubbard-holstein]\napproximation = \"{name}\"\nnk = [2]\nu = [1.0]\ng = 0.3\nomega = [1.0]\n"
        )
    };
    let solver = "[solver]\nnt = 20\nntau = 64\ntmax = 1.0\nbeta = 5.0\norder = 2\n";
    let table = |quantity: &str, rest: &str| {
        format!(
            "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\n{WIGNER}quantity = {quantity}\n{rest}"
        )
    };
    let cases = [
        (
            "holstein",
            format!(
                "{holstein_text}{solver}{}",
                table("\"chi\"", "channel = \"gw\"\n")
            ),
            "observables.two_particle.channel (line ",
        ),
        (
            "holstein",
            format!(
                "{holstein_text}{solver}{}",
                table("\"chi\"", "channel = \"gw\"\n")
            ),
            "the phonon polarization has no channel",
        ),
        (
            "hubbard-holstein",
            format!(
                "{}{solver}{}",
                hubbard("2b+migdal"),
                table("\"chi\"", "channel = \"gw\"\n")
            ),
            "the `2b+migdal` approximation of the hubbard-holstein table keeps no `gw` channel",
        ),
        (
            "hubbard-holstein",
            format!(
                "{}{solver}{}",
                hubbard("tpp+migdal"),
                table("\"chi\"", "channel = \"ph\"\n")
            ),
            "the `tpp+migdal` approximation of the hubbard-holstein table keeps no `ph` channel",
        ),
        (
            "hubbard-holstein",
            format!(
                "{}{solver}{}",
                hubbard("gw+migdal"),
                table("\"chi\"", "channel = \"gw\"\n")
            ),
            "`chi` of a lattice has the channels `charge` and `spin` alone",
        ),
        (
            "holstein",
            format!(
                "{holstein_text}{solver}{}",
                table("\"chi\"", "elements = [{ i = 0, j = 0 }]\n")
            ),
            "a phonon mode is a scalar, its element (0, 0) alone",
        ),
    ];
    for (model, text, expected) in cases {
        let (code, stderr) = failure(model, &text, "tp17-errors");
        assert_eq!(code, 1, "{model}: {stderr}");
        assert!(stderr.contains(expected), "{model}: {stderr}");
    }
}
