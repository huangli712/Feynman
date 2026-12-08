//
// Project : QuYuan (曲院)
// File    : src/ed/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the exact-diagonalization reference of the Holstein model
//

//!
//! Exact diagonalization of the Holstein model of one or two sites with
//! local Einstein phonons (`docs/theory/migdal.md`, section 7): the
//! grand-canonical Hamiltonian
//!
//! ```math
//! K = sum_{i j sigma} t_{i j} c^dag_{i sigma} c_{j sigma}
//!   + sum_i [ eps_i n_i + U_i n_{i up} n_{i down} - mu n_i ]
//!   + sum_i [ Omega_i ( b^dag_i b_i + 1 / 2 ) + g_i n_i ( b_i + b^dag_i ) ],
//! ```
//!
//! with the phonon number of every site truncated to `M`. A sector of the
//! total electron number is the occupation patterns of the spin-orbitals
//! tensor the phonon Fock space of the truncation; the thermal state is
//! the grand-canonical trace over these sectors (`ed/hubbard.rs`), with
//! one global energy reference. The reference provides the densities, the
//! displacement `X_i = b_i + b^dag_i`, the second moments of `X_i` and
//! `P_i = -i (b_i - b^dag_i)`, the phonon numbers, the energies and the
//! Matsubara Green's function in the Lehmann representation, and the exact
//! real-time evolution after a quench to a constant `K_1`.
//!
//! *Remarks* : *Index*
//!
//! The spin-orbital `(i, sigma)` sits at `a = 2 i + sigma`, as in the
//! dense block of a cluster with one orbital per site. The phonon state
//! of a sector basis vector is `m_0 + (M + 1) m_1`, the occupation of
//! site `i` at the stride `(M + 1)^i`; the combined index of a pattern
//! `p` and a phonon state is `p (M + 1)^{n_sites} + phonon`.
//!

use crate::ed::basis::Sector;
use crate::ed::hubbard::{RealTimeEvolution, ThermalState};
use crate::ed::model::SectorModel;

use crate::ed::model::trace_product;

/// The maximal number of sites of the reference (the largest sector of
/// the two-site cluster has `6 (M + 1)^2` states).
pub const MAX_SITES: usize = 2;

/// The observables of the reference.
#[derive(Clone, Debug, PartialEq)]
pub struct HolsteinValues {
    /// The densities `< n_{i sigma} >`, the index `2 i + sigma`.
    pub density: Vec<f64>,

    /// The displacements `< X_i >`.
    pub x: Vec<f64>,

    /// The second moments `< X_i^2 >`.
    pub x2: Vec<f64>,

    /// The second moments `< P_i^2 >`.
    pub p2: Vec<f64>,

    /// The phonon numbers `< b^dag_i b_i >`.
    pub phonon: Vec<f64>,

    /// The one-particle energy, the hoppings and the on-site energies.
    pub e0: f64,

    /// The Hubbard interaction energy `< H_U >`.
    pub eu: f64,

    /// The electron-phonon interaction energy `< H_ep >`.
    pub eep: f64,

    /// The phonon energy `< H_ph >`, the zero point included.
    pub eph: f64,
}

/// A Holstein cluster with constant parameters and local Einstein
/// phonons truncated to `n_phonons` per site.
#[derive(Clone, Debug, PartialEq)]
pub struct HolsteinModel {
    /// The number of sites, at most `MAX_SITES`.
    pub n_sites: usize,

    /// The on-site energies `eps_i`.
    eps: Vec<f64>,

    /// The hoppings `(i, j, t_ij)`, between distinct sites.
    hopping: Vec<(usize, usize, f64)>,

    /// The on-site interactions `U_i`.
    u: Vec<f64>,

    /// The Zeeman fields `h_i`: spin up takes `- h_i`, spin down `+ h_i`;
    /// zero unless `with_zeeman` sets them.
    zeeman: Vec<f64>,

    /// The chemical potential `mu`.
    mu: f64,

    /// The electron-phonon couplings `g_i`.
    g: Vec<f64>,

    /// The phonon frequencies `Omega_i`.
    omega: Vec<f64>,

    /// The highest phonon number kept on a site, `M`.
    n_phonons: usize,
}

impl HolsteinModel {
    /// The model of `n_sites` sites; the lists have one entry per site
    /// (per bond for the hoppings).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n_sites: usize,
        eps: Vec<f64>,
        hopping: Vec<(usize, usize, f64)>,
        u: Vec<f64>,
        mu: f64,
        g: Vec<f64>,
        omega: Vec<f64>,
        n_phonons: usize,
    ) -> HolsteinModel {
        assert!(
            (1..=MAX_SITES).contains(&n_sites),
            "HolsteinModel: 1 to {MAX_SITES} sites"
        );
        assert_eq!(eps.len(), n_sites, "HolsteinModel: one eps_i per site");
        assert_eq!(u.len(), n_sites, "HolsteinModel: one U_i per site");
        assert_eq!(g.len(), n_sites, "HolsteinModel: one g_i per site");
        assert_eq!(omega.len(), n_sites, "HolsteinModel: one Omega_i per site");
        for &w in &omega {
            assert!(w > 0.0, "HolsteinModel: positive frequencies, got {w}");
        }
        for &(i, j, _) in &hopping {
            assert!(
                i < n_sites && j < n_sites && i != j,
                "HolsteinModel: hopping between distinct sites"
            );
        }
        HolsteinModel {
            n_sites,
            eps,
            hopping,
            u,
            zeeman: vec![0.0; n_sites],
            mu,
            g,
            omega,
            n_phonons,
        }
    }

    /// The model with the Zeeman field `sum_i h_i (n_{i down} - n_{i up})`:
    /// spin up takes `- h_i` and spin down `+ h_i` (the `zeeman` field of
    /// `model::Cluster`, `docs/theory/hf.md`, section 1).
    ///
    /// # Panics
    ///
    /// Panics unless the list has one entry per site.
    pub fn with_zeeman(mut self, zeeman: Vec<f64>) -> HolsteinModel {
        assert_eq!(
            zeeman.len(),
            self.n_sites,
            "HolsteinModel::with_zeeman: one h_i per site"
        );
        self.zeeman = zeeman;
        self
    }

    /// The number of phonon states of a site.
    fn phonon_states(&self) -> usize {
        self.n_phonons + 1
    }

    /// The number of phonon states of the cluster.
    fn phonon_space(&self) -> usize {
        self.phonon_states().pow(self.n_sites as u32)
    }

    /// The phonon number of the site `i` in the phonon state `ph`.
    fn occupation(&self, ph: usize, i: usize) -> usize {
        (ph / self.phonon_states().pow(i as u32)) % self.phonon_states()
    }

    /// The combined index of the pattern `p` and the phonon state `ph`.
    fn index(&self, p: usize, ph: usize) -> usize {
        p * self.phonon_space() + ph
    }

    /// The dimension of the sector.
    fn dimension(&self, sector: &Sector) -> usize {
        sector.len() * self.phonon_space()
    }

    /// The matrix of a phonon operator of the site `i` in the sector,
    /// multiplied by the density `n_i` of the pattern when `electrons` is
    /// set: `op(m', m)` is the amplitude `< m' | op | m >`.
    fn phonon_matrix(
        &self,
        sector: &Sector,
        i: usize,
        electrons: bool,
        op: impl Fn(usize, usize) -> f64,
    ) -> Vec<f64> {
        let (space, states, stride) = (
            self.phonon_space(),
            self.phonon_states(),
            self.phonon_states().pow(i as u32),
        );
        let dim = self.dimension(sector);
        let mut out = vec![0.0; dim * dim];
        for (p, &s) in sector.states.iter().enumerate() {
            let factor = if electrons {
                (occupied(s, 2 * i) + occupied(s, 2 * i + 1)) as f64
            } else {
                1.0
            };
            for ph in 0..space {
                let m = (ph / stride) % states;
                for m2 in 0..states {
                    let amp = op(m2, m);
                    if amp != 0.0 {
                        let ph2 = ph as i64 + (m2 as i64 - m as i64) * stride as i64;
                        out[self.index(p, ph2 as usize) * dim + self.index(p, ph)] += factor * amp;
                    }
                }
            }
        }
        out
    }

    /// The matrix of the one-particle Hamiltonian (the hoppings and the
    /// on-site energies, no chemical potential) in the sector.
    fn one_particle_matrix(&self, sector: &Sector) -> Vec<f64> {
        let dim = self.dimension(sector);
        let mut out = vec![0.0; dim * dim];
        for (p, &s) in sector.states.iter().enumerate() {
            for i in 0..self.n_sites {
                let n = occupied(s, 2 * i) + occupied(s, 2 * i + 1);
                for ph in 0..self.phonon_space() {
                    let d = self.index(p, ph);
                    out[d * dim + d] += self.eps[i] * n as f64;
                }
            }
            for &(i, j, t) in &self.hopping {
                for &(src, dst) in &[(j, i), (i, j)] {
                    for sigma in 0..2 {
                        let (a, b) = (2 * dst + sigma, 2 * src + sigma);
                        // < q | c^dag_a c_b | p >: c_b removes b, c^dag_a adds a
                        if occupied(s, b) == 0 {
                            continue;
                        }
                        let sign_b = jordan_wigner(s, b);
                        let s1 = s & !(1 << b);
                        if occupied(s1, a) == 1 {
                            continue;
                        }
                        let sign = sign_b * jordan_wigner(s1, a);
                        let q = sector.position(s1 | (1 << a));
                        for ph in 0..self.phonon_space() {
                            out[self.index(q, ph) * dim + self.index(p, ph)] += sign * t;
                        }
                    }
                }
            }
        }
        out
    }

    /// The matrix of the projector `n_{i sigma}` in the sector.
    fn number_matrix(&self, sector: &Sector, i: usize, sigma: usize) -> Vec<f64> {
        let dim = self.dimension(sector);
        let mut out = vec![0.0; dim * dim];
        for (p, &s) in sector.states.iter().enumerate() {
            let d = occupied(s, 2 * i + sigma) as f64;
            for ph in 0..self.phonon_space() {
                let r = self.index(p, ph);
                out[r * dim + r] = d;
            }
        }
        out
    }

    /// The matrix of the projector `n_{i up} n_{i down}` in the sector.
    fn double_matrix(&self, sector: &Sector, i: usize) -> Vec<f64> {
        let dim = self.dimension(sector);
        let mut out = vec![0.0; dim * dim];
        for (p, &s) in sector.states.iter().enumerate() {
            let d = (occupied(s, 2 * i) * occupied(s, 2 * i + 1)) as f64;
            for ph in 0..self.phonon_space() {
                let r = self.index(p, ph);
                out[r * dim + r] = d;
            }
        }
        out
    }
}

impl SectorModel for HolsteinModel {
    fn n_spin_orbitals(&self) -> usize {
        2 * self.n_sites
    }

    fn sectors(&self) -> Vec<Sector> {
        (0..=2 * self.n_sites)
            .map(|p| Sector::new(2 * self.n_sites, p))
            .collect()
    }

    fn sector_dim(&self, particles: usize) -> usize {
        Sector::new(2 * self.n_sites, particles).len() * self.phonon_space()
    }

    fn sector_matrix(&self, sector: &Sector) -> Vec<f64> {
        let dim = self.dimension(sector);
        let mut k = self.one_particle_matrix(sector);
        let space = self.phonon_space();
        for (p, &s) in sector.states.iter().enumerate() {
            // the chemical potential, once per pattern
            for ph in 0..space {
                let d = self.index(p, ph);
                k[d * dim + d] -= self.mu * s.count_ones() as f64;
            }
            for i in 0..self.n_sites {
                let (n_up, n_dn) = (occupied(s, 2 * i), occupied(s, 2 * i + 1));
                let n = (n_up + n_dn) as f64;
                for ph in 0..space {
                    let d = self.index(p, ph);
                    k[d * dim + d] += self.u[i] * (n_up * n_dn) as f64
                        + self.omega[i] * (self.occupation(ph, i) as f64 + 0.5)
                        + self.zeeman[i] * ((n_dn as f64) - (n_up as f64));
                }
                // `g_i n_i (b_i + b^dag_i)`
                if n == 0.0 {
                    continue;
                }
                let stride = self.phonon_states().pow(i as u32);
                for ph in 0..space {
                    let m = self.occupation(ph, i);
                    let d = self.index(p, ph);
                    if m < self.n_phonons {
                        let up = self.index(p, ph + stride);
                        k[up * dim + d] += self.g[i] * n * ((m + 1) as f64).sqrt();
                    }
                    if m > 0 {
                        let down = self.index(p, ph - stride);
                        k[down * dim + d] += self.g[i] * n * (m as f64).sqrt();
                    }
                }
            }
        }
        k
    }

    fn annihilation_matrix(&self, particles: usize, a: usize) -> Vec<f64> {
        let sectors = self.sectors();
        let (lower, upper) = (&sectors[particles], &sectors[particles + 1]);
        let (space, m) = (self.phonon_space(), self.sector_dim(particles + 1));
        // the phonon states are spectators
        let mut raw = vec![0.0; self.sector_dim(particles) * m];
        for q in 0..upper.len() {
            let (sign, p) = upper.annihilate(lower, a, q);
            if p != usize::MAX {
                for ph in 0..space {
                    raw[self.index(p, ph) * m + self.index(q, ph)] = sign;
                }
            }
        }
        raw
    }
}

/// The observables of the thermal state of `model`.
pub fn thermal_values(state: &ThermalState, model: &HolsteinModel) -> HolsteinValues {
    // the density operator of every sector, built once
    let rho: Vec<Vec<f64>> = (0..=2 * model.n_sites)
        .map(|n| state.density_operator(n))
        .collect();
    build(&rho, model)
}

/// The observables of the exact evolution under `model` at time `t`.
pub fn values_at(evolution: &RealTimeEvolution, model: &HolsteinModel, t: f64) -> HolsteinValues {
    let rho: Vec<Vec<f64>> = (0..=2 * model.n_sites)
        .map(|n| evolution.density_operator(n, t))
        .collect();
    build(&rho, model)
}

/// The observables of the density operators `rho` of the sectors: the
/// matrix of every operator is contracted with the density operator of
/// its sector, `O(dim^2)` each.
fn build(rho: &[Vec<f64>], model: &HolsteinModel) -> HolsteinValues {
    let sum = |matrix: &dyn Fn(&Sector) -> Vec<f64>| -> f64 {
        (0..=2 * model.n_sites)
            .map(|n| {
                let sector = Sector::new(2 * model.n_sites, n);
                trace_product(&rho[n], &matrix(&sector), model.dimension(&sector))
            })
            .sum()
    };
    let n = model.n_sites;
    let mut density = Vec::with_capacity(2 * n);
    for i in 0..n {
        for sigma in 0..2 {
            density.push(sum(&|sector| model.number_matrix(sector, i, sigma)));
        }
    }
    let mut x = Vec::with_capacity(n);
    let mut x2 = Vec::with_capacity(n);
    let mut p2 = Vec::with_capacity(n);
    let mut phonon = Vec::with_capacity(n);
    for i in 0..n {
        x.push(sum(&|sector| {
            model.phonon_matrix(sector, i, false, x_amplitude)
        }));
        x2.push(sum(&|sector| {
            model.phonon_matrix(sector, i, false, x2_amplitude)
        }));
        p2.push(sum(&|sector| {
            model.phonon_matrix(sector, i, false, p2_amplitude)
        }));
        phonon.push(sum(&|sector| {
            model.phonon_matrix(
                sector,
                i,
                false,
                |m2, m| if m2 == m { m as f64 } else { 0.0 },
            )
        }));
    }
    let eu: f64 = (0..n)
        .map(|i| model.u[i] * sum(&|sector| model.double_matrix(sector, i)))
        .sum();
    let eep: f64 = (0..n)
        .map(|i| model.g[i] * sum(&|sector| model.phonon_matrix(sector, i, true, x_amplitude)))
        .sum();
    let eph: f64 = (0..n).map(|i| model.omega[i] * (phonon[i] + 0.5)).sum();
    HolsteinValues {
        density,
        x,
        x2,
        p2,
        phonon,
        e0: sum(&|sector| model.one_particle_matrix(sector)),
        eu,
        eep,
        eph,
    }
}

/// The amplitude `< m' | b + b^dag | m >`.
fn x_amplitude(m2: usize, m: usize) -> f64 {
    match m2 as i64 - m as i64 {
        1 => ((m + 1) as f64).sqrt(),
        -1 => (m as f64).sqrt(),
        _ => 0.0,
    }
}

/// The amplitude `< m' | (b + b^dag)^2 | m >`.
fn x2_amplitude(m2: usize, m: usize) -> f64 {
    match m2 as i64 - m as i64 {
        2 => (((m + 1) * (m + 2)) as f64).sqrt(),
        -2 => ((m * m.saturating_sub(1)) as f64).sqrt(),
        0 => (2 * m + 1) as f64,
        _ => 0.0,
    }
}

/// The amplitude `< m' | P^2 | m >` with `P = -i (b - b^dag)`.
fn p2_amplitude(m2: usize, m: usize) -> f64 {
    match m2 as i64 - m as i64 {
        2 => -(((m + 1) * (m + 2)) as f64).sqrt(),
        -2 => -((m * m.saturating_sub(1)) as f64).sqrt(),
        0 => (2 * m + 1) as f64,
        _ => 0.0,
    }
}

/// Whether the spin-orbital `a` is occupied in the pattern `s` (0 or 1).
fn occupied(s: u32, a: usize) -> u32 {
    (s >> a) & 1
}

/// The Jordan-Wigner sign `(-1)^{sum_{b < a} n_b}` of the mode `a`.
fn jordan_wigner(s: u32, a: usize) -> f64 {
    if (s & ((1 << a) - 1)).count_ones().is_multiple_of(2) {
        1.0
    } else {
        -1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::ed::HubbardModel;

    /// The atom with one electron in the ground state: `U` keeps the
    /// two-electron state away, a large `beta` the empty state.
    fn one_electron_atom(m: usize) -> (HolsteinModel, f64) {
        (
            HolsteinModel::new(
                1,
                vec![0.0],
                vec![],
                vec![2.0],
                0.7,
                vec![0.5],
                vec![1.0],
                m,
            ),
            60.0,
        )
    }

    /// The Zeeman field of the atom moves the one-electron levels by
    /// `- h` (spin up) and `+ h` (spin down): the sorted diagonal of the
    /// one-electron sector at `g = 0` holds `Omega (n + 1/2) -/+ h`.
    #[test]
    fn zeeman_field_splits_the_atom_levels() {
        let model = HolsteinModel::new(
            1,
            vec![0.0],
            vec![],
            vec![0.0],
            0.0,
            vec![0.0],
            vec![1.0],
            1,
        )
        .with_zeeman(vec![0.3]);
        let sector = Sector::new(2, 1);
        let k = model.sector_matrix(&sector);
        let dim = model.dimension(&sector);
        let mut diagonal: Vec<f64> = (0..dim).map(|d| k[d * dim + d]).collect();
        diagonal.sort_by(|a, b| a.total_cmp(b));
        for (x, want) in diagonal.iter().zip([0.2, 0.8, 1.2, 1.8]) {
            assert!((x - want).abs() < 1e-15, "{diagonal:?}");
        }
    }

    /// Case U9: the atom with one electron is the displaced oscillator of
    /// the Lang-Firsov solution, converged in the truncation `M`: the
    /// energy `- g^2 / Omega + Omega / 2`, `< X > = - 2 g / Omega`,
    /// `< X^2 > = 4 g^2 / Omega^2 + 1`, `< P^2 > = 1`,
    /// `< b^dag b > = g^2 / Omega^2`; in a thermal mixture of the electron
    /// numbers every sector carries its own displaced oscillator, so
    /// `< X > = - 2 g < n > / Omega` whatever the state (the polaron shift
    /// `- g^2 n^2 / Omega` breaks the particle-hole symmetry of the atom).
    #[test]
    fn one_electron_atom_is_the_displaced_oscillator() {
        for m in [4usize, 8, 12] {
            let (model, beta) = one_electron_atom(m);
            let v = thermal_values(&ThermalState::new(&model, beta), &model);
            let e = v.e0 + v.eu + v.eep + v.eph;
            eprintln!(
                "M = {m}: E - (-g^2/Omega + Omega/2) = {:.3e}, <X> + 2g/Omega = {:.3e}, \
                 <X^2> - 2 = {:.3e}, <P^2> - 1 = {:.3e}, <b^dag b> - 1/4 = {:.3e}",
                e - 0.25,
                v.x[0] + 1.0,
                v.x2[0] - 2.0,
                v.p2[0] - 1.0,
                v.phonon[0] - 0.25
            );
            let tol = match m {
                4 => 1e-2,
                8 => 1e-6,
                _ => 1e-9,
            };
            assert!((v.x[0] + 1.0).abs() < tol, "M = {m}: <X> {}", v.x[0]);
            assert!((v.x2[0] - 2.0).abs() < tol, "M = {m}: <X^2> {}", v.x2[0]);
            assert!((v.p2[0] - 1.0).abs() < tol, "M = {m}: <P^2> {}", v.p2[0]);
            assert!(
                (v.phonon[0] - 0.25).abs() < tol,
                "M = {m}: <b^dag b> {}",
                v.phonon[0]
            );
            assert!((e - 0.25).abs() < tol, "M = {m}: E {e}");
            assert!((v.density[0] + v.density[1] - 1.0).abs() < 1e-10);
        }
        // a thermal mixture of zero, one and two electrons: the
        // displacement follows the density
        let (model, _) = one_electron_atom(12);
        let v = thermal_values(&ThermalState::new(&model, 5.0), &model);
        let n = v.density[0] + v.density[1];
        eprintln!(
            "mixture: n = {n:.6}, <X> + 2 g n / Omega = {:.3e}",
            v.x[0] + n
        );
        assert!(n > 0.9 && n < 1.1, "n {n}");
        // the two-electron component is a coherent state of mean phonon
        // number `(2 g / Omega)^2 = 1`: the truncation at `M = 12` limits
        // the identity
        assert!((v.x[0] + n).abs() < 1e-8, "{}", v.x[0]);
    }

    /// Case U10: `g = 0` leaves the electrons those of `HubbardModel` and
    /// the phonons free: the densities and the Matsubara Green's function
    /// agree, the phonon number is the Bose occupation.
    #[test]
    fn zero_coupling_is_the_hubbard_model_and_free_phonons() {
        let (beta, w) = (5.0f64, 1.3f64);
        let model = HolsteinModel::new(
            2,
            vec![0.2, -0.1],
            vec![(0, 1, 1.1)],
            vec![1.0, 1.0],
            0.4,
            vec![0.0, 0.0],
            vec![w, w],
            6,
        );
        let hubbard = HubbardModel::new(2, vec![0.2, -0.1], vec![(0, 1, 1.1)], vec![1.0, 1.0], 0.4);
        let state = ThermalState::new(&model, beta);
        let reference = ThermalState::new(&hubbard, beta);
        let v = thermal_values(&state, &model);
        for i in 0..2 {
            for sigma in 0..2 {
                let d = v.density[2 * i + sigma] - reference.density(&hubbard, i, sigma);
                assert!(d.abs() < 1e-12, "{d}");
            }
            let nb = 1.0 / ((beta * w).exp() - 1.0);
            assert!((v.phonon[i] - nb).abs() < 1e-12, "{} {nb}", v.phonon[i]);
            assert!(v.x[i].abs() < 1e-12);
            assert!((v.x2[i] - (2.0 * nb + 1.0)).abs() < 1e-12);
            assert!((v.p2[i] - (2.0 * nb + 1.0)).abs() < 1e-12);
        }
        for tau in [0.0f64, 0.37, 1.9, beta] {
            let d = state.green(&model, 0, 3, tau) - reference.green(&hubbard, 0, 3, tau);
            assert!(d.abs() < 1e-12, "tau {tau}: {d}");
        }
        // the exact evolution conserves the state without a quench
        let evolution = RealTimeEvolution::new(&model, &model, beta);
        let v0 = thermal_values(&state, &model);
        for t in [0.0f64, 0.3, 2.0] {
            let vt = values_at(&evolution, &model, t);
            for i in 0..4 {
                assert!((vt.density[i] - v0.density[i]).abs() < 1e-10);
            }
            assert!((vt.x[0] - v0.x[0]).abs() < 1e-10);
            assert!((vt.eep - v0.eep).abs() < 1e-10);
        }
    }
}
