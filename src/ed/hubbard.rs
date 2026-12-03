//
// Project : QuYuan (曲院)
// File    : src/ed/hubbard.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the exact-diagonalization reference of the spin Hubbard cluster
//

//!
//! Exact diagonalization of a spin Hubbard cluster of at most four sites
//! (`docs/theory/born2.md`, section 5): the thermal state as the
//! grand-canonical trace over the particle-number sectors, the
//! densities, the double occupancies, the Matsubara Green's function in
//! the Lehmann representation, and the exact real-time evolution after a
//! quench to a constant Hamiltonian.
//!
//! *Remarks* : *Conventions*
//!
//! The spin-orbital `(i, sigma)` sits at `a = 2 i + sigma`, as in the
//! dense block of a cluster with one orbital per site. The Hamiltonian
//! is `K = h - mu N + H_U` with `h` the on-site energies and hoppings and
//! `H_U = sum_i U_i n_{i up} n_{i down}`; the Green's function is
//! `G_{a b}(tau) = - < T c_a(tau) c^dag_b(0) >` on `0 <= tau <= beta`,
//! the convention of the library's Matsubara component, so that
//! `rho_{a b} = < c^dag_b c_a > = -G_{a b}(beta)`.
//!

use crate::ed::basis::Sector;
use crate::ed::model::{SectorEig, SectorModel};

use crate::ed::jacobi::eigh_symmetric;
use crate::ed::model::{annihilation, trace_product};

/// The maximal number of sites of the reference (sector sizes at most
/// `C(8, 4) = 70`).
pub const MAX_SITES: usize = 4;

/// A spin Hubbard cluster with constant parameters.
#[derive(Clone, Debug)]
pub struct HubbardModel {
    /// The number of sites, at most `MAX_SITES`.
    pub n_sites: usize,

    /// The on-site energies `eps_i`.
    eps: Vec<f64>,

    /// The hoppings `(i, j, t_ij)`, between distinct sites.
    hopping: Vec<(usize, usize, f64)>,

    /// The on-site interactions `U_i`.
    u: Vec<f64>,

    /// The chemical potential `mu`.
    mu: f64,
}

impl HubbardModel {
    /// The model of `n_sites` sites; the lists have one entry per site
    /// (per bond for the hoppings).
    pub fn new(
        n_sites: usize,
        eps: Vec<f64>,
        hopping: Vec<(usize, usize, f64)>,
        u: Vec<f64>,
        mu: f64,
    ) -> HubbardModel {
        assert!(
            (1..=MAX_SITES).contains(&n_sites),
            "HubbardModel: 1 to {MAX_SITES} sites"
        );
        assert_eq!(eps.len(), n_sites, "HubbardModel: one eps_i per site");
        assert_eq!(u.len(), n_sites, "HubbardModel: one U_i per site");
        for &(i, j, _) in &hopping {
            assert!(
                i < n_sites && j < n_sites && i != j,
                "HubbardModel: hopping between distinct sites"
            );
        }
        HubbardModel {
            n_sites,
            eps,
            hopping,
            u,
            mu,
        }
    }

    /// The sectors `0..=2 n_sites`.
    pub fn sectors(&self) -> Vec<Sector> {
        (0..=2 * self.n_sites)
            .map(|p| Sector::new(2 * self.n_sites, p))
            .collect()
    }

    /// `K` in the sector `sector` (row major).
    pub fn sector_matrix(&self, sector: &Sector) -> Vec<f64> {
        let dim = sector.len();
        let mut k = vec![0.0; dim * dim];
        for p in 0..dim {
            let s = sector.states[p];
            let mut e = -self.mu * s.count_ones() as f64;
            for i in 0..self.n_sites {
                let (n_up, n_dn) = (occupied(s, 2 * i), occupied(s, 2 * i + 1));
                e += self.eps[i] * ((n_up + n_dn) as f64) + self.u[i] * (n_up * n_dn) as f64;
            }
            k[p * dim + p] = e;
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
                        k[q * dim + p] += sign * t;
                    }
                }
            }
        }
        k
    }

    /// The projector `n_{i sigma}` in the sector (a diagonal matrix).
    fn number_matrix(&self, sector: &Sector, i: usize, sigma: usize) -> Vec<f64> {
        let dim = sector.len();
        let mut out = vec![0.0; dim * dim];
        for p in 0..dim {
            out[p * dim + p] = occupied(sector.states[p], 2 * i + sigma) as f64;
        }
        out
    }

    /// The projector `n_{i up} n_{i down}` in the sector.
    fn double_matrix(&self, sector: &Sector, i: usize) -> Vec<f64> {
        let dim = sector.len();
        let mut out = vec![0.0; dim * dim];
        for p in 0..dim {
            let s = sector.states[p];
            out[p * dim + p] = (occupied(s, 2 * i) * occupied(s, 2 * i + 1)) as f64;
        }
        out
    }
}

impl SectorModel for HubbardModel {
    fn n_spin_orbitals(&self) -> usize {
        2 * self.n_sites
    }

    fn sectors(&self) -> Vec<Sector> {
        HubbardModel::sectors(self)
    }

    fn sector_matrix(&self, sector: &Sector) -> Vec<f64> {
        HubbardModel::sector_matrix(self, sector)
    }
}

/// The thermal state of a model at the inverse temperature `beta`: the
/// eigen-decomposition of every sector and the normalized Boltzmann
/// weights.
#[derive(Clone, Debug)]
pub struct ThermalState {
    /// The sectors.
    sectors: Vec<Sector>,

    /// The eigen-decomposition of `K` per sector.
    diag: Vec<SectorEig>,

    /// The weights `e^{-beta E} / Z` per sector and eigenstate.
    weights: Vec<Vec<f64>>,
}

impl ThermalState {
    /// The thermal state of `model` at `beta`.
    pub fn new(model: &impl SectorModel, beta: f64) -> ThermalState {
        let sectors = model.sectors();
        let mut diag = Vec::new();
        for (n, sector) in sectors.iter().enumerate() {
            let k = model.sector_matrix(sector);
            let dim = model.sector_dim(n);
            let (values, vectors) = eigh_symmetric(&k, dim);
            diag.push(SectorEig {
                values,
                vectors,
                dim,
            });
        }
        // one energy reference for all sectors
        let emin = diag
            .iter()
            .flat_map(|d| d.values.iter())
            .cloned()
            .fold(f64::INFINITY, f64::min);
        let mut raw = Vec::new();
        let mut z = 0.0;
        for d in &diag {
            let w: Vec<f64> = d
                .values
                .iter()
                .map(|e| (-beta * (e - emin)).exp())
                .collect();
            z += w.iter().sum::<f64>();
            raw.push(w);
        }
        let weights = raw
            .iter()
            .map(|w| w.iter().map(|x| x / z).collect::<Vec<_>>())
            .collect();
        ThermalState {
            sectors,
            diag,
            weights,
        }
    }

    /// `< A > = Tr[rho A]` for the sector matrix `a` of the sector
    /// `particles`.
    pub fn expectation(&self, particles: usize, a: &[f64]) -> f64 {
        let rho = self.density_operator(particles);
        trace_product(&rho, a, self.diag[particles].dim)
    }

    /// The density operator `rho_{q p} = < q | e^{-beta K} | p > / Z` of
    /// the sector `particles` (row major): `V w V^t`, `w` the weights.
    pub fn density_operator(&self, particles: usize) -> Vec<f64> {
        let d = &self.diag[particles];
        let w = &self.weights[particles];
        let dim = d.dim;
        let mut rho = vec![0.0; dim * dim];
        for q in 0..dim {
            for p in 0..dim {
                let mut x = 0.0;
                for (m, &wm) in w.iter().enumerate() {
                    x += d.vectors[q * dim + m] * wm * d.vectors[p * dim + m];
                }
                rho[q * dim + p] = x;
            }
        }
        rho
    }

    /// The density `< n_{i sigma} >`.
    pub fn density(&self, model: &HubbardModel, i: usize, sigma: usize) -> f64 {
        (0..=2 * model.n_sites)
            .map(|n| {
                let sector = &self.sectors[n];
                self.expectation(n, &model.number_matrix(sector, i, sigma))
            })
            .sum()
    }

    /// The double occupancy `< n_{i up} n_{i down} >`.
    pub fn double_occupancy(&self, model: &HubbardModel, i: usize) -> f64 {
        (0..=2 * model.n_sites)
            .map(|n| {
                let sector = &self.sectors[n];
                self.expectation(n, &model.double_matrix(sector, i))
            })
            .sum()
    }

    /// The matrix `c^a_{m n} = < m | c_a | n >` between the eigenstates
    /// of the sectors `particles` and `particles + 1`.
    fn link(&self, model: &impl SectorModel, particles: usize, a: usize) -> Vec<f64> {
        annihilation(model, &self.diag, particles, a)
    }

    /// The density matrix `rho_{a b} = < c^dag_b c_a >` (row major).
    pub fn density_matrix(&self, model: &impl SectorModel) -> Vec<f64> {
        let n = model.n_spin_orbitals();
        let mut rho = vec![0.0; n * n];
        for particles in 0..n {
            // the matrices < m | c_a | n > of every spin-orbital, built once
            let links: Vec<Vec<f64>> = (0..n).map(|a| self.link(model, particles, a)).collect();
            let (nm, nn) = (self.diag[particles].dim, self.diag[particles + 1].dim);
            for (a, ca) in links.iter().enumerate() {
                for (b, cb) in links.iter().enumerate() {
                    let mut x = 0.0;
                    for q in 0..nn {
                        for m in 0..nm {
                            // < n | c^dag_b c_a | n >: the weight of the upper state
                            x += self.weights[particles + 1][q] * ca[m * nn + q] * cb[m * nn + q];
                        }
                    }
                    rho[a * n + b] += x;
                }
            }
        }
        rho
    }

    /// The Matsubara Green's function `G_{a b}(tau)` for
    /// `0 <= tau <= beta`.
    pub fn green(&self, model: &impl SectorModel, a: usize, b: usize, tau: f64) -> f64 {
        self.green_values(model, a, b, &[tau])[0]
    }

    /// The Matsubara Green's function `G_{a b}(tau)` at the points `taus`
    /// in `0 <= tau <= beta`: the matrices of the annihilation operators
    /// are built once for all the points.
    pub fn green_values(
        &self,
        model: &impl SectorModel,
        a: usize,
        b: usize,
        taus: &[f64],
    ) -> Vec<f64> {
        let n = model.n_spin_orbitals();
        let mut out = vec![0.0; taus.len()];
        for particles in 0..n {
            let (ca, cb) = (
                self.link(model, particles, a),
                self.link(model, particles, b),
            );
            let (e0, e1) = (
                &self.diag[particles].values,
                &self.diag[particles + 1].values,
            );
            let nn = e1.len();
            for m in 0..e0.len() {
                for q in 0..nn {
                    let amp = self.weights[particles][m] * ca[m * nn + q] * cb[m * nn + q];
                    if amp == 0.0 {
                        continue;
                    }
                    let d = e0[m] - e1[q];
                    for (i, &tau) in taus.iter().enumerate() {
                        out[i] -= amp * (d * tau).exp();
                    }
                }
            }
        }
        out
    }
}

/// The exact evolution of the thermal state of `K_0` under the constant
/// `K_1` after a quench at `t = 0`: `rho(t) = e^{-i K_1 t} rho_0 e^{i K_1 t}`
/// sector by sector.
#[derive(Clone, Debug)]
pub struct RealTimeEvolution {
    /// The sectors.
    sectors: Vec<Sector>,

    /// The eigen-decomposition of `K_1` per sector.
    diag: Vec<SectorEig>,

    /// The initial state in the eigenbasis of `K_1`: `M_{k l} = sum_m w_m c_{m k} c_{m l}`.
    initial: Vec<Vec<f64>>,
}

impl RealTimeEvolution {
    /// The evolution of the thermal state of `model0` at `beta` under
    /// `model1`; both models must share the spin-orbitals.
    pub fn new(
        model0: &impl SectorModel,
        model1: &impl SectorModel,
        beta: f64,
    ) -> RealTimeEvolution {
        assert_eq!(
            model0.n_spin_orbitals(),
            model1.n_spin_orbitals(),
            "RealTimeEvolution: the same spin-orbitals"
        );
        let state0 = ThermalState::new(model0, beta);
        let sectors = model1.sectors();
        let mut diag = Vec::new();
        let mut initial = Vec::new();
        for (n, sector) in sectors.iter().enumerate() {
            let k = model1.sector_matrix(sector);
            let dim = model1.sector_dim(n);
            let (values, vectors) = eigh_symmetric(&k, dim);
            // the eigenvectors of K_0 in the eigenbasis of K_1
            let d0 = &state0.diag[n];
            assert_eq!(
                d0.dim, dim,
                "RealTimeEvolution: the models must share the sector dimensions"
            );
            let mut m = vec![0.0; dim * dim];
            for s in 0..d0.dim {
                let mut c = vec![0.0; dim];
                for k in 0..dim {
                    for p in 0..dim {
                        c[k] += vectors[p * dim + k] * d0.vectors[p * d0.dim + s];
                    }
                }
                for k in 0..dim {
                    for l in 0..dim {
                        m[k * dim + l] += state0.weights[n][s] * c[k] * c[l];
                    }
                }
            }
            diag.push(SectorEig {
                values,
                vectors,
                dim,
            });
            initial.push(m);
        }
        RealTimeEvolution {
            sectors,
            diag,
            initial,
        }
    }

    /// `< A(t) > = Tr[rho(t) A]` for the sector matrix `a` of the sector
    /// `particles`.
    pub fn expectation(&self, particles: usize, a: &[f64], t: f64) -> f64 {
        let rho = self.density_operator(particles, t);
        trace_product(&rho, a, self.diag[particles].dim)
    }

    /// The density operator `rho(t)_{q p} = < q | e^{-i K_1 t} rho_0 e^{i K_1 t} | p >`
    /// of the sector `particles` (row major): `V f(t) V^t` in the
    /// eigenbasis of `K_1`, with `f_{k l}(t) = M_{k l} cos[(E_k - E_l) t]`.
    pub fn density_operator(&self, particles: usize, t: f64) -> Vec<f64> {
        let d = &self.diag[particles];
        let m = &self.initial[particles];
        let dim = d.dim;
        let mut f = vec![0.0; dim * dim];
        for k in 0..dim {
            for l in 0..dim {
                f[k * dim + l] = m[k * dim + l] * ((d.values[k] - d.values[l]) * t).cos();
            }
        }
        // w = V f, rho = w V^t
        let mut w = vec![0.0; dim * dim];
        for p in 0..dim {
            for l in 0..dim {
                let mut x = 0.0;
                for k in 0..dim {
                    x += d.vectors[p * dim + k] * f[k * dim + l];
                }
                w[p * dim + l] = x;
            }
        }
        let mut rho = vec![0.0; dim * dim];
        for p in 0..dim {
            for q in 0..dim {
                let mut x = 0.0;
                for l in 0..dim {
                    x += w[p * dim + l] * d.vectors[q * dim + l];
                }
                rho[p * dim + q] = x;
            }
        }
        rho
    }

    /// The density `< n_{i sigma} >(t)`.
    pub fn density(&self, model: &HubbardModel, i: usize, sigma: usize, t: f64) -> f64 {
        (0..=2 * model.n_sites)
            .map(|n| {
                let sector = &self.sectors[n];
                self.expectation(n, &model.number_matrix(sector, i, sigma), t)
            })
            .sum()
    }

    /// The double occupancy `< n_{i up} n_{i down} >(t)`.
    pub fn double_occupancy(&self, model: &HubbardModel, i: usize, t: f64) -> f64 {
        (0..=2 * model.n_sites)
            .map(|n| {
                let sector = &self.sectors[n];
                self.expectation(n, &model.double_matrix(sector, i), t)
            })
            .sum()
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

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::{Contour, ContourGreen, Sign};

    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::observables::density_matrix;

    use crate::greens::SPIN;

    /// A dimer `eps = (0.2, -0.1)`, `t = 1.3`, `U`, `mu = 0.4`.
    fn dimer(u: f64) -> HubbardModel {
        HubbardModel::new(2, vec![0.2, -0.1], vec![(0, 1, 1.3)], vec![u; 2], 0.4)
    }

    /// At `U = 0` the reference is the free propagator of the library:
    /// the Matsubara component on the grid and the density matrix agree
    /// with `from_ham`.
    #[test]
    fn free_cluster_matches_from_ham() {
        let model = dimer(0.0);
        let beta = 5.0;
        let state = ThermalState::new(&model, beta);
        let contour = Contour::new(1, 20, 4, 4, 0.1, beta);
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let mut h0 = DenseMat::zeros(4);
        for i in 0..2 {
            h0.set(2 * i, 2 * i, Complex::new(model.eps[i], 0.0));
            h0.set(2 * i + 1, 2 * i + 1, Complex::new(model.eps[i], 0.0));
            for s in 0..SPIN {
                h0.set(s, 2 + s, Complex::new(1.3, 0.0));
                h0.set(2 + s, s, Complex::new(1.3, 0.0));
            }
        }
        from_ham(&mut g, model.mu, &h0, beta, 0.1);
        let mut worst = 0.0f64;
        for m in 0..=20 {
            let tau = m as f64 * beta / 20.0;
            for a in 0..4 {
                for b in 0..4 {
                    let x = state.green(&model, a, b, tau);
                    let y = g.mat.block(m)[a * 4 + b].re;
                    worst = worst.max((x - y).abs());
                }
            }
        }
        assert!(worst < 1e-12, "G^M vs from_ham: {worst:.3e}");
        let rho = state.density_matrix(&model);
        let reference = density_matrix(&g, MATSUBARA);
        let mut worst = 0.0f64;
        for a in 0..4 {
            for b in 0..4 {
                worst = worst.max((rho[a * 4 + b] - reference.get(a, b).re).abs());
            }
        }
        assert!(worst < 1e-12, "rho vs from_ham: {worst:.3e}");
        assert!((state.density(&model, 0, 0) - reference.get(0, 0).re).abs() < 1e-12);
    }

    /// The isolated atom: `Z = 1 + 2 e^{beta mu} + e^{beta (2 mu - U)}`,
    /// `n_up = n_down = (e^{beta mu} + e^{beta (2 mu - U)}) / Z`,
    /// `d = e^{beta (2 mu - U)} / Z`, and `G(0) = -(1 - n_up)`.
    #[test]
    fn hubbard_atom_analytic() {
        let (u, mu, beta) = (1.7, 0.6, 4.0);
        let model = HubbardModel::new(1, vec![0.0], vec![], vec![u], mu);
        let state = ThermalState::new(&model, beta);
        let z = 1.0 + 2.0 * (beta * mu).exp() + (beta * (2.0 * mu - u)).exp();
        let n = ((beta * mu).exp() + (beta * (2.0 * mu - u)).exp()) / z;
        let d = (beta * (2.0 * mu - u)).exp() / z;
        assert!((state.density(&model, 0, 0) - n).abs() < 1e-14);
        assert!((state.density(&model, 0, 1) - n).abs() < 1e-14);
        assert!((state.double_occupancy(&model, 0) - d).abs() < 1e-14);
        assert!((state.green(&model, 0, 0, 0.0) + (1.0 - n)).abs() < 1e-14);
        assert!((state.green(&model, 0, 0, beta) + n).abs() < 1e-14);
        // rho = -G(beta)
        let rho = state.density_matrix(&model);
        assert!((rho[0] + state.green(&model, 0, 0, beta)).abs() < 1e-14);
    }

    /// Without a quench the observables stay at their thermal values, and
    /// the particle number is conserved under any quench.
    #[test]
    fn evolution_conserves_the_thermal_state_and_the_particle_number() {
        let model0 = dimer(0.0);
        let state = ThermalState::new(&model0, 4.0);
        let still = RealTimeEvolution::new(&model0, &model0, 4.0);
        for t in [0.0, 0.37, 1.1, 2.9] {
            assert!((still.density(&model0, 1, 0, t) - state.density(&model0, 1, 0)).abs() < 1e-13);
            assert!(
                (still.double_occupancy(&model0, 0, t) - state.double_occupancy(&model0, 0)).abs()
                    < 1e-13
            );
        }
        let model1 = dimer(2.0);
        let quench = RealTimeEvolution::new(&model0, &model1, 4.0);
        let n0: f64 = (0..2)
            .map(|i| (0..2).map(|s| state.density(&model0, i, s)).sum::<f64>())
            .sum();
        for t in [0.0, 0.21, 0.8, 1.9, 3.3] {
            let nt: f64 = (0..2)
                .map(|i| {
                    (0..2)
                        .map(|s| quench.density(&model1, i, s, t))
                        .sum::<f64>()
                })
                .sum();
            assert!((nt - n0).abs() < 1e-13, "N(t) = {nt}, N(0) = {n0}");
        }
        assert!((quench.density(&model1, 0, 0, 0.0) - state.density(&model0, 0, 0)).abs() < 1e-14);
    }
}
