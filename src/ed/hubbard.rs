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
//! quench to a constant Hamiltonian (the densities, the density matrices
//! and the retarded Green's function of the evolved state); the
//! density-density bonds `V_ij n_i n_j` of a cluster with `V` bonds are
//! added by [`HubbardModel::with_v`].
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

use kadanoffbaym::complex::Complex;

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

    /// The density-density bonds `(i, j, V_ij)` between distinct sites.
    v: Vec<(usize, usize, f64)>,

    /// The Zeeman fields `h_i`: spin up takes `- h_i`, spin down `+ h_i`;
    /// zero unless `with_zeeman` sets them.
    zeeman: Vec<f64>,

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
            v: Vec::new(),
            zeeman: vec![0.0; n_sites],
            mu,
        }
    }

    /// The model with the density-density bonds `sum_{(i, j)} V_ij n_i n_j`,
    /// `n_i = n_{i up} + n_{i down}`, between distinct sites (the `v`
    /// bonds of `model::Cluster`, `docs/theory/vertex.md`).
    pub fn with_v(mut self, v: Vec<(usize, usize, f64)>) -> HubbardModel {
        for &(i, j, _) in &v {
            assert!(
                i < self.n_sites && j < self.n_sites && i != j,
                "HubbardModel: a V bond between distinct sites"
            );
        }
        self.v = v;
        self
    }

    /// The model with the Zeeman field `sum_i h_i (n_{i down} - n_{i up})`:
    /// spin up takes `- h_i` and spin down `+ h_i` (the `zeeman` field of
    /// `model::Cluster`, `docs/theory/hf.md`, section 1).
    ///
    /// # Panics
    ///
    /// Panics unless the list has one entry per site.
    pub fn with_zeeman(mut self, zeeman: Vec<f64>) -> HubbardModel {
        assert_eq!(
            zeeman.len(),
            self.n_sites,
            "HubbardModel::with_zeeman: one h_i per site"
        );
        self.zeeman = zeeman;
        self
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
                e += self.eps[i] * ((n_up + n_dn) as f64)
                    + self.u[i] * (n_up * n_dn) as f64
                    + self.zeeman[i] * ((n_dn as f64) - (n_up as f64));
            }
            for &(i, j, v) in &self.v {
                let (n_i, n_j) = (site_occupation(s, i), site_occupation(s, j));
                e += v * n_i * n_j;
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

    /// The density matrices `rho_{a b} (t) = < c^dag_b c_a >(t)` of the
    /// times `ts` (row major, Hermitian): the evolved density operator
    /// `rho (t)_{q q'} = M_{q q'} e^{ - i (E_q - E_q') t }` of every sector
    /// in the eigenbasis of `K_1`, with the full phase (the real part
    /// alone, which [`Self::density_operator`] keeps for the real
    /// symmetric observables, would lose the imaginary part of the
    /// off-diagonal elements); the matrices `< q | c_a | m >` are built
    /// once for all the times.
    pub fn density_matrix_values(&self, model: &impl SectorModel, ts: &[f64]) -> Vec<Vec<Complex>> {
        let n = model.n_spin_orbitals();
        let mut out = vec![vec![Complex::ZERO; n * n]; ts.len()];
        for particles in 0..n {
            let links: Vec<Vec<f64>> = (0..n)
                .map(|a| annihilation(model, &self.diag, particles, a))
                .collect();
            let (nm, nn) = (self.diag[particles].dim, self.diag[particles + 1].dim);
            let (upper, energies) = (
                &self.initial[particles + 1],
                &self.diag[particles + 1].values,
            );
            for (i, &t) in ts.iter().enumerate() {
                for (a, ca) in links.iter().enumerate() {
                    for (b, cb) in links.iter().enumerate() {
                        // < m | c^dag_b c_a | m > = sum_{q q'} < m | c^dag_b | q > rho_{q q'} (t) < q' | c_a | m >
                        let mut x = Complex::ZERO;
                        for q in 0..nn {
                            for q2 in 0..nn {
                                let amp = upper[q * nn + q2];
                                if amp == 0.0 {
                                    continue;
                                }
                                let theta = (energies[q] - energies[q2]) * t;
                                let phase = Complex::new(theta.cos(), -theta.sin());
                                for m in 0..nm {
                                    x += Complex::new(amp * ca[m * nn + q] * cb[m * nn + q2], 0.0)
                                        * phase;
                                }
                            }
                        }
                        out[i][a * n + b] += x;
                    }
                }
            }
        }
        out
    }

    /// The density matrix `rho_{a b} (t) = < c^dag_b c_a >(t)` (row
    /// major, Hermitian) at the time `t`.
    pub fn density_matrix(&self, model: &impl SectorModel, t: f64) -> Vec<Complex> {
        let mut values = self.density_matrix_values(model, &[t]);
        values.pop().expect("one time")
    }

    /// The retarded Green's function after the quench at the points `t'_m`
    /// of one `t`,
    ///
    /// ```text
    /// G^R (t, t') = - i theta (t - t') < { c_a (t), c^dag_b (t') } >,
    /// ```
    ///
    /// the thermal state of `K_0` evolved under `K_1` (`K_0 = K_1` is
    /// the stationary case): the Lehmann form with the initial state
    /// `M_{k k'}` in the eigenbasis of `K_1` (the overlaps of the two
    /// eigenbases), the matrices `< q | c_a | m >` being built once for
    /// all the points; `G^R (t, t) = - i delta_ab` and `G^R = 0` for
    /// `t' > t`.
    pub fn green_retarded_values(
        &self,
        model: &impl SectorModel,
        a: usize,
        b: usize,
        t: f64,
        tps: &[f64],
    ) -> Vec<Complex> {
        let minus_i = Complex::new(0.0, -1.0);
        let mut out = vec![Complex::ZERO; tps.len()];
        for (i, &tp) in tps.iter().enumerate() {
            if tp == t {
                out[i] = minus_i.scale((a == b) as i32 as f64);
            }
        }
        let n = model.n_spin_orbitals();
        for particles in 0..n {
            let (ca, cb) = (
                annihilation(model, &self.diag, particles, a),
                annihilation(model, &self.diag, particles, b),
            );
            let (lower, upper) = (&self.diag[particles], &self.diag[particles + 1]);
            let (m_lower, m_upper) = (&self.initial[particles], &self.initial[particles + 1]);
            let (nm, nn) = (lower.dim, upper.dim);
            for (i, &tp) in tps.iter().enumerate() {
                if tp >= t {
                    continue;
                }
                let tau = t - tp;
                // < m' | c_a (t) c^dag_b (t') | m > = sum_q < m' | c_a | q > e^{ - i E_q tau } < q | c^dag_b | m >
                let mut greater = Complex::ZERO;
                for m in 0..nm {
                    for m2 in 0..nm {
                        let weight = m_lower[m * nm + m2];
                        if weight == 0.0 {
                            continue;
                        }
                        let theta = lower.values[m2] * t - lower.values[m] * tp;
                        let phase = Complex::new(theta.cos(), theta.sin());
                        let mut inner = Complex::ZERO;
                        for q in 0..nn {
                            let amp = ca[m2 * nn + q] * cb[m * nn + q];
                            if amp == 0.0 {
                                continue;
                            }
                            inner += Complex::new(
                                (upper.values[q] * tau).cos(),
                                -(upper.values[q] * tau).sin(),
                            )
                            .scale(amp);
                        }
                        greater += (phase * inner).scale(weight);
                    }
                }
                // < q' | c^dag_b (t') c_a (t) | q > = sum_m < q' | c^dag_b | m > e^{ i E_m tau } < m | c_a | q >
                let mut smaller = Complex::ZERO;
                for q in 0..nn {
                    for q2 in 0..nn {
                        let weight = m_upper[q * nn + q2];
                        if weight == 0.0 {
                            continue;
                        }
                        let theta = upper.values[q2] * tp - upper.values[q] * t;
                        let phase = Complex::new(theta.cos(), theta.sin());
                        let mut inner = Complex::ZERO;
                        for m in 0..nm {
                            let amp = cb[m * nn + q2] * ca[m * nn + q];
                            if amp == 0.0 {
                                continue;
                            }
                            inner += Complex::new(
                                (lower.values[m] * tau).cos(),
                                (lower.values[m] * tau).sin(),
                            )
                            .scale(amp);
                        }
                        smaller += (phase * inner).scale(weight);
                    }
                }
                out[i] += minus_i * (greater + smaller);
            }
        }
        out
    }

    /// The retarded Green's function after the quench,
    /// `G^R (t, t') = - i theta (t - t') < { c_a (t), c^dag_b (t') } >`
    /// ([`Self::green_retarded_values`]).
    pub fn green_retarded(
        &self,
        model: &impl SectorModel,
        a: usize,
        b: usize,
        t: f64,
        tp: f64,
    ) -> Complex {
        let mut values = self.green_retarded_values(model, a, b, t, &[tp]);
        values.pop().expect("one time")
    }

    /// The Lehmann poles and weights of the diagonal retarded Green's
    /// function of the spin-orbital `a` in the stationary case
    /// (`K_0 = K_1`): the energies `E_q - E_m` between the sectors
    /// `particles` and `particles + 1` and the weights
    /// `(w_m + w_q) | < q | c_a | m > |^2` (the zero weights are left
    /// out), in the order of the sectors and of the eigenstates.
    pub fn poles(&self, model: &impl SectorModel, a: usize) -> Vec<(f64, f64)> {
        let n = model.n_spin_orbitals();
        let mut out = Vec::new();
        for particles in 0..n {
            let ca = annihilation(model, &self.diag, particles, a);
            let (lower, upper) = (&self.diag[particles], &self.diag[particles + 1]);
            let (m_lower, m_upper) = (&self.initial[particles], &self.initial[particles + 1]);
            for m in 0..lower.dim {
                for q in 0..upper.dim {
                    // the stationary case: the diagonal of the initial state is the thermal weight
                    let weight = (m_lower[m * lower.dim + m] + m_upper[q * upper.dim + q])
                        * ca[m * upper.dim + q].powi(2);
                    if weight > 1e-14 {
                        out.push((upper.values[q] - lower.values[m], weight));
                    }
                }
            }
        }
        out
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

/// The occupation `n_{i up} + n_{i down}` of the site `i` in the pattern
/// `s`.
fn site_occupation(s: u32, i: usize) -> f64 {
    (occupied(s, 2 * i) + occupied(s, 2 * i + 1)) as f64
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

    /// The Zeeman field of the atom moves the one-particle levels to
    /// `eps - h` (spin up) and `eps + h` (spin down) and polarizes the
    /// thermal state as `n_up - n_down = tanh(beta h / 2)` at
    /// `eps = mu = U = 0` (the empty and the doubly occupied states carry
    /// no field energy).
    #[test]
    fn zeeman_field_splits_the_atom_levels() {
        let atom =
            |h: f64| HubbardModel::new(1, vec![0.0], vec![], vec![0.0], 0.0).with_zeeman(vec![h]);
        let sector = Sector::new(2, 1);
        let k = atom(0.3).sector_matrix(&sector);
        assert_eq!((k[0], k[3]), (-0.3, 0.3));
        let state = ThermalState::new(&atom(0.3), 5.0);
        let magnetization = state.density(&atom(0.3), 0, 0) - state.density(&atom(0.3), 0, 1);
        assert!((magnetization - (2.5 * 0.3f64).tanh()).abs() < 1e-12);
        let state = ThermalState::new(&atom(0.0), 5.0);
        assert!((state.density(&atom(0.0), 0, 0) - 0.5).abs() < 1e-15);
        assert_eq!(
            state.density(&atom(0.0), 0, 0),
            state.density(&atom(0.0), 0, 1)
        );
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

    /// The real-time density matrix: without a quench it stays at the
    /// thermal one, its diagonal carries the densities and its trace the
    /// conserved particle number.
    #[test]
    fn evolution_density_matrix_stationary_and_conserved() {
        let model0 = dimer(0.0);
        let state = ThermalState::new(&model0, 4.0);
        let thermal = state.density_matrix(&model0);
        let still = RealTimeEvolution::new(&model0, &model0, 4.0);
        let model1 = dimer(2.0);
        let quench = RealTimeEvolution::new(&model0, &model1, 4.0);
        let n0: f64 = (0..4).map(|a| thermal[4 * a + a]).sum();
        for t in [0.0, 0.37, 1.1, 2.9] {
            let rho = still.density_matrix(&model0, t);
            for a in 0..4 {
                for b in 0..4 {
                    assert!((rho[4 * a + b] - Complex::new(thermal[4 * a + b], 0.0)).abs() < 1e-13);
                }
            }
            let rho = quench.density_matrix(&model1, t);
            let particles: f64 = (0..4).map(|a| rho[4 * a + a].re).sum();
            assert!(
                (particles - n0).abs() < 1e-13,
                "N(t) = {particles}, N(0) = {n0}"
            );
            // Hermitian: the diagonal is real, the off-diagonal elements are conjugates
            for a in 0..4 {
                assert!(rho[4 * a + a].im.abs() < 1e-13);
                for b in 0..4 {
                    assert!((rho[4 * a + b] - rho[4 * b + a].conj()).abs() < 1e-13);
                }
            }
            for i in 0..2 {
                for s in 0..2 {
                    let a = 2 * i + s;
                    assert!((rho[4 * a + a].re - quench.density(&model1, i, s, t)).abs() < 1e-13);
                }
            }
        }
    }

    /// The density matrix of a free quench of the dimer (`U = 0`, the
    /// hopping `t -> t'`): every spin-orbital pair evolves with the
    /// one-particle evolution operator, `rho (t) = u (t) rho_0 u (t)^dag`
    /// with `u (t) = e^{ - i (h' - mu) t }`; the off-diagonal elements
    /// are complex and their phases are checked against the one-particle
    /// formula at several times.
    #[test]
    fn free_quench_density_matrix_matches_the_one_particle_evolution() {
        let (t0, t1, mu, beta) = (-0.8, -0.5, 0.3, 4.0);
        let model0 = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, t0)], vec![0.0; 2], mu);
        let model1 = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, t1)], vec![0.0; 2], mu);
        let evolution = RealTimeEvolution::new(&model0, &model1, beta);
        // the one-particle evolution of h' - mu in the basis (symmetric, antisymmetric)
        let f = |eps: f64| 1.0 / (1.0 + (beta * eps).exp());
        for time in [0.0, 0.21, 0.8, 1.9, 3.3] {
            let rho = evolution.density_matrix(&model1, time);
            // the one-particle blocks per spin: u (t) = V diag (e^{ - i (t' - mu) t }, e^{ + i (t' + mu)... }) V^T
            let (es, ea) = (
                Complex::new(((t1 - mu) * time).cos(), -((t1 - mu) * time).sin()),
                Complex::new(((-t1 - mu) * time).cos(), -((-t1 - mu) * time).sin()),
            );
            // u in the site basis: [[(es + ea)/2, (es - ea)/2], [(es - ea)/2, (es + ea)/2]]
            let u = [
                [0.5 * (es + ea), 0.5 * (es - ea)],
                [0.5 * (es - ea), 0.5 * (es + ea)],
            ];
            for s in 0..2 {
                // the thermal block per spin: f(h - mu)
                let f0s = f(t0 - mu);
                let f0a = f(-t0 - mu);
                let r0 = [
                    [0.5 * (f0s + f0a), 0.5 * (f0s - f0a)],
                    [0.5 * (f0s - f0a), 0.5 * (f0s + f0a)],
                ];
                for a in 0..2 {
                    for b in 0..2 {
                        // (u r0 u^dag)_{a b} = sum_{c d} u_{a c} r0_{c d} conj (u_{b d})
                        let mut x = Complex::ZERO;
                        for c in 0..2 {
                            for d in 0..2 {
                                x += u[a][c] * r0[c][d] * u[b][d].conj();
                            }
                        }
                        let got = rho[4 * (2 * a + s) + 2 * b + s];
                        assert!((got - x).abs() < 1e-13, "t {time}: {got} against {x}");
                    }
                }
            }
        }
    }

    /// The retarded Green's function of the isolated atom after a quench
    /// of `U`: the state is a mixture of the four states of `K_0`,
    ///
    /// ```text
    /// G^R (t, 0) = - i theta (t) [ (w_0 + w_up) e^{ - i (eps - mu) t } + (w_down + w_updown) e^{ - i (eps - mu + U_1) t } ],
    /// ```
    ///
    /// with the thermal weights `w` of `K_0`; the stationary case is the
    /// closed form of the isolated Hubbard atom.
    #[test]
    fn retarded_green_of_the_atom_after_a_quench() {
        let (eps, mu, u0, u1, beta) = (-0.3, 0.2, 1.4, 0.7, 5.0);
        let model0 = HubbardModel::new(1, vec![eps], vec![], vec![u0], mu);
        let model1 = HubbardModel::new(1, vec![eps], vec![], vec![u1], mu);
        let evolution = RealTimeEvolution::new(&model0, &model1, beta);
        let z = 1.0 + 2.0 * (-beta * (eps - mu)).exp() + (-beta * (2.0 * (eps - mu) + u0)).exp();
        let (w0, w1) = (1.0 / z, (-beta * (eps - mu)).exp() / z);
        let w2 = (-beta * (2.0 * (eps - mu) + u0)).exp() / z;
        for t in [0.0, 0.21, 0.8, 1.9, 3.3] {
            let phase = |energy: f64| Complex::new((energy * t).cos(), -(energy * t).sin());
            let exact = -Complex::new(0.0, 1.0)
                * (phase(eps - mu).scale(w0 + w1) + phase(eps - mu + u1).scale(w1 + w2));
            let got = evolution.green_retarded(&model1, 0, 0, t, 0.0);
            assert!((got - exact).abs() < 1e-13, "t {t}: {got} against {exact}");
        }
        // the equal-time anticommutator, and the vanishing beyond the diagonal
        let equal = evolution.green_retarded(&model1, 0, 0, 1.1, 1.1);
        assert!((equal + Complex::new(0.0, 1.0)).abs() < 1e-14);
        let beyond = evolution.green_retarded(&model1, 0, 0, 1.1, 1.2);
        assert!((beyond - Complex::ZERO).abs() == 0.0);
    }

    /// The retarded Green's function of a free quench of the dimer
    /// (`U = 0`, the hopping `t -> t'`): every spin-orbital pair follows
    /// the one-particle evolution operator,
    ///
    /// ```text
    /// G^R (t, t') = - i theta (t - t') [ e^{ - i (h' - mu) (t - t') } ]_ab,
    /// ```
    ///
    /// checked on both triangles at several pairs of times.
    #[test]
    fn free_quench_retarded_green_matches_the_one_particle_evolution() {
        let (t0, t1, mu, beta) = (-0.8, -0.5, 0.3, 4.0);
        let model0 = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, t0)], vec![0.0; 2], mu);
        let model1 = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, t1)], vec![0.0; 2], mu);
        let evolution = RealTimeEvolution::new(&model0, &model1, beta);
        let tps = [3.1, 1.9, 1.1, 0.8, 0.21, 0.0];
        for t in [0.21, 0.8, 1.9, 3.3] {
            for a in 0..4 {
                for b in 0..4 {
                    let got = evolution.green_retarded_values(&model1, a, b, t, &tps);
                    for (i, &tp) in tps.iter().enumerate() {
                        let expected = if tp > t {
                            Complex::ZERO
                        } else {
                            let tau = t - tp;
                            let (site_a, site_b) = (a / 2, b / 2);
                            let same_spin = a % 2 == b % 2;
                            if !same_spin {
                                Complex::ZERO
                            } else {
                                // e^{ - i (h' - mu) tau } in the basis (symmetric, antisymmetric)
                                let (es, ea) = (
                                    Complex::new(((t1 - mu) * tau).cos(), -((t1 - mu) * tau).sin()),
                                    Complex::new(
                                        ((-t1 - mu) * tau).cos(),
                                        -((-t1 - mu) * tau).sin(),
                                    ),
                                );
                                let u = [
                                    [0.5 * (es + ea), 0.5 * (es - ea)],
                                    [0.5 * (es - ea), 0.5 * (es + ea)],
                                ];
                                -Complex::new(0.0, 1.0) * u[site_a][site_b]
                            }
                        };
                        assert!(
                            (got[i] - expected).abs() < 1e-13,
                            "t {t}, t' {tp}, a {a}, b {b}: {} against {expected}",
                            got[i]
                        );
                    }
                }
            }
        }
    }

    /// The Lehmann poles of the stationary isolated Hubbard atom: the two
    /// poles `eps - mu` and `eps - mu + U` with the weights
    /// `1 - n_-sigma` and `n_-sigma`, and their sum `1`.
    #[test]
    fn poles_of_the_isolated_atom() {
        let (eps, mu, u, beta) = (-0.3, 0.2, 1.4, 5.0);
        let model = HubbardModel::new(1, vec![eps], vec![], vec![u], mu);
        let state = ThermalState::new(&model, beta);
        let n = state.density(&model, 0, 1);
        let mut poles = RealTimeEvolution::new(&model, &model, beta).poles(&model, 0);
        poles.sort_by(|x, y| x.0.partial_cmp(&y.0).expect("ordered"));
        assert_eq!(poles.len(), 2);
        assert!((poles[0].0 - (eps - mu)).abs() < 1e-12);
        assert!((poles[0].1 - (1.0 - n)).abs() < 1e-12);
        assert!((poles[1].0 - (eps - mu + u)).abs() < 1e-12);
        assert!((poles[1].1 - n).abs() < 1e-12);
    }

    /// Two sites without a hopping, the on-site `U` and the bond
    /// `V n_1 n_2`: the sixteen occupation patterns carry the energies
    /// `sum_i eps_i n_i + U sum_i n_{i up} n_{i down} + V n_1 n_2 - mu N`,
    /// and the densities and the double occupancies of the thermal state
    /// follow from their Boltzmann weights. The free solution holds for
    /// `U = V = 0` alone: at `U = 0` with a bond the ED is not free.
    #[test]
    fn two_sites_with_a_bond_match_the_analytic_levels() {
        let (eps1, eps2, u, v, mu, beta) = (0.2, -0.3, 0.9, 1.1, 0.1, 4.0);
        let model =
            HubbardModel::new(2, vec![eps1, eps2], vec![], vec![u; 2], mu).with_v(vec![(0, 1, v)]);
        // the analytic weights of the sixteen patterns
        let mut z = 0.0;
        let mut density = [0.0f64; 4];
        let mut double = [0.0f64; 2];
        for state in 0..16u32 {
            let occ = |a: usize| ((state >> a) & 1) as f64;
            let e = eps1 * (occ(0) + occ(1))
                + eps2 * (occ(2) + occ(3))
                + u * (occ(0) * occ(1) + occ(2) * occ(3))
                + v * (occ(0) + occ(1)) * (occ(2) + occ(3))
                - mu * state.count_ones() as f64;
            let w = (-beta * e).exp();
            z += w;
            for (a, value) in density.iter_mut().enumerate() {
                *value += w * occ(a);
            }
            double[0] += w * occ(0) * occ(1);
            double[1] += w * occ(2) * occ(3);
        }
        let state = ThermalState::new(&model, beta);
        for i in 0..2 {
            for s in 0..2 {
                let exact = density[2 * i + s] / z;
                assert!((state.density(&model, i, s) - exact).abs() < 1e-13);
            }
            assert!((state.double_occupancy(&model, i) - double[i] / z).abs() < 1e-13);
        }
        // at U = 0 the bond still correlates: not the free solution
        let bonded = HubbardModel::new(2, vec![eps1, eps2], vec![], vec![0.0; 2], mu)
            .with_v(vec![(0, 1, v)]);
        let free = 1.0 / (1.0 + (beta * (eps1 - mu)).exp());
        let n_bonded = ThermalState::new(&bonded, beta).density(&bonded, 0, 0);
        assert!((n_bonded - free).abs() > 1e-3);
        // U = V = 0: the free solution
        let free_model =
            HubbardModel::new(2, vec![eps1, eps2], vec![], vec![0.0; 2], mu).with_v(vec![]);
        let free_state = ThermalState::new(&free_model, beta);
        let rho = free_state.density_matrix(&free_model);
        for i in 0..2 {
            for s in 0..2 {
                let a = 2 * i + s;
                assert!(
                    (rho[4 * a + a] - 1.0 / (1.0 + (beta * ([eps1, eps2][i] - mu)).exp())).abs()
                        < 1e-14
                );
            }
        }
        let evolution = RealTimeEvolution::new(&free_model, &free_model, beta);
        for t in [0.0, 0.37, 1.1] {
            let got = evolution.green_retarded(&free_model, 0, 0, t, 0.0);
            let exact = -Complex::new(0.0, 1.0)
                * Complex::new(((eps1 - mu) * t).cos(), -((eps1 - mu) * t).sin());
            assert!((got - exact).abs() < 1e-14, "t {t}: {got} against {exact}");
        }
    }
}
