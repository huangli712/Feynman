//
// Project : QuYuan (曲院)
// File    : src/ed/kanamori.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the exact-diagonalization reference of the Kanamori cluster
//

//! Exact diagonalization of a cluster with the Kanamori interaction
//! (`docs/theory/kanamori.md`, section 1): `sites` with `n_orb` orbitals
//! each and both spins, constant couplings, and at most eight
//! spin-orbitals (sector sizes at most `C(8, 4) = 70`). The Hamiltonian
//! `K = h - mu N + H_int` is built in the physical form of the theory
//! document, the densities, the spin flip `S^+_m S^-_{m'}` and the pair
//! hopping `P^dag_{m m'}`, independently of the tuple list of
//! `model::BareVertex` that the approximations use; the unit tests compare
//! the two.
//!
//! *Remarks* : *Conventions*
//!
//! The spin-orbital `(m, sigma)` sits at `2 m + sigma`, `m` the
//! site-orbital, as in the dense block of a cluster; a pair of orbitals of
//! a site takes the averages of the `U'` and `J` of the two orbitals, or
//! the values of a listed pair (`with_pairs`). The thermal state and the
//! real-time evolution are those of `hubbard` through the `SectorModel`
//! trait.

use crate::ed::basis::Sector;
use crate::ed::model::SectorModel;

use crate::ed::basis::act;

/// The maximal number of spin-orbitals of the reference.
pub const MAX_SPIN_ORBITALS: usize = 8;

/// A cluster with the Kanamori interaction and constant parameters.
#[derive(Clone, Debug)]
pub struct KanamoriModel {
    /// The number of sites.
    pub n_sites: usize,

    /// Orbitals per site.
    pub n_orb: usize,

    /// The on-site energies `eps_m`, per site-orbital.
    eps: Vec<f64>,

    /// The hoppings `(m, m', t)` between distinct site-orbitals.
    hopping: Vec<(usize, usize, f64)>,

    /// The on-site `U_m`, per site-orbital.
    u: Vec<f64>,

    /// The Kanamori `U'_m`, per site-orbital.
    up: Vec<f64>,

    /// The Kanamori `J_m`, per site-orbital.
    j: Vec<f64>,

    /// The listed `U'` of pairs of orbitals of a site, `(a, b, U')` with
    /// `a < b` (`with_pairs`); the pair takes it instead of the average.
    up_pairs: Vec<(usize, usize, f64)>,

    /// The listed `J` of pairs of orbitals of a site.
    j_pairs: Vec<(usize, usize, f64)>,

    /// The Kanamori pair-hopping `J'_m`, per site-orbital; equal to `j`
    /// unless `with_pair_hopping` sets it apart.
    jp: Vec<f64>,

    /// The listed `J'` of pairs of orbitals of a site; a pair listed in
    /// `j_pairs` alone takes that `J` as its `J'`.
    jp_pairs: Vec<(usize, usize, f64)>,

    /// The Zeeman fields `h_m`, per site-orbital: spin up takes `- h_m`,
    /// spin down `+ h_m`; zero unless `with_zeeman` sets them.
    zeeman: Vec<f64>,

    /// The chemical potential `mu`.
    mu: f64,
}

impl KanamoriModel {
    /// The model of `n_sites` sites with `n_orb` orbitals each; the lists
    /// have one entry per site-orbital (per bond for the hoppings).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n_sites: usize,
        n_orb: usize,
        eps: Vec<f64>,
        hopping: Vec<(usize, usize, f64)>,
        u: Vec<f64>,
        up: Vec<f64>,
        j: Vec<f64>,
        mu: f64,
    ) -> KanamoriModel {
        assert!(n_sites >= 1, "KanamoriModel: at least one site");
        assert!(n_orb >= 1, "KanamoriModel: at least one orbital");
        let n = n_sites * n_orb;
        assert!(
            2 * n <= MAX_SPIN_ORBITALS,
            "KanamoriModel: at most {MAX_SPIN_ORBITALS} spin-orbitals"
        );
        for (name, len) in [
            ("eps", eps.len()),
            ("u", u.len()),
            ("up", up.len()),
            ("j", j.len()),
        ] {
            assert_eq!(len, n, "KanamoriModel: one {name} per site-orbital");
        }
        for &(i, j, _) in &hopping {
            assert!(
                i < n && j < n && i != j,
                "KanamoriModel: hopping between distinct site-orbitals"
            );
        }
        KanamoriModel {
            n_sites,
            n_orb,
            eps,
            hopping,
            u,
            up,
            jp: j.clone(),
            j,
            up_pairs: Vec::new(),
            j_pairs: Vec::new(),
            jp_pairs: Vec::new(),
            zeeman: vec![0.0; n],
            mu,
        }
    }

    /// The model with the Kanamori couplings of listed pairs of orbitals
    /// of a site: `up` and `j` hold `(a, b, U')` and `(a, b, J)` with
    /// `a < b` two site-orbitals of one site; a listed pair takes its
    /// values instead of the averages of the two orbitals.
    ///
    /// # Panics
    ///
    /// Panics on a pair that is not two site-orbitals `a < b` of one site.
    #[must_use]
    pub fn with_pairs(
        mut self,
        up: Vec<(usize, usize, f64)>,
        j: Vec<(usize, usize, f64)>,
    ) -> KanamoriModel {
        let n = self.n_site_orbitals();
        for &(a, b, _) in up.iter().chain(&j) {
            assert!(
                a < b && b < n && a / self.n_orb == b / self.n_orb,
                "KanamoriModel::with_pairs: two site-orbitals a < b of one site required, found {a}, {b}"
            );
        }
        self.up_pairs = up;
        self.j_pairs = j;
        self
    }

    /// The model with the pair-hopping coupling `J'` apart from the
    /// spin-flip `J` (`docs/theory/kanamori.md`, section 1): `jp` holds
    /// one entry per site-orbital and `jp_pairs` the listed pairs
    /// `(a, b, J')` with the rule of `with_pairs`; a pair listed in `j`
    /// alone takes that `J` as its `J'`.
    ///
    /// # Panics
    ///
    /// Panics unless `jp` has one entry per site-orbital, and on a pair
    /// that is not two site-orbitals `a < b` of one site.
    #[must_use]
    pub fn with_pair_hopping(
        mut self,
        jp: Vec<f64>,
        jp_pairs: Vec<(usize, usize, f64)>,
    ) -> KanamoriModel {
        let n = self.n_site_orbitals();
        assert_eq!(
            jp.len(),
            n,
            "KanamoriModel::with_pair_hopping: one J' per site-orbital"
        );
        for &(a, b, _) in &jp_pairs {
            assert!(
                a < b && b < n && a / self.n_orb == b / self.n_orb,
                "KanamoriModel::with_pair_hopping: two site-orbitals a < b of one site required, found {a}, {b}"
            );
        }
        self.jp = jp;
        self.jp_pairs = jp_pairs;
        self
    }

    /// The model with the Zeeman field `sum_m h_m (n_{m down} - n_{m up})`:
    /// spin up takes `- h_m` and spin down `+ h_m` (the `zeeman` field of
    /// `model::Cluster`, `docs/theory/hf.md`, section 1).
    ///
    /// # Panics
    ///
    /// Panics unless the list has one entry per site-orbital.
    #[must_use]
    pub fn with_zeeman(mut self, zeeman: Vec<f64>) -> KanamoriModel {
        let n = self.n_site_orbitals();
        assert_eq!(
            zeeman.len(),
            n,
            "KanamoriModel::with_zeeman: one h_m per site-orbital"
        );
        self.zeeman = zeeman;
        self
    }

    /// Number of site-orbitals.
    pub fn n_site_orbitals(&self) -> usize {
        self.n_sites * self.n_orb
    }

    /// The couplings `(U', J)` of the pair of orbitals `m < m'` of a
    /// site: the values of a listed pair, otherwise the averages of the
    /// two orbitals.
    fn pair(&self, m: usize, m2: usize) -> (f64, f64) {
        let listed = |pairs: &[(usize, usize, f64)]| {
            pairs
                .iter()
                .find(|(a, b, _)| (*a, *b) == (m, m2))
                .map(|(_, _, value)| *value)
        };
        (
            listed(&self.up_pairs).unwrap_or(0.5 * (self.up[m] + self.up[m2])),
            listed(&self.j_pairs).unwrap_or(0.5 * (self.j[m] + self.j[m2])),
        )
    }

    /// The pair-hopping `J'` of the pair of orbitals `m < m'` of a site:
    /// the listed `J'`, else the listed `J` of the pair, otherwise the
    /// average of the two orbitals.
    fn pair_jp(&self, m: usize, m2: usize) -> f64 {
        let listed = |pairs: &[(usize, usize, f64)]| {
            pairs
                .iter()
                .find(|(a, b, _)| (*a, *b) == (m, m2))
                .map(|(_, _, value)| *value)
        };
        listed(&self.jp_pairs)
            .or_else(|| listed(&self.j_pairs))
            .unwrap_or(0.5 * (self.jp[m] + self.jp[m2]))
    }

    /// The projector `prod_{a in modes} n_a` in the sector (a diagonal
    /// matrix).
    pub fn projector(&self, sector: &Sector, modes: &[usize]) -> Vec<f64> {
        let dim = sector.len();
        let mut out = vec![0.0; dim * dim];
        for p in 0..dim {
            let s = sector.states[p];
            out[p * dim + p] = modes.iter().all(|&a| (s >> a) & 1 == 1) as i32 as f64;
        }
        out
    }

    /// `h - mu N` in the sector (row major).
    pub(crate) fn one_body_matrix(&self, sector: &Sector) -> Vec<f64> {
        let dim = sector.len();
        let mut k = vec![0.0; dim * dim];
        for p in 0..dim {
            let s = sector.states[p];
            let mut e = -self.mu * s.count_ones() as f64;
            for (m, &eps) in self.eps.iter().enumerate() {
                let (n_up, n_dn) = ((s >> (2 * m)) & 1, (s >> (2 * m + 1)) & 1);
                e += eps * (n_up + n_dn) as f64 + self.zeeman[m] * ((n_dn as f64) - (n_up as f64));
            }
            k[p * dim + p] = e;
            for &(i, j, t) in &self.hopping {
                for &(src, dst) in &[(i, j), (j, i)] {
                    for sigma in 0..2 {
                        // < q | c^dag_a c_b | p >, the rightmost operator first
                        let (a, b) = (2 * dst + sigma, 2 * src + sigma);
                        if let Some((sign, s2)) = apply(s, &[(true, a), (false, b)]) {
                            k[sector.position(s2) * dim + p] += sign * t;
                        }
                    }
                }
            }
        }
        k
    }

    /// `H_int` in the sector (row major), by the physical form of the
    /// theory document: the densities on the diagonal, the spin flip
    /// `- J (S^+_m S^-_{m'} + S^-_m S^+_{m'})` and the pair hopping
    /// `J' (P^dag_{m m'} + P_{m m'})` between every pair of orbitals of a
    /// site.
    pub fn interaction_matrix(&self, sector: &Sector) -> Vec<f64> {
        let dim = sector.len();
        let mut k = vec![0.0; dim * dim];
        let n_orb = self.n_orb;
        for p in 0..dim {
            let s = sector.states[p];
            let n = |a: usize| ((s >> a) & 1) as f64;
            let mut e = 0.0;
            let mut flip: Vec<(f64, [(bool, usize); 4])> = Vec::new();
            for site in 0..self.n_sites {
                for o in 0..n_orb {
                    let m = site * n_orb + o;
                    e += self.u[m] * n(2 * m) * n(2 * m + 1);
                    for o2 in o + 1..n_orb {
                        let m2 = site * n_orb + o2;
                        let (up, j) = self.pair(m, m2);
                        let jp = self.pair_jp(m, m2);
                        e += (up - j) * (n(2 * m) * n(2 * m2) + n(2 * m + 1) * n(2 * m2 + 1));
                        e += up * (n(2 * m) * n(2 * m2 + 1) + n(2 * m + 1) * n(2 * m2));
                        // S^+_m S^-_{m'} = c^dag_{m up} c_{m down}
                        //                  c^dag_{m' down} c_{m' up}
                        flip.push((
                            -j,
                            [
                                (true, 2 * m),
                                (false, 2 * m + 1),
                                (true, 2 * m2 + 1),
                                (false, 2 * m2),
                            ],
                        ));
                        // S^-_m S^+_{m'} = c^dag_{m down} c_{m up}
                        //                  c^dag_{m' up} c_{m' down}
                        flip.push((
                            -j,
                            [
                                (true, 2 * m + 1),
                                (false, 2 * m),
                                (true, 2 * m2),
                                (false, 2 * m2 + 1),
                            ],
                        ));
                        // P^dag_{m m'} = c^dag_{m up} c^dag_{m down}
                        //                c_{m' down} c_{m' up}
                        flip.push((
                            jp,
                            [
                                (true, 2 * m),
                                (true, 2 * m + 1),
                                (false, 2 * m2 + 1),
                                (false, 2 * m2),
                            ],
                        ));
                        // P_{m m'} = c^dag_{m' up} c^dag_{m' down}
                        //            c_{m down} c_{m up}
                        flip.push((
                            jp,
                            [
                                (true, 2 * m2),
                                (true, 2 * m2 + 1),
                                (false, 2 * m + 1),
                                (false, 2 * m),
                            ],
                        ));
                    }
                }
            }
            k[p * dim + p] = e;
            for (x, ops) in &flip {
                if let Some((sign, s2)) = apply(s, ops) {
                    k[sector.position(s2) * dim + p] += x * sign;
                }
            }
        }
        k
    }
}

impl SectorModel for KanamoriModel {
    fn n_spin_orbitals(&self) -> usize {
        2 * self.n_site_orbitals()
    }

    fn sectors(&self) -> Vec<Sector> {
        let n = self.n_spin_orbitals();
        (0..=n).map(|p| Sector::new(n, p)).collect()
    }

    fn sector_matrix(&self, sector: &Sector) -> Vec<f64> {
        let one = self.one_body_matrix(sector);
        let mut k = self.interaction_matrix(sector);
        for (x, y) in k.iter_mut().zip(one) {
            *x += y;
        }
        k
    }
}

/// Applies the operators `ops` to the pattern `s`, the rightmost first
/// (`true` a creation, `false` an annihilation): the sign and the final
/// pattern, `None` when one of them vanishes.
fn apply(s: u32, ops: &[(bool, usize)]) -> Option<(f64, u32)> {
    let (mut sign, mut s) = (1.0, s);
    for &(create, a) in ops.iter().rev() {
        let (x, t) = act(s, create, a)?;
        sign *= x;
        s = t;
    }
    Some((sign, s))
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::ed::ThermalState;
    use crate::ed::hubbard::HubbardModel;
    use crate::model::{BareVertex, Cluster, Coupling, Tuple};

    use crate::ed::jacobi::eigh_symmetric;

    /// One site with two orbitals, no hopping, `mu = 0`.
    fn atom(u: f64, up: f64, j: f64) -> KanamoriModel {
        KanamoriModel::new(
            1,
            2,
            vec![0.0; 2],
            vec![],
            vec![u; 2],
            vec![up; 2],
            vec![j; 2],
            0.0,
        )
    }

    /// The Zeeman field of the atom moves the one-particle levels of every
    /// orbital to `eps - h_m` (spin up) and `eps + h_m` (spin down).
    #[test]
    fn zeeman_field_splits_the_atom_levels() {
        let sector = Sector::new(4, 1);
        let model = atom(1.0, 0.5, 0.2).with_zeeman(vec![0.3, -0.1]);
        let k = model.sector_matrix(&sector);
        assert_eq!((k[0], k[5], k[10], k[15]), (-0.3, 0.3, 0.1, -0.1));
    }

    /// `H_int` in the sector from the tuples of a bare vertex, every
    /// tuple applied as `c^dag_a c^dag_b c_d c_c` with its value and the
    /// factor `1 / 4` of `H_int = 1 / 4 sum v c^dag c^dag c c`.
    fn tuple_matrix(sector: &Sector, tuples: &[Tuple], values: &[f64]) -> Vec<f64> {
        let dim = sector.len();
        let mut k = vec![0.0; dim * dim];
        for p in 0..dim {
            let s = sector.states[p];
            for (t, &v) in tuples.iter().zip(values) {
                if v == 0.0 {
                    continue;
                }
                let ops = [(true, t.a), (true, t.b), (false, t.d), (false, t.c)];
                if let Some((sign, s2)) = apply(s, &ops) {
                    k[sector.position(s2) * dim + p] += 0.25 * v * sign;
                }
            }
        }
        k
    }

    /// The largest absolute difference of two sector matrices.
    fn difference(a: &[f64], b: &[f64]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0f64, f64::max)
    }

    /// Case U7: two electrons in two orbitals of one site have the
    /// energies `U' - J` (threefold), `U' + J`, `U + J` and `U - J`.
    #[test]
    fn two_electron_spectrum() {
        let model = atom(2.0, 1.2, 0.3);
        let sectors = model.sectors();
        let (values, _) = eigh_symmetric(&model.sector_matrix(&sectors[2]), sectors[2].len());
        let mut want = vec![0.9, 0.9, 0.9, 1.5, 2.3, 1.7];
        want.sort_by(f64::total_cmp);
        assert_eq!(values.len(), 6);
        for (x, y) in values.iter().zip(want.iter()) {
            assert!((x - y).abs() < 1e-12, "{values:?} vs {want:?}");
        }
    }

    /// Case U7: with one orbital per site and `U' = J = 0` the sector
    /// matrices and the thermal densities are those of `HubbardModel`.
    #[test]
    fn reduces_to_the_hubbard_model() {
        let eps = vec![0.2, -0.1];
        let hopping = vec![(0, 1, 1.3)];
        let u = vec![1.7, 0.9];
        let kanamori = KanamoriModel::new(
            2,
            1,
            eps.clone(),
            hopping.clone(),
            u.clone(),
            vec![0.0; 2],
            vec![0.0; 2],
            0.4,
        );
        let hubbard = HubbardModel::new(2, eps, hopping, u, 0.4);
        let mut worst = 0.0f64;
        for sector in &kanamori.sectors() {
            worst = worst.max(difference(
                &kanamori.sector_matrix(sector),
                &hubbard.sector_matrix(sector),
            ));
        }
        let state = ThermalState::new(&kanamori, 5.0);
        let reference = ThermalState::new(&hubbard, 5.0);
        for i in 0..2 {
            for sigma in 0..2 {
                let a = 2 * i + sigma;
                let n = (0..=4)
                    .map(|p| {
                        let sector = &kanamori.sectors()[p];
                        state.expectation(p, &kanamori.projector(sector, &[a]))
                    })
                    .sum::<f64>();
                worst = worst.max((n - reference.density(&hubbard, i, sigma)).abs());
            }
        }
        eprintln!("U7: Kanamori at U' = J = 0 against HubbardModel: {worst:.3e}");
        assert!(worst < 1e-13, "{worst:.3e}");
    }

    /// Case U7 (V8 of the v4 plan): a listed pair of orbitals takes its
    /// couplings: the model of a site with three orbitals and every pair
    /// listed at `(U', J)`, the per-orbital lists at zero, reproduces,
    /// sector by sector and in the thermal state, the model whose
    /// per-orbital lists average to the same couplings of the pairs.
    #[test]
    fn listed_pairs_reproduce_the_averaged_model() {
        let (eps, u) = ([0.2, -0.1, 0.3], [2.0, 1.8, 2.2]);
        let hopping = vec![(0, 1, 0.7), (0, 2, 0.4)];
        let listed = KanamoriModel::new(
            1,
            3,
            eps.to_vec(),
            hopping.clone(),
            u.to_vec(),
            vec![0.0; 3],
            vec![0.0; 3],
            0.4,
        )
        .with_pairs(
            vec![(0, 1, 0.7), (0, 2, 0.9), (1, 2, 1.1)],
            vec![(0, 1, 0.25), (0, 2, 0.25), (1, 2, 0.35)],
        );
        // the per-orbital lists whose averages give the listed couplings
        let averaged = KanamoriModel::new(
            1,
            3,
            eps.to_vec(),
            hopping,
            u.to_vec(),
            vec![0.5, 0.9, 1.3],
            vec![0.15, 0.35, 0.35],
            0.4,
        );
        let mut worst = 0.0f64;
        for sector in &listed.sectors() {
            worst = worst.max(difference(
                &listed.sector_matrix(sector),
                &averaged.sector_matrix(sector),
            ));
        }
        let (state, reference) = (
            ThermalState::new(&listed, 5.0),
            ThermalState::new(&averaged, 5.0),
        );
        let n = listed.n_spin_orbitals();
        let rho = state.density_matrix(&listed);
        let other = reference.density_matrix(&averaged);
        for a in 0..n {
            for b in 0..n {
                worst = worst.max((rho[a * n + b] - other[a * n + b]).abs());
            }
        }
        eprintln!("U7: a listed pair against the averaged model: {worst:.3e}");
        assert!(worst < 1e-13, "{worst:.3e}");
    }

    /// Case U7: the tuples of the bare vertex of a cluster, applied as
    /// operators, reproduce the physical Hamiltonian of the reference in
    /// every sector, on a site with two orbitals and on the dimer of two
    /// such sites, with non-uniform couplings and a hopping.
    #[test]
    fn tuples_reproduce_the_hamiltonian() {
        let eps = [0.2, -0.1];
        let u = [2.0, 1.8];
        let up = [1.2, 1.0];
        let j = [0.3, 0.2];
        for sites in [1, 2] {
            let mut eps_v = Vec::new();
            let mut u_v = Vec::new();
            let mut up_v = Vec::new();
            let mut j_v = Vec::new();
            for _ in 0..sites {
                eps_v.extend(eps);
                u_v.extend(u);
                up_v.extend(up);
                j_v.extend(j);
            }
            let hopping: Vec<(usize, usize, f64)> = if sites == 1 {
                vec![(0, 1, 0.7)]
            } else {
                vec![(0, 1, 0.7), (2, 3, 0.7), (0, 2, 0.4)]
            };
            let model = KanamoriModel::new(
                sites,
                2,
                eps_v.clone(),
                hopping.clone(),
                u_v.clone(),
                up_v.clone(),
                j_v.clone(),
                0.4,
            );
            let couplings = |v: &[f64]| v.iter().map(|&x| Coupling::constant(x)).collect();
            let hops: Vec<(usize, usize, Coupling)> = hopping
                .iter()
                .map(|&(i, j, t)| (i, j, Coupling::constant(t)))
                .collect();
            let cluster = Cluster::new(
                sites,
                2,
                couplings(&eps_v),
                hops,
                couplings(&u_v),
                vec![],
                Coupling::constant(0.4),
            )
            .unwrap()
            .with_kanamori(couplings(&j_v), couplings(&up_v))
            .unwrap();
            let vertex = BareVertex::new(&cluster, 1, 0.1);
            let mut worst = 0.0f64;
            for sector in &model.sectors() {
                worst = worst.max(difference(
                    &tuple_matrix(sector, vertex.tuples(), vertex.at(0)),
                    &model.interaction_matrix(sector),
                ));
            }
            eprintln!("U7: tuples vs physical Hamiltonian, {sites} site(s): {worst:.3e}");
            assert!(worst < 1e-13, "{sites} site(s): {worst:.3e}");
        }
    }

    /// V21 (a): with `J'` apart from `J` the two-electron energies are
    /// `U' - J` (threefold), `U' + J`, `U + J'` and `U - J'`.
    #[test]
    fn two_electron_spectrum_with_jp_apart() {
        let model = atom(2.0, 1.2, 0.3).with_pair_hopping(vec![0.1, 0.1], vec![]);
        let sectors = model.sectors();
        let (values, _) = eigh_symmetric(&model.sector_matrix(&sectors[2]), sectors[2].len());
        let mut want = vec![0.9, 0.9, 0.9, 1.5, 2.1, 1.9];
        want.sort_by(f64::total_cmp);
        assert_eq!(values.len(), 6);
        for (x, y) in values.iter().zip(want.iter()) {
            assert!((x - y).abs() < 1e-12, "{values:?} vs {want:?}");
        }
    }

    /// V21 (a): the tuples of the bare vertex of a cluster with `J'`
    /// apart from `J`, through the list and a listed pair, with the
    /// fallback of a pair that lists its `J` alone, reproduce the
    /// physical Hamiltonian of the reference with `with_pair_hopping`
    /// in every sector, on the dimer of two sites of two orbitals.
    #[test]
    fn tuples_reproduce_the_hamiltonian_with_jp_apart() {
        let (eps, u, up, j, jp) = (
            [0.2, -0.1],
            [2.0, 1.8],
            [1.2, 1.0],
            [0.3, 0.2],
            [0.1, -0.05],
        );
        let sites = 2;
        let mut eps_v = Vec::new();
        let mut u_v = Vec::new();
        let mut up_v = Vec::new();
        let mut j_v = Vec::new();
        let mut jp_v = Vec::new();
        for _ in 0..sites {
            eps_v.extend(eps);
            u_v.extend(u);
            up_v.extend(up);
            j_v.extend(j);
            jp_v.extend(jp);
        }
        let hopping: Vec<(usize, usize, f64)> = vec![(0, 1, 0.7), (2, 3, 0.7), (0, 2, 0.4)];
        // the pair (0, 1) lists its `J'` alone; the pair (2, 3) lists
        // its `J` alone, which becomes its `J'`
        let model = KanamoriModel::new(
            sites,
            2,
            eps_v.clone(),
            hopping.clone(),
            u_v.clone(),
            up_v.clone(),
            j_v.clone(),
            0.4,
        )
        .with_pairs(vec![], vec![(2, 3, 0.26)])
        .with_pair_hopping(jp_v.clone(), vec![(0, 1, 0.07)]);
        let couplings = |v: &[f64]| v.iter().map(|&x| Coupling::constant(x)).collect();
        let hops: Vec<(usize, usize, Coupling)> = hopping
            .iter()
            .map(|&(i, j, t)| (i, j, Coupling::constant(t)))
            .collect();
        let cluster = Cluster::new(
            sites,
            2,
            couplings(&eps_v),
            hops,
            couplings(&u_v),
            vec![],
            Coupling::constant(0.4),
        )
        .unwrap()
        .with_kanamori(couplings(&j_v), couplings(&up_v))
        .unwrap()
        .with_kanamori_pairs(vec![], vec![(2, 3, 0.26)])
        .unwrap()
        .with_pair_hopping(couplings(&jp_v), vec![(0, 1, 0.07)])
        .unwrap();
        let vertex = BareVertex::new(&cluster, 1, 0.1);
        let mut worst = 0.0f64;
        for sector in &model.sectors() {
            worst = worst.max(difference(
                &tuple_matrix(sector, vertex.tuples(), vertex.at(0)),
                &model.interaction_matrix(sector),
            ));
        }
        eprintln!("V21: tuples vs physical Hamiltonian, J' apart: {worst:.3e}");
        assert!(worst < 1e-13, "{worst:.3e}");
    }
}
