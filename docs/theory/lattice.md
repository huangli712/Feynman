# The k-space lattice model (P9)

The translation-invariant lattice in momentum space: the model
(`src/model/lattice.rs`), the Peierls phase, the momentum-space
Hartree-Fock, second Born and GW (`src/sigma/kpoint_*.rs`), the observables
and the correspondence with the real-space cluster of a periodic ring.
The sign and `i` conventions of the two-time kernels are those of the
library's `bubble1` and `bubble2`, as in `vertex.md`.

## 1. The model

A Bravais lattice of dimension `d` with the vectors `a_i` (`i = 1..d`) and
`n_s` basis sites at the positions `tau_alpha`, `n_o` orbitals on every
site; the site-orbital index of a cell is `alpha n_o + m` (`s = n_s n_o`
site-orbitals per cell, the block size of one spin channel). A hopping
term carries the site-orbitals `(alpha m)` and `(beta m')`, a lattice
vector `R = sum_i r_i a_i` and the amplitude `t(t)`; the term from
`(beta m')` in the cell `-R` back is the hermitian conjugate and is
implied. With the displacement `D = R + tau_beta - tau_alpha` (the
periodic gauge: the basis positions enter the phase),

```math
h_k^{alpha m, beta m'}(t) = delta_{alpha beta} delta_{m m'} (eps_{alpha m}(t) - mu(t))
    + sum_{terms} t(t) e^{i (k - A(t)) cdot D} + h.c.
```

The same `-(mu(t) - mu0)` shift as in the cluster (`hf.md`, section 1)
is applied for the solvers; the observables use the one-particle
Hamiltonian without `mu`.

Reciprocal vectors `b_i` by `a_i cdot b_j = 2 pi delta_ij`. The uniform
grid of `N_i` points per axis is Gamma-centered and symmetric,

```math
k_j = sum_i (m_i - floor(N_i / 2)) b_i,  m_i = 0..N_i - 1,
```

with the weights `w_k = 1 / N_k`, `N_k = prod_i N_i` (for an even `N_i`
the axis starts at `-pi / a`, as in the `gw` example of KadanoffBaym).
The difference `k - q` is taken componentwise modulo `N_i`
(`greens::MomentumGrid`); a difference outside the first Brillouin zone
is folded back, so every sum over a transferred momentum runs over the
grid only.

*Gauge* : the Bloch Hamiltonian above carries the basis positions in the
phases, and in this gauge the blocks `G_k^{a b}` are not periodic in `k`
unless the basis positions are lattice vectors. A momentum sum over the
folded difference `k - q` (sections 5 and 6) is therefore taken in the
cell-periodic gauge

```math
G~_k^{a b} = e^{i k . (tau_a - tau_b)} G_k^{a b},
```

which is periodic in `k` (`h~_k = sum t e^{i k R}`), and the self-energy
is transformed back by the inverse phases (`Core::cell_periodic_step`
and `Core::restore_step` of `src/sigma/kpoint_hf.rs`). For one site per
cell at the origin the two gauges coincide. Without this change the
momenta `k - q` and `k - q + 2 pi` of a folded difference carry
different off-diagonal phases `e^{i (k - q) (tau_a - tau_b)}`, and the
Fourier transform of an elementwise product in real space is not the
convolution in momentum space (the acceptance case R4).

## 2. The Peierls phase

A Gaussian-envelope sine pulse along the first Cartesian axis,

```math
E(t) = E0 exp(-((t - t0) / w)^2) sin(omega (t - t0)),  A(t) = -int_0^t E,
```

the integral by the Gregory weights of the solver order `k` on the
start-up rows (`A(t_n) = -h sum_j giw(tstp, j) E(t_j)`, `A = 0` in the
Matsubara slot), as `electric_field_to_vector_potential` of the `gw`
example does. Units `e = hbar = 1`, the electron charge `-1`: the
Peierls substitution is `k -> k - A(t)`, the phase enters the dispersion
only; the interaction vertices conserve momentum and do not depend on
`A`. The charge current is `j = -dH / dA`, the band velocity at
`k - A(t)` (section 6); `v(k)` itself is the `plain` current, a
diagnostic of the occupation only.

## 3. The interactions

The on-site `U_{alpha m}(t)` is `q`-independent and couples the two spins
of a site-orbital. A non-local density-density bond `v(t)` between the
site-orbitals `(alpha m)` and `(beta m')` over `R` is listed once, the
reverse bond is implied; in momentum space, with `D` as above,

```math
V^{alpha m, beta m'}(q, t) = sum_{bonds} v(t) (e^{i q cdot D} + e^{-i q cdot D}),
```

a real symmetric `s x s` matrix acting on both spins. The self-interaction
`(alpha m) = (beta m')`, `R = 0` is the on-site `U` and is not a bond.
For one orbital per cell and the nearest-neighbour chain `V(q) = 2 v cos q`.

## 4. Hartree-Fock in momentum space

With the momentum-resolved density matrices `rho_{k sigma}` (the
library's `density_matrix` of the block) and the cell densities
`n_{sigma} = sum_k w_k rho_{k sigma}` (`n = n_up + n_down` the spin sum),

```math
Sigma^H_{sigma}(t) = U(t) n_{-sigma}(t) + V(q = 0, t) n(t)
``

(the on-site term diagonal in the site-orbitals), and the Fock term

```math
Sigma^F_{k sigma}(t) = - sum_q w_q V(q, t) rho_{k - q, sigma}(t),
```

both added to `h_eff` of the step; the Hartree term is the same for every
`k`, the Fock term is not. The Hartree-Fock energy is
`E_HF = 1/2 sum_{k sigma} w_k Tr[(Sigma^H + Sigma^F_{k sigma}) rho_{k sigma}]`.

## 5. Second Born in momentum space (on-site `U`)

The real-space sunset of `hf.md` / `vertex.md`,
`Sigma_{i sigma}(1, 2) = U(1) U(2) G_{i sigma}(1, 2) G_{i, -sigma}(1, 2)
G_{i, -sigma}(2, 1)`, Fourier transformed with
`G_{ij}(1, 2) = (1 / N_k) sum_k e^{i k (R_j - R_i)} G_k(1, 2)`, becomes
the bubble of the opposite spin at the transferred momentum `q`,

```math
P^sigma_q(1, 2) = -i sum_k w_k G_{k sigma}(1, 2) G_{k - q, sigma}(2, 1)
```

(element by element over the site-orbitals: `P^{ab}_q = -i sum_k w_k
G^{ab}_k(1,2) G^{ba}_{k-q}(2,1)`, the pairwise `bubble1` of `G_k` and
`G_{k-q}`, the first line at `k`; for a one-site basis `P_q` is even in
`q`, so the order of the two lines does not matter there), then

```math
W^{(2), sigma}_q(1, 2) = U(1) U(2) P^{-sigma}_q(1, 2),  (W^{ab} = U_a(1) U_b(2) P^{ab}),
Sigma^{(2), ab}_{k sigma}(1, 2) = i sum_q w_q G^{ab}_{k - q, sigma}(1, 2) W^{(2), sigma, ab}_q(1, 2),
```

the self-energy element by element over the site-orbitals, as the
real-space sunset is (no sum over an intermediate site-orbital; the
pairwise `bubble2_lines_step` of `G_{k-q}` and `W_q`). The two momentum
sums of the sunset are factorized by the transferred momentum: `N_k^2`
bubbles and `N_k^2` contractions per step instead of `N_k^3` terms. The
non-local `V` is rejected by this channel (its exchange part is not
implemented in momentum space).

## 6. GW in momentum space

With explicit spins the bare vertex of the density channel is
`V_{sigma sigma'}(q, t) = V(q, t) + U(t) delta_{sigma, -sigma'}` (`V(q)`
between every pair of spins, `U` between opposite spins); the
polarization `P_q` of one spin channel (section 5) is block diagonal in
spin. In the spin-symmetric case (`chi_{up up} = chi_{down down}` and
`chi_{up down} = chi_{down up}`, which holds for every lattice model of
this stage: the Hamiltonian and the initial state are spin independent)
the susceptibility `chi = P + P V chi` reads

```math
chi_{up up} = P + P (V chi_{up up} + (U + V) chi_{down up}),  chi_{down up} = P (V chi_{down up} + (U + V) chi_{up up}),
```

so the spin sum `S = chi_{up up} + chi_{down up}` and the spin difference
`D = chi_{up up} - chi_{down up}` decouple into two VIE2,

```math
S_q = P_q + P_q tilde{V}_q * S_q,  tilde{V}_q(t) = U(t) + 2 V(q, t),  D_q = P_q - P_q U * D_q,
```

with `F = -P tilde{V}` and `F = P U` (the vertex at the second argument of
a block on the right, at the first argument on the left), solved by the
library (`vie2_mat`, `vie2_start`, `vie2_timestep_ws`). With
`x = chi_{up up} = (S + D) / 2` and `y = chi_{up down} = (S - D) / 2` the
screened interaction of a spin-diagonal block (the same for both spins)
and the self-energy are

```math
W_q = V x V + V y (U + V) + (U + V) y V + (U + V) x (U + V),
Sigma^{GW, ab}_{k sigma} = i sum_q w_q G^{ab}_{k - q, sigma} W^{ab}_q,
```

element by element over the site-orbitals, as the cluster GW (`gw.md`).
The second Born is the `U^2` term of these equations with `V = 0`
(`W = U x U`, `x = P + O(U)`); the screened interaction has no `U^3`
term (`x = P + P U y`, `y = P U x`: the powers `U^2, U^4, ...`). The
`gw` example of KadanoffBaym solves `W = V + V P W` with the vertex
`U + 2 v cos q` and a polarization without spin structure, which has a
`U^3` term; the two agree at order `U^2` only, and the comparison
(`scripts/lattice-gw-vs-kb/`) is exact for the free propagation under
the pulse and a report otherwise (section 8).

The instantaneous part is the Hartree-Fock block of section 4.

## 7. Observables

Per step `t`: `n_{k sigma}` (the diagonal of `rho_{k sigma}` per
site-orbital), the cell particle number `N = sum_{k sigma} w_k Tr rho_{k sigma}`,
the kinetic energy `E_kin = sum_{k sigma} w_k Re Tr[h_k(t) rho_{k sigma}(t)]`
with the one-particle Hamiltonian under the Peierls phase (the
one-particle part of `<H>`; without a pulse the phase is zero), the
potential energy
`E_pot = E_HF + sum_{k sigma} w_k correlation_energy(G_{k sigma}, Sigma_{k sigma})`,
and the total current along the first Cartesian axis,

```math
v_k(t) = sum_{terms} i D_1 t(t) e^{i (k - A(t)) cdot D} + h.c.,
j_plain(t) = sum_{k sigma} w_k Re Tr[v_k|_{A = 0} rho_{k sigma}],  j_peierls(t) = sum_{k sigma} w_k Re Tr[v_k(t) rho_{k sigma}].
```

`j_peierls` is the physical current `- d<H> / dA` (the basis positions
`tau` in `D` give the intra-cell part for a multi-site basis);
`j_plain` is the same trace without the field, a diagnostic of the
occupation. The total double occupancy follows the rule of P3
(`E_U / U` for a uniform on-site `U` without `V`, unavailable otherwise).

## 8. Correspondence with the real-space cluster

A periodic ring of `N` single-orbital sites with the hopping `t` is the
lattice of `N` k points with the term `R = a`; the real-space functions
of the cluster run (the dense `(site) * 2 + spin` layout) are

```math
G_{ij}(1, 2) = (1 / N) sum_k e^{i k (R_j - R_i)} G_k(1, 2)
```

component by component (`mat`, `ret`, `less`, `lmix`), the same for the
self-energies; with a basis the phases carry the positions,
`e^{i k . ((R_i + tau_alpha) - (R_j + tau_beta))}` for the elements
`(alpha, beta)` of the blocks (`fourier_to_cluster_general`). The
acceptance compares the two runs of the same approximation on the same
grid, with the same Matsubara method and the same fixed-point branch, to
`10^-10` in the maximum norm.

The comparison with the `gw` example of KadanoffBaym
(`scripts/lattice-gw-vs-kb/`) uses the same ring, grid, pulse and
chemical potential: at `U = V = 0` both codes propagate the free
Green's function under the pulse and the density, the kinetic energy and
the two currents agree to the precision of the solver; the interacting
cases differ in the vertex convention (section 6) and are a report.

## 9. The kernels

`P_q`: `bubble1_step` of `G_k` and `G_{k - q}` over the site-orbital
pairs with the weight `-w_k`, accumulated over `k` into the block `q`
(`bubble1` reads the second line swapped, `G_{k - q, sigma}(2, 1)`,
through the adjoint of the stored components), in the cell-periodic
gauge of section 1. `W^{(2)}`: the scaling of the elements of `P` by the
vertex `U_a(1) U_b(2)` at the two arguments of every block. `Sigma_k`:
`bubble2_lines_step` of `G_{k - q}` and `W_q` with the weight `w_q`,
accumulated over `q`, then the inverse gauge phases. The GW keeps the
bosonic blocks per `q` (`P`, `F`, `F^cc` and the solution of the two
channels, `W`) on a block contour of the block size; the `VIE2`
workspace is shared and reset per `q`; every block of a `q` carries its
own history, the polarization, the kernels and the solutions of a `q`
are never shared with another `q`.
