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

The Zeeman field `h_{alpha m} (t)` (`zeeman`, a constant or the list of
one entry per site-orbital of the cell; the drive targets `zeeman` and
`zeeman.i`) enters the two spin blocks as in the cluster (`hf.md`,
section 1): spin 0 takes `eps_{alpha m} - h_{alpha m} (t)` and spin 1
`eps_{alpha m} + h_{alpha m} (t)`, so a positive field polarizes spin 0
and `G_{k up}` differs from `G_{k down}`; without the field `h_k` is the
same for the two spins.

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
and `Core::restore_step` of `src/sigma/kpoint_hf.rs`). The phases are
built on the site-orbitals by the site of each, `tau_a` the position of
the site of the site-orbital `a` (`Core::cell_phase`, one `s x s` matrix
per k point). For one site per
cell at the origin the two gauges coincide. Without this change the
different off-diagonal phases `e^{i (k - q) (tau_a - tau_b)}`, and the
Fourier transform of an elementwise product in real space is not the
convolution in momentum space (the acceptance case R4).

## 2. The Peierls phase

A Gaussian-envelope sine pulse along a Cartesian axis (the first one by
default),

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

The direction of the field is the Cartesian vector `axis` of
`[lattice.field]` and of `[[cluster.field]]` (normalized by the model,
the first axis by default): a hopping with the key vector `r` carries
the full dot product, `t exp(-i A (t) r . axis)` (section 8). The key
`table = [{ t = .., e = .. }, ...]` replaces the pulse by samples `E(t)`
at strictly increasing times, linearly interpolated in between and zero
outside; the four keys of the pulse are then not needed, and `A(t)` is
the same Gregory integral of the samples (`Pulse::sampled`,
`Pulse::along` of `src/model/lattice.rs`). The current tables of section
7 and the optical conductivity (`optical.md`) keep the first Cartesian
axis. Checks: `tests/peierls.rs` P4 (the second axis is the first one
after the swap of `x` and `y`), P5 (a key vector along `y` equals one
along `x`), P6 (a sampled pulse converges with the second order).

*Remarks* : *The time-table drive*

A drive of any coupling may take the shape `table` with `table = [s0,
s1, ...]` (`DriveShape::Table` of `src/model/drive.rs`): the envelope
`s (t)` sampled at the equidistant times of `[t0, t1]`, linearly
interpolated in between, `s = 0` before `t0` and the last sample after
`t1`; at least two finite values (`0 <= t0 < t1 <= tmax`, as for the
ramps). Checks: `model::drive::tests::table_envelope`,
`tests/cli.rs::table_drive`, `tests/cluster.rs::table_drive_conserves`.

## 3. The interactions

The on-site `U_{alpha m}(t)` is `q`-independent and couples the two spins
of a site-orbital. A non-local density-density bond `v(t)` between the
site-orbitals `(alpha m)` and `(beta m')` over `R` is listed once, the
reverse bond is implied. In the cell-periodic gauge the vertex carries
the lattice vector,

```math
V^{alpha m, beta m'}(q, t) = sum_{bonds} v(t) (e^{i q cdot R} + e^{-i q cdot R}),
```

a real symmetric `s x s` matrix acting on both spins (`Lattice::v_q` and
`bond_vertex` of `kpoint_pairs.rs`, the same for the Hartree-Fock
blocks, the second Born, GW and the ladders). Its real-space image is
explicit: a bond `(a, b, r, v)` couples `(R, a)` to `(R + r, b)` and to
`(R - r, b)` with `v` each, the same pairs for `a = b` (once), the same
pair when `2 r = 0` (twice). The self-interaction `(alpha m) =
(beta m')`, `R = 0` is the on-site `U` and is not a bond. For one
orbital per cell and the nearest-neighbour chain `V(q) = 2 v cos q`.
With the displacement `D` in place of `R` (the periodic gauge) the
vertex is not the real-space interaction unless the positions of the
basis coincide or there is one site-orbital per cell.

## 4. Hartree-Fock in momentum space

With the momentum-resolved density matrices `rho_{k sigma}` (the
library's `density_matrix` of the block) and the cell densities
`n_{sigma} = sum_k w_k rho_{k sigma}` (`n = n_up + n_down` the spin sum),

```math
Sigma^H_{sigma}(t) = U(t) n_{-sigma}(t) + V(q = 0, t) n(t)
``

(the on-site term diagonal in the site-orbitals), and the Fock term in
the cell-periodic gauge, on the hermitian part of the density,

```math
Sigma^F_{k sigma, a b}(t) = - sum_q w_q V_{a b}(q, t) [(rho~_{k - q, sigma})_H]_{a b}(t),
rho~_k^{a b} = e^{i k . (tau_a - tau_b)} rho_k^{a b},  [(.)]_H = (rho~ + rho~^dagger) / 2,
```

transformed back by the inverse phases `e^{-i k . (tau_a - tau_b)}`.
The hermitian part is the identity on the hermitian density of a
solution and keeps the blocks of `h_eff` hermitian on an iterate, whose
equal-time density is hermitian to the accuracy of the iterate only
(about `10^-5` after the first start-up solve); for one site-orbital per
cell it is the real part of the density and the phases vanish.

both added to `h_eff` of the step; the Hartree term is the same for every
`k`, the Fock term is not. The Hartree-Fock energy is
`E_HF = 1/2 sum_{k sigma} w_k Tr[(Sigma^H + Sigma^F_{k sigma}) rho_{k sigma}]`.

## 5. Second Born in momentum space

The real-space sunset of `hf.md` / `vertex.md`,
`Sigma_{i sigma}(1, 2) = U(1) U(2) G_{i sigma}(1, 2) G_{i, -sigma}(1, 2)
G_{i, -sigma}(2, 1)`, Fourier transformed with
`G_{ij}(1, 2) = (1 / N_k) sum_k e^{i k (R_i - R_j)} G_k(1, 2)`, the
convention of `fourier_to_cluster`, becomes
the bubble of the opposite spin at the transferred momentum `q`,

```math
P^sigma_q(1, 2) = -i sum_k w_k G_{k sigma}(1, 2) G_{k - q, sigma}(2, 1)
```

(element by element over the site-orbitals: `P^{ab}_q = -i sum_k w_k
G^{ab}_k(1,2) G^{ba}_{k-q}(2,1)`, the pairwise `bubble1` of `G_k` and
`G_{k-q}`, the first line at `k`; for a one-site basis `P_q` is even in
`q` without a Peierls pulse, so the order of the two lines does not
matter there), then

```math
W^{(2), sigma}_q(1, 2) = U(1) U(2) P^{-sigma}_q(1, 2),  (W^{ab} = U_a(1) U_b(2) P^{ab}),
Sigma^{(2), ab}_{k sigma}(1, 2) = i sum_q w_q G^{ab}_{k - q, sigma}(1, 2) W^{(2), sigma, ab}_q(1, 2),
```

the self-energy element by element over the site-orbitals, as the
real-space sunset is (no sum over an intermediate site-orbital; the
pairwise `bubble2_lines_step` of `G_{k-q}` and `W_q`). The two momentum
sums of the sunset are factorized by the transferred momentum: `N_k^2`
bubbles and `N_k^2` contractions per step instead of `N_k^3` terms.

With non-local bonds the polarization of every spin enters and the
vertex carries the bonds between every pair of spins,
`V_{sigma sigma'}(q, t) = V(q, t) + U(t) delta_{sigma, -sigma'}` with
`V(q)` the bond vertex in the cell-periodic gauge (section 3):

```math
W^{tau sigma}_q(1, 2) = sum_b [V(q, 1) + U(1) delta_{tau, -b}] P^b_q(1, 2) [V(q, 2) + U(2) delta_{b, -sigma}],
Sigma^{(2), a b}_{k sigma}(1, 2) = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2) W^{sigma sigma, a b}_q(1, 2) - E^{a b}_{k sigma}(1, 2),
E^{a b}_{k sigma}(1, 2) = sum_{c, d} sum_{k_1, k_2} w_{k_1} w_{k_2} V^{a c}(k - k_1, 1) V^{b d}(k_2 - k, 2) G^{a d}_{k_1 sigma}(1, 2) G^{c b}_{k_2 sigma}(1, 2) G^{d c}_{k_1 + k_2 - k, sigma}(2, 1),
```

the matrix products over the site-orbitals; the external line is
spin-diagonal, so the screened block of its own spin enters alone, and
alone is built (V23 of the v5 plan). The
exchange term `E` is the second term of the real-space sunset of the
second Born (`born2.rs`, `vertex.md`), the exchange kernel of
`kernels::exchange` on three k points; it vanishes with `V` (the
on-site `U` couples opposite spins only) and the equations above are
recovered. A bond of zero amplitude reproduces the on-site channel. The
ladders with bonds are the subject of `kpoint_ladder.md`, section 6;
the lattice TOA and FLEX take no bond.

The exchange kernel of `kernels::exchange` takes the two vertex factors
at the two time arguments of every block, `V(t_1) V(t_2)` here: the
lesser block `(t_2, t_1)` has `t_2` for its first argument, as the
sunset kernel of the Kanamori vertex does (`vertex.md`, section 3).
Before the correction of 2026-12-05 the lesser blocks of both kernels
carried the reversed order. For a periodic lattice the sum over the k
points of the exchange term is invariant under the swap (a closed loop
of three lines with `V(q) = V(-q)` on a symmetric grid), so the lattice
results did not change; a cluster without translation symmetry and
bonds of a different time dependence did. The regression is the naive
loop of the unit tests of the kernels with the values at the two time
arguments of every block; `tests/lattice_bonds.rs` B6 compares the
lattice with the cluster for two bonds of different drives.

## 6. GW in momentum space

With explicit spins the bare vertex of the density channel is
`V_{sigma sigma'}(q, t) = V(q, t) + U(t) delta_{sigma, -sigma'}` (`V(q)`
between every pair of spins, `U` between opposite spins); the
polarization is block diagonal in spin, `P^{sigma sigma'} = delta_{sigma sigma'} P_{q sigma}`,
each spin channel with the polarization of its own Green's function
(section 5; `P_{q up}` differs from `P_{q down}` in a Zeeman field). The
susceptibility `chi = P + P V chi` is solved on the spin structure
(`cal{P}_q` the block-diagonal and `cal{V}_q` the full `2 s x 2 s` block
of the spin structure, `chi_q` the four spin blocks, the spin, then the
site-orbital):

```math
cal{P}_q = [[P_{q up}, 0], [0, P_{q down}]],  cal{V}_q = [[V_q, V_q + U], [V_q + U, V_q]],  chi_q = cal{P}_q + cal{P}_q * cal{V}_q * chi_q,
```

one VIE2 of the library on the `2 s x 2 s` blocks (`vie2_mat`,
`vie2_start`, `vie2_timestep_ws`; the kernel `F = -cal{P} cal{V}` with
the vertex at the second argument of a block, `(cal{P} cal{V})(t, t') = cal{P}(t, t') cal{V}(t')`,
the time of the convolution), whose solution is split into its four spin
blocks `chi_{sigma sigma'}`. The screened interaction and the
self-energy of a spin channel are

```math
W^{sigma sigma'}_q = [cal{V}_q * chi_q * cal{V}_q]_{sigma sigma'},  Sigma^{GW, a b}_{k sigma}(1, 2) = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2) W^{sigma sigma, a b}_q(1, 2),
```

element by element over the site-orbitals, as the cluster GW (`gw.md`):
the external line is spin-diagonal, so the diagonal spin block
`W^{sigma sigma}` enters alone.

For the on-site `U` alone (`V = 0`) the four spin blocks decouple into
two pairs, one per column:

```math
chi_{sigma sigma} = P_{q sigma} + P_{q sigma} U * chi_{-sigma sigma},  chi_{-sigma sigma} = P_{q -sigma} U * chi_{sigma sigma},
```

so `chi_{sigma sigma} = P_{q sigma} + P_{q sigma} U * P_{q -sigma} U * chi_{sigma sigma}`
starts at `U^0` and grows by two powers per iteration, while
`W^{sigma sigma} = U chi_{-sigma -sigma} U` starts at `U^2`
(`U P_{q -sigma} U`, the second Born) and grows by two as well: the
powers `U^2, U^4, ...`, no `U^3` term.

In a spin-independent state (`chi_{up up} = chi_{down down}` and
`chi_{up down} = chi_{down up}`: a spin-independent Hamiltonian and
initial state, no Zeeman field) the spin sum
`S = chi_{up up} + chi_{down up}` and the spin difference
`D = chi_{up up} - chi_{down up}` obey the two VIE2

```math
S_q = P_q + P_q tilde{V}_q * S_q,  tilde{V}_q(t) = U(t) + 2 V(q, t),  D_q = P_q - P_q U * D_q,
```

with `chi_{up up} = chi_{down down} = (S + D) / 2` and
`chi_{up down} = chi_{down up} = (S - D) / 2`, and the screened
interaction is `W_q = V x V + V y (U + V) + (U + V) y V + (U + V) x (U + V)`
with `x = (S + D) / 2` and `y = (S - D) / 2`, the same for both spins;
the explicit-spin solve reproduces it (the tests B8 without and B10 with
a Zeeman field of `tests/lattice_bonds.rs`, against the cluster GW). Until
V9 (2026-12-08) this was the form the code solved, and a Zeeman field,
which makes `chi_{up up} != chi_{down down}`, was out of its reach.

The `gw` example of KadanoffBaym solves `W = v + v P W` with the vertex
`U + 2 v cos q` and a polarization without spin structure: its powers
are `v`, `v P v`, `v P v P v`, ..., so it has a `U^3` term for the
on-site interaction. It agrees with `W^{sigma sigma}` through the order
`U^2` only, and only when its polarization is ours: the example takes
the line `k - q` first, `-i sum_k w_k G_{k - q}(1, 2) G_k(2, 1)`, which
is `P_{-q}` of section 5, so under a Peierls pulse (`P_q != P_{-q}`)
even the `U^2` term differs; and with bonds the second order differs
already, `V P V + (U + V) P (U + V)` against `(U + V) P (U + V)`. The
comparison (`scripts/lattice-gw-vs-kb/`) is exact for the free
propagation under the pulse and a report otherwise (section 8).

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
(`E_U / U` for a uniform on-site `U`: the potential energy without
`V`, the Hubbard channel of the interaction energy with `V`,
`docs/theory/channels.md`; unavailable otherwise).

The current tables stay on the first axis; the optical conductivity
observes any Cartesian component `x` of `D` (`Lattice::velocity` and
`Lattice::curvature` take the index of the axis,
`docs/theory/optical.md`, section 9).

## 8. Correspondence with the real-space cluster

A periodic ring of `N` single-orbital sites with the hopping `t` is the
lattice of `N` k points with the term `R = a`; the real-space functions
of the cluster run (the dense `(site) * 2 + spin` layout) are

```math
G_{ij}(1, 2) = (1 / N) sum_k e^{i k (R_i - R_j)} G_k(1, 2)
```

component by component (`mat`, `ret`, `less`, `lmix`), the same for the
self-energies; with a basis the phases carry the positions,
`e^{i k . ((R_i + tau_alpha) - (R_j + tau_beta))}` for the elements
`(alpha, beta)` of the blocks (`fourier_to_cluster_general`). The
acceptance compares the two runs of the same approximation on the same
grid, with the same Matsubara method and the same fixed-point branch, to
`10^-10` in the maximum norm.

The real-space image of the Peierls phase (section 2) follows from the
same correspondence: the term `R = a` of the ring is the matrix element
`h_{i, i+1} = t e^{-i A}` with its conjugate on `h_{i+1, i}`. A cluster
takes this phase through `Cluster::with_field` (`src/model/cluster.rs`):
the element `h_ij` of the hopping `(i, j)` whose key vector `r`
(`with_bond_vectors`; the key `r` of the hopping entry in the
configuration) points from the site `i` to the site `j` carries
`t e^{-i A . r}`, `h_ji` the conjugate, with the vector potential of the
same pulse on the same Gregory weights. The ring cluster is the lattice
of the term `R = a` with `r = 1` on the bonds `(i, i + 1)` and `r = -1`
on the wrap bond `(0, N - 1)`; `tests/peierls.rs` compares the two runs
under the pulse, HF and the second Born, to `10^-10` (case P1), and
checks the accumulated vector potential of a free dimer against a
Runge-Kutta reference (P2) and the conservation after the pulse (P3).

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
bosonic blocks per `q` (`F`, `F^cc` and `chi` of the two channels
stacked) on a block contour of the block size; its polarization and its
screened interaction `W` are written and read within a step, so since
V23b of the v5 plan they are a buffer per chunk of k points and the
lines of the steps (`kernels::StepRecords`), rebuilt as whole blocks
after the solve for `two_particle`; the `VIE2` workspace is shared and
reset per `q`; every block of a `q` carries its own history, the
kernels and the solutions of a `q` are never shared with another `q`.
## 10. The spin `S^z` and its drift (V20)

The total spin along the axis of the two spin blocks, with spin `0` the
up one (a positive Zeeman field lowers the energy of spin `0`, section
1),

```math
S^z = (1 / 2) ( N_up - N_down ),
```

per cell on a lattice, `N_sigma = sum_k w_k Tr rho_{k sigma}`, and on a
cluster `N_sigma = sum_i < n_{i sigma} >` over the site-orbitals, from
the dense density matrix whose spin-orbital `(i sigma)` sits at
`2 i + sigma` (`hf.md`, section 5). The report line `run.drift_sz`
carries its drift over the run.

*Remarks* : *Why it is conserved*

Every model table commutes with `N_up` and with `N_down` separately:
no term changes a spin. The one-particle terms are spin-diagonal, the
hoppings with the Peierls phase, the on-site energies, the chemical
potential and the phonon field `g_0 x`; the Zeeman field shifts the
on-site energy of spin `0` by `- h_i (t)` and mixes no spins. The
interactions are products of densities, the on-site `U n_up n_down`, the
bonds `V_{i j}` and the Kanamori `U'`, or move a spin from one orbital
to another without changing either number: the spin flip `S^+_m S^-_{m'}`
exchanges the spins of the orbitals `m` and `m'`, the pair hopping
`P^dag_{m m'}` moves a pair (`kanamori.md`, section 1). So
`[ H, N_sigma ] = 0` at every time, under every drive and every field of
the tables, which change couplings and phases and create no term that
flips a spin: the exact evolution keeps `S^z (t) = S^z (0)`.

In the self-consistent mode the approximations of the registry keep
both numbers as well. Each is built from the spin-conserving parts of
its table alone: the Hartree-Fock block, the bubbles and the ladders
that couple a line of one spin with the line of the spin the vertex
connects, the spin-independent phonon propagator of `migdal.md`. A
self-energy that is the derivative of a functional built from these
parts is spin-conserving, and the Dyson equation with a
spin-conserving self-energy keeps `N_up` and `N_down` (the statement on
`N` and its reason in `toa.md`, section 2). `run.drift_sz` is therefore
a residual of the solve on a par with `run.drift_n`. The one-shot mode
is not conserving and no conservation law is checked there
(`oneshot.md`), as for `run.drift_n`.

*Remarks* : *The definition*

```math
drift_sz = max_{0 <= j <= nt} | S^z (t_j) - S^z (0) | / N,
    N = N^M when N^M > 0, 1 otherwise,
```

on the library steps `j = 0 .. nt`, with `N^M` the equilibrium particle
number of the Matsubara slot (`run.n_matsubara`, per cell on a
lattice): the normalization of `run.drift_e` (`observables::energy::
drift` with the base `0`), so that an unpolarized state, `S^z = 0`,
divides by no small number. The reference is `S^z (0)`, the first step
of the real axis; its distance from the Matsubara value is a residual of
the start-up, as `run.n_initial` is for the particle number, and is not
part of `drift_sz`. The line is printed after `run.drift_e` for every
model.

`run.drift_e` is a diagnostic of the conservation only in a run without
a drive and without a field; `S^z` is conserved under every drive and
every field of the tables, so `drift_sz` remains one in a driven run.
It is independent of `run.drift_n`, which follows the sum `N_up +
N_down`: an error that moves a particle from one spin block into the
other leaves `drift_n` unchanged and raises `drift_sz`. In the present
registry both are residuals of the solver; the acceptance freezes
`drift_sz` on the Kanamori atom and dimer, whose spin-flip term is the
one that could break the rule, on a ring with a bond `V`, and on the
lattices. Without a Zeeman field the equilibrium state is unpolarized and
the two spin blocks are mirror images: the line is `0` to the rounding; a
case that carries a residual polarizes the state with a field (measured
2026-12-11 at the order 2 on a grid of 20 steps: `2.4e-5` on the Kanamori
atom, `7.4e-5` on the Kanamori dimer, `6.7e-5` on the ring with `V`, each
below the `run.drift_n` of its run).

*Remarks* : *What is not a conservation law*

The total momentum `sum_k w_k k n_k` is not conserved on a lattice. The
crystal momentum is conserved modulo the reciprocal lattice vectors and
an Umklapp scattering changes the weighted sum: `Lattice::k_point`
returns the representative of the first Brillouin zone fixed by the grid
and every transferred momentum is folded back on the grid (section 1);
in Migdal the electrons and the phonons exchange momentum. No drift of
the momentum is reported.

*Status*: theory written before the implementation (V20d of the v5
plan, 2026-12-11), reviewed by one round of Oracle on blocking problems
alone (2026-12-11): no blocking issue.
