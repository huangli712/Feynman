# Second Born approximation for the cluster model

## 1. Model and conventions

The model is the one of `docs/theory/hf.md`, section 1: the spin-orbital
`(i, sigma)` sits at `a = 2 i + sigma` of the dense block (`i` a
site-orbital, `sigma = 0, 1`), `h(t)` carries the on-site energies and the
hoppings on each spin channel, the solver sees `K(t) = h(t) - mu_0` with
the diagonal shift `-(mu(t) - mu_0)` for a `mu(t)` drive, and the
interaction is the on-site Hubbard term

```
H_U(t) = sum_i U_i(t) n_{i up} n_{i down}.
```

The second Born approximation of this stage treats this term only: a
cluster with non-local `V_ij` bonds is rejected by `SecondBorn::new`
(they enter at P7). `G_ab(t, t') = -i < T_c c_a(t) c^dag_b(t') >` is the
library's contour Green's function; `G^M( tau ) = - < T_tau c(tau) c^dag >`
carries no `i` (`-R diag[e^{tau lambda} n_F(lambda)] R^dag` in the
convention of `kadanoffbaym::equilibrium`), `rho = i G^<(t, t)` and
`rho^M = -G^M(beta)`.

## 2. The approximation

The second Born approximation is the truncation of the Luttinger-Ward
functional at second order in `U`, `Phi = Phi_H + Phi^{(2)}`, with
`Sigma = delta Phi / delta G`. It is `Phi`-derivable, hence conserving:
`N` is conserved under any drive, and the total energy when the
Hamiltonian has no explicit time dependence after the preparation (a
quench to a constant Hamiltonian). The approximation reduces to the
free solution at `U = 0`. It has no named
exact limit at a finite `U`: not even the isolated Hubbard atom is solved
by it (the bare atom is a check of P13).

The Hartree term is instantaneous and goes into `h_eff`:

```
Sigma^H_{(i sigma)(j sigma')}(t, t') = delta_{i j} delta_{sigma sigma'} U_i(t) n_{i, -sigma}(t),
n_{i, -sigma}(t) = rho_{(i, -sigma)(i, -sigma)}(t),
```

There is no exchange term: the Hubbard interaction couples opposite spins
only. The second-order term is the line `(a, b)` of spin `sigma` closed
by the particle-hole bubble of the opposite spin,

```
Sigma^{(2)}_{a b}(t, t') = U_i(t) U_j(t') G_{a b}(t, t') G_{a' b'}(t, t') G_{b' a'}(t', t),
a = (i, sigma), b = (j, sigma), a' = (i, -sigma), b' = (j, -sigma).          (2B)
```

The opposite-spin lines run forward (`a'` to `b'`, from `t` to `t'`) and
back (`b'` to `a'`, reversed arguments). For a spin-symmetric `G`
(`G_{(i up)(j up)} = G_{(i down)(j down)}`) the element `(2B)` reads
`U_i U_j G_{i j} G_{i j} G_{j i}` in the site indices, the form of the
`chain_2b` example of KadanoffBaym (`P = -i G G`, `W = U P U`,
`Sigma = i G W`). `Sigma = Sigma^H + Sigma^{(2)}` is what the driver
receives: `Sigma^H` in `h_eff`, `Sigma^{(2)}` as the two-time self-energy.

*Correction (P6).* Until P6 the bubble lines carried mixed spins,
`G_{a b} G_{b' a'}`; the two forms coincide for a spin-symmetric `G`,
which is why the comparisons with `chain_2b` and the spin-symmetric
exact diagonalization of P3 did not tell them apart, and the mixed form
is wrong for a spin-asymmetric one. The standard second order of the
Hubbard interaction is `(2B)`; `born2.rs` and a unit test on a
spin-asymmetric input (the `U^2` coefficient against GW,
`gw.rs`) pin it.

*Weak coupling.* For a fixed input `G`, `Sigma^{(2)}` is homogeneous of
degree two in the couplings: scaling `U_i(t)` by `s` scales it by `s^2`,
and with a time-dependent `U_i(t)` every element carries the factor
`U_i(t) U_j(t')` explicitly (case W of the case table).

## 3. Components: the kernels

The driver writes, at a library step `tstp`, the Matsubara component at
`MATSUBARA` and otherwise the retarded row `(tstp, m)`, `m = 0..=tstp`, the
lesser column `(m, tstp)` and the left-mixing row `(tstp, tau)`; the
library reconstructs the other elements from the adjoint relations. The
components of `(2B)` are formed by the self-written kernels of
`crate::kernels` (`p4-cases.md`), which transcribe the element reads of
the library's `bubble1` and `bubble2` (the building blocks of
`chain_2b`) and agree with them to every digit on random functions:

* the bubble of the opposite spin, written at the element `(a, b)`,
  `P_{a b} = -i G_{a' b'}(t, t') G_{b' a'}(t', t)`: `bubble1` over the
  pairs `(a, b; a', b')` with the weight `-1`, the partner line read
  swapped as `B[b2, b1]`;
* the screened interaction `W_{a b} = S_{a b} \odot P_{a b}` with the
  vertex function `S_{a b}(t_1, t_2) = U_i(t_1) U_j(t_2)` (`hadamard`);
* the self-energy `Sigma^{(2)}_{a b} = i G_{a b} W_{a b}`: `bubble2` over
  the pairs `(a, b; a, b)`.

On the Matsubara axis, with `a = (i, sigma)`, `b = (j, sigma)` and the
initial couplings `U_i`, `U_j` (the state `t <= 0`):

```
Sigma^{(2)M}_{a b}(tau) = U_i U_j G^M_{a b}(tau) G^M_{a' b'}(tau) G^M_{b' a'}(beta - tau).   (M)
```

the sign that gives the Hubbard atom at half filling
`Sigma^{(2)}(i omega) = U^2 / (4 i omega)`, that is `Sigma^{(2)M}(tau) = -U^2 / 8`
with `G^M = -1/2` (checked numerically on the free atom at `mu = U/2`).
The lmix row and the real-time rows follow the kernels element by
element; only the stored column elements of `G` enter. The couplings sit
at the two ends of the diagram, so a `U(t)` drive enters the lmix and
Matsubara components through the initial value and the real-time rows
through `U_i(t) U_j(t')` (`chain_2b` uses `U(t)` at both ends; the two
agree for a constant `U`).

## 4. Observables on a correlated trajectory

The densities are read from `rho(t) = i G^<(t, t)` as at HF. The total
energy is the Galitskii-Migdal formula with the two pieces of the
self-energy,

```
E_pot(t) = 1/2 Re Tr[ Sigma^H rho ] + E_corr(t),   E_corr = 1/2 Re Tr[ (Sigma^{(2)} * G)^< (t, t) ],
E_tot = E_kin + E_pot,   E_kin = Tr[h_phys rho],
```

with the correlation term from the library's `correlation_energy` applied
to the two-time `Sigma^{(2)}`.

*Double occupancy.* The determinant rule of `docs/theory/hf.md` section 5
(`d_i = n_{i up} n_{i down} - |rho_{(i up)(i down)}|^2`) is Wick's theorem
for a determinant state: it is the double occupancy for the Hartree-Fock
approximation and for a free trajectory only. On a correlated trajectory
the site-resolved double occupancy is not available from `G^<(t, t)`
alone. What is available is the sum over the sites, and only when the
instantaneous interaction is a uniform Hubbard `U` with `U(t) != 0` and
no other interaction: then `E_U = U sum_i d_i` exactly, `E_U` is the
potential energy above with every term from the Hubbard channel (the
Hartree term `1/2 Tr[Sigma^H rho]` and the correlation term of
`Sigma^{(2)}`), and

```
sum_i d_i(t) = E_U(t) / U(t).
```

When `U(t) = 0` at that instant (a quench to zero), when the `U_i` are not
all equal, or when a Kanamori coupling is present, the double occupancy
is reported as unavailable (`double_occupancy_total` returns `None`).
With a `V_ij` bond the Hubbard channel of the potential energy is taken
separately, the Hartree term of the on-site couplings alone and the
correlation term with the vertex tagged at the outer time
(`docs/theory/channels.md`), and the rule above holds with that `E_U`.
The cluster and the lattice use the same rule.

## 5. The exact-diagonalization reference

`src/ed/` diagonalizes the spin Hubbard cluster of at most four sites
exactly, with no dependency beyond `std`. The basis is the occupation
number basis of the `2 n_sites` spin-orbitals in the order `a = 2 i + sigma`,
split into sectors of fixed particle number `N` (sizes at most
`C(8, 4) = 70`); the Hamiltonian `K = h - mu + H_U` is real symmetric in
each sector and is diagonalized by a Jacobi rotation. The thermal state is
the grand-canonical trace over the sectors, never the ground state alone:

```
< A > = (1/Z) sum_N sum_{n in N} e^{-beta E^{(N)}_n} < n | A | n >,   Z = sum_N sum_n e^{-beta E^{(N)}_n}.
```

The Green's function on the Matsubara axis couples the neighbouring
sectors (Lehmann representation, `0 < tau < beta`):

```
G_{a b}(tau) = -(1/Z) sum_N sum_{m in N} sum_{n in N+1} e^{-beta E^{(N)}_m} e^{tau (E^{(N)}_m - E^{(N+1)}_n)}
               < m | c_a | n > < n | c^dag_b | m >,
```

with the Jordan-Wigner sign `(-1)^{sum_{c < a} n_c}` of `c_a` in the
occupation basis, and `G_{a b}(0)` the value at `0^+`... at `tau = 0` the
library stores `G^M(0)`; the reference uses the same Lehmann sum at
`tau = 0` and at `tau = beta` the `rho^M = -G^M(beta)` relation (the
density matrix), both checked against `kadanoffbaym::equilibrium::from_ham`
at `U = 0`.

For a quench to a constant Hamiltonian `K_1` at `t = 0` the thermal state
`rho_0` of `K_0` evolves exactly, sector by sector,
`rho(t) = e^{-i K_1 t} rho_0 e^{i K_1 t}`, which gives the densities and
the double occupancies as functions of time for the approximation-error
curves. Drives that are not a quench to a constant Hamiltonian are not
covered by the reference.

## 6. Implementation notes

`src/sigma/born2.rs` implements `SelfEnergy` for a `SecondBorn` that holds
the cluster and nothing else; there is no inner (VIE2) solve, so `reset`
is empty and no inner error exists.

- `matsubara`: `Sigma^{(2)M}` of `(M)` into the Matsubara component of
  `sigma`, and `Sigma^H[rho^M]` into the Matsubara slot of `h_eff` (the
  couplings of the initial state).
- `start`, `step`: the rows of `sigma` of section 3 and `Sigma^H` of the
  step into `h_eff`, as for `HartreeFock`; `h_eff` is reset by the driver
  at exactly those blocks (`docs/theory/hf.md`, section 6).
- The kernel is the minimal on-site version: the pointwise products of
  section 3 over the pairs `(a, b)` of the same spin, with the on-site
  couplings at the ends. P4 generalizes it into `kernels/` (the pairwise
  contraction of arbitrary contour functions and the accumulation by
  step); the migration of this call is checked in the P5 acceptance.
- Cost: `O(n^2)` products per element of the row (`n` the number of
  site-orbitals, the pairs `(a, b)` with both spins), `O(n^2 nt)` per
  step.

## 7. Points for the reviewer

1. The approximation is Hartree plus the second-order term, not the
   second-order term alone: alone it is not `Phi`-derivable and does not
   conserve `N` or `E` (section 2).
2. The sign of the Matsubara component, `(M)`: the opposite-spin line
   enters with the reversed argument (section 3), fixed by the atomic
   limit and by the composition of the library's bubbles.
3. `U` at the Matsubara end of the lmix component is the initial value
   `U(t <= 0)`, not `U(t)` (section 3).
4. The double-occupancy rule of section 4: only the sum, only for a
   uniform instantaneous `U != 0` without other interactions, otherwise
   unavailable.
5. The exact-diagonalization reference covers a quench to a constant
   Hamiltonian in real time; other drives have no exact reference
   (section 5).

## 8. The Zeeman field (V9)

With a Zeeman field (`hf.md`, section 1) `G_up` differs from `G_down`:
the element `(2B)` is evaluated as written, the opposite-spin lines of
the bubble under the spin-diagonal external ones, and the mixed form
corrected in P6 stays wrong. The Hartree term `U_i n_{i -sigma}` and the
second order are spin-resolved by construction; at zero coupling the
approximation is the free propagation and after an interaction quench
the particle number and the energy are conserved as without the field
(Z3 to Z5 of `tests/zeeman.rs`: the error of the site-spin densities
against the exact diagonalization starts at `U^3`).
