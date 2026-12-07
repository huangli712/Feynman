# P8 acceptance case table: the multi-orbital Kanamori interaction

Scope of the stage (PLAN.md, P8): the Kanamori vertex of a cluster
(`docs/theory/kanamori.md`), the Hartree-Fock and second Born derived from
it (`src/model/kanamori.rs`, `src/kernels/sunset.rs`,
`src/sigma/kanamori.rs`), the exact-diagonalization reference of the
Kanamori cluster (`src/ed/kanamori.rs`), the `[kanamori]` table, the
integration tests `tests/kanamori.rs`, the golden standard of
the quick profile, the approximation error curves against the exact
diagonalization and the measured row of PLAN.md 6.4. The GW, TPP and TPH
channels of the Kanamori vertex (section 6 of the theory document) are
delivered by the follow-up of 2026-12-03: `tests/kanamori_ladder.rs`,
section 4. Every approximation defined for the density-density vertex
still rejects a cluster with a non-zero `U'` or `J`.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (optimized since 2026-12-03,
`[profile.dev] opt-level = 3`; the values below are unchanged to the
printed digits against the unoptimized build), quick profile (`nt = 20`,
`ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated; the release profile (`nt = 40`, `ntau = 64`)
passes the same assertions with its own frozen thresholds. The measured
values are printed by the tests under `--nocapture`. The Matsubara loop
of every run uses the Anderson acceleration of the harness
(`anderson = 5`, `mix = 0.5`); the linear mixing alone cannot hold the
spin-symmetric Hartree-Fock solution of the isolated atom, which is a
saddle of the self-consistency map (section 3).

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `model/kanamori.rs` | the tuple list of the vertex: a single orbital holds the Hubbard tuples only (`U` between the opposite spins of the orbital, the four images each); two orbitals with `J = 0` hold the density tuples of `W` only; the spin-flip and the pair-hopping tuples appear with `J != 0` with the signs of the theory document; a pair of orbitals takes the averages of `U'` and `J`; a driven coupling is at its initial value in the Matsubara slot and driven at the real-time steps | exact | - |
| U2 | `kernels/sunset.rs` | `sunset_step` against the naive loop through the element accessors of the library, by the Langreth rules of `docs/theory/kanamori.md` section 4 (the lesser at `(t_1, t_2)` as the adjoint of the stored one), on the free `G` of a random hermitian `3 x 3` and `4 x 4` Hamiltonian (Matsubara, start-up, propagation steps, off-diagonal elements, accumulation) with every tuple and random values (some zero); all values zero leave a non-zero destination untouched | < 1e-13 | 1e-13 |
| U3 | `sigma/kanamori.rs` | single orbital: `KanamoriHartreeFock` equals `HartreeFock` (block) and `KanamoriSecondBorn` equals `SecondBorn` elementwise (Matsubara, start-up and propagation steps) on the free `G` of a dimer | 0.0 / 2.8e-16 | 1e-12 |
| U4 | `sigma/kanamori.rs` | `J = 0`: `KanamoriSecondBorn` on a cluster with `U'` between two orbitals of a site equals `SecondBorn` on the cluster whose `V_ij` bond between the two orbitals carries `U'` | 4.4e-16 / 1.9e-16 | 1e-12 |
| U5 | `sigma/kanamori.rs` | weak-coupling scaling at fixed input: `Sigma^{(2)}` scales as `s^2` under `(U, U', J) -> s (U, U', J)`; the spin flip alone contributes (`J = 0.05`, no `U` and `U'`) | passes | 1e-10 |
| U6 | `sigma/kanamori.rs`, `tpp.rs`, `tph.rs` | `HartreeFock`, `SecondBorn`, `GW`, `TMatrixPP` and `TMatrixPH`, defined for the density-density vertex, reject a cluster with a non-zero `U'` or `J` (the GW, TPP and TPH of the Kanamori vertex are `KanamoriGW`, `KanamoriTPP` and `KanamoriTPH`, section 4; HF and 2B go through `KanamoriHartreeFock` and `KanamoriSecondBorn`) | panics | - |
| U7 | `ed/kanamori.rs` | two electrons in two orbitals of one site: the eigenvalues of `K` are `U' - J` (threefold), `U' + J`, `U + J`, `U - J`; with `U' = J = 0` and one orbital per site the sector matrices equal those of `HubbardModel`; the bare vertex tuples as an operator reproduce the Hamiltonian of the physical form in every sector | exact; 2.2e-16; 6.2e-15 / 1.4e-14 | 1e-12 |
| U8 | `config/cluster.rs`, `config/typed.rs`, `tests/cli.rs` | the `[kanamori]` table: the keys of `[cluster]` and the lists `up` and `j` (optional, per site-orbital, default zero) with the drive targets `up.i` and `j.i`; the length diagnostics of the two lists; `[cluster]` rejects the two lists and the two targets | exact | - |
| U9 | `driver/anderson.rs` | the Anderson accelerator of the Matsubara loop: an affine fixed point is reached in at most `memory` iterations, a zero residual is returned untouched, `anderson = 0` reproduces the linear mixing exactly, the memory keeps the last `memory` iterates, and a nonlinear map with the spin-mode gains of the Kanamori atom (`-4.9` and `2.7`) converges where the linear mixing diverges | passes | - |
| U10 | `model/kanamori.rs` | `hartree_fock_carries_the_hund_coupling`: with same-spin coherence elements between the orbitals of a site the Hartree-Fock block carries the Fock term `-(U' - J) rho` and the Hund term `J (rho + rho^dag)` of the spin flip and the pair hopping (section 3 of the theory document); the opposite-spin elements vanish | < 1e-14 | 1e-14 |

## 2. Integration tests: `tests/kanamori.rs`

The drifts are per particle, `|dN|/N` from `N^M` over `[0, tmax]`,
`|dE|/N` of the total energy from the step after the drive and `|drho|`
the largest change of a spin-orbital density; the thresholds are frozen
per profile.

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| R1 | the golden case of P3 (`U` only, one orbital per site): the dimer quench `U: 0 -> 2`, `mu = 1`, order 4, the quick grid | the golden `p3-2b-chain-quench` is reproduced through `KanamoriSecondBorn` | 6.2e-15 | 1e-12 |
| R2 | `J = 0`: one site with two orbitals, `U = 1`, `U' = 0.6`, hopping `t = 0` (the atom) and the dimer of two such sites with `t = 1`, `mu = 1.5`, no drive, a short grid | the trajectory of `KanamoriSecondBorn` equals that of `SecondBorn` on the cluster with the `V_ij` bond `U'` between the two orbitals of every site (`N`, `E_tot`, the densities at every step); the same for `KanamoriHartreeFock` against `HartreeFock` | 2B 8.7e-15 / 2.7e-15, HF 3.3e-15 / 2.2e-15 | 1e-12 |
| K1 | the Kanamori dimer with `U = U' = J = 0`, a short grid | `KanamoriHartreeFock` and `KanamoriSecondBorn` are the free propagation: `G` equals the run of the vanishing self-energy component by component, the instantaneous and the two-time self-energies vanish | 0.0 | 1e-13 (`G`), 1e-15 (`Sigma`) |
| K2 | the two-orbital dimer with `U' = J = 0` on the quench `U: 0 -> 2` at `mu = 1` (the golden case of P3), a short grid, against the single-orbital Hubbard dimer | the two orbitals are independent Hubbard chains: `G` orbital by orbital, `N`, `E_kin`, `E_pot`, `E_tot` per orbital, and the elements between the two orbitals vanish, under HF and 2B | HF 0.0 / 4.4e-16, 2B 3.3e-16 / 2.2e-15 | 1e-12 |
| K3 | the dimer at `mu = 1`: `U` alone, `U'` alone, `J` alone and `(U, U', J) = (2, 1.2, 0.3)` scaled by `x` in `{0.05, 0.025}`, equilibrium on a short grid | the second-order coefficients of the second Born against the exact diagonalization: `(N_2B - N_HF) / x^2` and `(E_int/site_2B - E_int/site_HF) / x^2` agree with the exact ones at `x = 0.025` (both correct to second order); the Hartree-Fock block is the Hartree field of the densities | table below; Hartree field 1.4e-17 | 10 percent of the exact coefficient; 1e-12 |
| K4 | the dimer, `(U, U', J) = (1, 0.75, 0.125)`, `mu_ph +- delta` with `delta` in `{0.2, 0.4}` | particle-hole symmetry about `mu_ph = (U + 2 U' - J) / 2`: the densities at `mu_ph + delta` and `mu_ph - delta` add up to one spin-orbital by spin-orbital, which pins the relative sign of the spin flip and the pair hopping | 2.2e-16, 4.4e-16 | 1e-11 |
| S | the Kanamori atom (one site, two orbitals, `U = 2`, `U' = 1.2`, `J = 0.3`, `mu = 1.5`) and the Kanamori dimer (two such sites, `t = 1`), no drive | stationary under `KanamoriHartreeFock` and `KanamoriSecondBorn`: `N(t)`, `E_tot(t)` and the spin-orbital densities stay at their Matsubara values | table below | quick `5e-3` (order 2), `2e-3` (order 4); release `1e-2`, `5e-4` |
| C | the Kanamori dimer, `J: 0.1 -> 0.5` at `t = 0`; the Kanamori dimer, `U': 0.6 -> 1.2` at `t = 0` (`J = 0.3`) | the particle number and the total energy after the quench are conserved by `KanamoriSecondBorn` (order 2 and order 4) | table below | as S |
| W | the Kanamori atom at the particle-hole symmetric point, `s (U, U', J)` with `(U, U', J) = (2, 1.2, 0.3)`, `s` in `{0.2, 0.1, 0.05}`, order 2 | `N = 2` at any coupling, and the correlated energy correction `E_tot_2B - E_tot_HF` scales as `s^2`: the coefficients of the two smallest `s` agree | `dE / s^2` = -2.82, -3.58, -3.89 | 10 percent |
| E | the Kanamori atom and the Kanamori dimer at half filling, `U' = U - 2 J`, `J = U / 8`, `U` in `{0.5, 1, 2, 3}`, `beta = 5`, order 2, the equilibrium alone | the approximation error curves against the exact diagonalization: the spin-orbital densities, the interaction energy per site and `G^M_{00}(beta / 2)`, delivered to `docs/acceptance/approximation-error/p8/` | report | report |
| G | the Kanamori atom, quench `J: 0.1 -> 0.5` at `t = 0`, `U = 2`, `U' = 1.2`, `mu = 1.5`, 2B, order 4, the quick grid | the golden standard `tests/golden/p8-kanamori-atom-quench.txt`; the run converges in the release profile too | 0.0 | 1e-12 |
| P | the undriven Kanamori dimer, 2B, the release grid, order 4 | the wall time and the peak resident memory of the run (PLAN.md 6.4), stationary within the threshold of case S | 7.5 s, 24.5 MB | report |

### 2.1 Case K3: the second-order coefficients (quick)

`dN / x^2` and `dE_int / site / x^2` beyond Hartree-Fock, the second Born
against the exact diagonalization:

| coupling set | `x` | `dN / x^2`: 2B | ED | `dE_int / x^2`: 2B | ED |
|---|---|---|---|---|---|
| `U` | 0.05 | -0.09772 | -0.09602 | -0.11601 | -0.11433 |
| `U` | 0.025 | -0.12662 | -0.12537 | -0.11343 | -0.11247 |
| `U'` | 0.05 | -0.09669 | -0.09230 | -0.23683 | -0.23359 |
| `U'` | 0.025 | -0.19547 | -0.19262 | -0.23212 | -0.23022 |
| `J` | 0.05 | -0.66336 | -0.63981 | -0.29363 | -0.28069 |
| `J` | 0.025 | -0.56867 | -0.55804 | -0.31346 | -0.30598 |
| all | 0.05 | +0.09652 | +0.07567 | -0.74715 | -0.70457 |
| all | 0.025 | -0.29685 | -0.29584 | -0.76197 | -0.73645 |

At `x = 0.025` the second Born and the exact coefficients agree to
0.3-1.9 percent (`dN`) and 0.8-3.5 percent (`dE_int`); the difference
shrinks with `x` (third order). The Hartree-Fock block equals the Hartree
field `U n_{-sigma} + (U' - J) sum_{sigma} n + U' sum_{-sigma} n` of the
densities to `1.4e-17`.

### 2.2 Cases S and C: the drifts

| Case | order | cluster / quench | quick: `dN`, `dE` (`d rho`) | release: `dN`, `dE` (`d rho`) |
|---|---|---|---|---|
| S (2B) | 2 | atom | 1.8e-4, 1.2e-3 (3.4e-4) | 1.9e-4, 1.0e-3 (1.3e-4) |
| S (2B) | 2 | dimer | 2.4e-4, 1.1e-3 (3.2e-4) | 4.1e-4, 2.3e-3 (2.7e-4) |
| S (2B) | 4 | atom | 1.0e-5, 3.9e-4 (6.0e-5) | 4.6e-6, 2.7e-5 (3.0e-6) |
| S (2B) | 4 | dimer | 1.0e-5, 4.8e-4 (5.6e-5) | 1.4e-5, 9.8e-5 (1.1e-5) |
| S (HF) | 2 | atom / dimer | 3.0e-9, 4.8e-9 / 4.6e-6, 4.6e-6 | 7.3e-9, 1.2e-8 / 1.1e-5, 1.1e-5 |
| S (HF) | 4 | atom / dimer | 1.8e-14, 2.9e-14 / 1.8e-9, 2.3e-9 | 5.4e-14, 8.6e-14 / 5.8e-9, 7.5e-9 |
| C (2B) | 2 | `J` / `U'` | 2.5e-4, 1.2e-3 / 2.4e-4, 1.2e-3 | 3.6e-4, 2.3e-3 / 4.1e-4, 2.4e-3 |
| C (2B) | 4 | `J` / `U'` | 1.1e-5, 4.8e-4 / 9.5e-6, 2.7e-4 | 1.5e-5, 1.0e-4 / 1.3e-5, 1.1e-4 |

The particle number converges with the order of the scheme (`2e-4` to
`1e-5`). In the quick profile the energy drift at the order 4 is limited
by the Matsubara grid: on the quench of `J` it is `4.8e-4`, `8.3e-5` and
`6.7e-5` at `ntau = 24`, `48` and `96` (order 4), and on the quench of
`U'` with `J = 0` `3.0e-4`, `7.9e-5` and `6.5e-5`, the particle number
unchanged; the drift sits in the Matsubara integral of the correlation
energy at the frequencies `U + U'` of the couplings (`beta (U + U') = 16`
on `24` intervals). The release profile (`ntau = 64`) is free of it
(`1.0e-4` and `1.1e-4`).

### 2.3 Case E: the error curves

`docs/acceptance/approximation-error/p8/atom-equilibrium-vs-U.txt` and
`dimer-equilibrium-vs-U.txt`. At `U = 2` the interaction energy per site
of the atom is `1.288` exactly, `2.375` in Hartree-Fock and `1.476` in
the second Born (`+15` percent), that of the dimer `1.858`, `2.375` and
`1.761` (`-5` percent); the densities stay at half filling (the
particle-hole symmetric point) in every approximation, and the
Hartree-Fock run holds the spin-symmetric solution through the
acceleration.

## 3. Notes

- The single-orbital reduction (R1, U3) runs the second Born through the
  tuple list; its arithmetic differs from P3 by the enumeration of the
  PLAN.md allows. The trajectory comparison at `J = 0` (R2) is made for
  HF and 2B; the three ladder channels are compared in section 4 (R1).
  Kanamori vertex and is covered by the vertex-level reduction (U1) only.
- The error curves of case E are report-only (finite coupling against the
  exact diagonalization), as PLAN.md 6.1 prescribes.
- The Matsubara loop of the linear mixing leaves the spin-symmetric
  Hartree-Fock solution of the isolated atom: the self-consistency map of
  the densities has the eigenvalues `{-4.9, +2.7, +0.12, +2.0}` there,
  and the spin-asymmetric modes grow at `1 - mix + mix * 2.7` per
  iteration for every `mix`. With the acceleration (`anderson = 5`) the
  loop reaches the symmetric solution in about 20 iterations on every
  run of this suite, against 50 iterations (the `1 - mix` tail of the
  mixing) on the dimers and no convergence at all on the atom.
- The sunset kernel runs over the `80` tuples of the dimer pairwise
  (`6400` pairs per time point), so the second Born of the Kanamori
  vertex costs about a hundred times the second Born of the
  density-density vertex at the same grid; the measured run of case P
  spends `2.7 s` in the Matsubara stage (28 iterations) and `5 s` in the
  propagation (7-8 corrector iterations per step at `step_tol = 10^-12`).

## 4. The GW, TPP and TPH channels: `tests/kanamori_ladder.rs`

The channels of section 6 of the theory document, delivered on
2026-12-03 (PLAN.md, section 9): `KanamoriGW`, `KanamoriTPP` and
`KanamoriTPH` (`src/sigma/kanamori_ladder.rs`) on the ladder core of
`ladder.rs` with the pair basis of `src/sigma/pairs.rs`, the keys `gw`,
`tpp` and `tph` of `[kanamori]`. The runs use the harness of section 2
(Anderson acceleration, `mix = 0.5`). The suite stays on the Kanamori
atom (one site, two orbitals: 6 particle-particle and 12 particle-hole
pairs) except for the reduction R1, which compares the dimer (12 and 24
pairs) as well: the cost of a ladder grows as the cube of the number of
pairs (section 5). The particle-hole channel is the alternating series
since 2026-12-03 (`tph.md`, section 2): the TPH numbers of this section
are those measured after the correction, and the quench of `J` of case C
starts at `J = 0.15` (next to the pole of the ladder the Matsubara loop
of the order `2` loses stability at `mix = 0.5` for `J = 0.1`, although
a solution exists; the remark at the head of the test file).

### 4.1 Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U11 | `sigma/pairs.rs` | `kanamori_rungs_follow_the_vertex`: the rung `v_[ab],[cd] = vbar_{ab,cd}` of the canonical pairs (`a < b`, `c < d`) reproduces the vertex tuple by tuple, the on-site `U`, the density part, the spin flip `+-J` and the pair hopping each counted once | exact | - |
| U12 | `sigma/kanamori_ladder.rs` | with one orbital per site the three channels equal `GW`, `TMatrixPP` and `TMatrixPH` of the Hubbard cluster on every stored element, for a fixed spin-block-diagonal input | 0.0, 6.2e-17, 0.0 | 1e-12 |
| U13 | `sigma/kanamori_ladder.rs` | at `J = 0` they equal the density-density channels on the atom with the `U'` bond between its two orbitals; with `U' = J = 0` and a hopping between the orbitals they equal those on the same cluster | 0.0, 0.0, 1.1e-16; 0.0, 8.9e-18, 6.7e-16 | 1e-12 |
| U14 | `sigma/kanamori_ladder.rs` | zero couplings give no two-time self-energy (the three channels) | 0.0 | exact |
| U15 | `sigma/kanamori_ladder.rs` | weak coupling at fixed input, `(U, U', J)` scaled by `s`: the particle-particle ladder minus the second Born of the vertex, per `s^2`, at `s = 1, 0.5, 0.25` | 6.5e-3, 3.8e-3, 2.0e-3 | each below 0.8 of the previous |
| U16 | `sigma/kanamori_ladder.rs` | the three channels solve their equations on every stored element (`X + F X = Q`: Matsubara, retarded, lesser and mixed) | GW 8.3e-16; TPP 6.3e-15; TPH 4.4e-16 | 1e-9 |

### 4.2 Integration tests

The drifts are per particle as in section 2, on the grid of the profile,
and the thresholds are those of cases S and C (`5e-3` and `5e-4` at the
order 2, `2e-3` and `1e-4` at the order 4 in the quick profile; `1e-2`,
`1e-3`, `5e-4` and `1e-4` in the release profile). The reductions R1 to
R3 run on a short grid (`nt = 5`, the order 2) and give the same values
in both profiles.

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| R1 | `J = 0`: the atom (`U = 1`, `U' = 0.6`, `mu = 1.5`, no hopping) and the dimer of two such sites (`t = 1`) | the trajectories of `KanamoriGW`, `KanamoriTPP` and `KanamoriTPH` equal those of `GW`, `TMatrixPP` and `TMatrixPH` on the cluster with the `V_ij` bond `U'` between the two orbitals of every site (`N`, `E_tot`, the density matrix at every step) | atom 8.9e-16, 1.6e-15, 6.5e-14; dimer 1.1e-16, 4.9e-17, 2.2e-15 | 1e-12 |
| R2 | `U' = J = 0`: one site with two orbitals and the hopping `t = 1` between them (the Hubbard dimer), `mu = 1.5` | the Kanamori channels equal the density-density channels on the same cluster | 0.0 (the three) | 1e-12 |
| R3 | one orbital per site: the Hubbard dimer (`U = 1`, `mu = 1`) | as R2 | 0.0 (the three) | 1e-12 |
| S | the Kanamori atom, `U = 1`, `U' = 0.6`, `J = 0.3`, `mu = 1.5`, no drive | stationary under the three channels, the orders 2 and 4 | table 4.3 | as S of section 2 |
| C | the Kanamori atom, `J: 0.15 -> 0.5` at `t = 0` (`U = 1`, `U' = 0.6`) and `U': 0.3 -> 0.6` at `t = 0` (`J = 0.3`), `mu = 1.5` | the particle number and the total energy are conserved, the orders 2 and 4 | table 4.3 | as C of section 2 |
| W | the Kanamori atom at the particle-hole symmetric point `mu_ph = (U + 2 U' - J) / 2`, `s (U, U', J)` with `(2, 1.2, 0.3)`, `s` in `{0.05, 0.025}`, the order 2 | `N = 2` at any coupling, and `E_tot - E_tot_HF` scales as `s^2` | `dE / s^2`: GW -3.46, -3.67; TPP -3.52, -3.78; TPH -4.21, -4.09 (relative differences 5.6, 6.8 and 3.0 percent; the second Born of case W: -3.89, -3.58) | 10 percent |
| E | the Kanamori atom at half filling, `U' = U - 2 J`, `J = U / 8`, `U` in `{0.5, 1, 2, 3}`, `beta = 5`, the order 2, the equilibrium alone on a short grid | the densities, the interaction energy per site and `G^M_{00}(beta / 2)` against the exact diagonalization, next to the Hartree-Fock theory and the second Born, written to `docs/acceptance/approximation-error/p8/atom-channels-equilibrium.txt` | table 4.4 | report |

### 4.3 Cases S and C: the drifts

| Case | order | channel | quick: `dN`, `dE` (`d rho`) | release: `dN`, `dE` (`d rho`) |
|---|---|---|---|---|
| S | 2 | GW | 2.9e-6, 3.8e-6 (2.1e-6) | 6.1e-6, 8.6e-6 (5.1e-6) |
| S | 2 | TPP | 2.8e-5, 4.0e-5 (3.9e-5) | 4.0e-5, 4.4e-5 (4.9e-5) |
| S | 2 | TPH | 7.7e-5, 1.2e-4 (9.1e-5) | 7.5e-5, 8.6e-5 (7.7e-5) |
| S | 4 | GW | 3.9e-10, 1.1e-9 (1.9e-9) | 9.3e-9, 1.1e-8 (7.7e-9) |
| S | 4 | TPP | 1.6e-6, 8.3e-7 (1.1e-6) | 2.6e-7, 3.8e-7 (3.7e-7) |
| S | 4 | TPH | 3.5e-7, 9.4e-6 (3.3e-6) | 4.7e-7, 1.2e-6 (6.2e-7) |
| C | 2 | GW | `J`: 9.6e-5, 1.0e-4; `U'`: 1.9e-5, 3.0e-5 | `J`: 1.7e-4, 2.3e-4; `U'`: 1.9e-5, 2.3e-5 |
| C | 2 | TPP | `J`: 6.3e-5, 6.5e-5; `U'`: 1.1e-5, 1.7e-5 | `J`: 7.3e-5, 6.2e-5; `U'`: 1.4e-5, 1.9e-5 |
| C | 2 | TPH | `J`: 1.1e-4, 1.4e-4; `U'`: 2.4e-5, 3.6e-5 | `J`: 1.4e-4, 1.6e-4; `U'`: 2.4e-5, 2.7e-5 |
| C | 4 | GW | `J`: 4.4e-7, 5.4e-6; `U'`: 8.4e-8, 6.9e-7 | `J`: 6.0e-6, 7.9e-6; `U'`: 9.7e-8, 1.2e-7 |
| C | 4 | TPP | `J`: 1.6e-6, 2.6e-7; `U'`: 1.4e-7, 1.9e-7 | `J`: 5.2e-7, 8.4e-7; `U'`: 6.2e-8, 9.6e-8 |
| C | 4 | TPH | `J`: 5.3e-7, 1.1e-5; `U'`: 9.4e-8, 1.1e-6 | `J`: 6.2e-7, 3.9e-7; `U'`: 1.1e-7, 1.6e-7 |

### 4.4 Case E: the channels against the exact diagonalization

The densities are `0.5` in every column (the worst deviation
`1.1e-13`). The interaction energy per site and `G^M_{00}(beta / 2)`:

| `U` | `mu` | `E_int / site`: ED | HF | 2B | GW | TPP | TPH | `G^M_{00}(beta / 2)`: ED | HF | 2B | GW | TPP | TPH |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 0.59375 | 0.435296 | 0.593750 | 0.413041 | 0.429133 | 0.452199 | 0.354582 | -0.407637 | -0.500000 | -0.404360 | -0.411964 | -0.423944 | -0.376342 |
| 1 | 1.1875 | 0.735037 | 1.187500 | 0.762843 | 1.520592 | 0.863241 | 0.610395 | -0.259658 | -0.500000 | -0.321898 | -0.623237 | -0.359356 | -0.271514 |
| 2 | 2.375 | 1.287904 | 2.375000 | 1.475697 | 1.328029 | 1.694434 | 1.141611 | -0.068607 | -0.500000 | -0.240187 | -0.193302 | -0.291530 | -0.178698 |
| 3 | 3.5625 | 1.887800 | 3.562500 | 2.187275 | 2.974356 | 2.526354 | 1.661668 | -0.016073 | -0.500000 | -0.199183 | -0.376647 | -0.255171 | -0.136777 |

The error of `E_int / site` in percent (HF, 2B, GW, TPP, TPH): `+36,
-5.1, -1.4, +3.9, -19` at `U = 0.5`; `+62, +3.8, +107, +17, -17`
at `U = 1`; `+84, +15, +3.1, +32, -11` at `U = 2`; `+89, +16, +58,
+34, -12` at `U = 3`. On the atom the two ladders correct the
Hartree-Fock theory; the particle-hole ladder undershoots and is closer
than the second Born from `U = 2` on, the particle-particle one
overshoots and stays behind from `U = 1` on. GW is the closest at `U = 2` and overshoots
at `U = 3`; its value at `U = 1` sits next to the zero of `1 - P W`
(the RPA pole of the atom), where the Matsubara loop stagnates: the
report-only table runs at `mats_tol = 10^-12` and 1000 iterations for
this point, and the value is not meaningful there. The case is
report-only, as PLAN.md 6.1 prescribes.

## 5. Cost of the channels and the test profile

The Matsubara stage of a ladder carries the run: every self-consistency
iteration solves the Matsubara component of the ladder with the
`NFIXPOINT = 12` preconditioned residual corrections of the library
(`vie2_mat`: 13 frequency-domain solves over the `(2 pcf + 1) ntau`
oversampled frequencies, an `m x m` matrix product and a back
substitution each), so the cost grows as the cube of the number of
pairs `m`. Measured with the release binary and one thread (`U = 2`,
`U' = 1.2`, `J = 0.3`, `mu = 1.5`, no drive; the chains with the hopping
`t = 1`; the inputs are the files of `configs/scale/`), the wall time and
the peak resident memory:

| cluster | channel (pairs) | quick grid, order 2 | release grid, order 4 |
|---|---|---|---|
| atom | GW | 0.7 s, 5.9 MB | 2.8 s, 14.4 MB |
| atom | TPP (6) | 0.7 s, 7.7 MB | 3.0 s, 22.2 MB |
| atom | TPH (12) | 2.4 s, 18.1 MB | 13.5 s, 63.2 MB |
| dimer | GW | 2.1 s, 13.9 MB | 28.4 s, 46.6 MB |
| dimer | TPP (12) | 2.6 s, 21.5 MB | 15.6 s, 76.9 MB |
| dimer | TPH (24) | 14.0 s, 61.9 MB | 102 s, 243 MB |
| four-site chain | TPP (24) | 18.5 s, 75.1 MB | not run |
| four-site chain | TPH (48) | 110 s, 237 MB | not run |

`NFIXPOINT` stays at 12 (the decision of 2026-12-03, PLAN.md, section
9): the corrections were chosen for the accuracy of the Matsubara
component. The quick gate runs the debug profile with
`[profile.dev] opt-level = 3` since the same day: the unoptimized build
is 9 to 20 times slower on the ladders (`tests/kanamori_ladder.rs`: 222
s against 17 s with parallel tests), without a change of the printed
values. The suite itself stays on the atom; the dimer enters R1 only,
and the four-site chains of the table are not part of the tests.
