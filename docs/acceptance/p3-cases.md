# P3 acceptance case table: the second Born approximation and the exact-diagonalization reference

Scope of the stage (PLAN.md, P3): `src/sigma/born2.rs`, `src/ed/`, the
double-occupancy rule (`src/observables`, `src/model`), the golden
standard of the quick profile, the development scripts against
KadanoffBaym (`scripts/chain-2b-vs-kb`, `scripts/ed-vs-nqist`) and the
approximation-error tables (report only). Theory: `docs/theory/born2.md`.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
nQIST `65c3384` (working tree with uncommitted changes in unrelated
files), debug build, quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated; the release profile (`nt = 40`, `ntau = 64`)
passes the same assertions. `pyed` is not installed in the environment
and was not used.

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `src/sigma/born2.rs` | `kernel_matches_the_library_bubbles`: the minimal on-site kernel against the composition `bubble1` (scaled by `-U_i U_j`) and `bubble2` of the library, the building blocks of `chain_2b`, on the free `G` of a random Hermitian Hamiltonian, at `MATSUBARA` and at every step (mat, ret, less, lmix) | 1.1e-16 | 1e-14 |
| U2 | `src/sigma/born2.rs` | `weak_coupling_scaling`: fixed `G`, `Sigma(U/2) = Sigma(U)/4` element by element; a step drive at `t = 0` leaves the Matsubara and lmix components zero; the Hartree term is linear in `U`; `U = 0` gives no self-energy and leaves `h_eff` unchanged | 0 | 1e-13 |
| U3 | `src/sigma/born2.rs` | `rejects_non_local_bonds`: a `V_ij` bond is rejected by `SecondBorn::new` | panics | - |
| U4 | `src/ed/jacobi.rs` | `eigenpairs_reproduce_the_matrix`: `A v = lambda v`, orthonormal vectors, ascending values, with a degenerate pair | < 1e-13 | 1e-13 |
| U5 | `src/ed/basis.rs` | sector sizes and positions; the canonical anticommutation relations on every state of every sector | < 1e-15 | 1e-15 |
| U6 | `src/ed/hubbard.rs` | `free_cluster_matches_from_ham`: at `U = 0` the Lehmann `G(tau)` on the grid and `rho` equal the library's `from_ham` (dimer, `t = 1.3`, `mu = 0.4`) | < 1e-12 | 1e-12 |
| U7 | `src/ed/hubbard.rs` | `hubbard_atom_analytic`: `Z`, `n_up`, `d`, `G(0)`, `G(beta)` of the isolated atom | < 1e-14 | 1e-14 |
| U8 | `src/ed/hubbard.rs` | no quench: the observables stay at the thermal values; any quench: `N(t)` is conserved | < 1e-13 | 1e-13 |
| U9 | `src/observables/density.rs`, `src/model/cluster.rs` | the double-occupancy rule: `E_U / U`, unavailable at `U = 0`; `uniform_hubbard_u` for a uniform nonzero `U` without `V_ij` only | exact | - |

*Calibration of the exact-diagonalization reference against nQIST*
(`scripts/ed-vs-nqist`, report only): `EdReference` of nQIST against
`feynman::ed` on the Hubbard atom (`U = 1.7`, `mu = 0.6`, `beta = 5`)
and on the dimer with `U` on one site (`eps = (0.2, -0.1)`, `t = 1.3`):
`n_{i sigma}`, `d` and `G(tau)` at `tau in {0, 0.37, 1.1, 2.5, beta}`
agree to `6.7e-16` at worst. Run with `cargo run --release` in the
directory of the script.

## 2. Integration tests: `tests/born2.rs`

| Case | Configuration | Check | Measured (order 2 / order 4) | Threshold |
|---|---|---|---|---|
| Z | dimer, `U = 0`, `mu = 0.7`, orders 2 and 4 | **hard criterion**: the second Born run is the free solution (`ZeroSelfEnergy`), every component | 0 / 0 | 1e-15 |
| Z | same | `G^M` and `rho^M` against the exact diagonalization | 3.7e-12 (both orders) | 1e-9 |
| Z | same | the real-time densities against the exact equilibrium ones (the truncation error of the propagation) | 1.8e-4 / 5.3e-7 | 1e-3 / 1e-5 |
| C | quench `U: 0 -> 2` at `t = 0`, `mu = 1` | conserved after the quench: `|dN|/N` | 2.1e-4 / 1.2e-6 | 5e-3 |
| C | same | `|dE|/N`, the total energy | 3.6e-4 / 2.2e-6 | 5e-3 |
| W | static dimer, `mu = 1.3`, `U = 0.05` and `0.1` | the correlated density correction `(n_2B - n_HF) / U^2` is the same at both couplings | -0.1232 / -0.1348 (9 %) | 10 % |
| E | see section 3 | approximation-error tables, report only | - | - |
| G | see section 4 | the golden standard of the quick profile | 0 (same build) | 1e-12 |

Case Z is the hard exact-diagonalization criterion of the stage: with
every coupling at zero the approximation reduces to the free solution and
agrees with the reference. Case W compares with the self-consistent
Hartree-Fock density because the Hartree term shifts the density at
first order in `U`; the correlated correction is second order. The
conservation drifts of case C are the truncation errors of the solver
(the step at `t = 0` costs one order).

## 3. Approximation-error tables (report only)

`docs/acceptance/approximation-error/p3/`, written by
`approximation_error_tables` on a fixed grid (order 4, `nt = 20`,
`ntau = 24`, `beta = 5`), independent of the active profile. Columns:
`case t observable approximation reference difference`.

- `dimer-quench.txt`: the two-site Hubbard quench `U: 0 -> 2`, `mu = 1`;
  `n_i` per site and `d_total = E_U / U` against the exact real-time
  evolution. The site densities stay constant by symmetry (2B against
  exact: 1.6e-6 at `t = 0.5`); the total double occupancy deviates by
  0.4 % at `t = 0.5` and 1.7 % at `t = 1.0`.
- `atom-quench.txt`: the Hubbard atom, `U: 0 -> 1.5`, `mu = 0.5`. The
  occupation-basis observables of the atom are exactly constant in time
  (`K` is diagonal); the second Born run reproduces them to 5e-8.
- `dimer-equilibrium-vs-U.txt`: the static dimer at `mu = 1`, `U` in
  `{0.5, 1, 2, 3, 4}`; `n` and `d_total` against the exact thermal
  state: `d` 0.649 against 0.652 (`U = 0.5`), 0.319 against 0.277
  (`U = 2`), 0.151 against 0.136 (`U = 4`); `n` 1.749 against 1.971 at
  `U = 4`. The approximation tracks the reference at weak coupling and
  fails at strong coupling, as expected (no named exact limit at finite
  `U`; the bare atom is a check of P13).

The double occupancy of a correlated trajectory is `E_U / U`
(`double_occupancy_total` with `Cluster::uniform_hubbard_u`), the sum
over the sites only; the determinant rule of `docs/theory/hf.md` is
Wick's theorem for a determinant state and holds for the Hartree-Fock
approximation and for a free trajectory only.

## 4. Golden standard of the quick profile

`tests/golden/p3-2b-chain-quench.txt`: the two-site chain quench
`U: 0 -> 2` at `t = 0`, `mu = 1`, solver order 4, Matsubara mixing 0.5,
the quick grid. Columns: `t`, `N`, `E_kin`, `E_pot`, `E_tot`,
`Re G^R_00(t, 0)` and `Im G^<_00(t, t)` of the spin-orbital `(0, up)`,
`fmt_g17`. The regression `golden_2b_chain_quench` compares every cell
within `1e-12` (absolute) against the golden of the profile since
2026-12-07: `p3-2b-chain-quench.txt` in the quick profile and
`p3-2b-chain-quench-release.txt` in the release profile (the
`*_converges` case of the release profile no longer exists).
Regeneration: `cargo test --test born2 write_golden_2b_chain_quench -- --ignored`
in the quick profile, only with the consent of the user; the release file
is written by the command of `docs/acceptance/v4-index.md` 1.1.

## 5. Development script against `chain_2b` (report only)

`scripts/chain-2b-vs-kb`: the two-site chain with `U = 2`,
`MuChem = 0` (free density `n_bar = 0.5` per site and spin, so the
chemical potential of Feynman is `1`), `nt = 20`, `ntau = 24`,
`h = 0.05`, `beta = 5`, solver order 4; the KadanoffBaym example
`cargo run --example hubbard -- chain_2b` runs on the same grid with the
settings in `out/chain.toml`. Largest deviation over the 21 steps of the
site densities (per spin): `2.3e-15`; of the energies (both spins):
`2.2e-14`. Run with `cargo run --release` in the directory of the script.
