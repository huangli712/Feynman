# P8 acceptance case table: the multi-orbital Kanamori interaction

Scope of the stage (PLAN.md, P8): the Kanamori vertex of a cluster
(`docs/theory/kanamori.md`), the Hartree-Fock and second Born derived from
it (`src/model/kanamori.rs`, `src/kernels/sunset.rs`,
`src/sigma/kanamori.rs`), the exact-diagonalization reference of the
Kanamori cluster (`src/ed/kanamori.rs`), the `[kanamori]` table, the
integration tests `tests/kanamori.rs`, the golden standard of
the quick profile, the approximation error curves against the exact
diagonalization and the measured row of PLAN.md 6.4. The GW, TPP and TPH
channels of the Kanamori vertex are drafted in section 6 of the theory
document and are not implemented: every approximation defined for the
density-density vertex rejects a cluster with a non-zero `U'` or `J`.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
debug build, quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated; the release profile (`nt = 40`, `ntau = 64`)
passes the same assertions with its own frozen thresholds. The measured
values are printed by the tests under `--nocapture`.

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `model/kanamori.rs` | the tuple list of the vertex: a single orbital holds the Hubbard tuples only (`U` between the opposite spins of the orbital, the four images each); two orbitals with `J = 0` hold the density tuples of `W` only; the spin-flip and the pair-hopping tuples appear with `J != 0` with the signs of the theory document; a pair of orbitals takes the averages of `U'` and `J`; a driven coupling is at its initial value in the Matsubara slot and driven at the real-time steps | exact | - |
| U2 | `kernels/sunset.rs` | `sunset_step` against the naive loop through the element accessors of the library, by the Langreth rules of `docs/theory/kanamori.md` section 4 (the lesser at `(t_1, t_2)` as the adjoint of the stored one), on the free `G` of a random hermitian `3 x 3` and `4 x 4` Hamiltonian (Matsubara, start-up, propagation steps, off-diagonal elements, accumulation) with random tuples and values | < 1e-13 | 1e-13 |
| U3 | `sigma/kanamori.rs` | single orbital: `KanamoriHartreeFock` equals `HartreeFock` (block) and `KanamoriSecondBorn` equals `SecondBorn` elementwise (Matsubara, start-up and propagation steps) on the free `G` of a dimer | to measure | 1e-12 |
| U4 | `sigma/kanamori.rs` | `J = 0`: `KanamoriSecondBorn` on a cluster with `U'` between two orbitals of a site equals `SecondBorn` on the cluster whose `V_ij` bond between the two orbitals carries `U'` | to measure | 1e-12 |
| U5 | `sigma/kanamori.rs` | weak-coupling scaling at fixed input: `Sigma^{(2)}` scales as `s^2` under `(U, U', J) -> s (U, U', J)` | to measure | 1e-10 |
| U6 | `sigma/kanamori.rs` | `HartreeFock`, `SecondBorn`, `GW`, `TMatrixPP` and `TMatrixPH`, defined for the density-density vertex, reject a cluster with a non-zero `U'` or `J` (the GW, TPP and TPH channels of the Kanamori vertex are not delivered; HF and 2B go through `KanamoriHartreeFock` and `KanamoriSecondBorn`) | panics | - |
| U7 | `ed/kanamori.rs` | two electrons in two orbitals of one site: the eigenvalues of `K` are `U' - J` (threefold), `U' + J`, `U + J`, `U - J`; with `U' = J = 0` and one orbital per site the sector matrices equal those of `HubbardModel` | to measure | 1e-12 |
| U8 | `config/cluster.rs`, `config/typed.rs`, `tests/cli.rs` | the `[kanamori]` table: the keys of `[cluster]` and the lists `up` and `j` (optional, per site-orbital, default zero) with the drive targets `up.i` and `j.i`; the length diagnostics of the two lists; `[cluster]` rejects the two lists and the two targets | exact | - |

## 2. Integration tests: `tests/kanamori.rs`

The drifts are per particle, `|dN|/N` from `N^M` over `[0, tmax]` and
`|dE|/N` of the total energy from the step after the drive; the thresholds
are calibrated in this stage and frozen per profile.

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| R1 | the golden case of P3 (`U` only, one orbital per site): the dimer quench `U: 0 -> 2`, `mu = 1`, order 4, the quick grid | the golden `p3-2b-chain-quench` is reproduced through `KanamoriSecondBorn` | to measure | 1e-12 |
| R2 | `J = 0`: one site with two orbitals, `U = 1`, `U' = 0.6`, hopping `t = 0` (the atom) and the dimer of two such sites with `t = 1`, `mu = 1`, no drive | the trajectory of `KanamoriSecondBorn` equals that of `SecondBorn` on the cluster with the `V_ij` bond `U'` between the two orbitals of every site (`N`, `E_tot`, the densities at every step); the same for `KanamoriHartreeFock` against `HartreeFock` | to measure | 1e-12 |
| S | the Kanamori atom (one site, two orbitals, `U = 2`, `U' = 1.2`, `J = 0.3`, `mu = 1.5`) and the Kanamori dimer (two such sites, `t = 1`), no drive | stationary under `KanamoriHartreeFock` and `KanamoriSecondBorn`: `N(t)`, `E_tot(t)` and the site-orbital-spin densities stay at their Matsubara values | to measure | to calibrate |
| C | the Kanamori dimer, `J: 0.1 -> 0.5` at `t = 0`; the Kanamori dimer, `U': 0.6 -> 1.2` at `t = 0` | the particle number and the total energy after the quench are conserved by `KanamoriSecondBorn` (order 2 and order 4) | to measure | to calibrate |
| W | the Kanamori atom, `KanamoriSecondBorn` and `KanamoriHartreeFock`, order 2 | the correlated density correction `n_2B - n_HF` scales as `s^2` under `(U, U', J) -> s (U, U', J)` | to measure | 10 percent |
| E | the Kanamori atom and the Kanamori dimer at half filling, `U' = U - 2 J`, `J = U / 8`, `U` in `{0.5, 1, 2, 3}`, `beta = 5`, order 4, the quick grid | the approximation error curves against the exact diagonalization: the densities, the inter-orbital double occupancies `< n_{m up} n_{m' down} >` and the on-site ones, and `G(tau)` of the Matsubara component, delivered to `docs/acceptance/approximation-error/p8/` | report | report |
| G | the Kanamori atom, quench `J: 0.1 -> 0.5` at `t = 0`, `U = 2`, `U' = 1.2`, `mu = 1.5`, 2B, order 4, the quick grid | the golden standard `tests/golden/p8-kanamori-atom-quench.txt` | to measure | 1e-12 |
| P | the Kanamori dimer, 2B, the release grid (`nt = 40`, `ntau = 64`), order 4 | the peak resident memory and the wall time of the run (PLAN.md 6.4) | to measure | report |

## 3. Notes

- The single-orbital reduction (R1, U3) runs the second Born through the
  tuple list; its arithmetic differs from P3 by the enumeration of the
  antisymmetric images, so the tolerance is `10^-12` (not bitwise), as
  PLAN.md allows. The trajectory comparison at `J = 0` (R2) is made for
  the two channels P8 delivers (HF and 2B); GW is not delivered for the
  Kanamori vertex and is covered by the vertex-level reduction (U1) only.
- The error curves of case E are report-only (finite coupling against the
  exact diagonalization), as PLAN.md 6.1 prescribes.
