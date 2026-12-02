# P7 acceptance case table: the non-local density-density vertex

Scope of the stage (PLAN.md, P7): `src/model/vertex.rs` (the vertex
matrix of the on-site `U` and the non-local `V_ij`, the Hartree-Fock block
of the vertex), the approximations HF, 2B and GW contracting through it
(`docs/theory/vertex.md`), the second-order exchange kernel
`src/kernels/exchange.rs`, the integration tests `tests/vertex.rs`, the
golden standard of the quick profile, and the measured row of PLAN.md
6.4. The non-local T-matrix channels are deferred (section 5 of the
theory document); TPP and TPH keep rejecting a `V_ij` bond.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
debug build, quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated; the release profile (`nt = 40`, `ntau = 64`)
passes the same assertions. The measured values are printed by the tests
under `--nocapture`.

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `model/vertex.rs` | the vertex matrix: `U_i` between opposite spins on a site-orbital, zero on the diagonal and between equal spins of a site-orbital, `V_ij` between every spin pair of two bonded site-orbitals; the Matsubara slot takes the initial values, the step `0` the driven ones | exact | - |
| U2 | `model/vertex.rs` | `hartree_fock` equals the eq. (HF) of `hf.md` on a dimer with `U` and `V` (the Hartree term `U n_{i,-sigma} + V n_j`, the Fock term `-V rho` off the diagonal), and the Wick expansion of the interaction energy `1/2 Tr[Sigma^HF rho]` | 1e-14 | 1e-13 |
| U3 | `kernels/exchange.rs` | `exchange_step` against the naive loop over the pairs on random `3 x 3` and `4 x 4` complex two-time functions (Matsubara, start-up, propagation steps, off-diagonal elements, accumulation) with random real vertex matrices | 1e-14 | 1e-13 |
| U4 | `sigma/born2.rs` | on-site reduction: with `V_ij = 0` the second Born through the vertex reproduces the arithmetic of P3 (`S` elementwise, the opposite-spin bubble) elementwise on a random input | 1e-14 | 1e-12 |
| U5 | `sigma/born2.rs` | weak-coupling scaling at fixed input with a non-local vertex: `Sigma^{(2)}` scales as `s^2` under `V -> s V`, `U -> s U`; the exchange term is non-zero off the diagonal and vanishes with `V_ij = 0` | 1e-13 | 1e-10 |
| U6 | `sigma/gw.rs` | on-site reduction: the susceptibility and `W = V chi V` through the vertex matrix equal the spin-flip matrix of P5 | 1e-14 | 1e-12 |
| U7 | `sigma/tpp.rs`, `tph.rs` | a `V_ij` bond is rejected (deferred channel) | panics | - |

## 2. Integration tests: `tests/vertex.rs`

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| R0 | the golden cases of P3 and P5 (`U` only): the dimer quench `U: 0 -> 2`, `mu = 1` | the goldens `p3-2b-chain-quench`, `p5-gw-chain-quench` are reproduced through the vertex; HF on the dimer of P2 reproduces its densities | to measure | 1e-12 |
| S | dimer, `U = 0`, `V = 0.5`, hopping `t = 1`, `mu = 1`, no drive | the undriven state is stationary: `N(t)`, `E_tot(t)` and the site densities stay at their Matsubara values (2B and GW) | to measure | to calibrate |
| C | dimer, `U = 0`, `V: 0.2 -> 1.0` at `t = 0`, hopping `t = 1`, `mu = 1` (the Fock term is active: `rho` has inter-site elements) | the particle number and the total energy after the quench are conserved (HF, 2B, GW, order 2 and order 4) | to measure | to calibrate |
| C' | dimer, `U = 1`, `V: 0 -> 0.6` at `t = 0` | as C with both couplings | to measure | to calibrate |
| W | 2B, dimer, fixed `G` | the dynamical self-energy scales as the square of the coupling with `U` and `V` scaled together | to measure | 1e-10 |
| G | dimer quench `V: 0 -> 0.5`, `U = 0.5`, `mu = 1`, order 4, the quick grid | the golden standard `tests/golden/p7-2v-chain-quench.txt` | 0 | 1e-12 |
| P | GW, dimer, the quick grid | the peak resident memory and the wall time of the run with `U` and `V` (PLAN.md 6.4) | to measure | report |

## 3. Notes

- The comparison at `V = 0` runs the approximations through the vertex
  matrix; the arithmetic differs from P3 and P5 by the two matrix
  multiplications against the elementwise `S`, so the tolerance is
  `10^-12` (not bitwise), as PLAN.md allows.
- The conservation and stationarity thresholds of cases S, C and C' are
  calibrated in this stage and frozen here (quick and release).
