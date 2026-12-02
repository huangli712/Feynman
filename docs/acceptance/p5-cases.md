# P5 acceptance case table: the cluster GW approximation

Scope of the stage (PLAN.md, P5): `src/sigma/gw.rs` (the polarization by
the pairwise contraction kernel, the susceptibility by the VIE2 of the
library, the screened interaction and the self-energy by the kernels),
`docs/theory/gw.md`, the golden standard of the quick profile, the
development script against KadanoffBaym (`scripts/chain-gw-vs-kb`), the
approximation-error tables (report only) and the migration regression of
P3 (section 4). Theory: `docs/theory/gw.md`.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
debug build, quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated; the release profile (`nt = 40`, `ntau = 64`)
passes the same assertions. The measured values are printed by the tests
under `--nocapture`.

## 1. Unit tests: `src/sigma/gw.rs`

| Case | Check | Measured | Threshold |
|---|---|---|---|
| U1 | `susceptibility_satisfies_its_equation`: `chi + F * chi = P` on every stored element after the Matsubara, the start-up and the propagation entries, in the convention of the solver (`vie2_residual` of the driver: the partial kernels of the library, the retarded propagation rows in the right-action form); `chi^R(t, t) = P^R(t, t)` | mat 1.1e-16, ret 1.7e-18, less 1.7e-16, lmix 1.1e-16 | 1e-9 |
| U2 | `weak_coupling_expansion`, `weak_coupling_expansion_spin_asymmetric`: fixed spin-diagonal input (spin-independent and spin-dependent hopping), pure on-site `U`; `S(U) - 4 S(U/2)` scales as `U^4` (no `U^3` term) and `S_GW - S_2B` scales as `U^4` (the `U^2` coefficient is the second Born one) | ratios 16.6 (`S(U) - 4 S(U/2)`: 2.3e-4, 1.4e-5); `S_GW - S_2B`: 3.1e-4, 1.9e-5, 1.2e-6 (ratios 16.5, 16.1), on the spin-asymmetric input 1.3e-4, 8.0e-6, 5.0e-6 (16.3, 16.1) | 12..20; `e(U/2) < e(U)/10` |
| U3 | `vertex_matrices`, `kernels_carry_the_vertex_at_the_arguments` (`ladder.rs`): the vertex matrices at the steps and the initial values; `F = s Q V` with the vertex at the second argument and `F^cc = s V Q` at the first argument of every block, under a time-dependent `U`, both signs and both vertices; `W = V X V` at the two arguments | exact | - |
| U4 | `rejects_non_local_bonds`: a `V_ij` bond is rejected by `GW::new` | panics | - |

*Residual of the susceptibility.* The residual is measured with
`vie2_residual` of the driver, the convention of the solver (P1). With
the library's full `convolution` instead, the retarded and lesser
equations show residuals of about `4e-10` on the one-step start-up
blocks: the full kernel takes the diagonal lesser block directly
(`diagcc = false`) while the solver applies the start-up substitution
(`diagcc = true` for `tstp <= 2k + 2`), the convention difference of
`p1-cases.md`; a solution exact in the solver's convention is not exact
in the other unless the diagonal lesser blocks are anti-Hermitian.

## 2. Integration tests: `tests/gw.rs`

| Case | Configuration | Check | Measured (order 2 / order 4) | Threshold |
|---|---|---|---|---|
| Z | dimer, `U = 0`, `mu = 0.7` | the run is the free solution (1e-15); `G^M` and `rho^M` against the exact thermal state; the real-time densities stay at equilibrium | `G^M`, `rho^M`: 3.7e-12; `n(t)`: 1.8e-4 / 5.3e-7 | 1e-9; 1e-3 / 1e-5 |
| C | dimer quench `U: 0 -> 2`, `mu = 1` | the particle number and the total energy after the quench | `|dN|/N` 2.2e-4 / 1.7e-6, `|dE|/N` 3.7e-4 / 1.8e-6 | 5e-3 |
| W | dimer, `mu = 1.3`, `U = 0.05`, `0.1` | the correlated density correction `(n_GW - n_HF)/U^2` carries the second Born coefficient | GW -0.1351 / -0.1233 against 2B -0.1348 / -0.1232 (0.2%, 0.04%) | 5%, 2% |
| E (report) | dimer quench, atom quench; the equilibrium dimer at `U = 0.5, 1, 2, 3` | the approximation-error tables against the exact real-time evolution and the exact thermal state (`docs/acceptance/approximation-error/p5/`) | worst `|n_approx - n_exact|` over the quenches 2.6e-6 | - |
| G | dimer quench, order 4, the quick grid | the golden standard `tests/golden/p5-gw-chain-quench.txt` | 0 | 1e-12 |

The equilibrium table stops at `U = 3`: at `U = 4` the self-consistent
Matsubara loop does not converge (500 iterations, error 1.6). The
half-filled Hubbard atom has the RPA pole of the susceptibility at
`U^2 P^2 = 1` with `P = 1/4`, that is `U = 4`; the dimer at half filling is
close to it. This is the intrinsic instability of the GW resummation at
strong coupling, not a defect of the implementation.

## 3. Comparison with `chain_gw` (report only)

`cargo run --release` in `scripts/chain-gw-vs-kb`: the two-site chain at
`MuChem = 0`, `U = 1` and `U = 2`, the quick grid, solver order 4, the
alignment of the chemical potential as in P3 (`mu = MuChem + U n_bar`,
`n_bar = 1/2`).

| `U` | site densities (per spin) | energies (both spins) |
|---|---|---|
| 1 | 2.0e-7 | 4.1e-2 |
| 2 | 1.6e-6 | 2.4e-1 |

The two conventions differ at order `U^3` (`docs/theory/gw.md`, section
3); the densities at half filling are fixed by the particle-hole symmetry
and agree, the energies carry the difference. Not an acceptance
criterion (PLAN.md, 4.3).

## 4. Migration regression of P3: the second Born on the kernels

The second Born approximation runs on the kernels since P4
(`docs/acceptance/p4-cases.md`): the P3 acceptance suite passes with the
golden file `tests/golden/p3-2b-chain-quench.txt` unchanged (6 passed, 1
ignored in the quick profile), and the kernel agrees with the
composition of the library's bubbles to every digit (`U6` of P4). The
vertex function of `born2.rs` is built on a block contour of the block
size since this stage (the grid contour of the tests carries 4 x 4
blocks regardless of the cluster; a three-site cluster would have read
the vertex wrong).

## 5. Peak memory

The GW run of the release profile (dimer, `d = 4`, `nt = 40`,
`ntau = 64`, order 4, one thread) peaks at 14.6 MB of resident memory in
2.1 s on an Intel Core Ultra 5 125H (18 logical cores, 30 GB), the test
framework included; recorded in `PLAN.md`, 6.4. The workspace holds five
bosonic `d x d` contours (`P`, `F`, `F^cc`, `chi`, `delta W`) next to the
driver's `G` and `Sigma`.
