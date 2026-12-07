# P6 acceptance case table: the T-matrix approximations

Scope of the stage (PLAN.md, P6): `src/sigma/tpp.rs` and
`src/sigma/tph.rs` on the ladder core `src/sigma/ladder.rs` (the
bubble, the ladder equation by the VIE2 of the library, the screened
object and the self-energy by the kernels), `docs/theory/tpp.md` and
`tph.md`, the golden standards of the quick profile, the development
script against KadanoffBaym (`scripts/chain-tpp-vs-kb`), the
approximation-error tables (report only), and the correction of the
spin structure of the second Born (section 5).

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
debug build, quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated; the release profile (`nt = 40`, `ntau = 64`)
passes the same assertions. The measured values are printed by the tests
under `--nocapture`.

*Correction of 2026-12-03.* The particle-hole ladder is the alternating
series since 2026-12-03: its all-plus form entered the third order of the
self-energy with the wrong sign, as the exact Hubbard atom settles
(`docs/theory/tph.md`, section 2; `tests/flex_sign.rs`). The rows U4, U5,
C and E and the golden standard carry the numbers measured after the
correction (487 tests passing in both profiles).

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `tpp.rs` | `t_matrix_satisfies_its_equation`: `T + F * T = Phi` on every stored element, in the convention of the solver (`vie2_residual`); `T^R(t, t) = Phi^R(t, t)` | 5.6e-17 to 1.1e-16 | 1e-9 |
| U2 | `tpp.rs` | `weak_coupling_expansion`: fixed spin-asymmetric input, pure on-site `U`; `|S_tpp - S_2B| / U^3` converges (0.127, 0.138, 0.144 at `U = 0.2, 0.1, 0.05`) and the coefficient is the third order of the ladder formed independently by the full convolution of the library, `S_tpp - S_2B = -U^3 S_3 + O(U^5)` elementwise | residual 8.7e-7 against `|U^3 S_3| = 1.9e-5` (4.6%) | 15% |
| U3 | `tph.rs` | `t_matrix_satisfies_its_equation`: as U1 for the particle-hole ladder | 5.6e-17 | 1e-9 |
| U4 | `tph.rs` | `weak_coupling_expansion`: as U2; the coefficient is the third order of the alternating ladder, `S_3 = -i V (Phi V Phi) V G`, formed independently by the full convolution of the library, and `S_tph - S_2B = U^3 S_3 + O(U^5)` elementwise | 0.185, 0.166, 0.158; residual 9.3e-7 against `|U^3 S_3| = 1.9e-5` (5.0%) | 15% |
| U5 | `tph.rs` | `spin_symmetric_input_is_gw`: on a spin-symmetric input the particle-hole ladder and GW agree at `U^2` and part at `U^3` (the alternating ladder carries a `U^3` term, the all-plus chain of the spin-flip vertex none); `|S_tph - S_GW| / U^3` is a constant | 0.0577 / 0.0576 | 30% |
| U6 | `ladder.rs` | `vertex_matrices`, `kernels_carry_the_vertex_at_the_arguments`: the two vertex matrices; the kernels and the screening carry the vertex at the two time arguments of every block, both signs | exact | - |
| U7 | `kernels/bubble.rs` | `bubble2_lines_step` against the library's `bubble2` with the lines `b1 b2` of `B`, on the random functions of P4 | 0 | 1e-14 |
| U8 | `tpp.rs`, `tph.rs` | a `V_ij` bond is rejected | panics | - |

The `U^3` coefficients of the two ladders have the same sign and nearly
the same size on the inputs of U2 and U4 (`|S_3|` 0.1514 against 0.1502),
the particle-particle and the particle-hole third order of the Hubbard
self-energy. The sign of the particle-hole ladder is the one settled
against the exact atom on 2026-12-03.

## 2. Integration tests: `tests/tpp.rs`, `tests/tph.rs`

| Case | Configuration | Check | Measured TPP / TPH (order 2 / order 4) | Threshold |
|---|---|---|---|---|
| Z | dimer, `U = 0`, `mu = 0.7` | the run is the free solution; `G^M`, `rho^M` against the exact thermal state; the real-time densities stay at equilibrium | `G^M`, `rho^M`: 3.7e-12; `n(t)`: 1.8e-4 / 5.3e-7 (both) | 1e-9; 1e-3 / 1e-5 |
| C | dimer quench `U: 0 -> 2`, `mu = 1` | the particle number and the total energy after the quench | TPP `|dN|/N` 1.5e-4 / 5.2e-6, `|dE|/N` 1.8e-4 / 7.5e-6; TPH 2.8e-4 / 4.3e-6, 4.7e-4 / 7.5e-6 | 5e-3 |
| E (report) | dimer quench, atom quench; the equilibrium dimer at `U = 0.5, 1, 2, 3` | the approximation-error tables against the exact real-time evolution and the exact thermal state (`docs/acceptance/approximation-error/p6/{tpp,tph}/`) | worst `|n_approx - n_exact|` over the quenches: TPP 7.8e-6, TPH 6.4e-6 | - |
| G | dimer quench, order 4, the quick grid | the golden standards `tests/golden/p6-{tpp,tph}-chain-quench.txt` | 0 | 1e-12 |

## 3. Comparison with `chain_tpp` (case K)

`cargo run --release` in `scripts/chain-tpp-vs-kb`: the two-site chain at
`MuChem = 0`, `U = 1` and `U = 2`, the quick grid, solver order 4, the
alignment of the chemical potential as in P3. The matching conditions of
PLAN.md 4.3 hold: the same equations (the pair bubble `Phi = -i G_ij G_ij`
per site and spin, the ladder `(1 + Phi U) T = Phi`, the self-energy
`i [U T U]_ij G_ji`), the same Hamiltonian and effective `mu`, the same
grids and Matsubara methods, both converged to their fixed points.

| `U` | site densities (per spin) | energies (both spins) |
|---|---|---|
| 1 | 2.1e-15 | 5.8e-13 |
| 2 | 2.2e-15 | 2.6e-11 |

Pointwise agreement. There is no `chain_tph` example in the library;
the particle-hole ladder is checked by U4 (the independent expansion)
and U5 (GW on a spin-symmetric input) instead, and since 2026-12-03
against the exact atom by `tests/flex_sign.rs`.

## 4. Peak memory

The release profile (dimer, `d = 4`, `nt = 40`, `ntau = 64`, order 4, one
thread): TPP 14.4 MB in 2.3 s, TPH 14.3 MB in 2.0 s, the test framework
included (Intel Core Ultra 5 125H, 18 logical cores, 30 GB); recorded in
`PLAN.md`, 6.4. Both use the ladder core: five bosonic `d x d` contours
and the VIE2 workspace next to the driver's `G` and `Sigma`.

## 5. Correction of the second Born

Found while fixing the spin structure of the ladders
(`docs/theory/born2.md`, correction of P6): the second Born bubble
carried mixed-spin lines, `G_{a b} G_{b' a'}`, which is the standard
second order only for a spin-symmetric `G`. The standard form, the
particle-hole bubble of the opposite spin, is implemented since this
stage (`born2.rs`, two pair lists) and pinned by the unit test on a
spin-asymmetric input (`gw.rs`: the `U^2` coefficients of GW and 2B agree
to `O(U^4)` on a spin-dependent hopping). The P3 acceptance is
unaffected: the golden file `tests/golden/p3-2b-chain-quench.txt` is
reproduced unchanged (the spin-symmetric dimer), `chain_2b` agrees as
before, and the kernel agrees with the composition of the library's
bubbles to every digit. Two more defects of `born2.rs` found on the way
are fixed: the vertex function and the scratch blocks are built on a
block contour of the block size (the grid contour of the tests carries
4 x 4 blocks regardless of the cluster, which a three-site cluster or the
atom read wrong).
