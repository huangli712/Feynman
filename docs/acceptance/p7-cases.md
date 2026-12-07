# P7 acceptance case table: the non-local density-density vertex

Scope of the stage (PLAN.md, P7): `src/model/vertex.rs` (the vertex
matrix of the on-site `U` and the non-local `V_ij`, the Hartree-Fock block
of the vertex), the approximations HF, 2B and GW contracting through it
(`docs/theory/vertex.md`), the second-order exchange kernel
`src/kernels/exchange.rs`, the integration tests `tests/vertex.rs`, the
golden standard of the quick profile, and the measured row of PLAN.md
6.4. The non-local T-matrix channels run in the pair basis (section 5
of the theory document; the follow-up of 2026-12-03, PLAN.md section 9).

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (optimized since 2026-12-03,
`[profile.dev] opt-level = 3`; the values below are unchanged to the
printed digits against the unoptimized build), quick profile (`nt = 20`,
`ntau = 24`, `h = 0.05`,
`beta = 5`) unless stated. The release profile (`nt = 40`, `ntau = 64`)
passes the same assertions with its own frozen thresholds (PLAN.md 6.1);
its measured values are listed after the quick ones. The measured values
are printed by the tests under `--nocapture`.

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `model/vertex.rs` | the vertex matrix: `U_i` between opposite spins on a site-orbital, zero on the diagonal and between equal spins of a site-orbital, `V_ij` between every spin pair of two bonded site-orbitals; the Matsubara slot takes the initial values, the step `0` the driven ones | exact | - |
| U2 | `model/vertex.rs` | `hartree_fock` equals the eq. (HF) of `hf.md` on a dimer with `U` and `V` (the Hartree term `U n_{i,-sigma} + V n_j`, the Fock term `-V rho` off the diagonal) for a hermitian `rho`, and the Wick expansion of the interaction energy `1/2 Tr[Sigma^HF rho]`; a non-hermitian `rho` gives the block of its hermitian part | 1e-14 | 1e-13 |
| U3 | `kernels/exchange.rs` | `exchange_step` against the naive loop over the pairs through the element accessors of the library, by the Langreth rules of `docs/theory/vertex.md` section 3 (the lesser at `(t_1, t_2)` as the adjoint of the stored one), on the free `G` of a random hermitian `3 x 3` and `4 x 4` Hamiltonian (Matsubara, start-up, propagation steps, off-diagonal elements, accumulation) with random vertex records; the exchange vanishes elementwise on a spin-block-diagonal `G` | < 1e-13 | 1e-13 |
| U4 | `sigma/born2.rs` | on-site reduction: with `V_ij = 0` the second Born through the vertex reproduces the arithmetic of P3 (`S` elementwise, the opposite-spin bubble) elementwise on a random input | 1e-14 | 1e-12 |
| U5 | `sigma/born2.rs` | weak-coupling scaling at fixed input with a non-local vertex: `Sigma^{(2)}` scales as `s^2` under `V -> s V`, `U -> s U`; the exchange term is non-zero off the diagonal and vanishes with `V_ij = 0` | 1e-13 | 1e-10 |
| U6 | `sigma/gw.rs` | on-site reduction: the susceptibility and `W = V chi V` through the vertex matrix equal the spin-flip matrix of P5 | 1e-14 | 1e-12 |
| U7 | `sigma/pairs.rs` | the pair basis of a cluster with bonds: the pairs that carry a bond in canonical order and their rungs (`rung_diagonal`, `density_vertex`, `rung_pp`, `rung_ph`) against the vertex; the Kanamori rungs of `kanamori.md`, section 6, tuple by tuple (the on-site `U`, the density part, the spin flip and the pair hopping with their signs, each counted once) | exact | - |
| U8 | `sigma/tpp.rs`, `tph.rs` | a `V_ij` bond selects the pair basis and no bond the on-site channel; with a bond of zero the pair-basis ladder reproduces the on-site ladder of P6 on every stored element (Matsubara, start-up and propagation) for a spin-block-diagonal input; the ladder with `U` and `V` solves `T + F T = Phi` in the four components; zero couplings give no self-energy; a cluster with a Kanamori `U'` or `J` is rejected (its channels are the Kanamori ones, `p8-cases.md`, section 4) | 8.9e-18 / 6.7e-16; < 3.4e-16; 0.0; panics | 1e-12; 1e-9; exact; - |
| U9 | `sigma/tpp.rs`, `tph.rs` | weak coupling at fixed input with `U` and `V` scaled by `s`: the ladder minus the second Born (TPP) and minus GW (TPH), per `s^2`, at `s = 1, 0.5, 0.25` (the remainder is of order `s^3`) | TPP `5.6e-3, 3.2e-3, 1.7e-3`; TPH `1.28e-2, 6.2e-3, 3.1e-3` | each below 0.8 of the previous |

## 2. Integration tests: `tests/vertex.rs`

The drifts are per particle; `|dN|/N` from `N^M` over `[0, tmax]`,
`|dE|/N` of the total energy from the step after the drive, `|dn_i|` the
largest drift of a site-spin density from its Matsubara value. The
thresholds are calibrated here and frozen per profile (`stationarity_tolerance`
and `conservation_tolerance` of `tests/vertex.rs`): the order 2 thresholds
are the truncation error of the second-order propagation at `h = 0.05`, the
order 4 ones those of the fourth-order propagation.

*Correction of 2026-12-03.* The TPH numbers of U8, U9, S', C (ladders),
C' (ladders) and of table 2.1 are those measured after the particle-hole
ladder became the alternating series (`tph.md`, section 2); the rows pass
their thresholds unchanged.

| Case | Configuration | Check | Measured (quick; release), order 2 / order 4 | Threshold quick; release (order 2 / order 4) |
|---|---|---|---|---|
| R0 | the golden cases of P3 and P5 (`U` only): the dimer quench `U: 0 -> 2`, `mu = 1`, order 4, the quick grid | the goldens `p3-2b-chain-quench`, `p5-gw-chain-quench` are reproduced through the vertex | 0.0 / 0.0 | 1e-12 |
| S | dimer, `U = 0`, `V = 0.5`, hopping `t = 1`, `mu = 1`, no drive | the undriven state is stationary: `N(t)`, `E_tot(t)` and the site densities stay at their Matsubara values (HF, 2B, GW). Quick: HF `3.9e-4, 2.8e-4, 2.0e-4` / `1.2e-6, 8.6e-7, 6.0e-7`; 2B `3.9e-4, 3.3e-4, 2.0e-4` / `9.7e-7, 2.2e-6, 4.9e-7`; GW `3.9e-4, 3.8e-4, 2.0e-4` / `1.2e-6, 3.6e-6, 6.1e-7`. Release: HF `9.4e-4, 6.8e-4, 4.8e-4` / `3.9e-6, 2.8e-6, 2.0e-6`; 2B `9.7e-4, 7.4e-4, 5.0e-4` / `4.0e-6, 3.8e-6, 2.0e-6`; GW `1.0e-3, 7.8e-4, 5.2e-4` / `4.8e-6, 3.7e-6, 2.4e-6` | 1e-3 / 1e-5; 3e-3 / 1e-5 |
| C | dimer, `U = 0`, `V: 0.2 -> 1.0` at `t = 0`, hopping `t = 1`, `mu = 1` (the Fock term is active: `rho` has inter-site elements) | the particle number and the total energy after the quench are conserved (HF, 2B, GW). Quick: HF `1.3e-4, 8.2e-5` / `2.4e-7, 2.3e-7`; 2B `1.9e-4, 3.0e-5` / `3.4e-6, 2.2e-6`; GW `1.9e-4, 1.2e-4` / `2.1e-6, 3.8e-6`. Release: HF `3.2e-4, 2.0e-4` / `8.1e-7, 7.6e-7`; 2B `4.9e-4, 5.2e-5` / `3.3e-6, 2.7e-6`; GW `4.7e-4, 1.8e-4` / `2.6e-6, 6.6e-6` | 5e-4 / 1e-4; 1e-3 / 1e-4 |
| C' | dimer, `U = 1`, `V: 0 -> 0.6` at `t = 0` | as C with both couplings. Quick: 2B `1.1e-4, 2.5e-5` / `4.7e-7, 2.6e-6`; GW `8.7e-5, 3.5e-5` / `1.0e-6, 2.8e-6`. Release: 2B `2.5e-4, 3.2e-5` / `1.7e-6, 1.1e-6`; GW `2.6e-4, 3.7e-5` / `1.3e-6, 1.2e-6` | 5e-4 / 1e-4; 1e-3 / 1e-4 |
| S' | as S, TPP and TPH in the pair basis (6 particle-particle and 12 particle-hole pairs) | as S. Quick: TPP `3.9e-4, 3.3e-4, 2.0e-4` / `1.0e-6, 2.3e-6, 5.1e-7`; TPH `3.8e-4, 3.8e-4, 2.0e-4` / `1.2e-6, 3.6e-6, 6.2e-7`. Release: TPP `9.6e-4, 7.5e-4, 4.9e-4` / `3.7e-6, 4.2e-6, 1.9e-6`; TPH `1.0e-3, 7.9e-4, 5.1e-4` / `4.4e-6, 4.3e-6, 2.3e-6` | 1e-3 / 1e-5; 3e-3 / 1e-5 |
| C (ladders) | as C, TPP and TPH in the pair basis | as C. Quick: TPP `2.1e-4, 3.6e-5` / `6.1e-6, 3.0e-6`; TPH `1.5e-4, 9.4e-5` / `4.1e-6, 4.4e-6`. Release: TPP `5.0e-4, 6.5e-5` / `6.1e-6, 3.3e-6`; TPH `4.6e-4, 1.2e-4` / `4.2e-6, 6.0e-6` | 5e-4 / 1e-4; 1e-3 / 1e-4 |
| C' (ladders) | as C', TPP and TPH in the pair basis | as C'. Quick: TPP `1.2e-4, 2.2e-5` / `2.2e-6, 2.6e-6`; TPH `8.6e-5, 3.1e-5` / `7.8e-7, 4.6e-6`. Release: TPP `2.6e-4, 3.3e-5` / `2.8e-6, 1.9e-6`; TPH `2.7e-4, 3.3e-5` / `1.1e-6, 1.1e-6` | 5e-4 / 1e-4; 1e-3 / 1e-4 |
| W | 2B and HF, dimer, `U = 0`, constant `V`, `mu = 1.3`, order 2 | the correlated density correction `n_2B - n_HF` scales as `V^2`: `(n_2B - n_HF)/V^2 = -0.1363` at `V = 0.1`, `-0.1397` at `V = 0.05` quick (`-0.1360`, `-0.1394` release), relative difference 2.4 (2.6) percent | 10 percent |
| G | dimer quench `U: 0 -> 0.5`, `V: 0 -> 0.5`, `mu = 1`, 2B, order 4, the quick grid | the golden standard `tests/golden/p7-2v-chain-quench.txt` (written by the ignored `write_golden_with_v`), rows `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_00(t, 0)`, `Im G^<_00(t, t)` | 0.0 | 1e-12 |
| P | 2B, the golden case of G, the release grid (`nt = 40`, `ntau = 64`), order 4 | the peak resident memory and the wall time of the run with `U` and `V` (PLAN.md 6.4) | 0.6 s, 24.8 MB | report |
| E | the dimer with `U` and `V = U / 2`, `U` in `{0.5, 1, 2, 3}`, `mu = 1`, `beta = 5`, order 2, the equilibrium alone on a fixed short grid (`nt = 20`, `ntau = 24`, in both profiles) | HF, 2B, GW, TPP and TPH against the exact diagonalization of the dimer with `U` and `V`: the density and the interaction energy per site, written to `docs/acceptance/approximation-error/p7/dimer-u+v-equilibrium.txt` (section 2.1) | report | report |
| P' | TPP and TPH in the pair basis, the release binary with one thread, the release grid, order 4: the dimer of E (6 and 12 pairs) and the four-site chain with `U = 1`, the nearest-neighbour bond `V = 0.5` and the hopping `t = 1` (16 and 32 pairs); the inputs are the files `configs/scale/p7-*.toml` | the wall time and the peak resident memory (PLAN.md 6.4) | dimer TPP 1.9 s, 21.7 MB; TPH 9.1 s, 63.6 MB; chain TPP 26.7 s, 120 MB; TPH 176 s, 415 MB | report |

### 2.1 Case E: the dimer with `U` and `V` against the exact diagonalization

`N` and `E_int / site` (the file holds the digits of `fmt_g17`):

| `U` | `V` | `N`: HF | 2B | GW | TPP | TPH | ED | `E_int / site`: HF | 2B | GW | TPP | TPH | ED |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 0.25 | 2.07785 | 2.08111 | 2.07968 | 2.07962 | 2.08032 | 2.07926 | 0.21219 | 0.20966 | 0.20503 | 0.21004 | 0.20514 | 0.20879 |
| 1 | 0.5 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | 2.0 | 0.37597 | 0.36478 | 0.34543 | 0.36814 | 0.34520 | 0.36045 |
| 2 | 1 | 1.89506 | 1.80733 | 1.86616 | 1.87276 | 1.77832 | 1.89243 | 0.67337 | 0.56133 | 0.53996 | 0.63575 | 0.45865 | 0.61501 |
| 3 | 1.5 | 1.55523 | 1.39131 | 1.45518 | 1.40980 | 1.35694 | 1.22091 | 0.68027 | 0.36929 | 0.33486 | 0.46329 | 0.16367 | 0.21929 |

`N = 2` exactly at `U = 1`, the particle-hole symmetric point
`mu = U / 2 + V` of the dimer. At `U = 2` the particle-particle ladder
is the closest to the exact result (`N` -1.0 percent, `E_int` +3.4
percent; second Born -4.5 and -8.7, GW -1.4 and -12.2, TPH -6.0 and
-25.4 percent). At `U = 3`, far from the weak coupling, TPH has the
smallest density error (+11.1 percent) ahead of the second Born (+14.0),
TPP (+15.5) and GW (+19.2), and the smallest energy error as well (-25
percent; GW +53, second Born +68, TPP +111). The largest
`|N_approx - N_exact|` of the table is `0.189` (TPP at `U = 3`). The
case is report-only, as PLAN.md 6.1 prescribes.

## 3. Notes

- The comparison at `V = 0` runs the approximations through the vertex
  matrix; the arithmetic differs from P3 and P5 by the two matrix
  multiplications against the elementwise `S`, so the tolerance is
  `10^-12` (not bitwise), as PLAN.md allows. The golden cases of P3 and P5
  are reproduced exactly (`0.0`): the on-site spin-diagonal `G` makes the
  exchange vanish and the matrix products against the sparse on-site vertex
  are exact in floating point.
- The exchange kernel takes the lesser at `(t_1, t_2)` of the retarded
  block as the adjoint of the stored lesser (`docs/theory/vertex.md`,
  section 3). With the line `(2, 1)` read at `(t_1, t_2)` instead, the 2B
  drifts of cases S and C are independent of the solver order (`2e-3` per
  particle on the undriven dimer, `5e-2` after the quench of case C); the
  adjoint form restores the truncation level of the direct term (2B without
  the exchange: `1.3e-6` and `8.9e-6` at order 4 in S and C).
- `hartree_fock` builds the Hartree-Fock block from the hermitian part of
- `hartree_fock` builds the Hartree-Fock block from the hermitian part
  of the density matrix: the equal-time lesser of the start-up and correction
  iterates is not exactly hermitian, and the library rejects a non-hermitian
  `h_eff`; the hermitian part equals `rho` at the fixed point.
- The ladders in the pair basis cost the cube of the number of pairs per
  Matsubara iteration: the Matsubara solve of the ladder (`vie2_mat`,
  the `NFIXPOINT = 12` residual corrections, 13 frequency-domain solves
  over the oversampled frequencies with an `m x m` matrix product each)
  carries about 92 percent of a run, and the real-time propagation the
  rest. Measured with the release binary and one thread (case P'): the
  dimer with 6 particle-particle pairs 1.9 s and with 12 particle-hole
  pairs 9.1 s, the four-site chain with 16 and 32 pairs 27 s and 176 s;
  the peak resident memory grows from 22 MB to 415 MB. The number of
  residual corrections stays at 12 (the decision of 2026-12-03, PLAN.md
  section 9): it was chosen for the accuracy of the Matsubara component.
- The quick gate runs the debug profile with `[profile.dev] opt-level = 3`
  since 2026-12-03; the unoptimized build is 9 to 20 times slower on the
  ladders (the pair-basis dimer TPH: 135 s against 15 s on the quick
  grid), and the values of this table are unchanged to the printed
  digits.
