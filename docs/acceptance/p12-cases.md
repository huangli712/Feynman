# P12 acceptance case table: the lattice Holstein model in the Migdal approximation

Scope of the stage (PLAN.md, P12): the lattice Holstein model with the
self-consistent Migdal approximation (`src/model/holstein.rs`,
`src/sigma/migdal.rs`, `src/observables/phonon.rs`), the Hubbard-Holstein
combination of the second Born and the Migdal self-energies
(`src/sigma/hubbard_holstein.rs`), the exact-diagonalization reference
with phonons (`src/ed/holstein.rs`), the `[holstein]` and
`[hubbard-holstein]` tables, the integration cases of `tests/holstein.rs`
and `tests/threading.rs`, the golden standard and the measured rows of
PLAN.md 6.4 (`docs/theory/migdal.md`). The phonon spectrum is left to
P14.

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree); the
quick profile is the debug build with the solver order 2 and `ntau = 24`,
the release profile the release build with the order 4 and `ntau = 64`;
each profile passes its own frozen thresholds. The stage is kept small
(the machine shares its memory and cores with other processes): the
cases run on the Holstein atom, the two-site cluster and the rings of
`N = 4`, and the measurement uses the `4 x 4` square lattice with
`nt = ntau = 100`. The measured values are printed by the tests under
`--nocapture`.

Conventions (`docs/theory/migdal.md`): `X = b + b^dag`, `H_ep = (1 / N)
sum_q g_q X_q n_{-q}`, the displacement per cell `x = <X_0> / N` with the
equilibrium `x_0 = - 2 g_0 n_0 / Omega_0`, the phonon number per cell
`n_ph = ( <X_R^2> + <P_R^2> - 2 ) / 4`, `E_ep = g_0 x n + E_ep^corr`
with `E_ep^corr = i sum_q w_q ( D_q * Pi_q )^< ( t, t ) = Tr [ Sigma^M G ]`,
the conserved energy `E_0 + E_U + E_ep + E_ph` per cell.

## 1. Unit tests

| Case | Test | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `model::holstein::tests::definition_errors` | the model builds from the lattice, the couplings `g_q` and the frequencies `Omega_q` (one per q point, or one constant); the lists are checked against the number of q points, the frequencies against zero | the errors are returned | - |
| U2 | `model::holstein::tests::displacement_of_a_constant_source` | the displacement of a constant source: the Gregory integral of `D0^R` and of `cos Omega t` against the closed forms `(1 - cos Omega t) / Omega` and `sin Omega t / Omega`; a zero source leaves `x_0` | below `1e-6` at the orders 2 and 4 | `1e-6`, `1e-14` |
| U3 | `sigma::migdal::tests::zero_coupling_is_free` | `g = 0`: `Sigma` is zero on every stored element, the field is zero, `D_q = D0_q` | `0.0` | `1e-14` |
| U4 | `sigma::migdal::tests::kernels_match_the_library_and_the_solution_solves_the_equation` | the kernels `F = - D0 * Pi` and `F^cc = - Pi * D0` against the library's full convolution of a random `Pi` on the Matsubara component and the start-up block; the VIE2 residual of `D` in the solver convention | kernels `0.0`, residual `1.2e-16` | `1e-12` |
| U5 | `sigma::migdal::tests::vertex_scales_both_ends` | the drive enters the vertex at both ends: with a driven `g (t)` and a fixed input, `Pi_q (1, 2) = g_q (1) g_q (2) P_q (1, 2)` and `Sigma (1, 2) = g (1) g (2)` times the unscaled contraction, element by element | passes | `1e-13` |
| U8 | `sigma::hubbard_holstein::tests::the_limits_are_the_single_paths` | `U = 0`: `Sigma` and `h_eff` equal those of `KPointMigdal`; `g = 0`: equal those of `KPointSecondBorn` | `0.0` | `1e-14` |
| U9 | `sigma::migdal::tests::channels_build_both_kernels` | the entries of the approximation build `- D0 * Pi` and `- Pi * D0` as two different kernels equal to the full convolution of the library on a random Green's function at the orders 2 and 4, and the correlation term `D * Pi` equal to its full convolution | kernels `1.4e-17`, `abs (F - Fcc)` `7.1e-2`, `abs (D Pi - D0 Pi)` `1.5e-2` | `1e-13`, the gaps above `1e-3` |
| U10 | `sigma::migdal::tests::born_term_of_a_nonstationary_kernel` | the phonon propagator of the small non-stationary kernel `Pi = eps * s (t1) D0 (w') s (t2)` is the Born term `D0 + D0 * Pi * D0` up to the second order in `eps` and solves its equation on every stored element | defect `[1.6e-7, 1.6e-9]` at `eps = 1e-3, 1e-4` (the ratio 100), residual `2.3e-16` | `1e-5`, `1e-7`, the ratio above 50, `1e-12` |
| U7 | `observables::phonon::tests::free_phonon_has_the_bose_occupation`, `nonstationary_fluctuation_has_the_closed_form` | the free phonon: `n_ph = n_B (Omega)`, `E_ph = Omega ( n_B + 1 / 2 )`, and the mixed difference of `D0^<` against `- i Omega^2 ( 2 n_B + 1 )`; the closed form on a non-stationary propagator | `2.8e-3` at the order 2, `7.1e-6` at the order 4 | truncation error of the order |
| ED1 | `ed::holstein::tests::one_electron_atom_is_the_displaced_oscillator` | the atom with one electron: the energy `- g^2 / Omega`, the displacement `- 2 g / Omega` and the phonon number `( g / Omega )^2` of the Lang-Firsov solution, converged in the truncation `M`; `< X > + 2 g < n > / Omega = 0` of the mixed thermal state | the energy error `3e-5 / 7e-11 / 3e-15` at `M = 4 / 8 / 12`; the relation `1.1e-9` (the two-electron component at `M = 12`) | `1e-10`, `1e-8` |
| ED2 | `ed::holstein::tests::zero_coupling_is_the_hubbard_model_and_free_phonons` | `g = 0`: the densities and the Matsubara Green's function equal those of `HubbardModel`, the phonon number is `n_B` | passes | `1e-12` |

The phonon exact diagonalization is cross-checked against the
independent implementation of nQIST (`scripts/ed-vs-nqist`, the Holstein
atom and the dimer with the phonon on the impurity site): the densities,
the phonon numbers and `G (tau)` agree to `1.4e-14`.

## 2. Integration tests: `tests/holstein.rs`

The quick and the release values are the measured ones of the two
profiles; the thresholds are frozen with a margin of about a factor two.

| Case | Configuration | Check | Measured (quick) | Measured (release) | Threshold (quick / release) |
|---|---|---|---|---|---|
| H1 | the ring of `N = 4` at `mu = 1`, the sin² ramp `g: 0.1 -> 0.4` on `[0, 0.5]`, 40 steps of `0.05`, the grid of the profile | conservation after the ramp: `N` and `E_0 + E_ep + E_ph` per cell stay at their values at the end of the ramp | `abs (dN) / N` `3.745e-3`, `abs (dE) / N` `8.493e-3` | `6.670e-5`, `1.490e-4` | `8e-3`, `2e-2` / `1.5e-4`, `3e-4` |
| H2 | the ring of `N = 4` at `mu = 1`, the free Green's function as the input, `g` in `{0.1, 0.05}` | weak coupling: the Matsubara component of `Sigma` scales as `g^2` (the ratio `4` up to the `g^4` term), the field `g x` as `g^2`, the displacement `x` as `g` (the mean field with the fixed density) | the ratios `4.0126`, `2.000000`, `4.000000` | the same | `Sigma` in `[3.9, 4.1]`, `x` in `[1.99, 2.01]`, the field in `[3.99, 4.01]` |
| H3 | the ring of `N = 4`, `g = 0`, `Omega = 1`, `beta = 5`, 20 steps of `0.05`, the order 4, `ntau = 24` | the phonon number per cell equals `n_B (Omega)` at every step and the Bose factor `n_B = 0.006783655` in the Matsubara slot; `E_ep = 0` | `9.496e-7` on the steps, `3.397e-5` in the Matsubara slot, `E_ep` `0.0` | the same | `5e-6`, `2e-4`, `1e-14` |
| H4 | the ring of `N = 4`, `g = 0.3`, `Omega = 1`, undriven, the grid of the profile | stationarity: `n`, `x`, `n_ph`, `E_ep`, `E_ph` at every step against their values in the Matsubara slot; the run starts from the self-consistent Matsubara result | `n` `1.510628623`, `x` `-0.906377174`, `n_ph` `0.215275128`, `E_ep` `-0.432091504`, `E_ph` `0.715275128`; the deviations `2.734e-3`, `9.571e-5`, `1.719e-3`, `6.737e-4`, `1.719e-3` | `n` `1.510635865`, `x` `-0.906381519`, `n_ph` `0.216922979`, `E_ep` `-0.431988482`, `E_ph` `0.716922979`; `2.921e-5`, `2.323e-6`, `1.426e-5`, `6.678e-6`, `1.426e-5` | `n`, `n_ph`, the energies `5e-3`, `x` `2e-4` / `6e-5`, `5e-6`, `3e-5`, `3e-5` |
| H5 | the Holstein atom and the two-site cluster at half filling, the quench `g: 0.2 -> 0.4`, the exact diagonalization with `M = 12` (atom) and `M = 6` (dimer) | the approximation error curves (report only): `n (t)`, `x (t)`, `n_ph (t)`, `E_ep (t)` and the Matsubara Green's function against the exact reference; the convergence table of the truncation `M in {2, 4, 6, 8, 10, 12}` | the atom quench: `abs (Migdal - ED)` `n` `2.222e-3`, `x` `1.297e-3`, `n_ph` `1.421e-3`, `E_ep` `4.929e-3`, `G^M` `1.927e-3`; the dimer quench: `5.818e-6`, `4.641e-7`, `6.738e-4`, `3.012e-3`, `9.134e-6`; the atom converges in `M` as `n_ph = 0.380658 / 0.539788 / 0.553780 / 0.554177 / 0.554182` | report | - |
| H6 | the ring of `N = 4` at `mu = 1`, the quench `U: 1 -> 2` and `g: 0.2 -> 0.4`; the limits `U = 0` and `g = 0` | the limits return to the single paths (`U = 0`: the Migdal run; `g = 0`: the second Born run); the energy `E_0 + E_U + E_ep + E_ph` and `N` per cell are conserved | the limits `0.0`; the quench `9.623e-4`, `2.513e-3` | the limits `0.0`; the quench `7.530e-6`, `4.470e-5` | the limits `1e-14`; `2e-3`, `5e-3` / `2e-5`, `1e-4` |
| H7 | the ring of `N = 4` with `Omega_q = 1 + 0.2 cos q` and `g_q = 0.3 ( 1 + 0.1 cos q )`, `mu = 1`, undriven, the grid of the profile | the dispersive, non-constant case runs and is stationary; `g = 0` gives `n_ph = sum_q w_q n_B ( Omega_q )` on the steps and in the Matsubara slot | `n` `1.510844378`, `x` `-0.830964408`, `n_ph` `0.184607677`, `E_ep` `-0.435046917`, `E_ph` `0.718068621`; the deviations `2.742e-3`, `1.284e-4`, `1.692e-3`, `6.946e-4`, `1.807e-3`; the free dispersive phonons `n_B = 0.008677395`, `1.062e-6` on the steps, `3.810e-5` in the slot | `n` `1.510850564`, `x` `-0.830967810`, `n_ph` `0.186228884`, `E_ep` `-0.434959289`, `E_ph` `0.719811161`; `2.966e-5`, `2.927e-6`, `1.644e-5`, `6.916e-6`, `1.339e-5`; the free phonons as in the quick profile | as H4; the free phonons `5e-6`, `2e-4` |
| H8 | the ring of `N = 4` at `mu = 1`, the quench `g: 0.2 -> 0.4`, 20 steps of `0.05`, the order 4, `ntau = 24` | the golden standard `tests/golden/p12-migdal-ring-quench.txt` (`t`, `N`, `x`, `n_ph`, `E_0`, `E_ep`, `E_ph` per step) is reproduced | `0.0` | a quick-profile number | `1e-12` |
| H9 | the Holstein atom at half filling (`eps = 0`, `mu = 0`, no hopping), `g = 0.5`, `Omega = 1`, the quench of the coupling | the direct reference value of the displacement: `ED < X > + 2 g < n > / Omega = 0` (exact for the atom whatever the thermal state); the Migdal run is compared with it | the relation `1.11e-15`; the Migdal displacement `-1.116` against `-1.000` of the exact reference (the mean field of the atom at half filling, report) | - | `1e-10` |
| H10 | the Hubbard-Holstein atom and dimer with `U = 1` and `g = 0.4`, the quench `U: 1 -> 1.5`; the exact diagonalization with both couplings | the approximation error curve (report only) | the atom: `abs (HH - ED)` `n` `4.427e-3`, `x` `3.541e-3`, `n_ph` `3.790e-2`, `E_U` `2.790e-2`; the dimer: `2.440e-5`, `6.765e-6`, `2.509e-3`, `6.403e-3` | report | - |

The energy drift of H1 and H6 is the truncation error of the solver
order: at the order 4 the step `0.05` and the step `0.025` give the same
energy series to `2e-4` and the same drift to `2e-5`, and the density and
the energy drifts shrink by the same factor `56` from the order 2 to the
order 4.

## 3. The threads: `tests/threading.rs`

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| T1 (extended) | the ring of `4` k points, the `4 x 4` square lattice and the dimerized two-site basis, the quench `U: 0 -> 2`, the constant `g = 0.3` and `Omega = 1` at every q point; Migdal and Hubbard-Holstein added to HF, 2B, GW, TPP, TPH (21 configurations) | `threads = 1` against `threads = 4`: `G`, `Sigma` and the log events | `G` `0.0`, `Sigma` `0.0`, the same number of events (`41` and `50` for Migdal and Hubbard-Holstein on the ring) | `1e-12`, identical events |

## 4. The measurement case (PLAN.md 6.4)

Kept small (the machine shares its memory and cores with other
processes): the `4 x 4` square lattice (`16` k points), `nt = ntau = 100`,
order 4, the release build, one thread, measured by
`scripts/lattice-bench` with `/usr/bin/time`:

| Approximation | Stages | Wall time | Peak resident memory |
|---|---|---|---|
| Migdal | Matsubara + start 4.0 s (13 + 7 iterations), propagation 5.0 s (384 corrector iterations) | 9.0 s | 90.6 MB |
| Hubbard-Holstein | Matsubara + start 5.2 s (17 + 9 iterations), propagation 6.9 s (394 corrector iterations) | 12.1 s | 121.1 MB |

The commands are `/usr/bin/time -v ./target/release/lattice-bench 4 100
100 4 migdal 1` and `... hh 1` (`g = 0.3`, `Omega = 1` at every q
point, the on-site `U = 1` in the Hubbard-Holstein case); the rows are
recorded in PLAN.md 6.4.

## 5. The error curves

The approximation error curves of H5 and H10 and the convergence table
of the phonon truncation are written by the tests under
`docs/acceptance/approximation-error/p12/` (report only, no threshold).

## 6. Notes

- The acceptance test of the stage is the conservation law of H1 and
  H6 together with the stationarity of H4: the Migdal approximation with
  the coherent displacement is the conserving form of the self-consistent
  electron-phonon theory, so `E_0 + E_U + E_ep + E_ph` is conserved after
  the drives stop while the phonon number is not. The correlation part
  of `E_ep` is `Tr [ Sigma^M G ]` with the screened propagator; with the
  Born term `i sum_q w_q ( D0_q * Pi_q )^< ( t, t )` alone the energy of
  H1 drifted by `8.3e-3` per cell at the order 4 without improving with
  the time step, with the screened form by `1.5e-4`.
- The VIE2 of the phonon takes the two kernels `- D0 * Pi` and
  `- Pi * D0` in their own roles; the polarization of a start-up block is
  built on all of its steps before the kernels (U9).
- The phonon number is formed from the second moments of `X` and `P`
  (`docs/theory/migdal.md`, section 5); the mixed derivative of the
  lesser component is a single one-sided mixed difference of four
  points, so the free case H3 holds to the truncation error of the
  order.
- The atom of H9 is a mean-field case: the Migdal run places the
  displaced oscillator of the mean field, the exact reference the
  particle-hole-symmetric state; the case pins the exact relation of the
  reference alone.
- The Matsubara self-consistency of the Hubbard-Holstein combination
  needs the self-energy block of the step cleared before the two parts
  accumulate into it (an accumulation left from the previous iteration
  stalled the loop).
