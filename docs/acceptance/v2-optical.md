# v2 S13-S14 acceptance: the optical conductivity of a lattice

Scope of the stage (S13 and S14 of `.omo/plans/feynman-v2-observables.md`):
the optical response of a lattice at the RPA level, without vertex
correction (`docs/theory/optical.md`; the contract
`docs/acceptance/v2-contracts.md`, section 9): the kernel with the
diamagnetic term and its unit tests (S13,
`src/observables/optical.rs`), the file `optical_conductivity.txt`
through the public API, the example and the golden standard (S14,
`tests/optical.rs`, `configs/lattice-optical.toml`). **The output is at
the RPA level: no vertex correction.**

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (`[profile.dev] opt-level = 3`),
`beta = 5`. The unit tests use their own grids (the free ring of eight
cells with the hopping `- 0.5` and the two-site reference cell of one
k point, 60 steps of `0.05`, the order 4); the integration cases run on
the spectrum grid of `tests/tr_arpes.rs` (100 steps of `0.05`, the
order 4, 128 Matsubara intervals), the example on the quick preset. The
measured values are printed by the tests under `--nocapture`; both
profiles pass the same assertions (quick 528 passed / 0 failed / 21
ignored, release 528 / 0 / 21).

## 1. Unit tests (S13)

`src/observables/optical.rs`:

| Case | Check | Measured | Threshold |
|---|---|---|---|
| free ring | the stationary free ring (`8` cells, `t = - 0.5`, `mu = 0`): the bubble on every point of the window and of the segments, the response for every delay of the window, the Drude row, the regular part and its weight | bubble `9.4e-17`; response equals `K` to `1.1e-16`; the Drude row carries `D = K`, the regular part and the weight `K - D` vanish | `1e-12` |
| reverse test | the response without the diamagnetic term: the kernel misses `K` and the regular part carries `- K` instead of `K - D = 0` | the miss is `K` itself; the weight `- K` | more than half of `K` |
| current operator | at a fixed density matrix a static shift `k -> k - A` tilts the current of `current.txt` by `d j / dA = - K` | within `1e-9` of `K` | `1e-9`, relative |
| two-site reference | the bubble is the interband transition `amp sin (Delta tau)`; the response follows the closed form `D - (amp / Delta) cos (Delta tau)`; the Drude weight vanishes exactly; the regular part carries `K - D` and peaks at the transition frequency | bubble `6.1e-15`; response `5.1e-10` (the Gregory segment integral); `D = 0` to `1e-14`; `K - D = 0.243094841` to `1e-12`; the peak at `1.4726` against `abs (Delta) = 1.3892`, the nearest grid point | `1e-12`; `1e-8`; `1e-14`; `1e-12`; one spacing |
| Abel limit | `Re int_0^H e^{ - eta tau } chi (tau) d tau` misses `amp / Delta` by at most the tail bound plus the bias bound of section 9.4 of the contract | miss `7.39e-2`, bounds `1.68e-2 + 8.30e-2` | the bounds |

`src/run/observables.rs`: `optical_conductivity_of_a_free_ring` (the
header `# t omega ReSigma ImSigma`, `33` rows at the probe step, the
Drude row equal to the diamagnetic term built from the density matrices
of the run, a regular part below `1e-12`) and `missing_input_is_an_error`
(the optical conductivity of a cluster is rejected).
`src/config/typed.rs`: a probe step that holds the window but lies
below the solver order is rejected,
`observables.optical_conductivity.t.0 (line 13): expected an integer
in 4..=18, found 2`.

## 2. Integration tests: `tests/optical.rs`

The ring of eight cells with the hopping `- 0.5` at `mu = 0`
(`eps_k = - cos (2 pi k / 8)`), free and under the interaction quench
`U: 0 -> 1` (the second Born approximation), at the probe step `T = 50`
with the padded length `N = 256`:

| Case | Check | Measured | Threshold |
|---|---|---|---|
| S14-1 | the stationary free ring (`window = 20`) carries the Drude row: `omega = 0`, `ReSigma = 0`, `ImSigma = D = K` with `K = sum_k w_k n_k (- eps_k)` from `momentum_density.txt` of the run; `129` rows | `D` `0.5801831151588882` against `K` `0.5801831151588881`; the regular part `1.19e-8` at the worst frequency (the accuracy of the run: the solved free propagator is free to that level) | `1e-13`; `1e-7` |
| S14-2 | the quenched ring has no Drude row: the `128` positive frequencies only; the one-sided f-sum integral of the file is recorded against `K (T)` (section 4) | integral `0.4794` against `K` `0.5180`: the deficit `0.0386` is `(d omega / pi) Re sigma~ (0)`, the absent zero-frequency row; `Re sigma` peaks at the first frequency `0.2454` with `0.4873` | finite, positive |
| S14-3 | the doubling of the window (`20` against `40`): the weight of `Re sigma` in the band `0.5 < omega <= 3` | `0.3294` against `0.1870` (recorded, section 4) | - |
| S14-4 | thread equivalence: one thread and four threads | the same file, byte for byte | equality |
| S14-5 | the golden standard of the example `configs/lattice-optical.toml` (the `4 x 4` lattice at half filling, the quench `U: 0 -> 2`, `T = 8` and `T = 12`, `window = 8`, `N = 256`): `256` rows, no Drude row | `tests/golden/v2-optical-conductivity-lattice.txt` reproduced to `0` | `1e-12` |

`tests/examples.rs`, case E1: the example writes `density.txt`,
`energy.txt`, `current.txt` and `optical_conductivity.txt` (256 rows);
`N^M` `1.0000000000`, the drifts `3.183e-5 / 6.079e-5` below
`1e-4 / 2e-4` (the solve is the one of `configs/lattice-tr-arpes.toml`).

## 3. The RPA tag

`optical_conductivity.txt` is the response of the paramagnetic current
dressed by the solved propagator `G` of the run plus the diamagnetic
term: a bubble. No vertex correction is resummed, neither the lattice
two-particle response between the currents nor the electron-phonon
vertex of a Holstein run. The tag is carried by this document, by the
module remarks of `src/observables/optical.rs`, by the header comment of
the example and by the README.

## 4. Findings

- *The free limit is exact.* The bubble of a free band vanishes at the
  rounding level on an exact propagator (`9.4e-17`) and at the accuracy
  of the run on a solved one (`1.19e-8`); the Drude weight of the
  stationary free lattice is the diamagnetic term to the last digit.
- *The Drude row is written for the stationary free reference only.*
  In an interacting run the Drude-like weight of the metal is not
  subtracted: it appears as the window kernel centered at the zero
  frequency, a large real part in the first rows (`0.487` at the first
  frequency of the quenched ring, `0.265` in the example) with negative
  sidelobes down to `- 4.2e-3`. Those negative values are the window
  kernel of an unsubtracted constant, not a negative absorption; the
  imaginary part is bounded by `0.168` in the example. The file asserts
  no Drude weight there, by the contract.
- *The driven lattice is not window-converged on this grid.* Doubling
  the window moves the weight of the real part in the band
  `0.5 < omega <= 3` from `0.329` to `0.187` (`- 43 %`): the response
  of an isolated ring of eight cells does not decay within the window
  (the recurrences of a finite system), so the windowed spectrum of the
  quenched ring depends on the window. A converged spectrum needs a
  dephasing time shorter than the window (a bath or a larger system),
  which v2 does not provide; the case is recorded, not asserted, and
  the example documents its window.
- *The f-sum closes on the internal full grid, not in the file.* The
  discrete integral of the real part over all frequencies is the
  zero-delay sample `K - D` (the unit tests: `0.243094841` on the
  reference cell, `0` on the free ring). From the positive rows of the
  file it misses the zero-frequency row
  (`(d omega / pi) Re sigma~ (0) = 0.0386` on the quenched ring), which
  the contract writes in the stationary limit only.
- *Every kind of the contract has its writer since S14.* The path "not
  available in this stage" of the registry and its tests are gone: the
  cases S1-3 and S1-5 of `tests/observables.rs` now take the FDT of a
  ring of one cell, an observable that cannot be evaluated (the run
  fails after the files of the model and after the observables before
  it in the list; the binary exits with the code `3`).
- *Scope.* The observable needs a lattice-type model with a single
  orbital (the configuration): a cluster or a Kanamori model rejects it.
  The Holstein and Hubbard-Holstein runs write the electronic bubble of
  their Migdal-dressed propagator and never a Drude row.
