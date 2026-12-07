# v3 W8a acceptance: the third-order chains of the Kanamori vertex

Scope of the stage (W8a of `.omo/plans/feynman-v3-capabilities.md`): the
third-order approximation (TOA) and the fluctuation-exchange approximation
(FLEX) of the antisymmetrized Kanamori vertex
(`docs/theory/kanamori-third-order.md`) in `src/sigma/kanamori_third.rs`
(`KanamoriTruncated`, the chain of a channel truncated after its second
rung; `KanamoriToa` and `KanamoriFlex`, the combinations with the weight
`- 2` of the second Born entry), the building blocks they reuse
(`PairBasis::scattered` and `rung_ph_full` in `src/sigma/pairs.rs`, the
ladder of the full kernel `KanamoriTPHFull` in
`src/sigma/kanamori_ladder.rs`), the keys `toa` and `flex` of
`[kanamori]`, and the example `configs/kanamori-toa.toml`.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (`[profile.dev] opt-level = 3`),
`beta = 5`. The weak-coupling cases use the fixed grid of the harness
(the solver order 4, `mix = 0.5`, `nt = 4`, `ntau = 48`), so that they
do not depend on the profile; the conservation case follows the active
profile. The Matsubara loop of every run mixes with 0.5. The measured
values are printed by the tests under `--nocapture`.

## 1. Unit tests on a fixed input

| Case | Check | Measured | Threshold |
|---|---|---|---|
| `full_rung_follows_the_vertex` (`src/sigma/pairs.rs`) | `rung_ph_full` on every ordered pair a tuple scatters equals the antisymmetrized vertex `\bar v_{p s, q r}` at every step, the couplings included | the elements of the vertex | exact; the weighted sums within `1e-14` |
| `kanamori_rungs_follow_the_vertex` (`src/sigma/pairs.rs`) | the density rung of `KanamoriTPH` is the density part of the same vertex; the rungs of the spin flip and the pair hopping | the elements of the vertex | exact; the weighted sums within `1e-14` |
| K1 (`tests/kanamori_third.rs`) | the second-order content of the chains at the base `U0 / 4` on the atom of section 2: the excess over the second Born, in units of the pure second Born term, is zero for the pp channel (the chain `L^(3)_pp` and the ladder `TPP`) and one for the ph channel (the chain `L^(3)_ph` and the ladder of the full kernel) | `TPP - 2B` `- 0.0069`, `L^(3)_pp - 2B` `- 0.0037`, `TPHf - 2B` `+ 1.0132`, `L^(3)_ph - 2B` `+ 1.0192` (the pure term `6.667e-4`) | within `0.05` of `0` and `1` |

## 2. The exact-diagonalization reference (case T1)

The model is the two-orbital atom with the hopping `t = 0.5` between the
orbitals, `mu = 0.5` and `beta = 5`; the distances are taken over the
Matsubara elements `G^M_{00}`, `G^M_{02}`, `G^M_{01}` at every Matsubara
point, at the scales `l0, l0 / 2, l0 / 4, l0 / 8` of
`(U, U', J) = l (0.2, 0.2 U' / U, 0.2 J / U)`; the exponents are the
local ones under the halving of the coupling.

| set | `l0` | `abs (ED - 2B)` third order | TOA: `abs (TOA - ED)`, exponents | FLEX: `abs (FLEX - ED)`, exponents | third-order residual TOA / FLEX |
|---|---|---|---|---|---|
| `U' = 0.6 U`, `J = 0.3 U` | `1` | `2.060e-3` | `2.282e-4 3.760e-5 3.236e-6 2.210e-7`; `2.60 3.54 3.87` | `7.434e-4 6.811e-5 4.848e-6 3.148e-7`; `3.45 3.81 3.94` | `8.538e-4` / `9.447e-4` |
| `U' = 0.6 U`, `J = 0.3 U` | `0.5` | `1.063e-4` | `3.760e-5 3.236e-6 2.210e-7 1.412e-8`; `3.54 3.87 3.97` | `6.811e-5 4.848e-6 3.148e-7 1.988e-8`; `3.81 3.94 3.99` | `4.260e-5` / `3.149e-5` |
| `U' = 0.6 U`, `J = 0` | `1` | `1.179e-3` | `6.540e-5 8.315e-6 9.217e-7 6.814e-8`; `2.98 3.17 3.76` | `2.069e-4 2.280e-5 1.655e-6 1.059e-7`; `3.18 3.78 3.97` | `1.996e-4` / `4.971e-4` |
| `U' = J = 0` | `1` | `2.586e-4` | `4.130e-5 3.013e-6 1.983e-7 1.273e-8`; `3.78 3.93 3.96` | `1.180e-4 7.785e-6 4.868e-7 3.015e-8`; `3.92 4.00 4.01` | `2.363e-5` / `5.950e-5` |

Thresholds: the last exponent of TOA and FLEX at least `3.7` at every
base (the fourth order); the third-order residual, the third-order
coefficient of the distance to ED that the four points leave, at most
`0.6` of the third-order signal (the exact coefficient minus the second
Born one) and, in the first set, at least `12 x` smaller at the base
`l0 / 2` (measured `20 x` and `30 x`): the residual is the fifth order
left by the four points, not a missing third-order term. The weight
`- 1` of the second Born entry, the one of the Hubbard approximations,
leaves the local exponents `1.59 1.82 1.95`: a second-order error, as
section 3 of the theory document states.

## 3. The Hubbard limit (case T2)

With `U' = J = 0` and one orbital per site the two approximations are
the Hubbard ones. On the Hubbard dimer (`t = 1`, `mu = 0.5`, `U = 0.2`)
the third-order coefficients of the Matsubara elements `G^M_{00}`,
`G^M_{01}` of `KanamoriToa` and `Toa` differ by `2.776e-16` at `l0 = 1`
and by `0.000e0` at `l0 = 0.5` (threshold `1e-9` of the signal
`3.221e-5` and `4.754e-6`): the diagonal pairs of the full kernel decouple
for a spin-diagonal `G`. The trajectories of `KanamoriFlex` and `Flex`
at `U = 0.1` agree in every density matrix to `1.165e-21` (threshold
`1e-12`).

## 4. Conservation after a quench (case C)

The atom with the hopping `t = 0.5`, a quench of `U` from `0.5` to `1`
at `t = 0`, `U' = 0.3` and `J = 0.15` constant; `abs (dN) / N` and
`abs (dE) / N` over the run, against the second Born on the same grid.

| profile | order | second Born | TOA | FLEX | threshold |
|---|---|---|---|---|---|
| quick | 2 | `1.231e-5 / 3.469e-6` | `1.157e-5 / 4.254e-6` | `1.052e-5 / 3.750e-6` | `5e-3` |
| quick | 4 | `2.426e-8 / 1.999e-7` | `4.722e-8 / 1.588e-7` | `1.071e-7 / 2.575e-7` | `2e-3` |
| release | 2 | `1.264e-5 / 4.950e-6` | `1.185e-5 / 3.981e-6` | `1.795e-5 / 1.106e-5` | `1e-2` |
| release | 4 | `2.402e-8 / 5.991e-8` | `2.771e-8 / 6.140e-8` | `2.584e-7 / 1.753e-7` | `5e-4` |

The thresholds are the frozen ones of `tests/kanamori_ladder.rs`.

## 5. Registration and the example

- `toa` and `flex` in `KANAMORI_APPROXIMATIONS` (`src/config/cluster.rs`)
  and `ClusterApproximation::Toa` / `Flex` of the `[kanamori]` table in
  `src/run/approximation.rs`; the single-orbital rule of the two keys is
  that of the `[cluster]` table alone (`src/config/typed.rs`): the
  `[kanamori]` table takes both with several orbitals
  (`unsupported_combinations_are_reported`), a `V` bond is rejected as
  for the cluster.
- `configs/kanamori-toa.toml`: the two-orbital atom with the hopping
  `t = 0.5`, `U = 0.5`, `U' = 0.3`, `J = 0.15`, `mu = 0.5`, no drive.
  `N^M = 2.0086249338` on the quick grid (threshold `2e-6`); the drifts
  `3.5e-9 / 3.6e-9` on the quick preset (2.3 s) and `5.6e-9 / 2.6e-9` on
  the release preset of 50 steps and 100 Matsubara points (38.7 s), the
  thresholds `1e-7 / 1e-7`; `tests/examples.rs`, the files `density.txt`
  (`t`, `n0`, `n1`), `energy.txt`, `current.txt`.

## 6. The Oracle review and the correction of the start-up entry

The Oracle review of `docs/theory/kanamori-third-order.md` (blocking
issues only) confirmed the second-order content of section 1 and
reported one blocking item: `KanamoriTruncated::write` computed the rung
of a step right after its bubble, while the quadrature of the rung at a
start-up step `n <= k` reads the bubbles of the steps up to `k`: the
first entry left them at zero and the later entries took the ones of the
previous iteration, so the one-shot mode lost a third-order part on the
rows `0..=k`. The entry takes the two passes of `LadderCore::write_start`
(every bubble, then every rung).

The same single pass was in the two Hubbard chain writers of the
accepted stage S16, `src/sigma/toa.rs` and `src/sigma/kpoint_toa.rs`; it
was measured (`6.298e-6` and `8.879e-6` between the first and the second
start entry on a fixed `G`) and corrected the same day; the regression
cases T6 and L6 are recorded in `docs/acceptance/v2-toa.md`, section 8.
The Momus review of the plan was not repeated for this stage: W8a is an
implementation stage of the plan approved on 2026-12-04 (R1-R20).

## 7. Findings

- The two channels of the antisymmetrized vertex carry the second Born
  term once (pp) and twice (ph); the weight `- 2` of the second Born
  entry leaves it once (`1 + 2 - 2 = 1`), case K1.
- TOA and FLEX of the Kanamori vertex are exact through the third order
  on both sides of the density-density limit: the distance to ED scales
  as the fourth power of the couplings (the last exponents `3.76` to
  `3.97`) and the third-order residual is the fifth order left by the
  four points (it shrinks by `20 x` and `30 x` with the base halved).
- The weight `- 1` of the Hubbard approximations would leave a
  second-order error (the local exponents `1.95` at the smallest
  coupling).
- With `U' = J = 0` the two approximations are the Hubbard ones to the
  rounding (case T2).
- After a quench of `U` the particle number and the energy are conserved
  with the drifts of the truncation of the propagation, those of the
  second Born on the same grid (case C).
- The full kernel of the two-orbital atom has 16 pairs; the example
  takes 38.7 s on its release preset against 8.0 s for `kanamori-2b`.

## 8. Gates

The four gates of the stage on 2026-12-04: `cargo fmt --check` clean,
`cargo clippy --all-targets -- -D warnings` clean, the quick profile
(`env -u FEYNMAN_TEST_PROFILE cargo test`) 619 passed / 0 failed / 24
ignored, the release profile (`FEYNMAN_TEST_PROFILE=release cargo test
--release`) 619 passed / 0 failed / 24 ignored (the previous count was
612: the four cases of `tests/kanamori_third.rs`, the two regression cases
T6 and L6 and the unit test of the full rung). The suite
`tests/kanamori_third.rs` takes about 4.5 minutes in either profile; the
example `kanamori-toa` 2.3 s on the quick preset and 38.7 s on its
release preset. The baseline is Feynman `1eed2a9` with the uncommitted
tree of v2 and v3, KadanoffBaym `9ba596d` (clean tree).
