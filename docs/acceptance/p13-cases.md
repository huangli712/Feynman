# P13 acceptance case table: the one-shot mode

Scope of the stage (PLAN.md, P13): the one-shot evaluation of every
`SelfEnergy` implementation (`src/driver/oneshot.rs`), the configuration
key `solver.mode` (`src/config/typed.rs`), the cases of the support
matrix in `tests/oneshot.rs` and the golden standard
(`docs/theory/oneshot.md`).

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree); the
quick profile is the debug build, the release profile the release build;
the comparison cases use the same small grid in both profiles (six steps
of `0.05`, the solver order 2, `ntau = 12`), the golden standard the
quick grid. The machine shares its memory and cores with other
processes. The measured values are printed by the tests under
`--nocapture`.

Conventions (`docs/theory/oneshot.md`): the base point `G0` is the free
propagator of `h (t)`; the output `G` and the self-energy `Sigma` are
separate sets. A channel is measured at the scales `1`, `1 / 2` and
`1 / 4` of the small couplings `lambda = 0.1` of its case; the local
exponent of the Euclidean distance `d` of the one-shot result from the
self-consistent result, `log2 ( d (lambda / 2) / d (lambda / 4) )`, is
the common perturbative order of the channel.

## 1. The support matrix

The combinations delivered before P13; every one has a one-shot case
(nineteen combinations).

| Representation x vertex | Approximations | Case |
|---|---|---|
| cluster, on-site `U` | HF, 2B, GW, TPP, TPH | S1 |
| cluster, on-site `U` and non-local `V_ij` | HF, 2B, GW (the ladder channel of `V` is not delivered) | S2 |
| cluster, Kanamori | HF, 2B (GW, TPP, TPH reject a Kanamori cluster) | S3 |
| lattice, on-site `U (q)` | HF, 2B, GW, TPP, TPH | S4 |
| lattice, on-site `U (q)` and non-local `V (q)` | HF, GW (the momentum-space 2B takes the on-site `U` only; TPP, TPH reject `V`) | S5 |
| lattice, Holstein | Migdal | S6 |
| lattice, Hubbard-Holstein | 2B + Migdal | S7 |

Not supported: the cluster Migdal and Hubbard-Holstein, the lattice
Kanamori, and the channels not delivered in P7 and P8.

## 2. Unit tests: `src/driver/oneshot.rs`

| Case | Check | Measured | Threshold |
|---|---|---|---|
| O1 | the bare Hubbard atom (`mu = 0`, no hopping, six steps), one-shot 2B: `Sigma^M (tau) = - U^2 / 8` on the Matsubara axis, `Sigma^< = i U^2 / 8` and `Sigma^R = - i U^2 / 4` for `t >= t'` on every element | `0.0` on the three components | `1e-12` |
| O2 | the log: one `Iteration` event for the Matsubara component, one for the start-up block, four for the steps, no `Residual` event; `G0` equals the self-consistent solve of a zero self-energy | `0.0` | one event per component, `1e-14` |
| O3 | every coupling zero (2B with `U = 0`): the output equals `G0` | `0.0` | `1e-14` |

## 3. Integration tests: `tests/oneshot.rs`

Every case runs the one-shot mode and the self-consistent mode of the
approximation on the same grid at the scales `0`, `1`, `1 / 2` and
`1 / 4` of `lambda`: the output equals `G0` at the scale `0` (the
largest element distance, `0.0` in every channel), and the local
exponents of the Euclidean distances of `G` and of `Sigma` from the
self-consistent result lie in the windows of the channel. The distances
are listed at the scales `1 / 1/2 / 1/4`.

| Case | Configuration | Channel | `abs ( G - G_sc )`, exponent | `abs ( Sigma - Sigma_sc )`, exponent |
|---|---|---|---|---|
| S1 | the ring of `N = 4` as a real-space cluster at `mu = 1`, the quench `U: 0.5 -> 1` scaled by `lambda` | HF | `3.929e-4 / 9.595e-5 / 2.374e-5`, 2.015 | - |
| | | 2B | `3.919e-4 / 9.583e-5 / 2.372e-5`, 2.014 | `3.322e-4 / 4.150e-5 / 5.187e-6`, 3.000 |
| | | GW | the same as 2B, 2.014 | the same as 2B, 3.000 |
| | | TPP | `3.920e-4 / 9.584e-5 / 2.372e-5`, 2.014 | `3.310e-4 / 4.142e-5 / 5.182e-6`, 2.999 |
| | | TPH (the alternating ladder since 2026-12-03) | `3.919e-4 / 9.583e-5 / 2.372e-5`, 2.014 | `3.351e-4 / 4.169e-5 / 5.198e-6`, 3.003 |
| S2 | the same ring with the bonds `V_ij: 0.2 -> 0.4` scaled by `lambda` | HF | `2.964e-3 / 6.882e-4 / 1.671e-4`, 2.042 | - |
| | | 2B | `2.956e-3 / 6.876e-4 / 1.671e-4`, 2.041 | `7.604e-4 / 9.037e-5 / 1.104e-5`, 3.033 |
| | | GW | `2.956e-3 / 6.875e-4 / 1.671e-4`, 2.041 | `7.910e-4 / 9.447e-5 / 1.157e-5`, 3.029 |
| S3 | the two-site Kanamori cluster with two orbitals (`U = 0.5`, `U' = 0.3`, `J = 0.15`, scaled by `lambda`) | HF | `8.141e-2 / 2.140e-2 / 5.459e-3`, 1.971 | - |
| | | 2B | `8.164e-2 / 2.145e-2 / 5.466e-3`, 1.972 | `1.561e-3 / 2.049e-4 / 2.627e-5`, 2.963 |
| S4 | the ring of `N = 4` k points at `mu = 1`, the quench `U: 0.5 -> 1` scaled by `lambda` | HF, 2B, GW, TPP, TPH | the distances and the exponents of S1 (the real-space ring and its momentum-space form are the same system) | the exponents of S1: 3.000, 3.000, 2.999, 3.003 |
| S5 | the same lattice with the bond `V: 0.2 -> 0.4` scaled by `lambda` | HF | `2.964e-3 / 6.882e-4 / 1.671e-4`, 2.042 | - |
| | | GW | `2.956e-3 / 6.875e-4 / 1.671e-4`, 2.041 | `7.910e-4 / 9.447e-5 / 1.157e-5`, 3.029 |
| S6 | the ring of `N = 4` k points at `mu = 1`, the quench `g: 0.2 -> 0.4` scaled by `lambda`, `Omega = 1` | Migdal | `9.280e-7 / 1.554e-7 / 3.568e-8`, 2.123 (report, see the notes) | `9.575e-6 / 5.983e-7 / 3.740e-8`, 4.000 |
| S7 | the same lattice with `U = 0.5`, every coupling scaled by `lambda` | Hubbard-Holstein | `2.673e-4 / 6.867e-5 / 1.741e-5`, 1.979 | `1.794e-4 / 2.316e-5 / 2.942e-6`, 2.977 |
| S8 | the ring of `N = 4` k points at `mu = 1`, the quench `U: 0.5 -> 1`, one-shot 2B, the order 4 on the quick grid | the golden standard `tests/golden/p13-oneshot-2b-ring-quench.txt` (`t`, `N (t)`, `Re G^R (t, 0)`, `Im G^< (t, t)` of the first k point and spin per step) | reproduced to `0.0` | `1e-12` |

The frozen windows of the local exponent: `[1.7, 2.3]` for the `G` of
every channel with an instantaneous part, `[2.6, 3.4]` for the `Sigma`
of the second-order channels, `[3.6, 4.4]` for the `Sigma` of Migdal;
the zero-coupling output within `1e-14` of `G0`. Every integration case
checks the log of the one-shot run as O2. The release profile gives the
same exponents to the printed digits.

## 4. Notes

- The one-shot result is generally not conserving; no conservation law
  is checked in this stage.
- The first difference between the one-shot and the self-consistent
  result is the feedback of the density into the instantaneous part, of
  the order `U^2` in `G` for every channel with a Hartree field (the
  PLAN notes that the feedback of HF may differ at `U^2`); the two-time
  self-energy agrees to the second order and differs from the third.
- The distance of `G` of the Migdal channel is dominated by the
  difference of the truncation errors of the two evaluations of the
  self-energy (on the propagated `G` against on the free `G0`), of the
  order `g^2 h^k`: its exponent at these scales is 2.1 and is reported
  only; the two-time self-energy shows the feedback order `g^4`
  exactly.
- A ratio of the distances at the couplings of order one (the quench
  `U: 0.5 -> 1` itself) is not a measure of the order: the higher terms
  change it from 2.3 to 10.7 across the HF channels, and the largest
  element distance may pass from one element to another between the
  scales. The local exponent at `lambda = 0.1` with the Euclidean
  distance is the measure of the stage.
- The bare atom of O1 pins the sign of the Matsubara component of the
  two-time self-energy to `- U^2 / 8`, the value the perturbation
  theory gives for `U^2 / ( 4 z )`.
