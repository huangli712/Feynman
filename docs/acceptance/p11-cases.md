# P11 acceptance case table: the T-matrix approximations in momentum space

Scope of the stage (PLAN.md, P11): the particle-particle and
particle-hole ladders of the lattice in momentum space with the on-site
`U` alone (`src/sigma/kpoint_ladder.rs`, `kpoint_tpp.rs`,
`kpoint_tph.rs`, `docs/theory/kpoint_ladder.md`), the integration cases
of `tests/lattice.rs` and `tests/threading.rs`, the golden standard, the
approximation-error tables of the ladders (R15, delivered after P15), the
measured row of PLAN.md 6.4 and the note that the ladder channel of a
non-local `V` is not delivered and rejected.

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree), debug
build, quick profile unless stated; the release profile passes the same
assertions. The stage was kept small on request (the machine shares its
memory and cores with other processes): every case runs on the rings of
`N = 2, 3, 4` or the `4 x 4` square lattice, and the measurement uses
`nt = ntau = 100`. The measured values are printed by the tests under
`--nocapture`.

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `sigma/kpoint_tpp.rs`, `kpoint_tph.rs` | a lattice with a non-local `V` term is rejected by the constructor of `KPointTPP` and of `KPointTPH` (the ladder channel of `V` is not delivered) | panics | - |

## 2. Integration tests: `tests/lattice.rs`

*Correction of 2026-12-03.* The momentum-space particle-hole ladder is
the alternating series since 2026-12-03 (`tph.md`, section 2): the TPH
numbers of R11, R12, R15 and of the equilibrium table below are those
measured after the correction.

| Case | Configuration | Check | Measured (quick) | Threshold |
|---|---|---|---|---|
| R10 | the rings `N = 2, 3, 4`, the quench `U: 0 -> 2` at `mu = 1`, order 2, `nt = 5`, `ntau = 8`; TPP and TPH | `G` and `Sigma` of the k-space run against the real-space cluster run of `TMatrixPP` and `TMatrixPH`, component by component after the Fourier transform (`docs/theory/kpoint_ladder.md`, section 4: the cluster matrices are circulant, their eigenvalues are the momentum-space quantities) | `G <= 1.4e-15`, `Sigma <= 5.9e-15` (six configurations) | `1e-10` |
| R11 | the ring of `N = 4`, the quench of `U: 1 -> 2`, TPP and TPH, a grid of `10` steps (order 2 quick, order 4 release) | `N` and `E_tot` are conserved | TPP `|dN| / N 1.2e-4`, `|dE| / N 3.0e-4`; TPH `2.5e-4`, `1.5e-4` | `2e-3`, `3e-3` (quick) / `1e-4`, `3e-4` (release) |
| R12 | the ring of `N = 4` at `mu = 1`, the free Green's function as the input, `U` in `{0.2, 0.1}` (`ntau = 32`, order 1) | the weak-coupling coefficient: the Matsubara component of `Sigma` of a ladder minus the one of the second Born starts at `U^3` (the `U^2` term is the second Born, the `U^4` term vanishes for the spin-symmetric input), so halving `U` divides it by `8` | TPP `1.694e-4 -> 2.172e-5`, ratio `0.128`; TPH `1.634e-4 -> 2.007e-5`, ratio `0.123` | the ratio in `[0.10, 0.14]` |
| R13 | the ring of `N = 4`, `U: 0 -> 2` quench, TPP, order 4, the quick grid | the golden standard `tests/golden/p11-tpp-ring-quench.txt` | `0.0` | `1e-12` |
| R15 | the ring of `N = 4`, `mu = 1`: (a) the quench `U: 0 -> 2` in time and (b) the equilibrium at `U` in `{0.5, 1, 2, 3}`; TPP and TPH, the solver order 4 on the fixed quick grid (`nt = 20`, `ntau = 24`; `nt = 4` in (b)), delivered after P15 | the approximation-error tables against the exact diagonalization (report): (a) `n` and `d` per site against the exact real-time evolution, (b) against the exact thermal state; `docs/acceptance/approximation-error/p11/ring-4-quench.txt` and `ring-4-equilibrium.txt`, the columns `x approximation observable approximation reference difference` with `x` the time or `U` | (a) worst `|n_approx - n_exact|`: TPP `2.9e-5`, TPH `9.4e-6`; (b) below | report |

The equilibrium table of R15 (b) (the density per site, summed over the
spins, and the double occupancy `d = E_U / U`; the exact diagonalization of
the four-site ring):

| `U` | `n` TPP | `n` TPH | `n` ED | `d` TPP | `d` TPH | `d` ED |
|---|---|---|---|---|---|---|
| 0.5 | 1.458971 | 1.458472 | 1.458849 | 0.522789 | 0.519887 | 0.521990 |
| 1 | 1.316438 | 1.291695 | 1.306891 | 0.408270 | 0.367409 | 0.395533 |
| 2 | 1.000000 | 1.000000 | 1.000000 | 0.193998 | 0.113435 | 0.137682 |
| 3 | 0.849333 | 0.897227 | 0.958015 | 0.119350 | 0.033667 | 0.092165 |

## 3. The threads: `tests/threading.rs`

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| T1 (extended) | the ring of `4` k points, the `4 x 4` square lattice and the two-site basis, the quench `U: 0 -> 2`, order 2, `nt = 5`, `ntau = 8`; TPP and TPH added to HF, 2B and GW | `threads = 1` against `threads = 4`: `G`, `Sigma` and the log events | `G 0.0`, `Sigma 0.0`, the same events (39 to 40) | `1e-12`, identical events |

## 4. The measurement case (PLAN.md 6.4)

Kept small on request (the machine shares its memory and cores with
other processes): the `4 x 4` square lattice (`16` k points),
`nt = ntau = 100`, order 4, the release build, one thread, measured by
`scripts/lattice-bench` with `/usr/bin/time`:

| Approximation | Stages | Wall time | Peak resident memory |
|---|---|---|---|
| TPP | Matsubara + start `6.2 s` (18 + 9 iterations), propagation `4.1 s` (397 corrector iterations) | `10.3 s` | `105 MB` |
| TPH | `5.3 s` (16 + 9 iterations), `4.3 s` (399 corrector iterations) | `9.6 s` | `105 MB` |

The memory is the one of the GW of the same grid (five bosonic sets per
`(q, spin)`, the same order as the seven bosonic sets per k point of
the GW); the `8 x 8` and `nt = 400` case of P9 and P10 was not run for
the ladders (it would take about `64 / 16` times the k points and `16`
times the time axis of the measurement above).

## 5. Notes

- The ring comparison (R10) is the acceptance test of the stage: the
  momentum-space ladders are the cluster ladders of P6 in the site
  basis, so the weak-coupling coefficients, the conservation and the
  ladder expansions verified for the cluster in `p6-cases.md` carry over
  to the rounding level; R11 and R12 restate the conservation and the
  `U^3` term directly in momentum space.
- The bosonic block of a channel `(q, spin)` is `s x s` (`s` the
  site-orbitals of the cell), not `n_k x n_k`: the cluster matrices are
  circulant in the cell index for the translation-invariant lattice and
  the uniform `U`, so the ladder closes on each momentum `q` separately
  (`docs/theory/kpoint_ladder.md`, section 2). The memory therefore
  scales linearly, not quadratically, with the number of k points.
- A first version of R12 compared the self-consistent Matsubara
  densities of a ladder and of the second Born; the ratio came out as
  `0.094` because the self-consistent density carries all powers of `U`
  through the Hartree feedback. The fixed-input form (the free Green's
  function) isolates the coefficient and gives `1 / 8` to `2 %`.
