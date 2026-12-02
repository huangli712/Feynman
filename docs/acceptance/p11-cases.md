# P11 acceptance case table: the T-matrix approximations in momentum space

Scope of the stage (PLAN.md, P11): the particle-particle and
particle-hole ladders of the lattice in momentum space with the on-site
`U` alone (`src/sigma/kpoint_ladder.rs`, `kpoint_tpp.rs`,
`kpoint_tph.rs`, `docs/theory/kpoint_ladder.md`), the integration cases
of `tests/lattice.rs` and `tests/threading.rs`, the golden standard and
the measured row of PLAN.md 6.4. The ladder channel of a non-local `V`
is not delivered and rejected.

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

| Case | Configuration | Check | Measured (quick) | Threshold |
|---|---|---|---|---|
| R10 | the rings `N = 2, 3, 4`, the quench `U: 0 -> 2` at `mu = 1`, order 2, `nt = 5`, `ntau = 8`; TPP and TPH | `G` and `Sigma` of the k-space run against the real-space cluster run of `TMatrixPP` and `TMatrixPH`, component by component after the Fourier transform (`docs/theory/kpoint_ladder.md`, section 4: the cluster matrices are circulant, their eigenvalues are the momentum-space quantities) | `G <= 1.4e-15`, `Sigma <= 5.9e-15` (six configurations) | `1e-10` |
| R11 | the ring of `N = 4`, the quench of `U: 1 -> 2`, TPP and TPH, a grid of `10` steps (order 2 quick, order 4 release) | `N` and `E_tot` are conserved | TPP `|dN| / N 1.2e-4`, `|dE| / N 3.0e-4`; TPH `1.7e-4`, `1.4e-4` | `2e-3`, `3e-3` (quick) / `1e-4`, `3e-4` (release) |
| R12 | the ring of `N = 4` at `mu = 1`, the free Green's function as the input, `U` in `{0.2, 0.1}` (`ntau = 32`, order 1) | the weak-coupling coefficient: the Matsubara component of `Sigma` of a ladder minus the one of the second Born starts at `U^3` (the `U^2` term is the second Born, the `U^4` term vanishes for the spin-symmetric input), so halving `U` divides it by `8` | TPP `1.694e-4 -> 2.172e-5`, ratio `0.128`; TPH `1.528e-4 -> 1.941e-5`, ratio `0.127` | the ratio in `[0.10, 0.14]` |
| R13 | the ring of `N = 4`, `U: 0 -> 2` quench, TPP, order 4, the quick grid | the golden standard `tests/golden/p11-tpp-ring-quench.txt` | `0.0` | `1e-12` |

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
