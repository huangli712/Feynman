# P10 acceptance case table: the threads over the k points

Scope of the stage (PLAN.md, P10): the chunked parallel loop
(`src/driver/threading.rs`, `docs/theory/threading.md`), the library
solvers of the driver on the chunks (`src/driver/solve.rs`), the
momentum-space Hartree-Fock, second Born and GW on the chunks
(`src/sigma/kpoint_*.rs`), the integration tests `tests/threading.rs`
and the measured row of PLAN.md 6.4 with four threads.

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree), debug
build, quick profile (`h = 0.05`, `beta = 5`) unless stated; the
release profile passes the same assertions. The tests use at most four
threads. The measured values are printed by the tests under
`--nocapture`.

## 1. Unit tests: `driver/threading.rs`

| Case | Check | Measured | Threshold |
|---|---|---|---|
| H1 | `chunks(threads, len)` covers `0..len` without overlap and in order, with sizes differing by one at most, for `threads` in `{1, 4, 8}` and `len` in `{0, 1, 3, 4, 7}`; `chunks(4, 11) = [0..3, 3..6, 6..9, 9..11]` | exact | - |
| H2 | `for_chunks_with(threads, ...)` writes every item exactly once, with the workspace of its chunk, and hands every chunk its start index | exact | - |
| H3 | `for_chunks(threads, ...)` without a workspace sees every item once | exact | - |

## 2. Integration tests: `tests/threading.rs`

| Case | Configuration | Check | Measured (quick) | Threshold |
|---|---|---|---|---|
| T1 | the ring of `4` k points, the `4 x 4` square lattice and the two-site basis (two k points), the quench `U: 0 -> 2`, `mu = 1`, order 2, `nt = 5`, `ntau = 8`; HF, 2B and GW | the runs with `threads = 1` and `threads = 4`: the largest element difference of `G` and of `Sigma` over the four components and every block, and the log events (the accepted iterations and their errors; the predictor carries no error) | `G 0.0`, `Sigma 0.0`, the same events (nine configurations: 27 to 40 events; extended in P11 by TPP and TPH and in P12 by Migdal and Hubbard-Holstein with the constant `g = 0.3`, `Omega = 1` at every q point: 21 configurations, all `0.0`, `docs/acceptance/p12-cases.md` section 3) | `1e-12`, identical events |
| T2 | the four-site cluster (the ring of `N = 4` as a real-space cluster), GW, the same grid | `threads = 4` against `threads = 1`: the single-thread path | `G 0.0`, `Sigma 0.0` | `1e-12` |
| T3 | the `4 x 4` square lattice, GW, order 4, the quick grid (`nt = 20`, `ntau = 24`) | the wall time of one thread against four (report) and the same number of events | `4.1 s` against `1.9 s` (debug) | the same events |

## 3. The measurement case (PLAN.md 6.4)

The common configuration of P9 and P10 (the `8 x 8` square lattice,
`nt = ntau = 400`, GW, order 4, the release build) with one thread and
with four threads; the numbers are in PLAN.md 6.4 and in section 5.

## 4. Notes

- The agreement is bit for bit, not only to `1e-12`: every sum over the
  blocks is taken inside the chunk that owns the result
  (`docs/theory/threading.md`, section 2), so the cut changes nothing in
  the arithmetic.
- The real-space cluster keeps its single-thread path by construction
  (one k point, one chunk), and the momentum-space approximations keep
  the equations and the conventions of `lattice.md`; the goldens of P9
  (`tests/golden/p9-2b-ring-quench.txt`) and the lattice suite pass
  unchanged.

## 5. The measured speedup

Measured with `scripts/lattice-bench` on the `8 x 8` square lattice
(`64` k points), `nt = ntau = 400`, GW, order 4, the release build, on
the machine of PLAN.md 6.4 (Core Ultra 5 125H: 4 P cores with two
threads and 10 E-core threads, 30 GB; the background load of the other
sessions on the machine is not controlled); the corrector loop runs
with `step_tol = 1e-10` (the `1e-12` of the quick profile sits at the
rounding floor of the change of the row on a 400-step grid):

| Threads | Wall time | Stages | Peak resident memory | Speedup |
|---|---|---|---|---|
| 1 | `17.8 min` (`1066.9 s`) | Matsubara + start `266.4 s` (16 + 9 iterations), propagation `800.3 s` (1572 corrector iterations); the approximation `378 s`, the library solvers `420 s`, the rest `1.8 s` | `5.84 GB` | - |
| 4 | `7.1 min` (`425.0 s`) | `84.6 s` (the same 16 + 9 iterations), `340.2 s` (the same 1572 corrector iterations); `160 s`, `179 s`, `1.7 s` | `5.84 GB` | `2.51x` (`3.15x` / `2.35x` by stage) |

The `N(t_max)` of the two runs is `0.803310923916` to the twelve printed digits.

The speedup is bounded by the machine, not by the loops: on the `8 x 8`
lattice with `nt = ntau = 80` (the same stages, 16 Matsubara and 9 start
iterations, 308 corrector iterations) the serial part of the driver
(the copies, the error norms and the mixing between the parallel loops)
is `0.12 s` of `17 s`, and both parallel parts scale alike: the
approximation `10.4 s -> 4.9 s`, the library solvers `6.5 s -> 3.0 s`
(one against four threads). A pure-arithmetic micro-benchmark on the
same machine at the same time (`1` against `2` and `4` threads of
independent multiply-add chains, no memory traffic) takes `0.40 s`,
`0.57 s` and `0.82 s`, i.e. `1.4x` and `1.95x`: the all-core frequency
and the background load are the limit. The propagation itself is
dominated by the pairwise bubble kernels (`45 %` of the samples: the
polarization `P_q` and the contraction `Sigma_k`, both parallel over
the chunks) and the library convolutions (`30 %`).
