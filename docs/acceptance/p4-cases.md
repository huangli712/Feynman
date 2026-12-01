# P4 acceptance case table: the self-written kernels

Scope of the stage (PLAN.md, P4): `src/kernels/` with the pairwise
contraction of bubble diagrams (`bubble`), the pointwise product and the
clearing of a step (`hadamard`) and the momentum-sum accumulation
(`sum`); the migration of the second Born approximation
(`src/sigma/born2.rs`) from the minimal on-site kernel of P3 to them.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
debug build for the unit tests, release build for the benchmark. The
measured values are printed by the tests under `--nocapture`.

## 1. Unit tests: `src/kernels`

Every kernel works at one time step on the stored elements (the
Matsubara component at `MATSUBARA`; otherwise the retarded row, the
lesser column and the lmix row), accumulates into its destination and
takes borrows that never cross.

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| U1 | `bubble.rs` | `pairwise_kernels_match_the_library`: `bubble1_step` and `bubble2_step` against the element-wise `bubble1` and `bubble2` of the library, one pair per element with random lines of `A` and `B` (the off-diagonal elements included), on random complex `3 x 3` and `4 x 4` two-time functions at `MATSUBARA`, at the start-up steps and at the propagation steps; a weight scales the result, doubled pairs accumulate, a cleared destination equals the reference and keeps its other steps, `clear_step` zeroes the elements of the step only | 0 | 1e-14 |
| U2 | `bubble.rs` | `eight_threads_match_the_single_thread`: both kernels on a set of 8 blocks, one scoped thread per destination block, against the sequential call | 0 | 1e-14 |
| U3 | `hadamard.rs` | `hadamard_matches_the_naive_loops`: `C = alpha C + beta (A ⊙ B)` against the naive loops on every element of the step, for a zero and a nonzero destination | exact | - |
| U4 | `sum.rs` | `sum_step_matches_the_clone_based_reference`: the in-place sum of 4 sources into 3 destinations against the clone-based reference, at `MATSUBARA` and at every step, for a zero and a nonzero destination; the Matsubara component is untouched by the real-time steps | 9.2e-16 | 1e-14 |
| U5 | `sum.rs` | `eight_threads_match_the_single_thread`: `sum_step_parallel` on 8 threads and `sum_step_chunk` against `sum_step`, including more threads than points | 0 | 1e-14 |
| U6 | `sigma/born2.rs` | `kernel_matches_the_library_bubbles`: the second Born self-energy formed by the kernels (`P = -bubble1(G, G)`, `W = S ⊙ P`, `Sigma = bubble2(G, W)`) against the composition of the library's bubbles on the free `G` of a random Hermitian Hamiltonian, at `MATSUBARA` and at every step | 0 | 1e-14 |

The exact agreement of U1 and U6 (every digit) comes from the kernels
transcribing the reads and the arithmetic of the library element by
element; the random functions of U1 do not satisfy any adjoint relation,
which is what fixes the reads of the transposed storage elements and the
conjugations.

*Index convention of a pair*: `bubble1` reads the lines `b1 b2` of `B`
swapped as `B[b2, b1]`, the partner line of the polarization; `bubble2`
reads `B` at the output element `(c1, c2)` itself, the screened
interaction that goes with the line `(c1, c2)` of `G`.

## 2. Benchmark (report only)

`cargo test --release --lib bench_sum -- --ignored --nocapture`:
the momentum sum over the whole contour of `16 x 16` blocks with 8
source and 8 destination points (`nt = 40`, `ntau = 32`).

| Form | Time |
|---|---|
| in place, one thread | 65.4 ms |
| in place, 8 threads | 22.4 ms |
| clone-based (a copy of one source block per source and destination) | 15.2 s |

Ratio clone-based against in place: 232. The clone-based form copies a
whole contour function to use the elements of one step, which is where
the factor comes from; a form copying a whole set of 8 blocks per source
and destination (the first version of the benchmark) is another 8 times
slower and was replaced.

## 3. Migration regression: `tests/born2.rs`

The second Born approximation now runs on the kernels; the acceptance
suite of P3 passes unchanged, including the golden file
`tests/golden/p3-2b-chain-quench.txt` (6 passed, 1 ignored in the quick
profile). The vertex function `S_{a b}(t_1, t_2) = U_i(t_1) U_j(t_2)`
carries the time-dependent couplings of a driven cluster; `U2` of P3
(`weak_coupling_scaling`) passes as before.
