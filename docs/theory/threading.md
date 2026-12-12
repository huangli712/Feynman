# The threads over the k points (P10)

The parallel loop of the momentum-space runs (`src/driver/threading.rs`):
the chunks of the k points, the synchronization points of PLAN.md section
4.2, the fixed order of the reductions and the workspaces of the
threads. The equations are unchanged; the threads reproduce the
single-thread numbers bit for bit.

## 1. The chunks

The blocks of a `BlockSet` (the `GreenSet` of the solver, the two-time
self-energy, the bosonic sets of an approximation) are stored k point by
k point (`greens.rs`, `as_mut_slice`). A parallel loop cuts the index
range `0..n` into `min(threads, n)` contiguous chunks, the first
`n mod n_chunks` of them one item longer (`chunks`), and runs one thread
per chunk (`std::thread::scope`) with a workspace of its own
(`for_chunks_with`: one workspace per chunk, shared by the items of the
chunk); a loop over a single chunk runs inline, so the real-space
cluster (one k point) and `threads = 1` never spawn a thread. `threads`
is the setting of the `[solver]` table, by default the number of the
available cores.

## 2. The synchronization points

Within a corrector iteration the order of PLAN.md section 4.2 is kept:
the self-energy of every k point is evaluated from one snapshot of `G`,
and `G` is updated only after `Sigma` is complete. Concretely, with
`G` read-only during the evaluation of the approximation,

1. the instantaneous fields and the bubbles of all k points: the cell
   densities `n_sigma = sum_k w_k rho_{k sigma}` are summed in the order
   of the k points (the sum crosses the chunks), then the Hartree-Fock
   blocks, the cell-periodic copy and the polarizations `P_q` are
   written chunk by chunk, the sum over `k` of a `P_q` inside the chunk
   that owns `q`;
2. the auxiliary quantities and `Sigma`: the two VIE2 channels of the
   GW are solved and screened k point by k point, each k point with the
   history of its own kernel and solution (nothing is shared between the
   k points), and the contraction `Sigma_k = i sum_q w_q G_{k - q} W_q`
   is summed over `q` inside the chunk that owns `k`;
3. the update of `G`: the library solvers of the driver (`dyson_mat`,
   `dyson_start`, `dyson_timestep_ws`) run block by block on the
   chunks, one `DysonWorkspace` per chunk (V23b of the v5 plan), and the
   predictor (`extrapolate_timestep`) and the mixing run on the same
   chunks.

Every sum over the blocks is taken inside the chunk that owns the
result; the only quantities that cross the chunks are the cell densities
and the error norms of the driver (a maximum over the blocks), both
independent of the cut. The numbers of the loops therefore do not
depend on the number of threads, and the runs with `threads = 1` and
`threads = N` agree bit for bit (`docs/acceptance/p10-cases.md`, T1).

## 3. The workspaces

One `DysonWorkspace` of the driver serves the blocks of a chunk (V23b of
the v5 plan): the library keeps no input of a block in it, it is pure
scratch, so the blocks of a chunk share it and the numbers do not
change. The cache of the `f_0 B^M` blocks of the Matsubara component,
keyed by its inputs, belongs to `ConvWorkspace` and to
`convolution_timestep` alone, the routine of the phonon kernels: it
compares its inputs on every use and rebuilds itself when they change,
and the Migdal part keeps one such workspace per equation and per chunk.
The GW keeps one `Vie2Workspace` of the library per chunk, reset before
every propagation solve as before. The library has two global caches,
both protected by a mutex (PLAN.md, P10: the integrator weights and the
Fourier plans), neither on the propagation path, so its calls from
several threads do not race and do not contend.

## 4. What stays single-threaded

The real-space cluster approximations (`hf.rs`, `born2.rs`, `gw.rs`,
`tpp.rs`, `tph.rs`, `kanamori.rs`) hold one k point, so every chunking
yields a single chunk; the Matsubara acceleration (`anderson.rs`) works
on the flat Matsubara vector of all blocks and is not chunked. The
momentum-sum kernel of the exchange ladder (`kernels/sum.rs`) has its
own parallel form since P4.
