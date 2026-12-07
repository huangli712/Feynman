# P9 acceptance case table: the k-space lattice model (single thread)

Scope of the stage (PLAN.md, P9): the lattice model in momentum space
(`src/model/lattice.rs`, `docs/theory/lattice.md`), the momentum-space
Hartree-Fock, second Born and GW (`src/sigma/kpoint_*.rs`), the
observables (`src/observables/lattice.rs`), the selected components
output (`src/output/components.rs`), the `[lattice]` table, the
integration tests `tests/lattice.rs`, the comparison with the `gw`
example of KadanoffBaym (`scripts/lattice-gw-vs-kb/`) and the measured
row of PLAN.md 6.4. The second Born in momentum space takes the on-site
`U` only; a non-local `V` is rejected by that channel.

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree), debug
build, quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`, `beta = 5`)
unless stated; the release profile (`nt = 40`, `ntau = 64`) passes the
same assertions with its own frozen thresholds. The measured values are
printed by the tests under `--nocapture`.

## 1. Unit tests

| Case | File | Check | Measured | Threshold |
|---|---|---|---|---|
| L1 | `model/lattice.rs` | `h_k` of the ring at `k = 0, pi / 2, pi` (`2 t cos k`) with and without the Peierls phase; the two-site cell carries the basis positions in the off-diagonal phases; the reciprocal vectors of a non-orthogonal two-dimensional lattice satisfy `a_i . b_j = 2 pi delta_ij`; the uniform grid lists `k_j = j 2 pi / N` with `Gamma` at the index `0` (the points `j >= N / 2` are the negative momenta), the weights `1 / N`, and folds `k - q`; `A(t)` of `E = sin(omega t)` by the Gregory weights of the order 4 equals `(cos omega t - 1) / omega`; `V(q) = 2 v cos q` of the nearest-neighbour chain; the velocity `v_k = 2 t sin k`; `SpinLayout::Bosonic` stores one block per point | exact / `1e-13` (`A`) | `1e-8` (`A`) |
| L2 | `config/lattice.rs`, `config/typed.rs`, `tests/cli.rs` | the `[lattice]` table: `nk`, `lattice`, `basis`, `orbitals`, `onsite`, `hopping` with the lattice vector `r` and the site-orbitals `oi`, `oj`, `u`, `v`, `mu`, the pulse table `[lattice.field]` and the drives `[[lattice.drive]]`; the lengths against `sites * orbitals`, the ranges of the terms, the dimensions of `nk`, `lattice` and `basis`, a degenerate lattice matrix, a term joining a site-orbital to itself with `r = 0`; the drive targets | exact | - |
| L3 | `output/components.rs` | a selected element `(k, spin, i, j)` of a `GreenSet` written in the text format of the library and read back: every stored element equals the source bit for bit; the selection index out of range panics | exact | - |
| L4 | `observables/lattice.rs` | the current of the free ring at `A = 0` equals `sum_k 2 t sin(k) f(eps_k - mu)` and `n_k = f(eps_k - mu)`; the kinetic energy of the free ring equals the direct sum | `1e-14` | `1e-12` |

## 2. Integration tests: `tests/lattice.rs`

| Case | Configuration | Check | Measured (quick / release) | Threshold (quick / release) |
|---|---|---|---|---|
| R1 | the ring of `N = 4` sites, `t = 1`, `mu = 1`, `U = 0`, the pulse `E0 = 1`, `omega = 6`, `t0 = 1`, `width = 0.5`, HF (a vanishing self-energy) | `n_k(t)` stay at `n_k(0)`; `j_plain(t) = sum_k w_k 2 t sin(k) n_k`; `j_peierls(t) = sum_k w_k 2 t sin(k - A(t)) n_k` (the direct references); `G^R_k(t, 0)` equals the free phase `-i exp(-i int (eps(k - A) - mu))` by the Gregory weights | `j`: `1.1e-16`, `2.8e-16`; `n_k`: `7.2e-3` / `2.0e-4`; phase: `1.8e-3` / `9.3e-5` | `j`: `1e-12`; `n_k` and phase: the truncation error of the free propagation, `2e-2` / `1e-3` |
| R2 | the rings `N = 2, 3, 4`, `U = 0`, no pulse | the Matsubara densities and `G^M(tau)` of the real-space sites against the exact diagonalization (`HubbardModel` at `U = 0`) | `7.2e-12`, `3.6e-12`, `3.6e-12` / `2.8e-12`, `1.4e-12`, `1.4e-12` | `1e-10` (the Fixpoint Matsubara method leaves `1e-11` with a vanishing self-energy) |
| R3 | the rings `N = 2, 3, 4`, the quench `U: 0 -> 2` at `mu = 1`, order 2, a short grid; HF, 2B and GW | `G` and `Sigma` of the k-space run against the real-space cluster run of the same approximation, component by component after the Fourier transform `G_ij = (1 / N) sum_k e^{i k (R_j - R_i)} G_k` | `G <= 1.4e-15`, `Sigma <= 5.2e-15` | `1e-10` |
| R4 | (a) the two-dimensional `2 x 2` ring (periodic in both directions, one site per cell) and (b) two cells of a two-site basis at `tau = (0, 1 / 2)` (a dimerized four-site ring), against the four-site cluster of the same geometry; HF, 2B and GW | as R3 in two dimensions and with the basis positions in the phases | `G <= 1.4e-15`, `Sigma <= 3.3e-15` (all six) | `1e-10` |
| R5 | the ring of `N = 4`, the quench `U: 0 -> 2`, with and without the pulse; GW | the phase enters the dispersion only: the vertex record of the GW run with the pulse is the one without the pulse, element by element on every step, `h_k(t)` is not | exact | - |
| R6 | the ring of `N = 4`, the quench of `U: 1 -> 2`, no pulse; 2B and GW | `N` and `E_tot` are conserved | 2B: `|dN| / N 3.0e-4`, `|dE| / N 6.3e-4` / `6.4e-6`, `3.3e-5`; GW: `3.2e-4`, `6.6e-4` / `7.0e-6`, `3.6e-5` | `2e-3`, `3e-3` / `1e-4`, `3e-4` |
| R7 | the ring of `N = 4`, `mu = 1`, `U` in `{0.5, 1, 2}`, no drive | the approximation error curves against the exact diagonalization (report), delivered to `docs/acceptance/approximation-error/p9/ring-4-equilibrium.txt` by the quick profile | report (below) | report |
| R8 | the ring of `N = 4`, `U: 0 -> 2` quench, 2B, order 4, the quick grid | the golden standard `tests/golden/p9-2b-ring-quench.txt` | `1.9e-15` | `1e-12` |
| R9 | a 2B run of the ring | the selected components written and read back cover exactly the selected `(k, spin, i, j)` and equal the elements of the run; the block of a `(k, spin)` round-trips bit for bit in the text format of the library | exact | - |
| R14 | the ring of `N = 4`, `U = 2`, the step `mu: 1 -> 1.3` at `t = 0`, HF; the orders 2 and 4 on the grid of the profile (the `mu(t)` lattice case of the task list, delivered after P15) | (i) the driven run against (ii) the same shift `-0.3` moved into the on-site energies at a fixed `mu`: the same discrete equation, every component of `G`; (iii) no `mu` drive: the occupations `n_{k sigma}(t)` of (i) equal the ones of (iii) (`[N, H_phys] = 0`) | (i) vs (ii) `5.2e-15`; (i) vs (iii) quick `5.2e-4` / `3.6e-6`, release `1.3e-3` / `1.2e-5` (order 2 / order 4) | `1e-12`; `2e-3` / `2e-5` (quick), `5e-3` / `5e-5` (release) |
| R16 | one site with two decoupled orbitals (the bands `-0.3`, `0.4`, the hoppings `-0.5`, `-0.3` of the ring `N = 4`), the quench `U: 0 -> 2` at `mu = 0.5`, order 2, a short grid; HF, 2B and GW (added 2026-12-05 with the correction of `cell_phase`) | the `2 x 2` blocks of `G` and `Sigma` of the two-orbital lattice against two single-orbital lattices: the diagonal elements equal the scalar blocks of the single-orbital runs and the off-diagonal ones vanish; the cell-periodic phases are built by site | hf `G 3.4e-16`; 2B `G 1.0e-15`, `Sigma 2.9e-15`; GW `G 9.7e-16`, `Sigma 2.9e-15` | `1e-12` |
| P | `8 x 8`, `nt = 400`, `ntau = 400`, GW, order 4, the release build (the downgraded measurement case, section 4) | the wall time and the peak resident memory (PLAN.md 6.4) | `10.5 min`, `5.84 GB` | report |

The error table of R7 (the density per site, summed over the spins, and
the double occupancy `d = E_U / U`; the exact diagonalization of the
four-site ring):

| `U` | `n` HF | `n` 2B | `n` GW | `n` ED | `d` HF | `d` 2B | `d` GW | `d` ED |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 1.460404 | 1.458653 | 1.458636 | 1.458849 | 0.533195 | 0.520944 | 0.520835 | 0.521990 |
| 1 | 1.339256 | 1.308558 | 1.303134 | 1.306891 | 0.448402 | 0.392857 | 0.385233 | 0.395533 |
| 2 | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 0.250000 | 0.169416 | 0.196609 | 0.137682 |

At `U = 3` the GW Matsubara loop does not converge (the error grows to
`1e2` in 500 iterations): the half-filled four-site ring is beyond the
RPA pole of the GW susceptibility, so `U = 3` is left out of the GW
columns.

## 3. The comparison with the `gw` example: `scripts/lattice-gw-vs-kb`

The same ring of `Nk = 4` k points, the quick grid, the solver order 4
and the pulse `E0 = 1`, `omega = 6`, `t0 = 0.5`, `width = 0.25`; the
observables of the example are per spin channel, the ones of Feynman are
divided by two. The largest deviation over the steps (release build):

| `U`, `V` | density | kinetic energy | interaction energy | plain current | Peierls-corrected current |
|---|---|---|---|---|---|
| 0, 0 | `4.7e-14` | `4.6e-14` | 0 | `1.5e-15` | `4.1e-15` |
| 1, 0.25 | `2.0e-3` | `1.3e-3` | `6.6e-2` | `3.9e-4` | `3.7e-4` |
| 2, 0.25 | `2.7e-3` | `7.2e-3` | `9.9e-2` | `1.7e-3` | `1.7e-3` |

The free case is the exact check of the pulse (the Gregory integral of
`A(t)`), the grid, the Peierls phase and the conventions of every
observable against the library; the interacting cases differ in the
vertex convention (the example has no spin structure, its screened
interaction has a `U^3` term, section 6 of the theory document) and are
a report.

## 4. The measurement case (PLAN.md 6.4)

Precheck: the `8 x 8` ring (`64` k points) at `nt = ntau = 400` with GW,
order 4, the release build, peaks at `5.84 GB` (`91 MB` per k point: the
two spin channels of `G` and of `Sigma`, the cell-periodic copy and the
seven bosonic sets of the GW workspace, 13 scalar contours of
`(nt + 1)(nt + 2) + (ntau + 1)(nt + 2)` complex numbers each, plus the
shared workspaces) in `10.5 min`. The measurement case `16 x 16` needs
`23.3 GB` by the same count, more than the `18 GB` available on the
machine at the time of the measurement (30 GB installed, 12 GB in use
otherwise). The next candidate `12 x 12` peaks at `13.1 GB` (measured)
but takes more than one hour single-threaded (step 195 of 400 after
`34.5 min`; the corrector iterations of a step cost `O(ntau t + t^2)`);
its corrector loop also stalls at the rounding floor `1.2e-12` of the
`nt = 400` grid against the `1e-12` step tolerance of the harness at
that step. The downgraded measurement case of P9 and P10 is therefore
the `8 x 8` grid: `10.5 min`, `5.84 GB`, recorded in PLAN.md 6.4.

## 5. Notes

- The momentum sums of the self-energies are taken in the
  cell-periodic gauge and the contractions `Sigma = i G W` are elementwise
  in the site-orbitals (theory document, sections 1, 5 and 6). Both are
  invisible for one site per cell at the origin and were found by case
  R4 (b): without the gauge change the real-space elements between
  different basis sites were off by `9 %` after the Fourier transform,
  with the matrix-product contraction by `0.3` in the maximum norm.
- The kinetic energy uses the one-particle Hamiltonian under the Peierls
  phase, the one-particle part of `<H>`; the field-free trace was off by
  `4.3e-3` against the `gw` example in the free case (section 3).
- The thresholds of the conservation cases and of the free propagation
  are calibrated in this stage and frozen per profile.
