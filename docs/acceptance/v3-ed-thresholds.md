# Finite-coupling thresholds against the exact diagonalization

*Stage*: W5 of `.omo/plans/feynman-v3-capabilities.md` (the v3 plan).
*Date*: 2026-12-04. *Baseline*: Feynman `1eed2a9` with the uncommitted
tree of v2 and v3, KadanoffBaym `9ba596d`.

The report tables of the v2 stages (`tests/lattice.rs` R7 and R15,
`tests/kanamori_ladder.rs`, `tests/holstein.rs` H5 and H10,
`tests/flex.rs` and `tests/toa.rs`) compare the site density and the
double occupancy with the exact diagonalization at finite coupling but
assert nothing; the automatic comparisons with the exact solution were
limited to `U = 0` and to the weak-coupling expansions. This stage turns
the finite-coupling comparisons into assertions. The thresholds are three
times the deviations measured on the baseline, per profile for the cases
that run on the grid of the profile.

## 1. The criterion that evolves

On a uniform ring the site density is pinned: the particle number is
conserved and the translation symmetry keeps every site at the same
density, for the approximation as for the exact solution, so a comparison
of `n(t)` carries no information. The criteria are the quantities that do
evolve after the quench:

- the occupations `n_k (t)` of the k points other than `k = 0` (the sum
  over the k points is the pinned cell density), on the exact side from
  the real-time density matrices by the Fourier transform of the k-space
  run, `n_k = ( 1 / N ) sum_{ij} e^{ - i k (R_i - R_j) } rho_{ij} (t)`.
  `RealTimeEvolution::density_matrix_values` (`src/ed/hubbard.rs`) is new:
  it keeps the full phase of the evolved state, where the older
  `density_operator` keeps its real part alone, which suffices for the
  real symmetric observables (the densities and the double occupancies)
  but would lose the imaginary part of the off-diagonal elements;
- the double occupancy per site, `d (t) = E_pot (t) / U`, the potential
  energy of the approximation against the exact
  `sum_i < n_{i up} n_{i down} > / N`.

## 2. Case E1: the lattice approximations on the ring quench

The ring of `N = 4` with the hopping `- 1` at `mu = 1` on the quench
`U: 0 -> 1` at `t = 0` (away from the poles of the ladders: the cell
density before the quench is about `1.5`), on the grid of the profile
(quick: the solver order 2 on the coarse grid, release: the order 4 on
the production grid). The largest deviations over the steps:

| Approximation | quick: `max |n_k - ED|` | quick: `max |d - ED|` | release: `max |n_k - ED|` | release: `max |d - ED|` |
|---|---|---|---|---|
| HF | `4.749e-2` | `2.587e-2` | `4.749e-2` | `2.722e-2` |
| 2B | `1.132e-2` | `5.265e-3` | `1.138e-2` | `5.668e-3` |
| GW | `1.364e-2` | `6.412e-3` | `1.371e-2` | `6.814e-3` |
| TPP | `1.339e-2` | `6.902e-3` | `1.452e-2` | `7.858e-3` |
| TPH | `3.268e-2` | `1.517e-2` | `3.382e-2` | `1.647e-2` |
| TOA | `3.978e-3` | `2.829e-3` | `4.384e-3` | `2.906e-3` |
| FLEX | `1.431e-2` | `6.404e-3` | `3.582e-2` | `2.040e-2` |

The assertions of `tests/ed_thresholds.rs::e1_ring_quench_against_the_exact_evolution`
are `E1_THRESHOLDS`, three times these values (quick and release). The
two profiles differ in the grid and in the solver order, so their
deviations are the error of the approximation plus the discretization
error of the grid; they agree for every approximation but FLEX, whose
release deviation is two and a half times its quick one (the order 4 on
the finer grid does not improve it: the deviation is the error of the
approximation at this coupling, consistent with the larger `U^4` channel
resummation of FLEX recorded in `v2-flex.md`).

## 3. Case E2: the Kanamori ladders on the atom with a hopping

The symmetric Kanamori atom without a hopping is not a criterion: its
equivalent orbitals and spins carry densities fixed by the particle
numbers of the initial state (`[H, N] = 0`), and a uniform quench of
`U, U', J` leaves the thermal state invariant (the Hamiltonians before
and after the quench commute), so nothing evolves away from half filling
either. The case takes the atom with the inter-orbital hopping `- 0.5`
(`hopping_atom` of `tests/kanamori_ladder.rs`), `U' = 0.2`, `J = 0.1`,
`1.4` electrons before the quench (`mu = 0.141689`), and quenches `U`
alone: `U: 1 -> 2`. The exact solution confirms first that the criteria
evolve: the exact interaction energy moves from `0.153234` to `0.292045`
(the release profile, with its longer time: from `0.146015`) and the
largest change of an exact double occupancy `d_{m up m' down} (t)` is
`3.9e-2` (`4.1e-2`).

*Deviation from the plan.* The plan names the double occupancies
`d_{m up m' down} (t)` as the criterion. They are computed on the exact
side, but no output of the approximations gives them: the ladders provide
the one-body density matrix and the interaction energy, and the
expectation value of a pair projector is not a functional of `G` alone.
The criteria compared are therefore the interaction energy `E_int (t)`
(the only two-body observable of the run) and the occupations of the
bonding and the antibonding orbital, `n_+ (t)` and `n_- (t)`, the
eigenvalues of the `2 x 2` orbital block of the density matrix summed over
the spins, which the hopping makes evolve. The largest deviations over
the steps:

| Channel | quick: `max |E_int - ED|` | quick: `max |n_+- - ED|` | release: `max |E_int - ED|` | release: `max |n_+- - ED|` |
|---|---|---|---|---|
| GW | `8.395e-2` | `5.099e-2` | `2.517e-1` | `2.191e-1` |
| TPP | `1.852e-1` | `1.114e-1` | `2.000e-1` | `1.261e-1` |
| TPH | `2.326e-1` | `1.187e-1` | `3.779e-1` | `2.646e-1` |

The assertions are `E2_THRESHOLDS`, three times these values. The
deviations are large: at `U` between `1` and `2` the Kanamori ladders are
poor on this atom (they stay behind the second Born from `U = 1` on the
symmetric atom too, `p8-cases.md`); the release deviations exceed the
quick ones because the production grid runs five times longer, and the
error keeps growing. The thresholds document the error; they are not a
statement of agreement.

## 4. Cases H5 and H10: Migdal and Hubbard-Holstein

The report tables of `tests/holstein.rs` now assert their deviations
(their grids are fixed, so the thresholds hold in both profiles):

| Case | `max |n - ED|` | `max |x - ED|` | `max |n_ph - ED|` | `max |E - ED|` | other |
|---|---|---|---|---|---|
| H5, the atom | `2.222e-3` | `1.297e-3` | `1.421e-3` | `E_ep`: `4.929e-3` | `G^M`: `1.927e-3` |
| H5, the dimer | `5.818e-6` | `4.641e-7` | `6.738e-4` | `E_ep`: `3.012e-3` | `G^M`: `9.134e-6` |
| H10, the atom | `4.427e-3` | `3.541e-3` | `3.790e-2` | `E_U`: `2.790e-2` | - |
| H10, the dimer | `2.440e-5` | `6.765e-6` | `2.509e-3` | `E_U`: `6.403e-3` | - |

The thresholds in the cases are three times these values. The one-electron
atom H9 carries its threshold since N4 (`1.75e-1`, the error of the
second Born at `U = 2`).

## 5. Files and gates

- `src/ed/hubbard.rs`: `RealTimeEvolution::density_matrix_values` and
  `density_matrix` (the full phase), the unit cases
  `evolution_density_matrix_stationary_and_conserved` and
  `free_quench_density_matrix_matches_the_one_particle_evolution` (a free
  hopping quench of the dimer against the one-particle evolution, phases
  included).
- `tests/ed_thresholds.rs` (new): the cases E1 and E2 with the thresholds
  and the measured comments.
- `tests/holstein.rs`: H5 and H10 with their thresholds.
- Gates of the stage: `cargo fmt --check`, `cargo clippy --all-targets
  -- -D warnings`, the quick profile and the release profile, recorded in
  `docs/acceptance/v3-index.md`.
