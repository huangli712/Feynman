# v3 W8c acceptance: the cross diagram of the Hubbard-Holstein approximation

Scope of the stage (W8c of `.omo/plans/feynman-v3-capabilities.md`): the
cross diagram of the Hubbard-Holstein approximation, of the order `U g^2`
(one on-site `U` vertex and one phonon line), the approximation
`2b+migdal+cross` of the `hubbard-holstein` table (`src/sigma/cross.rs`):
its self-energy, its phonon polarization and its energy as the pieces of
one skeleton functional, through the public API. The plan names
`docs/theory/hubbard-holstein.md`, which does not exist; the theory of
the combination lives in `docs/theory/migdal.md`, so the diagram is
documented in its section 4.1. The sign of the self-energy was settled
against the exact diagonalization (H11) and the split of the energy of
the diagram between the two interaction columns by the conservation
(H13). The first version went through three rounds of review (six, three
and no blocking findings).

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate, `beta = 5`. The conservation case
uses the grid `nt = 40`, `tmax = 0.5` with the solver order of the active
profile (2 in the quick profile, 4 in the release profile); the sign case
uses the fixed grid of the quick profile at the order 2 and the exact
diagonalization with `M = 8` phonons per site. The measured values are
printed by the tests under `--nocapture`; both profiles pass the same
assertions (quick 632 passed / 0 failed / 24 ignored, release 632 / 0 /
24).

## 1. The configuration diagnostic

`src/config/typed.rs::tests::unsupported_combinations_are_reported`:
`2b+migdal+cross` with `orbitals = 2` is reported on the line of
`approximation` of the `hubbard-holstein` table ("is defined for
single-orbital sites alone: the lattice has 2 orbitals per site
(2b+migdal takes them)"), `2b+migdal` with two orbitals is accepted. The
constructor of `Cross` asserts one site-orbital per cell for the library
API. `cross.rs` has no unit test on a fixed input; the cases of the
stage are the integration cases below.

## 2. Integration tests: `tests/holstein.rs`

| Case | Check | Measured | Threshold |
|---|---|---|---|
| H11 | the diagram is the term of the order `U g^2`: on the atom and on the two-site cluster with the hopping `- 0.3` at `mu = 0.3` (off half filling), the mixed difference of the error of the density against the exact diagonalization, `E = e (U, g) - e (U, 0) - e (0, g)`, per `U g^2` at `(U, g) = (0.1, 0.1), (0.1, 0.05), (0.05, 0.1), (0.05, 0.05)`, without and with the diagram | atom: without `- 1.555, - 1.575, - 1.456, - 1.500`, with `+ 2.31e-2, - 4.39e-3, + 3.00e-2, + 3.47e-2`; cluster: without `- 3.12e-2, - 3.27e-2, - 2.29e-2, - 2.50e-2`, with `- 7.44e-3, - 9.44e-3, - 2.83e-3, - 5.13e-3` | atom: the worst absolute value without the diagram above `1`, with it below `0.1`; cluster: without above `1e-2`, with it below one half of the value without (the mixed difference keeps the Matsubara quadrature error of `e (0, 0)` of the grid, about `1e-2` per `U g^2`) |
| H12 | the limits: `U = 0` reproduces the Migdal run and `g = 0` the second Born run elementwise in `G` and `Sigma`; one thread against two on the ring of `N = 4` at `U = 1`, `g = 0.4` | `0.000e0` in both limits; threads `0.000e0` (`n = 1.463607081` against `1.463607081`) | `1e-13` |
| H13 | the conservation after the quench `U: 1 -> 2` at `g = 0.4` on the ring of `N = 4`: `abs (dN) / N` and `abs (dE) / N` of `E_0 + E_U + E_ep + E_ph` over the run, against the plain `2b + migdal` run | order 2 (quick): plain `1.077e-3 / 2.428e-3`, with the diagram `1.076e-3 / 2.326e-3`; order 4 (release): plain `8.379e-6 / 4.433e-5`, with the diagram `7.588e-6 / 4.107e-5`; the ratios of the energy drifts `0.958` and `0.926` | order 2: `2e-3 / 5e-3`; order 4: `2e-5 / 1e-4`; and the energy drift with the diagram at most twice the plain run's |

*The energy of the diagram* (H13): `E_ep` is evaluated with the total
polarization and carries `E_ep^{cross} = Re i sum_q w_q ( D_q *
Pi^{cross}_q )^< (t, t)` (`KPointMigdal::extra_correlation_at`); `E_U`
carries the Galitskii term `1 / 2 Re Tr[ Sigma^{cross} G ]` less one
half of `E_ep^{cross}`, the relation `Re Tr[ Sigma^{cross} G ] = 2
E_U^{cross} + E_ep^{cross}` (a finding of the first review round). It
was settled numerically on this quench at the order 4 with `ntau = 128`:
the drift of the total energy per particle is `4.10e-5` with this split,
the plain run's `4.42e-5`, `2.38e-3` with the Galitskii term alone in
`E_U` and `3.93e-3` with twice that term alone. The cross polarization
enters H13 through the phonon propagator and the `e_ep` column; it does
not enter H11 at the order `U g^2`.

## 3. The example

`configs/hubbard-holstein-cross.toml`: the lattice of example 5 of the
README with the diagram, registered in `tests/examples.rs`: `N^M =
0.6248893911` on the quick grid; the drifts `6.7e-4 / 2.3e-3` on the
quick preset and `7.7e-5 / 3.1e-4` on the release preset (the plain
example `hubbard-holstein-2b-migdal.toml`: `0.6248978715`, `6.8e-4 /
2.3e-3`, `7.9e-5 / 3.2e-4`).

## 4. Findings

*The limits of the diagram* : it takes the lattice with one
site-orbital per cell alone and is exact for a lattice with inversion
symmetry alone (its bubble enters in one orientation; written with the
bubble of the Migdal part the exact polarization is a plain convolution,
`migdal.md` section 4.1). The approximation stays what its parts are:
the error of the order `U^3` of the second Born part and that of the
Migdal part remain, the diagram removes the term of the order `U g^2`
alone. No golden standard of the diagram was written (the plan asks for
none).

*The review* : six blocking findings of the first round were corrected
(the sign of the cross polarization, the orientation of its bubble
paired with the line `G_{k - q}`, `U` at the outer end of the
polarization, several site-orbitals per cell, the start-up rows
convolved before the bubbles of the block were complete, the energy
with the Galitskii term alone in `E_U`); three of the second round (the
start-up order, which the first correction had not got right; the
statement of the symmetry the diagram needs; the energy equation of
section 5 of `migdal.md`); the third round found no blocking issue. The
proposal of the second round to change the polarization of the accepted
Migdal part was not taken: by the operator definitions `D_q (1, 2) = - i
< T X_q (1) X_{- q} (2) >` and `V_q = g X_q n_q` that pair (its
polarization and its self-energy with the line `G_{k - q}`) is
self-consistent as it stands.
