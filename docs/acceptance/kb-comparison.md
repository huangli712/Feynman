# Comparison with the examples of KadanoffBaym: the table of P15

Scope (PLAN.md, sections 4.3 and 6.2, and P15): the four examples of
KadanoffBaym that the plan covers (`chain_2b`, `chain_gw`, `chain_tpp`,
`gw`), the development script of each one under `scripts/`, the alignment
of the two codes, the measured deviations and the verdict: pointwise
agreement (an acceptance criterion of the stage) or report only (the two
codes do not solve the same equations).

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree; the
examples run with `cargo run --release --example ...` inside the
library), Feynman after P15, the release builds of the scripts, two test
parameter sets compared in every case: quick (`nt = 20`, `ntau = 24`, 21
time steps) and release (`nt = 40`, `ntau = 64`, 41 time steps), both with
`h = 0.05`, `beta = 5` and the solver order 4. The scripts print the
largest deviation over all steps of the site densities and of the energies
(`chain_*`), and of the density, the kinetic and interaction energies and
the two currents (`gw`); the observables of the examples are per spin
channel, the ones of Feynman are divided accordingly. The scripts are
report-only and do not enter the test suites.

| example | script | configuration and alignment | measured deviation (quick; release) | verdict |
|---|---|---|---|---|
| `chain_2b` | `scripts/chain-2b-vs-kb` | the two-site chain, the quench `U: 0 -> 2`; the chemical potential of Feynman is `mu_KB + U n_bar` with the free density `n_bar` (`mu = 1`), the hopping and the Hartree term aligned; the same grid, order and solver settings | site densities `2.3e-15`, energies `2.4e-14`; `4.3e-15`, `1.6e-14` | pointwise (P3, `docs/acceptance/p3-cases.md`): equations, discretization and observables agree |
| `chain_tpp` | `scripts/chain-tpp-vs-kb` | the same chain and quench; the example keeps one spin-symmetric component per site, the pair bubble and the ladder `(1 + Phi U) T = Phi` are those of `docs/theory/tpp.md` | site densities `2.2e-15`, energies `2.6e-11`; `5.3e-15`, `1.4e-12` | pointwise (P6, `docs/acceptance/p6-cases.md`) |
| `chain_gw` | `scripts/chain-gw-vs-kb` | the same chain and alignment; `U = 1` and `U = 2` | `U = 1`: densities `2.0e-7`, energies `4.1e-2`; `3.3e-7`, `4.1e-2`. `U = 2`: `1.6e-6`, `2.4e-1`; `7.3e-6`, `2.4e-1` | report only (P5, case K): the example treats `U` as spin-independent with a polarization without spin sum, so its screened interaction carries a `U^3` term that the explicit-spin GW of Feynman does not have; the two agree at order `U^2` (the densities agree to the solver precision at half filling by symmetry), and the energy deviation grows faster than `U^2` |
| `gw` | `scripts/lattice-gw-vs-kb` | the ring of `Nk = 4` k points under the Peierls pulse of the example; `U = V = 0` (both codes propagate the free Green's function) and the interacting cases with the non-local `V = 0.25` | quick: `U = V = 0`: densities `4.7e-14`, kinetic energies `4.6e-14`, currents `1.5e-15` / `4.1e-15`; `U = 1, V = 0.25`: densities `2.0e-3`, kinetic energies `1.3e-3`, interaction energies `6.6e-2`, currents `3.9e-4` / `3.7e-4`; `U = 2, V = 0.25`: densities `2.7e-3`, kinetic energies `7.2e-3`, interaction energies `9.9e-2`, currents `1.7e-3` / `1.7e-3`. Release: `U = V = 0`: `5.0e-14`, `4.9e-14`, `2.1e-15` / `3.7e-15`; `U = 1, V = 0.25`: `2.0e-3`, `1.3e-3`, `6.6e-2`, `9.9e-4` / `9.9e-4`; `U = 2, V = 0.25`: `2.7e-3`, `7.2e-3`, `9.9e-2`, `2.4e-3` / `2.4e-3` | the free case is pointwise (P9, case S: the Peierls phase, the k grid and the observables agree); the interacting cases are report only: the example has no spin structure and uses the non-local `V` in the polarization, which the momentum-space GW of Feynman (on-site `U` with explicit spins) does not reproduce |

The commands (each script builds the example of KadanoffBaym in the
library directory and runs both codes on the parameter set named by its
argument, `quick` or `release`):

```sh
(cd scripts/chain-2b-vs-kb && cargo run --release -- quick)
(cd scripts/chain-2b-vs-kb && cargo run --release -- release)
(cd scripts/chain-gw-vs-kb && cargo run --release -- quick)
(cd scripts/chain-gw-vs-kb && cargo run --release -- release)
(cd scripts/chain-tpp-vs-kb && cargo run --release -- quick)
(cd scripts/chain-tpp-vs-kb && cargo run --release -- release)
(cd scripts/lattice-gw-vs-kb && cargo run --release -- quick)
(cd scripts/lattice-gw-vs-kb && cargo run --release -- release)
```

Since V12 of the v4 plan (2026-12-09) the four comparison scripts and
`scripts/lattice-bench` form a workspace of their own
(`scripts/Cargo.toml`, excluded from the package of the root) and take
the helpers of `tests/util` through a `#[path]` module instead of a copy
each. The commands above are unchanged, and the stdout of the eight runs
was byte for byte that of the loose crates on the archived inputs
(`docs/acceptance/v4-index.md`, section 12). The scripts had not
compiled since V3; on that occasion the eight runs were taken again and
reproduce the numbers of this table at the printed precision.

Since V17 of the v5 plan (2026-12-09) the pointwise cases can be
checked: `chain-2b-vs-kb`, `lattice-gw-vs-kb` (the free case `U = V = 0`
alone) and `ed-vs-nqist` (the exact-diagonalization reference against
nQIST, `docs/acceptance/p3-cases.md` and `docs/acceptance/p12-cases.md`)
take `--check`, compare their deviations with a tolerance (`1e-9`,
`1e-9` and `1e-12`: far above the round-off of the recorded numbers, far
below the change of an equation, of the discretization or of an
observable) and exit with the code `1` when one exceeds it. Without the
flag the scripts are report-only as before; the commands and the
measured deviations of the checks are in `docs/acceptance/v5-index.md`,
section 3. The scripts do not enter the test suites: a change of
KadanoffBaym that moves a deviation past its tolerance is reported first
and fixed afterwards (`PLAN.md`, section 7).

Outcome: the equations, the discretization and the observables of the
second Born and of the particle-particle ladder agree pointwise with the
library on both parameter sets; the GW comparisons are documented
differences of the vertex convention, as the plan foresees for `chain_gw`
(`chain_gw` is always report only), and the same holds for the `gw`
example beyond the free case.

The inputs of the examples are archived under `inputs/` of each script
(PLAN.md, 6.2: two named inputs per coupling, the quick and the release
test parameter set of Feynman). A script runs the archived file of its set
with `--profile quick` (both profiles of a file hold the parameters of
the file) and writes the output of the example to the ignored
`inputs/out/`; the `chain_*` inputs follow `examples/hubbard/chain.toml`
of the library, the `gw` inputs `examples/gw/gw.toml`. The KadanoffBaym
commit of every comparison is recorded above.

| example | archived inputs (under `scripts/<script>/inputs/`) |
|---|---|
| `chain_2b` | `chain_2b-quick.toml`, `chain_2b-release.toml` |
| `chain_gw` | `chain_gw-u1-quick.toml`, `chain_gw-u1-release.toml`, `chain_gw-u2-quick.toml`, `chain_gw-u2-release.toml` |
| `chain_tpp` | `chain_tpp-u1-quick.toml`, `chain_tpp-u1-release.toml`, `chain_tpp-u2-quick.toml`, `chain_tpp-u2-release.toml` |
| `gw` | `gw-u0-v0-quick.toml`, `gw-u0-v0-release.toml`, `gw-u1-v0.25-quick.toml`, `gw-u1-v0.25-release.toml`, `gw-u2-v0.25-quick.toml`, `gw-u2-v0.25-release.toml` |

An archived input can be run by hand from the library directory, for
example `cargo run --release --example hubbard -- chain_2b
../../Feynman/scripts/chain-2b-vs-kb/inputs/chain_2b-quick.toml --profile
quick`; the output goes to `out/` next to the input file.
