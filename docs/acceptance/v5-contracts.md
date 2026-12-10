# v5 interface contracts

*Stage*: V15-V26 of `.omo/plans/feynman-v5-robustness-and-fills.md` (the
v5 plan; its blocking review by Oracle and Momus closed on 2026-12-09,
the owner accepted it with ten confirmations). *Baseline*: Feynman
`1c5d646`, KadanoffBaym `9ba596d`. *Scope*: the interfaces the v5 stages
add or change. This document amends `docs/acceptance/v4-contracts.md`
section by section; the rules of section 1 of
`docs/acceptance/v2-contracts.md` (the default behaviour, the
post-processing, the file order, the finite values, the threads) apply
unchanged. The validations that V15 moved into the configuration are in
`docs/acceptance/v5-index.md`, sections 1.2 and 1.3; the memory block of
the summary and the option `--memory-budget` of V18 are in its section
4.4. The measured values and the gates of every stage are in that
document too.

## 1. The conserving optical response of the phonon tables (V19)

This amends section 11 of `docs/acceptance/v4-contracts.md`: a phonon
table is no longer refused at the conserving level.

* `[holstein]` under `migdal` and `[hubbard-holstein]` under
  `2b+migdal` and `2b+migdal+cross` take `response = "conserving"` of
  `[observables.optical_conductivity]`. The refusal of V15
  (`observables.optical_conductivity.response: the conserving response
  is not defined for the holstein table (the bubble level alone)`) is
  gone. The rules of the level are those of the electronic tables: the
  self-consistent mode alone, not with `drude = true`, a probe step
  `t >= window + order + 1`, and `eps` at this level alone.
* What the file is: the response of the solved approximation on the time
  grid, the Migdal part and the cross diagram included
  (`docs/theory/optical.md`, section 12.5). The column set, the probe
  steps, the window and the axes are those of the bubble file, and the
  default axis is the first on a phonon table with several site-orbitals
  per cell, as on `[lattice]`.
* `g = 0`: a phonon table is then the electronic table of its lattice.
  The conserving file of `[hubbard-holstein]` under `2b+migdal` is that
  of `[lattice]` under `2b`, byte for byte, and that of `[holstein]`
  differs from it by the discretization of the combined kernel alone,
  as the conserving file of a lattice table differs from its bubble file
  (case S14-11).
* The probe solves: `2 (window + 1)` per probe step and axis, as on the
  electronic tables; the report adds `run.optical_probe_solves = <n>`
  when the run solved at least one. A phonon table solves every source:
  the stationary free reference with decoupled bands, whose analytic
  kernel the electronic tables take without a solve, is solved on a
  phonon table (`configs/holstein-migdal.toml` has `u = 0`: 18 probe
  solves at the probe step `90` with the window `8`).
* No Drude row on a phonon table, at either level: the row belongs to
  the analytic kernel, which a phonon table does not take.
* The file order: at the conserving level `optical_conductivity.txt` is
  the last file of a run on every table. On a phonon table the report
  lists `summary.txt`, `density.txt`, `phonon.txt`, `energy.txt`,
  `current.txt`, the other observables of the list, then
  `optical_conductivity.txt`.
* The grid of a probe: the step of the run exactly. A grid whose number
  of steps cannot carry the step takes the next number that does (at
  most three more on the grids measured); the steps beyond the last
  observation are allocated and not propagated.
* The other files of the run do not depend on the response level: the
  files of the density, the phonons, the energy and the current are
  byte for byte those of the run at the bubble level.
* The memory lines of the summary (`memory.*`, section 4.4 of
  `docs/acceptance/v5-index.md`) count the probe stage of a phonon
  table: its approximation built anew on the grid of the probe.
* The golden standard `tests/golden/v5-optical-conserving-holstein.txt`:
  the ring of eight cells with `g = 0.3`, Migdal, the probe step `T = 25`
  with the window `12`, 64 rows, one file for both test profiles.
* The unit tests: `src/run/probe.rs` (the step of the probe grid, the
  unperturbed probe against the main solve of the three phonon
  approximations, the kernels of a phonon table, the raw kernel half a
  step early), `src/run/memory.rs` (the probe stage of a phonon table)
  and `src/config/typed.rs`
  (`conserving_response_takes_the_phonon_tables`).
* The integration cases: `tests/optical.rs`, S19-1 (`[hubbard-holstein]`
  at `g = 0` against the `lattice` table, bit for bit), S19-1b
  (`[holstein]` at `g = 0` against its bubble file and against the
  `lattice` table), S19-2 (the correction second order in `g` on the
  half-filled ring; the other files independent of the level), S19-3
  (`2b+migdal` and `2b+migdal+cross` write the file with the rows of
  their window), S19-4 (one thread and two threads, byte for byte, and
  the golden standard), and the
  golden standard; `tests/cli.rs`,
  `conserving_response_takes_the_phonon_tables` (the summary, the
  report and the files of `configs/holstein-migdal.toml`).
