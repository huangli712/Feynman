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

## 2. The observables of the A tier (V20)

This amends `docs/acceptance/v4-contracts.md`: section 3 (the table of
the observables, the model lists of `self_energy`, `tr_pes` and
`double_occupancy_total`), section 5 (`two_particle`: the new observable
`equal_time` reads the same blocks) and the report of the run (the new
line `run.drift_sz`). The theory is `docs/theory/spectrum.md`, section 7
(the equal-time correlations), and `docs/theory/lattice.md`, section 10
(`S^z`); the measured values and the gates are in `docs/acceptance/
v5-index.md`, section 6.

### 2.1 `self_energy` and `tr_pes` on a cluster table

* Both observables are defined on `[cluster]` and `[kanamori]` in the
  self-consistent mode, with the parameters of a lattice-type model
  (`t`, `window`, `nfft`, `omega_max`, `window_shape`). `k` is refused
  (`observables.<name>.k (line N): a cluster has no k points`); `orbs`
  selects the site-orbitals and is checked against their number.
* `self_energy.txt`: `# t site orb spin omega ReSigma ImSigma`. The
  column `site` replaces `k`; a row per site-orbital and spin. The
  instantaneous block is the diagonal of the Hartree-Fock block of the
  cluster (`sigma_h[t][0]`) and the two-time part is the Wigner transform
  of the dense block `g (KPointIdx (0), 0)`, as on a lattice.
* `tr_pes.txt`: `# t site orb omega I`, the shape of the cluster rows of
  `ldos.txt`: the spin sum of the dense block, the probe-weighted
  correlation function of the lesser component.
* The golden standards: `tests/golden/v5-self-energy-dimer.txt` (the
  asymmetric dimer quench under 2B, 1024 rows) and
  `tests/golden/v5-tr-pes-atom.txt` (the free atom, 256 rows), on fixed
  grids: one file for both test profiles, byte for byte.
* The integration cases: `tests/self_energy.rs`, W1-5 (the
  `quasiparticle.txt` of a cluster carries its instantaneous block: the
  Hartree field at Hartree-Fock) and W1-6 (`self_energy.txt` of the HF
  dimer: `ReSigma` is the Hartree field at every frequency and
  `ImSigma` vanishes), W1-7 (the quenched dimer under 2B has
  the rows of the reference cell of its Gamma point on the `lattice`
  table, and the golden standard), W1-8 (the Kanamori atom under its
  Hartree-Fock approximation); `tests/tr_pes.rs`, P4 (the free atom: the
  moment of the intensity is the occupation, and the golden standard)
  and P5 (the Kanamori atom keeps the sum rule).

### 2.2 `double_occupancy_total` on `[hubbard-holstein]`

The observable is defined on `[hubbard-holstein]` with the rule of the
cluster and lattice tables: a row for every step with a uniform,
non-zero on-site `U` alone (`2b+migdal` and `2b+migdal+cross`); none
for `[holstein]`, whose potential energy is zero). The file is that of the
same lattice on the `lattice` table at `g = 0`, byte for byte
(`tests/observables.rs`, `n3_5_hubbard_holstein_total_double_occupancy`;
the unit test `double_occupancy_total_rows_and_file` of
`src/run/observables.rs`).

### 2.3 `equal_time`: the equal-time correlations

* The selection is the sub-table `[observables.equal_time]` with the
  keys of `two_particle` (`quantity`, `channel`, `q`, `elements`) and
  without a Wigner parameter: `t`, `window`, `nfft`, `omega_max` and
  `window_shape` are unknown keys there. The sub-table is required; the
  quantity is `chi` alone (`quantity = "screened"` is a configuration
  error: `screened` is not a correlation function). The models, the
  channels and the approximations are those of `two_particle`; `hf`,
  `2b` and every approximation without auxiliary blocks are refused as
  for `two_particle`.
* `equal_time.txt`, one row per step, block and element:

  | model | columns |
  |---|---|
  | a cluster, a Kanamori vertex | `# t quantity channel i j re im` |
  | a lattice-type model, the electronic blocks | `# t quantity channel q spin i j re im` |
  | a lattice-type model, the phonon polarization | `# t quantity q re im` |

  `quantity` is `0`; `channel` and `q` are the codes of `two_particle`
  (`-1` where the model has no such index or the block does not depend
  on it). The order of the rows is that of `two_particle.txt` without
  its frequencies: the steps `t = j hstep`, `j = 0 .. nt` (no Matsubara
  row), then the blocks in the order the approximation lists them, then
  the elements of a block (every diagonal one when `elements` is
  absent). The value is the stored element of the lesser component at
  `(t, t)`, without the factor `i`: `i chi^< (t, t)` is the equal-time
  value of the correlation function of the channel.
* The summary carries `observables.equal_time.quantity` and, when the
  keys are present, `observables.equal_time.channel`, `.q` and
  `.elements`; the report names `run.file = equal_time.txt`. An element
  outside its block fails the run with the code 3 and names the block.
* The golden standard `tests/golden/v5-equal-time-gw-dimer.txt`: the
  GW dimer at equilibrium on the fixed grid of
  `v4-two-particle-gw-dimer`, the `gw` channel, the four diagonal
  elements at the 21 steps (84 rows), one file for both test profiles.
* The unit tests: `src/config/observables.rs` (`model_support`,
  `equal_time_selection_is_read`), `src/run/observables.rs`
  (`equal_time_rows_are_the_elements_of_the_blocks`,
  `equal_time_rows_of_a_lattice`).
* The integration cases: `tests/two_particle.rs`, T10 (the golden
  standard, the header, the summary), T11 (the rows are the lesser
  diagonal of the block read through `auxiliaries()` of the same solve
  through the library: measured `5.3e-14`, the rounding of the two
  paths), T12 (at the vanishing interaction `i chi^< (t, t)` is the
  connected density-density correlation of the free trajectory: the free
  dimer against the density matrix of the same solve, measured
  `6.6e-16`; the free atom against its propagated occupation, measured
  `1.1e-15`, and against `f (1 - f)` at the first step, measured
  `6.8e-13`), T13 (the column sets of a lattice and of a phonon table)
  and T14 (four invalid selections, the exit code 1).

### 2.4 `run.drift_sz`

* The report line `run.drift_sz = <|dS^z|/N>` follows `run.drift_e` on
  every model: `max_t |S^z (t) - S^z (0)| / N` with
  `S^z = (N_up - N_down) / 2` (per cell on a lattice) and `N = N^M` when
  `N^M > 0`, `1` otherwise, the normalization of `run.drift_e`.
* `N_up` and `N_down` are conserved by every term of the tables, so the
  line is a residual of the solve under every drive and every field,
  as `run.drift_n`; without a Zeeman field the state is unpolarized and
  the line is `0` to the rounding.
* The acceptance: `tests/cli.rs`, `run_drift_sz_line`: the line on the
  five subcommands and `0` on the five minimal inputs; after a quench on
  a polarized state (a Zeeman field `0.4`), at most three times the
  measured value: the Kanamori atom (`2.38e-5`) and dimer (`7.40e-5`)
  whose spin-flip term is switched on at `t = 0`, the ring of four
  cells with a bond `V` (`6.74e-5`). The thresholds of the examples and
  of the scale inputs are unchanged.

## 3. The model fills (V21)

This amends the passages of `docs/acceptance/v4-contracts.md` on the
Kanamori lists and on the phonon tables.

### 3.1 The pair-hopping coupling `J'` of `[kanamori]`

* The pair hopping of the Kanamori vertex has its own coupling `J'`
  (`docs/theory/kanamori.md`, section 1): the list `jp` per
  site-orbital, the drive target `jp.i`, and `jp_pair = [{ a, b, jp }]`
  for a listed pair. `J'` equals `J` by default: `jp` defaults to `j`,
  and the `J'` of a pair is its listed `jp_pair`, else its listed
  `j_pair`, else the average of `jp`.
* `[cluster]` does not know `jp` and `jp_pair` and reports them as
  unknown keys; a drive of `jp.i` is a bad target there. On `[kanamori]`
  the lengths of `jp` and the rules of `jp_pair` are those of `j` and
  `j_pair`; a drive of `jp.i` beyond the entries of the list is reported
  on the line of the drive.
* The library: `Cluster::with_pair_hopping(jp, jp_pair)` (after
  `with_kanamori`, which sets `J'` equal to `J`), `jp_at`, `jp_initial`
  and `jp_pair`; `has_kanamori` sees `J'` alone as well, so that the
  approximations of the density-density vertex still refuse the cluster.
  `ed::KanamoriModel::with_pair_hopping(jp, jp_pairs)` for the exact
  reference.
* The acceptance: `ed::kanamori::tests` (the two-electron spectrum with
  `J'` apart: `U' - J` threefold, `U' + J`, `U + J'`, `U - J'`; the
  vertex tuples against the physical Hamiltonian with `J'` apart, a
  listed `jp_pair` and the fallback to the listed `J`, `1.8e-14`),
  `model::cluster::tests::pair_hopping_apart_from_the_spin_flip`,
  `config::cluster::tests::kanamori_pair_hopping`; `tests/kanamori.rs`
  J1 (`J'` set to `J` explicitly: the second Born trajectory bit for
  bit, `0.0`; `J'` quenched to another value: `4.7e-3`), K3b (`J' = 0`
  at `J != 0`: the weak-coupling coefficients against the exact state
  within the thresholds of K3, at `x = 0.025` `dN/x^2` `-0.29269`
  against `-0.29202`, `dE_int/x^2` `-0.75132` against `-0.72619`; the
  Hartree-Fock block is the Hartree field, `1.4e-17`) and C2 (a quench
  of `J'` alone and a quench of `J` at `J' = 0` conserve `N` and `E`
  within the frozen thresholds of case C). Every Kanamori case and
  golden standard without `jp` is unchanged, bit for bit.

### 3.2 The bonds of `[hubbard-holstein]`

* `2b+migdal` takes the non-local bonds `v` of the lattice through its
  second Born part (`docs/theory/lattice.md`, section 5); the Migdal
  part takes no electron-electron interaction. `2b+migdal+cross` still
  rejects them: with bonds the mixed order of `docs/theory/migdal.md`,
  section 4.1, has a same-spin exchange diagram that the approximation
  does not take (the Oracle round of V21; the decision of the owner is
  pending). The diagnostic names `2b+migdal+cross` and the exchange
  term, on the line of `v`.
* `double_occupancy_total` is refused with a bond on `[hubbard-holstein]`
  (`observables.list.<n>`: `not defined with a non-local V term: the
  total double occupancy is the potential energy over the on-site U
  alone`): with a bond the run would write no file.
* An input without the key `v` runs as before, bit for bit. The memory
  estimate of `2b+migdal` counts four bosons `n` more with bonds, the
  screened sets of the second Born.
* The library: `KPointHubbardHolstein::new` takes a lattice with bonds;
  `with_cross` panics on one (as `KPointMigdal::new` does alone).
* The acceptance:
  `config::typed::tests::unsupported_combinations_are_reported`
  (`2b+migdal` with a bond resolves, `2b+migdal+cross` with a bond is
  refused),
  `run::memory::tests::l1_lattice_objects_match_the_constructors`
  (`2b+migdal` with a bond: 14 bosons, 4 sets); `tests/holstein.rs` H23
  (the limit `g = 0` against the second Born run with the bond: `G` and
  `Sigma` at `0.0`; the conservation after the quench `U: 1 -> 2`,
  `g: 0.2 -> 0.4` on the ring of four cells with the bond: `|dN|/N`
  `9.171e-4` and `|dE|/N` `2.650e-3` in the quick profile, `9.004e-6`
  and `5.737e-5` in the release profile, the thresholds at three times:
  `3.0e-3`, `8.0e-3`, `3.0e-5`, `1.8e-4`).
