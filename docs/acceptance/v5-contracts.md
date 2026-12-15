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
  alone`): with a bond the run would write no file. Superseded by
  section 5 (V20b) for `2b+migdal`, which takes the bond with the
  channel of the interaction energy; `2b+migdal+cross` is still refused,
  with the diagnostic of section 5.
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

## 4. The exchange diagram of the cross term with bonds (V21b)

* `2b+migdal+cross` takes a non-local bond `v` of a site-orbital to
  itself: the cross term of the mixed order carries its same-spin exchange
  diagram in the self-energy and the vertex correction (the ring) in the
  polarization (`docs/theory/migdal.md`, section 4.2). The diagnostic of a
  bond between two site-orbitals, on the line of `v`:
  `approximation "2b+migdal+cross" takes a bond of a site-orbital to itself
  alone: the bond of the site-orbitals 0 and 1 joins two site-orbitals
  (2b+migdal takes it)`; `2b+migdal` takes every bond, as in section 3.2.
* The library: `KPointHubbardHolstein::with_cross` takes a lattice with
  such bonds; `Cross::new` panics on a bond between two site-orbitals.
  Without bonds the approximation is the one of section 4.1 of the theory,
  bit for bit: the 22 data files of the five reference cases produced by
  the binary of `a8ebe61` are identical to those of the final binary (the
  summaries differ in `output.dir` and `memory.budget` alone); the cases
  H11 to H13 are unchanged.
* The ring of the polarization is the sum of two self-convolutions of half
  rings with real weights (the cosines and the sines of `k . R`): the
  operands the convolution of the library assumes, each its own
  hermitian-conjugate partner. An operand carrying the complex phase is
  not: with it thermal equilibrium is not stationary.
* The memory estimate counts the step records of the exchange term and of
  the ring, two half rings per mode, spin and bond, the scratch of their
  chunks, the vectors of the records and the bonded sets
  (`run::memory::tests::l1_lattice_objects_match_the_constructors`).
  Calibrated on the square lattice of `4 x 4` k points with one bond at
  one thread: `17.82 MB` estimated against `17.20` measured on the base
  grid, `209.46` against `201.30` on the release preset.
* The acceptance (`tests/holstein.rs`, the thresholds three times the
  measured values):
  * H24, the limit `g = 0` against the second Born run with the bond
    (`G`, `Sigma` and the cross self-energy at `0.0`) and the conservation
    after the quench `U: 1 -> 2` on the ring of four cells with the bond:
    `|dN|/N` `8.169e-4` and `|dE|/N` `2.228e-3` in the quick profile,
    `8.986e-6` and `5.050e-5` in the release profile (without the diagram
    `8.649e-4` / `2.418e-3` and `1.000e-5` / `5.460e-5`);
  * H25, the thermal equilibrium without a drive stationary:
    `|dN|/N`, `|dn_ph|` and `|dE|/N` `1.407e-3`, `1.110e-3`, `2.174e-3`
    in the quick profile and `1.048e-5`, `4.246e-5`, `2.311e-5` in the
    release profile (without the diagram `1.483e-3`, `1.245e-3`,
    `2.285e-3` and `1.184e-5`, `5.242e-5`, `2.546e-5`);
  * H26, one against four threads: `G`, `Sigma` and the cross self-energy
    at `0.0`.
* The grid refinement of the quench through the binary (the order 4, the
  release build, one thread), `|dN|/N` and `|dE|/N` on the grids of 40, 80
  and 160 steps over `t = 2`: with the diagram `8.99e-6` / `5.05e-5`,
  `2.07e-7` / `1.55e-6`, `1.44e-8` / `9.67e-7`; without it `1.00e-5` /
  `5.46e-5`, `2.25e-7` / `1.90e-6`, `1.52e-8` / `9.60e-7`.
* Not taken: a bond between two site-orbitals. The ring of such a bond is
  an elementwise product of two matrix half rings, and a matrix half ring
  is not its own hermitian-conjugate partner; it needs a derivation of its
  own and a lattice of two orbitals for the acceptance.

## 5. The total double occupancy with a bond (V20b)

This amends `docs/acceptance/v4-contracts.md`, section 3 (the model list
of `double_occupancy_total`), and sections 2.2 and 3.2 above. The theory
is `docs/theory/channels.md`; the measured values and the gates are in
`docs/acceptance/v5-index.md`, section 13.

* `double_occupancy_total` takes bonds `v` on the cluster and the lattice
  tables under `hf`, `2b`, `gw`, `tpp` and `tph`, and on the
  Hubbard-Holstein table under `2b+migdal`. A row for every step with a
  uniform, non-zero on-site `U` (`Cluster::uniform_u`, `Lattice::uniform_u`:
  a bond is admitted, a Kanamori coupling is not); no file when no step
  has such a `U`; the report prints `run.double_occupancy_total_rows`.
* Without a bond nothing changes: `d_U = e_pot / U (t)`. With a bond
  `d_U = E_U / U (t)`, `E_U` the Hubbard channel of the interaction
  energy: the Hartree-Fock block of the on-site couplings with the density
  matrix of the step, plus the Galitskii term of the tagged self-energy,
  the self-energy with the vertex at its first time argument replaced by
  its on-site part and its hermitian-conjugate partner; under `hf` the
  Hartree-Fock part alone.
* `[hubbard-holstein]` `2b+migdal` with a bond gives at `g = 0` the file
  of the lattice `2b` with the same bond, byte for byte (`n3_5` of
  `tests/observables.rs`, 411 bytes).
* `2b+migdal+cross` with a bond and the observable in the list was refused
  at the configuration layer until V29 of the v5 plan; the four names
  with `+cross` are admitted with a bond of a site-orbital to itself
  since then, the channel of the cross diagram added to the one of the
  electronic part (section 9; `v5-index.md`, sections 13.6 and 20).
* The library: `SelfEnergy::resolve_channels` lets a run ask an
  approximation for the channel before the solve, and
  `SelfEnergy::hubbard_channel` returns `E_U` per library step, then the
  Matsubara slot, `None` unless the channel was asked;
  `Vertex::onsite`, `Cluster::uniform_u`, `Lattice::uniform_u`. The tagged
  self-energies are a pair, `Sigma^L` and `Sigma^R`, convolved through
  `convolution_density_matrix(tstp, Sigma^L, Sigma^R, G, G)`. The run
  layer asks for the channel when the model has a bond and the list holds
  the observable; no other run allocates anything.
* The memory estimate counts the objects of the channel through
  `run::memory::channel_objects`: nothing under `hf`; on a cluster table
  two sets with the layout of `G` and two tagged screened interactions of
  the size of the channel vertex; on a lattice two sets, the buffers of
  the tagged screened interactions per chunk of k points and their lines
  or step records per k point and spin (`run::memory::tests::l7`, `l8`).
  Measured in `v5-index.md`, section 13.4.
* The acceptance (`tests/observables.rs`, the bounds three times the
  largest measured value): V20b-1 the run layer; V20b-2 the weak coupling
  with a bond against the exact diagonalization; V20b-3 Hellmann-Feynman
  at fixed `G` through the Luttinger-Ward functional; the unit tests
  `sigma::ladder::tests::tagged_screening_is_linear` and
  `sigma::born2::tests::the_channel_of_a_zero_bond_is_the_potential_energy`.

## 6. The Kanamori lists of the lattice (V24)

This amends `docs/acceptance/v4-contracts.md`, sections 2 and 9.2 (the
keys and the approximation names of `[lattice]`), and sections 3 and 4
above (the refusals). The theory is `docs/theory/kpoint-kanamori.md`
(sections 1 to 11, and section 12 for the implementation as built); the
measured values and the gates are in `docs/acceptance/v5-index.md`,
section 14.

* `[lattice]` takes the Kanamori lists of a site with several orbitals:
  `up`, `j` and `jp`, one float per site-orbital of the cell (`jp`
  defaulting to `j`), the table arrays `up_pair = [{ a, b, up }]`,
  `j_pair = [{ a, b, j }]` and `jp_pair = [{ a, b, jp }]` for two
  site-orbitals `a < b` of one site (the rules of `[kanamori]`,
  `docs/theory/kanamori.md`, section 1), and the drive targets `up.i`,
  `j.i` and `jp.i`. The lengths of `up`, `j` and `jp` are checked against
  `sites * orbitals` like those of `u`; the pairs are checked like those
  of `[kanamori]`.
* The approximations `hf`, `2b`, `gw`, `tpp` and `tph` take the lists: each
  equals its Kanamori cluster approximation component by component on the
  rings of one to three cells (`tests/lattice_kanamori.rs`, K1 to K4); at
  `J = J' = 0` the lists are the inter-orbital bond `v = U' / 2` (K5).
  `hf` under the lists is the Hartree-Fock block of the whole vertex.
* A lattice whose lists are all zero (no `U'`, `J` or `J'` non-zero at any
  time, the value after a drive counting, and no listed pair) is
  density-density: `Lattice::has_kanamori` is false, every approximation
  runs as without the lists, and `toa` and `flex` are admitted.
* Refused at the configuration layer (the exit code 1), each at the line
  of its key when the file has the key:
  - `toa` and `flex` under the lists, at `lattice.up`: `approximation
    "toa" takes the on-site U alone: the lattice has Kanamori lists (hf,
    gw, 2b, tpp and tph take them)`. The constructors `KPointToa::new`
    and `KPointFlex::new` assert the same for the library API (the lists
    would be ignored).
  - the lists together with a bond `v`, at `lattice.v`: `the Kanamori
    lists of the lattice take no non-local V bond: the vertex of the cell
    is the on-site Kanamori vertex`.
  - the lists on `[holstein]` and `[hubbard-holstein]`, at
    `<table>.up`: `the phonon tables take no Kanamori lists: the lattice
    table takes them (hf, 2b, gw, tpp and tph)`. The drive targets `up.i`,
    `j.i` and `jp.i` are accepted by `[lattice]` alone; on a phonon table
    the target itself is reported.
  - `double_occupancy_total` under the lists, at `observables.list.<n>`:
    `not available with the Kanamori lists of the lattice: the channel of
    the interaction energy is not resolved under them (docs/theory/
    channels.md, section 4)`.
  - a cell with the lists of more than `MAX_SPIN_ORBITALS` (`24`)
    spin-orbitals, at `lattice.basis` (at `lattice.orbitals` for one
    site): `expected at most 24 spin-orbitals in a cell under the Kanamori
    lists (2 x sites x orbitals), found <n>`. The vertex of the cell is
    built as a cluster (`Lattice::cell`).
* The checks read `LatticeSpec::has_kanamori`, the criterion of the model
  without building the lattice, so that the configuration reports an
  invalid pulse axis before the model would panic on it.
* The memory estimate: `tpp` and `tph` count the pair basis of the lists
  through `n_types`, the rule of the types shared with the constructors
  (the on-site pairs, the bonds and the pairs of two site-orbitals of one
  site, a pair in both orientations in the particle-hole channel); `2b`
  the cell-periodic copy alone (its tuple contraction keeps no bosonic
  set); `hf` and `gw` as before. Measured in `v5-index.md`, section 14.4.
* The acceptance: `tests/lattice_kanamori.rs`, K1 to K10; the unit tests
  `model::lattice::tests::kanamori_lists_and_the_cell`,
  `sigma::kpoint_hf::tests::kanamori_hartree_fock_is_the_formula_of_the_cluster`,
  `sigma::kpoint_pairs::tests::kanamori_rung_is_the_two_electron_vertex`,
  `config::lattice::tests::kanamori_lists_are_read`,
  `config::typed::tests::lattice_kanamori_combinations_are_reported`,
  `sigma::kpoint_toa::tests::rejects_a_lattice_with_the_kanamori_lists`
  and
  `sigma::kpoint_flex::tests::rejects_a_lattice_with_the_kanamori_lists`.

## 7. The combinations with GW and the ladders (V25)

This amends `docs/acceptance/v4-contracts.md`, section 2 (the
approximation names of `[hubbard-holstein]`), and section 3.2 above (the
bonds of the table). The theory is `docs/theory/migdal.md`, section 9;
the measured values and the gates are in `docs/acceptance/v5-index.md`,
section 15.

* `[hubbard-holstein]` takes six approximation names more:
  `gw+migdal`, `tpp+migdal`, `tph+migdal`, and each with `+cross`: an
  electronic approximation of `[lattice]` (GW, the particle-particle
  ladder, the particle-hole ladder) in place of the second Born, with the
  Migdal part and, for the names with `+cross`, the cross diagram of the
  order `U g^2`. The names are admitted for `solver.base` in the one-shot
  mode as well; the default stays `2b+migdal`. `Phi = Phi^X + Phi^M +
  Phi^{cross}`: the phonon side is that of `migdal`, the screened
  interaction of GW and the ladders enter no polarization.
* `2b+migdal` and `2b+migdal+cross` are unchanged in their files (the
  outputs of eight inputs byte-identical before and after); the lines
  `memory.*` of `summary.txt` move by the second buffer per chunk of the
  Migdal part.
* Bonds: `gw+migdal`, `tpp+migdal` and `tph+migdal` take every bond their
  electronic approximation takes; `tpp+migdal` and `tph+migdal` (with or
  without `+cross`) refuse the nearest-neighbour bond of a ring of two
  sites, like `tpp` and `tph`; every name with `+cross` takes a bond of a
  site-orbital to itself alone (section 4.2 of the theory document).
* Refused at the configuration layer (the exit code 1), for the
  approximation of the table and for `solver.base` alike (the diagnostic of
  the base point names `solver.base`):
  - an unknown name, at `hubbard-holstein.approximation`: `expected one of
    2b+migdal, 2b+migdal+cross, gw+migdal, gw+migdal+cross, tpp+migdal,
    tpp+migdal+cross, tph+migdal, tph+migdal+cross, found "<name>"`.
  - `tpp+migdal` and `tph+migdal` with the folded bond, at
    `hubbard-holstein.v`: `approximation "tpp" takes no bond between a
    site-orbital and itself whose cell vector and its reverse join the same
    two cells: the ring of two sites has no pair basis (hf, gw and 2b take
    it)` (the message names the electronic approximation; until V25 the
    phonon tables did not run this check and the pair ladder asserted).
  - a bond between two site-orbitals with `+cross`, at
    `hubbard-holstein.v`: `approximation "<name>" takes a bond of a
    site-orbital to itself alone: the bond of the site-orbitals <a> and <b>
    joins two site-orbitals (<X>+migdal takes it)`.
  - `double_occupancy_total` with a bond and `+cross` was refused at
    `observables.list.<n>` (`not available with a non-local V term for
    <name>: the Hubbard channel of the cross diagram is not resolved`)
    until V29 of the v5 plan; since then the observable is admitted with
    a bond of a site-orbital to itself for every name, the channel
    resolved through the electronic part and, with `+cross`, the cross
    diagram (section 9).
* The library: `KPointHubbardHolstein::from_name(name, model, nt, hstep)`
  builds any of the eight names (`None` for any other), `parts(name)`
  splits a name into its electronic approximation and its cross flag, and
  `new` and `with_cross` keep building the two names of the second Born.
  The electronic part is the enum `Electronic` (the second Born, GW and the
  two ladders behind `SelfEnergy`, with `sigma_at` for the Hartree-Fock
  block); the accessors `born` and `sigma_born` became `electronic` and
  `sigma_electronic`. The conserving optical response covers the names (the
  probe rebuilds the part by its name through `Part::new`).
* The memory estimate: the six names count the objects of `migdal`, those
  of the electronic approximation on `[lattice]` and one set (two with
  `+cross`, the cross self-energy), the objects of the cross diagram for
  the names with `+cross` and its exchange objects with a bond; the Migdal
  part counts two buffers per chunk of the threads since V25 (its screened
  propagator and the scratch of its correlation terms), one before: the
  estimates of the phonon tables rise by one scalar contour per chunk.
* The two-particle observables on the phonon tables: section 8 (V25b).
  Until V25 the blocks of the electronic part were not exposed
  (`two_particle` and `equal_time` gave the phonon polarization alone,
  and `two_particle` panicked on it).
* The acceptance: `tests/holstein.rs`, H27 to H30;
  `tests/cli.rs`, `hubbard_holstein_combinations`; the unit tests
  `sigma::hubbard_holstein::tests::every_combination_is_its_parts` and
  `sigma::hubbard_holstein::tests::the_names_split_into_their_parts`,
  `config::typed::tests::hubbard_holstein_combinations_are_reported`, and
  the rows of
  `run::memory::tests::l1_lattice_objects_match_the_constructors`.

## 8. The two-particle observables on the phonon tables (V25b)

The two fixes the owner ordered on 2026-12-14 after the report of V25
(`v5-index.md`, sections 15.7 and 16): the panic of `two_particle` on
the phonon tables, and the two-particle blocks of the electronic part
of `[hubbard-holstein]`, which were not exposed.

* The selection decides what a two-particle observable writes on a
  phonon table, for `two_particle` and for `equal_time` alike: a
  selection without a channel takes the phonon polarization of every
  q point (a scalar), a selection with a channel the two-particle
  blocks of the electronic part. On `[holstein]` and under the second
  Born names of `[hubbard-holstein]` the polarization is all there is:
  the channel is reported (`observables.{label}.channel (line L): the
  phonon polarization has no channel` on `[holstein]`, on the key;
  `observables.{label}.channel.{i} (line L): the `2b+migdal`
  approximation of the hubbard-holstein table keeps no `gw` channel`
  under the second Born names, which names the approximation).
* The channels under `gw+migdal`, `tpp+migdal` and `tph+migdal`, with
  `+cross`, are those of `gw`, `tpp` and `tph` of `[lattice]`
  (`gw`: `charge`, `spin`, `gw`; `tpp`: `pp`; `tph`: `ph`), and the
  rules are those of the lattice: the susceptibility rule of `gw`
  (`chi` has `charge` and `spin` alone), the elements, the q points.
  The blocks are those of section 5.3 of `v4-contracts.md` for the
  three approximations: at `g = 0` the files equal those of `[lattice]`
  file for file.
* The columns are those of the lattice when a channel is named
  (`# t quantity channel q spin i j omega re im`, and without the
  frequency for `equal_time`) and those of the polarization otherwise
  (`# t quantity q omega re im`): the rows of the polarization carry
  neither a channel nor `i` and `j` (they carried `i` and `j` against
  the six-column header since the commit `a9e3adb`, and the writer
  panicked at `src/output/table.rs:72`, the exit code 101).
* The polarization is the selection without a channel under every name
  of the phonon tables: `chi` alone, no elements.
* The library: `KPointHubbardHolstein::auxiliaries` hands out the
  phonon polarization and, once `expose_electronic_blocks` was called,
  the blocks of its electronic part (`Electronic` forwards
  `auxiliaries`); the run layer calls it when a two-particle observable
  of the list names a channel. The default stays the polarization
  alone: GW and the ladders build their susceptibilities and their
  screened blocks at the first call (V23b), so the polarization
  selection costs nothing beyond the run without the observable
  (measured on `4 x 4` k points at `100 / 100`: the peak of `gw+migdal`
  `145.5 MB` without the observable, `145.1 MB` with the polarization,
  `167.9 MB` with the electronic blocks; `tpp+migdal` `113.5`, `113.5`
  and `114.9 MB`), and the built blocks are not counted by the
  estimate, as on the lattice.
* The acceptance: `tests/two_particle.rs`, T15 (the polarization: the
  header, the shape, the rows against the Wigner transform of the
  blocks of the same solve through the library, `3.1e-16`; the file of
  `[holstein]` under `[hubbard-holstein]` at `U = 0`), T16 (the
  electronic blocks at `g = 0` equal those of the lattice, file for
  file), T17 (the diagnostics through the binary); the unit test
  `config::typed::tests::two_particle_selections_of_the_phonon_tables`.

## 9. The channel of the cross diagram with a bond (V29)

* The decision: the point 6 of "Decisions for the owner"
  (`v5-index.md`), decided on 2026-12-14. The channel of the cross
  diagram with a bond is definable (`docs/theory/channels.md`, section
  4; the formulas written in this stage and reviewed in one Oracle
  round, R37) and is implemented in this stage.
* The names: `2b+migdal+cross`, `gw+migdal+cross`, `tpp+migdal+cross`
  and `tph+migdal+cross` of `[hubbard-holstein]` accept
  `double_occupancy_total` with a bond of a site-orbital to itself; a
  bond between two site-orbitals stays refused for `+cross` (V21b). The
  rows are `d_U = (E_U + E_U^x) / U (t)`: the channel of the electronic
  part of section 5 plus the channel of the cross diagram,
  `E_U^x = 1 / 2 Re Tr[ Sigma^{x, U} G ] - E_ep^{x, U} / 2`. The marked
  self-energy `Sigma^{x, U}` is the cross self-energy under the on-site
  vertex alone (the two direct terms at `U`; the exchange term and the
  ring carry the bond alone), contracted as one function because their
  sum is its own adjoint partner; `Pi^{x, U}` is the on-site part of
  the opposite-spin direct polarization, correlated with the solved
  `D_q` as a third record of the Migdal step. At `v = 0` the relation
  is the on-site one of `docs/theory/migdal.md`, section 4.1.
* The configuration layer: no diagnostic for `double_occupancy_total`
  with a self-bond under any name of the phonon tables; the refusal of
  section 7 for `+cross` is gone (the unit tests that pinned it are
  rewritten).
* The library: `KPointHubbardHolstein::resolve_channels` opens the
  channel for the four names with `+cross` when the model carries a
  bond; `hubbard_channel` adds the two parts; `cross_channel_at`
  (`src/run/holstein.rs`) evaluates the channel of the cross diagram of
  a step, and the run layer calls it only when the cross diagram exists.
* The estimate: `channel_objects` (`src/run/memory.rs`) counts for the
  four names the tagged cross self-energy (a set with the layout of
  `G`), one scalar bosonic contour per q point for the tagged ring and
  the buffers of its convolution.
* The acceptance: the unit test
  `sigma::hubbard_holstein::tests::the_tagged_objects_are_the_onsite_cross_diagram`
  (the items 11 and 13 of `docs/theory/channels.md`, section 6: the
  tagged cross self-energy against the unbonded cross diagram, the two
  Migdal records against their full convolutions, the channel of a
  step; every distance exactly `0`, the two convolutions `3.040e-3`
  apart; the bounds `1e-13`); `n3_5` of `tests/observables.rs` (the
  second Born at `g = 0` with a bond: the file of the lattice `2b`,
  byte for byte, 411 bytes); `n3_6` (`gw`, `tpp`, `tph` at `g = 0`
  with a bond: the files of the lattice, byte for byte, 409, 408 and
  408 bytes; a self-bond of amplitude zero against no bond for the
  four names: at most `4.16e-17`, the bound `1e-15`; `energy.txt` with
  and without the observable equal, 1336 bytes); the cases H24 to H26
  of `tests/holstein.rs` unchanged.
* Not done: the local source difference of `Phi^x` on a frozen `G` and
  `D` proposed by the review (the item 13 above closes the gap it
  named); the exact diagonalization of Holstein in the library takes
  no bond, so no bonded reference exists.
* The calibration (the release binary, `4 x 4` k points, `100 / 100`,
  one thread, `--memory-budget 8`, `U = 2`, `v = 0.5`, `g = 0.3`,
  measured back to back within one boot; measured / estimated in MB,
  then the ratio):

  | name | with the observable | without the observable |
  | --- | --- | --- |
  | `2b+migdal+cross` | 232.9 / 248.3, 0.938 | 196.1 / 209.8, 0.935 |
  | `gw+migdal+cross` | 294.0 / 313.0, 0.939 | 256.9 / 273.8, 0.938 |
  | `tpp+migdal+cross` | 648.6 / 692.8, 0.936 | 586.5 / 627.4, 0.935 |
  | `tph+migdal+cross` | 1907.7 / 2033.7, 0.938 | 1760.1 / 1882.8, 0.935 |

  Every case lies in `[0.90, 1.10]`. The channel costs 36.8, 37.1,
  62.1 and 147.6 MB measured against 38.5, 39.2, 65.4 and 150.9
  estimated, and no time: with and without the observable a run of one
  thread takes 3.5 min (`2b`, `gw`), 5 to 6 min (`tpp`) and 15 to 17
  min (`tph`) on this machine, loaded by other tasks.

## 10. The two orientations of a pair in the particle-hole channel (V30)

* The decision: the point 7 (b) of "Decisions for the owner"
  (`v5-index.md`), decided on 2026-12-14. The particle-hole ladder in the
  pair basis solves the types whose first member carries the spin up
  alone when the run is symmetric in the two spins
  (`docs/theory/kpoint-kanamori.md`, section 13; reviewed in one Oracle
  round, R38).
* The constructors: `KPointTPH::new` keeps the full solve for every
  lattice, as before the stage, and is the constructor of the library
  API; `KPointTPH::new_spin_symmetric` is the constructor of a run whose
  Green's function is symmetric in the spins, and the run layer uses it
  (`[lattice]` through `LatticeApproximation::new`, the `tph` part of the
  names of `[hubbard-holstein]` through
  `KPointHubbardHolstein::from_name_spin_symmetric`). In it a lattice
  without a Zeeman field folds the pair basis, a lattice with a field
  takes the full solve. `KPointTPH::block_size` gives the number of types
  solved.
* The gate: every Zeeman coupling of the lattice is identically zero
  (`v0 = v1 = 0` on every site-orbital, `Lattice::zeeman_is_zero`). The
  particle-particle channel and the on-site ladder are not folded.
* The result: the blocks of the ladder are `m_F x m_F` with
  `m_F = n_orb + 4 n_bonds` (six types for two orbitals against twelve,
  five on the ring with a bond against ten); `G` and `Sigma` of the run
  equal those of the full solve to the rounding level, not bit for bit;
  one thread and four threads give the same result. The two-particle
  tables (`two_particle.txt`, `equal_time.txt`) keep the rows and the
  columns of the unfolded labels: the solution and the screened ladder
  are rebuilt on the unfolded types at the first call.
* The estimate: the objects of the ladder are counted with the types of
  the solve (`n_types_of_run`), the two rebuilt sets with the unfolded
  count when the list of observables asks for a two-particle table.
* The acceptance: `tests/lattice_kanamori.rs` K13 to K15 (the folded
  ladder against the general one, the threads, the two-particle blocks,
  the field), the cluster equivalence through the folded path (K3, K5,
  K8, K9, K11, K12; B1 to B3 of `tests/lattice_bonds.rs`), the channel of
  the interaction energy (V20b) through the folded path; the unit tests
  `sigma::kpoint_pairs::tests::the_folded_ladder_solves_the_types_of_spin_up`
  and
  `sigma::kpoint_tph::tests::the_spin_symmetric_approximation_folds_without_a_field`.
* The calibration (2026-12-15, the release binary, one thread, the grid
  `nt = 100`, `ntau = 100`, the peak measured by `/usr/bin/time -v`,
  measured over estimated): the ring `4 x 4` with a bond `0.456 / 0.455 GB`
  (1.003), the atom of three orbitals `0.412 / 0.400` (1.031), `4 x 4`
  k points with two orbitals `0.736 / 0.734` (1.003), the atom of four
  orbitals `1.394 / 1.352` (1.031), `4 x 4` k points with a Zeeman field
  `2.546 / 2.541` (1.002, the unfolded path). All within `[0.90, 1.10]`.
  Before the stage the peaks were `1.713`, `1.575`, `2.546`, `5.443` and
  `2.546 GB` (measured over estimated 1.002 to 1.028; about `7 %` above the
  measurements of V24 on the same inputs, the transparent huge pages being
  active in this boot): the objects of the ladder fall by the factor 3.5 to
  3.9 (`docs/theory/kpoint-kanamori.md`, section 13).

## 11. The second Born under the lists through closed objects (V31, step two)

* The decision: the point 10 of "Decisions for the owner"
  (`v5-index.md`), design B, decided on 2026-12-15 after the two tables
  of the first step (`docs/theory/kpoint-kanamori.md`, section 14,
  reviewed in one Oracle round, R39).
* The rule: of the three lines of every pair of tuples two close into an
  object of one transfer momentum once the third, the remaining line, is
  given; the remaining line is the one whose closed object keeps the
  fewest orbital labels (the first on a tie), at most three for every
  pair of the Kanamori vertex (the construction panics on four). The
  objects are built for one time element, for every transfer momentum
  and kind, and read by every k point: one weight of a k point in the
  object, one with the remaining line. The three-k-point kernel
  `sunset_k_step` stays as the reference of the tests.
* The code: `src/kernels/sunset_k.rs` (`SunsetClosed`: the kinds and the
  terms built once from the pairs of `sunset_pairs`; `build_real`,
  `build_mix`, `build_mat`, `contract_real`, `contract_mix`,
  `contract_mat`; `MomentumGrid`, the sums and the differences of the
  k points) and `src/sigma/kpoint_kanamori.rs` (`KanamoriBorn`: the
  tables, the grid, one scratch per chunk of blocks; one parallel loop
  over the chunks per step).
* The scratch: `4 nk sum n^labels` complex numbers per chunk of blocks
  (`7936` on `4 x 4` k points with two orbitals, `105984` with four),
  rebuilt for every time element and not counted by the estimate; no
  bosonic set, as before the stage.
* The result: equal to `sunset_k_step` up to the order of the operations
  (`2.8e-15` relative on free Green's functions, the unit test at
  `1e-14`); the files of a run before and after the stage agree to
  `5.7e-15` relative (`density.txt`) and `2.8e-15` (`energy.txt`); one
  thread and four threads are bit-identical (each block is summed by one
  thread in one order).
* The acceptance: the unit tests
  `kernels::sunset_k::tests::closed_objects_match_sunset_k_step` and
  `kernels::sunset_k::tests::every_pair_closes_on_at_most_three_labels`;
  `tests/lattice_kanamori.rs` K4, K5, K6, K8, K9, K11 and K12 through
  the new path within their frozen bounds.
* The cost: `n_k^2` visits of the pairs per k point and time element
  against `n_k^3` before. Measured on 2026-12-15 (one thread, the
  release build, the machine loaded by other tasks, the wall times upper
  bounds): `4 x 4` k points with two orbitals at `100 / 100` `37 min
  52 s` before (`40 min 52 s` at V24) against `1 min 16 s` after; `2 x 2`
  with four orbitals `15 min 46 s` (`17 min 48 s` at V24) against
  `1 min 21 s`; on the base grid (`20 / 32`) `4 x 4` with two orbitals
  `2 min 29 s` against `4.7 s`, the pinned instruction count `2.20e12`
  against `8.5e10`. The peaks grow by `0.2 MB` with two orbitals and
  `0.9 MB` with four (the scratch); the estimate is unchanged and `5`
  percent above the peaks, within `[0.90, 1.10]`.
* Not done: the contraction of the three-index objects with the vertex
  tensors (the lower ends of the cost table of section 14.4) and the
  four-orbital cell on `4 x 4` k points.

## 12. The k-point sums of the second Born under the lists through transforms (V32)

* The decision: the owner, on 2026-12-15, on the two items that section
  11 left open. The contraction of the vertex tensors is priced and not
  taken (`docs/theory/kpoint-kanamori.md`, section 15.1: `1.1` with two
  orbitals, `4.5` on the contract alone with four, the build untouched,
  `n_k^2` stays); route F is chosen through the question tool, the k-point
  sums of the objects and of the terms as cyclic correlations through
  line transforms (section 15.3; the theory reviewed in one Oracle
  round, R40). The second item, the four-orbital cell on `4 x 4` k
  points, was measured before the stage with the binary of V31: `19 min
  27 s` at `100 / 100` (section 14.6 of the theory).
* The rule: on a grid of the lattice whose tables of sums and of
  differences are those of the cyclic groups and whose axis lengths are
  `2^a 3^b`, the objects of `SunsetClosed` are built in the frequency
  domain as products of the transformed lines, with no transform of
  their own, and every term is contracted for all the k points at once:
  the products of a tile of `256` terms with the transformed remaining
  line and the transformed objects, one inverse transform per tile, then
  the accumulation of every block of the spin from the row of its k
  point. Any other grid keeps the direct kernel of V31. The
  three-k-point kernel `sunset_k_step` stays as the reference of the
  tests.
* The code: `src/kernels/transform.rs` (`LineTransform`, the lengths
  `2^a 3^b` through the radixes `2`, `3` and `4` with the digit reversal;
  `GridTransform`, one line transform per axis, over one array, over rows
  of arrays or over columns stored side by side) and
  `src/kernels/sunset_k.rs` (`MomentumGrid::with_axes`, the check of the
  tables; `spectra`, the lines of a time element transformed once per
  chunk in both directions; `spectra_real`, `spectra_mix` and
  `spectra_mat`, the contract by tiles; the direct entries of V31 beside
  them); `src/sigma/kpoint_kanamori.rs` builds its grid with its axes.
* The conventions: the forward transform of the remaining line alone
  carries the difference or the sum (forward at a difference, backward at
  a sum) and both inverse transforms are backward; a block accumulates
  its terms in their order, so the thread counts give the same bits.
* The scratch: the objects as before (`4 nk sum n^labels` complex
  numbers per chunk), the transformed lines `16 nk n^2`, the batches
  `512 nk` and the work `2 nk`; the last three at most `0.2 MB` on `16` k
  points with four orbitals; none of them is counted by the estimate.
* The result: equal to `sunset_k_step` up to the order of the operations
  (`2.776e-15` relative on free Green's functions on `Z_2 x Z_2`,
  `1.887e-15` on `2 x 4`; the unit test at `1e-14`); the files of seven
  runs byte-identical to the first version of the path and within
  `6.1e-15` relative (`density.txt`) and `2.6e-15` (`energy.txt`) of the
  state before the stage; one thread and four threads bit-identical
  (K9 `0.0`).
* The acceptance: the unit tests
  `kernels::transform::tests::the_lines_are_those_of_the_library` (the
  lengths `1` to `96` that are `2^a 3^b`, both directions, `9.0e-16` at
  worst), `kernels::transform::tests::the_grid_transform_is_the_direct_transform`
  (one to three axes) and
  `kernels::transform::tests::the_other_grids_are_refused`;
  `kernels::sunset_k::tests::closed_objects_match_sunset_k_step` (the
  transform path beside the direct path, two grids, three widths of the
  chunks bit-identical, the path asserted to be on) and
  `kernels::sunset_k::tests::the_other_grids_keep_the_direct_sums` (a
  permuted sum table, an axis of five points);
  `tests/lattice_kanamori.rs` K4, K5, K6, K8, K9, K11 and K12 through the
  transform path within their frozen bounds.
* The cost: per time element the build takes `n_k` products per label
  tuple, the contract `n_k` products and `n_k` accumulations per term
  and structure, and the logarithm of the transforms, against `n_k^2`
  visits of the pairs before. Measured on 2026-12-15 (one thread, the
  release build, the machine loaded by other tasks, the wall times upper
  bounds): `4 x 4` k points with two orbitals at `100 / 100` `1 min 16 s`
  against `23 s`; `2 x 2` with four orbitals `1 min 21 s` against `45 s`;
  `4 x 4` with four orbitals `19 min 27 s` against `2 min 51 s`; on the
  base grid (`20 / 32`) `4 x 4` with two orbitals `4.7 s` against `1.6 s`,
  the pinned instruction count `85.26e9` against `22.15e9`
  (`100.11e9` against `38.43e9` on `2 x 2` with four orbitals, `1459.9e9`
  against `150.3e9` on `4 x 4` with four). The peaks grew by `3.8 MB` on
  `4 x 4` with two orbitals and `3.6 MB` on `2 x 2` with four against the
  table of V31 (the scratch accounts for `0.2 MB`; the rest was not
  isolated), `138.4 MB` against the estimate `131.2 MB` and `534.5 MB`
  against `511.2 MB` on `4 x 4` with four, the ratios `1.055`, `1.051`
  and `1.046` inside `[0.90, 1.10]`.
* The estimate of the theory (section 15.4: `18 s`, `16 s`, `1.6 min`)
  was low by `1.3` to `2.8` on the small grids: it left out the products
  of the terms with the transformed lines and objects and their
  accumulation into the blocks, which the profile shows to be the floor
  of the kernel (section 15.7). No grid beyond `4 x 4` k points was
  measured.

## 13. The five small cleanups (V34)

* The decision: the owner, on 2026-12-15 (point 21 of section 9 of the
  plan file): five recorded leftovers are cleaned, the simple ones
  first; the name that stays for the trace of the spectrum is `dos_t`,
  chosen through the question tool, and `dos` is refused with a
  diagnostic that names the replacement, no silent alias.
* `dos` is `dos_t`: the observable `dos` is removed (`ObservableKind::Dos`,
  its dispatch and `dos_file_rows`); `ObservableKind::ALL` has `20`
  names. The list entry `dos` and the sub-table `[observables.dos]` are
  each reported with one diagnostic (the list entry at the line of
  `list`, the sub-table at its own line): "the observable `dos` is
  `dos_t` since V34 of the v5 plan: list `dos_t` and give
  `[observables.dos_t]`, with `t` an array (`t = [10]` for one probe
  step)". `t` of `ldos` and `quasiparticle` takes one value or an array
  as before, the `t` of every other observable an array.
  `configs/lattice-quasiparticle.toml` lists `dos_t` with `t = [10]` and
  writes `dos_t.txt`, the table of its former `dos.txt` (byte for byte
  in the kickoff check of the stage; `65` lines with the `quick`
  preset). The golden standard `tests/golden/v2-dos-ring.txt` keeps its
  name (the trace of the ring of S3, written by `dos_t` from now on) and
  is paired explicitly in `s3_4_spectra_golden_standards` through
  `assert_golden_file`: the rule of `golden_of` would name
  `v2-dos-t-ring.txt`, the standard of another run (`tests/tr_arpes.rs`).
* The dead kernels: `hadamard_step` (`src/kernels/hadamard.rs`), the
  module `sum` (`src/kernels/sum.rs`: `sum_step`, `sum_step_chunk`,
  `sum_step_parallel`, `sum_point_step`) and `bubble1_pairs`,
  `bubble2_pairs` and their `_chunk` forms (`src/kernels/bubble.rs`) are
  removed together with the tests that covered them alone; `clear_step`
  keeps its coverage in
  `kernels::hadamard::tests::clear_step_zeroes_the_elements_of_the_step`.
  No script, bench or test outside `src/kernels` used a removed name.
  The unit tests of the kernels are `15` (`19` before).
* The duplicated doc line of `src/run/memory.rs` (`//! step.`) is
  removed; the estimate is unchanged.
* The closed standard output: the summary, the report, the usage and the
  version are written through one helper (`emit` in
  `src/app/feynman.rs`); a write that fails ends the program with the
  exit code `4` and one line on stderr (`error: could not write to
  stdout: ...`) instead of a panic. The exit codes are `0`, `1` (a
  configuration error), `2` (a usage error), `3` (a failed run) and `4`
  (an output that cannot be written).
* A profile is a partial table. It is checked on its own keys and their
  types (an unknown key of a preset that is not selected is still an
  error, `rule_4_unselected_preset_with_unknown_key_fails`). The checks
  that need the sizes of the table or the form of its other keys (the
  lengths of the lists, the ranges of the indices of the terms and of the
  vectors, the forms of the drive targets, the frequency) are made on
  the merged instance by `resolve` alone, at the line of the profile:
  `read_lattice` and `read_cluster` send them to a buffer that is
  dropped for a partial instance (`required` unset). A preset may
  override the lists of a table of several site-orbitals (`u = [2.0,
  2.0]` on a base of two orbitals) and add a hopping or a bond; before
  V34 such an override was refused through the default size of the
  partial instance (`expected 1 entries, found 2`, `site-orbital 1 out
  of range`). The plan left two ways ("a diagnostic naming the cause, or
  the checks moved after the merge, the diagnostic preferred"); the
  second is taken because the partial instance cannot tell a valid
  override from an invalid one, so a diagnostic would fall on every
  valid one, and the merged instance is validated in full anyway.
* The acceptance: the unit tests
  `config::observables::tests::dos_names_dos_t` (the two diagnostics at
  their lines, `from_name("dos")` is `None`) and
  `config::typed::tests::a_profile_may_override_the_lists_of_several_site_orbitals`
  (the lattice and the cluster through a selected profile; an override
  of three values of `u` on two orbitals reported on the merged instance
  at the line of the profile; the same profile not selected not
  reported); the binary case `tests/cli.rs`
  `closed_stdout_is_exit_4_and_not_a_panic` (the reading end closed as
  soon as the child runs, the exit code `4` and one line on stderr
  within twenty attempts, a panic never); the cases of
  `tests/observables.rs` that requested `dos` request `dos_t` (their `t`
  was an array already), and `tests/examples.rs` reads `dos_t.txt` of
  the example. Measured by hand with the debug binary: a configuration
  with `dos` gives the exit code `1` with the two diagnostics (lines 28
  and 35 of a copy of the example), the example writes `dos_t.txt`, the
  two profile inputs of the kickoff check give `0` with `profile =
  release`, `--dry-run | head -1` gives `4`.
