# v5 acceptance index

*Stage*: V15-V26 of `.omo/plans/feynman-v5-robustness-and-fills.md` (the
v5 plan; its blocking review by Oracle and Momus closed on 2026-12-09 in
three rounds, the revision log is section 8 of the plan; the owner
accepted it with ten confirmations, section 9). *Baseline*: Feynman
`1c5d646` (v4 committed, clean tree), KadanoffBaym `9ba596d` (clean
tree). The finding numbers (N1 to N15) are those of the review recorded
in appendix A of the plan.

Every stage fills its section with its files, its cases, the measured
values and its gates: `cargo fmt --check`, `cargo clippy --all-targets
-- -D warnings`, `cargo doc --no-deps`, the quick profile (`env -u
FEYNMAN_TEST_PROFILE cargo test`) and the release profile
(`FEYNMAN_TEST_PROFILE=release cargo test --release`). New golden
standards of v5 carry the prefix `v5-`.

## 1. Silent no-ops, checks moved forward and the docs aligned (V15)

The first stage of the roadmap of the owner (priority 1). The behaviors
N1 to N6 were reproduced with the release binary of `1c5d646` before any
edit, and `configs/` (46 files, 27 drives) was parsed to hold no repeated
drive target.

### 1.1 The stage

| Item | Change | Files | Cases |
|---|---|---|---|
| (a) | `response = "conserving"` on `[holstein]` and `[hubbard-holstein]` is a configuration error at the line of `response`: `the conserving response is not defined for the {model} table (the bubble level alone)`; exit code 1 instead of a run without an optical file. Lifted in V19 (section 5), where the two cases became `conserving_response_takes_the_phonon_tables` | `src/config/typed.rs` (`check_response` takes the model), `README.md` (the `optical_conductivity` row) | `config::typed::tests::conserving_response_takes_no_phonon_table`, `cli::conserving_response_takes_no_phonon_table` |
| (b) | a `[cluster]` or `[kanamori]` table with `2 * sites * orbitals > 24` is a configuration error on the merged instance, at the line of `sites` (of `orbitals` when the table has one site): `expected at most 24 spin-orbitals (2 x sites x orbitals), found {n}`; exit code 1 instead of 3 at run time. `ClusterError::TooManySpinOrbitals` stays for the library API | `src/config/typed.rs` (`check_size` in the joint validation chain) | `config::typed::tests::cluster_size_is_checked_on_the_merged_instance` (base file and preset), `cli::cluster_size_is_a_configuration_error` |
| (c) | a drive whose `target` repeats that of an earlier drive is a configuration error at the line of its `target`: `drive {k} repeats the target of drive {j}: a coupling takes one drive` | `src/config/typed.rs` (`check_drives`) | `config::typed::tests::a_repeated_drive_target_is_reported`, `cli::a_repeated_drive_target_is_a_configuration_error` |
| (d) | a table with one site-orbital (one q point) reads `zeeman.0` (`g.0`, `omega.0`) as the constant target at read time, the form the model is built with; the three diagnostics of an indexed drive against a constant key name the way out | `src/config/lattice.rs` (`read_lattice`) | `config::lattice::tests::single_entry_takes_the_indexed_target`, `cli::single_entry_takes_the_indexed_target` (a run with the indexed target equals the run with the bare target) |
| (e) | `KPointMigdal::new` panics on a lattice with a non-local bond (`KPointMigdal: no non-local V term`); its doc states that the approximation ignores the on-site `U` when it is used alone | `src/sigma/migdal.rs` | `sigma::migdal::tests::a_lattice_with_a_bond_is_rejected` |
| (f) | a numeric array may mix integer and float literals; an element keeps its type and the readers of the typed layer tell the two apart | `src/config/toml.rs`, `src/config/typed.rs` (test) | `config::toml::tests::numeric_arrays_mix_integers_and_floats`, `config::typed::tests::numeric_arrays_mix_integer_and_float_literals` |

### 1.2 Behavior changes

Measured with the release binary of V15 on the probes of the opening
check (under `/tmp/opencode/v15/probe`):

| Input | `1c5d646` | V15 |
|---|---|---|
| a phonon table with `response = "conserving"` | exit code 0, five files, no optical file | exit code 1: `observables.optical_conductivity.response (line 21): the conserving response is not defined for the holstein table (the bubble level alone)` |
| `[cluster]` with 13 sites | `--dry-run` exit code 0, the run exit code 3 | exit code 1: `cluster.sites (line 3): expected at most 24 spin-orbitals (2 x sites x orbitals), found 26` |
| two drives on `u.0` | exit code 0, the second drive dropped | exit code 1: `cluster.drive.1.target (line 17): drive 1 repeats the target of drive 0: a coupling takes one drive` |
| `zeeman.0` on one site-orbital, `g.0` on one q point | exit code 1 (`drive of zeeman.i needs one zeeman per site-orbital`) | exit code 0; `density.txt`, `energy.txt`, `current.txt` (and `phonon.txt`) equal those of the run with the bare target |
| `u = [0.0, 1]` | exit code 1 (`array elements must have the same type, found float and integer`) | exit code 0, read as `[0.0, 1.0]` |

The example configurations are unchanged: the `--dry-run` summaries of
the 34 files of `configs/` are identical, and the 153 output files of the
34 runs (`--threads 4`, the base grids) are byte-identical to those of the
release binary of `1c5d646`, the `output.dir` line of each `summary.txt`
(the path of the run) apart.

### 1.3 Contracts and messages

1. *TOML arrays.* Integers and floats form one numeric class; the other
   types stay homogeneous. PLAN.md appendix C.1 ("数组内元素的类型必须
   相同") and the syntax paragraph of `README.md` still state the old rule
   and are brought in line with the other contract changes of v5 in V26
   (the plan of V15 (f)). A float literal in an integer array is reported
   by the reader of the key (`lattice.nk.0: expected integer, found
   float`).
2. *Drive diagnostics.* `drive of zeeman.i needs one zeeman per
   site-orbital`, `drive of g.i needs one g per q point` and `drive of
   omega.i needs one omega per q point` now end with the way out (a
   single entry is the constant field: drive `zeeman` without the index,
   and alike for `g` and `omega`).
3. *Cluster message.* `approximation "flex"` or `"toa"` on a cluster or
   a Kanamori table with a `V` bond names every approximation that takes
   the bond: (hf, 2b, gw, tpp and tph take it; on `[kanamori]` also
   `tph-full`); the former text named 2b, tpp and tph alone.

### 1.4 Documentation aligned (N7, N8, N15)

| Statement | Before | Now | Evidence |
|---|---|---|---|
| `README.md`, scale limits | Migdal: seven bosonic contours, Hubbard-Holstein: nine | Migdal: eight, Hubbard-Holstein: ten, without the cell-periodic copy of `G` and the scratch of Migdal | `src/sigma/migdal.rs` (`Workspace`: eight `GreenSet`, `extra_correlation` always built), `kpoint_born2.rs` (two) |
| `PLAN.md` 6.4, the Migdal row | 7 bosonic sets, 13 per k point | 8 bosonic sets, 14 per k point; the measured values stay and the row says that the workspace had seven sets at the time of the measurement (the eighth came with `e1daf09`, 2026-12-07) | the same |
| `README.md`, the 12 x 12 row | `> 1 h single thread` | not completed: step 195 of 400 after 34.5 min, the corrector stalls at the rounding floor | `docs/acceptance/p9-cases.md`, section 4 |
| `src/driver/mod.rs` | one `DysonWorkspace` per thread | one per block | `src/driver/solve.rs` (`(0..n_blocks)`) |
| `src/sigma/tpp.rs`, `tph.rs`, `kpoint_tpp.rs`, `kpoint_tph.rs` | the Hartree term is the only instantaneous part | the Hartree-Fock block of the vertex is (the Fock term of a bond included) | `ladder.rs` (`add_hartree` builds `hartree_fock`), `docs/theory/vertex.md`, section 2 |
| `docs/theory/migdal.md` | a lattice with `V` is rejected because the second Born in momentum space takes the on-site `U` only | rejected because the Migdal part takes the on-site `U` alone; the second Born takes bonds | `kpoint_born2.rs` (`bonds`), `hubbard_holstein.rs` (`new`) |
| `src/sigma/hubbard_holstein.rs` | the cross diagram takes the lattice with one site-orbital per cell alone | the clause is gone | `cross.rs` (`s` site-orbitals per cell), `tests/holstein.rs` h14 to h18 (a two-site cell) |
| `tests/threading.rs` | the runs agree bit for bit | they agree to `1e-12` in `G` and `Sigma`, with the same accepted iterations and events | the assertions of the file |
| `README.md`, the `quasiparticle` row | the peak of the block | the peak is searched within `omega_max` | `src/observables/spectrum.rs` (`peak` takes the cutoff) |
| `src/run/observables.rs` | the headers of `ldos.txt` and `dos.txt` without the column `t` | with it | the headers the functions return |

Checked and left as they are: the docs of `KPointFlex` (the constructor
rejects `V` by a panic, as the module doc says) and `docs/theory/flex.md`.

### 1.5 Deviations from the plan

1. (b): only the presets `quick` and `release` exist; the unit test of
   the preset raises the size through `quick`.
2. (g): the parenthetical of the cluster message lists `hf` and `gw`
   too, beyond the plan: a run of the cluster `gw`, the Kanamori `gw` and
   the Kanamori `tph-full` with a `v` bond exits 0 on `1c5d646` (measured
   before the edit).
3. The Migdal row of `PLAN.md` 6.4 was not re-measured; its measured
   values are those of the seven-set workspace and the row says so.
4. The unit test `heterogeneous_arrays` of `toml.rs` lost its assertion
   on `[1, 2.0]`, as the contract change intends.
5. The assertions of `tests/cli.rs` on the three reworded drive
   diagnostics are substrings of the new messages and were not touched.
6. Process, my slips, all caught and corrected: one batch edit was
   rejected for an item in an unsupported format (nothing landed); the
   first launch of the baseline script ran before its output directories
   existed and wrote nothing, and the second one was killed by my own
   `pkill -f` pattern. `cargo fmt` was run as its own edit three times,
   each after a checkpoint and followed by the todo update. No slip of
   the todo rule in V15.

### 1.6 Gates of V15 and the state of the tree

On `1c5d646` plus the uncommitted changes of V15, against KadanoffBaym
`9ba596d` (clean tree), on 2026-12-09, all at the repository root:
`cargo fmt --check` pass; `cargo clippy --all-targets -- -D warnings`
pass; `cargo doc --no-deps` without warnings; quick profile 823 passed,
0 failed, 31 ignored (18:52 to 18:59); release profile 823 passed, 0
failed, 31 ignored (18:59 to 19:12); over 36 result lines, the count of
V14. 812 + 11 = 823: seven unit cases of the library (`toml`, `typed`
four, `lattice`, `migdal`) and four cases of `tests/cli.rs`. No golden
was written or touched. In `scripts/`: `cargo check --workspace` pass
without warnings. New file: `docs/acceptance/v5-index.md`; 16 files
modified; nothing committed.

### 1.7 Observations outside the stage

- Piping the standard output of the binary into a reader that closes
  early (`feynman ... --dry-run | head`) makes it panic with `failed
  printing to stdout: Broken pipe` and exit 101. Not in the plan.

## 2. Property tests, first phase (V16)

The first stage of priority 2. The properties are defined and derived in
`docs/theory/spectrum.md`, section 6 (the FDT residual and its
reference); the reference was revised in the fourth review round of the
plan (amendment R12, section 8 of the plan): a one-sided retarded history
at every step, the rectangle, and P16-1 at `beta = 1`.

### 2.1 The stage

| Item | Change | Files | Cases |
|---|---|---|---|
| (a) | the pointwise FDT residual. `history_spectrum`: the rectangle spectrum of the one-sided retarded history `G^R (t, 0)` of an equilibrium state, at every step up to `t_max`, on a zero-padded grid, with the half weight at `t = 0`; `fdt_lesser`: the integral of the theorem at every sample `tau_s` of the window; `fdt_reader`, `FdtResidual` and `fdt_residual`: the pointwise residual of a lesser component against a reference sample set, after the same sampling and window as the Wigner transform of the observables | `src/observables/diagnostics.rs`, `src/observables/mod.rs` (re-export), `docs/theory/spectrum.md` | `the_history_of_free_levels_weighs_one_and_peaks_at_the_levels`, `the_fdt_samples_of_free_levels_are_the_pole_sum`, `the_residual_against_the_pole_reference_vanishes` |
| (b) | the property tests on a fixed grid, independent of the test profile: `nt = 60`, `ntau = 64`, `hstep = 0.05`; P16-1 at `beta = 1` (the probe step 30, the window 10), P16-2 and P16-3 at `beta = 5` (the probe steps 20 and 40) | `tests/properties.rs` (new) | `p16_0_free_systems`, `p16_1_fdt_{second_born, gw, tpp, tph, flex, toa, kanamori_second_born}`, `p16_2_3_{second_born, gw, tpp, tph, flex, toa, kanamori_second_born}` |
| (c) | the weak-coupling exponent with the bond: case X on the cluster (the site densities of the asymmetric dimer) and case X-K in momentum space (the momentum distribution `n_k` of the ring of four sites), both against the exact evolution of `HubbardModel::with_v`, which enters an integration test for the first time and is checked once against the Kanamori image (`U' = V`, `J = 0`) | `tests/vertex.rs` | `x_weak_coupling_exponent_with_v`, `x_weak_coupling_exponent_with_v_in_momentum_space` |
| helpers | `Run::with_block` takes the block size from the cluster (`Run::sized` private to the module); `kanamori_atom` moved from `tests/kanamori.rs` to `tests/util` | `tests/util/cluster.rs`, `tests/util/mod.rs`, `tests/kanamori.rs`, `tests/kanamori_ladder.rs` | the 14 + 7 cases of the two Kanamori binaries |

### 2.2 The errors of the reference (measured)

- *The finite history.* With the history doubled from 1.5 to 3.0, the
  reference of the free dimer built from the retarded history differs
  from the analytic poles by 0.32 and 0.27 percent of the spectral scale
  at `beta = 1`, by 7.6 and 2.5 percent at `beta = 5`; the two references
  differ pointwise by 0.364 percent at `beta = 1` and by 5.1 percent at
  `beta = 5`. P16-1 is therefore done at `beta = 1`, and every correlated
  case measures the change of its reference on halving the history.
- *The cut at the Nyquist frequency.* The frequency grid cuts the tails
  of the rectangle beyond `pi / hstep`: on two free levels `1.7e-4` in
  the samples at `beta = 1` with the history 10, and `2.6e-5` in the
  windowed spectrum (0.03 percent of its scale 0.100). This is the
  accuracy of the reference itself, far below the change of the finite
  history; the time-domain convolution kept as the fallback was not
  needed.

### 2.3 Thresholds and measured values

Quick profile (the grid is the same in both profiles), 2026-12-09. The
residuals are in the units of `f A`; the scale is the largest
`| Im G~^< | / (2 pi)` of the case. Every threshold is frozen in
`tests/properties.rs`.

*P16-0, the free systems* (`beta = 1` and `beta = 5`; FDT against the
analytic poles, tolerance `1e-6`; invariance `1e-8`; the sum rule within
the cutoff 8, tolerance `5e-3`):

| System | `beta` | FDT residual | scale | invariance | sum rule, full grid | within the cutoff 8 |
|---|---|---|---|---|---|---|
| dimer | 1 | `7.35e-9` | `7.57e-2` | `0` | `3e-16` | `3.21e-3` |
| Kanamori atom | 1 | `1.42e-7` | `1.30e-1` | `0` | `7e-16` | `4.36e-3` |
| dimer | 5 | `7.68e-9` | `7.95e-2` | `0` | `3e-16` | `3.21e-3` |
| Kanamori atom | 5 | `1.73e-7` | `1.59e-1` | `0` | `7e-16` | `4.36e-3` |

*P16-1, the FDT at `beta = 1`* (dimer at `U = 2`, `mu = 1`; the Kanamori
atom at `U = 2`, `U' = 1.2`, `J = 0.5`, `mu = 1.5`; the reference from
the history 3.0, its change on halving the history; residual tolerance
`2e-3`, the change at most `4e-4`):

| Approximation | residual | change of the reference | scale |
|---|---|---|---|
| `2b` | `1.60e-5` | `1.17e-4` | `7.29e-2` |
| `gw` | `1.21e-5` | `1.35e-4` | `7.26e-2` |
| `tpp` | `2.91e-5` | `1.16e-4` | `7.35e-2` |
| `tph` | `4.38e-6` | `1.33e-4` | `7.19e-2` |
| `flex` | `5.93e-6` | `1.55e-4` | `7.21e-2` |
| `toa` | `1.60e-5` | `1.17e-4` | `7.29e-2` |
| Kanamori `2b` | `6.54e-6` | `3.15e-4` | `6.67e-2` |

The threshold is 6.4 times the largest change of the reference (the
five-fold rule of R12) and about 70 times the largest residual: the
correlated states satisfy the theorem to `4e-6` to `3e-5`, below what the
reference itself resolves.

*P16-2 and P16-3 at `beta = 5`* (invariance tolerance `1e-5`; the sum
rule on the full grid `1e-12`, within the cutoff 8 `1e-2`):

| Approximation | invariance (steps 20 and 40) | sum rule, full grid | within the cutoff 8 |
|---|---|---|---|
| `2b` | `3.84e-7` | `1e-15` | `1.51e-3` |
| `gw` | `5.51e-8` | `9e-16` | `1.18e-3` |
| `tpp` | `2.23e-7` | `9e-16` | `1.53e-3` |
| `tph` | `2.96e-7` | `7e-16` | `9.30e-4` |
| `flex` | `4.97e-7` | `4e-16` | `8.30e-4` |
| `toa` | `3.81e-7` | `2e-16` | `1.51e-3` |
| Kanamori `2b` | `1.78e-8` | `1e-15` | `4.60e-4` |

The weight beyond the cutoff is the leakage of the Hann window (it is
larger on the free dimer, `3.2e-3`, than on any correlated case), not an
error of the spectrum; the threshold of 1 percent guards against
spurious weight at high frequency.

### 2.4 The weak-coupling exponent with the bond (cases X and X-K)

Quick profile, solver order 4, `nt = 20`, `ntau = 24`, `beta = 5`; the
quench `(U, V): (0, 0) -> lambda (1, 0.5)` at `t = 0`, `lambda = 1/2,
1/4, 1/8`; the error is the largest deviation from the exact evolution
over the sites (the k points) and the steps; the exponents are
`log2 ( e (lambda) / e (lambda / 2) )` for the two pairs.

| Case | Approximation | `e (1/2)` | `e (1/4)` | `e (1/8)` | exponents | asserted |
|---|---|---|---|---|---|---|
| X, cluster | `hf` | `4.42e-3` | `1.13e-3` | `2.85e-4` | 1.97, 1.99 | 1.7 to 2.6 |
| X | `2b` | `5.28e-4` | `6.82e-5` | `8.66e-6` | 2.95, 2.98 | 2.7 to 3.6 |
| X | `gw` | `4.33e-3` | `1.12e-3` | `2.85e-4` | 1.95, 1.98 | recorded |
| X | `tpp` | `9.80e-4` | `1.26e-4` | `1.57e-5` | 2.96, 3.00 | 2.7 to 3.6 |
| X | `tph` | `3.90e-3` | `1.07e-3` | `2.78e-4` | 1.86, 1.94 | recorded |
| X-K, momentum space | `hf` | `1.53e-2` | `3.84e-3` | `9.62e-4` | 1.99, 2.00 | 1.7 to 2.6 |
| X-K | `2b` | `2.93e-3` | `3.71e-4` | `4.63e-5` | 2.98, 3.00 | 2.7 to 3.6 |
| X-K | `gw` | `1.97e-3` | `4.57e-4` | `1.15e-4` | 2.10, 1.99 | recorded |
| X-K | `tpp` | `7.15e-3` | `1.01e-3` | `1.33e-4` | 2.82, 2.92 | 2.7 to 3.6 |
| X-K | `tph` | `4.04e-3` | `6.64e-4` | `1.22e-4` | 2.61, 2.45 | recorded |

The Hartree-Fock theory and the two approximations that close the direct
term alone with a bond (`gw`, `tph`) start at the second order; the
second Born, with the exchange term of the bond, and the particle-particle
ladder start at the third order, on the cluster and in momentum space
alike. `HubbardModel::with_v` and the Kanamori image agree on the
equilibrium site densities within `1e-12`.

### 2.5 Deviations from the plan

1. P16-1 at `beta = 1`, the history doubled and halved from 3.0, and the
   integral of the theorem at every sample (the samples obey
   `G^< (-tau) = - G^< (tau)^dag` by themselves): amendment R12.
2. The reference carries a second error, the cut of the rectangle's
   tails at the Nyquist frequency (2.6e-5 in the windowed spectrum); the
   unit cases assert the measured values, not rounding.
3. Case X-K measures the momentum distribution `n_k`: the state and the
   quench of the ring are translation invariant, so a site density is
   the filling at every time and no observable.
4. The bonded `tpp` is asserted at the third order (the plan left its
   expectation to the opening check; `docs/theory/kpoint_ladder.md`,
   section 6).
5. P16-2 and P16-3 also run on the Kanamori atom (the plan names the
   systems of P16-1 alone).
6. The FDT of the free Kanamori atom is asserted to `1e-6`, the
   accuracy of the propagation of its free pole (1.5 below `mu` at
   `beta = 1`; measured `1.42e-7`), the dimer to the same threshold
   against `7.4e-9`.
7. The sum rule within the cutoff is the leakage of the window (0.3 to
   0.4 percent of the weight beyond `| omega | > 8` on the free systems);
   its threshold is 1 percent.
8. Process, caught and corrected: the first version of the three unit
   cases asserted rounding-level agreement; the box weight about a level
   was dropped from the first case (the lobes of the rectangle of the two
   levels, 1.6 apart, overlap); one clippy finding (`int_plus_one`); the
   free-atom threshold `1e-7` became `1e-6` after the measurement; the
   first launch of the release gate was killed by the timeout of the
   shell and was launched again detached.

### 2.6 Gates of V16 and the state of the tree

On `1c5d646` plus the uncommitted changes of V15 and V16, against
KadanoffBaym `9ba596d` (clean tree), on 2026-12-09, at the repository
root: `cargo fmt --check` pass; `cargo clippy --all-targets -- -D
warnings` pass; `cargo doc --no-deps` without warnings; quick profile
843 passed, 0 failed, 31 ignored (7 min 21 s of test time; finished by
20:14); release profile 843 passed, 0 failed, 31 ignored (20:17 to 20:30: a
2 min 12 s build, about 10 min of tests), over 37 result lines. 843 = 823 + 20: three unit cases of
`diagnostics`, the 15 cases of `tests/properties.rs` and the two cases
of `tests/vertex.rs`; the longest new case takes under 2 s. No golden was
written or touched. In `scripts/`: `cargo check --workspace` pass without warnings. Over V15: 8
files modified, one new (`tests/properties.rs`); nothing committed.

### 2.7 Observations outside the stage

- The properties hold to the same degree for every conserving
  approximation (`toa` and `2b` agree within the noise of the solver):
  they certify that a state is a correlated equilibrium state, not the
  quality of an approximation, which stays with the error tables against
  ED.
- The reference built from the retarded history is limited to `beta` of
  order 1 by the kernel tail `e^{ - pi | tau | / beta }`; the
  time-domain principal-value convolution of the Fermi kernel would
  extend it to `beta = 5`, at the price of the local term of the kernel.
  Not needed for P16-1.

## 3. Property tests, second phase (V17)

The spectral observables against the exact evolution, the
fluctuation-dissipation theorem of the self-energy, the `--check` mode of
the external comparisons and the register of the tolerated
non-convergence. The grid of the spectral cases is fixed (`nt = 40`,
`ntau = 64`, `hstep = 0.05`, `beta = 5`, the probe step 20, the window
10, `nfft = 256`) and does not depend on the test profile.

### 3.1 The stage

| Item | Change | Files | Cases |
|---|---|---|---|
| (a) | `spectral_reader`: `spectral_function` on the samples of a reader (the transform and the anti-Hermitian projection on the pairs `(t + s, t - s)` that the Wigner transform reads), `spectral_function` itself goes through it; the exact evolution sampled on these pairs (`util::ed_sampled`: one call of `RealTimeEvolution::green_retarded` per `s` and element). The weak-coupling exponents of `ldos` against the exact spectrum on the Hubbard atom after the quench `U: 0 -> U` and on the asymmetric dimer in equilibrium; the moment of `tr_pes`; `self_energy` of the atom against its closed form; `tr_arpes` of the reference cell through the binary | `src/observables/spectrum.rs`, `src/observables/mod.rs`, `tests/util/spectrum.rs` (new), `tests/util/mod.rs`, `tests/spectral_ed.rs` (new), `tests/tr_arpes.rs` | `u7_reader_form_equals_the_component_form`, `l1_ldos_exponent_on_the_atom`, `l2_ldos_exponent_on_the_asymmetric_dimer`, `l3_photoemission_moment`, `l4_self_energy_of_the_atom`, `s17_1_against_the_exact_evolution` |
| (b) | P17-1, the construction of P16-1 on the two-time self-energy (its retarded history and its lesser component), in the cases of P16-1, on the solutions those cases solve anyway | `tests/properties.rs` | the seven `p16_1_fdt_*` cases |
| (c) | `--check` in `chain-2b-vs-kb`, `lattice-gw-vs-kb` (the free case) and `ed-vs-nqist`: the deviations against a tolerance, the exit code 1 beyond it | the three `scripts/*/src/main.rs`, `docs/acceptance/kb-comparison.md` | outside the suites, section 3.6 |
| (d) | the register of the tolerated non-convergence of case C, per test profile: a failure outside the register fails the case, a registered failure that does not occur fails it | `tests/kanamori_ladder.rs` | `c_quenches_conserve` |

### 3.2 The exponents of the spectral function (L1, L2)

The error is the largest absolute difference of the rows of `ldos` (the
spin sum per site-orbital, every frequency of the grid) between the
approximation and the exact spectrum of the same window; the exponents
are `log2 ( e (lambda) / e (lambda / 2) )` for `lambda = 1 / 2, 1 / 4,
1 / 8`, the same ranges as case E2 of `tests/toa.rs`. The couplings are
`lambda U1` with `U1` per approximation: `1` for the Hartree-Fock
theory, `1 / 2` where the error starts at the third order, `2` where it
starts at the fourth (their errors are a power of the coupling higher).

*L1, the Hubbard atom after the quench* (`eps = 0`, `mu = 0.5`; the free
spectrum against the exact one `4.4e-10`, tolerance `1e-7`):

| Approximation | `U1` | errors | exponents | asserted |
|---|---|---|---|---|
| `hf` | 1 | `3.64e-4`, `9.10e-5`, `2.28e-5` | 2.00, 2.00 | 1.7 to 2.6 |
| `2b` | 1/2 | `3.11e-6`, `3.88e-7`, `4.84e-8` | 3.00, 3.00 | 2.7 to 3.6 |
| `gw` | 1/2 | the ones of `2b` | 3.00, 3.00 | 2.7 to 3.6 |
| `tpp` | 2 | `7.87e-6`, `5.00e-7`, `3.13e-8` | 3.98, 4.00 | 3.5 to 5.0 |
| `tph` | 1/2 | the ones of `2b` | 3.00, 3.00 | 2.7 to 3.6 |
| `flex` | 2 | `7.87e-6`, `5.00e-7`, `3.13e-8` | 3.98, 4.00 | 3.5 to 5.0 |
| `toa` | 2 | `1.92e-5`, `1.21e-6`, `7.59e-8` | 3.98, 4.00 | 3.5 to 5.0 |

*L2, the asymmetric dimer in equilibrium* (the levels `- 0.4` and
`0.6`, the hopping `1`, `mu = 0.1`; the free spectrum `1.76e-8`):

| Approximation | `U1` | errors | exponents | asserted |
|---|---|---|---|---|
| `hf` | 1 | `9.58e-4`, `2.30e-4`, `5.65e-5` | 2.06, 2.03 | 1.7 to 2.6 |
| `2b` | 1/2 | `4.54e-6`, `6.17e-7`, `7.96e-8` | 2.88, 2.96 | 2.7 to 3.6 |
| `gw` | 1/2 | `4.95e-6`, `6.23e-7`, `7.93e-8` | 2.99, 2.97 | 2.7 to 3.6 |
| `tpp` | 1/2 | `1.26e-5`, `1.55e-6`, `2.02e-7` | 3.03, 2.94 | 2.7 to 3.6 |
| `tph` | 1/2 | `1.60e-5`, `1.88e-6`, `2.15e-7` | 3.09, 3.13 | 2.7 to 3.6 |
| `flex` | 2 | `7.77e-4`, `4.64e-5`, `2.60e-6` | 4.07, 4.16 | 3.5 to 5.0 |
| `toa` | 2 | `1.82e-4`, `7.74e-6`, `4.27e-7` | 4.55, 4.18 | 3.5 to 5.0 |

The particle-particle ladder errs at the fourth order on the atom (the
only two-particle state is the doubly occupied atom, a single level: the
ladder sums the scattering of a pair off it exactly) and at the third
order on the dimer.

*`tr_arpes` of the reference cell through the binary (S17-1).* The
dimer of L2 as a lattice of one cell, the same grid, `execute` and the
file: the free file stands against the exact spectrum to `1.76e-8`
(tolerance `1e-7`); `hf`, `2b` and `toa` keep the exponents of L2 with
the same errors (2.06 and 2.03, 2.88 and 2.96, 4.55 and 4.18); the file
of the cell under `2b` equals the `ldos` rows of the cluster of the same
system to `1.7e-16` on 512 rows (tolerance `1e-12`): the reference cell
is the Gamma point of the cluster.

### 3.3 The self-energy of the atom (L4)

The thermal state of the free atom is diagonal in the number states,
which are the eigenstates of the quenched Hamiltonian: the exact kernel
is a function of the time difference with the initial occupation
`n = f (xi0)`, `xi0 = - mu`, and `Sigma (omega) = G0^-1 - G^-1` reads
`U n + U^2 n ( 1 - n ) / [ omega - xi0 - U ( 1 - n ) ]`. The error is
the largest absolute difference of `Re Sigma` and of `Im Sigma` of
`self_energy` (the instantaneous block plus the window transform of the
two-time part) against the closed form through the same transform. The
exact kernel agrees with the closed form on the samples of the window to
`2.3e-16` (tolerance `1e-12`).

| Approximation | `U1` | errors | exponents | asserted |
|---|---|---|---|---|
| `hf` | 1 | `8.76e-3`, `2.19e-3`, `5.48e-4` | 2.00, 2.00 | 1.7 to 2.6 |
| `2b` | 1/2 | `1.37e-4`, `1.72e-5`, `2.15e-6` | 3.00, 3.00 | 2.7 to 3.6 |
| `gw` | 1/2 | the ones of `2b` | 3.00, 3.00 | 2.7 to 3.6 |
| `tpp` | 2 | `4.70e-4`, `2.99e-5`, `1.88e-6` | 3.97, 3.99 | 3.5 to 5.0 |
| `tph` | 1/2 | the ones of `2b` | 3.00, 3.00 | 2.7 to 3.6 |
| `flex` | 2 | `4.70e-4`, `2.99e-5`, `1.88e-6` | 3.97, 3.99 | 3.5 to 5.0 |
| `toa` | 2 | `1.14e-3`, `7.25e-5`, `4.55e-6` | 3.98, 3.99 | 3.5 to 5.0 |

### 3.4 The moment of the photoemission intensity (L3)

The integral of `I_oo` of `tr_pes` over the full grid of the frequencies
(the spin sum) equals the occupation of the site-orbital averaged with
the squares of the weights of the probe over the window. On the
reference cell of the dimer under the second Born: the free solution at
`U = 0` against the exact occupation averaged the same way, `1.26e-7`
(the accuracy of the free propagation; tolerance `1e-6`); the
interacting solution at `U = 1 / 2` against its own occupation,
`4.4e-16` (tolerance `1e-12`). Against the exact occupation the
interacting moment differs by `1.76e-3`, the error of the density of the
second Born at `U = 1 / 2`, not an error of the observable.

### 3.5 P17-1: the FDT of the self-energy

The construction of P16-1 on the two-time self-energy of the same
solutions, at `beta = 1`; the units are those of section 2.3.

| Approximation | residual | change of the reference | scale |
|---|---|---|---|
| `2b` | `8.48e-7` | `5.46e-6` | `6.30e-2` |
| `gw` | `1.29e-6` | `1.03e-5` | `7.15e-2` |
| `tpp` | `1.42e-6` | `9.63e-6` | `4.79e-2` |
| `tph` | `2.68e-6` | `1.53e-5` | `9.26e-2` |
| `flex` | `2.08e-6` | `3.48e-5` | `8.68e-2` |
| `toa` | `7.04e-7` | `5.46e-6` | `6.30e-2` |
| Kanamori `2b` | `1.34e-6` | `6.73e-6` | `9.32e-2` |

The residual tolerance is `2e-4`: 5.7 times the largest change of the
reference on halving the history (the rule of R12) and 75 times the
largest residual; the change is at most `4e-5`.

### 3.6 The external comparisons with `--check`

```sh
(cd scripts/chain-2b-vs-kb && cargo run --release -- quick --check)
(cd scripts/chain-2b-vs-kb && cargo run --release -- release --check)
(cd scripts/lattice-gw-vs-kb && cargo run --release -- quick --check)
(cd scripts/lattice-gw-vs-kb && cargo run --release -- release --check)
(cd scripts/ed-vs-nqist && cargo run --release -- --check)
```

The flag goes with either parameter set, in any order; the interacting
cases of `lattice-gw-vs-kb` stay report only. The tolerances are
absolute: far above the round-off of the recorded numbers, far below the
change of an equation, of the discretization or of an observable. All
five commands pass (exit code 0) on 2026-12-09, against KadanoffBaym
`9ba596d` and nQIST `50dd316` (`ed-vs-nqist` builds on this machine; the
recorded numbers of that script are in `docs/acceptance/p3-cases.md`
and `docs/acceptance/p12-cases.md`, the ones of the two others in
`docs/acceptance/kb-comparison.md`).

| Script | Checked quantities | Quick set | Release set | Tolerance |
|---|---|---|---|---|
| `chain-2b-vs-kb` | site densities, energies | `2.331e-15`, `2.420e-14` | `4.330e-15`, `1.599e-14` | `1e-9` |
| `lattice-gw-vs-kb` | the free case `U = V = 0`: density, kinetic energy, interaction energy, plain current, Peierls current | `4.713e-14`, `4.624e-14`, `0`, `1.527e-15`, `4.129e-15` | `5.029e-14`, `4.924e-14`, `0`, `2.054e-15`, `3.726e-15` | `1e-9` |
| `ed-vs-nqist` | the worst difference (Hubbard models and the phonons) | `1.343e-14` | the same script | `1e-12` |

The failure path was taken once on `chain-2b-vs-kb` with a tolerance of
`1e-30`: the line `FAIL` and the exit code 1; an unknown argument prints
the usage.

### 3.7 The register of the tolerated non-convergence

Case C of `tests/kanamori_ladder.rs` solves the particle-hole ladder
through `try_solve_tph`; a solve whose corrections do not converge is an
inner error. The register is `tolerated()`: the quick profile holds one
entry, the quench of `J` at the order 4 (the preconditioned corrections
of the Matsubara solve: the residual `3.9e9` after `24`); the release
profile holds none (all twelve solves converge there). The failures of
the case must be exactly the entries: both directions were taken once
by temporary runs (the register emptied: `a failure of the
particle-hole ladder outside the register`; an entry added: `the
register is stale`).

### 3.8 Deviations from the plan

1. The dimer is taken in equilibrium, not after the quench. Measured
   first on the quench, the error of its spectrum in the largest
   absolute difference has no cubic window on this grid: `2b` 2.92 and
   2.52, `gw` 2.09 and 2.80, `tpp` 3.72 and 3.68 at `U = 1 / 2, 1 / 4,
   1 / 8` (the transient of the two-particle excitations), and below
   `U` of about `0.05` the floor of the propagation (`2e-8`). The
   density of case E2 does not show this.
2. The couplings of the exponents are `lambda U1` with `U1` per
   approximation (1, 1/2, 2), not one amplitude for all.
3. The exact retarded kernel is sampled on `s = 0..=window` alone: the
   retarded transform reads no pair with a negative `s`.
4. `self_energy` takes the closed form of the atom as the reference, not
   the two-time Dyson equation solved on the samples: the state stays
   diagonal under the quench, and the exact kernel agrees with the
   closed form to `2e-16`.
5. `tr_pes`: the plan compares the moment with the exact density averaged
   with the probe weights. That holds for the free solution; the
   interacting moment is compared with the occupation of the same
   solution (the identity of the observable).
6. `tr_arpes` goes through the binary for one approximation of every
   family (`hf`, `2b`, `toa`); the seven approximations are covered by
   L2 on the cluster path, and the cell equals the cluster to `1.7e-16`.
7. P17-1 is asserted inside the seven cases of P16-1 (no new solve, no
   new case name).
8. The register of (d) is per test profile.
9. Process, caught and corrected: the first `tr_pes` case compared the
   interacting moment with the exact occupation (an approximation error,
   `1.76e-3`); the first amplitude rule put the particle-particle ladder
   of the atom with the third-order family (its error reaches the floor
   at `U = 1 / 16`, exponent 2.68); the first column of `tr_arpes.txt`
   is the physical time; the file and `ldos_rows_cluster` list the rows
   in different orders; two clippy findings (`too_many_arguments` on
   `spectral_reader`, the repository's attribute; `matches!`).

### 3.9 Gates of V17 and the state of the tree

On `1c5d646` plus the uncommitted changes of V15 to V17, against
KadanoffBaym `9ba596d` (clean tree), on 2026-12-09, at the repository
root: `cargo fmt --check` pass; `cargo clippy --all-targets -- -D
warnings` pass; `cargo doc --no-deps` without warnings; quick profile
849 passed, 0 failed, 31 ignored (about 14 min, finished by 21:38);
release profile 849 passed, 0 failed, 31 ignored (21:38 to 21:52: the
build and about 11 min of tests), over 37 result lines. 849 = 843 + 6:
the unit case `u7` of `observables::spectrum`, the four cases of
`tests/spectral_ed.rs` and `s17_1` of `tests/tr_arpes.rs`; the four
spectral cases take 22.5 s together, `s17_1` 2.9 s, both profiles alike.
No golden was written or touched, and no file under
`docs/acceptance/approximation-error/` changed. In `scripts/`:
`cargo check --workspace` pass without warnings, `cargo fmt --all
-- --check` clean. Over V16: 12 files modified, two new
(`tests/spectral_ed.rs`, `tests/util/spectrum.rs`); nothing committed.

### 3.10 Observations outside the stage

- The particle-hole channel is invisible in the self-energy of the
  one-orbital atom: `tph` equals `2b` and `flex` equals `tpp` to six
  digits in every error of L1 and L4; on the half-filled dimer of P16-1
  `toa` equals `2b` in the FDT residual and its scale. On these two
  systems an error against ED tests the particle-particle channel alone.
- The truncation error of the propagation at the order 4 with `h = 0.05`
  is `1.5e-7` in `G^R` of the dimer at small time differences and
  `1.8e-8` in its Hann-windowed spectrum (`4e-10` on the atom): a
  spectral error against ED cannot go below it without a finer grid.

## 4. The memory estimate and the precheck of the dry run (V18)

Priority 3a of the roadmap of the owner: the binary estimates the peak
memory of a run from its configuration alone, prints the estimate in its
summary and warns when it exceeds a budget; the estimate is calibrated
against measured peaks.

### 4.1 The stage

| Item | Change | Files | Cases |
|---|---|---|---|
| (a) | The estimator `run::memory::estimate(&Config) -> Option<MemoryEstimate>`: the two-time objects of the approximation and of the driver by their constructors, the `DysonWorkspace` and the `Vie2Workspace` by the fields of the library, the peak as the largest of the stages of a run, the process itself as a constant. The pair counts come from the constructors of the bases (`PairBasis::bonded`, `connected`, `scattered`; `n_types` is new); `PairBasis`, `PairChannel` and `KPointChannel` are re-exported as `pub(crate)` | `src/run/memory.rs` (new), `src/sigma/kpoint_pairs.rs`, `src/sigma/mod.rs`, `src/run/mod.rs` | `run::memory::tests::l1` to `l5`: every table of objects against hand counts, the stages, the probe solves, the lines and the warning |
| (b) | The summary ends with `memory.payload`, `memory.workspaces`, `memory.estimated_peak` and `memory.budget`, in GB. The budget is `--memory-budget <GiB>`, else `MemAvailable` of `/proc/meminfo`, read once; without one no line `memory.budget` and no precheck. Above the budget one warning on stderr, after the summary is flushed, and the run goes on. `summary.txt` carries the same block through `execute_with_budget`; `execute_with` gives no budget | `src/app/feynman.rs`, `src/run/execute.rs`, `src/run/mod.rs`, `src/run/output.rs`, `src/run/cluster.rs`, `src/run/lattice.rs`, `src/run/holstein.rs`, `README.md`, `PLAN.md` (appendix C.6) | `cli::memory_block_is_printed_and_written` (hand counts), `cli::memory_warning_never_rejects` (the dry run and the run at a budget of `1e-6` GiB), `cli::memory_budget_option_is_validated`, `cli::summary_file_is_the_first_file` (now at a fixed budget), `cli::option_value_may_follow_an_equals_sign` (the option in both spellings at a fixed budget), `cli::help_and_version_options` (the usage names the option), `observables::s1_1` (the three lines of `execute`), `observables::s1_5` (the block after the observables) |
| (c) | The calibration of section 4.3; `scripts/lattice-bench` prints the three lines of the estimate before its solve (the model of the script, resolved from its text); the section "Scale limits" of the README rewritten on the estimates | `scripts/lattice-bench/src/main.rs`, `README.md` | outside the suites |

### 4.2 What is counted

- *The contour.* One contour of a block `s x s` (the four stored
  components of a `ContourGreen`) takes `16 s^2 B` bytes, a `Complex`
  being `16` bytes, with `B = (nt + 1) (nt + 2) + (ntau + 1) (nt + 2)`
  blocks.
- *The stages.* A *set* is a copy of the layout of `G`: the one block
  `d x d`, `d = 2 x sites x orbitals`, of a cluster; per k point the two
  spin blocks `n x n` of a lattice. (1) The main solve keeps `G`, `Sigma`
  and the buffer of the previous iterate (three sets), the objects of the
  approximation and the Dyson workspaces; the evaluation of the one-shot
  mode keeps `G0` in place of the buffer. (2) The one-shot mode solves
  its base point first: the free propagator with `G0` and its zero
  self-energy, a fourth set beside the two of the run; a base point named
  by `solver.base` with the three sets of that solve, `G0`, `Sigma` of
  the run and the objects of the base approximation (the objects of the
  main one come at its first evaluation, after). (3) The probe solves of
  the conserving optical response (`cluster`, `kanamori`, `lattice`) keep
  `G` of the run and, on the grid of the probe (`nt` the last probe step
  with its window, the same `ntau`), the approximation built anew, its
  three sets and the Dyson workspaces; a lattice that takes the analytic
  kernel solves nothing. The peak is the largest of the stages.
- *The objects.* Read from the constructors of `sigma`: allocated at the
  first evaluation, kept until the approximation is dropped. A *boson* of
  size `s` is one contour of a block `s x s` (per q point on a lattice); a
  ladder is five bosons and one `Vie2Workspace`; the counts of the pair
  bases come from the constructors of the bases. Per q point on a
  lattice, per run on a cluster:

  | Table | Approximation | Objects |
  |---|---|---|
  | `cluster` | `hf` | none |
  | | `2b` | 2 bosons `d` |
  | | `gw` | one ladder `d` |
  | | `tpp`, `tph` | one ladder `d`, of the pair basis of the `V` bonds with bonds |
  | | `flex` | 2 bosons `d`, three ladders `d`, 2 sets |
  | | `toa` | 10 bosons `d`, 2 sets |
  | `kanamori` | `hf`, `2b` | none |
  | | `gw` | one ladder `d` |
  | | `tpp` | one ladder of the pairs a tuple creates |
  | | `tph` | one ladder of the density pairs |
  | | `tph-full` | one ladder of the full antisymmetrized kernel |
  | | `toa` | 4 bosons of the basis of `tpp` and 4 of that of `tph-full`, 1 set |
  | | `flex` | one ladder of each of those two bases, 1 set |
  | `lattice` | `hf` | none |
  | | `2b` | 2 bosons `n`, 6 with `V` bonds; 1 set |
  | | `gw` | 4 bosons `2n` and 6 bosons `n`; 1 set |
  | | `tpp`, `tph` | 10 bosons `n`, one ladder per spin; with `V` bonds 5 bosons of the pair basis; 1 set |
  | | `flex` | the objects of `2b`, `gw`, `tpp` and `tph`, 2 more sets |
  | | `toa` | 18 bosons `n`; 5 sets |
  | `holstein` | `migdal` | 8 bosons `1`; 2 sets |
  | `hubbard-holstein` | `2b+migdal` | the objects of `migdal` and of `2b`, 1 more set |
  | | `2b+migdal+cross` | 9 bosons `1` and 15 bosons `n`; 6 sets |

- *The workspaces.* By the fields of the library: a `DysonWorkspace` of
  the solver order `k` for blocks `s x s` is `(3 k^2 + 5 k + 19) s^2`
  blocks of the start-up systems and the temporaries, `8 (ntau + 1) s^2`
  of the left-mixing system and the cache of the convolution and
  `3 (nt + 1) s^2` of the buffers the propagation fills, one per block of
  a solve (one on a cluster, `2 nk` on a lattice); a `Vie2Workspace` is
  `(3 k^2 + 5 k + 15) s^2`, `6 (ntau + 1) s^2` and `2 (nt + 1) s^2`, one
  per chunk of the threads of every ladder.
- *The process.* The constant `4.5 MB`: where nothing else is uncounted,
  the measured peak of the release binary exceeds the counted objects by
  `4.6` to `6.1 MB` (`3.7 MB` after the configuration is read).
- *Not counted.* The one-time records (`Sigma^HF` and the vertices), the
  two contours of a residual under `--diagnostics`, and the
  frequency-domain seed of the Matsubara stage of the ladders (section
  4.7).
- *Units.* The lines are in GB, `1e9` bytes; the option is in GiB, so
  `--memory-budget 1` prints `memory.budget = 1.073741824`.

### 4.3 The calibration

On 2026-12-10, with the release binary of `1c5d646` plus the
uncommitted changes of V15 to V18, against KadanoffBaym `9ba596d`: the
maximum resident set size of `/usr/bin/time -v`, one thread unless
stated, on the shared machine of 32 GB (load average 9 to 11 from other
processes, transparent huge pages `always`). The estimate is the line
`memory.estimated_peak` of `summary.txt`.

*The release profiles of the momentum-space examples, `4 x 4` k points at
`100/100`*:

| input | measured peak | estimate | measured / estimated |
|---|---|---|---|
| `lattice-gw.toml` | 165.1 MB | 163.4 MB | 1.010 |
| `lattice-tpp.toml` | 100.5 MB | 100.1 MB | 1.004 |
| `lattice-tph.toml` | 101.2 MB | 100.1 MB | 1.011 |
| `lattice-2b.toml` | 58.56 MB | 57.86 MB | 1.012 |
| `lattice-toa.toml` | 185.8 MB | 184.5 MB | 1.007 |
| `holstein-migdal.toml` | 100.8 MB | 100.1 MB | 1.008 |
| `hubbard-holstein-2b-migdal.toml` | 133.0 MB | 131.7 MB | 1.010 |
| `hubbard-holstein-cross.toml` | 228.0 MB | 226.6 MB | 1.006 |
| `lattice-flex.toml` | 334.3 MB | 332.2 MB | 1.006 |
| `lattice-optical.toml` (the conserving response) | 58.83 MB | 57.86 MB | 1.017 |
| `lattice-oneshot.toml` (the one-shot mode) | 58.69 MB | 57.86 MB | 1.014 |
| `lattice-gw.toml`, four threads | 166.9 MB | 163.6 MB | 1.020 |

*The cluster and Kanamori examples on their base grids (the dimer at
`40/48`, the two-orbital atom at `10/48`) and on their release grids*:

| input | measured peak | estimate | measured / estimated |
|---|---|---|---|
| `cluster-hf.toml` | 8.01 MB | 7.56 MB | 1.060 |
| `cluster-2b.toml` | 10.13 MB | 9.49 MB | 1.068 |
| `cluster-gw.toml` | 12.98 MB | 12.51 MB | 1.037 |
| `cluster-tpp.toml` | 12.69 MB | 12.51 MB | 1.014 |
| `cluster-tph.toml` | 12.96 MB | 12.51 MB | 1.035 |
| `cluster-toa.toml` | 19.73 MB | 19.17 MB | 1.029 |
| `cluster-flex.toml` | 26.92 MB | 26.30 MB | 1.024 |
| `kanamori-hf.toml` | 5.60 MB | 5.18 MB | 1.081 |
| `kanamori-2b.toml` | 5.72 MB | 5.18 MB | 1.104 |
| `kanamori-tpp.toml` | 8.43 MB | 7.49 MB | 1.125 |
| `kanamori-tph-full.toml` | 28.66 MB | 21.56 MB | 1.329 |
| `kanamori-toa.toml` | 19.57 MB | 18.82 MB | 1.039 |
| `kanamori-tpp.toml`, release (`nt = 100`, `ntau = 200`) | 123.2 MB | 118.3 MB | 1.042 |
| `kanamori-tph-full.toml`, release (`nt = 50`, `ntau = 100`) | 191.2 MB | 176.0 MB | 1.087 |
| `kanamori-toa.toml`, release (`nt = 50`, `ntau = 100`) | 162.4 MB | 160.6 MB | 1.011 |
| `cluster-flex.toml`, release (`nt = ntau = 200`) | 466.5 MB | 463.8 MB | 1.006 |

*The inputs of `configs/scale/`: ten at `40/64`, the two four-site
Kanamori chains at `20/24`*:

| input | measured peak | estimate | measured / estimated |
|---|---|---|---|
| `p7-dimer-tpp.toml` (`m` = 6) | 22.61 MB | 21.25 MB | 1.064 |
| `p7-dimer-tph.toml` (`m` = 12) | 66.20 MB | 60.67 MB | 1.091 |
| `p7-chain4-tpp.toml` (`m` = 16) | 121.5 MB | 112.4 MB | 1.081 |
| `p7-chain4-tph.toml` (`m` = 32) | 431.1 MB | 392.7 MB | 1.098 |
| `p8-atom-gw.toml` (`d` = 4) | 14.50 MB | 13.95 MB | 1.040 |
| `p8-atom-tpp.toml` (`m` = 6) | 22.52 MB | 21.25 MB | 1.060 |
| `p8-atom-tph.toml` (`m` = 12) | 66.02 MB | 60.67 MB | 1.088 |
| `p8-dimer-gw.toml` (`d` = 8) | 44.81 MB | 42.29 MB | 1.060 |
| `p8-dimer-tpp.toml` (`m` = 12) | 76.83 MB | 71.49 MB | 1.075 |
| `p8-dimer-tph.toml` (`m` = 24) | 250.7 MB | 229.2 MB | 1.094 |
| `p8-chain4-tpp.toml` (`m` = 24) | 75.37 MB | 66.92 MB | 1.126 |
| `p8-chain4-tph.toml` (`m` = 48) | 245.8 MB | 213.2 MB | 1.153 |

*The measurement script*: `scripts/lattice-bench 6 400 400 4 gw 4`, GW
on `6 x 6` k points at `400/400` with four threads under a
virtual-memory limit of `7 GB`: measured `5.602 GB`, estimate
`5.582 GB`, ratio `1.004`, 8 min 25 s.

Reading: in the 41 cases the estimate never exceeds the measured peak,
and measured / estimated lies between 1.004 (`lattice-tpp`) and 1.329
(`kanamori-tph-full` on its base grid). The twelve momentum-space cases
lie between 1.004 and 1.020; the
eighteen cases at or above `100 MB` between 1.004 and 1.153;
above `1.10`: five cases, all pair-basis ladders, the remainder being the
seed of section 4.7.

GW on `8 x 8` k points at `400/400`, the largest configuration measured
for the README, was not run: the estimate of the current code is
`9.92 GB` against `11.4 GB` available on the shared machine. The
`5.84 GB` of the README dates from 2026-12-02 (P9), when the GW
workspace kept seven bosonic sets, thirteen contours per k point; commit
`0427947` (2026-12-09) added the `2n x 2n` sets and the spin sets, thirty
contours per k point now, `155 MB` per k point at `400/400` where the
measured peak was `91 MB`.

### 4.4 Contracts and messages

- The block follows the configuration lines and the lines of the
  observables, before the lines `run.*` of the report and, in
  `summary.txt`, before `feynman.version`; `summary.txt` is the summary
  of the dry run and the version (V3b unchanged).
- `--memory-budget 4` and `--memory-budget=4` are the same. A value that
  is not a finite float above zero is a configuration error naming the
  option, exit code 1: ``--memory-budget: expected a float > 0, found
  `abc` `` (also for `0`, `-1`, `inf`, `nan`, `1e400`); a missing value
  and a second occurrence are usage errors, exit code 2.
- The warning, once, before the run: `warning: the run is estimated to
  keep <peak> GB at its peak, above the memory budget of <budget> GB`;
  the dry run and the run exit with 0.
- The library: `run::memory::{estimate, budget, MemoryEstimate}` and
  `run::execute_with_budget(config, log, diagnostics, budget)`; `execute`
  and `execute_with` write the three lines without `memory.budget`.

### 4.5 Deviations from the plan

1. The counts of the plan, corrected by the constructors: the lattice
   `flex` is 4 bosons `2n`, 28 bosons `n` and 6 sets (the plan: 19 groups
   and 6 sets, GreenSets counted as objects) and `toa` 18 bosons `n` and
   5 sets (the plan: 10 and 5); the second Born of the phonon tables
   keeps 2 bosons `n` and its own set beside the 8 scalar bosons of
   Migdal (the plan: 2 scalar bosons and 2 blocks of scratch); the cross
   diagram keeps two sets beside its 14 bosons; the cluster ladders run
   on the `d x d` blocks without a bond and in the pair basis with one;
   the Kanamori `toa` and `flex` mix two bases.
2. The workspaces: the plan's `(k^2 + k + 9 + 3 (ntau + 1)) d^2` for the
   Dyson workspace with the `BlockSolver` internals unseen is
   `(3 k^2 + 5 k + 19 + 8 (ntau + 1) + 3 (nt + 1)) s^2` by the fields,
   and the `Vie2Workspace` is counted as well.
3. The probe stage: the approximation is built anew on the grid of the
   probe and its objects are counted there (the plan: the `G` of the
   main solve and one solve).
4. The constant of the process, `4.5 MB`, is not in the plan. Without it
   the ratio reaches `2.65` on the smallest example (`8.0 MB` measured
   against `3.1 MB` counted) and `8.4` on the Kanamori atom.
5. The whole-output comparisons of `tests/cli.rs` (22) are not extended
    with the memory block: they read the stdout without it
    (`config_summary`), because its numbers depend on the geometry of
    each of the twenty tables; the block has the three cases of its own
    with hand counts. Two comparisons of two runs keep their
    byte-for-byte form at a fixed budget (`summary_file_is_the_first_file`,
    `option_value_may_follow_an_equals_sign`): without the option the
    budget is the memory available on the machine, which differs between
    two processes (the second failed once in a run of the quick suite
    before it took the option in both spellings).
6. A value of the option that is not a positive float is a configuration
   error (exit code 1), as `--threads abc` is, which the plan did not
   say.
7. The section "Scale limits" of the README is rewritten: its table of
   lower bounds counted five and six contours per k point, its measured
   rows predate the change of the GW workspace, and its figure of
   `29 GB` for the first target of the plan counted five contours per k
   point.
8. The `8 x 8` case was not measured (memory); `6 x 6` was.

### 4.6 Gates of V18 and the state of the tree

On `1c5d646` plus the uncommitted changes of V15 to V18, against
KadanoffBaym `9ba596d` (clean tree), on 2026-12-10, at the repository
root: `cargo fmt --check` pass; `cargo clippy --all-targets -- -D
warnings` pass; `cargo doc --no-deps` without warnings; quick profile
857 passed, 0 failed, 31 ignored (00:50 to 00:58); release profile 857
passed, 0 failed, 31 ignored (00:58 to 01:09: the build and about nine
minutes of tests), over 38 result lines. 857 = 849 + 8: the five unit
cases `l1` to `l5` of `run::memory` and the three cases `memory_*` of
`tests/cli.rs`. No golden was written or touched, and no file under
`docs/acceptance/approximation-error/` changed. In `scripts/`:
`cargo check --workspace` pass without warnings, `cargo fmt --check`
clean. Three runs of the quick suite preceded the final ones: the first
failed `observables::s1_1` (its expectation without the memory lines),
the second was stopped when the module doc of `src/run/memory.rs`
changed, the third failed `cli::option_value_may_follow_an_equals_sign`
once (two runs compared without a fixed budget); both tests were
corrected and the runs above are the gates. The stage touched fifteen
files besides the new module: `src/sigma/kpoint_pairs.rs`,
`src/sigma/mod.rs`, `src/run/mod.rs`, `src/run/output.rs`,
`src/run/execute.rs`, `src/run/cluster.rs`, `src/run/lattice.rs`,
`src/run/holstein.rs`, `src/app/feynman.rs`,
`scripts/lattice-bench/src/main.rs`, `tests/cli.rs`,
`tests/observables.rs`, `README.md`, `PLAN.md` and this file; nothing
committed.

### 4.7 Observations outside the stage

- *The allocation fills a contour.* `vec![v; n]` of the library with the
  element `v` a parameter writes every element: a probe of `256 MB` is
  resident the moment it is allocated. So every contour is resident from
  the first evaluation on, and whatever a later stage allocates comes on
  top of all of them.
- *The seed of the Matsubara stage.* The remainder of the pair-basis
  ladders over the estimate is their frequency-domain seed, about
  `38 (ntau + 1) s^2` complex at the fixed-point method (the values of
  the kernel at the eleven oversampled copies and their LU factors, the
  values of the source and its components): within ten percent of the
  remainders measured, `1` MB at `m = 6`, `5.5` MB at `m = 12`, `9` MB
  at `m = 16`, `21` MB at `m = 24`, `38` MB at `m = 32` (`ntau = 64`).
  It stays uncounted: counted, it overshoots three cases below `15 MB`
  by up to `0.25 MB`, the noise of the resident size between two runs of
  the same size.
- Migdal and the on-site ladders cost the same memory for one orbital:
  `18` contours per k point (`8` scalars and `4 n^2` against `10 n^2` and
  `2 n^2`, with the `6 n^2` of the driver).
- The probe stage keeps one set more than the main solve when the last
  probe step with its window is the last step of the run; at the probe
  steps 8 and 12 with the window 8 of `lattice-optical.toml` (`nt = 100`)
  nothing is added: `58.8 MB` against `58.7 MB` for the one-shot mode.
- The two FLEX rings of the table of the README keep their rows without
  a measurement: their inputs are not in `configs/`.

## 5. The conserving optical response of the phonon tables (V19)

The first fill of the A tier and the end of N1: V15 closed the silent
no-op by refusing `response = "conserving"` on the phonon tables; V19
delivers the response. Under the design principle 4 of the v5 plan the
theory came first (`docs/theory/optical.md`, section 12.5, and the step
of the probe grid in 12.2), then one round of Oracle on blocking
problems alone, then the implementation as revised.

### 5.1 The stage

| Item | Change | Files | Cases |
|---|---|---|---|
| (a) | The theory: the vector potential enters the electrons alone (the Peierls phase of the hoppings; the field of the displacement is diagonal and carries neither a momentum operator nor a curvature), the Migdal part and the cross diagram are Phi-derivable, so the finite difference of a probe is their response; no analytic kernel and no Drude row on a phonon table. Revised after the Oracle round (R13 to R15, section 8 of the plan) | `docs/theory/optical.md` (12.5, 12.2, the status paragraph) | the cases below |
| (b) | `probe::holstein`, the image of `probe::lattice`: the approximation of a probe solve is the approximation of the run built anew on the grid of the probe (`run::holstein::Part::new`, opened to the module with `Part`); the probed solver answers through `G` alone | `src/run/probe.rs`, `src/run/holstein.rs` | `the_unperturbed_probe_is_the_main_solve_of_a_phonon_table` (bit for bit, on the grid of the run and on a shorter grid, for `migdal`, `2b+migdal` and `2b+migdal+cross`), `the_kernels_of_a_phonon_table` (every source solved, on the free electronic lattice of `[holstein]` too) |
| (c) | The run: the probe after `write_all`, with the self-energy, the approximation and the series released, as on `[lattice]`; the analytic shortcut of the stationary free reference gets a phonon guard (`certified = false`) | `src/run/holstein.rs` | `cli::conserving_response_takes_the_phonon_tables` |
| (d) | The step of the probe grid is the step of the run exactly (R13): `probe_steps` takes the next number of steps that carries the step when `t_end` cannot; the steps beyond `t_end` are allocated and not propagated | `src/run/probe.rs` | `the_probe_grid_keeps_the_step` (`3.0 / 200` on `137` steps takes `138`) |
| (e) | The configuration: the refusal of V15 (a) is gone; the rules of the level are those of the electronic tables | `src/config/typed.rs` | `config::typed::tests::conserving_response_takes_the_phonon_tables` |
| (f) | The memory estimate: the probe stage of a phonon table is counted and never takes the analytic kernel; the cross branch counts the phonon solver workspaces that its Migdal part keeps (R15) | `src/run/memory.rs` | `run::memory` `l6_phonon_tables_count_the_probe_stage` |
| (g) | The acceptance: S19-1 to S19-4 and the golden standard `v5-optical-conserving-holstein` | `tests/optical.rs`, `tests/golden/v5-optical-conserving-holstein.txt` | four cases and the ignored writer |
| (h) | S19-5: the raw kernel at `g = 0` on the free reference cell as a phonon table is the probe kernel of the electronic tables | `src/run/probe.rs` | `s19_5_the_raw_kernels_of_a_phonon_table_at_g0` |

### 5.2 The Oracle round and the revisions

One round, blocking problems alone, on the theory before any code
(2026-12-10; the fifth round of section 8 of the plan). Five items
without a blocking problem: the functional and its two derivatives,
the displacement as a Hartree term, the entry of the vector potential,
the guards and the configuration. Three blocking items, each confirmed
against the code before it was adopted:

| No. | Finding | Revision |
|---|---|---|
| R13 | The step of the probe grid could differ from the step of the run by one unit in the last place: the library takes the step as `tmax / n`, and for some grids no floating point `tmax` gives the step of the run exactly (449 of 5392 probe grids scanned); a drive with its onset on a grid point would move by one row in the probe alone | `probe_steps` takes the next number of steps that carries the step (at most three more in the scan), allocated and not propagated; the approximation is built for that number and the estimate counts the grid allocated. The Oracle's alternative, keeping the full contour, was not taken: the probe stage would then peak at one copy of `G` above the main solve |
| R14 | S19-2 as planned cannot hold: the conserving file and the bubble file differ at `g = 0` already (the `1.7e-4` of S14-11); with a baseline that dominates, the ratio of the remainders at `g` and at `g / 2` tends to 1 and the exponent reads 0 | the difference at `g = 0` is removed row by row before the remainders are compared |
| R15 | The estimate of V18 missed, in the `2b+migdal+cross` branch, the phonon solver workspaces that its Migdal part keeps | one group per chunk of q points (`n_chunks(threads, nk)`, as V18 counts for `migdal` and `2b+migdal`); the probe stage of a phonon table is counted |

### 5.3 The measured values

| Case | What it holds | Measured | Frozen at |
|---|---|---|---|
| S19-1 | `[hubbard-holstein]` at `g = 0` under `2b+migdal` and `[lattice]` under `2b` on the reference cell with `U = 1`: the same conserving file | `0`, bit for bit (`4458` bytes each, 26 probe solves) | the equality of the bytes |
| S19-1b | `[holstein]` at `g = 0` on the reference cell: the conserving file against its bubble file, and against the conserving file of the `lattice` table | `1.716e-4` (the value of S14-11) and `0` | the bound of S14-11 on `h`; `1e-14` |
| S19-2 | the correction second order in `g`: the difference of the conserving file against the bubble file, that at `g = 0` removed row by row, in the square norm of the response columns, at `g = 0.1` and at `g / 2`; on the half-filled ring of eight cells | the baseline `1.757e-4`; the remainders `1.232e-5` and `2.852e-6`; the ratio `4.32`, the exponent `2.11` (`2.7` at `g = 0.2`); the files of the density, the phonons, the energy and the current equal those of the bubble run, byte for byte | the exponent within `0.5` of `2` |
| S19-3 | `2b+migdal` and `2b+migdal+cross` write the file on the reference cell (`T = 25`, the window `8`) | `18` probe solves, `64` rows, finite; the largest absolute response `3.3e-1` and `3.4e-1` | the counts and the finiteness |
| S19-4 | one thread and two threads on the phonon ring with `g = 0.3` | `0`, byte for byte; the golden standard reproduced | `1e-12`, the bound of S14-13 |
| S19-5 | the raw kernel at `g = 0` on the free reference cell as a phonon table: half a step early, first order in the step | the raw kernel misses the bubble kernel by `0.490` of its change per step on `h = 0.05` and by `0.495` on `h / 2`; the raw error `2.524e-2` and `1.256e-2` | the ratio within `[0.45, 0.55]`, the raw error shrinking by `1.8` to `2.2` |

The numbers are in the doc comments of the cases and, for the theory,
in the checks of section 12.5 of `docs/theory/optical.md`.

### 5.4 The calibration of the estimate

The four phonon examples on their release profiles (`4 x 4` k points
for the three of the square lattice, the ring of four cells for the
fourth) with the conserving response at the probe step `90` and the
window `8`, so that the probe grid ends near the end of the run and the
probe stage is the peak: `2 (window + 1) = 18` probe solves. One thread,
`/usr/bin/time -v`, on 2026-12-10 (load average 14 from other
processes); the inputs are the examples with
`[observables.optical_conductivity]` appended, under
`/tmp/opencode/v19/cal`. The estimate is the line
`memory.estimated_peak` of `summary.txt`.

| input | time | measured peak | estimate | measured / estimated |
|---|---|---|---|---|
| `holstein-migdal.toml` | 2 min 22 s | 114.8 MB | 108.0 MB | 1.062 |
| `hubbard-holstein-2b-migdal.toml` | 2 min 04 s | 144.8 MB | 138.8 MB | 1.044 |
| `hubbard-holstein-cross.toml` | 2 min 36 s | 234.8 MB | 230.9 MB | 1.017 |
| `holstein-observables.toml` (with its phonon observables) | 17.8 s | 31.3 MB | 30.4 MB | 1.029 |

The first three inputs at the bubble level: 3.4 s, 6.0 s and 9.8 s,
with `106.8`, `138.0` and `231.2 MB` (estimates `100.3`, `131.9` and
`226.9 MB`). Reading: the estimate never exceeds the measured peak and
the four ratios lie within the band of the 41 cases of V18 (1.004 to
1.329). The conserving response costs time, about two minutes for 18
probe solves on the square lattice of 16 k points, and the memory of one
more set of `G`. `holstein-migdal.toml` is the free electronic lattice
(`u = 0`) that V15 would have refused and whose probe stage the estimate
of V18 did not count: 18 probe solves, `run.optical_probe_solves = 18`.

### 5.5 Contracts and messages

`docs/acceptance/v5-contracts.md` (new), section 1. The summary prints
`observables.optical_conductivity.response = conserving` and
`observables.optical_conductivity.eps = <eps>`; the report adds
`run.optical_probe_solves = <n>` and ends its list of files with
`optical_conductivity.txt`; the memory block counts the probe stage.

### 5.6 Deviations from the plan

1. S19-2 runs on the half-filled ring of eight cells, not on the
   reference cell that R14 names: there the static shift `- g^2 n /
   Omega` carries the levels of the cell through `mu`, the filling
   changes by order one and the exponent reads `-0.1`.
2. S19-3 and S19-4 are cases of their own, and S19-5 a unit test of
   `src/run/probe.rs`, as the plan lists them.
3. `cargo fmt` was run on three files of the stage before the gates
   (`src/run/holstein.rs`, `src/run/probe.rs`, `tests/optical.rs`).
4. Three batteries of the gates. The first was stopped when clippy
   failed on three needless borrows in S19-1b (`tests/optical.rs`);
   corrected. The second passed fmt, clippy and doc, and its quick
   profile counted `864`, seven above V18 where the stage adds nine
   cases: S19-3 and S19-4 had been written without the attribute
   `#[test]`, so no run had executed them. The attribute was added and
   both cases were measured in the quick profile before the third
   battery, which is the gate; the other test files were scanned for
   the same slip (none).
5. The unit test and the CLI case of V15 (a) became
   `conserving_response_takes_the_phonon_tables`; the behavior table of
   section 1.2 keeps its row as measured for V15.
6. `docs/acceptance/v5-contracts.md` opens with the contracts of V19
   alone; those of V15 and V18 stay in sections 1.3 and 4.4 of this
   document until V26 gathers them.

### 5.7 Gates of V19 and the state of the tree

On `1c5d646` plus the uncommitted changes of V15 to V19, against
KadanoffBaym `9ba596d` (clean tree), on 2026-12-10, at the repository
root: `cargo fmt --check` pass; `cargo clippy --all-targets -- -D
warnings` pass; `cargo doc --no-deps` without warnings; quick profile
866 passed, 0 failed, 32 ignored (02:38 to 02:53); release profile 866
passed, 0 failed, 32 ignored (02:53 to 03:13: the build and about
fifteen minutes of tests on a machine under a load average of 20 to
30), over 38 result lines. 866 = 857 + 9: the three phonon cases of
`run::probe` (`the_unperturbed_probe_is_the_main_solve_of_a_phonon_table`,
`the_kernels_of_a_phonon_table`, `s19_5_...`), `run::memory` `l6` and
the five cases S19-1, S19-1b and S19-2 to S19-4 of `tests/optical.rs`;
one ignored more, the writer of the golden standard. The unit test and
the CLI case of V15 (a) were replaced, not added. No golden was written
or touched by the suites, and no file under
`docs/acceptance/approximation-error/` changed; the golden standard of
the stage, `tests/golden/v5-optical-conserving-holstein.txt`, is a new
file. In `scripts/`: `cargo check --workspace` pass without warnings,
`cargo fmt --check` clean. The stage touched ten files besides the two
new ones (`docs/acceptance/v5-contracts.md` and the golden standard):
`docs/theory/optical.md`, `src/run/holstein.rs`, `src/run/probe.rs`,
`src/run/memory.rs`, `src/config/typed.rs`, `tests/optical.rs`,
`tests/cli.rs`, `README.md`, `PLAN.md` and this file; nothing committed.

### 5.8 Observations outside the stage

- *A duplicated passage in the theory document.* In section 12.1 of
  `docs/theory/optical.md` the paragraph on the zero-delay sample
  appears twice, the second time re-wrapped (lines 720 to 725 and 726 to
  731, on the tree of V19); in `1c5d646` already. The stage edited
  the file and left the passage alone.
- *The optical observable keeps temporaries.* The three square-lattice
  examples measure `6` to `7 MB` above their estimate with the optical
  conductivity at the bubble level (`1.008` for `holstein-migdal`
  without it in V18), and the probe stage adds some more; neither is
  counted.

## Decisions for the owner

None open after V19. Two optional items. (1) When the machine has
about `11 GB` free: the measurement of GW on `8 x 8` k points at
`400/400` (the estimate is `9.92 GB`), to replace the dated figure of
the README. (2) The duplicated paragraph of `docs/theory/optical.md`,
section 12.1 (section 5.8): delete it or keep it.
