# v4 interface contracts

*Stage*: V6-V13 of `.omo/plans/feynman-v4-capabilities.md` (the v4 plan;
its blocking review by Oracle and Momus closed on 2026-12-07, the owner
accepted it the same day). *Baseline*: Feynman `e1daf09`, KadanoffBaym
`9ba596d`. *Scope*: the interfaces the v4 stages add or change — the
column sets of the observables, their configuration keys and the
definitions behind them. This document amends
`docs/acceptance/v2-contracts.md` section by section; the rules of its
section 1 (the default behaviour, the post-processing, the file order,
the finite values, the threads) apply unchanged. The stages V1-V5
changed no interface. The measured values and the gates of every stage
are in `docs/acceptance/v4-index.md`.

## 1. Probe steps (V6a, gap G21)

`t` of `ldos`, `dos` and `quasiparticle` is one value or an array, as
for the other spectroscopic observables; the ranges
`window <= t <= nt - window` are checked for every element.

| file | columns | content |
|---|---|---|
| `ldos.txt` | `t omega site orb A` (cluster), `t omega orb A` (lattice-type) | the local spectral function, one block per probe step in the order of `t` |
| `dos.txt` | `t omega A` | the trace of the spectral function, one block per probe step |
| `quasiparticle.txt` | `t k orb spin Z ReSigma ImSigma` (lattice-type), `t site spin eps height Z ReSigma ImSigma` (cluster) | unchanged except the `orb` column (section 2) and the `spin` column of the cluster rows (section 8.5) |

The golden standards `v2-dos-ring` and `v2-ldos-ring` were regenerated.

## 2. The orbital column (V6b, gap G22)

The momentum-resolved spectra carry every site-orbital of the cell; the
single-orbital condition of `tr_arpes`, `self_energy`, `tr_pes` and of
the quasiparticle rows of a lattice-type model is gone.

| file | columns |
|---|---|
| `tr_arpes.txt` | `t k orb omega A` |
| `self_energy.txt` | `t k orb spin omega ReSigma ImSigma` (the `spin` column: section 8.5) |
| `tr_pes.txt` | `t k orb omega I` |
| `quasiparticle.txt` (lattice-type) | `t k orb spin Z ReSigma ImSigma` |

* `orb` is the index of the site-orbital in the cell (`site * orbitals
  + orbital` for a multi-orbital cell); the rows are ordered by `t`, then
  `k`, then `orb`, then the remaining columns.
* `orbs = [...]` in the sub-table selects the site-orbitals (every one
  when absent); an index beyond the cell is a configuration error:
  `observables.<name>.orbs.{i} (line N): site-orbital X out of range:
  the model has M site-orbital(s)`.
* The value of a row of a single-orbital lattice is unchanged. On a
  lattice with several site-orbitals the spectra of the `orb` rows sum to
  the trace of the full matrix spectrum of the spin sum, frequency by
  frequency (case W3-4, exact).
* The golden standards `v2-tr-arpes-ring` and `v2-quasiparticle-ring`
  were regenerated.

## 3. The window shape (V6c, gap G23)

`window_shape` of a sub-table selects the window of every Wigner
transform of the observable: `"hann"` (the default), `"blackman"` or
`"rect"` (`observables::WindowShape`). `tr_pes` is excluded: its window
is the probe envelope. The summary prints
`observables.<name>.window_shape` only when it is not `hann`.

## 4. The Pade spectrum (V6d, gap G23)

The observable `matsubara_spectrum` writes `matsubara_spectrum.txt`, the
equilibrium spectral function of the Matsubara component of every model.

### 4.1 The keys

`[observables.matsubara_spectrum]` takes `omega_max` (a float `> 0`,
required), `n_omega` (an integer `>= 2`, `400` by default) and `k`
(the k points of a lattice-type model, every one when absent). The
probe steps, the window and the padded length are unknown keys here.
The summary prints `observables.matsubara_spectrum.omega_max`,
`.n_omega` and `.k` (the latter when given).

### 4.2 The columns

| model | columns |
|---|---|
| cluster, Kanamori | `site orb spin omega A` |
| lattice, Holstein, Hubbard-Holstein | `k orb omega A` |

A cluster writes the two spins `a = 2 m + spin` of every site-orbital of
the dense block apart (section 8); a lattice-type model writes the spin
sum of a k point. The rows are ordered by site (or k point), then the
site-orbital, then the spin, then the frequency.

### 4.3 The definition

1. The frequencies `- omega_max ..= omega_max` in `n_omega` points; the
   spacing is `2 omega_max / (n_omega - 1)`.
2. `G^M (i omega_n)` on the lowest `min (ntau, 64)` positive Matsubara
   frequencies: the Fourier transform
   `kadanoffbaym::fourier::matsubara_ft` of the Matsubara component with
   the cubic boundary correction (the linear one when `ntau <= 6`, none
   when `ntau <= 2`).
3. The continued fraction of Vidberg and Serene through these values
   (`src/observables/pade.rs`), grown by one level while its values at
   the output points change by more than `1e-9` relative: a finite sum
   of levels is complete at its own length and stops there.
4. `A (omega) = - Im G (omega + i eta) / pi` with the broadening
   `eta = 4` output spacings (a Lorentzian peak is resolved by the
   trapezoid of the grid to `1e-9`).

### 4.4 The measured accuracy

* The transform of the grid: a free level of `0.7` at `beta = 5` gives
  the relative error `1.2e-7 .. 3.2e-6` on `ntau = 64`, `8.0e-9 ..
  4.5e-8` on `128` and `5.2e-10 .. 1.7e-9` on `256` (the lowest and the
  last frequency taken); the error grows as `(| eps | dtau)^4` with the
  distance of the level from the chemical potential (`4.6e-7 .. 2.8e-6`
  for the levels `+- 2` of the Hartree-Fock ring on `ntau = 128`), and
  the solved `G^M (tau)` itself is exact to `1.4e-12`.
* The weight `int A d omega` per spin and site-orbital (the trapezoid
  and the analytic Lorentzian tails): `1 - 9.3e-9` for a free level
  (`ntau = 128`); the free dimer `1 - 6.4e-7` (`ntau = 128`), the
  Hartree-Fock ring `2 - 2.2e-7` and the free Holstein ring with the
  levels `- 3` and `1` `2 - 1.2e-7` (`ntau = 256`). The peaks sit within
  one output spacing; the peaks of the Hartree-Fock ring agree with the
  time-resolved spectrum of the stationary state within `0.021`.
* A continuum is not resolved: two levels and a small Gaussian bump give
  an error above the height of the peaks with the full fraction, with
  exact Matsubara values as well (the unit test
  `a_small_continuum_is_not_resolved`). The observable is therefore for
  equilibrium states of discrete spectra (atoms, the bands of a finite
  lattice at Hartree-Fock) and for large `ntau`; a correlated continuum
  needs values of `G^M` far more accurate than the transform of the grid
  gives.

## 5. The two-particle quantities (V6e)

The Wigner spectra of the auxiliary two-time blocks the approximations
keep after the solve. The observable is `two_particle`, the file
`two_particle.txt` (written after the files of `G`), on every model.

### 5.1 The keys

`[observables.two_particle]` takes the Wigner keys of section 2 of
`v2-contracts.md` (`t` one value or an array, `window`, `nfft`,
`omega_max` when a cutoff is wanted, `window_shape`, section 4) and the
selection:

* `quantity`: `chi` or `screened`, a name or an array; `chi` alone when
  the key is absent.
* `channel`: `gw`, `pp`, `ph`, `charge` or `spin`, a name or an array.
  Required for an electronic table (a cluster, a Kanamori vertex, a
  lattice). On the phonon tables the key selects the polarization of the
  phonons when absent (`[holstein]`, and every name of `[hubbard-holstein]`)
  and the two-particle blocks of the electronic part when given (the names
  of GW and the ladders of `[hubbard-holstein]` alone;
  `v5-contracts.md`, section 8).
* `q`: an array of q points, a lattice-type model alone (every q point
  when absent).
* `elements`: an array of `{ i = .., j = .. }`, the elements of a block
  in the order of the key (every diagonal element of a block, in the
  order of the basis, when the key is absent).

### 5.2 The columns

| model | columns |
|---|---|
| a cluster, a Kanamori vertex | `# t quantity channel i j omega re im` |
| a lattice-type model, the electronic blocks | `# t quantity channel q spin i j omega re im` |
| a lattice-type model, the phonon polarization | `# t quantity q omega re im` |

* `quantity`: the code of `AuxQuantity`, `chi` `0`, `screened` `1`.
* `channel`: the code of `AuxChannel`, `gw` `0`, `pp` `1`, `ph` `2`,
  `charge` `3`, `spin` `4`.
* `q`: the index of the q point; `spin`: the spin block, `-1` when the
  block does not depend on the spin.
* `i`, `j`: the indices of the element in the basis of the block
  (5.3).
* `re`, `im`: the Wigner transform of the retarded component of the
  block at `(t, omega)`, the transform of `self_energy` (the window, the
  padded length, the frequency axis `pi k / (nfft h)`).

The row order is: the probe steps, then the blocks in the order the
approximation lists them (`chi` and `screened` of a block following each
other), then the elements, then the frequencies.

### 5.3 The blocks of every approximation

| approximation | model | `quantity` | `channel` | the block |
|---|---|---|---|---|
| `gw` | cluster, Kanamori | `chi`, `screened` | `gw` | one `n x n` block on the spin-orbitals `a = 2 i + sigma`, no spin index |
| `tpp`, `tph` | cluster, Kanamori | `chi`, `screened` | `pp`, `ph` | the same block; with a bond `v` one block on the pair basis of `src/sigma/pairs.rs` |
| `flex`, `toa` | cluster, Kanamori | `chi`, `screened` | `gw` (`flex`), `pp`, `ph` | the blocks of the GW part and of the two ladders |
| `gw` | lattice | `chi` | `charge`, `spin` | one block per `(q, spin)` on the site-orbitals of the cell: `chi^{sigma sigma}` (`charge`) and `chi^{sigma -sigma}` (`spin`), the four spin blocks of the explicit-spin susceptibility (section 8) |
| `gw` | lattice | `screened` | `gw` | one block per `(q, spin)`: the screened interaction `W^{sigma sigma} = [cal{V} chi cal{V}]^{sigma sigma}` |
| `tpp`, `tph` | lattice | `chi`, `screened` | `pp`, `ph` | one block per `(q, spin)` on the site-orbitals of the cell; with bonds `v` one block per q point on the pair types of `kpoint_pairs.rs` |
| `flex`, `toa` | lattice | `chi`, `screened` | `charge`, `spin`, `gw` (`flex`), `pp`, `ph` | the blocks of the GW part and of the two ladders |
| `migdal`, `2b+migdal`, `2b+migdal+cross` | Holstein, Hubbard-Holstein | `chi` | none | one scalar per q point: the polarization `Pi_q` as stored, scaled by the coupling `g_q (t) g_q (t')` |
| `gw+migdal`, `tpp+migdal`, `tph+migdal` (with `+cross`) | Hubbard-Holstein, a selection with a channel | as `gw`, `tpp`, `tph` of the lattice | as `gw`, `tpp`, `tph` of the lattice | the blocks of the electronic part, those of the three rows of the lattice above (`v5-contracts.md`, section 8) |

* `chi` is the solution of the ladder or GW equation as the approximation
  keeps it (the VIE2 solution of `solve_vie2_mat`); for TOA it is the
  truncated ladder `T = Q - Q V Q`.
* `screened` is the dynamic screened interaction the approximation keeps,
  `V chi V` on a cluster (the spin-flip vertex of the on-site `U`: the
  element `(a, a)` is `u^2 chi_{a' a'}` with `a'` the opposite
  spin-orbital), the synthesized `W` of a lattice; the instantaneous bare
  vertex is not part of it.
* The Hartree-Fock and the second Born approximations keep no block: the
  observable is a configuration error for them.
* A lattice keeps `gw` for `screened` alone: `chi` has the channels
  `charge` and `spin`.

The basis of the indices of a block of a pair basis is the order of the
pairs of `PairBasis` (a cluster: the pairs `(a, b)` of spin-orbitals, the
on-site pairs then the bond pairs) and of `Types` (a lattice: the pair
types `(a, s; b, t; r)`, the on-site types then the bond types); the
labels are those of `AuxBasis::Pairs`.

### 5.4 The diagnostics (the exit code 1)

* `observables.list.{n} (line L): not defined for the approximation `2b``
  (`hf`, `2b`, and every approximation of a model that keeps no block).
* `observables.two_particle.channel: missing required key` (an electronic
  table without the key).
* `observables.two_particle.channel.{i} (line L): the `toa` approximation
  of the lattice table keeps no `gw` channel`.
* `observables.two_particle.channel.{i} (line L): `chi` of a lattice has
  the channels `charge` and `spin` alone; `gw` selects the screened
  interaction` (`gw` without `charge` or `spin` while `chi` is selected).
* `observables.two_particle.quantity.{i} (line L): `screened` is not
  defined for the phonon polarization`; `observables.two_particle.channel
  (line L): the phonon polarization has no channel` (`[holstein]`);
  `observables.two_particle.elements (line L): a phonon mode is a scalar,
  its element (0, 0) alone` (the selection without a channel).
* `observables.two_particle.channel.{i} (line L): the `2b+migdal`
  approximation of the hubbard-holstein table keeps no `gw` channel` (a
  channel on a phonon table whose electronic part keeps no block;
  `v5-contracts.md`, section 8).
* `observables.two_particle.q (line L): a cluster has no q points`;
  `observables.two_particle.q.{i} (line L): q point {q} out of range:
  the model has {nk} q point(s)`.
* At run time (the exit code 3): an element outside its block
  (`two_particle: the element (i, j) is outside the d x d block of ...`),
  or a selection that matches no block of the approximation; the
  dimension of a block is known after the solve alone.

### 5.5 The checks (tests/two_particle.rs)

| case | check | measured |
|---|---|---|
| T1 | the file of the GW dimer is the golden `v4-two-particle-gw-dimer` (a fixed grid, byte for byte in both profiles); the summary names the selection | 4096 rows |
| T2 | the zero-order moment of the `chi` spectrum is the equal-time value of the block read through `auxiliaries()`: the frequency sum of the transform is `nfft hstep chi^R (t, t)`; and the rows are the Wigner transform of that block, element for element | `1.6e-15`; `6.7e-15` |
| T3 | `screened` scales with the square of the vertex: at the weak coupling `s u` (every vertex element scaled) the rows divided by `s^2` agree for `s = 0.01` and `0.005` within five per cent of their scale; they equal `u^2 chi` of the opposite spin-orbital (`W = V chi V` element for element); and they equal the first term `V Q V`, `Q` the `chi` of the vanishing coupling, within the same bound | `1.8` per cent (the coupling dependence of `chi` itself); `5.6e-17`; `3.6` and `1.8` per cent |
| T4 | the momentum-space ladder of the ring of two cells: the `(q, spin)` blocks in their order, the `spin` column `0` and `1` | 8 blocks |
| T5 | with a bond `v` the ladder is in the pair basis: `m = 5` diagonal elements per q point, the `spin` column `-1` | 40 element blocks |
| T6 | the channels of `gw` and `flex` in momentum space: `charge`, `spin` and `gw` per `(q, spin)` (section 8), the two spins coinciding in the spin-independent state of the ring; `flex` adds `pp` and `ph` per `(q, spin)` | 12 and 28 blocks |
| T7 | the on-site ladder of the Hubbard atom is the `2 x 2` spin-orbital block: the diagonal elements, an off-diagonal element on request | |
| T8 | the file of a lattice run does not depend on the number of threads (one and two) | byte for byte |
| T9 | the invalid selections are configuration errors with the cause (5.4) | the exit code 1 |

## 6. The base point of the one-shot mode (V7, gap G20)

`[solver] base` selects the base point of `solver.mode = "one-shot"`: the
free propagator (`"free"`, the default) or the self-consistent solution
of an approximation of the model table, named as in the `approximation`
key. The equations and the perturbative orders are in
`docs/theory/oneshot.md`, section 1.1.

### 6.1 The key and the summary

* `base`: a quoted string, `"free"` by default; allowed in the one-shot
  mode alone.
* The summary and `summary.txt` print `solver.base = <name>` on the line
  after `solver.mode`, in every mode (`solver.base = free` without the
  key).
* A named base point is solved with the self-consistent loops before the
  evaluation; the output files are those of the evaluation. The
  statistics of `--diagnostics` (`run.time_*`, `run.iter_*`) count the
  evaluation alone; the events of the solve of the base point reach the
  log.

### 6.2 The names

| model | names |
|---|---|
| cluster, Kanamori | `hf`, `2b`, `gw`, `tpp`, `tph`, `flex`, `toa` |
| lattice | `hf`, `2b`, `gw`, `tpp`, `tph`, `toa`, `flex` |
| Holstein | `migdal` |
| Hubbard-Holstein | `2b+migdal`, `2b+migdal+cross` |

with the combinations the approximation takes, those of the
`approximation` key (`check_electronic` of `src/config/typed.rs`), since
the run layer constructs the approximation of the base point the same
way. `base = "hf"` is refused on the phonon tables: their tables have no
`hf`.

### 6.3 The diagnostics (the exit code 1)

Every diagnostic names `solver.base` and the line of the key:

* `solver.base (line L): the base point is selected in the one-shot mode
  alone (solver.mode = "one-shot")`.
* `solver.base (line L): expected "free" or one of <the names of the
  model table>, found "<name>"` (an unknown name, or a name of another
  table).
* `solver.base (line L): approximation "<name>" takes the on-site U
  alone: the lattice has a non-local V term (hf, gw, 2b, tpp and tph take
  it)`, and the other messages of the `approximation` key when they apply
  to the name of the base point: a bond of a ring of two sites for `tpp`
  and `tph`, a bond `v` of a cluster for `flex` and `toa`, several
  orbitals per site for `flex` and `toa`.
* `solver.base (line L): expected string, found <type>` (a value that is
  not a quoted string).

### 6.4 The checks

| case | check | measured |
|---|---|---|
| `tests/cli.rs::base_is_validated` | the key outside the one-shot mode, an unknown name, `hf` on Holstein, TOA on a lattice with a bond; the summary line of a valid base | the exit code 1; `solver.mode = one-shot` then `solver.base = gw` |
| `tests/cli.rs::one_shot_on_a_named_base` | the GW dimer evaluated once on its own self-consistent solution: the report, `summary.txt`, and the density of `density.txt` against the self-consistent run | `<= 1e-10` |
| `tests/oneshot.rs` B1.1-B1.3 | `Sigma` and `G` of the evaluation on the self-consistent solution of the same approximation against that solution: HF, 2B, GW, TPP, TPH on the ring of four sites as a cluster and in momentum space, HF and GW with a bond in momentum space, Kanamori `khf` and `k2b`, Migdal, `2b+migdal` | `Sigma` bit for bit, `G` `<= 1.7e-15` (the bound `1e-9`) |
| `tests/oneshot.rs` B2 | the one-shot second Born on the Hartree-Fock base point against the self-consistent second Born: the local exponents of the distances under the halving of the couplings (reported alone) | `G` `3.007`, `Sigma` `4.001` |
| `tests/oneshot.rs` S8 | the golden of the free base point is unchanged | byte for byte |
| `src/driver/oneshot.rs::o4_given_free_base_is_the_one_shot_solve` | `solve_one_shot` is `solve_free` followed by `evaluate_one_shot` | |
| `src/config/typed.rs::base_is_validated` | the default, the summary line and the diagnostics of the key | |

## 7. The model and the drives (V8, gaps G14, G15, G18)

### 7.1 The keys

| table | key | meaning |
|---|---|---|
| every model table, `[[<table>.drive]]` | `shape = "table"`, `table = [s0, s1, ...]` | the envelope sampled at the equidistant times of `[t0, t1]`, linearly interpolated, `0` before `t0` and the last sample after `t1`; at least two finite values |
| `[lattice.field]`, `[[cluster.field]]` | `axis = [x, y, ...]` | the Cartesian direction of the field, normalized by the model; the first axis by default |
| the same | `table = [{ t = .., e = .. }, ...]` | samples of `E(t)` at strictly increasing times, linearly interpolated, zero outside; `e0`, `omega`, `t0` and `width` are then not needed |
| `[[holstein.drive]]`, `[[hubbard-holstein.drive]]` | `target = "omega"`, `target = "omega.i"` | the frequency of every q point, of the q point `i` alone |
| `[kanamori]` | `up_pair = [{ a, b, up }]`, `j_pair = [{ a, b, j }]` | the `U'` and the `J` of the pair `a < b` of two site-orbitals of one site, each pair once; constant in time |

### 7.2 The semantics

- The time-table drive is the envelope of `model/drive.rs` like the
  ramps: the samples stand for `s (t)`, the coupling is `v0 + (v1 - v0)
  s (t)`, and the checks of the times of the ramps apply (`0 <= t0 < t1
  <= tmax`).
- The Peierls phase uses the full dot product `A (t) r . axis` for a
  hopping with the key vector `r`; `A (t)` is the Gregory integral of the
  pulse or of the samples. The current tables keep the first Cartesian
  axis (the optical conductivity takes every axis since V11, section 10).
- A driven frequency obeys `Omega_q (t) = Omega_{-q} (t) > 0` at every
  time, the initial state included, and takes the phase-space path
  (`docs/theory/migdal.md`, section 3.1): the free phonon propagator is
  the propagation of the thermal state of the initial frequency by the
  classical propagator of the oscillator, the coherent displacement
  follows the full source, and the phonon energy and the phonon number
  are taken at the frequency of the step (`phonon.txt`, `energy.txt`,
  `phonon_occupation.txt`). `phonon_fluctuation.txt` keeps `p2 = < X'^2 >
  / Omega_0^2` with the initial frequency, and `phonon_spectrum.txt` the
  initial frequency. A constant frequency keeps the closed forms of
  `green_single_pole` and of the deviation source; the golden standards
  are unchanged (`tests/holstein.rs` H8).
- A listed pair of the Kanamori table takes its own `U'` and `J` in the
  bare vertex and in the exact-diagonalization reference; every other
  pair keeps the averages of the two orbitals.

### 7.3 The diagnostics (the exit code 1)

- `holstein.omega (line L)`: `omega at the q point i differs from the
  omega at the q point j (-q); drive omega, or omega.i and omega.j alike`
  (a lone `omega.i` without a self-inverse q point, or unequal initial
  values); `omega at the q point i is v, expected a positive frequency`
  (the value after the drive).
- `holstein.drive.k`: `drive of omega.i needs one omega per q point`,
  `drive of omega.i beyond the entries of the table`, `drive of omega
  needs a constant omega; drive omega.i for one q point`.
- `kanamori.up_pair.i` and `kanamori.j_pair.i`: `expected two
  site-orbitals a < b of one site, found a, b`; `the pair a, b is listed
  twice`; `kanamori.*_pair.i.x: unknown key`;
  `kanamori.*_pair.i.up` (`.j`): `missing required key`;
  `cluster.up_pair`: `unknown key`.

### 7.4 The checks

| case | check | measured |
|---|---|---|
| `model::drive::tests::table_envelope`, `tests/cli.rs::table_drive`, `tests/cluster.rs::table_drive_conserves` | the table envelope, its diagnostics, the conservation after a quench by a table drive | |
| `tests/peierls.rs` P4 | the second axis is the first one after the swap of `x` and `y` on the square lattice | `2.2e-16` (the unacted field `6.4e-3`) |
| `tests/peierls.rs` P5 | a key vector along `y` equals one along `x` on a cluster | `0` |
| `tests/peierls.rs` P6 | a sampled pulse converges to the analytic one with the second order (10 / 20 / 40 samples) | `0.286` / `0.073` / `0.0194` |
| `src/config/lattice.rs::field_table_and_axis`, `src/config/typed.rs::field_axis_is_checked`, `tests/cli.rs::field_table_and_axis` | the keys and their diagnostics | |
| `model::holstein::tests::definition_errors` | the lengths, the positivity at every time, the pairs `q`, `-q` (a self-inverse q point alone) | |
| `model::holstein::tests::propagator_of_a_constant_frequency` | the classical propagator against the closed form | `2.5e-13` (the bound `1e-12`) |
| `model::holstein::tests::driven_displacement_reduces_to_the_constant_one` | the full-source displacement against the deviation form at both solver orders | `8.6e-14` (the bound `1e-12`) |
| `model::holstein::tests::frequency_quench_moves_the_displacement` | the closed form of the quench at a constant coupling and density | `3.6e-14` |
| `sigma::migdal::tests::free_propagator_of_a_constant_frequency_through_the_phase_space` | the phase-space free propagator against `2 x green_single_pole`, every stored element | `6.4e-14` (the bound `1e-12`) |
| `sigma::migdal::tests::frequency_quench_of_the_free_mode` | `< X^2 > (t)`, `D0^R` and the Matsubara diagonal after the quench at `g = 0` | `1.0e-13`, `3.1e-13`, `2.2e-16` |
| `tests/holstein.rs` H21 | a frequency driven to its own value against the constant path: `n`, `x`, `n_ph`, `E_ep`, `E_ph`, `G` | `1.3e-15`, `1.0e-15`, `7.5e-13`, `6.1e-16`, `7.5e-13`, `2.1e-15` (the bounds `1e-9`, `1e-10`) |
| `tests/holstein.rs` H22 | `N` and `E_0 + E_ep + E_ph` after the ramp `Omega: 1 -> 0.8` on `[0, 0.5]` of the ring of `N = 4` | quick `4.0e-3` / `9.0e-3`, release `6.4e-5` / `1.5e-4` |
| `tests/cli.rs::holstein_frequency_drive` | the accepted drives, the diagnostics of section 7.3 | the exit codes 0 and 1 |
| `model::kanamori::tests::listed_pairs_take_their_couplings` | the vertex with a listed pair against the averages, a listed pair equal to the averages, the three errors | `1e-14` |
| `ed::kanamori::tests::listed_pairs_reproduce_the_averaged_model` | the reference with every pair listed against the per-orbital lists, sector by sector and in the thermal state | `1e-13` |
| `tests/kanamori.rs` K5 | a listed pair equal to the lists: `G` under the second Born, the exact state, the free solution at zero coupling | `2.8e-16`, `0`, `0` |
| `tests/kanamori.rs` K6 | the second-order coefficients with a listed pair against the exact diagonalization, and against the lists | passes the thresholds of K3; `0` against the lists |

## 8. The Zeeman field (V9, gap G16)

The decisions of `docs/acceptance/v4-index.md`, section 9.1: D6 = A (the
momentum-space GW keeps an explicit spin-resolved susceptibility), D7 = C
(the cluster `matsubara_spectrum` gains a spin column), D8 = A (the bare
`zeeman` target follows the rules of `g` and `omega`).

### 8.1 The keys

| table | key | meaning |
|---|---|---|
| `[cluster]`, `[kanamori]` | `zeeman = [h_0, …]` | one time-dependent coupling per site-orbital (`n` entries) |
| `[lattice]`, `[holstein]`, `[hubbard-holstein]` | `zeeman = h` or `zeeman = [h_0, …]` | a constant field on every site-orbital of the cell, or the list (`s` entries) |
| `[[cluster.drive]]`, `[[kanamori.drive]]` | `target = "zeeman.i"` | the drive of one site-orbital |
| `[[lattice.drive]]` and the drives of the phonon tables | `target = "zeeman"` or `"zeeman.i"` | the bare field (every site-orbital; needs a constant `zeeman`) or one site-orbital (needs the list), as `g` and `omega` |

### 8.2 The semantics

* The field shifts the on-site energy of spin 0 by `- h_i (t)` and of spin
  1 by `+ h_i (t)`, `eps_{(i sigma)} = eps_i + (2 sigma - 1) h_i`: a
  positive field polarizes spin 0. It is part of the one-particle
  Hamiltonian, the solver's and the physical one alike; the
  exact-diagonalization reference takes the same sign
  (`docs/theory/hf.md`, section 1).
* The audit of V9 found the momentum-space GW as the only place that
  assumed the symmetry of the two spins; it solves the four spin blocks
  of the susceptibility since V9 (`docs/theory/lattice.md`, section 6).
  At `h = 0` every golden is unchanged.
* The rows of the cluster `quasiparticle` and of the lattice `self_energy`
  carry the two spins apart since V9h (section 8.5); the spin-resolved
  equilibrium spectrum of a cluster is `matsubara_spectrum` (section 4.2).
* `matsubara_spectrum` of a cluster: `site orb spin omega A`, the two
  spins `a = 2 m + spin` of every site-orbital apart. This corrects the
  rows of V6d, which read the elements `(m, m)` of the dense block (the
  site-orbitals `m < n / 2` of both spins) and labelled them as the sites.
* `two_particle` of a lattice `gw` (and the `gw` part of `flex`): `chi`
  of `charge` is `chi^{sigma sigma}`, of `spin` is `chi^{sigma -sigma}`,
  and the `screened` of `gw` is `W^{sigma sigma}`, one block per
  `(q, spin)`; the row counts of V6e double.

### 8.3 The diagnostics (the exit code 1)

* `cluster.zeeman (line L): expected {n} entries, found {m}`;
  `lattice.zeeman (line L): expected 1 or {s} entries, found {m}`.
* `cluster.drive.i.target (line L): expected onsite.i | hopping.k | u.i |
  v.k | zeeman.i | mu, found "zeeman"`.
* `lattice.drive.i: drive of zeeman needs a constant zeeman; drive zeeman.i
  for one site-orbital`; `lattice.drive.i: drive of zeeman.i needs one
  zeeman per site-orbital`.

### 8.4 The checks

| case | check | measured |
|---|---|---|
| `tests/zeeman.rs` Z1 | the Hartree-Fock atom in the field: the densities against the fixed point of the Hartree-Fock equations | Matsubara `5.7e-12`, real time `1.0e-5` |
| `tests/zeeman.rs` Z2 | the free ring in the field: `n_{k sigma}` against the Fermi functions of the spin-split band | `1.9e-12` / `1.6e-5` (Matsubara / real time) |
| `tests/zeeman.rs` Z3, Z4 | zero coupling is the free propagation; the particle number and the energy after the quench, under 2B, GW, TPP, TPH, FLEX and TOA | `0`; `2.3e-4` |
| `tests/zeeman.rs` Z5 | the weak-coupling exponents of the site-spin densities on the asymmetric dimer in the field against the exact diagonalization | `3.01..3.03` (2B, GW, TPP), `2.95` / `2.81` (TPH), `4.07..3.99` (FLEX, TOA); the table of the total double occupancy in `docs/acceptance/approximation-error/v4/zeeman/` |
| `tests/zeeman.rs` Z6 | the Kanamori dimer at `U' = J = 0` in the field is the Hubbard dimer (HF, 2B, GW, TPP, TPH) | `1.3e-15` |
| `tests/zeeman.rs` Z7 | `spin_density.txt` and `momentum_density.txt` in the field: the spin sum is the density, the occupations of the free ring the Fermi functions | `1.2e-5` |
| `tests/zeeman.rs` Z8, Z9, Z10 | one and two threads; the Migdal polarization against the bubble of the solved `G` summed over the spins; the exact diagonalization against the four-state partition function | `0`, `0`, `1e-12` |
| `tests/lattice_bonds.rs` B10 | the momentum-space GW of the two-site cell in the field against the cluster GW | `G` `1.4e-15..4.8e-15`, `Sigma` `1.2e-15..4.1e-15` |
| `tests/observables.rs` W3-5, W3-6, W3-10 | the cluster `matsubara_spectrum` per spin; the site-and-spin rows on a dimer of distinct sites | `1 - 6.4e-7`, `1 - 5.5e-8`, `1 - 6.3e-8` |
| `tests/two_particle.rs` T6, T8 | the per-spin blocks of the lattice `gw`; the number of threads | 12 and 28 blocks; byte for byte |
| `tests/cli.rs::zeeman_tables`, `src/config/cluster.rs::zeeman_table`, `zeeman_field` | the keys and their diagnostics | |

### 8.5 The per-spin rows of `quasiparticle` and `self_energy` (V9h, the decision D10)

Until V9h the cluster rows of `quasiparticle.txt` took the peak and the
height of the spin sum of the local spectrum of a site-orbital with the
self-energy averaged over the two spins, and the rows of `self_energy.txt`
the self-energy averaged over the two spins: with a Zeeman field they
described neither spin alone. Since V9h both files carry one row per spin:

| file | columns | a row |
|---|---|---|
| `quasiparticle.txt` (cluster) | `t site spin eps height Z ReSigma ImSigma` | the site-orbital `i` and the spin: the peak `eps` and the height of `A_aa`, `a = 2 i + spin`, and `Z`, `ReSigma`, `ImSigma` of `Sigma_aa` there |
| `quasiparticle.txt` (lattice-type) | `t k orb spin Z ReSigma ImSigma` | unchanged |
| `self_energy.txt` (lattice-type) | `t k orb spin omega ReSigma ImSigma` | the k point, the site-orbital and the spin |

* The rows are ordered by `t`, then the site-orbital (or the k point and
  the site-orbital), then the spin, then the remaining columns.
* The number of rows of the two changed column sets doubles. No golden
  standard changes: `v2-quasiparticle-ring` is the lattice-type set.
* The spin is the channel of the whole row: with a Zeeman field the row of
  the spin `sigma` at `h` is the row of the spin `1 - sigma` at `- h` (the
  Hubbard model is invariant under the flip of every spin; Z11).

| case | check | measured |
|---|---|---|
| `tests/zeeman.rs` Z11 | the per-spin rows of the asymmetric dimer (`2b`, `quasiparticle`) and of the ring of four cells (`2b`, `self_energy`) at `h = 0.4` against the other spin at `h = - 0.4`; the split of the spins inside one run | `4.4e-16` and `2.2e-16`; the splits `0.98` and `0.47` |
| `tests/self_energy.rs` W1-1 to W1-5 | the headers; the Hartree-Fock block per spin with the Fock term of the bond (W1-2); the Migdal spectrum against the transform of the spin's block plus the field (W1-3); the quasiparticle rows against the spectrum of the same spin (W1-4); the Hartree field `U n_i / 2` of each spin on the cluster (W1-5, four rows) | passes |
| `tests/observables.rs` W3-3, S3-5 | the header and the four rows of the free dimer; the rows per probe step of the dimer | passes |
| `observables::quasiparticle::tests::cluster_row_takes_the_element`, `run::observables::tests::self_energy_carries_the_instantaneous_part` | the row takes the peak and the self-energy of its own element; the instantaneous block per spin | passes |
| `src/config/cluster.rs::kanamori_pairs`, `tests/cli.rs::kanamori_pairs` | the keys and their diagnostics | |

## 9. The approximation layer (V10)

### 9.1 The key `tph-full` of `[kanamori]` (V10a, gap G19)

* `[kanamori]` takes `approximation = "tph-full"`: the particle-hole
  ladder of the full antisymmetrized vertex alone (`KanamoriTPHFull`,
  `docs/theory/kanamori-third-order.md`), the particle-hole channel that
  `toa` and `flex` combine with the particle-particle one. The names of
  the table are `hf`, `2b`, `gw`, `tpp`, `tph`, `tph-full`, `flex`, `toa`;
  the `[cluster]` table refuses the key with its own list of names.
* The summary prints `approximation = tph-full`; the `two_particle`
  output of the run carries the channel `ph`
  (`observables.two_particle.channel = ph`, the column set of section 5
  for a cluster).
* The key is not the `tph` of the density part: at `U' = J = 0` the
  ladder is the particle-hole T-matrix of the cluster table plus the
  second Born (`tests/kanamori_third.rs` K2, in the ratio form of K1: the
  excess over the second Born `1` for `tph-full` and `0` for `tph`, the
  excess of their difference `+1.0065` and `+1.0014` on the Hubbard
  dimer, `+1.0212` and `+1.0076` on the two-orbital atom, at `U0` and
  `U0 / 2`; the third order agrees within the remainder of the
  four-point formula).
* The conservation after the quench of case C under `tph-full`
  (`TPHf`): `|dN|/N` `3.5e-5` and `|dE|/N` `2.3e-5` at the order 2,
  `1.5e-7` and `1.5e-6` at the order 4 (the quick profile); the golden
  standard `v4-kanamori-tph-full-atom-quench`, one file per profile
  (`docs/acceptance/golden.md`).
* The example `configs/kanamori-tph-full.toml`: the atom of
  `kanamori-toa` under the key, on a release grid of 50 steps and 100
  Matsubara points (README, the section on the Kanamori cluster).

### 9.2 The multi-orbital FLEX and TOA (V10b, gap G30)

* Since V10b (2026-12-08) the keys `flex` and `toa` of `[cluster]` and of `[lattice]` take several orbitals per site with the intra-orbital `U` alone: the site-orbital `i = site * orbitals + orb` carries its own `u_i` and the interaction is `U_i n_{i up} n_{i down}`; no `U'` or `J` (the `[cluster]` table takes none; the combinations of the Kanamori vertex are the keys `flex` and `toa` of `[kanamori]`), no non-local `v` (a configuration diagnostic on the line of `v`, as before). The approximations are those of `docs/theory/flex.md` and `toa.md`, section 12: the equations and the weights are unchanged, the bubbles and the ladders are matrices over the site-orbitals.
* The diagnostic `approximation "flex" is defined for single-orbital sites alone` is gone. The summary prints `approximation = flex` or `toa` for such a table; the keys are read as before (`u` and `onsite` with `sites * orbitals` entries on the cluster; on the lattice `orbitals` with the lists per site-orbital of the cell and the hopping terms `{ oi, oj, r, t }` between the site-orbitals of the cell, a basis of several single-orbital sites still taken and combinable with the orbitals).
* The constructor of each approximation keeps its panic on a `V` bond or a Kanamori vertex (the library API); the configuration layer reports the bond first.
* The acceptance: `tests/multi_orbital.rs`, M1 to M5 (`docs/acceptance/v4-index.md`, section 10, and the Status of the two theory sections): the isomorphism on the cluster, the rings of `N = 2, 3, 4` cells with two orbitals against the cluster, the conservation after a quench, the weak-coupling error against the exact diagonalization, and the golden standard `v4-multi-orbital-flex-quench`.

## 10. The optical conductivity (V11)

### 10.1 The keys

* `[observables.optical_conductivity]` takes the Wigner parameters
  (`t`, `window`, `nfft`, `omega_max`, `window_shape`: sections 1 and 3)
  and two keys of its own.
* `axis`: an integer or an array of integers, the observed Cartesian
  components of the current. A lattice-type model takes the first axis
  alone when the key is absent; on a cluster or a Kanamori table the key
  is required and every hopping carries its key vector `r` (an atom
  without hoppings has no current and takes any index).
* `drude`: a boolean, `false` by default; `true` asks for the unverified
  Drude estimates of the report (section 10.3).
* The summary prints `observables.optical_conductivity.axis = <indices>`
  when the key is not the first axis alone, and
  `observables.optical_conductivity.drude = true` when the key is set.

### 10.2 The columns

`optical_conductivity.txt` is `# t axis omega ReSigma ImSigma`: one
block of rows per axis of the key, in the order of the key, each the
rows `omega > 0` within the cutoff of every probe step (the column set
`t omega ReSigma ImSigma` with the axis inserted after `t`). The kernel
is the `xx` component for every axis `x`, the response of the current
along `x` to a vector potential along `x`
(`docs/theory/optical.md`, section 9). The golden standard
`v2-optical-conductivity-lattice` was regenerated for the column (257
lines; `docs/acceptance/v2-optical.md`, section 5).

### 10.3 The Drude row and the estimates

* The Drude row (`omega = 0`, `ReSigma = 0`, `ImSigma = D = K`) is
  written for the stationary free lattice whose bands are mutually
  decoupled (`Lattice::is_stationary_free` and
  `Lattice::has_decoupled_bands`): no on-site interaction, no bond, no
  pulse and no drive, in a run without phonons, and every hopping joins a
  site-orbital to itself. Every other run has the rows `omega > 0` of the
  windowed kernel and asserts no Drude weight, the two-site reference
  cell included (before V11 the run subtracted `K` from every stationary
  free lattice: the finding G44).
* With `drude = true` a run without a Drude row, a lattice or a cluster,
  carries one report line per probe step `T` and axis,
  `run.drude_estimate = T axis eta value half (unverified)`, with
  `eta = 1 / (T h)`, `value = K (T) + Re sum_n g_n e^{ - eta tau_n }
  chi^R (T, T - n)` and `half` the same at `eta / 2`
  (`RunReport::drude_estimates`, `DrudeEstimate`). It is an estimate of
  the time grid: no Drude weight is asserted from it and no row is
  written (`docs/theory/optical.md`, section 6).

### 10.4 The cluster

The observable is open to a cluster and to a Kanamori table: the
real-space kernel of `docs/theory/optical.md`, section 10, the total
current of the cluster (no k sum, no weight), `J_x = E_x odot h` and
`C_x = - D_x^2 odot h` on the physical one-particle Hamiltonian of the
step, the Peierls phase included. The observable is the conductivity of
the cluster as a whole.

### 10.5 The diagnostics (the exit code 1)

* `observables.optical_conductivity.axis: missing required key` on a
  cluster or a Kanamori table.
* `<model>.hopping.k: the observable `optical_conductivity` needs the
  key vector `r` of the hopping` for a hopping of a cluster without `r`.
* `observables.optical_conductivity.axis (line N): expected an integer
  in 0..=d - 1, found x: the lattice has d dimension(s)`, or `the key
  vectors of the hoppings have d Cartesian component(s)` on a cluster;
  `axis.i` in the path when the key is an array.
* `observables.optical_conductivity.axis (line N): expected at least
  one axis` for an empty array; `drude (line N): expected boolean,
  found <type>`; the key of another table is `unknown key`.

### 10.6 The checks

* The unit tests: `src/observables/optical.rs` (the Abel integral within
  its bounds, the grid sum missing a mode, the cluster kernel against
  the lattice of the Gamma point, the second axis of the square
  lattice), `src/model/lattice.rs`
  (`velocity_and_curvature_take_the_axis`,
  `curvature_is_the_second_derivative`, `an_axis_out_of_range_panics`,
  `decoupled_bands`), `src/model/cluster.rs`
  (`current_factors_are_the_derivatives_of_the_hamiltonian`,
  `the_factors_follow_the_last_hopping`), `src/run/observables.rs`
  (`the_reference_cell_has_no_drude_row`,
  `a_cluster_gives_the_rows_of_the_lattice_of_its_gamma_point`),
  `src/config/observables.rs` (`optical_keys_are_read`),
  `src/config/typed.rs` (`optical_axes_against_the_model`),
  `tests/cli.rs` (`optical_axis_diagnostics`).
* The integration cases `tests/optical.rs` S14-2 and S14-6 to S14-10 and
  W3-1 of `tests/observables.rs` (`docs/acceptance/v2-optical.md`,
  section 5): the quenched ring without a Drude row and with its
  estimate (`0.450` and `0.434`), the second axis of the square lattice
  (`1.9e-17`, `1.9e-16`), the reference cell without a Drude row and its
  estimate (`0.350` and `0.139` against the exact `0`, the analytic
  damped Abel integral to `4.9e-9`), the cluster against the lattice of
  its Gamma point (`5.6e-17`), the key vector along `y` (`0`), the f-sum
  of the Hartree ring (recorded).
* The vertex corrections of `docs/theory/optical.md`, section 11, were not
  delivered in V11 (the decision D12 of `docs/acceptance/v4-index.md`);
  V14 delivers the conserving response by finite differences, section 11.

## 11. The conserving optical response (V14)

The decision D12 (`docs/acceptance/v4-index.md`, 2026-12-09) took the
third way of `docs/theory/optical.md`, section 11.4: the conserving
response by finite differences of a probe of the vector potential,
stated in section 12 of that document.

* `[observables.optical_conductivity]` takes two keys: `response`,
  `"bubble"` (the default) or `"conserving"`, and `eps`, a float above
  zero, the amplitude of the step of the probe (`1e-3` when absent).
* `response = "conserving"` is defined in the self-consistent mode
  alone: the configuration refuses it in the one-shot mode
  (`observables.optical_conductivity.response: the conserving response
  is defined in the self-consistent mode alone (solver.mode =
  "self-consistent")`), together with `drude = true`
  (`observables.optical_conductivity.drude: the Drude estimate needs the
  response over the whole history and is not defined at the conserving
  level`), and a probe step whose sources would enter the start-up block
  (`t >= window + order + 1`). `eps` is refused at the bubble level
  (`observables.optical_conductivity.eps: the key is defined for
  `response = "conserving"` alone`). Every case is a configuration error
  (exit code 1) that names its key and its line.
* The summary prints `observables.optical_conductivity.response =
  conserving` and `observables.optical_conductivity.eps = <eps>` at the
  conserving level alone; the report adds
  `run.optical_probe_solves = <n>`, two per source step and axis, when
  the run solved at least one probe (the stationary free reference with
  decoupled bands takes the analytic kernel and solves nothing).
* `optical_conductivity.txt` keeps its column set, probe steps, window
  and axes. At the conserving level it is written after every other
  file: the probe solves run once the run has written its tables and its
  other observables and released its self-energy and its approximation.
* What the file is: the response of the solved approximation on the
  time grid, exact through the orders of `U` of the approximation. The
  kernel combines the raw step responses of the sources `s` and `s + 1`
  to cancel the onset of the collocation, half a step early for every
  solver order; the raw kernel misses the bubble kernel by `0.49` of its
  change per step, the combined kernel by `0.014` of that, and its
  difference to the bubble file at `U = 0` is second order in the step
  (`1.7e-4` on `h = 0.05`, `4.3e-5` on `h / 2`).
* The unit tests: `src/model/lattice.rs` and `src/model/cluster.rs`
  (`the_probe_is_a_second_direction_of_the_phase`),
  `src/run/probe.rs` (the plan, the step of the probe grid, the
  unperturbed probe against the main solve on a lattice and on a
  cluster, the stages against the unsplit entry point, the kernels of a
  run, the raw kernels half a step early against the bubble),
  `src/observables/optical.rs` (the onset shift of one half for every
  order; the table of the probed kernel), `src/config/observables.rs`
  (`response_and_eps_are_read`), `src/config/typed.rs`
  (`optical_response_against_the_solver`), and `tests/cli.rs`
  (`optical_response_diagnostics`, `conserving_response_is_reported`).
* The integration cases `tests/optical.rs`: S14-11 (the conserving file
  against the bubble file of the free reference cell), S14-11b (the
  analytic kernel of the stationary free ring), S14-12 (the
  weak-coupling order against the exact Lehmann kernel of the Hubbard
  dimer), S14-13 (the cluster against the reference cell and the golden
  standard), S14-14 (the threads), and the Kanamori table. The numbers
  are in `docs/acceptance/v4-index.md`, section 14.
* The golden standard `tests/golden/v4-optical-conserving-dimer.txt`
  (the free dimer cluster at the probe step `T = 25` with the window
  `12`, 64 rows): one file for both test profiles, written by
  `write_golden_optical_conserving`.
* The cost: `2 (window + 1)` solves per probe step and axis, each the
  real-time stages of the driver up to the last observation; the peak
  memory stays that of the main solve (measured on the Hartree ring of
  16 cells at `nt = 400`: `374.5 MB` against `375.0 MB`; 9 min 11 s
  against 39 s for 26 solves).
