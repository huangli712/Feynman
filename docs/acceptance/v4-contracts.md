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
| `quasiparticle.txt` | `t k orb spin Z ReSigma ImSigma` (lattice-type), `t site eps height Z ReSigma ImSigma` (cluster) | unchanged except the `orb` column (section 2) |

The golden standards `v2-dos-ring` and `v2-ldos-ring` were regenerated.

## 2. The orbital column (V6b, gap G22)

The momentum-resolved spectra carry every site-orbital of the cell; the
single-orbital condition of `tr_arpes`, `self_energy`, `tr_pes` and of
the quasiparticle rows of a lattice-type model is gone.

| file | columns |
|---|---|
| `tr_arpes.txt` | `t k orb omega A` |
| `self_energy.txt` | `t k orb omega ReSigma ImSigma` |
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
| cluster, Kanamori | `site orb omega A` |
| lattice, Holstein, Hubbard-Holstein | `k orb omega A` |

A cluster writes the spin block `0` (`n_up = n_down` without a magnetic
field); a lattice-type model writes the spin sum of a k point. The rows
are ordered by site (or k point), then the site-orbital, then the
frequency.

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
  lattice); absent for the phonon tables, whose polarization has no
  channel.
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
| `gw` | lattice | `chi` | `charge`, `spin` | one block per q point on the site-orbitals of the cell, no spin index: the spin-summed and the spin-difference susceptibility |
| `gw` | lattice | `screened` | `gw` | one block per q point: the synthesized screened interaction of `kpoint_gw.rs::screen` from the two susceptibility blocks |
| `tpp`, `tph` | lattice | `chi`, `screened` | `pp`, `ph` | one block per `(q, spin)` on the site-orbitals of the cell; with bonds `v` one block per q point on the pair types of `kpoint_pairs.rs` |
| `flex`, `toa` | lattice | `chi`, `screened` | `charge`, `spin`, `gw` (`flex`), `pp`, `ph` | the blocks of the GW part and of the two ladders |
| `migdal`, `2b+migdal`, `2b+migdal+cross` | Holstein, Hubbard-Holstein | `chi` | none | one scalar per q point: the polarization `Pi_q` as stored, scaled by the coupling `g_q (t) g_q (t')` |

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
  defined for the phonon polarization`.
* `observables.two_particle.channel (line L): the phonon polarization has
  no channel`; `observables.two_particle.elements (line L): a phonon
  mode is a scalar, its element (0, 0) alone`.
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
| T6 | the channels of `gw` and `flex` in momentum space: `charge`, `spin` and `gw` per q point without a spin index; `flex` adds `pp` and `ph` per `(q, spin)` | 6 and 22 blocks |
| T7 | the on-site ladder of the Hubbard atom is the `2 x 2` spin-orbital block: the diagonal elements, an off-diagonal element on request | |
| T8 | the file of a lattice run does not depend on the number of threads (one and two) | byte for byte |
| T9 | the invalid selections are configuration errors with the cause (5.4) | the exit code 1 |
