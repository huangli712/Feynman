# v2 interface contracts (stage S0)

*Stage*: S0 of `.omo/plans/feynman-v2-observables.md` (the v2 plan).
*Status*: frozen at the end of S0. A later stage changes a contract only
through an amendment recorded in section 12.
*Baseline*: Feynman `1eed2a9`, KadanoffBaym `9ba596d`, both clean trees.
*Scope*: the definitions the stages S1-S18 rely on: the `[observables]`
table, the new output files and their columns, the spectroscopic
definitions (FDT, `Z(k)`, tr-ARPES, the phonon spectrum), the optical
response convention, the access to the phonon propagator, the FLEX and
TOA approximations, and the conserving one-shot contract. This document
does not modify `PLAN.md`.

The conventions of the existing theory documents are used without
restating them (`docs/theory/hf.md` section 1, `born2.md` section 1):
the library step `tstp`, `MATSUBARA` for the Matsubara slot, the dense
cluster block with the spin-orbital `a = 2 i + sigma`, the lattice weight
`w_k = 1 / N`, `rho = -i G^<(t, t)`, the real-time step `h`.

## 1. Rules common to the stages S1-S18

1. *Default behaviour.* Without `[observables]` no new file is written
   and no existing file changes: the golden tests of the current stages
   are the gate of every stage.
2. *Post-processing.* Every observable of sections 4-9 reads the solved
   `G`, `Sigma` or `D` after the driver has returned and never feeds back
   into the solve. The phonon observables read `D` through the existing
3. *Opt-in approximations.* `flex` and `toa` are selected by name;
   the default approximation sets and the default mode do not change.
   do not change.
4. *File order.* The files of one run are written in this order: the
   existing files of the model (`density.txt`, `energy.txt`,
   `current.txt`, the `phonon.txt` of the phonon tables), then the new
   observable files in the order of `observables.list`, then the
   component files of `[output]`. `run.file` lines follow that order.
5. *Finite values.* Every table goes through `output::write_table`;
   a non-finite value fails the run as it does today.
6. *Threads.* The observables are serial post-processing; results do
   not depend on `solver.threads`.
7. *Small tests.* Integration tests use `4 x 4` k grids, `nt <= 20`,
   `ntau <= 24` unless a stage says otherwise, and at most 4 threads.
8. *Key registry.* The keys of this document form the v2 registry.
   `PLAN.md` appendix C.2 is not edited by the v2 stages; `README.md`
   documents the keys at S18.

## 2. The `[observables]` table

### 2.1 Schema

```toml
[observables]
list = ["spin_density", "double_occupancy", "tr_arpes"]

[observables.tr_arpes]
k = [0, 3]
t = [10, 20]
window = 8
nfft = 512
omega_max = 8.0
```

- `list` is required when the table is present: an array of observable
  names (section 2.2). The empty array is allowed.
- Observables without parameters take no sub-table.
- Observables with parameters require the sub-table
  `[observables.<name>]`, whose keys are the parameters of section 2.2.
- `t` is an array of integer library steps; this is the average step
  `T` of `docs/theory/spectrum.md` (the probe time `T h`). The draft
  of the v2 plan wrote `t = [0.0, 1.0]`; floats are not steps and are
  rejected.
- Types and ranges, checked against the merged `[solver]` table:
  - `t`: integer, `window <= t <= nt - window`;
  - `window`: integer `>= 1` (`>= 2` for `phonon_spectrum`: the window `1`
    has its only non-zero weight on `D^R (T, T) = 0`);
  - `nfft`: even integer `>= 2 (window + 1)` (`>= 4 window + 2` for
    `tr_pes`, section 6);
  - `omega_max`: float `> 0`, optional;
  - `k`: integer `>= 0` and `< nk`, optional (default: every k point).
- The table is allowed in the base file and in the presets; the merge
  semantics of `config::merge` apply (tables merge key by key, an
  array replaces the previous array).

### 2.2 Names, models, parameters

| Name | Cluster / Kanamori | Lattice / Holstein / HH | Parameters | File |
|---|---|---|---|---|
| `spin_density` | yes | yes | none | `spin_density.txt` |
| `double_occupancy` | yes | lattice, HH | none | `double_occupancy.txt` |
| `momentum_density` | no | yes | none | `momentum_density.txt` |
| `continuity` | yes | no | none | `continuity.txt` |
| `ldos` | yes | yes | `t`, `window`, `nfft`, `omega_max` | `ldos.txt` |
| `dos` | yes | yes | `t`, `window`, `nfft`, `omega_max` | `dos.txt` |
| `quasiparticle` | yes | yes, a single orbital | `t`, `window`, `nfft`, `omega_max` | `quasiparticle.txt` |
| `self_energy` | no | yes, a single orbital | `k` (array), `t` (array), `window`, `nfft`, `omega_max` | `self_energy.txt` |
| `fdt_temperature` | yes | yes | `t` (array), `window`, `nfft`, `omega_max` | `fdt.txt`, `fdt_peaks.txt` |
| `tr_arpes` | no | yes | `k` (array), `t` (array), `window`, `nfft`, `omega_max` | `tr_arpes.txt` |
| `tr_pes` | no | yes, a single orbital | `k` (array), `t` (array), `window`, `nfft`, `omega_max` | `tr_pes.txt` |
| `dos_t` | yes | yes | `t` (array), `window`, `nfft`, `omega_max` | `dos_t.txt` |
| `phonon_occupation` | no | Holstein, HH | none | `phonon_occupation.txt` |
| `phonon_spectrum` | no | Holstein, HH | `t` (array), `window`, `nfft`, `omega_max` | `phonon_spectrum.txt` |
| `optical_conductivity` | no | yes | `t` (array), `window`, `nfft`, `omega_max` | `optical_conductivity.txt` |
| `phonon_fluctuation` | no | Holstein, HH | none | `phonon_fluctuation.txt` |
| `energy_terms` | yes | lattice, HH | none | `kinetic_site.txt` or `kinetic_k.txt`, `energy_split.txt` |

"HH" is the `hubbard-holstein` table. "Lattice / Holstein / HH" means
the lattice-type models: `nk` k points, two spin blocks of
`n_site_orbitals()` orbitals each. The single-orbital condition is kept
by `tr_arpes`, `self_energy`, `tr_pes` and by `quasiparticle` on the
lattice-type models alone (their files have no orbital column): `n_site_orbitals() == 1`; a model
with more orbitals is rejected with a diagnostic naming the observable.
`dos_t` and `optical_conductivity` take several orbitals per site (the
trace of the spectrum, the full bubble), and `dos_t` and `quasiparticle`
are defined for the cluster and the Kanamori table (W3 of the v3 plan,
2026-12-04). W4 of the v3 plan (2026-12-04) adds `phonon_fluctuation`
(section 7.3), `energy_terms` (section 4.3), the array of probe steps
of `phonon_spectrum` (section 7.2) and the file `fdt_peaks.txt`
(section 5.1). W1 of the v3 plan (2026-12-04) adds `self_energy.txt`
and the instantaneous block in the `ReSigma` column of
`quasiparticle.txt` (section 4.2). W2 of the v3 plan (2026-12-04) adds
`tr_pes.txt`, the photoemission intensity (section 6).

### 2.3 Diagnostics (with line numbers, `config::Diag`)

- An unknown name in `list`:
  `observables.list.<n> (line L): unknown observable "name"`.
- A name listed twice:
  `observables.list.<n> (line L): listed twice`.
- An observable enabled for a model it is not defined for:
  `observables.list.<n> (line L): not defined for the <model> table`.
- A sub-table of an observable that takes no parameters, or of a name
  that is not in `list`: `unknown table` at the sub-table's line.
- A parameterized observable in `list` without its sub-table:
  `observables.<name>: missing required table`.
- An unknown key in a sub-table: `unknown key`.
- A missing required parameter: `observables.<name>.<key>: missing
  required key`.
- A type error: `expected integer, found float` (the existing wording
  of `config::typed`).
- A range error names the bound, for example
  `expected an integer in 8..=12, found 20` for `t` and
  `expected an even integer >= 18, found 16` for `nfft`.
- Every diagnostic of the file is collected before the run stops, as
  the current schema does.

### 2.4 Types and the dry-run summary

`src/config/observables.rs` (S1) defines, in the style of `typed.rs`:

- `ObservableKind`: the thirteen names, with `name()`, `from_name()`
  and `ALL`.
- `WignerSpec { t: Vec<i64>, window: usize, nfft: usize, omega_max: Option<f64> }`.
- `ObservableSpec { kind: ObservableKind, wigner: Option<WignerSpec>, ks: Vec<usize> }`.
- `Observables { list: Vec<ObservableSpec> }` with `names()` for the
  summary; `Config` gains the field `observables: Observables` (empty
  by default).

The summary (`Config::Display`, appendix C.6) appends after
`output.dir`, only when the list is non-empty:

```text
observables = spin_density tr_arpes
observables.tr_arpes.k = 0 3
observables.tr_arpes.t = 10 20
observables.tr_arpes.window = 8
observables.tr_arpes.nfft = 512
observables.tr_arpes.omega_max = 8
```

One `observables.<name>.<key>` line per given parameter, in the order
of the table above; `k` and `t` are space-separated.

## 3. Wigner helpers (S3, used by S4-S6, S12-S14)

`spectral_function` of `src/observables/spectrum.rs` is split: the
windowed, padded transform of an arbitrary component becomes

```text
wigner(component, t_avg, window, nfft, hstep) -> Vec<DenseMat>
```

(one matrix per frequency, in the ascending order of `frequencies`),
and `spectral_function` calls it for `g.ret` and keeps its result
bit for bit (a golden of `tests/spectrum.rs` gates the split). The
frequency grid is that of `spectrum.rs`: the relative-time samples are
`2 h` apart, so the spacing is `pi / (nfft h)` and the Nyquist
frequency `pi / (2 h)`; the energies read from the spectrum are
physical (the unit case U1 of `spectrum.rs` puts a mode at
`eps = 1.3` on the grid of spacing `0.2454`). The
FDT (section 5), the phonon spectrum (section 7) and the optical
response (section 9) call the helper on `less`, on `D.ret` and on the
response kernel.

`omega_max` restricts the output to `|omega| <= omega_max`; the
transform itself always uses the full grid.

## 4. Tier-one observables (S2-S4)

### 4.1 Densities

- `spin_density.txt`, cluster and Kanamori: `# t site orb spin n`,
  one row per step `tstp = 0..=nt`, site-orbital `i`, spin `sigma`,
  `n = rho_(i sigma)(i sigma)`; the spin column is `0` or `1`.
  Lattice-type: `# t spin n`, the cell density per spin
  `sum_k w_k Re Tr rho_{k sigma}`.
- `double_occupancy.txt`: cluster and Kanamori `# t site orb d` with
  the spin-block determinant `d_i` of `observables::double_occupancy`
  (Wick's value: the HF value, `n_up n_down` for a spin-block-diagonal
  `rho`). Lattice and HH: `# t d`, the cell value of the local Wick
  determinant: `rho^loc_sigma = sum_k w_k rho_{k sigma}` (the real-space
  density matrix per orbital) and
  `d = sum_a (rho^loc_up)_aa (rho^loc_down)_aa`.
  The value is the Wick determinant on every model, which equals the
  exact double occupancy at `U = 0` and at the Hartree-Fock level
  only; this is stated in the README.
- `momentum_density.txt`, lattice-type: `# t k spin n`, one row per
  step, k point and spin, `n = Re Tr rho_{k sigma}`.
- W4a of the v3 plan (2026-12-04): the `density.txt` of the phonon
  tables (`holstein`, `hubbard-holstein`) carries the occupation of every
  k point before the cell density, `# t n_k0 ... n_cell`, as the file of
  the `lattice` table; the only default file the v3 plan changes.

Acceptance (S2): the spin sum equals the cell density of
`density.txt`; `d = sum_a n_{a up} n_{a down}` per orbital at `U = 0`
(the product of the cell spin densities for a single orbital; `U = 0`
and `g = 0` together for HH); the free lattice gives
`n(k sigma) = f(eps_k - mu)`; the dimer against the ED reference
(`src/ed`); the default run is unchanged.

### 4.2 Spectroscopy of the retarded component

All three use `spectral_function` at the single probe step `t` of the
sub-table, on the blocks of the model.

- `ldos.txt`: cluster and Kanamori `# omega site orb A`, the spin
  sum `A_aa(omega) + A_(a+1)(a+1)(omega)` of the diagonal elements of
  the dense block (`a = 2 i`, `a + 1 = 2 i + 1`); lattice-type
  `# omega orb A`, `sum_k w_k sum_sigma A_(k sigma), aa`.
- `dos.txt`: `# omega A`, the trace of the spectrum (cluster: over the
  dense block; lattice: `sum_k w_k sum_sigma Tr A_{k sigma}`).
- `quasiparticle.txt`, lattice-type with a single orbital:
  `# t k spin Z ReSigma ImSigma` for every k point and spin at the
  probe step. `omega_*` is the frequency of the maximum of
  `A_{k sigma}(omega)` within `omega_max` (the full grid when
  `omega_max` is absent); `Z = [ 1 - Re ( d Sigma^R / d omega )_(omega_*) ]^{-1}`
  where `Sigma^R(omega)` is the Wigner transform of `Sigma^R` on the
  same window and the derivative is the centered difference on the
  frequency grid, `domega = pi / (nfft h)`; `ReSigma` and `ImSigma`
  are the real and the imaginary parts of `Sigma^R(omega_*)`.
- Supplement (W3 of the v3 plan, 2026-12-04): on a cluster
  `quasiparticle.txt` is `# t site eps height Z ReSigma ImSigma`, one
  row per site-orbital `i` at the probe step (the column `site` is the
  index `site * orb + o`): `eps` and `height` are the frequency and the
  value of the largest spin sum `A_aa + A_(a+1)(a+1)` of the dense block
  (`a = 2 i`) within `omega_max`; `Z`, `ReSigma` and `ImSigma` are those
  of the lattice file for the spin average of the diagonal element of
  `Sigma^R`. `dos_t.txt` (`# t omega A`, section 6) is defined for a
  cluster too: the trace of the spectrum of the dense block at every
  probe step; on a lattice with several orbitals per site it is the
  orbital sum of `ldos.txt`.
- Supplement (W1 of the v3 plan, 2026-12-04): `self_energy.txt` (the
  lattice-type models with a single orbital), `# t k omega ReSigma
  ImSigma`, the retarded self-energy
  `Sigma^R (k, omega, t) = Sigma^inst (t) + Sigma~^R_dyn (t, omega)` of
  the selected k points (`k`, as for `tr_arpes`) at every probe step of
  the array: the instantaneous block of the step (the recorded
  Hartree-Fock block, the phonon field `g x` of the Migdal self-energy
  included) and the Wigner transform of the retarded two-time part on
  the window of the sub-table, averaged over the spins.
  `quasiparticle.txt` reads the self-energy at the peak the same way:
  `ReSigma` and `ImSigma` carry the instantaneous block next to the
  transform of the two-time part (per `(k, spin)` on a lattice, the
  spin-averaged diagonal of the site-orbital on a cluster), while
  `Z = [ 1 - Re ( d Sigma~^R_dyn / d omega )_(omega_*) ]^{-1}` keeps the
  centered difference of the two-time part alone.

Acceptance (S3): the free lattice reproduces the analytic density of
states of the square lattice; `Z = 1`, `ImSigma = 0` and
`ReSigma = 0` in the free limit (the chemical potential sits in
`h_eff`, so `Sigma^R` of a free run vanishes); the sum rule
`sum_k A domega = 1` per diagonal element; the peak positions of the
dimer against ED. No pointwise non-negativity gate (section 10).

### 4.3 Energy terms (W4 of the v3 plan, 2026-12-04)

`energy_terms` (cluster, Kanamori, lattice, HH) writes two files: the
kinetic energy per site of a cluster (`kinetic_site.txt`,
`# t site e_kin`: the terms `h_ab rho_ba` whose first index `a` lies on
the site, the two directions of a bond belonging to its two ends) or per
k point of a lattice-type model (`kinetic_k.txt`, `# t k e_kin`, the grid
weight `w_k` carried), and `energy_split.txt` (`# t e_h e_corr`):

```text
e_h    = 1/2 Re Tr [ Sigma^HF rho ],
e_corr = e_pot - e_h,
```

`e_h` is the Hartree-Fock part of the potential energy, taken from the
instantaneous self-energy the run records (the Fock terms of the bonds
and the Kanamori terms included, not `sum_i U n_up n_down`), and `e_corr`
the correlation energy; for HH the split is the electronic one,
`e_pot = e_U`. The sum over the sites or the k points reproduces the
kinetic energy of `energy.txt` and `e_h + e_corr` its potential energy.

## 5. FDT effective temperature and continuity (S4)

### 5.1 Definition

At the probe step `T`, for every diagonal element `a` of the blocks of
the model (cluster: the spin-orbitals; lattice: `(k, sigma, orb)`):

```text
A_a(omega)      = - Im G~^R_aa(omega) / pi     (the spectrum, the one-sided retarded window),
G~^<_a(omega)   = the two-sided windowed transform of G^< on (T + s, T - s), s = -S..=S,
f_a(omega_k)    = Im G~^<_aa(omega_k) / ( 2 pi A_a(omega_k) ).
```

The lesser component is sampled in the same orientation as the
retarded one, `G^< (T + s, T - s)` for `s = -S..=S`, every element
through the library accessor `get_less (T + s, T - s, a, a)`, which
performs the reconstruction from the stored triangle (the library
stores the blocks with the first argument not later than the second);
no element is rebuilt by hand. The weights are `2 h w_|s|` for
`s != 0` and `2 h` at `s = 0` (the two-sided window; the one-sided
retarded weights would halve the diagonal element). With the backward
exponent `e^{+ i omega tau}` of the transform a free pole at `eps`
appears at `omega = eps` in both the spectrum and the lesser
component. In equilibrium `G^< = 2 pi i f(omega) A(omega)`, so the
ratio of the two is the occupation of the state.

A free block carries one pole, and the finite window broadens it over
several frequency points with the same occupation; fitting the ratio
at each point would bias the temperature. The independent samples
are the resolvable peaks: for each diagonal element `a`, every local
maximum of `A_a(omega)` above the half of its largest maximum,
separated from the other maxima of the element by at least one point
below that half, is one peak at the energy `eps_n` of the maximum
with the occupation `n_n = f_a(eps_n)`; `|eps_n| <= omega_max` (full
grid when absent). The effective temperature is the least-squares
fit of one Fermi function over the peaks of all the diagonal
elements at the probe step:

```text
minimize over (mu, s):  sum_n [ n_n - f_F( eps_n; mu, s ) ]^2,
f_F( eps; mu, s ) = 1 / ( 1 + exp( s ( eps - mu ) ) ),
T_eff = 1 / s.
```

The fit is solved in the scaled parameterization
`f_F = 1 / ( 1 + exp( a + b eps ) )` (`b = s`, `a = - s mu`), which
conditions the Jacobian at `beta = 5`, by a trust-region least-squares
iteration (Levenberg-Marquardt with the step norm bounded by `1`)
from the starting point `b = 1 / beta`, `a = - b eps_max` (`eps_max`
the energy of the global maximum of `A`), stopped when the relative
decrease of the cost or the step norm is below `1e-14`, with at most
200 iterations; then `T_eff = 1 / b` and `mu = - a / b`. A peak enters
the fit only when its occupation is resolved from 0 and 1 at the
accuracy of the run: `min(n_n, 1 - n_n) > max(10 delta_N, 1e-12)` with
`delta_N` the particle-number drift of the run (`run.drift_n`), the
error of a resolved occupation (amended on 2026-12-04: the former
criterion, the weight `f (1 - f) > 1e-12` at the starting point, let a
saturated pole through and left the fit with one informative peak). The
rank of the scaled Jacobian of these peaks is checked at the starting
point (at least two at distinct energies with that weight). `b < 0`
(population inversion) is a legitimate result and is reported as a
negative `T_eff`.

- `fdt.txt`: `# t T_eff mu n_fit`, one row per probe step whose fit
  has a solution; `n_fit` is the number of peaks of the fit.
- `fdt_peaks.txt` (W4 of the v3 plan): `# t eps height occupation`, one
  row per peak of the spectra of every probe step (`observables::fdt_peaks`:
  the maxima of every diagonal element, with the occupation
  `Im G~^<_aa / ( 2 pi A_aa )` there); written after `fdt.txt`.
- Fewer than two peaks at distinct energies (the probe step is not
  identifiable), fewer than two of them with an occupation resolved at
  the accuracy of the run, a fit that does not converge, or `|s| <
  1e-12` leaves the probe step without a row (V2d of the v4 plan,
  2026-12-07): the probe step is named in the report
  (`run.fdt_failed = <probe steps>`), `fdt.txt` is not written when
  every probe step is, and the run succeeds with the code 0. Until that
  date the run failed with `RunError::Observable` naming the probe
  step.

Acceptance (S4): a free lattice propagation without a drive at
`beta = 5` recovers `T_eff = 0.2` within `1e-2` on the standard
window; the driven case is recorded, not asserted.

### 5.2 Continuity residual

For the cluster and the Kanamori table, per step `tstp = 0..=nt` and
physical site `i`:

```text
r_i(t) = n_i(t) - n_i(0) + sum_{m = 0}^{t} w_m sum_j J_{i -> j}(m),
J_{i -> j} = - 2 Im sum_{a, b, sigma} [ h_(i a sigma)(j b sigma) rho_(j b sigma)(i a sigma) ],
```

the integrated form of `docs/theory/spectrum.md` section 5 with the
start-up rule of `model::gregory_integral` as implemented (its
start-up rows read up to `max (t, order)`), not an idealized sum over
`m <= t`.
`n_i` is the density of the site (all its orbitals and spins), `a`
and `b` run over the orbitals of the sites `i` and `j`, and the
currents run over the bonds between distinct sites, so that the pair
hopping of the Kanamori vertex, which moves an occupation between the
orbitals of one site, cancels in the site sum. `continuity.txt`:
`# t site residual`. S4 verifies the orientation of `J_{i -> j}`
against the density difference of the ED reference before using it; a
disagreement with `observables::bond_current` is recorded and reported
to the owner, and `bond.rs` is not modified in S4.

Acceptance: on a free dimer with a non-zero current the residual of
the analytic densities and currents decreases under the refinement of
the time step (the Gregory quadrature has a truncation error of the
order of the step); the bound of a case is its measured discrete
error, not the `residual_tol` of the Dyson solver; without a drive the
residual stays bounded; the default run is unchanged.
## 6. Time-resolved spectra (S5, S6)

- `tr_arpes.txt`, lattice-type with a single orbital: `# t k omega A`,
  the diagonal element of `spectral_function` at each selected step
  `t` of the sub-table, spin-summed, for each selected k point (every
  k point when `k` is absent). This is the retarded spectral function
  `A(k, omega, t)` of the v2 plan, not a photoemission intensity.
- `dos_t.txt`, same restriction: `# t omega A`, the k-summed spectrum
  `sum_k w_k sum_sigma A_(k sigma)` at each selected step; it is
  computed from the same `Spectrum` values, without an intermediate
  `A(k, omega, t)` file.
- Supplement (W2 of the v3 plan, 2026-12-04): `tr_pes.txt`, lattice-type
  with a single orbital: `# t k omega I`, the photoemission intensity at
  each probe step of the array for the selected k points (`k`, as for
  `tr_arpes`), the spin sum of the probe-weighted correlation function
  of the lesser component,

  ```text
  I (k, omega, T) = [ int dt1 int dt2 w (t1 - T) w (t2 - T) e^{i omega (t1 - t2)} ( - i G^< (t1, t2) ) ] / [ 2 pi int w (s)^2 ds ],
  ```

  with the Hann probe envelope `w` of the half-length `S = window`: the
  two arguments are integrated independently on every step,
  `tau_j = j h`, `j = - 2 S ..= 2 S` (`observables::pes_spectrum`); the
  padded length must be even and `nfft >= 4 S + 2`, and the frequency
  axis is the one of the step, `2 pi k / (nfft h)` (the Nyquist frequency
  `pi / h`), twice the spacing of the Wigner grid. The integral of `I`
  over the full grid is the probe-weighted mean of `n_k (t)` on the
  window, `sum_a w_a^2 n_k (T + a) / sum_a w_a^2`, and `n_k` in the
  stationary case; in equilibrium `I = (f A) * K` with the window kernel
  `K = abs ( w^ (omega) )^2 / int w^2 ds` (which integrates to `2 pi`).
  The sum rule is checked on the full grid, before any `omega_max` cutoff.

Acceptance (S5, S6): the free lattice peaks at `eps_k - mu`; the sum
rule per k point; the probe-window convergence (the peak position
stable under the doubling of the window, recorded); thread
equivalence. The cluster `ldos` of S3 carries the ED comparison of
the stage.

## 7. Phonon observables (S11, S12)

### 7.1 Occupation

`phonon_occupation.txt`: `# t q n_ph`, per step and mode `q`:

```text
n_ph(q) = ( x2_q + p2_q - 2 ) / 4,
x2_q = fluctuation_at(tstp, q),
p2_q = momentum_fluctuation(tstp, D_q, h) / Omega_q^2,
```

and in the Matsubara slot
`p2_q = momentum_fluctuation_matsubara(D_q, Omega_q, ...)`, whose
return value is already divided by `Omega_q^2` (the existing routine
of `observables/phonon.rs`). `phonon_number`
applied per mode; the cell phonon number of `phonon.txt` is the
coherent `q = 0` part plus `sum_q w_q n_ph(q)`.

Acceptance: the free phonon gives `n_B(Omega_q)` on the Matsubara
slot and on every step; the coherent part plus `sum_q w_q n_ph(q)`
reproduces the cell number of `phonon.txt`; the Migdal numbers are
unchanged.

### 7.2 Spectrum

`phonon_spectrum.txt` (Holstein, HH) at every probe step `t` of the
array (W4 of the v3 plan; one step until then):
`# t q omega A`, `A = - Im D~^R_q(omega) / pi` from
`spectral_function` on the `1 x 1` block of `D_q`, per mode `q`, in
the order of the steps and of the modes; `window >= 2` (section 2.1). The zeroth
moment vanishes and the first moment is `2 Omega_q`
(`docs/theory/spectrum.md` section 4).

The Bose integral of the spectral function is the symmetrized
fluctuation, not the occupation: for the free mode
`int n_B(omega) A_D d omega = ( 2 n_B + 1 ) / 2`... the consistency
relation between the spectrum and the occupation in equilibrium is

```text
n_ph(q) = 1/4 [ int ( 1 + omega^2 / Omega_q^2 ) A_D(omega) ( n_B(omega) + 1/2 ) d omega - 2 ],
n_B(omega) = 1 / ( e^{beta omega} - 1 ),
```

which gives `n_B(Omega_q)` for the free mode. The zero-frequency
integrand is the continuous extension `A_D'(0) / beta`, with `A_D'(0)`
the derivative at zero of the same windowed transform (the factor
`n_B(omega) + 1/2` diverges there on the grid).

Acceptance: the free phonon peaks at `Omega_q`; the first moment; the
relation above against `n_ph(q)` up to the window truncation (the
measured difference is recorded).
### 7.3 Fluctuations (W4 of the v3 plan)

`phonon_fluctuation.txt` (Holstein, HH): `# t q x2 p2`, the two second
moments of section 7.1 per step and mode; `phonon_number (x2, p2)` of a
row is the `n_ph (q)` of `phonon_occupation.txt`.

## 8. Read-only access to the phonon propagator

Confirmed, no new interface: `KPointMigdal::phonon_at(q) -> &ContourGreen`
(`src/sigma/migdal.rs`, line 353), `fluctuation_at(tstp, q)` (line
383), `displacement_at(tstp)` (line 342), `interaction_correlation_at(tstp)`
(line 391), and `KPointHubbardHolstein::migdal() -> &KPointMigdal`
(`src/sigma/hubbard_holstein.rs`, line 102). The observables call
these accessors; `Migdal` keeps its numerical content unchanged.

## 9. Optical conductivity (S13, S14)

### 9.1 Operators

Single band, lattice-type, along the first Cartesian axis, the
Peierls phase `k - A(t)` of `docs/theory/lattice.md` section 2:

```text
j(t) = sum_{k sigma} w_k v_k(t) n_{k sigma}(t),   v_k = (d eps / d k) at k - A(t),
K(t) = sum_{k sigma} w_k n_{k sigma}(t) eps''(k - A(t)),
```

with `n_{k sigma} = Re Tr rho_{k sigma}` and `eps''` the band
curvature `d^2 eps / d k^2`, the diamagnetic (contact) term. `v_k`
is the existing `Lattice::velocity`; the curvature needs a new
accessor `Lattice::curvature(k, a, at)` built next to `velocity` from
the hopping terms (the second derivative of `2 t cos(k. r)` is
`- 2 t r^2 cos(k. r)`), the only new model accessor of v2.

**Amendment of V11 (2026-12-09; `docs/acceptance/v4-contracts.md`,
section 10).** The operators take the observed axis `x`:
`Lattice::velocity(k, a, at, x)` and `Lattice::curvature(k, a, at, x)`,
the component `x` of the displacement of a term; several orbitals per
site are included since W3; a cluster and a Kanamori table take the
observable with the real-space kernel of `docs/theory/optical.md`,
section 10 (the hoppings carry their key vector `r`).

### 9.2 Response kernel

The Kubo bubble for `t > t'`, with `G^A(t', t) = [ G^R(t, t') ]^dag`:

```text
chi^R_jj(t, t') = - i theta(t - t') sum_{k sigma} w_k v_k(t) v_k(t') [ G^R_{k sigma}(t, t') G^<_{k sigma}(t', t) + G^<_{k sigma}(t, t') G^A_{k sigma}(t', t) ].
```

The prefactor is the one of the Kubo formula in the convention
`sigma(omega) = i ( K + chi^R(omega) ) / ( omega + i 0^+ )`; the two
terms cancel for a free single band (section 9.5). The kernel is
evaluated on the Wigner grid of each selected step `T` only; no
 two-time kernel is stored.

### 9.3 The two-time response to the field

Under a drive the conductivity is the two-time kernel

```text
sigma(t, s) = theta(t - s) [ K(t) + int_s^t chi^R(t, u) d u ],
```

the current response at `t` to a delta pulse of the electric field at
`s`, with the diamagnetic contact term. The integral is evaluated on
demand: for every output point `(t, s) = (T + l, T - l)` the kernel
`chi^R(t, u)` is computed along the whole segment `u` from `s` to
`t` (those points are not on the Wigner grid) and accumulated with
the Gregory weights of the solver order; no two-time kernel is
stored. The observable is its Wigner
transform on the Wigner grid of the probe step `T` (section 3),
`sigma~(T, omega)`.

`optical_conductivity.txt`: `# t omega ReSigma ImSigma`, rows for every
frequency with `omega > 0`, plus the `omega = 0` row in the stationary
limit only (section 9.4). `ReSigma` is even and `ImSigma` odd in
`omega`; the negative frequencies are not written. The output is
tagged RPA level in the README and in the acceptance document: no
vertex correction.

**Amendment of V11.** The column set is `# t axis omega ReSigma ImSigma`:
one block of rows per axis of the key `axis` (an integer or an array;
the first axis alone when absent on a lattice-type model, a required key
on a cluster or a Kanamori table). The golden standard
`v2-optical-conductivity-lattice` carries the column since V11.

### 9.4 Stationary limit and the Drude weight

For a stationary state (no drive, constant couplings) the kernel
depends on `t - s` only and

```text
sigma(omega) = i ( K + chi~^R(omega) ) / ( omega + i 0^+ ),
D + ( 2 / pi ) int_{0+}^inf Re sigma_reg(omega) d omega = K,
D = lim_{omega -> 0} omega Im sigma(omega).
```

The finite Hann window cannot carry the Drude weight: for the free
band the time-domain kernel is the constant `K` and
`lim_{omega -> 0} omega Im sigma~ = 0`. For a stationary state (no
drive, constant couplings, seen from the configuration) the Drude
weight is the Abel limit of the unwindowed response,

```text
D = K + lim_{eta -> 0} Re int_0^inf e^{ - eta tau } chi^R(tau) d tau,
```

estimated by the accumulated integral over the available history `H`
with the decaying factor `e^{ - eta tau }`. Stability under a longer
history or a smaller `eta` is not a sufficient criterion (a slow mode
`C Omega sin (Omega tau)` passes both while its contribution to the
limit is still missed), so `D` is written only for a reference case
with a complete known term `chi^R (tau) = sum_j c_j sin (Omega_j tau)`,
which bounds both errors: the tail beyond the history `H` by
`sum_j | c_j | e^{ - eta H } / eta` and the finite-`eta` bias by
`sum_j | c_j / Omega_j | eta^2 / ( eta^2 + Omega_j^2 )`. For any other
case, an interacting run without such an expansion, the Drude row is
omitted and no Drude weight is asserted.
When accepted, `D` is written into the `omega = 0` row
(`ReSigma = 0`, `ImSigma = D`) and the windowed transform is applied
to `sigma(t - s) - D`, which yields the `omega > 0` rows. Without a
converged `D`, and under a drive, the file has the `omega > 0` rows of
the windowed two-time kernel only.

**Amendment of V11.** The stationary free reference is narrower: no
on-site interaction, no bond, no pulse and no drive, in a run without
phonons, and every hopping joins a site-orbital to itself
(`Lattice::has_decoupled_bands`). Before V11 the run subtracted `K` from
every stationary free lattice, the two-site reference cell included,
whose Drude weight is zero (finding G44). For any run without a Drude
row `drude = true` puts an unverified estimate of the time grid into
the report (`run.drude_estimate`, at `eta = 1 / (T h)` and at its
half); no Drude weight is asserted from it (`docs/theory/optical.md`,
section 6).

### 9.5 Free limit and f-sum

With a free `G` the bubble vanishes, so `sigma = i K / omega`:
`Re sigma = 0`, `Im sigma = K / omega` and `D = K`, the
occupation-weighted band curvature (the tight-binding band mass gives
`K = n / m` in the low-density limit). Acceptance: the free lattice
reproduces `D = K` and the vanishing bubble; the stationary f-sum
`( 2 / pi ) int Re sigma_reg d omega = K - D` is checked on the
internal full grid with an absolute tolerance, including the half
weights of the zero frequency and of the Nyquist frequency of the
regular part (the discrete integral is fixed by the zero-delay sample,
so the residual is at the rounding level there; the check is a
consistency of the regular part only and does not validate `D`, which
rests on the error bounds of section 9.4); the convergence
under the doubling of the window is checked separately by the
spectral weight in a fixed frequency band; the reverse test drops `K` and must
fail the free case (it yields `sigma = 0` instead of the Drude
weight); the current operator agrees with `current.txt`.
### 9.6 The conserving level (V14)

`response = "conserving"` of `[observables.optical_conductivity]`
replaces the bubble by the conserving response of the solved
approximation, the finite difference of the solve under a step of the
vector potential along the observed axis (`docs/theory/optical.md`,
section 12; `docs/acceptance/v4-contracts.md`, section 11). The column
set, the probe steps, the window and the axes stay those of 9.3; the
file is written after every other file; the level is refused in the
one-shot mode, together with `drude = true` and for a probe step below
`window + order + 1`. Acceptance: `tests/optical.rs` S14-11 to S14-14
(`docs/acceptance/v4-index.md`, section 14).

## 10. Spectral non-negativity

The finite-window Wigner spectrum of a non-stationary propagator is
not positive point by point (`docs/theory/spectrum.md` section 3).
No stage gates on pointwise non-negativity. The gates are the
integrated weight (the sum rules), the peak positions and the
low-frequency behaviour; the negative side lobes are recorded.

## 11. Approximations and modes

### 11.1 FLEX (S7-S9)

*Scope.* The `cluster` table with the on-site `U` of `born2.md`: no
`V` bond, no Kanamori vertex, no Holstein term, single-orbital sites
alone (N5); rejected with
`RunError::Unsupported` on any other table or model.

*Definition.* With the full self-energies of `born2.md`, `gw.md`,
`tpp.md` and `tph.md` (each with its Hartree part) on the same `G`:

```text
Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH,
Phi^FLEX   = - 2 ( Phi_H + Phi^(2) ) + Phi^GW + Phi^TPP + Phi^TPH,
```

`Phi^FLEX` is a linear combination of Phi-derivable functionals, so
`Sigma^FLEX` is Phi-derivable: `N` and `E` are conserved as for the
second Born approximation, and the Hartree part is carried once
(`- 2 + 1 + 1 + 1 = 1`); the implementation assembles the Hartree block once from the density matrix and forms the two-time part as the weighted sum of the four two-time self-energies.

*Fixed-G orders.* With a spin-diagonal fixed input and a pure on-site
`U` (`gw.md` section 4, `tpp.md` and `tph.md` section 4):

| Order | `Sigma^FLEX - Sigma^H` | Reference |
|---|---|---|
| `U^2` | `Sigma^(2)` once | the second Born term |
| `U^3` | the pp chain `- i [ V (Phi V Phi) V ] G(b' a')(t', t)` and the ph chain `- i [ V (Phi V Phi) V ] G(a' b')(t, t')` | `tpp.md`, `tph.md` section 4 |
| `U^4` | the channel resummations with the weights `- 2, 1, 1, 1` | the ladders |

The two `U^3` terms are the only third-order 1PI self-energy diagrams
of the on-site Hubbard vertex: the `sigma` lines form the chain
`a -> b -> c` through the three vertices and the `-sigma` lines form a
3-cycle with two orientations, one per channel.

*Checks (S8, fixed `G0`, the free propagator; U -> U/2 -> U/4).* F1:
`Sigma^FLEX - Sigma^2B = O(U^3)` (local exponent 3). F2:
`Sigma^FLEX - Sigma^2B - ( Sigma^TPP - Sigma^2B ) - ( Sigma^TPH - Sigma^2B ) = Sigma^GW - Sigma^2B = O(U^4)`
(exponent 4). F3: the Hartree block equals that of the second Born
approximation bit for bit. F4: `U -> 0` returns the free propagator. The exponents are measured on inputs where the leading coefficient of the checked difference is nonzero (the dimer for F1 and F2).

*Acceptance (S9).* Atom and dimer against ED; `U -> 0`; the drift of
`N` and `E` not worse than the self-consistent 2B; a golden; the
existing goldens unchanged. The lattice FLEX is not delivered; S9B
audits it.

### 11.2 TOA (S15-S17)

*Scope.* The `cluster` table with the on-site `U` (no `V`, no
Kanamori, no Holstein) and the `lattice` table with the on-site `U`;
single-orbital sites alone on both (N5; a basis of several
single-orbital sites per cell is taken); rejected elsewhere.

*Definition.* The truncation of the Luttinger-Ward functional at the
third order:

```text
Sigma^TOA = Sigma^H + Sigma^(2) + Sigma^(3),
Sigma^(3) = the pp chain + the ph chain of section 11.1,
Phi^TOA   = Phi_H + Phi^(2) + Phi^(3).
```

`Phi^TOA` is Phi-derivable: `N` and `E` are conserved. The difference
`Sigma^FLEX - Sigma^TOA = O(U^4)` at a fixed `G`.

*Checks (S16).* `U -> 0` is the free propagator;
`Sigma^TOA - Sigma^2B = O(U^3)` (exponent 3); `Sigma^TOA` against
`Sigma^FLEX` agrees through `U^3` and differs at `U^4`; the Hartree
block equals that of the second Born approximation bit for bit.
Kanamori and Holstein are not supported.

*Acceptance (S17).* ED small systems, weak coupling, the comparison
with 2B/GW/FLEX, the drift, a golden.

### 11.3 Conserving one-shot (S10): cancelled

*S10A outcome.* The review of this document found the
frozen-commutator equation unsound, so S10 is cancelled by its own
decision rule and the current one-shot mode is kept unchanged.

*The equation that was examined.* With `G0` the free propagator and
`Sigma[G0]` the self-energy on the frozen input, the candidate was

```text
( i d_1 - h - Sigma^H [G0] ) G^B = 1 + [ Sigma_c[G0], G0 ]_*,
```

whose equal-time trace vanishes, so it promised the exact
conservation of the particle number.

*Why it is unsound.*

1. The source `C = [ Sigma_c[G0], G0 ]_*` is anti-Hermitian in the
   conjugate sense (`C^cc = - C`), so the one-sided solution
   `G_MF + G_MF * C` does not satisfy the conjugate relations of a
   contour Green's function in general, and the Dyson solvers of the
   library accept no such source.
2. The result differs from the current one-shot solution already at
   `O(U^2)` (the frozen commutator adds `- G_MF * G0 * Sigma_c`), so
   the common-order and `O(U^3)` statements do not hold.
3. The stationarity of the Matsubara components does not imply
   `[ Sigma_c^M (i omega_n), G0^M (i omega_n) ] = 0`, so the claim of
   a Hartree initial state fails as well.

No mode is added; `docs/theory/oneshot.md` and `PLAN.md` are
unchanged. The v2 index records S10 as cancelled at S10A.
## 12. Amendments

| Stage | Change | Reason |
|---|---|---|
| S0 | S10 cancelled at S10A; section 11.3 records the finding | review of the S0 contract |
| S0 | optical response as the two-time field response, `- i` Kubo prefactor, `[ G^R ]^dag` for `G^A`, the Drude row in the stationary limit only | review of the S0 contract |
| S0 | FDT: two-sided lesser window, joint fit over all blocks, identifiability error | review of the S0 contract |
| S0 | phonon: `window >= 2`, the symmetrized Bose integral, the Matsubara slot | review of the S0 contract |
| S0 | lattice double occupancy from the local density matrix; continuity by physical site | review of the S0 contract |
| S0 | `Phi^FLEX` subtracts `Phi_H` twice; the Hartree assembled once; exponents on inputs with a nonzero leading coefficient | review of the S0 contract |
| S0 | FDT: lesser sampled as `G^<(T + s, T - s)`, weight `2 h` at zero, fit over resolvable peaks | second review of the S0 contract |
| S0 | phonon: `p2_q` is the return of `momentum_fluctuation_matsubara`; zero-frequency integrand `A_D'(0) / beta` | second review of the S0 contract |
| S0 | optical: on-demand segment integral; Drude weight from the unwindowed static response, window applied to `sigma - D` | second review of the S0 contract |
| S0 | double occupancy per orbital; continuity sums the orbitals of both sites | second review of the S0 contract |
| S0 | FDT: every lesser element through `get_less`; scaled `a + b eps` fit with a trust region | third review of the S0 contract |
| S0 | continuity: the start-up rule of `gregory_integral` as implemented; acceptance by step refinement | third review of the S0 contract |
| S0 | optical: Drude weight as an Abel limit with convergence checks, row omitted when not converged; f-sum on the internal full grid | third review of the S0 contract |
| S0 | Drude row only with explicit tail and finite-`eta` error bounds; the f-sum check does not validate `D`; the frequency grid of section 3 stated explicitly (`pi / (nfft h)`, physical energies) | fourth review of the S0 contract |
| S4 | FDT: a peak enters the fit only when its occupation is resolved from 0 and 1 at the accuracy of the run (`min(n_n, 1 - n_n) > max(10 delta_N, 1e-12)`, `delta_N = run.drift_n`); `n_fit` counts the peaks of the fit | revision ordered by the owner on 2026-12-04 after S4: the saturated pole of a deep ring (`1 - n = e^{- 12.5}` against a propagation error of `1e-5`) entered the fit and the single informative peak returned a biased temperature (`T_eff = 0.2238`, `mu = - 0.206`) |
| N5 | FLEX and TOA: single-orbital sites alone. The constructors assert `n_orb() == 1` on the cluster and on the lattice; several orbitals per site are a configuration diagnostic on the line of `approximation`; a lattice basis of several single-orbital sites per cell stays accepted (the plan's `n_site_orbitals() == 1` would have rejected it) | N5 of the v3 plan, 2026-12-04 |
| W3 | `dos_t` and `quasiparticle` on the cluster and the Kanamori table (the cluster file `# t site eps height Z ReSigma ImSigma`, section 4.2); `dos_t` and `optical_conductivity` on several orbitals per site; the single-orbital condition kept by `tr_arpes` and by `quasiparticle` on the lattice-type models alone (the plan removed `quasiparticle` from it altogether; its lattice file has no orbital column) | W3 of the v3 plan, 2026-12-04 |
| W4 | `phonon_spectrum` takes an array of probe steps and writes `# t q omega A` (the golden `v2-phonon-spectrum-ring.txt` regenerated); new `phonon_fluctuation` (section 7.3), `energy_terms` (section 4.3) and `fdt_peaks.txt` (section 5.1); the `density.txt` of the phonon tables carries the k points (section 4.1) | W4 of the v3 plan, 2026-12-04 |
| W1 | `self_energy.txt` (`# t k omega ReSigma ImSigma`, `Sigma^inst + Sigma~^R_dyn`), the lattice-type models with a single orbital; the `ReSigma` column of `quasiparticle.txt` carries the instantaneous block, its `Z` keeps the frequency derivative of the two-time part (the free-ring golden is unchanged: the block vanishes at `U = 0`) | W1 of the v3 plan, 2026-12-04 |
| W2 | `tr_pes.txt` (`# t k omega I`), the probe-weighted correlation function of the lesser component, lattice-type models with a single orbital; `nfft >= 4 window + 2` and the frequency axis `2 pi k / (nfft h)` of the step | W2 of the v3 plan, 2026-12-04 |
| V2d | FDT: a probe step whose fit has no solution gets no row of `fdt.txt` and is named in the report (`run.fdt_failed = <probe steps>`); `fdt.txt` is left out when every probe step fails and `fdt_peaks.txt` is always written; the run succeeds with the code 0 (until 2026-12-07 it failed with `RunError::Observable`). S1-3, S1-5, S4-1b and S4-2 revised, S4-5 added | V2d of the v4 plan (2026-12-07): the failure of one probe step is not a failure of the run |
