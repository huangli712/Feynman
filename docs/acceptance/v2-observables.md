# v2 S1-S6, S11, S12 acceptance: the observables

Scope of the stage (S1-S6, S11 and S12 of
`.omo/plans/feynman-v2-observables.md`): the `[observables]` table (S1)
and the observables of the v2 contract
(`docs/acceptance/v2-contracts.md`, sections 2-7): the first-tier
densities (S2), the spectral function and the quasiparticle weight (S3),
the FDT effective temperature and the continuity residual (S4), the
time-resolved spectral function (S5) and density of states (S6), the
phonon occupation (S11) and the phonon spectrum (S12), through the
binary and the public API: `tests/observables.rs` (S1-S4, S11, S12),
`tests/tr_arpes.rs` (S5, S6) and `tests/examples.rs`. The optical
conductivity (S13, S14) has its own document,
`docs/acceptance/v2-optical.md`. The definitions (columns, windows,
conventions) are frozen in the contract; this document collects the case
tables, the same numbers as the rows of `docs/acceptance/v2-index.md`,
section 1.

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (`[profile.dev] opt-level = 3`),
the grid of the quick profile (`nt = 20`, `ntau = 24`, `h = 0.05`,
`beta = 5`) unless a case states otherwise. The measured values are
printed by the tests under `--nocapture`; both profiles pass the same
assertions (quick 544 passed / 0 failed / 22 ignored, release 544 / 0 /
22, the final counts of v2).

## 1. The `[observables]` table (S1)

The table is absent by default; nothing is enabled then and the output
is byte for byte the one without it (S1-1). `list` carries the names in
the order of the files written; the names are `spin_density`,
`double_occupancy`, `momentum_density`, `continuity`, `ldos`, `dos`,
`quasiparticle`, `fdt_temperature`, `tr_arpes`, `dos_t`,
`phonon_occupation`, `phonon_spectrum` and `optical_conductivity`. The
spectroscopic observables (from `ldos` on, except `phonon_occupation`)
take a sub-table `[observables.<name>]` with the probe steps `t` (one
step, or an array for `fdt_temperature`, `tr_arpes`, `dos_t` and
`optical_conductivity`), the half-length `window` of the Wigner window,
the even padded length `nfft` and the optional cutoff `omega_max`;
`tr_arpes` selects its k points with `k` (every k point when absent).
The ranges that depend on the grid and on the model
(`window <= t <= nt - window`, `k < nk`, the support of the model, the
single-orbital condition of the momentum-resolved spectra, the presence
of the phonons) are checked on the effective instance after the presets
are merged, with the key path and the line of the diagnostic.

| Case | Check | Measured | Threshold |
|---|---|---|---|
| unit | `src/config/observables.rs`: the names round trip and the parameters are read; the summary lists the names and their parameters; an unknown name, a duplicate and an orphan sub-table are diagnostics; a missing sub-table and a missing list; the parameter errors; the support of the models; the empty list | 7 tests | - |
| S1-1 | an empty `list` writes no table and the standard files are byte for byte those of a run without the table | every file of a cluster, a lattice and a Holstein example | identical |
| S1-2 | the diagnostics carry their key path and line: an unknown name (`flux`), an observable of another model (`continuity` on the lattice: not defined for the lattice table), a missing sub-table, a probe step outside the window (`t = 30` on a grid of `nt = 20`, `window = 4`: expected an integer in `4..=16`) | the binary exits with the code 1 and the exact lines on stderr | exact |
| S1-3 | an observable that cannot be evaluated fails the run after the files of the model: the FDT of a ring of one cell (a single pole at `mu = - 2`) at the probe step `10` is not identifiable; the observables before it in the list are written, it writes nothing, the run stops there (revised on 2026-12-04; until S14 the case took the then unimplemented `optical_conductivity`) | the model files and `spin_density.txt` exist, no `fdt.txt`, no `dos.txt` | the error text; exit 3 (S1-5) |
| S1-4 | a profile replaces the list and carries the sub-table; the summary lists the merged observables and their parameters | `[profile.release.observables]` with `ldos` (`t = 10`, `window = 4`, `nfft = 64`) | exact |
| S1-5 | the `--dry-run` summary prints the enabled observables and their parameters (the k points of `tr_arpes` included); a run with an observable that cannot be evaluated exits with the code 3 | the summary lines; the exit code | exact |

## 2. The files

| name | file | columns | written for |
|---|---|---|---|
| `spin_density` | `spin_density.txt` | a cluster: `t site orb spin n`; a lattice-type model: `t spin n` (the cell, the k sum) | every model |
| `double_occupancy` | `double_occupancy.txt` | `t d`: the Wick double occupancy `sum_a n_aup n_adown` of a site-orbital (cluster) or of the cell | every model but Holstein |
| `momentum_density` | `momentum_density.txt` | `t k spin n` | the lattice-type models |
| `continuity` | `continuity.txt` | `t site residual`: the residual of the continuity equation with the Gregory weights of the run | a cluster, a Kanamori cluster |
| `ldos` | `ldos.txt` | a cluster: `omega site orb A`; a lattice-type model: `omega orb A` (the k average) | every model |
| `dos` | `dos.txt` | `omega A` (the trace) | every model |
| `quasiparticle` | `quasiparticle.txt` | a lattice-type model: `t k spin Z ReSigma ImSigma` at the spectral peak of the block; a cluster: `t site eps height Z ReSigma ImSigma`, one row per site-orbital at the peak of the spin sum of its local spectrum; the self-energy with its instantaneous block since W1, `Z` from the frequency derivative of the two-time part | the lattice-type models with a single orbital; a cluster, a Kanamori cluster (W3) |
| `fdt_temperature` | `fdt.txt`, `fdt_peaks.txt` | `t T_eff mu n_fit`: the effective temperature and the chemical potential of the lesser component through the FDT; `t eps height occupation`: the peaks of the spectra of every probe step with the occupation there (W4) | every model |
| `tr_arpes` | `tr_arpes.txt` | `t k omega A`: the time-resolved spectral function (the retarded spectrum, not a photoemission intensity) | the lattice-type models, a single orbital |
| `self_energy` | `self_energy.txt` | `t k omega ReSigma ImSigma`: the retarded self-energy per k point, the instantaneous block (the Hartree-Fock block, the phonon field `g x` included) and the Wigner transform of the two-time part (W1) | the lattice-type models, a single orbital |
| `tr_pes` | `tr_pes.txt` | `t k omega I`: the photoemission intensity per k point, the probe-weighted correlation function of the lesser component with the Hann probe envelope of the window; its frequency integral is the probe-weighted mean of `n_k (t)` (W2) | the lattice-type models, a single orbital |
| `dos_t` | `dos_t.txt` | `t omega A`: its k sum (the trace of the spectrum, several orbitals per site included; the trace of the dense block on a cluster, W3) | every model (W3) |
| `phonon_occupation` | `phonon_occupation.txt` | `t q n_ph`: the fluctuating part of the phonon number of the mode | Holstein, Hubbard-Holstein |
| `phonon_spectrum` | `phonon_spectrum.txt` | `t q omega A`: the spectral function of the phonon propagator `D_q` at every probe step (W4: the probe steps are an array and the time is a column) | Holstein, Hubbard-Holstein |
| `phonon_fluctuation` | `phonon_fluctuation.txt` | `t q x2 p2`: the second moments of every mode, whose `phonon_number` is `n_ph (q)` (W4) | Holstein, Hubbard-Holstein |
| `optical_conductivity` | `optical_conductivity.txt` | `t axis omega ReSigma ImSigma` (`t omega ReSigma ImSigma` before V11) | the lattice-type models, several orbitals per site included since W3; a cluster or a Kanamori table since V11 (`docs/acceptance/v2-optical.md`, section 5) |
| `energy_terms` | `kinetic_site.txt`, `kinetic_k.txt`, `energy_split.txt` | `t site e_kin` (a cluster), `t k e_kin` (a lattice-type model), `t e_h e_corr`: the kinetic energy per site or per k point and the split of the potential energy (`docs/acceptance/v2-contracts.md`, section 4.3; W4) | every model but Holstein |

Every file is written by the table writer of `feynman::output` (`#`
header, 17 significant digits, the atomic rename) after the model files
of the run.

## 3. The first-tier densities (S2)

| Case | Check | Measured | Threshold |
|---|---|---|---|
| S2-1 | the spin sum of `spin_density.txt` and the k sum of `momentum_density.txt` equal the cell density `n_cell` of `density.txt` of the same run at every step; the double occupancy at `U = 0` is the Wick product of the two spin densities | `1e-12`; `1e-12` | `1e-12`; `1e-12` |
| S2-2 | the free limit: `n (k)` is the Fermi function of `eps_k - mu` and stays constant in time | the ring (`t = - 0.5`, `mu = 0`, `beta = 5`): `1.045e-5`; its change in time `1.628e-5` (the quadrature and propagation level of the grid, the size of `drift_n` of the run) | `1e-4`; `1e-4` |
| S2-3 | the goldens of the ring are reproduced | `v2-spin-density-ring.txt`, `v2-double-occupancy-ring.txt`, `v2-momentum-density-ring.txt` | `1e-12` |
| S2-5 | revision of 2026-12-04: `density.txt` of a cluster carries the density of a site-orbital summed over its spins; until that date it carried the spin-up component of the site-orbital (the two agree on every symmetric example). The asymmetric free dimer (`onsite = - 0.5 / + 0.5`, `t = 1`, `mu = 0`): `n0 = 1.4438858797`, `n1 = 0.5561141203` against the analytic densities (`3.7e-12`) and against the spin sum of `spin_density.txt` at every step (`0.0`) | see left | `1e-6` on the densities; `1e-15` on the spin sum |

The dimer densities against ED are the cases of `tests/cluster.rs` (the
same quantity, not repeated).

## 4. The spectral function and the quasiparticle weight (S3)

| Case | Check | Measured | Threshold |
|---|---|---|---|
| unit | `src/observables/spectrum.rs`: the windowed padded transform shared by the one-sided and the two-sided Wigner transforms (`padded_transform`); `src/observables/ldos.rs`; `src/observables/quasiparticle.rs` | 33 tests; the p14 goldens of `tests/spectrum.rs` reproduced to `0` after the split | - |
| S3-1 | the sum rule of `ldos.txt` and `dos.txt`: `sum A domega` per orbital (the spin sum), and the first moment | `2.000000`; `- 0.999881` against the band average `- 1` | `1e-6`; `0.1` |
| S3-2 | the free ring (100 steps, `T = 50`, `S = 40`, `N = 256`): `ldos.txt` peaks at `eps_k - mu`; `Z = 1`, `ReSigma = ImSigma = 0` exactly | peaks at `- 2.4544` and `1.4726` against `- 2.5` and `1.5`, the grid points nearest to them (the spacing `0.2454`) | within one spacing; exact |
| S3-3 | the free dimer: the local spectrum of a site peaks at `+- 2` with the weight `2` per site | `+- 1.9635` (the nearest grid points), `2.000000` | within one spacing; `1e-6` |
| S3-4 | the goldens of the ring are reproduced | `v2-ldos-ring.txt`, `v2-dos-ring.txt`, `v2-quasiparticle-ring.txt` | `1e-12` |

The interacting dimer spectrum against ED stays in `tests/spectrum.rs`
(P14); `Z` of an interacting case is not compared with ED (the
derivative of the self-energy at the peak is a property of the
approximation, not a sum rule).

## 5. The FDT effective temperature and the continuity residual (S4)

| Case | Check | Measured | Threshold |
|---|---|---|---|
| unit | `src/observables/diagnostics.rs`: the Fermi fit returns `T = 0.3`, `mu = 0.2` from two starting points (`1e-12`); an inverted occupation gives a negative `T_eff` (`- 0.4`); the analytic dimer residual at `h`, `h / 2`, `h / 4` is `7.8e-9`, `1.2e-10`, `1.9e-12`; the site current equals `bond_current_site`; the saturated peaks are left out | 7 tests | - |
| S4-1 | the free ring with the poles at `+- 0.5` (`t = - 0.25`, `mu = 0`, `beta = 5`) recovers the temperature at both probe steps | `T_eff = 0.19635` (the `0.0037` bias is the peak energy read on the grid), `mu = - 3e-9`, four peaks | `1e-2` on `T_eff`; `1e-2` on `mu` |
| S4-1b | revision of 2026-12-04: a peak enters the fit only when `min (n, 1 - n)` exceeds ten times the particle-number drift of the run (the accuracy of an occupation). The ring with a pole at `- 2.5` (`1 - n = e^{- 12.5}`; `drift_n = 1.08e-4` on this grid) has no resolvable peak: the run fails and the diagnostic names the probe step | until that date the saturated pole entered the fit and returned `T_eff = 0.2238`, `mu = - 0.206` | exit 3 |
| S4-2 | a single pole (the atom) makes the fit unidentifiable: the run fails and the diagnostic names the probe step | `50` | exit 3 |
| S4-3 | the orientation of the current: the quenched free dimer (the site energies swapped at `t = 0`) loses `0.464007` particles on the site `0` in the run and in the exact evolution; the continuity residual at the quench and the residual of the undriven dimer | `8.9e-8` apart; the residual `7.4e-8` (the quench), `1.484e-7` (no drive), the propagation error of the grid | the loss against ED `1e-3`; the residual below `1e-2` of the loss; the undriven residual `1e-6` |
| S4-4 | the goldens are reproduced | `v2-fdt-ring.txt`, `v2-continuity-dimer.txt` | `1e-12` |

## 6. The time-resolved spectra (S5, S6)

| Case | Check | Measured | Threshold |
|---|---|---|---|
| unit | `src/observables/tr_arpes.rs`: `tr_arpes_rows`, `dos_t_rows` | 4 tests | - |
| S5-1 | the free ring with the poles at `- 0.5` and `+ 0.5` (`t = - 0.25`): `A (k, omega, t)` peaks at `eps_k - mu` at both probe steps; the sum rule per k point | `- 0.4909` and `+ 0.4909`, the grid points nearest to them (the spacing `0.2454`); `2.000000` | within one spacing; `1e-6` |
| S5-2 | `k` selects the k points of the file | the four selected points, `512` rows | exact |
| S5-3 | the doubling of the window leaves the peaks at the same grid points | `S = 20` and `S = 40` | within one spacing |
| S5-4 | thread equivalence: one and four threads write byte for byte the same file | identical | identical |
| S5-5 | the golden is reproduced | `v2-tr-arpes-ring.txt` | `1e-12` |
| S6-1 | `dos_t.txt` equals `sum_k w_k A (k, omega, t)` of the `tr_arpes.txt` of the same run at every frequency | `1.1e-16` | `1e-14` |
| S6-2 | the free limit: the k-summed spectrum is the window kernel centered at the two poles, at every frequency; the sum rule | `6.9e-10`; `2.000000` (the two poles are below the resolution of the standard window: the sum has one maximum at the zero) | `1e-5`; `1e-6` |
| S6-3, S6-4 | thread equivalence; the golden | byte for byte; `v2-dos-t-ring.txt` | identical; `1e-12` |

## 7. The phonon observables (S11, S12)

| Case | Check | Measured | Threshold |
|---|---|---|---|
| unit | `src/observables/phonon.rs`: `mode_occupation`, `mode_occupation_matsubara`, `cell_occupation` (U11: the Matsubara slot `3.0e-5`, the second derivative on the Matsubara axis); `src/observables/phonon_spectrum.rs`: `spectrum_occupation`, the symmetrized Bose integral (U1-U4) | 7 tests | - |
| S11-1 | the free limit: the dispersive phonons of the ring (`Omega_q` = 1.2, 1.0, 0.8, 1.0, `beta = 5`) carry the Bose occupation at every step | `1.95e-6` (the propagation error of the grid) | `1e-5` |
| S11-2 | after the Migdal quench `g: 0.2 -> 0.4` the cell phonon number of `phonon.txt` equals the coherent part `(x^2 + p^2) / 4` plus `sum_q w_q n_ph (q)` of the file at every step; the golden | `1.1e-16`; `v2-phonon-occupation-ring.txt` | `1e-15`; `1e-12` |
| S11-3 | the same decomposition in the Hubbard-Holstein run | `1.1e-16` | `1e-15` |
| S12-1 | the free limit on the standard window (`S = 40`) and on the doubled one (`S = 90`): the peak of every mode, the mirror symmetry, the moments, the Bose integral | peaks within one spacing on the standard window (`1.8e-1` against `2.5e-1`: the main lobe of the window is six spacings wide and the tail of the negative delta pushes the peak of the softest mode to the next grid point) and at the nearest grid point on the doubled one (`5.9e-2` against half a spacing `6.1e-2`); the mirror `0.0`; the zeroth moment `3.1e-16`, the first moment `2 Omega_q` to `1.5e-6` (`1.4e-5` on the standard window); the Bose integral against the occupation misses `n_B (Omega_q)` by the window truncation, `7.5e-2 / 8.9e-2 / 9.9e-2` on the standard window and `1.1e-2 / 1.3e-2 / 4.5e-2` on the doubled one (it falls for every mode when the window doubles: the main lobe crosses `omega = 0`, where the Bose factor changes sign) | one spacing; half a spacing; `1e-12`; `1e-12`; `1e-5`; falling for every mode |
| S12-2 | the stationary Migdal run on the doubled window: the Bose integral against `n_ph (q)` of the run, recorded; the golden | `1.05e-2`, `1.70e-2`, `5.07e-2`, `1.70e-2` (the size of the free truncation of the same window); `v2-phonon-spectrum-ring.txt` | `0.06`; `1e-12` |

The phonon propagators are read through the read-only accessors of the
Migdal approximation (`phonon_at`, `fluctuation_at`); the approximation
itself is unchanged.

## 8. The examples

| config | run | `N^M` | quick preset: \|dN\|/N, \|dE\|/N (time, debug) |
|---|---|---|---|
| `lattice-observables.toml` | the quench `U: 0 -> 2` of the 4 x 4 square lattice at `mu = 0`, second Born, with `spin_density`, `double_occupancy` and `momentum_density` | `1.0` per cell | `3.2e-5`, `6.1e-5` (0.2 s) |
| `lattice-quasiparticle.toml` | the same quench with `ldos`, `dos` and `quasiparticle` at `T = 10` (`window = 8`, `nfft = 64`) | `1.0` per cell | `3.2e-5`, `6.1e-5` (0.2 s) |
| `lattice-tr-arpes.toml` | the same quench with `tr_arpes` at `T = 5` and `10` (`window = 4`, `nfft = 64`, four k points: 512 rows) | `1.0` per cell | `3.2e-5`, `6.1e-5` (0.2 s) |
| `lattice-optical.toml` | the same quench with `optical_conductivity` at `T = 8` and `12` (`window = 8`, `nfft = 256`: 256 rows) | `1.0` per cell | `3.2e-5`, `6.1e-5` (`docs/acceptance/v2-optical.md`) |
| `holstein-observables.toml` | the ring of four sites at `mu = 1` with dispersive phonons, the quench `g: 0.2 -> 0.4`, Migdal, with `phonon_occupation` and `phonon_spectrum` at `t = 10` (`window = 8`, `nfft = 128`: 512 rows) | `1.5009530053` | `1.5e-5`, `3.2e-5` (0.1 s) |

`tests/examples.rs` runs the five of them with the binary in both test
profiles (the quick preset) and checks the exit code, the summary, the
file lists and their lengths, `N^M` and the drifts against the
thresholds of `tests/examples.rs`.

## 9. Findings

- The default output is unchanged: without `[observables]` every file
  of every example is byte for byte the one of v1, and every golden of
  v1 is reproduced (the gates of the stages).
- The one change of an existing file is the correction of the cluster
  `density.txt` (S2-5, 2026-12-04): a site-orbital density summed over
  its spins instead of its spin-up component. No golden covered the
  column and the symmetric examples do not change.
- The FDT fit is meaningful for resolvable, unsaturated peaks only; the
  accuracy gate of S4-1b (ten times the particle-number drift of the
  run) turns a saturated or single-pole case into a diagnostic of the
  probe step instead of a temperature off by ten percent.
- The finite Wigner window truncates the spectra: the phonon Bose
  integral misses the occupation by the truncation of the window (S12),
  and the peaks of a broad main lobe sit on the nearest grid point only
  when the window resolves them. The acceptance checks the integrated
  weights and the peak positions, never pointwise positivity.
