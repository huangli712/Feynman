# P14 acceptance case table: the spectral function and the bond current

Scope of the stage (PLAN.md, P14): the time-resolved spectral function
`A_ij (k, omega; t_avg)` by the Wigner transform and the windowed
Fourier transform (`src/observables/spectrum.rs`), the phonon spectral
function on the same module, and the bond current of a real-space
cluster (`src/observables/bond.rs`; the name `current.rs` of the plan
collides with the function `current` of the lattice observables); the
cases of `tests/spectrum.rs` (`docs/theory/spectrum.md`).

Environment of the numbers: KadanoffBaym `9ba596d` (clean tree); the
quick profile is the debug build, the release profile the release build;
the cases use their own grids (the spectrum grid of `nt = 100` steps of
`0.05`, the solver order 4; the bond current of `nt = 40` steps), so the
measured values are the same in both profiles to the printed digits. The
machine shares its memory and cores with other processes. The measured
values are printed by the tests under `--nocapture`.

Conventions (`docs/theory/spectrum.md`): the average step `T`, the
relative time `tau_s = 2 s h`, the one-sided Hann window of the
half-length `S`, the half weight at `tau = 0`, the padded length `N`,
the frequencies `omega_k = pi k / (N h)` with the spacing
`pi / (N h)`, `A = i ( G~ - G~^dag ) / (2 pi)`; the spectrum grid is
`T = 50`, `S = 40`, `N = 256` (the spacing `0.2454`, the resolution
`2 pi / (2 S h) = 1.57`).

## 1. Unit tests: `src/observables/spectrum.rs` and `src/observables/bond.rs`

The retarded component of the Green's function is filled with the
closed form of a non-interacting propagator, no solve is run.

| Case | Check | Measured | Threshold |
|---|---|---|---|
| U1 | one eigenmode `eps = 1.3` (`nt = 100`, `S = 40`, `N = 256`): the peak of `A` lies at `omega = eps` within half a frequency spacing; the sum rule `int A d omega = 1` | peak `1.2272` (the error `0.073`), sum rule `1.000e0` | half a spacing (`0.123`), `1e-6` |
| U2 | the dimer `t = 1` (`eps = +-1`; `nt = 200`, `S = 90`, `N = 512`): the eigenbasis spectrum has one peak per eigenvalue with the weight 1; the local spectrum `A_00` has both peaks with the weight `1 / 2`; the off-diagonal element is half the difference of the eigenbasis spectra | peaks `-0.9817` / `0.9817` (the error `0.018`), weights `1.0000` / `1.0000`, local `0.4994` / `0.4994`, off-diagonal consistency `1.1e-16` | half a spacing, `1e-6`, `1e-2`, `1e-12` |
| U3 | the free phonon `Omega = 1` (`D0^R (tau) = - 2 sin Omega tau`): the zeroth moment `0`, the first moment `2 Omega` | `1.2e-16`, `1.999992` | `1e-12`, `1e-4` |
| B1 | `src/observables/bond.rs`: the bond current is `2 Im [ t rho ]` per spin, antisymmetric, zero for a real density matrix or a zero hopping | `0.0` on the checks | `1e-15` |

## 2. Integration tests: `tests/spectrum.rs`

| Case | Configuration | Check | Measured | Threshold |
|---|---|---|---|---|
| S1 | the free atom `eps = 1` at `mu = 0` (Hartree-Fock, `U = 0`), the spectrum grid | the peak of the site at `omega = 1` within half a spacing, the sum rule | peak `0.9817` (the error `0.018`), sum rule `1.000e0` | half a spacing (`0.123`), `1e-6` |
| S2 | the free dimer `t = 2` (`eps = +-2`) at `mu = 0`, the spectrum grid | the local spectrum has two peaks at `+-2` with the weight `1 / 2` each; the eigenbasis spectra have the weight 1; the sum rule | peaks `-1.9635` / `1.9635` (the error `0.037`), weights `0.498238` / `0.498239`, eigenbasis `1.0000` / `1.0000`, sum rule `1.000e0` | half a spacing, `1e-2`, `1e-6`, `1e-6` |
| S3 | the golden standards: the spectrum of the dimer of S2 (`omega`, `A_00`, `A_11`, `A_01` every fourth frequency of the positive half) and of the Migdal phonon of the ring of `N = 4` (`g = 0.3`, `Omega = 1`) on the spectrum grid | `tests/golden/p14-spectrum-dimer.txt`, `tests/golden/p14-spectrum-phonon.txt` (quick-profile numbers) | reproduced to `0.0` | `1e-12` |
| S4 | the dimer at half filling with the quench `eps_0: 0 -> 0.5`, `U = 0` (second Born, `nt = 40`, order 4): the integrated current into the site `0` against the density change of the run and of the exact evolution | the exact diagonalization | `3.597e-8` against the run, `6.760e-8` against the exact | `1e-6`, `1e-4` |
| S5 | the same dimer with `U = 2`: the continuity equation (the integrated current against the density change of the run), and the error curve against the exact density change (report) | report | `9.776e-6` (the truncation error of the correlated propagation), `4.059e-2` against the exact | `2e-5` |

## 3. The error curve

The error curve of the integrated bond current of S4 and S5 is written
under `docs/acceptance/approximation-error/p14/` (`dimer-eps-quench-u0.txt`,
`dimer-eps-quench-u2.txt`; report only).

## 4. Notes

- The sum rule holds exactly on the full frequency grid by the
  construction of the transform (the half weight at `tau = 0` and the
  equal-time value `G^R (t, t) = - i`); the cases check the factors of
  the transform.
- The resolution of the spectrum is that of the window,
  `2 pi / (2 S h)`: the peaks lie within half a frequency spacing of
  their eigenvalues, and the weight of a peak of the local spectrum
  leaks `2e-3` into the other half of the grid at the separation `4` of
  S2.
- The density matrix of the library is `rho_ij = < c^dag_j c_i >`, so
  `2 Im [ h_ij rho_ij ]` is the current from `i` into `j`: the probe of
  the first run of S4 showed the integrated current equal to the
  density change up to the sign, and the direction of the convention
  was corrected.
- A cluster with an inversion symmetry has no bond current; the cases
  break it with the quench of an on-site energy.
- The free dimer at `U = 0`: the densities of the run and of the exact
  evolution agree to the printed digits, and the integrated current to
  `7e-8`.
