# v2 S9 acceptance: the FLEX approximation of the cluster

Scope of the stage (S7-S9 of `.omo/plans/feynman-v2-observables.md`):
the fluctuation-exchange approximation of a Hubbard cluster,
`Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH` with the
Hartree term once (`src/sigma/flex.rs`, the theory is
`docs/theory/flex.md`), through the public API: the unit tests on a fixed
input (S8), the integration tests `tests/flex.rs` against the free
solution, the exact diagonalization, the self-consistent second Born
approximation and the golden standard of the quick profile (S9). The
sign of the ph chain that the definition freezes was settled against the
exact diagonalization before S8 (`tests/flex_sign.rs`).

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (`[profile.dev] opt-level = 3`),
`beta = 5`. The grids of the harness follow the active profile (the
quick profile `nt = 20`, `ntau = 24`, `h = 0.05`; the release profile
`nt = 40`, `ntau = 64`); the tables of the report and the weak-coupling
cases use the fixed grid of the quick profile and the solver order 4, so
that they do not depend on the profile. The Matsubara loop of every run
mixes with 0.5. The measured values are printed by the tests under
`--nocapture`; both profiles pass the same assertions (quick 503 passed
/ 0 failed / 18 ignored, release 503 / 0 / 18).

## 1. Unit tests on a fixed input (S8)

`src/sigma/flex.rs`, cases F1-F5 on a fixed spin-diagonal input of the
dimer (`docs/theory/flex.md`, section 6): F1 `Sigma^FLEX - Sigma^2B` is
of the third order, F2 the remainder equals `Sigma^GW - Sigma^2B` and
is of the fourth order, F3 the Hartree block equals that of the second
Born bit for bit, F4 `U -> 0` returns the free propagator exactly, F5
the term of each ladder after `U^3` is of the fourth order. They are
listed with their measured values in `docs/acceptance/v2-index.md`.

## 2. Integration tests: `tests/flex.rs`

| Case | Check | Measured | Threshold |
|---|---|---|---|
| Z | at `U = 0` (`mu = 0.7`, the orders 2 and 4) FLEX returns the free solution elementwise and agrees with ED: `G^M`, `rho^M` and the real-time densities | free solution: below `1e-15`; `G^M` and `rho^M`: `3.7e-12`; `n (t)`: `1.8e-4` (order 2), `5.3e-7` (order 4), the truncation error of the propagation | `1e-9` on the Matsubara axis; `1e-3` / `1e-5` in time |
| C | conservation after the quench (the dimer `U: 0 -> 2` at `mu = 1`, the atom `U: 0 -> 1.5` at `mu = 0.5`), `abs (dN) / N` and `abs (dE) / N` over the run, against the self-consistent second Born on the same grid; the order 2 against the order 4 | dimer, order 2: second Born `2.14e-4 / 3.63e-4`, FLEX `2.24e-4 / 2.87e-4`; order 4: `1.16e-6 / 2.18e-6`, FLEX `6.39e-6 / 7.98e-6`. Atom, order 2: `7.19e-5 / 9.45e-5`, FLEX `4.76e-5 / 5.97e-5`; order 4: `2.24e-7 / 2.80e-7`, FLEX `7.00e-8 / 7.58e-8` | FLEX below `5e-3`, within one order of magnitude of the second Born, and the order 4 below a tenth of the order 2 (measured `35 x` on the dimer, `680 x` on the atom) |
| S | spin symmetry on the quenched dimer and atom: the polarization of every site and the opposite-spin coherence at every step | polarization `1.9e-15` (dimer) and `0` (atom); coherence `0` | `1e-12` |
| W | the errors against the exact reference in the weak-coupling range, section 3 | see section 3 | see section 3 |
| E | the approximation-error tables against the exact real-time evolution (report only), section 4 | `docs/acceptance/approximation-error/v2/flex/` | - |
| G | the golden standard of the quick profile, the dimer quench `U: 0 -> 2` at `mu = 1`, the order 4: `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_00 (t, 0)`, `Im G^<_00 (t, t)` | `tests/golden/v2-flex-dimer-quench.txt` reproduced to `0`; the case converges on the grid of the release profile | `1e-12`; written by `write_golden_flex_dimer_quench` (ignored) |

The total double occupancy `d = E_U / U` of the error tables is the
interaction energy per coupling, the energy of the instantaneous and the
two-time self-energy of the run.

## 3. The weak-coupling range (case W)

An approximation exact through the `n`-th order of the self-energy is
exact through the `(n + 1)`-th power of `U` in a one-body observable.
FLEX carries the complete third order (the pp and the ph chain); the
second Born, GW, TPP and TPH each miss a part of it. The errors are the
largest absolute differences from the exact reference at the couplings
`u = 1/2, 1/4, 1/8`; the exponent is the local one,
`log2 (e (u) / e (u / 2))`, at `u = 1/4` and `u = 1/8`.

*The asymmetric dimer after the interaction quench* (asserted): the
site densities against the exact evolution, `U: 0 -> u` at `t = 0`, the
hopping `1`, the on-site energies `- 0.4` and `0.6`, `mu = 0.1`:

| `u` | second Born | GW | TPP | TPH | FLEX |
|---|---|---|---|---|---|
| `1/2` | `1.997e-3` | `1.905e-3` | `2.105e-3` | `7.204e-4` | `3.968e-4` |
| `1/4` | `2.310e-4` | `2.231e-4` | `2.752e-4` | `6.798e-5` | `1.982e-5` |
| `1/8` | `2.719e-5` | `2.663e-5` | `3.481e-5` | `7.379e-6` | `1.124e-6` |
| exponent | `3.11`, `3.09` | `3.09`, `3.07` | `2.93`, `2.98` | `3.41`, `3.20` | `4.32`, `4.14` |

The error of FLEX is of the fourth order, the one of the four other
approximations of the third order; the error of FLEX is below a quarter
of the one of the second Born at every coupling (measured `5 x`, `12 x`,
`24 x` below it). Thresholds: the quarter at every coupling; the
exponents of FLEX in `3.9 .. 5.0`, the ones of the others in
`2.7 .. 3.6`.

*The equilibrium kinetic energy of the half-filled dimer* (recorded):
the bond-order elements of the Matsubara density matrix against the
exact thermal state, at `mu = U / 2`:

| `u` | second Born | GW | TPP | TPH | FLEX |
|---|---|---|---|---|---|
| `1/2` | `4.560e-4` | `3.167e-4` | `3.027e-3` | `3.574e-3` | `1.845e-3` |
| `1/4` | `2.324e-5` | `2.733e-5` | `4.004e-4` | `4.537e-4` | `1.284e-4` |
| `1/8` | `2.321e-7` | `3.430e-6` | `5.040e-5` | `5.724e-5` | `9.825e-6` |
| exponent | `4.29`, `6.65` | `3.53`, `2.99` | `2.92`, `2.99` | `2.98`, `2.99` | `3.84`, `3.71` |

At exact half filling the third-order term of a particle-hole covariant
approximation vanishes: the second Born and FLEX (the transformation
maps the pp ladder onto the ph ladder, so the sum of the two is
covariant) gain the same order and their errors start at the fourth
one, with the larger coefficient for FLEX (its fourth order is the
channel resummation of the frozen definition, not the exact fourth
order). GW, TPP and TPH alone are not covariant and keep their
third-order error. The advantage of FLEX over the second Born in a
one-body observable therefore vanishes at exact half filling.

*The total double occupancy after the quench* (recorded), a two-body
observable (`d = E_U / U`, one power of `U` below the one-body
observables), the dimer at `mu = 1`:

| `u` | second Born | FLEX |
|---|---|---|
| `1/2` | `1.625e-4` | `1.547e-3` |
| `1/4` | `2.104e-5` | `2.000e-4` |
| `1/8` | `5.525e-6` | `2.807e-5` |
| exponent | `2.95`, `1.93` | `2.95`, `2.83` |

The interaction energy of FLEX is exact through the fourth order only
in the sense of the functional of the frozen definition, and its
residual in `d` is about ten times the one of the second Born at every
coupling recorded here: the third-order exactness of the self-energy
does not make the double occupancy of FLEX more accurate than the one
of the second Born in this range.

## 4. The approximation-error tables (case E, report only)

`docs/acceptance/approximation-error/v2/flex/`: `dimer-quench.txt`
(`U: 0 -> 2` at `mu = 1`), `atom-quench.txt` (`U: 0 -> 1.5` at
`mu = 0.5`), `dimer-equilibrium-vs-U.txt` (`mu = 1`) and
`weak-coupling.txt` (the tables of section 3).

- Dimer quench: the largest error of the site densities is `9.6e-6`
  (the density per site stays at one by the symmetry of the quench); the
  one of the total double occupancy is `6.2e-2`, at `t = 1`
  (`1.0007` against `1.0630`). The same quantity of the earlier
  approximations: second Born `1.8e-2`, GW `3.5e-2`, TPP `3.8e-2`, TPH
  `7.5e-2`.
- Atom quench: the total density and the double occupancy stay at their
  exact values to `1.3e-7` and `9.3e-8` (the total density is conserved
  by every conserving approximation after an interaction quench of the
  isolated atom; it carries no perturbative signal).
- The equilibrium dimer at `mu = 1`, the total double occupancy against
  the exact thermal state:

| `U` | exact | second Born | GW | TPP | TPH | FLEX |
|---|---|---|---|---|---|---|
| `0.5` | `0.6516` | `0.6494` | `0.6480` | `0.6582` | `0.6401` | `0.6473` |
| `1` | `0.4454` | `0.4556` | `0.4412` | `0.4801` | `0.4056` | `0.4133` |
| `2` | `0.2765` | `0.3189` | `0.2542` | `0.3746` | `0.1917` | `0.1883` |
| `3` | `0.1936` | `0.2590` | `0.1617` | `0.3290` | `0.1031` | `0.0960` |

The densities of the same table: `2.3706 / 2.1035 / 2.0000 / 1.9836`
against `2.3693 / 2.1075 / 2.0000 / 1.9871`. The table is half filled
at `mu = 1` only at `U = 2`.

## 5. Findings

- FLEX is exact through the third order of the self-energy, and a
  one-body observable shows it: on the asymmetric dimer the error of
  FLEX is of the fourth order against the third order of the second
  Born, GW, TPP and TPH, and `5 x` to `24 x` below the one of the second
  Born (section 3).
- The advantage is limited to that order. At exact half filling the
  second Born has the same order; the interaction energy (the double
  occupancy) of FLEX is less accurate than the one of the second Born in
  the weak-coupling range recorded here; and from `U = 2` on FLEX
  underestimates the double occupancy like the ph ladder (`- 32 %` at
  `U = 2`, `- 50 %` at `U = 3` in equilibrium, against `+ 15 %` for the
  second Born), the finding of the ladders on the Kanamori atom (P8)
  repeated.
- The fourth order of the frozen definition carries the ph ring
  twice: on a spin-symmetric input the `U^4` term of GW equals the one
  of the ph ladder with the same sign (`src/sigma/flex.rs`, case F6,
  added after the review of the S9B audit). It is the origin of the
  large fourth-order coefficient of FLEX in the tables of section 3.
- FLEX is conservative: the drifts of the particle number and of the
  energy are the truncation error of the propagation, of the order of
  the ones of the second Born (case C); at the order 4 on the dimer they
  are `5.5 x` the ones of the second Born (`6.4e-6` against `1.2e-6`),
  on the atom three times below them.
- The existing goldens and examples are unchanged by S9 (the gates of
  the stage); the example `configs/cluster-flex.toml` is the one of S8.
