# v2 S16-S17 acceptance: the third-order approximation

Scope of the stage (S15-S17 of `.omo/plans/feynman-v2-observables.md`):
the third-order approximation (TOA) of the Hubbard cluster and lattice,
`Sigma^TOA = Sigma^H + Sigma^(2) + Sigma^(3)_pp + Sigma^(3)_ph` (the
second Born plus the two third-order chains of the ladders,
`docs/theory/toa.md`), in `src/sigma/toa.rs` (the cluster) and
`src/sigma/kpoint_toa.rs` (the lattice), through the public API: the unit
tests on a fixed input and the lattice against the cluster (S16), the
integration tests of `tests/toa.rs` against the free solution, the exact
diagonalization, FLEX, the self-consistent second Born approximation and
the golden standard of the quick profile (S17). The signs of the two
chains were settled against the exact diagonalization before S8
(`tests/flex_sign.rs`, `docs/theory/flex.md`, reviewer point 6).

Environment of the numbers below: KadanoffBaym `9ba596d` (clean tree),
the debug profile of the quick gate (`[profile.dev] opt-level = 3`),
`beta = 5`. The grids of the harness follow the active profile (the
quick profile `nt = 20`, `ntau = 24`, `h = 0.05`; the release profile
`nt = 40`, `ntau = 64`); the tables of the report, the weak-coupling
cases and the third-order case of the atom use fixed grids (the one of
the quick profile, the solver order 4; `ntau = 48` for the atom), so that
they do not depend on the profile. The Matsubara loop of every run mixes
with 0.5. The measured values are printed by the tests under
`--nocapture`; both profiles pass the same assertions (quick 544 passed
/ 0 failed / 22 ignored, release 544 / 0 / 22).

## 1. Unit tests on a fixed input and the lattice (S16)

`src/sigma/toa.rs`, cases T1-T5a on a fixed spin-diagonal input of the
dimer (`docs/theory/toa.md`, section 9): T1 no self-energy at `U = 0`,
T2 `TOA - 2B` is of the third order and `TOA - TPP - TPH + 2B` of the
fourth, T3 `FLEX - TOA` is of the fourth order, T4 the Hartree block and
`h_eff` equal those of the second Born bit for bit, T5a the third-order
term scales with the cube of the couplings. `tests/toa.rs`, cases L1-L3:
the k-space TOA equals the cluster TOA after the Fourier transform on the
rings of `N = 2`, `3`, `4` sites (to `1.3e-15` in `G`) and on a lattice
with a two-site basis (the cell of two site-orbitals: `1.2e-15`), and at
a fixed input its third order is the one of the momentum-space ladders.
They are listed with their measured values in
`docs/acceptance/v2-index.md`.

## 2. Integration tests: `tests/toa.rs`

| Case | Check | Measured | Threshold |
|---|---|---|---|
| Z | at `U = 0` (`mu = 0.7`, the orders 2 and 4) TOA returns the free solution elementwise and agrees with ED: `G^M`, `rho^M` and the real-time densities | free solution: below `1e-15`; `G^M` and `rho^M`: `3.7e-12`; `n (t)`: `1.8e-4` (order 2), `5.3e-7` (order 4), the truncation error of the propagation | `1e-9` on the Matsubara axis; `1e-3` / `1e-5` in time |
| E1 | the third order against ED on the atom away from half filling, section 3 | residual `0.160` and `0.048` of the pair (`eps = - 0.3`), `0.051` and `0.018` (`eps = + 0.3`) | below `0.3` of the pair at `u0 = 0.2` and `0.15` at `u0 = 0.1`; shrinking by at least `20 x` with the base halved (measured `45 x`, `23 x`) |
| E2 | the errors against the exact reference in the weak-coupling range, section 4 | see section 4 | exponents of TOA in `3.5 .. 5.0`, of the second Born, GW, TPP and TPH in `2.7 .. 3.6` |
| F | the difference from FLEX on the asymmetric dimer, section 5 | `1.099e-4`, `5.677e-6`, `3.226e-7`; exponents `4.28`, `4.14` | exponents in `3.5 .. 5.0` |
| C | conservation after the quench (the dimer `U: 0 -> 2` at `mu = 1`, the atom `U: 0 -> 1.5` at `mu = 0.5`), `abs (dN) / N` and `abs (dE) / N` over the run, against the self-consistent second Born on the same grid; the order 2 against the order 4 | dimer, order 2: second Born `2.14e-4 / 3.63e-4`, TOA `1.92e-4 / 2.39e-4`; order 4: `1.16e-6 / 2.18e-6`, TOA `7.90e-7 / 1.16e-6`. Atom, order 2: `7.19e-5 / 9.45e-5`, TOA `3.98e-5 / 4.62e-5`; order 4: `2.24e-7 / 2.80e-7`, TOA `9.32e-8 / 1.61e-7` | TOA below `5e-3`, within one order of magnitude of the second Born, and the order 4 below a tenth of the order 2 (measured `242 x` and `207 x` on the dimer, `427 x` and `287 x` on the atom) |
| E | the approximation-error tables against the exact real-time evolution (report only), section 6 | `docs/acceptance/approximation-error/v2/toa/` | - |
| G | the golden standard of the quick profile, the dimer quench `U: 0 -> 2` at `mu = 1`, the order 4: `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_00 (t, 0)`, `Im G^<_00 (t, t)` | `tests/golden/v2-toa-dimer-quench.txt` reproduced to `0` (`1.021e-14` after the correction of section 8; the file is not regenerated); the case converges on the grid of the release profile | `1e-12`; written by `write_golden_toa_dimer_quench` (ignored) |

The helpers of the cases (the models, the exact-diagonalization
references and the error measures of the cluster approximations) are
shared with `tests/flex.rs` through `tests/util/cluster.rs` since S17.

## 3. The third order against the exact diagonalization (case E1)

The Hubbard atom away from half filling, with the on-site energy `eps`
and `mu = 0`. `G^M_00 (tau_m)` of the self-consistent approximations at
`u0`, `u0 / 2`, `u0 / 4` and `u0 / 8` goes through the four-point
formula for the third-order coefficient. The formula keeps the constant
term, so the coefficient is taken of the differences to the second Born:
every approximation is exact through the second order, hence `TOA - 2B`
is the two third-order chains and `ED - 2B` the exact pair.

| `eps` | `u0` | the pair `abs (ED - 2B)` | `abs (ED - TOA)` | ratio | `abs (ED - FLEX)` |
|---|---|---|---|---|---|
| `- 0.3` | `0.2` | `2.894e-3` | `4.616e-4` | `0.160` | `8.507e-4` |
| `- 0.3` | `0.1` | `2.140e-4` | `1.031e-5` | `0.048` | `3.197e-5` |
| `+ 0.3` | `0.2` | `1.276e-3` | `6.564e-5` | `0.051` | `1.341e-4` |
| `+ 0.3` | `0.1` | `1.612e-4` | `2.892e-6` | `0.018` | `4.747e-6` |

The residual is the fifth order left by the formula: it shrinks by
`45 x` and `23 x` when the base is halved (`27 x` and `33 x` for the sum
of the two ladders in `tests/flex_sign.rs`; `27 x` and `28 x` for FLEX,
whose fourth order carries the ring twice). The third order of TOA is
the exact one on both sides of half filling, and its residual is below
the one of FLEX at every point.

## 4. The weak-coupling range (case E2)

An approximation exact through the `n`-th order of the self-energy is
exact through the `(n + 1)`-th power of `U` in a one-body observable.
TOA carries the complete third order (the pp and the ph chain); the
second Born, GW, TPP and TPH each miss a part of it. The errors are the
largest absolute differences from the exact reference at the couplings
`u = 1/2, 1/4, 1/8`; the exponent is the local one,
`log2 (e (u) / e (u / 2))`, at `u = 1/4` and `u = 1/8`.

*The asymmetric dimer after the interaction quench* (asserted): the
site densities against the exact evolution, `U: 0 -> u` at `t = 0`, the
hopping `1`, the on-site energies `- 0.4` and `0.6`, `mu = 0.1`:

| `u` | second Born | GW | TPP | TPH | FLEX | TOA |
|---|---|---|---|---|---|---|
| `1/2` | `1.997e-3` | `1.905e-3` | `2.105e-3` | `7.204e-4` | `3.968e-4` | `3.281e-4` |
| `1/4` | `2.310e-4` | `2.231e-4` | `2.752e-4` | `6.798e-5` | `1.982e-5` | `1.913e-5` |
| `1/8` | `2.719e-5` | `2.663e-5` | `3.481e-5` | `7.379e-6` | `1.124e-6` | `1.161e-6` |
| exponent | `3.11`, `3.09` | `3.09`, `3.07` | `2.93`, `2.98` | `3.41`, `3.20` | `4.32`, `4.14` | `4.10`, `4.04` |

The error of TOA is of the fourth order, the one of the four other
approximations of the third order; the error of TOA is below the one of
the second Born at every coupling (`6 x`, `12 x`, `23 x` below it). The
errors of TOA and FLEX are of the same size: the two approximations
differ from the fourth order on (section 5).

*The equilibrium kinetic energy of the half-filled dimer* (recorded):
the bond-order elements of the Matsubara density matrix against the
exact thermal state, at `mu = U / 2`:

| `u` | second Born | GW | TPP | TPH | FLEX | TOA |
|---|---|---|---|---|---|---|
| `1/2` | `4.560e-4` | `3.167e-4` | `3.027e-3` | `3.574e-3` | `1.845e-3` | `4.560e-4` |
| `1/4` | `2.324e-5` | `2.733e-5` | `4.004e-4` | `4.537e-4` | `1.284e-4` | `2.324e-5` |
| `1/8` | `2.321e-7` | `3.430e-6` | `5.040e-5` | `5.724e-5` | `9.825e-6` | `2.321e-7` |
| exponent | `4.29`, `6.65` | `3.53`, `2.99` | `2.92`, `2.99` | `2.98`, `2.99` | `3.84`, `3.71` | `4.29`, `6.65` |

Under the particle-hole transformation at half filling the two
third-order chains of TOA cancel (the transformation maps the pp ladder
onto the ph ladder), so the error of TOA starts at the fourth order like
the one of the second Born: the two columns agree to the printed digits.
FLEX differs from the fourth order on (its channel resummation); GW, TPP
and TPH alone are not covariant and keep their third-order error. The
advantage of TOA over the second Born in a one-body observable therefore
vanishes at exact half filling, and in a stationary state the run of TOA
costs the solution of the two ladders for the result of the second Born.

*The total double occupancy after the quench* (recorded), a two-body
observable (`d = E_U / U`, one power of `U` below the one-body
observables), the dimer at `mu = 1`:

| `u` | second Born | FLEX | TOA |
|---|---|---|---|
| `1/2` | `1.625e-4` | `1.547e-3` | `1.530e-4` |
| `1/4` | `2.104e-5` | `2.000e-4` | `1.920e-5` |
| `1/8` | `5.525e-6` | `2.807e-5` | `5.413e-6` |
| exponent | `2.95`, `1.93` | `2.95`, `2.83` | `2.99`, `1.83` |

The interaction energy of TOA is exact through the third order of the
functional, one order less than its self-energy; its residual in `d` is
the one of the second Born (at `mu = 1` the dimer is half filled at
`U = 2` only) and ten times below the one of FLEX in this range.

## 5. The difference from FLEX (case F)

TOA and FLEX carry the same third order; the fourth order of FLEX is the
channel resummation of its definition (the ring counted twice,
`docs/theory/flex.md`, section 5), the one of TOA is zero. On the
asymmetric dimer after the quench the largest absolute difference of the
site densities over the sites and the steps:

| `u` | `abs (n_TOA - n_FLEX)` | exponent |
|---|---|---|
| `1/2` | `1.099e-4` | - |
| `1/4` | `5.677e-6` | `4.28` |
| `1/8` | `3.226e-7` | `4.14` |

The difference starts at the fourth order: the two approximations agree
through `U^3` and separate where FLEX leaves the perturbative order. The
table is `toa-flex-difference.txt` in the report directory.

## 6. The approximation-error tables (case E, report only)

`docs/acceptance/approximation-error/v2/toa/`: `dimer-quench.txt`
(`U: 0 -> 2` at `mu = 1`), `atom-quench.txt` (`U: 0 -> 1.5` at
`mu = 0.5`), `dimer-equilibrium-vs-U.txt` (`mu = 1`),
`weak-coupling.txt` (the tables of section 4) and
`toa-flex-difference.txt` (section 5).

- Dimer quench: the largest error of the site densities is `1.2e-6`
  (the density per site stays at one by the symmetry of the quench); the
  one of the total double occupancy is `1.35e-2`, at `t = 1` (`1.0496`
  against `1.0630`). The same quantity of the other approximations
  (`docs/acceptance/v2-flex.md`, section 4): second Born `1.8e-2`, GW
  `3.5e-2`, TPP `3.8e-2`, TPH `7.5e-2`, FLEX `6.2e-2`.
- Atom quench: the total density and the double occupancy stay at their
  exact values to `1.7e-7` and `2.0e-7` (the total density is conserved
  by every conserving approximation after an interaction quench of the
  isolated atom; it carries no perturbative signal).
- The equilibrium dimer at `mu = 1`, the total double occupancy against
  the exact thermal state:

| `U` | exact | second Born | FLEX | TOA |
|---|---|---|---|---|
| `0.5` | `0.6516` | `0.6494` | `0.6473` | `0.6530` |
| `1` | `0.4454` | `0.4556` | `0.4133` | `0.4533` |
| `2` | `0.2765` | `0.3189` | `0.1883` | `0.3189` |
| `3` | `0.1936` | `0.2590` | `0.0960` | `0.2718` |

The densities of the same table: `2.3692 / 2.1067 / 2.0000 / 1.9812`
against `2.3693 / 2.1075 / 2.0000 / 1.9871`. At `U = 2` (half filling)
TOA equals the second Born; at `U = 3` both overestimate the double
occupancy (`+ 33 %` and `+ 40 %`), where FLEX underestimates it by half.

## 7. Findings

- TOA is exact through the third order of the self-energy on both sides
  of half filling (the atom, section 3) and in a one-body observable:
  on the asymmetric dimer the error of TOA is of the fourth order against
  the third order of the second Born, GW, TPP and TPH, and `6 x` to
  `23 x` below the one of the second Born (section 4).
- The advantage is limited to that order. Under the particle-hole
  transformation at half filling the two chains cancel and TOA reduces
  to the second Born (the equilibrium kinetic energy of the half-filled
  dimer: the two columns agree to the printed digits; the example
  `configs/lattice-toa.toml`, a quench at `mu = 0` on the square lattice,
  has the drifts of `lattice-2b`). The interaction energy (the double
  occupancy) of TOA is the one of the second Born, and from `U = 2` on
  TOA overestimates the equilibrium double occupancy like the second
  Born (`+ 40 %` at `U = 3`).
- TOA and FLEX agree through `U^3` and differ from the fourth order on
  (section 5); the residual of the third-order case is below the one of
  FLEX at every point (section 3), whose fourth order carries the ring
  twice.
- TOA is conservative: the drifts of the particle number and of the
  energy are the truncation error of the propagation, below the ones of
  the second Born on the same grid (case C) and shrinking by two orders
  of magnitude from the solver order 2 to the order 4.
- The lattice TOA equals the cluster TOA after the Fourier transform,
  including a cell of two site-orbitals (S16, case L2): the swapped
  orbital indices of the reversed lines are told from the elementwise
  ones there. The example `configs/cluster-toa.toml` is the dimer quench
  of the other cluster examples (drifts `8.3e-7 / 3.4e-6` on the quick
  preset, `5.0e-7 / 1.2e-6` on the release preset).

## 8. Correction of 2026-12-04: the start-up entry of the chains

The Oracle review of the Kanamori third-order chains (W8a of the v3 plan,
`docs/theory/kanamori-third-order.md`) found that the two chain writers
of this stage, `Truncated::write` of `src/sigma/toa.rs` and of
`src/sigma/kpoint_toa.rs`, computed the rung of a start-up step right
after its bubble. The quadrature of the rung at a step `n <= k` reads
the bubbles of the steps up to `k` (the start-up rows of the Gregory
weights take the Hermitian partner blocks of the later steps), which the
single pass leaves at zero in the first entry and at the values of the
previous iteration in the later ones. The self-consistent mode
converges to the same fixed point (the golden standard of case G moves
from `0` to `1.021e-14`), while the one-shot mode, which calls the
start entry once, lost a third-order part of the two chains on the rows
`0..=k`.

The writers take the two passes of `LadderCore::write_start` (the
bubble of every step, then the rungs). Two regression cases pin it:

| Case | Check | Measured | Threshold |
|---|---|---|---|
| T6 | `src/sigma/toa.rs`: on the fixed input of the dimer (`U = 0.2`, the solver order 2) the self-energy after the first start entry equals the one after a second entry on the same `G` | `0.000e0` (`6.298e-6` before the correction) | `0` |
| L6 | `tests/toa.rs`: the same for the k-space TOA on the ring of `N = 4` (`U = 0.2`, `mu = 0.7`, the solver order 4, the free `G` as the input) | `0.000e0` (`8.879e-6` before the correction) | `0` |
