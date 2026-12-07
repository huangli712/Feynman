# The optical conductivity of a lattice (v2, S13 and S14)

The optical response of a solved lattice at the RPA level, without
vertex correction: the Kubo bubble of the paramagnetic current and the
diamagnetic term (`src/observables/optical.rs`), the two-time response
to a pulse of the electric field and its windowed Wigner transform, the
file `optical_conductivity.txt`. The contract is
`docs/acceptance/v2-contracts.md`, section 9; the acceptance is
`docs/acceptance/v2-optical.md`. **The output is at the RPA level: no
vertex correction.**

## 1. Conventions

Units `e = hbar = 1`, the electron charge `-1`, the first Cartesian
axis, the Peierls phase `k - A(t)` (`docs/theory/lattice.md`, section
2). The vector potential `A(t)` lives on the Kadanoff-Baym steps
(`Lattice::vector_potential`: the integral of the electric field of the
pulse by the Gregory weights; zero in the Matsubara slot and without a
pulse). The steps of the kernel are library steps; `h` is the real-time
step.

## 2. The operators

The charge current is `j = - dH / dA`, the band velocity at `k - A(t)`:

```math
j(t) = sum_{k sigma} w_k v_k (t) n_{k sigma} (t),
    v_k (t) = (d eps / d k) at k - A(t),
    K(t) = sum_{k sigma} w_k Re Tr[ rho_{k sigma} (t) eps'' (k - A(t)) ],
```

with `n_{k sigma} = Re Tr rho_{k sigma}` and `eps''` the band curvature
`d^2 eps / d k^2`, the diamagnetic (contact) term. The blocks of `v_k`
are those of `Lattice::velocity`, the current operator of
`current.txt` (`j_peierls`); the blocks of `eps''` are those of
`Lattice::curvature(k, a, at)`, built next to `velocity` from the
hopping terms: the second derivative of `t exp(i (k - a e_1) . D)` with
respect to `k_1` is `- D_1^2` times the phase. For the single band
`eps_k = 2 t cos (k . r)`, `eps'' = - 2 t r^2 cos (k . r) = - r^2 eps_k`,
and at `A = 0`

```math
K = sum_k w_k n_k (- eps_k),
```

the occupation-weighted curvature (`K = n / m` in the low-density limit
of a band of mass `m`).

A static shift `k -> k - A` at a fixed density matrix tilts the current
by `d j / dA = - K`: the link between the two operators, a unit test of
the module.

## 3. The Kubo bubble

For `t > t'`, with `G^A (t', t) = [ G^R (t, t') ]^dag`:

```math
chi^R_jj (t, t') = - i theta(t - t') sum_{k sigma} w_k Tr[
    v_k (t) G^R_{k sigma} (t, t') v_k (t') G^<_{k sigma} (t', t)
    + v_k (t) G^<_{k sigma} (t, t') v_k (t') G^A_{k sigma} (t', t) ],
```

the Wick evaluation of the retarded current-current response
`- i theta <[ j(t), j(t') ]>` on the solved, dressed propagator
`G_{k sigma}` of the run: a bubble without vertex correction. The
prefactor is the one of the Kubo formula in the convention
`sigma (omega) = i ( K + chi^R (omega) ) / ( omega + i 0^+ )`.

Three properties carry the acceptance:

- *The bubble is real.* The lesser function is anti-Hermitian,
  `[ G^< (t', t) ]^dag = - G^< (t, t')`, so the second trace is the
  negative conjugate `z^*` of the first one `z` and
  `chi^R_jj = - i (z - z^*) = 2 Im z`. The response kernel is real,
  `Re sigma~` is even and `Im sigma~` odd in the frequency.
- *A free band gives no bubble.* With the propagators of a single pole
  the two terms are `v^2 n` and `- v^2 n`: only the diamagnetic term
  survives and the free conductivity is the Drude form
  `sigma = i K / omega` (section 6).
- *Two bands give the interband transition.* In the band basis with the
  occupations `n_a` and the band velocities `v~_ab`, per k point and
  spin sum at equilibrium,

  ```math
  chi^R_jj (tau) = 4 abs(v~_01)^2 (n_0 - n_1) sin (Delta tau),
      Delta = xi_0 - xi_1,
  ```

  (the diagonal velocities cancel band by band, as in the free case).
  For the two-site reference cell of the unit tests the diamagnetic term
  and the transition weight satisfy
  `K = - 4 abs(v~_01)^2 (n_0 - n_1) / Delta`, so its Drude weight
  vanishes exactly: the reference of the error bounds of section 6.

## 4. The two-time response to the field

Under a drive the conductivity is the two-time kernel

```math
sigma (t, s) = theta (t - s) [ K (t) + int_s^t chi^R_jj (t, u) d u ],
```

the response of the current at `t` to a delta pulse of the electric
field at `s`: the diamagnetic contact term plus the integral of the
bubble along the segment from `s` to `t`.

The integral is evaluated on demand. For every output point
`(t, s) = (T + l, T - l)` of the window `l = 0, ..., S` the bubble is
computed along the whole segment, `chi^R_jj (t, u)` for the steps `u`
from `s` to `t` (those points are not on the Wigner grid), and
accumulated with the Gregory weights of the solver order `k` by the
distance from the end of the segment, as the retarded convolution of
the library does: the row `n = (t - s) / h >= k + 1` weighs the `n + 1`
points of the segment, the start-up rows `n <= k` the `k + 1` points
ending at `t`. The zero-delay sample is `sigma (T, T) = K (T)`. A probe
step must be at least the solver order, which the configuration checks
(`t >= max (window, order)`); no two-time kernel is stored (about
`S^2` evaluations of the bubble per probe step).

## 5. The windowed transform

The observable is the Wigner transform of the kernel on the grid of the
probe step `T` (`docs/theory/spectrum.md`, sections 1 and 2), through
the common `wigner` of `src/observables/spectrum.rs`:

```math
sigma~ (T, omega_k) = sum_{s = 0}^{S} c_s sigma (T + s, T - s) e^{i omega_k tau_s},
    tau_s = 2 s h,
    c_s = 2 h w_s (s >= 1),  c_0 = h,
    omega_k = pi k / (N h),  k = - N / 2 + 1, ..., N / 2,
```

with the one-sided Hann window `w_s` and the padded length `N`. The
kernel is real, so the rows of the positive frequencies carry the whole
information: `optical_conductivity.txt` is `# t omega ReSigma ImSigma`
with the rows `omega > 0` within the cutoff `omega_max`, and the row
`omega = 0` in the stationary free reference only (section 6).

## 6. The stationary limit and the Drude weight

For a stationary state (no drive, constant couplings) the kernel depends
on `tau = t - s` only,

```math
sigma (omega) = i ( K + chi~^R (omega) ) / ( omega + i 0^+ ),
    D + ( 2 / pi ) int_{0+}^{inf} Re sigma_reg (omega) d omega = K,
    D = lim_{omega -> 0} omega Im sigma (omega).
```

A finite Hann window cannot carry the Drude weight: the transform of a
constant is the window kernel, not a delta function (for the free band
`lim_{omega -> 0} omega Im sigma~ = 0`). The Drude weight is the Abel
limit of the unwindowed response,

```math
D = K + lim_{eta -> 0} Re int_0^{inf} e^{ - eta tau } chi^R (tau) d tau,
```

and stability under a longer history or a smaller `eta` does not
establish it (a slow mode `C Omega sin (Omega tau)` passes both while
its contribution to the limit is still missed). Feynman writes the
Drude row for the stationary free reference only:

- `Lattice::is_stationary_free()`: no on-site interaction at any time,
  no bond, no pulse and no drive of a one-particle coupling, and a run
  without phonons. The bubble vanishes and `D = K` exactly; the row
  `omega = 0` carries `ReSigma = 0`, `ImSigma = D`, and the transform
  is applied to `sigma - D` (the rows `omega > 0` vanish with it).
- Any other run (an interaction, a drive, phonons) has the rows
  `omega > 0` of the windowed kernel itself; no Drude weight is
  asserted. The Drude-like weight of a metal then appears as the window
  kernel centered at the zero frequency, in the first rows of the file.

For a reference with a complete known expansion
`chi^R (tau) = sum_j c_j sin (Omega_j tau)` the two errors of the Abel
limit on a history `H` are bounded, the tail by
`sum_j abs(c_j) e^{ - eta H } / eta` and the finite-`eta` bias by
`sum_j abs(c_j / Omega_j) eta^2 / (eta^2 + Omega_j^2)`; the two-band
reference of section 3 stays within them (a unit test). The error
bounds are the admission rule of a Drude row for an interacting case;
no such case is admitted in v2.

## 7. The f-sum on the full grid

The discrete integral of the real part on the internal full grid is the
zero-delay sample of the transformed function:

```math
( 1 / (N h) ) sum_{k} Re sigma~ (T, omega_k) = sigma (T, T) - D = K (T) - D,
```

whatever the kernel and the window: the DFT of the windowed samples
picks the weight `c_0 = h` of `tau = 0`. `Conductivity::weight` carries
it; the check is a consistency of the regular part and validates no
Drude weight (which rests on the error bounds of section 6).

From the positive rows of the file alone,

```math
( 2 / pi ) int_{0+}^{inf} Re sigma d omega  ~  (d omega / pi) [ sum_{k = 1}^{N/2 - 1} Re sigma~_k + Re sigma~_{N/2} / 2 ]
    = K - D - (d omega / pi) Re sigma~ (0):
```

the sum misses the zero-frequency row, which the contract writes in the
stationary limit only. On the quenched ring of `tests/optical.rs` the
deficit is measured, not asserted (`0.039` against `K = 0.518`).

## 8. Implementation and configuration

- `src/model/lattice.rs`: `Lattice::curvature(k, a, at)` and
  `Lattice::is_stationary_free()`.
- `src/observables/optical.rs`: `diamagnetic`, `bubble`, `response`,
  `Conductivity` and `conductivity` (the windowed transform, the Drude
  row and the f-sum weight).
- `src/run/observables.rs`: the writer `optical_conductivity_file_rows`;
  `ObservableInput::a_field` carries the vector potential of the run
  (empty for a cluster).
- The configuration: `[observables] list = ["optical_conductivity"]`
  with `[observables.optical_conductivity] t = [...]`, `window = S`,
  `nfft = N` and the optional `omega_max`; lattice-type models with a
  single orbital, `max (S, order) <= t <= nt - S`.
- The example `configs/lattice-optical.toml` (the `4 x 4` lattice under
  the quench `U: 0 -> 2`, the probe steps `T = 8` and `T = 12`), the
  acceptance cases `tests/optical.rs`.

What the RPA tag means for the models of Feynman: the bubble is built
from the propagator `G` that the run solved (Hartree-Fock, second Born,
GW, the ladders, FLEX, Migdal); the lattice two-particle response that
dresses the current vertex is not resummed and the electron-phonon
vertex correction of a Holstein run is absent. The approximation of the
run enters `G` only.
