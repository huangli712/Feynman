# The optical conductivity of a lattice or a cluster (v2, S13 and S14; V11)

The optical response of a solved lattice or cluster at the RPA level,
without vertex correction: the Kubo bubble of the paramagnetic current
and the diamagnetic term (`src/observables/optical.rs`), the two-time
response to a pulse of the electric field and its windowed Wigner
transform, the file `optical_conductivity.txt`. Sections 1 to 8 are
the lattice of v2 (S13 and S14); sections 9 and 10 add the second
Cartesian axis and the cluster (V11 of the v4 plan), and section 11
derives the conserving response and its vertex corrections, which V11
does not deliver. The contract is `docs/acceptance/v2-contracts.md`,
section 9, and `docs/acceptance/v4-contracts.md`, section 10; the
acceptance is `docs/acceptance/v2-optical.md` and
`docs/acceptance/v4-index.md`, section 11. **The output is at the RPA
level: no vertex correction.**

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
information: `optical_conductivity.txt` is `# t axis omega ReSigma ImSigma`
with the rows `omega > 0` within the cutoff `omega_max`, one block of
rows per axis of the key (section 9), and the row `omega = 0` in the
stationary free reference only (section 6).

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
its contribution to the limit is still missed). Since V11 of the v4
plan the rule has three parts.

*The analytic reference.* A Drude weight is asserted only for a case
whose complete term is known, `chi^R (tau) = sum_j c_j sin (Omega_j tau)`.
Its value is analytic,

```math
D = K_d + sum_j c_j / Omega_j,
```

and the two errors of the Abel integral on a history `H` with the
damping `eta`,

```math
I (eta, H) = Re int_0^H e^{ - eta tau } chi^R (tau) d tau
    = sum_j c_j [ Omega_j - e^{ - eta H } ( eta sin (Omega_j H) + Omega_j cos (Omega_j H) ) ] / ( eta^2 + Omega_j^2 ),
```

are bounded: `I (eta, H)` misses `sum_j c_j / Omega_j` by at most the
tail `sum_j abs(c_j) e^{ - eta H } / eta` plus the finite-`eta` bias
`sum_j abs(c_j / Omega_j) eta^2 / (eta^2 + Omega_j^2)` (a unit test).
The bounds constrain the analytic integral alone; they do not cover a
sum on the time grid. The samples of `sin (Omega_j tau)` vanish on the
grid when `Omega_j h = 2 pi`: a quadrature then returns zero while the
mode contributes `c_j / Omega_j` (a unit test). A weight read from the
grid is an estimate, never the reference. `drude_reference` returns
`K_d + sum_j c_j / Omega_j`, `abel_integral` the value `I (eta, H)` and
`abel_bounds` the two bounds.

*The stationary free reference of a run.* In the band basis of a free
lattice in thermal equilibrium the bubble of section 3 is the sum of
the interband transitions, per k point and spin,

```math
chi^R (tau) = sum_{m < n} 2 abs(J_x, mn)^2 ( f_m - f_n ) sin( ( eps_m - eps_n ) tau ),
```

so it vanishes exactly when `J_x` has no element between two bands of
different occupation; that `J_x` commutes with the Hamiltonian at
every k point is enough (it is then diagonal in the band basis up to
degenerate levels, which share the occupation). The run certifies one
sufficient case: `Lattice::is_stationary_free()` (no on-site
interaction at any time, no bond, no pulse and no drive of a
one-particle coupling, in a run without phonons) and
`Lattice::has_decoupled_bands()` (every hopping joins a site-orbital to
itself): the velocity is diagonal in the site-orbitals, like the
Hamiltonian, the bubble vanishes and `D = K` exactly. One band is the
special case; two decoupled orbitals are another. The row `omega = 0`
carries `ReSigma = 0`, `ImSigma = D`, and the transform is applied to
`sigma - D` (the rows `omega > 0` vanish with it). Every other lattice
is not certified by this fast path and has no Drude row, whether or
not its bubble vanishes: the two-site reference cell of section 3,
whose bubble is the interband transition (`D = 0` while `K` is not),
and also a lattice whose orbitals are coupled by a hopping without
displacement (two orbitals of one site with equal dispersions: `J_x`
is a multiple of the identity and `D = K`), which the condition
declares coupled. Before V11 the run subtracted `K` from every
stationary free lattice, the reference cell included (finding G44).

*Any other run.* An interacting or a driven run has no complete term in
general: the rows `omega > 0` are those of the windowed kernel itself,
no Drude weight is asserted, and the Drude-like weight of a metal
appears as the window kernel centered at the zero frequency, in the
first rows of the file. With `drude = true` the report carries an
estimate per probe step `T` and axis, labelled unverified:
`D_est = K (T) + Re sum_n g_n e^{ - eta tau_n } chi^R (T, T - n)`, the
Gregory weights `g_n` of the row `T` over the history `0..T` of the
grid, at `eta = 1 / (T h)` and at its half (`drude_estimate`, the lines
`run.drude_estimate` of the report). No Drude row is written, nothing
is subtracted and no assertion is made.

*Checks.* The free ring: `D = K` and a regular part below `1e-12`
(`free_ring_drude_weight`). The reference cell: the complete term of
its single mode gives `D = K_d + amp / Delta = 0` analytically, to
`1e-14` (`two_band_dimer_against_the_closed_form`). The analytic
integral within its bounds, and the grid sum missing a mode of
`Omega h = 2 pi` (`abel_integral_stays_within_the_bounds`,
`the_grid_sum_misses_a_mode`). The decoupled two-band lattice keeps
its Drude row (`tests/observables.rs`, W3-1); the free reference cell
of one k point through the run has none
(`run::observables::tests::the_reference_cell_has_no_drude_row`,
`tests/optical.rs` S14-7). There `drude = true` gives `0.3503984` at
`eta = 0.8` and `0.1392396` at its half against the exact `0` of the
cell: the tail bound `0.62` and the bias bound `0.24` of the history
`T h = 1.25` are of the order of the diamagnetic term `0.97`. The
estimate is the analytic integral `I (eta, T h)` of the cell to
`4.9e-9`, the quadrature error of the grid, which the halving of the
step reduces to `1.8e-10`. An interacting run,
`tests/optical.rs` S14-2 (`s14_2_quenched_ring_has_no_drude_row`): the
quenched ring under the second Born writes no Drude row and carries the
estimate `0.4503` at `eta = 0.4` and `0.4338` at its half.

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

- `src/model/lattice.rs`: `Lattice::velocity(k, a, at, x)`,
  `Lattice::curvature(k, a, at, x)`, `Lattice::is_stationary_free()`
  and `Lattice::has_decoupled_bands()`.
- `src/model/cluster.rs`: `Cluster::current_factor(x)` and
  `Cluster::curvature_factor(x)`, the matrices `E_x` and `D_x^2` of
  section 10.
- `src/observables/optical.rs`: `diamagnetic`, `bubble` and `response`
  (a lattice, along the axis), `cluster_diamagnetic` and
  `cluster_bubble` (a cluster), `Conductivity` and `conductivity` (the
  windowed transform, the Drude row and the f-sum weight), and the
  Drude functions of section 6: `drude_reference`, `abel_integral`,
  `abel_bounds` and `drude_estimate`.
- `src/run/observables.rs`: the writer `optical_conductivity_file_rows`
  (a lattice or a cluster, every axis of the observable, the Drude row
  of the stationary free reference, the estimates of `drude = true`,
  kept in `RunReport::drude_estimates` as `DrudeEstimate` and printed
  as the lines `run.drude_estimate` of the report);
  `ObservableInput::a_field` carries the vector potential of the run of
  a lattice-type model, `ObservableInput::cluster` the cluster next to
  its physical Hamiltonian `h_phys`.
- The configuration: `[observables] list = ["optical_conductivity"]`
  with `[observables.optical_conductivity] t = [...]`, `window = S`,
  `nfft = N`, the optional `omega_max`, `axis` and `drude`. `axis` is an
  integer or an array of them: the first axis alone when the key is
  absent on a lattice-type model, a required key on a cluster or a
  Kanamori table, whose hoppings then all carry `r`; the indices stay
  below the dimension of the lattice or below the number of the
  Cartesian components of the key vectors. `drude = true` (false by
  default) asks for the estimates of section 6. `max (S, order) <= t <=
  nt - S`.
- The example `configs/lattice-optical.toml` (the `4 x 4` lattice under
  the quench `U: 0 -> 2`, the probe steps `T = 8` and `T = 12`), the
  acceptance cases `tests/optical.rs`.

What the RPA tag means for the models of Feynman: the bubble is built
from the propagator `G` that the run solved (Hartree-Fock, second Born,
GW, the ladders, FLEX, Migdal); the lattice two-particle response that
dresses the current vertex is not resummed and the electron-phonon
vertex correction of a Holstein run is absent. The approximation of the
run enters `G` only.

## 9. The second Cartesian axis (V11a)

Two directions enter and are kept apart: `e_alpha`, the direction of
the field (the normalized `axis` of the pulse, the first axis without
one; the Peierls phase is `k - A e_alpha`), and `x`, the Cartesian
component of the current that is observed (the key `axis` of the
observable, an index `0..dim - 1`, `0` by default). The component `x`
of the current is the derivative of the Bloch Hamiltonian with respect
to a vector potential along `e_x`,

```math
J_x = - d h_k / d A_x = i sum_terms D_x t e^{ i (k - A e_alpha) . D },
    C_x = d^2 h_k / d A_x^2 = - sum_terms D_x^2 t e^{ i (k - A e_alpha) . D },
```

at `(a, b)` and the conjugate at `(b, a)`, with `D_x` the component `x`
of the displacement `D` of a term. `Lattice::velocity` and
`Lattice::curvature` take the index `x`; the phase is unchanged, it
carries the direction of the field. The diamagnetic term, the bubble
and the response are those of sections 2 to 4 with `J_x` and `C_x`;
`K_x` and the f-sum of section 7 hold for every component.

The kernel is always the `xx` component: the response of the current
along `x` to a vector potential along `x`, both current vertices being
`J_x`, evaluated in the background of the field along `alpha` when
there is one. Without a field it is the longitudinal conductivity of
that component, and for a lattice symmetric under the exchange of two
axes the two files are the images of each other under the exchange. In
a field along `alpha != x` it is the `xx` component of the driven
state, not the off-diagonal element `sigma_{x alpha}`: that would need
the bubble of `J_x (t)` with `J_alpha (t')` and the mixed second
derivative of the Hamiltonian, which the observable does not provide.

The column set of `optical_conductivity.txt` gains the axis: `# t axis
omega ReSigma ImSigma`, the rows of every probe step and every axis of
the key.

*Checks.* `model::lattice::tests`: the velocity and the curvature along
`y` are those along `x` after the exchange of the axes, and the
component of a term without displacement is zero
(`velocity_and_curvature_take_the_axis`); the curvature is the second
derivative of the dispersion (`curvature_is_the_second_derivative`), an
axis out of range panics (`an_axis_out_of_range_panics`) and
`decoupled_bands` tells the coupled cells from the decoupled ones.
`observables::optical::tests::the_second_axis_of_the_square_lattice`:
the lattice with two sites on the diagonal of the square cell and equal
hoppings has the same diamagnetic term and the same interband bubble
along the two axes. `tests/optical.rs` S14-6
(`s14_6_the_second_axis_of_the_square_lattice`): the free `4 x 4`
square lattice with the axes `0` and `1` in one file, the Drude row and
the `64` positive frequencies along each; `sigma_yy - sigma_xx` is
`1.9e-17` on the isotropic lattice and `1.9e-16` under the exchange of
the two hoppings, against `3.1e-1` between the two responses of the
anisotropic lattice.

## 10. The optical response of a cluster (V11a)

A cluster carries a key vector `D_ij` on each hopping
(`Cluster::with_bond_vectors`; the key `r` of a hopping entry, pointing
from the site `i` to the site `j`) and the Peierls phase along the
direction `e_alpha` of its pulse (`docs/theory/lattice.md`, section 8):
`h_ij = t exp(- i A alpha . D_ij)` on every spin channel, `h_ji` the
conjugate. The derivatives with respect to a vector potential along
`e_x` are elementwise on the dense block `h` of the physical one-particle
Hamiltonian of the step, the Peierls phase included:

```math
J_x = E_x odot h,        C_x = - D_x^2 odot h,
    E_x at (i sigma) (j sigma) = i D_ij,x,   at (j sigma) (i sigma) = - i D_ij,x,
    D_x^2 at (i sigma) (j sigma) and at (j sigma) (i sigma) = D_ij,x^2,
```

zero elsewhere: an on-site term has no key vector and no current.
`Cluster::current_factor` and `Cluster::curvature_factor` build `E_x`
and `D_x^2` with the rule of the Hamiltonian (`fill_block_with`): a
hopping writes the element of its pair `(i, j)`, and a pair listed
twice keeps its last hopping, for the Hamiltonian and for the factors
alike (a lattice accumulates the terms of one pair instead, so the two
models differ there). The Matsubara slot takes the initial
Hamiltonian. The diamagnetic term and the bubble are those of the
lattice at one k
point,

```math
K_x (t) = Re Tr[ rho (t) C_x (t) ],
chi^R_x (t, t') = - i Tr[ J_x (t) G^R (t, t') J_x (t') G^< (t', t)
    + J_x (t) G^< (t, t') J_x (t') G^A (t', t) ],
```

with `rho_ab = < c^dag_b c_a >` of the library and the one dense
contour `G` of the cluster: the real-space form of the lattice bubble,
the pairwise contraction of the plan, the trace over the
spin-orbitals (`J_x` and `G` are block-diagonal in the spin, a Zeeman
field included, so it is the sum of the two spin blocks). The current
is the total current of the cluster: no k sum and no weight, the
conductivity of the cluster as a whole, not per site. A lattice of one
k point, the Gamma point, whose terms are those of the cluster one by
one (every hopping listed once, the physical displacement
`D = R + tau_b - tau_a` of a term equal to the key vector of the
hopping), has the same `h`, `J_x` and `C_x` and the same kernel, to
the rounding: the cell-periodic transform is the identity at `k = 0`
and the weight of the point is `1`. The response, the windowed
transform and the file are those of the lattice, with the axis column.

The configuration requires the geometry: on a cluster or a Kanamori
table the key `axis` is required, an integer or an array of indices
below the number of Cartesian components of the key vectors, and every
hopping carries `r` (an atom without hoppings has no current and takes
any index). A
Drude row is not written for a cluster: the reference of section 6
needs mutually decoupled bands, which for a cluster means hoppings
without current, hence no response at all. A free cluster with a loop
has a Drude weight in general, the flux dependence of its levels; it
has no reference here, and `drude = true` gives the estimate of
section 6.

*Checks.* `model::cluster::tests`: the factors against finite
differences of the Hamiltonian blocks along each axis
(`current_factors_are_the_derivatives_of_the_hamiltonian`).
`model::cluster::tests`: the factors of a pair listed twice are those
of its last hopping (`the_factors_follow_the_last_hopping`).
`observables::optical::tests`: the kernel of a cluster against the
lattice of the Gamma point matched term by term
(`cluster_kernel_is_the_lattice_of_the_gamma_point`).
`run::observables::tests::a_cluster_gives_the_rows_of_the_lattice_of_its_gamma_point`
and `tests/optical.rs` S14-8
(`s14_8_the_cluster_is_the_lattice_of_its_gamma_point`): the free dimer
cluster and the reference cell of one k point give the same rows,
`5.6e-17` on the `64` rows; as the kernel of the cell is the two-level
formula of section 3 (`two_band_dimer_against_the_closed_form`: the
peak at the Lehmann frequency, the weight `K - D`), so is the file of
the cluster. The key vector along `y` observed on the axis `1` gives
the file of the key vector along `x` observed on the axis `0`, bit for
bit (S14-9, `s14_9_a_key_vector_along_y`). The f-sum with its window is
recorded for the Hartree ring on the lattice (S14-10,
`s14_10_the_f_sum_of_the_hartree_ring_is_recorded`: the one-sided
integral `0.4950` against `K = 0.5369` at `U = 1`); no Hartree cluster
run is recorded.

## 11. The conserving response and the vertex corrections (V11b)

The bubble of section 3 is the response of a fixed propagator. The
response of the solved run also carries the change of the self-energy
with the field. This section derives that response for the
approximations of the run, states what the conserving vertex correction
is, and why V11 delivers no `vertex` key.

### 11.1 The response as a functional derivative

Let `A_x (t)` be a vector potential along `e_x`. To first order the
one-particle Hamiltonian changes by `d h = - J_x d A_x` and the density
matrix `rho = - i G^< (t, t)` of a fixed propagator by

```math
d rho (t) = i int ds [ G^R (t, s) J_x (s) G^< (s, t) + G^< (t, s) J_x (s) G^A (s, t) ] d A_x (s),
```

so the current changes by `d < j_x > = - K_x d A_x + Tr[ J_x d rho ]`
(`d J_x / d A_x = - C_x`). With the Kubo convention
`d < j_x (t) > = - int ds chi^R_x (t, s) d A_x (s)`,

```math
chi^R_x (t, s) = K_x (t) delta (t - s) + i Tr[ J_x (t) d G^< (t, t) / d A_x (s) ].
```

At a fixed propagator
`d G^< / d A_x (s) = - [ G^R (., s) J_x (s) G^< (s, .) + G^< (., s) J_x (s) G^A (s, .) ]`
and the second term is the bubble of section 3. Along the solved,
self-consistent propagator the derivative is the response of the
approximation itself.

### 11.2 The Bethe-Salpeter equation

The self-energy depends on the field through `G` alone (the vertices
are on-site or bond terms, invariant under the Peierls phase),
`d Sigma = K * d G` with the kernel `K = d Sigma / d G`, and the
differentiated Dyson equation `G^-1 = g_0^-1 [A] - Sigma [G]` gives

```math
d G = G ( d Sigma - J_x d A_x ) G = - G J_x d A_x G + G ( K * d G ) G.
```

`d G / d A_x (s)` solves a Bethe-Salpeter equation whose kernel is the
functional derivative of the self-energy of the run. Expanded in `K`,
`chi^R = chi^R_bubble + chi^ (1) + O (K^2)` with

```math
chi^ (1) (t, s) = i Tr[ J_x (t) { G ( K * d G^ (0) ) G }^< (t, t) ],
    d G^ (0) = d G / d A_x (s) at a fixed propagator,
```

and every term carries two current vertices: the external `J_x (t)`
and the one inside `d G^ (0)`.

For a Phi-derivable approximation (Baym and Kadanoff)
`K = d^2 Phi / d G d G` is symmetric in its two pairs of arguments, and
the resummed response is the conserving one: the vertex
`d Sigma / d A_x` satisfies the Ward identity, and the continuity
equation holds for the response. The bubble alone drops `K`; its error
is of the order of the kernel, `U` for the Hartree part (the
time-dependent Hartree response is missing) and `U^2` for the second
Born and the ladders.

### 11.3 The kernel of the ladders

For the particle-particle ladder of `tpp.md`, with the on-site `U` and
the indices `i, j` of the site-orbitals of one spin channel `sigma`:

```math
Sigma_ij (1, 2) = i W_ij (1, 2) G_ji (2, 1),      W = V T V,   T = Phi - Phi V T,
d Sigma_ij = i W_ij d G_ji (2, 1) + i U_i d T_ij U_j G_ji (2, 1),
d T = (1 + Phi V)^-1 d Phi (1 - V T),
d Phi_ij = - i [ d G_ij G_ij + G_ij d G_ij ]   (elementwise, the two spins of the pair),
```

with `G_ji` the opposite-spin line at the reversed arguments and
`Phi_ij = - i G_ij G_ij` the pair bubble. The term of order `K` has
three diagrams: the current on the opposite-spin line inside the
self-energy (`i W d G`), and the current on either line of the pair
bubble (`V (1 + Phi V)^-1 (d G odot G) (1 - V T) V G`), of the
Maki-Thompson and of the Aslamazov-Larkin type. The particle-hole
ladder of `tph.md` has the same three with its bubble
`Phi^sigma_ij = - i G_ij,sigma (1, 2) G_ji,-sigma (2, 1)`. FLEX and
TOA are sums of Phi-derivable pieces (`flex.md`, sections 3 to 5;
`toa.md`, sections 3 and 4): the kernels `- 2 K^2B + K^GW + K^pp + K^ph`
and `- K^2B + K^pp,3 + K^ph,3` with the truncated ladders
`T = Phi - Phi V Phi`. `gw`, `2b` and `hf` derive from a
Luttinger-Ward functional as well. The instantaneous Hartree part that
each of them adds to `h_eff` carries a time-local kernel too,
`d Sigma^H_{i sigma} (t) = U_i d rho_{ii, -sigma} (t)`, of the order
`U`: the kernel of a run is never the ladder alone. **The conserving
vertex correction is defined for every approximation of the run**: no
ladder is special and there is no obstruction for GW.

### 11.4 The cost, and the decision of V11

Three ways approach the conserving response.

1. *One insertion of the kernel*, in two forms that are not the same
   deliverable. (a) The diagrams of section 11.3, the form the plan
   words: the ladder kernel alone, of the order `U^2`. They are not
   the term of order `K` of the series, because the Hartree kernel of
   the run (of the order `U`) is left out, and two insertions of that
   kernel would contribute at the order `U^2` as well: the result is a
   non-conserving subset with an error of the order `U`. (b) The term
   of order `K` complete: one insertion of the Hartree kernel and one
   of the diagrams of section 11.3; its error is of the order `K^2`.
   For `t > s` either is the analytic continuation of a function of
   five contour times with three internal integrals, of a cost growing
   as the fifth power of the window, and neither is conserving by
   itself. Their exact checks are the limits: `U -> 0`, and for (b)
   alone the weak-coupling orders against the exact diagonalization.
2. *The resummed Bethe-Salpeter equation.* `d G / d A_x (s)` is a
   two-time function per `s`: a two-particle problem of the size of
   the run itself.
3. *The functional derivative by finite differences.* For a step of
   the vector potential along `e_x` at `s`, superposed on the
   background and on the real-time axis alone (the Matsubara initial
   state is kept), `A_x (u) = - eps theta (u - s)`, section 4 gives
   the current of the solved run,
   `< j_x (t) >_eps = < j_x (t) > + eps sigma_x (t, s) + O ( eps^2 )`
   for `t >= s`, hence

   ```math
   sigma_x (t, s) = [ < j_x (t) >_eps (s) - < j_x (t) >_-eps (s) ] / ( 2 eps ) + O ( eps^2 ):
   ```

   two more solves per step `s` of the window of a probe step, each
   the run itself with the step in the vector potential and the current
   measured with the perturbed `J_x`, the Matsubara stage solved once.
   What it gives is the derivative of the solve as the code performs
   it, on the time grid. In the self-consistent mode, converged, of a
   Phi-derivable approximation it is the response of the solved
   approximation to every order of `K`, the conserving one, up to
   `O ( eps^2 )`, the residual of the solve over `eps` and the
   discretization. In the one-shot mode it is the derivative of that
   solve map, whose feedback stops at the base propagator (`d Sigma`
   taken on `d G_base`, the base recomputed under the step in both
   perturbed runs): not the Bethe-Salpeter equation closed on the
   output, and not conserving in the sense of section 11.2. Two things
   are missing in the code: a Hamiltonian that takes a vector
   potential along a direction other than that of the field (today a
   scalar history along a fixed direction), and a convention for the
   discrete probe (the sampling of the step and its endpoints). The
   checks are checks of convergence on the time grid, not exact ones:
   at `U = 0` the kernel tends to the bubble of the solved free
   propagator (the reference cell, `K cos ( Delta tau )`) as the grid
   is refined, the start-up of the solver coupling several real times
   while the bubble response integrates its segments by the Gregory
   weights, and the free reference keeps its Drude row (section 6) in
   that limit.

*Status*: the theory of V11b (2026-12-09). One Oracle round was held on
this section; its six findings, each verified against the code, are
taken into the text (the record is `v4-index.md`, section 11). The
plan asks for the diagrams of way 1(a) under the key `vertex`, legal
for `tpp`, `tph`, `flex` and `toa`. The derivation shows that they are
a non-conserving subset of a series whose conserving member is the
resummed response (way 2), available in practice as way 3 in the
self-consistent mode, and that nothing distinguishes the four
approximations. V11 delivers this section and no `vertex` key. The
choice is the decision D12 of `docs/acceptance/v4-index.md`: (A) to
stay at the RPA level; (B) way 3 for the self-consistent mode of every
approximation; (C1) way 1(a) as the plan words it; (C2) way 1(b), the
term of order `K` complete. Until it is taken the output stays at the
RPA level and the kernel of the Drude row (section 6) is the bubble.
