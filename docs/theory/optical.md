# The optical conductivity of a lattice or a cluster (v2, S13 and S14; V11, V14)

The optical response of a solved lattice or cluster at the RPA level,
without vertex correction: the Kubo bubble of the paramagnetic current
and the diamagnetic term (`src/observables/optical.rs`), the two-time
response to a pulse of the electric field and its windowed Wigner
transform, the file `optical_conductivity.txt`. Sections 1 to 8 are
the lattice of v2 (S13 and S14); sections 9 and 10 add the second
Cartesian axis and the cluster (V11 of the v4 plan), and section 11
derives the conserving response and its vertex corrections; section 12
states the conserving response by finite differences (V14). The contract
is `docs/acceptance/v2-contracts.md`,
section 9, and `docs/acceptance/v4-contracts.md`, section 10; the
acceptance is `docs/acceptance/v2-optical.md` and
`docs/acceptance/v4-index.md`, sections 11 and 14. **The default output
is at the RPA
level: no vertex correction; `response = "conserving"` writes the response
of section 12.**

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
- The conserving response (V14, section 12): `response = "conserving"`
  with `eps`, in the self-consistent mode and without `drude`;
  `model::Potential` and `model::Probe`, `Lattice::block_in`,
  `velocity_in`, `curvature_in`, `hamiltonian_in`, `Cluster::one_particle_in`
  and `hamiltonian_in`, the driver's `matsubara_stage`, `real_time_stage`
  and `prime_matsubara`, `src/run/probe.rs`, and
  `observables::optical::ProbedKernel`.
- The example `configs/lattice-optical.toml` (the `4 x 4` lattice under
  the quench `U: 0 -> 2`, the probe steps `T = 8` and `T = 12`), the
  acceptance cases `tests/optical.rs`.

What the RPA tag means for the models of Feynman: the bubble is built
from the propagator `G` that the run solved (Hartree-Fock, second Born,
GW, the ladders, FLEX, Migdal); the lattice two-particle response that
dresses the current vertex is not resummed and the electron-phonon
vertex correction of a Holstein run is absent. The approximation of the
run enters `G` only. With `response = "conserving"` the response is that of
section 12: the change of the self-energy with the field is included, for
the self-consistent mode of every approximation.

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
is, and why V11 delivers no `vertex` key; section 12 states the way V14
takes.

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
term of order `K` complete. The decision was taken on 2026-12-09, way 3:
section 12 states it as implemented; the default output, the Drude row
and the estimates of section 6 keep the bubble.

## 12. The conserving response by finite differences (V14)

Section 11.4 names three ways to the conserving response; the owner
chose the third (the decision D12 of `docs/acceptance/v4-index.md`,
2026-12-09). This section states it as it is implemented: what
`response = "conserving"` of `optical_conductivity` writes, the solves
it costs, and what its checks do and do not prove.

### 12.1 The probe and the kernel

Let `A (t)` be the vector potential of the run along the direction of
its pulse (zero without one) and `x` the observed Cartesian axis. For a
source step `s` and a sign, the probe superposes a step of the vector
potential along `e_x` on the grid points:

```math
A^± (t_n) = A (t_n) e_alpha ± eps e_x   for n >= s,    A (t_n) e_alpha   for n < s,
```

with the Matsubara slot and the steps before `s` untouched. The run is
solved again under this potential, up to a step `t >= s`, and the
current along `x` is taken at `t` with the velocity of the perturbed
potential, `< j_x (t) >_± (s)`. The raw kernel of the source `s` is

```math
raw_s (t) = [ < j_x (t) >_- (s) - < j_x (t) >_+ (s) ] / (2 eps),   t >= s.
```

It is the response of the current to the electric field. The step of
the vector potential is the field `E_x = - d A_x / d t = ∓ eps delta (t - s)`,
and the response to the field is

```math
d < j_x (t) > = int ds sigma_x (t, s) E_x (s),
```

the kernel of section 4 with its contact term (section 11.1 writes the
response to the vector potential itself, whose kernel is
`K_x delta + chi^R_jj`). The samples of the windowed transform (section
5) are `sigma_x (T + l, T - l)`, `l = 0..S`.

The raw kernel is not the kernel of section 4 on the grid: the solver
places the onset half a step early. The library solves the Dyson
equation by implicit collocation (`../KadanoffBaym/src/dyson/timestep.rs`):
the row `n` carries `H_n` at the grid point, the time derivative is the
backward differentiation of order `k + 1`, the integrals the Gregory
weights. A step switched on at the grid point `s` therefore acts in
the row `s` as if it had acted over the whole step. In the free
equation the step response at the delay `j h`, in units of the step,
is `w_j`: `w_0 = 1 / b_0` with the leading coefficient `b_0` of the
backward differentiation, then `w_j - w_{j - 1}` tending to `1`; the
sequence `w_j - j` settles at `c`: `1 / 2` for every order, by the
generating function of the sequence, `1 / ((1 - z) B (z))` with `B` the
polynomial of the weights (`B (1) = 0`, `B' (1) = - 1`, `B'' (1) = 1`).
The raw kernel is the kernel of section 4 taken at the source `s - c h`,
up to the transient of the first `k + 1` steps:

```math
raw_s (t) = sigma_x (t, s - c h) + O (transient).
```

The kernel at the grid source is the combination of two raw kernels,

```math
sigma_x (t, s) = (1 - c) raw_s (t) + c raw_{s + 1} (t),   t >= s + 1,
```

which cancels the shift; `c` is computed from the weights of the order.
Measured on the reference cell at `U = 0` (item 1 of 12.4): a raw kernel
misses the bubble kernel by `0.49` of its change per step, the combined
kernel by `0.014` of that, and what remains is second order in the step.
The zero-delay sample is the diamagnetic term `K_x (T)` of the main run,
as for the bubble kernel: in the continuum the density matrix does not
answer a potential applied at the same step (`[ J_x, J_x ] = 0`), so no
probe is needed there. A probe step keeps its sources out of the start-up
block, where the polynomial differentiation of the block handles the
onset differently: `T >= S + k + 1`.
of the main run, as for the bubble kernel: in the continuum the
density matrix does not answer a potential applied at the same step
(`[ J_x, J_x ] = 0`), so no probe is needed there. A probe step keeps
its sources out of the start-up block, where the polynomial
differentiation of the block handles the onset differently:
`T >= S + k + 1`.

What the kernel is, section 11.4 states: the derivative of the solve as
the code performs it, on the time grid. In the self-consistent mode,
converged, of a Phi-derivable approximation it is the response of the
solved approximation to every order of `K`, the conserving one, up to
`O ( eps^2 )`, the residual of the solve over `eps`, and the
discretization. The one-shot mode is refused by the configuration.

Three remarks on the grid.

- The bubble kernel integrates the segment by the Gregory row `t - s`
  (section 4); the probe kernel is the response of the collocation to
  a step: two discretizations of one response. They agree as the grid
  is refined; item 1 of 12.4 measures how fast.
- The stationary free reference with decoupled bands, the lattice for
  which the writer puts the Drude row `D = K` (section 6), takes the
  analytic kernel, the constant `K (t)`: its bands do not exchange
  particles, the current answers the step through the velocity operator
  alone, the raw kernel is `K sin (eps d_x) / (eps d_x)` at every
  delay, and the probe would bring an error of `O (eps^2)` into a
  regular part that is zero. No probe solve runs for it.
- A finite window carries no Drude weight (section 6), for this kernel
  as for the bubble. The estimate of `drude = true` integrates the
  bubble over the whole history and has no counterpart here at a
  finite cost: the two keys are refused together.

### 12.2 The solves

Every raw kernel and every sign is one solve. It starts from the
Matsubara component of the run, solved once and shared by every probe
solve, so that the difference of the two signs does not carry the noise
of two Matsubara loops. The approximation is a fresh object of the
approximation of the run, primed on that component: one evaluation of
its Matsubara entry, the state the Matsubara stage leaves on its
accepted iterate, then the reset the driver performs after the stage.
Then the start-up block and the propagation up to the step `t`: the
the run, on the grid of the run: the step of the run, exactly, and the
same start-up block; the propagation stops after the last observation.
The library takes the step as `tmax / n`, and on some grids no
floating-point value of `tmax` gives the step of the run: `t_end` steps
of `0.05` have none at `t_end = 6`, one unit in the last place off at
best, and `449` of `5392` probe grids are of that kind (a scan with
`tmax` from `1` to `20`, `nt` from `20` to `1000` and `t_end` from `5`
to `nt`). The contour then takes the next number of steps on which a
value gives it (`probe_contour`; at most three more on those grids),
which are allocated and not propagated, and the approximation of the
probe is built for that number. The step is kept exact for a reason
beyond its size: a drive with its onset on a grid point is read at
`tstp h`, and a step one unit off moves the onset by a row in the
probe alone. Without the step the probe reproduces the real-time
stages of the main solve bit for bit, in a run without the diagnostics:
under `--diagnostics` the main solve evaluates the self-energy of the
accepted step once more on every tenth step (`real_time_stage`), which
the probe does not, and the two differ within the tolerance of the
corrector. A probe solve that does not converge fails the run.

A probe step `T` and an axis need the raw kernels of the `S + 1`
sources `T - S..T`: `2 (S + 1)` solves per probe step and axis, the
zero-delay sample being the diamagnetic term. A solve with the source
`s` gives the current at every step `t >= s`, so a source is solved
once, up to the furthest step that observes it, and probe steps closer
than the window share their sources. The solves run one after another,
each with the threads of the solver.

The memory. A probe solve holds a Green's function, a self-energy and
the workspaces of an approximation next to the main solution. The run
therefore writes its other outputs first (the tables of `G` and `Sigma`,
every observable except `optical_conductivity`), releases its
self-energy and its approximation, and keeps the solved Green's
function, which the optical file needs for the diamagnetic term. The
peak of the probe phase is then the main Green's function plus one
solve of a shorter grid, below the peak of the main solve. Measured on
the Hartree ring of 16 cells at `nt = 400` and `ntau = 200` (26 probe
solves): the peak of the conserving run is that of the bubble run,
`374.5 MB` against `375.0 MB`; the solves took 9 minutes against 39
seconds for the run itself, about half a propagation each.

### 12.3 The vector potential along a second direction

The Peierls phase of the models takes one vector potential, along the
direction of the field (`docs/theory/lattice.md`, section 2, and
section 10): `k - A (t) e_alpha` and `exp (-i A (t) axis . D_ij)`. The
probe is along `e_x`, a second direction whenever `x` is not the
direction of the field. The potential of a step becomes a pair, `a`
along the direction of the field and `b` along the Cartesian axis `x`
(`model::Potential`), and the phases are

```math
exp (i [ k . d - a (axis . d) - b d_x ])     (a lattice; d the displacement of the hopping),
exp (-i [ a (axis . D_ij) + b D_ij,x ])      (a cluster; D_ij the key vector).
```

With `b = 0` these are the phases of sections 2 and 10, bit for bit.
The functions that take the pair are `Lattice::block_in`,
`velocity_in`, `curvature_in` and `hamiltonian_in`, and
`Cluster::one_particle_in` and `hamiltonian_in`, with the history of
the probe on the Kadanoff-Baym steps (`model::Probe`); the functions of
sections 2, 8 and 10 keep their signatures and delegate. The current of
a probe solve is the operator of the kernel under the perturbed
potential: the velocity block of the pair along `x` (a lattice), the
factor `E_x` of section 10 with the block of the perturbed `h` (a
cluster).

### 12.4 The checks

The cases are S14-11 to S14-14 of `tests/optical.rs` and the unit tests
of `src/run/probe.rs` and `src/observables/optical.rs`; the numbers are
the measured ones of the quick test profile.

1. *`U = 0`.* The probe kernel against the bubble kernel of the same
   free run, the reference cell of two coupled bands: a check of
   convergence on the time grid, not an exact one (section 11.4). On the
   kernels (`the_raw_kernels_sit_half_a_step_early`): a raw kernel
   misses the bubble kernel by `0.490` of its change per step
   (`0.495` on the halved step), first order; the combined kernel misses
   by `0.014` of that, and its miss is second order (`3.6` under the
   halving). On the files (S14-11): `1.7e-4` on `h = 0.05` and
   `4.3e-5` on `h / 2`.
2. *The weak-coupling order against the exact diagonalization.* (S14-12)
   On the half-filled Hubbard dimer in equilibrium (`mu = U / 2`), with
   the exact kernel from the Lehmann sum of the current: the current
   commutes with the total spin, so the ground singlet couples to the
   ionic singlet of energy `U`, whose gap
   `(U + sqrt (U^2 + 16 t^2)) / 2 = 2 |t| + U / 2` carries the order
   `U`. The distances `d (U)` are taken between the windowed rows of the
   parts of the kernels that depend on `U`, the rows at `U` without the
   rows at `U = 0`, at `U = 1/8, 1/16, 1/32`: what the discretization of
   12.1 gets wrong at `U = 0` drops out. Under `hf` the probe is exact
   to the first order, the time-dependent Hartree response: `d (U)` as
   `U^2` (measured exponents `2.03` and `2.02`). The bubble of the `hf`
   run: `Sigma^HF = U / 2` on every site-orbital is a shift of `mu`, its
   propagator and its bubble do not depend on `U`, so `d (U)` is the
   exact part itself: `U` (`1.20` and `1.33`); frozen within `0.5` of
   `2` and of `1`. Under `2b` the probe is exact through the second
   order. Its third order is not resolved by the exponent on this grid:
   the part of the discretization error of the kernel that is linear in
   `U` (`2.4e-5 U` on `h = 0.025`) covers `U^3` below `U = 0.3`, where
   the higher orders take over (measured exponents `0.90`, `0.42`,
   `2.00` and `4.26` from `U = 1/16` to `1/2`). The exactness through
   the second order is checked by the second difference in `U` instead,
   `[K (U) - 2 K (0) + K (- U)] / U^2` at `U = 1/16`, in which the part
   of the error linear in `U` cancels: the conserving `2b` reproduces
   the second-order coefficient of the exact kernel to `4.8e-6`
   (`4.3e-4` of it), where the conserving `hf` misses it by `1.1e-2`,
   its whole size. This is the check that separates the levels: a
   conserving approximation whose self-energy is exact through an order
   of `U` has a response exact through that order; the bubble of its
   propagator does not.
3. *The cluster against the reference cell.* (S14-13) The conserving
   file of the dimer as a cluster and as the lattice of one k point, the
   two implementations of the phase of 12.3: the same rows, bit for
   bit (`0` on the 64 rows). The golden standard
   `v4-optical-conserving-dimer` is one file for both test profiles.
4. *The threads.* (S14-14) The file is the same with one and two
   threads, byte for byte.
5. *`eps`.* Measured on the free dimer at `h = 0.05`: the difference to
   the bubble is flat at `1.715e-4` from `eps = 1e-3` to `1e-7`,
   `1.79e-4` at `1e-2` and `8.8e-4` at `1e-1` (the truncation, about
   `0.7 eps^2`); the residual of the solve divided by `eps` does not
   show up to `1e-7`. The default `1e-3` sits at the start of the flat
   part.
6. *The analytic kernel.* (S14-11b) The stationary free ring solves
   nothing and keeps its Drude row; the regular part of its file is the
   variation of `K (t)` over the window at the accuracy of the run
   (`8.6e-9`), and the bubble file stands next to it within `3.3e-9`.

No check is exact at a finite coupling: the conserving response is a
property of the solved approximation on the grid, and its evidence is
the order in `U` of item 2.

### 12.5 The phonon tables (V19)

The phonon tables take the conserving response: `[holstein]` with the
Migdal self-energy and `[hubbard-holstein]` with the second Born and the
Migdal parts, with or without the cross diagram (`migdal.md`, sections
2 to 4.1). The probe, the kernel of 12.1 and the solves of 12.2 are
those of the lattice: the approximation of a probe solve is the
approximation of the run built anew on the grid of the probe
(`run::holstein::Part::new`) and primed on the Matsubara component of
the run, and `2 (window + 1)` solves are run per probe step and axis.
Three things differ from the electronic tables.

*The vector potential enters the electrons alone.* It acts through the
Peierls phase of the hoppings (12.3), on the one-particle Hamiltonian
`h` of the solver context. The phonon frequencies, the free propagators
and the couplings do not depend on it, and the field `g_0 x` of the
displacement is diagonal in the site-orbitals and in `k`: it carries
neither a momentum operator nor a curvature. The diamagnetic term is
the curvature of the electronic bands and the paramagnetic current is
the electronic current, the functions `diamagnetic` and `current_along`
of the lattice, unchanged. The self-energy answers the probe through
`G` alone: the Migdal part through the polarization, the phonon
propagators and the displacement, the second Born part and the cross
diagram through their bubbles.

*It is the conserving response.* Section 11.1 takes the derivative of a
Phi-derivable approximation, and the condition is on the approximation
as the code solves it. The Migdal part is the skeleton diagram of the
electron bubble with one phonon line,

```math
Phi^M = - 1 / 2 sum_q w_q Tr [ D_q Pi_q ],
```

whose derivative with respect to `G` is the Migdal self-energy of
`migdal.md`, section 4 (the rule `Sigma = delta Phi / delta G` of
`born2.md`), and whose derivative with respect to `D_q` is the
polarization the phonon propagator takes (the rule of section 4.1 of
that document): one bubble `Pi_q` stands in the self-energy and in the
-equation of `D_q`, the Baym-Kadanoff consistency. The cross diagram is
the functional `Phi^{cross}` of section 4.1 with its two derivatives,
the second Born part the truncation of `born2.md`. The displacement is
a Hartree term, the phonon analogue of the Hartree block of 11.3: the
field `g_0 x` of `h_eff`, with `x` solved from its equation of motion
by the density of the same `G` (`migdal.md`, section 2). A probe solve
differentiates all of it, the phonon propagators and the displacement
included, which is the kernel of a Phi-derivable approximation with its
Hartree terms. The evidence that the pieces form one conserving
approximation is the energy conservation of the runs (`tests/holstein.rs`,
H1, H13 and H22); the evidence that the probe is its response is the
order in `g` of item 3 below.

*No analytic kernel and no Drude row.* The stationary free reference of
12.1 is an electronic lattice: `is_stationary_free` reads the lattice,
so the electronic lattice of a phonon table passes the test at any `g`,
while its response at `g != 0` is not the analytic kernel. The probe of
a phonon table therefore solves every source, at `g = 0` as well, and
`write_probed` takes `certified = false`: the file has the rows of the
windowed kernel at the positive frequencies, as the bubble file of a
phonon table has, whose Drude row `optical_conductivity_file_rows`
refuses by the same rule. At `g = 0` on a stationary free lattice with
decoupled bands the probe kernel then stands against the bubble kernel
as in 12.4, item 1, where the electronic table solves nothing.

The checks of 12.4 extend to the phonon tables: the cases S19-1 to
S19-5 of `tests/optical.rs`, the unit tests of `src/run/probe.rs` and
the golden standard `v5-optical-conserving-holstein`; the numbers are
in `docs/acceptance/v5-index.md`, section 5.

1. *The unperturbed probe.* Without its step the probe is the
   real-time stages of the main solve, bit for bit, for `migdal`,
   `2b+migdal` and `2b+migdal+cross`: on the grid of the run and on a
   shorter probe grid, whose step is the step of the run (12.2).
2. *`g = 0`.* (S19-1) `[hubbard-holstein]` at `g = 0` under `2b+migdal`
   and `[lattice]` under `2b` on the same lattice write the same
   conserving file: the Migdal part adds zero. (S19-1b) On the free
   ring the conserving file of `[holstein]` at `g = 0` stands against
   its bubble file, a check of convergence as S14-11, since the probe
   solves what the electronic table takes from the analytic kernel.
3. *The order in `g`.* (S19-2) Under Migdal the conserving file and
   the bubble file differ already at `g = 0`, by the discretization of
   item 1 of 12.4. The difference at `g` minus the difference at
   `g = 0`, row by row, is the vertex correction, of the order `g^2`:
   its change under the halving of `g` fixes the exponent at `2`, and
   the files of the main run do not change with the level of the
   response.
4. *The smoke cases and the threads.* (S19-3) `2b+migdal` and
   `2b+migdal+cross` write the file with the rows of their window.
   (S19-4) One thread and two threads give the same file, byte for
   byte.
5. *The raw kernel.* (S19-5) At `g = 0` on the free reference cell the
   raw kernel misses the bubble kernel by half a step, first order in
   the step, as in the unit test of item 1: the phonon tables take the
   probe of the electronic tables unchanged. At `g != 0` the difference
   carries the vertex correction and does not vanish with the step, so
   the check is made at `g = 0` alone.

*Status*: the theory of V14 (2026-12-09), written before the
implementation under the design principle 4 of the v4 plan and revised
after the Oracle round on blocking problems (five findings, all
confirmed against the code) and after the onset of 12.1 was derived from
the solver. Implemented as written; the record is
`docs/acceptance/v4-index.md`, section 14. The theory of V19
(2026-12-10), the section 12.5 and the step of the probe grid in 12.2,
was written before its implementation under the design principle 4 of
the v5 plan and revised after its Oracle round on blocking problems
(three findings, all confirmed against the code: the step of the probe
grid, the baseline of the order in `g`, the phonon solver workspaces of
the cross diagram in the memory estimate); the record is
`docs/acceptance/v5-index.md`, section 5.
