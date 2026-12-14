# The spectral function, the bond current and the FDT residual (P14, V16)

The time-resolved spectral function of a two-time function
(`src/observables/spectrum.rs`), the phonon spectral function on the
same module, and the bond current of a real-space cluster
(`src/observables/current.rs`). The transforms use the Fourier
transform of the library (`kadanoffbaym::fourier::fft`). Section 6 defines
the pointwise residual of the fluctuation-dissipation theorem and its
reference (`src/observables/diagnostics.rs`).

## 1. The Wigner transform on the two-time grid

A time-resolved spectrum needs the Wigner transform of the retarded
component at an average time `t_avg` and a relative time `tau`,

```math
G^R (t_avg + tau / 2, t_avg - tau / 2),
```

and both arguments must be grid points. The average time is the step
`t_avg = T h` with the step `h` and the library step `T`, and the
relative time runs over the even multiples of the step,

```math
tau_s = 2 s h,
    G^W (T, tau_s) = G^R (T + s, T - s),
    s = 0, ..., S,
```

so that the arguments are the steps `T +- s`. The window of the
transform is the half-length `S`: it needs `S <= T <= nt - S`, and a
longer window resolves finer structures at the price of a shorter range
of average times. The relative-time spacing is `2 h`, so the
Nyquist frequency is `pi / (2 h)`.

## 2. The window, the endpoint weight and the frequency grid

The window is the one-sided Hann window on the relative time,

```math
w_s = [ 1 + cos (pi s / S) ] / 2,
    w_0 = 1,
    w_S = 0,
```

which vanishes with a continuous derivative at the end of the window
and leaves the equal-time value untouched. The relative time `tau = 0`
is the endpoint of the half-line transform, so it carries the half
weight (section 3): the weights of the transform are

```math
c_s = 2 h w_s (s >= 1),
    c_0 = h.
```

The weighted sequence is padded with zeros to the even length `N`
(`N >= 2 (S + 1)`) and transformed by the library's `fft` in the
backward direction (the exponent `e^{+ 2 pi i s k / N}`, unnormalized):

```math
G~ (T, omega_k) = sum_{s = 0}^{S} c_s G^W (T, tau_s) e^{i omega_k tau_s},
    omega_k = pi k / (N h),
    k = -N / 2 + 1, ..., N / 2,
```

the frequencies in the symmetric order of the spectrum; the spacing is
`Delta omega = pi / (N h)` and the Nyquist frequency `pi / (2 h)`. The
sequence of index `k` of the transform is the frequency `omega_k` for
`k <= N / 2` and `omega_{k - N}` for `k > N / 2`.

## 3. The spectral function and the sum rule

The spectral function is the anti-Hermitian part of the transformed
retarded function,

```math
A (T, omega) = i [ G~ (T, omega) - G~ (T, omega)^dag ] / (2 pi),
```

a Hermitian matrix in the site-orbitals of the block (the off-diagonal
elements `A_ab` included); on the diagonal it is
`- Im G~_aa / pi`. The sum rule of the diagonal elements follows from
the discrete transform alone: the sum over the full frequency grid
picks the relative time `tau = 0`,

```math
sum_k G~ (T, omega_k) e^{-i omega_k tau_s} = (2 pi / (2 h)) c_s G^W (T, tau_s)
    (the term `tau_s = 0` only),
```

so with `G^R_aa (t, t) = - i` of the library

```math
int A_aa (T, omega) d omega = sum_k A_aa (omega_k) Delta omega
    = - Im [ h G^R_aa (T, T) ] / h = 1
```

and `0` for `a != b`: the sum rule holds exactly on the full grid,
whatever the window, and a frequency cutoff narrower than the Nyquist
frequency removes the weight outside it. The truncation of the relative
time and the window broaden the peaks: the resolution of the spectrum
is that of the window, about `2 pi / (2 S h)`.

The spectral function of the retarded component is positive for the
fermionic Green's function only approximately: the equal-time value
`G^R (t, t) = - i` is exact, but the Wigner transform of a non-stationary
propagator mixes the positive and negative frequency parts; the
positivity is not checked in this stage.

## 4. The phonon spectral function

The phonon propagator `D_q = - i < T X_q X_{-q} > / N` of
`migdal.md` is a bosonic two-time function with the `1 x 1` block of the
mode `q`; its spectral function on the same module is

```math
A_D (T, omega) = - Im D~^R (T, omega) / pi
```

with `X_q = b_q + b^dag_{-q}`. The retarded component vanishes at equal
times, `[X_q, X_q] = 0`, so the zeroth moment vanishes exactly on the
grid; the first moment is the equal-time commutator with the Hamiltonian
and equals `Omega_q + Omega_{-q}` (`2 Omega_q` for the reciprocal
dispersion of the free mode): the free mode has
`D0^R (tau) = - 2 sin (Omega tau)` for `tau > 0` and
`A_D = delta (omega - Omega) - delta (omega + Omega)`. The window and
the finite relative time turn the two deltas into the lobes of the
window; the first moment is reproduced to the accuracy of the discrete
derivative at `tau = 0` (the measured value in
`docs/acceptance/p14-cases.md`).

## 5. The bond current and the continuity equation

The bond current from the site-orbital `i` into the site-orbital `j`
is the particle number per time that flows along the hopping term
`t_ij c^dag_i c_j` (the spin sum), with the density matrix `rho` of the
library, `rho_ij = < c^dag_j c_i > = - i G^<_ij (t, t)`, and the hopping
`h_ij (t)` at the step (the physical one-particle Hamiltonian `h (t)`
without the chemical-potential shift):

```math
J_{i -> j} (t) = < i t_ij ( c^dag_i c_j - c^dag_j c_i ) >
    = 2 Im [ h_ij (t) rho_ij (t) ]
```

per spin. The currents are antisymmetric, `J_{j -> i} = - J_{i -> j}`,
and a diagonal element carries none. The continuity equation of the site
densities,

```math
d n_i / d t = i < [ H, n_i ] > = - sum_j J_{i -> j},
```
is checked in its integrated form

```math
n_i (t) - n_i (0) = - int_0^t dt' sum_j J_{i -> j} (t'),
```

with the Gregory weights of the solver order. The reference of the
integrated current is the exact density difference of the exact
diagonalization, `n_i (t) - n_i (0)`: no time-antisymmetric operator is
needed in the exact diagonalization. A cluster with an inversion
symmetry has no bond current (the current operator is odd); the cases
break it with the quench of an on-site energy.

## 6. The FDT residual and its reference (V16)

In equilibrium the lesser component obeys the fluctuation-dissipation
theorem (FDT) with the spectral function of section 3,

```math
G^< (t - t') = i int A (omega) f (omega) e^{- i omega (t - t')} d omega,
    f (omega) = 1 / ( 1 + e^{beta omega} ),
```

in the units of the library, `G^< (t, t) = i n`. Under a finite window the
transform of the lesser component is not `2 pi i f A` pointwise: the window
is a convolution in the frequency,

```math
G~^< (T, omega) = i int A (omega') f (omega') K (omega - omega') d omega',
    2 pi i f (omega) A~ (T, omega) = i f (omega) int A (omega') K (omega - omega') d omega',
```

with `K` the Fourier transform of the window, and the convolution does not
commute with the multiplication by `f`. The two sides agree for a single
pole alone, whose occupation is the same at every frequency. The residual of
`fdt_residual` (`src/observables/diagnostics.rs`) is therefore defined
against a reference that applies the theorem first:

```math
G^<_ref (tau_s) = i int A_ref (omega) f (omega) e^{- i omega tau_s} d omega,
    G~^<_ref (T, omega) = sum_{s = -S}^{S} c_s G^<_ref (tau_s) e^{i omega tau_s},
    r (T, omega_k) = [ Im G~^< (T, omega_k) - Im G~^<_ref (T, omega_k) ] / (2 pi),
```

with the samples `tau_s = 2 s hstep` and the weights of the two-sided
transform, `c_0 = 2 hstep` and `c_s = 2 hstep w_|s|`; `G~^<` is the
two-sided transform of the component itself at the same probe step and with
the same window. The residual is in the units of `f A`, whose integral over
the frequencies is the occupation of a diagonal element.

*Remarks* : *The reference*

Two sources of `A_ref` are used. A free system has the poles of its
one-particle Hamiltonian `h`, `A_ref,ab (omega) = sum_m U_am U_bm^* delta
(omega - xi_m)` with the eigenvectors `U` and the eigenvalues `xi_m`
measured from the chemical potential, and the reference samples are the
pole sum `i sum_m | U_am |^2 f (xi_m) e^{ - i xi_m tau_s }`, exact at every
sample. A correlated equilibrium state depends on the relative time alone,
so the retarded component of the same solution carries its spectral
function: `history_spectrum` reads the history `G^R (t, 0)` on every step
`t = 0 .. t_max`, weights it by the rectangle (`hstep / 2` at `t = 0`,
`hstep` elsewhere), transforms it on the padded grid of the even length
`nfft` (the frequencies `2 pi k / (nfft hstep)`, the Nyquist frequency
`pi / hstep`, the sum rule of section 3 unchanged), and takes the
anti-Hermitian part. `fdt_lesser` evaluates the integral of the theorem as
the sum over that grid at every sample `tau_s` (the samples obey
`G^< (-tau) = - G^< (tau)^dag` by themselves); `fdt_reader` hands the
samples to the two-sided transform. The reference takes the rectangle: a
shaped window
would multiply the history by its taper before the theorem is applied. The
window of the output is the Hann window of section 2.

*Remarks* : *The finite history*

The theorem is a convolution in time whose kernel decays as
`e^{ - pi | tau | / beta }`. A reference built from a history of the length
`t_max` lacks the tail of that kernel beyond the history: an error of the
reference alone, which grows exponentially with `beta`. The grid also cuts
the tails of the rectangle at the Nyquist frequency, a second error of the
reference: on the two levels of the unit test of the module it is
`2.6e-5` in the windowed spectrum at `beta = 1` with the history `10`
(`0.03` percent of the spectral scale) and `1.3e-4` at `beta = 5` with the
history `10`. On the free dimer
against the exact poles (hopping `1`, `mu = 0.1`, `hstep = 0.05`, the
window `S = 10`, the histories `1.5` and `3.0`), the deviation of the
reference is `7.6` and `2.5` percent of the spectral scale
`max | Im G~^< | / (2 pi)` at `beta = 5` and `0.32` and `0.27` percent at
`beta = 1`; the two references differ pointwise by `5.1` and `0.364`
percent. The residual is therefore asserted at `beta = 1`, and the
convergence of the reference is checked directly: the pointwise difference
of the two references (the histories `t_max / 2` and `t_max`) on the output
grid must not exceed a fifth of the residual threshold, for every
correlated case; the thresholds are frozen at no less than five times that
difference (`tests/properties.rs`, `docs/acceptance/v5-index.md`).

*Remarks* : *The two other properties*

The same solved `G` carries two further properties of a stationary state,
asserted in `tests/properties.rs` without a new function: the spectral
functions at two probe steps of an undriven run agree element by element
(time-translation invariance), and the moment of section 3 equals one on
the diagonal.

## 7. The equal-time two-particle correlations (V20)

The auxiliary two-time blocks an approximation keeps after its solve
(`SelfEnergy::auxiliaries`, `docs/acceptance/v4-contracts.md`, section 5)
are two-time functions on the contour. The observable `two_particle`
writes the Wigner transform of their retarded component on a window; the
observable `equal_time` writes their lesser component on the diagonal,
at every step of the run, with the selection of `two_particle` and no
Wigner parameter. The file `equal_time.txt` has one row per step, block
and element:

| model | columns |
|---|---|
| a cluster, a Kanamori vertex | `# t quantity channel i j re im` |
| a lattice-type model, the electronic blocks | `# t quantity channel q spin i j re im` |
| a lattice-type model, the phonon polarization | `# t quantity q re im` |

On a phonon table the selection decides between the last two rows:
without a channel the phonon polarization, with a channel the blocks of
the electronic part of `[hubbard-holstein]` (the rule of `two_particle`,
`v5-contracts.md`, section 8; V25b of the v5 plan).

with the codes of section 5.2 of the contract (`quantity` is `0`, `chi`
alone: `screened` is not a correlation function), `t = j hstep` on the
library steps `j = 0 .. nt` like `phonon_occupation.txt`, and the order
of the rows that of `two_particle.txt` without its frequencies: the
steps, then the blocks in the order the approximation lists them, then
the elements of a block in the order of the key `elements` (every
diagonal element when the key is absent). The Matsubara slot has no
row. The blocks are read after the main solve, at the entry of
`two_particle_file_rows` (`src/run/observables.rs`): the contour keeps
the whole history, so no callback of the driver is needed. The
approximations available are those of `two_particle`, the table costs
the reading of the stored blocks alone, and the memory estimate of the
run is unchanged (GW and the ladders build their susceptibilities and
their screened blocks at the first call since V23b, which the estimate
does not count; on the phonon tables the run exposes the blocks of the
electronic part only when a channel is named, V25b).

*Remarks* : *The component and its normalization*

A block is a bosonic two-time function in the units of the bubbles of
`vertex.md`: its source is a product of two lines,
`Q (1, 2) = - i G (1, 2) G (2, 1)` element by element, and `chi`, the
solution of its ladder or GW equation, has the same units. For two
bosonic operators the function

```math
chi (1, 2) = - i < T_c O (1) O' (2) >
```

has the lesser component `chi^< (t, t') = - i < O' (t') O (t) >`. On the
diagonal of a Hermitian channel, `O' = O`, the two operators commute and

```math
i chi^< (t, t) = < O (t)^2 >,
```

a real number. The observable writes the element as stored,
`chi^< (t, t)`, without the factor `i`: a diagonal element of a
Hermitian block lies in `im` alone, an off-diagonal element is `- i`
times a complex number.

This is the convention of the density bubbles, the polarization of GW,
the particle-hole sources and the phonon polarization of `migdal.md`,
whose second line is read at the reversed element (`bubble1_step` of
`src/kernels/bubble.rs`). The particle-particle source has the other
sign: `Phi^{pp}_{a b, c d} (1, 2) = - i [ G_{a c} G_{b d} - G_{a d}
G_{b c} ] (1, 2)`, two lines at the same element (`bubble2_lines_step`
with the weight `-1`), is `i < T_c (c_a c_b) (1) (c^dag_d c^dag_c) (2)
>`, and at equal times, with `G^< (t, t) = i rho` on both lines,

```math
- i Phi^{pp,<}_{a b, c d} (t, t) = < c^dag_d c^dag_c c_a c_b >
    = rho_{a c} rho_{b d} - rho_{a d} rho_{b c},
```

Wick's form on a free trajectory, the pair number `< n_a n_b >` on the
diagonal element `[a b], [a b]` of two distinct spin-orbitals. The row
of a `pp` block is read with `- i`, that of the other channels with
`i`; a ladder keeps the sign of its source.

For the polarization of GW on a cluster,
`P_{a b} (1, 2) = - i G_{a b} (1, 2) G_{b a} (2, 1)` (`gw.md`, section 2),
the operators are the densities `n_a` of the spin-orbitals. Wick's
theorem gives `< T_c n_a (1) n_b (2) >_c = G_{a b} (1, 2) G_{b a} (2, 1)`
at distinct arguments, and at equal times `G^< (t, t) = i rho` and
`G^> (t, t) = - i (1 - rho)`, with `rho_{a b} = < c^dag_b c_a >`, give

```math
i P^<_{a b} (t, t) = rho_{a b} (t) [ delta_{a b} - rho_{b a} (t) ]
    = < n_a (t) n_b (t) > - < n_a (t) > < n_b (t) >.
```

On the diagonal `i P^<_{a a} = n_a (1 - n_a)`, the fluctuation of the
occupation of a fermionic mode, and a free mode of energy `xi` gives
`f (xi) [ 1 - f (xi) ]`: the single pole fixes the factor. The unit
test of the module asserts that the rows are the elements of the block.
When the vertex vanishes, `chi` of GW is its source `P` and
`i chi^< (t, t)` is the connected density-density correlation of the
free trajectory; the cases of `tests/two_particle.rs` assert the formula
through the rows of the file of the GW dimer at `U = 0`, against the
density matrix of the same solve, and the single-mode value on a free
atom: `f (1 - f)` at the first step, and `rho (1 - rho)` at every step
with the occupation `rho` of the propagated state (the real-time
propagation of a free mode is not exactly stationary: the occupation of
the atom drifts by `4.4e-5` over the run at the order 2 on the grid of
the case). With the vertex on, `chi` is the solution of
the GW equation on the dressed lines and `i chi^< (t, t)` is the
equal-time value of that response: it has no form in terms of the
density matrix of the correlated state.

*Remarks* : *What the series is, per approximation*

- `gw`: the susceptibility of the density channel on the dressed lines
  (`gw.md`, section 2); on a lattice the blocks `chi^{sigma sigma'}`
  per q point and spin (`lattice.md`, section 6). Read with `i`.
- `tph`: the resummed particle-hole ladder (`tph.md`). Its source is a
  density bubble, `- i G_{p q} (1, 2) G_{s r} (2, 1)` (`vertex.md`,
  section 5), and `i chi^< (t, t)` is the equal-time value of the
  correlation function of the pair `c^dag_p c_r` that the ladder
  approximates.
- `tpp`: the resummed particle-particle ladder (`tpp.md`), in the
  convention of its source: `- i chi^< (t, t)` is the equal-time value
  of the pair correlation function the ladder approximates.
- `migdal`, `2b+migdal`: the polarization `Pi_q` of the phonon mode
  `q`, scaled by the coupling at its two times,
  `g_q (t) g_q (t') Pi_q (t, t')`; `i chi^< (t, t)` is `g_q (t)^2` times
  the equal-time value of the density bubble of the cell (`migdal.md`).
  `2b+migdal+cross` adds the cross polarization to the same block,
  `g_q (t) g_q (t') Pi_q + Pi_q^{cross}`, the phonon factor of its
  Migdal self-energy; the reading of the bubble alone holds for the
  first two.
- `toa`: the truncated ladder `T = Q - Q V Q` (`toa.md`, section 4) in
  the channels `pp` and `ph`, on a cluster, on a Kanamori table and on
  a lattice; its equal-time value carries the first two terms of the
  ladder series alone, in the sign of its source, and is not a positive
  quantity.
- `flex`: the GW solution and the resummed `pp` and `ph` ladders on a
  cluster and on a lattice (`flex.md`), the resummed `pp` ladder and the
  full-vertex particle-hole ladder of a Kanamori table; no truncated
  block.
- `hf`, `2b` and every approximation that keeps no block: the
  observable is a configuration error, as `two_particle` is.

*Remarks* : *A diagnostic of an instability alone*

In a stationary state `i chi^< (t, t)` does not depend on `t`. After a
quench it moves: a stable mode oscillates between bounds, and a mode of
imaginary frequency `i gamma` grows as `e^{2 gamma t}` where its growth
is exponential. A growth sustained over the whole run is compatible with
an unstable mode of the state the approximation propagates; it is not a
proof of one, since a bounded oscillation also grows over a part of its
period (a free dimer whose hopping `J` is switched on at `t = 0` with
both spins on one site: the bubble value `n (1 - n)` of that site grows
as `sin^2 (2 J t) / 4` up to `t = pi / (4 J)` and returns, with a real
spectrum). The series is used as a diagnostic alone: no threshold is
asserted on it, no growth rate is extracted from it, and the value is
that of the two-time function of the approximation. The truncated
ladders of `toa` stop at the second rung, and a resummed ladder is not
the exact correlation function of the state. Where an exact value exists
it is reached through the acceptance cases of the approximation, not
through this table.

*Status*: theory written before the implementation (V20c of the v5
plan, 2026-12-11), revised after one round of Oracle on blocking
problems alone (2026-12-11): the sign of the particle-particle source,
the blocks of `flex`, the cross polarization of `2b+migdal+cross` and
the diagnostic of an instability.
