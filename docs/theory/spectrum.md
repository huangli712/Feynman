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
