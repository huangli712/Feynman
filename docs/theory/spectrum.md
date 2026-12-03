# The spectral function and the bond current (P14)

The time-resolved spectral function of a two-time function
(`src/observables/spectrum.rs`), the phonon spectral function on the
same module, and the bond current of a real-space cluster
(`src/observables/current.rs`). The transforms use the Fourier
transform of the library (`kadanoffbaym::fourier::fft`).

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
