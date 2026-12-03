# The lattice Holstein model in the Migdal approximation (P12)

The self-consistent Migdal approximation of the lattice Holstein model
(`src/sigma/migdal.rs`) and the Hubbard-Holstein combination
(`src/sigma/hubbard_holstein.rs`): the model, the coherent phonon
displacement with its instantaneous field, the free phonon propagator,
the polarization, the phonon Dyson equation and the self-energy, the
energy and phonon observables (`src/observables/phonon.rs`) and the
exact-diagonalization reference (`src/ed/holstein.rs`). The electrons
are those of `lattice.md` (the Bloch Hamiltonian, the k grid, the
cell-periodic gauge); the kernels are those of P4 (`bubble1_step`,
`bubble2_lines_step`); the signs and the `i` factors follow the
library's `bubble1`, `bubble2` and `green_single_pole` and the phonon
equations of the library's `examples/holstein`.

## 1. The model

The electrons of the lattice (`lattice.md`, section 2) couple to one
phonon branch of the momentum `q` and the frequency `Omega_q`. With
`N` the number of cells, `X_q = b_q + b^dag_{-q}` and
`P_q = -i (b_q - b^dag_{-q})`, so that `[X_q, P_{q'}] = 2 i delta_{q,-q'}`,

```math
H_ph = sum_q Omega_q ( b^dag_q b_q + 1 / 2 )
     = 1 / 4 sum_q Omega_q ( X_q X_{-q} + P_q P_{-q} - 2 ),
```

```math
H_ep = 1 / N sum_q g_q X_q n_{-q},
    n_q = sum_{k sigma a} c^dag_{k + q, a sigma} c_{k a sigma},
```

the coupling `g_q` is real (`g_{-q} = g_q`) and acts on the total
density of the cell, summed over the spins and the site-orbitals `a`;
`a` runs over the `s` site-orbitals of the cell. The on-site Holstein
coupling is `g_q = g`; a non-constant `g(q)` is a coupling extended in
space and is given by one value per q point, like `Omega_q` (Einstein
phonons: a constant). The operator equations of motion are linear,

```math
d X_q / dt = Omega_q P_q,
    d P_q / dt = - Omega_q X_q - 2 g_q n_{-q} / N.
```

The Hamiltonian is written with `X = b + b^dag`; the library normalizes
the displacement as `(b + b^dag) / sqrt(2)`, so every free propagator
below is twice the library's `green_single_pole`.

## 2. The coherent displacement and its field

The initial state is a translation-invariant equilibrium, so
`<n_q> = N n delta_{q 0}` and only the mode `q = 0` is displaced,
`<X_0 (t)> = N x (t)` with `x (t)` the displacement per cell. It obeys
the classical equation of motion

```math
x'' + Omega_0^2 x = - 2 Omega_0 g_0 (t) n (t),
    n (t) = < N_op > / N,
```

with the equilibrium `x_0 = - 2 g_0 n_0 / Omega_0` (`g_0`, `n_0`: the
initial coupling and the density of the self-consistent Matsubara
result). Written for the deviation from the equilibrium, the source
vanishes in an undriven run and `x (t)` stays at `x_0` exactly:

```math
x (t) = x_0 + int_0^t ds D0^R_0 (t, s) [ g_0 (s) n (s) - g_0 n_0 ],
    D0^R_0 (t, s) = - 2 sin Omega_0 (t - s),
```

```math
p (t) = x' (t) / Omega_0 = - 2 int_0^t ds cos Omega_0 (t - s) [ g_0 (s) n (s) - g_0 n_0 ],
```

both integrals by the Gregory weights of the solver order on the real
time steps (the retarded kernel vanishes at `s = t`, so the step does
not need its own density). The mean field of `H_ep` shifts the energy of
every electron by `g_0 (t) x (t)`: the approximation adds `g_0 x` to the
diagonal of `h_eff` of every `(k, sigma)` (the Matsubara slot: `g_0 x_0`).

## 3. The free phonon propagator

The propagator per cell of the mode `q`,

```math
D0_q (1, 2) = - i < T X_q (1) X_{-q} (2) > / N = 2 D_single_pole (Omega_q),
```

is built by the library's `green_single_pole` and scaled by two on every
step; with `n_B = n_B (Omega_q)`,

```math
D0^M (tau) = - [ e^{Omega tau} n_B - e^{-Omega tau} (n_B + 1) ],
    D0^< (t, t') = - i [ (n_B + 1) e^{-i Omega (t - t')} + n_B e^{i Omega (t - t')} ],
    D0^R (t, t') = - 2 sin Omega (t - t') theta (t - t').
```

The phonon number of a free mode follows from the second moments,
`< X^2 > = < P^2 > = 2 n_B + 1` and `b^dag b = ( X^2 + P^2 - 2 ) / 4`.

## 4. The Migdal equations

The polarization of the mode `q` is the density bubble of the two spins
with one vertex product at its ends (the explicit spin sum, no factor
2; the normalized k weights `w_k`):

```math
Pi_q (1, 2) = - i sum_{sigma k} w_k g_q (1) g_q (2) sum_a G^{a a}_{k sigma} (1, 2) G^{a a}_{k + q, sigma} (2, 1),
```

that is `Pi_q = g_q g_q P_q` with `P_q = - i < T delta n_q delta n_{-q} >_c / N`
by Wick's theorem; the orbital sum is over the diagonal elements
because the coupling is a scalar acting on the total density. The
Green's functions are taken in the cell-periodic gauge of `lattice.md`,
section 4. `Pi_q` is formed by `bubble1_step` with the weight `- w_k`
(the kernel writes `i G (1, 2) G (2, 1)`), summed over the spins and
the k points, then scaled by `g_q` at the two time arguments of every
element (`g_q` constant in time: the product `g_q^2`).

The phonon propagator `D_q = - i < T delta X_q delta X_{-q} > / N` of
the fluctuations around the displacement solves the Dyson equation

```math
[ 1 - D0_q * Pi_q ] D_q = D0_q,
```

written for the VIE2 of the library (`X + F * X = Q`) as

```math
F_q = - D0_q * Pi_q,
    F_q^{cc} = - Pi_q * D0_q,
    Q_q = D0_q,
```

`D0_q` and `Pi_q` are their own hermitian-conjugate partners
(`X_{-q} = X_q^dag`, `n_{-q} = n_q^dag`), so the convolutions take each
operand twice. The Matsubara component of the kernels is
`conv_mat` (the sign `Bose`), a real time step is `convolution_timestep`
after `clear_step` (the library overwrites the retarded row and
accumulates the left-mixing row and the lesser column), and the solve is
`vie2_mat`, the start-up block `0..=k` by `vie2_start` and a propagation
step by `vie2_timestep_ws` with a reset workspace, as for the ladders of
`kpoint_ladder.md`. The two kernels differ in the order of their
operands (`D0 * Pi` against `Pi * D0`): the library solves the retarded
row in the right-acting form with `F^{cc}`, so a partner equal to `F`
would solve another equation. The polarization of the whole start-up
block is built before its kernels: the convolution of a step below the
order reads the polarization at the step of the order.

The self-energy carries one vertex product per diagram and is a matrix
in the site-orbitals of the cell:

```math
Sigma^{a b}_{k sigma} (1, 2) = i sum_q w_q g_q (1) g_q (2) D_q (1, 2) G^{a b}_{k - q, sigma} (1, 2),
```

formed by `bubble2_lines_step` from the set `g_q g_q D_q` (the step of
`D_q` scaled by the vertex product at its two time arguments) and the
cell-periodic copy of the step, then restored to the gauge of the
solver. The instantaneous part is the field `g_0 x` of section 2 alone.

The entries of the approximation follow the driver: the Matsubara entry
builds `Pi^M`, the kernels and `D^M` for every `q` and writes `Sigma^M`
and the field `g_0 x_0` with `n_0` the density of the input; the
start-up entry does the same on the steps `0..=k` (the polarization of
the whole block first, then its kernels, before `vie2_start`); a
propagation step does it for its step alone. The quantities `D_q`,
`g_q g_q D_q` and `D_q * Pi_q` of the latest entry and the displacement
are kept for the observables.

The Hubbard-Holstein approximation is the sum of the second Born
self-energy of `lattice.md` (its Hartree-Fock block included) and the
Migdal self-energy: `Sigma = Sigma^{(2)} + Sigma^M`, `h_eff = h +
Sigma^{HF} + g_0 x`. Both parts are evaluated from the same input; the
Migdal part accumulates into the `Sigma` the second Born part wrote. The
two limits are exact: `g = 0` leaves the second Born alone, `U = 0`
leaves the Migdal approximation alone. A lattice with a non-local `V`
term is rejected (the second Born in momentum space takes the on-site
`U` only).

## 5. The energies and the phonon observables

All quantities are per cell. The electron-phonon interaction energy is
the full expectation value of `H_ep` (no `1 / 2`: `H_ep` is linear in
`X` and in `n`, unlike `H_U`), the coherent term and the Migdal
correlation term:

```math
E_ep = g_0 x n + E_ep^corr,
    E_ep^corr = i sum_q w_q ( D_q * Pi_q )^< (t, t) = Tr [ Sigma^M G ],
```

the correlation part is the equal-time `Tr [ Sigma^M G ]` of the Migdal
self-energy with the screened propagator (no `1 / 2`: the displacement
and the density are different fields, unlike the two spins of `H_U`).
The term with the free propagator alone, `i sum_q w_q ( D0_q * Pi_q )^<
(t, t)`, is its Born approximation and does not conserve the energy:
with it the total energy of the quench and ramp cases drifts by `8e-3`
per cell at the solver order 4, with the screened form by `1.5e-4`
(`docs/acceptance/p12-cases.md`, H1 and H6).

The second moments of a local oscillator `X_R`, `P_R` are the coherent
parts and the fluctuations summed over the modes with the weights `w_q`:

```math
< X_R^2 > = x^2 + sum_q w_q i D_q^< (t, t),
    < P_R^2 > = p^2 + sum_q w_q ( i / Omega_q^2 ) [ d_1 d_2 D_q^< ] (t, t),
```

`d_1 d_2` the derivative with respect to the two time arguments on the
diagonal (`P_q = X'_q / Omega_q`): a single one-sided mixed difference of
the imaginary part of `D_q^<` on the four points of the side of the
diagonal with more steps (`momentum_fluctuation`; the even symmetry of
`Im D^<` under the exchange of its two arguments serves both sides), in
the Matsubara slot `deriv1_matsubara` twice. Two one-sided derivatives
in a row (the right derivative along the column, then the left one along
the row) amplify the irregularities of a propagated propagator by
`( sum |w| / h )^2` and lose the fluctuation of a solved phonon; the
single mixed difference amplifies them by `36 / h^2` only. The phonon
number per cell and the phonon energy per cell are

```math
n_ph = ( < X_R^2 > + < P_R^2 > - 2 ) / 4,
    E_ph = Omega_0 ( x^2 + p^2 ) / 4 + 1 / 4 sum_q w_q [ Omega_q i D_q^< + i [ d_1 d_2 D_q^< ] / Omega_q ],
```

the energy is `sum_q w_q Omega_q ( N_ph,q + 1 / 2 )` with the mode number
`N_ph,q = ( < X_q X_{-q} > + < P_q P_{-q} > - 2 ) / 4`; the zero-point
term cancels the `- 2` of the number. For free phonons
`n_ph = sum_q w_q n_B (Omega_q)`. The displacement `x` and the momentum
`p` are output separately. There is no conservation law for the phonon
number; the conserved quantity after the drives stop is
`E_0 + E_U + E_ep + E_ph`, the one-particle energy `E_0 = sum_{k sigma}
w_k Re Tr[h_k rho_{k sigma}]` and the interaction energy `E_U` of
`lattice.md` (the second Born part alone in the Hubbard-Holstein case).

## 6. The workspace and the threads

One bosonic set with a `1 x 1` block per q point for each of `D0_q`,
`Pi_q`, `F_q`, `F_q^{cc}`, `D_q`, `g_q g_q D_q` and `D_q * Pi_q`, and
the cell-periodic copy of the step of `G`. The time stepping of a mode
needs the whole history of its own kernels and solution, so the q points
run in parallel in chunks (`threading.rs`), one VIE2 workspace and three
convolution workspaces of the library per chunk (`D0 * Pi`, `Pi * D0`,
`D * Pi`), the VIE2 workspace reset before every propagation solve; the
sums over `k` and over `q` stay in the grid order. The displacement is a
scalar history and is serial.

## 7. The exact-diagonalization reference

`ed/holstein.rs` diagonalizes the Holstein model of one or two sites
with local Einstein phonons truncated to `M` phonons per site:

```math
K = sum_{i j sigma} t_{i j} c^dag_{i sigma} c_{j sigma}
  + sum_i [ eps_i n_i + U_i n_{i up} n_{i down} - mu n_i ]
  + sum_i [ Omega_i ( b^dag_i b_i + 1 / 2 ) + g_i n_i ( b_i + b^dag_i ) ],
```

in the sectors of the total electron number tensor the phonon Fock space
of the truncation; the thermal state (`ed/model.rs`, `ed/hubbard.rs`) is
the grand-canonical trace over these sectors, the Boltzmann weights from
one global energy reference. The reference provides the densities, the
displacement `< X_i >`, the second moments `< X_i^2 >` and
`< P_i^2 >`, the phonon numbers, `< n_i X_i >`, the Matsubara Green's
function in the Lehmann representation and the exact real-time
evolution after a quench to a constant `K_1`. The truncation is
converged when the observables no longer change with `M`; the
approximation error curves of `docs/acceptance/p12-cases.md` report the
convergence table.
