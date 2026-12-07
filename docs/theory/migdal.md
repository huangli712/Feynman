# The lattice Holstein model in the Migdal approximation (P12)

The self-consistent Migdal approximation of the lattice Holstein model
(`src/sigma/migdal.rs`) and the Hubbard-Holstein combination
(`src/sigma/hubbard_holstein.rs`, `src/sigma/cross.rs`): the model, the coherent phonon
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
Pi_q (1, 2) = - i sum_{sigma k} w_k g_q (1) g_q (2) sum_{a b} G^{a b}_{k sigma} (1, 2) G^{b a}_{k + q, sigma} (2, 1),
```

that is `Pi_q = g_q g_q P_q` with `P_q = - i < T delta n_q delta n_{-q} >_c / N`
by Wick's theorem; the bubble of the total density is the trace of the
matrix product in the site-orbitals (`n_q` creates and annihilates on
every site-orbital of the cell, so the two lines of the bubble join
different site-orbitals as well as the same one; until the fix of
2026-12-05 the diagonal elements alone entered, which is the same for
one site-orbital per cell only; `tests/holstein.rs`, case H18, against
the real-space sum over every pair of sites). The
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
Sigma^{a b}_{k sigma} (1, 2) = i sum_q w_q g_{-q} (1) g_{-q} (2) D_{-q} (1, 2) G^{a b}_{k - q, sigma} (1, 2),
```

the line `G_{k - q}` with the mode `-q`, that is `g_q g_q D_q` with the
line `G_{k + q}`: the vertex at the first argument of `D_q` carries the
density `n_q`, as in the polarization (until the review of 2026-12-05
the line took the mode `q`, the same on a state with `D_q = D_{-q}`;
H19). The self-energy is formed by `bubble2_lines_step` from the set
`g_q g_q D_q` (the step of `D_q` scaled by the vertex product at its two
time arguments), the element of the mode `-q`, and the cell-periodic
copy of the step, into a scratch that is restored to the
gauge of the solver and added to `Sigma`: in the Hubbard-Holstein
combination `Sigma` carries the second Born part in the gauge of the
solver already (until the fix of 2026-12-05 the step of `Sigma` as a
whole was restored, which transformed the second Born part twice and
phased its off-diagonal site-orbital elements wrongly on a split basis;
H17). The instantaneous part is the field `g_0 x` of section 2 alone.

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
`U` only). This is the approximation `2b+migdal`; it leaves out the
second-order diagram with one `U` vertex and one phonon line.

### 4.1 The cross diagram

The approximation `2b+migdal+cross` (`src/sigma/cross.rs`) adds the
diagram of the order `U g^2`: the sunset with three fermion lines and
one phonon line, the mixed term of the second order in the effective
electron-electron interaction `U delta (1 - 2) + g^2 D (1, 2)` whose pure
terms are the second Born self-energy `i U U P G` and the Migdal
self-energy `i g^2 D G`. The vertices are diagonal in the site-orbitals
(`U` on one site-orbital, the phonon on the density of the cell), so the
lines join in the pairwise bubbles of `lattice.md`, section 5. The
closed diagram, the two electron bubbles of the spins `s` and `- s`
joined at the on-site `U` with the phonon line between their other
vertices, is the skeleton functional

```math
Phi^{cross} = - g^2 / 2 sum_q w_q sum_s sum_{a b c} int U_a (1) P^{s, a b}_q (1, 2) P^{-s, a c}_{-q} (1, 3) D_{-q} (2, 3),
    P^{s, a b}_q (1, 2) = - i sum_k w_k G^{a b}_{k s} (1, 2) G^{b a}_{k - q, s} (2, 1),
```

with `D_{-q}` the phonon propagator of the Migdal part: the bubble `P_q`
joins the phonon operator `X_{-q}` at its second argument (as the line
`G_{k - q}` joins the mode `- q` below), so the phonon line between the
two bubbles carries the index `- q` (until the re-review of 2026-12-05
the line carried the index `q`, from which the derivative with respect
to `G` gives two terms of the mode `q` and the rule of the polarization
gives `P_q * U * P_q`; the couplings are even in `q`, `g_q = g_{-q}`, so
the vertex product at the two ends of the line is the same in either
mode). Its derivative with
respect to `G` is the cross self-energy, the two orderings of the
vertices on the external line,

```math
Sigma^{cross, a b}_{k sigma} (1, 2) = i sum_q w_q G^{a b}_{k - q, sigma} (1, 2)
    [ U_a (1) g_{-q}^2 sum_c ( P^{-sigma, a c}_q * D_{-q} ) (1, 2)
    + U_b (2) g_{-q}^2 sum_c ( D_{-q} * P^{-sigma, c b}_q ) (1, 2) ],
```

the convolutions element by element: the site-orbital of `U` is the row
`a` of the first bubble and the column `b` of the second, both summed
over the site-orbital `c` of the phonon vertex, and the line `G_{k - q}`
goes with the mode `-q` as in the Migdal self-energy (until the review
of 2026-12-05 the second term took the row `b` and both terms the mode
`q`; H20); the second term is the adjoint of the first, and `Sigma`
obeys the adjoint relation of the self-energy on every lattice. `- 2`
times the derivative with respect to `D_q`, the
rule of the polarization `Pi_q` of the Migdal part, is the cross
polarization, added to `Pi_q` before the phonon propagator is solved
(`[ 1 - D0_q * ( Pi_q + Pi^{cross}_q ) ] D_q = D0_q`):

```math
Pi^{cross}_q (1, 2) = g_q (1) g_q (2) sum_s sum_{c d} ( P^{s}_{-q} * U * P^{-s}_{-q} )^{c d} (1, 2),
```

the total sum of the elements of the matrix convolution, `U` at the
internal argument: the phonon vertex at the first argument carries the
density `n_{-q}`, the one at the second `n_q`, which fixes the transfer
`- q` of both bubbles (the first enters as the transpose of
`P^{s}_q (1, 2)`, which is `P^{s}_{-q} (2, 1)`). For one site-orbital per
cell the bubbles are scalar and a lattice with inversion symmetry has
`P_{-q} = P_q`: both equations reduce to those with `P_q` alone. The
convolutions take each operand as its own hermitian-conjugate partner;
no symmetry of the lattice is assumed. Until 2026-12-05 the diagram
was restricted to one site-orbital per cell.

*The energy of the diagram* is split between the two interaction
columns. `E_ep` is evaluated with the total polarization `Pi_q +
Pi^{cross}_q` and so carries

```math
E_ep^{cross} = Re i sum_q w_q ( D_q * Pi^{cross}_q )^< (t, t),
```

which `KPointMigdal::extra_correlation_at` keeps apart. The equations of
motion of the diagram relate it to the Galitskii term of the self-energy,

```math
Re Tr[ Sigma^{cross} G ] = 2 E_U^{cross} + E_ep^{cross},
```

so the Hubbard column takes

```math
E_U^{cross} = 1 / 2 Re Tr[ Sigma^{cross} G ] - E_ep^{cross} / 2,
```

the first term the library's `correlation_energy` of `Sigma^{cross}`
with `G`. The three pieces of one functional keep the run conserving:
after the quench `U: 1 -> 2` at `g = 0.4` on the ring of four sites the
drift of `E_0 + E_U + E_ep + E_ph` per particle with the diagram is
`4.1e-5` at the solver order 4, the plain run's `4.4e-5`, against
`2.4e-3` with the Galitskii term alone in `E_U` (`tests/holstein.rs`,
H13). There is no instantaneous part.

The sign is fixed by the exact diagonalization: on the atom at `mu = 0.3`
e (0, g)`, per `U g^2` is `-1.5` without the diagram and within `3.5e-2`
with it (H11); the `2b + migdal` run misses the term. On the atom of two
sites of one cell (the hopping `- 0.3`, the one oscillator of the cell
acting on the density of both sites) the same mixed difference per
`U g^2` is `- 0.36` at the worst without the diagram and `4.8e-2` with
it, against the exact diagonalization of the shared oscillator (H14).

*Remarks* :

`U = 0` or `g = 0` gives zero exactly (H12). The vertices sit at the time
arguments of the blocks they belong to: `U` and `g_q` at the two time
arguments of the self-energy and of the polarization, `U` at the internal
argument of the polarization convolution. The diagram takes every
lattice of the model, several site-orbitals per cell included (H14 to
H16). The
approximation stays what its parts are (the second Born in `U`, the
Migdal part for the phonons): the error of the order `U^3` of the second
Born part and that of the Migdal part remain, the diagram removes the
term of the order `U g^2` alone.

## 5. The energies and the phonon observables

All quantities are per cell. The electron-phonon interaction energy is
the full expectation value of `H_ep` (no `1 / 2`: `H_ep` is linear in
`X` and in `n`, unlike `H_U`), the coherent term and the Migdal
correlation term:

```math
E_ep = g_0 x n + E_ep^corr,
    E_ep^corr = i sum_q w_q ( D_q * Pi_q )^< (t, t) = Tr [ Sigma^M G ] + E_ep^{cross},
```

with `Pi_q` the total polarization: the correlation part is the
equal-time `Tr [ Sigma^M G ]` of the Migdal self-energy with the screened
propagator, plus `E_ep^{cross}` of the cross diagram when the cross
diagram is part of the approximation (zero otherwise; section 4.1), with
no `1 / 2`: the displacement and the density are different fields,
unlike the two spins of `H_U`.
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
`lattice.md` (the second Born part alone in the `2b+migdal` case; the
`2b+migdal+cross` case adds the cross diagram's `E_U^{cross}` of section
4.1 to it, and `E_ep` its `E_ep^{cross}`).

## 6. The workspace and the threads

One bosonic set with a `1 x 1` block per q point for each of `D0_q`,
`Pi_q`, `F_q`, `F_q^{cc}`, `D_q`, `g_q g_q D_q`, `D_q * Pi_q` and, when
an extra polarization is given, `D_q * Pi^{cross}_q` of section 4.1, and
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
