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

The frequency is a coupling: constant, or driven by the targets `omega`
(every q point) and `omega.i` of `[holstein]` (section 3.1). A driven
frequency needs `Omega_q (t) = Omega_{-q} (t) > 0` at every time, the
initial state included: `X_q = b_q + b^dag_{-q}`, and the definitions of
`b_q` and of the thermal state pair the two q points. The configuration
reports a lone `omega.i` whose q point is not self-inverse (`-q = q`
modulo the reciprocal lattice), unequal initial values of `q` and `-q`,
and a frequency that is not positive after the drive, before the run
(the exit code 1); the constructor of the model enforces the same rules.
The equations of motion above are those of a constant frequency.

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

With a driven frequency the same equation holds with `Omega_0 (t)` and
the constant `Omega_0` of the initial state in the normalization of `X =
b + b^dag` (section 3.1): the oscillator starts from `x_0` at rest and
is driven by the full source `- 2 Omega_0 g_0 (t) n (t)`
(`Holstein::displacement_driven`). The deviation form alone would miss
the coherent response of a pure frequency quench: the equilibrium at the
frequency `Omega_1` is `x_0 Omega_0^2 / Omega_1^2`, not `x_0`.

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

### 3.1 A driven frequency

With `Omega_q (t)` the free mode is the regular phase-space propagation
`x' = p`, `p' = - Omega_q (t)^2 x` (unit mass) of the thermal state of
the initial frequency `Omega_0 = Omega_q (t <= 0)`, in the normalization
`X = sqrt(2 Omega_0) x` that the initial state fixes (`[X, P] = 2 i`
with `P = sqrt(2 / Omega_0) p`, so `X' = Omega_0 P` at every time). With
`(u, v; u', v')` the classical propagator from `0` to `t` (`x (t) = u
x (0) + v p (0)`, `p (t) = u' x (0) + v' p (0)`, the determinant one),

```math
X (t) = u X_0 + v Omega_0 P_0,
```

```math
< X (t) X (t') > = (2 n_B + 1) (u u' + Omega_0^2 v v') + i Omega_0 (u v' - v u'),
    < X (tau) X_0 > = A (tau),    < X (tau) P_0 > = - i B (tau),
```

```math
A (tau) = (n_B + 1) e^{- Omega_0 tau} + n_B e^{Omega_0 tau},
    B (tau) = n_B e^{Omega_0 tau} - (n_B + 1) e^{- Omega_0 tau},
```

with `n_B = n_B (Omega_0)` and the primes marking the earlier time. The
components the library stores follow (`free_driven` of
`src/sigma/migdal.rs`):

```math
D0^< (t, t') = - i (2 n_B + 1) (u u' + Omega_0^2 v v') + Omega_0 (u v' - v u'),
    D0^R (t, t') = 2 Omega_0 (u v' - v u'),
```

```math
D0^lmix (t, tau) = - i u A (tau) - Omega_0 v B (tau),
```

and `D0^M (tau)` is the equilibrium of the initial state, unchanged. At
a constant frequency `(u, v) = (cos Omega t, sin Omega t / Omega)` and
the formulas reduce to those above: the two paths agree to `6e-14` on
every stored element
(`sigma::migdal::tests::free_propagator_of_a_constant_frequency_through_the_phase_space`).
After the quench `Omega_0 -> Omega_1` at `g = 0`, `< X^2 > (t) = (2 n_B
+ 1) [ cos^2 Omega_1 t + (Omega_0 / Omega_1)^2 sin^2 Omega_1 t ]` and
`D0^R (t, t') = - 2 (Omega_0 / Omega_1) sin Omega_1 (t - t')`: the
equal-time commutator is kept
(`sigma::migdal::tests::frequency_quench_of_the_free_mode`, `1e-13`).

*Remarks* : *The propagator*

`Holstein::propagator` integrates the two fundamental solutions and the
response `w` to a constant unit source (`w'' + Omega (t)^2 w = 1` from
rest) by the classical Runge-Kutta of the order 4 on the real-time
steps; the sub-steps of a step double until the states of `sub` and
`2 sub` sub-steps agree to `1e-13`
(`model::holstein::tests::propagator_of_a_constant_frequency`: `3e-13`
against the closed form). The scalar bosonic Dyson equation of the
library with `h = Omega (t)` keeps the occupation and accumulates the
phase of `b` alone; it does not describe a frequency quench and is not
used.

*Remarks* : *The displacement*

The coherent mode obeys `x'' + Omega_0 (t)^2 x = - 2 Omega_0 g_0 (t) n
(t)` from `x_0` at rest. With `w` the response to a unit source and
`v (t) u (s) - u (t) v (s)` the kernel from `s` to `t` (the determinant
one),

```math
x (t) = u (t) x_0 + Omega_0^2 x_0 w (t) - 2 Omega_0 int_0^t ds [ v (t) u (s) - u (t) v (s) ] [ g_0 (s) n (s) - g_0 n_0 ],
```

the constant part `- 2 Omega_0 g_0 n_0` of the source through `w` (no
quadrature), the deviation by the Gregory weights of the solver order on
the steps, as in section 2; `p = x' / Omega_0`. At a constant frequency
this is the deviation form of section 2 (`9e-14`,
`model::holstein::tests::driven_displacement_reduces_to_the_constant_one`).
Under the quench `Omega_0 -> Omega_1` at a constant coupling and
density, `x (t) = x_0 [ Omega_0^2 + (Omega_1^2 - Omega_0^2) cos Omega_1 t
] / Omega_1^2` (`model::holstein::tests::frequency_quench_moves_the_displacement`).
A frequency that is driven takes the time-dependent path from the
Matsubara stage on; a frequency driven to its own value reproduces the
constant path: `G` to `2e-15`, the observables to `8e-13`
(`tests/holstein.rs` H21).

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
the whole block first, then its kernels, before `vie2_start`; the
sources `g_0 n - g_0 n_0` of the whole block before the displacements,
because the start-up rows of the Gregory weights read the sources up to
the order `k`: the displacement of a step `t < k` needs the density of
the later steps of the block); a propagation step does it for its step
alone. The quantities `D_q`, `g_q g_q D_q` and `D_q * Pi_q` of the latest
entry and the displacement are kept for the observables.

The Hubbard-Holstein approximation is the sum of the second Born
self-energy of `lattice.md` (its Hartree-Fock block included) and the
Migdal self-energy: `Sigma = Sigma^{(2)} + Sigma^M`, `h_eff = h +
Sigma^{HF} + g_0 x`. Both parts are evaluated from the same input; the
Migdal part accumulates into the `Sigma` the second Born part wrote. The
two limits are exact: `g = 0` leaves the second Born alone, `U = 0`
leaves the Migdal approximation alone. A lattice with a non-local `V`
term is taken since V21 of the v5 plan (until V21 it was rejected): the
second Born part takes the bonds as `lattice.md`, section 5, does, and
the Migdal part takes no electron-electron interaction at all. The
approximation `2b+migdal+cross` takes a bond of a site-orbital to
itself since V21b of the v5 plan, with the second diagram of the mixed
order (section 4.2), and refuses a bond between two site-orbitals. This
is the approximation `2b+migdal`; it leaves out the
second-order diagram with one interaction vertex and one phonon line.

### 4.1 The cross diagram

The approximation `2b+migdal+cross` (`src/sigma/cross.rs`) adds the
diagram of the order `U g^2`: the sunset with three fermion lines and
one phonon line, the mixed term of the second order in the effective
electron-electron interaction `V^{s s'}_q delta (1 - 2) + g^2 D (1, 2)`
whose pure terms are the second Born self-energy of `lattice.md`,
section 5, and the Migdal self-energy `i g^2 D G`. The electron-electron
vertex is the one of the second Born with bonds,
`V^{s s'}_q (t) = V (q, t) + U (t) delta_{s, -s'}`: a real symmetric
matrix over the site-orbitals at every step, the on-site `U` between
opposite spins alone, the bonds `V (q)` between every pair of spins; the
phonon vertex is the density of the cell. With bonds the mixed order has
two diagrams: the two-bubble one below and a same-spin exchange one, a
fermion line through the bond vertex and the two phonon vertices, of the
order `V g^2`, which vanishes for the on-site `U` alone (its two legs
carry opposite spins); section 4.2 adds it for a bond of a site-orbital
to itself. The
closed two-bubble diagram, two electron bubbles joined at the interaction
vertex with the phonon line between their other vertices, is the
skeleton functional

```math
Phi^{cross, dir} = - 1 / 2 sum_q w_q sum_{s s'} sum_{a b c d} int_C d1 d2 d3 V^{s s', a d}_q (1) P^{s, d b}_q (1, 2) P^{s', a c}_{-q} (1, 3) S_{-q} (2, 3),
    P^{s, a b}_q (1, 2) = - i sum_k w_k G^{a b}_{k s} (1, 2) G^{b a}_{k - q, s} (2, 1),
```

with `S_{-q} (2, 3) = g_{-q} (2) D_{-q} (2, 3) g_{-q} (3)` the phonon line
with its coupling at its two ends and `D_{-q}` the phonon propagator of
the Migdal part: the bubble `P_q`
joins the phonon operator `X_{-q}` at its second argument (as the line
`G_{k - q}` joins the mode `- q` below), so the phonon line between the
two bubbles carries the index `- q` (until the re-review of 2026-12-05
the line carried the index `q`, from which the derivative with respect
to `G` gives two terms of the mode `q` and the rule of the polarization
gives `P_q * V * P_q`; the couplings are even in `q`, `g_q = g_{-q}`, so
the vertex product at the two ends of the line is the same in either
mode). Its derivative with
respect to `G` is the cross self-energy, the two orderings of the
vertices on the external line,

```math
Sigma^{cross, a b}_{k sigma} (1, 2) = i sum_q w_q G^{a b}_{k - q, sigma} (1, 2)
    sum_r [ ( V^{sigma r}_q (1) ( P^{r}_q * S_{-q} ) (1, 2) J )_a
    + ( J ( S_{-q} * P^{r}_q ) (1, 2) V^{r sigma}_q (2) )_b ],
```

the matrix products over the site-orbitals, `J` the column of ones over
the site-orbital (the density of the cell at a phonon vertex; its
transpose, the row, in the second term): the
first term has the interaction vertex at the first time argument, on
the row `a` of the external line, and the phonon vertex at the second,
where it meets the end of that line; the second has the phonon vertex
at the first argument and the interaction vertex at the second, on the
column `b`; the column `J` sums the site-orbital at which the phonon
vertex meets the bubble, and `r` runs over the spin of the bubble, both
spins through the bonds, the opposite spin alone through the on-site
`U`. The phonon line `S_{-q}` carries its coupling at its two ends, so a
driven `g` is taken at the time arguments of the blocks, as `V^{s s'}_q`
is. The line `G_{k - q}`
goes with the mode `-q` as in the Migdal self-energy (until the review
of 2026-12-05 the second term took the row `b` and both terms the mode
`q`; H20); the second term is the adjoint of the first, and `Sigma`
obeys the adjoint relation of the self-energy on every lattice. `- 2`
times the derivative with respect to `D_q`, the
rule of the polarization `Pi_q` of the Migdal part, is the cross
polarization, added to `Pi_q` before the phonon propagator is solved
(`[ 1 - D0_q * ( Pi_q + Pi^{cross}_q ) ] D_q = D0_q`):

```math
Pi^{cross}_q (1, 2) = g_q (1) g_q (2) sum_{s s'} J ( P^{s}_{-q} * V^{s s'}_{-q} * P^{s'}_{-q} ) (1, 2) J,
```

the matrix convolution with the vertex `V^{s s'}_{-q}` at the internal
argument, between the two phonon vertices: the one at the first
argument carries the density `n_{-q}`, the one at the second `n_q`,
which fixes the transfer `- q` of both bubbles (the first enters as
the transpose of `P^{s}_q (1, 2)`, which is `P^{s}_{-q} (2, 1)`), and
the row and the column `J` sum the site-orbital of each bubble at its
phonon vertex. The four pairs of spins give four convolutions, two
with the on-site `U` added to the bonds (`s' = - s`) and two with the
bonds alone (`s' = s`). With `V = 0` the same-spin pairs vanish and
both equations are those of the on-site `U` alone,
`U_a (1) sum_c ( P^{-sigma, a c}_q * S_{-q} ) (1, 2)` and
`sum_s sum_{c d} ( P^{s}_{-q} * U * P^{-s}_{-q} )^{c d} (1, 2)`. For
one site-orbital per cell the bubbles are scalar and a lattice with
inversion symmetry has `P_{-q} = P_q`: both equations reduce to those
with `P_q` alone. The convolutions take each operand as its own
hermitian-conjugate partner; no symmetry of the lattice is assumed.
Until 2026-12-05 the diagram was restricted to one site-orbital per
cell; with bonds it is implemented for a bond of a site-orbital to itself
alone, with the exchange diagram (section 4.2).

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

`U = 0` or `g = 0` gives zero exactly (H12). The vertices sit at the
time arguments of the blocks they belong to: `U` and `g_q` at the two
time arguments of the self-energy and of the polarization, `U` at the
internal argument of the polarization convolution. The diagram takes
every lattice of the model, several site-orbitals per cell included
(H14 to H16), without bonds. The approximation stays what its parts
are (the second Born in `U`, the Migdal part for the phonons): the
error of the order `U^3` of the second Born part and that of the Migdal
part remain, the diagram removes the term of the order `U g^2` alone.

*Status*: the two-bubble term with bonds is implemented since V21b of the
v5 plan, together with the exchange diagram of the mixed order and the
ring of its polarization (section 4.2), for a bond of a site-orbital to
itself alone: a bond between two site-orbitals is refused by the
configuration and asserted by `Cross::new`. The combination has no
exact-diagonalization reference with bonds and phonons; its acceptance is
H24 to H26 of `tests/holstein.rs` (`docs/acceptance/v5-index.md`, section
12). `2b+migdal` takes every bond since V21.

### 4.2 The exchange diagram of the cross term with bonds (V21b)

The mixed order of section 4.1 is the second order of the effective
interaction between the densities, `W (1, 2) = V (t) delta_C (1 - 2) + S (1, 2)`,
`S` the phonon line of section 4.1 with its coupling at its two ends. In
the real-space form of `vertex.md`, section 3, the second order of two
interaction factors pairs their four density operators directly (the
two-bubble diagram of section 4.1) or in exchange (the diagram here).
With the factor `V` at the first argument of the self-energy the
exchange pairing gives, with the phonon vertices `q` and `g` and the
ends `p` and `b` of the bond vertex,

```math
X_{p q} (1, 2) = - sum_{b g} int_C d3 V_{p b} (t1) G_{p g} (1, 3) G_{b q} (1, 2) G_{g b} (3, 1) S_{q g} (2, 3),
```

and with the two factors exchanged (`S` at the first argument, `V` at
the second),

```math
X'_{p q} (1, 2) = - sum_{b g} int_C d3 S_{p b} (1, 3) G_{p g} (1, 2) G_{g b} (2, 3) G_{b q} (3, 2) V_{q g} (t2).
```

The factor is `- 1`, no `i` and no `2`: the direct pairing carries
`i (- i) = 1`, the exchange pairing one odd permutation more, and with
`S` replaced by a second instantaneous vertex each term is the exchange
term `- E` of the second Born with bonds (`lattice.md`, section 5). One
fermion line runs through the two external points, the bond vertex and
the phonon vertex. The three lines tie the indices `g` and `b` to the
spin `sigma` of the external line, so the bond couples `p` and `b` of
the same spin: through a bond alone (the on-site `U` couples opposite
spins and the diagram vanishes). The order is `V g^2`.

*The functional*: the diagram and the two-bubble term are the two
skeleton pairings of one functional,

```math
Phi^{cross} = Phi^{cross, dir} + Phi^{x},
Phi^{x} = - 1 / 2 sum_sigma < sum_{a b d e} int_C d1 d2 d3 V_{a b} (3) S_{e d} (2, 1) G_{b d, sigma} (3, 1) G_{d a, sigma} (1, 3) G_{a e, sigma} (3, 2) G_{e b, sigma} (2, 3) >_cell,
```

the direct part the functional of section 4.1 (named `Phi^{cross, dir}`
there since V21b; its prefactor is `- 1 / 2`, `S` carrying its two
`g`), `< ... >_cell` the sum over the sites of the real-space lattice
divided by the number of cells. The self-energy and the polarization of
the cross term are its two derivatives, and the approximation conserves
`N` and `E` only with both (below).

*The self-energy*: the inner time is shared by two lines (a phonon
vertex is a density operator, with two fermion legs), so the diagram is
not a convolution of the phonon line with one line: the two lines that
join one argument to the inner time form a composite bubble, and the
phonon line convolves it. In the cell-periodic gauge, every line of
the spin `sigma` of the external line `(k sigma)`,

```math
k3 = k1 + k2 - k,    Q = k1 - k3,    Q' = k1 - k,
B_X (1, 3) = - i G^{a d}_{k1} (1, 3) G^{d c}_{k3} (3, 1),
B_X' (3, 2) = - i G^{d c}_{k3} (2, 3) G^{c b}_{k2} (3, 2),
X^{a b}_{k sigma} (1, 2) = - i sum_{c d} sum_{k1, k2} w_{k1} w_{k2} V^{a c} (k - k1, 1) G^{c b}_{k2} (1, 2) ( B_X * S_{- Q} ) (1, 2),
X'^{a b}_{k sigma} (1, 2) = - i sum_{c d} sum_{k1, k2} w_{k1} w_{k2} V^{b d} (k2 - k, 2) G^{a d}_{k1} (1, 2) ( S_{Q'} * B_X' ) (1, 2),
```

with `S_Q (2, 3) = S_{- Q} (3, 2)`. The composite bubble is formed as
the polarization of section 4.1 is (`bubble1`: the forward line and the
reverse line paired point by point, the same Matsubara convention),

```math
B^< (t, t') = - i G_f^< (t, t') G_r^> (t', t),
B^> (t, t') = - i G_f^> (t, t') G_r^< (t', t),
B^{lmix} (t, tau) = - i G_f^{lmix} (t, tau) G_r^{rmix} (tau, t),
B^M (tau) = - G_f^M (tau) G_r^M (beta - tau),
```

`f` and `r` the forward line and the reverse line of the bubble in its
own time arguments, and then convolved with the phonon line (`C = A * B`,
`e` the earlier and `l` the later time),

```math
C^M (tau, tau') = int_0^beta du A^M (tau, u) B^M (u, tau'),
C^R (l, e) = int_e^l ds A^R (l, s) B^R (s, e),
C^< (e, l) = int_0^e ds A^R (e, s) B^< (s, l) + int_0^l ds A^< (e, s) B^A (s, l) - i int_0^beta du A^{lmix} (e, u) B^{rmix} (u, l),
C^{lmix} (l, tau) = int_0^l ds A^R (l, s) B^{lmix} (s, tau) + int_0^beta du A^{lmix} (l, u) B^M (u, tau).
```

In `X` the outer contraction runs over `c`, with the vertex `V^{a c}` at
the first argument and the line `G_{k2}`; in `X'` over `d`, with
`V^{b d}` at the second argument and the line `G_{k1}`. With the `- i`
of the composite bubble the outer contraction is the weight `- w^2` of
`bubble2` on the uniform grid. The two terms are the adjoint of one
another; one alone is not its own adjoint partner.

*The polarization*: the closed ring of `Phi^{x}` alternates between the
two ends of the bond and the two phonon vertices, so cutting its phonon
line gives a vertex correction of the polarization (the two-bubble term
has none). With the mode conventions of section 4.1 (`n_{-q}` at the
first argument, `n_q` at the second),

```math
Pi^{x}_q (1, 2) = g_q (1) g_q (2) sum_{sigma} sum_{k p} w_k w_p sum_{a b d e} int_C d3 V^{a b} (p + q - k, 3) G^{b d}_{k - q, sigma} (3, 1) G^{d a}_{k, sigma} (1, 3) G^{a e}_{p + q, sigma} (3, 2) G^{e b}_{p, sigma} (2, 3),
Pi^{cross}_q = Pi^{cross, dir}_q + Pi^{x}_q,
[ 1 - D0_q * ( Pi_q + Pi^{cross, dir}_q + Pi^{x}_q ) ] D_q = D0_q.
```

The density insertions change the adjacent electron momentum from `k`
to `k - q` and from `p` to `p + q`; the net momentum at the bond is
`+/- (p + q - k)`. With bonds the cross polarization of section 4.1 is
the direct part `Pi^{cross, dir}_q` alone.

*The energies*: the Galitskii relation of section 4.1 holds with the
exchange term in the self-energy and the vertex correction in the
phonon energy,

```math
Sigma^{cross} = Sigma^{cross, dir} + X + X',
E_ep^{cross} = Re i sum_q w_q ( D_q * ( Pi^{cross, dir}_q + Pi^{x}_q ) )^< (t, t),
Re Tr[ Sigma^{cross} G ] = 2 E_U^{cross} + E_ep^{cross},
E_U^{cross} = ( Re Tr[ Sigma^{cross} G ] - E_ep^{cross} ) / 2,
```

with `D_q` the same self-consistent propagator in every term. The
code needs no other term: `E_U^{cross}` is the `correlation_energy` of
the cross self-energy, the exchange term included, minus `1 / 2` of the
cross phonon energy, and the electron-phonon column is evaluated with
the total polarization `Pi_q + Pi^{cross, dir}_q + Pi^{x}_q`. The Hubbard
channel of the diagram, for the total double occupancy with a bond (V29
of the v5 plan), is the same relation for the on-site vertex alone: the
cross self-energy under the on-site vertex, `Sigma^{x, U}` (the two
direct terms at `U`), and the on-site part `Pi^{x, U}` of the
opposite-spin direct polarization,

```math
E_U^{x, U} = ( Re Tr[ Sigma^{x, U} G ] - E_ep^{x, U} ) / 2,
```

(`docs/theory/channels.md`, section 4).

*Conservation*: `N` follows from the phase invariance of the electrons
and `E`, once the drives have ended, from the time-translation
invariance of the common time, only when the self-energy and the
polarization are both taken from the one `Phi^{cross}` and the equations
are solved self-consistently; the self-energy `X + X'` alone would lose
the guarantee of `E`. The statement is for the continuous contour; the
drifts of the discrete propagation are the object of the acceptance.

*Cost*: with bonds the cross part holds the lines of the steps of one
composite bubble per pair of k points and spin for each of the two
orderings (the step records of `kernels::StepRecords`), the convolution
of each with the phonon line at every step, and the ring of the
polarization with its two inner sums over the k points for every mode:
two half rings per mode, spin and bond on the contour, and the step
records of their convolution. Without bonds none of it is formed, and
the files are those of the approximation with the on-site `U` alone.

*The hermitian halves of the ring*: the convolution of the library
rebuilds every operand outside its stored triangle from its
hermitian-conjugate partner, and this module passes each operand as its
own partner, which holds for a bubble with real weights alone. The
phase of the bond is therefore not carried by one half ring: with
`theta_k = k . R` the factor `2 cos (theta_p - theta_k)` of a bond of
amplitude `c` between a site-orbital and itself splits the ring into
two self-convolutions,

```math
a (t, t') = - i sum_k w_k cos (theta_k) G^{z a}_{k - q, sigma} (t, t') G^{a z}_{k, sigma} (t', t),
b (t, t') = - i sum_k w_k sin (theta_k) G^{z a}_{k - q, sigma} (t, t') G^{a z}_{k, sigma} (t', t),
Pi^{x}_q = - 2 g_q (1) g_q (2) sum_{sigma} sum_{terms} c (3) [ ( a * a ) + ( b * b ) ] (1, 2),
```

and `a` and `b` are their own hermitian-conjugate partners, like the
bubbles of the two-bubble term. Written with the complex phases the
ring is the same function, but its two operands are then the partners
of each other, and the convolution builds the start-up rows and the
near-diagonal columns from the wrong components: thermal equilibrium
is not stationary and the energy leaks in proportion to the ring. A
bond between two site-orbitals has no such form yet (its matrix half
rings are not their own partners either), so the configuration admits
a bond of a site-orbital to itself alone for `2b+migdal+cross`.

*Status*: the equations are those of the Oracle round of V21b
(2026-12-12), which replaced the first draft of this section (a
convolution of the phonon line with one line, and no polarization
term). Since V21b the code takes the diagram for a bond of a
site-orbital to itself (`src/sigma/cross.rs`: `contract_exchange` for
`X + X'` through the kernel `bubble2_lines_step`, `ring_lines` for the
halves above); the acceptance is `docs/acceptance/v5-index.md`, section
12 (the cases of `tests/holstein.rs` from H24 on).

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

With a driven frequency (section 3.1) the second moments give the energy
of every mode at the frequency of the step, and the number follows from
it (`observables::mode_energy_driven`, `mode_occupation_driven`):

```math
E_ph = [ x'^2 + Omega_0 (t)^2 x^2 ] / (4 Omega_0) + 1 / 4 sum_q w_q [ i d_1 d_2 D_q^< + Omega_q (t)^2 i D_q^< ] / Omega_0,
```

```math
n_ph = E (q = 0) / Omega_0 (t) + sum_q w_q E_q / Omega_q (t) - 1 / 2,
```

the first term the coherent `q = 0` mode (`x' = Omega_0 p`), the
constant the zero point of the modes (`sum_q w_q = 1`; the coherent
amplitude carries none). At a constant frequency both reduce to the
expressions above. The conserved quantity after the drives stop is the
same: on the ring of `N = 4` after the ramp `Omega: 1 -> 0.8` on `[0,
0.5]` at `g = 0.3`, `N` and `E_0 + E_ep + E_ph` per cell drift by `4.0e-3`
and `9.0e-3` on the quick preset, `6.4e-5` and `1.5e-4` on the release
preset (`tests/holstein.rs` H22), as after the ramp of `g` (H1).

## 6. The workspace and the threads

One bosonic set with a `1 x 1` block per q point for each of `D0_q`,
`Pi_q`, `F_q`, `F_q^{cc}` and `D_q`, and the scratch of the
self-energy. The screened propagator `g_q g_q D_q` is read by the
self-energy of every k point in the step of its writing alone: since
V23b of the v5 plan it is one buffer per chunk and the lines of the
steps per q point (`kernels::StepRecords`). The correlation terms `D_q * Pi_q` of section 5 and
`D_q * Pi^{cross}_q` of section 4.1 are not sets (V23 of the v5 plan):
the solve reads them nowhere and the energy reads the lesser component on
the diagonal alone, which is kept per step record; the whole term of a
step is one scratch contour per chunk. The cell-periodic copy of the step
of `G` exists for a basis of several positions alone: when every site of
the basis has the same position the phase is `1` and the approximation
reads `G` itself. The time stepping of a mode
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

## 8. The Zeeman field (V9)

`Pi_q = sum_sigma P_{q sigma}` with
`P_{q sigma} = -i sum_k w_k G_{k - q, sigma} G_{k sigma}` and
`Sigma_{k sigma} = i sum_q w_q G_{k - q, sigma} D_q` are spin-resolved: a
Zeeman field (`hf.md`, section 1) makes `G_{k up}` differ from
`G_{k down}` and the phonon couples to their sum; the equations are
unchanged (Z9 of `tests/zeeman.rs`: the polarization the approximation
keeps equals the bubble of the solved `G` summed over the spins).

## 9. The combination with GW and the ladders (V25)

Since V25 of the v5 plan `[hubbard-holstein]` takes six approximation
names more: `gw+migdal`, `tpp+migdal`, `tph+migdal`, and each of them with
`+cross`. An electronic approximation `X` of `[lattice]` (GW, the
particle-particle ladder, the particle-hole ladder) takes the place of the
second Born of section 4; the Migdal part and the cross diagram are those
of sections 4 to 4.2, unchanged.

*The functional.* The approximation is the sum of three skeleton
functionals of the same `G`:

```math
Phi [ G ] = Phi^X [ G ] + Phi^M [ G, D ] + Phi^{cross} [ G, D ],

    [ 1 - D0_q ( Pi^M_q + Pi^{cross}_q ) ] D_q = D0_q,

    Sigma = Sigma^X + Sigma^M + Sigma^{cross},
    h_eff = h + Sigma^{HF, X} + g_0 x.
```

`Phi^X` and `Sigma^X = delta Phi^X / delta G` are those of `[lattice]`
under `X`: the second Born (`lattice.md`, section 5), GW (`lattice.md`,
section 6) and the two ladders (`kpoint_ladder.md`, sections 1 to 3
without bonds and section 6 in the pair basis); the screened interaction
of GW and the ladders are built from the bubbles of the same `G`. `Phi^M`,
`Pi^M` and `Sigma^M` are section 4; `Phi^{cross}`, `Pi^{cross}` and
`Sigma^{cross}` are sections 4.1 and 4.2.

*The phonon side stays at the Migdal level.* `Pi^M` is the bare density
bubble of `G` and `Pi^{cross}` the bare-bubble terms of the cross diagram;
the screened interaction `W` of GW and the ladders `T` enter `Sigma^X`
alone and no polarization. The electron-phonon coupling is screened by the
bubble of `G`, as under `migdal`, and there is no vertex correction: a
phonon polarization that carries the electronic screening is outside the
stage.

*Conservation.* The 2PI effective action of the electrons and the phonons,
the free terms and `Phi`, is stationary in `G`, `D` and the displacement
at the solution of the run: the three conditions are the Dyson equation
of the electrons, that of the phonons and the equation of the
displacement. The total polarization is `- 2` times the derivative of
`Phi` with respect to `D`, which does not vanish; the self-energy is the
derivative of `Phi` with respect to `G` at fixed `D`, the chain through
`D [ G ]` vanishing by the stationarity in `D`. Nothing of the second
Born enters the argument: `N` and `S^z` follow from the phase invariance
of the electrons, and the total energy, once the drives have ended, from
the time-translation invariance of the common time, for every `X`
(sections 4 and 4.1). The cross diagram keeps its condition: its
self-energy alone does not conserve the energy, its polarization must
enter `D` (section 4.1).

*What each name contains at weak coupling.* With the on-site `U` alone
the second-order exchange term vanishes, the on-site `U` coupling
opposite spins alone: the second Born, GW and the two ladders are all the
exact second-order self-energy in `U`, with an error of the order `U^3`
(`docs/theory/vertex.md`, section 5, and `docs/acceptance/v5-index.md`,
sections 2.4 and 2.5, the measured exponents). The Migdal part is exact
to the second order in `g`; the cross diagram is the exact term of the
mixed order `U g^2`. So `X + migdal` is exact through the orders `U^2`
and `g^2` and leaves out the mixed order `U g^2`, which
`X + migdal + cross` adds, for every `X`; the errors of the order `U^3`
of `X` and of the Migdal part remain. With bonds the exactness to the
second order holds for `2b` and `tpp`, which carry the exchange term, and
fails for `gw` and `tph`, which close the direct term alone: their error
starts at the order `V^2` (R2 of the v5 plan).

*The order of the parts in one entry.* The entry owns the steps of
`Sigma`: they are written afresh.

1. The electronic part writes its two-time self-energy into the scratch
   `Sigma^X` and adds its Hartree-Fock block to `h_eff`; every `X` of
   `[lattice]` clears the steps it owns and adds its block.
2. `Sigma^X` is added to `Sigma`.
3. With the cross diagram its polarization `Pi^{cross}` is built from the
   bare spin bubbles of `G`: the diagram reads neither `X` nor the objects
   of `X`.
4. The Migdal part solves `D` with `Pi^M + Pi^{cross}`, adds `Sigma^M` and
   the coherent field `g_0 x` (section 2).
5. With the cross diagram `Sigma^{cross}` is built with the solved `D` and
   added.

*The energies* (`energy.txt`). The Hubbard column is the potential energy
of `X` on `[lattice]`, the Hartree-Fock block and the Galitskii term of
`Sigma^X` (`observables::lattice::potential_energy`), plus `E_U^{cross}`
with the cross diagram (section 4.1); the columns `e_ep` and `e_ph` are
those of section 5. The two-time self-energies are kept apart for the
observables, `Sigma^X` and `Sigma^{cross}`. `double_occupancy_total`
takes the rule of `2b+migdal`: without a bond `d_U = E_U / U (t)` needs
no channel; with a bond and without the cross diagram the channel is
resolved through `X` alone (`channels.md`); with a bond and the cross
diagram the channel is not resolved (`channels.md`, section 4) and the
configuration refuses the observable for every name with `+cross`.

*The memory.* Per q point the objects of `X` as on `[lattice]`
(`src/run/memory.rs`, and `kpoint-kanamori.md`, section 8, for `gw`,
`tpp` and `tph`) and the objects of the Migdal part: its five scalar
bosonic sets, the step records of its screened propagator, two scalar
buffers per chunk of the threads and its own cell-periodic copy of `G` on
a basis of several positions; the scratch `Sigma^X` beside the objects of
`X`, and with `+cross` the objects of `cross.rs`. The five Migdal sets
alone are scalar contours, `16 B` bytes each with `B` of the README:
`26 MB` at `4 x 4` k points and `100 / 100`, a subtotal. The estimator
counts every object of the six names, for the main solve and for the
probe stage alike, and is compared with the measured peak
(`docs/acceptance/v5-index.md`, section 15).

*The limits* :

* `two_particle` and `equal_time` on `[hubbard-holstein]`: a selection
  without a channel exposes the phonon polarization alone (`chi`), a
  selection with a channel the two-particle blocks of `X` in the columns
  of `[lattice]` (`gw+migdal` those of `gw`, `tpp+migdal` and `tph+migdal`
  those of the ladders; `docs/acceptance/v5-contracts.md`, section 8). The
  blocks are built at the first call of `auxiliaries` (V23b): the run
  exposes them only when a two-particle observable names a channel.
* Bonds: `gw+migdal` takes every bond; `tpp+migdal` and `tph+migdal` take
  them in the pair basis and refuse a bond whose cell vector and its
  reverse join the same two cells, the ring of two sites
  (`kpoint_ladder.md`, section 6); with `+cross` a bond of a site-orbital
  to itself alone (section 4.2). The configuration reports both refusals
  for the approximation of the table and for the base point of the
   one-shot mode before anything is constructed (V25). The Kanamori
  lists stay refused on the phonon tables.
* The conserving optical response (`optical.md`, section 12.5) covers the
  names: the probe rebuilds the approximation by its name.

*The acceptance route* (`tests/holstein.rs`, the cases from H27 on):

1. The limits, for the six names: with every `U` zero and no bond the run
   is the Migdal approximation (the files of `[holstein]` under `migdal`
   compared column by column, `e_u` zero); with every `g_q` zero the run
   is `X` alone on the same model (the files of `[lattice]` under `X`:
   the density and the current, the kinetic and the potential energy;
   `e_ep` zero and `e_ph` the energy of the free phonons). With a bond the
   limit `U = 0` is not the Migdal approximation: `X` keeps its bond
   vertex and the cross diagram its term of the order `V g^2`.
2. `2b+migdal` and `2b+migdal+cross` are byte-identical before and after
   the generalization, on a set of inputs run before the change.
3. A quench of `U` and `g` conserves `N` and the total energy at the level
   of `2b+migdal (+cross)` (H13), for the six names; the same quench from
   a polarized state (a Zeeman field before it) conserves `S^z`
   (`run.drift_sz`), which the spin-symmetric quench of H13 cannot see.
4. The mixed term (H11): the four-corner difference of the density error
   against the exact diagonalization,
   `[ e (U, g) - e (U, 0) - e (0, g) + e (0, 0) ] / (U g^2)`, on the atom
   and on the dimer, tends to the non-zero baseline of H11 for every `X`
   without the cross diagram (at `V = 0` the same leading coefficient as
   for the second Born: the four share the Hartree-Fock term of the order
   `U`) and to zero with it, at two scales of the couplings; the
   discretization and the truncation of the exact diagonalization stay
   below the baseline.
5. One thread against four: `G`, `Sigma`, `Sigma^X` and `Sigma^{cross}`
   agree (H12, H26).
6. The binary runs the six names end to end; the configuration reports
   the refused combinations for the approximation of the table and for
   the base point (the folded bond of the ladders, a bond between two
   site-orbitals with `+cross`, `double_occupancy_total` with a bond and
   `+cross`); the memory and the time are measured against the estimate.
