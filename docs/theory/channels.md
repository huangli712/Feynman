# The interaction energy resolved by channel

The total double occupancy of a correlated trajectory on a model with
non-local bonds: the interaction energy of an approximation split over
the couplings at the time `t`, into the on-site `U` channel, which
carries `sum_i < n_{i up} n_{i down} >`, and the bond channel (V20b of
the v5 plan). Without bonds the rule of `born2.md`, section 4, is
recovered unchanged. The conventions of `vertex.md` hold for a cluster
and those of `lattice.md`, sections 3 to 6, for the lattice; `1 = (t_1,
...)` and `2 = (t_2, ...)` are the two time arguments of a two-time
function.

## 1. The interaction energy is linear in the vertex at the outer time

The potential energy of every approximation of this document is

```math
E_pot(t) = \frac{1}{2} Re Tr[ \Sigma^{HF}(t)\, \rho(t) ] + E_corr(t),
    \qquad
    E_corr(t) = \frac{1}{2} Re Tr[ \rho_c(t) ],
```

the Hartree-Fock block of the step and the Galitskii term of the
two-time self-energy: `rho_c = -i ( Sigma^corr * G )^<` on the real-time
axis and `- ( Sigma^corr * G )^M (beta)` on the Matsubara axis, the
density matrix of the convolution (the library's `correlation_energy`).
Two facts about it.

*Hartree-Fock.* `Sigma^HF(t)` is linear in the vertex `V(t)`: the
Hartree term `sum_c V_{a c}(t) rho_{c c}` and the Fock term
`- V_{a b}(t) rho_{a b}` (`vertex.md`, section 2; `lattice.md`,
section 4).

*The two-time self-energy.* It is one contraction of the Green's lines
with a bosonic object of the form

```math
W(1, 2) = V(t_1)\, B(1, 2)\, V(t_2),
```

with `B` solved on the fixed `G` and the vertex at both time arguments
of every block:

| approximation | `B` | the self-energy |
|---|---|---|
| `2b` | the bubble `P` | `i G_{p q} W_{p q}`, element by element |
| `gw` | `chi = P + P V chi` | `i G_{p q} W_{p q}`, element by element |
| `tpp` | `T = Phi - Phi v T` | `i sum s_{p b} s_{q h} W_{[p b][q h]} G_{h b}(2, 1)` |
| `tph` | `T = Phi - Phi v T` | `i sum W_{(p r)(q s)} G_{r s}(1, 2)` |

(`vertex.md`, sections 3 to 5; `lattice.md`, sections 5 and 6;
`kpoint_ladder.md`, section 6). The self-energy reads `W` once, at
`(1, 2)`. The one exception is the exchange term of the second Born, a
three-line contraction with the two vertex factors
`V_{p b}(t_1) V_{q g}(t_2)`.

So both terms of `E_pot(t)` are linear in the vertex at the time `t` of
the energy, the first argument of `Sigma(t, t')`: that vertex appears
exactly once, as the left factor `V(t_1)` of `W` or as `V_{p b}(t_1)`
of the exchange term. The vertices at the earlier times, inside `B`,
are not at `t`.

## 2. The channel energy

Let `c(t)` be one of the couplings of the vertex at time `t`: an
on-site `U_i(t)` or a bond `V_ij(t)` on a cluster, an on-site
`U_{alpha m}(t)` or the amplitude of a bond term on a lattice. Let
`V^{(c)}(t)` be the part of the vertex made of `c` alone. The energy of
the channel `c` at time `t` is

```math
E_c(t) = \frac{1}{2} Re Tr[ \Sigma^{(c), HF}(t)\, \rho(t) ]
    + \frac{1}{2} Re Tr[ -i ( \Sigma^{(c)} * G )^< ] (t, t),
```

`Sigma^{(c)}` the self-energy of the same approximation with the vertex
at its first time argument replaced by `V^{(c)}` and every vertex at an
earlier time, every Green's function and every solve unchanged.

*Linearity.* The vertex is the sum of its parts and `Sigma^{(c)}` is
linear in `c(t)`, so pointwise in `t`

```math
E_pot(t) = E_U(t) + E_V(t),
```

`E_U` the sum of the on-site channels and `E_V` the sum of the bond
channels.

*Hellmann-Feynman.* For the exact energy
`< n_{i up} n_{i down} >(t) = d E(t) / d U_i` at fixed state, because
`U_i` multiplies `n_{i up} n_{i down}` in the Hamiltonian. For a
Phi-derivable approximation the grand potential `Omega[G]` is
stationary at the self-consistent `G`, so along the solutions
`d Omega / d U` is the derivative at fixed `G` of the part of `Omega`
that carries `U` explicitly: the Hartree-Fock term and the
Luttinger-Ward functional `Phi[G]`. The closed skeleton of a two-time
self-energy is a ring alternating interaction vertices and bubbles: two
vertices and one bubble for the direct term of the second Born, the
rungs and the bubbles of a ladder, the vertices and the polarization
bubbles of GW. By the cyclic symmetry of the ring every vertex gives the
same share of `1/2 Tr[ Sigma G ]`, which is `n` times the value
`Phi^{(n)}` of the diagram in the functional; the tagged contraction
above is that share. With every on-site coupling equal to `U(t)`

```math
E_U(t) = U(t)\, d_U(t),
    \qquad
    d_U(t) = sum_i < n_{i up} n_{i down} > (t).
```

The potential energy is not the stationary functional:
`E_pot = sum_n n Phi^{(n)}`, so its derivative at fixed `G` counts every
vertex of every diagram and is not `E_U` (for `2b`, whose diagrams have
two vertices, it is `e_h^{(U)} + 2 ( E_U - e_h^{(U)} )`, `e_h^{(U)}` the
Hartree-Fock part of the channel). Nor is the internal energy of two
self-consistent solves: `d E_tot / d U = d_U + T dS / dU + mu dN / dU`.
At a fixed `G` the functional follows from the chain rule,
`Phi [ G ] = int_0^1 d lambda Tr[ Sigma [ lambda G ] G ]`: a self-energy
of the order `n` is homogeneous of degree `2 n - 1` in `G`.

*Remarks* : *The normalization at the second order*

Let `F` be the free energy of the exact state and `H_int -> lambda
H_int`. The Hellmann-Feynman theorem `d F / d lambda = < H_int >_lambda`,
expanded to the order `lambda^1`, reads

```math
U D^{(1)} + V < B >^{(1)} = 2 F^{(2)},
    \qquad
    F^{(2)} = F^{(2)}_{det} + Phi^{(2)},
    \qquad
    Phi^{(2)} = U^2 a_2 + U V b_2 + V^2 c_2,
```

`D` the total double occupancy, `B` the bond density product and the
superscript the coefficient of that order in `lambda`. The second-order
free energy has two pieces: the one-body piece `F^{(2)}_{det}` of the
Hartree level, the response of the determinant rule
`sum_i < n_{i up} > < n_{i down} >` to the first-order change of the
density matrix, and the connected second-order skeleton `Phi^{(2)}`.
Every approximation of this document reproduces the first-order density
matrix (its self-energy is the Hartree-Fock block at the first order),
so its Hartree-Fock part carries the first piece. A second-order
skeleton diagram has two vertices and four Green's lines, so its
Galitskii term is twice its value, `1/2 Tr[ Sigma^{(2)} G ] = 2
Phi^{(2)}`; the tagged direct term keeps `U` at `t_1` and `U` or `V` at
`t_2`, and its Galitskii term is `2 U^2 a_2 + U V b_2`. Together the two
parts of the channel give the exact first-order coefficient,
`d_U = D^{(0)} + lambda D^{(1)} + O(lambda^2)`.

*Remarks* : *Without bonds*

The vertex is its on-site part, `Sigma^{(U)} = Sigma`, `E_U = E_pot`
and `d_U = E_pot / U`: the rule of `born2.md`, section 4, and of
`lattice.md`, section 7, is this definition, and the file of a run
without bonds does not change.

*Remarks* : *The hermitian-conjugate partner*

`Sigma^{(c)}` is not its own hermitian-conjugate partner: the adjoint
of its value at `(2, 1)` has the part `V^{(c)}` at `t_1` and the full
vertex at `t_2`. The library's convolution rebuilds the elements
outside the stored triangle from the partner (`KadanoffBaym`,
`convolution/less.rs`): for the element `(tstp, tstp)` the term
`Sigma^R * G^<` reads the row `tstp` of the tagged self-energy and, in
the start-up block, the partner at `(j, tstp)` for `tstp < j <= k`; the
term `Sigma^< * G^A` reads the partner at `(j, tstp)` for every
`j < tstp` and the tagged self-energy at `(tstp, j)` for
`tstp <= j <= k`. The channel therefore keeps two self-energies,
`Sigma^L` with `V^{(c)}` at the first argument and `Sigma^R` with
`V^{(c)}` at the second, and evaluates the convolution through
`convolution_density_matrix(tstp, Sigma^L, Sigma^R, G, G)`;
`correlation_energy` passes one function as its own partner and would
put the vertex of the earlier time in place of the one at `t`.

*Remarks* : *Conservation*

The channel energies split `E_pot`; they enter no equation of the
solve, and `energy.txt` and `energy_split.txt` keep their columns.

## 3. The tagged self-energy of each approximation

The tagged self-energy is the contraction of the approximation with
`W^{(L)}` or `W^{(R)}` in place of `W`: the solved `B` with its left
factor (`W^{(L)}`) or its right factor (`W^{(R)}`) replaced by the
on-site part of the vertex. A second screening of a solved object: no
second VIE2 and no new convolution.

| approximation | `W^{(L)}` | `W^{(R)}` |
|---|---|---|
| `2b`, cluster | `U(t_1) P(1, 2) V(t_2)` | `V(t_1) P(1, 2) U(t_2)` |
| `2b`, lattice | `U(t_1) P^{-sigma}_q (1, 2) [ V(q, t_2) + U(t_2) ]` | `[ V(q, t_1) + U(t_1) ] P^{-sigma}_q (1, 2) U(t_2)` |
| `gw`, cluster | `V^{(U)}(t_1) chi(1, 2) V(t_2)` | `V(t_1) chi(1, 2) V^{(U)}(t_2)` |
| `gw`, lattice | `[ cal{U}(t_1) chi_q (1, 2) cal{V}_q (t_2) ]_{sigma sigma}` | `[ cal{V}_q (t_1) chi_q (1, 2) cal{U}(t_2) ]_{sigma sigma}` |
| `tpp`, `tph`, cluster | `v^{(U)}(t_1) T(1, 2) v(t_2)` | `v(t_1) T(1, 2) v^{(U)}(t_2)` |
| `tpp`, `tph`, lattice | `R^{(U)}(t_1) T_Q (1, 2) R(t_2)` | `R(t_1) T_Q (1, 2) R^{(U)}(t_2)` |

`U` and `V^{(U)}` are the on-site parts of the density vertex of a
cluster (`U_{a b} = U_i delta_{i j} delta_{sigma, -sigma'}`), `cal{U}`
the on-site part of the stacked vertex of the lattice,
`v^{(U)}` and `R^{(U)}` the rungs on the on-site pairs alone; on the
lattice `[ cal{U} chi cal{V} ]_{sigma sigma} = U(t_1) sum_{sigma'}
chi_{-sigma sigma'} (1, 2) cal{V}_{sigma' sigma} (t_2)`, and the two
products of `screen_bonds` with `U` at the left are the first entry of
the second row. The Hartree-Fock part is instantaneous and has one
form: `Sigma^{(U), HF}`.

| `hf` | cluster | lattice |
|---|---|---|
| `Sigma^{(U), HF}` | `delta_{a b} sum_c U_{a c} rho~_{c c} - U_{a b} rho~_{a b}` | `diag(U_a n_{-sigma, a})` |

At Hartree-Fock the channel energy is the determinant rule of `hf.md`,
section 5: `E_U = sum_i U_i d_i` with
`d_i = rho_{i up} rho_{i down} - | rho_{(i up)(i down)} |^2` on a
cluster, `E_U = sum_a U_a n_{a up} n_{a down}` from the cell densities
on a lattice. So `d_U` is the Hartree-Fock double occupancy,
`sum_i < n_{i up} > < n_{i down} >`.

*Remarks* : *The exchange term of the second Born*

It is zero for the on-site part when `G` is spin-block diagonal and is
not evaluated. The on-site vertex couples opposite spins only, so
`V^{(U)}_{p b}` needs `b` of the spin `-sigma_p`; the three lines
`G_{p g}`, `G_{b q}` and `G_{g b}` then need `g` of the spin
`sigma_p`, `q` of the spin `-sigma_p` and `g` of the spin of `b`: no
assignment satisfies the three. On the lattice the exchange term
carries the bond vertex alone.

*Remarks* : *The GW channel of the lattice*

The tagged object needs all four spin blocks of `chi_q`, the two
off-diagonal ones through `chi_{-sigma sigma'}`; the untagged
`W^{sigma sigma}` reads the diagonal blocks alone.

## 4. The file and the tables that take a bond

A row of `double_occupancy_total.txt` (`# t d_U`) at the steps where
the on-site couplings are all equal to `U(t)` with `U(t) != 0`: the
rule of `born2.md`, section 4, without its restriction to a model
without bonds. A step with `U = 0` carries no row.

- `[cluster]` and `[lattice]`: `hf`, `2b`, `gw`, `tpp`, `tph`, the
  approximations that take `v`. `flex` and `toa` take no bond, and
  `[kanamori]` does not take the observable.
- `[hubbard-holstein]`: `2b+migdal` takes a bond: its `e_u` is the
  potential energy of its second Born part alone (the Migdal part
  carries no electronic interaction), the channel of section 3 applies
  to that part, and at `g = 0` its file is the file of the lattice `2b`
  with the same bond.
- `[hubbard-holstein]`: the four names `X+migdal+cross`, `X` one of
  `2b`, `gw`, `tpp` and `tph`, take a bond of a site-orbital to itself
  (the range of V21b): their `e_u` is the channel of `X` (section 3)
  plus the Hubbard channel of the cross diagram, below.

*The Hubbard channel of the cross diagram* (V29 of the v5 plan;
`migdal.md`, sections 4.1 and 4.2). With a self-bond the cross diagram
has four pieces: the direct self-energy of the two bubbles, the
exchange self-energy `X + X'`, the direct polarization and the ring
`Pi^x`. The on-site `U` sits in two of them. In the direct self-energy,
at the electronic vertex of the bubble of the opposite spin, in the two
orderings of the vertices on the external line:

```math
Sigma^{x, U, a b}_{k sigma} (1, 2) = i sum_q w_q G^{a b}_{k - q, sigma} (1, 2)
    [ U_a (1) sum_c ( P^{-sigma}_q * S_{-q} )^{a c} (1, 2)
    + sum_c ( S_{-q} * P^{-sigma}_q )^{c b} (1, 2) U_b (2) ],
```

the element `(a, b)` of the block, the cross self-energy of the on-site
`U` alone of `migdal.md`, section 4.1, which the bond does not touch
(the bracket `combined` of `cross.rs`, contracted element by element).
In the direct polarization of the opposite spins, at the internal
vertex of the convolution that takes the vertex `V + U` with a bond:

```math
Pi^{x, U}_q (1, 2) = g_q (1) g_q (2) sum_s J ( P^{s}_{-q} * U * P^{-s}_{-q} ) (1, 2) J,
```

the on-site part alone. The same-spin terms, the bond vertex `V` in the
two bubbles, the exchange self-energy and the ring carry the bond
alone: their channel is the bond channel, not resolved here. Both
objects are linear in the vertex, so with a self-bond of any amplitude
they are the cross self-energy and the cross polarization of the same
`G` without the bond, element by element.

`Sigma^{x, U}` is the cross self-energy of a model, not a tagging at
one argument like the `Sigma^L` of section 2: the outer time is the
first argument of the row of the block, where the first ordering
carries the vertex, and the second argument of its column, where the
second ordering does. The second ordering is the adjoint of the first,
the sum obeys the adjoint relation of the self-energy and is its own
hermitian-conjugate partner: its Galitskii term is the contraction of
the sum as one function (`correlation_energy` of the library).

The channel energy follows the bookkeeping of `migdal.md`, section 4.1,
linear in the two objects at fixed `G` and `D`:

```math
E_U^x (t) = 1 / 2 Re Tr[ Sigma^{x, U} G ] (t, t) - E_ep^{x, U} (t) / 2,
    \qquad
E_ep^{x, U} (t) = Re i sum_q w_q ( D_q * Pi^{x, U}_q )^< (t, t),
```

`D_q` the phonon propagator of the same entry, solved with the total
polarization `Pi_q + Pi^x_q` (`Pi^{x, U}` replaces `Pi^x` in the
correlation that the `e_ep` column carries). The derivation at fixed
`G` and `D`: on the closed skeleton with the vertex at `t` fixed, the
first ordering has the Hubbard vertex at its outer end and, closed
with `G`, counts its two electron legs, twice the share of that vertex;
the second ordering has a phonon vertex at its outer end and, closed,
gives the phonon energy `D * Pi^{x, U}` of the diagram. Half of the
first minus half of the second is the share of the Hubbard vertex,
`U (t) d Phi^x / d U (t)` at fixed `G` and `D`. Both terms take the
same `D_q`, the one solved with the total polarization: the derivative
at fixed `D` has no term `d D / d U`. Two limits fix the normalization.
At `V = 0` the two objects are those of the whole diagram and the
formula is `E_U^{cross}` of `migdal.md`, section 4.1, the one checked
against the exact diagonalization: the file of a run with a self-bond
of amplitude zero is the file without the bond. At `g = 0` the diagram
vanishes exactly and the channel is the one of `X`. The row is
`d_U = ( E_U of X + E_U^x ) / U (t)`; the cross diagram has no
instantaneous part. The channel enters no equation of the solve:
`energy.txt` does not change with the observable in the list.

## 5. Implementation notes

- A run enables the channel on its approximation when the model has a
  bond and the list of observables asks for the total double occupancy
  (`SelfEnergy::resolve_channels`, before the solve). An approximation
  reports `E_U` per library step, the Matsubara slot included
  (`SelfEnergy::hubbard_channel`), only then; a run without a bond
  keeps `E_pot / U`, no file changes and no run pays for the channel.
- The Hartree-Fock part comes from the density matrix of the step and
  the on-site couplings; the correlation part from the density matrix
  of the convolution of the pair, `convolution_density_matrix(tstp,
  Sigma^L, Sigma^R, G, G)` of the library, per block and summed over
  the k points with their weights.
- Two scratch sets of the size of `sigma` hold `Sigma^L` and
  `Sigma^R`; the contraction of a step writes the row and the column of
  the step of each, as it does for `sigma`. The convolution of the step
  `tstp` reads what section 2 lists; in the start-up block that
  includes the rows `0..=k` of both sets, so the energies of the steps
  of the block are taken after the contractions of the whole block (the
  order V21b established). `hf` carries no such set: its channel is the
  Hartree-Fock part alone, an energy per step.
- The memory estimate of V18 counts, for a run that enables the channel,
  the two sets on a lattice and beside them the buffers of the tagged
  screened interactions of the chunks of the k points and their lines or
  step records per k point and spin; on a cluster table the two sets and
  the two tagged screened interactions, `m x m` with `m` the size of the
  channel vertex (`run::memory::channel_objects`). Measured on
  2026-12-13 with the observable against without: the lattice `2b` at
  `4 x 4` k points, `100 / 100`, `22.56 MB` against `22.73` estimated;
  the dimer `tpp` `6.14` against `6.29`; the dimer `2b` `3.60` against
  `3.87`; `hf` nothing on either side (`docs/acceptance/v5-index.md`,
   section 13).
- `[hubbard-holstein]` with `+cross` and a self-bond: the run resolves
  the channel of the electronic part and the one of the cross diagram
  together. From its first entry the cross diagram keeps two more sets,
  the tagged cross self-energy (the layout of its `sigma`) and the
  tagged cross polarization (one scalar bosonic contour per q point),
  and the Migdal part a diagonal record per q point and step of
  `D_q * Pi^{x, U}_q` beside the record of the extra correlation. The
  tagged self-energy is the contraction of the bracket `combined`
  alone, a second `contract` beside the one into `sigma`; the two
  convolutions of the tagged polarization run in a second pass of the
  chunks through the forward set of the two spins, after those of the
  vertex `V + U`, so no buffer is added. The rows are written after
  the solve, as the `e_u` column is: the Galitskii term on the final
  `G` and the record of each step. After the solve the run adds the
  two channels per step and hands the sum to the writer through
  `hubbard_channel`; `e_pot` keeps its role for a run without the
  channel. The memory estimate counts, under the same condition, the
  objects of the channel of `X`, one set with the layout of `sigma` and
  one scalar bosonic contour per q point (the diagonal records are not
  counted).
- A bond of amplitude zero is a bond (`has_v` counts it): the channel
  is resolved and must reproduce the bond-free file to the rounding
  level.

## 6. Acceptance

The thresholds are frozen after the measurement.

1. Without a bond the file of every approximation is byte-identical to
   the file before this stage: the path is not taken.
2. A bond of amplitude zero (`2b`, cluster and lattice): `d_U` equals
   the file without the bond to `1e-12`.
3. `hf` with a bond: `d_U(t) = sum_i d_i(t)` from the determinant rule
   (`double_occupancy.txt` of a cluster, the cell double occupancy of
   a lattice) to the rounding level.
4. Weak coupling with a bond against the exact diagonalization
   (`HubbardModel::with_v`, `ThermalState::double_occupancy`), on the
   Matsubara slot of a cluster with `U = lambda` and `V = lambda / 2`:
   for `2b`, `gw`, `tpp` and `tph` the error `| d_U - d_ED |` is of the
   order `lambda^2`. These approximations carry the exact first-order
   coefficient of the double occupancy (section 2); the second-order
   coefficient needs the third-order skeletons, which `2b` lacks, of
   which `gw` keeps the ring alone (zero for the on-site `U`, an odd
   number of spin flips) and the ladders one channel each. The bound is
   on `| d_U - d_ED | / lambda^2` at `lambda = 0.4, 0.2, 0.1`, and the
   error at `0.1` is at most a fifth of the error at `0.4`: the order
   `lambda` would keep a quarter, so a bound on the quotient alone
   would pass a wrong order. (`hf` misses the first-order coefficient:
   its error is of the order `lambda`.)
5. Hellmann-Feynman at fixed `G`, for `hf`, `2b`, `gw`, `tpp` and `tph`
    with a bond on a cluster and on a lattice: on the Matsubara slot,
    with the converged `G^M` of the solve, the Luttinger-Ward functional
    `Phi [ G^M ]` of the same approximation, evaluated by the
    coupling-constant integral of section 2 (Simpson's rule, `64`
    intervals) with every on-site coupling scaled by `1 + delta` and by
    `1 - delta` (the bonds unchanged, `delta = 0.01`), differs by
    `2 delta d_U^M` to a bound. The integral is checked on the second
    Born, whose functional of the fixed `G` is `e_h + e_corr / 2`.
    Measured on the dimer `U = 2`, `V = 1` and on the ring of four
    cells: the integral `2.2e-16`; `hf` `1.8e-15` and `2.1e-15`; `2b`
    `9.1e-15` and `1.9e-15`; `gw` `7.5e-6` and `3.4e-7`; `tpp`
    `1.45e-4` and `2.6e-5`; `tph` `1.54e-4` and `2.7e-5`. The distance
    of `gw` is the truncation `delta^2` of the difference (on the dimer
    it falls by about four per halving of `delta`); the distance of the
    ladders does not fall with `delta` and is the error of the Matsubara
    grid `ntau = 24` for their VIE2 solve (on the dimer the distance of
    `tpp` at `ntau = 48` and `96` is `8.0e-6` and `4.5e-7`, that of `tph`
    `9.7e-6` and `3.6e-6`). The bounds are three times the largest
    measured value: `1e-12` for the integral, `2.3e-5` for the rings and
    `4.7e-4` for the ladders.
6. Linearity at the level of the kernels: the screening of a solved
   object by the on-site vertex at the left plus the screening by the
   bond vertex at the left reproduce the screening by the full vertex,
    and the same at the right (`1e-13`).
7. The solve is not touched: with a bond, `energy.txt` is
   byte-identical with and without the observable in the list, and the
    file is byte-identical for one thread and for two threads (`gw`
    with a bond).
8. `[hubbard-holstein]`: `2b+migdal` with a bond gives at `g = 0` the
   file of the lattice `2b` with the same bond, byte for byte.
9. `X+migdal+cross` with a self-bond and the observable in the list,
   `X` one of `2b`, `gw`, `tpp`, `tph`: at `g = 0` the file is the file
   of the lattice `X` with the same bond, byte for byte.
10. `X+migdal+cross` with a self-bond of amplitude zero: the file is
    the file of the run without the bond to the rounding level (at
    `V = 0` the cross channel is the whole cross energy).
11. The tagged objects of the cross diagram at a fixed `G` and fixed
    phonon propagators: with a self-bond of amplitude `V` the tagged
    cross self-energy and the tagged cross polarization equal the cross
    self-energy and the cross polarization of the same `G` without the
    bond, element by element (the linearity of the objects in the
    vertex). The threshold is frozen after the measurement.
12. `X+migdal+cross` with a self-bond: with the observable in the list
    `energy.txt` is byte-identical to the run without it, and the
    cases H24 to H26 of `tests/holstein.rs` (the conservation, the
    step refinement and the thread equivalence of the bonded diagram)
    keep their thresholds.
13. The record and the rows at `V != 0` and `g != 0`, on the final
    state of a run with a self-bond (independent of the per-step code
    of the solve): the tagged record of a step equals the diagonal of
    the full library convolution `D_q * Pi^{x, U}_q` of the stored
    sets, summed over `q` with the weights; the record of the extra
    correlation equals the tagged record plus the same diagonal of
    `D_q * ( Pi^x_q - Pi^{x, U}_q )`, the part of the bond (a record
    taken from the total polarization fails here); and a row of the
    file equals `( E_U of X + the Galitskii term of Sigma^{x, U} - the
    tagged record / 2 ) / U`, the Galitskii term recomputed by
    `correlation_energy` on the stored sets. The thresholds are
    frozen after the measurement. The functional `Phi^x` is not
    evaluated on the contour: the normalization at `V != 0` rests on
    the derivation of section 4, the exact diagonalization at `V = 0`
    (H11 of `tests/holstein.rs`) and the conservation of the total
    cross energy with a bond (H24, H25).

## 7. Points for the reviewer

Resolved in the Oracle round of 2026-12-13 (R32 of the v5 plan):

1. The channel energy tags the vertex at the outer time alone. The
   equivalent form in equilibrium is the derivative of the
   Luttinger-Ward functional at fixed `G`, `U d Phi / d U = 1/2 Tr[
   Sigma G ]` (the tagged vertex enumerates the appearances of the
   vertex in the closed skeleton; the two incoming electron lines of
   the tagged vertex are counted twice and cancel the `1/2`). The
   derivative of the self-energy with respect to a coupling uniform in
   time is not equivalent: the pure-`U` second-order diagram gives
   `U d Sigma_2 / d U = 2 Sigma_2` against the outer tag `Sigma_2`.
2. The tagged self-energy is not its own hermitian-conjugate partner:
   the pair `Sigma^L`, `Sigma^R` of section 2.
3. The internal energy of two self-consistent solves is not the object
   whose derivative is `d_U`: the stationary functional is the grand
    potential. Acceptance item 5 differentiates the Luttinger-Ward
    functional at fixed `G` (section 2).
4. The weak-coupling error against the exact diagonalization is of the
   order `lambda^2`, not `lambda^3` (acceptance item 4).
5. `2b+migdal+cross` was excluded by scope in V20b; its channel is
   defined in section 4 since V29 of the v5 plan.
6. The exchange term of the second Born is not tagged (section 3): it
   vanishes for a spin-block-diagonal `G`, the only case the cluster
   tables solve.

Corrections after the measurement (2026-12-13):

7. Item 5 first asked for a central difference of the potential energy
   at fixed `G`. That is not the object (section 2): on the dimer at
   `ntau = 96` the measured difference of `2b` was `0.243124` against
   the channel `0.325629`, and from `ntau = 48` to `192` both stayed
   within `5e-5`. The decomposition of the second Born on the fixed `G`
   gave `E^{UU} = -0.291339`, `E^{UV} + E^{VU} = 0.252657` and the
   channel `-0.165010`, hence `E^{UV} = E^{VU} = 0.126328`: the
   conjugate pairing of section 2 holds, and the criterion became the
   derivative of the functional.
8. The distance of the ladders was first read as a structural term,
   rungs of the on-site channel in the interior of the ladder that the
   outer tag would miss. The closed skeleton of a ladder is a ring of
   rungs and bubbles, all equivalent, so there is no such term, and the
   probe written for that reading showed the distance falling with the
   Matsubara grid (item 5).

Resolved in the Oracle round of 2026-12-14 (R37 of the v5 plan), before
the implementation:

9. The formula of the tagged cross self-energy keeps the orbital
   indices `(a, b)` free, an element of the block and not a trace over
   them (`combine` and `contract` of `cross.rs`).
10. That the pair `( Sigma^L, Sigma^R )` of section 2 gives half of the
    Galitskii term of the sum was asserted from the adjoint relation,
    which exchanges the two time arguments and says nothing about the
    real-time diagonal; the assertion is withdrawn. The energy formula
    stands on the derivation at fixed `G` and `D` of section 4.
11. The run hands the sum of the channel of `X` and the channel of the
    cross diagram to the writer (section 5); the estimate counts the
    two sets.
12. Items 9 to 12 alone let an error pass that shows at `V != 0`
    alone; item 13 closes the gap for the record and the rows. The
    central difference of `Phi^x` at a frozen `G` and `D` that the
    review proposed is not implemented: it needs an evaluation of the
    functional on the contour, and the exact diagonalization of the
    Holstein cluster takes no bond.
