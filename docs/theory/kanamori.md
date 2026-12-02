# The Kanamori interaction of a multi-orbital cluster

The standard Kanamori interaction of a site with several orbitals, written
as one antisymmetrized bare vertex on the spin-orbitals of a real-space
cluster, and the Hartree-Fock and second Born approximations derived from
it. The conventions of `vertex.md` hold: `K(t) = H_phys(t) - mu(t) N`, the
spin-orbital `a = (m, sigma)` at `2 m + sigma`, `m = site * n_orb + orb`
the site-orbital, the cluster is one dense block, `rho_ab = <c^dag_b c_a>`
is the library's `density_matrix`, and the signs and the factors of `i`
are those of the library's `bubble1` and `bubble2`. The GW, TPP and TPH
channels of the Kanamori vertex are drafted in section 6 and wait for
approval; they are not implemented.

## 1. The interaction

With the on-site energies, the hoppings and the non-local `V_ij` bonds of
`vertex.md`, the interaction of every site with `n_orb > 1` orbitals is

```math
H_int = \sum_m U_m\, n_{m up} n_{m down}
    + \sum_{m < m'} \Big[
        (U' - J)\, (n_{m up} n_{m' up} + n_{m down} n_{m' down})
        + U'\, (n_{m up} n_{m' down} + n_{m down} n_{m' up}) \Big]
    + \frac{1}{2} \sum_{a b} V_{a b}\, n_a n_b ,
```

```math
H_J = - \sum_{m < m'} J\, (S^+_m S^-_{m'} + S^-_m S^+_{m'})
    + \sum_{m < m'} J\, (P^\dag_{m m'} + P_{m m'}),
```

with `S^+_m = c^dag_{m up} c_{m down}` the spin-flip and
`P^dag_{m m'} = c^dag_{m up} c^dag_{m down} c_{m' down} c_{m' up}` the
pair hopping from the orbital `m'` to `m`. The couplings are properties of
the site-orbitals: `U_m`, `U'_m` and `J_m` are the three lists of the
cluster, and a pair `(m, m')` takes the averages
`U' = (U'_m + U'_{m'}) / 2` and `J = (J_m + J'_{m}) / 2`, so that uniform
lists give the standard form. The standard relation `U' = U - 2 J` is not
enforced; the three lists are input, `U'` and `J` default to zero. Every
coupling is time-dependent, `U_m(t)`, `U'_m(t)`, `J_m(t)`, and multiplies
at the time argument of its vertex.

*Remarks* : *Two-electron spectrum*

With constant and uniform couplings, two electrons in the orbitals `m` and
`m'` of one site have the energies `U' - J` (the triplet, threefold),
`U' + J`, `U + J` and `U - J` (three singlets); with `U' = U - 2 J` these
are `U - 3 J`, `U - J`, `U - J` and `U + J`. The spectrum is the check of
the vertex below (`ed::KanamoriModel`, section 5).

*Remarks* : *Single orbital*

With `n_orb = 1` no pair exists, `U'` and `J` are inert and the
interaction is the Hubbard `U` of `born2.md`; with `J = 0` the interaction
is the density-density form of `vertex.md` with the interaction matrix
`W_{m m'} = U'` between two orbitals of a site and `U_m` on its diagonal.

## 2. The antisymmetrized bare vertex

The interaction is written with one antisymmetrized vertex,

```math
H_int = \frac{1}{4} \sum_{a b c d} \bar v_{a b, c d}\,
    c^dag_a c^dag_b c_d c_c ,
```

antisymmetric in `(a, b)` and in `(c, d)`. The vertex is the list of its
non-zero tuples `(a, b, c, d)` (`model::BareVertex`), each with its three
antisymmetric images `(b, a, c, d)`, `(a, b, d, c)` with the opposite sign
and `(b, a, d, c)` with the same sign:

- the density part `v_{a b, c d} = W_{a b} (delta_{a c} delta_{b d} -
  delta_{a d} delta_{b c})` with `W` symmetric and a zero diagonal:
  `W_{(m up)(m down)} = U_m`, `W_{(m sigma)(m' sigma)} = U' - J` and
  `W_{(m sigma)(m' -sigma)} = U'` between two orbitals of a site, and the
  `V_{a b}` of the bonds;
- the spin flip
  `v_{(m up)(m' down), (m down)(m' up)} = -J` and
  `v_{(m down)(m' up), (m up)(m' down)} = -J`;
- the pair hopping
  `v_{(m up)(m down), (m' up)(m' down)} = J` and
  `v_{(m' up)(m' down), (m up)(m down)} = J`.

The signs follow from the operator ordering of section 1:
`S^+_m S^-_{m'} = c^dag_{m up} c^dag_{m' down} c_{m' up} c_{m down}` and
`P^dag_{m m'} = c^dag_{m up} c^dag_{m down} c_{m' down} c_{m' up}`,
each `c^dag_a c^dag_b c_d c_c` on one tuple, and the four images of a
tuple are one and the same operator, so a term `x c^dag_a c^dag_b c_d c_c`
is the vertex `v_{a b, c d} = x` with its images: the spin flip enters
with `-J` and the pair hopping with `J`. The vertex is recorded per time step (`BareVertex::at`), the
Matsubara slot carrying the values of the initial state.

*Remarks* : *Checks*

With `n_orb = 1` the list holds the Hubbard tuples only and the Hartree-Fock
block and the second Born below are those of `hf.md` and `born2.md`; with
`J = 0` the list is the density-density vertex of `vertex.md` with the
interaction matrix `W` above. Both reductions are checked elementwise in
the unit tests of `sigma/kanamori.rs` and `ed/kanamori.rs`.

## 3. Hartree-Fock

The Hartree-Fock self-energy of the antisymmetrized vertex is
instantaneous and follows from the equation of motion of `c_p`,

```math
\Sigma^{HF}_{p q}(t) = \sum_{r s} \bar v_{p r, q s}(t)\, \rho_{s r}(t),
```

the sum over the tuples `(p, r, q, s)` of the list. The density part gives
the Hartree term on the diagonal and the Fock term `- W_{p q} rho_{p q}` of
`vertex.md`, with the exchange `(U' - J) rho_{(m sigma)(m' sigma)}`
between the equal spins of two orbitals; the spin-flip and the
pair-hopping terms carry `rho` between opposite spins of one orbital and
vanish for a spin-block-diagonal `rho`. The block is added to `h_eff` and
recorded as the instantaneous self-energy, as every approximation of
`vertex.md` does; the two-time self-energy handed to the library is zero.

## 4. Second Born

The second-order self-energy is the skeleton diagram of order `Phi^2` with
the antisymmetric vertex at both ends,

```math
\Sigma^{(2)}_{p q}(1, 2) = \frac{1}{2} \sum_{b c d e f h}
    \bar v_{p b, c d}(t_1)\, \bar v_{e f, q h}(t_2)\,
    G_{c e}(1, 2)\, G_{d f}(1, 2)\, G_{h b}(2, 1),
```

the sum over every pair of a tuple `(p, b, c, d)` and a tuple
`(e, f, q, h)` of the list. With Wick's theorem the two pairings of the
two lines at `(1, 2)` and the two choices of the external leg at each
vertex contribute alike, which with the antisymmetric images of the tuples
gives the prefactor `1/2` (`1/16` from the two vertices, `8` equal
contractions). For the density-density vertex the four images of each
tuple turn the sum into the direct minus the exchange term of
`vertex.md`, section 3; for a single orbital it is
`U^2 G_sigma(1, 2) G_{-sigma}(1, 2) G_{-sigma}(2, 1)`, the second Born
self-energy of `born2.md`. The approximation is conservative with the
Hartree-Fock block of section 3 (both follow from one `Phi`).

*Remarks* : *Components*

The pointwise product of the three lines follows the Langreth rules on the
stored components, element by element and with the adjoint form of the
lesser at `(t_1, t_2)` (`vertex.md`, section 3, and
`docs/theory/vertex.md` of the exchange kernel): the line `G_{h b}(2, 1)`
is the greater at `(t_2, t_1)` in the lesser block and the lesser at
`(t_2, t_1)`, the adjoint of the stored one, in the retarded block. The
kernel `kernels::sunset_step` carries the conventions of
`kernels::exchange_step` with the third line free and the vertex values of
the tuples in place of the vertex matrix.

## 5. The exact-diagonalization reference

`ed::KanamoriModel` is the cluster of section 1 with constant couplings
and at most four spin-orbitals more than the Hubbard reference allows:
the sector matrix `K = h - mu N + H_int` is built by applying the tuples
of the same bare vertex, `c^dag_a c^dag_b c_d c_c` with the Jordan-Wigner
signs of `ed::basis`, so the reference and the approximations share one
definition of the interaction. The thermal state and the real-time
evolution are those of `ed::hubbard` through the `SectorModel` trait; with
`U' = J = 0` and one orbital per site the model is `HubbardModel`.

## 6. The GW, TPP and TPH channels (draft, not implemented)

The channels of `gw.md` and the ladder document are defined for a
density-density vertex: a bubble of two fermion lines contracted with the
vertex at both ends, a bosonic equation for the screened vertex and a
final contraction with `G`. The Kanamori vertex has a density part, to
which the matrix form of GW applies unchanged (`chi = P + P W chi` with
the `d x d` matrix `W` of section 2, `W_dyn = W chi W`,
`Sigma = i G W_dyn` pairwise; it reduces to `gw.md` for a single orbital),
and a spin-flip and a pair-hopping part, which are not density-density
and whose resummation defines a spin-flip ladder (the rung `J` between
`(m up)(m' down)` and `(m down)(m' up)`) and a pair-hopping ladder. The
projection of the latter onto the pp and ph basis of `tpp.md` and
`tph.md` and the closure of the two ladders are the decisions this section
defers to the user: the proposal is to deliver the matrix GW of the
density part only, to keep TPP and TPH restricted to the Hubbard vertex
and to record the spin-flip and the pair-hopping ladder as a later stage.
Until approval, every approximation defined for the density-density vertex
(`hf.md`, `born2.md`, `gw.md`, `tpp.md` and `tph.md`) rejects a cluster with a
non-zero `U'` or `J`; the Hartree-Fock and the second Born of the Kanamori
vertex are `KanamoriHartreeFock` and `KanamoriSecondBorn`.

## 7. Implementation notes

- `src/model/kanamori.rs`: `BareVertex`, the tuple list of a `Cluster`
  and its per-step values; `Cluster` carries the lists `j` and `up` next
  to `u` (`with_kanamori`), both zero by default.
- `src/kernels/sunset.rs`: the three-line kernel at one time step.
- `src/sigma/kanamori.rs`: `KanamoriHartreeFock` and `KanamoriSecondBorn`
  as `SelfEnergy`; the two-time self-energy of the second Born is
  accumulated with `sunset_step` on the single dense block.
- `src/ed/kanamori.rs`: `KanamoriModel`; `src/ed/model.rs`: the
  `SectorModel` trait shared with `HubbardModel`.
- `[kanamori]` of the configuration: the keys of `[cluster]` and the
  optional lists `up` and `j` per site-orbital (default zero), with the
  drive targets `up.i` and `j.i`; `[cluster]` does not know them.
