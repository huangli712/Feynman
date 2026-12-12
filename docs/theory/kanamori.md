# The Kanamori interaction of a multi-orbital cluster

The standard Kanamori interaction of a site with several orbitals, written
as one antisymmetrized bare vertex on the spin-orbitals of a real-space
cluster, and the Hartree-Fock and second Born approximations derived from
it. The conventions of `vertex.md` hold: `K(t) = H_phys(t) - mu(t) N`, the
spin-orbital `a = (m, sigma)` at `2 m + sigma`, `m = site * n_orb + orb`
the site-orbital, the cluster is one dense block, `rho_ab = <c^dag_b c_a>`
is the library's `density_matrix`, and the signs and the factors of `i`
are those of the library's `bubble1` and `bubble2`. The GW, TPP and TPH
channels of the Kanamori vertex are defined in section 6 and implemented
as `KanamoriGW`, `KanamoriTPP` and `KanamoriTPH` (section 7).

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
    + \sum_{m < m'} J'\, (P^\dag_{m m'} + P_{m m'}),
```

with `S^+_m = c^dag_{m up} c_{m down}` the spin-flip and
`P^dag_{m m'} = c^dag_{m up} c^dag_{m down} c_{m' down} c_{m' up}` the
pair hopping from the orbital `m'` to `m`, which has its own coupling
`J'` (V21 of the v5 plan; until V21 the pair hopping carried `J`). The
couplings are properties of the site-orbitals: `U_m`, `U'_m`, `J_m` and
`J'_m` are the four lists of the cluster, and a pair `(m, m')` takes the
averages `U' = (U'_m + U'_{m'}) / 2`, `J = (J_m + J_{m'}) / 2` and
`J' = (J'_m + J'_{m'}) / 2`, so that uniform lists give the standard
form. The two relations of the interaction invariant under a rotation
of the orbitals, `U' = U - 2 J` and `J' = J`, are not enforced; the four
lists are input, `U'` and `J` default to zero and `J'` to `J`. Every
coupling is time-dependent, `U_m(t)`, `U'_m(t)`, `J_m(t)`, `J'_m(t)`,
and multiplies at the time argument of its vertex.

*Remarks* : *Couplings of a listed pair*

A pair `(m, m')` may take its own couplings instead of the averages: the
keys `up_pair = [{ a, b, up }]`, `j_pair = [{ a, b, j }]` and
`jp_pair = [{ a, b, jp }]` of `[kanamori]` list pairs of site-orbitals
`a < b` of one site with their `U'`, `J` and `J'`, each pair once
(`Cluster::with_kanamori_pairs`); the listed values are constant in
time and are not driven. The bare vertex of section 2 takes the listed
values of a pair and the averages of every other pair (`Link::Fixed` of
`src/model/kanamori.rs`), and the exact-diagonalization reference of
section 5 the same pair values (`ed::KanamoriModel::with_pairs` and
`with_pair_hopping`). With every pair listed at the averages of its two
orbitals the vertex is the one of the lists. Checks:
`model::kanamori::tests::listed_pairs_take_their_couplings`,
`ed::kanamori::tests::listed_pairs_reproduce_the_averaged_model`,
`tests/kanamori.rs` K5 (a listed pair equal to the lists: `G` to
`3e-16`, the exact state exactly) and K6 (the second-order coefficients
with a listed pair against the exact diagonalization).

*Remarks* : *Two-electron spectrum*

With constant and uniform couplings, two electrons in the orbitals `m` and
`m'` of one site have the energies `U' - J` (the triplet, threefold),
`U' + J`, `U + J'` and `U - J'` (three singlets): the triplet and the
first singlet are the states of one electron per orbital, which the
spin flip alone joins, the two others the states of the pair on one
orbital, which the pair hopping joins with `J'`. With `U' = U - 2 J`
and `J' = J` these are `U - 3 J`, `U - J`, `U - J` and `U + J`. The
spectrum is the check of the vertex below (`ed::KanamoriModel`,
section 5).

*Remarks* : *Single orbital*

With `n_orb = 1` no pair exists, `U'`, `J` and `J'` are inert and the
interaction is the Hubbard `U` of `born2.md`; with `J = J' = 0` the interaction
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
  `v_{(m up)(m down), (m' up)(m' down)} = J'` and
  `v_{(m' up)(m' down), (m up)(m down)} = J'`.

The signs follow from the operator ordering of section 1:
`S^+_m S^-_{m'} = c^dag_{m up} c^dag_{m' down} c_{m' up} c_{m down}` and
`P^dag_{m m'} = c^dag_{m up} c^dag_{m down} c_{m' down} c_{m' up}`,
each `c^dag_a c^dag_b c_d c_c` on one tuple, and the four images of a
tuple are one and the same operator, so a term `x c^dag_a c^dag_b c_d c_c`
is the vertex `v_{a b, c d} = x` with its images: the spin flip enters
with `-J` and the pair hopping with `J'`. The vertex is recorded per time step (`BareVertex::at`), the
Matsubara slot carrying the values of the initial state.

*Remarks* : *Checks*

With `n_orb = 1` the list holds the Hubbard tuples only and the Hartree-Fock
block and the second Born below are those of `hf.md` and `born2.md`; with
`J = J' = 0` the list is the density-density vertex of `vertex.md` with the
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
The spin-flip terms carry `rho` between the opposite spins of one
orbital and the pair-hopping terms between the two orbitals with
opposite spins, elements that vanish for a spin-block-diagonal `rho`,
and both terms between the two orbitals with equal spin: there the
pair hopping adds `J' rho_{(m' -sigma)(m -sigma)}` and the spin flip
`J rho_{(m -sigma)(m' -sigma)}` to
`Sigma^{HF}_{(m sigma)(m' sigma)}`, the Hund coupling of the block
(`J (rho + rho)` until V21, when the two couplings were one), and they
vanish only when the equal-spin coherences between the orbitals vanish
as well. The block is added to `h_eff` and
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
the sector matrix `K = h - mu N + H_int` is built in the physical
form of section 1 (the densities of `H_int`, the spin flip and the pair
hopping of `H_J`), with the Jordan-Wigner signs of `ed::basis` and
independently of the tuple list of the bare vertex that the
approximations use; the unit tests of `src/ed/kanamori.rs` compare the
two definitions (`tuples_reproduce_the_hamiltonian` and its case with
`J'`). The thermal state and the real-time
evolution are those of `ed::hubbard` through the `SectorModel` trait; with
`U' = J = J' = 0` and one orbital per site the model is `HubbardModel`.

## 6. The GW, TPP and TPH channels

The channels of `vertex.md` are defined for a density-density vertex.
The Kanamori vertex of section 2 has a density part, the matrix

```math
W_{a b} = \bar v_{a b, a b} = V_{a b} + W^{loc}_{a b}, \qquad
W^{loc}_{(m \sigma)(m' \sigma')} = \begin{cases}
    U_m, & m = m',\ \sigma \ne \sigma', \\
    U' - J, & m \ne m'\ \text{on one site},\ \sigma = \sigma', \\
    U', & m \ne m'\ \text{on one site},\ \sigma \ne \sigma',
\end{cases}
```

and zero elsewhere: `W^{loc}` between two orbitals of one site only, the
on-site `U_m` in both spin directions, with `U'` and `J` the averages of
the two orbitals. The density-channel equations apply to `W` unchanged;
the spin-flip and pair-hopping parts are not density-density. The
channels are projected onto these parts as follows.

*GW*: the matrix GW of `vertex.md`, section 4, with `W` as the vertex:
`P_{a b} = -i G_{a b}(t, t') G_{b a}(t', t)` over every pair,
`chi = P + P W chi`, `delta W = W chi W` and
`Sigma = Sigma^{HF} + i G delta W`, with the Hartree-Fock block of the
full vertex (section 3). The spin-flip and pair-hopping terms do not
enter the polarization and act through the Hartree-Fock block. With one
orbital per site (`U'` and `J` inert) this is the GW of the
density-density vertex `U + V_ij` of `vertex.md`, and `gw.md` when
`V_ij = 0`; with `J = J' = 0` it is that GW with the interaction matrix
`W_{m m'} = U'` between the orbitals of a site.

*TPP*: the particle-particle ladder of `vertex.md`, section 5, with the
full antisymmetrized vertex as the rung,

```math
v_{[a b], [c d]}(t) = \bar v_{a b, c d}(t),
```

the matrix element of `H_int` between the pair states `a < b` and
`c < d`: a symmetric matrix with the on-site `U` on the pairs
`(m up, m down)`, the density part on the pairs of two orbitals, the spin
flip between `(m up, m' down)` and `(m down, m' up)`, the pair hopping
between `(m up, m down)` and `(m' up, m' down)`, and the bonds. The
antisymmetric pair bubble, the ladder `T = Phi - Phi v T`, `W = v T v`
and the self-energy
`Sigma_{p q} = i sum_{b h} s_{p b} s_{q h} W_{[p b], [q h]}(1, 2) G_{h b}(2, 1)`
are those of the particle-particle channel; at order `v^2` the second
Born of section 4. With one orbital per site this is the
particle-particle ladder of `vertex.md`, and `tpp.md` when `V_ij = 0`;
with `J = J' = 0` that ladder with the diagonal rung `W_{a b}`.

*TPH*: the particle-hole ladder of `vertex.md`, section 5, `T = Phi -
Phi v T` (the alternating series since 2026-12-03, `tph.md`, section 2),
with the diagonal rung of the density part,
`v_{(p r), (q s)} = W_{p r} delta_{p q} delta_{r s}`. The spin-flip and
pair-hopping terms connect different particle-hole pairs and are no
diagonal rungs; they stay out of the ladder and act through the
Hartree-Fock block of section 3. With one orbital per site this is the
particle-hole ladder of `vertex.md`, and `tph.md` when `V_ij = 0`; with
`J = J' = 0` that ladder with the diagonal rung `W_{a b}`.

*Remarks* : *Alternatives not taken*

The generalized RPA over all particle-hole pairs with the full
antisymmetrized kernel would carry the spin-flip ladder of the `J` term
(`S^+_m` alternating with `S^-_{m'}`) next to the ring sum of the density
part; it does not reduce to the TPH of P6 and P7 and is a different
approximation, left for a later decision. It is the ladder
`KanamoriTPHFull` since 2026-12-04, a component of the TOA and FLEX of
`kanamori-third-order.md` and not a key of `[kanamori]` on its own.

*Status*: the channel definition was reviewed and decided on 2026-12-03
(the owner delegated the review, PLAN.md, section 9). The approximations
`KanamoriGW`, `KanamoriTPP` and `KanamoriTPH` are the keys `gw`, `tpp`
and `tph` of `[kanamori]`; the approximations defined for the
density-density vertex (`gw.md`, `tpp.md` and `tph.md`) still reject a
cluster with a non-zero `U'`, `J` or `J'`; the Hartree-Fock and the second Born
of the Kanamori vertex are `KanamoriHartreeFock` and `KanamoriSecondBorn`.

## 7. Implementation notes

- `src/model/kanamori.rs`: `BareVertex`, the tuple list of a `Cluster`
  and its per-step values; `Cluster` carries the lists `j` and `up` next
  to `u` (`with_kanamori`), both zero by default, and `jp`
  (`with_pair_hopping`), `J'` by default; `has_kanamori` sees `jp` and
  `jp_pair` too, so that a cluster with `J'` alone is not taken for a
  density-density one.
- `src/kernels/sunset.rs`: the three-line kernel at one time step.
- `src/sigma/kanamori.rs`: `KanamoriHartreeFock` and `KanamoriSecondBorn`
  as `SelfEnergy`; the two-time self-energy of the second Born is
  accumulated with `sunset_step` on the single dense block.
- `src/ed/kanamori.rs`: `KanamoriModel`; `src/ed/model.rs`: the
  `SectorModel` trait shared with `HubbardModel`.
- `[kanamori]` of the configuration: the keys of `[cluster]` and the
  optional lists `up`, `j` and `jp` per site-orbital (default zero,
  `jp` equal to `j`), with the drive targets `up.i`, `j.i` and `jp.i`;
  `[cluster]` does not know them.
- `src/sigma/pairs.rs`: the pair basis of the ladders (the canonical
  pairs `a < b`, the ladder matrices of the three channels and the
  contraction lists); `src/sigma/kanamori_ladder.rs`:
  `KanamoriGW`, `KanamoriTPP` and `KanamoriTPH` as `SelfEnergy` on the
  ladder core of `ladder.rs`, the keys `gw`, `tpp` and `tph` of
  `[kanamori]`; the acceptance cases are `tests/kanamori_ladder.rs`
  (`p8-cases.md`, section 4).
- Cost: a ladder of the pair basis has `m` pairs per site, `m = 6`
  (particle-particle) and `m = 12` (particle-hole) for two orbitals, and
  the Matsubara solve of the ladder grows as `m^3`; the second Born runs
  over the `80` tuples of the dimer pairwise instead. The measured run
  times and the peak memory are in `p8-cases.md`, section 5.

## 8. The Zeeman field (V9)

The Zeeman field (`hf.md`, section 1) enters the one-particle
Hamiltonian alone; the Kanamori vertex and the equations of this document
are unchanged and are evaluated spin-resolved. With `U' = J = J' = 0` and the
same field on the two orbitals of every site the model is the Hubbard
one (Z6 of `tests/zeeman.rs`, under Hartree-Fock, the second Born, GW and
the two ladders).
