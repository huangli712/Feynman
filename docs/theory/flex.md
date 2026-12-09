# The FLEX approximation for the cluster model

The fluctuation-exchange (FLEX) approximation of a real-space cluster with
the on-site Hubbard interaction and explicit spin, on the Kadanoff-Baym
contour. It is the approximation of the stages S7 to S9 of
`docs/acceptance/v2-contracts.md`, section 11.1, which fixes its
definition. This document derives the diagram content of that definition
and fixes the coefficients against which the implementation of S8 and the
acceptance of S9 are checked. The conventions follow `born2.md`, `gw.md`,
`tpp.md` and `tph.md`: the spin-orbital `a = (i, sigma)` sits at
`2 i + sigma`, the cluster is one dense block, and the signs and the
factors of `i` are those of the library's `bubble1` and `bubble2`.

*Notation.* The Luttinger-Ward functional carries the symbol `\Phi` with
the name of the approximation. The pair and particle-hole bubbles that
`tpp.md` and `tph.md` write `\Phi` are written `\Pi` here.

## 1. Scope

The `cluster` table with the on-site `U` of `born2.md`: no `V_ij` bond,
no Kanamori vertex, no Holstein term; since V10b (2026-12-08) the sites
may carry several orbitals with the intra-orbital `U` alone (section
12; until then single-orbital sites alone, the assertion N5 of
2026-12-04). Any other table or
model is rejected with `RunError::Unsupported`.

The first batch is the spin-symmetric Hubbard cluster: a spin-diagonal
`G` with `G_up = G_down` on a spin-symmetric `h` and a uniform `U`. The
acceptance of S9 covers this case only (section 5).

The lattice is not delivered. Section 8 audits its feasibility and
hands the result to S9B.

## 2. The definition

With the full self-energies of the four existing approximations, each
with its Hartree part, on the same `G`:

```math
\Sigma^{FLEX} = -2\, \Sigma^{2B} + \Sigma^{GW} + \Sigma^{TPP} + \Sigma^{TPH},
```

```math
\Phi^{FLEX}   = -2\, ( \Phi_H + \Phi^{(2)} ) + \Phi^{GW} + \Phi^{TPP} + \Phi^{TPH}.
```

Each functional is defined by its gradient, as in the documents of the
approximations: `\Sigma^X = \delta \Phi^X / \delta G` with
`\Sigma(1, 2) = \delta \Phi / \delta G(2, 1)`, which fixes it up to a
constant. The constant is never needed: the implementation evaluates
`\Sigma`, never `\Phi`.

*Properties.*

- `\Phi^{FLEX}` is a linear combination of `\Phi`-derivable
  functionals, so `\Sigma^{FLEX}` is `\Phi`-derivable: `N` is conserved
  under any drive, and the total energy when the Hamiltonian has no
  explicit time dependence (a quench to a constant Hamiltonian), as for
  the second Born approximation (`born2.md`, section 2).
- The Hartree part is carried once, `-2 + 1 + 1 + 1 = 1`. The
  implementation assembles the Hartree block once from the density
  matrix, exactly as `born2.rs` does, and forms the two-time part as the
  weighted sum of the four two-time self-energies:
  `\Sigma^{FLEX} - \Sigma^H = -2 \Sigma^{(2)} + ( \Sigma^{GW} - \Sigma^H )
  + ( \Sigma^{TPP} - \Sigma^H ) + ( \Sigma^{TPH} - \Sigma^H )`.
- `U -> 0` returns the free propagator. There is no named exact limit at
  a finite `U`, as for the second Born approximation.

## 3. The vertices and the bubbles

Two vertices appear, and they must not be exchanged. The density vertex
of `gw.md` flips the spin,

```math
V_{a b}(t) = U_i(t)\, \delta_{i j}\, \delta_{\sigma, -\sigma'},
    \qquad a = (i, \sigma),\ b = (j, \sigma'),
```

and the ladder vertex of `tpp.md` and `tph.md` keeps it,

```math
\bar V_{a b}(t) = U_i(t)\, \delta_{i j}\, \delta_{\sigma \sigma'}.
```

The three bubbles, one contraction per element and no matrix product:

```math
P_{a b}(t, t') = -i\, G_{a b}(t, t')\, G_{b a}(t', t)
```

the density bubble of the same spin (`gw.md`, section 2);

```math
\Pi^{p p}_{i j}(t, t') = -i\, G_{i j \uparrow}(t, t')\, G_{i j \downarrow}(t, t')
```

the pair bubble, two lines forward (`tpp.md`, section 2);

```math
\Pi^{p h, \sigma}_{i j}(t, t') = -i\, G_{i j \sigma}(t, t')\, G_{j i, -\sigma}(t', t)
```

the particle-hole bubble, the opposite-spin line reversed (`tph.md`,
section 2).

Throughout, `a' = (i, -\sigma)` and `b' = (j, -\sigma)` are the
opposite-spin partners of `a = (i, \sigma)` and `b = (j, \sigma)`. On a
spin-symmetric input the particle-hole bubble and the density bubble
coincide as site matrices, `\Pi^{p h, \sigma} = P` (one line forward, one
reversed); the pair bubble keeps its two forward lines and is a different
function. The channels differ by their vertex and by the line that closes
the self-energy (section 5).

## 4. Weak-coupling expansion at a fixed input

With a fixed spin-diagonal `G` and a pure on-site `U`, the self-energies
of the documents (`born2.md` section 2, `gw.md`, `tpp.md` and `tph.md`
section 4), with the common time arguments `(t, t')` omitted on the
right:

```math
\Sigma^{2B} - \Sigma^H = U_i U_j\, G_{a b}\, G_{a' b'}\, G_{b' a'}(t', t),
```

```math
\Sigma^{GW} - \Sigma^H = i\, G_{a b}\, [ V P V ]_{a b}
    + i\, G_{a b}\, [ V P V P V P V ]_{a b} + \cdots,
```

```math
\Sigma^{TPP} - \Sigma^H = i\, [ \bar V \Pi^{p p} \bar V ]_{a b}\, G_{b' a'}(t', t)
    - i\, [ \bar V \Pi^{p p} \bar V \Pi^{p p} V ]_{a b}\, G_{b' a'}(t', t) + \cdots,
```

```math
\Sigma^{TPH} - \Sigma^H = i\, [ \bar V \Pi^{p h} \bar V ]_{a b}\, G_{a' b'}(t, t')
    - i\, [ \bar V \Pi^{p h} \bar V \Pi^{p h} V ]_{a b}\, G_{a' b'}(t, t') + \cdots.
```

Three facts of the documents fix the content.

*Second order.* Every channel starts with the second Born term: the
`U^2` coefficient of GW, TPP and TPH is `(2B)` of `born2.md`, in the form
of the bubble of the channel times its closing line.

*Spin selection of GW.* The odd terms of `V \chi V` are spin-off-diagonal
and the spin-diagonal `G` takes the spin-diagonal part only, so GW has
even orders alone: no `U^3` term, the next term after `U^2` is `U^4`
(`gw.md`, section 3).

*The two chains.* The ladders alternate in sign in both channels
(`T = \Pi - \Pi \bar V \Pi + \cdots`), so the third order of TPP and the
third order of TPH carry the same minus sign (`tph.md`, section 2).

## 5. Channel weights and overlap subtractions

The weight with which each channel carries a diagram on a fixed
spin-symmetric input, and the weight left in `\Sigma^{FLEX}`:

| diagram | order | 2B | GW | TPP | TPH | FLEX |
|---|---|---|---|---|---|---|
| Hartree | `U` | 1 | 1 | 1 | 1 | `-2 + 1 + 1 + 1 = 1` |
| second order | `U^2` | 1 | 1 | 1 | 1 | 1 |
| pp chain, 3-cycle | `U^3` | 0 | 0 | 1 | 0 | 1 |
| ph chain, 3-cycle | `U^3` | 0 | 0 | 0 | 1 | 1 |
| ph ring, three bubbles | `U^4` | 0 | 1 | 0 | 1 | 2 |
| pp chain, four vertices | `U^4` | 0 | 0 | 1 | 0 | 1 |

*What is subtracted.* The term `-2 \Sigma^{2B}` subtracts the Hartree
term twice (four channels carry it) and the second-order diagram twice
(GW, TPP and TPH each start with it). Nothing else is subtracted: the
two third-order chains are distinct diagrams, one per channel.

*Third order.* The two chains are the only third-order diagrams of the
fixed-`G` expansion without a self-energy insertion: the `sigma` lines
form the chain `a -> b -> c` through the three vertices and the
`-sigma` lines form a 3-cycle with two orientations, one per channel
(`v2-contracts.md`, section 11.1). The third-order diagrams with a
Hartree insertion on a line of the second-order diagram arise from the
Hartree block of `h_eff` in the self-consistent solution, as for the
second Born approximation.

*Fourth order and beyond.* FLEX resums the three channels with the
weights of the table; it is not the exact fourth-order self-energy and
does not claim to be. On a spin-symmetric input the `U^4` term of the
particle-hole ladder is the one of GW with the same sign, not its
negative: both are the ring of three bubbles (`i U^4 G_{a b}` times
`sum_{k l} P_{i k} P_{k l} P_{l j}` in the notation of the vertices of
the channel), so the ring enters `\Sigma^{FLEX}` twice. Measured on the
fixed input of section 6 after the review of the S9B audit
(`src/sigma/flex.rs`, case F6): with `a4` and `h4` the `U^4` terms of
`GW - 2B` and of `TPH - 2B`, `abs (a4 - h4) / U^4` is `2.8e-2`, `1.4e-2`
and `6.8e-3` at `U` = 0.1, 0.05 and 0.025 (the `U^5` remainder of
`h4`, halving with `U`) while `abs (a4 + h4) / U^4` stays at `0.38`, the
sum of the norms. Until 2026-12-04 this paragraph said that the ring
cancels. The plan requires no more than the third order: the existing
approximations are checked against the diagrams and weights they cover,
not order by order against FLEX.

## 6. The reference coefficients and the checks of S8

The benchmark is the independent expansion of the chosen functional at a
fixed `G_0`, with `U -> U/2 -> U/4` on the dimer:

```math
\Sigma^{FLEX} - \Sigma^H = \Sigma^{(2)}
    - i\, [ \bar V ( \Pi^{p p} \bar V \Pi^{p p} ) \bar V ]_{a b}\, G_{b' a'}(t', t)
    - i\, [ \bar V ( \Pi^{p h} \bar V \Pi^{p h} ) \bar V ]_{a b}\, G_{a' b'}(t, t')
    + O(U^4).
```

The vertices `\bar V` carry the `U` of each of the three vertices; no
separate power of `U` multiplies the chains.

| Order | `\Sigma^{FLEX} - \Sigma^H` | Reference |
|---|---|---|
| `U^2` | `\Sigma^{(2)}` once | the second Born term, `born2.md` |
| `U^3` | the pp chain `- i [ \bar V ( \Pi V \Pi ) \bar V ] G(b' a')(t', t)` and the ph chain `- i [ \bar V ( \Pi V \Pi ) \bar V ] G(a' b')(t, t')` | `tpp.md`, `tph.md`, section 4 |
| `U^4` | the channel resummations with the weights `-2, 1, 1, 1` | the ladders |

*Checks (S8, fixed `G_0`, the free propagator).*

- F1: `\Sigma^{FLEX} - \Sigma^{2B} = O(U^3)` (local exponent 3): the
  Hartree and second-order rows of the table cancel.
- F2: `\Sigma^{FLEX} - \Sigma^{2B} - ( \Sigma^{TPP} - \Sigma^{2B} )
  - ( \Sigma^{TPH} - \Sigma^{2B} ) = \Sigma^{GW} - \Sigma^{2B} = O(U^4)`
  (exponent 4): the spin selection of GW.
- F3: the Hartree block equals that of the second Born approximation bit
  for bit.
- F4: `U -> 0` returns the free propagator.
- F5 (added in S8): each ladder beyond its third order, `L(U) - 8 L(U/2)`
  with `L` the ladder minus the second Born, is `O(U^4)` (exponent 4).

The exponents are measured on the dimer, where the leading coefficient
of each checked difference is nonzero. Measured in S8 (`flex.rs`, on a
fixed spin-diagonal input): F1 gives `| \Sigma^{FLEX} - \Sigma^{2B} | / U^3`
= 0.0568, 0.0518 and 0.0499 at `U` = 0.1, 0.05 and 0.025; F2 gives
0.1916, 0.1861 and 0.1847 at `U` = 0.2, 0.1 and 0.05, and the remainder
equals `\Sigma^{GW} - \Sigma^{2B}` to `5.2e-18`; F3 holds bit for bit,
F4 gives exactly zero; F5 gives 0.0827 and 0.0888 for TPP and 0.1073 and
0.0993 for TPH at `U` = 0.1 and 0.05. The Hubbard atom away from half
filling is the reference of the sign check of section 10, point 6.

*Acceptance (S9).* Atom and dimer against ED; `U -> 0`; the drift of `N`
and `E` not worse than the self-consistent 2B; a golden; the existing
goldens unchanged.

## 7. Relation to the existing approximations

- No order-by-order equality with GW, TPP or TPH is required or claimed.
  Each approximation is checked against the diagrams and weights of its
  column of the table of section 5 (`p6-cases.md`, `p7-cases.md`).
- GW and TPH are not the same approximation on a spin-symmetric input,
  although `\Pi^{p h} = P` there: GW has the even orders alone, TPH has
  all of them. They agree at the second order and at the fourth (the
  same ring with the same sign, section 5) and part at the third order
  and wherever the alternating ladder departs from the even orders of
  GW (`gw.md` sections 3 and 4, `tph.md` sections 2 and 4). The sentence
  "the same approximation" that `tph.md`, section 2, carried until
  2026-12-03 does not hold.
- FLEX must use the explicit-spin GW of `gw.md`. The spin-summed
  convention of the library's `chain_gw` has a `U^3` term (`gw.md`,
  section 3); in the combination it would add a third 3-cycle and spoil
  the third-order row.
- `tpp.md` and `tph.md` write `O(U^5)` after their `U^3` term. The ladder
  series has its next term at `U^4` (the next rung of `T`), as the
  closed form of the ring of the channel. S8 measured the exponent of
  each ladder beyond the third order (F5): a term of the fourth order
  for both ladders on a fixed input; the `O(U^5)` of the two documents
  does not hold there.

## 8. Lattice FLEX in momentum space

Delivered on 2026-12-04 (N1 of `.omo/plans/feynman-v3-capabilities.md`,
after the S9B audit `docs/assessment/2026-12-04-lattice-flex-audit.md`);
the implementation is `src/sigma/kpoint_flex.rs`. The scope is the
on-site `U` alone: a basis of several single-orbital sites per cell is
taken, and since V10b (2026-12-08) several orbitals per site (section
12; until then the constructor asserted `n_orb() == 1`, N5 of
2026-12-04).

*Definition.* The combination of section 2 with the momentum-space
components, each with its Hartree part, on the same `G`:

```text
Sigma^FLEX(k) = - 2 Sigma^2B(k) + Sigma^GW(k) + Sigma^TPP(k) + Sigma^TPH(k)
```

(`kpoint_born2.rs`, `kpoint_gw.rs`, `kpoint_tpp.rs` and `kpoint_tph.rs`:
the bubbles carry the momentum transfer `q`, the ladders are solved per
`q`, and the self-energy is `i sum_q` of the convolution of `G(k + q)`
with `W(q)` per pair `(k, q)`, `kpoint_ladder.md`). The two-time part is
the weighted sum of the four two-time self-energies, block by block of
every `(k, spin)`; the Hartree block is the one of the momentum-space
second Born, written once. The weights remove the second-order double
counting as in the cluster (`- 2 + 1 + 1 + 1`).

*Spin structure.* The lattice GW is not spin-averaged: it solves the
explicit-spin susceptibility (`lattice.md`, section 6) with the vertex
`V_{sigma sigma'}(q, t) = V(q, t) + U (t) delta_{sigma, -sigma'}`; when
the Green's function is the same for the two spins, the spin sum `S` and
the spin difference `D` decouple exactly,

```text
S_q = P_q + P_q (U + 2 V) * S_q,  \qquad  D_q = P_q - P_q U * D_q,
```

and the susceptibility of a spin block is `x = (S + D) / 2`. For the
on-site `U` alone `x = P + (P U) * (P U) * x` with
`(P U)(t, t') = P(t, t') U(t')` (that is `P / (1 - U^2 P * P)` for a
constant `U`): the second Born and its even rings, no `U^3` term, the
spin selection of the cluster GW (`gw.md`, section 3). The decoupling needs a spin-independent Green's function; since
V9 (2026-12-08) the lattice GW solves the four spin blocks of the
susceptibility instead (`lattice.md`, section 6), so a Zeeman field
(`hf.md`, section 1), which makes the Green's function of the two spins
differ, is covered: every component of the combination is evaluated
spin-resolved, and the combination and its weights are unchanged (Z3 to
Z5 of `tests/zeeman.rs`).

*Diagram content.* Every component is the Fourier image of its cluster
counterpart (`tests/lattice.rs`, R3 and R10), so the combination is
equivalent to the cluster FLEX as a whole and carries order by order what
section 5 lists: the Hartree term and the second order once, the pp and
the ph chains of the third order once each, and the fourth-order ring
twice, since GW and the ph ladder carry the same `U^4` term with the same
sign. That double counting is the one of the frozen definition, not one
of the lattice.

*Restrictions.* The on-site `U` alone: the constructor rejects a
non-local `V`, as the ladders do. Near half filling the ph ladder sits
next to the Stoner pole and GW next to the RPA pole
(`docs/acceptance/p8-cases.md`); the lattice combination inherits both, a
case near a pole needs the same care as the cluster cases. The cost is
about four times a ladder run (two second Born evaluations, the two VIE2
of GW and the two ladders per Matsubara and propagation step); the k
points run in parallel as in the components. The accuracy is the one
measured for the cluster (`docs/acceptance/v2-flex.md`): the third order
is exact, the fourth one is the channel resummation.

*Acceptance* (`tests/lattice_flex.rs`, `docs/acceptance/v3-index.md`): on
the rings `N = 2, 3, 4` the lattice FLEX equals the cluster FLEX after the
Fourier transform (`G` and `Sigma` within `3.4e-15`); at `U = 0` it
returns the free solution (bit for bit against a vanishing self-energy,
`3.6e-12` against the exact diagonalization on the Matsubara axis); after
the quench `U: 1 -> 2` on the ring of `N = 4` the drifts of `N` and of the
energy (`1.4e-4` and `3.6e-4` on the quick profile) stay within the
absolute thresholds of R6 and R11, which do not require the drift of FLEX
to stay below the one of the second Born (it is larger on the accepted
fourth-order dimer, `v2-flex.md`); the golden standard
`tests/golden/v3-lattice-flex-ring-quench.txt` is reproduced. The example
is `configs/lattice-flex.toml` (the `4 x 4` square lattice at `mu = 1`,
where the quenched state stays away from half filling).

## 9. Observables and conservation

As in `born2.md`, section 4: the densities from `\rho(t) = i G^{<}(t, t)`,
the total energy from the Galitskii-Migdal formula with the Hartree part
in `h_eff` and the two-time part `\Sigma^{FLEX} - \Sigma^H` of section 2,
and the conservation of `N(t)` and of the energy after a quench as
diagnostics of the discretization. The observables of
`v2-contracts.md`, section 4, read `G` only and are unaffected by the
approximation.

## 10. Points for the reviewer

1. The two vertices of section 3 must not be exchanged: the spin-flip
   vertex makes GW skip the odd orders, which keeps the third-order row
   of section 5 clean.
2. On a spin-symmetric input the `U^4` ring enters FLEX twice: GW and
   TPH carry the same term with the same sign (corrected on 2026-12-04
   after the review of the S9B audit; until then this point said that
   they cancel). The definition is exact through the third order only, as
   the plan requires.
3. The acceptance of S9 covers the spin-symmetric cluster only (section
   1).
4. `tpp.md` and `tph.md` write `O(U^5)` after the third-order term while
   the ladder series has its next term at `U^4`; S8 measured a fourth-order
   next term for both ladders (section 7).
5. The lattice audit of section 8 is an order-of-magnitude estimate, to
   be made precise in S9B.
6. The physics review of 2026-12-03 disputed the sign of the particle-hole
   chain: by its Wick count the two 3-cycles carry the same sign, which
   turns the particle-hole ladder into `T = \Pi - \Pi \bar V T`. Settled
   by `tests/flex_sign.rs` on 2026-12-03 against the exact Hubbard atom
   away from half filling, on both sides of it and at two bases: the
   exact third order of `G^M` is the pp chain *minus* the ph chain of the
   all-plus ladder (`|pair - pp + ph|` `8.5e-4` against `|pair - pp - ph|`
   `4.1e-3` at `U = 0.2`), and the *sum* of the two chains once the ladder
   alternates (`|pair - pp - ph|` `5.2e-4` at `U = 0.2` and `1.9e-5` at
   `U = 0.1`, shrinking as the fifth order left by the four points).
   The sign of the frozen contract, of `tph.md` and of `tph.rs` was
   corrected on the same day with the consent of the owner, and this
   document follows the corrected form.

## 11. The Zeeman field (V9)

With a Zeeman field (`hf.md`, section 1) every component of the
combination is evaluated spin-resolved, on a cluster as in momentum
space (the spin-structure paragraph of section 8), and the weights are
unchanged; the error of the site-spin densities against the exact
diagonalization starts at `U^4` (Z3 to Z5 of `tests/zeeman.rs`).

## 12. The multi-orbital form (V10b)

The FLEX approximation of a cluster whose sites carry several orbitals,
with the intra-orbital on-site interaction alone (V10b of the v4 plan,
gap G30). This section is the design written before the implementation,
in the order of design principle 4 of the plan.

*The model.* `n` sites with `n_orb` orbitals each, the site-orbital
`i = site * n_orb + orb`, a one-body Hamiltonian `h` over the
site-orbitals, and the interaction

```math
H_{int} = \sum_i U_i (t)\, n_{i \uparrow} n_{i \downarrow},
```

the intra-orbital `U` alone: no `U'_i`, no `J_i`, no `V_ij` bond. The
site-orbitals of one site are coupled by the hopping alone.

*Why the equations hold.* Sections 2 to 5 never use the number of
orbitals of a site. Their indices are the spin-orbital `a = (i, \sigma)`
and its site `i`; the vertices carry `U_i \delta_{i j}` (section 3); the
three bubbles are one contraction per element over the pairs `(i, j)`;
the counts of section 5 rest on the structure of the vertex alone, its
two pairs of legs on the same `i` and one of each spin, and on the
exchange channel being empty for it. With `i` read as the site-orbital,
the intra-orbital `U` has that structure on the site-orbitals: the
interaction is the on-site Hubbard interaction on a cluster whose sites
are the site-orbitals and whose hopping matrix is `h`.

*Statement.* With the site index read as the site-orbital index, every
equation and every count of sections 2 to 5 holds. The polarization
`P_{a b}`, the pair bubble `\Pi^{p p}_{i j}` and the particle-hole
bubble `\Pi^{p h, \sigma}_{i j}` are matrices over the site-orbitals,
off diagonal through the hopping between them, and the ladders and the
density channel are matrix equations on them: the kernel `F = s Q V` of
`ladder.rs` is the matrix product of the bubble with the vertex. With
`A U_k * B` the time convolution of `A` with `B` through `U_k` at the
middle time and `Q` the bubble of the ladder `X` (`\Pi^{p p}` or
`\Pi^{p h, \sigma}`),

```math
X_{i j \sigma} = Q_{i j \sigma} - \sum_k Q_{i k \sigma}\, U_k * X_{k j \sigma},
```

```math
\chi_{i \sigma, j \sigma'} = \delta_{\sigma \sigma'}\, P_{i j \sigma}
    + \sum_k P_{i k \sigma}\, U_k * \chi_{k -\sigma, j \sigma'}
```

(`P_{i j \sigma}` is `P_{a b}` with `a = (i, \sigma)` and
`b = (j, \sigma)`). A ladder element `(i, j)` couples the elements
`(k, j)` over every site-orbital `k`: the pair at `(j, j)` propagates
to `(k, k)`, interacts there and propagates on to `(i, i)`, the on-site
ladder of `tpp.md` and `tph.md` on `n n_orb` sites and no other
structure; the susceptibility of the density channel has its bare
polarization in the equal-spin blocks alone and is driven through the
opposite-spin ones, as `gw.md` on `n n_orb` sites. The self-energies
close as in section 4, the second Born term runs over the pairs `(i, j)`
of site-orbitals, and the combination and its weights are unchanged:

```text
Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH
```

the Hartree term once (`- 2 + 1 + 1 + 1`), the second order once, the
two third-order chains once each. `\Sigma^FLEX` is `\Phi`-derivable: `N`
is conserved under any drive, and the total energy once the Hamiltonian
has no explicit time dependence, after a quench to a constant one
(`toa.md`, section 6).

A cluster of `n` sites with `n_orb` orbitals each and the intra-orbital
`U` alone is a single-orbital Hubbard cluster of `n n_orb` sites, and
its FLEX approximation is the FLEX approximation of that cluster. The
cost is the one of `n n_orb` sites: the blocks are those of
`2 n n_orb` spin-orbitals.

*What is not covered.* The Kanamori couplings `U'` and `J`: the third
order of the antisymmetrized vertex has further contractions and other
weights (`kanamori-third-order.md`); the combinations of that vertex are
`KanamoriFlex` and `KanamoriToa`, the keys `flex` and `toa` of the
`[kanamori]` table, and the `[cluster]` table takes no `U'` or `J`. The
constructor of `Flex` keeps its assertion on a Kanamori vertex, as the
components do. A `V_ij` bond stays a configuration diagnostic
(`check_electronic` of `src/config/typed.rs`), and Holstein is not
covered.

*The lattice.* The same holds in momentum space (section 8). A cell of
`n_b` sites with `n_orb` orbitals each carries `s = n_b n_orb`
site-orbitals, the site-orbital index `site * n_orb + orb`, and `u` is
listed per site-orbital. The components are written on the `s x s`
blocks of every `(k, spin)` (`kpoint_born2.rs`, `kpoint_gw.rs`,
`kpoint_ladder.rs`): the bubbles element by element over the
site-orbitals of the cell, as the cluster bubbles are element by
element over the site-orbitals, the ladders solved per `(q, spin)` on
the kernel `F = s Q U`, the matrix product with the `s x s` vertex,
`W = U T U` the matrix product over the site-orbitals. In these files
the number of orbitals per site enters the cell-periodic phases of
`Core::cell_phase` (`kpoint_hf.rs`) alone, where the orbitals of one
site share the position of the site (besides the two assertions
`n_orb() == 1` that V10b removes). The combination of section 8 and its
weights are unchanged for any `s`; a non-local `V` stays refused.

*Checks.* The implementation is accepted by:

1. The single-orbital cases and golden standards are unchanged.
2. The isomorphism on the cluster: one site with two orbitals, the
   hopping `t` between them and the intra-orbital `U` give the same `G`
   and `Sigma` under FLEX as two single-orbital sites with the hopping
   `t`, to the rounding.
3. The rings of `N = 2, 3, 4` cells with two orbitals: the
   momentum-space FLEX against the cluster FLEX after the Fourier
   transform, `G` and `Sigma` within `1e-10`. The transform takes the
   `s x s` blocks of every `(k, spin)` onto the ring of cells and keeps
   the two orbital indices (the cluster site-orbital `cell * n_orb +
   orb`, the basis positions in the phases when the cell has several
   sites); the existing helpers of `tests/util/lattice.rs` assert
   single-orbital cells, so the case brings its own (the case F1 of
   `tests/lattice_flex.rs` otherwise).
4. `N` and the total energy are conserved after a quench on the
   multi-orbital cluster, on the interval of the constant Hamiltonian.
5. Against the exact thermal state (`KanamoriModel` at `U' = J = 0`) in
   the weak-coupling regime: the distance of the Matsubara elements to
   the exact state scales as the fourth power of the coupling, the third
   order being exact, as for the single-orbital cluster (section 6).

*Status*: implemented on 2026-12-08. The assertions `n_orb() == 1` of
`flex.rs` and `kpoint_flex.rs` and the two configuration diagnostics of
`src/config/typed.rs` are removed; the unit cases F6 of `flex.rs` and
K1 of `kpoint_flex.rs`, the configuration unit test and the CLI cases
are the acceptance of several orbitals per site. The checks of this
section are `tests/multi_orbital.rs`: M1, one site with two orbitals
against two single-orbital sites, gives `G` and `Sigma` identical to
the last bit under FLEX; M2, the rings of `N = 2, 3, 4` cells with two
orbitals, gives the momentum-space FLEX against the cluster FLEX within
`2.6e-15` (`G`) and `5.4e-15` (`Sigma`); M3, the conservation after a
quench on the ring of two cells, `|dN|/N` `8.1e-4` and `|dE|/N`
`1.5e-3` on the quick grid and `5.8e-5` and `1.6e-4` on the release
grid; M5, the golden standard `v4-multi-orbital-flex-quench`. The
check of the weak coupling is the case M4 of the same suite, with the
second Born and the TOA (`toa.md`, section 12): the error of FLEX
decreases from `8.9e-4` at the coupling `1 / 4` to `6.8e-7` at `1 / 32`.

*Review*: one Oracle round on blocking problems (2026-12-08) found four,
all corrected above: the three rung equations lacked the sum over the
intermediate site-orbital and wrongly closed the on-site element; the
energy conservation was stated for any drive; the refusal tests and the
Fourier transform of the checks were not listed.
