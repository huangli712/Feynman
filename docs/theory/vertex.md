# The non-local density-density vertex

The on-site `U` and the non-local `V_ij` of a real-space cluster as one
density-density vertex matrix on the spin-orbitals, and the approximations
of `hf.md`, `born2.md` and `gw.md` written through it. The conventions of
`hf.md` hold: `K(t) = H_phys(t) - mu(t) N`, the spin-orbital
`a = (i, sigma)` at `2 i + sigma`, `i` the site-orbital, the cluster is one
dense block of size `d = 2 n`, `rho_ab = <c^dag_b c_a>`, and the signs and
the factors of `i` are those of the library's `bubble1` and `bubble2`.

## 1. The vertex matrix

The interaction is a density-density interaction on the spin-orbitals,

```math
H_int(t) = \frac{1}{2} \sum_{a b} V_{a b}(t)\, n_a n_b,
    \qquad
V_{a b}(t) = U_i(t)\, \delta_{i j}\, \delta_{\sigma, -\sigma'}
    + V_{i j}(t)\, (1 - \delta_{i j}),
```

with `a = (i, sigma)` and `b = (j, sigma')`: the on-site `U` couples the
two opposite spins of a site-orbital (the equal-spin entry vanishes by the
Pauli principle), and a non-local bond `V_ij` couples every spin of `i`
with every spin of `j`. The matrix is real and symmetric with a zero
diagonal, `V_{a a} = 0`. In terms of the interaction matrix `W` of the
site-orbitals (`Cluster::interaction`, `U_i` on the diagonal and `V_ij`
off it),

```math
V_{(i \sigma)(j \sigma')} = W_{i j}\, (1 - \delta_{i j} \delta_{\sigma \sigma'}).
```

The vertex is a dense `d x d` matrix per time step (`model::Vertex`),
the Matsubara slot carrying the values of the initial state; it multiplies
at the two time arguments of a two-time function, `V(t_1)` on the left and
`V(t_2)` on the right. The limit `V_ij = 0` is the on-site Hubbard vertex
of `gw.md` (the spin-flip matrix); `U = 0` is a purely non-local vertex.

## 2. Hartree-Fock

The Hartree-Fock self-energy of the vertex is instantaneous,

```math
\Sigma^{HF}_{a b}(t) = \delta_{a b} \sum_c V_{a c}(t)\, \rho_{c c}(t)
    - V_{a b}(t)\, \rho_{a b}(t),
```

the Hartree term on the diagonal and the Fock term, which is non-zero
only where the vertex connects equal spins (`V_ij` with `i != j`, through
the inter-site elements of `rho`). With `V_{(i \sigma)(i \sigma)} = 0` this
is eq. (HF) of `hf.md`; the spin-off-diagonal elements vanish with a
spin-block-diagonal `rho`. Every approximation of this document adds
`Sigma^HF` to `h_eff` and records it as its instantaneous block, so the
potential energy `1/2 Re Tr[Sigma^HF rho]` carries the Hartree and the
exchange energy. With a `V_ij` bond the total double occupancy is the
Hubbard channel of the interaction energy (`Cluster::uniform_u`,
`docs/theory/channels.md`); `Cluster::uniform_hubbard_u` stays `None`
and gives the rule without a bond.

## 3. Second Born

The second-order self-energy of the vertex has a direct and an exchange
term,

```math
\Sigma^{(2)}_{p q}(1, 2) = \sum_{b g} V_{p b}(t_1) V_{q g}(t_2)
    \left[
        G_{p q}(1, 2)\, G_{b g}(1, 2)\, G_{g b}(2, 1)
        - G_{p g}(1, 2)\, G_{b q}(1, 2)\, G_{g b}(2, 1)
    \right],
```

with `1 = (t_1, ...)` and `2 = (t_2, ...)`. Both follow from one
`Phi` functional (the second-order skeleton diagram with the antisymmetric
vertex), so the approximation is conserving with both terms and with the
Fock term of section 2; dropping the exchange breaks conservation.

*Remarks* : *Direct term*

The direct term is the sunset of `born2.md` with the bubble screened by
the vertex at both ends:

```math
P_{b g} = -i\, G_{b g}(1, 2)\, G_{g b}(2, 1),
    \qquad
W = V(t_1)\, P\, V(t_2),
    \qquad
\Sigma^{dir}_{p q} = i\, G_{p q}(1, 2)\, W_{p q}(1, 2),
```

the pairwise contraction `bubble1` of `G` with itself over every pair
`(b, g)`, two matrix products with the vertex at the time arguments of the
block, and the pairwise contraction `bubble2` of `G` with `W`. With
`V_ij = 0` only `b = (i, -sigma)` and `g = (j, -sigma)` survive and the
bubble of the opposite spin of `born2.md` is recovered.

*Remarks* : *Exchange term*

The exchange term

```math
\Sigma^{x}_{p q}(1, 2) = - \sum_{b g} V_{p b}(t_1) V_{q g}(t_2)\,
    G_{p g}(1, 2)\, G_{b q}(1, 2)\, G_{g b}(2, 1)
```

is a three-line contraction (`kernels::exchange_step`); it reads the two
lines `(1, 2)` and the line `(2, 1)` element by element as `bubble1`
does, the greater and the right-mixing components reconstructed from the
stored ones. With `t_1` the later and `t_2` the earlier time of a block,
the components written for every pair are

- Matsubara, `1 = tau`, `2 = 0`: `G_{p g}(tau) G_{b q}(tau) G_{g b}(beta - tau)`;
- lesser, stored at `(t_2, t_1)`:
  `G^<_{p g}(t_2, t_1) G^<_{b q}(t_2, t_1) G^>_{g b}(t_1, t_2)`, the two
  lines `(1, 2)` as stored, the line `(2, 1)` as the greater at `(t_1, t_2)`;
- greater at `(t_1, t_2)`:
  `G^>_{p g}(t_1, t_2) G^>_{b q}(t_1, t_2) G^<_{g b}(t_2, t_1)`, the two
  lines through the adjoint of the stored lesser, the line `(2, 1)` as
  stored;
- lesser at `(t_1, t_2)`: `G^<_{p g}(t_1, t_2) G^<_{b q}(t_1, t_2) G^>_{g b}(t_2, t_1)`,
  the two lines through the adjoint, the line `(2, 1)` as the greater at
  `(t_2, t_1)`, `G^<_{g b}(t_2, t_1) - [G^R_{b g}(t_1, t_2)]^dagger`;
- retarded at `(t_1, t_2)`: the greater there minus the lesser there;
- left-mixing: `G^{lmix}_{p g}(t, tau) G^{lmix}_{b q}(t, tau)` times the
  right-mixing line `G_{g b}(tau, t)`, read as the conjugate of the
  left-mixing element at `(t, \beta - tau)`.

*Remarks* : *The adjoint form of the lesser at `(t_1, t_2)`*

The lesser at `(t_1, t_2)` that enters the retarded block is the adjoint
of the stored lesser, `X^<(t_1, t_2) = -[X^<(t_2, t_1)]^dagger` element
by element; for the three-line product this puts the line `(2, 1)` at
`(t_2, t_1)`, not at `(t_1, t_2)` as in the lesser block. With the line
read at `(t_1, t_2)` in both, the self-energy does not satisfy the
adjoint relation between its components and the self-consistent dynamics
no longer conserves the particle number (a drift of order `V^2`
independent of the solver order, measured `2 times 10^-3` per particle on
the dimer with `V = 0.5`); with the adjoint form the undriven dimer is
stationary and the quenches of `V` conserve `N` and `E` to the
truncation error of the propagation (`docs/acceptance/p7-cases.md`). The
direct term needs no such care: `bubble2` takes the lesser of `W` at
`(t_1, t_2)` as the adjoint of the stored one.

With `V_ij = 0` the exchange carries the spin-off-diagonal elements
`G_{(i -sigma)(j sigma)}` and vanishes for a spin-block-diagonal `G`: the
on-site result of `born2.md` is unchanged.

## 4. GW

The RPA susceptibility resums the bubble chain with the full vertex,

```math
chi = P + P\, V\, chi,
    \qquad
W = V\, chi\, V,
    \qquad
\Sigma^{GW} = \Sigma^{HF} + i\, G\, W,
```

exactly as in `gw.md`, with the vertex matrix of section 1 in place of the
spin-flip matrix: `P` over every pair, the kernels `F = -P V(t_2)` and
`F^cc = -V(t_1) P` of the VIE2, `W = V(t_1) chi V(t_2)` and the pairwise
contraction `bubble2` of `G` with `W`. The instantaneous part is the
Hartree-Fock block of section 2 (the delta-function part of the screened
interaction gives the Fock term), so the approximation stays conserving
with a non-local `V_ij`. With `V_ij = 0` the Fock term vanishes and
`gw.md` is recovered.

## 5. The T-matrix channels

The ladders of `tpp.md` and `tph.md` are written for on-site pairs: the
rung `U` connects an on-site pair to itself and every bubble is a
pairwise product of two lines at the same orientation. A density-density
interaction does not change the state of a pair it acts on (`n_a n_b` is
diagonal), so under the vertex of section 1 the ladders keep that form
in the basis of the pairs that carry a bond. The channel is written with
the antisymmetrized vertex, the operator `V_{a b} n_a n_b` in the form
`1/4 sum \bar v_{a b, c d} c^dag_a c^dag_b c_d c_c` of `kanamori.md`:

```math
\bar v_{a b, c d} = V_{a b}\, (\delta_{a c} \delta_{b d} - \delta_{a d} \delta_{b c}).
```

*Remarks* : *Particle-particle channel*

The pair states `c^dag_a c^dag_b |0>` with `a < b` that carry a bond,
`m` of them (`d (d - 1) / 2` when every pair is bonded). The vertex is
diagonal in this basis, `v_{[a b], [c d]} = V_{a b} delta_{a c} delta_{b d}`,
and the free pair propagator is antisymmetric in both pairs,

```math
\Phi^{pp}_{[a b], [c d]}(1, 2) = -i \big[ G_{a c}(1, 2)\, G_{b d}(1, 2) - G_{a d}(1, 2)\, G_{b c}(1, 2) \big].
```

The ladder, the screened object and the self-energy are

```math
T = \Phi - \Phi * v\, T,
    \qquad
    W = v\, T\, v,
```

```math
\Sigma_{p q}(1, 2) = i \sum_{b, h} s_{p b}\, s_{q h}\,
    W_{[p b], [q h]}(1, 2)\, G_{h b}(2, 1),
    \qquad b \ne p, \ h \ne q,
```

with `[p b]` the unordered pair of the external line `p` and its partner
line `b`, `s_{x y}` the sign of the permutation that takes `(x, y)` to
the order of its pair (`+1` for `x < y`, `-1` for `x > y`), and the
partner line `b` closed with the partner line `h` of the second vertex.
The sign of the channel is positive (`F = +Phi v` in the VIE2); every
two-time function is a matrix over the pair basis and `v(t)` multiplies
at the time argument of every block, as in section 4.

*Remarks* : *Particle-hole channel*

The particle-hole pairs `c^dag_p c_r` with a bond, `p != r`, `n` of them
(`d (d - 1)` when every pair is bonded). The vertex is diagonal,
`v_{(p r), (q s)} = V_{p r} delta_{p q} delta_{r s}`: the rung returns a
pair to itself, as the rung `U` returns the pair `(sigma, -sigma)` to
itself in `tph.md`. The pair `(q, s)` at the earlier argument propagates
to `(p, r)` as

```math
\Phi^{ph}_{(p r), (q s)}(1, 2) = -i\, G_{p q}(1, 2)\, G_{s r}(2, 1),
```

and the ladder, the screened object and the self-energy are

```math
T = \Phi - \Phi * v\, T,
    \qquad
    W = v\, T\, v,
```

```math
\Sigma_{p q}(1, 2) = i \sum_{r, s} W_{(p r), (q s)}(1, 2)\, G_{r s}(1, 2),
```

with the positive sign of the channel (`F = +Phi v`), the sign of the
particle-particle ladder of section 4 (`tph.md`, section 2). The external line
`G_{p q}(1, 2)` is one line of every bubble and the partner line
`G_{r s}(1, 2)` closes the two vertices: the pairwise `bubble2`
contraction of `tph.md`.

*Remarks* : *Reduction to P6 and to the second Born*

With `V_ij = 0` only the on-site pairs carry a rung. In the
particle-particle channel the exchange product
`G_{i up, j down} G_{i down, j up}` vanishes for a spin-block-diagonal
`G`, `Phi_{[i i], [j j]}` is the pair bubble `Phi_{i j}` of `tpp.md`,
`W_{[i i], [j j]} = U_i T_{i j} U_j` and the self-energy is
`Sigma_{(i sigma)(j sigma)} = i W_{[i i], [j j]} G_{(j, -sigma)(i, -sigma)}(2, 1)`,
the pairwise `bubble1` contraction of `tpp.md` (the signs of the two
pairs cancel). In the particle-hole channel, for a spin-block-diagonal
`G`, the pairs `(i sigma, i, -sigma)` of both spin orientations are the
on-site ones and the bubbles between the two orientations vanish with the
spin-off-diagonal elements of `G`, so that
`T_{(i sigma, i -sigma), (j sigma, j -sigma)}` is `T^{sigma}_{i j}` of
`tph.md` and the self-energy is
`Sigma_{(i sigma)(j sigma)} = i U_i T^{sigma}_{i j} U_j G_{(i, -sigma)(j, -sigma)}(1, 2)`,
the pairwise `bubble2` contraction of `tph.md`; the spin-off-diagonal
elements of the self-energy vanish with those of `G`. For a `G` with
spin-off-diagonal elements the two spin orientations of the on-site
pairs couple through their bubbles, which the per-spin ladder of P6 does
not.

At order `V^2` the particle-particle self-energy is

```math
\Sigma^{(2)}_{p q} = \sum_{b h} V_{p b}\, V_{q h} \big[ G_{p q} G_{b h} - G_{p h} G_{b q} \big] G_{h b}(2, 1),
```

the second Born self-energy of section 3 with its direct and its exchange
term: the self-energy is the skeleton diagram of the second Born with
the free propagation `G_{c e} G_{d f}` of the intermediate pair replaced
by its ladder,
`Sigma_{p q} = 1/2 sum \bar v_{p b, c d} L_{c d, e f} G_{h b}(2, 1) \bar v_{e f, q h}`,
and `T` the antisymmetric part of `L` over the two orientations of each
pair,
`T_{[c d], [e f]} = (L_{c d, e f} - L_{c d, f e} - L_{d c, e f} + L_{d c, f e}) / (2i)`.
The particle-hole self-energy at order `V^2` is the direct term alone,

```math
\Sigma^{(2)}_{p q} = \sum_{r s} V_{p r}\, V_{q s}\, G_{p q}\, G_{s r}(2, 1)\, G_{r s}(1, 2),
```

as it is for the on-site interaction, where the exchange term vanishes
with a spin-block-diagonal `G`.

*Remarks* : *Alternatives not taken*

- Leaving the rung on the on-site pairs and `V_ij` to the Hartree-Fock
  block drops the ladder of the bonds.
- The generalized RPA over all `d^2` particle-hole pairs with the full
  antisymmetrized kernel `\bar v_{p q, s r}` adds the ring sum of the
  density part (the charge channel of GW) to the transverse ladder and
  does not reduce to the TPH of P6 at `V_ij = 0`: a different
  approximation.
- The exchange-like coupling of a pair `(p, r)` with the exchanged pair
  `(r, p)`, `\bar v_{p r, r p} = -V_{p r}`, is the form the transverse
  ladder takes in the equation-of-motion closure (`S^+` alternating with
  `S^-`); on a spin-block-diagonal input it generates the series of the
  self-ladder of `tph.md`. The self-ladder is kept: it is the literal
  form of `tph.md`, the rung returns a pair to itself, and it reduces to
  the per-spin ladder of P6 for a spin-block-diagonal `G`.

*Remarks* : *Cost*

The workspace of the ladder core (`src/sigma/ladder.rs`: five bosonic
contours of the block size) grows with the square of the number of pairs
relative to the density channel of the block size `d`:
`m^2 / d^2 = (d - 1)^2 / 4` for the particle-particle channel and
`n^2 / d^2 = (d - 1)^2` for the particle-hole channel, `2.25` and `9`
for the dimer (`d = 4`), `12.25` and `49` for four sites (`d = 8`),
`30.25` and `121` for six sites (`d = 12`).

*Status*: the channel definition was reviewed and decided on 2026-12-03
(the owner delegated the review, PLAN.md, section 9). `TMatrixPP` and
`TMatrixPH` solve the equations of this section when the cluster has a
`V_ij` bond and the on-site equations of P6 otherwise, and the support
matrix of P13 lists TPP and TPH for `U + V_ij`.

## 6. Implementation notes

`model::Vertex` builds the matrix from `Cluster::interaction` for the
library steps `0..=nt` and the initial state; `model::hartree_fock` is
eq. (HF) of section 2 and serves `HartreeFock`, `SecondBorn`, `GW`,
`TMatrixPP` and `TMatrixPH`. The second Born uses the vertex at the time
arguments of every block for `V P V` (`sigma::ladder::screen`) and for
the exchange kernel; the vertex function `S_{a b}(t_1, t_2)` of P3 is
replaced by the two matrix multiplications. The weak-coupling check of the
non-local vertex compares `Sigma^{(2)}` at fixed input `G` with the
scaling `V -> s V`, `Sigma^{(2)} -> s^2 Sigma^{(2)}`, and the on-site
reduction with the arithmetic of P3 to `10^-12`.
The T-matrix channels of section 5 run in the pair basis of
`src/sigma/pairs.rs` (`PairBasis::bonded`: the pairs that carry a bond,
the ladder matrices and the contraction lists); `TMatrixPP` and
`TMatrixPH` take it when the cluster has a `V_ij` bond and keep the
on-site channel of P6 otherwise. `tests/vertex.rs` checks the reduction
to the P6 ladders at `V_ij = 0` (elementwise to `10^-17`), the weak
coupling limit against the second Born, the stationarity and the
conservation of the quench, and compares the equilibrium densities and
interaction energies of a dimer with `U` and `V_ij` against the exact
diagonalization (`p7-cases.md`, cases S, C, C' and E of the ladders).

## 7. The Zeeman field (V9)

The Zeeman field (`hf.md`, section 1) enters the one-particle
Hamiltonian alone; the Kanamori vertex and the equations of this document
are unchanged and are evaluated spin-resolved. With `U' = J = 0` and the
same field on the two orbitals of every site the model is the Hubbard
one (Z6 of `tests/zeeman.rs`, under Hartree-Fock, the second Born, GW and
the two ladders).
