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
exchange energy. The total double occupancy is unavailable when the
cluster has a `V_ij` bond (`Cluster::uniform_hubbard_u` is `None`).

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

The ladders of `tpp.md` and `tph.md` are written in the line basis, where
the on-site vertex acts diagonally; they reduce to the pair basis because
an on-site pair `(i up, i down)` is a single state. Under a
density-density vertex a pair `(a up, b down)` scatters within the two
states `{(a up, b down), (b up, a down)}` only: directly with `+V_{a b}`
and into the exchanged assignment with `-V_{a b}` (the antisymmetrized
two-body matrix element), and the particle-hole ladder couples `(a up, b
down)` with `(a down, b up)` in the same way. These channels need a
ladder core in the pair basis; the line-basis core of
`src/sigma/ladder.rs` covers them only for on-site pairs.

*Status*: the non-local T-matrix channels are **deferred** at P7. The
approximations `TMatrixPP` and `TMatrixPH` reject a cluster with a
`V_ij` bond (the constructor panics), the on-site channels of P6 are
unchanged, and the support matrix of P13 lists TPP and TPH as unsupported
for `U + V_ij`.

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
