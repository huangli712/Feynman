# The T-matrix approximation in the particle-particle channel

The ladder approximation of a real-space cluster in the particle-particle
(pp) channel with the on-site Hubbard interaction and explicit spin
(`tpp.rs`). The conventions follow `born2.md` and `gw.md`: the spin-orbital
`a = (i, sigma)` at `2 i + sigma`, the cluster is one dense block, the
signs and the factors of `i` are those of the library's `bubble1` and
`bubble2`.

## 1. The channels of the on-site interaction

The interaction `U n_up n_down` scatters a `(up, down)` pair; the direct
channel is the ladder of an up and a down line. The exchange channel (two
equal spins) vanishes by the Pauli principle for the on-site interaction.
The bare term is the Hartree self-energy, `Sigma^H_{a a} = U_i n_{i, -sigma}`,
which goes into `h_eff` once (`hf.md`); the T-matrix below carries no
bare term and starts at order `U^2`.

## 2. The pair bubble and the ladder

The pair bubble of two spins at the same orientation is

```math
Phi_{i j}(t, t') = -i G_{i j up}(t, t') G_{i j down}(t, t'),
```

one `bubble2` contraction per site pair with the two lines read as they
are (`b1 b2 = a' b'`), no matrix product. It is a matrix in the site
orbitals; in the dense spin-orbital block it is carried on the spin
diagonal, `Phi_{(i sigma)(j sigma)} = Phi_{i j}` for both spins, so that
the kernels of the library take the block size.

The ladder resums the pair scatterings,

```math
T = Phi - Phi V T,  \qquad  T = (1 + Phi V)^{-1} Phi
    = Phi - Phi V Phi + Phi V Phi V Phi - \cdots
```

with the vertex `V = U \otimes 1`, diagonal in the site and the spin
(`V_{(i sigma)(j sigma')} = U_i delta_{i j} delta_{sigma sigma'}`): the
rung connects the pair `(i, j)` to itself. The sign of the channel is
positive (`F = +Phi V` in the VIE2); the spin-flip vertex of `gw.md`
would make the rung change the spin of the pair and is wrong here. In the
spin-symmetric case the equations are those of the library's `chain_tpp`
example, `Phi = -i G_{i j} G_{i j}` per site and spin.

## 3. The self-energy

The screened object and the self-energy are

```math
W = V T V,  \qquad
\Sigma_{(i sigma)(j sigma)}(t, t') = i W_{(i sigma)(j sigma)}(t, t')\,
    G_{(j, -sigma)(i, -sigma)}(t', t),
```

the pairwise `bubble1` contraction of `W` with the opposite-spin line at
the reversed arguments (read swapped as `B[b2, b1] = G_{b' a'}(t', t)`).
The Hartree term is in `h_eff`; the Fock term vanishes.

## 4. Weak-coupling expansion at a fixed input

With a fixed spin-diagonal `G` and a pure on-site `U`:

```math
\Sigma^{pp} = U_i U_j\, G_{i j sigma}(t, t')\, G_{i j, -sigma}(t, t')\,
    G_{j i, -sigma}(t', t)
    - U^3\, i [V (Phi V Phi) V]_{a b}\, G_{b' a'}(t', t) + O(U^4),
```

The `U^2` coefficient is the second Born self-energy of `born2.md` (the
particle-hole bubble of the opposite spin times the line of spin
`sigma`, in the form of a pair of opposite spins times the reversed
opposite-spin line). The `U^3` coefficient is the third order of the
ladder, with the minus sign of the channel; GW has no `U^3` term
(`gw.md`), so the two approximations part at this order. The exact
self-energy has a `U^3` term; the pp ladder carries its particle-particle
part. The term after `U^3` is of the fourth order, the next rung of `T`
(measured on a fixed input in S8, `flex.md`, section 6).

## 5. Discrete equations

The library solves `X + F * X = Q` with the mapping

```math
F = +Phi V, \qquad F^{cc} = +V Phi, \qquad Q = Phi,
```

the vertex at the second argument on the right and at the first argument
on the left of every block, as in `gw.md`. Per entry of the
approximation: at `MATSUBARA`, the bubble and the kernels on the
Matsubara component, `vie2_mat`, then `W` and `Sigma`; on the start-up
steps `0..=k`, the bubble and the kernels of every step, one
`vie2_start`, then `W` and `Sigma` per step; at a propagation step, the
bubble and the kernels of the step, one `vie2_timestep_ws`, then `W` and
`Sigma`. The machinery is the ladder core of `src/sigma/ladder.rs`; the
residual of the equation is checked in the convention of the solver
(`vie2_residual` of the driver) and is at the rounding level.

## 6. Observables

As in `born2.md`: the kinetic and potential energies from `G` and the full
`Sigma` (the Hartree part through `h_eff`), the conservation of `N(t)`
and of the energy after a quench as diagnostics.

## 7. Implementation notes

`src/sigma/tpp.rs`: `TMatrixPP` implements `SelfEnergy` on a
`LadderCore`: the on-site channel of this document on a cluster without a
`V_ij` bond, and the ladder of the pair basis otherwise (`vertex.md`,
section 5, the pairs that carry a bond in `src/sigma/pairs.rs`); the two
pair lists of the bubble and of the self-energy; the workspace of the core
(five bosonic `m x m` contours and the VIE2 workspace, `m` the number of
pairs) next to the driver's `G` and `Sigma`. The cost of a run grows as
`m^3` per Matsubara iteration (`p7-cases.md`, section 3).

## 8. The Zeeman field (V9)

With a Zeeman field (`hf.md`, section 1) the pair `(i up, j down)` and
the rung are unchanged and the bubble `Phi` carries the two spins of the
pair with `G_up` differing from `G_down`: the equations of section 2 are
evaluated as written (Z3 to Z5 of `tests/zeeman.rs`).
