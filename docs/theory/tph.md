# The T-matrix approximation in the particle-hole channel

The ladder approximation of a real-space cluster in the particle-hole
(ph) channel with the on-site Hubbard interaction and explicit spin
(`tph.rs`). Conventions as in `tpp.md`.

## 1. The channels of the on-site interaction

The particle-hole ladder of a spin `sigma` particle and a spin `-sigma`
hole. The exchange channel vanishes for the on-site interaction; the
bare term is the Hartree self-energy in `h_eff` (`hf.md`), and the
T-matrix below carries no bare term and starts at order `U^2`.

## 2. The bubble and the ladder

The particle-hole bubble of the spin `sigma`,

```math
Phi^{sigma}_{i j}(t, t') = -i G_{i j sigma}(t, t') G_{j i, -sigma}(t', t),
```

one `bubble1` contraction per site pair with the opposite-spin line at
the reversed arguments, no matrix product; in the dense spin-orbital
block it sits on the spin diagonal,
`Phi_{(i sigma)(j sigma)} = Phi^{sigma}_{i j}`, one bubble per spin. The
ladder resums the particle-hole scatterings of the pair with itself,

```math
T^{sigma} = Phi^{sigma} + Phi^{sigma} V T^{sigma},  \qquad
T^{sigma} = (1 - Phi^{sigma} V)^{-1} Phi^{sigma}
    = Phi^{sigma} + Phi^{sigma} V Phi^{sigma} + \cdots
```

with the spin-diagonal vertex `V = U \otimes 1` of `tpp.md`: the rung
returns the pair `(sigma, -sigma)` to itself, so every spin has its own
ladder. The sign of the channel is negative (`F = -Phi V` in the VIE2),
the sign of an RPA chain.

*Relation to GW.* In the spin-symmetric case `Phi^{sigma}` is the density
bubble `-i G_{i j} G_{j i}` and `T` is the RPA susceptibility of
`gw.md`; the self-energy below is `i G W` with `W = V T V`. The
particle-hole ladder and GW are then the same approximation, and they
differ only in the explicit-spin extension: GW forms one susceptibility
from the spin-diagonal density bubbles through the spin-flip vertex, the
ladder forms one T-matrix per spin from the mixed-spin bubbles.

## 3. The self-energy

The screened object and the self-energy are

```math
W = V T V,  \qquad
\Sigma_{(i sigma)(j sigma)}(t, t') = i W_{(i sigma)(j sigma)}(t, t')\,
    G_{(i, -sigma)(j, -sigma)}(t, t'),
```

the pairwise `bubble2` contraction of the opposite-spin line with `W` at
the same arguments. The Hartree term is in `h_eff`; the Fock term
vanishes.

## 4. Weak-coupling expansion at a fixed input

With a fixed spin-diagonal `G` and a pure on-site `U`:

```math
\Sigma^{ph} = U_i U_j\, G_{i j sigma}(t, t')\, G_{i j, -sigma}(t, t')\,
    G_{j i, -sigma}(t', t)
    + U^3\, i [V (Phi V Phi) V]_{a b}\, G_{a' b'}(t, t') + O(U^5).
```

The `U^2` coefficient is the second Born self-energy; the `U^3`
coefficient is the third order of the ladder with the plus sign of the
channel, the particle-hole counterpart of the term of `tpp.md`. GW has no
`U^3` term; on a spin-symmetric input the difference `Sigma^{ph} -
Sigma^{GW}` is of order `U^3`.

## 5. Discrete equations

The library solves `X + F * X = Q` with

```math
F = -Phi V, \qquad F^{cc} = -V Phi, \qquad Q = Phi,
```

through the ladder core (`src/sigma/ladder.rs`) exactly as in `tpp.md`,
with the sign of the channel as the only change next to the bubble and
the self-energy contraction. The residual of the equation is checked in
the convention of the solver and is at the rounding level.

## 6. Observables

As in `born2.md`.

## 7. Implementation notes

`src/sigma/tph.rs`: `TMatrixPH` implements `SelfEnergy` on a
`LadderCore`: the on-site channel of this document on a cluster without a
`V_ij` bond, and the particle-hole ladder of the pair basis otherwise
(`vertex.md`, section 5), with the negative sign of the channel.
