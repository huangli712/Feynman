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
T^{sigma} = Phi^{sigma} - Phi^{sigma} V T^{sigma},  \qquad
T^{sigma} = (1 + Phi^{sigma} V)^{-1} Phi^{sigma}
    = Phi^{sigma} - Phi^{sigma} V Phi^{sigma} + \cdots
```

with the spin-diagonal vertex `V = U \otimes 1` of `tpp.md`: the rung
returns the pair `(sigma, -sigma)` to itself, so every spin has its own
ladder. The sign of the channel is positive (`F = +Phi V` in the VIE2),
the sign of the particle-particle ladder.

*Sign of the ladder.* The two third-order chains, the particle-particle
and the particle-hole one, enter the exact self-energy with the same sign
(`flex.md`, section 4). On the Hubbard atom away from half filling the
third-order coefficient of `G^M` of the exact thermal state is the sum of
the two chains as the alternating ladders carry them (`tests/flex_sign.rs`);
with the all-plus series `T = (1 - Phi V)^{-1} Phi`, the form of this
document until 2026-12-03, the ph chain entered with the wrong sign. The
all-plus series was motivated as an RPA chain; the particle-hole T-matrix
of the self-energy is not the RPA susceptibility.

*Relation to GW.* In the spin-symmetric case `Phi^{sigma}` is the density
bubble `-i G_{i j} G_{j i}`; the two approximations agree at the second
order and differ from the third order on: GW keeps the all-plus series of
`gw.md` through the spin-flip vertex and has no `U^3` term, the ladder is
the alternating series and carries one.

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
    - U^3\, i [V (Phi V Phi) V]_{a b}\, G_{a' b'}(t, t') + O(U^4).
```

The `U^2` coefficient is the second Born self-energy; the `U^3`
coefficient is the third order of the ladder with the minus sign of the
alternating channel, the same sign as the particle-particle term of
`tpp.md`. GW has no `U^3` term; on a spin-symmetric input the difference
`Sigma^{ph} - Sigma^{GW}` is of order `U^3`. The term after `U^3` is of
the fourth order, as in `tpp.md`.

## 5. Discrete equations

The library solves `X + F * X = Q` with

```math
F = +Phi V, \qquad F^{cc} = +V Phi, \qquad Q = Phi,
```

through the ladder core (`src/sigma/ladder.rs`) exactly as in `tpp.md`,
the sign included, the bubble and the self-energy contraction being the
only changes. The residual of the equation is checked in
the convention of the solver and is at the rounding level.

## 6. Observables

As in `born2.md`.

## 7. Implementation notes

`src/sigma/tph.rs`: `TMatrixPH` implements `SelfEnergy` on a
`LadderCore`: the on-site channel of this document on a cluster without a
`V_ij` bond, and the particle-hole ladder of the pair basis otherwise
(`vertex.md`, section 5), with the positive sign of the channel, as the
particle-particle ladder.

## 8. The Zeeman field (V9)

With a Zeeman field (`hf.md`, section 1) the particle-hole ladder keeps
`Phi^{sigma}` per spin, `Phi^{up}` differing from `Phi^{down}`, and its
difference from GW is of order `U^3` as in the spin-symmetric case; the
equations of section 2 are evaluated as written (Z3 to Z5 of
`tests/zeeman.rs`).
