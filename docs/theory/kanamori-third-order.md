# The third-order chains of the Kanamori vertex

The third-order approximation (TOA) and the fluctuation-exchange
approximation (FLEX) of the antisymmetrized Kanamori vertex. The
conventions of `kanamori.md` hold: `H_int = (1/4) sum \bar v_{a b, c d}
c^dag_a c^dag_b c_d c_c`, the tuple list of `model::BareVertex` with the
three antisymmetric images of every operator, the signs and the factors
of `i` of `vertex.md`, section 5, and the second Born self-energy of
`kanamori.md`, section 4. The approximations are `KanamoriTPHFull`,
`KanamoriToa` and `KanamoriFlex` (section 7), the keys `tph-full`, `toa`
and `flex` of `[kanamori]`.

## 1. The question

The FLEX and TOA of the Hubbard cluster (`flex.md`, `toa.md`) combine
channels with fixed weights, `- 2 Sigma^2B + Sigma^GW + Sigma^TPP +
Sigma^TPH` and `L^(3)_pp + L^(3)_ph - Sigma^2B`, which are exact through
the second order because every channel of the single-orbital Hubbard
vertex carries the second Born term once. The three channels of the
Kanamori vertex (`kanamori.md`, section 6) do not: TPP takes the full
vertex as the rung, GW and TPH the density part alone, and the spin-flip
and pair-hopping terms enter the second Born but neither of the two
ladders. A common weight would subtract the second order wrongly and the
third-order rings of the non-density terms would be missing. The weights
are therefore derived from the antisymmetrized vertex and fixed by the
measurement against the exact diagonalization (section 6).

## 2. The two channels of the antisymmetrized vertex

*Particle-particle*: the ladder of `KanamoriTPP`, the rung
`v_{[a b], [c d]} = \bar v_{a b, c d}` on the canonical pairs `a < b`,
the antisymmetric pair bubble, `T = Phi - Phi v T`, `W = v T v` and

```math
Sigma^{p p}_{p q}(1, 2) = i \sum_{b, h} s_{p b}\, s_{q h}\,
    W_{[p b], [q h]}(1, 2)\, G_{h b}(2, 1).
```

*Particle-hole*: the ladder with the full antisymmetrized kernel

```math
v_{(p r), (q s)}(t) = \bar v_{p s, q r}(t),
```

on every ordered pair a tuple scatters, the pairs `(a, d)` and `(c, b)`
of every tuple of the list, images included. The diagonal pairs `(p, p)`
belong to the basis: they carry the exchange elements `\bar v_{p q, q p}
= - W_{p q}` of the density part. With the particle-hole bubble

```math
\Phi^{p h}_{(p r), (q s)}(1, 2) = -i\, G_{p q}(1, 2)\, G_{s r}(2, 1),
    \qquad T = \Phi - \Phi v T, \qquad W = v T v,
```

```math
\Sigma^{p h}_{p q}(1, 2) = i \sum_{r, s} W_{(p r), (q s)}(1, 2)\,
    G_{r s}(1, 2).
```

The equation is the alternating one, as `tph.md` since 2026-12-03: the
kernel is the generalization of the diagonal density rung,
`v_{(p r), (q s)} = W_{p r} delta_{p q} delta_{r s}` on the pairs
`p != r`, to which it reduces for a density-density vertex.

*Remarks* : *Limits*

With `U' = J = 0` the ladder of the full kernel is not the particle-hole
T-matrix of `tph.rs` (`TMatrixPH`, the key `tph` of `[cluster]`): the
antisymmetrized kernel carries the second-order skeleton twice (section
3: both pairings of the two opposite-spin lines are in the tuple list),
the density rung of `tph.rs` once. In the ratio form of case K1 of
`tests/kanamori_third.rs`, against the pure second Born term, the excess
over the second Born is `1` for the ladder of the full kernel and `0`
for the T-matrix of `tph.rs`, on the Hubbard dimer (one orbital per
site) and on the two-orbital atom alike: the ladder is that T-matrix
plus the second Born (case K2, 2026-12-08; the excess of the difference
`+1.0065` and `+1.0014` on the dimer, `+1.0212` and `+1.0076` on the
atom, at the bases `U0` and `U0 / 2`). The third order agrees within the
remainder of the four-point formula: the third-order coefficient of the
difference minus the second Born is `2.3e-2` and `6.2e-3` of the signal
on the dimer, `2.7e-2` and `9.8e-3` on the atom, and shrinks with the
base. This is the relation behind case T2, where `KanamoriToa` and
`KanamoriFlex` reproduce `Toa` and `Flex` on the Hubbard dimer: the
Kanamori combinations take the weight `- 2` of the second Born where the
Hubbard ones take `- 1`.

*Remarks* : *The Kanamori TPH*

The `KanamoriTPH` of P8 is the block of the pairs `p != r` of a
density-density vertex: the density rung alone, the spin flip and the
pair hopping acting through the Hartree-Fock block only. It is a
different approximation and is not a component of the two combinations
below.

## 3. The second-order content

Each channel with the full vertex reproduces the complete second-order
skeleton at order `v^2`: the particle-particle channel once, as
`kanamori.md`, section 6, states for TPP; the particle-hole channel
twice. The ladder is `Sigma = i [v (Phi - Phi v Phi + ...)] v G`
(section 2), and its second-order term is

```math
i (v \Phi v)_{(p r), (q s)} G_{r s}(1, 2)
    = \sum_{a b c d} \bar v_{p b, a r}\, \bar v_{c s, q d}\,
        G_{a c}(1, 2)\, G_{d b}(2, 1)\, G_{r s}(1, 2),
```

which the antisymmetry of the vertex in its last pair, `\bar v_{p b, a r}
= - \bar v_{p b, r a}`, turns into the sum over every pair of tuples of
the list of `kanamori.md`, section 4: the direct and the exchange
contraction of the kernel are the two equal pairings of that section,
and the factor `1 / 2` of the second Born is missing. In the
particle-particle channel the antisymmetric pair bubble carries the
exchange product with the sign that leaves one copy.

The excess over the second Born is measured at the base `U0 / 4` of
`(U, U', J) = l (0.2, 0.12, 0.06)` on the atom of section 6, as the
second-order coefficient of the difference of the Matsubara elements
`G^M_{00}, G^M_{02}, G^M_{01}` to the second Born, in units of the pure
second Born term (the second Born minus the Hartree-Fock theory):
`TPP - 2B` `- 0.0069`, `L^(3)_pp - 2B` `- 0.0037`,
`TPHf - 2B` `+ 1.013`, `L^(3)_ph - 2B` `+ 1.019` (case K1), the same
ratios at `J = 0` and at `U' = J = 0`.

## 4. The combinations

With the two-time parts of the chains and of the second Born entry on
the same `G`,

```text
Sigma^TOA  = L^(3)_pp + L^(3)_ph - 2 Sigma^2B
Sigma^FLEX = L_pp + L_ph - 2 Sigma^2B
```

The weight `- 2` removes the second-order term that the two chains carry
three times and keeps it once (`1 + 2 - 2 = 1`); the Hartree-Fock block
of the full vertex is written once, by the pp chain. `L^(3)` is the
ladder truncated after its second rung, `T = Q - Q V Q` (`toa.md`): the
truncation leaves the Hartree part, the second Born term and one of the
two third-order chains. The full ladders carry the same third-order term;
their further rungs are of the fourth order and higher.

The two approximations are exact through the third order: the
third-order skeleton of the vertex is the two chains, and the
third-order terms that the self-consistent solution adds to the
observables are common to every approximation exact through the second
order. The weight `- 1` of the Hubbard TOA leaves a second-order error.

## 5. Relation to the Hubbard approximations

At `U' = J = 0` on single-orbital sites the two approximations are the
Hubbard ones, and the two sets of weights describe the same
approximation: the particle-hole channel of `tph.rs` carries the second
Born once and the third channel, GW, adds the density ring that the full
kernel carries by itself. The Kanamori FLEX therefore needs no separate
density channel: its full particle-hole ladder resums the density ring on
its own, and an independent GW term would count that ring twice (the
weight `- 2` of the second Born entry leaves the second Born once, `1 +
2 - 2`), so none is added. The two densities of rings differ from the
fourth order on: the FLEX of the Hubbard cluster counts the density ring
twice at the fourth order (`flex.md`, section 5), the Kanamori FLEX
resums every kernel element of the vertex in the one particle-hole
ladder.

## 6. The exact-diagonalization reference

The model is the two-orbital atom with the hopping `t = 0.5` between the
orbitals and `mu = 0.5` (about `2.1` electrons of four spin-orbitals),
`beta = 5`, at the coupling scales `l0, l0 / 2, l0 / 4, l0 / 8` of
`(U, U', J) = l (U0, U', J)` with `U0 = 0.2`. The distance of the
Matsubara elements `G^M_{00}, G^M_{02}, G^M_{01}` to the exact thermal
state scales as the fourth power of the couplings, and the third-order
coefficient extracted from the four points differs from the exact one by
a residual that shrinks with the base (the fifth order left by the four
points):

| set | `l0` | TOA: last exponent, residual | FLEX: last exponent, residual |
|---|---|---|---|
| `U' = 0.6 U`, `J = 0.3 U` | `1` | `3.87`, `8.54e-4` | `3.94`, `9.45e-4` |
| `U' = 0.6 U`, `J = 0.3 U` | `0.5` | `3.97`, `4.26e-5` | `3.99`, `3.15e-5` |
| `U' = 0.6 U`, `J = 0` | `1` | `3.76`, `2.00e-4` | `3.97`, `4.97e-4` |
| `U' = J = 0` | `1` | `3.96`, `2.36e-5` | `4.01`, `5.95e-5` |

The third-order signal, the exact coefficient minus the second Born one,
is `2.06e-3` at `l0 = 1` in the first set; the weight `- 1` leaves the
local exponent `1.95` at the smallest coupling (case T1,
`tests/kanamori_third.rs`).

## 7. Implementation notes

- `src/sigma/pairs.rs`: `PairBasis::scattered`, the pairs a tuple
  scatters, and `rung_ph_full`, the full kernel per step.
- `src/sigma/kanamori_ladder.rs`: `KanamoriTPHFull`, the particle-hole
  ladder of the full kernel through the ladder core of `ladder.rs`.
- `src/sigma/kanamori_third.rs`: `KanamoriTruncated`, the chain of a
  channel truncated after its second rung (`Chain::Pair`, `Chain::Hole`),
  and the combinations `KanamoriToa` and `KanamoriFlex`; the keys `toa`
  and `flex` of `[kanamori]`.
- The full kernel of the two-orbital atom has `16` pairs (`12` of
  `KanamoriTPH` and the `4` diagonal ones); the Matsubara solve of the
  ladder grows as the cube of that number.
- The key `tph-full` of `[kanamori]` (V10a, 2026-12-08): `KanamoriTPHFull`
  alone, `ClusterApproximation::KanamoriTPHFull` in
  `src/run/approximation.rs`, with the two-particle output of its channel
  `ph`; the example `configs/kanamori-tph-full.toml` is the atom of
  section 6 without a quench (`U = 0.5`).
- The acceptance cases are `tests/kanamori_third.rs` (K1, T1, T2, C;
  `docs/acceptance/v3-kanamori-third.md`; K2, the relation to the
  particle-hole T-matrix of `tph.rs`, and G, the golden standard
  `v4-kanamori-tph-full-atom-quench` of the quench of case C: V10a,
  `docs/acceptance/v4-index.md`, section 10).
- The entry on the start-up steps `0..=k` writes the bubble of every
  step before the rungs, as `LadderCore::write_start`: the quadrature of
  the rung at a step `n <= k` reads the bubbles of the steps up to `k`
  (the start-up rows of the Gregory weights take the Hermitian partner
  blocks of the later steps), which a single pass would leave at the
  values of the previous entry (zero in the first one, the one of the
  one-shot mode). The same order was given to the two Hubbard chains
  `toa.rs` and `kpoint_toa.rs` on 2026-12-04 (cases T6 and L6 of
  `docs/acceptance/v2-toa.md`), after the Oracle review of this document.

*Status*: the weights and the exactness through the third order were
measured against the exact diagonalization on 2026-12-04; the
conservation after a quench of `U` is case C. The Oracle review of the
2026-12-04 found the single-pass start entry of `KanamoriTruncated`
above; it is corrected, and no other blocking issue was reported. Since
V10a (2026-12-08) the key `tph-full` selects the full particle-hole
ladder alone; its case K2 corrected the Limits remark of section 2 (the
ladder is the particle-hole T-matrix of `tph.rs` plus the second Born).

## 8. The Zeeman field (V9)

The Zeeman field (`hf.md`, section 1) enters the one-particle
Hamiltonian alone; the Kanamori vertex and the equations of this document
are unchanged and are evaluated spin-resolved. With `U' = J = 0` and the
same field on the two orbitals of every site the model is the Hubbard
one (Z6 of `tests/zeeman.rs`, under Hartree-Fock, the second Born, GW and
the two ladders).
