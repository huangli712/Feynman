# Lattice FLEX feasibility audit (S9B)

*Stage*: S9B of `.omo/plans/feynman-v2-observables.md` (optional; a
report, no code change). *Date*: 2026-12-04. *Baseline*: Feynman `1eed2a9`
with the uncommitted tree of the v2 stages S0-S9, KadanoffBaym `9ba596d`.

## 1. The question

The cluster FLEX of S8 is the combination

```text
Sigma^FLEX = - 2 Sigma^2B + Sigma^GW + Sigma^TPP + Sigma^TPH
```

with the Hartree term once (`src/sigma/flex.rs`, `docs/theory/flex.md`).
S9B asks whether the same combination can be built from the
momentum-space approximations of the lattice: what the spin treatment
of the lattice GW does to the channels of FLEX, whether anything is
counted twice, which change is needed, and whether the result is
doable.

## 2. The ingredients as they are

| Component | Cluster | Lattice | Equivalence |
|---|---|---|---|
| second Born | `SecondBorn` (`born2.rs`) | `KPointSecondBorn` (`kpoint_born2.rs`) | `tests/lattice.rs::r3_rings_match_the_real_space_cluster`: the rings of `N = 2, 3, 4`, `G` and `Sigma` after the Fourier transform, `1e-10` |
| GW | `GW` (`gw.rs`): the explicit-spin susceptibility `chi = P + P V chi` | `KPointGW` (`kpoint_gw.rs`): the same susceptibility in momentum space | the same case R3 |
| TPP | `TMatrixPP` (`tpp.rs`) | `KPointTPP` (`kpoint_tpp.rs`) through `kpoint_ladder.rs` | `tests/lattice.rs::r10_ladders_match_the_real_space_cluster` |
| TPH | `TMatrixPH` (`tph.rs`) | `KPointTPH` (`kpoint_tph.rs`) | the same case R10 |

The lattice ladders are the cluster ladders in the site basis, related
by the Fourier transform; they carry the on-site `U` alone and reject a
non-local `V` (as in the cluster before P7).

## 3. The spin structure of the lattice GW

The plan names one risk: a spin-averaged GW of the lattice against the
longitudinal and the transverse channels of FLEX. The lattice GW is not
spin-averaged. It solves the explicit-spin susceptibility with the
vertex `V_{sigma sigma'}(q, t) = V(q, t) + U (t) delta_{sigma, -sigma'}`
(`docs/theory/lattice.md`, section 6); when the Green's function is the
same for the two spins, the spin sum `S` and the spin difference `D`
decouple exactly,

```text
S_q = P_q + P_q (U + 2 V) * S_q,  \qquad  D_q = P_q - P_q U * D_q,
```

and the susceptibility of a spin block is `x = (S + D) / 2`. Both
channels are solved and both enter the screened interaction: the
longitudinal channel `S` (the vertex `U + 2 V`) and the transverse one
`D` (the alternating ladder of the on-site `U`). For the on-site `U`
alone `x = P / (1 - U^2 P * P)`: the second Born plus its even rings,
no `U^3` term, the spin selection of the cluster GW reproduced.

The decoupling needs a spin-independent Green's function. This holds
for every lattice model of this stage: the one-particle Hamiltonian
(the hopping, the Peierls phase of the electric field) and the initial
state are spin independent, and the self-consistent solution keeps the
symmetry (S9, case S, for the cluster; the lattice Green's functions
are stored per spin in the same layout). A spin-dependent drive does not
exist in the lattice table, so no case of the current model can break
the assumption.

## 4. The diagram content of the lattice combination

With the components of section 2 the lattice combination

```text
Sigma^FLEX_lattice = - 2 Sigma^2B_k + Sigma^GW_k + Sigma^TPP_k + Sigma^TPH_k
```

with the Hartree term once is the Fourier image of the cluster FLEX on
every translation-invariant cluster: each term is equivalent to its
cluster counterpart (R3 and R10), so the combination is equivalent as a
whole. Order by order it carries what the cluster definition carries
(`docs/theory/flex.md`): the Hartree term and the second order once
(`- 2 + 1 + 1 + 1`), the pp and the ph chains of the third order once
each, and the fourth-order ring twice, since GW and the ph ladder carry
the same `U^4` term with the same sign on a spin-symmetric input
(measured on the fixed input of the dimer in the review of this audit:
`abs (a4 - h4) / U^4` tends to zero under the halving of `U` while
`abs (a4 + h4) / U^4` stays at `0.38`, the sum of the norms). That
fourth-order double counting is the one of the frozen definition, not
one of the lattice: the lattice combination reproduces it as it is.
The double counting of the second order is removed by the same weight
as in the cluster.

## 5. Restrictions and risks

- On-site `U` alone: the lattice ladders reject a non-local `V`, so the
  lattice FLEX does so too (like `tpp` and `tph` of the lattice).
- The poles of the channels at half filling: the ph ladder next to the
  Stoner pole, GW next to the RPA pole (`docs/acceptance/p8-cases.md`
  records both for the cluster). The lattice combination inherits them;
  a case near a pole needs the same care as the cluster cases.
- Cost: per Matsubara and propagation step two second Born evaluations,
  the two VIE2 of GW with the screened interaction, and two ladders:
  about four to five times a ladder run. Memory: the eight bosonic sets
  of GW, the sets of the two ladders and of the second Born, per k
  point; the k points run in parallel as in the components.
- The accuracy is the one measured for the cluster in S9
  (`docs/acceptance/v2-flex.md`): the third order is exact, the fourth
  one is the channel resummation; at exact half filling the second Born
  has the same order, and from `U = 2` on the double occupancy is
  underestimated. The lattice combination does not change this.

## 6. The minimal change

No change of a definition and no change of a component. The work is the
assembly and its registration:

1. The combination of `src/sigma/flex.rs` acts block by block on the
   instantaneous part (`h_eff`) and on the two-time self-energy of each
   `(k, spin)` block; a `KPointFlex` applies the same weights to
   `KPointSecondBorn`, `KPointGW`, `KPointTPP` and `KPointTPH`. The
   weighted accumulation of `flex.rs` is shared, not duplicated.
2. `flex` in `LATTICE_APPROXIMATIONS` (`src/config/lattice.rs`) and
   `LatticeApproximation::Flex` (`src/run/approximation.rs`), the cli
   name list, an example `configs/lattice-flex.toml`.
3. Tests: the lattice FLEX against the cluster FLEX on the rings (the
   pattern of R3 and R10), `U -> 0`, the conservation after the quench,
   a golden of the quick profile.

An estimate: half a day to one day.

## 7. Conclusion

*Doable, no redesign.* The lattice GW already carries both spin
channels in their exact spin-symmetric form, every component of the
lattice combination is the Fourier image of its cluster counterpart, and
the weights of the cluster definition remove the only double counting.
The implementation is the assembly of four existing approximations and
its registration. It is not part of the first batch of v2 (the plan
does not promise it); it can follow the observables stages S11-S18
without touching them.
