# The third-order approximation (TOA) for the cluster and the lattice

The truncation of the Luttinger-Ward functional at the third order in the
on-site Hubbard interaction: `Sigma = Sigma^H + Sigma^{(2)} + Sigma^{(3)}`
with the complete third-order self-energy. It is the approximation of the
stages S15 to S17 of `docs/acceptance/v2-contracts.md`, section 11.2,
which fixes its definition. This document fixes the diagrams and their
factors, the relation to the existing approximations and the acceptance
cases against which the implementation of S16 and the acceptance of S17
are checked. The conventions follow `born2.md`, `tpp.md`, `tph.md` and
`flex.md`: the spin-orbital `a = (i, sigma)` sits at `2 i + sigma`, the
cluster is one dense block, the signs and the factors of `i` are those of
the library's `bubble1` and `bubble2`. The bubbles that `tpp.md` and
`tph.md` write `\Phi` are written `\Pi` here, as in `flex.md`.

## 1. Scope

The `cluster` table with the on-site `U` of `born2.md` (no `V_ij` bond,
no Kanamori vertex, no Holstein term, single-orbital sites alone: the
constructor asserts `n_orb() == 1` since N5, 2026-12-04) and the
`lattice` table with the
on-site `U` (no `V` term, as in `kpoint_ladder.md`; single-orbital
sites alone, a basis of several single-orbital sites per cell is
taken). Any other table or
model is rejected with `RunError::Unsupported`: **Kanamori and Holstein
are not supported.** The third order of the antisymmetrized Kanamori
vertex has further contractions (the exchange channels of `kanamori.md`)
and the electron-phonon third order is another expansion; neither is
covered by the diagram count of section 3.

The input is a spin-diagonal `G`, what the models produce. A
spin-asymmetric density (a polarized state, site-dependent couplings) is
allowed: the formulas hold for any spin-diagonal `G`. A `G` with
off-diagonal spin elements would open further third-order contractions
and is not covered.

## 2. The definition

```math
\Sigma^{TOA} = \Sigma^H + \Sigma^{(2)} + \Sigma^{(3)},
    \qquad \Phi^{TOA} = \Phi_H + \Phi^{(2)} + \Phi^{(3)},
    \qquad \Sigma^{(3)} = \Sigma^{(3, p p)} + \Sigma^{(3, p h)}.
```

`\Sigma^H` is the Hartree term of `born2.md`, section 2, in `h_eff`;
`\Sigma^{(2)}` is the second Born term `(2B)` of the same section;
`\Sigma^{(3)}` is the sum of the two third-order chains of the ladders
(section 4). Each functional is defined by its gradient, as in
`flex.md`: `\Sigma = \delta \Phi / \delta G`; the implementation
evaluates `\Sigma`, never `\Phi`.

*Properties.*

- `\Phi^{TOA}` is a truncation of the Luttinger-Ward functional, so
  `\Sigma^{TOA}` is `\Phi`-derivable: `N` and the total energy are
  conserved under any drive, as for the second Born approximation.
- `U -> 0` returns the free propagator. There is no named exact limit at
  a finite `U`: the approximation is exact through the third order of
  the self-energy and nothing more is claimed for it.
- The Hartree part is carried once. The two-time part is
  `\Sigma^{TOA} - \Sigma^H = \Sigma^{(2)} + \Sigma^{(3)}`.

## 3. The diagram content

At a fixed spin-diagonal `G`, the third-order 1PI self-energy diagrams
of the on-site Hubbard vertex without a self-energy insertion are two.
The Wick count: the external line of spin `sigma` passes through the
three vertices (the sites `i`, `k` and `j`; the couplings `U_i (t)`,
`U_k (\tau)`, `U_j (t')`), so the `sigma` lines form the chain
`i -> k -> j`, and at every vertex the other pair of legs carries the
spin `-sigma`; the three `-sigma` legs form a 3-cycle through the three
vertices, with two orientations:

| diagram | the `sigma` lines | the `-sigma` cycle | channel |
|---|---|---|---|
| pp chain | `i -> k -> j`, forward | `i -> k -> j` forward, `j -> i` back | particle-particle |
| ph chain | `i -> k -> j`, forward | `j -> i` forward, `j -> k -> i` back | particle-hole |

Each orientation enters once, with the same sign (one closed
`-sigma` loop and the three vertices give the same factor to both). The
third-order diagrams with a Hartree insertion on a line of the
second-order diagram arise from the Hartree block of `h_eff` in the
self-consistent solution, as for the second Born approximation
(`flex.md`, section 5). The exchange channel is empty for the on-site
interaction.

*The evidence.* The sum of the two chains is the exact third order of
the self-energy: on the Hubbard atom away from half filling, the
third-order coefficient of `G^M` of the exact thermal state is the
second Born term plus the pp chain plus the ph chain of the alternating
ladders (`tests/flex_sign.rs`, 2026-12-03, both sides of half filling
at the on-site energies `- 0.3` and `+ 0.3`): the residual of the sum is
`5.15e-4` at the base `u0 = 0.2` and `1.86e-5` at `u0 = 0.1`
(`eps = - 0.3`), `1.15e-4` and `3.50e-6` (`eps = + 0.3`), a fraction
of the pair that shrinks by more than twenty when the base is halved
(the fifth order left by the four points of the formula), while the
residual of the difference stays at the size of the pair. That settles
the sign of the ph chain, which the first form of `tph.md` carried with
the opposite sign.

## 4. The factors

The vertices and the bubbles of `flex.md`, section 3: the spin-diagonal
ladder vertex `\bar V_{a b} (t) = U_i (t) \delta_{i j} \delta_{\sigma \sigma'}`, the pair bubble with its two forward lines and the
particle-hole bubble with the opposite-spin line reversed,

```math
\Pi^{p p}_{i j} (t, t') = -i\, G_{i j \uparrow} (t, t')\, G_{i j \downarrow} (t, t'),
    \qquad
\Pi^{p h, \sigma}_{i j} (t, t') = -i\, G_{i j \sigma} (t, t')\, G_{j i, -\sigma} (t', t),
```

one contraction per element, no matrix product; `a = (i, sigma)`,
`b = (j, sigma)`, `a' = (i, -sigma)`, `b' = (j, -sigma)` throughout.
The third-order terms are the second rungs of the alternating ladders
of `tpp.md` and `tph.md`:

```math
\Sigma^{(3, p p)}_{a b} (t, t') = -i\, [ \bar V ( \Pi^{p p} \bar V \Pi^{p p} ) \bar V ]_{a b}\, G_{b' a'} (t', t),
```

```math
\Sigma^{(3, p h)}_{a b} (t, t') = -i\, [ \bar V ( \Pi^{p h} \bar V \Pi^{p h} ) \bar V ]_{a b}\, G_{a' b'} (t, t'),
```

with the common time arguments `(t, t')` omitted on the right and the
parentheses the rung: the time-ordered integral over the time `\tau` of
the middle vertex. The vertices carry the `U` of each of the three
vertices; no separate power of `U` multiplies the chains. In bare
propagators, with the spin `sigma` of the external line:

```math
\Sigma^{(3, p p)}_{(i \sigma)(j \sigma)} (t, t') = i\, U_i (t)\, U_j (t')\, \sum_k \int_C d\tau\, U_k (\tau)\,
    G_{i k \sigma} (t, \tau)\, G_{i k, -\sigma} (t, \tau)\, G_{k j \sigma} (\tau, t')\, G_{k j, -\sigma} (\tau, t')\, G_{(j, -\sigma)(i, -\sigma)} (t', t),
```

```math
\Sigma^{(3, p h)}_{(i \sigma)(j \sigma)} (t, t') = i\, U_i (t)\, U_j (t')\, \sum_k \int_C d\tau\, U_k (\tau)\,
    G_{i k \sigma} (t, \tau)\, G_{(k, -\sigma)(i, -\sigma)} (\tau, t)\, G_{k j \sigma} (\tau, t')\, G_{(j, -\sigma)(k, -\sigma)} (t', \tau)\, G_{(i, -\sigma)(j, -\sigma)} (t, t').
```

Five propagator lines and three vertices: the two bubbles and the
closing line, the `-sigma` cycle of section 3. A drive `U (t)` enters
through the coupling at the time argument of every vertex, as in the
ladders (`ladder.rs`).

*The ladder form.* With the ladders truncated after the second rung,

```math
T^{(3)} = \Pi - \Pi \bar V \Pi
    \qquad (\text{both channels, the alternating series of } tpp.md \text{ and } tph.md),
```

```math
\Sigma^{TOA} - \Sigma^H =
    i\, [ \bar V T^{(3), p p} \bar V ]_{a b}\, G_{b' a'} (t', t)
    + i\, [ \bar V T^{(3), p h} \bar V ]_{a b}\, G_{a' b'} (t, t')
    - \Sigma^{(2)}_{a b}.
```

Both channels start with the second Born term at `U^2`, which is why
`\Sigma^{(2)}` is subtracted once; the `U^3` terms are the two chains.
The implementation does not take the difference of the full ladders: it
evaluates the truncated rung `\Pi \bar V \Pi` itself, a two-time
convolution of two known functions with no integral equation to solve.

## 5. Relation to 2B, GW, TPP, TPH and FLEX

The weight with which each approximation carries a diagram on a fixed
spin-diagonal input (the table of `flex.md`, section 5, with the column
of TOA):

| diagram | order | 2B | GW | TPP | TPH | FLEX | TOA |
|---|---|---|---|---|---|---|---|
| Hartree | `U` | 1 | 1 | 1 | 1 | 1 | 1 |
| second order | `U^2` | 1 | 1 | 1 | 1 | 1 | 1 |
| pp chain, 3-cycle | `U^3` | 0 | 0 | 1 | 0 | 1 | 1 |
| ph chain, 3-cycle | `U^3` | 0 | 0 | 0 | 1 | 1 | 1 |
| fourth order and beyond | `U^4` | 0 | the ring series | the pp chain | the ph chain, the ring | the resummation `-2, 1, 1, 1` | 0 |

- **With the second Born.** `\Sigma^{TOA} - \Sigma^{2B} = \Sigma^{(3)}`,
  of the third order at a fixed `G`. TOA does not conflict with the
  definition of `born2.md`: it is the second Born approximation plus
  the two chains, with the same Hartree term and the same second-order
  term.
- **With GW.** GW has the even orders alone (`gw.md`, section 3): no
  `U^3` term, so it misses both chains. The `U^4` ring of GW and the
  one of the ph ladder are not in TOA.
- **With TPP and TPH.** Each ladder carries one of the two chains and
  its own `U^2` term; neither is the third order alone.
- **With FLEX.** `\Sigma^{FLEX}` agrees with `\Sigma^{TOA}` through
  `U^3` and adds the channel resummations from `U^4` on:
  `\Sigma^{FLEX} - \Sigma^{TOA}` is `O (U^4)` at a fixed `G`
  (`flex.md`, section 4). FLEX is exact through the third order as TOA
  is; beyond it FLEX carries the resummed ladders (with the `U^4` ring
  twice, `flex.md`, section 5) and TOA carries nothing. Neither is the
  exact fourth order; which one is closer to the exact solution beyond
  the weak-coupling range is not claimed here and is measured in S17.
- **Particle-hole covariance.** The particle-hole transformation maps
  the pp ladder onto the ph ladder, so the sum of the two chains is
  covariant, as the second Born term is (`v2-flex.md`, section 3). Where
  the transformation is a symmetry of the model and of the state (half
  filling at `mu = U / 2` of a bipartite cluster or lattice, a
  spin-symmetric state), the third-order term cancels and the error of
  TOA starts at the fourth order, like the one of the second Born and of
  FLEX; half filling alone is not enough (`mu = 1` is half filling of the
  dimer at `U = 2` only, `v2-flex.md`, section 4).
- **One-body observables.** An approximation exact through the `n`-th
  order of the self-energy is exact through the `(n + 1)`-th power of
  `U` in a one-body observable: the error of TOA is of the fourth order
  in the densities, the one of the second Born, GW, TPP and TPH of the
  third (the case W of `v2-flex.md` measured this for FLEX; S17 measures
  it for TOA).

## 6. Conservation and the energy

`\Phi`-derivable: the particle number is conserved under any drive, and
the total energy is conserved when the Hamiltonian has no explicit time
dependence after the preparation (a quench to a constant Hamiltonian);
under an explicitly time-dependent Hamiltonian the field does work on
the electrons and `E (t)` changes by its expectation value, whatever
the approximation. The drift of a run on the constant-Hamiltonian
interval is the truncation error of the propagation; its size is a
property of the grid and of the approximation, with no ordering implied
against the second Born one: case C of section 8 fixes its tolerance.
The total energy is the Galitskii-Migdal formula of `born2.md`, section
4, with the Hartree part in `h_eff` and the two-time part
`\Sigma^{(2)} + \Sigma^{(3)}`. The observables of `v2-contracts.md`,
section 4, read `G` only and are unaffected by the approximation.

## 7. The lattice

In momentum space (`kpoint_ladder.md`): the pair bubble `\Phi_{q sigma}`
at the total momentum `q` and the particle-hole bubble `\Psi_{q sigma}`
at the transferred momentum `q`, the products over the site-orbitals of
the cell, and the truncated rungs

```math
R_{q \sigma} = \Phi_{q \sigma}\, U\, \Phi_{q \sigma} \quad (p p),
    \qquad
R_{q \sigma} = \Psi_{q \sigma}\, U\, \Psi_{q \sigma} \quad (p h),
```

each with the minus sign of the alternating ladder. The self-energy is
the momentum-space second Born (`kpoint_born2.rs`) plus the two
contractions of `kpoint_ladder.md`, section 3, with `R` in the place of
`T` and the sign of the rung:

```math
\Sigma^{a b}_{k \sigma} = \Sigma^{2B, a b}_{k \sigma}
    - i \sum_q w_q [ U R^{p p}_{q \sigma} U ]^{a b} (1, 2)\, G^{b a}_{q - k, -\sigma} (2, 1)
    - i \sum_q w_q [ U R^{p h}_{q \sigma} U ]^{a b} (1, 2)\, G^{a b}_{k - q, -\sigma} (1, 2),
```

with the orbital indices `a b` of the cell: the lines at the same
arguments carry the indices of the output element, the line at the
reversed arguments carries them swapped, `G^{b a} (2, 1)`, as
`bubble1_step` reads it (`kpoint_ladder.md`, sections 1 and 3, writes the
reversed lines elementwise, which coincides for a cell with one orbital
only); the particle-hole bubble `\Psi_{q \sigma}` reads its reversed
line the same way, and the pair bubble and the pair channel close on the
momenta `q - k` and the hole channel on `k - q`, as there. The product
`[ U R U ]` is the matrix product over the site-orbitals of the cell, as
`screen` forms it. On a translation-invariant ring with a uniform `U`
the matrices of the cluster TOA are circulant, and the correspondence of
`kpoint_ladder.md`, section 4, holds: the lattice TOA agrees with the
cluster TOA to the rounding level once the result is transformed back
(the structural acceptance of the lattice, as the cases against the
cluster ladders in `tests/lattice.rs`). A ring with one orbital per cell
cannot tell the swapped indices from the elementwise ones; the cell of
two site-orbitals at one k point can and is a check of S16 (T5).
uniform `U` the matrices of the cluster TOA are circulant, and the
correspondence of `kpoint_ladder.md`, section 4, holds: the lattice TOA
agrees with the cluster TOA to the rounding level once the result is
transformed back (the structural acceptance of the lattice, as the cases
against the cluster ladders in `tests/lattice.rs`).

## 8. The checks of S16 and the acceptance of S17

*Checks of S16 at a fixed `G_0`* (the free propagator of the dimer,
`U -> U/2 -> U/4`, the exponents measured where the leading coefficient
of the checked difference is nonzero, as in `flex.rs`):

- T1: `U -> 0` gives no self-energy.
- T2: `\Sigma^{TOA} - \Sigma^{2B}` is `O (U^3)` (exponent 3) and equals
  the third order of the ladders:
  `\Sigma^{TOA} - \Sigma^{2B} - ( \Sigma^{TPP} - \Sigma^{2B} ) - ( \Sigma^{TPH} - \Sigma^{2B} )`
  is `O (U^4)` (exponent 4).
- T3: `\Sigma^{FLEX} - \Sigma^{TOA}` is `O (U^4)` (exponent 4).
- T4: the Hartree block equals that of the second Born approximation bit
  for bit.
- T5: at a fixed `G`, scaling the couplings by `s` scales the
  second-order term by `s^2` and the third-order one by `s^3` (the
  vertex at each of the three vertices); the lattice TOA equals the
  cluster TOA on the rings of `tests/lattice.rs` (one orbital per cell)
  and on a cell of two site-orbitals at one k point (the dimer as its
  own supercell), the case that tells the swapped indices of the
  reversed lines from the elementwise ones.

*Acceptance of S17* (`tests/toa.rs`, `docs/acceptance/v2-toa.md`):

| Case | Check |
|---|---|
| Z | `U = 0` returns the free solution; `G^M`, `rho^M` and the densities against the exact solution |
| E | the exact diagonalization. The atom away from half filling (`eps = +- 0.3`, `beta = 5`), the construction of `tests/flex_sign.rs`: with `z` the Matsubara component `G^M` on the common grid and the four-point formula at `u0, u0 / 2, u0 / 4, u0 / 8` (which keeps the constant term, so the `U = 0` baseline and the common first and second orders must cancel in the differences), the third order of `z_{TOA} - z_{2B}` is the exact pair of chains `z_exact - z_{2B}`: the residual below `0.3` of the pair at `u0 = 0.2` and below `0.15` at `u0 = 0.1` (the fifth order left by the formula; the two ladders measure `5.15e-4` and `1.86e-5` there against the pair `2.89e-3` and `2.14e-4`), on both sides of half filling. The densities of the asymmetric dimer after the interaction quench (`v2-flex.md`, section 3) against the exact evolution at `u = 1/2, 1/4, 1/8`: the local exponent of the error of TOA in `3.5 .. 5.0` (the second Born, GW, TPP and TPH: `2.7 .. 3.6`); the errors themselves against the second Born and FLEX are recorded. The error tables of `docs/acceptance/approximation-error/v2/toa/` |
| F | against FLEX on the asymmetric dimer of case E, on the same grids: `e (u)` the largest absolute difference of the site densities of TOA and FLEX over the run at the coupling `u`; the local exponents `log2 (e (u) / e (u / 2))` at `u = 1/4` and `u = 1/8` in `3.5 .. 5.0`: the two approximations part at the fourth order |
| C | conservation after the quench, on the constant-Hamiltonian interval of the run (the dimer `U: 0 -> 2` at `mu = 1`, the atom `U: 0 -> 1.5` at `mu = 0.5`; the orders 2 and 4, the grid of `v2-flex.md`, case C): `abs (dN) / N` and `abs (dE) / N` over the run below `5e-3`, and at the order 4 below a tenth of the order 2 (the truncation error of the propagation); the drifts of the second Born on the same grid are recorded |
| L | the lattice TOA of the ring and of the two-orbital cell against the cluster TOA (T5), on the grid of the acceptance |
| G | the golden standards of the cluster and of the lattice; the existing goldens unchanged |

The example configurations are `configs/cluster-toa.toml` (the dimer
under the quench `U: 0 -> 2`) and `configs/lattice-toa.toml`.

## 9. Implementation plan (S16)

- `src/sigma/toa.rs`: `Toa` implements `SelfEnergy` on a cluster with
  the on-site `U` alone. The Hartree block from the density matrix, as
  `born2.rs`; the second-order rows by the on-site kernel of
  `born2.rs`; per channel the bubble of the ladders (the pair bubble by
  `bubble2_lines_step`, its two lines at the same arguments; the
  particle-hole bubble by `bubble1_step`, the opposite-spin line at the
  reversed arguments with the indices swapped), the rung
  `\Pi \bar V \Pi` (one two-time convolution, the components by the
  Langreth rules with the start-up rows of the Gregory weights, as the
  VIE2 of the ladders forms its products) and the closing contraction
  of the ladders with the rung in the place of the screened ladder and
  the factor `- i`: the pair channel by `bubble1_step`, the closing line
  `G_{b' a'} (t', t)` at the reversed arguments with the indices swapped
  (`sigma_pairs` of `tpp.rs`); the particle-hole channel by
  `bubble2_lines_step`, the closing line `G_{a' b'} (t, t')` at the same
  arguments (`tph.rs`); the couplings at the arguments of the vertices.
- `src/sigma/kpoint_toa.rs`: the same on the bubbles and the
  contractions of `kpoint_ladder.rs` (`bubble` and `contract`: the pair
  channel closes by `bubble1_step`, the hole channel by
  `bubble2_lines_step`), in parallel over the k points.
- `toa` in `CLUSTER_APPROXIMATIONS` and `LATTICE_APPROXIMATIONS`,
  `ClusterApproximation::Toa` and `LatticeApproximation::Toa` in
  `src/run/approximation.rs`; a cluster with a `V` bond is rejected, as
  the second Born approximation of this scope rejects it.
- The entry on the start-up steps `0..=k` writes the bubble of every
  step before the rungs, as `LadderCore::write_start`: the quadrature of
  the rung at a step `n <= k` reads the bubbles of the steps up to `k`,
  which a single pass would leave at the values of the previous entry
  (zero in the first one, the one of the one-shot mode). The two
  writers had the single pass until 2026-12-04; the cases T6 and L6 of
  `docs/acceptance/v2-toa.md` pin the two passes.

## 10. Points for the reviewer

1. The two chains enter with the same sign, once each; the evidence is
   the exact atom (section 3), which settled the sign of `tph.md` on
   2026-12-03. The first form of `tph.rs` carried the ph chain with the
   opposite sign.
2. `kpoint_ladder.md`, section 2, writes the particle-particle ladder
   with a plus sign, `T = \Phi + \Phi U * T`, and the module remarks of
   `kpoint_ladder.rs` write `T = Q + s Q U T`; the code solves
   `X + F X = Q` with `F = + Q U` in both channels, the alternating
   series of `tpp.md`, `tph.md` and `flex.md`, which this document
   follows. The two texts predate S15 and are not modified here.
3. The approximation is exact through the third order of the
   self-energy; it has no `U^4` term and makes no claim beyond it
4. Kanamori and Holstein are not supported (section 1).
5. The review of 2026-12-04 (Oracle, Momus) found section 9 directing
   both closing contractions through `bubble2`; the pair channel closes
   through `bubble1_step`. Corrected before S16, with the reversed-line
   indices of section 7 and the pass rules of the cases C, E and F.
4. Kanamori and Holstein are not supported (section 1).
