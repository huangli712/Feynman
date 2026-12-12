//
// Project : QuYuan (曲院)
// File    : docs/theory/kpoint-kanamori.md
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the feasibility stage of the Kanamori vertex in momentum space
//

# The Kanamori vertex in momentum space: the feasibility stage (V22)

*Stage*: V22 of `.omo/plans/feynman-v5-robustness-and-fills.md`, a
documentation stage: no physics code was written. *Scope decided by the
owner*: the first phase of V24 covers `2b`, `gw` and `tph` alone. This
document amends `kpoint_ladder.md` (section 6) and `lattice.md`
(sections 4 to 6); the real-space reference is `kanamori.md`. The
acceptance route and the scope recommendation are sections 9 and 10.

## 1. The vertex in the cell-periodic gauge

The Kanamori interaction joins the orbitals of one site
(`kanamori.md`, section 1). On a lattice it is on-site: independent of
the cell and of the momentum. In the cell-periodic gauge of
`kpoint_hf.rs` (`Core::cell_periodic_step`, whose phases are built per
site, the orbitals of one site sharing theirs) the vertex is the cluster
vertex of one site at every k point, the tuple list of
`model::kanamori.rs::build` for one site with `n_orb` orbitals. With a
site-orbital `m` and a spin `sigma` the index `(m sigma)`, and the pair
averages `U'`, `J` and `J'` of two orbitals `m < m'` (or the values of a
listed pair), the tuples are

```math
(m sigma, m bar{sigma}; m sigma, m bar{sigma}) = U_m,
(m sigma, m' sigma; m sigma, m' sigma) = U' - J,
(m sigma, m' bar{sigma}; m sigma, m' bar{sigma}) = U',
(m sigma, m' bar{sigma}; m bar{sigma}, m' sigma) = -J,
(m sigma, m bar{sigma}; m' sigma, m' bar{sigma}) = J',
```

with `bar{sigma}` the opposite spin, every tuple with its three
antisymmetric images. The first three lines are the density part, the
coupling of two densities `D_{(m sigma)(m' rho)}`,

```math
D_{(m sigma)(m' rho)} = delta_{m m'} delta_{rho bar{sigma}} U_m
    + (1 - delta_{m m'}) [ U'_{m m'} - J_{m m'} delta_{rho sigma} ],
```

the last two the spin flip and the pair hopping, which join different
spin-orbitals of the two densities and have no density-diagonal element.

Every approximation of the registry is built on blocks per k point and
spin, so the Green's function and the self-energy are diagonal in the
spin. A line between opposite spins vanishes, and with it the elements
of the Hartree-Fock block between opposite spins (`kanamori.md`, section
3), which vanish for a spin-diagonal density matrix; the equal-spin
elements and the second-order terms of the spin flip and of the pair
hopping are represented.

## 2. The route of `J = 0`: the listed bonds

With `J = J' = 0` the density part is the density-density interaction of
the on-site `U` and of `U'` between every pair of spins of two orbitals
of the cell. The momentum-space approximations `hf`, `2b`, `gw`, `tpp`
and `tph` take such an interaction today through the key `v` of the
lattice: a bond `{ oi = m, oj = m', r = [0], v = x }` between two
site-orbitals of one cell is accepted by the configuration and by the
constructors (measured: the four approximations run on `nk = [2, 2]`
with two orbitals).

The amplitude of such a bond is doubled. `Lattice::v_q` and
`bond_vertex` put `2 x cos (q . r)` at `(a, b)` and at `(b, a)`: a bond
between two different site-orbitals stands for the pairs
`(R, a) - (R + r, b)` and `(R, a) - (R - r, b)`, the same pairs when
`2 r = 0`, and the constructor of the pair basis joins the term twice
(`kpoint_pairs.rs`, `Types::new`), so the rung of its pair types is
`2 x` too. Measured with the binary at the Hartree-Fock level, one cell
of two orbitals, `U = 1`, `mu = 1`: the lattice with `x = 0.3` and the
cluster with the bond `V = 0.6` give the density `0.92310032672687` per
orbital, the cluster with `V = 0.3` gives `1.19945799317601`. So the
route of `J = 0` is

```math
v = U' / 2  between every two orbitals of the cell,  r = 0,
```

and the vertex of the Kanamori lists in momentum space must carry `U'`
once, not twice: it is built from the lists, not from the key `v`.

## 3. The pair bases and their rungs

The ladders with bonds run in a basis of pair types
(`kpoint_ladder.md`, section 6.1). For the on-site vertex of `n_orb`
orbitals per site the types are the same as those of the route of
`J = 0`, with the cell vector zero (every phase is `1`):

* the particle-hole channel: the on-site pairs `(m, m; up, down)` and
  `(m, m; down, up)` of every orbital, of rung `U_m`, and for `m < m'`
  the pairs `(m, m'; s, t)` and `(m', m; t, s)` for every pair of spins
  `(s, t)`, of rung
  `U'_{m m'} - J_{m m'} delta_{s t}`: `U'` for opposite spins, `U' - J`
  for equal spins;
* the particle-particle channel: the on-site pairs `(m, m; up, down)`,
  of rung `U_m`, and the pairs `(m, m'; s, t)` for every pair of spins,
  of the same rung.

The counts are those the constructor gives for the bonds of the route of
`J = 0` (`sigma::n_types`, pinned by `run::memory::tests::l3_on_site_inter_orbital_bonds_table`):

```math
m_{p h} = 2 n_{orb} + 8 C(n_{orb}, 2) = 2 n_{orb} (2 n_{orb} - 1),
m_{p p} = n_{orb} + 4 C(n_{orb}, 2) = n_{orb} (2 n_{orb} - 1),
```

`m_{p h} = 12` and `m_{p p} = 6` for two orbitals, `30` and `15` for
three, `56` and `28` for four.

The rung is diagonal in the types, as today: it takes the density
elements of the interaction between the two members of a pair alone. The
spin flip and the pair hopping have no such element, so they stay out of
the ladders of the first phase, as they do on the cluster: the dynamic
parts of `KanamoriGW` and `KanamoriTPH` use the density vertex alone
(`kanamori_ladder.rs`), while their Hartree-Fock block is that of the
whole vertex (section 10). What the rung of an inter-orbital pair lacks
today is the dependence on the spins of the pair: `PairLadder` gives one
amplitude of a bond to its four spin pairs alike.

## 4. The second Born

The second Born of the cluster is the sunset over every pair of tuples
(`sigma/kanamori.rs`, `kernels/sunset.rs`),

```math
Sigma^{(2)}_{p q} (1, 2) = 1 / 2 sum_{b c d e f h} v_{p b, c d} (t_1) v_{e f, q h} (t_2) G_{c e} (1, 2) G_{d f} (1, 2) G_{h b} (2, 1),
```

with `v` the antisymmetrized vertex and the external indices `p` the
first creation of the tuple at `t_1` and `q` the last annihilation of
the tuple at `t_2`. On the lattice the three internal lines carry
momenta `k_1` (`c` to `e`), `k_2` (`d` to `f`) and
`k_1 + k_2 - k` (`h` to `b`), conservation at the two vertices. This
contraction, with its factor `1 / 2` and the four images of every tuple,
is the reference of V24: the lines are filtered by the spin alone, and
every element `(m sigma, m' sigma)` is kept. By the two tuples that
meet, four groups of terms:

*Density times density.* The second Born of the density part `D`. The
direct term runs through the bubbles of the two spins,
`P^{rho, c d}_q (1, 2) = - i sum_k w_k G^{c d}_{k rho} (1, 2) G^{d c}_{k - q, rho} (2, 1)`,
with the spin-dependent on-site vertex in the place of `V (q)` and
matrix products over the site-orbitals at both ends, as `screen_bonds`
does it for the bonds:

```math
W^{sigma}_q (1, 2) = sum_{rho} D^{sigma rho} (t_1) * P^{rho}_q (1, 2) * D^{rho sigma} (t_2),
Sigma^{D}_{k sigma} (1, 2) = i sum_q w_q G_{k - q, sigma} (1, 2) * W^{sigma}_q (1, 2) - E_{k sigma} (1, 2),
E^{a b}_{k sigma} (1, 2) = sum_{c d} sum_{k_1 k_2} w_{k_1} w_{k_2} D^{sigma sigma}_{a c} (t_1) D^{sigma sigma}_{d b} (t_2) G^{a d}_{k_1 sigma} (1, 2) G^{c b}_{k_2 sigma} (1, 2) G^{d c}_{k_1 + k_2 - k, sigma} (2, 1),
```

the equations of `lattice.md`, section 5, with `V (q)` replaced by the
k-independent `D`: two polarization sets for the direct term, the
exchange `E` of the equal-spin couplings `U' - J` on three k points, in
place, as `exchange_bonds` does it today. An elementwise product would
lose the off-diagonal elements, which need the sums over the
intermediate orbitals.

*Spin flip times spin flip.* For the element `(m sigma, m sigma)` and
every other orbital `m'`, two contractions (the tuple at one end and one
of its images at the other) cancel the `1 / 2`:

```math
Sigma^{J}_{k sigma, m m} (1, 2) = J_{m m'} (t_1) J_{m m'} (t_2) sum_{k_1 k_2} w_{k_1} w_{k_2} G^{m m}_{k_1 bar{sigma}} (1, 2) G^{m' m'}_{k_2 sigma} (1, 2) G^{m' m'}_{k_1 + k_2 - k, bar{sigma}} (2, 1),
```

the line of the orbital `m` and the opposite spin, joined to the orbital
`m'` flipped twice. It factorizes into that line and a scalar bubble of
the orbital `m'` with one line of each spin:

```math
Sigma^{J}_{k sigma, m m} (1, 2) = i sum_q w_q G^{m m}_{k - q, bar{sigma}} (1, 2) Pi^{m'}_q (1, 2),
Pi^{m'}_q (1, 2) = - i sum_k w_k G^{m' m'}_{k sigma} (1, 2) G^{m' m'}_{k - q, bar{sigma}} (2, 1).
```

*Pair hopping times pair hopping.* The line from `t_2` to `t_1` is the
one of the orbital `m`, not of `m'`: the two kernels are not one.

```math
Sigma^{J'}_{k sigma, m m} (1, 2) = J'_{m m'} (t_1) J'_{m m'} (t_2) sum_{k_1 k_2} w_{k_1} w_{k_2} G^{m' m'}_{k_1 sigma} (1, 2) G^{m' m'}_{k_2 bar{sigma}} (1, 2) G^{m m}_{k_1 + k_2 - k, bar{sigma}} (2, 1),
Sigma^{J'}_{k sigma, m m} (1, 2) = i sum_q w_q G^{m' m'}_{k - q, sigma} (1, 2) Pi^{m' m}_q (1, 2),
Pi^{m' m}_q (1, 2) = - i sum_k w_k G^{m' m'}_{k bar{sigma}} (1, 2) G^{m m}_{k - q, bar{sigma}} (2, 1),
```

the line of the orbital `m'` and the spin `sigma`, and a bubble between
the two orbitals of the spin `bar{sigma}`. The factors and the signs of
the factorized forms are those of the sunset and are pinned by the
cluster equivalence (section 9).

*Mixed pairs.* A density tuple with a spin-flip or a pair-hopping tuple,
or a spin flip with a pair hopping, contract through the coherences
between the orbitals. With a Green's function diagonal in the orbitals
they give nothing. With coherences the element `(m sigma, m' sigma)`
receives the term `J (t_1) U_{m'} (t_2)` with the lines
`(m bar{sigma})` to `(m' bar{sigma})`, `(m' sigma)` and
`(m' bar{sigma})` from `t_2` to `t_1`, and the element
`(m sigma, m sigma)` the terms `U_m (t_1) J' (t_2)` and
`J (t_1) J' (t_2)` with two coherences. They stay in the form of the
sunset on three k points.

So `2b` in momentum space is the second Born of the whole vertex, as
`KanamoriSecondBorn` is on the cluster: Phi-derivable, and the cluster
equivalence needs every group.

## 5. GW

GW screens the density part alone and keeps the Hartree-Fock block of
the whole vertex, as `KanamoriGW` does. The stacked vertex of
`kpoint_gw.rs` (`stacked_vertex`: the bonds between every pair of spins,
the on-site `U` between opposite spins) becomes the k-independent

```math
cal{V} = [[ V^{parallel}, V^{opposite} ], [ V^{opposite}, V^{parallel} ]],
V^{parallel}_{a b} = (1 - delta_{a b}) (U' - J)_{a b},
V^{opposite}_{a b} = (1 - delta_{a b}) U'_{a b} + delta_{a b} U_a,
```

and the equations are those of `lattice.md`, section 6: the polarization
`cal{P}_q = diag (P_{q up}, P_{q down})`, already the `n x n` matrix
bubble with bonds,
`chi_q = cal{P}_q + cal{P}_q * cal{V} * chi_q`,
`W_q = cal{V} * chi_q * cal{V}`, and the self-energy from the diagonal
spin blocks `W^{sigma sigma}`. The kernel `kernels` takes any stacked
vertex; only its construction differs from today's. The number of the
bosonic sets is unchanged.

## 6. TPH

The particle-hole ladder takes the types and the rungs of section 3 in
the equations of `kpoint_ladder.md`, sections 6.2 to 6.4, with the cell
vector zero, and keeps the Hartree-Fock block of the whole vertex, as
`KanamoriTPH` does:

```math
Phi^{p h}_{tau tau'} (Q) = - i delta_{s s'} delta_{t t'} sum_k w_k G^{a a'}_{k s} G^{b' b}_{k - Q, t},
T_Q = Phi_Q - Phi_Q V T_Q,  W_Q = V T_Q V,
Sigma^{a a'}_{k sigma} (1, 2) = i sum_Q w_Q sum_{tau tau'} W_{tau tau'} (Q) (1, 2) G^{b b'}_{k - Q, t} (1, 2),
```

with `V` the diagonal rung `U_m`, `U'` or `U' - J` of the type. The
bubbles, the solve and the closing are generic over the types and
unchanged; the first phase needs a constructor of the types and rungs of
the Kanamori lists beside `Types::new`, which reads the key `v` with one
amplitude for the four spin pairs of a bond.

## 7. Conservation

Each of the three approximations is a Phi-derivable functional of one
two-body interaction evaluated on the k-diagonal Green's function: the
second Born of the whole vertex, GW and the ladder of its density part
(`kanamori.md`, sections 4, 6 and 8). The number of every spin is
conserved under every drive. The energy is conserved after a quench,
once the Hamiltonian is constant again; under a lasting drive it balances
with the work of the drive (`d <H> / d t = < partial_t H >`), which the
line `run.drift_e` does not isolate. The run lines `run.drift_n`,
`run.drift_e` and `run.drift_sz` apply as for the bonds (`lattice.md`,
section 5: the conservation after a quench).

## 8. The memory table

The peak of the self-consistent run by the estimator of V18
(`run::memory`), for a cell of `n_orb` orbitals whose density
interaction is represented by the bonds of the route of `J = 0`: the
same objects as the Kanamori lists, sections 3, 5 and 6. The unit test
`run::memory::tests::l3_on_site_inter_orbital_bonds_table` computes and
prints the table (`n_types` for the counts, `lattice_objects` for the
objects, the solver order 4, one thread); the peaks are in GB. The table
is the one recomputed on 2026-12-11 after V23b of the v5 plan (the
objects a step writes and reads alone are buffers per thread, and the
ones the self-energy of every k point reads in the step are kept as the
lines of their steps): against the table after V23 every peak fell by a
quarter to two fifths; the tables of V22 and of V23 are in
`docs/acceptance/v5-index.md`, sections 8.4 and 9.6.

*The grid `nt = 400`, `ntau = 400`*

| `n_orb` | `m_{p p} / m_{p h}` | k points | `2b` | `gw` | `tph` | (`tpp`) |
|---|---|---|---|---|---|---|
| 1 | 1 / 2 | 1 | 0.046 | 0.113 | 0.077 | 0.077 |
| 1 | 1 / 2 | 64 | 1.998 | 5.970 | 3.984 | 3.984 |
| 2 | 6 / 12 | 1 | 0.211 | 0.439 | 3.859 | 1.061 |
| 2 | 6 / 12 | 4 | 0.584 | 1.555 | 10.941 | 3.110 |
| 2 | 6 / 12 | 16 | 2.073 | 6.018 | 39.268 | 11.306 |
| 2 | 6 / 12 | 64 | 8.030 | 23.868 | 152.579 | 44.091 |
| 3 | 15 / 30 | 1 | 0.470 | 0.983 | 23.597 | 6.112 |
| 3 | 15 / 30 | 4 | 1.308 | 3.493 | 66.373 | 17.433 |
| 4 | 28 / 56 | 1 | 0.832 | 1.744 | 81.733 | 20.809 |

*The grid `nt = 100`, `ntau = 100`*

| `n_orb` | k points | `2b` | `gw` | `tph` | (`tpp`) |
|---|---|---|---|---|---|
| 2 | 1 | 0.018 | 0.033 | 0.254 | 0.073 |
| 2 | 4 | 0.042 | 0.104 | 0.712 | 0.205 |
| 2 | 16 | 0.138 | 0.390 | 2.541 | 0.734 |
| 2 | 64 | 0.521 | 1.536 | 9.861 | 2.848 |
| 3 | 1 | 0.035 | 0.068 | 1.532 | 0.400 |
| 3 | 4 | 0.088 | 0.229 | 4.297 | 1.131 |
| 3 | 16 | 0.304 | 0.873 | 15.354 | 4.056 |
| 3 | 64 | 1.167 | 3.449 | 59.582 | 15.753 |
| 4 | 1 | 0.058 | 0.117 | 5.297 | 1.352 |
| 4 | 4 | 0.154 | 0.403 | 14.838 | 3.808 |
| 4 | 16 | 0.537 | 1.548 | 53.001 | 13.634 |
| 4 | 64 | 2.071 | 6.129 | 205.653 | 52.936 |

*Remarks* :

* `gw` holds three stacked sets of `2 n_{orb} x 2 n_{orb}`,
  `12 n_{orb}^2` scalar contours per k point, its polarization and its
  screened interaction being buffers per thread and lines of the steps
  since V23b; `tph` three bosons of the pair basis (the kernel, its
  partner and the solution), `3 m_{p h}^2` per k point; `tpp` the same
  with `m_{p p}`, a quarter of `tph`. The row `n_orb = 1`, 64 k points,
  GW, is the `5.97 GB` of the README.
* The column `2b` is the density part alone: no contour of its own per k
  point since V23b (its polarization and the screened blocks of the bonds
  are buffers per thread and lines of the steps; the sets of the driver
  remain). The kernels of the spin flip and of the pair hopping add
  their bubbles, at most `2 n_{orb}^2` per k point (the
  `n` scalar bubbles of the spin flip and the
  `n_{orb} (n_{orb} - 1)` of the pair hopping, for each spin), and the
  mixed pairs add time alone. V24 estimates `2b` again from the objects
  it allocates.
* The table counts memory alone. The time is not estimated: the
  kernels on three k points (the exchange `E`, the mixed pairs) make
  two momentum sums per external point, and the ladders solve a VIE2
  per momentum with blocks `m x m`; V24 measures both (design principle
  7).
* The machine has 32 GB shared with other processes, about 11 GB free at
  night; a run above 7 GB needs the owner's go-ahead.

## 9. The acceptance route

1. *`J = J' = 0`: the route of the key `v`.* With `v = U' / 2` between
   every two orbitals of the cell and the on-site `U`, `G` and `Sigma`
   of `2b`, `gw` and `tph` equal those of today's runs with the bonds,
   element by element: the density part is the same interaction and the
   other groups vanish with `J` and `J'`. The tolerance is that of the
   cases B of `tests/lattice_bonds.rs` (`1e-10`), or none when the
   density part keeps today's code path.
2. *The real-space cluster.* One k point and one site of `n_orb`
   orbitals is the Kanamori cluster of one site: the transform
   `fourier_to_cluster_orbitals` of `tests/util/lattice.rs` (the index
   `(o) * 2 + spin` is the `2 m + sigma` of the cluster) compares `G`
   and `Sigma` of `hf`, `2b`, `gw` and `tph` with `KanamoriHartreeFock`,
   `KanamoriSecondBorn`, `KanamoriGW` and `KanamoriTPH` at `1e-10`, the
   method of the cases B; a ring of `N = 2, 3, 4` cells with one site
   each is the Kanamori chain of `N` sites (the geometry of M2 of
   `tests/multi_orbital.rs`, today under FLEX and TOA alone). A hopping
   between the orbitals of the site is part of the cases: it brings the
   coherences of the mixed pairs. The files are not compared:
   `density.txt` of a lattice is per cell, of a cluster per
   site-orbital.
3. *The exact diagonalization, for `2b` alone.* `ed::KanamoriModel` on
   the atom (one k point) and on the dimer (two): the weak-coupling
   coefficients of case K3 of `tests/kanamori.rs` coupling by coupling,
   with `J' = J` (the default), with `J' = 0` and with `J = 0` (case
   K3b), which needs the four groups of section 4. GW and TPH are not
   exact to the second order of the whole vertex: with `J'` alone their
   density vertex and their Hartree-Fock correction vanish while the
   exact state has the term of the order `J'^2`; their reference is the
   cluster version of item 2.
4. *Conservation and threads.* After a quench (a step at `t = 0`, the
   method of case C2) `N`, `E` and `S^z` stay under `2b`, `gw` and
   `tph`; under a lasting drive `N_up`, `N_down` and `S^z` alone. One
   and two threads give the same files (the method of S19-4).

## 10. The scope recommendation and what V24 adds

*The scope.* The memory is the limit of `tph` alone; `2b` and `gw` are
limited by the machine. The peaks below the line of 7 GB, by the table
of section 8:

| approximation | two orbitals | three orbitals | four orbitals |
|---|---|---|---|
| `2b` | 16 k points at `400 / 400` (`2.1 GB`), 64 at `100 / 100` (`0.5 GB`) | 16 at `400 / 400` (`4.7 GB`), 64 at `100 / 100` (`1.2 GB`) | 4 at `400 / 400` (`2.3 GB`), 64 at `100 / 100` (`2.1 GB`) |
| `gw` | 16 at `400 / 400` (`6.0 GB`), 64 at `100 / 100` (`1.5 GB`) | 4 at `400 / 400` (`3.5 GB`), 64 at `100 / 100` (`3.4 GB`) | 4 at `400 / 400` (`6.2 GB`), 64 at `100 / 100` (`6.1 GB`) |
| `tph` | 1 at `400 / 400` (`3.9 GB`), 16 at `100 / 100` (`2.5 GB`) | 4 at `100 / 100` (`4.3 GB`) | 1 at `100 / 100` (`5.3 GB`) |

and the next count of k points of each cell crosses the line (two
orbitals, GW, 64 k points at `400 / 400`: `23.9 GB`). The peaks of `2b`
are those of its density part, half more at most (section 8). The table
is the one after V23b of the v5 plan: the line lies further out than
when the scope below was agreed, and the scope the owner approved is
not changed by it.

The recommendation: the first phase runs the two-orbital cell on every
approximation, the three-orbital and the four-orbital cells under `2b`
and `gw` at `100 / 100`, and `tph` on the two-orbital cell alone beyond
the atom. The time decides the k grids of `2b` in practice (the kernels
on three k points).

*What V24 adds* (the plan: `[lattice]` takes the Kanamori lists for
`2b`, `gw` and `tph`; the types `KPointKanamori*` and the dispatch
table):

* the vertex record of the Kanamori lists of the lattice, k-independent
  and per step, built like `BareVertex` for one site: `U`, `U'`, `J`,
  and `J'` with its keys `jp` and `jp_pair` since V21 (the default
  `J' = J` as on the cluster), every pair average or listed value;
* the Hartree-Fock block of the whole vertex, shared by the three
  approximations: from the cell density matrices
  `rho_{sigma} = sum_k w_k rho_{k sigma}` (`Core::densities`), the same
  block at every k point, as `BareVertex::hartree_fock` builds it on
  the cluster: the Hartree term of `D`, the equal-spin Fock terms
  `- D^{sigma sigma}_{m m'} rho_{(m' sigma)(m sigma)}` (a convolution
  with a k-independent vertex, which is the local density matrix), and
  the elements `J' rho_{(m' bar{sigma})(m bar{sigma})} + J rho_{(m bar{sigma})(m' bar{sigma})}`
  of `kanamori.md`, section 3; the elements between opposite spins are
  zero (section 1);
* `2b`: the direct term and the exchange `E` of the density part, the
  kernels `J^2` and `J'^2` of section 4 with their bubbles, and the
  mixed pairs on three k points;
* `gw`: the stacked vertex of section 5;
* `tph`: the types and rungs of section 3;
* the energies: `E_HF` with the Kanamori Fock terms and the Galitskii
  terms of each two-time self-energy (`kanamori.md`, section 4);
* the rows of the estimator for the three approximations: those of the
  table for `gw` and `tph`, the objects actually allocated for `2b`.

*Open points for the owner*:

1. `hf` with the Kanamori lists: the plan lists `2b`, `gw` and `tph`;
   the Hartree-Fock block exists inside the three anyway, and the
   cluster equivalence of the block alone is the cheapest first test of
   V24. Whether `hf` becomes a fourth key is not decided.
2. `tpp` stays outside the first phase by the decision of the owner; the
   table gives it a quarter of the memory of `tph` (`m_{p p} = m_{p h} / 2`).
3. The keys are those of `[kanamori]`: `up`, `j`, `jp` per site-orbital
   and their listed pairs. The plan names `up` and `j` alone; without
   `jp` the acceptance cannot set `J'` apart from `J` (cases K3b and
   C2, the route of `J = J' = 0`).

*Status*: written on 2026-12-11 for V22; revised after the Oracle round
of the stage (seven findings, all adopted: the review log R23 to R29 in
section 8 of the plan, the record in `docs/acceptance/v5-index.md`,
section 8) and after V23 of the v5 plan (the memory table and the scope
table recomputed, sections 8 and 10) and after V23b of the v5 plan (the
same two tables, on the objects of the cuts). The scope of V24 is the
decision
of the owner.
