//
// Project : QuYuan (曲院)
// File    : docs/theory/kpoint-kanamori.md
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the feasibility stage of the Kanamori vertex in momentum space
//

# The Kanamori vertex in momentum space: the feasibility stage (V22)

*Stage*: V22 of `.omo/plans/feynman-v5-robustness-and-fills.md`, a
documentation stage: no physics code was written. *Scope decided by the
owner*: the first phase of V24 covers `2b`, `gw` and `tph`, and since the
decision of 2026-12-11 `hf` and `tpp` (section 11). *V24 (2026-12-14)*
delivered the five approximations; section 12 records the implementation
as built, its deviations from the plan of section 10 and the measurements.
This document amends `kpoint_ladder.md` (section 6) and `lattice.md`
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
  of the same rung. Under the Kanamori lists the rung of this ladder is
  the matrix of section 11; the diagonal one is its limit `J = J' = 0`.

The counts are those the constructor gives for the bonds of the route of
`J = 0` (`sigma::n_types`, pinned by `run::memory::tests::l3_on_site_inter_orbital_bonds_table`):

```math
m_{p h} = 2 n_{orb} + 8 C(n_{orb}, 2) = 2 n_{orb} (2 n_{orb} - 1),
m_{p p} = n_{orb} + 4 C(n_{orb}, 2) = n_{orb} (2 n_{orb} - 1),
```

`m_{p h} = 12` and `m_{p p} = 6` for two orbitals, `30` and `15` for
three, `56` and `28` for four. These are the counts of the cluster basis
and of the general constructor of the momentum-space ladders; since V30
a run without a Zeeman field solves the particle-hole ladder on the
types of one spin alone, `m_{p p}` types, and rebuilds its two-particle
blocks on the `m_{p h}` labels (section 13).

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
`J (t_1) J' (t_2)` with two coherences. Until V31 they stayed in the form
of the sunset on three k points; since V31 every pair, these included,
goes through the closed objects of section 14.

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
`docs/acceptance/v5-index.md`, sections 8.4 and 9.6. Since V30 the `tph`
of a run without a Zeeman field solves `m_{p p}` types, the count of
`tpp`, and the two columns are equal; the table before V30 is that of
`docs/acceptance/v5-index.md`, section 14 (the rows of the lists).

*The grid `nt = 400`, `ntau = 400`*

| `n_orb` | `m_{p p} / m_{p h}` | k points | `2b` | `gw` | `tph`, `tpp` |
|---|---|---|---|---|---|
| 1 | 1 / 2 | 1 | 0.046 | 0.113 | 0.077 |
| 1 | 1 / 2 | 64 | 1.998 | 5.970 | 3.984 |
| 2 | 6 / 12 | 1 | 0.211 | 0.439 | 1.061 |
| 2 | 6 / 12 | 4 | 0.584 | 1.555 | 3.110 |
| 2 | 6 / 12 | 16 | 2.073 | 6.018 | 11.306 |
| 2 | 6 / 12 | 64 | 8.030 | 23.868 | 44.091 |
| 3 | 15 / 30 | 1 | 0.470 | 0.983 | 6.112 |
| 3 | 15 / 30 | 4 | 1.308 | 3.493 | 17.433 |
| 4 | 28 / 56 | 1 | 0.832 | 1.744 | 20.809 |

*The grid `nt = 100`, `ntau = 100`*

| `n_orb` | k points | `2b` | `gw` | `tph`, `tpp` |
|---|---|---|---|---|
| 2 | 1 | 0.018 | 0.033 | 0.073 |
| 2 | 4 | 0.042 | 0.104 | 0.205 |
| 2 | 16 | 0.138 | 0.390 | 0.734 |
| 2 | 64 | 0.521 | 1.536 | 2.848 |
| 3 | 1 | 0.035 | 0.068 | 0.400 |
| 3 | 4 | 0.088 | 0.229 | 1.131 |
| 3 | 16 | 0.304 | 0.873 | 4.056 |
| 3 | 64 | 1.167 | 3.449 | 15.753 |
| 4 | 1 | 0.058 | 0.117 | 1.352 |
| 4 | 4 | 0.154 | 0.403 | 3.808 |
| 4 | 16 | 0.537 | 1.548 | 13.634 |
| 4 | 64 | 2.071 | 6.129 | 52.936 |

*Remarks* :

* `gw` holds three stacked sets of `2 n_{orb} x 2 n_{orb}`,
  `12 n_{orb}^2` scalar contours per k point, its polarization and its
  screened interaction being buffers per thread and lines of the steps
   since V23b; `tph` and `tpp` three bosons of the pair basis (the
   kernel, its partner and the solution), `3 m_{p p}^2` per k point since
   V30 (`tph` unfolded: `3 m_{p h}^2`); with a two-particle table `tph`
   keeps two sets more, of `m_{p h}^2` contours per k point, on the
   unfolded types. The row `n_orb = 1`, 64 k points,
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
the atom. The time decided the k grids of `2b` in practice while its
kernels sat on three k points (until V31; the closed objects of section
14 since).

*What V24 adds* (the plan: `[lattice]` takes the Kanamori lists for
`2b`, `gw` and `tph`, and since the decision of the owner of 2026-12-11
for `hf` and `tpp`; the types `KPointKanamori*` and the dispatch table):

* the vertex record of the Kanamori lists of the lattice, k-independent
  and per step, built like `BareVertex` for one site: `U`, `U'`, `J`,
  and `J'` with its keys `jp` and `jp_pair` since V21 (the default
  `J' = J` as on the cluster), every pair average or listed value;
* the Hartree-Fock block of the whole vertex, shared by the
  approximations: the contraction `BareVertex::hartree_fock` of the
  vertex with the cell density matrix in the cell-periodic gauge,
  `rho_{sigma} = sum_k w_k rho_{k sigma}`, the same block at every k
  point before the phases of the gauge: the Hartree term of `D`, the
  equal-spin Fock terms `- D^{sigma sigma}_{m m'} rho_{(m sigma)(m' sigma)}`,
  the density and the self-energy in the same orientation (the
  transposed density stood here before R34 of the plan), and the
  elements `J' rho_{(m' bar{sigma})(m bar{sigma})} + J rho_{(m bar{sigma})(m' bar{sigma})}`
  of `kanamori.md`, section 3; the elements between opposite spins are
  zero (section 1);
* `2b`: the direct term and the exchange `E` of the density part, the
  kernels `J^2` and `J'^2` of section 4 with their bubbles, and the
  mixed pairs on three k points;
* `gw`: the stacked vertex of section 5;
* `tph`: the types and rungs of section 3;
* `tpp`: the types and the rung matrix of section 11;
* `hf`: the Hartree-Fock block alone, an approximation name of the
  lattice;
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

Decided by the owner on 2026-12-11: `hf` is an approximation name,
`tpp` is in the first phase (section 11), the keys are `up`, `j` and
`jp` with their listed pairs.

*Status*: written on 2026-12-11 for V22; revised after the Oracle round
of the stage (seven findings, all adopted: the review log R23 to R29 in
section 8 of the plan, the record in `docs/acceptance/v5-index.md`,
section 8) and after V23 of the v5 plan (the memory table and the scope
table recomputed, sections 8 and 10) and after V23b of the v5 plan (the
same two tables, on the objects of the cuts). The scope of V24 is the
decision of the owner; V24 was executed on 2026-12-14 (section 12).

## 11. TPP: the ladder with the whole vertex as its rung (V24)

Written on 2026-12-13 before the implementation, by the entry of V24 in
the plan: the equations of the particle-particle channel on the pair
basis, their relation to `KanamoriTPP` of the cluster, and the memory.
It corrects section 3, whose particle-particle bullet gives the types
and the rung of the route of `J = 0` alone.

*The rung is not diagonal.* On the cluster `KanamoriTPP` takes the whole
antisymmetrized vertex as its rung (`kanamori.md`, section 6;
`src/sigma/pairs.rs`, `rung_pp`: `v_{[a b], [c d]} = \bar v_{a b, c d}`
over the tuples with `a <= b` and `c <= d`), while `KanamoriGW` and
`KanamoriTPH` take the density part alone (`density_vertex`, `rung_ph`).
The spin flip joins two pair states and the pair hopping two others,

```math
( m up, m' down ) <-> ( m down, m' up )   by   - J_{m m'},
( m up, m down ) <-> ( m' up, m' down )   by   + J'_{m m'},
```

so in the particle-particle channel they are elements of the rung
between two types, not terms outside the ladder. The momentum-space
`tpp` keeps the rule of the cluster: the ladder is the one of
`kpoint_ladder.md`, section 6.3, with a rung that is a matrix over the
types. In `gw` and `tph` the two terms stay out of the ladder and act
through the Hartree-Fock block alone, as on the cluster (sections 5, 6
and 10).

*The types.* Per site, the unordered pairs of its spin-orbitals with the
cell vector zero: `(m, m; up, down)` for every orbital `m` of the site,
and `(m, m'; s, t)` for `m < m'` and the four pairs of spins. They are
the types the route of `J = 0` builds from the bonds `v = U' / 2`
between every two orbitals of the cell, in another order. A cell of
`n_{orb}` orbitals and one site has

```math
m_{p p} = C (2 n_{orb}, 2) = n_{orb} (2 n_{orb} - 1)
```

types, `6`, `15` and `28` for two, three and four orbitals, and a cell
of several sites the sum over its sites.

*The rung.* One `m_{p p} x m_{p p}` block per step record, the steps
`0..=nt` then the initial values, symmetric, with the couplings of the
record, the averages of the two orbitals or the values of a listed pair
(section 1):

```math
V_{[m m], [m m]} = U_m,
V_{(m m' s t), (m m' s t)} = U'_{m m'} - J_{m m'} delta_{s t},
V_{(m m' up down), (m m' down up)} = - J_{m m'},
V_{(m m up down), (m' m' up down)} = J'_{m m'},
```

every other element zero. For two orbitals, in the order
`[01] [02] [03] [12] [13] [23]` of the spin-orbitals `2 m + sigma`:

```math
V = [[    U_0,       0,    0,    0,       0,   J' ],
     [      0,  U' - J,    0,    0,       0,    0 ],
     [      0,       0,   U',  - J,       0,    0 ],
     [      0,       0,  - J,   U',       0,    0 ],
     [      0,       0,    0,    0,  U' - J,    0 ],
     [     J',       0,    0,    0,       0,  U_1 ]],
```

whose eigenvalues for equal `U_m` are the two-electron levels of
`kanamori.md`, section 1: `U' - J` three times, `U' + J`, `U + J'` and
`U - J'`. That is the check of the constructor. With `J = J' = 0` the
block is the diagonal rung of the route of `v`, and the ladder is the
`tpp` of today with the bonds `v = U' / 2`, type by type.

*The equations.* Those of `kpoint_ladder.md`, sections 6.2 to 6.4, with
the relative vectors zero: the antisymmetric bubble, the direct and the
exchange product, `T_Q = Phi_Q - Phi_Q V T_Q` (the sign `+ 1` of the
kernel, the alternating series as on the cluster, `PP_SIGN`),
`W_Q = V T_Q V`, and

```math
Sigma^{a a'}_{k sigma} (1, 2) = i sum_{tau, tau'} s_p s_q sum_Q w_Q W_{tau tau'} (Q) (1, 2) G^{b' b}_{Q - k, t} (2, 1),
```

the external line the first member of its pair (`s_p = + 1`) or the
second (`s_p = - 1`), `b` and `b'` the partners of `p` and `q`, of one
spin `t`. The result does not depend on the order of the types. The rung
enters at the second argument of every block of the kernel and at both
arguments of the screening: `kernels` and `screen_with` of `ladder.rs`
multiply every block by the rung as by a matrix, and the rung of today
is a diagonal matrix of the same shape (`Types::rungs`), so the bubbles,
the solve, the screening and the closing are unchanged. The Hartree-Fock
block is that of the whole vertex (section 10, the contraction of the
vertex with the density, R34), shared with the other approximations.

*Conservation.* The ladder of the whole vertex in the particle-particle
channel is a Phi-derivable functional (`kanamori.md`, sections 4 and 6).
`N_up`, `N_down` and `S^z` are conserved under every drive: the spin flip
moves a spin from one orbital to the other and takes one back, the pair
hopping creates or annihilates a pair of opposite spins, and neither
changes a spin population. The energy is conserved after a quench; the
lines `run.drift_n`, `run.drift_e` and `run.drift_sz` apply as in
section 7.

*Memory and time.* The types are those of the column `tpp` of section 8:
three bosons of the pair basis, `3 m_{p p}^2` scalar contours per k
point: for the objects the table stands. The estimator of V18 does not
give them today: it takes its branch of the pair basis when the lattice
has a bond `v` alone (`run::memory`, `lattice_objects`), so a lattice
with the Kanamori lists and no bond would be counted with the on-site
branch, `24` scalar contours per k point against `108` for two orbitals.
V24 makes the estimator and the constructors share one rule, that a
lattice with a Kanamori coupling has the types of sections 3 and 11
(R34). The rung is `m_{p p}^2` per step record; its products with every
block are computed today for the diagonal rung, so the time of `tpp`
does not change with the Kanamori lists. A run that asks
`two_particle` keeps a fourth bosonic set besides, the screened ladder
of every `Q` that `SelfEnergy::auxiliaries` builds, which the estimator
does not count for any approximation today: measured on 2026-12-13 on
the lattice `gw` of `4 x 4` k points under the release preset with one
thread, `102.8 MB` of peak without the observable and `127.5 MB` with
it, against the same estimate of `101.0 MB`.

*The acceptance of `tpp`, added to section 9.*

1. One k point and one site of two orbitals with `J'` apart from `J`:
   `G` and `Sigma` equal `KanamoriTPP` of the cluster to `1e-10` (item
   2 of section 9).
2. A ring of `N = 2, 3, 4` cells of two orbitals with a hopping between
   the orbitals: equal to the Kanamori chain of `N` sites to `1e-10`
   (`fourier_to_cluster_orbitals`, the geometry of M2). The Hartree-Fock
   block is pinned apart on a cell density matrix of complex elements:
   equal to `BareVertex::hartree_fock` of the same density to `1e-13`.
3. The eigenvalues of the rung block of the initial step are the
   two-electron levels to `1e-13`.
4. `J = J' = 0`: equal to the route of `v` to `1e-10` (item 1 of
   section 9).
5. After a quench of `J'` and under a lasting drive of `J`: `N`, `E` and
   `S^z` as in item 4 of section 9; one and two threads give the same
   files.

*Not in V24.* The Kanamori lists together with bonds `v` on one lattice:
the configuration refuses the combination, recorded for the owner.
`double_occupancy_total` with the Kanamori lists: the configuration
refuses it, as on `[kanamori]`; the interaction energy is split by
channel for a density-density vertex alone, and with the lists a run
would end with the exit code 0 and no file, the tagged rung keeping
the `J'` between two on-site pair types (R34). `tph-full` in momentum
space is not in the plan.

*Status*: written on 2026-12-13 for V24; reviewed in one Oracle round on
blocking problems (three findings, all adopted after a check against
the code: the orientation of the Fock density of section 10, the branch
of the estimator for the pair basis, the refusal of
`double_occupancy_total` with the lists; R34 of the plan).

## 12. The implementation of V24 (2026-12-14)

*What was built.* The approximations `hf`, `2b`, `gw`, `tph` and `tpp` of
`[lattice]` under the Kanamori lists `up`, `j`, `jp` and their listed
pairs (the contract: `docs/acceptance/v5-contracts.md`, section 6; the
record with the measured values: `docs/acceptance/v5-index.md`, section
14):

* the vertex of the cell: `Lattice::cell` builds the interaction of one
  cell as a `Cluster`, and `BareVertex::new` on it is the vertex of the
  lattice at every k point in the cell-periodic gauge (section 1); the
  wiring of the three Kanamori terms stays in `build()` of
  `src/model/kanamori.rs`. `Lattice::has_kanamori` is the criterion of the
  configuration too: at least two orbitals per site, and a non-zero `U'`,
  `J` or `J'` at some time (the value after a drive counts) or a listed
  pair. Lists at zero are inert: the lattice stays density-density;
* the Hartree-Fock block of the whole vertex
  (`Core::kanamori_hartree_fock` of `src/sigma/kpoint_hf.rs`): the
  contraction `BareVertex::hartree_fock` with the cell density matrix of
  the step in the cell-periodic gauge, the block carried back to the gauge
  of the solver by the phases; the five approximations share it through
  `instantaneous`;
* `gw`: the stacked vertex is the density part of the cell vertex,
  `density_vertex`, on the spin structure `(sigma, m)` of the blocks, the
  same at every k point (section 5);
* `tph` and `tpp`: the types of the pair basis are those of the on-site
  pairs, the bonds and the pairs of two site-orbitals of one site
  (`types_of` of `src/sigma/kpoint_pairs.rs`, the rule shared by the
  constructors and by the count of the estimator); in the particle-hole
  channel a pair enters with both orientations, twelve types for two
  orbitals, in the particle-particle channel with one, six. The rung of
  `tph` is the density part on the diagonal (section 3), the rung of
  `tpp` the whole vertex between the pairs of the types, `rung_pp` on the
  order of the types (section 11);
* `2b`: the kernel `sunset_k_step` (`src/kernels/sunset.rs`), the tuple
  contraction of `sunset_step` with its three lines read from the blocks
  of `k_1`, `k_2` and `k_1 + k_2 - k` and the weight `w_{k_1} w_{k_2}`
  (section 4), in `src/sigma/kpoint_kanamori.rs`: no bosonic set, a cost
  in `n_k^3`. The pairs of tuples of one spin are built once
  (`sunset_pairs`): the kernel visits those alone. A line whose two
  indices are of different spins reads nothing: the Green's function is
  diagonal in the spin (`N` up and `N` down conserved apart), so the
  elements that `sunset_step` reads off the diagonal of the spin are
  zero. Since V31 the double sum is taken in two stages through closed
  objects (section 14, `src/kernels/sunset_k.rs`), `sunset_k_step`
  staying as the reference of the tests;
* the configuration refuses, under the lists, `toa` and `flex`, a bond
  `v`, the phonon tables and `double_occupancy_total`, and a cell of more
  than `MAX_SPIN_ORBITALS` spin-orbitals; the constructors of the
  momentum-space `toa` and `flex` assert the same for the library API.

*The acceptance* (`tests/lattice_kanamori.rs`): each approximation equals
its Kanamori cluster approximation component by component on the rings of
one to three cells, `J` and `J'` quenched apart (K1 to K4: every
difference below `4e-15`); at `J = J' = 0` the lists are the bond
`v = U' / 2` (K5: `4e-16`, the Hartree-Fock blocks of the two codes
included); the second Born and the exact diagonalization of the atom
agree on the second-order coefficients of `N` and of the interaction
energy to `4` percent at the coupling scale `0.025`, under `J' = J`,
`J' = 0` and `J = 0` (K6); the rung of `tpp` is the two-electron vertex
and that of `tph` its density part (K7, a unit test); a quench of the
four couplings conserves `N`, `S^z` and the total energy to `2.5e-5`,
`1.5e-15` and `3.7e-5` at the order 4 (K8); one and four threads are
bit-identical (K9); the binary runs the five approximations with a drive
of `J` and refuses `toa` and the total double occupancy (K10). On cells of
three and four orbitals `hf`, `2b` and `gw` equal their cluster
approximations on the rings of one to three cells, and `tpp` with `tph`
on the atom, `J` and `J'` quenched apart (K11: `G` below `3e-15` and
`Sigma` below `7e-15` over the twenty-two comparisons). On a cell of two
sites at the basis positions `0` and `1 / 2`, two orbitals per site and
the lists on both sites, the five approximations equal their cluster
approximations on one to three cells (K12 since V27: `G` below `4.8e-15`
and `Sigma` below `3.0e-15`).

*The deviations from the plan of section 10.*

1. `2b` is the tuple contraction on three k points, not the factorized
   density part of section 8 with the other groups added: every term of
   the vertex is contracted by its tuples in one kernel, at the price of
   the cost in `n_k^3` (the measurements below, taken at V24). The
   memory is that of `hf` (no bosonic set), below the row of `2b` in the
   table of section 8, which counts the density part. Since V31 (section
   14) every pair leaves the three k points through a closed object, at
   the cost in `n_k^2`; the times of `2b` below are those of V24, those
   of section 14.6 since.
2. The vertex is not a record `KPointKanamori*` of its own: it is the
   `BareVertex` of the cell, and the approximations are the existing
   types with an optional vertex (`KPointHartreeFock`, `KPointGW`,
   `PairLadder`) or a piece of `KPointSecondBorn` (`KanamoriBorn`).
3. The energies need no row of their own: the potential energy of the run
   is the Galitskii form of the whole self-energy, the Hartree-Fock block
   of the whole vertex included.
4. A cell of several sites with distinct basis positions was validated by
   no case when the stage closed: the rings of the acceptance have one
   site per cell, so the phases of the gauge were exercised by the
   hoppings alone and the Hartree-Fock block was compared in the
   coincident gauge alone. The case K12 of V27 closes the point (the
   acceptance above).

*Measured* (the release build, one thread, a cell with two orbitals,
`U = 1`, `U' = 0.6`, `J = 0.3`, `mu = 1`; the estimate of the dry run in
brackets):

| approximation | k points, `nt / ntau` | time | peak memory |
|---|---|---|---|
| `hf` | `4 x 4`, `100 / 100` | 14 s | `0.128 GB` (`0.131 GB`) |
| `2b` | `2 x 2`, `100 / 100` | 41 s | `0.035 GB` (`0.036 GB`) |
| `2b` | `4 x 4`, `20 / 32` | 2 min 32 s | `13.7 MB` |
| `2b` | `4 x 4`, `100 / 100` | 40 min 52 s | `0.129 GB` (`0.131 GB`) |
| `gw` | `4 x 4`, `100 / 100` | 1 min 01 s | `0.372 GB` (`0.390 GB`) |
| `tpp` | `4 x 4`, `100 / 100` | 2 min 33 s | `0.685 GB` (`0.734 GB`) |
| `tph` | `4 x 4`, `100 / 100` | 17 min 58 s | `2.37 GB` (`2.54 GB`) |

The table of section 8 holds for `tph` (two orbitals, sixteen k points,
`100 / 100`: `2.5 GB` estimated there, `2.54 GB` here) and for `tpp`
(about a quarter of it). The time of `tph` is that of a ladder on a
`12 x 12` pair basis; folding the two orientations of a pair into one
type, where the symmetry of the Green's function allows it, was not done
at V24: since V30 a run without a Zeeman field takes the folded ladder of
section 13, at the cost of `tpp`.
At V24 the time of `2b` grew with the cube of the number of k points
and with the square of `nt`, and decided the k grids in practice, as
section 10 says; since V31 it grows with the square of the number of k
points (section 14.6): `1 min 16 s` on `4 x 4` with two orbitals against
`40 min 52 s`.

*Cells of three and four orbitals* (the same couplings and `mu = 1`; the
on-site energies `0`, `0.1`, `0.2`, ...; the hoppings between two orbitals
of a cell `-0.3`, `-0.4`, `-0.5`, ...; `2b` on `2 x 2` k points and `gw`
on `4 x 4`, the ladders on one cell, the scope of section 10; `100 / 100`):

| approximation | orbitals | k points | time | peak memory |
|---|---|---|---|---|
| `2b` | 3 | `2 x 2` | 5 min 12 s | `0.074 GB` (`0.076 GB`) |
| `gw` | 3 | `4 x 4` | 3 min 23 s | `0.831 GB` (`0.873 GB`) |
| `tpp` | 3 | `1` | 1 min 56 s | `0.383 GB` (`0.400 GB`) |
| `tph` | 3 | `1` | 11 min 47 s | `1.47 GB` (`1.53 GB`) |
| `2b` | 4 | `2 x 2` | 17 min 48 s | `0.128 GB` (`0.131 GB`) |
| `gw` | 4 | `4 x 4` | 5 min 41 s | `1.47 GB` (`1.55 GB`) |
| `tpp` | 4 | `1` | 10 min 06 s | `1.29 GB` (`1.35 GB`) |
| `tph` | 4 | `1` | 1 h 18 min | `5.07 GB` (`5.30 GB`) |

The estimates of the runs are those of the table of section 8 for `gw`,
`tpp` and `tph`, digit for digit (`0.873`, `1.548`, `0.400`, `1.352`,
`1.532` and `5.297 GB`): the table is measured for the first time. For
`2b` the runs report the memory of `hf` (no bosonic set), where the table
counts the density part. The four-orbital atom is the limit of `tph`
under the line of `7 GB` (`5.07 GB` measured before V30, a quarter of it
since V30); `tpp` was a quarter of it.
The time of `tph` on the four-orbital atom is an upper bound: its last
twenty-eight steps ran under the load of the test gates. The estimate lies
`1.7` to `7.1` percent above every measured peak of the stage.

*Status*: V24 closed on 2026-12-14 (`docs/acceptance/v5-index.md`,
section 14); what stays open is listed there.

## 13. The two orientations of a pair in the particle-hole channel (V30)

*Why.* In the particle-hole channel a pair enters the basis with both
orientations (section 3): `m_{p h} = 2 n_{orb} (2 n_{orb} - 1)` types,
twice the count of the particle-particle channel, and the ladder costs
`m^2` in memory and in time per step (sections 8 and 12: `tph` takes
about four times the memory and seven times the time of `tpp` on the
same grid). The cluster basis has the same pairs (`PairBasis::bonded`),
so the reference of section 9 keeps them. This section folds the two
orientations in the momentum-space ladder alone, where the Green's
function is symmetric in the two spins.

*The blocks of the ladder.* Write a type `tau = (a, b, r; s, t)` with
the spin `s` of its first member and the spin `t` of its second one. The
bubble couples two types when their spins agree pair by pair
(`kpoint_ladder.md`, section 6.2: `delta_{s s'} delta_{t t'}`), and the
rung is on the diagonal (section 3). So `Phi_Q`, `T_Q` and `W_Q` are
block diagonal in the spin pair `(s, t)` of the types, four blocks:
`(0, 0)`, `(0, 1)`, `(1, 0)` and `(1, 1)`. The on-site pairs belong to
`(0, 1)` and `(1, 0)`; every bond kind gives two types to each block,
the pair `(a, b, r)` and its reverse `(b, a, -r)` under one spin pair.
Nothing couples the block `(1, 0)` to the block `(0, 1)`.

*The symmetry.* Let `theta tau = (a, b, r; 1 - s, 1 - t)` be the type
with both spins flipped and the orientation kept. In a run without a
Zeeman field the two spin blocks of every Green's function are equal,
`G_{k up} = G_{k down}`, at every time: the one-particle Hamiltonian and
the interaction (`U`, `U'`, the spin flip `- J`, the pair hopping `J'`,
the bonds) are invariant under the flip of every spin, and the
self-consistent solution that starts from the symmetric initial state
keeps the symmetry under every drive of the couplings. The two lines of
the pair `(tau, tau')` of the bubble are then the same functions as
those of `(theta tau, theta tau')`, the phases are carried by `d` and
`d'` alone, and the rung of the density part depends on the spins
through `delta_{s t}` alone:

```math
Phi_{theta tau, theta tau'} (Q) = Phi_{tau tau'} (Q),   V_{theta tau} = V_{tau},
```

hence, the ladder equation being linear and its kernel the same in the
two blocks,

```math
T_{theta tau, theta tau'} (Q) = T_{tau tau'} (Q),   W_{theta tau, theta tau'} (Q) = W_{tau tau'} (Q).
```

The block `(1, 1)` is the block `(0, 0)`, and the block `(1, 0)` the
block `(0, 1)`, type by type.

*The folded equations.* Keep the types whose first member has the spin
up, `s = 0`: the on-site pairs `(a, a, 0; up, down)` and, per bond kind
and per spin `t` of the second member, the two orientations
`(a, b, r; up, t)` and `(b, a, -r; up, t)`. The count is the one of the
particle-particle channel,

```math
m_F = n_{orb} + 4 n_{bonds},
```

with `n_{bonds}` the number of bond kinds, the pairs of two site-orbitals
of one site included; on a cell of one site `m_F = n_{orb} (2 n_{orb} - 1)`,
`six` for two orbitals against `12` unfolded. The types whose first
member has the spin down are the flips `theta F`. The ladder is solved on
`F` alone, on blocks `m_F x m_F`:

```math
T^F_Q = Phi^F_Q - Phi^F_Q V^F T^F_Q,   W^F_Q = V^F T^F_Q V^F.
```

*The self-energy.* The external line of spin up is the first member of
the types of `F` alone (the closing of `kpoint_ladder.md`, section 6.4,
takes the types whose first member carries the spin of the external
line), so its self-energy is the closing of the folded ladder:

```math
Sigma^{a a'}_{k up} (1, 2) = i sum_{tau, tau' in F} sum_Q w_Q W^F_{tau tau'} (Q) (1, 2) e^{i (k - Q) . (d - d')} G^{b b'}_{k - Q, t} (1, 2),
```

over the pairs of types of `F` whose second members share the spin `t`.
The external line of spin down is the first member of the types of
`theta F`: for `tau = theta mu` and `tau' = theta nu` the screened ladder
is `W^F_{mu nu}`, the phases are those of `mu` and `nu`, and the partner
line carries the spin `1 - t`, the flip of the spin `t` of the partner
of `mu`:

```math
Sigma^{a a'}_{k down} (1, 2) = i sum_{mu, nu in F} sum_Q w_Q W^F_{mu nu} (Q) (1, 2) e^{i (k - Q) . (d_mu - d_nu)} G^{b b'}_{k - Q, 1 - t} (1, 2).
```

In the code the closing of spin down is the closing of spin up with the
spin of the partner line flipped, `t -> 1 - t`: the same groups on the
same screened ladder. Under the symmetry `G_{k - Q, 1 - t} = G_{k - Q, t}`
and the two self-energies are equal. The flipped label is kept because it
is the formula of the unfolded ladder under the one copy
`W_{theta mu, theta nu} = W^F_{mu nu}`: nothing is assumed about the
Green's function in the formula itself. The Hartree-Fock block is
computed for each spin as before.

*The channel of the interaction energy.* The tagged screened ladders of
`channels.md`, section 3, `U T V` and `V T U` with the on-site part of
the rung, are treated alike: the on-site part is diagonal and carries
`U_a` on the on-site pair of either orientation, so it is invariant under
the flip, and the channel of spin down closes on the flipped labels.

*What is equal and what is not.* The folded path is the unfolded ladder
with the two blocks of spin down replaced by copies of the blocks of spin
up. Its result equals the unfolded one to the rounding level: the sums
run in another order and the bubble of a block is evaluated once, not
twice. The two paths are not bit-identical. The thread equivalence of
the folded path is that of the unfolded one (the k points of the ladder
and the `(k, spin)` of the closing in parallel as before).

*The two-particle output.* `auxiliaries` hands out `chi` and `screened`
on the unfolded basis of the `m_{p h}` labels: at the first call the two
blocks of every q point are rebuilt from the folded solution, the row of
a type of spin down being the row of its flip in `F`, and the elements
between two blocks zero, as the unfolded solve leaves them. The tables
`two_particle.txt` and `equal_time.txt` keep their rows and their
columns.

*The gate.* The symmetry needs a Green's function that is symmetric in
the spins at every time, and the entries of an approximation take the
Green's function the caller hands in (`SelfEnergy`): the object alone
cannot know it. The general constructor `KPointTPH::new` therefore keeps
the full solve of section 6 for every lattice, unchanged. The folded
path is taken by the constructor of a spin-symmetric run
(`KPointTPH::new_spin_symmetric`), which the run layer uses: the solve
of the driver starts from the thermal state of the one-particle
Hamiltonian, symmetric without a Zeeman field, and keeps the symmetry
under every drive of the couplings. A lattice whose Zeeman couplings are
not all identically zero (`v0 = v1 = 0` for every site-orbital) takes
the unfolded path there as well (`kpoint_ladder.md`, section 7), so a
field loses nothing. The `tph` of the phonon tables builds the same
approximation through the same two constructors. The tests compare the
two paths by building both.

*The estimate.* The count of the memory estimate (`run::memory`)
follows the run layer, which folds without a field. The three bosonic
sets, the buffers, the lines and the
tagged records of the ladder are counted with the types of `F`, read
from the type table and not from a closed form (`m_F = n_{orb} (2 n_{orb} - 1)`
holds on a cell of one site alone). The two sets that the two-particle
output rebuilds are counted with the unfolded count when the list of
observables asks for them. Without the two-particle observables the
objects of the ladder fall to a quarter.

*Not folded.* The particle-particle channel keeps one orientation per
pair already. The on-site ladder of `tph` runs outside the pair basis. A
rung that is not diagonal in the types or not invariant under the flip,
or a bubble with an exchange term, would break the argument: no such
particle-hole ladder is built in momentum space.

*The acceptance route.*

1. The folded and the unfolded ladder on the same lattice without a
   field: `G` and `Sigma` equal to the rounding level, on a cell with the
   lists and on one with bonds, at one thread and at several. The block
   size of the solve is asserted directly, six on the folded path and
   twelve on the unfolded one for two orbitals: the comparisons alone
   would pass a run that solved the unfolded ladder twice.
2. A lattice with a Zeeman field: the files of the run are those of the
   run before the stage, byte for byte.
3. The cluster equivalence of the folded ladder: the cases K3, K5, K11
   and K12 of `tests/lattice_kanamori.rs` and B1 to B3 of
   `tests/lattice_bonds.rs` within their bounds, frozen again after the
   measurement; the conservation and the threads (K8, K9).
4. The two-particle blocks of the folded ladder against those of the
   unfolded one to the rounding level; T16 on the phonon tables and the
   cases of V20b within their bounds.
5. The peaks and the times before and after the stage on the `tph` cases
   of section 12, the estimate within `[0.90, 1.10]` of the measured
   peak.

*The measurement* (2026-12-15, the release binary before and after the
stage, one thread, the grid `nt = 100`, `ntau = 100`, the maximum resident
set size; the wall times are upper bounds, the machine being loaded by
other tasks and the two columns being taken under different loads):

| case | peak before | peak after | estimate after | time before | time after |
|---|---|---|---|---|---|
| `4 x 4` k points, two orbitals | 2.55 GB | 0.74 GB | 0.73 GB | 17.6 min | 2.9 min |
| the ring `4 x 4` with a bond | 1.71 GB | 0.46 GB | 0.45 GB | 10.5 min | 2.7 min |
| the atom, three orbitals | 1.58 GB | 0.41 GB | 0.40 GB | 12.5 min | 1.8 min |
| the atom, four orbitals | 5.44 GB | 1.39 GB | 1.35 GB | 81.5 min | 9.6 min |
| `4 x 4` k points with a Zeeman field | 2.55 GB | 2.55 GB | 2.54 GB | 16.7 min | 24.5 min |

The peak falls by the factor 3.5 to 3.9. The measured peak is within `0.2`
to `3.1 %` of the estimate after the stage and `0.2` to `2.8 %` before it.
The two binaries ran in one boot, whose peaks lie about `7 %` above the
measurements of V24 on the same inputs: the transparent huge pages were
active. The run with a field takes the unfolded path: its three data
files are those of the binary before the stage, byte for byte, and its
instruction count on the base grid is the same (`841.83 10^9` before,
`841.94 10^9` after); its longer wall time is the load of the
measurement. On the base grid the instruction count of `tph` on `4 x 4`
k points falls from `753.6 10^9` to `159.7 10^9`. The data files of the
folded cases differ from those of the binary before the stage by at
most `2.3 10^{-14}`.

*Status*: V30 closed on 2026-12-15 (`docs/acceptance/v5-index.md`,
section 21); the route above is measured there, and the gates passed on
`0ad1b8f` at 943 passed, 0 failed and 35 ignored in both profiles.

## 14. The classes of the second Born under the lists and the cost of their factorization (V31)

*Stage*: V31 of `.omo/plans/feynman-v5-robustness-and-fills.md`, step one:
documents and numbers only. The owner chooses the design before any code
is written; the second step, the implementation, exists only if a design
is chosen. Section 4 gave the second Born on three k points and the
factorized forms of three of its groups; section 12 measured its cost in
`n_k^3`: `41 s` on `2 x 2` k points and `40 min 52 s` on `4 x 4` with two
orbitals, `17 min 48 s` on `2 x 2` with four orbitals, the grid
`100 / 100`. This section counts the pairs of tuples with the code's own
tuple table, names the closed object each class needs, and prices the two
designs of the plan.

### 14.1 The pairs of one spin, counted by the code

A temporary integration test (deleted after the run; its source and its
output are kept under `.omo/v31/`) built the vertex of the one-site cell
with one coupling alone non-zero among `U`, `U'`, `J` and `J'`, took the
tuple table of `BareVertex` and the pairs that `sunset_pairs` keeps for
one spin, and classified every tuple by its index pattern and by the
couplings that multiply it: `D` the density tuple `(x, y, x, y)`, `X` its
exchange image `(x, y, y, x)`, `J` the spin flip, `Q` the pair hopping.
With `n` the number of orbitals, for `n = 2` to `6`:

| pair of types | couplings | pairs of one spin | `n = 2` | `n = 4` |
|---|---|---|---|---|
| `(D, D)` | `U^2`, `U U'`, `U'^2`, `(U' - J)^2` | `n^4 + n^2 (n - 1)^2` | 20 | 400 |
| `(X, X)` | the same four | `n^4 + n^2 (n - 1)^2` | 20 | 400 |
| `(D, X)` | `(U' - J)^2` | `2 n^2 (n - 1)^2` | 8 | 288 |
| `(J, J)` | `J^2` | `2 n^2 (n - 1)^2` | 8 | 288 |
| `(Q, Q)` | `J'^2` | `2 n^2 (n - 1)^2` | 8 | 288 |
| `(J, Q)` | `J J'` | `4 n^2 (n - 1)^2` | 16 | 576 |
| `(D, J)`, `(D, Q)`, `(J, X)`, `(Q, X)` | `U J`, `U' J` for `(D, J)` and `(J, X)`; `U J'`, `U' J'` for `(D, Q)` and `(Q, X)` | `2 n^3 (n - 1)` each | 16 | 384 |
| all the pairs | | `2 n^2 (11 n^2 - 16 n + 6)` | 144 | 3776 |
| those that need two indices | | `2 n^4 + 6 n^2 (n - 1)^2` | 56 | 1376 |
| those that need three indices | | `2 n^2 (7 n - 3) (n - 1)` | 88 | 2400 |

Every count equals its closed form at the five sizes (144, 1026, 3776,
10050 and 22032 pairs of one spin). The hand count of the plan is
confirmed: with two orbitals 40 pairs of the direct density term (the
pairs `(D, D)` and `(X, X)` together), 8 of its exchange `E`, 8 of
`J^2`, 8 of `J'^2`, 16 of `J J'` and 64 of the mixed pairs.

### 14.2 The closed object of each class

With `k_1`, `k_2` and `k_3 = k_1 + k_2 - k` the momenta of the three lines
(section 4), two lines close into an object of one transfer momentum: at
a *difference* when the remaining line is line 1 or line 2 (the closed
lines sit at `k_2` and `k_3 = k_2 - q`, or at `k_1` and `k_3 = k_1 - q`),
at a *sum* when the remaining line is line 3 (`k_1 + k_2 = k_3 + k`). The
object has as many orbital indices as the closed lines have distinct
labels; the output labels `(a, q)` may sit on it. By the letters of the
type's pattern:

* `(D, D)`: the output labels on line 1; lines 2 and 3 close at a
  difference, both of one spin: the spin opposite to the external one for
  the `n^4` pairs of `U` and `U'`, the external spin for the
  `n^2 (n - 1)^2` pairs of `U' - J`. It is the direct term of section 4,
  the bubble `P^{rho}_q` of one spin and the screening `W^{sigma}_q`.
* `(X, X)`: the output labels on line 2; lines 1 and 3 close at a
  difference, with the same two spins and the same counts. It is the
  exchange with both vertices exchanged, and it gives the same closed form
  as `(D, D)`: the line `G_{k - q}` against the screened bubble
  `W^{sigma}_q`.
* `(J, J)`: the output labels on line 1 (half of the pairs) or on line 2;
  the closed pair sits at a difference, one line of each spin, and keeps
  two labels, the two orbitals of the spin flip: an `n x n` object per
  transfer momentum,
  `X^{x y}_s (1, 2) = - i sum_k w_k G^{x y}_{k sigma} (1, 2) G^{y x}_{k + s, bar{sigma}} (2, 1)`.
  With a Green's function diagonal in the orbitals only `x = y`
  survives, the scalar bubble `Pi^{m'}_q` of section 4; with coherences
  the element `(m sigma, n sigma)` receives `J_{m x} (t_1) J_{n y} (t_2)`
  times the line `G^{m n}_{k + s, bar{sigma}}` and `X^{x y}_s`, summed
  over `x`, `y` and `s`.
* `(Q, Q)`: the output labels on line 3; lines 1 and 2 close at a sum,
  one line of each spin, and keep two labels, an ordered pair of
  orbitals: an `n x n` object per sum momentum,
  `T^{x y}_s (1, 2) = - i sum_k w_k G^{x y}_{k sigma} (1, 2) G^{x y}_{s - k, bar{sigma}} (1, 2)`,
  the line 3 at `k_3 = s - k` carrying the output labels. Two vertices
  of pair hopping between the same orbitals give, for example,
  `G^{x y}_{sigma} G^{x y}_{bar{sigma}} G^{y x}_{bar{sigma}}` into the
  element `(y sigma, x sigma)`, off its diagonal. With line 1 remaining
  instead, lines 2 and 3 close at a difference on two labels, the bubble
  `Pi^{m' m}_q` of section 4.
* Every other pair closes two lines on three labels, and on no fewer:
  `(D, X)` at a difference of equal spins (the exchange `E` of section 4);
  `(D, J)` at a difference, of equal spins or of one of each; `(D, Q)` at
  a difference or at a sum; `(J, Q)` at a difference or at a sum;
  `(J, X)` at a difference; `(Q, X)` at a difference or at a sum. For the
  two external spins together: difference objects with the spin pairs
  `(u u)`, `(d d)`, `(u d)` and `(d u)`, and sum objects with `(u d)` and
  `(d u)`, six kinds with `n^3` components each, per transfer momentum.

No surviving pair needs a closed object on four labels, at any of the
five sizes: the `n_orb^4` components that the plan assumed for the second
design are an upper bound that the structure does not reach.

### 14.3 The two designs

*Design A* (the plan's (甲)): the four classes `(D, D)`, `(X, X)`, `(J, J)`
and `(Q, Q)` leave the three k points through two-index objects, `n x n`
per transfer momentum and spin pair (two bubbles, two difference objects
and two sum objects); `(D, X)`, `(J, Q)` and the four mixed pairs stay.
They are `39 %` of the pairs of one spin with two orbitals, `37 %` with
three, `36 %` with four, `4 / 11` as `n` grows. The objects live within
one step. Built per time row, as in design B, they take a scratch of
`6 n_k n^2` complex numbers per time row and thread (`6 KB` on `4 x 4` k
points with two orbitals, `24 KB` with four); built as the chunk buffers
of `kpoint_born2.rs` are (`Tools::new`, one full contour per spin and
chunk), they take `8 MB` with two orbitals and `32 MB` with four on
`100 / 100`, `124 MB` and `495 MB` on `400 / 400`, per chunk, which the
estimator must count.

*Design B* (the plan's (乙), amended): every pair leaves the three k
points through a closed object of at most three indices. The objects are
step-local: built for one time row from the rows of the Green's functions
and used for every k point of that row, so nothing is kept between the
rows and the estimator has no new set to count; the per-thread scratch is
`n_k (6 n^3 + 6 n^2)` complex numbers per time row (`18 KB` on `4 x 4` k
points with two orbitals, `120 KB` with four). The objects stored on the
contour instead would take as many scalar two-time contours, two to three
components each: `12` to `18 GB` on `4 x 4` k points with two orbitals at
`400 / 400`, `79` to `119 GB` with four, too much for this machine; hence
step-local. The loop of `KanamoriBorn::write` changes from one pass over
the step per k point to one pass per time row over every k point.

*Neither*: the limit of section 12 stays, the cube of the number of k
points.

### 14.4 The cost table

Basis of the estimates, one model for both designs. A visit of a pair at
one time element reads the three lines in the three real-time structures
of the kernel; the four measurements give `3.2` to `3.7 10^6` visits per
second, and the grid `100 / 100` has `15 451` time elements in a run. The
objects are built once per time element for every k point: the two-index
ones take about `14 n_k^2 n^2 + 3 n_k n^3` products of two Green's
functions, the three-index ones `6 n_k^2 n^3`. A lookup of an object and
a read of one line, six reads against the twenty-seven of a visit, is
costed at `1.1 10^7` to `1.7 10^7` per second and a product of the
building at `0.5 10^7` to `5 10^7`. Design A keeps the visits of the
pairs that stay and adds the two-index objects. Design B replaces them by
`n_k^2 P_3` lookups (`P_3` the pairs of three indices), or by `6 n^3`
operations per k point and transfer once the three-index objects are
contracted with the vertex tensors, and adds the building. So the work
the designs add is `n_k^2` per time element; design A stays `n_k^3`
through the pairs that stay.

| case, `100 / 100`, one thread | today, measured | design A, estimated | design B, estimated |
|---|---|---|---|
| `2 x 2` k points, two orbitals | `41 s` | `25` to `28 s` | `2` to `8 s` |
| `4 x 4`, two orbitals | `40 min 52 s` | `25` to `26 min` | `30 s` to `2 min` |
| `2 x 2`, three orbitals | `5 min 12 s` | `3.3 min` | `11` to `30 s` |
| `2 x 2`, four orbitals | `17 min 48 s` | `11.3` to `11.5 min` | `38 s` to `1.5 min` |
| `4 x 4`, four orbitals | `19 h` (`64` times the `2 x 2` time, not measured) | `12.1 h` | `10` to `23 min` |
| growth in the number of k points | `n_k^3` | `n_k^3` | `n_k^2` |
| memory kept in addition | | none per time row; `8` to `32 MB` per chunk as chunk buffers | none |

The lower ends of design B take the contracted three-index classes
(`6 n^3` operations against `P_3` lookups per k point and transfer: `48`
against `88` with two orbitals, `1536` against `2400` with four) and the
higher rates; the upper ends the plain pair loop and the lower rates.
Design B gains little where the k points and the pairs are few: on `2 x 2`
k points with two orbitals the building costs what the pair loop saves.
The estimates are to be replaced by measurements in the second step.

### 14.5 The risks and what the second step must show

Design A: low risk. The bubble, the screening and the contraction of the
direct term are those of `kpoint_born2.rs`; the two two-index objects of
`(J, J)` and `(Q, Q)` are new and small, and keep both orbital indices.
Design B: medium risk. A new family of two-time objects
with three orbital indices and six kinds; their components (the three
real-time structures, the mixing row and the Matsubara column) must
follow the kernel's; the loop over the time rows is a new organization of
the write; the weights `w_{k_1} w_{k_2}` separate into the object and the
remaining line, since `k_2` or `k_3` follows from `k`, the transfer and
the remaining momentum.

The acceptance of the second step, for either design: the new path
against `sunset_k_step` on a fixed `G`, element by element, with one
coupling alone non-zero and with the whole vertex; the cluster
equivalence (K4, K5, K6, K11), the conservation (K8) and the threads (K9)
within their bounds; the files of a run before and after within a
tolerance (the summation order changes, so the result is not
bit-identical); the times before and after; the estimator in step with
the measured peaks.

*Status*: step one closed on 2026-12-15 with this section and the review
R39 of the plan file (three blocking findings, adopted); the owner chose
design B the same day, and the second step is section 14.6.

### 14.6 The second step: the implementation and the measurements (2026-12-15)

*What was built* (`src/kernels/sunset_k.rs`, `src/sigma/kpoint_kanamori.rs`;
the contract: `docs/acceptance/v5-contracts.md`, section 11):

* the tables, built once from the pairs of `sunset_pairs`: for every
  pair the remaining line whose closed object keeps the fewest labels,
  and the kinds of objects by the type (a difference or a sum), the
  spins of the two closed lines and the equality pattern of their four
  orbital slots. With two orbitals `34` kinds, all of two labels (with
  two orbitals no object keeps more); with three to six `60`: `44` of
  two labels and `16` of three, `48` at a difference and `12` at a sum;
* `n^labels` elements per kind and `4 n_k` times their sum in complex
  numbers per chunk of `(k, spin)` blocks: the three real-time
  structures of a block, then the mixing row or the Matsubara component.
  The objects are built for one time element and read by every block of
  the chunk; nothing is kept between two elements;
* the write: one parallel loop over the chunks per step, every chunk
  building the objects of each time element in its own scratch, so the
  sum of a block is taken by one thread in one order;
* the components of the lines are taken once per time element before the
  objects are summed. The first version fetched the four stored blocks
  of every kind, transfer momentum and summed momentum again for every
  element, and spent most of its time there: `1 min 37 s` on `4 x 4`
  with two orbitals at `100 / 100` against `1 min 16 s` after the
  change.

*The acceptance.* The closed objects reproduce `sunset_k_step` on the
free Green's functions of a random hermitian Hamiltonian per k point and
spin, with the tuples of two, three and four orbitals and random values,
on a cyclic grid and on `Z_2 x Z_2`, for the Matsubara slot, the
start-up steps and the propagation steps: the largest relative
difference `2.8e-15`, the threshold `1e-14` (a unit test). Every pair of
two to six orbitals closes on at most three labels (a unit test; the
construction panics on four). The cases of `tests/lattice_kanamori.rs`
pass through the new path with the numbers of V24: K4 `G` below
`1.8e-15` and `Sigma` below `1.4e-14`, K5 `2b` below `4e-16`, K6 the
second-order coefficients to the printed digits (`-0.12404`,
`-0.10422`, `-0.11429` against the exact diagonalization `-0.11914`,
`-0.10036`, `-0.11011` at `x = 0.025`), K8 `2b` `N 1.4e-5` and
`E 3.6e-5`, K9 one against four threads `0.0`.

*Measured* (one thread, the release build, the binary of `0ad1b8f`
before and the final tree after, the inputs of V24; the machine carried
a load of `7` to `10` from other processes, so the wall times are upper
bounds on both sides):

| case, one thread | before | after | peak memory before, after (the estimate) |
|---|---|---|---|
| `4 x 4`, two orbitals, `20 / 32` | 2 min 29 s | 4.7 s | `13.7`, `14.2 MB` (`11.8 MB`) |
| `2 x 2`, four orbitals, `20 / 32` | 1 min 05 s | 5.1 s | `13.7`, `15.1 MB` (`11.9 MB`) |
| `2 x 2`, two orbitals, `20 / 32` | 2.9 s | 0.5 s | `7.4`, `7.4 MB` (`6.4 MB`) |
| `4 x 4`, two orbitals, `100 / 100` | 37 min 52 s (`40 min 52 s` at V24) | 1 min 16 s | `137.7`, `137.9 MB` (`131.2 MB`) |
| `2 x 2`, four orbitals, `100 / 100` | 15 min 46 s (`17 min 48 s` at V24) | 1 min 21 s | `136.8`, `137.7 MB` (`131.4 MB`) |

*Correction of V33 (2026-12-15):* the peaks of this table were first written as the output of `time` in kB divided by `1000`; they are given here as `kB x 1024 / 10^6`, the convention of the other tables (`docs/acceptance/v5-index.md`, section 24.3).

The pinned instruction count of the first case fell from `2.20 10^12` to
`8.5 10^10`, `26` times; the wall times of the release grid fell `30`
and `12` times. The files `density.txt` and `energy.txt` of the five
cases agree before and after to `2.3e-14` absolute and `5.7e-15`
relative, and to `1.2e-14` and `2.8e-15`: the order of the operations
alone differs. The estimate is unchanged (the scratch of the objects is
not counted: `0.14 MB` on `4 x 4` with two orbitals, `1.8 MB` with
four, per chunk) and `5` percent above the peaks, inside the band of
R36. The estimate of section 14.4 for design B holds (`30 s` to `2 min`
on `4 x 4` with two orbitals, `38 s` to `1.5 min` on `2 x 2` with four).

*Not done.* The three-index objects are not contracted with the vertex
tensors, the lower ends of section 14.4: the terms are visited pair by
pair, `n_k^2 P` per time element, which leaves `1 min 16 s` on `4 x 4`
with two orbitals; section 15.1 prices that contraction. The four-orbital
cell on `4 x 4` k points was run on 2026-12-15 with the binary of
`84f9ac0`, one thread and `--diagnostics`: `19 min 27 s` (the Matsubara
stage `30.8 s`, the start-up block `49.9 s`, the propagation `1086 s`),
the peak `535 MB` against the estimate `511 MB` of the run itself (the
`516 MB` first noted was its dry run at `18` threads), the base grid `1 min
13.5 s` (`.omo/v32/measure-4orb/`), inside the `10` to `23 min` that
section 14.4 estimated for design B.

*Status*: step two closed on 2026-12-15 (`docs/acceptance/v5-index.md`,
section 22.7).

## 15. The contraction of the vertex tensors and the k-point sums through transforms (V32)

*Stage*: V32 of `.omo/plans/feynman-v5-robustness-and-fills.md`: the
numbers, the decision and the implementation. On 2026-12-15 the owner
asked for the first of the two things section 14.6 left open, the
contraction of the three-index objects with the vertex tensors (the
lower ends of section 14.4), and for the second, the measurement of the
four-orbital cell on `4 x 4` k points, which section 14.6 records. This
section prices that contraction from the code's tuple table (15.1), says
where the time of the second step goes (15.2), and prices a third lever
that the second step did not use: the sums over the k points are cyclic
correlations, and a correlation through a transform costs `n_k log n_k`
against `n_k^2` products (15.3 and 15.4). The owner chose that third
lever, route F, on 2026-12-15 (15.6); 15.7 records its implementation,
its acceptance and its measurements. The numbers of 15.1 to 15.4 come
from a scratch probe and a scratch benchmark outside the repository;
their sources and logs are kept under `.omo/v32/` (`probe.rs`,
`probe.log`, `fftbench.rs`).

### 15.1 What the contraction of the vertex tensors gives

A term of `SunsetClosed` adds `v_1 v_2 L[row, col] O[slots]` to one
element `(a, g)` of a block: `v_1` and `v_2` the values of the two tuples
at the two time arguments, `L` an element of the remaining line, `O` an
element of the closed object. A vertex tensor can be contracted into the
closed object along a label that the two closed lines share and the
remaining line does not carry; the label then leaves the pairs, and what
is left is one sum of `n` products per output element and transfer
momentum. Which terms allow it is a question about the symbolic labels of
the tuples (the roles of section 14.1: `A` and `B` per tuple, independent
summation labels even where they coincide in a particular tuple, as in
the on-site `U`), not about the orbital values the kernel stores: with
two orbitals every object keeps at most two labels, and `14 n (n - 1)
(n - 2)^2` terms of one spin read an object of three values from `n = 3`
on (`84`, `672`, `2520`, `6720`, `14700` for `n = 3` to `7`).

The probe (`.omo/v32/probe.rs`: the tuples of the one-site cell on the
spin structure of the kernel, the pairs of `sunset_pairs`, the remaining
line chosen as the kernel chooses it) examines every term by its
symbolic labels:

| terms of one spin | `n = 2` | `n = 4` | closed form |
|---|---|---|---|
| all | 144 | 3776 | `2 n^2 (11 n^2 - 16 n + 6)` |
| whose closed object carries three labels | 72 | 2016 | `6 n^2 (n - 1) (2 n - 1)` |
| whose closed object carries two labels | 72 | 1760 | the rest |

(Section 14.1 counts `88` and `2400` terms of three indices because it
takes the remaining line among the lines that carry the two output
labels; the kernel takes the line whose object keeps the fewest labels.)
No object needs four labels. The three-label terms have five structures,
the same for every `n` from `2` to `7`. With `(a, g)` the output element,
`A` and `B` the two closed lines by their orbital labels, `L` the
remaining line and `V_1`, `V_2` the tensors of the couplings of the two
vertices:

| | the term | terms at `n = 4`, both spins | families | the vertex tensor into the object | what is left per `(k, t)` |
|---|---|---|---|---|---|
| S1 | `sum_{y z} V_1[a, z] V_2[g, y] L[z, g] O[(a, y), (y, z)]` | 672 | 6 | `M[a, z, g] = sum_y V_2[g, y] O[(a, y), (y, z)]` | `sum_z V_1[a, z] L[z, g] M[a, z, g]` |
| S2 | `sum_{x w} V_1[a, x] V_2[w, g] L[a, w] O[(x, g), (w, x)]` | 672 | 6 | `M[w, g, a] = sum_x V_1[a, x] O[(x, g), (w, x)]` | `sum_w V_2[w, g] L[a, w] M[w, g, a]` |
| S3 | `sum_{x y} V_1[a, x] V_2[y, g] L[a, y] O[(x, y), (g, x)]` | 1344 | 12 | `M[y, g, a] = sum_x V_1[a, x] O[(x, y), (g, x)]` | `sum_y V_2[y, g] L[a, y] M[y, g, a]` |
| S4 | `sum_{x y} V_1[a, x] V_2[g, y] L[x, g] O[(x, y), (y, a)]` | 960 | 8 | `M[x, g, a] = sum_y O[(x, y), (y, a)] V_2[g, y]` | `sum_x V_1[a, x] L[x, g] M[x, g, a]` |
| S5 | `sum_{x y} V_1[a, x] V_2[y, g] L[x, g] O[(x, y), (y, a)]` | 384 | 4 | the same sum with `V_2[y, g]` | `sum_x V_1[a, x] L[x, g] M[x, g, a]` |

In every structure one label sits in both closed lines and in one vertex
pair (`y` in S1, S4 and S5, `x` in S2 and S3) and another in a closed
line and in the remaining line; the probe finds all `4032` three-label
terms of `n = 4` of that form and no other. Where the two creations of a
vertex sit on one orbital (`(y, y)` in S3, `(a, a)` in S4 and S5) that
vertex is the pair hopping, whose tensor carries the orbitals of both of
its ends (`J'` between `y` and `g`, between `a` and `x`); every other
vertex carries the orbitals of its two creations. The two-label terms
have six structures; in each of them both labels sit in the closed lines
alone or in a vertex pair, so the two-label families contract to an
elementwise product as well, `n^2` per `(k, t)` (`n` for the one
structure whose output is diagonal).

*The price.* So the contraction is attainable, in every class; the
`6 n^3` of section 14.4 was an assumption, and this is what it costs.
*The routing.* The kernel chooses the remaining line and the kind of the
object by the orbital values, so where the values of a term coincide the
term is routed to another remaining line and another kind; the objects
of every kind exist for every label tuple of their pattern, and route C
reads them as they are, gathering the dressed object of a family kind by
kind: the build of the objects stays untouched. *The families.* A family
is a set of terms with one structure, one coupling type and sign for
each tuple (`U`, `P` for `U' - J`, `A` for `U'`, `J`, `Q`, each in its
`D` or `X` form), one remaining line and one pattern of spins: `36`
families of three-label terms and `48` of two-label terms for the two
spins. The families of one structure, one remaining line and one spin
pattern whose pairs of types form a full set share one dressed object,
their couplings adding at both ends (the density types `U` and `U'`
between opposite spins, for one): `20` groups of three-label terms and
`22` of two-label terms, `20` and `26` dressed objects, `10` and `13`
per spin. *The counts.* Per spin and `(k, t)` the contracted form takes
`18 n^3 + 24 n^2` products without sharing and `10 n^3 + 13 n^2` with
it, `132`, `848` and `2628` with two, four and six orbitals, against the
pair visits `144`, `3776` and `10050`: `1.1`, `4.5` and `3.8` times
fewer. The dressed objects are built per transfer momentum, time element
and structure, at most `23 n^4` per spin, twice when the couplings depend
on time (the two time arguments of a block): with four orbitals on `4 x
4` k points `n_k (23 n^4) = 94 10^3` per spin against `n_k^2 848 = 217
10^3` in the main sums, at most two fifths on top. The work stays
`n_k^2`.

### 15.2 Where the time of the second step goes

`perf` on the base grid, one thread, the binary of `84f9ac0`
(`.omo/v32/perf/`), the share of the samples in the functions of the
kernel by self time:

| | `4 x 4` k points, two orbitals | `2 x 2` k points, four orbitals |
|---|---|---|
| `contract_mix` | 28.0 % | 38.5 % |
| `contract_real` | 16.3 % | 24.2 % |
| `contract_mat` | 4.1 % | 4.4 % |
| `build_mix` | 16.7 % | 10.3 % |
| `build_real` | 9.3 % | 6.1 % |
| `build_mat` | 2.7 % | 1.2 % |
| the kernel | 77.1 % | 84.7 % |
| the rest, the Matsubara seed of the library and the linear algebra of the driver | 22.9 % | 15.3 % |

The mixing rows are most of the time elements, `ntau + 1` per real-time
step against `tstp + 1` real-time blocks, so `contract_mix` and
`build_mix` outweigh `contract_real` and `build_real` although a
real-time block carries three structures. One visit of a term costs `20`
to `22 ns` in a mixing row (1.60 ms over `73 728` visits with two
orbitals, 2.38 ms over `120 832` with four) and `45 ns` in a real-time
block with two orbitals; one update of the build `23` to `27 ns`. A tight
loop does a complex multiply-add of two arrays in `1.2 ns` (the
benchmark of 15.4), so both loops are bound by their overhead, the
lookups of the values and the weights and the checks of the bounds, not
by their arithmetic. With these costs the four-orbital cell on `4 x 4` k
points takes `10 605` mixing rows at `48 ms` and `5 151` real-time
blocks at `110 ms`, `18 min` at `100 / 100`, against `19 min 27 s`
measured.

### 15.3 The sums over the k points are cyclic correlations

The grid of the lattice (`MomentumGrid` of `greens.rs`) is a product of
cyclic groups: the k points are numbered row-major by their multi-index
along `dims`, `difference` is componentwise modulo the count of its axis
and the sum (`total` of `kpoint_pairs.rs`) folds every component into its
axis. So for two functions `f` and `g` on the grid, `N` its number of k
points and `F` and `B` the unnormalized transforms of the two signs,

```math
\sum_q f(q)\, g(q + t) = \frac{1}{N} B(\,F g \odot B f\,)(t), \qquad
\sum_q f(q)\, g(q - k) = \frac{1}{N} F(\,F g \odot B f\,)(k), \qquad
\sum_q f(q)\, g(q + k) = \frac{1}{N} B(\,F g \odot B f\,)(k),
```

with `\odot` the elementwise product. Both sums of the kernel over the
grid are of these forms. The build is `O_t = \sum_q w A_q B_{q + t}` at
a difference and `\sum_q w A_{t - q} B_q` at a sum, for every label
tuple of its two lines; the contract is `C_k[a, g] \mathrel{+}= c
\sum_{q_r} O_{q_r - k} L_{q_r}` at a difference and `\sum_{q_r} O_{q_r +
k} L_{q_r}` at a sum, for every term, with `c` the weights and the values
of the term. Through the transforms a time element becomes: the lines of
the element transformed once (for every spin, element of a block and
component an array over the k points, `2 n^2` arrays per component, in
both signs), the objects in the frequency domain as products, one per
label tuple and k point and no transform of their own, and per term and
structure one product and one inverse transform:

```math
\hat O_\kappa = w\, (F B)_\kappa\, (B A)_\kappa
\quad\text{at a difference,}\qquad
w\, (F A)_\kappa\, (F B)_\kappa
\quad\text{at a sum,}
```

```math
\sum_{q_r} O_{q_r - k} L_{q_r} = \frac{1}{N} F(\,\hat O \odot B L\,)(k),
\qquad
\sum_{q_r} O_{q_r + k} L_{q_r} = \frac{1}{N} B(\,\hat O \odot B L\,)(k).
```

The objects are never formed in the k points. The scratch of the objects
keeps its size (`4 n_k \sum n^{labels}` complex numbers, now in the
frequency domain) and the transformed lines take `16 n_k n^2` complex
numbers per structure and chunk (`16 KB` with two orbitals on `4 x 4` k
points, `64 KB` with four). The forward transform of the build follows
from a change of the summed k point (`u = q + t` at a difference, `u = t
- q` at a sum), which splits the phase into the two transforms of the
lines; so the products are the objects and the build takes no transform
of its own. The build of a time element then grows with `n_k` and its
contract with `n_k` times the logarithm of the transform, instead of
`n_k^2`.

The organization of the threads does not change. Every chunk transforms
the same lines and builds the same `\hat O` (the transform is
deterministic), and every block accumulates its terms in their order, so
the result stays identical from one thread count to the next. A chunk
computes the correlation of a term for every k point and uses its own;
with `T` chunks the transforms cost `T` times, far below the direct sums
at these sizes.

### 15.4 The rates and the cost table

The library has a transform of any length (`kadanoffbaym::fourier`:
`plan_fft`, `fft_exec`, `fft_strided_in_place`); the benchmark checks it
against the direct two-dimensional transform at every grid of the table
(`2 10^{-14}` at worst). But a call costs `10` to `80 ns`, and on the
small grids the library transform is as slow as the direct sums. A line
transform written for the small radixes costs `8 ns` on `2 x 2` and `26
ns` on `4 x 4` for both axes of an array (`.omo/v32/fftbench.rs`, one
thread on core 6, a load of `5` to `6`; the extremes of three runs):

| grid | the library, line by line | hand-written, radix 2 and 4 | the direct correlation | one term through a hand-written transform |
|---|---|---|---|---|
| `2 x 2` | `78` to `113 ns` | `8` to `10 ns` | `20` to `27 ns` | `17` to `18 ns` |
| `4 x 4` | `282` to `287 ns` | `26` to `28 ns` | `276` to `296 ns` | `58` to `71 ns` |
| `2 x 4` | `153` to `164 ns` | | `71` to `79 ns` | |
| `3 x 3` | `165` to `182 ns` | | `90` to `98 ns` | |
| `6 x 6` | `705` to `747 ns` | | `1.42` to `1.58 us` | |
| `8 x 8` | `1.15` to `1.33 us` | | `4.13` to `4.42 us` | |
| `1 x 16` | `133` to `157 ns` | | `280` to `303 ns` | |

The direct correlation is `\sum_q f(q) g(q - k)` for every `k` in a tight
loop; one term through a transform is the elementwise product of two
transformed arrays, one inverse transform and the accumulation into `N`
outputs, the work of one term and one structure in the contract. The
kernel visits a term `n_k^2` times per structure, `16 x 22 ns = 350 ns`
on `2 x 2` and `256 x 22 ns = 5.6 us` on `4 x 4`. A real-time block takes
two inverse transforms per term (the lesser block, the retarded block);
the build takes none: its objects are the products themselves.

One time element, today and through hand-written transforms, estimated
from these rates and the counts of the kernel (a product of two
transformed arrays costs `1.2 ns`; the estimate leaves out the overhead
of the gathering of the lines and of the indexing, so take it as a floor
within a factor of two):

| case | time element | today | through the transforms |
|---|---|---|---|
| `4 x 4` k points, two orbitals | a mixing row | `2.5 ms` | `22 us` |
| | a real-time block | `5.2 ms` | `53 us` |
| `2 x 2` k points, four orbitals | a mixing row | `3.0 ms` | `141 us` |
| | a real-time block | `6.7 ms` | `337 us` |
| `4 x 4` k points, four orbitals | a mixing row | `48 ms` | `0.53 ms` |
| | a real-time block | `110 ms` | `1.2 ms` |

A whole run, with the part outside the kernel unchanged (the `22.9 %` and
the `15.3 %` of the profile); the last column prices the contraction of
15.1 on the contract alone with sharing, its dressed objects at most:

| case | today | through the transforms | the contraction |
|---|---|---|---|
| `4 x 4`, two orbitals, `20 / 32` | `4.7 s` | `1.1 s` | |
| `4 x 4`, two orbitals, `100 / 100` | `1 min 16 s` | `18 s` | `1 min 13 s` to `1 min 28 s` |
| `2 x 2`, four orbitals, `20 / 32` | `5.1 s` | `1.0 s` | |
| `2 x 2`, four orbitals, `100 / 100` | `1 min 21 s` | `16 s` | `39 s` to `44 s` |
| `4 x 4`, four orbitals, `100 / 100` | `19 min 27 s` | `1.6 min` | `8 min` to `10 min` |

The estimates of the transforms are replaced by measurements in 15.7:
they were low by `1.3` to `2.8` on `2 x 2` and `4 x 4` with two and four
orbitals, for the reasons given there.

### 15.5 The risks and the acceptance of the transforms

*Transforms of the small radixes.* Hand-written line transforms of radix
`2`, `3` and `4` with a small mixed-radix driver cover the axis lengths
`2^a 3^b` (`2`, `3`, `4`, `6`, `8`, `9`, `12`, `16`, ...), among them the
`2 x 2` and `4 x 4` of the examples and of the acceptance. The path is
taken when the sums and the differences of the grid are those of the
cyclic groups (checked against the tables of `MomentumGrid` at its
construction) and every axis length is of that form; any other grid
keeps the direct kernel of today.

*Rounding.* The order of the sums changes, so the files of a run before
and after agree to roundoff and not byte for byte (V31: `5.7 10^{-15}`
relative).

*The threads.* Identical results from one thread count to the next
(15.3); the case K9 asserts `0.0`.

*The tests.* The line transforms against the transform of the library at
the lengths `1` to `48` (a unit test). The new path against
`sunset_k_step` on the free Green's functions of random Hamiltonians per
k point and spin, on a cyclic grid and on `Z_2 x Z_2`, for the Matsubara
slot, the start-up steps and the propagation steps (the unit test of V31,
threshold `1e-14`); that test builds its grids with their axes and
asserts that the transform path is on, since the direct kernel would
pass the same comparison. Two grids keep the direct kernel and say so:
one with supported axis lengths whose tables are not those of the cyclic
groups (a sum table permuted), one with an axis length without the
radixes (`5`). The cluster equivalence, the conservation and the threads
of `tests/lattice_kanamori.rs` within their bounds.

*The estimator.* No set is added; the scratch is not counted, as now.

### 15.6 The routes

*Route F*, the k-point sums through transforms: the build of the kernel
takes `n_k` products per label tuple and its contract `n_k log n_k` per
term, instead of `n_k^2`. The estimates: `1 min 16 s` to `18 s` on `4 x
4` with two orbitals, `1 min 21 s` to `16 s` on `2 x 2` with four, `19
min 27 s` to `1.6 min` on `4 x 4` with four; the part outside the kernel
(the Matsubara seed, the driver) becomes the floor. New code: the line
transforms and their driver (about `150` lines), the build and the
contract of `SunsetClosed` in the frequency domain; the direct kernel
stays for the other grids and `sunset_k_step` as the reference.

*Route C*, the contraction of the vertex tensors (15.1): what the owner
asked for. `1.1` with two orbitals (about unchanged) and `4.5` on the
contract alone with four, at most two fifths on top for the dressed
objects, the build untouched, `n_k^2` stays; new tables of `20 + 22`
groups and `20 + 26` dressed objects for the two spins.

*Route T*, tighter loops on the pair loop as it stands: the benchmark
shows the arithmetic at `1.2 ns` per product against `20` to `27 ns` per
visit or update; a gain of `2` to `3` is a guess, nothing was measured.

*Neither*: the times of section 14.6 stand.

*Status*: step one closed on 2026-12-15 with this section and the review
R40 of the plan file (four blocking findings, adopted: the second orbital
label of the pair-hopping vertex, the routing and the sharing of the
families, the objects in the frequency domain, the acceptance of the
path). The owner chose route F the same day; step two, its
implementation, acceptance and measurements, is 15.7. Route C is priced
in 15.1 and was not taken; the four-orbital cell on `4 x 4` k points was
measured before the stage (section 14.6) and after it (15.7).

### 15.7 Route F implemented: the conventions, the acceptance and the measurements

*The transforms* (`src/kernels/transform.rs`). A `LineTransform` is the
transform of one line of `2^a 3^b` points in either direction: the
time-decimation form with the digit reversal, the radices `2`, `3` and
`4`, the constants of a direction computed once when the line is built and
the three small lengths written as dedicated butterflies; a length outside
the radixes gives no transform. A `GridTransform` is the transform of a
grid, one `LineTransform` per axis with its stride: `transform` takes one
array over the k points, `transform_rows` rows of such arrays that share
one pass over an axis, and `transform_columns` columns stored side by
side, the k point `q` of the column `i` at `q * stride + i`; there the
butterfly of a line of at most four points is taken element by element
over the neighbouring columns, with no gather and no scatter, and a
longer line column by column. `MomentumGrid::with_axes` builds the k grid
from the lengths of its axes and checks its tables of sums and of
differences against those of the cyclic groups: the transform is built
only when both hold and every axis length is of the radixes; otherwise
`axes()` is `None` and the chunk entries keep the direct sums of section
14, with `sunset_k_step` as the reference.

*The objects in the frequency domain.* A time element takes its lines once
(`Lines`, as before); the chunk then transforms them. `spectra` fills, for
every component, spin and element of a block, one array over the k points
in each direction and transforms the arrays of a direction in one call
(`16 n_k n^2` complex numbers per chunk: `16 KB` with two orbitals on
`4 x 4` k points, `64 KB` with four). The objects are the products of the
frequency domain and take no transform of their own: `w (F B) (B A)` at a
difference, `w (F A) (F B)` at a sum, as in 15.3.

*The contract by tiles.* The terms of one spin and one remaining line are
taken in tiles of `256`. The products of the active terms (those whose
values at the time element are not zero) with the transformed remaining
line and the transformed objects fill a batch stored by column: two
batches for a real-time block (the lesser and the retarded product), one
for a mixing row or a Matsubara block. Each batch takes one inverse
transform per tile, backward in both cases, since the direction of the
forward transform of the remaining line alone carries the difference or
the sum (15.3). Then every block of the spin in the chunk reads the row
of its k point, the blocks outside and the terms inside, with the weights
of the terms. The order of the additions into a block is the order of the
terms, so the thread counts give the same bits; the three later versions
of the performance work below kept every unit-test number to the last
digit, and the final tree gives the files of the first version byte for
byte. The scratch of a chunk is the objects (`4 n_k sum n^labels`), the
transformed lines (`16 n_k n^2`), the batches (`512 n_k`) and the work
(`2 n_k`) complex numbers; the last three are at most `0.2 MB` on `16` k
points with four orbitals, and the estimate counts none of them, as it
counts no scratch.

*The acceptance.* The lines against the transform of the library at the
lengths `1` to `96` that are `2^a 3^b`, in both directions (`9.0e-16` at
worst), and the grids against the direct transform on one to three axes;
the other lengths refused (the unit tests of `transform.rs`). The new path
against `sunset_k_step` on free Green's functions, with the tuples of
two, three and four orbitals, on the Matsubara slot, the start-up steps
and the propagation steps: `2.776e-15` on `Z_2 x Z_2` and `1.887e-15` on
`2 x 4`, the threshold `1e-14`, the grids built with their axes and the
path asserted to be on; three widths of the chunks bit-identical; a grid
whose sum table is permuted kept on the direct path and equal to the
reference (the unit tests of `sunset_k.rs`). `tests/lattice_kanamori.rs`
on the final tree: `14` passed, the rings of two and three k points
taking the transform path; K4 (the second Born against the cluster) `G`
`3.3e-16` to `1.7e-15` and `Sigma` `1.3e-15` to `1.4e-14`; K5 (the lists
without spin flip against the bond route) for `2b` `6.2e-16` and
`3.2e-16`; K6 (the second order against the exact diagonalization)
`dN / x^2` at `x = 0.025` `-0.12404`, `-0.10422`, `-0.11429` against
`-0.11914`, `-0.10036`, `-0.11011`, the digits of V24; K8 (the quench)
for `2b` `N 1.432e-5`, `E 3.634e-5`; K9 (the threads) `0.0`; K10 to K12
pass. The files of seven runs: byte-identical to the first version of
the path, and against the state before the stage at `6.1e-15` relative at
worst (`density.txt`) and `2.6e-15` (`energy.txt`), `current.txt` zero at
the rounding level in these runs (`4.1e-15` absolute at worst).

*Measured* (one thread, the release build; the binary of the final tree of
V31 before the stage, the first version of the path, and the final tree;
the load of other processes `5` to `10`, the wall times upper bounds):

| case | before | first version | final |
|---|---|---|---|
| `4 x 4`, two orbitals, `20 / 32` | `4.70 s` | `1.51 s` | `1.61 s` |
| `2 x 2`, four orbitals, `20 / 32` | `5.13 s` | `4.07 s` | `2.39 s` |
| `4 x 4`, four orbitals, `20 / 32` | `1 min 13.5 s` | `12.6 s` | `11.9 s` |
| `4 x 4`, two orbitals, `100 / 100` | `1 min 15.7 s` | `19.8 s` | `22.8 s` |
| `2 x 2`, four orbitals, `100 / 100` | `1 min 21.3 s` | `1 min 3.3 s` | `44.8 s` |
| `4 x 4`, four orbitals, `100 / 100` | `19 min 27 s` | `3 min 32 s` | `2 min 51 s` |

The final column was measured at a load of `8` to `10` and the first
version at `5` to `7`: on `4 x 4` with two orbitals, where the kernel is a
minor part of the run, the wall time follows the load. The peaks did not
move: `138.4 MB` against the estimate `131.2 MB` on `4 x 4` with two
orbitals, `138.1 MB` against `131.4 MB` on `2 x 2` with four, `534.5 MB`
against `511.2 MB` on `4 x 4` with four, the ratios `1.055`, `1.051` and
`1.046` inside `[0.90, 1.10]`. The instruction counts of the base grid,
one thread pinned on one core, separate the performance work from the
load of the machine:

| case | before | first version | constants and butterflies | batches by row | batches by column |
|---|---|---|---|---|---|
| `4 x 4`, two orbitals | `85.26e9` | `26.56e9` | `23.73e9` | `23.85e9` | `22.15e9` |
| `2 x 2`, four orbitals | `100.11e9` | | `58.62e9` | `56.70e9` | `38.43e9` |
| `4 x 4`, four orbitals | `1459.9e9` | | `194.8e9` | `197.5e9` | `150.3e9` |

*The performance work.* The first version called the transform once per
term, through iterators, an integer division and a lookup of the
constants at every call: on the base grid of `2 x 2` with four orbitals
`62 %` of the time was in the transforms, about `270 ns` for an array of
four points against the `8` to `28 ns` of the benchmark of 15.4. (i) The
constants of each direction computed once and the small lengths as
inline butterflies: `23.73e9` and `58.62e9` instructions, the transforms
still `26 %` of the time, about `80 ns` a call. (ii) The terms transformed
in batches of `256`, stored by row: no change of the instruction counts
(`56.70e9`), since a line of two points is gathered, transformed and
scattered for every row, about `160` cycles for a row of four points.
(iii) The batches stored by column, the butterfly element by element
over the neighbouring terms: `38.43e9` on `2 x 2` with four orbitals
(`-32 %`) and `150.3e9` on `4 x 4` with four (`-24 %`), the transforms at
`4.5 %` and `10.6 %` of the time. The work stops here: on `2 x 2` with
four orbitals `61 %` of the base-grid run is now outside the kernel (the
Matsubara seed and the driver), and what remains in the kernel is the
product of a term with the transformed line and the transformed objects
(`3 n_k` complex products for a real-time block, `n_k` for a mixing row)
and its accumulation into the `n_k` blocks of its spin (`2 n_k` and
`n_k`), the ordinary four-product complex multiplication, bound by its
own latency.

*Why the estimate of 15.4 was low.* It priced a term at one product and
one inverse transform at the rate of the benchmark and left those
products and accumulations out, as it said it would; they are the floor.
With two orbitals on `4 x 4` k points the visits before were `256` per
term and the route gains `3.3`; with four orbitals on `4 x 4` it gains
`6.8`, and the estimate of `1.6 min` is met in its order by `2 min 51 s`.
With four orbitals on `2 x 2` a real-time term costs `20` complex products
against `16` visits before, and the whole run gains `1.8` (`44.8 s`
against `1 min 21.3 s`), not the `5` of the estimate. The growth with the
number `n_k` of k points is `n_k` times the logarithm in the transforms,
as estimated, and `n_k` in the products and the accumulations; a grid of
`6 x 6` or `8 x 8` k points should gain more than the `2 x 2` and `4 x 4`
measured here; the grid of `6 x 6` k points was measured in V33, below.

*The three leftovers, measured in V33 (2026-12-15; the binary of the final
tree, the release grid `100 / 100`, one thread unless stated; the peaks as
`kB x 1024 / 10^6` against the estimate).* The second Born of the
three-orbital cell on `2 x 2` k points runs in `15.6 s` and peaks at `79.7 MB`
against `75.9 MB` estimated (`1.049`; `5 min 12 s` at V24, before the closed
objects). With two orbitals the grid of `3 x 3` k points takes `19.0 s` (`79.8`
against `75.8 MB`, `1.052`) and the grid of `6 x 6` `50.8 s` (`304.6` against
`289.4 MB`, `1.053`): from `16` to `36` k points the wall grows by `2.2`, the
`n_k` of the products and the accumulations. The grid of `5 x 5` has no
transform and keeps the direct sums of V31: `2 min 40 s` (`213.1` against
`202.4 MB`, `1.053`), the `n_k^2` of that path (`160 s` against the `186 s`
expected from the `1 min 16 s` of `4 x 4`). At four threads the second Born on
`4 x 4` with two orbitals takes `12.4 s` against `22.8 s` at one thread and
peaks at `139.8 MB` against `131.4 MB` estimated (`1.064`; `138.4 MB` at one
thread); its three files are identical to those of one thread. A bonded
`gw+migdal+cross` run with the interaction energy by channel (the file
`gw-obs.toml` of V29) takes `2 min 50 s` at one thread (`315.4` against
`313.0 MB`, `1.008`) and `1 min 16 s` at four (`337.6` against `327.1 MB`,
`1.032`), its five files identical between the two. The `3.6` to `3.8 MB` by
which the peaks of the final tree were first said to exceed the table of 14.6
did not exist: that table had its peaks in kB divided by `1000` (corrected
here), and from the logs they grew by `0.57 MB` and `0.43 MB`, the scratch and
the rounding of the pages. The logs and the outputs are under `.omo/v33/`.

The logs and the outputs are under `.omo/v32/`: `after-v1`, the first
version; `after`, the final tree; `perf`, the profiles and the instruction
counts; `measure-4orb`, the second measurement; `gates`.
