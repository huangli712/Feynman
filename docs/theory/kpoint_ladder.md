# The T-matrix approximations in momentum space (P11)

The particle-particle and particle-hole ladders of the lattice in
momentum space (`src/sigma/kpoint_ladder.rs`, `kpoint_tpp.rs`,
`kpoint_tph.rs`): the momentum labels of the two channels, the
equations, the correspondence with the real-space cluster ladders of
`tpp.md` and `tph.md` and the parallel loop. Sections 1 to 5 treat the
on-site `U` alone (`U(q) = U`, the momentum-conserving approximation of
PLAN.md section 3); a lattice with non-local bonds takes the pair basis
in momentum space of section 6 (`src/sigma/kpoint_pairs.rs`), the
Fourier transform of the cluster ladders in the pair basis. The kernel
conventions are those of `lattice.md` and `vertex.md`.

## 1. The momentum labels

A pair of particles of the momenta `k` and `k'` has the total momentum
`q = k + k'` (modulo a reciprocal lattice vector); the pair bubble at
`q` sums the pairs of total momentum `q` over the relative momentum `k`,
with `k' = q - k` folded into the grid (`MomentumGrid::difference`). A
particle-hole pair of the momenta `k` and `k'` carries the transferred
momentum `q = k - k'`; the particle-hole bubble at `q` sums over `k`,
with `k' = k - q`. Both bubbles are diagonal in the spin of the first
line, `sigma`, and carry the opposite spin `-sigma` on the second line,
as the cluster ladders with explicit spin.

With the momentum-space Green's function `G^{a b}_{k sigma}` in the
cell-periodic gauge (`lattice.md`, section 4; the copy of the step is
made by `Core::cell_periodic_step` for a basis of several positions
alone and `Sigma` is restored by `Core::restore_step`; when every site
of the basis has the same position the phase is `1` and the
approximations read `G` itself, `Core::gauge_is_identity`, V23 of the
v5 plan), the grid weights `w_k` and the elementwise
products in the site-orbitals `a b` of a cell,

```math
Phi^{a b}_{q sigma}(1, 2) = -i sum_k w_k G^{a b}_{k sigma}(1, 2) G^{a b}_{q - k, -sigma}(1, 2),
Psi^{a b}_{q sigma}(1, 2) = -i sum_k w_k G^{a b}_{k sigma}(1, 2) G^{b a}_{k - q, -sigma}(2, 1).
```

`Phi` is the particle-particle (pair) bubble: the two lines at the same
orientation, the pair `(k, q - k)`. `Psi` is the particle-hole bubble:
the second line at the reversed arguments with its site-orbitals
transposed, as `bubble1` reads it (the same element for one site-orbital
per cell), the pair `(k, k - q)`, the same polarization as the GW of
`lattice.md` with the two spins kept apart instead of averaged.

## 2. The ladders

The on-site interaction scatters a pair into a pair of the same total
momentum (`U(q) = U`) and the same cell, so the ladder equation closes
on every `(q, sigma)` separately, with the `s x s` block of the
site-orbitals of the cell (`s = 1` for one site per cell):

```math
T_{q sigma} = Phi_{q sigma} + Phi_{q sigma} U * T_{q sigma},          (pp)
T_{q sigma} = Psi_{q sigma} - Psi_{q sigma} U * T_{q sigma},          (ph)
W_{q sigma} = U T_{q sigma} U,
```

the matrix product over the site-orbitals of the cell, `U` the diagonal
matrix of the on-site couplings at the time argument of the block. The
equations are those of `tpp.md` and `tph.md` with the site index
replaced by the momentum label; they are solved by the VIE2 of the
library through the kernels of `ladder.rs` (`F = s Q U` with `U` at the
second argument of every block, `F^cc = s U Q` at the first; the sign
`s` is `+1` for both channels, as the equations above and `tph.md`,
section 2) and screened by `screen` (`W = U T U`, the
coupling at the two arguments), the same functions as the cluster
ladders. The Matsubara component by `vie2_mat`, the start-up block by
`vie2_start`, a propagation step by `vie2_timestep_ws` after a reset of
the workspace.

## 3. The self-energy

The self-energy of the spin `sigma` at the momentum `k` contracts the
screened ladder with the opposite-spin line at the momentum that
completes the pair:

```math
Sigma^{a b}_{k sigma}(1, 2) = i sum_q w_q W^{a b}_{q sigma}(1, 2) G^{b a}_{q - k, -sigma}(2, 1),   (pp)
Sigma^{a b}_{k sigma}(1, 2) = i sum_q w_q W^{a b}_{q sigma}(1, 2) G^{a b}_{k - q, -sigma}(1, 2),   (ph)
```

elementwise in the site-orbitals, as the cluster ladders: the
particle-particle self-energy reads the Green's line at the reversed
arguments with its site-orbitals transposed, as `bubble1` reads it (the
closing line `G(t', t)` of `tpp.md`; the same element for one
site-orbital per cell), the particle-hole one at the same arguments. The instantaneous part is the Hartree-Fock
block of the on-site interaction, the one of the momentum-space
Hartree-Fock (`kpoint_hf.rs`), added to `h_eff` and recorded.

## 4. The correspondence with the cluster ladders

On a translation-invariant cluster with a uniform `U` (the periodic
ring of `N` sites) the matrices `Phi_{i j}`, `T_{i j}`, `W_{i j}` and
`Sigma_{i j}` of the cluster ladders are circulant in the site index,
and the Fourier transform

```math
F_{i j} = sum_k w_k e^{i k (R_i - R_j)} F_k,   w_k = 1 / N
```

the convention of `fourier_to_cluster` (its sign is immaterial for the
on-site ladder of an inversion-symmetric lattice; the bonds of section 6
fix it). The transform turns the elementwise products of the cluster
(`Phi_{i j} = -i G_{i j sigma} G_{i j -sigma}` and `Sigma_{i j} = i
W_{i j} G_{j -sigma, i -sigma}`) into the momentum sums of sections 1
and 3 and the matrix
products over the sites (`Phi U T`) into the products of the eigenvalues
at the momentum `q`: the two formulations are the same equations on the
same discretization and agree to the rounding level once the
momentum-space result is transformed back (`tests/lattice.rs`, the
cases against the cluster `TMatrixPP` and `TMatrixPH`). This is the
acceptance test of the stage; the weak-coupling coefficients of the
cluster ladders (`tpp.md`, `tph.md`: the `U^2` term equals the second
Born, the `U^3` term equals the ladder expansion) carry over.

With several sites in a cell the same holds in the cell-periodic gauge,
with the `s x s` blocks of the site-orbitals and the phases of the basis
positions in `G_k` only (`lattice.md`, section 4).

## 5. The parallel loop

The channels `(q, sigma)` are independent: each holds its kernels and
its solution with their own history, and its bubble and its screened
ladder are written and read within a step, so the k points run in
parallel, one chunk per thread with its own VIE2 workspace of the
library (`threading.rs`), one bubble and one screened block as buffers
per chunk and the lines of the steps per `(q, sigma)` since V23b of the
v5 plan (`kernels::StepRecords`, the whole blocks rebuilt after the
solve for `two_particle`), the bubble sum over `k` taken inside the
chunk that owns `q` and the self-energy sum over `q` inside the chunk
that owns `k`: the runs with `threads = 1` and `threads = 4` agree bit
for bit. The memory is three bosonic contours per `(q, sigma)` (the
kernel, its partner and the solution), and the cost per step is the VIE2
of every `(q, sigma)` and the `n_k^2` pairwise contractions of the
bubbles and of the self-energies.
and of the self-energies.

## 6. The non-local `V`: the pair basis in momentum space

With non-local bonds the two ladders are the Fourier transform of the
pair-basis equations of the cluster (`vertex.md`, section 5;
`src/sigma/kpoint_pairs.rs`), taken in the cell-periodic gauge and in
the convention of section 4,

```math
F_{X X'} = sum_Q w_Q e^{i Q . (X - X')} F_Q,
```

with `X` the cell of the first member of a pair. The
momentum-conserving form of sections 1 to 3 with a rung `U + V(q)` on
the bubbles of the same relative momenta is not that transform and is
not used. The lattice TOA and FLEX do not take `V`: their common
subtraction of the second Born from the two ladders fails with bonds,
the second order of the particle-particle ladder carrying the exchange
term of the second Born and the particle-hole one the direct term alone
(`lattice.md`, section 5).

### 6.1 The pair types

A pair of the cluster basis is a type and a cell: `tau = (a, b, r; s, t)`
is the pair of the spin-orbital `(a, s)` of the cell `X`, the first
member, and `(b, t)` of the cell `X + r`, the second member; its
relative vector is `d = r`. The types are the on-site pairs
`(a, a, 0; up, down)` of every site-orbital `a` and the pairs of the
bond types `(a, b, r; s, t)` for the two spins: in the particle-particle
channel in the order listed, in the particle-hole channel every pair
also in the reversed order, `(a, a, 0; down, up)` and `(b, a, -r; t, s)`,
as `PairBasis::bonded` builds them. The rung is diagonal, `U_a(t)` for
an on-site type and the coupling of the pair for the others. In a run
without a Zeeman field the momentum-space ladder of the particle-hole
channel solves the types whose first member carries the spin up alone and
closes the spin down on their flips (`kpoint-kanamori.md`, section 13);
the cluster basis and the general constructor keep both orientations.

A bond `(a, b, r, v)` of the lattice (`lattice.md`, section 3) joins
the pairs `(R, a) - (R + r, b)`, the real-space image of `V(q)`: for
two different site-orbitals also the pairs `(R, a) - (R - r, b)`, the
same pairs when `2 r = 0` (the coupling of the pair is then `2 v`); for
one site-orbital the same pairs, once (`v`), unless `2 r = 0` (twice).
Each unordered pair of spin-orbitals is one oriented type, in the
canonical orientation of `(a, b, r)` and its reverse `(b, a, -r)`. A
bond between one site-orbital and itself whose `r` and `-r` join the
same two cells (the nearest-neighbour bond of a ring of two sites) is
the exception: its two oriented instances are the same pair, the ladder
would count it twice, and `tpp` and `tph` reject it (the second Born,
which takes the vertex `V(q)` alone, does not).

### 6.2 The bubbles

With the relative vectors `d` of `tau` and `d'` of `tau'`, the two
Green's lines at `(1, 2)` in both bubbles of the particle-particle
channel and at `(1, 2)` and `(2, 1)` in the particle-hole one,

```math
Phi^{p p}_{tau tau'}(Q) = -i delta_{s s'} delta_{t t'} sum_k w_k G^{a a'}_{k s} G^{b b'}_{Q - k, t} e^{i (Q - k) . (d - d')}  +  i delta_{s t'} delta_{t s'} sum_k w_k G^{a b'}_{k s} G^{b a'}_{Q - k, t} e^{i Q . d} e^{-i k . (d + d')},
Phi^{p h}_{tau tau'}(Q) = -i delta_{s s'} delta_{t t'} sum_k w_k G^{a a'}_{k s} G^{b' b}_{k - Q, t} e^{i (k - Q) . (d' - d)},
```

the direct and the exchange product of the cluster bubble
`Phi_{[a b], [c e]}` (`vertex.md`, section 5), both present when the two
spin assignments hold at once; the other spin assignments vanish for a
spin-diagonal `G`. The phases are the offsets of the two lines of a
pair: without bonds (`d = d' = 0`) the bubbles of section 1 are
recovered. In the cell-periodic gauge the bonds carry the lattice
vector `r` alone, not the positions of the basis (`bond_vertex` is
`v_q` without them and the same for coincident positions).

### 6.3 The ladder

Per `Q`, the ladder is an `m x m` block over the `m` types,

```math
T_Q = Phi_Q - Phi_Q V T_Q,  W_Q = V T_Q V,
```

with the rung `V` on the diagonal, solved by the VIE2 and screened by
the functions of section 2. The channel `(q, sigma)` of sections 2 and
5 becomes the channel `Q` of the block of the types: the five bosonic
sets hold one `m x m` block per `Q`, the VIE2 workspace is sized by
`m`, and the k points run in parallel as before. The contractions of
one momentum sum with the same lines, sign and phase exponents are one
call of a pairwise kernel.

### 6.4 The self-energies

The external line `(X, a, sigma)` is a member of the pairs of the types
that contain it: the first member of its pair (`pi = 0`, the sign
`+1`) or the second (`pi = 1`, the sign `-1`); `b` and `b'` are the
partners of `p` and `q`, of one spin `t`. With the partner spins equal,

```math
Sigma^{a a'}_{k sigma}(1, 2) = i sum_{tau, tau'} sigma_p sigma_q sum_Q w_Q W_{tau tau'}(Q)(1, 2) e^{i Q . [(1 - pi_q) d' - (1 - pi_p) d]} e^{i k . [2 d' pi_q - 2 d pi_p - (d' - d)]} G^{b' b}_{Q - k, t}(2, 1),   (pp)
Sigma^{a a'}_{k sigma}(1, 2) = i sum_{tau, tau'} sum_Q w_Q W_{tau tau'}(Q)(1, 2) e^{i (k - Q) . (d - d')} G^{b b'}_{k - Q, t}(1, 2),   (ph)
```

the particle-hole external line being the particle of its pair. The
phases vanish with the bonds and the self-energies of section 3 are
recovered: a bond of zero amplitude gives the on-site ladder to the
rounding level.

### 6.5 The correspondence with the cluster

On the periodic rings of `N = 3, 4` sites with a nearest-neighbour
bond, on a fixed free Green's function and self-consistently on a
quench of `U` and `V`, and on two cells of two site-orbitals at the same
position, `G` and `Sigma` of the lattice second Born and of the two
ladders agree with the cluster approximations after the Fourier
transform to `1e-14` and better, component by component
(`tests/lattice_bonds.rs`); a bond of zero amplitude is the on-site
channel, and the conservation after a quench of `V` is that of the
cases R6 and R11 of `tests/lattice.rs`. The bond channels are exact in
the cell-periodic gauge for a basis of single-orbital sites: the phases
of `Core::cell_periodic_step` are built per site, the orbitals of one
site sharing theirs; the Hartree-Fock, the second Born and GW run on a
lattice with several orbitals per site (R16 of `tests/lattice.rs`,
decoupled orbitals), and a bond between the orbitals of one site is
validated by no test. The
Fock term of the Hartree-Fock (`lattice.md`, section 4) takes `V(q)`
with the positions of the basis, which is the real-space interaction
for coincident positions alone: a bond between two site-orbitals of a
split basis is validated by no test, and the momentum-space
Hartree-Fock does not agree with the cluster there.

## 7. The Zeeman field (V9)

The Zeeman field (`lattice.md`, section 1) enters the two spin blocks of
the one-particle Hamiltonian alone; the bubbles and the ladders are
solved per `(q, spin)` as before, with `G_{k up}` differing from
`G_{k down}`, and the equations of this document are unchanged. The
ladder in the pair basis of the particle-hole channel then takes every
type, both orientations of a pair: its folding (`kpoint-kanamori.md`,
section 13) needs the two spins to be equal and stands without a field
alone.
