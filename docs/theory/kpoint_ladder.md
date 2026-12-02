# The T-matrix approximations in momentum space (P11)

The particle-particle and particle-hole ladders of the lattice in
momentum space (`src/sigma/kpoint_ladder.rs`, `kpoint_tpp.rs`,
`kpoint_tph.rs`): the momentum labels of the two channels, the
equations, the correspondence with the real-space cluster ladders of
`tpp.md` and `tph.md` and the parallel loop. The on-site `U` alone is
treated (`U(q) = U`, the momentum-conserving approximation of PLAN.md
section 3); the ladder channel of a non-local `V(q)` is not delivered
and a lattice with a `V` term is rejected. The kernel conventions are
those of `lattice.md` and `vertex.md`.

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
made by `Core::cell_periodic_step` and `Sigma` is restored by
`Core::restore_step`), the grid weights `w_k` and the elementwise
products in the site-orbitals `a b` of a cell,

```math
Phi^{a b}_{q sigma}(1, 2) = -i sum_k w_k G^{a b}_{k sigma}(1, 2) G^{a b}_{q - k, -sigma}(1, 2),
Psi^{a b}_{q sigma}(1, 2) = -i sum_k w_k G^{a b}_{k sigma}(1, 2) G^{a b}_{k - q, -sigma}(2, 1).
```

`Phi` is the particle-particle (pair) bubble: the two lines at the same
orientation, the pair `(k, q - k)`. `Psi` is the particle-hole bubble:
the second line at the reversed arguments, the pair `(k, k - q)`, the
same polarization as the GW of `lattice.md` with the two spins kept
apart instead of averaged.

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
`s` is `+1` for the particle-particle channel and `-1` for the
particle-hole channel) and screened by `screen` (`W = U T U`, the
coupling at the two arguments), the same functions as the cluster
ladders. The Matsubara component by `vie2_mat`, the start-up block by
`vie2_start`, a propagation step by `vie2_timestep_ws` after a reset of
the workspace.

## 3. The self-energy

The self-energy of the spin `sigma` at the momentum `k` contracts the
screened ladder with the opposite-spin line at the momentum that
completes the pair:

```math
Sigma^{a b}_{k sigma}(1, 2) = i sum_q w_q W^{a b}_{q sigma}(1, 2) G^{a b}_{q - k, -sigma}(2, 1),   (pp)
Sigma^{a b}_{k sigma}(1, 2) = i sum_q w_q W^{a b}_{q sigma}(1, 2) G^{a b}_{k - q, -sigma}(1, 2),   (ph)
```

elementwise in the site-orbitals, as the cluster ladders: the
particle-particle self-energy reads the Green's line at the reversed
arguments (the closing line `G(t', t)` of `tpp.md`), the particle-hole
one at the same arguments. The instantaneous part is the Hartree-Fock
block of the on-site interaction, the one of the momentum-space
Hartree-Fock (`kpoint_hf.rs`), added to `h_eff` and recorded.

## 4. The correspondence with the cluster ladders

On a translation-invariant cluster with a uniform `U` (the periodic
ring of `N` sites) the matrices `Phi_{i j}`, `T_{i j}`, `W_{i j}` and
`Sigma_{i j}` of the cluster ladders are circulant in the site index,
and the Fourier transform

```math
G_{i j} = sum_k w_k e^{i k (R_j - R_i)} G_k,   w_k = 1 / N
```

turns the elementwise products of the cluster (`Phi_{i j} = -i G_{i j
sigma} G_{i j -sigma}` and `Sigma_{i j} = i W_{i j} G_{j -sigma, i
-sigma}`) into the momentum sums of sections 1 and 3 and the matrix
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

The channels `(q, sigma)` are independent: each holds its bubble, its
kernels, its solution and its screened ladder (five bosonic sets, one
block per `(q, sigma)`) and its own history, so the k points run in
parallel, one chunk per thread with its own VIE2 workspace of the
library (`threading.rs`), the bubble sum over `k` taken inside the
chunk that owns `q` and the self-energy sum over `q` inside the chunk
that owns `k`: the runs with `threads = 1` and `threads = 4` agree bit
for bit. The memory is five bosonic contours per `(q, sigma)`, the same
order as the GW of `lattice.md`, and the cost per step is the VIE2 of
every `(q, sigma)` and the `n_k^2` pairwise contractions of the bubbles
and of the self-energies.
