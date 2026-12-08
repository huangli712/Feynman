# Cluster GW with explicit spin

The GW approximation of a real-space cluster with the on-site Hubbard
interaction and explicit spin, on the Kadanoff-Baym contour. The
conventions follow `hf.md` and `born2.md`: `K(t) = H_phys(t) - mu(t) N`,
the spin-orbital `a = (i, sigma)` at `2 i + sigma`, the cluster is one
dense block, and the signs and the factors of `i` are those of the
library's `bubble1` and `bubble2`.

## 1. The vertex with explicit spin

The density vertex of the on-site Hubbard interaction in the spin-orbital
basis is the `d x d` matrix

```math
V_{a b}(t) = U_i(t) \delta_{i j} \delta_{\sigma, -\sigma'},
    a = (i, \sigma), b = (j, \sigma'),
```

which connects an up density with a down density on the same site and
vanishes between equal spins. It is a dense matrix of the block for the
code (`vertex` per time step), so that a non-local `V_ij` (P7) enters by
filling the off-diagonal entries. The bare interaction between two equal
spins is zero; the Hartree term is the only instantaneous self-energy,
`Sigma^H_{a a} = U_i n_{i, -\sigma}`, folded into `h_eff` as in `hf.md`
(the Fock term of `V` vanishes with `V_{\sigma \sigma} = 0`).

## 2. The polarization and the susceptibility

The polarization of the density channel is the pairwise bubble

```math
P_{a b}(t, t') = -i G_{a b}(t, t') G_{b a}(t', t),
```

one bubble1 contraction per element (`b1 = b`, `b2 = a`: the partner line
`G_{b a}(t', t)`), with no spin sum and no matrix product. The
susceptibility resums the bubble chain with the vertex at both ends of
every insertion,

```math
chi = P + P V chi,
    chi(t, t') = P(t, t') + \int_C ds\, P(t, s) V(s) chi(s, t'),
```

where `V(s)` multiplies on the right at the inner time `s`. Every
insertion of `V` flips the spin: in the spin blocks of the dense basis

```math
P = \begin{pmatrix} P^\uparrow & 0 \\ 0 & P^\downarrow \end{pmatrix},
    \qquad
V = \begin{pmatrix} 0 & U \\ U & 0 \end{pmatrix},
```

so `chi` alternates between a spin-diagonal part (`P`, `P V P V P`,
...) and a spin-off-diagonal part (`P V P`, `P V P V P V P`, ...).

## 3. The screened interaction and the self-energy

The dynamical screened interaction is

```math
\delta W = V chi V
    = V P V + V P V P V + V P V P V P V + \cdots
```

and the self-energy is the pairwise contraction

```math
\Sigma^{GW}_{a b}(t, t') = i G_{a b}(t, t') \delta W_{a b}(t, t'),
```

(one bubble2 contraction per element, the same `(a, b)` element of
`G` and of `\delta W`). The bare interaction does not enter `\delta W`:
the Hartree term is in `h_eff` and the Fock term vanishes.

*Spin selection.* `G` is spin-diagonal for a spin-diagonal input, and
the pairwise contraction of a spin-diagonal line `(a, b)` takes the
spin-diagonal part of `\delta W` only. That part is the sum of the
even-order terms `V (P V)^{2m} ...`: it starts at `U^2` (`V P V`) and has
no `U^3` term; the odd-order terms (`V P V P V`, ...) are
spin-off-diagonal and drop out. This is the difference from the
spin-summed convention of the library's `chain_gw` (there `U` acts as
spin-independent and `P` carries no spin structure, so `\delta W` has a
`U^3` term); the two agree at order `U^2` only.

## 4. Weak-coupling expansion at a fixed input

With a fixed spin-diagonal `G` (no self-consistency) and a pure on-site
`U`:

```math
\Sigma^{GW} = i G\, V P V + O(U^4)
    = U_i U_j\, G_{a b}(t, t')\, G_{a b}(t, t')\, G_{b' a'}(t', t) + O(U^4),
```

with `a' = (i, -\sigma)`, `b' = (j, -\sigma)`: the `U^2` coefficient is
the second Born self-energy of `born2.md`, and the `U^3` coefficient
vanishes. The exact self-energy has a `U^3` term (the second-order vertex
correction), which GW misses; the T-matrix approximations of P6 recover
it.

## 5. Discrete equations: the library's VIE2

The library solves `X + F * X = Q` (`vie2_mat`, `vie2_start`,
`vie2_timestep_ws`) with the hermitian-conjugate partner `F^{cc}` of the
kernel for the right-action form `X + X * F^{cc} = Q`. The mapping of the
susceptibility equation is

```math
F(t, t') = -P(t, t') V(t'),  \qquad
F^{cc}(t, t') = -V(t) P(t, t'),  \qquad  Q = P:
```

the vertex multiplies on the right at the second argument of a block and
on the left at the first argument. In the stored blocks: `V(t')` at the
column time of the retarded row `(t, t')`, `V(t)` at the column time of
the lesser column `(t', t)`, `V(0)` at the Matsubara end of the lmix row
and of the Matsubara component, and the vertex at the row time on the
left. `F^{cc}` is the adjoint partner of `F` when `V` is Hermitian and
`P(t', t) = -P(t, t')^\dagger`, which the solver assumes.

Per entry of the approximation:

* `MATSUBARA`: `P`, `F`, `F^{cc}` on the Matsubara component;
  `vie2_mat` (Fixpoint, `nfixpoint = 6` as in `chain`); `\delta W = V chi V`
  and `\Sigma = i G \delta W` on the component.
* the start-up steps `0..=k`: `P`, `F`, `F^{cc}` on every step first,
  then one `vie2_start`, then `\delta W` and `\Sigma` per step.
* a propagation step: `P`, `F`, `F^{cc}` on the step, one
  `vie2_timestep_ws`, then `\delta W` and `\Sigma` on the step.

`\delta W = V chi V` is two matrix products per stored block with the
vertex at the two arguments of the block, as for `F` and `F^{cc}`; the
kernels of `crate::kernels` do the pairwise contractions (`bubble1` with
the weight `-1` for `P`, `bubble2` for `\Sigma`) and the clearing of the
steps. For a time-dependent `U` the vertex at the second argument
differs from the one at the first argument in the retarded row and in
the lmix row; the library's `chain` example multiplies the whole step by
the vertex of the row time, which is the same only for a constant `U`.

## 6. Observables and conservation

As in `hf.md` and `born2.md`: the kinetic and potential energies from
`G` and the full `\Sigma` (Hartree included through `h_eff`), the
density from the Matsubara component at `tau = 0`, the conservation of
`N(t)` and of the energy after a quench as diagnostics of the
discretization.

## 7. Implementation notes

`src/sigma/gw.rs`: `GW` implements `SelfEnergy` through the vertex matrix
of `vertex.md` (the on-site `U` and the non-local `V_ij`); the workspace
holds the vertex per step (`Vec<DenseMat>`), the bosonic blocks `P`, `F`,
`F^{cc}`, `chi`, `\delta W` of the block size, and the `Vie2Workspace` of
the library; the Hartree block is recorded as in `born2.rs`. The peak
memory of a run is reported in the acceptance material (`PLAN.md`, 6.4).

## 8. The Zeeman field (V9)

The equations of sections 1 to 3 are matrix equations on the
spin-orbitals and hold spin-resolved: with a Zeeman field (`hf.md`,
section 1) `P_up` differs from `P_down` and the spin-flip vertex of the
on-site `U` acts as written; the weak-coupling statements of section 4
hold for the site-spin densities (Z5 of `tests/zeeman.rs`: the error
against the exact diagonalization starts at `U^3`), and zero coupling is
the free propagation (Z3).
