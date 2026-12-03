# The one-shot mode (P13)

The one-shot evaluation of any `SelfEnergy` implementation
(`src/driver/oneshot.rs`): the self-energy is evaluated once on the free
propagator and the Dyson equation is solved once for every component,
without the feedback of the self-consistent loops of `solve.rs`. The
mode is selected by `solver.mode = "one-shot"`; the default
`"self-consistent"` keeps the loops. The support matrix is that of the
self-consistent mode (`docs/acceptance/p13-cases.md`); the one-shot
result is generally not conserving, so no conservation law is checked.

## 1. The base point

The base point is the free propagator of the single-particle Hamiltonian
`h (t)`, `Sigma = 0`:

```math
[ i d_1 - h (t_1) ] G0 (1, 2) = delta (1, 2),
```

solved by the library in the three stages of the driver: the Matsubara
component by one `dyson_mat`, the start-up block `0..=k` by `from_mat_k`
and one `dyson_start`, and every step by `extrapolate_timestep` and one
`dyson_timestep_ws` (a step with `Sigma = 0` is solved exactly once: the
corrector of `solve.rs` has nothing to correct). `G0` is propagated to
the last step first and is the input of every entry of the approximation
afterwards; the output `G` and the two-time self-energy `Sigma` are
separate sets and are never read by the approximation.

## 2. The one-shot equations

With `Sigma [G0]` the self-energy functional of the approximation,

```math
G^M = ( [ i omega - h + mu - Sigma^M [ G0^M ] ] )^{-1},
```

one `dyson_mat`; the start-up block by `from_mat_k` and one
`dyson_start` with `Sigma [G0]` on the steps `0..=k`; the step `t` by
`extrapolate_timestep` and one `dyson_timestep_ws` with `Sigma [G0]`
at the step `t`, which is known because `G0` is complete. The
approximation reads `G0` only, so the auxiliary quantities of the
ladders (`W`, `T`, the screened phonon propagator `D`) are solved once
from the frozen `G0` as well, inside their entries. The instantaneous
part is added to a copy of `h` as in the self-consistent driver,
`h_eff (t) = h (t) + Sigma^{HF} [ G0 (t) ]`: evaluated at every step
from the frozen `G0`, without feedback, so it follows a drive of the
coupling. The Migdal field `g (t) x (t)` is formed with the density
and the displacement of the frozen `G0` in the same way.

No residual is checked: the equation of the output is linear in `G`
once `Sigma [G0]` is fixed, so the solve is its own residual. The log
reports the solves of the output, one `Iteration` event per component
(Matsubara, start, every step) and the `Predictor` events, and no
`Residual` event; the solves of `G0` are not reported.

## 3. The common perturbative orders

The one-shot result agrees with the self-consistent result of the same
approximation up to the order at which the feedback of the output sets
in. The output `G` and the two-time self-energy `Sigma` are compared
separately: the instantaneous part (the Hartree field, the Migdal mean
field) is evaluated on the free propagator in the one-shot mode, so the
first difference of `G` is the feedback of the density into it, while
the first difference of `Sigma` is the feedback into the correlation
part.

| Channel | `G`: the first difference | `Sigma`: the first difference |
|---|---|---|
| HF (on-site `U`, with `V`, Kanamori) | `U^2`: `Sigma^{HF} [ G0 ]` against `Sigma^{HF} [ G ]` with `G - G0` of the order `U` | - (no two-time self-energy) |
| 2B (on-site `U`, with `V`, Kanamori) | `U^2`: the Hartree field | `U^3`: `Sigma^{(2)} [ G0 ]` against `Sigma^{(2)} [ G ]` |
| GW, TPP, TPH | `U^2`: the Hartree field | `U^3`: the bosonic quantity solved once from `G0` (`W = V + O (U)`, `T = U + O (U^2)`) against the one solved from `G` |
| Migdal | `g^4`: the field `g x` of the free density against the self-consistent one | `g^4`: `i g^2 D0 G0` against `i g^2 D [ G ] G` |
| Hubbard-Holstein | `U^2`: the Hartree field | `U^3` and `U g^2`: the Hartree shift of the density enters the Migdal part |

The acceptance measures the local exponent of the Euclidean distance
of the two results under the halving of every coupling,
`log2 ( d (lambda / 2) / d (lambda / 4) )` at the small scale
`lambda = 0.1` of the cases (`docs/acceptance/p13-cases.md`): 2 for the
`G` of every channel with an instantaneous part, 3 for the `Sigma` of
the second-order channels, 4 for the `Sigma` of Migdal. The distance of
`G` of the Migdal channel is not asserted: its self-consistent
self-energy is evaluated on the propagated `G` and its one-shot
self-energy on the free `G0`, and the difference of the two truncation
errors, of the order `g^2 h^k`, lies below the feedback `g^4` at these
scales.

The one-shot mode of the HF channel is the time-dependent Hartree
theory with the free density; the one-shot 2B is the first iteration of
the self-consistent loop, the Born series of the self-energy truncated
at the second order with the free propagators in its lines. A base point
with the self-consistent Hartree field would raise the common order of
`G` to `U^2` for the second-order channels; it is not the convention of
this stage (PLAN.md, P13: the base point is the free propagator).

## 4. The bare Hubbard atom

The cluster of one site at half filling (`mu = 0`, no hopping): `h = 0`,
so `G0 = 1 / z` and the static Hartree term `U / 2` is the instantaneous
part alone. The second-order self-energy of the one-shot 2B is the
textbook `U^2 / ( 4 z )`:

```math
Sigma^{(2)} (z) = U^2 / ( 4 z ),
    Sigma^M (tau) = - U^2 / 8,
    Sigma^< (t, t') = i U^2 / 8,
    Sigma^> (t, t') = - i U^2 / 8,
    Sigma^R (t, t') = - i U^2 / 4 theta (t - t' ),
```

from `G0^M (tau) = - 1 / 2`, `G0^< = i / 2` and `G0^> = - i / 2` of the
free atom (the sign of the Matsubara component is that of the bubble
kernel of the library, `born2.md`; the retarded component follows the
convention of the library, `Sigma^R = theta ( Sigma^> - Sigma^< )`, with
the diagonal element included, `theta (0) = 1`). These are the direct
reference
values of the one-shot driver; the self-consistent 2B has no named
exact limit at finite `U` (the atom of `born2.md`), so the comparison
with the self-consistent result stays at the order `U^2` of section 3.
