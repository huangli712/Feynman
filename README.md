# Feynman

Nonequilibrium many-body perturbation theory on the Kadanoff-Baym contour,
written in Rust on top of the numerical kernels of
[KadanoffBaym](https://github.com/huangli712/KadanoffBaym): two-time Green's functions solved
self-consistently (or in a one-shot mode) for clusters and lattices, with
conservation laws, exact diagonalization and numerical golden standards as
the acceptance evidence.

| Model | Representation | Approximations (`approximation` key) |
|---|---|---|
| Hubbard cluster (`[cluster]`) | dense real-space block, explicit spins | `hf`, `2b`, `gw`, `tpp`, `tph`, all with the non-local bonds `v` (the ladders in the pair basis); `flex` and `toa`, the on-site `U` alone, since V10b also with several orbitals per site (`docs/theory/flex.md`, section 12) |
| Kanamori cluster (`[kanamori]`) | dense block, explicit spins and orbitals | `hf`, `2b` (density-density, spin-flip and pair-hopping terms), `gw`, `tpp`, `tph` (`gw` and `tph` screen the density part of the vertex, `tpp` the full vertex), `tph-full` (the particle-hole ladder of the full antisymmetrized vertex alone, one of the two channels of `toa` and `flex`), `toa`, `flex` (the second Born with the two third-order chains of the particle-particle and particle-hole ladders of the full vertex, `docs/theory/kanamori-third-order.md`) |
| Lattice (`[lattice]`) | momentum space, one block per k point and spin | `hf`, `2b`, `gw`, `tpp`, `tph`, all with the non-local bonds `v` (the ladders in the pair basis, `docs/theory/kpoint_ladder.md`, section 6) and with the Kanamori lists `up`, `j`, `jp` of a site with several orbitals (the on-site Kanamori vertex of the cell at every k point, `tpp` screening the whole vertex; `docs/theory/kpoint-kanamori.md`, since V24 of the v5 plan); `toa` and `flex`, the on-site `U` alone, a basis of several sites and several orbitals per site |
| Holstein lattice (`[holstein]`) | momentum space plus one bosonic mode per q point | `migdal` |
| Hubbard-Holstein lattice (`[hubbard-holstein]`) | as above | `2b+migdal` (second Born for `U` and the bonds `v`, Migdal for the phonons), `2b+migdal+cross` (plus the cross diagram of the order `U g^2`, with its exchange diagram for a bond `v` of a site-orbital to itself); since V25 of the v5 plan the same two combinations with GW, the particle-particle ladder or the particle-hole ladder in place of the second Born: `gw+migdal`, `tpp+migdal`, `tph+migdal` and each with `+cross` (`docs/theory/migdal.md`, section 9) |

Every approximation is documented in `docs/theory/` (equations, index
conventions, `i` factors) and validated in `docs/acceptance/` (case tables
with the measured numbers and the frozen thresholds).

An approximation that takes the on-site `U` alone (`toa` and `flex`) is
rejected by the configuration when the table carries a non-local `v` bond
(the list of bonds counts, a bond of value zero included, also when it
comes from a preset): the diagnostic names the line of `v`. On the
lattice, `tpp` and `tph` also reject a bond between a site-orbital and
itself whose cell vector and its reverse join the same two cells (the
nearest-neighbour bond of a ring of two sites has no pair basis);
`hf`, `gw`, `2b`, `tpp` and `tph` take the bonds. `2b+migdal`, `gw+migdal`,
`tpp+migdal` and `tph+migdal` take every bond their electronic
approximation takes (the two ladders refuse the bond of the ring of two
sites, as `tpp` and `tph` do); every name with `+cross` takes a bond of a
site-orbital to itself, with the exchange term and the ring of its
polarization (`docs/theory/migdal.md`, section 4.2), and rejects a bond
between two site-orbitals. `migdal` is rejected
with a non-zero `u` or `v` of `[holstein]`. The Kanamori lists of
`[lattice]` are refused for `toa` and `flex` (the diagnostic names the
line of `up`), together with a bond `v`, on the phonon tables, and with
`double_occupancy_total`; a cell with the lists must fit a cluster (`24`
spin-orbitals). Lists at zero are inert: the lattice is then
density-density. These are configuration
errors (exit code 1); the constructors keep their own checks for the
library API.

## Relation to KadanoffBaym and NESSi

Feynman calls the library [KadanoffBaym](../KadanoffBaym) for everything
numerical: the contour storage (`ContourGreen`, `TimeFunction`), the
Dyson and VIE2 solvers of the Matsubara component, the start-up block and the
time steps, the convolutions, the differentiation and integration weights and
the text format of the Green's functions. KadanoffBaym ports the algorithms
of the C++ library NESSi; in particular the start-up convention of the lesser
convolution (the diagonal block of the start-up block taken as the adjoint)
is inherited from NESSi 2.0, and Feynman's residuals are built from the same
partial kernels (see `docs/theory/` and the remarks in
`KadanoffBaym/src/convolution`).

Feynman adds what the library leaves to its examples: the typed TOML
configuration and the command line, the driver (the Matsubara, start-up and
propagation loops with residual checks, Anderson acceleration and the one-shot
mode), the approximations in their explicit-spin form (clusters) and in
momentum space (lattices), the Kanamori and electron-phonon vertices, the
observables (densities, energies and their conservation diagnostics, bond
and total currents, phonon observables, the time-resolved spectral
function, the optical conductivity at the RPA level and its conserving
response by finite differences of a probe of the vector potential), an
exact-diagonalization reference module, and the acceptance
suite (conservation laws, analytic limits, exact diagonalization at zero
coupling, golden standards, thread equivalence).

`scripts/` holds the report-only comparisons with the examples of
KadanoffBaym (`chain_2b`, `chain_gw`, `chain_tpp`, `gw`), the
momentum-space benchmark `lattice-bench` and the cross-check of the
exact diagonalization against nQIST; `docs/acceptance/kb-comparison.md`
collects the outcome. The five scripts without nQIST form a workspace of
their own (`scripts/Cargo.toml`; `cargo check --workspace` inside
`scripts/`) and share the helpers of `tests/util`; the root package
excludes `scripts/`.

## Build

KadanoffBaym is a path dependency at `../KadanoffBaym`; the versions used
for the acceptance are recorded in `docs/acceptance/`.

```sh
cargo build --release            # the binary target/release/feynman
cargo test                       # the quick profile (the debug profile, opt-level = 3)
FEYNMAN_TEST_PROFILE=release cargo test --release   # the release profile
cargo doc --no-deps              # the rustdoc of the library
```

The four gates of every stage are `cargo fmt --check`,
`cargo clippy --all-targets -- -D warnings`, the quick test suite and the
release test suite.

## The binary

```
feynman <cluster|lattice|holstein|hubbard-holstein|kanamori> <config.toml>
        [--profile quick|release] [--threads N] [--output-dir DIR]
        [--memory-budget GiB] [--dry-run] [--diagnostics]
```

The binary prints the summary of the effective configuration (appendix C.6 of
`PLAN.md`: the model, the preset, the approximation, the solver settings and
the output directory) and flushes it before the run starts, so the summary is
on stdout also when the run fails; then it runs the configuration and prints
the report of the run; the tables go to `output.dir`. `--dry-run` stops after
the summary. The residual events of the driver go to stderr, one line per
accepted stage. `--opt=value` is the same as `--opt value`; `--help` (`-h`)
prints the usage and `--version` (`-V`) the version, both with exit code 0.
The other exit codes are `1` (a configuration error), `2` (a usage error), `3`
(a failed run) and `4` (an output that cannot be written): a standard output
that is closed early (`| head -1`) ends the program with `could not write to
stdout` and the code `4`, not with a panic (since V34 of the v5 plan).

With `--diagnostics` every event of the driver goes to stderr (the
iterations, the predictor of every step, the residuals), among them the
equation residual `dyson_residual(Rows::Step(n))` of every tenth propagation
step and of the last one; it costs about `O(nt^3 / 10)` on top of the run. The
report then carries the wall-clock seconds of the three stages and the
iteration counts of the solve (`run.time_*`, `run.iter_*`). Without the
option the output is the same as before.

The summary ends with the estimate of the peak memory of the run, in GB
(`1e9` bytes): `memory.payload` (the two-time objects alive at the peak),
`memory.workspaces` (the solver workspaces), `memory.estimated_peak` (their
sum and the process itself) and `memory.budget`. The budget is the option
`--memory-budget` in GiB, or else the memory available on the machine
(`MemAvailable` of `/proc/meminfo`); where neither is known the line
`memory.budget` is missing and nothing is checked. An estimate above the
budget prints one warning on stderr before the run and never stops it, so
a dry run tells whether a configuration fits:

```
$ feynman lattice configs/lattice-gw.toml --dry-run --profile release --memory-budget 0.1
...
memory.payload = 0.111247872
memory.workspaces = 0.001257408
memory.estimated_peak = 0.11700528
memory.budget = 0.1073741824
warning: the run is estimated to keep 0.11700528 GB at its peak, above the memory budget of 0.1073741824 GB
```

A run that resolves the interaction energy by channel
(`double_occupancy_total` with a bond, `docs/theory/channels.md`) keeps the
tagged self-energies besides: two sets with the layout of `G` on a lattice
table, four contours on a cluster table, with the buffers and the lines of the
tagged screened interactions counted in `memory.payload`; `hf` resolves its
channel without any (`docs/acceptance/v5-index.md`, section 13). On the
Hubbard-Holstein table the four names with `+cross` keep the tagged
objects of the cross diagram besides (its self-energy with the on-site
vertex and its ring), counted in `memory.payload` likewise
(`docs/theory/channels.md`, section 4; `docs/acceptance/v5-index.md`,
section 20).

A run whose list of observables asks for `two_particle` or `equal_time`
keeps the blocks the approximation builds at its first call besides:
counted in `memory.payload` on a lattice table (three sets under `gw`, one
under the ladders, two under `toa`, five under `flex`; on a phonon table
those of its electronic part alone, for a selection that names a channel);
a cluster hands out its blocks as stored and nothing is added
(`docs/acceptance/v5-index.md`, section 18).

Exit codes: 0 success, 1 configuration error (diagnostics with the key path
and the line), 2 usage error, 3 a failed run (the driver did not converge,
a residual above `residual_tol`, or an output that could not be written). A
failed run leaves `failure.txt` and the Green's blocks of `[output] blocks`
in the output directory (see Output files).

The report lines are

```
run.n_matsubara = <N^M>        # equilibrium particle number, per cell on a lattice
run.n_initial = <N(0)>         # particle number of the first step of the real axis
run.drift_n = <|dN|/N>         # max_t |N(t) - N^M| / N^M (absolute when N^M <= 0)
run.drift_e = <|dE|/N>         # max_t |E_tot(t) - E_tot(0)| / N^M
run.drift_sz = <|dS^z|/N>       # max_t |S^z(t) - S^z(0)| / N^M with S^z = (N_up - N_down) / 2 (per cell on a lattice): a residual under every drive and field (docs/theory/lattice.md, section 10)
run.fdt_failed = <probe steps> # only when the FDT fit of a probe step has no solution
run.drude_estimate = <t> <axis> <eta> <value> <half>   # only with drude = true of optical_conductivity, one line per probe step
                                 #   and axis: the unverified Drude estimate of the time grid at eta = 1 / (T h) and at its half
run.optical_probe_solves = <n>  # only with response = "conserving" of optical_conductivity and probe solves: two per source step and axis
run.time_matsubara = <s>       # only with --diagnostics: the wall-clock seconds of the
run.time_start = <s>           #   three stages, then the iteration counts
run.time_propagate = <s>       #   of the solve
run.iter_matsubara = <n>
run.iter_start = <n>
run.iter_step_max = <n>
run.iter_step_mean = <mean>
run.file = <name>              # one line per file written, summary.txt first
```

The drifts are diagnostics of the conservation: they are meaningful for a run
without a drive and without a field (the energy) or without a change of the
particle number (the quench examples below keep `N`), and they are large by
design in the one-shot mode.

## Configuration

The configuration is a TOML subset (no multi-line arrays, no quoted keys;
an array mixes integer and float literals, `u = [0.0, 1]` is read as
`[0.0, 1.0]`, while a float literal in an integer field is reported);
appendix C of `PLAN.md` is the reference. The essentials:

```toml
[cluster]                      # the model table of the subcommand
approximation = "gw"           # the names of the table, see the table above
sites = 2
hopping = [{ i = 0, j = 1, t = 1.0 }]
u = [0.0, 0.0]
mu = 1.0

[[cluster.drive]]              # U: 0 -> 2 at t = 0
target = "u.0"
v1 = 2.0
t0 = 0.0

[solver]
nt = 200                       # real-time steps, >= order
ntau = 200                     # Matsubara steps, even, >= max(4, order)
tmax = 10.0
beta = 10.0
order = 5                      # 1..5
# optional: threads, method, mode, base, the tolerances and the mixing, appendix C.2

[output]
dir = "out/run"
blocks = [0]                   # optional: the k point 0 as g_k0_s{spin}.txt, the library format
elements = [{ k = 0, spin = 0, i = 0, j = 0 }]   # optional: four tables of the element
sigma_blocks = [0]             # optional: the self-energy block as sigma_k0_s{spin}.txt
sigma_elements = [{ k = 0, spin = 0, i = 0, j = 0 }]   # optional: its four tables

[profile.release.solver]       # optional presets: --profile quick or release
nt = 200
ntau = 200
```

Base file, then the selected preset (`quick` by default when the file defines
it), then `--threads` and `--output-dir`. A preset is checked on its own keys
and their types (an unknown key of a preset that is not selected is an error
too); the lengths of its lists, the indices of its terms and its drive targets
are checked on the merged configuration when the preset is selected, so a
preset may override the lists of a table of several site-orbitals (since V34
of the v5 plan). `[solver] mode = "one-shot"`
evaluates the self-energy once on a base point: the free propagator, or
the self-consistent solution of another approximation of the model table,
named by `base` (`base = "gw"`, `base = "hf"`, ...; the report prints
`solver.base`; `docs/theory/oneshot.md`, section 1.1). The `shape` of a
drive is `step` (the default), `linear` or `sin2` (ramps to `v1`), or
`pulse` and `periodic`: a `sin^2` envelope between `t0` and `t1` that
returns to the initial value, which `periodic` repeats with the period
`t1 - t0`; `table` takes `table = [s0, s1, ...]`, the envelope sampled on
`[t0, t1]` and interpolated linearly, the last sample after `t1`. A hopping
of the cluster may carry a key vector `r`, and the optional
`[cluster.field]` table (the keys `e0`, `omega`, `t0`, `width` of
`[lattice.field]`) drives the cluster by the Peierls pulse: the element
`h_ij` of the hopping `(i, j)` whose `r` points from the site `i` to the
site `j` carries `t exp(-i A . r)` with `A = -int E dt`, and `h_ji` the
conjugate (`docs/theory/lattice.md`, section 8). Both field tables take
`axis` (a Cartesian direction, the first axis by default) and `table =
[{ t = .., e = .. }, ...]` (samples of `E(t)`, interpolated linearly and
zero outside; the four pulse keys are then not needed); the current
tables keep the first axis, the optical conductivity observes the axes of
its own key `axis` (Output files).

`[holstein]` and `[hubbard-holstein]` drive the phonon frequency by the
targets `omega` (every q point) and `omega.i`: `Omega_q (t) = Omega_{-q}
(t) > 0` at every time, the initial state included, so `omega.i` needs
`omega.j` of the q point `-q` alike unless the q point is self-inverse (a
configuration error otherwise). A driven frequency takes the
time-dependent path: the free phonon propagator from the classical
propagator of the oscillator, the coherent displacement from the full
source, the phonon energy and number at the frequency of the step
(`docs/theory/migdal.md`, section 3.1); a constant frequency keeps the
closed forms and the golden standards are unchanged.

`[kanamori]` takes `up_pair = [{ a, b, up }]` and `j_pair = [{ a, b, j }]`:
a pair of site-orbitals `a < b` of one site gets its own `U'` and `J`
instead of the averages of the two orbitals (constant in time;
`docs/theory/kanamori.md`, section 1). The pair hopping has its own
coupling `J'`: the list `jp` per site-orbital (default `j`), the drive
target `jp.i`, and `jp_pair = [{ a, b, jp }]` for a listed pair (default
the `J` of the pair).

`[lattice]` takes the same lists when a site carries several orbitals
(since V24 of the v5 plan): `up`, `j` and `jp`, one value per
site-orbital of the cell (`jp` defaulting to `j`), the listed pairs
`up_pair`, `j_pair` and `jp_pair` of two orbitals of one site, and the
drive targets `up.i`, `j.i` and `jp.i`. The interaction of one cell is
the on-site Kanamori vertex at every k point (`docs/theory/kpoint-kanamori.md`):
`hf`, `2b`, `gw`, `tpp` and `tph` take it, each equal to its Kanamori
cluster approximation on the real-space lattice of the same geometry
(`docs/acceptance/v5-index.md`, section 14). At `J = J' = 0` the lists
are the inter-orbital bond `v = U' / 2`; the lists and the bonds `v` are
not used together.

Every model table takes a Zeeman field: `zeeman = [h_0, …]` on `[cluster]`
and `[kanamori]` (one entry per site-orbital), a constant `zeeman = h` or
the list on `[lattice]`, `[holstein]` and `[hubbard-holstein]` (one entry
per site-orbital of the cell). The field shifts the on-site energy of
spin 0 by `- h_i (t)` and of spin 1 by `+ h_i (t)`, so a positive field
polarizes spin 0; it is part of the one-particle Hamiltonian, the
solver's and the physical one alike. The drive targets are `zeeman.i` on
`[cluster]` and `[kanamori]`, and `zeeman` (the bare field, every
site-orbital) or `zeeman.i` on the lattice tables, under the rules of
`g` and `omega` (`docs/theory/hf.md`, section 1). Every approximation is
spin-resolved: `spin_density.txt`, `momentum_density.txt`, the cluster
`matsubara_spectrum.txt`, the cluster `quasiparticle.txt` and the
`self_energy.txt` of every table carry the two spins apart
(`docs/acceptance/v4-contracts.md`, section 8).

The Matsubara solver of the Dyson equation is `solver.method`: `fixpoint`
(the default), `cg` or `fourier`. The last two solvers of the library are
accurate to first order in the Matsubara step only (on the free dimer at
`ntau = 64`: `1.1e-3` and `3.8e-4` against the exact equilibrium Green's
function, the fixed-point solver `1.4e-12`), and with `cg` the Matsubara
loop of the GW dimer at `ntau = 32` stagnates at `4.6e-9` (exit code 3).
The auxiliary equations of GW, of the ladders and of Migdal always take
the fixed-point solver, in solves of `12`, `24`, `48` and `96`
preconditioned corrections until the residual meets `residual_tol`; a
run whose auxiliary solve does not converge stops with the code 3 and
names the quantity. The start-up loop stalls at its rounding floor,
`1.7e-13` to `3e-13`, on fine Matsubara grids (`ntau = 256` with
`fourier`, `512` with `fixpoint` on the dimer quench under the second
Born). The default `start_tol` (`1e-10`) lies far above it; a run with
`start_tol` at or below the floor stops with the code 3 and its
diagnostic: raise `start_tol` there.

`residual_stride` (default `1`) sets the cadence of the nonlinear residual
check of the propagation: every `n`-th step from the first propagation
step, no step with `0`. The Matsubara stage and the start-up block are
always checked; a step the stride skips is not validated.

`step_anderson` (default `0`) keeps `n` iterations of the Anderson
acceleration in the corrector loop of every propagation step, on the
basis of the linear mixing `step_mix`. It pays when `step_mix < 1` (the
dimer under GW at `step_mix = 0.5`: `23` corrector iterations in the
slowest step without, `7` with `step_anderson = 3`) and changes nothing
at `step_mix = 1`, where the plain corrector converges in `4` to `6`
iterations.

### Observables

The optional `[observables]` table enables the v2 and v4 observables; nothing is
enabled without it, and the standard files are unchanged:

```toml
[observables]
list = ["spin_density", "ldos", "tr_arpes", "matsubara_spectrum", "two_particle"]

[observables.ldos]               # the Wigner parameters of a spectroscopic observable
t = [10, 20]                     # the probe steps (window <= t <= nt - window): one value or an array for ldos and quasiparticle, an array for the other observables
window = 8                       # the half-length of the window
nfft = 64                        # the even padded length of the transform
omega_max = 8.0                  # optional cutoff of the output
window_shape = "hann"            # hann (the default), blackman or rect

[observables.matsubara_spectrum] # the Pade spectrum of the Matsubara component: no probe step and no window
omega_max = 8.0                  # required: the output covers - omega_max ..= omega_max
n_omega = 400                    # the number of output frequencies (400 by default)

[observables.tr_arpes]
t = [5, 10]                      # an array for fdt_temperature, tr_arpes, dos_t, optical_conductivity, phonon_spectrum, self_energy, tr_pes, two_particle
window = 4
nfft = 64
k = [0, 5, 10, 15]               # the k points of tr_arpes, self_energy, tr_pes and matsubara_spectrum (every k point when absent)
orbs = [0]                       # the site-orbitals of tr_arpes, self_energy, tr_pes and quasiparticle (every one when absent)

[observables.optical_conductivity] # the Wigner parameters of the optical conductivity and, in addition,
axis = [0, 1]                   # the observed Cartesian axes: an integer or an array, the first axis alone when absent on a lattice; required on a cluster or a Kanamori table, whose hoppings carry r
# drude = true                 # optional: the report carries the unverified Drude estimate of the time grid (run.drude_estimate), false by default
# response = "conserving"      # optional: the conserving response of the solved approximation by finite differences of a probe of the
                               #   vector potential (docs/theory/optical.md, section 12); "bubble" by default; self-consistent mode only,
                               #   without drude = true, and t >= window + order + 1
# eps = 1e-3                   # the amplitude of the step of the probe, with response = "conserving" alone

[observables.two_particle]      # the Wigner spectra of the auxiliary two-time blocks of the approximation
t = [10]
window = 8
nfft = 64
quantity = ["chi", "screened"]  # chi alone when absent
channel = ["pp", "ph"]          # required for an electronic table: gw, pp, ph, charge, spin as the approximation keeps them; absent for the phonon polarization; on hubbard-holstein a channel selects the two-particle blocks of the electronic part (gw+migdal, tpp+migdal, tph+migdal)
# q = [0, 1]                     # the q points of a lattice (every one when absent)
# elements = [{ i = 0, j = 1 }]  # the elements of a block (every diagonal one when absent)

[observables.equal_time]        # the equal-time correlations of the same blocks: no Wigner parameter, the quantity chi alone
channel = ["gw"]                # the selection keys of two_particle (channel, q, elements)
```

| name | file | columns | content |
|---|---|---|---|
| `spin_density` | `spin_density.txt` | `t site orb spin n` (cluster), `t spin n` (lattice-type) | the spin-resolved density of a site-orbital or of the cell |
| `double_occupancy` | `double_occupancy.txt` | `t site orb d` (cluster), `t d` (lattice-type) | the determinant of the `2 x 2` spin block of the density matrix: the Wick double occupancy, the Hartree-Fock value and the one of a free trajectory, not the one of a correlated trajectory |
| `double_occupancy_total` | `double_occupancy_total.txt` | `t d_U` | the total double occupancy of a correlated trajectory, `sum_i < n_iup n_idown >`: a row for every step with a uniform, non-zero on-site `U` alone, without a Kanamori coupling (the lists of `[lattice]` included since V24 of the v5 plan): on the cluster and lattice tables, bonds `v` included (without a bond `d_U = e_pot / U (t)`, with a bond the Hubbard channel of the interaction energy, `docs/theory/channels.md`; since V20b of the v5 plan), and on the Hubbard-Holstein table under every name, a self-bond included (with `+cross` the channel of the cross diagram joins the one of the electronic part, `docs/theory/channels.md`, section 4; since V20b and V29 of the v5 plan); no file when there is none; the report prints `run.double_occupancy_total_rows` |
| `momentum_density` | `momentum_density.txt` | `t k spin n` | the occupation of every k point |
| `continuity` | `continuity.txt` | `t site residual` | the residual of the continuity equation (clusters) |
| `ldos` | `ldos.txt` | `t omega site orb A` (cluster), `t omega orb A` (lattice-type) | the local spectral function at every probe step |
| `quasiparticle` | `quasiparticle.txt` | `t k orb spin Z ReSigma ImSigma` (a lattice-type model, one row per k point, site-orbital and spin; `orbs` selects the site-orbitals), `t site spin eps height Z ReSigma ImSigma` (a cluster, one row per site-orbital and spin) | the weight and the self-energy at the spectral peak of a block, or at the peak of the local spectrum of a site-orbital and spin; the self-energy carries its instantaneous block (the Hartree-Fock block, the phonon field `g x` included), `Z` comes from the frequency derivative of the two-time part; the peak is searched within `omega_max` |
| `fdt_temperature` | `fdt.txt`, `fdt_peaks.txt` | `t T_eff mu n_fit`, `t eps height occupation` | the effective temperature through the FDT, and the peaks of the spectra it is fitted over |
| `tr_arpes`, `dos_t` | `tr_arpes.txt`, `dos_t.txt` | `t k orb omega A`, `t omega A` | the time-resolved spectral function per k point and site-orbital (the spin sum; `orbs` selects the site-orbitals) and the time-resolved density of states (the trace of the spectrum, several orbitals per site included, every model; since V34 of the v5 plan `dos_t` is the only name of the trace: `dos` is rejected with a diagnostic that names `dos_t`, whose `t` is an array) |
| `self_energy` | `self_energy.txt` | `t k orb spin omega ReSigma ImSigma` (a lattice-type model), `t site orb spin omega ReSigma ImSigma` (a cluster, Kanamori included: `k` is refused there) | the retarded self-energy per k point or site-orbital, and spin: the instantaneous block (the Hartree-Fock block, the phonon field `g x` included) and the Wigner transform of the two-time part (several orbitals per site included, every model; `k` and `orbs` select as for `tr_arpes`) |
| `tr_pes` | `tr_pes.txt` | `t k orb omega I` (a lattice-type model), `t site orb omega I` (a cluster, Kanamori included: `k` is refused there) | the photoemission intensity per k point or site-orbital: the probe-weighted correlation function of the lesser component with the Hann probe envelope of the window, whose frequency integral is the probe-weighted mean of `n_k (t)` (several orbitals per site included, every model; `nfft >= 4 window + 2`, the frequency axis `2 pi k / (nfft h)`) |
| `phonon_occupation`, `phonon_spectrum`, `phonon_fluctuation` | `phonon_occupation.txt`, `phonon_spectrum.txt`, `phonon_fluctuation.txt` | `t q n_ph`, `t q omega A` (every probe step), `t q x2 p2` | the phonon number per mode, the phonon spectral function and the second moments of every mode (Holstein, Hubbard-Holstein) |
| `energy_terms` | `kinetic_site.txt` or `kinetic_k.txt`, `energy_split.txt` | `t site e_kin` (cluster), `t k e_kin` (lattice-type), `t e_h e_corr` | the kinetic energy per site (the terms of a bond split between its two ends) or per k point, and the potential energy split into its Hartree-Fock part `1/2 Re Tr[Sigma^HF rho]` and the correlation part (every model but Holstein) |
| `optical_conductivity` | `optical_conductivity.txt` | `t axis omega ReSigma ImSigma` | the optical conductivity at the RPA level: the Kubo bubble of the paramagnetic current and the diamagnetic term, no vertex correction, or with `response = "conserving"` the conserving response of the solved approximation by finite differences of a probe of the vector potential (`docs/theory/optical.md` section 12; every table, the phonon tables included (`docs/theory/optical.md` section 12.5); written after every other file); one block of rows per axis of `axis` at every probe step; a lattice-type model (several orbitals per site included, the first axis by default) or a cluster or Kanamori table (`axis` required, the hoppings carry `r`: the real-space kernel, `docs/theory/optical.md` section 10); the Drude row for the stationary free lattice with decoupled bands alone, and `drude = true` adds the unverified estimate `run.drude_estimate` |
| `matsubara_spectrum` | `matsubara_spectrum.txt` | `site orb spin omega A` (cluster), `k orb omega A` (lattice-type) | the equilibrium spectral function of the Matsubara component by Pade continuation: `A = - Im G (omega + i eta) / pi`, `G` the Vidberg-Serene continued fraction of the lowest 64 Matsubara frequencies of the Fourier transform of `G^M (tau)`, `eta` four output spacings; the two spins of every site-orbital apart on a cluster, the spin sum on a lattice-type model; every model |
| `two_particle` | `two_particle.txt` | `t quantity channel i j omega re im` (a cluster, Kanamori included), `t quantity channel q spin i j omega re im` (the electronic blocks of a lattice-type model, those of the electronic part of `[hubbard-holstein]` included), `t quantity q omega re im` (the phonon polarization) | the Wigner transform of the retarded component of the auxiliary two-time blocks the approximation keeps: `chi` (`quantity` 0), the solution of its ladder or GW equation (the truncated ladder of TOA, the phonon polarization of Migdal), and `screened` (`quantity` 1), the dynamic screened interaction `V chi V` without the bare vertex; `channel` is the code of `gw` (0), `pp` (1), `ph` (2), `charge` (3) or `spin` (4); `q` and `spin` are `-1` where the model has no such index or the block does not depend on it; `quantity`, `channel`, `q` and `elements` select the rows; every model, the channels of the approximation (`docs/acceptance/v4-contracts.md`, section 5) |
| `equal_time` | `equal_time.txt` | `t quantity channel i j re im` (a cluster, Kanamori included), `t quantity channel q spin i j re im` (the electronic blocks of a lattice-type model, those of the electronic part of `[hubbard-holstein]` included), `t quantity q re im` (the phonon polarization) | the lesser component of the auxiliary two-time blocks of `two_particle` on the equal-time diagonal, at every step of the real axis (no Matsubara row), as stored: `i chi^< (t, t)` is the equal-time value of the correlation function of the channel (`docs/theory/spectrum.md`, section 7), a diagnostic of an instability alone; `quantity` is `0` (`chi` alone: `screened` is not a correlation function), `channel` and `q` are the codes of `two_particle`; `channel`, `q` and `elements` select the rows and there is no Wigner parameter; the approximations of `two_particle` (`docs/acceptance/v5-contracts.md`, section 2) |

The files are written after the model files; an observable that cannot be
evaluated fails the run with the code 3 and names the cause. A probe step
of the FDT whose fit has no solution is the exception: it gets no row of
`fdt.txt` and is named in the report (`run.fdt_failed`), and `fdt.txt` is
left out when every probe step fails. The window of every Wigner transform
is the Hann window by default; `window_shape` selects `blackman` or
`rect` (not for `tr_pes`, whose window is the probe envelope).

`matsubara_spectrum` is for equilibrium states. The continuation reads
`G^M (i omega_n)` off the Fourier transform of the Matsubara component
on the imaginary-time grid, so the spectrum depends on `ntau` (the
error of the transform shrinks by sixteen per doubling) and is sensitive
to any noise of `G^M`. A finite sum of levels (an atom, the bands of a
finite lattice at Hartree-Fock) is reproduced to the rounding, with the
unit weight per spin and site-orbital; a continuum is not resolved at
the accuracy of the transform (the unit test
`a_small_continuum_is_not_resolved` measures it). The acceptance is
`docs/acceptance/v2-observables.md`, `docs/acceptance/v2-optical.md`
and `docs/acceptance/v4-contracts.md`.

`two_particle` writes what the approximation keeps besides the
self-energy, on the probe steps and with the Wigner parameters of the
spectroscopic observables: on a cluster and on a Kanamori vertex `gw` keeps
the `gw` channel, `tpp` and `tph` the `pp` and the `ph` channel,
`tph-full` the `ph` channel, `flex` and `toa` the ladders (and `gw` for
`flex`), one block on the
spin-orbitals, or on the pair basis of a cluster with bonds `v`; in
momentum space `gw` keeps, per q point and spin, the same-spin
susceptibility `chi^{sigma sigma}` (`charge`), the opposite-spin one
`chi^{sigma -sigma}` (`spin`) and the screened interaction `W^{sigma sigma}`
of the channel `gw`, `tpp` and `tph` keep their ladder per
`(q, spin)` block (per q point on the pair basis with bonds `v`), and the
phonon tables keep the polarization of every mode, a scalar, and, on
`[hubbard-holstein]`, the two-particle blocks of their electronic part
(`gw+migdal` those of `gw`, `tpp+migdal` and `tph+migdal` those of the
ladders; since V25b of the v5 plan). `channel` is required for an
electronic table and must be one the approximation keeps (`chi` on a
lattice has `charge` and `spin`, `gw` is the screened interaction alone);
on the phonon tables a selection without a channel takes the phonon
polarization, which has no `screened` part, no channel and no elements,
and a selection with a channel the blocks of the electronic part; a `q`
point is in range and
a cluster has none; `hf` and `2b` keep no block. The acceptance is
`tests/two_particle.rs` and `docs/acceptance/v4-contracts.md`, section 5.

`equal_time` writes the lesser component of the same blocks on the
equal-time diagonal, at every step of the real axis: `equal_time.txt` has
the columns of `two_particle.txt` without the frequency, the selection
keys of `two_particle` without its Wigner parameters, and the quantity
`chi` alone. The rows are the stored elements: `i chi^< (t, t)` is the
equal-time value of the correlation function of the channel
(`docs/theory/spectrum.md`, section 7), a diagnostic of an instability
alone. The acceptance is the cases T10 to T14 of `tests/two_particle.rs`
and `docs/acceptance/v5-contracts.md`, section 2.

## Examples

Every example is a checked-in configuration with a quick grid as the base,
a `quick` preset that repeats it and a release preset on the production
grid; `--profile quick` and `--profile release` select them by name, and a
run without the option takes the quick one (the summary then says
`profile = quick`). `tests/examples.rs` runs all of them with the binary
and checks the criteria below (the quick preset in both test profiles, the
quick preset by name, the release preset of three examples under the
release profile). All numbers were measured with KadanoffBaym at
`9ba596d` on an Intel Core Ultra 5 125H (18 logical cores, 30 GB) with
`--threads 4`; the release binary reproduces the quick-preset numbers of
the debug build to rounding.
### 1. Hubbard cluster: interaction quench in a dimer

`cluster-hf.toml`, `cluster-2b.toml`, `cluster-gw.toml`, `cluster-tpp.toml`,
`cluster-tph.toml`: two sites with hopping `t = 1`, `mu = 1`, and the
interaction `U: 0 -> 2` switched on at `t = 0`, in the five approximations
of the cluster; every approximation takes the bonds `v` as well (the
ladders in the pair basis, `docs/theory/vertex.md`, section 5).

`cluster-flex.toml`, `cluster-toa.toml`: the same quench in the FLEX
approximation (`docs/theory/flex.md`) and in the third-order approximation
TOA (`docs/theory/toa.md`), which take the on-site `U` alone.

```sh
./target/release/feynman cluster configs/cluster-2b.toml --threads 4
./target/release/feynman cluster configs/cluster-2b.toml --profile release --threads 4
```

Files: `density.txt` (`t`, the density per site-orbital), `energy.txt`
(`t`, `e_kin`, `e_pot`, `e_tot`), `current.txt` (`t`, the bond current
`j_0_1`).

Success criteria: exit code 0; `approximation` and the files as listed;
`N^M = 3` (the dimer at `mu = 1` before the quench); the particle number is
conserved through the quench and the energy after it:

| config | quick preset: \|dN\|/N, \|dE\|/N (time, debug) | release preset: \|dN\|/N, \|dE\|/N (time) |
|---|---|---|
| `cluster-hf` | 5.6e-7, 1.4e-6 (2.4 s) | 1.0e-7, 2.5e-7 (7.5 s) |
| `cluster-2b` | 2.2e-6, 5.2e-6 (3.6 s) | 7.2e-7, 1.3e-6 (6.9 s) |
| `cluster-gw` | 2.4e-6, 4.2e-6 (8.2 s) | 1.1e-6, 1.4e-6 (16.1 s) |
| `cluster-tpp` | 5.2e-6, 7.5e-6 (8.1 s) | 1.9e-6, 2.7e-6 (19.1 s) |
| `cluster-tph` | 4.9e-6, 5.9e-6 (7.1 s) | 2.2e-6, 3.2e-6 (18.5 s) |
| `cluster-flex` | 6.4e-6, 8.0e-6 (0.6 s) | 2.6e-6, 3.3e-6 (31.3 s) |
| `cluster-toa` | 8.3e-7, 3.4e-6 (0.4 s) | 5.0e-7, 1.2e-6 (23.5 s) |

### 2. Kanamori cluster: a two-orbital atom

`kanamori-hf.toml`, `kanamori-2b.toml`, `kanamori-tpp.toml`: one site with
two orbitals, `U = 2`, `U' = 1.2`, `J = 0.3`, `mu = 1.5`; no drive, so the
run is stationary. `kanamori-tpp` is the particle-particle ladder of the
full vertex in the pair basis (`docs/theory/kanamori.md`, section 6); the
keys `gw` and `tph` of `[kanamori]` select the other two channels.
`kanamori-toa.toml`: the two-orbital atom with the hopping `t = 0.5`
between the orbitals, `U = 0.5`, `U' = 0.3`, `J = 0.15`, `mu = 0.5`, the
third-order approximation of the antisymmetrized vertex
(`docs/theory/kanamori-third-order.md`); the key `flex` takes the full
ladders instead of the two chains. `kanamori-tph-full.toml`: the same atom
under the particle-hole ladder of the full vertex alone, the key
`tph-full`, one of the two channels behind `toa` and `flex` (it is not
the key `tph`, which screens the density part alone: at `U' = J = 0`
`tph-full` is the particle-hole T-matrix of the cluster table plus the
second Born, `docs/theory/kanamori-third-order.md`, section 2).

```sh
./target/release/feynman kanamori configs/kanamori-2b.toml --threads 4
./target/release/feynman kanamori configs/kanamori-tpp.toml --threads 4
./target/release/feynman kanamori configs/kanamori-toa.toml --threads 4
./target/release/feynman kanamori configs/kanamori-tph-full.toml --threads 4
```

Files: `density.txt` (`t`, `n0`, `n1`), `energy.txt`, and `current.txt`
for the atoms with the hopping (`kanamori-toa`, `kanamori-tph-full`).
Success criteria: exit code 0; `N^M = 1.5120040569` (`hf`),
`1.6736422529` (`2b`), `1.6674127474` (`tpp`), `2.0086249338` (`toa`) and
`2.0237663821` (`tph-full`) on the quick grid; the drifts below the
thresholds:

| config | quick preset: \|dN\|/N, \|dE\|/N (time, debug) | release preset: \|dN\|/N, \|dE\|/N (time) |
|---|---|---|
| `kanamori-hf` | 4.8e-15, 7.5e-15 (6.5 s) | 8.4e-14, 1.3e-13 (7.1 s) |
| `kanamori-2b` | 6.4e-6, 4.0e-4 (5.1 s) | 3.4e-6, 3.7e-6 (8.0 s) |
| `kanamori-tpp` | 3.7e-5, 2.2e-4 (1.9 s, release binary) | 2.2e-6, 1.4e-6 (31.9 s) |
| `kanamori-toa` | 3.5e-9, 3.6e-9 (2.3 s) | 5.6e-9, 2.6e-9 (38.7 s) |
| `kanamori-tph-full` | 1.0e-8, 5.3e-8 (7.2 s) | 1.9e-8, 8.7e-9 (37.5 s) |

### 3. Lattice in momentum space: interaction quench and laser pulse on the 4 x 4 square lattice

`lattice-hf.toml`, `lattice-2b.toml`, `lattice-gw.toml`, `lattice-tpp.toml`,
`lattice-tph.toml`: nearest-neighbour hopping `t = -1`, half filling
(`mu = 0`), `U: 0 -> 2` at `t = 0`, sixteen k points.

`lattice-toa.toml`: the same quench in the third-order approximation TOA
in momentum space (`docs/theory/toa.md`, section 7).

`lattice-flex.toml`: the same quench at `mu = 1` in the fluctuation-exchange
approximation FLEX of the lattice (`docs/theory/flex.md`, section 8); the
thermal state is the free one at `U = 0` with `N^M = 1.3749886505` electrons
per cell, so the quenched state stays away from half filling and from the
Stoner pole of the particle-hole ladder.

`lattice-observables.toml`, `lattice-quasiparticle.toml`,
`lattice-tr-arpes.toml`, `lattice-optical.toml`: the same quench in the
second Born approximation with the `[observables]` table: the first-tier
densities; the local spectral function, the density of states and the
quasiparticle weight at `t = 0.5`; the time-resolved spectral function
at `t = 0.25` and `0.5` for four k points (512 rows); the optical
conductivity at `t = 0.4` and `0.6` (256 rows, the RPA level; no Drude
weight is asserted for a quenched run).

`lattice-gw-pulse.toml`: GW under a laser pulse. The same lattice at
`mu = -1` with `U = 1` from the start (an interacting equilibrium state)
is driven by the Gaussian-envelope sine pulse of `[lattice.field]`
(`e0 = 1`, `omega = 6`, `t0 = 0.5`, `width = 0.25`), which enters the
dispersion by the Peierls phase `A(t) = -int E dt` and leaves the vertex
unchanged.

```sh
./target/release/feynman lattice configs/lattice-gw.toml --threads 4
./target/release/feynman lattice configs/lattice-gw-pulse.toml --threads 4
```

Files: `density.txt` (`t`, the occupation `n_k{i}` of every k point summed
over the spins, `n_cell`), `energy.txt` (per cell), `current.txt` (`t`,
`j_plain`, `j_peierls`). `lattice-gw.toml` also selects the components of
the Green's function: `g_k0_s0.txt` and `g_k0_s1.txt` are the two spin blocks
of the k point 0 in the text format of KadanoffBaym (read back with
`ContourGreen::from_str` or `feynman::output::read_block`), and
`g_k0_s0_00_{mat,ret,less,lmix}.dat` are the four components of the element
`(0, 0)` of the spin-up block as tables (`tau Re Im`, `t tp Re Im`,
`t tau Re Im`).

Success criteria: exit code 0; `N^M = 1` per cell; the particle number is
conserved through the quench and the energy after it (the truncation error of
order 4 on the lattice is larger than on the cluster):

| config | quick preset: \|dN\|/N, \|dE\|/N (time, debug) | release preset: \|dN\|/N, \|dE\|/N (time) |
|---|---|---|
| `lattice-hf` | 3.8e-6, 1.1e-5 (0.7 s) | 4.0e-5, 1.2e-4 (1.2 s) |
| `lattice-2b` | 3.2e-5, 6.1e-5 (1.4 s) | 1.3e-4, 4.7e-4 (2.2 s) |
| `lattice-gw` | 3.4e-5, 5.9e-5 (2.5 s) | 1.3e-4, 4.7e-4 (3.7 s) |
| `lattice-gw-pulse` | 9.0e-6, 1.0e-2 (5.0 s) | 6.4e-5, 1.0e-2 (5.0 s) |
| `lattice-tpp` | 6.1e-5, 6.3e-5 (2.4 s) | 9.9e-5, 4.4e-4 (3.5 s) |
| `lattice-tph` | 6.1e-5, 6.3e-5 (2.4 s) | 1.0e-4, 4.4e-4 (3.5 s) |
| `lattice-toa` | 3.2e-5, 6.1e-5 (0.5 s) | 1.3e-4, 4.7e-4 (5.1 s) |
| `lattice-flex` | 3.8e-5, 6.9e-5 (1.1 s) | 1.2e-4, 6.6e-4 (14.1 s) |
| `lattice-observables` | 3.2e-5, 6.1e-5 (0.2 s) | 1.3e-4, 4.7e-4 (the run of `lattice-2b`) |
| `lattice-quasiparticle` | 3.2e-5, 6.1e-5 (0.2 s) | 1.3e-4, 4.7e-4 (the run of `lattice-2b`) |
| `lattice-tr-arpes` | 3.2e-5, 6.1e-5 (0.2 s) | 1.3e-4, 4.7e-4 (the run of `lattice-2b`) |
| `lattice-optical` | 3.2e-5, 6.1e-5 (0.2 s) | 1.3e-4, 4.7e-4 (the run of `lattice-2b`) |

For `lattice-gw-pulse` the success criteria are: exit code 0; `N^M =
0.6245791911` per cell; the particle number is conserved through the pulse
(`|dN|/N`); the energy changes by the work of the field, so `|dE|/N` is not
a conservation criterion there, and stays constant after the pulse (to
`2.1e-4` per particle over the remaining four time units on the release
preset, the truncation error of order 4); `current.txt` carries the
oscillating current during and after the pulse.

### 4. Holstein lattice with the Migdal self-energy

`holstein-migdal.toml`: the 4 x 4 square lattice at `mu = -1` (`N = 0.625`
per cell), coupled to Einstein phonons `g = 0.3`, `Omega = 1`; no drive, so
the run is stationary and the total energy is conserved.

```sh
./target/release/feynman holstein configs/holstein-migdal.toml --threads 4
```

Files: `density.txt` (`t`, `n_k{i}` per k point, `n_cell`), `phonon.txt`
(`t`, the displacement
`x`, its momentum `p`, the phonon number `n_ph`), `energy.txt` (`t`, `e_0`,
`e_ep`, `e_ph`, `e_tot`), `current.txt`. Success criteria: exit code 0;
`N^M = 0.6251432445` on the quick grid; the drifts:

| preset | \|dN\|/N, \|dE\|/N (time) |
|---|---|
| quick (order 2, debug) | 9.1e-4, 3.5e-3 (2.1 s) |
| release (order 4) | 8.6e-5, 3.5e-4 (3.9 s) |

`holstein-observables.toml`: the ring of four sites at `mu = 1` with
dispersive phonons (`Omega_q = 1 + 0.2 cos q`, `g = 0.3`), Migdal, with
the quench `g: 0.2 -> 0.4` at `t = 0` and the phonon observables: the
number of every mode and the phonon spectrum at `t = 0.5` (512 rows).
Success criteria: exit code 0; `N^M = 1.5009530053`; the drifts 1.5e-5 /
3.2e-5 on the quick preset (0.1 s).

### 5. Hubbard-Holstein lattice and the one-shot mode

`hubbard-holstein-2b-migdal.toml`: the lattice of example 4 with the on-site
`U = 1` (second Born) and the phonons (Migdal); `energy.txt` has the extra
column `e_u` (the potential energy of the Hubbard part: `t`, `e_0`, `e_u`,
`e_ep`, `e_ph`, `e_tot`). Success criteria: exit code 0; `N^M = 0.6248978715`
on the quick grid; the drifts 6.8e-4 / 2.3e-3 on the quick preset (3.2 s) and
7.9e-5 / 3.2e-4 on the release preset (5.4 s).

`hubbard-holstein-cross.toml`: the same lattice with the cross diagram of
the order `U g^2` (`2b+migdal+cross`, `docs/theory/migdal.md`, section
4.1) added to the second Born
and Migdal parts; the energy of the diagram is split between the columns
`e_u` and `e_ep`. Success criteria: exit code 0; `N^M = 0.6248893911` on
the quick grid; the drifts 6.7e-4 / 2.3e-3 on the quick preset and
7.7e-5 / 3.1e-4 on the release preset (the cases H11 to H13 of the
Holstein suite check the diagram against the exact diagonalization and
the conservation of its energy).

Since V25 of the v5 plan `[hubbard-holstein]` takes the same combination
with GW or a ladder in place of the second Born: `gw+migdal`, `tpp+migdal`,
`tph+migdal`, and each with `+cross` (`docs/theory/migdal.md`, section 9).
The phonon side stays at the Migdal level, the screened interaction of GW
and the ladders enter no polarization. With the on-site `U` alone every
combination is exact to the second order in `U` and in `g` and leaves out
the mixed order `U g^2`, which `+cross` adds; with a bond `gw+migdal` and
`tph+migdal` lack the exchange term of the order `V^2` that `2b+migdal`
and `tpp+migdal` carry, so the exactness to the second order holds for the
latter two alone. With a bond the total double occupancy is admitted for
every name, for the ones with `+cross` with a bond of a site-orbital to
itself (`docs/theory/channels.md`, section 4; since V29 of the v5 plan);
on the phonon tables
`two_particle` and `equal_time` give the phonon polarization without a
channel and the two-particle blocks of the electronic part with one (the
columns of `[lattice]`; since V25b of the v5 plan). The cost is that of the
electronic approximation plus five scalar sets per q point for the Migdal
part (the table of measured configurations below); the combinations were
not measured on a lattice of several orbitals.

With a bond `v` of a site-orbital to itself (for example
`v = [{ oi = 0, oj = 0, r = [1, 0], v = 0.5 }]`) the approximation adds the
exchange diagram of the cross term and its vertex correction in the
polarization (`docs/theory/migdal.md`, section 4.2): the same lattice with
that bond and no drive gives the drifts 4.7e-4 / 1.2e-3 on the quick preset
and 6.2e-5 / 2.3e-4 on the release preset; a bond between two site-orbitals
is refused for `2b+migdal+cross`.

`lattice-oneshot.toml`: the quench of example 3 in the one-shot mode
(`[solver] mode = "one-shot"`, `2b`). The self-energy is evaluated once on
the free propagator, so the run is fast (0.4 s quick, 0.6 s release) and not
conserving by construction: the report shows `solver.mode = one-shot` and
drifts of 7.1e-2 / 3.2e-2 (quick) and 8.8e-2 / 4.2e-2 (release); the
perturbative order shared with the self-consistent result is checked in
`tests/oneshot.rs` (`docs/theory/oneshot.md`). A named base point
(`[solver] base = "gw"` and the like) solves that approximation
self-consistently first and evaluates once on its solution: the result
reproduces the self-consistent run of the same approximation (the cases
B1 of the suite), and the report shows `solver.base`.

## Output files

Every file is written atomically (a temporary file renamed over the target)
and starts with a `#` header line naming the columns; the cells are printed
with 17 significant digits, the first column is the time `t` on the steps
`0..=nt` (the equilibrium values are in the report as `N^M`).
`summary.txt` and `failure.txt` are `key = value` lines, not tables.

| file | columns | written by |
|---|---|---|
| `summary.txt` | the summary of the dry run with its memory lines and `feynman.version`; the first file | every run |
| `density.txt` | `t`, `n{i}` per site-orbital (cluster) or `n_k{i}` per k point and `n_cell` (lattice, phonons) | every run |
| `energy.txt` | `t`, `e_kin`, `e_pot`, `e_tot` (electrons); `t`, `e_0`, `e_ep`, `e_ph`, `e_tot` (Holstein); `t`, `e_0`, `e_u`, `e_ep`, `e_ph`, `e_tot` (Hubbard-Holstein) | every run |
| `current.txt` | `t`, `j_{i}_{j}` per bond (cluster, when the cluster has a hopping); `t`, `j_plain`, `j_peierls` (lattice) | clusters with bonds, lattices |
| `phonon.txt` | `t`, `x`, `p`, `n_ph` | Holstein, Hubbard-Holstein |
| `g_k{k}_s{spin}.txt` | the Green's function block in the text format of KadanoffBaym | `[output] blocks` |
| `g_k{k}_s{spin}_{i}{j}_{mat,ret,less,lmix}.dat` | the four components of the element over the stored triangles | `[output] elements` |
| `sigma_k{k}_s{spin}.txt` | the self-energy block in the text format of KadanoffBaym | `[output] sigma_blocks` |
| `sigma_k{k}_s{spin}_{i}{j}_{mat,ret,less,lmix}.dat` | the four components of the element of the self-energy | `[output] sigma_elements` |
| `failure.txt` | `error`, `stage`, `kb_step` and `t` of the failed solve, next to the Green's blocks of `blocks` (the iterate of the last completed iteration) | a failed run only |
| the files of `[observables]` | see the table of the Configuration section | `[observables]` |

The cluster energies are those of `observables::energy` (the kinetic energy
with the physical Hamiltonian, the Hartree-Fock part of the instantaneous
self-energy and the correlation energy of the two-time self-energy); the
lattice and phonon energies are per cell.

## Scale limits

The memory is dominated by the two-time functions: one scalar contour (one
`ret` and one `less` triangle, `lmix` and the Matsubara blocks) takes
`16 B` bytes with `B = (nt + 1)(nt + 2) + (ntau + 1)(nt + 2)`. The dry run
counts them (`memory.*`, `src/run/memory.rs`): per k point of a one-orbital
model the driver keeps `G`, `Sigma` and the buffer of the previous iterate
(six contours) and the approximation its own objects, `18` contours for GW,
`12` for the on-site ladders, `13` for Migdal, `15` for
Hubbard-Holstein, `29` with the cross diagram and `14` contours more for
the combinations with GW and the ladders than their electronic part on the
lattice table (`21` for `tpp+migdal` and `tph+migdal`, `27` for
`gw+migdal`; checked against the dry run of the binary of 2026-12-14),
the six of the driver included, the contours counted at one thread (since
V23 of the v5 plan an approximation reads `G` itself
instead of a cell-periodic copy when every site of the basis has the same
position; since V23b the objects a step writes and reads alone are buffers
per thread, and the ones the self-energy of every k point reads in the
step are kept as the lines of their steps), so the memory grows linearly
in the number of k points and quadratically in `nt`; with more threads the
buffers of V23b come on top (`gw+migdal` on `4 x 4` k points at `100 / 100`:
`0.085 GB` estimated at one thread, `0.089 GB` at four; measured at four threads in V33 of the v5 plan: `0.140 GB` for the second Born under the Kanamori lists against `0.131 GB` estimated (`0.138 GB` at one thread), `0.338 GB` for a bonded `gw+migdal+cross` run with the interaction energy by channel against `0.327 GB` (`0.315 GB` at one thread), the files identical between one and four threads). The peaks quoted in this section are the maximum resident set size of `/usr/bin/time`, converted as `kB x 1024 / 10^6`. The two-time objects
alone (`memory.payload` of the dry run, one thread):

| k points | `nt = ntau` | GW | TPP, TPH | Migdal |
|---|---|---|---|---|
| 16 x 16 | 400 | 23.8 GB | 15.9 GB | 17.2 GB |
| 16 x 16 | 1000 | 148.1 GB | 98.7 GB | 106.9 GB |
| 32 x 32 | 400 | 95.2 GB | 63.5 GB | 68.7 GB |
| 64 x 64 | 400 | 380.8 GB | 254.0 GB | 274.9 GB |

The conserving optical response (`response = "conserving"`) costs solves,
not memory: `2 (window + 1)` probe solves per probe step and axis, each the
real-time stages of the driver on a grid that stops at the last observation.
They run after every other output, with the self-energy and the approximation
of the run released, so the peak stays close to that of the main solve (the
estimate counts the objects of one probe solve on the grid that stops at the
last observation): measured on the
Hartree ring of 16 cells at `nt = 400`, `ntau = 200`, four threads (26 probe
solves), 374.5 MB against 375.0 MB for the bubble, in 9 min 11 s against
39 s (`docs/acceptance/v4-index.md`, section 14).

A phonon table solves every source, on a free electronic lattice too,
whose analytic kernel it cannot take (`docs/theory/optical.md`, section
12.5), and its probe stage holds one set of `G` more than the main solve
when the last probe step with its window ends near the end of the run:
`holstein-migdal` at `4 x 4` k points on its release grid with the probe
step `T = 90` and the window `8` (18 probe solves) takes 2 min 22 s
against 3 s at the bubble level, 114.8 MB (estimate 108.0 MB) against
106.8 MB; the three phonon examples take 2.0 to 2.6 min
(`docs/acceptance/v5-index.md`, section 5).

Measured configurations (release build, order 4, single thread unless
stated; the peak memories of the momentum-space rows of `4 x 4` k points
re-measured on 2026-12-11 after V23b of the v5 plan with the estimate of
the dry run in brackets, `docs/acceptance/v5-index.md`, section 11, where
the estimate lies within 5 percent of the measured peak; the other rows
were measured on 2026-12-10 (section 4, a calibration of 41 cases that
never finds the estimate above the measured peak; the runs with the
channel of the interaction energy, measured on 2026-12-13 (section 13), find
it below every peak too, by 0.2 to 2.8 percent above `50 MB` and by 3.2 to 7.4
percent below it; the Kanamori lists of the lattice, measured on
2026-12-14 (section 14), find it above every peak too, by 1.7 to 7.1
percent); `PLAN.md` section 6.4 has the earlier table):

| approximation | size | `nt`/`ntau` | time | peak memory (estimate) |
|---|---|---|---|---|
| the cluster examples of `configs/` (`hf`, `2b`, GW, TPP, TPH, TOA, FLEX) | cluster dimer (`d = 4`) | 40/48 | 0.1-0.7 s | 8.0-26.9 MB (7.6-26.3 MB) |
| the Kanamori examples of `configs/` (`hf`, `2b`, TPP, `tph-full`, TOA) | two-orbital atom | 10/48 | 0.5-9.5 s | 5.6-28.7 MB (5.2-21.6 MB) |
| TPP, TPH with `U` and `V` (pair basis) | cluster dimer (`m` = 6 and 12 pairs) | 40/64 | 1.5 s, 9.3 s | 22.6 MB, 66.2 MB (21.2 MB, 60.7 MB) |
| TPP, TPH with `U` and `V` (pair basis) | four-site chain (`m` = 16 and 32 pairs) | 40/64 | 28 s, 227 s | 121.5 MB, 431.1 MB (112.4 MB, 392.7 MB) |
| GW, TPP, TPH Kanamori (pair basis) | two-orbital atom (`m` = 6 and 12 pairs) | 40/64 | 3.0 s, 3.3 s, 17.4 s | 14.5 MB, 22.5 MB, 66.0 MB (13.9 MB, 21.2 MB, 60.7 MB) |
| GW, TPP, TPH Kanamori (pair basis) | two-orbital dimer (`d = 8`; `m` = 12 and 24 pairs) | 40/64 | 26.6 s, 14.3 s, 190 s | 44.8 MB, 76.8 MB, 250.7 MB (42.3 MB, 71.5 MB, 229.2 MB) |
| TPP, TPH Kanamori (pair basis) | four-site Kanamori chain (`m` = 24 and 48 pairs) | 20/24 | 24 s, 162 s | 75.4 MB, 245.8 MB (66.9 MB, 213.2 MB) |
| 2B Kanamori | two-orbital dimer (`d = 8`) | 40/64 | 7.5 s | 24.5 MB |
| FLEX | ring of 2 cells with 2 orbitals (`d = 8`) | 40/64 | 16.4 s | not measured |
| FLEX | ring of 4 cells with 2 orbitals (`d = 16`) | 40/64 | 230 s | not measured |
| FLEX | the dimer of `configs/cluster-flex.toml` (`d = 4`) | 200/200 | 46.9 s | 466.5 MB (463.8 MB) |
| GW | 6 x 6 k points | 400/400 | 8.4 min with 4 threads (machine loaded) | 5.60 GB measured before V23 of the v5 plan (estimate then 5.58 GB, 3.37 GB since V23b) |
| GW | 8 x 8 k points | 400/400 | 17.8 min (7.1 min with 4 threads, 2.51x) | 5.84 GB, measured 2026-12-02 with thirteen contours per k point; the GW of the current code keeps eighteen, 5.97 GB by the estimate |
| GW | 12 x 12 k points | 400/400 | not completed (step 195 of 400 after 34.5 min, single thread; the corrector stalls at the rounding floor, `docs/acceptance/p9-cases.md`, section 4) | 13.1 GB, same date; 13.41 GB by the estimate of the current code |
| TPP, TPH, Migdal, 2B, TOA, FLEX, Hubbard-Holstein with and without the cross diagram, the one-shot mode and the conserving response | 4 x 4 k points | 100/100 | 4-33 s, 2.0-2.6 min for the phonon tables with the conserving response at `T = 90` | 36.8-187.2 MB (37.0-188.5 MB) after V23b of the v5 plan, measured in the boot of 2026-12-11 whose peaks lie 2.3 to 2.9 percent below those of the boot before for the same binary; 48.0-292.4 MB (47.3-290.0 MB) after V23, 58.6-334.3 MB (57.9-332.2 MB) before it |
| `hf`, `2b`, `gw`, `tpp`, `tph` with the Kanamori lists of the lattice | a cell with two orbitals, `4 x 4` k points | 100/100 | 14 s, 23 s (`2b` since V32; 1 min 16 s at V31, 40 min 52 s at V24; on `2 x 2` k points 41 s at V24; on `3 x 3` k points 19 s and on `6 x 6` 51 s, on `5 x 5`, which has no transform, 2 min 40 s, all measured at V33), 1 min 01 s, 2 min 33 s, 17 min 58 s | 0.128, 0.138, 0.372, 0.685, 2.37 GB (0.131, 0.131, 0.390, 0.734, 2.54 GB); the scratch of `2b` (the closed objects, the transformed lines and the batches, not in the estimate) adds about 0.2 MB since V31 |
| the same lists, cells of three and four orbitals | `2b` on `2 x 2` k points, `gw` on `4 x 4`, `tpp` and `tph` on one cell; `2b` of four orbitals also on `4 x 4` k points | 100/100 | three orbitals: 16 s (`2b` at V33; 5 min 12 s at V24), 3 min 23 s, 1 min 56 s, 11 min 47 s; four: 45 s (`2b` since V32; 1 min 21 s at V31, 17 min 48 s at V24), 5 min 41 s, 10 min 06 s, 1 h 18 min; four orbitals on `4 x 4` k points: 2 min 51 s (`2b` since V32; 19 min 27 s the same day before it) | three orbitals: 0.080, 0.831, 0.383, 1.47 GB (0.076, 0.873, 0.400, 1.53 GB); four: 0.138, 1.47, 1.29, 5.07 GB (0.131, 1.55, 1.35, 5.30 GB); four orbitals on `4 x 4`: 0.535 GB (0.511 GB) |
| the combinations with the phonons (V25): `gw+migdal`, `tpp+migdal`, `tph+migdal` on the one-orbital lattice of `hubbard-holstein-2b-migdal`, `2b+migdal` beside them | the four names on `4 x 4` k points | 100/100 | 16 s, 15 s, 14 s, 10 s | 0.142, 0.111, 0.111, 0.082 GB (0.149, 0.117, 0.117, 0.085 GB) |
| the same with the cross diagram, `+cross` | the four names on `4 x 4` k points | 100/100 | 21 s, 20 s, 21 s, 14 s | 0.211, 0.179, 0.180, 0.150 GB (0.223, 0.191, 0.191, 0.159 GB) |

The ladders with bonds and the Kanamori ladders run in the pair basis,
whose cost grows as the cube of the number of pairs `m` per Matsubara
iteration (`docs/acceptance/p7-cases.md`, section 3, and `p8-cases.md`,
section 5, where the four-site Kanamori chains with 24 and 48 pairs take
18.5 s and 110 s on the quick grid); the inputs of these rows are the
files of `configs/scale/`.

One limit found in v5 is not lifted and two are lifted, since V30 and
V31. The second Born under the Kanamori lists sat on three k points
until V31, its time growing as the cube of their number (`41 s` on
`2 x 2` k points and 41 min on `4 x 4` at `100 / 100`, where the other
approximations of the lists take seconds to minutes); since V31 two of
the three lines of every pair of tuples close into an object of one
transfer momentum, built for one time element, and the time grows with
the square of their number: `1 min 16 s` on `4 x 4` with two orbitals
and `1 min 21 s` on `2 x 2` with four at V31. Since V32 the sums over the
k points, of the objects and of the terms, are cyclic correlations taken
through line transforms on the grids whose axis lengths are products of
the radixes `2` and `3` (`2 x 2`, `3 x 3`, `4 x 4`, ...; other grids keep
the direct sums), and the time grows nearly with the number of k points
(their count times a logarithm at most): `23 s` on
`4 x 4` with two orbitals, `45 s` on `2 x 2` with four and 2 min 51 s on
`4 x 4` with four (19 min 27 s before V32), the result equal to the
contraction on three k points to roundoff (`7e-15` relative at worst)
(`docs/theory/kpoint-kanamori.md`, sections 14 and 15;
`docs/acceptance/v5-index.md`, sections 22 and 23). The particle-hole basis of the lists counts both orientations
of a pair, so `tph` took four times the memory of `tpp` until V30: a run
without a Zeeman field now solves the types of one spin alone, a quarter
of the objects and the cost of `tpp`, its result equal to the unfolded
ladder to the rounding level and its two-particle tables rebuilt on the
unfolded types (`docs/theory/kpoint-kanamori.md`, section 13;
`docs/acceptance/v5-index.md`, section 21; `0.74 GB` and 3 min
against `2.55 GB` and 18 min for `tph` on `4 x 4` k points at `100 / 100`,
one thread). A third is lifted
since V27: the estimate counts what `two_particle` and `equal_time` build
at their first call, the susceptibilities and the screened blocks of GW
and of the ladders (`125.0 MB` measured against `132.6 MB` estimated for
`gw` on `4 x 4` k points at `100 / 100`, `173.2` against `181.0 MB` for
`gw+migdal`; `docs/acceptance/v5-index.md`, section 18.4).

The first target of the plan, 16 x 16 k points at `nt` about 1000, needs
about 99 GB for the ladders, 107 GB for Migdal and 148 GB for GW
(`memory.payload`, by the count of the current code; the 29 GB of the first
estimate took five contours per k point) and has not been run here; the
threading over the k points shortens the time and does not change the
memory.

The solver items of v4 were measured before and after they were built
(2026-12-08, `docs/acceptance/v4-index.md`, section 4), with bit-identical
goldens. The buffer of the previous iterate now doubles as the copy of
the residual checks, so the driver holds three Green's sets instead of
four: the peak resident set size of the release binary on lattice GW
`8 x 8` at `nt = ntau = 100` with 4 threads fell from 381,776 kB to
340,108 kB (-10.9 %). The momentum index table, built once by the lattice,
shortens the propagation of Migdal on the `4 x 4` lattice (the release
grid, 4 threads) from 4.33-4.69 s to 3.60-4.17 s, and the two-orbital
`4 x 4` lattice under the second Born runs in 6.6-7.2 s against 9.3-9.5 s.
The spectral transforms that read the diagonal or the selected elements
alone leave the wall unchanged: the observables are 1.5-2 % of it in the
heaviest spectrum configuration built. The gain of `step_anderson` is in
the Configuration section.

Two measured limits are left as they are (2026-12-08,
`docs/acceptance/v4-index.md`, sections 5.1 and 5.2). Every parallel
region spawns its threads again and splits the blocks or the k points
into static chunks: on the 4 x 4 lattice under the second Born at
`nt = 200` (5581 regions) the spawning costs 12-14 % of the run with 4
threads (6 % with 2, 25 % with 8) and the imbalance of the chunks
another 12-19 %. The time is spent in KadanoffBaym: of a single-thread
run of the four-site ring (GW and TPP, `nt = 200`) 97.4 % of the samples
fall in the library and 54 % of the run in its matrix product; the code
of Feynman takes 0.25 %.

## Using the library

The binary is a thin wrapper around `feynman::run::execute`, which takes the
effective configuration of `feynman::config::resolve`:

```rust
let config = feynman::config::resolve(&root, model, preset, &overrides)?;
let report = feynman::run::execute(&config, &mut |event| eprintln!("{event}"))?;
println!("{report}");
```

The lower layers are public as well: `feynman::driver` (the self-consistent
and the one-shot solvers, the log events, the residuals), `feynman::sigma`
(the approximations behind the `SelfEnergy` trait), `feynman::greens` and
`feynman::kernels`, `feynman::observables`, `feynman::ed` (exact
diagonalization of the Hubbard, Kanamori and Holstein models with a Lehmann
Green's function and the real-time evolution) and `feynman::output`. The
rustdoc of every module states the conventions; the equations are in
`docs/theory/`.

## Tests

Two numerical profiles share the same test code: the quick profile (the
debug profile with `[profile.dev] opt-level = 3`, coarse grids,
`cargo test`) and the release profile
(`FEYNMAN_TEST_PROFILE=release cargo test --release`, the production
grids); each profile freezes its own thresholds in the case tables of
`docs/acceptance/`. The suites cover the conservation laws and the analytic
limits (`cluster`, `lattice`, `holstein`, `oneshot`, `vertex`,
`kanamori_ladder`), the exact
diagonalization at zero coupling and the approximation-error curves at
finite coupling (`kanamori`, `spectrum`, `docs/acceptance/approximation-error/`),
the v2 observables and the approximations FLEX and TOA (`observables`,
`tr_arpes`, `optical`, `flex`, `flex_sign`, `toa`;
`docs/acceptance/v2-*.md`), the self-energy spectrum and the photoemission
intensity (`self_energy`, `tr_pes`; `docs/acceptance/v3-index.md`), the
finite-coupling thresholds against the exact diagonalization
(`ed_thresholds`; `docs/acceptance/v3-ed-thresholds.md`), the FLEX
approximation of the lattice
(`lattice_flex`; `docs/acceptance/v3-index.md`),
the Peierls phase of the cluster and the sidebands of a periodic drive
(`peierls`, S7 of `tr_arpes`; `docs/acceptance/v3-index.md`), the third-order
approximation and FLEX of the Kanamori vertex against the exact
diagonalization (`kanamori_third`; `docs/acceptance/v3-index.md`),
the multi-orbital FLEX and TOA (`multi_orbital`;
`docs/acceptance/v4-index.md`, section 10), the auxiliary two-particle
output (`two_particle`), the Zeeman field (`zeeman`), the second axis, the
cluster form, the Drude estimate and the conserving response of the
optical conductivity against the bubble file and the exact Lehmann kernel
(`optical`; `docs/acceptance/v4-index.md`, sections 11 and 14), the conserving
response of the phonon tables against the lattice table at `g = 0` and in
the order of the correction in the coupling (`optical`, cases S19;
`docs/acceptance/v5-index.md`, section 5), the self-energy and the
photoemission of a cluster against its reference cell and the free atom,
the equal-time correlations against the density matrix and the drift of
`S^z` (`self_energy`, `tr_pes`, `two_particle`, `cli`;
`docs/acceptance/v5-index.md`, section 6), the
third-order coefficient of the multi-orbital FLEX and TOA (`multi_orbital`,
M6), the Kanamori lists of the lattice against its Kanamori cluster image,
the bond route and the exact diagonalization, with a quench and the
threads, and the folded particle-hole ladder of a run without a Zeeman
field against the general one (`lattice_kanamori`; `docs/acceptance/v5-index.md`, sections 14, 18 and 21),
the property tests of the correlated equilibrium state and the spectra
against the exact diagonalization (`properties`, `spectral_ed`;
`docs/acceptance/v5-index.md`, sections 2 and 3), the independent `J'`,
the bonds of Hubbard-Holstein with the exchange diagram of the cross
term, the total double occupancy with a bond, the combinations with GW
and the ladders and the two-particle observables of the phonon tables
(`kanamori`, `holstein`, `observables`, `two_particle`; sections 7, 12,
13, 15, 16 and 20), the scale inputs (`scale`),
the golden standards
(`tests/golden/`, regenerated only with the consent of the owner), the thread equivalence (`threading`), the binary (`cli`,
`examples`) and the unit tests of every module.

## Documentation

- `PLAN.md`: the plan, the conventions (appendix C: configuration, summary,
  exit codes) and the measured table of section 6.4.
- `docs/theory/`: `hf.md`, `born2.md`, `gw.md`, `vertex.md`, `tpp.md`,
  `tph.md`, `kanamori.md`, `kpoint_ladder.md`, `lattice.md`, `threading.md`,
  `migdal.md`, `oneshot.md`, `spectrum.md`, `flex.md`, `toa.md`,
  `kanamori-third-order.md`, `optical.md`, `kpoint-kanamori.md`,
  `channels.md`.
- `docs/acceptance/`: the case table of every stage (`p1-cases.md` to
  `p14-cases.md`), the golden standards (`golden.md`), the comparison with
  the examples of KadanoffBaym (`kb-comparison.md`), the approximation
  errors (`approximation-error/`) and v2: the contracts and the index
  (`v2-contracts.md`, `v2-index.md`) with the acceptance of the
  observables, FLEX, the optical conductivity and TOA
  (`v2-observables.md`, `v2-flex.md`, `v2-optical.md`, `v2-toa.md`) and v3:
  the index of the capability stages (`v3-index.md`) and v4: the index
  with the decisions of the owner (`v4-index.md`) and the contracts
  (`v4-contracts.md`), and v5: the index with the decisions of the owner
  (`v5-index.md`) and the contracts (`v5-contracts.md`).
- `docs/assessment/`: the capability reviews and the decision rounds
  (`2026-12-07-capability-matrix-and-decisions.md` selected the stages
  of v4; `2026-12-09-capability-matrix-and-directions.md`, the second
  review, with the status of each of its items after v5 in its section 5,
  selected the stages of v5).
