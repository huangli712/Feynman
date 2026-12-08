# v4 acceptance index

*Stage*: V1-V13 of `.omo/plans/feynman-v4-capabilities.md` (the v4 plan;
its blocking review by Oracle and Momus closed on 2026-12-07 in six
rounds, the revision log is section 8 of the plan; the owner accepted it
with four confirmations, section 9). *Baseline*: Feynman `e1daf09` (v2 and
v3 committed), KadanoffBaym `9ba596d` (clean tree). The gap numbers are
those of `docs/assessment/2026-12-07-capability-matrix-and-decisions.md`.

Every stage fills its row with its files, its cases, the measured values
and its gates: `cargo fmt --check`, `cargo clippy --all-targets --
-D warnings`, the quick profile (`env -u FEYNMAN_TEST_PROFILE cargo
test`) and the release profile (`FEYNMAN_TEST_PROFILE=release cargo test
--release`). Golden standards that depend on the grid of the profile are
compared in the release profile against their own files
`tests/golden/*-release.txt` (V1a); new golden standards of v4 carry the
prefix `v4-`. The wall times below were measured on the shared machine
(a load average of 7 to 13 from other processes).

## 1. Test gaps (V1)

| Stage | Files | Cases | Measured values | Golden | Gates |
|---|---|---|---|---|---|
| V1a | `tests/util/tables.rs` (`golden_path`), `tests/util/mod.rs`, the twelve test files that compare a golden standard of the profile (`born2`, `flex`, `gw`, `holstein`, `kanamori`, `lattice`, `lattice_flex`, `oneshot`, `toa`, `tph`, `tpp`, `vertex`), 14 new files `tests/golden/*-release.txt` | the grid audit (1.1): 14 golden standards, not 29 as the plan wrote; every comparison ran on a grid written into the test (`nt = 20`, `ntau = 24`, `beta = 5`, order 4) and returned before comparing in the release profile, and eight `*_converges` cases re-ran the model on the grid of the profile without an assertion. Now the comparison and the writer of every standard take the grid of the profile (`Run::new`, `LatticeRun::new`, the grid of `migdal_run`) and read and write the file of the profile; the eight cases are removed (`golden_2b_chain_quench_converges`, `golden_flex_dimer_quench_converges`, `golden_gw_chain_quench_converges`, `golden_kanamori_atom_converges`, `golden_toa_dimer_quench_converges`, `golden_tph_chain_quench_converges`, `golden_tpp_chain_quench_converges`, `golden_with_v_converges`): their coverage is the comparison of the release profile itself | the 14 comparisons in the release profile reproduce their files to `0.000e0`; in the quick profile eleven to `0.000e0` and three within `1.021e-14` (`threshold 1e-12`) | the 14 files of 1.1, written once by the command of 1.1; the 29 other files of `tests/golden/` are on fixed grids, compared in both profiles and unchanged | fmt, clippy -D warnings clean; quick 657 / 0 / 27 in 294 s, release 657 / 0 / 27 in 568 s (the gates of V1 as a whole, 2026-12-07) |
| V1b | `tests/born2.rs`, `gw.rs`, `tph.rs`, `tpp.rs`, `flex.rs`, `toa.rs` (`approximation_error_tables`), `tests/lattice.rs` (R7, R15), `tests/kanamori_ladder.rs` (E), `tests/vertex.rs` (E), `tests/spectrum.rs` (S5) | the eleven cases that only printed or wrote their tables assert the largest errors at 1.5 times the documented values (1.2); the report tables of `docs/acceptance/approximation-error/` are unchanged | printed by the cases under `--nocapture`; the documented values are the reference | - | the gates of V1 |
| V1c | `tests/cli.rs` (five cases, `assert_run_failure`), `tests/driver.rs` (M, M0), `tests/scale.rs` (new) | `matsubara_method_names_run`, `unknown_matsubara_method_name` (a configuration error: `solver.method (line 8): expected one of fixpoint, cg, fourier, found "newton"`), `matsubara_non_convergence_is_a_run_failure` (`mats_max_iter = 1`), `propagation_non_convergence_is_a_run_failure` (`step_max_iter = 1`), `unwritable_output_directory_is_a_run_failure` (the path of the output directory is an existing file): exit code 3, nothing on stdout, the diagnostic on stderr. M and M0: the three Matsubara solvers of the library (1.3). `tests/scale.rs`: the twelve scale inputs through `parse`, `resolve` and `execute` with four threads into a scratch directory, the drifts `|dN|/N` and `|dE|/N` frozen at three times the measured values (1.4); the three inputs that take more than a minute (`p7-chain4-tph` 163 s, `p8-chain4-tph` 127 s, `p8-dimer-tph` 94 s) are ignored | 1.3 and 1.4 | - | the gates of V1 |
| V1d | `tests/kanamori_third.rs` | `t1_third_order_matches_the_exact_atom` (113 s, 52 self-consistent runs) is split into `t1_at_base` (the assertions of one base: the last exponent `>= 3.7`, the residual `<= 0.6` of the signal) and five cases: `t1_density_density_u1`, `t1_u_alone_u1`, `t1_toa_residual_shrinks_with_the_base` and `t1_flex_residual_shrinks_with_the_base` (the residual at the base `l0 / 2` at most one twelfth of the one at `l0`; the two bases of the Kanamori ratios are asserted inside them), `t1_weight_minus_one` (the last exponent `<= 2.1`); thresholds and assertions unchanged | the suite of `tests/kanamori_third.rs` in 56 s in the quick profile (about 115 s before); the FLEX contraction alone 45 s to 52 s (the plan aimed at 40 s for every case), the density-density case 28 s, `U` alone 24 s, the TOA contraction 9 s; in the release profile the suite takes 96 s, dominated by `c_quench_conserves` (unchanged by V1) | - | the gates of V1 |

### 1.1 The grid audit and the release golden standards

| standard | test file | comparison case | grid before V1a | file of the release profile |
|---|---|---|---|---|
| `p3-2b-chain-quench` | `tests/born2.rs` | `golden_2b_chain_quench` | `Run::with_grid(.., 4, 0.5, 20, 24, 5.0, HSTEP)` | `p3-2b-chain-quench-release.txt` |
| `p5-gw-chain-quench` | `tests/gw.rs` | `golden_gw_chain_quench` | the same | `p5-gw-chain-quench-release.txt` |
| `p6-tpp-chain-quench` | `tests/tpp.rs` | `golden_tpp_chain_quench` | the same | `p6-tpp-chain-quench-release.txt` |
| `p6-tph-chain-quench` | `tests/tph.rs` | `golden_tph_chain_quench` | the same | `p6-tph-chain-quench-release.txt` |
| `p7-2v-chain-quench` | `tests/vertex.rs` | `g_golden_with_v` | the same | `p7-2v-chain-quench-release.txt` |
| `p8-kanamori-atom-quench` | `tests/kanamori.rs` | `g_golden_kanamori_atom_quench` | `Run::with_grid(cluster, 4, 0.5, 20, 24, 5.0, HSTEP)` | `p8-kanamori-atom-quench-release.txt` |
| `p9-2b-ring-quench` | `tests/lattice.rs` | `r8_golden_2b_ring_quench` | `LatticeRun::with_grid(.., 4, 0.5, 20, 24, 5.0, HSTEP)` | `p9-2b-ring-quench-release.txt` |
| `p11-tpp-ring-quench` | `tests/lattice.rs` | `r13_golden_tpp_ring_quench` | the same | `p11-tpp-ring-quench-release.txt` |
| `p12-migdal-ring-quench` | `tests/holstein.rs` | `h8_golden_migdal_ring_quench` | `migdal_run(4, .., 20, 24, 5.0, ..)` | `p12-migdal-ring-quench-release.txt` |
| `p13-oneshot-2b-ring-quench` | `tests/oneshot.rs` | `s8_golden_oneshot_2b_ring_quench` | `LatticeRun::with_grid(.., 4, 0.5, 20, 24, 5.0, HSTEP)` | `p13-oneshot-2b-ring-quench-release.txt` |
| `v2-flex-dimer-quench` | `tests/flex.rs` | `golden_flex_dimer_quench` | `Run::with_grid(.., 4, 0.5, 20, 24, 5.0, HSTEP)` | `v2-flex-dimer-quench-release.txt` |
| `v2-toa-dimer-quench` | `tests/toa.rs` | `golden_toa_dimer_quench` | the same | `v2-toa-dimer-quench-release.txt` |
| `v3-lattice-flex-ring-quench` | `tests/lattice_flex.rs` | `f4_golden_flex_ring_quench` | `LatticeRun::with_grid(.., 4, 0.5, 20, 24, 5.0, HSTEP)` | `v3-lattice-flex-ring-quench-release.txt` |
| `v3-lattice-toa-ring-quench` | `tests/toa.rs` | `l5_golden_toa_ring_quench` | the same | `v3-lattice-toa-ring-quench-release.txt` |

Every writer (`write_golden_*`, ignored) used the same written grid and
the comparison returned before comparing in the release profile; both
take the grid of the profile since V1a (`nt = 20`, `ntau = 24` in the
quick profile, `nt = 40`, `ntau = 64` in the release profile, `beta = 5`,
order 4) and the tolerance `1e-12` is unchanged. The files of the release
profile are written by their fourteen writers alone:

```
FEYNMAN_TEST_PROFILE=release cargo test --release -- --ignored --exact \
  write_golden_2b_chain_quench write_golden_flex_dimer_quench \
  write_golden_gw_chain_quench write_golden_migdal_ring_quench \
  write_golden_kanamori_atom_quench write_golden_2b_ring_quench \
  write_golden_tpp_ring_quench write_golden_lattice_flex_ring_quench \
  write_golden_oneshot_2b_ring_quench write_golden_toa_ring_quench \
  write_golden_toa_dimer_quench write_golden_tph_chain_quench \
  write_golden_tpp_chain_quench write_golden_with_v
```

(14 passed; the fourteen files byte-identical on a second run; no other
file of `tests/golden/` touched). The filter `write_golden` of the plan
must not be used in the release profile: it also runs the nine writers of
the fixed-grid standards, and two of them (`write_golden` of
`tests/spectrum.rs`, `write_golden_s12` of `tests/observables.rs`) rewrite
their files with other digits (`p14-spectrum-phonon.txt`,
`v2-phonon-spectrum-ring.txt`; the committed files differ from a fresh
run by rounding, `1.110e-16` in the comparison). Measured on 2026-12-07;
the two files were restored from the commit.

### 1.2 The thresholds of the error tables

The largest error of a table against the exact diagonalization, at 1.5
times the documented value; the grids of these cases are fixed, so the
thresholds hold in both profiles.

| case | quantity | documented | threshold |
|---|---|---|---|
| `born2::approximation_error_tables` | site density of the quenches | `1.6e-6` | `2.4e-6` |
| | double occupancy of the dimer quench | `1.8e-2` | `2.7e-2` |
| | density of the equilibrium dimer | `0.222` | `0.333` |
| | double occupancy of the equilibrium dimer | `0.0655` | `0.09825` |
| `gw::approximation_error_tables` | the same four | `2.6e-6`, `3.5e-2`, `0.0138`, `0.0318` | `3.9e-6`, `5.25e-2`, `0.0207`, `0.0477` |
| `tph::approximation_error_tables` | the same four | `6.4e-6`, `7.5e-2`, `0.0051`, `0.0905` | `9.6e-6`, `0.1125`, `0.00765`, `0.13575` |
| `tpp::approximation_error_tables` | the same four | `7.8e-6`, `3.8e-2`, `0.0412`, `0.1354` | `1.17e-5`, `0.057`, `0.0618`, `0.2031` |
| `flex::approximation_error_tables` | the same four | `9.6e-6`, `6.2e-2`, `0.0040`, `0.0976` | `1.44e-5`, `0.093`, `0.0060`, `0.1464` |
| `toa::approximation_error_tables` | the same four | `1.2e-6`, `1.35e-2`, `0.0059`, `0.0782` | `1.8e-6`, `0.02025`, `0.00885`, `0.1173` |
| `lattice::r7_approximation_error_table` | density (HF at `U = 1`) | `0.0324` | `0.0486` |
| | double occupancy (HF at `U = 2`) | `0.1123` | `0.16845` |
| `lattice::r15_ladder_approximation_error_tables` | density of the quench (TPP) | `2.9e-5` | `4.35e-5` |
| | density of the equilibrium ring (TPP at `U = 3`) | `0.1087` | `0.16305` |
| | double occupancy of the equilibrium ring (TPH at `U = 3`) | `0.0585` | `0.08775` |
| `kanamori_ladder::e_error_curves_against_the_exact_diagonalization` | density of the atom (pinned to half filling), every channel | `1.1e-13` | `1.65e-13` |
| | `|E_int / site - ED|` at `U = 3`: HF, 2B, GW, TPP, TPH | `1.6747`, `0.2995`, `1.0866`, `0.6386`, `0.2261` | 1.5 times each |
| `vertex::e_approximation_error_tables_with_v` | particle number (HF at `U = 3`) | `0.3343` | `0.50145` |
| | interaction energy per site (HF at `U = 3`) | `0.4610` | `0.6915` |
| `spectrum::s5_bond_current_correlated_dimer` | integrated current against the exact density difference | `4.059e-2` | `6.0885e-2` |

The sources of the documented values are the case documents named in the
doc comments of the cases (`p3`, `p5` and `p6` cases E, `p7`, `p8` section
4.4, `p9`, `p11` R15, `p14` S5, `v2-flex` section 4, `v2-toa` section 6).

### 1.3 The Matsubara solvers of the library (cases M and M0)

The solver order 4 on `10` steps, `ntau = 64`, `beta = 5`; the values are
the same in both profiles (2026-12-07).

| case | quantity | fixpoint | cg | fourier |
|---|---|---|---|---|
| M0, the free dimer (`U = 0`, `mu = 1`) | `max |G^M - from_ham|` | `1.378e-12` | `1.130e-3` | `3.769e-4` |
| | threshold | `1e-11` | `3.4e-3` | `1.2e-3` |
| | the error at `ntau` 32 / 64 / 128 | `2.7e-12`, `1.4e-12`, `6.9e-13` | `2.2e-3`, `1.1e-3`, `5.7e-4` | `7.5e-4`, `3.8e-4`, `1.9e-4` |
| M, the dimer quench `U: 0 -> 2`, 2B | `max |G - G_fixpoint|` | - | `1.413e-3` | `4.717e-4` |
| | threshold | - | `4.3e-3` | `1.5e-3` |
| M, the `2 x 2` lattice at `U = 1`, `mu = 0.7`, GW | `max |G - G_fixpoint|` | - | `5.335e-12` | `1.559e-3` |
| | threshold | - | `1e-10` | `4.7e-3` |

The conjugate-gradient and the Fourier solver of KadanoffBaym carry an
error of first order in the Matsubara step: the fixed-point solver (the
default of Feynman) reproduces the exact equilibrium Green's function of
the free dimer at every `ntau`, the other two do not (M0), and their error
is the whole difference between the solvers on the interacting dimer (M).
The conjugate-gradient solver is exact on the scalar blocks of the lattice,
the Fourier solver is not. The thresholds of M0 and of the Fourier column
of M are three times the measured values; the one of `cg` on the lattice is
the solver tolerance.

### 1.4 The scale inputs

`configs/scale/` carry no presets; the solver table is the one of the file
(ten inputs the grid `nt = 40`, `ntau = 64`, order 4; the two Kanamori
chains `nt = 20`, `ntau = 24`, order 2), so the drifts are the same in both
profiles. Thresholds at three times the measured values (2026-12-07); the
wall time with four threads in the quick profile.

| input | model | `|dN|/N` | threshold | `|dE|/N` | threshold | time |
|---|---|---|---|---|---|---|
| `p7-chain4-tph` | cluster | `1.369e-6` | `4.11e-6` | `4.293e-6` | `1.29e-5` | 163 s, ignored |
| `p7-chain4-tpp` | cluster | `1.270e-6` | `3.81e-6` | `3.390e-6` | `1.02e-5` | 23 s |
| `p7-dimer-tph` | cluster | `1.795e-6` | `5.39e-6` | `1.123e-6` | `3.37e-6` | 9 s |
| `p7-dimer-tpp` | cluster | `1.679e-6` | `5.04e-6` | `8.195e-7` | `2.46e-6` | 2 s |
| `p8-atom-gw` | Kanamori | `1.634e-5` | `4.91e-5` | `1.620e-5` | `4.86e-5` | 3 s |
| `p8-atom-tph` | Kanamori | `1.067e-5` | `3.21e-5` | `5.955e-5` | `1.79e-4` | 17 s |
| `p8-atom-tpp` | Kanamori | `1.748e-6` | `5.25e-6` | `1.014e-5` | `3.05e-5` | 3 s |
| `p8-chain4-tph` | Kanamori | `3.496e-4` | `1.05e-3` | `2.463e-3` | `7.39e-3` | 127 s, ignored |
| `p8-chain4-tpp` | Kanamori | `3.036e-4` | `9.11e-4` | `9.609e-4` | `2.88e-3` | 18 s |
| `p8-dimer-gw` | Kanamori | `1.007e-4` | `3.03e-4` | `2.002e-4` | `6.01e-4` | 27 s |
| `p8-dimer-tph` | Kanamori | `1.272e-5` | `3.82e-5` | `9.949e-5` | `2.99e-4` | 94 s, ignored |
| `p8-dimer-tpp` | Kanamori | `5.699e-6` | `1.71e-5` | `3.583e-5` | `1.08e-4` | 16 s |

The nine cases that run take 31 s (quick) and 29 s (release) together;
the three ignored ones run with
`env -u FEYNMAN_TEST_PROFILE cargo test --test scale -- --ignored`.

### 1.5 Findings of V1

1. The conjugate-gradient and the Fourier Matsubara solver of
   KadanoffBaym are accurate to first order in the Matsubara step only
   (1.3); the default `fixpoint` is not affected. The library is not
   modified for it (the rule of the project); the two solvers are guarded
   as regressions at their measured error. A note for the README belongs
   to V2.
2. With `method = "cg"` the GW loop of the dimer (`U = 2`, `mu = 1`, the
   solver order 2, `ntau = 32`) stagnates: the run stops after 200
   iterations at an error of `4.6e-9` and exits with code 3
   (`matsubara loop did not converge within 200 iterations`);
   `matsubara_method_names_run` uses `ntau = 64`.
3. `step_tol = 1e-16` alone does not fail the propagation on a small grid:
   the corrector reaches the tolerance there. The propagation fails on its
   iteration cap alone (`step_max_iter`).
4. On the dimer quench under the second Born the start-up loop fails at
   `ntau = 256` (`fourier`) and `512` (`fixpoint`) after 200 iterations at
   an error of `1.7e-13` to `3e-13`: the default `start_tol` lies below the
   rounding floor of the loop on these grids (decision D1, 1.6).
5. The GW loop of the `2 x 2` lattice at half filling (`U = 2`, `mu = 1`)
   is ill-conditioned: 46, 58 and 116 iterations of the three solvers and
   `0.43` between their results. The case M runs at `U = 1`, `mu = 0.7`.
6. The filter `write_golden` of the plan is not a safe regeneration
   command (1.1).
7. `docs/acceptance/golden.md` and the case documents still describe the
   quick-profile goldens with their `*_converges` cases: documentation
   drift for V2.
8. The targets of V1d are met for the suite (56 s in the quick profile)
   and missed by one case (the FLEX contraction, 45 s to 52 s against 40 s):
   the contraction needs the two bases of the Kanamori ratios, and one
   FLEX table of four couplings costs about 5 s per run. In the release
   profile the suite takes 96 s because of `c_quench_conserves`, which is
   not part of V1.

### 1.6 Decisions for the owner

| number | question | until decided | decision |
|---|---|---|---|
| D1 | The default `start_tol` is below the rounding floor of the start-up loop on fine Matsubara grids (finding 4 of 1.5). Loosen the default (for instance to `1e-12`), scale it with `ntau`, or leave it and document the limit? | the default stays; a run on such a grid fails with exit code 3 and its diagnostic | open |
| D2 | With `method = "cg"` or `"fourier"` the auxiliary VIE2 solved by the same method leaves a Matsubara residual of `1.4e-4` to `7.9e-4`, far above `residual_tol` (2.1). Fail such runs at `residual_tol`, skip the check for the two methods, or always solve the VIE2 with the fixed-point solver? | the first implementation failed such runs | **B** (2026-12-07): the auxiliary VIE2 always takes the fixed-point solver; `solver.method` governs the Dyson equation alone |
| D3 | The fixed-point corrections of `vie2_mat` do not solve every kernel in `12` steps (Kanamori TPH on the grid of the quick profile: `4.2e-6` at the solver order 2, diverging at the order 4, 2.1). Keep the hard check and let such runs fail, repeat the solve until the residual meets the threshold with a cap, or give the auxiliary check a looser threshold? | the first implementation failed such runs | **B** (2026-12-07): the solve is repeated with `12`, `24`, `48`, `96` corrections until the residual meets `residual_tol`; an inner error when it stops decreasing or at `96`, so the diverging solve stays an error |
| D4 | 97.4 % of a run of the four-site ring is KadanoffBaym code and 54 % its naive matrix product `mul_acc_c`; the code of Feynman takes 0.25 % and no self-written kernel 0.15 % (5.2). The item V5b is closed by the measurement. Should the matrix product of the library (blocked, or a BLAS backend) become a task of KadanoffBaym, with Feynman documenting the profile? | the profile is recorded in 5.2; nothing is built in Feynman | open |
| D5 | A persistent thread pool cannot reuse the borrowed jobs of the loops in safe std (5.4); re-spawning the threads costs 12-14 % of a lattice run with 4 threads and the imbalance of the static chunks 12-19 % (5.1). Routes: (A) leave it as a documented limit; (B) rewrite the 38 loops to jobs that own their data, with a `'static` pool in std (the estimate of Oracle: three days or more; about 10 % at 4 threads, more with dynamic chunks); (C) a crate with a scoped pool (no `unsafe` in Feynman, a new dependency); (D) the cheaper parts alone: dynamic chunk pulling inside the per-region scope for the imbalance, and small stacks for the spawned threads (both untested). | the measurement and the review are recorded; nothing is built | open |

## 2. Robustness and documentation drift (V2)

### 2.1 The auxiliary solves ((a), decisions D2 and D3)

The Matsubara component of every auxiliary VIE2 (`X`, `T`, `chi`, `D`) is
solved by `solve_vie2_mat` (`src/driver/residual.rs`): the fixed-point
solver of the library, whatever `solver.method` (D2), in solves of `12`,
then `24`, `48`, `96` preconditioned residual corrections while
`max |X + F * X - Q|` exceeds `residual_tol` (D3). The solve is an inner
error (`DriverError::Inner`, exit code 3) when the residual stops
decreasing or at `96` corrections. The five callers are `ladder.rs` (the
cluster GW and ladders), `kpoint_ladder.rs`, `kpoint_pairs.rs` (the pair
basis, which shares the ladder solve), `kpoint_gw.rs` and `migdal.rs`; the
parallel loops return the failure of the first chunk through
`try_for_chunks_with`.

Calibration of one `vie2_mat` call before the change (2026-12-07, the
largest auxiliary Matsubara residual per test binary and per example):

| profile | `fixpoint` | `cg` | `fourier` |
|---|---|---|---|
| quick | every binary and example at or below `2.3e-13`, except Kanamori TPH in `c_quenches_conserve` (finding 2) | `7.9e-4` (`driver`, case M) | `1.4e-4` (`cli`) |
| release | every binary at or below `8.8e-13`, every example at or below `1e-15` | not run | not run |

The examples ran with the default method; the five base configurations
(`cluster`, `lattice`, `holstein`, `hubbard-holstein`, `kanamori`) have no
release preset and exit with code 1 under `--profile release`, as
designed.

Findings:

1. With the default fixed-point solve, `12` corrections put every
   auxiliary solve of the suite and the examples at the rounding level,
   with one exception (finding 2).
2. Kanamori TPH on the grid of the quick profile (`ntau = 24`), case C
   (`U = 1`, `U' = 0.6`, `mu = 1.5`): after the quench of `J: 0.15 -> 0.5`
   the residual is `4.2e-6` at the solver order 2, and the corrections
   diverge at the order 4 (`5.5e3` after `12`, `3.9e9` after `24`;
   `max |X| = 3.7e3` against `max |Q| = 11.7`). Before V2a nothing
   reported it: the conservation drifts of the case (about `1e-4`) are
   structural and did not need a solved T matrix. On the grid of the
   release profile (`ntau = 64`) the same solves converge (`2.0e-13`
   after `12`). With D3 the order 2 converges at the second level, and
   the order 4 is the inner error the case asserts.
3. With `cg` or `fourier` applied to the auxiliary equation the residual
   stays at `1.4e-4` to `7.9e-4`: the first-order error of the two
   solvers (1.3). D2 keeps them for the Dyson equation alone; case M
   measures the same differences as before (`1.4e-3`, `4.7e-4`, `5.3e-12`,
   `1.6e-3`), so the Dyson equation carries them.
4. The plan listed four call sites and missed `kpoint_pairs.rs`; the
   first implementation of V2a checked the residual after the parallel
   loops and missed it too. The compiler found it once the ladder solve
   returned a `Result`; the final implementation checks inside every
   chunk.
5. A threshold of `1e-16` is below the residual of the TPP dimer in the
   release build; the case takes `f64::MIN_POSITIVE`.

Cost: one convolution per solve for the residual, about `8 %` of a
`12`-correction solve. A solve that needs the second level costs
`12 + 24` corrections, since every solve starts from the seed of the
library again (`MatsubaraSeed::solve` overwrites `X`); the schedule
`12, 24, 48, 96` reaches a contraction factor of about `0.75` at
`residual_tol = 1e-8`.

Tests: `solve_vie2_mat_levels` (unit: one call of `12` corrections gives
the solution of the library bit for bit; a threshold no residual can meet
is reported when the residual stalls at `1.1e-16`),
`try_for_chunks_with_returns_the_first_failure` (unit),
`auxiliary_residual_above_the_threshold_is_an_inner_error` and
`auxiliary_solve_takes_the_fixed_point_solver_under_every_method`
(`tests/tpp.rs`), `c_quenches_conserve` (`tests/kanamori_ladder.rs`: TPH
at the order 4 on the quick grid is the inner error; everything else
conserves with unchanged thresholds), case M and
`matsubara_method_names_run` at the default `residual_tol`. The quick
suite: 661 passed, 0 failed, 27 ignored.

### 2.2 The drift baseline ((b), G2)

`run.drift_n` is `max_t |N(t) - N^M| / N^M` over `[0, tmax]` (the
absolute deviation when `N^M <= 0`), computed by
`observables::drift_from`; it was `max_t |N(t) - N(0)| / N(0)` with the
tail `t >= order` dropped. The accuracy of an occupation for the FDT fit
takes the same value. The report carries `run.n_initial = N(0)` as well
(`RunReport::n_initial`), so the part of the drift that the start-up
leaves, `|N(0) - N^M| / N^M`, is visible alone. `drift_e` is unchanged
(its reference `E_tot(0)` is the start-up value by design, PLAN.md 6.1).

No frozen threshold needed to move: the examples (28 cases), the nine
scale inputs of the quick profile and the cli cases pass with the
thresholds of V1, and the drift numbers quoted in the README agree with
the new definition in both presets (re-measured on 2026-12-07:
`holstein-migdal` `9.1e-4 / 3.5e-3` quick and `8.6e-5 / 3.5e-4` release;
`hubbard-holstein-2b-migdal` `6.8e-4 / 2.3e-3` and `7.9e-5 / 3.2e-4`;
`hubbard-holstein-cross` `6.7e-4 / 2.3e-3` and `7.7e-5 / 3.1e-4`;
`lattice-oneshot` `7.1e-2 / 3.2e-2` and `8.8e-2 / 4.2e-2`).

Tests: `drift_from_a_reference` (unit: a constant offset is the drift; a
reference that is not positive is not a normalization).

### 2.3 The configuration ((c), G3)

The plan's wording was wrong in one point. `onsite`, `u`, `up` and `j`
default to `n` zero entries, so a drive of one of them without the
table is valid within `n` (`u.0` of a one-site cluster without `u`
drives the default zero); a drive beyond `n` was silently dropped
before, as was a drive of `hopping.k` or `v.k` without the table. Since
V2c `check_targets` takes the site-orbital count and reports
`drive of <target> beyond the entries of the table` or
`drive of <target>: the table `<key>` is not given` (exit code 1).

After the merge `check_drives` (`src/config/typed.rs`) checks the times
of every drive against `solver.tmax` of the merged file: a ramp (every
shape but a step) needs `0 <= t0 < t1 <= tmax`, a step
`0 <= t0 <= tmax`, and the width of a field is positive; the diagnostics
carry the lines of the merged values, so a preset that shortens `tmax`
under a ramp of the base file is reported too. Every example and scale
input meets the new rule.

Tests: `drive_of_a_table_that_is_not_given` (`src/config/cluster.rs`),
`drives_and_field_are_checked_against_the_grid`
(`src/config/typed.rs`: the lines of the merged file, the preset case, a
ramp up to `tmax` and a step at `tmax` accepted),
`drive_without_a_table_and_outside_the_grid` (`tests/cli.rs`, exit
code 1 with the line).

### 2.4 The FDT fit without a solution ((d), G5)

A probe step whose fit has no solution (`FdtError`: not identifiable,
unresolved, rank deficient, no convergence, degenerate) no longer fails
the run: it gets no row of `fdt.txt`, the report names it
(`run.fdt_failed = <probe steps>`, printed when the list is not empty;
`RunReport::fdt_failed`), `fdt_peaks.txt` is always written, and
`fdt.txt` is left out when every probe step fails; the exit code is 0.
The contract is revised in `docs/acceptance/v2-contracts.md` 5.1 with
its amendment row.

The reproducing configurations are physical; no library-level
construction was needed: the single pole (`SINGLE`, `ATOM`: not
identifiable at every probe step) and the deep ring (`DEEP_RING`:
unresolved). The partial case is new: the ring with the hopping `- 0.5`
and a linear drive of the hopping to zero between `t = 2.0` and
`t = 2.5`, the FDT at `T = 16` (the window before the drive) and at
`T = 84` (the window after it: one pole at `0` in every block); the
first probe step keeps its row (`T_eff = 0.1963`, `n_fit = 4`) and
`run.fdt_failed = 84` (0.4 s).

Tests revised to the new contract: S1-3
(`s1_3_failed_probe_step_does_not_fail_the_run`), S1-5 (exit code 0 and
the report line), S4-1b, S4-2; new S4-5
(`s4_5_failed_probe_step_costs_its_row_alone`). Until 2026-12-07 these
cases asserted the failure of the run.

### 2.5 The documentation drift ((e))

Source remarks: `src/sigma/core.rs` (`reset` drops what the Matsubara
stage alone needed; every approximation keeps its workspace for the
propagation), `src/sigma/mod.rs` (the contract of an auxiliary solve
that does not converge), `src/sigma/kpoint_gw.rs` (eight bosonic blocks,
not seven; a doc line duplicated by the V2a edit removed),
`src/observables/tr_arpes.rs` (the photoemission intensity exists:
`pes_spectrum`, `tr_pes.txt`), `src/sigma/hubbard_holstein.rs` (a
non-local `V` is rejected by the configuration and by `new`; the Migdal
part has no `V`; the second Born part takes bonds; the panic message
says the same), `src/sigma/ladder.rs` (`vertex_spin_flip`:
`V_{(i s), (i s')} = U_i delta_{s, 1 - s'}`), `src/run/execute.rs` and
the README (the drift, with V2b).

Documents: `docs/acceptance/golden.md` (the update of 2026-12-07: the
golden of the profile, the `*_converges` cases gone),
`docs/acceptance/p3-cases.md` (the golden case of P3),
`docs/acceptance/p1-cases.md` (row I, with V2f). README: a note on the
Matsubara solvers (the first-order error of `cg` and `fourier`, the
stagnation of `cg` on the GW dimer at `ntau = 32`), the auxiliary solve
iterated to `residual_tol`, and the limit of the default `start_tol`
(D1, left open by the owner and documented as a limit); the report
lines. Appendix C of `PLAN.md` is left to V13.

Four rustdoc warnings that predate v4 (links to `pulse_field` and
`pulse_potential` through the private module path in
`src/model/cluster.rs` and `src/model/lattice.rs`) became code spans:
`cargo doc --no-deps` has no warning.

### 2.6 `spin_layout` ((f), G17)

`SpinStructure`, `spin_layout` and the unit case
`spin_layout_requires_every_fact` are deleted from `src/greens.rs`: the
layout has been decided by the representation since P1 (`Dense` for a
cluster, `Diagonal` for a lattice, `src/run/grid.rs`) and the function
had no caller outside its own test. The module remark and the sentence
of `PLAN.md` 2.1 now say so: spin-flip terms are outside the scope.

### 2.7 Gates of V2

On `e1daf09` plus the uncommitted changes of V1 and V2, against
KadanoffBaym `9ba596d` (clean tree), measured on 2026-12-07:
`cargo fmt --check` pass; `cargo clippy --all-targets -- -D warnings`
pass; `cargo doc --no-deps` without warnings; quick profile
`env -u FEYNMAN_TEST_PROFILE cargo test` 665 passed, 0 failed, 27
ignored over 33 binaries (5 min 02 s wall); release profile
`FEYNMAN_TEST_PROFILE=release cargo test --release` 665 passed, 0
failed, 27 ignored (454 s of binary time). 657 (V1) + 4 (V2a: two
integration cases and two unit cases) + 1 (V2b) + 3 (V2c) + 1 (V2d)
- 1 (V2f) = 665. D1 stays open in the table of 1.6.

## 3. Report, output and command line (V3)

| Stage | Files | Cases | Measured values | Golden | Gates |
|---|---|---|---|---|---|
| V3a | `src/config/typed.rs` (`Display for Config`), `src/app/feynman.rs` | `tests/cli.rs::summary_echoes_the_solver_settings`, `config::typed::tests::summary_lists_every_field`, `solver_controls_are_read` | the summary carries the eleven `solver.*` lines after `solver.mode` (`method`, `mats_tol`, `mats_max_iter`, `mix`, `anderson`, `start_tol`, `start_max_iter`, `step_tol`, `step_max_iter`, `step_mix`, `residual_tol`); the binary prints and flushes it before the run, so it is on stdout when the run fails | none | pass |
| V3b | `src/run/output.rs` (`summary`), the three run functions | `tests/cli.rs::summary_file_is_the_first_file`, `tests/examples.rs` (E1), `tests/observables.rs` (S1-1, N4) | `summary.txt` is the dry-run summary plus `feynman.version = 0.1.0`: the first file and the first `run.file` line of every run; the output directory is created before the solve | none | pass |
| V3c | `src/config/typed.rs` (`Output`, `read_output`, `check_selection`), `src/run/output.rs` (`components` with a name) | `tests/cli.rs::sigma_files_follow_the_green_files_and_vanish_under_hf`, `sigma_selection_errors`, `config::typed::tests::output_selection` | `sigma_blocks` and `sigma_elements` give `sigma_k{k}_s{spin}.txt` and the four tables of an element after the files of `G`, with the headers of the tables of `G`; under the Hartree-Fock theory every number of the self-energy is zero | none | pass |
| V3d | `src/run/output.rs` (`failure`), the three run functions | `tests/cli.rs::failed_run_dumps_its_diagnostic_and_the_green_blocks` | a failed solve leaves `summary.txt`, `failure.txt` (`error`, `stage`, `kb_step`, `t`) and the Green's blocks of `blocks`, no table; the GW dimer with `step_max_iter = 1`: `stage = propagate`, `kb_step = 4`, `t = 0.15000000000000002`; exit code 3 | none | pass |
| V3e | `src/driver/diagnostics.rs` (new), `event.rs` (`Phase::EquationResidual`), `residual.rs` (`DysonResidual::equation`, `equation_residual`), `solve.rs`, `oneshot.rs`, `src/run/statistics.rs` (new), `src/run/execute.rs` | `tests/cli.rs::diagnostics_report_the_equation_residual_and_the_statistics` (both solver modes), `tests/observables.rs::s1_1b_statistics_only_with_the_diagnostics`, `run::statistics::tests::collector_counts_the_iterations` | the 2B dimer at `nt = 24`, `order = 2`, `U = 2`: equation residual `5.9e-13` (step 10), `1.0e-12` (step 20), `2.3e-14` (step 24); the one-shot mode `1.1e-14`, `1.8e-14`, `1.3e-14`; `run.iter_matsubara = 19`, `run.iter_start = 9`, `run.iter_step_max = 7`, `run.iter_step_mean = 6.091` | none | pass |
| V3f | `src/app/feynman.rs` | `tests/cli.rs::help_and_version_options`, `option_value_may_follow_an_equals_sign` | `--help`/`-h` and `--version`/`-V` exit with 0, also next to other arguments; `--opt=value` equals `--opt value`; the exit code comes from the labelled `Failure` enum (`Usage`, `Config`, `Run`), no message prefix | none | pass |

Notes.

1. API: `run::execute_with(config, log, driver::Diagnostics)` runs
   with the diagnostics, `execute` without;
   `driver::solve_with_sigma_diagnostics` and
   `driver::solve_one_shot_diagnostics` report the equation residual of
   every tenth propagation step (`driver::RESIDUAL_STEP`) and of the last
   one; the two functions without the suffix delegate with the
   diagnostics off. `RunReport::statistics` is `Some` only with the
   diagnostics.
2. The report carries `run.time_matsubara`, `run.time_start`,
   `run.time_propagate` (wall-clock seconds), `run.iter_matsubara`,
   `run.iter_start`, `run.iter_step_max`, `run.iter_step_mean` with the
   diagnostics alone; the rest of the report is byte for byte the one
   without them (asserted in both solver modes). The times are collected
   from the events of the driver (`run::Statistics`): the last event of
   the Matsubara stage and of the start-up block end the two stages.
3. Default output: the only change of a run without the new keys is
   `summary.txt` and its `run.file` line. `summary.txt` is the summary of
   its own configuration, so the cases that compared every file of two
   configurations (S1-1 with and without an empty `list`, N4 with one and
   two threads) now compare it against the configuration it belongs to
   or leave it out; E1 lists it first.
4. The equation residual of the diagnostics is the largest of the
   retarded, left-mixing, lesser and boundary residuals over the blocks
   (`DysonResidual::equation`); the Matsubara component and the lesser
   start-up block are not solved equations. It is taken right after the
   residual check of the step, when `Sigma` and `h_eff` are those of the
   accepted iterate, so it costs no extra evaluation of the self-energy.
5. A failed run prints the summary on stdout before the diagnostic on
   stderr; `assert_run_failure` of `tests/cli.rs` asserts the summary and
   the absence of `run.file` lines.
6. Deviations from the plan:
   - (d) the dump carries a `t` line computed from the KB step
     (`(kb_step - 1) dt`, `0` on the Matsubara axis); an error of the dump
     itself is not reported, the failure of the solve is.
   - (e) `--diagnostics` is also wired into the one-shot mode, where the
     plain run prints nothing on stderr (no residual is checked there).
   - (f) the usage text lists the options on separate lines; the value of
     `--opt=` shares the slot of `--opt value` for the three valued
     options only (`--dry-run=1` and an unknown option are usage errors).

### 3.7 Gates of V3

On `e1daf09` plus the uncommitted changes of V1 to V3, against
KadanoffBaym `9ba596d` (clean tree), measured on 2026-12-07:
`cargo fmt --check` pass; `cargo clippy --all-targets -- -D warnings`
pass; `cargo doc --no-deps` without warnings; quick profile
`env -u FEYNMAN_TEST_PROFILE cargo test` 675 passed, 0 failed, 27
ignored over 33 binaries (286 s of binary time); release profile
`FEYNMAN_TEST_PROFILE=release cargo test --release` 675 passed, 0
failed, 27 ignored (470 s of binary time, 1 min 47 s of compilation).
665 (V2) + 8 (the cases V3a to V3f of `tests/cli.rs`) + 1 (`s1_1b`) + 1
(the collector of `src/run/statistics.rs`) = 675. D1 stays open in the
table of 1.6.

## 4. Solver (V4)

| Stage | Files | Cases | Measured values | Golden | Gates |
|---|---|---|---|---|---|
| V4a | `src/config/typed.rs` (`residual_stride`), `src/driver/solve.rs` (the check every `residual_stride`-th propagation step) | `tests/driver.rs::residual_stride_skips_checks_and_leaves_g_unchanged`, `config::typed::tests::solver_controls_default`, `solver_controls_are_read`, `controls_out_of_range_are_reported`, `tests/cli.rs::summary_echoes_the_solver_settings` | order 3, 12 steps: with `residual_stride = 3` the propagation reports its residual at the KB steps 5, 8 and 11 alone; `G` equals the one of the default stride within `1e-14`; the self-energy evaluations of the propagation drop by 9 with the stride 0 and by 6 with the stride 3 | the default stride is 1: the goldens are unchanged | the four gates (4.6) |
| V4b | `src/driver/solve.rs` (the buffer of the previous iterate doubles as the copy of the residual checks; the driver holds three GreenSets instead of four) | the goldens of every profile, byte for byte | peak resident set size of the release binary on lattice GW 8 x 8, `nt = 100`, `ntau = 100`, 4 threads: 340,108 kB after against 381,776 kB before (-10.9 %); the wall-clock time 21.9 s against 27.0 s (the machine is shared, plus or minus 15 %) | bit-identical | the four gates |
| V4c | `src/config/typed.rs` (`step_anderson`), `src/driver/solve.rs` (`step_vector`, `set_step_vector`, the accelerator of the corrector loop with the history of the step alone) | `tests/driver.rs::step_anderson_accelerates_the_corrector_loop` | the table below | the default `step_anderson = 0` keeps the linear mixing: the goldens are unchanged | the four gates |
| V4d | `src/greens.rs` (`multi_into`, `difference` and `opposite` from the flat indices without buffers), `src/model/lattice.rs` (the grid is built once, `grid()` returns a reference), `src/sigma/kpoint_hf.rs` (`Core` caches `-q` and, up to `nk = 2048`, `k - q`) | `sigma::kpoint_hf::tests::cached_indices_equal_the_formulas_of_the_grid` | Migdal on the 4 x 4 lattice, release grid, 4 threads: the propagation takes 3.60-4.17 s after against 4.33-4.69 s before; the two-orbital 4 x 4 lattice under the second Born (the case of (e)) runs in 6.6-7.2 s against 9.3-9.5 s | bit-identical (`lattice`, `holstein`, `lattice_bonds`, `threading`, `peierls`) | the four gates |
| V4e | `src/observables/spectrum.rs` (`wigner_elements`, `spectral_diagonal`, the element list of `padded_transform`), `tr_arpes.rs` (`tr_arpes_rows_with`), `src/run/observables.rs` | `observables::spectrum::tests::u5_diagonal_spectrum_matches_the_full_one`, the goldens of `dos`, `ldos`, `dos_t`, `fdt`, `quasiparticle`, `tr_arpes`, `tr_pes` | the two-orbital 4 x 4 lattice under the second Born (`nt = 100`, `dos` and `ldos` at the step 50, window 16, `nfft = 4096`): the observables take 0.09-0.16 s of a 6.6-7.2 s run after against 0.15-0.2 s of 9.3-9.5 s before | byte for byte (the diagonal equals the one of the full transform) | the four gates |

Notes.

1. (a) The cadence counts from the first propagation step: with
   the stride `n` the steps `k + 1`, `k + 1 + n`, ... are checked and the
   last step is checked only when it falls on the cadence; the stride `0`
   checks no propagation step. The Matsubara stage and the start-up
   block keep their check. Under `--diagnostics` the equation residual
   of a probe step evaluates the self-energy of the step even when the
   check is skipped, so the diagnostics cost what they costed in V3.
2. (b) The buffer of the previous iterate is free once a stage has
   converged: the residual checks copy `G` into it and solve there. The
   copy and the solve of a check are the same work as before; the
   numbers of the self-energy evaluations and of the iterations are
   unchanged (the goldens and the counts of `run.iter_*` agree).
3. (c) The calibration (the release profile, 4 threads, the largest and
   the mean number of corrector iterations of a propagation step):

   | case | `step_mix = 1` | `step_mix = 1`, `step_anderson = 3` | `step_mix = 0.5` | `step_mix = 0.5`, `step_anderson = 3` |
   |---|---|---|---|---|
   | lattice 2B, 4 x 4 quench | 6 / 5.07 | 6 / 5.08 | 29 / 26.9 (10.0 s) | 9 / 7.1 (3.9 s) |
   | lattice GW, 4 x 4 quench | 6 / 5.01 | 6 / 5.03 | 29 / 27.0 (17.0 s) | 9 / 6.9 (5.9 s) |
   | cluster GW, dimer quench | 5 / 3.71 | 6 / 3.73 | 23 / 19.7 (85.9 s) | 7 / 4.6 (32.5 s) |
   | cluster 2B, dimer quench | 5 / 3.52 | 6 / 3.55 | 24 / 19.0 (52.4 s) | 7 / 4.4 (23.7 s) |
   | Kanamori TPP, two-orbital atom | 6 / 4.06 | 6 / 4.01 | 24 / 16.3 (103.7 s) | 8 / 5.1 (67.6 s) |

   At the default `step_mix = 1` the acceleration changes nothing, also on
   the seven cases not in the table (`lattice-gw-pulse` 5 / 4.65 either
   way, `lattice-tpp` 6 / 5.27 against 6 / 5.18, `lattice-toa` 6 / 5.09
   against 6 / 5.14, `cluster-tph` 5 / 3.48 against 5 / 3.49, Kanamori
   TPH 7 / 4.35 against 7 / 4.23, `holstein-migdal` 4 / 4.00 either way,
   `hubbard-holstein-2b-migdal` 5 / 4.53 either way): the plain corrector
   is a fast contraction there. The documented cases with fewer
   iterations are the ones with `step_mix = 0.5`, the regime the mixing
   exists for. In the test the instantaneous self-energy takes 37-38
   iterations per step at `step_mix = 0.5` without and 6 with the
   acceleration, GW on the 2 x 2 lattice 206 against 56; the solutions
   agree within `10 step_tol` and the accelerated solve gives the same
   `G` with one and with four threads.
4. (d) The table of the differences holds `nk^2` entries up to
   `2^22` (16 MiB of `u32`); beyond, `Core::difference` computes the
   index from the lattice without a buffer. `kpoint_pairs::total` still
   allocates three vectors per call; it is outside the item and is noted
   for a later pass.
5. (e) The observables that read the diagonal alone (`dos`, `ldos`,
   `dos_t`, `fdt`, the cluster `quasiparticle`) take the diagonal
   transform, `tr_arpes` and `tr_pes` build the spectra of the selected
   k points alone; the two-sided lesser transform of `fdt` and the
   self-energy transforms of `quasiparticle` and `self_energy` keep
   every element. The share of the observables is 1.5-2 % of the wall
   in the heaviest configuration built, so the wall-clock gain of the
   pruning is within the noise of the machine; the FFT count of the
   diagonal observables halves for two orbitals (`d^2` to `d` per
   block).
6. The summary echoes thirteen `solver.*` lines: `solver.residual_stride`
   and `solver.step_anderson` follow `solver.residual_tol`.

Deviations from the plan (the numbering continues in section 10 of the
plan file).

15. (a) The last propagation step is not checked on its own when the
    stride skips it; the plan fixes the cadence from the first step
    alone and says nothing of the last one.
16. (b) The peak resident set size is the one `/usr/bin/time -v` reports
    for the whole binary, the approximation workspaces included: the
    driver saves one of its four GreenSets, which is 10.9 % of the
    process.
17. (c) The acceleration pays with `step_mix < 1` only; at the default
    it changes nothing (the maximum grows by one iteration on two
    cases). The README says so.
18. (d) `MomentumGrid::difference` and `opposite` compute from the flat
    indices; `multi_into` is the entry without a buffer. The
    `Lattice` owns its grid, so `grid()` returns a reference.
19. (e) The plan names the readers of the diagonal of the spectral
    function; the lesser and self-energy transforms beside them are
    left as they were.
20. The plan's test "`stride = 3` against the default within `1e-14`"
    holds exactly (the check does not touch `G`); the count of the
    self-energy evaluations is asserted through the `step` calls of
    the approximation.

### 4.6 Gates of V4

On `e1daf09` plus the uncommitted changes of V1 to V4, against
KadanoffBaym `9ba596d` (clean tree), measured on 2026-12-08 (00:39 to
00:59): `cargo fmt --check` pass; `cargo clippy --all-targets -- -D
warnings` pass; `cargo doc --no-deps` without warnings; quick profile
`env -u FEYNMAN_TEST_PROFILE cargo test` 679 passed, 0 failed, 27
ignored over 33 binaries; release profile
`FEYNMAN_TEST_PROFILE=release cargo test --release` 679 passed, 0
failed, 27 ignored (577 s of binary time). 675 (V3) + 2 (S1, S2 of
`tests/driver.rs`) + 1 (D1 of `src/sigma/kpoint_hf.rs`) + 1 (U5 of
`src/observables/spectrum.rs`) = 679. No new decision: the two keys are
opt-in (`step_anderson`) or keep the default behaviour (`residual_stride
= 1`); D1 stays open in the table of 1.6.

## 5. Parallel overhead and in-block parallelism (V5)

Both items of the stage are measured before anything is built, as the
plan asks. The measurements were taken on 2026-12-08 between 01:03 and
01:10 on the shared machine (a load average of 7 to 10 from other
processes).

### 5.1 The cost of re-spawning the threads of every parallel region (a)

Case: the 4 x 4 lattice under the second Born, `nt = 200` on the quick
grid otherwise, the dev profile (`opt-level = 3`), through
`run::execute`. The two loops of `src/driver/threading.rs` carried a
temporary instrumentation behind `FEYNMAN_REGION_STAT` (removed after
the measurement): the number of regions, the wall-clock time inside
`std::thread::scope`, and the duration of every chunk. The overhead of
a region is its wall-clock time minus its longest chunk (the spawn of
the threads, their wake-up and the join); the imbalance is the longest
chunk minus the mean chunk.

| threads | wall | regions | in the regions | longest chunks | sum of the chunks | overhead | per region | imbalance | speed-up of the chunks |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 6.59 s | 5581 | 6.34 s | 5.95 s | 10.60 s | 0.39 s = 5.9 % | 69 us | 0.65 s | 1.78 |
| 4 | 5.00 s | 5581 | 4.77 s | 4.08 s | 12.59 s | 0.69 s = 13.7 % | 123 us | 0.94 s | 3.08 |
| 8 | 3.98 s | 5581 | 3.74 s | 2.73 s | 14.70 s | 1.00 s = 25.3 % | 180 us | 0.89 s | 5.39 |
| 4 (repeat) | 4.45 s | 5581 | 4.22 s | 3.68 s | 11.62 s | 0.55 s = 12.3 % | 98 us | 0.77 s | 3.16 |
| 2 (repeat) | 6.33 s | 5581 | 6.13 s | 5.75 s | 10.41 s | 0.37 s = 5.9 % | 67 us | 0.55 s | 1.81 |

The microbenchmark of a region (`std::thread::scope` with as many
spawned threads doing a busy wait of the given length, 3000 regions):
46, 86 and 158 us per region of 2, 4 and 8 idle threads; 49-87 us,
90-124 us and 155-271 us of overhead with 20 us to 1 ms of work per
thread. The numbers of the run agree with it: about 28 regions per
propagation step (five phases of the self-energy, the Dyson solve and
the residual check, per corrector iteration).

The share is above the 5 % of the plan at every thread count from 2
on: the stage does not stop at the measurement. The imbalance of the
static chunks (one chunk per thread, cut by the index of the k point)
costs a further 12-19 % of the run; it is not part of item (a).

### 5.2 The share of the self-written kernels in a step (b)

Case: the ring of four Hubbard sites (the dense block of eight
spin-orbitals), the quench `U: 0 -> 2` at half filling, `nt = 200`,
`ntau = 64`, one thread, the release profile with debug information,
under `perf record -g` (105 s for GW, 96 s for TPP). The self time of
the leaf symbols:

| symbol | GW | TPP |
|---|---|---|
| `kadanoffbaym::linalg::mul::mul_acc_c` (the matrix products of the library) | 54.3 % | 54.5 % |
| `kadanoffbaym::convolution::less::incr_lmix_rmix_buf` | 14.2 % | 14.4 % |
| `kadanoffbaym::vie2::timestep::vie2_less_core` | 6.5 % | 6.8 % |
| `kadanoffbaym::linalg::mul::mul_acc` | 6.2 % | 6.5 % |
| `kadanoffbaym::dyson::timestep::dyson_less_core` | 4.8 % | 5.2 % |
| `kadanoffbaym::convolution::less::incr_less_adv_buf` | 4.4 % | 4.5 % |
| `lu_solve`, `BlockSolver::solve_core`, `dyson_timestep_ret_ws`, `mat_mul`, `vie2_timestep_ret_ws` | 4.6 % | 4.5 % |
| every symbol of the `feynman` crate together | 0.25 % | 0.20 % |
| libm, libc, the runtime | 1.9 % | 1.8 % |

No kernel of `src/kernels` (`bubble*`, `exchange*`, `sunset`,
`hadamard`) reaches 0.15 % of the samples: 97.4 % of a run of the ring
are the convolutions, the matrix products and the solvers of
KadanoffBaym, 0.25 % the code of Feynman. The share of the self-written
kernels is far below the 50 % of the plan: item (b) delivers the
measurement alone, no kernel is split for an in-block parallel loop.
The finding is recorded for the owner in the table of 1.6 (D4): the
time of a cluster run is the time of the library, and the first lever
is its matrix product `mul_acc_c`.

### 5.3 The design of the thread pool of (a), for the review of Oracle

Constraints: `std` only, no `unsafe`, the numerics unchanged (the same
chunks and the same closure per chunk, so the goldens stay
bit-identical and the thread-equivalence tests stay as they are), and
a single block or `threads = 1` never starts a thread.

1. `driver::Pool<'env>` replaces the per-region `std::thread::scope`:
   `Pool::new(scope, threads)` starts `threads - 1` workers inside one
   `std::thread::scope` that encloses the whole solve; the calling
   thread is a worker too. The variant `Pool::Single` has no worker and
   runs every chunk inline (it is a constant, `Pool::SINGLE`, for
   `threads = 1`, for hand-made contexts and for the unit tests).
2. The queue is `Mutex<State<'env>>` with `VecDeque<Box<dyn FnOnce() +
   Send + 'env>>`, a count of the jobs running and a shutdown flag,
   plus a `Condvar`. A worker locks, pops a job or waits (a short spin,
   then a park), runs it unlocked, decrements the count and notifies
   when the queue is empty and nothing runs. The pool is not reentrant:
   a job must not call the pool.
3. Ownership: a job owns the disjoint subslices of the states of its
   chunk and its item of the workspaces (cut with `split_at_mut` as
   today) and shares the closure by reference. A loop pushes one job
   per chunk beyond the first, then pops and runs jobs itself until the
   queue is empty and the count is zero, and returns only then: nothing
   of a loop outlives it, and the jobs coerce to the `'env` of the
   queue because a trait object with a shorter lifetime is a subtype.
3. The interface: `SolverContext<'a>` gains `pool: &'a Pool<'a>` and a
   method `with_pool`; the three loops and the fallible one become
   methods of `Pool` without the `threads` argument
   (`pool.for_chunks_with(states, workspaces, f)`), `pool.threads()`
   keeps the sizing of the per-chunk workspaces (`n_chunks`) identical;
   the functions of the approximations that take `threads: usize`
   today take `&Pool`. `run::execute::drive` opens the scope and hands
   the context with the pool to the solve; the public
   `solve_with_sigma` keeps its signature and runs inline on a context
   without a pool (documented). `tests/util` opens the scope in
   `Run::solve` and `LatticeRun::solve` with the threads of the solver,
   so the thread-equivalence cases keep the workers; the 44 context
   literals of the unit tests take `&Pool::SINGLE`.
4. The chunking is the one of today (`chunks(threads, len)`), so the
   workspaces per chunk of GW and of the ladders do not change; the
   imbalance of 5.1 stays and is noted for a later pass (finer chunks
   need a workspace per finer chunk).
5. The expected cost of a region is `threads - 1` pushes with a wake-up
   and one wait: 20-40 us against 100-120 us today, about 0.4 s of the
   4.45 s of the measured case with 4 threads (10 %) and 0.7 s of
   3.98 s with 8 threads; the acceptance is the share below 5 % under
   the instrumentation of 5.1, the goldens bit-identical and the
   thread-equivalence cases unchanged.

### 5.4 The review of Oracle: blocked, and the consequence

Oracle reviewed the design of 5.3 for blocking problems on 2026-12-08
(one round, as the plan asks). The four items were checked against the
code before being recorded:

1. The job lifetimes do not fit the queue. A job is a
   `Box<dyn FnOnce() + Send + 'b>` with the lifetime `'b` of its
   borrows, and a trait object is covariant in its lifetime from the
   longer to the shorter only; `'b` is the frame of the loop call. GW
   hands the loop a `Vec` of borrows built per call (`kpoint_gw.rs`,
   the `blocks` of the `polarize` phase), the driver reborrows `sigma`,
   `h_eff` and the Dyson workspaces of every iteration
   (`solve.rs`, the propagation), and the fallible loop borrows a local
   error slot (`threading.rs`, `try_for_chunks_with`). A 15-line
   program that pushes a job borrowing the argument of a nested call
   into a queue created inside the scope is rejected with `error[E0621]`
   (lifetime `'env` required). The sentence of 5.3, "a trait object
   with a shorter lifetime is a subtype", was wrong. A persistent pool
   in safe std therefore needs jobs that own their data: the states of
   a chunk moved in and their results returned at the barrier, and the
   shared inputs owned (an `Arc` per iteration): every one of the 38
   loops rewritten, and the phase code of the approximations with it.
2. The completion and the shutdown can deadlock: a job that panics
   skips the decrement of the running count, a caller that panics
   skips the drain, a normal `Err` can leave parked workers while the
   scope joins. The protocol has to be panic-safe on both paths, to
   join every job before a panic propagates, to wake every worker on
   every exit, and to broadcast on completion so that an idle worker
   cannot take the only wake-up of the caller.
3. `tests/threading.rs` (`solve_lattice`) and the one-against-four
   comparison of `tests/driver.rs` call `solve_with_sigma` directly:
   under 5.3 they would have received a context without a pool and
   would have run on one thread without anyone noticing.
4. A cluster passes one block with any configured thread count: the
   inline path has to be chosen before a worker starts.

The consequence: item (a) delivers the measurement. A persistent pool
that reuses the borrowed jobs of today does not exist in safe std; the
routes that remain (owned jobs in every loop, a crate with a scoped
pool, or `unsafe`) carry a cost or a policy question beyond the stage,
so the decision goes to the owner: D5 in the table of 1.6. The design
of 5.3 stays as it was reviewed; items 2 to 4 of the review are the
conditions any later implementation has to meet.

| Stage | Files | Cases | Measured values | Golden | Gates |
|---|---|---|---|---|---|
| V5a | none: the temporary instrumentation of `src/driver/threading.rs` was restored from its checkpoint and the temporary measurement of `tests/` deleted | none kept | the table of 5.1: 5.9 % of the run with 2 threads, 12.3-13.7 % with 4, 25.3 % with 8; 5581 regions at `nt = 200` | unchanged | the four gates (5.5) |
| V5b | none | none kept | the profile of 5.2: 97.4 % KadanoffBaym, 0.25 % Feynman, no self-written kernel above 0.15 % | unchanged | the four gates |

### 5.5 Gates of V5

No source file of the stage survives, so the gates ran on the tree of
V4 (the two files the instrumentation touched were restored byte for
byte): on `e1daf09` plus the uncommitted changes of V1 to V5, against
KadanoffBaym `9ba596d` (clean tree), measured on 2026-12-08 (01:18 to
01:39): `cargo fmt --check` pass; `cargo clippy --all-targets -- -D
warnings` pass; `cargo doc --no-deps` without warnings; quick profile
679 passed, 0 failed, 27 ignored over 33 binaries (416 s of binary
time); release profile 679 passed, 0 failed, 27 ignored (630 s of
binary time). The decisions open after the stage: D1, D4 and D5.

## 6. Observables and spectrum methods (V6)

The stage changes three column sets (the goldens regenerated below), adds
the observables `matsubara_spectrum` and `two_particle` and the key
`window_shape`. The interface is `docs/acceptance/v4-contracts.md`
(sections 1 to 5). Measured on 2026-12-08 on the shared machine.

### 6.1 Several probe steps ((a), G21)

* Files: `src/config/observables.rs`, `src/run/observables.rs`,
  `tests/observables.rs`, `README.md`, `docs/acceptance/v4-contracts.md`
  section 1.
* `t` is an array for `ldos`, `dos` and `quasiparticle` too (a single
  value is still accepted): `ldos.txt` is `# t omega site orb A` for a
  cluster and `# t omega orb A` for a lattice-type model, `dos.txt` is
  `# t omega A`, one block per probe step in the order of `t`; the
  column sets of `quasiparticle.txt` carry `t` and are unchanged.
* Deviation from the plan: the `t` column stands in front of the columns
  of the earlier file (`omega site orb A`), so the header of a cluster
  is `t omega site orb A`, not `t site omega A` as the plan wrote.
* Case S3-5 (`s3_5_several_probe_steps_and_windows`): two probe steps
  give two blocks in order with the row count of one step each.
* Goldens regenerated by their named writers: `v2-dos-ring`,
  `v2-ldos-ring`.

### 6.2 The orbital-resolved momentum spectra ((b), G22)

* Files: `src/config/observables.rs`, `src/config/typed.rs`,
  `src/run/observables.rs`, `src/observables/spectrum.rs`,
  `src/observables/tr_arpes.rs`, `tests/observables.rs`,
  `tests/tr_arpes.rs`, `tests/tr_pes.rs`, `tests/self_energy.rs`.
* `orbs` selects the site-orbitals; the `orb` column follows `k` in
  `tr_arpes.txt`, `self_energy.txt`, `tr_pes.txt` and the lattice rows
  of `quasiparticle.txt`; the condition of one site-orbital per cell is
  gone (`v4-contracts.md` section 2).
* Case W3-4 (`w3_4_orbital_spectra_sum_to_the_trace`): on a lattice
  with a two-site-orbital cell the spectra of the two orbitals sum to
  the trace of the full matrix spectrum, frequency by frequency, within
  `1e-12`. W3-1, W3-2 and W3-3 cover the two-orbital lattice with `dos_t`
  and the optical response, the peaks of the free dimer and the
  quasiparticle rows. A single-orbital lattice keeps its values: the
  other goldens were not regenerated.
* Goldens regenerated: `v2-tr-arpes-ring`, `v2-quasiparticle-ring`.
  Suites: `tr_arpes` 10 / 0, `tr_pes` 3 / 0, `self_energy` 5 / 0.

### 6.3 The window shape ((c), G23)

* Files: `src/observables/spectrum.rs` (`WindowShape`, the `*_shaped`
  transforms), `src/observables/optical.rs`, `src/config/observables.rs`,
  `src/run/observables.rs`, `tests/observables.rs`, `README.md`.
* `window_shape` is `hann` (the default), `blackman` or `rect` for every
  Wigner transform; `tr_pes` is excluded; the report echoes the key when
  it is not `hann` (case S3-5).
* Case U6 (`u6_windows_keep_the_sum_rule_and_the_peaks`): a free block
  of two orbitals with the poles `1.5` and `- 0.5`, the window 40,
  `nfft = 256`: the sum rule of every diagonal element is `1.000000000`
  (within `1e-6`) and the larger pole sits at `- 0.4909` for the three
  windows alike, within one frequency spacing (`0.0245`).

### 6.4 The Pade spectrum ((d), G23)

* Files: `src/observables/pade.rs` (new), `src/observables/mod.rs`,
  `src/config/observables.rs` (`ObservableKind::MatsubaraSpectrum`,
  `PadeSpec`), `src/config/typed.rs`, `src/run/observables.rs`,
  `tests/observables.rs` (W3-5 to W3-9), `tests/cli.rs`, `README.md`,
  `v4-contracts.md` section 4.
* Cases: W3-5 the free dimer (weight `1 - 6.4e-7` on `ntau = 128`); W3-6
  the Hubbard atom at `U = 0` against the Lehmann peaks of the exact
  diagonalization (`1 - 5.5e-8`); W3-7 the Hartree-Fock ring against
  `tr_arpes` in the stationary state (the peaks within `0.021`, weight
  `2 - 2.2e-7` on `ntau = 256`); W3-8 the Holstein table (`2 - 1.2e-7`,
  `ntau = 256`); W3-9 the parameters. The unit tests of `pade.rs` carry
  the error table of the transform of the grid and the free level
  (`1 - 9.3e-9`).
* Deviation from the plan, recorded: a continuum is not resolved at the
  accuracy of the transform of the grid (two levels and a small bump:
  an error above the height of the peaks, with exact Matsubara values as
  well; the unit test `a_small_continuum_is_not_resolved`). The fraction
  grows by one level while its values at the output points change by more
  than `1e-9` relative and stops there (a finite sum of levels is
  complete at its own length); the three tests of the plan pass as
  written. Two refinements were measured and dropped: a Richardson
  extrapolation of the lowest frequencies (five times better, half the
  usable range) and a length chosen by validation or by stability (not
  reliable: on the continuum the smallest error is at the length 3 where
  the stability criterion picks 38). The README and the contract state
  the limitation.

### 6.5 The two-particle quantities ((e), G6)

* Files: `src/sigma/auxiliary.rs` (new: `AuxQuantity`, `AuxChannel`,
  `AuxBasis`, `Auxiliary`, `channel_pair`), `src/sigma/core.rs`
  (`SelfEnergy::auxiliaries`, an empty default), `src/sigma/mod.rs`, and
  the method in `gw.rs`, `tpp.rs`, `tph.rs`, `toa.rs`, `flex.rs`,
  `kanamori_ladder.rs`, `kanamori_third.rs`, `kpoint_gw.rs`,
  `kpoint_ladder.rs`, `kpoint_pairs.rs`, `kpoint_tpp.rs`,
  `kpoint_tph.rs`, `kpoint_toa.rs`, `kpoint_flex.rs`, `migdal.rs`,
  `hubbard_holstein.rs`; `src/sigma/pairs.rs` keeps the labels of its
  pairs and `src/sigma/kpoint_pairs.rs` its pair types; `src/config/
  observables.rs` (`ObservableKind::TwoParticle`, `TwoParticleSpec`),
  `src/config/typed.rs` (`auxiliary_channels`, `check_two_particle`),
  `src/run/approximation.rs` (`reference()`), `src/run/cluster.rs`,
  `lattice.rs`, `holstein.rs`, `src/run/observables.rs`
  (`ObservableInput.approximation`, `two_particle_file_rows`);
  `tests/two_particle.rs` (new); `README.md`, `golden.md`,
  `v4-contracts.md` section 5.
* The quantities, the channels and the block of every approximation are
  the table of `v4-contracts.md` 5.3; the golden
  `v4-two-particle-gw-dimer` (4096 rows, a fixed grid, the same file in
  both profiles) is written by
  `cargo test --test two_particle write_golden_two_particle -- --
  ignored`.

| case | check | measured |
|---|---|---|
| T1 | the file of the GW dimer is the golden; the summary names the selection | 4096 rows |
| T2 | the zero-order moment of `chi` is the equal-time value of the block read through `auxiliaries()`; the rows are the Wigner transform of that block | `1.6e-15`; `6.7e-15` |
| T3 | `screened` scales with the square of the vertex (two weak couplings), equals `u^2 chi` of the opposite spin-orbital, and equals the first term `V Q V` | `1.8` per cent; `5.6e-17`; `3.6` and `1.8` per cent (the bound 5 per cent) |
| T4 | the momentum-space ladder: the `(q, spin)` blocks in order | 8 blocks |
| T5 | with a bond `v`: the pair basis, `m = 5`, the `spin` column `-1` | 40 element blocks |
| T6 | the channels of `gw` and `flex` in momentum space | 6 and 22 blocks |
| T7 | the on-site ladder of the atom is the `2 x 2` spin-orbital block | |
| T8 | one and two threads give the same file | byte for byte |
| T9 | the invalid selections are configuration errors with the cause | the exit code 1 |

* Deviations from the plan:
  1. `quantity` and `channel` take a name or an array: one file carries
     several blocks, as the two columns of the plan's column set imply.
  2. On a lattice `gw` may be selected together with `charge` or `spin`
     (the common selection of both quantities): the illegal combination
     of the plan is `gw` alone with `chi` selected.
  3. The range of an element is checked after the solve (the exit code
     3): the dimension of a block is known there alone; the keys and the
     channels are checked in the configuration (the exit code 1).
  4. On a lattice `screened` exists for `gw` and the two ladders, not
     for `charge` and `spin`: the approximation does not keep it.
  5. The first term `V Q V` of the plan is checked with `Q` read as the
     `chi` of the vanishing coupling, the same pairwise contraction of
     the free propagator through the approximation itself.
  6. The stale rustdoc link of V6b in `src/observables/optical.rs` was
     fixed for the `cargo doc` gate.

### 6.6 Gates of V6

On `e1daf09` plus the uncommitted changes of V1 to V6, against
KadanoffBaym `9ba596d` (clean tree), measured on 2026-12-08 (04:06 to
04:20, a load average of 9 to 12 from other processes): `cargo fmt
--check` pass; `cargo clippy --all-targets -- -D warnings` pass; `cargo
doc --no-deps` without warnings; quick profile 705 passed, 0 failed, 28
ignored over 34 binaries (about 5 minutes); release profile 705 passed,
0 failed, 28 ignored (about 9 minutes). The 28 ignored cases are the
golden writers. The decisions open after the stage: D1, D4 and D5.
