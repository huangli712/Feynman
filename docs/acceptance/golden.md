# Golden standards: the re-check of P15

Scope (PLAN.md, P15): every file of `tests/golden/` with the configuration
that generates it, the test that writes it (ignored; a golden is regenerated
only with the consent of the owner), the cases that compare against it and
the rule of the comparison. The configurations are those of the case tables
of the stages; the quick profile is the reference profile of every golden
(a quick-profile number is reproduced to `0.0` by the same build, and the
release profile compares its own run against the same file with the
tolerance of the stage when the configuration is profile-independent).

Environment of the re-check: KadanoffBaym `9ba596d` (clean tree), Feynman
at the close of P15; every comparison case below passes in the quick and in
the release suite (`docs/acceptance/p*-cases.md` carry the measured values).

| file | stage | configuration | rows | writer (ignored) | comparison cases | rule |
|---|---|---|---|---|---|---|
| `p3-2b-chain-quench.txt` | P3 | the Hubbard dimer (`t = 1`), the quench `U: 0 -> 2` at `t = 0`, `mu = 1`, 2B, order 4, the quick grid | `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_00 (t, 0)`, `Im G^<_00 (t, t)` | `tests/born2.rs::write_golden_2b_chain_quench` | born2 G (`golden_2b_chain_quench`, `golden_2b_chain_quench_converges`); vertex R0 (through the vertex); kanamori R1 (through `KanamoriSecondBorn`) | every cell within `1e-12`; reproduced `0.0` (R1 `6.2e-15`) |
| `p5-gw-chain-quench.txt` | P5 | the same quench, GW, order 4, the quick grid | as above | `tests/gw.rs::write_golden_gw_chain_quench` | gw G (`golden_gw_chain_quench`, `golden_gw_chain_quench_converges`); vertex R0 | `1e-12`; reproduced `0.0` |
| `p6-tpp-chain-quench.txt` | P6 | the same quench, TPP, order 4, the quick grid | as above | `tests/tpp.rs::write_golden_tpp_chain_quench` | tpp G (`golden_tpp_chain_quench`, `golden_tpp_chain_quench_converges`) | `1e-12`; reproduced `0.0` |
| `p6-tph-chain-quench.txt` | P6 | the same quench, TPH, order 4, the quick grid | as above | `tests/tph.rs::write_golden_tph_chain_quench` | tph G (`golden_tph_chain_quench`, `golden_tph_chain_quench_converges`) | `1e-12`; reproduced `0.0` |
| `p7-2v-chain-quench.txt` | P7 | the dimer quench `U: 0 -> 0.5` and `V: 0 -> 0.5` at `mu = 1`, 2B with both couplings, order 4, the quick grid | as above | `tests/vertex.rs::write_golden_with_v` | vertex G (`golden_with_v_converges`), the configuration of the 6.4 row P | `1e-12`; reproduced `0.0` |
| `p8-kanamori-atom-quench.txt` | P8 | the Kanamori atom (two orbitals), the quench `J: 0.1 -> 0.5` at `t = 0`, `U = 2`, `U' = 1.2`, `mu = 1.5`, 2B, order 4, the quick grid | as above | `tests/kanamori.rs::write_golden_kanamori_atom_quench` | kanamori G (`golden_kanamori_atom_converges`; the release profile converges too) | `1e-12`; reproduced `0.0` |
| `p9-2b-ring-quench.txt` | P9 | the ring of `N = 4` k points, the quench `U: 0 -> 2`, 2B in momentum space, order 4, the quick grid | `t`, `N`, `E_kin`, `E_pot`, `E_tot` per cell, `Re G^R_k0 (t, 0)`, `Im G^<_k0 (t, t)` of the first k point and spin | `tests/lattice.rs::write_golden_2b_ring_quench` | lattice R8 | `1e-12`; reproduced `1.9e-15` |
| `p11-tpp-ring-quench.txt` | P11 | the ring of `N = 4`, the quench `U: 0 -> 2`, TPP in momentum space, order 4, the quick grid | `t`, `N`, `E_kin`, `E_pot`, `E_tot` per cell, `Re G^R_k0 (t, 0)`, `Im G^<_k0 (t, t)` of the first k point and spin | `tests/lattice.rs::write_golden_tpp_ring_quench` | lattice R13 | `1e-12`; reproduced `0.0` |
| `p12-migdal-ring-quench.txt` | P12 | the ring of `N = 4` at `mu = 1`, the quench `g: 0.2 -> 0.4`, 20 steps of `0.05`, Migdal, order 4, `ntau = 24` | `t`, `N`, `x`, `n_ph`, `E_0`, `E_ep`, `E_ph` | `tests/holstein.rs::write_golden_migdal_ring_quench` | holstein H8 | `1e-12`; reproduced `0.0` (a quick-profile number) |
| `p13-oneshot-2b-ring-quench.txt` | P13 | the ring of `N = 4` at `mu = 1`, the quench `U: 0.5 -> 1`, one-shot 2B, order 4, the quick grid | `t`, `N (t)`, `Re G^R (t, 0)`, `Im G^< (t, t)` of the first k point and spin | `tests/oneshot.rs::write_golden_oneshot_2b_ring_quench` | oneshot S8 | `1e-12`; reproduced `0.0` |
| `p14-spectrum-dimer.txt` | P14 | the free dimer (`t = 2`) of spectrum S2 on the spectrum grid (`nt = 100` steps of `0.05`, order 4), every fourth frequency of the positive half | `omega`, `A_00`, `A_11`, `A_01` | `tests/spectrum.rs::write_golden` | spectrum S3 | `1e-12`; reproduced `0.0` |
| `p14-spectrum-phonon.txt` | P14 | the Migdal phonon of the ring of `N = 4` (`g = 0.3`, `Omega = 1`) on the spectrum grid, every fourth frequency of the positive half | `omega`, `A_d` | `tests/spectrum.rs::write_golden` | spectrum S3 | `1e-12`; reproduced `0.0` |

The commands of a comparison and of a regeneration (the latter only with
the consent of the owner; the regenerated file is reviewed in the diff
before it is committed):

```sh
cargo test --test born2 golden_2b_chain_quench
cargo test --test born2 write_golden_2b_chain_quench -- --ignored
```

Two conventions hold for every file: the cells are written with `fmt_g17`
by `output::write_table`, and the comparing case recomputes the rows of the
same configuration in the same order and takes the largest absolute
difference cell by cell (`1e-12` is the tolerance of the comparison, `0.0`
the reproduced value in the quick profile).
