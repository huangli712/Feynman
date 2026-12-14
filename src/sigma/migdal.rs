//
// Project : QuYuan (曲院)
// File    : src/sigma/migdal.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Migdal approximation of the lattice Holstein model
//

//!
//! The self-consistent Migdal approximation of the lattice Holstein
//! model (`docs/theory/migdal.md`): the polarization
//!
//! ```math
//! Pi_q (1, 2) = - i sum_{sigma k} w_k g_q (1) g_q (2) sum_{a b} G^{a b}_{k sigma} (1, 2) G^{b a}_{k + q, sigma} (2, 1),
//! ```
//!
//! the phonon propagator `D_q` of the fluctuations solving
//! `[1 - D0_q * Pi_q] D_q = D0_q` by the VIE2 of the library
//! (`F_q = - D0_q * Pi_q`, `F_q^{cc} = - Pi_q * D0_q`, `Q_q = D0_q`, the
//! kernels by `conv_mat` and `convolution_timestep`), the self-energy
//!
//! ```math
//! Sigma^{a b}_{k sigma} (1, 2) = i sum_q w_q g_{-q} (1) g_{-q} (2) D_{-q} (1, 2) G^{a b}_{k - q, sigma} (1, 2),
//! ```
//!
//! the line `G_{k - q}` with the mode `-q` (the vertex at the first
//! argument of `D_q` carries the density `n_q`, as in the polarization),
//! and the coherent displacement `x (t)` of the `q = 0` mode with its
//! field `g_0 x` on the diagonal of `h_eff` (`Holstein::displacement`).
//! The polarization is the bubble of the total density of the cell, the
//! trace of the matrix product in the site-orbitals; the self-energy is
//! written into a scratch in the cell-periodic gauge, transformed back by
//! the inverse phases and added to `Sigma` (in the Hubbard-Holstein
//! combination, `hubbard_holstein.rs`, `Sigma` carries the second Born
//! part in the gauge of the solver already).
//!
//! *Remarks* : *Driven frequency*
//!
//! With a driven frequency (`Holstein::omega_driven`) the free
//! propagator is the phase-space propagation of the thermal state of the
//! initial frequency by the classical propagator of the mode
//! (`free_driven`), and the displacement follows the full source
//! (`Holstein::displacement_driven`); the Matsubara component stays the
//! equilibrium of the initial state (`docs/theory/migdal.md`, section
//! 3).
//!
//! *Remarks* : *Workspace*
//!
//! Five bosonic sets with a `1 x 1` block per q point: the free
//! propagator, the polarization, the two kernels and the solution; the
//! screened propagator `g_q g_q D_q` is read by the self-energy of every
//! k point in the step of its writing alone, so it is kept as the lines of
//! its step records (V23b of the v5 plan); and the cell-periodic copy of
//! the step of `G`. The correlation term `D_q * Pi_q` of the interaction
//! energy and its part of an extra polarization (the cross polarization
//! of the Hubbard-Holstein combination, `hubbard_holstein.rs`) are not
//! sets (V23 of the v5 plan): the solve reads them nowhere, the energy
//! reads the lesser component on the diagonal alone, which is kept per
//! step record; the whole term of a step is the scratch contour of its
//! chunk. The time stepping of a mode needs the whole history of
//! its own kernels and solution, so nothing is shared between the modes:
//! the q points run in parallel, one chunk per thread with its own VIE2
//! workspace and its own three convolution workspaces of the library
//! (`threading.rs`), the VIE2 workspace reset before every propagation
//! solve; the sums over `k` and over `q` stay in the grid order.
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::convolution::ConvWorkspace;
use kadanoffbaym::types::{Contour, ContourGreen, Sign};
use kadanoffbaym::vie2::Vie2Workspace;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::convolution::{conv_mat, convolution_timestep};
use kadanoffbaym::equilibrium::green_single_pole;
use kadanoffbaym::math::bose;
use kadanoffbaym::vie2::{vie2_start, vie2_timestep_ws};

use crate::driver::SolverContext;
use crate::driver::Vie2Failure;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use crate::kernels::{Pair, StepRecords};
use crate::model::{Holstein, Propagator};
use crate::sigma::kpoint_hf::{Core, check_layout};
use crate::sigma::{AuxBasis, AuxQuantity, Auxiliary, SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks, n_chunks, try_for_chunks_with};

use crate::driver::solve_vie2_mat;
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};
use crate::model::index;
use crate::observables::cell_particle_number;
use crate::sigma::ladder::{block, block_mut, step_blocks};

/// The stage of the VIE2 solve.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Solve {
    /// The Matsubara component.
    Matsubara,

    /// The start-up block `0..=k`.
    Start,

    /// A propagation step.
    Step,
}

/// The workspaces of the library for one chunk of q points.
struct Tools {
    /// The VIE2 workspace of the phonon equation.
    vie2: Vie2Workspace,

    /// The convolution workspace of `D0 * Pi`.
    forward: ConvWorkspace,

    /// The convolution workspace of `Pi * D0`.
    backward: ConvWorkspace,

    /// The convolution workspace of `D * Pi`.
    mixed: ConvWorkspace,

    /// The scratch contour of the correlation terms `D * Pi` of a step:
    /// their lesser component on the diagonal alone is kept.
    scratch: ContourGreen,

    /// The screened propagator `g_q g_q D_q` of the step, copied into the
    /// lines of its record.
    screened: ContourGreen,
}

/// A bosonic `1 x 1` contour on the grid of the solver: the scratch of a
/// term of which the lesser component on the diagonal alone is kept.
fn scalar_contour(ctx: &SolverContext) -> ContourGreen {
    let block = Contour::new(
        ctx.contour.nt,
        ctx.contour.ntau,
        1,
        1,
        ctx.contour.tmax(),
        ctx.contour.beta,
    );
    ContourGreen::new(&block, Sign::Bose, Complex::ZERO)
}

/// The bosonic sets of every q point and the cell-periodic copy of the
/// step.
struct Workspace {
    /// The free propagators `D0_q`.
    free: GreenSet,

    /// The polarizations `Pi_q`.
    polarization: GreenSet,

    /// The kernels `F_q = - D0_q * Pi_q`.
    kernel: GreenSet,

    /// The partners `F_q^{cc} = - Pi_q * D0_q`.
    kernel_cc: GreenSet,

    /// The solutions `D_q`.
    solution: GreenSet,

    /// The lines of the step records of the screened propagators
    /// `g_q g_q D_q`, one set of records per q point (V23b of the v5 plan).
    screened: Vec<StepRecords>,

    /// The lesser component on the diagonal of the correlation terms
    /// `D_q * Pi_q` of the interaction energy, per step record.
    correlation: Vec<Vec<Complex>>,

    /// The same of the extra polarization; empty without one.
    extra_correlation: Vec<Vec<Complex>>,

    /// The same of the tagged cross polarization, the part of the extra
    /// one that carries the on-site `U` alone (V29 of the v5 plan); empty
    /// without an extra polarization.
    tagged_correlation: Vec<Vec<Complex>>,

    /// The workspaces of the library, one group per chunk of q points.
    tools: Vec<Tools>,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone: with coincident positions
    /// (`Core::gauge_is_identity`) the approximation reads `g` itself and
    /// allocates no copy (V23 of the v5 plan).
    cell: Option<GreenSet>,

    /// The classical propagators of the modes, one per q point, when the
    /// frequency is driven; empty otherwise.
    propagators: Vec<Propagator>,
}

impl Workspace {
    /// The sets on the contour of the solver: the free propagators from
    /// `green_single_pole`, scaled by two for `X = b + b^dag`; with a
    /// driven frequency their real-time components are the phase-space
    /// propagation by the classical propagators of the modes
    /// (`free_driven`).
    fn new(ctx: &SolverContext, core: &Core, model: &Holstein, extra: bool) -> Workspace {
        let build = || {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Bosonic { n_orb: 1 },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        let mut free = build();
        let two = Complex::new(2.0, 0.0);
        let driven = model.omega_driven();
        let propagators = if driven {
            (0..core.nk())
                .map(|q| model.propagator(q, ctx.contour.nt, ctx.hstep()))
                .collect()
        } else {
            Vec::new()
        };
        for q in 0..core.nk() {
            let d0 = free.get_mut(KPointIdx(q), 0);
            green_single_pole(d0, model.omega_initial(q), ctx.solver.beta, ctx.hstep());
            for tstp in MATSUBARA..=ctx.contour.nt {
                d0.smul_at(tstp, two);
            }
        }
        // the real-time components of a driven frequency
        if driven {
            for (q, prop) in propagators.iter().enumerate() {
                free_driven(
                    free.get_mut(KPointIdx(q), 0),
                    prop,
                    model.omega_initial(q),
                    ctx.solver.beta,
                );
            }
        }
        let tools = (0..n_chunks(ctx.solver.threads, core.nk()))
            .map(|_| Tools {
                vie2: Vie2Workspace::new(ctx.order(), 1, ctx.contour.ntau as usize),
                forward: ConvWorkspace::new(1, 1, 1, 1),
                backward: ConvWorkspace::new(1, 1, 1, 1),
                mixed: ConvWorkspace::new(1, 1, 1, 1),
                scratch: scalar_contour(ctx),
                screened: scalar_contour(ctx),
            })
            .collect();
        // the step records of the diagonal of the correlation terms: the
        // library steps `0..=nt`, then the Matsubara slot
        let records = || vec![vec![Complex::ZERO; ctx.contour.nt as usize + 2]; core.nk()];
        Workspace {
            free,
            polarization: build(),
            kernel: build(),
            kernel_cc: build(),
            solution: build(),
            screened: (0..core.nk())
                .map(|_| StepRecords::new(ctx.order()))
                .collect(),
            correlation: records(),
            extra_correlation: if extra { records() } else { Vec::new() },
            tagged_correlation: if extra { records() } else { Vec::new() },
            tools,
            cell: None,
            propagators,
        }
    }

    /// The polarization, the kernels and the solve of the stage, then the
    /// screened propagator and the correlation term of the steps, for
    /// every q point in parallel (the start-up block builds `0..=k` and
    /// screens all of them; a propagation step does both for its step
    /// alone). `extra` adds a polarization per q point to `Pi_q` after the
    /// vertex product (`None` in the plain approximation); its correlation
    /// term `D_q * Pi_q` with the solved propagator is kept apart for the
    /// energy of the Hubbard-Holstein cross diagram. `tagged`, the part
    /// of `extra` that carries the on-site `U` alone, gets its own record
    /// (`docs/theory/channels.md`, section 4). On the Matsubara
    /// stage every solve is repeated until its residual meets `residual_tol`
    /// (`solve_vie2_mat`).
    #[allow(clippy::too_many_arguments)]
    fn channels(
        &mut self,
        tstps: RangeInclusive<i64>,
        stage: Solve,
        ctx: &SolverContext,
        core: &Core,
        g: &[Vec<f64>],
        green: &GreenSet,
        pairs: &[Pair],
        extra: Option<&[ContourGreen]>,
        tagged: Option<&[ContourGreen]>,
    ) -> Result<(), SolveError> {
        let Workspace {
            free,
            polarization,
            kernel,
            kernel_cc,
            solution,
            screened,
            correlation,
            extra_correlation,
            tagged_correlation,
            tools,
            cell,
            propagators: _,
        } = self;
        let (free, cell) = (free.as_slice(), core.cell_view(green, cell).as_slice());
        let mut blocks: Vec<_> = polarization
            .as_mut_slice()
            .iter_mut()
            .zip(kernel.as_mut_slice())
            .zip(kernel_cc.as_mut_slice())
            .zip(solution.as_mut_slice())
            .zip(screened.iter_mut())
            .zip(correlation.iter_mut())
            .zip(
                extra_correlation
                    .iter_mut()
                    .map(Some)
                    .chain(std::iter::repeat_with(|| None)),
            )
            .zip(
                tagged_correlation
                    .iter_mut()
                    .map(Some)
                    .chain(std::iter::repeat_with(|| None)),
            )
            .collect();
        let (threads, tol) = (ctx.solver.threads, ctx.solver.residual_tol);
        try_for_chunks_with(threads, &mut blocks, tools, |q0, chunk, tools| {
            for (offset, (((((((p, f), fcc), d), wd), cd), xd), td)) in chunk.iter_mut().enumerate()
            {
                let q = q0 + offset;
                let d0 = &free[q];
                // the polarization of the whole block first: the
                // convolution of a step below the order reads the
                // polarization at the step of the order
                for tstp in tstps.clone() {
                    polarize(tstp, core, pairs, cell, q, p);
                    scale_step(tstp, p, g, q);
                    if let Some(extra) = extra {
                        p.incr_scaled_at(tstp, &extra[q], Complex::ONE);
                    }
                }
                for tstp in tstps.clone() {
                    kernel_forward(tstp, ctx, d0, p, f, &mut tools.forward);
                    kernel_forward(tstp, ctx, p, d0, fcc, &mut tools.backward);
                }
                solve(*tstps.end(), ctx, stage, d, f, fcc, d0, &mut tools.vie2).map_err(
                    |failure| SolveError::residual(format!("D (q = {q})"), failure, tol),
                )?;
                for tstp in tstps.clone() {
                    screen(tstp, d, g, q, &mut tools.screened);
                    wd.take(tstp, &tools.screened);
                    // the whole term of the step is the scratch of the
                    // chunk; its lesser component on the diagonal is kept
                    let i = index(tstp, cd.len());
                    correlation_step(tstp, ctx, d, p, &mut tools.scratch, &mut tools.mixed);
                    cd[i] = diagonal(&tools.scratch, tstp);
                    if let (Some(extra), Some(xd)) = (extra, xd.as_deref_mut()) {
                        correlation_step(
                            tstp,
                            ctx,
                            d,
                            &extra[q],
                            &mut tools.scratch,
                            &mut tools.mixed,
                        );
                        xd[i] = diagonal(&tools.scratch, tstp);
                    }
                    if let (Some(tagged), Some(td)) = (tagged, td.as_deref_mut()) {
                        correlation_step(
                            tstp,
                            ctx,
                            d,
                            &tagged[q],
                            &mut tools.scratch,
                            &mut tools.mixed,
                        );
                        td[i] = diagonal(&tools.scratch, tstp);
                    }
                }
            }
            Ok(())
        })?;
        Ok(())
    }
}

/// The Migdal approximation of the lattice Holstein model in momentum
/// space.
pub struct KPointMigdal {
    /// The model.
    model: Holstein,

    /// The shared core of the electrons.
    core: Core,

    /// The couplings `g_q` per step record: the library steps `0..=nt`,
    /// then the initial values.
    g: Vec<Vec<f64>>,

    /// The orbital pairs of the polarization: every pair `(a, b)`, the
    /// trace of the matrix product.
    polarization: Vec<Pair>,

    /// The orbital pairs of the self-energy contraction.
    contraction: Vec<Pair>,

    /// The bosonic sets; allocated at the first entry.
    workspace: Option<Workspace>,

    /// The scratch of the self-energy in the cell-periodic gauge; allocated
    /// at the first entry.
    scratch: Option<GreenSet>,

    /// The density per cell of the Matsubara stage.
    n0: f64,

    /// The source `g_0 n - g_0 n_0` per library step.
    source: Vec<f64>,

    /// The displacement `x` and the momentum `p` per step record: the
    /// library steps `0..=nt`, then the Matsubara slot.
    displacement: Vec<(f64, f64)>,

    /// The field `g_0 x` per step record.
    field: Vec<f64>,
}

impl KPointMigdal {
    /// The approximation for `model` on a grid with `nt` real-time steps
    /// of `hstep`; panics when the lattice carries a non-local bond, which
    /// the approximation would ignore (the configuration rejects it
    /// before). Used alone the approximation ignores the on-site `U` of
    /// the lattice (the configuration reports it on `[holstein]`;
    /// `KPointHubbardHolstein` hands the Migdal part a lattice with
    /// `U != 0`).
    pub fn new(model: &Holstein, nt: i64, hstep: f64) -> KPointMigdal {
        assert!(
            !model.lattice().has_v(),
            "KPointMigdal: no non-local V term"
        );
        Self::with_bonds(model, nt, hstep)
    }

    /// The same for a lattice that may carry a non-local bond, which this
    /// part leaves to the second Born part of `KPointHubbardHolstein`
    /// (`2b+migdal` with bonds).
    pub(crate) fn with_bonds(model: &Holstein, nt: i64, hstep: f64) -> KPointMigdal {
        assert!(nt >= 1, "KPointMigdal: at least one real-time step");
        let core = Core::new(model.lattice());
        let nq = core.nk();
        let mut g: Vec<Vec<f64>> = (0..=nt)
            .map(|tstp| {
                (0..nq)
                    .map(|q| model.g_at(q, tstp as f64 * hstep))
                    .collect()
            })
            .collect();
        g.push((0..nq).map(|q| model.g_initial(q)).collect());
        let s = model.lattice().n_site_orbitals();
        // every pair `(a, b)` of the site-orbitals: the bubble of the
        // total density is the trace of the matrix product
        let mut polarization = Vec::with_capacity(s * s);
        for a in 0..s {
            for b in 0..s {
                polarization.push(Pair {
                    c1: 0,
                    c2: 0,
                    a1: a,
                    a2: b,
                    b1: a,
                    b2: b,
                });
            }
        }
        let mut contraction = Vec::with_capacity(s * s);
        for a in 0..s {
            for b in 0..s {
                contraction.push(Pair {
                    c1: a,
                    c2: b,
                    a1: 0,
                    a2: 0,
                    b1: a,
                    b2: b,
                });
            }
        }
        KPointMigdal {
            model: model.clone(),
            core,
            g,
            polarization,
            contraction,
            workspace: None,
            scratch: None,
            n0: 0.0,
            source: vec![0.0; nt as usize + 1],
            displacement: vec![(0.0, 0.0); nt as usize + 2],
            field: vec![0.0; nt as usize + 2],
        }
    }

    /// The model.
    pub fn model(&self) -> &Holstein {
        &self.model
    }

    /// The density per cell of the Matsubara stage.
    pub fn n0(&self) -> f64 {
        self.n0
    }

    /// The displacement `x` and the momentum `p` per cell written for the
    /// library step `tstp` (`MATSUBARA` for the Matsubara slot) by the
    /// latest entry.
    pub fn displacement_at(&self, tstp: i64) -> (f64, f64) {
        self.displacement[index(tstp, self.displacement.len())]
    }

    /// The field `g_0 x` written for the library step `tstp` by the
    /// latest entry.
    pub fn field_at(&self, tstp: i64) -> f64 {
        self.field[index(tstp, self.field.len())]
    }

    /// The phonon propagator `D_q` of the mode `q` of the latest entry.
    pub fn phonon_at(&self, q: usize) -> &ContourGreen {
        self.workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .solution
            .get(KPointIdx(q), 0)
    }

    /// The set of the phonon propagators `D_q` of the latest entry,
    /// one `1 x 1` bosonic block per q point.
    pub(crate) fn phonons(&self) -> &GreenSet {
        &self
            .workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .solution
    }

    /// The polarization `Pi_q` of the mode `q` of the latest entry.
    pub fn polarization_at(&self, q: usize) -> &ContourGreen {
        self.workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .polarization
            .get(KPointIdx(q), 0)
    }

    /// The kernel `F_q = - D0_q * Pi_q` of the mode `q` of the latest
    /// entry.
    pub fn kernel_at(&self, q: usize) -> &ContourGreen {
        self.workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .kernel
            .get(KPointIdx(q), 0)
    }

    /// The fluctuation `i D_q^< (t, t)` of the mode `q` at the library
    /// step `tstp` (the Matsubara slot: `- D_q^M (0)`), the contribution
    /// of the mode to `< X_R^2 >`.
    pub fn fluctuation_at(&self, tstp: i64, q: usize) -> f64 {
        (Complex::new(0.0, 1.0) * diagonal(self.phonon_at(q), tstp)).re
    }

    /// The Migdal correlation term `i sum_q w_q (D_q * Pi_q)^< (t, t)` of
    /// the interaction energy at the library step `tstp`: `Tr[Sigma G]`
    /// of the Migdal self-energy with the screened propagator (the term
    /// of the free propagator does not conserve the energy).
    pub fn interaction_correlation_at(&self, tstp: i64) -> f64 {
        let records = &self
            .workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .correlation;
        let i = index(tstp, records[0].len());
        let w = self.core.weight();
        records
            .iter()
            .map(|c| (Complex::new(0.0, 1.0) * c[i]).re)
            .sum::<f64>()
            * w
    }

    /// The correlation term `i sum_q w_q (D_q * Pi_q)^< (t, t)` of the
    /// extra polarization at the library step `tstp` (the cross
    /// polarization of the Hubbard-Holstein combination): the part of the
    /// interaction energy that the `e_ep` column carries through the total
    /// polarization; zero without an extra polarization.
    pub fn extra_correlation_at(&self, tstp: i64) -> f64 {
        let records = &self
            .workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .extra_correlation;
        if records.is_empty() {
            return 0.0;
        }
        let i = index(tstp, records[0].len());
        let w = self.core.weight();
        records
            .iter()
            .map(|c| (Complex::new(0.0, 1.0) * c[i]).re)
            .sum::<f64>()
            * w
    }

    /// The correlation term `i sum_q w_q (D_q * Pi^{x, U}_q)^< (t, t)` of
    /// the tagged cross polarization at the library step `tstp`: the part
    /// of the extra correlation that carries the on-site `U` alone, for
    /// the Hubbard channel of the cross diagram
    /// (`docs/theory/channels.md`, section 4); zero without it.
    pub fn tagged_correlation_at(&self, tstp: i64) -> f64 {
        let records = &self
            .workspace
            .as_ref()
            .expect("KPointMigdal: no entry has been called")
            .tagged_correlation;
        if records.is_empty() {
            return 0.0;
        }
        let i = index(tstp, records[0].len());
        let w = self.core.weight();
        records
            .iter()
            .map(|c| (Complex::new(0.0, 1.0) * c[i]).re)
            .sum::<f64>()
            * w
    }

    /// The entries of a run: the cell-periodic copy of the steps, the
    /// density and the displacement, the channels, then the self-energy
    /// of every step (accumulated into `sigma` when `accumulate` is set,
    /// written afresh otherwise), the restoration of the gauge and the
    /// field.
    #[allow(clippy::too_many_arguments)]
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        stage: Solve,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        accumulate: bool,
        extra: Option<&GreenSet>,
        tagged: Option<&GreenSet>,
    ) -> Result<(), SolveError> {
        check_layout(&self.core, g, "KPointMigdal");
        if self.workspace.is_none() {
            self.workspace = Some(Workspace::new(
                ctx,
                &self.core,
                &self.model,
                extra.is_some(),
            ));
        }
        if stage == Solve::Matsubara {
            self.n0 = cell_particle_number(MATSUBARA, self.core.lattice(), g);
        }
        if self.scratch.is_none() {
            self.scratch = Some(GreenSet::zeros(
                ctx.contour,
                sigma.layout(),
                sigma.n_points(),
            ));
        }
        let KPointMigdal {
            model,
            core,
            g: couplings,
            polarization,
            contraction,
            workspace,
            scratch,
            n0,
            source,
            displacement,
            field,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let scratch = scratch.as_mut().expect("the scratch is allocated");
        let (threads, h) = (ctx.solver.threads, ctx.hstep());
        let g0 = model.g_initial(0);
        // the sources of the steps of the entry first: the start-up rows of
        // the displacement read the sources up to the order of the solver
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        for tstp in tstps.clone() {
            if tstp != MATSUBARA {
                let gt = model.g_at(0, tstp as f64 * h);
                let n = cell_particle_number(tstp, core.lattice(), g);
                source[tstp as usize] = gt * n - g0 * *n0;
            }
        }
        for tstp in tstps.clone() {
            let i = index(tstp, displacement.len());
            if tstp == MATSUBARA {
                let x = model.equilibrium_displacement(*n0);
                displacement[i] = (x, 0.0);
                field[i] = g0 * x;
            } else {
                let gt = model.g_at(0, tstp as f64 * h);
                displacement[i] = if ws.propagators.is_empty() {
                    model.displacement(tstp, source, *n0, ctx.integ, h)
                } else {
                    model.displacement_driven(tstp, source, *n0, ctx.integ, h, &ws.propagators[0])
                };
                field[i] = gt * displacement[i].0;
            }
        }
        ws.channels(
            tstps.clone(),
            stage,
            ctx,
            core,
            couplings,
            g,
            polarization,
            extra.map(GreenSet::as_slice),
            tagged.map(GreenSet::as_slice),
        )?;
        let cell = core.cell_view(g, &ws.cell);
        for tstp in tstps {
            // the self-energy in the cell-periodic gauge into the scratch,
            // the scratch back into the gauge of the solver, then added to
            // `sigma` (which carries the second Born part there already in
            // the Hubbard-Holstein combination)
            contract(
                tstp,
                core,
                threads,
                contraction,
                cell,
                &ws.screened,
                scratch,
                false,
            );
            core.restore_step(tstp, threads, scratch);
            for s in sigma.iter_mut() {
                if !accumulate {
                    clear_step(tstp, s);
                }
            }
            for (dst, src) in sigma.iter_mut().zip(scratch.iter()) {
                dst.incr_scaled_at(tstp, src, Complex::ONE);
            }
            add_field(h_eff, tstp, field[index(tstp, field.len())]);
        }
        Ok(())
    }

    /// The Matsubara entry, accumulated into `sigma` and `h_eff` (the
    /// Hubbard-Holstein combination); `extra` an additional polarization
    /// per q point, or `None`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        extra: Option<&GreenSet>,
        tagged: Option<&GreenSet>,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            MATSUBARA..=MATSUBARA,
            Solve::Matsubara,
            g,
            sigma,
            h_eff,
            true,
            extra,
            tagged,
        )
    }

    /// The start-up entry, accumulated into `sigma` and `h_eff`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        extra: Option<&GreenSet>,
        tagged: Option<&GreenSet>,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            0..=ctx.order(),
            Solve::Start,
            g,
            sigma,
            h_eff,
            true,
            extra,
            tagged,
        )
    }

    /// A propagation step, accumulated into `sigma` and `h_eff`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        extra: Option<&GreenSet>,
        tagged: Option<&GreenSet>,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            tstp..=tstp,
            Solve::Step,
            g,
            sigma,
            h_eff,
            true,
            extra,
            tagged,
        )
    }
}

impl SelfEnergy for KPointMigdal {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.workspace.as_ref() else {
            return Vec::new();
        };
        // the polarization `Pi_q` of every mode as stored, scaled by the
        // coupling at its two times; a scalar without a channel
        ws.polarization
            .as_slice()
            .iter()
            .enumerate()
            .map(|(q, polarization)| {
                Auxiliary::new(
                    AuxQuantity::Chi,
                    None,
                    Some(q),
                    None,
                    AuxBasis::Scalar,
                    polarization,
                )
            })
            .collect()
    }
    fn name(&self) -> &'static str {
        "migdal (k)"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            MATSUBARA..=MATSUBARA,
            Solve::Matsubara,
            g,
            sigma,
            h_eff,
            false,
            None,
            None,
        )
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            0..=ctx.order(),
            Solve::Start,
            g,
            sigma,
            h_eff,
            false,
            None,
            None,
        )
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(
            ctx,
            tstp..=tstp,
            Solve::Step,
            g,
            sigma,
            h_eff,
            false,
            None,
            None,
        )
    }

    fn reset(&mut self) {}
}

/// The free propagator of a mode with a driven frequency
/// (`docs/theory/migdal.md`, section 3) on the real-time steps: the
/// regular phase-space propagation `x' = p`, `p' = - Omega (t)^2 x` of the
/// thermal state of the initial frequency `w0` at the inverse temperature
/// `beta` by the classical propagator `prop`, in the normalization `X = b
/// + b^dag` of `green_single_pole` scaled by two. With `(u, v)` the first
/// row of the propagator and `n_B = n_B (w0)`,
///
/// ```math
/// D0^< (t, t') = - i (2 n_B + 1) (u u' + w0^2 v v') + w0 (u v' - v u'),
///     D0^R (t, t') = 2 w0 (u v' - v u'),
/// ```
///
/// ```math
/// D0^|_ (t, tau) = - i u A - w0 v B,
///     A = (n_B + 1) e^{- w0 tau} + n_B e^{w0 tau},
///     B = n_B e^{w0 tau} - (n_B + 1) e^{- w0 tau},
/// ```
///
/// the primes marking the earlier time `t'`. The Matsubara component is
/// the equilibrium of the initial state and is not written.
fn free_driven(d0: &mut ContourGreen, prop: &Propagator, w0: f64, beta: f64) {
    let (nt, ntau) = (d0.nt as i64, d0.ntau as i64);
    let n_b = bose(beta, w0);
    // `< X^2 > = < P^2 > = 2 n_B + 1` of the thermal state
    let moment = 2.0 * n_b + 1.0;
    let dtau = beta / d0.ntau as f64;
    for tstp in 0..=nt {
        let (u, v) = prop.row(tstp);
        for tp in 0..=tstp {
            let (ut, vt) = prop.row(tp);
            let symmetric = moment * (u * ut + w0 * w0 * v * vt);
            let commutator = w0 * (u * vt - v * ut);
            d0.set_less(tp, tstp, 0, 0, Complex::new(commutator, -symmetric));
            d0.set_ret(tstp, tp, 0, 0, Complex::new(2.0 * commutator, 0.0));
        }
        for m in 0..=ntau {
            let tau = m as f64 * dtau;
            let (down, up) = ((-w0 * tau).exp(), (w0 * tau).exp());
            let big_a = (n_b + 1.0) * down + n_b * up;
            let big_b = n_b * up - (n_b + 1.0) * down;
            d0.set_lmix(tstp, m, 0, 0, Complex::new(-w0 * v * big_b, -u * big_a));
        }
    }
}

/// The lesser component on the diagonal at the library step `tstp`,
/// `D^< (t, t)`; the Matsubara slot carries `i D^M (0)`, the value the
/// left-mixing row of the initial time takes at `tau = 0`.
fn diagonal(d: &ContourGreen, tstp: i64) -> Complex {
    if tstp == MATSUBARA {
        Complex::new(0.0, 1.0) * d.mat.block(0)[0]
    } else {
        d.less.block(d.less.idx(tstp, tstp))[0]
    }
}

/// The polarization of the mode `q` on the step `tstp`:
/// `- i sum_{sigma k} w_k sum_{a b} G_{k - q, sigma}^{a b} (1, 2) G_{k sigma}^{b a} (2, 1)`,
/// the trace of the matrix product in the site-orbitals (the bubble of
/// the total density of the cell, which the coupling acts on), into `p`,
/// before the vertex product.
fn polarize(
    tstp: i64,
    core: &Core,
    pairs: &[Pair],
    cell: &[ContourGreen],
    q: usize,
    p: &mut ContourGreen,
) {
    clear_step(tstp, p);
    let alpha = Complex::new(-core.weight(), 0.0);
    for k in 0..core.nk() {
        let kmq = core.difference(k, q);
        for spin in 0..SPIN {
            let a = &cell[kmq * SPIN + spin];
            let b = &cell[k * SPIN + spin];
            bubble1_step(tstp, p, a, a, b, b, pairs, alpha);
        }
    }
}

/// Scales the elements of the step `tstp` of `x` by the vertex product
/// `g_q (first) g_q (second)` of the two time arguments of every block;
/// `g` holds the couplings per step record (the last record the initial
/// values).
fn scale_step(tstp: i64, x: &mut ContourGreen, g: &[Vec<f64>], q: usize) {
    let initial = g.len() - 1;
    for (c, k, first, second) in step_blocks(tstp, x, initial) {
        let s = Complex::new(g[first][q] * g[second][q], 0.0);
        for z in block_mut(x, c, k) {
            *z *= s;
        }
    }
}

/// Writes `y = g_q g_q x` of the step `tstp`, the vertex product at the
/// two time arguments of every block.
fn screen(tstp: i64, x: &ContourGreen, g: &[Vec<f64>], q: usize, y: &mut ContourGreen) {
    let initial = g.len() - 1;
    for (c, k, first, second) in step_blocks(tstp, x, initial) {
        let s = Complex::new(g[first][q] * g[second][q], 0.0);
        for (z, v) in block_mut(y, c, k).iter_mut().zip(block(x, c, k)) {
            *z = s * *v;
        }
    }
}

/// The kernel `C = - A * B` of the step `tstp` (`A`, `B` their own
/// hermitian-conjugate partners): the Matsubara component by `conv_mat`,
/// a real time step by `convolution_timestep` after clearing the step.
fn kernel_forward(
    tstp: i64,
    ctx: &SolverContext,
    a: &ContourGreen,
    b: &ContourGreen,
    c: &mut ContourGreen,
    ws: &mut ConvWorkspace,
) {
    let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
    if tstp == MATSUBARA {
        conv_mat(&mut c.mat, &a.mat, &b.mat, integ, beta, Sign::Bose);
    } else {
        clear_step(tstp, c);
        convolution_timestep(tstp, c, a, a, None, b, b, integ, beta, h, Some(ws));
    }
    c.smul_at(tstp, Complex::new(-1.0, 0.0));
}

/// The correlation term `C = D * Pi` of the step `tstp` (`D`, `Pi` their
/// own hermitian-conjugate partners): the Matsubara component by
/// `conv_mat`, a real time step by `convolution_timestep` after clearing
/// the step; the lesser component on the diagonal is `Tr[Sigma G]` of
/// the Migdal self-energy, the correlation part of the interaction
/// energy.
fn correlation_step(
    tstp: i64,
    ctx: &SolverContext,
    d: &ContourGreen,
    p: &ContourGreen,
    c: &mut ContourGreen,
    ws: &mut ConvWorkspace,
) {
    let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
    if tstp == MATSUBARA {
        conv_mat(&mut c.mat, &d.mat, &p.mat, integ, beta, Sign::Bose);
    } else {
        clear_step(tstp, c);
        convolution_timestep(tstp, c, d, d, None, p, p, integ, beta, h, Some(ws));
    }
}

/// The phonon propagator `D_q` of the step: one VIE2 of the library; on
/// the Matsubara stage it is the fixed-point solve of `solve_vie2_mat`,
/// whose failure is returned.
#[allow(clippy::too_many_arguments)]
fn solve(
    tstp: i64,
    ctx: &SolverContext,
    stage: Solve,
    d: &mut ContourGreen,
    f: &ContourGreen,
    fcc: &ContourGreen,
    d0: &ContourGreen,
    vie2: &mut Vie2Workspace,
) -> Result<(), Vie2Failure> {
    let (beta, h) = (ctx.solver.beta, ctx.hstep());
    match stage {
        Solve::Matsubara => solve_vie2_mat(d, f, fcc, d0, ctx.integ, beta, ctx.solver.residual_tol),
        Solve::Start => {
            vie2_start(d, f, fcc, d0, tstp, beta, h);
            Ok(())
        }
        Solve::Step => {
            vie2.reset();
            vie2_timestep_ws(tstp, d, f, fcc, d0, ctx.integ, beta, h, vie2);
            Ok(())
        }
    }
}

/// The two-time self-energy of every `(k, sigma)` on the step `tstp`:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q (g_{-q} g_{-q} D_{-q}) G^{a b}_{k - q, sigma}`,
/// that is `i sum_q w_q S_q G^{a b}_{k + q, sigma}`: the vertex at the
/// first argument of `D_q` carries the density `n_q`, as in the
/// polarization, so the line `G_{k - q}` goes with the mode `-q` (the
/// two pairings agree on a lattice with inversion symmetry), elementwise
/// in the site-orbitals, from the cell-periodic copy `cell`; the
/// `(k, sigma)` in parallel.
#[allow(clippy::too_many_arguments)]
fn contract(
    tstp: i64,
    core: &Core,
    threads: usize,
    pairs: &[Pair],
    cell: &GreenSet,
    screened: &[StepRecords],
    sigma: &mut GreenSet,
    accumulate: bool,
) {
    let (nk, weight) = (core.nk(), core.weight());
    let gs = cell.as_slice();
    let alpha = Complex::new(weight, 0.0);
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            if !accumulate {
                clear_step(tstp, sb);
            }
            for q in 0..nk {
                let kmq = core.difference(k, q);
                let gb = &gs[kmq * SPIN + spin];
                let wd = screened[core.opposite(q)].lines(tstp);
                bubble2_lines_step(tstp, sb, wd, wd, gb, gb, pairs, alpha);
            }
        }
    });
}

/// Adds the field to the diagonal of `h_eff[tstp]` of every block.
fn add_field(h_eff: &mut HamiltonianSet, tstp: i64, field: f64) {
    let x = Complex::new(field, 0.0);
    for hb in h_eff.iter_mut() {
        let blk = hb.block_mut(tstp);
        let d = blk.len().isqrt();
        for a in 0..d {
            blk[a * d + a] += x;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::Contour;
    use kadanoffbaym::weights::Integrator;

    use kadanoffbaym::convolution::convolution;

    use kadanoffbaym::math::bose;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::driver::Rows;
    use crate::model::{Coupling, Drive, DriveShape, Lattice, Term};

    use crate::driver::vie2_residual;

    /// A ring of `n` k points with the hopping `t` and no interaction.
    fn ring(n: usize, t: f64, mu: f64) -> Lattice {
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(t),
            }],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap()
    }

    /// A Holstein ring of `n` k points with the coupling `g` and the
    /// frequency `w`.
    fn model(n: usize, g: Coupling, w: f64) -> Holstein {
        Holstein::new(
            ring(n, -1.0, 1.0),
            vec![g; n],
            vec![Coupling::constant(w); n],
        )
        .unwrap()
    }

    /// The context of a grid with `nt` steps, `h = 0.1` and the solver
    /// order `k`.
    fn context_of(nt: i64, k: i64) -> (Contour, Integrator, Solver) {
        let ntau = 4 * k;
        let contour = Contour::new(nt, ntau, 1, 1, nt as f64 * 0.1, 5.0);
        let solver = Solver {
            nt,
            ntau,
            tmax: nt as f64 * 0.1,
            beta: 5.0,
            order: k,
            threads: 1,
            method: MatsubaraSolver::Fixpoint,
            mats_tol: 1e-13,
            mats_max_iter: 200,
            mix: 1.0,
            anderson: 5,
            mode: Solver::DEFAULT_MODE,
            base: Solver::DEFAULT_BASE.to_string(),
            start_tol: 1e-13,
            start_max_iter: 200,
            step_tol: 1e-13,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
            residual_stride: 1,
            step_anderson: 0,
        };
        (contour, Integrator::new(k), solver)
    }

    /// The context of a grid with `nt` steps, `h = 0.1` and the solver
    /// order 2.
    fn context(nt: i64) -> (Contour, Integrator, Solver) {
        context_of(nt, 2)
    }

    /// A pseudo-random complex number of modulus below one.
    fn random(state: &mut u64) -> Complex {
        let mut next = || {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((*state >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 2.0
        };
        let (x, y) = (next(), next());
        Complex::new(x, y)
    }

    /// Fills every stored element of `g` with pseudo-random numbers of
    /// modulus below `s`.
    fn randomize(g: &mut ContourGreen, state: &mut u64, s: f64) {
        for z in g
            .mat
            .raw_mut()
            .iter_mut()
            .chain(g.ret.raw_mut())
            .chain(g.lmix.raw_mut())
            .chain(g.less.raw_mut())
        {
            *z = random(state).scale(s);
        }
    }

    /// The largest distance of the stored elements of `a` and `b`.
    fn distance(a: &ContourGreen, b: &ContourGreen) -> f64 {
        a.mat
            .raw()
            .iter()
            .chain(a.ret.raw())
            .chain(a.lmix.raw())
            .chain(a.less.raw())
            .zip(
                b.mat
                    .raw()
                    .iter()
                    .chain(b.ret.raw())
                    .chain(b.lmix.raw())
                    .chain(b.less.raw()),
            )
            .map(|(x, y)| (*x - *y).abs())
            .fold(0.0, f64::max)
    }

    /// The sum of the absolute values of every stored element.
    fn norm(g: &ContourGreen) -> f64 {
        g.mat
            .raw()
            .iter()
            .chain(g.ret.raw())
            .chain(g.lmix.raw())
            .chain(g.less.raw())
            .map(|x| x.abs())
            .sum()
    }

    /// V15 of the v5 plan: the approximation takes no non-local bond,
    /// which it would ignore silently.
    #[test]
    #[should_panic(expected = "KPointMigdal: no non-local V term")]
    fn a_lattice_with_a_bond_is_rejected() {
        let bond = |value: f64| Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(value),
        };
        let lattice = Lattice::new(
            vec![4],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![bond(-1.0)],
            vec![Coupling::constant(0.0)],
            vec![bond(0.5)],
            Coupling::constant(1.0),
        )
        .unwrap();
        let model = Holstein::new(
            lattice,
            vec![Coupling::constant(0.2); 4],
            vec![Coupling::constant(1.0); 4],
        )
        .unwrap();
        KPointMigdal::new(&model, 4, 0.1);
    }
    /// Case V8 (a) of the v4 plan: the free propagator of the
    /// time-dependent path (`free_driven`, the phase-space propagation by
    /// the classical propagator) equals, at a constant frequency, twice
    /// the library's `green_single_pole` on every stored element.
    #[test]
    fn free_propagator_of_a_constant_frequency_through_the_phase_space() {
        let (contour, _, _) = context(40);
        let (w0, beta, h) = (1.3, 5.0, 0.1);
        let model = model(2, Coupling::constant(0.0), w0);
        let prop = model.propagator(1, contour.nt, h);
        let mut library = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let mut phase_space = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let two = Complex::new(2.0, 0.0);
        for d0 in [&mut library, &mut phase_space] {
            green_single_pole(d0, w0, beta, h);
            for tstp in MATSUBARA..=contour.nt {
                d0.smul_at(tstp, two);
            }
        }
        free_driven(&mut phase_space, &prop, w0, beta);
        let diff = distance(&phase_space, &library);
        eprintln!("V8a: the phase-space free propagator against 2 x green_single_pole: {diff:.3e}");
        assert!(diff <= 1e-12, "{diff:.3e}");
    }

    /// Case V8 (a) of the v4 plan: the quench of the frequency at `g =
    /// 0`, `Omega_0 -> Omega_1` at `t = 0`. The thermal state of `Omega_0`
    /// evolves as a classical ensemble, `< X^2 > (t) = (2 n_B + 1)
    /// [ cos^2 Omega_1 t + (Omega_0 / Omega_1)^2 sin^2 Omega_1 t ]`, the
    /// retarded propagator is `D0^R (t, t') = - 2 (Omega_0 / Omega_1) sin
    /// Omega_1 (t - t')` (the equal-time commutator is kept), and the
    /// Matsubara component stays the initial equilibrium.
    #[test]
    fn frequency_quench_of_the_free_mode() {
        let (contour, _, _) = context(40);
        let (w0, w1, beta, h) = (1.3, 0.9, 5.0, 0.1);
        let model = Holstein::new(
            ring(2, -1.0, 1.0),
            vec![Coupling::constant(0.0); 2],
            vec![Coupling::driven(w0, w1, Drive::step(0.0)); 2],
        )
        .unwrap();
        assert!(model.omega_driven());
        let prop = model.propagator(1, contour.nt, h);
        let mut d0 = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        green_single_pole(&mut d0, w0, beta, h);
        for tstp in MATSUBARA..=contour.nt {
            d0.smul_at(tstp, Complex::new(2.0, 0.0));
        }
        free_driven(&mut d0, &prop, w0, beta);
        let moment = 2.0 * bose(beta, w0) + 1.0;
        let (mut worst_x2, mut worst_ret) = (0.0f64, 0.0f64);
        for tstp in 0..=contour.nt {
            let t = tstp as f64 * h;
            // `i D^< (t, t) = < X^2 >`
            let x2 = -d0.get_less(tstp, tstp, 0, 0).im;
            let want =
                moment * ((w1 * t).cos().powi(2) + (w0 / w1).powi(2) * (w1 * t).sin().powi(2));
            worst_x2 = worst_x2.max((x2 - want).abs());
            for tp in 0..=tstp {
                let want = -2.0 * (w0 / w1) * (w1 * (t - tp as f64 * h)).sin();
                worst_ret = worst_ret.max((d0.get_ret(tstp, tp, 0, 0).re - want).abs());
            }
        }
        // the Matsubara diagonal: `- D^M (0) = 2 n_B + 1`, the
        // fluctuation at `t = 0`
        let mat = -d0.get_mat(0, 0, 0).re;
        eprintln!(
            "V8a: the frequency quench at g = 0: <X^2> {worst_x2:.3e}, D^R {worst_ret:.3e}, the Matsubara diagonal {:.3e}",
            (mat - moment).abs()
        );
        assert!(
            worst_x2 <= 1e-11 && worst_ret <= 1e-11 && (mat - moment).abs() <= 1e-12,
            "{worst_x2:.3e} {worst_ret:.3e} {}",
            (mat - moment).abs()
        );
    }

    /// Case U4: the kernels `- D0 * Pi` and `- Pi * D0` built step by
    /// step equal the full convolution of the library on a random
    /// polarization, and the phonon propagator solves its VIE2 on every
    /// stored element (the residual in the convention of the solver).
    #[test]
    fn kernels_match_the_library_and_the_solution_solves_the_equation() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(
            &contour,
            SpinLayout::Diagonal { n_orb: 1 },
            4,
            Complex::ZERO,
        );
        let ctx = SolverContext {
            contour: &contour,
            mu: 1.0,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let m = model(4, Coupling::constant(0.3), 1.2);
        let core = Core::new(m.lattice());
        let mut ws = Workspace::new(&ctx, &core, &m, false);
        let mut state = 7u64;
        for p in ws.polarization.iter_mut() {
            randomize(p, &mut state, 0.02);
        }
        let mut tools = Tools {
            vie2: Vie2Workspace::new(2, 1, 8),
            forward: ConvWorkspace::new(1, 1, 1, 1),
            backward: ConvWorkspace::new(1, 1, 1, 1),
            mixed: ConvWorkspace::new(1, 1, 1, 1),
            scratch: scalar_contour(&ctx),
            screened: scalar_contour(&ctx),
        };
        let (mut worst, mut residual) = (0.0f64, 0.0f64);
        for q in 0..4 {
            let (d0, p) = (
                ws.free.get(KPointIdx(q), 0).clone(),
                ws.polarization.get(KPointIdx(q), 0).clone(),
            );
            let mut f = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            let mut fcc = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            for tstp in MATSUBARA..=4 {
                kernel_forward(tstp, &ctx, &d0, &p, &mut f, &mut tools.forward);
                kernel_forward(tstp, &ctx, &p, &d0, &mut fcc, &mut tools.backward);
            }
            // the full convolution of the library, negated
            let (mut c1, mut c2) = (
                ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
                ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            );
            convolution(&mut c1, &d0, &d0, None, &p, &p, &integ, 5.0, 0.1);
            convolution(&mut c2, &p, &p, None, &d0, &d0, &integ, 5.0, 0.1);
            for c in [&mut c1, &mut c2] {
                for z in c
                    .mat
                    .raw_mut()
                    .iter_mut()
                    .chain(c.ret.raw_mut())
                    .chain(c.lmix.raw_mut())
                    .chain(c.less.raw_mut())
                {
                    *z = -*z;
                }
            }
            worst = worst.max(distance(&f, &c1)).max(distance(&fcc, &c2));
            // the solve and the residual in the convention of the solver
            let mut d = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            solve(
                MATSUBARA,
                &ctx,
                Solve::Matsubara,
                &mut d,
                &f,
                &fcc,
                &d0,
                &mut tools.vie2,
            )
            .unwrap();
            solve(
                2,
                &ctx,
                Solve::Start,
                &mut d,
                &f,
                &fcc,
                &d0,
                &mut tools.vie2,
            )
            .unwrap();
            for tstp in 3..=4 {
                solve(
                    tstp,
                    &ctx,
                    Solve::Step,
                    &mut d,
                    &f,
                    &fcc,
                    &d0,
                    &mut tools.vie2,
                )
                .unwrap();
            }
            let r = vie2_residual(Rows::All, &d, &f, &fcc, &d0, &integ, 5.0, 0.1);
            residual = residual.max(r.mat).max(r.ret).max(r.less).max(r.lmix);
        }
        eprintln!("kernels {worst:.3e}, residual {residual:.3e}");
        assert!(worst < 1e-13, "kernels {worst}");
        assert!(residual < 1e-11, "residual {residual}");
    }

    /// Case U9: the channels build `- D0 * Pi` and its hermitian conjugate
    /// partner `- Pi * D0` as two different kernels, each equal to the
    /// full convolution of the library on a random Green's function, at
    /// the solver orders 2 and 4 (the polarization of the whole start-up
    /// block enters the kernels of its steps); the correlation term of the
    /// interaction energy is the full convolution `D * Pi`.
    #[test]
    fn channels_build_both_kernels() {
        let (mut worst, mut gap, mut bare) = (0.0f64, f64::MAX, 0.0f64);
        for k in [2i64, 4] {
            let nt = 2 * k + 2;
            let (contour, integ, solver) = context_of(nt, k);
            let h = HamiltonianSet::new(
                &contour,
                SpinLayout::Diagonal { n_orb: 1 },
                4,
                Complex::ZERO,
            );
            let ctx = SolverContext {
                contour: &contour,
                mu: 1.0,
                h: &h,
                integ: &integ,
                solver: &solver,
            };
            let mut approx = KPointMigdal::new(&model(4, Coupling::constant(0.3), 1.2), nt, 0.1);
            let g = approx.core.cell_set(&contour);
            let mut g = GreenSet::zeros(&contour, g.layout(), g.n_points());
            let mut state = 11u64;
            for x in g.iter_mut() {
                randomize(x, &mut state, 1.0);
            }
            let mut sigma = GreenSet::zeros(&contour, g.layout(), g.n_points());
            let mut h_eff = h.clone();
            approx.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
            approx.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
            for tstp in k + 1..=nt {
                approx.step(&ctx, tstp, &g, &mut sigma, &mut h_eff).unwrap();
            }
            let ws = approx.workspace.as_ref().unwrap();
            for q in 0..4 {
                let (d0, p) = (
                    ws.free.get(KPointIdx(q), 0),
                    ws.polarization.get(KPointIdx(q), 0),
                );
                let (mut c1, mut c2) = (
                    ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
                    ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
                );
                convolution(&mut c1, d0, d0, None, p, p, &integ, 5.0, 0.1);
                convolution(&mut c2, p, p, None, d0, d0, &integ, 5.0, 0.1);
                // the correlation term against the convolutions `D * Pi`
                // and `D0 * Pi`, on the diagonal it keeps
                let (d, cd) = (ws.solution.get(KPointIdx(q), 0), &ws.correlation[q]);
                let mut c3 = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
                convolution(&mut c3, d, d, None, p, p, &integ, 5.0, 0.1);
                for tstp in MATSUBARA..=nt {
                    let i = index(tstp, cd.len());
                    worst = worst.max((cd[i] - diagonal(&c3, tstp)).abs());
                    bare = bare.max((cd[i] - diagonal(&c1, tstp)).abs());
                }
                for c in [&mut c1, &mut c2] {
                    for z in c
                        .mat
                        .raw_mut()
                        .iter_mut()
                        .chain(c.ret.raw_mut())
                        .chain(c.lmix.raw_mut())
                        .chain(c.less.raw_mut())
                    {
                        *z = -*z;
                    }
                }
                let (f, fcc) = (
                    ws.kernel.get(KPointIdx(q), 0),
                    ws.kernel_cc.get(KPointIdx(q), 0),
                );
                worst = worst.max(distance(f, &c1)).max(distance(fcc, &c2));
                gap = gap.min(distance(f, fcc));
            }
        }
        eprintln!("kernels {worst:.3e}, |F - Fcc| {gap:.3e}, |D Pi - D0 Pi| {bare:.3e}");
        assert!(worst < 1e-13, "kernels {worst}");
        assert!(gap > 1e-3, "the kernels coincide: {gap}");
        assert!(bare > 1e-3, "the correlation term is the bare one: {bare}");
    }
    /// Case U10: the phonon propagator of the small non-stationary kernel
    /// `Pi = eps * s (t1) D0 (w') s (t2)` is the Born term `D0 + D0 * Pi *
    /// D0` up to the second order in `eps` and solves its equation on
    /// every stored element; the two orders `- D0 * Pi` and `- Pi * D0`
    /// of the kernels enter the solve each with its own role.
    #[test]
    fn born_term_of_a_nonstationary_kernel() {
        let (contour, integ, solver) = context(6);
        let h = HamiltonianSet::new(
            &contour,
            SpinLayout::Diagonal { n_orb: 1 },
            1,
            Complex::ZERO,
        );
        let ctx = SolverContext {
            contour: &contour,
            mu: 0.0,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        // the vertex product: a smooth switch of the coupling
        let s = |t: f64| 0.4 + 0.6 / (1.0 + (-(t - 0.5) / 0.3).exp());
        let mut vertex: Vec<Vec<f64>> = (0..=6).map(|tstp| vec![s(tstp as f64 * 0.1)]).collect();
        vertex.push(vec![s(0.0)]);
        let mut defect = Vec::new();
        let mut residual = 0.0f64;
        for eps in [1e-3f64, 1e-4] {
            let new = || ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            let (mut d0, mut p) = (new(), new());
            green_single_pole(&mut d0, 1.0, 5.0, 0.1);
            green_single_pole(&mut p, 1.7, 5.0, 0.1);
            for tstp in MATSUBARA..=6 {
                d0.smul_at(tstp, Complex::new(2.0, 0.0));
                p.smul_at(tstp, Complex::new(2.0 * eps, 0.0));
                scale_step(tstp, &mut p, &vertex, 0);
            }
            let mut tools = Tools {
                vie2: Vie2Workspace::new(2, 1, 8),
                forward: ConvWorkspace::new(1, 1, 1, 1),
                backward: ConvWorkspace::new(1, 1, 1, 1),
                mixed: ConvWorkspace::new(1, 1, 1, 1),
                scratch: scalar_contour(&ctx),
                screened: scalar_contour(&ctx),
            };
            let (mut f, mut fcc, mut d) = (new(), new(), new());
            for tstp in MATSUBARA..=6 {
                kernel_forward(tstp, &ctx, &d0, &p, &mut f, &mut tools.forward);
                kernel_forward(tstp, &ctx, &p, &d0, &mut fcc, &mut tools.backward);
            }
            solve(
                MATSUBARA,
                &ctx,
                Solve::Matsubara,
                &mut d,
                &f,
                &fcc,
                &d0,
                &mut tools.vie2,
            )
            .unwrap();
            solve(
                2,
                &ctx,
                Solve::Start,
                &mut d,
                &f,
                &fcc,
                &d0,
                &mut tools.vie2,
            )
            .unwrap();
            for tstp in 3..=6 {
                solve(
                    tstp,
                    &ctx,
                    Solve::Step,
                    &mut d,
                    &f,
                    &fcc,
                    &d0,
                    &mut tools.vie2,
                )
                .unwrap();
            }
            // the Born term `D0 * Pi * D0`
            let (mut c1, mut c2, mut born) = (new(), new(), new());
            convolution(&mut c1, &d0, &d0, None, &p, &p, &integ, 5.0, 0.1);
            convolution(&mut c2, &p, &p, None, &d0, &d0, &integ, 5.0, 0.1);
            convolution(&mut born, &c1, &c2, None, &d0, &d0, &integ, 5.0, 0.1);
            let mut worst = 0.0f64;
            for t in 0..=6 {
                for u in 0..=t {
                    let z = d.get_less(t, u, 0, 0)
                        - d0.get_less(t, u, 0, 0)
                        - born.get_less(t, u, 0, 0);
                    worst = worst.max(z.abs());
                }
            }
            defect.push(worst);
            let r = vie2_residual(Rows::All, &d, &f, &fcc, &d0, &integ, 5.0, 0.1);
            residual = residual.max(r.mat).max(r.ret).max(r.less).max(r.lmix);
        }
        eprintln!("Born {defect:?}, residual {residual:.3e}");
        assert!(defect[1] < 1e-7, "Born {}", defect[1]);
        // the defect is of the second order in eps
        assert!(defect[0] / defect[1] > 50.0, "Born {defect:?}");
        assert!(defect[0] < 1e-5, "Born {}", defect[0]);
        assert!(residual < 1e-12, "residual {residual}");
    }

    /// Case U3: `g = 0` leaves the phonons free, the self-energy zero and
    /// the field zero.
    #[test]
    fn zero_coupling_is_free() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(
            &contour,
            SpinLayout::Diagonal { n_orb: 1 },
            4,
            Complex::ZERO,
        );
        let ctx = SolverContext {
            contour: &contour,
            mu: 1.0,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let mut approx = KPointMigdal::new(&model(4, Coupling::constant(0.0), 1.0), 4, 0.1);
        let g = approx.core.cell_set(&contour);
        let mut sigma = GreenSet::zeros(&contour, g.layout(), g.n_points());
        let mut h_eff = h.clone();
        approx.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        approx.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        for tstp in 3..=4 {
            approx.step(&ctx, tstp, &g, &mut sigma, &mut h_eff).unwrap();
        }
        let ws = approx.workspace.as_ref().unwrap();
        assert_eq!(sigma.iter().map(norm).sum::<f64>(), 0.0);
        for q in 0..4 {
            // the solve of a vanishing kernel reproduces the free propagator
            // up to the rounding of the fixpoint iterations
            assert!(
                distance(
                    ws.solution.get(KPointIdx(q), 0),
                    ws.free.get(KPointIdx(q), 0)
                ) < 1e-14
            );
            assert_eq!(norm(ws.kernel.get(KPointIdx(q), 0)), 0.0);
        }
        for (hb, hb0) in h_eff.iter().zip(h.iter()) {
            for tstp in MATSUBARA..=4 {
                assert_eq!(hb.block(tstp), hb0.block(tstp));
            }
        }
        assert_eq!(approx.displacement_at(MATSUBARA), (0.0, 0.0));
        assert_eq!(approx.interaction_correlation_at(2), 0.0);
        // the free phonon number of the modes: i D0^< (t, t) = 2 n_B + 1
        let nb = 1.0 / ((5.0f64 * 1.0).exp() - 1.0);
        for q in 0..4 {
            let x = approx.fluctuation_at(MATSUBARA, q);
            assert!((x - (2.0 * nb + 1.0)).abs() < 1e-12, "{x}");
            let x = approx.fluctuation_at(3, q);
            assert!((x - (2.0 * nb + 1.0)).abs() < 1e-12, "{x}");
        }
    }

    /// Case U6: an entry reads the sources of its own steps alone. The
    /// start-up rows of the displacement read the sources up to the order
    /// of the solver, so the field of the step 1 of the start entry comes
    /// from the source of the step 2 of the same entry, not from an
    /// earlier one: the first evaluation of the start entry writes the
    /// field of a repeated evaluation.
    #[test]
    fn start_entry_reads_its_own_sources() {
        let (contour, integ, solver) = context(4);
        let h = HamiltonianSet::new(
            &contour,
            SpinLayout::Diagonal { n_orb: 1 },
            4,
            Complex::ZERO,
        );
        let ctx = SolverContext {
            contour: &contour,
            mu: 1.0,
            h: &h,
            integ: &integ,
            solver: &solver,
        };
        let m = model(4, Coupling::constant(0.2), 1.0);
        let mut first = KPointMigdal::new(&m, 4, 0.1);
        let mut g = first.core.cell_set(&contour);
        let mut state = 11u64;
        for cb in g.iter_mut() {
            randomize(cb, &mut state, 1.0);
        }
        let mut sigma = GreenSet::zeros(&contour, g.layout(), g.n_points());
        let mut h_eff = h.clone();
        first.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        first.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        let mut again = KPointMigdal::new(&m, 4, 0.1);
        again.matsubara(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        again.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        again.start(&ctx, &g, &mut sigma, &mut h_eff).unwrap();
        for tstp in [0, 1, 2] {
            assert_eq!(first.field_at(tstp), again.field_at(tstp));
            assert_eq!(first.displacement_at(tstp), again.displacement_at(tstp));
        }
    }

    /// Case U5: the vertex product scales the two time arguments of every
    /// element: `Pi_q (1, 2) = g_q (1) g_q (2) P_q (1, 2)`.
    #[test]
    fn vertex_scales_both_ends() {
        let (contour, _integ, _solver) = context(4);
        // a ramp of `g` on `[0.1, 0.3]`
        let m = model(
            4,
            Coupling::driven(0.2, 0.5, Drive::ramp(DriveShape::Linear, 0.1, 0.3)),
            1.0,
        );
        let approx = KPointMigdal::new(&m, 4, 0.1);
        let core = Core::new(m.lattice());
        let pairs = approx.polarization.clone();
        let g = approx.g.clone();
        let mut cell = core.cell_set(&contour);
        let mut state = 11u64;
        for cb in cell.iter_mut() {
            randomize(cb, &mut state, 1.0);
        }
        let mut p = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let mut want = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let mut worst = 0.0f64;
        for tstp in MATSUBARA..=4 {
            polarize(tstp, &core, &pairs, cell.as_slice(), 1, &mut want);
            polarize(tstp, &core, &pairs, cell.as_slice(), 1, &mut p);
            scale_step(tstp, &mut p, &g, 1);
            // the unscaled polarization scaled by hand
            let initial = g.len() - 1;
            for (c, k, first, second) in step_blocks(tstp, &want, initial) {
                let s = g[first][1] * g[second][1];
                for (z, v) in block_mut(&mut want, c, k).iter_mut().zip(block(&p, c, k)) {
                    worst = worst.max((*z * s - *v).abs());
                }
            }
        }
        eprintln!("vertex product {worst:.3e}");
        assert!(worst < 1e-14, "{worst}");
    }
}
