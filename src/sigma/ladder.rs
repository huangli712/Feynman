//
// Project : QuYuan (曲院)
// File    : src/sigma/ladder.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the shared core of the ladder-type approximations
//

//!
//! The shared core of the ladder-type approximations (GW, TPP, TPH):
//! the channel vertex matrices per time step (of the block size for the
//! density channel, of the size of a pair basis for the T-matrix channels
//! of `pairs.rs`), the source of the Hartree-Fock block (`HartreeFock`),
//! the bosonic workspace of the block size,
//! the screening `V X V`, and the three entries of a run (Matsubara,
//! start-up, propagation) written in terms of two closures: the bubble
//! (the source of the ladder equation) and the self-energy contraction.
//!
//! *Remarks* : *Ladder*
//!
//! Every approximation solves `X + F * X = Q` with `F = s Q V`, the
//! sign `s` of the channel, `V` at the second argument of a block on the
//! right and at the first argument on the left (`F^cc = s V Q`), and
//! forms `W = V X V`; the instantaneous part is the Hartree-Fock block of
//! the vertex (`docs/theory/vertex.md`, section 2, or
//! `docs/theory/kanamori.md`, section 3), added
//! to `h_eff` and recorded. The workspace is allocated at the first entry
//! on a block contour of the block size (the grid contour of the tests
//! carries other block sizes).
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};
use kadanoffbaym::vie2::Vie2Workspace;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;
use kadanoffbaym::vie2::{vie2_start, vie2_timestep_ws};

use crate::driver::SolverContext;

use crate::driver::solve_vie2_mat;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::{BareVertex, Cluster, Vertex};
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SolveError};

use crate::greens::SPIN;

use crate::sigma::channel_pair;

use crate::model::{hartree_fock, index};

use crate::sigma::Channel;

/// A stored component of a contour function.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Component {
    /// The Matsubara component.
    Mat,

    /// The retarded component.
    Ret,

    /// The lesser component.
    Less,

    /// The left-mixing component.
    Lmix,
}

/// The source of the Hartree-Fock block of a ladder core.
pub(crate) enum HartreeFock {
    /// The density-density vertex of the cluster: `model::hartree_fock`.
    Density(Vertex),

    /// The antisymmetrized bare vertex of the Kanamori interaction:
    /// `BareVertex::hartree_fock` (`docs/theory/kanamori.md`, section 3).
    Kanamori(BareVertex),
}

impl HartreeFock {
    /// Adds `Sigma^HF` of the step `tstp`, built from the density matrix
    /// of the block `gb`, to `h_eff[tstp]` of the block and returns the
    /// block.
    pub(crate) fn add(&self, tstp: i64, gb: &ContourGreen, hb: &mut TimeFunction) -> DenseMat {
        match self {
            HartreeFock::Density(v) => add_hartree(tstp, gb, v.at(tstp), hb),
            HartreeFock::Kanamori(bare) => {
                let sh = bare.hartree_fock(tstp, &density_matrix(gb, tstp));
                for (x, y) in hb.block_mut(tstp).iter_mut().zip(sh.raw()) {
                    *x += *y;
                }
                sh
            }
        }
    }
}

/// The core of a ladder-type approximation: the per-step records and the
/// workspace; an approximation adds its bubble and its self-energy
/// contraction.
pub(crate) struct LadderCore {
    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara slot
    /// (the initial state); recorded for the energy observables.
    sigma_h: Vec<DenseMat>,

    /// The vertex matrices of the channel of the library steps `0..=nt`,
    /// then the Matsubara slot (the initial values).
    pub vertex: Vec<DenseMat>,

    /// The source of the Hartree-Fock block.
    hf: HartreeFock,

    /// The bosonic workspace; allocated at the first entry.
    pub workspace: Option<Workspace>,

    /// The name of the approximation in the messages.
    quantity: String,

    /// The Hubbard channel of the interaction energy
    /// (`docs/theory/channels.md`): the on-site parts of the vertex of a
    /// model with a bond; `None` without a bond.
    channel: Option<ChannelCore>,
}

impl LadderCore {
    /// The core for `cluster` on a grid with `nt` real-time steps of
    /// `hstep`, the channel vertex of a step built by `vertex` from the
    /// on-site couplings (the on-site channels of the T matrices).
    pub fn new(
        cluster: &Cluster,
        nt: i64,
        hstep: f64,
        name: &str,
        vertex: fn(&[f64], usize) -> DenseMat,
    ) -> LadderCore {
        assert!(nt >= 1, "{name}: at least one real-time step");
        let n = cluster.n_site_orbitals();
        let d = cluster.n_spin_orbitals();
        let mut u = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            u.push((0..n).map(|i| cluster.u_at(i, t)).collect::<Vec<f64>>());
        }
        u.push((0..n).map(|i| cluster.u_initial(i)).collect());
        let vertex = u.iter().map(|ui| vertex(ui, d)).collect();
        let hf = HartreeFock::Density(Vertex::new(cluster, nt, hstep));
        LadderCore::from_steps(nt, name, d, vertex, hf)
    }

    /// The core whose channel vertex is the density-density vertex of the
    /// cluster itself (`vertex`): the vertex of every block of the channel
    /// and the Hartree-Fock block.
    pub fn from_vertex(cluster: &Cluster, nt: i64, name: &str, vertex: Vertex) -> LadderCore {
        let d = cluster.n_spin_orbitals();
        let (blocks, hf) = (vertex.blocks().to_vec(), HartreeFock::Density(vertex));
        LadderCore::from_steps(nt, name, d, blocks, hf)
    }

    /// The core of the per-step channel `vertex` (the steps `0..=nt`, then
    /// the Matsubara slot; a matrix of any block size, the pair basis of a
    /// T-matrix channel included) and the Hartree-Fock source `hf`: the
    /// records of `nt + 2` steps for the dense block of the `d`
    /// spin-orbitals.
    pub fn from_steps(
        nt: i64,
        name: &str,
        d: usize,
        vertex: Vec<DenseMat>,
        hf: HartreeFock,
    ) -> LadderCore {
        assert!(
            vertex.len() == nt as usize + 2,
            "{name}: the channel vertex needs {} steps, got {}",
            nt as usize + 2,
            vertex.len()
        );
        LadderCore {
            sigma_h: vec![DenseMat::zeros(d); nt as usize + 2],
            vertex,
            hf,
            workspace: None,
            quantity: name.to_string(),
            channel: None,
        }
    }

    /// The block of `Sigma^HF` written for the library step `tstp`
    /// (`MATSUBARA` for the Matsubara slot) by the latest entry.
    pub fn sigma_hartree_at(&self, tstp: i64) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())]
    }

    /// The vertex matrix at the library step `tstp` (`MATSUBARA` for the
    /// initial values).
    pub fn vertex_at(&self, tstp: i64) -> &DenseMat {
        &self.vertex[index(tstp, self.vertex.len())]
    }

    /// Adds the on-site parts of the vertex for the channel of the
    /// interaction energy (`docs/theory/channels.md`) of a model with a
    /// bond: `tagged` the on-site part of the channel vertex of every
    /// step (the size of the channel) and `density` the on-site density
    /// vertex, for the Hartree-Fock part; without `density` the core
    /// never resolves the channel.
    pub fn with_channel(mut self, tagged: Vec<DenseMat>, density: Option<Vertex>) -> LadderCore {
        if let Some(density) = density {
            assert!(
                tagged.len() == self.vertex.len(),
                "{}: the channel vertex needs {} steps, got {}",
                self.quantity,
                self.vertex.len(),
                tagged.len()
            );
            self.channel = Some(ChannelCore {
                tagged,
                density,
                resolved: false,
                record: None,
            });
        }
        self
    }

    /// Lets the core resolve the channel from now on: the trait method
    /// `SelfEnergy::resolve_channels` of the approximation; a model
    /// without a bond keeps the channel unresolved.
    pub fn resolve_channels(&mut self) {
        if let Some(core) = &mut self.channel {
            core.resolved = true;
        }
    }

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot, of a
    /// run that resolves the channel; `None` otherwise.
    pub fn hubbard_channel(&self) -> Option<&[f64]> {
        self.channel
            .as_ref()
            .and_then(|core| core.record.as_ref())
            .map(Channel::energy)
    }

    /// The Matsubara entry: the bubble `Q` on the Matsubara component,
    /// `X` by the fixed-point solve of `solve_vie2_mat`, `W`, then the
    /// self-energy on the component, for every block.
    #[allow(clippy::too_many_arguments)]
    pub fn write_matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        bubble: &dyn Fn(i64, &ContourGreen, &mut ContourGreen),
        sign: f64,
        self_energy: &dyn Fn(i64, &ContourGreen, &ContourGreen, &mut ContourGreen),
    ) -> Result<(), SolveError> {
        let t_index = index(MATSUBARA, self.sigma_h.len());
        let ws = self
            .workspace
            .get_or_insert_with(|| Workspace::new(ctx, self.vertex[0].nrows()));
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            let step = |ws: &mut Workspace,
                        gb: &ContourGreen,
                        sb: &mut ContourGreen|
             -> Result<(), SolveError> {
                bubble(MATSUBARA, gb, &mut ws.source);
                kernels(
                    MATSUBARA,
                    &ws.source,
                    &self.vertex,
                    sign,
                    &mut ws.kernel,
                    &mut ws.kernel_cc,
                );
                solve_vie2_mat(
                    &mut ws.solution,
                    &ws.kernel,
                    &ws.kernel_cc,
                    &ws.source,
                    ctx.integ,
                    ctx.solver.beta,
                    ctx.solver.residual_tol,
                )
                .map_err(|failure| {
                    SolveError::residual(self.quantity.clone(), failure, ctx.solver.residual_tol)
                })?;
                screen(MATSUBARA, &ws.solution, &self.vertex, &mut ws.screened);
                self_energy(MATSUBARA, gb, &ws.screened, sb);
                Ok(())
            };
            step(ws, gb, sb)?;
            tag_channel(
                &mut self.channel,
                ctx,
                MATSUBARA,
                &ws.solution,
                &self.vertex,
                gb,
                self_energy,
            );
            last = Some(self.hf.add(MATSUBARA, gb, hb));
        }
        add_channel_energies(&mut self.channel, ctx, MATSUBARA..=MATSUBARA, g);
        if let Some(sh) = last {
            self.sigma_h[t_index] = sh;
        }
        Ok(())
    }

    /// The start-up steps `0..=k`: the bubble and the kernels of every
    /// step first, one `vie2_start`, then `W` and the self-energy per
    /// step, for every block.
    #[allow(clippy::too_many_arguments)]
    pub fn write_start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        bubble: &dyn Fn(i64, &ContourGreen, &mut ContourGreen),
        sign: f64,
        self_energy: &dyn Fn(i64, &ContourGreen, &ContourGreen, &mut ContourGreen),
    ) -> Result<(), SolveError> {
        let k = ctx.order();
        let ws = self
            .workspace
            .get_or_insert_with(|| Workspace::new(ctx, self.vertex[0].nrows()));
        let mut last = vec![None; k as usize + 1];
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            for tstp in 0..=k {
                bubble(tstp, gb, &mut ws.source);
                kernels(
                    tstp,
                    &ws.source,
                    &self.vertex,
                    sign,
                    &mut ws.kernel,
                    &mut ws.kernel_cc,
                );
            }
            vie2_start(
                &mut ws.solution,
                &ws.kernel,
                &ws.kernel_cc,
                &ws.source,
                k,
                ctx.solver.beta,
                ctx.hstep(),
            );
            for tstp in 0..=k {
                screen(tstp, &ws.solution, &self.vertex, &mut ws.screened);
                self_energy(tstp, gb, &ws.screened, sb);
                last[tstp as usize] = Some(self.hf.add(tstp, gb, hb));
                tag_channel(
                    &mut self.channel,
                    ctx,
                    tstp,
                    &ws.solution,
                    &self.vertex,
                    gb,
                    self_energy,
                );
            }
        }
        add_channel_energies(&mut self.channel, ctx, 0..=k, g);
        for (tstp, sh) in last.into_iter().enumerate() {
            if let Some(sh) = sh {
                self.sigma_h[tstp] = sh;
            }
        }
        Ok(())
    }

    /// A propagation step: the bubble and the kernels of the step, one
    /// `vie2_timestep_ws`, then `W` and the self-energy on the step, for
    /// every block.
    #[allow(clippy::too_many_arguments)]
    pub fn write_step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        bubble: &dyn Fn(i64, &ContourGreen, &mut ContourGreen),
        sign: f64,
        self_energy: &dyn Fn(i64, &ContourGreen, &ContourGreen, &mut ContourGreen),
    ) -> Result<(), SolveError> {
        let t_index = index(tstp, self.sigma_h.len());
        let ws = self
            .workspace
            .get_or_insert_with(|| Workspace::new(ctx, self.vertex[0].nrows()));
        let mut last = None;
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            bubble(tstp, gb, &mut ws.source);
            kernels(
                tstp,
                &ws.source,
                &self.vertex,
                sign,
                &mut ws.kernel,
                &mut ws.kernel_cc,
            );
            ws.vie2.reset();
            vie2_timestep_ws(
                tstp,
                &mut ws.solution,
                &ws.kernel,
                &ws.kernel_cc,
                &ws.source,
                ctx.integ,
                ctx.solver.beta,
                ctx.hstep(),
                &mut ws.vie2,
            );
            screen(tstp, &ws.solution, &self.vertex, &mut ws.screened);
            self_energy(tstp, gb, &ws.screened, sb);
            last = Some(self.hf.add(tstp, gb, hb));
            tag_channel(
                &mut self.channel,
                ctx,
                tstp,
                &ws.solution,
                &self.vertex,
                gb,
                self_energy,
            );
        }
        add_channel_energies(&mut self.channel, ctx, tstp..=tstp, g);
        if let Some(sh) = last {
            self.sigma_h[t_index] = sh;
        }
        Ok(())
    }
}

/// The bosonic blocks of the block size and the VIE2 workspace of the
/// library.
pub(crate) struct Workspace {
    /// The source `Q` of the ladder equation (the bubble).
    pub source: ContourGreen,

    /// The kernel `F` and its hermitian-conjugate partner `F^cc`.
    pub kernel: ContourGreen,

    /// The hermitian-conjugate partner `F^cc` of the kernel.
    pub kernel_cc: ContourGreen,

    /// The solution `X` of the ladder equation.
    pub solution: ContourGreen,

    /// The screened object `W = V X V`.
    pub screened: ContourGreen,

    /// The VIE2 workspace of the library.
    pub vie2: Vie2Workspace,
}

impl Workspace {
    /// The bosonic blocks on a block contour of the block size `d` (the
    /// grid of `ctx.contour`), zero, with the VIE2 workspace of the
    /// solver order.
    fn new(ctx: &SolverContext, d: usize) -> Workspace {
        let zeros = || ContourGreen::new(&block_contour(ctx.contour, d), Sign::Bose, Complex::ZERO);
        Workspace {
            source: zeros(),
            kernel: zeros(),
            kernel_cc: zeros(),
            solution: zeros(),
            screened: zeros(),
            vie2: Vie2Workspace::new(ctx.order(), d, ctx.contour.ntau as usize),
        }
    }

    /// The auxiliary pair of the workspace (V6e of the v4 plan): `chi`,
    /// the solution, and `screened`, of the channel `channel` of a
    /// cluster on the basis `basis`.
    pub(crate) fn auxiliaries<'a>(
        &'a self,
        channel: AuxChannel,
        basis: AuxBasis,
    ) -> [Auxiliary<'a>; 2] {
        channel_pair(channel, None, None, basis, &self.solution, &self.screened)
    }
}

/// A contour of the grid of `contour` with the block size `d`.
pub(crate) fn block_contour(contour: &Contour, d: usize) -> Contour {
    Contour::new(
        contour.nt,
        contour.ntau,
        d as i64,
        d as i64,
        contour.tmax(),
        contour.beta,
    )
}

/// The spin-flip vertex of the on-site Hubbard interaction in the
/// spin-orbital basis: `V_{(i s), (i s')} = U_i delta_{s, 1 - s'}`,
/// opposite spins on the site `i` (the reference of the unit tests).
#[cfg(test)]
pub(crate) fn vertex_spin_flip(u: &[f64], d: usize) -> DenseMat {
    let mut v = DenseMat::zeros(d);
    for (i, &ui) in u.iter().enumerate() {
        for s in 0..SPIN {
            v.set(SPIN * i + s, SPIN * i + (1 - s), Complex::new(ui, 0.0));
        }
    }
    v
}

/// The spin-diagonal vertex of the on-site Hubbard interaction:
/// `V'_{a a} = U_a` on every spin-orbital (TPH).
pub(crate) fn vertex_spin_diagonal(u: &[f64], d: usize) -> DenseMat {
    let mut v = DenseMat::zeros(d);
    for (i, &ui) in u.iter().enumerate() {
        for s in 0..SPIN {
            v.set(SPIN * i + s, SPIN * i + s, Complex::new(ui, 0.0));
        }
    }
    v
}

/// The block `k` of the component.
pub(crate) fn block(g: &ContourGreen, c: Component, k: usize) -> &[Complex] {
    match c {
        Component::Mat => g.mat.block(k),
        Component::Ret => g.ret.block(k),
        Component::Less => g.less.block(k),
        Component::Lmix => g.lmix.block(k),
    }
}

/// The mutable block `k` of the component.
pub(crate) fn block_mut(g: &mut ContourGreen, c: Component, k: usize) -> &mut [Complex] {
    match c {
        Component::Mat => g.mat.block_mut(k),
        Component::Ret => g.ret.block_mut(k),
        Component::Less => g.less.block_mut(k),
        Component::Lmix => g.lmix.block_mut(k),
    }
}

/// The stored blocks of the step `tstp` of `g`: the component, the block
/// index and the positions of the vertex at the first and the second
/// argument (the last position of a per-step record is the initial
/// value, at the Matsubara end).
pub(crate) fn step_blocks(
    tstp: i64,
    g: &ContourGreen,
    initial: usize,
) -> Vec<(Component, usize, usize, usize)> {
    let mut out = Vec::new();
    if tstp == MATSUBARA {
        for m in 0..=g.ntau {
            out.push((Component::Mat, m, initial, initial));
        }
        return out;
    }
    let ntau = g.ntau as i64;
    for m in 0..=tstp {
        out.push((
            Component::Ret,
            g.ret.idx(tstp, m),
            tstp as usize,
            m as usize,
        ));
        out.push((
            Component::Less,
            g.less.idx(m, tstp),
            m as usize,
            tstp as usize,
        ));
    }
    for m in 0..=ntau {
        out.push((Component::Lmix, g.lmix.idx(tstp, m), tstp as usize, initial));
    }
    out
}

/// The kernels of the VIE2 on the step: `F = s Q V` with the vertex at
/// the second argument of every block, `F^cc = s V Q` with the vertex at
/// the first argument.
pub(crate) fn kernels(
    tstp: i64,
    q: &ContourGreen,
    vertex: &[DenseMat],
    sign: f64,
    f: &mut ContourGreen,
    fcc: &mut ContourGreen,
) {
    let (d, d2) = (q.size1, q.size2);
    let initial = vertex.len() - 1;
    for (c, k, first, second) in step_blocks(tstp, q, initial) {
        let qb = DenseMat::from_slice(d, d2, block(q, c, k));
        let mut fb = qb.mat_mul(&vertex[second]);
        fb.scale(sign);
        let mut fccb = vertex[first].mat_mul(&qb);
        fccb.scale(sign);
        block_mut(f, c, k).copy_from_slice(fb.raw());
        block_mut(fcc, c, k).copy_from_slice(fccb.raw());
    }
}

/// `W = V X V` of the step, one vertex at the first argument of every
/// block and the other at the second: the channel of the interaction
/// energy replaces one of the two by the on-site part of the vertex
/// (`docs/theory/channels.md`, section 3).
pub(crate) fn screen_with(
    tstp: i64,
    x: &ContourGreen,
    left: &[DenseMat],
    right: &[DenseMat],
    w: &mut ContourGreen,
) {
    let (d, d2) = (x.size1, x.size2);
    let initial = left.len() - 1;
    for (c, k, first, second) in step_blocks(tstp, x, initial) {
        let xb = DenseMat::from_slice(d, d2, block(x, c, k));
        let wb = left[first].mat_mul(&xb).mat_mul(&right[second]);
        block_mut(w, c, k).copy_from_slice(wb.raw());
    }
}

/// `W = V X V` of the step, the vertex at the two arguments of every
/// block.
pub(crate) fn screen(tstp: i64, x: &ContourGreen, vertex: &[DenseMat], w: &mut ContourGreen) {
    screen_with(tstp, x, vertex, vertex, w);
}

/// Adds `Sigma^HF` of the step, the Hartree-Fock block (HF) of
/// `docs/theory/vertex.md` built from the vertex `v` and the density
/// matrix of the block, to `h_eff[tstp]` of the block and returns the
/// block.
pub(crate) fn add_hartree(
    tstp: i64,
    gb: &ContourGreen,
    v: &DenseMat,
    hb: &mut TimeFunction,
) -> DenseMat {
    let rho = density_matrix(gb, tstp);
    let sh = hartree_fock(v, &rho);
    for (x, y) in hb.block_mut(tstp).iter_mut().zip(sh.raw()) {
        *x += *y;
    }
    sh
}

/// The Hubbard channel of a ladder core (`docs/theory/channels.md`): the
/// on-site parts of the vertex of a model with a bond, and the record of
/// a run that resolves the channel.
struct ChannelCore {
    /// The on-site part of the channel vertex of every step, the size of
    /// the channel: the spin-orbitals of the density vertex, the pairs of
    /// a T matrix.
    tagged: Vec<DenseMat>,

    /// The on-site part of the density vertex, for the Hartree-Fock part
    /// of the channel energy.
    density: Vertex,

    /// Whether the run asked for the channel
    /// (`SelfEnergy::resolve_channels`).
    resolved: bool,

    /// The record of the two tagged self-energies and `E_U`; allocated at
    /// the first entry of a run that resolves the channel.
    record: Option<Channel>,
}

/// The channel of the step of a ladder core (`docs/theory/channels.md`,
/// section 3): the two tagged screenings `W^{(L)}`, `W^{(R)}` of the
/// solution, the two tagged self-energies by the contraction
/// `self_energy` of the approximation and the Hartree-Fock part; nothing
/// for a run that does not resolve the channel.
#[allow(clippy::too_many_arguments)]
fn tag_channel(
    channel: &mut Option<ChannelCore>,
    ctx: &SolverContext,
    tstp: i64,
    solution: &ContourGreen,
    vertex: &[DenseMat],
    gb: &ContourGreen,
    self_energy: &dyn Fn(i64, &ContourGreen, &ContourGreen, &mut ContourGreen),
) {
    let Some(core) = channel.as_mut().filter(|core| core.resolved) else {
        return;
    };
    let (d, m) = (gb.size1, core.tagged[0].nrows());
    let ChannelCore {
        tagged,
        density,
        record,
        ..
    } = core;
    let tagged: &[DenseMat] = tagged;
    let record = record.get_or_insert_with(|| Channel::new(ctx, d, m));
    for (w, (left, right)) in record
        .screened
        .iter_mut()
        .zip([(tagged, vertex), (vertex, tagged)])
    {
        screen_with(tstp, solution, left, right, w);
    }
    record.tag(tstp, gb, self_energy);
    record.write_hartree_fock(tstp, density.at(tstp), gb);
}

/// The channel energies of the steps `tstps`
/// (`docs/theory/channels.md`, section 5): the Galitskii term of the
/// tagged pair of every block of `g` added to the Hartree-Fock part of
/// the step; nothing for a run that does not resolve the channel.
fn add_channel_energies(
    channel: &mut Option<ChannelCore>,
    ctx: &SolverContext,
    tstps: std::ops::RangeInclusive<i64>,
    g: &GreenSet,
) {
    if let Some(record) = channel.as_mut().and_then(|core| core.record.as_mut()) {
        for gb in g.iter() {
            for tstp in tstps.clone() {
                record.add_correlation(ctx, tstp, gb);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, Sign};

    use kadanoffbaym::linalg::scale_c;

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

    /// Fills every stored element of `g` with pseudo-random numbers.
    fn randomize(g: &mut ContourGreen, state: &mut u64) {
        for z in g.mat.raw_mut() {
            *z = random(state);
        }
        for z in g.ret.raw_mut() {
            *z = random(state);
        }
        for z in g.lmix.raw_mut() {
            *z = random(state);
        }
        for z in g.less.raw_mut() {
            *z = random(state);
        }
    }

    /// The two vertex matrices of a dimer: the spin-flip one connects
    /// `(i, s)` to `(i, 1 - s)`, the spin-diagonal one `(i, s)` to itself.
    #[test]
    fn vertex_matrices() {
        let u = [0.7, -1.3];
        let flip = vertex_spin_flip(&u, 4);
        let diagonal = vertex_spin_diagonal(&u, 4);
        for (i, &ui) in u.iter().enumerate() {
            for s in 0..SPIN {
                let (a, b) = (SPIN * i + s, SPIN * i + (1 - s));
                assert_eq!(flip.get(a, b), Complex::new(ui, 0.0));
                assert_eq!(flip.get(a, a), Complex::ZERO);
                assert_eq!(diagonal.get(a, a), Complex::new(ui, 0.0));
                assert_eq!(diagonal.get(a, b), Complex::ZERO);
            }
        }
    }

    /// The screening with one vertex factor replaced is linear in that
    /// factor at both time arguments (acceptance item 6 of
    /// `docs/theory/channels.md`): `U X V + V_b X V = V X V` and
    /// `V X U + V X V_b = V X V`, with `V = U + V_b` the on-site part and
    /// the bond part of a vertex under a time-dependent `U`.
    #[test]
    fn tagged_screening_is_linear() {
        let contour = Contour::new(3, 8, 4, 4, 0.3, 5.0);
        let bond = vertex_spin_diagonal(&[0.3, 0.3], 4);
        // `U = 0.5` at the steps 0 and the initial values, 1.5 afterwards
        let (mut tagged, mut vertex) = (Vec::new(), Vec::new());
        for u in [0.5, 1.5, 1.5, 1.5, 0.5] {
            let mut v = bond.clone();
            v.axpy(1.0, &vertex_spin_flip(&[u, u], 4));
            tagged.push(vertex_spin_flip(&[u, u], 4));
            vertex.push(v);
        }
        let bonds: Vec<DenseMat> = (0..5).map(|_| bond.clone()).collect();
        let mut x = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        randomize(&mut x, &mut 11);
        let zeros = || ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let (mut full, mut part, mut rest) = (zeros(), zeros(), zeros());
        for tstp in [MATSUBARA, 0, 1, 2, 3] {
            screen(tstp, &x, &vertex, &mut full);
            for swapped in [false, true] {
                // the on-site part and the bond part at the left, or at the right
                let (left, right) = if swapped {
                    (&vertex, &tagged)
                } else {
                    (&tagged, &vertex)
                };
                screen_with(tstp, &x, left, right, &mut part);
                if swapped {
                    screen_with(tstp, &x, &vertex, &bonds, &mut rest);
                } else {
                    screen_with(tstp, &x, &bonds, &vertex, &mut rest);
                }
                for (c, k, _, _) in step_blocks(tstp, &x, 4) {
                    let (a, b, f) = (block(&part, c, k), block(&rest, c, k), block(&full, c, k));
                    for ((p, q), r) in a.iter().zip(b).zip(f) {
                        let err = (*p + *q - *r).abs();
                        assert!(
                            err <= 1e-13,
                            "tstp {tstp}, swapped {swapped}, {c:?} block {k}: {err}"
                        );
                    }
                }
            }
        }
    }

    /// The kernels `F = s Q V` and `F^cc = s V Q` carry the vertex at the
    /// second and the first argument of every block, under a time-dependent
    /// `U`.
    #[test]
    fn kernels_carry_the_vertex_at_the_arguments() {
        let contour = Contour::new(3, 8, 4, 4, 0.3, 5.0);
        // U = 0.5 at the steps 0 and the initial values, 1.5 afterwards
        let vertex = vec![
            vertex_spin_flip(&[0.5, 0.5], 4),
            vertex_spin_flip(&[1.5, 1.5], 4),
            vertex_spin_flip(&[1.5, 1.5], 4),
            vertex_spin_flip(&[1.5, 1.5], 4),
            vertex_spin_flip(&[0.5, 0.5], 4),
        ];
        let mut q = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        randomize(&mut q, &mut 11);
        let (mut f, mut fcc) = (
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
            ContourGreen::new(&contour, Sign::Bose, Complex::ZERO),
        );
        let (d, d2) = (q.size1, q.size2);
        let mat = |blk: &[Complex]| DenseMat::from_slice(d, d2, blk);
        let initial = vertex.len() - 1;
        let minus = Complex::new(-1.0, 0.0);
        // (component, block, vertex at the first argument, at the second)
        let cases = [
            (Component::Ret, q.ret.idx(1, 0), 1, 0),
            (Component::Ret, q.ret.idx(1, 1), 1, 1),
            (Component::Less, q.less.idx(0, 1), 0, 1),
            (Component::Less, q.less.idx(1, 1), 1, 1),
            (Component::Lmix, q.lmix.idx(1, 3), 1, initial),
        ];
        for sign in [-1.0, 1.0] {
            kernels(1, &q, &vertex, sign, &mut f, &mut fcc);
            for (c, k, first, second) in cases {
                let qb = mat(block(&q, c, k));
                let want_f = scale_c(&qb.mat_mul(&vertex[second]), Complex::new(sign, 0.0));
                let want_fcc = scale_c(&vertex[first].mat_mul(&qb), Complex::new(sign, 0.0));
                assert_eq!(block(&f, c, k), want_f.raw(), "F of {c:?} block {k}");
                assert_eq!(block(&fcc, c, k), want_fcc.raw(), "F^cc of {c:?} block {k}");
            }
            kernels(MATSUBARA, &q, &vertex, sign, &mut f, &mut fcc);
            for m in 0..=contour.ntau as usize {
                let qb = mat(q.mat.block(m));
                let want_f = scale_c(&qb.mat_mul(&vertex[initial]), Complex::new(sign, 0.0));
                assert_eq!(f.mat.block(m), want_f.raw(), "F^M block {m}");
            }
            // the screening `W = V X V` at the two arguments
            screen(1, &q, &vertex, &mut f);
            for (c, k, first, second) in cases {
                let qb = mat(block(&q, c, k));
                let want = vertex[first].mat_mul(&qb).mat_mul(&vertex[second]);
                assert_eq!(block(&f, c, k), want.raw(), "W of {c:?} block {k}");
            }
        }
        let _ = minus;
    }
}
