//
// Project : QuYuan (曲院)
// File    : tests/util/sigma.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the approximations that validate the driver
//

//! The test approximations of the driver, written against the public
//! trait: the vanishing self-energy, a given self-energy, an
//! instantaneous self-energy with a feedback above one, a self-energy
//! whose loop never converges, and an approximation with an auxiliary
//! quantity solved by a VIE2.

use kadanoffbaym::base::MatsubaraMethod;
use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::{Contour, ContourGreen, MATSUBARA};
use kadanoffbaym::vie2::Vie2Workspace;

use kadanoffbaym::observables::density_matrix;

use kadanoffbaym::vie2::{vie2_mat, vie2_start, vie2_timestep_ws};

use feynman::driver::Rows;
use feynman::driver::{SolverContext, Stage};
use feynman::greens::{GreenSet, HamiltonianSet, SpinLayout};
use feynman::sigma::{SelfEnergy, SolveError};

use feynman::driver::vie2_residual;

/// `factor * g`, a new function.
fn scaled(g: &ContourGreen, factor: f64) -> ContourGreen {
    let mut f = g.clone();
    f.smul(Complex::new(factor, 0.0));
    f
}

/// The error of an inner residual above the threshold.
fn residual_error(quantity: &str, stage: &str, residual: f64, tol: f64) -> SolveError {
    SolveError {
        quantity: quantity.to_string(),
        message: format!("{stage} residual {residual:.6e} exceeds residual_tol {tol:.6e}"),
    }
}

/// The vanishing self-energy: the driver must reproduce the free
/// propagator of the library.
pub struct ZeroSelfEnergy;

impl ZeroSelfEnergy {
    fn write(&mut self, sigma: &mut GreenSet) -> Result<(), SolveError> {
        for sb in sigma.iter_mut() {
            sb.set_zero();
        }
        Ok(())
    }
}

impl SelfEnergy for ZeroSelfEnergy {
    fn name(&self) -> &'static str {
        "zero"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(sigma)
    }

    fn start(
        &mut self,
        _ctx: &SolverContext,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(sigma)
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        _tstp: i64,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(sigma)
    }

    fn reset(&mut self) {}
}

/// A given self-energy that does not depend on `g`.
pub struct GivenSelfEnergy {
    /// The self-energy written at every entry.
    pub sigma: GreenSet,
}

impl GivenSelfEnergy {
    fn write(&mut self, sigma: &mut GreenSet) -> Result<(), SolveError> {
        for (sb, fixed) in sigma.iter_mut().zip(self.sigma.iter()) {
            sb.memcpy_from(fixed);
        }
        Ok(())
    }
}

impl SelfEnergy for GivenSelfEnergy {
    fn name(&self) -> &'static str {
        "given"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(sigma)
    }

    fn start(
        &mut self,
        _ctx: &SolverContext,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(sigma)
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        _tstp: i64,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(sigma)
    }

    fn reset(&mut self) {}
}

/// An instantaneous self-energy `Sigma_h[a, a] = c * rho[p(a), p(a)]`: the
/// density of the partner spin-orbital `p(a)` of the block (the other
/// spin of the same orbital, `a + 1` for an even `a` and `a - 1` for an
/// odd one), added to `h_eff`; the two-time self-energy is zero. The
/// Hartree-like feedback has the gain `c * f'(K)`, above one for a large
/// `c`: the linear mixing of the Matsubara loop cannot reach the symmetric
/// fixed point, the Anderson acceleration can.
pub struct InstantaneousSelfEnergy {
    /// The coupling of the partner density.
    pub c: f64,
}

impl InstantaneousSelfEnergy {
    fn write(
        &self,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        tstp: i64,
    ) -> Result<(), SolveError> {
        for ((gb, sb), hb) in g.iter().zip(sigma.iter_mut()).zip(h_eff.iter_mut()) {
            let rho = density_matrix(gb, tstp);
            let d = rho.nrows();
            let blk = hb.block_mut(tstp);
            for a in 0..d {
                let p = if a % 2 == 0 { a + 1 } else { a - 1 };
                blk[a * d + a] += Complex::new(self.c * rho.get(p, p).re, 0.0);
            }
            sb.set_zero();
        }
        Ok(())
    }
}

impl SelfEnergy for InstantaneousSelfEnergy {
    fn name(&self) -> &'static str {
        "instantaneous"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(g, sigma, h_eff, MATSUBARA)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for n in 0..=ctx.order() {
            self.write(g, sigma, h_eff, n)?;
        }
        Ok(())
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(g, sigma, h_eff, tstp)
    }

    fn reset(&mut self) {}
}

/// A self-energy that grows with every call of one stage, so that the
/// loop of that stage never converges; the other stages see a fixed
/// self-energy.
pub struct NonConvergingSelfEnergy {
    /// The stage whose loop must fail.
    pub stage: Stage,

    /// Growth of the self-energy per call.
    pub amplitude: f64,

    /// The fixed self-energy of the other stages.
    pub base: GreenSet,

    /// Calls so far in the failing stage.
    calls: i64,
}

impl NonConvergingSelfEnergy {
    /// A new approximation that fails in `stage`.
    pub fn new(stage: Stage, amplitude: f64, base: GreenSet) -> Self {
        NonConvergingSelfEnergy {
            stage,
            amplitude,
            base,
            calls: 0,
        }
    }

    fn write(&mut self, stage: Stage, sigma: &mut GreenSet) -> Result<(), SolveError> {
        let calls = if stage == self.stage {
            self.calls += 1;
            self.calls
        } else {
            0
        };
        for (sb, base) in sigma.iter_mut().zip(self.base.iter()) {
            sb.memcpy_from(base);
            if calls > 0 {
                sb.incr_scaled(base, Complex::new(self.amplitude * calls as f64, 0.0));
            }
        }
        Ok(())
    }
}

impl SelfEnergy for NonConvergingSelfEnergy {
    fn name(&self) -> &'static str {
        "non-converging"
    }

    fn matsubara(
        &mut self,
        _ctx: &SolverContext,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(Stage::Matsubara, sigma)
    }

    fn start(
        &mut self,
        _ctx: &SolverContext,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(Stage::Start, sigma)
    }

    fn step(
        &mut self,
        _ctx: &SolverContext,
        _tstp: i64,
        _g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(Stage::Propagate, sigma)
    }

    fn reset(&mut self) {}
}

/// An approximation with an auxiliary quantity: `X` solves the VIE2
/// `[1 + F] * X = Q` with the kernel `F = coupling * G` and a given
/// source `Q`, and `Sigma = X`. The residual of every inner solve is
/// checked against the threshold; `nfixpoint` is the number of
/// preconditioned corrections of the Matsubara VIE2.
pub struct AuxiliarySelfEnergy {
    /// Kernel prefactor of `G`.
    pub coupling: f64,

    /// The source `Q` of the VIE2.
    pub source: GreenSet,

    /// Preconditioned corrections of the Matsubara VIE2.
    pub nfixpoint: i64,

    /// The solution `X`.
    x: GreenSet,

    /// Workspaces of the VIE2 time stepping, one per block.
    workspaces: Vec<Vie2Workspace>,
}

impl AuxiliarySelfEnergy {
    /// A new approximation for the solver order `order` on the grid
    /// of `contour`.
    pub fn new(
        contour: &Contour,
        layout: SpinLayout,
        nk: usize,
        order: i64,
        coupling: f64,
        source: GreenSet,
        nfixpoint: i64,
    ) -> Self {
        let x = GreenSet::zeros(contour, layout, nk);
        let workspaces = x
            .iter()
            .map(|xb| Vie2Workspace::new(order, xb.size1, xb.ntau))
            .collect();
        AuxiliarySelfEnergy {
            coupling,
            source,
            nfixpoint,
            x,
            workspaces,
        }
    }
}

impl SelfEnergy for AuxiliarySelfEnergy {
    fn name(&self) -> &'static str {
        "auxiliary"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let tol = ctx.residual_tol();
        let mut worst = 0.0f64;
        for ((xb, gb), qb) in self.x.iter_mut().zip(g.iter()).zip(self.source.iter()) {
            let f = scaled(gb, self.coupling);
            vie2_mat(
                xb,
                &f,
                &f,
                qb,
                ctx.contour.beta,
                ctx.integ,
                MatsubaraMethod::Fixpoint,
                self.nfixpoint,
                40,
                1e-12,
            );
            let r = vie2_residual(
                Rows::Matsubara,
                xb,
                &f,
                &f,
                qb,
                ctx.integ,
                ctx.contour.beta,
                ctx.hstep(),
            );
            worst = worst.max(r.mat);
        }
        if worst > tol {
            return Err(residual_error("X", "Matsubara", worst, tol));
        }
        for (sb, xb) in sigma.iter_mut().zip(self.x.iter()) {
            sb.memcpy_from_at(MATSUBARA, xb);
        }
        Ok(())
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let k = ctx.order();
        let tol = ctx.residual_tol();
        let mut worst = 0.0f64;
        for ((xb, gb), qb) in self.x.iter_mut().zip(g.iter()).zip(self.source.iter()) {
            let f = scaled(gb, self.coupling);
            vie2_start(xb, &f, &f, qb, k, ctx.contour.beta, ctx.hstep());
            let r = vie2_residual(
                Rows::Start,
                xb,
                &f,
                &f,
                qb,
                ctx.integ,
                ctx.contour.beta,
                ctx.hstep(),
            );
            worst = worst.max(r.ret).max(r.lmix);
        }
        if worst > tol {
            return Err(residual_error("X", "start-up", worst, tol));
        }
        for (sb, xb) in sigma.iter_mut().zip(self.x.iter()) {
            for n in 0..=k {
                sb.memcpy_from_at(n, xb);
            }
        }
        Ok(())
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        _h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let tol = ctx.residual_tol();
        let mut worst = 0.0f64;
        for (((xb, gb), qb), ws) in self
            .x
            .iter_mut()
            .zip(g.iter())
            .zip(self.source.iter())
            .zip(self.workspaces.iter_mut())
        {
            let f = scaled(gb, self.coupling);
            vie2_timestep_ws(
                tstp,
                xb,
                &f,
                &f,
                qb,
                ctx.integ,
                ctx.contour.beta,
                ctx.hstep(),
                ws,
            );
            let r = vie2_residual(
                Rows::Step(tstp),
                xb,
                &f,
                &f,
                qb,
                ctx.integ,
                ctx.contour.beta,
                ctx.hstep(),
            );
            worst = worst.max(r.ret).max(r.lmix).max(r.less);
        }
        if worst > tol {
            return Err(residual_error("X", &format!("step {tstp}"), worst, tol));
        }
        for (sb, xb) in sigma.iter_mut().zip(self.x.iter()) {
            sb.memcpy_from_at(tstp, xb);
        }
        Ok(())
    }

    fn reset(&mut self) {}
}
