//
// Project : QuYuan (曲院)
// File    : tests/util/spectrum.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the exact spectral references of the acceptance cases
//

//! The exact spectral references of the acceptance cases of the spectral
//! observables (V17 (a) of the v5 plan; `docs/acceptance/v5-index.md`,
//! section 3): the samples of a retarded component on the pairs of the
//! Wigner window of a probe step, `(t_avg + s, t_avg - s)`,
//! `s = 0..=window`, read by the window transforms of the library. The
//! exact-diagonalization evolution after a quench is sampled by
//! `RealTimeEvolution::green_retarded`, one call of the evolution per `s`
//! and element (the state is not stationary after the quench: both
//! arguments move). The spectral function of the samples goes through
//! `observables::spectral_reader`, the transform and the projection of
//! the observables `ldos` and `tr_arpes`.

use kadanoffbaym::complex::Complex;

use feynman::ed::{HubbardModel, RealTimeEvolution};
use feynman::observables::{Spectrum, WindowShape, spectral_reader};

/// The samples of a retarded component on the pairs of the Wigner window
/// of the probe step `t_avg`: one square block (row major) per
/// `s = 0..=window`, the element `(p, q)` the one of the spin-orbitals
/// `components[p]` and `components[q]` of the model.
pub struct Sampled {
    /// The probe step.
    t_avg: i64,

    /// The size of the blocks.
    d: usize,

    /// The blocks, one per `s`.
    blocks: Vec<Vec<Complex>>,
}

impl Sampled {
    /// The block of the pair `(t_avg + s, t_avg - s)`: the reader of the
    /// window transforms, which ask for these pairs alone.
    pub fn read(&self, t: i64, tp: i64) -> &[Complex] {
        let s = t - self.t_avg;
        assert_eq!(
            tp,
            self.t_avg - s,
            "Sampled::read: the pairs (t_avg + s, t_avg - s) alone, got ({t}, {tp})"
        );
        &self.blocks[s as usize]
    }

    /// The block of the relative index `s`.
    pub fn block(&self, s: usize) -> &[Complex] {
        &self.blocks[s]
    }

    /// The largest absolute difference of two sets of samples of the same
    /// window, element by element.
    pub fn difference(&self, other: &Sampled) -> f64 {
        assert_eq!(self.t_avg, other.t_avg);
        assert_eq!(self.d, other.d);
        self.blocks
            .iter()
            .flatten()
            .zip(other.blocks.iter().flatten())
            .map(|(a, b)| (*a - *b).abs())
            .fold(0.0, f64::max)
    }

    /// The spectral function of the samples: the Hann window, the diagonal
    /// elements alone, the transform and the projection of the observables
    /// `ldos` and `tr_arpes`.
    pub fn spectrum(&self, window: usize, nfft: usize, hstep: f64) -> Spectrum {
        spectral_reader(
            WindowShape::Hann,
            self.d,
            true,
            |t, tp| self.read(t, tp),
            self.t_avg,
            window,
            nfft,
            hstep,
        )
    }
}

/// The samples of the component `kernel (a, b, t, tp)` (the element of
/// the spin-orbitals `a` and `b` at the times `t` and `tp`) on the pairs
/// of the window of the probe step `t_avg`, for the spin-orbitals
/// `components`.
pub fn sampled(
    t_avg: i64,
    components: &[usize],
    window: usize,
    hstep: f64,
    kernel: impl Fn(usize, usize, f64, f64) -> Complex,
) -> Sampled {
    let d = components.len();
    let blocks = (0..=window as i64)
        .map(|s| {
            let (t, tp) = ((t_avg + s) as f64 * hstep, (t_avg - s) as f64 * hstep);
            let mut block = vec![Complex::ZERO; d * d];
            for (p, &a) in components.iter().enumerate() {
                for (q, &b) in components.iter().enumerate() {
                    block[p * d + q] = kernel(a, b, t, tp);
                }
            }
            block
        })
        .collect();
    Sampled { t_avg, d, blocks }
}

/// The samples of the exact retarded Green's function of the evolution
/// `evolution` of `model` on the pairs of the window of the probe step
/// `t_avg`, for the spin-orbitals `components`.
pub fn ed_sampled(
    evolution: &RealTimeEvolution,
    model: &HubbardModel,
    components: &[usize],
    t_avg: i64,
    window: usize,
    hstep: f64,
) -> Sampled {
    sampled(t_avg, components, window, hstep, |a, b, t, tp| {
        evolution.green_retarded(model, a, b, t, tp)
    })
}
