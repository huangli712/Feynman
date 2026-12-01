//
// Project : QuYuan (曲院)
// File    : src/kernels/sum.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the momentum-sum accumulation kernel
//

//! The momentum-sum accumulation kernel: the weighted sum of the blocks
//! of a source set, accumulated at one time step into the blocks of a
//! destination set, element by element on the stored elements, in place.
//!
//! *Remarks* : *In Place*
//!
//! Every element of the destination is formed in one pass over the
//! sources and added where it lives: no contour function is cloned,
//! scaled and added afterwards (the clone-based form needs a copy of a
//! whole set per source and destination). The destination and the
//! source are distinct sets, so the borrows never cross;
//! `sum_step_chunk` restricts the destination to a range of points, the
//! entry of one thread.

use std::ops::Range;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::greens::{GreenSet, KPointIdx};

/// `dst[k] += sum_q weight(k, q) src[q]` at the step `tstp` for every
/// point `k` of the destination, in place.
pub fn sum_step(tstp: i64, dst: &mut GreenSet, src: &GreenSet, weight: &dyn Fn(usize, usize) -> f64) {
    sum_step_chunk(tstp, dst, src, weight, 0..dst.n_points());
}

/// `sum_step` on the destination points `ks`, a chunk for one thread.
pub fn sum_step_chunk(
    tstp: i64,
    dst: &mut GreenSet,
    src: &GreenSet,
    weight: &dyn Fn(usize, usize) -> f64,
    ks: Range<usize>,
) {
    for k in ks {
        let sources: Vec<(f64, &ContourGreen)> = (0..src.n_points())
            .map(|q| (weight(k, q), src.get(KPointIdx(q), 0)))
            .collect();
        accumulate(tstp, dst.get_mut(KPointIdx(k), 0), &sources);
    }
}

/// The elements of the step of one destination block, in place.
fn accumulate(tstp: i64, d: &mut ContourGreen, sources: &[(f64, &ContourGreen)]) {
    let len = d.size1 * d.size2;
    let mut acc = vec![Complex::ZERO; len];
    let mut block = |z: &mut [Complex], get: &dyn Fn(&ContourGreen) -> &[Complex]| {
        for a in acc.iter_mut() {
            *a = Complex::ZERO;
        }
        for (w, s) in sources {
            let x = get(s);
            for (a, x) in acc.iter_mut().zip(x) {
                *a += w * *x;
            }
        }
        for (z, a) in z.iter_mut().zip(&acc) {
            *z += *a;
        }
    };
    if tstp == MATSUBARA {
        for m in 0..=d.ntau {
            block(d.mat.block_mut(m), &|s| s.mat.block(m));
        }
        return;
    }
    let ntau = d.ntau as i64;
    for m in 0..=tstp {
        block(d.ret.block_mut(d.ret.idx(tstp, m)), &|s| s.ret.block(s.ret.idx(tstp, m)));
        block(d.less.block_mut(d.less.idx(m, tstp)), &|s| s.less.block(s.less.idx(m, tstp)));
    }
    for m in 0..=ntau {
        block(
            d.lmix.block_mut(d.lmix.idx(tstp, m)),
            &|s| s.lmix.block(s.lmix.idx(tstp, m)),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::time::Instant;

    use kadanoffbaym::types::{Contour, Sign};
    use kadanoffbaym::weights::Integrator;

    use crate::greens::SpinLayout;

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

    /// A set of `nk` blocks on a `2 n_orb x 2 n_orb` dense layout with
    /// pseudo-random entries, or zero when `zero` is set.
    fn random_set(contour: &Contour, n_orb: usize, nk: usize, state: &mut u64, zero: bool) -> GreenSet {
        let mut set = GreenSet::zeros(contour, SpinLayout::Dense { n_orb }, nk);
        if !zero {
            for gb in set.iter_mut() {
                for z in gb.mat.raw_mut() {
                    *z = random(state);
                }
                for z in gb.ret.raw_mut() {
                    *z = random(state);
                }
                for z in gb.lmix.raw_mut() {
                    *z = random(state);
                }
                for z in gb.less.raw_mut() {
                    *z = random(state);
                }
            }
        }
        set
    }

    /// Pseudo-random weights `w(k, q)`.
    fn weights(nk: usize, nq: usize, state: &mut u64) -> Vec<Vec<f64>> {
        (0..nk)
            .map(|_| (0..nq).map(|_| random(state).re).collect())
            .collect()
    }

    /// The clone-based reference of the step: one copy of the source set
    /// per source and destination, scaled and added block by block.
    fn sum_step_cloned(tstp: i64, dst: &mut GreenSet, src: &GreenSet, w: &[Vec<f64>]) {
        for k in 0..dst.n_points() {
            for q in 0..src.n_points() {
                let mut tmp = src.clone();
                tmp.smul_at(tstp, Complex::new(w[k][q], 0.0));
                let tb = tmp.get(KPointIdx(q), 0);
                let one = Complex::new(1.0, 0.0);
                let d = dst.get_mut(KPointIdx(k), 0);
                if tstp == MATSUBARA {
                    for m in 0..=d.ntau {
                        for (z, x) in d.mat.block_mut(m).iter_mut().zip(tb.mat.block(m)) {
                            *z += one * *x;
                        }
                    }
                    continue;
                }
                for m in 0..=tstp {
                    for (z, x) in d.ret.block_mut(d.ret.idx(tstp, m)).iter_mut().zip(tb.ret.block(tb.ret.idx(tstp, m))) {
                        *z += *x;
                    }
                    for (z, x) in d.less.block_mut(d.less.idx(m, tstp)).iter_mut().zip(tb.less.block(tb.less.idx(m, tstp))) {
                        *z += *x;
                    }
                }
                for m in 0..=d.ntau as i64 {
                    for (z, x) in d.lmix.block_mut(d.lmix.idx(tstp, m)).iter_mut().zip(tb.lmix.block(tb.lmix.idx(tstp, m))) {
                        *z += *x;
                    }
                }
            }
        }
    }

    /// The largest distance of all stored elements of two sets.
    fn distance(a: &GreenSet, b: &GreenSet) -> f64 {
        a.iter()
            .zip(b.iter())
            .map(|(x, y)| {
                let mut worst = 0.0f64;
                for (p, q) in x.mat.raw().iter().chain(x.ret.raw()).chain(x.lmix.raw()).chain(x.less.raw()).zip(
                    y.mat.raw().iter().chain(y.ret.raw()).chain(y.lmix.raw()).chain(y.less.raw()),
                ) {
                    worst = worst.max((*p - *q).abs());
                }
                worst
            })
            .fold(0.0, f64::max)
    }

    /// The kernel agrees with the clone-based reference on every stored
    /// element at `MATSUBARA` and at every step, for a zero destination
    /// and for a nonzero one.
    #[test]
    fn sum_step_matches_the_clone_based_reference() {
        let contour = Contour::new(3, 4, 3, 3, 0.3, 5.0);
        let mut state = 11u64;
        let src = random_set(&contour, 2, 4, &mut state, false);
        let w = weights(3, 4, &mut state);
        let weight = |k: usize, q: usize| w[k][q];
        for zero in [false, true] {
            let mut got = random_set(&contour, 2, 3, &mut state, zero);
            let mut want = got.clone();
            for &tstp in &[MATSUBARA, 0, 1, 2, 3] {
                sum_step(tstp, &mut got, &src, &weight);
                sum_step_cloned(tstp, &mut want, &src, &w);
                let diff = distance(&got, &want);
                assert!(diff <= 1e-14, "zero {zero} tstp {tstp}: {diff:.3e}");
            }
        }
        // the zero destination holds the weighted sum only
        let mut got = random_set(&contour, 2, 3, &mut state, true);
        sum_step(2, &mut got, &src, &weight);
        let k = got.get(KPointIdx(2), 0);
        let mut x = Complex::ZERO;
        for q in 0..4 {
            x += Complex::new(w[2][q], 0.0) * src.get(KPointIdx(q), 0).less.block(src.get(KPointIdx(q), 0).less.idx(1, 2))[5];
        }
        assert_eq!(k.less.block(k.less.idx(1, 2))[5], x);
    }

    /// Eight threads, each on a chunk of the destination points, give
    /// the single-thread result.
    #[test]
    fn eight_threads_match_the_single_thread() {
        let contour = Contour::new(2, 4, 2, 2, 0.2, 5.0);
        let mut state = 3u64;
        let src = random_set(&contour, 1, 5, &mut state, false);
        let w = weights(8, 5, &mut state);
        let weight = |k: usize, q: usize| w[k][q];
        let mut single = random_set(&contour, 1, 8, &mut state, false);
        let mut threaded = single.clone();
        for &tstp in &[MATSUBARA, 0, 1, 2] {
            sum_step(tstp, &mut single, &src, &weight);
            std::thread::scope(|scope| {
                for chunk in 0..8 {
                    let (dst, src, weight) = (&mut threaded, &src, &weight);
                    scope.spawn(move || sum_step_chunk(tstp, dst, src, weight, chunk..chunk + 1));
                }
            });
            assert!(distance(&single, &threaded) <= 1e-14, "tstp {tstp}");
        }
    }

    /// Timing (report only): the in-place kernel against the clone-based
    /// reference over all the steps of a `16 x 16` block with 8 points.
    #[test]
    #[ignore]
    fn bench_sum_step_against_clones() {
        let (nt, ntau) = (100, 64);
        let contour = Contour::new(nt, ntau, 8, 8, nt as f64 * 0.05, 20.0);
        let mut state = 5u64;
        let src = random_set(&contour, 8, 8, &mut state, false);
        let w = weights(8, 8, &mut state);
        let weight = |k: usize, q: usize| w[k][q];
        let base = random_set(&contour, 8, 8, &mut state, false);
        let integ = Integrator::new(4);
        let _ = integ;
        let mut inplace = base.clone();
        let start = Instant::now();
        sum_step(MATSUBARA, &mut inplace, &src, &weight);
        for tstp in 0..=nt {
            sum_step(tstp, &mut inplace, &src, &weight);
        }
        let t_inplace = start.elapsed();
        let mut cloned = base.clone();
        let start = Instant::now();
        sum_step_cloned(MATSUBARA, &mut cloned, &src, &w);
        for tstp in 0..=nt {
            sum_step_cloned(tstp, &mut cloned, &src, &w);
        }
        let t_cloned = start.elapsed();
        assert!(distance(&inplace, &cloned) <= 1e-12);
        eprintln!(
            "sum over the whole contour, 16 x 16 blocks, 8 -> 8 points: in place {t_inplace:?}, clone-based {t_cloned:?}, ratio {:.1}",
            t_cloned.as_secs_f64() / t_inplace.as_secs_f64()
        );
    }
}
