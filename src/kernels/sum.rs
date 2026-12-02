//
// Project : QuYuan (曲院)
// File    : src/kernels/sum.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the momentum-sum accumulation kernel
//

//!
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
//! source are distinct sets, so the borrows never cross; `sum_step_chunk`
//! restricts the destination to a range of points and `sum_point_step`
//! takes one destination block, the entries of a thread that holds
//! disjoint destination blocks; `sum_step_parallel` runs the points on
//! scoped threads.
//!

use std::ops::Range;

use std::thread::scope;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::greens::{GreenSet, KPointIdx};

/// `dst[k] += sum_q weight(k, q) src[q]` at the step `tstp` for every
/// point `k` of the destination, in place.
pub fn sum_step(
    tstp: i64,
    dst: &mut GreenSet,
    src: &GreenSet,
    weight: &dyn Fn(usize, usize) -> f64,
) {
    sum_step_chunk(tstp, dst, src, weight, 0..dst.n_points());
}

/// `sum_step` on the destination points `ks`.
pub fn sum_step_chunk(
    tstp: i64,
    dst: &mut GreenSet,
    src: &GreenSet,
    weight: &dyn Fn(usize, usize) -> f64,
    ks: Range<usize>,
) {
    for k in ks {
        let row: Vec<f64> = (0..src.n_points()).map(|q| weight(k, q)).collect();
        sum_point_step(tstp, dst.get_mut(KPointIdx(k), 0), src, &row);
    }
}

/// `sum_step` over `threads` scoped threads, each on a contiguous
/// chunk of the destination points.
pub fn sum_step_parallel(
    tstp: i64,
    dst: &mut GreenSet,
    src: &GreenSet,
    weight: &dyn Fn(usize, usize) -> f64,
    threads: usize,
) {
    let nk = dst.n_points();
    let rows: Vec<Vec<f64>> = (0..nk)
        .map(|k| (0..src.n_points()).map(|q| weight(k, q)).collect())
        .collect();
    let chunk = nk.div_ceil(threads.max(1));
    scope(|s| {
        let mut points = dst.iter_mut().enumerate();
        for _ in 0..threads {
            let group: Vec<(usize, &mut ContourGreen)> = (&mut points).take(chunk).collect();
            if group.is_empty() {
                break;
            }
            let rows = &rows;
            s.spawn(move || {
                for (k, d) in group {
                    sum_point_step(tstp, d, src, &rows[k]);
                }
            });
        }
    });
}

/// One destination block: `d[tstp] += sum_q w[q] src[q][tstp]`.
pub fn sum_point_step(tstp: i64, d: &mut ContourGreen, src: &GreenSet, w: &[f64]) {
    let sources: Vec<(f64, &ContourGreen)> = (0..src.n_points())
        .map(|q| (w[q], src.get(KPointIdx(q), 0)))
        .collect();
    let len = d.size1 * d.size2;
    let mut acc = vec![Complex::ZERO; len];
    let mut block = |z: &mut [Complex], get: &dyn Fn(&ContourGreen) -> &[Complex]| {
        for a in acc.iter_mut() {
            *a = Complex::ZERO;
        }
        for (w, s) in &sources {
            let x = get(s);
            for (a, x) in acc.iter_mut().zip(x) {
                *a += *w * *x;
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
        block(d.ret.block_mut(d.ret.idx(tstp, m)), &|s| {
            s.ret.block(s.ret.idx(tstp, m))
        });
        block(d.less.block_mut(d.less.idx(m, tstp)), &|s| {
            s.less.block(s.less.idx(m, tstp))
        });
    }
    for m in 0..=ntau {
        block(d.lmix.block_mut(d.lmix.idx(tstp, m)), &|s| {
            s.lmix.block(s.lmix.idx(tstp, m))
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::time::Instant;

    use kadanoffbaym::types::Contour;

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
    fn random_set(
        contour: &Contour,
        n_orb: usize,
        nk: usize,
        state: &mut u64,
        zero: bool,
    ) -> GreenSet {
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

    /// The elements of the step of one block: the component name, the
    /// block index and the position.
    fn elements(tstp: i64, g: &ContourGreen) -> Vec<(&'static str, usize, usize)> {
        let n = g.size1 * g.size2;
        let mut out = Vec::new();
        if tstp == MATSUBARA {
            for m in 0..=g.ntau {
                for e in 0..n {
                    out.push(("mat", m, e));
                }
            }
            return out;
        }
        for m in 0..=tstp {
            for e in 0..n {
                out.push(("ret", g.ret.idx(tstp, m), e));
                out.push(("less", g.less.idx(m, tstp), e));
            }
        }
        for m in 0..=g.ntau as i64 {
            for e in 0..n {
                out.push(("lmix", g.lmix.idx(tstp, m), e));
            }
        }
        out
    }

    fn raw(g: &ContourGreen, comp: &'static str, k: usize, e: usize) -> Complex {
        match comp {
            "mat" => g.mat.block(k)[e],
            "ret" => g.ret.block(k)[e],
            "less" => g.less.block(k)[e],
            _ => g.lmix.block(k)[e],
        }
    }

    fn raw_mut<'a>(
        g: &'a mut ContourGreen,
        comp: &'static str,
        k: usize,
        e: usize,
    ) -> &'a mut Complex {
        match comp {
            "mat" => &mut g.mat.block_mut(k)[e],
            "ret" => &mut g.ret.block_mut(k)[e],
            "less" => &mut g.less.block_mut(k)[e],
            _ => &mut g.lmix.block_mut(k)[e],
        }
    }

    /// Scales the elements of the step of one block by `w`.
    fn scale_block_step(tstp: i64, g: &mut ContourGreen, w: f64) {
        for (comp, k, e) in elements(tstp, g) {
            *raw_mut(g, comp, k, e) *= Complex::new(w, 0.0);
        }
    }

    /// The clone-based reference of the step: one copy of a source block
    /// per source and destination (the smallest clone-based form), the
    /// step of the copy scaled and added element by element.
    fn sum_step_cloned(tstp: i64, dst: &mut GreenSet, src: &GreenSet, w: &[Vec<f64>]) {
        for (k, wk) in w.iter().enumerate() {
            for (q, &wq) in wk.iter().enumerate() {
                let mut tmp = src.get(KPointIdx(q), 0).clone();
                scale_block_step(tstp, &mut tmp, wq);
                let tb = &tmp;
                let d = dst.get_mut(KPointIdx(k), 0);
                for (comp, bk, e) in elements(tstp, d) {
                    *raw_mut(d, comp, bk, e) += raw(tb, comp, bk, e);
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
                for (p, q) in x
                    .mat
                    .raw()
                    .iter()
                    .chain(x.ret.raw())
                    .chain(x.lmix.raw())
                    .chain(x.less.raw())
                    .zip(
                        y.mat
                            .raw()
                            .iter()
                            .chain(y.ret.raw())
                            .chain(y.lmix.raw())
                            .chain(y.less.raw()),
                    )
                {
                    worst = worst.max((*p - *q).abs());
                }
                worst
            })
            .fold(0.0, f64::max)
    }

    /// The kernel agrees with the clone-based reference on every stored
    /// element at `MATSUBARA` and at every step, for a zero destination
    /// and for a nonzero one, and the elements outside the step are
    /// untouched.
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
            let before = got.clone();
            for &tstp in &[MATSUBARA, 0, 1, 2, 3] {
                sum_step(tstp, &mut got, &src, &weight);
                sum_step_cloned(tstp, &mut want, &src, &w);
                let diff = distance(&got, &want);
                eprintln!(
                    "sum step against the clone-based reference, zero {zero}, tstp {tstp}: {diff:.3e}"
                );
                assert!(diff <= 1e-14, "zero {zero} tstp {tstp}: {diff:.3e}");
            }
            // MATSUBARA is untouched by the real-time steps
            let d = got.get(KPointIdx(1), 0);
            let b = before.get(KPointIdx(1), 0);
            for m in 0..=contour.ntau as usize {
                for e in 0..16 {
                    assert_eq!(
                        raw(d, "mat", m, e),
                        raw(b, "mat", m, e) * Complex::new(1.0, 0.0)
                            + sum_q(&w, &src, 1, "mat", m, e)
                    );
                }
            }
        }
    }

    /// `sum_q w[k][q] src[q]` of one element.
    fn sum_q(
        w: &[Vec<f64>],
        src: &GreenSet,
        k: usize,
        comp: &'static str,
        bk: usize,
        e: usize,
    ) -> Complex {
        (0..src.n_points())
            .map(|q| Complex::new(w[k][q], 0.0) * raw(src.get(KPointIdx(q), 0), comp, bk, e))
            .sum()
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
        let mut chunked = single.clone();
        for &tstp in &[MATSUBARA, 0, 1, 2] {
            sum_step(tstp, &mut single, &src, &weight);
            sum_step_parallel(tstp, &mut threaded, &src, &weight, 8);
            for c in 0..8 {
                sum_step_chunk(tstp, &mut chunked, &src, &weight, c..c + 1);
            }
            eprintln!(
                "eight threads against one, sum step at tstp {tstp}: {} / {}",
                distance(&single, &threaded),
                distance(&single, &chunked)
            );
            assert!(
                distance(&single, &threaded) <= 1e-14,
                "parallel, tstp {tstp}"
            );
            assert!(distance(&single, &chunked) <= 1e-14, "chunked, tstp {tstp}");
        }
        // more threads than points
        sum_step_parallel(2, &mut threaded, &src, &weight, 1);
        sum_step(2, &mut single, &src, &weight);
        assert!(distance(&single, &threaded) <= 1e-14);
    }

    /// Timing (report only): the in-place kernel against the clone-based
    /// reference over all the steps of `16 x 16` blocks with 8 points; the
    /// clone-based form copies one whole contour function per source and
    /// destination, which keeps the grid small enough to run in seconds.
    #[test]
    #[ignore]
    fn bench_sum_step_against_clones() {
        let (nt, ntau) = (40, 32);
        let contour = Contour::new(nt, ntau, 8, 8, nt as f64 * 0.05, 20.0);
        let mut state = 5u64;
        let src = random_set(&contour, 8, 8, &mut state, false);
        let w = weights(8, 8, &mut state);
        let weight = |k: usize, q: usize| w[k][q];
        let base = random_set(&contour, 8, 8, &mut state, false);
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
        assert!(distance(&inplace, &cloned) <= 1e-11);
        let mut parallel = base.clone();
        let start = Instant::now();
        for tstp in -1..=nt {
            sum_step_parallel(tstp, &mut parallel, &src, &weight, 8);
        }
        let t_parallel = start.elapsed();
        assert!(distance(&inplace, &parallel) <= 1e-11);
        eprintln!(
            "sum over the whole contour, 16 x 16 blocks, 8 -> 8 points: in place {t_inplace:?}, 8 threads {t_parallel:?}, clone-based {t_cloned:?}, clone/in place {:.1}",
            t_cloned.as_secs_f64() / t_inplace.as_secs_f64()
        );
    }
}
