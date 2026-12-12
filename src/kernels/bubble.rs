//
// Project : QuYuan (曲院)
// File    : src/kernels/bubble.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the pairwise contraction kernels
//

//!
//! The pairwise contraction kernels of the bubble diagrams, accumulated
//! over a list of index pairs at one time step:
//!
//! ```math
//! C_{c_1 c_2}(t, t') \mathrel{+}= i\, w\, A_{a_1 a_2}(t, t') B_{b_2 b_1}(t', t)
//! \quad \text{(bubble1, the density channel)},
//! ```
//!
//! ```math
//! C_{c_1 c_2}(t, t') \mathrel{+}= i\, w\, A_{a_1 a_2}(t, t') B_{b_1 b_2}(t, t')
//! \quad \text{(bubble2, parallel lines)}.
//! ```
//!
//! *Remarks* : *Elements*
//!
//! At `MATSUBARA` the Matsubara component is written; at a real-time
//! step the retarded row `(tstp, m)`, `m = 0..=tstp`, the lesser column
//! `(m, tstp)` and the left-mixing row `(tstp, tau)`. The elements are
//! read exactly as the library's `bubble1` and `bubble2` read them: the
//! hermitian-conjugate partners `acc` of `a` and `bcc` of `b` supply the
//! transposed stored elements, so the kernels agree with the element-wise
//! calls of the library on any two-time functions, not only on
//! self-consistent ones. The difference is the accumulation: every pair
//! adds to its element instead of overwriting it, and the step is
//! cleared by `clear_step` beforehand.
//!

use std::ops::Range;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::greens::{GreenSet, KPointIdx};
use crate::kernels::step_lines::StepLines;

/// One contraction of a bubble: the output element `(c1, c2)` takes the
/// lines `a1 a2` of `A` and the lines `b1 b2` of `B`, which `bubble1`
/// reads swapped as `B[b2, b1]`; `bubble2` reads `B` at the output
/// element `(c1, c2)` itself.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Pair {
    /// Row of the output element.
    pub c1: usize,

    /// Column of the output element.
    pub c2: usize,

    /// Row of the element of `A`.
    pub a1: usize,

    /// Column of the element of `A`.
    pub a2: usize,

    /// First index of the element of `B`.
    pub b1: usize,

    /// Second index of the element of `B`.
    pub b2: usize,
}

/// The element `(x, y)` of a block with `d2` columns.
fn at(blk: &[Complex], d2: usize, x: usize, y: usize) -> Complex {
    blk[x * d2 + y]
}

/// What `bubble2` reads of its operand `B` at a step: the blocks of the
/// Matsubara component, of the lesser column `tstp` and of the retarded
/// and left-mixing rows `tstp`; a block of a contour, or the lines of the
/// step of one (`step_lines.rs`). The implementations of the accessors
/// are marked `#[inline]`: the kernels call them once per block, and a
/// call that stays a call costs more than the element it serves
/// (measured in V23b of the v5 plan: seven percent of the instructions
/// of the second Born).
pub trait Operand {
    /// The Matsubara block `m`.
    fn mat(&self, m: usize) -> &[Complex];

    /// The lesser block `(m, tstp)`.
    fn less(&self, m: i64, tstp: i64) -> &[Complex];

    /// The retarded block `(tstp, m)`.
    fn ret(&self, tstp: i64, m: i64) -> &[Complex];

    /// The left-mixing block `(tstp, m)`.
    fn lmix(&self, tstp: i64, m: i64) -> &[Complex];

    /// The number of columns of a block.
    fn size2(&self) -> usize;
}

impl Operand for ContourGreen {
    #[inline]
    fn mat(&self, m: usize) -> &[Complex] {
        self.mat.block(m)
    }

    #[inline]
    fn less(&self, m: i64, tstp: i64) -> &[Complex] {
        self.less.block(self.less.idx(m, tstp))
    }

    #[inline]
    fn ret(&self, tstp: i64, m: i64) -> &[Complex] {
        self.ret.block(self.ret.idx(tstp, m))
    }

    #[inline]
    fn lmix(&self, tstp: i64, m: i64) -> &[Complex] {
        self.lmix.block(self.lmix.idx(tstp, m))
    }

    #[inline]
    fn size2(&self) -> usize {
        self.size2
    }
}

impl Operand for StepLines {
    #[inline]
    fn mat(&self, m: usize) -> &[Complex] {
        StepLines::mat(self, m)
    }

    #[inline]
    fn less(&self, m: i64, tstp: i64) -> &[Complex] {
        StepLines::less(self, m, tstp)
    }

    #[inline]
    fn ret(&self, tstp: i64, m: i64) -> &[Complex] {
        StepLines::ret(self, tstp, m)
    }

    #[inline]
    fn lmix(&self, tstp: i64, m: i64) -> &[Complex] {
        StepLines::lmix(self, tstp, m)
    }

    #[inline]
    fn size2(&self) -> usize {
        StepLines::size2(self)
    }
}

/// `C[c1, c2] += weight * i A[a1, a2] B[b2, b1]` for every pair at the
/// step `tstp`, element by element as the library's `bubble1`.
///
/// `acc` is the hermitian-conjugate partner of `a` and `bcc` of `b` (the
/// object itself when it is its own partner); `c` is a distinct object.
/// `a` and `acc` are two operands of one type, a block of a contour or
/// the lines of the step.
#[allow(clippy::too_many_arguments)]
pub fn bubble1_step<A: Operand>(
    tstp: i64,
    c: &mut ContourGreen,
    a: &A,
    acc: &A,
    b: &ContourGreen,
    bcc: &ContourGreen,
    pairs: &[Pair],
    weight: Complex,
) {
    let i_c = Complex::new(0.0, 1.0);
    if tstp == MATSUBARA {
        let ntau = c.ntau as i64;
        let sig = -(b.sign.as_i64() as f64);
        for p in pairs {
            for m in 0..=ntau {
                let am = at(a.mat(m as usize), a.size2(), p.a1, p.a2);
                let bm = at(b.mat.block((ntau - m) as usize), b.size2, p.b2, p.b1);
                let blk = c.mat.block_mut(m as usize);
                blk[p.c1 * c.size2 + p.c2] += weight.scale(sig) * am * bm;
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    let msigb = -(b.sign.as_i64() as f64);
    for m in 0..=tstp {
        let bcc_les = bcc.less.block(bcc.less.idx(m, tstp));
        let bcc_ret = bcc.ret.block(bcc.ret.idx(tstp, m));
        let b_les = b.less.block(b.less.idx(m, tstp));
        let b_ret = b.ret.block(b.ret.idx(tstp, m));
        let acc_les = acc.less(m, tstp);
        let a_les = a.less(m, tstp);
        let a_ret = a.ret(tstp, m);
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for p in pairs {
            let bles21_tt1 = -at(bcc_les, bcc.size2, p.b1, p.b2).conj();
            let bgtr21_tt1 = at(b_ret, b.size2, p.b2, p.b1) + bles21_tt1;
            let bles21_t1t = at(b_les, b.size2, p.b2, p.b1);
            let bgtr21_t1t = -at(bcc_ret, bcc.size2, p.b1, p.b2).conj() + bles21_t1t;
            let ales12_tt1 = -at(acc_les, acc.size2(), p.a2, p.a1).conj();
            let agtr12_tt1 = at(a_ret, a.size2(), p.a1, p.a2) + ales12_tt1;
            let cgtr_tt1 = i_c * agtr12_tt1 * bles21_t1t;
            let cles_tt1 = i_c * ales12_tt1 * bgtr21_t1t;
            c_ret[p.c1 * c.size2 + p.c2] += weight * (cgtr_tt1 - cles_tt1);
            c_les[p.c1 * c.size2 + p.c2] +=
                weight * i_c * at(a_les, a.size2(), p.a1, p.a2) * bgtr21_tt1;
        }
    }
    for m in 0..=ntau {
        let bcc_lmix = bcc.lmix.block(bcc.lmix.idx(tstp, ntau - m));
        let a_lmix = a.lmix(tstp, m);
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for p in pairs {
            let bvt21 = at(bcc_lmix, bcc.size2, p.b1, p.b2).scale(msigb).conj();
            let avt = at(a_lmix, a.size2(), p.a1, p.a2);
            c_lmix[p.c1 * c.size2 + p.c2] += weight * i_c * avt * bvt21;
        }
    }
}

/// `C[c1, c2] += weight * i A[a1, a2] B[c1, c2]` for every pair at the
/// step `tstp`, element by element as the library's `bubble2`.
#[allow(clippy::too_many_arguments)]
pub fn bubble2_step(
    tstp: i64,
    c: &mut ContourGreen,
    a: &ContourGreen,
    acc: &ContourGreen,
    b: &ContourGreen,
    bcc: &ContourGreen,
    pairs: &[Pair],
    weight: Complex,
) {
    bubble2_with(tstp, c, a, acc, b, bcc, pairs, weight, |p| (p.c1, p.c2));
}

/// `C[c1, c2] += weight * i A[a1, a2] B[b1, b2]` for every pair at the
/// step `tstp`: `bubble2` with the lines `b1 b2` of `B` read as they
/// are, for a bubble of two different lines (the particle-particle bubble
/// of two spins); `a` and `acc`, and `b` and `bcc`, are operands of one
/// type each, blocks of a contour or the lines of the step.
#[allow(clippy::too_many_arguments)]
pub fn bubble2_lines_step<A: Operand, B: Operand>(
    tstp: i64,
    c: &mut ContourGreen,
    a: &A,
    acc: &A,
    b: &B,
    bcc: &B,
    pairs: &[Pair],
    weight: Complex,
) {
    bubble2_with(tstp, c, a, acc, b, bcc, pairs, weight, |p| (p.b1, p.b2));
}
/// The pairwise contraction `bubble2_lines_of`: the lines of the step of
/// `B` in place of a block of a contour, as `bubble2_lines_step`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bubble2_lines_of(
    tstp: i64,
    c: &mut ContourGreen,
    a: &ContourGreen,
    acc: &ContourGreen,
    b: &StepLines,
    pairs: &[Pair],
    weight: Complex,
) {
    bubble2_with(tstp, c, a, acc, b, b, pairs, weight, |p| (p.b1, p.b2));
}

/// The pairwise contraction `bubble1_step` of every block of the sets,
/// The pairwise contraction `bubble1_step` of every block of the sets,
/// each block with the sources of the same index.
pub fn bubble1_pairs(
    tstp: i64,
    c: &mut GreenSet,
    a: &GreenSet,
    b: &GreenSet,
    pairs: &[Pair],
    weight: Complex,
) {
    for k in 0..c.n_points() {
        bubble1_pairs_chunk(tstp, c, a, b, pairs, weight, k..k + 1);
    }
}

/// The pairwise contraction `bubble2_step` of every block of the sets.
pub fn bubble2_pairs(
    tstp: i64,
    c: &mut GreenSet,
    a: &GreenSet,
    b: &GreenSet,
    pairs: &[Pair],
    weight: Complex,
) {
    for k in 0..c.n_points() {
        bubble2_pairs_chunk(tstp, c, a, b, pairs, weight, k..k + 1);
    }
}

/// `bubble1_step` on the blocks `ks` of the sets, a chunk for one
/// thread: every object is its own partner.
pub fn bubble1_pairs_chunk(
    tstp: i64,
    c: &mut GreenSet,
    a: &GreenSet,
    b: &GreenSet,
    pairs: &[Pair],
    weight: Complex,
    ks: Range<usize>,
) {
    for k in ks {
        let (cb, ab, bb) = (
            c.get_mut(KPointIdx(k), 0),
            a.get(KPointIdx(k), 0),
            b.get(KPointIdx(k), 0),
        );
        bubble1_step(tstp, cb, ab, ab, bb, bb, pairs, weight);
    }
}

/// `bubble2_step` on the blocks `ks` of the sets, a chunk for one
/// thread: every object is its own partner.
pub fn bubble2_pairs_chunk(
    tstp: i64,
    c: &mut GreenSet,
    a: &GreenSet,
    b: &GreenSet,
    pairs: &[Pair],
    weight: Complex,
    ks: Range<usize>,
) {
    for k in ks {
        let (cb, ab, bb) = (
            c.get_mut(KPointIdx(k), 0),
            a.get(KPointIdx(k), 0),
            b.get(KPointIdx(k), 0),
        );
        bubble2_step(tstp, cb, ab, ab, bb, bb, pairs, weight);
    }
}

/// The contraction of `bubble2`: the element of `B` is `lines(p)`, the
/// output element `(c1, c2)`; `a` and `acc` are two operands of one type,
/// `b` and `bcc` two of another: a block of a contour, or the lines of
/// the step.
#[allow(clippy::too_many_arguments)]
fn bubble2_with<A: Operand, B: Operand>(
    tstp: i64,
    c: &mut ContourGreen,
    a: &A,
    acc: &A,
    b: &B,
    bcc: &B,
    pairs: &[Pair],
    weight: Complex,
    lines: impl Fn(&Pair) -> (usize, usize),
) {
    let i_c = Complex::new(0.0, 1.0);
    if tstp == MATSUBARA {
        let ntau = c.ntau as i64;
        for p in pairs {
            let (b1, b2) = lines(p);
            for m in 0..=ntau {
                let am = at(a.mat(m as usize), a.size2(), p.a1, p.a2);
                let bm = at(b.mat(m as usize), b.size2(), b1, b2);
                let blk = c.mat.block_mut(m as usize);
                blk[p.c1 * c.size2 + p.c2] -= weight * am * bm;
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        let acc_les = acc.less(m, tstp);
        let bcc_les = bcc.less(m, tstp);
        let a_les = a.less(m, tstp);
        let b_les = b.less(m, tstp);
        let a_ret = a.ret(tstp, m);
        let b_ret = b.ret(tstp, m);
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for p in pairs {
            let (b1, b2) = lines(p);
            let accles21 = at(acc_les, acc.size2(), p.a2, p.a1);
            let bccles21 = at(bcc_les, bcc.size2(), b2, b1);
            let bgtr12_tt1 = at(b_ret, b.size2(), b1, b2) - bccles21.conj();
            let agtr12_tt1 = at(a_ret, a.size2(), p.a1, p.a2) - accles21.conj();
            let cgtr_tt1 = i_c * agtr12_tt1 * bgtr12_tt1;
            let cles_tt1 = i_c * accles21.conj() * bccles21.conj();
            c_ret[p.c1 * c.size2 + p.c2] += weight * (cgtr_tt1 - cles_tt1);
            c_les[p.c1 * c.size2 + p.c2] +=
                weight * i_c * at(a_les, a.size2(), p.a1, p.a2) * at(b_les, b.size2(), b1, b2);
        }
    }
    for m in 0..=ntau {
        let a_lmix = a.lmix(tstp, m);
        let b_lmix = b.lmix(tstp, m);
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for p in pairs {
            let (b1, b2) = lines(p);
            let avt = at(a_lmix, a.size2(), p.a1, p.a2);
            let bvt = at(b_lmix, b.size2(), b1, b2);
            c_lmix[p.c1 * c.size2 + p.c2] += weight * i_c * avt * bvt;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::collections::BTreeSet;
    use std::thread::scope;

    use kadanoffbaym::types::{Contour, Sign};

    use kadanoffbaym::convolution::{bubble1, bubble2};

    use crate::greens::SpinLayout;

    use crate::kernels::clear_step;

    /// A pseudo-random integer below `n` and complex number of modulus
    /// below one.
    fn random_usize(state: &mut u64, n: usize) -> usize {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((*state >> 33) as usize) % n
    }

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

    /// Fills every stored element with pseudo-random numbers.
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

    /// One pair per element `(c1, c2)` of a `d x d` block, with
    /// pseudo-random lines of `A` and `B` (the off-diagonal elements
    /// included).
    fn all_pairs(d: usize, state: &mut u64) -> Vec<Pair> {
        let mut out = Vec::new();
        for c1 in 0..d {
            for c2 in 0..d {
                out.push(Pair {
                    c1,
                    c2,
                    a1: random_usize(state, d),
                    a2: random_usize(state, d),
                    b1: random_usize(state, d),
                    b2: random_usize(state, d),
                });
            }
        }
        out
    }

    /// The element-wise calls of the library, one overwrite per pair:
    /// the reference of the accumulated kernel.
    fn reference(
        contour: &Contour,
        kind: u8,
        tstp: i64,
        a: &ContourGreen,
        b: &ContourGreen,
        pairs: &[Pair],
    ) -> ContourGreen {
        let sign = if kind == 1 { Sign::Bose } else { a.sign };
        let mut c = ContourGreen::new(contour, sign, Complex::ZERO);
        for p in pairs {
            if kind == 1 {
                bubble1(tstp, &mut c, p.c1, p.c2, a, a, p.a1, p.a2, b, b, p.b1, p.b2);
            } else {
                bubble2(tstp, &mut c, p.c1, p.c2, a, a, p.a1, p.a2, b, b, p.c1, p.c2);
            }
        }
        c
    }

    /// `weight * x` on every stored element.
    fn scaled(x: &ContourGreen, weight: Complex) -> ContourGreen {
        let mut out = x.clone();
        for z in out
            .mat
            .raw_mut()
            .iter_mut()
            .chain(out.ret.raw_mut())
            .chain(out.lmix.raw_mut())
            .chain(out.less.raw_mut())
        {
            *z = weight * *z;
        }
        out
    }

    /// The largest distance of all stored elements.
    fn distance(a: &ContourGreen, b: &ContourGreen) -> f64 {
        let mut worst = 0.0f64;
        for (x, y) in a
            .mat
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
        {
            worst = worst.max((*x - *y).abs());
        }
        worst
    }

    /// The raw positions of the elements of the step in each component:
    /// `(mat, ret, less, lmix)`; the Matsubara component at `MATSUBARA`
    /// only, otherwise the retarded row, the lesser column and the lmix
    /// row.
    fn step_positions(tstp: i64, g: &ContourGreen) -> [BTreeSet<usize>; 4] {
        let n = g.size1 * g.size2;
        let mut out: [BTreeSet<usize>; 4] = Default::default();
        if tstp == MATSUBARA {
            for k in 0..g.mat.nblocks() {
                for e in 0..n {
                    out[0].insert(k * n + e);
                }
            }
            return out;
        }
        let ntau = g.ntau as i64;
        for m in 0..=tstp {
            for e in 0..n {
                out[1].insert(g.ret.idx(tstp, m) * n + e);
                out[2].insert(g.less.idx(m, tstp) * n + e);
            }
        }
        for m in 0..=ntau {
            for e in 0..n {
                out[3].insert(g.lmix.idx(tstp, m) * n + e);
            }
        }
        out
    }

    /// The stored components of a function.
    fn components(g: &ContourGreen) -> [&[Complex]; 4] {
        [g.mat.raw(), g.ret.raw(), g.less.raw(), g.lmix.raw()]
    }

    /// Case B1/B2: the pairwise kernels agree with the element-wise calls
    /// of the library's `bubble1` and `bubble2` on random `3 x 3` and
    /// `4 x 4` complex two-time functions, at `MATSUBARA`, at the
    /// start-up steps and at the propagation steps, on every element
    /// including the off-diagonal ones; a weight scales the result; a
    /// cleared destination equals the reference and keeps its other
    /// steps; `clear_step` zeroes the elements of the step only.
    #[test]
    fn pairwise_kernels_match_the_library() {
        let mut worst = 0.0f64;
        for d in [3usize, 4] {
            let contour = Contour::new(4, 6, d as i64, d as i64, 0.4, 5.0);
            let mut state = 7u64;
            let mut a = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            let mut b = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
            let mut w = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
            randomize(&mut a, &mut state);
            randomize(&mut b, &mut state);
            randomize(&mut w, &mut state);
            let pairs = all_pairs(d, &mut state);
            for &tstp in &[MATSUBARA, 0, 1, 2, 3, 4] {
                // bubble1 of two fermionic functions, bosonic output
                let mut got = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
                bubble1_step(
                    tstp,
                    &mut got,
                    &a,
                    &a,
                    &b,
                    &b,
                    &pairs,
                    Complex::new(1.0, 0.0),
                );
                let want = reference(&contour, 1, tstp, &a, &b, &pairs);
                let diff = distance(&got, &want);
                worst = worst.max(diff);
                assert!(diff <= 1e-14, "bubble1 d {d} tstp {tstp}: {diff:.3e}");
                // bubble2 of a fermionic and a bosonic function, fermionic output
                let mut got = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                bubble2_step(
                    tstp,
                    &mut got,
                    &a,
                    &a,
                    &w,
                    &w,
                    &pairs,
                    Complex::new(1.0, 0.0),
                );
                let want = reference(&contour, 2, tstp, &a, &w, &pairs);
                let diff = distance(&got, &want);
                worst = worst.max(diff);
                assert!(diff <= 1e-14, "bubble2 d {d} tstp {tstp}: {diff:.3e}");
                // bubble2 with the lines `b1 b2` of `B` read as they are
                let mut got = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                bubble2_lines_step(
                    tstp,
                    &mut got,
                    &a,
                    &a,
                    &w,
                    &w,
                    &pairs,
                    Complex::new(1.0, 0.0),
                );
                let mut want = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                for p in &pairs {
                    bubble2(
                        tstp, &mut want, p.c1, p.c2, &a, &a, p.a1, p.a2, &w, &w, p.b1, p.b2,
                    );
                }
                let diff = distance(&got, &want);
                worst = worst.max(diff);
                assert!(diff <= 1e-14, "bubble2 lines d {d} tstp {tstp}: {diff:.3e}");
                // a weight scales the kernel
                let weight = Complex::new(-0.7, 1.3);
                let mut got = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
                bubble1_step(tstp, &mut got, &a, &a, &b, &b, &pairs, weight);
                let want = reference(&contour, 1, tstp, &a, &b, &pairs);
                let diff = distance(&got, &scaled(&want, weight));
                assert!(
                    diff <= 1e-14,
                    "weighted bubble1 d {d} tstp {tstp}: {diff:.3e}"
                );
                // the pairs accumulate into the same element
                let doubled: Vec<Pair> = pairs.iter().chain(pairs.iter()).copied().collect();
                let mut got = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
                bubble1_step(
                    tstp,
                    &mut got,
                    &a,
                    &a,
                    &b,
                    &b,
                    &doubled,
                    Complex::new(1.0, 0.0),
                );
                let diff = distance(&got, &scaled(&want, Complex::new(2.0, 0.0)));
                assert!(diff <= 1e-14, "accumulation d {d} tstp {tstp}: {diff:.3e}");
                // a cleared destination: the reference at the step, untouched elsewhere
                let mut got = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
                randomize(&mut got, &mut state);
                let before = got.clone();
                clear_step(tstp, &mut got);
                let positions = step_positions(tstp, &got);
                for (comp, (x, y)) in components(&got).iter().zip(components(&before)).enumerate() {
                    for (p, (x, y)) in x.iter().zip(y.iter()).enumerate() {
                        if positions[comp].contains(&p) {
                            assert_eq!(*x, Complex::ZERO, "clear {comp} d {d} tstp {tstp} pos {p}");
                        } else {
                            assert_eq!(x, y, "clear keeps {comp} d {d} tstp {tstp} pos {p}");
                        }
                    }
                }
                bubble1_step(
                    tstp,
                    &mut got,
                    &a,
                    &a,
                    &b,
                    &b,
                    &pairs,
                    Complex::new(1.0, 0.0),
                );
                for (comp, (x, y)) in components(&got).iter().zip(components(&want)).enumerate() {
                    for (p, (x, y)) in x.iter().zip(y.iter()).enumerate() {
                        if positions[comp].contains(&p) {
                            assert!(
                                (*x - *y).abs() <= 1e-14,
                                "cleared destination {comp} d {d} tstp {tstp} pos {p}"
                            );
                        }
                    }
                }
            }
        }
        eprintln!(
            "pairwise kernels against the library, random 3 x 3 and 4 x 4 functions: {worst:.3e}"
        );
    }

    /// Case T: eight threads, each on one point of the destination set,
    /// give the single-thread result for both kernels.
    #[test]
    fn eight_threads_match_the_single_thread() {
        let (d, nk) = (4usize, 8usize);
        let contour = Contour::new(3, 5, d as i64, d as i64, 0.3, 5.0);
        let layout = SpinLayout::Dense { n_orb: d / 2 };
        let mut state = 13u64;
        let mut a = GreenSet::zeros(&contour, layout, nk);
        let mut b = GreenSet::zeros(&contour, layout, nk);
        for gb in a.iter_mut().chain(b.iter_mut()) {
            randomize(gb, &mut state);
        }
        let pairs = all_pairs(d, &mut state);
        for &tstp in &[MATSUBARA, 0, 1, 2, 3] {
            let mut single = GreenSet::zeros(&contour, layout, nk);
            let mut threaded = GreenSet::zeros(&contour, layout, nk);
            bubble1_pairs(tstp, &mut single, &a, &b, &pairs, Complex::new(1.0, 0.0));
            scope(|s| {
                let points: Vec<(usize, &mut ContourGreen)> =
                    threaded.iter_mut().enumerate().collect();
                for (k, cb) in points {
                    let (ab, bb, pairs) = (a.get(KPointIdx(k), 0), b.get(KPointIdx(k), 0), &pairs);
                    s.spawn(move || {
                        bubble1_step(tstp, cb, ab, ab, bb, bb, pairs, Complex::new(1.0, 0.0))
                    });
                }
            });
            let diff = single
                .iter()
                .zip(threaded.iter())
                .map(|(x, y)| distance(x, y))
                .fold(0.0, f64::max);
            assert!(diff <= 1e-14, "bubble1 threads, tstp {tstp}: {diff:.3e}");
            let mut single = GreenSet::zeros(&contour, layout, nk);
            let mut threaded = GreenSet::zeros(&contour, layout, nk);
            bubble2_pairs(tstp, &mut single, &a, &b, &pairs, Complex::new(1.0, 0.0));
            scope(|s| {
                let points: Vec<(usize, &mut ContourGreen)> =
                    threaded.iter_mut().enumerate().collect();
                for (k, cb) in points {
                    let (ab, bb, pairs) = (a.get(KPointIdx(k), 0), b.get(KPointIdx(k), 0), &pairs);
                    s.spawn(move || {
                        bubble2_step(tstp, cb, ab, ab, bb, bb, pairs, Complex::new(1.0, 0.0))
                    });
                }
            });
            let diff = single
                .iter()
                .zip(threaded.iter())
                .map(|(x, y)| distance(x, y))
                .fold(0.0, f64::max);
            assert!(diff <= 1e-14, "bubble2 threads, tstp {tstp}: {diff:.3e}");
            eprintln!("eight threads against one, bubble1 and bubble2 at tstp {tstp}: {diff:.3e}");
        }
    }
}
