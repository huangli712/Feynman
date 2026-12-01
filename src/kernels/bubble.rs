//
// Project : QuYuan (曲院)
// File    : src/kernels/bubble.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the pairwise contraction kernels
//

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

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::greens::{GreenSet, KPointIdx};

/// One contraction of a bubble: the output element `(c1, c2)` takes the
/// lines `a1 a2` of `A` and `b1 b2` of `B` (swapped by `bubble1`).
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

/// `C[c1, c2] += weight * i A[a1, a2] B[b2, b1]` for every pair at the
/// step `tstp`, element by element as the library's `bubble1`.
///
/// `acc` is the hermitian-conjugate partner of `a` and `bcc` of `b` (the
/// object itself when it is its own partner); `c` is a distinct object.
pub fn bubble1_step(
    tstp: i64,
    c: &mut ContourGreen,
    a: &ContourGreen,
    acc: &ContourGreen,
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
                let am = at(a.mat.block(m as usize), a.size2, p.a1, p.a2);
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
        let acc_les = acc.less.block(acc.less.idx(m, tstp));
        let a_les = a.less.block(a.less.idx(m, tstp));
        let a_ret = a.ret.block(a.ret.idx(tstp, m));
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for p in pairs {
            let bles21_tt1 = -at(bcc_les, bcc.size2, p.b1, p.b2).conj();
            let bgtr21_tt1 = at(b_ret, b.size2, p.b2, p.b1) + bles21_tt1;
            let bles21_t1t = at(b_les, b.size2, p.b2, p.b1);
            let bgtr21_t1t = -at(bcc_ret, bcc.size2, p.b1, p.b2).conj() + bles21_t1t;
            let ales12_tt1 = -at(acc_les, acc.size2, p.a2, p.a1).conj();
            let agtr12_tt1 = at(a_ret, a.size2, p.a1, p.a2) + ales12_tt1;
            let cgtr_tt1 = i_c * agtr12_tt1 * bles21_t1t;
            let cles_tt1 = i_c * ales12_tt1 * bgtr21_t1t;
            c_ret[p.c1 * c.size2 + p.c2] += weight * (cgtr_tt1 - cles_tt1);
            c_les[p.c1 * c.size2 + p.c2] +=
                weight * i_c * at(a_les, a.size2, p.a1, p.a2) * bgtr21_tt1;
        }
    }
    for m in 0..=ntau {
        let bcc_lmix = bcc.lmix.block(bcc.lmix.idx(tstp, ntau - m));
        let a_lmix = a.lmix.block(a.lmix.idx(tstp, m));
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for p in pairs {
            let bvt21 = at(bcc_lmix, bcc.size2, p.b1, p.b2).scale(msigb).conj();
            let avt = at(a_lmix, a.size2, p.a1, p.a2);
            c_lmix[p.c1 * c.size2 + p.c2] += weight * i_c * avt * bvt21;
        }
    }
}

/// `C[c1, c2] += weight * i A[a1, a2] B[b1, b2]` for every pair at the
/// step `tstp`, element by element as the library's `bubble2`.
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
    let i_c = Complex::new(0.0, 1.0);
    if tstp == MATSUBARA {
        let ntau = c.ntau as i64;
        for p in pairs {
            for m in 0..=ntau {
                let am = at(a.mat.block(m as usize), a.size2, p.a1, p.a2);
                let bm = at(b.mat.block(m as usize), b.size2, p.b1, p.b2);
                let blk = c.mat.block_mut(m as usize);
                blk[p.c1 * c.size2 + p.c2] -= weight * am * bm;
            }
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        let acc_les = acc.less.block(acc.less.idx(m, tstp));
        let bcc_les = bcc.less.block(bcc.less.idx(m, tstp));
        let a_les = a.less.block(a.less.idx(m, tstp));
        let b_les = b.less.block(b.less.idx(m, tstp));
        let a_ret = a.ret.block(a.ret.idx(tstp, m));
        let b_ret = b.ret.block(b.ret.idx(tstp, m));
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for p in pairs {
            let accles21 = at(acc_les, acc.size2, p.a2, p.a1);
            let bccles21 = at(bcc_les, bcc.size2, p.b2, p.b1);
            let bgtr12_tt1 = at(b_ret, b.size2, p.b1, p.b2) - bccles21.conj();
            let agtr12_tt1 = at(a_ret, a.size2, p.a1, p.a2) - accles21.conj();
            let cgtr_tt1 = i_c * agtr12_tt1 * bgtr12_tt1;
            let cles_tt1 = i_c * accles21.conj() * bccles21.conj();
            c_ret[p.c1 * c.size2 + p.c2] += weight * (cgtr_tt1 - cles_tt1);
            c_les[p.c1 * c.size2 + p.c2] +=
                weight * i_c * at(a_les, a.size2, p.a1, p.a2) * at(b_les, b.size2, p.b1, p.b2);
        }
    }
    for m in 0..=ntau {
        let a_lmix = a.lmix.block(a.lmix.idx(tstp, m));
        let b_lmix = b.lmix.block(b.lmix.idx(tstp, m));
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for p in pairs {
            let avt = at(a_lmix, a.size2, p.a1, p.a2);
            let bvt = at(b_lmix, b.size2, p.b1, p.b2);
            c_lmix[p.c1 * c.size2 + p.c2] += weight * i_c * avt * bvt;
        }
    }
}

/// `C[tstp] = 0`: the elements a bubble writes at the step.
pub fn clear_step(tstp: i64, c: &mut ContourGreen) {
    if tstp == MATSUBARA {
        for blk in c.mat.raw_mut() {
            *blk = Complex::ZERO;
        }
        return;
    }
    let ntau = c.ntau as i64;
    for m in 0..=tstp {
        for z in c.ret.block_mut(c.ret.idx(tstp, m)) {
            *z = Complex::ZERO;
        }
        for z in c.less.block_mut(c.less.idx(m, tstp)) {
            *z = Complex::ZERO;
        }
    }
    for m in 0..=ntau {
        for z in c.lmix.block_mut(c.lmix.idx(tstp, m)) {
            *z = Complex::ZERO;
        }
    }
}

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
    ks: std::ops::Range<usize>,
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
    ks: std::ops::Range<usize>,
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
