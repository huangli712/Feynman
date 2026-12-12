//
// Project : QuYuan (曲院)
// File    : src/kernels/step_lines.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the lines of the step records of a bosonic block
//

//! The lines of one step of a bosonic block: what the pairwise kernel of
//! a step reads of its operand, the row `tstp` of the retarded and the
//! left-mixing components and the column `tstp` of the lesser one, or the
//! Matsubara component alone. A bosonic set that every k point reads in a
//! second phase of the same step, after the loop that wrote it (the
//! contraction sums over `q`), is kept in this form instead of one
//! contour per block (V23b of the v5 plan): the lines of the last step
//! are `2 (nt + 1) + (ntau + 1)` blocks, against the whole contour.
//!
//! *Remarks* : *Records*
//!
//! A block keeps one record for the Matsubara component, one for every
//! step of the start-up block `0..=k`, which one call of an approximation
//! writes before it contracts, and one for the propagation steps, which
//! take turns at it: `k + 3` records, those of the start-up block small.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

/// The lines of one step of a bosonic block.
#[derive(Clone, Debug)]
pub(crate) struct StepLines {
    /// The step; `i64::MIN` before the first one.
    tstp: i64,

    /// The elements of a block.
    size: usize,

    /// The columns of a block.
    cols: usize,

    /// The blocks: the row `tstp` of the retarded component, the column
    /// `tstp` of the lesser one and the row `tstp` of the left-mixing
    /// one, or the Matsubara component alone.
    data: Vec<Complex>,
}

impl StepLines {
    /// The lines of no step.
    pub(crate) fn new() -> StepLines {
        StepLines {
            tstp: i64::MIN,
            size: 0,
            cols: 0,
            data: Vec::new(),
        }
    }

    /// Takes the lines of the step `tstp` of the block `g`; the storage
    /// is allocated anew when the step or the block differs from those
    /// held.
    pub(crate) fn take(&mut self, tstp: i64, g: &ContourGreen) {
        let (size, cols) = (g.size1 * g.size2, g.size2);
        let ntau = g.ntau;
        let (n, mix, mat) = match tstp {
            MATSUBARA => (0, 0, ntau + 1),
            _ => (tstp as usize + 1, ntau + 1, 0),
        };
        let len = (2 * n + mix + mat) * size;
        if self.tstp != tstp || self.size != size || self.data.len() != len {
            self.tstp = tstp;
            self.size = size;
            self.data = vec![Complex::ZERO; len];
        }
        self.cols = cols;
        for m in 0..n {
            self.data[m * size..(m + 1) * size]
                .copy_from_slice(g.ret.block(g.ret.idx(tstp, m as i64)));
            self.data[(n + m) * size..(n + m + 1) * size]
                .copy_from_slice(g.less.block(g.less.idx(m as i64, tstp)));
        }
        for m in 0..mix {
            self.data[(2 * n + m) * size..(2 * n + m + 1) * size]
                .copy_from_slice(g.lmix.block(g.lmix.idx(tstp, m as i64)));
        }
        for m in 0..mat {
            self.data[(2 * n + mix + m) * size..(2 * n + mix + m + 1) * size]
                .copy_from_slice(g.mat.block(m));
        }
    }

    /// The Matsubara block `m`.
    pub(crate) fn mat(&self, m: usize) -> &[Complex] {
        self.block(self.n() * 2 + self.mix() + m)
    }

    /// The lesser block `(m, tstp)`.
    pub(crate) fn less(&self, m: i64, _tstp: i64) -> &[Complex] {
        self.block(self.n() + m as usize)
    }

    /// The retarded block `(tstp, m)`.
    pub(crate) fn ret(&self, tstp: i64, m: i64) -> &[Complex] {
        debug_assert_eq!(tstp, self.tstp);
        self.block(m as usize)
    }

    /// The left-mixing block `(tstp, m)`.
    pub(crate) fn lmix(&self, tstp: i64, m: i64) -> &[Complex] {
        debug_assert_eq!(tstp, self.tstp);
        self.block(2 * self.n() + m as usize)
    }

    /// The columns of a block.
    pub(crate) fn size2(&self) -> usize {
        self.cols
    }

    /// The blocks of one component of the real-time lines.
    fn n(&self) -> usize {
        if self.tstp == MATSUBARA {
            0
        } else {
            self.tstp as usize + 1
        }
    }

    /// The blocks of the left-mixing row.
    fn mix(&self) -> usize {
        if self.tstp == MATSUBARA {
            0
        } else {
            (self.data.len() / self.size.max(1)) - 2 * self.n()
        }
    }

    /// The block `i` of the storage.
    fn block(&self, i: usize) -> &[Complex] {
        &self.data[i * self.size..(i + 1) * self.size]
    }
}

/// The lines of the step records of one bosonic block.
#[derive(Clone, Debug)]
pub(crate) struct StepRecords {
    /// The order `k` of the solver: the start-up block is `0..=k`.
    order: i64,

    /// The record of `MATSUBARA`, those of the steps `0..=k`, then the
    /// record of the propagation steps.
    records: Vec<StepLines>,
}

impl StepRecords {
    /// The records of a solve of the order `order`, no step taken yet.
    pub(crate) fn new(order: i64) -> StepRecords {
        StepRecords {
            order,
            records: (0..order + 3).map(|_| StepLines::new()).collect(),
        }
    }

    /// The record of the step `tstp`.
    fn slot(&self, tstp: i64) -> usize {
        if tstp == MATSUBARA {
            0
        } else if tstp <= self.order {
            (tstp + 1) as usize
        } else {
            (self.order + 2) as usize
        }
    }

    /// Takes the lines of the step `tstp` of the block `g` into its
    /// record.
    pub(crate) fn take(&mut self, tstp: i64, g: &ContourGreen) {
        let slot = self.slot(tstp);
        self.records[slot].take(tstp, g);
    }

    /// The lines of the step `tstp`.
    pub(crate) fn lines(&self, tstp: i64) -> &StepLines {
        &self.records[self.slot(tstp)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, Sign};

    /// A block of distinctive numbers on a contour of `2 x 2` blocks.
    fn block(nt: i64, ntau: i64) -> ContourGreen {
        let contour = Contour::new(nt, ntau, 2, 2, 0.6, 4.0);
        let mut g = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let mut state = 7u64;
        let fill = |x: &mut Complex, re: f64, state: &mut u64| {
            *x = Complex::new(re, *state as f64);
            *state = state.wrapping_mul(31);
        };
        for x in g.ret.raw_mut().iter_mut() {
            fill(x, 1.0, &mut state);
        }
        for x in g.less.raw_mut().iter_mut() {
            fill(x, 2.0, &mut state);
        }
        for x in g.lmix.raw_mut().iter_mut() {
            fill(x, 3.0, &mut state);
        }
        for x in g.mat.raw_mut().iter_mut() {
            fill(x, 5.0, &mut state);
        }
        g
    }

    /// The lines of a step carry the blocks the kernel reads, and those
    /// alone: the row of the retarded component, the column of the lesser
    /// one and the row of the left-mixing one, the Matsubara component
    /// for `MATSUBARA`.
    fn check(lines: &StepLines, tstp: i64, g: &ContourGreen, ntau: i64) {
        let n = usize::from(tstp != MATSUBARA) * (tstp.max(0) as usize + 1);
        assert_eq!(lines.data.len(), (2 * n + ntau as usize + 1) * 4);
        assert_eq!(lines.size2(), 2);
        for m in 0..n as i64 {
            assert_eq!(lines.ret(tstp, m), g.ret.block(g.ret.idx(tstp, m)));
            assert_eq!(lines.less(m, tstp), g.less.block(g.less.idx(m, tstp)));
        }
        if tstp == MATSUBARA {
            assert_eq!(lines.data.len(), (ntau as usize + 1) * 4);
            for m in 0..=ntau as usize {
                assert_eq!(lines.mat(m), g.mat.block(m));
            }
        } else {
            for m in 0..=ntau {
                assert_eq!(lines.lmix(tstp, m), g.lmix.block(g.lmix.idx(tstp, m)));
            }
        }
    }

    /// The lines of a step are those of the block, step after step on the
    /// same record.
    #[test]
    fn the_lines_are_those_of_the_step() {
        let (nt, ntau) = (6i64, 5i64);
        let g = block(nt, ntau);
        let mut lines = StepLines::new();
        for tstp in [MATSUBARA, 0, 3, nt] {
            lines.take(tstp, &g);
            check(&lines, tstp, &g, ntau);
        }
    }

    /// The records keep the Matsubara component and every step of the
    /// start-up block apart, and lend one record to the propagation steps
    /// in turn.
    #[test]
    fn the_records_keep_the_start_up_block() {
        let (k, nt, ntau) = (3i64, 8i64, 5i64);
        let g = block(nt, ntau);
        let mut records = StepRecords::new(k);
        for tstp in [MATSUBARA, 0, 1, 2, 3] {
            records.take(tstp, &g);
        }
        for tstp in [MATSUBARA, 0, 1, 2, 3] {
            check(records.lines(tstp), tstp, &g, ntau);
        }
        records.take(4, &g);
        records.take(6, &g);
        check(records.lines(6), 6, &g, ntau);
        check(records.lines(3), 3, &g, ntau);
        check(records.lines(MATSUBARA), MATSUBARA, &g, ntau);
    }
}
