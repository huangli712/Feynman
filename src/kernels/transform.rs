//
// Project : QuYuan (曲院)
// File    : src/kernels/transform.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the small transforms of the k points of a grid
//

//! The discrete Fourier transform of an array over the k points of a
//! grid whose every axis is a cyclic group, in both directions and
//! without the factor `1 / N`: the sums over the k points of the second
//! Born in momentum space are cyclic correlations on such a grid
//! (`docs/theory/kpoint-kanamori.md`, section 15), and a correlation of
//! two arrays costs three transforms instead of `N^2` products. An axis
//! holds `2^a 3^b` points; a line is transformed by a decimation in
//! time of radix `4`, then `3`, then `2`, the butterflies of the small
//! lengths written out, and the axes are transformed one after the
//! other. The transform of the library is the reference of the tests;
//! its entry is not used here, being heavier than a whole line of a few
//! points.
//!
//! *Remarks* : *Signs*
//!
//! The forward transform carries `exp(-2 pi i q kappa / n)` and the
//! backward one `exp(+2 pi i q kappa / n)`, as in the library; neither
//! is normalized. The work of a transform is two arrays of `N` complex
//! numbers, passed by the caller: a transform is shared by the threads.
//!
//! *Remarks* : *The axes*
//!
//! The flat index of a k point follows `greens::MomentumGrid`: the first
//! axis is the most significant one. A line along the last axis is a
//! contiguous slice; a line along another axis is gathered into the work
//! and scattered back.
//

use std::f64::consts::PI;

use kadanoffbaym::complex::Complex;

/// The transform of an array over the k points of a grid.
#[derive(Clone, Debug)]
pub struct GridTransform {
    /// The number of k points.
    len: usize,

    /// The axes of more than one point, the last axis first.
    axes: Vec<Axis>,
}

/// One axis of the grid.
#[derive(Clone, Debug)]
struct Axis {
    /// The length of the axis.
    len: usize,

    /// The stride of the axis in the flat index of a k point.
    stride: usize,

    /// The transform of a line along the axis.
    line: LineTransform,
}

/// The transform of a line of `n` points by a decimation in time.
#[derive(Clone, Debug)]
struct LineTransform {
    /// The number of points.
    n: usize,

    /// The radices of the stages, in their order.
    radices: Vec<usize>,

    /// The digit-reversed order of the input: the permuted line takes
    /// its element `i` from the input `order[i]`; empty when the order
    /// is the identity.
    order: Vec<usize>,

    /// The constants of the forward direction.
    forward: Twiddles,

    /// The constants of the backward direction.
    backward: Twiddles,
}

/// The constants of a direction of a line transform.
#[derive(Clone, Debug)]
struct Twiddles {
    /// The twiddles `exp(-2 pi i j / n)` of the forward direction and
    /// their conjugates for the backward one, `j < n`.
    table: Vec<Complex>,

    /// The rotation of the radix 3 butterflies, `exp(-2 pi i / 3)` in
    /// the forward direction.
    w3: Complex,

    /// Its square, the conjugate of the first.
    w3c: Complex,

    /// The rotation of the radix 4 butterflies, `exp(-2 pi i / 4)` in
    /// the forward direction.
    w4: Complex,
}

/// The butterfly of the radix 3: the outputs of three inputs.
#[inline]
fn radix3(
    t0: Complex,
    t1: Complex,
    t2: Complex,
    w3: Complex,
    w3c: Complex,
) -> (Complex, Complex, Complex) {
    (
        t0 + t1 + t2,
        t0 + t1 * w3 + t2 * w3c,
        t0 + t1 * w3c + t2 * w3,
    )
}

/// The butterfly of the radix 4: the outputs of four inputs.
#[inline]
fn radix4(
    t0: Complex,
    t1: Complex,
    t2: Complex,
    t3: Complex,
    w4: Complex,
) -> (Complex, Complex, Complex, Complex) {
    let (a, b) = (t0 + t2, t1 + t3);
    let (c, d) = (t0 - t2, (t1 - t3) * w4);
    (a + b, c + d, a - b, c - d)
}

impl Twiddles {
    /// The constants of the direction of the sign `sign`, `-1` forward
    /// and `1` backward, for a line of `n` points.
    fn new(n: usize, sign: f64) -> Twiddles {
        let table: Vec<Complex> = (0..n)
            .map(|j| {
                let phase = sign * 2.0 * PI * j as f64 / n as f64;
                Complex::new(phase.cos(), phase.sin())
            })
            .collect();
        let w3 = table[n / 3];
        Twiddles {
            w3c: w3.conj(),
            w3,
            w4: table[n / 4],
            table,
        }
    }
}

impl LineTransform {
    /// The transform of a line of `n` points: `None` when `n` is not a
    /// product of twos and threes.
    fn new(n: usize) -> Option<LineTransform> {
        if n == 0 {
            return None;
        }
        let mut rest = n;
        let mut radices = Vec::new();
        while rest.is_multiple_of(4) {
            radices.push(4);
            rest /= 4;
        }
        while rest.is_multiple_of(3) {
            radices.push(3);
            rest /= 3;
        }
        while rest.is_multiple_of(2) {
            radices.push(2);
            rest /= 2;
        }
        if rest != 1 {
            return None;
        }
        // the digit-reversed order: the index of an input has the digits
        // `d_j` along the radices, the first radix the most significant,
        // and stands at the index whose digits are reversed
        let mut order = vec![0usize; n];
        for i in 0..n {
            let (mut place, mut low, mut digits) = (n, 1, i);
            let mut position = 0;
            for &r in &radices {
                place /= r;
                position += (digits / place) * low;
                digits %= place;
                low *= r;
            }
            order[position] = i;
        }
        if order.iter().enumerate().all(|(i, &o)| i == o) {
            order.clear();
        }
        Some(LineTransform {
            n,
            radices,
            order,
            forward: Twiddles::new(n, -1.0),
            backward: Twiddles::new(n, 1.0),
        })
    }

    /// Transforms the line `x` of `n` points in place, a butterfly
    /// alone for two, three and four points; `buf` holds the
    /// digit-reversed order of the longer lines.
    #[inline]
    fn apply(&self, x: &mut [Complex], buf: &mut [Complex], backward: bool) {
        let tw = if backward {
            &self.backward
        } else {
            &self.forward
        };
        match self.n {
            2 => {
                let t0 = x[0];
                let t1 = x[1];
                x[0] = t0 + t1;
                x[1] = t0 - t1;
            }
            3 => {
                let (y0, y1, y2) = radix3(x[0], x[1], x[2], tw.w3, tw.w3c);
                (x[0], x[1], x[2]) = (y0, y1, y2);
            }
            4 => {
                let (y0, y1, y2, y3) = radix4(x[0], x[1], x[2], x[3], tw.w4);
                (x[0], x[1], x[2], x[3]) = (y0, y1, y2, y3);
            }
            _ => self.stages(x, buf, tw),
        }
    }

    /// The stages of the decimation in time of a line of more than four
    /// points: the digit-reversed order, then the butterflies of every
    /// stage with their twiddles.
    fn stages(&self, x: &mut [Complex], buf: &mut [Complex], tw: &Twiddles) {
        let n = self.n;
        if !self.order.is_empty() {
            for (b, &o) in buf[..n].iter_mut().zip(&self.order) {
                *b = x[o];
            }
            x[..n].copy_from_slice(&buf[..n]);
        }
        let mut l = 1usize;
        for &r in &self.radices {
            let m = l * r;
            let skip = n / m;
            let mut base = 0usize;
            while base < n {
                for p in 0..l {
                    let i0 = base + p;
                    match r {
                        2 => {
                            let t0 = x[i0];
                            let t1 = if p == 0 {
                                x[i0 + l]
                            } else {
                                x[i0 + l] * tw.table[p * skip]
                            };
                            x[i0] = t0 + t1;
                            x[i0 + l] = t0 - t1;
                        }
                        3 => {
                            let t0 = x[i0];
                            let (t1, t2) = if p == 0 {
                                (x[i0 + l], x[i0 + 2 * l])
                            } else {
                                (
                                    x[i0 + l] * tw.table[p * skip],
                                    x[i0 + 2 * l] * tw.table[2 * p * skip],
                                )
                            };
                            (x[i0], x[i0 + l], x[i0 + 2 * l]) = radix3(t0, t1, t2, tw.w3, tw.w3c);
                        }
                        _ => {
                            let t0 = x[i0];
                            let (t1, t2, t3) = if p == 0 {
                                (x[i0 + l], x[i0 + 2 * l], x[i0 + 3 * l])
                            } else {
                                (
                                    x[i0 + l] * tw.table[p * skip],
                                    x[i0 + 2 * l] * tw.table[2 * p * skip],
                                    x[i0 + 3 * l] * tw.table[3 * p * skip],
                                )
                            };
                            (x[i0], x[i0 + l], x[i0 + 2 * l], x[i0 + 3 * l]) =
                                radix4(t0, t1, t2, t3, tw.w4);
                        }
                    }
                }
                base += m;
            }
            l = m;
        }
    }
}

/// The butterfly of the radix 2 over the columns: two arrays of the
/// same length, the points of one column facing each other.
#[inline]
fn columns2(x0: &mut [Complex], x1: &mut [Complex]) {
    for (u, v) in x0.iter_mut().zip(x1.iter_mut()) {
        let (p, q) = (*u, *v);
        *u = p + q;
        *v = p - q;
    }
}

/// The butterfly of the radix 3 over the columns.
#[inline]
fn columns3(x0: &mut [Complex], x1: &mut [Complex], x2: &mut [Complex], w3: Complex, w3c: Complex) {
    for ((u, v), w) in x0.iter_mut().zip(x1.iter_mut()).zip(x2.iter_mut()) {
        let (p, q, r) = (*u, *v, *w);
        (*u, *v, *w) = radix3(p, q, r, w3, w3c);
    }
}

/// The butterfly of the radix 4 over the columns.
#[inline]
fn columns4(
    x0: &mut [Complex],
    x1: &mut [Complex],
    x2: &mut [Complex],
    x3: &mut [Complex],
    w4: Complex,
) {
    for (((u, v), w), z) in x0
        .iter_mut()
        .zip(x1.iter_mut())
        .zip(x2.iter_mut())
        .zip(x3.iter_mut())
    {
        let (p, q, r, s) = (*u, *v, *w, *z);
        (*u, *v, *w, *z) = radix4(p, q, r, s, w4);
    }
}

impl GridTransform {
    /// The transform of the grid of `dims` points per axis
    /// (`greens::MomentumGrid`): `None` when there is no axis, when the
    /// grid holds one point, or when an axis does not hold `2^a 3^b`
    /// points.
    pub fn new(dims: &[usize]) -> Option<GridTransform> {
        let mut axes = Vec::new();
        let mut len = 1usize;
        for &n in dims.iter().rev() {
            if n > 1 {
                axes.push(Axis {
                    len: n,
                    stride: len,
                    line: LineTransform::new(n)?,
                });
            }
            len *= n;
        }
        (!dims.is_empty() && len > 1).then_some(GridTransform { len, axes })
    }

    /// The number of k points.
    pub fn len(&self) -> usize {
        self.len
    }

    /// A grid holds at least two points.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// The number of complex numbers of the work of a transform.
    pub fn work_len(&self) -> usize {
        2 * self.len
    }

    /// Transforms `x`, an array over the k points, in place over every
    /// axis; `work` holds `work_len()` numbers.
    #[inline]
    pub fn transform(&self, x: &mut [Complex], work: &mut [Complex], backward: bool) {
        assert_eq!(
            x.len(),
            self.len,
            "GridTransform: not an array over the k points"
        );
        self.transform_rows(x, work, backward);
    }

    /// Transforms every row of `rows`, whole arrays over the k points
    /// one after the other, in place over every axis: a pass over an
    /// axis is shared by all the rows, a line never straddling two rows;
    /// `work` holds `work_len()` numbers.
    pub fn transform_rows(&self, rows: &mut [Complex], work: &mut [Complex], backward: bool) {
        assert!(
            rows.len().is_multiple_of(self.len),
            "GridTransform: not whole arrays over the k points"
        );
        assert!(
            work.len() >= self.work_len(),
            "GridTransform: the work is too short"
        );
        let (gathered, buf) = work.split_at_mut(self.len);
        for axis in &self.axes {
            let (m, s) = (axis.len, axis.stride);
            if s == 1 {
                for line in rows.chunks_exact_mut(m) {
                    axis.line.apply(line, buf, backward);
                }
            } else {
                for row in rows.chunks_exact_mut(self.len) {
                    let block = m * s;
                    let mut base = 0usize;
                    while base < self.len {
                        for offset in 0..s {
                            let start = base + offset;
                            for (j, g) in gathered[..m].iter_mut().enumerate() {
                                *g = row[start + j * s];
                            }
                            axis.line.apply(&mut gathered[..m], buf, backward);
                            for (j, v) in gathered[..m].iter().enumerate() {
                                row[start + j * s] = *v;
                            }
                        }
                        base += block;
                    }
                }
            }
        }
    }

    /// Transforms every column of `cols`: `rows` arrays over the k points
    /// one inside the other, the k point `q` of the column `i` at
    /// `cols[q * stride + i]`, in place over every axis. A line of at
    /// most four points is transformed element by element over the
    /// columns, which are transformed together; a longer line column by
    /// column through `work`, which holds `work_len()` numbers. `rows` is
    /// at most `stride`.
    pub fn transform_columns(
        &self,
        cols: &mut [Complex],
        stride: usize,
        rows: usize,
        work: &mut [Complex],
        backward: bool,
    ) {
        assert!(
            rows <= stride,
            "GridTransform: more columns than the stride"
        );
        assert!(
            cols.len() >= self.len * stride,
            "GridTransform: the columns are too short"
        );
        assert!(
            work.len() >= self.work_len(),
            "GridTransform: the work is too short"
        );
        let (gathered, buf) = work.split_at_mut(self.len);
        for axis in &self.axes {
            let (m, s) = (axis.len, axis.stride);
            let tw = if backward {
                &axis.line.backward
            } else {
                &axis.line.forward
            };
            // the columns of the k points of a line stand `span` apart
            let span = s * stride;
            let mut base = 0usize;
            while base < self.len {
                for offset in 0..s {
                    let at = (base + offset) * stride;
                    match m {
                        2 => {
                            let (x, y) = cols.split_at_mut(at + span);
                            columns2(&mut x[at..at + rows], &mut y[..rows]);
                        }
                        3 => {
                            let (x, rest) = cols.split_at_mut(at + span);
                            let (y, rest) = rest.split_at_mut(span);
                            columns3(
                                &mut x[at..at + rows],
                                &mut y[..rows],
                                &mut rest[..rows],
                                tw.w3,
                                tw.w3c,
                            );
                        }
                        4 => {
                            let (x, rest) = cols.split_at_mut(at + span);
                            let (y, rest) = rest.split_at_mut(span);
                            let (z, rest) = rest.split_at_mut(span);
                            columns4(
                                &mut x[at..at + rows],
                                &mut y[..rows],
                                &mut z[..rows],
                                &mut rest[..rows],
                                tw.w4,
                            );
                        }
                        _ => {
                            for r in 0..rows {
                                for (j, g) in gathered[..m].iter_mut().enumerate() {
                                    *g = cols[at + j * span + r];
                                }
                                axis.line.apply(&mut gathered[..m], buf, backward);
                                for (j, v) in gathered[..m].iter().enumerate() {
                                    cols[at + j * span + r] = *v;
                                }
                            }
                        }
                    }
                }
                base += m * s;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::f64::consts::PI;

    use kadanoffbaym::fourier::FftDirection;

    use kadanoffbaym::fourier::fft;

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

    /// The largest absolute difference of two arrays against the largest
    /// absolute value of the second.
    fn relative(a: &[Complex], b: &[Complex]) -> f64 {
        let scale = b.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1.0);
        a.iter()
            .zip(b)
            .map(|(x, y)| (*x - *y).abs())
            .fold(0.0f64, f64::max)
            / scale
    }

    /// `true` when `n` is a product of twos and threes.
    fn smooth(n: usize) -> bool {
        let mut rest = n;
        while rest.is_multiple_of(2) {
            rest /= 2;
        }
        while rest.is_multiple_of(3) {
            rest /= 3;
        }
        rest == 1
    }

    /// Every line of `2` to `96` points is the transform of the library
    /// in both directions when its length is `2^a 3^b`, and no other
    /// length is accepted. The threshold is `1e-13` of the largest
    /// value of the line.
    #[test]
    fn the_lines_are_those_of_the_library() {
        let mut state = 0x243f6a8885a308d3u64;
        let mut worst = 0.0f64;
        for n in 1..=96 {
            let transform = GridTransform::new(&[n]);
            assert_eq!(
                transform.is_some(),
                n >= 2 && smooth(n),
                "n = {n}: the length is {}",
                if smooth(n) { "accepted" } else { "refused" }
            );
            let Some(transform) = transform else {
                continue;
            };
            let mut work = vec![Complex::ZERO; transform.work_len()];
            for backward in [false, true] {
                let x: Vec<Complex> = (0..n).map(|_| random(&mut state)).collect();
                let want = fft(
                    &x,
                    if backward {
                        FftDirection::Backward
                    } else {
                        FftDirection::Forward
                    },
                );
                let mut got = x.clone();
                transform.transform(&mut got, &mut work, backward);
                let diff = relative(&got, &want);
                worst = worst.max(diff);
                assert!(diff < 1e-13, "n = {n}, backward = {backward}: {diff:.3e}");
            }
        }
        eprintln!("lines against the library: largest relative difference {worst:.3e}");
    }

    /// The transform over the axes of a grid is the direct transform of
    /// the array in both directions: one, two and three axes, an axis of
    /// one point, and the lengths `6` and `12` of two radices.
    #[test]
    fn the_grid_transform_is_the_direct_transform() {
        let mut state = 0x13198a2e03707344u64;
        for dims in [
            vec![2usize, 2],
            vec![2, 4],
            vec![3, 3],
            vec![4, 4],
            vec![2, 2, 2],
            vec![1, 6],
            vec![3, 4, 1],
            vec![6],
            vec![12],
        ] {
            let transform = GridTransform::new(&dims).expect("a grid of cyclic axes");
            let n = dims.iter().product::<usize>();
            assert_eq!(transform.len(), n);
            let mut work = vec![Complex::ZERO; transform.work_len()];
            // the digits of a flat index along the axes
            let multi = |mut flat: usize| -> Vec<usize> {
                let mut out = vec![0usize; dims.len()];
                for (m, &d) in out.iter_mut().zip(&dims).rev() {
                    *m = flat % d;
                    flat /= d;
                }
                out
            };
            for backward in [false, true] {
                let x: Vec<Complex> = (0..n).map(|_| random(&mut state)).collect();
                let mut got = x.clone();
                transform.transform(&mut got, &mut work, backward);
                for (kappa, g) in got.iter().enumerate() {
                    let mk = multi(kappa);
                    let want = x
                        .iter()
                        .enumerate()
                        .map(|(q, v)| {
                            let phase = 2.0
                                * PI
                                * mk.iter()
                                    .zip(multi(q))
                                    .zip(dims.iter())
                                    .map(|((&a, b), &d)| (a * b) as f64 / d as f64)
                                    .sum::<f64>();
                            let (c, s) = (phase.cos(), phase.sin());
                            *v * Complex::new(c, if backward { s } else { -s })
                        })
                        .fold(Complex::ZERO, |want, term| want + term);
                    let diff = (*g - want).abs();
                    assert!(
                        diff < 1e-13 * n as f64,
                        "dims = {dims:?}, backward = {backward}, kappa = {kappa}: {diff:.3e}"
                    );
                }
            }
        }
    }

    /// A grid without an axis, of one point, or with an axis of a length
    /// that is not `2^a 3^b` is refused.
    #[test]
    fn the_other_grids_are_refused() {
        assert!(GridTransform::new(&[]).is_none());
        assert!(GridTransform::new(&[1]).is_none());
        assert!(GridTransform::new(&[1, 1]).is_none());
        assert!(GridTransform::new(&[0, 2]).is_none());
        for n in [5usize, 7, 10, 11, 14, 15, 20, 35, 49, 50, 98] {
            assert!(GridTransform::new(&[n]).is_none(), "n = {n}");
            assert!(GridTransform::new(&[2, n]).is_none(), "n = {n}");
        }
        for dims in [vec![2usize, 3], vec![8, 9], vec![16], vec![2, 2, 3, 3]] {
            assert!(GridTransform::new(&dims).is_some(), "dims = {dims:?}");
        }
    }
}
