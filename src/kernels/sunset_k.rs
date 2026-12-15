//
// Project : QuYuan (曲院)
// File    : src/kernels/sunset_k.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second Born of momentum space through closed objects
//

//! The second Born of momentum space through the closed objects of its
//! pairs of tuples (`docs/theory/kpoint-kanamori.md`, section 14, design
//! B): `sunset_k_step` contracts every pair of tuples on three k points
//! `q_1`, `q_2` and `q_3 = q_1 + q_2 - k`, a double sum over the momenta
//! for every k point. Of the three lines of a pair two close into an
//! object of one transfer momentum once the third, the remaining line, is
//! given: at a difference `d = q_r - k` when the remaining line is the
//! first or the second, at a sum `s = q_3 + k` when it is the third. The
//! object keeps the orbital labels the two closed lines carry, at most
//! three for the tuples of the Kanamori vertex (a pair that needs four
//! panics). The objects are built for one time element and read by every
//! k point,
//!
//! ```math
//! O_t(1, 2) = \sum_q w_q\, A_q(1, 2)\, B_{q + t}(2, 1)
//! \quad\text{or}\quad
//! O_s(1, 2) = \sum_q w_q\, A_{s - q}(1, 2)\, B_q(1, 2),
//!
//! \Sigma^{(2)}_k = w\, v_1 v_2\, O_t\, L_{q_r},
//! ```
//!
//! one weight of a k point in the object and one with the remaining line,
//! so the double sum becomes `n_k` single sums per k point and the cost
//! of a step falls from the cube to the square of the number of k points.
//! The value of a pair is that of `sunset_k_step` up to the order of the
//! operations.
//!
//! *Remarks* : *Components*
//!
//! A line has one of two roles: the first, the lines `(1, 2)` of
//! `sunset_k_step`, and the third, the line `(2, 1)` whose components are
//! the adjoint forms. The object of a difference is the product of a line
//! of the first role and one of the third, the object of a sum the product
//! of two lines of the first role; the remaining line takes its component
//! by its own role. The three real-time structures of a block, the mixing
//! row and the Matsubara component are those of `sunset_k_step`; their
//! values at every element of every block are taken once per time element
//! before the objects are summed (`Lines`).
//!
//! *Remarks* : *Scratch*
//!
//! The objects of one time element live in a scratch of
//! `4 n_k sum n^labels` complex numbers over the kinds, the three
//! real-time structures then the mixing row or the Matsubara component,
//! per transfer momentum, kind and element; nothing is kept between two
//! time elements.
//

use std::array::from_fn;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::ContourGreen;

use crate::model::Tuple;

use crate::greens::SPIN;
use crate::kernels::sunset_pairs;

/// The k points of a grid by their sums and their differences.
#[derive(Clone, Debug)]
pub struct MomentumGrid {
    /// The number of k points.
    pub nk: usize,

    /// `sums[a * nk + b]`: the k point `a + b`.
    sums: Vec<usize>,

    /// `differences[a * nk + b]`: the k point `a - b`.
    differences: Vec<usize>,
}

impl MomentumGrid {
    /// The grid of `nk` k points, the tables filled through `sum` and
    /// `difference`.
    pub fn new(
        nk: usize,
        sum: impl Fn(usize, usize) -> usize,
        difference: impl Fn(usize, usize) -> usize,
    ) -> MomentumGrid {
        let mut sums = Vec::with_capacity(nk * nk);
        let mut differences = Vec::with_capacity(nk * nk);
        for a in 0..nk {
            for b in 0..nk {
                sums.push(sum(a, b));
                differences.push(difference(a, b));
            }
        }
        MomentumGrid {
            nk,
            sums,
            differences,
        }
    }

    /// The k point `a + b`.
    fn sum(&self, a: usize, b: usize) -> usize {
        self.sums[a * self.nk + b]
    }

    /// The k point `a - b`.
    fn difference(&self, a: usize, b: usize) -> usize {
        self.differences[a * self.nk + b]
    }
}

/// A kind of closed objects: the spins of the two lines that close, the
/// type by their momenta and the equality pattern of their four orbital
/// slots `(A row, A column, B row, B column)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Kind {
    /// `true` at a sum momentum, `false` at a difference.
    sum: bool,

    /// The spin of the line `A`, of the first role.
    sa: usize,

    /// The spin of the line `B`, of the third role at a difference and of
    /// the first role at a sum.
    sb: usize,

    /// The label of every slot, `0..labels` by first appearance.
    slots: [usize; 4],

    /// The number of distinct labels.
    labels: usize,
}

/// One pair of tuples: its remaining line and the object the pair reads.
#[derive(Clone, Copy, Debug)]
struct Term {
    /// The tuple at the first time argument.
    k1: usize,

    /// The tuple at the second time argument.
    k2: usize,

    /// The element `(t1.a mod n, t2.c mod n)` of the destination block.
    out: usize,

    /// The element of the object among the objects of a transfer
    /// momentum.
    object: usize,

    /// The spin of the block of the remaining line.
    spin: usize,

    /// The element `(row, column)` of the remaining line.
    rc: usize,

    /// The element `(column, row)` of the remaining line.
    cr: usize,

    /// `true` when the remaining line is the third one.
    backward: bool,
}

/// The second Born of momentum space through the closed objects of the
/// pairs of its tuples: the kinds of objects and, per spin and remaining
/// line, the terms that read them. The pairs are those of `sunset_pairs`.
#[derive(Clone, Debug)]
pub struct SunsetClosed {
    /// The number of site-orbitals `n` of a block.
    n: usize,

    /// The kinds of closed objects.
    kinds: Vec<Kind>,

    /// The length of the objects of a transfer momentum, `n^labels` per
    /// kind.
    width: usize,

    /// The terms of the spin, per remaining line `0..3`.
    terms: [[Vec<Term>; 3]; SPIN],
}

/// The labels of the slots by first appearance: the label of every slot
/// and their number.
fn labels(slots: [usize; 4]) -> ([usize; 4], usize) {
    let mut seen = [0usize; 4];
    let mut count = 0;
    let mut out = [0usize; 4];
    for (s, &x) in slots.iter().enumerate() {
        let position = seen[..count].iter().position(|&y| y == x).unwrap_or(count);
        if position == count {
            seen[count] = x;
            count += 1;
        }
        out[s] = position;
    }
    (out, count)
}

/// The length of the array of the objects of a kind: one element per
/// label tuple of its pattern.
fn length(kind: &Kind, n: usize) -> usize {
    match kind.labels {
        1 => n,
        2 => n * n,
        _ => n * n * n,
    }
}

/// The components of the lines of every block of one time element, taken
/// once before the objects are summed: per block `q SPIN + spin` four
/// arrays of the square of the block size, at the element `(row, column)`
/// of the line. For the real-time structures `0` is the lesser of a line
/// of the first role, `1` its lesser at `(t_1, t_2)`, `2` its greater and
/// `3` the greater at `(t_2, t_1)` of a line of the third role (its lesser
/// and its greater at `(t_1, t_2)` being `0` and `2`); for the mixing row
/// `0` is the element at `(t, tau)` and `1` the right-mixing line, the
/// conjugate at `(t, beta - tau)`; for the Matsubara component `0` the
/// element at `tau` and `1` that at `beta - tau`.
struct Lines {
    /// The square of the block size.
    n2: usize,

    /// `data[(block * 4 + component) * n2 + element]`.
    data: Vec<Complex>,
}

impl Lines {
    /// The side of the blocks of `g`, which must be `n x n`.
    fn side(&self, g: &[ContourGreen], n: usize) -> usize {
        let d2 = g[0].size2;
        assert_eq!(d2, n, "SunsetClosed: the blocks of the lines are n x n");
        d2
    }

    /// The lines of the real-time block `(tstp, m)`: the stored lesser
    /// block `(m, tstp)` and the stored retarded block `(tstp, m)`, by the
    /// Langreth rules of `sunset_k_step`.
    fn real(tstp: i64, m: i64, g: &[ContourGreen]) -> Lines {
        let d2 = g[0].size2;
        let n2 = d2 * d2;
        let mut data = vec![Complex::ZERO; g.len() * 4 * n2];
        for (b, block) in g.iter().enumerate() {
            let les = block.less.block(block.less.idx(m, tstp));
            let ret = block.ret.block(block.ret.idx(tstp, m));
            let base = b * 4 * n2;
            for x in 0..d2 {
                for y in 0..d2 {
                    let (rc, cr) = (x * d2 + y, y * d2 + x);
                    data[base + rc] = les[rc];
                    data[base + n2 + rc] = -les[cr].conj();
                    data[base + 2 * n2 + rc] = ret[rc] - les[cr].conj();
                    data[base + 3 * n2 + rc] = les[rc] - ret[cr].conj();
                }
            }
        }
        Lines { n2, data }
    }

    /// The lines of the mixing row `(tstp, m)`: the element at `(t, tau)`
    /// and the right-mixing line, the conjugate of the element at
    /// `(t, beta - tau)`.
    fn mix(tstp: i64, m: i64, g: &[ContourGreen]) -> Lines {
        let d2 = g[0].size2;
        let n2 = d2 * d2;
        let ntau = g[0].ntau as i64;
        let mut data = vec![Complex::ZERO; g.len() * 4 * n2];
        for (b, block) in g.iter().enumerate() {
            let now = block.lmix.block(block.lmix.idx(tstp, m));
            let late = block.lmix.block(block.lmix.idx(tstp, ntau - m));
            let base = b * 4 * n2;
            for x in 0..d2 {
                for y in 0..d2 {
                    let (rc, cr) = (x * d2 + y, y * d2 + x);
                    data[base + rc] = now[rc];
                    data[base + n2 + rc] = late[cr].conj();
                }
            }
        }
        Lines { n2, data }
    }

    /// The lines of the Matsubara index `m`: the element at `tau` and
    /// that at `beta - tau`.
    fn mat(m: i64, g: &[ContourGreen]) -> Lines {
        let d2 = g[0].size2;
        let n2 = d2 * d2;
        let ntau = g[0].ntau as i64;
        let mut data = vec![Complex::ZERO; g.len() * 4 * n2];
        for (b, block) in g.iter().enumerate() {
            let now = block.mat.block(m as usize);
            let late = block.mat.block((ntau - m) as usize);
            let base = b * 4 * n2;
            for i in 0..n2 {
                data[base + i] = now[i];
                data[base + n2 + i] = late[i];
            }
        }
        Lines { n2, data }
    }

    /// The four arrays of the block `b`.
    fn of(&self, b: usize) -> &[Complex] {
        let base = b * 4 * self.n2;
        &self.data[base..base + 4 * self.n2]
    }
}

impl SunsetClosed {
    /// The tables of the pairs of `tuples`, on the spin structure
    /// `spin n + m` of `n` site-orbitals: for every pair the remaining
    /// line whose closed object keeps the fewest labels (the first one on
    /// a tie). Panics on a pair whose closed object keeps four labels for
    /// every remaining line, which no pair of the Kanamori vertex does.
    pub fn new(tuples: &[Tuple], n: usize) -> SunsetClosed {
        let orb = |x: usize| x % n;
        let mut kinds: Vec<Kind> = Vec::new();
        let mut terms = from_fn(|_| from_fn(|_| Vec::new()));
        for (spin, terms_of_spin) in terms.iter_mut().enumerate() {
            for (k1, k2) in sunset_pairs(tuples, n, spin) {
                let (t1, t2) = (&tuples[k1], &tuples[k2]);
                // the slots of the closed object for the remaining lines
                // 1, 2 and 3
                let slots = [
                    [t1.d, t2.b, t2.d, t1.b],
                    [t1.c, t2.a, t2.d, t1.b],
                    [t1.c, t2.a, t1.d, t2.b],
                ];
                let mut choice: Option<(usize, usize, [usize; 4], [usize; 4])> = None;
                for (r, s) in slots.into_iter().enumerate() {
                    let (canon, count) = labels(s.map(orb));
                    if choice.is_none_or(|(_, best, _, _)| count < best) {
                        choice = Some((r, count, canon, s));
                    }
                }
                let (r, count, canon, s) = choice.expect("three remaining lines");
                assert!(
                    count <= 3,
                    "SunsetClosed: a pair of the tuples closes on {count} orbitals"
                );
                // the remaining line `(row, column)`, the spins of the
                // closed lines and the type of the object
                let ((row, col, backward), sa, sb, sum) = match r {
                    0 => ((t1.c, t2.a, false), t1.d, t2.d, false),
                    1 => ((t1.d, t2.b, false), t1.c, t2.d, false),
                    _ => ((t2.d, t1.b, true), t1.c, t1.d, true),
                };
                let kind = Kind {
                    sum,
                    sa: sa / n,
                    sb: sb / n,
                    slots: canon,
                    labels: count,
                };
                let position = match kinds.iter().position(|k| *k == kind) {
                    Some(position) => position,
                    None => {
                        kinds.push(kind);
                        kinds.len() - 1
                    }
                };
                // the orbitals of the labels, in the order of the labels,
                // and the element of the object among the objects of a
                // transfer momentum: the array of the kind begins after
                // those of the kinds before it
                let mut orbital = [0usize; 3];
                for (slot, &label) in canon.iter().enumerate() {
                    orbital[label] = orb(s[slot]);
                }
                let within = match count {
                    1 => orbital[0],
                    2 => orbital[0] * n + orbital[1],
                    _ => (orbital[0] * n + orbital[1]) * n + orbital[2],
                };
                let before: usize = kinds[..position].iter().map(|k| length(k, n)).sum();
                terms_of_spin[r].push(Term {
                    k1,
                    k2,
                    out: orb(t1.a) * n + orb(t2.c),
                    object: before + within,
                    spin: row / n,
                    rc: orb(row) * n + orb(col),
                    cr: orb(col) * n + orb(row),
                    backward,
                });
            }
        }
        let width: usize = kinds.iter().map(|k| length(k, n)).sum();
        SunsetClosed {
            n,
            kinds,
            width,
            terms,
        }
    }

    /// The number of complex numbers of the scratch of a chunk on a grid
    /// of `nk` k points.
    pub fn scratch_len(&self, nk: usize) -> usize {
        4 * self.geometry(nk).1
    }

    /// `(width, nk width)`: the length of the objects of a transfer
    /// momentum and of a structure of the scratch.
    fn geometry(&self, nk: usize) -> (usize, usize) {
        (self.width, nk * self.width)
    }

    /// The kinds with the offset of their objects in a transfer momentum.
    fn bases(&self) -> impl Iterator<Item = (usize, &Kind)> + '_ {
        let n = self.n;
        let mut offset = 0;
        self.kinds.iter().map(move |kind| {
            let base = offset;
            offset += length(kind, n);
            (base, kind)
        })
    }

    /// The momenta of the lines `A` and `B` of the kind at the transfer
    /// momentum `t` for the summed momentum `q`.
    fn momenta(&self, kind: &Kind, t: usize, q: usize, grid: &MomentumGrid) -> (usize, usize) {
        if kind.sum {
            (grid.difference(t, q), q)
        } else {
            (q, grid.sum(q, t))
        }
    }

    /// Visits the label tuples of the pattern of the kind: the element of
    /// the object and the orbitals of its four slots.
    fn labels_of(&self, kind: &Kind, mut f: impl FnMut(usize, usize, usize, usize, usize)) {
        let n = self.n;
        let (last1, last2) = match kind.labels {
            1 => (1, 1),
            2 => (n, 1),
            _ => (n, n),
        };
        for l0 in 0..n {
            for l1 in 0..last1 {
                for l2 in 0..last2 {
                    let l = [l0, l1, l2];
                    f(
                        match kind.labels {
                            1 => l0,
                            2 => l0 * n + l1,
                            _ => (l0 * n + l1) * n + l2,
                        },
                        l[kind.slots[0]],
                        l[kind.slots[1]],
                        l[kind.slots[2]],
                        l[kind.slots[3]],
                    );
                }
            }
        }
    }

    /// Builds the three real-time structures of the block `(tstp, m)`,
    /// the structures `0..3` of the scratch, for every kind and transfer
    /// momentum of the grid: per block of the lines `A` and `B` the
    /// components of the lesser block `(m, tstp)` and the retarded block
    /// `(tstp, m)`, by the Langreth rules of `sunset_k_step`.
    pub fn build_real(
        &self,
        tstp: i64,
        m: i64,
        g: &[ContourGreen],
        grid: &MomentumGrid,
        weight: Complex,
        scratch: &mut [Complex],
    ) {
        let (width, stride) = self.geometry(grid.nk);
        scratch[..3 * stride].fill(Complex::ZERO);
        let lines = Lines::real(tstp, m, g);
        let d2 = lines.side(g, self.n);
        let n2 = lines.n2;
        for (base_kind, kind) in self.bases() {
            for t in 0..grid.nk {
                for q in 0..grid.nk {
                    let (qa, qb) = self.momenta(kind, t, q, grid);
                    // the line A of the first role, the line B of the first
                    // role at a sum and of the third at a difference
                    let a = lines.of(qa * SPIN + kind.sa);
                    let b = lines.of(qb * SPIN + kind.sb);
                    let base = t * width + base_kind;
                    let sum = kind.sum;
                    self.labels_of(kind, |i, xa, ya, xb, yb| {
                        let (ra, rb) = (xa * d2 + ya, xb * d2 + yb);
                        let (a_les, a_late, a_gtr) = (a[ra], a[n2 + ra], a[2 * n2 + ra]);
                        let b_a = if sum { b[rb] } else { b[2 * n2 + rb] };
                        let b_b = if sum { b[2 * n2 + rb] } else { b[rb] };
                        let b_c = if sum { b[n2 + rb] } else { b[3 * n2 + rb] };
                        scratch[base + i] += weight * a_les * b_a;
                        scratch[stride + base + i] += weight * a_gtr * b_b;
                        scratch[2 * stride + base + i] += weight * a_late * b_c;
                    });
                }
            }
        }
    }

    /// Builds the mixing structure of the row `(tstp, m)`, the structure
    /// `3` of the scratch, for every kind and transfer momentum of the
    /// grid: the lines at `(t, tau)` and the third one as the conjugate
    /// of the element at `(t, beta - tau)`, as in `sunset_k_step`.
    pub fn build_mix(
        &self,
        tstp: i64,
        m: i64,
        g: &[ContourGreen],
        grid: &MomentumGrid,
        weight: Complex,
        scratch: &mut [Complex],
    ) {
        let (width, stride) = self.geometry(grid.nk);
        scratch[3 * stride..].fill(Complex::ZERO);
        let lines = Lines::mix(tstp, m, g);
        let d2 = lines.side(g, self.n);
        let n2 = lines.n2;
        for (base_kind, kind) in self.bases() {
            for t in 0..grid.nk {
                for q in 0..grid.nk {
                    let (qa, qb) = self.momenta(kind, t, q, grid);
                    let a = lines.of(qa * SPIN + kind.sa);
                    let b = lines.of(qb * SPIN + kind.sb);
                    let base = 3 * stride + t * width + base_kind;
                    let sum = kind.sum;
                    self.labels_of(kind, |i, xa, ya, xb, yb| {
                        let other = if sum {
                            b[xb * d2 + yb]
                        } else {
                            b[n2 + xb * d2 + yb]
                        };
                        scratch[base + i] += weight * a[xa * d2 + ya] * other;
                    });
                }
            }
        }
    }

    /// Builds the Matsubara structure of the index `m`, the structure `3`
    /// of the scratch, for every kind and transfer momentum of the grid:
    /// the lines at `tau` and the third one at `beta - tau`, as in
    /// `sunset_k_step`.
    pub fn build_mat(
        &self,
        m: i64,
        g: &[ContourGreen],
        grid: &MomentumGrid,
        weight: Complex,
        scratch: &mut [Complex],
    ) {
        let (width, stride) = self.geometry(grid.nk);
        scratch[3 * stride..].fill(Complex::ZERO);
        let lines = Lines::mat(m, g);
        let d2 = lines.side(g, self.n);
        let n2 = lines.n2;
        for (base_kind, kind) in self.bases() {
            for t in 0..grid.nk {
                for q in 0..grid.nk {
                    let (qa, qb) = self.momenta(kind, t, q, grid);
                    let a = lines.of(qa * SPIN + kind.sa);
                    let b = lines.of(qb * SPIN + kind.sb);
                    let base = 3 * stride + t * width + base_kind;
                    let sum = kind.sum;
                    self.labels_of(kind, |i, xa, ya, xb, yb| {
                        let other = if sum {
                            b[xb * d2 + yb]
                        } else {
                            b[n2 + xb * d2 + yb]
                        };
                        scratch[base + i] += weight * a[xa * d2 + ya] * other;
                    });
                }
            }
        }
    }

    /// Adds to the blocks `(tstp, m)` and `(m, tstp)` of `c`, the block
    /// of the k point `k` and the spin `spin`, the contribution of every
    /// term of that spin: the objects of the scratch times the component
    /// of the remaining line, the values of the tuples at the two time
    /// arguments of the blocks as in `sunset_k_step`.
    #[allow(clippy::too_many_arguments)]
    pub fn contract_real(
        &self,
        tstp: i64,
        m: i64,
        k: usize,
        spin: usize,
        c: &mut ContourGreen,
        g: &[ContourGreen],
        grid: &MomentumGrid,
        values: &[Vec<f64>],
        weight: Complex,
        scratch: &[Complex],
    ) {
        let (width, stride) = self.geometry(grid.nk);
        let c_ret = c.ret.block_mut(c.ret.idx(tstp, m));
        let c_les = c.less.block_mut(c.less.idx(m, tstp));
        for (r, terms) in self.terms[spin].iter().enumerate() {
            for qr in 0..grid.nk {
                // the transfer momentum of the objects the remaining line
                // at `qr` reads
                let t = match r {
                    2 => grid.sum(qr, k),
                    _ => grid.difference(qr, k),
                };
                // the stored lesser and retarded blocks of the remaining
                // line at `qr`, per spin
                let lines: [(&[Complex], &[Complex]); SPIN] = from_fn(|s| {
                    let line = &g[qr * SPIN + s];
                    (
                        line.less.block(line.less.idx(m, tstp)),
                        line.ret.block(line.ret.idx(tstp, m)),
                    )
                });
                for term in terms {
                    let v1 = values[tstp as usize][term.k1];
                    let v1_les = values[m as usize][term.k1];
                    if v1 == 0.0 && v1_les == 0.0 {
                        continue;
                    }
                    // the two tuples at the two time arguments of the
                    // blocks, as in `sunset_k_step`
                    let v_ret = v1 * values[m as usize][term.k2];
                    let v_les = v1_les * values[tstp as usize][term.k2];
                    if v_ret == 0.0 && v_les == 0.0 {
                        continue;
                    }
                    let (les, ret) = lines[term.spin];
                    let base = t * width + term.object;
                    let (rc, cr) = (term.rc, term.cr);
                    let (xles, xgtr, xlate) = if term.backward {
                        // the third line: the greater at `(t_1, t_2)`, the
                        // lesser there and the greater at `(t_2, t_1)`
                        (
                            scratch[base] * (ret[rc] - les[cr].conj()),
                            scratch[stride + base] * les[rc],
                            scratch[2 * stride + base] * (les[rc] - ret[cr].conj()),
                        )
                    } else {
                        // the first or the second line: the lesser at
                        // `(t_2, t_1)`, the greater and the lesser at
                        // `(t_1, t_2)`
                        let late = -les[cr].conj();
                        (
                            scratch[base] * les[rc],
                            scratch[stride + base] * (ret[rc] + late),
                            scratch[2 * stride + base] * late,
                        )
                    };
                    c_les[term.out] += weight.scale(v_les) * xles;
                    c_ret[term.out] += weight.scale(v_ret) * (xgtr - xlate);
                }
            }
        }
    }

    /// Adds to the mixing row `(tstp, m)` of `c` the contribution of
    /// every term of the spin, the Matsubara structure of the tuples at
    /// the first time argument and at the initial values, as in
    /// `sunset_k_step`.
    #[allow(clippy::too_many_arguments)]
    pub fn contract_mix(
        &self,
        tstp: i64,
        m: i64,
        k: usize,
        spin: usize,
        c: &mut ContourGreen,
        g: &[ContourGreen],
        grid: &MomentumGrid,
        values: &[Vec<f64>],
        weight: Complex,
        scratch: &[Complex],
    ) {
        let (width, stride) = self.geometry(grid.nk);
        let initial = values.len() - 1;
        let ntau = c.ntau as i64;
        let c_lmix = c.lmix.block_mut(c.lmix.idx(tstp, m));
        for (r, terms) in self.terms[spin].iter().enumerate() {
            for qr in 0..grid.nk {
                let t = match r {
                    2 => grid.sum(qr, k),
                    _ => grid.difference(qr, k),
                };
                // the left-mixing elements at `(t, tau)` and at
                // `(t, beta - tau)` of the remaining line at `qr`, per spin
                let lines: [(&[Complex], &[Complex]); SPIN] = from_fn(|s| {
                    let line = &g[qr * SPIN + s];
                    (
                        line.lmix.block(line.lmix.idx(tstp, m)),
                        line.lmix.block(line.lmix.idx(tstp, ntau - m)),
                    )
                });
                for term in terms {
                    let v1 = values[tstp as usize][term.k1];
                    if v1 == 0.0 {
                        continue;
                    }
                    let v = v1 * values[initial][term.k2];
                    if v == 0.0 {
                        continue;
                    }
                    let (now, late) = lines[term.spin];
                    // the right-mixing line of the third role: the
                    // conjugate of the element at `(t, beta - tau)`
                    let x = if term.backward {
                        late[term.cr].conj()
                    } else {
                        now[term.rc]
                    };
                    let base = 3 * stride + t * width + term.object;
                    c_lmix[term.out] += weight.scale(v) * scratch[base] * x;
                }
            }
        }
    }

    /// Adds to the Matsubara block `m` of `c` the contribution of every
    /// term of the spin, the Matsubara structure of the tuples at the
    /// initial values, as in `sunset_k_step`.
    #[allow(clippy::too_many_arguments)]
    pub fn contract_mat(
        &self,
        m: i64,
        k: usize,
        spin: usize,
        c: &mut ContourGreen,
        g: &[ContourGreen],
        grid: &MomentumGrid,
        values: &[Vec<f64>],
        weight: Complex,
        scratch: &[Complex],
    ) {
        let (width, stride) = self.geometry(grid.nk);
        let initial = values.len() - 1;
        let ntau = c.ntau as i64;
        let c_mat = c.mat.block_mut(m as usize);
        for (r, terms) in self.terms[spin].iter().enumerate() {
            for qr in 0..grid.nk {
                let t = match r {
                    2 => grid.sum(qr, k),
                    _ => grid.difference(qr, k),
                };
                // the Matsubara elements at `tau` and at `beta - tau` of
                // the remaining line at `qr`, per spin
                let lines: [(&[Complex], &[Complex]); SPIN] = from_fn(|s| {
                    let line = &g[qr * SPIN + s];
                    (
                        line.mat.block(m as usize),
                        line.mat.block((ntau - m) as usize),
                    )
                });
                for term in terms {
                    let v = values[initial][term.k1] * values[initial][term.k2];
                    if v == 0.0 {
                        continue;
                    }
                    let (now, late) = lines[term.spin];
                    let x = if term.backward {
                        late[term.rc]
                    } else {
                        now[term.rc]
                    };
                    let base = 3 * stride + t * width + term.object;
                    c_mat[term.out] += weight.scale(v) * scratch[base] * x;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::{Contour, Sign};

    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::model::{BareVertex, Cluster, Coupling};

    use crate::kernels::sunset_k_step;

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

    /// A random hermitian `d x d` matrix.
    fn random_hermitian(d: usize, state: &mut u64) -> DenseMat {
        let mut h0 = DenseMat::zeros(d);
        for a in 0..d {
            for b in a..d {
                let z = random(state).scale(0.4);
                let z = if a == b { Complex::new(z.re, 0.0) } else { z };
                h0.set(a, b, z);
                h0.set(b, a, z.conj());
            }
        }
        h0
    }

    /// Random values `values[step][k]` in `[-1, 1)` for `nt + 2` steps,
    /// every seventh one zero (the skip of a vanishing tuple).
    fn random_values(n: usize, nt: i64, state: &mut u64) -> Vec<Vec<f64>> {
        (0..nt + 2)
            .map(|s| {
                (0..n)
                    .map(|k| {
                        let x = random(state).re;
                        if (s * n as i64 + k as i64) % 7 == 0 {
                            0.0
                        } else {
                            x
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// The largest absolute difference of the step `tstp` of two objects.
    fn max_abs_difference(a: &ContourGreen, b: &ContourGreen, tstp: i64) -> f64 {
        let mut worst = 0.0f64;
        let ntau = a.ntau as i64;
        if tstp == MATSUBARA {
            for m in 0..=ntau {
                for (x, y) in a.mat.block(m as usize).iter().zip(b.mat.block(m as usize)) {
                    worst = worst.max((*x - *y).abs());
                }
            }
            return worst;
        }
        for m in 0..=tstp {
            for (x, y) in a
                .ret
                .block(a.ret.idx(tstp, m))
                .iter()
                .zip(b.ret.block(b.ret.idx(tstp, m)))
            {
                worst = worst.max((*x - *y).abs());
            }
            for (x, y) in a
                .less
                .block(a.less.idx(m, tstp))
                .iter()
                .zip(b.less.block(b.less.idx(m, tstp)))
            {
                worst = worst.max((*x - *y).abs());
            }
        }
        for m in 0..=ntau {
            for (x, y) in a
                .lmix
                .block(a.lmix.idx(tstp, m))
                .iter()
                .zip(b.lmix.block(b.lmix.idx(tstp, m)))
            {
                worst = worst.max((*x - *y).abs());
            }
        }
        worst
    }

    /// The largest absolute value of the step `tstp` of an object.
    fn max_abs(a: &ContourGreen, tstp: i64) -> f64 {
        let mut worst = 0.0f64;
        let ntau = a.ntau as i64;
        for m in 0..=ntau {
            if tstp == MATSUBARA {
                for x in a.mat.block(m as usize) {
                    worst = worst.max(x.abs());
                }
            } else {
                for x in a.lmix.block(a.lmix.idx(tstp, m)) {
                    worst = worst.max(x.abs());
                }
            }
        }
        if tstp != MATSUBARA {
            for m in 0..=tstp {
                for x in a.ret.block(a.ret.idx(tstp, m)) {
                    worst = worst.max(x.abs());
                }
                for x in a.less.block(a.less.idx(m, tstp)) {
                    worst = worst.max(x.abs());
                }
            }
        }
        worst
    }

    /// The tuples of the vertex of the one-site Kanamori cell of `n`
    /// orbitals, every coupling one, on the spin structure `spin n + m`
    /// of the blocks of the k points.
    fn kanamori_tuples(n: usize) -> Vec<Tuple> {
        let one = || Coupling::constant(1.0);
        let cluster = Cluster::new(
            1,
            n,
            vec![Coupling::constant(0.0); n],
            Vec::new(),
            vec![one(); n],
            Vec::new(),
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_kanamori(vec![one(); n], vec![one(); n])
        .unwrap()
        .with_pair_hopping(vec![one(); n], Vec::new())
        .unwrap();
        let stack = |i: usize| (i % SPIN) * n + i / SPIN;
        BareVertex::new(&cluster, 1, 0.1)
            .tuples()
            .iter()
            .map(|t| Tuple {
                a: stack(t.a),
                b: stack(t.b),
                c: stack(t.c),
                d: stack(t.d),
            })
            .collect()
    }

    /// The grid of `nk` k points of the cyclic group (`cyclic`) or of
    /// `Z_2 x Z_2` with four k points (the exclusive or).
    fn momentum_grid(nk: usize, cyclic: bool) -> MomentumGrid {
        if cyclic {
            MomentumGrid::new(nk, |a, b| (a + b) % nk, |a, b| (a + nk - b) % nk)
        } else {
            MomentumGrid::new(nk, |a, b| a ^ b, |a, b| a ^ b)
        }
    }

    /// Every pair of the tuples of the Kanamori vertex of two to six
    /// orbitals closes on at most three labels: the tables are built,
    /// every pair of `sunset_pairs` is a term, and the labels of the
    /// objects are counted.
    #[test]
    fn every_pair_closes_on_at_most_three_labels() {
        for n in [2usize, 3, 4, 5, 6] {
            let tuples = kanamori_tuples(n);
            let closed = SunsetClosed::new(&tuples, n);
            let pairs: usize = (0..SPIN).map(|s| sunset_pairs(&tuples, n, s).len()).sum();
            let terms: usize = closed
                .terms
                .iter()
                .map(|t| t.iter().map(|v| v.len()).sum::<usize>())
                .sum();
            assert_eq!(terms, pairs, "n = {n}: a pair without a term");
            assert!(!closed.kinds.is_empty(), "n = {n}: no kind");
            let (two, three): (usize, usize) = closed
                .kinds
                .iter()
                .map(|k| usize::from(k.labels == 3))
                .fold((0, 0), |(a, b), c| (a + 1 - c, b + c));
            let (differences, sums) = (
                closed.kinds.iter().filter(|k| !k.sum).count(),
                closed.kinds.iter().filter(|k| k.sum).count(),
            );
            // the scratch of a chunk on 4 x 4 k points
            eprintln!(
                "n = {n}: {pairs} pairs, {} kinds ({two} of two labels, {three} of three; \
                 {differences} at a difference, {sums} at a sum), scratch {} complex numbers",
                closed.kinds.len(),
                closed.scratch_len(16),
            );
        }
    }

    /// The closed objects reproduce `sunset_k_step` on the free
    /// Green's functions of a random hermitian Hamiltonian per k point
    /// and spin: the tuples of the Kanamori vertex of two, three and four
    /// orbitals with random values (some zero), the grids cyclic and
    /// `Z_2 x Z_2`, for the Matsubara slot, the start-up steps and the
    /// propagation steps; the weight of a k point is split between the
    /// objects and the remaining lines. The threshold is three times the
    /// largest relative difference measured (`2.8e-15`): `1e-14`.
    #[test]
    fn closed_objects_match_sunset_k_step() {
        let mut state = 0x9e3779b97f4a7c15u64;
        let (nt, ntau) = (4, 4);
        let weight = Complex::new(0.3, 0.0);
        let mut worst = 0.0f64;
        for (n, nk, cyclic) in [
            (2usize, 4usize, false),
            (2, 6, true),
            (3, 4, true),
            (4, 4, true),
        ] {
            let tuples = kanamori_tuples(n);
            let values = random_values(tuples.len(), nt, &mut state);
            let pairs: [Vec<(usize, usize)>; SPIN] = from_fn(|spin| sunset_pairs(&tuples, n, spin));
            let closed = SunsetClosed::new(&tuples, n);
            let grid = momentum_grid(nk, cyclic);
            let contour = Contour::new(nt, ntau, n as i64, n as i64, 1.0, 5.0);
            let mut g: Vec<ContourGreen> = Vec::with_capacity(nk * SPIN);
            for _ in 0..nk * SPIN {
                let h0 = random_hermitian(n, &mut state);
                let mut block = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
                from_ham(&mut block, 1.0, &h0, 5.0, 1.0 / nt as f64);
                g.push(block);
            }
            let zeros = || {
                (0..nk * SPIN)
                    .map(|_| ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO))
                    .collect::<Vec<ContourGreen>>()
            };
            let mut scratch = vec![Complex::ZERO; closed.scratch_len(nk)];
            for tstp in [MATSUBARA, 0, 1, 2, nt - 1, nt] {
                // the reference: the contraction on three k points
                let mut want = zeros();
                for k in 0..nk {
                    for spin in 0..SPIN {
                        for q1 in 0..nk {
                            for q2 in 0..nk {
                                let q3 = grid.difference(grid.sum(q1, q2), k);
                                sunset_k_step(
                                    tstp,
                                    &mut want[k * SPIN + spin],
                                    &g,
                                    n,
                                    q1,
                                    q2,
                                    q3,
                                    &pairs[spin],
                                    &tuples,
                                    &values,
                                    weight * weight,
                                );
                            }
                        }
                    }
                }
                // the closed objects, built per time element for every k point
                let mut got = zeros();
                let contract = |m: i64, got: &mut [ContourGreen], scratch: &[Complex]| {
                    for k in 0..nk {
                        for spin in 0..SPIN {
                            if tstp == MATSUBARA {
                                closed.contract_mat(
                                    m,
                                    k,
                                    spin,
                                    &mut got[k * SPIN + spin],
                                    &g,
                                    &grid,
                                    &values,
                                    weight,
                                    scratch,
                                );
                            } else {
                                closed.contract_real(
                                    tstp,
                                    m,
                                    k,
                                    spin,
                                    &mut got[k * SPIN + spin],
                                    &g,
                                    &grid,
                                    &values,
                                    weight,
                                    scratch,
                                );
                            }
                        }
                    }
                };
                if tstp == MATSUBARA {
                    for m in 0..=ntau {
                        closed.build_mat(m, &g, &grid, weight, &mut scratch);
                        contract(m, &mut got, &scratch);
                    }
                } else {
                    for m in 0..=tstp {
                        closed.build_real(tstp, m, &g, &grid, weight, &mut scratch);
                        contract(m, &mut got, &scratch);
                    }
                    for m in 0..=ntau {
                        closed.build_mix(tstp, m, &g, &grid, weight, &mut scratch);
                        for k in 0..nk {
                            for spin in 0..SPIN {
                                closed.contract_mix(
                                    tstp,
                                    m,
                                    k,
                                    spin,
                                    &mut got[k * SPIN + spin],
                                    &g,
                                    &grid,
                                    &values,
                                    weight,
                                    &scratch,
                                );
                            }
                        }
                    }
                }
                for i in 0..nk * SPIN {
                    let diff = max_abs_difference(&got[i], &want[i], tstp);
                    worst = worst.max(diff / max_abs(&want[i], tstp).max(1.0));
                    assert!(
                        diff < 1e-14 * max_abs(&want[i], tstp).max(1.0),
                        "n = {n}, nk = {nk}, tstp = {tstp}, block {i}: {diff:.3e}"
                    );
                }
            }
        }
        eprintln!("closed objects against sunset_k_step: largest relative difference {worst:.3e}");
        assert!(worst < 1e-14, "largest relative difference {worst:.3e}");
    }
}
