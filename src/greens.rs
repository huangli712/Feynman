//
// Project : QuYuan (曲院)
// File    : src/greens.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the containers of the two-time functions of every k point
//

//!
//! The containers of the two-time functions of every k point: the
//! Green's functions (`GreenSet`) and the Hamiltonians (`HamiltonianSet`),
//! the momentum grid with its `KPointIdx` and `QPointIdx` indices, and the
//! two spin block layouts of PLAN.md section 2.1 together with the
//! criterion that keeps every k point block diagonal in spin.
//!
//! *Remarks* : *Spin block layout*
//!
//! Every k point stores either one dense `2 n_orb x 2 n_orb` block with the
//! spin-orbital index `2 * orb + spin`, or one `n_orb x n_orb` block per
//! spin channel. The per-spin layout is kept iff the Hamiltonian, the
//! drive and the interaction vertices have no spin-flip terms, the
//! initial state is block diagonal in spin, and the self-energy mapping of
//! the approximation maps block-diagonal functions to block-diagonal
//! functions (`spin_layout`). A real-space cluster always uses the dense
//! layout with the index `(site * n_orb + orb) * 2 + spin`.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};

/// Number of spin channels.
pub const SPIN: usize = 2;

/// Index of a k point on the momentum grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct KPointIdx(pub usize);

impl KPointIdx {
    /// The position in the flat list of k points.
    pub fn raw(self) -> usize {
        self.0
    }

    /// The same grid point as a q point.
    pub fn as_q(self) -> QPointIdx {
        QPointIdx(self.0)
    }
}

/// Index of a q point on the momentum grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct QPointIdx(pub usize);

impl QPointIdx {
    /// The position in the flat list of q points.
    pub fn raw(self) -> usize {
        self.0
    }

    /// The same grid point as a k point.
    pub fn as_k(self) -> KPointIdx {
        KPointIdx(self.0)
    }
}

/// Uniform momentum grid with `dims` points along each axis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MomentumGrid {
    /// Points per axis.
    dims: Vec<usize>,
}

impl MomentumGrid {
    /// Grid with `dims` points per axis; every count is at least 1.
    pub fn new(dims: Vec<usize>) -> MomentumGrid {
        assert!(!dims.is_empty(), "MomentumGrid: at least one axis");
        assert!(
            dims.iter().all(|&n| n >= 1),
            "MomentumGrid: at least one point per axis, got {dims:?}"
        );
        MomentumGrid { dims }
    }

    /// Points per axis.
    pub fn dims(&self) -> &[usize] {
        &self.dims
    }

    /// Number of k points.
    pub fn len(&self) -> usize {
        self.dims.iter().product()
    }

    /// A grid has at least one point.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// The multi-index of `idx`, `0`-based along every axis.
    pub fn multi(&self, idx: KPointIdx) -> Vec<i64> {
        let mut flat = idx.0;
        let mut multi = vec![0i64; self.dims.len()];
        for (n, m) in self.dims.iter().rev().zip(multi.iter_mut().rev()) {
            *m = (flat % n) as i64;
            flat /= n;
        }
        multi
    }

    /// The k point of `multi`; every component is wrapped into its axis.
    pub fn index(&self, multi: &[i64]) -> KPointIdx {
        assert_eq!(multi.len(), self.dims.len(), "MomentumGrid: rank mismatch");
        let mut flat = 0usize;
        for (&m, &n) in multi.iter().zip(&self.dims) {
            flat = flat * n + m.rem_euclid(n as i64) as usize;
        }
        KPointIdx(flat)
    }

    /// The k point `k - q`, componentwise modulo the grid.
    pub fn difference(&self, k: KPointIdx, q: QPointIdx) -> KPointIdx {
        let minus: Vec<i64> = self
            .multi(k)
            .iter()
            .zip(self.multi(q.as_k()))
            .map(|(a, b)| a - b)
            .collect();
        self.index(&minus)
    }
}

/// Storage of the spin-orbital index at every k point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpinLayout {
    /// One `n_orb x n_orb` block per spin channel, spin 0 first.
    Diagonal {
        /// Orbitals per spin channel.
        n_orb: usize,
    },

    /// One `2 n_orb x 2 n_orb` block, spin-orbital index `2 * orb + spin`.
    Dense {
        /// Orbitals.
        n_orb: usize,
    },

    /// One `n_orb x n_orb` block per point: the bosonic sets of the
    /// momentum-space approximations, one channel per point.
    Bosonic {
        /// Site-orbitals of the block.
        n_orb: usize,
    },
}

impl SpinLayout {
    /// Number of orbitals.
    pub fn n_orb(&self) -> usize {
        match self {
            SpinLayout::Diagonal { n_orb }
            | SpinLayout::Dense { n_orb }
            | SpinLayout::Bosonic { n_orb } => *n_orb,
        }
    }

    /// Blocks per k point: 2 for `Diagonal`, 1 for `Dense` and `Bosonic`.
    pub fn blocks_per_point(&self) -> usize {
        match self {
            SpinLayout::Diagonal { .. } => SPIN,
            SpinLayout::Dense { .. } | SpinLayout::Bosonic { .. } => 1,
        }
    }

    /// Rows (and columns) of one block.
    pub fn block_size(&self) -> usize {
        match self {
            SpinLayout::Diagonal { n_orb } | SpinLayout::Bosonic { n_orb } => *n_orb,
            SpinLayout::Dense { n_orb } => SPIN * n_orb,
        }
    }

    /// Position of the spin-orbital `(orb, spin)` inside a dense block.
    pub fn dense_index(orb: usize, spin: usize) -> usize {
        assert!(spin < SPIN, "SpinLayout: spin is 0 or 1, got {spin}");
        SPIN * orb + spin
    }
}

/// The facts about a model and its approximation that decide whether the
/// spin channels stay decoupled.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct SpinStructure {
    /// `h_k(t)` has no spin-flip term at any time step, the Matsubara
    /// slot included.
    pub hamiltonian_diagonal: bool,

    /// The drive (`A(t)`, `mu(t)`, ramps) has no spin-flip term.
    pub drive_diagonal: bool,

    /// The interaction vertices have no spin-flip or pair term.
    pub vertex_diagonal: bool,

    /// The initial state is block diagonal in spin.
    pub initial_diagonal: bool,

    /// The self-energy mapping of the approximation maps block-diagonal
    /// functions to block-diagonal functions.
    pub self_energy_diagonal: bool,
}

/// One item `T` per block of every k point, k-major: the items of k point
/// `k` are `k * blocks_per_point() .. (k + 1) * blocks_per_point()`.
#[derive(Clone, Debug, PartialEq)]
pub struct BlockSet<T> {
    /// Layout shared by every k point.
    layout: SpinLayout,

    /// Number of k points.
    nk: usize,

    /// The items.
    items: Vec<T>,
}

impl<T> BlockSet<T> {
    /// Builds the set of `nk` k points; `contour` carries the grid, and
    /// `build` receives the block contour of the layout, the k point and
    /// the spin block (0 for the dense layout).
    pub fn from_fn(
        contour: &Contour,
        layout: SpinLayout,
        nk: usize,
        mut build: impl FnMut(&Contour, KPointIdx, usize) -> T,
    ) -> BlockSet<T> {
        let d = layout.block_size();
        let block_contour = Contour::new(
            contour.nt,
            contour.ntau,
            d as i64,
            d as i64,
            contour.tmax(),
            contour.beta,
        );
        let items = (0..nk)
            .flat_map(|k| (0..layout.blocks_per_point()).map(move |b| (k, b)))
            .map(|(k, b)| build(&block_contour, KPointIdx(k), b))
            .collect();
        BlockSet { layout, nk, items }
    }

    /// Layout of the k points.
    pub fn layout(&self) -> SpinLayout {
        self.layout
    }

    /// Number of k points.
    pub fn n_points(&self) -> usize {
        self.nk
    }

    /// Rows (and columns) of one block.
    pub fn block_size(&self) -> usize {
        self.layout.block_size()
    }

    /// The item of k point `k` and spin block `spin_block`.
    pub fn get(&self, k: KPointIdx, spin_block: usize) -> &T {
        let b = self.layout.blocks_per_point();
        assert!(k.0 < self.nk, "BlockSet: k point {k:?} out of range");
        assert!(
            spin_block < b,
            "BlockSet: spin block {spin_block} out of range"
        );
        &self.items[k.0 * b + spin_block]
    }

    /// The mutable item of k point `k` and spin block `spin_block`.
    pub fn get_mut(&mut self, k: KPointIdx, spin_block: usize) -> &mut T {
        let b = self.layout.blocks_per_point();
        assert!(k.0 < self.nk, "BlockSet: k point {k:?} out of range");
        assert!(
            spin_block < b,
            "BlockSet: spin block {spin_block} out of range"
        );
        &mut self.items[k.0 * b + spin_block]
    }

    /// Every item, k-major.
    pub fn iter(&self) -> impl Iterator<Item = &T> {
        self.items.iter()
    }

    /// Every item, k-major.
    pub fn iter_mut(&mut self) -> impl Iterator<Item = &mut T> {
        self.items.iter_mut()
    }

    /// Blocks per k point of the layout.
    pub fn blocks_per_point(&self) -> usize {
        self.layout.blocks_per_point()
    }

    /// Every item, k-major, as a slice.
    pub fn as_slice(&self) -> &[T] {
        &self.items
    }

    /// Every item, k-major, as a mutable slice: the parallel loops of the
    /// driver cut it into disjoint chunks.
    pub fn as_mut_slice(&mut self) -> &mut [T] {
        &mut self.items
    }
}

/// Contour Green's functions of every k point.
pub type GreenSet = BlockSet<ContourGreen>;

impl GreenSet {
    /// Every function initialized to `v`; `sign` is the statistics.
    pub fn new(
        contour: &Contour,
        layout: SpinLayout,
        nk: usize,
        sign: Sign,
        v: Complex,
    ) -> GreenSet {
        GreenSet::from_fn(contour, layout, nk, |c, _, _| ContourGreen::new(c, sign, v))
    }

    /// Every function zero, fermionic.
    pub fn zeros(contour: &Contour, layout: SpinLayout, nk: usize) -> GreenSet {
        GreenSet::new(contour, layout, nk, Sign::Fermi, Complex::ZERO)
    }
}

/// Hamiltonians `h_k(t)` (or effective Hamiltonians) of every k point.
pub type HamiltonianSet = BlockSet<TimeFunction>;

impl HamiltonianSet {
    /// Every Hamiltonian initialized to `v`; the Matsubara slot included.
    pub fn new(contour: &Contour, layout: SpinLayout, nk: usize, v: Complex) -> HamiltonianSet {
        HamiltonianSet::from_fn(contour, layout, nk, |c, _, _| {
            TimeFunction::new(c.nt as usize, c.size1 as usize, c.size2 as usize, v)
        })
    }
}

/// Spin-orbital index of a real-space cluster,
/// `(site * n_orb + orb) * 2 + spin`.
pub const fn cluster_index(site: usize, orb: usize, n_orb: usize, spin: usize) -> usize {
    (site * n_orb + orb) * SPIN + spin
}

/// The layout of every k point: `Diagonal` iff all facts of `structure`
/// hold, `Dense` otherwise (PLAN.md section 2.1).
pub fn spin_layout(structure: &SpinStructure, n_orb: usize) -> SpinLayout {
    let SpinStructure {
        hamiltonian_diagonal,
        drive_diagonal,
        vertex_diagonal,
        initial_diagonal,
        self_energy_diagonal,
    } = *structure;
    if hamiltonian_diagonal
        && drive_diagonal
        && vertex_diagonal
        && initial_diagonal
        && self_energy_diagonal
    {
        SpinLayout::Diagonal { n_orb }
    } else {
        SpinLayout::Dense { n_orb }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The dense block is `2 n_orb` wide and places `2 * orb + spin`; the
    /// cluster index puts the site in front of the orbital.
    #[test]
    fn dense_layout_uses_the_spin_orbital_index() {
        let layout = SpinLayout::Dense { n_orb: 3 };
        assert_eq!(layout.block_size(), 6);
        assert_eq!(layout.blocks_per_point(), 1);
        assert_eq!(SpinLayout::dense_index(2, 1), 5);
        assert_eq!(SpinLayout::dense_index(0, 0), 0);
        assert_eq!(cluster_index(1, 0, 3, 0), 6);
        assert_eq!(cluster_index(0, 2, 3, 1), 5);
    }

    /// The per-spin layout stores one `n_orb x n_orb` function per spin
    /// channel and k point, spin 0 first.
    #[test]
    fn diagonal_layout_stores_one_block_per_spin() {
        let layout = SpinLayout::Diagonal { n_orb: 3 };
        assert_eq!(layout.block_size(), 3);
        assert_eq!(layout.blocks_per_point(), 2);
        let contour = Contour::new(10, 8, 1, 1, 1.0, 2.0);
        let set = GreenSet::zeros(&contour, layout, 4);
        assert_eq!(set.n_points(), 4);
        assert_eq!(set.iter().count(), 8);
        for k in 0..4 {
            for spin in 0..2 {
                let g = set.get(KPointIdx(k), spin);
                assert_eq!((g.size1, g.size2), (3, 3));
                assert_eq!((g.nt, g.ntau), (10, 8));
                assert_eq!(g.sign, Sign::Fermi);
            }
        }
        assert_eq!(
            set.get(KPointIdx(2), 1) as *const _,
            set.iter().nth(5).unwrap() as *const _
        );
    }

    /// The dense layout of the same grid stores one `6 x 6` function per
    /// k point, and the Hamiltonian set mirrors the block structure.
    #[test]
    fn dense_layout_stores_one_block_per_point() {
        let layout = SpinLayout::Dense { n_orb: 3 };
        let contour = Contour::new(10, 8, 1, 1, 1.0, 2.0);
        let set = GreenSet::zeros(&contour, layout, 4);
        assert_eq!(set.iter().count(), 4);
        let g = set.get(KPointIdx(3), 0);
        assert_eq!((g.size1, g.size2), (6, 6));
        assert_eq!((g.nt, g.ntau), (10, 8));

        let h = HamiltonianSet::new(&contour, layout, 2, Complex::ONE);
        assert_eq!(h.iter().count(), 2);
        let f = h.get(KPointIdx(1), 0);
        assert_eq!((f.size1, f.size2), (6, 6));
        assert_eq!(f.nt, 10);
        assert_eq!(f.block(7)[0], Complex::ONE);
    }

    /// The layout stays diagonal only while all five facts hold.
    #[test]
    fn spin_layout_requires_every_fact() {
        let all = SpinStructure {
            hamiltonian_diagonal: true,
            drive_diagonal: true,
            vertex_diagonal: true,
            initial_diagonal: true,
            self_energy_diagonal: true,
        };
        assert_eq!(spin_layout(&all, 2), SpinLayout::Diagonal { n_orb: 2 });
        let facts = [
            SpinStructure {
                hamiltonian_diagonal: false,
                ..all
            },
            SpinStructure {
                drive_diagonal: false,
                ..all
            },
            SpinStructure {
                vertex_diagonal: false,
                ..all
            },
            SpinStructure {
                initial_diagonal: false,
                ..all
            },
            SpinStructure {
                self_energy_diagonal: false,
                ..all
            },
        ];
        for structure in facts {
            assert_eq!(spin_layout(&structure, 2), SpinLayout::Dense { n_orb: 2 });
        }
        assert_eq!(
            spin_layout(&SpinStructure::default(), 1),
            SpinLayout::Dense { n_orb: 1 }
        );
    }

    /// Multi-indices round-trip, wrap into the grid, and the difference
    /// `k - q` is componentwise modulo the grid.
    #[test]
    fn momentum_grid_wraps_the_difference() {
        let grid = MomentumGrid::new(vec![4, 6]);
        assert_eq!(grid.len(), 24);
        assert!(!grid.is_empty());
        assert_eq!(grid.multi(KPointIdx(7)), vec![1, 1]);
        assert_eq!(grid.index(&[1, 1]), KPointIdx(7));
        assert_eq!(grid.index(&[4, 7]), KPointIdx(1));
        assert_eq!(grid.index(&[-1, 0]), KPointIdx(18));
        for flat in 0..24 {
            let k = KPointIdx(flat);
            assert_eq!(grid.index(&grid.multi(k)), k);
        }
        let k = grid.index(&[2, 3]);
        let q = grid.index(&[5, 1]).as_q();
        assert_eq!(grid.difference(k, q), grid.index(&[-3, 2]));
        assert_eq!(k.as_q().raw(), 2 * 6 + 3);
        assert_eq!(q.as_k(), grid.index(&[1, 1]));
    }

    /// Items are reached through the k point and the spin block, and the
    /// mutable access writes the same slot.
    #[test]
    fn block_set_access() {
        let contour = Contour::new(4, 4, 1, 1, 0.4, 1.0);
        let mut set = GreenSet::zeros(&contour, SpinLayout::Diagonal { n_orb: 1 }, 3);
        *set.get_mut(KPointIdx(2), 1)
            .mat_raw_block_mut(0)
            .first_mut()
            .unwrap() = Complex::new(7.0, 0.0);
        assert_eq!(
            set.get(KPointIdx(2), 1).mat_raw_block(0)[0],
            Complex::new(7.0, 0.0)
        );
        assert_eq!(set.get(KPointIdx(2), 0).mat_raw_block(0)[0], Complex::ZERO);
        assert_eq!(set.block_size(), 1);
        assert_eq!(set.layout(), SpinLayout::Diagonal { n_orb: 1 });
    }
}
