//
// Project : QuYuan (曲院)
// File    : src/output/components.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : selected components of a GreenSet as text
//

//!
//! Selected components of a `GreenSet`: the block of a `(k, spin)` in the
//! text format of the library (`Display` and `FromStr` of
//! `ContourGreen`, bit for bit), written atomically and read back, and
//! the four components of one element `(i, j)` of the block as plain
//! tables over the stored triangles (`tau Re Im` for the Matsubara
//! component, `t t' Re Im` for the retarded and the lesser one, `t tau
//! Re Im` for the left-mixing one). A selection out of range panics.
//!
//! *Remarks* : *Times*
//!
//! `tau_m = m beta / ntau` and `t_n = n tmax / nt`, the grid of the
//! contour of the block.
//!

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::str::FromStr;

use kadanoffbaym::io::IoError;
use kadanoffbaym::types::ContourGreen;

use crate::greens::{GreenSet, KPointIdx};
use crate::output::WriteError;

use crate::output::{write_table, write_text};

/// Failure of [`read_block`].
#[derive(Debug)]
pub enum ReadError {
    /// I/O failure on `path`.
    Io {
        /// File the failure happened on.
        path: PathBuf,

        /// Underlying error.
        source: io::Error,
    },

    /// The text is not the text format of the library.
    Parse {
        /// File the text was read from.
        path: PathBuf,

        /// The parse error with its line.
        source: IoError,
    },
}

impl Display for ReadError {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            ReadError::Io { path, source } => write!(f, "{}: {source}", path.display()),
            ReadError::Parse { path, source } => {
                write!(f, "{}: {source}", path.display())
            }
        }
    }
}

impl Error for ReadError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            ReadError::Io { source, .. } => Some(source),
            ReadError::Parse { source, .. } => Some(source),
        }
    }
}

/// One element `(i, j)` of the block of a `(k, spin)`; an index out of
/// range panics.
pub struct Element<'a> {
    /// The block.
    g: &'a ContourGreen,

    /// Row of the element.
    i: usize,

    /// Column of the element.
    j: usize,

    /// The real-time step `tmax / nt`.
    dt: f64,

    /// The imaginary-time step `beta / ntau`.
    dtau: f64,
}

impl<'a> Element<'a> {
    /// The element `(i, j)` of the block of the k point `k` and the spin
    /// block `spin`, on a grid with the steps `dt` and `dtau`.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        g: &'a GreenSet,
        k: usize,
        spin: usize,
        i: usize,
        j: usize,
        dt: f64,
        dtau: f64,
    ) -> Element<'a> {
        let b = block(g, k, spin);
        let d = b.size1;
        assert!(
            i < d && j < b.size2,
            "Element: ({i}, {j}) out of range for a {d} x {} block",
            b.size2
        );
        Element {
            g: b,
            i,
            j,
            dt,
            dtau,
        }
    }

    /// The Matsubara component `G^M_ij(tau_m)`: rows `(tau, Re, Im)`.
    pub fn matsubara(&self) -> Vec<[f64; 3]> {
        let d = self.g.size1;
        (0..=self.g.ntau)
            .map(|m| {
                let z = self.g.mat.block(m)[self.i * d + self.j];
                [m as f64 * self.dtau, z.re, z.im]
            })
            .collect()
    }

    /// The retarded component `G^R_ij(t, t')` over the stored triangle
    /// `t >= t'`: rows `(t, t', Re, Im)`.
    pub fn retarded(&self) -> Vec<[f64; 4]> {
        let d = self.g.size1;
        let mut rows = Vec::new();
        for t in 0..=self.g.nt {
            for m in 0..=t {
                let z = self.g.ret.block(self.g.ret.idx(t as i64, m as i64))[self.i * d + self.j];
                rows.push([t as f64 * self.dt, m as f64 * self.dt, z.re, z.im]);
            }
        }
        rows
    }

    /// The lesser component `G^<_ij(t, t')` over the stored triangle
    /// `t' <= t`: rows `(t, t', Re, Im)`.
    pub fn lesser(&self) -> Vec<[f64; 4]> {
        let d = self.g.size1;
        let mut rows = Vec::new();
        for t in 0..=self.g.nt {
            for m in 0..=t {
                let z = self.g.less.block(self.g.less.idx(m as i64, t as i64))[self.i * d + self.j];
                rows.push([t as f64 * self.dt, m as f64 * self.dt, z.re, z.im]);
            }
        }
        rows
    }

    /// The left-mixing component `G^lmix_ij(t, tau_m)`: rows
    /// `(t, tau, Re, Im)`.
    pub fn lmix(&self) -> Vec<[f64; 4]> {
        let d = self.g.size1;
        let mut rows = Vec::new();
        for t in 0..=self.g.nt {
            for m in 0..=self.g.ntau {
                let z = self.g.lmix.block(self.g.lmix.idx(t as i64, m as i64))[self.i * d + self.j];
                rows.push([t as f64 * self.dt, m as f64 * self.dtau, z.re, z.im]);
            }
        }
        rows
    }

    /// Writes the four components as tables `<prefix>_mat.dat`,
    /// `<prefix>_ret.dat`, `<prefix>_less.dat` and `<prefix>_lmix.dat`.
    pub fn write(&self, prefix: &Path) -> Result<(), WriteError> {
        let with = |suffix: &str| {
            let mut name = prefix.file_name().unwrap_or_default().to_os_string();
            name.push(suffix);
            prefix.with_file_name(name)
        };
        write_table(&with("_mat.dat"), &["tau", "Re", "Im"], &self.matsubara())?;
        write_table(
            &with("_ret.dat"),
            &["t", "tp", "Re", "Im"],
            &self.retarded(),
        )?;
        write_table(&with("_less.dat"), &["t", "tp", "Re", "Im"], &self.lesser())?;
        write_table(&with("_lmix.dat"), &["t", "tau", "Re", "Im"], &self.lmix())
    }
}

/// The block of the k point `k` and the spin block `spin` of `g`; an
/// index out of range panics.
pub fn block(g: &GreenSet, k: usize, spin: usize) -> &ContourGreen {
    g.get(KPointIdx(k), spin)
}

/// The block as text, the text format of the library.
pub fn block_text(g: &GreenSet, k: usize, spin: usize) -> String {
    block(g, k, spin).to_string()
}

/// Writes the block atomically in the text format of the library.
pub fn write_block(g: &GreenSet, k: usize, spin: usize, path: &Path) -> Result<(), WriteError> {
    write_text(path, &block_text(g, k, spin))
}

/// Reads a block written by [`write_block`].
pub fn read_block(path: &Path) -> Result<ContourGreen, ReadError> {
    let text = fs::read_to_string(path).map_err(|source| ReadError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    ContourGreen::from_str(&text).map_err(|source| ReadError::Parse {
        path: path.to_path_buf(),
        source,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::env;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::linalg::DenseMat;
    use kadanoffbaym::types::Contour;

    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::greens::SpinLayout;

    /// A free two-orbital block set on a small contour, three k points.
    fn sample() -> GreenSet {
        let contour = Contour::new(4, 16, 4, 4, 0.2, 5.0);
        let layout = SpinLayout::Diagonal { n_orb: 2 };
        let mut g = GreenSet::zeros(&contour, layout, 3);
        let mut h0 = DenseMat::zeros(2);
        h0.set(0, 0, Complex::new(-1.0, 0.0));
        h0.set(1, 1, Complex::new(0.3, 0.0));
        h0.set(0, 1, Complex::new(0.2, 0.1));
        h0.set(1, 0, Complex::new(0.2, -0.1));
        for k in 0..3 {
            for s in 0..2 {
                from_ham(g.get_mut(KPointIdx(k), s), 0.1, &h0, 5.0, 0.05);
            }
        }
        g
    }

    /// A fresh directory under the system temp dir.
    fn scratch(name: &str) -> PathBuf {
        let dir = env::temp_dir().join(format!("feynman-components-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// Case L3: the block round-trips bit for bit.
    #[test]
    fn block_round_trips_bit_for_bit() {
        let g = sample();
        let dir = scratch("block");
        let path = dir.join("block_k1_s0.dat");
        write_block(&g, 1, 0, &path).unwrap();
        let back = read_block(&path).unwrap();
        assert_eq!(back_text(&back), block_text(&g, 1, 0));
        let _ = fs::remove_dir_all(&dir);
    }

    fn back_text(g: &ContourGreen) -> String {
        g.to_string()
    }

    /// Case L3: the text format of the library round-trips in memory.
    #[test]
    fn text_round_trips() {
        let g = sample();
        let text = block_text(&g, 2, 1);
        let back = ContourGreen::from_str(&text).unwrap();
        assert_eq!(back.to_string(), text);
    }

    /// Case L3: a selection out of range panics.
    #[test]
    #[should_panic(expected = "out of range")]
    fn k_out_of_range_panics() {
        let g = sample();
        let _ = block(&g, 3, 0);
    }

    /// Case L3: a spin block out of range panics.
    #[test]
    #[should_panic(expected = "out of range")]
    fn spin_out_of_range_panics() {
        let g = sample();
        let _ = block(&g, 0, 2);
    }

    /// Case L3: an element out of range panics.
    #[test]
    #[should_panic(expected = "out of range")]
    fn element_out_of_range_panics() {
        let g = sample();
        let _ = Element::new(&g, 0, 0, 0, 2, 0.05, 5.0 / 16.0);
    }

    /// The element tables carry the stored values at the grid times.
    #[test]
    fn element_tables_match_the_storage() {
        let g = sample();
        let e = Element::new(&g, 1, 0, 1, 0, 0.05, 5.0 / 16.0);
        let d = 2;
        let rows = e.matsubara();
        assert_eq!(rows.len(), 17);
        for (m, row) in rows.iter().enumerate() {
            let z = g.get(KPointIdx(1), 0).mat.block(m)[d];
            assert_eq!(row[0], m as f64 * 5.0 / 16.0);
            assert_eq!(row[1], z.re);
            assert_eq!(row[2], z.im);
        }
        let rows = e.retarded();
        assert_eq!(rows.len(), 15);
        let (t, m) = (3usize, 1usize);
        let z = g
            .get(KPointIdx(1), 0)
            .ret
            .block(g.get(KPointIdx(1), 0).ret.idx(t as i64, m as i64))[d];
        let row = rows[t * (t + 1) / 2 + m];
        assert_eq!((row[1], row[2], row[3]), (m as f64 * 0.05, z.re, z.im));
        let rows = e.lesser();
        let z = g
            .get(KPointIdx(1), 0)
            .less
            .block(g.get(KPointIdx(1), 0).less.idx(m as i64, t as i64))[d];
        let row = rows[t * (t + 1) / 2 + m];
        assert_eq!((row[2], row[3]), (z.re, z.im));
        let rows = e.lmix();
        assert_eq!(rows.len(), 5 * 17);
        let z = g
            .get(KPointIdx(1), 0)
            .lmix
            .block(g.get(KPointIdx(1), 0).lmix.idx(t as i64, 8))[d];
        let row = rows[t * 17 + 8];
        assert_eq!(
            (row[0], row[1], row[2], row[3]),
            (t as f64 * 0.05, 8.0 * 5.0 / 16.0, z.re, z.im)
        );
        // the element tables are written as four tables
        let dir = scratch("element");
        e.write(&dir.join("g")).unwrap();
        for suffix in ["_mat.dat", "_ret.dat", "_less.dat", "_lmix.dat"] {
            assert!(dir.join(format!("g{suffix}")).is_file());
        }
        let _ = fs::remove_dir_all(&dir);
        let _ = MATSUBARA;
    }
}
