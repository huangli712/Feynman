//
// Project : QuYuan (曲院)
// File    : src/ed/jacobi.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the eigensolver of the exact-diagonalization module
//

//! Eigen-decomposition of a small real symmetric matrix by cyclic Jacobi
//! rotations, with no dependency beyond `std`.

/// Eigen-decomposition of the real symmetric `n x n` matrix `a` (row
/// major): the eigenvalues in ascending order and the orthonormal
/// eigenvectors as the columns of the returned `n x n` matrix (row major).
pub fn eigh_symmetric(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(a.len(), n * n, "eigh_symmetric: the matrix must be n x n");
    let mut m = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let norm: f64 = m.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-300);
    // cyclic sweeps: one rotation per off-diagonal element, until the
    // off-diagonal norm is at the round-off level
    for _sweep in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                let x = m[i * n + j].abs();
                off += x * x;
            }
        }
        if off.sqrt() <= 1e-15 * norm {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if m[p * n + q].abs() <= 1e-18 * norm {
                    continue;
                }
                let (app, aqq, apq) = (m[p * n + p], m[q * n + q], m[p * n + q]);
                let theta = 0.5 * (2.0 * apq).atan2(aqq - app);
                let (c, s) = (theta.cos(), theta.sin());
                for k in 0..n {
                    let (mkp, mkq) = (m[k * n + p], m[k * n + q]);
                    m[k * n + p] = c * mkp - s * mkq;
                    m[k * n + q] = s * mkp + c * mkq;
                }
                for k in 0..n {
                    let (mpk, mqk) = (m[p * n + k], m[q * n + k]);
                    m[p * n + k] = c * mpk - s * mqk;
                    m[q * n + k] = s * mpk + c * mqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[k * n + p], v[k * n + q]);
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| m[i * n + i].total_cmp(&m[j * n + j]));
    let mut values = vec![0.0; n];
    let mut vectors = vec![0.0; n * n];
    for (col, &i) in order.iter().enumerate() {
        values[col] = m[i * n + i];
        for r in 0..n {
            vectors[r * n + col] = v[r * n + i];
        }
    }
    (values, vectors)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pseudo-random number in `(-1, 1)` from a linear congruential state.
    fn random(state: &mut u64) -> f64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((*state >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 2.0
    }

    /// The eigenpairs reproduce the matrix (`A v = lambda v`), the
    /// eigenvectors are orthonormal and the eigenvalues ascend, for a
    /// pseudo-random symmetric matrix with degenerate entries.
    #[test]
    fn eigenpairs_reproduce_the_matrix() {
        let n = 6;
        let mut state = 5u64;
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in i..n {
                let x = random(&mut state);
                a[i * n + j] = x;
                a[j * n + i] = x;
            }
        }
        // a degenerate pair on the diagonal
        a[0] = 0.25;
        a[n + 1] = 0.25;
        let (values, vectors) = eigh_symmetric(&a, n);
        for k in 0..n {
            for i in 0..n {
                let mut av = 0.0;
                for j in 0..n {
                    av += a[i * n + j] * vectors[j * n + k];
                }
                let r = (av - values[k] * vectors[i * n + k]).abs();
                assert!(r < 1e-13, "A v = lambda v: {r:.3e}");
            }
        }
        for k in 0..n {
            for l in 0..n {
                let dot: f64 = (0..n)
                    .map(|i| vectors[i * n + k] * vectors[i * n + l])
                    .sum();
                assert!((dot - if k == l { 1.0 } else { 0.0 }).abs() < 1e-13);
            }
        }
        for w in values.windows(2) {
            assert!(w[0] <= w[1]);
        }
    }
}
