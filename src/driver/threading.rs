//
// Project : QuYuan (曲院)
// File    : src/driver/threading.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the chunked parallel loop over the blocks of a set
//

//!
//! The parallel loop of the momentum-space runs (PLAN.md, P10): the
//! blocks of a `BlockSet`, or the k points an approximation writes, are
//! cut into contiguous chunks, one per thread, and every thread works on
//! its own chunk with its own workspace (`std::thread::scope`). A single
//! chunk runs inline, so the real-space cluster (one k point) and
//! `threads = 1` never spawn a thread. Every sum over the blocks is taken
//! block by block inside the chunk that owns the result, never across the
//! chunks, so the numbers do not depend on how the chunks are cut.
//!
//! *Remarks* : *Synchronization*
//!
//! Within a corrector iteration the driver evaluates the self-energy of
//! every k point from one snapshot of `G` (the approximation writes the
//! instantaneous fields and the bubbles of all k points before it solves
//! its auxiliary quantities, and `Sigma` of all k points before the
//! driver returns), and updates `G` only afterwards: the parallel loops
//! below never read a block another loop of the same phase writes.
//!

use std::ops::Range;
use std::sync::Mutex;

/// Number of chunks: at most `threads`, at most one per item, at least
/// one.
pub fn n_chunks(threads: usize, len: usize) -> usize {
    threads.max(1).min(len.max(1))
}

/// The contiguous chunks of `0..len`: the first `len mod n` carry one
/// item more.
pub fn chunks(threads: usize, len: usize) -> Vec<Range<usize>> {
    let n = n_chunks(threads, len);
    let (size, more) = (len / n, len % n);
    let mut start = 0;
    (0..n)
        .map(|i| {
            let s = size + usize::from(i < more);
            let r = start..start + s;
            start += s;
            r
        })
        .collect()
}

/// Runs `f(start, chunk, workspace)` for every chunk on a thread per
/// chunk: `chunk` is the disjoint part of `states` that starts at the
/// block `start`, and `workspace` is the item of `workspaces` of the
/// chunk (one per chunk, at least as many as `chunks(threads, len)`);
/// a single chunk runs inline.
pub fn for_chunks_with<T: Send, W: Send>(
    threads: usize,
    states: &mut [T],
    workspaces: &mut [W],
    f: impl Fn(usize, &mut [T], &mut W) + Sync + Send,
) {
    let ranges = chunks(threads, states.len());
    assert!(
        workspaces.len() >= ranges.len(),
        "for_chunks_with: one workspace per chunk"
    );
    let workspaces = &mut workspaces[..ranges.len()];
    if ranges.len() == 1 {
        f(0, states, &mut workspaces[0]);
        return;
    }
    let f = &f;
    let mut rest = states;
    let mut workspaces = workspaces.chunks_mut(1);
    std::thread::scope(|s| {
        for range in &ranges {
            let (chunk, tail) = rest.split_at_mut(range.len());
            rest = tail;
            let w = &mut workspaces.next().expect("one workspace per chunk")[0];
            let start = range.start;
            s.spawn(move || f(start, chunk, w));
        }
    });
}

/// `for_chunks_with` whose work may fail: `f` returns the failure of its
/// chunk, and the failure of the first chunk in the order of the blocks
/// is returned once every chunk has run (the other chunks are not
/// interrupted); a single chunk runs inline.
pub fn try_for_chunks_with<T: Send, W: Send, E: Send>(
    threads: usize,
    states: &mut [T],
    workspaces: &mut [W],
    f: impl Fn(usize, &mut [T], &mut W) -> Result<(), E> + Sync + Send,
) -> Result<(), E> {
    let failure = Mutex::new(None);
    for_chunks_with(threads, states, workspaces, |start, chunk, workspace| {
        if let Err(err) = f(start, chunk, workspace) {
            let mut first = failure.lock().unwrap();
            if first.as_ref().is_none_or(|(s, _)| start < *s) {
                *first = Some((start, err));
            }
        }
    });
    match failure.into_inner().unwrap() {
        Some((_, err)) => Err(err),
        None => Ok(()),
    }
}

/// Runs `f(start, chunk, ws)` for every chunk on a thread per chunk,
/// where `ws` is the part of `workspaces` of the chunk: one workspace
/// per item of `states` (the two slices have the same length); a single
/// chunk runs inline.
pub fn for_chunks_zip<T: Send, W: Send>(
    threads: usize,
    states: &mut [T],
    workspaces: &mut [W],
    f: impl Fn(usize, &mut [T], &mut [W]) + Sync + Send,
) {
    assert_eq!(
        states.len(),
        workspaces.len(),
        "for_chunks_zip: one workspace per item"
    );
    let ranges = chunks(threads, states.len());
    if ranges.len() == 1 {
        f(0, states, workspaces);
        return;
    }
    let f = &f;
    let (mut rest, mut rest_w) = (states, workspaces);
    std::thread::scope(|s| {
        for range in &ranges {
            let (chunk, tail) = rest.split_at_mut(range.len());
            rest = tail;
            let (ws, tail_w) = rest_w.split_at_mut(range.len());
            rest_w = tail_w;
            let start = range.start;
            s.spawn(move || f(start, chunk, ws));
        }
    });
}

/// Runs `f(start, chunk)` for every chunk of `states` on a thread per
/// chunk, without a workspace; a single chunk runs inline.
pub fn for_chunks<T: Send>(
    threads: usize,
    states: &mut [T],
    f: impl Fn(usize, &mut [T]) + Sync + Send,
) {
    let mut workspaces = vec![(); n_chunks(threads, states.len())];
    for_chunks_with(threads, states, &mut workspaces, |start, chunk, _| {
        f(start, chunk)
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::collections::HashSet;
    use std::sync::Mutex;

    /// The chunks cover `0..len` without overlap, in order, with sizes
    /// differing by one at most.
    #[test]
    fn chunks_partition() {
        for (threads, len) in [(1, 1), (1, 7), (4, 7), (4, 4), (4, 3), (4, 1), (8, 0)] {
            let ranges = chunks(threads, len);
            assert_eq!(ranges.len(), n_chunks(threads, len));
            let mut next = 0;
            for r in &ranges {
                assert_eq!(r.start, next);
                assert!(r.len() >= len / ranges.len());
                next = r.end;
            }
            assert_eq!(next, len);
        }
        assert_eq!(chunks(4, 11), [0..3, 3..6, 6..9, 9..11]);
    }

    /// Every item is written once, by the workspace of its chunk, and
    /// the start index is the first item of the chunk.
    #[test]
    fn for_chunks_with_covers_every_item_once() {
        let len = 23;
        for threads in [1, 2, 4] {
            let mut states = vec![0usize; len];
            let mut workspaces: Vec<Vec<usize>> =
                (0..n_chunks(threads, len)).map(|i| vec![i]).collect();
            for_chunks_with(threads, &mut states, &mut workspaces, |start, chunk, w| {
                for (offset, x) in chunk.iter_mut().enumerate() {
                    *x = w[0] + 1;
                    w.push(start + offset);
                }
            });
            let mut all = HashSet::new();
            for (i, w) in workspaces.iter().enumerate() {
                assert_eq!(w[0], i);
                for &x in &w[1..] {
                    assert!(all.insert(x), "{x} written twice");
                }
            }
            assert_eq!(all.len(), len);
            for (i, &x) in states.iter().enumerate() {
                let owner = chunks(threads, len)
                    .iter()
                    .position(|r| r.contains(&i))
                    .unwrap();
                assert_eq!(x, owner + 1);
            }
        }
    }

    /// The fallible loop returns the failure of the first chunk in the
    /// order of the blocks and runs every chunk.
    #[test]
    fn try_for_chunks_with_returns_the_first_failure() {
        let len = 12;
        for threads in [1, 3, 4] {
            for fail_from in [0, 5, 9, len] {
                let mut states = vec![0usize; len];
                let mut workspaces = vec![(); n_chunks(threads, len)];
                let result = try_for_chunks_with(
                    threads,
                    &mut states,
                    &mut workspaces,
                    |start, chunk, _| {
                        for (offset, x) in chunk.iter_mut().enumerate() {
                            *x = start + offset + 1;
                        }
                        if start >= fail_from {
                            Err(start)
                        } else {
                            Ok(())
                        }
                    },
                );
                // every chunk ran, and the failure is the first failing chunk
                assert_eq!(
                    states,
                    (1..=len).collect::<Vec<_>>(),
                    "threads {threads}, fail from {fail_from}"
                );
                let expected = chunks(threads, len)
                    .iter()
                    .find(|r| r.start >= fail_from)
                    .map(|r| r.start);
                assert_eq!(
                    result.err(),
                    expected,
                    "threads {threads}, fail from {fail_from}"
                );
            }
        }
    }

    /// The loop without a workspace sees every item once, in its chunk.
    #[test]
    fn for_chunks_covers_every_item() {
        let len = 10;
        let seen = Mutex::new(Vec::new());
        let mut states = vec![(); len];
        for_chunks(3, &mut states, |start, chunk| {
            for offset in 0..chunk.len() {
                seen.lock().unwrap().push(start + offset);
            }
        });
        let mut seen = seen.into_inner().unwrap();
        seen.sort_unstable();
        assert_eq!(seen, (0..len).collect::<Vec<_>>());
    }
}
