//! Runs independent work on several threads and returns the results in index order, so everything computed from them
//! (the determinism hash, the dump, the report) is bit-identical to a run on one thread. A case shares nothing with
//! another: the targets are functions of the input alone.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! `FS_VALIDATION_THREADS` sets the number of threads that compute at one time in the process, nested calls
//! included; the default is half the logical processors, so that the machine stays usable. wasm32-wasip1 has no
//! threads: there everything runs one after another.

use crate::case::Case;
use crate::targets::{self, Run};
use fs_thermo::density;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Every case's outcome, in case order.
pub fn run_all(cases: &[Case]) -> Vec<Run> {
    map(cases.len(), |i| {
        let before = density::fallbacks();
        let run = targets::run(&cases[i].target, &cases[i].input);
        let n = density::fallbacks() - before;
        with_fallbacks(run, n, cases[i].expects_density_fallback)
    })
}

/// A density replaced by the equation of state's is a failure, not a result, unless the case is about it (D173).
fn with_fallbacks(run: Run, n: usize, expected: bool) -> Run {
    match (n, expected) {
        (0, true) => Run::Failed("the case expects the density method to fail, and it did not".into()),
        (0, false) | (_, true) => run,
        (n, false) => Run::Failed(format!("the density method failed for {n} phase densities")),
    }
}

/// `[f(0), f(1), ..., f(n - 1)]`. The density fallbacks counted on other threads are added to this one's.
pub fn map<T: Send, F: Fn(usize) -> T + Sync>(n: usize, f: F) -> Vec<T> {
    let (here, elsewhere) = (std::thread::current().id(), AtomicUsize::new(0));
    let out = threads::map(n, |i| {
        let before = density::fallbacks();
        let v = f(i);
        if std::thread::current().id() != here {
            elsewhere.fetch_add(density::fallbacks() - before, Ordering::Relaxed);
        }
        v
    });
    density::add_fallbacks(elsewhere.into_inner());
    out
}

#[cfg(target_family = "wasm")]
mod threads {
    pub fn map<T, F: Fn(usize) -> T>(n: usize, f: F) -> Vec<T> {
        (0..n).map(f).collect()
    }
}

#[cfg(not(target_family = "wasm"))]
mod threads {
    use std::cell::Cell;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Condvar, Mutex, PoisonError};

    /// Threads computing now. It decides only when work runs, never a result.
    static BUSY: Mutex<usize> = Mutex::new(0);
    static FREED: Condvar = Condvar::new();

    thread_local! {
        /// Whether this thread is counted in `BUSY`.
        static COUNTED: Cell<bool> = const { Cell::new(false) };
    }

    fn threads() -> usize {
        std::env::var("FS_VALIDATION_THREADS")
            .ok()
            .and_then(|v| v.parse().ok())
            .filter(|&n: &usize| n > 0)
            .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get().div_ceil(2)))
    }

    fn enter(limit: usize) {
        let mut busy = BUSY.lock().unwrap_or_else(PoisonError::into_inner);
        while *busy >= limit {
            busy = FREED.wait(busy).unwrap_or_else(PoisonError::into_inner);
        }
        *busy += 1;
        COUNTED.set(true);
    }

    /// Whether the thread was counted.
    fn leave() -> bool {
        let was = COUNTED.replace(false);
        if was {
            *BUSY.lock().unwrap_or_else(PoisonError::into_inner) -= 1;
            FREED.notify_one();
        }
        was
    }

    /// Leaves when dropped, so also when the work panics.
    struct Turn;

    impl Drop for Turn {
        fn drop(&mut self) {
            leave();
        }
    }

    /// `[f(0), f(1), ..., f(n - 1)]`, on several threads. The last index starts first: the newest cases, at the end
    /// of the list, are the longest. `f` may call `map` itself: a thread that waits for its own nested work is not
    /// counted, so nested calls neither deadlock nor exceed the limit. A panic in `f` is raised again here.
    pub fn map<T: Send, F: Fn(usize) -> T + Sync>(n: usize, f: F) -> Vec<T> {
        let limit = threads();
        let next = AtomicUsize::new(0);
        let work = || {
            let mut done = Vec::new();
            loop {
                let k = next.fetch_add(1, Ordering::Relaxed);
                if k >= n {
                    return done;
                }
                let i = n - 1 - k;
                enter(limit);
                let _turn = Turn;
                done.push((i, f(i)));
            }
        };
        let nested = leave();
        let mut done: Vec<(usize, T)> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..limit.min(n)).map(|_| s.spawn(work)).collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
                .collect()
        });
        if nested {
            enter(limit);
        }
        done.sort_unstable_by_key(|&(i, _)| i);
        done.into_iter().map(|(_, r)| r).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::map;

    #[test]
    fn results_in_index_order_nested_too() {
        let v = map(50, |i| map(20, |j| i * 100 + j));
        assert_eq!(v.len(), 50);
        for (i, w) in v.iter().enumerate() {
            assert_eq!(*w, (0..20).map(|j| i * 100 + j).collect::<Vec<_>>());
        }
        assert!(map(0, |i| i).is_empty());
    }
}

#[cfg(test)]
mod fallback_tests {
    use super::*;

    /// Failures on worker threads, nested too, reach the thread that judges the case.
    #[test]
    fn density_fallbacks_are_counted_across_threads() {
        let before = density::fallbacks();
        map(5, |i| {
            density::add_fallbacks(1);
            map(i, |_| density::add_fallbacks(1));
        });
        assert_eq!(density::fallbacks() - before, 5 + 1 + 2 + 3 + 4);
    }

    #[test]
    fn a_density_fallback_fails_the_case() {
        let ran = || Run::Ran(crate::targets::Outputs::new());
        assert!(matches!(with_fallbacks(ran(), 0, false), Run::Ran(_)));
        assert!(matches!(with_fallbacks(ran(), 2, false), Run::Failed(m) if m.contains("2 phase densities")));
        assert!(matches!(with_fallbacks(ran(), 2, true), Run::Ran(_)));
        assert!(matches!(with_fallbacks(ran(), 0, true), Run::Failed(_)));
    }
}
