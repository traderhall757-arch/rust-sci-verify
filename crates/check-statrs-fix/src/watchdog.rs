//! A guard against calls that never return.
//!
//! A change to the fix can make a loop run forever (a digamma recurrence
//! that never reaches its cut-off, a Mann-Whitney enumeration of all
//! C(40, 20) rank sets). Without a guard such a change hangs the test
//! instead of failing it, and the mutation tests count a hang as a mutant
//! that survived. The watchdog ends the test process with an error as soon
//! as one call has run for longer than [`CALL_LIMIT`].
//!
//! A change can also make many calls slow without any one passing the limit
//! (the enumeration of C(n, k) rank sets for samples of 7 and 30). For that
//! the mutation job sets [`TOTAL_LIMIT_VAR`] to a time limit for each whole
//! test, below the time cargo-mutants allows a mutant: a test that runs
//! longer ends the process with an error too. Ordinary runs set no total
//! limit, since unoptimized and coverage builds are many times slower.

use std::io::{self, Write};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread;
use std::time::{Duration, Instant};

/// The longest a single call may run. Every reference point returns in
/// milliseconds; the statrs checks give a point 5 s as well.
pub(crate) const CALL_LIMIT: Duration = Duration::from_secs(5);

/// The environment variable that sets a time limit in whole seconds for each
/// test that uses a watchdog; unset, there is none.
pub(crate) const TOTAL_LIMIT_VAR: &str = "RSV_TEST_TIME_LIMIT_SECS";

/// The time limit for a whole test, from [`TOTAL_LIMIT_VAR`].
fn total_limit() -> Option<Duration> {
    let secs = std::env::var(TOTAL_LIMIT_VAR).ok()?;
    let secs = secs
        .parse()
        .unwrap_or_else(|_| panic!("{TOTAL_LIMIT_VAR}={secs}: not a whole number"));
    Some(Duration::from_secs(secs))
}

/// Ends the test process with `message` on stderr.
fn stop(message: &str) -> ! {
    // Straight to stderr: the test harness would capture `eprintln!` and
    // never show it, as the process exits.
    let _ = io::stderr().write_all(format!("{message}; stopping\n").as_bytes());
    std::process::exit(1);
}

/// Watches the calls made through [`Watchdog::time`].
pub(crate) struct Watchdog {
    /// When the call under way started; `None` between calls.
    started: Arc<Mutex<Option<Instant>>>,
}

impl Watchdog {
    /// Starts a watchdog for the test `name`. It stops when dropped.
    pub(crate) fn start(name: &'static str) -> Self {
        let started = Arc::new(Mutex::new(None::<Instant>));
        let watched = Arc::clone(&started);
        let total = total_limit();
        let begun = Instant::now();
        thread::spawn(move || {
            // The watchdog's own handle is the only other one.
            while Arc::strong_count(&watched) > 1 {
                thread::sleep(Duration::from_millis(100));
                let call = *watched.lock().unwrap_or_else(PoisonError::into_inner);
                if call.is_some_and(|t| t.elapsed() > CALL_LIMIT) {
                    stop(&format!(
                        "{name}: a call has run for more than {CALL_LIMIT:?}"
                    ));
                }
                if let Some(limit) = total.filter(|&limit| begun.elapsed() > limit) {
                    stop(&format!("{name}: the test has run for more than {limit:?}"));
                }
            }
        });
        Self { started }
    }

    /// Runs `f` as one watched call.
    pub(crate) fn time<T>(&self, f: impl FnOnce() -> T) -> T {
        /// Marks the call as over, also when `f` panics.
        struct Over<'a>(&'a Mutex<Option<Instant>>);
        impl Drop for Over<'_> {
            fn drop(&mut self) {
                *self.0.lock().unwrap_or_else(PoisonError::into_inner) = None;
            }
        }
        *self.started.lock().unwrap_or_else(PoisonError::into_inner) = Some(Instant::now());
        let _over = Over(&self.started);
        f()
    }
}
