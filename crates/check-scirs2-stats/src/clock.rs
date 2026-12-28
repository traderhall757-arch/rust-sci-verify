//! An end for tests that never return.
//!
//! A mutant can make a loop of the fix run forever, and the mutation rule counts a mutant that times out as a
//! survivor. The mutation jobs therefore set `RSV_TEST_TIME_LIMIT_SECS`, a limit below the time that a mutant gets
//! (`docs/guardrails.md`), and a test process that lives longer ends with an error here. Ordinary runs set no limit.
//! The module has the name that sorts first, so that the clock starts before any other test can hang.

use std::io::Write;
use std::time::Duration;

/// Returns at once and leaves the clock running. The process ends before the limit when all tests return.
#[test]
fn the_tests_of_a_mutant_end() {
    let Ok(limit) = std::env::var("RSV_TEST_TIME_LIMIT_SECS") else {
        return;
    };
    let limit = Duration::from_secs(limit.parse().expect("a whole number of seconds"));
    std::thread::spawn(move || {
        std::thread::sleep(limit);
        // Straight to stderr: the test harness would keep `eprintln!` to itself.
        let _ = writeln!(
            std::io::stderr(),
            "a test runs for more than {limit:?}; stopping"
        );
        std::process::exit(1);
    });
}
