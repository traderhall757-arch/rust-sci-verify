use harness::{Check, Outcome, finish};

#[test]
fn libm_matches_reference() {
    let results = [
        Check {
            function: "libm::erf",
            dataset: "erf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(libm::erf(p.scalar("x")))),
        Check {
            function: "libm::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(libm::erfc(p.scalar("x")))),
        Check {
            function: "libm::j0",
            dataset: "j0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(libm::j0(p.scalar("x")))),
        Check {
            function: "libm::j0",
            dataset: "j0_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(libm::j0(p.scalar("x")))),
        Check {
            function: "libm::j1",
            dataset: "j1",
            expected: &[],
        }
        .run(|p| Outcome::scalar(libm::j1(p.scalar("x")))),
        Check {
            function: "libm::j1",
            dataset: "j1_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(libm::j1(p.scalar("x")))),
    ];
    finish("libm", &results);
}
