# 329: scirs2-signal RootMUSIC and TlsESPRIT give wrong directions

- **Crate / version:** scirs2-signal 0.6.6 (`beamforming::RootMUSIC` and `beamforming::TlsESPRIT`; the eigenvalues of `MUSICEstimator`)
- **Severity:** high (silently wrong: 48.6 degrees for a source at 15)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** `RootMUSIC`: every input, at best the sign is wrong. `TlsESPRIT`: two sources or more. `MUSICEstimator`: `eigenvalues` where two of them are within 1e-8, as all those of white noise in an exact covariance matrix.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::numeric::Complex64;
use scirs2_signal::beamforming::{MUSICConfig, MUSICEstimator, RootMUSIC, TlsESPRIT};
use std::f64::consts::PI;
/// The covariance of sources (degrees, power) at m sensors half a wavelength apart, with white noise
fn covariance(m: usize, sources: &[(f64, f64)], noise: f64) -> Vec<Vec<Complex64>> {
    let at = |i: usize, j: usize| {
        let turn = |t: f64| PI * (j as f64 - i as f64) * t.to_radians().sin();
        let sum: Complex64 = sources.iter().map(|&(t, p)| Complex64::from_polar(p, turn(t))).sum();
        sum + if i == j { noise } else { 0.0 }
    };
    (0..m).map(|i| (0..m).map(|j| at(i, j)).collect()).collect()
}
fn main() {
    let degrees = |v: Vec<f64>| v.iter().map(|x| format!("{:.3}", x.to_degrees())).collect::<Vec<_>>();
    for sources in [vec![(15.0, 1.0)], vec![(-20.0, 1.0), (25.0, 2.0)]] {
        let (r, d) = (covariance(8, &sources, 0.1), sources.len());
        let root = RootMUSIC::new(8, d, 0.5).unwrap().estimate_from_covariance(&r).unwrap();
        let tls = TlsESPRIT::new(8, d, 0.5).unwrap().estimate_from_covariance(&r).unwrap();
        println!("{sources:?}: root-MUSIC {:?}, TLS-ESPRIT {:?}", degrees(root.doa_estimates), degrees(tls.doa_estimates));
        let config = MUSICConfig { n_sources: d, ..Default::default() };
        let music = MUSICEstimator::new(8, config).unwrap().estimate_from_covariance(&r).unwrap();
        println!("eigenvalues {:.3?}", music.eigenvalues);
    }
}
```

Output:

```text
[(15.0, 1.0)]: root-MUSIC ["48.644"], TLS-ESPRIT ["15.000"]
eigenvalues [8.100, 0.100, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000]
[(-20.0, 1.0), (25.0, 2.0)]: root-MUSIC ["32.861", "-32.836"], TLS-ESPRIT ["-35.448", "-0.000"]
eigenvalues [16.110, 8.090, 0.100, 0.000, 0.000, 0.000, 0.000, 0.000]
```

## Expected

| Sources | Function | Crate | True |
|---|---|---|---|
| 15 degrees | `RootMUSIC` | 48.644 | 15 |
| -20, 25 | `RootMUSIC` | 32.861, -32.836 | -20, 25 |
| -20, 25 | `TlsESPRIT` | -35.448, 0 | -20, 25 |
| the noise's eigenvalues | `MUSICEstimator` | 0.1 once, 0 for the others | 0.1 for all |

SciPy has no such function; `numpy.linalg.eigh` and `numpy.roots` give the true values.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150, second pull request): eigenvectors by Jacobi's method for Hermitian matrices (Forsythe and Henrici 1960), all of them and orthonormal; roots by Aberth's method (1973); one root of each pair z, 1 / conj(z), as in the method's paper (A. J. Barabell, ICASSP 1983); and the sign that goes with the steering vector exp(-2 pi i d k sin(theta)) that the
other estimators of the crate use. The release is wrong at all 18 points of the new dataset `root_music`, the fix at none. `TlsESPRIT` and `MUSICEstimator` are checked by unit tests in the patch.

Off-grid (scratch scan, seed 15101): 120 random covariance matrices of 200 snapshots, 3 to 8 sensors, 1 to 3 sources: the release wrong at all, the fix at none (worst 3.9e-17 of the scale).

## Notes

- Root cause (`src/beamforming/music.rs`): `hermitian_eig_flat` skips eigenvalues that are within 1e-8 of the last one and fills up with unit vectors; the QR iteration for the roots has no shifts and looks for its own end in the wrong elements; the angle has the wrong sign. The unit test accepts either sign and 10 degrees. `src/beamforming/esprit.rs` has a copy of the first.
- One expected value of an upstream unit test is stricter now: the sign counts, and 0.5 degrees instead of 10.
- Arbiter route (checklist step 2): `test_root_music_matches_the_projector_route`, and `test_root_music_finds_the_sources_of_an_exact_covariance`.
