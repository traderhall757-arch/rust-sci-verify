# rust-sci-verify

Verification of Rust scientific-computing crates against independent references.

Every function we check is evaluated at thousands of points and compared with

- **mpmath** at 50 and 100 significant digits: the arbiter of the true value;
- **SciPy**: the practical reference most users compare against.

Each point is classified as *pass*, *crate wrong*, *SciPy wrong*, *both wrong*,
or *convention difference* (see [docs/conventions.md](docs/conventions.md)).
Confirmed bugs become reproducible reports in [`findings/`](findings/), and the
per-crate results are in [`reports/`](reports/).

## Status

See [docs/status.md](docs/status.md) for what is done and what is next, and
[docs/roadmap.md](docs/roadmap.md) for the plan.

39 crates are checked. For 24 of them there is a patch, described in
[fixes/README.md](fixes/README.md); none has been sent to its crate's authors.

| Crate | Report | Patch |
|---|---|---|
| anofox-statistics 0.10.1 | [report](reports/anofox-statistics-0.10.1.md) | [report with the patch](reports/anofox-statistics-fix-0.1.0.md) |
| apodize 1.0.0 | [report](reports/apodize-1.0.0.md) |  |
| biquad 0.6.0 | [report](reports/biquad-0.6.0.md) |  |
| butterworth 0.1.0 | [report](reports/butterworth-0.1.0.md) | [report with the patch](reports/butterworth-fix-0.1.0.md) |
| cdflib 0.4.4 | [report](reports/cdflib-0.4.4.md) | [report with the patch](reports/cdflib-fix-0.1.0.md) |
| find_peaks 0.1.5 | [report](reports/find_peaks-0.1.5.md) | [report with the patch](reports/find-peaks-fix-0.1.0.md) |
| gauss-quad 0.3.2 | [report](reports/gauss-quad-0.3.2.md) | [report with the patch](reports/gauss-quad-fix-0.1.0.md) |
| good_lp 1.16.0 | [report](reports/good_lp-1.16.0.md) |  |
| hilbert_transform 0.1.2 | [report](reports/hilbert_transform-0.1.2.md) |  |
| idsp 0.23.1 | [report](reports/idsp-0.23.1.md) |  |
| kendalls 1.0.0 | [report](reports/kendalls-1.0.0.md) |  |
| libm 0.2.16 | [report](reports/libm-0.2.16.md) |  |
| linregress 0.5.4 | [report](reports/linregress-0.5.4.md) | [report with the patch](reports/linregress-fix-0.1.0.md) |
| lsap 1.0.2 | [report](reports/lsap-1.0.2.md) | [report with the patch](reports/lsap-fix-0.1.0.md) |
| ndarray-conv 0.6.1 | [report](reports/ndarray-conv-0.6.1.md) |  |
| ndarray-interp 0.6.0 | [report](reports/ndarray-interp-0.6.0.md) | [report with the patch](reports/ndarray-interp-fix-0.1.0.md) |
| ndarray-stats 0.7.0 | [report](reports/ndarray-stats-0.7.0.md) | [report with the patch](reports/ndarray-stats-fix-0.1.0.md) |
| num-integer 0.1.47 | [report](reports/num-integer-0.1.47.md) |  |
| numeris 0.7.1 | [report](reports/numeris-0.7.1.md) | [report with the patch](reports/numeris-fix-0.1.0.md) |
| puruspe 0.4.4 | [report](reports/puruspe-0.4.4.md) | [report with the patch](reports/puruspe-fix-0.1.0.md) |
| quad-rs 0.7.0 | [report](reports/quad-rs-0.7.0.md) | [report with the patch](reports/quad-rs-fix-0.1.0.md) |
| quadrature 0.1.2 | [report](reports/quadrature-0.1.2.md) | [report with the patch](reports/quadrature-fix-0.1.0.md) |
| rubato 5.1.1 | [report](reports/rubato-5.1.1.md) |  |
| savgol-rs 0.1.0 | [report](reports/savgol-rs-0.1.0.md) |  |
| sci-rs 0.4.1 | [report](reports/sci-rs-0.4.1.md) | [report with the patch](reports/sci-rs-fix-0.1.0.md) |
| scirs2-integrate 0.6.6 | [report](reports/scirs2-integrate-0.6.6.md) | [report with the patch](reports/scirs2-integrate-fix-0.1.0.md) |
| scirs2-interpolate 0.6.6 | [report](reports/scirs2-interpolate-0.6.6.md) | [report with the patch](reports/scirs2-interpolate-fix-0.1.0.md) |
| scirs2-signal 0.6.6 | [report](reports/scirs2-signal-0.6.6.md) | [report with the patch](reports/scirs2-signal-fix-0.1.0.md) |
| scirs2-special 0.6.6 | [report](reports/scirs2-special-0.6.6.md) | [report with the patch](reports/scirs2-special-fix-0.1.0.md), [scirs2-core's gamma functions with theirs](reports/scirs2-core-fix-0.1.0.md) |
| scirs2-stats 0.6.6 | [report](reports/scirs2-stats-0.6.6.md) | [report with the patch](reports/scirs2-stats-fix-0.1.0.md) |
| spec_math 0.1.6 | [report](reports/spec_math-0.1.6.md) |  |
| special 0.14.2 | [report](reports/special-0.14.2.md) | [report with the patch](reports/special-fix-0.1.0.md) |
| splinify 0.2.2 | [report](reports/splinify-0.2.2.md) |  |
| statrs 0.19.1 | [report](reports/statrs-0.19.1.md) | [report with the patch](reports/statrs-fix-0.1.0.md) |
| statskit 0.4.0 | [report](reports/statskit-0.4.0.md) |  |
| u-numflow 0.17.0 | [report](reports/u-numflow-0.17.0.md) | [report with the patch](reports/u-numflow-fix-0.1.0.md) |
| welch-sde 0.1.0 | [report](reports/welch-sde-0.1.0.md) | [report with the patch](reports/welch-sde-fix-0.1.0.md) |
| windowfunctions 0.1.1 | [report](reports/windowfunctions-0.1.1.md) | [report with the patch](reports/windowfunctions-fix-0.1.0.md) |
| xsf 0.8.0 | [report](reports/xsf-0.8.0.md) |  |

## Running it

```sh
cargo test                                   # uses committed reference data; no Python needed
cd reference && uv sync && uv run python -m rsv_reference   # regenerate the data
cargo test --manifest-path crates/check-splinify/Cargo.toml   # splinify only: needs gfortran
```

The data format is described in [docs/data-format.md](docs/data-format.md).

## AI disclosure

The code, data generators and documentation in this repository are written by
Claude (an AI model by Anthropic) working under the direction of the project
owner. Claude merges its own pull requests once every check passes. Findings are reported to upstream
projects only with the owner's explicit approval for each report, and those
reports disclose AI assistance.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option. Unless you explicitly state
otherwise, any contribution intentionally submitted for inclusion in this work
shall be dual licensed as above, without any additional terms or conditions.
