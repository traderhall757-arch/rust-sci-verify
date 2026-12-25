# 276: statskit wilcoxon and mann_whitney take values closer than 1e-15 as equal

- **Crate / version:** statskit 0.4.0 (`stats::wilcoxon`, `stats::mann_whitney`)
- **Severity:** high (silently wrong: p = 1 where it is 0.016)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** data whose values lie closer together than 1e-15, for example capacitances of about a femtofarad, in farads. `wilcoxon` drops differences of 1e-15 or less; both functions take
  values within 1e-15 of each other as ties. With values of 1e-13 to 1e-12 in size, one sample in six is affected. Data of ordinary sizes are not.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statskit@=0.4.0
use statskit::{mann_whitney, wilcoxon};

fn main() {
    // The same samples in other units: the tests depend on the order only.
    let d = [3.0, -1.0, 4.0, 5.0, 2.0, 7.0, 6.0, 8.0];
    let (x, y) = ([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [7.0, 8.0, 9.0, 10.0, 11.0, 12.0]);
    for unit in [1.0, 1e-15, 1e-16] {
        let by = |v: &[f64]| v.iter().map(|a| a * unit).collect::<Vec<_>>();
        let w = wilcoxon(&by(&d), &[0.0; 8], 0.05);
        let u = mann_whitney(&by(&x), &by(&y), 0.05);
        println!("unit {unit:e}: W = {:?}, p = {:?}; U = {:?}, p = {:?}", w.statistic, w.p_value, u.statistic, u.p_value);
    }
}
```

Output:

```text
unit 1e0: W = 1.0, p = 0.015625; U = 0.0, p = 0.00507498932528061
unit 1e-15: W = -0.0, p = 0.017755896214284306; U = 0.0, p = 0.0049221585594168005
unit 1e-16: W = 0.0, p = 1.0; U = 15.0, p = 0.40465665884326274
```

## Expected

Both tests depend on the order of the values only, so the unit can't matter.

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| wilcoxon, unit 1e-15 | W = 0, p = 0.017755896214284306 | W = 1, p = 0.015625 | W = 1, p = 0.015625 |
| wilcoxon, unit 1e-16 | W = 0, p = 1.0 | W = 1, p = 0.015625 | W = 1, p = 0.015625 |
| mann_whitney, unit 1e-16 | U = 15, p = 0.40465665884326274 | U = 0, p = 0.005074868097940254 | U = 0, p = 0.005074868097940253 |

p = 0.015625 is 4 / 2^8: four of the 256 sign patterns have a rank sum of 1 or less on either side.

## Notes

- Root cause: fixed limits in `src/stats.rs` that take no account of the size of the data: `d.abs() > 1e-15` (`:283`) and `(a - b).abs() < 1e-15` (`:306`, `:341`, `:876`, `:905`).
- Checklist steps 2 and 3: the exact count above, SciPy, and the unit 1, where the crate itself is right.
- No point of the datasets is this small, so none fails this way; found off the grid. The two datasets hold whole and quarter numbers only.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, 300 samples per size): seed 12022, `wilcoxon` on 15 differences: the statistic is wrong in 289, 292, 279, 187 and 42 of 300 for sizes 1e-17 to 1e-16, and so on up to 1e-13 to 1e-12; seed 12023,
  `mann_whitney` on 12 and 12 values: 300, 298, 277, 196 and 57 of 300. p = 1 where the true p is below 0.5 in 300 and 216 (`wilcoxon`) and 278 and 118 (`mann_whitney`) of the two smallest sizes.
- Gap-map rows `scipy.stats.wilcoxon` and `scipy.stats.mannwhitneyu`. No patch is written here; nothing was sent to the crate's authors.
