# Reference data format (schema 1)

One file per mathematical function: `reference/data/<function>.jsonl`, written by
`python -m rsv_reference` and read by `crates/harness`. Files are committed so
`cargo test` needs no Python. CI regenerates them and fails if they differ
(on pull requests only the datasets they can have changed; see `docs/guardrails.md`).

## Layout: JSON Lines

The **first line** is the header:

```json
{"schema":1,"function":"erfcx","description":"...","inputs":["x"],"outputs":["y"],
 "points":361,"tolerance":{"rel":1e-13,"reason":"..."},"grid":"...",
 "mpmath":{"version":"1.4.1","dps":[50,100]},
 "scipy":{"version":"1.18.1","function":"scipy.special.erfcx"},
 "numpy":"2.5.4","python":"3.13"}
```

Every **following line** is one point:

```json
{"in":{"x":[-30.0]},"mpmath":{"y":["inf"]},"scipy":{"y":["inf"]},"tags":["overflow"]}
```

- `in`, `mpmath`, `scipy` map each input or output name to a **list** of numbers.
  Scalars are lists of length 1: an output not named as an array below must
  have exactly one mpmath value.
- **Array outputs** (rule C, [conventions.md](conventions.md#arrays-rule-c)).
  The header of an array dataset names each array output in one of two
  optional fields, written only for array datasets so scalar headers stay as
  they are:
  - `"exact": ["peaks"]`: compared exactly (indices, positions);
  - `"scale": {"prominences": "<formula and its reason>"}`: judged with
    |v_i - r_i| <= T max(|r_i|, s_i). Every point then carries the scales
    s_i, one finite, non-negative number per mpmath element:
    `"scale":{"prominences":[2.0,1.5]}`.

  An output is never both. Lists may be empty (no peaks). The reader rejects
  an unknown name, a scale list whose length differs from the number of
  mpmath elements, and a negative or non-finite scale. The SciPy lists may
  have another length (SciPy can be wrong about the shape too). Example
  (`find_peaks`):

  ```json
  {"in":{"x":[0,2,2,0],"height":["nan"],"threshold":["nan"],"distance":["nan"],"prominence":["nan"]},
   "mpmath":{"peaks":[1],"prominences":[2]},"scipy":{"peaks":[1],"prominences":[2]},
   "scale":{"prominences":[2]}}
  ```
- **Complex outputs**: a third optional header field, `"complex": ["z"]`,
  names scaled outputs whose elements are complex numbers. Their lists hold
  each element's real and imaginary parts in turn (`[re_0, im_0, re_1, im_1,
  ...]`), and the scale list has one value per complex element (half as
  long); each element is judged by the modulus of its error (conventions,
  shared rule 2). The reader rejects a complex output that is not scaled
  and an odd number of mpmath parts. Example (`hilbert`):

  ```json
  {"in":{"x":[1.0,0.0,0.0]},"mpmath":{"z":[1.0,0.0,0.0,0.5773502691896257,0.0,-0.5773502691896257]},
   "scipy":{"z":[1.0,0.0,0.0,0.5773502691896257,0.0,-0.5773502691896257]},"scale":{"z":[1.0,1.0,1.0]}}
  ```
- **Unordered outputs**: a fourth optional header field, `"unordered":
  ["z", "p"]`, names complex outputs that are sets (zeros, poles, roots).
  mpmath lists them in a fixed order (by increasing real, then imaginary
  part) only so the data is reproducible; the harness pairs the crate's
  elements with mpmath's in any order (conventions, shared rule 8). The
  reader rejects an unordered output that is not complex. Example
  (`tf2zpk`, where b = [0.5] has no zeros):

  ```json
  {"in":{"b":[0.5],"a":[1.0,-0.5]},"mpmath":{"z":[],"p":[0.5,0.0],"k":[0.5]},
   "scipy":{"z":[],"p":[0.5,0.0],"k":[0.5]},"scale":{"z":[],"p":[1.5]}}
  ```
- **Undefined array points**: a point tagged `pole` on an array dataset has
  `[]` for each array output in `mpmath` and `scipy` (`"nan"` for a scalar
  output) and `[]` for each scale (conventions, shared rule 3). Example
  (`filtfilt`, a 6-sample signal with padding 6):

  ```json
  {"in":{"n":[2.0],"wn":[0.3],"btype":[0.0],"padlen":[6.0],"x":[-0.483,-0.439,-0.395,-0.351,-0.307,-0.263]},
   "mpmath":{"y":[]},"scipy":{"y":[]},"scale":{"y":[]},"tags":["pole"]}
  ```

  Where the result has a known length and every element is undefined, each
  array output has one `"nan"` per element instead, with scale 0 (a `Spec` with
  `undefined_length`). Example (`zscore` of a constant sample):

  ```json
  {"in":{"x":[0.1,0.1,0.1],"repeats":[1.0]},"mpmath":{"z":["nan","nan","nan"]},
   "scipy":{"z":["nan","nan","nan"]},"scale":{"z":[0.0,0.0,0.0]},"tags":["pole"]}
  ```
- Hypothesis tests already use this: a sample is a vector input and the test
  has two scalar outputs, e.g. `ttest_1samp` with inputs `x` (the sample),
  `mu`, `alternative` and outputs `statistic` and `pvalue`. In
  `reference/rsv_reference` a grid point gives a vector input as a tuple of
  floats, and a `Spec` with several `outputs` returns a tuple from its mpmath
  and SciPy functions. One tolerance covers all outputs.
  A vector input may be empty (`ddy` of `bpoly_hermite` where no second derivatives are given).
- **A function as an input** (`quad`, `quad_inf`, `quad_log`, `dblquad`, `trapezoid_function`,
  `simpson_function`; `quad_line` has one formula of its own, with p and q): a code `kind` for
  its formula and two parameters `p` and `q`, listed in the header's
  description. The formulas are in `crates/integrands` for the check crates and
  in `_integrand_1d` and `_integrand_2d` of `functions.py` for SciPy; the
  mpmath value is the closed form of the integral, not a numerical one (for the
  two rules, the exact value of the rule). In `rv_continuous_ppf` the function is a
  distribution, with a code `kind` and a `scale`: `UserDistribution` in
  `crates/integrands`, `_USER_DISTRIBUTIONS` in `functions.py`.
- **A clip as an input** (`resample_bandlimited`): the parameters `n`, `freq`, `center` and `width` of a tone under a
  Gaussian, with the formula in the header's description; `check-rubato` and SciPy's side compute the samples. The output `y` holds
  the frames `first`, `first` + `step`, ... of the resampled clip, `count` of them.
- **A curve in several dimensions** (`splprep`, `splprep_knots`, `splprep_smooth`):
  the input `points` and the output `y` list the first coordinate of all points,
  then the second, and so on; the number of dimensions is the length of `points`
  divided by that of the parameter `u`.
- Numbers are written as the **shortest decimal that reads back to the same
  double** (Python `repr`). The Rust reader parses with `serde_json`'s
  `float_roundtrip` feature, so every value is bit-exact.
- Non-finite values are strings: `"nan"`, `"inf"`, `"-inf"`.
- `tags` is omitted when empty. See [conventions.md](conventions.md).
- mpmath values are the 50-digit result **correctly rounded** to a double
  (round to nearest, ties to even, subnormals included).

## Determinism

Grids are built from exact decimal strings or exact binary fractions, never from
platform `pow()`, and there is no randomness. The SciPy column can differ in
the last bit between platforms, so CI (`ubuntu-24.04`, pinned Python
environment from `reference/uv.lock`) is the source of truth. Two sources of
such differences are pinned in `rsv_reference/__init__.py` before NumPy is
imported: NumPy's AVX-512 loops are switched off, and OpenBLAS (used by SciPy,
for example in `scipy.stats.f_oneway`) is held to its Haswell (AVX2) kernels,
the level of the CI runners; the generator refuses to run if either did not
take effect.

## Adding a function

Add a `Spec` to `reference/rsv_reference/functions.py` (grid, mpmath and SciPy
callables, tolerance with its reason, tag rules), test its mpmath route against
an independent one in `reference/tests/test_functions.py`, regenerate, then add
a `Check` to each relevant `crates/check-<crate>/src/verify.rs`. For an array
dataset also set `exact_outputs`, or `scale_formulas` with a `scale_fn`, on the
`Spec`, and test the scale (see `find_peaks`); name complex outputs in
`complex_outputs` (their mpmath and SciPy functions return complex numbers;
see `hilbert`), and complex outputs that are sets also in `unordered_outputs`
(see `tf2zpk`). Multi-input
functions list their inputs in the header (e.g. `"inputs":["a","b","x"]`); the
harness flattens them in that order to match expected failures.
