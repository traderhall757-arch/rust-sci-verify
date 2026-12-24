import math

import mpmath
import numpy as np
import pytest

from rsv_reference import functions
from rsv_reference.generate import check_numpy_dispatch, generate, header, record
from rsv_reference.spec import OVERFLOW, POLE, Spec


def _spec(**kw):
    base = {
        "name": "t",
        "description": "test",
        "inputs": ("x",),
        "tolerance": 1e-15,
        "tolerance_reason": "test",
        "grid_description": "test",
        "grid": lambda: [(1.0,)],
        "mpmath_fn": mpmath.exp,
        "scipy_name": "math.exp",
        "scipy_fn": np.exp,
    }
    base.update(kw)
    return Spec(**base)


def test_overflow_is_tagged_by_rule():
    rec = record(_spec(), (1000.0,))
    assert rec["tags"] == [OVERFLOW]
    assert rec["mpmath"]["y"] == ["inf"]


def test_pole_is_tagged_from_inputs_and_not_evaluated():
    spec = _spec(
        mpmath_fn=mpmath.gamma,
        scipy_fn=lambda x: math.nan,
        input_tags=lambda x: [POLE] if x <= 0 and x == int(x) else [],
    )
    rec = record(spec, (-6.0,))
    assert rec["tags"] == [POLE]
    assert rec["mpmath"]["y"] == ["nan"]


def test_untagged_nan_is_rejected():
    spec = _spec(mpmath_fn=lambda x: mpmath.nan)
    try:
        record(spec, (1.0,))
    except ValueError as e:
        assert "untagged" in str(e)
    else:
        raise AssertionError("expected ValueError")


def test_unstable_reference_is_tagged():
    # Value depends on working precision: 1 + 10^-60 rounds differently only
    # when it is representable, i.e. at 100 digits but not at 50.
    spec = _spec(mpmath_fn=lambda x: (x + mpmath.mpf(10) ** -60 - x) * 10**60)
    rec = record(spec, (1.0,))
    assert "unstable-reference" in rec["tags"]


def test_generate_writes_header_and_points(tmp_path):
    summary = generate(_spec(grid=lambda: [(0.5,), (1000.0,)]), tmp_path)
    lines = (tmp_path / "t.jsonl").read_text().splitlines()
    assert len(lines) == 3
    assert '"schema":1' in lines[0]
    assert summary.points == 2 and summary.tags == {OVERFLOW: 1}


def test_erfcx_asymptotic_branch_matches_direct_formula():
    # At x = 1e6 both branches are valid; they must agree to working precision.
    with mpmath.workdps(50):
        x = mpmath.mpf(10) ** 6
        direct = mpmath.exp(x * x) * mpmath.erfc(x)
        series = functions._mp_erfcx(x * (1 + mpmath.mpf(10) ** -45))  # forces series branch
        assert abs(series / direct - 1) < mpmath.mpf(10) ** -40


def test_numpy_runs_the_same_simd_code_on_every_machine():
    # The package pins NumPy below AVX-512 so SciPy values do not depend on the CPU.
    check_numpy_dispatch()
    import numpy as np

    # A point where NumPy's AVX-512 exp and the C library's differ in the last bit.
    assert float(np.exp(np.float64(-9.5))) == math.exp(-9.5)


def test_vector_inputs_and_several_outputs():
    # A sample (a tuple in the grid) is written as a list and reaches mpmath as
    # a list of mpf and SciPy as a list of floats; each output gets its own key.
    spec = _spec(
        inputs=("x", "c"),
        outputs=("total", "count"),
        grid=lambda: [((0.5, 0.25, 1e300), 2.0)],
        mpmath_fn=lambda x, c: (mpmath.fsum(x) * c, mpmath.mpf(len(x))),
        scipy_fn=lambda x, c: (sum(x) * c, float(len(x))),
    )
    rec = record(spec, ((0.5, 0.25, 1e300), 2.0))
    assert rec["in"] == {"x": [0.5, 0.25, 1e300], "c": [2.0]}
    assert rec["mpmath"] == {"total": [2e300], "count": [3.0]}
    assert rec["scipy"] == {"total": [2e300], "count": [3.0]}
    assert "tags" not in rec


def test_any_infinite_output_is_tagged_overflow():
    spec = _spec(
        outputs=("a", "b"),
        mpmath_fn=lambda x: (mpmath.exp(x), x),
        scipy_fn=lambda x: (math.inf, x),
    )
    rec = record(spec, (1000.0,))
    assert rec["tags"] == [OVERFLOW]
    assert rec["mpmath"] == {"a": ["inf"], "b": [1000.0]}


def test_wrong_number_of_outputs_is_rejected():
    spec = _spec(outputs=("a", "b"), mpmath_fn=lambda x: (x, x, x))
    try:
        record(spec, (1.0,))
    except ValueError as e:
        assert "3 outputs" in str(e)
    else:
        raise AssertionError("expected ValueError")


def test_openblas_runs_the_same_kernels_on_every_machine():
    # The package pins OpenBLAS to its Haswell kernels. At this f_oneway point
    # SciPy's statistic differs in the last bit with the SkylakeX kernels.
    check_numpy_dispatch()
    import scipy.stats as st

    r = st.f_oneway([99.5, 100.419], [101.338, 101.257])
    assert float(r.statistic) == 8.413571732372173


def _array_spec(**kw):
    """Two outputs: an exact index list and a scaled array (the input doubled)."""
    base = {
        "inputs": ("x",),
        "outputs": ("idx", "val"),
        "exact_outputs": ("idx",),
        "scale_formulas": (("val", "|x_i|"),),
        "scale_fn": lambda x: {"val": [abs(v) for v in x]},
        "grid": lambda: [((0.5, -1.0, 3.0),)],
        "mpmath_fn": lambda x: (list(range(len(x))), [2 * v for v in x]),
        "scipy_fn": lambda x: (list(range(len(x))), [2 * v for v in x]),
    }
    base.update(kw)
    return _spec(**base)


def test_array_outputs_are_written_element_by_element_with_scales():
    rec = record(_array_spec(), ((0.5, -1.0, 3.0),))
    assert rec["mpmath"] == {"idx": [0.0, 1.0, 2.0], "val": [1.0, -2.0, 6.0]}
    assert rec["scipy"] == rec["mpmath"]
    assert rec["scale"] == {"val": [0.5, 1.0, 3.0]}
    assert "tags" not in rec
    # Empty arrays are fine.
    empty = record(_array_spec(), ((),))
    assert empty["mpmath"] == {"idx": [], "val": []} and empty["scale"] == {"val": []}


def test_array_header_fields_only_for_array_datasets():
    head = header(_array_spec(), 1)
    assert head["exact"] == ["idx"] and head["scale"] == {"val": "|x_i|"}
    plain = header(_spec(), 1)
    assert "exact" not in plain and "scale" not in plain


def test_array_element_overflow_and_instability_are_tagged():
    rec = record(_array_spec(), ((1e308, 1.0),))
    assert rec["tags"] == [OVERFLOW]
    unstable = _array_spec(
        mpmath_fn=lambda x: ([0], [(x[0] + mpmath.mpf(10) ** -60 - x[0]) * 10**60]),
        scale_fn=lambda x: {"val": [1.0]},
    )
    assert "unstable-reference" in record(unstable, ((1.0,),))["tags"]
    # A different length at another precision is unstable too.
    growing = _array_spec(
        mpmath_fn=lambda x: (list(range(mpmath.mp.dps // 50)), [1.0]),
        scale_fn=lambda x: {"val": [1.0]},
    )
    assert "unstable-reference" in record(growing, ((1.0,),))["tags"]


def test_bad_scales_are_rejected():
    bad = [
        ({"val": [1.0]}, "bad scale"),
        ({"val": [1.0, -1.0, 1.0]}, "bad scale"),
        ({"val": [1.0, math.inf, 1.0]}, "bad scale"),
        ({"other": [1.0, 1.0, 1.0]}, "scales for"),
    ]
    for scales, message in bad:
        spec = _array_spec(scale_fn=lambda x, s=scales: s)
        with pytest.raises(ValueError, match=message):
            record(spec, ((0.5, -1.0, 3.0),))


def test_undefined_array_points_record_empty_outputs():
    # A pole tag on an array dataset marks the whole point undefined: no
    # elements in any array output, no scales, and SciPy's ValueError there
    # recorded the same way (docs/conventions.md, arrays, shared rule 3).
    def refuse(x):
        raise ValueError("too short")

    for scipy_fn in (refuse, lambda x: ([0.0], [1.0])):
        pole = _array_spec(
            input_tags=lambda x: [POLE] if len(x) < 2 else [],
            mpmath_fn=lambda x: refuse(x) if len(x) < 2 else ([0], [1.0]),
            scipy_fn=scipy_fn,
            scale_fn=lambda x: refuse(x) if len(x) < 2 else {"val": [1.0]},
        )
        rec = record(pole, ((0.5,),))
        assert rec["mpmath"] == {"idx": [], "val": []}
        assert rec["scale"] == {"val": []}
        assert rec["tags"] == [POLE]
    assert rec["scipy"] == {"idx": [0.0], "val": [1.0]}
    assert record(pole, ((0.5, 1.0),))["mpmath"] == {"idx": [0.0], "val": [1.0]}
    # SciPy's ValueError is accepted only at undefined points.
    defined = _array_spec(scipy_fn=refuse)
    with pytest.raises(ValueError, match="too short"):
        record(defined, ((0.5,),))
    # A scalar output beside an array one is NaN there.
    mixed = _array_spec(
        outputs=("idx", "val", "y"),
        input_tags=lambda x: [POLE],
        scipy_fn=refuse,
    )
    rec = record(mixed, ((0.5,),))
    assert rec["mpmath"]["y"] == ["nan"] and rec["scipy"]["y"] == ["nan"]


def test_undefined_array_points_of_known_length_record_nan_elements():
    # Where each element is undefined but their number is known (constant data
    # under zscore), every array element is NaN with scale 0; a scalar stays NaN.
    spec = _array_spec(
        outputs=("idx", "val", "y"),
        input_tags=lambda x: [POLE],
        undefined_length=lambda x: len(x),
        scipy_fn=lambda x: ([math.nan] * len(x), [1.0] * len(x), 7.0),
    )
    rec = record(spec, ((0.5, 0.5),))
    assert rec["mpmath"] == {"idx": ["nan"] * 2, "val": ["nan"] * 2, "y": ["nan"]}
    assert rec["scale"] == {"val": [0.0, 0.0]}
    assert rec["scipy"] == {"idx": ["nan"] * 2, "val": [1.0, 1.0], "y": [7.0]}
    assert rec["tags"] == [POLE]


def test_untagged_nan_element_is_rejected():
    spec = _array_spec(mpmath_fn=lambda x: ([0], [mpmath.nan]), scale_fn=lambda x: {"val": [1.0]})
    with pytest.raises(ValueError, match="untagged"):
        record(spec, ((1.0,),))


def _complex_spec(**kw):
    """One complex output: the input times (1 + 2i)."""
    base = {
        "inputs": ("x",),
        "outputs": ("z",),
        "scale_formulas": (("z", "|x_i|"),),
        "scale_fn": lambda x: {"z": [abs(v) for v in x]},
        "complex_outputs": ("z",),
        "grid": lambda: [((0.5, -1.0),)],
        "mpmath_fn": lambda x: [mpmath.mpc(v, 2 * v) for v in x],
        "scipy_fn": lambda x: [complex(v, 2 * v) for v in x],
    }
    base.update(kw)
    return _spec(**base)


def test_complex_outputs_are_stored_as_parts_with_one_scale_per_element():
    rec = record(_complex_spec(), ((0.5, -1.0),))
    assert rec["mpmath"] == {"z": [0.5, 1.0, -1.0, -2.0]}
    assert rec["scipy"] == rec["mpmath"]
    assert rec["scale"] == {"z": [0.5, 1.0]}
    assert "tags" not in rec
    head = header(_complex_spec(), 1)
    assert head["complex"] == ["z"] and head["scale"] == {"z": "|x_i|"}
    assert "complex" not in header(_array_spec(), 1)
    # A real mpmath value in a complex output has imaginary part 0.
    real = _complex_spec(mpmath_fn=lambda x: [mpmath.mpf(v) for v in x])
    assert record(real, ((0.5,),))["mpmath"] == {"z": [0.5, 0.0]}


def test_complex_scales_count_elements_and_parts_are_checked():
    two_per_element = _complex_spec(scale_fn=lambda x: {"z": [1.0] * (2 * len(x))})
    with pytest.raises(ValueError, match="bad scale"):
        record(two_per_element, ((0.5, -1.0),))
    big = record(_complex_spec(), ((1e308,),))
    assert big["tags"] == [OVERFLOW]  # the imaginary part 2e308 overflows
    unstable = _complex_spec(
        mpmath_fn=lambda x: [mpmath.mpc(1, (x[0] + mpmath.mpf(10) ** -60 - x[0]) * 10**60)]
    )
    assert "unstable-reference" in record(unstable, ((1.0,),))["tags"]
    with pytest.raises(ValueError, match="complex outputs must be scaled"):
        _spec(complex_outputs=("y",))


def test_unordered_outputs_are_named_in_the_header_and_must_be_complex():
    head = header(_complex_spec(unordered_outputs=("z",)), 1)
    assert head["unordered"] == ["z"]
    assert "unordered" not in header(_complex_spec(), 1)
    with pytest.raises(ValueError, match="unordered"):
        _complex_spec(
            complex_outputs=(), scale_formulas=(), scale_fn=None, unordered_outputs=("z",)
        )
