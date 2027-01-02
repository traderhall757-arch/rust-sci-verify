"""Each mpmath route used as the arbiter, checked against an independent one.

Agreement between 50 and 100 digits does not catch a wrong formula, so every
dataset's mpmath function is compared here with a different method (an exact
identity, a finite sum, or a different mpmath function) where both are valid.
"""

import functools
import itertools
import json
import math
import random
import statistics
from fractions import Fraction
from pathlib import Path

import mpmath
import numpy as np
import pytest

from rsv_reference import functions
from rsv_reference.exact import to_f64
from rsv_reference.spec import POLE

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def close(a, b, digits=40):
    return abs(a - b) <= abs(b) * mpmath.mpf(10) ** -digits


def mp(*args):
    return [mpmath.mpf(a) for a in args]


def test_gamma_matches_factorials_and_half_integers():
    with mpmath.workdps(50):
        for n in (1, 2, 7, 30, 171):
            assert close(mpmath.gamma(n), mpmath.factorial(n - 1))
        for n in (0, 3, 25):
            # gamma(n + 1/2) = (2n)! sqrt(pi) / (4^n n!)
            exact = mpmath.factorial(2 * n) * mpmath.sqrt(mpmath.pi)
            exact /= mpmath.mpf(4) ** n * mpmath.factorial(n)
            assert close(mpmath.gamma(n + mpmath.mpf(0.5)), exact)


def test_gamma_poles_are_tagged_by_rule():
    assert functions._gamma_tags(-6.0) == [POLE]
    assert functions._gamma_tags(0.0) == [POLE]
    assert functions._gamma_tags(-6.5) == []
    assert functions._gamma_tags(6.0) == []


@pytest.mark.parametrize("x", [0.5, 3.0, 26.75, 1e3])
def test_erfc_matches_upper_incomplete_gamma(x):
    # erfc(x) = Gamma(1/2, x^2) / sqrt(pi) for x > 0 (DLMF 7.11.2).
    with mpmath.workdps(50):
        (x,) = mp(x)
        route = mpmath.gammainc(mpmath.mpf(0.5), x * x) / mpmath.sqrt(mpmath.pi)
        assert close(functions._mp_erfc(x), route)


def test_erfc_large_x_branch_matches_direct_formula():
    with mpmath.workdps(50):
        # Just above 1e6 the series branch is used; mpmath's erfc is still valid there.
        x = mpmath.mpf(10) ** 6 * (1 + mpmath.mpf(10) ** -45)
        # Both routes round x^2 (about 1e12) at 50 digits inside exp, which
        # costs about 1e-38; 1e-30 is still far below double precision.
        assert abs(functions._mp_erfc(x) / mpmath.erfc(x) - 1) < mpmath.mpf(10) ** -30
        assert functions._mp_erfc(mpmath.mpf(1e300)) > 0  # tiny, not an error


@pytest.mark.parametrize("x", [1e-20, 0.1, 0.5, 3.0, 5.75, 1e3])
def test_erf_matches_lower_incomplete_gamma_and_is_odd(x):
    # erf(x) = gamma(1/2, x^2) / sqrt(pi) for x > 0 (DLMF 7.11.1 with 8.4.1),
    # and erf(-x) = -erf(x) (DLMF 7.4.1).
    spec = functions.ERF
    with mpmath.workdps(50):
        (x,) = mp(x)
        route = mpmath.gammainc(mpmath.mpf(0.5), 0, x * x) / mpmath.sqrt(mpmath.pi)
        assert close(spec.mpmath_fn(x), route)
        assert spec.mpmath_fn(-x) == -spec.mpmath_fn(x)


@pytest.mark.parametrize("x", [5e-324, 2.0**-1022, 1e-150])
def test_erf_tiny_x_matches_maclaurin_series(x):
    # erf(x) = 2/sqrt(pi) (x - x^3/3 + ...) (DLMF 7.6.1); for x <= 1e-150 the
    # second term is below 1e-300 relative, so two terms are exact to 40 digits.
    with mpmath.workdps(50):
        (x,) = mp(x)
        series = 2 / mpmath.sqrt(mpmath.pi) * (x - x**3 / 3)
        assert close(functions.ERF.mpmath_fn(x), series)


def test_erf_grid_is_symmetric_and_covers_the_cancellation_range():
    xs = [x for (x,) in functions.ERF.grid()]
    assert sorted(xs) == xs and len(set(xs)) == len(xs)
    assert {-x for x in xs} == set(xs)
    assert {float(f"1e-{k}") for k in range(1, 21)} <= set(xs)


@pytest.mark.parametrize("p", [1e-20, 0.1, 0.5, 0.984375, 1 - 1e-10, 1 - 2.0**-53])
def test_erfinv_matches_normal_quantile_and_is_odd(p):
    # erfinv(p) = -Phi^-1((1 - p) / 2) / sqrt(2) (DLMF 7.17.2 with 7.18; the
    # normal quantile is Newton's method on log Phi, a different algorithm
    # from mpmath's root finder on erf), and erfinv(-p) = -erfinv(p).
    spec = functions.ERFINV
    with mpmath.workdps(50):
        (p,) = mp(p)
        route = -functions._mp_norm_ppf((1 - p) / 2) / mpmath.sqrt(2)
        assert close(spec.mpmath_fn(p), route, digits=35)
        # The root finder's last digits depend on the sign, so not bit-exact.
        assert close(spec.mpmath_fn(-p), -spec.mpmath_fn(p))


@pytest.mark.parametrize("p", [5e-324, 2.0**-1022, 1e-150])
def test_erfinv_tiny_p_matches_maclaurin_series(p):
    # erfinv(p) = sqrt(pi)/2 (p + pi p^3 / 12 + ...) (DLMF 7.17.1 with 7.17.3);
    # for p <= 1e-150 the second term is below 1e-300 relative, so two terms
    # are exact to 40 digits.
    with mpmath.workdps(50):
        (p,) = mp(p)
        series = mpmath.sqrt(mpmath.pi) / 2 * (p + mpmath.pi * p**3 / 12)
        assert close(functions.ERFINV.mpmath_fn(p), series)


def test_erfinv_poles_are_tagged_by_rule_and_grid_is_symmetric():
    assert functions._erfinv_tags(1.0) == [POLE]
    assert functions._erfinv_tags(-1.0) == [POLE]
    assert functions._erfinv_tags(1 - 2.0**-53) == []
    assert functions._erfinv_tags(0.0) == []
    ps = [p for (p,) in functions.ERFINV.grid()]
    assert sorted(ps) == ps and len(set(ps)) == len(ps)
    assert {-p for p in ps} == set(ps)
    assert min(ps) == -1.0 and max(ps) == 1.0
    assert {float(f"1e-{k}") for k in range(1, 21)} <= set(ps)


@pytest.mark.parametrize("x", [1e-20, 0.1, 0.1875, 0.25, 0.924, 2.0, 7.5, 15.0, 1e3])
def test_dawson_matches_kummer_function_and_is_odd(x):
    # F(x) = x M(1, 3/2, -x^2) (Kummer's function; integrate the series of
    # exp(t^2) term by term), a different mpmath algorithm, and F(-x) = -F(x).
    spec = functions.DAWSON
    with mpmath.workdps(50):
        (x,) = mp(x)
        route = x * mpmath.hyp1f1(1, mpmath.mpf(3) / 2, -x * x)
        assert close(spec.mpmath_fn(x), route)
        assert spec.mpmath_fn(-x) == -spec.mpmath_fn(x)


@pytest.mark.parametrize("x", [0.5, 2.09, 10.0])
def test_dawson_satisfies_its_differential_equation(x):
    # F'(x) = 1 - 2x F(x) (differentiate the definition).
    with mpmath.workdps(50):
        (x,) = mp(x)
        f = functions.DAWSON.mpmath_fn
        assert close(mpmath.diff(f, x), 1 - 2 * x * f(x), digits=30)


@pytest.mark.parametrize("x", [5e-324, 2.0**-1022, 1e-150])
def test_dawson_tiny_x_matches_maclaurin_series(x):
    # F(x) = x - 2x^3/3 + 4x^5/15 - ... (integrate the series of exp(t^2) and
    # multiply by that of exp(-x^2)); for x <= 1e-150 two terms are exact to
    # 40 digits.
    with mpmath.workdps(50):
        (x,) = mp(x)
        assert close(functions.DAWSON.mpmath_fn(x), x - 2 * x**3 / 3)


@pytest.mark.parametrize("x", [1e3, 1e20, 1e300, 1.7976931348623157e308])
def test_dawson_large_x_matches_asymptotic_series(x):
    # F(x) ~ 1/(2x) (1 + 1/(2x^2) + 3/(4x^4) + 15/(8x^6) + ...) (the
    # asymptotic expansion of erfi, DLMF 7.12); the omitted terms are below
    # 1e-22 relative at x = 1e3.
    with mpmath.workdps(50):
        (x,) = mp(x)
        t = 1 / (2 * x * x)
        series = (1 + t + 3 * t**2 + 15 * t**3) / (2 * x)
        assert close(functions.DAWSON.mpmath_fn(x), series, digits=21)


def test_dawson_condition_number_is_at_most_1_37_on_the_grid():
    # The tolerance reason's bound: |x F'(x) / F(x)| with F' = 1 - 2x F.
    with mpmath.workdps(30):
        f = functions.DAWSON.mpmath_fn
        worst = max(
            abs(x * (1 - 2 * x * f(x)) / f(x))
            for x in mp(*[p for (p,) in functions.DAWSON.grid() if 0 < p <= 1e3])
        )
        assert 1.36 < worst < 1.38


def test_dawson_grid_is_symmetric_and_covers_both_ends():
    xs = [x for (x,) in functions.DAWSON.grid()]
    assert sorted(xs) == xs and len(set(xs)) == len(xs) == 357
    assert {-x for x in xs} == set(xs)
    assert {5e-324, 1.7976931348623157e308, 0.1875, 0.25} <= set(xs)


@pytest.mark.parametrize("x, y", [(0.1, 0.2), (1.0, 1.0), (3.0, 0.5), (0.5, 5.0), (6.0, 2.0)])
def test_faddeeva_matches_kummer_function(x, y):
    # w(z) = exp(-z^2) (1 + 2iz/sqrt(pi) M(1/2, 3/2, z^2)), from
    # erfc(-iz) = 1 + erf(iz) and erf(u) = 2u/sqrt(pi) M(1/2, 3/2, -u^2)
    # (DLMF 7.11.4): mpmath's hypergeometric series, not its erfc. 120 digits
    # absorb the cancellation inside M for |z| up to about 6.
    with mpmath.workdps(120):
        z = mpmath.mpc(x, y)
        m = mpmath.hyp1f1(0.5, 1.5, z * z)
        route = mpmath.exp(-z * z) * (1 + 2j * z / mpmath.sqrt(mpmath.pi) * m)
    with mpmath.workdps(50):
        re, im = functions.FADDEEVA.mpmath_fn(*mp(x, y))
        assert close(re, route.real) and close(im, route.imag)


@pytest.mark.parametrize("x, y", [(1.0, 1.0), (3.0, 0.5), (0.25, 2.0)])
def test_faddeeva_matches_voigt_integrals(x, y):
    # For y > 0: Re w = (y/pi) * integral of exp(-t^2) / ((x - t)^2 + y^2) dt and
    # Im w = (1/pi) * integral of (x - t) exp(-t^2) / ((x - t)^2 + y^2) dt (DLMF 7.19.1,
    # 7.19.4), by numerical quadrature.
    with mpmath.workdps(30):
        x, y = mp(x, y)
        d = lambda t: (x - t) ** 2 + y**2
        re = (
            y
            / mpmath.pi
            * mpmath.quad(lambda t: mpmath.exp(-t * t) / d(t), [-mpmath.inf, x, mpmath.inf])
        )
        im = mpmath.quad(
            lambda t: (x - t) * mpmath.exp(-t * t) / d(t), [-mpmath.inf, x, mpmath.inf]
        )
        got = functions.FADDEEVA.mpmath_fn(x, y)
        assert close(got[0], re, digits=25) and close(got[1], im / mpmath.pi, digits=25)


@pytest.mark.parametrize("x, y", [(1e-10, 1e-5), (1e-300, 0.01), (5e-324, 1e-20), (0.01, 0.1)])
def test_faddeeva_small_z_matches_maclaurin_series(x, y):
    # w(z) = sum (iz)^n / Gamma(n/2 + 1) (DLMF 7.6.3 with w(z) = erfcx(-iz)),
    # summed with enough extra digits for the smaller part.
    with mpmath.workdps(700):
        z = mpmath.mpc(x, y)
        route = mpmath.fsum((1j * z) ** n / mpmath.gamma(mpmath.mpf(n) / 2 + 1) for n in range(60))
    with mpmath.workdps(50):
        re, im = functions.FADDEEVA.mpmath_fn(*mp(x, y))
        assert close(re, route.real) and close(im, route.imag)


@pytest.mark.parametrize(
    "x, y", [(1e3, 1e-300), (2e5, 3.0), (-5e5, 5e5), (1e-300, 7e5), (3e5, 1e-5)]
)
def test_faddeeva_asymptotic_series_matches_erfc_route(x, y):
    # Where both are valid (|z| below 1e6, far above the size where the
    # series stops being useful) the asymptotic series used for |z| >= 1e6
    # agrees with exp(-z^2) erfc(-iz).
    with mpmath.workdps(700):
        z = mpmath.mpc(x, y)
        direct = mpmath.exp(-z * z) * mpmath.erfc(-1j * z)
    with mpmath.workdps(680):
        series = functions._mp_faddeeva_asymptotic(mpmath.mpc(x, y))
    with mpmath.workdps(50):
        assert close(series.real, direct.real) and close(series.imag, direct.imag)


@pytest.mark.parametrize("x", [0.5, 6.0, 26.0, 1e3])
def test_faddeeva_real_axis_matches_complex_erfc(x):
    # The real-axis branch (exp(-x^2) and 2/sqrt(pi) F(x)) against mpmath's
    # complex erfc at the real argument.
    with mpmath.workdps(80):
        z = mpmath.mpc(x, 0)
        direct = mpmath.exp(-z * z) * mpmath.erfc(-1j * z)
    with mpmath.workdps(50):
        re, im = functions.FADDEEVA.mpmath_fn(*mp(x, 0.0))
        assert close(re, direct.real) and close(im, direct.imag)


@pytest.mark.parametrize("x", [26.0, 1e3, 1e6, 1e20])
def test_faddeeva_near_real_axis_matches_first_order_expansion(x):
    # w(x + iy) = w(x) + iy w'(x) + O(y^2) with w' = -2zw + 2i/sqrt(pi)
    # (DLMF 7.10.2): at y = 1e-300 the O(y^2) term is far below the 40 digits
    # compared, so the tiny real part tests the extra digits off the axes.
    y = mpmath.mpf(1e-300)
    with mpmath.workdps(80):
        e2, wi = functions.FADDEEVA.mpmath_fn(*mp(x, 0.0))
        re = e2 + 2 * y * (x * wi - 1 / mpmath.sqrt(mpmath.pi))
        im = wi - 2 * x * y * e2
    with mpmath.workdps(50):
        got = functions.FADDEEVA.mpmath_fn(mpmath.mpf(x), y)
        assert close(got[0], re) and close(got[1], im)


@pytest.mark.parametrize("y", [1e-5, 1.5, 30.0, 1e3, 1e300])
def test_faddeeva_imaginary_axis_is_erfcx(y):
    # w(iy) = erfcx(y) = exp(y^2) erfc(y); against mpmath's complex erfc
    # route just off the axis (x = 1e-300, where Re w differs by O(x^2)).
    with mpmath.workdps(50):
        re, im = functions.FADDEEVA.mpmath_fn(*mp(0.0, y))
        near = functions.FADDEEVA.mpmath_fn(*mp(1e-300, y))
        assert im == 0 and close(re, near[0])
        if y < 1e6:
            assert close(re, mpmath.exp(mpmath.mpf(y) ** 2) * mpmath.erfc(y))


def test_faddeeva_parts_have_the_signs_the_tolerance_reason_states():
    # Re w > 0, and Im w has the sign of x (0 at x = 0), at every grid point.
    with mpmath.workdps(30):
        for x, y in functions.FADDEEVA.grid():
            re, im = functions.FADDEEVA.mpmath_fn(*mp(x, y))
            assert re > 0 and mpmath.sign(im) == mpmath.sign(x), (x, y)
            mirror = functions.FADDEEVA.mpmath_fn(*mp(-x, y))
            assert mirror[0] == re and mirror[1] == -im


def test_faddeeva_grid_is_mirrored_and_in_the_upper_half_plane():
    grid = functions.FADDEEVA.grid()
    assert len(set(grid)) == len(grid) == 1755
    assert all(y >= 0 for _, y in grid)
    assert {(-x, y) for x, y in grid} == set(grid)
    assert {
        (0.0, 0.0),
        (26.0, 1e-20),
        (1e-300, 100.0),
        (1.7976931348623157e308, 1.7976931348623157e308),
    } <= set(grid)


def _faddeeva_leading_term(x, y):
    # w(z) = i / (sqrt(pi) z) (1 + 1/(2 z^2) + ...) (DLMF 7.12.1): for
    # |z| >= 1e300 the second term is below 1e-600 relative, so w is
    # i z* / (sqrt(pi) |z|^2): Re w = y / (sqrt(pi) |z|^2), Im w = x / (...).
    d = mpmath.sqrt(mpmath.pi) * (x * x + y * y)
    return y / d, x / d


def test_faddeeva_huge_matches_the_leading_term_of_the_asymptotic_series():
    with mpmath.workdps(50):
        for x, y in functions.FADDEEVA_HUGE.grid():
            re, im = functions.FADDEEVA_HUGE.mpmath_fn(*mp(x, y))
            lead_re, lead_im = _faddeeva_leading_term(*mp(x, y))
            if y == 0:
                # Re w = exp(-x^2), far below any double.
                assert 0 < re < mpmath.mpf(10) ** -1000, (x, y)
            else:
                assert close(re, lead_re), (x, y)
            if x == 0:
                assert im == 0
            else:
                assert close(im, lead_im), (x, y)


def test_faddeeva_huge_values_are_mostly_subnormal():
    # The tolerance reason: of the 648 parts, 556 are subnormal (judged
    # relative to the smallest normal double), 36 are 0 (Im w on x = 0, and
    # Re w = exp(-x^2) on y = 0) and the other 56 are below 1e-300.
    smallest_normal = 2.0**-1022
    counts = {"subnormal": 0, "zero": 0, "normal": 0}
    data = Path(__file__).resolve().parent.parent / "data" / "faddeeva_huge.jsonl"
    for line in data.read_text().splitlines()[1:]:
        rec = json.loads(line)
        for part in ("re", "im"):
            (v,) = rec["mpmath"][part]
            v = abs(v)
            if v == 0:
                counts["zero"] += 1
            elif v < smallest_normal:
                counts["subnormal"] += 1
            else:
                assert v < 1e-300
                counts["normal"] += 1
    assert counts == {"subnormal": 556, "zero": 36, "normal": 56}


def test_faddeeva_huge_grid_is_mirrored_and_crosses_the_overflow_of_the_denominator():
    grid = functions.FADDEEVA_HUGE.grid()
    assert len(set(grid)) == len(grid) == 324
    assert all(y >= 0 for _, y in grid) and (0.0, 0.0) not in grid
    assert {(-x, y) for x, y in grid} == set(grid)
    assert min(math.hypot(x, y) for x, y in grid) == 1e300
    # Both sides of the point where |x| + y^2 / |x| (or y + x^2 / y) first
    # exceeds the largest double on the diagonal: 9e307 (1 + i) is past it,
    # 5e307 (1 + i) is not.
    big = 1.7976931348623157e308
    assert 9e307 + 9e307 > big > 5e307 + 5e307
    assert {(9e307, 9e307), (5e307, 5e307), (big, big), (1.27e308, 0.0)} <= set(grid)


_NEAREST_NEG_INV_E = -0.36787944117144233


def _real_lambertw_points(spec):
    return [x for (x,) in spec.grid() if POLE not in spec.input_tags(x)]


@pytest.mark.parametrize(
    "spec, on_branch",
    [
        (functions.LAMBERTW0, lambda w: w >= -1),
        (functions.LAMBERTWM1, lambda w: w <= -1),
    ],
)
def test_real_lambertw_satisfies_its_defining_equation_on_the_grid(spec, on_branch):
    # w e^w = x, with w on the right side of -1 (W0 >= -1, W-1 <= -1): the
    # definition, at every grid point that is not tagged.
    with mpmath.workdps(50):
        for x in _real_lambertw_points(spec):
            w = spec.mpmath_fn(mpmath.mpf(x))
            assert on_branch(w), x
            assert close(w * mpmath.exp(w), mpmath.mpf(x), digits=45), x


# W = -1 + p - p^2/3 + 11p^3/72 - 43p^4/540 + 769p^5/17280 - 221p^6/8505 + ...
# with p = sqrt(2 (e x + 1)) for W0, and -p for W-1 (Corless et al. 1996,
# eq. 4.22): the series at the branch point.
_BRANCH_SERIES = [
    -1,
    1,
    Fraction(-1, 3),
    Fraction(11, 72),
    Fraction(-43, 540),
    Fraction(769, 17280),
    Fraction(-221, 8505),
]


@pytest.mark.parametrize("offset", [1, 2, 4, 1024, 10**-12, 10**-10])
def test_real_lambertw_near_branch_point_matches_its_series(offset):
    # An integer offset counts doubles above the one nearest -1/e; a float is
    # added to -1/e. p is at most 2.4e-5, so the omitted p^7 term is below
    # 1e-30 relative.
    if isinstance(offset, int):
        x = _NEAREST_NEG_INV_E
        for _ in range(offset):
            x = math.nextafter(x, 0.0)
    else:
        x = functions._neg_inv_e(mpmath.mpf(offset))
    with mpmath.workdps(80):
        p = mpmath.sqrt(2 * (mpmath.e * mpmath.mpf(x) + 1))
        w0 = mpmath.fsum(
            mpmath.mpf(c.numerator) / c.denominator * p**n
            for n, c in enumerate(map(Fraction, _BRANCH_SERIES))
        )
        wm1 = mpmath.fsum(
            mpmath.mpf(c.numerator) / c.denominator * (-p) ** n
            for n, c in enumerate(map(Fraction, _BRANCH_SERIES))
        )
    with mpmath.workdps(50):
        assert close(functions.LAMBERTW0.mpmath_fn(mpmath.mpf(x)), w0, digits=30)
        assert close(functions.LAMBERTWM1.mpmath_fn(mpmath.mpf(x)), wm1, digits=30)


@pytest.mark.parametrize("x", [-0.3678794411714423, -0.3678794411714422, -0.36787943117144234])
def test_real_lambertw_near_branch_point_matches_findroot(x):
    # The second route the findings use where SciPy is also wrong: the root
    # of w e^w = x by the Illinois method on a bracket on each side of -1, at
    # 60 digits (w e^w is monotonic on each side). 60 digits leave about 52
    # for w, since the slope e^w (1 + w) is about p ~ 1e-8 here.
    with mpmath.workdps(60):
        xm = mpmath.mpf(x)
        p = mpmath.sqrt(2 * (mpmath.e * xm + 1))
        f = lambda w: w * mpmath.exp(w) - xm
        w0 = mpmath.findroot(f, (mpmath.mpf(-1), -1 + 2 * p), solver="illinois")
        wm1 = mpmath.findroot(f, (-1 - 2 * p, mpmath.mpf(-1)), solver="illinois")
    with mpmath.workdps(50):
        assert close(functions.LAMBERTW0.mpmath_fn(xm), w0)
        assert close(functions.LAMBERTWM1.mpmath_fn(xm), wm1)


@pytest.mark.parametrize("x", [5e-324, -5e-324, 1e-150, -1e-150, 1e-20, -1e-20])
def test_lambertw0_tiny_x_matches_maclaurin_series(x):
    # W0(x) = x - x^2 + 3x^3/2 - 8x^4/3 + ... (Lagrange inversion, DLMF
    # 4.13.5); for |x| <= 1e-20 three terms are exact to 40 digits.
    with mpmath.workdps(50):
        xm = mpmath.mpf(x)
        assert close(functions.LAMBERTW0.mpmath_fn(xm), xm - xm**2 + 3 * xm**3 / 2)


@pytest.mark.parametrize("x", [-1e-300, -5e-324, -1e-20])
def test_lambertwm1_tiny_x_matches_asymptotic_expansion(x):
    # W-1(x) = L1 - L2 + L2/L1 + L2 (L2 - 2) / (2 L1^2) + O((L2/L1)^3) with
    # L1 = ln(-x), L2 = ln(-L1) (DLMF 4.13.11): at L1 below -46 the omitted
    # terms are below 1e-3 of W, so this only pins the branch and the
    # leading digits.
    with mpmath.workdps(50):
        l1 = mpmath.log(-mpmath.mpf(x))
        l2 = mpmath.log(-l1)
        approx = l1 - l2 + l2 / l1 + l2 * (l2 - 2) / (2 * l1**2)
        assert close(functions.LAMBERTWM1.mpmath_fn(mpmath.mpf(x)), approx, digits=3)


def test_real_lambertw_grids_and_tags():
    w0 = [x for (x,) in functions.LAMBERTW0.grid()]
    wm1 = [x for (x,) in functions.LAMBERTWM1.grid()]
    assert sorted(w0) == w0 and len(set(w0)) == len(w0) == 300
    assert sorted(wm1) == wm1 and len(set(wm1)) == len(wm1) == 106
    # The double nearest -1/e is below -1/e, so it is tagged; the next one up
    # is above it.
    assert functions._neg_inv_e() == _NEAREST_NEG_INV_E
    up = math.nextafter(_NEAREST_NEG_INV_E, 0.0)
    for spec, grid in ((functions.LAMBERTW0, w0), (functions.LAMBERTWM1, wm1)):
        assert {_NEAREST_NEG_INV_E, up} <= set(grid)
        assert spec.input_tags(_NEAREST_NEG_INV_E) == [POLE]
        assert spec.input_tags(up) == []
    assert [x for x in w0 if functions.LAMBERTW0.input_tags(x)] == [
        -1e300,
        -1e10,
        -1.0,
        -0.5,
        -0.375,
        _NEAREST_NEG_INV_E,
    ]
    assert [x for x in wm1 if functions.LAMBERTWM1.input_tags(x)] == [
        -1.0,
        -0.5,
        -0.375,
        _NEAREST_NEG_INV_E,
        0.0,
        5e-324,
        0.5,
        1.0,
    ]
    assert {5e-324, -5e-324, 1.7976931348623157e308} <= set(w0)


def test_real_lambertw_scipy_has_no_real_value_outside_the_domain():
    assert math.isnan(functions.LAMBERTW0.scipy_fn(-0.5))
    assert math.isnan(functions.LAMBERTWM1.scipy_fn(0.5))
    assert functions.LAMBERTW0.scipy_fn(1.0) == pytest.approx(0.5671432904097838, rel=1e-15)


def test_lambertw_satisfies_its_defining_equation_on_its_branch():
    # w e^w = z, and w on branch k (Corless et al. 1996, section 4). For
    # |z| >= 100 (every k = +-1 point) W_k is within about |ln L / L| < 0.4 of
    # L - ln L with L = ln z + 2 pi i k (eq. 4.20), while the other solutions
    # of w e^w = z are about 2 pi away. Below that (k = 0 only) the other
    # solutions have Re w < -1 (W-1 on its real segment), |Im w| > pi, or Im w
    # of the opposite sign to y (W-1 and W1 next to the cut).
    with mpmath.workdps(30):
        for k, x, y in functions.LAMBERTW.grid():
            re, im = functions.LAMBERTW.mpmath_fn(*mp(k, x, y))
            w, z = mpmath.mpc(re, im), mpmath.mpc(x, y)
            assert abs(w * mpmath.exp(w) - z) <= abs(z) * mpmath.mpf(10) ** -25, (k, x, y)
            if abs(z) >= 100:
                big_l = mpmath.log(z) + 2j * mpmath.pi * k
                assert abs(w - (big_l - mpmath.log(big_l))) < 0.4, (k, x, y)
            else:
                assert k == 0 and abs(im) < mpmath.pi and re > -1, (k, x, y)
                assert mpmath.sign(im) == mpmath.sign(y), (k, x, y)


def test_lambertw_parts_have_the_signs_the_tolerance_reason_states():
    # Re W > 0, and Im W has the sign of y (k = 0) or of k, 0 only on the
    # positive real axis for k = 0.
    with mpmath.workdps(30):
        for k, x, y in functions.LAMBERTW.grid():
            re, im = functions.LAMBERTW.mpmath_fn(*mp(k, x, y))
            expected = mpmath.sign(y) if k == 0 else mpmath.sign(k)
            assert re > 0 or (x == 0 and y == 0), (k, x, y)
            assert mpmath.sign(im) == expected, (k, x, y)


@pytest.mark.parametrize("x", [0.25, 1.0, 1e8, 1e20, 1e300, 1.7976931348623157e308])
def test_lambertw_near_real_axis_matches_first_order_expansion(x):
    # W0(x + iy) = W0(x) + iy W0'(x) + O(y^2) with W0'(x) = W0 / (x (1 + W0))
    # (differentiate w e^w = x): at y = 1e-300 the O(y^2) term is far below
    # the 40 digits compared, so the tiny imaginary part tests the extra
    # digits off the axis. This is also the second opinion where SciPy's
    # imaginary part is wrong.
    y = mpmath.mpf(1e-300)
    with mpmath.workdps(80):
        w = mpmath.lambertw(mpmath.mpf(x))
        im = y * w / (x * (1 + w))
    with mpmath.workdps(50):
        re_got, im_got = functions.LAMBERTW.mpmath_fn(mpmath.mpf(0), mpmath.mpf(x), y)
        assert close(re_got, w) and close(im_got, im)


@pytest.mark.parametrize("y", [5e-324, 1e-100, 1e-20])
def test_lambertw_imaginary_axis_matches_maclaurin_series(y):
    # W0(z) = z - z^2 + 3z^3/2 - 8z^4/3 + ... at z = iy: Re W0 = y^2 - 8y^4/3
    # + ..., Im W0 = y - 3y^3/2 + ... (both exact to 40 digits for
    # y <= 1e-20). Re W0 is far below |W0| here, so this tests the extra
    # digits for the smaller part.
    with mpmath.workdps(50):
        ym = mpmath.mpf(y)
        re, im = functions.LAMBERTW.mpmath_fn(mpmath.mpf(0), mpmath.mpf(0), ym)
        assert close(re, ym**2 - 8 * ym**4 / 3) and close(im, ym - 3 * ym**3 / 2)


@pytest.mark.parametrize(
    "k, x, y", [(0, 1.0, 1.0), (1, 100.0, -4.0), (-1, -1e8, 1e-20), (0, -4.0, 1e20)]
)
def test_lambertw_matches_findroot(k, x, y):
    # The root of w e^w = z found by mpmath's secant method from the
    # asymptotic start log z + 2 pi i k - log(log z + 2 pi i k), a different
    # algorithm from mpmath's lambertw (Halley's iteration from its own
    # start).
    with mpmath.workdps(60):
        z = mpmath.mpc(x, y)
        lk = mpmath.log(z) + 2j * mpmath.pi * k
        root = mpmath.findroot(lambda w: w * mpmath.exp(w) - z, lk - mpmath.log(lk))
    with mpmath.workdps(50):
        re, im = functions.LAMBERTW.mpmath_fn(*mp(k, x, y))
        assert close(re, root.real) and close(im, root.imag)


def test_lambertw_grid_is_the_region_of_its_tolerance_reason():
    grid = functions.LAMBERTW.grid()
    assert len(set(grid)) == len(grid) == 1821
    assert {k for k, _, _ in grid} == {-1.0, 0.0, 1.0}
    assert not any(y == 0 and x < 0 for _, x, y in grid)
    with mpmath.workdps(30):
        for k, x, y in grid:
            r = mpmath.sqrt(mpmath.mpf(x) ** 2 + mpmath.mpf(y) ** 2)
            assert (x >= 0 or r > mpmath.pi / 2) if k == 0 else r > 3 * mpmath.pi
    assert {
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 5e-324),
        (0.0, 1e300, 1.0),
        (1.0, -1e300, 1e100),
        (-1.0, 1.7976931348623157e308, -1.7976931348623157e308),
    } <= set(grid)


@pytest.mark.parametrize(
    "x, y", [(0.1, -0.2), (1.0, -1.0), (-3.0, -0.5), (0.5, -5.0), (2.0, -1.35), (-3.24, -2.78)]
)
def test_faddeeva_lower_matches_kummer_function(x, y):
    # As test_faddeeva_matches_kummer_function, below the real axis and next to
    # two of the zeros.
    with mpmath.workdps(150):
        z = mpmath.mpc(x, y)
        m = mpmath.hyp1f1(0.5, 1.5, z * z)
        route = mpmath.exp(-z * z) * (1 + 2j * z / mpmath.sqrt(mpmath.pi) * m)
    with mpmath.workdps(50):
        (w,) = functions.FADDEEVA_LOWER.mpmath_fn(*mp(x, y))
        assert close(w.real, route.real) and close(w.imag, route.imag)


@pytest.mark.parametrize("x, y", [(5.0, -8.0), (1e3, -1e-300), (30.0, -30.0), (-100.0, -3.0)])
def test_faddeeva_lower_matches_complex_erfc(x, y):
    # exp(-z^2) erfc(-iz) directly, without the step to the upper half plane.
    with mpmath.workdps(900):
        z = mpmath.mpc(x, y)
        direct = mpmath.exp(-z * z) * mpmath.erfc(-1j * z)
    with mpmath.workdps(50):
        (w,) = functions.FADDEEVA_LOWER.mpmath_fn(*mp(x, y))
        assert close(w.real, direct.real) and close(w.imag, direct.imag)


def test_faddeeva_zeros_are_the_first_five():
    # Each listed point is within 1e-9 of a root of w, and the number of zeros
    # with 0 < x < 4.3, -4 < y < 0 is five (the argument principle, w' = -2 z w + 2i /
    # sqrt(pi), DLMF 7.10.2).
    def w(z):
        return functions._mp_faddeeva_lower(z.real, z.imag)[0]

    with mpmath.workdps(20):
        for x0, y0 in functions._FADDEEVA_ZEROS:
            root = mpmath.findroot(w, mpmath.mpc(x0, y0))
            assert abs(root - mpmath.mpc(x0, y0)) < 1e-9 and abs(w(root)) < 1e-15
        corners = [mpmath.mpc(*c) for c in ((0.01, -4), (4.3, -4), (4.3, -0.01), (0.01, -0.01))]
        path = [*corners, corners[0]]
        turns = mpmath.mpf(0)
        for a, b in itertools.pairwise(path):
            steps = [w(a + (b - a) * mpmath.mpf(i) / 200) for i in range(201)]
            turns += mpmath.fsum(mpmath.arg(q / p) for p, q in itertools.pairwise(steps))
        assert round(float(turns / (2 * mpmath.pi)), 6) == 5


def test_faddeeva_lower_loss_covers_a_double_evaluation():
    # 2 exp(-z^2) - w(-z) in doubles, with the correctly rounded w(-z), stays
    # within the loss computed for every grid point, which is at most 800 units of
    # 2^-53, below the tolerance.
    spec = functions.FADDEEVA_LOWER
    assert functions._FADDEEVA_LOWER_LOSS * 2.0**-53 < spec.tolerance
    points = _data_points("faddeeva_lower")
    assert len(points) == len({p for p, _ in points}) == 1223
    checked = 0
    for (x, y), record in points:
        assert y < 0 and y * y - x * x <= 709
        exponent = (y - x) * (y + x)
        if exponent < -745:  # exp(-z^2) is 0 in doubles
            continue
        true = complex(*record["mpmath"]["w"])
        with mpmath.workdps(30):
            w = complex(*(to_f64(v) for v in functions._mp_faddeeva(*mp(-x, -y))))
        e = 2 * math.exp(exponent)
        got = complex(e * math.cos(2 * x * y), -e * math.sin(2 * x * y)) - w
        loss = functions._faddeeva_lower_loss(x, y)
        assert loss <= functions._FADDEEVA_LOWER_LOSS
        assert abs(got - true) <= loss * 2.0**-53 * abs(true), (x, y)
        checked += 1
    assert checked > 700
    # The rule leaves out the closest points to a zero.
    x0, y0 = functions._FADDEEVA_ZEROS[0]
    assert functions._faddeeva_lower_loss(x0 + 0.001, y0) > functions._FADDEEVA_LOWER_LOSS


def _lambertw_range(k, w):
    """Whether w lies inside the range of W_k for k = -1, 0, 1 (Corless et al. 1996,
    section 4): the ranges are separated by the curves xi = -eta cot(eta)."""
    if k == -1:
        return _lambertw_range(1, mpmath.conj(w))
    xi, eta = w.real, w.imag
    curve = -eta * mpmath.cot(eta)
    if k == 0:
        return abs(eta) < mpmath.pi and xi > curve
    if eta <= mpmath.pi:
        return eta > 0 and xi < curve
    return eta <= 2 * mpmath.pi or (eta < 3 * mpmath.pi and xi > curve)


def test_lambertw_near_satisfies_its_defining_equation_on_its_branch():
    spec = functions.LAMBERTW_NEAR
    with mpmath.workdps(30):
        for k, x, y in spec.grid():
            (w,) = spec.mpmath_fn(*mp(k, x, y))
            z = mpmath.mpc(x, y)
            assert abs(w * mpmath.exp(w) - z) <= abs(z) * mpmath.mpf(10) ** -13, (k, x, y)
            if abs(y) < 1e-16:
                # Closer to the edge of the range than 30 digits show: the same
                # branch as at the distance 1e-16, which is on the same side.
                side = mpmath.mpf("1e-16") * (1 if y > 0 else -1)
                if y == 0 or abs(z) < 1e-14:  # inside the range, not near an edge
                    assert k != 0 or abs(w) < 1e-13, (k, x, y)
                    side = mpmath.mpf(y)
                (moved,) = spec.mpmath_fn(mpmath.mpf(k), mpmath.mpf(x), side)
                assert abs(moved - w) < 1e-6, (k, x, y)
                w = moved if y != 0 and abs(z) >= 1e-14 else w
                if abs(z) < 1e-14 and k != 0:
                    # W_k is about L - log L with L = log z + 2 pi i k.
                    big_l = mpmath.log(z) + 2j * mpmath.pi * k
                    if k * (big_l.imag) > 1e-3:
                        assert abs(w - (big_l - mpmath.log(big_l))) < 0.2, (k, x, y)
                    continue
                if k == 0 and abs(z) < 1e-14:
                    continue
            assert _lambertw_range(int(k), w), (k, x, y, w)


@pytest.mark.parametrize("j", [4, 8, 12, 16])
def test_lambertw_near_branch_point_matches_its_series(j):
    # W = -1 + p - p^2/3 + 11 p^3/72 - 43 p^4/540 + ..., p = sqrt(2 (e z + 1)) for k = 0,
    # and -sqrt for k = 1 below and k = -1 above the real axis (Corless et al., 4.22).
    spec = functions.LAMBERTW_NEAR
    d = mpmath.mpf(10) ** -j
    for dx, dy in functions._LAMBERTW_NEAR_DIRECTIONS:
        x, y = functions._neg_inv_e(dx * d), dy * float(f"1e-{j}")
        for k in (0, -dy):
            assert (float(k), x, y) in spec.grid()
            with mpmath.workdps(60):
                p = mpmath.sqrt(2 * (mpmath.e * mpmath.mpc(x, y) + 1)) * (1 if k == 0 else -1)
                series = -1 + p - p**2 / 3 + 11 * p**3 / 72 - 43 * p**4 / 540
                (w,) = spec.mpmath_fn(*mp(k, x, y))
                assert abs(w - series) < abs(p) ** 5 / 10


def test_lambertw_near_grid_is_what_lambertw_leaves_out():
    grid = functions.LAMBERTW_NEAR.grid()
    assert len(grid) == len(set(grid)) == 1910
    assert not set(grid) & set(functions.LAMBERTW.grid())
    with mpmath.workdps(30):
        for k, x, y in grid:
            assert y != 0 or x > 0
            r = abs(mpmath.mpc(x, y))
            assert (x < 0 and r <= mpmath.pi / 2) if k == 0 else r <= 3 * mpmath.pi


@pytest.mark.parametrize(
    "a, b, exact",
    [
        # B(1, b) = 1/b (integrate the definition), also for b at both ends of the grid.
        (1.0, 1e300, lambda a, b: 1 / b),
        (1.0, 1.7976931348623157e308, lambda a, b: 1 / b),
        (1e-300, 1.0, lambda a, b: 1 / a),
        # B(m, n) = (m-1)! (n-1)! / (m+n-1)! for integers, here with b huge.
        (10.0, 10.0, lambda a, b: mpmath.factorial(9) ** 2 / mpmath.factorial(19)),
        (2.0, 1e15, lambda a, b: 1 / (b * (b + 1))),
        (3.0, 1e300, lambda a, b: 2 / (b * (b + 1) * (b + 2))),
        # B(a, 1 - a) = pi / sin(pi a) (DLMF 5.12.1 with 5.5.3).
        (0.5, 0.5, lambda a, b: mpmath.pi),
        (0.25, 0.75, lambda a, b: mpmath.pi * mpmath.sqrt(2)),
    ],
)
def test_beta_matches_closed_forms(a, b, exact):
    with mpmath.workdps(50):
        a, b = mp(a, b)
        assert close(functions.BETA.mpmath_fn(a, b), exact(a, b))


@pytest.mark.parametrize("a, b", [(2.5, 7.5), (0.1, 1000.0), (1e-10, 171.5), (20.5, 1e4)])
def test_beta_matches_mpmath_beta_where_a_plus_b_is_exact(a, b):
    # mpmath.beta, a gamma-function product, is a different route; it is
    # right where a + b is exact at the working precision.
    with mpmath.workdps(50):
        a, b = mp(a, b)
        assert mpmath.fadd(a, b) == mpmath.fadd(a, b, exact=True)
        assert close(functions.BETA.mpmath_fn(a, b), mpmath.beta(a, b))


def test_beta_matches_the_integral():
    # B(a, b) = int_0^1 t^(a-1) (1-t)^(b-1) dt (DLMF 5.12.1).
    with mpmath.workdps(50):
        a, b = mp(2.5, 7.5)
        integral = mpmath.quad(lambda t: t ** (a - 1) * (1 - t) ** (b - 1), [0, 1])
        assert close(functions.BETA.mpmath_fn(a, b), integral, digits=35)


@pytest.mark.parametrize(
    "a, b, approx",
    [
        # Gamma(b) / Gamma(b + 1/2) = b^(-1/2) (1 - 1/(8b) + ...) (DLMF 5.11.13), so
        # B(1/2, b) = sqrt(pi / b) to about 300 digits at the largest double.
        (0.5, 1.7976931348623157e308, lambda a, b: mpmath.sqrt(mpmath.pi / b)),
        # Gamma(a) = 1/a - gamma + O(a) and Gamma(b) / Gamma(a + b) = b^-a (1 + O(a/b))
        # (DLMF 5.7.1, 5.11.12): B(a, b) = 1/a to about 290 digits at a = 1e-300 even
        # though a + b = 1e300 + 1e-300 needs 600 digits.
        (1e-300, 1e300, lambda a, b: 1 / a),
    ],
)
def test_beta_matches_asymptotics_at_the_grid_extremes(a, b, approx):
    with mpmath.workdps(50):
        a, b = mp(a, b)
        assert close(functions.BETA.mpmath_fn(a, b), approx(a, b))


def test_mpmath_beta_is_wrong_where_a_plus_b_rounds():
    # Why the dataset has its own route: mpmath.beta forms a + b at the
    # working precision, so B(1e300, 1) comes out as 1 at 50 and 100 digits.
    for dps in (50, 100):
        with mpmath.workdps(dps):
            a, b = mp(1e300, 1.0)
            assert mpmath.beta(a, b) == 1
            assert close(functions.BETA.mpmath_fn(a, b), 1 / a)


def test_beta_grid_is_unordered_pairs():
    grid = functions.BETA.grid()
    args = functions._BETA_ARGS
    assert len(grid) == len(args) * (len(args) + 1) // 2 == 666
    assert all(a <= b for a, b in grid)
    assert {a for a, _ in grid} == set(args) == {b for _, b in grid}


MAX_DOUBLE = 1.7976931348623157e308


@pytest.mark.parametrize(
    "a, b, exact",
    [
        # ln B(a, 1) = -ln a (B(1, b) = 1/b), at both ends of the grid.
        (5e-324, 1.0, lambda a, b: -mpmath.log(a)),
        (1.0, 1e300, lambda a, b: -mpmath.log(b)),
        (1.0, MAX_DOUBLE, lambda a, b: -mpmath.log(b)),
        # ln B(1, 1) = 0 exactly.
        (1.0, 1.0, lambda a, b: mpmath.mpf(0)),
        # B(2, b) = 1/(b (b + 1)) and B(3, b) = 2/(b (b + 1) (b + 2)), b huge.
        (2.0, 1e15, lambda a, b: -mpmath.log(b * (b + 1))),
        (3.0, 1e300, lambda a, b: mpmath.log(2 / (b * (b + 1) * (b + 2)))),
        # B(m, n) = (m-1)! (n-1)! / (m+n-1)! for integers.
        (10.0, 10.0, lambda a, b: mpmath.log(mpmath.factorial(9) ** 2 / mpmath.factorial(19))),
        # B(a, 1 - a) = pi / sin(pi a) (DLMF 5.12.1 with 5.5.3).
        (0.5, 0.5, lambda a, b: mpmath.log(mpmath.pi)),
        (0.25, 0.75, lambda a, b: mpmath.log(mpmath.pi * mpmath.sqrt(2))),
    ],
)
def test_betaln_matches_closed_forms(a, b, exact):
    with mpmath.workdps(50):
        a, b = mp(a, b)
        got, want = functions.BETALN.mpmath_fn(a, b), exact(a, b)
        assert got == want if want == 0 else close(got, want)


@pytest.mark.parametrize(
    "a, b", [(2.5, 7.5), (0.1, 1000.0), (1e-10, 171.5), (20.5, 1e4), (0.25, 171.5), (0.75, 1.5)]
)
def test_betaln_matches_the_log_of_mpmath_beta_where_a_plus_b_is_exact(a, b):
    # mpmath.beta is a gamma-function product, a different route; it is right
    # where a + b is exact. (0.25, 171.5) and (0.75, 1.5) are the grid's two
    # points with the smallest nonzero |ln B| (0.00242 and 0.0424).
    with mpmath.workdps(50):
        a, b = mp(a, b)
        assert mpmath.fadd(a, b) == mpmath.fadd(a, b, exact=True)
        assert close(functions.BETALN.mpmath_fn(a, b), mpmath.log(mpmath.beta(a, b)))


@pytest.mark.parametrize(
    "a, b, approx",
    [
        # B(1/2, b) = sqrt(pi / b) (1 + O(1/b)) (DLMF 5.11.13).
        (0.5, MAX_DOUBLE, lambda a, b: mpmath.log(mpmath.pi / b) / 2),
        # B(a, b) = 1/a (1 + O(a ln b)) for tiny a (DLMF 5.7.1, 5.11.12).
        (1e-300, 1e300, lambda a, b: -mpmath.log(a)),
        # ln B(a, b) = ln Gamma(b) - b ln a + O(b^2 / a) for a >> b (DLMF 5.11.12).
        (1e10, 1e300, lambda a, b: mpmath.loggamma(a) - a * mpmath.log(b)),
    ],
)
def test_betaln_matches_asymptotics_at_the_grid_extremes(a, b, approx):
    with mpmath.workdps(50):
        a, b = mp(a, b)
        assert close(functions.BETALN.mpmath_fn(a, b), approx(a, b), digits=35)


def test_betaln_overflows_only_at_the_largest_double_pair():
    # ln B(a, a) = -2 a ln 2 + O(ln a) (DLMF 5.12.1 with 5.5.5), about
    # -2.49e308 at a = the largest double; every other grid point is finite.
    with mpmath.workdps(30):
        a = mpmath.mpf(MAX_DOUBLE)
        value = functions.BETALN.mpmath_fn(a, a)
        assert close(value, -2 * a * mpmath.log(2), digits=25)
        assert value < -MAX_DOUBLE
        others = [functions.BETALN.mpmath_fn(*mp(a, b)) for a, b in functions.BETALN.grid()]
        assert sum(abs(v) > MAX_DOUBLE for v in others) == 1


def test_betaln_tolerance_covers_ln_of_an_accurate_beta_near_its_zero():
    # Where B is close to 1, even ln of a B correct to 4 ulps is off by
    # 4 * 2^-53 absolutely, so relatively by 4 * 2^-53 / |ln B|. Apart from
    # B(1, 1) = 1 (ln B exactly 0) the smallest |ln B| on the grid is at
    # (0.25, 171.5), and the tolerance covers it there.
    with mpmath.workdps(30):
        values = {
            (a, b): abs(functions.BETALN.mpmath_fn(*mp(a, b))) for a, b in functions.BETALN.grid()
        }
    zeros = [ab for ab, v in values.items() if v == 0]
    assert zeros == [(1.0, 1.0)]
    smallest = min((v, ab) for ab, v in values.items() if v != 0)
    assert smallest[1] == (0.25, 171.5)
    assert 1.8e-13 < 4 * 2.0**-53 / smallest[0] <= functions.BETALN.tolerance


def test_betaln_grid_is_the_beta_grid():
    assert functions.BETALN.grid() == functions.BETA.grid()


def _binom_by_product(n, k):
    # binom(n, k) for an integer k >= 0 as the exact rational product
    # prod_{i=1..k} (n - k + i) / i (DLMF 26.3.1's falling-factorial form,
    # valid for any n): every double is p / q with q a power of 2, so the
    # numerator prod (p - (k - i) q) and the denominator q^k k! are exact
    # integers.
    p, q = Fraction(n).as_integer_ratio()
    k = int(k)
    numerator = math.prod(p - (k - i) * q for i in range(1, k + 1))
    return Fraction(numerator, q**k * math.factorial(k))


def test_binom_matches_the_exact_product_for_integer_k():
    # Every grid point with an integer k from 0 to 100 and no tag that does
    # not overflow.
    checked = 0
    with mpmath.workdps(50):
        for n, k in functions.BINOM.grid():
            if k < 0 or k != int(k) or k > 100 or functions._binomcoef_tags(n, k):
                continue
            exact = _binom_by_product(n, k)
            want = mpmath.mpf(exact.numerator) / exact.denominator
            got = functions.BINOM.mpmath_fn(*mp(n, k))
            if abs(want) > MAX_DOUBLE:
                continue  # an overflow point; the tag rule handles it
            assert got == want if want == 0 else close(got, want), (n, k)
            checked += 1
    assert checked == 353  # 380 points, 27 of them overflow


def test_binom_at_negative_whole_n_matches_the_exact_integer():
    # n (n - 1) ... (n - k + 1) / k! = (-1)^k C(k - n - 1, k) (DLMF 1.2.6 with
    # 26.3.1: factor -1 out of each of the k factors), an ordinary binomial
    # coefficient of whole numbers, exact with math.comb. All 22 grid points,
    # k = 1e5 among them.
    checked = 0
    with mpmath.workdps(50):
        for n, k in functions.BINOM.grid():
            if n not in (-1.0, -5.0) or functions._binomcoef_tags(n, k):
                continue
            m, h = int(n), int(k)
            exact = (-1) ** h * math.comb(h - m - 1, h)
            assert functions.BINOM.mpmath_fn(*mp(n, k)) == exact, (n, k)
            checked += 1
    assert checked == 22
    assert _binom_by_product(-5.0, 3.0) == -35


@pytest.mark.parametrize(
    "n, k", [(2.5, 0.5), (10.5, 3.75), (0.5, 0.25), (100.0, 50.5), (20.0, 10.5), (5.0, 2.5)]
)
def test_binom_matches_the_euler_integral(n, k):
    # 1 / binom(n, k) = (n + 1) B(k + 1, n - k + 1)
    #                 = (n + 1) int_0^1 t^k (1 - t)^(n - k) dt (DLMF 5.12.1)
    # for k > -1 and n - k > -1.
    with mpmath.workdps(50):
        n, k = mp(n, k)
        integral = mpmath.quad(lambda t: t**k * (1 - t) ** (n - k), [0, 0.5, 1])
        assert close(functions.BINOM.mpmath_fn(n, k), 1 / ((n + 1) * integral), digits=30)


@pytest.mark.parametrize(
    "n, k",
    [(-0.5, 0.25), (-2.5, 3.75), (-10.25, 50.5), (-100.5, 1000.5), (-1e-9, 0.5), (1e-9, 0.5),
     (1e-9, 0.25), (3e-8, 3.75), (1e-12, 0.5), (0.5, 1e5), (30.25, 1e5), (-0.5, 1e5)],
)  # fmt: skip
def test_binom_matches_the_reflection_formula(n, k):
    # For non-integer n, reflecting Gamma(n + 1) and Gamma(n - k + 1) (DLMF
    # 5.5.3) gives binom(n, k) = sin(pi (n - k)) / (sin(pi n) (k - n) B(k + 1, -n)),
    # with B from mpmath.beta, right where its arguments' sum is exact.
    with mpmath.workdps(50):
        n, k = mp(n, k)
        assert mpmath.fadd(k + 1, -n) == mpmath.fadd(k + 1, -n, exact=True)
        route = mpmath.sinpi(n - k) / (mpmath.sinpi(n) * (k - n) * mpmath.beta(k + 1, -n))
        assert close(functions.BINOM.mpmath_fn(n, k), route)


def test_binom_matches_the_exact_form_for_whole_n_and_half_integer_k():
    # For whole n >= 0 and half-integer k > n, reflecting Gamma(n - k + 1)
    # (DLMF 5.5.3) gives binom(n, k) = n! sin(pi (k - n)) / (pi poch(k - n, n + 1)):
    # sin is +-1 and the rest is an exact rational, so only pi is rounded.
    checked = 0
    with mpmath.workdps(50):
        for n, k in functions.BINOM.grid():
            if not (0 <= n <= 1000 and n == math.floor(n) and k > n and (2 * k) % 2 == 1):
                continue
            m, h = int(n), Fraction(k)
            poch = math.prod(h - m + j for j in range(m + 1))
            sign = 1 if math.floor(k - n) % 2 == 0 else -1
            ratio = Fraction(math.factorial(m)) / poch
            route = sign * mpmath.mpf(ratio.numerator) / ratio.denominator / mpmath.pi
            assert close(functions.BINOM.mpmath_fn(*mp(n, k)), route)
            checked += 1
    assert checked == 28


@pytest.mark.parametrize("n, k", [(1e300, 0.5), (1e100, 3.75), (1e50, 10.5), (1e20, -2.5)])
def test_binom_matches_the_large_n_expansion(n, k):
    # Gamma(n + 1) / Gamma(n - k + 1) = n^k (1 + k (k - 1) ... ): to first
    # order binom(n, k) = n^k / Gamma(k + 1) (1 + k (1 - k) / (2 n)) (DLMF
    # 5.11.13 with a = 1, b = 1 - k), the rest O(k^4 / n^2), below 1e-36 here.
    with mpmath.workdps(50):
        n, k = mp(n, k)
        approx = n**k / mpmath.gamma(k + 1) * (1 + k * (1 - k) / (2 * n))
        assert close(functions.BINOM.mpmath_fn(n, k), approx, digits=35)


@pytest.mark.parametrize("k", [0.5, 3.75, 1000.5, -0.5])
def test_binom_matches_its_value_at_n_zero_for_tiny_n(k):
    # binom(0, k) = 1 / (Gamma(k + 1) Gamma(1 - k)) = sin(pi k) / (pi k) (DLMF
    # 5.5.3), and binom(n, k) = binom(0, k) (1 + O(n)): at n = 1e-300 the two
    # agree to about 297 digits.
    with mpmath.workdps(50):
        n, k = mp(1e-300, k)
        assert close(functions.BINOM.mpmath_fn(n, k), mpmath.sinpi(k) / (mpmath.pi * k))


@pytest.mark.parametrize("n, k", [(0.5, -1.0), (0.5, 1.5), (2.0, 3.0), (-10.25, 3.75), (0.0, 25.0)])
def test_binom_is_exactly_zero_where_one_over_gamma_is(n, k):
    # 1 / Gamma(k + 1) or 1 / Gamma(n - k + 1) is 0 at a non-positive
    # integer argument, and Gamma(n + 1) is finite.
    with mpmath.workdps(50):
        assert functions.BINOM.mpmath_fn(*mp(n, k)) == 0


def test_binom_poles_are_tagged_by_rule():
    assert functions._binomcoef_tags(-1.0, 0.5) == [POLE]
    assert functions._binomcoef_tags(-5.0, -1.0) == [POLE]
    assert functions._binomcoef_tags(-5.0, 2.5) == [POLE]
    # Whole k >= 0: the polynomial of DLMF 1.2.6, not a pole (question 17).
    assert functions._binomcoef_tags(-5.0, 2.0) == []
    assert functions._binomcoef_tags(-1.0, 0.0) == []
    assert functions._binomcoef_tags(-0.5, 1.0) == []
    assert functions._binomcoef_tags(0.0, 1.0) == []
    grid = functions.BINOM.grid()
    assert len(grid) == len(set(grid)) == 38 * 22 == 836
    assert sum(1 for n, k in grid if functions._binomcoef_tags(n, k)) == 22


def test_mpmath_binomial_needs_the_extra_digits():
    # Why the route raises the precision: at 50 digits mpmath.binomial
    # rounds n - k + 1, so binom(1e300, 0.5) and binom(1e-300, 1) come out
    # wrong (the second is 1e-300 exactly by the product).
    with mpmath.workdps(50):
        n, k = mp(1e-300, 1.0)
        assert not close(mpmath.binomial(n, k), n)
        assert close(functions.BINOM.mpmath_fn(n, k), n)
        n, k = mp(1e300, 0.5)
        right = functions.BINOM.mpmath_fn(n, k)
        assert close(right, mpmath.sqrt(n) / mpmath.gamma(1.5), digits=40)
        assert not close(mpmath.binomial(n, k), right)


def _expit_points():
    return [x for (x,) in functions.EXPIT.grid()]


def test_expit_matches_the_tanh_route():
    # expit(x) = (1 + tanh(x / 2)) / 2 (both are 1 / (1 + e^-x)). For x < 0,
    # 1 + tanh(x / 2) cancels to about e^x, so the working precision grows
    # with |x| / ln 10; beyond |x| = 1000 the next test covers the limits.
    spec = functions.EXPIT
    for x in _expit_points():
        if not abs(x) <= 1000:
            continue
        with mpmath.workdps(60 + int(abs(x) / 2.3)):
            route = (1 + mpmath.tanh(mpmath.mpf(x) / 2)) / 2
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn(*mp(x)), route), x


def test_expit_tail_matches_the_series_and_the_ends_are_its_limits():
    # For x < -700, 1 / (1 + e^-x) = e^x - e^(2x) + e^(3x) - ..., and e^(3x)
    # is below 1e-900 relative; beyond |x| = 1000 the result is e^x (below
    # 1e-434) or 1 - e^-x, which round to 0 and 1.
    spec = functions.EXPIT
    with mpmath.workdps(50):
        for x in _expit_points():
            v = spec.mpmath_fn(*mp(x))
            if -1000 <= x < -700:
                e = mpmath.exp(mpmath.mpf(x))
                assert close(v, e - e * e), x
            elif x < -1000:
                assert 0 <= v < mpmath.mpf(10) ** -434 and to_f64(v) == 0.0, x
            elif x > 1000:
                assert to_f64(v) == 1.0 and v <= 1, x


def test_expit_grid_crosses_the_overflow_of_exp_and_the_underflow_to_zero():
    # e^-x overflows below about -709.78 (draft finding 084), and the result
    # is a subnormal number from about -708.4 down to -745.13, then 0.
    points = _expit_points()
    assert len(points) == len(set(points)) == 625
    assert -math.inf in points and math.inf in points and 0.0 in points
    with pytest.raises(OverflowError):
        math.exp(709.79)
    assert math.exp(709.78) < math.inf
    smallest_normal = 2.0**-1022
    with mpmath.workdps(50):
        values = {x: to_f64(functions.EXPIT.mpmath_fn(*mp(x))) for x in points if x < -700}
    assert 0 < values[-745.13] < smallest_normal and values[-745.14] == 0.0
    assert values[-708.0] > smallest_normal > values[-709.0] > 0
    assert sum(1 for v in values.values() if 0 < v < smallest_normal) == 20


def test_logit_matches_the_ratio_at_400_digits():
    # log(p / (1 - p)) at 400 digits, where 1 - p is exact for every double
    # p (it needs at most 1,075 bits) and the log of a ratio within 2.2e-16
    # of 1 still keeps over 380 digits; the route uses atanh near 1/2 and
    # log p - log1p(-p) elsewhere.
    spec = functions.LOGIT
    for (p,) in spec.grid():
        if functions._logit_tags(p):
            continue
        with mpmath.workdps(400):
            pm = mpmath.mpf(p)
            ratio = mpmath.log(pm / (1 - pm))
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn(*mp(p)), ratio), p


def test_logit_routes_agree_where_they_meet():
    # Both of the route's formulas at 1/4, 3/4 and the grid's points between
    # (where log p - log1p(-p) loses at most 16 of 60 digits to cancellation).
    for (p,) in functions.LOGIT.grid():
        if 0.25 <= p <= 0.75:
            with mpmath.workdps(60):
                pm = mpmath.mpf(p)
                logs = mpmath.log(pm) - mpmath.log1p(-pm)
            with mpmath.workdps(50):
                assert close(functions.LOGIT.mpmath_fn(*mp(p)), logs, digits=40), p


def test_logit_is_odd_about_one_half_and_its_poles_are_tagged_by_rule():
    # logit(1 - p) = -logit(p); 1 - p is exact for p in [1/2, 1].
    assert functions._logit_tags(0.0) == functions._logit_tags(1.0) == [POLE]
    assert functions._logit_tags(0.5) == functions._logit_tags(5e-324) == []
    grid = [p for (p,) in functions.LOGIT.grid()]
    assert len(grid) == len(set(grid)) == 351 and min(grid) == 0.0 and max(grid) == 1.0
    with mpmath.workdps(50):
        for p in grid:
            if 0.5 <= p < 1:
                q = 1 - p
                assert q + p == 1.0
                assert close(
                    functions.LOGIT.mpmath_fn(*mp(q)), -functions.LOGIT.mpmath_fn(*mp(p))
                ), p


def test_logit_grid_has_the_doubles_next_to_one_half():
    # Draft finding 142: the ratio p / (1 - p) is rounded before the log, so
    # the points closest to 1/2 carry the largest relative error.
    grid = {p for (p,) in functions.LOGIT.grid()}
    assert {0.49999999999999994, 0.5000000000000001, 0.5000000000000002} <= grid
    assert 0.49999999999999994 == 0.5 - 2.0**-54 and 0.5000000000000001 == 0.5 + 2.0**-53
    assert {math.nextafter(0.3, 0.0), math.nextafter(0.65, 1.0), 1 - 2.0**-53} <= grid


def _inv_boxcox_log(y, lam):
    # E = log1p(lambda y) / lambda (y at lambda = 0), the log of the result.
    with mpmath.workdps(50):
        y, lam = mp(y, lam)
        return y if lam == 0 else mpmath.log1p(lam * y) / lam


def test_inv_boxcox_matches_the_power_at_3000_bits():
    # (1 + lambda y)^(1/lambda) with 1 + lambda y formed exactly: lambda y
    # is at least 2^-2148 in size, so 3,000 bits keep it and 850 more.
    spec = functions.INV_BOXCOX
    for y, lam in spec.grid():
        if lam == 0:
            continue
        with mpmath.workprec(3000):
            ym, lm = mpmath.mpf(y), mpmath.mpf(lam)
            route = (1 + lm * ym) ** (1 / lm)
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn(*mp(y, lam)), route), (y, lam)


def test_inv_boxcox_matches_the_series_for_tiny_lambda_y():
    # log1p(t) / lambda = y (1 - t/2 + t^2/3 - ...) with t = lambda y; for
    # |t| < 1e-3 twenty terms are far below 1e-50 relative. This is the route
    # that does not form lambda y in doubles (draft finding 134).
    spec = functions.INV_BOXCOX
    checked = 0
    for y, lam in spec.grid():
        if not 0 < abs(lam * y) < 1e-3 and not (lam != 0 and y != 0 and lam * y == 0):
            continue
        with mpmath.workdps(60):
            ym, lm = mpmath.mpf(y), mpmath.mpf(lam)
            t = lm * ym
            route = mpmath.exp(ym * mpmath.fsum((-t) ** k / (k + 1) for k in range(20)))
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn(*mp(y, lam)), route), (y, lam)
        checked += 1
    assert checked > 700


def test_inv_boxcox_at_lambda_zero_is_exp_and_matches_finding_134():
    spec = functions.INV_BOXCOX
    with mpmath.workdps(50):
        assert spec.mpmath_fn(*mp(2.0, 0.0)) == mpmath.exp(2)
        # The table of draft finding 134.
        for y, lam, true in [
            (0.3, 5e-324, 1.3498588075760032),
            (1.1, 5e-324, 3.0041660239464334),
            (5.55, 5e-324, 257.23755590577474),
            (1.1, 1e-320, 3.0041660239464334),
            (0.3, 1e-300, 1.3498588075760032),
        ]:
            assert to_f64(spec.mpmath_fn(*mp(y, lam))) == true


def test_inv_boxcox_grid_keeps_one_plus_lambda_y_positive_and_the_tolerance_bound():
    # The tolerance reason: a sound evaluation of e^E, E = log1p(lambda y) /
    # lambda, loses about (3|E| + |y / (1 + lambda y)| + 2) 2^-53; on the grid
    # |E| <= 100.5 and the bound is at most 4.5e-14, below the tolerance.
    spec = functions.INV_BOXCOX
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 1261
    assert all(1 + Fraction(lam) * Fraction(y) > 0 for y, lam in grid)
    # 33 x 41 pairs, of which 1 + lambda y <= 0 removes 92.
    assert 33 * 41 - len(grid) == 92
    worst_e, worst_bound = 0.0, 0.0
    for y, lam in grid:
        e = abs(_inv_boxcox_log(y, lam))
        kappa = abs(Fraction(y) / (1 + Fraction(lam) * Fraction(y)))
        worst_e = max(worst_e, float(e))
        worst_bound = max(worst_bound, (3 * float(e) + float(kappa) + 2) * 2.0**-53)
    assert 100 < worst_e <= 100.51
    assert worst_bound <= 4.5e-14 < spec.tolerance


def _data_points(name):
    """The committed points of a dataset, (inputs, record), for grids that
    are slow to build (hyp2f1's grid computes a loss bound for every point)."""
    lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
    header, records = json.loads(lines[0]), [json.loads(line) for line in lines[1:]]
    return [(tuple(r["in"][n][0] for n in header["inputs"]), r) for r in records]


def test_logsumexp_matches_the_log_of_the_sum():
    # log(sum exp(x_i)) without any shift. A result as small as e^-745 next to
    # 1 needs about 330 extra digits, so 500 are used; the extreme shifts
    # (|x| up to 1.8e308) are exact in the exponent.
    spec = functions.LOGSUMEXP
    checked = 0
    for (x,) in spec.grid():
        if any(math.isinf(v) for v in x):
            continue
        with mpmath.workdps(500):
            route = mpmath.log(mpmath.fsum(mpmath.exp(mpmath.mpf(v)) for v in x))
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn([mpmath.mpf(v) for v in x]), route) or x == (0.0,), x
        checked += 1
    assert checked > 270


def test_logsumexp_of_infinite_elements():
    inf = math.inf
    with mpmath.workdps(50):
        for x, true in [((inf,), inf), ((-inf, -inf), -inf), ((inf, -inf), inf), ((3, -inf), 3)]:
            assert functions._mp_logsumexp([mpmath.mpf(v) for v in x]) == true
    grid = {x for (x,) in functions.LOGSUMEXP.grid()}
    assert {(inf,), (-inf,), (0.0, inf), (-inf, 0.0)} <= grid


def test_logsumexp_loss_bound_holds_and_covers_a_double_evaluation():
    # Every grid point satisfies the rule in the tolerance reason, and a plain
    # double evaluation of max + log m + log1p(s / m) stays within its bound.
    spec = functions.LOGSUMEXP
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 296
    assert functions._LOGSUMEXP_LOSS * 2.0**-53 < spec.tolerance / 2
    for (x,) in grid:
        loss = functions._logsumexp_loss(x)
        assert loss <= functions._LOGSUMEXP_LOSS
        if any(math.isinf(v) for v in x):
            continue
        top = max(x)
        m = x.count(top)
        s = sum(math.exp(v - top) for v in x if v != top)
        got = (math.log1p(s / m) + math.log(m)) + top
        with mpmath.workdps(50):
            true = to_f64(spec.mpmath_fn([mpmath.mpf(v) for v in x]))
        assert abs(got - true) <= (loss + 1) * 2.0**-53 * max(abs(true), 2.0**-1022), x
    # The rule leaves out a full cancellation: log 2 - 0.693...
    assert functions._logsumexp_loss((-math.log(2), -math.log(2))) > 1e6


def test_logsumexp_near_zero_matches_the_log_of_the_sum():
    spec = functions.LOGSUMEXP_NEAR_ZERO
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 286
    # No point is judged by both rules, and all of these cancel.
    assert not set(grid) & set(functions.LOGSUMEXP.grid())
    for (x,) in grid:
        assert functions._logsumexp_loss(x) > functions._LOGSUMEXP_LOSS
        with mpmath.workdps(200):
            route = mpmath.log(mpmath.fsum(mpmath.exp(mpmath.mpf(v)) for v in x))
        with mpmath.workdps(50):
            (y,) = spec.mpmath_fn([mpmath.mpf(v) for v in x])
            assert abs(y - route) <= abs(route) * mpmath.mpf(10) ** -20, x
        (scale,) = spec.scale_fn(x)["y"]
        assert scale == max(-v for v in x) and abs(route) < scale / 50


def test_logsumexp_near_zero_loss_bound_holds_and_covers_a_double_evaluation():
    # The tolerance reason: a sound evaluation is within 200 units of 2^-53 of the
    # largest |x_i|, and a plain double evaluation stays within its bound.
    spec = functions.LOGSUMEXP_NEAR_ZERO
    for (x,) in spec.grid():
        loss = functions._logsumexp_near_zero_loss(x)
        assert loss <= 200
        top = max(x)
        m = x.count(top)
        s = sum(math.exp(v - top) for v in x if v != top)
        got = (math.log1p(s / m) + math.log(m)) + top
        with mpmath.workdps(50):
            true = to_f64(spec.mpmath_fn([mpmath.mpf(v) for v in x])[0])
        assert abs(got - true) <= (loss + 1) * 2.0**-53 * max(-v for v in x), x


def test_comb_matches_pascal_and_the_product():
    # Pascal's rule C(n, k) = C(n - 1, k - 1) + C(n - 1, k) for the whole
    # triangle, and the product of (n - i) / (i + 1) in rational arithmetic
    # for the rest.
    spec = functions.COMB
    row, triangle = [1], {}
    for n in range(68):
        triangle.update({(n, k): c for k, c in enumerate(row)})
        row = [1, *(a + b for a, b in itertools.pairwise(row)), 1]
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 2472
    for n, k in grid:
        high, low = (int(v) for v in spec.mpmath_fn(*mp(n, k)))
        assert 0 <= high < 2**32 and 0 <= low < 2**32
        n, k = int(n), int(k)
        if n < 68:
            true = triangle.get((n, k), 0)
        else:
            true = Fraction(1)
            for i in range(min(k, n - k)):
                true = true * (n - i) / (i + 1)
        assert high * 2**32 + low == true, (n, k)


def test_comb_grid_reaches_the_64_bit_edge():
    # The largest n for each k: the next n overflows 64 bits (or passes 2^53,
    # beyond which not every whole number is a double).
    for k in range(1, 34):
        n = functions._comb_max_n(k)
        assert math.comb(n, k) < 2**64
        assert n == 2**53 or math.comb(n + 1, k) >= 2**64
    assert functions._comb_max_n(33) == 67 and functions._comb_max_n(1) == 2**53


def test_factorial_matches_the_exact_integer_and_overflows_after_170():
    spec = functions.FACTORIAL
    with mpmath.workdps(50):
        for (n,) in spec.grid():
            if n <= 10**4:
                exact = math.factorial(int(n))
                v = to_f64(spec.mpmath_fn(*mp(n)))
                assert v == (float(exact) if n <= 170 else math.inf), n
            else:
                # Stirling's series (DLMF 5.11.1) at log(n!)
                m = mpmath.mpf(n)
                log = (m + 0.5) * mpmath.log(m) - m + mpmath.log(2 * mpmath.pi) / 2
                log += 1 / (12 * m) - 1 / (360 * m**3)
                assert close(mpmath.log(spec.mpmath_fn(m)), log, digits=25), n


def _log_by_atanh(y):
    # log y = 2 atanh((y - 1) / (y + 1)), with digits for y far from 1.
    with mpmath.workdps(700):
        y = mpmath.mpf(y)
        return 2 * mpmath.atanh((y - 1) / (y + 1))


def test_xlogy_matches_the_atanh_route_and_its_definition():
    spec = functions.XLOGY
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 930
    logs = {y: _log_by_atanh(y) for y in {y for _, y in grid} if 0 < y < math.inf}
    with mpmath.workdps(50):
        for x, y in grid:
            tagged = functions._xlogy_tags(x, y)
            assert tagged == ([POLE] if x != 0 and y <= 0 else [])
            if x == 0:
                assert spec.mpmath_fn(*mp(x, y)) == 0
            elif y == math.inf:
                assert spec.mpmath_fn(*mp(x, y)) == math.copysign(math.inf, x)
            elif not tagged:
                assert close(spec.mpmath_fn(*mp(x, y)), x * logs[y]), (x, y)


def test_entr_matches_the_atanh_route_and_its_definition():
    spec = functions.ENTR
    grid = [x for (x,) in spec.grid()]
    assert len(grid) == len(set(grid)) == 384
    with mpmath.workdps(50):
        for x in grid:
            v = spec.mpmath_fn(*mp(x))
            if x < 0 or x == math.inf:
                assert v == -math.inf, x
            elif x == 0:
                assert v == 0
            else:
                assert close(v, -mpmath.mpf(x) * _log_by_atanh(x)), x
        # x log x passes the largest double between these two grid points
        assert to_f64(spec.mpmath_fn(*mp(2.55e305))) > -math.inf
        assert to_f64(spec.mpmath_fn(*mp(2.56e305))) == -math.inf


def test_ellipk_matches_the_hypergeometric_series_and_the_agm():
    # K(m) = (pi / 2) 2F1(1/2, 1/2; 1; m) (DLMF 19.5.1), summed term by term
    # for |m| <= 0.95; for the rest pi / (2 agm(1, sqrt(1 - m))) (DLMF 19.8.5)
    # with the AGM iterated here.
    spec = functions.ELLIPK
    grid = [m for (m,) in spec.grid()]
    assert len(grid) == len(set(grid)) == 269
    for m in grid:
        if m == 1 or m == -math.inf:
            continue
        with mpmath.workdps(60):
            mm = mpmath.mpf(m)
            if abs(m) <= 0.95:
                term = total = mpmath.mpf(1)
                k = 0
                while abs(term) > mpmath.mpf(10) ** -58:
                    term *= ((k + mpmath.mpf(0.5)) / (k + 1)) ** 2 * mm
                    total += term
                    k += 1
                route = mpmath.pi / 2 * total
            else:
                a, g = mpmath.mpf(1), mpmath.sqrt(1 - mm)
                while abs(a - g) > a * mpmath.mpf(10) ** -58:
                    a, g = (a + g) / 2, mpmath.sqrt(a * g)
                route = mpmath.pi / (2 * a)
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn(*mp(m)), route), m


def test_ellipk_ends_and_conditioning():
    # K ~ log(16 / (1 - m)) / 2 next to m = 1 (DLMF 19.12.1) and
    # K ~ log(-16 m) / (2 sqrt(-m)) for m -> -inf; |(1 - m) K' / K| <= 1/2.
    spec = functions.ELLIPK
    assert functions._ellipk_tags(1.0) == [POLE] and functions._ellipk_tags(0.5) == []
    with mpmath.workdps(50):
        m = 1 - mpmath.mpf(2) ** -53
        assert close(spec.mpmath_fn(m), mpmath.log(16 * mpmath.mpf(2) ** 53) / 2, digits=14)
        m = -mpmath.mpf(1e300)
        assert close(spec.mpmath_fn(m), mpmath.log(-16 * m) / (2 * mpmath.sqrt(-m)))
        assert spec.mpmath_fn(-mpmath.inf) == 0
        for (m,) in spec.grid():
            if m in (0.0, 1.0, -math.inf):
                continue
            m = mpmath.mpf(m)
            k = mpmath.ellipk(m)
            # (1 - m) K'(m) = (E - (1 - m) K) / (2 m) (DLMF 19.4.1)
            assert abs((mpmath.ellipe(m) - (1 - m) * k) / (2 * m * k)) <= 0.5 + 1e-10, m


def test_hyp2f1_matches_the_series_and_connection_formulas():
    # The transformations written out in functions.py (they do not call
    # mpmath's hyp2f1) at 70 digits: every route that applies, at every 9th
    # untagged point. The connection formula cancels up to about 7 digits next
    # to the integer case (c = 1.0000001) and 6 next to z = 1.
    points = [p for p, r in _data_points("hyp2f1") if "tags" not in r]
    assert len(points) == 5516
    seen = 0
    for a, b, c, z in points[::9]:
        with mpmath.workdps(70):
            routes = [v for v, _ in functions._hyp2f1_routes(*mp(a, b, c, z))]
        with mpmath.workdps(50):
            v = functions._mp_hyp2f1(*mp(a, b, c, z))
            for route in routes:
                assert close(v, route, digits=30), (a, b, c, z)
        seen += len(routes)
    assert seen > 1000


def test_hyp2f1_matches_eulers_integral():
    # DLMF 15.6.1 for c > b > 0, by quadrature after t = u^2 (3 - 2u), which
    # softens the end-point powers.
    for a, b, c, z in [
        (0.25, 0.5, 2.0, 0.95), (3.0, 1.0, 3.5, -10.0), (8.0, 1.7, 6.7, -0.5),
        (1.0, 1.0, 2.0, 0.999), (-0.5, 3.0, 15.0, 0.7), (1.7, 3.0, 6.7, -100.0),
    ]:  # fmt: skip
        with mpmath.workdps(30):
            am, bm, cm, zm = mp(a, b, c, z)

            def f(u, am=am, bm=bm, cm=cm, zm=zm):
                t = u * u * (3 - 2 * u)
                rest = (1 - u) ** 2 * (1 + 2 * u)  # 1 - t
                weight = 6 * u * (1 - u)
                return t ** (bm - 1) * rest ** (cm - bm - 1) * (1 - zm * t) ** -am * weight

            route = mpmath.quad(f, [0, 0.1, 0.5, 0.9, 0.99, 1])
            route *= mpmath.gamma(cm) / (mpmath.gamma(bm) * mpmath.gamma(cm - bm))
            assert close(functions._mp_hyp2f1(am, bm, cm, zm), route, digits=18), (a, b, c, z)


def test_hyp2f1_closed_forms_and_gauss_theorem():
    with mpmath.workdps(50):
        for z in mp(-100.0, -0.5, 0.3, 0.95, 0.999):
            # DLMF 15.4.1, 15.4.6 and K(m)
            assert close(functions._mp_hyp2f1(1, 1, 2, z), -mpmath.log1p(-z) / z)
            assert close(functions._mp_hyp2f1(3, 0.5, 0.5, z), (1 - z) ** -3)
            half = mpmath.mpf(0.5)
            k = mpmath.pi / 2 * functions._mp_hyp2f1(half, half, 1, z)
            assert close(k, mpmath.ellipk(z))
        # DLMF 15.4.20 at z = 1, and Chu-Vandermonde for a polynomial
        a, b, c = mp(0.25, 0.5, 3.5)
        gauss = mpmath.gammaprod([c, c - a - b], [c - a, c - b])
        assert close(functions._mp_hyp2f1(a, b, c, 1), gauss)
        a, b, c = mp(-3.0, 8.0, 0.5)
        assert close(functions._mp_hyp2f1(a, b, c, 1), mpmath.rf(c - b, 3) / mpmath.rf(c, 3))


def test_hyp2f1_points_satisfy_the_loss_rule_and_tags():
    # The rule of the tolerance reason at every 40th committed point, and
    # the whole pole rule.
    points = [p for p, _ in _data_points("hyp2f1")]
    assert len(points) == len(set(points)) == 5648
    assert functions._HYP2F1_LOSS * 2.0**-53 < functions.HYP2F1.tolerance / 2
    tagged = [p for p in points if functions._hyp2f1_tags(*p)]
    assert len(tagged) == 132 and all(p[3] == 1 for p in tagged)
    for p in points[::40]:
        if p not in tagged:
            assert functions._hyp2f1_loss(*p) <= functions._HYP2F1_LOSS, p
    # Next to a zero of the function the rule leaves the point out: the
    # polynomial 2F1(-3, 1; 1; z) = (1 - z)^3 is kept, its zero is not.
    assert functions._hyp2f1_loss(-3.0, 1.0, 1.0, 1.0) == math.inf
    assert functions._hyp2f1_loss(-3.0, 1.0, 1.0, -1.0) < 100
    # Polynomials are finite at z = 1 (not tagged).
    assert functions._hyp2f1_tags(-3.0, 8.0, 0.5, 1.0) == []
    assert functions._hyp2f1_tags(0.5, 0.5, 1.0, 1.0) == [POLE]
    assert functions._hyp2f1_tags(0.5, 0.5, 1.0000001, 1.0) == []


def test_sph_harm_y_matches_mpmath_spherharm():
    # mpmath's spherharm goes through the hypergeometric function; 80 digits
    # there cover its cancellation at the grid's degrees.
    spec = functions.SPH_HARM_Y
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 3289
    for n, m, theta, phi in grid[::7]:
        with mpmath.workdps(80):
            route = mpmath.spherharm(int(n), int(m), *mp(theta, phi))
        with mpmath.workdps(50):
            (y,) = spec.mpmath_fn(*mp(n, m, theta, phi))
            assert abs(y - route) <= abs(route) * mpmath.mpf(10) ** -35, (n, m, theta, phi)


def test_sph_harm_y_closed_forms():
    # The first harmonics (DLMF 14.30.1 with the Condon-Shortley sign).
    with mpmath.workdps(50):
        t, p = mp(0.7, -2.5)
        s, c = mpmath.sin(t), mpmath.cos(t)
        unit = mpmath.pi * 32
        for n, m, true in [
            (0, 0, 1 / mpmath.sqrt(4 * mpmath.pi)),
            (1, 0, mpmath.sqrt(3 / (4 * mpmath.pi)) * c),
            (1, 1, -mpmath.sqrt(3 / (8 * mpmath.pi)) * s * mpmath.expjpi(p / mpmath.pi)),
            (1, -1, mpmath.sqrt(3 / (8 * mpmath.pi)) * s * mpmath.expjpi(-p / mpmath.pi)),
            (2, 2, mpmath.sqrt(15 / unit) * s**2 * mpmath.expjpi(2 * p / mpmath.pi)),
        ]:
            (y,) = functions._mp_sph_harm_y(mpmath.mpf(n), mpmath.mpf(m), t, p)
            assert abs(y - true) <= abs(true) * mpmath.mpf(10) ** -45, (n, m)


def test_sph_harm_y_scale_is_the_effect_of_rounding_cos_theta():
    # s = |cos(theta) d/dx (sin^m Q(x))| at x = cos(theta) with sin fixed:
    # compared with a finite difference of Q, from the recurrence run in x.
    def legendre(n, m, x, s):
        p = mpmath.sqrt((2 * m + 1) / (4 * mpmath.pi)) * s**m
        for k in range(1, m + 1):
            p *= mpmath.sqrt(mpmath.mpf(2 * k - 1) / (2 * k))
        before = mpmath.mpf(0)
        for d in range(m + 1, n + 1):
            up = mpmath.sqrt(mpmath.mpf(4 * d * d - 1) / (d * d - m * m))
            down = mpmath.sqrt(mpmath.mpf((d - 1) ** 2 - m * m) / (4 * (d - 1) ** 2 - 1))
            p, before = up * (x * p - down * before), p
        return p

    for n, m, theta, phi in functions.SPH_HARM_Y.grid()[::40]:
        ((s,),) = functions._sph_harm_scales(n, m, theta, phi).values()
        with mpmath.workdps(60):
            x, sine = mpmath.cos(mpmath.mpf(theta)), mpmath.sin(mpmath.mpf(theta))
            h = mpmath.mpf(10) ** -25
            order = abs(int(m))
            diff = legendre(int(n), order, x + h, sine) - legendre(int(n), order, x - h, sine)
            route = float(abs(x * diff / (2 * h)))
        assert abs(s - route) <= 1e-12 * route + 1e-300, (n, m, theta)


def test_sph_harm_y_tolerance_covers_a_double_recurrence():
    # The tolerance reason: the plain upward recurrence in doubles.
    spec = functions.SPH_HARM_Y
    worst = 0.0
    for (n, m, theta, phi), r in _data_points("sph_harm_y"):
        n, order = int(n), abs(int(m))
        x, s = math.cos(theta), math.sin(theta)
        p = math.sqrt((2 * order + 1) / (4 * math.pi)) * (-1) ** (order if m > 0 else 0)
        for k in range(1, order + 1):
            p *= math.sqrt((2 * k - 1) / (2 * k)) * s
        before = 0.0
        for d in range(order + 1, n + 1):
            up = math.sqrt((4 * d * d - 1) / (d * d - order * order))
            down = math.sqrt(((d - 1) ** 2 - order * order) / (4 * (d - 1) ** 2 - 1))
            p, before = up * (x * p - down * before), p
        got = complex(p * math.cos(m * phi), p * math.sin(m * phi))
        true = complex(*r["mpmath"]["y"])
        size = max(abs(true), r["scale"]["y"][0], 2.0**-1022)
        worst = max(worst, abs(got - true) / size)
    assert worst < spec.tolerance / 1.2, worst


def _bessel_value(kind, n, x):
    fn = mpmath.besselj if kind[0] == "j" else mpmath.bessely
    if not kind.endswith("p"):
        return fn(n, x)
    return -fn(1, x) if n == 0 else (fn(n - 1, x) - fn(n + 1, x)) / 2


def test_jnyn_zeros_are_sign_changes_between_neighbouring_doubles():
    # f changes sign between the doubles just below and just above each
    # recorded zero, so a zero lies within one spacing (every 20th zero of
    # each family and the first).
    for (n, nt), r in _data_points("jnyn_zeros"):
        for kind in functions.JNYN_ZEROS.outputs:
            zeros = r["mpmath"][kind]
            assert len(zeros) == nt
            for x in {zeros[0], *zeros[19::20]}:
                with mpmath.workdps(40):
                    low, high = (
                        _bessel_value(kind, int(n), mpmath.mpf(math.nextafter(x, d)))
                        for d in (0.0, math.inf)
                    )
                assert low * high < 0, (n, kind, x)


def test_jnyn_zeros_skip_none():
    # The four families interlace, n < j'_1 < y_1 < y'_1 < j_1 < j'_2 < ...
    # (DLMF 10.21.3), except that J_0' starts after j_1 because x = 0 is not
    # counted. Interlacing shows that no family skips a zero the others do
    # not; that the first zeros are the first follows from j'_1 lying within
    # DLMF 10.21.40's estimate n + 0.8086 n^(1/3), and the gaps of J_n's zeros
    # (n >= 1) decrease towards pi (DLMF 10.21(iv)).
    for (n, nt), r in _data_points("jnyn_zeros"):
        j, jp, y, yp = (r["mpmath"][k] for k in ("j", "jp", "y", "yp"))
        if n == 0:
            jp = [0.0, *jp[:-1]]
        order = [v for group in zip(jp, y, yp, j, strict=True) for v in group]
        assert order == sorted(set(order)) and len(order) == 4 * nt
        if n >= 1:
            assert n < jp[0] < n + 0.8086165 * n ** (1 / 3) + 0.1
            gaps = [b - a for a, b in itertools.pairwise(j)]
            assert all(a > b > math.pi for a, b in itertools.pairwise(gaps))


@pytest.mark.parametrize("n, k", [(0, 1), (1, 1), (1, 7), (5, 20), (50, 3), (100, 20)])
def test_jnyn_zeros_match_mpmath_zeros(n, k):
    with mpmath.workdps(30):
        for kind in functions.JNYN_ZEROS.outputs:
            fn = mpmath.besseljzero if kind[0] == "j" else mpmath.besselyzero
            # mpmath counts x = 0 as the first zero of J_0'
            index = k + 1 if (kind, n) == ("jp", 0) else k
            route = fn(n, index, derivative=1 if kind.endswith("p") else 0)
            assert close(functions._bessel_zero(kind, n, k), route, digits=27), kind


@pytest.mark.parametrize("a, x", [(1, 0.5), (5, 2.0), (500, 100.0), (1000, 2000.0), (20, 20.0)])
def test_gammainc_matches_finite_sum_for_integer_a(a, x):
    # For integer a, Q(a, x) = e^-x sum_{k<a} x^k / k! (DLMF 8.4.10). At 400
    # digits, 1 - Q keeps enough digits even where P is about 1e-178.
    with mpmath.workdps(400):
        xm = mpmath.mpf(x)
        q = mpmath.exp(-xm) * mpmath.fsum(xm**k / mpmath.factorial(k) for k in range(a))
        exact = 1 - q
    with mpmath.workdps(50):
        assert close(functions._mp_gammainc(*mp(a, x)), exact)


@pytest.mark.parametrize(
    "a, b, x",
    [(2, 3, 0.3), (1000, 1000, 0.5), (500, 500, 0.49), (10000, 10000, 0.5), (3, 10000, 0.01)],
)
def test_betainc_series_matches_binomial_sum_for_integer_a_b(a, b, x):
    # For integer a, b: I_x(a, b) = sum_{j=a}^{n} C(n, j) x^j (1-x)^(n-j), n = a+b-1
    # (DLMF 8.17.5). Positive terms, evaluated at 60 digits.
    with mpmath.workdps(60):
        xm, n = mpmath.mpf(x), a + b - 1
        exact = mpmath.fsum(
            mpmath.binomial(n, j) * xm**j * (1 - xm) ** (n - j) for j in range(a, n + 1)
        )
    with mpmath.workdps(50):
        assert close(functions._mp_betainc(*mp(a, b, x)), exact)


@pytest.mark.parametrize(
    "a, b, x",
    [
        (0.1, 0.5, 0.3),
        (0.5, 0.1, 0.99),
        (5, 0.1, 0.9),
        (0.1, 100, 0.01),
        (10, 2.5, 0.7),
        (3e4, 0.0125, 0.99998),  # small b, x near 1 (betainc_switch)
        (2900, 1000, 0.6677528530633166),  # between two switch points (betainc_switch)
    ],
)
def test_betainc_series_matches_mpmath_betainc(a, b, x):
    # Non-integer parameters, both branches of the symmetry switch.
    with mpmath.workdps(50):
        a, b, x = mp(a, b, x)
        exact = mpmath.betainc(a, b, 0, x, regularized=True)
        assert close(functions._mp_betainc(a, b, x), exact)


def test_kv_matches_upward_recurrence():
    # K_{n+1}(x) = K_{n-1}(x) + (2n/x) K_n(x) (DLMF 10.29.1), stable upwards,
    # started from K_0 and K_1. Checks the pilot point K_100(0.0631).
    with mpmath.workdps(80):
        x = mpmath.mpf(0.0631)
        prev, cur = mpmath.besselk(0, x), mpmath.besselk(1, x)
        for n in range(1, 100):
            prev, cur = cur, prev + 2 * n / x * cur
    with mpmath.workdps(50):
        value = mpmath.besselk(100, mpmath.mpf(0.0631))
        assert close(value, cur, digits=35)
        assert math.isfinite(float(value)) and float(value) > 5e305


@pytest.mark.parametrize("nu, x", [(0, 745.0), (200, 720.0), (1000, 1000.0), (2000, 1000.0)])
def test_kv_large_satisfies_the_wronskian(nu, x):
    # I_nu(x) K_{nu+1}(x) + I_{nu+1}(x) K_nu(x) = 1/x (DLMF 10.28.2) with mpmath.besseli, whose
    # terms are all positive, and K from the upward recurrence of the dataset.
    with mpmath.workdps(50):
        x = mpmath.mpf(x)
        w = mpmath.besseli(nu, x) * functions._mp_kv_upward(nu + 1, x)
        w += mpmath.besseli(nu + 1, x) * functions._mp_kv_upward(nu, x)
        assert close(w, 1 / x, digits=40)


def test_kv_large_matches_its_integral():
    # K_nu(x) = integral over t > 0 of exp(-x cosh t) cosh(nu t) (DLMF 10.32.9) by the trapezoidal
    # rule, whose error falls faster than any power of the step for this integrand, where the
    # integrand is not negligible; puruspe 0.4.4 returns 0 for this value.
    with mpmath.workdps(50):
        nu, x = 1000, mpmath.mpf(1000)
        peak, step = mpmath.asinh(nu / x), mpmath.mpf(1) / 200
        nodes = [peak + k * step for k in range(-170, 170)]
        value = step * mpmath.fsum(
            mpmath.exp(-x * mpmath.cosh(t)) * mpmath.cosh(nu * t) for t in nodes
        )
        assert close(value, functions._mp_kv_upward(nu, x), digits=30)


def test_mpmath_besselk_cancels_for_large_orders():
    # Why kv_large does not use mpmath.besselk: K is positive.
    with mpmath.workdps(30):
        assert mpmath.besselk(mpmath.mpf(546.1846272388423), mpmath.mpf(521.410683773317)) < 0


@pytest.mark.parametrize("x", [1e-3, 1.0, 20.0, 1e3, 1e6])
def test_yv_satisfies_the_wronskian(x):
    # J_{n+1}(x) Y_n(x) - J_n(x) Y_{n+1}(x) = 2 / (pi x) (DLMF 10.5.2 with 10.6.2), for
    # every order on the grid; checks besselj against bessely across both datasets.
    with mpmath.workdps(60):
        x = mpmath.mpf(x)
        for n in (0, 1, 2, 5, 10, 20, 50, 100, 200, 500):
            w = mpmath.besselj(n + 1, x) * mpmath.bessely(n, x) - mpmath.besselj(
                n, x
            ) * mpmath.bessely(n + 1, x)
            assert close(w, 2 / (mpmath.pi * x), digits=40), n


def test_yv_matches_upward_recurrence():
    # Y_{n+1}(x) = (2n/x) Y_n(x) - Y_{n-1}(x) (DLMF 10.6.1), stable upwards for Y,
    # started from Y_0 and Y_1; reaches Y_500 at x = 20 (finite, about -1e646).
    with mpmath.workdps(80):
        x = mpmath.mpf(20)
        prev, cur = mpmath.bessely(0, x), mpmath.bessely(1, x)
        for n in range(1, 500):
            prev, cur = cur, 2 * n / x * cur - prev
    with mpmath.workdps(50):
        assert close(mpmath.bessely(500, mpmath.mpf(20)), cur, digits=35)


@pytest.mark.parametrize("nu", [0, 1, 5, 100, 500])
def test_yv_matches_hankel_expansion_at_large_x(nu):
    # Y_nu(x) ~ sqrt(2/(pi x)) (sin w sum_k (-1)^k a_2k / x^2k + cos w sum_k (-1)^k
    # a_2k+1 / x^(2k+1)), w = x - nu pi/2 - pi/4, a_k = prod_{j=1..k} (4 nu^2 - (2j-1)^2)
    # / (k! 8^k) (DLMF 10.17.4); at x = 1e6 the terms fall below 1e-45 quickly.
    with mpmath.workdps(60):
        x = mpmath.mpf(1e6)
        mu = 4 * mpmath.mpf(nu) ** 2
        p, q, term, k = mpmath.mpf(0), mpmath.mpf(0), mpmath.mpf(1), 0
        while abs(term) > mpmath.mpf(10) ** -55:
            if k % 4 == 0:
                p += term
            elif k % 4 == 1:
                q += term
            elif k % 4 == 2:
                p -= term
            else:
                q -= term
            k += 1
            term *= (mu - (2 * k - 1) ** 2) / (k * 8 * x)
        w = x - nu * mpmath.pi / 2 - mpmath.pi / 4
        expansion = mpmath.sqrt(2 / (mpmath.pi * x)) * (mpmath.sin(w) * p + mpmath.cos(w) * q)
        assert close(mpmath.bessely(nu, x), expansion, digits=40)


@pytest.mark.parametrize(
    "spec, grid, bound",
    [
        (functions.YV, functions._yv_grid, 430),
        (functions.YV_LARGE, functions._yv_large_grid, 2.2e6),
    ],
)
def test_yv_condition_numbers_match_the_tolerance_reasons(spec, grid, bound):
    # The tolerances of yv and yv_large are derived from the largest condition number
    # |x Y'/Y| at a finite point of the grid; the reasons quote these bounds.
    with mpmath.workdps(30):
        worst = max(
            functions.yv_condition(nu, x)
            for nu, x in grid()
            if abs(mpmath.bessely(nu, x)) < mpmath.mpf(2) ** 1024
        )
    assert bound * 0.97 < worst <= bound
    assert spec.tolerance >= 2 * worst * 2.0**-53


def test_jv_matches_power_series():
    # J_n(x) = (x/2)^n sum_k (-x^2/4)^k / (k! (n+k)!) (DLMF 10.2.2), summed at 120 digits
    # (the terms reach about 1e7 at x = 20 before they fall, so 50 digits would do).
    for n, x in [(0, 20.0), (1, 10.0), (5, 0.1), (100, 20.0), (500, 20.0), (500, 1e-10)]:
        with mpmath.workdps(120):
            xm = mpmath.mpf(x)
            q, term, k, total = -(xm**2) / 4, 1 / mpmath.factorial(n), 0, mpmath.mpf(0)
            while k < 5 or abs(term) > abs(total) * mpmath.mpf(10) ** -110:
                total += term
                k += 1
                term *= q / (k * (n + k))
            series = (xm / 2) ** n * total
        with mpmath.workdps(50):
            assert close(mpmath.besselj(n, mpmath.mpf(x)), series, digits=40), (n, x)


@pytest.mark.parametrize("nu", [0, 1, 5, 100, 500])
def test_jv_matches_hankel_expansion_at_large_x(nu):
    # J_nu(x) ~ sqrt(2/(pi x)) (cos w sum_k (-1)^k a_2k / x^2k - sin w sum_k (-1)^k
    # a_2k+1 / x^(2k+1)), with w and a_k as for Y (DLMF 10.17.3).
    with mpmath.workdps(60):
        x = mpmath.mpf(1e6)
        mu = 4 * mpmath.mpf(nu) ** 2
        p, q, term, k = mpmath.mpf(0), mpmath.mpf(0), mpmath.mpf(1), 0
        while abs(term) > mpmath.mpf(10) ** -55:
            if k % 4 == 0:
                p += term
            elif k % 4 == 1:
                q += term
            elif k % 4 == 2:
                p -= term
            else:
                q -= term
            k += 1
            term *= (mu - (2 * k - 1) ** 2) / (k * 8 * x)
        w = x - nu * mpmath.pi / 2 - mpmath.pi / 4
        expansion = mpmath.sqrt(2 / (mpmath.pi * x)) * (mpmath.cos(w) * p - mpmath.sin(w) * q)
        assert close(mpmath.besselj(nu, x), expansion, digits=40)


@pytest.mark.parametrize(
    "spec, grid, bound",
    [
        (functions.JV, functions._yv_grid, 200),
        (functions.JV_LARGE, functions._yv_large_grid, 2.2e6),
    ],
)
def test_jv_condition_numbers_match_the_tolerance_reasons(spec, grid, bound):
    # As for yv: the largest |x J'/J| at a normal (not underflowed) point of the grid.
    with mpmath.workdps(30):
        worst = max(
            functions.jv_condition(nu, x)
            for nu, x in grid()
            if abs(mpmath.besselj(nu, x)) >= mpmath.mpf(2) ** -1022
        )
    assert bound * 0.97 < worst <= bound
    assert spec.tolerance >= 2 * worst * 2.0**-53


def test_iv_matches_power_series():
    # I_nu(x) = (x/2)^nu sum_k (x^2/4)^k / (k! Gamma(nu+k+1)) (DLMF 10.25.2), all terms
    # positive; integer and non-integer orders from both grids.
    cases = [(0, 20.0), (1, 10.0), (5, 0.1), (100, 20.0), (500, 20.0), (500, 1e-10)]
    cases += [(0.25, 1e-5), (2.7, 5.0), (100.5, 0.1), (200.75, 20.0)]
    for nu, x in cases:
        with mpmath.workdps(80):
            xm, num = mpmath.mpf(x), mpmath.mpf(nu)
            q, term, k, total = xm**2 / 4, 1 / mpmath.gamma(num + 1), 0, mpmath.mpf(0)
            while term > total * mpmath.mpf(10) ** -70:
                total += term
                k += 1
                term *= q / (k * (num + k))
            series = (xm / 2) ** num * total
        with mpmath.workdps(50):
            assert close(mpmath.besseli(nu, mpmath.mpf(x)), series, digits=40), (nu, x)


@pytest.mark.parametrize("x", [1e-5, 0.1, 2.0, 700.0])
def test_iv_half_integer_orders_match_closed_forms(x):
    # I_{1/2}(x) = sqrt(2/(pi x)) sinh x and I_{3/2}(x) = sqrt(2/(pi x)) (cosh x - sinh x / x)
    # (DLMF 10.49.8 with 10.47.7), both on the iv_nonint grid.
    with mpmath.workdps(60):
        x = mpmath.mpf(x)
        r = mpmath.sqrt(2 / (mpmath.pi * x))
        assert close(mpmath.besseli(0.5, x), r * mpmath.sinh(x))
        assert close(mpmath.besseli(1.5, x), r * (mpmath.cosh(x) - mpmath.sinh(x) / x))


@pytest.mark.parametrize("x", [1e-3, 1.0, 20.0, 700.0])
def test_iv_satisfies_the_wronskian(x):
    # I_nu(x) K_{nu+1}(x) + I_{nu+1}(x) K_nu(x) = 1/x (DLMF 10.28.2), for the integer and
    # non-integer orders of the grids; checks besseli against besselk.
    with mpmath.workdps(60):
        x = mpmath.mpf(x)
        for nu in (0, 1, 5, 50, 500, 0.25, 2.7, 200.75):
            w = mpmath.besseli(nu, x) * mpmath.besselk(nu + 1, x)
            w += mpmath.besseli(nu + 1, x) * mpmath.besselk(nu, x)
            assert close(w, 1 / x, digits=40), nu


@pytest.mark.parametrize("nu", [0, 1, 100, 200.75])
def test_iv_matches_large_x_expansion(nu):
    # I_nu(x) ~ e^x / sqrt(2 pi x) sum_k (-1)^k a_k / x^k (DLMF 10.40.1), with a_k as for
    # J and Y. The exponentially small part this leaves out is about e^-2x = 1e-869
    # relative to the result at x = 1e3.
    with mpmath.workdps(60):
        x = mpmath.mpf(1000)
        mu = 4 * mpmath.mpf(nu) ** 2
        total, term, k = mpmath.mpf(0), mpmath.mpf(1), 0
        while abs(term) > mpmath.mpf(10) ** -55:
            total += term
            k += 1
            term *= -(mu - (2 * k - 1) ** 2) / (k * 8 * x)
        expansion = mpmath.exp(x) / mpmath.sqrt(2 * mpmath.pi * x) * total
        assert close(mpmath.besseli(nu, x), expansion, digits=40)


@pytest.mark.parametrize(
    "spec, grid, bound",
    [
        (functions.IV, functions._yv_grid, 201),
        (functions.IV_LARGE, functions._iv_large_grid, 877),
        (functions.IV_NONINT, functions._iv_nonint_grid, 728),
    ],
)
def test_iv_condition_numbers_match_the_tolerance_reasons(spec, grid, bound):
    # As for jv: the largest |x I'/I| at a normal, finite point of the grid.
    with mpmath.workdps(30):
        worst = max(
            functions.iv_condition(nu, x)
            for nu, x in grid()
            if mpmath.mpf(2) ** -1022 <= mpmath.besseli(nu, x) < mpmath.mpf(2) ** 1024
        )
    assert bound * 0.97 < worst <= bound
    assert spec.tolerance >= 2 * worst * 2.0**-53


def test_iv_negative_matches_the_power_series_and_its_condition_numbers():
    # DLMF 10.25.2 at x < 0 itself: (x/2)^n sum_k (x^2/4)^k / (k! (n + k)!).
    with mpmath.workdps(60):
        for n, x in [(1, -16.0), (2, -0.1), (51, -50.0), (3, -710.0)]:
            x = mpmath.mpf(x)
            term, total = (x / 2) ** n / mpmath.factorial(n), mpmath.mpf(0)
            for k in range(1, 1500):
                total += term
                term *= x * x / 4 / (k * (n + k))
            assert close(functions._mp_iv_negative(n, x), total, digits=40), (n, x)
        # |x I'/I| = n + x I_(n+1) / I_n (DLMF 10.29.2), largest at the largest n and |x|
        x = mpmath.mpf(710)
        worst = 51 + x * mpmath.besseli(52, x) / mpmath.besseli(51, x)
    assert 710 < worst <= 712
    assert functions.IV_NEGATIVE.tolerance >= 2 * worst * 2.0**-53


def test_kv_large_condition_numbers_match_the_tolerance_reason():
    # |x K'/K| = nu + x K_(nu-1) / K_nu (DLMF 10.29.2)
    with mpmath.workdps(30):
        worst = 0
        for nu, x in functions._kv_large_grid():
            value = functions._mp_kv_upward(nu, mpmath.mpf(x))
            if mpmath.mpf(2) ** -1022 <= value < mpmath.mpf(2) ** 1024:
                below = (
                    functions._mp_kv_upward(nu - 1, mpmath.mpf(x)) if nu else mpmath.besselk(1, x)
                )
                worst = max(worst, nu + x * below / value)
    assert 2230 < worst <= 2237
    assert functions.KV_LARGE.tolerance >= 2 * worst * 2.0**-53


def test_iv_large_overflows_where_the_grid_description_says():
    with mpmath.workdps(30):
        over = {(nu, x) for nu, x in functions._iv_large_grid() if mpmath.besseli(nu, x) >= 2**1024}
    expected = {(nu, 720.0) for nu in (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0)}
    expected |= {(nu, 1000.0) for nu in functions._YV_NU}
    assert over == expected


@pytest.mark.parametrize("x", [-16.5, -0.25, 1e-5, 0.5, 2.5, 11.75, 20.0, 25.0, -75.0])
def test_j0_j1_match_bessel_integral(x):
    # J_n(x) = (1/pi) * integral from 0 to pi of cos(n t - x sin t) dt (DLMF 10.9.2),
    # integrated piecewise so that each piece holds at most a few oscillations.
    with mpmath.workdps(50):
        xm = mpmath.mpf(x)
        nodes = mpmath.linspace(0, mpmath.pi, 2 + int(abs(x)))
        for n, fn in ((0, functions._mp_j0), (1, functions._mp_j1)):
            route = mpmath.quad(lambda t, n=n: mpmath.cos(n * t - xm * mpmath.sin(t)), nodes)
            assert close(fn(xm), route / mpmath.pi, digits=40), (n, x)


@pytest.mark.parametrize("x", [2e5, -1e6])
def test_j0_j1_match_hankel_expansion_at_large_x(x):
    # J_n(x) ~ sqrt(2/(pi x)) (cos w P - sin w Q) for x > 0 (DLMF 10.17.3, as in
    # test_jv_matches_hankel_expansion_at_large_x), w = x - n pi/2 - pi/4, with
    # J_n(-x) = (-1)^n J_n(x) (DLMF 10.4.1) for the negative point.
    with mpmath.workdps(60):
        ax = mpmath.mpf(abs(x))
        for n, fn in ((0, functions._mp_j0), (1, functions._mp_j1)):
            mu = 4 * n * n
            p, q, term, k = mpmath.mpf(0), mpmath.mpf(0), mpmath.mpf(1), 0
            while abs(term) > mpmath.mpf(10) ** -55:
                if k % 4 == 0:
                    p += term
                elif k % 4 == 1:
                    q += term
                elif k % 4 == 2:
                    p -= term
                else:
                    q -= term
                k += 1
                term *= (mu - (2 * k - 1) ** 2) / (k * 8 * ax)
            w = ax - n * mpmath.pi / 2 - mpmath.pi / 4
            value = mpmath.sqrt(2 / (mpmath.pi * ax)) * (mpmath.cos(w) * p - mpmath.sin(w) * q)
            sign = -1 if (n == 1 and x < 0) else 1
            assert close(fn(mpmath.mpf(x)), sign * value, digits=40), (n, x)


def test_j0_j1_grids_are_symmetric_and_reach_the_subnormal_doubles():
    for grid in (functions._j01_grid, functions._j01_large_grid):
        xs = {x for (x,) in grid()}
        assert xs == {-x for x in xs}
    xs = {x for (x,) in functions._j01_grid()}
    assert {5e-324, 2.0**-1022, 20.0} <= xs and max(xs) == 20.0


@pytest.mark.parametrize(
    "spec, grid, order, bound",
    [
        (functions.J0, functions._j01_grid, 0, 284),
        (functions.J1, functions._j01_grid, 1, 562),
        (functions.J0_LARGE, functions._j01_large_grid, 0, 2.2e6),
        (functions.J1_LARGE, functions._j01_large_grid, 1, 4.6e5),
    ],
)
def test_j0_j1_condition_numbers_match_the_tolerance_reasons(spec, grid, order, bound):
    # As for jv: the largest |x J'/J| at a normal point of the grid (J_1(0) = 0 and the
    # subnormal J_1 at tiny x are judged relative to 2.2e-308 instead).
    with mpmath.workdps(30):
        worst = max(
            functions.jv_condition(order, x)
            for (x,) in grid()
            if abs(mpmath.besselj(order, x)) >= mpmath.mpf(2) ** -1022
        )
    assert bound * 0.97 < worst <= bound
    assert spec.tolerance >= 2 * worst * 2.0**-53


@pytest.mark.parametrize("x", [1e-3, 0.5, 1.0, 10.0, 100.0, 700.0])
def test_k0_matches_integral(x):
    # e^x K_0(x) = integral from 0 to inf of exp(-x (cosh t - 1)) dt for x > 0 (DLMF
    # 10.32.9, scaled so that mpmath's absolute error estimate means something at large
    # x), cut at x (cosh T - 1) = 250, where the rest is below e^-250 of the value. The
    # peak at t = 0 is about 1/sqrt(x) wide, so the pieces are a quarter of that.
    with mpmath.workdps(50):
        xm = mpmath.mpf(x)
        top = mpmath.acosh(1 + 250 / xm)
        nodes = mpmath.linspace(0, top, 9 + int(4 * top * mpmath.sqrt(xm)))
        route = mpmath.quad(lambda t: mpmath.exp(-xm * (mpmath.cosh(t) - 1)), nodes)
        assert close(functions._mp_k0(xm) * mpmath.exp(xm), route, digits=40), x


@pytest.mark.parametrize("x", [5e-324, 1e-300, 1e-20])
def test_k0_matches_small_x_expansion(x):
    # K_0(x) = -(ln(x/2) + gamma) I_0(x) + (x^2/4) (1 + O(x^2)) (DLMF 10.31.2 with
    # 10.25.2); for x <= 1e-20 the terms after -(ln(x/2) + gamma) are below 1e-38.
    with mpmath.workdps(50):
        xm = mpmath.mpf(x)
        assert close(functions._mp_k0(xm), -(mpmath.log(xm / 2) + mpmath.euler), digits=37)


def test_k0_poles_are_tagged_by_rule_and_underflow_is_where_the_grid_says():
    assert functions._k0_tags(0.0) == [POLE]
    assert functions._k0_tags(-1e-300) == [POLE]
    assert functions._k0_tags(5e-324) == []
    poles = {x for (x,) in functions._k0_grid() if functions._k0_tags(x)}
    assert poles == {0.0, -1e-300, -0.5, -1.0, -10.0}
    with mpmath.workdps(30):
        assert to_f64(mpmath.besselk(0, 706.0)) < 2.0**-1022 < to_f64(mpmath.besselk(0, 705.0))
        assert to_f64(mpmath.besselk(0, 742.0)) == 5e-324
        assert to_f64(mpmath.besselk(0, 742.5)) == 0.0


@pytest.mark.parametrize("x", [-19.9, -1e-5, 1e-300, 0.5, 1.6, 5.95, 13.7, 20.0])
def test_fresnel_match_power_series(x):
    # C(x) = sum (-1)^n (pi/2)^(2n) x^(4n+1) / ((2n)! (4n+1)) and
    # S(x) = sum (-1)^n (pi/2)^(2n+1) x^(4n+3) / ((2n+1)! (4n+3)) (DLMF 7.6.4, 7.6.6),
    # i.e. sum over k of (-1)^(k(k-1)/2) (pi/2)^k x^(2k+1) / (k! (2k+1)), k even for C and
    # odd for S. The terms reach about e^(pi x^2 / 2), 1e273 at x = 20, so the sums run
    # with that many extra digits.
    with mpmath.workdps(50 + int(1.4 * x * x)):
        xm = mpmath.mpf(x)
        sums, term, k = [mpmath.mpf(0), mpmath.mpf(0)], xm, 0  # term = (pi/2)^k x^(2k+1) / k!
        while k < 8 or abs(term) > abs(xm) * mpmath.mpf(10) ** -60:
            sign = -1 if (k // 2) % 2 else 1
            sums[k % 2] += sign * term / (2 * k + 1)
            k += 1
            term *= mpmath.pi / 2 * xm**2 / k
        c, s = sums
    with mpmath.workdps(50):
        assert close(functions._mp_fresnel_s(mpmath.mpf(x)), s, digits=40), x
        assert close(functions._mp_fresnel_c(mpmath.mpf(x)), c, digits=40), x


@pytest.mark.parametrize("x", [0.25, -2.0, 6.05, 31.4, -66.0])
def test_fresnel_match_erf_route(x):
    # C(x) + i S(x) = (1 + i)/2 erf(sqrt(pi)/2 (1 - i) x) (DLMF 7.5.7 with 7.2.6).
    with mpmath.workdps(50):
        z = (1 + 1j) / 2 * mpmath.erf(mpmath.sqrt(mpmath.pi) / 2 * (1 - 1j) * mpmath.mpf(x))
        assert close(functions._mp_fresnel_c(mpmath.mpf(x)), z.real, digits=40), x
        assert close(functions._mp_fresnel_s(mpmath.mpf(x)), z.imag, digits=40), x


def _fresnel_asymptotic(x: float) -> tuple[mpmath.mpf, mpmath.mpf]:
    # S and C from the auxiliary functions f and g (DLMF 7.5.10, 7.5.11) and their
    # asymptotic expansions (DLMF 7.12.2, 7.12.3), summed while the terms decrease. The
    # phase pi x^2 / 2 is reduced exactly: x is a double, so x^2 / 2 is a dyadic
    # rational and its remainder mod 4 is exact, which keeps this route clear of the
    # extra digits the mpmath route needs.
    ax = abs(x)
    r = (Fraction(ax) ** 2 / 2) % 4
    with mpmath.workdps(60):
        xm = mpmath.mpf(ax)
        w = mpmath.pi * xm**2
        phase = mpmath.pi * mpmath.mpf(r.numerator) / r.denominator
        f = g = mpmath.mpf(0)
        tf, tg, m = 1 / (mpmath.pi * xm), 1 / (mpmath.pi**2 * xm**3), 0
        while abs(tf) > mpmath.mpf(10) ** -60:
            f, g = f + tf, g + tg
            m += 1
            # 1 * 3 * ... * (4m - 1) and 1 * 3 * ... * (4m + 1): two odd factors each.
            tf *= -(4 * m - 3) * (4 * m - 1) / w**2
            tg *= -(4 * m - 1) * (4 * m + 1) / w**2
        sign = -1 if x < 0 else 1
        s = mpmath.mpf(1) / 2 - f * mpmath.cos(phase) - g * mpmath.sin(phase)
        c = mpmath.mpf(1) / 2 + f * mpmath.sin(phase) - g * mpmath.cos(phase)
        return sign * s, sign * c


@pytest.mark.parametrize(
    "x", [1e3, -8.2e7, 6.6e8, math.pi * 1e25, 1e300, -functions._FRESNEL_SQRT_MAX,
          1.7976931348623157e308],
)  # fmt: skip
def test_fresnel_match_asymptotic_expansion_at_large_x(x):
    s, c = _fresnel_asymptotic(x)
    with mpmath.workdps(50):
        assert close(functions._mp_fresnel_s(mpmath.mpf(x)), s, digits=40), x
        assert close(functions._mp_fresnel_c(mpmath.mpf(x)), c, digits=40), x


def test_fresnel_at_the_infinities_and_the_extra_digits():
    for fn in (functions._mp_fresnel_s, functions._mp_fresnel_c):
        assert fn(mpmath.inf) == mpmath.mpf(1) / 2
        assert fn(-mpmath.inf) == -mpmath.mpf(1) / 2
    assert functions._fresnel_extra_digits(mpmath.mpf(0.5)) == 0
    assert functions._fresnel_extra_digits(mpmath.inf) == 0
    assert functions._fresnel_extra_digits(mpmath.mpf(1e25)) == 60
    assert functions._fresnel_extra_digits(mpmath.mpf(1.7976931348623157e308)) == 628
    # mpmath raises its own precision for the phase, so the extra digits are a margin:
    # with or without them the doubles agree (the reason in _fresnel_extra_digits).
    for x in (math.pi * 1e25, 3.3e17, 1e300):
        for fn, plain in (
            (functions._mp_fresnel_s, mpmath.fresnels),
            (functions._mp_fresnel_c, mpmath.fresnelc),
        ):
            with mpmath.workdps(50):
                assert to_f64(fn(mpmath.mpf(x))) == to_f64(plain(mpmath.mpf(x))), x


def test_fresnel_grids_are_symmetric_and_reach_where_the_descriptions_say():
    for grid in (functions._fresnel_grid, functions._fresnel_large_grid):
        xs = {x for (x,) in grid()}
        assert xs == {-x for x in xs}
    small = {x for (x,) in functions._fresnel_grid()}
    assert {0.0, 5e-324, 2.0**-1022, 1.6007810593582121, 20.0} <= small and max(small) == 20.0
    large = {x for (x,) in functions._fresnel_large_grid()}
    sq = functions._FRESNEL_SQRT_MAX
    assert sq == math.sqrt(1.7976931348623157e308)
    assert min(x for x in large if x > 0) == 25.0
    assert {36974.0, sq, math.nextafter(sq, 0.0), math.nextafter(sq, math.inf)} <= large
    up = math.nextafter(sq, math.inf)
    assert sq * sq < math.inf and up * up == math.inf
    assert {1.7976931348623157e308, math.inf} <= large


@pytest.mark.parametrize(
    "spec, worst_x, bound",
    [(functions.FRESNEL_S, 19.0, 38.0), (functions.FRESNEL_C, 20.0, 40.0)],
)
def test_fresnel_condition_numbers_match_the_tolerance_reasons(spec, worst_x, bound):
    # As for j0: the largest |x f'/f| at a normal point of the grid (x = 0 and the
    # subnormal S at tiny x are judged relative to 2.2e-308 instead).
    fn = spec.mpmath_fn
    with mpmath.workdps(30):
        worst, at = max(
            (functions.fresnel_condition(fn, x), x)
            for (x,) in spec.grid()
            if abs(fn(mpmath.mpf(x))) >= mpmath.mpf(2) ** -1022
        )
    assert at == worst_x and bound <= worst < bound * 1.001
    assert spec.tolerance >= 2 * worst * 2.0**-53


@pytest.mark.parametrize(
    "spec, worst_x, bound",
    [(functions.FRESNEL_S_LARGE, 1e8, 1.24e-8), (functions.FRESNEL_C_LARGE, 6.6e7, 9.64e-9)],
)
def test_fresnel_large_rounding_losses_match_the_tolerance_reasons(spec, worst_x, bound):
    fn = spec.mpmath_fn
    with mpmath.workdps(30):
        worst, at = max(
            (functions.fresnel_rounding_loss(fn, x), abs(x))
            for (x,) in spec.grid()
            if math.isfinite(x)
        )
    assert at == worst_x and bound * 0.99 < worst <= bound
    assert spec.tolerance >= 2 * worst


def test_fresnel_rounding_loss_is_the_condition_number_at_moderate_x():
    # Where moving x by a rounding turns the phase by little, the change is the
    # condition number times 2^-53 (to first order), so the two measures agree.
    with mpmath.workdps(30):
        for fn in (functions._mp_fresnel_s, functions._mp_fresnel_c):
            for x in (2.5, 31.4, 1000.3):
                loss = functions.fresnel_rounding_loss(fn, x)
                linear = functions.fresnel_condition(fn, x) * mpmath.mpf(2) ** -53
                assert abs(loss - linear) <= linear * 1e-6, (x, loss, linear)


def test_grids_have_no_duplicates():
    for spec in functions.ALL:
        grid = list(spec.grid())
        assert len(grid) == len(set(grid)), spec.name


def test_betainc_series_symmetric_point_at_large_parameters():
    # I_{1/2}(a, a) = 1/2 exactly (symmetry), at the largest parameters of the
    # betainc_large grid, where the series needs the most terms.
    with mpmath.workdps(50):
        assert close(functions._mp_betainc(*mp(1e5, 1e5, 0.5)), mpmath.mpf(0.5))


@pytest.mark.parametrize("b, y", [(0.01, 1e-10), (0.02, 1e-6), (0.5, 1e-10), (0.2, 1e-1)])
def test_betainc_series_matches_closed_form_for_a_1(b, y):
    # I_x(1, b) = 1 - (1-x)^b (integrate the definition with a = 1), at x = 1 - y as in
    # betainc_switch: small b and x close to 1.
    x = 1 - y
    with mpmath.workdps(50):
        exact = 1 - (1 - mpmath.mpf(x)) ** b
        assert close(functions._mp_betainc(*mp(1, b, x)), exact)


def test_betainc_switch_grid_targets_small_b_and_the_switch_region():
    grid = functions._betainc_switch_grid()
    assert len(grid) == 186
    assert all(0 < x < 1 for _, _, x in grid)
    assert not set(grid) & set(functions._betainc_grid())
    # Small b with x close to 1, where the regression of finding 001 was.
    assert sum(b < 0.1 and x > 0.9999 for _, b, x in grid) >= 50


def test_betainc_large_grid_spans_both_tails_above_puruspe_switch():
    grid = functions._betainc_large_grid()
    assert len(grid) == 16 * 13
    assert all(a > 3000 and b > 3000 and 0 < x < 1 for a, b, x in grid)


@pytest.mark.parametrize("x", [-38.0, -20.0, -1.5, 0.0, 0.25, 3.0, 8.0])
def test_norm_cdf_matches_ncdf_and_incomplete_gamma(x):
    # mpmath.ncdf is a separate implementation; for x < 0 also
    # Phi(x) = Gamma(1/2, x^2 / 2) / (2 sqrt(pi)) (DLMF 7.11.2 with erfc = 2 Phi(-x sqrt 2)).
    with mpmath.workdps(50):
        (x,) = mp(x)
        assert close(functions._mp_norm_cdf(x), mpmath.ncdf(x))
        if x < 0:
            route = mpmath.gammainc(mpmath.mpf(0.5), x * x / 2) / (2 * mpmath.sqrt(mpmath.pi))
            assert close(functions._mp_norm_cdf(x), route)


def test_norm_cdf_and_sf_sum_to_one_and_mirror():
    with mpmath.workdps(50):
        for x in mp(-30.0, -2.0, 0.0, 1e-300, 5.0, 1e7):
            assert close(functions._mp_norm_cdf(x) + functions._mp_norm_sf(x), 1)
            assert functions._mp_norm_sf(x) == functions._mp_norm_cdf(-x)


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-20, 0.01, 0.25, 0.5 - 1e-15, 0.75, 1 - 1e-16])
def test_norm_ppf_inverts_the_cdf(p):
    # Phi(ppf(p)) = p to far beyond double precision (relative to min(p, 1 - p)).
    with mpmath.workdps(50):
        (p,) = mp(p)
        x = functions._mp_norm_ppf(p)
        if p < 0.5:
            assert close(functions._mp_norm_cdf(x), p)
        else:
            assert close(functions._mp_norm_sf(x), 1 - p)


@pytest.mark.parametrize("p", [0.001, 0.1, 0.3, 0.5 + 1e-10, 0.9])
def test_norm_ppf_matches_inverse_error_function(p):
    # ppf(p) = sqrt(2) erfinv(2p - 1) (DLMF 7.17), a different mpmath algorithm.
    with mpmath.workdps(50):
        (p,) = mp(p)
        route = mpmath.sqrt(2) * mpmath.erfinv(2 * p - 1)
        assert close(functions._mp_norm_ppf(p), route, digits=35)
        assert functions._mp_norm_ppf(mpmath.mpf(0.5)) == 0


def test_norm_isf_inverts_the_survival_function():
    with mpmath.workdps(50):
        for q in (5e-324, 1e-300, 1e-20, 0.05, 0.5 - 1e-10, 0.75, 1 - 1e-16):
            x = functions._mp_norm_isf(mpmath.mpf(q))
            if q < 0.5:
                assert x > 0 and close(functions._mp_norm_sf(x), mpmath.mpf(q))
            else:
                assert x < 0 and close(functions._mp_norm_cdf(x), 1 - mpmath.mpf(q))
        assert functions._mp_norm_isf(mpmath.mpf(0.5)) == 0
    assert [q for (q,) in functions.NORM_ISF.grid() if functions.NORM_ISF.input_tags(q)] == [0, 1]


def test_norm_logcdf_matches_the_integral_of_the_hazard():
    # log Phi(b) - log Phi(a) is the integral of phi / Phi, an independent route to
    # differences, and log Phi(0) = -log 2 fixes the constant.
    with mpmath.workdps(30):
        assert close(functions._mp_norm_logcdf(mpmath.mpf(0)), -mpmath.log(2), digits=28)
        for a, b in ((-10, -9), (-3, 0), (0, 2), (4, 5)):
            got = functions._mp_norm_logcdf(mpmath.mpf(b)) - functions._mp_norm_logcdf(
                mpmath.mpf(a)
            )
            route = mpmath.quad(lambda x: mpmath.npdf(x) / mpmath.ncdf(x), [a, (a + b) / 2, b])
            assert close(got, route, digits=20)
        # Far above 0 the value is -Q - Q^2 / 2 - ..., far below 0 the logarithm of the
        # asymptotic form phi(x) / |x| (1 - 1 / x^2 + 3 / x^4 - ...).
        q = functions._mp_norm_sf(mpmath.mpf(30))
        assert close(functions._mp_norm_logcdf(mpmath.mpf(30)), -q, digits=28)
        x = mpmath.mpf(-1e10)
        route = -x * x / 2 - mpmath.log(2 * mpmath.pi) / 2 - mpmath.log(-x) + mpmath.log1p(-(x**-2))
        assert close(functions._mp_norm_logcdf(x), route, digits=28)


def test_norm_logcdf_condition_matches_the_tolerance_reason():
    with mpmath.workdps(40):
        normal = [x for (x,) in functions.NORM_LOGCDF.grid() if abs(x) <= 37.5]
        worst, at = max((functions.norm_logcdf_condition(x), x) for x in normal)
        assert at == 37.5 and 1407 < worst < 1408
        assert 2 * worst * 2.0**-53 < functions.NORM_LOGCDF.tolerance
        assert abs(functions.norm_logcdf_condition(-1e10) - 2) < 1e-10


def test_norm_ppf_poles_are_tagged_by_rule():
    assert functions._norm_ppf_tags(0.0) == [POLE]
    assert functions._norm_ppf_tags(1.0) == [POLE]
    assert functions._norm_ppf_tags(5e-324) == []
    assert functions._norm_ppf_tags(1 - 2.0**-53) == []


@pytest.mark.parametrize("spec", [functions.NORM_CDF, functions.NORM_SF])
def test_norm_condition_numbers_match_the_tolerance_reasons(spec):
    # The largest |x phi / Phi| at a normal, nonzero point of the grid (the lower
    # tail of the cdf, mirrored for the sf).
    sign = 1 if spec is functions.NORM_CDF else -1
    with mpmath.workdps(30):
        worst = max(
            functions.norm_cdf_condition(sign * x)
            for (x,) in spec.grid()
            if spec.mpmath_fn(mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
    assert 1408 * 0.97 < worst <= 1408
    assert spec.tolerance >= 2 * worst * 2.0**-53


def test_norm_cdf_underflows_where_the_grid_description_says():
    with mpmath.workdps(30):
        cdf = functions._mp_norm_cdf
        assert cdf(mpmath.mpf(-37.51)) > mpmath.mpf(2) ** -1022 > cdf(mpmath.mpf(-37.53))
        assert cdf(mpmath.mpf(-38.48)) > mpmath.mpf(2) ** -1075 > cdf(mpmath.mpf(-38.50))
        assert functions._mp_norm_sf(mpmath.mpf(8.28)) > mpmath.mpf(2) ** -54
        assert functions._mp_norm_sf(mpmath.mpf(8.30)) < mpmath.mpf(2) ** -54


@pytest.mark.parametrize(
    ("a", "b", "x"),
    [(0.5, 0.5, 0.3), (2.0, 0.5, 0.9), (0.5, 50.0, 0.01), (25.0, 0.5, 0.97), (5000.0, 0.5, 0.9999)],
)
def test_betainc_continued_fraction_matches_series_and_mpmath(a, b, x):
    # Both branches (direct and complement) of the continued fraction against
    # the positive-term series used for betainc and against mpmath.betainc.
    with mpmath.workdps(50):
        a, b, x = mp(a, b, x)
        cf = functions._mp_betainc_cf(a, b, x)
        assert close(cf, functions._mp_betainc(a, b, x))
        assert close(cf, mpmath.betainc(a, b, 0, x, regularized=True), digits=35)


@pytest.mark.parametrize(
    "x", [-1e300, -1e5, -40.0, -3.0, -0.5, -1e-10, 0.0, 1e-300, 0.25, 7.5, 1e20]
)
def test_t_cdf_matches_closed_forms_for_df_1_2_3(x):
    # A&S 26.7.3 / 26.7.4 for df = 1 (Cauchy), 2 and 3, written for x < 0
    # without cancellation; the upper half follows from F(x) = 1 - F(-x).
    #   df = 1: F(x) = atan(-1/x) / pi
    #   df = 2: F(x) = 1 / (s (s - x)) with s = sqrt(2 + x^2)
    #   df = 3: F(x) = (2 phi - sin 2 phi) / (2 pi), phi = atan(-sqrt(3) / x)
    with mpmath.workdps(60):
        (x,) = mp(x)
        lower = -abs(x)
        if lower == 0:
            exact = {1: mpmath.mpf(1) / 2, 2: mpmath.mpf(1) / 2, 3: mpmath.mpf(1) / 2}
        else:
            s = mpmath.sqrt(2 + lower * lower)
            phi = mpmath.atan(-mpmath.sqrt(3) / lower)
            exact = {
                1: mpmath.atan(-1 / lower) / mpmath.pi,
                2: 1 / (s * (s - lower)),
                3: (2 * phi - mpmath.sin(2 * phi)) / (2 * mpmath.pi),
            }
        for df, tail in exact.items():
            if df == 3 and abs(x) > 1e5:
                continue  # 2 phi - sin 2 phi cancels beyond 60 digits
            want = tail if x <= 0 else 1 - tail
            assert close(functions._mp_t_cdf(mpmath.mpf(df), x), want), df


@pytest.mark.parametrize(
    ("df", "x"),
    [
        (0.1, -40.0),
        (0.5, 0.25),
        (2.5, -3.0),
        (7.5, -1.5),
        (50.0, 2.0),
        (1e8, -3.0),
        (1e8, -30.0),
        (1e5, -20.0),
    ],
)
def test_t_cdf_matches_hypergeometric_series(df, x):
    # F(x) = 1/2 + x Gamma((df+1)/2) / (sqrt(pi df) Gamma(df/2))
    #        * 2F1(1/2, (df+1)/2; 3/2; -x^2/df)                      (A&S 26.7.1 integrated)
    # a different mpmath algorithm (hyp2f1 with its transformations). 1/2 + ...
    # cancels to F, which is 4.9e-198 at (1e8, -30), so it runs at 300 digits.
    with mpmath.workdps(300):
        df, x = mp(df, x)
        c = mpmath.gamma((df + 1) / 2) / (mpmath.sqrt(mpmath.pi * df) * mpmath.gamma(df / 2))
        route = mpmath.mpf(1) / 2 + x * c * mpmath.hyp2f1(0.5, (df + 1) / 2, 1.5, -x * x / df)
    with mpmath.workdps(50):
        assert close(functions._mp_t_cdf(df, x), route)


@pytest.mark.parametrize(
    ("df", "x"), [(1e4, -30.0), (1e3, -40.0), (1e6, -1e3), (10.0, -1e5), (0.5, -1e300)]
)
def test_t_lower_tail_matches_beta_series_in_the_deep_tails(df, x):
    # The continued fraction against the positive-term series DLMF 8.17.8
    # (_mp_betainc, itself tested above) at h = df / (df + x^2). The series
    # needs about 1 / (1 - h) terms, so it is used only where h is not near 1.
    with mpmath.workdps(50):
        df, x = mp(df, x)
        series = functions._mp_betainc(df / 2, mpmath.mpf(1) / 2, df / (df + x * x)) / 2
        assert close(functions._mp_t_lower_tail(df, x), series)


def test_t_cdf_and_sf_sum_to_one_and_mirror():
    with mpmath.workdps(50):
        for df in mp(0.1, 3.0, 1e8):
            for x in mp(-1e300, -2.0, 0.0, 1e-10, 40.0):
                assert close(functions._mp_t_cdf(df, x) + functions._mp_t_sf(df, x), 1)
                assert functions._mp_t_sf(df, x) == functions._mp_t_cdf(df, -x)


@pytest.mark.parametrize(
    ("df", "p"),
    [
        (0.1, 1e-20),
        (0.5, 0.4999999999),
        (2.5, 5e-324),
        (10.0, 0.05),
        (1e3, 1e-100),
        (1e8, 0.25),
        (1e8, 0.999),
    ],
)
def test_t_ppf_inverts_the_cdf(df, p):
    # F(ppf(p)) = p to far beyond double precision (relative to min(p, 1 - p)).
    with mpmath.workdps(50):
        df, p = mp(df, p)
        x = functions._mp_t_ppf(df, p)
        if p < 0.5:
            assert close(functions._mp_t_cdf(df, x), p)
        else:
            assert close(functions._mp_t_sf(df, x), 1 - p)


@pytest.mark.parametrize("p", [1e-300, 1e-10, 0.25, 0.5 - 1e-10, 0.5, 0.75, 1 - 1e-15])
def test_t_ppf_matches_closed_forms_for_df_1_and_2(p):
    # df = 1: tan(pi (p - 1/2)); df = 2: (2p - 1) / sqrt(2 p (1 - p)) (A&S 26.7.1 inverted).
    # p - 1/2 and 1 - p are exact for the double p at 60 digits.
    with mpmath.workdps(60):
        (p,) = mp(p)
        cauchy = -1 / mpmath.tan(mpmath.pi * p) if p < 0.25 else mpmath.tan(mpmath.pi * (p - 0.5))
        two = (2 * p - 1) / mpmath.sqrt(2 * p * (1 - p))
        for df, want in ((1, cauchy), (2, two)):
            got = functions._mp_t_ppf(mpmath.mpf(df), p)
            assert got == want == 0 if p == 0.5 else close(got, want, digits=40)


def test_t_isf_inverts_the_survival_function():
    with mpmath.workdps(50):
        for df, q in ((0.5, 1e-20), (1.0, 2.0**-1022), (3.0, 5e-324), (10.0, 0.05), (1e4, 0.9)):
            df, q = mp(df, q)
            x = functions._mp_t_isf(df, q)
            if q < 0.5:
                assert x > 0 and close(functions._mp_t_sf(df, x), q)
            else:
                assert x < 0 and close(functions._mp_t_cdf(df, x), 1 - q)
        assert functions._mp_t_isf(mpmath.mpf(3), mpmath.mpf(0.5)) == 0


def test_t_isf_log_magnitude_matches_the_tolerance_reason():
    # df = 1 has the closed form 1 / tan(pi q); smaller df overflow at tiny q.
    with mpmath.workdps(40):
        x = 1 / mpmath.tan(mpmath.pi * mpmath.mpf(2.0**-1022))
        assert close(functions._mp_t_isf(mpmath.mpf(1), mpmath.mpf(2.0**-1022)), x, digits=35)
        assert 1.43e307 < x < 1.44e307 and 707.2 < mpmath.log(x) < 707.3
        assert mpmath.log(functions._T_MAX) * 2.0**-53 < functions.T_ISF.tolerance / 2
    tagged = {q for df, q in functions.T_ISF.grid() if functions.T_ISF.input_tags(df, q)}
    assert tagged == {0.0, 1.0}


def test_t_ppf_poles_are_tagged_by_rule():
    assert functions._t_ppf_tags(3.0, 0.0) == [POLE]
    assert functions._t_ppf_tags(3.0, 1.0) == [POLE]
    assert functions._t_ppf_tags(3.0, 5e-324) == []
    assert functions._t_ppf_tags(3.0, 1 - 2.0**-53) == []


@pytest.mark.parametrize("spec", [functions.T_CDF, functions.T_SF])
def test_t_condition_numbers_match_the_tolerance_reasons(spec):
    # The largest |x f / F| at a normal, nonzero point of the grid (the lower
    # tail of the cdf, mirrored for the sf), at df = 1e8, x = -30.
    sign = 1 if spec is functions.T_CDF else -1
    with mpmath.workdps(30):
        worst, where = max(
            (functions.t_cdf_condition(df, sign * x), (df, sign * x))
            for df, x in spec.grid()
            if spec.mpmath_fn(mpmath.mpf(df), mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
    assert 900 < worst < 902
    assert where == (1e8, -30.0)
    # 2e-13 is 2x the 1.0e-13 bound to two digits (2 * 901 * 2^-53 = 2.0006e-13).
    assert spec.tolerance >= 1.99 * worst * 2.0**-53


def test_t_ppf_log_magnitude_matches_the_tolerance_reason():
    # The largest |log|x|| at a finite, normal quantile of the committed data
    # (df = 1, p = 1e-300), against the tolerance's 2 |L| 2^-53 bound.
    data = Path(__file__).resolve().parent.parent / "data" / "t_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(abs(y))), r["in"]["df"][0], r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= abs(y) < math.inf
    ]
    worst, df, p = max(logs)
    assert (df, p) == (1.0, 1e-300)
    assert 689.6 < worst < 689.7
    assert functions.T_PPF.tolerance >= 2 * worst * 2.0**-53


@pytest.mark.parametrize(
    ("a", "x"),
    [
        (0.01, 1e-5),
        (0.01, 0.5),
        (0.5, 0.3),
        (1.5, 2.0),
        (3.0, 10.0),
        (20.0, 20.5),
        (100.0, 90.0),
        (100.0, 130.0),
        (1000.0, 500.0),
        (1000.0, 1948.6832980505137),
        (0.1, 750.0),
    ],
)
def test_gamma_cdf_and_sf_match_mpmath_gammainc(a, x):
    # Both routes (series below a + 1, continued fraction above) against
    # mpmath's own hypergeometric evaluation, where that converges.
    with mpmath.workdps(50):
        a, x = mp(a, x)
        assert close(functions._mp_gamma_cdf(a, x), mpmath.gammainc(a, 0, x, regularized=True))
        assert close(
            functions._mp_gamma_sf(a, x), mpmath.gammainc(a, x, mpmath.inf, regularized=True)
        )


@pytest.mark.parametrize(
    ("a", "x"),
    [(1, 1e-10), (2, 0.5), (5, 750.0), (1000, 970.0), (10**5, 99000.0), (10**6, 990000.0)],
)
def test_gamma_cdf_matches_finite_sum_for_integer_a(a, x):
    # Q(a, x) = e^-x sum_{k<a} x^k / k! (DLMF 8.4.10), a different method that
    # also reaches a = 1e6, where mpmath.gammainc does not converge and SciPy
    # is 2.1e-10 off (P = 5.4e-24 at x = 990000). P = 1 - Q cancels to P, so
    # the sum runs with 60 digits more than P's magnitude needs.
    xm = mpmath.mpf(x)
    with mpmath.workdps(110):
        term = total = mpmath.mpf(1)
        for k in range(1, a):
            term *= xm / k
            total += term
        q = mpmath.exp(-xm) * total
        p = 1 - q
    with mpmath.workdps(50):
        assert close(functions._mp_gamma_sf(mpmath.mpf(a), xm), q)
        assert close(functions._mp_gamma_cdf(mpmath.mpf(a), xm), p)


@pytest.mark.parametrize("x", [1e-300, 1e-10, 0.3, 1.0, 2.0, 30.0, 700.0, 1e5])
def test_gamma_cdf_matches_closed_forms_for_a_one_half_and_one(x):
    # a = 1/2: P = erf(sqrt x), Q = erfc(sqrt x); a = 1: P = 1 - e^-x, Q = e^-x.
    with mpmath.workdps(50):
        (x,) = mp(x)
        half = mpmath.mpf(1) / 2
        assert close(functions._mp_gamma_cdf(half, x), mpmath.erf(mpmath.sqrt(x)))
        assert close(functions._mp_gamma_sf(half, x), mpmath.erfc(mpmath.sqrt(x)))
        assert close(functions._mp_gamma_cdf(mpmath.mpf(1), x), -mpmath.expm1(-x))
        assert close(functions._mp_gamma_sf(mpmath.mpf(1), x), mpmath.exp(-x))


def test_gamma_cdf_and_sf_sum_to_one_and_cover_the_ends():
    with mpmath.workdps(50):
        for a in mp(0.01, 3.0, 1e6):
            assert functions._mp_gamma_cdf(a, mpmath.mpf(0)) == 0
            assert functions._mp_gamma_sf(a, mpmath.mpf(0)) == 1
            for x in mp(1e-300, 0.5, 1e6 - 1, 1e6 + 1, 1e300):
                total = functions._mp_gamma_cdf(a, x) + functions._mp_gamma_sf(a, x)
                assert close(total, 1)


@pytest.mark.parametrize(
    ("a", "p"),
    [
        (0.01, 1e-3),
        (0.1, 5e-324),
        (0.5, 0.4999999999),
        (3.0, 0.05),
        (20.0, 1 - 1e-15),
        (1e3, 1e-100),
        (1e3, 5e-324),
        (1e5, 5e-324),
        (1e6, 1e-10),
        (1e6, 0.25),
        (1e6, 0.999),
    ],
)
def test_gamma_ppf_inverts_the_cdf(a, p):
    # P(ppf(p)) = p, or Q(ppf(p)) = 1 - p in the upper half, far beyond double
    # precision; includes the points where SciPy is off (p = 5e-324 for
    # a >= 100, and a = 1e6, p = 1e-10).
    with mpmath.workdps(50):
        a, p = mp(a, p)
        x = functions._mp_gamma_ppf(a, p)
        if p <= 0.5:
            assert close(functions._mp_gamma_cdf(a, x), p)
        else:
            assert close(functions._mp_gamma_sf(a, x), 1 - p)


@pytest.mark.parametrize("p", [1e-300, 1e-10, 0.25, 0.5, 0.75, 1 - 1e-15])
def test_gamma_ppf_matches_closed_forms_for_a_one_half_and_one(p):
    # a = 1: x = -log(1 - p); a = 1/2: x = erfinv(p)^2 (p = erf(sqrt x)); in the
    # upper half x = erfcinv(1 - p)^2, written with erfinv to stay accurate.
    # 1 - p is exact for the double p at 60 digits.
    with mpmath.workdps(60):
        (p,) = mp(p)
        assert close(functions._mp_gamma_ppf(mpmath.mpf(1), p), -mpmath.log1p(-p))
        half = functions._mp_gamma_ppf(mpmath.mpf(1) / 2, p)
        assert close(half, mpmath.erfinv(p) ** 2, digits=35)
    assert functions._mp_gamma_ppf(mpmath.mpf(3), mpmath.mpf(0)) == 0


def test_gamma_ppf_poles_are_tagged_by_rule():
    assert functions._gamma_ppf_tags(3.0, 1.0) == [POLE]
    assert functions._gamma_ppf_tags(3.0, 0.0) == []
    assert functions._gamma_ppf_tags(3.0, 5e-324) == []
    assert functions._gamma_ppf_tags(3.0, 1 - 2.0**-53) == []


@pytest.mark.parametrize(
    ("spec", "condition", "where"),
    [
        (functions.GAMMA_CDF, functions.gamma_cdf_condition, (1e6, 1e6 - 30 * 1e3)),
        (functions.GAMMA_SF, functions.gamma_sf_condition, (1e6, 1e6 + 30 * 1e3)),
    ],
)
def test_gamma_condition_numbers_match_the_tolerance_reasons(spec, condition, where):
    # The largest condition number at a normal, nonzero point of the grid is
    # 3.0e4 at a = 1e6, x = a -+ 30 sqrt(a): what a method that rounds x / a
    # loses there (3.3e-12) would not fit the tolerance, as the reason says.
    with mpmath.workdps(30):
        worst, at = max(
            (condition(a, x), (a, x))
            for a, x in spec.grid()
            if x > 0 and spec.mpmath_fn(mpmath.mpf(a), mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
    assert 3.0e4 < worst < 3.01e4
    assert at == where
    assert 3.3e-12 < worst * 2.0**-53 < 3.4e-12
    assert worst * 2.0**-53 > spec.tolerance
    # A careful method's k^2 2^-53 at k = 30 (1.0e-13) fits with room to
    # spare: a fifth of the 5e-13 tolerance (a tenth of the 1e-12 it had before
    # the owner tightened it on 2026-12-11).
    assert 30**2 * 2.0**-53 < spec.tolerance / 4


def test_gamma_ppf_log_magnitude_matches_the_tolerance_reason():
    # The largest |log x| at a nonzero, normal quantile of the committed data
    # (a = 0.01, p = 1e-3, x = 5.7e-301), against the tolerance's 2 |L| 2^-53 bound.
    data = Path(__file__).resolve().parent.parent / "data" / "gamma_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(y)), r["in"]["a"][0], r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < math.inf
    ]
    worst, a, p = max(logs)
    assert (a, p) == (0.01, 1e-3)
    assert 691.3 < worst < 691.4
    assert functions.GAMMA_PPF.tolerance >= 2 * worst * 2.0**-53


@pytest.mark.parametrize(
    ("a", "x"),
    [(0.01, 1e-3), (0.5, 0.5), (1.0, 1 / 750), (5.0, 1 / 750), (50.0, 1e5), (1e3, 1 / 1948.6),
     (1e4, 1e-4), (1e4, 1 / 13000), (3.0, 1e300)],
)  # fmt: skip
def test_invgamma_cdf_and_sf_match_mpmath_gammainc_at_the_reciprocal(a, x):
    # F(x) = Q(a, 1/x) and 1 - F(x) = P(a, 1/x), by mpmath.gammainc (a different
    # method from the series / continued fraction behind the datasets) with 1/x
    # formed at 60 extra bits; includes the subnormal results SciPy flushes to 0
    # (a = 5, x = 1/750 and a = 50, x = 1e5).
    with mpmath.workdps(50):
        a, x = mp(a, x)
        with mpmath.extraprec(60):
            t = 1 / x
        q = mpmath.gammainc(a, t, mpmath.inf, regularized=True)
        p = mpmath.gammainc(a, 0, t, regularized=True)
        assert close(functions._mp_invgamma_cdf(a, x), q)
        assert close(functions._mp_invgamma_sf(a, x), p)
        assert close(functions._mp_invgamma_cdf(a, x) + functions._mp_invgamma_sf(a, x), 1)


@pytest.mark.parametrize("x", [1e-3, 1 / 750, 0.5, 1.0, 3.0, 1e5, 1e300])
def test_invgamma_cdf_and_sf_match_closed_forms_for_a_one_half_and_one(x):
    # a = 1: F = e^(-1/x), 1 - F = -expm1(-1/x); a = 1/2: F = erfc(1/sqrt(x)),
    # 1 - F = erf(1/sqrt(x)).
    with mpmath.workdps(50):
        (x,) = mp(x)
        one, half = mpmath.mpf(1), mpmath.mpf(1) / 2
        assert close(functions._mp_invgamma_cdf(one, x), mpmath.exp(-1 / x))
        assert close(functions._mp_invgamma_sf(one, x), -mpmath.expm1(-1 / x))
        assert close(functions._mp_invgamma_cdf(half, x), mpmath.erfc(1 / mpmath.sqrt(x)))
        assert close(functions._mp_invgamma_sf(half, x), mpmath.erf(1 / mpmath.sqrt(x)))


def test_invgamma_cdf_and_sf_cover_the_ends():
    with mpmath.workdps(50):
        for a in mp(0.01, 3.0, 1e4):
            assert functions._mp_invgamma_cdf(a, mpmath.mpf(0)) == 0
            assert functions._mp_invgamma_sf(a, mpmath.mpf(0)) == 1
            # Where 1/x overflows a double the cdf still rounds to 0 and the sf to 1
            # (only the rounded double matters there: e^(-1/x) is about 10^(-4e309)).
            assert functions._mp_invgamma_cdf(a, mpmath.mpf(5e-324)) < mpmath.mpf(2) ** -1075
            assert 1 - functions._mp_invgamma_sf(a, mpmath.mpf(1e-310)) < mpmath.mpf(2) ** -54


@pytest.mark.parametrize(
    ("a", "p"),
    [(0.01, 5e-324), (0.1, 1 - 1e-15), (0.5, 5e-324), (0.5, 1 - 1e-15), (1.0, 1e-300),
     (3.0, 0.5), (5.0, 5e-324), (1e3, 5e-324), (1e4, 5e-324), (1e4, 0.5000000001),
     (0.01, 0.999)],
)  # fmt: skip
def test_invgamma_ppf_inverts_the_cdf(a, p):
    # F(ppf(p)) = p, or 1 - F(ppf(p)) = 1 - p in the upper half (1 - p is exact
    # at 50 digits), with F by mpmath.gammainc at 1/x; includes every kind of
    # point where SciPy or statrs is off (p = 5e-324, 1 - 1e-15 for small a).
    with mpmath.workdps(50):
        a, p = mp(a, p)
        x = functions._mp_invgamma_ppf(a, p)
        t = 1 / x
        if p <= 0.5:
            assert close(mpmath.gammainc(a, t, mpmath.inf, regularized=True), p)
        else:
            assert close(mpmath.gammainc(a, 0, t, regularized=True), 1 - p)


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-10, 0.25, 0.5, 0.75, 1 - 1e-15])
def test_invgamma_ppf_matches_the_closed_form_for_a_one(p):
    # a = 1: F(x) = e^(-1/x), so x = -1 / log(p); log(p) is exact enough for the
    # double p at 60 digits, also next to 1.
    with mpmath.workdps(60):
        (p,) = mp(p)
        assert close(functions._mp_invgamma_ppf(mpmath.mpf(1), p), -1 / mpmath.log(p))
    assert functions._mp_invgamma_ppf(mpmath.mpf(3), mpmath.mpf(0)) == 0


@pytest.mark.parametrize(
    ("spec", "condition"),
    [
        (functions.INVGAMMA_CDF, functions.invgamma_cdf_condition),
        (functions.INVGAMMA_SF, functions.invgamma_sf_condition),
    ],
)
def test_invgamma_condition_numbers_match_the_tolerance_reason(spec, condition):
    # The largest condition number at a normal, nonzero point is 3.0e3 at
    # a = 1e4, near 1/x = a -+ 30 sqrt(a): rounding 1/x costs at most 3.4e-13
    # there, inside the tolerance, while gamma's a = 1e5 and 1e6 would cost
    # 1.1e-12 and 3.3e-12, beyond it.
    with mpmath.workdps(30):
        worst, a = max(
            (condition(a, x), a)
            for a, x in spec.grid()
            if x > 0 and spec.mpmath_fn(mpmath.mpf(a), mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
        assert a == 1e4
        assert 3.0e3 < worst < 3.01e3
        assert worst * 2.0**-53 < 3.4e-13 < spec.tolerance
        for big, low, high in ((1e5, 1.0e-12, 1.1e-12), (1e6, 3.2e-12, 3.4e-12)):
            k30 = condition(big, 1 / (big + 30 * math.sqrt(big)))
            k30 = max(k30, condition(big, 1 / (big - 30 * math.sqrt(big))))
            assert low < k30 * 2.0**-53 < high
            assert k30 * 2.0**-53 > spec.tolerance


def test_invgamma_ppf_log_magnitude_matches_the_tolerance_reason():
    # The largest |log x| at a finite, normal quantile of the committed data
    # (a = 0.01, p = 0.999, x = 1.8e300), against the tolerance's 2 |L| 2^-53 bound.
    data = Path(__file__).resolve().parent.parent / "data" / "invgamma_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(y)), r["in"]["a"][0], r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < math.inf
    ]
    worst, a, p = max(logs)
    assert (a, p) == (0.01, 0.999)
    assert 691.3 < worst < 691.4
    assert functions.INVGAMMA_PPF.tolerance >= 2 * worst * 2.0**-53


@pytest.mark.parametrize("x", [5e-324, 1e-170, 4e-162, 1e-160, 1e-3, 0.5, 1.0, 3.0, 38.0, 1e4])
def test_chi_cdf_and_sf_match_closed_forms_for_k_one_two_three(x):
    # k = 1: F = erf(x / sqrt 2); k = 2: 1 - F = e^(-x^2/2); k = 3:
    # 1 - F = erfc(x / sqrt 2) + sqrt(2 / pi) x e^(-x^2/2) (DLMF 8.4.6 and 8.4.10),
    # computed from x itself, so also where x * x is subnormal or 0 in a double
    # (mpmath.erfc overflows internally above about 1e154: see the ends test).
    with mpmath.workdps(50):
        (x,) = mp(x)
        one, two, three = mp(1, 2, 3)
        s2 = mpmath.sqrt(2)
        e = mpmath.exp(-x * x / 2)
        assert close(functions._mp_chi_cdf(one, x), mpmath.erf(x / s2))
        assert close(functions._mp_chi_sf(one, x), mpmath.erfc(x / s2))
        assert close(functions._mp_chi_cdf(two, x), -mpmath.expm1(-x * x / 2))
        assert close(functions._mp_chi_sf(two, x), e)
        sf3 = mpmath.erfc(x / s2) + mpmath.sqrt(2 / mpmath.pi) * x * e
        assert close(functions._mp_chi_sf(three, x), sf3)
        assert close(functions._mp_chi_cdf(three, x) + sf3, 1)


@pytest.mark.parametrize(
    ("k", "x"),
    [(1.0, 1e-160), (5.0, 2.0), (100.0, 0.00447213595499958), (161.0, 44.721359549995796),
     (1e3, 20.0), (1e3, 37.416573867739416)],
)  # fmt: skip
def test_chi_cdf_and_sf_match_mpmath_gammainc_at_half_the_square(k, x):
    # F(x) = P(k/2, x^2/2) by mpmath.gammainc (a different method from the series
    # and continued fraction behind the datasets), with x^2/2 formed exactly.
    with mpmath.workdps(50):
        k, x = mp(k, x)
        t = x * x / 2  # exact: x has 53 bits and the precision is 169
        assert close(functions._mp_chi_cdf(k, x), mpmath.gammainc(k / 2, 0, t, regularized=True))
        assert close(
            functions._mp_chi_sf(k, x), mpmath.gammainc(k / 2, t, mpmath.inf, regularized=True)
        )


@pytest.mark.parametrize("x", [75.87726479572596, 119.34253511267173])
def test_chi_cdf_and_sf_match_the_finite_sum_at_k_ten_thousand(x):
    # Where SciPy is 1.3e-12 (cdf) and 5.1e-12 (sf) off: Q(a, t) = e^-t
    # sum_{j<a} t^j / j! (DLMF 8.4.10) for the integer a = k/2 = 5000, with
    # 60 digits more than P = 1 - Q's magnitude needs.
    xm = mpmath.mpf(x)
    with mpmath.workdps(400):
        t = xm * xm / 2
        term = total = mpmath.mpf(1)
        for j in range(1, 5000):
            term *= t / j
            total += term
        q = mpmath.exp(-t) * total
        p = 1 - q
    with mpmath.workdps(50):
        assert close(functions._mp_chi_sf(mpmath.mpf(1e4), xm), q)
        assert close(functions._mp_chi_cdf(mpmath.mpf(1e4), xm), p)


def test_chi_cdf_and_sf_cover_the_ends():
    with mpmath.workdps(50):
        for k in mp(1, 161, 1e4):
            assert functions._mp_chi_cdf(k, mpmath.mpf(0)) == 0
            assert functions._mp_chi_sf(k, mpmath.mpf(0)) == 1
            # Where x * x overflows a double, the cdf still rounds to 1 and the sf to 0.
            for x in mp(1e155, 1e300):
                assert 1 - functions._mp_chi_cdf(k, x) < mpmath.mpf(2) ** -54
                assert functions._mp_chi_sf(k, x) < mpmath.mpf(2) ** -1075


@pytest.mark.parametrize(
    ("k", "p"),
    [(1.0, 5e-324), (1.0, 1e-300), (2.0, 5e-324), (10.0, 5e-324), (300.0, 5e-324),
     (1e4, 5e-324), (3.0, 0.5), (161.0, 0.999), (1.0, 1 - 1e-15), (1e4, 1 - 1e-15)],
)  # fmt: skip
def test_chi_ppf_inverts_the_cdf(k, p):
    # F(ppf(p)) = p, or 1 - F(ppf(p)) = 1 - p in the upper half (1 - p exact),
    # with F by mpmath.gammainc at x^2/2; includes every kind of point where
    # SciPy or statrs is off.
    with mpmath.workdps(50):
        k, p = mp(k, p)
        x = functions._mp_chi_ppf(k, p)
        t = x * x / 2
        if p <= 0.5:
            assert close(mpmath.gammainc(k / 2, 0, t, regularized=True), p, 35)
        else:
            assert close(mpmath.gammainc(k / 2, t, mpmath.inf, regularized=True), 1 - p, 35)


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-158, 1e-10, 0.25, 0.5, 0.75, 1 - 1e-15])
def test_chi_ppf_matches_closed_forms_for_k_one_and_two(p):
    # k = 1: x = sqrt(2) erfinv(p); k = 2: x = sqrt(-2 log(1 - p)).
    with mpmath.workdps(60):
        (p,) = mp(p)
        one, two = mp(1, 2)
        assert close(functions._mp_chi_ppf(one, p), mpmath.sqrt(2) * mpmath.erfinv(p))
        assert close(functions._mp_chi_ppf(two, p), mpmath.sqrt(-2 * mpmath.log1p(-p)))
    assert functions._mp_chi_ppf(mpmath.mpf(3), mpmath.mpf(0)) == 0


@pytest.mark.parametrize(
    ("spec", "condition", "gamma_condition"),
    [
        (functions.CHI_CDF, functions.chi_cdf_condition, functions.gamma_cdf_condition),
        (functions.CHI_SF, functions.chi_sf_condition, functions.gamma_sf_condition),
    ],
)
def test_chi_condition_numbers_match_the_tolerance_reason(spec, condition, gamma_condition):
    # Rounding x * x costs gamma's condition number at t = x^2/2 (half the chi
    # condition number) times 2^-53: at most 2.1e3 at k = 1e4, near
    # t = a -+ 30 sqrt(a), so 2.4e-13, inside the tolerance; at k = 2e6
    # (gamma's a = 1e6) it would cost 3.3e-12, beyond it.
    with mpmath.workdps(30):
        assert close(condition(5.0, 2.0), 2 * gamma_condition(2.5, 2.0), 25)
        worst, k = max(
            (condition(k, x) / 2, k)
            for k, x in spec.grid()
            if 0 < x < 1e154
            and spec.mpmath_fn(mpmath.mpf(k), mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
        assert k == 1e4
        assert 2.12e3 < worst < 2.13e3
        assert worst * 2.0**-53 < 2.4e-13 < spec.tolerance
        a = 1e6
        k30 = max(
            gamma_condition(a, a + 30 * math.sqrt(a)), gamma_condition(a, a - 30 * math.sqrt(a))
        )
        assert 3.3e-12 < k30 * 2.0**-53 < 3.4e-12


def test_chi_ppf_log_magnitude_matches_the_tolerance_reason():
    # The largest |log(x / sqrt 2)| at a nonzero, normal quantile of the committed
    # data (k = 1, p = 1e-300, x = 1.25e-300), against the 2 |L / 2| 2^-53 bound.
    data = Path(__file__).resolve().parent.parent / "data" / "chi_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(y / math.sqrt(2))), r["in"]["k"][0], r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < math.inf
    ]
    worst, k, p = max(logs)
    assert (k, p) == (1.0, 1e-300)
    assert 690.8 < worst < 691.0
    assert functions.CHI_PPF.tolerance >= 2 * worst * 2.0**-53


@pytest.mark.parametrize("x", [5e-324, 1e-300, 1e-16, 1e-5, 0.5, 1.0, 37.5, 708.5, 745.0])
def test_expon_cdf_and_sf_match_the_gamma_routes_and_the_series(x):
    # The exponential distribution is the gamma distribution with shape 1:
    # F = P(1, x) (the gamma_cdf series / continued fraction, and
    # mpmath.gammainc), Q = Q(1, x). For small x also the series
    # x - x^2/2 + x^3/6 - ..., summed directly.
    with mpmath.workdps(50):
        (x,) = mp(x)
        one = mpmath.mpf(1)
        assert close(functions._mp_expon_cdf(x), functions._mp_gamma_cdf(one, x))
        assert close(functions._mp_expon_sf(x), functions._mp_gamma_sf(one, x))
        route = mpmath.gammainc(one, 0, x, regularized=True)
        assert close(functions._mp_expon_cdf(x), route)
        assert close(functions._mp_expon_cdf(x) + functions._mp_expon_sf(x), 1)
        if x < 1e-3:
            series = mpmath.fsum((-1) ** (k + 1) * x**k / mpmath.factorial(k) for k in range(1, 40))
            assert close(functions._mp_expon_cdf(x), series)


def test_expon_cdf_and_sf_below_the_support():
    with mpmath.workdps(50):
        for x in mp(-1e300, -1.0, -0.25, 0.0):
            assert functions._mp_expon_cdf(x) == 0
            assert functions._mp_expon_sf(x) == 1


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-16, 0.25, 0.5, 0.75, 1 - 1e-10, 1 - 2.0**-53])
def test_expon_ppf_inverts_the_cdf_and_matches_the_log(p):
    # F(ppf(p)) = p (relative to min(p, 1 - p)), and ppf(p) = -log(1 - p) with
    # 1 - p exact (1200 bits hold 1 - 2^-1074).
    with mpmath.workdps(50):
        (p,) = mp(p)
        x = functions._mp_expon_ppf(p)
        if p < 0.5:
            assert close(functions._mp_expon_cdf(x), p)
        else:
            assert close(functions._mp_expon_sf(x), 1 - p)
        with mpmath.workprec(1200):
            route = -mpmath.log(1 - p)
        assert close(x, route)
        assert functions._mp_expon_ppf(mpmath.mpf(0)) == 0


def test_expon_ppf_poles_are_tagged_by_rule():
    assert functions._expon_ppf_tags(1.0) == [POLE]
    assert functions._expon_ppf_tags(0.0) == []
    assert functions._expon_ppf_tags(1 - 2.0**-53) == []


def test_expon_condition_numbers_match_the_tolerance_reasons():
    # cdf: at most 1 (x / (e^x - 1)); sf: x, 708.4 at the last normal result.
    with mpmath.workdps(30):
        grid = [x for (x,) in functions.EXPON_CDF.grid() if x > 0]
        assert max(functions.expon_cdf_condition(x) for x in grid) <= 1
        last_normal = max(
            x for x in grid if functions._mp_expon_sf(mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
        assert last_normal == 708.25
        assert (
            functions.expon_sf_condition(708.4) * 2.0**-53 < 7.9e-14 < functions.EXPON_SF.tolerance
        )


def test_expon_sf_underflows_where_the_grid_description_says():
    with mpmath.workdps(30):
        sf = functions._mp_expon_sf
        assert sf(mpmath.mpf(708.39)) > mpmath.mpf(2) ** -1022 > sf(mpmath.mpf(708.41))
        assert sf(mpmath.mpf(745.13)) > mpmath.mpf(2) ** -1075 > sf(mpmath.mpf(745.14))
        assert functions._mp_expon_cdf(mpmath.mpf(37.4)) < 1 - mpmath.mpf(2) ** -54
        assert functions._mp_expon_cdf(mpmath.mpf(37.5)) > 1 - mpmath.mpf(2) ** -54


@pytest.mark.parametrize("x", [5e-324, 1e-300, 1e-16, 1e-5, 0.5, 1.0, 37.5, 708.5, 745.0])
def test_weibull_with_shape_1_is_the_exponential(x):
    # Shape 1, scale 1 is the exponential distribution with rate 1.
    with mpmath.workdps(50):
        (x,) = mp(x)
        one = mpmath.mpf(1)
        assert close(functions._mp_weibull_cdf(one, one, x), functions._mp_expon_cdf(x))
        assert close(functions._mp_weibull_sf(one, one, x), functions._mp_expon_sf(x))


@pytest.mark.parametrize(
    ("k", "scale", "x"),
    [(0.1, 2.0**-500, 2.0**-510), (0.5, 1.0, 0.3), (1.5, 1024.0, 900.0), (2.1, 2.0**500, 2.0**501),
     (3.5, 2.0**-10, 2.0**-11), (10.0, 1.0, 1.2), (100.0, 1024.0, 1030.0)],
)  # fmt: skip
def test_weibull_cdf_and_sf_match_the_integral_of_the_density(k, scale, x):
    # F(x) = integral of f(s) = (k / lambda) (s/lambda)^(k-1) exp(-(s/lambda)^k)
    # from 0 to x, by quadrature in w with s/lambda = w^m, m = ceil(1/k), which
    # removes the singularity at 0 for k < 1: the integrand is
    # m k w^(m k - 1) exp(-w^(m k)).
    with mpmath.workdps(50):
        k, scale, x = mp(k, scale, x)
        m = math.ceil(1 / k)
        end = (x / scale) ** (mpmath.mpf(1) / m)
        integral = mpmath.quad(
            lambda w: m * k * w ** (m * k - 1) * mpmath.exp(-(w ** (m * k))), [0, end / 2, end]
        )
        cdf = functions._mp_weibull_cdf(k, scale, x)
        assert close(cdf, integral)
        assert close(cdf + functions._mp_weibull_sf(k, scale, x), 1)


def test_weibull_cdf_and_sf_below_the_support():
    with mpmath.workdps(50):
        for k in mp(0.1, 2.0, 100.0):
            for x in mp(-1e300, -1.0, 0.0):
                assert functions._mp_weibull_cdf(k, mpmath.mpf(2), x) == 0
                assert functions._mp_weibull_sf(k, mpmath.mpf(2), x) == 1


def test_weibull_grid_has_exact_standardised_x():
    # Every positive x is u * lambda with u and x normal doubles, so x / lambda
    # is exact (the tolerance reasons rely on it).
    grid = functions.WEIBULL_CDF.grid()
    assert len(grid) == 1139
    for k, scale, x in grid:
        assert math.frexp(scale)[0] == 0.5  # a power of two
        if x > 0:
            u = x / scale
            assert 2.0**-1022 <= u < math.inf and u * scale == x


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-16, 0.25, 0.5, 0.75, 1 - 1e-10, 1 - 2.0**-53])
@pytest.mark.parametrize(("k", "scale"), [(0.1, 2.0**-500), (2.1, 1.0), (100.0, 2.0**500)])
def test_weibull_ppf_inverts_the_cdf_and_matches_the_log(k, scale, p):
    # F(ppf(p)) = p (relative to min(p, 1 - p)), and ppf(p) = lambda
    # (-log(1 - p))^(1/k) with 1 - p exact (1200 bits hold 1 - 2^-1074).
    with mpmath.workdps(50):
        k, scale, p = mp(k, scale, p)
        x = functions._mp_weibull_ppf(k, scale, p)
        if p < 0.5:
            assert close(functions._mp_weibull_cdf(k, scale, x), p)
        else:
            assert close(functions._mp_weibull_sf(k, scale, x), 1 - p)
        with mpmath.workprec(1200):
            route = scale * mpmath.exp(mpmath.log(-mpmath.log(1 - p)) / k)
        assert close(x, route)
        assert functions._mp_weibull_ppf(k, scale, mpmath.mpf(0)) == 0


def test_weibull_ppf_poles_are_tagged_by_rule():
    assert functions._weibull_ppf_tags(2.0, 1.0, 1.0) == [POLE]
    assert functions._weibull_ppf_tags(2.0, 1.0, 0.0) == []
    assert functions._weibull_ppf_tags(2.0, 1.0, 1 - 2.0**-53) == []


def test_weibull_condition_numbers_match_the_tolerance_reasons():
    # cdf: at most 1 in t; sf: t, below 708.4 at every normal result.
    with mpmath.workdps(30):
        grid = [(k, s, x) for k, s, x in functions.WEIBULL_CDF.grid() if x > 0]
        assert max(functions.weibull_cdf_condition_in_t(*p) for p in grid) <= 1
        normal = [p for p in grid if functions._mp_weibull_sf(*mp(*p)) >= mpmath.mpf(2) ** -1022]
        worst = max(functions.weibull_sf_condition_in_t(*p) for p in normal)
        assert 700 < worst < 708.4
        assert 708.4 * 2.0**-53 < 7.9e-14
        assert 708.4 * 1.04 * 2.0**-53 < 8.2e-14 < functions.WEIBULL_SF.tolerance


def test_weibull_ppf_rounding_of_one_over_k_matches_the_tolerance_reason():
    # Rounding 1/k costs |log(x/lambda)| 2^-53; the largest at a normal result.
    path = Path(__file__).resolve().parent.parent / "data" / "weibull_ppf.jsonl"
    rows = [json.loads(line) for line in path.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(y / r["in"]["lambda"][0])), r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < math.inf
    ]
    worst, p = max(logs)
    assert p == 5e-324
    assert 744.4 < worst < 744.5
    assert worst * 2.0**-53 < 8.3e-14 < functions.WEIBULL_PPF.tolerance


@pytest.mark.parametrize(("mu", "sigma"), [(0.0, 0.25), (-3.0, 0.5), (0.0, 1.0), (2.0, 4.0)])
def test_lognorm_cdf_and_sf_match_mpmath_ncdf(mu, sigma):
    # Checks the wiring (ln x, mu, sigma, the sign of w) at every grid point.
    # mpmath.ncdf is erfc(-w / sqrt 2) / 2 for w < 0, the same formula as
    # _mp_norm_cdf, and (1 + erf(w / sqrt 2)) / 2 for w >= 0; the independent
    # check of the tails is the quadrature test below.
    with mpmath.workdps(50):
        for m, s, x in functions.LOGNORM_CDF.grid():
            if (m, s) != (mu, sigma) or x <= 0:
                continue
            m, s, x = mp(m, s, x)
            w = (mpmath.log(x) - m) / s
            assert close(functions._mp_lognorm_cdf(m, s, x), mpmath.ncdf(w))
            assert close(functions._mp_lognorm_sf(m, s, x), mpmath.ncdf(-w))


@pytest.mark.parametrize(
    ("mu", "sigma", "w"),
    [(0.0, 0.25, -1.0), (-3.0, 0.5, -37.5), (-3.0, 0.5, -8.0), (0.0, 1.0, 0.0), (0.0, 1.0, 1.5),
     (0.0, 1.0, -30.0), (2.0, 4.0, -12.0), (2.0, 4.0, 37.5), (0.0, 0.25, 20.0)],
)  # fmt: skip
def test_lognorm_cdf_and_sf_match_the_integral_of_the_density(mu, sigma, w):
    # F(x) = integral of f(s) = phi((ln s - mu) / sigma) / (s sigma) from 0 to
    # x; with s = exp(mu + sigma (w - u)), w = (ln x - mu) / sigma, the
    # integrand is phi(w - u) for u from 0 to infinity, and 1 - F(x) is the
    # integral of phi(w + u). Both tails are integrated directly, out to the
    # last normal result (|w| = 37.5), so no erfc is involved. The breakpoints
    # follow the e^(-|w| u) decay; quadrature gives 47 or more digits here.
    with mpmath.workdps(50):
        x = float(mpmath.exp(mu + sigma * mpmath.mpf(w)))
        mu, sigma, x = mp(mu, sigma, x)
        w = (mpmath.log(x) - mu) / sigma
        h = 1 / (1 + abs(w))
        points = [0, h, 4 * h, 16 * h, 64 * h, mpmath.inf]

        def tail(sign):
            # phi(w + sign u) = phi(w) exp(-sign w u - u^2 / 2); phi(w) is taken
            # out so the integrand is at most 1.
            phi = mpmath.exp(-(w**2) / 2) / mpmath.sqrt(2 * mpmath.pi)
            return phi * mpmath.quad(lambda u: mpmath.exp(-sign * w * u - u**2 / 2), points)

        cdf = functions._mp_lognorm_cdf(mu, sigma, x)
        sf = functions._mp_lognorm_sf(mu, sigma, x)
        # The smaller of F and 1 - F is integrated (the larger one's integrand
        # peaks far from the breakpoints); the other follows from F + (1 - F) = 1.
        if w <= 0:
            assert close(cdf, tail(-1))
        if w >= 0:
            assert close(sf, tail(1))
        assert close(cdf + sf, 1)


def test_lognorm_cdf_and_sf_below_the_support():
    with mpmath.workdps(50):
        for x in mp(-1e300, -1.0, 0.0):
            assert functions._mp_lognorm_cdf(mpmath.mpf(0), mpmath.mpf(1), x) == 0
            assert functions._mp_lognorm_sf(mpmath.mpf(0), mpmath.mpf(1), x) == 1


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-16, 0.25, 0.5, 0.75, 1 - 1e-10, 1 - 2.0**-53])
@pytest.mark.parametrize(("mu", "sigma"), [(0.0, 0.25), (-3.0, 0.5), (2.0, 4.0)])
def test_lognorm_ppf_inverts_the_cdf_and_matches_erfinv(mu, sigma, p):
    # F(ppf(p)) = p (relative to min(p, 1 - p)), and ppf(p) = exp(mu + sigma
    # sqrt(2) erfinv(2p - 1)) with 2p - 1 exact at 1200 bits (for p >= 1e-300).
    with mpmath.workdps(50):
        mu, sigma, p = mp(mu, sigma, p)
        x = functions._mp_lognorm_ppf(mu, sigma, p)
        if p < 0.5:
            assert close(functions._mp_lognorm_cdf(mu, sigma, x), p)
        else:
            assert close(functions._mp_lognorm_sf(mu, sigma, x), 1 - p)
        if p >= 1e-300:
            with mpmath.workprec(1200):
                route = mpmath.exp(mu + sigma * mpmath.sqrt(2) * mpmath.erfinv(2 * p - 1))
            assert close(x, route)
        assert functions._mp_lognorm_ppf(mu, sigma, mpmath.mpf(0)) == 0


def test_lognorm_ppf_poles_are_tagged_by_rule():
    assert functions._lognorm_ppf_tags(0.0, 1.0, 1.0) == [POLE]
    assert functions._lognorm_ppf_tags(0.0, 1.0, 0.0) == []
    assert functions._lognorm_ppf_tags(0.0, 1.0, 1 - 2.0**-53) == []


def test_lognorm_rounding_costs_match_the_tolerance_reasons():
    # The largest cost of rounding ln x and w at a normal result, in 2^-53.
    with mpmath.workdps(30):
        grid = [p for p in functions.LOGNORM_CDF.grid() if p[2] > 0]
        tiny = mpmath.mpf(2) ** -1022
        for upper, fn, bound, at in (
            (False, functions._mp_lognorm_cdf, 3.4e-13, (-3.0, 0.5, -37.5)),
            (True, functions._mp_lognorm_sf, 3.2e-13, (2.0, 4.0, 37.5)),
        ):
            normal = [p for p in grid if fn(*mp(*p)) >= tiny]
            cost, point = max((functions.lognorm_rounding_cost(*p, upper), p) for p in normal)
            assert 0.9 * bound < cost * 2.0**-53 < bound < functions.LOGNORM_CDF.tolerance / 2
            mu, sigma, x = mp(*point)
            assert point[:2] == at[:2] and close(functions._lognorm_w(mu, sigma, x), at[2], 10)


def test_lognorm_ppf_sizes_match_the_tolerance_reason():
    # |y| = |ln x| and sigma |q| = |ln x - mu| at the normal results.
    path = Path(__file__).resolve().parent.parent / "data" / "lognorm_ppf.jsonl"
    rows = [json.loads(line) for line in path.read_text().splitlines()[1:]]
    sizes = [
        (abs(math.log(y)), abs(math.log(y) - r["in"]["mu"][0]), r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < math.inf
    ]
    y_max, q_max, p = max(sizes)
    assert p == 5e-324 and 151 < y_max < 152 and 153 < q_max < 154
    assert max(q for _, q, _ in sizes) == q_max
    assert (152 + 154 * 2.4) * 2.0**-53 < 6e-14 < functions.LOGNORM_PPF.tolerance


@pytest.mark.parametrize("alpha", [2.0**-5, 0.5, 1.0, 3.5, 100.0])
@pytest.mark.parametrize("u", [1.0, 1 + 2.0**-52, 1 + 1e-10, 1.5, 1e5, 1e300])
def test_pareto_log_is_the_exponential(alpha, u):
    # log(X / x_m) is exponential with rate alpha: F(x) = expon_cdf(alpha log(x / x_m)).
    # The log is taken at 1200 bits here, not through _mp_pareto_t. The
    # exponential uses the same expm1 / exp, so this checks the log only; the
    # series and quadrature tests below avoid both.
    with mpmath.workdps(50):
        alpha, xm, u = mp(alpha, 2.0**-10, u)
        x = u * xm
        with mpmath.workprec(1200):
            t = alpha * mpmath.log(u)
        assert close(functions._mp_pareto_cdf(alpha, xm, x), functions._mp_expon_cdf(t))
        assert close(functions._mp_pareto_sf(alpha, xm, x), functions._mp_expon_sf(t))


_PARETO_GRID = set(functions.PARETO_CDF.grid())


@pytest.mark.parametrize("alpha", [2.0**-5, 0.1, 1.0, 3.5, 100.0])
@pytest.mark.parametrize("d", [2.0**-52, 1e-15, 1e-10, 1e-5])
def test_pareto_cdf_near_the_scale_matches_the_binomial_series(alpha, d):
    # x = x_m (1 + d): F = 1 - (1 + d)^-alpha = sum_{k>=1} (-1)^(k+1)
    # binom(alpha + k - 1, k) d^k, summed exactly term by term (no log or
    # expm1). Terms fall by a factor of about d (alpha + k) / k, so 40 terms
    # are far below 1e-40 relative for d <= 1e-5 and alpha <= 100.
    with mpmath.workdps(60):
        # The grid's u is the double 1 + d; use its exact distance from 1.
        alpha, d = mpmath.mpf(alpha), mpmath.mpf(1 + d) - 1
        xm = mpmath.mpf(2) ** -10
        x = xm * (1 + d)
        assert (alpha, float(xm), float(x)) in _PARETO_GRID
        series = mpmath.fsum(
            (-1) ** (k + 1) * mpmath.binomial(alpha + k - 1, k) * d**k for k in range(1, 40)
        )
    with mpmath.workdps(50):
        assert close(functions._mp_pareto_cdf(alpha, xm, x), series)


@pytest.mark.parametrize(
    ("alpha", "xm", "x"),
    [(2.0**-5, 2.0**-500, 2.0**-499), (0.1, 1.0, 1 + 1e-10), (0.5, 1024.0, 3000.0),
     (1.5, 2.0**500, 2.0**501), (3.5, 2.0**-10, 0.01), (10.0, 1.0, 1.2), (100.0, 1.0, 1.001)],
)  # fmt: skip
def test_pareto_cdf_and_sf_match_the_integral_of_the_density(alpha, xm, x):
    # F(x) = integral of f(s) = alpha x_m^alpha / s^(alpha + 1) from x_m to x,
    # by quadrature in s (no logarithm or power of the ratio involved).
    with mpmath.workdps(50):
        alpha, xm, x = mp(alpha, xm, x)
        integral = mpmath.quad(
            lambda s: alpha * xm**alpha / s ** (alpha + 1), [xm, (xm + x) / 2, x]
        )
        cdf = functions._mp_pareto_cdf(alpha, xm, x)
        assert close(cdf, integral, digits=35)
        assert close(cdf + functions._mp_pareto_sf(alpha, xm, x), 1)


def test_pareto_far_tail_below_the_smallest_double():
    # x/x_m = 2^1500: Q = 2^(-1500 alpha) exactly, e.g. 2^-46.875 for alpha = 2^-5.
    with mpmath.workdps(50):
        xm, x = mp(2.0**-500, 2.0**1000)
        for alpha in mp(2.0**-5, 0.1, 0.5):
            assert close(functions._mp_pareto_sf(alpha, xm, x), mpmath.mpf(2) ** (-1500 * alpha))


def test_pareto_cdf_and_sf_below_and_at_the_support_start():
    with mpmath.workdps(50):
        xm = mpmath.mpf(2)
        for alpha in mp(0.1, 2.0, 100.0):
            for x in mp(-1e300, 0.0, 1.0, 2 * (1 - 2.0**-53)):
                assert functions._mp_pareto_cdf(alpha, xm, x) == 0
                assert functions._mp_pareto_sf(alpha, xm, x) == 1
            assert functions._mp_pareto_cdf(alpha, xm, xm) == 0
            assert functions._mp_pareto_sf(alpha, xm, xm) == 1


def test_pareto_grid_has_exact_standardised_x():
    # Every x >= x_m is a normal double equal to u x_m with u from _PARETO_U,
    # so x / x_m is exact as a real number (the tolerance reasons rely on it).
    grid = functions.PARETO_CDF.grid()
    assert len(grid) == 1062
    us = {mpmath.ldexp(mantissa, e) for mantissa, e in functions._PARETO_U}
    for alpha, xm, x in grid:
        assert math.frexp(xm)[0] == 0.5  # a power of two
        if x >= xm:
            assert 2.0**-1022 <= x < math.inf
            assert mpmath.mpf(x) / mpmath.mpf(xm) in us
    # The far-tail points are present where x is finite.
    assert (2.0**-5, 2.0**-500, 2.0**1000) in grid
    assert (2.0**-5, 2.0**-10, math.ldexp(1.1, 1020)) in grid


@pytest.mark.parametrize("p", [5e-324, 1e-300, 1e-16, 0.25, 0.5, 0.75, 1 - 1e-10, 1 - 2.0**-53])
@pytest.mark.parametrize(("alpha", "xm"), [(2.0**-5, 2.0**-500), (1.5, 1.0), (100.0, 2.0**500)])
def test_pareto_ppf_inverts_the_cdf_and_matches_the_power(alpha, xm, p):
    # F(ppf(p)) = p (relative to min(p, 1 - p)), and ppf(p) = x_m (1 - p)^(-1/alpha)
    # with 1 - p exact. Both at 1200 bits: for p = 5e-324 the quantile is
    # x_m (1 + p / alpha), so x - x_m needs about 1100 bits to survive.
    with mpmath.workprec(1200):
        alpha, xm, p = mp(alpha, xm, p)
        x = functions._mp_pareto_ppf(alpha, xm, p)
        if p < 0.5:
            assert close(functions._mp_pareto_cdf(alpha, xm, x), p)
        else:
            assert close(functions._mp_pareto_sf(alpha, xm, x), 1 - p)
        route = xm * (1 - p) ** (-1 / alpha)
    with mpmath.workdps(50):
        assert close(functions._mp_pareto_ppf(alpha, xm, p), route)
        assert functions._mp_pareto_ppf(alpha, xm, mpmath.mpf(0)) == xm


def test_pareto_ppf_poles_are_tagged_by_rule():
    assert functions._pareto_ppf_tags(2.0, 1.0, 1.0) == [POLE]
    assert functions._pareto_ppf_tags(2.0, 1.0, 0.0) == []
    assert functions._pareto_ppf_tags(2.0, 1.0, 1 - 2.0**-53) == []


def test_pareto_condition_numbers_match_the_tolerance_reasons():
    # cdf: at most 1 in t; sf: t, below 708.4 at every normal result.
    with mpmath.workdps(30):
        grid = [(a, s, x) for a, s, x in functions.PARETO_CDF.grid() if x > s]
        assert max(functions.pareto_cdf_condition_in_t(*p) for p in grid) <= 1
        normal = [p for p in grid if functions._mp_pareto_sf(*mp(*p)) >= mpmath.mpf(2) ** -1022]
        worst = max(functions.pareto_sf_condition_in_t(*p) for p in normal)
        assert 690 < worst < 708.4
        assert 708.4 * 2.0**-53 < 7.9e-14 < functions.PARETO_SF.tolerance


def _one_over_is_exact(a):
    return Fraction(1) / Fraction(a) == Fraction(1 / a)


def test_pareto_ppf_log_size_matches_the_tolerance_reason():
    # Rounding 1/alpha costs |log(x/x_m)| 2^-53: at most 345.4 2^-53 at a
    # normal result where 1/alpha is not a double (shape 2^-5 has 1/alpha = 32).
    path = Path(__file__).resolve().parent.parent / "data" / "pareto_ppf.jsonl"
    rows = [json.loads(line) for line in path.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(y / r["in"]["xm"][0])), r["in"]["alpha"][0], r["in"]["p"][0])
        for r in rows
        if not r.get("tags") and not _one_over_is_exact(r["in"]["alpha"][0])
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < math.inf
    ]
    worst, alpha, p = max(logs)
    assert (alpha, p) == (0.1, 1 - 1e-15)
    assert 345.3 < worst < 345.5
    assert worst * 2.0**-53 < 3.9e-14 < functions.PARETO_PPF.tolerance
    assert {a for a in functions._PARETO_SHAPES if _one_over_is_exact(a)} == {
        2.0**-5,
        0.5,
        1.0,
        2.0,
    }


_GUMBEL_GRID = set(functions.GUMBEL_CDF.grid())
_BIG = 2.0**1023


@pytest.mark.parametrize(
    ("mu", "beta", "x"),
    [(0.0, 1.0, -6.5), (0.0, 1.0, -3.0), (0.0, 1.0, 0.0), (0.0, 1.0, 2.5), (0.0, 1.0, 36.75),
     (0.0, 2.0**-500, 2.0**-498), (-10.0, 0.25, -10.5), (100.0, 8.0, 140.0),
     (-_BIG, _BIG, 0.0), (-_BIG, _BIG, _BIG), (-_BIG, _BIG, 1.5 * _BIG)],
)  # fmt: skip
def test_gumbel_cdf_and_sf_match_the_integral_of_the_density(mu, beta, x):
    # F = integral of exp(-t - exp(-t)) dt from -inf to z = (x - mu) / beta, and
    # Q the same from z to inf, by quadrature in t (no closed form involved).
    # The integrand is below exp(-162000) for t < -12 and below exp(-150) times
    # its value at z beyond z + 150, far below 30 digits of F (at least
    # exp(-665) here) and Q.
    with mpmath.workdps(50):
        mu, beta, x = mp(mu, beta, x)
        assert (float(mu), float(beta), float(x)) in _GUMBEL_GRID
        z = (x - mu) / beta

        def density(t):
            return mpmath.exp(-t - mpmath.exp(-t))

        # The integrand is sharp next to z in the lower tail (it falls like
        # exp(-w e^v) at t = z - v, w = exp(-z)), so the breakpoints double
        # away from z on the scale 1 / (1 + w), and away from the peak at 0.
        scale = 1 / (1 + mpmath.exp(-z))
        lower = [z] + [z - 2**k * scale for k in range(80) if z - 2**k * scale > -12] + [-12]
        upper = sorted({z, z + 150} | {t for k in range(-5, 8) for t in (2**k, -(2**k)) if t > z})
        # mpmath.quad stops at an absolute error of about 10^-50, so the
        # integrand is scaled by an exact power of two near 1 / density(z).
        c = mpmath.ldexp(1, -mpmath.mag(density(z)))
        lower = mpmath.quad(lambda t: c * density(t), sorted(lower)) / c
        upper = mpmath.quad(lambda t: c * density(t), upper) / c
        assert close(functions._mp_gumbel_cdf(mu, beta, x), lower, digits=30)
        assert close(functions._mp_gumbel_sf(mu, beta, x), upper, digits=30)


@pytest.mark.parametrize("z", [5.0, 36.75, 700.0, 745.0, 1e5])
def test_gumbel_sf_upper_tail_matches_the_series(z):
    # Q = 1 - exp(-w) = sum_{k>=1} (-1)^(k+1) w^k / k! with w = exp(-z) <= 0.0068,
    # summed term by term (no expm1); 40 terms are far below 1e-40 relative.
    with mpmath.workdps(60):
        w = mpmath.exp(-mpmath.mpf(z))
        series = mpmath.fsum((-1) ** (k + 1) * w**k / mpmath.factorial(k) for k in range(1, 40))
    with mpmath.workdps(50):
        assert (0.0, 1.0, z) in _GUMBEL_GRID
        assert close(functions._mp_gumbel_sf(*mp(0.0, 1.0, z)), series)


def test_gumbel_is_the_exponential_of_exp_minus_z():
    # exp(-Z) is exponential with rate 1, so F(x) = expon_sf(exp(-z)) and
    # Q(x) = expon_cdf(exp(-z)). The exponential uses the same exp / expm1, so
    # this checks the standardisation only.
    with mpmath.workdps(50):
        for mu, beta, x in [(0.0, 1.0, -2.0), (-10.0, 0.25, -9.0), (-_BIG, _BIG, _BIG)]:
            mu, beta, x = mp(mu, beta, x)
            with mpmath.workprec(1200):
                w = mpmath.exp(-(x - mu) / beta)
            assert close(functions._mp_gumbel_cdf(mu, beta, x), functions._mp_expon_sf(w))
            assert close(functions._mp_gumbel_sf(mu, beta, x), functions._mp_expon_cdf(w))


def test_gumbel_grid_has_exact_standardised_x():
    # Every x is mu + beta z with beta a power of two and z from _GUMBEL_Z, so
    # z = (x - mu) / beta is exact (the tolerance reasons rely on it).
    grid = functions.GUMBEL_CDF.grid()
    assert len(grid) == 1092
    zs = {mpmath.mpf(z) for z in functions._GUMBEL_Z}
    with mpmath.workprec(2200):
        for mu, beta, x in grid:
            assert math.frexp(beta)[0] == 0.5
            assert x == 0 or 2.0**-1022 <= abs(x) < math.inf
            assert (mpmath.mpf(x) - mu) / beta in zs
    # The points where x - mu exceeds the largest double although z is 2 to 2.75.
    big = [x for mu, _, x in grid if mu == -_BIG and x - _BIG / 2 >= _BIG / 2]
    assert big == [_BIG, 1.25 * _BIG, 1.5 * _BIG, 1.75 * _BIG]


def test_gumbel_ppf_matches_the_root_of_the_cdf():
    # The quantile solves F(x) = p: found here by the secant method at 1200 bits
    # from the cdf (exp only, no logarithm), starting next to the route's value.
    for mu, beta in [(0.0, 1.0), (-10.0, 0.25), (-_BIG, _BIG)]:
        for p in (5e-324, 1e-300, 0.25, 0.9, 0.95, 1 - 1e-15, *functions._GUMBEL_NEAR_INV_E):
            with mpmath.workdps(50):
                route = functions._mp_gumbel_ppf(*mp(mu, beta, p))
            with mpmath.workprec(1200):
                m, b, q = mp(mu, beta, p)
                start = route * (1 + mpmath.mpf(10) ** -30) + b * mpmath.mpf(10) ** -30
                root = mpmath.findroot(
                    lambda x, m=m, b=b, q=q: functions._mp_gumbel_cdf(m, b, x) - q, (route, start)
                )
            with mpmath.workdps(50):
                assert close(route, root)


def test_gumbel_ppf_poles_are_tagged_by_rule():
    assert functions._gumbel_ppf_tags(0.0, 1.0, 0.0) == [POLE]
    assert functions._gumbel_ppf_tags(0.0, 1.0, 1.0) == [POLE]
    assert functions._gumbel_ppf_tags(0.0, 1.0, 5e-324) == []
    assert functions._gumbel_ppf_tags(0.0, 1.0, 1 - 2.0**-53) == []


def test_gumbel_condition_numbers_match_the_tolerance_reasons():
    # cdf: w = exp(-z) in w, below 708.4 at any normal result (665.1 at z = -6.5
    # on this grid); sf: at most 1.
    with mpmath.workdps(30):
        grid = functions.GUMBEL_CDF.grid()
        normal = [p for p in grid if functions._mp_gumbel_cdf(*mp(*p)) >= mpmath.mpf(2) ** -1022]
        worst = max(functions.gumbel_cdf_condition_in_w(*p) for p in normal)
        assert 665 < worst < 665.2
        assert 708.4 * 2.0**-53 < 7.9e-14 < functions.GUMBEL_CDF.tolerance
        assert max(functions.gumbel_sf_condition_in_w(*p) for p in grid) <= 1


def test_gumbel_ppf_cancellation_matches_the_tolerance_reason():
    # mu - beta L costs (|mu| + |beta L|) / |mu - beta L| ulps: at most about 14
    # at a finite, untagged quantile on this grid.
    with mpmath.workdps(30):
        ratios = []
        for mu, beta, p in functions.GUMBEL_PPF.grid():
            if functions._gumbel_ppf_tags(mu, beta, p):
                continue
            m, b, q = mp(mu, beta, p)
            beta_l = b * mpmath.log(-mpmath.log(q))
            if abs(m - beta_l) < mpmath.mpf(2) ** 1024:
                ratios.append(((abs(m) + abs(beta_l)) / abs(m - beta_l), mu, beta, p))
        worst, mu, beta, p = max(ratios)
        assert (mu, beta, p) == (-10.0, 0.25, 1 - 1e-15)
        assert 13 < worst < 14
        assert 14 * 2.0**-53 < 1.6e-15 < functions.GUMBEL_PPF.tolerance


def test_gumbel_ppf_near_inverse_e_cancels_within_the_extra_precision():
    # log(-log p) loses the leading bits of 1 + log p near p = 1/e: |1 + log p|
    # is at least 1e-17 on this grid, so about 57 of the 60 extra bits.
    with mpmath.workprec(300):
        worst = min(abs(1 + mpmath.log(mpmath.mpf(p))) for p in functions._GUMBEL_NEAR_INV_E)
    assert 2.0**-60 < 1e-17 < worst


_LAPLACE_GRID = set(functions.LAPLACE_CDF.grid())


@pytest.mark.parametrize(
    ("mu", "b", "x"),
    [(0.0, 1.0, -740.0), (0.0, 1.0, -3.0), (0.0, 1.0, -(2.0**-60)), (0.0, 1.0, 0.0),
     (0.0, 1.0, 2.0**-30), (0.0, 1.0, 2.5), (0.0, 1.0, 36.75), (0.0, 1.0, 700.0),
     (0.0, 2.0**-500, 2.0**-498), (-10.0, 0.25, -10.5), (100.0, 8.0, 140.0),
     (-_BIG, _BIG, -0.75 * _BIG), (-_BIG, _BIG, _BIG), (-_BIG, _BIG, 1.75 * _BIG)],
)  # fmt: skip
def test_laplace_cdf_and_sf_match_the_integral_of_the_density(mu, b, x):
    # F = integral of e^-|t| / 2 dt from -inf to z = (x - mu) / b and Q the
    # same from z to inf, by quadrature in t (no closed form involved), split
    # at 0, where the density has a kink. Below z - 200 (or above z + 200) the
    # integrand is below e^-200 times its value at z.
    with mpmath.workdps(50):
        mu, b, x = mp(mu, b, x)
        assert (float(mu), float(b), float(x)) in _LAPLACE_GRID
        z = (x - mu) / b

        def density(t):
            return mpmath.exp(-abs(t)) / 2

        # mpmath.quad stops at an absolute error of about 10^-50, so the
        # integrand is scaled by an exact power of two near 1 / density(z).
        c = mpmath.ldexp(1, -mpmath.mag(density(z)))

        def integral(lo, hi):
            points = sorted({lo, hi} | ({mpmath.mpf(0)} if lo < 0 < hi else set()))
            return mpmath.quad(lambda t: c * density(t), points) / c

        lower = integral(min(z, 0) - 200, z) if z <= 0 else 1 - integral(z, max(z, 0) + 200)
        upper = integral(z, max(z, 0) + 200) if z >= 0 else 1 - integral(min(z, 0) - 200, z)
        assert close(functions._mp_laplace_cdf(mu, b, x), lower, digits=30)
        assert close(functions._mp_laplace_sf(mu, b, x), upper, digits=30)


def test_laplace_cdf_tail_is_half_the_exponential_sf():
    # For z >= 0, Q = expon_sf(z) / 2 and F(-z) = Q(z) (symmetry); checks the
    # branches and the mirror in _mp_laplace_sf, not exp itself.
    with mpmath.workdps(50):
        for z in (0.0, 2.0**-60, 3.0, 700.0, 1e5):
            q = functions._mp_expon_sf(mpmath.mpf(z)) / 2
            assert close(functions._mp_laplace_sf(*mp(0.0, 1.0, z)), q)
            assert close(functions._mp_laplace_cdf(*mp(0.0, 1.0, -z)), q)
            assert close(functions._mp_laplace_cdf(*mp(0.0, 1.0, z)), 1 - q)


def test_laplace_grid_has_exact_standardised_x():
    # Every x is mu + b z with b a power of two and z from _LAPLACE_Z, so
    # z = (x - mu) / b is exact (the tolerance reasons rely on it).
    grid = functions.LAPLACE_CDF.grid()
    assert len(grid) == 1828
    zs = {mpmath.mpf(z) for z in functions._LAPLACE_Z}
    with mpmath.workprec(2200):
        for mu, b, x in grid:
            assert math.frexp(b)[0] == 0.5
            assert x == 0 or 2.0**-1022 <= abs(x) < math.inf
            assert (mpmath.mpf(x) - mu) / b in zs
    # The points where x - mu exceeds the largest double although z is 2 to 2.75.
    big = [x for mu, _, x in grid if mu == -_BIG and x - _BIG / 2 >= _BIG / 2]
    assert big == [_BIG, 1.25 * _BIG, 1.5 * _BIG, 1.75 * _BIG]


def test_laplace_ppf_matches_the_root_of_the_cdf():
    # The quantile solves F(x) = p: found here by the secant method at 1200 bits
    # from the cdf (exp only, no logarithm), starting next to the route's value.
    for mu, b in [(0.0, 1.0), (100.0, 8.0), (-_BIG, _BIG)]:
        for p in (5e-324, 1e-300, 1e-5, 0.25, 0.5 - 2.0**-54, 0.5, 0.5 + 2.0**-53, 0.95, 1 - 1e-15):
            with mpmath.workdps(50):
                route = functions._mp_laplace_ppf(*mp(mu, b, p))
            with mpmath.workprec(1200):
                m, bb, q = mp(mu, b, p)
                start = route * (1 + mpmath.mpf(10) ** -30) + bb * mpmath.mpf(10) ** -30
                root = mpmath.findroot(
                    lambda x, m=m, bb=bb, q=q: functions._mp_laplace_cdf(m, bb, x) - q,
                    (route, start),
                )
            with mpmath.workdps(50):
                assert close(route, root)


def test_laplace_ppf_poles_are_tagged_by_rule():
    assert functions._laplace_ppf_tags(0.0, 1.0, 0.0) == [POLE]
    assert functions._laplace_ppf_tags(0.0, 1.0, 1.0) == [POLE]
    assert functions._laplace_ppf_tags(0.0, 1.0, 5e-324) == []
    assert functions._laplace_ppf_tags(0.0, 1.0, 1 - 2.0**-53) == []


def test_laplace_ppf_cancellation_matches_the_tolerance_reason():
    # mu + b L costs (|mu| + |b L|) / |mu + b L| ulps: at most about 14 at a
    # finite, nonzero, untagged quantile on this grid.
    with mpmath.workdps(30):
        ratios = []
        for mu, b, p in functions.LAPLACE_PPF.grid():
            if functions._laplace_ppf_tags(mu, b, p):
                continue
            x = functions._mp_laplace_ppf(*mp(mu, b, p))
            if x != 0 and abs(x) < mpmath.mpf(2) ** 1024:
                ratios.append((functions.laplace_ppf_cancellation(mu, b, p), mu, b, p))
        worst, mu, b, p = max(ratios)
        assert (mu, b, p) == (100.0, 8.0, 1e-5)
        assert 13 < worst < 14
        assert 14 * 2.0**-53 < 1.6e-15 < functions.LAPLACE_PPF.tolerance


_CAUCHY_GRID = set(functions.CAUCHY_CDF.grid())


@pytest.mark.parametrize(
    ("mu", "b", "x"),
    [(0.0, 1.0, -1e308), (0.0, 1.0, -1e16), (0.0, 1.0, -40.0), (0.0, 1.0, -3.0),
     (0.0, 1.0, -(2.0**-60)), (0.0, 1.0, 0.0), (0.0, 1.0, 2.0**-30), (0.0, 1.0, 2.5),
     (0.0, 1.0, 1e5), (0.0, 2.0**-500, -(2.0**-500) * 1e305), (-10.0, 0.25, -10.5),
     (100.0, 8.0, 140.0), (-_BIG, _BIG, -0.75 * _BIG), (-_BIG, _BIG, _BIG),
     (-_BIG, _BIG, 1.75 * _BIG)],
)  # fmt: skip
def test_cauchy_cdf_and_sf_match_the_integral_of_the_density(mu, b, x):
    # F = integral of 1 / (pi (1 + t^2)) dt from -inf to z = (x - mu) / b and Q
    # the same from z to inf, by quadrature (no arctangent involved). The
    # substitution t = 1 / u maps the tail beyond |z| >= 1 to (0, 1 / |z|], where
    # the integrand 1 / (pi (1 + u^2)) is smooth; the rest is integrated in t.
    with mpmath.workdps(50):
        mu, b, x = mp(mu, b, x)
        assert (float(mu), float(b), float(x)) in _CAUCHY_GRID
        z = (x - mu) / b

        def density(t):
            return 1 / (mpmath.pi * (1 + t**2))

        def tail(a):
            # integral from a >= 0 to inf.
            if a >= 1:
                # u = s / a, so the integral over s in [0, 1] is near 1 / pi
                # (quad stops at an absolute error of about 10^-50).
                return mpmath.quad(lambda s: density(s / a), [0, 1]) / a
            return mpmath.quad(density, [a, 1]) + mpmath.quad(density, [0, 1])

        lower = tail(-z) if z <= 0 else 1 - tail(z)
        upper = tail(z) if z >= 0 else 1 - tail(-z)
        assert close(functions._mp_cauchy_cdf(mu, b, x), lower, digits=30)
        assert close(functions._mp_cauchy_sf(mu, b, x), upper, digits=30)


def test_cauchy_cdf_tail_matches_its_series():
    # For z > 1, Q(z) = F(-z) = (1 / pi) (1/z - 1/(3 z^3) + 1/(5 z^5) - ...),
    # the series of acot; checks the branches and the mirror, not acot itself.
    with mpmath.workdps(50):
        for z in (1e3, 1e16, 1e100, 1e308):
            zz = mpmath.mpf(z)
            q = sum((-1) ** k / ((2 * k + 1) * zz ** (2 * k + 1)) for k in range(40))
            q /= mpmath.pi
            assert close(functions._mp_cauchy_sf(*mp(0.0, 1.0, z)), q)
            assert close(functions._mp_cauchy_cdf(*mp(0.0, 1.0, -z)), q)
            assert close(functions._mp_cauchy_cdf(*mp(0.0, 1.0, z)), 1 - q)


def test_cauchy_grid_has_exact_standardised_x():
    # Every x is mu + b z with b a power of two and z from _CAUCHY_Z, so
    # z = (x - mu) / b is exact (the tolerance reasons rely on it).
    grid = functions.CAUCHY_CDF.grid()
    assert len(grid) == 1762
    zs = {mpmath.mpf(z) for z in functions._CAUCHY_Z}
    with mpmath.workprec(2200):
        for mu, b, x in grid:
            assert math.frexp(b)[0] == 0.5
            assert x == 0 or 2.0**-1022 <= abs(x) < math.inf
            assert (mpmath.mpf(x) - mu) / b in zs
    # The points where x - mu exceeds the largest double although z is 2 to 2.75.
    big = [x for mu, _, x in grid if mu == -_BIG and x - _BIG / 2 >= _BIG / 2]
    assert big == [_BIG, 1.25 * _BIG, 1.5 * _BIG, 1.75 * _BIG]


def test_cauchy_ppf_matches_the_root_of_the_cdf():
    # The quantile solves F(x) = p: found here by the secant method at 1200 bits
    # from the cdf (acot, no tangent), starting next to the route's value.
    for mu, b in [(0.0, 1.0), (100.0, 8.0), (-_BIG, _BIG)]:
        for p in (5e-324, 1e-300, 1e-5, 0.125, 0.5 - 2.0**-54, 0.5 + 2.0**-53, 0.875, 1 - 1e-15):
            with mpmath.workdps(50):
                route = functions._mp_cauchy_ppf(*mp(mu, b, p))
            with mpmath.workprec(1200):
                m, bb, q = mp(mu, b, p)
                start = route * (1 + mpmath.mpf(10) ** -30) + bb * mpmath.mpf(10) ** -30
                root = mpmath.findroot(
                    lambda x, m=m, bb=bb, q=q: functions._mp_cauchy_cdf(m, bb, x) - q,
                    (route, start),
                )
            with mpmath.workdps(50):
                assert close(route, root)
    # Exactly the location at p = 1/2.
    assert functions._mp_cauchy_ppf(*mp(100.0, 8.0, 0.5)) == 100


def test_cauchy_ppf_poles_are_tagged_by_rule():
    assert functions._cauchy_ppf_tags(0.0, 1.0, 0.0) == [POLE]
    assert functions._cauchy_ppf_tags(0.0, 1.0, 1.0) == [POLE]
    assert functions._cauchy_ppf_tags(0.0, 1.0, 5e-324) == []
    assert functions._cauchy_ppf_tags(0.0, 1.0, 1 - 2.0**-53) == []


def test_cauchy_ppf_cancellation_matches_the_tolerance_reason():
    # mu + b T costs (|mu| + |b T|) / |mu + b T| ulps: at most about 8.8 at a
    # finite, nonzero, untagged quantile on this grid. The quantile is 0 only
    # where mu = 0, p = 1/2 (T = 0) and mu = -b, p = 3/4 (T = 1).
    with mpmath.workdps(30):
        ratios, zeros = [], []
        for mu, b, p in functions.CAUCHY_PPF.grid():
            if functions._cauchy_ppf_tags(mu, b, p):
                continue
            x = functions._mp_cauchy_ppf(*mp(mu, b, p))
            if x == 0:
                zeros.append((mu, b, p))
            elif abs(x) < mpmath.mpf(2) ** 1024:
                ratios.append((functions.cauchy_ppf_cancellation(mu, b, p), mu, b, p))
        assert sorted(zeros) == [
            (-_BIG, _BIG, 0.75), (0.0, 2.0**-500, 0.5), (0.0, 1.0, 0.5), (0.0, 2.0**500, 0.5)
        ]  # fmt: skip
        worst, mu, b, p = max(ratios)
        assert (mu, b, p) == (-10.0, 0.25, 0.99)
        assert 8.7 < worst < 8.8
        assert 8.8 * 2.0**-53 < 1e-15 < functions.CAUCHY_PPF.tolerance


_LEVY_GRID = set(functions.LEVY_CDF.grid())


@pytest.mark.parametrize(
    ("mu", "c", "x"),
    [(0.0, 1.0, 46 / 65536), (0.0, 1.0, 5 / 4096), (0.0, 1.0, 0.25), (0.0, 1.0, 1.0),
     (0.0, 1.0, 40.0), (0.0, 1.0, 1e10), (0.0, 1.0, 1e308), (0.0, 2.0**-500, 2.0**1023),
     (0.0, 2.0**500, 2.0**500 / 64), (-10.0, 0.25, -9.5), (100.0, 8.0, 140.0),
     (100.0, 8.0, 100 + 8 * 56 / 65536), (-_BIG, _BIG, -_BIG + _BIG / 1024),
     (-_BIG, _BIG, _BIG / 4), (-_BIG, _BIG, _BIG), (-_BIG, _BIG, 1.75 * _BIG)],
)  # fmt: skip
def test_levy_cdf_and_sf_match_the_integral_of_the_density(mu, c, x):
    # The density in t = (x - mu) / c is (2 pi)^-1/2 t^-3/2 e^(-1 / (2 tau)) at tau.
    # Substituting tau = t / r^2 turns Q = integral from t to inf into
    # 2 (2 pi t)^-1/2 times the integral of e^(-r^2 / (2 t)) over r in [0, 1], and F =
    # integral from 0 to t into the same over r in [1, inf); with r = 1 + v the latter
    # is e^(-1 / (2 t)) times the integral of e^(-(2 v + v^2) / (2 t)) over v >= 0, so
    # the tiny lower tail keeps its relative precision. No error function involved.
    with mpmath.workdps(50):
        mu, c, x = mp(mu, c, x)
        assert (float(mu), float(c), float(x)) in _LEVY_GRID
        t = (x - mu) / c
        k = 2 / mpmath.sqrt(2 * mpmath.pi * t)
        w = min(t, 1)  # the width of the peaks of both integrands
        upper = k * mpmath.quad(lambda r: mpmath.exp(-(r**2) / (2 * t)), [0, w / 2, 1])
        if t >= 1:
            # F >= erfc(1 / sqrt 2) = 0.317, so 1 - Q does not cancel (and the v
            # integrand would spread out to v of about sqrt(t)).
            lower = 1 - upper
        else:
            v_integral = mpmath.quad(
                lambda v: mpmath.exp(-(2 * v + v**2) / (2 * t)), [0, w, 1, mpmath.inf]
            )
            lower = k * mpmath.exp(-1 / (2 * t)) * v_integral
        assert close(functions._mp_levy_cdf(mu, c, x), lower, digits=30)
        assert close(functions._mp_levy_sf(mu, c, x), upper, digits=30)


def test_levy_cdf_and_sf_outside_the_support():
    # F = 0 and Q = 1 for x <= mu: grid points with t = -1, -2^-30 and 0.
    for mu, c, x in [
        (0.0, 1.0, -1.0),
        (0.0, 1.0, -(2.0**-30)),
        (0.0, 1.0, 0.0),
        (100.0, 8.0, 100.0),
    ]:
        assert (mu, c, x) in _LEVY_GRID
        assert functions._mp_levy_cdf(*mp(mu, c, x)) == 0
        assert functions._mp_levy_sf(*mp(mu, c, x)) == 1


def test_levy_sf_upper_tail_matches_its_series():
    # For large t, Q = erf(s) with s = (2 t)^-1/2 small: Q = (2 / sqrt(pi)) sum
    # (-1)^k s^(2k+1) / (k! (2k+1)); checks the far tail where c / (2 (x - mu)) is
    # subnormal (3 2^550, 3 2^570) or below every double, and F = 1 - Q there.
    with mpmath.workdps(50):
        for mu, c, x in [
            (0.0, 1.0, 1e308),
            (0.0, 2.0**-500, 3 * 2.0**550),
            (0.0, 2.0**-500, 3 * 2.0**570),
            (0.0, 2.0**-500, 2.0**700),
            (0.0, 2.0**-500, 2.0**1023),
        ]:
            assert (mu, c, x) in _LEVY_GRID
            s = 1 / mpmath.sqrt(2 * (mpmath.mpf(x) - mu) / c)
            q = sum(
                (-1) ** k * s ** (2 * k + 1) / (mpmath.factorial(k) * (2 * k + 1))
                for k in range(30)
            )
            q *= 2 / mpmath.sqrt(mpmath.pi)
            assert close(functions._mp_levy_sf(*mp(mu, c, x)), q)
            assert close(functions._mp_levy_cdf(*mp(mu, c, x)), 1 - q)


def test_levy_grid_has_exact_standardised_x():
    # Every x is mu + c t with c a power of two and t from _LEVY_T, so
    # t = (x - mu) / c is exact (the tolerance reasons rely on it).
    grid = functions.LEVY_CDF.grid()
    assert len(grid) == 1776
    ts = set(functions._LEVY_T)
    with mpmath.workprec(2200):
        for mu, c, x in grid:
            assert math.frexp(c)[0] == 0.5
            assert x == 0 or 2.0**-1022 <= abs(x) < math.inf
            assert (mpmath.mpf(x) - mu) / c in ts
    # The points where x - mu exceeds the largest double although t is 2 to 2.75.
    big = [x for mu, _, x in grid if mu == -_BIG and x >= _BIG]
    assert big == [_BIG, 1.25 * _BIG, 1.5 * _BIG, 1.75 * _BIG]
    # The scale 2^-500 reaches t = 3 2^1030 to 2^1523, where c / (2 (x - mu)) is below
    # the smallest normal double (and from 2^1100 below every double).
    far = [x for mu, c, x in grid if c == 2.0**-500 and x >= 2.0**530]
    assert far == [3 * 2.0**530, 3 * 2.0**550, 3 * 2.0**570] + [
        2.0**k for k in (600, 700, 1000, 1023)
    ]


def test_levy_cdf_condition_matches_the_tolerance_reason():
    # The largest condition number in u at a normal F below 1 is about 698 (as the
    # tolerance reason says), and Q's is at most 1/2.
    with mpmath.workdps(30):
        conds = []
        for mu, c, x in functions.LEVY_CDF.grid():
            if x <= mu:
                continue
            f = functions._mp_levy_cdf(*mp(mu, c, x))
            if mpmath.mpf(2) ** -1022 <= f < 1 - mpmath.mpf(2) ** -53:
                conds.append((functions.levy_cdf_condition_in_u(mu, c, x), mu, c, x))
            # At most 1/2 (its limit for tiny u), up to the rounding of this sum.
            assert functions.levy_sf_condition_in_u(mu, c, x) <= 0.5 + mpmath.mpf(10) ** -25
        worst, mu, c, x = max(conds)
        assert (mu, c, x) == (100.0, 8.0, 100 + 8 * 47 / 65536)
        assert 697 < worst < 698
        assert 698 * 2.0**-53 < 7.8e-14 < functions.LEVY_CDF.tolerance


def test_levy_ppf_matches_the_root_of_the_cdf():
    # The quantile solves F(x) = p: found here by the secant method at 1200 bits
    # from the cdf (erfc, no inverse), starting next to the route's value.
    for mu, c in [(0.0, 1.0), (100.0, 8.0), (-_BIG, _BIG)]:
        for p in (5e-324, 1e-300, 1e-5, 0.25, 0.5 - 2.0**-54, 0.5 + 2.0**-53, 0.9, 1 - 2.0**-53):
            with mpmath.workdps(50):
                route = functions._mp_levy_ppf(*mp(mu, c, p))
            with mpmath.workprec(1200):
                m, cc, q = mp(mu, c, p)
                start = route * (1 + mpmath.mpf(10) ** -30) + cc * mpmath.mpf(10) ** -30
                root = mpmath.findroot(
                    lambda x, m=m, cc=cc, q=q: functions._mp_levy_cdf(m, cc, x) - q,
                    (route, start),
                )
            with mpmath.workdps(50):
                assert close(route, root)
    # Exactly the location at p = 0.
    assert functions._mp_levy_ppf(*mp(100.0, 8.0, 0.0)) == 100


def test_levy_ppf_poles_are_tagged_by_rule():
    assert functions._levy_ppf_tags(0.0, 1.0, 1.0) == [POLE]
    assert functions._levy_ppf_tags(0.0, 1.0, 0.0) == []
    assert functions._levy_ppf_tags(0.0, 1.0, 5e-324) == []
    assert functions._levy_ppf_tags(0.0, 1.0, 1 - 2.0**-53) == []


def test_levy_ppf_cancellation_matches_the_tolerance_reason():
    # mu + c / z^2 costs (|mu| + |c / z^2|) / |mu + c / z^2| ulps: at most about 7.2 at
    # a finite, nonzero, untagged quantile on this grid. It is 0 only at p = 0 with
    # mu = 0.
    with mpmath.workdps(30):
        ratios, zeros = [], []
        for mu, c, p in functions.LEVY_PPF.grid():
            if functions._levy_ppf_tags(mu, c, p):
                continue
            x = functions._mp_levy_ppf(*mp(mu, c, p))
            if x == 0:
                zeros.append((mu, c, p))
            elif abs(x) < mpmath.mpf(2) ** 1024:
                ratios.append((functions.levy_ppf_cancellation(mu, c, p), mu, c, p))
        assert sorted(zeros) == [(0.0, 2.0**-500, 0.0), (0.0, 1.0, 0.0), (0.0, 2.0**500, 0.0)]
        worst, mu, c, p = max(ratios)
        assert (mu, c, p) == (-_BIG, _BIG, 0.25)
        assert 7.1 < worst < 7.2
        assert 7.2 * 2.0**-53 < 8e-16 < functions.LEVY_PPF.tolerance


@pytest.mark.parametrize(
    ("a", "b", "p"),
    [
        (2.0, 3.0, 0.25),
        (0.1, 0.1, 1e-20),
        (0.5, 10.0, 0.999),
        (2.0, 10.0, 1e-300),  # SciPy returns NaN
        (1000.0, 0.5, 5e-324),  # SciPy returns 0.375
        (100.0, 10.0, 1e-300),  # SciPy is off by 1.6e-10
        (1000.0, 10000.0, 0.999),  # SciPy is off by 2.8e-13
        (10000.0, 10000.0, 0.25),
        (10000.0, 0.1, 1 - 1e-15),
        (0.1, 1000.0, 1 - 1e-10),
    ],
)
def test_betaincinv_inverts_the_series(a, b, p):
    # I_x(a, b) = p at the quantile, with I from the positive-term series
    # (_mp_betainc), not the continued fraction the quantile search uses; in
    # the upper half 1 - I = 1 - p, with 1 - I from the mirrored series so
    # that it keeps its relative precision. 250 digits so that 1 - x is
    # accurate even where it is about 1e-150 (b = 0.1 in the upper tail).
    with mpmath.workdps(250):
        a, b, p = mp(a, b, p)
        x = functions._mp_betaincinv(a, b, p)
        assert 0 < x < 1
        if p <= 0.5:
            assert close(functions._mp_betainc(a, b, x), p, digits=35)
        else:
            assert close(functions._mp_betainc(b, a, 1 - x), 1 - p, digits=35)


@pytest.mark.parametrize("p", [1e-300, 1e-10, 0.25, 0.5, 0.75, 1 - 1e-15])
def test_betaincinv_matches_closed_forms(p):
    # b = 1: I = x^a, x = p^(1/a); a = 1: I = 1 - (1 - x)^b, x = 1 - (1 - p)^(1/b);
    # a = b = 1/2: I = (2/pi) asin(sqrt x), x = sin(pi p / 2)^2.
    with mpmath.workdps(60):
        (p,) = mp(p)
        three, half = mpmath.mpf(3), mpmath.mpf(1) / 2
        inv = functions._mp_betaincinv
        assert close(inv(three, mpmath.mpf(1), p), p ** (1 / three), digits=50)
        assert close(inv(mpmath.mpf(1), three, p), -mpmath.expm1(mpmath.log1p(-p) / 3), digits=50)
        assert close(inv(half, half, p), mpmath.sin(mpmath.pi * p / 2) ** 2, digits=50)


def test_betaincinv_ends_of_the_support_are_not_poles():
    # p = 0 and p = 1 give the ends of the support, 0 and 1: finite, so untagged.
    assert functions._mp_betaincinv(mpmath.mpf(2), mpmath.mpf(3), mpmath.mpf(0)) == 0
    assert functions._mp_betaincinv(mpmath.mpf(2), mpmath.mpf(3), mpmath.mpf(1)) == 1
    assert functions.BETAINCINV.input_tags(2.0, 3.0, 0.0) == []
    assert functions.BETAINCINV.input_tags(2.0, 3.0, 1.0) == []


def test_betaincinv_log_magnitude_matches_the_tolerance_reason():
    # The largest |log x| at a nonzero, normal quantile below 1 in the committed
    # data (a = 1, b = 1e4, p = 1e-300, x = 1e-304), against the 2 |L| 2^-53 bound.
    data = Path(__file__).resolve().parent.parent / "data" / "betaincinv.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    logs = [
        (abs(math.log(y)), r["in"]["a"][0], r["in"]["b"][0], r["in"]["p"][0])
        for r in rows
        if not r.get("tags")
        for y in [float(r["mpmath"]["y"][0])]
        if 2.0**-1022 <= y < 1
    ]
    worst, a, b, p = max(logs)
    assert (a, b, p) == (1.0, 1e4, 1e-300)
    assert 699.9 < worst < 700.0
    assert functions.BETAINCINV.tolerance >= 2 * worst * 2.0**-53


# --- beta_cdf, beta_sf ---


@pytest.mark.parametrize(
    ("a", "b", "x"),
    [(0.5, 2.0, 1e-5), (2.0, 5.0, 0.3), (5.0, 2.0, 0.95), (10.0, 100.0, 0.2), (0.1, 0.5, 0.999)],
)
def test_beta_cdf_and_sf_match_mpmath_betainc(a, b, x):
    # Both sides of the switch point against mpmath's hypergeometric
    # evaluation, which converges quickly for these moderate parameters.
    with mpmath.workdps(50):
        a, b, x = mp(a, b, x)
        assert close(functions._mp_beta_cdf(a, b, x), mpmath.betainc(a, b, 0, x, regularized=True))
        assert close(functions._mp_beta_sf(a, b, x), mpmath.betainc(a, b, x, 1, regularized=True))


@pytest.mark.parametrize(
    ("a", "b", "x"),
    [
        (1e4, 1e4, 0.46464554479100484),
        (1e4, 0.1, 0.9998951379361433),
        (0.1, 1e4, 0.00010486206385669913),
        (1e3, 1e4, 0.06350021450445349),
        (100.0, 0.1, 1 - 1e-15),
        (10.0, 1e4, 1e-20),
    ],
)
def test_beta_cdf_and_sf_match_the_series_in_both_tails(a, b, x):
    # The positive-term series DLMF 8.17.8 (_mp_betainc) on the smaller tail,
    # at the points where statrs fails worst: I directly, 1 - I as the
    # mirrored series I_(1-x)(b, a), so neither forms 1 minus a number near 1.
    with mpmath.workdps(50):
        a, b, x = mp(a, b, x)
        y = mpmath.fsub(1, x, exact=True)
        assert close(functions._mp_beta_cdf(a, b, x), functions._mp_betainc(a, b, x))
        assert close(functions._mp_beta_sf(a, b, x), functions._mp_betainc(b, a, y))


@pytest.mark.parametrize("x", [1e-300, 1e-20, 1e-5, 0.3, 0.5, 0.9, 1 - 1e-10, 1 - 1e-15])
def test_beta_cdf_and_sf_match_closed_forms(x):
    # a = b = 1/2: I = (2/pi) asin(sqrt x), 1 - I = (2/pi) asin(sqrt(1 - x))
    # (where SciPy is wrong: x = 1e-20 for sf, 1 - 1e-15 for cdf);
    # b = 1: I = x^a; a = 1: 1 - I = (1 - x)^b.
    with mpmath.workdps(60):
        (x,) = mp(x)
        y = mpmath.fsub(1, x, exact=True)
        half, three = mpmath.mpf(1) / 2, mpmath.mpf(3)
        one = mpmath.mpf(1)
        assert close(
            functions._mp_beta_cdf(half, half, x), 2 / mpmath.pi * mpmath.asin(mpmath.sqrt(x))
        )
        assert close(
            functions._mp_beta_sf(half, half, x), 2 / mpmath.pi * mpmath.asin(mpmath.sqrt(y))
        )
        assert close(functions._mp_beta_cdf(three, one, x), x**three)
        assert close(functions._mp_beta_sf(one, three, x), y**three)


def test_beta_cdf_and_sf_sum_to_one_and_cover_the_ends():
    with mpmath.workdps(50):
        for a, b in (mp(0.1, 1e4), mp(2.0, 3.0), mp(1e4, 1e4)):
            assert functions._mp_beta_cdf(a, b, mpmath.mpf(0)) == 0
            assert functions._mp_beta_cdf(a, b, mpmath.mpf(1)) == 1
            assert functions._mp_beta_sf(a, b, mpmath.mpf(0)) == 1
            assert functions._mp_beta_sf(a, b, mpmath.mpf(1)) == 0
            for x in mp(1e-300, 0.01, 0.5, 0.99, 1 - 1e-15):
                total = functions._mp_beta_cdf(a, b, x) + functions._mp_beta_sf(a, b, x)
                assert close(total, 1)


def test_beta_grid_covers_both_tails_the_ends_and_the_bulk():
    grid = functions._beta_x_grid()
    assert all(0 <= x <= 1 for _, _, x in grid)
    assert len(grid) == len(set(grid)) == 1895
    narrow = [x for a, b, x in grid if (a, b) == (1e4, 1e4)]
    # The mean +- k sd points of the narrowest distribution are on the grid.
    assert sum(0.46 < x < 0.54 for x in narrow) == 7
    assert {0.0, 1.0, 1e-300, 1 - 1e-15} <= set(narrow)


def test_beta_prefix_logarithm_matches_the_tolerance_reason():
    # Over the committed data: the prefix belongs to the smaller of I and
    # 1 - I, so its rounding error, relative to the dataset's value v, is the
    # largest prefix logarithm times min(I, 1 - I) / v (times 2^-53). The
    # worst is ln Gamma(2e4) = 1.78e5 at a = b = 1e4, in both datasets.
    data = Path(__file__).resolve().parent.parent / "data"
    rows = {}
    for name in ("beta_cdf", "beta_sf"):
        lines = (data / f"{name}.jsonl").read_text().splitlines()[1:]
        rows[name] = [json.loads(line) for line in lines]
    for name in ("beta_cdf", "beta_sf"):
        worst = (0.0, None)
        for rc, rs in zip(rows["beta_cdf"], rows["beta_sf"], strict=True):
            a, b, x = (rc["in"][k][0] for k in "abx")
            i, q = float(rc["mpmath"]["y"][0]), float(rs["mpmath"]["y"][0])
            v = i if name == "beta_cdf" else q
            if 0 < x < 1 and v >= 2.0**-1022:
                loss = functions.beta_prefix_log_magnitude(a, b, x) * min(i, q) / v
                worst = max(worst, (loss, (a, b)))
        loss, at = worst
        assert at == (1e4, 1e4)
        assert 1.78e5 < loss < 1.781e5
        assert 1.97e-11 < loss * 2.0**-53 < 1.98e-11  # "2.0e-11"
        assert loss * 2.0**-53 > functions.BETA_CDF.tolerance == functions.BETA_SF.tolerance


# --- f_cdf, f_sf, f_ppf ---


@pytest.mark.parametrize(
    ("d1", "d2", "x"), [(1.0, 2.0, 0.5), (5.0, 10.0, 2.0), (10.0, 5.0, 0.3), (30.0, 100.0, 1.5)]
)
def test_f_cdf_and_sf_match_mpmath_betainc(d1, d2, x):
    # Both sides of the switch point against mpmath's hypergeometric
    # evaluation of I_z(d1/2, d2/2) with z = d1 x / (d1 x + d2).
    with mpmath.workdps(50):
        d1, d2, x = mp(d1, d2, x)
        z = d1 * x / (d1 * x + d2)
        a, b = d1 / 2, d2 / 2
        assert close(functions._mp_f_cdf(d1, d2, x), mpmath.betainc(a, b, 0, z, regularized=True))
        assert close(functions._mp_f_sf(d1, d2, x), mpmath.betainc(a, b, z, 1, regularized=True))


@pytest.mark.parametrize(
    ("d1", "d2", "x"),
    [
        (1e5, 10.0, 0.5),
        (1e5, 30.0, 0.1),
        (30.0, 1e5, 3.5823761667632135),
        (1e5, 1e5, 1.0),
        (1e5, 0.5, 1e10),
        (0.5, 1e5, 1e-10),
    ],
)
def test_f_cdf_and_sf_match_the_series_on_the_smaller_tail(d1, d2, x):
    # The positive-term series DLMF 8.17.8 (_mp_betainc) on the smaller tail,
    # at points where SciPy fails (rows 1 to 3) or statrs fails worst: I_z(a, b)
    # for the lower tail, I_y(b, a) for the upper tail, y = d2 / (d1 x + d2).
    with mpmath.workdps(50):
        d1, d2, x = mp(d1, d2, x)
        a, b = d1 / 2, d2 / 2
        z, y = d1 * x / (d1 * x + d2), d2 / (d1 * x + d2)
        cdf, sf = functions._mp_f_cdf(d1, d2, x), functions._mp_f_sf(d1, d2, x)
        if cdf <= sf:
            assert close(cdf, functions._mp_betainc(a, b, z))
        else:
            assert close(sf, functions._mp_betainc(b, a, y))


@pytest.mark.parametrize("x", [1e-300, 1e-20, 1e-5, 0.5, 1.0, 3.0, 1e5, 1e20, 1e300])
def test_f_cdf_and_sf_match_closed_forms(x):
    # d1 = d2 = 1: F = (2/pi) atan(sqrt x), 1 - F = (2/pi) atan(1 / sqrt x)
    # (SciPy is wrong at x = 1e20 for cdf and 1e-20 for sf);
    # d2 = 2: F = z^(d1/2); d1 = 2: 1 - F = (1 + 2 x / d2)^(-d2/2).
    with mpmath.workdps(60):
        (x,) = mp(x)
        one, two, five = mp(1, 2, 5)
        root = mpmath.sqrt(x)
        assert close(functions._mp_f_cdf(one, one, x), 2 / mpmath.pi * mpmath.atan(root))
        assert close(functions._mp_f_sf(one, one, x), 2 / mpmath.pi * mpmath.atan(1 / root))
        z = five * x / (five * x + two)
        assert close(functions._mp_f_cdf(five, two, x), z ** (five / 2))
        assert close(functions._mp_f_sf(two, five, x), (1 + 2 * x / five) ** (-five / 2))


def test_f_cdf_and_sf_sum_to_one_and_cover_zero():
    with mpmath.workdps(50):
        for d1, d2 in (mp(0.5, 1e5), mp(2.0, 3.0), mp(1e5, 1e5), mp(1e5, 0.5)):
            assert functions._mp_f_cdf(d1, d2, mpmath.mpf(0)) == 0
            assert functions._mp_f_sf(d1, d2, mpmath.mpf(0)) == 1
            for x in mp(1e-300, 0.01, 1.0, 50.0, 1e300):
                total = functions._mp_f_cdf(d1, d2, x) + functions._mp_f_sf(d1, d2, x)
                assert close(total, 1)


def test_f_grid_covers_both_tails_and_the_bulk():
    grid = functions._f_x_grid()
    assert all(x >= 0 for _, _, x in grid)
    assert len(grid) == len(set(grid)) == 1999
    narrow = [x for d1, d2, x in grid if (d1, d2) == (1e5, 1e5)]
    # The 1 + k s points of the narrowest distribution (s = 0.0063) are on the grid.
    assert sum(0.9 < x < 1.1 and x != 1 for x in narrow) == 6
    assert {0.0, 1e-300, 1.0, 1e300} <= set(narrow)


def _f_rows(name):
    data = Path(__file__).resolve().parent.parent / "data"
    lines = (data / f"{name}.jsonl").read_text().splitlines()[1:]
    return [json.loads(line) for line in lines]


@pytest.mark.parametrize(("name", "upper", "worst", "at"), [
    ("f_cdf", False, 1647.79, (1e5, 1e5, 0.9367544467966324)),
    ("f_sf", True, 1548.63, (1e5, 1e5, 1.0632455532033676)),
])  # fmt: skip
def test_f_condition_matches_the_tolerance_reason(name, upper, worst, at):
    # Over the committed data: the largest |x f / F| (or over 1 - F) at a
    # normal result, which a rounding of z or y multiplies.
    best = (0.0, None)
    for row in _f_rows(name):
        d1, d2, x = (row["in"][k][0] for k in ("d1", "d2", "x"))
        if x > 0 and float(row["mpmath"]["y"][0]) >= 2.0**-1022:
            best = max(best, (float(functions.f_condition(d1, d2, x, upper)), (d1, d2, x)))
    assert best[1] == at
    assert worst < best[0] < worst + 0.01
    assert 2 * best[0] * 2.0**-53 < functions.F_CDF.tolerance == functions.F_SF.tolerance


def test_f_prefix_logarithm_matches_the_tolerance_reason():
    # The largest prefix logarithm: ln Gamma(a + b) at d1 = d2 = 1e5, 1.05e6,
    # whose rounding alone (1.2e-10) exceeds the tolerance.
    worst = functions.beta_prefix_log_magnitude(5e4, 5e4, 0.5)
    assert worst == pytest.approx(float(mpmath.loggamma(1e5)))
    assert 1.05e6 < worst < 1.06e6
    assert 1.1e-10 < worst * 2.0**-53 < 1.2e-10
    assert worst * 2.0**-53 > functions.F_CDF.tolerance


@pytest.mark.parametrize(
    "p", [5e-324, 1e-300, 1e-20, 1e-5, 0.1, 0.5, 0.9, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15]
)
def test_f_ppf_matches_closed_forms(p):
    # d1 = d2 = 1: x = tan(pi p / 2)^2; d1 = 2: x = (d2 / 2) ((1 - p)^(-2/d2) - 1);
    # d2 = 2: z = p^(2/d1), x = (2 / d1) z / (1 - z).
    with mpmath.workdps(60):
        (p,) = mp(p)
        one, two, five = mp(1, 2, 5)
        assert close(functions._mp_f_ppf(one, one, p), mpmath.tan(mpmath.pi * p / 2) ** 2)
        q = mpmath.fsub(1, p, exact=True)
        assert close(
            functions._mp_f_ppf(two, five, p), five / 2 * mpmath.expm1(-2 / five * mpmath.log(q))
        )
        z = p ** (2 / five)
        assert close(
            functions._mp_f_ppf(five, two, p),
            2 / five * z / -mpmath.expm1(2 / five * mpmath.log(p)),
        )


@pytest.mark.parametrize(
    ("d1", "d2", "p"),
    [
        (1e5, 1.0, 5e-324),
        (1000.0, 1e5, 5e-324),
        (10.0, 30.0, 5e-324),
        (1e5, 0.5, 0.5),
        (0.5, 1e5, 1 - 1e-15),
        (1e5, 1e5, 0.999),
        (5.0, 0.5, 1e-300),
        (1000.0, 0.5, 1e-100),
        (0.5, 1e5, 1e-100),
    ],
)
def test_f_ppf_inverts_the_cdf(d1, d2, p):
    # F(ppf(p)) = p, through the independently tested cdf and sf, at points
    # where SciPy fails (rows 1 to 3 and the last, whose quantile is far below
    # the smallest double) or statrs fails worst.
    with mpmath.workdps(50):
        d1, d2, p = mp(d1, d2, p)
        x = functions._mp_f_ppf(d1, d2, p)
        if p <= 0.5:
            assert close(functions._mp_f_cdf(d1, d2, x), p, 35)
        else:
            assert close(functions._mp_f_sf(d1, d2, x), 1 - p, 35)


def test_f_ppf_ends_and_tags():
    assert functions._f_ppf_tags(1.0, 1.0, 1.0) == [POLE]
    assert functions._f_ppf_tags(1.0, 1.0, 0.0) == []
    with mpmath.workdps(50):
        assert functions._mp_f_ppf(*mp(2.0, 3.0, 0.0)) == 0
    assert len(functions._f_ppf_grid()) == 81 * 20


def test_f_ppf_log_magnitude_matches_the_tolerance_reason():
    worst = (0.0, None)
    for row in _f_rows("f_ppf"):
        v = row["mpmath"]["y"][0]
        if not isinstance(v, str) and 2.0**-1022 <= v:
            worst = max(
                worst, (abs(math.log(v)), tuple(row["in"][k][0] for k in ("d1", "d2", "p")))
            )
    assert worst[1][0] == 2.0 and worst[1][2] == 1e-300
    assert 690.7 < worst[0] < 690.8
    assert functions.F_PPF.tolerance >= 2 * worst[0] * 2.0**-53


# --- gamma_isf, chi2_isf, beta_isf, f_isf, binom_isf ---

# q itself for a small q, never 1 - q: at 60 digits 1 - 5e-324 is 1.
_ISF_SMALL_Q = [5e-324, 1e-315, 2.0**-1022, 1e-300, 1e-20, 1e-5, 0.05, 0.5]
_ISF_LARGE_Q = [0.9, 0.999, 1 - 1e-10, 1 - 1e-15]


@pytest.mark.parametrize("q", _ISF_SMALL_Q + _ISF_LARGE_Q)
def test_gamma_and_chi2_isf_match_closed_forms(q):
    # a = 1: Q = e^-x. a = 1/2: Q = erfc(sqrt x) (DLMF 7.11.2). Whole a: the finite sum
    # Q = e^-x sum_{k<a} x^k / k! (DLMF 8.4.10). Chi-squared: df = 2 is e^(-x/2), df = 1
    # is erfc(sqrt(x/2)), df = 4 is e^(-x/2) (1 + x/2).
    with mpmath.workdps(60):
        (q,) = mp(q)
        gamma, chi2 = functions._mp_gamma_isf, functions._mp_chi2_isf
        assert close(gamma(mpmath.mpf(1), q), -mpmath.log(q))
        assert close(chi2(mpmath.mpf(2), q), -2 * mpmath.log(q))
        with mpmath.extradps(20):  # erfc near 1 loses about 15 digits
            assert close(mpmath.erfc(mpmath.sqrt(gamma(mpmath.mpf(0.5), q))), q)
            assert close(mpmath.erfc(mpmath.sqrt(chi2(mpmath.mpf(1), q) / 2)), q)
        for a in (3, 100):
            x = gamma(mpmath.mpf(a), q)
            total = mpmath.fsum(x**k / mpmath.factorial(k) for k in range(a))
            assert close(mpmath.exp(-x) * total, q)
        x = chi2(mpmath.mpf(4), q)
        assert close(mpmath.exp(-x / 2) * (1 + x / 2), q)


@pytest.mark.parametrize(
    ("a", "q"),
    [(0.01, 5e-324), (0.01, 0.999), (0.1, 1e-315), (1.5, 1e-310), (20.0, 1 - 1e-15),
     (1e3, 5e-324), (1e4, 1e-100), (1e5, 5e-324), (1e6, 5e-324), (1e6, 1 - 1e-10)],
)  # fmt: skip
def test_gamma_isf_inverts_the_sf(a, q):
    # Through mpmath.gammainc where it converges (a <= 1e3), and the separately
    # tested gamma_sf route; includes points where SciPy and the crates are off.
    with mpmath.workdps(50):
        a, q = mp(a, q)
        x = functions._mp_gamma_isf(a, q)
        assert close(functions._mp_gamma_sf(a, x), q, digits=35)
        if a <= 1e3:
            assert close(mpmath.gammainc(a, x, mpmath.inf, regularized=True), q, digits=35)


@pytest.mark.parametrize("q", _ISF_SMALL_Q + _ISF_LARGE_Q)
def test_beta_and_f_isf_match_closed_forms(q):
    # Beta: b = 1: 1 - x^a = q; a = 1: (1 - x)^b = q; a = b = 1/2: x = cos(pi q / 2)^2
    # (the arcsine law). F: d1 = 2: (1 + 2x / d2)^(-d2/2) = q; d1 = d2 = 1: x = cot(pi q / 2)^2;
    # d2 = 2: F = z^(d1/2), so z = (1 - q)^(2/d1) and x = (2 / d1) z / (1 - z).
    with mpmath.workdps(60):
        (q,) = mp(q)
        one, two, three, five, half = mp(1, 2, 3, 5, 0.5)
        beta, f = functions._mp_beta_isf, functions._mp_f_isf
        assert close(beta(three, one, q), mpmath.exp(mpmath.log1p(-q) / 3))
        assert close(beta(one, three, q), -mpmath.expm1(mpmath.log(q) / 3))
        assert close(beta(half, half, q), mpmath.cos(mpmath.pi * q / 2) ** 2)
        assert close(f(one, one, q), mpmath.cot(mpmath.pi * q / 2) ** 2)
        assert close(f(two, five, q), five / 2 * mpmath.expm1(-2 * mpmath.log(q) / 5))
        log_z = 2 * mpmath.log1p(-q) / 5
        assert close(f(five, two, q), two / 5 * mpmath.exp(log_z) / -mpmath.expm1(log_z))


@pytest.mark.parametrize(
    ("a", "b", "q"),
    [(0.5, 1e5, 5e-324), (1.0, 1e5, 5e-324), (2.0, 100.0, 5e-324), (100.0, 100.0, 1e-315),
     (10.0, 2.0, 1e-300), (100.0, 10.0, 0.05), (0.1, 100.0, 1 - 1e-15), (0.5, 0.1, 0.9)],
)  # fmt: skip
def test_beta_isf_inverts_the_series(a, b, q):
    # 1 - I_x(a, b) = I_{1-x}(b, a) = q through the positive-term series
    # (_mp_betainc), not the continued fraction the search uses. 250 digits keep
    # 1 - x where it is as small as 1e-162 (b = 2, q = 5e-324).
    with mpmath.workdps(250):
        a, b, q = mp(a, b, q)
        x = functions._mp_beta_isf(a, b, q)
        assert 0 < x < 1
        assert close(functions._mp_betainc(b, a, 1 - x), q, digits=35)


@pytest.mark.parametrize(
    ("d1", "d2", "q"),
    [(1000.0, 1e5, 1e-300), (1e5, 1e5, 5e-324), (30.0, 1000.0, 1e-20), (0.5, 0.5, 1e-10),
     (5.0, 1e5, 1e-5), (1e5, 0.5, 0.5), (0.5, 1.0, 0.999)],
)  # fmt: skip
def test_f_isf_inverts_the_sf_and_mirrors_the_ppf(d1, d2, q):
    # Through the separately tested f_sf route, and by the reciprocal: if X has
    # the F(d1, d2) distribution, 1 / X has F(d2, d1), so isf(q; d1, d2) = 1 / ppf(q; d2, d1).
    with mpmath.workdps(50):
        d1, d2, q = mp(d1, d2, q)
        x = functions._mp_f_isf(d1, d2, q)
        assert close(functions._mp_f_sf(d1, d2, x), q, digits=35)
        assert close(x, 1 / functions._mp_f_ppf(d2, d1, q))


def test_isf_ends_tags_and_grids():
    q_count = len(functions._ISF_Q)
    assert q_count == 23
    # q = 0 is +inf (a pole) where the support is unbounded; q = 1 is the lower end.
    assert functions._unbounded_isf_tags(3.0, 0.0) == [POLE]
    assert functions._unbounded_isf_tags(3.0, 5e-324) == []
    assert functions._unbounded_isf_tags(3.0, 4.0, 0.0) == [POLE]
    assert functions._unbounded_isf_tags(3.0, 4.0, 1.0) == []
    assert functions._mp_gamma_isf(*mp(3, 1)) == functions._mp_chi2_isf(*mp(3, 1)) == 0
    assert functions._mp_f_isf(*mp(3, 4, 1)) == 0
    assert functions._mp_beta_isf(*mp(3, 4, 0)) == 1
    assert functions._mp_beta_isf(*mp(3, 4, 1)) == 0
    assert len(functions.GAMMA_ISF.grid()) == 16 * q_count
    assert len(functions.CHI2_ISF.grid()) == 15 * q_count
    assert len(functions.BETA_ISF.grid()) == len(functions.F_ISF.grid()) == 49 * q_count


@pytest.mark.parametrize(
    ("spec", "worst", "at"),
    [
        (functions.GAMMA_ISF, 691.35, (0.01, 0.999)),
        (functions.CHI2_ISF, 690.66, (0.02, 0.999)),
        (functions.BETA_ISF, 357.41, (0.1, 1e5, 1 - 1e-15)),
        (functions.F_ISF, 708.40, (1e5, 2.0, 2.0**-1022)),
    ],
)
def test_isf_log_magnitude_matches_the_tolerance_reasons(spec, worst, at):
    # The largest |log x| at a normal value of the committed data, against the
    # 2 |L| 2^-53 that rounding the logarithm of x costs.
    logs = []
    for row in _f_rows(spec.name):
        y = float(row["mpmath"]["y"][0])
        if not row.get("tags") and 2.0**-1022 <= y < math.inf:
            logs.append((abs(math.log(y)), tuple(row["in"][k][0] for k in spec.inputs)))
    assert max(logs) == (pytest.approx(worst, abs=0.01), at)
    assert spec.tolerance >= 2 * max(logs)[0] * 2.0**-53


def _double_lentz(b0, terms):
    # b0 + t_1 / (b_1 + t_2 / (b_2 + ...)) in double arithmetic.
    f = c = b0
    d = 0.0
    for t, b in terms:
        d = 1 / (b + t * d)
        c = b + t / c
        f *= c * d
        if abs(c * d - 1) < 1e-16:
            return f
    raise ArithmeticError("no convergence")


def test_the_isf_tolerances_can_be_met_at_subnormal_q():
    # Doubles suffice, also for a subnormal q: log q is accurate, and a Newton
    # step on the logarithm of the tail never forms the tail itself. Plain
    # double evaluations of the continued fractions DLMF 8.9.2 and 8.17.22,
    # started 1e-6 off the answer.
    def gamma(a, q, x):
        for _ in range(6):
            terms = ((-n * (n - a), x + 2 * n + 1 - a) for n in itertools.count(1))
            cf = _double_lentz(x + 1 - a, terms)
            log_tail = a * math.log(x) - x - math.lgamma(a) - math.log(cf)
            x *= math.exp((log_tail - math.log(q)) / cf)
        return x

    def log_odds(a, b, q, s):
        # s = log((1 - x) / x) with I_{1-x}(b, a) = q. log B(a, b) is rounded once, as
        # a method that combines the three log-gammas before rounding has it.
        log_beta = float(mpmath.log(mpmath.beta(a, b)))
        for _ in range(6):
            x, y = 1 / (1 + math.exp(s)), 1 / (1 + math.exp(-s))

            def term(n, y=y):
                m = n // 2
                if n % 2:
                    return -(b + m) * (a + b + m) * y / ((b + 2 * m) * (b + 2 * m + 1))
                return m * (a - m) * y / ((b + 2 * m - 1) * (b + 2 * m))

            cf = _double_lentz(1.0, ((term(n), 1.0) for n in itertools.count(1)))
            log_tail = b * math.log(y) + a * math.log(x) - math.log(b) - log_beta - math.log(cf)
            s -= (log_tail - math.log(q)) / (b * cf)
        return s

    checked = 0
    for spec in (functions.GAMMA_ISF, functions.CHI2_ISF, functions.BETA_ISF, functions.F_ISF):
        for row in _f_rows(spec.name):
            *shape, q = (row["in"][k][0] for k in spec.inputs)
            true = float(row["mpmath"]["y"][0])
            if not 0 < q < 2.0**-1022 or row.get("tags") or true == 1:
                continue
            start = true * (1 + 1e-6)
            if spec is functions.GAMMA_ISF:
                got = gamma(shape[0], q, start)
            elif spec is functions.CHI2_ISF:
                got = 2 * gamma(shape[0] / 2, q, start / 2)
            elif spec is functions.BETA_ISF:
                a, b = shape
                s = log_odds(a, b, q, math.log((1 - true) / true) + 1e-6)
                got = 1 / (1 + math.exp(s))
            else:
                a, b = shape[0] / 2, shape[1] / 2
                s = log_odds(a, b, q, math.log(b / a) - math.log(start))
                got = b / a * math.exp(-s)
            assert abs(got - true) <= spec.tolerance * true, (spec.name, shape, q, got, true)
            checked += 1
    assert checked == 219


# From the committed data: building the grid takes half a minute.
_BINOM_ISF_GRID = [tuple(row["in"][k][0] for k in ("n", "p", "q")) for row in _f_rows("binom_isf")]


def test_binom_isf_grid_has_the_described_shape():
    # 7 x 8 x 23 points, 11 of them on a step of the sf (left out).
    assert len(_BINOM_ISF_GRID) == 7 * 8 * 23 - 11 == 1277
    with mpmath.workdps(30):
        assert functions.binom_isf_on_step(1.0, 0.5, 0.5)
        with pytest.raises(ArithmeticError):
            functions._mp_binom_isf(*mp(1.0, 0.5, 0.5))
        assert not functions.binom_isf_on_step(1.0, 0.5, 0.4)
        assert not functions.binom_isf_on_step(1.0, 0.0, 0.5)
    assert (1.0, 0.5, 0.5) not in set(_BINOM_ISF_GRID)


def test_binom_isf_matches_exact_fractions():
    # The definition, min{k : P(X > k) <= q}, in rational arithmetic at every
    # grid point with n <= 1000 (the ends q = 0 and 1 and p = 0 and 1 included).
    quantiles = {}
    for n, p in {(n, p) for n, p, _ in _BINOM_ISF_GRID if n <= 1e3}:
        size, chance = int(n), Fraction(p)
        # Numerators over the common denominator den^n, exact integers.
        num, den = chance.numerator, chance.denominator
        pmf = [math.comb(size, k) * num**k * (den - num) ** (size - k) for k in range(size + 1)]
        above, tails = 0, [0] * (size + 1)
        for k in range(size, 0, -1):
            above += pmf[k]
            tails[k - 1] = above
        quantiles[n, p] = tails, den**size
    checked = 0
    with mpmath.workdps(50):
        for n, p, q in _BINOM_ISF_GRID:
            if n <= 1e3:
                tails, whole = quantiles[n, p]
                level = Fraction(q)
                exact = next(
                    k
                    for k, tail in enumerate(tails)
                    if tail * level.denominator <= level.numerator * whole
                )
                assert functions._mp_binom_isf(*mp(n, p, q)) == exact, (n, p, q)
                checked += 1
    assert checked == 909


@pytest.mark.parametrize(
    ("n", "p", "q"),
    [(1e6, 0.001, 5e-324), (1e6, 0.5, 1e-300), (1e8, 1e-10, 1e-20), (1e8, 0.5, 5e-324),
     (1e8, 0.5, 0.99), (1e8, 0.9, 1e-3), (1e8, 1 - 1e-10, 0.99)],
)  # fmt: skip
def test_binom_isf_bracket_matches_the_beta_routes(n, p, q):
    # For the large n: both tail values next to the answer straight from the
    # cdf / sf routes; they must enclose q.
    assert (n, p, q) in set(_BINOM_ISF_GRID)
    with mpmath.workdps(50):
        n, p, q = mp(n, p, q)
        k = functions._mp_binom_isf(n, p, q)
        if q <= 0.5:
            assert functions._mp_binom_sf(n, p, k) <= q < functions._mp_binom_sf(n, p, k - 1)
        else:
            t = 1 - q
            assert functions._mp_binom_cdf(n, p, k - 1) < t <= functions._mp_binom_cdf(n, p, k)


# --- gammaln, gammasgn, gammainc_large ---


@pytest.mark.parametrize("x", [0.25, 0.75, 3.5, 30.25, 170.5, 1e-300])
def test_gammaln_matches_log_of_gamma_for_positive_x(x):
    with mpmath.workdps(50):
        (x,) = mp(x)
        assert close(functions._mp_gammaln(x), mpmath.log(mpmath.gamma(x)))


@pytest.mark.parametrize("x", [-1e-300, -0.5, -2.75, -2.5, -29.75, -1000000.5])
def test_gammaln_matches_reflection_formula_for_negative_x(x):
    # log|Gamma(x)| = log(pi / |sin(pi x)|) - log Gamma(1 - x) (DLMF 5.5.3).
    with mpmath.workdps(60):
        (x,) = mp(x)
        expected = mpmath.log(mpmath.pi / abs(mpmath.sinpi(x))) - mpmath.loggamma(1 - x)
        assert close(functions._mp_gammaln(x), expected, digits=45)


@pytest.mark.parametrize("d", [1e-5, -1e-5, 1e-10, -1e-10, 1e-15, -1e-15])
def test_gammaln_matches_the_series_next_to_one_and_two(d):
    # log Gamma(1 + z) = -gamma z + sum_{k>=2} (-1)^k zeta(k) z^k / k (DLMF 5.7.3),
    # and log Gamma(2 + z) = log Gamma(1 + z) + log(1 + z). z = x - 1 or x - 2 is
    # exact for the double x. SciPy is up to 29% off at these points.
    with mpmath.workdps(50):
        for zero in (1.0, 2.0):
            x = mpmath.mpf(zero + d)
            z = x - zero
            series = -mpmath.euler * z + mpmath.nsum(
                lambda k, z=z: (-1) ** k * mpmath.zeta(k) * z**k / k, [2, mpmath.inf]
            )
            if zero == 2.0:
                series += mpmath.log1p(z)
            assert close(functions._mp_gammaln(x), series)


@pytest.mark.parametrize("x", [1e10, 1e100, 1e300, 2.5e305, 1.7976931348623157e308])
def test_gammaln_matches_stirling_at_large_x(x):
    # (x - 1/2) log x - x + log(2 pi) / 2 + 1 / (12 x) - 1 / (360 x^3) (DLMF 5.11.1);
    # the next term is below 1e-40 for x >= 1e10.
    with mpmath.workdps(60):
        (x,) = mp(x)
        stirling = (x - 0.5) * mpmath.log(x) - x + mpmath.log(2 * mpmath.pi) / 2
        stirling += 1 / (12 * x) - 1 / (360 * x**3)
        assert close(functions._mp_gammaln(x), stirling, digits=45)


def test_gammaln_reflection_amplification_matches_the_tolerance_reason():
    # The largest cancellation in the reflection formula on the grid (x = -2.75,
    # next to the zero at -2.7477), against the tolerance's 2.5x margin.
    with mpmath.workdps(30):
        worst, at = max(
            (functions.gammaln_reflection_amplification(x), x)
            for (x,) in functions.GAMMALN.grid()
            if x < 0 and x != int(x)
        )
        zero = mpmath.findroot(lambda t: functions._mp_gammaln(t), -2.75)
    assert at == -2.75
    assert 663 < worst < 664
    assert -2.7477 < zero < -2.7476
    assert 7.3e-14 < worst * 2.0**-53 < 7.4e-14
    assert functions.GAMMALN.tolerance >= 2.5 * worst * 2.0**-53


def _log_gamma_by_shift(z):
    # The recurrence to z + 80 and Stirling's series there (DLMF 5.5.1, 5.11.1): the
    # principal logarithms of z + k add up to the principal branch off the cut.
    shifted = z + 80
    series = mpmath.fsum(
        mpmath.bernoulli(2 * j) / (2 * j * (2 * j - 1) * shifted ** (2 * j - 1))
        for j in range(1, 40)
    )
    stirling = (shifted - 0.5) * mpmath.log(shifted) - shifted + mpmath.log(2 * mpmath.pi) / 2
    return stirling + series - mpmath.fsum(mpmath.log(z + k) for k in range(80))


def test_loggamma_complex_matches_the_recurrence_and_stirling():
    checked = 0
    for x, y in functions.LOGGAMMA_COMPLEX.grid():
        if not (-30 < x < 1e6 and 1e-20 <= abs(y) <= 1e6) or checked % 3:
            checked += -30 < x < 1e6 and 1e-20 <= abs(y) <= 1e6
            continue
        checked += 1
        with mpmath.workdps(90):
            route = _log_gamma_by_shift(mpmath.mpc(x, y))
        with mpmath.workdps(50):
            (w,) = functions.LOGGAMMA_COMPLEX.mpmath_fn(*mp(x, y))
            assert abs(w - route) <= abs(route) * mpmath.mpf(10) ** -35, (x, y)
    assert checked > 900


@pytest.mark.parametrize("x, y", [(-1e10, 0.5), (-1000000.75, -1e-5), (-1e20, 3.0), (-100.5, 7.0)])
def test_loggamma_complex_matches_mpmath_far_left(x, y):
    # mpmath's own loggamma, whose reflection works differently, with enough digits
    # for the fraction of a large x.
    with mpmath.workdps(120):
        direct = mpmath.loggamma(mpmath.mpc(x, y))
    with mpmath.workdps(50):
        (w,) = functions.LOGGAMMA_COMPLEX.mpmath_fn(*mp(x, y))
        assert close(w.real, direct.real) and close(w.imag, direct.imag)


def test_loggamma_complex_next_to_its_zeros_and_poles():
    # log Gamma(1 + d) = -gamma d + zeta(2) d^2/2 - ..., log Gamma(2 + d) = log(1 + d) +
    # log Gamma(1 + d) (DLMF 5.7.3), and -log(d) - gamma d + ... at the pole 0.
    d = mpmath.mpc(1e-10, -1e-10)
    with mpmath.workdps(60):
        one = -mpmath.euler * d + mpmath.fsum(mpmath.zeta(k) * (-d) ** k / k for k in range(2, 8))
        for centre, route in ((1, one), (2, one + mpmath.log1p(d)), (0, one - mpmath.log(d))):
            z = centre + d
            (w,) = functions.LOGGAMMA_COMPLEX.mpmath_fn(z.real, z.imag)
            assert abs(w - route) <= abs(route) * mpmath.mpf(10) ** -40


def test_loggamma_complex_is_zero_only_at_one_and_two():
    # On a dense sample away from the two zeros |log Gamma| stays above 0.05.
    with mpmath.workdps(20):
        for i in range(-40, 80):
            for j in range(60):
                x, y = i / 8, j / 8
                if (y == 0 and x <= 0) or min(math.hypot(x - 1, y), math.hypot(x - 2, y)) < 0.2:
                    continue
                assert abs(functions._mp_loggamma_complex(*mp(x, y))[0]) > 0.05, (x, y)


def test_loggamma_complex_amplification_and_grid():
    spec = functions.LOGGAMMA_COMPLEX
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 2120
    assert all(y != 0 or x > 0 for x, y in grid)
    assert {(x, -y) for x, y in grid} == set(grid)
    with mpmath.workdps(30):
        worst = max(functions.loggamma_reflection_amplification(x, y) for x, y in grid if x < 0.5)
    assert 2 < worst < 3


def test_gammaln_overflows_where_the_grid_description_says():
    # log Gamma(x) = 1.797e308 at x of about 2.553e305.
    data = Path(__file__).resolve().parent.parent / "data" / "gammaln.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    overflow = sorted(r["in"]["x"][0] for r in rows if "overflow" in r.get("tags", []))
    assert overflow == [2.6e305, 1e306, 1e307, 1e308, 1.7976931348623157e308]
    with mpmath.workdps(30):
        assert functions._mp_gammaln(mpmath.mpf(2.5e305)) < mpmath.mpf(1.7976931348623157e308)
        assert functions._mp_gammaln(mpmath.mpf(2.6e305)) > mpmath.mpf("1.8e308")


def test_gammaln_poles_are_tagged_by_rule_and_left_out_of_gammasgn():
    assert functions.GAMMALN.input_tags(0.0) == [POLE]
    assert functions.GAMMALN.input_tags(-30.0) == [POLE]
    assert functions.GAMMALN.input_tags(-0.25) == []
    assert functions.GAMMALN.input_tags(1.0) == []
    poles = {(x,) for (x,) in functions.GAMMALN.grid() if functions.GAMMALN.input_tags(x)}
    assert len(poles) == 31
    assert set(functions.GAMMASGN.grid()) == set(functions.GAMMALN.grid()) - poles


def test_gammasgn_matches_the_parity_rule():
    # +1 for x > 0; (-1)^ceil(-x) for negative non-integers (DLMF 5.2.1, 5.5.3).
    with mpmath.workdps(50):
        for (x,) in functions.GAMMASGN.grid():
            expected = 1 if x > 0 else (-1) ** math.ceil(-x)
            assert functions._mp_gammasgn(mpmath.mpf(x)) == expected


def _quad_gammainc(a: float, x: float, lower: bool) -> mpmath.mpf:
    # P(a, x) = x^a e^-x / Gamma(a) int_0^1 exp((a - 1) log(1 - s) + x s) ds (x < a - 1), or
    # Q(a, x) = x^a e^-x / Gamma(a) int_0^inf exp((a - 1) log(1 + s) - x s) ds, with
    # t = x (1 -+ s) in DLMF 8.2.1 / 8.2.2. The integrand peaks at s = 0 and decays
    # on the scale h, so the breakpoints double from h / 8.
    a, x = mp(a, x)
    with mpmath.extraprec(80):
        h = 1 / (abs(a - 1 - x) + mpmath.sqrt(a))
        if lower:
            ends = [h * 2**j / 8 for j in range(200) if h * 2**j / 8 < 1]
            points = [0, *ends, 1]
            integral = mpmath.quad(lambda s: mpmath.exp((a - 1) * mpmath.log1p(-s) + x * s), points)
        else:
            points = [0, *[h * 2**j / 8 for j in range(40)], mpmath.inf]
            integral = mpmath.quad(lambda s: mpmath.exp((a - 1) * mpmath.log1p(s) - x * s), points)
        return mpmath.exp(a * mpmath.log(x) - x - mpmath.loggamma(a)) * integral


@pytest.mark.parametrize(
    ("a", "k"),
    [(1e8, -30), (1e8, -10), (1e8, -3), (1e9, -30), (1e9, -10), (1e9, -1), (1e8, 0), (1e9, 1)],
)
def test_gammainc_large_matches_numerical_integration(a, k):
    # An independent route at the bulk points, including the four where SciPy
    # is off (k = -10 and -30). Q for x >= a - 1, where P = 1 - Q is not small.
    x = a + k * math.sqrt(a)
    with mpmath.workdps(30):
        a_mp, x_mp = mp(a, x)
        if x < a - 1:
            assert close(functions._mp_gamma_cdf(a_mp, x_mp), _quad_gammainc(a, x, True), 25)
        else:
            assert close(functions._mp_gamma_sf(a_mp, x_mp), _quad_gammainc(a, x, False), 25)


def test_gammainc_large_condition_number_matches_the_tolerance_reason():
    # The largest condition number at a normal, nonzero point is 9.5e5 at a = 1e9,
    # x = a - 30 sqrt(a): rounding x / a there would cost about 1e-10, far above
    # the tolerance, while a careful method's k^2 2^-53 fits.
    with mpmath.workdps(30):
        worst, at = max(
            (functions.gamma_cdf_condition(a, x), (a, x))
            for a, x in functions.GAMMAINC_LARGE.grid()
            if functions._mp_gamma_cdf(mpmath.mpf(a), mpmath.mpf(x)) >= mpmath.mpf(2) ** -1022
        )
    assert at == (1e9, 1e9 - 30 * math.sqrt(1e9))
    assert 9.4e5 < worst < 9.6e5
    assert 1.0e-10 < worst * 2.0**-53 < 1.1e-10
    # 1.0e-13, a fifth of the 5e-13 tolerance (as for gamma_cdf above).
    assert 30**2 * 2.0**-53 < functions.GAMMAINC_LARGE.tolerance / 4


def test_gammainc_large_grid_crosses_1e8_and_reaches_1e20():
    grid = functions.GAMMAINC_LARGE.grid()
    assert min(a for a, _ in grid) == 1e8
    assert max(a for a, _ in grid) == 1e20
    # Points on both sides of x = 1e8 at a = 1e8, and x > 1e8 below the mean.
    assert any(a == 1e8 and x < 1e8 for a, x in grid)
    assert any(a == 1e8 and x > 1e8 for a, x in grid)
    assert all(any(a == b and 1e8 < x < a for b, x in grid) for a in (1e9, 1e10, 1e15, 1e20))


# --- digamma, trigamma ---


def _harmonic(n: int) -> mpmath.mpf:
    return mpmath.fsum(mpmath.mpf(1) / k for k in range(1, n + 1))


@pytest.mark.parametrize("n", [1, 2, 7, 30, 180])
def test_digamma_and_trigamma_match_closed_forms_at_integers_and_half_integers(n):
    # psi(n) = H_{n-1} - gamma, psi(n + 1/2) = -gamma - 2 log 2 + sum_{k=1}^{n} 2 / (2k - 1),
    # psi'(n) = pi^2 / 6 - sum_{k<n} 1 / k^2, psi'(n + 1/2) = pi^2 / 2 - sum 4 / (2k - 1)^2
    # (DLMF 5.4.14, 5.4.15, 5.15.2 with 5.15.5).
    with mpmath.workdps(50):
        half = mpmath.mpf(n) + mpmath.mpf(0.5)
        odd = [mpmath.mpf(2 * k - 1) for k in range(1, n + 1)]
        assert close(mpmath.digamma(n), _harmonic(n - 1) - mpmath.euler)
        expected = -mpmath.euler - 2 * mpmath.log(2) + mpmath.fsum(2 / o for o in odd)
        assert close(mpmath.digamma(half), expected)
        expected = mpmath.pi**2 / 6 - mpmath.fsum(mpmath.mpf(1) / k**2 for k in range(1, n))
        assert close(functions._mp_trigamma(mpmath.mpf(n)), expected)
        expected = mpmath.pi**2 / 2 - mpmath.fsum(4 / o**2 for o in odd)
        assert close(functions._mp_trigamma(half), expected)


def _digamma_by_recurrence(x: mpmath.mpf, n: int) -> mpmath.mpf:
    # psi(x) = psi(x + n) - sum_{k=0}^{n-1} 1 / (x + k) (DLMF 5.5.2), evaluated by
    # mpmath at x + n > 0, away from where the dataset's point lies.
    return mpmath.digamma(x + n) - mpmath.fsum(1 / (x + k) for k in range(n))


def _trigamma_by_recurrence(x: mpmath.mpf, n: int) -> mpmath.mpf:
    return functions._mp_trigamma(x + n) + mpmath.fsum(1 / (x + k) ** 2 for k in range(n))


@pytest.mark.parametrize("x", [-0.25, -2.5, -22.75, -29.75, -100.5, -1000.25, -1e-300])
def test_digamma_and_trigamma_match_the_recurrence_for_negative_x(x):
    with mpmath.workdps(60):
        (x,) = mp(x)
        n = int(-mpmath.floor(x)) + 20
        assert close(mpmath.digamma(x), _digamma_by_recurrence(x, n), digits=45)
        assert close(functions._mp_trigamma(x), _trigamma_by_recurrence(x, n), digits=45)


@pytest.mark.parametrize("x", [-10000.5, -1000000.5, -999999999999999.5])
def test_digamma_matches_the_reflection_formula_at_large_negative_x(x):
    # psi(x) = psi(1 - x) - pi cot(pi x) (DLMF 5.5.4). The recurrence would need
    # up to 1e15 terms here.
    with mpmath.workdps(60):
        (x,) = mp(x)
        cot = mpmath.cospi(x) / mpmath.sinpi(x)
        assert close(mpmath.digamma(x), mpmath.digamma(1 - x) - mpmath.pi * cot, digits=45)


@pytest.mark.parametrize("x", [-0.25, -2.5, -29.75, -100.5, -10000.5])
def test_trigamma_reflection_matches_mpmaths_own_route_for_negative_x(x):
    # The dataset's reflection route against mpmath.psi(1, x), which recurs up
    # from x and is too slow to use below about -1e4.
    with mpmath.workdps(50):
        (x,) = mp(x)
        assert close(functions._mp_trigamma(x), mpmath.psi(1, x))


def test_digamma_matches_the_recurrence_next_to_its_zero():
    # Next to the zero the value is tiny (2e-17 at the double nearest x0); the
    # recurrence from x + 40 subtracts terms near 3.7 and keeps 40 of 60 digits.
    with mpmath.workdps(60):
        for (x,) in functions.DIGAMMA.grid():
            if abs(x - functions._DIGAMMA_ROOT) < 1e-4:
                x = mpmath.mpf(x)
                assert close(mpmath.digamma(x), _digamma_by_recurrence(x, 40), digits=38)
        root = mpmath.findroot(mpmath.digamma, 1.46)
    assert float(root) == functions._DIGAMMA_ROOT


@pytest.mark.parametrize("x", [1e10, 1e100, 1e300, 1.7976931348623157e308])
def test_digamma_and_trigamma_match_the_asymptotic_series_at_large_x(x):
    # psi(x) = log x - 1 / (2x) - 1 / (12 x^2) + 1 / (120 x^4) - ...,
    # psi'(x) = 1 / x + 1 / (2 x^2) + 1 / (6 x^3) - 1 / (30 x^5) + ... (DLMF 5.11.2,
    # 5.15.8); the next terms are below 1e-40 relative for x >= 1e10.
    with mpmath.workdps(60):
        (x,) = mp(x)
        psi = mpmath.log(x) - 1 / (2 * x) - 1 / (12 * x**2) + 1 / (120 * x**4)
        assert close(mpmath.digamma(x), psi, digits=45)
        psi1 = 1 / x + 1 / (2 * x**2) + 1 / (6 * x**3) - 1 / (30 * x**5)
        assert close(functions._mp_trigamma(x), psi1, digits=45)


def test_digamma_reflection_amplification_matches_the_tolerance_reason():
    # The largest cancellation in the reflection formula on the grid (x = -22.75,
    # next to the zero at -22.7502), against the tolerance's 2.5x margin.
    with mpmath.workdps(30):
        worst, at = max(
            (functions.digamma_reflection_amplification(x), x)
            for (x,) in functions.DIGAMMA.grid()
            if x < 0 and x != int(x)
        )
        zero = mpmath.findroot(mpmath.digamma, -22.75)
    assert at == -22.75
    assert 1312 < worst < 1314
    assert -22.7503 < zero < -22.7502
    assert 1.4e-13 < worst * 2.0**-53 < 1.5e-13
    assert functions.DIGAMMA.tolerance >= 2.5 * worst * 2.0**-53


def test_trigamma_reflection_amplification_is_small():
    # (pi^2 / sin^2 + psi'(1 - x)) / psi'(x) <= (pi^2 + pi^2 / 6) / (pi^2 - pi^2 / 6) = 1.4,
    # since psi'(1 - x) <= psi'(1) = pi^2 / 6 for x <= 0.
    with mpmath.workdps(30):
        for (x,) in functions.TRIGAMMA.grid():
            if x < 0 and x != int(x) and x > -1e-150:
                x = mpmath.mpf(x)
                t1 = mpmath.pi**2 / mpmath.sinpi(x) ** 2
                t2 = functions._mp_trigamma(1 - x)
                assert (t1 + t2) / (t1 - t2) <= 1.4


def _polygamma_by_shift_and_series(n, x, dps):
    """psi^(n)(x) for x > 0 without mpmath.polygamma: shift up with the
    recurrence psi^(n)(x) = psi^(n)(x + m) + (-1)^(n+1) n! sum_{k<m} (x + k)^-(n+1)
    (DLMF 5.15.5), then the asymptotic series (DLMF 5.15.8)
    psi^(n)(y) ~ (-1)^(n+1) [(n-1)!/y^n + n!/(2 y^(n+1))
    + sum_k B_2k (2k+n-1)! / ((2k)! y^(2k+n))], summed until a term is below
    10^-dps relative. With y >= n + 40 the terms shrink at least by a factor
    of about ((2k + n) / (2 pi y))^2 per step long before the series diverges."""
    with mpmath.workdps(dps):
        x = mpmath.mpf(x)
        m = max(0, int(mpmath.ceil(n + 40 - x)))
        head = mpmath.fsum(1 / (x + k) ** (n + 1) for k in range(m)) * mpmath.factorial(n)
        y = x + m
        tail = mpmath.factorial(n - 1) / y**n + mpmath.factorial(n) / (2 * y ** (n + 1))
        k = 1
        while True:
            term = mpmath.bernoulli(2 * k) * mpmath.factorial(2 * k + n - 1)
            term /= mpmath.factorial(2 * k) * y ** (2 * k + n)
            tail += term
            if abs(term) < abs(tail) * mpmath.mpf(10) ** (-dps):
                break
            k += 1
        return (-1) ** (n + 1) * (head + tail)


@pytest.mark.parametrize(
    "n, x",
    [
        (2, 5e-324),
        (2, 1e-300),
        (3, 0.25),
        (4, 1.0),
        (5, 1e300),
        (6, 7.5),
        (10, 2e31),
        (20, 1.4e16),
        (30, 0.001),
        (50, 1e6),
        (50, 2.2e6),
        (50, 1e7),
        (75, 5.6e4),
        (100, 7175.0),
        (125, 500.0),
        (150, 100.0),
        (170, 79.0),
        (170, 1e3),
        (171, 11.0),
        (171, 200.0),
        (172, 1.25),
        (200, 6.0),
        (250, 30.0),
        (300, 140.0),
    ],
)
def test_polygamma_matches_the_shifted_asymptotic_series(n, x):
    # Includes the points of draft finding 141 and the ends of the grid.
    with mpmath.workdps(50):
        value = functions.POLYGAMMA.mpmath_fn(*mp(n, x))
    assert close(value, _polygamma_by_shift_and_series(n, x, 60))


@pytest.mark.parametrize(
    "n, x", [(2, 0.5), (3, 2.5), (5, 1e-5), (30, 0.1), (50, 3.0), (171, 11.0), (200, 6.0)]
)
def test_polygamma_matches_the_hurwitz_zeta_route_where_it_is_stable(n, x):
    # psi^(n)(x) = (-1)^(n+1) n! zeta(n + 1, x) (DLMF 25.11.12). Away from the
    # region where mpmath's Hurwitz zeta changes with the precision (finding
    # 141: n = 100, x in the thousands), at 50 and 100 digits.
    for dps in (50, 100):
        with mpmath.workdps(dps):
            zeta = (-1) ** (n + 1) * mpmath.factorial(n) * mpmath.zeta(n + 1, mpmath.mpf(x))
            assert close(functions.POLYGAMMA.mpmath_fn(*mp(n, x)), zeta)


@pytest.mark.parametrize("n", [2, 3, 10, 100, 171, 300])
def test_polygamma_matches_riemann_zeta_at_one_and_one_half(n):
    # psi^(n)(1) = (-1)^(n+1) n! zeta(n + 1) and
    # psi^(n)(1/2) = (-1)^(n+1) n! (2^(n+1) - 1) zeta(n + 1) (DLMF 5.15.2, 5.15.3).
    with mpmath.workdps(50):
        base = (-1) ** (n + 1) * mpmath.factorial(n) * mpmath.zeta(n + 1)
        assert close(functions.POLYGAMMA.mpmath_fn(*mp(n, 1.0)), base)
        half = base * (mpmath.mpf(2) ** (n + 1) - 1)
        assert close(functions.POLYGAMMA.mpmath_fn(*mp(n, 0.5)), half)


def test_polygamma_condition_number_is_at_most_n_plus_one():
    # The tolerance reason: |x psi^(n+1)(x) / psi^(n)(x)| <= n + 1 for x > 0,
    # checked at every finite point of the grid where psi^(n) is a normal
    # double, and the loss (n + 1) 2^-53 at n = 300 against the tolerance.
    with mpmath.workdps(30):
        for n, x in functions.POLYGAMMA.grid():
            if x == 0:
                continue
            n, x = int(n), mpmath.mpf(x)
            value = mpmath.polygamma(n, x)
            if not 2.0**-1022 < abs(value) < 1.7976931348623157e308:
                continue
            kappa = abs(x * mpmath.polygamma(n + 1, x) / value)
            # n + 1 is the limit x -> 0, met to working precision at tiny x.
            assert kappa <= (n + 1) * (1 + mpmath.mpf(10) ** -25), (n, x)
    assert 3.3e-14 < 301 * 2.0**-53 < 3.4e-14 < functions.POLYGAMMA.tolerance


def test_polygamma_grid_and_tags():
    grid = functions.POLYGAMMA.grid()
    assert len(set(grid)) == len(grid) == 21 * 64
    assert all(n == int(n) and 2 <= n <= 300 for n, _ in grid)
    assert all(x >= 0 for _, x in grid)
    poles = [p for p in grid if POLE in functions.POLYGAMMA.input_tags(*p)]
    assert poles == [(float(n), 0.0) for n in functions._POLYGAMMA_N]
    # The points of draft finding 141's table are on the grid.
    assert {(100.0, 7175.0), (50.0, 1e7), (170.0, 1e3), (50.0, 1e6), (10.0, 2e31)} <= set(grid)
    assert {(171.0, 11.0), (171.0, 200.0), (200.0, 6.0)} <= set(grid)


def _polygamma_by_recurrence(n, x):
    # psi^(n)(x) = psi^(n)(x + N) - (-1)^n n! sum of 1/(x + k)^(n+1), k < N (DLMF 5.15.5).
    steps = int(mpmath.ceil(-x)) + 5
    low = mpmath.fsum(1 / (x + k) ** (n + 1) for k in range(steps))
    return mpmath.polygamma(n, x + steps) - (-1) ** n * mpmath.factorial(n) * low


def test_polygamma_negative_matches_the_recurrence():
    spec = functions.POLYGAMMA_NEGATIVE
    checked = 0
    for n, x in spec.grid():
        if spec.input_tags(n, x) or x < -31:
            continue
        with mpmath.workdps(80):
            route = _polygamma_by_recurrence(int(n), mpmath.mpf(x))
        with mpmath.workdps(50):
            assert close(spec.mpmath_fn(*mp(n, x)), route), (n, x)
        checked += 1
    assert checked > 900


@pytest.mark.parametrize("n, x", [(2, -999.75), (3, -99999.5), (20, -99999.25), (171, -999.9)])
def test_polygamma_negative_matches_hurwitz_zeta_far_left(n, x):
    # The defining sum split at the pole nearest x: two differences of Hurwitz zeta values.
    with mpmath.workdps(60):
        xm, steps = mpmath.mpf(x), math.floor(-x) + 1
        below = mpmath.zeta(n + 1, -xm - (steps - 1)) - mpmath.zeta(n + 1, 1 - xm)
        total = mpmath.zeta(n + 1, xm + steps) + (-1) ** (n + 1) * below
        route = (-1) ** (n + 1) * mpmath.factorial(n) * total
    with mpmath.workdps(50):
        assert close(functions.POLYGAMMA_NEGATIVE.mpmath_fn(*mp(n, x)), route)


def test_cot_derivative_matches_numerical_differentiation():
    with mpmath.workdps(60):
        u = mpmath.mpf("0.7")
        for n in range(6):
            c = mpmath.cot(u)
            got = mpmath.fsum(a * c**j for j, a in enumerate(functions._cot_derivative(n)))
            assert close(got, mpmath.diff(mpmath.cot, u, n), digits=20)


@pytest.mark.parametrize("n", [2, 4, 10, 50, 170])
@pytest.mark.parametrize("m", [1, 3, 30])
def test_polygamma_points_next_to_a_zero_are_within_a_thousandth(n, m):
    # Between the poles -m and 1 - m psi^(n) has a zero for even n. The rule leaves out the
    # points up to (n + 3) / (1600 (n + 1)) away from it, and none further than 0.0011.
    with mpmath.workdps(80):
        half = mpmath.mpf(0.5) - m
        zero = mpmath.findroot(
            lambda x: _polygamma_by_recurrence(n, x) / _polygamma_by_recurrence(n + 1, half),
            (half - mpmath.mpf("1e-3"), half + mpmath.mpf("1e-3")),
            solver="anderson",
        )
    reach = (n + 3) / (1600 * (n + 1))
    for side in (-1, 1):
        assert functions._polygamma_next_to_zero(n, float(zero + side * 0.9 * reach))
        assert not functions._polygamma_next_to_zero(n, float(zero + side * 1.1 * reach))
        assert not functions._polygamma_next_to_zero(n + 1, float(zero + side * 0.1 * reach))
    assert reach * 1.1 < 0.0012


def test_polygamma_negative_grid_leaves_out_what_its_description_says():
    spec = functions.POLYGAMMA_NEGATIVE
    grid = set(spec.grid())
    assert len(spec.grid()) == len(grid) == 1576
    orders, starts = functions._POLYGAMMA_NEGATIVE_N, functions._POLYGAMMA_NEGATIVE_M
    every = {
        (float(n), -m + f) for n in orders for m in starts for f in functions._POLYGAMMA_NEGATIVE_F
    }
    left_out = every - grid
    assert len(left_out) == 120 and all(n % 2 == 0 for n, _ in left_out)
    assert {(n, x) for n, x in grid if n % 2 == 0 and x % 1 == 0.5} == {(2, -0.5), (2, -1.5)}
    assert all(abs(x % 1 - 0.5) < 0.0011 for _, x in left_out)
    assert {n for n, x in left_out if x % 1 != 0.5} == {2.0, 4.0}
    assert spec.input_tags(2.0, -3.0) == [POLE] and spec.input_tags(2.0, -3.5) == []


def test_polygamma_grids_and_poles():
    digamma = set(functions.DIGAMMA.grid())
    trigamma = set(functions.TRIGAMMA.grid())
    near_root = digamma - trigamma - {(-999999999999999.5,)}
    assert len(near_root) == 5
    assert all(abs(x - 1.4616321449683623) <= 1.000001e-5 for (x,) in near_root)
    poles = {(x,) for (x,) in trigamma if functions.TRIGAMMA.input_tags(x)}
    assert poles == {(-float(n),) for n in range(31)}
    assert functions.DIGAMMA.input_tags(-3.0) == [POLE]
    assert (-999999999999999.5,) in digamma
    assert min(trigamma) == (-1000000.5,)


def _exact_t_squared(x, mu):
    # (t^2, mean - mu) with t^2 = n (mean - mu)^2 / s^2 in exact rational
    # arithmetic (the doubles are exact binary fractions), a route that shares
    # no code with mpmath's.
    from fractions import Fraction

    xs = [Fraction(v) for v in x]
    n = len(xs)
    mean = sum(xs) / n
    var = sum((v - mean) ** 2 for v in xs) / (n - 1)
    diff = mean - Fraction(mu)
    return n * diff**2 / var, diff


@pytest.mark.parametrize("point", functions._ttest_grid()[::7])
def test_ttest_statistic_matches_exact_rational_arithmetic(point):
    x, mu, alt = point
    t2, diff = _exact_t_squared(x, mu)
    with mpmath.workdps(50):
        t, _ = functions._mp_ttest_1samp(mp(*x), mpmath.mpf(mu), mpmath.mpf(alt))
        exact = mpmath.mpf(t2.numerator) / t2.denominator
        assert close(t * t, exact)
        assert (t > 0) == (diff > 0)


@pytest.mark.parametrize("point", [p for p in functions._ttest_grid() if len(p[0]) in (2, 3)])
def test_ttest_pvalue_matches_closed_forms_for_df_one_and_two(point):
    # df = 1: sf(t) = 1/2 - atan(t) / pi; df = 2: sf(t) = 1/2 - t / (2 sqrt(t^2 + 2)),
    # written as 1 / (sqrt(t^2 + 2) (sqrt(t^2 + 2) + t)) to keep tiny tails exact.
    x, mu, alt = point
    with mpmath.workdps(50):
        t, p = functions._mp_ttest_1samp(mp(*x), mpmath.mpf(mu), mpmath.mpf(alt))

        def sf(u):
            if len(x) == 2:
                return (
                    mpmath.atan(1 / u) / mpmath.pi if u > 0 else 1 - mpmath.atan(-1 / u) / mpmath.pi
                )
            r = mpmath.sqrt(u * u + 2)
            return 1 / (r * (r + u)) if u > 0 else 1 - 1 / (r * (r - u))

        expected = {0.0: 2 * sf(abs(t)), 1.0: sf(t), -1.0: sf(-t)}[alt]
        assert close(p, expected, digits=35)


def test_ttest_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max((functions.ttest_rounding_bound(*p), p) for p in functions._ttest_grid())
        kappa_t, _ = functions.ttest_condition(*point)
        assert 4.4e-12 < worst <= functions.TTEST_1SAMP.tolerance
        assert (len(point[0]), point[1]) == (100, 9.99)
        assert 3.9e4 < kappa_t < 4.1e4
        assert max(functions.ttest_condition(*p)[1] for p in functions._ttest_grid()) < 99.1


def test_ttest_1samp_wide_matches_the_plain_formula_and_is_attainable():
    import scipy.special as sc

    spec = functions.TTEST_1SAMP_WIDE
    for x, mu in spec.grid():
        # The textbook formula in mpmath, at a precision that no cancellation reaches.
        with mpmath.workdps(80):
            exact = spec.mpmath_fn(mp(*x), mpmath.mpf(mu))
            plain = functions._mp_ttest_1samp(mp(*x), mpmath.mpf(mu), mpmath.mpf(0))
            assert all(close(a, b, digits=40) for a, b in zip(exact, plain, strict=True))
        # In plain doubles: a power of two away from the ends of the range, deviations from the
        # first value, correctly rounded sums.
        shift = -math.frexp(max(abs(v) for v in (*x, mu)))[1] - 1
        v, m = [math.ldexp(a, shift) for a in x], math.ldexp(mu, shift)
        d, n = [a - v[0] for a in v], len(v)
        size = 2.0 ** math.frexp(max(map(abs, d)))[1]
        d = [a / size for a in d]
        mean = math.fsum(d) / n
        var = math.fsum((a - mean) ** 2 for a in d) / (n - 1)
        t = math.fsum([(v[0] - m) / size, mean]) / math.sqrt(var / n)
        p = float(sc.betainc((n - 1) / 2, 0.5, (n - 1) / (n - 1 + t * t)))
        errors = [_relative_error(a, to_f64(b)) for a, b in zip((t, p), exact, strict=True)]
        assert max(errors) < 0.2 * spec.tolerance
    with mpmath.workdps(30):
        bounds = [functions.ttest_1samp_wide_rounding_bounds(*p) for p in spec.grid()]
    assert 4.7e-15 < max(b[0] for b in bounds) < 4.8e-15
    assert 6.5e-14 < max(b[1] for b in bounds) < 6.6e-14 < spec.tolerance
    assert max(max(map(abs, x)) for x, _ in spec.grid()) == 1.5e308
    assert 0 < min(min(map(abs, x)) for x, _ in spec.grid()) < 1e-310


def test_constant_samples_of_the_one_sample_ttest():
    spec = functions.TTEST_1SAMP_CONSTANT
    assert [bool(spec.input_tags(*p)) for p in spec.grid()] == [True] * 3 + [False] * 3
    for x, mu in spec.grid()[3:]:
        assert functions._ttest_1samp_exact(x, mu)[1] == 0 and spec.mpmath_fn(x, mu) == 0
        # The limit of samples with less and less spread.
        with mpmath.workdps(200):
            xs = [mpmath.mpf(x[0]) + k * mpmath.mpf(10) ** -100 for k in range(len(x))]
            assert functions._mp_ttest_1samp(xs, mpmath.mpf(mu), mpmath.mpf(0))[1] < 1e-190
    for bad in (((1.0, 2.0), 1.0), ((1.0, 1.0), 1.0)):
        with pytest.raises(ValueError, match="constant"):
            spec.mpmath_fn(*bad)


def _exact_chisquare(obs, exp):
    from fractions import Fraction

    return sum(
        (Fraction(o) - Fraction(e)) ** 2 / Fraction(e) for o, e in zip(obs, exp, strict=True)
    )


@pytest.mark.parametrize("point", functions._chisquare_grid()[::5])
def test_chisquare_statistic_matches_exact_rational_arithmetic(point):
    obs, exp, ddof = point
    exact = _exact_chisquare(obs, exp)
    with mpmath.workdps(50):
        stat, _ = functions._mp_chisquare(mp(*obs), mp(*exp), mpmath.mpf(ddof))
        assert close(stat, mpmath.mpf(exact.numerator) / exact.denominator)


@pytest.mark.parametrize(
    "point", [p for p in functions._chisquare_grid() if len(p[0]) - 1 - p[2] in (1, 2)]
)
def test_chisquare_pvalue_matches_closed_forms_and_gammainc(point):
    # dof = 1: Q = erfc(sqrt(x / 2)); dof = 2: Q = e^(-x / 2); any dof:
    # mpmath.gammainc(dof / 2, x / 2, inf).
    obs, exp, ddof = point
    dof = len(obs) - 1 - ddof
    with mpmath.workdps(50):
        stat, p = functions._mp_chisquare(mp(*obs), mp(*exp), mpmath.mpf(ddof))
        closed = mpmath.erfc(mpmath.sqrt(stat / 2)) if dof == 1 else mpmath.exp(-stat / 2)
        assert close(p, closed)
        assert close(
            p, mpmath.gammainc(mpmath.mpf(dof) / 2, stat / 2, mpmath.inf, regularized=True)
        )


def test_chisquare_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        bounds = []
        for point in functions._chisquare_grid():
            _, p = functions._mp_chisquare(mp(*point[0]), mp(*point[1]), mpmath.mpf(point[2]))
            if p >= mpmath.mpf(2) ** -1022:  # p-values that round to 0 are not at risk
                bounds.append((functions.chisquare_rounding_bound(*point), point))
        worst, point = max(bounds)
    assert 4.2e-12 < worst <= functions.CHISQUARE.tolerance
    assert len(point[0]) == 30


def _exact_anova_f(x, sizes):
    from fractions import Fraction

    groups = functions._anova_groups([Fraction(v) for v in x], sizes)
    n, k = len(x), len(groups)
    mean = sum(sum(g) for g in groups) / n
    means = [sum(g) / len(g) for g in groups]
    ssb = sum(len(g) * (m - mean) ** 2 for g, m in zip(groups, means, strict=True))
    ssw = sum((v - m) ** 2 for g, m in zip(groups, means, strict=True) for v in g)
    return (ssb / (k - 1)) / (ssw / (n - k))


@pytest.mark.parametrize("point", functions._f_oneway_grid()[::3])
def test_f_oneway_statistic_matches_exact_rational_arithmetic(point):
    exact = _exact_anova_f(*point)
    with mpmath.workdps(50):
        f, _ = functions._mp_f_oneway(mp(*point[0]), mp(*point[1]))
        assert close(f, mpmath.mpf(exact.numerator) / exact.denominator)


@pytest.mark.parametrize("point", functions._f_oneway_grid())
def test_f_oneway_pvalue_matches_betainc_and_the_two_sample_t_test(point):
    # p = I_y(d2 / 2, d1 / 2) with y = d2 / (d2 + d1 F) by mpmath.betainc, which
    # includes the points where SciPy is off (p below 1e-52); for two groups
    # F = t^2 for the pooled two-sample t, so p = 2 sf_t(sqrt F) with N - 2
    # degrees of freedom.
    x, sizes = point
    with mpmath.workdps(50):
        f, p = functions._mp_f_oneway(mp(*x), mp(*sizes))
        d1, d2 = mpmath.mpf(len(sizes) - 1), mpmath.mpf(len(x) - len(sizes))
        with mpmath.extraprec(60):
            y = d2 / (d2 + d1 * f)
            beta = mpmath.betainc(d2 / 2, d1 / 2, 0, y, regularized=True)
        assert close(p, beta, digits=35)
        if len(sizes) == 2:
            assert close(p, 2 * functions._mp_t_sf(d2, mpmath.sqrt(f)))


def test_f_oneway_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max(
            (functions.f_oneway_rounding_bound(*p), p) for p in functions._f_oneway_grid()
        )
    assert 4.1e-12 < worst <= functions.F_ONEWAY.tolerance
    assert point[1] == (30.0, 30.0, 30.0) and point[0][0] == 99.5


@pytest.mark.parametrize("x", [s for s in functions._skewtest_samples()[::3] if len(s) <= 50])
def test_skewness_matches_exact_rational_arithmetic(x):
    # b1^2 = m3^2 / m2^3 with the biased central moments, exactly.
    from fractions import Fraction

    xs = [Fraction(v) for v in x]
    n = len(xs)
    mean = sum(xs) / n
    m2 = sum((v - mean) ** 2 for v in xs) / n
    m3 = sum((v - mean) ** 3 for v in xs) / n
    with mpmath.workdps(50):
        b1 = functions._mp_skew_root_b1(mp(*x))
        exact = m3**2 / m2**3
        assert close(b1 * b1, mpmath.mpf(exact.numerator) / exact.denominator) or exact == 0
        assert (b1 > 0) == (m3 > 0) and (b1 == 0) == (m3 == 0)


def test_skewtest_matches_the_published_example():
    # SciPy's documented example (also in statrs's tests): z = 2.7788579769903414,
    # two-sided p = 0.005455036974740185, both to all digits shown.
    x = [148.0, 154.0, 158.0, 160.0, 161.0, 162.0, 166.0, 170.0, 182.0, 195.0, 236.0]
    with mpmath.workdps(50):
        z, p = functions._mp_skewtest(mp(*x), mpmath.mpf(0))
        assert abs(z - mpmath.mpf("2.7788579769903414")) < 1e-15
        assert abs(p - mpmath.mpf("0.005455036974740185")) < 1e-17


@pytest.mark.parametrize("alt", [-1.0, 0.0, 1.0])
def test_skewtest_pvalue_matches_the_normal_cdf(alt):
    # The erfc forms against mpmath.ncdf (a different function) on both sides.
    with mpmath.workdps(50):
        for z in mp(-12.1, -3.4, -0.03, 0.09, 2.6, 12.1):
            phi = mpmath.ncdf
            expected = {-1.0: phi(z), 1.0: phi(-z), 0.0: 2 * phi(-abs(z))}[alt]
            assert close(functions._mp_norm_tail(z, alt), expected, digits=35)


def test_skewtest_symmetric_samples_have_zero_statistic_and_exact_double_moments():
    # The symmetric samples (values loc + i - (n + 1) / 2) have z = 0, p = 1 (two-sided)
    # and 1/2; and every operation in their moments is exact in double arithmetic
    # (half-integers, cubes far below 2^53), so a careful method returns z = 0 too.
    symmetric = [x for x in functions._skewtest_samples() if x[1] - x[0] == 1.0]
    assert len(symmetric) == 2 * len(functions._SKEW_N)
    for x in symmetric:
        with mpmath.workdps(50):
            assert functions._mp_skewtest(mp(*x), mpmath.mpf(0)) == (0, 1)
        mean = sum(x) / len(x)
        assert mean * len(x) == math.fsum(x)  # the double mean is exact
        assert sum((v - mean) ** 3 for v in x) == 0.0


def test_skewtest_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max(
            (functions.skewtest_rounding_bound(*p), p) for p in functions._skewtest_grid()
        )
    assert 1.6e-12 < worst <= functions.SKEWTEST.tolerance
    assert len(point[0]) == 100


@pytest.mark.parametrize("n1, n2", [(1, 1), (3, 6), (4, 5), (5, 4), (6, 3), (8, 8), (2, 11)])
def test_mannwhitneyu_null_counts_match_enumeration(n1, n2):
    # The recurrence against every split of the ranks 1..n1+n2 (U = R1 - n1 (n1 + 1) / 2).
    counts = [0] * (n1 * n2 + 1)
    for split in itertools.combinations(range(1, n1 + n2 + 1), n1):
        counts[sum(split) - n1 * (n1 + 1) // 2] += 1
    assert functions._mwu_null_counts(n1, n2) == counts
    assert counts == counts[::-1]  # symmetric, as the two-sided p-value assumes


def test_mannwhitneyu_matches_the_published_example():
    # SciPy's documented example: females against males, exact, "less": U1 = 3,
    # p = 0.05555555555555555 (= 7/126, the 7 splits with U2 >= 17 of C(9, 4)).
    males = [19.0, 22.0, 16.0, 29.0, 24.0]
    females = [20.0, 11.0, 17.0, 12.0]
    with mpmath.workdps(50):
        u, p = functions._mp_mannwhitneyu(mp(*females), mp(*males), mpmath.mpf(1), mpmath.mpf(-1))
        assert p == mpmath.mpf(7) / 126
    assert u == 3
    assert functions._mwu_exact_sf(2 * 17, 5, 4) == (7, 126)
    assert float(p) == 0.05555555555555555


def test_mannwhitneyu_ranks_and_statistic_match_counting():
    # U1 = #(x > y) + #(x = y) / 2 over all pairs, for every grid sample (ties included).
    for x, y, method, alt in functions._mwu_grid():
        if method != 0 or alt != 0:
            continue
        twice_pairs = sum(2 if a > b else 1 if a == b else 0 for a in x for b in y)
        assert functions._mwu_twice_u1(x, y) == twice_pairs


@pytest.mark.parametrize(
    "x, y",
    [((0, 0, 1, 2), (1, 1, 2, 3, 3)), ((5, 5, 5), (5, 6, 6, 7)), ((1, 2, 2, 2, 3, 4), (2, 4, 4))],
)
def test_mannwhitneyu_tie_corrected_variance_matches_enumeration(x, y):
    # s^2 against the variance of U1 over every split of the pooled values (average
    # ranks), which is the exact null variance with ties.
    xy = x + y
    n1, n = len(x), len(x) + len(y)
    us = [
        Fraction(
            functions._mwu_twice_u1([xy[i] for i in s], [xy[i] for i in range(n) if i not in s]), 2
        )
        for s in itertools.combinations(range(n), n1)
    ]
    mean = sum(us, Fraction(0)) / len(us)
    var = sum(((u - mean) ** 2 for u in us), Fraction(0)) / len(us)
    assert mean == Fraction(n1 * len(y), 2)
    with mpmath.workdps(50):
        # z without continuity correction at U = mean + 1 is 1 / s.
        twice_u = int(2 * (mean + 1))
        z = functions._mwu_z(twice_u, n1, len(y), functions._mwu_tie_term(x, y), False)
        assert close(1 / z**2, mpmath.mpf(var.numerator) / var.denominator)


@pytest.mark.parametrize("alt", [-1.0, 0.0, 1.0])
def test_mannwhitneyu_asymptotic_pvalue_matches_the_normal_cdf(alt):
    # The erfc tail against mpmath.ncdf at the tested U (U1, U2 or the larger), clipped at 1.
    x, y = functions._mwu_samples(10, 25, 150.5, False)
    u1 = Fraction(functions._mwu_twice_u1(x, y), 2)
    with mpmath.workdps(50):
        for method in (2.0, 3.0):
            u, p = functions._mp_mannwhitneyu(mp(*x), mp(*y), mpmath.mpf(method), mpmath.mpf(alt))
            assert u == mpmath.mpf(u1.numerator) / u1.denominator
            tested = {1.0: u1, -1.0: 250 - u1, 0.0: max(u1, 250 - u1)}[alt]
            mu, cc = mpmath.mpf(125), mpmath.mpf(0.5) if method == 2 else 0
            z = (mpmath.mpf(tested.numerator) / tested.denominator - mu - cc) / mpmath.sqrt(
                mpmath.mpf(10 * 25 * 36) / 12
            )
            expected = min((2 if alt == 0 else 1) * mpmath.ncdf(-z), 1)
            assert close(p, expected, digits=35)


def test_mannwhitneyu_automatic_method_follows_the_rule():
    # Exact when n1 <= 8 or n2 <= 8 and there are no ties; asymptotic with continuity
    # correction otherwise (SciPy's and statrs's rule).
    with mpmath.workdps(50):
        for x, y, method, alt in functions._mwu_grid():
            if method != 0:
                continue
            ties = len(set(x) | set(y)) < len(x) + len(y)
            rule = 2.0 if (len(x) > 8 and len(y) > 8) or ties else 1.0
            args = (mp(*x), mp(*y))
            auto = functions._mp_mannwhitneyu(*args, mpmath.mpf(0), mpmath.mpf(alt))
            assert auto == functions._mp_mannwhitneyu(*args, mpmath.mpf(rule), mpmath.mpf(alt))


def test_mannwhitneyu_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max(
            (functions.mannwhitneyu_rounding_bound(*p), p) for p in functions._mwu_grid()
        )
    assert 8.5e-14 < worst <= functions.MANNWHITNEYU.tolerance
    assert (len(point[0]), len(point[1]), point[2]) == (10, 25, 3.0)


def test_mannwhitneyu_two_sided_pvalue_is_capped_at_one():
    # U1 at its mean n1 n2 / 2: twice the tail is above 1 for both the exact and the
    # asymptotic methods (with continuity correction), so the p-value is exactly 1.
    x, y = (1.0, 4.0, 5.0, 8.0), (2.0, 3.0, 6.0, 7.0)  # U1 = 8 = 4 * 4 / 2
    with mpmath.workdps(50):
        for method in (1.0, 2.0):
            u, p = functions._mp_mannwhitneyu(mp(*x), mp(*y), mpmath.mpf(method), mpmath.mpf(0))
            assert u == 8
            assert p == 1


@pytest.mark.parametrize(
    "table", [(2, 1, 1, 2), (3, 1, 1, 3), (0, 3, 4, 1), (2, 3, 1, 4), (5, 0, 1, 2)]
)
def test_fisher_exact_counts_match_enumeration_of_labellings(table):
    # The hypergeometric counts against a different route: label every one of the
    # n1 + n2 items by row, choose every set of n of them for the first column, and
    # count the sets with x row-1 items. Every p-value is then a ratio of such counts.
    a, b, c, d = table
    n1, n = a + b, a + c
    rows = [0] * n1 + [1] * (c + d)
    counts = {}
    for chosen in itertools.combinations(range(len(rows)), n):
        x = sum(1 for i in chosen if rows[i] == 0)
        counts[x] = counts.get(x, 0) + 1
    w, lo, total = functions._fisher_weights(*table)
    assert {lo + i: v for i, v in enumerate(w)} == counts
    assert total == sum(counts.values())
    assert functions._fisher_pvalue_counts(*table, -1.0) == (
        sum(v for x, v in counts.items() if x <= a),
        total,
    )
    assert functions._fisher_pvalue_counts(*table, 1.0) == (
        sum(v for x, v in counts.items() if x >= a),
        total,
    )
    assert functions._fisher_pvalue_counts(*table, 0.0) == (
        sum(v for v in counts.values() if v <= counts[a]),
        total,
    )


def test_fisher_exact_greater_matches_less_on_the_second_column():
    # P(X >= a) is P(Y <= b) for Y the first-row count of the second column (the route
    # SciPy and statrs take), for every grid table.
    for a, b, c, d, alt in functions._fisher_grid():
        if alt != 1:
            continue
        a, b, c, d = int(a), int(b), int(c), int(d)
        greater = functions._fisher_pvalue_counts(a, b, c, d, 1.0)
        assert greater == functions._fisher_pvalue_counts(b, a, d, c, -1.0)


def test_fisher_exact_matches_the_published_examples():
    with mpmath.workdps(50):
        # SciPy's documentation: [[8, 2], [1, 5]], two-sided: odds ratio 20, p = 5/143.
        odds, p = functions._mp_fisher_exact(*mp(8, 2, 1, 5, 0))
        assert odds == 20 and p == mpmath.mpf(5) / 143
        # SciPy documents 0.034965034965034975, one ulp above 5/143 correctly rounded.
        assert float(p) == 0.03496503496503497
        assert math.nextafter(float(p), 1) == 0.034965034965034975
        # [[6, 2], [1, 4]]: x = 2, 6, 7 of the support 2..7, 0.0163 + 0.0816 + 0.00466.
        _, p = functions._mp_fisher_exact(*mp(6, 2, 1, 4, 0))
        assert p == mpmath.mpf(7 + 35 + 2) / 429
        assert abs(p - mpmath.mpf("0.10256")) < 1e-5
        # Fisher's tea tasting, 3 of 4 cups right: one-sided 17/70, two-sided 34/70.
        _, p = functions._mp_fisher_exact(*mp(3, 1, 1, 3, 1))
        assert p == mpmath.mpf(17) / 70
        _, p = functions._mp_fisher_exact(*mp(3, 1, 1, 3, 0))
        assert p == mpmath.mpf(34) / 70


def test_fisher_exact_pvalue_matches_mpmath_binomials():
    # The exact counts against hypergeometric probabilities from mpmath.binomial at
    # 60 digits, for the largest margins (701 terms).
    a, b, c, d = 380, 620, 320, 580
    with mpmath.workdps(60):
        n1, n2, n = a + b, c + d, a + c
        pmf = {
            x: mpmath.binomial(n1, x) * mpmath.binomial(n2, n - x) / mpmath.binomial(n1 + n2, n)
            for x in range(n + 1)
        }
        assert close(sum(pmf.values()), mpmath.mpf(1), digits=50)
        expected = {
            -1.0: sum(v for x, v in pmf.items() if x <= a),
            1.0: sum(v for x, v in pmf.items() if x >= a),
            0.0: sum(v for v in pmf.values() if v <= pmf[a] * (1 + mpmath.mpf(10) ** -40)),
        }
        for alt, e in expected.items():
            _, p = functions._mp_fisher_exact(*mp(a, b, c, d, alt))
            assert close(p, e, digits=45)


def test_fisher_exact_near_ties_leave_out_the_more_probable_table():
    # Each near-tie table has a table at most 1e-4 more probable, which the two-sided
    # p-value leaves out (it would be included under statrs's 1e-4 window).
    ties = functions._fisher_near_ties()
    grid = functions._fisher_grid()
    assert len(ties) == 12 and ties[0] == (6, 9, 16, 41)
    for table in ties:
        w, lo, _ = functions._fisher_weights(*table)
        wa = w[table[0] - lo]
        closer = [v for v in w if wa < v and (v - wa) * 10**4 <= v]
        assert closer
        count, _ = functions._fisher_pvalue_counts(*table, 0.0)
        assert count == sum(v for v in w if v <= wa)
        assert (*map(float, table), 0.0) in grid


def test_fisher_exact_rounding_bound_matches_the_tolerance_reason():
    worst, point = max(
        (functions.fisher_exact_rounding_bound(*p), p) for p in functions._fisher_grid()
    )
    assert 7.7e-14 < worst <= functions.FISHER_EXACT.tolerance
    a, b, c, d, _ = point
    assert (a + b, c + d, a + c) == (1000, 900, 700)


def _steck_band_probability(lower: list, upper: list) -> Fraction:
    """P(lower_i < U_(i) < upper_i for every i) for the order statistics of n uniforms,
    exactly: n! det(m_ij), m_ij = (upper_i - lower_j)_+^(j - i + 1) / (j - i + 1)! for
    j >= i - 1, else 0 (Steck 1971). A different route from the Marsaglia, Tsang and Wang
    matrix power and from the Birnbaum and Tingey sum."""
    n = len(lower)
    m = [
        [
            max(upper[i] - lower[j], Fraction(0)) ** (j - i + 1) / math.factorial(j - i + 1)
            if j - i + 1 >= 0
            else Fraction(0)
            for j in range(n)
        ]
        for i in range(n)
    ]
    det = Fraction(1)
    for c in range(n):
        pivot = next(r for r in range(c, n) if m[r][c] != 0)
        if pivot != c:
            m[c], m[pivot] = m[pivot], m[c]
            det = -det
        det *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            if f:
                m[r] = [a - f * b for a, b in zip(m[r], m[c], strict=True)]
    return math.factorial(n) * det


def _ks_two_sided_band(n: int, d: Fraction) -> tuple[list, list]:
    """D < d exactly when i / n - d < U_(i) < (i - 1) / n + d for every i."""
    lower = [max(Fraction(0), Fraction(i, n) - d) for i in range(1, n + 1)]
    upper = [min(Fraction(1), Fraction(i - 1, n) + d) for i in range(1, n + 1)]
    return lower, upper


@pytest.mark.parametrize(
    ("n", "d"),
    [(2, 0.3), (5, 0.3), (13, 0.31), (20, 0.2), (20, 0.4), (50, 0.15), (50, 0.4)],
)
def test_ks_two_sided_exact_matches_steck(n, d):
    d = Fraction(d)
    true = 1 - _steck_band_probability(*_ks_two_sided_band(n, d))
    with mpmath.workdps(40):
        assert close(functions._mp_kolmogorov_sf(n, d), functions._mp_frac(true), 38)


def test_ks_two_sided_exact_matches_steck_where_scipy_is_wrong():
    # SciPy's worst point up to n = 140 (3.6e-12 off, n = 100, x = (7/8) z) and
    # every exact point at n = 150, where SciPy switches to an approximation (up to
    # 2.6e-6 off): the reference has no second opinion there but Steck's determinant.
    samples = [functions._ks_sample(100, 7 / 8, False)]
    samples += [x for x, m in functions._ks_grid() if len(x) == 150 and m == 2]
    assert len(samples) == 13
    for x in samples:
        n = len(x)
        d = functions._ks_statistic(x, 2.0)
        true = 1 - _steck_band_probability(*_ks_two_sided_band(n, d))
        with mpmath.workdps(40):
            assert close(functions._mp_kolmogorov_sf(n, d), functions._mp_frac(true), 38)


@pytest.mark.parametrize(("n", "d"), [(1, 0.4), (3, 0.5), (10, 0.05), (10, 0.37), (30, 0.6)])
def test_ks_one_sided_exact_matches_steck(n, d):
    # D+ < d exactly when U_(i) > i / n - d for every i (no upper bound).
    d = Fraction(d)
    lower = [max(Fraction(0), Fraction(i, n) - d) for i in range(1, n + 1)]
    true = 1 - _steck_band_probability(lower, [Fraction(1)] * n)
    with mpmath.workdps(40):
        assert close(functions._mp_smirnov(n, d), functions._mp_frac(true), 38)


def test_ks_two_sided_exact_matches_the_published_value():
    # Marsaglia, Tsang and Wang (2003), section 4: K(10, 0.274) = 0.6284796154565043.
    with mpmath.workdps(30):
        cdf = functions._mp_kolmogorov_cdf_mtw(10, Fraction(0.274))
    assert float(cdf) == 0.6284796154565043


def test_ks_two_sided_exact_matches_closed_forms():
    with mpmath.workdps(40):
        # n = 1: D = max(x, 1 - x), so P(D >= d) = 2 (1 - d) for d >= 1/2.
        for d in (Fraction(1, 2), Fraction(3, 5), Fraction(0.93)):
            assert close(functions._mp_kolmogorov_sf(1, d), functions._mp_frac(2 * (1 - d)), 38)
        # d >= 1 - 1/n: P(D >= d) = 2 (1 - d)^n; 1/(2n) <= d <= 1/n: P(D < d) =
        # n! (2 d - 1/n)^n (Ruben and Gambino 1982).
        for n, d in ((5, Fraction(0.85)), (20, Fraction(0.97))):
            assert close(
                functions._mp_kolmogorov_sf(n, d), functions._mp_frac(2 * (1 - d) ** n), 38
            )
        for n, d in ((5, Fraction(0.15)), (20, Fraction(0.04)), (40, Fraction(0.02))):
            cdf = math.factorial(n) * (2 * d - Fraction(1, n)) ** n
            assert close(functions._mp_kolmogorov_sf(n, d), functions._mp_frac(1 - cdf), 38)


def test_ks_two_sided_identity_matches_the_matrix_route():
    # Above 1/2 the reference takes 2 P(D+ >= d); the matrix route must agree there.
    with mpmath.workdps(40):
        for n, d in ((5, Fraction(0.55)), (10, Fraction(0.7)), (30, Fraction(0.5))):
            with mpmath.extradps(40):
                matrix = 1 - functions._mp_kolmogorov_cdf_mtw(n, d)
            assert close(functions._mp_kolmogorov_sf(n, d), matrix, 38)


@pytest.mark.parametrize("t", [0.2, 0.5, 0.9, 1.0, 1.5, 3.0, 8.0])
def test_ks_limit_matches_the_theta_function(t):
    # 1 - K(t) = 1 - theta_4(0, e^(-2 t^2)), at 60 extra digits for the cancellation
    # (1 - K(8) = 5e-56).
    with mpmath.workdps(40):
        t = mpmath.mpf(t)
        ours = functions._mp_kolmogorov_limit_sf(t)
        with mpmath.extradps(60):
            theta = 1 - mpmath.jtheta(4, 0, mpmath.exp(-2 * t * t))
        assert close(ours, theta, 38)


def test_ks_statistic_matches_counting():
    # D+ and D- against the empirical cdf by counting: F_n(x_j) = #{x_i <= x_j} / n just
    # at x_j, #{x_i < x_j} / n just below it.
    for n, c, high in ((1, 1.0, False), (10, 7 / 8, True), (100, 1 / 2, False)):
        x = [Fraction(v) for v in functions._ks_sample(n, c, high)]
        d_plus = max(Fraction(sum(u <= v for u in x), n) - v for v in x)
        d_minus = max(v - Fraction(sum(u < v for u in x), n) for v in x)
        assert functions._ks_d(functions._ks_sample(n, c, high)) == (d_plus, d_minus)


def test_ks_approximate_pvalue_is_capped_at_one():
    x = functions._ks_sample(20, 1.0, False)
    with mpmath.workdps(30):
        d = functions._ks_statistic(x, 4.0)
        assert 2 * functions._mp_smirnov(20, d) > 1
        _, p = functions._mp_ks_1samp(mp(*x), mpmath.mpf(4))
    assert p == 1


def test_ks_rounding_bound_matches_the_tolerance_reason():
    worst, point = max((functions.ks_1samp_rounding_bound(*p), p) for p in functions._ks_grid())
    assert 3.3e-12 < worst <= functions.KS_1SAMP.tolerance
    assert point[0] == functions._ks_sample(150, 1 / 2, False)


def _ks2_order_d(n1: int, n2: int, x_positions: tuple) -> Fraction:
    """D of one order of the pooled sample (positions of the x values among
    0..n1+n2-1), by walking the order: F1 and F2 change by one step at a time."""
    i = j = 0
    d = Fraction(0)
    for k in range(n1 + n2):
        if k in x_positions:
            i += 1
        else:
            j += 1
        d = max(d, abs(Fraction(i, n1) - Fraction(j, n2)))
    return d


@pytest.mark.parametrize(("n1", "n2"), [(1, 1), (1, 4), (2, 3), (3, 3), (4, 5), (6, 2)])
def test_ks2_exact_matches_enumeration(n1, n2):
    # Every one of the C(n1 + n2, n1) orders, equally likely without ties.
    ds = [_ks2_order_d(n1, n2, set(c)) for c in itertools.combinations(range(n1 + n2), n1)]
    for d in sorted(set(ds)) + [Fraction(0), Fraction(1, 2 * n1 * n2)]:
        true = Fraction(sum(v >= d for v in ds), len(ds))
        assert functions._ks2_exact_sf(n1, n2, d) == true


@pytest.mark.parametrize("n", [1, 8, 50, 100])
def test_ks2_exact_matches_gnedenko_korolyuk(n):
    # n1 = n2 = n: P(D >= k / n) = 2 sum_{j>=1} (-1)^(j-1) C(2n, n - j k) / C(2n, n).
    for k in range(1, n + 1):
        total = sum((-1) ** (j - 1) * math.comb(2 * n, n - j * k) for j in range(1, n // k + 1))
        true = Fraction(2 * total, math.comb(2 * n, n))
        assert functions._ks2_exact_sf(n, n, Fraction(k, n)) == true


def test_ks2_statistic_matches_walking_the_pooled_sample():
    # (D+, D-) by walking the sorted pooled sample, all copies of a value at once.
    for x, y, _ in functions._ks2_grid():
        n1, n2 = len(x), len(y)
        d_plus = d_minus = Fraction(0)
        i = j = 0
        xs, ys = sorted(x), sorted(y)
        for t in sorted(set(x) | set(y)):
            while i < n1 and xs[i] == t:
                i += 1
            while j < n2 and ys[j] == t:
                j += 1
            diff = Fraction(i, n1) - Fraction(j, n2)
            d_plus, d_minus = max(d_plus, diff), max(d_minus, -diff)
        assert functions._ks2_d(x, y) == (d_plus, d_minus)


def test_ks2_repeated_samples_have_d_zero():
    tied = [(x, y) for x, y, m in functions._ks2_grid() if m == 3 and len(y) % len(x) == 0]
    repeated = [(x, y) for x, y in tied if y == x * (len(y) // len(x))]
    assert len(repeated) == 4
    for x, y in repeated:
        assert functions._ks2_d(x, y) == (0, 0)
        with mpmath.workdps(30):
            assert functions._mp_ks2_pvalue(len(x), len(y), Fraction(0), 3.0) == 1


def _ks2_one_sided_sf(n1: int, n2: int, d: Fraction) -> Fraction:
    """P(D+ >= d) exactly without ties: paths with i / n1 - j / n2 < d throughout."""
    bound = d * n1 * n2
    row = [1] * (n2 + 1)
    for i in range(1, n1 + 1):
        row[0] = row[0] if i * n2 < bound else 0
        for j in range(1, n2 + 1):
            row[j] = row[j] + row[j - 1] if i * n2 - j * n1 < bound else 0
    return 1 - Fraction(row[n2], math.comb(n1 + n2, n1))


def test_ks2_hodges_approximates_the_one_sided_tail():
    # Hodges's eq. 5.3 is an approximation, so only a sanity check: within 25% of the
    # exact P(D+ >= d), and closer with m the larger size (as written) than with the
    # sizes swapped.
    with mpmath.workdps(30):
        assert functions._mp_hodges(Fraction(0), 5, 7) == 1
        for n1, n2, d in ((100, 40, Fraction(1, 4)), (40, 100, Fraction(1, 4)),
                          (200, 60, Fraction(1, 5)), (100, 100, Fraction(1, 5))):  # fmt: skip
            true = functions._mp_frac(_ks2_one_sided_sf(n1, n2, d))
            ours = functions._mp_hodges(d, n1, n2)
            assert abs(ours / true - 1) < 0.25
            if n1 != n2:
                m, n = min(n1, n2), max(n1, n2)  # swapped roles
                z = functions._mp_frac(d) * mpmath.sqrt(mpmath.mpf(m * n) / (m + n))
                swapped = mpmath.exp(
                    -2 * z * z - 2 * z * (m + 2 * n) / (3 * mpmath.sqrt(m * n * (m + n)))
                )
                assert abs(ours - true) < abs(swapped - true)


def test_ks2_rounding_bound_matches_the_tolerance_reason():
    worst, point = max((functions.ks_2samp_rounding_bound(*p), p) for p in functions._ks2_grid())
    assert 4.5e-12 < worst <= functions.KS_2SAMP.tolerance
    assert (len(point[0]), len(point[1]), point[2]) == (101, 100, 0.0)


def _ad_integral(x: tuple, dist: float) -> mpmath.mpf:
    """A^2 = n int_0^1 (F_n - u)^2 / (u (1 - u)) du (Anderson and Darling 1954, in
    u = F(x)), with F_n = k / n on [u_(k), u_(k+1)] and the antiderivative of
    (c - u)^2 / (u (1 - u)) = c^2 / u + (1 - c)^2 / (1 - u) - 1, namely
    c^2 log u - (1 - c)^2 log(1 - u) - u. The log terms at u = 0 (c = 0) and u = 1
    (c = 1) vanish. 1 - u is formed from S directly, so it keeps its digits."""
    xs = sorted(mpmath.mpf(v) for v in x)
    n = len(xs)
    us = [(v, 1 - v) if dist == 0 else (-mpmath.expm1(-v), mpmath.exp(-v)) for v in xs]
    pts = [(mpmath.mpf(0), mpmath.mpf(1)), *us, (mpmath.mpf(1), mpmath.mpf(0))]

    def anti(c, u, s):
        total = -u
        if c != 0:
            total += c * c * mpmath.log(u)
        if c != 1:
            total -= (1 - c) ** 2 * mpmath.log(s)
        return total

    area = mpmath.fsum(
        anti(mpmath.mpf(k) / n, *pts[k + 1]) - anti(mpmath.mpf(k) / n, *pts[k])
        for k in range(n + 1)
    )
    return n * area


def test_anderson_statistic_matches_the_integral_definition():
    with mpmath.workdps(60):
        for x, dist in functions._ad_grid():
            a2 = functions._mp_ad_statistic(x, dist)
            assert abs(a2 - _ad_integral(x, dist)) <= mpmath.mpf(10) ** -45 * a2, (x, dist)


def test_anderson_statistic_matches_quadrature_and_the_one_value_closed_form():
    with mpmath.workdps(30):
        for x, dist in (((0.25, 0.5, 0.875), 0.0), ((0.5, 1.5, 3.0, 4.0), 1.0)):
            xs = sorted(x)
            n = len(xs)
            us = [mpmath.mpf(v) if dist == 0 else -mpmath.expm1(-mpmath.mpf(v)) for v in xs]
            edges = [mpmath.mpf(0), *us, mpmath.mpf(1)]
            quad = n * mpmath.fsum(
                mpmath.quad(lambda u, c=c: (c - u) ** 2 / (u * (1 - u)), edges[k : k + 2])
                for k, c in ((k, mpmath.mpf(k) / n) for k in range(n + 1))
            )
            assert abs(functions._mp_ad_statistic(x, dist) - quad) < mpmath.mpf(10) ** -25
        # n = 1: A^2 = -1 - log F(x) - log S(x).
        a2 = functions._mp_ad_statistic((30.0,), 1.0)
        assert abs(a2 - (-1 - mpmath.log(-mpmath.expm1(-30)) + 30)) < mpmath.mpf(10) ** -25


def test_anderson_pvalue_is_the_published_formula():
    # Hand-typed from D'Agostino and Stephens (1986, Table 4.9), one z per branch.
    cases = {
        0.1: 1 - math.exp(-13.436 + 101.14 * 0.1 - 223.73 * 0.01),
        0.25: 1 - math.exp(-8.318 + 42.796 * 0.25 - 59.938 * 0.0625),
        0.5: math.exp(0.9177 - 4.279 * 0.5 - 1.38 * 0.25),
        2.0: math.exp(1.2937 - 5.709 * 2.0 + 0.0186 * 4.0),
    }
    with mpmath.workdps(50):
        for z, p in cases.items():
            assert abs(functions._mp_ad_pvalue(mpmath.mpf(z)) - p) <= 1e-14 * p
        # Each branch starts at its boundary.
        for low, below in (("0.6", "0.34"), ("0.34", "0.2"), ("0.2", "0")):
            assert functions._ad_branch(mpmath.mpf(low))[0] == low
            assert functions._ad_branch(mpmath.mpf(low) - mpmath.eps)[0] == below
        # Smallest at z = 5.709 / (2 0.0186) = 153.47; above z = 306.71 it exceeds 1.
        p = functions._mp_ad_pvalue
        assert p(mpmath.mpf(153)) > p(mpmath.mpf("153.47")) < p(mpmath.mpf(154))
        assert p(mpmath.mpf("306.70")) < 1 < p(mpmath.mpf("306.72"))
        # z = A^2 (1 + 0.75 / n + 2.25 / n^2).
        assert functions._ad_z(mpmath.mpf(1), 2) == mpmath.mpf("1.9375")


def test_anderson_grid_stays_away_from_branch_boundaries():
    with mpmath.workdps(40):
        gaps = [
            abs(functions._ad_z(functions._mp_ad_statistic(x, d), len(x)) - b)
            for x, d in functions._ad_grid()
            for b in (mpmath.mpf("0.2"), mpmath.mpf("0.34"), mpmath.mpf("0.6"))
        ]
    assert min(gaps) > 0.024


def test_anderson_rounding_bound_matches_the_tolerance_reason():
    worst, point = max((functions.anderson_rounding_bound(*p), p) for p in functions._ad_grid())
    assert 2.8e-12 < worst <= functions.ANDERSON.tolerance
    assert point == (functions._ks_spread_sample(100), 0.0)


_POISSON_K_GRID = set(functions.POISSON_PMF.grid())


def test_poisson_grids_have_the_described_shape():
    assert len(_POISSON_K_GRID) == 525
    for lam, k in _POISSON_K_GRID:
        assert lam > 0 and k == math.floor(k) and 0 <= k <= 1e18
    for spec in (functions.POISSON_LOGPMF, functions.POISSON_CDF, functions.POISSON_SF):
        assert set(spec.grid()) == _POISSON_K_GRID
    ppf = functions.POISSON_PPF.grid()
    assert len(ppf) == 540
    assert all(0 <= p <= 1 for _, p in ppf)


def test_poisson_ppf_at_one_is_a_tagged_pole():
    # +inf at p = 1 for every rate (20 points); never evaluated.
    poles = [pt for pt in functions.POISSON_PPF.grid() if functions._poisson_ppf_tags(*pt)]
    assert len(poles) == 20 and all(p == 1.0 for _, p in poles)
    assert functions._poisson_ppf_tags(3.0, 1 - 1e-15) == []
    with pytest.raises(ValueError):
        functions._mp_poisson_ppf(*mp(3.0, 1.0))


@pytest.mark.parametrize(
    ("lam", "k"),
    [(1e-300, 1.0), (1e-300, 3.0), (1e-3, 2.0), (0.5, 10.0), (2.5, 2.0), (20.0, 50.0),
     (100.0, 170.0), (100.0, 171.0), (500.0, 171.0), (500.0, 477.0), (1e3, 1e3)],
)  # fmt: skip
def test_poisson_pmf_matches_the_product_formula(lam, k):
    # lambda^k e^-lambda / k! with an exact integer factorial: no log or gamma function.
    assert (lam, k) in _POISSON_K_GRID
    with mpmath.workdps(60):
        lam_mp = mpmath.mpf(lam)
        direct = lam_mp ** int(k) * mpmath.exp(-lam_mp) / math.factorial(int(k))
        assert close(functions._mp_poisson_pmf(*mp(lam, k)), direct)
        assert close(functions._mp_poisson_logpmf(*mp(lam, k)), mpmath.log(direct))


@pytest.mark.parametrize(
    ("lam", "k"),
    [(1e4, 1e4), (1e4, 1.3e4), (1e5, 99683.0), (1e6, 1e6), (1e8, 1e8), (1e8, 99990000.0)],
)
def test_poisson_pmf_matches_the_difference_of_cdf_values(lam, k):
    # pmf(k) = F(k) - F(k - 1) = Q(k + 1, lambda) - Q(k, lambda) (DLMF 8.8.1, 8.4.10),
    # or S(k - 1) - S(k) = P(k, lambda) - P(k + 1, lambda) above the mean (where F is
    # near 1), here from mpmath.gammainc itself (the cdf route uses series and
    # continued fractions for large shapes); 30 extra digits cover the cancellation.
    assert (lam, k) in _POISSON_K_GRID
    with mpmath.workdps(80):
        lam_mp, k_mp = mp(lam, k)
        if k <= lam:
            upper = mpmath.gammainc(k_mp + 1, lam_mp, mpmath.inf, regularized=True)
            diff = upper - mpmath.gammainc(k_mp, lam_mp, mpmath.inf, regularized=True)
        else:
            lower = mpmath.gammainc(k_mp, 0, lam_mp, regularized=True)
            diff = lower - mpmath.gammainc(k_mp + 1, 0, lam_mp, regularized=True)
    with mpmath.workdps(50):
        assert close(functions._mp_poisson_pmf(lam_mp, k_mp), diff, digits=30)


def test_poisson_logpmf_at_zero_is_minus_lambda():
    for lam in functions._POISSON_LAMBDA:
        assert (lam, 0.0) in _POISSON_K_GRID
        assert functions._mp_poisson_logpmf(*mp(lam, 0.0)) == -mpmath.mpf(lam)


@pytest.mark.parametrize(
    ("lam", "k"),
    [(1.0, 171.0), (1e-3, 5.0), (2.5, 3.0), (20.0, 50.0), (500.0, 477.0), (500.0, 567.0),
     (1e3, 905.0), (1e4, 7000.0), (1e4, 9000.0)],
)  # fmt: skip
def test_poisson_cdf_and_sf_match_the_finite_sum(lam, k):
    # F(k) = e^-lambda sum_(j <= k) lambda^j / j! (DLMF 8.4.10); S(k) is the sum over
    # j > k (100 terms past where they fall below 1e-60 of the sum), never 1 - F.
    assert (lam, k) in _POISSON_K_GRID
    with mpmath.workdps(60):
        lam_mp = mpmath.mpf(lam)
        term = mpmath.exp(-lam_mp)
        lower = term
        for j in range(1, int(k) + 1):
            term = term * lam_mp / j
            lower += term
        upper = mpmath.mpf(0)
        j = int(k)
        while True:
            j += 1
            term = term * lam_mp / j
            upper += term
            if j > lam and term < upper * mpmath.mpf(10) ** -60:
                break
        assert close(functions._mp_poisson_cdf(*mp(lam, k)), lower, digits=35)
        assert close(functions._mp_poisson_sf(*mp(lam, k)), upper, digits=35)


@pytest.mark.parametrize(
    ("lam", "p", "quantile"),
    [(0.5, 0.25, 0), (2.5, 0.99, 7), (500.0, 1 - 1e-15, 688), (1e3, 5e-324, 71),
     (1e4, 5e-324, 6409), (1e5, 1 - 1e-15, 102522), (1e8, 5e-324, 99615572),
     (1e8, 1 - 1e-15, 100079425)],
)  # fmt: skip
def test_poisson_ppf_bracket_matches_the_gamma_routes(lam, p, quantile):
    # The walk adds pmf terms; here both tail values on either side of the
    # quantile come straight from the cdf / sf routes, and they must enclose q.
    assert (lam, p) in set(functions.POISSON_PPF.grid())
    with mpmath.workdps(50):
        lam_mp, p_mp = mp(lam, p)
        k, q, here, before = functions.poisson_ppf_bracket(lam_mp, p_mp)
        assert k == quantile
        if p <= 0.5:
            assert q == p_mp
            assert close(here, functions._mp_poisson_cdf(lam_mp, mpmath.mpf(k)), digits=35)
            if k > 0:
                assert close(
                    before, functions._mp_poisson_cdf(lam_mp, mpmath.mpf(k - 1)), digits=35
                )
            assert before < q <= here
        else:
            assert q == 1 - p_mp
            assert close(here, functions._mp_poisson_sf(lam_mp, mpmath.mpf(k)), digits=35)
            assert close(before, functions._mp_poisson_sf(lam_mp, mpmath.mpf(k - 1)), digits=35)
            assert here <= q < before
        assert functions._mp_poisson_ppf(lam_mp, p_mp) == quantile


def test_poisson_ppf_refuses_a_point_on_a_step():
    # p = F(2) for lambda = 1, rounded to a double: within 1e-16 of a step.
    with mpmath.workdps(50):
        lam = mpmath.mpf(1)
        p = float(functions._mp_poisson_cdf(lam, mpmath.mpf(2)))
        with pytest.raises(ArithmeticError):
            functions._mp_poisson_ppf(lam, mpmath.mpf(p))
        assert functions._mp_poisson_ppf(lam, mpmath.mpf(0)) == 0


def test_poisson_pmf_log_magnitude_matches_the_tolerance_reason():
    # At every grid point with a normal pmf, |log pmf| <= 708.4, so exponentiating
    # a correctly rounded log pmf costs at most 708.4 2^-53 = 7.9e-14.
    worst = 0.0
    with mpmath.workdps(30):
        for lam, k in _POISSON_K_GRID:
            log_pmf = functions._mp_poisson_logpmf(*mp(lam, k))
            if log_pmf >= mpmath.log(mpmath.mpf(2.2250738585072014e-308)):
                worst = max(worst, float(-log_pmf))
    assert 700 < worst <= 708.4
    assert 708.4 * 2.0**-53 < 7.9e-14 < functions.POISSON_PMF.tolerance


_BINOM_K_GRID = set(functions.BINOM_PMF.grid())
_BINOM_PPF_GRID = functions.BINOM_PPF.grid()


def test_binom_grids_have_the_described_shape():
    assert len(_BINOM_K_GRID) == 1222
    for n, p, k in _BINOM_K_GRID:
        assert n == math.floor(n) and 0 <= p <= 1 and k == math.floor(k) and 0 <= k <= n
    for spec in (functions.BINOM_LOGPMF, functions.BINOM_CDF, functions.BINOM_SF):
        assert set(spec.grid()) == _BINOM_K_GRID
    # 8 x 8 x 27 points, 15 of them on a step of the cdf (left out).
    assert len(_BINOM_PPF_GRID) == 8 * 8 * 27 - 15 == 1713
    assert all(0 <= q <= 1 for _, _, q in _BINOM_PPF_GRID)


def test_binom_logpmf_poles_are_tagged_by_rule():
    assert functions._binom_logpmf_tags(5.0, 0.0, 1.0) == [POLE]
    assert functions._binom_logpmf_tags(5.0, 1.0, 4.0) == [POLE]
    assert functions._binom_logpmf_tags(5.0, 0.0, 0.0) == []
    assert functions._binom_logpmf_tags(5.0, 1.0, 5.0) == []
    assert functions._binom_logpmf_tags(5.0, 1e-300, 1.0) == []
    poles = {pt for pt in _BINOM_K_GRID if functions._binom_logpmf_tags(*pt)}
    assert len(poles) == 166
    with pytest.raises(ValueError):
        functions._mp_binom_logpmf(*mp(5.0, 0.0, 1.0))


@pytest.mark.parametrize(
    ("n", "p", "k"),
    [(1.0, 0.0, 0.0), (5.0, 1.0, 5.0), (5.0, 1.0, 4.0), (5.0, 1e-300, 1.0), (20.0, 0.1, 3.0),
     (100.0, 0.5, 50.0), (170.0, 0.999, 169.0), (171.0, 0.9, 2.0), (1e3, 1e-3, 1.0),
     (1e3, 1e-20, 2.0), (1e3, 1 - 1e-10, 999.0)],
)  # fmt: skip
def test_binom_pmf_matches_the_product_formula(n, p, k):
    # C(n, k) p^k (1 - p)^(n - k) with an exact integer binomial coefficient and
    # 1 - p exact: no log or gamma function.
    assert (n, p, k) in _BINOM_K_GRID
    with mpmath.workdps(60):
        p_mp = mpmath.mpf(p)
        q_mp = mpmath.fsub(1, p_mp, exact=True)
        direct = math.comb(int(n), int(k)) * p_mp ** int(k) * q_mp ** int(n - k)
        assert close(functions._mp_binom_pmf(*mp(n, p, k)), direct)
        if direct > 0:
            assert close(functions._mp_binom_logpmf(*mp(n, p, k)), mpmath.log(direct))


@pytest.mark.parametrize(
    ("n", "p", "k"),
    [(20.0, 0.5, 10.0), (100.0, 0.1, 3.0), (1e3, 0.5, 515.0), (1e3, 0.9, 900.0),
     (1e4, 0.001, 10.0), (1e4, 0.5, 5000.0)],
)  # fmt: skip
def test_binom_pmf_matches_the_difference_of_tail_values(n, p, k):
    # pmf(k) = S(k - 1) - S(k) = I_p(k, n - k + 1) - I_p(k + 1, n - k) (A&S 26.5.24),
    # here from mpmath.betainc itself (the tail routes use the continued fraction);
    # 30 extra digits cover the cancellation.
    assert (n, p, k) in _BINOM_K_GRID
    with mpmath.workdps(80):
        n_mp, p_mp, k_mp = mp(n, p, k)
        upper = mpmath.betainc(k_mp, n_mp - k_mp + 1, 0, p_mp, regularized=True)
        diff = upper - mpmath.betainc(k_mp + 1, n_mp - k_mp, 0, p_mp, regularized=True)
    with mpmath.workdps(50):
        assert close(functions._mp_binom_pmf(n_mp, p_mp, k_mp), diff, digits=30)


def test_binom_logpmf_at_the_ends_is_n_log_of_one_side():
    # log pmf(0) = n log(1 - p) and log pmf(n) = n log(p): near 0 for tiny p (at k = 0)
    # and for p next to 1 (at k = n); log1p from the exact double p.
    with mpmath.workdps(50):
        for n, p, k in _BINOM_K_GRID:
            if 0 < p < 1 and k in (0, n):
                n_mp, p_mp = mp(n, p)
                expected = n_mp * (mpmath.log1p(-p_mp) if k == 0 else mpmath.log(p_mp))
                assert close(functions._mp_binom_logpmf(*mp(n, p, k)), expected)
        # About -1e-12 (n log1p(-p) = -n p (1 + p / 2 + ...)), the value statrs rounds
        # to 0 (1 - 1e-20 is 1 as a double).
        tiny = functions._mp_binom_logpmf(*mp(1e8, 1e-20, 0.0))
        assert close(tiny, mpmath.mpf(-1e8) * mpmath.mpf(1e-20), digits=19)


@pytest.mark.parametrize(
    ("n", "p", "k"),
    [(5.0, 0.5, 2.0), (20.0, 1e-3, 1.0), (100.0, 0.1, 10.0), (171.0, 0.9, 149.0),
     (1e3, 1e-10, 0.0), (1e3, 0.5, 452.0), (1e3, 0.999, 998.0), (1e3, 1 - 1e-10, 999.0)],
)  # fmt: skip
def test_binom_cdf_and_sf_match_the_finite_sum(n, p, k):
    # F(k) = sum_(j <= k) C(n, j) p^j (1 - p)^(n - j) and S(k) = the sum over j > k,
    # never 1 - F; exact binomial coefficients, 1 - p exact.
    assert (n, p, k) in _BINOM_K_GRID
    with mpmath.workdps(60):
        p_mp = mpmath.mpf(p)
        q_mp = mpmath.fsub(1, p_mp, exact=True)
        terms = [math.comb(int(n), j) * p_mp**j * q_mp ** (int(n) - j) for j in range(int(n) + 1)]
        lower, upper = mpmath.fsum(terms[: int(k) + 1]), mpmath.fsum(terms[int(k) + 1 :])
        assert close(functions._mp_binom_cdf(*mp(n, p, k)), lower, digits=35)
        assert close(functions._mp_binom_sf(*mp(n, p, k)), upper, digits=35)


def test_binom_cdf_and_sf_at_the_ends_of_the_support():
    with mpmath.workdps(50):
        for n, p, k in _BINOM_K_GRID:
            n_mp, p_mp, k_mp = mp(n, p, k)
            cdf, sf = (
                functions._mp_binom_cdf(n_mp, p_mp, k_mp),
                functions._mp_binom_sf(n_mp, p_mp, k_mp),
            )
            if k == n or p == 0:
                assert (cdf, sf) == (1, 0)
            elif p == 1:
                assert (cdf, sf) == (0, 1)
            if k == 0 and 0 < p < 1 and n <= 1e3:
                assert close(cdf, (1 - p_mp) ** int(n), digits=35)


@pytest.mark.parametrize(
    ("n", "p", "level", "quantile"),
    [(5.0, 0.1, 0.99, 2), (20.0, 0.5, 0.25, 8), (171.0, 0.9, 5e-324, 0), (1e3, 0.001, 0.999, 5),
     (1e4, 0.5, 1 - 1e-15, 5397), (1e6, 0.001, 5e-324, 72), (1e6, 0.5, 0.5, 500000),
     (1e8, 0.5, 0.25, 49996628), (1e8, 0.1, 1 - 1e-15, 10023833)],
)  # fmt: skip
def test_binom_ppf_bracket_matches_the_beta_routes(n, p, level, quantile):
    # The walk adds pmf terms; here both tail values on either side of the quantile
    # come straight from the cdf / sf routes, and they must enclose t.
    assert (n, p, level) in set(_BINOM_PPF_GRID)
    with mpmath.workdps(50):
        n_mp, p_mp, level_mp = mp(n, p, level)
        k, t, here, before = functions.binom_ppf_bracket(n_mp, p_mp, level_mp)
        assert k == quantile
        if level <= 0.5:
            assert t == level_mp
            assert close(here, functions._mp_binom_cdf(n_mp, p_mp, mpmath.mpf(k)), digits=35)
            if k > 0:
                assert close(
                    before, functions._mp_binom_cdf(n_mp, p_mp, mpmath.mpf(k - 1)), digits=35
                )
            assert before < t <= here
        else:
            assert t == 1 - level_mp
            assert close(here, functions._mp_binom_sf(n_mp, p_mp, mpmath.mpf(k)), digits=35)
            assert close(before, functions._mp_binom_sf(n_mp, p_mp, mpmath.mpf(k - 1)), digits=35)
            assert here <= t < before
        assert functions._mp_binom_ppf(n_mp, p_mp, level_mp) == quantile


def test_binom_ppf_at_the_degenerate_points():
    with mpmath.workdps(50):
        for n, p, level in _BINOM_PPF_GRID:
            n_mp, p_mp, level_mp = mp(n, p, level)
            if level == 0 or p == 0:
                assert functions._mp_binom_ppf(n_mp, p_mp, level_mp) == 0
            elif level == 1 or p == 1:
                assert functions._mp_binom_ppf(n_mp, p_mp, level_mp) == n


def test_binom_ppf_leaves_out_the_points_on_a_step():
    # F(0) = 1/2 for n = 1, p = 1/2: the level 1/2 is a step, refused and left out.
    with mpmath.workdps(30):
        assert functions.binom_ppf_on_step(1.0, 0.5, 0.5)
        with pytest.raises(ArithmeticError):
            functions._mp_binom_ppf(*mp(1.0, 0.5, 0.5))
        assert not functions.binom_ppf_on_step(1.0, 0.5, 0.4)
        assert not functions.binom_ppf_on_step(1.0, 0.0, 0.5)
    assert (1.0, 0.5, 0.5) not in set(_BINOM_PPF_GRID)


def test_binom_pmf_log_magnitude_matches_the_tolerance_reason():
    # At every grid point with a normal pmf, |log pmf| <= 708.4, so exponentiating
    # a correctly rounded log pmf costs at most 708.4 2^-53 = 7.9e-14.
    worst = 0.0
    with mpmath.workdps(30):
        for n, p, k in _BINOM_K_GRID:
            if functions._binom_logpmf_tags(n, p, k):
                continue
            log_pmf = functions._mp_binom_logpmf(*mp(n, p, k))
            if log_pmf >= mpmath.log(mpmath.mpf(2.2250738585072014e-308)):
                worst = max(worst, float(-log_pmf))
    assert 600 < worst <= 708.4
    assert 708.4 * 2.0**-53 < 7.9e-14 < functions.BINOM_PMF.tolerance


_GEOM_K_GRID = set(functions.GEOM_PMF.grid())
_GEOM_PPF_GRID = functions.GEOM_PPF.grid()


def test_geom_grids_have_the_described_shape():
    assert len(_GEOM_K_GRID) == 436
    for p, k in _GEOM_K_GRID:
        assert 0 < p <= 1 and k == math.floor(k) and 0 <= k <= 1e18
    for spec in (functions.GEOM_LOGPMF, functions.GEOM_CDF, functions.GEOM_SF):
        assert set(spec.grid()) == _GEOM_K_GRID
    # 16 x 27 points, 121 of them within the margin of a step (left out): every p
    # keeps q = 0, 5e-324 and q = 1, and p = 1 keeps every q.
    assert len(_GEOM_PPF_GRID) == 311
    assert all(0 <= q <= 1 for _, q in _GEOM_PPF_GRID)
    for p in functions._GEOM_P:
        assert {(p, 0.0), (p, 5e-324), (p, 1.0)} <= set(_GEOM_PPF_GRID)
    assert sum(1 for p, _ in _GEOM_PPF_GRID if p == 1.0) == 27


def test_geom_poles_are_tagged_by_rule():
    assert functions._geom_logpmf_tags(0.5, 0.0) == [POLE]
    assert functions._geom_logpmf_tags(1.0, 2.0) == [POLE]
    assert functions._geom_logpmf_tags(1.0, 1.0) == []
    assert functions._geom_logpmf_tags(1e-300, 1e18) == []
    poles = {pt for pt in _GEOM_K_GRID if functions._geom_logpmf_tags(*pt)}
    # k = 0 for each of the 16 p, and the 24 counts above 1 for p = 1.
    assert len(poles) == 16 + 24
    with pytest.raises(ValueError):
        functions._mp_geom_logpmf(*mp(1.0, 2.0))
    assert functions._geom_ppf_tags(0.5, 1.0) == [POLE]
    assert functions._geom_ppf_tags(1.0, 1.0) == []
    assert functions._geom_ppf_tags(0.5, 1 - 1e-15) == []
    with pytest.raises(ValueError):
        functions._mp_geom_ppf(*mp(0.5, 1.0))


@pytest.mark.parametrize(
    ("p", "k"),
    [(0.5, 1.0), (0.5, 10.0), (0.1, 50.0), (0.25, 3.0), (1e-3, 1e3), (0.99, 20.0),
     (1 - 1e-10, 2.0), (1e-17, 3.0), (1e-300, 5.0), (1.0, 1.0), (1.0, 3.0), (0.5, 0.0)],
)  # fmt: skip
def test_geom_pmf_matches_the_product_formula(p, k):
    # p (1 - p)^(k - 1) by repeated multiplication with 1 - p exact: no log or exp.
    assert (p, k) in _GEOM_K_GRID
    with mpmath.workdps(60):
        p_mp = mpmath.mpf(p)
        q_mp = mpmath.fsub(1, p_mp, exact=True)
        direct = p_mp * q_mp ** int(k - 1) if k >= 1 else mpmath.mpf(0)
        assert close(functions._mp_geom_pmf(*mp(p, k)), direct)
        if direct > 0:
            assert close(functions._mp_geom_logpmf(*mp(p, k)), mpmath.log(direct))
        sf = q_mp ** int(k)
        assert close(functions._mp_geom_sf(*mp(p, k)), sf)
    if k >= 1:
        # 1 - (1 - p)^k with enough digits that the subtraction keeps 40 (p >= 1e-300).
        with mpmath.workdps(400):
            cdf = 1 - mpmath.fsub(1, mpmath.mpf(p), exact=True) ** int(k)
        with mpmath.workdps(60):
            assert close(functions._mp_geom_cdf(*mp(p, k)), cdf)


@pytest.mark.parametrize(
    ("p", "k"),
    [(1e-17, 1e18), (1e-20, 1e15), (1e-10, 2.0**31), (1e-5, 2.0**32 + 1), (0.01, 1e5),
     (0.5, 1e3), (1e-300, 1e18)],
)  # fmt: skip
def test_geom_pmf_matches_the_binomial_series_of_the_log(p, k):
    # log(1 - p) = -sum p^j / j: an independent route for the power at large k
    # (no mpmath.log1p); the series converges fast for p <= 1/2.
    assert (p, k) in _GEOM_K_GRID
    with mpmath.workdps(80):
        p_mp, k_mp = mp(p, k)
        log_q = -mpmath.nsum(lambda j: p_mp**j / j, [1, mpmath.inf])
        direct_log = (k_mp - 1) * log_q + mpmath.log(p_mp)
    with mpmath.workdps(50):
        assert close(functions._mp_geom_logpmf(p_mp, k_mp), direct_log, digits=35)
        assert close(functions._mp_geom_pmf(p_mp, k_mp), mpmath.exp(direct_log), digits=35)
        assert close(functions._mp_geom_sf(p_mp, k_mp), mpmath.exp(k_mp * log_q), digits=35)


def test_geom_pmf_is_the_difference_of_tail_values():
    # pmf(k) = S(k - 1) - S(k), with 30 extra digits for the cancellation.
    with mpmath.workdps(80):
        for p, k in [(0.5, 3.0), (0.1, 10.0), (1e-3, 1e3), (0.99, 2.0), (1e-10, 100.0)]:
            p_mp, k_mp = mp(p, k)
            diff = functions._mp_geom_sf(p_mp, k_mp - 1) - functions._mp_geom_sf(p_mp, k_mp)
            with mpmath.workdps(50):
                assert close(functions._mp_geom_pmf(p_mp, k_mp), diff, digits=35)


def test_geom_cdf_and_sf_at_the_ends():
    with mpmath.workdps(50):
        for p, k in _GEOM_K_GRID:
            cdf, sf = functions._mp_geom_cdf(*mp(p, k)), functions._mp_geom_sf(*mp(p, k))
            if k == 0:
                assert (cdf, sf) == (0, 1)
            elif p == 1:
                assert (cdf, sf) == (1, 0)
        # About 1e-14 (k p for tiny p), where 1 - (1 - p)^k in doubles is 0.
        tiny = functions._mp_geom_cdf(*mp(1e-17, 1e3))
        assert close(tiny, mpmath.mpf(1e3) * mpmath.mpf(1e-17), digits=13)


@pytest.mark.parametrize(
    ("p", "level", "quantile"),
    [(0.5, 0.25, 1), (0.5, 0.6, 2), (0.1, 0.5 + 1e-10, 7), (0.1, 1 - 1e-15, 328),
     (1e-3, 5e-324, 1), (1e-3, 0.01, 11), (1e-5, 0.999, 690773), (1e-10, 1e-5, 100001),
     (1 - 1e-10, 1 - 1e-15, 2), (0.25, 0.75, 5)],
)  # fmt: skip
def test_geom_ppf_bracket_matches_the_tail_routes(p, level, quantile):
    assert (p, level) in set(_GEOM_PPF_GRID)
    with mpmath.workdps(50):
        p_mp, level_mp = mp(p, level)
        k, t, here, before = functions.geom_ppf_bracket(p_mp, level_mp)
        assert k == quantile
        if level <= 0.5:
            assert t == level_mp and before < t <= here
        else:
            assert t == 1 - level_mp and here <= t < before
        # Independently: the smallest k >= 1 whose cdf reaches the level, by
        # checking k and k - 1 with the product formula.
        q_mp = mpmath.fsub(1, p_mp, exact=True)
        assert 1 - q_mp**k >= level_mp
        assert k == 1 or 1 - q_mp ** (k - 1) < level_mp
        assert functions._mp_geom_ppf(p_mp, level_mp) == quantile


def test_geom_ppf_degenerate_points_and_steps():
    with mpmath.workdps(30):
        for p, level in _GEOM_PPF_GRID:
            if level == 0 or p == 1:
                assert functions._mp_geom_ppf(*mp(p, level)) == 1
        # F(1) = 1/2 for p = 1/2: the level 1/2 is a step, refused and left out.
        assert functions.geom_ppf_on_step(0.5, 0.5)
        with pytest.raises(ArithmeticError):
            functions._mp_geom_ppf(*mp(0.5, 0.5))
        assert (0.5, 0.5) not in set(_GEOM_PPF_GRID)
        # Small p near the median: each step moves the cdf by about p.
        assert functions.geom_ppf_on_step(1e-10, 0.5)
        assert not functions.geom_ppf_on_step(1e-10, 1e-5)


def test_geom_ppf_margin_matches_the_tolerance_reason():
    # Every kept x = log1p(-q) / log1p(-p) is at least 3.5e-9 x from a whole
    # number, far more than the few ulps of a closed form in doubles.
    worst = mpmath.mpf(1)
    with mpmath.workdps(40):
        for p, level in _GEOM_PPF_GRID:
            if level in (0.0, 1.0) or p == 1:
                continue
            x = mpmath.log1p(-mpmath.mpf(level)) / mpmath.log1p(-mpmath.mpf(p))
            gap = 1 - x if x < 1 else min(x - mpmath.floor(x), mpmath.ceil(x) - x)
            worst = min(worst, gap / x)
    assert 3.5e-9 < worst < 4e-9


def test_geom_log_magnitudes_match_the_tolerance_reasons():
    # At every normal pmf and sf, |log pmf| and |k log1p(-p)| are at most 708.4,
    # so exponentiating them correctly rounded costs at most 7.9e-14.
    smallest = mpmath.log(mpmath.mpf(2.2250738585072014e-308))
    worst_pmf = worst_sf = 0.0
    with mpmath.workdps(30):
        for p, k in _GEOM_K_GRID:
            if not functions._geom_logpmf_tags(p, k):
                log_pmf = functions._mp_geom_logpmf(*mp(p, k))
                if log_pmf >= smallest:
                    worst_pmf = max(worst_pmf, float(-log_pmf))
            log_sf = functions._mp_geom_log_tail(*mp(p, k))
            if log_sf >= smallest:
                worst_sf = max(worst_sf, float(-log_sf))
    assert 700 < worst_pmf <= 708.4 and 700 < worst_sf <= 708.4
    assert 708.4 * 2.0**-53 < 7.9e-14 < functions.GEOM_PMF.tolerance == functions.GEOM_SF.tolerance


_NBINOM_K_GRID = set(functions.NBINOM_PMF.grid())
_NBINOM_PPF_GRID = functions.NBINOM_PPF.grid()


def _nbinom_terms(r, p_mp, count):
    """pmf(0), ..., pmf(count - 1) by the ratio pmf(j + 1) / pmf(j) = (r + j) (1 - p) /
    (j + 1) from pmf(0) = p^r, with 1 - p exact: no log or gamma function."""
    r_mp, q_mp = mpmath.mpf(r), mpmath.fsub(1, p_mp, exact=True)
    terms = [p_mp**r_mp]
    for j in range(count - 1):
        terms.append(terms[-1] * (r_mp + j) * q_mp / (j + 1))
    return terms


def test_nbinom_grids_have_the_described_shape():
    assert len(_NBINOM_K_GRID) == 1772
    for r, p, k in _NBINOM_K_GRID:
        assert r > 0 and 0 < p <= 1 and k == math.floor(k) and 0 <= k <= 1e18
    for spec in (functions.NBINOM_LOGPMF, functions.NBINOM_CDF, functions.NBINOM_SF):
        assert set(spec.grid()) == _NBINOM_K_GRID
    # 6 x 8 x 27 points, 130 of them within the margin of a step (left out).
    assert len(_NBINOM_PPF_GRID) == 6 * 8 * 27 - 130 == 1166
    assert all(0 <= q <= 1 for _, _, q in _NBINOM_PPF_GRID)


def test_nbinom_poles_are_tagged_by_rule():
    assert functions._nbinom_logpmf_tags(2.5, 1.0, 1.0) == [POLE]
    assert functions._nbinom_logpmf_tags(2.5, 1.0, 0.0) == []
    assert functions._nbinom_logpmf_tags(2.5, 1 - 1e-10, 1.0) == []
    assert sum(bool(functions._nbinom_logpmf_tags(*pt)) for pt in _NBINOM_K_GRID) == 140
    with pytest.raises(ValueError):
        functions._mp_nbinom_logpmf(*mp(2.5, 1.0, 1.0))
    assert functions._nbinom_ppf_tags(10.0, 0.5, 1.0) == [POLE]
    assert functions._nbinom_ppf_tags(10.0, 1.0, 1.0) == []
    assert functions._nbinom_ppf_tags(10.0, 0.5, 1 - 1e-15) == []
    # q = 1 at each of the 6 r and 7 p < 1: the quantile is +inf.
    assert sum(bool(functions._nbinom_ppf_tags(*pt)) for pt in _NBINOM_PPF_GRID) == 42
    with pytest.raises(ValueError):
        functions._mp_nbinom_ppf(*mp(10.0, 0.5, 1.0))


@pytest.mark.parametrize(
    ("r", "p", "k"),
    [(1.0, 0.5, 0.0), (1.0, 0.1, 10.0), (10.0, 0.5, 3.0), (10.0, 1e-3, 100.0),
     (100.0, 0.9, 5.0), (1e3, 0.999, 1.0), (1e4, 1e-10, 1e3), (1.0, 1 - 1e-10, 2.0),
     (100.0, 1e-300, 50.0), (10.0, 1.0, 0.0), (10.0, 1.0, 3.0)],
)  # fmt: skip
def test_nbinom_pmf_matches_the_product_formula(r, p, k):
    # C(r + k - 1, k) p^r (1 - p)^k for whole r, with an exact integer binomial
    # coefficient and 1 - p exact.
    assert (r, p, k) in _NBINOM_K_GRID
    with mpmath.workdps(60):
        p_mp = mpmath.mpf(p)
        q_mp = mpmath.fsub(1, p_mp, exact=True)
        direct = math.comb(int(r + k - 1), int(k)) * p_mp ** int(r) * q_mp ** int(k)
        assert close(functions._mp_nbinom_pmf(*mp(r, p, k)), direct)
        if direct > 0:
            assert close(functions._mp_nbinom_logpmf(*mp(r, p, k)), mpmath.log(direct))


@pytest.mark.parametrize(
    ("r", "p", "k"),
    [(0.01, 0.9, 3.0), (0.5, 0.5, 10.0), (2.5, 0.1, 50.0), (2.5, 0.999, 0.0), (0.5, 1e-17, 100.0)],
)  # fmt: skip
def test_nbinom_pmf_with_fractional_r_matches_the_ratio_product(r, p, k):
    # Gamma(r + k) / (Gamma(r) k!) is the product of (r + j) / (j + 1) for j < k.
    assert (r, p, k) in _NBINOM_K_GRID
    with mpmath.workdps(60):
        direct = _nbinom_terms(r, mpmath.mpf(p), int(k) + 1)[-1]
        assert close(functions._mp_nbinom_pmf(*mp(r, p, k)), direct)
        assert close(functions._mp_nbinom_logpmf(*mp(r, p, k)), mpmath.log(direct))


@pytest.mark.parametrize(
    ("r", "p", "k"),
    [(0.01, 0.999, 0.0), (0.5, 0.5, 3.0), (2.5, 0.1, 50.0), (1.0, 1e-3, 100.0), (10.0, 0.9, 1.0),
     (100.0, 0.5, 100.0), (0.5, 0.1, 100.0)],
)  # fmt: skip
def test_nbinom_cdf_and_sf_match_the_finite_sum(r, p, k):
    # F(k) = the sum of pmf(j) for j <= k, from the ratio product (whole and
    # fractional r), and S(k) = 1 - F(k) at 100 digits, where nothing cancels badly
    # at these points (S(k) > 1e-40).
    assert (r, p, k) in _NBINOM_K_GRID
    with mpmath.workdps(100):
        lower = mpmath.fsum(_nbinom_terms(r, mpmath.mpf(p), int(k) + 1))
        upper = 1 - lower
    assert upper > 1e-40
    with mpmath.workdps(50):
        assert close(functions._mp_nbinom_cdf(*mp(r, p, k)), lower, digits=35)
        assert close(functions._mp_nbinom_sf(*mp(r, p, k)), upper, digits=35)


def test_nbinom_with_r_one_is_the_shifted_geometric_distribution():
    # For r = 1: pmf(k) = p (1 - p)^k, S(k) = (1 - p)^(k + 1) and F(k) = 1 - S(k),
    # formed with log1p(-p) from the exact p (no 1 - p rounding), at every grid
    # point with r = 1 and p < 1, k up to 1e18.
    with mpmath.workdps(50):
        for r, p, k in _NBINOM_K_GRID:
            if r != 1 or p == 1:
                continue
            p_mp, k_mp = mp(p, k)
            with mpmath.workdps(100):  # (k + 1) log1p(-p) reaches 2.3e19
                log_q = mpmath.log1p(-p_mp)
                log_sf = (k_mp + 1) * log_q
                log_pmf, sf, cdf = (
                    mpmath.log(p_mp) + k_mp * log_q,
                    mpmath.exp(log_sf),
                    -mpmath.expm1(log_sf),
                )
            assert close(functions._mp_nbinom_logpmf(*mp(r, p, k)), log_pmf)
            assert close(functions._mp_nbinom_sf(*mp(r, p, k)), sf, digits=35)
            assert close(functions._mp_nbinom_cdf(*mp(r, p, k)), cdf, digits=35)


def test_nbinom_at_p_one_puts_all_the_mass_at_zero():
    with mpmath.workdps(50):
        for r, p, k in _NBINOM_K_GRID:
            if p == 1:
                pmf = functions._mp_nbinom_pmf(*mp(r, p, k))
                cdf = functions._mp_nbinom_cdf(*mp(r, p, k))
                sf = functions._mp_nbinom_sf(*mp(r, p, k))
                assert (pmf, cdf, sf) == ((1 if k == 0 else 0), 1, 0)
        assert functions._mp_nbinom_logpmf(*mp(2.5, 1.0, 0.0)) == 0


@pytest.mark.parametrize(
    ("r", "p", "level", "quantile"),
    [(0.5, 0.1, 0.6, 3), (1.0, 0.5, 0.999, 9), (10.0, 1e-3, 0.25, 7717), (1e3, 0.9, 1e-20, 27),
     (1e5, 0.5, 5e-324, 83531), (1e5, 0.5, 1 - 1e-15, 103583), (0.01, 0.999, 1 - 1e-15, 4),
     (10.0, 1e-10, 1e-20, 454748627), (1e5, 0.1, 0.25, 897975)],
)  # fmt: skip
def test_nbinom_ppf_bracket_matches_the_tail_routes(r, p, level, quantile):
    # Both tail values on either side of the quantile come straight from the cdf /
    # sf routes, and they must enclose t.
    assert (r, p, level) in set(_NBINOM_PPF_GRID)
    with mpmath.workdps(50):
        r_mp, p_mp, level_mp = mp(r, p, level)
        k, t, here, before = functions.nbinom_ppf_bracket(r_mp, p_mp, level_mp)
        assert k == quantile
        if level <= 0.5:
            assert t == level_mp
            assert close(here, functions._mp_nbinom_cdf(r_mp, p_mp, mpmath.mpf(k)), digits=35)
            assert close(before, functions._mp_nbinom_cdf(r_mp, p_mp, mpmath.mpf(k - 1)), digits=35)
            assert before < t <= here
        else:
            assert t == 1 - level_mp
            assert close(here, functions._mp_nbinom_sf(r_mp, p_mp, mpmath.mpf(k)), digits=35)
            assert close(before, functions._mp_nbinom_sf(r_mp, p_mp, mpmath.mpf(k - 1)), digits=35)
            assert here <= t < before
        assert functions._mp_nbinom_ppf(r_mp, p_mp, level_mp) == quantile


def test_nbinom_ppf_with_r_one_matches_the_closed_form():
    # For r = 1 the quantile is ceil(log1p(-q) / log1p(-p)) - 1 (at least 0).
    with mpmath.workdps(50):
        for r, p, level in _NBINOM_PPF_GRID:
            if r != 1 or p == 1 or level in (0, 1):
                continue
            r_mp, p_mp, level_mp = mp(r, p, level)
            closed = max(0, int(mpmath.ceil(mpmath.log1p(-level_mp) / mpmath.log1p(-p_mp))) - 1)
            assert functions._mp_nbinom_ppf(r_mp, p_mp, level_mp) == closed


def test_nbinom_ppf_degenerate_points_and_steps():
    with mpmath.workdps(50):
        for r, p, level in _NBINOM_PPF_GRID:
            if level == 0 or p == 1:
                assert functions._mp_nbinom_ppf(*mp(r, p, level)) == 0
    # F(0) = p^r = 1/2 for r = 1, p = 1/2: the level 1/2 is a step, refused and left out.
    with mpmath.workdps(30):
        assert functions.nbinom_ppf_on_step(1.0, 0.5, 0.5)
        with pytest.raises(ArithmeticError):
            functions._mp_nbinom_ppf(*mp(1.0, 0.5, 0.5))
        assert not functions.nbinom_ppf_on_step(1.0, 0.5, 0.4)
        assert not functions.nbinom_ppf_on_step(1.0, 1.0, 0.5)
    assert (1.0, 0.5, 0.5) not in set(_NBINOM_PPF_GRID)


def test_nbinom_ppf_quantiles_are_exact_doubles():
    # The tolerance reason: every quantile of the committed data is a whole number
    # below 2^53; the largest is at r = 10, p = 1e-10, q = 1e-20.
    data = Path(__file__).resolve().parent.parent / "data" / "nbinom_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    values = [
        (float(row["mpmath"]["y"][0]), tuple(v[0] for v in row["in"].values()))
        for row in rows
        if not row.get("tags")
    ]
    assert len(values) == 1166 - 42
    assert all(y == math.floor(y) and 0 <= y < 2.0**53 for y, _ in values)
    assert max(values) == (454748627.0, (10.0, 1e-10, 1e-20))


def test_nbinom_pmf_log_magnitude_matches_the_tolerance_reason():
    # At every grid point with a normal pmf, |log pmf| <= 708.4, so exponentiating
    # a correctly rounded log pmf costs at most 708.4 2^-53 = 7.9e-14.
    smallest = mpmath.log(mpmath.mpf(2.2250738585072014e-308))
    worst = 0.0
    with mpmath.workdps(30):
        for r, p, k in _NBINOM_K_GRID:
            if functions._nbinom_logpmf_tags(r, p, k):
                continue
            log_pmf = functions._mp_nbinom_logpmf(*mp(r, p, k))
            if log_pmf >= smallest:
                worst = max(worst, float(-log_pmf))
    assert 600 < worst <= 708.4
    assert 708.4 * 2.0**-53 < 7.9e-14 < functions.NBINOM_PMF.tolerance


_HYPERGEOM_K_GRID = functions.HYPERGEOM_PMF.grid()
_HYPERGEOM_PPF_GRID = functions.HYPERGEOM_PPF.grid()


def _hypergeom_exact_pmf(big_n, big_k, n, k):
    """C(K, k) C(N - K, n - k) / C(N, n) as an exact fraction of integers (0 outside
    the support). K and n are exchanged when n > K (the same probability, as the
    symmetry test checks), so the coefficients stay small: C(999900, 500000) alone
    takes seconds."""
    big_n, big_k, n, k = (int(v) for v in (big_n, big_k, n, k))
    big_k, n = max(big_k, n), min(big_k, n)
    if not 0 <= k <= min(big_k, n) or n - k > big_n - big_k:
        return Fraction(0)
    return Fraction(math.comb(big_k, k) * math.comb(big_n - big_k, n - k), math.comb(big_n, n))


def _mp_fraction(x):
    return mpmath.mpf(x.numerator) / mpmath.mpf(x.denominator)


def test_hypergeom_grids_have_the_described_shape():
    assert len(_HYPERGEOM_K_GRID) == 382
    for big_n, big_k, n, k in _HYPERGEOM_K_GRID:
        assert big_k <= big_n and n <= big_n and k == math.floor(k) and 0 <= k <= n + 1
    for spec in (functions.HYPERGEOM_LOGPMF, functions.HYPERGEOM_CDF, functions.HYPERGEOM_SF):
        assert spec.grid() == _HYPERGEOM_K_GRID
    # 25 (N, K, n) x 27 levels, 8 of them within the margin of a step (left out).
    assert len(_HYPERGEOM_PPF_GRID) == 25 * 27 - 8 == 667
    assert all(0 <= q <= 1 for *_, q in _HYPERGEOM_PPF_GRID)


def test_hypergeom_poles_are_tagged_by_rule():
    # log pmf = log 0 outside the support lo..hi: below lo, above K, above n.
    assert functions._hypergeom_logpmf_tags(10.0, 5.0, 3.0, 3.0) == []
    assert functions._hypergeom_logpmf_tags(10.0, 5.0, 3.0, 4.0) == [POLE]
    assert functions._hypergeom_logpmf_tags(100.0, 99.0, 60.0, 58.0) == [POLE]  # lo = 59
    assert functions._hypergeom_logpmf_tags(1e4, 100.0, 9000.0, 101.0) == [POLE]  # hi = K
    assert sum(bool(functions._hypergeom_logpmf_tags(*pt)) for pt in _HYPERGEOM_K_GRID) == 80
    with pytest.raises(ValueError):
        functions._mp_hypergeom_logpmf(*mp(10.0, 5.0, 3.0, 4.0))
    assert functions.HYPERGEOM_PPF.input_tags(10.0, 5.0, 3.0, 1.0) == []


def test_hypergeom_pmf_matches_exact_integer_arithmetic():
    # Every grid point except N = 1e12 (C(1e12, 1e6) has 4e7 bits; that row is
    # checked by the symmetry and log1p tests): the exact fraction of binomial
    # coefficients, at 60 digits.
    checked = 0
    with mpmath.workdps(60):
        for pt in _HYPERGEOM_K_GRID:
            if pt[0] == 1e12:
                continue
            exact = _mp_fraction(_hypergeom_exact_pmf(*pt))
            with mpmath.workdps(50):
                assert close(functions._mp_hypergeom_pmf(*mp(*pt)), exact)
                if exact > 0:
                    assert close(functions._mp_hypergeom_logpmf(*mp(*pt)), mpmath.log(exact))
                else:
                    assert functions._mp_hypergeom_pmf(*mp(*pt)) == 0
            checked += 1
    assert checked == 382 - 13 == 369  # the 13 points at N = 1e12 left out


def test_hypergeom_pmf_is_symmetric_in_successes_and_draws():
    # pmf(k; N, K, n) = pmf(k; N, n, K): the same probability with the roles of
    # the K marked items and the n drawn ones exchanged, through other log-gamma
    # arguments (log C(n, k) + log C(N - n, K - k) - log C(N, K)). Every point in
    # the support, N = 1e12 and 1e18 included.
    with mpmath.workdps(50):
        for big_n, big_k, n, k in _HYPERGEOM_K_GRID:
            if functions._hypergeom_logpmf_tags(big_n, big_k, n, k):
                continue
            here = functions._mp_hypergeom_logpmf(*mp(big_n, big_k, n, k))
            swapped = functions._mp_hypergeom_logpmf(*mp(big_n, n, big_k, k))
            assert close(here, swapped)


def test_hypergeom_logpmf_near_zero_is_the_log1p_sum():
    # The tolerance reason: log pmf is near 0 only at k = 0 with a small mean, or
    # exactly 0 for a one-point distribution; at k = 0 it is the sum of
    # log1p(-K / (N - i)) for i < n.
    near_zero = []
    with mpmath.workdps(50):
        for big_n, big_k, n, k in _HYPERGEOM_K_GRID:
            if functions._hypergeom_logpmf_tags(big_n, big_k, n, k):
                continue
            log_pmf = functions._mp_hypergeom_logpmf(*mp(big_n, big_k, n, k))
            if abs(log_pmf) >= 0.01:
                continue
            near_zero.append((big_n, big_k, n, k))
            if log_pmf == 0:
                assert big_k in (0, big_n)
                continue
            assert k == 0
            with mpmath.workdps(80):
                total = mpmath.fsum(
                    mpmath.log1p(-mpmath.mpf(big_k) / (mpmath.mpf(big_n) - i))
                    for i in range(int(n))
                )
            assert close(log_pmf, total)
    assert sorted(near_zero) == [
        (50.0, 0.0, 10.0, 0.0), (50.0, 50.0, 10.0, 10.0), (1e9, 1000.0, 1000.0, 0.0),
        (1e18, 10.0, 100.0, 0.0), (1e18, 1000.0, 1000.0, 0.0),
    ]  # fmt: skip


def test_hypergeom_pmf_log_magnitude_matches_the_tolerance_reason():
    # At every grid point with a normal pmf, |log pmf| <= 708.4.
    smallest = mpmath.log(mpmath.mpf(2.2250738585072014e-308))
    worst = 0.0
    with mpmath.workdps(30):
        for pt in _HYPERGEOM_K_GRID:
            if functions._hypergeom_logpmf_tags(*pt):
                continue
            log_pmf = functions._mp_hypergeom_logpmf(*mp(*pt))
            if log_pmf >= smallest:
                worst = max(worst, float(-log_pmf))
    assert 700 < worst <= 708.4
    assert 708.4 * 2.0**-53 < 7.9e-14 < functions.HYPERGEOM_PMF.tolerance


def test_hypergeom_tail_error_bound_matches_the_tolerance_reason():
    # (|log first term| + 4 S) 2^-53, times sum / result where the result is 1 minus
    # the sum, at every grid point with a normal tail value: at most 2.2e-13, S <= 482.
    smallest = mpmath.mpf(2.2250738585072014e-308)
    worst, steps = 0.0, 0
    with mpmath.workdps(30):
        for pt in _HYPERGEOM_K_GRID:
            big_n, big_k, n, k = (int(v) for v in pt)
            lo, hi = functions.hypergeom_support(big_n, big_k, n)
            if not lo <= k < hi:
                continue
            down = k < functions.hypergeom_mode(big_n, big_k, n)
            terms = functions.hypergeom_tail_terms(
                big_n, big_k, n, k if down else k + 1, not down, 53
            )
            summed = mpmath.fsum(terms)
            for result in functions._hypergeom_tails(*mp(*pt)):
                if result < smallest:
                    continue
                s = len(terms) - 1
                bound = (
                    (abs(float(mpmath.log(terms[0]))) + 4 * s) * 2.0**-53 * float(summed / result)
                )
                worst, steps = max(worst, bound), max(steps, s)
    assert 2.1e-13 < worst <= 2.2e-13 and steps == 482
    assert functions.HYPERGEOM_CDF.tolerance == functions.HYPERGEOM_SF.tolerance == 1e-12


def test_hypergeom_cdf_and_sf_match_exact_sums():
    # Where the support has at most 1001 points (and N <= 1e9): F(k) and S(k) as
    # exact sums of exact pmf numerators over the common denominator C(N, n), so the
    # truncated tail sums and the 1 minus route are checked against arithmetic with no
    # rounding at all.
    rows = {}
    for big_n, big_k, n, _ in _HYPERGEOM_K_GRID:
        big_n, big_k, n = int(big_n), int(big_k), int(n)
        lo, hi = functions.hypergeom_support(big_n, big_k, n)
        if (big_n, big_k, n) in rows or hi - lo > 1000 or big_n > 10**9:
            continue
        large, small = max(big_k, n), min(big_k, n)  # exchanged as in _hypergeom_exact_pmf
        nums = [
            math.comb(large, i) * math.comb(big_n - large, small - i) for i in range(lo, hi + 1)
        ]
        den = math.comb(big_n, small)
        assert sum(nums) == den
        rows[big_n, big_k, n] = (lo, list(itertools.accumulate(nums)), den)
    checked = 0
    with mpmath.workdps(50):
        for pt in _HYPERGEOM_K_GRID:
            row = rows.get(tuple(int(v) for v in pt[:3]))
            if row is None:
                continue
            lo, prefix, den = row
            j = min(max(int(pt[3]) - lo + 1, 0), len(prefix))
            lower = prefix[j - 1] if j else 0
            upper = den - lower
            cdf = functions._mp_hypergeom_cdf(*mp(*pt))
            sf = functions._mp_hypergeom_sf(*mp(*pt))
            for got, num in ((cdf, lower), (sf, upper)):
                if num == 0:
                    assert got == 0
                else:
                    assert close(got, mpmath.mpf(num) / mpmath.mpf(den))
            checked += 1
    assert checked == 243


def test_hypergeom_tails_match_the_full_sum_without_truncation():
    # The rows the exact test leaves out (N > 1e9 or a long support) whose support
    # has at most 2001 points (the three at N = 1e18): the log route's pmf summed
    # over the whole support on each side of k, with no ratio recurrence and no
    # stopping rule.
    rows = 0
    with mpmath.workdps(50):
        for big_n, big_k, n in functions._HYPERGEOM_NKN:
            lo, hi = functions.hypergeom_support(*(int(v) for v in (big_n, big_k, n)))
            if hi - lo > 2000 or (hi - lo <= 1000 and big_n <= 1e9):
                continue
            rows += 1
            pmf = {
                i: functions._mp_hypergeom_pmf(*mp(big_n, big_k, n, i)) for i in range(lo, hi + 1)
            }
            for b_n, b_k, d, k in _HYPERGEOM_K_GRID:
                if (b_n, b_k, d) != (big_n, big_k, n) or not lo <= k < hi:
                    continue
                lower = mpmath.fsum(v for i, v in pmf.items() if i <= k)
                upper = mpmath.fsum(v for i, v in pmf.items() if i > k)
                assert close(functions._mp_hypergeom_cdf(*mp(b_n, b_k, d, k)), lower, digits=35)
                assert close(functions._mp_hypergeom_sf(*mp(b_n, b_k, d, k)), upper, digits=35)
    assert rows == 3  # the three rows at N = 1e18


def test_hypergeom_ppf_matches_exact_cdf_fractions():
    # N <= 1000: the smallest k with exact F(k) >= q (q as the exact value of its
    # double), from exact fractions with no rounding, at every non-degenerate level.
    checked = 0
    for big_n, big_k, n, level in _HYPERGEOM_PPF_GRID:
        if big_n > 1000:
            continue
        lo, hi = functions.hypergeom_support(*(int(v) for v in (big_n, big_k, n)))
        q = Fraction(level)
        total, quantile = Fraction(0), None
        for i in range(lo, hi + 1):
            total += _hypergeom_exact_pmf(big_n, big_k, n, i)
            if total >= q:
                quantile = i
                break
        assert total == 1 or quantile is not None
        with mpmath.workdps(50):
            assert functions._mp_hypergeom_ppf(*mp(big_n, big_k, n, level)) == quantile
        checked += 1
    assert checked > 250


@pytest.mark.parametrize(
    ("big_n", "big_k", "n", "level"),
    [(1e5, 3e4, 2e4, 1e-20), (1e5, 3e4, 2e4, 1 - 1e-15), (1e9, 5e8, 1e4, 0.25),
     (1e12, 1e6, 1e6, 0.999), (1e18, 1000.0, 1000.0, 0.6), (1e18, 5e17, 50.0, 1e-10)],
)  # fmt: skip
def test_hypergeom_ppf_bracket_matches_the_tail_routes(big_n, big_k, n, level):
    # Both tail values on either side of the quantile come straight from the cdf /
    # sf routes, and they enclose t.
    assert (big_n, big_k, n, level) in set(_HYPERGEOM_PPF_GRID)
    with mpmath.workdps(50):
        args = mp(big_n, big_k, n)
        level_mp = mpmath.mpf(level)
        k, t, here, before = functions.hypergeom_ppf_bracket(*args, level_mp)
        lo, hi = functions.hypergeom_support(*(int(v) for v in (big_n, big_k, n)))
        assert lo <= k <= hi
        if level <= 0.5:
            assert t == level_mp
            assert close(here, functions._mp_hypergeom_cdf(*args, mpmath.mpf(k)), digits=35)
            assert close(before, functions._mp_hypergeom_cdf(*args, mpmath.mpf(k - 1)), digits=35)
            assert before < t <= here
        else:
            assert t == 1 - level_mp
            assert close(here, functions._mp_hypergeom_sf(*args, mpmath.mpf(k)), digits=35)
            assert close(before, functions._mp_hypergeom_sf(*args, mpmath.mpf(k - 1)), digits=35)
            assert here <= t < before
        assert functions._mp_hypergeom_ppf(*args, level_mp) == k


def test_hypergeom_ppf_degenerate_points_and_steps():
    with mpmath.workdps(50):
        for big_n, big_k, n, level in _HYPERGEOM_PPF_GRID:
            lo, hi = functions.hypergeom_support(*(int(v) for v in (big_n, big_k, n)))
            value = functions._mp_hypergeom_ppf(*mp(big_n, big_k, n, level))
            if level == 0 or lo == hi:
                assert value == lo
            elif level == 1:
                assert value == hi
    # F(0) = 1/2 at N = 2, K = 1, n = 1: the level 1/2 is a step, refused and left out.
    with mpmath.workdps(30):
        assert functions.hypergeom_ppf_on_step(2.0, 1.0, 1.0, 0.5)
        with pytest.raises(ArithmeticError):
            functions._mp_hypergeom_ppf(*mp(2.0, 1.0, 1.0, 0.5))
        assert not functions.hypergeom_ppf_on_step(2.0, 1.0, 1.0, 0.4)
        assert not functions.hypergeom_ppf_on_step(50.0, 0.0, 10.0, 0.5)
    assert (2.0, 1.0, 1.0, 0.5) not in set(_HYPERGEOM_PPF_GRID)


def test_hypergeom_ppf_quantiles_are_exact_doubles():
    # The tolerance reason: every quantile of the committed data is a whole number
    # in the support, below 2^53.
    data = Path(__file__).resolve().parent.parent / "data" / "hypergeom_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    assert len(rows) == 667 and not any(row.get("tags") for row in rows)
    for row in rows:
        y = float(row["mpmath"]["y"][0])
        big_n, big_k, n, _ = (v[0] for v in row["in"].values())
        lo, hi = functions.hypergeom_support(*(int(v) for v in (big_n, big_k, n)))
        assert y == math.floor(y) and lo <= y <= hi < 2.0**53


_RANDINT_K_GRID = functions.RANDINT_PMF.grid()
_RANDINT_PPF_GRID = functions.RANDINT_PPF.grid()


def _randint_exact(a, b, k):
    """pmf, cdf and sf as exact fractions from the definition (n = b - a + 1)."""
    lo, hi, kk = int(a), int(b), int(k)
    n = hi - lo + 1
    pmf = Fraction(1, n) if lo <= kk <= hi else Fraction(0)
    below = min(max(kk - lo + 1, 0), n)  # support points <= k
    return pmf, Fraction(below, n), Fraction(n - below, n)


def test_randint_grids_have_the_described_shape():
    assert len(_RANDINT_K_GRID) == len(set(_RANDINT_K_GRID)) == 209
    for a, b, k in _RANDINT_K_GRID:
        for v in (a, b, k):
            assert v == math.floor(v) and -(2.0**63) <= v <= 2.0**63 - 1024
        assert a <= b
    for spec in (functions.RANDINT_LOGPMF, functions.RANDINT_CDF, functions.RANDINT_SF):
        assert spec.grid() == _RANDINT_K_GRID
    assert {(a, b) for a, b, _ in _RANDINT_K_GRID} == set(functions._RANDINT_AB)
    # 20 supports x 27 levels, 217 of them within the margin of a step (left
    # out): every support keeps q = 0 and q = 1, and the one-point support
    # (0, 0) keeps every level.
    assert len(_RANDINT_PPF_GRID) == 323
    for a, b in functions._RANDINT_AB:
        assert {(a, b, 0.0), (a, b, 1.0)} <= set(_RANDINT_PPF_GRID)
    assert sum(1 for a, b, _ in _RANDINT_PPF_GRID if (a, b) == (0.0, 0.0)) == 27
    # Wide supports b - a + 1 >= 2^63 (beyond i64::MAX) are on the grid.
    assert sum(1 for a, b in functions._RANDINT_AB if b - a + 1 >= 2.0**63) == 4


def test_randint_poles_are_tagged_by_rule():
    assert functions._randint_logpmf_tags(1.0, 6.0, 0.0) == [POLE]
    assert functions._randint_logpmf_tags(1.0, 6.0, 7.0) == [POLE]
    assert functions._randint_logpmf_tags(1.0, 6.0, 1.0) == []
    assert functions._randint_logpmf_tags(-(2.0**63), 2.0**63 - 1024, 0.0) == []
    poles = [pt for pt in _RANDINT_K_GRID if functions._randint_logpmf_tags(*pt)]
    assert len(poles) == 39
    assert all(not a <= k <= b for a, b, k in poles)
    with pytest.raises(ValueError):
        functions._mp_randint_logpmf(*mp(1.0, 6.0, 7.0))
    with pytest.raises(ValueError):
        functions._randint_ints(mpmath.mpf(0.5), mpmath.mpf(1))


def test_randint_routes_match_exact_fractions():
    # Every grid point against the definition in exact rational arithmetic,
    # and cdf + sf = 1, pmf(k) = F(k) - F(k - 1) in the same arithmetic.
    with mpmath.workdps(60):
        for a, b, k in _RANDINT_K_GRID:
            pmf, cdf, sf = _randint_exact(a, b, k)
            assert cdf + sf == 1
            assert pmf == cdf - _randint_exact(a, b, int(k) - 1)[1]
            args = mp(a, b, k)
            for route, exact in (
                (functions._mp_randint_pmf, pmf),
                (functions._mp_randint_cdf, cdf),
                (functions._mp_randint_sf, sf),
            ):
                value = route(*args)
                exact_mp = mpmath.mpf(exact.numerator) / exact.denominator
                assert value == 0 if exact == 0 else close(value, exact_mp, digits=55)
            if pmf:
                # -log n against log2(n) ln 2, with log2 from the bit length
                # and a series-free route for the fraction n / 2^e in [1/2, 1).
                n = pmf.denominator
                e = n.bit_length()
                frac = mpmath.mpf(n) / mpmath.mpf(2) ** e
                direct = -(e * mpmath.ln2 + mpmath.log(frac))
                assert close(functions._mp_randint_logpmf(*args), direct, digits=55)


def test_randint_cdf_is_the_running_sum_of_the_pmf_on_small_supports():
    # Brute force where the support has at most 2001 points.
    for a, b in functions._RANDINT_AB:
        n = int(b) - int(a) + 1
        if n > 2001:
            continue
        total = Fraction(0)
        for k in range(int(a) - 1, int(b) + 2):
            total += _randint_exact(a, b, k)[0]
            assert total == _randint_exact(a, b, k)[1]
        assert total == 1


@pytest.mark.parametrize(
    ("a", "b", "level", "quantile"),
    [(1.0, 6.0, 0.4, 3), (1.0, 6.0, 0.75, 5), (-5.0, 5.0, 0.5, 0), (-10.0, -3.0, 1e-3, -10),
     (-1000.0, 1000.0, 1 - 1e-15, 1000), (1e18, 1e18 + 1024.0, 1e-3, 10**18 + 1),
     (2.0**62, 2.0**62 + 4096.0, 0.5, 2**62 + 2048),
     (-(2.0**62) - 4096.0, -(2.0**62), 0.5, -(2**62) - 2048)],
)  # fmt: skip
def test_randint_ppf_bracket_matches_the_tail_routes(a, b, level, quantile):
    assert (a, b, level) in set(_RANDINT_PPF_GRID)
    with mpmath.workdps(50):
        a_mp, b_mp, level_mp = mp(a, b, level)
        k, t, here, before = functions.randint_ppf_bracket(a_mp, b_mp, level_mp)
        assert k == quantile
        if level <= 0.5:
            assert t == level_mp and before < t <= here
        else:
            assert t == 1 - level_mp and here <= t < before
        assert functions._mp_randint_ppf(a_mp, b_mp, level_mp) == quantile


def test_randint_ppf_matches_exact_fractions_everywhere():
    # Every kept quantile is the smallest k >= a with F(k) >= q, with F and q
    # exact rationals (a double q is a dyadic fraction).
    with mpmath.workdps(50):
        for a, b, level in _RANDINT_PPF_GRID:
            k = int(functions._mp_randint_ppf(*mp(a, b, level)))
            q = Fraction(level)
            assert int(a) <= k <= int(b)
            assert _randint_exact(a, b, k)[1] >= q
            assert k == int(a) or _randint_exact(a, b, k - 1)[1] < q


def test_randint_ppf_degenerate_points_and_steps():
    with mpmath.workdps(50):
        for a, b, level in _RANDINT_PPF_GRID:
            if level == 0 or a == b:
                assert functions._mp_randint_ppf(*mp(a, b, level)) == a
            elif level == 1:
                assert functions._mp_randint_ppf(*mp(a, b, level)) == b
        # F(24) = 1/4 for (0, 99): the level 1/4 is a step, refused and left out.
        assert functions.randint_ppf_on_step(0.0, 99.0, 0.25)
        with pytest.raises(ArithmeticError):
            functions._mp_randint_ppf(*mp(0.0, 99.0, 0.25))
        assert (0.0, 99.0, 0.25) not in set(_RANDINT_PPF_GRID)
        # Wide supports: the steps 1/n are closer than 1e-9 q to most levels.
        assert functions.randint_ppf_on_step(-(2.0**63), 2.0**63 - 1024, 0.5)
        assert not functions.randint_ppf_on_step(-(2.0**63), 2.0**63 - 1024, 1e-300)


def test_randint_ppf_quantiles_beyond_2_53_are_rounded_once():
    # The tolerance reason: quantiles are compared as doubles, rounded to
    # nearest from the exact whole number. Some lie beyond 2^53, where that
    # rounding hides errors below half the spacing of doubles.
    data = Path(__file__).resolve().parent.parent / "data" / "randint_ppf.jsonl"
    rows = [json.loads(line) for line in data.read_text().splitlines()[1:]]
    assert len(rows) == len(_RANDINT_PPF_GRID)
    beyond = 0
    with mpmath.workdps(50):
        for row in rows:
            a, b, level = (v[0] for v in row["in"].values())
            k = int(functions._mp_randint_ppf(*mp(a, b, level)))
            assert float(row["mpmath"]["y"][0]) == float(k)
            beyond += abs(k) > 2**53
    assert beyond > 0


_BERNOULLI_K_GRID = functions.BERNOULLI_PMF.grid()
_BERNOULLI_PPF_GRID = functions.BERNOULLI_PPF.grid()


def _bernoulli_exact(p, k):
    """pmf, cdf and sf as exact fractions from the definition (a double p is a
    dyadic fraction)."""
    pp, kk = Fraction(p), int(k)
    pmf = 1 - pp if kk == 0 else pp if kk == 1 else Fraction(0)
    cdf = 1 - pp if kk == 0 else Fraction(1)
    return pmf, cdf, 1 - cdf


def test_bernoulli_grids_have_the_described_shape():
    assert len(_BERNOULLI_K_GRID) == len(set(_BERNOULLI_K_GRID)) == 27 * 7 == 189
    for spec in (functions.BERNOULLI_LOGPMF, functions.BERNOULLI_CDF, functions.BERNOULLI_SF):
        assert spec.grid() == _BERNOULLI_K_GRID
    assert all(0 <= p <= 1 for p in functions._BERNOULLI_P)
    # The doubles either side of 2^-54: 1 - p rounds to 1 at the first only.
    assert 1 - 2.0**-54 == 1.0
    assert 5.551115123125784e-17 == math.nextafter(2.0**-54, 1.0)
    assert 1 - 5.551115123125784e-17 < 1.0
    assert 1 / 3 in functions._BERNOULLI_P and 1 - 2.0**-53 in functions._BERNOULLI_P
    # 27 p x 27 levels, 11 of them within the margin of a step (left out);
    # every p keeps q = 0 and q = 1.
    assert len(_BERNOULLI_PPF_GRID) == 27 * 27 - 11 == 718
    for p in functions._BERNOULLI_P:
        assert {(p, 0.0), (p, 1.0)} <= set(_BERNOULLI_PPF_GRID)


def test_bernoulli_poles_are_tagged_by_rule():
    assert functions._bernoulli_logpmf_tags(0.5, 2.0) == [POLE]
    assert functions._bernoulli_logpmf_tags(1.0, 0.0) == [POLE]
    assert functions._bernoulli_logpmf_tags(0.0, 1.0) == [POLE]
    assert functions._bernoulli_logpmf_tags(0.0, 0.0) == []
    assert functions._bernoulli_logpmf_tags(1.0, 1.0) == []
    assert functions._bernoulli_logpmf_tags(5e-324, 1.0) == []
    poles = [pt for pt in _BERNOULLI_K_GRID if functions._bernoulli_logpmf_tags(*pt)]
    assert len(poles) == 27 * 5 + 2 == 137
    assert all(_bernoulli_exact(p, k)[0] == 0 for p, k in poles)
    with pytest.raises(ValueError):
        functions._mp_bernoulli_logpmf(*mp(0.5, 2.0))
    with pytest.raises(ValueError):
        functions._bernoulli_count(mpmath.mpf(0.5))


def test_bernoulli_routes_match_exact_fractions():
    # Every grid point against the definition in exact rational arithmetic, and
    # cdf + sf = 1, pmf(k) = F(k) - F(k - 1) (F(-1) = 0) in the same arithmetic.
    with mpmath.workdps(60):
        for p, k in _BERNOULLI_K_GRID:
            pmf, cdf, sf = _bernoulli_exact(p, k)
            assert cdf + sf == 1
            assert pmf == cdf - (_bernoulli_exact(p, k - 1)[1] if k >= 1 else 0)
            args = mp(p, k)
            for route, exact in (
                (functions._mp_bernoulli_pmf, pmf),
                (functions._mp_bernoulli_cdf, cdf),
                (functions._mp_bernoulli_sf, sf),
            ):
                value = route(*args)
                exact_mp = mpmath.mpf(exact.numerator) / exact.denominator
                assert value == 0 if exact == 0 else close(value, exact_mp, digits=55)
            if pmf:
                # log(1 - p) by its series -sum p^j / j where p is small; otherwise
                # the exact value split into 2^e m (m in [1/2, 1)), log = e ln 2 + log m.
                value = functions._mp_bernoulli_logpmf(*args)
                if k == 0 and 0 < p < 1e-3:
                    x = mpmath.mpf(p)
                    direct = -mpmath.fsum(x**j / j for j in range(1, 40))
                else:
                    m, e = mpmath.frexp(mpmath.mpf(pmf.numerator) / pmf.denominator)
                    direct = e * mpmath.ln2 + mpmath.log(m)
                assert close(value, direct, digits=55)


def test_bernoulli_matches_the_binomial_routes_at_one_trial():
    # A second route: Bernoulli(p) is Binomial(1, p) (log-gamma terms, the
    # incomplete beta tails).
    with mpmath.workdps(50):
        for p, k in _BERNOULLI_K_GRID:
            if k > 1:
                continue
            n_mp, p_mp, k_mp = mp(1.0, p, k)
            assert (
                close(
                    functions._mp_bernoulli_pmf(p_mp, k_mp),
                    functions._mp_binom_pmf(n_mp, p_mp, k_mp),
                    digits=45,
                )
                or functions._mp_bernoulli_pmf(p_mp, k_mp) == 0
            )
            for route, binom in (
                (functions._mp_bernoulli_cdf, functions._mp_binom_cdf),
                (functions._mp_bernoulli_sf, functions._mp_binom_sf),
            ):
                ours, theirs = route(p_mp, k_mp), binom(n_mp, p_mp, k_mp)
                assert ours == theirs == 0 or close(ours, theirs, digits=45)


@pytest.mark.parametrize(
    ("p", "level", "quantile"),
    [(0.5, 0.25, 0), (0.5, 0.75, 1), (0.1, 0.95, 1), (0.9, 0.05, 0), (1e-17, 1 - 1e-15, 0),
     (1 - 1e-10, 1e-10, 0), (1.0, 5e-324, 1), (0.0, 1 - 1e-15, 0), (1e-15, 1 - 1e-15, 1)],
)  # fmt: skip
def test_bernoulli_ppf_bracket_matches_the_tail_routes(p, level, quantile):
    assert (p, level) in set(_BERNOULLI_PPF_GRID)
    with mpmath.workdps(50):
        p_mp, level_mp = mp(p, level)
        k, t, here, before = functions.bernoulli_ppf_bracket(p_mp, level_mp)
        assert k == quantile
        if level <= 0.5:
            assert t == level_mp and before < t <= here
        else:
            assert t == 1 - level_mp and here <= t < before
        assert functions._mp_bernoulli_ppf(p_mp, level_mp) == quantile


def test_bernoulli_ppf_matches_exact_fractions_everywhere():
    # Every kept quantile is the smallest k >= 0 with F(k) >= q, with F and q
    # exact rationals; q = 1 gives 1 unless p = 0.
    with mpmath.workdps(50):
        for p, level in _BERNOULLI_PPF_GRID:
            k = int(functions._mp_bernoulli_ppf(*mp(p, level)))
            q = Fraction(level)
            assert k in (0, 1)
            assert _bernoulli_exact(p, k)[1] >= q
            assert k == 0 or _bernoulli_exact(p, 0)[1] < q
        assert functions._mp_bernoulli_ppf(*mp(0.0, 1.0)) == 0
        assert functions._mp_bernoulli_ppf(*mp(2.0**-54, 1.0)) == 1
        # F(0) = 1/2 at p = 1/2: the level 1/2 is a step, refused and left out.
        assert functions.bernoulli_ppf_on_step(0.5, 0.5)
        with pytest.raises(ArithmeticError):
            functions._mp_bernoulli_ppf(*mp(0.5, 0.5))
        assert (0.5, 0.5) not in set(_BERNOULLI_PPF_GRID)
        # 1 - q is near p only where they agree to 1e-9: S(0) = p = 1e-5 and
        # 1 - q for q = the double nearest 1 - 1e-5.
        assert functions.bernoulli_ppf_on_step(1e-5, 1 - 1e-5)
        assert not functions.bernoulli_ppf_on_step(1 - 1e-10, 1e-10)


_TRIANG_GRID = functions.TRIANG_CDF.grid()
_TRIANG_PPF_GRID = functions.TRIANG_PPF.grid()


def _triang_exact_cdf(a: float, b: float, c: float, x: float) -> Fraction:
    """F(x) from its definition in exact rationals: (x - a)^2 / ((b - a)(c - a))
    up to the mode and 1 - (b - x)^2 / ((b - a)(b - c)) above it (the naive
    forms, with their cancellation, are exact here)."""
    fa, fb, fc, fx = (Fraction(v) for v in (a, b, c, x))
    if fx <= fa:
        return Fraction(0)
    if fx >= fb:
        return Fraction(1)
    if fx <= fc:
        return (fx - fa) ** 2 / ((fb - fa) * (fc - fa))
    return 1 - (fb - fx) ** 2 / ((fb - fa) * (fb - fc))


def test_triang_grid_has_the_described_shape():
    assert len(_TRIANG_GRID) == 1115
    assert len(_TRIANG_PPF_GRID) == 13 * 29
    assert functions.TRIANG_SF.grid() == _TRIANG_GRID
    with mpmath.workprec(2400):
        for a, b, c, x in _TRIANG_GRID:
            assert a <= c <= b and a < b
            assert x == 0 or 2.0**-1022 <= abs(x) < math.inf
            ma, mb, mx = mp(a, b, x)
            if ma < mx < mb:
                # The differences a careful method forms are exact (halved
                # above the largest double), as the tolerance reasons say.
                for d in (mx - ma, mb - mx):
                    half = d / 2
                    assert mpmath.mpf(float(d if abs(d) < 2**1024 else half)) in (d, half)
    # Points next to the mode where "1 - ..." cancels in double arithmetic.
    assert (0.0, 1.0, 2.0**-30, 2.0**-30 + 2.0**-40) in set(_TRIANG_GRID)
    assert (0.0, 1.0, 0.0, 2.0**-40) in set(_TRIANG_GRID)
    assert (0.0, 1.0, 1.0, 1 - 2.0**-52) in set(_TRIANG_GRID)


def test_triang_routes_match_exact_fractions_everywhere():
    # The positive-term routes against the naive definition in exact
    # rationals, at every grid point, and F + S = 1.
    with mpmath.workdps(50):
        for a, b, c, x in _TRIANG_GRID:
            exact = _triang_exact_cdf(a, b, c, x)
            cdf = functions._mp_triang_cdf(*mp(a, b, c, x))
            sf = functions._mp_triang_sf(*mp(a, b, c, x))
            for route, value in ((cdf, exact), (sf, 1 - exact)):
                ref = mpmath.mpf(value.numerator) / value.denominator
                assert close(route, ref)
            assert close(cdf + sf, mpmath.mpf(1))


@pytest.mark.parametrize(
    ("a", "b", "c", "x"),
    [(0.0, 1.0, 0.5, 0.25), (0.0, 1.0, 0.5, 0.75), (0.0, 1.0, 0.0, 2.0**-60),
     (0.0, 1.0, 2.0**-30, 2.0**-30 + 2.0**-40), (0.0, 3.0, 1.0, 2.25), (-10.0, -6.0, -9.0, -7.0)],
)  # fmt: skip
def test_triang_cdf_matches_the_integral_of_the_density(a, b, c, x):
    # F = integral from a to x of the density 2 (t - a) / (w (c - a)) rising to
    # the mode and 2 (b - t) / (w (b - c)) falling after it (no square
    # involved), by quadrature split at the mode, where the density has a kink.
    with mpmath.workdps(50):
        ma, mb, mc, mx = mp(a, b, c, x)
        w = mb - ma

        def density(t):
            if t <= mc:
                return 2 * (t - ma) / (w * (mc - ma))
            return 2 * (mb - t) / (w * (mb - mc))

        points = sorted({ma, mx} | ({mc} if ma < mc < mx else set()))
        integral = mpmath.quad(density, points)
        assert close(functions._mp_triang_cdf(ma, mb, mc, mx), integral, digits=30)


def test_triang_ppf_matches_the_naive_formula_and_the_cdf():
    # The quantile from the definition a + sqrt((c - a) w p) or
    # b - sqrt(w (b - c)(1 - p)) at 2400 bits (its cancellation, at most about
    # 2^1075 at p = 5e-324, is far inside that), at every grid point; and
    # F(Q) = p through the cdf route.
    for a, b, c, p in _TRIANG_PPF_GRID:
        with mpmath.workdps(50):
            route = functions._mp_triang_ppf(*mp(a, b, c, p))
        with mpmath.workprec(2400):
            ma, mb, mc, mp_ = mp(a, b, c, p)
            w = mb - ma
            if mp_ * w < mc - ma:
                naive = ma + mpmath.sqrt((mc - ma) * w * mp_)
            else:
                naive = mb - mpmath.sqrt(w * (mb - mc) * (1 - mp_))
            back = functions._mp_triang_cdf(ma, mb, mc, naive)
        with mpmath.workdps(50):
            assert close(route, naive) or route == naive == 0
            assert close(back, mp_) or back == mp_ == 0
            assert ma <= route <= mb


def test_triang_ppf_ends_are_the_support():
    with mpmath.workdps(50):
        for a, b, c in functions._TRIANG_PARAMETERS:
            assert functions._mp_triang_ppf(*mp(a, b, c, 0.0)) == a
            assert functions._mp_triang_ppf(*mp(a, b, c, 1.0)) == b


def test_triang_ppf_cancellation_matches_the_tolerance_reason():
    # The better of a + d and b - e costs min(|a| + d, |b| + e) / |Q| ulps: at
    # most about 20 at a nonzero quantile on this grid.
    with mpmath.workdps(30):
        ratios = []
        for a, b, c, p in _TRIANG_PPF_GRID:
            if functions._mp_triang_ppf(*mp(a, b, c, p)) != 0:
                ratios.append((functions.triang_ppf_cancellation(a, b, c, p), a, b, c, p))
        worst, a, b, c, p = max(ratios)
        assert (a, b, c, p) == (-(2.0**1023), 2.0**1023, 2.0**1022, 0.4)
        assert 19 < worst < 20
        assert 25 * 2.0**-53 < 2.8e-15 < functions.TRIANG_PPF.tolerance


_UNIFORM_GRID = functions.UNIFORM_CDF.grid()
_UNIFORM_PPF_GRID = functions.UNIFORM_PPF.grid()


def _exact_rational(value: Fraction) -> mpmath.mpf:
    return mpmath.mpf(value.numerator) / value.denominator


def test_uniform_grid_has_the_described_shape():
    assert len(_UNIFORM_GRID) == 1122
    assert len(_UNIFORM_PPF_GRID) == 14 * 29
    assert functions.UNIFORM_SF.grid() == _UNIFORM_GRID
    for a, b, x in _UNIFORM_GRID:
        assert a < b
        assert x == 0 or 2.0**-1022 <= abs(x) < math.inf
    points = set(_UNIFORM_GRID)
    # Inside the supports whose width is above the largest double.
    assert (-1e308, 1e308, 0.0) in points
    assert (-(2.0**1023), 2.0**1023, 2.0**1022) in points
    # The quantile's cancellation points.
    ppf_points = set(_UNIFORM_PPF_GRID)
    assert (-1.0, 9.0, 0.1) in ppf_points
    assert (-1.0, 2.0, 1 / 3) in ppf_points
    assert (-1e10, 1.0, 1 - 1e-10) in ppf_points


def test_uniform_routes_match_exact_fractions_everywhere():
    # The routes against the definition in exact rationals at every grid
    # point, and F + S = 1.
    with mpmath.workdps(50):
        for a, b, x in _UNIFORM_GRID:
            fa, fb, fx = Fraction(a), Fraction(b), Fraction(x)
            exact = min(max((fx - fa) / (fb - fa), Fraction(0)), Fraction(1))
            cdf = functions._mp_uniform_cdf(*mp(a, b, x))
            sf = functions._mp_uniform_sf(*mp(a, b, x))
            for route, value in ((cdf, exact), (sf, 1 - exact)):
                assert close(route, _exact_rational(value)) or route == value == 0
            assert close(cdf + sf, mpmath.mpf(1))


@pytest.mark.parametrize(
    ("a", "b", "x"),
    [(0.0, 1.0, 0.25), (-1.0, 9.0, 0.0), (-10.0, -6.0, -7.5), (0.0, 2.0**-1000, 2.0**-1002),
     (1e308, 1.7976931348623157e308, 1.5e308), (-(2.0**1023), 2.0**1023, 2.0**1022)],
)  # fmt: skip
def test_uniform_cdf_matches_the_integral_of_the_density(a, b, x):
    # F = integral from a to x of the density 1 / (b - a), by quadrature.
    with mpmath.workdps(50):
        ma, mb, mx = mp(a, b, x)
        integral = mpmath.quad(lambda t: 1 / (mb - ma), [ma, mx])
        assert close(functions._mp_uniform_cdf(ma, mb, mx), integral, digits=30)


def test_uniform_ppf_matches_exact_fractions_and_the_cdf():
    # Q = a + (b - a) p in exact rationals, at every grid point; F(Q) = p in
    # exact rationals; the ends are a and b.
    with mpmath.workdps(50):
        for a, b, p in _UNIFORM_PPF_GRID:
            fa, fb, fp = Fraction(a), Fraction(b), Fraction(p)
            exact = fa + (fb - fa) * fp
            route = functions._mp_uniform_ppf(*mp(a, b, p))
            assert close(route, _exact_rational(exact)) or route == exact == 0
            assert (exact - fa) / (fb - fa) == fp
            assert fa <= exact <= fb
        for a, b in functions._UNIFORM_PARAMETERS:
            assert functions._mp_uniform_ppf(*mp(a, b, 0.0)) == a
            assert functions._mp_uniform_ppf(*mp(a, b, 1.0)) == b


def _careful_uniform_ppf(a: float, b: float, p: float) -> float:
    """The careful method of the uniform_ppf tolerance reason: b - a as an
    exact two-sum w + err (a and b halved first when b - a overflows), then
    fma(w, p, a) + err p, doubled back."""
    if p in (0.0, 1.0):
        return a if p == 0 else b
    scale = 1.0
    if not math.isfinite(b - a):
        a, b, scale = a / 2, b / 2, 2.0
    w = b - a
    b_part = w + a  # two-sum of b and -a
    a_part = w - b_part
    err = (b - b_part) + (-a - a_part)
    return (math.fma(w, p, a) + err * p) * scale


def test_uniform_ppf_careful_method_matches_the_tolerance_reason():
    # Within 1 ulp (2^-52 relative, or relative to the smallest normal double)
    # at every grid point, also where the plain a + (b - a) p cancels.
    with mpmath.workdps(50):
        worst = 0
        for a, b, p in _UNIFORM_PPF_GRID:
            ref = float(functions._mp_uniform_ppf(*mp(a, b, p)))
            value = _careful_uniform_ppf(a, b, p)
            worst = max(worst, abs(value - ref) / max(abs(ref), 2.0**-1022))
        assert worst <= 2.0**-52
        # The plain formula fails there (statrs's form).
        assert (9.0 - -1.0) * 0.1 + -1.0 == 0.0
        assert float(functions._mp_uniform_ppf(*mp(-1.0, 9.0, 0.1))) == 10 * Fraction(0.1) - 1


_CATEGORICAL_K_GRID = functions.CATEGORICAL_PMF.grid()
_CATEGORICAL_PPF_GRID = functions.CATEGORICAL_PPF.grid()
_LARGEST_DOUBLE = 1.7976931348623157e308


def _mp_w(w, x):
    return [mpmath.mpf(v) for v in w], mpmath.mpf(x)


def _double_sum(w):
    """The weights summed left to right in double arithmetic (statrs's order)."""
    total = 0.0
    for v in w:
        total += v
    return total


def test_categorical_grids_have_the_described_shape():
    weights = functions._CATEGORICAL_W
    assert len(weights) == len(set(weights)) == 24
    assert all(len(w) >= 1 and all(v >= 0 for v in w) and sum(w) > 0 for w in weights)
    # Every category, the first count past the last, and 10, 1e6, 1e18.
    expected = sum(len({*range(len(w) + 1), 10, 1e6, 1e18}) for w in weights)
    assert len(_CATEGORICAL_K_GRID) == len(set(_CATEGORICAL_K_GRID)) == expected == 168
    for spec in (functions.CATEGORICAL_LOGPMF, functions.CATEGORICAL_CDF, functions.CATEGORICAL_SF):
        assert spec.grid() == _CATEGORICAL_K_GRID
    # The sum of the weights: just below the largest double for (1e308, 5e307),
    # above it for the last two vectors, finite for every other one.
    overflow = [w for w in weights if math.isinf(_double_sum(w))]
    assert overflow == [(1e308, 1e308), (_LARGEST_DOUBLE, 1.0, _LARGEST_DOUBLE)]
    assert _double_sum((1e308, 5e307)) == 1.5e308
    # Weights absorbed in double arithmetic: 1e16 + 1 and 1 + 2^-53 round down.
    assert 1e16 + 1.0 == 1e16 and 1.0 + 2.0**-53 == 1.0
    # 24 vectors x 27 levels, 23 of them within the margin of a step (left out);
    # every vector keeps q = 0 and q = 1.
    assert len(_CATEGORICAL_PPF_GRID) == len(set(_CATEGORICAL_PPF_GRID)) == 24 * 27 - 23 == 625
    for w in weights:
        assert {(w, 0.0), (w, 1.0)} <= set(_CATEGORICAL_PPF_GRID)
    assert ((1.0, 1.0), 0.5) not in _CATEGORICAL_PPF_GRID
    assert ((1.0, 0.0, 0.0, 1.0), 0.5) not in _CATEGORICAL_PPF_GRID


def test_categorical_tail_next_to_one_minus_q_is_beyond_the_margin():
    # (1, 1.000000085e-10) at q = 1 - 1e-10: S(0) is 2.2e-9 (relative) above
    # t = 1 - q, so the quantile is 1, yet F(0) and q differ by less than an ulp of
    # 1, and F(0) computed as 1 / (1 + w_1) in double arithmetic equals q.
    w, level = (1.0, 1.000000085e-10), 0.9999999999
    assert (w, level) in _CATEGORICAL_PPF_GRID
    _, t, here, before = functions.categorical_ppf_bracket(w, level)
    assert here == 0 and 2e-9 < (before - t) / t < 3e-9
    assert float(functions.categorical_exact(w, 0)[1]) == level
    assert 1.0 / (1.0 + w[1]) == level
    with mpmath.workdps(50):
        assert functions._mp_categorical_ppf(*_mp_w(w, level)) == 1


def test_categorical_poles_are_tagged_by_rule():
    assert functions._categorical_logpmf_tags((1.0, 1.0), 2.0) == [POLE]
    assert functions._categorical_logpmf_tags((1.0, 1.0), 1e18) == [POLE]
    assert functions._categorical_logpmf_tags((0.0, 0.0, 1.0), 1.0) == [POLE]
    assert functions._categorical_logpmf_tags((0.0, 0.0, 1.0), 2.0) == []
    assert functions._categorical_logpmf_tags((5e-324, 1.0), 0.0) == []
    assert functions._categorical_logpmf_tags((1e-300, 1e300), 0.0) == []
    poles = [pt for pt in _CATEGORICAL_K_GRID if functions._categorical_logpmf_tags(*pt)]
    assert len(poles) == 101
    assert all(functions.categorical_exact(w, k)[0] == 0 for w, k in poles)
    assert all(
        functions.categorical_exact(w, k)[0] > 0
        for w, k in _CATEGORICAL_K_GRID
        if (w, k) not in poles
    )
    with pytest.raises(ValueError):
        functions._mp_categorical_logpmf(*_mp_w((1.0, 1.0), 2.0))
    with pytest.raises(ValueError):
        functions._categorical_count(mpmath.mpf(0.5))
    for bad in ((), (0.0, 0.0), (1.0, -1.0)):
        with pytest.raises(ValueError):
            functions._categorical_weights(bad)


def test_categorical_exact_values_are_consistent():
    # cdf + sf = 1 and pmf(k) = F(k) - F(k - 1) (F(-1) = 0), in exact arithmetic;
    # F(n - 1) = 1 and the pmf sums to 1.
    for w, k in _CATEGORICAL_K_GRID:
        pmf, cdf, sf = functions.categorical_exact(w, k)
        assert cdf + sf == 1 and 0 <= pmf <= cdf <= 1
        previous = functions.categorical_exact(w, k - 1)[1] if k >= 1 else 0
        assert pmf == cdf - previous
    for w in functions._CATEGORICAL_W:
        assert functions.categorical_exact(w, len(w) - 1)[1] == 1
        assert sum(functions.categorical_exact(w, k)[0] for k in range(len(w))) == 1


def test_categorical_routes_match_floating_sums():
    # A second route: mpmath's own floating-point sums at 60 digits (fsum) and
    # one division, against the exact fractions rounded once; the logarithm as
    # log(w_k) - log(S) at 2200 bits (no log1p): enough for the sum to keep every
    # weight (they span 2^-1074 to 2^1024) and for a value near 0 to keep its digits.
    with mpmath.workdps(60):
        for w, k in _CATEGORICAL_K_GRID:
            mw, mk = _mp_w(w, k)
            kk = int(k)
            total = mpmath.fsum(mw)
            direct = (
                mw[kk] / total if kk < len(w) else mpmath.mpf(0),
                mpmath.fsum(mw[: kk + 1]) / total,
                mpmath.fsum(mw[kk + 1 :]) / total,
            )
            for route, value in zip(
                (
                    functions._mp_categorical_pmf,
                    functions._mp_categorical_cdf,
                    functions._mp_categorical_sf,
                ),
                direct,
                strict=True,
            ):
                ours = route(mw, mk)
                assert ours == value == 0 or close(ours, value, digits=50)
            if direct[0] > 0:
                ours = functions._mp_categorical_logpmf(mw, mk)
                with mpmath.workprec(2200):
                    exact = mpmath.log(mpmath.mpf(w[kk])) - mpmath.log(
                        mpmath.fsum(mpmath.mpf(v) for v in w)
                    )
                assert close(ours, exact, digits=50)


def test_categorical_ppf_matches_the_definition():
    # The smallest k with F(k) >= q, checked against the floating cdf at 2200
    # bits (every weight kept in the sums): F(k - 1) < q <= F(k), and k is a
    # category with a positive weight (except q = 0, whose quantile 0 may have
    # weight 0).
    with mpmath.workprec(2200):
        for w, level in _CATEGORICAL_PPF_GRID:
            mw, mq = _mp_w(w, level)
            k = int(functions._mp_categorical_ppf(mw, mq))
            total = mpmath.fsum(mw)
            assert mpmath.fsum(mw[: k + 1]) / total >= mq
            assert k == 0 or mpmath.fsum(mw[:k]) / total < mq
            assert level == 0 or w[k] > 0
            if level == 1:
                assert all(v == 0 for v in w[k + 1 :])


def _careful_categorical(w, k):
    """pmf, log pmf, cdf and sf as the tolerance reasons describe them, in double
    arithmetic: weights scaled by the largest one (no overflow of the sum),
    summed with fsum, the sf from the weights after k, the log as log(pmf) where
    the pmf is at most 1/2 and normal, log(w_k) - log(S) where it underflows and
    log1p(-others / S) above 1/2."""
    largest = max(w)
    scaled = [v / largest for v in w]
    total = math.fsum(scaled)
    kk = int(k)
    weight = scaled[kk] if kk < len(w) else 0.0
    pmf = weight / total
    if kk < len(w) and w[kk] > 0:
        if pmf < 2.0**-1022:
            log = math.log(w[kk]) - (math.log(total) + math.log(largest))
        elif weight <= total / 2:
            log = math.log(pmf)
        else:
            others = math.fsum(v for i, v in enumerate(scaled) if i != kk)
            log = math.log1p(-others / total)
    else:
        log = -math.inf
    cdf = 1.0 if kk >= len(w) - 1 else math.fsum(scaled[: kk + 1]) / total
    sf = math.fsum(scaled[kk + 1 :]) / total
    return pmf, log, cdf, sf


def test_categorical_careful_method_matches_the_tolerance_reasons():
    # Within a few ulps (relative, or relative to the smallest normal double) at
    # every grid point of pmf, log pmf, cdf and sf.
    specs = (
        functions.CATEGORICAL_PMF,
        functions.CATEGORICAL_LOGPMF,
        functions.CATEGORICAL_CDF,
        functions.CATEGORICAL_SF,
    )
    worst = 0.0
    with mpmath.workdps(50):
        for w, k in _CATEGORICAL_K_GRID:
            careful = _careful_categorical(w, k)
            for spec, value in zip(specs, careful, strict=True):
                if spec.input_tags(w, k):
                    assert value == -math.inf
                    continue
                ref = to_f64(spec.mpmath_fn(*_mp_w(w, k)))
                worst = max(worst, abs(value - ref) / max(abs(ref), 2.0**-1022))
    assert worst <= 4 * 2.0**-52


_DIRAC_GRID = functions.DIRAC_CDF.grid()
_DIRAC_PPF_GRID = functions.DIRAC_PPF.grid()
# Below the gap between any two distinct doubles (2^-1074), so a uniform
# distribution on (v - h, v) puts no double strictly inside its support.
_DIRAC_H = mpmath.mpf(2) ** -1200


def test_dirac_grid_has_the_described_shape():
    assert len(_DIRAC_GRID) == 219
    assert len(_DIRAC_PPF_GRID) == 19 * 27
    assert functions.DIRAC_SF.grid() == _DIRAC_GRID
    vs = {v for v, _ in _DIRAC_GRID}
    assert vs == set(functions._DIRAC_V) == {v for v, _ in _DIRAC_PPF_GRID}
    assert math.inf in vs and -math.inf in vs
    for v, x in _DIRAC_GRID:
        assert math.isfinite(x)
    points = set(_DIRAC_GRID)
    for v in functions._DIRAC_V:
        if math.isfinite(v):
            # v itself and both neighbouring doubles (where finite).
            near = {v, math.nextafter(v, -math.inf), math.nextafter(v, math.inf)}
            assert {(v, x) for x in near if math.isfinite(x)} <= points
    # The infinite quantiles, and only they, are poles.
    for v, p in _DIRAC_PPF_GRID:
        assert (POLE in functions._dirac_ppf_tags(v, p)) == math.isinf(v)


def test_dirac_routes_match_the_definition_and_the_uniform_limit():
    # F(x) = 1 exactly when x >= v (exact rationals for finite v), F + S = 1,
    # and for finite v, F is the cdf of the uniform distribution on (v - h, v)
    # with h below the gap between doubles (its route, in exact arithmetic).
    with mpmath.workprec(2400):
        for v, x in _DIRAC_GRID:
            cdf = functions._mp_dirac_cdf(*mp(v, x))
            sf = functions._mp_dirac_sf(*mp(v, x))
            if math.isfinite(v):
                exact = 1 if Fraction(x) >= Fraction(v) else 0
                mv = mpmath.mpf(v)
                limit = functions._mp_uniform_cdf(mv - _DIRAC_H, mv, mpmath.mpf(x))
                assert cdf == limit
            else:
                exact = 0 if v > 0 else 1  # every grid x is finite
            assert cdf == exact
            assert cdf + sf == 1


def test_dirac_ppf_matches_the_definition_and_the_uniform_limit():
    # Q(p) = inf{x : F(x) >= p}: over v and every grid x for that v, the
    # smallest with F(x) >= p is v for 0 < p <= 1; Q(0) is v, the lower end
    # of the support. For finite v, the uniform quantile on (v - h, v) is
    # within h of v and rounds to v.
    xs: dict[float, set[float]] = {}
    for v, x in _DIRAC_GRID:
        xs.setdefault(v, {v} if math.isfinite(v) else set()).add(x)
    with mpmath.workprec(2400):
        for v, p in _DIRAC_PPF_GRID:
            if math.isinf(v):
                continue  # tagged pole: not evaluated by the generator
            route = functions._mp_dirac_ppf(*mp(v, p))
            assert route == v
            if p > 0:
                mv = mpmath.mpf(v)
                assert min(x for x in xs[v] if functions._mp_dirac_cdf(mv, mpmath.mpf(x)) >= p) == v
            mv = mpmath.mpf(v)
            limit = functions._mp_uniform_ppf(mv - _DIRAC_H, mv, mpmath.mpf(p))
            assert abs(limit - mv) <= _DIRAC_H
            assert to_f64(limit) == v
    # For an infinite v the definition gives v itself: F is 0 (v = inf) or 1
    # (v = -inf) at every finite x.
    for v in (math.inf, -math.inf):
        values = {functions._mp_dirac_cdf(*mp(v, x)) for x in xs[v]}
        assert values == {0 if v > 0 else 1}


def test_dirac_scipy_second_opinion_agrees_except_at_p_zero():
    # SciPy's shifted rv_discrete agrees with the routes at every cdf and sf
    # point and at every quantile point but p = 0, where SciPy's discrete
    # quantile is the support's start minus 1.
    for v, x in _DIRAC_GRID:
        assert functions._sc_dirac("cdf")(v, x) == float(functions._mp_dirac_cdf(*mp(v, x)))
        assert functions._sc_dirac("sf")(v, x) == float(functions._mp_dirac_sf(*mp(v, x)))
    for v, p in _DIRAC_PPF_GRID:
        expected = v - 1 if p == 0 else v
        assert functions._sc_dirac("ppf")(v, p) == expected


_EMPIRICAL_GRID = functions.EMPIRICAL_CDF.grid()
_EMPIRICAL_PPF_GRID = functions.EMPIRICAL_PPF.grid()


def test_empirical_grid_has_the_described_shape():
    assert len(_EMPIRICAL_GRID) == 451
    assert len(_EMPIRICAL_PPF_GRID) == 503
    assert functions.EMPIRICAL_SF.grid() == _EMPIRICAL_GRID
    samples = set(functions._EMPIRICAL_S)
    assert len(samples) == 21
    assert {s for s, _ in _EMPIRICAL_GRID} == samples == {s for s, _ in _EMPIRICAL_PPF_GRID}
    assert max(len(s) for s in samples) == 20
    assert all(not math.isnan(v) for s in samples for v in s)
    assert any(-math.inf in s for s in samples) and any(math.inf in s for s in samples)
    points = set(_EMPIRICAL_GRID)
    for s, x in _EMPIRICAL_GRID:
        assert math.isfinite(x)
    for s in samples:
        # Every finite value and both neighbouring doubles (where finite).
        for v in s:
            if math.isfinite(v):
                near = {v, math.nextafter(v, -math.inf), math.nextafter(v, math.inf)}
                assert {(s, 0.0 if x == 0 else x) for x in near if math.isfinite(x)} <= points
    # The infinite quantiles, and only they, are poles; no grid p is within the
    # margin of a step j / n.
    poles = 0
    for s, p in _EMPIRICAL_PPF_GRID:
        is_pole = POLE in functions._empirical_ppf_tags(s, p)
        assert is_pole == math.isinf(functions.empirical_quantile(s, p))
        poles += is_pole
        assert not functions.empirical_ppf_on_step(s, p)
    assert poles == 20


def test_empirical_routes_match_sorted_ranks():
    # F(x) and S(x) against the rank of x in the sorted values (bisect), F + S =
    # 1, and F never decreases in x for each sample.
    import bisect

    last: dict[tuple, tuple[float, mpmath.mpf]] = {}
    with mpmath.workdps(50):
        for s, x in _EMPIRICAL_GRID:
            values = sorted(s)
            rank = bisect.bisect_right(values, x)
            cdf = functions._mp_empirical_cdf(mp(*s), mpmath.mpf(x))
            sf = functions._mp_empirical_sf(mp(*s), mpmath.mpf(x))
            assert functions.empirical_exact(s, x) == (
                Fraction(rank, len(s)),
                Fraction(len(s) - rank, len(s)),
            )
            assert cdf == mpmath.mpf(rank) / len(s)
            assert cdf + sf == 1
            if s in last:
                assert last[s][0] < x and last[s][1] <= cdf
            last[s] = (x, cdf)
    # -0 and 0 are one value: F(0) counts both.
    assert functions.empirical_exact((-0.0, 0.0, 1.0), 0.0) == (Fraction(2, 3), Fraction(1, 3))


def test_empirical_ppf_matches_the_definition_and_the_rank_formula():
    # Q(p) = inf{x : F(x) >= p} over a dense test set (every value, every grid
    # x, -inf and inf) for 0 < p <= 1, the smallest value at p = 0, and the
    # rank formula Q(p) = s_(ceil(n p)) in exact arithmetic.
    xs: dict[tuple, set[float]] = {}
    for s, x in _EMPIRICAL_GRID:
        xs.setdefault(s, set(s) | {-math.inf, math.inf}).add(x)
    for s, p in _EMPIRICAL_PPF_GRID:
        q = functions.empirical_quantile(s, p)
        values = sorted(s)
        if p == 0:
            assert q == values[0]
            continue
        n = len(s)
        k = math.ceil(Fraction(p) * n)
        assert q == values[k - 1]
        smallest = min(x for x in xs[s] if functions.empirical_exact(s, x)[0] >= Fraction(p))
        assert q == smallest
        if not math.isinf(q):
            assert functions._mp_empirical_ppf(mp(*s), mpmath.mpf(p)) == q
    with pytest.raises(ArithmeticError):
        functions._mp_empirical_ppf(mp(5.0, 10.0), mpmath.mpf(0.5))


def test_empirical_careful_methods_match_the_tolerance_reasons():
    # cdf and sf: count / n in one double division is the reference itself.
    # Quantile: the first sorted value whose cumulative count / n (one double
    # division) reaches p gives the reference at every grid point.
    for s, x in _EMPIRICAL_GRID:
        n = len(s)
        below = sum(1 for v in s if v <= x)
        assert below / n == to_f64(functions._mp_empirical_cdf(mp(*s), mpmath.mpf(x)))
        assert (n - below) / n == to_f64(functions._mp_empirical_sf(mp(*s), mpmath.mpf(x)))
    for s, p in _EMPIRICAL_PPF_GRID:
        values = sorted(s)
        careful = (
            values[0] if p == 0 else next(v for i, v in enumerate(values) if (i + 1) / len(s) >= p)
        )
        assert careful == functions.empirical_quantile(s, p)


def test_empirical_scipy_second_opinion():
    # SciPy's ecdf refuses infinite values (NaN there); elsewhere its cdf is the
    # reference and its sf (1 - cdf, which cancels) within 1e-15 relative, far
    # inside the tolerance (worst 8.3e-16). NumPy's inverted-cdf quantile
    # is the reference at every point, infinite quantiles included.
    for s, x in _EMPIRICAL_GRID:
        cdf = functions._sc_empirical("cdf")(list(s), x)
        sf = functions._sc_empirical("sf")(list(s), x)
        if not all(math.isfinite(v) for v in s):
            assert math.isnan(cdf) and math.isnan(sf)
            continue
        exact_cdf, exact_sf = functions.empirical_exact(s, x)
        assert cdf == float(exact_cdf)
        assert abs(sf - float(exact_sf)) <= 1e-15 * max(float(exact_sf), 2.0**-1022)
    for s, p in _EMPIRICAL_PPF_GRID:
        assert functions._sc_empirical_ppf(list(s), p) == functions.empirical_quantile(s, p)


_MULTINOMIAL_GRID = functions.MULTINOMIAL_PMF.grid()


def _mp_multinomial(w, n, x):
    return [mpmath.mpf(v) for v in w], mpmath.mpf(n), [mpmath.mpf(v) for v in x]


def _multinomial_exact_pmf(w, n, x) -> Fraction:
    """n! / prod x_i! prod (w_i / S)^x_i in exact rational arithmetic (0 off the
    support)."""
    if not functions.multinomial_on_support(w, n, x):
        return Fraction(0)
    weights = [Fraction(v) for v in w]
    total = sum(weights)
    value = Fraction(math.factorial(int(n)))
    for v, c in zip(weights, x, strict=True):
        value = value / math.factorial(int(c)) * (v / total) ** int(c)
    return value


def test_multinomial_grid_has_the_described_shape():
    weights = functions._MULTINOMIAL_W
    assert len(weights) == len(set(weights)) == 15
    assert functions.MULTINOMIAL_LOGPMF.grid() == _MULTINOMIAL_GRID
    assert len(_MULTINOMIAL_GRID) == len(set(_MULTINOMIAL_GRID)) == 910
    assert _MULTINOMIAL_GRID[-1] == ((1.0, 1.0), 0.0, (2.0**63, 2.0**63))
    for w, n, x in _MULTINOMIAL_GRID:
        assert w in weights and n in functions._MULTINOMIAL_N or w == (1.0, 1.0)
        assert len(x) == len(w) and all(c == math.floor(c) and 0 <= c < 2.0**64 for c in x)
    # Every point but the wrapping one has whole counts below 2^53 (exact
    # doubles) adding up to n or, for the one extra trial, to n + 1.
    for w, n, x in _MULTINOMIAL_GRID[:-1]:
        assert sum(x) in (n, n + 1) and all(c < 2.0**53 for c in x)
    # The rounded mean adds up to n and is within 1 of the exact mean.
    for w in weights:
        for n in functions._MULTINOMIAL_N:
            mean = functions._multinomial_mean_counts(w, n)
            exact = [n * Fraction(v) / sum(map(Fraction, w)) for v in w]
            assert sum(mean) == n and all(abs(c - e) < 1 for c, e in zip(mean, exact, strict=True))
    # The sum of the weights overflows in double arithmetic for the last two
    # vectors only; the ratio 1 / (1 + 1e-20) rounds to 1.
    overflow = [w for w in weights if math.isinf(_double_sum(w))]
    assert overflow == [(1e308, 1e308), (_LARGEST_DOUBLE, 1.0, _LARGEST_DOUBLE)]
    assert 1.0 / (1.0 + 1e-20) == 1.0 and 1.0 / (1.0 + 1e-300) == 1.0
    # The counts 2^63 + 2^63 wrap to 0 in u64 arithmetic.
    assert (2**63 + 2**63) % 2**64 == 0


def test_multinomial_poles_are_tagged_by_rule():
    tags = functions._multinomial_logpmf_tags
    assert tags((0.3, 0.7), 10.0, (3.0, 7.0)) == []
    assert tags((0.3, 0.7), 10.0, (4.0, 7.0)) == [POLE]  # adds up to 11
    assert tags((0.0, 1.0, 2.0), 5.0, (0.0, 2.0, 3.0)) == []
    assert tags((0.0, 1.0, 2.0), 5.0, (5.0, 0.0, 0.0)) == [POLE]  # weight 0
    assert tags((0.3, 0.7), 0.0, (0.0, 0.0)) == []
    assert tags((1.0, 1.0), 0.0, (2.0**63, 2.0**63)) == [POLE]
    poles = [pt for pt in _MULTINOMIAL_GRID if tags(*pt)]
    assert len(poles) == 192
    # One extra trial at each of the 15 x 12 (w, n), the wrapping point, and
    # the 11 points with all n >= 1 trials in the category of weight 0.
    assert len(poles) == 15 * 12 + 1 + 11
    with mpmath.workdps(30):
        for pt in poles[:5]:
            assert functions._mp_multinomial_pmf(*_mp_multinomial(*pt)) == 0
            with pytest.raises(ValueError):
                functions._mp_multinomial_logpmf(*_mp_multinomial(*pt))
    for bad in ((1.0,), (0.0, 0.0), (1.0, -1.0)):
        with pytest.raises(ValueError):
            functions._multinomial_weights(bad)
    with pytest.raises(ValueError):
        functions._multinomial_counts((1.0, 1.0), 2.0, (1.5, 0.5))
    with pytest.raises(ValueError):
        functions._multinomial_counts((1.0, 1.0), 2.0, (1.0, 1.0, 0.0))


def test_multinomial_pmf_matches_the_exact_product_for_small_n():
    # Up to n = 171: n! / prod x_i! prod (w_i / S)^x_i in exact fractions,
    # rounded once (Python rounds a fraction correctly, subnormals included),
    # equals the route's double; the log route equals the log of the exact
    # value (at 2400 bits, enough for 1 / (1 + 1e-300)).
    checked = 0
    with mpmath.workdps(50):
        for w, n, x in _MULTINOMIAL_GRID:
            if n > 171:
                continue
            exact = _multinomial_exact_pmf(w, n, x)
            assert to_f64(functions._mp_multinomial_pmf(*_mp_multinomial(w, n, x))) == float(exact)
            if exact > 0:
                ours = functions._mp_multinomial_logpmf(*_mp_multinomial(w, n, x))
                with mpmath.workprec(2400):
                    log_exact = mpmath.log(mpmath.mpf(exact.numerator)) - mpmath.log(
                        mpmath.mpf(exact.denominator)
                    )
                assert ours == log_exact == 0 or close(ours, log_exact, digits=45)
            checked += 1
    assert checked == 538


def test_multinomial_pmf_sums_to_one_for_small_n():
    # Over every count vector adding up to n (n <= 5), the route's pmf sums to 1.
    with mpmath.workdps(50):
        for w in functions._MULTINOMIAL_W:
            for n in (1, 2, 5):
                vectors = [x for x in itertools.product(range(n + 1), repeat=len(w)) if sum(x) == n]
                if len(vectors) > 3000:
                    continue
                total = mpmath.fsum(
                    functions._mp_multinomial_pmf(*_mp_multinomial(w, n, x)) for x in vectors
                )
                assert close(total, 1, digits=45)


def test_multinomial_pmf_matches_the_binomial_route_and_the_chain_of_binomials():
    # Two categories: the binom_pmf route at p = w_0 / S. More: the product of
    # conditional binomials, category by category (x_i successes out of the
    # trials left, with probability w_i over the weights left), each from
    # loggamma at 60 digits. Both are independent of the route's log1p ratios.
    with mpmath.workdps(60):
        for w, n, x in _MULTINOMIAL_GRID:
            if not functions.multinomial_on_support(w, n, x):
                continue
            weights = [Fraction(v) for v in w]
            ours = functions._mp_multinomial_pmf(*_mp_multinomial(w, n, x))
            if len(w) == 2 and all(weights):
                ratio = weights[0] / sum(weights)
                with mpmath.extraprec(1100):
                    p = functions._mp_frac(ratio)
                    other = functions._mp_binom_pmf(mpmath.mpf(n), p, mpmath.mpf(x[0]))
                assert close(ours, other, digits=50) or ours == other == 0
                continue
            value = mpmath.mpf(1)
            with mpmath.extraprec(200):
                left_trials, left_weight = int(n), sum(weights)
                for v, c in zip(weights, x, strict=True):
                    c = int(c)
                    if left_trials == 0:
                        break
                    if v == left_weight:
                        assert c == left_trials
                        break
                    q = functions._mp_frac(v / left_weight)
                    log_term = (
                        mpmath.loggamma(left_trials + 1)
                        - mpmath.loggamma(c + 1)
                        - mpmath.loggamma(left_trials - c + 1)
                        + (c * mpmath.log(q) if c else 0)
                        + (left_trials - c) * mpmath.log1p(-q)
                    )
                    value *= mpmath.exp(log_term)
                    left_trials -= c
                    left_weight -= v
            assert close(ours, value, digits=45) or to_f64(ours) == to_f64(value) == 0


def _two_sum(a: float, b: float) -> tuple[float, float]:
    s = a + b
    t = s - a
    return s, (a - (s - t)) + (b - t)


# stirlerr(m) = log m! - (m + 1/2) log m + m - log(2 pi) / 2 for m = 1..15,
# correctly rounded (the table of Loader's method); the series above.
_STIRLERR_TABLE = {}
with mpmath.workdps(40):
    for _m in range(1, 16):
        _STIRLERR_TABLE[_m] = to_f64(
            mpmath.loggamma(_m + 1)
            - (_m + mpmath.mpf(1) / 2) * mpmath.log(_m)
            + _m
            - mpmath.log(2 * mpmath.pi) / 2
        )


def _stirlerr(m: float) -> float:
    if m <= 15:
        return _STIRLERR_TABLE[int(m)]
    mm = m * m
    return (1 / 12 - (1 / 360 - (1 / 1260 - (1 / 1680 - 1 / (1188 * mm)) / mm) / mm) / mm) / m


def _bd0(x: float, mean: tuple[float, float]) -> float:
    """Loader's deviance x log(x / M) + M - x >= 0 with M = mean[0] + mean[1]
    (a double-double): the series (x - M) v + 2 x sum v^(2j+1) / (2j + 1) in
    v = (x - M) / (x + M) for |v| < 1/2, with its leading term
    (x - M)^2 / (x + M) in double-double arithmetic (Loader switches at 0.1,
    which costs up to about x 2^-53 in x log(x / M) just above it), the
    direct form elsewhere, where bd0 >= 0.43 x."""
    hi, lo = mean
    d_hi, d_err = _two_sum(x, -hi)
    d_hi, d_lo = _two_sum(d_hi, d_err - lo)
    if abs(d_hi) < 0.5 * (x + hi):
        sq_hi = d_hi * d_hi
        sq_lo = math.fma(d_hi, d_hi, -sq_hi) + 2 * d_hi * d_lo
        den_hi, den_err = _two_sum(x, hi)
        den_lo = den_err + lo
        s_hi = sq_hi / den_hi
        s_lo = (math.fma(-s_hi, den_hi, sq_hi) + sq_lo - s_hi * den_lo) / den_hi
        terms = [s_hi, s_lo]
        v = d_hi / den_hi
        ej = 2 * x * v
        v2 = v * v
        j = 1
        while True:
            ej *= v2
            term = ej / (2 * j + 1)
            if abs(term) <= 2.0**-60 * s_hi:
                return math.fsum(terms)
            terms.append(term)
            j += 1
    return x * math.log(x / hi) + (hi - x) + lo


def _careful_multinomial_logpmf(w, n, x) -> float:
    """log pmf in double arithmetic as the tolerance reasons describe it: the
    weights scaled by a power of 2 (so their sum cannot overflow), S and every
    n w_i / S as double-double values (fma for the exact remainders), and
    Loader's form summed with fsum. -inf off the support."""
    if not functions.multinomial_on_support(w, n, x):
        return -math.inf
    if n == 0:
        return 0.0
    exponent = math.frexp(max(w))[1]
    # Times a power of 2; a weight below 2^-1000 of the largest goes the log
    # route below instead (scaling it could lose bits or underflow).
    tiny = [v > 0 and math.frexp(v)[1] - exponent < -1000 for v in w]
    scaled = [0.0 if t else math.ldexp(v, -exponent) for v, t in zip(w, tiny, strict=True)]
    assert all(t or math.ldexp(s, exponent) == v for s, v, t in zip(scaled, w, tiny, strict=True))
    s_hi, s_lo = 0.0, 0.0
    for v in scaled:
        s_hi, e = _two_sum(s_hi, v)
        s_lo += e
    s_hi, s_lo = _two_sum(s_hi, s_lo)
    terms = [_stirlerr(n), math.log(2 * math.pi * n) / 2]
    for v, c, t, orig in zip(scaled, x, tiny, w, strict=True):
        if t:
            # p_i < 2^-1000, with log p_i from the exponents (S leaves the tiny
            # weights out: they change it by less than 2^-1000 relative). The
            # term is -n p_i (maybe subnormal), which matters only where log pmf
            # itself is that small, plus, for c > 0,
            # -bd0(c, n p_i) - (-n p_i) = c log(n / c) + c log p_i + c.
            mantissa, e_v = math.frexp(orig)
            log_p = math.fsum(
                (
                    math.log(mantissa),
                    (e_v - exponent) * math.log(2),
                    -math.log(s_hi),
                    -math.log1p(s_lo / s_hi),
                )
            )
            # n p_i scaled back by a power of 2: one rounding where it is subnormal.
            terms.append(-math.ldexp(n * mantissa / s_hi * (1 - s_lo / s_hi), e_v - exponent))
            if c > 0:
                terms.extend((c * math.log(n / c), c * log_p, c))
                terms.extend((-_stirlerr(c), -math.log(2 * math.pi * c) / 2))
            continue
        q = v / s_hi
        remainder = math.fma(-q, s_hi, v)  # v - q s_hi, exact
        correction = (remainder - q * s_lo) / s_hi
        m_hi = n * q
        m_lo = math.fma(n, q, -m_hi) + n * correction
        m_hi, m_lo = _two_sum(m_hi, m_lo)
        if c == 0:
            terms.extend((-m_hi, -m_lo))
        else:
            terms.extend((-_bd0(c, (m_hi, m_lo)), -_stirlerr(c), -math.log(2 * math.pi * c) / 2))
    return math.fsum(terms)


def test_multinomial_careful_method_matches_the_tolerance_reasons():
    # Loader's form with double-double means is within 2 ulps of log pmf at
    # every point on the support, and its exponential within the pmf tolerance
    # (relative, or relative to the smallest normal double); at a normal pmf,
    # |log pmf| <= 708.4, so exponentiating a correctly rounded log pmf costs at
    # most 708.4 2^-53 = 7.9e-14.
    worst_log, worst_pmf, worst_magnitude = 0.0, 0.0, 0.0
    with mpmath.workdps(50):
        for w, n, x in _MULTINOMIAL_GRID:
            careful = _careful_multinomial_logpmf(w, n, x)
            if functions._multinomial_logpmf_tags(w, n, x):
                assert careful == -math.inf
                continue
            ref_log = functions._mp_multinomial_logpmf(*_mp_multinomial(w, n, x))
            ref = to_f64(ref_log)
            worst_log = max(worst_log, abs(careful - ref) / max(abs(ref), 2.0**-1022))
            pmf_ref = to_f64(functions._mp_multinomial_pmf(*_mp_multinomial(w, n, x)))
            pmf = math.exp(careful)
            worst_pmf = max(worst_pmf, abs(pmf - pmf_ref) / max(pmf_ref, 2.0**-1022))
            if ref_log >= mpmath.log(mpmath.mpf(2.0**-1022)):
                worst_magnitude = max(worst_magnitude, -ref)
    assert worst_log <= 2 * 2.0**-52  # 3.7e-16
    assert worst_pmf <= 8.6e-14 < functions.MULTINOMIAL_PMF.tolerance
    assert 600 < worst_magnitude <= 708.4
    assert 708.4 * 2.0**-53 < 7.9e-14 < functions.MULTINOMIAL_PMF.tolerance


# find_peaks and argrelmax: every decision is checked against a second,
# brute-force reading of SciPy's documented definitions, and against SciPy
# itself on whole-number arrays, where SciPy's double arithmetic is exact.


def _brute_local_maxima(x):
    """Split x into maximal runs of equal samples; a run is a peak when it
    touches neither end and both neighbouring samples are smaller; its middle
    rounded down is the position."""
    peaks, start = [], 0
    while start < len(x):
        end = start
        while end + 1 < len(x) and x[end + 1] == x[start]:
            end += 1
        inside = start > 0 and end < len(x) - 1
        if inside and x[start - 1] < x[start] and x[end + 1] < x[start]:
            peaks.append((start + end) // 2)
        start = end + 1
    return peaks


def _brute_prominence(x, peak):
    """Prominence from the nearest strictly higher sample on each side (or the
    end): the base is the larger of the two interval minima."""
    higher_left = max((i for i in range(peak) if x[i] > x[peak]), default=-1)
    higher_right = min((i for i in range(peak + 1, len(x)) if x[i] > x[peak]), default=len(x))
    base = max(min(x[higher_left + 1 : peak + 1]), min(x[peak:higher_right]))
    return Fraction(x[peak]) - Fraction(base), base


def _brute_distance(x, peaks, distance):
    """Highest first; a peak is kept when no kept peak is closer than ceil(distance)."""
    kept = []
    for p in sorted(peaks, key=lambda p: x[p], reverse=True):
        if all(abs(p - k) >= math.ceil(distance) for k in kept):
            kept.append(p)
    return sorted(kept)


def _brute_find_peaks(x, height, threshold, distance, prominence):
    peaks = _brute_local_maxima(x)
    if not math.isnan(height):
        peaks = [p for p in peaks if x[p] >= height]
    if not math.isnan(threshold):
        t = Fraction(threshold)
        peaks = [
            p
            for p in peaks
            if Fraction(x[p]) - Fraction(x[p - 1]) >= t and Fraction(x[p]) - Fraction(x[p + 1]) >= t
        ]
    if not math.isnan(distance):
        peaks = _brute_distance(x, peaks, distance)
    if not math.isnan(prominence):
        peaks = [p for p in peaks if _brute_prominence(x, p)[0] >= Fraction(prominence)]
    return peaks


def _random_whole_arrays(seed, count=300):
    rng = random.Random(seed)
    for _ in range(count):
        n = rng.randrange(0, 30)
        yield tuple(float(rng.randrange(0, rng.choice((3, 6, 50)))) for _ in range(n))


def _untagged_find_peaks_points():
    return [c for c in functions.FIND_PEAKS.grid() if not functions._find_peaks_tags(*c)]


def test_find_peaks_positions_match_brute_force_on_grid():
    for x, *options in functions.FIND_PEAKS.grid():
        assert functions._find_peaks_exact(list(x), *options) == _brute_find_peaks(x, *options)


def test_find_peaks_matches_brute_force_and_scipy_on_whole_numbers():
    import numpy as np
    import scipy.signal as sg

    rng = random.Random(80)
    for x in _random_whole_arrays(80):
        h, t, p = (rng.choice((math.nan, float(rng.randrange(0, 5)))) for _ in range(3))
        peaks = functions._find_peaks_exact(list(x), h, t, math.nan, p)
        assert peaks == _brute_find_peaks(x, h, t, math.nan, p)
        kw = {
            k: v
            for k, v in (("height", h), ("threshold", t), ("prominence", p))
            if not math.isnan(v)
        }
        assert peaks == list(sg.find_peaks(np.array(x), **kw)[0]), (x, kw)
        heights = [x[k] for k in functions._local_maxima(list(x))]
        if len(set(heights)) == len(heights):
            d = float(rng.randrange(1, 5))
            got = functions._find_peaks_exact(list(x), math.nan, math.nan, d, math.nan)
            assert got == _brute_distance(x, _brute_local_maxima(x), d)
            assert got == list(sg.find_peaks(np.array(x), distance=d)[0]), (x, d)


def test_find_peaks_prominences_match_brute_force_and_scipy():
    import numpy as np
    import scipy.signal as sg

    for x in _random_whole_arrays(81):
        peaks = functions._local_maxima(list(x))
        exact = [functions._exact_prominence(list(x), k)[0] for k in peaks]
        assert exact == [_brute_prominence(x, k)[0] for k in peaks]
        if peaks:
            assert [float(e) for e in exact] == list(sg.peak_prominences(np.array(x), peaks)[0])


def test_find_peaks_mpmath_prominences_are_correctly_rounded():
    # The mpmath route subtracts at 50 and 100 digits; the exact fraction,
    # rounded once by Python, must give the same double on every grid point.
    for x, *options in functions.FIND_PEAKS.grid():
        for dps in (50, 100):
            with mpmath.workdps(dps):
                peaks, proms = functions._mp_find_peaks(list(x), *options)
                assert [to_f64(v) for v in proms] == [
                    float(_brute_prominence(x, k)[0]) for k in peaks
                ]


def test_find_peaks_scale_bounds_a_double_subtraction():
    # Rule C's scale: |x_peak| + |base| bounds the error of computing the
    # prominence as one double subtraction by 2^-53 s, and the scale is the
    # one the generator writes.
    for x, *options in functions.FIND_PEAKS.grid():
        scales = functions._find_peaks_scales(x, *options)["prominences"]
        peaks = functions._find_peaks_exact(list(x), *options)
        assert len(scales) == len(peaks)
        for k, s in zip(peaks, scales, strict=True):
            exact, base = _brute_prominence(x, k)
            assert s == abs(x[k]) + abs(base)
            assert abs(Fraction(x[k] - base) - exact) <= Fraction(s) / 2**53


def test_find_peaks_near_threshold_tags():
    tiny = 2.0**-60
    nan = math.nan
    tags = functions._find_peaks_tags
    assert tags((0.0, 1.0, tiny), nan, 1.0, nan, nan) == [functions.NEAR_THRESHOLD]
    assert tags((tiny, 1.0, tiny), nan, nan, nan, 1.0) == [functions.NEAR_THRESHOLD]
    # Exact differences are never near: 1 - 0.5 is a double.
    assert tags((0.0, 1.0, 0.5), nan, 0.5, nan, nan) == []
    # Far from the limit, or no limit set.
    assert tags((0.0, 1.0, tiny), nan, 0.5, nan, nan) == []
    assert tags((0.0, 1.0, tiny), nan, nan, nan, nan) == []
    # Exactly two points of the grid are tagged.
    grid = functions.FIND_PEAKS.grid()
    assert len(grid) - len(_untagged_find_peaks_points()) == 2


def test_find_peaks_distance_rejects_equal_heights():
    with pytest.raises(ValueError, match="equal peak heights"):
        functions._find_peaks_exact([0.0, 1.0, 0.0, 1.0, 0.0], math.nan, math.nan, 2.0, math.nan)


def test_find_peaks_scipy_agrees_at_every_untagged_point():
    for c in _untagged_find_peaks_points():
        peaks, proms = functions._mp_find_peaks(list(c[0]), *c[1:])
        sc_peaks, sc_proms = functions._sc_find_peaks(list(c[0]), *c[1:])
        assert peaks == sc_peaks
        assert [to_f64(v) for v in proms] == [float(v) for v in sc_proms]


def _brute_argrelmax(x):
    """argrelmax order 1, mode clip, by padding each end with a copy of itself
    (a sample is never greater than itself)."""
    padded = [x[0], *x, x[-1]] if x else []
    return [
        i - 1
        for i in range(1, len(padded) - 1)
        if padded[i] > padded[i - 1] and padded[i] > padded[i + 1]
    ]


def test_argrelmax_matches_padding_route_and_scipy():
    import numpy as np
    import scipy.signal as sg

    arrays = [c[0] for c in functions.ARGRELMAX.grid()] + list(_random_whole_arrays(82))
    for x in arrays:
        got = functions._mp_argrelmax(list(x))
        assert got == _brute_argrelmax(x)
        assert got == list(sg.argrelmax(np.array(x, dtype=float), order=1)[0]), x


# Windows (get_window, hann): the formulas are evaluated with cospi and sinpi
# on exact rational positions; the independent routes below use mpmath.cos and
# sin of pi times the position, products and identities, a quadrature and
# power series.

_WINDOW_LENGTHS = (*range(2, 21), 32, 33, 64, 65)


def _window_independent(name, length, n):
    """Sample n of the symmetric window of `length` >= 2 by a second route."""
    pi = mpmath.pi
    x = mpmath.mpf(2 * n) / (length - 1) - 1
    d = min(n, length - 1 - n)
    if name in functions._COSINE_SUMS:
        a = [mpmath.mpf(c) for c in functions._COSINE_SUMS[name]]
        # The angle 2 pi n / (L - 1) from 0, so the odd terms change sign.
        t = 2 * pi * n / (length - 1)
        return mpmath.fsum((-1) ** k * a[k] * mpmath.cos(k * t) for k in range(len(a)))
    if name == "boxcar":
        return mpmath.mpf(1)
    if name == "bartlett":
        # SciPy's two branches.
        r = Fraction(2 * n, length - 1)
        return mpmath.mpf(r if n <= Fraction(length - 1, 2) else 2 - r)
    if name == "triang":
        # SciPy's construction: half, then mirrored.
        half = (length + 1) // 2
        if length % 2 == 0:
            w = [Fraction(2 * k - 1, length) for k in range(1, half + 1)]
            w = w + w[::-1]
        else:
            w = [Fraction(2 * k, length + 1) for k in range(1, half + 1)]
            w = w + w[-2::-1]
        return mpmath.mpf(w[n].numerator) / w[n].denominator
    if name == "parzen":
        # (1 - 6 a^2 (1 - a)) inside, 2 (1 - a)^3 outside, a = |u| / (L/2).
        u = abs(mpmath.mpf(2 * n - (length - 1)) / 2)
        a = u / (mpmath.mpf(length) / 2)
        return 1 - 6 * a**2 * (1 - a) if u <= mpmath.mpf(length - 1) / 4 else 2 * (1 - a) ** 3
    if name == "bohman":
        # The autocorrelation of one cosine lobe on [-1/2, 1/2], normalised.
        s = abs(x)
        if s == 1:
            return mpmath.mpf(0)
        lobe = mpmath.quad(lambda t: mpmath.cos(pi * t) * mpmath.cos(pi * (t + s)), [-0.5, 0.5 - s])
        return 2 * lobe
    if name == "barthann":
        f = abs(mpmath.mpf(n) / (length - 1) - mpmath.mpf(1) / 2)
        return (
            mpmath.mpf("0.62")
            - mpmath.mpf("0.48") * f
            + mpmath.mpf("0.38") * mpmath.cos(2 * pi * f)
        )
    if name == "cosine":
        # cos of the angle measured from the centre.
        return mpmath.cos(pi / 2 - pi * (2 * n + 1) / (2 * length))
    if name == "lanczos":
        return mpmath.sinc(pi * x)
    if name == "tukey":
        alpha = mpmath.mpf(functions._TUKEY_ALPHA)
        if 2 * d >= alpha * (length - 1):
            return mpmath.mpf(1)
        # sin^2 form of 1/2 (1 + cos(pi (2 d / (alpha (L - 1)) - 1))).
        return mpmath.sin(pi * d / (alpha * (length - 1))) ** 2
    if name in ("gaussian", "exponential"):
        u = mpmath.mpf(2 * n - (length - 1)) / 2
        if name == "gaussian":
            z = u * u / (2 * mpmath.mpf(functions._GAUSSIAN_STD) ** 2)
        else:
            z = abs(u) / mpmath.mpf(functions._EXPONENTIAL_TAU)
        # Power series of exp(-z), every term exact to the working precision.
        return mpmath.nsum(lambda k: (-z) ** k / mpmath.factorial(k), [0, mpmath.inf])
    if name == "kaiser":
        beta = mpmath.mpf(functions._KAISER_BETA)

        def i0(t):
            return mpmath.nsum(
                lambda k: (t / 2) ** (2 * k) / mpmath.factorial(k) ** 2, [0, mpmath.inf]
            )

        return i0(beta * mpmath.sqrt(1 - x * x)) / i0(beta)
    raise AssertionError(name)


def test_windows_match_independent_routes():
    with mpmath.workdps(50):
        for name in functions._WINDOWS:
            for length in _WINDOW_LENGTHS:
                for n in range(length):
                    got, _ = functions._window_sample(name, length, n)
                    want = _window_independent(name, length, n)
                    assert abs(got - want) <= mpmath.mpf(10) ** -40, (name, length, n)


def test_hann_is_sine_squared():
    with mpmath.workdps(50):
        for length in _WINDOW_LENGTHS:
            for n in range(length):
                got, _ = functions._window_sample("hann", length, n)
                want = mpmath.sin(mpmath.pi * n / (length - 1)) ** 2
                assert abs(got - want) <= mpmath.mpf(10) ** -45


def test_window_length_rules():
    with mpmath.workdps(30):
        for name in functions._WINDOWS:
            assert functions._window(name, 0, False) == []
            assert functions._window(name, 0, True) == []
            assert functions._window(name, 1, False) == [(1, 1)]
            with pytest.raises(ValueError, match="periodic window of length 1"):
                functions._window(name, 1, True)
            # Periodic: the symmetric window one longer, without its last sample.
            for m in (2, 5, 8):
                assert functions._window(name, m, True) == functions._window(name, m + 1, False)[:m]
    with pytest.raises(ValueError, match="bad inputs"):
        functions._window_args(2.5, 4.0, 0.0)
    with pytest.raises(ValueError, match="bad inputs"):
        functions._hann_args(4.0, 0.5)
    with pytest.raises(ValueError, match="unknown window"):
        functions._window_sample("dpss", 4, 1)


def test_window_exact_zeros_are_exact():
    # Ends that are exactly 0 must not come out as a tiny residue (which would
    # differ between 50 and 100 digits).
    for dps in (50, 100):
        with mpmath.workdps(dps):
            for name in ("hann", "blackman", "barthann", "bohman", "lanczos", "tukey", "bartlett"):
                v, _ = functions._window_sample(name, 9, 0)
                assert v == 0, name


def _careful_rational(name, length, n):
    """A careful double evaluation of a rational window: integers exact, one
    division, then a few roundings."""
    d = min(n, length - 1 - n)
    if name == "boxcar":
        return 1.0
    if name == "bartlett":
        return (2 * d) / (length - 1)
    if name == "triang":
        return (2 * d + 1) / length if length % 2 == 0 else (2 * d + 2) / (length + 1)
    u2 = abs(2 * n - (length - 1))  # 2 |u|, exact
    a = u2 / length
    if 2 * u2 <= length - 1:
        return 1 - 6 * a * a * (1 - a)
    b = (length - u2) / length  # 1 - a from integers
    return 2 * b * b * b


def test_window_scale_bounds_a_double_evaluation():
    # Rule C's scale: SciPy's double evaluation of each transcendental window,
    # and a careful double evaluation of each rational one, stay within a few
    # 2^-53 max(|r|, s) for every length up to 300, both symmetries.
    import scipy.signal as sg

    lengths = (*range(2, 41), 63, 64, 65, 100, 101, 127, 128, 200, 255, 256, 299, 300)
    rational = ("boxcar", "bartlett", "triang", "parzen")
    worst = {}
    with mpmath.workdps(30):
        for name in functions._WINDOWS:
            for m in lengths:
                for periodic in (False, True):
                    pts = functions._window(name, m, periodic)
                    if name in rational:
                        length = m + 1 if periodic else m
                        got = [_careful_rational(name, length, n) for n in range(m)]
                    else:
                        arg = functions._scipy_window_arg(name)
                        got = list(sg.get_window(arg, m, fftbins=periodic))
                    for (v, s), y in zip(pts, got, strict=True):
                        r = to_f64(v)
                        e = abs(y - r) / max(abs(r), float(s), 2.2e-308)
                        worst[name] = max(worst.get(name, 0.0), e)
    for name, e in worst.items():
        assert e <= 2.0**-48, (name, e / 2.0**-53)


def test_window_scales_are_the_written_ones():
    with mpmath.workdps(30):
        for window, m, periodic in functions.GET_WINDOW.grid():
            name, length, per = functions._window_args(window, m, periodic)
            got = functions._get_window_scales(window, m, periodic)["w"]
            assert got == [float(s) for _, s in functions._window(name, length, per)]
            if name in ("boxcar", "bartlett", "triang", "parzen", "gaussian", "exponential"):
                assert got == [abs(float(v)) for v, _ in functions._window(name, length, per)]
        for m, sym in functions.HANN.grid():
            got = functions._hann_scales(m, sym)["w"]
            assert len(got) == int(m)
            for (v, s), n in zip(
                functions._window("hann", int(m), not sym), range(int(m)), strict=True
            ):
                if int(m) == 1:
                    assert s == 1
                    continue
                length = int(m) if sym else int(m) + 1
                x = mpmath.mpf(2 * n) / (length - 1) - 1
                c = mpmath.cos(mpmath.pi * x)
                want = (1 + abs(c) + abs(mpmath.pi * x * mpmath.sin(mpmath.pi * x))) / 2
                assert abs(s - want) <= mpmath.mpf(10) ** -25


def _within_rule_c(values, reference, scales, tol):
    return len(values) == len(reference) and all(
        abs(v - r) <= tol * max(abs(r), s)
        for v, r, s in zip(values, reference, scales, strict=True)
    )


def test_window_scipy_agrees_at_every_point():
    for spec, scales in (
        (functions.GET_WINDOW, functions._get_window_scales),
        (functions.HANN, functions._hann_scales),
    ):
        for args in spec.grid():
            with mpmath.workdps(50):
                ref = [to_f64(v) for v in spec.mpmath_fn(*[mpmath.mpf(a) for a in args])]
            got = [float(v) for v in spec.scipy_fn(*args)]
            assert _within_rule_c(got, ref, scales(*args)["w"], spec.tolerance), (spec.name, args)


def test_kaiser_bessel_derived_scale_bounds_scipy():
    spec, worst = functions.KAISER_BESSEL_DERIVED, 0.0
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == 32
    for args in grid:
        with mpmath.workdps(50):
            ref = [to_f64(v) for v in spec.mpmath_fn(*map(mpmath.mpf, args))]
        scales = spec.scale_fn(*args)["w"]
        got = zip(spec.scipy_fn(*args), ref, scales, strict=True)
        worst = max(worst, *(abs(v - r) / max(abs(r), s) for v, r, s in got))
    assert worst <= 2.0**-48, worst / 2.0**-53
    assert spec.tolerance == 1e-13


def test_kaiser_bessel_derived_matches_an_integral_route():
    # I0(t) = (1/pi) int_0^pi exp(t cos u) du instead of mpmath.besseli, the squares summed from
    # the other end (w_i^2 + w_(i + M/2)^2 = 1, the Princen-Bradley condition), and beta = 0, where
    # w_i^2 = (i + 1) / (M/2 + 1).
    with mpmath.workdps(30):
        for m, beta in functions.KAISER_BESSEL_DERIVED.grid():
            w = functions._mp_kaiser_bessel_derived(m, beta)
            half = int(m) // 2
            assert len(w) == 2 * half
            assert w == w[::-1]
            if beta == 0:
                assert all(
                    close(w[i] ** 2, mpmath.mpf(i + 1) / (half + 1), 25) for i in range(half)
                )
            if m > 16:
                continue
            args = [
                beta * mpmath.sqrt(1 - (mpmath.mpf(2 * i) / half - 1) ** 2) for i in range(half + 1)
            ]
            nodes = mpmath.linspace(0, mpmath.pi, 5)
            k = [mpmath.quad(lambda u, t=t: mpmath.exp(t * mpmath.cos(u)), nodes) for t in args]
            for i in range(half):
                assert close(1 - w[i] ** 2, mpmath.fsum(k[i + 1 :]) / mpmath.fsum(k), 20)
                assert close(w[i] ** 2 + w[i + half] ** 2, mpmath.mpf(1), 25)


def test_kaiser_bessel_derived_finding_values():
    # 253: the reference values, and the crate's fail.
    with mpmath.workdps(50):
        w = [to_f64(v) for v in functions._mp_kaiser_bessel_derived(4, 8.6)]
    assert w == [0.03645507165884399, 0.999335292957448, 0.999335292957448, 0.03645507165884399]
    scales = functions._kaiser_bessel_derived_scales(4.0, 8.6)["w"]
    assert not _within_rule_c([0.6876110400749931, 0.0, 0.0, 0.0], w, scales, 1e-13)
    with pytest.raises(ValueError):
        functions._mp_kaiser_bessel_derived(5, 8.6)

    # scirs2-signal's get_window fixes these (window/mod.rs); the grid uses them.
    assert functions._KAISER_BETA == 8.6
    assert functions._GAUSSIAN_STD == 1.0
    assert functions._TUKEY_ALPHA == 0.5
    assert functions._EXPONENTIAL_TAU == 2.0
    assert functions._scipy_window_arg("hann") == "hann"
    assert functions._scipy_window_arg("exponential") == ("exponential", None, 2.0)
    assert len(functions._WINDOWS) == 18


# Hilbert transform: the dataset's route is a circular convolution with the
# closed-form discrete Hilbert kernel; the independent route is finding 091's,
# the direct DFT with the spectrum filter and the inverse DFT.


def _hilbert_dft(x):
    """scipy.signal.hilbert's definition by direct DFT at the working precision."""
    n = len(x)
    xs = [mpmath.mpf(v) for v in x]
    spectrum = [
        mpmath.fsum(xs[m] * mpmath.expjpi(mpmath.mpf(-2 * k * m) / n) for m in range(n))
        for k in range(n)
    ]
    h = [1 if k == 0 or 2 * k == n else 2 if 2 * k < n else 0 for k in range(n)]
    return [
        mpmath.fsum(h[k] * spectrum[k] * mpmath.expjpi(mpmath.mpf(2 * k * j) / n) for k in range(n))
        / n
        for j in range(n)
    ]


def _hilbert_random_signals():
    rng = random.Random(82)
    lengths = (*range(1, 41), 63, 64, 65, 100, 101, 127, 128, 255, 256, 299, 300)
    for n in lengths:
        yield tuple(rng.gauss(0, 1) for _ in range(n))
        # A large offset, so the imaginary part is small against the scale.
        yield tuple(1e6 + rng.uniform(-1, 1) for _ in range(n))


def test_hilbert_kernel_matches_the_sum_of_sines():
    with mpmath.workdps(50):
        for n in range(1, 41):
            for m, g in enumerate(functions._hilbert_kernel(n), start=1):
                want = (
                    2
                    * mpmath.fsum(
                        mpmath.sin(2 * mpmath.pi * k * m / n) for k in range(1, (n + 1) // 2)
                    )
                    / n
                )
                assert abs(g - want) <= mpmath.mpf(10) ** -45, (n, m)
                if n % 2 == 0 and m % 2 == 0:
                    assert g == 0


def test_hilbert_matches_the_direct_dft_route():
    signals = [x for (x,) in functions.HILBERT.grid()]
    signals += [x for x in _hilbert_random_signals() if len(x) <= 65]
    with mpmath.workdps(50):
        for x in signals:
            got = functions._mp_hilbert([mpmath.mpf(v) for v in x])
            want = _hilbert_dft(x)
            size = 1 + sum(abs(mpmath.mpf(v)) for v in x)
            for g, w in zip(got, want, strict=True):
                assert abs(g - w) <= mpmath.mpf(10) ** -40 * size, (len(x), x[:3])


def test_hilbert_real_part_is_the_input_and_zeros_are_exact():
    # The real part is x itself, and an imaginary part that is exactly 0 must
    # not come out as a residue that differs between 50 and 100 digits.
    for dps in (50, 100):
        with mpmath.workdps(dps):
            for n in (1, 2, 5, 6, 12, 33, 64):
                const = functions._mp_hilbert([mpmath.mpf(1)] * n)
                assert all(z.imag == 0 and z.real == 1 for z in const), n
                alt = functions._mp_hilbert([mpmath.mpf((-1) ** k) for k in range(n)])
                if n % 2 == 0:
                    assert all(z.imag == 0 for z in alt), n
                for x in functions._hilbert_signals(n):
                    z = functions._mp_hilbert([mpmath.mpf(v) for v in x])
                    assert [float(v.real) for v in z] == list(x)
    with pytest.raises(ValueError, match="empty"):
        functions._mp_hilbert([])


def test_hilbert_finding_091_values():
    # Finding 091's table (the true values of its Expected section).
    with mpmath.workdps(50):
        z = functions._mp_hilbert([mpmath.mpf(1), 0, 0])
        assert [to_f64(v.imag) for v in z] == [0.0, 0.5773502691896257, -0.5773502691896257]
        z = functions._mp_hilbert([mpmath.mpf(k) for k in range(1, 6)])
        assert [to_f64(v.imag) for v in z] == [
            1.7013016167040798,
            -1.3763819204711736,
            -0.6498393924658127,
            -1.3763819204711736,
            1.7013016167040798,
        ]


def _hilbert_rule_c_error(got, ref, scale):
    return abs(got - ref) / max(abs(ref), scale, 2.2e-308)


def test_hilbert_scale_bounds_a_double_evaluation():
    # Rule C's scale: SciPy's FFT evaluation stays within a few 2^-53 of
    # max(|r|, s) on the grid and on random signals up to length 300, also
    # with a large offset (imaginary parts far below the scale).
    import scipy.signal as sg

    signals = [x for (x,) in functions.HILBERT.grid()] + list(_hilbert_random_signals())
    worst = 0.0
    with mpmath.workdps(30):
        for x in signals:
            ref = functions._mp_hilbert([mpmath.mpf(v) for v in x])
            (s,) = set(functions._hilbert_scales(x)["z"])
            got = sg.hilbert(list(x))
            for g, r in zip(got, ref, strict=True):
                r = complex(to_f64(r.real), to_f64(r.imag))
                worst = max(worst, _hilbert_rule_c_error(complex(g), r, s))
    assert worst <= 2.0**-48, worst / 2.0**-53


def test_hilbert_scales_are_the_written_ones():
    for (x,) in functions.HILBERT.grid():
        got = functions._hilbert_scales(x)["z"]
        assert len(got) == len(x)
        want = math.fsum(abs(v) for v in x)
        assert all(s == want for s in got), x


def test_hilbert_grid_has_the_described_shape():
    grid = [x for (x,) in functions.HILBERT.grid()]
    assert len(grid) == len(set(grid)) == 157
    assert sorted({len(x) for x in grid}) == [*range(1, 18), 32, 33, 64]
    assert all(len(functions._hilbert_signals(n)) == 8 for n in (3, 64))
    # The scaled signals are the decimals times exact powers of two.
    dec, big, tiny = functions._hilbert_signals(33)[5:]
    assert all(b == d * 2.0**996 and t == d * 2.0**-1000 for d, b, t in zip(dec, big, tiny))
    # Every nonzero sample stays a normal double, so the scaling is exact.
    assert min(abs(v) for v in tiny if v) >= 2.0**-1022


def test_hilbert_scipy_agrees_at_every_point():
    spec = functions.HILBERT
    for (x,) in spec.grid():
        with mpmath.workdps(50):
            ref = [
                complex(to_f64(z.real), to_f64(z.imag))
                for z in spec.mpmath_fn(list(map(mpmath.mpf, x)))
            ]
        got = [complex(v) for v in spec.scipy_fn(list(x))]
        s = functions._hilbert_scales(x)["z"]
        assert len(got) == len(ref)
        assert all(
            abs(g - r) <= spec.tolerance * max(abs(r), si)
            for g, r, si in zip(got, ref, s, strict=True)
        ), x


def test_envelope_matches_the_direct_dft_route():
    signals = [x for (x,) in functions.ENVELOPE.grid()]
    with mpmath.workdps(50):
        for x in signals:
            got = functions._mp_envelope([mpmath.mpf(v) for v in x])
            size = sum(abs(mpmath.mpf(v)) for v in x)
            for g, w in zip(got, _hilbert_dft(x), strict=True):
                assert abs(g - abs(w)) <= mpmath.mpf(10) ** -40 * size, (len(x), x[:3])


def test_envelope_grid_and_scale():
    grid = [x for (x,) in functions.ENVELOPE.grid()]
    assert len(grid) == len(set(grid)) == 104
    assert {len(x) for x in grid} == set(functions._ENVELOPE_LENGTHS)
    assert set(functions.ENVELOPE.grid()) <= set(functions.HILBERT.grid())
    worst = 0.0
    for x in grid:
        scales = functions._envelope_scales(x)["y"]
        assert scales == [math.fsum(map(abs, x))] * len(x)
        with mpmath.workdps(50):
            ref = _doubles(functions._mp_envelope([mpmath.mpf(v) for v in x]))
        worst = max(worst, *map(_rule_c, functions._sc_envelope(list(x)), ref, scales))
    assert worst <= 2.0**-48, worst / 2.0**-53


# The Wiener filter on the spectrum: the dataset's route takes the powers from the
# autocorrelation and convolves; the independent route is the direct DFT, bin by bin.


def _wiener_spectrum_dft(x, noise):
    n = len(x)
    turn = [mpmath.expjpi(mpmath.mpf(2 * m) / n) for m in range(n)]
    filtered = []
    for k in range(n):
        xk = mpmath.fsum(x[m] * mpmath.conj(turn[k * m % n]) for m in range(n))
        filtered.append(xk * abs(xk) ** 2 / (abs(xk) ** 2 + noise))
    return [mpmath.fsum(filtered[k] * turn[k * j % n] for k in range(n)) / n for j in range(n)]


def _wiener_random_inputs():
    rng = random.Random(146)
    for n in range(1, 41):
        yield tuple(rng.gauss(0, 1) for _ in range(n)), 10 ** rng.uniform(-3, 3)
        yield tuple(100 + rng.uniform(-1, 1) for _ in range(n)), 10 ** rng.uniform(-3, 3)


def test_wiener_spectrum_matches_the_direct_dft_route():
    points = [*functions.WIENER_SPECTRUM.grid(), *_wiener_random_inputs()]
    with mpmath.workdps(50):
        for x, noise in points:
            xs = [mpmath.mpf(v) for v in x]
            got = functions._mp_wiener_spectrum(xs, mpmath.mpf(noise))
            want = _wiener_spectrum_dft(xs, mpmath.mpf(noise))
            size = sum(map(abs, xs))
            for g, w in zip(got, want, strict=True):
                assert abs(g - w) <= mpmath.mpf(10) ** -40 * size, (len(x), noise)
        # An impulse has the power 1 in every bin, so the output is the impulse times one gain.
        got = functions._mp_wiener_spectrum([mpmath.mpf(1), mpmath.mpf(0), mpmath.mpf(0)], 3)
        assert got == [0.25, 0, 0]
        with pytest.raises(ValueError, match="no noise"):
            functions._mp_wiener_spectrum([mpmath.mpf(1)], 0)
        with pytest.raises(ValueError, match="empty"):
            functions._mp_wiener_spectrum([], 1)


def test_wiener_spectrum_scale_bounds_a_double_evaluation():
    points = functions.WIENER_SPECTRUM.grid()
    assert len(points) == len(set(points)) == 110
    assert {len(x) for x, _ in points} == {*range(1, 10), 12, 15, 16, 17, 33}
    worst = 0.0
    for x, noise in [*points, *_wiener_random_inputs()]:
        scales = functions._wiener_spectrum_scales(x, noise)["y"]
        assert scales == [math.fsum(map(abs, x))] * len(x)
        with mpmath.workdps(50):
            xs = [mpmath.mpf(v) for v in x]
            ref = _doubles(functions._mp_wiener_spectrum(xs, mpmath.mpf(noise)))
        got = functions._sc_wiener_spectrum(list(x), noise)
        worst = max(worst, *map(_rule_c, got, ref, scales))
    assert worst <= 2.0**-48, worst / 2.0**-53


# The noise filters with the variance of the noise (part 150). The dataset's route is the direct DFT;
# the independent one takes the powers of each estimate from its autocorrelation and convolves the noisy
# signal with the impulse response of the gains.


def _powers_by_autocorrelation(x, size):
    n = len(x)
    r = [mpmath.fsum(x[j] * x[j + m] for j in range(n - m)) for m in range(n)]
    cos = [mpmath.cospi(mpmath.mpf(2 * m) / size) for m in range(size)]
    return [
        r[0] + 2 * mpmath.fsum(r[m] * cos[k * m % size] for m in range(1, n)) for k in range(size)
    ]


def _convolve_gains(x, gains):
    n = len(x)
    cos = [mpmath.cospi(mpmath.mpf(2 * m) / n) for m in range(n)]
    h = [mpmath.fsum(g * cos[k * m % n] for k, g in enumerate(gains)) / n for m in range(n)]
    return [mpmath.fsum(h[m] * x[(j - m) % n] for m in range(n)) for j in range(n)]


def _wiener_filter_by_convolution(x, noise, is_snr, iterations):
    n = len(x)
    c = mpmath.fsum(v * v for v in x) / (1 + noise) if is_snr else n * noise
    y = x
    for _ in range(int(iterations)):
        y = _convolve_gains(x, [p / (p + c) for p in _powers_by_autocorrelation(y, n)])
    return y


def _wiener_filter_random_inputs():
    rng = random.Random(150)
    for n in range(1, 41):
        x = tuple(rng.gauss(0, 1) for _ in range(n))
        yield x, 10 ** rng.uniform(-3, 1), float(n % 2), float(1 + n % 4)


def test_wiener_filter_matches_the_convolution_route():
    points = [*functions.WIENER_FILTER.grid(), *_wiener_filter_random_inputs()]
    with mpmath.workdps(50):
        for x, noise, is_snr, iterations in points:
            xs, args = [mpmath.mpf(v) for v in x], (mpmath.mpf(noise), is_snr, iterations)
            got = functions._mp_wiener_filter(xs, *args)
            want = _wiener_filter_by_convolution(xs, *args)
            size = sum(map(abs, xs))
            assert max(abs(g - w) for g, w in zip(got, want, strict=True)) <= 1e-40 * size
        # Finding 258: noise of variance 1 halves [1, 1, 1, -1], as wiener_spectrum has it; and of the
        # mean square 1 the noise has 1 / (1 + 3) if its ratio to the signal is 3.
        x = [mpmath.mpf(v) for v in (1, 1, 1, -1)]
        for args, factor in [((1, 0, 1), 0.5), ((3, 1, 1), 0.8), ((1, 0, 2), 0.2)]:
            got = functions._mp_wiener_filter(x, *args)
            assert max(abs(g - factor * v) for g, v in zip(got, x, strict=True)) < 1e-15
        with pytest.raises(ValueError, match="no noise"):
            functions._mp_wiener_filter(x, 0, 0, 1)
        with pytest.raises(ValueError, match="empty"):
            functions._mp_wiener_filter([], 1, 0, 1)


def _parts(values) -> list:
    """The values, with the real and the imaginary part of each complex one."""
    split = lambda v: [v.real, v.imag] if isinstance(v, (complex, mpmath.mpc)) else [v]
    return [part for v in values for part in split(v)]


def _worst_double(spec, points, precision=50):
    """The largest rule-C error, in units of 2^-53, of the double evaluation of every point."""
    worst = 0.0
    for point in points:
        with mpmath.workdps(precision):
            exact = [
                [mpmath.mpf(v) for v in a] if isinstance(a, tuple) else mpmath.mpf(a) for a in point
            ]
            want = spec.mpmath_fn(*exact)
            want = [_doubles(_parts(w)) for w in (want if len(spec.outputs) > 1 else [want])]
        got = spec.scipy_fn(*(list(a) if isinstance(a, tuple) else a for a in point))
        got = got if len(spec.outputs) > 1 else [got]
        scales = spec.scale_fn(*point)
        for name, g, w in zip(spec.outputs, got, want, strict=True):
            sizes = [s for s, v in zip(scales[name], g, strict=True) for _ in _parts([v])]
            for a, b, s in zip(_parts(g), w, sizes, strict=True):
                worst = max(worst, _rule_c(float(a), b, float(s)) * 2.0**53)
    return worst


def test_wiener_filter_scale_bounds_a_double_evaluation():
    points = functions.WIENER_FILTER.grid()
    assert len(points) == len(set(points)) == 156
    assert functions._wiener_filter_scales((3.0, -1.0), 1.0, 0.0, 2.0) == {"y": [8.0, 8.0]}
    assert _worst_double(functions.WIENER_FILTER, points) <= 32
    assert _worst_double(functions.WIENER_FILTER, _wiener_filter_random_inputs()) <= 32


def _subtraction_random_inputs():
    rng = random.Random(151)
    for n in (80, 99, 100, 119, 120, 150):
        x = tuple(rng.gauss(0, 1) + (k > n // 10) * rng.uniform(0, 9) for k in range(n))
        yield x, rng.uniform(0.5, 3), 10 ** rng.uniform(-2, 0)


def test_spectral_subtraction_matches_the_convolution_route():
    points = [*functions.SPECTRAL_SUBTRACTION.grid()[::5], *_subtraction_random_inputs()][:8]
    with mpmath.workdps(50):
        for x, alpha, beta in points:
            n, m = len(x), len(x) // 20
            xs = [mpmath.mpf(v) for v in x]
            got = functions._mp_spectral_subtraction(xs, mpmath.mpf(alpha), mpmath.mpf(beta))
            powers = _powers_by_autocorrelation(xs, n)
            noise = _powers_by_autocorrelation(xs[:m], n)
            kept = [
                mpmath.sqrt(max(1 - mpmath.mpf(alpha) * v * n / m / p, mpmath.mpf(beta)))
                for p, v in zip(powers, noise, strict=True)
            ]
            want = _convolve_gains(xs, kept)
            size = sum(map(abs, xs))
            assert max(abs(g - w) for g, w in zip(got, want, strict=True)) <= 1e-30 * size
    assert functions._subtraction_lead(80) == 4
    assert functions._subtraction_lead(5000) == 100
    with pytest.raises(ValueError, match="80 samples"):
        functions._subtraction_lead(79)


def test_spectral_subtraction_scale_bounds_a_double_evaluation():
    points = functions.SPECTRAL_SUBTRACTION.grid()
    assert len(points) == len(set(points)) == 24
    # 81 ones: 4 of them are the lead.
    scale = functions._spectral_subtraction_scales((1.0,) * 81, 1.0, 0.25)["y"]
    assert scale == [2 * (81 + math.sqrt(81 / 4) * 4)] * 81
    assert _worst_double(functions.SPECTRAL_SUBTRACTION, points) <= 32
    assert _worst_double(functions.SPECTRAL_SUBTRACTION, _subtraction_random_inputs()) <= 32


# Higher-order spectra: the independent route is the two-dimensional transform of the triple
# correlation of each segment, sum_j y_j y_(j+a) y_(j+b), and the powers from the autocorrelation.


def _higher_order_random_inputs():
    rng = random.Random(152)
    for n, nfft in ((4, 4), (9, 5), (17, 6), (25, 10), (33, 8), (40, 12), (7, 12)):
        for hann in (0.0, 1.0):
            size = 10 ** rng.uniform(-6, 6)
            yield tuple(size * rng.uniform(-1, 2) for _ in range(n)), float(nfft), hann, 3.0


def _segments(x, nfft, hann):
    """The segments times the window, and the window, from their description."""
    size = min(nfft, len(x))
    step = size - math.floor(mpmath.mpf(size) / 2 + 0.5)
    w = [mpmath.sinpi(mpmath.mpf(j) / size) ** 2 if hann else mpmath.mpf(1) for j in range(size)]
    out, start = [], 0
    while start + size <= len(x):
        out.append([a * b for a, b in zip(x[start : start + size], w, strict=True)])
        start += step
    return out, w


def _triple_transform(y, i, j, nfft):
    """X(i) X(j) conj(X(i + j)) = sum over the lags of the triple correlation."""
    n = len(y)
    turn = [mpmath.expjpi(-mpmath.mpf(2 * m) / nfft) for m in range(nfft)]
    return mpmath.fsum(
        mpmath.fsum(y[t] * y[t + a] * y[t + b] for t in range(max(0, -a, -b), min(n, n - a, n - b)))
        * turn[(a * i + b * j) % nfft]
        for a in range(1 - n, n)
        for b in range(1 - n, n)
    )


def test_higher_order_spectra_match_the_triple_correlation():
    points = [p for p in functions._higher_order_grid() if p[1] <= 9 and p[3 - 1] in (0.0, 1.0)]
    points = [*points[::3], *_higher_order_random_inputs()]
    with mpmath.workdps(50):
        for x, nfft, hann, fs in points:
            nfft = int(nfft)
            xs = [mpmath.mpf(v) for v in x]
            args = (xs, mpmath.mpf(nfft), hann, mpmath.mpf(fs))
            f, bis = functions._mp_bispectrum(*args)
            _, bic = functions._mp_bicoherence(*args)
            _, skew = functions._mp_skewness_spectrum(*args)
            assert f == [mpmath.mpf(k) * fs / nfft for k in range(nfft // 2 + 1)]
            segments, w = _segments(xs, nfft, hann)
            powers = [
                _powers_by_autocorrelation(y + [mpmath.mpf(0)] * (nfft - len(y)), nfft)
                for y in segments
            ]
            size, bins = max(sum(map(abs, y)) for y in segments), nfft // 2 + 1
            for i in range(bins):
                for j in range(i + 1):
                    triples = [_triple_transform(y, i, j, nfft) for y in segments]
                    mean = abs(mpmath.fsum(triples)) / len(segments)
                    for at in (i * bins + j, j * bins + i):
                        assert abs(bis[at] - mean) <= 1e-35 * size**3
                        if i + j > nfft // 2:
                            assert bic[at] == 0
                            continue
                        pairs = mpmath.fsum(p[i] * p[j] for p in powers) / len(segments)
                        sums = mpmath.fsum(p[i + j] for p in powers) / len(segments)
                        if min(pairs / size**4, sums / size**2) < 1e-40:
                            assert bic[at] == 0
                        else:
                            assert abs(bic[at] - mean / mpmath.sqrt(pairs * sums)) < 1e-15
                            assert bic[at] <= 1 + mpmath.mpf(10) ** -40
                power = mpmath.fsum(p[i] for p in powers) / len(segments) / sum(v**2 for v in w)
                if power / size**2 < 1e-40:
                    assert skew[i] == 0
                else:
                    want = bis[i * bins + i] / sum(v**3 for v in w) / power**1.5
                    assert abs(skew[i] - want) <= 1e-15 * want + 1e-25


def test_higher_order_scales_bound_a_double_evaluation():
    points = functions._higher_order_grid()
    assert len(points) == len(set(points)) == 43
    for spec in (functions.BISPECTRUM, functions.BICOHERENCE, functions.SKEWNESS_SPECTRUM):
        assert _worst_double(spec, points) <= 32, spec.name
        assert _worst_double(spec, _higher_order_random_inputs()) <= 32, spec.name
    # A bin of the grid is 0 or well above rounding.
    with mpmath.workdps(50):
        for x, nfft, hann, _ in points:
            values, _, _ = functions._bispectrum_segments(
                [mpmath.mpf(v) for v in x], int(nfft), hann
            )
            for y in values:
                size = sum(map(abs, y))
                for b in functions._mp_dft(y, int(nfft)):
                    assert not 1e-40 * size < abs(b) < 1e-9 * size


def test_skewness_spectrum_of_independent_values():
    # Three values with the probabilities 1/2, 1/4, 1/4 and the mean 0: over every arrangement of 4 of them
    # the average of X(f)^2 conj(X(2f)) is n E[x^3], and that of |X(f)|^2 is n E[x^2].
    values = [Fraction(-1)] * 2 + [Fraction(0), Fraction(2)]
    second, third = (Fraction(sum(v**k for v in values), 4) for k in (2, 3))
    with mpmath.workdps(30):
        for i in range(3):
            power = triple = mpmath.mpf(0)
            for x in itertools.product(values, repeat=4):
                bins = functions._mp_dft([functions._mp(v) for v in x], 4)
                power += abs(bins[i]) ** 2
                triple += bins[i] ** 2 * mpmath.conj(bins[2 * i % 4])
            assert abs(power / 256 - 4 * functions._mp(second)) < 1e-25
            assert abs(triple / 256 - 4 * functions._mp(third)) < 1e-25


# Reassignment: the independent route has no derivative of the window. Where the window is moved over
# the signal by one sample to each side, the difference of the two transforms is the transform with the
# central difference.


def _reassigned_by_shifts(x, window, start, k, nfft):
    """The time and the frequency (samples, cycles per sample) of bin k of the frame at `start`."""
    size = len(window)

    def bin_at(first, weight=lambda j: 1):
        return mpmath.fsum(
            x[first + j]
            * window[j]
            * weight(first + j)
            * mpmath.expjpi(-mpmath.mpf(2 * k * (first + j)) / nfft)
            for j in range(size)
        )

    plain = bin_at(start)
    if abs(plain) < mpmath.mpf(10) ** -40 * sum(abs(v) for v in x):
        return None
    slope = (bin_at(start - 1) - bin_at(start + 1)) / 2
    time = (bin_at(start, lambda at: at) / plain).real
    return time, mpmath.mpf(k) / nfft - (slope / plain).imag / (2 * mpmath.pi)


def test_reassigned_spectrogram_matches_the_shifted_windows():
    compared = 0
    with mpmath.workdps(50):
        for x, window, hop, nfft, fs in functions.REASSIGNED_SPECTROGRAM.grid():
            xs, ws = ([mpmath.mpf(v) for v in a] for a in (x, window))
            time_axis, freq_axis, power, times, freqs, moved = functions._mp_reassigned_spectrogram(
                xs, ws, mpmath.mpf(hop), mpmath.mpf(nfft), mpmath.mpf(fs)
            )
            nfft, hop, bins = int(nfft), int(hop), int(nfft) // 2 + 1
            assert len(time_axis) == (len(x) - len(window)) // hop + 1
            assert freq_axis == [mpmath.mpf(k) * fs / nfft for k in range(bins)]
            assert abs(sum(moved) - sum(power)) <= 1e-40 * sum(power)
            assert time_axis[0] == mpmath.mpf(len(window) - 1) / 2 / fs
            for i, (time, freq) in enumerate(zip(times, freqs, strict=True)):
                # No tie between two frames or two bins.
                for v in ((time - time_axis[0]) * fs / hop, freq * nfft / fs):
                    assert abs(v % 1 - 0.5) > 1e-9
                row, k = divmod(i, bins)
                start = row * hop
                if start == 0 or start + len(window) == len(x):
                    continue
                want = _reassigned_by_shifts(xs, ws, start, k, nfft)
                if want is None:
                    assert time == time_axis[row] and freq == freq_axis[k]
                else:
                    assert abs(time * fs - want[0]) < 1e-25
                    assert abs(freq / fs - want[1]) < 1e-25
                    compared += 1
    assert compared > 500


def test_reassigned_spectrogram_moves_tones_and_impulses():
    with mpmath.workdps(50):
        # A complex tone at every distance d from a bin moves there up to d - sin d, for every window, also a
        # boxcar (inside the signal).
        for window in ([1.0] * 12, [1.0, 5.0, 2.0, 7.0], [0.1, 0.9, 1.0, 0.3]):
            for f in (0.05, 0.21, 0.3):
                x = [mpmath.expjpi(2 * mpmath.mpf(f) * j) for j in range(30)]
                frames = functions._reassigned_frames(
                    x, [mpmath.mpf(w) for w in window], 5, 16, lambda y: functions._mp_dft(y, 16)
                )
                _, plain, slope, *_ = frames[1]
                for k in range(16):
                    d = 2 * mpmath.pi * (mpmath.mpf(f) - mpmath.mpf(k) / 16)
                    assert abs(-(slope[k] / plain[k]).imag - mpmath.sin(d)) < 1e-40
        # An impulse moves to its own time.
        x = [mpmath.mpf(j == 13) for j in range(24)]
        window = [mpmath.mpf(v) for v in (1, 2, 4, 3, 1)]
        out = functions._mp_reassigned_spectrogram(x, window, 2, 8, mpmath.mpf(2))
        for i, (p, time) in enumerate(zip(out[2], out[3], strict=True)):
            if p > 0:
                assert abs(time - 6.5) < 1e-40, i
            else:
                assert time == out[0][i // 5]


def test_reassigned_spectrogram_scale_bounds_a_double_evaluation():
    rng = random.Random(153)
    points = functions.REASSIGNED_SPECTROGRAM.grid()
    assert len(points) == len(set(points)) == 18
    more = []
    for n, size, hop, nfft in ((16, 5, 2, 8), (30, 11, 4, 12), (25, 25, 3, 32), (40, 14, 1, 16)):
        x = tuple(rng.gauss(0, 1) for _ in range(n))
        window = tuple(rng.uniform(0.1, 1) for _ in range(size))
        more.append((x, window, float(hop), float(nfft), 10.0))
    assert _worst_double(functions.REASSIGNED_SPECTROGRAM, points) <= 32
    assert _worst_double(functions.REASSIGNED_SPECTROGRAM, more) <= 32


# Detrend: the dataset's route fits the line through the centroid; the
# independent route solves the normal equations of the uncentered fit
# a + b t, both in exact fractions.


def _detrend_normal_equations(x, kind):
    xs = [Fraction(v) for v in x]
    n = len(xs)
    if kind == "constant" or n == 1:
        mean = sum(xs, Fraction(0)) / n
        return [v - mean for v in xs]
    st = Fraction(n * (n - 1), 2)
    stt = sum((Fraction(t * t) for t in range(n)), Fraction(0))
    sy = sum(xs, Fraction(0))
    sty = sum((t * v for t, v in enumerate(xs)), Fraction(0))
    det = n * stt - st * st
    b = (n * sty - st * sy) / det
    a = (sy - b * st) / n
    return [v - a - b * t for t, v in enumerate(xs)]


def _detrend_random_signals():
    rng = random.Random(83)
    for n in (*range(1, 41), 63, 64, 65, 100, 101, 128, 255, 256, 299, 300):
        for offset in (0.0, 1e4, 1e8, 1e12):
            x = tuple(offset + 1e-3 * k + rng.gauss(0, 1) for k in range(n))
            yield x, 0.0
            yield x, 1.0
        # A steep line with noise: the slope term dominates the scale.
        yield tuple(rng.gauss(0, 1) * 1e6 * k for k in range(n)), 1.0


def test_detrend_matches_the_normal_equations():
    cases = list(functions.DETREND.grid())
    cases += [c for c in _detrend_random_signals() if len(c[0]) <= 65]
    for x, code in cases:
        kind = functions._DETREND_TYPES[int(code)]
        got = functions._detrend_exact([Fraction(v) for v in x], kind)
        assert got == _detrend_normal_equations(x, kind), (len(x), code)


def test_detrend_exact_cases_and_input_rules():
    for n in (1, 2, 5, 64):
        ramp = [Fraction(k + 1) for k in range(n)]
        assert functions._detrend_exact(ramp, "linear") == [0] * n
        assert functions._detrend_exact([Fraction(3)] * n, "constant") == [0] * n
    assert functions._detrend_exact([Fraction(1), Fraction(0)], "constant") == [
        Fraction(1, 2),
        Fraction(-1, 2),
    ]
    with pytest.raises(ValueError, match="empty"):
        functions._detrend_exact([], "constant")
    with pytest.raises(ValueError, match="unknown type"):
        functions._detrend_exact([Fraction(1), Fraction(2)], "cubic")
    for bad in (2.0, 0.5, -1.0):
        with pytest.raises(ValueError, match="bad type code"):
            functions._detrend_args((1.0, 2.0), bad)


def test_detrend_scale_bounds_a_double_evaluation():
    # SciPy (pairwise mean; least squares) stays within 2^-48 max(|r|, s) on
    # the grid and on random signals up to length 300 with offsets to 1e12.
    import warnings

    import scipy.signal as sg

    worst = 0.0
    for x, code in [*functions.DETREND.grid(), *_detrend_random_signals()]:
        kind = functions._DETREND_TYPES[int(code)]
        ref = functions._detrend_exact([Fraction(v) for v in x], kind)
        scales = functions._detrend_scales(x, code)["y"]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            got = sg.detrend(list(x), type=kind)
        for g, r, s in zip(got, ref, scales, strict=True):
            worst = max(worst, abs(float(g) - float(r)) / max(abs(float(r)), s, 2.2e-308))
    assert worst <= 2.0**-48, worst / 2.0**-53


def test_detrend_scales_are_the_written_ones():
    for x, code in functions.DETREND.grid():
        got = functions._detrend_scales(x, code)["y"]
        n = len(x)
        mean_abs = math.fsum(abs(v) for v in x) / n
        want = [abs(v) + mean_abs for v in x]
        if code == 1.0 and n > 1:
            tbar = (n - 1) / 2
            sxx = math.fsum((t - tbar) ** 2 for t in range(n))
            lever = math.fsum(abs(t - tbar) * abs(v) for t, v in enumerate(x)) / sxx
            want = [w + abs(t - tbar) * lever for t, w in enumerate(want)]
        for g, w in zip(got, want, strict=True):
            assert g == pytest.approx(w, rel=1e-13, abs=0), (n, code)


def test_detrend_finding_127_is_the_left_to_right_mean():
    # Finding 127's mechanism on a grid-sized input: a left-to-right sum, as
    # in the crate, and the exact mean differ by rounding only; the grid's
    # 64-sample offset signal stays far inside the allowance, so the finding's
    # failures need the long arrays its notes describe.
    x = functions._detrend_signals(64)[7]
    naive = 0.0
    for v in x:
        naive += v
    naive /= len(x)
    exact = functions._detrend_exact([Fraction(v) for v in x], "constant")
    scales = functions._detrend_scales(x, 0.0)["y"]
    ratio = max(
        abs((v - naive) - float(r)) / (1e-13 * max(abs(float(r)), s))
        for v, r, s in zip(x, exact, scales, strict=True)
    )
    assert ratio < 0.01, ratio


def test_detrend_grid_has_the_described_shape():
    grid = functions.DETREND.grid()
    assert len(grid) == len(set(grid)) == 274
    assert sorted({len(x) for x, _ in grid}) == list(functions._SIGNAL_LENGTHS)
    assert {c for _, c in grid} == {0.0, 1.0}
    assert all(len(functions._detrend_signals(n)) == 10 for n in (1, 64))
    dec, big, tiny = (functions._detrend_signals(33)[i] for i in (5, 8, 9))
    assert all(b == d * 2.0**996 and t == d * 2.0**-1000 for d, b, t in zip(dec, big, tiny))
    assert min(abs(v) for v in tiny if v) >= 2.0**-1022


def test_detrend_scipy_agrees_at_every_point():
    import warnings

    spec = functions.DETREND
    for x, code in spec.grid():
        ref = [to_f64(v) for v in spec.mpmath_fn(list(map(mpmath.mpf, x)), code)]
        with warnings.catch_warnings():
            # SciPy's least squares overflows in its unused residual sum near 1e300.
            warnings.simplefilter("ignore", RuntimeWarning)
            got = spec.scipy_fn(list(x), code)
        s = functions._detrend_scales(x, code)["y"]
        assert all(
            abs(g - r) <= spec.tolerance * max(abs(r), si)
            for g, r, si in zip(got, ref, s, strict=True)
        ), (len(x), code)


# Spectral density: the dataset's route sums each DFT bin directly (exactly
# where the terms are rational); the independent route goes through the
# autocorrelation, |X_k|^2 = sum_l r_l cos(2 pi l k / M) with
# r_l = sum_j y_j y_(j+l) over l = -(N - 1) .. N - 1.


def _psd_bin_by_autocorrelation(y, k, m):
    n = len(y)
    r = [mpmath.fsum(y[j] * y[j + lag] for j in range(n - lag)) for lag in range(n)]
    return r[0] + 2 * mpmath.fsum(
        r[lag] * mpmath.cospi(mpmath.mpf(2 * lag * k) / m) for lag in range(1, n)
    )


def _psd_window_values(name, n):
    return [
        mpmath.mpf(we) if we is not None else wv for we, wv, _ in functions._psd_window(name, n)
    ]


def _periodogram_by_autocorrelation(x, window, detrend):
    n = len(x)
    xs = [mpmath.mpf(v) for v in x]
    mean = mpmath.fsum(xs) / n if detrend else 0
    w = _psd_window_values(functions._PSD_WINDOWS[int(window)], n)
    y = [wj * (v - mean) for wj, v in zip(w, xs, strict=True)]
    power = mpmath.fsum(v * v for v in w)
    out = []
    for k in range(n // 2 + 1):
        c = 1 if k == 0 or 2 * k == n else 2
        out.append(c * _psd_bin_by_autocorrelation(y, k, n) / power)
    return out


def _periodogram_random_signals(max_length=300):
    rng = random.Random(83)
    for n in (*range(4, 41), 63, 64, 65, 100, 101, 128, 255, 256, 299, 300):
        if n > max_length:
            continue
        for code in range(len(functions._PSD_WINDOWS)):
            yield tuple(rng.gauss(0, 1) for _ in range(n)), float(code), float(code % 2)
        # A large offset with the mean removed: the bins are far below A^2.
        x = tuple(1e6 + rng.uniform(-1, 1) for _ in range(n))
        yield x, float(rng.randrange(len(functions._PSD_WINDOWS))), 1.0


def test_periodogram_matches_the_autocorrelation_route():
    cases = list(functions.PERIODOGRAM.grid()) + list(_periodogram_random_signals(33))
    with mpmath.workdps(50):
        for x, window, detrend in cases:
            freqs, psd = functions._mp_periodogram(list(map(mpmath.mpf, x)), window, detrend)
            want = _periodogram_by_autocorrelation(x, window, detrend)
            size = (1 + sum(abs(v) for v in x)) ** 2
            assert len(psd) == len(want) == len(x) // 2 + 1
            assert freqs == [mpmath.mpf(k) / len(x) for k in range(len(x) // 2 + 1)]
            for g, w in zip(psd, want, strict=True):
                assert abs(g - w) <= mpmath.mpf(10) ** -40 * size, (len(x), window, detrend)


def test_periodogram_exact_zeros_and_values():
    # The DC bin of a mean-removed boxcar signal is exactly 0 at every
    # precision, and rational bins are exact (no residue between 50 and 100
    # digits). Finding 128's example: [1, 0, 0, 0, 0] gives exactly
    # [0, 2/5, 2/5]; the crate halves the last bin.
    for dps in (50, 100):
        with mpmath.workdps(dps):
            for x, window, detrend in functions.PERIODOGRAM.grid():
                _, psd = functions._mp_periodogram(list(map(mpmath.mpf, x)), window, detrend)
                if window == 0.0 and detrend == 1.0:
                    assert psd[0] == 0, x
            _, psd = functions._mp_periodogram([mpmath.mpf(v) for v in (1, 0, 0, 0, 0)], 0, 1)
            assert psd == [0, mpmath.mpf(2) / 5, mpmath.mpf(2) / 5]
            _, psd = functions._mp_periodogram([mpmath.mpf(v) for v in (1, 0, 0, 0, 0, 0)], 0, 1)
            assert psd == [0, mpmath.mpf(1) / 3, mpmath.mpf(1) / 3, mpmath.mpf(1) / 6]
    with pytest.raises(ValueError, match="bad inputs"):
        functions._periodogram_args((1.0, 2.0, 3.0, 4.0), 6.0, 1.0)
    with pytest.raises(ValueError, match="bad inputs"):
        functions._periodogram_args((1.0, 2.0, 3.0, 4.0), 0.0, 0.5)
    with pytest.raises(ValueError, match="at least 2"):
        functions._periodogram_args((1.0,), 0.0, 1.0)


def test_window_exact_values_match_the_window():
    for name in functions._PSD_WINDOWS:
        for n in (*range(1, 18), 32, 33, 64):
            for j, (we, wv, _) in enumerate(functions._psd_window(name, n)):
                if we is not None:
                    assert float(we) == float(wv), (name, n, j)
    assert functions._window_exact("hann", 5, 2) == 1
    assert functions._window_exact("hann", 5, 1) == Fraction(1, 2)
    assert functions._window_exact("hann", 7, 1) is None
    with pytest.raises(ValueError, match="unknown window"):
        functions._window_exact("kaiser", 5, 1)


def _psd_rule_c_error(got, ref, scale):
    return abs(got - ref) / max(abs(ref), scale, 2.2e-308)


def test_periodogram_scale_bounds_a_double_evaluation():
    # SciPy's FFT and a direct double sum (as in the crate, angle 2 pi k j / n
    # unreduced) both stay within 2^-48 max(|r|, s), on the grid and on random
    # signals up to length 100, also at an offset of 1e6.
    worst_fft = worst_direct = 0.0
    cases = list(functions.PERIODOGRAM.grid()) + list(_periodogram_random_signals(100))
    for x, window, detrend in cases:
        with mpmath.workdps(30):
            _, ref = functions._mp_periodogram(list(map(mpmath.mpf, x)), window, detrend)
        scales = functions._periodogram_scales(x, window, detrend)["psd"]
        _, fft = functions._sc_periodogram(list(x), window, detrend)
        direct = _periodogram_direct_double(x, window, detrend)
        for f, d, r, s in zip(fft, direct, ref, scales, strict=True):
            worst_fft = max(worst_fft, _psd_rule_c_error(float(f), to_f64(r), s))
            worst_direct = max(worst_direct, _psd_rule_c_error(d, to_f64(r), s))
    assert worst_fft <= 2.0**-48, worst_fft / 2.0**-53
    assert worst_direct <= 2.0**-48, worst_direct / 2.0**-53


def _periodogram_direct_double(x, window, detrend):
    import scipy.signal as sg

    n = len(x)
    name = functions._PSD_WINDOWS[int(window)]
    w = list(sg.get_window(functions._scipy_window_arg(name), n, fftbins=False))
    mean = math.fsum(x) / n if detrend else 0.0
    d = [v - mean for v in x]
    power = math.fsum(v * v for v in w)
    out = []
    for k in range(n // 2 + 1):
        re = im = 0.0
        for t in range(n):
            angle = 2.0 * math.pi * k * t / n
            re += w[t] * d[t] * math.cos(angle)
            im -= w[t] * d[t] * math.sin(angle)
        c = 1 if k == 0 or 2 * k == n else 2
        out.append(c * (re * re + im * im) / power)
    return out


def test_periodogram_scale_exposes_a_halved_bin():
    # Finding 128's halved last bin must fail at every odd-length grid point
    # whose last bin is above the rounding level, also with the 1e6 offset:
    # the scale must not hide a factor of 2.
    for x, window, detrend in functions.PERIODOGRAM.grid():
        if len(x) % 2 == 0:
            continue
        with mpmath.workdps(30):
            _, ref = functions._mp_periodogram(list(map(mpmath.mpf, x)), window, detrend)
        last, scale = to_f64(ref[-1]), functions._periodogram_scales(x, window, detrend)["psd"][-1]
        assert last / 2 > 1e-13 * max(last, scale), (len(x), window, detrend)


def test_periodogram_scales_are_the_written_ones():
    # The scale from its written formula in doubles, with |X_k| taken from the
    # reference bin (|X_k| = sqrt(psd_k sum w^2 / c)): an FFT's |X_k| is only
    # good to about 2^-53 A, which is the size of the formula's second term.
    import scipy.signal as sg

    for x, window, detrend in functions.PERIODOGRAM.grid():
        n = len(x)
        name = functions._PSD_WINDOWS[int(window)]
        w = sg.get_window(functions._scipy_window_arg(name), n, fftbins=False)
        win_scales = [float(s) for _, _, s in functions._psd_window(name, n)]
        mean = math.fsum(x) / n if detrend else 0.0
        mean_abs = math.fsum(abs(v) for v in x) / n if detrend else 0.0
        size = math.fsum(s * (abs(v - mean) + mean_abs) for s, v in zip(win_scales, x))
        power = math.fsum(v * v for v in w)
        with mpmath.workdps(30):
            _, psd = functions._mp_periodogram(list(map(mpmath.mpf, x)), window, detrend)
        got = functions._periodogram_scales(x, window, detrend)
        assert got["f"] == [k / n for k in range(n // 2 + 1)]
        for k, (g, r) in enumerate(zip(got["psd"], psd, strict=True)):
            c = 1 if k == 0 or 2 * k == n else 2
            modulus = math.sqrt(float(r) * power / c)
            want = c * (2 * modulus + n * 2.0**-53 * size) * size / power
            assert g == pytest.approx(want, rel=1e-9), (n, window, detrend, k)


def test_periodogram_grid_has_the_described_shape():
    grid = functions.PERIODOGRAM.grid()
    assert len(grid) == len(set(grid)) == 255
    assert sorted({len(x) for x, _, _ in grid}) == [*range(4, 18), 32, 33, 64]
    assert {w for _, w, _ in grid} == {float(c) for c in range(len(functions._PSD_WINDOWS))}


def test_periodogram_scipy_agrees_at_every_point():
    spec = functions.PERIODOGRAM
    for x, window, detrend in spec.grid():
        with mpmath.workdps(50):
            freqs, psd = spec.mpmath_fn(list(map(mpmath.mpf, x)), window, detrend)
        got_f, got_p = spec.scipy_fn(list(x), window, detrend)
        scales = functions._periodogram_scales(x, window, detrend)
        for got, ref, s in ((got_f, freqs, scales["f"]), (got_p, psd, scales["psd"])):
            ref = [to_f64(v) for v in ref]
            assert len(got) == len(ref)
            assert all(
                abs(g - r) <= spec.tolerance * max(abs(r), si)
                for g, r, si in zip(got, ref, s, strict=True)
            ), (len(x), window, detrend)


# Welch: the same two routes, segment by segment, with zero padding to nfft.


def _welch_by_autocorrelation(x, nperseg, noverlap, nfft):
    length, step, size = int(nperseg), int(nperseg - noverlap), int(nfft)
    w = _psd_window_values("hann", length)
    power = mpmath.fsum(v * v for v in w)
    starts = range(0, len(x) - length + 1, step)
    out = []
    for k in range(size // 2):
        bins = []
        for start in starts:
            y = [wj * mpmath.mpf(v) for wj, v in zip(w, x[start : start + length], strict=True)]
            bins.append(_psd_bin_by_autocorrelation(y, k, size))
        out.append(mpmath.fsum(bins) / (len(starts) * power))
    return out


def _welch_random_cases(count=60, max_length=200):
    rng = random.Random(83)
    for _ in range(count):
        n = rng.randrange(8, max_length)
        # Length 2 is left out: its symmetric Hann window is all zeros.
        length = rng.randrange(3, min(n, 128) + 1)
        overlap = rng.randrange(0, length)
        size = 1 << (length - 1).bit_length()
        if rng.random() < 0.3:
            size *= 2
        size = max(size, 2)
        offset = 1e6 if rng.random() < 0.2 else 0.0
        x = tuple(offset + rng.gauss(0, 1) for _ in range(n))
        yield x, float(length), float(overlap), float(size)


def test_welch_matches_the_autocorrelation_route():
    cases = list(functions.WELCH.grid()) + list(_welch_random_cases(20, 60))
    with mpmath.workdps(50):
        for x, length, overlap, size in cases:
            freqs, psd = functions._mp_welch(list(map(mpmath.mpf, x)), length, overlap, size)
            want = _welch_by_autocorrelation(x, length, overlap, size)
            scale = (1 + sum(abs(v) for v in x)) ** 2
            assert freqs == [mpmath.mpf(k) / int(size) for k in range(int(size) // 2)]
            for g, w in zip(psd, want, strict=True):
                assert abs(g - w) <= mpmath.mpf(10) ** -40 * scale, (len(x), length, overlap)


def test_welch_scale_bounds_a_double_evaluation():
    worst = 0.0
    for x, length, overlap, size in [*functions.WELCH.grid(), *_welch_random_cases()]:
        with mpmath.workdps(30):
            _, ref = functions._mp_welch(list(map(mpmath.mpf, x)), length, overlap, size)
        scales = functions._welch_scales(x, length, overlap, size)["psd"]
        _, got = functions._sc_welch(list(x), length, overlap, size)
        for g, r, s in zip(got, ref, scales, strict=True):
            worst = max(worst, _psd_rule_c_error(float(g), to_f64(r), s))
    assert worst <= 2.0**-48, worst / 2.0**-53


def test_welch_finding_094_values():
    # Finding 094's example: n = 200, 4 segments requested with overlap 0.1;
    # the builder forms 3 segments of 54 samples (step 49) with nfft 64, and
    # the true density is SciPy's with the crate's conventions.
    assert functions._welch_sde_segments(200, 4, 0.1) == (54, 5, 64)
    assert functions._welch_sde_segments(55, 7, 0.5) == (13, 7, 16)
    x = [math.sin(0.3 * i) + math.cos(1.7 * i) for i in range(200)]
    with mpmath.workdps(50):
        _, psd = functions._mp_welch(list(map(mpmath.mpf, x)), 54.0, 5.0, 64.0)
    want = [0.009432050382023896, 0.056084222324120615, 3.1211474713745333, 8.81025262983593]
    for g, w in zip(psd[:4], want, strict=True):
        assert to_f64(g) == pytest.approx(w, rel=1e-14)


def test_welch_sde_segments_follow_the_builder():
    formed = []
    for n, k, a in functions._WELCH_SDE_CASES:
        length, overlap, size = functions._welch_sde_segments(n, k, a)
        assert length == math.trunc(n / (k * (1 - a) + a))
        assert size >= length and size & (size - 1) == 0 and size < 2 * length
        formed.append(len(range(0, n - length + 1, length - overlap)) - k)
    assert sorted(set(formed)) == [-1, 0, 1, 3, 5]
    assert formed[:2] == [-1, 1]
    with pytest.raises(ValueError, match="bad segment sizes"):
        functions._welch_args((1.0, 2.0, 3.0), 4.0, 0.0, 4.0)
    with pytest.raises(ValueError, match="bad segment sizes"):
        functions._welch_args((1.0, 2.0, 3.0), 2.0, 0.0, 2.0)
    with pytest.raises(ValueError, match="bad inputs"):
        functions._welch_args((1.0, 2.0, 3.0), 2.5, 0.0, 4.0)
    assert functions._round_half_away(Fraction(5, 2)) == 3
    assert functions._round_half_away(Fraction(-5, 2)) == -3


def test_welch_grid_has_the_described_shape():
    grid = functions.WELCH.grid()
    assert len(grid) == len(set(grid)) == 2 * len(functions._WELCH_SDE_CASES) == 24


def test_welch_scipy_agrees_at_every_point():
    spec = functions.WELCH
    for x, length, overlap, size in spec.grid():
        with mpmath.workdps(50):
            freqs, psd = spec.mpmath_fn(list(map(mpmath.mpf, x)), length, overlap, size)
        got_f, got_p = spec.scipy_fn(list(x), length, overlap, size)
        scales = functions._welch_scales(x, length, overlap, size)
        for got, ref, s in ((got_f, freqs, scales["f"]), (got_p, psd, scales["psd"])):
            ref = [to_f64(v) for v in ref]
            assert all(
                abs(g - r) <= spec.tolerance * max(abs(r), si)
                for g, r, si in zip(got, ref, s, strict=True)
            ), (len(x), length, overlap)


# Filter design (Milestone 8, part 84): butter, iirfilter, cheby2, firwin,
# tf2zpk, freqz and iirnotch. The dataset routes follow SciPy's formula
# sequence in mpmath; the independent routes below check the designs by their
# defining properties (magnitude responses in closed form, window definitions,
# companion-matrix eigenvalues, notch identities).


def _rule_c(got, ref, s):
    if got == ref:
        return 0.0
    return abs(got - ref) / max(abs(ref), s, 2.2e-308)


def _set_error(got, ref, scale):
    """Rule C's error of an unordered output: the bottleneck matching's
    largest pair error (shared rule 8), by brute force over permutations for
    small sets and by threshold search with augmenting paths otherwise."""
    n = len(ref)
    if len(got) != n:
        return math.inf
    if n == 0:
        return 0.0
    cost = [[_rule_c(got[j], ref[i], scale[i]) for j in range(n)] for i in range(n)]

    def perfect(limit):
        owner = [-1] * n

        def augment(i, seen):
            for j in range(n):
                if cost[i][j] <= limit and not seen[j]:
                    seen[j] = True
                    if owner[j] < 0 or augment(owner[j], seen):
                        owner[j] = i
                        return True
            return False

        return all(augment(i, [False] * n) for i in range(n))

    return min(t for t in {c for row in cost for c in row} if perfect(t))


def _parts_to_complex(v):
    return [complex(v[2 * i], v[2 * i + 1]) for i in range(len(v) // 2)]


def _scipy_errors(spec):
    """SciPy's worst error per output over the grid, judged as the harness
    judges a crate: rule C with the dataset's scales (sets matched), the
    relative error for scalar outputs."""
    from rsv_reference.generate import mpmath_value, scipy_value

    worst = dict.fromkeys(spec.outputs, 0.0)
    for args in spec.grid():
        if POLE in spec.input_tags(*args):
            continue
        ref, stable = mpmath_value(spec, args)
        assert stable, args
        sci = scipy_value(spec, args)
        scales = spec.scale_fn(*args)
        for name, r, g in zip(spec.outputs, ref, sci, strict=True):
            if name in spec.complex_outputs:
                rr, gg, s = _parts_to_complex(r), _parts_to_complex(g), scales[name]
                if name in spec.unordered_outputs:
                    e = _set_error(gg, rr, s)
                else:
                    assert len(gg) == len(rr)
                    e = max((_rule_c(*t) for t in zip(gg, rr, s, strict=True)), default=0.0)
            elif name in scales:
                assert len(g) == len(r)
                e = max((_rule_c(*t) for t in zip(g, r, scales[name], strict=True)), default=0.0)
            else:
                e = _rule_c(g[0], r[0], 0.0)
            worst[name] = max(worst[name], e, key=lambda x: x)
    return worst


@pytest.mark.parametrize(
    ("name", "bounds"),
    [
        ("BUTTER", {}),
        ("IIRFILTER", {"k": 2.0**-46}),
        ("CHEBY2", {}),
        ("CHEBY2_BAND", {}),
        ("CHEBY1", {}),
        ("BESSEL", {}),
        ("FIRWIN", {}),
        ("TF2ZPK", {"k": 0.0}),
        ("FREQZ", {}),
        ("IIRNOTCH", {}),
    ],
)
def test_filter_design_scale_bounds_scipy(name, bounds):
    # The tolerance reasons' claim: SciPy, a sound double evaluation of the
    # same formula sequence, is within 2^-48 max(|r|, s) (the gains k as
    # stated), so 1e-13 keeps a margin of more than 10.
    spec = getattr(functions, name)
    worst = _scipy_errors(spec)
    for out, e in worst.items():
        assert e <= bounds.get(out, 2.0**-48), (out, e / 2.0**-53)
    assert spec.tolerance == 1e-13


def _mag2(b, a, x, analog):
    """|B/A|^2 at z = e^(j pi x) (digital, b and a in powers of z^-1) or at
    s = j x (analog, b and a in powers of s, highest first)."""
    if analog:
        s = mpmath.mpc(0, x)
        return abs(mpmath.polyval(b, s) / mpmath.polyval(a, s)) ** 2
    zi = mpmath.expjpi(-x)
    return abs(mpmath.polyval(b[::-1], zi) / mpmath.polyval(a[::-1], zi)) ** 2


def _band_ratio(btype, om, edges):
    """The lowpass prototype's frequency that the band transform maps om to."""
    if btype == "lowpass":
        return om / edges[0]
    if btype == "highpass":
        return edges[0] / om
    lo, hi = edges
    bp = abs(om**2 - lo * hi) / (om * (hi - lo))
    return bp if btype == "bandpass" else 1 / bp


def _analog_frequency(x, analog):
    """The analog frequency of a digital frequency x (units of the Nyquist
    frequency) under bilinear_zpk with fs = 2: 4 tan(pi x / 2)."""
    return x if analog else 4 * mpmath.tan(mpmath.pi * x / 2)


_FILTER_TEST_F = (0.05, 0.13, 0.37, 0.61, 0.95)
_FILTER_TEST_OMEGA = (0.3, 1.1, 2.7, 5.0)


def test_butter_has_the_butterworth_magnitude():
    # |H|^2 = 1 / (1 + x^(2N)) with x the band-transformed frequency: a
    # property of the design, not of its formula sequence.
    with mpmath.workdps(50):
        for n, wn, code, analog in functions.BUTTER.grid():
            btype = functions._BTYPES[int(code)]
            b, a = (
                [c.v for c in part]
                for part in functions._butter_parts(mpmath.mpf(n), list(wn), code, analog)
            )
            edges = [_analog_frequency(mpmath.mpf(w), analog) for w in wn]
            for x in _FILTER_TEST_OMEGA if analog else _FILTER_TEST_F:
                x = mpmath.mpf(x)
                ratio = _band_ratio(btype, _analog_frequency(x, analog), edges)
                want = 1 / (1 + ratio ** (2 * int(n)))
                assert close(_mag2(b, a, x, analog), want, 20), (n, wn, btype, analog, x)


def test_iirfilter_zeros_poles_and_gain_give_the_butterworth_magnitude():
    with mpmath.workdps(50):
        for n, wn, code, analog in functions.IIRFILTER.grid():
            btype = functions._BTYPES[int(code)]
            z, p, k = functions._iirfilter_parts(mpmath.mpf(n), list(wn), code, analog)
            z, p = [c.v for c in z], [c.v for c in p]
            edges = [_analog_frequency(mpmath.mpf(w), analog) for w in wn]
            for x in _FILTER_TEST_OMEGA if analog else _FILTER_TEST_F:
                x = mpmath.mpf(x)
                at = mpmath.mpc(0, x) if analog else mpmath.expjpi(x)
                h = k.v * mpmath.fprod(at - r for r in z) / mpmath.fprod(at - r for r in p)
                ratio = _band_ratio(btype, _analog_frequency(x, analog), edges)
                assert close(abs(h) ** 2, 1 / (1 + ratio ** (2 * int(n))), 20)
            # Digital poles lie inside the unit circle, analog ones in the left
            # half plane; every complex root comes with its conjugate.
            assert all((r.real < 0) if analog else (abs(r) < 1) for r in p)
            for roots in (z, p):
                for r in roots:
                    assert min(abs(mpmath.conj(r) - q) for q in roots) <= mpmath.mpf(10) ** -30


def test_cheby2_has_the_chebyshev_type_2_magnitude():
    # |H|^2 = 1 / (1 + 1 / (eps^2 T_N(x)^2)) with x = ws/w (lowpass) or w/ws
    # (highpass) and eps^2 = 1 / (10^(rs/10) - 1): gain 10^(-rs/20) at the
    # stopband edge, equiripple beyond it.
    with mpmath.workdps(50):
        for n, rs, wn, code in functions.CHEBY2.grid():
            b, a = (
                [c.v for c in part]
                for part in functions._cheby2_parts(mpmath.mpf(n), rs, mpmath.mpf(wn), code)
            )
            eps2 = 1 / (mpmath.mpf(10) ** (mpmath.mpf(rs) / 10) - 1)
            edge = _analog_frequency(mpmath.mpf(wn), False)
            for x in (*_FILTER_TEST_F, wn):
                om = _analog_frequency(mpmath.mpf(x), False)
                ratio = edge / om if code == 0 else om / edge
                t2 = mpmath.chebyt(int(n), ratio) ** 2
                want = 1 / (1 + 1 / (eps2 * t2)) if t2 else mpmath.mpf(0)
                got = _mag2(b, a, mpmath.mpf(x), False)
                assert abs(got - want) <= mpmath.mpf(10) ** -20 * max(want, 1e-30), (n, rs, wn, x)
            stop = _mag2(b, a, mpmath.mpf(wn), False)
            assert close(stop, mpmath.mpf(10) ** (-mpmath.mpf(rs) / 10), 20)


def test_chebyshev_band_and_type_1_filters_have_their_magnitude():
    # Type I: |H|^2 = 1 / (1 + eps^2 T_N(x)^2) with x the band-transformed frequency and
    # eps^2 = 10^(rp/10) - 1; type II band filters: as above, with 1/x. The gain at every edge is
    # rp or rs dB down.
    with mpmath.workdps(50):
        for spec, parts in (
            (functions.CHEBY1, functions._cheby1_parts),
            (functions.CHEBY2_BAND, functions._cheby2_band_parts),
        ):
            for n, ripple, wn, code in spec.grid():
                btype = functions._BTYPES[int(code)]
                b, a = (
                    [c.v for c in part] for part in parts(mpmath.mpf(n), ripple, list(wn), code)
                )
                eps2 = mpmath.mpf(10) ** (mpmath.mpf(ripple) / 10) - 1
                edges = [_analog_frequency(mpmath.mpf(w), False) for w in wn]
                for x in (*_FILTER_TEST_F, *wn):
                    om = _analog_frequency(mpmath.mpf(x), False)
                    ratio = _band_ratio(btype, om, edges)
                    if spec is functions.CHEBY1:
                        want = 1 / (1 + eps2 * mpmath.chebyt(int(n), ratio) ** 2)
                    else:
                        want = 1 / (1 + eps2 / mpmath.chebyt(int(n), 1 / ratio) ** 2)
                    got = _mag2(b, a, mpmath.mpf(x), False)
                    assert abs(got - want) <= mpmath.mpf(10) ** -20 * max(want, 1e-30), (n, x)
                    if x in wn:
                        assert close(got, mpmath.mpf(10) ** (-mpmath.mpf(ripple) / 10), 20)


def test_bessel_response_is_that_of_the_reverse_bessel_polynomial():
    # H(s) = theta(0) / theta(size s) at the prototype's frequency for s, with theta from its
    # recurrence theta_n = (2n - 1) theta_(n - 1) + s^2 theta_(n - 2), which needs no root.
    def theta(n, s):
        previous, current = mpmath.mpf(1), s + 1
        for k in range(2, n + 1):
            previous, current = current, (2 * k - 1) * current + s**2 * previous
        return current

    with mpmath.workdps(50):
        for n, wn, code in functions.BESSEL.grid():
            order, btype = int(n), functions._BTYPES[int(code)]
            b, a = (
                [c.v for c in part]
                for part in functions._bessel_parts(mpmath.mpf(n), list(wn), code)
            )
            size = mpmath.root(mpmath.fac2(2 * order - 1), order)
            edges = [_analog_frequency(mpmath.mpf(w), False) for w in wn]
            for x in _FILTER_TEST_F:
                ratio = _band_ratio(btype, _analog_frequency(mpmath.mpf(x), False), edges)
                want = abs(theta(order, 0) / theta(order, mpmath.mpc(0, size * ratio))) ** 2
                got = _mag2(b, a, mpmath.mpf(x), False)
                assert abs(got - want) <= mpmath.mpf(10) ** -20 * max(want, 1e-30), (n, wn, code)
            assert all(abs(r) < 1 for r in _companion_roots([mpmath.re(c) for c in a]))


def _closed_window(name, n):
    """The symmetric window of length n from its definition."""
    if n == 1:
        return [mpmath.mpf(1)]
    t = [2 * mpmath.pi * mpmath.mpf(k) / (n - 1) for k in range(n)]
    if name == "boxcar":
        return [mpmath.mpf(1)] * n
    if name == "hamming":
        return [mpmath.mpf("0.54") - mpmath.mpf("0.46") * mpmath.cos(x) for x in t]
    if name == "hann":
        return [(1 - mpmath.cos(x)) / 2 for x in t]
    return [
        mpmath.mpf("0.42") - mpmath.cos(x) / 2 + mpmath.mpf("0.08") * mpmath.cos(2 * x) for x in t
    ]


def test_firwin_is_the_windowed_ideal_filter_by_quadrature():
    # Ideal taps by mpmath.quad of the ideal response: (1/2) int over the
    # passband of e^(j pi f m) df, i.e. int_0^c cos(pi f m) df (lowpass) or
    # int_c^1 (highpass); times the window; scaled to gain 1 at frequency 0
    # (lowpass) or 1 (highpass).
    with mpmath.workdps(30):
        for numtaps, cutoff, window, pass_zero in functions.FIRWIN.grid()[::5]:
            n, c = int(numtaps), mpmath.mpf(cutoff)
            band = (0, c) if pass_zero else (c, 1)
            ms = [mpmath.mpf(k) - mpmath.mpf(n - 1) / 2 for k in range(n)]
            win = _closed_window(functions._FIR_WINDOWS[int(window)], n)
            h = [
                mpmath.quad(lambda f, m=m: mpmath.cos(mpmath.pi * f * m), band) * w
                for m, w in zip(ms, win, strict=True)
            ]
            at = 0 if pass_zero else 1
            gain = mpmath.fsum(x * mpmath.cospi(m * at) for x, m in zip(h, ms, strict=True))
            want = [x / gain for x in h]
            # The unrounded taps (_mp_firwin also sets parts below 10^(-dps/2)
            # times the size to 0, which at 30 digits takes the taps of order
            # 1e-17 at cutoff 0.1, m = 10).
            got = functions._firwin_parts(numtaps, mpmath.mpf(cutoff), window, pass_zero)
            assert all(
                abs(g.v - w) <= mpmath.mpf(10) ** -25 for g, w in zip(got, want, strict=True)
            )


def test_firwin_refuses_even_highpass_and_is_symmetric():
    with pytest.raises(ValueError):
        functions._mp_firwin(8, mpmath.mpf(0.3), 0, 0)
    with mpmath.workdps(30):
        for args in functions.FIRWIN.grid():
            h = functions._mp_firwin(*args)
            assert all(close(x, y, 25) or x == y for x, y in zip(h, h[::-1], strict=True))


def _companion_roots(c):
    c = [mpmath.mpf(x) for x in c]
    d = len(c) - 1
    if d == 0:
        return []
    m = mpmath.zeros(d, d)
    for j in range(d):
        m[0, j] = -c[j + 1] / c[0]
    for i in range(1, d):
        m[i, i - 1] = 1
    return list(mpmath.eig(m, left=False, right=False))


def test_tf2zpk_roots_are_the_companion_eigenvalues():
    with mpmath.workdps(50):
        for b, a in functions.TF2ZPK.grid():
            z, p, k = functions._mp_tf2zpk(list(b), list(a))
            assert k == mpmath.mpf(b[0]) / mpmath.mpf(a[0])
            for got, c in ((z, b), (p, a)):
                want = _companion_roots(c)
                assert len(got) == len(want) == len(c) - 1
                # Each root has a distinct eigenvalue within 1e-30 (simple roots).
                for r in got:
                    near = [w for w in want if abs(w - r) <= mpmath.mpf(10) ** -30]
                    assert len(near) == 1, (b, a, r)


def test_tf2zpk_scale_is_the_root_condition():
    # Moving one coefficient by 2^-53 relative moves a root by at most about
    # 2^-53 times the condition term of the scale.
    with mpmath.workdps(50):
        b = functions._tf_reals(4)
        roots = functions._tf_roots(list(b))
        sizes = functions._tf_root_sizes(list(b), roots)
        for j in range(len(b)):
            moved = list(map(mpmath.mpf, b))
            moved[j] *= 1 + mpmath.mpf(2) ** -53
            for r, s in zip(roots, sizes, strict=True):
                shift = min(abs(r - m) for m in functions._tf_roots(moved))
                assert shift <= 1.01 * mpmath.mpf(2) ** -53 * (s - abs(r)), (j, r)


def test_tf2zpk_grid_has_the_described_shape():
    grid = functions.TF2ZPK.grid()
    assert len(grid) == len(set(grid)) == 41
    assert max(max(len(b), len(a)) for b, a in grid) == 9
    # The grid polynomials have the stated roots (coefficients exact).
    with mpmath.workdps(50):
        roots = sorted(float(r.real) for r in functions._tf_roots(list(functions._tf_reals(8))))
    assert roots == sorted(float(r) for r in functions._TF_REAL)


def _freqz_direct(b, a, f):
    zi = mpmath.expjpi(-mpmath.mpf(f))
    return mpmath.polyval(list(map(mpmath.mpf, b[::-1])), zi) / mpmath.polyval(
        list(map(mpmath.mpf, a[::-1])), zi
    )


def test_freqz_matches_polyval_and_closed_forms():
    with mpmath.workdps(50):
        for b, a, f in functions.FREQZ.grid():
            got = functions._freqz_parts(list(b), list(a), list(f))
            for g, fi in zip(got, f, strict=True):
                want = _freqz_direct(b, a, fi)
                assert abs(g.v - want) <= mpmath.mpf(10) ** -40 * max(abs(want), 1)
        # [1, 1]: 2 cos(pi f / 2) e^(-j pi f / 2); [1]/[1, -0.9]: 1/(1 - 0.9 e^(-j pi f)).
        f = mpmath.mpf("0.37")
        (h,) = functions._freqz_parts([1.0, 1.0], [1.0], [0.37])
        f = mpmath.mpf(0.37)
        assert close(h.v, 2 * mpmath.cospi(f / 2) * mpmath.expjpi(-f / 2), 40)
        (h,) = functions._freqz_parts([1.0], [1.0, -0.9], [0.37])
        assert close(h.v, 1 / (1 - mpmath.mpf(0.9) * mpmath.expjpi(-f)), 40)


def test_freqz_scale_bounds_perturbed_coefficients():
    # Every coefficient and the frequency moved by 2^-53 relative: the change
    # in h stays within 2^-53 times the scale.
    u = mpmath.mpf(2) ** -53
    with mpmath.workdps(50):
        for b, a, f in functions.FREQZ.grid():
            for sign in (1, -1):
                bb = [mpmath.mpf(x) * (1 + sign * u) for x in b]
                aa = [mpmath.mpf(x) * (1 - sign * u) for x in a]
                for h, fi in zip(functions._freqz_parts(list(b), list(a), list(f)), f, strict=True):
                    moved = _freqz_direct(bb, aa, mpmath.mpf(fi) * (1 + u))
                    assert abs(moved - h.v) <= 1.01 * u * h.s, (b, a, fi)


def test_iirnotch_identities():
    # Zeros at e^(+-j pi w0); gain 1 at DC and Nyquist; and
    # |H|^2 = (cos w - c)^2 / ((cos w - c)^2 + beta^2 sin^2 w), c = cos(pi w0).
    with mpmath.workdps(50):
        for w0, q in functions.IIRNOTCH.grid():
            b, a = ([c.v for c in part] for part in functions._notch_parts(w0, q))
            w0m = mpmath.mpf(w0)
            zero = mpmath.polyval(b[::-1], mpmath.expjpi(-w0m))
            assert abs(zero) <= mpmath.mpf(10) ** -45
            for x in (0, 1):
                assert close(_mag2(b, a, mpmath.mpf(x), False), 1, 40)
            beta = mpmath.tan(mpmath.pi * w0m / (2 * mpmath.mpf(q)))
            c = mpmath.cospi(w0m)
            for x in _FILTER_TEST_F:
                cw, sw = mpmath.cospi(x), mpmath.sinpi(x)
                want = (cw - c) ** 2 / ((cw - c) ** 2 + beta**2 * sw**2)
                assert close(_mag2(b, a, mpmath.mpf(x), False), want, 35)


def test_filter_design_grids_have_the_described_sizes():
    sizes = {
        "BUTTER": 112, "IIRFILTER": 112, "CHEBY2": 144, "FIRWIN": 204,
        "CHEBY2_BAND": 24, "CHEBY1": 48, "BESSEL": 40,
        "TF2ZPK": 41, "FREQZ": 16, "IIRNOTCH": 42,
    }  # fmt: skip
    for name, size in sizes.items():
        grid = getattr(functions, name).grid()
        assert len(grid) == len(set(grid)) == size, name
    # Butter and iirfilter share the grid; analog designs only up to order 6.
    assert functions.BUTTER.grid() == functions.IIRFILTER.grid()
    assert max(n for n, _, _, analog in functions.BUTTER.grid() if analog) == 6


def _doubles(xs):
    return [to_f64(x) for x in xs]


def test_filter_finding_values():
    with mpmath.workdps(50):
        # 095: butter(2, 0.2) lowpass has N + 1 = 3 coefficients each.
        b, a = functions._mp_butter(mpmath.mpf(2), [mpmath.mpf(0.2)], 0, 0)
        assert _doubles(b) == [0.06745527388907192, 0.13491054777814385, 0.06745527388907192]
        assert _doubles(a) == [1.0, -1.142980502539901, 0.4128015980961886]
        # 123: cheby2(4, 40, 0.3) lowpass.
        b, a = functions._mp_cheby2(mpmath.mpf(4), 40.0, mpmath.mpf(0.3), 0)
        assert _doubles(b) == [
            0.018267424020139672, -0.009311100530913264, 0.025669266122212743,
            -0.009311100530913264, 0.018267424020139672,
        ]  # fmt: skip
        assert _doubles(a) == [
            1.0, -2.6566257090265157, 2.8076073961961803, -1.3628990956390825,
            0.25549932157008337,
        ]  # fmt: skip
        # 124: firwin(7, 0.3, boxcar), lowpass and highpass.
        assert _doubles(functions._mp_firwin(7, mpmath.mpf(0.3), 0, 1)) == [
            0.02770772250333945, 0.12791340210172214, 0.21761927779377893,
            0.25351919520231897, 0.21761927779377893, 0.12791340210172214,
            0.02770772250333945,
        ]  # fmt: skip
        assert _doubles(functions._mp_firwin(7, mpmath.mpf(0.3), 0, 0)) == [
            -0.03352935844837585, -0.1547891317629215, -0.26334300011647915,
            0.715833546396133, -0.26334300011647915, -0.1547891317629215,
            -0.03352935844837585,
        ]  # fmt: skip
        # 125: the cubic's roots.
        _, p, _ = functions._mp_tf2zpk([1.0], [1.0, -0.25, -0.25, 0.0625])
        assert [complex(to_f64(r.real), to_f64(r.imag)) for r in p] == [-0.5, 0.25, 0.5]
        # 114: the table's four values.
        h = _freqz_direct([1.0, 1.0], [1.0], 0.5)
        assert to_f64(mpmath.arg(h)) == -0.7853981633974483
        h = _freqz_direct([1.0], [1.0, -0.9], 0.5)
        assert to_f64(mpmath.arg(h)) == -0.7328151017865066
        assert to_f64(abs(_freqz_direct([1.0], [1e-11], 0.25))) == 1e11
        h = _freqz_direct([1e-12], [1.0, -(1.0 - 1e-11)], 0)
        assert to_f64(abs(h)) == 0.09999999172596358
        # 250: cheby1(4, 1, 0.3) lowpass.
        b, a = functions._cheby1_parts(mpmath.mpf(4), 1.0, [0.3], 0)
        assert _doubles(c.v for c in b) == [
            0.008363239555554522, 0.03345295822221809, 0.05017943733332714,
            0.03345295822221809, 0.008363239555554522,
        ]  # fmt: skip
        assert _doubles(c.v for c in a) == [
            1.0, -2.3741231747266083, 2.7056566602050567, -1.5917092215474797,
            0.41031508197431676,
        ]  # fmt: skip
        # 251: Butterworth bandpass of order 1 and bandstop of order 2, edges 0.2 and 0.5.
        edges = [mpmath.mpf(0.2), mpmath.mpf(0.5)]
        b, a = functions._mp_butter(mpmath.mpf(1), edges, 2, 0)
        assert _doubles(b) == [0.3375401518835468, 0.0, -0.3375401518835468]
        assert _doubles(a) == [1.0, -0.6750803037670936, 0.32491969623290634]
        b, a = functions._mp_butter(mpmath.mpf(2), edges, 3, 0)
        assert _doubles(b) == [
            0.5050010290458776, -1.0292435052789997, 1.534427817758259,
            -1.0292435052789997, 0.5050010290458776,
        ]  # fmt: skip
        assert _doubles(a) == [
            1.0, -1.400068516168091, 1.2722149379250072, -0.6584184943899082,
            0.2722149379250072,
        ]  # fmt: skip


def test_roots_finding_values():
    # 249: the poles and the minimum phase filter of the finding, from their factors.
    with mpmath.workdps(50):
        poly = [mpmath.mpf(1)]
        for root in (1.5, 0.75, 0.4, 0.25):
            poly = [x - mpmath.mpf(root) * y for x, y in zip([*poly, 0], [0, *poly], strict=True)]
        assert _doubles(poly) == [1.0, -2.9, 2.6875, -0.95625, 0.1125]
        poles = mpmath.polyroots([mpmath.mpf(x) for x in (1.0, -2.9, 2.6875, -0.95625, 0.1125)])
        assert _doubles(sorted(mpmath.re(p) for p in poles)) == pytest.approx(
            [0.25, 0.4, 0.75, 1.5], rel=1e-15
        )
        # [2, -2, 1/2] has the magnitude of [1, -5/2, 1]; the release's [1, -1, 1/4] half of it.
        for f in _FILTER_TEST_F:
            before = abs(_freqz_direct([1.0, -2.5, 1.0], [1.0], f))
            assert close(abs(_freqz_direct([2.0, -2.0, 0.5], [1.0], f)), before, 40)
            assert close(2 * abs(_freqz_direct([1.0, -1.0, 0.25], [1.0], f)), before, 40)


def _mp_bessel_lowpass(n, wn):
    """b, a of scipy.signal.bessel(n, wn) from the roots of the reverse Bessel polynomial."""
    theta = _reverse_bessel(n)
    size = mpmath.root(theta[-1], n)
    warped = mpmath.tan(mpmath.pi * mpmath.mpf(wn) / 2)
    roots = mpmath.polyroots(theta, maxsteps=500, extraprec=300)
    poles = [warped * r / size for r in roots]
    gain = mpmath.re(warped**n / mpmath.fprod(1 - p for p in poles))
    a = [mpmath.mpf(1)]
    for p in poles:
        z = (1 + p) / (1 - p)
        a = [x - z * y for x, y in zip([*a, 0], [0, *a], strict=True)]
    return [gain * mpmath.binomial(n, k) for k in range(n + 1)], [mpmath.re(x) for x in a]


def _reverse_bessel(n):
    """Coefficients of the reverse Bessel polynomial, highest power first."""
    return [
        mpmath.factorial(2 * n - k)
        / (mpmath.mpf(2) ** (n - k) * mpmath.factorial(k) * mpmath.factorial(n - k))
        for k in range(n, -1, -1)
    ]


def test_bessel_finding_values():
    import scipy.signal as sg

    # 252: SciPy's Bessel filters (norm="phase") by two routes, and the crate's values.
    with mpmath.workdps(50):
        for n in range(1, 13):
            b, a = _mp_bessel_lowpass(n, 0.2)
            theta = _reverse_bessel(n)
            scale = mpmath.root(theta[-1], n) / mpmath.tan(mpmath.pi * mpmath.mpf(0.2) / 2)
            for f in _FILTER_TEST_F:
                # Second route: theta(0) / theta(s) at the analog frequency, without any root
                s = mpmath.mpc(0, scale * mpmath.tan(mpmath.pi * mpmath.mpf(f) / 2))
                want = theta[-1] / mpmath.polyval(theta, s)
                z = mpmath.expjpi(-mpmath.mpf(f))
                got = mpmath.polyval(b[::-1], z) / mpmath.polyval(a[::-1], z)
                assert abs(got - want) <= mpmath.mpf(10) ** -35
            sb, sa = sg.bessel(n, 0.2)
            assert np.allclose(sb, _doubles(b), rtol=1e-12, atol=0)
            assert np.allclose(sa, _doubles(a), rtol=1e-13, atol=0)
            assert close(mpmath.fsum(b) / mpmath.fsum(a), mpmath.mpf(1), 35)
        b, a = _mp_bessel_lowpass(3, 0.2)
        assert _doubles(b) == [
            0.016450876442181975, 0.049352629326545924, 0.049352629326545924,
            0.016450876442181975,
        ]  # fmt: skip
        assert _doubles(a) == [
            1.0, -1.6436246357718478, 0.9841228941698575, -0.20889124686055402,
        ]  # fmt: skip
        # The crate's: |H(0)| is 16.3, and the poles are others.
        crate_b = [0.27442148024609564, 0.823264440738287, 0.823264440738287, 0.27442148024609564]
        crate_a = [1.0, -1.5709628743474155, 0.8924925293660092, -0.18684170927329757]
        assert abs(sum(crate_b) / sum(crate_a) - 16.29969) < 1e-4
        assert max(map(_rule_c, crate_b, _doubles(b), [1.0] * 4)) > 1e-13
        assert max(map(_rule_c, crate_a, _doubles(a), [3.0] * 4)) > 1e-13


def test_filter_findings_fail_rule_c():
    # The crates' wrong values from the findings fail at the dataset's scales
    # (the coordinator's part 83 note: a known error must fail).
    with mpmath.workdps(50):
        t = 1e-13
        # 123: the crate's cheby2(4, 40, 0.3) b.
        ref, _ = functions._mp_cheby2(mpmath.mpf(4), 40.0, mpmath.mpf(0.3), 0)
        s = functions._cheby2_scales(4.0, 40.0, 0.3, 0.0)["b"]
        crate = [1.0, -0.5097106477983899, 1.405193534343573, -0.5097106477983899, 1.0]
        assert max(map(_rule_c, crate, _doubles(ref), s)) > t
        # 124: the crate's 7-tap lowpass centre tap.
        ref = _doubles(functions._mp_firwin(7, mpmath.mpf(0.3), 0, 1))
        s = functions._firwin_scales(7.0, 0.3, 0.0, 1.0)["h"]
        assert _rule_c(0.09755774479457446, ref[3], s[3]) > t
        # 125: the crate's cubic poles, matched as a set.
        _, p, _ = functions._mp_tf2zpk([1.0], [1.0, -0.25, -0.25, 0.0625])
        s = functions._tf2zpk_scales((1.0,), (1.0, -0.25, -0.25, 0.0625))["p"]
        crate = [0.5000000001252884, complex(-0.5, 4e-36), complex(-0.5, -4e-36)]
        assert _set_error(crate, [complex(r) for r in p], s) > t
        # Even the crate's one root near 0.5 is outside the tolerance.
        assert _rule_c(0.5000000001252884, 0.5, s[2]) > t
        # 114: phase off by pi/2 at f = 0.5 for b = [1, 1], a = [1].
        (s,) = functions._freqz_scales((1.0, 1.0), (1.0,), (0.5,))["h"]
        assert _rule_c(complex(1, 1), complex(1, -1), s) > t
        assert _rule_c(math.inf, 1e11, 0.0) > t
        # 250: the crate's cheby1(4, 1, 0.3).
        b, a = functions._cheby1_parts(mpmath.mpf(4), 1.0, [0.3], 0)
        crate_b = [1.078409005277847, 4.313636021111388, 6.4704540316670816]
        crate_a = [1.0, -2.623878973297429, 3.1955498667564584, -2.005696146017371]
        for crate, ref in ((crate_b, b), (crate_a, a)):
            wrong = [_rule_c(x, to_f64(c.v), to_f64(c.s)) for x, c in zip(crate, ref, strict=False)]
            assert max(wrong) > t
        # 251: the crate's bandpass of order 1, which has a pole at 1.96.
        _, a = functions._mp_butter(mpmath.mpf(1), [mpmath.mpf(0.2), mpmath.mpf(0.5)], 2, 0)
        assert _rule_c(-1.9626105055051506, to_f64(a[1]), 2.0) > t


# Linear filtering (part 85): lfilter, lfilter_zi, sosfilt, sosfiltfilt,
# filtfilt, savgol_filter and medfilt.


def _fr(v) -> Fraction:
    return v if isinstance(v, Fraction) else Fraction(float(v))


def _direct_lfilter(b, a, x, zi=()):
    """lfilter by superposition, exactly in rationals: the difference equation
    a_0 y_n = sum_k b_k x_(n-k) - sum_(k>=1) a_k y_(n-k) from rest, plus the
    zero-input response of the initial state, Z(z)/A(z) with
    Z(z) = sum_k zi_k z^-k (transposed direct form II's state is the
    numerator of that response). A different route from the reference's
    transposed recursion."""
    b, a, x, zi = [_fr(v) for v in b], [_fr(v) for v in a], [_fr(v) for v in x], list(zi)

    def rest(num, sig):
        y = []
        for n in range(len(sig)):
            v = sum(num[k] * sig[n - k] for k in range(min(n, len(num) - 1) + 1))
            v -= sum(a[k] * y[n - k] for k in range(1, min(n, len(a) - 1) + 1))
            y.append(v / a[0])
        return y

    y = rest(b, x)
    if zi:
        # The state enters scaled by a_0 (the reference divides b and a by a_0).
        z = rest([q * a[0] for q in zi], [Fraction(1)] + [Fraction(0)] * (len(x) - 1))
        y = [u + w for u, w in zip(y, z, strict=True)]
    return y


def _to_fr(values):
    """mpf values (any precision) as exact fractions."""
    return [Fraction(*v.as_integer_ratio()) for v in values]


def _close_fr(got, ref, digits=40):
    m = max([abs(v) for v in ref] + [Fraction(1)])
    return all(
        abs(Fraction(g) - r) <= m * Fraction(10) ** -digits for g, r in zip(got, ref, strict=True)
    )


def test_lfilter_matches_the_difference_equation():
    for b, a, x in functions.LFILTER.grid():
        with mpmath.workdps(60):
            got = [v.v for v in functions._lfilter_parts(b, a, x)]
        assert len(got) == len(x)
        assert _close_fr(_to_fr(got), _direct_lfilter(b, a, x)), (b, a)


def test_lfilter_zi_gives_a_steady_step_response():
    # zi solves zi = A^T zi + B: lfilter(b, a, ones, zi) is constant at
    # sum(b) / sum(a) from the first sample on.
    for b, a in functions.LFILTER_ZI.grid():
        with mpmath.workdps(60):
            zi = [v.v for v in functions._lfilter_zi_parts(b, a)]
        assert len(zi) == max(len(a), len(b)) - 1
        y_inf = sum(map(_fr, b)) / sum(map(_fr, a))
        y = _direct_lfilter(b, a, [1.0] * 12, _to_fr(zi))
        assert _close_fr(y, [y_inf] * 12), (b, a)
    # A pure gain has no state.
    assert functions._mp_lfilter_zi(mp(2.0), mp(1.0)) == []


def _sections(sos):
    return [sos[i : i + 6] for i in range(0, len(sos), 6)]


def test_sosfilt_is_the_cascade_of_its_sections():
    for sos, x in functions.SOSFILT.grid():
        with mpmath.workdps(60):
            got = _to_fr(v.v for v in functions._sosfilt_parts(sos, x))
        y = list(x)
        for sec in _sections(sos):
            y = _direct_lfilter(sec[:3], sec[3:], y)
        assert _close_fr(got, y), sos


def _direct_odd_ext(x, edge):
    x = [_fr(v) for v in x]
    return (
        [2 * x[0] - x[k] for k in range(edge, 0, -1)]
        + x
        + [2 * x[-1] - x[-1 - k] for k in range(1, edge + 1)]
    )


def _direct_zi(b, a):
    """lfilter_zi by solving (I - A^T) zi = B - A b_0 (SciPy's documented
    linear system, companion matrix of a), exactly by Gauss-Jordan."""
    b, a = [_fr(v) / _fr(a[0]) for v in b], [_fr(v) / _fr(a[0]) for v in a]
    n = max(len(a), len(b))
    b, a = b + [Fraction(0)] * (n - len(b)), a + [Fraction(0)] * (n - len(a))
    m = n - 1
    if m == 0:
        return []
    comp = [[Fraction(0)] * m for _ in range(m)]
    for j in range(m):
        comp[0][j] = -a[j + 1]
    for i in range(1, m):
        comp[i][i - 1] = Fraction(1)
    lhs = [[Fraction(int(i == j)) - comp[j][i] for j in range(m)] for i in range(m)]
    rhs = [b[k + 1] - a[k + 1] * b[0] for k in range(m)]
    inv = functions._frac_inverse(lhs)
    return [sum(inv[i][j] * rhs[j] for j in range(m)) for i in range(m)]


def _direct_filtfilt(b, a, x, padlen):
    ext = _direct_odd_ext(x, padlen)
    zi = _direct_zi(b, a)
    y = _rat_lfilter(b, a, ext, [z * ext[0] for z in zi])
    y = _rat_lfilter(b, a, y[::-1], [z * y[-1] for z in zi])[::-1]
    return y[padlen : len(y) - padlen]


def _rat_lfilter(b, a, x, zi):
    b, a = [_fr(v) for v in b], [_fr(v) for v in a]
    y = []
    for n in range(len(x)):
        v = sum(b[k] * x[n - k] for k in range(min(n, len(b) - 1) + 1))
        v -= sum(a[k] * y[n - k] for k in range(1, min(n, len(a) - 1) + 1))
        y.append(v / a[0])
    if zi:
        imp = []
        num = [q * a[0] for q in zi]
        for n in range(len(x)):
            v = num[n] if n < len(num) else Fraction(0)
            v -= sum(a[k] * imp[n - k] for k in range(1, min(n, len(a) - 1) + 1))
            imp.append(v / a[0])
        y = [u + w for u, w in zip(y, imp, strict=True)]
    return y


_RATIONAL_FILTERS = (
    ((0.25, 0.5, 0.25), (1.0, -0.5, 0.25)),
    ((1.0, -1.0), (2.0, -0.5)),
    ((0.5, 0.0, -0.5), (1.0, -0.25, 0.5)),
)


def test_filtfilt_engine_matches_a_rational_route():
    # The reference's filtfilt (transposed recursion, lfilter_zi in SciPy's
    # closed form) against superposition with the state from SciPy's linear
    # system, both exact for rational filters.
    x = functions._lf_signal(0, 20)
    for b, a in _RATIONAL_FILTERS:
        for pad in (0, 3, 9):
            with mpmath.workdps(60):
                got = functions._sz_filtfilt(
                    functions._sz_vec(b), functions._sz_vec(a), functions._sz_vec(x), pad
                )
            assert _close_fr(_to_fr(v.v for v in got), _direct_filtfilt(b, a, x, pad)), (b, pad)
    with pytest.raises(ValueError, match="padlen"):
        functions._sz_filtfilt(*(functions._sz_vec(v) for v in (*_RATIONAL_FILTERS[0], x)), 20)


def test_filtfilt_dataset_uses_the_butter_reference():
    # The dataset's filter is the part 84 butter reference (tested there); a
    # constant signal passes a lowpass with DC gain 1 unchanged, and a highpass
    # removes it.
    with mpmath.workdps(50):
        for n, wn, t, pad, x in functions.FILTFILT.grid()[:6]:
            if POLE in functions.FILTFILT.input_tags(n, wn, t, pad, x):
                continue
            b, a = functions._butter_parts(mpmath.mpf(n), list(wn), t, 0)
            want = functions._sz_filtfilt(b, a, functions._sz_vec(x), int(pad))
            got = functions._mp_filtfilt(mpmath.mpf(n), mp(*wn), t, mpmath.mpf(pad), mp(*x))
            assert [to_f64(v) for v in got] == [to_f64(v.v) for v in want]
        for t, want in ((0, 1), (1, 0)):
            y = functions._mp_filtfilt(mpmath.mpf(3), mp(0.4), t, mpmath.mpf(9), mp(*[2.5] * 30))
            assert all(abs(v - 2.5 * want) < mpmath.mpf(10) ** -40 for v in y)


def test_sosfiltfilt_engine_matches_a_rational_route():
    x = functions._lf_signal(1, 30)
    # Two rational sections (a_0 = 1), the second first-order (b2 = a2 = 0).
    sos = (0.25, 0.5, 0.25, 1.0, -0.5, 0.25, 0.5, -0.5, 0.0, 1.0, -0.25, 0.0)
    with mpmath.workdps(60):
        got = functions._sosfiltfilt_parts(sos, x)
    edge = functions._sos_padlen(sos)
    assert edge == 3 * (2 * 2 + 1 - 1)
    ext = _direct_odd_ext(x, edge)
    rows = _sections(sos)
    # sosfilt_zi: each section's zi times the step gain of the sections before.
    zis, gain = [], Fraction(1)
    for r in rows:
        zis.append([gain * z for z in _direct_zi(r[:3], r[3:])])
        gain *= sum(map(_fr, r[:3])) / sum(map(_fr, r[3:]))
    y = ext
    for r, zi in zip(rows, zis, strict=True):
        y = _rat_lfilter(r[:3], r[3:], y, [z * ext[0] for z in zi])
    y0 = y[-1]
    y = y[::-1]
    for r, zi in zip(rows, zis, strict=True):
        y = _rat_lfilter(r[:3], r[3:], y, [z * y0 for z in zi])
    want = y[::-1][edge : len(y) - edge]
    assert _close_fr(_to_fr(v.v for v in got), want)
    assert functions._sosfiltfilt_tags(sos, x[:edge]) == [POLE]
    assert functions._sosfiltfilt_tags(sos, x[: edge + 1]) == []


@pytest.mark.parametrize(
    "name",
    [
        "LFILTER",
        "LFILTER_ZI",
        "SOSFILT",
        "SOSFILTFILT",
        "LFILTER_BUTTER",
        "FILTFILT",
        "SAVGOL_FILTER",
    ],
)
def test_filtering_scale_bounds_scipy(name):
    # The tolerance reasons' claim: SciPy is within 2^-48 max(|r|, s), so
    # 1e-13 keeps a margin of more than 25.
    spec = getattr(functions, name)
    worst = _scipy_errors(spec)
    assert worst["y" if "y" in worst else "zi"] <= 2.0**-48, worst
    assert spec.tolerance == 1e-13


@pytest.mark.parametrize(
    "name", ["LFILTER", "SOSFILT", "SOSFILTFILT", "LFILTER_BUTTER", "FILTFILT"]
)
def test_filtering_allowance_is_at_the_rounding_level(name):
    # The coordinator's part 83 note: an allowance from rounding must stay at
    # the rounding level. T s_i is at most 1e-9 of the signal's size, and an
    # error of 1e-9 of the signal's size fails somewhere on every point.
    spec = getattr(functions, name)
    for args in spec.grid():
        if POLE in spec.input_tags(*args):
            continue
        x = args[-1]
        size = max(abs(v) for v in x)
        s = spec.scale_fn(*args)["y"]
        assert max(s) * spec.tolerance <= 1e-9 * size, args[:-1]
        with mpmath.workdps(50):
            ref = [
                to_f64(v)
                for v in spec.mpmath_fn(
                    *[mp(*a) if isinstance(a, tuple) else mpmath.mpf(a) for a in args]
                )
            ]
        moved = [r + 1e-9 * size for r in ref]
        assert max(map(_rule_c, moved, ref, s)) > spec.tolerance


def test_savgol_weights_match_mpmath_least_squares_and_reproduce_polynomials():
    # The exact weights against mpmath's QR least squares on the Vandermonde
    # matrix (a different route from the normal equations).
    for window, order, deriv in ((5, 2, 0), (5, 2, 1), (7, 3, 2), (11, 2, 0), (9, 4, 0)):
        half = window // 2
        pos = list(range(-half, half + 1))
        w = functions._sg_weights(pos, order, deriv, Fraction(0))
        with mpmath.workdps(50):
            v = mpmath.matrix([[mpmath.mpf(t) ** k for k in range(order + 1)] for t in pos])
            for j in range(window):
                e = mpmath.matrix([1 if i == j else 0 for i in range(window)])
                c, _ = mpmath.qr_solve(v, e)
                want = math.factorial(deriv) * c[deriv] if deriv <= order else 0
                assert close(functions._mp_frac(w[j]), want, 35) or abs(want) < 1e-40
    # A polynomial of degree <= polyorder comes back exactly (its derivative,
    # over delta^deriv) in every mode away from the ends, and everywhere in
    # mode interp.
    for window, order, deriv, delta in ((5, 2, 0, 1.0), (7, 3, 1, 0.5), (9, 2, 2, 0.25)):
        n = 15
        p = [Fraction(3, 4), Fraction(-1, 2), Fraction(1, 8), Fraction(1, 16)][: order + 1]
        x = [float(sum(c * j**k for k, c in enumerate(p))) for j in range(n)]
        exact = p
        for _ in range(deriv):
            exact = [k * c for k, c in enumerate(exact)][1:]
        want = [
            sum(c * j**k for k, c in enumerate(exact)) / Fraction(delta) ** deriv for j in range(n)
        ]
        for mode in range(5):
            ys, _ = functions._sg_exact(window, order, deriv, delta, mode, 0.0, x)
            lo, hi = (0, n) if mode == 0 else (window // 2, n - window // 2)
            assert ys[lo:hi] == want[lo:hi], (window, mode)


def _orthogonal_savgol_weights(window: int, order: int, deriv: int, t0: int) -> list[float]:
    """Savitzky-Golay weights in double arithmetic from the polynomials that are orthogonal
    on the window (Gram's), by their recurrence p_(k+1) = t p_k - b_k p_(k-1) on centered
    positions, its derivatives from the same recurrence differentiated."""
    half = window // 2
    t = np.arange(-half, half + 1, dtype=float)
    before, now = np.zeros(window), np.ones(window)
    # at[j] is the j-th derivative at t0 of the current and of the last polynomial.
    at, at_before = [1.0] + [0.0] * deriv, [0.0] * (deriv + 1)
    weights, last = np.zeros(window), 1.0
    for k in range(order + 1):
        norm = math.fsum(now * now)
        weights += now * (at[deriv] / norm)
        b = norm / last if k else 0.0
        before, now = now, t * now - b * before
        up = [
            (t0 - half) * at[j] + (j * at[j - 1] if j else 0.0) - b * at_before[j]
            for j in range(deriv + 1)
        ]
        at_before, at, last = at, up, norm
    return list(weights)


def test_savgol_filter_high_can_be_had_in_double_precision():
    worst = 0.0
    for args in functions.SAVGOL_FILTER_HIGH.grid():
        window, order, deriv = (int(v) for v in args[:3])
        x, n, half = args[-1], len(args[-1]), window // 2
        ref = _doubles(functions._mp_savgol_filter(*args))
        scales = functions._savgol_filter_scales(*args)["y"]
        for i in range(n):
            start = min(max(i - half, 0), n - window)
            w = _orthogonal_savgol_weights(window, order, deriv, i - start)
            got = math.fsum(a * b for a, b in zip(w, x[start : start + window], strict=True))
            error = abs(got - ref[i]) if deriv > order else _rule_c(got, ref[i], scales[i])
            worst = max(worst, error)
    assert worst < 2**-46 < functions.SAVGOL_FILTER_HIGH.tolerance / 7


def test_savgol_extensions_follow_ndimage():
    n = 6
    ext = {
        "mirror": [2, 1, 0, 1, 2, 3, 4, 5, 4, 3],
        "nearest": [0, 0, 0, 1, 2, 3, 4, 5, 5, 5],
        "wrap": [4, 5, 0, 1, 2, 3, 4, 5, 0, 1],
        "constant": [None, None, 0, 1, 2, 3, 4, 5, None, None],
    }
    for mode, want in ext.items():
        assert [functions._sg_index(i, n, mode) for i in range(-2, n + 2)] == want
    # Odd derivatives at a mirrored end: the symmetric extension makes them 0.
    x = functions._lf_signal(0, 21)
    ys, ss = functions._sg_exact(5, 2, 1, 1.0, 1, 0.0, x)
    assert ys[0] == 0 and ss[0] > 0


def test_medfilt_matches_numpy_median():
    np = pytest.importorskip("numpy")
    for rows, cols, k, x in functions.MEDFILT.grid():
        r, c, k = int(rows), int(cols), int(k)
        a = np.pad(np.array(x).reshape(r, c), k // 2)
        want = [float(np.median(a[i : i + k, j : j + k])) for i in range(r) for j in range(c)]
        assert [float(v) for v in functions._mp_medfilt(rows, cols, k, mp(*x))] == want


def test_filtering_findings_fail_rule_c():
    # The crates' wrong values from the findings fail at the datasets' scales.
    t = 1e-13
    # 097: an even-order highpass filter negated: forward() returns -y.
    args = (4.0, (0.3,), 1.0, functions._lf_signal(0, 40))
    with mpmath.workdps(50):
        ref = [
            to_f64(v) for v in functions._mp_lfilter_butter(mpmath.mpf(4), mp(0.3), 1, mp(*args[3]))
        ]
    s = functions._lfilter_butter_scales(*args)["y"]
    assert max(_rule_c(-r, r, si) for r, si in zip(ref, s, strict=True)) > t
    # 099: the crate's (5, 2) interp taps with 8 digits: 9.99999989999999883 for 10.
    ys, ss = functions._sg_exact(5.0, 2.0, 0.0, 1.0, 0.0, 0.0, functions._lf_signal(2, 21))
    i = 10
    assert _rule_c(9.99999989999999883 / 4, float(ys[i]), float(ss[i])) > t


# Resampling (part 86). resample: the dataset's route is the real kernel D(t);
# the independent route is SciPy's complex branch (fft, copy the bins, unite or
# split the unpaired bin, ifft, times num / n) as direct DFT sums in mpmath.
# resample_poly: the dataset's route indexes the filter directly; the
# independent route upsamples with zeros, convolves in full, and keeps SciPy's
# slice (n_pre_pad, n_pre_remove), with the Kaiser window's I0 from its power
# series.


def _resample_dft(x, num):
    n = len(x)
    m = min(n, num)
    xs = [mpmath.mpf(v) for v in x]
    big = [
        mpmath.fsum(v * mpmath.expjpi(-mpmath.mpf(2 * j * k) / n) for j, v in enumerate(xs))
        for k in range(n)
    ]
    y = [mpmath.mpc(0)] * num
    m2 = m // 2 + 1
    for k in range(m2):
        y[k] = big[k]
    if m2 < m:
        for k in range(m2 - m, 0):
            y[k] = big[k]
    if m % 2 == 0:
        if num < n:
            y[-m // 2] += big[-m // 2]
        elif n < num:
            y[m // 2] /= 2
            y[num - m // 2] = y[m // 2]
    return [
        mpmath.fsum(yk * mpmath.expjpi(mpmath.mpf(2 * k * q) / num) for k, yk in enumerate(y)) / n
        for q in range(num)
    ]


def _resample_random_signals():
    rng = random.Random(86)
    for n in (*range(1, 13), 16, 17, 31, 32, 33, 64, 65, 100, 128, 299, 300):
        nums = {1, 2, max(1, n // 3), max(1, n - 1), n + 1, 2 * n + 1}
        for num in sorted(nums if n <= 65 else {n // 3, n + 1}):
            for offset in (0.0, 1e6):
                yield tuple(offset + rng.uniform(-1, 1) for _ in range(n)), num


def test_resample_matches_the_complex_dft_route():
    cases = [(x, int(num)) for x, num in functions.RESAMPLE.grid()]
    cases += [(x, num) for x, num in _resample_random_signals() if len(x) <= 33 and num <= 40]
    with mpmath.workdps(50):
        for x, num in cases:
            got = functions._resample_parts([mpmath.mpf(v) for v in x], num)
            want = _resample_dft(x, num)
            size = 1 + sum(abs(mpmath.mpf(v)) for v in x)
            assert len(got) == num
            for g, w in zip(got, want, strict=True):
                assert abs(g.v - w.real) <= mpmath.mpf(10) ** -40 * size, (len(x), num)
                assert abs(w.imag) <= mpmath.mpf(10) ** -40 * size


def test_resample_kernel_bins():
    assert functions._resample_kernel(9, 5) == [(0, 1), (1, 2), (2, 2)]
    assert functions._resample_kernel(8, 6) == [(0, 1), (1, 2), (2, 2), (3, 2)]
    assert functions._resample_kernel(8, 12) == [(0, 1), (1, 2), (2, 2), (3, 2), (4, 1)]
    assert functions._resample_kernel(8, 8) == [(0, 1), (1, 2), (2, 2), (3, 2), (4, 1)]
    assert functions._resample_kernel(1, 3) == [(0, 1)]
    with pytest.raises(ValueError, match="bad inputs"):
        functions._resample_args([], 3)
    with pytest.raises(ValueError, match="bad inputs"):
        functions._resample_args([1.0], 2.5)


def test_resample_interpolates_and_zeros_are_exact():
    # Upsampling by a whole factor passes through the samples (the trigonometric
    # interpolant); the alternating signal downsampled is exactly 0; both must
    # come out exactly at 50 and 100 digits.
    for dps in (50, 100):
        with mpmath.workdps(dps):
            for n, factor in ((3, 2), (4, 2), (5, 3), (8, 3), (9, 2)):
                for x in functions._hilbert_signals(n):
                    y = functions._mp_resample([mpmath.mpf(v) for v in x], n * factor)
                    assert [to_f64(v) for v in y[::factor]] == list(x), (n, factor)
            alt = [mpmath.mpf((-1) ** k) for k in range(8)]
            assert all(v == 0 for v in functions._mp_resample(alt, 6))
            const = [mpmath.mpf(1.5)] * 9
            assert all(to_f64(v) == 1.5 for v in functions._mp_resample(const, 4))


def test_resample_scale_bounds_a_double_evaluation():
    import scipy.signal as sg

    worst = 0.0
    with mpmath.workdps(30):
        for x, num in _resample_random_signals():
            ref = functions._mp_resample([mpmath.mpf(v) for v in x], num)
            (s,) = set(functions._resample_scales(x, num)["y"])
            got = sg.resample(list(x), num)
            for g, r in zip(got, ref, strict=True):
                worst = max(worst, _rule_c(float(g), to_f64(r), s))
    assert worst <= 2.0**-48, worst / 2.0**-53


def test_resample_grid_has_the_described_shape():
    grid = functions.RESAMPLE.grid()
    assert len(grid) == len(set(grid)) == 189
    assert {(len(x), int(num)) for x, num in grid} == set(functions._RESAMPLE_PAIRS)
    for x, num in grid:
        assert functions._resample_scales(x, num)["y"] == [math.fsum(map(abs, x))] * int(num)


def _kaiser_series(length, beta):
    """The symmetric Kaiser window with I0 from its power series."""

    def i0(t):
        term, total, k = mpmath.mpf(1), mpmath.mpf(1), 0
        while abs(term) > mpmath.mpf(10) ** -(mpmath.mp.dps + 5) * total:
            k += 1
            term *= (t / 2) ** 2 / k**2
            total += term
        return total

    b = mpmath.mpf(beta)
    alpha = mpmath.mpf(length - 1) / 2
    return [i0(b * mpmath.sqrt(1 - ((i - alpha) / alpha) ** 2)) / i0(b) for i in range(length)]


def _resample_poly_upfirdn(x, up, down):
    g = math.gcd(up, down)
    up, down = up // g, down // g
    if up == down == 1:
        return [mpmath.mpf(v) for v in x]
    rate = max(up, down)
    half = 10 * rate
    fc = mpmath.mpf(1.0 / rate)
    w = _kaiser_series(2 * half + 1, 5.0)
    h = [
        fc
        * (
            1
            if i == half
            else mpmath.sin(mpmath.pi * fc * (i - half)) / (mpmath.pi * fc * (i - half))
        )
        * w[i]
        for i in range(2 * half + 1)
    ]
    total = mpmath.fsum(h)
    h = [up * t / total for t in h]
    pre = down - half % down
    h = [mpmath.mpf(0)] * pre + h
    u = []
    for v in x:
        u += [mpmath.mpf(v)] + [mpmath.mpf(0)] * (up - 1)
    full = [
        mpmath.fsum(h[k] * u[i - k] for k in range(len(h)) if 0 <= i - k < len(u))
        for i in range(len(u) + len(h) - 1)
    ]
    n_out = -(-len(x) * up // down)
    start = (half + pre) // down
    return [full[(start + q) * down] if (start + q) * down < len(full) else 0 for q in range(n_out)]


def test_resample_poly_matches_the_upfirdn_route():
    with mpmath.workdps(50):
        # The grid, and a factor above 100 (finding 248, which the grid leaves out).
        for x, up, down in [*functions.RESAMPLE_POLY.grid(), ((1.0,), 1.0, 101.0)]:
            got = functions._resample_poly_parts([mpmath.mpf(v) for v in x], up, down)
            want = _resample_poly_upfirdn(x, int(up), int(down))
            size = 1 + sum(abs(mpmath.mpf(v)) for v in x)
            assert len(got) == len(want)
            for g, w in zip(got, want, strict=True):
                assert abs(g.v - w) <= mpmath.mpf(10) ** -40 * size, (len(x), up, down)


def test_resample_poly_taps_are_symmetric_and_zeros_are_exact():
    for dps in (50, 100):
        with mpmath.workdps(dps):
            for up, down in ((2, 1), (3, 2), (2, 5)):
                h = [t.v for t in functions._resample_poly_taps(up, down)]
                assert h == h[::-1]
                # The DC gain of each polyphase branch sums to up overall.
                assert abs(mpmath.fsum(h) - up) <= mpmath.mpf(10) ** -(dps - 5)
            # Cutoff 1/2 (a power of two): every other tap from the centre is 0.
            h = functions._resample_poly_taps(2, 1)
            assert all(h[20 + 2 * k].v == 0 for k in range(-10, 11) if k)
            # An impulse upsampled by 2 reproduces itself at even outputs.
            y = functions._mp_resample_poly([mpmath.mpf(1), 0, 0, 0, 0], 2, 1)
            assert [v == 0 for v in y[2::2]] == [True] * 4
    with pytest.raises(ValueError, match="bad inputs"):
        functions._resample_poly_args([1.0], 1.5, 1)


def test_resample_poly_scale_bounds_a_double_evaluation():
    import scipy.signal as sg

    rng = random.Random(86)
    cases = list(functions.RESAMPLE_POLY.grid())
    for up, down in ((2, 1), (3, 2), (5, 3), (1, 3), (2, 5), (7, 4), (1, 7)):
        for n in (5, 50, 200):
            for offset in (0.0, 1e6):
                cases.append((tuple(offset + rng.uniform(-1, 1) for _ in range(n)), up, down))
    worst = 0.0
    with mpmath.workdps(30):
        for x, up, down in cases:
            ref = functions._mp_resample_poly([mpmath.mpf(v) for v in x], up, down)
            s = functions._resample_poly_scales(x, up, down)["y"]
            got = sg.resample_poly(list(x), int(up), int(down))
            for g, r, si in zip(got, ref, s, strict=True):
                worst = max(worst, _rule_c(float(g), to_f64(r), si))
    assert worst <= 2.0**-48, worst / 2.0**-53


# Resampling by a filter of one's own (part 119). The limit and the passband come from the
# documented filter design, the window method: the response of a windowed sinc is the integral
# of the window's transform, a sum of sine integrals for a sum of cosines.


def _design_tail(u):
    """Q(u), the integral of the squared Blackman-Harris window's transform from u DFT bins to
    infinity, divided by the whole integral: what the design passes u bins beyond its cutoff."""
    cosines = [mpmath.mpf(str(a)) for a in functions._BLACKMAN_HARRIS]
    line = {k: cosines[abs(k)] / (2 if k else 1) for k in range(-3, 4)}
    square = {}
    for i, a in line.items():
        for j, b in line.items():
            square[i + j] = square.get(i + j, 0) + a * b
    # The transform of cos(2 pi k t) on |t| < 1/2 is sinc(u - k), and its integral an Si.
    tail = mpmath.fsum(
        c * (mpmath.mpf(1) / 2 - mpmath.si(mpmath.pi * (u - k)) / mpmath.pi)
        for k, c in square.items()
    )
    return tail / mpmath.fsum(square.values())


def test_resampler_limit_is_the_documented_filters_sidelobe():
    f = functions
    with mpmath.workdps(30):
        assert abs(_design_tail(mpmath.mpf(-3000)) - 1) < 1e-12
        # Q falls to its first zero, and the first lobe beyond it is the highest.
        null = mpmath.findroot(_design_tail, (6.7, 6.8), solver="anderson")
        assert abs(null - f._DESIGN_NULL) < 5e-4
        assert all(_design_tail(null * i / 100) > 0 for i in range(100))
        lobes = [
            max(abs(_design_tail(null + lobe + mpmath.mpf(i) / 100)) for i in range(100))
            for lobe in range(12)
        ]
        assert lobes == sorted(lobes, reverse=True)
        assert 0.999 * f._DESIGN_SIDELOBE < lobes[0] < f._DESIGN_SIDELOBE
    assert f._DESIGN_SIDELOBE < f.RESAMPLE_BANDLIMITED.tolerance < 1.05 * f._DESIGN_SIDELOBE


@pytest.mark.parametrize(
    "blocks", [(43, 258), (258, 43), (100, 300), (147, 160), (441, 160), (1029, 1120), (2048, 2048)]
)
def test_resampler_filters_of_every_length_keep_the_limit_in_the_passband(blocks):
    # The response of the finite filter itself, by its cosine sum: within the limit over the
    # passband, and past it a little further on, so the passband is not cut short either.
    taps = functions._design_taps(*blocks, 1)
    edge = functions._passband(*blocks)
    index = np.arange(len(taps)) - len(taps) // 2

    def error(freq):
        return max(abs(taps @ np.cos(2 * np.pi * np.outer(index, freq)) - 1))

    assert error(np.linspace(0, edge, 600)) < functions.RESAMPLE_BANDLIMITED.tolerance
    assert error(np.array([edge + 1 / min(blocks) * edge])) > 1e-7


def test_resampler_blocks_follow_the_documentation():
    # Fft::new: about 256 frames, a whole number of 147 to 160 for 44100 to 48000.
    f = functions._resampler_blocks
    assert f(44100, 48000, 1024, 0) == (294, 320)
    assert f(44100, 48000, 100, 1) == (147, 160)
    assert f(44100, 48000, 300, 1) == (294, 320)
    assert f(48000, 96000, 1024, 0) == (256, 512)
    assert f(48000, 96000, 1024, 1) == (128, 256)
    with pytest.raises(ValueError, match="bad sample rates"):
        functions._rate_ratio(44100.5, 48000)


def test_resample_bandlimited_signals_lie_in_the_passband_and_in_the_clip():
    f = functions
    grid = f.RESAMPLE_BANDLIMITED.grid()
    assert len(grid) == len(set(grid)) == 490
    assert math.exp(-(f._PULSE_REACH**2) / 2) < 1e-12
    for fs_in, fs_out, chunk, fixed, n, freq, center, width, first, step, count in grid:
        blocks = f._resampler_blocks(fs_in, fs_out, chunk, fixed)
        # calculate_cutoff is documented for lengths from 32 to 2048.
        assert 32 <= min(blocks) <= 2048
        assert freq + f._PULSE_REACH / (2 * math.pi * width) <= f._passband(*blocks)
        assert f._PULSE_REACH * width <= min(center, n - 1 - center)
        assert first >= 0 and (first + step * (count - 1)) * fs_in < n * fs_out


def test_resample_bandlimited_matches_the_sampling_theorem():
    # Second route: the signal rebuilt from the clip's samples alone, sum_i x_i sinc(t - i).
    # It differs from the closed form by the parts outside the band and the clip only.
    grid = functions.RESAMPLE_BANDLIMITED.grid()
    with mpmath.workdps(30):
        for point in grid[::23]:
            args = mp(*point)
            want = functions._mp_resample_bandlimited(*args)
            x = functions._mp_resample_bandlimited(1, 1, *args[2:8], 0, 1, args[4])
            for k in range(0, len(want), 6):
                t = (args[8] + args[9] * k) * args[0] / args[1]
                if t == int(t):
                    got = x[int(t)]
                else:
                    # sin(pi (t - i)) = (-1)^i sin(pi t)
                    got = mpmath.fsum(v * (-1) ** i / (t - i) for i, v in enumerate(x))
                    got *= mpmath.sinpi(t) / mpmath.pi
                assert abs(got - want[k]) < 1e-11, (point, k)


def test_resample_bandlimited_scipy_keeps_the_limit_and_a_shift_does_not():
    spec = functions.RESAMPLE_BANDLIMITED
    worst = _scipy_errors(spec)["y"]
    assert 2.5e-8 < worst < 2.8e-8
    # A clip shifted by a hundredth of a sample fails at every point.
    with mpmath.workdps(30):
        for point in spec.grid():
            args = mp(*point)
            right = spec.mpmath_fn(*args)
            args[6] += mpmath.mpf("0.01")
            moved = spec.mpmath_fn(*args)
            assert max(abs(a - b) for a, b in zip(right, moved, strict=True)) > spec.tolerance


def test_resample_length_counts_the_frames_within_the_clip():
    grid = functions.RESAMPLE_LENGTH.grid()
    assert len(grid) == len(set(grid)) == 440
    for fs_in, fs_out, n in grid:
        frames = int(functions._mp_resample_length(fs_in, fs_out, n))
        # The last frame lies before the clip's end, n / fs_in, and the next one does not.
        assert (frames - 1) * int(fs_in) < int(n) * int(fs_out) <= frames * int(fs_in)


@pytest.mark.parametrize("name", ["RESAMPLE", "RESAMPLE_POLY"])
def test_resampling_allowance_is_at_the_rounding_level(name):
    # Part 83's note: T s_i stays at most 1e-9 of the signal's size, and an
    # error of 1e-9 of the signal's size fails on every point.
    spec = getattr(functions, name)
    for args in spec.grid():
        x = args[0]
        size = max(abs(v) for v in x)
        s = spec.scale_fn(*args)["y"]
        assert max(s) * spec.tolerance <= 1e-9 * size, args[1:]
        with mpmath.workdps(50):
            ref = [to_f64(v) for v in spec.mpmath_fn(mp(*x), *map(mpmath.mpf, args[1:]))]
        moved = [r + 1e-9 * size for r in ref]
        assert max(map(_rule_c, moved, ref, s)) > spec.tolerance


@pytest.mark.parametrize("name", ["RESAMPLE", "RESAMPLE_POLY"])
def test_resampling_scipy_within_the_tolerance_reason(name):
    spec = getattr(functions, name)
    assert _scipy_errors(spec)["y"] <= 2.0**-48
    assert spec.tolerance == 1e-13


def test_resampling_findings_fail_rule_c():
    # The crates' wrong values from findings 145 and 146 fail at the dataset's
    # scales (the coordinator's part 83 note: a known error must fail).
    t = functions.RESAMPLE.tolerance
    with mpmath.workdps(50):
        for x, num, crate in [
            ((1.0,), 3, [0.0, 0.0, 0.0]),
            (tuple(map(float, range(1, 10))), 5, [3.500000000000001, 2.132237606619692]),
            (tuple(map(float, range(1, 9))), 6, [2.0, 2.043204321039534]),
        ]:
            ref = _doubles(functions._mp_resample([mpmath.mpf(v) for v in x], num))
            s = functions._resample_scales(x, float(num))["y"]
            assert max(map(_rule_c, crate, ref, s)) > t, (len(x), num)
        x = (1.0, 2.0, 3.0)
        ref = _doubles(functions._mp_resample_poly([mpmath.mpf(v) for v in x], 3, 1))
        s = functions._resample_poly_scales(x, 3.0, 1.0)["y"]
        crate = [1.0006061735537775, 1.0006061735537775, 1.0006061735537775]
        assert _rule_c(crate[0], ref[0], s[0]) <= t
        assert max(map(_rule_c, crate[1:], ref[1:3], s[1:3])) > t


def test_scirs2_signal_findings_254_to_256_fail_rule_c():
    t = 1e-13
    with mpmath.workdps(50):
        # 254: a cosine with period 3, whose power is at 1/3 with the density n/2 = 3.
        x = (1.0, -0.5, -0.5, 1.0, -0.5, -0.5)
        f, psd = map(_doubles, functions._mp_periodogram([mpmath.mpf(v) for v in x], 0, 1))
        assert f == [0.0, 1 / 6, 1 / 3, 0.5]
        assert max(abs(p - w) for p, w in zip(psd, [0.0, 0.0, 3.0, 0.0], strict=True)) < 1e-40
        scales = functions._periodogram_scales(x, 0.0, 1.0)["psd"]
        crate = [0.0, 0.01865480209038361, 0.13888888888888887]
        assert _rule_c(crate[1], psd[1], scales[1]) > t
        assert _rule_c(crate[2], psd[2], scales[2]) > t
        # 255: an impulse, whose output is centered on it; the crate's is two samples later.
        x = tuple(35.0 * (i == 5) for i in range(12))
        args = (5.0, 2.0, 0.0, 1.0, 0.0, 0.0, x)
        ref = _doubles(functions._mp_savgol_filter(*args))
        assert ref == [0, 0, 0, -3, 12, 17, 12, -3, 0, 0, 0, 0]
        scales = functions._savgol_filter_scales(*args)["y"]
        crate = [0.0] * 5 + [-2.9999999999999973, 12.0, 16.999999999999996, 12.0]
        crate += [-2.9999999999999973, 0.0, 0.0]
        assert max(map(_rule_c, crate, ref, scales)) > t
        # 256: downsampling by 8; the crate's filter has 10 samples on each side instead of 80.
        for x, crate, want in [
            ((1.0,), [0.13292237049060895], [0.1250831935330283]),
            (
                tuple(map(float, range(1, 10))),
                [1.7118715591693507, 3.9752123058106705],
                [2.2397107043503515, 4.249208737922907],
            ),
        ]:
            ref = _doubles(functions._mp_resample_poly([mpmath.mpf(v) for v in x], 1, 8))
            assert ref == want
            second = _doubles(_resample_poly_upfirdn(x, 1, 8))
            assert np.allclose(ref, second, rtol=1e-15, atol=0)
            scales = functions._resample_poly_scales(x, 1.0, 8.0)["y"]
            assert min(map(_rule_c, crate, ref, scales)) > t


def _tone_distribution(f):
    """Finding 257: the Wigner-Ville distribution of a tone of 8 Hz (64 samples a second) at the
    frequency f and its 32nd sample: the sum over the lag m of z(32+m) conj(z(32-m)), a tone whose
    phase advances by 2m samples, against e^(-i 2 pi f 2m / 64)."""
    z = [mpmath.expjpi(mpmath.mpf(2 * 8 * k) / 64) for k in range(64)]
    terms = [
        z[32 + m] * mpmath.conj(z[32 - m]) * mpmath.expjpi(-mpmath.mpf(2 * f * 2 * m) / 64)
        for m in range(-31, 32)
    ]
    return mpmath.fsum(terms)


def _reassigned(k):
    """Finding 259: frequency (Hz) and time (s) of bin k of 128, of the 5th frame of a tone of 20.5
    Hz, 256 samples a second, with a Hann window of 65 samples and hops of 32: the window's derivative
    and the window times the distance to its middle (Auger and Flandrin 1995)."""
    start, turn = 4 * 32, lambda j: mpmath.expjpi(-mpmath.mpf(2 * k * j) / 128)
    sums = [mpmath.mpf(0)] * 3
    for j in range(65):
        x = mpmath.cospi(2 * mpmath.mpf(20.5) * (start + j) / 256) * turn(j)
        angle = mpmath.mpf(2 * j) / 64
        w = (1 - mpmath.cospi(angle)) / 2
        slope = mpmath.pi / 64 * mpmath.sinpi(angle)
        sums = [s + x * v for s, v in zip(sums, (w, slope, (j - 32) * w), strict=True)]
    f = mpmath.mpf(256 * k) / 128 - (sums[1] / sums[0]).imag * 256 / (2 * mpmath.pi)
    return f, (start + 32 + (sums[2] / sums[0]).real) / 256


def test_scirs2_signal_findings_257_to_260():
    with mpmath.workdps(50):
        # 257: the tone is at 8 Hz; at 16 Hz, where the crate says the 63 is, there is -1.
        assert abs(_tone_distribution(8) - 63) < 1e-40
        assert abs(_tone_distribution(16) + 1) < 1e-40
        assert max(range(32), key=lambda f: _tone_distribution(f).real) == 8
        # 258: noise of variance 1 has the power n = 4 in a bin on average (Parseval), so each
        # sample is halved; the crate takes the power 1 and keeps 0.8.
        x = [mpmath.mpf(v) for v in (1, 1, 1, -1)]
        assert functions._mp_wiener_spectrum(x, 4) == [0.5, 0.5, 0.5, -0.5]
        assert _wiener_spectrum_dft(x, 4) == [0.5, 0.5, 0.5, -0.5]
        crate = [0.799999999984, 0.799999999984, 0.799999999984, -0.799999999984]
        assert min(map(_rule_c, crate, [0.5, 0.5, 0.5, -0.5], [4.0] * 4)) > 1e-13
        # 259: every bin next to the tone moves to it; the crate's go to -335, -47 and 227 Hz.
        # (Its image at -20.5 Hz shifts them by about 0.01 Hz.)
        for k, want, crate in [
            (9, 20.512196376653588, -335.075),
            (10, 20.495840211704834, -47.297),
            (11, 20.49240118578946, 226.542),
        ]:
            f, time = _reassigned(k)
            assert to_f64(f) == want
            assert abs(want - 20.5) < 0.02 < abs(crate - 20.5), k
            assert abs(time - 0.625) < 1e-4 < abs(0.752 - 0.625), (k, time)
        # 260: with one segment |X1 X2 conj(X12)| over |X1 X2| |X12| is 1; an impulse has X = 1. The
        # crate divides by the root of three powers P / 8, those between 0 and 4 doubled.
        power = [mpmath.mpf(1 if k in (0, 4) else 2) / 8 for k in range(5)]
        for i, j, crate in [(0, 0, 22.6274), (0, 1, 11.3137), (1, 1, 8.0)]:
            assert abs(1 / mpmath.sqrt(power[i] * power[j] * power[i + j]) - crate) < 1e-4


def test_scirs2_signal_findings_321_to_323():
    with mpmath.workdps(50):
        # 321: the periodic Hann window for 4 samples is 0, 1/2, 1, 1/2; the crate has its square.
        ones = [mpmath.mpf(1)] * 4
        f, b = functions._mp_bispectrum(ones, 4, 1, mpmath.mpf(1))
        assert _doubles(f) == [0.0, 0.25, 0.5] and abs(b[0] - 8) < 1e-45
        window = [mpmath.sinpi(mpmath.mpf(j) / 4) ** 2 for j in range(4)]
        assert abs(sum(w * w for w in window) ** 3 - 3.375) < 1e-45
        assert _doubles(functions._mp_bispectrum(ones, 7, 0, mpmath.mpf(1))[0])[-1] == 3 / 7
        # 322: the filter depends on ratios alone, so the size of the signal goes through it.
        x = [mpmath.mpf(v) for v in (3, -1, 2, 0, -2, 1, -3, 1)]
        for size in (1, mpmath.mpf(10) ** -6):
            got = functions._mp_wiener_filter([v * size for v in x], size**2, 0, 1)
            want = functions._mp_wiener_filter(x, mpmath.mpf(1), 0, 1)
            assert max(abs(g / size - w) for g, w in zip(got, want, strict=True)) < 1e-40
        # 323: two tones in the bins 4 and 7 of 256. The crate's noise is the mean power of the bins 192 to
        # 255, which hold their images; the bins 96 to 160 are empty.
        tones = [
            mpmath.cospi(mpmath.mpf(8 * k) / 256) + mpmath.cospi(mpmath.mpf(14 * k) / 256) / 10
            for k in range(256)
        ]
        powers = _powers_by_autocorrelation(tones[:128], 256)  # any signal: symmetric bins
        assert abs(powers[3] - powers[253]) < 1e-40
        x4, x7, x100 = (
            mpmath.fsum(
                v * mpmath.expjpi(-mpmath.mpf(2 * b * k) / 256) for k, v in enumerate(tones)
            )
            for b in (4, 7, 100)
        )
        assert abs(x4 - 128) < 1e-40 and abs(x7 - 12.8) < 1e-14 and abs(x100) < 1e-40
        noise = (abs(x4) ** 2 + abs(x7) ** 2) / 64
        for bin_, amplitude, crate in [(x4, 1, 0.9845), (x7, 0.1, 0.0388)]:
            power = abs(bin_) ** 2
            assert abs(amplitude * power / (power + noise) - crate) < 1e-4


def test_sci_rs_finding_261():
    with mpmath.workdps(50):
        line = [mpmath.mpf(v) for v in range(-2, 3)]
        sine = [mpmath.sinpi(mpmath.mpf(i) / 5) for i in range(38)]
        lines = [(6, 10), (4, 4), (0, -1), (0, -4), (0, -4)]
        sines = [
            (17.30977, 18.687683316085529),
            (13.991371, 14.614343970562139),
            (5.3036876, 5.3036870634525995),
        ]
        for x, rows in [(line, lines), (sine, sines)]:
            n, mean = len(x), mpmath.fsum(x) / len(x)
            y = [v - mean for v in x]
            # The lags are also the inverse transform of the power spectrum of the
            # signal with n zeros behind it (Wiener-Khinchin).
            m = 2 * n
            power = [
                abs(
                    mpmath.fsum(
                        v * mpmath.expjpi(-2 * mpmath.mpf(k * i) / m) for i, v in enumerate(y)
                    )
                )
                ** 2
                for k in range(m)
            ]
            for h, (crate, want) in enumerate(rows):
                products = [y[i] * y[i + h] for i in range(n - h)]
                true = mpmath.fsum(products)
                spectral = mpmath.fsum(
                    p * mpmath.cospi(mpmath.mpf(2 * k * h) / m) for k, p in enumerate(power)
                )
                assert abs(spectral / m - true) < 1e-40
                assert to_f64(true) == want
                # The crate's value has only the products in whole tiles of 4.
                tiles = mpmath.fsum(products[: (n - h) // 4 * 4])
                assert abs(tiles - crate) < 1e-5
                assert (abs(true - crate) > 0.1) == ((n - h) % 4 != 0)


def _group_delay(b, a, w):
    """-d arg H / dw: for each polynomial the average of k with the weights c_k e^(-jwk)."""

    def delay(c):
        terms = [v * mpmath.expj(-w * k) for k, v in enumerate(c)]
        return (mpmath.fsum(k * t for k, t in enumerate(terms)) / mpmath.fsum(terms)).real

    return delay(b) - delay(a)


def test_scirs2_signal_finding_262():
    import scipy.signal as sg

    def phase(w):
        z = mpmath.expj(-w)
        return mpmath.arg(mpmath.polyval(b[::-1], z) / mpmath.polyval(a[::-1], z))

    # The crate's step: 1e-6 to each side.
    with mpmath.workdps(50):
        step = mpmath.mpf(1e-6)
        pi = mpmath.mpf(math.pi)
        shift, triangle = ([0, 0, 1], [1, 0, 0]), ([1, 2, 3, 4, 3, 2, 1], [1])
        for (b, a), w, want, crate in [
            (shift, pi / 4, 2, 2),
            (shift, pi / 2, 2, -3141590.653848242),
            (triangle, pi / 3, 3, -3141589.653848241),
            (triangle, mpmath.mpf(1), 3, 3),
            (([1], [1, -0.5]), pi / 2, -0.2, None),
        ]:
            true = _group_delay(b, a, w)
            assert abs(true - want) < 1e-15
            # The independent route: the derivative of the phase, by a short step
            # over which the phase is unwrapped.
            h = mpmath.mpf(10) ** -15
            change = mpmath.arg(mpmath.expj(phase(w + h) - phase(w - h)))
            assert abs(-change / (2 * h) - true) < 1e-25
            if crate is not None:
                plain = -(phase(w + step) - phase(w - step)) / (2 * step)
                assert abs(plain - crate) < 1e-3
        for (b, a), w in [(shift, math.pi / 2), (triangle, math.pi / 3)]:
            ours = sg.group_delay((b, a), [w])[1][0]
            assert abs(ours - _group_delay(b, a, mpmath.mpf(w))) < 1e-14


# Convolution and correlation (part 87): the datasets' route is the exact
# sum of products; the independent route is the convolution (or correlation)
# theorem, a zero-padded DFT in mpmath, and the modes are checked against
# SciPy on whole numbers, where its integer arithmetic is exact.


def _dft_axis(a, shape, axis, sign):
    """The DFT of a row-major array along one axis (sign -1 forward, +1 inverse)."""
    n = shape[axis]
    w = [mpmath.expjpi(sign * 2 * mpmath.mpf(k) / n) for k in range(n)]
    out = {}
    for i in itertools.product(*(range(m) for m in shape)):
        total = 0
        for j in range(n):
            src = i[:axis] + (j,) + i[axis + 1 :]
            total += a[src] * w[(i[axis] * j) % n]
        out[i] = total
    return out


def _dft_conv(x_shape, x, h_shape, h, mode, correlate):
    """convolve or correlate through the DFT of zero-padded arrays."""
    xs = tuple(int(v) for v in x_shape)
    hs = tuple(int(v) for v in h_shape)
    full = tuple(n + k - 1 for n, k in zip(xs, hs, strict=True))
    index = list(itertools.product(*(range(m) for m in full)))

    def padded(shape, values):
        a = dict.fromkeys(index, mpmath.mpf(0))
        for i, v in zip(itertools.product(*(range(m) for m in shape)), values, strict=True):
            a[i] = mpmath.mpf(v)
        return a

    fx, fh = padded(xs, x), padded(hs, h)
    for axis in range(len(full)):
        fx = _dft_axis(fx, full, axis, -1)
        fh = _dft_axis(fh, full, axis, -1)
    prod = {i: fx[i] * (mpmath.conj(fh[i]) if correlate else fh[i]) for i in index}
    for axis in range(len(full)):
        prod = _dft_axis(prod, full, axis, 1)
    size = math.prod(full)
    # Correlation lags m = i - (len_h - 1) sit at m mod N in the circular result.
    shift = tuple(k - 1 for k in hs) if correlate else (0,) * len(hs)
    window = functions._conv_window(xs, hs, functions._CONV_MODES[int(mode)])
    out = []
    for i in itertools.product(*window):
        j = tuple((a - s) % m for a, s, m in zip(i, shift, full, strict=True))
        out.append(prod[j].real / size)
    return out


def test_convolution_matches_the_dft_route():
    grid = functions.CONVOLVE.grid()
    # Every 2-D point and every third 1-D point (the 33-sample signals with
    # the 7-tap kernel among them).
    cases = [a for k, a in enumerate(grid) if len(a[0]) == 2 or k % 3 == 0]
    with mpmath.workdps(40):
        for args in cases:
            for mp_fn, corr in ((functions._mp_convolve, False), (functions._mp_correlate, True)):
                exact = mp_fn(*args)
                dft = _dft_conv(*args, corr)
                assert len(exact) == len(dft)
                size = max((abs(v) for v in args[1]), default=0) * math.fsum(map(abs, args[3]))
                for e, d in zip(exact, dft, strict=True):
                    assert abs(e - d) <= mpmath.mpf(10) ** -30 * size, (args[0], args[2], args[4])


def test_convolution_modes_match_scipy_on_whole_numbers():
    import numpy as np
    import scipy.signal as sg

    rng = random.Random(87)
    shapes = [((n,), (k,)) for n in range(1, 13) for k in range(1, 13)]
    shapes += [
        ((r, c), (kr, kc))
        for r, c, kr, kc in itertools.product((1, 2, 5), (1, 3, 4), (1, 2, 3), (1, 2, 5))
    ]
    for xs, hs in shapes:
        x = tuple(float(rng.randint(-9, 9)) for _ in range(math.prod(xs)))
        h = tuple(float(rng.randint(-9, 9)) for _ in range(math.prod(hs)))
        a = np.array(x, dtype=np.int64).reshape(xs)
        b = np.array(h, dtype=np.int64).reshape(hs)
        for code, mode in enumerate(functions._CONV_MODES):
            if mode == "valid" and any(k > n for n, k in zip(xs, hs, strict=True)):
                continue
            args = (tuple(map(float, xs)), x, tuple(map(float, hs)), h, float(code))
            want = sg.convolve(a, b, mode=mode, method="direct").ravel().tolist()
            assert [float(v) for v in functions._mp_convolve(*args)] == want, (xs, hs, mode)
            want = sg.correlate(a, b, mode=mode, method="direct").ravel().tolist()
            assert [float(v) for v in functions._mp_correlate(*args)] == want, (xs, hs, mode)
    # fftconvolve is the same function as convolve.
    assert functions.FFTCONVOLVE.mpmath_fn is functions._mp_convolve


def test_convolution_zeros_are_exact():
    alt = tuple(float((-1) ** k) for k in range(8))
    args = ((8.0,), alt, (2.0,), (0.5, 0.5), 2.0)
    with mpmath.workdps(50):
        assert all(v == 0 for v in functions._mp_convolve(*args))
        assert all(v == 0 for v in functions._mp_correlate(*args))
    with pytest.raises(ValueError):
        functions._mp_convolve((2.0,), (1.0, 2.0), (3.0,), (1.0, 1.0, 1.0), 2.0)
    with pytest.raises(ValueError):
        functions._mp_convolve((3.0,), (1.0, 2.0), (1.0,), (1.0,), 0.0)


def _conv_random_cases():
    rng = random.Random(870)
    for n, k in ((300, 1), (300, 7), (300, 64), (200, 200), (64, 300), (101, 33), (40, 17)):
        for offset in (0.0, 1e4, 1e8):
            x = tuple(offset + rng.gauss(0, 1) for _ in range(n))
            h = tuple(rng.gauss(0, 1) for _ in range(k))
            yield (float(n),), x, (float(k),), h
    for (r, c), (kr, kc) in (
        ((15, 20), (5, 5)),
        ((12, 25), (3, 9)),
        ((8, 8), (8, 8)),
        ((17, 9), (4, 11)),
    ):
        for offset in (0.0, 1e6):
            x = tuple(offset + rng.gauss(0, 1) for _ in range(r * c))
            h = tuple(rng.gauss(0, 1) for _ in range(kr * kc))
            yield (float(r), float(c)), x, (float(kr), float(kc)), h


def _conv_bound_worst(scipy_fn, scale_fn, mp_fn, method):
    import numpy as np

    worst = 0.0
    with mpmath.workdps(30):
        for xs, x, hs, h in _conv_random_cases():
            for code, mode in enumerate(functions._CONV_MODES):
                if mode == "valid" and any(k > n for n, k in zip(xs, hs, strict=True)):
                    continue
                args = (xs, x, hs, h, float(code))
                ref = [to_f64(v) for v in mp_fn(*args)]
                s = scale_fn(*args)["y"]
                a = np.array(x).reshape(tuple(map(int, xs)))
                b = np.array(h).reshape(tuple(map(int, hs)))
                kw = {"method": method} if method else {}
                got = scipy_fn(a, b, mode=mode, **kw).ravel()
                for g, r, si in zip(got, ref, s, strict=True):
                    worst = max(worst, _rule_c(float(g), r, si))
    return worst


def test_convolution_direct_scale_bounds_a_double_evaluation():
    # A direct sum in any order errs by at most (terms) 2^-53 times the sum of
    # |terms|; SciPy's direct method on random arrays of up to 300 samples
    # (up to 300 terms per element, also with a large offset).
    import scipy.signal as sg

    for scipy_fn, scale_fn, mp_fn in (
        (sg.convolve, functions._convolve_scales, functions._mp_convolve),
        (sg.correlate, functions._correlate_scales, functions._mp_correlate),
    ):
        worst = _conv_bound_worst(scipy_fn, scale_fn, mp_fn, "direct")
        assert worst <= 2.0**-48, worst / 2.0**-53


def test_fftconvolve_scale_bounds_a_double_evaluation():
    import scipy.signal as sg

    worst = _conv_bound_worst(
        sg.fftconvolve, functions._fftconvolve_scales, functions._mp_convolve, None
    )
    assert worst <= 2.0**-48, worst / 2.0**-53


def test_convolution_scales_are_the_written_ones():
    for args in functions.CONVOLVE.grid():
        xs, x, hs, h, _ = args
        with mpmath.workdps(50):
            ref = [abs(to_f64(v)) for v in functions._mp_convolve(*args)]
        direct = functions._convolve_scales(*args)["y"]
        assert len(direct) == len(ref)
        # The sum of |terms| bounds |y_i| and is at most max|x| sum|h|.
        top = max(map(abs, x)) * math.fsum(map(abs, h))
        assert all(
            r <= s * (1 + 2.0**-50) and s <= top * (1 + 2.0**-50) for r, s in zip(ref, direct)
        )
        (fft,) = set(functions._fftconvolve_scales(*args)["y"])
        assert len(functions._fftconvolve_scales(*args)["y"]) == len(ref)
        # Work in units of the largest sample so squares cannot overflow.
        ux, uh = max(map(abs, x)) or 1.0, max(map(abs, h)) or 1.0
        l1x, l1h = math.fsum(abs(v) / ux for v in x), math.fsum(abs(v) / uh for v in h)
        l2x = math.sqrt(math.fsum((v / ux) ** 2 for v in x))
        l2h = math.sqrt(math.fsum((v / uh) ** 2 for v in h))
        want = min(l2x * l1h, l1x * l2h)
        assert abs(fft / (ux * uh) - want) <= 1e-14 * want, (xs, hs)
        assert max(direct) <= fft * (1 + 2.0**-50)


def test_convolution_grid_has_the_described_shape():
    grid = functions.CONVOLVE.grid()
    assert functions.CORRELATE.grid() == grid == functions.FFTCONVOLVE.grid()
    assert len(grid) == len(set(grid)) == 385
    counts = {}
    for xs, _, hs, _, mode in grid:
        counts[(len(xs), int(mode))] = counts.get((len(xs), int(mode)), 0) + 1
        assert mode != 2 or all(k <= n for n, k in zip(xs, hs, strict=True))
    assert counts == {(1, 0): 185, (1, 1): 75, (1, 2): 57, (2, 0): 24, (2, 1): 24, (2, 2): 20}
    assert {int(xs[0]) for xs, *_ in grid if len(xs) == 1} == set(functions._CONV_LENGTHS_1D)


@pytest.mark.parametrize("name", ["CONVOLVE", "CORRELATE", "FFTCONVOLVE"])
def test_convolution_scipy_within_the_tolerance_reason(name):
    spec = getattr(functions, name)
    assert _scipy_errors(spec)["y"] <= 2.0**-48
    assert spec.tolerance == 1e-13


@pytest.mark.parametrize("name", ["CONVOLVE", "CORRELATE", "FFTCONVOLVE"])
def test_convolution_allowance_is_at_the_rounding_level(name):
    # Part 83's note: T s_i stays at most 1e-9 of the largest possible output
    # (max|x| sum|h|), and an error of 1e-9 of it fails on every point.
    spec = getattr(functions, name)
    for args in spec.grid():
        x, h = args[1], args[3]
        size = max(map(abs, x)) * math.fsum(map(abs, h))
        s = spec.scale_fn(*args)["y"]
        assert max(s) * spec.tolerance <= 1e-9 * size, (args[0], args[2], args[4])
        with mpmath.workdps(50):
            ref = [to_f64(v) for v in spec.mpmath_fn(*args)]
        moved = [r + 1e-9 * size for r in ref]
        assert max(map(_rule_c, moved, ref, s)) > spec.tolerance


def test_convolution_known_errors_fail_rule_c():
    # Mistakes a convolution can make all fail at the datasets' scales: the
    # "same" window off by one sample for an even kernel, a kernel that is not
    # reversed, and an FFT result in single precision.
    import numpy as np
    import scipy.signal as sg

    t = functions.CONVOLVE.tolerance
    ramp = tuple(float(k + 1) for k in range(8))
    with mpmath.workdps(50):
        args = ((8.0,), ramp, (2.0,), (0.5, 0.5), 1.0)
        ref = [to_f64(v) for v in functions._mp_convolve(*args)]
        s = functions._convolve_scales(*args)["y"]
        full = sg.convolve(ramp, (0.5, 0.5))
        shifted = list(full[1:9])  # start 1 instead of (9 - 8) // 2 = 0
        assert max(map(_rule_c, shifted, ref, s)) > t
        args = ((8.0,), ramp, (3.0,), (0.1, -0.2, 0.4), 0.0)
        ref = [to_f64(v) for v in functions._mp_convolve(*args)]
        s = functions._convolve_scales(*args)["y"]
        flipped = sg.correlate(ramp, (0.1, -0.2, 0.4), mode="full")
        assert max(map(_rule_c, flipped, ref, s)) > t
        dec = functions._hilbert_signals(33)[5]
        args = ((33.0,), dec, (7.0,), functions._CONV_KERNELS_1D[4], 0.0)
        ref = [to_f64(v) for v in functions._mp_convolve(*args)]
        s = functions._fftconvolve_scales(*args)["y"]
        single = sg.fftconvolve(np.float32(dec), np.float32(functions._CONV_KERNELS_1D[4]))
        assert max(map(_rule_c, map(float, single), ref, s)) > t


# --- the densities of part 95 ----------------------------------------------------


def _density_grid(spec, size):
    """A density's grid without its poles, after checking its size and tags."""
    grid = spec.grid()
    assert len(grid) == len(set(grid)) == size
    return [args for args in grid if POLE not in spec.input_tags(*args)]


def test_norm_pdf_matches_mpmath_npdf_and_its_logarithm():
    grid = _density_grid(functions.NORM_PDF, 687)
    assert functions.NORM_LOGPDF.grid() == [*functions.NORM_PDF.grid()]
    with mpmath.workdps(50):
        for (x,) in grid:
            v = functions._mp_norm_pdf(*mp(x))
            # Above |x| of about 1e20 the exponent alone needs more digits.
            with mpmath.workdps(700):
                direct = mpmath.exp(-(mpmath.mpf(x) ** 2) / 2) / mpmath.sqrt(2 * mpmath.pi)
                if abs(x) < 1e10:
                    assert close(v, mpmath.npdf(x)), x
                    assert close(functions._mp_norm_logpdf(*mp(x)), mpmath.log(direct)), x
            assert to_f64(v) == to_f64(direct), x


def test_norm_pdf_is_the_derivative_of_the_cdf():
    # A central difference; the cdf near 1 needs the extra digits.
    with mpmath.workdps(90):
        for x in (-37.6, -5.0, -0.5, 0.0, 1.3, 9.7):
            h = mpmath.mpf(10) ** -12
            hi, lo = (functions._mp_norm_cdf(mpmath.mpf(x) + s * h) for s in (1, -1))
            assert close(functions._mp_norm_pdf(*mp(x)), (hi - lo) / (2 * h), digits=20)


def test_t_density_matches_the_beta_function_form():
    # The separate route _mp_t_pdf (a power and mpmath's beta function), with
    # digits for the 1 + x^2 / df it forms, over the whole grid up to df = 1e10.
    grid = _density_grid(functions.T_PDF, 1470)
    assert functions.T_LOGPDF.grid() == functions.T_PDF.grid()
    checked = 0
    for df, x in grid:
        if df > 1e10:
            continue
        with mpmath.workdps(80):
            route = functions._mp_t_pdf(*mp(df, x))
        with mpmath.workdps(50):
            assert close(functions._mp_t_density(*mp(df, x)), route, digits=38), (df, x)
            assert close(functions._mp_t_logpdf(*mp(df, x)), mpmath.log(route), digits=38)
        checked += 1
    assert checked == 27 * 49


def test_t_density_closed_forms():
    # df = 1 (Cauchy), 2, 3, 4 (A&S 26.7.3 and 26.7.4 differentiated).
    with mpmath.workdps(50):
        for x in (0.0, 1e-10, 0.5, -5.0, 38.0, 1e30, 1e200):
            (z,) = mp(x)
            forms = {
                1.0: 1 / (mpmath.pi * (1 + z**2)),
                2.0: (2 + z**2) ** mpmath.mpf(-1.5),
                3.0: 6 * mpmath.sqrt(3) / (mpmath.pi * (3 + z**2) ** 2),
                4.0: 12 * (4 + z**2) ** mpmath.mpf(-2.5),
            }
            for df, form in forms.items():
                assert close(functions._mp_t_density(*mp(df, x)), form), (df, x)


def test_t_density_tends_to_the_normal_density():
    # log f(x; v) = log phi(x) + (x^4 - 2 x^2 - 1) / (4 v)
    #               - (2 x^6 - 3 x^4) / (12 v^2) + O(x^8 / v^3),
    # from the series of log(1 + u) and of the gamma ratio (DLMF 5.11.8). It
    # covers the df above 1e10, where the beta-function route is not used.
    with mpmath.workdps(50):
        for df in (1e8, 1e10, 1e12, 1e16, 1e20):
            for x in (0.0, 0.5, 5.0, 38.0):
                v, z = mp(df, x)
                series = functions._mp_norm_logpdf(z) + (z**4 - 2 * z**2 - 1) / (4 * v)
                series -= (2 * z**6 - 3 * z**4) / (12 * v**2)
                bound = (z**8 + 1) / v**3 + mpmath.mpf(10) ** -45
                assert abs(functions._mp_t_logpdf(v, z) - series) <= bound, (df, x)


def test_t_logpdf_is_never_near_zero():
    # The tolerance reason's bound: log f <= log phi(0) = -0.918...
    with mpmath.workdps(50):
        for df in {df for df, _ in functions.T_LOGPDF.grid()}:
            assert functions._mp_t_logpdf(*mp(df, 0.0)) <= -mpmath.log(2 * mpmath.pi) / 2 < -0.918


def _same_density(v, route):
    # Equal to 40 digits, or both far below the smallest double: the exponent
    # of e^-x at x = 1e100 and above has more digits than either route keeps.
    return close(v, route) or max(v, route) < mpmath.mpf(2) ** -2000


def test_gamma_density_matches_the_direct_product():
    # x^(a - 1) e^-x / Gamma(a) with mpmath's gamma function itself: mpmath
    # numbers neither overflow nor underflow.
    grid = _density_grid(functions.GAMMA_PDF, 1162)
    for a, x in grid:
        with mpmath.workdps(80):
            am, xm = mp(a, x)
            route = xm ** (am - 1) * mpmath.exp(-xm) / mpmath.gamma(am)
        with mpmath.workdps(50):
            v = functions._mp_gamma_density(*mp(a, x))
            assert _same_density(v, route), (a, x)


def test_gamma_density_closed_forms_and_recurrence():
    with mpmath.workdps(50):
        for x in (1e-300, 0.3, 7.0, 750.0):
            (z,) = mp(x)
            assert close(functions._mp_gamma_density(*mp(1.0, x)), mpmath.exp(-z))
            half = mpmath.exp(-z) / mpmath.sqrt(mpmath.pi * z)
            assert close(functions._mp_gamma_density(*mp(0.5, x)), half)
            for a in (0.1, 2.5, 150.0, 1e6):
                # f(x; a + 1) = f(x; a) x / a
                am = mpmath.mpf(a)
                up = functions._mp_gamma_density(am + 1, z)
                assert close(up, functions._mp_gamma_density(am, z) * z / am), (a, x)


def test_chi2_density_matches_its_own_formula_and_closed_forms():
    grid = _density_grid(functions.CHI2_PDF, 1032)
    for df, x in grid:
        with mpmath.workdps(80):
            half, xm = mpmath.mpf(df) / 2, mpmath.mpf(x)
            route = xm ** (half - 1) * mpmath.exp(-xm / 2) / (2**half * mpmath.gamma(half))
        with mpmath.workdps(50):
            v = functions._mp_chi2_density(*mp(df, x))
            assert _same_density(v, route), (df, x)
    with mpmath.workdps(50):
        for x in (0.01, 3.0, 1400.0):
            (z,) = mp(x)
            # df = 1: X = Z^2 for a standard normal Z; df = 2: exponential.
            square = functions._mp_norm_pdf(mpmath.sqrt(z)) / mpmath.sqrt(z)
            assert close(functions._mp_chi2_density(*mp(1.0, x)), square)
            assert close(functions._mp_chi2_density(*mp(2.0, x)), mpmath.exp(-z / 2) / 2)


def test_beta_density_matches_the_direct_product_and_exact_values():
    grid = _density_grid(functions.BETA_PDF, 1985)
    for a, b, x in grid:
        with mpmath.workdps(80):
            am, bm, xm = mp(a, b, x)
            route = xm ** (am - 1) * (1 - xm) ** (bm - 1) / mpmath.beta(am, bm)
        with mpmath.workdps(50):
            v = functions._mp_beta_pdf(*mp(a, b, x))
            assert close(v, route) if 0 < x < 1 else abs(v - route) <= abs(v) * 1e-40, (a, b, x)
        if a == int(a) and b == int(b) and a + b <= 200:
            # 1 / B(a, b) = (a + b - 1) C(a + b - 2, a - 1) in rational arithmetic
            n, q = int(a + b) - 2, Fraction(x)
            exact = (n + 1) * math.comb(n, int(a) - 1)
            exact *= q ** (int(a) - 1) * (1 - q) ** (int(b) - 1)
            assert to_f64(v) == float(exact), (a, b, x)


def test_density_poles_are_the_infinite_ends():
    assert functions._gamma_pdf_tags(0.9, 0.0) == [POLE]
    assert functions._gamma_pdf_tags(1.0, 0.0) == functions._gamma_pdf_tags(0.9, 5e-324) == []
    assert functions._chi2_pdf_tags(1.5, 0.0) == [POLE]
    assert functions._chi2_pdf_tags(2.0, 0.0) == []
    assert functions._beta_pdf_tags(0.5, 1.0, 0.0) == [POLE]
    assert functions._beta_pdf_tags(1.0, 0.5, 1.0) == [POLE]
    assert functions._beta_pdf_tags(1.0, 0.5, 0.0) == functions._beta_pdf_tags(0.5, 1.0, 1.0) == []


def test_scipy_beta_pdf_raises_only_at_the_smallest_double():
    for a, b, x in functions.BETA_PDF.grid():
        if math.isnan(functions._sc_beta_pdf(a, b, x)):
            assert x == 5e-324 and a < 1


@pytest.mark.parametrize(
    "name",
    ["norm_pdf", "t_pdf", "gamma_pdf", "chi2_pdf", "beta_pdf", "invgamma_pdf", "chi_pdf", "f_pdf"],
)
def test_density_log_magnitude_matches_the_tolerance_reason(name):
    # exp of a correctly rounded log f loses |log f| 2^-53 at a normal result;
    # the largest |log f| is log(2^1024) = 709.8 (2^-1022 gives 708.4).
    (spec,) = [s for s in functions.ALL if s.name == name]
    largest = 0
    for _, r in _data_points(name):
        y = r["mpmath"]["y"][0]
        if isinstance(y, float) and y >= 2.0**-1022:
            largest = max(largest, abs(math.log(y)))
    assert 690 < largest < 709.8
    assert 709.8 * 2.0**-53 < 7.9e-14 < spec.tolerance


def _stirling_remainder(z):
    # log Gamma(z + 1) - ((z + 1/2) log z - z + log(2 pi) / 2) (DLMF 5.11.1);
    # from the exact value below 16, where the series is not yet accurate.
    if z < 16:
        with mpmath.workdps(30):
            m = mpmath.mpf(z)
            stirling = (m + 0.5) * mpmath.log(m) - m + mpmath.log(2 * mpmath.pi) / 2
            return float(mpmath.loggamma(m + 1) - stirling)
    w = 1 / (z * z)
    return (1 / 12 - w * (1 / 360 - w * (1 / 1260 - w * (1 / 1680 - w / 1188)))) / z


def _deviance(k, rate):
    # k log(k / rate) + rate - k without cancellation (Loader 2000): a series
    # in v = (k - rate) / (k + rate), used up to v = 1/2, beyond which the
    # direct form loses less than a factor of 3.
    d = k - rate
    if abs(d) >= 0.5 * (k + rate):
        return k * math.log(k / rate) - d
    v = d / (k + rate)
    total, term = d * v, 2 * k * v
    for j in range(1, 1000):
        term *= v * v
        new = total + term / (2 * j + 1)
        if new == total:
            break
        total = new
    return total


def test_gamma_tolerance_is_within_reach_of_a_double_evaluation():
    # Loader's saddle-point form of the Poisson probability at k = a - 1, in
    # plain doubles, stays within gamma_pdf's tolerance at every shape above 1,
    # including the ones where the log-gamma form loses every digit (a = 1e15).
    checked, spec = 0, functions.GAMMA_PDF
    for (a, x), r in _data_points("gamma_pdf"):
        true = r["mpmath"]["y"][0]
        if a <= 1 or x < 1e-300 or x > 1e300:
            continue
        k = a - 1
        log = -_stirling_remainder(k) - _deviance(k, x)
        got = math.exp(log) / math.sqrt(2 * math.pi * k) if log > -760 else 0.0
        assert abs(got - true) <= spec.tolerance * max(true, 2.0**-1022), (a, x)
        checked += 1
    assert checked == 881


def test_t_tolerance_is_within_reach_of_a_double_evaluation():
    # The gamma ratio from its asymptotic series (DLMF 5.11.8 at half-integer
    # shifts) and x^2 / df in logs, in plain doubles, for df >= 100: within the
    # tolerances of t_pdf and t_logpdf at every point, also where x^2 overflows
    # and at df = 1e20.
    checked = 0
    logs = {args: r["mpmath"]["y"][0] for args, r in _data_points("t_logpdf")}
    for (df, x), r in _data_points("t_pdf"):
        if df < 100:
            continue
        # log(Gamma((v + 1) / 2) / Gamma(v / 2) / sqrt(v / 2))
        ratio = -1 / (4 * df) + 1 / (24 * df**3) - 1 / (20 * df**5)
        u = (abs(x) / math.sqrt(df)) ** 2 if abs(x) < 1e150 else math.inf
        tail = math.log1p(u) if u < math.inf else 2 * math.log(abs(x)) - math.log(df)
        log = ratio - math.log(2 * math.pi) / 2 - (df + 1) / 2 * tail
        true, true_log = r["mpmath"]["y"][0], logs[df, x]
        got = math.exp(log) if log > -760 else 0.0
        assert abs(got - true) <= functions.T_PDF.tolerance * max(true, 2.0**-1022), (df, x)
        assert abs(log - true_log) <= functions.T_LOGPDF.tolerance * abs(true_log), (df, x)
        checked += 1
    assert checked == 13 * 49


# --- correlation tests: Pearson, Spearman, Kendall ------------------------------


def _correlation_points(spec):
    return [p for p in spec.grid() if not spec.input_tags(*p)]


def test_correlation_constant_samples_are_tagged():
    # A constant sample gives 0 / 0; the grids hold x, y, both and a value (0.1)
    # whose rounded mean differs from it.
    for spec in (functions.PEARSONR, functions.SPEARMANR, functions.KENDALLTAU):
        tagged = [p[:2] for p in spec.grid() if spec.input_tags(*p)]
        assert tagged == list(functions._CORR_CONSTANT)
        assert all(functions._corr_tags(*p[:2]) == [] for p in _correlation_points(spec))
    assert sum([0.1, 0.1, 0.1]) / 3 != 0.1


def test_correlation_grids_have_the_cases_they_describe():
    pearson = _correlation_points(functions.PEARSONR)
    with mpmath.workdps(50):
        rs = [functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(a))[0] for x, y, a in pearson]
    assert {-1, 0, 1} <= set(rs)
    assert min(rs) == -1 and 0.04 < min(abs(r) for r in rs if r) < 0.05
    ties = [p for p in _correlation_points(functions.SPEARMANR) if len(set(p[0])) < len(p[0])]
    assert len(ties) == 36
    for x, y in functions.PEARSONR_NEAR.grid():
        sxx, syy, sxy = functions._corr_sums(x, y)
        assert 1e-17 < 1 - sxy * sxy / (sxx * syy) < 1.2e-12


@pytest.mark.parametrize("point", _correlation_points(functions.PEARSONR)[::3])
def test_pearsonr_statistic_matches_the_centred_formula(point):
    # r from deviations about the mean in mpmath, against the exact raw sums.
    x, y, alt = point
    with mpmath.workdps(80):
        xs, ys = mp(*x), mp(*y)
        r, _ = functions._mp_pearsonr(xs, ys, mpmath.mpf(alt))
        mx, my = mpmath.fsum(xs) / len(xs), mpmath.fsum(ys) / len(ys)
        dx, dy = [v - mx for v in xs], [v - my for v in ys]
        norm = mpmath.sqrt(mpmath.fdot(dx, dx) * mpmath.fdot(dy, dy))
        assert abs(r - mpmath.fdot(dx, dy) / norm) < mpmath.mpf(10) ** -60


def _null_tail(n, r, e):
    """P(R >= r) for r >= 0 from the null density of r itself (Fisher 1915),
    (1 - u^2)^((n - 4) / 2) / B(1/2, (n - 2) / 2), without Student's t; e = 1 - r^2.
    Closed forms for n = 3 (arcsine law) and n = 4 (uniform on [-1, 1])."""
    if n == 3:
        return mpmath.asin(mpmath.sqrt(e)) / mpmath.pi
    if n == 4:
        return e / (1 + r) / 2
    # u = 1 - (1 - r) s: smooth on [0, 1] up to a power of s at 0.
    d = e / (1 + r)
    k = mpmath.mpf(n - 4) / 2
    integral = mpmath.quad(lambda s: s**k * (2 - d * s) ** k, [0, 1])
    return d ** (k + 1) * integral / mpmath.beta(0.5, mpmath.mpf(n - 2) / 2)


@pytest.mark.parametrize(
    "spec", [functions.PEARSONR, functions.PEARSONR_NEAR, functions.SPEARMANR], ids=lambda s: s.name
)
def test_correlation_pvalues_match_the_null_density_of_r(spec):
    tails = {}  # by n and r: the alternatives share the integral
    for x, y, *rest in _correlation_points(spec):
        alt = rest[0] if rest else 0.0
        with mpmath.workdps(35):
            out = spec.mpmath_fn(mp(*x), mp(*y), *mp(*rest))
            p = out[1] if rest else out
            if spec is functions.SPEARMANR:
                x, y = functions._mwu_twice_ranks(x), functions._mwu_twice_ranks(y)
            sxx, syy, sxy = functions._corr_sums(x, y)
            e = functions._mp_fraction(1 - Fraction(sxy * sxy) / (sxx * syy))
            if (len(x), e) not in tails:
                tails[len(x), e] = _null_tail(len(x), mpmath.sqrt(1 - e), e)
            tail = tails[len(x), e]
            if alt == 0:
                expected = 2 * tail
            else:
                expected = tail if alt * sxy >= 0 else 1 - tail
            assert close(p, expected, digits=25)


def test_pearsonr_rounding_bounds_match_the_tolerance_reasons():
    with mpmath.workdps(30):
        bounds = [
            (functions.pearsonr_rounding_bounds(*p), p)
            for p in _correlation_points(functions.PEARSONR)
        ]
        near = [
            functions.pearsonr_rounding_bounds(x, y, 0.0)[1]
            for x, y in functions.PEARSONR_NEAR.grid()
        ]
    worst, point = max(((b[1], p) for b, p in bounds), key=lambda v: v[0])
    assert 6.9e-13 < worst <= functions.PEARSONR.tolerance
    assert len(point[0]) == 30 and point[0][0] == 9.5
    assert 9.2e-14 < max(b[0] for b, _ in bounds) < 9.3e-14
    assert 4.8e-7 < max(near) <= functions.PEARSONR_NEAR.tolerance
    with mpmath.workdps(30):
        # In the deviations, which the distance from 0 does not change.
        far = [functions.linregress_rounding_bounds(*p) for p in functions.PEARSONR_OFFSET.grid()]
    assert 4.0e-15 < max(b[2] for b in far) < 4.1e-15
    assert 1.0e-13 < max(b[3] for b in far) < 1.1e-13 < functions.PEARSONR_OFFSET.tolerance


def _careful_pearsonr(x, y, alternative):
    """Pearson's test in plain doubles, 1 - r^2 from the residuals of the regression
    line: the samples scaled by powers of two, deviations with a second pass for the
    rounded mean, correctly rounded sums, and SciPy's incomplete beta function."""
    import scipy.special as sc

    def deviations(v):
        k = math.frexp(max(abs(a) for a in v))[1]
        v = [math.ldexp(a, -k) for a in v]
        mean = math.fsum(v) / len(v)
        d = [a - mean for a in v]
        rest = math.fsum(d) / len(d)
        return [a - rest for a in d]

    dx, dy = deviations(x), deviations(y)
    sxx, syy = math.fsum(a * a for a in dx), math.fsum(b * b for b in dy)
    sxy = math.fsum(a * b for a, b in zip(dx, dy, strict=True))
    slope = sxy / sxx
    residual = math.fsum((b - slope * a) ** 2 for a, b in zip(dx, dy, strict=True))
    both = float(sc.betainc((len(x) - 2) / 2, 0.5, residual / syy))
    p = both if alternative == 0 else both / 2 if alternative * sxy >= 0 else 1 - both / 2
    return sxy / math.sqrt(sxx * syy), p


def _relative_error(value, true):
    return 0.0 if value == true else abs(value - true) / max(abs(true), 2.2250738585072014e-308)


def test_a_careful_double_evaluation_meets_the_pearsonr_tolerances():
    # The tolerances are attainable without extra precision, near |r| = 1 too, and
    # the exact cases (r = 0 and +-1) come out exactly.
    with mpmath.workdps(50):
        for x, y, alt in _correlation_points(functions.PEARSONR):
            exact = functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(alt))
            got = _careful_pearsonr(x, y, alt)
            errors = [_relative_error(v, to_f64(t)) for v, t in zip(got, exact, strict=True)]
            assert max(errors) < 0.1 * functions.PEARSONR.tolerance
            if functions.pearsonr_rounding_bounds(x, y, alt) == (0.0, 0.0):
                assert errors == [0.0, 0.0]
        for x, y in functions.PEARSONR_NEAR.grid():
            _, exact = functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(0))
            error = _relative_error(_careful_pearsonr(x, y, 0.0)[1], to_f64(exact))
            assert error < 0.2 * functions.PEARSONR_NEAR.tolerance
        for x, y in functions.PEARSONR_OFFSET.grid():
            exact = functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(0))
            got = _careful_pearsonr(x, y, 0.0)
            errors = [_relative_error(v, to_f64(t)) for v, t in zip(got, exact, strict=True)]
            assert max(errors) < 0.1 * functions.PEARSONR_OFFSET.tolerance
        for x, y, alt in _correlation_points(functions.POINTBISERIALR):
            exact = functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(alt))
            got = _careful_pearsonr(x, y, alt)
            errors = [_relative_error(v, to_f64(t)) for v, t in zip(got, exact, strict=True)]
            assert max(errors) < 0.1 * functions.POINTBISERIALR.tolerance


def test_pearsonr_ci_inverts_to_the_transformed_coefficient_and_is_attainable():
    spec = functions.PEARSONR_CI
    points = spec.grid()
    assert len(points) == 67 and all(functions._corr_tags(*p) == [] for p in points)
    with mpmath.workdps(30):
        bounds = [functions.pearsonr_ci_rounding_bound(*p) for p in points]
    assert 2.4e-13 < max(bounds) < 2.5e-13 < spec.tolerance
    exact_points = [p for p, b in zip(points, bounds, strict=True) if b == 0]
    assert [spec.mpmath_fn(*p) for p in exact_points] == [(1, 1), (-1, -1), (-1, 1)]
    for (x, y, level), bound in zip(points, bounds, strict=True):
        if bound == 0:
            continue
        n = len(x)
        with mpmath.workdps(80):
            low, high = spec.mpmath_fn(x, y, mpmath.mpf(level))
            # Fisher's artanh of the limits lies q / sqrt(n - 3) on each side of artanh r, and the
            # normal distribution between -q and q has the area `level`.
            z = mpmath.atanh(functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(0))[0])
            a, b = mpmath.atanh(low), mpmath.atanh(high)
            assert abs((a + b) / 2 - z) < mpmath.mpf(10) ** -30 * abs(z)
            q = (b - a) / 2 * mpmath.sqrt(n - 3)
            assert abs(mpmath.erf(q / mpmath.sqrt(2)) - mpmath.mpf(level)) < 1e-30
        # In plain doubles, from the residuals, with Python's own normal quantile.
        r, _ = _careful_pearsonr(x, y, 0.0)
        ratio = _careful_ratio(x, y)
        margin = statistics.NormalDist().inv_cdf((1 - level) / 2) / math.sqrt(n - 3)
        z = math.copysign(math.asinh(ratio), r)
        got = (math.tanh(z + margin), math.tanh(z - margin))
        errors = [_relative_error(v, to_f64(t)) for v, t in zip(got, (low, high), strict=True)]
        assert max(errors) < 0.5 * spec.tolerance


def _careful_ratio(x, y):
    """|r| / sqrt(1 - r^2) in plain doubles, for samples of ordinary size near 0."""

    def deviations(v):
        mean = math.fsum(v) / len(v)
        d = [a - mean for a in v]
        rest = math.fsum(d) / len(d)
        return [a - rest for a in d]

    dx, dy = deviations(x), deviations(y)
    sxx = math.fsum(a * a for a in dx)
    slope = math.fsum(a * b for a, b in zip(dx, dy, strict=True)) / sxx
    residual = math.fsum((b - slope * a) ** 2 for a, b in zip(dx, dy, strict=True))
    return abs(slope) * math.sqrt(sxx / residual)


def test_pointbiserialr_bounds_and_group_means():
    points = _correlation_points(functions.POINTBISERIALR)
    assert len(points) == 122 and len(functions.POINTBISERIALR.grid()) == 123
    with mpmath.workdps(50):
        bounds = [functions.pearsonr_rounding_bounds(*p) for p in points]
        assert 5.9e-15 < max(b[0] for b in bounds) < 6.0e-15
        assert 1.2e-13 < max(b[1] for b in bounds) < 1.3e-13 < functions.POINTBISERIALR.tolerance
        for x, y, alt in points:
            # (mean of the ones - mean of the zeros) / s sqrt(n1 n0 / n^2) (Tate 1954).
            ones = mp(*(b for a, b in zip(x, y, strict=True) if a == 1))
            zeros = mp(*(b for a, b in zip(x, y, strict=True) if a == 0))
            n, mean = len(y), mpmath.fsum(mp(*y)) / len(y)
            sd = mpmath.sqrt(mpmath.fsum((b - mean) ** 2 for b in mp(*y)) / n)
            gap = mpmath.fsum(ones) / len(ones) - mpmath.fsum(zeros) / len(zeros)
            r = gap / sd * mpmath.sqrt(mpmath.mpf(len(ones) * len(zeros)) / n**2)
            assert close(functions._mp_pearsonr(mp(*x), mp(*y), mpmath.mpf(alt))[0], r, digits=30)


def _careful_partial_corr(x, y, z, alternative):
    """The partial correlation test in plain doubles: x and y less their projections on
    the centred control, taken twice, then as _careful_pearsonr."""

    def unit(v):
        k = math.frexp(max(abs(a) for a in v))[1]
        v = [math.ldexp(a, -k) for a in v]
        for _ in range(2):
            mean = math.fsum(v) / len(v)
            v = [a - mean for a in v]
        size = math.sqrt(math.fsum(a * a for a in v))
        return [a / size for a in v]

    def rest(v):
        v = unit(v)
        for _ in range(2):
            projection = math.fsum(a * b for a, b in zip(v, q, strict=True))
            v = [a - projection * b for a, b in zip(v, q, strict=True)]
        return v

    import scipy.special as sc

    q = unit(z)
    dx, dy = rest(x), rest(y)
    sxx, syy = math.fsum(a * a for a in dx), math.fsum(b * b for b in dy)
    sxy = math.fsum(a * b for a, b in zip(dx, dy, strict=True))
    residual = math.fsum((b - sxy / sxx * a) ** 2 for a, b in zip(dx, dy, strict=True))
    both = float(sc.betainc((len(x) - 3) / 2, 0.5, residual / syy))
    p = both if alternative == 0 else both / 2 if alternative * sxy >= 0 else 1 - both / 2
    return sxy / math.sqrt(sxx * syy), p


def test_partial_corr_matches_the_recursion_and_is_attainable():
    spec = functions.PARTIAL_CORR
    points = spec.grid()
    assert len(points) == 150
    with mpmath.workdps(60):
        bounds = [functions.partial_corr_rounding_bounds(*p) for p in points]
        assert 6.7e-14 < max(b[0] for b in bounds) < 6.8e-14
        assert 1.9e-12 < max(b[1] for b in bounds) < 1.93e-12 < spec.tolerance
        for x, y, z, alt in points:
            args = mp(*x), mp(*y), mp(*z)
            r, p = functions._mp_partial_corr(*args, mpmath.mpf(alt))
            # (r_xy - r_xz r_yz) / sqrt((1 - r_xz^2) (1 - r_yz^2)) (Yule 1907).
            xy, xz, yz = (
                functions._mp_pearsonr(a, b, mpmath.mpf(0))[0]
                for a, b in ((args[0], args[1]), (args[0], args[2]), (args[1], args[2]))
            )
            assert close(r, (xy - xz * yz) / mpmath.sqrt((1 - xz**2) * (1 - yz**2)), digits=40)
            # Student's t with n - 3 degrees of freedom, by the null density of r.
            tail = _null_tail(len(x) - 1, abs(r), 1 - r * r)
            expected = 2 * tail if alt == 0 else tail if alt * r > 0 else 1 - tail
            assert close(p, expected, digits=25)
            got = _careful_partial_corr(x, y, z, alt)
            errors = [_relative_error(v, to_f64(t)) for v, t in zip(got, (r, p), strict=True)]
            assert max(errors) < 0.1 * spec.tolerance


def test_spearmanr_statistic_matches_the_difference_formula_and_counted_ranks():
    for x, y, alt in _correlation_points(functions.SPEARMANR):
        n = len(x)

        def ranks(v):
            return [Fraction(2 * sum(b < a for b in v) + sum(b == a for b in v) + 1, 2) for a in v]

        rx, ry = ranks(x), ranks(y)
        with mpmath.workdps(50):
            rho, _ = functions._mp_spearmanr(mp(*x), mp(*y), mpmath.mpf(alt))
            d2 = sum((a - b) ** 2 for a, b in zip(rx, ry, strict=True))
            if len(set(x)) == len(set(y)) == n:
                # No ties: 1 - 6 sum d^2 / (n (n^2 - 1)) (Spearman 1904).
                expected = functions._mp_fraction(1 - 6 * d2 / (n * (n * n - 1)))
            else:
                # Ties: (A + B - sum d^2) / (2 sqrt(A B)), A and B the sums of
                # squared rank deviations (Kendall 1970, eq. 3.7).
                mean = Fraction(n + 1, 2)
                a = sum((r - mean) ** 2 for r in rx)
                b = sum((r - mean) ** 2 for r in ry)
                expected = functions._mp_fraction((a + b - d2) / 2)
                expected /= mpmath.sqrt(functions._mp_fraction(a * b))
            assert abs(rho - expected) < mpmath.mpf(10) ** -45


def test_spearmanr_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max(
            (functions.spearmanr_rounding_bound(*p), p)
            for p in _correlation_points(functions.SPEARMANR)
        )
    assert 1.08e-12 < worst <= functions.SPEARMANR.tolerance
    assert len(point[0]) == 100 and point[0][:2] == (0.0, 1.0)


def test_a_careful_double_evaluation_meets_the_spearmanr_tolerance():
    # 1 - rho^2 from the doubled ranks' whole-number sums, all below 2^53.
    import scipy.special as sc

    with mpmath.workdps(50):
        for x, y, alt in _correlation_points(functions.SPEARMANR):
            n = len(x)
            sums = functions._corr_sums(
                functions._mwu_twice_ranks(x), functions._mwu_twice_ranks(y)
            )
            # n Sxx of doubled ranks is a multiple of 4 n; undo it to stay small.
            sxx, syy, sxy = (float(v / (4 * n)) for v in sums)
            assert all(float(v) == v / 1 for v in (sxx * syy * n * n, sxy * sxy * n * n))
            e = (sxx * syy - sxy * sxy) / (sxx * syy)
            both = float(sc.betainc((n - 2) / 2, 0.5, e))
            p = both if alt == 0 else both / 2 if alt * sxy >= 0 else 1 - both / 2
            exact = functions._mp_spearmanr(mp(*x), mp(*y), mpmath.mpf(alt))
            got = (sxy / math.sqrt(sxx * syy), p)
            errors = [_relative_error(v, to_f64(t)) for v, t in zip(got, exact, strict=True)]
            assert max(errors) < 0.1 * functions.SPEARMANR.tolerance


@pytest.mark.parametrize(
    "x, y",
    [
        ((1, 2, 3, 4, 5), (3, 1, 4, 5, 2)),
        ((1, 1, 2, 3, 3), (1, 2, 2, 2, 4)),
        ((0, 0, 0, 1, 2, 2), (5, 5, 6, 6, 6, 7)),
        ((1, 2, 2), (3, 3, 4)),
    ],
)
def test_kendall_variance_matches_enumeration(x, y):
    # The null variance of S, over every ordering of y against x, ties included.
    values = [functions._kendall_s(x, p) for p in itertools.permutations(y)]
    assert sum(values) == 0
    var = Fraction(sum(v * v for v in values), len(values))
    assert functions._kendall_var_s(x, y) == var


def test_kendalltau_statistic_matches_other_definitions():
    for x, y, variant, alt in _correlation_points(functions.KENDALLTAU):
        n = len(x)
        with mpmath.workdps(50):
            tau, _ = functions._mp_kendalltau(x, y, mpmath.mpf(variant), mpmath.mpf(alt))
            # tau-b is the correlation of the two sign matrices (Daniels 1944).
            sx = [(a > b) - (a < b) for a in x for b in x]
            sy = [(a > b) - (a < b) for a in y for b in y]
            sxy = sum(a * b for a, b in zip(sx, sy, strict=True))
            if variant == 0:
                expected = (
                    sxy / mpmath.sqrt(sum(a * a for a in sx)) / mpmath.sqrt(sum(b * b for b in sy))
                )
            else:
                # sxy = 2 S; the largest S of an m x m table with equal cells on the
                # diagonal is n^2 (m - 1) / (2 m) (Stuart 1953).
                m = min(len(set(x)), len(set(y)))
                expected = functions._mp_fraction(
                    Fraction(sxy, 2) / (Fraction(n * n, 2) * (1 - Fraction(1, m)))
                )
            assert abs(tau - expected) < mpmath.mpf(10) ** -45


def test_kendalltau_matches_the_scipy_documentation_and_the_normal_cdf():
    # The example of SciPy's documentation: tau-b = -sqrt(2) / 3, p 0.2827454599327748.
    x, y = (12.0, 2.0, 1.0, 12.0, 2.0), (1.0, 4.0, 7.0, 1.0, 0.0)
    with mpmath.workdps(50):
        tau, p = functions._mp_kendalltau(x, y, mpmath.mpf(0), mpmath.mpf(0))
        assert close(tau, -mpmath.sqrt(2) / 3)
        assert abs(p - mpmath.mpf("0.2827454599327748")) < 1e-15
        for x, y, variant, alt in _correlation_points(functions.KENDALLTAU):
            _, p = functions._mp_kendalltau(x, y, mpmath.mpf(variant), mpmath.mpf(alt))
            z = functions._mp_kendall_z(x, y)
            expected = 2 * mpmath.ncdf(-abs(z)) if alt == 0 else mpmath.ncdf(-alt * z)
            assert close(p, expected, digits=35)


def test_kendalltau_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max(
            (functions.kendalltau_rounding_bound(*p), p)
            for p in _correlation_points(functions.KENDALLTAU)
        )
        assert 7.7 < abs(functions._mp_kendall_z(point[0], point[1])) < 7.8
    assert 2.0e-13 < worst <= functions.KENDALLTAU.tolerance
    assert len(point[0]) == 30 and point[0][:2] == (0.0, 1.0)


def test_kendalltau_long_matches_the_repeated_sample():
    # The counts of the short sample, scaled, against every pair of the long one: with the
    # exact routes of kendalltau up to 400 values, with NumPy's signs above.
    for x, y, repeats in functions._kendalltau_long_grid():
        r = int(repeats)
        s, t, u, n = functions._kendall_long(x, y, repeats)
        long_x, long_y = x * r, y * r
        assert n == len(long_x)
        assert sorted(t) == sorted(functions._kendall_ties(long_x))
        assert sorted(u) == sorted(functions._kendall_ties(long_y))
        a, b = np.array(long_x), np.array(long_y)
        pairs = (np.sign(a[i] - a[:i]) * np.sign(b[i] - b[:i]) for i in range(1, n))
        assert s == sum(int(v.sum()) for v in pairs)
        if n <= 400:
            with mpmath.workdps(50):
                args = [mp(*v) for v in (x, y)]
                got = functions._mp_kendalltau_long(*args, mpmath.mpf(repeats))
                want = functions._mp_kendalltau(long_x, long_y, mpmath.mpf(0), mpmath.mpf(0))
                assert close(got[0], want[0]) and close(got[1], want[1])


def test_kendalltau_long_bound_and_a_plain_evaluation_are_within_the_tolerance():
    worst = 0.0
    for x, y, repeats in functions._kendalltau_long_grid():
        with mpmath.workdps(50):
            worst = max(worst, functions.kendalltau_long_rounding_bound(x, y, repeats))
            tau, p = _doubles(functions._mp_kendalltau_long(x, y, repeats))
        s, t, u, n = functions._kendall_long(x, y, repeats)
        n = float(n)
        two, three, five = (
            [math.fsum(f(float(k)) for k in v) for v in (t, u)]
            for f in (
                lambda k: k * (k - 1),
                lambda k: k * (k - 1) * (k - 2),
                lambda k: k * (k - 1) * (2 * k + 5),
            )
        )
        m = n * (n - 1)
        var = (m * (2 * n + 5) - five[0] - five[1]) / 18
        var += two[0] * two[1] / (2 * m) + three[0] * three[1] / (9 * m * (n - 2))
        assert abs(2 * s / math.sqrt((m - two[0]) * (m - two[1])) / tau - 1) < 1e-15
        plain = math.erfc(abs(s) / math.sqrt(var) / math.sqrt(2))
        assert abs(plain / p - 1) < functions.KENDALLTAU_LONG.tolerance / 4
    assert 1.4e-13 < worst < functions.KENDALLTAU_LONG.tolerance


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6, 7])
def test_kendall_null_counts_match_enumeration(n):
    counts = [0] * (n * (n - 1) // 2 + 1)
    for p in itertools.permutations(range(n)):
        counts[functions._kendall_discordant(list(range(n)), list(p))] += 1
    assert functions._kendall_null_counts(n) == counts


def test_kendall_null_counts_have_the_known_sum_mean_and_variance():
    # n! orderings, symmetric, with mean n (n - 1) / 4 and the variance of S over 4.
    for n in functions._KENDALL_EXACT_N + (100,):
        c = functions._kendall_null_counts(n)
        total = math.factorial(n)
        assert len(c) == n * (n - 1) // 2 + 1 and sum(c) == total and c == c[::-1]
        mean = Fraction(sum(d * k for d, k in enumerate(c)), total)
        assert mean == Fraction(n * (n - 1), 4)
        var = Fraction(sum(d * d * k for d, k in enumerate(c)), total) - mean**2
        assert 4 * var == functions._kendall_var([1] * n, [1] * n, n)


def test_kendalltau_exact_p_values_match_enumeration_and_a_double_evaluation():
    for x, y, alt in functions._kendalltau_exact_grid():
        n = len(x)
        p = functions._kendall_exact_p(x, y, alt)
        d = functions._kendall_discordant(x, y)
        if n <= 5:
            all_d = [functions._kendall_discordant(x, q) for q in itertools.permutations(y)]
            low, high = sum(v <= d for v in all_d), sum(v >= d for v in all_d)
            count = {1.0: low, -1.0: high, 0.0: min(2 * min(low, high), len(all_d))}[alt]
            assert p == Fraction(count, len(all_d))
        # The recurrence in double arithmetic, the shorter tail summed.
        probability = [1.0]
        for i in range(2, n + 1):
            wide = np.zeros(len(probability) + i - 1)
            for shift in range(i):
                wide[shift : shift + len(probability)] += np.array(probability) / i
            probability = wide
        low, high = math.fsum(probability[: d + 1]), math.fsum(probability[d:])
        got = {1.0: low, -1.0: high, 0.0: min(2 * min(low, high), 1.0)}[alt]
        assert abs(got / float(p) - 1) < 200 * 2**-53, (n, alt)
    assert 200 * 2**-53 < functions.KENDALLTAU_EXACT.tolerance / 4
    with pytest.raises(ValueError, match="without ties"):
        functions._kendall_discordant([1.0, 1.0], [1.0, 2.0])


# --- simple linear regression, sample skewness, geometric mean -------------------


def _untagged(spec):
    return [p for p in spec.grid() if not spec.input_tags(*p)]


def test_undefined_regression_skewness_and_gmean_points_are_tagged():
    tagged = [p for p in functions.LINREGRESS.grid() if functions.LINREGRESS.input_tags(*p)]
    assert tagged == list(functions._LINREGRESS_CONSTANT)
    assert all(math.isnan(v) for p in tagged for v in functions._sc_linregress(*map(list, p)))
    tagged = [p[0] for p in functions.SKEW.grid() if functions.SKEW.input_tags(*p)]
    assert tagged == list(functions._SKEW_G1_CONSTANT)
    assert all(functions._skew_tags(*p) == [] for p in functions.SKEW_OFFSET.grid())
    tagged = [p[0] for p in functions.GMEAN.grid() if functions.GMEAN.input_tags(*p)]
    assert tagged == list(functions._GMEAN_NEGATIVE)
    assert all(functions._gmean_tags(*p) == [] for p in functions.GMEAN_WIDE.grid())


def test_linregress_matches_the_normal_equations():
    # (X'X)^-1 X'y with X = [1, x] in mpmath, uncentred, and the residuals of
    # that line one by one, against the exact centred sums.
    for x, y in _untagged(functions.LINREGRESS):
        with mpmath.workdps(120):
            xs, ys, n = mp(*x), mp(*y), len(x)
            got = functions._mp_linregress(xs, ys)
            s1, s2 = mpmath.fsum(xs), mpmath.fdot(xs, xs)
            det = n * s2 - s1 * s1
            t0, t1 = mpmath.fsum(ys), mpmath.fdot(xs, ys)
            a, b = (s2 * t0 - s1 * t1) / det, (n * t1 - s1 * t0) / det
            rss = mpmath.fsum((q - a - b * p) ** 2 for p, q in zip(xs, ys, strict=True))
            var = rss / (n - 2)
            total = mpmath.fsum((q - t0 / n) ** 2 for q in ys)
            size = max(abs(v) for v in ys)
            for v, expected in (
                (got[0], b),
                (got[4], mpmath.sqrt(var * n / det)),
                (got[1], a),
                (got[5], mpmath.sqrt(var * s2 / det)),
            ):
                # Absolute where the true value is 0 (the exact lines).
                assert abs(v - expected) <= mpmath.mpf(10) ** -50 * (abs(expected) or size)
            assert close(got[2] ** 2, 1 - rss / total)
            assert got[2] * got[0] > 0


def test_linregress_pvalue_matches_the_null_density_of_r():
    # Without Student's t, and t = slope / stderr against the t density.
    for x, y in _untagged(functions.LINREGRESS):
        n = len(x)
        with mpmath.workdps(35):
            slope, _, r, p, stderr, _ = functions._mp_linregress(mp(*x), mp(*y))
            if stderr == 0:
                assert p == 0 and abs(r) == 1
                continue
            sxx, syy, sxy = functions._corr_sums(x, y)
            e = functions._mp_fraction(1 - Fraction(sxy * sxy) / (sxx * syy))
            assert close(p, 2 * _null_tail(n, abs(r), e), digits=25)
            t = abs(slope / stderr)
            assert close(p, 2 * functions._mp_t_sf(mpmath.mpf(n - 2), t), digits=30)


def test_linregress_rounding_bounds_match_the_tolerance_reason():
    with mpmath.workdps(30):
        bounds = [
            (functions.linregress_rounding_bounds(*p), p) for p in _untagged(functions.LINREGRESS)
        ]
    worst = [max(b[k] for b, _ in bounds) for k in range(6)]
    quoted = (1.2e-14, 3.3e-14, 1.2e-14, 5.8e-13, 4.3e-14, 4.3e-14)
    for value, limit in zip(worst, quoted, strict=True):
        assert 0.9 * limit < value < limit < functions.LINREGRESS.tolerance
    x, y = max(bounds, key=lambda v: v[0][3])[1]
    assert (x, y) == functions._linregress_sample(30, 0.0, 1.0, 0.01)


def _scaled_deviations(v):
    """(deviations, mean, k) of v times 2^-k, a power of two near its largest value; the
    deviations from the rounded mean are corrected by their own mean."""
    k = math.frexp(max(abs(a) for a in v))[1]
    v = [math.ldexp(a, -k) for a in v]
    mean = math.fsum(v) / len(v)
    d = [a - mean for a in v]
    rest = math.fsum(d) / len(d)
    return [a - rest for a in d], mean, k


def _careful_linregress(x, y):
    """The regression in plain doubles, stderr and p-value from the residuals."""
    import scipy.special as sc

    n = len(x)
    (dx, mx, kx), (dy, my, ky) = _scaled_deviations(x), _scaled_deviations(y)
    sxx, syy = math.fsum(a * a for a in dx), math.fsum(b * b for b in dy)
    sxy = math.fsum(a * b for a, b in zip(dx, dy, strict=True))
    b = sxy / sxx
    rss = math.fsum((q - b * p) ** 2 for p, q in zip(dx, dy, strict=True))
    se = math.sqrt(rss / (n - 2) / sxx)
    se0 = se * math.sqrt(mx * mx + sxx / n)
    return (
        math.ldexp(b, ky - kx),
        math.ldexp(my - b * mx, ky),
        sxy / math.sqrt(sxx * syy),
        float(sc.betainc((n - 2) / 2, 0.5, rss / syy)),
        math.ldexp(se, ky - kx),
        math.ldexp(se0, ky),
    )


def test_a_careful_double_evaluation_meets_the_linregress_tolerance():
    # At every scale and distance from 0, and exactly on the exact lines.
    for x, y in _untagged(functions.LINREGRESS):
        with mpmath.workdps(50):
            exact = [to_f64(v) for v in functions._mp_linregress(mp(*x), mp(*y))]
        got = _careful_linregress(x, y)
        errors = [_relative_error(v, t) for v, t in zip(got, exact, strict=True)]
        assert max(errors) < 0.2 * functions.LINREGRESS.tolerance
        if (x, y) in functions._LINREGRESS_LINES:
            assert max(errors) == 0 and exact[3:] == [0.0, 0.0, 0.0]


def _skew_points():
    return [x for s in (functions.SKEW, functions.SKEW_OFFSET) for (x,) in _untagged(s)]


def test_skew_matches_raw_moments_and_does_not_depend_on_scale():
    for x in _skew_points():
        with mpmath.workdps(150):
            g1 = functions._mp_skew(mp(*x))
            # From the power sums, without the mean's deviations.
            n = len(x)
            s1, s2, s3 = (mpmath.fsum(v**k for v in mp(*x)) / n for k in (1, 2, 3))
            m2, m3 = s2 - s1**2, s3 - 3 * s1 * s2 + 2 * s1**3
            assert abs(g1 - m3 / (m2 * mpmath.sqrt(m2))) <= mpmath.mpf(10) ** -60
        with mpmath.workdps(50):
            assert functions._mp_skew(mp(*(-v for v in x))) == -functions._mp_skew(mp(*x))
    with mpmath.workdps(50):
        x = functions._skew_sample(10, 0.0, 0.3)
        assert functions._mp_skew([math.ldexp(v, -500) for v in x]) == functions._mp_skew(x)
        # n = 3, values 0, 1, 10: mean 11/3, m2 = 182/9, m3 = 1672/27 (by hand).
        expected = mpmath.mpf(1672) / 27 / (mpmath.mpf(182) / 9) ** 1.5
        assert close(functions._mp_skew(functions._SKEW_G1_BASE), expected)


def test_skew_rounding_bound_matches_the_tolerance_reasons():
    for spec, loc in ((functions.SKEW, 0.0), (functions.SKEW_OFFSET, 10.0)):
        worst, point = max((functions.skew_rounding_bound(x), x) for (x,) in _untagged(spec))
        assert 1.2e-14 < worst < 1.3e-14 < spec.tolerance
        assert point == functions._skew_sample(100, loc, 0.3)


def test_a_careful_double_evaluation_meets_the_skew_tolerance():
    # Scaled deviations with a second pass: at every scale, and at every distance
    # from 0. Without the second pass the samples at 1e8 lose up to half their digits.
    plain = []
    for x in _skew_points():
        d, mean, k = _scaled_deviations(x)
        m2, m3 = (math.fsum(v**j for v in d) / len(d) for j in (2, 3))
        with mpmath.workdps(50):
            exact = to_f64(functions._mp_skew(mp(*x)))
        assert _relative_error(m3 / (m2 * math.sqrt(m2)), exact) < 0.1 * functions.SKEW.tolerance
        once = [math.ldexp(v, -k) - mean for v in x]
        m2, m3 = (math.fsum(v**j for v in once) / len(d) for j in (2, 3))
        plain.append((_relative_error(m3 / (m2 * math.sqrt(m2)), exact), x))
    worst, x = max(plain)
    assert 1e-8 < worst < 1e-5 and x[0] > 9e7


def _kurtosis_points():
    return [x for s in (functions.KURTOSIS, functions.KURTOSIS_OFFSET) for (x,) in _untagged(s)]


def test_kurtosis_matches_raw_moments_and_does_not_depend_on_scale():
    for x in _kurtosis_points():
        with mpmath.workdps(180):
            b2 = functions._mp_kurtosis(mp(*x))
            # From the power sums, without the mean's deviations.
            n = len(x)
            s1, s2, s3, s4 = (mpmath.fsum(v**k for v in mp(*x)) / n for k in (1, 2, 3, 4))
            m4 = s4 - 4 * s1 * s3 + 6 * s1**2 * s2 - 3 * s1**4
            assert close(b2, m4 / (s2 - s1**2) ** 2, digits=60)
            assert b2 >= 1
    with mpmath.workdps(50):
        x = functions._skew_sample(10, 0.0, 0.3)
        assert functions._mp_kurtosis([math.ldexp(v, -500) for v in x]) == functions._mp_kurtosis(x)
        # Values -2 to 2: m2 = 2, m4 = 34/5. Values 0, 1, 2, 10: mean 13/4, deviations
        # (-13, -9, -5, 27) / 4, so b2 = 4 (13^4 + 9^4 + 5^4 + 27^4) / (13^2 + 9^2 + 5^2 + 27^2)^2.
        assert close(functions._mp_kurtosis([-2, -1, 0, 1, 2]), mpmath.mpf(17) / 10)
        assert close(functions._mp_kurtosis([0, 1, 2, 10]), mpmath.mpf(4 * 567188) / 1004**2)


def test_kurtosis_rounding_bound_matches_the_tolerance_reasons_and_the_tags():
    for spec, loc in ((functions.KURTOSIS, 0.0), (functions.KURTOSIS_OFFSET, 1e8)):
        worst, x = max((functions.kurtosis_rounding_bound(x), x) for (x,) in _untagged(spec))
        assert 1.1e-14 < worst < 1.2e-14 < spec.tolerance
        assert x == functions._skew_sample(100, loc, 3.0)
        tagged = [x for (x,) in spec.grid() if spec.input_tags(x)]
        assert tagged == ([] if loc else list(functions._KURTOSIS_CONSTANT))


def test_a_careful_double_evaluation_meets_the_kurtosis_tolerance():
    # As for skew: scaled deviations with a second pass, at every scale and offset.
    plain = []
    for x in _kurtosis_points():
        d, mean, k = _scaled_deviations(x)
        m2, m4 = (math.fsum(v**j for v in d) / len(d) for j in (2, 4))
        with mpmath.workdps(50):
            exact = to_f64(functions._mp_kurtosis(mp(*x)))
        assert _relative_error(m4 / m2**2, exact) < 0.1 * functions.KURTOSIS.tolerance
        once = [math.ldexp(v, -k) - mean for v in x]
        m2, m4 = (math.fsum(v**j for v in once) / len(d) for j in (2, 4))
        plain.append((_relative_error(m4 / m2**2, exact), x))
    worst, x = max(plain)
    assert 1e-9 < worst < 1e-5 and x[0] > 9e7


def _gmean_points():
    return [p for s in (functions.GMEAN, functions.GMEAN_WIDE) for p in _untagged(s)]


def test_gmean_matches_the_root_of_the_exact_product():
    for x, repeats in _gmean_points():
        assert repeats == int(repeats) and 1 <= repeats <= 1e6
        with mpmath.workdps(60):
            got = functions._mp_gmean(mp(*x), mpmath.mpf(repeats))
            product = math.prod((Fraction(v) for v in x), start=Fraction(1))
            assert close(got, mpmath.root(functions._mp_fraction(product), len(x)))
            if repeats == 100:
                # Repeating the sample changes nothing.
                assert close(functions._mp_gmean(mp(*x) * 100, mpmath.mpf(1)), got)


def test_gmean_rounding_bound_matches_the_tolerance_reasons():
    for spec, low, high in (
        (functions.GMEAN, 7.5e-14, 7.6e-14),
        (functions.GMEAN_WIDE, 3.2e-13, 3.3e-13),
    ):
        with mpmath.workdps(30):
            worst = max(functions.gmean_rounding_bound(*p) for p in _untagged(spec))
        assert low < worst < high < spec.tolerance
        assert functions.gmean_rounding_bound((0.0, 1.0), 1.0) == 0


def test_a_careful_double_evaluation_meets_the_gmean_tolerances():
    # The compensated sum of the repeated logarithms, exp of the mean; long
    # samples cost no more than short ones.
    for spec in (functions.GMEAN, functions.GMEAN_WIDE):
        for x, repeats in _untagged(spec):
            with mpmath.workdps(50):
                exact = to_f64(functions._mp_gmean(mp(*x), mpmath.mpf(1)))
            if min(x) == 0:
                assert exact == 0
                continue
            logs = [math.log(v) for v in x] * int(min(repeats, 1e4))
            got = math.exp(math.fsum(logs) / len(logs))
            assert _relative_error(got, exact) < 0.5 * spec.tolerance


# --- hypothesis tests: contingency tables, two samples, signed ranks --------------


def test_undefined_contingency_ttest_and_wilcoxon_points_are_tagged():
    import numpy as np
    import scipy.stats as st

    def tagged(spec):
        return [p for p in spec.grid() if spec.input_tags(*p)]

    tables = tagged(functions.CHI2_CONTINGENCY)
    assert len(tables) == 5
    for table, columns, _ in tables:
        rows, cols = functions._contingency_margins(table, columns)
        assert min(rows + cols) == 0
        if sum(table) == 0:
            continue  # SciPy divides 0 by 0 and returns NaN
        with pytest.raises(ValueError, match="zero element"):
            st.chi2_contingency(np.array(table).reshape(-1, int(columns)))
    samples = tagged(functions.TTEST_IND_CONSTANT)
    assert [p[:2] for p in samples[::2]] == list(functions._TTEST_IND_CONSTANT)
    assert [p[3] for p in samples] == [1.0, 0.0] * 3
    for spec in (functions.TTEST_IND, functions.TTEST_IND_OFFSET, functions.TTEST_IND_CI):
        assert all(functions._ttest_ind_tags(*p) == [] for p in spec.grid())
    assert tagged(functions.WILCOXON) == [((0.0,) * 3, 0.0, m, 0.0) for m in (2.0, 3.0)]
    # With the exact distribution of no ranks at all, W+ = 0 has probability 1.
    assert functions._mp_wilcoxon((0.0,) * 3, 0.0, 1.0, 0.0) == (0, 0, 1)
    assert functions._wilcoxon_tags((0.0,) * 3, 0.0, 1.0, 0.0) == []


def test_mann_whitney_points_with_every_value_tied():
    spec = functions.MANNWHITNEYU_TIED
    points = spec.grid()
    tagged = [p for p in points if spec.input_tags(*p)]
    assert (len(points), len(tagged)) == (18, 12)
    assert all(method == 3 or alt == 0 for _, _, method, alt in tagged)
    for x, y, method, alt in points:
        # U is its mean, and the variance of the formula with ties is 0.
        n = len(x) + len(y)
        assert functions._mwu_twice_u1(x, y) == len(x) * len(y)
        assert (n + 1) * n * (n - 1) == functions._mwu_tie_term(x, y)
        if (x, y, method, alt) not in tagged:
            assert spec.mpmath_fn(x, y, method, alt) == 1
    # A tagged point or values that differ have no place there.
    for bad in (tagged[0], ((1.0,), (2.0,), 2.0, 1.0)):
        with pytest.raises(ValueError, match="one-sided"):
            spec.mpmath_fn(*bad)


def _contingency_points():
    specs = (
        functions.CHI2_CONTINGENCY,
        functions.CHI2_CONTINGENCY_NEAR,
        functions.CHI2_CONTINGENCY_TINY,
    )
    return [p for s in specs for p in _untagged(s)]


def test_contingency_statistic_matches_other_formulas():
    # Without the correction: N (sum O^2 / (R C) - 1). For 2 x 2 tables, by the determinant:
    # N max(|ad - bc| - Y, 0)^2 / (R1 R2 C1 C2) with Y = N / 2 for Yates' correction.
    for table, columns, correction in _contingency_points():
        stat, dof = functions._contingency_statistic(table, columns, correction)
        rows, cols = functions._contingency_margins(table, columns)
        n = sum(rows)
        assert n == sum(cols) == sum(table) and dof == (len(rows) - 1) * (len(cols) - 1)
        if dof == 1:
            a, b, c, d = map(int, table)
            y = Fraction(n, 2) if correction else 0
            cross = max(abs(a * d - b * c) - y, 0)
            assert stat == Fraction(n * cross**2) / (rows[0] * rows[1] * cols[0] * cols[1])
        else:
            cells = [Fraction(int(o) ** 2) for o in table]
            size = [r * c for r in rows for c in cols]
            assert stat == n * (sum(o / s for o, s in zip(cells, size, strict=True)) - 1)


def test_contingency_pvalue_matches_closed_forms():
    # erfc(sqrt(x / 2)) for 1 degree of freedom, exp(-x / 2) sum (x / 2)^k / k! for even ones.
    with mpmath.workdps(50):
        for point in _contingency_points():
            x, p = functions._mp_chi2_contingency(*point)
            _, dof = functions._contingency_statistic(*point)
            if dof == 1:
                expected = mpmath.erfc(mpmath.sqrt(x / 2))
            else:
                assert dof % 2 == 0
                terms = ((x / 2) ** k / mpmath.factorial(k) for k in range(int(dof) // 2))
                expected = mpmath.exp(-x / 2) * mpmath.fsum(terms)
            assert close(p, expected, digits=35)


def test_g_statistic_matches_the_entropies_and_the_closed_forms():
    # G / 2 = sum O ln O - sum R ln R - sum C ln C + N ln N, the logarithms of the counts and
    # sums alone, on the corrected table: the correction keeps the sums.
    def entropy(values):
        logs = (functions._mp_fraction(Fraction(v)) for v in values if v != 0)
        return mpmath.fsum(v * mpmath.log(v) for v in logs)

    with mpmath.workdps(60):
        for table, columns, correction in _untagged(functions.CHI2_CONTINGENCY_G):
            g, p = functions._mp_chi2_contingency_g(table, columns, correction)
            rows, cols = functions._contingency_margins(table, columns)
            n, dof = sum(rows), (len(rows) - 1) * (len(cols) - 1)
            counts = [Fraction(int(o)) for o in table]
            if correction and dof == 1:
                moved = counts[0] - Fraction(rows[0] * cols[0], n)
                step = min(abs(moved), Fraction(1, 2)) * (1 if moved > 0 else -1)
                counts = [o - s * step for o, s in zip(counts, (1, -1, -1, 1), strict=True)]
            total = entropy(counts) - entropy(rows) - entropy(cols) + entropy([n])
            assert abs(g - 2 * total) < mpmath.mpf(10) ** -45 * n
            if dof == 1:
                assert close(p, mpmath.erfc(mpmath.sqrt(g / 2)), digits=35)
            else:
                terms = ((g / 2) ** k / mpmath.factorial(k) for k in range(dof // 2))
                assert close(p, mpmath.exp(-g / 2) * mpmath.fsum(terms), digits=35)
        # Without the correction G is close to Pearson's statistic for nearly independent tables.
        table = functions._contingency_near_grid()[4][0]
        g, _ = functions._mp_chi2_contingency_g(table, 2.0, 0.0)
        x, _ = functions._mp_chi2_contingency(table, 2.0, 0.0)
        assert 0 < abs(g / x - 1) < 1e-5


def test_yates_correction_is_limited_to_the_difference():
    # Draft finding 120's tables: |O - E| < 1/2 everywhere, so statistic 0 and p-value 1.
    for table in functions._CONTINGENCY_SMALL[:4]:
        with mpmath.workdps(50):
            assert functions._mp_chi2_contingency(mp(*table), 2.0, 1.0) == (0, 1)
    # (3, 0, 0, 3): every |O - E| = 3/2, so 4 x 1^2 / 1.5 = 8/3 with it, 6 without.
    assert functions._contingency_statistic((3, 0, 0, 3), 2, 1) == (Fraction(8, 3), 1)
    assert functions._contingency_statistic((3, 0, 0, 3), 2, 0) == (6, 1)
    # Only 1 degree of freedom is corrected.
    table = functions._contingency_grid()[12][0]
    assert len(table) == 6
    assert functions._contingency_statistic(table, 3, 1) == functions._contingency_statistic(
        table, 3, 0
    )


def _careful_contingency(table, columns, correction):
    """The statistic and p-value in doubles from the whole numbers |O N - R C|."""
    import scipy.special as sc

    rows, cols = functions._contingency_margins(table, columns)
    n, dof = sum(rows), (len(rows) - 1) * (len(cols) - 1)
    stat = 0.0
    for k, o in enumerate(table):
        rc = rows[k // len(cols)] * cols[k % len(cols)]
        d = float(abs(int(o) * n - rc))
        if correction and dof == 1:
            d = max(d - n / 2, 0.0)
        stat += d / rc * (d / n)
    return stat, float(sc.gammaincc(dof / 2, stat / 2))


def _careful_contingency_g(table, columns, correction):
    """The G-test in doubles from the whole numbers O N - R C, without negative terms."""
    import scipy.special as sc

    rows, cols = functions._contingency_margins(table, columns)
    n, dof = sum(rows), (len(rows) - 1) * (len(cols) - 1)
    total = 0.0
    for k, o in enumerate(table):
        rc = rows[k // len(cols)] * cols[k % len(cols)]
        distance = float(int(o) * n - rc)
        if correction and dof == 1:
            distance = math.copysign(max(abs(distance) - n / 2, 0.0), distance)
        d = distance / rc
        if d == -1:
            term = 1.0
        elif abs(d) > 0.2:
            term = (1 + d) * math.log1p(d) - d
        else:
            term = d * d * math.fsum((-d) ** (k - 2) / (k * (k - 1)) for k in range(2, 30))
        total += rc * term
    g = 2 * total / n
    return g, float(sc.gammaincc(dof / 2, g / 2))


def test_the_g_test_tolerance_matches_its_reason_and_is_met_by_a_careful_method():
    spec = functions.CHI2_CONTINGENCY_G
    with mpmath.workdps(30):
        worst = max(functions.contingency_g_rounding_bound(*p) for p in _untagged(spec))
    assert 2.8e-13 < worst < 2.9e-13 < spec.tolerance
    for p in _untagged(spec):
        with mpmath.workdps(50):
            exact = [to_f64(v) for v in functions._mp_chi2_contingency_g(*p)]
        errors = [
            _relative_error(v, t) for v, t in zip(_careful_contingency_g(*p), exact, strict=True)
        ]
        assert max(errors) < 0.5 * spec.tolerance
        assert exact[0] != 0 or errors == [0.0, 0.0]


def test_contingency_tolerances_match_their_reasons_and_are_met_by_a_careful_method():
    for spec, low, high in (
        (functions.CHI2_CONTINGENCY, 2.0e-13, 2.1e-13),
        (functions.CHI2_CONTINGENCY_NEAR, 8.8e-16, 8.9e-16),
        (functions.CHI2_CONTINGENCY_TINY, 8.8e-16, 8.9e-16),
    ):
        with mpmath.workdps(30):
            worst = max(functions.contingency_rounding_bound(*p) for p in _untagged(spec))
        assert low < worst < high < spec.tolerance
        for p in _untagged(spec):
            with mpmath.workdps(50):
                exact = [to_f64(v) for v in functions._mp_chi2_contingency(*p)]
            got = _careful_contingency(*p)
            errors = [_relative_error(v, t) for v, t in zip(got, exact, strict=True)]
            assert max(errors) < 0.2 * spec.tolerance
            assert exact[0] != 0 or errors == [0.0, 0.0]
    # Rounding E loses 2^-53 E, so 2 |O - E| 2^-53 in the cell's (O - E)^2 / E: well below the
    # tolerance on the main grid, far above it on the other one.
    lost = {}
    for spec in (functions.CHI2_CONTINGENCY, functions.CHI2_CONTINGENCY_NEAR):
        lost[spec.name] = 0.0
        for table, columns, correction in _untagged(spec):
            stat, _ = functions._contingency_statistic(table, columns, correction)
            if stat == 0 or correction != 0:
                continue
            rows, cols = functions._contingency_margins(table, columns)
            expected = [Fraction(r * c, sum(rows)) for r in rows for c in cols]
            size = 2 * sum(abs(Fraction(o) - e) for o, e in zip(table, expected, strict=True))
            lost[spec.name] = max(lost[spec.name], float(size / stat) * 2.0**-53)
    assert lost["chi2_contingency"] < 0.5 * functions.CHI2_CONTINGENCY.tolerance
    assert lost["chi2_contingency_near"] > 1e-9


def _ttest_ind_points():
    return [p for s in (functions.TTEST_IND, functions.TTEST_IND_OFFSET) for p in _untagged(s)]


def test_ttest_ind_statistic_matches_the_sums_of_the_long_samples():
    # t and the degrees of freedom from the raw power sums of the samples in full (repeats
    # written out), in mpmath and not centred, against the exact rational route on the patterns.
    for x, y, repeats, equal_var, _ in _ttest_ind_points():
        k = min(int(repeats), 200)
        with mpmath.workdps(120):
            t, df, _ = functions._mp_ttest_ind(x, y, k, equal_var, 0.0)
            n, mean, var = [], [], []
            for sample in (x, y):
                v = mp(*sample) * k
                s1, s2 = mpmath.fsum(v), mpmath.fdot(v, v)
                n.append(len(v))
                mean.append(s1 / len(v))
                var.append((s2 - s1 * s1 / len(v)) / (len(v) - 1))
            if equal_var:
                dof = mpmath.mpf(n[0] + n[1] - 2)
                pooled = ((n[0] - 1) * var[0] + (n[1] - 1) * var[1]) / dof
                error = pooled / n[0] + pooled / n[1]
            else:
                a, b = var[0] / n[0], var[1] / n[1]
                error = a + b
                dof = 1 / ((a / error) ** 2 / (n[0] - 1) + (b / error) ** 2 / (n[1] - 1))
            expected = (mean[0] - mean[1]) / mpmath.sqrt(error)
            assert abs(t - expected) <= mpmath.mpf(10) ** -50 * max(abs(t), 1)
            assert close(df, dof, digits=50)


def test_ttest_ind_pvalue_matches_the_t_density():
    # Against the integral of the density (mpmath.quad), or the closed form for whole
    # degrees of freedom (Abramowitz and Stegun 26.7.3, 26.7.4) where the sum is short.
    seen = 0
    for x, y, repeats, equal_var, alt in _ttest_ind_points():
        with mpmath.workdps(40):
            t, df, p = functions._mp_ttest_ind(x, y, repeats, equal_var, alt)
            u = abs(t) if alt == 0 else alt * t
            if df > 100 or not 0 < abs(u) < 8:
                continue
            scale = mpmath.gamma((df + 1) / 2) / mpmath.sqrt(df * mpmath.pi) / mpmath.gamma(df / 2)
            # x = sqrt(df) tan(a): the density becomes scale sqrt(df) cos(a)^(df - 1).
            a = mpmath.atan(abs(u) / mpmath.sqrt(df))
            upper = mpmath.quad(lambda v, k=df - 1: mpmath.sin(v) ** k, [0, mpmath.pi / 2 - a]) * (
                scale * mpmath.sqrt(df)
            )
            tail = upper if u > 0 else 1 - upper
            assert close(p, 2 * tail if alt == 0 else tail, digits=15)
            seen += 1
    assert seen > 60


def test_ttest_ind_matches_the_one_way_analysis_of_variance():
    # Two groups: F = t^2 for the pooled test, with the same p-value.
    for x, y, repeats, equal_var, alt in _ttest_ind_points():
        if repeats > 1 or not equal_var or alt != 0 or min(len(x), len(y)) < 2:
            continue
        t2, _, df = functions._ttest_ind_parts(x, y, 1, 1)
        with mpmath.workdps(50):
            t, _, p = functions._mp_ttest_ind(x, y, 1, 1, 0)
            f, pf = functions._mp_f_oneway(mp(*x, *y), mp(len(x), len(y)))
            if t2 != 0:
                assert close(t * t, f, digits=30)
                assert close(p, pf, digits=30)
            assert df == len(x) + len(y) - 2


def test_ttest_ind_rounding_bounds_match_the_tolerance_reasons():
    for spec, in_t in ((functions.TTEST_IND, 1.8e-14), (functions.TTEST_IND_OFFSET, 7.8e-15)):
        with mpmath.workdps(30):
            bounds = [(functions.ttest_ind_rounding_bounds(*p), p) for p in _untagged(spec)]
        assert 0.95 * in_t < max(b[0] for b, _ in bounds) < in_t
        (_, worst), point = max(bounds, key=lambda v: v[0][1])
        assert 9.3e-13 < worst < 9.4e-13 < spec.tolerance
        assert len(point[0]) == len(point[1]) == 30 and point[3] == 0.0


def _careful_ttest_parts(x, y, repeats, equal_var):
    """(difference, standard error, degrees of freedom, k), all but the last scaled by 2^-k: the
    samples scaled, deviations from a common point, then from their own means."""
    k = math.frexp(max(abs(v) for v in (*x, *y)))[1]
    x, y = ([math.ldexp(v, -k) for v in s] for s in (x, y))
    point = (math.fsum(x) + math.fsum(y)) / (len(x) + len(y))
    # A second scaling: the spread may be far smaller than the values.
    x, y = [v - point for v in x], [v - point for v in y]
    j = math.frexp(max(abs(v) for v in (*x, *y)))[1]
    x, y = ([math.ldexp(v, -j) for v in s] for s in (x, y))
    mean = [math.fsum(s) / len(s) for s in (x, y)]
    n = [len(s) * repeats for s in (x, y)]
    sums = [repeats * math.fsum((v - m) ** 2 for v in s) for s, m in zip((x, y), mean, strict=True)]
    if equal_var:
        df = n[0] + n[1] - 2
        error = (sums[0] + sums[1]) / df * (1 / n[0] + 1 / n[1])
    else:
        a, b = (s / (m - 1) / m for s, m in zip(sums, n, strict=True))
        error = a + b
        df = error**2 / (a * a / (n[0] - 1) + b * b / (n[1] - 1))
    return mean[0] - mean[1], math.sqrt(error), df, j + k


def test_a_careful_double_evaluation_meets_the_ttest_ind_tolerances():
    # At every scale and every distance from 0, and exactly where t = 0.
    import scipy.special as sc

    for x, y, repeats, equal_var, alt in _ttest_ind_points():
        with mpmath.workdps(50):
            exact = [to_f64(v) for v in functions._mp_ttest_ind(x, y, repeats, equal_var, alt)]
        diff, error, df, _ = _careful_ttest_parts(x, y, repeats, equal_var)
        t = diff / error
        p = 2 * sc.stdtr(df, -abs(t)) if alt == 0 else sc.stdtr(df, -alt * t)
        errors = [_relative_error(v, e) for v, e in zip((t, df, float(p)), exact, strict=True)]
        assert max(errors) < 0.2 * functions.TTEST_IND.tolerance
        assert exact[0] != 0 or errors[0] == errors[2] == 0


def test_ttest_ind_confidence_limits_leave_the_level_outside():
    # H0: difference = limit has the two-sided p-value 1 - level at both limits, and the limits
    # are the same distance from the difference of the means.
    for x, y, repeats, equal_var, level in functions.TTEST_IND_CI.grid()[::3]:
        with mpmath.workdps(40):
            diff, var, df = functions._ttest_ind_parts(x, y, repeats, equal_var)
            low, high = functions._mp_ttest_ind_ci(x, y, repeats, equal_var, mpmath.mpf(level))
            diff, df = functions._mp_fraction(diff), functions._mp_fraction(df)
            assert close(high - diff, diff - low, digits=35)
            t = (high - diff) / mpmath.sqrt(functions._mp_fraction(var))
            beta = mpmath.betainc(df / 2, 0.5, 0, df / (df + t * t), regularized=True)
            assert close(beta, 1 - mpmath.mpf(level), digits=25)


def test_ttest_ind_ci_tolerance_matches_its_reason_and_is_met_by_a_careful_method():
    import scipy.stats as st

    points = functions.TTEST_IND_CI.grid()
    with mpmath.workdps(20):
        worst, point = max((functions.ttest_ind_ci_rounding_bound(*p), p) for p in points)
    assert 3.0e-13 < worst < 3.2e-13 < functions.TTEST_IND_CI.tolerance
    assert len(point[0]) == len(point[1]) == 30 and point[4] == 0.999
    data = [r for _, r in _data_points("ttest_ind_ci")]
    assert len(data) == len(points)
    for (x, y, repeats, equal_var, level), row in zip(points, data, strict=True):
        diff, error, df, k = _careful_ttest_parts(x, y, repeats, equal_var)
        q = -float(st.t.ppf((1 - level) / 2, df))  # from the lower tail: 1 - level is exact
        got = [math.ldexp(diff + s * q * error, k) for s in (-1, 1)]
        exact = [row["mpmath"][o][0] for o in ("low", "high")]
        errors = [_relative_error(v, e) for v, e in zip(got, exact, strict=True)]
        assert max(errors) < functions.TTEST_IND_CI.tolerance


def _wilcoxon_points():
    return _untagged(functions.WILCOXON)


def test_wilcoxon_rank_sums_match_pair_counting():
    # W+ = #{i <= j : d_i + d_j > 0} + half of those with sum 0, over the nonzero differences
    # (Walsh averages, Tukey 1949); with Pratt's ranks each value also outranks every zero, W+ + W- is the
    # sum of the ranks left.
    for d, zero, method, alt in _wilcoxon_points():
        if alt != 0 or method == 2:
            continue
        plus, low, _ = functions._mp_wilcoxon(d, zero, method, alt)
        v = [Fraction(a) for a in d if a != 0]
        zeros = len(d) - len(v)
        sums = [a + b for a, b in itertools.combinations_with_replacement(v, 2)]
        walsh = sum(1 for s in sums if s > 0) + Fraction(sum(1 for s in sums if s == 0), 2)
        extra = zeros * sum(1 for a in v if a > 0) if zero == 1 else 0
        assert plus == walsh + extra
        n = len(v)
        total = Fraction(n * (n + 1), 2) + (zeros * n if zero == 1 else 0)
        assert low == min(plus, total - plus)


def test_wilcoxon_null_distribution_matches_enumeration():
    # The recurrence against every sign pattern, the mean and variance of the exact null
    # distribution with ties and with zeros (Pratt) against the ones in z.
    for n in (1, 3, 7, 10):
        counts = [0] * (n * (n + 1) // 2 + 1)
        for signs in itertools.product((0, 1), repeat=n):
            counts[sum(r for r, s in zip(range(1, n + 1), signs, strict=True) if s)] += 1
        assert functions._wilcoxon_null_counts(n) == counts
    for d, zero in (
        ((1.0, 1.0, 2.0, 3.0, 3.0, 3.0), 0.0),
        ((0.0, 0.0, 1.0, 1.0, 2.0, 5.0), 1.0),
        ((0.0, 0.0, 1.0, 1.0, 2.0, 5.0), 0.0),
    ):
        values = [v for v in d if v != 0]
        w = [
            Fraction(functions._wilcoxon_ranks([*zeros, *signed], zero)[0], 2)
            for zeros in ([0.0] * (len(d) - len(values)),)
            for signs in itertools.product((-1, 1), repeat=len(values))
            for signed in ([a * s for a, s in zip(values, signs, strict=True)],)
        ]
        mean = sum(w) / len(w)
        var = sum((a - mean) ** 2 for a in w) / len(w)
        with mpmath.workdps(50):
            ranks = functions._wilcoxon_ranks(d, zero)  # every d >= 0: W+ is the largest
            z = functions._wilcoxon_z(ranks, False, 0.0)
            expected = functions._mp_fraction((max(w) - mean) ** 2 / var)
            assert close(z * z, expected)


def test_wilcoxon_pvalues_match_the_normal_cdf_and_the_published_example():
    # Method 3 and 2 against mpmath.ncdf with W+ moved by 1/2 (towards the mean, not past it).
    with mpmath.workdps(50):
        for d, zero, method, alt in _wilcoxon_points():
            if method == 1:
                continue
            ranks = functions._wilcoxon_ranks(d, zero)
            sd = 1 / (
                functions._wilcoxon_z((ranks[0] + 2, *ranks[1:]), False, 0.0)
                - functions._wilcoxon_z(ranks, False, 0.0)
            )
            plus = mpmath.mpf(ranks[0]) / 2
            mean = mpmath.mpf(ranks[0] + ranks[1]) / 4
            half = mpmath.mpf(0.5) if method == 2 else 0
            less = mpmath.ncdf((plus - mean + half) / sd)
            greater = mpmath.ncdf(-(plus - mean - half) / sd)
            expected = {-1.0: less, 1.0: greater, 0.0: min(2 * min(less, greater), 1)}[alt]
            assert close(functions._mp_wilcoxon(d, zero, method, alt)[2], expected, digits=35)
    # SciPy's documented example (plant heights, Wilcoxon 1945): W+ = 96, W- = 24, two-sided
    # exact p = 0.041259765625, greater 0.0206298828125.
    d = [6, 8, 14, 16, 23, 24, 28, 29, 41, -48, 49, 56, 60, -67, 75]
    assert functions._mp_wilcoxon(d, 0.0, 1.0, 0.0) == (96, 24, 0.041259765625)
    assert functions._mp_wilcoxon(d, 0.0, 1.0, 1.0) == (96, 24, 0.0206298828125)


def _careful_wilcoxon(d, zero, method, alt):
    import scipy.special as sc

    twice_plus, _, n, zeros, ties = functions._wilcoxon_ranks(d, zero)
    if method == 1:
        pmf = [1.0]
        for r in range(1, n + 1):
            old = [*pmf, *([0.0] * r)]
            pmf = [v / 2 + (old[w - r] / 2 if w >= r else 0.0) for w, v in enumerate(old)]
        w = twice_plus // 2
        less, greater = sum(pmf[: w + 1]), sum(pmf[w:][::-1])
        return {-1.0: less, 1.0: greater, 0.0: min(2 * min(less, greater), 1.0)}[alt]
    top = 2 * twice_plus - (n * (n + 1) - zeros * (zeros + 1))
    if method == 2:
        top -= 2 * alt if alt != 0 else 2 * ((top > 0) - (top < 0))
    var = 2 * (n * (n + 1) * (2 * n + 1) - zeros * (zeros + 1) * (2 * zeros + 1)) - ties
    z = top * math.sqrt(3 / var)
    return float(2 * sc.ndtr(-abs(z)) if alt == 0 else sc.ndtr(-alt * z))


def test_wilcoxon_tolerance_matches_its_reason_and_is_met_by_a_careful_method():
    with mpmath.workdps(30):
        worst, point = max((functions.wilcoxon_rounding_bound(*p), p) for p in _wilcoxon_points())
    assert 3.4e-14 < worst < 3.5e-14 < functions.WILCOXON.tolerance
    assert len(point[0]) == 50 and min(point[0]) > 0 and point[2] == 3.0
    for p in _wilcoxon_points():
        with mpmath.workdps(50):
            exact = to_f64(functions._mp_wilcoxon(*p)[2])
        assert _relative_error(_careful_wilcoxon(*p), exact) < 0.2 * functions.WILCOXON.tolerance


def test_wilcoxon_samples_have_the_ties_and_zeros_they_claim():
    for d, zero, method, _ in _wilcoxon_points():
        _, _, n, zeros, ties = functions._wilcoxon_ranks(d, zero)
        assert method != 1 or ties == 0
        assert zero == 0 or (zeros > 0 and zeros < n)
    assert functions._wilcoxon_ranks(functions._WILCOXON_CENTRE, 0.0) == (6, 6, 3, 0, 0)


# --- studentized_range_sf, studentized_range_ppf ---


@pytest.mark.parametrize("w", [1e-10, 1e-3, 0.7, 3.5, 12.0, 50.0])
def test_range_tails_match_one_dimensional_forms(w):
    # The range of 2 normals is |X - Y|: P(R > w) = erfc(w / 2). The range of 3 has the density
    # 3 / sqrt(pi) exp(-w^2 / 4) erf(w / (2 sqrt 3)) (McKay & Pearson, Biometrika 25 (1933), 415).
    with mpmath.workdps(40):
        (w,) = mp(w)
        tails = functions._mp_range_tails(w, 25)
        assert close(tails[2][1], mpmath.erfc(w / 2), digits=24)
        assert close(tails[2][0], mpmath.erf(w / 2), digits=24)

        def density(r, at=0):  # relative to exp(-at^2 / 4), because quad's accuracy is absolute
            scale = 3 / mpmath.sqrt(mpmath.pi) * mpmath.exp((at * at - r * r) / 4)
            return scale * mpmath.erf(r / (2 * mpmath.sqrt(3)))

        near = mpmath.quad(lambda x: density(w * x), mpmath.linspace(0, 1, 9))
        assert close(tails[3][0], w * near, digits=24)
        far = mpmath.quad(lambda r: density(r, w), mpmath.linspace(w, w + 24, 33))
        assert close(tails[3][1], far * mpmath.exp(-w * w / 4), digits=24)


@pytest.mark.parametrize("w", [0.1, 1.0, 3.5, 4.0])
def test_range_tails_are_complementary(w):
    # The two integrals add up to 1 for every k (below w of about 4 neither is formed from the other).
    with mpmath.workdps(40):
        for k, (cdf, sf) in functions._mp_range_tails(mpmath.mpf(w), 25).items():
            assert 2 * sf < 1 or close(cdf + sf, 1, digits=24), k


def test_range_means_match_the_closed_form_and_printed_values():
    # E(R) is the integral of P(R > w). For 5 normals it is 5 / sqrt(pi) (1/2 + 3 / pi
    # asin(1/3)) (David & Nagaraja, Order Statistics, section 3.2); the others are the constants
    # d2 of quality-control charts.
    with mpmath.workdps(30):
        step = mpmath.mpf(1) / 4
        # The integrand in log w falls off like w towards 0 and like exp(-w^2 / 4) above.
        nodes = [mpmath.exp(j * step) for j in range(-120, 12)]
        tails = [functions._mp_range_tails(w, 12) for w in nodes]
        mean = {
            k: step * mpmath.fsum(w * t[k][1] for w, t in zip(nodes, tails, strict=True))
            for k in (2, 3, 5, 10, 20)
        }
        exact = 5 / mpmath.sqrt(mpmath.pi)
        exact *= mpmath.mpf(1) / 2 + 3 / mpmath.pi * mpmath.asin(mpmath.mpf(1) / 3)
        assert close(mean[5], exact, digits=7)
    printed = {2: 1.128, 3: 1.693, 5: 2.326, 10: 3.078, 20: 3.735}
    assert {k: round(float(v), 3) for k, v in mean.items()} == printed


@pytest.mark.parametrize("df", [1.0, 2.0, 10.0, 1000.0, math.inf])
def test_studentized_range_for_two_means_is_student_t(df):
    # For k = 2, Q / sqrt(2) is |T| with df degrees of freedom: the separately tested t route.
    with mpmath.workdps(50):
        two, root = mpmath.mpf(2), mpmath.sqrt(2)
        for q in (0.1, 3.5, 30.0, 100.0) if df != 1000 else (3.5, 30.0):
            df_mp, q = mp(df, q)
            if math.isinf(df):
                exact = 2 * functions._mp_norm_sf(q / root)
            else:
                exact = 2 * functions._mp_t_sf(df_mp, q / root)
            assert close(functions._mp_studentized_range_sf(two, df_mp, q), exact, digits=24)
        for p in (1e-10, 0.5, 0.95, 1 - 1e-15) if df != 1000 else (0.95,):
            df_mp, p = mp(df, p)
            q = functions._mp_studentized_range_ppf(two, df_mp, p)
            if math.isinf(df):
                back = 2 * functions._mp_norm_sf(q / root)
            else:
                back = 2 * functions._mp_t_sf(df_mp, q / root)
            # At p = 1e-10 the comparison itself loses 10 digits in 1 - p.
            assert abs(back - (1 - p)) <= min(p, 1 - p) * mpmath.mpf(10) ** -22


@pytest.mark.parametrize(
    ("df", "q"), [(1.0, 0.5), (1.0, 1e4), (5.0, 3.5), (30.0, 15.0), (100.0, 8.0)]
)
def test_studentized_range_for_three_means_matches_a_single_integral(df, q):
    # Exchanging the integrals: P(Q > q) = E P(S < R / q) with the closed density of the range of
    # three normals, by adaptive quadrature instead of the trapezoidal rule.
    with mpmath.workdps(30):
        df, q = mp(df, q)

        def integrand(r):
            density = 3 / mpmath.sqrt(mpmath.pi) * mpmath.exp(-r * r / 4)
            density *= mpmath.erf(r / (2 * mpmath.sqrt(3)))
            return density * functions._mp_gamma_cdf(df / 2, df * r * r / (2 * q * q))

        sf = functions._mp_studentized_range_sf(mpmath.mpf(3), df, q)
        # Divided by sf, because quad's accuracy is absolute.
        assert close(
            mpmath.quad(lambda r: integrand(r) / sf, mpmath.linspace(0, 32, 33)), 1, digits=20
        )


@pytest.mark.parametrize(
    ("k", "df", "p", "printed"),
    [(3, 5, 0.95, 4.60), (5, 10, 0.95, 4.65), (10, 10, 0.95, 5.60), (20, 10, 0.95, 6.47),
     (2, math.inf, 0.95, 2.77), (10, math.inf, 0.95, 4.47), (20, math.inf, 0.95, 5.01),
     (3, 10, 0.99, 5.27), (5, 30, 0.99, 5.05), (3, 2, 0.95, 8.33)],
)  # fmt: skip
def test_studentized_range_ppf_matches_printed_tables(k, df, p, printed):
    # The critical values of the usual tables (Harter 1960), to two decimals.
    with mpmath.workdps(20):
        q = functions._mp_studentized_range_ppf(*mp(k, df, p))
        assert abs(q - printed) < 0.0051


@pytest.mark.parametrize(
    ("k", "df", "p"),
    [(3.0, 1.0, 1e-10), (20.0, 2.0, 0.99), (10.0, 30.0, 1 - 1e-15), (5.0, math.inf, 1e-5)],
)
def test_studentized_range_ppf_inverts_both_tails(k, df, p):
    with mpmath.workdps(50):
        k, df, p = mp(k, df, p)
        q = functions._mp_studentized_range_ppf(k, df, p)
        assert close(functions._mp_studentized_range(k, df, q, upper=False), p, digits=20)
        # The upper tail is an integral of its own, on the same nodes.
        upper = functions._mp_studentized_range(k, df, q, upper=True)
        assert close(upper, 1 - p, digits=20 if p > 0.5 else 24)


def test_studentized_range_ends_tags_and_grids():
    assert functions._mp_studentized_range_sf(*mp(3, 10, 0)) == 1
    assert functions._mp_studentized_range_ppf(*mp(3, 10, 0)) == 0
    assert functions._studentized_range_ppf_tags(3.0, 10.0, 1.0) == [POLE]
    assert functions._studentized_range_ppf_tags(3.0, 10.0, 0.0) == []
    assert len(functions.STUDENTIZED_RANGE_SF.grid()) == 5 * 10 * 15
    assert len(functions.STUDENTIZED_RANGE_PPF.grid()) == 5 * 9 * 14


def _double_range_tail(k, w, upper):
    # _mp_range_tails for an array w, in double arithmetic with a fixed step.
    np, ndtr = functions.np, functions.sc.ndtr
    z = w[:, None] / 2 + 0.1 * np.arange(-160, 161)
    weights = k * 0.1 / math.sqrt(2 * math.pi) * np.exp(-z * z / 2)
    if upper:
        largest, beyond = ndtr(z), ndtr(z - w[:, None])
        total, power = np.ones_like(z), largest
        for _ in range(int(k) - 2):
            total, power = total * (largest - beyond) + power, power * largest
        return np.sum(weights * beyond * total, axis=1)
    # Phi(z) - Phi(z - w) as the integral of the density, which keeps its digits for small w
    # (Gauss-Legendre, enough up to w = 3); beyond, the upper tail is small enough for 1 minus it.
    nodes, gauss = np.polynomial.legendre.leggauss(20)
    inside = np.zeros_like(z)
    for x, g in zip(nodes, gauss, strict=True):
        inside += g * np.exp(-((z - w[:, None] * (1 + x) / 2) ** 2) / 2)
    inside *= w[:, None] / 2 / math.sqrt(2 * math.pi)
    near = np.sum(weights * inside ** (k - 1), axis=1)
    return np.where(w < 3, near, 1 - _double_range_tail(k, w, True))


def _double_studentized_range(k, df, q, upper):
    # P(Q > q) or P(Q <= q) in double arithmetic: the density of S in Loader's form, so that
    # no large terms cancel (delta is the error of Stirling's formula for Gamma(df / 2)).
    np = functions.np
    if math.isinf(df):
        return _double_range_tail(k, np.array([q]), upper)[0]
    n = df / 2
    if n < 50:
        delta = math.lgamma(n) + n - (n - 0.5) * math.log(n) - math.log(2 * math.pi) / 2
    else:
        delta = 1 / (12 * n) - 1 / (360 * n**3) + 1 / (1260 * n**5)
    step = min(0.1, 0.4 / math.sqrt(df + k))
    peak = -math.log1p(q * q / (2 * df)) / 2 if upper else 0.0
    width = 9 / math.sqrt(df)
    u = peak + step * np.arange(-int((45 / df + width) / step), int(min(4, width) / step) + 1)
    x = 2 * u
    series = np.ones_like(x)  # exp(x) - 1 - x = x^2 / 2 (1 + x / 3 (1 + x / 4 (...)))
    for j in range(12, 2, -1):
        series = 1 + x / j * series
    excess = np.where(abs(x) < 0.1, x * x / 2 * series, np.expm1(x) - x)
    density = math.sqrt(df / math.pi) * np.exp(-n * excess - delta)
    return step * np.sum(density * _double_range_tail(k, q * np.exp(u), upper))


def test_the_studentized_range_tolerances_can_be_met():
    # A plain double evaluation of the double integral meets both tolerances at every
    # point of the committed data.
    worst = {"sf": 0.0, "ppf": 0.0}
    for row in _f_rows("studentized_range_sf"):
        k, df, q = (float(row["in"][name][0]) for name in ("k", "df", "q"))
        y = float(row["mpmath"]["y"][0])
        if q > 0:
            error = abs(_double_studentized_range(k, df, q, True) - y) / max(y, 2.0**-1022)
            worst["sf"] = max(worst["sf"], error)
    for row in _f_rows("studentized_range_ppf"):
        k, df, p = (float(row["in"][name][0]) for name in ("k", "df", "p"))
        if not 0 < p < 1:
            continue
        # One secant step from the answer, on the logarithm of the smaller tail.
        q, upper = float(row["mpmath"]["y"][0]), p > 0.5
        target = 1 - p if upper else p
        at, near = (_double_studentized_range(k, df, x, upper) for x in (q, q * (1 + 1e-5)))
        change = math.log(at / target) * 1e-5 / math.log(near / at)
        worst["ppf"] = max(worst["ppf"], abs(change))
    assert worst["sf"] < functions.STUDENTIZED_RANGE_SF.tolerance / 2
    assert worst["ppf"] < functions.STUDENTIZED_RANGE_PPF.tolerance / 2


def test_studentized_range_condition_matches_the_tolerance_reason():
    # The largest |q f(q) / P(Q > q)| at a normal result (df = inf, q = 50), by a central
    # difference in log q.
    worst = 0.0
    for row in _f_rows("studentized_range_sf"):
        k, df, q = (float(row["in"][name][0]) for name in ("k", "df", "q"))
        if q == 0 or float(row["mpmath"]["y"][0]) < 2.0**-1022:
            continue
        up, down = (_double_studentized_range(k, df, q * math.exp(h), True) for h in (1e-4, -1e-4))
        worst = max(worst, math.log(down / up) / 2e-4)
    assert worst == pytest.approx(1251, abs=1)
    assert functions.STUDENTIZED_RANGE_SF.tolerance >= 2 * worst * 2.0**-53


# --- interquartile range, mode, moments and intervals, multivariate normal ---


def test_iqr_matches_other_definitions_of_the_quartiles():
    # linear: the standard library's inclusive quartiles on exact fractions. The others: by
    # counting the values below, and nearest by comparing every index's distance.
    import statistics

    ties = 0
    for x, method in (*functions.IQR.grid(), *functions.IQR_OFFSET.grid()):
        s = sorted(Fraction(v) for v in x)
        n = len(s)
        name = functions._IQR_METHODS[int(method)]
        if name == "linear":
            cuts = statistics.quantiles(s, n=4, method="inclusive") if n > 1 else (s[0],) * 3
            expected = cuts[2] - cuts[0]
        else:
            quartiles = []
            for quarter in (1, 3):  # the index is quarter (n - 1) / 4
                below = max(k for k in range(n) if 4 * k <= quarter * (n - 1))
                above = min(k for k in range(n) if 4 * k >= quarter * (n - 1))
                near = min(range(n), key=lambda k: (abs(4 * k - quarter * (n - 1)), k % 2))
                ties += name == "nearest" and (quarter * (n - 1)) % 4 == 2
                quartiles.append(
                    {
                        "lower": s[below],
                        "higher": s[above],
                        "midpoint": (s[below] + s[above]) / 2,
                        "nearest": s[near],
                    }[name]
                )
            expected = quartiles[1] - quartiles[0]
        q1, q3 = functions._iqr_terms(x, method)
        assert q3 - q1 == expected
    assert ties == 14  # both quartiles of the samples with n = 3 (mod 4)
    with mpmath.workdps(50):
        # SciPy's documented example, and 1..7 with nearest: indices 1.5 and 4.5 go to 2 and 4.
        assert functions._mp_iqr(mp(10, 7, 4, 3, 2, 1), mpmath.mpf(0)) == 4
        assert functions._mp_iqr(mp(*range(1, 8)), mpmath.mpf(4)) == 2


def _iqr_points():
    return [
        (*p, to_f64(functions._mp_iqr(mp(*p[0]), mpmath.mpf(p[1]))))
        for spec in (functions.IQR, functions.IQR_OFFSET)
        for p in spec.grid()
    ]


def test_iqr_rounding_bounds_match_the_tolerance_reasons():
    for spec, low, high in (
        (functions.IQR, 9.6e-15, 9.7e-15),
        (functions.IQR_OFFSET, 2.1e-15, 2.2e-15),
    ):
        worst, x, method = max((functions.iqr_rounding_bound(*p), *p) for p in spec.grid())
        assert low < worst < high < spec.tolerance
        if spec is functions.IQR:
            assert (len(x), method) == (3, 2.0)
    assert functions.iqr_rounding_bound((0.1,) * 7, 0.0) == 0


def test_a_careful_double_evaluation_meets_the_iqr_tolerance():
    # From differences of the values. Forming the two quartiles first loses digits far from 0.
    subtracted = []
    for x, method, exact in _iqr_points():
        if math.isinf(exact):
            continue
        s, n = sorted(x), len(x)
        parts = []
        for h in ((n - 1) * 0.25, (n - 1) * 0.75):
            low, high = math.floor(h), math.ceil(h)
            w = (h - low, 0.0, 1.0, 0.5, float(round(h) - low))[int(method)]
            parts.append((s[low], w * (s[high] - s[low])))
        (a, rest1), (c, rest3) = parts
        assert _relative_error((c - a) + rest3 - rest1, exact) < 1e-14
        subtracted.append((_relative_error((c + rest3) - (a + rest1), exact), x[0]))
    worst, first = max(subtracted)
    assert 1e-8 < worst < 1e-7 and first > 9e7


def test_mode_matches_the_longest_run_of_the_sorted_sample():
    for (x,) in functions.MODE.grid():
        assert all(v == int(v) and abs(v) <= 2**53 for v in x)
        runs = [(-len(list(g)), v) for v, g in itertools.groupby(sorted(x))]
        count, value = min(runs)  # the longest run, the first of several
        assert functions._mp_mode(mp(*x)) == (value, -count)
    assert functions._mp_mode(mp(3, 1, 2)) == (1, 1)


def _t_density(df):
    norm = mpmath.gamma((df + 1) / 2) / mpmath.gamma(df / 2) / mpmath.sqrt(df * mpmath.pi)
    return lambda t: norm * (1 + t * t / df) ** (-(df + 1) / 2)


def test_norm_moment_matches_the_integral_over_the_density():
    # Integrating z^k phi(z) over the line gives the central moments; the binomial theorem the rest.
    with mpmath.workdps(40):
        line = [-mpmath.inf, -3, 0, 3, mpmath.inf]
        central = [
            mpmath.quad(lambda z, k=k: z**k * mpmath.npdf(z), line, maxdegree=10) for k in range(4)
        ]
        for order, loc, scale in functions.NORM_MOMENT.grid():
            n, (m, s) = int(order), mp(loc, scale)
            got = functions._mp_norm_moment(mpmath.mpf(order), m, s)
            expected = mpmath.fsum(
                mpmath.binomial(n, k) * m ** (n - k) * s**k * central[k] for k in range(n + 1)
            )
            size = (abs(m) + s) ** n
            assert abs(got - expected) <= size * mpmath.mpf(10) ** -30


def test_t_moment_matches_the_beta_function_and_the_integral():
    with mpmath.workdps(60):
        for order, df, loc, scale in functions.T_MOMENT.grid():
            if functions._t_moment_tags(order, df, loc, scale):
                assert df <= order
                continue
            d, m, s = mp(df, loc, scale)
            got = functions._mp_t_moment(mpmath.mpf(order), d, m, s)
            # E[T^2] = df B(3/2, df/2 - 1) / B(1/2, df/2), by substituting in the density; 1 in the
            # limit df -> inf.
            second = 1
            if order > 1 and not math.isinf(df):
                logs = mpmath.loggamma(d / 2 - 1) - mpmath.loggamma(d / 2)
                second = d * mpmath.gamma(1.5) / mpmath.gamma(0.5) * mpmath.exp(logs)
            var = s * s * second
            expected = {1: m, 2: m * m + var, 3: m**3 + 3 * m * var}[int(order)]
            assert close(got, expected, digits=30)
    with mpmath.workdps(30):
        for df in mp(5, 10, 30):
            f = _t_density(df)
            for n in (1, 2, 3):
                got = mpmath.quad(
                    lambda t, n=n, f=f: (1 + 2 * t) ** n * f(t), [-mpmath.inf, 0, mpmath.inf]
                )
                assert close(got, functions._mp_t_moment(mpmath.mpf(n), df, *mp(1, 2)), digits=10)


def test_t_interval_holds_its_probability_and_matches_the_cauchy_form():
    points = [p for p in functions.T_INTERVAL.grid() if p[1] in (1.0, 5.0) and p[2] == 10]
    with mpmath.workdps(40):
        for c, df, loc, scale in points:
            if c == 1:
                assert functions._t_interval_tags(c, df, loc, scale) == [POLE]
                continue
            c, df, m, s = mp(c, df, loc, scale)
            lower, upper = functions._mp_t_interval(c, df, m, s)
            assert abs((upper - m) + (lower - m)) <= mpmath.mpf(10) ** -35 * abs(upper)
            held = 1 - 2 * functions._mp_t_sf(df, (upper - m) / s)
            assert abs(held - c) < 1e-30
            if df == 1 and c > 0:
                # F^-1((1 + c) / 2) = tan(pi c / 2) = 1 / tan(pi (1 - c) / 2).
                assert abs((upper - m) / s * mpmath.tan(mpmath.pi * (1 - c) / 2) - 1) < 1e-30


def test_t_interval_rounding_bound_matches_the_tolerance_reason():
    # The two smallest df carry the largest bounds (the quantile grows fastest there).
    with mpmath.workdps(25):
        worst, point = max(
            (functions.t_interval_rounding_bound(*p), p)
            for p in functions.T_INTERVAL.grid()
            if p[0] < 1 and p[1] < 5
        )
    assert 1.1e-13 < worst < 1.2e-13 < functions.T_INTERVAL.tolerance
    assert point == (0.999, 1.0, 0.0, 1.0)


def test_norm_interval_matches_erfinv_and_holds_its_probability():
    with mpmath.workdps(80):  # the half-width is far below loc at some points
        for c, loc, scale in functions.NORM_INTERVAL.grid():
            if c == 1:
                assert functions._norm_interval_tags(c, loc, scale) == [POLE]
                continue
            c, m, s = mp(c, loc, scale)
            lower, upper = functions._mp_norm_interval(c, m, s)
            z = mpmath.sqrt(2) * mpmath.erfinv(c)
            assert close(upper - m, s * z) and close(m - lower, s * z)
            assert abs(mpmath.ncdf((upper - m) / s) - mpmath.ncdf((lower - m) / s) - c) < 1e-45


def test_norm_interval_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(30):
        worst, point = max(
            (functions.norm_interval_rounding_bound(*p), p)
            for p in functions.NORM_INTERVAL.grid()
            if p[0] < 1
        )
    assert 2.0e-14 < worst < 2.1e-14 < functions.NORM_INTERVAL.tolerance
    assert point[1:] == (10.0, 2.0) and abs(1 - point[0] - 1e-6) < 1e-15
    for c in functions._INTERVAL_C[:3] + functions._INTERVAL_C[-4:]:
        # Next to 0 and 1 both levels are exact doubles.
        assert Fraction((1 - c) / 2) == (1 - Fraction(c)) / 2
        assert Fraction((1 + c) / 2) == (1 + Fraction(c)) / 2


def _mvn_points():
    specs = (functions.MULTIVARIATE_NORMAL_LOGPDF, functions.MULTIVARIATE_NORMAL_LOGPDF_NEAR)
    return [(spec, p) for spec in specs for p in _untagged(spec)]


def _mvn_from_linear_algebra(x, mean, cov, repeats):
    """The log-density from mpmath's LU solve and determinant of the full matrix."""
    b, k = len(x), int(repeats)
    sigma = mpmath.zeros(b * k)
    for r in range(k):
        for i, j in itertools.product(range(b), repeat=2):
            sigma[r * b + i, r * b + j] = mpmath.mpf(cov[i * b + j])
    z = mpmath.matrix([mpmath.mpf(v) - m for v, m in zip(x, mean, strict=True)] * k)
    q = (z.T * mpmath.lu_solve(sigma, z))[0]
    return -(b * k * mpmath.log(2 * mpmath.pi) + mpmath.log(mpmath.det(sigma)) + q) / 2


def test_mvn_logpdf_matches_linear_algebra_and_closed_forms():
    checked = 0
    for _, (x, mean, cov, repeats) in _mvn_points():
        d = len(x)
        with mpmath.workdps(80):
            got = functions._mp_mvn_logpdf(mp(*x), mp(*mean), mp(*cov), mpmath.mpf(repeats))
            if d * repeats <= 10:
                checked += 1
                assert close(got, _mvn_from_linear_algebra(x, mean, cov, repeats), digits=50)
            z = [a - b for a, b in zip(mp(*x), mp(*mean), strict=True)]
            if all(cov[i * d + j] == 0 for i in range(d) for j in range(d) if i != j):
                # Independent variables: the sum of the normal log-densities.
                parts = [
                    mpmath.log(mpmath.npdf(v, 0, mpmath.sqrt(mpmath.mpf(cov[i * d + i]))))
                    for i, v in enumerate(z)
                ]
                assert close(got, repeats * mpmath.fsum(parts), digits=50)
            if d > 2 and cov == functions._mvn_ar1(d):
                # A chain of conditional densities: z_1, then z_i given z_(i-1), variance 3/4.
                chain = [mpmath.log(mpmath.npdf(z[0]))]
                chain += [
                    mpmath.log(mpmath.npdf(b - a / 2, 0, mpmath.sqrt(0.75)))
                    for a, b in itertools.pairwise(z)
                ]
                assert close(got, mpmath.fsum(chain), digits=50)
    assert checked > 100


def test_mvn_points_without_a_density_are_tagged():
    spec = functions.MULTIVARIATE_NORMAL_LOGPDF
    tagged = [p for p in spec.grid() if spec.input_tags(*p)]
    assert [p[2] for p in tagged] == list(functions._MVN_UNDEFINED)
    assert all(math.isnan(functions._sc_mvn_logpdf(*map(list, p[:3]), p[3])) for p in tagged)
    for _, (x, _, cov, _) in _mvn_points():
        d = len(x)
        # Symmetric to the last bit: the crates refuse other matrices.
        assert all(cov[i * d + j] == cov[j * d + i] for i in range(d) for j in range(d))


def test_mvn_rounding_bounds_match_the_tolerance_reasons():
    worst = {}
    with mpmath.workdps(40):
        for spec, p in _mvn_points():
            bound = functions.mvn_rounding_bound(*p)
            worst[spec.name] = max(worst.get(spec.name, (0, 0)), (bound, len(p[0])))
    far, near = worst["multivariate_normal_logpdf"], worst["multivariate_normal_logpdf_near"]
    assert 1.7e-14 < far[0] < 1.8e-14 and far[1] == 10
    assert 1.4e-10 < near[0] < 1.5e-10 and near[1] == 6
    assert far[0] < functions.MULTIVARIATE_NORMAL_LOGPDF.tolerance
    assert near[0] < functions.MULTIVARIATE_NORMAL_LOGPDF_NEAR.tolerance


def _careful_factor_and_solve(x, mean, cov):
    """The Cholesky factor C of cov and w with C w = x - mean, in plain doubles."""
    d = len(x)
    c, w = [[0.0] * d for _ in range(d)], []
    for i in range(d):
        for j in range(i + 1):
            s = cov[i * d + j] - math.fsum(c[i][k] * c[j][k] for k in range(j))
            c[i][j] = math.sqrt(s) if i == j else s / c[j][j]
        w.append((x[i] - mean[i] - math.fsum(c[i][k] * w[k] for k in range(i))) / c[i][i])
    return c, w


def _careful_quadratic_form(x, mean, cov):
    return math.fsum(v * v for v in _careful_factor_and_solve(x, mean, cov)[1])


def _careful_mvn_logpdf(x, mean, cov, repeats):
    """Cholesky factor, one triangular solve and the sum of logarithms, in plain doubles."""
    d = len(x)
    c, w = _careful_factor_and_solve(x, mean, cov)
    logs = 2 * math.fsum(math.log(c[i][i]) for i in range(d))
    return -repeats * (d * math.log(2 * math.pi) + logs + math.fsum(v * v for v in w)) / 2


def test_a_careful_double_evaluation_meets_the_mvn_tolerances():
    for spec, (x, mean, cov, repeats) in _mvn_points():
        with mpmath.workdps(50):
            exact = to_f64(
                functions._mp_mvn_logpdf(mp(*x), mp(*mean), mp(*cov), mpmath.mpf(repeats))
            )
        got = _careful_mvn_logpdf(x, mean, cov, repeats)
        assert _relative_error(got, exact) < 0.1 * spec.tolerance


# --- ranks and standard scores (part 103) ------------------------------------------


def test_rankdata_matches_sorting_and_scipy():
    # The arbiter counts; here the sample is sorted and tied places are shared out.
    import scipy.stats as st

    seen = 0
    for x, method in _untagged(functions.RANKDATA):
        places = {}
        order = sorted(range(len(x)), key=lambda i: x[i])  # stable
        for place, i in enumerate(order, start=1):
            places.setdefault(x[i], []).append((place, i))
        want = [0.0] * len(x)
        for group in places.values():
            for place, i in group:
                want[i] = {
                    0.0: sum(p for p, _ in group) / len(group),
                    1.0: group[0][0],
                    2.0: group[-1][0],
                    3.0: place,
                }[method]
        got = [float(r) for r in functions._mp_rankdata(mp(*x), method)]
        assert got == want
        assert got == list(st.rankdata(x, method=functions._RANK_METHODS[int(method)]))
        if method in (0.0, 3.0):
            assert sum(got) == len(x) * (len(x) + 1) / 2
        seen += 1
    assert seen == 4 * 17
    # By hand: finding 089's sample [inf, 1, inf, -inf, 2, -inf].
    x = mp(math.inf, 1, math.inf, -math.inf, 2, -math.inf)
    assert functions._mp_rankdata(x, 0.0) == [5.5, 3, 5.5, 1.5, 4, 1.5]
    assert functions._mp_rankdata(x, 1.0) == [5, 3, 5, 1, 4, 1]
    assert functions._mp_rankdata(x, 2.0) == [6, 3, 6, 2, 4, 2]
    assert functions._mp_rankdata(x, 3.0) == [5, 3, 6, 1, 4, 2]


def test_samples_without_ranks_or_scores_are_tagged():
    tagged = [x for x, _ in functions.RANKDATA.grid() if functions.RANKDATA.input_tags(x, 0.0)]
    assert len(tagged) == 16 and all(any(math.isnan(v) for v in x) for x in tagged)
    spec = functions.ZSCORE
    assert [p for p in spec.grid() if spec.input_tags(*p)] == list(functions._ZSCORE_CONSTANT)
    offset = functions.ZSCORE_OFFSET
    assert not any(offset.input_tags(*p) for p in offset.grid())
    for s in (functions.RANKDATA, spec):
        assert all(s.undefined_length(*p) == len(p[0]) for p in s.grid())


def _zscore_points():
    return [p for s in (functions.ZSCORE, functions.ZSCORE_OFFSET) for p in _untagged(s)]


def test_zscore_matches_pairwise_differences_and_its_invariants():
    for x, repeats in _zscore_points():
        with mpmath.workdps(60):
            z = functions._mp_zscore(mp(*x), repeats)
            # Without a mean: d_i = mean_j (x_i - x_j), and the variance is half the mean
            # squared difference of all pairs. Exact in integers of the common step.
            xs = [Fraction(v) for v in x]
            n = len(xs)
            total, squares = sum(xs), sum(v * v for v in xs)
            pairs = 2 * n * squares - 2 * total * total  # sum_ij (x_i - x_j)^2
            if n <= 10:
                assert pairs == sum((a - b) ** 2 for a in xs for b in xs)
            var = functions._mp_fraction(pairs / (2 * n * n))
            for v, got in zip(xs, z, strict=True):
                want = functions._mp_fraction(sum(v - w for w in xs) / n) / mpmath.sqrt(var)
                assert abs(got - want) <= mpmath.mpf(10) ** -50
            assert abs(mpmath.fsum(z)) <= mpmath.mpf(10) ** -50
            assert close(mpmath.fsum(v * v for v in z), n, digits=50)
    with mpmath.workdps(50):
        # Whole numbers by hand: 0, 1, 10 has mean 11/3 and variance 182/9; neither a
        # shift, a scale nor a repeated sample changes a score, and a sign turns it.
        want = [mpmath.mpf(3 * v - 11) / mpmath.sqrt(182) for v in (0, 1, 10)]
        for x in ((0, 1, 10), (2**30, 2**30 + 1, 2**30 + 10), (0, 2.0**-900, 10 * 2.0**-900)):
            got = functions._mp_zscore(mp(*x), 1.0)
            assert all(close(a, b) for a, b in zip(got, want, strict=True))
        assert functions._mp_zscore(mp(0, 1, 10) * 4, 1.0)[:3] == functions._mp_zscore(
            mp(0, 1, 10), 4.0
        )
        negated = functions._mp_zscore(mp(0, -1, -10), 1.0)
        assert all(close(-a, b) for a, b in zip(negated, want, strict=True))


def test_zscore_scale_bounds_a_careful_double_evaluation():
    # Rule C's scale: scaled deviations with a second pass stay within 2^-51 of it at
    # every scale, offset and length. A single pass does not, far from 0.
    single = []
    for x, repeats in _zscore_points():
        d, mean, k = _scaled_deviations(x)
        once = [math.ldexp(v, -k) - mean for v in x]
        with mpmath.workdps(50):
            exact = [to_f64(v) for v in functions._mp_zscore(mp(*x), repeats)]
            scales = functions._zscore_scales(x, repeats)["z"]
            mean_abs = mpmath.fsum(abs(v) for v in functions._mp_zscore(mp(*x), 1.0)) / len(x)
        for r, s in zip(exact, scales, strict=True):
            assert _relative_error(s, float(abs(r) + mean_abs)) < 1e-15
        errors = []
        for dev in (d, once):
            sd = math.sqrt(math.fsum(v * v for v in dev) / len(dev))
            errors.append(
                max(
                    abs(v / sd - r) / max(abs(r), s)
                    for v, r, s in zip(dev, exact, scales, strict=True)
                )
            )
        assert errors[0] < 2.0**-51
        single.append((errors[1], x))
    worst, x = max(single)
    assert 1e-9 < worst < 1e-6 and x[0] > 9e7


def test_zscore_careful_evaluation_of_long_samples():
    # The repeated samples in full: repeating changes no exact score, and scaled
    # deviations with a second pass and compensated sums keep the bound.
    lengths = set()
    for x, repeats in _zscore_points():
        if repeats in (1.0, 1e5):
            continue
        with mpmath.workdps(50):
            exact = [to_f64(v) for v in functions._mp_zscore(mp(*x), 1.0)]
            if repeats == 100.0:
                full = functions._mp_zscore(mp(*x) * 100, 1.0)
                assert [to_f64(v) for v in full] == exact * 100
        d, _, _ = _scaled_deviations(list(x) * int(repeats))
        sd = math.sqrt(math.fsum(v * v for v in d) / len(d))
        scales = functions._zscore_scales(x, repeats)["z"]
        for v, r, s in zip(d[: len(x)], exact, scales, strict=True):
            assert abs(v / sd - r) <= 2.0**-51 * max(abs(r), s)
        lengths.add(len(d))
    assert lengths == {300, 700, 30_000, 70_000}


def test_zscore_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, count, worst in (("zscore", 14, None), ("zscore_offset", 34, 8.9e-8)):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        failing = []
        for p in points:
            z, scipy = p["mpmath"]["z"], [float(v) for v in p["scipy"]["z"]]
            if "tags" in p:
                assert all(math.isnan(v) for v in scipy)
                continue
            error = max(
                abs(a - b) / max(abs(b), s) if math.isfinite(a) else math.inf
                for a, b, s in zip(scipy, z, p["scale"]["z"], strict=True)
            )
            if error > head["tolerance"]["rel"]:
                failing.append((error, max(abs(v) for v in p["in"]["x"])))
        assert len(failing) == count
        if worst is None:
            assert all(size < 1e-158 or size > 1e158 for _, size in failing)
        else:
            assert _relative_error(max(failing)[0], worst) < 0.01


def _dataset(name):
    lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
    return json.loads(lines[0]), [json.loads(v) for v in lines[1:]]


def _numbers(values):
    return [float(v) for v in values]


def _brute_force_assignments(costs):
    """Every assignment's total, by trying all of them: (total, columns), best first."""
    found = []
    for columns in itertools.permutations(range(len(costs[0])), len(costs)):
        parts = [row[c] for row, c in zip(costs, columns, strict=True)]
        if None not in parts:
            found.append((sum(parts), list(columns)))
    return sorted(found)


def _exchange_cycle(costs, chosen, allowance):
    """Whether some exchange of columns among the rows (or for a free column) costs at
    most `allowance` times the sum of its changes' sizes (Floyd and Warshall's method on exact
    numbers). None with allowance 0 proves that the assignment is best and the only one: any
    other one differs from it by such exchanges (M. Klein, Management Science 14, 1967)."""
    n, owner = len(costs), {c: i for i, c in enumerate(chosen)}
    # Node n stands for the free columns: whoever takes one leaves its own column free.
    w = [[None] * n + [None] for _ in range(n)] + [[Fraction(0)] * n + [None]]
    for i, row in enumerate(costs):
        for j, c in enumerate(row):
            if j != chosen[i] and c is not None:
                d = c - row[chosen[i]]
                v, k = d - allowance * abs(d), owner.get(j, n)
                w[i][k] = v if w[i][k] is None else min(w[i][k], v)
    nodes = range(n + 1)
    for k in nodes:
        for i in nodes:
            if w[i][k] is not None:
                for j in nodes:
                    if w[k][j] is not None:
                        v = w[i][k] + w[k][j]
                        w[i][j] = v if w[i][j] is None else min(w[i][j], v)
    return any(w[i][i] is not None and w[i][i] <= 0 for i in nodes)


def _assignment_points():
    grid = functions._linear_sum_assignment_grid()
    return [p for p in grid if functions._assignment_tags(*p) == []]


def test_linear_sum_assignment_matches_trying_every_assignment():
    sizes = set()
    for cost, columns, maximize in _assignment_points():
        costs = functions._assignment_costs(cost, columns, maximize)
        if len(costs[0]) > 7:
            continue
        best = _brute_force_assignments(costs)
        assert functions._assignment_of(costs) == best[0][1]
        assert len(best) == 1 or best[1][0] > best[0][0]
        sizes.add((len(costs), len(costs[0])))
    assert {(1, 1), (1, 4), (2, 2), (3, 3), (3, 4), (3, 7), (5, 5)} <= sizes
    # The rows and columns come back in the matrix's own terms, here for a 3 x 2 one.
    assert functions._assignment_pairs((4, 1, 2, 9, 3, 0), 2.0, 0.0) == ([1, 2], [0, 1])
    assert functions._assignment_pairs((4, 1, 2, 9, 3, 0), 2.0, 1.0) == ([0, 1], [0, 1])


def test_linear_sum_assignment_is_the_only_best_one_by_more_than_rounding():
    # Every size: no exchange is as good. The margin is taken row by row or column by
    # column, whichever has the smaller differences (a costly column is in none of the latter).
    margin = Fraction(1, 2**11)
    for cost, columns, maximize in _assignment_points():
        costs = functions._assignment_costs(cost, columns, maximize)
        chosen = functions._assignment_of(costs)
        assert not _exchange_cycle(costs, chosen, Fraction(0))
        if _exchange_cycle(costs, chosen, margin):
            assert len(costs) == len(costs[0])
            turned = [list(c) for c in zip(*costs, strict=True)]
            assert not _exchange_cycle(turned, functions._assignment_of(turned), margin)


def test_linear_sum_assignment_cost_has_ties_and_exact_totals():
    for cost, columns, maximize in functions._assignment_cost_grid():
        costs = functions._assignment_costs(cost, columns, maximize)
        chosen = functions._assignment_of(costs)
        # Best (nothing is better by the least unit), and not the only one.
        total = sum(row[c] for row, c in zip(costs, chosen, strict=True))
        if len(costs[0]) <= 7:
            best = _brute_force_assignments(costs)
            assert best[0][0] == total == best[1][0]
        assert _exchange_cycle(costs, chosen, Fraction(0))
        unit = min(abs(v) for row in costs for v in row if v) if any(map(any, costs)) else 1
        shifted = [
            [v if v is None or j == chosen[i] else v + unit / 100 for j, v in enumerate(row)]
            for i, row in enumerate(costs)
        ]
        assert not _exchange_cycle(shifted, chosen, Fraction(0))
        # Added in any order in double precision, no total is rounded.
        parts = [float(row[c]) for row, c in zip(costs, chosen, strict=True)]
        assert sum(parts) == sum(reversed(parts)) == total


def test_linear_sum_assignment_undefined_points():
    tagged = [p for p in functions._linear_sum_assignment_grid() if functions._assignment_tags(*p)]
    assert len(tagged) == 6
    for cost, columns, maximize in tagged:
        costs = functions._assignment_costs(cost, columns, maximize)
        assert costs is None or _brute_force_assignments(costs) == []


def test_boxcox_matches_its_series_and_powers():
    series = 0
    for y, lam in functions._boxcox_grid():
        if functions.BOXCOX.input_tags(y, lam):
            continue
        with mpmath.workdps(60):
            got = functions._mp_boxcox(mp(*y), mpmath.mpf(lam))
            for v, t in zip(mp(*y), got, strict=True):
                small = lam * mpmath.log(v)
                if abs(small) < 0.5:
                    # sum_k lambda^k (ln y)^(k + 1) / (k + 1)!
                    terms = [small**k / mpmath.factorial(k + 1) for k in range(60)]
                    assert close(t, mpmath.log(v) * mpmath.fsum(terms))
                    series += 1
                else:
                    with mpmath.workdps(420):
                        want = (mpmath.power(v, lam) - 1) / lam
                    assert close(t, want)
    assert series > 500
    # The logarithm is the limit, and y^1 - 1, 2 (sqrt(y) - 1) are exact.
    with mpmath.workdps(50):
        for lam, want in ((1, (3, 8)), (0.5, (2, 4))):
            got = functions._mp_boxcox(mp(4, 9), mpmath.mpf(lam))
            assert all(close(t, w) for t, w in zip(got, want, strict=True))


def test_boxcox_tolerance_covers_a_careful_double_evaluation():
    def careful(y, lam):
        small = lam * math.log(y)
        if abs(lam) < 1e-300:
            return math.log(y)
        return math.expm1(small) / lam if abs(small) < 1 else (y**lam - 1) / lam

    worst = plain = 0.0
    for p in _dataset("boxcox")[1]:
        if "tags" in p:
            continue
        lam = float(p["in"]["lmbda"][0])
        for y, t in zip(p["in"]["y"], p["mpmath"]["t"], strict=True):
            worst = max(worst, _relative_error(careful(y, lam), t))
            if abs(lam) > 1e-300:
                plain = max(plain, _relative_error(math.expm1(lam * math.log(y)) / lam, t))
    assert worst < 2.0**-50
    assert plain < 1e-13


def _kde_1d_points():
    grid = [*functions._gaussian_kde_grid(), *functions._gaussian_kde_offset_grid()]
    return [p for p in grid if p[2] != 0]


def test_gaussian_kde_matches_a_mixture_of_normal_densities():
    for x, _repeats, h, xq in _kde_1d_points():
        with mpmath.workdps(60):
            got = functions._mp_gaussian_kde(mp(*x), 1.0, mpmath.mpf(h), mp(*xq))
            for q, density in zip(mp(*xq), got, strict=True):
                terms = [mpmath.npdf(q, mpmath.mpf(v), mpmath.mpf(h)) for v in x]
                assert close(density, mpmath.fsum(terms) / len(x))


def test_gaussian_kde_has_mass_one_and_the_samples_mean():
    with mpmath.workdps(30):
        x, h = mp(0, 1, 10), mpmath.mpf(1)

        def density(q):
            return functions._mp_gaussian_kde(x, 1.0, h, [float(q)])[0]

        # The trapezoid rule on a smooth density that vanishes at both ends.
        places = [mpmath.mpf(i) / 4 for i in range(-60, 104)]
        values = [density(q) / 4 for q in places]
        assert close(mpmath.fsum(values), 1, 25)
        mean = mpmath.fsum(q * v for q, v in zip(places, values, strict=True))
        assert close(mean, mpmath.mpf(11) / 3, 25)
        # Written out in full, a repeated sample has the same density.
        assert close(
            functions._mp_gaussian_kde(x * 7, 1.0, h, [2.5])[0],
            functions._mp_gaussian_kde(x, 7.0, h, [2.5])[0],
        )


def test_knn_density_matches_volumes_and_a_double_evaluation():
    spec = functions.KNN_DENSITY
    worst, at_h, inside = 0.0, 0, 0
    assert len(spec.grid()) == 51
    for x, dim, h, q in spec.grid():
        d = int(dim)
        with mpmath.workdps(60):
            got = functions._mp_knn_density(mp(*x), mpmath.mpf(dim), mpmath.mpf(h), mp(*q))
        # Counted again in doubles, which hold every square exactly.
        rows = [x[i : i + d] for i in range(0, len(x), d)]
        squares = [sum((a - b) ** 2 for a, b in zip(row, q, strict=True)) for row in rows]
        near = sorted(s for s in squares if s <= h * h)
        at_h += near[-1] == h * h
        inside += len(near) < len(rows)
        # The length 2 r, the area pi r^2 or the volume 4 pi r^3 / 3 of the ball.
        with mpmath.workdps(60):
            r = mpmath.sqrt(mpmath.mpf(near[-1]))
            ball = {1: 2 * r, 2: mpmath.pi * r**2, 3: 4 * mpmath.pi * r**3 / 3}[d]
            assert close(got, len(near) / (len(rows) * ball)), (d, h, len(rows))
        r = math.sqrt(near[-1])
        double = len(near) / len(rows) * (math.gamma(d / 2 + 1) / (math.pi ** (d / 2) * r**d))
        worst = max(worst, _relative_error(double, to_f64(got)))
    assert at_h == 3 and inside == 26
    assert worst < 2e-15


def test_gaussian_kde_2d_matches_products_and_sums_to_one():
    for x, y, hx, hy, xq, yq in functions._gaussian_kde_2d_grid():
        with mpmath.workdps(60):
            args = (mp(*x), mp(*y), mpmath.mpf(hx), mpmath.mpf(hy), mp(*xq), mp(*yq))
            got = functions._mp_gaussian_kde_2d(*args)
            for a, b, density in zip(args[4], args[5], got, strict=True):
                terms = [
                    mpmath.npdf(a, u, args[2]) * mpmath.npdf(b, v, args[3])
                    for u, v in zip(args[0], args[1], strict=True)
                ]
                assert close(density, mpmath.fsum(terms) / len(x))
        # SciPy turns its kernel with the data: the coordinates have no correlation, and
        # one factor gives both bandwidths.
        fx, fy = [Fraction(v) for v in x], [Fraction(v) for v in y]
        n = len(fx)
        dx, dy = ([v - sum(f) / n for v in f] for f in (fx, fy))
        assert sum(a * b for a, b in zip(dx, dy, strict=True)) == 0
        ratio = sum(a * a for a in dx) / sum(b * b for b in dy)
        assert ratio == (Fraction(hx) / Fraction(hy)) ** 2


def _careful_density(squares, norm):
    return math.fsum(math.exp(-s / 2) for s in squares) / (len(squares) * norm)


def test_gaussian_kde_tolerance_covers_a_careful_double_evaluation():
    root = math.sqrt(2 * math.pi)
    for name, bound in (("gaussian_kde", 3e-14), ("gaussian_kde_offset", 3e-14)):
        for p in _dataset(name)[1]:
            if "tags" in p:
                continue
            x, h, xq = p["in"]["x"], p["in"]["h"][0], p["in"]["xq"]
            limit = functions.gaussian_kde_rounding_bound(tuple(x), 1.0, h, tuple(xq))
            assert limit < bound
            for q, r in zip(xq, p["mpmath"]["y"], strict=True):
                got = _careful_density([((q - v) / h) ** 2 for v in x], h * root)
                assert _relative_error(got, r) <= limit
    for p in _dataset("gaussian_kde_2d")[1]:
        x, y, xq, yq = (p["in"][k] for k in ("x", "y", "xq", "yq"))
        hx, hy = p["in"]["hx"][0], p["in"]["hy"][0]
        limit = functions.gaussian_kde_2d_rounding_bound(x, y, hx, hy, xq, yq)
        assert limit < 1.2e-14
        for a, b, r in zip(xq, yq, p["mpmath"]["density"], strict=True):
            squares = [((a - u) / hx) ** 2 + ((b - v) / hy) ** 2 for u, v in zip(x, y, strict=True)]
            got = _careful_density(squares, 2 * math.pi * hx * hy)
            assert _relative_error(got, r) <= limit


def _scipy_failures(name):
    """The points where SciPy fails the dataset's tolerance, and its worst error elsewhere."""
    head, points = _dataset(name)
    failing, worst = [], 0.0
    for p in points:
        if "tags" in p:
            continue
        error = 0.0
        for output in head["outputs"]:
            got, want = _numbers(p["scipy"][output]), _numbers(p["mpmath"][output])
            pairs = zip(got, want, strict=False)
            error = max(
                error,
                math.inf if len(got) != len(want) else 0.0,
                *(_relative_error(a, b) if math.isfinite(a) else math.inf for a, b in pairs),
            )
        if error > head["tolerance"]["rel"]:
            failing.append((error, p))
        else:
            worst = max(worst, error)
    return failing, worst


def test_part_109_scipy_columns_are_as_the_tolerance_reasons_say():
    counts = {
        "linear_sum_assignment": 5,
        "linear_sum_assignment_cost": 0,
        "boxcox": 0,
        "gaussian_kde": 6,
        "gaussian_kde_offset": 10,
        "gaussian_kde_2d": 0,
    }
    for name, count in counts.items():
        failing, worst = _scipy_failures(name)
        assert len(failing) == count, name
        assert worst < 4e-14, name
        assert name.startswith("linear") or worst > 0


# --- radial kernels and rules for the bandwidth (part 130) --------------------------


def test_kernel_density_has_mass_one_and_the_closed_forms():
    pi = mpmath.pi
    # One value at 0: over the shells around it the density adds up to 1.
    with mpmath.workdps(20):
        shells = ((1, 2), (2, 2 * pi), (3, 4 * pi), (5, 8 * pi**2 / 3))
        for kernel, (d, shell) in itertools.product(range(5), shells):
            origin, rest = (0.0,) * d, (0,) * (d - 1)

            # The function takes the places as doubles, which costs 1e-16.
            def mass(r, kernel=kernel, d=d, shell=shell, origin=origin, rest=rest):
                density = functions._mp_kernel_density(origin, d, 2.0, kernel, (r, *rest))
                return shell * r ** (d - 1) * density

            nodes = [0, 1, 2] if kernel else [0, 2, 6, 12, 24]
            assert close(mpmath.quad(mass, nodes, maxdegree=4), 1, 13), (kernel, d)
    with mpmath.workdps(40):
        # The mean of the cosine over a line, a disc and a ball, by parts.
        for d, mean in ((1, 2 / pi), (2, 4 / pi - 8 / pi**2), (3, 6 / pi - 48 / pi**3)):
            assert close(functions._mp_kernel_mean("cosine", mpmath.mpf(d)), mean)
        # Products of normal densities.
        for x, dim, h, kernel, q in functions._kernel_density_grid():
            if kernel == 0:
                d = int(dim)
                places = [mp(*x[i : i + d]) for i in range(0, len(x), d)]
                terms = [
                    mpmath.fprod(mpmath.npdf(a, b, h) for a, b in zip(mp(*q), place, strict=True))
                    for place in places
                ]
                got = functions._mp_kernel_density(x, dim, h, kernel, q)
                assert close(got, mpmath.fsum(terms) / len(places))


def test_kernel_density_tolerance_covers_a_double_evaluation():
    means = {
        1.0: 2 / math.pi,
        2.0: 4 / math.pi - 8 / math.pi**2,
        3.0: 6 / math.pi - 48 / math.pi**3,
    }
    worst, edges = 0.0, 0
    for p in _dataset("kernel_density")[1]:
        x, q = p["in"]["x"], p["in"]["q"]
        dim, h, kernel = (p["in"][k][0] for k in ("dim", "h", "kernel"))
        d = int(dim)
        u = [math.dist(x[i : i + d], q) / h for i in range(0, len(x), d)]
        edges += 1.0 in u
        if kernel == 0:
            norm = (h * math.sqrt(2 * math.pi)) ** d
            got = math.fsum(math.exp(-v * v / 2) for v in u) / (len(u) * norm)
        else:
            profile, mean = {
                1: (lambda v: 1 - v * v, 2 / (d + 2)),
                2: (lambda v: 1.0, 1.0),
                3: (lambda v: 1 - v, 1 / (d + 1)),
                4: (lambda v: math.cos(math.pi / 2 * v), means.get(dim, 0.0)),
            }[int(kernel)]
            if mean == 0:
                continue
            ball = math.pi ** (d / 2) / math.gamma(d / 2 + 1) * mean
            got = math.fsum(profile(v) for v in u if v <= 1) / (len(u) * ball * h**d)
        worst = max(worst, _relative_error(got, p["mpmath"]["y"][0]))
    assert worst < 2e-15
    assert edges == 15


def test_bandwidth_rules_match_the_definitions():
    rules = functions._mp_bandwidth_rules
    with mpmath.workdps(40):
        # 0, 1, .., 4: s^2 = 5/2 and an IQR of 2; s is the larger one.
        root = mpmath.mpf(5) ** mpmath.mpf("-0.2")
        got = rules(tuple(float(i) for i in range(5)))
        assert close(got[0], mpmath.mpf("0.9") * 2 / mpmath.mpf("1.34") * root)
        assert close(got[1], mpmath.mpf("1.059") * mpmath.sqrt(mpmath.mpf("2.5")) * root)
        # Two values: s = 1 / sqrt(2) and an IQR of 1/2, which is the smaller one.
        got = rules((3.0, 4.0))
        assert close(
            got[0], mpmath.mpf("0.9") / mpmath.mpf("2.68") * mpmath.mpf(2) ** mpmath.mpf("-0.2")
        )
        assert rules((5.0,) * 6) == (0, 0)
        # Between 1 and 1 the IQR is 0.
        got = rules((0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 3.0))
        assert close(got[0] / got[1], mpmath.mpf("0.9") / mpmath.mpf("1.059"))


def test_bandwidth_rules_tolerance_covers_a_careful_double_evaluation():
    worst = 0.0
    for p in _dataset("bandwidth_rules")[1]:
        x, want = sorted(p["in"]["x"]), p["mpmath"]
        n = len(x)
        size = math.frexp(x[-1] - x[0])[1]
        y = [math.ldexp(v - x[0], -size) for v in x]
        mean = math.fsum(y) / n
        sigma = math.sqrt(math.fsum((v - mean) ** 2 for v in y) / (n - 1))
        middle = np.quantile(y, 0.75) - np.quantile(y, 0.25)
        spread = min(sigma, middle / 1.34) if middle > 0 else sigma
        for got, r in ((0.9 * spread, want["silverman"]), (1.059 * sigma, want["scott"])):
            got = math.ldexp(got * n**-0.2, size)
            worst = max(worst, _relative_error(got, r[0]) if r[0] else abs(got))
    assert worst < 2e-15


def test_kruskal_and_friedman_match_their_textbook_forms():
    # Without ties: 12 / (N (N + 1)) sum R_j^2 / n_j - 3 (N + 1).
    x, sizes = (1.0, 4.0, 2.0, 3.0, 6.0, 7.0, 5.0), (3.0, 4.0)
    assert (
        functions._kruskal_statistic(x, sizes)
        == Fraction(12, 56) * (Fraction(49, 3) + Fraction(441, 4)) - 24
    )
    # With ties, that divided by 1 - sum (t^3 - t) / (N^3 - N): ranks 1.5, 1.5, 4 | 4, 4, 6.
    x, sizes = (1.0, 1.0, 2.0, 2.0, 2.0, 3.0), (3.0, 3.0)
    plain = Fraction(12, 42) * (Fraction(49, 3) + Fraction(196, 3)) - 21
    assert functions._kruskal_statistic(x, sizes) == plain / (1 - Fraction(30, 210))
    # Friedman: 12 / (n k (k + 1)) sum R_j^2 - 3 n (k + 1) for the ranks 1 2 3 | 2 1 3 | 1 3 2 | 1 2 3.
    rows = ((1, 2, 3), (20, 10, 30), (0.1, 0.3, 0.2), (-3, -2, -1))
    x = tuple(float(v) for column in zip(*rows, strict=True) for v in column)
    want = Fraction(12, 48) * (25 + 64 + 121) - 48
    assert functions._friedman_statistic(x, 3.0) == want
    # Ties in one row: ranks 1.5 1.5 3 in place of 1 2 3, and the correction 1 - 6 / (n k (k^2 - 1)).
    x = tuple(-2.0 if v == -3 else v for v in x)
    want = (Fraction(12, 48) * (Fraction(121, 4) + Fraction(225, 4) + 121) - 48) / (
        1 - Fraction(6, 96)
    )
    assert functions._friedman_statistic(x, 3.0) == want


def test_kruskal_of_two_groups_is_the_square_of_mann_whitney():
    # H = z^2 for the normal approximation of U without the continuity correction (Kruskal and Wallis 1952).
    checked = 0
    for x, sizes in functions._kruskal_grid():
        if len(sizes) == 2:
            a, b = functions._anova_groups(x, sizes)
            with mpmath.workdps(40):
                _, p = functions._mp_mannwhitneyu(a, b, 3.0, 0.0)
                got = functions._mp_kruskal(x, sizes)[1]
                assert close(got, p, 35), sizes
            checked += 1
    assert checked == 12


def test_rank_test_bounds_are_as_the_tolerance_reasons_say():
    for spec, df, groups, bound in (
        (functions.KRUSKAL, lambda a: len(a) - 1, len, 6.7e-14),
        (functions.FRIEDMANCHISQUARE, lambda a: a - 1, lambda a: a, 4.7e-14),
    ):
        worst = 0.0
        for x, sizes in _untagged(spec):
            h = float(spec.mpmath_fn(x, sizes)[0])
            worst = max(
                worst, functions.chi2_test_rounding_bound(h, float(df(sizes)), groups(sizes))
            )
        assert 0.97 * bound < worst < bound, spec.name


def test_kurtosistest_matches_scipy_and_its_definition():
    for (x,) in functions._normaltest_grid()[:20]:
        z = functions._mp_kurtosistest_z(mp(*x))
        assert _relative_error(float(functions.st.kurtosistest(x).statistic), float(z)) < 2e-12
    # A by its definition: the inverse chi-squared variable with A degrees of freedom has the skewness g of b2,
    # 4 sqrt(2 (A - 4)) / (A - 6).
    with mpmath.workdps(40):
        for n in (20, 100):
            n = mpmath.mpf(n)
            g = 6 * (n**2 - 5 * n + 2) / ((n + 7) * (n + 9))
            g *= mpmath.sqrt(6 * (n + 3) * (n + 5) / (n * (n - 2) * (n - 3)))
            a = 6 + 8 / g * (2 / g + mpmath.sqrt(1 + 4 / g**2))
            assert close(4 * mpmath.sqrt(2 * (a - 4)) / (a - 6), g)


def _double_normaltest(x):
    n = len(x)
    e = math.frexp(max(x) - min(x))[1]
    y = [math.ldexp(v - x[0], -e) for v in x]
    mean = math.fsum(y) / n
    d = [v - mean for v in y]
    m2, m3, m4 = (math.fsum(v**k for v in d) / n for k in (2, 3, 4))
    g1, b2 = m3 / m2**1.5, m4 / m2**2
    y = g1 * math.sqrt((n + 1) * (n + 3) / (6 * (n - 2)))
    beta2 = 3 * (n * n + 27 * n - 70) * (n + 1) * (n + 3)
    beta2 /= (n - 2) * (n + 5) * (n + 7) * (n + 9)
    w2 = math.sqrt(2 * (beta2 - 1)) - 1
    z1 = math.asinh(y / math.sqrt(2 / (w2 - 1))) / math.sqrt(0.5 * math.log(w2))
    variance = 24 * n * (n - 2) * (n - 3) / ((n + 1) ** 2 * (n + 3) * (n + 5))
    u = (b2 - 3 * (n - 1) / (n + 1)) / math.sqrt(variance)
    g = 6 * (n * n - 5 * n + 2) / ((n + 7) * (n + 9))
    g *= math.sqrt(6 * (n + 3) * (n + 5) / (n * (n - 2) * (n - 3)))
    a = 6 + 8 / g * (2 / g + math.sqrt(1 + 4 / g**2))
    ratio = (1 - 2 / a) / (1 + u * math.sqrt(2 / (a - 4)))
    z2 = (1 - 2 / (9 * a) - np.cbrt(ratio)) / math.sqrt(2 / (9 * a))
    k2 = z1 * z1 + z2 * z2
    return k2, math.exp(-k2 / 2)


def _double_logrank(t1, e1, t2, e2):
    """In units of the smallest whole steps: the terms added with math.fsum."""
    difference, variance = [], []
    for t in sorted({v for v, e in zip(t1 + t2, e1 + e2, strict=True) if e}):
        r1, r2 = sum(v >= t for v in t1), sum(v >= t for v in t2)
        d1 = sum(v == t and e == 1 for v, e in zip(t1, e1, strict=True))
        d = d1 + sum(v == t and e == 1 for v, e in zip(t2, e2, strict=True))
        r = r1 + r2
        difference.append((d1 * r - d * r1) / r)
        if r > 1:
            variance.append(d * r1 * r2 * (r - d) / (r * r * (r - 1)))
    z2 = math.fsum(difference) ** 2 / math.fsum(variance)
    return z2, math.erfc(math.sqrt(z2 / 2))


def test_part_130_tolerances_cover_a_double_evaluation():
    for name, f, bound in (
        ("normaltest", _double_normaltest, 1e-12),
        ("logrank", _double_logrank, 1e-13),
    ):
        worst = 0.0
        for p in _dataset(name)[1]:
            if not p.get("tags"):
                got = f(*p["in"].values())
                want = [p["mpmath"][k][0] for k in ("statistic", "pvalue")]
                errors = (_relative_error(g, w) for g, w in zip(got, want, strict=True))
                worst = max(worst, *errors)
        assert bound / 20 < worst < bound, (name, worst)


def test_logrank_matches_a_small_example_by_hand():
    # Times 1, 3 (events) against 2 (event), 3 (censored): at 1, 1 of 4 at risk, 2 in group 1; at 2, 1 of 3, 1 in
    # group 1; at 3, 1 of 2, 1 in group 1. O - E = 2 - (1/2 + 1/3 + 1/2), V = 1/4 + 2/9 + 1/4.
    got = functions._logrank_statistic([1.0, 3.0], [1.0, 1.0], [2.0, 3.0], [1.0, 0.0])
    assert got == Fraction(2, 3) ** 2 / Fraction(13, 18)


def test_no_rank_test_exists_beside_nan():
    points = functions.RANK_TESTS_NAN.grid()
    assert len(points) == 18
    for x, y in points:
        assert functions.RANK_TESTS_NAN.input_tags(x, y) == ["pole"]
        for name in ("spearmanr", "kendalltau", "wilcoxon", "mannwhitneyu", "ks_2samp"):
            result = getattr(functions.st, name)(x, y)
            assert math.isnan(result.statistic) and math.isnan(result.pvalue), name


def test_part_130_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, count, bound in (
        ("kernel_density", 0, 7e-16),
        ("bandwidth_rules", 9, 3e-16),
        ("kruskal", 0, 9.1e-14),
        ("friedmanchisquare", 0, 2.3e-14),
        ("normaltest", 2, 2.4e-13),
        ("logrank", 0, 4.7e-14),
    ):
        failing, worst = _scipy_failures(name)
        assert (len(failing), worst < bound) == (count, True), name


# --- integrals of a function of one or two variables (part 104) --------------------


def _quad_points(spec):
    return [(p, *(mpmath.mpf(v) for v in p[1:])) for p in _untagged(spec)]


def _inside(a, b):
    """Three places inside the range from a to b, which may be infinite or reversed."""
    a, b = min(a, b), max(a, b)
    if math.isinf(a) and math.isinf(b):
        return [-0.7, 0.4, 2.3]
    if math.isinf(b):
        return [a + 0.2, a + 0.9, a + 3.1]
    if math.isinf(a):
        return [b - 3.1, b - 0.9, b - 0.2]
    return [a + (b - a) * t for t in (0.13, 0.47, 0.81)]


def test_quad_antiderivatives_have_the_integrand_as_derivative():
    seen = set()
    with mpmath.workdps(50):
        for spec in (functions.QUAD, functions.QUAD_INF):
            for point, p, q, a, b in _quad_points(spec):
                kind = point[0]
                for x in _inside(float(a), float(b)):
                    got = mpmath.diff(
                        lambda v, k=kind, p=p, q=q: functions._mp_antiderivative(k, p, q, v), x
                    )
                    want = functions._integrand_1d(*point[:3], x)
                    assert abs(got - want) <= 1e-12 * max(abs(want), 1e-3 / float(abs(p) or 1))
                seen.add(kind)
        assert seen == set(range(9))
        seen = set()
        for point, p, q, a, b, c, d in _quad_points(functions.DBLQUAD):
            kind = point[0]
            for x, y in itertools.product(
                _inside(float(a), float(b)), (v + 0.01 for v in _inside(float(c), float(d)))
            ):
                got = mpmath.diff(
                    lambda u, v, k=kind, p=p, q=q: functions._mp_mixed_antiderivative(
                        k, p, q, u, v
                    ),
                    (x, y),
                    (1, 1),
                )
                want = functions._integrand_2d(*point[:3], x, y)
                assert abs(got - want) <= 1e-11 * max(1, want)
            seen.add(kind)
        assert seen == set(range(7))


def test_quad_matches_numerical_integration_at_50_digits():
    # Independent of the closed forms, also across the jumps and kinks and at the ends.
    nodes = {}
    for spec in (functions.QUAD, functions.QUAD_INF):
        for point, p, q, a, b in _quad_points(spec):
            kind = functions._INTEGRANDS_1D[int(point[0])]
            f = {
                "power": lambda x, p=p: x**p,
                "log": mpmath.log,
                "exp": lambda x, p=p: mpmath.exp(p * x),
                "wave": lambda x, p=p: 1 + mpmath.cos(p * x),
                "lorentz": lambda x, p=p, q=q: p / (p**2 + (x - q) ** 2),
                "gauss": lambda x, p=p, q=q: mpmath.exp(-(((x - q) / p) ** 2)) / p,
                "kink": lambda x, q=q: abs(x - q),
                "step": lambda x, q=q: mpmath.mpf(x >= q),
                "circle": lambda x: mpmath.sqrt(1 - x * x),
            }[kind]
            low, high = min(a, b), max(a, b)
            cuts = {low, high}
            if kind in ("lorentz", "gauss"):
                cuts |= {q + s * p * mpmath.mpf(4) ** k for s in (-1, 1) for k in range(16)} | {q}
            elif kind in ("kink", "step"):
                cuts.add(q)
            elif kind == "wave":
                n = int(p * (high - low) / 6) + 1
                cuts |= {low + (high - low) * k / n for k in range(n)}
            elif kind == "power" and p < 0 and low > 0 or kind == "log" and low > 0:
                cuts |= {low * 4**k for k in range(8)}
            elif kind == "exp":
                cuts |= {s * mpmath.mpf(2) ** k / abs(p) for s in (-1, 1) for k in range(8)}
            cuts = sorted(c for c in cuts if low <= c <= high)
            with mpmath.workdps(30):
                # x^p near 0 with u = x^(p + 1), which leaves a constant.
                if kind == "power" and p < 0 and low == 0:
                    value = mpmath.quad(lambda u, p=p: 1 / (p + 1), [0, high ** (p + 1)])
                else:
                    value = mpmath.quad(f, cuts)
            exact = functions._mp_quad(point[0], p, q, a, b)
            assert abs(value * (1 if a <= b else -1) - exact) <= 1e-14 * abs(exact), point
            nodes[kind] = nodes.get(kind, 0) + 1
    assert sum(nodes.values()) == 97 + 24 and len(nodes) == 9


def _graded_panels(a, b, centre, smallest):
    """[a, b] in panels that halve towards `centre` down to the length `smallest`."""
    cuts = {a, b} | ({centre} if a < centre < b else set())
    step = max(b - a, 1.0)
    while step > smallest:
        cuts |= {c for c in (centre - step, centre + step) if a < c < b}
        step /= 2
    cuts = sorted(cuts)
    return list(itertools.pairwise(cuts))


def _gauss_legendre(panels):
    """Nodes and weights of a 24-point Gauss-Legendre rule on every panel."""
    import numpy as np

    x, w = np.polynomial.legendre.leggauss(24)
    return [
        (0.5 * (a + b) + 0.5 * (b - a) * t, 0.5 * (b - a) * u)
        for a, b in panels
        for t, u in zip(x.tolist(), w.tolist(), strict=True)
    ]


def test_quad_plain_double_evaluation_is_far_within_the_tolerance():
    # The evaluation in double precision that the tolerance's reason names: rounding does
    # not come near 1e-9, so only the method can.
    worst = 0.0
    for kind, p, q, a, b in _untagged(functions.QUAD):
        name = functions._INTEGRANDS_1D[int(kind)]
        low, high = min(a, b), max(a, b)
        if name == "circle":  # singular at both ends of [-1, 1]; even
            panels = [(1 - v, 1 - u) for u, v in _graded_panels(0.0, 1.0, 0.0, 1e-9)]
            total = math.fsum(w * math.sqrt(1 - x * x) for x, w in _gauss_legendre(panels))
            total *= 2 if low < 0 else 1
        else:
            centre = q if name in ("lorentz", "gauss", "kink", "step") else low
            smallest = p / 8 if name in ("lorentz", "gauss") else 1e-300 if low == 0 else 1e-6
            panels = _graded_panels(low, high, centre, smallest)
            if name == "wave":
                n = int(p * (high - low)) + 1
                h = (high - low) / n
                panels = [(low + i * h, low + (i + 1) * h) for i in range(n)]
            if name in ("exp", "gauss") and high - low > 5:
                n = 200
                h = (high - low) / n
                panels = [(low + i * h, low + (i + 1) * h) for i in range(n)]
            total = math.fsum(
                w * functions._integrand_1d(kind, p, q, x) for x, w in _gauss_legendre(panels)
            )
        with mpmath.workdps(50):
            exact = float(functions._mp_quad(kind, *mp(p, q, a, b)))
        assert abs(exact) >= 0.1
        error = _relative_error(math.copysign(1, b - a) * total, exact)
        worst = max(worst, error)
        assert error < 1e-12, (name, p, q, a, b)
    assert worst > 0


def test_dblquad_plain_double_evaluation_is_far_within_the_tolerance():
    # A second route to every double integral as well: a product rule on panels graded
    # towards the difficult place, with |x - y| split along its diagonal.
    for kind, p, q, a, b, c, d in _untagged(functions.DBLQUAD):
        name = functions._INTEGRANDS_2D[int(kind)]
        centre, smallest = {
            "gauss": (q, p / 4),
            "point": (0.0, p / 8),
            "power": (0.0, 1e-30 if min(p, q) < 0 else 1e-6 if (p % 1 or q % 1) else 0.5),
            "inverse": (0.0, p / 4),
        }.get(name, (0.0, 0.1))
        xs = _gauss_legendre(_graded_panels(a, b, centre, smallest))
        ys = _gauss_legendre(_graded_panels(c, d, centre, smallest))
        if name == "power":  # a product
            total = math.fsum(w * x**p for x, w in xs) * math.fsum(w * y**q for y, w in ys)
        else:
            total = math.fsum(
                u * w * functions._integrand_2d(kind, p, q, x, y)
                for x, u in xs
                for y, w in (
                    _gauss_legendre([(c, x), (x, d)] if x < d else [(c, d)])
                    if name == "kink"
                    else ys
                )
            )
        with mpmath.workdps(50):
            exact = float(functions._mp_dblquad(kind, *mp(p, q, a, b, c, d)))
        assert exact >= 0.1
        assert _relative_error(total, exact) < 1e-12, (name, p, q, a, b, c, d)


def test_quad_known_integrals():
    with mpmath.workdps(50):
        kind = functions._INTEGRANDS_1D.index
        assert functions._mp_quad(kind("step"), *mp(0, 0.5, 0, 1)) == 0.5
        assert functions._mp_quad(kind("kink"), *mp(0, 0, -1, 2)) == 2.5
        assert close(functions._mp_quad(kind("circle"), *mp(0, 0, -1, 1)), mpmath.pi / 2)
        gauss = functions._mp_quad(kind("gauss"), *mp(1, 0, -math.inf, math.inf))
        assert close(gauss, mpmath.sqrt(mpmath.pi))
        lorentz = functions._mp_quad(kind("lorentz"), *mp(10, 0, 0, math.inf))
        assert close(lorentz, mpmath.pi / 2)
        assert functions._mp_quad(kind("power"), *mp(-2, 0, 1, math.inf)) == 1
        assert functions._mp_quad(kind("exp"), *mp(1, 0, -math.inf, 0)) == 1
        kind = functions._INTEGRANDS_2D.index
        # One sixth of the solid angle around a cube's centre; Ei(1) - gamma as its series.
        cube = functions._mp_dblquad(kind("point"), *mp(1, 0, -1, 1, -1, 1))
        assert close(cube, 4 * mpmath.pi / 6)
        series = mpmath.nsum(lambda n: 1 / (n * mpmath.factorial(n)), [1, mpmath.inf])
        assert close(functions._mp_dblquad(kind("exp"), *mp(1, 0, 0, 1, 0, 1)), series)
        third = functions._mp_dblquad(kind("kink"), *mp(0, 0, 0, 1, 0, 1))
        assert close(third, mpmath.mpf(1) / 3)


def test_quad_line_matches_numerical_integration():
    cuts = [mpmath.mpf(k) / 2 for k in range(-20, 21)]
    with mpmath.workdps(40):
        for p, q, a, b in _untagged(functions.QUAD_LINE):
            low, high = min(a, b), max(a, b)
            value = mpmath.quad(
                lambda x, p=p, q=q: mpmath.exp(-x * x) * (1 + p * mpmath.sin(q * x) ** 2),
                [low, *(c for c in cuts if low < c < high), high],
            )
            exact = functions._mp_quad_line(*mp(p, q, a, b))
            assert abs(exact) >= 0.1
            assert abs(math.copysign(1, b - a) * value - exact) < 1e-30, (p, q, a, b)


def test_the_ripple_of_quad_line_is_invisible_at_whole_numbers():
    for p, q in ((1.0, math.pi), (-0.5, math.pi)):
        for x in range(-3, 4):
            assert abs(p * math.sin(q * x) ** 2) < 1e-30


def test_quad_log_matches_numerical_integration():
    import numpy as np

    with mpmath.workdps(40):
        for point in _untagged(functions.QUAD_LOG):
            p, q, a, b = mp(*point[1:])
            f = {
                "power": lambda x, p=p: x**p,
                "exp": lambda x, p=p: mpmath.exp(p * x),
                "lorentz": lambda x, p=p, q=q: p / (p**2 + (x - q) ** 2),
                "gauss": lambda x, p=p, q=q: mpmath.exp(-(((x - q) / p) ** 2)) / p,
            }[functions._INTEGRANDS_1D[int(point[0])]]
            # Panels that double from the place where f is largest, in units of its width there.
            top, unit = {
                "power": (b if p > 0 else a, 1 / max(abs(p), 1) if p > 0 or a else 1),
                "exp": (b if p > 0 else a, 1 / abs(p)),
            }.get(
                functions._INTEGRANDS_1D[int(point[0])],
                (max(q, a), min(p, 1 / (1 + 2 * abs(a))) if a > q else p),
            )
            cuts = {a, b, top} | {
                top + s * unit * mpmath.mpf(2) ** k for s in (-1, 1) for k in range(12)
            }
            cuts = sorted(c for c in cuts if a <= c <= b)
            value = mpmath.quad(f, cuts)
            exact = functions._mp_quad_log(*mp(*point))
            assert abs(exact) >= 0.1
            assert abs(mpmath.log(value) - exact) < 1e-14 * abs(exact), point
            # The integrand by its logarithm is the same function.
            for x in _inside(float(a), float(b)):
                got = float(functions._ln_integrand_1d(*point[:3], np.float64(x)))
                assert abs(got - float(mpmath.log(f(mpmath.mpf(x))))) <= 1e-13 * max(1, abs(got))


def test_quad_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing, worst in (
        ("quad", 1, 2.2e-14),
        ("quad_inf", 0, 1e-12),
        ("quad_line", 0, 1e-12),
        ("quad_log", 0, 6.3e-11),
        ("dblquad", 2, 1e-12),
    ):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        errors = sorted(_relative_error(p["scipy"]["y"][0], p["mpmath"]["y"][0]) for p in points)
        assert sum(e > head["tolerance"]["rel"] for e in errors) == failing
        assert errors[len(errors) - failing - 1] < worst
    assert functions.QUAD.tolerance == 10 * functions._QUAD_REQUEST


# --- the trapezoid and Simpson rules (part 105) ------------------------------------


def _repeated(y, repeats):
    return list(y) * int(repeats)


def _rule_weights(name, n):
    """The rule's weights for n samples, without dx."""
    if name == "trapezoid":
        return [Fraction(1, 2), *[Fraction(1)] * (n - 2), Fraction(1, 2)]
    assert n % 2 == 1
    inner = [Fraction(4 if i % 2 else 2, 3) for i in range(1, n - 1)]
    return [Fraction(1, 3), *inner, Fraction(1, 3)]


def _sampled_rules():
    return (
        ("trapezoid", functions.TRAPEZOID, functions._mp_trapezoid),
        ("simpson", functions.SIMPSON, functions._mp_simpson),
    )


def _function_rules():
    return (
        ("trapezoid", functions.TRAPEZOID_FUNCTION, functions._mp_trapezoid_function),
        ("simpson", functions.SIMPSON_FUNCTION, functions._mp_simpson_function),
    )


def test_sampled_rules_match_the_exact_integral_of_the_interpolant():
    # Independent of the weights: the area under the straight line through two samples, or
    # under the parabola through three (Newton's form), added up in exact fractions.
    for name, spec, rule in _sampled_rules():
        checked = 0
        for y, repeats, dx in spec.grid():
            if len(y) * repeats > 11_000:
                continue
            v = [Fraction(s) for s in _repeated(y, repeats)]
            area = Fraction(0)
            if name == "trapezoid":
                for left, right in itertools.pairwise(v):
                    area += left + (right - left) / 2
            else:
                for i in range(0, len(v) - 2, 2):
                    first, second = v[i + 1] - v[i], v[i + 2] - 2 * v[i + 1] + v[i]
                    # Integral over t from 0 to 2 of v_i + first t + second t (t - 1) / 2.
                    area += 2 * v[i] + 2 * first + second / 3
            with mpmath.workdps(60):
                got = rule(mp(*y), *mp(repeats, dx))
                assert close(got, functions._mp_fraction(area * Fraction(dx)))
            checked += 1
        assert checked >= 26


def test_long_sampled_rules_follow_from_shorter_ones():
    # The long samples of the grid, by joining pieces that share an end sample: pattern
    # after pattern the area grows by the same amount.
    for name, spec, rule in _sampled_rules():
        step = 1 if name == "trapezoid" else 2
        for y, repeats, dx in spec.grid():
            if repeats == 1:
                continue
            with mpmath.workdps(60):
                one, two = (rule(mp(*y), mpmath.mpf(k), mpmath.mpf(dx)) for k in (1, 1 + step))
                want = one + (mpmath.mpf(repeats) - 1) / step * (two - one)
                assert close(rule(mp(*y), *mp(repeats, dx)), want)


def test_function_rules_match_their_weighted_sums():
    # Term by term with the rule's weights, also where the reference uses a closed form
    # (more than 1000 steps; checked with 10 to 1000 there).
    for name, spec, rule in _function_rules():
        closed = 0
        for point in spec.grid():
            kind, p, q, a, b, n = point
            args = mp(p, q, a, b)
            with mpmath.workdps(50):
                for steps in (n,) if n <= functions._RULE_DIRECT else (10, 100, 1000):
                    h = (args[3] - args[2]) / steps
                    weights = _rule_weights(name, int(steps) + 1)
                    want = h * mpmath.fsum(
                        functions._mp_fraction(w)
                        * functions._mp_integrand_1d(kind, args[0], args[1], args[2] + i * h)
                        for i, w in enumerate(weights)
                    )
                    if n <= functions._RULE_DIRECT:
                        assert close(rule(kind, *args, mpmath.mpf(n)), want)
                    else:
                        fine, coarse = (
                            functions._mp_trapezoid_closed(
                                kind, args[0], args[2], args[3], mpmath.mpf(m)
                            )
                            for m in (steps, steps / 2)
                        )
                        got = fine if name == "trapezoid" else (4 * fine - coarse) / 3
                        assert close(got, want, 35)
                        closed += 1
        assert closed == 27


def test_function_rules_approach_the_integral():
    # A second opinion on the long points: the rule's error against the integral's closed form
    # is the first term of the Euler-Maclaurin formula (DLMF 2.10.1; for Simpson's rule,
    # (4 T_n - T_(n/2)) / 3, the h^2 terms cancel and h^4 / 180 is left).
    for name, spec, rule in _function_rules():
        for kind, p, q, a, b, n in spec.grid():
            if n <= functions._RULE_DIRECT:
                continue
            args = mp(p, q, a, b)
            order = 2 if name == "trapezoid" else 4
            with mpmath.workdps(130):

                def f(x, kind=kind, args=args):
                    return functions._mp_integrand_1d(kind, args[0], args[1], x)

                h = (args[3] - args[2]) / mpmath.mpf(n)
                slope = mpmath.diff(f, args[3], order - 1) - mpmath.diff(f, args[2], order - 1)
                want = h**order * slope / (12 if order == 2 else 180)
                got = rule(kind, *args, mpmath.mpf(n)) - functions._mp_quad(kind, *args)
                assert abs(got - want) <= 1e-4 * abs(want), (name, kind, p, n)


def test_rule_rounding_bounds_match_the_tolerance_reasons():
    unit = 2.0**-53
    for (name, spec, _), low, high in zip(
        _sampled_rules(), (7.5e-15, 5.2e-15), (7.7e-15, 5.3e-15), strict=True
    ):
        worst = 0.0
        for y, repeats, _dx in spec.grid():
            if max(map(abs, y)) == 0:
                continue
            n = len(y) * int(repeats)
            weights = _rule_weights(name, n) if repeats == 1 else [Fraction(1)] * n
            if repeats == 1:
                terms = [w * Fraction(v) for w, v in zip(weights, y, strict=True)]
                cond = float(sum(map(abs, terms)) / abs(sum(terms)))
            else:
                assert min(y) >= 0  # nothing cancels
                cond = 1.0
            worst = max(worst, (cond * (math.log2(n) + 4) + 3) * unit)
        assert low < worst < high < spec.tolerance
    for (name, spec, _), low, high in zip(
        _function_rules(), (2.2e-14, 2.2e-14), (2.3e-14, 2.3e-14), strict=True
    ):
        worst = 0.0
        for kind, p, q, a, b, n in spec.grid():
            if n > 100:
                continue
            args, h = mp(p, q, a, b), (mpmath.mpf(b) - a) / n
            size = nodes = mpmath.mpf(0)
            for i, w in enumerate(_rule_weights(name, int(n) + 1)):
                x = args[2] + i * h

                def f(x, kind=kind, args=args):
                    return functions._mp_integrand_1d(kind, args[0], args[1], x)

                size += float(w) * abs(f(x))
                if 0 < i < n:  # both ends are exact
                    nodes += float(w) * abs(mpmath.diff(f, x)) * 3 * max(abs(a), abs(b))
            worst = max(worst, float(math.log2(n) + 7 + nodes / size) * unit)
        assert low < worst < high < spec.tolerance


def test_a_careful_double_evaluation_meets_the_rule_tolerances():
    for name, spec, rule in _sampled_rules():
        for y, repeats, dx in spec.grid():
            if spec.input_tags(y, repeats, dx) or max(y) * dx > 1e308:
                continue
            with mpmath.workdps(50):
                exact = to_f64(rule(mp(*y), *mp(repeats, dx)))
            v = _repeated(y, repeats)
            scale = 2.0**-60 if max(y) > 1e300 else 1.0  # so that the sum does not overflow
            v = [s * scale for s in v]
            if name == "trapezoid":
                total = math.fsum(v) - (v[0] + v[-1]) / 2
            else:
                total = (4 * math.fsum(v[1::2]) + 2 * math.fsum(v[2:-1:2]) + v[0] + v[-1]) / 3
            assert _relative_error(total * dx / scale, exact) < 0.1 * spec.tolerance
    for name, spec, rule in _function_rules():
        for point in spec.grid():
            with mpmath.workdps(50):
                exact = to_f64(rule(point[0], *mp(*point[1:])))
            v, h = functions._function_samples(*point)
            if name == "trapezoid":
                total = math.fsum(v) - (v[0] + v[-1]) / 2
            else:
                total = (4 * math.fsum(v[1::2]) + 2 * math.fsum(v[2:-1:2]) + v[0] + v[-1]) / 3
            assert _relative_error(total * h, exact) < 0.1 * spec.tolerance


def test_rule_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing, worst in (
        ("trapezoid", 1, 3.9e-16),
        ("simpson", 1, 3.9e-16),
        ("trapezoid_function", 0, 4.5e-16),
        ("simpson_function", 0, 3.6e-16),
    ):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        errors = sorted(
            _relative_error(float(p["scipy"]["y"][0]), p["mpmath"]["y"][0])
            for p in points
            if not p.get("tags")
        )
        assert sum(e > head["tolerance"]["rel"] for e in errors) == failing
        assert 0.9 * worst < errors[len(errors) - failing - 1] < worst


# --- interpolation (part 106) -------------------------------------------------------


def _dense_solve(rows, rhs):
    """Gaussian elimination with row exchanges in exact fractions."""
    a = [[Fraction(v) for v in r] + [Fraction(b)] for r, b in zip(rows, rhs, strict=True)]
    n = len(a)
    for k in range(n):
        pivot = next(i for i in range(k, n) if a[i][k] != 0)
        a[k], a[pivot] = a[pivot], a[k]
        for i in range(k + 1, n):
            if a[i][k] != 0:
                w = a[i][k] / a[k][k]
                a[i] = [u - w * v if v else u for u, v in zip(a[i], a[k], strict=True)]
    out = [Fraction(0)] * n
    for k in reversed(range(n)):
        rest = sum(a[k][j] * out[j] for j in range(k + 1, n) if a[k][j])
        out[k] = (a[k][-1] - rest) / a[k][k]
    return out


class _TruncatedPowers:
    """A spline as sum a_k q^k + sum b_j (q - t_j)_+^degree, in units of the data's range from
    the first data point: no slopes, no pieces, so independent of the reference's route."""

    def __init__(self, x, y, degree, ends=None):
        x, y = [Fraction(v) for v in x], [Fraction(v) for v in y]
        self.start, self.range, self.degree = x[0], x[-1] - x[0], degree
        t = [(v - x[0]) / self.range for v in x]
        n = len(x)
        rhs = list(y)
        extra = []  # conditions besides the values: (point, order, value) or the periodic pair
        if degree == 2:
            self.breaks = [(a + b) / 2 for a, b in itertools.pairwise(t)][1:-1]
        elif ends is None or ends[0] == functions._PERIODIC:
            self.breaks = t[1:-1]
            extra = ["slope", "curvature"]
        else:
            left, left_value, right, right_value = ends
            self.breaks = t[1:-1]
            if left == functions._KNOT:
                self.breaks = self.breaks[1:]
            else:
                extra.append((t[0], int(left), Fraction(left_value) * self.range ** int(left)))
            if right == functions._KNOT:
                self.breaks = self.breaks[:-1]
            else:
                extra.append((t[-1], int(right), Fraction(right_value) * self.range ** int(right)))
        # Two or three points: a line or a parabola, SciPy's convention for not-a-knot.
        self.top = min(degree, n - 1 + len(extra))
        rows = [self._row(q, 0) for q in t]
        for e in extra:
            if isinstance(e, str):
                order = 1 if e == "slope" else 2
                first, last = self._row(t[0], order), self._row(t[-1], order)
                rows.append([b - a for a, b in zip(first, last, strict=True)])
                rhs.append(0)
            else:
                rows.append(self._row(e[0], e[1]))
                rhs.append(e[2])
        self.coefficients = _dense_solve(rows, rhs)

    def _row(self, q, order):
        """The basis functions' derivatives of the order at q (order -1: integrals from 0)."""

        def power(u, k):
            if order < 0:
                return u ** (k + 1) / (k + 1)
            return math.perm(k, order) * u ** (k - order) if k >= order else Fraction(0)

        return [power(q, k) for k in range(self.top + 1)] + [
            power(q - b, self.degree) if q > b else Fraction(0) for b in self.breaks
        ]

    def __call__(self, q, order=0):
        q = (Fraction(q) - self.start) / self.range
        row = self._row(q, order)
        value = sum(c * v for c, v in zip(self.coefficients, row, strict=True))
        return value / self.range**order


@functools.cache
def _truncated_powers(x, y, degree, ends=None):
    """The same curves come back in several datasets."""
    return _TruncatedPowers(x, y, degree, ends)


def _same_value(got, want: Fraction) -> bool:
    want = functions._mp_fraction(want)
    return got == want or close(got, want, 45)


def test_cubic_splines_match_the_truncated_power_basis():
    kinds = set()
    with mpmath.workdps(60):
        for spec in (functions.CUBIC_SPLINE, functions.CUBIC_SPLINE_EXTRAPOLATE):
            for x, y, *ends, xq in spec.grid():
                spline = _truncated_powers(x, y, 3, tuple(ends))
                points = xq
                if ends[0] == functions._PERIODIC:
                    start, period = Fraction(x[0]), Fraction(x[-1]) - Fraction(x[0])
                    points = [Fraction(q) for q in xq]
                    while min(points) < start or max(points) > start + period:
                        points = [
                            q + period if q < start else q - period if q > start + period else q
                            for q in points
                        ]
                got = functions._mp_cubic_spline(mp(*x), mp(*y), *ends, mp(*xq))
                for g, q in zip(got, points, strict=True):
                    assert _same_value(g, spline(q)), (x, ends, q)
                kinds.add((ends[0], ends[2], min(len(x), 5)))
    assert len({k[:2] for k in kinds}) == 7
    assert {2, 3, 4} <= {k[2] for k in kinds}


def test_cubic_spline_derivatives_and_integrals_match_the_truncated_power_basis():
    with mpmath.workdps(60):
        for x, y, *ends, xq, nu in functions.CUBIC_SPLINE_DERIVATIVE.grid():
            spline = _truncated_powers(x, y, 3, tuple(ends))
            got = functions._mp_cubic_spline(mp(*x), mp(*y), *ends, mp(*xq), nu)
            for g, q in zip(got, xq, strict=True):
                assert _same_value(g, spline(q, int(nu))), (x, ends, q, nu)
        for x, y, *ends, a, b in functions.CUBIC_SPLINE_INTEGRAL.grid():
            spline = _truncated_powers(x, y, 3, tuple(ends))
            got = functions._mp_cubic_spline_integral(mp(*x), mp(*y), *ends, mp(*a), mp(*b))
            for g, lo, hi in zip(got, a, b, strict=True):
                assert _same_value(g, spline(hi, -1) - spline(lo, -1)), (x, ends, lo, hi)


def _pchip_by_newton(x, y, q):
    """The slopes in the form of Fritsch and Butland's paper, S0 S1 / (alpha S1 + (1 - alpha)
    S0) with alpha = (1 + h1 / (h0 + h1)) / 3; at the ends the slope of the parabola through
    three points, limited; then Newton's form through both ends of the interval, each taken
    twice (divided differences)."""
    x, y, q = [Fraction(v) for v in x], [Fraction(v) for v in y], Fraction(q)
    s = [(d - c) / (b - a) for (a, b), (c, d) in zip(itertools.pairwise(x), itertools.pairwise(y))]

    def end(i, j, k):
        # The derivative at x_i of the parabola through points i, j, k.
        near, other = (y[j] - y[i]) / (x[j] - x[i]), (y[k] - y[j]) / (x[k] - x[j])
        slope = near + (other - near) / (x[k] - x[i]) * (x[i] - x[j])
        if slope * near <= 0:
            return Fraction(0)
        if near * other <= 0 and abs(slope) > 3 * abs(near):
            return 3 * near
        return slope

    if len(x) == 2:
        d = [s[0], s[0]]
    else:
        d = [end(0, 1, 2)]
        for i in range(1, len(x) - 1):
            h0, h1, s0, s1 = x[i] - x[i - 1], x[i + 1] - x[i], s[i - 1], s[i]
            alpha = (1 + h1 / (h0 + h1)) / 3
            d.append(s0 * s1 / (alpha * s1 + (1 - alpha) * s0) if s0 * s1 > 0 else Fraction(0))
        d.append(end(len(x) - 1, len(x) - 2, len(x) - 3))
    i = next((i for i in range(len(x) - 2) if q < x[i + 1]), len(x) - 2)
    h, u, v = x[i + 1] - x[i], q - x[i], q - x[i + 1]
    first = (s[i] - d[i]) / h
    second = ((d[i + 1] - s[i]) / h - first) / h
    return y[i] + u * d[i] + u * u * first + u * u * v * second


def test_pchip_matches_the_papers_slopes_and_newtons_form():
    with mpmath.workdps(60):
        for spec in (functions.PCHIP, functions.PCHIP_EXTRAPOLATE):
            for x, y, xq in spec.grid():
                for g, q in zip(functions._mp_pchip(mp(*x), mp(*y), mp(*xq)), xq, strict=True):
                    assert _same_value(g, _pchip_by_newton(x, y, q)), (x, y, q)


def test_pchip_slopes_limit_each_case():
    # Every branch of the end formula, and the flat and turning points inside.
    slopes = functions._pchip_slopes
    f = Fraction
    assert slopes([f(0), f(1), f(2)], [f(0), f(1), f(2)]) == [1, 1, 1]
    assert slopes([f(0), f(1), f(2)], [f(0), f(1), f(1)]) == [f(3, 2), 0, 0]  # one flat secant
    assert slopes([f(0), f(1), f(2)], [f(0), f(1), f(9)]) == [0, f(16, 9), f(23, 2)]
    assert slopes([f(0), f(1), f(2)], [f(0), f(1), f(-9)]) == [3, 0, f(-31, 2)]
    assert slopes([f(0), f(2)], [f(1), f(0)]) == [f(-1, 2), f(-1, 2)]


def _interp1d_by_definition(kind, x, y, q):
    x, y = zip(*sorted((Fraction(a), Fraction(b)) for a, b in zip(x, y, strict=True)), strict=True)
    q = Fraction(q)
    match kind:
        case "linear" | "slinear":
            i = max([i for i in range(len(x) - 1) if x[i] <= q], default=0)
            w = (q - x[i]) / (x[i + 1] - x[i])
            return (1 - w) * y[i] + w * y[i + 1]
        case "nearest":
            return y[min(range(len(x)), key=lambda i: (abs(x[i] - q), i))]
        case "nearest-up":
            return y[min(range(len(x)), key=lambda i: (abs(x[i] - q), -i))]
        case "zero" | "previous":
            return next((b for a, b in reversed(list(zip(x, y, strict=True))) if a <= q), y[0])
        case "next":
            return next((b for a, b in zip(x, y, strict=True) if a >= q), y[-1])
        case "quadratic":
            return _truncated_powers(x, y, 2)(q)
        case _:
            return _truncated_powers(x, y, 3, functions._END_CONDITIONS["not-a-knot"])(q)


def test_interp1d_matches_its_definitions():
    ties = 0
    with mpmath.workdps(60):
        for spec in (functions.INTERP1D, functions.INTERP1D_EXTRAPOLATE):
            for code, x, y, xq in spec.grid():
                kind = functions._INTERP1D_KINDS[int(code)]
                got = functions._mp_interp1d(code, mp(*x), mp(*y), mp(*xq))
                for g, q in zip(got, xq, strict=True):
                    assert _same_value(g, _interp1d_by_definition(kind, x, y, q)), (kind, x, q)
                if kind.startswith("nearest"):
                    s = sorted(Fraction(v) for v in x)
                    ties += sum(
                        (a + b) / 2 == Fraction(q) for q in xq for a, b in itertools.pairwise(s)
                    )
    assert ties >= 20  # halfway points, where nearest and nearest-up differ


def test_the_quadratic_spline_is_smooth_and_breaks_halfway():
    # The definition, checked on the reference itself: values and slopes agree on both sides
    # of every break, and the first and the last interval have none.
    x, y = ([Fraction(v) for v in part] for part in functions._CURVES["uneven8"])
    d = functions._spline_slopes(x, y, *(functions._KNOT, Fraction(0)) * 2, degree=2)
    tiny = Fraction(1, 10**30)
    curvature = []
    for i in range(len(x) - 1):
        mid = (x[i] + x[i + 1]) / 2
        for q in (mid, x[i + 1]):
            below, at, above = (
                functions._quadratic_terms(x, y, d, functions._piece(x, v), v)
                for v in (q - tiny, q, q + tiny)
            )
            assert abs((above - at) - (at - below)) < 1000 * tiny**2
        quarter = (x[i + 1] - x[i]) / 8
        bends = [
            sum(
                w * functions._quadratic_terms(x, y, d, i, c + s * quarter)
                for w, s in ((1, -1), (-2, 0), (1, 1))
            )
            for c in (mid - 2 * quarter, mid + 2 * quarter)
        ]
        curvature.append(bends[0] == bends[1])
    assert curvature == [True, *[False] * 5, True]


def _to_unit(values):
    """The values times a power of 2 that brings the largest near 1, and that power."""
    k = math.frexp(max(map(abs, values)))[1]
    return [math.ldexp(v, -k) for v in values], k


def _double_spline_errors(case, points, nu=0):
    """Errors, in units of the scale, of a plain double evaluation: the reference's formulas in
    double arithmetic, with x brought to size 1 by a power of 2."""
    x, y, *ends = case
    (x1, k), codes = _to_unit(x), (ends[0], ends[2])
    h, m = functions._secants(x1, y)
    values = [
        math.ldexp(v, k * int(c)) if v else 0.0 for v, c in zip(ends[1::2], codes, strict=True)
    ]
    a, b, c = functions._slope_system(h, codes[0], values[0], codes[1], values[1])
    rhs = [[float(sum(v * m[j] for j, v in r.items()) + e)] for r, e in zip(b, c, strict=True)]
    d = [v[0] for v in functions._solve_rows([{j: float(v) for j, v in r.items()} for r in a], rhs)]
    d = [*d, d[0]] if ends[0] == functions._PERIODIC else d
    with mpmath.workdps(50):
        exact = [to_f64(v) for v in functions._mp_cubic_spline(x, y, *ends, points, nu)]
    scale = functions._cubic_spline_scales(x, y, *ends, points, nu)["y"]
    q1 = [math.ldexp(q, -k) for q in points]
    if ends[0] == functions._PERIODIC:
        q1 = [x1[0] + (q - x1[0]) % (x1[-1] - x1[0]) for q in q1]
    for q, r, s in zip(q1, exact, scale, strict=True):
        i = functions._piece(x1, q)
        u, terms = q - x1[i], functions._cubic_terms(x1, y, d, i)
        value = sum(math.perm(j, nu) * terms[j] * u ** (j - nu) for j in range(nu, 4))
        yield abs(value * 2.0 ** (-k * nu) - r) / max(abs(r), s)


def test_a_plain_double_spline_stays_well_within_the_tolerance():
    for spec in (
        functions.CUBIC_SPLINE,
        functions.CUBIC_SPLINE_EXTRAPOLATE,
        functions.CUBIC_SPLINE_DERIVATIVE,
    ):
        worst = 0.0
        for x, y, left, left_value, right, right_value, xq, *nu in spec.grid():
            case = (x, y, left, left_value, right, right_value)
            worst = max(worst, *_double_spline_errors(case, xq, *map(int, nu)))
        assert 1e-17 < worst < 0.05 * spec.tolerance, (spec.name, worst)


def test_a_plain_double_pchip_and_quadratic_stay_well_within_the_tolerance():
    ends = functions._END_CONDITIONS["not-a-knot"]
    for spec in (functions.PCHIP, functions.PCHIP_EXTRAPOLATE):
        for x, y, xq in spec.grid():
            exact = [to_f64(v) for v in functions._mp_pchip(x, y, xq)]
            (x1, k), scale = _to_unit(x), functions._pchip_scales(x, y, xq)["y"]
            y1, down = _to_unit(y)
            d = [float(v) for v in functions._pchip_slopes(x1, y1)]
            for q, r, s in zip(xq, exact, scale, strict=True):
                i = functions._piece(x1, math.ldexp(q, -k))
                u, terms = math.ldexp(q, -k) - x1[i], functions._cubic_terms(x1, y1, d, i)
                value = math.ldexp(sum(t * u**j for j, t in enumerate(terms)), down)
                assert abs(value - r) < 0.05 * spec.tolerance * max(abs(r), s)
    for spec in (functions.INTERP1D, functions.INTERP1D_EXTRAPOLATE):
        for code, x, y, xq in spec.grid():
            if functions._INTERP1D_KINDS[int(code)] != "quadratic":
                continue
            exact = [to_f64(v) for v in functions._mp_interp1d(code, x, y, xq)]
            scale = functions._interp1d_scales(code, x, y, xq)["y"]
            pairs = sorted(zip(x, y, strict=True))
            (x1, k), y1 = _to_unit([v for v, _ in pairs]), [v for _, v in pairs]
            h, m = functions._secants(x1, y1)
            a, b, _ = functions._slope_system(h, *ends, degree=2)
            rhs = [[float(sum(v * m[j] for j, v in r.items()))] for r in b]
            rows = [{j: float(v) for j, v in r.items()} for r in a]
            d = [v[0] for v in functions._solve_rows(rows, rhs)]
            for q, r, s in zip(xq, exact, scale, strict=True):
                q1 = math.ldexp(q, -k)
                value = functions._quadratic_terms(x1, y1, d, functions._piece(x1, q1), q1)
                assert abs(value - r) < 0.05 * spec.tolerance * max(abs(r), s)


def _condition_sizes(x, y, left, left_value, right, right_value, degree=3):
    """How far relative errors of size 1 in the linear system for the slopes move them:
    |A^-1| (|A| |d| + |b|), Skeel's componentwise condition (Higham, Accuracy and Stability of
    Numerical Algorithms, 2nd ed., section 7.2)."""
    h, m = functions._secants(x, y)
    a, b, c = functions._slope_system(h, left, left_value, right, right_value, degree)
    d = functions._spline_slopes(x, y, left, left_value, right, right_value, degree)
    size = [
        sum(abs(v * d[j]) for j, v in ra.items())
        + sum(abs(v * m[j]) for j, v in rb.items())
        + abs(e)
        for ra, rb, e in zip(a, b, c, strict=True)
    ]
    n = len(a)
    unit = [[mpmath.mpf(i == j) for j in range(n)] for i in range(n)]
    rows = [{j: functions._mp_fraction(Fraction(v)) for j, v in r.items()} for r in a]
    inverse = functions._solve_rows(rows, unit)
    out = [
        mpmath.fsum(abs(v) * functions._mp_fraction(s) for v, s in zip(r, size, strict=True))
        for r in inverse
    ]
    return [*out, out[0]] if left == functions._PERIODIC else out


def test_the_condition_of_the_slopes_is_as_the_tolerance_reasons_say():
    # The scale with the moved slopes in place of the slopes, against the scale itself.
    knots = (functions._KNOT, Fraction(0)) * 2
    f = functions
    seen = {}
    with mpmath.workdps(40):
        for spec in (f.CUBIC_SPLINE, f.CUBIC_SPLINE_EXTRAPOLATE, f.CUBIC_SPLINE_DERIVATIVE):
            for x, y, *ends, xq, nu in (
                p if spec is f.CUBIC_SPLINE_DERIVATIVE else (*p, 0.0) for p in spec.grid()
            ):
                scale = spec.scale_fn(x, y, *ends, xq, nu)["y"]
                (x, y, xq), exact = map(f._exact, (x, y, xq)), f._exact(ends)
                sizes = _condition_sizes(x, y, ends[0], exact[1], ends[2], exact[3])
                points, moved = f._spline_points(x, xq, ends[0])
                full = f._cubic_scales(x, y, sizes, points, int(nu), moved)
                worst = max(a / b if b else 0.0 for a, b in zip(full, scale, strict=True))
                seen[spec.name] = max(seen.get(spec.name, 0.0), worst)
        for x, y, *ends, a, b in f.CUBIC_SPLINE_INTEGRAL.grid():
            x, y, exact = f._exact(x), f._exact(y), f._exact(ends)
            sizes = _condition_sizes(x, y, ends[0], exact[1], ends[2], exact[3])
            plain = f._slope_sizes(f._spline_slopes(x, y, ends[0], exact[1], ends[2], exact[3]))
            for lo, hi in zip(f._exact(a), f._exact(b), strict=True):
                full, scale = (
                    mpmath.fsum(
                        f._cubic_primitive(f._cubic_terms(x, y, None, i, s), f._mp_fraction(v))
                        for i, _, v in f._integral_pieces(x, min(lo, hi), max(lo, hi))
                    )
                    for s in (sizes, plain)
                )
                name = f.CUBIC_SPLINE_INTEGRAL.name
                seen[name] = max(seen.get(name, 0.0), float(full / scale))
        for spec in (f.INTERP1D, f.INTERP1D_EXTRAPOLATE):
            for code, x, y, xq in spec.grid():
                kind = f._INTERP1D_KINDS[int(code)]
                if kind not in ("quadratic", "cubic"):
                    continue
                scale, xq = spec.scale_fn(code, x, y, xq)["y"], f._exact(xq)
                x, y = f._sorted_data(x, y)
                if kind == "cubic":
                    full = f._cubic_scales(x, y, _condition_sizes(x, y, *knots), xq)
                else:
                    sizes = _condition_sizes(x, y, *knots, degree=2)
                    full = [f._quadratic_terms(x, y, None, f._piece(x, q), q, sizes) for q in xq]
                worst = max(float(a / b) for a, b in zip(full, scale, strict=True))
                seen[spec.name] = max(seen.get(spec.name, 0.0), worst)
    for spec, stated, bound in (
        (f.CUBIC_SPLINE, 33, 3.7e-14),
        (f.CUBIC_SPLINE_EXTRAPOLATE, 33, 3.7e-14),
        (f.CUBIC_SPLINE_DERIVATIVE, 31, 3.5e-14),
        (f.CUBIC_SPLINE_INTEGRAL, 37, 4.2e-14),
        (f.INTERP1D, 33, 3.7e-14),
        (f.INTERP1D_EXTRAPOLATE, 33, 3.7e-14),
    ):
        # The scales are rounded up by at most 1%.
        assert 0.95 * stated < seen[spec.name] < 0.995 * stated, seen
        assert f"{stated} at most on this grid, so {bound:.1e}" in spec.tolerance_reason
        assert 10 * 2.0**-53 * stated < bound < spec.tolerance


def test_interpolation_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing, worst in (
        ("cubic_spline", 8, 1.9e-16),
        ("cubic_spline_extrapolate", 8, 1.7e-15),
        ("cubic_spline_derivative", 0, 1.7e-15),
        ("cubic_spline_integral", 12, 3.0e-16),
        ("pchip", 4, 1.5e-16),
        ("pchip_extrapolate", 4, 1.9e-16),
        ("interp1d", 0, 5.5e-16),
        ("interp1d_extrapolate", 3, 6.2e-14),
    ):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        errors = []
        for p in points:
            rows = zip(p["scipy"]["y"], p["mpmath"]["y"], p["scale"]["y"], strict=True)
            each = [0.0 if v == r else abs(float(v) - r) / max(abs(r), s) for v, r, s in rows]
            errors.append(math.inf if any(math.isnan(e) for e in each) else max(each))
        errors.sort()
        assert sum(e > head["tolerance"]["rel"] for e in errors) == failing, name
        assert 0.9 * worst < errors[len(errors) - failing - 1] < worst, name


# --- FITPACK's splines (part 107) ---------------------------------------------------


def _lsq_by_truncated_powers(x, columns, w, inner, k, xq):
    """The least-squares spline as sum a_j q^j + sum b_j (q - t_j)_+^k, in units of the data's
    range from the first data point: no B-splines and no pieces. Row exchanges, exact fractions."""
    x, w, inner, xq = ([Fraction(v) for v in part] for part in (x, w, inner, xq))
    start, width = x[0], x[-1] - x[0]

    def row(q):
        q = (q - start) / width
        knots = [(t - start) / width for t in inner]
        return [q**j for j in range(k + 1)] + [
            (q - t) ** k if q > t else Fraction(0) for t in knots
        ]

    a = [row(q) for q in x]
    n = len(a[0])
    normal = [
        [sum(v * v * r[i] * r[j] for r, v in zip(a, w, strict=True)) for j in range(n)]
        for i in range(n)
    ]
    out = []
    for y in columns:
        rhs = [
            sum(v * v * r[i] * Fraction(b) for r, v, b in zip(a, w, y, strict=True))
            for i in range(n)
        ]
        c = _dense_solve(normal, rhs)
        out += [sum(u * v for u, v in zip(c, row(q), strict=True)) for q in xq]
    return out


def _fit_problem(spec, point):
    """(x, columns, w, all knots, k, xq) of a point in exact fractions."""
    problem = functions._curve_problem if "s" in spec.inputs else functions._knots_problem
    return problem(*point)


_FITS = (
    functions.LSQ_SPLINE,
    functions.LSQ_SPLINE_EXTRAPOLATE,
    functions.UNIVARIATE_SPLINE,
    functions.UNIVARIATE_SPLINE_EXTRAPOLATE,
    functions.SPLPREP,
    functions.SPLPREP_KNOTS,
)


@pytest.mark.parametrize("spec", _FITS, ids=lambda s: s.name)
def test_fitted_splines_match_the_truncated_power_basis(spec):
    with mpmath.workdps(60):
        for point in spec.grid():
            x, columns, w, knots, k, xq = _fit_problem(spec, point)
            inner = knots[k + 1 : -k - 1]
            want = _lsq_by_truncated_powers(x, columns, w, inner, k, xq)
            for g, v in zip(spec.mpmath_fn(*point), want, strict=True):
                assert _same_value(g, v), (spec.name, point)


def test_interpolating_fits_use_fitpacks_knots_and_meet_the_data():
    seen = set()
    for x, y, w, k, s, xq in functions.UNIVARIATE_SPLINE.grid():
        knots = functions._curve_problem(x, y, w, k, s, xq)[3][int(k) : -int(k)]
        if 1e-100 < x[-1] - x[0] < 1e100:
            fitpack = functions.sp.UnivariateSpline(x, y, w=w, k=int(k), s=s).get_knots()
            assert [float(v) for v in knots] == list(fitpack), (x, k, s)
            seen.add((k, s))
        if s == 0:
            values = functions._mp_smoothing_spline(x, y, w, k, s, x)
            assert [to_f64(v) for v in values] == list(y)
    assert len(seen) == 10


def test_the_two_kinds_of_s_without_a_choice_of_knots():
    x, y, w = (0.0, 1.0, 2.0, 3.0, 4.0), (0.0, 1.0, 0.0, 1.0, 0.0), (1.0,) * 5
    fx, fy = functions._exact(x), [functions._exact(y)]
    line = Fraction(6, 5)  # the residual sum about the line y = 2/5
    assert functions._residual_sum(fx, fy, fx[1:2] * 5, functions._full_knots(fx, (), 1), 1) == line
    assert functions._smoothing_knots(fx, fy, fx[1:2] * 5, 1, line) == []
    assert functions._smoothing_knots(fx, fy, fx[1:2] * 5, 1, Fraction(0)) == [1, 2, 3]
    assert functions._smoothing_knots(fx, fy, fx[1:2] * 5, 2, Fraction(0)) == [
        Fraction(3, 2),
        Fraction(5, 2),
    ]
    with pytest.raises(ValueError, match="needs inner knots"):
        functions._smoothing_knots(fx, fy, fx[1:2] * 5, 1, line - Fraction(1, 10**20))
    with pytest.raises(ValueError, match="needs no inner knots"):
        functions._mp_smooth(x, y, w, 1.0, 0.61)
    assert functions._mp_smooth(x, y, w, 1.0, 0.59) == list(y)


def test_the_fit_scale_is_the_sum_over_unit_data():
    # Each g_i from its own fit; the largest difference of the neighbours; |y_1|.
    x, y, w, t, k, xq = functions.LSQ_SPLINE.grid()[2]
    size = functions.LSQ_SPLINE.scale_fn(x, y, w, t, k, xq)["y"]
    n = len(x)
    kernel = [
        functions._mp_knots_spline(x, [float(i == j) for j in range(n)], w, t, k, xq)
        for i in range(n)
    ]
    step = [max(abs(v - y[0]) for v in y[max(i - 1, 0) : i + 2]) for i in range(n)]
    for j, s in enumerate(size):
        want = abs(y[0]) + sum(abs(g[j]) * d for g, d in zip(kernel, step, strict=True))
        assert want <= s <= 1.02 * want


def _double_fit_basis(knots, k, q):
    """The B-splines' values at q in double arithmetic (de Boor's recurrence)."""
    n = len(knots) - k - 1
    i = max(j for j in range(k, n) if j == k or knots[j] <= q)
    values = [1.0]
    for d in range(1, k + 1):
        new = [0.0] * (d + 1)
        for r, b in enumerate(values):
            j = i - d + 1 + r
            c = b / (knots[j + d] - knots[j])
            new[r] += (knots[j + d] - q) * c
            new[r + 1] += (q - knots[j]) * c
        values = new
    out = functions.np.zeros(n)
    out[i - k : i + 1] = values
    return out


def _double_fit(x, columns, w, knots, k, xq):
    """Householder QR with the rows sorted by size and column exchanges (Cox and Higham, BIT 38,
    1998: for weights of different size), on the data moved by their first value."""
    from scipy import linalg  # after rsv_reference, which pins NumPy

    x, w, knots, xq = ([float(v) for v in part] for part in (x, w, knots, xq))
    a = functions.np.array([_double_fit_basis(knots, k, q) * v for q, v in zip(x, w, strict=True)])
    order = functions.np.argsort(-functions.np.abs(a).max(axis=1), kind="stable")
    q, r, columns_at = linalg.qr(a[order], mode="economic", pivoting=True)
    out = []
    for y in columns:
        moved = functions.np.array([float(v) - float(y[0]) for v in y]) * functions.np.array(w)
        c = functions.np.zeros(len(columns_at))
        c[columns_at] = linalg.solve_triangular(r, q.T @ moved[order])
        out += [_double_fit_basis(knots, k, v) @ c + float(y[0]) for v in xq]
    return out


def test_a_plain_double_fit_stays_well_within_the_tolerance():
    for spec in _FITS:
        worst = 0.0
        for point in spec.grid():
            exact = [to_f64(v) for v in spec.mpmath_fn(*point)]
            got = _double_fit(*_fit_problem(spec, point))
            rows = zip(got, exact, spec.scale_fn(*point)["y"], strict=True)
            worst = max(worst, *(abs(v - r) / max(abs(r), s) for v, r, s in rows))
        assert 1e-17 < worst < 2e-14, (spec.name, worst)
        assert "stays within 2e-14" in spec.tolerance_reason


def _fit_condition(x, columns, w, knots, k, xq):
    """How far relative errors of size 1 in every entry of the least-squares problem move the
    values, in units of the scale (Bjorck, BIT 31, 1991): |b| |G^-1| (|A|' W^2 |r| + |A' W^2| (|A|
    |c| + |y|)) + |b| |c| with G = A' W^2 A, the data moved by their first value."""
    mp_ = functions._mp_fraction
    basis = functions._SplineBasis(knots, k)
    exact = [basis.row(q) for q in x]
    rows = [{j: mp_(v) for j, v in r.items()} for r in exact]
    squares = [mp_(v * v) for v in w]
    n = basis.count
    unit = [[mpmath.mpf(i == j) for j in range(n)] for i in range(n)]
    inverse = functions._solve_rows(functions._normal_equations(rows, [mp_(v) for v in w]), unit)
    moved = [[v - y[0] for v in y] for y in columns]
    c = functions._fit_coefficients(exact, w, moved)
    scale = functions._fit_scales(x, moved, w, knots, k, xq)
    worst = 0.0
    for d, y in enumerate(moved):
        terms = [[mp_(v * c[j][d]) for j, v in r.items()] for r in exact]
        left = [abs(mp_(v) - mpmath.fsum(e)) for v, e in zip(y, terms, strict=True)]
        size = [abs(mp_(v)) + mpmath.fsum(map(abs, e)) for v, e in zip(y, terms, strict=True)]
        normal = [mpmath.mpf(0)] * n
        for r, v, e in zip(rows, squares, left, strict=True):
            for j, b in r.items():
                normal[j] += abs(b) * v * e
        for q, s in zip(xq, scale[d * len(xq) :], strict=False):
            b = {j: mp_(v) for j, v in basis.row(q).items()}
            z = [mpmath.fsum(v * inverse[j][i] for j, v in b.items()) for i in range(n)]
            total = mpmath.fsum(abs(u) * v for u, v in zip(z, normal, strict=True))
            total += mpmath.fsum(abs(v * mp_(c[j][d])) for j, v in b.items())
            for r, v, e in zip(rows, squares, size, strict=True):
                total += abs(mpmath.fsum(z[j] * a for j, a in r.items())) * v * e
            worst = max(worst, float(total / s) if s else 0.0)
    return worst


@pytest.mark.parametrize(
    ("spec", "stated", "bound"),
    list(zip(_FITS, (13.5, 6.5, 30.5, 13, 15, 7), (1.5e-14, 7.3e-15, 3.4e-14, 1.5e-14, 1.7e-14, 7.8e-15), strict=True)),
    ids=lambda v: getattr(v, "name", None),
)  # fmt: skip
def test_the_condition_of_the_fits_is_as_the_tolerance_reasons_say(spec, stated, bound):
    with mpmath.workdps(40):
        seen = max(_fit_condition(*_fit_problem(spec, p)) for p in spec.grid())
    assert 0.95 * stated < seen < 0.995 * stated, seen
    assert f"{stated} at most on this grid, so {bound:.1e}" in spec.tolerance_reason
    assert 10 * 2.0**-53 * stated < bound < spec.tolerance


def test_chord_points_have_scipys_default_parameters():
    _, u = functions.sp.splprep(functions._columns(functions._CHORD_POINTS, 8), k=3, s=0)
    assert list(u) == list(functions._CHORDS)


def _exact_smoothing_spline(x, columns, w, k, s, inner):
    """FITPACK's smoothing spline on given inner knots (Dierckx): the smallest sum of squared
    jumps of the k-th derivative at the knots with a residual sum of exactly s, by bisection in
    log p of jumps + p residuals. Returns the function and the residual sum reached."""
    x, w, inner = ([mpmath.mpf(v) for v in part] for part in (x, w, inner))
    knots = [x[0]] * (k + 1) + inner + [x[-1]] * (k + 1)
    basis = functions._SplineBasis(knots, k)
    rows = [basis.row(q) for q in x]
    data = functions._normal_equations(rows, w)

    def top(i):  # k! times the leading coefficients of the B-splines on the piece from t_i
        basis.row((knots[i] + knots[i + 1]) / 2)
        return {i - k + r: b[k] for r, b in enumerate(basis.pieces[i])}

    jumps = []
    for i in range(k + 1, k + 1 + len(inner)):
        after, before = top(i), top(i - 1)
        jumps.append({j: after.get(j, 0) - before.get(j, 0) for j in after | before})
    rough = functions._normal_equations(jumps, [mpmath.mpf(1)] * len(jumps))

    def solve(log_p):
        p = mpmath.exp(log_p)
        both = [
            {j: a.get(j, 0) + p * b.get(j, 0) for j in a | b}
            for a, b in zip(rough, data, strict=True)
        ]
        rhs = [[mpmath.mpf(0)] * len(columns) for _ in range(basis.count)]
        for i, (r, v) in enumerate(zip(rows, w, strict=True)):
            for j, b in r.items():
                for d, y in enumerate(columns):
                    rhs[j][d] += p * v * v * b * y[i]
        c = functions._solve_rows(both, rhs)

        def curve(q):
            row = basis.row(mpmath.mpf(q))
            return [mpmath.fsum(v * c[j][d] for j, v in row.items()) for d in range(len(columns))]

        left = mpmath.fsum(
            (v * (y[i] - e)) ** 2
            for i, (q, v) in enumerate(zip(x, w, strict=True))
            for y, e in zip(columns, curve(q), strict=True)
        )
        return curve, left

    low, high = mpmath.mpf(-40), mpmath.mpf(60)
    for _ in range(110):
        middle = (low + high) / 2
        low, high = (middle, high) if solve(middle)[1] > s else (low, middle)
    return solve(high)


def test_smoothing_splines_are_as_accurate_as_the_smooth_datasets_say():
    # The bound, exactly, at every data point of every grid point; then FITPACK's own smoothing
    # spline without its 0.1%, solved on SciPy's knots, for some of them.
    for spec in (functions.UNIVARIATE_SPLINE_SMOOTH, functions.SPLPREP_SMOOTH):
        for number, (x, points, w, k, s) in enumerate(spec.grid()):
            columns = functions._columns(points, len(x))
            most = max(
                Fraction(1001, 1000) * Fraction(s) / (Fraction(v) * Fraction(p)) ** 2
                for y in columns
                for v, p in zip(w, y, strict=True)
            )
            assert Fraction(998, 10**6 * 1000) < most < Fraction(1, 10**6)
            if number % 7:
                continue
            k = int(k)
            tck, _ = functions.sp.splprep(columns, w=w, u=x, k=k, s=s)
            inner = tck[0][k + 1 : -k - 1]
            assert len(inner) > 0
            with mpmath.workdps(30):
                curve, left = _exact_smoothing_spline(x, columns, w, k, s, inner)
                assert abs(left / s - 1) < 1e-20
                for i, q in enumerate(x):
                    for y, v in zip(columns, curve(q), strict=True):
                        assert abs(v / y[i] - 1) < spec.tolerance


def test_the_smoothing_spline_of_finding_103():
    x = [i / 2 for i in range(21)]
    y = [math.sin(v) for v in x]
    inner = functions.sp.UnivariateSpline(x, y, s=0.01).get_knots()[1:-1]
    assert list(inner) == [1.5, 2.5, 5.0, 7.5]
    with mpmath.workdps(30):
        curve, _ = _exact_smoothing_spline(x, [y], [1.0] * 21, 3, 0.01, inner)
        assert abs(curve(2.25)[0] - mpmath.mpf("0.7392126764716164")) < 1e-15


def test_fitted_spline_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing, worst in (
        ("lsq_spline", 1, 2.6e-14),
        ("lsq_spline_extrapolate", 3, 2.4e-14),
        ("univariate_spline", 0, 2.1e-15),
        ("univariate_spline_extrapolate", 1, 1.7e-15),
        ("univariate_spline_smooth", 0, 9e-4),
        ("splprep", 0, 1.9e-15),
        ("splprep_knots", 1, 6.4e-14),
        ("splprep_smooth", 0, 6e-4),
    ):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        errors = sorted(
            max(
                0.0 if v == r else abs(v - r) / max(abs(r), s)
                for v, r, s in zip(p["scipy"]["y"], p["mpmath"]["y"], p["scale"]["y"], strict=True)
            )
            for p in points
        )
        assert sum(e > head["tolerance"]["rel"] for e in errors) == failing, name
        assert 0.9 * worst < errors[len(errors) - failing - 1] < worst, name
        reason = head["tolerance"]["reason"]
        size = f"{worst:.2g}".replace("0.0009", "9e-4").replace("0.0006", "6e-4")
        if failing:
            assert f"SciPy fails {failing} point" in reason
            assert reason.endswith(f"its worst error elsewhere is {size}")
        else:
            assert reason.endswith(f"SciPy passes every point, with a worst error of {size}")


# --- interpolation (part 108): BPoly, CloughTocher2DInterpolator ---------------------


def _power_form(c):
    """Coefficients of t^0, t^1, ... of sum c_j binom(k, j) t^j (1 - t)^(k - j), by
    multiplying out."""
    k = len(c) - 1
    out = [Fraction(0)] * (k + 1)
    for j, v in enumerate(c):
        for r in range(k - j + 1):
            out[j + r] += v * math.comb(k, j) * math.comb(k - j, r) * (-1) ** r
    return out


def _power_value(terms, t, nu=0):
    """The derivative of order nu at t of sum a_m t^m; for nu = -1 the integral from 0."""
    if nu < 0:
        return sum(a * t ** (m + 1) / (m + 1) for m, a in enumerate(terms))
    return sum(math.perm(m, nu) * a * t ** (m - nu) for m, a in enumerate(terms) if m >= nu)


def test_bpoly_matches_de_casteljau_and_powers_of_t():
    with mpmath.workdps(60):
        for c, x, xq, nu in functions.BPOLY.grid():
            m, got = len(x) - 1, functions._mp_bpoly(mp(*c), mp(*x), mp(*xq), nu)
            for g, q in zip(got, xq, strict=True):
                i = next((i for i in range(m) if q < x[i + 1]), m - 1)
                start, h = Fraction(x[i]), Fraction(x[i + 1]) - Fraction(x[i])
                points = [Fraction(v) for v in c[i::m]]
                t = (Fraction(q) - start) / h
                assert _same_value(g, _power_value(_power_form(points), t, int(nu)) / h ** int(nu))
                if nu == 0:
                    while len(points) > 1:
                        points = [(1 - t) * a + t * b for a, b in itertools.pairwise(points)]
                    assert _same_value(g, points[0])


@functools.cache
def _hermite_powers(x, y, dy, ddy):
    """Per interval the coefficients in powers of t = (q - x_i) / h, solved from the conditions
    at both ends without Bernstein polynomials."""
    pieces = []
    given = [[Fraction(v) for v in part] for part in ((y, dy, ddy) if ddy else (y, dy))]
    x = [Fraction(v) for v in x]
    for i, h in enumerate(b - a for a, b in itertools.pairwise(x)):
        rows, rhs = [], []
        for end in (0, 1):
            for r, values in enumerate(given):
                rows.append(
                    [
                        math.perm(m, r) * Fraction(end) ** (m - r) if m >= r else Fraction(0)
                        for m in range(2 * len(given))
                    ]
                )
                rhs.append(values[i + end] * h**r)
        pieces.append(_dense_solve(rows, rhs))
    return x, pieces


def test_bpoly_from_derivatives_matches_the_solved_conditions():
    f = functions
    seen = set()
    with mpmath.workdps(60):
        for spec in (f.BPOLY_HERMITE, f.BPOLY_HERMITE_EXTRAPOLATE, f.BPOLY_HERMITE_DERIVATIVE):
            for x, y, dy, ddy, xq, *nu in spec.grid():
                seen.add((spec.name, bool(ddy), *nu))
                breaks, pieces = _hermite_powers(x, y, dy, ddy)
                order = int(nu[0]) if nu else 0
                got = f._mp_bpoly_hermite(*(mp(*v) for v in (x, y, dy, ddy, xq)), order)
                for g, q in zip(got, xq, strict=True):
                    i = next((i for i in range(len(x) - 2) if q < x[i + 1]), len(x) - 2)
                    h = breaks[i + 1] - breaks[i]
                    want = _power_value(pieces[i], (Fraction(q) - breaks[i]) / h, order) / h**order
                    assert _same_value(g, want), (x, bool(ddy), q, order)
        for x, y, dy, ddy, a, b in f.BPOLY_HERMITE_INTEGRAL.grid():
            breaks, pieces = _hermite_powers(x, y, dy, ddy)

            def from_start(q, breaks=breaks, pieces=pieces):
                q, total = Fraction(q), Fraction(0)
                for i, terms in enumerate(pieces):
                    h = breaks[i + 1] - breaks[i]
                    t = min(max((q - breaks[i]) / h, Fraction(0)), Fraction(1))
                    total += h * _power_value(terms, t, -1)
                return total

            got = f._mp_bpoly_hermite_integral(*(mp(*v) for v in (x, y, dy, ddy, a, b)))
            for g, lo, hi in zip(got, a, b, strict=True):
                assert _same_value(g, from_start(hi) - from_start(lo)), (x, lo, hi)
    assert len(seen) == 10


def _worst_error(spec, point, values):
    """The error of plain double values in units of the scale."""
    with mpmath.workdps(50):
        exact = [to_f64(v) for v in spec.mpmath_fn(*point)]
    scale = spec.scale_fn(*point)["y"]
    return max(
        abs(v - r) / max(abs(r), s) if v != r else 0.0
        for v, r, s in zip(values, exact, scale, strict=True)
    )


def _de_casteljau(c, t):
    while len(c) > 1:
        c = [(1 - t) * a + t * b for a, b in itertools.pairwise(c)]
    return c[0]


def test_plain_double_bernstein_and_power_forms_stay_well_within_the_tolerance():
    f = functions
    worst = {}
    for c, x, xq, nu in f.BPOLY.grid():
        values, m, nu = [], len(x) - 1, int(nu)
        for q in xq:
            i = f._piece(x, q)
            h, d = x[i + 1] - x[i], c[i::m]
            for r in range(nu):
                d = [(len(d) - 1) * (b - a) / h for a, b in itertools.pairwise(d)]
            values.append(_de_casteljau(list(d), (q - x[i]) / h))
        error = _worst_error(f.BPOLY, (c, x, xq, float(nu)), values)
        worst["bpoly"] = max(worst.get("bpoly", 0.0), error)
    for spec in (f.BPOLY_HERMITE, f.BPOLY_HERMITE_EXTRAPOLATE, f.BPOLY_HERMITE_DERIVATIVE):
        for point in spec.grid():
            x, y, dy, ddy, xq, *order = point
            nu, forms = int(order[0]) if order else 0, ([], [])
            for q in xq:
                i = f._piece(x, q)
                h, step = x[i + 1] - x[i], y[i + 1] - y[i]
                s, e, t = h * dy[i], h * dy[i + 1], (q - x[i]) / h
                if ddy:
                    u, v = h * ddy[i] * h, h * ddy[i + 1] * h
                    powers = [
                        y[i], s, u / 2,
                        10 * step - 6 * s - 4 * e - 1.5 * u + v / 2,
                        -15 * step + 8 * s + 7 * e + 1.5 * u - v,
                        6 * step - 3 * s - 3 * e - u / 2 + v / 2,
                    ]  # fmt: skip
                    net = [0.0, s / 5, 2 * s / 5 + u / 20]
                    net += [step - 2 * e / 5 + v / 20, step - e / 5, step]
                else:
                    powers = [y[i], s, 3 * step - 2 * s - e, s + e - 2 * step]
                    net = [0.0, s / 3, step - e / 3, step]
                forms[0].append(_power_value(powers, t, nu))
                for _ in range(nu):
                    net = [(len(net) - 1) * (b - a) for a, b in itertools.pairwise(net)]
                forms[1].append(_de_casteljau(net, t) + (y[i] if nu == 0 else 0.0))
                for form in forms:
                    for _ in range(nu):
                        form[-1] /= h
            for name, form in zip(("powers", "net"), forms, strict=True):
                worst[name] = max(worst.get(name, 0.0), _worst_error(spec, point, form))
    assert all(1e-17 < v < 0.1 * f.BPOLY.tolerance for v in worst.values()), worst


def _circle(p, q, r):
    """Centre and squared radius of the circle through three points."""
    (ax, ay), (bx, by), (cx, cy) = p, q, r
    twice = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    a, b, c = ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy
    x = (a * (by - cy) + b * (cy - ay) + c * (ay - by)) / twice
    y = (a * (cx - bx) + b * (ax - cx) + c * (bx - ax)) / twice
    return x, y, (ax - x) ** 2 + (ay - y) ** 2


def _hull_area(points):
    def chain(points):
        out = []
        for p in points:
            while len(out) > 1 and (out[-1][0] - out[-2][0]) * (p[1] - out[-2][1]) <= (
                out[-1][1] - out[-2][1]
            ) * (p[0] - out[-2][0]):
                out.pop()
            out.append(p)
        return out[:-1]

    points = sorted(points)
    hull = chain(points) + chain(points[::-1])
    return sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(hull, hull[1:] + hull[:1])) / 2


def _clouds():
    f = functions
    seen = {}
    for spec in (f.CLOUGH_TOCHER, f.CLOUGH_TOCHER_OFFSET):
        for px, py, *_ in spec.grid():
            seen[px, py] = None
    return list(seen)


def test_the_triangles_are_delaunays_and_the_only_ones():
    lattices = 0
    for px, py in _clouds():
        points = [(Fraction(a), Fraction(b)) for a, b in zip(px, py, strict=True)]
        triangles = functions._delaunay(*zip(*points, strict=True))
        area = Fraction(0)
        lattice = (px, py) == functions._LATTICE
        lattices += lattice
        for t in triangles:
            a, b, c = (points[k] for k in t)
            twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            assert twice > 0
            area += twice / 2
            x, y, r2 = _circle(a, b, c)
            for k, p in enumerate(points):
                d2 = (p[0] - x) ** 2 + (p[1] - y) ** 2
                assert k in t or d2 > r2 or (lattice and d2 == r2)
        # Circles without points inside and no gaps or overlaps: a Delaunay triangulation.
        assert area == _hull_area(points)
    assert lattices == 1


def _bending_energy(px, py, z, gradients, edges):
    """The integral of w''^2 along every edge, w the cubic with the given end values and end
    slopes; w'' is linear, so Simpson's rule is exact."""
    total = mpmath.mpf(0)
    for i, j in edges:
        e = (px[j] - px[i], py[j] - py[i])
        length = mpmath.hypot(*e)
        s, t = ((g[0] * e[0] + g[1] * e[1]) / length for g in (gradients[i], gradients[j]))
        rise = (z[j] - z[i]) / length
        first, last = (6 * rise - 4 * s - 2 * t) / length, (2 * s + 4 * t - 6 * rise) / length
        total += length / 6 * (first**2 + (first + last) ** 2 + last**2)
    return total


def test_the_gradients_minimise_the_bending_energy():
    f = functions
    with mpmath.workdps(60):
        for name in ("three", "five", "eight", "uneven", "flat"):
            px, py = f._CLOUDS[name]
            z = f._uneven_heights(len(px))
            triangles = f._delaunay(f._exact(px), f._exact(py))
            edges = {frozenset(e) for t in triangles for e in itertools.combinations(t, 2)}
            edges = [tuple(e) for e in edges]
            g = f._curvature_gradients(f._exact(px), f._exact(py), f._exact(z), triangles)
            data = (mp(*px), mp(*py), mp(*z))
            least = _bending_energy(*data, g, edges)
            for i, r in itertools.product(range(len(px)), (0, 1)):
                sides = []
                for step in (-1, 1):
                    moved = [list(v) for v in g]
                    moved[i][r] += step
                    sides.append(_bending_energy(*data, moved, edges))
                # A quadratic is least where it rises equally on both sides.
                assert sides[0] > least and close(sides[0], sides[1], 45), (name, i, r)


def _cubic_through(points, values):
    """The cubic polynomial in x and y through ten points: a function giving its value and
    gradient."""
    powers = [(a, b) for a in range(4) for b in range(4 - a)]
    rows = mpmath.matrix([[x**a * y**b for a, b in powers] for x, y in points])
    c = mpmath.lu_solve(rows, mpmath.matrix(values))

    def at(x, y):
        def total(p, q):
            return mpmath.fsum(
                v * math.perm(a, p) * math.perm(b, q) * x ** (a - p) * y ** (b - q)
                for v, (a, b) in zip(c, powers, strict=True)
                if a >= p and b >= q
            )

        return total(0, 0), total(1, 0), total(0, 1)

    return at


def _on(p, q, s):
    return tuple(a + s * (b - a) for a, b in zip(p, q, strict=True))


@pytest.mark.parametrize("name", ["five", "uneven", "flat"])
def test_the_element_is_the_smooth_cubic_its_description_says(name):
    # The reference's values alone: a cubic on each third, the data and gradients at the
    # corners, first derivatives that agree across the cuts and across the edges, and a linear
    # derivative in the stated direction along each edge. Together these fix the element.
    f = functions
    px, py = f._CLOUDS[name]
    z = f._uneven_heights(len(px))
    with mpmath.workdps(70):
        points = list(zip(mp(*px), mp(*py), strict=True))
        triangles = f._delaunay(f._exact(px), f._exact(py))
        gradients = f._curvature_gradients(f._exact(px), f._exact(py), f._exact(z), triangles)
        centres = {t: tuple(sum(points[k][r] for k in t) / 3 for r in (0, 1)) for t in triangles}
        weights = [(a, b, 6 - a - b) for a in range(1, 6) for b in range(1, 6 - a)]
        weights += [(2, 7, 11), (9, 5, 1)]
        thirds, places = [], []
        for t in triangles:
            for i, j in ((0, 1), (1, 2), (2, 0)):
                corners = (points[t[i]], points[t[j]], centres[t])
                spots = [
                    tuple(
                        sum(w * c[r] for w, c in zip(u, corners, strict=True)) / sum(u)
                        for r in (0, 1)
                    )
                    for u in weights
                ]
                thirds.append((t, t[i], t[j]))
                places.extend(spots)
        values = f._mp_clough_tocher(px, py, z, *zip(*places, strict=True))
        pieces = {}
        size = max(map(abs, z)) + 1

        def same(a, b):
            return all(abs(u - v) < size * mpmath.mpf(10) ** -40 for u, v in zip(a, b, strict=True))

        for third, at in zip(thirds, range(0, len(places), len(weights)), strict=True):
            spots, given = places[at : at + len(weights)], values[at : at + len(weights)]
            cubic = _cubic_through(spots[:10], given[:10])
            for p, v in zip(spots[10:], given[10:], strict=True):
                assert same(cubic(*p)[:1], [v])
            for k in third[1:]:
                assert same(cubic(*points[k]), (z[k], *gradients[k]))
            pieces[third] = cubic
        inside = 0
        for (t, i, j), cubic in pieces.items():
            (after,) = (c for (u, a, _), c in pieces.items() if u == t and a == j)
            across = [(u, c) for (u, a, b), c in pieces.items() if (a, b) == (j, i)]
            if across:
                goal, start = centres[across[0][0]], centres[t]
            else:
                (k,) = set(t) - {i, j}
                goal, start = points[k], _on(points[i], points[j], mpmath.mpf(0.5))
            d = (goal[0] - start[0], goal[1] - start[1])
            slopes = []
            for s in mp(0, 0.25, 0.5, 1):
                spoke, edge = _on(points[j], centres[t], s), _on(points[i], points[j], s)
                assert same(cubic(*spoke), after(*spoke))
                for _, other in across:
                    inside += 1
                    assert same(cubic(*edge), other(*edge))
                _, gx, gy = cubic(*edge)
                slopes.append(gx * d[0] + gy * d[1])
            line = [slopes[0] + s * (slopes[3] - slopes[0]) for s in mp(0.25, 0.5)]
            assert same(slopes[1:3], line)
        assert inside


def test_clough_tocher_reproduces_planes_and_given_quadratics():
    f = functions
    planes = 0
    with mpmath.workdps(50):
        for spec in (f.CLOUGH_TOCHER, f.CLOUGH_TOCHER_OFFSET):
            for px, py, z, xq, yq in spec.grid():
                # Through the corners of one triangle, a plane; the others must lie on it.
                corners = f._delaunay(f._exact(px), f._exact(py))[0]
                a, b, c = _dense_solve(
                    [[1, px[k], py[k]] for k in corners], [z[k] for k in corners]
                )
                if any(
                    a + b * Fraction(x) + c * Fraction(y) != Fraction(v)
                    for x, y, v in zip(px, py, z, strict=True)
                ):
                    continue
                planes += 1
                got = f._mp_clough_tocher(px, py, z, xq, yq)
                for g, x, y in zip(got, xq, yq, strict=True):
                    assert _same_value(g, a + b * Fraction(x) + c * Fraction(y))
        # With the exact gradients of a quadratic the element is that quadratic.
        px, py = (f._exact(v) for v in f._CLOUDS["eight"])
        z = [x * x + 3 * x * y - 2 * y * y + x for x, y in zip(px, py, strict=True)]
        slopes = [mp(2 * x + 3 * y + 1, 3 * x - 4 * y) for x, y in zip(px, py, strict=True)]
        spots = [f._exact(v) for v in f._cloud_queries(*f._CLOUDS["eight"])]
        triangles, places = f._clough_tocher_places(px, py, *spots)
        got = f._clough_tocher_values(px, py, z, slopes, triangles, places)
        for g, x, y in zip(got, *spots, strict=True):
            assert _same_value(g, x * x + 3 * x * y - 2 * y * y + x)
    assert planes == 22


def _sweep(rows, rhs, g):
    """One pass of the iteration: at each point the 2 x 2 equations with the other gradients
    as they are. Returns the largest change, relative to the gradient or to 1."""
    largest = mpmath.mpf(0)
    for i in range(0, len(g), 2):
        rest = [
            rhs[r][0] - sum(v * g[c] for c, v in rows[r].items() if c // 2 != i // 2)
            for r in (i, i + 1)
        ]
        (a, b), (c, d) = ((rows[r][i], rows[r][i + 1]) for r in (i, i + 1))
        det = a * d - b * c
        new = [(d * rest[0] - b * rest[1]) / det, (a * rest[1] - c * rest[0]) / det]
        change = max(abs(u - v) for u, v in zip(new, g[i : i + 2], strict=True))
        largest = max(largest, change / max(1, *map(abs, new)))
        g[i : i + 2] = new
    return largest


def test_a_careful_double_clough_tocher_stays_well_within_the_tolerance():
    # The formulas and the iteration with 53 bits, every length taken between points.
    f = functions
    for spec in (f.CLOUGH_TOCHER, f.CLOUGH_TOCHER_OFFSET):
        worst = 0.0
        for point in spec.grid():
            px, py, z, xq, yq = map(f._exact, point)
            triangles, places = f._clough_tocher_places(px, py, xq, yq)
            with mpmath.workprec(53):
                rows, rhs = f._curvature_system(px, py, z, f._triangle_edges(triangles))
                g, sweeps = [mpmath.mpf(0)] * len(rows), 0
                while _sweep(rows, rhs, g) >= f._GRADIENT_TOL:
                    sweeps += 1
                    assert sweeps < 100
                slopes = list(itertools.batched(g, 2))
                values = f._clough_tocher_values(px, py, z, slopes, triangles, places)
            worst = max(worst, _worst_error(spec, point, [float(v) for v in values]))
        assert 1e-17 < worst < 0.05 * spec.tolerance, (spec.name, worst)


def test_the_iteration_and_the_condition_are_as_the_tolerance_reasons_say():
    f = functions
    contraction = {}
    for spec, condition, bound in (
        (f.CLOUGH_TOCHER, 20.4, 4.6e-14),
        (f.CLOUGH_TOCHER_OFFSET, 8.4, 1.9e-14),
    ):
        moved = 0.0
        for point in spec.grid():
            px, py, z, xq, yq = map(f._exact, point)
            triangles, places = f._clough_tocher_places(px, py, xq, yq)
            with mpmath.workdps(30):
                rows, rhs = f._curvature_system(px, py, z, f._triangle_edges(triangles))
                n = len(rows)
                g = [mpmath.mpf(1 + 7 * i % 5) for i in range(n)]
                sizes = []
                for _ in range(40):  # with z = 0 the iteration shows its error alone
                    _sweep(rows, [[mpmath.mpf(0)]] * n, g)
                    sizes.append(max(map(abs, g)))
                contraction[point[:2]] = float((sizes[-1] / sizes[19]) ** (mpmath.mpf(1) / 20))
                # |A^-1| (|A| |g| + |b|), as for the splines.
                slopes = f._curvature_gradients(px, py, z, triangles)
                flat = [v for pair in slopes for v in pair]
                size = [
                    sum(abs(v * flat[c]) for c, v in row.items()) + abs(b[0])
                    for row, b in zip(rows, rhs, strict=True)
                ]
                unit = [[mpmath.mpf(i == j) for j in range(n)] for i in range(n)]
                inverse = f._solve_rows(rows, unit)
                full = [
                    mpmath.fsum(abs(v) * s for v, s in zip(r, size, strict=True)) for r in inverse
                ]
                pairs = list(itertools.batched(full, 2))
                for t in {t for t, _ in places}:
                    a, b = (
                        f._clough_tocher_size(px, py, z, v, triangles, t) for v in (pairs, slopes)
                    )
                    moved = max(moved, float(a / b))
        assert 0.95 * condition < moved < condition, moved
        assert f"{condition} at most on this grid, so {bound:.1e}" in spec.tolerance_reason
        assert 20 * 2.0**-53 * condition < bound
        assert bound + 0.27 / 0.73 * f._GRADIENT_TOL < spec.tolerance
    assert 0.26 < max(contraction.values()) < 0.27, contraction


def test_bpoly_and_clough_tocher_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing, worst in (
        ("bpoly", 0, 5.5e-16),
        ("bpoly_hermite", 0, 2.7e-16),
        ("bpoly_hermite_extrapolate", 0, 2.1e-16),
        ("bpoly_hermite_derivative", 18, 1.5e-14),
        ("bpoly_hermite_integral", 0, 3.2e-16),
        ("clough_tocher", 5, 7.5e-16),
        ("clough_tocher_offset", 7, 1.6e-14),
    ):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        errors = []
        for p in points:
            rows = zip(p["scipy"]["y"], p["mpmath"]["y"], p["scale"]["y"], strict=True)
            each = [0.0 if v == r else abs(float(v) - r) / max(abs(r), s) for v, r, s in rows]
            errors.append(math.inf if any(math.isnan(e) for e in each) else max(each))
        errors.sort()
        assert sum(e > head["tolerance"]["rel"] for e in errors) == failing, name
        assert 0.85 * worst < errors[len(errors) - failing - 1] < worst, name
        assert f"SciPy's worst error is {worst}" in head["tolerance"]["reason"] or (
            f"SciPy fails {failing} points" in head["tolerance"]["reason"]
            and f"elsewhere is {worst}" in head["tolerance"]["reason"]
        ), name


# --- part 110: B-splines, grids, scattered points, quantiles, linear limits ---


def _de_boor(t, c, k, i, q):
    """De Boor's triangle: the coefficients that count on interval i, averaged k times."""
    d = [c[i - k + j] for j in range(k + 1)]
    for r in range(1, k + 1):
        for j in range(k, r - 1, -1):
            low = t[i - k + j]
            w = (q - low) / (t[i + 1 + j - r] - low)
            d[j] = (1 - w) * d[j - 1] + w * d[j]
    return d[k]


def _spline_pieces(t, c, k):
    """(left end, right end, coefficients in powers of the distance from the left end) of the
    spline on every interval, from its values at k + 1 places by de Boor's triangle."""
    t, c, k = [Fraction(v) for v in t], [Fraction(v) for v in c], int(k)
    pieces = []
    for i in range(k, len(t) - k - 1):
        h = t[i + 1] - t[i]
        if h:
            places = [h * j / (k + 1) for j in range(k + 1)]
            values = [_de_boor(t, c, k, i, t[i] + u) for u in places]
            rows = [[u**p for p in range(k + 1)] for u in places]
            pieces.append((t[i], t[i + 1], _dense_solve(rows, values)))
    return pieces


def _power_derivative(a, u, nu):
    return sum(math.perm(p, nu) * v * u ** (p - nu) for p, v in enumerate(a) if p >= nu)


def test_b_splines_match_the_polynomials_of_de_boors_triangle():
    f = functions
    with mpmath.workdps(60):
        for spec in (f.BSPLINE, f.BSPLINE_EXTRAPOLATE):
            for t, c, k, xq, nu in spec.grid():
                pieces = _spline_pieces(t, c, k)
                got = f._mp_b_spline(mp(*t), mp(*c), k, mp(*xq), nu)
                for g, q in zip(got, map(Fraction, xq), strict=True):
                    here = [p for p in pieces if p[0] <= q < p[1]]
                    if not here:
                        here = [pieces[0] if q < pieces[0][0] else pieces[-1]]
                    low, _, a = here[0]
                    assert _same_value(g, _power_derivative(a, q - low, int(nu))), (t, k, q, nu)
                    for low, high, a in pieces:  # no jump at a breakpoint of the grid
                        if q == high:
                            assert _same_value(g, _power_derivative(a, high - low, int(nu)))
        for t, c, k, a, b in f.BSPLINE_INTEGRAL.grid():
            pieces = _spline_pieces(t, c, k)

            def below(q, pieces=pieces):
                total = Fraction(0)
                for low, high, v in pieces:
                    u = min(max(q, low), high) - low
                    total += sum(w * u ** (p + 1) / (p + 1) for p, w in enumerate(v))
                return total

            got = f._mp_b_spline_integral(mp(*t), mp(*c), k, mp(*a), mp(*b))
            for g, lo, hi in zip(got, a, b, strict=True):
                assert _same_value(g, below(Fraction(hi)) - below(Fraction(lo)))


@functools.cache
def _power_basis(x, k):
    """The spline of degree k through data at x as sums of truncated powers, in units of the range
    from the first point: the inner knots and, per basis function, its share in the cardinal
    splines (the inverse of the collocation matrix)."""
    x = [Fraction(v) for v in x]
    unit = x[-1] - x[0]
    z, n = [(v - x[0]) / unit for v in x], len(x)
    if k % 2:
        knots = z[(k + 1) // 2 : n - (k + 1) // 2]
    else:
        knots = [(z[i] + z[i + 1]) / 2 for i in range(k // 2, n - 1 - k // 2)]
    rows = [[_power(q, m, k, knots, 0) for m in range(n)] for q in z]
    columns = [_dense_solve(rows, [int(i == j) for i in range(n)]) for j in range(n)]
    return x[0], unit, knots, columns


def _power(q, m, k, knots, nu):
    """The nu-th derivative of the m-th basis function: q^m, then (q - knot)_+^k."""
    if m <= k:
        return math.perm(m, nu) * q ** (m - nu) if m >= nu else Fraction(0)
    u = q - knots[m - k - 1]
    return math.perm(k, nu) * u ** (k - nu) if u > 0 else Fraction(0)


def _cardinal_values(x, k, q, nu=0):
    """The nu-th derivatives at q of the splines that are 1 at one data point and 0 at the others."""
    start, unit, knots, columns = _power_basis(tuple(x), k)
    z = (Fraction(q) - start) / unit
    basis = [_power(z, m, k, knots, nu) / unit**nu for m in range(len(x))]
    return [sum(a * b for a, b in zip(basis, column, strict=True)) for column in columns]


def _on_grid(weights, values):
    """The products of the axes' weights and the values, added up over the grid."""
    total = Fraction(0)
    for v, w in zip(values, itertools.product(*weights), strict=True):
        total += math.prod(w) * Fraction(v)
    return total


def test_rect_bivariate_spline_matches_truncated_powers():
    f, seen = functions, set()
    with mpmath.workdps(60):
        for x, y, z, kx, ky, xq, yq, dx, dy in f.RECT_BIVARIATE_SPLINE.grid():
            args = (mp(*x), mp(*y), mp(*z), kx, ky, mp(*xq), mp(*yq), dx, dy)
            got = f._mp_rect_spline(*args)
            for g, a, b in zip(got, xq, yq, strict=True):
                weights = [
                    _cardinal_values(x, int(kx), a, int(dx)),
                    _cardinal_values(y, int(ky), b, int(dy)),
                ]
                assert _same_value(g, _on_grid(weights, z)), (kx, ky, a, b, dx, dy)
            seen.add((kx, ky))
    assert len(seen) == 8


def _hats(x, q):
    """The weights of linear interpolation, the end lines going on outside."""
    x, q, out = [Fraction(v) for v in x], Fraction(q), [Fraction(0)] * len(x)
    i = next((i for i in range(len(x) - 2) if q < x[i + 1]), len(x) - 2)
    out[i + 1] = (q - x[i]) / (x[i + 1] - x[i])
    out[i] = 1 - out[i + 1]
    return out


def test_interpn_matches_other_routes():
    f, seen = functions, set()
    with mpmath.workdps(60):
        for spec in (f.INTERPN, f.INTERPN_EXTRAPOLATE):
            for method, shape, joined, values, points in spec.grid():
                name, dim = f._INTERPN_METHODS[int(method)], len(shape)
                axes, start = [], 0
                for n in map(int, shape):
                    axes.append(joined[start : start + n])
                    start += n
                got = f._mp_interpn(method, mp(*shape), *(mp(*v) for v in (joined, values, points)))
                for g, q in zip(got, itertools.batched(points, dim), strict=True):
                    match name:
                        case "pchip":
                            left = list(values)
                            for x, a in zip(reversed(axes), reversed(q), strict=True):
                                lines = itertools.batched(left, len(x))
                                left = [_pchip_by_newton(x, line, a) for line in lines]
                            want = left[0]
                        case "nearest":
                            want, weights = None, []
                            for x, a in zip(axes, q, strict=True):
                                gaps = [abs(Fraction(v) - Fraction(a)) for v in x]
                                first, second = sorted(gaps)[:2]
                                assert second > Fraction(5, 4) * first  # no matter of rounding
                                weights.append([int(v == first) for v in gaps])
                            want = _on_grid(weights, values)
                        case "linear" | "slinear":
                            weights = [_hats(x, a) for x, a in zip(axes, q, strict=True)]
                            want = _on_grid(weights, values)
                        case _:
                            k = 3 if name == "cubic" else 5
                            cards = [
                                _cardinal_values(x, k, a) for x, a in zip(axes, q, strict=True)
                            ]
                            want = _on_grid(cards, values)
                    assert _same_value(g, want), (name, axes, q)
                seen.add((name, dim))
    assert len(seen) == 17


def _sides_tile(points, simplices):
    """Every side belongs to two simplices, on either side of it, or to one, with all points on
    its other side: then the simplices fill the hull, once."""
    dim = len(points[0])

    def height(side, p):
        base, *others = (points[k] for k in side)
        edges = [[a - b for a, b in zip(q, base, strict=True)] for q in (*others, p)]
        if dim == 2:
            return edges[0][0] * edges[1][1] - edges[0][1] * edges[1][0]
        u, v, w = edges
        return sum(
            u[r] * (v[(r + 1) % 3] * w[(r + 2) % 3] - v[(r + 2) % 3] * w[(r + 1) % 3])
            for r in range(3)
        )

    sides = {}
    for s in simplices:
        for k in s:
            side = tuple(sorted(set(s) - {k}))
            sides.setdefault(side, []).append(height(side, points[k]))
    for side, tops in sides.items():
        if len(tops) == 1:
            assert all(height(side, p) * tops[0] >= 0 for p in points)
        else:
            assert len(tops) == 2 and tops[0] * tops[1] < 0


def _volume(corners):
    """The determinant of the edges from the first corner."""
    rows = [[a - b for a, b in zip(p, corners[0], strict=True)] for p in corners[1:]]
    if len(rows) == 2:
        return rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    u, v, w = rows
    return sum(
        u[r] * (v[(r + 1) % 3] * w[(r + 2) % 3] - v[(r + 2) % 3] * w[(r + 1) % 3]) for r in range(3)
    )


def _significant_bits(v):
    """Of a fraction whose denominator is a power of 2."""
    assert v.denominator & (v.denominator - 1) == 0
    n = abs(v.numerator)
    return (n // (n & -n)).bit_length() if n else 0


def test_the_simplices_are_delaunays_and_linear_interpolation_is_on_their_planes():
    f = functions
    with mpmath.workdps(60):
        for spec in (f.LINEAR_ND, f.LINEAR_ND_OFFSET):
            for dim, joined, z, queries in spec.grid():
                dim = int(dim)
                points = list(itertools.batched(map(Fraction, joined), dim))
                simplices = f._simplices(points)
                _sides_tile(points, simplices)
                planes = []
                for s in simplices:
                    # Equally far from all corners, and no point nearer.
                    first = points[s[0]]
                    rows = [
                        [2 * (a - b) for a, b in zip(points[k], first, strict=True)] for k in s[1:]
                    ]
                    centre = _dense_solve(rows, [sum(v * v for v in row) / 4 for row in rows])
                    radius = sum(v * v for v in centre)
                    for k, p in enumerate(points):
                        gap = sum(
                            (a - b - c) ** 2 for a, b, c in zip(p, first, centre, strict=True)
                        )
                        assert gap == radius if k in s else gap >= radius
                    planes.append(_dense_solve([[1, *points[k]] for k in s], [z[k] for k in s]))
                    # Areas and volumes, also those with a query, are exact in double precision.
                    corners = [points[k] for k in s]
                    whole = _volume(corners)
                    for q in itertools.batched(map(Fraction, queries), dim):
                        parts = [
                            _volume([*corners[:r], q, *corners[r + 1 :]]) for r in range(dim + 1)
                        ]
                        assert f._coordinates(points, s, q) == [v / whole for v in parts]
                        assert all(_significant_bits(v) <= 53 for v in (whole, *parts))
                got = f._mp_linear_nd(dim, mp(*joined), mp(*z), mp(*queries))
                for g, q in zip(got, itertools.batched(map(Fraction, queries), dim), strict=True):
                    inside = 0
                    for s, plane in zip(simplices, planes, strict=True):
                        w = _dense_solve(
                            [[1] * (dim + 1), *([points[k][r] for k in s] for r in range(dim))],
                            [1, *q],
                        )
                        if min(w) >= 0:
                            inside += 1
                            value = plane[0] + sum(a * b for a, b in zip(plane[1:], q, strict=True))
                            assert _same_value(g, value)
                    assert inside


def test_nearest_points_are_nearest_by_far():
    f = functions
    closest = 1.0
    for dim, joined, z, queries in f.NEAREST_ND.grid():
        dim = int(dim)
        points = list(itertools.batched(map(Fraction, joined), dim))
        got = f._mp_nearest_nd(dim, joined, z, queries)
        for g, q in zip(got, itertools.batched(map(Fraction, queries), dim), strict=True):
            # |p|^2 - 2 p q orders the points like |p - q|^2.
            order = sorted(
                (sum(a * a - 2 * a * b for a, b in zip(p, q, strict=True)), v)
                for p, v in zip(points, z, strict=True)
            )
            assert g == order[0][1]
            first, second = (o + sum(b * b for b in q) for o, _ in order[:2])
            closest = min(closest, float((second - first) / second))
    assert closest > 0.008


def _user_cdf(kind, x):
    """F and 1 - F in other words than the reference's quantiles."""
    match int(kind):
        case 0:
            return 1 - mpmath.exp(-2 * x), mpmath.exp(-2 * x)
        case 1:
            return 1 - (1 - x * x) ** 5, (1 - x * x) ** 5
        case 2:
            return (1 + mpmath.tanh(x / 2)) / 2, (1 - mpmath.tanh(x / 2)) / 2
        case _:
            return 1 - 1 / (x * x), 1 / (x * x)


def test_quantiles_of_user_distributions_invert_the_cdf():
    f = functions
    worst, counted = 0.0, 0
    for kind, scale, p in f.RV_CONTINUOUS_PPF.grid():
        low, high = f._USER_DISTRIBUTIONS[int(kind)][1]
        if f._user_quantile_tags(kind, scale, p):
            assert not 0 <= p <= 1 or (p == 0 and low == -math.inf) or (p == 1 and high == math.inf)
            continue
        with mpmath.workdps(400):
            x = f._mp_user_quantile(kind, mpmath.mpf(1), mpmath.mpf(p))
            assert close(f._mp_user_quantile(kind, mpmath.mpf(scale), mpmath.mpf(p)), scale * x)
            if p in (0, 1):
                assert x == (low if p == 0 else high)
                continue
            below, above = _user_cdf(kind, x)
            assert close(below, mpmath.mpf(p), 90) and close(above, 1 - mpmath.mpf(p), 90)
            step = x * mpmath.mpf(10) ** -30
            density = (_user_cdf(kind, x + step)[0] - _user_cdf(kind, x - step)[0]) / (2 * step)
            smaller = mpmath.mpf(p) if p < 0.5 else 1 - mpmath.mpf(p)
            worst = max(worst, float(smaller / abs(x * density)))
            # The formulas that SciPy and the crates are given are right to a few units.
            family = f._USER_DISTRIBUTIONS[int(kind)][0]()
            near = float(x)
            if near and abs(near) < 700:
                exact = _user_cdf(kind, mpmath.mpf(near))
                for value, want in zip((family._cdf(near), family._sf(near)), exact, strict=True):
                    moved = 4 * abs(near * density)  # by a rounding of x or of its power
                    assert abs(value - want) <= (8 * want + moved) * 2.0**-53
                    counted += 1
    assert 4.0 < worst < 4.2, worst
    assert "at most 4.2 on this grid" in f.RV_CONTINUOUS_PPF.tolerance_reason
    assert counted > 300


def test_linear_programs_have_one_best_corner():
    f, solved = functions, 0
    for program in f.LINEAR_CONSTRAINT.grid():
        if f._linear_program_tags(*program):
            continue
        solved += 1
        c, bounds = [Fraction(v) for v in program[0]], f._program(*program)
        corners = f._best_corners(program)
        best, x = corners[0][:2]
        # c as a sum of the bounds' rows, none with a negative share: no point does better; and
        # none with share 0: no other point does as well (G. B. Dantzig's duality).
        shares = [
            [sum(a * row[j] for a, row in zip(c, inverse, strict=True)) for j in range(len(c))]
            for value, _, _, inverse in corners
            if value == best
        ]
        assert any(min(s) > 0 for s in shares), program
        assert all(corner[1] == x for corner in corners if corner[0] == best)
        others = [value - best for value, *_ in corners if value != best]
        assert min(others) > 0.09
        with mpmath.workdps(50):
            got = f._mp_linear_program(*(mp(*v) for v in program))
            assert all(_same_value(g, v) for g, v in zip(got, x, strict=True))
        for row, b in bounds:
            assert sum(a * v for a, v in zip(row, x, strict=True)) >= b
    assert solved == 13
    # The two without a solution: limits that add up to 0 >= 1, and a way down without an end.
    empty, endless = [p for p in f.LINEAR_CONSTRAINT.grid() if f._linear_program_tags(*p)]
    rows = f._program(*empty)
    pair = [(row, b) for row, b in rows if abs(row[0]) == abs(row[1])]
    assert [sum(v) for v in zip(*(row for row, _ in pair), strict=True)] == [0, 0]
    assert sum(b for _, b in pair) > 0
    assert all(sum(row) >= 0 for row, _ in f._program(*endless)) and sum(endless[0]) < 0


def _scale_error(spec, point, values, output):
    with mpmath.workdps(50):
        exact = [to_f64(v) for v in spec.mpmath_fn(*point)]
    scale = spec.scale_fn(*point)[output]
    return max(
        abs(v - r) / max(abs(r), s) if v != r else 0.0
        for v, r, s in zip(values, exact, scale, strict=True)
    )


def test_plain_double_b_splines_stay_well_within_the_tolerance():
    f, worst = functions, {}
    for spec in (f.BSPLINE, f.BSPLINE_EXTRAPOLATE):
        for t, c, k, xq, nu in spec.grid():
            k, nu, values = int(k), int(nu), []
            for q in xq:
                i = f._knot_interval(t, k, q)
                d = [float(v) for v in f._coefficient_steps(t, c, k, i, nu)]
                inner = t[i - k + nu : i + k + 2 - nu]  # the knots of these coefficients
                values.append(_de_boor(inner, d, k - nu, k - nu, q))
            error = _scale_error(spec, (t, c, k, xq, nu), values, "y")
            worst[spec.name] = max(worst.get(spec.name, 0.0), error)
    for t, c, k, a, b in f.BSPLINE_INTEGRAL.grid():
        k, values = int(k), []
        for lo, hi in zip(a, b, strict=True):
            # Gauss-Legendre on every interval on the way, exact for the degree.
            nodes, weights = np.polynomial.legendre.leggauss(k + 1)
            low, high, parts = min(lo, hi), max(lo, hi), []
            for i in range(k, len(t) - k - 1):
                u, v = max(low, t[i]), min(high, t[i + 1])
                if u < v:
                    half = (v - u) / 2
                    # Places counted from the knot u, so that large knots cost no digits.
                    near = [v - u for v in t]
                    ys = [_de_boor(near, c, k, i, half * (1 + n)) for n in nodes]
                    parts.extend(half * w * y for w, y in zip(weights, ys, strict=True))
            values.append(math.copysign(1, hi - lo) * math.fsum(parts))
        error = _scale_error(f.BSPLINE_INTEGRAL, (t, c, k, a, b), values, "y")
        worst["integral"] = max(worst.get("integral", 0.0), error)
    assert len(worst) == 3 and all(1e-17 < v < 0.05 * 1e-13 for v in worst.values()), worst


def _double_grid_spline(axes, degrees, values, basis, reference):
    """The coefficients of values - reference by elimination along each axis, then the sums with
    the B-splines at the point, all in double precision."""
    c = [v - reference for v in values]
    for x, k in zip(reversed(axes), reversed(degrees), strict=True):
        lines = list(itertools.batched(c, len(x)))
        solved = functions._solve_rows(
            [{j: float(v) for j, v in row.items()} for row in functions._collocation(x, k)],
            list(zip(*lines, strict=True)),
        )
        c = [v for row in solved for v in row]
    for b in reversed(basis):
        c = [
            math.fsum(v * w for v, w in zip(b, line, strict=True))
            for line in itertools.batched(c, len(b))
        ]
    return c[0]


def _double_basis(x, k, q, nu):
    t = [float(v) for v in functions._axis_knots(x, k)]
    i = functions._knot_interval(t, k, q)
    out = [0.0] * len(x)
    for j, b in enumerate(functions._b_spline_basis(t, k, i, q, nu), i - k):
        out[j] = float(b)
    return out


def test_plain_double_grids_stay_well_within_the_tolerance():
    f, worst = functions, {}
    for point in f.RECT_BIVARIATE_SPLINE.grid():
        x, y, z, kx, ky, xq, yq, dx, dy = point
        whole = z[0] if dx == dy == 0 else 0.0
        values = [
            whole
            + _double_grid_spline(
                (x, y),
                (int(kx), int(ky)),
                z,
                (_double_basis(x, int(kx), a, int(dx)), _double_basis(y, int(ky), b, int(dy))),
                z[0],
            )
            for a, b in zip(xq, yq, strict=True)
        ]
        error = _scale_error(f.RECT_BIVARIATE_SPLINE, point, values, "f")
        worst["rect"] = max(worst.get("rect", 0.0), error)
    for spec in (f.INTERPN, f.INTERPN_EXTRAPOLATE):
        for point in spec.grid():
            method, shape, joined, data, points = point
            name = f._INTERPN_METHODS[int(method)]
            if name == "nearest":
                continue
            axes = f._split(joined, shape)
            values = []
            for q in itertools.batched(points, len(shape)):
                corner = f._cell_corner(axes, data, q)
                if name == "pchip":
                    # In units of a power of 2 near the largest value: products of steps fit.
                    unit = 2.0 ** round(math.log2(max(map(abs, data))))
                    part = unit * f._pchip_fold(axes, [(v - corner) / unit for v in data], q)
                else:
                    k = {"cubic": 3, "quintic": 5}.get(name, 1)
                    basis = [_double_basis(x, k, a, 0) for x, a in zip(axes, q, strict=True)]
                    part = _double_grid_spline(axes, [k] * len(axes), data, basis, corner)
                values.append(corner + float(part))
            error = _scale_error(spec, point, values, "f")
            worst[spec.name, name] = max(worst.get((spec.name, name), 0.0), error)
    assert len(worst) == 11 and all(v < 0.1 * 1e-13 for v in worst.values()), worst
    assert min(worst.values()) > 1e-17


def test_plain_double_scattered_points_and_corners_stay_well_within_the_tolerance():
    f, worst = functions, {}
    for spec in (f.LINEAR_ND, f.LINEAR_ND_OFFSET):
        for point in spec.grid():
            dim, joined, z, queries = point
            unit = 2.0 ** round(math.log2(max(joined) - min(joined)))
            rows, queries = (
                [tuple(v / unit for v in row) for row in itertools.batched(part, int(dim))]
                for part in (joined, queries)
            )
            places = f._linear_nd_places(dim, joined, point[3])
            values = []
            for q, (s, _) in zip(queries, places, strict=True):
                w = f._coordinates(rows, s, q)
                values.append(
                    z[s[0]] + math.fsum(a * (z[k] - z[s[0]]) for a, k in zip(w, s, strict=True))
                )
            worst[spec.name] = max(
                worst.get(spec.name, 0.0), _scale_error(spec, point, values, "f")
            )
    for program in f.LINEAR_CONSTRAINT.grid():
        if f._linear_program_tags(*program):
            continue
        rows = f._best_corners(program)[0][2]
        matrix = [[float(v) for v in row] for row, _ in rows]
        values = np.linalg.solve(matrix, [float(b) for _, b in rows])
        error = _scale_error(f.LINEAR_CONSTRAINT, program, [float(v) for v in values], "x")
        worst["corner"] = max(worst.get("corner", 0.0), error)
    assert len(worst) == 3 and all(1e-17 < v < 0.1 * 1e-13 for v in worst.values()), worst


def test_part_110_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing, worst in (
        ("bspline", 6, 3.3e-16),
        ("bspline_extrapolate", 2, 3.9e-16),
        ("bspline_integral", 0, 3.9e-16),
        ("rect_bivariate_spline", 4, 4.5e-16),
        ("interpn", 16, 5.9e-16),
        ("interpn_extrapolate", 13, 3.2e-14),
        ("linear_nd", 4, 4.6e-16),
        ("linear_nd_offset", 8, 1.3e-16),
        ("nearest_nd", 4, None),
        ("rv_continuous_ppf", 75, 4.0e-14),
        ("linear_constraint", 0, 1.2e-16),
    ):
        lines = (DATA_DIR / f"{name}.jsonl").read_text().splitlines()
        head, points = json.loads(lines[0]), [json.loads(v) for v in lines[1:]]
        errors = []
        (output,) = head["outputs"]
        for p in points:
            if "tags" in p:
                continue
            want = p["mpmath"][output]
            scale = p.get("scale", {}).get(output, [0.0] * len(want))
            rows = zip(p["scipy"][output], want, scale, strict=True)
            each = [
                0.0 if v == r else abs(float(v) - r) / max(abs(r), s, 2.0**-1022)
                for v, r, s in rows
            ]
            errors.append(math.inf if any(math.isnan(e) for e in each) else max(each))
        errors.sort()
        assert sum(e > head["tolerance"]["rel"] for e in errors) == failing, name
        reason = head["tolerance"]["reason"]
        assert f"SciPy fails {failing} points" in reason or not failing, name
        if worst:
            assert 0.85 * worst < errors[len(errors) - failing - 1] < worst, name
            assert any(
                f"{text} is {worst:.1e}" in reason for text in ("worst error", "elsewhere")
            ), name


# --- more densities and the harmonic mean (part 126) ---------------------------------


def test_expon_density_matches_the_gamma_density_and_a_power():
    grid = _density_grid(functions.EXPON_PDF, 176)
    for rate, x in grid:
        with mpmath.workdps(80):
            r, xm = mp(rate, x)
            v = functions._mp_expon_pdf(r, xm)
            # Shape 1; and (e^(-1))^(rate x).
            assert _same_density(v, r * functions._mp_gamma_density(mpmath.mpf(1), r * xm))
            assert _same_density(v, r * mpmath.power(mpmath.exp(-1), r * xm))


def test_invgamma_density_matches_the_direct_product_and_a_derivative():
    grid = _density_grid(functions.INVGAMMA_PDF, 852)
    for a, x in grid:
        v = functions._mp_invgamma_pdf(*mp(a, x))
        if x == 0:
            assert v == 0
            continue
        with mpmath.workdps(80):
            am, xm = mp(a, x)
            route = xm ** (-am - 1) * mpmath.exp(-1 / xm) / mpmath.gamma(am)
        with mpmath.workdps(50):
            assert _same_density(functions._mp_invgamma_pdf(*mp(a, x)), route), (a, x)
    with mpmath.workdps(60):
        for a, x in ((2.5, 0.3), (20.0, 0.05), (0.5, 7.0)):
            # The slope of the cdf, gamma_ur(a, 1 / x).
            def cdf(v, a=a):
                return mpmath.gammainc(a, 1 / v, regularized=True)

            assert close(functions._mp_invgamma_pdf(*mp(a, x)), mpmath.diff(cdf, x), digits=15)


def test_chi_density_matches_the_direct_product_and_closed_forms():
    grid = _density_grid(functions.CHI_PDF, 470)
    for k, x in grid:
        with mpmath.workdps(80):
            km, xm = mp(k, x)
            route = xm ** (km - 1) * mpmath.exp(-xm * xm / 2)
            route /= 2 ** (km / 2 - 1) * mpmath.gamma(km / 2)
        with mpmath.workdps(50):
            assert _same_density(functions._mp_chi_pdf(*mp(k, x)), route), (k, x)
    with mpmath.workdps(50):
        for x in (1e-5, 0.7, 3.0, 30.0):
            (z,) = mp(x)
            half = 2 * functions._mp_norm_pdf(z)
            # Half-normal, Rayleigh and Maxwell.
            assert close(functions._mp_chi_pdf(*mp(1.0, x)), half)
            assert close(functions._mp_chi_pdf(*mp(2.0, x)), z * mpmath.exp(-z * z / 2))
            assert close(functions._mp_chi_pdf(*mp(3.0, x)), z * z * half)
        # At 0 the half-normal density has its largest value, the limit from the right.
        end = functions._mp_chi_pdf(*mp(1.0, 0.0))
        assert close(end, 2 * functions._mp_norm_pdf(mpmath.mpf(0)))
        assert close(functions._mp_chi_pdf(*mp(1.0, 1e-300)), end)


def test_f_density_matches_the_direct_product_and_closed_forms():
    grid = _density_grid(functions.F_PDF, 2155)
    poles = set(functions.F_PDF.grid()) - set(grid)
    assert len(poles) == 18 and all(x == 0 and d1 in (0.5, 1.0) for d1, _, x in poles)
    for d1, d2, x in grid:
        with mpmath.workdps(90):
            a, b, xm = mp(d1, d2, x)
            if x == 0:
                route = xm ** (a / 2 - 1) * (a / b) ** (a / 2) / mpmath.beta(a / 2, b / 2)
            else:
                y, rest = a * xm / (a * xm + b), b / (a * xm + b)
                route = y ** (a / 2) * rest ** (b / 2) / (xm * mpmath.beta(a / 2, b / 2))
        with mpmath.workdps(50):
            assert _same_density(functions._mp_f_pdf(*mp(d1, d2, x)), route), (d1, d2, x)
    with mpmath.workdps(60):
        for d, x in ((0.5, 1e-10), (5.0, 1.0), (1e5, 1.001), (30.0, 100.0)):
            v, xm = mp(d, x)
            # d1 = 2: (1 + 2 x / d2)^(-d2 / 2 - 1). d1 = 1: the density of T^2.
            assert close(functions._mp_f_pdf(*mp(2.0, d, x)), (1 + 2 * xm / v) ** (-v / 2 - 1))
            root = mpmath.sqrt(xm)
            square = functions._mp_t_density(v, root) / root
            assert close(functions._mp_f_pdf(*mp(1.0, d, x)), square)
            # The density of 1 / X swaps the degrees of freedom.
            mirrored = functions._mp_f_pdf(*mp(d, 3.0), 1 / xm) / xm**2
            assert close(functions._mp_f_pdf(*mp(3.0, d, x)), mirrored)
            # Next to 0: the limits 1 and infinity for d1 = 2 and below.
            assert close(functions._mp_f_pdf(*mp(2.0, d, 1e-300)), mpmath.mpf(1), digits=30)
            assert functions._mp_f_pdf(*mp(0.5, d, 1e-300)) > 1e200


def test_dirichlet_logpdf_matches_exact_products_and_the_beta_density():
    whole = pairs = 0
    for x, alpha in functions.DIRICHLET_LOGPDF.grid():
        assert sum(map(Fraction, x)) == 1 and len(x) == len(alpha)
        with mpmath.workdps(80):
            got = functions._mp_dirichlet_logpdf(mp(*x), mp(*alpha))
            if sum(alpha) <= 1e4 and all(a == int(a) for a in alpha):
                whole += 1
                exact = Fraction(math.factorial(int(sum(alpha)) - 1))
                for v, a in zip(x, alpha, strict=True):
                    exact *= Fraction(v) ** (int(a) - 1) / math.factorial(int(a) - 1)
                assert close(got, mpmath.log(functions._mp_fraction(exact)), digits=50)
            if len(x) == 2:
                pairs += 1
                a, b = mp(*alpha)
                beta = mpmath.beta(a, b) if a + b < 1e6 else functions._mp_beta(a, b)
                route = (a - 1) * mpmath.log(x[0]) + (b - 1) * mpmath.log(x[1])
                assert close(got, route - mpmath.log(beta))
    assert whole >= 12 and pairs == 36


def _careful_log_r(z):
    # log(z^z e^-z / Gamma(z))
    if z < 1:
        return z * math.log(z) - z - math.lgamma(z)
    return math.log(z / (2 * math.pi)) / 2 - _stirling_remainder(z)


def test_a_careful_double_evaluation_meets_the_dirichlet_tolerance():
    # Loader's form in plain doubles, and its rounding bound.
    spec, worst = functions.DIRICHLET_LOGPDF, (0, None)
    for x, alpha in spec.grid():
        worst = max(worst, (functions.dirichlet_rounding_bound(x, alpha), (x, alpha)))
        with mpmath.workdps(50):
            exact = to_f64(functions._mp_dirichlet_logpdf(mp(*x), mp(*alpha)))
        total = math.fsum(alpha)
        terms = [-_careful_log_r(total)]
        for v, a in zip(x, alpha, strict=True):
            terms += [_careful_log_r(a), -math.log(v), -_deviance(a, total * v)]
        assert _relative_error(math.fsum(terms), exact) < 0.1 * spec.tolerance, (x, alpha)
    assert 8.1e-15 < worst[0] < 8.2e-15 < spec.tolerance
    assert worst[1] == ((0.25, 0.75), (0.5, 0.5))


def _mvt_points():
    return _untagged(functions.MULTIVARIATE_T_LOGPDF)


def test_mvt_logpdf_matches_linear_algebra_and_closed_forms():
    dense = single = double = 0
    for x, loc, shape, df, repeats in _mvt_points():
        d = len(x)
        with mpmath.workdps(80):
            args = (mp(*x), mp(*loc), mp(*shape))
            got = functions._mp_mvt_logpdf(*args, mpmath.mpf(df), mpmath.mpf(repeats))
            if math.isinf(df):
                assert close(got, _mvn_from_linear_algebra(x, loc, shape, repeats), digits=50)
                continue
            v = mpmath.mpf(df)
            if repeats == 1:
                dense += 1
                sigma = mpmath.matrix(d, d)
                for i, j in itertools.product(range(d), repeat=2):
                    sigma[i, j] = mpmath.mpf(shape[i * d + j])
                z = mpmath.matrix([a - b for a, b in zip(*args[:2], strict=True)])
                q = (z.T * mpmath.lu_solve(sigma, z))[0]
                # The ratio of gamma functions as a beta function (DLMF 5.12.1).
                half = mpmath.mpf(d) / 2
                ratio = mpmath.gamma(half) / functions._mp_beta(half, v / 2)
                route = mpmath.log(ratio) - mpmath.log(mpmath.det(sigma * v * mpmath.pi)) / 2
                route -= (v + d) * mpmath.log(1 + q / v) / 2
                assert close(got, route)
            if d * repeats == 1:
                single += 1
                sd = mpmath.sqrt(mpmath.mpf(shape[0]))
                route = functions._mp_t_logpdf(v, (args[0][0] - args[1][0]) / sd) - mpmath.log(sd)
                assert close(got, route)
            if d * repeats == 2:
                double += 1
                # Two variables: (1 + q / df)^(-df / 2 - 1) / (2 pi sqrt(det)).
                a, b, _, c = args[2]
                det = a * c - b * b
                y, z = (p - m for p, m in zip(*args[:2], strict=True))
                q = (c * y * y - 2 * b * y * z + a * z * z) / det
                route = -(v / 2 + 1) * mpmath.log1p(q / v)
                route -= mpmath.log(2 * mpmath.pi * mpmath.sqrt(det))
                assert close(got, route)
    assert dense > 150 and single > 25 and double > 80


def test_mvt_points_without_a_density_are_tagged():
    spec = functions.MULTIVARIATE_T_LOGPDF
    tagged = [p for p in spec.grid() if spec.input_tags(*p)]
    assert [p[2] for p in tagged] == list(functions._MVN_UNDEFINED)


def test_mvt_rounding_bound_matches_the_tolerance_reason():
    with mpmath.workdps(40):
        bounds = [
            (functions.mvt_rounding_bound(*p), p) for p in _mvt_points() if not math.isinf(p[3])
        ]
    worst, at = max(bounds)
    assert 2.1e-14 < worst < 2.2e-14 < functions.MULTIVARIATE_T_LOGPDF.tolerance
    assert at[2] == (1e-12, 5e-7, 5e-7, 1.0) and at[3] == 2.5


def _careful_log_gamma_ratio(df, d):
    """log(Gamma((df + d) / 2) (2 / df)^(d / 2) / Gamma(df / 2)) in plain doubles."""
    terms = [math.log1p(2 * i / df) for i in range(d // 2)]
    if d % 2:
        z = df / 2 + d // 2  # Gamma(z + 1/2) / Gamma(z) is left
        if z < 16:
            half = math.lgamma(z + 0.5) - math.lgamma(z) - math.log(z) / 2
        else:  # from the expansion of DLMF 5.11.8 at 1/2
            w = 1 / (z * z)
            half = (-1 / 8 + w * (1 / 192 - w * (1 / 640 - w * (17 / 14336 - w * 31 / 18432)))) / z
        terms += [half, math.log1p(2 * (d // 2) / df) / 2]
    return math.fsum(terms)


def test_a_careful_double_evaluation_meets_the_mvt_tolerance():
    spec = functions.MULTIVARIATE_T_LOGPDF
    for x, loc, shape, df, repeats in _mvt_points():
        with mpmath.workdps(50):
            exact = to_f64(functions._mp_mvt_logpdf(mp(*x), mp(*loc), mp(*shape), *mp(df, repeats)))
        d, k = len(x), int(repeats)
        if math.isinf(df):
            got = _careful_mvn_logpdf(x, loc, shape, repeats)
        else:
            center = _careful_mvn_logpdf(loc, loc, shape, repeats)
            # So far out that the squares overflow, 1 + q / df is q / df.
            size = 1e150 if max(x) > 1e150 else 1.0
            q = _careful_quadratic_form([v / size for v in x], loc, shape) * repeats
            log = math.log1p(q / df) if size == 1 else math.log(q / df) + 2 * math.log(size)
            got = math.fsum((_careful_log_gamma_ratio(df, d * k), center, -(df + d * k) * log / 2))
        assert _relative_error(got, exact) < 0.1 * spec.tolerance, (x, shape, df)


def test_hmean_matches_exact_fractions_and_a_double_evaluation():
    spec = functions.HMEAN
    tagged = [p[0] for p in spec.grid() if spec.input_tags(*p)]
    assert tagged == list(functions._GMEAN_NEGATIVE)
    for x, repeats in _untagged(spec):
        assert repeats == int(repeats) and 1 <= repeats <= 1e6
        with mpmath.workdps(60):
            got = functions._mp_hmean(mp(*x), mpmath.mpf(repeats))
        if min(x) == 0:
            assert got == 0
            continue
        exact = len(x) / sum(1 / Fraction(v) for v in x)
        with mpmath.workdps(60):
            assert close(got, functions._mp_fraction(exact))
        # A reciprocal, a compensated sum and a division; scaled, as 1 / x can overflow.
        scale = 2.0**-128 if min(x) < 1 else 1.0
        total = math.fsum([scale / v for v in x] * int(min(repeats, 1e4)))
        double = len(x) * min(repeats, 1e4) / total * scale
        assert _relative_error(double, float(exact)) < 1e-15


def test_part_126_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing in (
        ("expon_pdf", 20),
        ("invgamma_pdf", 72),
        ("chi_pdf", 50),
        ("f_pdf", 508),
        ("dirichlet_logpdf", 6),
        ("multivariate_t_logpdf", 84),
        ("hmean", 0),
    ):
        (spec,) = [s for s in functions.ALL if s.name == name]
        errors = []
        for _, record in _data_points(name):
            if "tags" not in record or POLE not in record["tags"]:
                value, true = float(record["scipy"]["y"][0]), float(record["mpmath"]["y"][0])
                errors.append(math.inf if math.isnan(value) else _relative_error(value, true))
        assert sum(e > spec.tolerance for e in errors) == failing, name
        assert f"fails at {failing} points" in spec.tolerance_reason or not failing, name


def _log_factorial_by_stirling(n):
    """log n! for a large n from Stirling's series (DLMF 5.11.1), a second route to loggamma."""
    n = mpmath.mpf(n)
    total = (n + 0.5) * mpmath.log(n) - n + mpmath.log(2 * mpmath.pi) / 2
    for j in range(1, 16):
        total += mpmath.bernoulli(2 * j) / (2 * j * (2 * j - 1) * n ** (2 * j - 1))
    return total


def test_log_binom_matches_exact_integers_and_two_expansions():
    spec, exact, wide = functions.LOG_BINOM, 0, 0
    assert len(spec.grid()) == 397
    for n, k in _untagged(spec):
        with mpmath.workdps(60):
            got = functions._mp_log_binom(*mp(n, k))
            small = min(int(k), int(n) - int(k))
            if small <= 5000:
                exact += 1
                assert close(got, mpmath.log(math.comb(int(n), small))), (n, k)
            if small >= 1000:
                wide += 1
                parts = [_log_factorial_by_stirling(int(v)) for v in (n, k, int(n) - int(k))]
                assert close(got, parts[0] - parts[1] - parts[2], digits=35), (n, k)
    assert exact == 318 and wide == 27
    tagged = [p for p in spec.grid() if spec.input_tags(*p)]
    assert len(tagged) == 65 and all(math.comb(int(n), int(k)) == 0 for n, k in tagged)


def test_a_careful_double_evaluation_meets_the_log_binom_tolerance():
    for n, k in _untagged(functions.LOG_BINOM):
        with mpmath.workdps(50):
            exact = to_f64(functions._mp_log_binom(*mp(n, k)))
        k = min(k, n - k)
        if k == 0:
            assert exact == 0
            continue
        m = n - k
        terms = [k * math.log(n / k), -m * math.log1p(-k / n)]
        terms += [math.log(n / k / m / (2 * math.pi)) / 2, _stirling_remainder(n)]
        terms += [-_stirling_remainder(k), -_stirling_remainder(m)]
        assert _relative_error(math.fsum(terms), exact) < 1e-15, (n, k)


def test_multinomial_coefficient_matches_exact_integers():
    spec, checked, overflow = functions.MULTINOMIAL_COEFFICIENT, 0, 0
    assert f"{len(spec.grid())} count vectors" in spec.grid_description
    for (x,) in spec.grid():
        counts = [int(c) for c in x]
        exact, partial = 1, 0
        for c in counts:
            partial += c
            exact *= math.comb(partial, c) if min(c, partial - c) <= 10**6 else 0
        with mpmath.workdps(50):
            got = functions._mp_multinomial_coefficient(mp(*x))
            if sum(counts) <= 1000:
                product = math.prod(math.factorial(c) for c in counts)
                assert exact == math.factorial(sum(counts)) // product
            assert got == exact if exact < 1e40 else close(got, mpmath.mpf(exact)), x
        if exact > MAX_DOUBLE:
            overflow += 1
            continue
        checked += 1
        # The product of the factors, each rounded to a double.
        partials = itertools.accumulate(counts)
        double = math.prod(float(math.comb(p, c)) for p, c in zip(partials, counts, strict=True))
        assert _relative_error(double, float(exact)) < 1e-14, x
        assert exact >= 2**53 or double == exact
    assert (checked, overflow) == (60, 4)


def test_part_127_scipy_columns_are_as_the_tolerance_reasons_say():
    for name, failing in (("log_binom", 65), ("multinomial_coefficient", 8)):
        (spec,) = [s for s in functions.ALL if s.name == name]
        records = [r for _, r in _data_points(name) if "tags" not in r]
        errors = [
            _relative_error(*(float(r[c]["y"][0]) for c in ("scipy", "mpmath"))) for r in records
        ]
        assert sum(e > spec.tolerance for e in errors) == failing, name
        assert f"fails at {failing} points" in spec.tolerance_reason, name


# --- the other densities, and moments of discrete distributions (part 128) -----------

# Each density as one product, without logarithms, on its support.
_DENSITY_PRODUCTS = {
    "weibull": lambda k, s, x: (
        k * x ** (k - 1) / s**k * mpmath.exp(-(x**k) / s**k) if x > 0 else 1 / s
    ),
    "pareto": lambda a, m, x: a * m**a / x ** (a + 1),
    "gumbel": lambda m, b, x: (
        mpmath.exp((m - x) / b) / mpmath.e ** mpmath.exp((m - x) / b) / b
    ),
    "laplace": lambda m, b, x: mpmath.exp(max(x, m) / -b) * mpmath.exp(min(x, m) / b) / (2 * b),
    "cauchy": lambda m, b, x: 1 / (mpmath.pi * b * (1 + ((x - m) / b) ** 2)),
    "levy": lambda m, c, x: (
        mpmath.sqrt(c / (2 * mpmath.pi * (x - m) ** 3)) / mpmath.exp(c / (x - m) / 2)
    ),
    "triang": lambda a, b, c, x: (
        2 * (x - a) / ((b - a) * (c - a)) if x < c else 2 * (b - x) / ((b - a) * (b - c))
        if x > c else 2 / (b - a)
    ),
    "uniform": lambda a, b, x: 1 / (b - a),
}  # fmt: skip


# Where a density is 0.
_OUTSIDE = {
    "weibull": lambda k, _, x: x < 0 or (x == 0 and k > 1),
    "pareto": lambda _, m, x: x < m,
    "levy": lambda m, _, x: x <= m,
    "triang": lambda a, b, c, x: x < a or x > b or (x in (a, b) and x != c),
    "uniform": lambda a, b, x: not a <= x <= b,
}


@pytest.mark.parametrize("name", _DENSITY_PRODUCTS)
def test_part_128_densities_match_one_product(name):
    spec = {s.name: s for s in functions.ALL}
    pdf, logpdf = spec[f"{name}_pdf"], spec[f"{name}_logpdf"]
    checked = 0
    for p in _untagged(pdf):
        want = pdf.mpmath_fn(*mp(*p))
        if name in _OUTSIDE and _OUTSIDE[name](*p):
            assert want == 0, p
            continue
        with mpmath.workdps(420):
            far = name == "gumbel" and (p[0] - p[2]) / p[1] > 500
            product = mpmath.mpf(0) if far else _DENSITY_PRODUCTS[name](*mp(*p))
        if want == 0:
            assert product < mpmath.mpf(10) ** -400, p
            continue
        checked += 1
        assert close(want, product, digits=14 if name == "laplace" else 30), p
    assert checked > 0.6 * len(_untagged(pdf))
    for p in logpdf.grid():
        value = logpdf.mpmath_fn(*mp(*p))
        assert functions.LOGPDF_MIN <= abs(value) and mpmath.isfinite(value)
        if value > -1000:
            with mpmath.workdps(420):
                product = _DENSITY_PRODUCTS[name](*mp(*p))
                assert abs(mpmath.log(product) - value) < 1e-14 * abs(value), p


def test_part_128_densities_are_the_slopes_of_the_cdfs():
    places = {
        "weibull": ((1.5, 20.0, 7.0), (0.5, 1.0, 3.0), (10.0, 1e-3, 1.1e-3)),
        "pareto": ((3.5, 10.0, 12.0), (0.5, 1.0, 40.0), (100.0, 10.0, 10.5)),
        "gumbel": ((0.0, 1.0, -1.5), (100.0, 8.0, 130.0), (1.5, 0.1, 1.4)),
        "laplace": ((0.0, 1.0, -1.5), (100.0, 8.0, 130.0), (1.5, 0.1, 1.4)),
        "cauchy": ((0.0, 1.0, -1.5), (100.0, 8.0, 130.0), (1.5, 0.1, 1.4)),
        "levy": ((0.0, 1.0, 0.3), (100.0, 8.0, 130.0), (-10.0, 0.25, -9.9)),
        "triang": ((0.0, 3.0, 1.0, 0.7), (0.0, 3.0, 1.0, 1.9), (-10.0, -6.0, -6.0, -7.0)),
        "uniform": ((0.0, 1.0, 0.4), (-1.0, 2.0, 0.0), (100.0, 104.0, 101.0)),
    }
    spec = {s.name: s for s in functions.ALL}
    with mpmath.workdps(60):
        for name, points in places.items():
            cdf = getattr(functions, f"_mp_{name}_cdf")
            for *parameters, x in points:
                q = mp(*parameters)
                slope = mpmath.diff(functools.partial(cdf, *q), mpmath.mpf(x))
                assert close(spec[f"{name}_pdf"].mpmath_fn(*mp(*parameters, x)), slope, digits=15)


def test_part_128_density_poles_are_tagged_by_rule():
    # Only the Weibull density is infinite: at 0 for a shape below 1.
    spec = {s.name: s for s in functions.ALL}
    for name in _DENSITY_PRODUCTS:
        pdf = spec[f"{name}_pdf"]
        poles = [p for p in pdf.grid() if pdf.input_tags(*p) == [POLE]]
        assert poles == [p for p in pdf.grid() if name == "weibull" and p[2] == 0 and p[0] < 1]
        assert all(pdf.mpmath_fn(*mp(*p)) == mpmath.inf for p in poles)
        assert not any(p in poles for p in spec[f"{name}_logpdf"].grid())
    assert len(functions.WEIBULL_PDF.grid()) - len(_untagged(functions.WEIBULL_PDF)) == 10


def test_dirichlet_cov_matches_exact_fractions_and_a_plain_double_evaluation():
    points = functions.DIRICHLET_COV.grid()
    assert len(points) == 51
    for alpha, i, j in points:
        i, j = int(i), int(j)
        parts = [Fraction(a) for a in alpha]
        total = sum(parts)
        # E[x_i x_j] - E[x_i] E[x_j], from the moments of the beta function.
        second = parts[i] * (parts[j] + (i == j)) / (total * (total + 1))
        exact = second - parts[i] * parts[j] / total**2
        with mpmath.workdps(50):
            got = functions._mp_dirichlet_cov(mp(*alpha), mpmath.mpf(i), mpmath.mpf(j))
            want = mpmath.mpf(exact.numerator) / exact.denominator
            assert close(got, want, digits=45), (alpha, i, j)
        # Halves, so that no sum overflows.
        share = [a / 2 / math.fsum(a / 2 for a in alpha) for a in alpha]
        rest = math.fsum(s for k, s in enumerate(share) if k != i)
        value = share[i] * rest if i == j else -share[i] * share[j]
        value *= 0.5 / (math.fsum(a / 2 for a in alpha) + 0.5)
        assert _relative_error(value, float(want)) < 2e-15, (alpha, i, j)


def test_hypergeom_mode_is_the_most_probable_count():
    for big_n, big_k, n in functions.HYPERGEOM_MODE.grid():
        big_n, big_k, n = int(big_n), int(big_k), int(n)
        with mpmath.workdps(50):
            k = int(functions._mp_hypergeom_mode(*mp(big_n, big_k, n)))
        assert max(0, n + big_k - big_n) <= k <= min(n, big_k)
        # pmf(k + 1) / pmf(k) is below 1 at the mode, and at least 1 just before it.
        above = Fraction((big_k - k) * (n - k), (k + 1) * (big_n - big_k - n + k + 1))
        assert above < 1
        if k > max(0, n + big_k - big_n):
            assert k * (big_n - big_k - n + k) <= (big_k - k + 1) * (n - k + 1)


def test_randint_stats_match_a_sum_over_the_values():
    for a, b in functions.RANDINT_STATS.grid():
        a, b = int(a), int(b)
        mean, variance, mode = functions.RANDINT_STATS.mpmath_fn(*mp(a, b))
        if b - a <= 10**6:
            count = b - a + 1
            values = range(a, b + 1)
            exact = Fraction(sum(values), count)
            assert mean == mpmath.mpf(exact.numerator) / exact.denominator
            spread = Fraction(sum(v * v for v in values), count) - exact**2
            with mpmath.workdps(50):
                want = functions.RANDINT_STATS.mpmath_fn(*mp(a, b))[1]
                assert close(want, mpmath.mpf(spread.numerator) / spread.denominator, digits=45)
        with mpmath.workdps(50):
            mean, variance, mode = functions.RANDINT_STATS.mpmath_fn(*mp(a, b))
            assert 0 <= mean - mode < 1 and a <= mode <= b
            exact = Fraction((b - a + 1) ** 2 - 1, 12)
            assert close(variance, mpmath.mpf(exact.numerator) / exact.denominator)
        for got, want in zip(
            ((a + b) / 2, float(b - a) * (float(b - a + 2) / 12)), (mean, variance), strict=True
        ):
            assert _relative_error(got, float(want)) < 3e-16


def test_nbinom_without_successes_is_the_limit_of_small_r():
    # The pmf of k failures before r successes for r towards 0.
    for p, k, _ in functions.NBINOM_ZERO.grid():
        pmf, cdf, sf, ppf = functions.NBINOM_ZERO.mpmath_fn(*mp(p, k, 0.5))
        with mpmath.workdps(60):
            if k < 1e6:
                near = mpmath.exp(functions._mp_nbinom_logpmf(*mp(1e-30, p, k))) if p < 1 else pmf
                assert abs(near - pmf) < 1e-26
        assert (cdf, sf, ppf) == (1, 0, 0) and pmf == (k == 0)


def test_part_128_scipy_columns_are_as_the_tolerance_reasons_say():
    counts = {
        "weibull": (42, 0), "pareto": (4, 87), "gumbel": (4, 0), "laplace": (6, 48),
        "cauchy": (6, 0), "levy": (7, 25), "triang": (0, 0), "uniform": (4, 3),
    }  # fmt: skip
    names = {
        f"{k}_{s}": c for k, v in counts.items() for s, c in zip(("pdf", "logpdf"), v, strict=True)
    }
    names |= {"dirichlet_cov": 8, "hypergeom_mode": 0, "randint_stats": 0, "nbinom_zero": 24}
    specs = {s.name: s for s in functions.ALL}
    for name, count in names.items():
        assert len(_scipy_failures(name)[0]) == count, name
        reason = specs[name].tolerance_reason
        if count and name != "nbinom_zero":
            assert f"fails at {count} points" in reason, name


def test_part_150_scales_bound_a_double_evaluation():
    for spec, count in (
        (functions.MINIMUM_PHASE, 48),
        (functions.STABILIZED_FILTER, 48),
        (functions.ROOT_MUSIC, 18),
        (functions.KAISER_PROTOTYPE, 70),
        (functions.SQUEEZED_TRANSFORM, 14),
    ):
        points = spec.grid()
        assert len(points) == len(set(points)) == count, spec.name
        assert _worst_double(spec, points) <= 32, spec.name
    for spec, count in ((functions.CHOI_WILLIAMS, 24), (functions.COHENS_CLASS, 18)):
        points = spec.grid()
        assert len(points) == len(set(points)) == count, spec.name
        assert _worst_double(spec, points) <= 4, spec.name


def test_minimum_phase_has_the_magnitude_and_jensens_leading_coefficient():
    # The filter with a given magnitude whose zeros are all inside the unit circle is unique up to its sign, and
    # by Jensen's formula it is the one whose leading coefficient is the geometric mean of the magnitude.
    short = [b for (b,) in functions._moved_grid() if len(b) <= 9]
    assert len(short) == 39
    with mpmath.workdps(30):
        # The zeros nearest to the unit circle have the radius 0.9055 or its inverse: 0.9055^800 = 3e-35.
        turns = [mpmath.expjpi(mpmath.mpf(2 * k) / 800) for k in range(401)]
        for b in short:
            y = functions._mp_moved(list(b), True)
            assert len(y) == len(b)
            total = mpmath.mpf(0)
            for k, z in enumerate(turns):
                size = abs(mpmath.polyval(b, z))
                total += mpmath.log(size) * (1 if k in (0, 400) else 2) / 800
                if k % 40 == 0:
                    assert abs(abs(mpmath.polyval(y, z)) - size) < 1e-25
            assert abs(abs(y[0]) - mpmath.exp(total)) < 1e-25 and y[0] * b[0] > 0


def test_stabilized_filter_matches_the_factors():
    # The grid's polynomials in reverse have the inverse roots of the tables, which all move to 0.99.
    radius = Fraction(0.99)
    with mpmath.workdps(30):
        for d in range(1, 9):
            for c, lead, real, pairs in (
                (functions._tf_reals(d), 0.5, functions._TF_REAL[:d], ()),
                (
                    functions._tf_mixed(d),
                    1.0,
                    functions._TF_REAL[d - 1 : d] if d % 2 else (),
                    functions._TF_PAIRS[: d // 2],
                ),
            ):
                assert functions._mp_moved(list(c), False)[0] == lead
                want = [mpmath.mpf(c[-1])]
                factors = [[1, -radius if r > 0 else radius] for r in real]
                for u, v in pairs:
                    size = mpmath.sqrt(
                        mpmath.mpf(u.numerator**2) / u.denominator**2 + functions._mp(v * v)
                    )
                    factors.append([1, -2 * functions._mp(radius * u) / size, radius * radius])
                for f in factors:
                    f = [functions._mp(x) if isinstance(x, Fraction) else x for x in f]
                    out = [mpmath.mpf(0)] * (len(want) + len(f) - 1)
                    for i, p in enumerate(want):
                        for j, q in enumerate(f):
                            out[i + j] += p * q
                    want = out
                got = functions._mp_moved(list(c[::-1]), False)
                assert max(abs(g - w) for g, w in zip(got, want, strict=True)) < 1e-14


def _noise_projector(a, sources: int):
    """The projector on the eigenvectors of the smaller eigenvalues, as a polynomial of the matrix; the
    eigenvalues are the roots of its characteristic polynomial (Faddeev and LeVerrier)."""
    m = a.rows
    one = mpmath.eye(m)
    c, power = [mpmath.mpf(1)], one
    for k in range(1, m + 1):
        image = a * power
        c.append(-sum(image[i, i] for i in range(m)).real / k)
        power = image + c[-1] * one
    roots = mpmath.polyroots(c, maxsteps=1000, extraprec=400)
    values = sorted((mpmath.re(v) for v in roots), reverse=True)
    out = mpmath.zeros(m)
    for v in values[sources:]:
        term = one
        for w in values:
            if w != v:
                term = term * (a - w * one) / (v - w)
        out += term
    return values, out


def test_root_music_matches_the_projector_route():
    with mpmath.workdps(60):
        for re, im, sources, spacing in functions._root_music_grid()[::2]:
            m, k = math.isqrt(len(re)), int(sources)
            a = mpmath.matrix(functions._music_matrix(re, im, m, mpmath.mpc))
            values, c = _noise_projector(a, k)
            doa, eigen = functions._mp_root_music(list(re), list(im), sources, spacing)
            assert max(abs(v - w) for v, w in zip(values, eigen, strict=True)) < 1e-30
            _, _, inside = functions._mp_music_parts(list(re), list(im), sources)
            for z in inside:
                terms = [c[i, j] * z ** (i - j) for i in range(m) for j in range(m)]
                assert abs(mpmath.fsum(terms)) < 1e-25 * max(map(abs, terms))
            angles = [mpmath.sin(t) * 2 * mpmath.pi * spacing for t in doa]
            nearest = sorted(mpmath.arg(z) for z in inside[:k])
            assert max(abs(p - q) for p, q in zip(angles, nearest, strict=True)) < 1e-40


def test_root_music_finds_the_sources_of_an_exact_covariance():
    with mpmath.workdps(60):
        for degrees in ((15,), (-20, 25), (-20, 25, 50)):
            phases = [mpmath.sinpi(mpmath.mpf(t) / 180) for t in degrees]
            m = 6
            r = [
                sum((j + 1) * mpmath.expjpi(-(p - q) * s) for j, s in enumerate(phases))
                + (mpmath.mpf(1) / 10 if p == q else 0)
                for p in range(m)
                for q in range(m)
            ]
            # A little more noise on one sensor, since the roots of the exact one are double.
            r[0] += mpmath.mpf(10) ** -20
            re, im = [mpmath.re(v) for v in r], [mpmath.im(v) for v in r]
            doa, values = functions._mp_root_music(re, im, len(degrees), mpmath.mpf(1) / 2)
            for got, want in zip(doa, degrees, strict=True):
                assert abs(got * 180 / mpmath.pi - want) < 1e-8
            assert all(abs(v - mpmath.mpf(1) / 10) < 1e-19 for v in values[len(degrees) :])


def test_kaiser_prototype_matches_the_integral():
    with mpmath.workdps(40):
        for m, beta in ((2.0, 0.5), (5.0, 5.0), (8.0, 14.0), (9.0, 40.0)):
            # I0(x) is the mean of exp(x cos t); 120 points are exact beyond 40 digits for x up to 40.
            i0 = lambda x: sum(mpmath.exp(x * mpmath.cospi(mpmath.mpf(k) / 60)) for k in range(120))
            w = [
                i0(beta * mpmath.sqrt(1 - (mpmath.mpf(2 * k) / (int(m) - 1) - 1) ** 2)) / i0(beta)
                for k in range(int(m))
            ]
            got, unit = functions._mp_kaiser_prototype(mpmath.mpf(m), mpmath.mpf(beta))
            assert max(abs(g - v) for g, v in zip(got, w, strict=True)) < 1e-30
            assert max(abs(g - v / sum(w)) for g, v in zip(unit, w, strict=True)) < 1e-30


def test_squeezed_transform_keeps_the_energy_and_the_signal():
    with mpmath.workdps(40):
        for x, size, hop, fs in functions._squeezed_grid():
            xs, (size, hop) = [mpmath.mpf(v) for v in x], (int(size), int(hop))
            moved, height, sst = functions._mp_squeezed(xs, size, hop, mpmath.mpf(fs))
            nfft = 1 << (size - 1).bit_length()
            bins, frames = nfft // 2 + 1, (len(x) - size) // hop + 1
            window = [mpmath.sinpi(mpmath.mpf(k) / (size - 1)) ** 2 for k in range(size)]
            assert len(moved) == len(height) == len(sst) == bins * frames
            # No tie between two bins or frames.
            for _, column, row in functions._np_squeezed(x, size, hop, fs)[3]:
                assert min(abs(column % 1 - 0.5), abs(row % 1 - 0.5)) > 1e-6
            total = mpmath.mpf(0)
            for r in range(frames):
                y = [a * b for a, b in zip(xs[r * hop :], window, strict=False)] + [0] * (
                    nfft - size
                )
                # The two ends of the half spectrum count half: Parseval, and the inverse transform at
                # the frame's sample size / 2.
                ends = [sum(y), sum(v * (-1) ** k for k, v in enumerate(y))]
                total += (nfft * sum(v * v for v in y) + ends[0] ** 2 + ends[1] ** 2) / 2
                half = sum(mpmath.re(v) for v in sst[r::frames]) * fs
                want = (nfft * y[size // 2] + ends[0] + ends[1] * (-1) ** (size // 2)) / 2
                assert abs(half - want) < 1e-30
                assert 0 < sum(height[r::frames])
            assert abs(sum(moved) - total) < 1e-30 * total


def _wigner_ville(z: list, nf: int, t: int, f: int):
    """sum_m z_(t+m) conj(z_(t-m)) exp(-2 pi i m f / nf), over the m with both samples and |m| < nf / 2"""
    m_max = min(t, len(z) - 1 - t, nf // 2 - 1)
    return mpmath.fsum(
        mpmath.re(z[t + m] * mpmath.conj(z[t - m]) * mpmath.expjpi(-2 * mpmath.mpf(m * f) / nf))
        for m in range(-m_max, m_max + 1)
    )


def test_cohens_class_with_the_kernel_1_is_the_wigner_ville_distribution():
    with mpmath.workdps(40):
        for x, nf in functions._distribution_signals():
            n, nf = len(x), int(nf)
            z = functions._mp_hilbert([mpmath.mpf(v) for v in x])
            y = functions._mp_cohens_class([mpmath.mpf(v) for v in x], 0, nf)
            assert len(y) == n * nf
            for t in range(0, n, 3):
                for f in range(0, nf, 5):
                    assert abs(y[t * nf + f] - _wigner_ville(z, nf, t, f)) < 1e-30 * (
                        1 + sum(abs(v) ** 2 for v in z)
                    )


def test_distributions_with_a_kernel_have_its_weights_over_time():
    with mpmath.workdps(30):
        x, nf = [mpmath.mpf(v) for v in functions._uneven(12)], 8
        z = functions._mp_hilbert(x)
        part = lambda y, t, m: (
            mpmath.fsum(
                y[t * nf + f] * mpmath.expjpi(mpmath.mpf(2 * m * f) / nf) for f in range(nf)
            )
            / nf
        )
        choi = functions._mp_choi_williams(x, mpmath.mpf(3), nf)
        born, gauss = (functions._mp_cohens_class(x, k, nf) for k in (1, 2))
        # The kernels are 1 for the lag 0, so the sum over the frequencies is the power.
        for y in (choi, born, gauss):
            assert all(abs(part(y, t, 0) - abs(z[t]) ** 2) < 1e-25 for t in range(12))
        for m in (1, 2):
            tau, times = 2 * m, range(m, 12 - m)
            products = {u: z[u + m] * mpmath.conj(z[u - m]) for u in times}
            # The integral of exp(-xi^2 tau^2 / sigma + i xi j) / (2 pi) over all xi
            normal = lambda j, sigma, tau=tau: (
                mpmath.exp(-mpmath.mpf(j * j * sigma) / (4 * tau**2))
                / mpmath.sqrt(4 * mpmath.pi * tau**2 / mpmath.mpf(sigma))
            )
            # The integral of sin(xi tau / 2) / (xi tau / 2) exp(i xi j) / (2 pi) from -pi to pi
            sinc = [
                (mpmath.si(mpmath.pi * (m + j)) + mpmath.si(mpmath.pi * (m - j)))
                / (mpmath.pi * tau)
                for j in range(12)
            ]
            for t in (2, 5, 9):
                weights = {u: normal(t - u, 3) for u in times}
                mean = mpmath.fsum(weights[u] * products[u] for u in times)
                assert abs(part(choi, t, m) - mean / mpmath.fsum(weights.values())) < 1e-25
                # The sum over the grid is close to the integral.
                want = mpmath.fsum(normal(t - u, 1) * products[u] for u in times)
                assert abs(part(gauss, t, m) - want) < 1e-12
                want = mpmath.fsum(sinc[abs(t - u)] * products[u] for u in times)
                assert 0 < abs(part(born, t, m) - want) < 1e-4


def test_choi_williams_of_a_steady_tone_is_its_wigner_ville_distribution():
    with mpmath.workdps(40):
        x = [mpmath.cospi(2 * mpmath.mpf(3 * k) / 16) for k in range(16)]
        z = functions._mp_hilbert(x)
        for sigma in (mpmath.mpf(1) / 100, 1000):
            y = functions._mp_choi_williams(x, sigma, 8)
            for t in range(16):
                for f in range(8):
                    assert abs(y[8 * t + f] - _wigner_ville(z, 8, t, f)) < 1e-30


def test_scirs2_signal_finding_332():
    # Two tones at 10 and 22 Hz for one second at 64 Hz, and their cross term at 16 Hz.
    with mpmath.workdps(30):
        x = [
            mpmath.cospi(mpmath.mpf(20 * k) / 64) + mpmath.cospi(mpmath.mpf(44 * k) / 64)
            for k in range(64)
        ]
        z = functions._mp_hilbert(x)
        rms = lambda value, hz: mpmath.sqrt(sum(value(t, 2 * hz) ** 2 for t in range(24, 40)) / 16)
        wigner = lambda t, f: _wigner_ville(z, 64, t, f)
        assert abs(wigner(32, 20) - 60) < 1e-25
        assert [round(float(rms(wigner, hz)), 3) for hz in (16, 10)] == [79.465, 56.180]
        for sigma, want in ((1, [3.147, 56.221]), (1000, [35.432, 55.893])):
            y = functions._mp_choi_williams(x, mpmath.mpf(sigma), 64)
            assert [
                round(float(rms(lambda t, f, y=y: y[64 * t + f], hz)), 3) for hz in (16, 10)
            ] == want
        for sigma, want in ((0.1, [3.136, 56.235]), (10, [4.658, 56.199])):
            y = functions._sc_choi_williams([float(v) for v in x], sigma, 64)
            assert [
                round(float(rms(lambda t, f, y=y: y[64 * t + f], hz)), 3) for hz in (16, 10)
            ] == want


def test_scirs2_signal_findings_324_to_331():
    with mpmath.workdps(50):
        # 324 and 325: the poles from their factors.
        for real, pairs, c in (
            (["0.25"], [("0.3", "0.6")], "1 -0.85 0.6 -0.1125"),
            (["1.25"], [("0.3", "0.6")], "1 -1.85 1.2 -0.5625"),
            ([], [("0.3", "0.6"), ("-0.6", "0.45")], "1 0.6 0.2925 0.2025 0.253125"),
        ):
            pairs = [(Fraction(u), Fraction(v)) for u, v in pairs]
            exact = functions._tf_poly(Fraction(1), [Fraction(r) for r in real], pairs)
            assert exact == tuple(float(v) for v in c.split())
        six = functions._tf_roots([1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5])
        assert all(abs(abs(z) - mpmath.mpf(0.5) ** (mpmath.mpf(1) / 6)) < 1e-40 for z in six)
        # 326 and 327: roots 2 and 0.5.
        assert _doubles(functions._mp_moved([1.0, -2.5, 1.0], False)) == [1.0, -1.49, 0.495]
        assert _doubles(functions._mp_moved([1.0, -2.5, 1.0], True)) == [2.0, -2.0, 0.5]
        # 328: the discriminant of z^2 - 1.62 z + 0.81.
        z = functions._tf_roots([1.0, -1.62, 0.81])
        assert abs(z[1] - mpmath.mpc(0.81, mpmath.sqrt(0.81 - 0.81**2))) < 1e-15
        # 330
        _, unit = functions._mp_kaiser_prototype(mpmath.mpf(5), mpmath.mpf(5))
        assert [round(float(v), 6) for v in unit] == [
            0.016847,
            0.253704,
            0.4589,
            0.253704,
            0.016847,
        ]
        # 331: the shares of the nearest bin, and the sum of the bins (0 as the least size: no bin is left out).
        x = [mpmath.cospi(2 * mpmath.mpf(103 * k) / 1000) for k in range(512)]
        moved, height, sst = functions._mp_squeezed(x, 64, 16, mpmath.mpf(1000), 0)
        frames = (512 - 64) // 16 + 1
        share = lambda values: float(values[7 * frames + 5] / sum(values[5::frames]))
        assert [round(share(moved), 4), round(share(height), 4)] == [0.9996, 0.9808]
        assert [round(float(sum(moved[r::frames])), 1) for r in (0, 1, 2)] == [378.0] * 3
        total = sum(mpmath.re(v) for v in sst[5::frames]) * 1000 / 32
        assert [round(float(v), 4) for v in (total, x[5 * 16 + 32])] == [-0.9733, -0.9745]


def test_ldexp_rounds_once_to_the_nearest_double():
    # Python's own exact integers as a second route: x 2^e as a fraction
    for x, e in functions.LDEXP.grid():
        exact = Fraction(x) * Fraction(2) ** int(e)
        value = to_f64(functions.LDEXP.mpmath_fn(mpmath.mpf(x), mpmath.mpf(e)))
        if math.isinf(value):
            assert abs(exact) >= Fraction(2) ** 1024 - Fraction(2) ** 970
            continue
        error = abs(Fraction(value) - exact)
        for neighbour in (math.nextafter(value, math.inf), math.nextafter(value, -math.inf)):
            assert math.isinf(neighbour) or error <= abs(Fraction(neighbour) - exact)


def test_frexp_puts_every_double_back_together():
    for (x,) in functions.FREXP.grid():
        mantissa, exponent = functions.FREXP.mpmath_fn(mpmath.mpf(x))
        assert Fraction(float(mantissa)) * Fraction(2) ** int(exponent) == Fraction(x)
        assert 0.5 <= abs(mantissa) < 1 or x == 0
